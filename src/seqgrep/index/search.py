"""Indexed motif search, with positions as the unit of reconstruction."""
from __future__ import annotations

import heapq
from bisect import bisect_left
from collections.abc import Generator, Iterator
from contextlib import ExitStack
from pathlib import Path

from ..alphabets import reverse_complement_nucleotide
from ..models import Match, SearchQuery, SequenceType
from .keys import Seed, compile_pattern, compile_seeds
from .storage import FILES, RecordInfo, RecordStore, mapped, read_manifest, sha256_file


def _estimate(store: RecordStore, seed: Seed, lo: int, hi: int) -> int:
    total = sum(store.offset(b) - store.offset(a) for a, b in seed.ranges)
    if seed.exceptional:
        total += min(store.info.exceptional_starts, hi - lo)
    return total


def _posting_starts(store: RecordStore, key: int, lo: int, hi: int) -> Iterator[int]:
    postings = store.postings(key)
    a = bisect_left(postings, lo)
    b = bisect_left(postings, hi, a)
    for i in range(a, b):
        yield postings[i]


def _exception_starts(store: RecordStore, seed: Seed, lo: int, hi: int) -> Iterator[int]:
    for a, b in store.exception_ranges(lo, hi):
        # Match starts must remain in the exception interval, but their suffix
        # may extend beyond it. Fixed-width lookahead preserves overlaps.
        for hit in seed.overlapping.finditer(store.sequence, a,
                                             min(store.info.length, b + seed.length - 1)):
            if hit.start() < b:
                yield hit.start()


def _seed_starts(store: RecordStore, seed: Seed, lo: int, hi: int) -> Iterator[int]:
    streams = []
    for a, b in seed.ranges:
        if store.offset(a) == store.offset(b):
            continue
        for key in range(a, b):
            if store.offset(key) != store.offset(key + 1):
                streams.append(_posting_starts(store, key, lo, hi))
    if seed.exceptional:
        streams.append(_exception_starts(store, seed, lo, hi))
    # The groups are disjoint: each canonical start belongs to exactly one key;
    # exceptional starts are the complement. No set or deduplication required.
    yield from heapq.merge(*streams)


def _contains(store: RecordStore, seed: Seed, pos: int) -> bool:
    if (not seed.exceptional and len(seed.ranges) == 1
            and seed.ranges[0][1] == seed.ranges[0][0] + 1):
        postings = store.postings(seed.ranges[0][0])
        i = bisect_left(postings, pos)
        return i < len(postings) and postings[i] == pos
    # For degenerate / partial seeds, verify aligned membership against the
    # snapshot rather than opening thousands of posting lists for one position.
    return seed.regex.match(store.sequence, pos) is not None


def _circular_bytes(store: RecordStore, start: int, length: int) -> bytes:
    n = store.info.length
    first = store.sequence[start:min(start + length, n)]
    remaining = length - len(first)
    if not remaining:
        return first
    whole, tail = divmod(remaining, n)
    return first + (store.sequence[:] * whole if whole else b"") + store.sequence[:tail]


def _starts(store: RecordStore, seeds: tuple[Seed, ...], length: int,
            circular: bool, lo: int, hi: int) -> Iterator[int]:
    n = store.info.length
    linear_hi = min(hi, max(0, n - length + 1))
    if lo < linear_hi:
        first = min(seeds, key=lambda seed: _estimate(store, seed, lo, linear_hi))
        for pos in _seed_starts(store, first, lo + first.offset,
                                linear_hi + first.offset):
            start = pos - first.offset
            if all(seed is first or _contains(store, seed, start + seed.offset)
                   for seed in seeds):
                yield start
    if circular:
        # Only starts that cross the origin, including motifs longer than the
        # record. Ordinary linear hits continue to use the persistent index.
        for start in range(max(lo, linear_hi), hi):
            candidate = _circular_bytes(store, start, length)
            if all(seed.regex.match(candidate, seed.offset) is not None for seed in seeds):
                yield start


class GenomeIndex:
    """Read-only reusable index handle. Results use legacy 1-based coordinates.

    Each iterator owns its record's mmaps and releases them on exhaustion or
    close(). The handle itself holds only manifest metadata, not genome bytes.
    Region bounds filter match START positions, inclusive, in one record.
    """

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self.records = read_manifest(self.path)
        self._by_name = {info.name: info for info in self.records}

    def verify(self) -> None:
        """Explicit full-file integrity verification; not performed per query."""
        for info in self.records:
            for file in FILES:
                if sha256_file(info.directory / file) != info.files[file]["sha256"]:
                    raise ValueError(f"Index checksum mismatch: {info.name}/{file}")

    def _select(self, record: str | None) -> tuple[RecordInfo, ...]:
        if record is None:
            return self.records
        if record not in self._by_name:
            raise ValueError(f"Unknown reference record: {record}")
        return (self._by_name[record],)

    def fetch(self, record: str, start: int, end: int) -> str:
        """Fetch a 1-based inclusive interval without loading the full record."""
        info = self._select(record)[0]
        if not 1 <= start <= end <= info.length:
            raise ValueError("Invalid reference interval")
        with mapped(info.directory / "sequence.bin") as sequence:
            return sequence[start - 1:end].decode("ascii")

    def _compiled(self, query: SearchQuery) -> tuple[tuple[str, tuple[Seed, ...]], ...]:
        if query.sequence_type is not SequenceType.NUCLEOTIDE:
            raise ValueError("Persistent index supports nucleotide motifs only")
        patterns = [("+", query.pattern)]
        if query.revcomp:
            # Validate before invoking the existing reverse complement routine.
            compile_pattern(query.pattern, query.ambig_mode)
            patterns.append(("-", reverse_complement_nucleotide(query.pattern)))
        return tuple((strand, compile_seeds(compile_pattern(pattern, query.ambig_mode)))
                     for strand, pattern in patterns)

    def _ranges(self, record: str | None, start: int, end: int | None
                ) -> Iterator[tuple[RecordInfo, int, int]]:
        if start < 1 or (end is not None and end < start):
            raise ValueError("Invalid search start interval")
        if record is None and (start != 1 or end is not None):
            raise ValueError("Region bounds require a record name")
        for info in self._select(record):
            if record is not None and (start > info.length + 1 or
                                       (end is not None and end > info.length)):
                raise ValueError("Search interval exceeds reference length")
            yield info, start - 1, info.length if end is None else end

    def search(self, query: SearchQuery, *, record: str | None = None,
               start: int = 1, end: int | None = None,
               limit: int | None = None) -> Generator[Match, None, None]:
        if limit is not None and limit < 0:
            raise ValueError("limit must be nonnegative")
        compiled = self._compiled(query)
        ranges = tuple(self._ranges(record, start, end))
        if limit == 0:
            return
        length = len(query.pattern)
        emitted = 0
        for info, lo, hi in ranges:
            with ExitStack() as stack:
                store = RecordStore(info, stack)
                for strand, seeds in compiled:
                    for pos in _starts(store, seeds, length, query.circular, lo, hi):
                        last = pos + length - 1
                        wrap = last >= info.length
                        text = (_circular_bytes(store, pos, length) if wrap else
                                store.sequence[pos:pos + length])
                        yield Match(info.name, strand, pos + 1,
                                    last % info.length + 1 if wrap else last + 1,
                                    text.decode("ascii"), wrap)
                        emitted += 1
                        if limit is not None and emitted >= limit:
                            return

    def count(self, query: SearchQuery, *, record: str | None = None,
              start: int = 1, end: int | None = None) -> int:
        compiled = self._compiled(query)
        length = len(query.pattern)
        total = 0
        for info, lo, hi in self._ranges(record, start, end):
            with ExitStack() as stack:
                store = RecordStore(info, stack)
                for _, seeds in compiled:
                    if len(seeds) == 1 and not query.circular:
                        seed = seeds[0]
                        linear_hi = min(hi, max(0, info.length - length + 1))
                        if lo >= linear_hi:
                            continue
                        if lo == 0 and hi == info.length:
                            # All full canonical keys are valid starts for a <=8-base motif.
                            total += sum(store.offset(b) - store.offset(a)
                                         for a, b in seed.ranges)
                        else:
                            for a, b in seed.ranges:
                                if store.offset(a) == store.offset(b):
                                    continue
                                for key in range(a, b):
                                    postings = store.postings(key)
                                    left = bisect_left(postings, lo)
                                    total += bisect_left(postings, linear_hi, left) - left
                        if seed.exceptional:
                            total += sum(1 for _ in _exception_starts(store, seed, lo, linear_hi))
                    else:
                        total += sum(1 for _ in _starts(store, seeds, length,
                                                        query.circular, lo, hi))
        return total
