"""Native scanning for inputs that do not have a persistent index.

Keep matching semantics independent of execution: serial and parallel workers
use the same kernel, and indexed matching shares the IUPAC compiler.
"""
from __future__ import annotations

import re
from array import array
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from itertools import islice
from multiprocessing import get_context

from .alphabets import nucleotide_exact_text, protein_exact_text, reverse_complement_nucleotide
from .index.keys import compile_pattern, regex_for
from .models import AmbigMode, Match, SearchQuery, SequenceRecord, SequenceType


@dataclass(frozen=True, slots=True)
class Pattern:
    data: bytes
    length: int
    exact: bool

    def starts(self, target: bytes) -> Iterator[int]:
        if self.exact:
            cursor = 0
            while (pos := target.find(self.data, cursor)) >= 0:
                yield pos
                cursor = pos + 1
        else:
            for hit in re.finditer(self.data, target):
                yield hit.start()


def compile_scan(query: SearchQuery, pattern: str) -> Pattern:
    if not pattern:
        raise ValueError("Pattern must not be empty")
    if query.ambig_mode is not AmbigMode.NONE:
        expression = regex_for(compile_pattern(pattern, query.ambig_mode))
        return Pattern(b"(?=" + expression + b")", len(pattern), False)
    normalize = (
        protein_exact_text
        if query.sequence_type is SequenceType.AMINO_ACID
        else nucleotide_exact_text
    )
    key = normalize(pattern).encode("ascii")
    return Pattern(key, len(key), True)


def scan_target(query: SearchQuery, sequence: str) -> bytes:
    if query.sequence_type is SequenceType.AMINO_ACID:
        return protein_exact_text(sequence).encode("ascii")
    normalized = nucleotide_exact_text(sequence)
    if query.ambig_mode is not AmbigMode.NONE:
        # Preserve U and literal IUPAC symbols in compatibility mode.
        return sequence.encode("ascii")
    return normalized.encode("ascii")


def strands(query: SearchQuery) -> Iterator[tuple[str, Pattern]]:
    yield "+", compile_scan(query, query.pattern)
    if query.revcomp:
        yield "-", compile_scan(query, reverse_complement_nucleotide(query.pattern))


def candidate_count(n: int, m: int, circular: bool) -> int:
    return n if circular else max(0, n - m + 1)


def segment(sequence: bytes, start: int, stop: int) -> bytes:
    """Return an interval, extending across the origin only when required."""
    n = len(sequence)
    if stop <= n:
        return sequence[start:stop]
    whole, tail = divmod(stop - n, n)
    return sequence[start:] + sequence * whole + sequence[:tail]


def make_match(record: SequenceRecord, strand: str, start: int, length: int) -> Match:
    n = len(record.sequence)
    stop = start + length
    if stop <= n:
        text = record.sequence[start:stop]
    else:
        whole, tail = divmod(stop - n, n)
        text = record.sequence[start:] + record.sequence * whole + record.sequence[:tail]
    return Match(record.name, strand, start + 1, (stop - 1) % n + 1, text, stop > n)


def _search_chunk(job: tuple[Pattern, int, bytes]) -> array[int]:
    pattern, start, data = job
    return array("Q", (start + pos for pos in pattern.starts(data)))


def _jobs(
    target: bytes, pattern: Pattern, count: int, chunk_size: int
) -> Iterator[tuple[Pattern, int, bytes]]:
    for start in range(0, count, chunk_size):
        stop = min(start + chunk_size, count)
        yield pattern, start, segment(target, start, stop + pattern.length - 1)


@dataclass(frozen=True, slots=True)
class NativeMatcher:
    """One raw-file matcher for exact, IUPAC, and protein search."""

    workers: int = 1
    chunk_size: int = 1_000_000

    def __post_init__(self) -> None:
        if self.workers < 1 or self.chunk_size < 1:
            raise ValueError("workers and chunk_size must be at least 1")

    def search(self, record: SequenceRecord, query: SearchQuery) -> Iterator[Match]:
        if query.sequence_type is SequenceType.AMINO_ACID:
            if query.ambig_mode is not AmbigMode.NONE:
                raise ValueError("--ambig-mode is only valid for nucleotide sequences")
            if query.revcomp:
                raise ValueError("--revcomp is only valid for nucleotide sequences")
        if not query.pattern:
            raise ValueError("Pattern must not be empty")
        if not record.sequence:
            return
        target = scan_target(query, record.sequence)
        patterns = tuple(strands(query))
        count = candidate_count(len(target), len(query.pattern), query.circular)
        if not count:
            return
        if self.workers == 1 or count <= self.chunk_size:
            data = segment(target, 0, count + len(query.pattern) - 1)
            for strand, pattern in patterns:
                for start in pattern.starts(data):
                    yield make_match(record, strand, start, pattern.length)
            return
        with ProcessPoolExecutor(max_workers=self.workers, mp_context=get_context("spawn")) as pool:
            for strand, pattern in patterns:
                jobs = _jobs(target, pattern, count, self.chunk_size)
                # Bound pending tasks and results even on Python 3.11.
                while batch := tuple(islice(jobs, 2 * self.workers)):
                    for starts in pool.map(_search_chunk, batch):
                        for start in starts:
                            yield make_match(record, strand, start, pattern.length)
