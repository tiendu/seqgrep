"""Versioned, little-endian, disk-backed nucleotide index storage."""
from __future__ import annotations

import gzip
import hashlib
import json
import mmap
import os
import shutil
import struct
import tempfile
from array import array
from collections.abc import Iterator, Sequence
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO, cast, overload

from ..alphabets import normalize_symbols
from .keys import ALPHABET, K, KEY_COUNT, rolling_keys

MAGIC = "seqgrep-8mer"
VERSION = 1
U32 = struct.Struct("<I")
U64 = struct.Struct("<Q")
SPAN = struct.Struct("<QQ")
FILES = ("sequence.bin", "offsets.bin", "positions.bin", "exceptions.bin")
Buffer = bytes | mmap.mmap


def sha256_file(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


@contextmanager
def mapped(path: Path, *, writable: bool = False) -> Iterator[Buffer]:
    with path.open("r+b" if writable else "rb") as handle:
        if os.fstat(handle.fileno()).st_size == 0:
            yield b""
        else:
            with mmap.mmap(handle.fileno(), 0, access=(mmap.ACCESS_WRITE if writable
                                                       else mmap.ACCESS_READ)) as data:
                yield data


def _keys(data: Buffer) -> Iterator[tuple[int, int]]:
    with memoryview(data) as view:
        yield from rolling_keys(view)


def _build_record(directory: Path, name: str, length: int) -> dict[str, object]:
    if length > 1 << 32:
        raise ValueError(f"Record {name!r} exceeds the uint32 coordinate capacity")
    counts = array("Q", [0]) * KEY_COUNT
    cursor = 0
    exceptional_count = 0
    with mapped(directory / "sequence.bin") as sequence:
        with (directory / "exceptions.bin").open("wb") as exceptions:
            # Complement of canonical 8-mer starts, including terminal suffixes.
            for pos, key in _keys(sequence):
                counts[key] += 1
                if cursor < pos:
                    exceptions.write(SPAN.pack(cursor, pos))
                    exceptional_count += pos - cursor
                cursor = pos + 1
            if cursor < length:
                exceptions.write(SPAN.pack(cursor, length))
                exceptional_count += length - cursor
        offsets = array("Q", [0])
        for count in counts:
            offsets.append(offsets[-1] + count)
        with (directory / "offsets.bin").open("wb") as handle:
            handle.write(struct.pack(f"<{KEY_COUNT + 1}Q", *offsets))
        with (directory / "positions.bin").open("wb") as handle:
            handle.truncate(offsets[-1] * U32.size)
        with mapped(directory / "positions.bin", writable=True) as positions:
            if offsets[-1]:
                assert isinstance(positions, mmap.mmap)
                cursors = offsets[:-1]
                for pos, key in _keys(sequence):
                    U32.pack_into(positions, cursors[key] * U32.size, pos)
                    cursors[key] += 1
                positions.flush()
    return {"name": name, "length": length, "postings": offsets[-1],
            "exceptional_starts": exceptional_count,
            "files": {file: {"size": (directory / file).stat().st_size,
                             "sha256": sha256_file(directory / file)} for file in FILES}}


def build_index(reference: str | Path, destination: str | Path) -> Path:
    """Build an immutable FASTA snapshot with bounded Python heap usage.

    Input is streamed line by line (gzip supported). Per record, two rolling
    passes over its mmap snapshot count and write postings; no Python list of
    positions is ever constructed. Publish only after the complete build.
    """
    source, target = Path(reference), Path(destination)
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Index destination already exists: {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{target.name}.building-", dir=target.parent))
    records: list[dict[str, object]] = []
    names: set[str] = set()
    name: str | None = None
    length = 0
    output: BinaryIO | None = None
    try:
        before = source.stat()
        reader = (gzip.open(source, "rt", encoding="utf-8")
                  if source.suffix.lower() == ".gz" else source.open("r", encoding="utf-8"))
        with reader as handle:
            for raw in handle:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if output is not None:
                        output.close()
                        assert name is not None
                        records.append(_build_record(staging / str(len(records)), name, length))
                    fields = line[1:].split(maxsplit=1)
                    if not fields:
                        raise ValueError("Empty FASTA header")
                    name = fields[0]
                    if name in names:
                        raise ValueError(f"Duplicate FASTA record name: {name}")
                    names.add(name)
                    directory = staging / str(len(records))
                    directory.mkdir()
                    output = (directory / "sequence.bin").open("wb")
                    length = 0
                else:
                    if output is None:
                        raise ValueError("Expected FASTA header before sequence")
                    text = normalize_symbols(line)
                    invalid = set(text) - ALPHABET
                    if invalid:
                        raise ValueError(f"Unsupported nucleotide symbols in {name}: {sorted(invalid)}")
                    output.write(text.encode("ascii"))
                    length += len(text)
        if output is not None:
            output.close()
            assert name is not None
            records.append(_build_record(staging / str(len(records)), name, length))
        if not records:
            raise ValueError("FASTA contains no records")
        after = source.stat()
        if (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns) != (
            after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns
        ):
            raise ValueError("Reference changed during index construction")
        manifest = {"format": MAGIC, "version": VERSION, "k": K,
                    "source": str(source.resolve()), "records": records}
        (staging / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                               encoding="utf-8")
        if target.exists() or target.is_symlink():
            raise FileExistsError(f"Index destination already exists: {target}")
        staging.rename(target)
    finally:
        if output is not None:
            output.close()
        if staging.exists():
            shutil.rmtree(staging)
    return target


@dataclass(frozen=True, slots=True)
class RecordInfo:
    name: str
    length: int
    postings: int
    exceptional_starts: int
    directory: Path
    files: dict[str, dict[str, object]]


def read_manifest(path: Path) -> tuple[RecordInfo, ...]:
    try:
        doc = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
        if (doc["format"], doc["version"], doc["k"]) != (MAGIC, VERSION, K):
            raise ValueError("Unsupported seqgrep index format/version")
        infos: list[RecordInfo] = []
        names: set[str] = set()
        for i, rec in enumerate(doc["records"]):
            name, length, postings, exceptional = (rec["name"], rec["length"],
                                                    rec["postings"], rec["exceptional_starts"])
            if (not isinstance(name, str) or not name or name in names
                    or any(type(x) is not int for x in (length, postings, exceptional))
                    or not 0 <= length <= 1 << 32 or not 0 <= postings <= length
                    or exceptional != length - postings):
                raise ValueError("Invalid index record metadata")
            directory = path / str(i)
            files = rec["files"]
            expected = {"sequence.bin": length, "offsets.bin": (KEY_COUNT + 1) * U64.size,
                        "positions.bin": postings * U32.size}
            for file in FILES:
                size = files[file]["size"]
                digest = files[file]["sha256"]
                if (type(size) is not int or size < 0 or not isinstance(digest, str)
                        or len(digest) != 64 or (file in expected and size != expected[file])
                        or (file == "exceptions.bin" and size % SPAN.size)
                        or (directory / file).stat().st_size != size):
                    raise ValueError(f"Invalid index file: {directory / file}")
            infos.append(RecordInfo(name, length, postings, exceptional, directory, files))
            names.add(name)
        if not infos:
            raise ValueError("Index contains no records")
        return tuple(infos)
    except (KeyError, TypeError, AttributeError, json.JSONDecodeError) as exc:
        raise ValueError(f"Invalid index manifest: {path}") from exc


class UInt32View(Sequence[int]):
    """Zero-copy sorted posting list view; supports bisect without materializing."""
    def __init__(self, data: Buffer, start: int, stop: int) -> None:
        self.data, self.start, self.stop = data, start, stop

    def __len__(self) -> int:
        return self.stop - self.start

    @overload
    def __getitem__(self, index: int) -> int: ...
    @overload
    def __getitem__(self, index: slice) -> Sequence[int]: ...
    def __getitem__(self, index: int | slice) -> int | Sequence[int]:
        if isinstance(index, slice):
            return [self[i] for i in range(*index.indices(len(self)))]
        if index < 0:
            index += len(self)
        if not 0 <= index < len(self):
            raise IndexError(index)
        return cast(int, U32.unpack_from(self.data, (self.start + index) * U32.size)[0])


class RecordStore:
    def __init__(self, info: RecordInfo, stack: ExitStack) -> None:
        self.info = info
        self.sequence = stack.enter_context(mapped(info.directory / "sequence.bin"))
        self.offsets = stack.enter_context(mapped(info.directory / "offsets.bin"))
        self.positions = stack.enter_context(mapped(info.directory / "positions.bin"))
        self.exceptions = stack.enter_context(mapped(info.directory / "exceptions.bin"))
        if self.offset(0) != 0 or self.offset(KEY_COUNT) != info.postings:
            raise ValueError(f"Invalid index offsets for {info.name}")

    def offset(self, key: int) -> int:
        return cast(int, U64.unpack_from(self.offsets, key * U64.size)[0])

    def postings(self, key: int) -> UInt32View:
        lo, hi = self.offset(key), self.offset(key + 1)
        if not 0 <= lo <= hi <= self.info.postings:
            raise ValueError(f"Corrupt posting offsets for key {key}")
        return UInt32View(self.positions, lo, hi)

    def exception_ranges(self, lo: int, hi: int) -> Iterator[tuple[int, int]]:
        # Locate the first interval whose exclusive end is > lo.
        left, right = 0, len(self.exceptions) // SPAN.size
        while left < right:
            middle = (left + right) // 2
            _, end = SPAN.unpack_from(self.exceptions, middle * SPAN.size)
            if end <= lo:
                left = middle + 1
            else:
                right = middle
        for i in range(left, len(self.exceptions) // SPAN.size):
            start, end = SPAN.unpack_from(self.exceptions, i * SPAN.size)
            if start >= hi:
                break
            yield max(start, lo), min(end, hi)
