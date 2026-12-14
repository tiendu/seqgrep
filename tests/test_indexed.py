from __future__ import annotations

import gzip
import itertools
import random
from pathlib import Path

import pytest

from seqgrep.index import GenomeIndex, build_index
from seqgrep.index.keys import compile_pattern, key_ranges, rolling_keys
from seqgrep.main import main
from seqgrep.models import AmbigMode, Match, SearchQuery, SequenceType

# Independent set-based oracle, deliberately does not use index key matching.
IUPAC = dict(zip("ACGTURYSWKMBDHVN-.", map(frozenset, (
    "A", "C", "G", "T", "T", "AG", "CT", "CG", "AT", "GT", "AC",
    "CGT", "AGT", "ACT", "ACG", "ACGT", "-", "-",
))))
COMPLEMENT = dict(zip("ACGTURYSWKMBDHVN-.", "TGCAAYRSWMKVHDBN-."))


def compatible(a: str, b: str, mode: AmbigMode) -> bool:
    if mode is AmbigMode.NONE:
        return a.replace("U", "T") == b.replace("U", "T")
    if mode is AmbigMode.QUERY and b not in "ACGTU-.":
        return False
    return bool(IUPAC[a] & IUPAC[b])


def oracle(name: str, sequence: str, query: SearchQuery) -> list[Match]:
    n, m = len(sequence), len(query.pattern)
    patterns = [("+", query.pattern)]
    if query.revcomp:
        patterns.append(("-", "".join(COMPLEMENT[c] for c in reversed(query.pattern))))
    result = []
    for strand, pattern in patterns:
        for pos in range(n if query.circular else max(0, n - m + 1)):
            target = "".join(sequence[(pos + i) % n] for i in range(m))
            if all(compatible(a, b, query.ambig_mode) for a, b in zip(pattern, target)):
                end = pos + m - 1
                result.append(Match(name, strand, pos + 1, end % n + 1,
                                    target, end >= n))
    return result


@pytest.fixture(scope="module")
def indexed(tmp_path_factory: pytest.TempPathFactory) -> tuple[GenomeIndex, dict[str, str]]:
    rng = random.Random(78)
    refs = {
        "canonical": "".join(rng.choices("ACGTU", k=333)),
        "mixed": "ACGTTGCA" + "NNRY-." * 5 + "ATGC" * 7 + "N" * 30 + "TTACG",
        "repeats": "ATGC" * 21,
        "tiny": "ACG",
        "empty": "",
        "unknown": "N" * 28,
    }
    work = tmp_path_factory.mktemp("indexed")
    source = work / "ref.fa.gz"
    with gzip.open(source, "wt") as out:
        for name, seq in refs.items():
            out.write(f">{name} description\n")
            for i in range(0, len(seq), 17):
                out.write(seq[i:i + 17].lower() + "\n")
    path = build_index(source, work / "ref.sgi")
    source.unlink()  # Index must be a self-contained reference snapshot.
    return GenomeIndex(path), refs


def test_rolling() -> None:
    with memoryview(b"ATGCGTACNATGCGTAC") as view:
        assert list(rolling_keys(view)) == [(0, 0x39b1), (9, 0x39b1)]


@pytest.mark.parametrize("pattern", ["ATGNNRYC", "RNY", "NNNNNNNN", "ACGT", "-", "ATGCATGC"])
def test_key_ranges_exhaustive(pattern: str) -> None:
    for mode in AmbigMode:
        ranges = key_ranges(compile_pattern(pattern, mode))
        actual = {key for a, b in ranges for key in range(a, b)}
        expected = {i for i, chars in enumerate(itertools.product("ACGT", repeat=8))
                    if all(compatible(a, b, mode) for a, b in zip(pattern, chars))}
        assert actual == expected


@pytest.mark.parametrize("mode", list(AmbigMode))
@pytest.mark.parametrize("circular", [False, True])
def test_differential(indexed: tuple[GenomeIndex, dict[str, str]],
                      mode: AmbigMode, circular: bool) -> None:
    index, refs = indexed
    rng = random.Random(3)
    patterns = ["A", "ATGC", "ATGCATGC", "ATGCATGCATGC", "N", "N" * 8,
                "NNRY", "-.", "U", "RYACGTAC", "ATGCATGCATGCATGCATGC",
                "ACGACGACG", "GAC", "ATGNNRYC", "ATGC" * 13]
    patterns += ["".join(rng.choices("ACGTRYN-.", k=m)) for m in (3, 6, 8, 9, 17)]
    for pattern in patterns:
        query = SearchQuery(pattern, revcomp=True, circular=circular, ambig_mode=mode)
        expected = [hit for name, seq in refs.items() for hit in oracle(name, seq, query)]
        assert list(index.search(query)) == expected, (pattern, mode, circular)
        assert index.count(query) == len(expected)


def test_region_and_limit(indexed: tuple[GenomeIndex, dict[str, str]]) -> None:
    index, refs = indexed
    query = SearchQuery("ATGC", revcomp=True)
    expected = [hit for hit in oracle("repeats", refs["repeats"], query)
                if 5 <= hit.start <= 42]
    assert list(index.search(query, record="repeats", start=5, end=42)) == expected
    assert index.count(query, record="repeats", start=5, end=42) == len(expected)
    assert list(index.search(query, record="repeats", start=5, end=42, limit=3)) == expected[:3]
    assert list(index.search(query, limit=0)) == []
    assert index.fetch("tiny", 1, 3) == "ACG"
    with pytest.raises(ValueError):
        list(index.search(query, record="tiny", end=5))
    with pytest.raises(ValueError):
        list(index.search(SearchQuery("MTE", sequence_type=SequenceType.AMINO_ACID)))
    with pytest.raises(ValueError):
        list(index.search(SearchQuery("")))


def test_integrity_and_failed_build(tmp_path: Path) -> None:
    source = tmp_path / "ref.fa"
    source.write_text(">chr\nATGCATGCATGC\n")
    path = build_index(source, tmp_path / "ref.sgi")
    index = GenomeIndex(path)
    index.verify()
    with pytest.raises(FileExistsError):
        build_index(source, path)
    with (path / "0" / "sequence.bin").open("r+b") as handle:
        handle.write(b"C")
    with pytest.raises(ValueError, match="checksum"):
        index.verify()
    source.write_text(">chr\nABCX\n")
    failed = tmp_path / "failed.sgi"
    with pytest.raises(ValueError):
        build_index(source, failed)
    assert not failed.exists()
    assert not list(tmp_path.glob(".failed.sgi.building-*"))


def test_cli(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source, path = tmp_path / "ref.fa", tmp_path / "ref.sgi"
    source.write_text(">chr\nATGCATGC\n")
    assert main(["build-index", str(source), str(path)]) == 0
    assert main(["verify-index", str(path)]) == 0
    assert main(["ATGC", str(path), "--count"]) == 0
    assert capsys.readouterr().out == "2\n"
    assert main(["ATGC", str(path), "--region", "chr:5-8", "--with-header"]) == 0
    assert capsys.readouterr().out == "record\tstrand\tstart\tend\tmatched\tcircular\nchr\t+\t5\t8\tATGC\tfalse\n"
    assert main(["ATGC", str(path), "--jobs", "2"]) == 1
