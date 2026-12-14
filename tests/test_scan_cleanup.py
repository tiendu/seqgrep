"""Regression checks for the shared non-indexed scanner and chunk ownership."""
from __future__ import annotations

import pytest

from seqgrep.models import AmbigMode, Match, SearchQuery, SequenceRecord, SequenceType
from seqgrep.planner import SearchPlanner
from test_indexed import oracle


@pytest.mark.parametrize("mode", list(AmbigMode))
@pytest.mark.parametrize("circular", [False, True])
def test_raw_scanners_against_oracle(mode: AmbigMode, circular: bool) -> None:
    record = SequenceRecord("mixed", "ACGTUATGCNNRY-.ATGCATGC")
    for pattern in ("ATGC", "A.N", "RY", "U", "N" * 8, "ATGC" * 8):
        query = SearchQuery(pattern, revcomp=True, circular=circular, ambig_mode=mode)
        expected = oracle(record.name, record.sequence, query)
        assert list(SearchPlanner().plan(query, 1, 8).matcher.search(record, query)) == expected
        # Exercise serial fallback even when multiple workers are requested.
        assert list(SearchPlanner().plan(query, 2, 1000).matcher.search(record, query)) == expected


@pytest.mark.parametrize("mode", list(AmbigMode))
@pytest.mark.parametrize("circular", [False, True])
def test_parallel_chunk_boundaries(mode: AmbigMode, circular: bool) -> None:
    record = SequenceRecord("mixed", "ACGTUATGCNNRY-.ATGCATGC")
    query = SearchQuery("ATGC" if mode is AmbigMode.NONE else "ATGN",
                        revcomp=True, circular=circular, ambig_mode=mode)
    expected = oracle(record.name, record.sequence, query)
    for chunk_size in (1, 7):
        matcher = SearchPlanner().plan(query, 2, chunk_size).matcher
        assert list(matcher.search(record, query)) == expected


def test_parallel_multiwrap() -> None:
    record = SequenceRecord("tiny", "ATG")
    query = SearchQuery("ATGATGAT", circular=True, revcomp=True)
    expected = oracle(record.name, record.sequence, query)
    assert list(SearchPlanner().plan(query, 2, 1).matcher.search(record, query)) == expected


def test_protein_parallel_and_overlaps() -> None:
    record = SequenceRecord("protein", "AAAAAABXAAA")
    query = SearchQuery("AAA", sequence_type=SequenceType.AMINO_ACID)
    expected = [Match("protein", "+", p, p + 2, "AAA") for p in (1, 2, 3, 4, 9)]
    for workers in (1, 2):
        assert list(SearchPlanner().plan(query, workers, 2).matcher.search(record, query)) == expected


def test_empty_and_invalid_input() -> None:
    for workers in (1, 2):
        query = SearchQuery("A")
        matcher = SearchPlanner().plan(query, workers, 1).matcher
        assert list(matcher.search(SequenceRecord("empty", ""), query)) == []
        with pytest.raises(ValueError):
            list(matcher.search(SequenceRecord("invalid", "ACX"), query))
        with pytest.raises(ValueError):
            list(matcher.search(SequenceRecord("ok", "AC"), SearchQuery("")))
