from __future__ import annotations

from dataclasses import dataclass

from .models import AmbigMode, SearchQuery, SequenceMatcher, SequenceType
from .scan import NativeMatcher


@dataclass(frozen=True, slots=True)
class SearchPlan:
    matcher: SequenceMatcher


class SearchPlanner:
    """Select matching semantics and execution backend."""

    def plan(self, query: SearchQuery, jobs: int, chunk_size: int) -> SearchPlan:
        if jobs < 1:
            raise ValueError("jobs must be at least 1")
        if chunk_size < 1:
            raise ValueError("chunk_size must be at least 1")

        if query.sequence_type is SequenceType.AMINO_ACID:
            if query.ambig_mode is not AmbigMode.NONE:
                raise ValueError("--ambig-mode is only valid for nucleotide sequences")
            if query.revcomp:
                raise ValueError("--revcomp is only valid for nucleotide sequences")

        return SearchPlan(NativeMatcher(jobs, chunk_size))
