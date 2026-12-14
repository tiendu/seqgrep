"""Repeatable synthetic warm-query comparison; no third-party dependencies."""
from __future__ import annotations

import argparse
import random
import statistics
import tempfile
import time
from pathlib import Path

from seqgrep.index import GenomeIndex, build_index
from seqgrep.models import SearchQuery


def native(sequence: str, pattern: str) -> list[int]:
    starts = []
    cursor = 0
    while (pos := sequence.find(pattern, cursor)) >= 0:
        starts.append(pos + 1)
        cursor = pos + 1
    return starts


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bases", type=int, default=10_000)
    parser.add_argument("--queries", type=int, default=100)
    parser.add_argument("--repetitive", action="store_true")
    args = parser.parse_args()
    if args.bases < 64 or args.queries < 1:
        parser.error("Require at least 64 bases and one query")
    rng = random.Random(42)
    sequence = (("ATGC" * ((args.bases + 3) // 4))[:args.bases] if args.repetitive
                else "".join(rng.choices("ACGT", k=args.bases)))
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        source = root / "reference.fa"
        with source.open("w", encoding="ascii") as out:
            out.write(">chr\n")
            for i in range(0, len(sequence), 80):
                out.write(sequence[i:i + 80] + "\n")
        start = time.perf_counter()
        path = build_index(source, root / "reference.sgi")
        build = time.perf_counter() - start
        size = sum(p.stat().st_size for p in path.rglob("*") if p.is_file())
        index = GenomeIndex(path)
        print(f"bases={args.bases:,} build_s={build:.6f} index_bytes={size:,}")
        print("bp\tnative_median_us\tindex_median_us\tindex_count_median_us")
        for m in (4, 6, 8, 12, 16, 20, 32, 50, 64):
            patterns = []
            for j in range(args.queries):
                pos = rng.randrange(len(sequence) - m + 1)
                patterns.append(sequence[pos:pos + m] if j % 2 == 0
                                else "".join(rng.choices("ACGT", k=m)))
            native_times, index_times, count_times = [], [], []
            for pattern in patterns:
                query = SearchQuery(pattern)
                start = time.perf_counter_ns()
                expected = native(sequence, pattern)
                native_times.append(time.perf_counter_ns() - start)
                start = time.perf_counter_ns()
                actual = [hit.start for hit in index.search(query)]
                index_times.append(time.perf_counter_ns() - start)
                start = time.perf_counter_ns()
                count = index.count(query)
                count_times.append(time.perf_counter_ns() - start)
                assert actual == expected and count == len(expected), pattern
            medians = [statistics.median(times) / 1000
                       for times in (native_times, index_times, count_times)]
            print(f"{m}\t" + "\t".join(f"{value:.2f}" for value in medians))


if __name__ == "__main__":
    main()
