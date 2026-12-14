from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence

from .cli import parse_args
from .models import AmbigMode, Match, SearchQuery, SequenceType
from .index import GenomeIndex, build_index


def print_match(hit: Match) -> None:
    print(
        f"{hit.record}\t{hit.strand}\t{hit.start}\t{hit.end}\t"
        f"{hit.matched}\t{str(hit.circular).lower()}"
    )


def run(args: argparse.Namespace) -> int:
    query = SearchQuery(
        pattern=args.pattern,
        revcomp=args.revcomp,
        circular=args.circular,
        ambig=args.ambig,
        sequence_type=SequenceType(args.sequence_type),
        ambig_mode=AmbigMode(args.ambig_mode),
    )
    if args.input.is_dir():
        return run_indexed(args, query)
    if args.record or args.region or args.count or args.limit is not None:
        raise ValueError("Indexed options require a persistent index directory")
    from .fastx import FastxReader
    from .planner import SearchPlanner

    plan = SearchPlanner().plan(query, args.jobs, args.chunk_size)
    reader = FastxReader(args.input, fmt=args.format)

    if args.with_header:
        print("record\tstrand\tstart\tend\tmatched\tcircular")

    for record in reader.read():
        for hit in plan.matcher.search(record, query):
            print_match(hit)

    return 0


def run_indexed(args: argparse.Namespace, query: SearchQuery) -> int:
    if args.jobs != 1:
        raise ValueError("Indexed search currently uses one process; omit --jobs")
    if args.format != "auto":
        raise ValueError("--format is not applicable to a persistent index")
    record, start, end = args.record, 1, None
    if args.region:
        if record is not None:
            raise ValueError("Use --record or --region, not both")
        try:
            record, interval = args.region.rsplit(":", 1)
            left, right = interval.split("-", 1)
            start, end = int(left), int(right)
        except ValueError as exc:
            raise ValueError("Region must be RECORD:START-END") from exc
        if not record:
            raise ValueError("Region requires a record name")
    index = GenomeIndex(args.input)
    if args.count:
        if args.limit is not None or args.with_header:
            raise ValueError("--count cannot be combined with --limit or --with-header")
        print(index.count(query, record=record, start=start, end=end))
        return 0
    hits = index.search(query, record=record, start=start, end=end, limit=args.limit)
    try:
        if args.with_header:
            print("record\tstrand\tstart\tend\tmatched\tcircular")
        for hit in hits:
            print_match(hit)
    finally:
        hits.close()
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    try:
        if arguments and arguments[0] in ("build-index", "verify-index"):
            command = arguments[0]
            parser = argparse.ArgumentParser(prog=f"seqgrep {command}")
            if command == "build-index":
                parser.add_argument("reference")
                parser.add_argument("destination")
                args = parser.parse_args(arguments[1:])
                build_index(args.reference, args.destination)
            else:
                parser.add_argument("index")
                args = parser.parse_args(arguments[1:])
                GenomeIndex(args.index).verify()
            return 0
        return run(parse_args(arguments))
    except (OSError, ValueError) as exc:
        print(f"seqgrep: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
