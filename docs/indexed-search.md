# Indexed motif search (v0.5)

Seqgrep's persistent index is designed for repeated short nucleotide motif queries
on relatively static references. It is an opt-in path: existing FASTA/FASTQ CLI
invocations and protein search use a shared native scanning kernel. No runtime
packages are required. Python 3.11+ is supported by design.

## Quick start

```sh
seqgrep build-index hg38.fa.gz hg38.sgi
seqgrep ATGCATGC hg38.sgi --with-header
seqgrep ATGNNRYC hg38.sgi --ambig-mode query --revcomp
seqgrep ATGC hg38.sgi --region chr21:15000000-15100000 --limit 100
seqgrep ATGCATGC hg38.sgi --record chr21 --count
seqgrep verify-index hg38.sgi
```

An indexed reference is a self-contained immutable snapshot of the input FASTA.
It does not need the original file at query time. Duplicate record names and
unsupported nucleotide characters are rejected during construction. Build to a
new path to refresh a reference. Do not modify or replace an index while it is
being read. A failed build removes its staging directory and does not publish
an incomplete index. Building requires a writable local filesystem.

Indexed mode uses a single process. `--jobs` must be 1, `--format` must be auto;
`--chunk-size` has no effect on indexed queries. Existing scanning mode is
available without an index. Exact scans use native bytes.find; IUPAC scans use
fixed-width overlapping regex with the same compatibility compiler as the index.
Parallel scans send bounded chunks with right context to workers. Legacy packed
target codecs have been removed; rolling 2-bit index keys are unchanged. Protein
and FASTQ are not indexed in this release. `--count` emits one
integer across the selected records and strands, and cannot be combined with
`--limit` or `--with-header`.

## Library API

```python
from seqgrep.index import GenomeIndex, build_index
from seqgrep.models import AmbigMode, SearchQuery

build_index("reference.fa", "reference.sgi")
index = GenomeIndex("reference.sgi")
query = SearchQuery("ATGNNRYC", revcomp=True, ambig_mode=AmbigMode.QUERY)

# Bounds filter match starts, not full containment. Coordinates are 1-based.
hits = index.search(query, record="chr21", start=1000, end=2000, limit=100)
try:
    for hit in hits:
        print(hit)
finally:
    hits.close()

count = index.count(query, record="chr21")
sequence = index.fetch("chr21", 1000, 2000)
```

Iterators own the record memory mappings and release them on exhaustion or
`close()`. A handle keeps only metadata; the OS page cache reuses mapped pages
across queries. Results retain the original TSV fields, record order, forward
strand before reverse strand, and ascending start position within each strand.
Palindromic motifs are reported on both strands when reverse search is requested,
matching legacy behavior. Circular match ends wrap; motifs longer than the
record are supported.

## Algorithm

* Fixed 8-mer keys (16 bits): A=0, C=1, G=2, T/U=3. Rolling construction uses
  `key = ((key << 2) | code) & 0xffff`. Noncanonical symbols reset the rolling key.
* Exact keys use direct-address lookup. Short canonical prefixes correspond to
  contiguous integer key ranges. Ambiguous prefixes are matched using an
  anchored Shift-And automaton over the implicit four-way key trie, pruning
  incompatible prefixes before descending. It never runs across the genome.
* Long motifs are covered by overlapping/nonoverlapping seeds of up to 8 bases.
  The seed with the smallest estimated posting count drives the candidate stream.
  Other seeds are checked at aligned offsets: singleton canonical seeds use
  binary-search membership in sorted postings; broad/exception-capable seeds
  use fixed-width compatibility verification against the snapshot to avoid
  materializing huge posting-list unions. These checks cover the entire motif.
* Posting lists are sorted. Compatible lists are lazily merged in start order;
  binary search restricts each list to the requested genomic interval.
* Every start with no full canonical 8-mer belongs to an exception interval,
  including noncanonical windows and terminal suffixes. Exceptional starts are
  checked only if a seed can match them; fixed-width overlapping native regex
  matches these ranges. Origin-crossing matches are checked separately. This
  preserves exact, query-only and symmetric IUPAC semantics, including gaps.
* Count-only canonical 8-mer queries use offset differences; single-seed regional
  counts use binary search without constructing Match objects.

## On-disk format v1

```text
reference.sgi/
  manifest.json       # version, reference provenance, ordered records, SHA-256
  0/                  # one directory per reference record
    sequence.bin      # normalized ASCII, preserves U and noncanonical symbols
    offsets.bin       # 65,537 little-endian uint64 posting offsets
    positions.bin     # contiguous little-endian uint32 starts, grouped by key
    exceptions.bin    # sorted disjoint [start,end) uint64 pairs
  1/ ...
```

Offsets count positions, not bytes. Positions are zero-based per record.
The 512 KiB offset table is per record, not per genome. Each canonical 8-mer
start consumes four bytes in the position store. Each exceptional span consumes
16 bytes; the reference snapshot consumes one byte per base. Metadata and
hashes add overhead. A mostly canonical 3.1 Gb genome thus needs roughly 15.5 GB
of disk for positions plus the reference, before exceptions and offset tables.
A large number of tiny contigs has disproportionate offset overhead. A single
record is limited to 2^32 bases. No compression is used yet.

Construction streams FASTA lines into normalized snapshot files, then makes
separate rolling passes to count and place postings. Python heap does not scale
with the number of postings, but the OS can cache mapped pages and the build
requires disk space and write bandwidth. An unusually long unwrapped FASTA line
also needs memory for that line. Files are size-checked when opening an index;
`verify-index` explicitly checks SHA-256 hashes. Full checksums are not calculated
on every query. This is not an adversarial or concurrent-writer file format.

## Current limits and next work

The indexed path is experimental until real-genome and full legacy regression
benchmarks are complete. A short or highly degenerate motif may require merging
many lists, and symmetric IUPAC queries over long unknown regions can return huge
numbers of hits. Regional bounds and result limits help, but do not eliminate
all work to initialize compatible lists. Cold disk reads and two-pass random
writes need measurement. This release does not implement edit distance,
mismatch tolerance, alignment, compressed postings, or an index for proteins.

Run the focused tests and a reproducible synthetic benchmark:

```sh
make install
.venv/bin/python -m pytest tests/test_indexed.py -q
.venv/bin/python benchmarks/benchmark_index.py --bases 10000 --queries 100
```

The benchmark reports build time, index bytes and repeated warm-ish query latency;
it is not a controlled cold-cache or competitive real-genome benchmark.
