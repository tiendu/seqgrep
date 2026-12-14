# seqgrep

`seqgrep` searches nucleotide and amino-acid records in FASTA or FASTQ files.
It has no runtime dependencies outside the Python standard library.

## Persistent motif index (v0.5)

```bash
seqgrep build-index genome.fa.gz genome.sgi
seqgrep ATGNNRY genome.sgi --ambig-mode query --revcomp
seqgrep ATGC genome.sgi --region chr21:1000-2000 --count
```
See [indexed search documentation](docs/indexed-search.md) for the API and storage format.

The default is exact nucleotide search:

```bash
seqgrep ATG genome.fa
seqgrep ATGN genome.fa.gz --with-header
```

Choose how IUPAC nucleotide ambiguity is interpreted:

```bash
# Safe default for reference genomes: ambiguity only in the query
seqgrep ATGNNRY genome.fa --ambig-mode query

# Symmetric compatibility: ambiguity in both query and target
seqgrep AAAAA consensus.fa --ambig-mode both

# Backward-compatible alias for --ambig-mode query
seqgrep ATGNNRY genome.fa --ambig
```

Select amino-acid mode for proteins:

```bash
seqgrep MTEYK proteins.faa --format fasta --sequence-type amino-acid
seqgrep LVVVG proteins.fa.gz -t amino-acid --jobs 4
```

## Ambiguity modes

### `none` — exact nucleotide matching

This is the default:

```bash
seqgrep PATTERN INPUT
seqgrep PATTERN INPUT --ambig-mode none
```

IUPAC letters remain literal. For example, `N` matches only `N`. `T` and
`U` are treated as equivalent nucleotide spellings. The gap characters `-`
and `.` remain distinct.

### `query` — query-side IUPAC ambiguity

```bash
seqgrep PATTERN INPUT --ambig-mode query
seqgrep PATTERN INPUT --ambig
```

Ambiguity expands only in the query:

```text
query N  matches target A, C, G, or T
query R  matches target A or G
query A  does not match target N
query N  does not match target N
```

This is the recommended mode for assembled reference genomes. Target `N`
usually means that the reference base is unknown, not that every possible
query should be reported as a match. Long assembly gaps therefore produce no
false wildcard hits.

### `both` — symmetric IUPAC compatibility

```bash
seqgrep PATTERN INPUT --ambig-mode both
```

Ambiguity expands in both query and target. Two symbols match when their IUPAC
base sets overlap:

```text
query AAAAA  matches target NNANN
query NNNNN  matches target AAAAA
query R      matches target A or G
query A      matches target R or N
```

Use this mode for consensus sequences, degenerate references, uncertain base
calls, and compatibility questions. On whole reference genomes it may report
very large numbers of possible matches inside `N` blocks.

In both ambiguity modes, `-` and `.` are equivalent gap symbols. Gaps match
gaps but do not match nucleotide bases.

Supported nucleotide symbols:

```text
A  A                 B  C/G/T
C  C                 D  A/G/T
G  G                 H  A/C/T
T  T                 V  A/C/G
U  T                 N  A/C/G/T
R  A/G               -  gap
Y  C/T               .  gap
S  G/C
W  A/T
K  G/T
M  A/C
```

## Amino-acid mode

```bash
seqgrep PATTERN INPUT --sequence-type amino-acid
```

Protein search is exact. Supported symbols are:

```text
A C D E F G H I K L M N P Q R S T V W Y
B J Z X U O * - .
```

`B`, `J`, `Z`, and `X` are literal symbols. Protein ambiguity expansion is not
enabled, so `--ambig` and `--ambig-mode` are nucleotide-only.

## Execution and storage

For repeated nucleotide motif queries, build a persistent index once and search
its `.sgi` directory. Unindexed inputs use the shared native scanner:

```text
persistent nucleotide index  rolling 2-bit 8-mer / Shift-And key matching
raw exact nucleotide/protein native bytes.find
raw IUPAC nucleotide         fixed-width overlapping regex
raw input, jobs>1            same native kernels, bounded worker batches
```

Small raw records stay serial, even when multiple workers are requested.
Legacy packed-target representations have been removed. The 2-bit encoding
is used only for rolling nucleotide index keys.

## Features

- exact nucleotide search by default
- configurable IUPAC ambiguity: `none`, `query`, or `both`
- exact amino-acid search
- reverse-complement nucleotide search
- circular search, including patterns longer than the record
- FASTA and multiline FASTQ input
- plain text and gzip input
- overlapping matches
- persistent disk-backed nucleotide motif index
- bounded native-scan multiprocessing
- compact worker result transfer for repetitive queries
- TSV output with 1-based inclusive coordinates

## Usage

```text
seqgrep [-h]
        [-t {nucleotide,amino-acid}]
        [--ambig-mode {none,query,both}]
        [--ambig]
        [--revcomp]
        [--circular]
        [--with-header]
        [--format {auto,fasta,fastq}]
        [-j JOBS]
        [--chunk-size CHUNK_SIZE]
        [--record RECORD | --region RECORD:START-END]
        [--count] [--limit LIMIT]
        [--version]
        pattern input
```

Each match is a TSV row:

```text
record  strand  start  end  matched  circular
```

Coordinates are 1-based and inclusive. For a circular match crossing the
record boundary, `end` wraps and `circular` is `true`.

## Human chromosome smoke test

Extract a canonical pattern from a chromosome instead of sampling an assembly
`N` block:

```bash
pattern=$(
  gzip -cd chr21.fa.gz |
  awk '!/^>/{printf "%s", $0}' |
  tr '[:lower:]' '[:upper:]' |
  grep -oE '[ACGT]{32}' |
  head -n 1
)
```

Compare serial and multiprocessing output:

```bash
seqgrep "$pattern" chr21.fa.gz --jobs 1 > serial.tsv
seqgrep "$pattern" chr21.fa.gz --jobs 4 --chunk-size 5000000 > parallel.tsv
diff -u serial.tsv parallel.tsv
```

Test query-side ambiguity while ignoring target `N` regions:

```bash
ambig="${pattern:0:8}NNNN${pattern:12}"
seqgrep "$ambig" chr21.fa.gz \
  --ambig-mode query \
  --jobs 4 \
  --chunk-size 5000000
```

Test symmetric ambiguity explicitly:

```bash
seqgrep AAAAA chr21.fa.gz --ambig-mode both
```

Be aware that this may report many possible matches inside unknown target
regions.

## Development

```bash
make install
make check
```

Individual checks:

```bash
make test
make lint
make format-check
make typecheck
```

## Internal organization

```text
alphabets.py     symbol tables, validation, compatibility masks
scan.py          native exact/IUPAC scan, bounded multiprocessing
planner.py       raw-input matcher configuration
index/keys.py     rolling keys and Shift-And key matching
index/storage.py  disk-backed reference and postings
index/search.py   indexed positional reconstruction and API
```
