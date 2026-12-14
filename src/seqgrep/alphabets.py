from __future__ import annotations

from collections.abc import Mapping

# ---------------------------------------------------------------------------
# Shared normalization and validation
# ---------------------------------------------------------------------------


def normalize_symbols(seq: str) -> str:
    """Remove whitespace and normalize biological symbols to uppercase."""
    return "".join(seq.split()).upper()


def _validate_symbols(
    normalized: str,
    codes: Mapping[str, int],
    *,
    alphabet_name: str,
) -> None:
    """Validate symbols without allocating a full encoded sequence."""
    invalid = set(normalized).difference(codes)
    if not invalid:
        return

    for position, symbol in enumerate(normalized, start=1):
        if symbol in invalid:
            raise ValueError(
                f"Unsupported {alphabet_name} symbol {symbol!r} at position {position}"
            )

    raise AssertionError("Invalid symbol set was unexpectedly empty")


# ---------------------------------------------------------------------------
# Nucleotide alphabet
# ---------------------------------------------------------------------------

NUCLEOTIDE_2BIT_CODES: dict[str, int] = {
    "A": 0b00,
    "C": 0b01,
    "G": 0b10,
    "T": 0b11,
    "U": 0b11,
}

# Exact mode keeps ambiguity symbols literal. T and U deliberately share a
# code because this tool treats them as equivalent nucleotide spellings.
NUCLEOTIDE_EXACT_CODES: dict[str, int] = {
    "A": 0,
    "C": 1,
    "G": 2,
    "T": 3,
    "U": 3,
    "R": 4,
    "Y": 5,
    "S": 6,
    "W": 7,
    "K": 8,
    "M": 9,
    "B": 10,
    "D": 11,
    "H": 12,
    "V": 13,
    "N": 14,
    "-": 15,
    ".": 16,
}

A_MASK = 1 << NUCLEOTIDE_2BIT_CODES["A"]
C_MASK = 1 << NUCLEOTIDE_2BIT_CODES["C"]
G_MASK = 1 << NUCLEOTIDE_2BIT_CODES["G"]
T_MASK = 1 << NUCLEOTIDE_2BIT_CODES["T"]
GAP_MASK = 1 << 4

# Query-side ambiguity expands IUPAC symbols into the canonical bases they may
# represent. This is used by --ambig and --ambig-mode query/both.
NUCLEOTIDE_IUPAC_QUERY_MASKS: dict[str, int] = {
    "A": A_MASK,
    "C": C_MASK,
    "G": G_MASK,
    "T": T_MASK,
    "U": T_MASK,
    "R": A_MASK | G_MASK,
    "Y": C_MASK | T_MASK,
    "S": G_MASK | C_MASK,
    "W": A_MASK | T_MASK,
    "K": G_MASK | T_MASK,
    "M": A_MASK | C_MASK,
    "B": C_MASK | G_MASK | T_MASK,
    "D": A_MASK | G_MASK | T_MASK,
    "H": A_MASK | C_MASK | T_MASK,
    "V": A_MASK | C_MASK | G_MASK,
    "N": A_MASK | C_MASK | G_MASK | T_MASK,
    "-": GAP_MASK,
    ".": GAP_MASK,
}

# Query-only target semantics are deliberately asymmetric. Canonical bases
# produce singleton masks, while ambiguous bases produce zero and match
# nothing. Symmetric ambiguity uses NUCLEOTIDE_IUPAC_QUERY_MASKS for the target
# as well.
NUCLEOTIDE_IUPAC_TARGET_MASKS: dict[str, int] = {
    "A": A_MASK,
    "C": C_MASK,
    "G": G_MASK,
    "T": T_MASK,
    "U": T_MASK,
    "R": 0,
    "Y": 0,
    "S": 0,
    "W": 0,
    "K": 0,
    "M": 0,
    "B": 0,
    "D": 0,
    "H": 0,
    "V": 0,
    "N": 0,
    "-": GAP_MASK,
    ".": GAP_MASK,
}

NUCLEOTIDE_COMPLEMENT: dict[str, str] = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",
    "U": "A",
    "R": "Y",
    "Y": "R",
    "S": "S",
    "W": "W",
    "K": "M",
    "M": "K",
    "B": "V",
    "D": "H",
    "H": "D",
    "V": "B",
    "N": "N",
    "-": "-",
    ".": ".",
}


def nucleotide_exact_text(seq: str) -> str:
    """Return validated text used by the exact serial matcher."""
    normalized = normalize_symbols(seq)
    _validate_symbols(
        normalized,
        NUCLEOTIDE_EXACT_CODES,
        alphabet_name="nucleotide",
    )
    return normalized.replace("U", "T")


def reverse_complement_nucleotide(seq: str) -> str:
    """Return the reverse complement of an IUPAC nucleotide sequence."""
    normalized = normalize_symbols(seq)

    try:
        return "".join(NUCLEOTIDE_COMPLEMENT[symbol] for symbol in reversed(normalized))
    except KeyError as exc:
        raise ValueError(
            f"Unsupported nucleotide symbol {exc.args[0]!r} in reverse-complement pattern"
        ) from exc


# ---------------------------------------------------------------------------
# Amino-acid alphabet
# ---------------------------------------------------------------------------

# Twenty canonical residues plus common extended sequence symbols. B, J, Z,
# and X remain literal; protein ambiguity expansion is not enabled.
PROTEIN_SYMBOLS: tuple[str, ...] = tuple("ACDEFGHIKLMNPQRSTVWYBJZXUO*-.")
PROTEIN_CODES: dict[str, int] = {symbol: code for code, symbol in enumerate(PROTEIN_SYMBOLS)}


def protein_exact_text(seq: str) -> str:
    """Return validated normalized text for exact serial protein search."""
    normalized = normalize_symbols(seq)
    _validate_symbols(
        normalized,
        PROTEIN_CODES,
        alphabet_name="amino-acid",
    )
    return normalized
