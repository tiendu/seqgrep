"""Fixed 8-mer keys and anchored Shift-And over their four-letter alphabet."""
from __future__ import annotations

import re
from collections.abc import Iterator
from dataclasses import dataclass

from ..alphabets import (
    NUCLEOTIDE_2BIT_CODES,
    NUCLEOTIDE_EXACT_CODES,
    NUCLEOTIDE_IUPAC_QUERY_MASKS,
    NUCLEOTIDE_IUPAC_TARGET_MASKS,
)
from ..models import AmbigMode

K = 8
KEY_COUNT = 1 << (2 * K)
KEY_MASK = KEY_COUNT - 1
BASES = b"ACGT"
_CODE = bytes(NUCLEOTIDE_2BIT_CODES.get(chr(i), 255) for i in range(256))
ALPHABET = frozenset(NUCLEOTIDE_EXACT_CODES)


def rolling_keys(sequence: memoryview) -> Iterator[tuple[int, int]]:
    """Yield (zero-based start, key), never across a noncanonical symbol."""
    key = valid = 0
    for i, symbol in enumerate(sequence):
        code = _CODE[symbol]
        if code == 255:
            key = valid = 0
            continue
        key = ((key << 2) | code) & KEY_MASK
        valid += 1
        if valid >= K:
            yield i - K + 1, key


def compatible_symbols(symbol: str, mode: AmbigMode) -> bytes:
    if symbol not in ALPHABET:
        raise ValueError(f"Unsupported nucleotide symbol {symbol!r}")
    if mode is AmbigMode.NONE:
        code = NUCLEOTIDE_EXACT_CODES[symbol]
        return bytes(ord(s) for s, c in NUCLEOTIDE_EXACT_CODES.items() if c == code)
    query = NUCLEOTIDE_IUPAC_QUERY_MASKS[symbol]
    table = (NUCLEOTIDE_IUPAC_TARGET_MASKS if mode is AmbigMode.QUERY
             else NUCLEOTIDE_IUPAC_QUERY_MASKS)
    return bytes(ord(s) for s, mask in table.items() if query & mask)


def compile_pattern(pattern: str, mode: AmbigMode) -> tuple[bytes, ...]:
    if not pattern:
        raise ValueError("Pattern must not be empty")
    return tuple(compatible_symbols(s, mode) for s in pattern)


def regex_for(allowed: tuple[bytes, ...]) -> bytes:
    # Each position is a fixed-size character class. No variable-length matching.
    return b"".join(b"[" + re.escape(chars) + b"]" for chars in allowed)


def key_ranges(allowed: tuple[bytes, ...]) -> tuple[tuple[int, int], ...]:
    """Disjoint half-open ranges of full 8-mer keys matching an anchored prefix.

    Direct addressing for singleton canonical prefixes; otherwise run an anchored
    Shift-And automaton on the implicit four-way key trie. Reject failed prefixes
    before visiting descendants. U and T share one key.
    """
    m = len(allowed)
    if not 1 <= m <= K:
        raise ValueError("Key pattern length must be 1..8")
    choices = [tuple(i for i, base in enumerate(BASES) if base in chars)
               for chars in allowed]
    if any(not row for row in choices):
        return ()
    shift = 2 * (K - m)
    if all(len(row) == 1 for row in choices):
        key = 0
        for row in choices:
            key = (key << 2) | row[0]
        return ((key << shift, (key + 1) << shift),)
    masks = tuple(sum(1 << i for i, row in enumerate(choices) if code in row)
                  for code in range(4))
    ranges: list[tuple[int, int]] = []

    def visit(depth: int, key: int, state: int) -> None:
        if depth == m:
            lo, hi = key << shift, (key + 1) << shift
            if ranges and ranges[-1][1] == lo:
                ranges[-1] = (ranges[-1][0], hi)
            else:
                ranges.append((lo, hi))
            return
        # If all remaining positions allow every base, the entire subtree matches.
        if all(len(row) == 4 for row in choices[depth:]):
            bits = 2 * (K - depth)
            lo, hi = key << bits, (key + 1) << bits
            if ranges and ranges[-1][1] == lo:
                ranges[-1] = (ranges[-1][0], hi)
            else:
                ranges.append((lo, hi))
            return
        for code, mask in enumerate(masks):
            next_state = ((state << 1) | 1) & mask
            if next_state & (1 << depth):
                visit(depth + 1, (key << 2) | code, next_state)

    visit(0, 0, 0)
    return tuple(ranges)


@dataclass(frozen=True, slots=True)
class Seed:
    offset: int
    length: int
    ranges: tuple[tuple[int, int], ...]
    exceptional: bool
    regex: re.Pattern[bytes]
    overlapping: re.Pattern[bytes]

    @classmethod
    def compile(cls, offset: int, allowed: tuple[bytes, ...]) -> Seed:
        expression = regex_for(allowed)
        # Full canonical windows have a posting. Partial windows or patterns
        # accepting noncanonical symbols can also hit exceptional starts.
        exceptional = len(allowed) < K or any(
            any(symbol not in b"ACGTU" for symbol in chars) for chars in allowed
        )
        return cls(offset, len(allowed), key_ranges(allowed), exceptional,
                   re.compile(expression), re.compile(b"(?=" + expression + b")"))


def compile_seeds(allowed: tuple[bytes, ...]) -> tuple[Seed, ...]:
    """Cover the entire motif with as few anchored <=8-base seeds as possible."""
    m = len(allowed)
    if m <= K:
        return (Seed.compile(0, allowed),)
    starts = list(range(0, m - K + 1, K))
    if starts[-1] != m - K:
        starts.append(m - K)
    return tuple(Seed.compile(i, allowed[i:i + K]) for i in starts)
