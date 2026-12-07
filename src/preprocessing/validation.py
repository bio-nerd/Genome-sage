"""DNA alphabet definitions and validation helpers (IUPAC nucleotide codes)."""
from __future__ import annotations

from collections import Counter

UNAMBIGUOUS = frozenset("ACGT")
# IUPAC ambiguity codes (N = any base).
AMBIGUOUS = frozenset("RYSWKMBDHVN")
IUPAC_DNA = UNAMBIGUOUS | AMBIGUOUS

# IUPAC complement table (RNA U is converted to T before this point).
COMPLEMENT = {
    "A": "T", "T": "A", "C": "G", "G": "C",
    "R": "Y", "Y": "R", "S": "S", "W": "W",
    "K": "M", "M": "K", "B": "V", "V": "B",
    "D": "H", "H": "D", "N": "N",
}


def find_invalid_characters(sequence: str, allow_ambiguous: bool = True, ignore: str = "") -> Counter:
    """Return counts of characters outside the permitted DNA alphabet (case-sensitive on upper-case input).

    Characters in ``ignore`` are not counted; callers use this for characters that have
    already been reported by a more specific message (e.g. ``U`` in mixed T/U input).
    """
    allowed = (IUPAC_DNA if allow_ambiguous else UNAMBIGUOUS) | frozenset(ignore)
    return Counter(ch for ch in sequence if ch not in allowed)


def first_invalid_positions(sequence: str, allow_ambiguous: bool = True, limit: int = 10,
                            ignore: str = "") -> list[tuple[int, str]]:
    """Return up to ``limit`` (1-based position, character) pairs for invalid characters (see ``ignore`` above)."""
    allowed = (IUPAC_DNA if allow_ambiguous else UNAMBIGUOUS) | frozenset(ignore)
    found: list[tuple[int, str]] = []
    for idx, ch in enumerate(sequence, start=1):
        if ch not in allowed:
            found.append((idx, ch))
            if len(found) >= limit:
                break
    return found


def is_valid_dna(sequence: str, allow_ambiguous: bool = True) -> bool:
    """True if ``sequence`` is non-empty and uses only permitted upper-case DNA characters."""
    if not sequence:
        return False
    allowed = IUPAC_DNA if allow_ambiguous else UNAMBIGUOUS
    return set(sequence) <= allowed
