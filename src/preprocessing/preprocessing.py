"""Normalisation and validation of raw DNA input into an analysis-ready sequence."""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from src.preprocessing.validation import (
    IUPAC_DNA,
    UNAMBIGUOUS,
    find_invalid_characters,
    first_invalid_positions,
)
from src.utils.exceptions import SequenceValidationError
from src.utils.logging_utils import get_logger

log = get_logger("preprocessing")

AMBIGUITY_POLICIES = ("keep", "mask_to_N", "reject")
_WHITESPACE = re.compile(r"\s+")
_DIGITS = re.compile(r"\d+")


@dataclass
class PreprocessedSequence:
    """Result of preprocessing. ``sequence`` is upper-case DNA (A,C,G,T + IUPAC) when valid."""

    sequence: str
    is_valid: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    converted_from_rna: bool = False
    soft_masked_fraction: float = 0.0  # fraction of input letters that were lower-case
    ambiguous_count: int = 0
    original_length: int = 0

    def require_valid(self) -> str:
        """Return the sequence or raise :class:`SequenceValidationError` listing all errors."""
        if not self.is_valid:
            raise SequenceValidationError("; ".join(self.errors))
        return self.sequence


def preprocess_sequence(
    raw: str,
    *,
    ambiguity_policy: str = "keep",
    strip_digits: bool = False,
    max_length: int | None = None,
) -> PreprocessedSequence:
    """Normalise and validate a raw DNA string.

    Steps: remove whitespace (and optionally digits, e.g. GenBank-style numbering);
    record soft-masking (lower case); upper-case; convert RNA ``U`` to ``T`` when the
    sequence contains U but no T; check the IUPAC DNA alphabet; apply the ambiguity policy
    (``keep``, ``mask_to_N`` or ``reject``); enforce ``max_length``.
    Invalid input yields ``is_valid=False`` with explicit error messages (never silent).
    """
    if ambiguity_policy not in AMBIGUITY_POLICIES:
        raise ValueError(f"ambiguity_policy must be one of {AMBIGUITY_POLICIES}, got {ambiguity_policy!r}")

    errors: list[str] = []
    warnings: list[str] = []

    text = raw or ""
    if strip_digits:
        text = _DIGITS.sub("", text)
    text = _WHITESPACE.sub("", text)
    original_length = len(text)

    if original_length == 0:
        return PreprocessedSequence("", False, ["Sequence is empty."], original_length=0)

    letters = [c for c in text if c.isalpha()]
    lower = sum(1 for c in letters if c.islower())
    soft_masked_fraction = lower / len(letters) if letters else 0.0
    if soft_masked_fraction > 0:
        warnings.append(
            f"{soft_masked_fraction:.1%} of letters were lower-case (soft-masked); case was ignored for analysis."
        )

    seq = text.upper()

    converted = False
    ignore = ""  # characters already explained by a more specific error (avoids overlapping messages)
    if "U" in seq:
        if "T" in seq:
            n_u, n_t = seq.count("U"), seq.count("T")
            first_u = seq.index("U") + 1
            errors.append(
                f"Sequence contains both T ({n_t:,}) and U ({n_u:,}) and cannot be classified as DNA or RNA; "
                f"first U at position {first_u}."
            )
            ignore = "U"  # U is not re-reported as an "invalid character"
        else:
            seq = seq.replace("U", "T")
            converted = True
            warnings.append("Sequence contained U (RNA); converted U to T and analysed as the DNA equivalent.")

    invalid = find_invalid_characters(seq, allow_ambiguous=True, ignore=ignore)
    if invalid:
        listing = ", ".join(f"{ch!r} x{n}" for ch, n in sorted(invalid.items()))
        positions = ", ".join(f"{pos}:{ch!r}" for pos, ch in first_invalid_positions(seq, True, 5, ignore=ignore))
        errors.append(f"Invalid DNA characters found ({listing}); first positions (1-based): {positions}.")

    ambiguous_count = sum(1 for c in seq if c in IUPAC_DNA and c not in UNAMBIGUOUS)
    if ambiguous_count and not errors:
        if ambiguity_policy == "reject":
            errors.append(f"{ambiguous_count} IUPAC ambiguity code(s) present and ambiguity_policy='reject'.")
        elif ambiguity_policy == "mask_to_N":
            seq = "".join(c if c in UNAMBIGUOUS else "N" for c in seq)
            warnings.append(f"{ambiguous_count} ambiguity code(s) were replaced with N.")
        else:
            warnings.append(f"{ambiguous_count} IUPAC ambiguity code(s) retained; they are excluded from GC/k-mer statistics.")

    if max_length is not None and len(seq) > max_length:
        errors.append(f"Sequence length {len(seq):,} exceeds the configured maximum of {max_length:,} nt.")

    is_valid = not errors
    if not is_valid:
        log.warning("Sequence rejected: %s", "; ".join(errors))
    return PreprocessedSequence(
        sequence=seq if is_valid else "",
        is_valid=is_valid,
        errors=errors,
        warnings=warnings,
        converted_from_rna=converted,
        soft_masked_fraction=soft_masked_fraction,
        ambiguous_count=ambiguous_count,
        original_length=original_length,
    )
