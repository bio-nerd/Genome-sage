"""Immutable data models for reference-aware genomic annotation.

Internal genomic intervals use 0-based, half-open coordinates. GTF parsing
must convert its 1-based, inclusive coordinates at the parser boundary.
"""
from __future__ import annotations

from dataclasses import dataclass
import re


SUPPORTED_ASSEMBLY = "GRCh38"
_VALID_STRANDS = {"+", "-"}


@dataclass(frozen=True)
class GenomicInterval:
    """A genomic interval using 0-based, half-open coordinates."""

    chromosome: str
    start: int
    end: int
    strand: str
    assembly: str = SUPPORTED_ASSEMBLY

    def __post_init__(self) -> None:
        if not self.chromosome or not self.chromosome.strip():
            raise ValueError("chromosome must be a non-empty string")
        if isinstance(self.start, bool) or not isinstance(self.start, int):
            raise TypeError("start must be an integer")
        if isinstance(self.end, bool) or not isinstance(self.end, int):
            raise TypeError("end must be an integer")
        if self.start < 0:
            raise ValueError("start must be non-negative")
        if self.end <= self.start:
            raise ValueError("end must be greater than start")
        if self.strand not in _VALID_STRANDS:
            raise ValueError("strand must be '+' or '-'")
        if self.assembly != SUPPORTED_ASSEMBLY:
            raise ValueError(
                f"unsupported assembly {self.assembly!r}; expected {SUPPORTED_ASSEMBLY}"
            )

    @property
    def length(self) -> int:
        """Return interval length in bases."""
        return self.end - self.start

    def overlaps(self, other: "GenomicInterval") -> bool:
        """Return whether two intervals overlap on the same reference."""
        if self.assembly != other.assembly or self.chromosome != other.chromosome:
            return False
        return max(self.start, other.start) < min(self.end, other.end)

    def overlap_length(self, other: "GenomicInterval") -> int:
        """Return the number of shared bases, or zero when disjoint."""
        if not self.overlaps(other):
            return 0
        return min(self.end, other.end) - max(self.start, other.start)


@dataclass(frozen=True)
class SequenceLocus:
    """Verified genomic location and orientation of an input sequence.

    start/end describe the covered reference interval, irrespective of whether
    the supplied sequence is in reference-forward or reverse-complement
    orientation. The sequence length must equal end - start.
    """

    chromosome: str
    start: int
    end: int
    assembly: str = SUPPORTED_ASSEMBLY
    sequence_orientation: str = "+"

    def __post_init__(self) -> None:
        if not self.chromosome or not self.chromosome.strip():
            raise ValueError("chromosome must be a non-empty string")
        if isinstance(self.start, bool) or not isinstance(self.start, int):
            raise TypeError("start must be an integer")
        if isinstance(self.end, bool) or not isinstance(self.end, int):
            raise TypeError("end must be an integer")
        if self.start < 0 or self.end <= self.start:
            raise ValueError("locus must be a non-empty, non-negative interval")
        if self.assembly != SUPPORTED_ASSEMBLY:
            raise ValueError(
                f"unsupported assembly {self.assembly!r}; expected {SUPPORTED_ASSEMBLY}"
            )
        if self.sequence_orientation not in _VALID_STRANDS:
            raise ValueError("sequence_orientation must be '+' or '-'")

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class AnnotationProvenance:
    """Identity and provenance of an external annotation dataset."""

    provider: str
    release: str
    assembly: str
    source_url: str
    filename: str
    sha256: str | None = None

    def __post_init__(self) -> None:
        for field_name in ("provider", "release", "source_url", "filename"):
            value = getattr(self, field_name)
            if not value or not value.strip():
                raise ValueError(f"{field_name} must be a non-empty string")
        if self.assembly != SUPPORTED_ASSEMBLY:
            raise ValueError(
                f"unsupported assembly {self.assembly!r}; expected {SUPPORTED_ASSEMBLY}"
            )
        if self.sha256 is not None and not re.fullmatch(r"[0-9a-fA-F]{64}", self.sha256):
            raise ValueError("sha256 must contain exactly 64 hexadecimal characters")
