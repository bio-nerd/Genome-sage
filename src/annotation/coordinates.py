"""Coordinate conversion and mapping helpers for reference annotation."""
from __future__ import annotations

from .models import GenomicInterval, SequenceLocus


def gtf_to_interval(
    chromosome: str,
    start_1based: int,
    end_1based: int,
    strand: str,
    assembly: str = "GRCh38",
) -> GenomicInterval:
    """Convert a 1-based, inclusive GTF interval to 0-based, half-open form."""
    if isinstance(start_1based, bool) or not isinstance(start_1based, int):
        raise TypeError("GTF start must be an integer")
    if isinstance(end_1based, bool) or not isinstance(end_1based, int):
        raise TypeError("GTF end must be an integer")
    if start_1based < 1 or end_1based < start_1based:
        raise ValueError("GTF coordinates must satisfy 1 <= start <= end")
    return GenomicInterval(
        chromosome=chromosome,
        start=start_1based - 1,
        end=end_1based,
        strand=strand,
        assembly=assembly,
    )


def interval_to_gtf(interval: GenomicInterval) -> tuple[int, int]:
    """Convert a 0-based, half-open interval to 1-based, inclusive coordinates."""
    return interval.start + 1, interval.end


def map_sequence_interval(
    local_start: int,
    local_end: int,
    local_strand: str,
    locus: SequenceLocus,
) -> GenomicInterval:
    """Map an input-sequence interval to GRCh38 coordinates.

    local_start/local_end are 0-based, half-open coordinates on the supplied
    sequence. local_strand is relative to that supplied sequence. When the
    supplied sequence is reverse-complemented relative to the reference, the
    interval is reflected within the locus and its strand is flipped.
    """
    if isinstance(local_start, bool) or not isinstance(local_start, int):
        raise TypeError("local_start must be an integer")
    if isinstance(local_end, bool) or not isinstance(local_end, int):
        raise TypeError("local_end must be an integer")
    if local_start < 0 or local_end <= local_start or local_end > locus.length:
        raise ValueError("local interval must be non-empty and within the input sequence")
    if local_strand not in {"+", "-"}:
        raise ValueError("local_strand must be '+' or '-'")

    if locus.sequence_orientation == "+":
        genomic_start = locus.start + local_start
        genomic_end = locus.start + local_end
        genomic_strand = local_strand
    else:
        genomic_start = locus.end - local_end
        genomic_end = locus.end - local_start
        genomic_strand = "+" if local_strand == "-" else "-"

    return GenomicInterval(
        chromosome=locus.chromosome,
        start=genomic_start,
        end=genomic_end,
        strand=genomic_strand,
        assembly=locus.assembly,
    )
