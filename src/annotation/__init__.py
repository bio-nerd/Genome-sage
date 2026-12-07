"""Reference annotation foundations for GENOME-SAGE.

Phase 2 introduces reference-aware models and coordinate utilities here.
Sequence-level analysis remains in src.preprocessing and does not depend on
this package.
"""

from .coordinates import gtf_to_interval, interval_to_gtf, map_sequence_interval
from .download import download_gencode_human
from .gencode import GTFRecord, iter_gtf_records, parse_gtf, parse_gtf_attributes
from .index import GTFIntervalIndex
from .models import (
    AnnotationProvenance,
    GenomicInterval,
    SequenceLocus,
    SUPPORTED_ASSEMBLY,
)

__all__ = [
    "AnnotationProvenance",
    "GenomicInterval",
    "GTFRecord",
    "GTFIntervalIndex",
    "SequenceLocus",
    "SUPPORTED_ASSEMBLY",
    "download_gencode_human",
    "gtf_to_interval",
    "interval_to_gtf",
    "iter_gtf_records",
    "parse_gtf",
    "parse_gtf_attributes",
    "map_sequence_interval",
]
