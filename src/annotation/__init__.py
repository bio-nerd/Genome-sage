"""Reference annotation foundations for GENOME-SAGE.

Phase 2 introduces reference-aware models and coordinate utilities here.
Sequence-level analysis remains in src.preprocessing and does not depend on
this package.
"""

from .coordinates import gtf_to_interval, interval_to_gtf, map_sequence_interval
from .download import download_gencode_human
from .models import (
    AnnotationProvenance,
    GenomicInterval,
    SequenceLocus,
    SUPPORTED_ASSEMBLY,
)

__all__ = [
    "AnnotationProvenance",
    "GenomicInterval",
    "SequenceLocus",
    "SUPPORTED_ASSEMBLY",
    "download_gencode_human",
    "gtf_to_interval",
    "interval_to_gtf",
    "map_sequence_interval",
]
