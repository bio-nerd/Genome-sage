"""Reference annotation foundations for GENOME-SAGE.

Phase 2 introduces reference-aware models and coordinate utilities here.
Sequence-level analysis remains in src.preprocessing and does not depend on
this package.
"""

from .builder import build_annotation, build_gene_models
from .coordinates import gtf_to_interval, interval_to_gtf, map_sequence_interval
from .download import download_gencode_human
from .gencode import GTFRecord, iter_gtf_records, parse_gtf, parse_gtf_attributes
from .index import GTFIntervalIndex
from .models import (
    AnnotationProvenance, GenomicInterval, SequenceLocus, SUPPORTED_ASSEMBLY,
)
from .structured_models import (
    AnnotationModels, CDS, Exon, Gene, GenomicFeature, Intron, Transcript,
    TranscriptInterval, UTR,
)

__all__ = [
    "AnnotationModels", "AnnotationProvenance", "CDS", "Exon", "Gene",
    "GenomicFeature", "GenomicInterval", "GTFRecord", "GTFIntervalIndex",
    "Intron", "SequenceLocus", "SUPPORTED_ASSEMBLY", "Transcript",
    "TranscriptInterval", "UTR", "build_annotation", "build_gene_models",
    "download_gencode_human", "gtf_to_interval", "interval_to_gtf",
    "iter_gtf_records", "map_sequence_interval", "parse_gtf",
    "parse_gtf_attributes",
]
