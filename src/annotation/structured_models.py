"""Structured gene and transcript annotation models.

GenomicInterval uses genomic 0-based, half-open coordinates. TranscriptInterval
is a distinct coordinate type for spliced transcript space.
"""
from __future__ import annotations

from dataclasses import dataclass

from .models import AnnotationProvenance, GenomicInterval, SUPPORTED_ASSEMBLY


@dataclass(frozen=True, order=True)
class TranscriptInterval:
    """0-based, half-open coordinates on a spliced transcript."""

    start: int
    end: int

    def __post_init__(self) -> None:
        if isinstance(self.start, bool) or not isinstance(self.start, int):
            raise TypeError("transcript start must be an integer")
        if isinstance(self.end, bool) or not isinstance(self.end, int):
            raise TypeError("transcript end must be an integer")
        if self.start < 0 or self.end <= self.start:
            raise ValueError("transcript interval must be non-empty and non-negative")


@dataclass(frozen=True)
class GenomicFeature:
    """A generic annotation feature with explicit genomic coordinates."""

    feature_id: str
    feature_type: str
    interval: GenomicInterval
    source: str = "GENCODE"
    score: str = "."
    frame: str = "."
    attributes: tuple[tuple[str, str], ...] = ()
    provenance: AnnotationProvenance | None = None
    transcript_interval: TranscriptInterval | None = None

    def __post_init__(self) -> None:
        if not self.feature_id or not self.feature_id.strip():
            raise ValueError("feature_id must be non-empty")
        if not self.feature_type or not self.feature_type.strip():
            raise ValueError("feature_type must be non-empty")

    def get(self, key: str, default: str | None = None) -> str | None:
        for attr_key, value in self.attributes:
            if attr_key == key:
                return value
        return default


@dataclass(frozen=True)
class Exon(GenomicFeature):
    """An exon in one specific transcript."""


@dataclass(frozen=True)
class Intron(GenomicFeature):
    """An intron in one specific transcript."""


@dataclass(frozen=True)
class CDS(GenomicFeature):
    """A coding-sequence segment represented in genomic coordinates."""


@dataclass(frozen=True)
class UTR(GenomicFeature):
    """A UTR segment; utr_type preserves 5-prime/3-prime distinctions."""

    utr_type: str = "UTR"


@dataclass(frozen=True)
class Transcript:
    """One transcript isoform belonging to exactly one gene."""

    transcript_id: str
    gene_id: str
    interval: GenomicInterval
    transcript_type: str | None = None
    transcript_name: str | None = None
    exons: tuple[Exon, ...] = ()
    introns: tuple[Intron, ...] = ()
    cds_features: tuple[CDS, ...] = ()
    utr_features: tuple[UTR, ...] = ()
    features: tuple[GenomicFeature, ...] = ()
    attributes: tuple[tuple[str, str], ...] = ()
    provenance: AnnotationProvenance | None = None

    def __post_init__(self) -> None:
        if not self.transcript_id or not self.transcript_id.strip():
            raise ValueError("transcript_id must be non-empty")
        if not self.gene_id or not self.gene_id.strip():
            raise ValueError("gene_id must be non-empty")
        for feature in (*self.exons, *self.introns, *self.cds_features,
                        *self.utr_features, *self.features):
            if feature.interval.chromosome != self.interval.chromosome:
                raise ValueError("transcript child chromosome does not match transcript")
            if feature.interval.assembly != self.interval.assembly:
                raise ValueError("transcript child assembly does not match transcript")
            if feature.interval.strand != self.interval.strand:
                raise ValueError("transcript child strand does not match transcript")


@dataclass(frozen=True)
class Gene:
    """A gene and all of its explicitly linked transcript isoforms."""

    gene_id: str
    interval: GenomicInterval
    gene_name: str | None = None
    gene_type: str | None = None
    transcripts: tuple[Transcript, ...] = ()
    attributes: tuple[tuple[str, str], ...] = ()
    provenance: AnnotationProvenance | None = None

    def __post_init__(self) -> None:
        if not self.gene_id or not self.gene_id.strip():
            raise ValueError("gene_id must be non-empty")
        transcript_ids = [tx.transcript_id for tx in self.transcripts]
        if len(transcript_ids) != len(set(transcript_ids)):
            raise ValueError("duplicate transcript identifier within gene")
        for transcript in self.transcripts:
            if transcript.gene_id != self.gene_id:
                raise ValueError("transcript gene_id does not match parent gene")
            if transcript.interval.chromosome != self.interval.chromosome:
                raise ValueError("transcript chromosome does not match parent gene")
            if transcript.interval.assembly != self.interval.assembly:
                raise ValueError("transcript assembly does not match parent gene")
            if transcript.interval.strand != self.interval.strand:
                raise ValueError("transcript strand does not match parent gene")
            if (transcript.interval.start < self.interval.start
                    or transcript.interval.end > self.interval.end):
                raise ValueError("transcript interval is outside parent gene interval")


@dataclass(frozen=True)
class AnnotationModels:
    """Complete result of building structured models from one GTF source."""

    genes: tuple[Gene, ...]
    features: tuple[GenomicFeature, ...]
    provenance: AnnotationProvenance
    assembly: str = SUPPORTED_ASSEMBLY

    def __post_init__(self) -> None:
        if self.assembly != SUPPORTED_ASSEMBLY:
            raise ValueError(f"unsupported assembly {self.assembly!r}")
        gene_ids = [gene.gene_id for gene in self.genes]
        if len(gene_ids) != len(set(gene_ids)):
            raise ValueError("duplicate gene identifier in annotation models")
        for gene in self.genes:
            if gene.interval.assembly != self.assembly:
                raise ValueError("gene assembly does not match annotation assembly")
