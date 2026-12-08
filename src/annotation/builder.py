"""Build structured gene/transcript models from parsed GTF records.

Parentage is established only from explicit GTF gene_id/transcript_id fields.
Coordinate overlap is used for containment validation, never to guess parentage.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable

from .exceptions import AnnotationFormatError, AssemblyMismatchError
from .gencode import GTFRecord
from .models import AnnotationProvenance, GenomicInterval, SUPPORTED_ASSEMBLY
from .structured_models import (
    AnnotationModels, CDS, Exon, Gene, GenomicFeature, Intron, Transcript,
    TranscriptInterval, UTR,
)


@dataclass
class _TranscriptRows:
    record: GTFRecord
    exons: list[GTFRecord]
    cds: list[GTFRecord]
    utr: list[GTFRecord]
    introns: list[GTFRecord]
    generic: list[GTFRecord]


_RECOGNIZED_TRANSCRIPT_FEATURES = {
    "exon", "CDS", "UTR", "five_prime_UTR", "three_prime_UTR", "intron",
}
_TRANSCRIPT_LEVEL_FEATURES = {"transcript", "mRNA"}


def _required(record: GTFRecord, key: str) -> str:
    value = record.get(key)
    if value is None or not value.strip():
        raise AnnotationFormatError(
            f"GTF line {record.line_number}: required attribute {key!r} is missing"
        )
    return value


def _interval(record: GTFRecord, assembly: str) -> GenomicInterval:
    try:
        return GenomicInterval(
            chromosome=record.seqname, start=record.start - 1,
            end=record.end, strand=record.strand, assembly=assembly,
        )
    except (TypeError, ValueError) as exc:
        raise AnnotationFormatError(
            f"GTF line {record.line_number}: invalid genomic interval: {exc}"
        ) from exc


def _feature_id(record: GTFRecord, parent_id: str, ordinal: int, assembly: str) -> str:
    interval = _interval(record, assembly)
    exon_id = record.get("exon_id")
    if exon_id:
        return exon_id
    for key in ("protein_id", "ccdsid", "feature_id"):
        value = record.get(key)
        if value:
            # These identifiers can recur on multiple segment rows.
            return f"{value}:{record.feature}:{interval.start}-{interval.end}"
    return f"{parent_id}:{record.feature}:{interval.start}-{interval.end}:{ordinal}"


def _make_feature(record, parent_id, ordinal, provenance, assembly):
    return GenomicFeature(
        feature_id=_feature_id(record, parent_id, ordinal, assembly),
        feature_type=record.feature, interval=_interval(record, assembly),
        source=record.source, score=record.score, frame=record.frame,
        attributes=record.attributes, provenance=provenance,
    )


def _assert_same_locus(child, parent, *, label, line_number):
    if child.assembly != parent.assembly:
        raise AssemblyMismatchError(f"GTF line {line_number}: {label} assembly differs from parent")
    if child.chromosome != parent.chromosome:
        raise AnnotationFormatError(f"GTF line {line_number}: {label} chromosome differs from parent")
    if child.strand != parent.strand:
        raise AnnotationFormatError(f"GTF line {line_number}: {label} strand differs from parent")
    if child.start < parent.start or child.end > parent.end:
        raise AnnotationFormatError(f"GTF line {line_number}: {label} interval is outside parent interval")


def _build_transcript(transcript_id, rows, gene_interval, provenance, assembly):
    tx_record = rows.record
    tx_interval = _interval(tx_record, assembly)
    _assert_same_locus(tx_interval, gene_interval, label="transcript", line_number=tx_record.line_number)

    def checked(records, label):
        result = []
        for record in records:
            interval = _interval(record, assembly)
            _assert_same_locus(interval, tx_interval, label=label, line_number=record.line_number)
            result.append((record, interval))
        return result

    exon_rows = checked(rows.exons, "exon")
    cds_rows = checked(rows.cds, "CDS")
    utr_rows = checked(rows.utr, "UTR")
    intron_rows = checked(rows.introns, "intron")
    generic_rows = checked(rows.generic, "transcript feature")

    # Transcript order is 5'->3': ascending genomic order on +, descending on -.
    exon_rows.sort(key=lambda item: (item[1].start, item[1].end), reverse=tx_interval.strand == "-")
    exons = []
    derived_introns = []
    cursor = 0
    previous = None

    for ordinal, (record, interval) in enumerate(exon_rows, start=1):
        if previous is not None:
            if tx_interval.strand == "+":
                gap_start, gap_end = previous.end, interval.start
            else:
                gap_start, gap_end = interval.end, previous.start
            if gap_end < gap_start:
                raise AnnotationFormatError(
                    f"GTF line {record.line_number}: exons overlap within transcript {transcript_id}"
                )
            if gap_end > gap_start:
                derived_introns.append(Intron(
                    feature_id=f"{transcript_id}:intron:{ordinal - 1}",
                    feature_type="intron",
                    interval=GenomicInterval(
                        tx_interval.chromosome, gap_start, gap_end,
                        tx_interval.strand, assembly,
                    ),
                    source="GENOME-SAGE-derived-from-exons",
                    provenance=provenance,
                ))
        exons.append(Exon(
            feature_id=_feature_id(record, transcript_id, ordinal, assembly),
            feature_type="exon", interval=interval, source=record.source,
            score=record.score, frame=record.frame, attributes=record.attributes,
            provenance=provenance,
            transcript_interval=TranscriptInterval(cursor, cursor + interval.length),
        ))
        cursor += interval.length
        previous = interval

    # Explicit intron rows are retained; otherwise derive gaps from this
    # transcript's own exon chain. Cross-feature overlap never establishes parentage.
    if intron_rows:
        introns = [
            Intron(
                feature_id=_feature_id(record, transcript_id, ordinal, assembly),
                feature_type="intron", interval=interval, source=record.source,
                score=record.score, frame=record.frame, attributes=record.attributes,
                provenance=provenance,
            )
            for ordinal, (record, interval) in enumerate(intron_rows, start=1)
        ]
    else:
        introns = derived_introns

    def require_exonic(record, interval, label):
        if not any(
            exon.interval.start <= interval.start and interval.end <= exon.interval.end
            for exon in exons
        ):
            raise AnnotationFormatError(
                f"GTF line {record.line_number}: {label} is not contained in an exon "
                f"of transcript {transcript_id}"
            )

    cds_features = []
    for ordinal, (record, interval) in enumerate(cds_rows, start=1):
        require_exonic(record, interval, "CDS")
        cds_features.append(CDS(
            feature_id=_feature_id(record, transcript_id, ordinal, assembly),
            feature_type="CDS", interval=interval, source=record.source,
            score=record.score, frame=record.frame, attributes=record.attributes,
            provenance=provenance,
        ))

    utr_features = []
    for ordinal, (record, interval) in enumerate(utr_rows, start=1):
        require_exonic(record, interval, "UTR")
        utr_features.append(UTR(
            feature_id=_feature_id(record, transcript_id, ordinal, assembly),
            feature_type=record.feature, interval=interval, source=record.source,
            score=record.score, frame=record.frame, attributes=record.attributes,
            provenance=provenance, utr_type=record.feature,
        ))

    generic_features = [
        _make_feature(record, transcript_id, ordinal, provenance, assembly)
        for ordinal, (record, _) in enumerate(generic_rows, start=1)
    ]
    return Transcript(
        transcript_id=transcript_id, gene_id=_required(tx_record, "gene_id"),
        interval=tx_interval,
        transcript_type=tx_record.get("transcript_type") or tx_record.get("transcript_biotype"),
        transcript_name=tx_record.get("transcript_name"),
        exons=tuple(exons), introns=tuple(introns),
        cds_features=tuple(cds_features), utr_features=tuple(utr_features),
        features=tuple(generic_features), attributes=tx_record.attributes,
        provenance=provenance,
    )


def build_annotation(
    records: Iterable[GTFRecord],
    provenance: AnnotationProvenance,
    *,
    assembly: str = SUPPORTED_ASSEMBLY,
) -> AnnotationModels:
    """Build structured models from GTF records using explicit parent IDs.

    All rows are consumed. Unsupported feature types are retained as generic
    features. Missing/duplicate IDs, missing parents and inconsistent loci fail.
    """
    if assembly != SUPPORTED_ASSEMBLY or provenance.assembly != assembly:
        raise AssemblyMismatchError(
            f"annotation assembly {assembly!r} and provenance assembly "
            f"{provenance.assembly!r} must both be {SUPPORTED_ASSEMBLY}"
        )

    gene_records = {}
    transcript_records = {}
    transcript_children = {}
    pending = defaultdict(list)
    top_level_features = []

    for record in records:
        interval = _interval(record, assembly)  # validates even generic rows
        feature = record.feature

        if feature == "gene":
            gene_id = _required(record, "gene_id")
            if gene_id in gene_records:
                raise AnnotationFormatError(
                    f"GTF line {record.line_number}: duplicate gene_id {gene_id!r}"
                )
            gene_records[gene_id] = record
            continue

        if feature in _TRANSCRIPT_LEVEL_FEATURES:
            _required(record, "gene_id")
            transcript_id = _required(record, "transcript_id")
            if transcript_id in transcript_records:
                raise AnnotationFormatError(
                    f"GTF line {record.line_number}: duplicate transcript_id {transcript_id!r}"
                )
            transcript_records[transcript_id] = record
            transcript_children[transcript_id] = _TranscriptRows(record, [], [], [], [], [])
            continue

        transcript_id = record.get("transcript_id")
        gene_id = record.get("gene_id")

        if feature in _RECOGNIZED_TRANSCRIPT_FEATURES:
            if not transcript_id or not transcript_id.strip():
                raise AnnotationFormatError(
                    f"GTF line {record.line_number}: {feature} record lacks transcript_id"
                )
            if not gene_id or not gene_id.strip():
                raise AnnotationFormatError(
                    f"GTF line {record.line_number}: {feature} record lacks gene_id"
                )
            if feature == "exon":
                bucket = "exons"
            elif feature == "CDS":
                bucket = "cds"
            elif feature in {"UTR", "five_prime_UTR", "three_prime_UTR"}:
                bucket = "utr"
            else:
                bucket = "introns"
            pending[transcript_id].append((record, bucket, gene_id))
            continue

        # Preserve unknown features rather than silently discarding them.
        if transcript_id:
            if not gene_id:
                raise AnnotationFormatError(
                    f"GTF line {record.line_number}: transcript feature lacks gene_id"
                )
            pending[transcript_id].append((record, "generic", gene_id))
        else:
            top_level_features.append(GenomicFeature(
                feature_id=_feature_id(
                    record, gene_id or record.seqname,
                    len(top_level_features) + 1, assembly,
                ),
                feature_type=feature, interval=interval, source=record.source,
                score=record.score, frame=record.frame, attributes=record.attributes,
                provenance=provenance,
            ))

    # Resolve parents after reading all rows; valid input ordering is unrestricted.
    for transcript_id, children in pending.items():
        if transcript_id not in transcript_records:
            first = children[0][0]
            raise AnnotationFormatError(
                f"GTF line {first.line_number}: missing parent transcript {transcript_id!r}"
            )
        tx_gene_id = _required(transcript_records[transcript_id], "gene_id")
        for record, bucket, child_gene_id in children:
            if child_gene_id != tx_gene_id:
                raise AnnotationFormatError(
                    f"GTF line {record.line_number}: gene_id does not match "
                    f"parent transcript {transcript_id!r}"
                )
            getattr(transcript_children[transcript_id], bucket).append(record)

    for transcript_id, record in transcript_records.items():
        parent_gene_id = _required(record, "gene_id")
        if parent_gene_id not in gene_records:
            raise AnnotationFormatError(
                f"GTF line {record.line_number}: transcript {transcript_id!r} "
                f"references missing parent gene {parent_gene_id!r}"
            )

    genes = []
    for gene_id, gene_record in gene_records.items():
        gene_interval = _interval(gene_record, assembly)
        txs = []
        for transcript_id, tx_record in transcript_records.items():
            if _required(tx_record, "gene_id") == gene_id:
                txs.append(_build_transcript(
                    transcript_id, transcript_children[transcript_id],
                    gene_interval, provenance, assembly,
                ))
        txs.sort(key=lambda tx: tx.transcript_id)
        genes.append(Gene(
            gene_id=gene_id, interval=gene_interval,
            gene_name=gene_record.get("gene_name"),
            gene_type=gene_record.get("gene_type") or gene_record.get("gene_biotype"),
            transcripts=tuple(txs), attributes=gene_record.attributes,
            provenance=provenance,
        ))

    genes.sort(key=lambda gene: (
        gene.interval.chromosome, gene.interval.start, gene.gene_id
    ))
    return AnnotationModels(
        genes=tuple(genes), features=tuple(top_level_features),
        provenance=provenance, assembly=assembly,
    )


build_gene_models = build_annotation
