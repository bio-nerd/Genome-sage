import pytest

from src.annotation.builder import build_annotation
from src.annotation.exceptions import AnnotationFormatError, AssemblyMismatchError
from src.annotation.gencode import iter_gtf_records
from src.annotation.models import AnnotationProvenance, GenomicInterval
from src.annotation.structured_models import AnnotationModels, CDS, Gene, Transcript


PROVENANCE = AnnotationProvenance(
    provider="GENCODE", release="50", assembly="GRCh38",
    source_url="https://example.org/gencode.v50.annotation.gtf.gz",
    filename="gencode.v50.annotation.gtf.gz",
)


def row(feature, start, end, strand="+", attrs=None, seq="chr1"):
    attrs = attrs or 'gene_id "G1";'
    return f"{seq}\tGENCODE\t{feature}\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n"


def build(*rows):
    return build_annotation(iter_gtf_records(rows), PROVENANCE)


def test_gene_with_multiple_transcripts_preserves_isoforms_and_version_suffixes():
    result = build(
        row("gene", 100, 500, attrs='gene_id "ENSG1.9"; gene_name "GENE1"; gene_type "protein_coding";'),
        row("transcript", 100, 400, attrs='gene_id "ENSG1.9"; transcript_id "ENST1.2"; transcript_type "protein_coding";'),
        row("transcript", 120, 500, attrs='gene_id "ENSG1.9"; transcript_id "ENST1.8"; transcript_type "lncRNA";'),
        row("exon", 100, 200, attrs='gene_id "ENSG1.9"; transcript_id "ENST1.2"; exon_id "EX1.1";'),
        row("exon", 300, 400, attrs='gene_id "ENSG1.9"; transcript_id "ENST1.2"; exon_id "EX2.1";'),
        row("exon", 120, 250, attrs='gene_id "ENSG1.9"; transcript_id "ENST1.8"; exon_id "EX3.1";'),
        row("exon", 350, 500, attrs='gene_id "ENSG1.9"; transcript_id "ENST1.8"; exon_id "EX4.1";'),
    )
    gene = result.genes[0]
    assert gene.gene_id == "ENSG1.9"
    assert gene.gene_name == "GENE1"
    assert [tx.transcript_id for tx in gene.transcripts] == ["ENST1.2", "ENST1.8"]
    assert [len(tx.exons) for tx in gene.transcripts] == [2, 2]
    assert gene.transcripts[0].exons[0].feature_id == "EX1.1"


def test_positive_strand_transcript_relative_coordinates_and_derived_intron():
    result = build(
        row("gene", 100, 500),
        row("transcript", 100, 500, attrs='gene_id "G1"; transcript_id "T1";'),
        row("exon", 100, 150, attrs='gene_id "G1"; transcript_id "T1"; exon_id "E1";'),
        row("exon", 201, 250, attrs='gene_id "G1"; transcript_id "T1"; exon_id "E2";'),
    )
    tx = result.genes[0].transcripts[0]
    assert [(e.interval.start, e.interval.end) for e in tx.exons] == [(99, 150), (200, 250)]
    assert [(e.transcript_interval.start, e.transcript_interval.end) for e in tx.exons] == [(0, 51), (51, 101)]
    assert len(tx.introns) == 1
    assert (tx.introns[0].interval.start, tx.introns[0].interval.end) == (150, 200)


def test_negative_strand_transcript_order_is_reverse_genomic_order():
    result = build(
        row("gene", 100, 500, "-"),
        row("transcript", 100, 500, "-", 'gene_id "G1"; transcript_id "TNEG";'),
        row("exon", 100, 150, "-", 'gene_id "G1"; transcript_id "TNEG"; exon_id "LOW";'),
        row("exon", 300, 350, "-", 'gene_id "G1"; transcript_id "TNEG"; exon_id "HIGH";'),
    )
    tx = result.genes[0].transcripts[0]
    assert [e.feature_id for e in tx.exons] == ["HIGH", "LOW"]
    assert [(e.transcript_interval.start, e.transcript_interval.end) for e in tx.exons] == [(0, 51), (51, 102)]
    assert len(tx.introns) == 1
    assert (tx.introns[0].interval.start, tx.introns[0].interval.end) == (150, 299)
    assert tx.introns[0].interval.strand == "-"


def test_cds_and_utr_features_are_separate_and_keep_subtype():
    result = build(
        row("gene", 1, 300),
        row("transcript", 1, 300, attrs='gene_id "G1"; transcript_id "T1";'),
        row("exon", 1, 100, attrs='gene_id "G1"; transcript_id "T1"; exon_id "E1";'),
        row("exon", 201, 300, attrs='gene_id "G1"; transcript_id "T1"; exon_id "E2";'),
        row("CDS", 20, 80, attrs='gene_id "G1"; transcript_id "T1"; protein_id "P1";'),
        row("five_prime_UTR", 1, 19, attrs='gene_id "G1"; transcript_id "T1";'),
        row("three_prime_UTR", 81, 100, attrs='gene_id "G1"; transcript_id "T1";'),
    )
    tx = result.genes[0].transcripts[0]
    assert len(tx.cds_features) == 1 and isinstance(tx.cds_features[0], CDS)
    assert [u.utr_type for u in tx.utr_features] == ["five_prime_UTR", "three_prime_UTR"]
    assert tx.cds_features[0].transcript_interval is None


def test_missing_parent_transcript_is_not_silently_discarded():
    with pytest.raises(AnnotationFormatError, match="missing parent transcript"):
        build(row("gene", 1, 100), row("exon", 1, 10, attrs='gene_id "G1"; transcript_id "MISSING";'))


def test_missing_parent_gene_is_rejected():
    with pytest.raises(AnnotationFormatError, match="missing parent gene"):
        build(row("transcript", 1, 100, attrs='gene_id "NO_GENE"; transcript_id "T1";'))


def test_duplicate_gene_and_transcript_identifiers_are_rejected():
    with pytest.raises(AnnotationFormatError, match="duplicate gene_id"):
        build(row("gene", 1, 100), row("gene", 1, 100))
    with pytest.raises(AnnotationFormatError, match="duplicate transcript_id"):
        build(
            row("gene", 1, 100),
            row("transcript", 1, 100, attrs='gene_id "G1"; transcript_id "T1";'),
            row("transcript", 1, 100, attrs='gene_id "G1"; transcript_id "T1";'),
        )


def test_invalid_coordinates_and_mixed_chromosome_parent_are_rejected():
    with pytest.raises(AnnotationFormatError, match="invalid genomic interval"):
        build(row("gene", 0, 100))
    with pytest.raises(AnnotationFormatError, match="chromosome differs"):
        build(
            row("gene", 1, 100),
            row("transcript", 1, 100, attrs='gene_id "G1"; transcript_id "T1";'),
            row("exon", 1, 10, attrs='gene_id "G1"; transcript_id "T1";', seq="chr2"),
        )


def test_assembly_mismatch_is_rejected():
    other = AnnotationProvenance(
        provider="GENCODE", release="50", assembly="GRCh37",
        source_url="https://example.org/x", filename="x.gtf",
    )
    with pytest.raises(AssemblyMismatchError):
        build_annotation([], other, assembly="GRCh38")


def test_empty_input_produces_empty_models():
    result = build_annotation([], PROVENANCE)
    assert isinstance(result, AnnotationModels)
    assert result.genes == ()
    assert result.features == ()


def test_malformed_gtf_input_raises_instead_of_returning_partial_models():
    malformed = "chr1\tGENCODE\tgene\t1\t10\t.\t+\t.\n"
    with pytest.raises(ValueError, match="expected 9"):
        build_annotation(iter_gtf_records([malformed]), PROVENANCE)


def test_unknown_features_are_preserved_as_generic_features():
    result = build(
        row("gene", 1, 100),
        row("transcript", 1, 100, attrs='gene_id "G1"; transcript_id "T1";'),
        row("start_codon", 1, 3, attrs='gene_id "G1"; transcript_id "T1";'),
        row("custom_feature", 40, 50, attrs='gene_id "G1"; transcript_id "T1";'),
    )
    tx = result.genes[0].transcripts[0]
    assert [f.feature_type for f in tx.features] == ["start_codon", "custom_feature"]


def test_duplicate_transcript_identifiers_are_guarded_in_model_constructor():
    interval = GenomicInterval("chr1", 0, 10, "+")
    tx = Transcript("T1", "G1", interval)
    with pytest.raises(ValueError, match="duplicate transcript"):
        Gene("G1", interval, transcripts=(tx, tx))
