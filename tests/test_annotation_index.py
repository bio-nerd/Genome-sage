import pytest

from src.annotation.exceptions import AnnotationFormatError
from src.annotation.gencode import iter_gtf_records
from src.annotation.index import GTFIntervalIndex
from src.annotation.models import GenomicInterval


def _records(*rows):
    return list(iter_gtf_records([
        f'chr1\tGENCODE\t{feature}\t{start}\t{end}\t.\t{strand}\t.\t'
        f'gene_id "{gene}";'
        for feature, start, end, strand, gene in rows
    ]))


def test_index_returns_overlapping_records_in_stable_order():
    records = _records(
        ("gene", 101, 300, "+", "G1"),
        ("gene", 150, 180, "-", "G2"),
        ("transcript", 200, 250, "+", "T1"),
    )
    index = GTFIntervalIndex(records)
    hits = index.query(GenomicInterval("chr1", 160, 210, "+"))
    assert [r.get("gene_id") for r in hits] == ["G1", "G2", "T1"]


def test_index_handles_nested_intervals_and_prefix_maximum_end():
    records = _records(
        ("gene", 1, 1000, "+", "LONG"),
        ("gene", 100, 120, "+", "SHORT"),
        ("gene", 200, 250, "+", "MID"),
    )
    index = GTFIntervalIndex(records, feature="gene")
    hits = index.query(GenomicInterval("chr1", 900, 950, "+"))
    assert [r.get("gene_id") for r in hits] == ["LONG"]


def test_adjacent_intervals_do_not_overlap():
    index = GTFIntervalIndex(_records(("gene", 1, 10, "+", "G1")))
    assert index.query(GenomicInterval("chr1", 10, 20, "+")) == ()


def test_strand_filter_is_optional_and_exact():
    index = GTFIntervalIndex(_records(
        ("gene", 1, 100, "+", "PLUS"),
        ("gene", 1, 100, "-", "MINUS"),
    ))
    query = GenomicInterval("chr1", 10, 20, "+")
    assert len(index.query(query)) == 2
    assert [r.strand for r in index.query(query, strand="-")] == ["-"]


def test_feature_filter_can_be_applied_at_query_time():
    index = GTFIntervalIndex(_records(
        ("gene", 1, 100, "+", "G1"),
        ("transcript", 1, 100, "+", "T1"),
    ))
    assert len(index.query(GenomicInterval("chr1", 0, 5, "+"), feature="gene")) == 1


def test_index_feature_filter_reduces_index_contents():
    index = GTFIntervalIndex(
        _records(
            ("gene", 1, 100, "+", "G1"),
            ("transcript", 1, 100, "+", "T1"),
        ),
        feature="gene",
    )
    assert len(index) == 1


def test_unknown_chromosome_returns_no_hits():
    index = GTFIntervalIndex(_records(("gene", 1, 100, "+", "G1")))
    assert index.query(GenomicInterval("chr2", 0, 5, "+")) == ()


def test_unstranded_records_are_rejected_for_interval_index():
    records = list(iter_gtf_records([
        'chr1\tGENCODE\tregion\t1\t100\t.\t.\t.\tregion_id "R1";'
    ]))
    with pytest.raises(AnnotationFormatError, match="stranded"):
        GTFIntervalIndex(records)


def test_empty_index_is_valid():
    index = GTFIntervalIndex([])
    assert len(index) == 0
    assert index.chromosomes == ()
