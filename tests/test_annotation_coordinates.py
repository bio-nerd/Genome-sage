import pytest

from src.annotation.coordinates import (
    gtf_to_interval,
    interval_to_gtf,
    map_sequence_interval,
)
from src.annotation.models import AnnotationProvenance, GenomicInterval, SequenceLocus


def test_gtf_coordinates_convert_to_zero_based_half_open():
    interval = gtf_to_interval("chr1", 1001, 1200, "+")
    assert (interval.start, interval.end, interval.length) == (1000, 1200, 200)


def test_single_base_gtf_interval_keeps_length_one():
    interval = gtf_to_interval("chr1", 1, 1, "-")
    assert (interval.start, interval.end, interval.length) == (0, 1, 1)


def test_interval_round_trip_to_gtf_coordinates():
    original = GenomicInterval("chr2", 99, 100, "+")
    assert interval_to_gtf(original) == (100, 100)


def test_adjacent_intervals_do_not_overlap():
    left = GenomicInterval("chr1", 10, 20, "+")
    right = GenomicInterval("chr1", 20, 30, "+")
    assert not left.overlaps(right)
    assert left.overlap_length(right) == 0


def test_partial_overlap_length():
    left = GenomicInterval("chr1", 10, 25, "+")
    right = GenomicInterval("chr1", 20, 30, "-")
    assert left.overlaps(right)
    assert left.overlap_length(right) == 5


def test_different_chromosomes_do_not_overlap():
    left = GenomicInterval("chr1", 10, 30, "+")
    right = GenomicInterval("chr2", 10, 30, "+")
    assert not left.overlaps(right)


def test_reference_forward_sequence_maps_positive_and_negative_orfs():
    locus = SequenceLocus("chr7", 500000, 510000)
    positive = map_sequence_interval(100, 400, "+", locus)
    negative = map_sequence_interval(100, 400, "-", locus)
    assert (positive.start, positive.end, positive.strand) == (500100, 500400, "+")
    assert (negative.start, negative.end, negative.strand) == (500100, 500400, "-")


def test_reverse_oriented_input_reflects_interval_and_flips_strand():
    locus = SequenceLocus("chr7", 500000, 510000, sequence_orientation="-")
    mapped = map_sequence_interval(100, 400, "+", locus)
    assert (mapped.start, mapped.end, mapped.strand) == (509600, 509900, "-")


def test_reverse_oriented_input_maps_negative_orf_to_reference_positive():
    locus = SequenceLocus("chr7", 500000, 510000, sequence_orientation="-")
    mapped = map_sequence_interval(100, 400, "-", locus)
    assert (mapped.start, mapped.end, mapped.strand) == (509600, 509900, "+")


@pytest.mark.parametrize("start,end", [(-1, 10), (10, 10), (11, 10), (0, 10001)])
def test_invalid_local_interval_is_rejected(start, end):
    locus = SequenceLocus("chr1", 0, 10000)
    with pytest.raises(ValueError):
        map_sequence_interval(start, end, "+", locus)


def test_unsupported_assembly_is_rejected():
    with pytest.raises(ValueError, match="unsupported assembly"):
        SequenceLocus("chr1", 0, 100, assembly="GRCh37")


def test_invalid_gtf_coordinates_are_rejected():
    with pytest.raises(ValueError):
        gtf_to_interval("chr1", 0, 10, "+")


def test_provenance_requires_release_and_validates_checksum():
    provenance = AnnotationProvenance(
        provider="GENCODE",
        release="test-release",
        assembly="GRCh38",
        source_url="https://example.invalid/annotation.gtf.gz",
        filename="annotation.gtf.gz",
        sha256="a" * 64,
    )
    assert provenance.provider == "GENCODE"
    with pytest.raises(ValueError, match="sha256"):
        AnnotationProvenance(
            provider="GENCODE",
            release="test-release",
            assembly="GRCh38",
            source_url="https://example.invalid/annotation.gtf.gz",
            filename="annotation.gtf.gz",
            sha256="not-a-checksum",
        )
