import gzip

import pytest

from src.annotation.gencode import (
    iter_gtf_records,
    parse_gtf,
    parse_gtf_attributes,
)


def test_parse_gene_record_and_convert_coordinates():
    line = (
        'chr1\tHAVANA\tgene\t1001\t1200\t.\t+\t.\t'
        'gene_id "ENSG000001"; gene_name "GENE1"; gene_type "protein_coding";'
    )
    record = next(iter_gtf_records([line]))
    assert record.feature == "gene"
    assert record.get("gene_id") == "ENSG000001"
    assert record.get("gene_name") == "GENE1"
    assert (record.interval.start, record.interval.end, record.interval.length) == (
        1000, 1200, 200
    )


def test_duplicate_attributes_are_preserved():
    attrs = parse_gtf_attributes('gene_id "G1"; tag "basic"; tag "MANE_Select";')
    assert attrs == (("gene_id", "G1"), ("tag", "basic"), ("tag", "MANE_Select"))
    record = next(iter_gtf_records([
        'chr1\tX\ttranscript\t1\t10\t.\t-\t.\t'
        'gene_id "G1"; tag "basic"; tag "MANE_Select";'
    ]))
    assert record.get_all("tag") == ("basic", "MANE_Select")


def test_comments_and_blank_lines_are_skipped():
    records = list(iter_gtf_records(["##gtf-version 2.2\n", "\n"]))
    assert records == []


def test_attributes_can_contain_semicolon_inside_quotes():
    attrs = parse_gtf_attributes('note "alpha; beta"; gene_id "G1";')
    assert attrs[0] == ("note", "alpha; beta")


@pytest.mark.parametrize(
    "line, message",
    [
        ("chr1\tX\tgene\t1\t10\t.\t+\t.", "expected 9"),
        ("chr1\tX\tgene\t0\t10\t.\t+\t.\tgene_id \"G1\";", "coordinates"),
        ("chr1\tX\tgene\tx\t10\t.\t+\t.\tgene_id \"G1\";", "integers"),
        ("chr1\tX\tgene\t1\t10\t.\t?\t.\tgene_id \"G1\";", "strand"),
        ("chr1\tX\tgene\t1\t10\t.\t+\t9\tgene_id \"G1\";", "frame"),
        ("chr1\tX\tgene\t1\t10\t.\t+\t.\tgene_id G1;", "malformed"),
    ],
)
def test_malformed_gtf_records_raise_line_aware_errors(line, message):
    with pytest.raises(ValueError, match=message):
        list(iter_gtf_records([line]))


def test_unstranded_record_can_be_parsed_but_not_mapped_as_interval():
    record = next(iter_gtf_records([
        'chr1\tX\tregion\t1\t10\t.\t.\t.\tregion_id "R1";'
    ]))
    assert record.strand == "."
    with pytest.raises(ValueError, match="strand"):
        _ = record.interval


def test_parse_gzip_gtf_file(tmp_path):
    path = tmp_path / "tiny.gtf.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write('chr1\tX\tgene\t1\t10\t.\t+\t.\tgene_id "G1";\n')
    records = list(parse_gtf(path))
    assert len(records) == 1
    assert records[0].get("gene_id") == "G1"


def test_versioned_identifiers_are_not_modified():
    record = next(iter_gtf_records([
        'chr1\tX\ttranscript\t1\t10\t.\t+\t.\t'
        'gene_id "ENSG000001.7"; transcript_id "ENST000001.4";'
    ]))
    assert record.get("gene_id") == "ENSG000001.7"
    assert record.get("transcript_id") == "ENST000001.4"
