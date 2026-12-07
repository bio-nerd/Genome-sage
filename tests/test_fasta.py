import pytest

from src.preprocessing.fasta import FastaRecord, format_fasta, parse_fasta, parse_fasta_bytes, parse_fasta_file
from src.utils.exceptions import FastaParseError


def test_multi_record_with_wrapping_and_crlf():
    text = ">a first record\r\nATGC\r\nGGCC\r\n\r\n>b\r\nTTTT\r\n"
    recs = parse_fasta(text)
    assert [r.id for r in recs] == ["a", "b"]
    assert recs[0].description == "first record" and recs[0].sequence == "ATGCGGCC"


@pytest.mark.parametrize("bad", ["", "   \n", "ATGC\n>a\nAT", ">\nATGC", ">a\n>b\nAT", ">a\nAT\n>a\nGC"])
def test_malformed_fasta_raises(bad):
    with pytest.raises(FastaParseError):
        parse_fasta(bad)


def test_comments_ignored():
    assert parse_fasta(";legacy\n>a\nAC")[0].sequence == "AC"


def test_bytes_and_bom_and_bad_encoding():
    assert parse_fasta_bytes(b"\xef\xbb\xbf>a\nAC")[0].id == "a"
    with pytest.raises(FastaParseError):
        parse_fasta_bytes(b"\xff\xfe\x00>a")


def test_roundtrip_and_file(tmp_path):
    recs = [FastaRecord("x", "desc", "ACGT" * 40), FastaRecord("y", "", "GG")]
    text = format_fasta(recs, width=60)
    assert max(len(line) for line in text.splitlines() if not line.startswith(">")) == 60
    path = tmp_path / "t.fa"
    path.write_text(text)
    assert parse_fasta_file(path) == recs
    with pytest.raises(FastaParseError):
        parse_fasta_file(tmp_path / "missing.fa")
