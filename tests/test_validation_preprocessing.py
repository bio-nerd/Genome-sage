import pytest

from src.preprocessing.preprocessing import preprocess_sequence
from src.preprocessing.validation import find_invalid_characters, is_valid_dna
from src.utils.exceptions import SequenceValidationError


def test_valid_plain_sequence():
    r = preprocess_sequence("atgc\nATGC  \t")
    assert r.is_valid and r.sequence == "ATGCATGC"
    assert r.soft_masked_fraction == 0.5
    assert any("lower-case" in w for w in r.warnings)


def test_empty_is_invalid():
    r = preprocess_sequence("  \n ")
    assert not r.is_valid and "empty" in r.errors[0].lower()


def test_invalid_characters_reported_with_positions():
    r = preprocess_sequence("ATGXXC")
    assert not r.is_valid
    assert "'X' x2" in r.errors[0] and "4:'X'" in r.errors[0]
    with pytest.raises(SequenceValidationError):
        r.require_valid()


def test_rna_converted_with_warning():
    r = preprocess_sequence("AUGGCC")
    assert r.is_valid and r.sequence == "ATGGCC" and r.converted_from_rna
    assert any("RNA" in w for w in r.warnings)


def test_mixed_t_and_u_rejected():
    assert not preprocess_sequence("ATGU").is_valid


def test_digits_rejected_unless_stripped():
    assert not preprocess_sequence("1 atgc 5 gg").is_valid
    r = preprocess_sequence("1 atgc 5 gg", strip_digits=True)
    assert r.is_valid and r.sequence == "ATGCGG"


def test_ambiguity_policies():
    assert preprocess_sequence("ATRN", ambiguity_policy="keep").sequence == "ATRN"
    masked = preprocess_sequence("ATRN", ambiguity_policy="mask_to_N")
    assert masked.sequence == "ATNN" and masked.ambiguous_count == 2
    assert not preprocess_sequence("ATRN", ambiguity_policy="reject").is_valid
    with pytest.raises(ValueError):
        preprocess_sequence("ATGC", ambiguity_policy="bogus")


def test_max_length_enforced():
    r = preprocess_sequence("ACGT" * 10, max_length=39)
    assert not r.is_valid and "exceeds" in r.errors[0]
    assert preprocess_sequence("ACGT" * 10, max_length=40).is_valid


def test_alphabet_helpers():
    assert is_valid_dna("ACGTN") and not is_valid_dna("ACGTN", allow_ambiguous=False)
    assert not is_valid_dna("") and not is_valid_dna("ACGU")
    assert dict(find_invalid_characters("AXXZ")) == {"X": 2, "Z": 1}
