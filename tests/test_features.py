import math

import pytest

from src.preprocessing import features as f


def test_reverse_complement_basic_and_iupac():
    assert f.reverse_complement("ATGC") == "GCAT"
    assert f.reverse_complement("AACGTT") == "AACGTT"  # palindromic
    assert f.reverse_complement("RYKMN") == "NKMRY"
    s = "ACGTRYSWKMBDHVN"
    assert f.reverse_complement(f.reverse_complement(s)) == s
    with pytest.raises(ValueError):
        f.reverse_complement("ATGZ")


def test_counts_and_content():
    assert f.nucleotide_counts("AACGTNR") == {"A": 2, "C": 1, "G": 1, "T": 1, "N": 1, "other_ambiguous": 1, "length": 7}
    assert f.gc_content("GGCC") == 1.0
    assert f.gc_content("ATAT") == 0.0
    assert f.gc_content("ACGT") == 0.5
    assert f.at_content("ACGT") == 0.5
    assert math.isclose(f.gc_content("GCNNNN"), 1.0)  # ambiguity excluded from denominator
    assert f.gc_content("NNNN") is None and f.at_content("") is None


def test_windowed_gc():
    w = f.windowed_gc("GGGGAAAA", window=4, step=4)
    assert w == [(0, 4, 1.0), (4, 8, 0.0)]
    assert f.windowed_gc("GC", window=10, step=5) == [(0, 2, 1.0)]  # shorter than window
    assert f.windowed_gc("", 4, 2) == []
    with pytest.raises(ValueError):
        f.windowed_gc("ACGT", 0, 1)


def test_gc_skew():
    assert f.gc_skew("GGGC") == 0.5
    assert f.gc_skew("CCCG") == -0.5
    assert f.gc_skew("AAAA") is None
    assert f.windowed_gc_skew("GGGGCCCC", 4, 4) == [(0, 4, 1.0), (4, 8, -1.0)]
    assert f.cumulative_gc_skew("GGGGCCCC", 4) == [(4, 4.0), (8, 0.0)]


def test_kmer_counts():
    assert f.kmer_counts("AAAA", 2) == {"AA": 3}
    assert f.kmer_counts("ACGT", 1) == {"A": 1, "C": 1, "G": 1, "T": 1}
    assert f.kmer_counts("ACNGT", 2) == {"AC": 1, "GT": 1}  # no k-mer spans N
    assert f.kmer_counts("AC", 3) == {}
    assert sum(f.kmer_counts("ACGTACGTTT", 3).values()) == 8
    for bad in (0, 13, 2.5):
        with pytest.raises(ValueError):
            f.kmer_counts("ACGT", bad)


def test_canonical_kmers_merge_reverse_complements():
    # AC and GT are reverse complements: both map to "AC".
    assert f.kmer_counts("ACGT", 2, canonical=True) == {"AC": 2, "CG": 1}


def test_kmer_frequencies_sum_to_one():
    freq = f.kmer_frequencies(f.kmer_counts("ACGTACGTAA", 2))
    assert math.isclose(sum(freq.values()), 1.0)
    assert f.kmer_frequencies(f.kmer_counts("A", 2)) == {}


def test_cpg_observed_expected():
    # seq CGCG: CpG=2, C=2, G=2, L=4 -> 2*4/(2*2) = 2.0
    assert f.cpg_observed_expected("CGCG") == 2.0
    assert f.cpg_observed_expected("AAAA") is None


def test_entropy_and_runs():
    assert math.isclose(f.shannon_entropy("ACGT"), 2.0)
    assert f.shannon_entropy("AAAA") == 0.0
    assert f.shannon_entropy("NNN") is None
    assert f.longest_run("ACCCGT", bases="ACGT") == ("C", 3, 1)
    assert f.longest_run("ACGT", bases="N") is None
    assert f.longest_run("ANNNNA", bases="N") == ("N", 4, 1)


def test_sequence_quality_flags():
    q = f.sequence_quality("A" * 30 + "N" * 10 + "ACGT" * 10)
    assert q["longest_homopolymer"]["length"] == 30 and q["longest_n_run"]["length"] == 10
    assert any("homopolymer" in x for x in q["flags"])
    assert any("ambiguity" in x.lower() for x in q["flags"])
    clean = f.sequence_quality("ACGT" * 30)
    assert clean["flags"] == [] and clean["ambiguous_fraction"] == 0.0
    assert any("Very short" in x for x in f.sequence_quality("ACGT")["flags"])
