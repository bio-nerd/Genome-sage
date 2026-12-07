import random

import pytest

from src.preprocessing.features import reverse_complement
from src.preprocessing.orf import FRAME_LABELS, STANDARD_CODE, STOP_CODONS, find_orfs, six_frame_summary, translate


def test_genetic_code():
    assert len(STANDARD_CODE) == 64 and STOP_CODONS == {"TAA", "TAG", "TGA"}
    assert translate("ATGTGGTAA") == "MW*"
    assert translate("ATGGCCNNNAAA") == "MAXK"
    assert translate("ATGAA") == "M"  # trailing partial codon ignored
    assert STANDARD_CODE["TGG"] == "W" and STANDARD_CODE["AAA"] == "K" and STANDARD_CODE["GGG"] == "G"


def test_forward_orf():
    orfs = find_orfs("ATGAAATAG", min_protein_length_aa=2)
    assert len(orfs) == 1
    o = orfs[0]
    assert (o.strand, o.frame, o.start, o.end) == ("+", "+1", 0, 9)
    assert (o.length_nt, o.length_aa, o.protein, o.stop_codon, o.complete) == (9, 2, "MK", "TAG", True)


def test_reverse_strand_orf_coordinates():
    seq = "CCC" + reverse_complement("ATGAAATAG") + "GG"
    o = find_orfs(seq, min_protein_length_aa=2)[0]
    assert o.strand == "-" and o.protein == "MK"
    assert (o.start, o.end) == (3, 12)
    assert reverse_complement(seq[o.start:o.end]) == "ATGAAATAG"


def test_frames_labelled():
    for shift in range(3):
        o = find_orfs("C" * shift + "ATGAAATAG", min_protein_length_aa=2)[0]
        assert o.frame == FRAME_LABELS[shift]


def test_min_length_filter_and_nested_start():
    seq = "ATGATGAAATAA"  # ATG ATG AAA TAA -> one ORF from the FIRST ATG, 3 aa
    assert find_orfs(seq, min_protein_length_aa=3)[0].protein == "MMK"
    assert find_orfs(seq, min_protein_length_aa=4) == []


def test_no_start_no_orf_and_partial_option():
    assert find_orfs("AAATTTGGGTAA", min_protein_length_aa=1) == []
    assert find_orfs("ATGAAACCC", min_protein_length_aa=1) == []
    p = find_orfs("ATGAAACCC", min_protein_length_aa=1, include_partial=True)
    assert len(p) == 1 and not p[0].complete and p[0].stop_codon is None and p[0].protein == "MKP"


def test_strand_selection_and_default_start():
    assert find_orfs("GTGAAATAG", min_protein_length_aa=2) == []  # GTG is not a default start
    assert find_orfs(reverse_complement("ATGAAATAG"), min_protein_length_aa=2, strands=("+",)) == []


def test_ambiguity_blocks_start_and_stop():
    assert find_orfs("ATGNAATAG", min_protein_length_aa=2)[0].protein == "MX"
    assert find_orfs("ANGAAATAG", min_protein_length_aa=1) == []


def test_input_validation():
    with pytest.raises(ValueError):
        find_orfs("ATG", min_protein_length_aa=0)
    with pytest.raises(ValueError):
        find_orfs("ATG", start_codons=("AT",))
    with pytest.raises(ValueError):
        find_orfs("atgaaatag")
    with pytest.raises(ValueError):
        find_orfs("ATG", strands=())


def test_summary_covers_all_frames():
    s = six_frame_summary(find_orfs("ATGAAATAG", min_protein_length_aa=2))
    assert list(s) == list(FRAME_LABELS) and s["+1"] == {"count": 1, "longest_aa": 2}
    assert s["-3"] == {"count": 0, "longest_aa": 0}


def _naive(seq, min_aa):
    """Independent brute-force ORF finder: per ATG scan to its stop, keep the most upstream ATG per stop."""
    out = set()
    L = len(seq)
    for strand, s in (("+", seq), ("-", reverse_complement(seq))):
        best = {}
        for i in range(len(s) - 2):
            if s[i:i + 3] != "ATG":
                continue
            for j in range(i, len(s) - 2, 3):
                if s[j:j + 3] in STOP_CODONS:
                    if (j - i) // 3 >= min_aa and (j not in best or i < best[j]):
                        best[j] = i
                    break
        for j, i in best.items():
            out.add((strand, i, j + 3) if strand == "+" else (strand, L - (j + 3), L - i))
    return out


def test_matches_bruteforce_on_random_sequences():
    rng = random.Random(7)
    for _ in range(60):
        seq = "".join(rng.choice("ACGT") for _ in range(rng.randint(30, 400)))
        got = {(o.strand, o.start, o.end) for o in find_orfs(seq, min_protein_length_aa=3)}
        assert got == _naive(seq, 3), seq
