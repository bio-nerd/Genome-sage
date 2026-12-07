"""Regression tests for the Phase 1.1 stabilisation fixes (windowing, validation, translation, PDF).

Each test guards a specific Phase 1 defect (see docs/PHASE1_1_STABILIZATION.md, which lists the
direct reproductions of those defects run against the unmodified Phase 1 code).
"""
import pytest

from src.interpretation.report import _pdf_story, build_analysis_report, report_to_pdf
from src.preprocessing import features as f
from src.preprocessing.orf import (
    GENETIC_CODES,
    STANDARD_CODE,
    STOP_CODONS,
    find_orfs,
    get_genetic_code,
    translate,
)
from src.preprocessing.preprocessing import preprocess_sequence
from src.preprocessing.validation import find_invalid_characters, first_invalid_positions


def _covered(windows, length):
    seen = bytearray(length)
    for s, e in windows:
        for i in range(s, e):
            seen[i] = 1
    return sum(seen)


# =========================================================================== 1. windowing
def test_final_bases_not_omitted_gc():
    """Phase 1 returned windows ending at 400 for a 450 nt sequence (last 50 nt dropped)."""
    seq = "A" * 300 + "G" * 150
    w = f.windowed_gc(seq, 200, 100)
    assert w[-1][1] == len(seq) == 450
    assert [(s, e) for s, e, _ in w] == [(0, 200), (100, 300), (200, 400), (300, 450)]
    assert w[-1][2] == 1.0  # the all-G tail is actually analysed


def test_exact_fit_has_no_redundant_partial_window():
    assert [(s, e) for s, e, _ in f.windowed_gc("ACGT" * 100, 200, 100)] == [(0, 200), (100, 300), (200, 400)]


@pytest.mark.parametrize("length", [1, 7, 63, 64, 65, 127, 128, 129, 450, 999, 1000, 1001])
@pytest.mark.parametrize("window,step", [(64, 64), (64, 10), (200, 100), (50, 49), (10, 1)])
@pytest.mark.parametrize("partial", ["include", "merge"])
def test_every_base_covered_when_step_le_window(length, window, step, partial):
    ws = f._windows(length, window, step, partial)
    assert _covered(ws, length) == length
    assert ws[0][0] == 0 and ws[-1][1] == length
    assert all(0 <= s < e <= length for s, e in ws)
    assert [s for s, _ in ws] == sorted(set(s for s, _ in ws))  # strictly increasing, no duplicates


def test_partial_policy_include_keeps_true_extent():
    ws = f._windows(450, 200, 100, "include")
    assert ws[-1] == (300, 450) and ws[-1][1] - ws[-1][0] < 200


def test_partial_policy_merge_extends_previous_window():
    ws = f._windows(450, 200, 100, "merge")
    assert ws == [(0, 200), (100, 300), (200, 450)]


def test_partial_policy_drop_is_explicit_and_leaves_tail_uncovered():
    ws = f._windows(450, 200, 100, "drop")
    assert ws == [(0, 200), (100, 300), (200, 400)]
    assert f.window_coverage(ws, 450)["uncovered_nt"] == 50


def test_short_sequence_gives_one_window_whatever_the_policy():
    for policy in f.PARTIAL_POLICIES:
        assert f._windows(30, 200, 100, policy) == [(0, 30)]


def test_step_larger_than_window_is_rejected_explicitly():
    """Phase 1 silently analysed only 400 of 1000 nt for window=100, step=300."""
    with pytest.raises(ValueError, match="larger than window"):
        f.windowed_gc("A" * 1000, 100, 300)
    with pytest.raises(ValueError, match="larger than window"):
        f.windowed_gc_skew("A" * 1000, 100, 300)


def test_step_larger_than_window_allowed_only_with_explicit_gaps_flag():
    w = f.windowed_gc("A" * 1000, 100, 300, allow_gaps=True)
    assert [(s, e) for s, e, _ in w] == [(0, 100), (300, 400), (600, 700), (900, 1000)]
    cov = f.window_coverage([(s, e) for s, e, _ in w], 1000)
    assert cov["covered_nt"] == 400 and cov["uncovered_nt"] == 600
    # a start beyond the end must not produce an out-of-range window
    assert f._windows(250, 100, 300, "include") == [(0, 100)]


@pytest.mark.parametrize("window,step,partial", [(0, 1, "include"), (5, 0, "include"), (-1, 1, "include"),
                                                (5.0, 1, "include"), (True, 1, "include"), (5, 1, "bogus")])
def test_invalid_window_arguments(window, step, partial):
    with pytest.raises(ValueError):
        f.windowed_gc("ACGTACGT", window, step, partial=partial)


def test_windowed_gc_matches_direct_gc_on_every_window():
    seq = "ACGTNNGGCCATATGCGCRYAAGGCTTA" * 7 + "GGG"
    for s, e, v in f.windowed_gc(seq, 30, 17):
        assert v == f.gc_content(seq[s:e])
    for s, e, v in f.windowed_gc_skew(seq, 30, 17):
        assert v == f.gc_skew(seq[s:e])


def test_windowed_gc_excludes_ambiguity_in_tail_window():
    # tail window (4..9) = "GCNNN" + "N": only G and C are definite -> GC = 1.0, not 2/6
    assert f.windowed_gc("AAAAGCNNNN", 6, 4)[-1] == (4, 10, 1.0)
    assert f.windowed_gc("AAAANNNNNN", 6, 4)[-1][2] is None


def test_windowed_gc_skew_covers_final_bases():
    seq = "A" * 300 + "C" * 150
    w = f.windowed_gc_skew(seq, 200, 100)
    assert w[-1] == (300, 450, -1.0)


def test_cumulative_skew_covers_whole_sequence():
    out = f.cumulative_gc_skew("G" * 25, 10)
    assert out[-1] == (25, 25.0)


def test_entropy_windows_cover_whole_sequence():
    """Phase 1 used floor(L/64) windows: 63 trailing nt of a 127 nt sequence were never inspected."""
    q = f.sequence_quality("ACGT" * 16 + "A" * 63)
    cov = q["entropy_window_coverage"]
    assert cov["sequence_nt"] == 127 and cov["covered_nt"] == 127 and cov["uncovered_nt"] == 0


def test_low_complexity_tail_is_detected():
    seq = "ACGT" * 32 + "A" * 60  # 188 nt; the poly-A tail is 60 nt (>= half window) -> own window
    q = f.sequence_quality(seq)
    assert q["entropy_window_coverage"]["covered_nt"] == 188
    assert q["low_complexity_window_fraction"] == pytest.approx(1 / 3)
    assert any("low complexity" in x for x in q["flags"])


def test_tiny_tail_is_merged_not_scored_alone():
    q = f.sequence_quality("ACGT" * 16 + "AAA")  # 67 nt: 3 nt tail merged into the 64 nt window
    assert q["entropy_window_coverage"]["n_windows"] == 1
    assert q["entropy_window_coverage"]["covered_nt"] == 67


def test_report_windowing_section_and_final_window():
    seq = "ACGT" * 112 + "AC"  # 450 nt
    r = build_analysis_report("r", "", preprocess_sequence(seq), organism="Homo sapiens", assembly="GRCh38")
    w = r["windowing"]
    assert w["covered_nt"] == w["sequence_nt"] == 450 and w["uncovered_nt"] == 0
    assert w["partial_final_window_present"] is True and w["partial_final_window_policy"] == "include"
    assert r["gc_windows"][-1][1] == 450 and r["gc_skew_windows"][-1][1] == 450


def test_report_rejects_step_larger_than_window():
    pre = preprocess_sequence("ACGT" * 100)
    with pytest.raises(ValueError, match="larger than window"):
        build_analysis_report("r", "", pre, organism="Homo sapiens", assembly="GRCh38",
                              params={"gc_window": 50, "gc_step": 100})


def test_report_drop_policy_reports_uncovered_bases():
    pre = preprocess_sequence("ACGT" * 112 + "AC")
    r = build_analysis_report("r", "", pre, organism="Homo sapiens", assembly="GRCh38",
                              params={"gc_partial_window": "drop"})
    assert r["windowing"]["uncovered_nt"] == 50


# =========================================================================== 2. DNA validation
def test_mixed_t_and_u_gives_a_single_non_overlapping_message():
    """Phase 1 reported the same U characters twice (mixed T/U *and* invalid character)."""
    r = preprocess_sequence("ATGUUC")
    assert not r.is_valid and len(r.errors) == 1
    assert "both T" in r.errors[0] and "U (2)" in r.errors[0] and "position 4" in r.errors[0]
    assert "Invalid DNA characters" not in r.errors[0]


def test_mixed_t_u_plus_unrelated_invalid_char_reports_each_problem_once():
    r = preprocess_sequence("ATGUXC")
    assert len(r.errors) == 2
    assert "both T" in r.errors[0]
    assert "'X' x1" in r.errors[1] and "'U'" not in r.errors[1]


def test_u_only_still_converts_and_other_invalid_still_reported():
    ok = preprocess_sequence("AUGGCC")
    assert ok.is_valid and ok.sequence == "ATGGCC" and ok.converted_from_rna
    bad = preprocess_sequence("AUGXC")
    assert not bad.is_valid and len(bad.errors) == 1 and "'X' x1" in bad.errors[0]


@pytest.mark.parametrize("code", list("ACGTRYSWKMBDHVN"))
def test_every_iupac_code_still_accepted(code):
    r = preprocess_sequence("AC" + code + "GT")
    assert r.is_valid and r.sequence == "AC" + code + "GT"


@pytest.mark.parametrize("bad", list("EFIJLOPQXZ-*.?") + ["5"])
def test_non_iupac_characters_still_rejected(bad):
    r = preprocess_sequence("ACG" + bad + "T")
    assert not r.is_valid and any(repr(bad) in e for e in r.errors)


def test_ignore_parameter_of_validation_helpers():
    assert dict(find_invalid_characters("AUXU")) == {"U": 2, "X": 1}
    assert dict(find_invalid_characters("AUXU", ignore="U")) == {"X": 1}
    assert first_invalid_positions("AUXU", ignore="U") == [(3, "X")]


def test_ambiguity_policies_unchanged():
    assert preprocess_sequence("ATRN", ambiguity_policy="mask_to_N").sequence == "ATNN"
    assert not preprocess_sequence("ATRN", ambiguity_policy="reject").is_valid


# =========================================================================== 3. ORF translation
def test_default_table_is_standard_human_nuclear_code():
    code = get_genetic_code()
    assert code.table_id == 1 and "human nuclear" in code.name
    assert code.stop_codons == STOP_CODONS == {"TAA", "TAG", "TGA"}
    assert code.default_start_codons == ("ATG",)
    assert STANDARD_CODE == code.codon_to_aa and len(STANDARD_CODE) == 64


def test_gtg_is_not_a_start_codon_in_the_default_table():
    """Phase 1 accepted GTG/TTG/CTG as starts with no reference to any genetic code."""
    assert find_orfs("GTGAAATAG", min_protein_length_aa=2) == []  # default = ATG only
    with pytest.raises(ValueError, match="not an initiation codon in translation table 1"):
        find_orfs("GTGAAATAG", min_protein_length_aa=2, start_codons=("GTG",))


def test_gtg_start_is_allowed_in_bacterial_table_and_translated_as_met():
    o = find_orfs("GTGAAATAG", min_protein_length_aa=2, start_codons=("GTG",), table=11)[0]
    assert o.start_codon == "GTG" and o.protein == "MK" and o.translation_table == 11  # not 'VK'


def test_non_atg_initiation_codons_listed_for_table_1_are_opt_in_and_decoded_as_met():
    assert find_orfs("CTGAAATAG", min_protein_length_aa=2) == []
    o = find_orfs("CTGAAATAG", min_protein_length_aa=2, start_codons=("CTG",))[0]
    assert o.start_codon == "CTG" and o.protein == "MK"  # initiator Met, not 'LK'
    assert find_orfs("TTGAAATAG", min_protein_length_aa=2, start_codons=("TTG",))[0].protein == "MK"


def test_internal_codons_use_normal_translation_not_initiator_met():
    # ATG GTG TTG ... internal GTG = V and TTG = L even when GTG/TTG are allowed starts
    o = find_orfs("ATGGTGTTGTAA", min_protein_length_aa=3, start_codons=("ATG", "TTG"), table=1)
    assert o[0].protein == "MVL"


def test_allowed_start_sets_follow_ncbi_tables():
    assert GENETIC_CODES[1].allowed_start_codons == ("ATG", "CTG", "TTG")
    assert GENETIC_CODES[2].allowed_start_codons == ("ATA", "ATC", "ATG", "ATT", "GTG")
    assert GENETIC_CODES[11].allowed_start_codons == ("ATA", "ATC", "ATG", "ATT", "CTG", "GTG", "TTG")
    assert all(c.default_start_codons == ("ATG",) for c in GENETIC_CODES.values())


def test_vertebrate_mitochondrial_termination_and_readthrough():
    mt = get_genetic_code(2)
    assert mt.stop_codons == {"TAA", "TAG", "AGA", "AGG"}
    assert mt.codon_to_aa["TGA"] == "W" and mt.codon_to_aa["ATA"] == "M"
    o = find_orfs("ATGAAAAGA", min_protein_length_aa=2, table=2)[0]  # AGA terminates in table 2
    assert (o.protein, o.stop_codon, o.complete) == ("MK", "AGA", True)
    assert find_orfs("ATGAAAAGA", min_protein_length_aa=2, table=1) == []  # AGA = Arg in table 1
    assert find_orfs("ATGTGAAAATAA", min_protein_length_aa=3, table=2)[0].protein == "MWK"
    assert find_orfs("ATGTGAAAATAA", min_protein_length_aa=1, table=1)[0].protein == "M"  # TGA stops


def test_translate_uses_selected_table():
    assert translate("ATAATA", table=1) == "II"
    assert translate("ATAATA", table=2) == "MM"
    assert translate("GTGAAA", initiator_met=True) == "MK"
    assert translate("GTGAAA") == "VK"


@pytest.mark.parametrize("bad", [0, 3, 99, "1", None, True])
def test_unsupported_table_rejected(bad):
    with pytest.raises(ValueError, match="Unsupported translation table"):
        find_orfs("ATGAAATAG", table=bad)


def test_report_records_translation_table():
    pre = preprocess_sequence("ATGAAATAG" * 5)
    r = build_analysis_report("r", "", pre, organism="Homo sapiens", assembly="GRCh38", params={"min_orf_aa": 2})
    tt = r["orfs"]["translation_table"]
    assert r["parameters"]["translation_table"] == 1 and tt["id"] == 1 and tt["start_codons_used"] == ["ATG"]
    assert tt["stop_codons"] == ["TAA", "TAG", "TGA"] and "table 1" in r["orfs"]["definition"]
    assert all(o["translation_table"] == 1 for o in r["orfs"]["items"])
    with pytest.raises(ValueError, match="not an initiation codon"):
        build_analysis_report("r", "", pre, organism="Homo sapiens", assembly="GRCh38",
                              params={"start_codons": ["GTG"]})


# =========================================================================== 5. PDF layout
LONG_ID = "chr1_" + "X" * 200
LONG_DESC = "Y" * 250 + " normal words here " + "Z" * 90


def _long_report():
    seq = "ATGAAACCCGGGTTTTAA" * 40 + "ACGT" * 10
    return build_analysis_report(LONG_ID, LONG_DESC, preprocess_sequence(seq), organism="Homo sapiens",
                                 assembly="GRCh38", params={"min_orf_aa": 3})


def test_pdf_tables_fit_page_and_cells_do_not_overflow():
    """Every table fits the printable width and no wrapped cell line is wider than its column."""
    from reportlab.lib.units import inch
    from reportlab.platypus import Paragraph

    r = _long_report()
    tables = list(_all_tables(_pdf_story(r)))
    assert len(tables) >= 6
    for fl in tables:
        assert sum(fl._colWidths) <= 6.9 * inch * 1.001
        for row in fl._cellvalues:
            for col, c in enumerate(row):
                assert isinstance(c, Paragraph), "cells must be wrapping Paragraphs, not raw strings"
                avail = fl._colWidths[col] - 8  # 4 pt left + 4 pt right padding
                c.wrap(avail, 10_000)
                assert max(c.getActualLineWidths0()) <= avail + 0.5, c.getPlainText()[:40]


def _all_tables(story):
    from reportlab.platypus import KeepTogether, Table

    for fl in story:
        if isinstance(fl, Table):
            yield fl
        elif isinstance(fl, KeepTogether):
            yield from _all_tables(fl._content)


def test_pdf_renders_with_long_identifiers_and_hash():
    r = _long_report()
    assert len(r["input"]["sha256"]) == 64
    pdf = report_to_pdf(r)
    assert pdf.startswith(b"%PDF") and pdf.rstrip().endswith(b"%%EOF")


def test_pdf_with_many_orfs_is_limited_to_requested_rows():
    seq = "ATGAAACCCGGGTTTTAA" * 200
    r = build_analysis_report("many", "", preprocess_sequence(seq), organism="Homo sapiens",
                              assembly="GRCh38", params={"min_orf_aa": 2})
    assert r["orfs"]["count"] > 100
    assert report_to_pdf(r, max_orf_rows=10).startswith(b"%PDF")


# =========================================================================== performance fix equivalence
def _longest_run_reference(seq, bases=None):
    """Phase 1 implementation (every character matched), kept as the oracle for the optimised version."""
    import re

    best = None
    for m in re.finditer(r"(.)\1*", seq):
        ch = m.group(1)
        if bases is not None and ch not in bases:
            continue
        length = m.end() - m.start()
        if best is None or length > best[1]:
            best = (ch, length, m.start())
    return best


def test_optimised_longest_run_matches_reference_implementation():
    import random

    rng = random.Random(11)
    for _ in range(400):
        seq = "".join(rng.choice("ACGTN") for _ in range(rng.randint(0, 60)))
        for bases in (None, "ACGT", "N", "AC"):
            assert f.longest_run(seq, bases) == _longest_run_reference(seq, bases), (seq, bases)
    assert f.longest_run("") is None and f.longest_run("ACGT", "N") is None
    assert f.longest_run("ACGT", "GT") == ("G", 1, 2)  # no repeats: earliest qualifying character


# =========================================================================== scale smoke (no timing asserts)
def test_100kb_report_covers_every_base():
    import random

    seq = "".join(random.Random(3).choices("ACGT", k=100_003))
    r = build_analysis_report("big", "", preprocess_sequence(seq), organism="Homo sapiens", assembly="GRCh38")
    assert r["windowing"]["covered_nt"] == 100_003 and r["gc_windows"][-1][1] == 100_003
