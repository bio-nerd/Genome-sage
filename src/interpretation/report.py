"""Phase 1 analysis report: assembly, JSON export and PDF export.

The report contains only quantities computed from the supplied sequence. It makes no
functional, clinical or database-derived claims.
"""
from __future__ import annotations

import hashlib
import io
import json
from datetime import datetime, timezone
from xml.sax.saxutils import escape

from config import APP_NAME, APP_VERSION, DISCLAIMER, MODULE_STATUS, Settings, get_settings
from src.preprocessing.features import (
    _check_window,
    _windows,
    at_content,
    cpg_observed_expected,
    cumulative_gc_skew,
    gc_content,
    gc_skew,
    kmer_counts,
    nucleotide_counts,
    sequence_quality,
    window_coverage,
    windowed_gc,
    windowed_gc_skew,
)
from src.preprocessing.orf import DEFAULT_TABLE, find_orfs, get_genetic_code, six_frame_summary
from src.preprocessing.preprocessing import PreprocessedSequence
from src.utils.exceptions import ReportError
from src.utils.logging_utils import get_logger

log = get_logger("report")

SCHEMA_VERSION = "1.1"
DEFAULT_PARAMS = {
    "kmer_k": 3,
    "kmer_canonical": False,
    "gc_window": 200,
    "gc_step": 100,
    "gc_partial_window": "include",  # one of features.PARTIAL_POLICIES
    "skew_cumulative_window": 1000,
    "min_orf_aa": 30,
    "include_partial_orfs": False,
    "translation_table": DEFAULT_TABLE,  # NCBI table 1 = standard code = human nuclear genome
    "start_codons": ["ATG"],
    "top_kmers": 20,
}


def build_analysis_report(
    record_id: str,
    description: str,
    pre: PreprocessedSequence,
    *,
    organism: str,
    assembly: str,
    params: dict | None = None,
    settings: Settings | None = None,
) -> dict:
    """Run all Phase 1 analyses on a *valid* preprocessed sequence and return a JSON-serialisable dict."""
    cfg = settings or get_settings()
    seq = pre.require_valid()  # raises SequenceValidationError with explicit messages
    p = {**DEFAULT_PARAMS, **(params or {})}
    # Fail early and explicitly on bad window settings (e.g. step > window) before any work is done.
    _check_window(p["gc_window"], p["gc_step"], p["gc_partial_window"])
    code = get_genetic_code(p["translation_table"])

    log.info("Analysing %s (%d nt)", record_id, len(seq))
    counts = nucleotide_counts(seq)
    kc = kmer_counts(seq, p["kmer_k"], canonical=p["kmer_canonical"])
    total_kmers = sum(kc.values())
    top = [{"kmer": k, "count": n, "frequency": n / total_kmers} for k, n in kc.most_common(p["top_kmers"])]

    orfs = find_orfs(
        seq,
        min_protein_length_aa=p["min_orf_aa"],
        start_codons=tuple(p["start_codons"]),
        include_partial=p["include_partial_orfs"],
        table=code,
    )
    gc_w = windowed_gc(seq, p["gc_window"], p["gc_step"], partial=p["gc_partial_window"])
    skew_w = windowed_gc_skew(seq, p["gc_window"], p["gc_step"], partial=p["gc_partial_window"])
    coverage = window_coverage(_windows(len(seq), p["gc_window"], p["gc_step"], p["gc_partial_window"]), len(seq))
    last = gc_w[-1] if gc_w else None

    return {
        "schema_version": SCHEMA_VERSION,
        "software": {"name": APP_NAME, "version": APP_VERSION},
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "disclaimer": DISCLAIMER,
        "input": {
            "record_id": record_id,
            "description": description,
            "organism": organism,
            "reference_assembly": assembly,
            "reference_note": "Recorded as metadata only. Phase 1 performs no reference-dependent analysis.",
            "length_nt": len(seq),
            "sha256": hashlib.sha256(seq.encode("ascii")).hexdigest(),
            "preprocessing_warnings": pre.warnings,
            "converted_from_rna": pre.converted_from_rna,
        },
        "parameters": p,
        "composition": {
            "counts": counts,
            "gc_content": gc_content(seq),
            "at_content": at_content(seq),
            "gc_skew": gc_skew(seq),
            "cpg_observed_expected": cpg_observed_expected(seq),
        },
        "windowing": {
            "window_nt": p["gc_window"],
            "step_nt": p["gc_step"],
            "partial_final_window_policy": p["gc_partial_window"],
            "partial_final_window_present": bool(last and last[1] - last[0] < p["gc_window"]
                                                 and len(seq) > p["gc_window"]),
            **coverage,
            "note": "Windows are [start, end) on the analysed sequence; reported start is 1-based inclusive. "
                    "A partial final window keeps its true (shorter) extent under 'include'.",
        },
        "gc_windows": [[s + 1, e, v] for s, e, v in gc_w],
        "gc_skew_windows": [[s + 1, e, v] for s, e, v in skew_w],
        "gc_skew_cumulative": [[e, v] for e, v in cumulative_gc_skew(seq, p["skew_cumulative_window"])],
        "kmers": {"k": p["kmer_k"], "canonical": p["kmer_canonical"],
                  "distinct": len(kc), "total": total_kmers, "top": top},
        "orfs": {
            "evidence_type": "computational candidate (sequence-level); not a gene annotation",
            "definition": (f"{'/'.join(p['start_codons'])}-initiated, stop-terminated, translation table "
                           f"{code.table_id} ({code.name}), six frames"),
            "translation_table": {
                "id": code.table_id, "name": code.name,
                "start_codons_used": list(p["start_codons"]),
                "start_codons_allowed": list(code.allowed_start_codons),
                "stop_codons": sorted(code.stop_codons),
                "initiator_residue": "M",
            },
            "count": len(orfs),
            "frame_summary": six_frame_summary(orfs),
            "items": [o.to_dict() for o in orfs],
        },
        "quality": sequence_quality(seq, pre.soft_masked_fraction, cfg),
        "module_status": MODULE_STATUS,
        "limitations": [
            "ORFs are candidates; most long ORFs in non-coding or random sequence are not genes.",
            "No exon/intron, regulatory, splicing or variant analysis is performed in Phase 1.",
            "No machine-learning models are used; all values are deterministic calculations.",
            "No database annotations (GENCODE, ClinVar, gnomAD, ...) are included in this report.",
        ],
    }


def report_summary(report: dict) -> dict:
    """Compact record for the analysis history."""
    return {
        "generated_utc": report["generated_utc"],
        "record_id": report["input"]["record_id"],
        "organism": report["input"]["organism"],
        "assembly": report["input"]["reference_assembly"],
        "length_nt": report["input"]["length_nt"],
        "sha256": report["input"]["sha256"],
        "gc_content": report["composition"]["gc_content"],
        "orf_count": report["orfs"]["count"],
        "min_orf_aa": report["parameters"]["min_orf_aa"],
        "software_version": report["software"]["version"],
    }


def report_to_json(report: dict) -> str:
    try:
        return json.dumps(report, indent=2)
    except (TypeError, ValueError) as exc:
        raise ReportError(f"Report is not JSON-serialisable: {exc}") from exc


def _fmt(value, pct: bool = False, digits: int = 4) -> str:
    if value is None:
        return "undefined"
    return f"{value:.2%}" if pct else f"{value:.{digits}f}"


def _safe(text) -> str:
    """Escape for ReportLab Paragraph markup and keep to Latin-1 (built-in PDF fonts)."""
    return escape(str(text)).encode("latin-1", "replace").decode("latin-1")


PDF_CONTENT_WIDTH_IN = 6.9  # letter (8.5 in) minus 2 x 0.8 in margins; every table must fit within this
_LONG_TOKEN = 24            # a whitespace-free token longer than this is allowed to break anywhere


def _pdf_story(report: dict, max_orf_rows: int = 25) -> list:
    """Build the ReportLab flowables for the PDF (separate from rendering so layout can be tested).

    Every table cell is a wrapping ``Paragraph`` and every table has explicit column widths that sum to
    at most ``PDF_CONTENT_WIDTH_IN`` inches, so long SHA-256 strings, record identifiers and descriptions
    wrap inside their cell instead of overflowing the page.
    """
    try:
        from reportlab.lib import colors
        from reportlab.lib.pagesizes import letter
        from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
        from reportlab.lib.units import inch
        from reportlab.platypus import KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise ReportError("ReportLab is required for PDF export (pip install reportlab).") from exc

    styles = getSampleStyleSheet()
    h1, h2, body, small = styles["Title"], styles["Heading2"], styles["BodyText"], styles["BodyText"].clone("small")
    small.fontSize = 8
    small.leading = 10
    cell_style = ParagraphStyle("cell", parent=styles["BodyText"], fontName="Helvetica", fontSize=8, leading=10,
                                spaceBefore=0, spaceAfter=0)
    cell_bold = ParagraphStyle("cellb", parent=cell_style, fontName="Helvetica-Bold")
    # wordWrap="CJK" lets a long whitespace-free token (hash, identifier) break at any character.
    cell_break = ParagraphStyle("cellbrk", parent=cell_style, wordWrap="CJK")
    cell_break_bold = ParagraphStyle("cellbrkb", parent=cell_break, fontName="Helvetica-Bold")

    def cell(value, bold: bool = False):
        text = _safe(value)
        long_token = any(len(tok) > _LONG_TOKEN for tok in text.split())
        style = (cell_break_bold if bold else cell_break) if long_token else (cell_bold if bold else cell_style)
        return Paragraph(text, style)

    def table(rows, widths, header=True, label_col=False):
        if sum(widths) > PDF_CONTENT_WIDTH_IN * inch * 1.001:
            raise ReportError("Internal error: PDF table wider than the printable area.")
        data = [[cell(c, bold=(header and r == 0) or (label_col and ci == 0)) for ci, c in enumerate(row)]
                for r, row in enumerate(rows)]
        t = Table(data, colWidths=widths, repeatRows=1 if header else 0)
        style = [("GRID", (0, 0), (-1, -1), 0.25, colors.grey), ("VALIGN", (0, 0), (-1, -1), "TOP"),
                 ("LEFTPADDING", (0, 0), (-1, -1), 4), ("RIGHTPADDING", (0, 0), (-1, -1), 4)]
        if header:
            style.append(("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#E6EEF2")))
        t.setStyle(TableStyle(style))
        return t

    inp, comp, q, orfs = report["input"], report["composition"], report["quality"], report["orfs"]
    win, tt = report["windowing"], orfs["translation_table"]
    c = comp["counts"]
    W = inch
    story = [
        Paragraph(f"{APP_NAME} Sequence Analysis Report", h1),
        Paragraph(_safe(report["disclaimer"]), small),
        Spacer(1, 10),
        Paragraph("Input", h2),
        table([
            ["Record", inp["record_id"]],
            ["Description", inp["description"] or "-"],
            ["Organism / assembly (metadata)", f"{inp['organism']} / {inp['reference_assembly']}"],
            ["Length (nt)", f"{inp['length_nt']:,}"],
            ["SHA-256", inp["sha256"]],
            ["Generated (UTC)", report["generated_utc"]],
            ["Software", f"{report['software']['name']} {report['software']['version']}"],
        ], widths=[1.9 * W, 5.0 * W], header=False, label_col=True),
        Spacer(1, 8),
        Paragraph("Composition", h2),
        table([
            ["Metric", "Value"],
            ["GC content", _fmt(comp["gc_content"], pct=True)],
            ["AT content", _fmt(comp["at_content"], pct=True)],
            ["GC skew (G-C)/(G+C)", _fmt(comp["gc_skew"])],
            ["CpG observed/expected", _fmt(comp["cpg_observed_expected"], digits=3)],
            ["A / C / G / T", f"{c['A']:,} / {c['C']:,} / {c['G']:,} / {c['T']:,}"],
            ["N / other ambiguity codes", f"{c['N']:,} / {c['other_ambiguous']:,}"],
        ], widths=[2.4 * W, 4.5 * W]),
        Spacer(1, 8),
        Paragraph("Windowing", h2),
        table([
            ["Setting", "Value"],
            ["Window / step (nt)", f"{win['window_nt']:,} / {win['step_nt']:,}"],
            ["Partial final window", f"{win['partial_final_window_policy']} "
                                     f"(present: {'yes' if win['partial_final_window_present'] else 'no'})"],
            ["Windows", f"{win['n_windows']:,}"],
            ["Bases covered / sequence length", f"{win['covered_nt']:,} / {win['sequence_nt']:,}"],
            ["Shortest / longest window (nt)", f"{win['shortest_window_nt']:,} / {win['longest_window_nt']:,}"],
        ], widths=[2.4 * W, 4.5 * W]),
        Spacer(1, 8),
        Paragraph("Sequence quality", h2),
    ]
    flags = q["flags"] or ["No quality flags raised by the configured heuristics."]
    story += [Paragraph("- " + _safe(f), body) for f in flags]
    fs = orfs["frame_summary"]
    story += [Spacer(1, 8), KeepTogether([
        Paragraph(f"Candidate ORFs (n = {orfs['count']})", h2),
        Paragraph(_safe(f"{orfs['definition']}. Start codons used: {', '.join(tt['start_codons_used'])}; "
                        f"stop codons: {', '.join(tt['stop_codons'])}."), small),
        Spacer(1, 4),
        table([["Frame", "ORFs", "Longest (aa)"]] + [[f, v["count"], v["longest_aa"]] for f, v in fs.items()],
              widths=[1.5 * W, 1.5 * W, 1.9 * W]),
    ])]
    top = sorted(orfs["items"], key=lambda o: o["length_aa"], reverse=True)[:max_orf_rows]
    if top:
        body_kw = ParagraphStyle("orfhdr", parent=body, keepWithNext=1)
        story += [Spacer(1, 6), Paragraph(f"Longest {len(top)} ORFs", body_kw)]
        story.append(table(
            [["ID", "Frame", "Start", "End", "aa", "Start codon", "Complete"]]
            + [[o["orf_id"], o["frame"], f"{o['start_1based']:,}", f"{o['end_1based']:,}", o["length_aa"],
                o["start_codon"], "yes" if o["complete"] else "no"] for o in top],
            widths=[1.2 * W, 0.7 * W, 1.1 * W, 1.1 * W, 0.8 * W, 1.0 * W, 1.0 * W]))
    story += [Spacer(1, 8), KeepTogether([Paragraph("Limitations", h2)]
                                          + [Paragraph("- " + _safe(x), body) for x in report["limitations"]])]
    story += [Spacer(1, 6), KeepTogether([
        Paragraph("Module status", h2),
        table([["Module", "Status", "Phase"]] + [[k, v["status"], v["phase"]] for k, v in report["module_status"].items()],
              widths=[3.4 * W, 2.4 * W, 1.1 * W]),
    ])]
    return story


def report_to_pdf(report: dict, max_orf_rows: int = 25) -> bytes:
    """Render a concise PDF summary of the report (ASCII-safe; uses ReportLab built-in fonts)."""
    try:
        from reportlab.lib.pagesizes import letter
        from reportlab.lib.units import inch
        from reportlab.platypus import SimpleDocTemplate
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise ReportError("ReportLab is required for PDF export (pip install reportlab).") from exc
    story = _pdf_story(report, max_orf_rows)
    inp = report["input"]

    def _footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7)
        canvas.drawRightString(letter[0] - 0.8 * inch, 0.5 * inch, f"{APP_NAME} - page {doc.page}")
        canvas.restoreState()

    buf = io.BytesIO()
    try:
        SimpleDocTemplate(buf, pagesize=letter, title=_safe(f"{APP_NAME} report - {inp['record_id']}"),
                          leftMargin=0.8 * inch, rightMargin=0.8 * inch,
                          topMargin=0.8 * inch, bottomMargin=0.8 * inch).build(
            story, onFirstPage=_footer, onLaterPages=_footer)
    except Exception as exc:  # ReportLab raises many types; re-raised with context, never swallowed
        log.error("PDF generation failed: %s", exc)
        raise ReportError(f"PDF generation failed: {exc}") from exc
    return buf.getvalue()
