"""GENOME-SAGE Streamlit dashboard (Phase 1: Sequence Intelligence)."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from config import APP_NAME, APP_VERSION, DISCLAIMER, MODULE_STATUS, SUPPORTED_ORGANISMS, get_settings
from src.interpretation.report import (
    build_analysis_report,
    report_summary,
    report_to_json,
    report_to_pdf,
)
from src.ml.registry import RegistryError, load_registry
from src.preprocessing.fasta import FastaRecord, format_fasta, parse_fasta, parse_fasta_bytes
from src.preprocessing.features import PARTIAL_POLICIES
from src.preprocessing.orf import DEFAULT_TABLE, GENETIC_CODES, get_genetic_code
from src.preprocessing.preprocessing import preprocess_sequence
from src.utils import plots
from src.utils.exceptions import FastaParseError, GenomeSageError, HistoryError, ReportError
from src.utils.history import HistoryStore
from src.utils.logging_utils import get_logger, setup_logging

settings = get_settings()
setup_logging(settings.log_level)
log = get_logger("app")
history = HistoryStore(settings.reports_dir / "history.jsonl")
SAMPLE_FILE = settings.data_dir / "samples" / "synthetic_samples.fasta"

st.set_page_config(page_title=f"{APP_NAME} | Sequence Intelligence", page_icon="🧬", layout="wide")
st.markdown(
    """
    <style>
    .block-container {padding-top: 1.6rem; max-width: 1280px;}
    h1, h2, h3 {color: #14324A; letter-spacing: -0.01em;}
    div[data-testid="stMetric"] {background: #F4F7F9; border: 1px solid #DCE5EA; border-radius: 8px; padding: 10px 14px;}
    .gs-sub {color: #5B6B78; margin-top: -0.6rem; margin-bottom: 0.8rem;}
    </style>
    """,
    unsafe_allow_html=True,
)


# --------------------------------------------------------------------------- input handling
def load_records(mode: str) -> tuple[list[FastaRecord], str | None]:
    """Return (records, error_message) for the chosen input mode."""
    try:
        if mode == "Paste sequence":
            text = st.text_area("DNA sequence or FASTA", height=180, placeholder="ATGGCC... or >id description",
                                key="paste_text")
            if not text.strip():
                return [], None
            if text.lstrip().startswith(">"):
                return parse_fasta(text), None
            return [FastaRecord("pasted_sequence", "", text)], None
        if mode == "Upload FASTA":
            up = st.file_uploader("FASTA file", type=["fa", "fasta", "fna", "txt"])
            return (parse_fasta_bytes(up.getvalue()), None) if up else ([], None)
        # sample mode
        if not SAMPLE_FILE.exists():
            return [], f"Sample file not found: {SAMPLE_FILE}"
        return parse_fasta(SAMPLE_FILE.read_text(encoding="utf-8")), None
    except FastaParseError as exc:
        return [], str(exc)


def sidebar_controls() -> dict:
    st.sidebar.title(f"🧬 {APP_NAME}")
    st.sidebar.caption(f"Version {APP_VERSION} | Phase 1.1")
    organism = st.sidebar.selectbox("Organism", list(SUPPORTED_ORGANISMS))
    assembly = st.sidebar.selectbox("Reference genome", SUPPORTED_ORGANISMS[organism])
    st.sidebar.caption("Recorded as report metadata. Phase 1 performs no reference-based analysis; "
                       "additional organisms are not yet supported.")
    st.sidebar.divider()
    st.sidebar.subheader("Analysis controls")
    k = st.sidebar.slider("k-mer size", 1, 8, 3)
    canonical = st.sidebar.checkbox("Canonical k-mers (merge reverse complements)", False)
    window = st.sidebar.number_input("GC / skew window (nt)", 10, 1_000_000, 200, step=10)
    step = st.sidebar.number_input("Window step (nt)", 1, 1_000_000, 100, step=10)
    partial = st.sidebar.selectbox(
        "Partial final window", list(PARTIAL_POLICIES), index=0,
        help="include: keep the shorter last window; merge: extend the previous window to the end; "
             "drop: omit the tail (bases at the end are then NOT analysed).")
    window_error = None
    if step > window:
        window_error = (f"Window step ({int(step)}) is larger than the window ({int(window)}): the bases between "
                        "windows would not be analysed. Set step <= window.")
        st.sidebar.error(window_error)
    cum_window = st.sidebar.number_input("Cumulative skew window (nt)", 10, 1_000_000, 1000, step=100)
    min_orf = st.sidebar.number_input("Minimum ORF length (aa)", 1, 100_000, 30)
    table_id = st.sidebar.selectbox(
        "Translation table", list(GENETIC_CODES), index=list(GENETIC_CODES).index(DEFAULT_TABLE),
        format_func=lambda i: f"{i} - {GENETIC_CODES[i].name}",
        help="Table 1 (standard) is the human nuclear code. Use table 2 for human mitochondrial DNA.")
    code = get_genetic_code(table_id)
    starts = st.sidebar.multiselect(
        "Start codons", list(code.allowed_start_codons), default=list(code.default_start_codons),
        key=f"starts_table_{table_id}",
        help="Only initiation codons of the selected table are offered. ATG is the default.")
    partial_orfs = st.sidebar.checkbox("Include ORFs without a stop codon", False)
    policy = st.sidebar.selectbox("Ambiguity codes (N, R, Y ...)", ["keep", "mask_to_N", "reject"])
    strip_digits = st.sidebar.checkbox("Strip digits (GenBank-style numbering)", False)
    return {
        "organism": organism, "assembly": assembly, "policy": policy, "strip_digits": strip_digits,
        "params": {"kmer_k": k, "kmer_canonical": canonical, "gc_window": int(window), "gc_step": int(step),
                   "gc_partial_window": partial, "translation_table": int(table_id),
                   "skew_cumulative_window": int(cum_window), "min_orf_aa": int(min_orf),
                   "start_codons": starts or list(code.default_start_codons), "include_partial_orfs": partial_orfs},
        "no_start_selected": not starts, "window_error": window_error,
    }


# --------------------------------------------------------------------------- analysis
def run_analysis(record: FastaRecord, ctl: dict) -> None:
    pre = preprocess_sequence(record.sequence, ambiguity_policy=ctl["policy"],
                              strip_digits=ctl["strip_digits"], max_length=settings.max_sequence_length)
    if not pre.is_valid:
        for err in pre.errors:
            st.error(err)
        st.session_state.pop("report", None)
        return
    for w in pre.warnings:
        st.warning(w)
    with st.spinner(f"Analysing {len(pre.sequence):,} nt ..."):
        try:
            report = build_analysis_report(record.id, record.description, pre, organism=ctl["organism"],
                                           assembly=ctl["assembly"], params=ctl["params"], settings=settings)
        except (GenomeSageError, ValueError) as exc:
            log.exception("Analysis failed")
            st.error(f"Analysis failed: {exc}")
            return
    st.session_state["report"] = report
    st.session_state.pop("pdf_bytes", None)
    try:
        history.append(report_summary(report))
    except HistoryError as exc:
        st.warning(f"Analysis completed but could not be saved to history: {exc}")


def fmt_pct(v: float | None) -> str:
    return "undefined" if v is None else f"{v:.2%}"


# --------------------------------------------------------------------------- result tabs
def render_overview(r: dict) -> None:
    c, q = r["composition"], r["quality"]
    cols = st.columns(5)
    cols[0].metric("Length", f"{r['input']['length_nt']:,} nt")
    cols[1].metric("GC content", fmt_pct(c["gc_content"]))
    cols[2].metric("GC skew", "undefined" if c["gc_skew"] is None else f"{c['gc_skew']:+.3f}")
    cols[3].metric("CpG obs/exp", "undefined" if c["cpg_observed_expected"] is None else f"{c['cpg_observed_expected']:.2f}")
    cols[4].metric("Candidate ORFs", f"{r['orfs']['count']:,}")
    st.plotly_chart(plots.composition_figure(r), use_container_width=True)
    st.subheader("Quality flags")
    if q["flags"]:
        for f in q["flags"]:
            st.warning(f)
    else:
        st.success("No quality flags were raised by the configured heuristics.")
    st.caption(f"SHA-256 of analysed sequence: `{r['input']['sha256']}`")


def render_orfs(r: dict) -> None:
    items = r["orfs"]["items"]
    st.caption(r["orfs"]["definition"] + ". Candidates only; not gene annotations.")
    st.plotly_chart(plots.orf_map_figure(r), use_container_width=True)
    summary = pd.DataFrame([{"frame": f, **v} for f, v in r["orfs"]["frame_summary"].items()])
    st.dataframe(summary, use_container_width=True, hide_index=True)
    if not items:
        st.info("No ORFs met the current criteria. Lower the minimum length or adjust start codons.")
        return
    df = pd.DataFrame(items)
    df["protein_preview"] = df["protein"].str.slice(0, 40)
    table = df[["orf_id", "strand", "frame", "start_1based", "end_1based", "length_nt", "length_aa",
                "start_codon", "stop_codon", "complete", "protein_preview"]].sort_values("length_aa", ascending=False)
    st.dataframe(table, use_container_width=True, hide_index=True)
    fasta = format_fasta([(f"{o['orf_id']} {r['input']['record_id']}:{o['start_1based']}-{o['end_1based']}"
                           f"({o['strand']}) {o['length_aa']}aa", o["protein"]) for o in items])
    st.download_button("Download ORF proteins (FASTA)", fasta, f"{r['input']['record_id']}_orfs.faa", "text/plain")


def render_kmers(r: dict) -> None:
    km = r["kmers"]
    st.caption(f"{km['distinct']:,} distinct {km['k']}-mers among {km['total']:,} counted "
               "(k-mers spanning ambiguity codes are skipped).")
    st.plotly_chart(plots.kmer_figure(r), use_container_width=True)
    st.dataframe(pd.DataFrame(km["top"]), use_container_width=True, hide_index=True)


def render_report(r: dict) -> None:
    st.info(r["disclaimer"])
    c1, c2 = st.columns(2)
    try:
        c1.download_button("Download JSON report", report_to_json(r),
                           f"{r['input']['record_id']}_genome_sage.json", "application/json")
        if c2.button("Prepare PDF report"):
            st.session_state["pdf_bytes"] = report_to_pdf(r)
        if "pdf_bytes" in st.session_state:
            c2.download_button("Download PDF report", st.session_state["pdf_bytes"],
                               f"{r['input']['record_id']}_genome_sage.pdf", "application/pdf")
    except ReportError as exc:
        st.error(str(exc))
    st.subheader("Limitations")
    for x in r["limitations"]:
        st.markdown(f"- {x}")
    with st.expander("Full JSON"):
        st.json(r, expanded=False)


def render_results(r: dict) -> None:
    st.subheader(f"Results: {r['input']['record_id']}")
    tabs = st.tabs(["Overview", "GC content", "GC skew", "k-mers", "ORFs", "Report"])
    with tabs[0]:
        render_overview(r)
    with tabs[1]:
        w = r["windowing"]
        st.caption(f"{w['n_windows']:,} windows of {w['window_nt']:,} nt (step {w['step_nt']:,}; partial final window: "
                   f"{w['partial_final_window_policy']}); {w['covered_nt']:,} of {w['sequence_nt']:,} nt covered.")
        st.plotly_chart(plots.gc_figure(r), use_container_width=True)
    with tabs[2]:
        st.plotly_chart(plots.skew_figure(r), use_container_width=True)
        st.caption("Skew is shown descriptively. Origin/terminus interpretation applies mainly to bacterial genomes.")
    with tabs[3]:
        render_kmers(r)
    with tabs[4]:
        render_orfs(r)
    with tabs[5]:
        render_report(r)


def render_models() -> None:
    try:
        cards = load_registry(settings.models_dir)
    except RegistryError as exc:
        st.error(str(exc))
        return
    if not cards:
        st.info("No trained models are registered. Phase 1 uses no machine learning, so there are no "
                "performance metrics to display. Metrics will appear here only when real checkpoints "
                "and evaluation results are added to models/registry.json.")
        return
    st.dataframe(pd.DataFrame([{"name": c.name, "version": c.version, "task": c.task, "status": c.status,
                                **{f"metric:{k}": v for k, v in c.metrics.items()}} for c in cards]),
                 use_container_width=True, hide_index=True)


def render_history() -> None:
    try:
        rows = history.load(limit=200)
    except HistoryError as exc:
        st.error(str(exc))
        return
    if not rows:
        st.info("No analyses recorded yet.")
        return
    st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True)
    if st.button("Clear history"):
        try:
            history.clear()
            st.rerun()
        except HistoryError as exc:
            st.error(str(exc))


def render_status() -> None:
    st.dataframe(pd.DataFrame([{"module": k, **v} for k, v in MODULE_STATUS.items()]),
                 use_container_width=True, hide_index=True)
    st.caption("Variant comparison and other reference-based interfaces are not available until the "
               "corresponding phases are implemented.")


# --------------------------------------------------------------------------- main
def main() -> None:
    ctl = sidebar_controls()
    st.title("Sequence Intelligence")
    st.markdown('<p class="gs-sub">DNA validation, composition, k-mer, GC skew and six-frame ORF analysis</p>',
                unsafe_allow_html=True)
    st.caption(DISCLAIMER)

    workspace, hist_tab, models_tab, status_tab = st.tabs(["Analysis", "History", "Model performance", "Module status"])
    with workspace:
        mode = st.radio("Input", ["Paste sequence", "Upload FASTA", "Synthetic samples"], horizontal=True)
        records, err = load_records("Paste sequence" if mode == "Paste sequence" else
                                    "Upload FASTA" if mode == "Upload FASTA" else "sample")
        if err:
            st.error(err)
        if mode == "Synthetic samples" and records:
            st.caption("Synthetic test sequences generated by scripts/make_samples.py. They are not biological data.")
        if records:
            if len(records) > 1:
                st.dataframe(pd.DataFrame([{"id": x.id, "length (raw)": len(x.sequence), "description": x.description}
                                           for x in records]), use_container_width=True, hide_index=True)
            chosen = st.selectbox("Record", [x.id for x in records]) if len(records) > 1 else records[0].id
            record = next(x for x in records if x.id == chosen)
            if ctl["no_start_selected"]:
                st.warning("No start codon selected; defaulting to ATG.")
            if ctl["window_error"]:
                st.error(ctl["window_error"])
            if st.button("Run analysis", type="primary", disabled=bool(ctl["window_error"])):
                run_analysis(record, ctl)
        if "report" in st.session_state:
            render_results(st.session_state["report"])
    with hist_tab:
        render_history()
    with models_tab:
        render_models()
    with status_tab:
        render_status()


main()
