# Phase 1.1 stabilisation report

Scope: fixes and verification only. No Phase 2 work, no new modules, no ML. The six-module registry and
package layout are unchanged.

## Verification status (read this first)

The build sandbox had **no network access, no Docker, and no pytest / Streamlit / Plotly installed**
(Python 3.12.3; the project targets 3.11). Therefore:

| Requirement | Status | Evidence |
|---|---|---|
| Real pytest in a clean venv with pinned deps | **NOT DONE here** | pytest 8.3.4 could not be installed (no network). `pytest --version` was never run. Use `scripts/verify_phase1_1.sh`. |
| Full test suite | 249 test cases (parametrised cases expanded) in 6 files executed with a throwaway stand-in runner (**not pytest**): 249 passed, 0 failed. `tests/test_app_streamlit.py` (3 tests, real Streamlit AppTest) was **not executed**. | stand-in is outside the project |
| PDF | **Done** (ReportLab 5.0.1 installed in sandbox; project pins 4.2.5) | `docs/verification/*.pdf`; page bboxes checked with `pdftotext -bbox` |
| Streamlit | **NOT run with real Streamlit.** Control flow executed against a stub; code reviewed for deprecated arguments | see below |
| Docker build / startup / port 8501 | **NOT DONE** (no Docker daemon) | Dockerfile reviewed and hardened; `scripts/verify_phase1_1.sh` performs build, start, health check |
| Benchmarks 200 bp - 1 Mb | **Done** (Python 3.12.3, this sandbox) | `docs/verification/benchmark_sandbox_py312.json` |
| 5 Mb performance | **Not tested, no claim made** | |

## Fixes

### 1. Windowing (`src/preprocessing/features.py`)
Reproduced on the unmodified Phase 1 code:
* 450 nt, window 200, step 100 -> windows ended at 400; the last 50 nt were never analysed (GC, GC skew).
* window 100, step 300, 1000 nt -> 400 of 1000 nt analysed, silently.
* entropy windows (`window == step == 64`) used floor(L/64) windows; 130 nt -> only 128 nt inspected, and 63 trailing nt of a 127 nt sequence were skipped.

Fix: one layout function (`_windows`) used by GC, skew and entropy. Generation stops at the first window that reaches the sequence end; partial final window policy `include` / `merge` / `drop` (default `include`); `step > window` raises `ValueError` unless `allow_gaps=True`; argument validation rejects non-int, bool, <= 0 and unknown policy. `window_coverage()` reports covered/uncovered bases; the report has a new `windowing` section and `quality.entropy_window_coverage`. App: partial-window selector, step > window blocked with a message. (GC/skew values themselves were already computed correctly per window; the defect was coverage. Per-window values are now tested against `gc_content`/`gc_skew` of the same slice.)

### 2. DNA validation
Mixed T/U input (`ATGUUC`) produced two overlapping errors (mixed T/U, then "invalid character U"). Now one message with T and U counts and first U position; other invalid characters (e.g. `X`) are still reported separately and never repeat U. All 15 IUPAC codes, soft-masking, ambiguity policies, digit stripping, length limit unchanged and tested.

### 3. ORF translation (`src/preprocessing/orf.py`)
* Phase 1 accepted GTG/TTG/CTG as starts with no genetic-code concept and translated them literally (GTG -> V).
* Now: explicit `table=` (1 default; 2; 11), default start ATG only, user starts validated against the table's NCBI initiation codons (GTG under table 1 is an error), first residue is Met for any initiation codon, stops from the table (table 2: AGA/AGG), unsupported tables rejected. Table id/name/start/stop codons are recorded in the report and PDF. The app offers only the selected table's initiation codons.
* Behaviour change: ORFs started at a non-ATG codon now begin with `M` (previously the literal residue, e.g. `V`). Old test asserting `VK` was replaced.

### 5. PDF (`src/interpretation/report.py`)
Cells were raw strings (never wrap). Now every cell is a wrapping `Paragraph`; tokens longer than 24 characters may break anywhere; all tables have explicit widths <= 6.9 in (enforced); headings are kept with their tables (two orphaned headings in the first draft were fixed); page footer; Windowing and translation-table sections added. Verified on 193-character record id, 340-character description, 64-character SHA-256: full SHA intact on one line, id reassembles from wrapped lines, all word boxes within x = 57.6..554.4 pt, 3 pages (letter). Regression test checks, via ReportLab, that no wrapped cell line exceeds its column.

### 6. Streamlit (review only)
Pinned Streamlit 1.40.2: `use_container_width` (st.plotly_chart, st.dataframe) is valid. I expect newer Streamlit releases to deprecate it in favour of `width="stretch"`; that is unverified here, so do not bump the pin without re-checking. Removed an unused import; `st.rerun` and `hide_index` are current. Not run against real Streamlit - `tests/test_app_streamlit.py` (AppTest) is provided but unexecuted.

### 7. Docker (review only)
Added headless/no-telemetry env, healthcheck to 127.0.0.1 with start period, `.dockerignore` additions. Not built.

### 8. Performance (see below)
Profiling showed `longest_run` (regex matching every character, called twice) was ~80% of `sequence_quality`. It now matches only runs of length >= 2; equivalence with the old implementation is tested on 400 random sequences x 4 alphabets.

## Benchmarks (sandbox, Python 3.12.3, best of 3, pseudo-random ACGT, default parameters)

| Length | Report total before -> after | sequence_quality before -> after | Peak RSS | JSON size | Chance ORFs (>=30 aa) |
|---|---|---|---|---|---|
| 200 bp | 0.001 -> 0.000 s | ~0 | 30 MB | 0.01 MB | 0 |
| 10 kb | 0.009 -> 0.012 s | 0.004 -> 0.004 s | 30 MB | 0.05 MB | 67 |
| 100 kb | 0.152 -> 0.072 s | 0.066 -> 0.024 s | 34 MB | 0.38 MB | 590 |
| 1 Mb | 0.974 -> 0.820 s | 0.629 -> 0.229 s | 67 MB | 3.81 MB | 5,836 |

(The 10 kb difference is timing noise at the millisecond level.) Remaining cost at 1 Mb: k-mer counting (k=8 ~0.4 s), six-frame ORF scan (~0.23 s), preprocessing. Observed scaling is roughly linear between 100 kb and 1 Mb, but **5 Mb was not measured and no claim is made**. Likely UI bottlenecks (not measured): the full report dict (3.8 MB JSON at 1 Mb, dominated by ORF proteins and window lists) is kept in `st.session_state` and rendered by `st.json`, and Plotly receives ~10k window points per trace.

## Known limitations
* Real pytest / Streamlit / Plotly / Docker results must come from `scripts/verify_phase1_1.sh` on a networked machine.
* Library versions in the sandbox differed from the pins (pandas 3.0.6 vs 2.2.3, ReportLab 5.0.1 vs 4.2.5, Python 3.12 vs 3.11).
* PDF uses built-in Latin-1 fonts; other characters become `?`.
