# GENOME-SAGE (Phase 1.1 - stabilised)

Modular platform for DNA sequence analysis. **Phase 1 implements Sequence Intelligence only**; the other five modules are not implemented and are labelled as such in the app. There is no machine learning in Phase 1, and no reference data is downloaded or used.

> Research software. Output is computational and is not a medical diagnosis.

## Phase 1 features
- DNA validation/normalisation (IUPAC, RNA->DNA, soft-mask detection, ambiguity policies, length limit) with explicit error messages
- Strict FASTA parser (multi-record, CRLF, duplicate/empty-record detection)
- Nucleotide counts, GC/AT content (global + sliding window), GC skew (windowed + cumulative), CpG obs/exp. Windows always cover the whole sequence; partial final windows are `include`d, `merge`d or `drop`ped explicitly, and step > window is rejected (see `docs/SCIENTIFIC_ASSUMPTIONS.md`, section 12)
- k-mer counts (k = 1-12, optional canonical)
- Reverse complement (full IUPAC)
- Six-frame ORF detection with an explicit translation table (default: table 1, human nuclear; also 2 and 11), ATG-only default start, table-validated alternative initiation codons, optional partial ORFs
- Quality metrics (ambiguity, homopolymers, entropy/low complexity)
- Streamlit dashboard, JSON + PDF reports, persistent analysis history (`reports/history.jsonl`)

## Install
Requires Python 3.11.
```bash
python3.11 -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -r requirements-dev.txt  # runtime + pytest
```

## Run
```bash
streamlit run app.py                 # http://localhost:8501
```
Docker:
```bash
docker build -t genome-sage .
docker run --rm -p 8501:8501 genome-sage   # http://localhost:8501 ; health: /_stcore/health
```

## Test
```bash
pytest -v
```
Phase 1.1 adds `tests/test_phase1_1_regressions.py` (one or more tests per fixed defect) and
`tests/test_app_streamlit.py` (headless Streamlit `AppTest`).

## Verify end to end (Phase 1.1)
```bash
scripts/verify_phase1_1.sh      # clean venv, pinned deps, pytest, benchmarks, docker build/run, port 8501 check
python scripts/benchmark.py     # 200 bp, 10 kb, 100 kb, 1 Mb timings and peak memory
```
Results are written to `verification/`. See `docs/PHASE1_1_STABILIZATION.md` for what was and was not verified in the build sandbox (real pytest, Streamlit and Docker were **not** run there).

## Try it
Choose **Synthetic samples** in the app, or paste e.g. `ATGGCCAAAGGGTTTCCCTAA` (set minimum ORF length to 5). `data/samples/invalid_example.fasta` demonstrates validation errors. Regenerate samples with `python scripts/make_samples.py`.

## Configuration
See `.env.example` (log level, max sequence length, data/models/reports directories).

## Docs
`docs/ARCHITECTURE.md`, `docs/SCIENTIFIC_ASSUMPTIONS.md`, `docs/PHASE1_STATUS.md`, `docs/PHASE1_1_STABILIZATION.md`.
