# Phase 1 status

> Superseded for verification status by `docs/PHASE1_1_STABILIZATION.md` (Phase 1.1). The test count and verification notes below describe the original Phase 1 build.

## Completed (implemented and unit-tested)
- Repository structure, config, logging, explicit exceptions
- DNA validation/preprocessing, FASTA parsing/writing
- GC/AT, nucleotide stats, windowed GC, GC skew (windowed/cumulative), CpG obs/exp
- k-mers (incl. canonical), reverse complement (IUPAC)
- Six-frame ORF detection, cross-checked against an independent brute-force implementation on 60 random sequences
- Sequence quality metrics, JSON/PDF report, history store, empty model registry reader
- Streamlit dashboard (Overview, GC, skew, k-mers, ORF map/table, report export, history, model performance (empty state), module status)

## Verification performed in the build sandbox (Python 3.12, no network)
- Test result: **50 passed, 0 failed** (50 tests in tests/)
- pytest could not be installed offline, so the real test files were executed with a small stand-in runner (supports raises, parametrize, tmp_path, monkeypatch). Please run `pytest` yourself.
- Streamlit and Plotly could not be installed. app.py and plots.py were executed against stubbed modules, which verifies Python logic (data flow, report creation, history writing) but **not real rendering**. Launch the app once and check the visuals.
- Dockerfile and pinned versions in requirements*.txt were not built/installed here.
- Performance: 1 Mb random sequence analysed in about 1 s (ORFs, k-mers, GC windows).

## Not implemented (remaining work)
- Phase 2: GENCODE/Gene Intelligence. Phase 3: ENCODE/JASPAR regulatory. Phase 4: splicing models. Phase 5: variants, ClinVar, gnomAD, variant comparison UI. Phase 6: interpretation engine. Phase 7: hardening, FastAPI, deployment.
- All ML (CNN/BiLSTM/Transformer, DNABERT-2, training, calibration, region-aware splits): not started, no models exist.
- Dataset version/license/checksum tracking: starts with the first real dataset in Phase 2.
- Organism/reference selection is metadata only.
