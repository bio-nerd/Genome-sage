# Architecture

```
app.py (Streamlit UI) --> src/interpretation/report.py --> src/preprocessing/{preprocessing,features,orf,fasta,validation}.py
                      --> src/utils/{plots,history,logging_utils,exceptions}.py
                      --> src/ml/registry.py (reads models/registry.json; empty in Phase 1)
config.py : settings, supported organisms, MODULE_STATUS (honest implementation registry), disclaimer
```

Design rules: pure functions in `src/preprocessing` (no Streamlit/Plotly imports, independently testable); the report dict is the single source of truth for UI, JSON and PDF; errors are explicit (`src/utils/exceptions.py`) and never swallowed.

`src/annotation`, `src/training` and most of `src/ml` are intentionally empty placeholders (docstring only) and are listed as **not implemented** in `MODULE_STATUS`.

## Roadmap
| Phase | Scope |
|---|---|
| 1 | Foundation, sequence intelligence, dashboard (this release) |
| 2 | GENCODE integration, Gene Intelligence |
| 3 | ENCODE + JASPAR, Regulatory Intelligence |
| 4 | Splicing Intelligence (trained models, SpliceAI as benchmark) |
| 5 | Variant Intelligence, ClinVar/gnomAD |
| 6 | Biological Interpretation Engine, prediction fusion |
| 7 | Testing, optimisation, reporting, deployment |
