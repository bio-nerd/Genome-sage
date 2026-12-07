import json

import pytest

from config import MODULE_STATUS, get_settings
from src.interpretation.report import build_analysis_report, report_summary, report_to_json, report_to_pdf
from src.ml.registry import RegistryError, load_registry
from src.preprocessing.fasta import parse_fasta_file
from src.preprocessing.preprocessing import preprocess_sequence
from src.utils.exceptions import HistoryError, SequenceValidationError
from src.utils.history import HistoryStore
from src.utils.logging_utils import setup_logging

SEQ = "GCC" + "ATGAAACCCGGGTTTTAA" * 3 + "ATNN"


def _report(seq=SEQ, **params):
    pre = preprocess_sequence(seq)
    return build_analysis_report("rec<1>", "desc & more", pre, organism="Homo sapiens", assembly="GRCh38",
                                 params={"min_orf_aa": 3, **params})


def test_report_contents_are_computed_values():
    r = _report()
    assert r["input"]["length_nt"] == len(SEQ)
    assert len(r["input"]["sha256"]) == 64
    assert r["composition"]["counts"]["N"] == 2
    assert r["orfs"]["count"] == len(r["orfs"]["items"]) >= 3
    assert r["kmers"]["total"] == sum(t["count"] for t in r["kmers"]["top"]) or r["kmers"]["total"] >= 1
    assert r["module_status"] == MODULE_STATUS
    assert "not a medical diagnosis" in r["disclaimer"]


def test_report_refuses_invalid_sequence():
    with pytest.raises(SequenceValidationError):
        build_analysis_report("x", "", preprocess_sequence("ATGXX"), organism="Homo sapiens", assembly="GRCh38")


def test_report_json_roundtrip_and_pdf_bytes():
    r = _report()
    assert json.loads(report_to_json(r))["input"]["record_id"] == "rec<1>"
    pdf = report_to_pdf(r)
    assert pdf.startswith(b"%PDF") and len(pdf) > 1000


def test_pdf_with_no_orfs_and_odd_characters():
    pre = preprocess_sequence("ACGT" * 5)
    r = build_analysis_report("id\u2192x", "caf\u00e9 \u2603", pre, organism="Homo sapiens", assembly="GRCh38",
                              params={"min_orf_aa": 30})
    assert r["orfs"]["count"] == 0
    assert report_to_pdf(r).startswith(b"%PDF")


def test_history_store(tmp_path):
    store = HistoryStore(tmp_path / "sub" / "h.jsonl")
    assert store.load() == []
    store.append(report_summary(_report()))
    store.append({"record_id": "second"})
    rows = store.load()
    assert rows[0]["record_id"] == "second" and len(rows) == 2  # newest first
    assert len(store.load(limit=1)) == 1
    (tmp_path / "sub" / "h.jsonl").write_text("not json\n")
    with pytest.raises(HistoryError):
        store.load()
    store.clear()
    assert store.load() == []


def test_model_registry_empty_and_validation(tmp_path):
    assert load_registry(tmp_path) == []
    (tmp_path / "registry.json").write_text("{}")
    with pytest.raises(RegistryError):
        load_registry(tmp_path)
    (tmp_path / "registry.json").write_text('[{"name": "m"}]')
    with pytest.raises(RegistryError):
        load_registry(tmp_path)
    entry = {"name": "m", "version": "1", "task": "t", "checkpoint": "c", "dataset": {}, "metrics": {"auroc": 0.5}}
    (tmp_path / "registry.json").write_text(json.dumps([entry]))
    assert load_registry(tmp_path)[0].metrics == {"auroc": 0.5}


def test_shipped_registry_is_empty():
    assert load_registry(get_settings().models_dir) == []


def test_settings_validation(monkeypatch):
    monkeypatch.setenv("GENOME_SAGE_MAX_SEQUENCE_LENGTH", "abc")
    with pytest.raises(ValueError):
        get_settings()
    monkeypatch.setenv("GENOME_SAGE_MAX_SEQUENCE_LENGTH", "123")
    assert get_settings().max_sequence_length == 123


def test_logging_setup_idempotent():
    setup_logging("DEBUG")
    setup_logging("INFO")
    with pytest.raises(ValueError):
        setup_logging("LOUD")


def test_shipped_samples_parse_and_analyse():
    root = get_settings().data_dir / "samples"
    recs = parse_fasta_file(root / "synthetic_samples.fasta")
    assert len(recs) == 5
    for rec in recs:
        pre = preprocess_sequence(rec.sequence)
        assert pre.is_valid, rec.id
        build_analysis_report(rec.id, rec.description, pre, organism="Homo sapiens", assembly="GRCh38")
    plus = preprocess_sequence(recs[0].sequence)
    planted = [o for o in build_analysis_report("p", "", plus, organism="Homo sapiens",
                                                assembly="GRCh38", params={"min_orf_aa": 100})["orfs"]["items"]
               if o["strand"] == "+" and o["end_1based"] == 563]
    assert planted, "planted forward ORF ending at 563 was not detected"
    bad = parse_fasta_file(root / "invalid_example.fasta")[0]
    assert not preprocess_sequence(bad.sequence).is_valid
