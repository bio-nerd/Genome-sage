"""End-to-end test of app.py with Streamlit's own headless harness (``streamlit.testing.v1.AppTest``).

Requires the real ``streamlit`` and ``plotly`` packages from requirements.txt.
"""
from streamlit.testing.v1 import AppTest


def _button(at, label):
    return next(b for b in at.button if b.label == label)


def test_app_starts_without_exception():
    at = AppTest.from_file("app.py", default_timeout=60).run()
    assert not at.exception, [e.value for e in at.exception]


def test_sample_analysis_runs_and_stores_report():
    at = AppTest.from_file("app.py", default_timeout=120).run()
    next(r for r in at.radio if r.label == "Input").set_value("Synthetic samples").run()
    _button(at, "Run analysis").click().run()
    assert not at.exception, [e.value for e in at.exception]
    report = at.session_state["report"]
    assert report["windowing"]["uncovered_nt"] == 0
    assert report["orfs"]["translation_table"]["id"] == 1


def test_step_larger_than_window_blocks_analysis():
    at = AppTest.from_file("app.py", default_timeout=60).run()
    next(n for n in at.sidebar.number_input if n.label == "Window step (nt)").set_value(500).run()
    next(r for r in at.radio if r.label == "Input").set_value("Synthetic samples").run()
    assert any("larger than the window" in e.value for e in at.error)
    assert _button(at, "Run analysis").disabled
