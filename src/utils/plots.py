"""Plotly figure builders. Every figure is built from a report dict (single source of truth)."""
from __future__ import annotations

import plotly.graph_objects as go
from plotly.subplots import make_subplots

from src.preprocessing.orf import FRAME_LABELS

PALETTE = {"navy": "#14324A", "teal": "#1B7F8C", "amber": "#C8841A", "red": "#B23A48", "grey": "#8A97A3"}
_BASE_LAYOUT = dict(template="plotly_white", font=dict(family="Inter, Segoe UI, Arial", size=13),
                    margin=dict(l=50, r=20, t=50, b=45))


def _layout(fig: go.Figure, title: str, height: int = 380) -> go.Figure:
    fig.update_layout(title=title, height=height, **_BASE_LAYOUT)
    return fig


def composition_figure(report: dict) -> go.Figure:
    c = report["composition"]["counts"]
    labels = ["A", "C", "G", "T", "N", "other_ambiguous"]
    colors = [PALETTE["teal"], PALETTE["navy"], PALETTE["amber"], PALETTE["red"], PALETTE["grey"], PALETTE["grey"]]
    fig = go.Figure(go.Bar(x=labels, y=[c[x] for x in labels], marker_color=colors))
    fig.update_yaxes(title="Count")
    return _layout(fig, "Nucleotide composition", 340)


def gc_figure(report: dict) -> go.Figure:
    w = report["gc_windows"]
    x = [(s + e) / 2 for s, e, _ in w]
    y = [v for _, _, v in w]
    fig = go.Figure(go.Scatter(x=x, y=y, mode="lines", line=dict(color=PALETTE["teal"], width=2), name="Window GC"))
    mean = report["composition"]["gc_content"]
    if mean is not None:
        fig.add_hline(y=mean, line_dash="dash", line_color=PALETTE["grey"],
                      annotation_text=f"Overall {mean:.1%}", annotation_position="top left")
    p = report["parameters"]
    fig.update_xaxes(title="Position (nt, window midpoint)")
    fig.update_yaxes(title="GC fraction", range=[0, 1], tickformat=".0%")
    return _layout(fig, f"GC content (window {p['gc_window']} nt, step {p['gc_step']} nt)")


def skew_figure(report: dict) -> go.Figure:
    w = report["gc_skew_windows"]
    cum = report["gc_skew_cumulative"]
    fig = make_subplots(rows=2, cols=1, shared_xaxes=False, vertical_spacing=0.18,
                        subplot_titles=("Windowed GC skew (G-C)/(G+C)", "Cumulative (G-C)"))
    fig.add_trace(go.Scatter(x=[(s + e) / 2 for s, e, _ in w], y=[v for _, _, v in w], mode="lines",
                             line=dict(color=PALETTE["navy"]), name="GC skew"), row=1, col=1)
    fig.add_hline(y=0, line_color=PALETTE["grey"], line_dash="dot", row=1, col=1)
    fig.add_trace(go.Scatter(x=[e for e, _ in cum], y=[v for _, v in cum], mode="lines",
                             line=dict(color=PALETTE["amber"]), name="Cumulative"), row=2, col=1)
    fig.update_yaxes(range=[-1, 1], row=1, col=1)
    fig.update_xaxes(title="Position (nt)", row=2, col=1)
    fig.update_layout(showlegend=False)
    return _layout(fig, "GC skew", 520)


def kmer_figure(report: dict) -> go.Figure:
    top = report["kmers"]["top"]
    fig = go.Figure(go.Bar(x=[t["kmer"] for t in top], y=[t["count"] for t in top], marker_color=PALETTE["teal"]))
    kind = "canonical " if report["kmers"]["canonical"] else ""
    fig.update_yaxes(title="Count")
    return _layout(fig, f"Top {len(top)} {kind}{report['kmers']['k']}-mers", 340)


def orf_map_figure(report: dict) -> go.Figure:
    """Six-frame ORF map: one row per frame; positions are forward-strand coordinates."""
    items = report["orfs"]["items"]
    length = report["input"]["length_nt"]
    fig = go.Figure()
    for idx, frame in enumerate(FRAME_LABELS):
        y_val = 3 - idx if idx < 3 else 2 - idx  # +1,+2,+3 above axis; -1,-2,-3 below
        rows = [o for o in items if o["frame"] == frame]
        if not rows:
            continue
        xs, ys, hov = [], [], []
        for o in rows:
            xs += [o["start_1based"], o["end_1based"], None]
            ys += [y_val, y_val, None]
            text = (f"{o['orf_id']} | {o['length_aa']} aa | {o['start_1based']:,}-{o['end_1based']:,}"
                    f" | {'complete' if o['complete'] else 'partial (no stop)'}")
            hov += [text, text, None]
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", text=hov, hoverinfo="text", name=f"Frame {frame}",
                                 line=dict(width=10, color=PALETTE["teal"] if frame[0] == "+" else PALETTE["amber"])))
    fig.update_yaxes(tickmode="array", tickvals=[3, 2, 1, -1, -2, -3],
                     ticktext=list(FRAME_LABELS), range=[-3.8, 3.8], title="Reading frame")
    fig.update_xaxes(range=[0, max(length, 1)], title="Position on forward strand (nt)")
    fig.add_hline(y=0, line_color=PALETTE["grey"])
    fig.update_layout(showlegend=False)
    return _layout(fig, f"Six-frame ORF map ({report['orfs']['count']} candidate ORFs)", 420)
