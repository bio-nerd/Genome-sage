"""Benchmark Phase 1 sequence analysis (wall time per stage, peak RSS, report size).

Usage:
    python scripts/benchmark.py                    # 200 bp, 10 kb, 100 kb, 1 Mb
    python scripts/benchmark.py --sizes 1000000 --repeat 5
    python scripts/benchmark.py --json bench.json

Each size runs in a fresh subprocess so peak RSS (ru_maxrss) is not polluted by earlier
sizes. Sequences are pseudo-random A/C/G/T (fixed seed), i.e. synthetic data, so the ORF
count reflects chance ORFs only. Only the sizes you pass are measured; nothing is
extrapolated.
"""
from __future__ import annotations

import argparse
import json
import platform
import random
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_SIZES = [200, 10_000, 100_000, 1_000_000]


def _make_sequence(n: int, seed: int = 20240607) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=n))


def _timed(fn, repeat: int):
    best, result = float("inf"), None
    for _ in range(repeat):
        t0 = time.perf_counter()
        result = fn()
        best = min(best, time.perf_counter() - t0)
    return best, result


def _child(n: int, repeat: int) -> dict:
    sys.path.insert(0, str(ROOT))
    from src.interpretation import report as rep
    from src.preprocessing import features as f
    from src.preprocessing.orf import find_orfs
    from src.preprocessing.preprocessing import preprocess_sequence

    raw = _make_sequence(n)
    stages: dict[str, float] = {}
    stages["preprocess"], pre = _timed(lambda: preprocess_sequence(raw, max_length=10_000_000), repeat)
    seq = pre.sequence
    stages["nucleotide_counts"], _ = _timed(lambda: f.nucleotide_counts(seq), repeat)
    stages["windowed_gc(200/100)"], _ = _timed(lambda: f.windowed_gc(seq, 200, 100), repeat)
    stages["windowed_gc_skew(200/100)"], _ = _timed(lambda: f.windowed_gc_skew(seq, 200, 100), repeat)
    stages["cumulative_gc_skew"], _ = _timed(lambda: f.cumulative_gc_skew(seq, 1000), repeat)
    stages["kmer_counts(k=3)"], _ = _timed(lambda: f.kmer_counts(seq, 3), repeat)
    stages["kmer_counts(k=8)"], _ = _timed(lambda: f.kmer_counts(seq, 8), repeat)
    stages["sequence_quality"], _ = _timed(lambda: f.sequence_quality(seq), repeat)
    stages["find_orfs(min 30 aa)"], orfs = _timed(lambda: find_orfs(seq, min_protein_length_aa=30), repeat)
    stages["build_analysis_report (total)"], report = _timed(
        lambda: rep.build_analysis_report("bench", "", pre, organism="Homo sapiens", assembly="GRCh38"), repeat)
    stages["report_to_json"], js = _timed(lambda: rep.report_to_json(report), repeat)
    try:
        stages["report_to_pdf"], pdf = _timed(lambda: rep.report_to_pdf(report), 1)
        pdf_bytes = len(pdf)
    except Exception as exc:  # reported, not hidden
        pdf_bytes, stages["report_to_pdf"] = None, None
        print(f"PDF stage failed: {exc}", file=sys.stderr)
    return {
        "length_nt": n,
        "stages_seconds": stages,
        "orf_count": len(orfs),
        "json_bytes": len(js.encode()),
        "pdf_bytes": pdf_bytes,
        "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,  # Linux: KiB
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=DEFAULT_SIZES)
    ap.add_argument("--repeat", type=int, default=3, help="best-of-N for each stage")
    ap.add_argument("--json", type=Path)
    ap.add_argument("--child", type=int, help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.child:
        print(json.dumps(_child(args.child, args.repeat)))
        return
    results = []
    for n in args.sizes:
        out = subprocess.run([sys.executable, __file__, "--child", str(n), "--repeat", str(args.repeat)],
                             capture_output=True, text=True, check=True)
        results.append(json.loads(out.stdout.strip().splitlines()[-1]))
    env = {"python": platform.python_version(), "platform": platform.platform(), "machine": platform.machine()}
    print(json.dumps({"environment": env, "results": results}, indent=2))
    if args.json:
        args.json.write_text(json.dumps({"environment": env, "results": results}, indent=2))


if __name__ == "__main__":
    main()
