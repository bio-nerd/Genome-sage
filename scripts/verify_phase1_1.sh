#!/usr/bin/env bash
# Phase 1.1 end-to-end verification. Run from the project root on a machine with
# Python 3.11, network access to PyPI, and Docker. Writes evidence to verification/.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=verification; mkdir -p "$OUT"

echo "== 1. clean environment + pinned dev dependencies"
rm -rf .venv-verify
python3.11 -m venv .venv-verify
# shellcheck disable=SC1091
source .venv-verify/bin/activate
pip install -r requirements-dev.txt 2>&1 | tail -3
{ python --version; python -m pytest --version; pip freeze; } | tee "$OUT/environment.txt"

echo "== 2. full test suite (real pytest)"
python -m pytest -v --junitxml="$OUT/pytest-junit.xml" 2>&1 | tee "$OUT/pytest.txt"

echo "== 3. benchmarks"
python scripts/benchmark.py --json "$OUT/benchmark.json" > /dev/null
python - <<'PY'
import json; d = json.load(open("verification/benchmark.json"))
for r in d["results"]:
    print(f'{r["length_nt"]:>9,} nt  total {r["stages_seconds"]["build_analysis_report (total)"]:.3f}s  peak RSS {r["peak_rss_mb"]:.0f} MB')
PY

echo "== 4. Docker build + startup + port 8501"
docker build -t genome-sage:phase1.1 . 2>&1 | tee "$OUT/docker-build.txt"
docker rm -f genome-sage-verify >/dev/null 2>&1 || true
docker run -d --name genome-sage-verify -p 8501:8501 genome-sage:phase1.1
trap 'docker logs genome-sage-verify > "$OUT/docker-run.log" 2>&1 || true; docker rm -f genome-sage-verify >/dev/null 2>&1 || true' EXIT
for i in $(seq 1 60); do
  if curl -fsS http://localhost:8501/_stcore/health >/dev/null 2>&1; then break; fi; sleep 2
done
echo "health endpoint: $(curl -fsS http://localhost:8501/_stcore/health)" | tee "$OUT/docker-health.txt"
echo "root page HTTP status: $(curl -s -o /dev/null -w '%{http_code}' http://localhost:8501/)" | tee -a "$OUT/docker-health.txt"
sleep 35   # let the Docker HEALTHCHECK run at least once
echo "container health status: $(docker inspect -f '{{.State.Health.Status}}' genome-sage-verify)" | tee -a "$OUT/docker-health.txt"
echo "ALL VERIFICATION STEPS COMPLETED"
