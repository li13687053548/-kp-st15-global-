#!/usr/bin/env bash
set -euo pipefail

# One-command runner for Step 5:
#   Comparative genomic analysis of the ST15-KL19-OL2a.2 ~198 kb chromosomal recombination tract
#   across global non-ST15 K. pneumoniae lineages carrying KL19 + OL2a.2
#
# Usage (recommended in screen on hpc-lkc-bi1):
#   THREADS=24 bash scripts/run_step5.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

export THREADS="${THREADS:-16}"
export MAX_PER_ST="${MAX_PER_ST:-8}"
export MIN_ST_COUNT="${MIN_ST_COUNT:-3}"

ENV_BASE="$HOME/.conda/envs"
LOG_FILE="results/summary/step5_run_log.txt"
mkdir -p results/summary

{
  echo "=== KP ST15 Step 5 Comparative Recombination Tract Analysis Started: $(date -u '+%Y-%m-%dT%H:%M:%SZ') | THREADS=${THREADS} | MAX_PER_ST=${MAX_PER_ST} ==="
  PATH="${ENV_BASE}/kp_snippy/bin:${ENV_BASE}/kp_gubbins/bin:${ENV_BASE}/kp_kleborate/bin:${PATH}" \
    python3 scripts/step5_kl19_recomb_comparative.py
  echo "=== KP ST15 Step 5 Finished: $(date -u '+%Y-%m-%dT%H:%M:%SZ') ==="
} 2>&1 | tee "$LOG_FILE"

echo ""
echo "[DONE] Push compact Step 5 summaries back to GitHub:"
echo "  git add results/summary/step5_*"
echo "  git commit -m 'Add Step 5 comparative KL19-OL2a.2 recombination tract outputs'"
echo "  env -u GIT_ASKPASS -u VSCODE_GIT_ASKPASS_MAIN -u VSCODE_GIT_IPC_HANDLE git push origin main"
