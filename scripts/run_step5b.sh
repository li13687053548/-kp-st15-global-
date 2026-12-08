#!/usr/bin/env bash
set -euo pipefail

# One-command runner for Step 5b (~45 seconds on hpc-lkc-bi1):
#   Test A: TreeTime clock & root sensitivity excluding 2 Norway basal hyper-recombinants (n=857)
#   Test B: Equal continental subsampling mugration (20 replicates x 2 balanced designs)

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

export THREADS="${THREADS:-16}"
export N_REPS="${N_REPS:-20}"
ENV_BASE="$HOME/.conda/envs"
LOG_FILE="results/summary/step5b_run_log.txt"
mkdir -p results/summary

{
  echo "=== KP ST15 Step 5b Sensitivity Analyses Started: $(date -u '+%Y-%m-%dT%H:%M:%SZ') | THREADS=${THREADS} | N_REPS=${N_REPS} ==="
  PATH="${ENV_BASE}/kp_treetime/bin:${PATH}" python3 scripts/step5b_treetime_sensitivity_and_subsampling.py
  echo "=== KP ST15 Step 5b Finished: $(date -u '+%Y-%m-%dT%H:%M:%SZ') ==="
} 2>&1 | tee "$LOG_FILE"

echo ""
echo "[DONE] Push compact Step 5b summaries back to GitHub:"
echo "  git add results/summary/step5b_*"
echo "  git commit -m 'Add Step 5b TreeTime sensitivity and balanced continental mugration subsampling'"
echo "  env -u GIT_ASKPASS -u VSCODE_GIT_ASKPASS_MAIN -u VSCODE_GIT_IPC_HANDLE git push origin main"
