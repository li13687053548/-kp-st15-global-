#!/usr/bin/env bash
set -euo pipefail

# One-command runner for Step 3 (Prokka + Panaroo pangenome + Complete Plasmid structural catalog)
# Usage:
#   bash scripts/setup_step3_envs.sh      # once (~2 min)
#   THREADS=48 bash scripts/run_step3_all.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

export THREADS="${THREADS:-32}"
LOG_FILE="results/summary/step3_run_log.txt"
mkdir -p results/summary

{
  echo "=== KP ST15 Step 3 Pipeline Started: $(date -u '+%Y-%m-%dT%H:%M:%SZ') | THREADS=${THREADS} ==="
  bash scripts/setup_step3_envs.sh
  bash scripts/step3a_prokka_panaroo.sh
  python3 scripts/step3b_complete_plasmids.py
  echo "=== KP ST15 Step 3 Pipeline Finished: $(date -u '+%Y-%m-%dT%H:%M:%SZ') ==="
} 2>&1 | tee "$LOG_FILE"

echo "[DONE] Push Step 3 compact summaries back to GitHub:"
echo "  git add results/summary/step3*"
echo "  git commit -m 'Add Step 3 summaries (Panaroo pangenome + Complete plasmids)'"
echo "  env -u GIT_ASKPASS -u VSCODE_GIT_ASKPASS_MAIN -u VSCODE_GIT_IPC_HANDLE git push origin main"
