#!/usr/bin/env bash
set -euo pipefail

# One-command runner for Step 4:
#   4a: TreeTime molecular clock dating (tMRCA + 95% CI) & Global Mugration (Region + Country transitions)
#   4b: Recombination donor tracing (KL19-OL2a.2 154 kb flanks) + Virulence plasmid vs pSGH10 + Closed CPase plasmid synteny
#   4c: ChromoPainter / fineSTRUCTURE co-ancestry matrix (haploid) + Strict-ST15 sensitivity verification
#
# Usage (polite on shared HPC, default THREADS=8):
#   THREADS=8 bash scripts/run_step4_all.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

export THREADS="${THREADS:-8}"
ENV_BASE="$HOME/.conda/envs"
LOG_FILE="results/summary/step4_run_log.txt"
mkdir -p results/summary

{
  echo "=== KP ST15 Step 4 Pipeline Started: $(date -u '+%Y-%m-%dT%H:%M:%SZ') | THREADS=${THREADS} ==="
  bash scripts/setup_step4_envs.sh

  echo "--- [4a] TreeTime Dating & Global Mugration ---"
  PATH="${ENV_BASE}/kp_treetime/bin:${PATH}" python3 scripts/step4a_treetime_dating_and_mugration.py

  echo "--- [4b] Recombination Donor Tracing & Plasmid Structural Alignment ---"
  PATH="${ENV_BASE}/kp_treetime/bin:${PATH}" python3 scripts/step4b_recomb_donor_and_plasmids.py

  echo "--- [4c] ChromoPainter / fineSTRUCTURE & Sensitivity Check ---"
  bash scripts/step4c_finestructure_and_sensitivity.sh

  echo "=== KP ST15 Step 4 Pipeline Finished: $(date -u '+%Y-%m-%dT%H:%M:%SZ') ==="
} 2>&1 | tee "$LOG_FILE"

echo "[DONE] Push Step 4 compact summaries back to GitHub:"
echo "  git add results/summary/step4*"
echo "  git commit -m 'Add Step 4 summaries (TreeTime dating/mugration, donor BLAST, plasmids, fineSTRUCTURE)'"
echo "  env -u GIT_ASKPASS -u VSCODE_GIT_ASKPASS_MAIN -u VSCODE_GIT_IPC_HANDLE git push origin main"
