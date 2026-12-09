#!/usr/bin/env bash
set -euo pipefail

# Step 5c Combined HPC Wrapper (Isolated; preserves all prior Step 4a/4c/5b outputs):
#   Runs TreeTime and fineSTRUCTURE as DECOUPLED stages so failure in one NEVER aborts the other.
#   You can also run each stage separately:
#     1) TreeTime only:       bash scripts/run_step5c_treetime.sh
#     2) fineSTRUCTURE only:  THREADS=16 bash scripts/step5c_fs_stage2_diag_and_run.sh
#   Or both sequentially:
#     THREADS=16 bash scripts/run_step5c_hpc.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-16}"
RC_TT=0
RC_FS=0

echo "=== [Stage A] Running standalone matched no---aln TreeTime paired arms ==="
bash scripts/run_step5c_treetime.sh || RC_TT=$?
echo "[Stage A] TreeTime wrapper exit code: ${RC_TT}"

echo ""
echo "=== [Stage B] Running standalone fineSTRUCTURE Stage-2 diagnostic & recovery ==="
THREADS="$THREADS" bash scripts/step5c_fs_stage2_diag_and_run.sh || RC_FS=$?
echo "[Stage B] fineSTRUCTURE wrapper exit code: ${RC_FS}"

echo ""
echo "=== Step 5c Combined Wrapper Summary ==="
echo "  TreeTime exit code      : ${RC_TT}"
echo "  fineSTRUCTURE exit code : ${RC_FS}"
echo "Inspect results/summary/step5c_* (including step5c_fs_verification_status.tsv and"
echo "step5c_treetime_paired_noaln.json) before updating any manuscript numbers."

if [ "$RC_TT" -ne 0 ] || [ "$RC_FS" -ne 0 ]; then
  exit 1
fi
