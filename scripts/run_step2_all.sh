#!/usr/bin/env bash
set -euo pipefail

# One-command runner for Step 2 (2a -> 2b -> 2c) using 4 conflict-free isolated conda envs
# Usage:
#   bash scripts/setup_envs.sh      # once
#   THREADS=32 bash scripts/run_step2_all.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

export THREADS="${THREADS:-16}"
ENV_BASE="$HOME/.conda/envs"
LOG_FILE="results/summary/step2_run_log.txt"
mkdir -p results/summary

# Preflight check for the 4 isolated conda envs
MISSING_ENVS=()
for e in kp_kleborate kp_abricate kp_snippy kp_gubbins; do
  if [ ! -d "${ENV_BASE}/${e}/bin" ]; then
    MISSING_ENVS+=("$e")
  fi
done
if [ "${#MISSING_ENVS[@]}" -gt 0 ]; then
  echo "[ERROR] Missing isolated conda envs under ${ENV_BASE}: ${MISSING_ENVS[*]}"
  echo "[ERROR] Run once first: bash scripts/setup_envs.sh"
  exit 1
fi

{
  echo "=== KP ST15 Step 2 Pipeline Started: $(date -u '+%Y-%m-%dT%H:%M:%SZ') | THREADS=${THREADS} ==="
  bash scripts/step2a_download_ncbi_862.sh
  bash scripts/step2b_kleborate_abricate.sh
  bash scripts/step2c_core_snp_tree_pca_recomb.sh
  echo "=== KP ST15 Step 2 Pipeline Finished: $(date -u '+%Y-%m-%dT%H:%M:%SZ') ==="
} 2>&1 | tee "$LOG_FILE"

echo ""
echo "[DONE] Now push ONLY compact summaries back to GitHub:"
echo "  git add results/summary/"
echo "  git commit -m 'Add Step 2 summary results (Kleborate, Abricate, ML tree, Gubbins, PCA, MUMmer)'"
echo "  git push origin main"
