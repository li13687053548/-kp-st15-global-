#!/usr/bin/env bash
set -euo pipefail

# One-command runner for Step 2 (2a -> 2b -> 2c) on Linux HPC with conda/mamba
# Usage:
#   conda activate kp_st15_core
#   THREADS=32 bash scripts/run_step2_all.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

export THREADS="${THREADS:-16}"
LOG_FILE="results/summary/step2_run_log.txt"
mkdir -p results/summary

# Preflight check: verify kp_st15_core tools are on PATH
MISSING_TOOLS=()
for cmd in kleborate abricate snippy snp-dists run_gubbins.py iqtree2 plink nucmer bcftools parallel; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    MISSING_TOOLS+=("$cmd")
  fi
done
if [ "${#MISSING_TOOLS[@]}" -gt 0 ]; then
  echo "[ERROR] Missing required tools on PATH: ${MISSING_TOOLS[*]}"
  echo "[ERROR] Please activate the conda environment first: conda activate kp_st15_core"
  echo "[ERROR] If not created yet: mamba env create -f envs/kp_st15_core.yml"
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
