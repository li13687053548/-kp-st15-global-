#!/usr/bin/env bash
set -euo pipefail

# Step 4c: ChromoPainter + fineSTRUCTURE co-ancestry matrix (haploid bacterial mode, Nat Commun 2026 Fig. 2)
#          + Strict-ST15 5-strain sensitivity check
# Usage: THREADS=8 bash scripts/step4c_finestructure_and_sensitivity.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-8}"
ENV_BASE="$HOME/.conda/envs"
FS_BIN="${ENV_BASE}/kp_finestructure/bin"

mkdir -p work/finestructure results/summary

# 1. Prepare balanced panel (~245 genomes) ChromoPainter inputs + strict-ST15 sensitivity JSON
PATH="${FS_BIN}:${PATH}" python3 scripts/run_finestructure_prep.py

# 2. Run fs (ChromoPainter + fineSTRUCTURE v4.1) in haploid mode (-ploidy 1)
if [ ! -f "results/summary/step4c_finestructure_chunkcounts.tsv" ]; then
  echo "[Step 4c] Running fineSTRUCTURE (fs) haploid pipeline with THREADS=${THREADS}..."
  cd work/finestructure
  # Use fs automated pipeline: linked haploid bacterial model (-ploidy 1)
  PATH="${FS_BIN}:${PATH}" fs st15_fs.cp \
    -n \
    -idfile st15.ids \
    -phasefiles st15.phase \
    -recombfiles st15.recombfile \
    -ploidy 1 \
    -numthreads "$THREADS" \
    -s3iters 50000 \
    -s4iters 25000 \
    -go

  cd "$ROOT_DIR"
  # Locate and copy compact co-ancestry matrix and fineSTRUCTURE population tree to results/summary/
  CC_FILE=$(find work/finestructure -name "*linked.chunkcounts.out" -o -name "*chunkcounts.out" | head -n 1 || true)
  TREE_XML=$(find work/finestructure -name "*linked_tree.xml" -o -name "*tree.xml" | head -n 1 || true)
  if [ -n "$CC_FILE" ]; then
    cp "$CC_FILE" results/summary/step4c_finestructure_chunkcounts.tsv
    echo "[Step 4c] Exported co-ancestry matrix -> results/summary/step4c_finestructure_chunkcounts.tsv"
  fi
  if [ -n "$TREE_XML" ]; then
    cp "$TREE_XML" results/summary/step4c_finestructure_tree.xml
    echo "[Step 4c] Exported fineSTRUCTURE tree -> results/summary/step4c_finestructure_tree.xml"
  fi
fi

echo "[Step 4c] Done!"
