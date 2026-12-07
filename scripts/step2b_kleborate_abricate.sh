#!/usr/bin/env bash
set -euo pipefail

# Step 2b: Unified Kleborate + Abricate (ResFinder, VFDB, PlasmidFinder; --minid 95 --mincov 95)
# Automatically uses isolated envs under $HOME/.conda/envs/ (kp_kleborate, kp_abricate)
# Usage: THREADS=32 bash scripts/step2b_kleborate_abricate.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-16}"
ENV_BASE="$HOME/.conda/envs"
KLEB_BIN="${ENV_BASE}/kp_kleborate/bin"
ABRI_BIN="${ENV_BASE}/kp_abricate/bin"

mkdir -p work/kleborate work/abricate results/summary

GENOME_LIST="work/genome_list.txt"
find data/genomes -maxdepth 1 -name "*.fna" | sort > "$GENOME_LIST"
N_GENOMES=$(wc -l < "$GENOME_LIST")
echo "[Step 2b] Running unified annotation on ${N_GENOMES} genomes with THREADS=${THREADS}"

# 1. Kleborate (v3 or v2 auto-detect)
if [ ! -f "work/kleborate/klebsiella_pneumo_complex_output.txt" ] && [ ! -f "work/kleborate/kleborate_out.tsv" ]; then
  echo "[Step 2b] Running Kleborate..."
  PATH="${KLEB_BIN}:${PATH}" bash -c '
    set -euo pipefail
    if kleborate --version 2>&1 | grep -qE "v?3\."; then
      kleborate -a $(cat work/genome_list.txt) -o work/kleborate -p kpsc --trim_headers
    else
      kleborate --all -a $(cat work/genome_list.txt) -o work/kleborate/kleborate_out.tsv
    fi
  '
fi

# 2. Abricate (ResFinder, VFDB, PlasmidFinder; --minid 95 --mincov 95 as in Nat Commun 2026)
PATH="${ABRI_BIN}:${PATH}" abricate --setupdb >/dev/null 2>&1 || true

for DB in resfinder vfdb plasmidfinder; do
  RAW_OUT="work/abricate/${DB}_raw.tsv"
  SUM_OUT="results/summary/step2b_abricate_${DB}_summary.tsv"
  if [ ! -f "$SUM_OUT" ]; then
    echo "[Step 2b] Running Abricate db=${DB} (--minid 95 --mincov 95)..."
    PATH="${ABRI_BIN}:${PATH}" abricate --db "$DB" --minid 95 --mincov 95 --threads "$THREADS" $(cat "$GENOME_LIST") > "$RAW_OUT"
    PATH="${ABRI_BIN}:${PATH}" abricate --summary "$RAW_OUT" > "$SUM_OUT"
  fi
done

# 3. Build compact summary JSON + merged genotype table for GitHub sync
python3 scripts/summarize_step2b.py
echo "[Step 2b] Done. Compact summaries written to results/summary/step2b_*"
