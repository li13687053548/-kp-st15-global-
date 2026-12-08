#!/usr/bin/env bash
set -euo pipefail

# Step 3a: Parallel Prokka annotation -> Panaroo pangenome (--clean-mode strict) -> Sublineage gene enrichment
# Aligned with Nature Communications 2026 (PMC12887077, Fig. 3)
# Usage: THREADS=48 bash scripts/step3a_prokka_panaroo.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-32}"
ENV_BASE="$HOME/.conda/envs"
PROKKA_BIN="${ENV_BASE}/kp_prokka/bin"
PANAROO_BIN="${ENV_BASE}/kp_panaroo/bin"

mkdir -p work/prokka work/panaroo results/summary

# 1. Parallel Prokka (each job uses 2 CPUs; skip already-annotated samples)
JOBS=$(( THREADS / 2 ))
[ "$JOBS" -lt 1 ] && JOBS=1
echo "[Step 3a] Running parallel Prokka (jobs=${JOBS}, 2 CPUs/job)..."

export PATH="${PROKKA_BIN}:${PATH}"
run_one_prokka() {
  local fna="$1"
  local sample
  sample="$(basename "$fna" .fna)"
  local outdir="work/prokka/${sample}"
  if [ ! -f "${outdir}/${sample}.gff" ]; then
    prokka --cpus 2 --outdir "$outdir" --prefix "$sample" \
      --genus Klebsiella --species pneumoniae \
      --kingdom Bacteria --quiet --force --norrna --notrna "$fna"
  fi
}
export -f run_one_prokka

GENOMES=(data/genomes/*.fna)
printf '%s\n' "${GENOMES[@]}" | parallel -j "$JOBS" run_one_prokka {}

# 2. Collect completed GFFs and run Panaroo (--clean-mode strict)
find work/prokka -maxdepth 2 -name "*.gff" | sort > work/panaroo/gff_list.txt
N_GFF=$(wc -l < work/panaroo/gff_list.txt)
echo "[Step 3a] Completed Prokka GFFs: ${N_GFF}"

if [ ! -f "work/panaroo/out/gene_presence_absence.Rtab" ]; then
  echo "[Step 3a] Running Panaroo (--clean-mode strict --merge_paralogs, threads=${THREADS})..."
  rm -rf work/panaroo/out
  PATH="${PANAROO_BIN}:${PATH}" panaroo \
    -i work/panaroo/gff_list.txt \
    -o work/panaroo/out \
    --clean-mode strict \
    --merge_paralogs \
    --remove-invalid-genes \
    -t "$THREADS"
fi

# 3. Export compact pangenome statistics, Heaps' law curves, and KL-sublineage enriched accessory genes
cp work/panaroo/out/summary_statistics.txt results/summary/step3a_panaroo_summary_stats.txt
PATH="${PANAROO_BIN}:${PATH}" python3 scripts/summarize_step3a_pangenome.py

echo "[Step 3a] Done. Compact summaries written to results/summary/step3a_*"
