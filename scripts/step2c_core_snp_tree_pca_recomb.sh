#!/usr/bin/env bash
set -euo pipefail

# Step 2c: Core-SNP phylogeny (Snippy + Gubbins + IQ-TREE2) + Pairwise SNP distances (snp-dists)
#          + LD-pruned PCA (PLINK v1.9; MAF >= 2%, r^2 <= 0.2) + 1 kb sliding-window K/O recombination scan (MUMmer)
# Aligned with Nature Communications 2026 (PMC12887077)
# Usage: THREADS=32 bash scripts/step2c_core_snp_tree_pca_recomb.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-16}"
REF="data/ref/ST15_ref_SAMN22024781_chr.fna"
mkdir -p work/snippy work/gubbins work/iqtree work/pca work/mummer results/summary

if [ ! -f "$REF" ]; then
  echo "[Step 2c] ERROR: Reference chromosome missing: $REF (run step2a first)"
  exit 1
fi

# 1. Parallel Snippy mapping of all assemblies to ST15-KL24 ancestral complete chromosome
JOBS=$(( THREADS / 4 ))
[ "$JOBS" -lt 1 ] && JOBS=1
echo "[Step 2c] Running Snippy (parallel jobs=${JOBS}, 4 CPUs/job)..."

run_one_snippy() {
  local fna="$1"
  local sample
  sample="$(basename "$fna" .fna)"
  local outdir="work/snippy/${sample}"
  if [ ! -f "${outdir}/snps.aligned.fa" ]; then
    snippy --cpus 4 --outdir "$outdir" --ref "$REF" --ctgs "$fna" --quiet --force
  fi
}
export -f run_one_snippy
export REF

find data/genomes -maxdepth 1 -name "*.fna" | sort | parallel -j "$JOBS" run_one_snippy {}

# 2. Snippy-core alignment + clean full alignment for Gubbins
if [ ! -f "work/snippy/clean.full.aln" ]; then
  echo "[Step 2c] Running snippy-core + snippy-clean_full_aln..."
  snippy-core --ref "$REF" --prefix work/snippy/core work/snippy/SAM*
  snippy-clean_full_aln work/snippy/core.full.aln > work/snippy/clean.full.aln
fi

# 3. Gubbins recombination detection & recombination-free core SNP alignment
if [ ! -f "work/gubbins/st15.filtered_polymorphic_sites.fasta" ]; then
  echo "[Step 2c] Running Gubbins (threads=${THREADS})..."
  run_gubbins.py \
    --prefix work/gubbins/st15 \
    --threads "$THREADS" \
    --tree-builder iqtree \
    --model GTRGAMMA \
    work/snippy/clean.full.aln
fi

# 4. Pairwise recombination-free SNP distance matrix
if [ ! -f "work/gubbins/st15_recomb_free_snp_dists.tsv" ]; then
  echo "[Step 2c] Computing pairwise SNP distances (snp-dists)..."
  snp-dists work/gubbins/st15.filtered_polymorphic_sites.fasta > work/gubbins/st15_recomb_free_snp_dists.tsv
fi

# 5. Maximum-Likelihood phylogeny (IQ-TREE2, GTR+G, 1000 UFBoot) on recombination-free core SNPs
if [ ! -f "work/iqtree/st15_core_recomb_free.treefile" ]; then
  echo "[Step 2c] Building ML phylogeny with IQ-TREE2..."
  iqtree2 \
    -s work/gubbins/st15.filtered_polymorphic_sites.fasta \
    -m GTR+G \
    -B 1000 \
    -T "$THREADS" \
    -pre work/iqtree/st15_core_recomb_free
fi

# 6. LD-pruned PCA with PLINK v1.9 (MAF >= 0.02, LD pruning r^2 > 0.2 — exact Nat Commun 2026 params)
if [ ! -f "results/summary/step2c_pca_eigenvec.tsv" ]; then
  echo "[Step 2c] Running PLINK LD-pruned PCA..."
  # Use snippy core.vcf (biallelic core SNPs)
  bcftools view -m2 -M2 -v snps work/snippy/core.vcf -Oz -o work/pca/core_biallelic.vcf.gz
  plink --vcf work/pca/core_biallelic.vcf.gz \
    --allow-extra-chr --double-id \
    --maf 0.02 --indep-pairwise 50 10 0.2 \
    --out work/pca/pruned
  plink --vcf work/pca/core_biallelic.vcf.gz \
    --allow-extra-chr --double-id \
    --extract work/pca/pruned.prune.in \
    --pca 10 \
    --out work/pca/st15_pca
  cp work/pca/st15_pca.eigenvec results/summary/step2c_pca_eigenvec.tsv
  cp work/pca/st15_pca.eigenval results/summary/step2c_pca_eigenval.txt
fi

# 7. MUMmer 1 kb sliding-window SNP density: ST15-KL19-OL2a.2 complete chromosome vs ancestral ST15-KL24-OL2a.1
KL19_CHR="data/ref/ST15_KL19_SAMN16770105_chr.fna"
if [ -f "$KL19_CHR" ] && [ ! -f "results/summary/step2c_mummer_KL19_vs_KL24_1kb_snps.tsv" ]; then
  echo "[Step 2c] Running MUMmer 1 kb SNP density scan (KL19-OL2a.2 vs KL24-OL2a.1)..."
  nucmer --prefix=work/mummer/kl19_vs_kl24 "$REF" "$KL19_CHR"
  delta-filter -1 work/mummer/kl19_vs_kl24.delta > work/mummer/kl19_vs_kl24.1delta
  show-snps -ClrT work/mummer/kl19_vs_kl24.1delta > work/mummer/kl19_vs_kl24.snps
fi

# 8. Export compact trees, Gubbins recombination stats, SNP distance summary & MUMmer 1 kb windows to results/summary/
cp work/iqtree/st15_core_recomb_free.treefile results/summary/step2c_st15_ml_recomb_free.nwk
cp work/gubbins/st15.per_branch_statistics.csv results/summary/step2c_gubbins_branch_stats.csv
cp work/gubbins/st15.recombination_predictions.gff results/summary/step2c_gubbins_recomb_regions.gff
python3 scripts/summarize_step2c.py

echo "[Step 2c] Done! All compact summary files are in results/summary/"
