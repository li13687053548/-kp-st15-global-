#!/usr/bin/env bash
set -euo pipefail

# Step 2c: Core-SNP phylogeny (Snippy + Gubbins + IQ-TREE2) + Pairwise SNP distances (snp-dists)
#          + LD-pruned PCA (PLINK; MAF >= 2%, r^2 <= 0.2) + 1 kb sliding-window K/O recombination scan (MUMmer)
# Automatically uses isolated envs under $HOME/.conda/envs/ (kp_snippy, kp_gubbins)
# Usage: THREADS=32 bash scripts/step2c_core_snp_tree_pca_recomb.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-16}"
ENV_BASE="$HOME/.conda/envs"
SNIPPY_BIN="${ENV_BASE}/kp_snippy/bin"
GUBBINS_BIN="${ENV_BASE}/kp_gubbins/bin"

REF="data/ref/ST15_ref_SAMN22024781_chr.fna"
mkdir -p work/snippy work/gubbins work/iqtree work/pca work/mummer results/summary

if [ ! -f "$REF" ]; then
  echo "[Step 2c] ERROR: Reference chromosome missing: $REF (run step2a first)"
  exit 1
fi

# 0. Fix known bioconda bug: bwa 0.7.19 breaks snippy 4.6.0 (@RG literal tab error)
# Note: `bwa` with no args exits 1, so capture output with `|| true` to avoid pipefail false-negative!
BWA_INFO="$("${SNIPPY_BIN}/bwa" 2>&1 || true)"
if echo "$BWA_INFO" | grep -q "0.7.19"; then
  echo "[Step 2c] Detected bwa 0.7.19 (incompatible with snippy 4.6.0); pinning bwa=0.7.17..."
  MM="$HOME/.local/bin/micromamba"
  [ -x "$MM" ] || MM="micromamba"
  "$MM" install -y -p "${ENV_BASE}/kp_snippy" -c bioconda -c conda-forge "bwa=0.7.17"
fi

# Fix snippy @RG literal-tab bug: in Perl double-quoted strings, \t emits a literal TAB (0x09) which bwa rejects;
# double-escaping to \\t emits literal '\t' characters required by bwa mem -R.
python3 - "${SNIPPY_BIN}/snippy" <<'PY'
import re, sys
p = sys.argv[1]
lines = open(p, encoding="utf-8").readlines()
changed = False
for i, line in enumerate(lines):
    if "@RG" in line and "ID:" in line and "SM:" in line:
        print("[Step 2c] snippy @RG BEFORE:", line.strip())
        # First normalize any previous broken patch or literal tab or single \t -> exactly \\t
        s = line.replace("'@RG\\\\tID:'.$rgid.'\\\\tSM:'.$rgid", r"'\@RG\\tID:$rgid\\tSM:$rgid'")
        s = re.sub(r"(@RG)(?:\t|(?<!\\)\\t)(ID:)", r"\1\\\\t\2", s)
        s = re.sub(r"(ID:[^\s'\"\\]+)(?:\t|(?<!\\)\\t)(SM:)", r"\1\\\\t\2", s)
        if s != line:
            lines[i] = s
            changed = True
        print("[Step 2c] snippy @RG AFTER: ", lines[i].strip())
if changed:
    open(p, "w", encoding="utf-8").writelines(lines)
PY

# Ensure kp_snippy/bin/python exists and replace legacy Python2 fasta_generate_regions.py with Python3 equivalent
if [ ! -x "${SNIPPY_BIN}/python" ]; then
  ln -sf "$(command -v python3)" "${SNIPPY_BIN}/python"
  echo "[Step 2c] Linked ${SNIPPY_BIN}/python -> $(command -v python3)"
fi
cat > "${SNIPPY_BIN}/fasta_generate_regions.py" <<'PY'
#!/usr/bin/env python3
import sys

if len(sys.argv) != 3:
    print("usage:", sys.argv[0], "<fasta file or index file> <region size>")
    sys.exit(1)

fasta_index_file = sys.argv[1]
if not fasta_index_file.endswith(".fai"):
    fasta_index_file = fasta_index_file + ".fai"

region_size = int(sys.argv[2])

with open(fasta_index_file, "r", encoding="utf-8") as f:
    for line in f:
        fields = line.strip().split("\t")
        if len(fields) < 2:
            continue
        chrom_name = fields[0]
        chrom_length = int(fields[1])
        region_start = 0
        while region_start < chrom_length:
            start = region_start
            end = min(region_start + region_size, chrom_length)
            print(f"{chrom_name}:{start}-{end}")
            region_start = end
PY
chmod +x "${SNIPPY_BIN}/fasta_generate_regions.py"

# Replace legacy Python2 vcffirstheader (hardcoded #!/usr/bin/python, absent on RHEL9/Rocky9) with clean Python3
for vf in "${ENV_BASE}/kp_snippy/binaries/noarch/vcffirstheader" "${SNIPPY_BIN}/vcffirstheader"; do
  if [ -e "$vf" ]; then
    cat > "$vf" <<'PY'
#!/usr/bin/env python3
import sys

header_done = False
for line in sys.stdin:
    if line.startswith("#"):
        if not header_done:
            sys.stdout.write(line)
            if line.startswith("#CHROM"):
                header_done = True
    else:
        header_done = True
        sys.stdout.write(line)
PY
    chmod +x "$vf"
  fi
done

# Patch any remaining #!/usr/bin/python shebangs inside kp_snippy/binaries/noarch/
python3 - "${ENV_BASE}/kp_snippy/binaries/noarch" <<'PY'
import glob, os, sys
d = sys.argv[1]
if os.path.isdir(d):
    for p in glob.glob(os.path.join(d, "*")):
        if os.path.isfile(p):
            try:
                raw = open(p, "rb").read()
                if raw.startswith(b"#!/usr/bin/python\n") or raw.startswith(b"#!/usr/bin/python "):
                    raw = b"#!/usr/bin/env python3\n" + raw.split(b"\n", 1)[1]
                    open(p, "wb").write(raw)
                    print("[Step 2c] Patched shebang to python3:", os.path.basename(p))
            except Exception:
                pass
PY

# Fix Perl Vcf.pm @INC mismatch for vcf-consensus (or fallback cleanly to bcftools consensus)
VCF_PM=$(find "${ENV_BASE}/kp_snippy" -name "Vcf.pm" 2>/dev/null | head -n 1 || true)
if [ -n "$VCF_PM" ]; then
  export PERL5LIB="$(dirname "$VCF_PM"):${PERL5LIB:-}"
  echo "[Step 2c] Added Vcf.pm dir to PERL5LIB: $(dirname "$VCF_PM")"
fi
if ! "${SNIPPY_BIN}/perl" -MVcf -e 1 >/dev/null 2>&1; then
  echo "[Step 2c] Vcf.pm unavailable in perl @INC; wrapping vcf-consensus via bcftools consensus..."
  cat > "${SNIPPY_BIN}/vcf-consensus" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
TMPREF=$(mktemp)
trap 'rm -f "$TMPREF"' EXIT
cat > "$TMPREF"
exec bcftools consensus -f "$TMPREF" "$@"
SH
  chmod +x "${SNIPPY_BIN}/vcf-consensus"
fi

# Clean any prior failed snippy sample directories that lack snps.aligned.fa
for d in work/snippy/SAM*; do
  if [ -d "$d" ] && [ ! -f "$d/snps.aligned.fa" ]; then
    rm -rf "$d"
  fi
done

# 1. Parallel Snippy mapping of all assemblies to ST15-KL24 ancestral complete chromosome
JOBS=$(( THREADS / 4 ))
[ "$JOBS" -lt 1 ] && JOBS=1
echo "[Step 2c] Running Snippy (parallel jobs=${JOBS}, 4 CPUs/job)..."

export PATH="${SNIPPY_BIN}:${PATH}"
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

# 1-genome smoke test using pure bash array (no pipe -> no SIGPIPE under pipefail!)
GENOMES=(data/genomes/*.fna)
FIRST_GENOME="${GENOMES[0]}"
FIRST_SAMPLE=$(basename "$FIRST_GENOME" .fna)
echo "[Step 2c] Smoke-testing Snippy on ${FIRST_SAMPLE}..."
run_one_snippy "$FIRST_GENOME"
if [ ! -f "work/snippy/${FIRST_SAMPLE}/snps.aligned.fa" ]; then
  echo "[Step 2c] FATAL: Snippy smoke test failed! Check work/snippy/${FIRST_SAMPLE}/snps.log"
  exit 1
fi
echo "[Step 2c] Smoke test PASSED! Launching full parallel Snippy batch..."

printf '%s\n' "${GENOMES[@]}" | parallel -j "$JOBS" run_one_snippy {}

# 2. Snippy-core alignment + clean full alignment for Gubbins
# Collect only completed Snippy directories containing snps.aligned.fa
SNIPPY_DIRS=()
for d in work/snippy/SAM*; do
  if [ -f "${d}/snps.aligned.fa" ]; then
    SNIPPY_DIRS+=("$d")
  fi
done
echo "[Step 2c] Completed Snippy directories: ${#SNIPPY_DIRS[@]} / ${#GENOMES[@]}"
if [ "${#SNIPPY_DIRS[@]}" -lt 10 ]; then
  echo "[Step 2c] FATAL: Too few completed Snippy outputs (${#SNIPPY_DIRS[@]})"
  exit 1
fi

if [ ! -f "work/snippy/core.full.aln" ]; then
  echo "[Step 2c] Running snippy-core on ${#SNIPPY_DIRS[@]} genomes..."
  if snippy-core --help 2>&1 | grep -q -- "--ref"; then
    snippy-core --ref "$REF" --prefix work/snippy/core "${SNIPPY_DIRS[@]}"
  else
    # Earlier snippy-core reads reference automatically from the snippy dirs and has no --ref flag
    snippy-core --prefix work/snippy/core "${SNIPPY_DIRS[@]}"
  fi
fi

if [ ! -f "work/snippy/clean.full.aln" ]; then
  echo "[Step 2c] Cleaning core.full.aln for Gubbins..."
  if command -v snippy-clean_full_aln >/dev/null 2>&1; then
    snippy-clean_full_aln work/snippy/core.full.aln > work/snippy/clean.full.aln
  else
    python3 - <<'PY'
import re
pat = re.compile(r"[^ACGTN]")
with open("work/snippy/core.full.aln", encoding="utf-8") as fin, \
     open("work/snippy/clean.full.aln", "w", encoding="utf-8") as fout:
    for line in fin:
        if line.startswith(">"):
            fout.write(line)
        else:
            fout.write(pat.sub("N", line.strip().upper()) + "\n")
print("[Step 2c] Cleaned core.full.aln -> clean.full.aln via Python3.")
PY
  fi
fi

# 3. LD-pruned PCA with PLINK (MAF >= 0.02, LD pruning r^2 > 0.2 — exact Nat Commun 2026 params)
if [ ! -f "results/summary/step2c_pca_eigenvec.tsv" ]; then
  echo "[Step 2c] Running PLINK LD-pruned PCA..."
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

# 4. MUMmer 1 kb sliding-window SNP density: ST15-KL19-OL2a.2 vs ancestral ST15-KL24-OL2a.1
KL19_CHR="data/ref/ST15_KL19_SAMN16770105_chr.fna"
if [ -f "$KL19_CHR" ] && [ ! -f "work/mummer/kl19_vs_kl24.snps" ]; then
  echo "[Step 2c] Running MUMmer 1 kb SNP density scan (KL19-OL2a.2 vs KL24-OL2a.1)..."
  nucmer --prefix=work/mummer/kl19_vs_kl24 "$REF" "$KL19_CHR"
  delta-filter -1 work/mummer/kl19_vs_kl24.delta > work/mummer/kl19_vs_kl24.1delta
  show-snps -ClrT work/mummer/kl19_vs_kl24.1delta > work/mummer/kl19_vs_kl24.snps
fi

# 5. Gubbins (fasttree for fast recombination iterations; final ML tree is still built by full IQ-TREE2 GTR+G -B 1000)
if [ ! -f "work/gubbins/st15.filtered_polymorphic_sites.fasta" ]; then
  echo "[Step 2c] Running Gubbins (threads=${THREADS}, tree-builder=fasttree)..."
  PATH="${GUBBINS_BIN}:${PATH}" run_gubbins.py \
    --prefix work/gubbins/st15 \
    --threads "$THREADS" \
    --tree-builder fasttree \
    work/snippy/clean.full.aln
fi

if [ ! -f "work/gubbins/st15_recomb_free_snp_dists.tsv" ]; then
  echo "[Step 2c] Computing pairwise SNP distances (snp-dists)..."
  PATH="${GUBBINS_BIN}:${PATH}" snp-dists work/gubbins/st15.filtered_polymorphic_sites.fasta > work/gubbins/st15_recomb_free_snp_dists.tsv
fi

IQTREE_CMD="iqtree2"
if [ ! -x "${GUBBINS_BIN}/iqtree2" ] && [ -x "${GUBBINS_BIN}/iqtree" ]; then
  IQTREE_CMD="iqtree"
fi

if [ ! -f "work/iqtree/st15_core_recomb_free.treefile" ]; then
  echo "[Step 2c] Building ML phylogeny with ${IQTREE_CMD}..."
  PATH="${GUBBINS_BIN}:${PATH}" "$IQTREE_CMD" \
    -s work/gubbins/st15.filtered_polymorphic_sites.fasta \
    -m GTR+G \
    -B 1000 \
    -T "$THREADS" \
    -pre work/iqtree/st15_core_recomb_free
fi

# 6. Export compact trees, Gubbins recombination stats, SNP distance summary & MUMmer 1 kb windows to results/summary/
cp work/iqtree/st15_core_recomb_free.treefile results/summary/step2c_st15_ml_recomb_free.nwk
cp work/gubbins/st15.per_branch_statistics.csv results/summary/step2c_gubbins_branch_stats.csv
cp work/gubbins/st15.recombination_predictions.gff results/summary/step2c_gubbins_recomb_regions.gff
python3 scripts/summarize_step2c.py

echo "[Step 2c] Done! All compact summary files are in results/summary/"
