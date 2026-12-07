#!/usr/bin/env bash
set -euo pipefail

# Step 2a: Download all 862 NCBI Assembly genomes (GCA_/GCF_) in our locked 1,031 QC-pass ST15 cohort
# Usage: bash scripts/step2a_download_ncbi_862.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

mkdir -p data/genomes data/ref work/ncbi_dl results/summary

ACC_FILE="cohort/ncbi_862_accessions.txt"
MAP_FILE="cohort/ncbi_862_map.tsv"
ZIP_FILE="work/ncbi_dl/ncbi_st15_862.zip"

echo "[Step 2a] Checking existing downloaded genomes..."
EXISTING=$(find data/genomes -maxdepth 1 -name "*.fna" | wc -l)
echo "[Step 2a] Currently present in data/genomes/: ${EXISTING}"

if [ "$EXISTING" -lt 850 ]; then
  if [ ! -f "$ZIP_FILE" ]; then
    echo "[Step 2a] Downloading $(wc -l < "$ACC_FILE") NCBI assemblies via ncbi-datasets-cli..."
    datasets download genome accession \
      --inputfile "$ACC_FILE" \
      --include genome \
      --dehydrated \
      --filename "$ZIP_FILE"
  fi
  mkdir -p work/ncbi_dl/pkg
  if [ ! -f "work/ncbi_dl/pkg/ncbi_dataset/fetch.txt" ]; then
    unzip -qo "$ZIP_FILE" -d work/ncbi_dl/pkg
  fi
  REHYDRATE_WORKERS="${THREADS:-16}"
  if [ "$REHYDRATE_WORKERS" -gt 20 ]; then REHYDRATE_WORKERS=20; fi
  echo "[Step 2a] Rehydrating NCBI package with ${REHYDRATE_WORKERS} workers (NCBI max=30)..."
  datasets rehydrate --directory work/ncbi_dl/pkg --max-workers "$REHYDRATE_WORKERS"
fi

echo "[Step 2a] Standardizing filenames to data/genomes/<sampleAccession>.fna ..."
python3 - <<'PY'
import csv, glob, os, shutil

map_rows = list(csv.DictReader(open("cohort/ncbi_862_map.tsv", encoding="utf-8"), delimiter="\t"))
pkg_base = "work/ncbi_dl/pkg/ncbi_dataset/data"

status_rows = []
ok = 0
missing = 0
for r in map_rows:
    bs = r["sampleAccession"]
    acc = r["ncbi_assembly_accession"]
    dst = os.path.join("data", "genomes", f"{bs}.fna")
    if os.path.exists(dst) and os.path.getsize(dst) > 100000:
        ok += 1
        status_rows.append((bs, acc, "present", os.path.getsize(dst)))
        continue
    # Locate downloaded .fna inside accession folder (try both GCF and GCA fallback if needed)
    candidates = glob.glob(os.path.join(pkg_base, acc, "*_genomic.fna"))
    if not candidates and acc.startswith("GCF_"):
        gca = "GCA_" + acc[4:]
        candidates = glob.glob(os.path.join(pkg_base, gca, "*_genomic.fna"))
    if candidates:
        shutil.copyfile(candidates[0], dst)
        ok += 1
        status_rows.append((bs, acc, "copied", os.path.getsize(dst)))
    else:
        missing += 1
        status_rows.append((bs, acc, "missing", 0))

with open("results/summary/step2a_download_status.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["sampleAccession", "ncbi_assembly_accession", "status", "bytes"])
    w.writerows(status_rows)

print(f"[Step 2a] Standardized genomes: ok={ok}, missing={missing}")
PY

# Prepare clean primary chromosome reference from our ancestral ST15-KL24 complete genome (SAMN22024781 / GCF_020526025.1)
REF_SRC="data/genomes/SAMN22024781.fna"
REF_CHR="data/ref/ST15_ref_SAMN22024781_chr.fna"
if [ -f "$REF_SRC" ] && [ ! -f "$REF_CHR" ]; then
  echo "[Step 2a] Extracting primary chromosome (>4 Mb) as Snippy/MUMmer reference: $REF_CHR"
  seqkit seq -m 4000000 "$REF_SRC" > "$REF_CHR"
  seqkit stats "$REF_CHR" > results/summary/step2a_reference_stats.txt
fi

# Also extract closed ST15-KL19-OL2a.2 chromosome (SAMN16770105 / GCF_022870645.1) for K/O recombination comparison
KL19_SRC="data/genomes/SAMN16770105.fna"
KL19_CHR="data/ref/ST15_KL19_SAMN16770105_chr.fna"
if [ -f "$KL19_SRC" ] && [ ! -f "$KL19_CHR" ]; then
  seqkit seq -m 4000000 "$KL19_SRC" > "$KL19_CHR"
  seqkit stats "$KL19_CHR" >> results/summary/step2a_reference_stats.txt
fi

echo "[Step 2a] Done. Summary written to results/summary/step2a_download_status.tsv"
