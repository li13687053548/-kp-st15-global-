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

# Prepare clean primary chromosome references (>4 Mb) using pure Python (no seqkit needed)
python3 - <<'PY'
import os

def extract_chr(src, dst, min_len=4000000):
    if not os.path.exists(src):
        return f"MISSING_SRC {src}"
    if os.path.exists(dst) and os.path.getsize(dst) > min_len:
        return f"EXISTS {dst} ({os.path.getsize(dst)} bytes)"
    hdr, seqs = None, []
    kept = []
    with open(src, encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if hdr is not None:
                    s = "".join(seqs)
                    if len(s) >= min_len:
                        kept.append((hdr, s))
                hdr = line.strip()
                seqs = []
            else:
                seqs.append(line.strip())
        if hdr is not None:
            s = "".join(seqs)
            if len(s) >= min_len:
                kept.append((hdr, s))
    if not kept:
        raise RuntimeError(f"No contig >= {min_len} bp found in {src}")
    with open(dst, "w", encoding="utf-8") as out:
        for h, s in kept:
            out.write(h + "\n")
            for i in range(0, len(s), 80):
                out.write(s[i:i+80] + "\n")
    return f"EXTRACTED {dst}: {len(kept)} chr, len={len(kept[0][1])} bp"

lines = [
    extract_chr("data/genomes/SAMN22024781.fna", "data/ref/ST15_ref_SAMN22024781_chr.fna"),
    extract_chr("data/genomes/SAMN16770105.fna", "data/ref/ST15_KL19_SAMN16770105_chr.fna"),
]
with open("results/summary/step2a_reference_stats.txt", "w", encoding="utf-8") as f:
    for l in lines:
        print("[Step 2a]", l)
        f.write(l + "\n")
PY

echo "[Step 2a] Done. Summary written to results/summary/step2a_download_status.tsv"
