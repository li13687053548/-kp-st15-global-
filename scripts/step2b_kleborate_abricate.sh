#!/usr/bin/env bash
set -euo pipefail

# Step 2b: Parallel chunked Kleborate v3 + Abricate (ResFinder, VFDB, PlasmidFinder; --minid 95 --mincov 95)
# Automatically uses isolated envs under $HOME/.conda/envs/ (kp_kleborate, kp_abricate)
# Usage: THREADS=32 bash scripts/step2b_kleborate_abricate.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-16}"
ENV_BASE="$HOME/.conda/envs"
KLEB_BIN="${ENV_BASE}/kp_kleborate/bin"
ABRI_BIN="${ENV_BASE}/kp_abricate/bin"
SNIPPY_BIN="${ENV_BASE}/kp_snippy/bin"

mkdir -p work/kleborate/chunks work/abricate results/summary

GENOME_LIST="work/genome_list.txt"
find data/genomes -maxdepth 1 -name "*.fna" | sort > "$GENOME_LIST"
N_GENOMES=$(wc -l < "$GENOME_LIST")
echo "[Step 2b] Running unified annotation on ${N_GENOMES} genomes with THREADS=${THREADS}"

# 1. Parallel chunked Kleborate (each job uses ~2 cores; check full row count >= N_GENOMES + 1)
KLEB_MERGED="work/kleborate/klebsiella_pneumo_complex_output.txt"
NEED_KLEB=1
if [ -f "$KLEB_MERGED" ]; then
  CUR_LINES=$(wc -l < "$KLEB_MERGED")
  if [ "$CUR_LINES" -ge $(( N_GENOMES + 1 )) ]; then
    echo "[Step 2b] Kleborate already complete (${CUR_LINES} lines), skipping."
    NEED_KLEB=0
  else
    echo "[Step 2b] Found partial Kleborate file (${CUR_LINES}/${N_GENOMES}+1 lines); running parallel chunked Kleborate..."
  fi
fi

if [ "$NEED_KLEB" -eq 1 ]; then
  KLEB_JOBS=$(( THREADS / 2 ))
  [ "$KLEB_JOBS" -lt 1 ] && KLEB_JOBS=1
  [ "$KLEB_JOBS" -gt 16 ] && KLEB_JOBS=16

  rm -rf work/kleborate/chunks/list_*
  split -l 30 -d -a 3 "$GENOME_LIST" work/kleborate/chunks/list_

  run_kleb_chunk() {
    local list_file="$1"
    local cid
    cid="$(basename "$list_file")"
    local outdir="work/kleborate/chunks/out_${cid}"
    local expected
    expected=$(( $(wc -l < "$list_file") + 1 ))
    local target="${outdir}/klebsiella_pneumo_complex_output.txt"
    if [ -f "$target" ] && [ "$(wc -l < "$target")" -ge "$expected" ]; then
      echo "  [Kleborate ${cid}] already complete, skipping"
      return 0
    fi
    rm -rf "$outdir"
    mkdir -p "$outdir"
    PATH="${KLEB_BIN}:${PATH}" kleborate -a $(cat "$list_file") -o "$outdir" -p kpsc --trim_headers >/dev/null
    echo "  [Kleborate ${cid}] done ($(wc -l < "$target") lines)"
  }
  export -f run_kleb_chunk
  export KLEB_BIN

  echo "[Step 2b] Launching parallel Kleborate (${KLEB_JOBS} concurrent chunks x 30 genomes)..."
  PATH="${SNIPPY_BIN}:${PATH}" parallel -j "$KLEB_JOBS" run_kleb_chunk {} ::: work/kleborate/chunks/list_*

  # Merge all chunk outputs cleanly (single header + all genome rows)
  python3 - <<'PY'
import glob, os

chunk_files = sorted(glob.glob("work/kleborate/chunks/out_list_*/klebsiella_pneumo_complex_output.txt"))
assert chunk_files, "No Kleborate chunk outputs found!"
header = None
rows = []
for cf in chunk_files:
    with open(cf, encoding="utf-8") as f:
        h = f.readline()
        if header is None:
            header = h
        for line in f:
            if line.strip():
                rows.append(line)

out_path = "work/kleborate/klebsiella_pneumo_complex_output.txt"
with open(out_path, "w", encoding="utf-8") as out:
    out.write(header)
    for r in rows:
        out.write(r)
print(f"[Step 2b] Merged Kleborate chunks: {len(chunk_files)} chunks -> {len(rows)} genomes in {out_path}")
PY
fi

# 2. Abricate (ResFinder, VFDB, PlasmidFinder; --minid 95 --mincov 95 as in Nat Commun 2026)
PATH="${ABRI_BIN}:${PATH}" abricate --setupdb >/dev/null 2>&1 || true

for DB in resfinder vfdb plasmidfinder; do
  RAW_OUT="work/abricate/${DB}_raw.tsv"
  SUM_OUT="results/summary/step2b_abricate_${DB}_summary.tsv"
  if [ ! -f "$SUM_OUT" ]; then
    echo "[Step 2b] Running Abricate db=${DB} (--minid 95 --mincov 95, threads=${THREADS})..."
    PATH="${ABRI_BIN}:${PATH}" abricate --db "$DB" --minid 95 --mincov 95 --threads "$THREADS" $(cat "$GENOME_LIST") > "$RAW_OUT"
    PATH="${ABRI_BIN}:${PATH}" abricate --summary "$RAW_OUT" > "$SUM_OUT"
  fi
done

# 3. Build compact summary JSON + merged genotype table for GitHub sync
python3 scripts/summarize_step2b.py
echo "[Step 2b] Done. Compact summaries written to results/summary/step2b_*"
