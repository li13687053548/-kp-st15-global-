#!/usr/bin/env bash
set -euo pipefail

# Step 5c (Part 1): Standalone Matched No---aln TreeTime Paired Sensitivity + Isolated Mugration
#
# Can be run independently of fineSTRUCTURE on HPC:
#   bash scripts/run_step5c_treetime.sh
#
# Outputs (isolated; never overwrites Step 4a/5b):
#   - results/summary/step5c_hpc_env_versions.txt
#   - results/summary/step5c_treetime_run_log.txt
#   - results/summary/step5c_treetime_paired_noaln.json
#   - results/summary/step5c_treetime_paired_noaln_clades.tsv
#   - results/summary/step5c_mugration_paired_noaln_region.tsv

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

ENV_BASE="$HOME/.conda/envs"
TT_BIN="${ENV_BASE}/kp_treetime/bin"
mkdir -p work/step5c results/summary

echo "=== [1/2] Exporting exact HPC software & database versions (M8) ==="
{
  echo "Exported UTC: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
  for env in kp_kleborate kp_abricate kp_snippy kp_gubbins kp_prokka kp_panaroo kp_treetime kp_finestructure; do
    if [ -d "${ENV_BASE}/${env}" ]; then
      echo "--- ENV: ${env} ---"
      "${ENV_BASE}/${env}/bin/python" --version 2>&1 || true
      ls -1 "${ENV_BASE}/${env}/conda-meta" 2>/dev/null | grep -iE "^(kleborate|kaptive|abricate|snippy|bwa|gubbins|iqtree|snp-dists|plink|mummer|prokka|panaroo|treetime|finestructure|chromopainter)-" | sort || true
    fi
  done
  if [ -x "${ENV_BASE}/kp_abricate/bin/abricate" ]; then
    echo "--- Abricate DB list ---"
    "${ENV_BASE}/kp_abricate/bin/abricate" --list 2>&1 || true
  fi
} > results/summary/step5c_hpc_env_versions.txt
echo "Saved results/summary/step5c_hpc_env_versions.txt"

echo "=== [2/2] Running matched no---aln paired TreeTime (n=859 vs n=857, L_poly=26,942) ==="
PY_BIN="${TT_BIN}/python"
if [ ! -x "$PY_BIN" ]; then
  PY_BIN="python3"
fi
export PATH="${TT_BIN}:${PATH}"
"$PY_BIN" scripts/step5c_paired_treetime_noaln.py 2>&1 | tee results/summary/step5c_treetime_run_log.txt

echo ""
echo "[DONE] Inspect results/summary/step5c_treetime_paired_noaln.json and step5c_treetime_paired_noaln_clades.tsv."
echo "Do NOT claim completion until CIs, global R^2, clock rate, and node consistency are verified."
