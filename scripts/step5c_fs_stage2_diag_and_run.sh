#!/usr/bin/env bash
set -euo pipefail

# Step 5c (Part 2): Standalone fineSTRUCTURE / chromocombine Stage-2 Diagnostic & Recovery
#
# Can be run independently of TreeTime on HPC:
#   THREADS=16 bash scripts/step5c_fs_stage2_diag_and_run.sh
#
# Why original Step 4c failed at chromocombine (diagnosed from step4c_finestructure_chunkcounts.tsv):
#   - Original run_finestructure_prep.py generated a single-chromosome linked recombfile at
#     1e-8 Morgans/bp across 5.35 Mb (total genetic length = 0.0535 Morgans, 2,215 SNPs).
#   - Under default fs linked-mode chunking (-s2chunksperregion 100), median total chunks per
#     recipient was only 1.114 (range 1.04-68.58), leaving insufficient variance regions to
#     estimate the empirical c-factor -> "#Cfactor 0" -> "ERROR: chromocombine failed".
#
# Guardrails:
#   - NEVER overwrites work/finestructure/ or results/summary/step4c_*.
#   - NEVER fabricates a manual Cfactor (-c) or treats exit-0 / raw concatenated files as success.
#   - Path A and Path B each trap their own exit codes without triggering outer set -e early exit,
#     so diagnostics and fallback verification ALWAYS run to completion.
#   - Explicitly verifies and reports: Stage-1 painting, Stage-2 chromocombine merge + numeric
#     Cfactor (>0), Stage-3 MCMC XML, and Stage-4 Tree XML.

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-8}"
ENV_BASE="$HOME/.conda/envs"
FS_BIN="${ENV_BASE}/kp_finestructure/bin"
export PATH="${FS_BIN}:${PATH}"

DIAG_DIR="work/step5c/fs_diagnostics"
UNLINK_DIR="work/step5c/fs_unlinked"
LINK_DIAG_DIR="work/step5c/fs_linked_k10"
OUT_LOG="results/summary/step5c_finestructure_diag_log.txt"
OUT_STATUS="results/summary/step5c_fs_verification_status.tsv"
mkdir -p "$DIAG_DIR" "$UNLINK_DIR" "$LINK_DIAG_DIR" results/summary

verify_fs_path() {
  local label="$1"
  local workdir="$2"
  local prefix="$3"
  local rc="$4"
  local out_prefix="$5"

  # Locate Stage-1, Stage-2 combined chunkcounts, Stage-3 MCMC XML, Stage-4 Tree XML
  local s1_cnt
  s1_cnt=$(find "$workdir" -path "*stage1*" -name "*.chunkcounts.out" -type f 2>/dev/null | wc -l | tr -d ' ')

  local cc_file=""
  cc_file=$(find "$workdir" -maxdepth 2 -name "${prefix}_linked.chunkcounts.out" -type f 2>/dev/null | head -n 1 || true)
  if [ -z "$cc_file" ]; then
    cc_file=$(find "$workdir" -maxdepth 2 -name "*.chunkcounts.out" ! -path "*stage1*" -type f 2>/dev/null | head -n 1 || true)
  fi

  local mcmc_xml=""
  mcmc_xml=$(find "$workdir" -maxdepth 3 -name "*mcmc*.xml" -type f 2>/dev/null | head -n 1 || true)

  local tree_xml=""
  tree_xml=$(find "$workdir" -maxdepth 3 -name "*tree*.xml" -type f 2>/dev/null | head -n 1 || true)

  # Inspect Stage-2 combined chunkcounts header & numeric Cfactor (> 0)
  local header_l1="MISSING"
  local cfactor_val="NA"
  local cfactor_valid="FALSE"
  local cc_rows=0
  local stage2_ok="FALSE"
  if [ -n "$cc_file" ] && [ -s "$cc_file" ]; then
    header_l1=$(head -n 1 "$cc_file" | tr '\t' ' ')
    cc_rows=$(wc -l < "$cc_file" | tr -d ' ')
    if echo "$header_l1" | grep -qE '^#Cfactor[[:space:]]+[0-9eE.+-]+'; then
      cfactor_val=$(echo "$header_l1" | awk '{print $2}')
      cfactor_valid=$(awk -v v="$cfactor_val" 'BEGIN{ if (v+0 > 0) print "TRUE"; else print "FALSE" }')
    elif [ "$label" = "PathA_unlinked" ]; then
      # In fs unlinked mode, verify whether #Cfactor is omitted (implicit c=1) or explicitly reported
      cfactor_val="IMPLICIT_OR_CHECK_HEADER"
    fi
    if [ "$cc_rows" -ge 200 ]; then
      if [ "$cfactor_valid" = "TRUE" ] || { [ "$label" = "PathA_unlinked" ] && ! echo "$header_l1" | grep -qE '^#Cfactor[[:space:]]+0([[:space:]]|$)'; }; then
        stage2_ok="TRUE"
      fi
    fi
    cp "$cc_file" "results/summary/${out_prefix}_chunkcounts.tsv"
  fi

  # Verify Stage-3 MCMC XML non-empty & structurally closed
  local mcmc_ok="FALSE"
  if [ -n "$mcmc_xml" ] && [ -s "$mcmc_xml" ]; then
    if grep -q "</outputFile>" "$mcmc_xml" 2>/dev/null; then
      mcmc_ok="TRUE"
    fi
  fi

  # Verify Stage-4 Tree XML non-empty & contains <Tree>
  local tree_ok="FALSE"
  if [ -n "$tree_xml" ] && [ -s "$tree_xml" ]; then
    if grep -q "<Tree>" "$tree_xml" 2>/dev/null; then
      tree_ok="TRUE"
      cp "$tree_xml" "results/summary/${out_prefix}_tree.xml"
    fi
  fi

  local overall="INCOMPLETE"
  if [ "$rc" -eq 0 ] && [ "$stage2_ok" = "TRUE" ] && [ "$mcmc_ok" = "TRUE" ] && [ "$tree_ok" = "TRUE" ]; then
    overall="PASS_ALL_STAGES"
  elif [ "$stage2_ok" = "TRUE" ]; then
    overall="STAGE2_OK_DOWNSTREAM_INCOMPLETE"
  else
    overall="STAGE2_FAILED_OR_CFACTOR_ZERO"
  fi

  echo "[${label} Verification]"
  echo "  fs_exit_code          : ${rc}"
  echo "  stage1_paint_files    : ${s1_cnt}"
  echo "  combined_chunkcounts  : ${cc_file:-MISSING} (lines=${cc_rows})"
  echo "  header_line_1         : ${header_l1}"
  echo "  cfactor_value         : ${cfactor_val} (strict_gt0=${cfactor_valid})"
  echo "  stage2_combine_ok     : ${stage2_ok}"
  echo "  stage3_mcmc_xml       : ${mcmc_xml:-MISSING} (valid=${mcmc_ok})"
  echo "  stage4_tree_xml       : ${tree_xml:-MISSING} (valid=${tree_ok})"
  echo "  OVERALL_STATUS        : ${overall}"

  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$label" "$rc" "$s1_cnt" "$cc_rows" "$cfactor_val" "$stage2_ok" "$mcmc_ok" "$tree_ok" "$overall" \
    >> "$OUT_STATUS"
}

printf "path\tfs_exit_code\tstage1_files\tchunkcount_lines\tcfactor\tstage2_ok\tstage3_mcmc_ok\tstage4_tree_ok\toverall_status\n" > "$OUT_STATUS"

{
  echo "=== Step 5c fineSTRUCTURE / chromocombine Diagnostic Started: $(date -u '+%Y-%m-%dT%H:%M:%SZ') | THREADS=${THREADS} ==="
  echo "[1] Software version & help check:"
  if ! command -v fs >/dev/null 2>&1; then
    echo "FATAL: fs not found in ${FS_BIN} or PATH"
    exit 1
  fi
  command -v fs
  fs -V 2>&1 || true
  fs -h 2>&1 | grep -iE "unlinked|recomb|ploidy|s2chunks|chromocombine|cfactor|s3iters|s4iters" | head -n 45 || true

  echo ""
  echo "[2] Inspecting prior Step 4c logs & command files (read-only):"
  if [ -d "work/finestructure" ]; then
    find work/finestructure -maxdepth 3 \( -name "*log*" -o -name "*.err" -o -name "*command*" \) 2>/dev/null | sort || true
    while IFS= read -r lf; do
      [ -n "$lf" ] || continue
      echo "--- $lf (tail 30) ---"
      tail -n 30 "$lf" || true
    done < <(find work/finestructure -maxdepth 3 \( -name "*s2*" -o -name "*combine*" -o -name "*.err" \) -type f 2>/dev/null | sort | head -n 10)
  else
    echo "work/finestructure/ not present on this machine."
  fi

  # Verify required existing inputs (read-only copy into isolated work/step5c/)
  for f in work/finestructure/st15.ids work/finestructure/st15.phase work/finestructure/st15.recombfile; do
    if [ ! -s "$f" ]; then
      echo "ERROR: Required Step 4c input missing or empty: $f"
      exit 1
    fi
  done

  echo ""
  echo "[2b] Input quick format summary (read-only):"
  echo "  st15.ids lines        : $(wc -l < work/finestructure/st15.ids | tr -d ' ')"
  echo "  st15.phase head(3)    : $(head -n 3 work/finestructure/st15.phase | tr '\n' ' | ')"
  echo "  st15.recombfile lines : $(wc -l < work/finestructure/st15.recombfile | tr -d ' ')"

  # ----------------------------------------------------------------------------
  # Path A: Official fs UNLINKED mode (-ploidy 1, omitting -recombfiles)
  #   In ChromoPainter/fineSTRUCTURE unlinked mode, each of the 2,215 SNPs is
  #   modeled as an independent site (c = 1 by model definition).
  #   Note: clonal linkage means unlinked c=1 can overstate MCMC posterior
  #   certainty; this caveat must be disclosed if reported.
  # ----------------------------------------------------------------------------
  echo ""
  echo "[3] Running Path A: Official fs UNLINKED mode (-ploidy 1, no -recombfiles)..."
  rm -rf "$UNLINK_DIR"/*
  cp work/finestructure/st15.ids work/finestructure/st15.phase "$UNLINK_DIR/"
  RC_PATH_A=0
  (
    cd "$UNLINK_DIR"
    fs st15_unlinked.cp \
      -n \
      -idfile st15.ids \
      -phasefiles st15.phase \
      -ploidy 1 \
      -numthreads "$THREADS" \
      -s3iters 50000 \
      -s4iters 25000 \
      -go
  ) || RC_PATH_A=$?
  echo "[Path A] fs returned exit code: ${RC_PATH_A}"
  verify_fs_path "PathA_unlinked" "$UNLINK_DIR" "st15_unlinked" "$RC_PATH_A" "step5c_fs_unlinked"

  # ----------------------------------------------------------------------------
  # Path B: Diagnostic check of LINKED haploid mode with finer region chunking
  #   (-s2chunksperregion 10) WITHOUT fabricating Cfactor. Records honestly
  #   whether empirical c > 0 can be estimated on this 0.0535-Morgan bacterial map.
  # ----------------------------------------------------------------------------
  echo ""
  echo "[4] Running Path B: Diagnostic LINKED haploid mode (-ploidy 1, -s2chunksperregion 10, no manual Cfactor)..."
  rm -rf "$LINK_DIAG_DIR"/*
  cp work/finestructure/st15.ids work/finestructure/st15.phase work/finestructure/st15.recombfile "$LINK_DIAG_DIR/"
  RC_PATH_B=0
  (
    cd "$LINK_DIAG_DIR"
    fs st15_linked_k10.cp \
      -n \
      -idfile st15.ids \
      -phasefiles st15.phase \
      -recombfiles st15.recombfile \
      -ploidy 1 \
      -s2chunksperregion 10 \
      -numthreads "$THREADS" \
      -s3iters 50000 \
      -s4iters 25000 \
      -go
  ) || RC_PATH_B=$?
  echo "[Path B] fs returned exit code: ${RC_PATH_B}"
  verify_fs_path "PathB_linked_k10" "$LINK_DIAG_DIR" "st15_linked_k10" "$RC_PATH_B" "step5c_fs_linked_k10"

  echo ""
  echo "[5] Summary table written to ${OUT_STATUS}:"
  cat "$OUT_STATUS"
  echo "=== Step 5c fineSTRUCTURE Diagnostic Finished: $(date -u '+%Y-%m-%dT%H:%M:%SZ') ==="
} 2>&1 | tee "$OUT_LOG"
