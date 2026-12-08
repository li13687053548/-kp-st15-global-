#!/usr/bin/env bash
set -euo pipefail

# Fast, zero-conflict setup for Step 4 (TreeTime + fineSTRUCTURE) via standalone micromamba
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

ENV_BASE="$HOME/.conda/envs"
MM="$HOME/.local/bin/micromamba"
[ -x "$MM" ] || MM="micromamba"

for pair in "kp_treetime:envs/env_treetime.yml" "kp_finestructure:envs/env_finestructure.yml"; do
  name="${pair%%:*}"
  yml="${pair##*:}"
  prefix="${ENV_BASE}/${name}"
  if [ -d "${prefix}/bin" ]; then
    echo "[setup_step4_envs] Already exists: ${prefix} (skipping)"
  else
    echo "[setup_step4_envs] Creating ${name} from ${yml}..."
    "$MM" create -y -p "$prefix" -f "$yml"
  fi
done
echo "[setup_step4_envs] Step 4 environments ready."
