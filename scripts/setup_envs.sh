#!/usr/bin/env bash
set -euo pipefail

# Fast, zero-conflict setup: creates 4 small isolated conda envs under $HOME/.conda/envs/
# Usage: bash scripts/setup_envs.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

ENV_BASE="$HOME/.conda/envs"
mkdir -p "$ENV_BASE"

# Use mamba if available, else conda (with libmamba solver if supported)
SOLVER_ARGS=()
if command -v mamba >/dev/null 2>&1; then
  CREATOR="mamba"
else
  CREATOR="conda"
  if conda info 2>/dev/null | grep -qi "libmamba"; then
    SOLVER_ARGS=(--solver=libmamba)
  fi
fi

create_if_missing() {
  local name="$1"
  local yml="$2"
  local prefix="${ENV_BASE}/${name}"
  if [ -d "${prefix}/bin" ]; then
    echo "[setup_envs] Already exists: ${prefix} (skipping)"
  else
    echo "[setup_envs] Creating ${name} from ${yml} using ${CREATOR}..."
    "$CREATOR" env create "${SOLVER_ARGS[@]}" -p "$prefix" -f "$yml"
  fi
}

create_if_missing "kp_kleborate" "envs/env_kleborate.yml"
create_if_missing "kp_abricate"  "envs/env_abricate.yml"
create_if_missing "kp_snippy"    "envs/env_snippy.yml"
create_if_missing "kp_gubbins"   "envs/env_gubbins.yml"

echo "[setup_envs] All 4 environments ready under ${ENV_BASE}:"
for n in kp_kleborate kp_abricate kp_snippy kp_gubbins; do
  echo "  - ${ENV_BASE}/${n}"
done
