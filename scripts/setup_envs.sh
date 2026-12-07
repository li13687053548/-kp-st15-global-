#!/usr/bin/env bash
set -euo pipefail

# Ultra-fast, zero-conflict setup: auto-installs standalone micromamba (C++ solver, 50x faster than classic conda)
# and creates 4 small isolated envs under $HOME/.conda/envs/
# Usage: bash scripts/setup_envs.sh

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

ENV_BASE="$HOME/.conda/envs"
LOCAL_BIN="$HOME/.local/bin"
mkdir -p "$ENV_BASE" "$LOCAL_BIN"

# Prefer micromamba -> mamba -> auto-install static micromamba binary into ~/.local/bin
if command -v micromamba >/dev/null 2>&1; then
  SOLVER="micromamba"
elif [ -x "${LOCAL_BIN}/micromamba" ]; then
  SOLVER="${LOCAL_BIN}/micromamba"
elif command -v mamba >/dev/null 2>&1; then
  SOLVER="mamba"
else
  echo "[setup_envs] Downloading standalone micromamba (fast C++ solver, ~10 MB)..."
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj -C "$LOCAL_BIN" --strip-components=1 bin/micromamba
  chmod +x "${LOCAL_BIN}/micromamba"
  SOLVER="${LOCAL_BIN}/micromamba"
fi

echo "[setup_envs] Using solver: ${SOLVER}"

create_if_missing() {
  local name="$1"
  local yml="$2"
  local prefix="${ENV_BASE}/${name}"
  if [ -d "${prefix}/bin" ]; then
    echo "[setup_envs] Already exists: ${prefix} (skipping)"
  else
    echo "[setup_envs] Creating ${name} from ${yml}..."
    "$SOLVER" create -y -p "$prefix" -f "$yml"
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
