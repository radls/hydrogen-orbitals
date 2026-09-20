#!/usr/bin/env bash
# Hydrogen orbitals v0.2.0 — build the WASM module with emcc -O3.
set -euo pipefail

if ! command -v emcc >/dev/null 2>&1; then
  if [[ -f /home/box/.local/emsdk/emsdk_env.sh ]]; then
    echo "emcc not on PATH; sourcing /home/box/.local/emsdk/emsdk_env.sh" >&2
    # shellcheck disable=SC1091
    source /home/box/.local/emsdk/emsdk_env.sh
  else
    echo "emcc not found. Run: source /home/box/.local/emsdk/emsdk_env.sh" >&2
    exit 1
  fi
fi

exec make -C "$(dirname "$0")" wasm
