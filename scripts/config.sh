#!/usr/bin/env bash
# Shared settings. Edit CORES to match `nproc` on your PC.
export REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export WORK="${WORK:-$HOME/work}"   # big files stay inside WSL, never committed
export CORES="${CORES:-4}"
export SEED="${SEED:-469}"
mkdir -p "$WORK"
