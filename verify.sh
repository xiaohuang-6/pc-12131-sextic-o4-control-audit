#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

TMP_BIN="$(mktemp "${TMPDIR:-/tmp}/pc12131_solve_fixed.XXXXXX")"
trap 'rm -f "$TMP_BIN"' EXIT

CXX="${CXX:-g++}"
"$CXX" -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror solve_fixed.cpp -o "$TMP_BIN"

PY_BIN="${PYTHON:-python3}"
if [ "${1:-}" = "--tamper" ]; then
    "$PY_BIN" -B verify.py --solver "$TMP_BIN" --tamper
else
    "$PY_BIN" -B verify.py --solver "$TMP_BIN"
fi
