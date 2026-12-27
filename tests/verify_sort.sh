#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
CC="${CC:-cc}"
OUT_DIR="${TMPDIR:-/tmp}/ihsnpeaks_sort_$$"
mkdir -p "$OUT_DIR"
trap 'rm -rf "$OUT_DIR"' EXIT

BIN="$OUT_DIR/sort_test"
"$CC" -std=gnu23 -Ofast -Wall -Wextra -Wno-unused-function -Wno-stringop-overflow -D_GNU_SOURCE \
    -march=native \
    -I"$PROJECT_DIR/include" -I"$PROJECT_DIR/src" -I"$PROJECT_DIR/src/nufft" \
    "$SCRIPT_DIR/sort_test.c" -lm -o "$BIN"

"$BIN"
echo "verify_sort.sh: PASS"
