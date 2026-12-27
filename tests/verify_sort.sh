#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
CC="${CC:-cc}"
OUT_DIR="${TMPDIR:-/tmp}/ihsnpeaks_sort_$$"
mkdir -p "$OUT_DIR"
trap 'rm -rf "$OUT_DIR"' EXIT

COMMON=(-std=gnu23 -Ofast -Wall -Wextra -Wno-unused-function -Wno-stringop-overflow -D_GNU_SOURCE
    -I"$PROJECT_DIR/include" -I"$PROJECT_DIR/src" -I"$PROJECT_DIR/src/nufft")

has_flag() {
    grep -qm1 -E "^flags[[:space:]]*:.*\b$1\b" /proc/cpuinfo 2>/dev/null
}

run_isa() {
    local name=$1
    local req_flag=$2
    shift 2
    local extra=("$@")
    local bin="$OUT_DIR/sort_test_${name}"

    if [[ -n "$req_flag" ]] && ! has_flag "$req_flag"; then
        echo "verify_sort: skipping $name (host CPU lacks $req_flag)"
        return 0
    fi

    if ! "$CC" "${COMMON[@]}" "${extra[@]}" "$SCRIPT_DIR/sort_test.c" -lm -o "$bin" 2>"$OUT_DIR/${name}.log"; then
        if [[ "$name" == "native" ]]; then
            echo "verify_sort: native build failed" >&2
            cat "$OUT_DIR/${name}.log" >&2
            exit 1
        fi
        echo "verify_sort: skipping $name (compiler does not support flags)"
        return 0
    fi

    echo "=== sort_test: $name ==="
    "$bin"
}

run_isa native "" -march=native
run_isa x86-64-v4 "avx512f" -march=x86-64-v4
run_isa x86-64-v3 "avx2" -march=x86-64-v3 -mno-avx512f
run_isa x86-64-v2+avx "avx" -march=x86-64-v2 -mavx -mxsave
run_isa x86-64-v2 "sse4_2" -march=x86-64-v2 -mno-avx -DVEC_BYTES=16
run_isa x86-64 "" -march=x86-64 -mno-sse4.2 -mno-avx -DVEC_BYTES=16

echo "verify_sort.sh: PASS"
