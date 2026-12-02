#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
BIN="${BIN:-$PROJECT_DIR/ihsnpeaks}"
CC="${CC:-cc}"

TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/ihsnpeaks_safety.XXXXXX")"
trap 'rm -rf "$TMP_DIR"' EXIT

# 1. Build and run unit safety test (normal + ASan/UBSan)
"$CC" -std=gnu23 -O2 -Wall -Wextra -Wno-unused-function -D_GNU_SOURCE -DNUFFT1_SCALING_BOOTSTRAP \
    -isystem "$PROJECT_DIR/include" -I"$PROJECT_DIR/src" -I"$PROJECT_DIR/src/nufft" \
    "$SCRIPT_DIR/safety_test.c" "$PROJECT_DIR/src/nufft/nufft1.c" \
    -lm -lpthread -o "$TMP_DIR/safety_test"
"$TMP_DIR/safety_test"

"$CC" -std=gnu23 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
    -Wall -Wextra -Wno-unused-function -D_GNU_SOURCE -DNUFFT1_SCALING_BOOTSTRAP \
    -isystem "$PROJECT_DIR/include" -I"$PROJECT_DIR/src" -I"$PROJECT_DIR/src/nufft" \
    "$SCRIPT_DIR/safety_test.c" "$PROJECT_DIR/src/nufft/nufft1.c" \
    -lm -lpthread -o "$TMP_DIR/safety_test_asan"
"$TMP_DIR/safety_test_asan"

# 2. CLI version & argument validation checks
HELP_OUT="$("$BIN" -h)"
echo "$HELP_OUT" | grep -q "ihsnpeaks v1.2.0-preview" || {
    echo "FAIL: -h did not report v1.2.0-preview" >&2
    exit 1
}

for bad_args in \
    "tests/data/OGLE-BLAP-035.dat 0" \
    "tests/data/OGLE-BLAP-035.dat -5" \
    "tests/data/OGLE-BLAP-035.dat abc" \
    "tests/data/OGLE-BLAP-035.dat 5 -f 10" \
    "tests/data/OGLE-BLAP-035.dat 10 -t 1e39"
do
    if "$BIN" $bad_args -b 0 -j 1 >/dev/null 2>&1; then
        echo "FAIL: expected non-zero exit for: $bad_args" >&2
        exit 1
    fi
done

# -n 0 must succeed cleanly
"$BIN" "$PROJECT_DIR/tests/data/OGLE-BLAP-035.dat" 10 -n 0 -j 1 -b 0 >/dev/null

# 3. Parallel -s and -s -p spectrum integrity (IHS and AoV)
for method in ihs aov; do
    cp "$PROJECT_DIR/tests/data/OGLE-BLAP-035.dat" "$TMP_DIR/s1_${method}.dat"
    cp "$PROJECT_DIR/tests/data/OGLE-BLAP-035.dat" "$TMP_DIR/s4_${method}.dat"
    "$BIN" "$TMP_DIR/s1_${method}.dat" 10 -g "$method" -s -j 1 -b 0 >/dev/null
    "$BIN" "$TMP_DIR/s4_${method}.dat" 10 -g "$method" -s -j 4 -b 0 >/dev/null
    l1="$(wc -l < "$TMP_DIR/s1_${method}.tsv")"
    l4="$(wc -l < "$TMP_DIR/s4_${method}.tsv")"
    if [ "$l1" != "$l4" ]; then
        echo "FAIL: -s ($method) line count mismatch: -j 1 ($l1) vs -j 4 ($l4)" >&2
        exit 1
    fi

    cp "$PROJECT_DIR/tests/data/OGLE-BLAP-035.dat" "$TMP_DIR/sp1_${method}.dat"
    cp "$PROJECT_DIR/tests/data/OGLE-BLAP-035.dat" "$TMP_DIR/sp4_${method}.dat"
    "$BIN" "$TMP_DIR/sp1_${method}.dat" 10 -g "$method" -s -p -n 2 -j 1 -b 0 >/dev/null
    "$BIN" "$TMP_DIR/sp4_${method}.dat" 10 -g "$method" -s -p -n 2 -j 4 -b 0 >/dev/null
    lp1="$(wc -l < "$TMP_DIR/sp1_${method}.tsv")"
    lp4="$(wc -l < "$TMP_DIR/sp4_${method}.tsv")"
    if [ "$lp1" != "$lp4" ]; then
        echo "FAIL: -s -p ($method) line count mismatch: -j 1 ($lp1) vs -j 4 ($lp4)" >&2
        exit 1
    fi
    if grep -Eqi "nan|inf" "$TMP_DIR/sp4_${method}.tsv"; then
        echo "FAIL: -s -p ($method) -j 4 contains nan/inf" >&2
        exit 1
    fi
done

echo "verify_safety.sh: PASS"
