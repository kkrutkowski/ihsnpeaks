#!/usr/bin/env bash
# Regression tests for two-column and three-column .dat file readout (unit + CLI).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
BINARY="${1:-$PROJECT_DIR/ihsnpeaks}"
SOURCE_DAT="$SCRIPT_DIR/data/OGLE-BLAP-035.dat"
CC="${CC:-cc}"

if [[ ! -x "$BINARY" ]]; then
    echo "ERROR: binary not found or not executable: $BINARY (run 'make' first)" >&2
    exit 1
fi
if [[ ! -f "$SOURCE_DAT" ]]; then
    echo "ERROR: test photometry not found: $SOURCE_DAT" >&2
    exit 1
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/ihsnpeaks_dat_readout.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

# 1. C unit tests for inspect_dat_file() + read_dat()
TEST_BIN="$WORK/dat_readout_test"
"$CC" -O2 -Wall -Wextra -std=gnu23 -D_GNU_SOURCE \
    -I"$PROJECT_DIR/src" \
    -I"$PROJECT_DIR/src/nufft" \
    -I"$PROJECT_DIR/build/native/system" \
    -I"$PROJECT_DIR/include" \
    "$SCRIPT_DIR/dat_readout_test.c" \
    -o "$TEST_BIN" -lm
"$TEST_BIN" "$WORK"

# 2. End-to-end CLI parity: 2-column .dat must match 3-column .dat with uniform dy=1.0
awk '{print $1, $2}' "$SOURCE_DAT" > "$WORK/two_col.dat"
awk '{print $1, $2, "1.0"}' "$SOURCE_DAT" > "$WORK/three_col_unit.dat"

# Also prepare a 2-column file without a trailing newline
python3 -c '
with open("'"$WORK/two_col.dat"'", "rb") as f:
    data = f.read().rstrip(b"\r\n")
with open("'"$WORK/two_col_no_nl.dat"'", "wb") as f:
    f.write(data)
'

for method in ihs aov; do
    "$BINARY" "$WORK/two_col.dat" 50 -g "$method" -j 1 -b 0 > "$WORK/out_2col_${method}.txt"
    "$BINARY" "$WORK/three_col_unit.dat" 50 -g "$method" -j 1 -b 0 > "$WORK/out_3col_${method}.txt"
    "$BINARY" "$WORK/two_col_no_nl.dat" 50 -g "$method" -j 1 -b 0 > "$WORK/out_2col_nonl_${method}.txt"

    awk '!/^File: /' "$WORK/out_2col_${method}.txt" > "$WORK/peaks_2col_${method}.txt"
    awk '!/^File: /' "$WORK/out_3col_${method}.txt" > "$WORK/peaks_3col_${method}.txt"
    awk '!/^File: /' "$WORK/out_2col_nonl_${method}.txt" > "$WORK/peaks_2col_nonl_${method}.txt"

    if [[ ! -s "$WORK/peaks_2col_${method}.txt" ]]; then
        echo "FAIL: no peaks reported for 2-column .dat ($method)" >&2
        exit 1
    fi
    diff -u "$WORK/peaks_3col_${method}.txt" "$WORK/peaks_2col_${method}.txt"
    diff -u "$WORK/peaks_3col_${method}.txt" "$WORK/peaks_2col_nonl_${method}.txt"
    echo "PASS: CLI $method 2-column matches 3-column dy=1.0 (with and without trailing newline)"
done

# 3. Directory batch + .tsv list input with 2-column .dat files
mkdir -p "$WORK/batch"
cp "$WORK/two_col.dat" "$WORK/batch/a.dat"
cp "$WORK/two_col_no_nl.dat" "$WORK/batch/b.dat"
"$BINARY" "$WORK/batch" 50 -j 1 -b 0 >/dev/null
if [[ ! -f "$WORK/batch.tsv" ]] || [[ $(wc -l < "$WORK/batch.tsv") -ne 3 ]]; then
    echo "FAIL: batch 2-column .dat output missing or wrong row count" >&2
    exit 1
fi
printf 'a.dat\nb.dat\n' > "$WORK/list.tsv"
"$BINARY" "$WORK/list.tsv" 50 --prefix "$WORK/batch" -j 1 -b 0 >/dev/null
if [[ ! -f "$WORK/list.out.tsv" ]] || [[ $(wc -l < "$WORK/list.out.tsv") -ne 3 ]]; then
    echo "FAIL: list 2-column .dat output missing or wrong row count" >&2
    exit 1
fi
echo "PASS: batch directory and .tsv list with 2-column .dat files"
