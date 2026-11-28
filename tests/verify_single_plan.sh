#!/usr/bin/env bash
# Regression tests for single shared avgLen-sized NuFFT plan initialization and execution.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
BINARY="${1:-$PROJECT_DIR/ihsnpeaks}"
SOURCE_DAT="$SCRIPT_DIR/data/OGLE-BLAP-035.dat"

if [[ ! -x "$BINARY" ]]; then
    echo "ERROR: binary not found or not executable: $BINARY (run 'make' first)" >&2
    exit 1
fi
if [[ ! -f "$SOURCE_DAT" ]]; then
    echo "ERROR: test photometry not found: $SOURCE_DAT" >&2
    exit 1
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/ihsnpeaks_single_plan.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

# 1. Single-file debug output sets avgLen == maxLen and reports NuFFT plan length
SINGLE_DBG="$("$BINARY" "$SOURCE_DAT" 50 -j 1 -b 0 --debug)"
SINGLE_MAX=$(printf '%s\n' "$SINGLE_DBG" | sed -n "s/^\tLargest file's length: \([0-9]*\)$/\1/p")
SINGLE_AVG=$(printf '%s\n' "$SINGLE_DBG" | sed -n "s/^\tAverage file's length: \([0-9]*\)$/\1/p")
SINGLE_PLAN=$(printf '%s\n' "$SINGLE_DBG" | sed -n "s/^\tNuFFT plan length: \([0-9]*\)$/\1/p")

if [[ -z "$SINGLE_MAX" || -z "$SINGLE_AVG" || -z "$SINGLE_PLAN" ]]; then
    echo "FAIL: missing debug plan metadata in single-file output" >&2
    exit 1
fi
if [[ "$SINGLE_MAX" != "$SINGLE_AVG" ]]; then
    echo "FAIL: single-file avgLen ($SINGLE_AVG) != maxLen ($SINGLE_MAX)" >&2
    exit 1
fi
echo "PASS: single-file debug reports avgLen == maxLen ($SINGLE_AVG), planLen=$SINGLE_PLAN"

# 2. Skewed batch: 1 long file + 40 short files -> avgLen << maxLen, smaller planLen,
#    yet the longest file still computes accurately using the shared plan.
mkdir -p "$WORK/skewed"
cp "$SOURCE_DAT" "$WORK/skewed/long.dat"
for i in $(seq -w 1 40); do
    head -n 40 "$SOURCE_DAT" > "$WORK/skewed/short_${i}.dat"
done

# Run standalone IHS and AoV on long.dat for reference peaks
"$BINARY" "$WORK/skewed/long.dat" 50 -g ihs -j 1 -b 0 > "$WORK/ref_ihs.txt"
"$BINARY" "$WORK/skewed/long.dat" 50 -g aov -j 1 -b 0 > "$WORK/ref_aov.txt"
REF_IHS_FREQ=$(awk '/^[[:space:]]+[0-9]/ {print $1; exit}' "$WORK/ref_ihs.txt")
REF_AOV_FREQ=$(awk '/^[[:space:]]+[0-9]/ {print $1; exit}' "$WORK/ref_aov.txt")

BATCH_DBG="$("$BINARY" "$WORK/skewed" 50 -g ihs -j 2 -b 0 --debug)"
BATCH_MAX=$(printf '%s\n' "$BATCH_DBG" | sed -n "s/^\tLargest file's length: \([0-9]*\)$/\1/p")
BATCH_AVG=$(printf '%s\n' "$BATCH_DBG" | sed -n "s/^\tAverage file's length: \([0-9]*\)$/\1/p")
BATCH_PLAN=$(printf '%s\n' "$BATCH_DBG" | sed -n "s/^\tNuFFT plan length: \([0-9]*\)$/\1/p")

if [[ -z "$BATCH_MAX" || -z "$BATCH_AVG" || -z "$BATCH_PLAN" ]]; then
    echo "FAIL: missing debug plan metadata in skewed batch output" >&2
    exit 1
fi
if [[ "$BATCH_AVG" -ge "$BATCH_MAX" ]]; then
    echo "FAIL: skewed batch avgLen ($BATCH_AVG) expected < maxLen ($BATCH_MAX)" >&2
    exit 1
fi
if [[ "$BATCH_PLAN" -gt "$SINGLE_PLAN" ]]; then
    echo "FAIL: skewed batch planLen ($BATCH_PLAN) unexpectedly > single-file planLen ($SINGLE_PLAN)" >&2
    exit 1
fi
echo "PASS: skewed batch avgLen=$BATCH_AVG < maxLen=$BATCH_MAX, single shared planLen=$BATCH_PLAN (single-file was $SINGLE_PLAN)"

# Check long.dat row in skewed.tsv matches reference top frequency (IHS)
BATCH_IHS_FREQ=$(awk -F'\t' '$1 ~ /long\.dat$/ {print $2}' "$WORK/skewed.tsv")
if [[ -z "$BATCH_IHS_FREQ" ]]; then
    echo "FAIL: long.dat missing from skewed.tsv" >&2
    exit 1
fi
python3 -c "
ref = float('$REF_IHS_FREQ')
got = float('$BATCH_IHS_FREQ')
assert abs(ref - got) < 1e-4, f'IHS top freq mismatch: got {got}, want {ref}'
"

# Also check AoV on the skewed batch via .tsv list input
ls "$WORK/skewed"/*.dat > "$WORK/skewed_list.tsv"
"$BINARY" "$WORK/skewed_list.tsv" 50 -g aov -j 2 -b 0 >/dev/null
BATCH_AOV_FREQ=$(awk -F'\t' '$1 ~ /long\.dat$/ {print $2}' "$WORK/skewed_list.out.tsv")
if [[ -z "$BATCH_AOV_FREQ" ]]; then
    echo "FAIL: long.dat missing from skewed_list.out.tsv" >&2
    exit 1
fi
python3 -c "
ref = float('$REF_AOV_FREQ')
got = float('$BATCH_AOV_FREQ')
assert abs(ref - got) < 1e-4, f'AoV top freq mismatch: got {got}, want {ref}'
"
echo "PASS: skewed batch (IHS dir + AoV list) matches standalone top peak frequencies"
