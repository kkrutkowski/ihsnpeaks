#!/usr/bin/env bash
# Verification suite for per-thread scheduling, cache/offload role planning,
# and barrier-free dispatcher + process_target_offload parity.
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

BUILD_DIR="$PROJECT_DIR/build/native/system"
if [[ ! -f "$BUILD_DIR/nufft1.o" || ! -f "$BUILD_DIR/hwloc-install/lib/libhwloc.a" ]]; then
    echo "ERROR: native build artifacts missing in $BUILD_DIR (run 'make' first)" >&2
    exit 1
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/ihsnpeaks_threading.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

TEST_BIN="$WORK/threading_test"
"$CC" -O2 -march=native -Wall -Wextra -std=gnu23 -D_GNU_SOURCE -DHAS_MIMALLOC=0 \
    -I"$PROJECT_DIR/src" \
    -I"$PROJECT_DIR/src/nufft" \
    -I"$BUILD_DIR" \
    -I"$BUILD_DIR/hwloc-install/include" \
    -I"$PROJECT_DIR/include" \
    "$SCRIPT_DIR/threading_test.c" \
    "$BUILD_DIR/nufft1.o" \
    "$BUILD_DIR/hwloc-install/lib/libhwloc.a" \
    -lpthread -lm \
    -o "$TEST_BIN"

"$TEST_BIN" "$WORK" "$SOURCE_DAT"

# Verify --debug prints Worker scheduling line for both default (SCHED_BATCH nice 19) and -i (SCHED_IDLE)
OUT_DEFAULT="$("$BINARY" "$SOURCE_DAT" 10 -j 2 -b 0 --debug)"
echo "$OUT_DEFAULT" | grep -q "Worker scheduling: SCHED_BATCH (nice 19)" || {
    echo "FAIL: --debug missing 'Worker scheduling: SCHED_BATCH (nice 19)'" >&2
    exit 1
}
OUT_IDLE="$("$BINARY" "$SOURCE_DAT" 10 -j 2 -b 0 -i --debug)"
echo "$OUT_IDLE" | grep -q "Worker scheduling: SCHED_IDLE" || {
    echo "FAIL: --debug missing 'Worker scheduling: SCHED_IDLE'" >&2
    exit 1
}
echo "PASS: CLI --debug reports Worker scheduling for default and -i"

# Verify batch output parity across -b 0, -b c, -b s, and -i
mkdir -p "$WORK/batch"
for k in 1 2 3 4; do
    cp "$SOURCE_DAT" "$WORK/batch/c${k}.dat"
done
"$BINARY" "$WORK/batch" 10 -j 4 -b 0 >/dev/null
sort "$WORK/batch.tsv" > "$WORK/ref_b0.tsv"
for mode in c s; do
    "$BINARY" "$WORK/batch" 10 -j 4 -b "$mode" >/dev/null
    sort "$WORK/batch.tsv" > "$WORK/out_b${mode}.tsv"
    diff -u "$WORK/ref_b0.tsv" "$WORK/out_b${mode}.tsv"
done
"$BINARY" "$WORK/batch" 10 -j 4 -b 0 -i >/dev/null
sort "$WORK/batch.tsv" > "$WORK/out_idle.tsv"
diff -u "$WORK/ref_b0.tsv" "$WORK/out_idle.tsv"
echo "PASS: CLI batch output bit-identical across -b 0, -b c, -b s, and -i"
