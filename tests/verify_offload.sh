#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

BIN="${BIN:-./ihsnpeaks}"
DATA="tests/data/OGLE-BLAP-035.dat"

echo "=== verify_offload.sh: Vulkan FP16+FP32 offload & GPU peak-scan verification ==="

# 1. -h / --help prints device list and exits 0
HELP_OUT="$("$BIN" -h)"
echo "$HELP_OUT" | grep -q "Available Vulkan offload targets"
echo "[PASS] -h lists Vulkan offload targets"

if echo "$HELP_OUT" | grep -q "(none detected\|not compiled"; then
    echo "[SKIP] No Vulkan GPU available in this environment; verifying graceful CPU fallback..."
    "$BIN" "$DATA" 100 -g aov -m 2 >/dev/null
    "$BIN" "$DATA" 100 -g aov -m 2 --offload=off >/dev/null
    echo "[PASS] Graceful CPU fallback works"
    exit 0
fi

# Helper: extract top peak frequency from single-file stdout
top_freq() {
    awk '/^[[:space:]]+[0-9]+\.[0-9]+/ { print $1; exit }'
}

check_close() {
    local label="$1" got="$2" ref="$3" tol="$4"
    python3 -c "
g, r, t = float('$got'), float('$ref'), float('$tol')
assert abs(g - r) <= t, f'$label: got={g} ref={r} diff={abs(g-r)} > tol={t}'
print(f'[PASS] { \"$label\" }: {g:.6f} vs ref {r:.6f} (diff={abs(g-r):.2e})')
"
}

REF_AOV_M2="$("$BIN" "$DATA" 100 -g aov --statistic=raw -m 2 --offload=off | top_freq)"
REF_IHS_M2="$("$BIN" "$DATA" 100 -g ihs --statistic=raw -m 2 --offload=off | top_freq)"
REF_BAYES="$("$BIN" "$DATA" 100 -g aov --statistic=bayes -m 0 --offload=off | top_freq)"
REF_CORR="$("$BIN" "$DATA" 100 -g ihs --statistic=corrected -m 0 --offload=off | top_freq)"

# 2. GPU FP32 & FP16 AoV raw (GPU peak-scan active)
GPU_AOV_F32="$("$BIN" "$DATA" 100 -g aov --statistic=raw -m 2 --offload=0 | top_freq)"
check_close "GPU FP32 AoV raw (m2, peakscan)" "$GPU_AOV_F32" "$REF_AOV_M2" 1e-4

if echo "$HELP_OUT" | grep -q "\[0\].*FP16:yes"; then
    GPU_AOV_F16="$("$BIN" "$DATA" 100 -g aov --statistic=raw -m 2 --offload=0 --fp16 | top_freq)"
    check_close "GPU FP16 AoV raw (m2, peakscan)" "$GPU_AOV_F16" "$REF_AOV_M2" 1e-3
fi

# 3. GPU FP32 IHS raw & corrected (GPU peak-scan active)
GPU_IHS_F32="$("$BIN" "$DATA" 100 -g ihs --statistic=raw -m 2 --offload=0 | top_freq)"
check_close "GPU FP32 IHS raw (m2, peakscan)" "$GPU_IHS_F32" "$REF_IHS_M2" 1e-4

GPU_CORR="$("$BIN" "$DATA" 100 -g ihs --statistic=corrected -m 0 --offload=0 | top_freq)"
check_close "GPU FP32 IHS corrected (m0, peakscan)" "$GPU_CORR" "$REF_CORR" 1e-4

# 4. GPU FP32 AoV bayes (m0, peakscan + R2 column)
GPU_BAYES_OUT="$("$BIN" "$DATA" 100 -g aov --statistic=bayes -m 0 --offload=0)"
GPU_BAYES="$(echo "$GPU_BAYES_OUT" | top_freq)"
check_close "GPU FP32 AoV bayes (m0, peakscan)" "$GPU_BAYES" "$REF_BAYES" 1e-4

# 5. DeviceRadixSort (>4096 candidate peaks via low threshold -t 0.1)
GPU_DEV_SORT="$("$BIN" "$DATA" 100 -g aov --statistic=raw -m 0 -t 0.1 --offload=0 | top_freq)"
check_close "GPU DeviceRadixSort (>4096 peaks)" "$GPU_DEV_SORT" "$REF_AOV_M2" 1e-3

# 6. Full-grid readback fallback when -s spectrum output is enabled
TMP_DIR="$(mktemp -d /tmp/ihs_offload_XXXXXX)"
trap 'rm -rf "$TMP_DIR" "${TMP_DIR}.tsv"' EXIT
cp "$DATA" "$TMP_DIR/lc.dat"
GPU_SPEC="$("$BIN" "$TMP_DIR/lc.dat" 100 -g aov --statistic=raw -m 0 -s --offload=0 | top_freq)"
check_close "GPU full-grid (-s spectrum)" "$GPU_SPEC" "$REF_AOV_M2" 1e-3
test -s "$TMP_DIR/lc.tsv"
echo "[PASS] -s spectrum file generated alongside GPU offload"

# 7. Prewhitening (-p) on GPU
GPU_PW="$("$BIN" "$DATA" 100 -g aov --statistic=raw -m 2 -p -n 3 --offload=0 | top_freq)"
check_close "GPU prewhiten (-p)" "$GPU_PW" "$REF_AOV_M2" 1e-4

# 8. Multi-device syntax (--offload=-1 and --offload=[0]) & batch mode
cp "$DATA" "$TMP_DIR/lc2.dat"
"$BIN" "$TMP_DIR" 20 -g aov --statistic=raw -m 2 "--offload=[0]" >/dev/null
test -s "${TMP_DIR}.tsv"
rm -f "${TMP_DIR}.tsv"
"$BIN" "$TMP_DIR" 20 -g aov --statistic=raw -m 2 --offload=-1 >/dev/null
test -s "${TMP_DIR}.tsv"
rm -f "${TMP_DIR}.tsv"
echo "[PASS] Batch mode with --offload=[0] and --offload=-1"

# 9. m3-m6 automatic CPU-only gate
M3_DBG="$("$BIN" "$DATA" 20 -g aov -m 3 --debug)"
echo "$M3_DBG" | grep -q "Active offload devices: none"
echo "[PASS] m3 automatically disables partial GPU offload"

echo "=== ALL VULKAN OFFLOAD TESTS PASSED ==="
