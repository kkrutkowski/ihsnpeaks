#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

BIN="${BIN:-./ihsnpeaks}"
T1_DATA="test_data/OGLE-LMC-ECL-04969.dat"
T2_DATA="test_data/OGLE-BLAP-035.dat"
T2_BIG="test_data/OGLE-BLG-RRLYR-12672.dat"
TESS_FITS="tmp/qfits_test/tess2018292075959-s0004-0000000025155310-0124-s_lc.fits"

echo "=== verify_offload_eval.sh: GPU GB/BLS (m3-m6) accuracy, DF/FP64, Vk1.1 fallback & calibration ==="

HELP_OUT="$("$BIN" -h)"
if echo "$HELP_OUT" | grep -q "(none detected\|not compiled"; then
    echo "[SKIP] No Vulkan GPU available in this environment."
    exit 0
fi

TMP_DIR="$(mktemp -d /tmp/ihs_eval_verify_XXXXXX)"
trap 'rm -rf "$TMP_DIR" "${TMP_DIR}.tsv" "${TMP_DIR}_list.out.tsv"' EXIT

# Compare top peak (freq, NLL, stat) between CPU reference and GPU run
compare_top() {
    local label="$1"
    local f_tol="$2"
    local p_tol="$3"
    shift 3
    local cpu_out gpu_out
    cpu_out="$("$BIN" "$@" --offload=off 2>/dev/null)"
    gpu_out="$("$BIN" "$@" --offload=0 2>/dev/null)"
    python3 - "$label" "$f_tol" "$p_tol" "$cpu_out" "$gpu_out" <<'PY'
import re, sys
label, f_tol, p_tol, cpu_s, gpu_s = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5]
def parse_peaks(s):
    res = []
    for line in s.splitlines():
        m = re.match(r"^\s*([0-9]+\.[0-9]+)\s+([0-9]+\.[0-9]+)\s+([0-9]+\.[0-9]+)\s+([0-9]+\.[0-9]+)", line)
        if m:
            res.append(tuple(float(m.group(i)) for i in range(1, 5)))
    return res
cp = parse_peaks(cpu_s)
gp = parse_peaks(gpu_s)
assert len(cp) == len(gp), f"{label}: peak count mismatch cpu={len(cp)} gpu={len(gp)}"
if len(cp) == 0:
    print(f"[PASS] {label} (0 peaks on both)")
    sys.exit(0)
df = abs(cp[0][0] - gp[0][0])
dp = abs(cp[0][1] - gp[0][1])
rel_p = dp / max(1.0, abs(cp[0][1]))
assert df <= f_tol, f"{label}: freq mismatch cpu={cp[0]} gpu={gp[0]} df={df:.2e} > {f_tol}"
assert rel_p <= p_tol, f"{label}: NLL mismatch cpu={cp[0]} gpu={gp[0]} rel_dp={rel_p:.2e} > {p_tol}"
print(f"[PASS] {label}: f={gp[0][0]:.6f} (df={df:.1e}), NLL={gp[0][1]:.2f} (rel={rel_p:.1e})")
PY
}

# 1. Tier-1 smem (M=710) across m3-m6 and gbls/gbaw/bls/dense-bls (DF)
for mode in 3 4 5 6; do
    for meth in "gbls" "gbaw" "bls[0.01,0.15,24]" "bls[0.05,0.15,0]"; do
        IHSNPEAKS_VK_EVAL_PREC=df compare_top "T1(M=710) DF m${mode} ${meth}" 1e-4 5e-3 \
            "$T1_DATA" 0.5 "-m${mode}" "-e${meth}" -t 5 -n 5
    done
done

# 2. Tier-2 global (M=2240) across m3-m6 and gbls/gbaw/bls/dense-bls (DF)
for mode in 3 4 5 6; do
    for meth in "gbls" "gbaw" "bls[0.01,0.15,24]" "bls[0.05,0.15,0]"; do
        IHSNPEAKS_VK_EVAL_PREC=df compare_top "T2(M=2240) DF m${mode} ${meth}" 1e-4 5e-3 \
            "$T2_DATA" 0.5 "-m${mode}" "-e${meth}" -t 1 -n 5
    done
done

# 3. Native FP64 path (Tier-1 and Tier-2)
IHSNPEAKS_VK_EVAL_PREC=fp64 compare_top "T1(M=710) FP64 m5 bls" 1e-5 2e-3 "$T1_DATA" 0.5 -m5 "-ebls[0.01,0.15,24]" -t 5 -n 5
IHSNPEAKS_VK_EVAL_PREC=fp64 compare_top "T2(M=2240) FP64 m5 bls" 1e-5 2e-3 "$T2_DATA" 0.5 -m5 "-ebls[0.01,0.15,24]" -t 1 -n 5
IHSNPEAKS_VK_EVAL_PREC=fp64 compare_top "T2(M=2240) FP64 m6 gbls" 1e-5 2e-3 "$T2_DATA" 0.5 -m6 -egbls -t 1 -n 5

# 4. Vulkan 1.1 fallback verification (TLS_VK_FORCE_API_VERSION=1.1)
TLS_VK_FORCE_API_VERSION=1.1 IHSNPEAKS_VK_EVAL_PREC=df compare_top "Vk1.1 fallback T1 DF m5 bls" 1e-4 5e-3 "$T1_DATA" 0.5 -m5 "-ebls[0.01,0.15,24]" -t 5 -n 5
TLS_VK_FORCE_API_VERSION=1.1 IHSNPEAKS_VK_EVAL_PREC=df compare_top "Vk1.1 fallback T2 DF m5 bls" 1e-4 5e-3 "$T2_DATA" 0.5 -m5 "-ebls[0.01,0.15,24]" -t 1 -n 5
TLS_VK_FORCE_API_VERSION=1.1 IHSNPEAKS_VK_EVAL_PREC=df compare_top "Vk1.1 fallback T2 DF m5 gbls" 1e-4 5e-3 "$T2_DATA" 0.5 -m5 -egbls -t 1 -n 5
TLS_VK_FORCE_API_VERSION=1.1 IHSNPEAKS_VK_EVAL_PREC=fp64 compare_top "Vk1.1 fallback T2 FP64 m5 gbls" 1e-5 2e-3 "$T2_DATA" 0.5 -m5 -egbls -t 1 -n 5

# 5. Sort bit-width coverage (6, 8, 10, 16) on Tier-2
for sb in 6 8 10 16; do
    IHSNPEAKS_VK_EVAL_PREC=df compare_top "T2 sort=${sb} m5 bls" 1e-4 5e-3 "$T2_DATA" 0.2 -m5 "-ebls[0.01,0.15,12]" --sort "$sb" -t 1 -n 3
    IHSNPEAKS_VK_EVAL_PREC=df compare_top "T2 sort=${sb} m5 gbls" 1e-4 5e-3 "$T2_DATA" 0.5 -m5 -egbls --sort "$sb" -t 1 -n 3
done

# 6. Pointwise -s spectrum verification (CPU vs GPU FP64 & GPU DF on every grid bin!)
cp "$T1_DATA" "$TMP_DIR/spec_cpu.dat"
cp "$T1_DATA" "$TMP_DIR/spec_gpu_fp64.dat"
cp "$T1_DATA" "$TMP_DIR/spec_gpu_df.dat"
"$BIN" "$TMP_DIR/spec_cpu.dat" 0.5 -m5 "-ebls[0.01,0.15,24]" -s --offload=off >/dev/null 2>&1
IHSNPEAKS_VK_EVAL_PREC=fp64 "$BIN" "$TMP_DIR/spec_gpu_fp64.dat" 0.5 -m5 "-ebls[0.01,0.15,24]" -s --offload=0 >/dev/null 2>&1
IHSNPEAKS_VK_EVAL_PREC=df   "$BIN" "$TMP_DIR/spec_gpu_df.dat"   0.5 -m5 "-ebls[0.01,0.15,24]" -s --offload=0 >/dev/null 2>&1
python3 - "$TMP_DIR/spec_cpu.tsv" "$TMP_DIR/spec_gpu_fp64.tsv" "$TMP_DIR/spec_gpu_df.tsv" <<'PY'
import sys
def load(p):
    out = []
    with open(p) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2:
                try: out.append((float(parts[0]), float(parts[1])))
                except ValueError: pass
    return out
c, fp, df = load(sys.argv[1]), load(sys.argv[2]), load(sys.argv[3])
assert len(c) == len(fp) == len(df) and len(c) > 100
fp_max = max(abs(a[1] - b[1]) for a, b in zip(c, fp))
assert fp_max <= 0.02, f"BLS FP64 spectrum mismatch fp_max={fp_max:.3e}"
df_exact = sum(1 for a, b in zip(c, df) if abs(a[1] - b[1]) <= 0.02)
df_pct = 100.0 * df_exact / len(c)
assert df_pct >= 99.9, f"BLS DF spectrum match rate {df_pct:.3f}% < 99.9%"
print(f"[PASS] Pointwise -s BLS spectrum ({len(c)} bins): FP64 max_diff={fp_max:.3e}, DF exact={df_pct:.3f}%")
PY

cp "$T2_DATA" "$TMP_DIR/gb_cpu.dat"
cp "$T2_DATA" "$TMP_DIR/gb_gpu_fp64.dat"
cp "$T2_DATA" "$TMP_DIR/gb_gpu_df.dat"
"$BIN" "$TMP_DIR/gb_cpu.dat" 1.0 -m5 -egbls -s --offload=off >/dev/null 2>&1
IHSNPEAKS_VK_EVAL_PREC=fp64 "$BIN" "$TMP_DIR/gb_gpu_fp64.dat" 1.0 -m5 -egbls -s --offload=0 >/dev/null 2>&1
IHSNPEAKS_VK_EVAL_PREC=df   "$BIN" "$TMP_DIR/gb_gpu_df.dat"   1.0 -m5 -egbls -s --offload=0 >/dev/null 2>&1
python3 - "$TMP_DIR/gb_cpu.tsv" "$TMP_DIR/gb_gpu_fp64.tsv" "$TMP_DIR/gb_gpu_df.tsv" <<'PY'
import sys
def load(p):
    out = []
    with open(p) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2:
                try: out.append((float(parts[0]), float(parts[1])))
                except ValueError: pass
    return out
c, fp, df = load(sys.argv[1]), load(sys.argv[2]), load(sys.argv[3])
assert len(c) == len(fp) == len(df) and len(c) > 100
fp_max = max(abs(a[1] - b[1]) for a, b in zip(c, fp))
assert fp_max <= 0.02, f"GBLS FP64 spectrum mismatch fp_max={fp_max:.3e}"
df_exact = sum(1 for a, b in zip(c, df) if abs(a[1] - b[1]) <= 0.02)
df_pct = 100.0 * df_exact / len(c)
assert df_pct >= 99.9, f"GBLS DF spectrum match rate {df_pct:.3f}% < 99.9%"
print(f"[PASS] Pointwise -s GBLS T2 spectrum ({len(c)} bins): FP64 max_diff={fp_max:.3e}, DF exact={df_pct:.3f}%")
PY

# 7. Prewhitening (-p) & --norm l1 fallback/hybrid
IHSNPEAKS_VK_EVAL_PREC=df compare_top "T1 m5 bls prewhiten (-p)" 1e-4 5e-3 "$T1_DATA" 0.5 -m5 "-ebls[0.01,0.15,24]" -p -n 3
IHSNPEAKS_VK_EVAL_PREC=df compare_top "T2 m3 gbls prewhiten (-p)" 1e-4 5e-3 "$T2_DATA" 50.0 -m3 -egbls -p -n 3
IHSNPEAKS_VK_EVAL_PREC=df compare_top "T2 m5 gbls --norm l1 (hybrid)" 1e-4 5e-3 "$T2_DATA" 1.0 -m5 -egbls --norm l1 -t 1 -n 3
L1_M4_DBG="$("$BIN" "$T2_DATA" 1.0 -m4 -egbls --norm l1 --offload=0 --debug 2>/dev/null)"
echo "$L1_M4_DBG" | grep -q "Active offload devices: none"
echo "[PASS] --norm l1 GBLS m4 cleanly falls back to CPU"

# 8. Real TESS FITS light curve (if present) & larger OGLE M=6600
if [ -f "$T2_BIG" ]; then
    IHSNPEAKS_VK_EVAL_PREC=df compare_top "T2(M=6600) DF m5 bls" 1e-4 5e-3 "$T2_BIG" 0.3 -m5 "-ebls[0.01,0.15,24]" -t 5 -n 5
fi
if [ -f "$TESS_FITS" ]; then
    IHSNPEAKS_VK_EVAL_PREC=df compare_top "TESS FITS DF m5 bls" 1e-4 5e-3 "$TESS_FITS" 2.0 -m5 "-ebls[0.01,0.15,24]" -t 5 -n 5
    IHSNPEAKS_VK_EVAL_PREC=df compare_top "TESS FITS DF m6 gbls" 1e-4 5e-3 "$TESS_FITS" 2.0 -m6 -egbls -t 5 -n 5
fi

# 9. Batch directory & .tsv list input with --offload=0
BATCH_DIR="$TMP_DIR/batch"
mkdir -p "$BATCH_DIR"
cp "$T1_DATA" "$BATCH_DIR/a.dat"
cp "$T2_DATA" "$BATCH_DIR/b.dat"
IHSNPEAKS_VK_EVAL_PREC=df "$BIN" "$BATCH_DIR" 0.3 -m5 "-ebls[0.01,0.15,12]" -n 3 --offload=0 >/dev/null 2>&1
test -s "${BATCH_DIR}.tsv"
echo "[PASS] Batch directory m5 BLS on GPU (${BATCH_DIR}.tsv generated)"

printf "%s\n%s\n" "$T1_DATA" "$T2_DATA" > "${TMP_DIR}_list.tsv"
IHSNPEAKS_VK_EVAL_PREC=df "$BIN" "${TMP_DIR}_list.tsv" 0.3 -m4 -egbls -n 3 --offload=0 >/dev/null 2>&1
test -s "${TMP_DIR}_list.out.tsv"
echo "[PASS] .tsv list m4 GBLS on GPU (${TMP_DIR}_list.out.tsv generated)"

# 10. --generate=fast calibration persistence & --offload=auto gating (isolated HOME)
FAKE_HOME="$TMP_DIR/home"
mkdir -p "$FAKE_HOME"
HOME="$FAKE_HOME" "$BIN" --generate=fast >/dev/null 2>&1
grep -q "cpu_bls_pts_per_s" "$FAKE_HOME/.ihsnpeaks/cpu_scaling.conf"
grep -q "cpu_gb_pts_per_s" "$FAKE_HOME/.ihsnpeaks/cpu_scaling.conf"
test -s "$FAKE_HOME/.ihsnpeaks/vulkan_spares.conf"
echo "[PASS] --generate=fast persisted CPU & GPU GB/BLS calibration profiles"

# Tiny grid stays on CPU under --offload=auto
TINY_DBG="$(HOME="$FAKE_HOME" "$BIN" "$T1_DATA" 0.1 -m5 -egbls --debug 2>/dev/null)"
echo "$TINY_DBG" | grep -q "Active offload devices: none"
echo "[PASS] --offload=auto keeps tiny m5 grid on CPU"

# Uncalibrated HOME conservatively stays on CPU under --offload=auto
EMPTY_HOME="$TMP_DIR/empty_home"
mkdir -p "$EMPTY_HOME"
UNCAL_DBG="$(HOME="$EMPTY_HOME" "$BIN" "$T2_DATA" 2.0 -m5 "-ebls[0.01,0.15,24]" --debug 2>/dev/null)"
echo "$UNCAL_DBG" | grep -q "Active offload devices: none"
echo "[PASS] --offload=auto stays on CPU when --generate has not been run"

echo "=== ALL GPU GB/BLS (m3-m6) OFFLOAD VERIFICATION TESTS PASSED ==="
