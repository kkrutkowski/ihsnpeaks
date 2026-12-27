#!/usr/bin/env bash
# Regression checks for CLI flag validation: disallow single-hyphen flag clustering
# (e.g. -sp, -statistic=raw) and reject non-numeric / single-hyphen long-option typos.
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

WORK="$(mktemp -d "${TMPDIR:-/tmp}/ihsnpeaks_cli_flags.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/home"
export HOME="$WORK/home"
cp "$SOURCE_DAT" "$WORK/lc.dat"

expect_reject() {
    local label=$1
    local pattern=$2
    shift 2
    local err_file="$WORK/err.txt"
    if "$BINARY" "$WORK/lc.dat" 5 "$@" >"$WORK/out.txt" 2>"$err_file"; then
        echo "FAIL: $label unexpectedly succeeded" >&2
        exit 1
    fi
    if [[ -n "$pattern" ]] && ! grep -qF -- "$pattern" "$err_file"; then
        echo "FAIL: $label stderr did not mention '$pattern':" >&2
        cat "$err_file" >&2
        exit 1
    fi
    if [[ -f "$WORK/lc.tsv" ]]; then
        echo "FAIL: $label created spectrum file lc.tsv!" >&2
        exit 1
    fi
    echo "PASS rejected: $label"
}

# 1. Exact bug trigger + bundled boolean flags
expect_reject "-statistic=raw typo" "--statistic" -n1 -m0 -d1 -gihs -statistic=raw
expect_reject "-sp bundled flags" "without spaces" -sp
expect_reject "-ip bundled flags" "without spaces" -ip
expect_reject "-ph bundled flags" "without spaces" -ph
expect_reject "-help single-dash typo" "--help" -help
expect_reject "-spectrum single-dash typo" "--spectrum" -spectrum
expect_reject "-period single-dash typo" "--period" -period
expect_reject "-prefix single-dash typo" "--prefix" -prefix="$WORK"

# 2. Single-hyphen long-option typos starting with value-taking option letters
expect_reject "-debug single-dash typo" "--debug" -debug
expect_reject "-ddet=0 single-dash typo" "--ddet" -ddet=0
expect_reject "-fmin=1 single-dash typo" "--fmin" -fmin=1
expect_reject "-nufft=21 single-dash typo" "--nufft" -nufft=21
expect_reject "-threshold=5 single-dash typo" "--threshold" -threshold=5
expect_reject "-oversampling=5 single-dash typo" "--oversampling" -oversampling=5
expect_reject "-jobs=1 single-dash typo" "--jobs" -jobs=1
expect_reject "-clamp=2.5 single-dash typo" "--clamp" -clamp=2.5
expect_reject "--clamp garbage" "Invalid value" --clamp foo
expect_reject "-t garbage" "Invalid value" -t foo

# 3. Valid single-hyphen value forms and properly separated flags still succeed
"$BINARY" "$WORK/lc.dat" 5 -n1 -m0 -d1 -gihs --statistic=raw -j1 -b0 >"$WORK/ok1.txt"
[[ ! -f "$WORK/lc.tsv" ]] || { echo "FAIL: --statistic=raw wrote lc.tsv" >&2; exit 1; }
"$BINARY" "$WORK/lc.dat" 5 -t15.0 -o5 -f0 -j1 -b=c -s -p >"$WORK/ok2.txt"
[[ -f "$WORK/lc.tsv" ]] || { echo "FAIL: explicit -s -p did not write lc.tsv" >&2; exit 1; }
"$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 --clamp 2.5 --debug >"$WORK/ok3.txt"
grep -qF "Gaussian blur clamp: 2.5" "$WORK/ok3.txt" || { echo "FAIL: --clamp 2.5 missing in --debug" >&2; exit 1; }
"$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 --clamp=1.0 --debug >"$WORK/ok4.txt"
grep -qF "Gaussian blur clamp: 1" "$WORK/ok4.txt" || { echo "FAIL: --clamp=1.0 missing in --debug" >&2; exit 1; }
"$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 --clamp=0 --debug >"$WORK/ok5.txt"
grep -qF "Gaussian blur clamp: disabled" "$WORK/ok5.txt" || { echo "FAIL: --clamp=0 did not disable clamping" >&2; exit 1; }
"$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 --clamp=-1.5 --debug >"$WORK/ok6.txt"
grep -qF "Gaussian blur clamp: disabled" "$WORK/ok6.txt" || { echo "FAIL: --clamp=-1.5 did not disable clamping" >&2; exit 1; }
"$BINARY" --help >"$WORK/help.txt"
grep -qF -- "--clamp" "$WORK/help.txt" || { echo "FAIL: --clamp not documented in --help" >&2; exit 1; }
grep -qF -- "--sort" "$WORK/help.txt" || { echo "FAIL: --sort not documented in --help" >&2; exit 1; }
echo "PASS valid attached values (-n1 -m0 -d1 -gihs -t15.0 -b=c), separated flags (-s -p), and --clamp options"

# 4. --sort flag validation & rejection
rm -f "$WORK/lc.tsv"
expect_reject "-sort=8 single-dash typo" "--sort" -sort=8
expect_reject "--sort 5 invalid" "Invalid --sort" --sort 5
expect_reject "--sort 11 invalid" "Invalid --sort" --sort 11
expect_reject "--sort 32 invalid" "Invalid --sort" --sort 32
expect_reject "--sort 2048 invalid" "Invalid --sort" --sort 2048
expect_reject "--sort false invalid" "Invalid --sort" --sort false
expect_reject "--sort foo invalid" "Invalid --sort" --sort foo
expect_reject "-e bls[0.01,0.5,-1] negative count" "Invalid evaluation" -e 'bls[0.01,0.5,-1]'

for sm in auto 6 7 8 9 10 64 128 256 512 1024 16 65536 true exact strict rh rhsort; do
    "$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 --sort="$sm" --debug >"$WORK/sort_${sm}.txt"
    grep -qF "Phase sort:" "$WORK/sort_${sm}.txt" || { echo "FAIL: --sort=$sm missing Phase sort in --debug" >&2; exit 1; }
done
grep -qF "Phase sort: auto (csort-8" "$WORK/sort_auto.txt" || { echo "FAIL: --sort=auto for default gbls[0.125] did not resolve to csort-8" >&2; exit 1; }
grep -qF "Phase sort: rhsort-16" "$WORK/sort_true.txt" || { echo "FAIL: --sort=true did not resolve to rhsort-16" >&2; exit 1; }
echo "PASS all --sort valid/invalid values and auto-resolution"

# 5. Dense BLS bls[a,b,0] parsing, auto-sort, and cross-strategy invariance
"$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 -e 'bls[0.05,0.3,0]' --debug >"$WORK/bls_dense.txt"
grep -qF "(dense / all widths)" "$WORK/bls_dense.txt" || { echo "FAIL: dense BLS not reported in --debug" >&2; exit 1; }
grep -qF "Phase sort: auto (csort-9" "$WORK/bls_dense.txt" || { echo "FAIL: BLS 0.05 auto-sort expected csort-9" >&2; exit 1; }

"$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 -e 'bls[0.01,0.3,10]' --debug >"$WORK/bls_narrow.txt"
grep -qF "Phase sort: auto (rhsort-16" "$WORK/bls_narrow.txt" || { echo "FAIL: BLS 0.01 auto-sort expected rhsort-16" >&2; exit 1; }

for mode_args in "-e gbls -m5 -o2" "-e gbls --norm=l1 -m2" "-e gbaw -m5 -o2" "-e bls[0.05,0.3,8] -m2" "-e bls[0.05,0.3,0] -m2"; do
    ref_out="$WORK/strat_ref.txt"
    # shellcheck disable=SC2086
    IHSNPEAKS_CONV_STRAT=scalar IHSNPEAKS_BLS_MULTI=flat IHSNPEAKS_UNPACK_VAL=scalar IHSNPEAKS_UNPACK_IDX=scalar "$BINARY" "$WORK/lc.dat" 5 -n3 -j1 -b0 $mode_args >"$ref_out"
    for strat in prefix intrareg chunked; do
        cur_out="$WORK/strat_${strat}.txt"
        # shellcheck disable=SC2086
        IHSNPEAKS_CONV_STRAT="$strat" IHSNPEAKS_BLS_MULTI=tiled IHSNPEAKS_UNPACK_VAL=gather IHSNPEAKS_UNPACK_IDX=gather "$BINARY" "$WORK/lc.dat" 5 -n3 -j1 -b0 $mode_args >"$cur_out"
        if ! diff -u "$ref_out" "$cur_out"; then
            echo "FAIL: strategy mismatch ($strat vs scalar) for '$mode_args'" >&2
            exit 1
        fi
    done
done
echo "PASS dense BLS and cross-strategy end-to-end invariance (GBLS L2/L1, GBAW, BLS, dense BLS)"

# 6. --generate=fast persistence & backwards-compatible config loading
GEN_HOME="$WORK/gen_home"
mkdir -p "$GEN_HOME"
HOME="$GEN_HOME" IHSNPEAKS_VULKAN=0 "$BINARY" --generate=fast >"$WORK/gen_out.txt"
CONF="$GEN_HOME/.ihsnpeaks/cpu_scaling.conf"
[[ -f "$CONF" ]] || { echo "FAIL: --generate=fast did not create $CONF" >&2; exit 1; }
grep -q '^gb_strat=' "$CONF" || { echo "FAIL: gb_strat missing from $CONF" >&2; exit 1; }
grep -q '^bls_single_strat=' "$CONF" || { echo "FAIL: bls_single_strat missing from $CONF" >&2; exit 1; }
grep -q '^bls_multi_strat=' "$CONF" || { echo "FAIL: bls_multi_strat missing from $CONF" >&2; exit 1; }
grep -q '^unpack_val_strat=' "$CONF" || { echo "FAIL: unpack_val_strat missing from $CONF" >&2; exit 1; }
grep -q '^unpack_idx_strat=' "$CONF" || { echo "FAIL: unpack_idx_strat missing from $CONF" >&2; exit 1; }
HOME="$GEN_HOME" "$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 --debug >"$WORK/gen_reload.txt"
grep -qF "Convolution strategy:" "$WORK/gen_reload.txt" || { echo "FAIL: Convolution strategy missing in --debug after reload" >&2; exit 1; }

# Backwards compatibility with legacy cpu_scaling.conf lacking conv keys
LEGACY_HOME="$WORK/legacy_home"
mkdir -p "$LEGACY_HOME/.ihsnpeaks"
grep -v -E '^(gb_strat|bls_single_strat|bls_multi_strat|unpack_val_strat|unpack_idx_strat)=' "$CONF" >"$LEGACY_HOME/.ihsnpeaks/cpu_scaling.conf"
HOME="$LEGACY_HOME" "$BINARY" "$WORK/lc.dat" 5 -n1 -m2 -j1 -b0 --debug >"$WORK/legacy_reload.txt"
grep -qF "Convolution strategy:" "$WORK/legacy_reload.txt" || { echo "FAIL: legacy cpu_scaling.conf failed to load cleanly" >&2; exit 1; }
echo "PASS --generate=fast persistence and legacy config backwards compatibility"

echo "verify_cli_flags.sh: PASS"
