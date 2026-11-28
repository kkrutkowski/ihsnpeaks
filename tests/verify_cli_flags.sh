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
"$BINARY" --help | grep -qF -- "--clamp" || { echo "FAIL: --clamp not documented in --help" >&2; exit 1; }
echo "PASS valid attached values (-n1 -m0 -d1 -gihs -t15.0 -b=c), separated flags (-s -p), and --clamp options"

echo "verify_cli_flags.sh: PASS"
