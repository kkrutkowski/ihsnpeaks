#!/usr/bin/env bash
# CLI-level regression checks for N_eff-based auto method/statistic selection,
# mixed-batch AoV allocation, IHS corrected mode, validation errors, and determinism.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
BINARY="${1:-$PROJECT_DIR/ihsnpeaks}"
DATA="${2:-$PROJECT_DIR/tests/data/OGLE-BLAP-035.dat}"

if [[ ! -x "$BINARY" ]]; then
    echo "ERROR: binary not found at $BINARY (run 'make' first)" >&2
    exit 1
fi
if [[ ! -f "$DATA" ]]; then
    echo "ERROR: data file not found at $DATA" >&2
    exit 1
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
cp "$DATA" "$TMP/lc.dat"

fail() {
    echo "FAIL: $*" >&2
    exit 1
}

check_default() {
    local file=$1 d=$2 method=$3 stat=$4 label=$5
    local out
    out="$("$BINARY" "$file" 50 -d "$d" --debug 2>&1)"
    grep -q "Periodogram method: $method" <<<"$out" || fail "$label (d=$d): method != $method"
    grep -q "Statistic: $stat" <<<"$out" || fail "$label (d=$d): statistic != $stat"
    echo "PASS $label (d=$d) -> $method/$stat"
}

# OGLE-BLAP-035.dat (2240 points): N_eff ~ 2000
check_default "$TMP/lc.dat" 1 ihs raw "OGLE-BLAP-035"
check_default "$TMP/lc.dat" 4 ihs raw "OGLE-BLAP-035"
check_default "$TMP/lc.dat" 5 ihs raw "OGLE-BLAP-035"
check_default "$TMP/lc.dat" 7 aov raw "OGLE-BLAP-035"
check_default "$TMP/lc.dat" 8 aov raw "OGLE-BLAP-035"
check_default "$TMP/lc.dat" 12 aov raw "OGLE-BLAP-035"
check_default "$TMP/lc.dat" 13 aov bayes "OGLE-BLAP-035"

# Short light curves at d=3 (d^4 = 81):
# 40 points -> N_eff ~ 38 <= 81 and 10*N_eff ~ 380 >= 81 -> aov/raw
# 8 points  -> N_eff ~ 6  <= 81 and 10*N_eff ~ 60  <  81 -> aov/bayes
head -n 40 "$TMP/lc.dat" > "$TMP/short_raw.dat"
head -n 8 "$TMP/lc.dat" > "$TMP/short_bayes.dat"
check_default "$TMP/short_raw.dat" 3 aov raw "40-pt short"
check_default "$TMP/short_bayes.dat" 3 aov bayes "8-pt very short"

# Explicit overrides and statistic-implied method resolution
out="$("$BINARY" "$TMP/lc.dat" 50 -g ihs -d 9 --debug 2>&1)"
grep -q "Periodogram method: ihs" <<<"$out" || fail "explicit ihs d=9 method"
grep -q "Statistic: raw" <<<"$out" || fail "explicit ihs d=9 statistic"

out="$("$BINARY" "$TMP/lc.dat" 50 -g aov -d 7 --debug 2>&1)"
grep -q "Periodogram method: aov" <<<"$out" || fail "explicit aov d=7 method"
grep -q "Statistic: raw" <<<"$out" || fail "explicit aov d=7 statistic"

out="$("$BINARY" "$TMP/lc.dat" 50 -g aov -d 13 --debug 2>&1)"
grep -q "Periodogram method: aov" <<<"$out" || fail "explicit aov d=13 method"
grep -q "Statistic: bayes" <<<"$out" || fail "explicit aov d=13 statistic"

out="$("$BINARY" "$TMP/lc.dat" 50 --statistic bayes -d 3 --debug 2>&1)"
grep -q "Periodogram method: aov" <<<"$out" || fail "--statistic bayes without -g should select aov"
grep -q "Statistic: bayes" <<<"$out" || fail "--statistic bayes without -g statistic"

out="$("$BINARY" "$TMP/lc.dat" 50 --statistic corrected -d 8 --debug 2>&1)"
grep -q "Periodogram method: ihs" <<<"$out" || fail "--statistic corrected without -g should select ihs"
grep -q "Statistic: corrected" <<<"$out" || fail "--statistic corrected without -g statistic"
echo "PASS explicit -g / --statistic resolution"

# Mixed batch with shortest <= d^4 -> AoV enabled; short runs AoV, long runs IHS
mkdir -p "$TMP/mixed_aov"
cp "$TMP/short_raw.dat" "$TMP/mixed_aov/short.dat"
cp "$TMP/lc.dat" "$TMP/mixed_aov/long.dat"

dbg_aov="$("$BINARY" "$TMP/mixed_aov" 50 -d 3 -t 1.0 -j 2 -b 0 --debug 2>&1)"
grep -q "Periodogram method: auto (AoV enabled)" <<<"$dbg_aov" || fail "mixed_aov should enable AoV"

"$BINARY" "$TMP/short_raw.dat" 50 -d 3 -t 1.0 -g aov --statistic raw -j 1 -b 0 > "$TMP/ref_short_aov.txt"
"$BINARY" "$TMP/lc.dat" 50 -d 3 -t 1.0 -g ihs --statistic raw -j 1 -b 0 > "$TMP/ref_long_ihs.txt"
ref_short_freq=$(awk '/^[[:space:]]+[0-9]/ {print $1; exit}' "$TMP/ref_short_aov.txt")
ref_long_freq=$(awk '/^[[:space:]]+[0-9]/ {print $1; exit}' "$TMP/ref_long_ihs.txt")
got_short_freq=$(awk -F'\t' '$1 ~ /short\.dat$/ {gsub(/^\[|,.*$/, "", $5); print $5}' "$TMP/mixed_aov.tsv")
got_long_freq=$(awk -F'\t' '$1 ~ /long\.dat$/ {print $2}' "$TMP/mixed_aov.tsv")

python3 - "$ref_short_freq" "$got_short_freq" "$ref_long_freq" "$got_long_freq" <<'PY'
import sys
rs, gs, rl, gl = map(float, sys.argv[1:5])
assert abs(rs - gs) < 1e-4, f"short AoV mismatch: {gs} vs {rs}"
assert abs(rl - gl) < 1e-4, f"long IHS mismatch: {gl} vs {rl}"
print("PASS mixed batch (AoV enabled): short uses AoV, long uses IHS")
PY

# Batch with shortest > d^4 -> IHS only, even if a larger file has skewed weights (N_eff <= d^4)
mkdir -p "$TMP/mixed_ihs"
head -n 150 "$TMP/lc.dat" | awk '{print $1, $2, "0.050"}' > "$TMP/mixed_ihs/short_uniform.dat"
head -n 250 "$TMP/lc.dat" | awk '{err = (NR <= 30 ? "0.020" : "1.000"); print $1, $2, err}' > "$TMP/mixed_ihs/longer_skewed.dat"

dbg_ihs="$("$BINARY" "$TMP/mixed_ihs" 50 -d 3 -t 1.0 -j 2 -b 0 --debug 2>&1)"
grep -q "Periodogram method: auto (IHS only)" <<<"$dbg_ihs" || fail "mixed_ihs should disable AoV"

"$BINARY" "$TMP/mixed_ihs/longer_skewed.dat" 50 -d 3 -t 1.0 -g ihs --statistic raw -j 1 -b 0 > "$TMP/ref_skewed_ihs.txt"
ref_skewed_freq=$(awk '/^[[:space:]]+[0-9]/ {print $1; exit}' "$TMP/ref_skewed_ihs.txt")
got_skewed_freq=$(awk -F'\t' '$1 ~ /longer_skewed\.dat$/ {print $2}' "$TMP/mixed_ihs.tsv")
python3 - "$ref_skewed_freq" "$got_skewed_freq" <<'PY'
import sys
r, g = map(float, sys.argv[1:3])
assert abs(r - g) < 1e-4, f"skewed IHS-only fallback mismatch: {g} vs {r}"
print("PASS mixed batch (IHS only): mid-batch low-N_eff target stays on IHS")
PY

expect_fail() {
    local label=$1
    shift
    if "$BINARY" "$TMP/lc.dat" 50 "$@" >/dev/null 2>&1; then
        fail "$label should have failed"
    fi
    echo "PASS rejected: $label"
}

expect_fail "corrected with AoV" -g aov -d 5 --statistic corrected
expect_fail "bayes with IHS" -g ihs -d 3 --statistic bayes
expect_fail "corrected with direct-eval mode" -g ihs -d 3 --statistic corrected -m 5

"$BINARY" "$TMP/lc.dat" 50 -g ihs -d 3 --statistic raw --ddet 0 --epsilon 0 -s -n 0 -j 1 >/dev/null 2>&1
mv "$TMP/lc.tsv" "$TMP/raw.tsv"
"$BINARY" "$TMP/lc.dat" 50 -g ihs -d 3 --statistic corrected --ddet 0 --epsilon 0 -s -n 0 -j 1 >/dev/null 2>&1
mv "$TMP/lc.tsv" "$TMP/corrected.tsv"

python3 - "$TMP/raw.tsv" "$TMP/corrected.tsv" <<'PY'
import sys
import math

raw = []
corr = []
for path, dest in ((sys.argv[1], raw), (sys.argv[2], corr)):
    with open(path, "r", encoding="utf-8") as src:
        for line in src:
            parts = line.split()
            if len(parts) < 2:
                continue
            value = float(parts[1])
            if not math.isfinite(value) or value < 0.0:
                raise SystemExit(f"non-finite/negative spectrum value in {path}: {value}")
            dest.append(value)

if len(raw) != len(corr) or not raw:
    raise SystemExit("raw/corrected spectrum length mismatch or empty output")

max_diff = max(abs(a - b) for a, b in zip(raw, corr))
if max_diff <= 1.0e-6:
    raise SystemExit("corrected spectrum is identical to raw")
print(f"PASS corrected spectrum differs from raw (max |diff| = {max_diff:.3g})")
PY

"$BINARY" "$TMP/lc.dat" 50 -g ihs -d 3 --statistic corrected -p -n 3 -j 1 >/dev/null 2>&1
echo "PASS corrected prewhiten run"

for j in 1 8; do
    "$BINARY" "$TMP/lc.dat" 50 -g ihs -d 3 --statistic corrected -n 10 -c 10 -j "$j" >"$TMP/run_a.txt" 2>&1
    "$BINARY" "$TMP/lc.dat" 50 -g ihs -d 3 --statistic corrected -n 10 -c 10 -j "$j" >"$TMP/run_b.txt" 2>&1
    cmp -s "$TMP/run_a.txt" "$TMP/run_b.txt" || fail "corrected output is not deterministic at -j $j"
done
echo "PASS corrected determinism at -j 1 and -j 8"

echo "verify_statistics.sh: PASS"
