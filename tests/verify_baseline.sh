#!/usr/bin/env bash
# Regression checks for weighted time-variance baseline (1 / (sqrt(3) * sigma_t)):
# unit tests (3 weighting conventions + asymptotic limit) and CLI no-truncation on bimodal data.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
BINARY="${1:-$PROJECT_DIR/ihsnpeaks}"
CC="${CC:-cc}"

if [[ ! -x "$BINARY" ]]; then
    echo "ERROR: binary not found at $BINARY (run 'make' first)" >&2
    exit 1
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/ihsnpeaks_baseline.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

# 1. Compile and run baseline unit tests
TEST_BIN="$WORK/baseline_test"
"$CC" -O2 -Wall -Wextra -std=gnu23 -D_GNU_SOURCE \
    -I"$PROJECT_DIR/src" \
    -I"$PROJECT_DIR/src/nufft" \
    -I"$PROJECT_DIR/build/native/system" \
    -I"$PROJECT_DIR/include" \
    "$SCRIPT_DIR/baseline_test.c" \
    -o "$TEST_BIN" -lm
"$TEST_BIN"

# 2. Generate bimodal light curve where effSpan = sqrt(3) * Delta_T > Delta_T.
#    Verify neither single-file nor batch mode clips nfreq below fmax = 10.
python3 - "$WORK" <<'PY'
import math, os, sys
work = sys.argv[1]
os.makedirs(os.path.join(work, "batch"), exist_ok=True)
rows = []
for i in range(60):
    t = 0.001 * i if i < 30 else 10.0 - 0.001 * (59 - i)
    y = math.sin(2.0 * math.pi * 2.5 * t)
    rows.append(f"{t:.6f} {y:.6f} 0.05\n")
for fname in [os.path.join(work, "bimodal.dat"), os.path.join(work, "batch", "bimodal.dat")]:
    with open(fname, "w") as f:
        f.writelines(rows)
# Second file in batch so batch runs directory summary path too
with open(os.path.join(work, "batch", "small.dat"), "w") as f:
    f.writelines(rows[:20])
PY

for method in ihs aov; do
    "$BINARY" "$WORK/bimodal.dat" 10 -g "$method" -s -j 1 -b 0 >/dev/null
    spec="$WORK/bimodal.spec.tsv"
    if [[ ! -f "$spec" ]]; then
        spec="$WORK/bimodal_${method}.tsv"
    fi
    # Find generated spectrum file
    spec_file="$(find "$WORK" -maxdepth 1 -name '*bimodal*.tsv' | head -n 1)"
    [[ -n "$spec_file" ]] || { echo "FAIL: missing spectrum output for $method" >&2; exit 1; }
    python3 - "$spec_file" "$method" <<'PY'
import sys
spec, method = sys.argv[1:3]
freqs = []
with open(spec) as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#") or line[0].isalpha():
            continue
        freqs.append(float(line.split()[0]))
assert len(freqs) > 10, f"{method}: too few spectrum points ({len(freqs)})"
# Expect effSpan ~ sqrt(3)*10 -> fstep ~ 1/(3*5*0.5*17.32) ~ 0.0077 -> max freq ~ 9.99+
assert freqs[-1] > 9.95, f"{method}: single-file spectrum truncated at {freqs[-1]} < 9.95"
print(f"PASS CLI single-file {method} bimodal spectrum: nfreq={len(freqs)} last_freq={freqs[-1]:.6f}")
PY
    rm -f "$spec_file"
done

# Batch directory run with -s -g ihs
"$BINARY" "$WORK/batch" 10 -g ihs -s -j 1 -b 0 >/dev/null
batch_spec="$(find "$WORK/batch" -maxdepth 1 -name '*.tsv' | grep -E 'bimodal' | head -n 1)"
[[ -n "$batch_spec" ]] || { echo "FAIL: missing batch spectrum output" >&2; exit 1; }
python3 - "$batch_spec" <<'PY'
import sys
freqs = []
with open(sys.argv[1]) as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#") or line[0].isalpha():
            continue
        freqs.append(float(line.split()[0]))
assert freqs[-1] > 9.95, f"batch spectrum truncated at {freqs[-1]} < 9.95"
print(f"PASS CLI batch bimodal spectrum: nfreq={len(freqs)} last_freq={freqs[-1]:.6f}")
PY

echo "verify_baseline.sh: PASS"
