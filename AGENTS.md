# ihsnpeaks — Project Guide

## Project Overview

`ihsnpeaks` is a high-performance C command-line periodogram utility for astronomical light-curve analysis, licensed under GPLv3. It is designed as a drop-in replacement for legacy tools (FNPEAKS/MPEAKS, aovdist, FastChi2).

**Key capabilities:**
- IHS/Rayleigh-style multi-harmonic periodograms
- AoV(MH), AoVMH(W), FastChi² periodogram implementations
- Gaussian blur-based Supersmoother-like periodogram (gbls/gbaw)
- BLS (Box Least Squares) transit search
- Bayesian statistic (Relative Evidence Ratio) and Classical Raw NLL evaluation with Pochhammer rising factorial series expansions
- ANCOVA and F-test for inequality-of-variance reevaluation
- Batch processing of OGLE-format `.dat` photometric files
- MAST/TESS FITS light-curve input (PDCSAP_FLUX/SAP_FLUX/FLUX via qfits), mixed `.dat`+`.fits` batches
- `.tsv` photometry file lists (first column = path) with `--prefix` data-root relocation; lists always write `<list>.out.tsv`
- hwloc-based L3-cache-aware thread pools with per-PU CPU binding and first-touch NUMA placement
- Native multithreading (pthreads) with L3-aware per-pool chunked dispatch and work-stealing
- Built-in PSWF-based NuFFT backend (no FFTW3 dependency)
- Fused Radix-2 pair FFT with interleaved twiddles (one pass per two DIF stages)
- Cache-optimal COBRA/COBRAVO bit-reversal; COBRAVO uses AVX-512/AVX2 gather with a scalar fallback and is selected at build time by `scaling_gen`

**Architecture:**
- Single-file CLI binary: `src/main.c` is the entry point
- Core periodogram logic lives in `src/process.h` (inline header)
- NuFFT backend in `src/nufft/nufft1.c` and `nufft1.h`
- SIMD vectorization via GCC/Clang vector extensions (`src/utils/simd.h`)
- Uses klib (kvec, kthread, ketopt, kopen) for data structures and helpers
- Uses sds (Redis dynamic strings) for string handling
- Uses qfits (header-only) for FITS light-curve reading (`src/utils/readout.h` `read_fits()`)
- Uses hwloc (statically linked, built from source) for L3 topology discovery and CPU binding (`src/hwloc_topo.h`)
- L3-aware dispatcher (`src/pool.h`) creates one `kt_forpool` per L3 die, distributes files in chunks via a shared atomic counter
- Runtime dispatch: single binary selects the optimal CPU feature variant at startup
- Static musl builds for Linux; universal Mach-O binary for macOS

**Repository structure:**

```
.
├── src/
│   ├── main.c           — Entry point, CLI argument parsing, batch orchestration
│   ├── params.h         — Parameter struct, init, parsing, help text
│   ├── metadata.h       — File discovery, single shared NuFFT plan sizing from avgLen
│   ├── process.h        — Core periodogram evaluation pipeline (main logic)
│   ├── hwloc_topo.h     — hwloc topology probing, L3 domain enumeration, per-PU CPU binding, XML export to ~/.ihsnpeaks/hwloc_config
│   ├── pool.h           — L3-aware thread-pool dispatcher: per-pool buffer sets, chunked atomic file dispatch
│   ├── nufft/           — PSWF-based non-uniform FFT backend
│   │   ├── nufft1.c     — NuFFT implementation
│   │   ├── nufft1.h     — NuFFT public API
│   │   ├── scaling.c    — Build-time PSWF scaling, FFT alpha fit, and COBRA/COBRAVO calibration generator
│   │   └── scaling_generic.h — Fallback PSWF scaling coefficients
│   ├── utils/           — Shared utilities
│   │   ├── common.h     — Core types: buffer_t, parameters, peak_t, enums
│   │   ├── simd.h       — GCC vector extension SIMD wrappers (ln_ps, correctPower, rising factorials)
│   │   ├── aov.h        — AoV-based periodogram helpers
│   │   ├── convolution.h — Gaussian blur / BLS direct evaluation
│   │   ├── readout.h    — Buffer allocation, I/O (read_dat/read_fits), peak output formatting
│   │   ├── compat.h     — C11 aligned_alloc fallback for C99
│   │   ├── trig.h       — Trig utilities (sin2pif_tls, cos2pif_tls)
│   │   ├── spectrum.h   — Spectrum column capture
│   │   └── strings.h    — String formatting helpers
│   └── debug/           — Debugging helpers (not part of release)
│       ├── photview     — Python photometry viewer
│       └── spec_viewer.py — Python spectrum viewer
├── include/
│   ├── klib/            — External klib headers (kvec, kthread, ketopt, kopen)
│   ├── qfits/           — qfits library header (header-only, reads MAST FITS tables)
│   ├── fast_convert.h   — Fast float parsing
│   ├── fdist.h          — F-distribution CDF & Pochhammer series
│   ├── json.h           — sheredom JSON parser
│   └── sds.h            — Redis SDS dynamic strings
├── downstream/
│   └── lc-qt/           — Qt6 GUI light curve analysis application
├── dispatch/
│   ├── variants.py      — Runtime dispatch variant definitions
│   ├── build_release.py — x86-64 musl release builder (builds hwloc per target)
│   ├── build_release_arm64.py — ARM64 musl release builder (builds hwloc per target)
│   ├── build_release_macos.py — macOS universal binary builder (per-arch hwloc)
│   └── zig_musl_cc.sh   — Zig-based cross-compilation wrapper
├── Dockerfile.release   — Multi-stage Docker build for release artifacts
├── makefile             — Primary build system (GNU Make; fetches+builds hwloc from source)
└── README.md            — User-facing documentation
```

## Building

### Native (local machine)

```sh
make
# or equivalently:
make native
```

Uses `-march=native` and the host compiler (gcc, clang, or icx). Outputs the `ihsnpeaks` binary.

- Auto-detects C standard: prefers `-std=gnu23`, falls back to `gnu11`, then `gnu99`.
- Supports optional mimalloc allocator: `make MIMALLOC=1`.
- Runs `strip -s` on the final binary.

### Release with runtime dispatch (Docker)

```sh
make release-linux      # x86-64 + ARM64 Linux musl binaries
make release-full       # Linux + macOS universal binary
make release-x86        # x86-64 Linux only
make release-arm        # ARM64 Linux only
make release-macos      # macOS universal binary only
```

Linux artifacts use Docker (Alpine 3.23) with zig cross-compilation for musl static linking.
The macOS build uses `zig cc` + `llvm-lipo` to create a universal Mach-O binary.

**hwloc is built from source (v2.14.0) for each release target.** Each `dispatch/build_release*.py` downloads the hwloc tarball into the variant's build directory and compiles `libhwloc.a` with the target cross-compiler (zig musl for Linux, zig darwin for macOS per-arch slices). The native makefile follows the same pattern in `build/native/<allocator>/`.

### Other make targets

```sh
make install              # cp ihsnpeaks /usr/local/bin/ (requires root)
make clean                # rm -rf build/
make format               # clang-format all .c/.h files in src/ and include/
make check_compiler       # Print detected compiler, C standard, CPU features
make check-release        # Smoke-test dist/ release-full artifacts (qemu-aarch64, Darling)
```

## Running

```
ihsnpeaks <target> <fmax> [options]
```

- `target`: path to a `.dat` or `.fits` file, a directory of `.dat`/`.fits` files (mixed batches are supported), or a `.tsv` list whose first column is a photometry path (extra columns, blank lines, `#` comments and an `Input_file` header are ignored)
- `fmax`: upper frequency bound for the periodogram grid

**Common options:**

| Flag | Description |
|------|-------------|
| `-d N` | Number of harmonics/terms (default: 3) |
| `-m N` | Peak evaluation mode 0–6 (default: 2) |
| `-g METHOD` | Periodogram method: `auto` (`ihs` if $N_{\text{eff}} > d^4$, else `aov`; default), or explicit `ihs`/`aov`/`aovmh`/`chi`/`chi2` |
| `--statistic TYPE` | Statistic type: `bayes` (Relative Evidence Ratio), `raw` (Classical NLL), or `corrected` (IHS-only Wilkie correction; default: `raw` for IHS and AoV with $10 N_{\text{eff}} \ge d^4$, `bayes` for AoV with $10 N_{\text{eff}} < d^4$) |
| `-e METHOD` | Peak evaluation: `gbls[alpha]`, `gbaw[alpha]`, or `bls[a,b,count]` |
| `-t THRESHOLD` | Detection threshold in dB (default: 10.0) |
| `-n N` | Max number of peaks to report (default: 10) |
| `-s` | Save full spectrum to `.tsv` files |
| `-p` | Prewhiten (subtract detected signals before finding next peaks) |
| `-j N` | Limit worker threads (default: 0 = all available PUs) |
| `-b MODE` | Thread binding: `0`/`false`/`no`, `1`/`true`/`strict`/`s`, `2`/`auto` (default), `3`/`cache`/`c`; shortcuts `-b=s`/`-bs`, `-b=c`/`-bc`, `--bind=s`, `--bind=c` |
| `-o N` | Oversampling factor (default: 5.0) |
| `-f FMIN` | Lower frequency bound (default: 0.0) |
| `--prefix P` | Prefix for the photometry file/directory, or for every relative path in a `.tsv` list; never applied to the list itself (default: none) |
| `--period` | Output periods instead of frequencies |
| `--nufft MODE` | NuFFT backend: `43`/`pswf43` (default) or `21`/`pswf21` |
| `--generate` | Probe hardware topology via hwloc, save to `~/.ihsnpeaks/hwloc_config`, and exit |
| `--debug` | Print parsed parameters before computation |
| `-h` | Print help |

**Useful environment variables:**
- `IHSNPEAKS_DISPATCH=<variant>` — force a specific dispatch variant for testing
- `CC` — select a specific C compiler (default: `cc`)

## Development Conventions

- **Language:** GNU C (auto-detected: C23 > C11 > C99), `_GNU_SOURCE` always defined.
- **Style:** `clang-format` with `.clang-format` config at repo root and in subdirectories. Run `make format` before committing.
- **Headers as implementation units:** Core logic uses static inline functions in `.h` files (process.h, params.h, metadata.h) — no separate `.c` files for these modules. The NuFFT backend is the main exception (nufft1.c + nufft1.h).
- **No dynamic dispatch dispatcher source:** Runtime dispatch resolves via `IHSNPEAKS_DISPATCH` or is baked into release builds at link time.
- **Alignment:** All buffers use 64-byte aligned allocation (`aligned_alloc(64, ...)`). A C99 fallback keeps aligned allocations even on pre-C11 systems.
- **SIMD abstraction:** Vector code uses GCC/Clang vector extensions via `src/utils/simd.h` — auto-scales between SSE (128-bit), AVX (256-bit), and AVX-512 (512-bit) through `VEC_BYTES`.
- **Memory management:** Uses system allocator by default. Optionally links mimalloc (`MIMALLOC=1`). For simplicity within the hot path, the code allocates and reuses pre-sized buffers per thread rather than frequent malloc/free.
- **Batch mode:** When a directory is provided as target, the metadata pass discovers all matching `.dat`/`.fits` files, but **inspects only the largest `.dat`/`.fits` file** (one per format, by `stat` size) to size the NuFFT plan and, when `-g` is `auto`, **also probes the shortest file** (by `stat` size) to decide whether AoV buffers (`2*d` NuFFT factors and `aovScratch`) are allocated; if the shortest file clears $N_{\text{eff}} > d^4$, AoV buffers are omitted and all targets in the batch run IHS. A `.tsv` target is a photometry list with the same metadata rule; `metadata.h::process_target_list()` preserves the listed order, keeps the listed path verbatim as `target_t.label`, stores the `--prefix`-resolved path in `target_t.path`, and never rewrites the list. Relative entries resolve against the process working directory, not the list's directory.
- **Output naming:** file/directory targets keep the existing `<stem>.tsv` summary next to the literal argument as typed (a `--prefix` only redirects reading, never the output location). List targets always write `<list-stem>.out.tsv` next to the list, even for a single entry, so the input list is never overwritten. `-s` spectra are written beside the resolved photometry path.
- **Batch metadata scan performance (IMPORTANT):** The metadata pass must NOT loop over all files calling `inspect_dat_file()` or `inspect_fits_file()`. Doing so introduces severe startup latency on large directories (e.g., 10+ seconds on 15 000+ files where < 1 second is acceptable). The current implementation in `metadata.h::process_path()` tracks `largest_dat_path` / `largest_fits_path` during `readdir()` and opens at most two files after the loop. Any refactor must preserve this property.
- **Threading / hwloc:** At startup, `load_or_probe_topology()` probes the hardware via hwloc (or loads the cached topology from `~/.ihsnpeaks/hwloc_config`). One worker thread pool is created per active L3 domain; workers are pinned to specific PUs via `hwloc_set_cpubind(HWLOC_CPUBIND_THREAD)` before their per-thread `buffer_t` is allocated, so first-touch NUMA placement puts the per-thread buffers on the local node. The single shared NuFFT plan (`params->nufftPlan`, sized from `avgLen` with workspace capacity `maxLen`) and its twiddle buffers (`nufftTwiddleReal/Imag`) are allocated once before workers exist, so the OS kernel distributes them across NUMA nodes by default (acceptable for read-mostly data).
- **Twiddle ladder (IHS + AoV sweeps):** the per-block frequency advance is a two-level ladder in `src/utils/ladder.h`. Level 0 is mutable state: for each live harmonic q, the complex point twiddle `amp * exp(2*pi*i*x*q*(fmin + df*block_len*block))`, advanced by exactly one complex multiply per block against a pregenerated, read-only per-harmonic step. Level 1 is the exact-phase anchor: every `MAX_TWIDDLE_REUSE` blocks the state is regenerated from a double-precision phase, folded to its fractional part in a DVEC, packed two-DVECs-to-one-VEC and passed through `sin2pif_vec`/`cos2pif_vec` (`src/utils/trig.h`). There is no third level; drift is bounded by the reuse budget. Do not reintroduce float phase arithmetic for ladder steps — folding the phase in double first is the accuracy fix this design exists for. `MAX_TWIDDLE_REUSE` is a reuse budget (not a radix) and need not be a power of two; build systems pass it with `-DMAX_TWIDDLE_REUSE=N` (native 16, release + lc-qt 8).
- **Peak scan semantics (IMPORTANT, intentional):** the sweep interpolates on the *raw* grid and only *uses* the parabola for local maxima that clear the detection threshold; the Erlang correction (`correct_ihs_res`) is a reporting transform applied only to retained peaks and to spectrum rows (the detection threshold is pre-inverted in `params.h`, so detection stays in the raw-sum domain). Do not move the Erlang correction or the interpolation into the grid loop and do not apply them to every frequency - that would change peak enumeration and is not a bug fix.
- **Deferred bit reversal (NuFFT output order, IMPORTANT):** the Sande-Tukey pass leaves the block spectrum in bit-reversed order. `nufft1_execute()` still returns it frequency-ordered (bit reversal + rotation + deconvolution) and every test hashes that contract. The IHS and AoV sweeps instead call `nufft1_execute_slots()`, which skips the bit reversal and returns only the FFT positions the output window keeps, scaled by a slot-order deconvolution table (the ~1/3 of the `2N` transform the window drops is never stored). Each sweep then permutes the *results* — not the complex output per call — with `nufft1_results_to_grid()` / `nufft1_results_to_grid_pair()` (AoV: R² and, for Bayes, the condition bound) or `nufft1_slots_to_grid()` (IHS: one conversion of the scalar power grid per block, after all harmonics are summed). The result array is zero-padded back to the FFT length so the permutation stays a plain power-of-two bit reversal for COBRA/COBRAVO, and the rotation into grid order is folded into the same pass, so the raw-NLL/Bayes series only runs on the requested grid. Rules: only *full* blocks use the slot path (the final partial block keeps the frequency-ordered one, so nothing is solved beyond `nfreq`); the IHS sweep enables it only for `terms >= 2` (a single harmonic is a wash); PSWF21 keeps the classic path (`slots_ok` requires the padding to be at most 1/3); the result helpers clobber the workspace FFT buffers, which are dead between two `nufft1_execute` calls. Results must stay **bit-identical** to the frequency-ordered path — the per-point arithmetic and its order are unchanged, so do not re-associate the accumulation (e.g. `.power[i] += r*r + im*im` must stay that expression, not `p + (r*r + im*im)`). `tests/verify_bitrev.sh` checks the slot↔ordered invariant for every ISA level, and the sweeps were verified byte-identical against the previous binary over IHS/AoV, raw/Bayes/corrected, PSWF21, `-j 1`/`-j N`, prewhitening and several grids. **Bit-reversal kernel selection (measured, do not "fix" back to 2^12):** `table_shuffle` is used below `F_BITREV_MIN_LOG` and COBRAVO above it. COBRAVO's tiling works for any `log_n >= 8` by shrinking the tile to `w = min(log_n/2, 6)`, and it starts winning over the in-place table at **2^8** with the gather kernels (0.35 vs 0.57 ns/element) and at **2^9** with the scalar in-tile fallback (0.64 vs 0.76); 2^12 was only scalar COBRA's 64x64 floor (`log_n >= 13`). The default is therefore 8 for AVX2/AVX-512 builds and 9 for the scalar one, overridable from `scaling.h` or with `-DF_BITREV_MIN_LOG=n`; with `F_BITREV_COBRAVO=0` the gate is forced back to 13. This only affects `Nfft <= 4096`, where the deferred result permutation is 1-2 % of a run.
- **FFT / twiddles:** `src/nufft/nufft1.c` uses a fused Radix-2 pair (two DIF stages per pass) with interleaved `W1`/`W2` twiddle blocks.  The fused layout is not suffix-compatible across plan sizes, so every cached NuFFT plan must own its twiddle region; `src/metadata.h` allocates these per-plan regions.  `nufft1_initialize_shared_precomputed()` therefore requires a buffer that already contains that plan's fused layout, never a suffix of a larger plan's buffer.
- **Build-time calibration:** `src/nufft/scaling.c` self-tests the fused FFT, fits `F_ALPHA` from FFT log-log timing, measures stable beta/gamma with min-of-repetitions, and selects COBRA/COBRAVO (the COBRAVO *threshold* is a per-ISA compile-time default, `F_BITREV_MIN_LOG`, not a build measurement - see the deferred-bit-reversal bullet).  Run `tests/verify_bitrev.sh` after touching the FFT, twiddle layout, or plan cache, and `tests/verify_ladder.sh` after touching the ladder, trig kernels, or AoV trig sums.
- **Testing:** Shell-based reference/determinism scripts live in `tests/` (`benchmark.sh`, `verify_determinism.sh`, `verify_bitrev.sh`, `verify_core.sh`, `verify_ladder.sh`, `verify_statistics.sh`, `verify_list_input.sh`, `verify_dat_readout.sh`, `verify_single_plan.sh`, `verify_release_artifacts.sh`, `bitrev_scaling_test.c`, `ladder_test.c`, `dat_readout_test.c`); they do not require a test framework. The `src/debug/` directory contains Python debugging/viewer scripts.
- **Release artifact tests:** `tests/verify_release_artifacts.sh` (also `make check-release`) smoke-tests the `dist/` artifacts produced by `make release-full`: it checks the architecture/static-link signatures, the reported `IHSNPEAKS_VERSION`, the dispatch variant tables, and one short periodogram per binary, comparing the ARM64 and macOS peaks against the x86-64 reference with a tolerance (different ISA levels accumulate in a different order, so exact equality is not expected). The ARM64 binary runs under `qemu-aarch64` and the macOS binary under Darling; a missing or unusable emulator is skipped unless `--require-emulators` / `REQUIRE_EMULATORS=1` is given. Keep these runs SHORT — every check uses the 2240-point `tests/data/OGLE-BLAP-035.dat` on a 10 cycles/day grid with `-j 1 -b 0`, which keeps the whole suite under a second even with both emulators. Two environment quirks are load-bearing: Darling only sees paths relative to the current directory (hence the `cd "$PROJECT_DIR"` at the top of the script), and Darling does not forward `IHSNPEAKS_DISPATCH` into Mach-O children, so the macOS dispatch table cannot be asserted through it.
- **No warnings policy:** Compilation with `-Wall -Wextra` is expected to be clean. The makefile adds specific `-Wno-*` flags for certain compiler quirks.
- **Version:** Defined as `IHSNPEAKS_VERSION "v1.1.1-preview"` (work in progress) in `src/main.c`.
