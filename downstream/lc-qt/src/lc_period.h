#ifndef LC_PERIOD_H
#define LC_PERIOD_H

#include <stdint.h>

#include "lc_readout.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Dispatch-ready API markers.
 *
 * LC_API marks the intended public entry points of the backend. The backend is kept as a
 * single bridge object (+ separate NuFFT object) so that a future per-microarchitecture
 * variant wrapper can rename these entry points (e.g. lc_compute_periodogram_x86_64_v3)
 * and localize the rest, mirroring the ihsnpeaks release dispatch model
 * (dispatch/build_release.py). No -fvisibility=hidden is used, so LC_API is currently a
 * documentation marker (default visibility) and all symbols link normally.
 */
#if defined(__GNUC__) && __GNUC__ >= 4
#    define LC_API __attribute__((visibility("default")))
#else
#    define LC_API
#endif

typedef enum {
    LC_SPEC_IHS = 0,
    LC_SPEC_AOV,
    LC_SPEC_GB,
    LC_SPEC_BLS
} lc_spec_method_t;

typedef enum {
    LC_STAT_BAYES = 0,
    LC_STAT_RAW = 1
} lc_statistic_t;

typedef struct {
    lc_spec_method_t method;
    lc_statistic_t statistic; /* default LC_STAT_BAYES for AoV, LC_STAT_RAW for IHS */
    int nterms;           /* number of harmonics (-d), default 3 */
    double oversampling;  /* oversampling factor (-o), default 5 */
    double fmin;          /* min frequency (-f); 0 = auto (2/time_span) */
    double fmax;          /* max frequency (positional), default 24 */
    int pswf;             /* NuFFT backend: 43 (pswf43) or 21 (pswf21) */
    int nthreads;         /* worker threads; 0 = auto (all online CPUs) */
    double oversmoothing; /* default 0.2 -> gbAlpha (GBLS) AND blsMinRelWidth (BLS) */
    int nbins;            /* 0 = dense BLS (all widths), >0 = width count, <0 = default 10 */
    double peak_threshold;/* peak detection threshold in CLI units (default 8.0 -> 8*ln10 internally); 0 = use default 8.0 */
} lc_periodogram_config_t;

/* Detected peak (quadratic-Lagrange refined). */
typedef struct {
    double freq; /* refined frequency */
    float nll;   /* NLL at the refined position */
} lc_peak_t;

#define LC_MAX_PEAKS 25

/* Ref-counted zero-copy spectrum buffer shared between compute workers and GUI JIT plotter. */
typedef struct lc_nll_buf lc_nll_buf_t;

typedef struct {
    uint32_t begin;
    uint32_t count;
} lc_block_range_t;

LC_API void lc_nll_buf_retain(lc_nll_buf_t *buf);
LC_API void lc_nll_buf_release(lc_nll_buf_t *buf);
LC_API const float *lc_nll_buf_data(const lc_nll_buf_t *buf);
LC_API uint32_t lc_nll_buf_nfreq(const lc_nll_buf_t *buf);
LC_API double lc_nll_buf_fmin(const lc_nll_buf_t *buf);
LC_API double lc_nll_buf_fstep(const lc_nll_buf_t *buf);

typedef struct {
    uint32_t nfreq;
    double fmin;
    double fstep;
    float *nll; /* length nfreq; release with lc_periodogram_result_free */
    lc_peak_t peaks[LC_MAX_PEAKS]; /* detected peaks, sorted by NLL descending */
    int npeaks;
    lc_nll_buf_t *_nll_owner; /* internal ref-counted backing buffer */
} lc_periodogram_result_t;

/* Opaque progress/cancellation/JIT-stream handle (C11 atomics + mutex live inside the .c file). */
typedef struct lc_progress lc_progress_t;

LC_API lc_progress_t *lc_progress_create(void);
LC_API void lc_progress_destroy(lc_progress_t *p);
LC_API uint32_t lc_progress_done(lc_progress_t *p);
LC_API uint32_t lc_progress_total(lc_progress_t *p);
LC_API void lc_progress_request_cancel(lc_progress_t *p);
LC_API void lc_progress_reset(lc_progress_t *p);

/*
 * Atomically drain newly completed disjoint frequency blocks since the previous call.
 * If a live stream has been initialized, sets *generation_out and returns a retained
 * reference in *buf_out (caller must call lc_nll_buf_release when non-NULL).
 * Returns the number of block ranges written into blocks_out[0..max_blocks-1].
 */
LC_API uint32_t lc_progress_take_blocks(lc_progress_t *p, uint64_t *generation_out, lc_nll_buf_t **buf_out,
                                        lc_block_range_t *blocks_out, uint32_t max_blocks);

/*
 * Compute a periodogram spectrum for `data` according to `cfg`.
 * Blocking; intended to run on a worker thread.
 * Returns 0 on success, <0 on error, 1 if cancelled via `progress` (in which case
 * *out is still populated with the partial spectrum when available; caller must still
 * call lc_periodogram_result_free).
 */
LC_API int lc_compute_periodogram(const lc_data_t *data, const lc_periodogram_config_t *cfg, lc_periodogram_result_t *out, lc_progress_t *progress);

LC_API void lc_periodogram_result_free(lc_periodogram_result_t *r);

/*
 * Persistent computation context — caches thread pool, NuFFT plans, and worker
 * buffers between runs so that repeated periodogram computations (e.g. switching
 * between IHS/AoV/GB/BLS) only pay the sweep cost, not allocation overhead.
 */
typedef struct lc_compute_ctx lc_compute_ctx_t;

LC_API lc_compute_ctx_t *lc_compute_ctx_create(int nthreads); /* 0 = auto (physical cores) */
LC_API void lc_compute_ctx_destroy(lc_compute_ctx_t *ctx);

/* Same semantics as lc_compute_periodogram but reuses cached resources in ctx. */
LC_API int lc_compute_periodogram_ctx(lc_compute_ctx_t *ctx, const lc_data_t *data, const lc_periodogram_config_t *cfg, lc_periodogram_result_t *out,
                                      lc_progress_t *progress);

/*
 * Phased model overlay: compute model y-values at each data point for a single
 * frequency (the pivot). The model type matches the spectrum method:
 *   IHS/AoV -> trigonometric (Szego / direct sine-cosine sums)
 *   GB      -> convolution smoother (line style)
 *   BLS     -> boxcar (line style)
 *
 * model_out must be pre-allocated with data->n floats.
 * style_out indicates how the widget should render the model.
 * Returns 0 on success, <0 on error.
 */
typedef enum {
    LC_MODEL_LINE = 0, /* BLS, AoV, IHS, GB: continuous line plot */
    LC_MODEL_SCATTER   /* scatter overlay */
} lc_model_style_t;

/* Bias multiplier applied to maximum brightness (minimum magnitude) distance from median */
#define LC_BRIGHTNESS_BIAS 1.2

LC_API int lc_compute_phased_model(const lc_data_t *data, const lc_periodogram_config_t *cfg, double freq, float *model_out,
                                   lc_model_style_t *style_out);

/*
 * Compute the phase offset required to align the model's global extremum:
 * - If the global extremum is a minimum (max brightness): set minimum to phase 0.5.
 * - If the global extremum is a maximum (faintness / dip):
 *     - BLS: set boxcar midpoint to phase 0.5.
 *     - IHS, AoV, GB: set minimum to phase 0.0 (shifted by 0.5 vs standard).
 * - GB fits a 3-point Lagrange parabola vertex to refine the placement of the chosen target phase.
 * Returns phase offset in [0, 1) on success, or 0.0 on error.
 */
LC_API double lc_compute_phase_offset(const lc_data_t *data, const lc_periodogram_config_t *cfg, double freq,
                                      const float *model);

#ifdef __cplusplus
}
#endif

#endif /* LC_PERIOD_H */
