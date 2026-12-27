#ifndef COMMON_H
#define COMMON_H

#include <klib/kvec.h>
#include <math.h>
#include <pthread.h>
#include <sds.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <time.h>

#include "../nufft/nufft1.h"

typedef enum {
    PERIODOGRAM_AUTO = -1,
    PERIODOGRAM_IHS = 0,
    PERIODOGRAM_AOV,
    PERIODOGRAM_AOVMH,
    PERIODOGRAM_AOBMHW,
    PERIODOGRAM_CHI,
    PERIODOGRAM_CHI2,
    PERIODOGRAM_FASTCHI2
} periodogram_method;

typedef enum { GB_EVAL_GBLS = 0, GB_EVAL_GBAW, GB_EVAL_BLS } gb_eval_mode;

typedef enum {
    SORT_MODE_AUTO = 0,
    SORT_MODE_CSORT_6 = 6,
    SORT_MODE_CSORT_7 = 7,
    SORT_MODE_CSORT_8 = 8,
    SORT_MODE_CSORT_9 = 9,
    SORT_MODE_CSORT_10 = 10,
    SORT_MODE_RHSORT_16 = 16,
} sort_mode_t;

static inline const char* sort_mode_name(sort_mode_t mode) {
    switch (mode) {
        case SORT_MODE_AUTO:
            return "auto";
        case SORT_MODE_CSORT_6:
            return "csort-6 (64 bins)";
        case SORT_MODE_CSORT_7:
            return "csort-7 (128 bins)";
        case SORT_MODE_CSORT_8:
            return "csort-8 (256 bins)";
        case SORT_MODE_CSORT_9:
            return "csort-9 (512 bins)";
        case SORT_MODE_CSORT_10:
            return "csort-10 (1024 bins)";
        case SORT_MODE_RHSORT_16:
            return "rhsort-16 (exact 16-bit)";
        default:
            return "unknown";
    }
}

static inline size_t rhsort_scratch_capacity(size_t max_len) {
    size_t target = max_len * 5U;
    if (target > 65536U) target = 65536U;
    target += 64U;
    if (target < max_len) target = max_len;
    return target;
}

static inline size_t gb_scratch_elems(size_t max_len) { return (2U * max_len) + 16U; }

typedef enum { STATISTIC_AUTO = 0, STATISTIC_RAW, STATISTIC_BAYES, STATISTIC_CORRECTED } statistic_type_t;

typedef enum {
    OFFLOAD_MODE_AUTO = 0, /* Auto-enable default GPU (device 0) if available */
    OFFLOAD_MODE_OFF,      /* Force CPU-only (--offload=off|none|cpu) */
    OFFLOAD_MODE_ALL,      /* Multi-device offload across all GPUs (--offload=-1 | --offload=-) */
    OFFLOAD_MODE_LIST,     /* Explicit device IDs (--offload=0 | --offload=[0,1,2]) */
} offload_mode_t;

typedef enum {
    GRID_PRECISION_FP32 = 0,
    GRID_PRECISION_FP16 = 1,
} grid_precision_t;

#define MAX_OFFLOAD_DEVICES 16

static inline const char* statistic_name(statistic_type_t stat) {
    switch (stat) {
        case STATISTIC_AUTO:
            return "auto";
        case STATISTIC_RAW:
            return "raw";
        case STATISTIC_BAYES:
            return "bayes";
        case STATISTIC_CORRECTED:
            return "corrected";
        default:
            return "unknown";
    }
}

typedef enum { NORM_L2 = 0, NORM_L1 } norm_type;

static inline const char* norm_name(norm_type norm) {
    switch (norm) {
        case NORM_L1:
            return "l1";
        case NORM_L2:
        default:
            return "l2";
    }
}

#define BIND_FALSE 0
#define BIND_STRICT 1
#define BIND_AUTO 2
#define BIND_CACHE 3

static inline bool float_is_nan_bits(float value) {
    union {
        float f;
        uint32_t u;
    } bits = {value};
    return (bits.u & UINT32_C(0x7fffffff)) > UINT32_C(0x7f800000);
}

static inline bool float_is_finite_bits(float value) {
    union {
        float f;
        uint32_t u;
    } bits = {value};
    return (bits.u & UINT32_C(0x7f800000)) != UINT32_C(0x7f800000);
}

static inline bool double_is_finite_bits(double value) {
    union {
        double f;
        uint64_t u;
    } bits = {value};
    return (bits.u & UINT64_C(0x7ff0000000000000)) != UINT64_C(0x7ff0000000000000);
}

/* Included after the finite-bit helpers above: simd.h defines same-named
 * function-like macros in its fallback block, so it must not be seen before
 * these definitions. */
#include "simd.h"

static inline bool periodogram_uses_aov(periodogram_method method) { return method != PERIODOGRAM_IHS && method != PERIODOGRAM_AUTO; }

static inline const char* periodogram_method_name(periodogram_method method) {
    switch (method) {
        case PERIODOGRAM_AUTO:
            return "auto";
        case PERIODOGRAM_AOV:
            return "aov";
        case PERIODOGRAM_AOVMH:
            return "aovmh";
        case PERIODOGRAM_AOBMHW:
            return "aobmhw";
        case PERIODOGRAM_CHI:
            return "chi";
        case PERIODOGRAM_CHI2:
            return "chi2";
        case PERIODOGRAM_FASTCHI2:
            return "fastchi2";
        case PERIODOGRAM_IHS:
        default:
            return "ihs";
    }
}

static inline bool mode_uses_direct_gb_grid(int mode) { return mode >= 5; }

static inline bool mode_uses_direct_eval_grid(int mode) { return mode_uses_direct_gb_grid(mode); }

static inline bool mode_defers_peak_evaluation(int mode) { return mode < 3 || mode == 5; }

static inline bool mode_refines_retained_peaks(int mode) { return mode == 2 || mode == 3 || mode == 5; }

static inline bool mode_eagerly_refines_peaks(int mode) { return mode == 4 || mode == 6; }

static inline bool mode_evaluates_all_local_peaks(int mode) { return mode == 3 || mode == 4 || mode == 6; }

#ifndef M_PI
#    define M_PI 3.14159265358979323846
#endif

static inline int gb_convolution_radius(uint32_t n, float gbAlpha) {
    // Keeps the frequency resolution equal to the AoV at d ~ \alpha^{-1}
    int r = (int)ceil((double)n * 0.25 * (sqrt(12.0) / M_PI) * (double)gbAlpha);  // + (0.5 * sqrt((2.0 * (double)n) + 1.0)
    r >>= 1;
    if (r < 1) r = 1;
    return r;
}

static inline double gb_direct_frequency_step(uint32_t n, double time_span, float oversamplingFactor, float gbAlpha) {
    if (n == 0 || time_span <= 0.0 || oversamplingFactor <= 0.0f) return 0.0;
    int r = gb_convolution_radius(n, gbAlpha);
    return (12.0 * (double)r) / ((double)n * (double)oversamplingFactor * time_span);
}

static inline double bls_direct_frequency_step(double time_span, float oversamplingFactor, double minRelWidth) {
    if (time_span <= 0.0 || oversamplingFactor <= 0.0f || minRelWidth <= 0.0) return 0.0;
    return (2.0 * minRelWidth) / (time_span * (double)oversamplingFactor);
}

typedef struct {
    double freq;
    float p;
    float amp;
    float r2;
    float width;
} peak_t;

typedef struct {
    bool allocated;
    uint8_t loc_iter;
    uint32_t len;
    uint32_t n;
    uint32_t r2;
    uint32_t terms;
    uint32_t memBlockSize;
    double neff;
    double amp_neff;
    double effSpanIhs;
    double effSpanAov;
    double effSpanUnweighted;

    peak_t* peaks;
    uint32_t nPeaks;

    char* readBuf;
    size_t readBufCap;
    double* x;
    float* y;
    float* dy;
    float* wy;

    uint64_t* rhAux;
    size_t rhAuxCap;
    size_t gbBufElems;

    void** buf;

    float magnitude;
    uint32_t maxFreqCount;
    uint32_t paddedLen;

    float* power;
    size_t powerCap;
    float* blockReal;
    float* blockImag;
    float* blockAcc;
    float* fftReal;
    float* fftImag;
    float* fftReal2;
    float* fftImag2;
    float* cobraReal;
    float* cobraImag;
    float* aovScratch;
    size_t aovScratchLen;
    float *aovSw, *aovCw, *aovSyw, *aovCyw, *aovPower, *aovCondition;
    /* Grid-order copies of the AoV results, filled by the deferred bit
     * reversal (slot order -> frequency order) before the peak stream reads them. */
    float *aovPowerGrid, *aovConditionGrid;
    float *aovWeights, *aovYWeights;
    size_t aovWeightsCap;
    size_t aovArrayCap;
    int aovTerms;
    float* aovSolverVec;  // VEC-sized Levinson rows for the vectorized AoV solver
    size_t aovSolverVecCap;
    int aovSolverTerms;
    nufft1_workspace* nufftWorkspace;
    uint32_t activeGridLen;
    uint32_t activeOutputLen;
    bool hasResolvedTargetConfig;
    bool resolvedUseAov;
    statistic_type_t resolvedStatistic;

    sds spectrum;
    sds outBuf;
} buffer_t;

static inline int periodogram_effective_n(const buffer_t* buffer) {
    if (!buffer || buffer->neff <= 0.0) return 0;
    double n_eff = floor(buffer->neff);
    if (n_eff < 1.0) return 0;
    if (n_eff > (double)INT32_MAX) return INT32_MAX;
    return (int)n_eff;
}

/* Continuous effective sample size used by the IHS Wilkie correction.
 * Mirrors the reference's norm_neff = amp_neff if positive else neff. */
static inline double periodogram_wilkie_n_eff(const buffer_t* buffer) {
    if (!buffer) return 0.0;
    return buffer->amp_neff > 0.0 ? buffer->amp_neff : buffer->neff;
}

enum { GB_SCRATCH_BUF_COUNT = 5 };

static inline uint16_t float_to_bf16(float f) {
    union {
        float f;
        uint32_t u;
    } pun = {.f = f};
    uint32_t rounding_bias = 0x7FFFU + ((pun.u >> 16U) & 1U);
    return (uint16_t)((pun.u + rounding_bias) >> 16U);
}

static inline float bf16_to_float(uint16_t bf) {
    union {
        uint32_t u;
        float f;
    } pun = {.u = ((uint32_t)bf) << 16U};
    return pun.f;
}

typedef union {
    uint64_t data;  // The raw 64-bit representation (low 16 bits = phase key)
    struct {
        uint16_t key;     // 16-bit phase key (6..16 bits)
        uint16_t weight;  // 16-bit bfloat16 weight
        float val;        // 32-bit floating-point value (y)
    } packed;
    struct {
        uint16_t key;  // 16-bit phase key (6..16 bits)
        uint16_t idx;  // 16-bit index
        float val;     // 32-bit floating-point value
    } parts;
} kvpair;

typedef struct {
    void* ctx;
    bool (*is_cancelled)(void* ctx);
    void (*on_block)(void* ctx, uint32_t begin, uint32_t count, const float* values);
    uint32_t max_slices; /* 0 = pool->n_threads; >0 caps NuFFT parallel slices */
} sweep_observer_t;

// Define the target struct to hold file path and
typedef struct {
    char* path;   // resolved path used to open the photometry file (prefix applied)
    char* label;  // logical, prefix-free path reported in the output's first column
} target_t;
typedef kvec_t(target_t) kvec_target_t;

typedef struct {
    char* target;
    char* prefix;  // optional prefix prepended to photometry paths (never to the list itself)
    char* outFile;
    float fmin;
    float fmax;
    float threshold;
    float r2_threshold;
    float oversamplingFactor;
    float epsilon;
    float gbAlpha;
    double gbClamp;
    double blsMinRelWidth;
    double blsMaxRelWidth;
    int blsWidthCount;
    int npeaks;
    int columns;
    int nterms;
    int detrend_degree;
    int mode;
    int jobs;
    periodogram_method periodogramMethod;
    statistic_type_t statistic;
    gb_eval_mode gbEvalMode;
    sort_mode_t sortMode;
    norm_type norm;
    norm_type detrend_norm;
    bool isFile;
    bool isList;
    bool spectrum;
    bool debug;
    bool corrected;
    bool idle;
    bool prewhiten;
    bool outputPeriod;
    bool generate;
    bool autoAllowAov;
    bool hasSingleResolved;
    bool singleResolvedUseAov;
    statistic_type_t singleResolvedStatistic;
    int bind_mode;
    offload_mode_t offloadMode;
    grid_precision_t gridPrecision;
    int offloadDevices[MAX_OFFLOAD_DEVICES];
    int numOffloadDevices;
    pthread_mutex_t mutex;
    bool mutex_initialized;
    int io_error;
    int iter_count;
    struct timespec batch_start_time;

    // Variables used to estimate optimal hyperparameters from metadata
    uint32_t gridRatio;
    uint32_t defaultGridRatio;
    size_t maxSize;    // number of bytes in the longest time series of the processed batch
    uint32_t maxLen;   // number of measurements in the longest time series of the processed batch
    uint32_t gridLen;  // length of the NuFFT block plan
    uint32_t outputLen;
    uint32_t maxFreqCount;
    uint64_t avgLen;  // average number of measurements per time series in the batch
    double maxTimeSpan;
    nufft1_mode gridMode;
    nufft1_external_sizes nufftExternalSizes;
    nufft1_plan* nufftPlan;
    float* nufftTwiddleReal;
    float* nufftTwiddleImag;

    kvec_target_t targets;

    buffer_t** buffers;
    int nbuffers;
    const sweep_observer_t* sweepObserver;
} parameters;

static inline double elapsed_seconds_since(const struct timespec* start) {
    struct timespec now;
    clock_gettime(CLOCK_MONOTONIC, &now);
    return (double)(now.tv_sec - start->tv_sec) + (double)(now.tv_nsec - start->tv_nsec) * 1e-9;
}

static inline void format_time_remaining(double remaining_sec, char* buf, size_t bufsize) {
    if (remaining_sec < 0.0) remaining_sec = 0.0;
    if (remaining_sec >= 86400.0) {
        int days = (int)(remaining_sec / 86400.0);
        int hours = (int)((remaining_sec - days * 86400.0) / 3600.0);
        snprintf(buf, bufsize, "%dd %dh left", days, hours);
    } else if (remaining_sec >= 3600.0) {
        int hours = (int)(remaining_sec / 3600.0);
        int mins = (int)((remaining_sec - hours * 3600.0) / 60.0);
        snprintf(buf, bufsize, "%dh %dm left", hours, mins);
    } else if (remaining_sec >= 60.0) {
        int mins = (int)(remaining_sec / 60.0);
        int secs = (int)(remaining_sec - mins * 60.0);
        snprintf(buf, bufsize, "%dm %ds left", mins, secs);
    } else {
        snprintf(buf, bufsize, "%.2fs left", remaining_sec);
    }
}

static inline bool params_may_use_aov(const parameters* params) {
    if (!params) return false;
    if (periodogram_uses_aov(params->periodogramMethod)) return true;
    return params->periodogramMethod == PERIODOGRAM_AUTO && params->autoAllowAov;
}

static inline bool params_may_use_ihs(const parameters* params) {
    if (!params) return false;
    return params->periodogramMethod == PERIODOGRAM_IHS || params->periodogramMethod == PERIODOGRAM_AUTO;
}

static inline bool target_uses_aov(const buffer_t* buffer, const parameters* params) {
    if (buffer && buffer->hasResolvedTargetConfig) return buffer->resolvedUseAov;
    return params ? periodogram_uses_aov(params->periodogramMethod) : false;
}

static inline statistic_type_t target_statistic(const buffer_t* buffer, const parameters* params) {
    if (buffer && buffer->hasResolvedTargetConfig) return buffer->resolvedStatistic;
    return params ? params->statistic : STATISTIC_RAW;
}

static inline double buffer_baseline_span(const buffer_t* buffer, const parameters* params, bool use_aov) {
    if (!buffer || !buffer->x || buffer->n < 2U) return 0.0;
    double chosen = 0.0;
    if (params && mode_uses_direct_eval_grid(params->mode)) {
        chosen = (params->gbEvalMode == GB_EVAL_BLS) ? buffer->effSpanAov : buffer->effSpanUnweighted;
    } else {
        chosen = use_aov ? buffer->effSpanAov : buffer->effSpanIhs;
    }
    if (chosen > 0.0 && double_is_finite_bits(chosen)) return chosen;
    double fallback = buffer->x[buffer->n - 1U] - buffer->x[0];
    return (fallback > 0.0 && double_is_finite_bits(fallback)) ? fallback : 0.0;
}

static inline double effective_grid_fmin(const parameters* params, double baseline_span) {
    if (params->fmin == 0.0f && baseline_span > 0.0) return 2.0 / baseline_span;
    return (double)params->fmin;
}

static inline uint32_t target_frequency_count(const parameters* params, double fmin, double fstep) {
    if (fstep <= 0.0 || (double)params->fmax <= fmin) return 0;
    return (uint32_t)floor(((double)params->fmax - fmin) / fstep) + 1U;
}

#endif  // COMMON_H
