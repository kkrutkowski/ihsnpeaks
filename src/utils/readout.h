#ifndef READOUT_H
#define READOUT_H

#include <errno.h>
#include <fast_convert.h>
#include <fcntl.h>
#include <math.h>
#include <qfits/qfits.h>
#include <sds.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "common.h"

static inline size_t round_buffer(size_t size) { return (size + 63) & ~63; }

#include "convolution.h"

static inline void free_buffer(buffer_t* buffer) {
    buffer->allocated = false;
    if (buffer->x) {
        free(buffer->x);
        buffer->x = NULL;
    }
    if (buffer->y) {
        free(buffer->y);
        buffer->y = NULL;
    }
    if (buffer->dy) {
        free(buffer->dy);
        buffer->dy = NULL;
    }
    if (buffer->wy) {
        free(buffer->wy);
        buffer->wy = NULL;
    }
    if (buffer->pidx) {
        free(buffer->pidx);
        buffer->pidx = NULL;
    }
    if (buffer->rhAux) {
        free(buffer->rhAux);
        buffer->rhAux = NULL;
    }
    buffer->rhAuxCap = 0;
    buffer->gbBufElems = 0;
    if (buffer->readBuf) {
        free(buffer->readBuf);
        buffer->readBuf = NULL;
    }
    buffer->readBufCap = 0;
    nufft1_free_workspace(buffer->nufftWorkspace);
    buffer->nufftWorkspace = NULL;
    free(buffer->power);
    buffer->power = NULL;
    buffer->powerCap = 0;
    free(buffer->blockReal);
    buffer->blockReal = NULL;
    free(buffer->blockImag);
    buffer->blockImag = NULL;
    free(buffer->blockAcc);
    buffer->blockAcc = NULL;
    free(buffer->fftReal);
    buffer->fftReal = NULL;
    free(buffer->fftImag);
    buffer->fftImag = NULL;
    free(buffer->fftReal2);
    buffer->fftReal2 = NULL;
    free(buffer->fftImag2);
    buffer->fftImag2 = NULL;
    free(buffer->cobraReal);
    buffer->cobraReal = NULL;
    free(buffer->cobraImag);
    buffer->cobraImag = NULL;
    free(buffer->aovScratch);
    buffer->aovScratch = NULL;
    buffer->aovScratchLen = 0;
    free(buffer->aovSw);
    buffer->aovSw = NULL;
    free(buffer->aovCw);
    buffer->aovCw = NULL;
    free(buffer->aovSyw);
    buffer->aovSyw = NULL;
    free(buffer->aovCyw);
    buffer->aovCyw = NULL;
    free(buffer->aovPower);
    buffer->aovPower = NULL;
    free(buffer->aovCondition);
    buffer->aovCondition = NULL;
    free(buffer->aovPowerGrid);
    buffer->aovPowerGrid = NULL;
    free(buffer->aovConditionGrid);
    buffer->aovConditionGrid = NULL;
    free(buffer->aovWeights);
    buffer->aovWeights = NULL;
    free(buffer->aovYWeights);
    buffer->aovYWeights = NULL;
    buffer->aovWeightsCap = 0;
    buffer->aovArrayCap = 0;
    buffer->aovTerms = 0;
    free(buffer->aovSolverVec);
    buffer->aovSolverVec = NULL;
    buffer->aovSolverVecCap = 0;
    buffer->aovSolverTerms = 0;
    if (buffer->peaks) {
        free(buffer->peaks);
        buffer->peaks = NULL;
    }

    sdsfree(buffer->outBuf);
    sdsfree(buffer->spectrum);

    if (buffer->buf) {
        for (int i = 0; i < GB_SCRATCH_BUF_COUNT; i++) {
            if (buffer->buf[i]) {
                free(buffer->buf[i]);
                buffer->buf[i] = NULL;
            }
        }
        free(buffer->buf);
        buffer->buf = NULL;
    }
}

// Lazily allocate (or grow) breadth AoV working arrays (VEC_LEN floats per slot).
static inline bool buffer_ensure_aov_arrays(buffer_t* buffer, size_t slot_cap, int nterms) {
    size_t vcap = slot_cap * (size_t)VEC_LEN;
    if (buffer->aovSw && buffer->aovArrayCap >= slot_cap && buffer->aovTerms >= nterms) return true;
    free(buffer->aovSw);
    buffer->aovSw = NULL;
    free(buffer->aovCw);
    buffer->aovCw = NULL;
    free(buffer->aovSyw);
    buffer->aovSyw = NULL;
    free(buffer->aovCyw);
    buffer->aovCyw = NULL;
    free(buffer->aovPower);
    buffer->aovPower = NULL;
    free(buffer->aovCondition);
    buffer->aovCondition = NULL;
    free(buffer->aovPowerGrid);
    buffer->aovPowerGrid = NULL;
    free(buffer->aovConditionGrid);
    buffer->aovConditionGrid = NULL;
    buffer->aovArrayCap = 0;
    buffer->aovTerms = 0;
    int max_factor = 2 * nterms;
    size_t trig_len = (size_t)(max_factor + 1) * vcap;
    size_t ytrig_len = (size_t)(nterms + 1) * vcap;
    buffer->aovSw = aligned_alloc(64, round_buffer(trig_len * sizeof(float)));
    buffer->aovCw = aligned_alloc(64, round_buffer(trig_len * sizeof(float)));
    buffer->aovSyw = aligned_alloc(64, round_buffer(ytrig_len * sizeof(float)));
    buffer->aovCyw = aligned_alloc(64, round_buffer(ytrig_len * sizeof(float)));
    buffer->aovPower = aligned_alloc(64, round_buffer(vcap * sizeof(float)));
    buffer->aovCondition = aligned_alloc(64, round_buffer(vcap * sizeof(float)));
    buffer->aovPowerGrid = aligned_alloc(64, round_buffer(vcap * sizeof(float)));
    buffer->aovConditionGrid = aligned_alloc(64, round_buffer(vcap * sizeof(float)));
    if (!buffer->aovSw || !buffer->aovCw || !buffer->aovSyw || !buffer->aovCyw || !buffer->aovPower || !buffer->aovCondition || !buffer->aovPowerGrid ||
        !buffer->aovConditionGrid)
        return false;
    buffer->aovArrayCap = slot_cap;
    buffer->aovTerms = nterms;
    return true;
}

static inline bool buffer_ensure_aov_weights(buffer_t* buffer, size_t npoints) {
    if (buffer->aovWeights && buffer->aovYWeights && buffer->aovWeightsCap >= npoints) return true;
    float* nw = aligned_alloc(64, round_buffer(npoints * sizeof(float)));
    float* nyw = aligned_alloc(64, round_buffer(npoints * sizeof(float)));
    if (!nw || !nyw) {
        free(nw);
        free(nyw);
        return false;
    }
    free(buffer->aovWeights);
    free(buffer->aovYWeights);
    buffer->aovWeights = nw;
    buffer->aovYWeights = nyw;
    buffer->aovWeightsCap = npoints;
    return true;
}

// Lazily allocate (or grow) the power grid to exactly the required capacity.
// Sweep-time callers pass slice_nfreq+1 so parallel workers only allocate what
// their frequency slice actually needs; the primary gets the full grid up front.
static inline bool buffer_ensure_power(buffer_t* buffer, size_t cap) {
    if (buffer->power && buffer->powerCap >= cap) return true;
    float* np = aligned_alloc(64, round_buffer(cap * sizeof(float)));
    if (!np) return false;
    free(buffer->power);
    buffer->power = np;
    buffer->powerCap = cap;
    return true;
}

// Lazily allocate (or grow) the VEC-sized Levinson row scratch used by the
// vectorized AoV solver.  Rows: Rr/Ri (norder+1) + Yr/Yi/Xr/Xi/Ar/Ai
// (norder each) VECs, stored as raw floats of VEC_LEN lanes each.
static inline bool buffer_ensure_aov_solver_vec(buffer_t* buffer, int nterms) {
    if (buffer->aovSolverVec && buffer->aovSolverTerms >= nterms) return true;
    int norder = (2 * nterms) + 1;
    size_t vec_count = (size_t)(2 * (norder + 1) + 6 * norder);
    float* nv = aligned_alloc(64, round_buffer(vec_count * VEC_LEN * sizeof(float)));
    if (!nv) return false;
    free(buffer->aovSolverVec);
    buffer->aovSolverVec = nv;
    buffer->aovSolverVecCap = vec_count;
    buffer->aovSolverTerms = nterms;
    return true;
}

static inline int alloc_buffer(buffer_t* buffer, parameters* params) {
    buffer->len = params->maxLen;
    buffer->allocated = true;
    buffer->terms = params->nterms;
    buffer->maxFreqCount = params->maxFreqCount;
    buffer->paddedLen = (uint32_t)(((size_t)params->maxLen + (size_t)VEC_LEN - 1U) & ~((size_t)VEC_LEN - 1U));
    buffer->activeGridLen = params->gridLen;
    buffer->activeOutputLen = params->outputLen;
    buffer->spectrum = sdsempty();
    buffer->outBuf = sdsempty();
    if (!buffer->spectrum || !buffer->outBuf) goto error;
    if (!buffer->x) {
        buffer->x = aligned_alloc(64, round_buffer(params->maxLen * sizeof(double)));
    }
    if (!buffer->x) goto error;
    if (!buffer->y) {
        buffer->y = aligned_alloc(64, round_buffer(params->maxLen * sizeof(float)));
    }
    if (!buffer->y) goto error;
    if (!buffer->dy) {
        buffer->dy = aligned_alloc(64, round_buffer(params->maxLen * sizeof(float)));
    }
    if (!buffer->dy) goto error;
    if (!buffer->wy) {
        buffer->wy = aligned_alloc(64, round_buffer(params->maxLen * sizeof(float)));
    }
    if (!buffer->wy) goto error;
    if (!buffer->pidx) {
        buffer->pidx = (size_t*)malloc(1024 * sizeof(size_t));
    }
    if (!buffer->pidx) goto error;
    if (!buffer->readBuf) {
        size_t alloc_cap = round_buffer(params->maxSize > 0U ? params->maxSize : 1U);
        buffer->readBuf = aligned_alloc(64, alloc_cap);
        if (buffer->readBuf) buffer->readBufCap = alloc_cap;
    }
    if (!buffer->readBuf) goto error;
    if (!buffer->power) {
        // Power grid: full frequency grid only when spectrum mode needs it;
        // otherwise lazily grown per slice by buffer_ensure_power() at sweep time.
        bool needs_power_grid = mode_uses_direct_eval_grid(params->mode) || params_may_use_ihs(params) || params->spectrum;
        if (needs_power_grid) {
            size_t power_entries = params->spectrum ? ((size_t)params->maxFreqCount + 2U) : ((size_t)params->outputLen + 2U);
            buffer->power = aligned_alloc(64, round_buffer(power_entries * sizeof(float)));
            if (buffer->power) buffer->powerCap = power_entries;
        }
    }
    if (params->spectrum && !buffer->power) goto error;
    if (mode_uses_direct_eval_grid(params->mode) && !buffer->power) goto error;
    if (params_may_use_ihs(params) && !buffer->power) goto error;
    if (!buffer->blockReal) {
        buffer->blockReal = aligned_alloc(64, round_buffer((size_t)params->outputLen * (size_t)VEC_LEN * sizeof(float)));
    }
    if (!buffer->blockReal) goto error;
    if (!buffer->blockImag) {
        buffer->blockImag = aligned_alloc(64, round_buffer((size_t)params->outputLen * (size_t)VEC_LEN * sizeof(float)));
    }
    if (!buffer->blockImag) goto error;
    if (!buffer->blockAcc) {
        buffer->blockAcc = aligned_alloc(64, round_buffer((size_t)params->outputLen * (size_t)VEC_LEN * sizeof(float)));
    }
    if (!buffer->blockAcc) goto error;
    if (!buffer->fftReal) {
        buffer->fftReal = aligned_alloc(64, round_buffer(params->nufftExternalSizes.fft_len * sizeof(float)));
    }
    if (!buffer->fftReal) goto error;
    if (!buffer->fftImag) {
        buffer->fftImag = aligned_alloc(64, round_buffer(params->nufftExternalSizes.fft_len * sizeof(float)));
    }
    if (!buffer->fftImag) goto error;
    if (params_may_use_aov(params)) {
        if (!buffer->fftReal2) {
            buffer->fftReal2 = aligned_alloc(64, round_buffer(params->nufftExternalSizes.fft_len * sizeof(float)));
        }
        if (!buffer->fftReal2) goto error;
        if (!buffer->fftImag2) {
            buffer->fftImag2 = aligned_alloc(64, round_buffer(params->nufftExternalSizes.fft_len * sizeof(float)));
        }
        if (!buffer->fftImag2) goto error;
    }
    if (!buffer->cobraReal) {
        buffer->cobraReal = aligned_alloc(64, round_buffer(params->nufftExternalSizes.cobra_len * sizeof(float)));
    }
    if (!buffer->cobraReal) goto error;
    if (!buffer->cobraImag) {
        buffer->cobraImag = aligned_alloc(64, round_buffer(params->nufftExternalSizes.cobra_len * sizeof(float)));
    }
    if (!buffer->cobraImag) goto error;
    if (!buffer->nufftWorkspace) {
        if (!params->nufftPlan) goto error;
        buffer->nufftWorkspace = nufft1_create_workspace(params->nufftPlan, buffer->fftReal, buffer->fftImag, buffer->cobraReal, buffer->cobraImag);
        if (buffer->nufftWorkspace && buffer->fftReal2 && buffer->fftImag2) {
            nufft1_workspace_set_pair_buffers(buffer->nufftWorkspace, buffer->fftReal2, buffer->fftImag2);
        }
    }
    if (!buffer->nufftWorkspace) goto error;
    if (params_may_use_aov(params) && !buffer->aovScratch) {
        buffer->aovScratchLen = params->nterms > 0 ? (size_t)(26 * params->nterms + 16) : 0U;
        if (buffer->aovScratchLen > 0U) {
            buffer->aovScratch = aligned_alloc(64, round_buffer(buffer->aovScratchLen * sizeof(float)));
        }
        if (!buffer->aovScratch) goto error;
    }
    if (!buffer->peaks) {
        size_t peak_count = params->prewhiten ? (size_t)2 * (size_t)params->npeaks : (size_t)params->npeaks;
        if (peak_count == 0U) peak_count = 1U;
        buffer->peaks = calloc(peak_count, sizeof(peak_t));
    }
    buffer->nPeaks = 0;
    if (!buffer->peaks) goto error;
    if ((params->mode > 0 || params->prewhiten) && !buffer->buf) {
        size_t gb_elems = gb_scratch_elems((size_t)params->maxLen);
        buffer->buf = calloc(GB_SCRATCH_BUF_COUNT, sizeof(void*));
        if (!buffer->buf) goto error;
        for (int i = 0; i < GB_SCRATCH_BUF_COUNT; i++) {
            buffer->buf[i] = aligned_alloc(64, round_buffer(gb_elems * sizeof(uint64_t)));
            if (!buffer->buf[i]) goto error;
        }
        buffer->gbBufElems = gb_elems;
        if (!buffer->rhAux) {
            size_t rh_cap = rhsort_scratch_capacity((size_t)params->maxLen);
            buffer->rhAux = aligned_alloc(64, round_buffer(rh_cap * sizeof(uint64_t)));
            if (!buffer->rhAux) goto error;
            buffer->rhAuxCap = rh_cap;
        }
    }
    return 0;

error:
    free_buffer(buffer);
    fprintf(stderr, "Failed to allocate buffer\n");
    return -1;
}

static inline void print_buffer(buffer_t* buffer) {
    for (int i = 0; i < buffer->n; i++) {
        printf("%.2f\t%.2f\t%.2f\n", buffer->x[i], buffer->y[i], buffer->dy[i]);
    }
}

typedef struct {
    double y;
    double w;
} val_weight_pair_t;

static int compare_val_weight(const void* a, const void* b) {
    double ya = ((const val_weight_pair_t*)a)->y;
    double yb = ((const val_weight_pair_t*)b)->y;
    if (ya < yb) return -1;
    if (ya > yb) return 1;
    return 0;
}

static int compare_doubles(const void* a, const void* b) {
    double da = *(const double*)a;
    double db = *(const double*)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

static inline double compute_weighted_median(const float* y, const double* w, uint32_t n) {
    if (n == 0) return 0.0;
    if (n == 1) return (double)y[0];
    val_weight_pair_t* pairs = (val_weight_pair_t*)malloc(n * sizeof(val_weight_pair_t));
    if (!pairs) {
        double sum = 0.0;
        for (uint32_t i = 0; i < n; i++) sum += (double)y[i];
        return sum / (double)n;
    }
    double total_w = 0.0;
    for (uint32_t i = 0; i < n; i++) {
        pairs[i].y = (double)y[i];
        pairs[i].w = w[i];
        total_w += w[i];
    }
    qsort(pairs, n, sizeof(val_weight_pair_t), compare_val_weight);

    double half_w = 0.5 * total_w;
    double cum_w = 0.0;
    double median_val = pairs[0].y;
    for (uint32_t i = 0; i < n; i++) {
        cum_w += pairs[i].w;
        if (cum_w >= half_w) {
            median_val = pairs[i].y;
            break;
        }
    }
    free(pairs);
    return median_val;
}

static inline double compute_mad(const float* y, uint32_t n) {
    if (n < 2) return 1.0;
    double* temp = (double*)malloc(n * sizeof(double));
    if (!temp) return 1.0;
    for (uint32_t i = 0; i < n; i++) temp[i] = (double)y[i];
    qsort(temp, n, sizeof(double), compare_doubles);
    double med = temp[n / 2];
    for (uint32_t i = 0; i < n; i++) temp[i] = fabs((double)y[i] - med);
    qsort(temp, n, sizeof(double), compare_doubles);
    double mad = temp[n / 2];
    free(temp);
    return mad;
}

static inline void detrend_buffer_szego(buffer_t* buffer, double epsilon, int detrend_degree, norm_type norm) {
    if (!buffer || buffer->n == 0) return;
    uint32_t n = buffer->n;

    // Center the measurement times - increases precision of future computation
    double x0 = buffer->x[0];
    for (uint32_t i = 1; i < n; i++) {
        buffer->x[i] -= x0;
    }
    buffer->x[0] = 0.0;

    double span = buffer->x[n - 1] - buffer->x[0];

    // Compute measurement weights and weighted mean
    double* w_meas = (double*)malloc(n * sizeof(double));
    if (!w_meas) return;
    double ws_meas = 0.0;
    double wysum_meas = 0.0;
    for (uint32_t i = 0; i < n; i++) {
        double w = 1.0;
        if (buffer->dy) {
            double dy_val = (double)buffer->dy[i];
            if (dy_val > 0.0 && isfinite(dy_val)) {
                w = 1.0 / (dy_val * dy_val + epsilon);
            } else {
                buffer->dy[i] = 999.9f;
                w = 1.0 / (999.9 * 999.9 + epsilon);
            }
        }
        w_meas[i] = w;
        ws_meas += w;
        wysum_meas += w * (double)buffer->y[i];
    }

    double y_mean_init = (ws_meas > 0.0 && isfinite(ws_meas)) ? (wysum_meas / ws_meas) : 0.0;

    // Degrees of freedom clamping: 4d + 2 <= n -> d <= (n - 2) / 4
    int req_degree = detrend_degree < 0 ? 0 : detrend_degree;
    int max_supported_degree = ((int)n - 2) / 4;
    if (max_supported_degree < 0) max_supported_degree = 0;
    int eff_degree = req_degree < max_supported_degree ? req_degree : max_supported_degree;

    if (!(span > 0.0) || !isfinite(span) || n < 6 || eff_degree == 0) {
        if (norm == NORM_L1) {
            double y_med = compute_weighted_median(buffer->y, w_meas, n);
            buffer->magnitude = (float)y_med;
            for (uint32_t i = 0; i < n; i++) {
                buffer->y[i] -= (float)y_med;
            }
        } else {
            buffer->magnitude = (float)y_mean_init;
            for (uint32_t i = 0; i < n; i++) {
                buffer->y[i] -= (float)y_mean_init;
            }
        }
        free(w_meas);
        return;
    }

    int nh = eff_degree;  // number of half-integer harmonics at f_base = 1 / (2 * span)
    int nn2 = 2 * nh;

    double* w = (double*)malloc(n * sizeof(double));
    double* rw = (double*)malloc(n * sizeof(double));
    double* zr = (double*)malloc(n * sizeof(double));
    double* zi = (double*)malloc(n * sizeof(double));
    double* pr = (double*)malloc(n * sizeof(double));
    double* pi = (double*)malloc(n * sizeof(double));
    double* znr = (double*)malloc(n * sizeof(double));
    double* zni = (double*)malloc(n * sizeof(double));
    double* c_nh = (double*)malloc(n * sizeof(double));
    double* s_nh = (double*)malloc(n * sizeof(double));
    double* cfr = (double*)malloc(n * sizeof(double));
    double* cfi = (double*)malloc(n * sizeof(double));
    double* my = (double*)malloc(n * sizeof(double));
    double* y_hat = (double*)malloc(n * sizeof(double));
    double* y_hat_prev = (double*)malloc(n * sizeof(double));

    if (!w || !rw || !zr || !zi || !pr || !pi || !znr || !zni || !c_nh || !s_nh || !cfr || !cfi || !my || !y_hat || !y_hat_prev) {
        free(w_meas);
        free(w);
        free(rw);
        free(zr);
        free(zi);
        free(pr);
        free(pi);
        free(znr);
        free(zni);
        free(c_nh);
        free(s_nh);
        free(cfr);
        free(cfi);
        free(my);
        free(y_hat);
        free(y_hat_prev);
        buffer->magnitude = (float)y_mean_init;
        for (uint32_t i = 0; i < n; i++) buffer->y[i] -= (float)y_mean_init;
        return;
    }

    double f_base = 0.5 / span;
    double t_mid = span / 2.0;

    for (uint32_t i = 0; i < n; i++) {
        double phase = (buffer->x[i] - t_mid) * f_base;
        zr[i] = cos(2.0 * M_PI * phase);
        zi[i] = sin(2.0 * M_PI * phase);
        double angle_nh = 2.0 * M_PI * (double)nh * phase;
        c_nh[i] = cos(angle_nh);
        s_nh[i] = sin(angle_nh);
        w[i] = w_meas[i];
    }

    double mad = compute_mad(buffer->y, n);
    double delta = 1e-4 * mad;
    if (delta < 1e-5) delta = 1e-5;

    int max_iter = (norm == NORM_L1) ? 10 : 1;
    double tol = 1e-5;
    double final_y_mean = y_mean_init;

    for (int iter = 0; iter < max_iter; iter++) {
        double ws = 0.0;
        double wysum = 0.0;
        for (uint32_t i = 0; i < n; i++) {
            ws += w[i];
            wysum += w[i] * (double)buffer->y[i];
            rw[i] = sqrt(w[i]);
            pr[i] = rw[i];
            pi[i] = 0.0;
            znr[i] = 1.0;
            zni[i] = 0.0;
            my[i] = 0.0;
        }

        double y_mean = (ws > 0.0 && isfinite(ws)) ? (wysum / ws) : 0.0;
        final_y_mean = y_mean;

        for (uint32_t i = 0; i < n; i++) {
            double vy = ((double)buffer->y[i] - y_mean) * rw[i];
            cfr[i] = vy * c_nh[i];
            cfi[i] = vy * s_nh[i];
        }

        for (int step = 0; step <= nn2; step++) {
            double sn = 0.0;
            double alr = 0.0, ali = 0.0;
            double scr = 0.0, sci = 0.0;

            for (uint32_t i = 0; i < n; i++) {
                double pr_i = pr[i];
                double pi_i = pi[i];
                sn += pr_i * pr_i + pi_i * pi_i;
                alr += (zr[i] * pr_i - zi[i] * pi_i) * rw[i];
                ali += (zr[i] * pi_i + zi[i] * pr_i) * rw[i];

                scr += pr_i * cfr[i] + pi_i * cfi[i];
                sci += pr_i * cfi[i] - pi_i * cfr[i];
            }

            if (sn < 1e-30) sn = 1e-30;
            alr /= sn;
            ali /= sn;

            double cr = scr / sn;
            double ci = sci / sn;

            for (uint32_t i = 0; i < n; i++) {
                double pr_i = pr[i];
                double pi_i = pi[i];
                double Ay = cr * pr_i - ci * pi_i;
                double By = cr * pi_i + ci * pr_i;
                my[i] += Ay * c_nh[i] + By * s_nh[i];
            }

            for (uint32_t i = 0; i < n; i++) {
                double pr_i = pr[i];
                double pi_i = pi[i];
                double zr_i = zr[i];
                double zi_i = zi[i];
                double znr_i = znr[i];
                double zni_i = zni[i];

                double sr = alr * znr_i - ali * zni_i;
                double si = alr * zni_i + ali * znr_i;

                double new_pr = pr_i * zr_i - pi_i * zi_i - sr * pr_i - si * pi_i;
                double new_pi = pr_i * zi_i + pi_i * zr_i + sr * pi_i - si * pr_i;
                pr[i] = new_pr;
                pi[i] = new_pi;

                double new_znr = znr_i * zr_i - zni_i * zi_i;
                double new_zni = zni_i * zr_i + znr_i * zi_i;
                znr[i] = new_znr;
                zni[i] = new_zni;
            }
        }

        for (uint32_t i = 0; i < n; i++) {
            y_hat[i] = y_mean + (rw[i] > 0.0 ? my[i] / rw[i] : 0.0);
        }

        if (iter > 0) {
            double diff_sq = 0.0;
            double norm_sq = 0.0;
            for (uint32_t i = 0; i < n; i++) {
                double diff = y_hat[i] - y_hat_prev[i];
                diff_sq += diff * diff;
                norm_sq += y_hat[i] * y_hat[i];
            }
            double rel_change = sqrt(diff_sq) / (sqrt(norm_sq) + 1e-12);
            if (rel_change < tol) {
                break;
            }
        }

        if (iter + 1 < max_iter) {
            for (uint32_t i = 0; i < n; i++) {
                y_hat_prev[i] = y_hat[i];
                double res = fabs((double)buffer->y[i] - y_hat[i]);
                double denom = res > delta ? res : delta;
                w[i] = w_meas[i] / denom;
            }
        }
    }

    buffer->magnitude = (float)final_y_mean;
    for (uint32_t i = 0; i < n; i++) {
        buffer->y[i] = (float)((double)buffer->y[i] - y_hat[i]);
    }

    free(w_meas);
    free(w);
    free(rw);
    free(zr);
    free(zi);
    free(pr);
    free(pi);
    free(znr);
    free(zni);
    free(c_nh);
    free(s_nh);
    free(cfr);
    free(cfi);
    free(my);
    free(y_hat);
    free(y_hat_prev);
}

static inline void refresh_weighted_signal_buffer(buffer_t* buffer, double epsilon) {
    double wysum = 0.0;
    double wysqsum = 0.0;
    for (uint32_t i = 0; i < buffer->n; i++) {
        float weight = 1.0f / ((buffer->dy[i] * buffer->dy[i]) + (float)epsilon);
        buffer->wy[i] = weight * buffer->y[i];
        wysum += fabs(buffer->wy[i]);
        wysqsum += buffer->wy[i] * buffer->wy[i];
    }
    buffer->amp_neff = wysqsum > 0.0 ? ((wysum * wysum) / wysqsum) - 2.0 : 0.0;
    double norm_neff = buffer->amp_neff > 0.0 ? buffer->amp_neff : buffer->neff;
    double norm = (wysum > 0.0 && norm_neff > 0.0 && double_is_finite_bits(wysum) && double_is_finite_bits(norm_neff)) ? sqrt(norm_neff) / wysum : 0.0;
    if (!double_is_finite_bits(norm)) norm = 0.0;
    for (uint32_t i = 0; i < buffer->n; i++) {
        buffer->wy[i] *= (float)norm;
    }
}

typedef enum {
    TIME_SPAN_WEIGHT_UNIFORM = 0,
    TIME_SPAN_WEIGHT_AOV = 1,
    TIME_SPAN_WEIGHT_IHS = 2,
} time_span_weight_kind_t;

static inline double time_span_point_weight(const buffer_t* buffer, double epsilon, time_span_weight_kind_t kind, uint32_t idx) {
    if (kind == TIME_SPAN_WEIGHT_AOV) {
        double dy = buffer->dy ? (double)buffer->dy[idx] : 1.0;
        return 1.0 / (dy * dy + epsilon);
    }
    if (kind == TIME_SPAN_WEIGHT_IHS) {
        return buffer->wy ? fabs((double)buffer->wy[idx]) : 0.0;
    }
    return 1.0;
}

/* Effective time span 2*sqrt(3)*sigma_t (= 2 / baseline) for one weighting rule. */
static inline double compute_weighted_time_eff_span(const buffer_t* buffer, double epsilon, time_span_weight_kind_t kind) {
    if (!buffer || !buffer->x || buffer->n < 2U) return 0.0;
    const uint32_t n = buffer->n;
    double wsum = 0.0;
    double wxsum = 0.0;
    for (uint32_t i = 0; i < n; i++) {
        double w = time_span_point_weight(buffer, epsilon, kind, i);
        if (!(w > 0.0) || !double_is_finite_bits(w)) continue;
        wsum += w;
        wxsum += w * buffer->x[i];
    }
    if (!(wsum > 0.0) || !double_is_finite_bits(wsum)) return 0.0;

    double mean_t = wxsum / wsum;
    double m2 = 0.0;
    for (uint32_t i = 0; i < n; i++) {
        double w = time_span_point_weight(buffer, epsilon, kind, i);
        if (!(w > 0.0) || !double_is_finite_bits(w)) continue;
        double dt = buffer->x[i] - mean_t;
        m2 += w * dt * dt;
    }
    double var = m2 / wsum;
    if (!(var > 0.0) || !double_is_finite_bits(var)) return 0.0;
    return sqrt(12.0 * var);
}

static inline void compute_buffer_effective_spans(buffer_t* buffer, double epsilon) {
    if (!buffer || !buffer->x || buffer->n < 2U) {
        if (buffer) {
            buffer->effSpanUnweighted = 0.0;
            buffer->effSpanAov = 0.0;
            buffer->effSpanIhs = 0.0;
        }
        return;
    }
    double raw_span = buffer->x[buffer->n - 1U] - buffer->x[0];
    if (!(raw_span > 0.0) || !double_is_finite_bits(raw_span)) raw_span = 0.0;

    double span_unw = compute_weighted_time_eff_span(buffer, epsilon, TIME_SPAN_WEIGHT_UNIFORM);
    if (!(span_unw > 0.0)) span_unw = raw_span;

    double span_aov = compute_weighted_time_eff_span(buffer, epsilon, TIME_SPAN_WEIGHT_AOV);
    if (!(span_aov > 0.0)) span_aov = span_unw;

    double span_ihs = compute_weighted_time_eff_span(buffer, epsilon, TIME_SPAN_WEIGHT_IHS);
    if (!(span_ihs > 0.0)) span_ihs = span_aov;

    buffer->effSpanUnweighted = span_unw;
    buffer->effSpanAov = span_aov;
    buffer->effSpanIhs = span_ihs;
}

static inline void preprocess_buffer(buffer_t* buffer, double epsilon, int detrend_degree, norm_type detrend_norm) {
    if (buffer->dy) {
        for (uint32_t i = 0; i < buffer->n; i++) {
            if (isnan(buffer->dy[i]) || !isfinite(buffer->dy[i]) || buffer->dy[i] < 0.0f) {
                buffer->dy[i] = 999.9f;
            }
        }
    }
    detrend_buffer_szego(buffer, epsilon, detrend_degree, detrend_norm);

    double wsum = 0;
    double wsqsum = 0;

    for (uint32_t i = 0; i < buffer->n; i++) {
        float weight = 1.0f / ((buffer->dy[i] * buffer->dy[i]) + (float)epsilon);
        wsum += fabs(weight);
        wsqsum += weight * weight;
    }
    buffer->neff = wsqsum > 0.0 ? ((wsum * wsum) / wsqsum) - 2.0 : 0.0;
    refresh_weighted_signal_buffer(buffer, epsilon);
    compute_buffer_effective_spans(buffer, epsilon);
}

static inline void fits_classify_column(const char* tlabel, int idx, int* col_time, int* col_flux, int* col_fluxerr) {
    if (strcmp(tlabel, "TIME") == 0)
        *col_time = idx;
    else if (strstr(tlabel, "PDCSAP_FLUX_ERR") != NULL || strcmp(tlabel, "SAP_FLUX_ERR") == 0 || strcmp(tlabel, "FLUX_ERR") == 0)
        *col_fluxerr = idx;
    else if (strstr(tlabel, "PDCSAP_FLUX") != NULL || strcmp(tlabel, "SAP_FLUX") == 0 || strcmp(tlabel, "FLUX") == 0)
        *col_flux = idx;
}

static inline void read_fits(const char* in_file, buffer_t* buffer) {
    qfits_table* table = qfits_table_open(in_file, 1);
    if (!table) {
        fprintf(stderr, "Failed to open FITS table in %s\n", in_file);
        buffer->n = 0;
        return;
    }

    if (table->nr <= 0) {
        fprintf(stderr, "Empty FITS table in %s\n", in_file);
        qfits_table_close(table);
        buffer->n = 0;
        return;
    }

    int col_time = -1, col_flux = -1, col_fluxerr = -1;
    for (int i = 0; i < table->nc; i++) {
        fits_classify_column(table->col[i].tlabel, i, &col_time, &col_flux, &col_fluxerr);
    }

    if (col_time < 0 || col_flux < 0 || col_fluxerr < 0) {
        fprintf(stderr, "Failed to find required columns (TIME, FLUX, FLUX_ERR) in %s\n", in_file);
        qfits_table_close(table);
        buffer->n = 0;
        return;
    }

    tfits_type t_type = table->col[col_time].atom_type;
    tfits_type f_type = table->col[col_flux].atom_type;
    tfits_type fe_type = table->col[col_fluxerr].atom_type;
    if ((t_type != TFITS_BIN_TYPE_D && t_type != TFITS_BIN_TYPE_E) || (f_type != TFITS_BIN_TYPE_D && f_type != TFITS_BIN_TYPE_E) ||
        (fe_type != TFITS_BIN_TYPE_D && fe_type != TFITS_BIN_TYPE_E)) {
        fprintf(stderr, "Unsupported FITS column data type in %s (expected float32 or float64)\n", in_file);
        qfits_table_close(table);
        buffer->n = 0;
        return;
    }

    double null_time = 0.0, null_flux = 0.0, null_fluxerr = 0.0;
    void* time_data = qfits_query_column_data(table, col_time, NULL, &null_time);
    void* flux_data = qfits_query_column_data(table, col_flux, NULL, &null_flux);
    void* fluxerr_data = qfits_query_column_data(table, col_fluxerr, NULL, &null_fluxerr);

    if (!time_data || !flux_data || !fluxerr_data) {
        fprintf(stderr, "Failed to read column data from %s\n", in_file);
        free(time_data);
        free(flux_data);
        free(fluxerr_data);
        qfits_table_close(table);
        buffer->n = 0;
        return;
    }

    size_t idx = 0;
    for (int i = 0; i < table->nr && idx < buffer->len; i++) {
        double t = 0.0, f = 0.0, fe = 0.0;

        if (t_type == TFITS_BIN_TYPE_D)
            t = ((double*)time_data)[i];
        else if (t_type == TFITS_BIN_TYPE_E)
            t = ((float*)time_data)[i];

        if (f_type == TFITS_BIN_TYPE_D)
            f = ((double*)flux_data)[i];
        else if (f_type == TFITS_BIN_TYPE_E)
            f = ((float*)flux_data)[i];

        if (fe_type == TFITS_BIN_TYPE_D)
            fe = ((double*)fluxerr_data)[i];
        else if (fe_type == TFITS_BIN_TYPE_E)
            fe = ((float*)fluxerr_data)[i];

        if (isnan(t) || isinf(t) || isnan(f) || isinf(f) || isnan(fe) || isinf(fe)) continue;
        if (t == null_time || f == null_flux || fe == null_fluxerr) continue;

        buffer->x[idx] = t;
        buffer->y[idx] = (float)f;
        buffer->dy[idx] = (float)fe;
        idx++;
    }

    buffer->n = idx;

    free(time_data);
    free(flux_data);
    free(fluxerr_data);
    qfits_table_close(table);
}

static inline void read_dat(const char* in_file, buffer_t* buffer) {
    buffer->n = 0;

    // Open the file
    int fd = open(in_file, O_RDONLY);
    if (fd == -1) {
        perror("Error opening file");
        return;
    }

    // Get the size of the file
    struct stat file_stat;
    if (fstat(fd, &file_stat) == -1) {
        perror("Failed to get file size");
        close(fd);
        return;
    }
    if (file_stat.st_size <= 0) {
        fprintf(stderr, "No data read from file\n");
        close(fd);
        return;
    }
    size_t file_size = (size_t)file_stat.st_size;

    // Advise the kernel about sequential access when the platform exposes it.
#if defined(__linux__) && defined(POSIX_FADV_SEQUENTIAL)
    posix_fadvise(fd, 0, file_size, POSIX_FADV_SEQUENTIAL);
#endif

    // Use existing buffer to avoid reallocation; grow on the cold path if file grew since metadata stat()
    if (!buffer->readBuf || file_size + 1U > buffer->readBufCap) {
        size_t new_cap = round_buffer(file_size + 1U);
        char* grown = (char*)aligned_alloc(64, new_cap);
        if (!grown) {
            fprintf(stderr, "Failed to grow read buffer for %s (%zu bytes)\n", in_file, new_cap);
            close(fd);
            return;
        }
        free(buffer->readBuf);
        buffer->readBuf = grown;
        buffer->readBufCap = new_cap;
    }
    char* dataBuffer = buffer->readBuf;

    // Read the complete file, retrying EINTR and handling short reads
    size_t total_read = 0;
    while (total_read < file_size) {
        ssize_t nread = read(fd, dataBuffer + total_read, file_size - total_read);
        if (nread < 0) {
            if (errno == EINTR) continue;
            perror("Failed to read file");
            close(fd);
            return;
        }
        if (nread == 0) break;
        total_read += (size_t)nread;
    }
    if (total_read == 0) {
        fprintf(stderr, "No data read from file\n");
        close(fd);
        return;
    }

    // Null-terminate the buffer and close the file
    close(fd);
    dataBuffer[total_read] = '\0';

    // Parse the data line-by-line so an optional 3rd column (dy) never crosses into the next row.
    char* it = dataBuffer;
    char* end = dataBuffer + total_read;
    size_t idx = 0;

    while (it < end && idx < buffer->len) {
        // Skip leading whitespace and blank lines
        while (it < end && (*it == ' ' || *it == '\t' || *it == '\r' || *it == '\n')) {
            it++;
        }
        if (it >= end) break;

        // Skip comment lines
        if (*it == '#') {
            while (it < end && *it != '\n') it++;
            continue;
        }

        // Column 1: x (time)
        char* next = NULL;
        double tempX = fast_strtod(it, &next);
        if (next == it || (next < end && *next != ' ' && *next != '\t')) {
            while (it < end && *it != '\n') it++;
            continue;
        }
        it = next;

        // Skip horizontal whitespace before column 2
        while (it < end && (*it == ' ' || *it == '\t')) {
            it++;
        }
        if (it >= end || *it == '\n' || *it == '\r' || *it == '#') {
            while (it < end && *it != '\n') it++;
            continue;
        }

        // Column 2: y (measurement)
        float tempY = fast_strtof(it, &next);
        if (next == it || (next < end && *next != ' ' && *next != '\t' && *next != '\r' && *next != '\n' && *next != '#')) {
            while (it < end && *it != '\n') it++;
            continue;
        }
        it = next;

        // Skip horizontal whitespace before optional column 3
        while (it < end && (*it == ' ' || *it == '\t')) {
            it++;
        }

        // Optional column 3: dy (uncertainty); default to uniform 1.0f when omitted on this line
        float tempDY = 1.0f;
        if (it < end && *it != '\n' && *it != '\r' && *it != '#') {
            float parsedDY = fast_strtof(it, &next);
            if (next > it && (next >= end || *next == ' ' || *next == '\t' || *next == '\r' || *next == '\n' || *next == '#')) {
                tempDY = parsedDY;
                it = next;
            }
        }

        // Discard remaining characters on this line (extra columns / inline comments)
        while (it < end && *it != '\n') {
            it++;
        }
        if (it < end && *it == '\n') {
            it++;
        }

        if (!isfinite(tempX) || !isfinite(tempY)) {
            continue;
        }

        buffer->x[idx] = tempX;
        buffer->y[idx] = tempY;
        buffer->dy[idx] = tempDY;
        idx++;
    }

    buffer->n = idx;
}

static inline void append_peak(buffer_t* buff, const parameters* params, const double freq, const float magnitude, double df) {
    const eval_method_t* method = eval_method_for_params(params);
    peak_t appended = {0};  // peak_t tmp;
    appended.freq = freq;
    appended.p = magnitude;
    const int maxPeaks = params->npeaks;
    const int mode = params->mode;
    int idx = buff->nPeaks;
    if (mode_defers_peak_evaluation(mode)) {
        while (idx > 0 && magnitude > buff->peaks[idx - 1].p) {
            idx--;
        }
        if (buff->nPeaks < maxPeaks) {
            buff->nPeaks++;
        }
        for (int i = buff->nPeaks - 1; i > idx; i--) {
            buff->peaks[i] = buff->peaks[i - 1];
        }
        if (idx < maxPeaks) {
            buff->peaks[idx] = appended;
        }
    } else {
        if (mode_eagerly_refines_peaks(mode)) {
            binsearch_peak(&appended, buff, params, method, df);
        } else {
            evaluate_peak_at_current_frequency(&appended, buff, params, method);
        }
        float rank = eval_peak_rank(method, &appended);
        while (idx > 0 && rank > eval_peak_rank(method, &buff->peaks[idx - 1])) {
            idx--;
        }
        if (buff->nPeaks < maxPeaks) {
            buff->nPeaks++;
        }
        for (int i = buff->nPeaks - 1; i > idx; i--) {
            buff->peaks[i] = buff->peaks[i - 1];
        }
        if (idx < maxPeaks) {
            buff->peaks[idx] = appended;
        }
    }
}

#endif
