#ifndef IHSNPEAKS_SORT_H
#define IHSNPEAKS_SORT_H

#include <math.h>
#include <stddef.h>
#include <stdint.h>

#include "common.h"
#include "csort.h"
#include "rhsort.h"

/*
 * Choose the coarsest counting sort bit width b in {6..10} whose bin width
 * 2^-b does not exceed sigma / 4, or full 16-bit rhsort if even 10-bit
 * counting sort (bin width 1/1024) is too coarse.
 */
static inline sort_mode_t sort_select_for_sigma(double sigma) {
    if (!(sigma > 0.0) || !double_is_finite_bits(sigma)) return SORT_MODE_RHSORT_16;
    const double max_bin = 0.25 * sigma;
    if ((1.0 / 64.0) <= max_bin) return SORT_MODE_CSORT_6;
    if ((1.0 / 128.0) <= max_bin) return SORT_MODE_CSORT_7;
    if ((1.0 / 256.0) <= max_bin) return SORT_MODE_CSORT_8;
    if ((1.0 / 512.0) <= max_bin) return SORT_MODE_CSORT_9;
    if ((1.0 / 1024.0) <= max_bin) return SORT_MODE_CSORT_10;
    return SORT_MODE_RHSORT_16;
}

/*
 * Auto-select sort mode for 4-pass Gaussian blur (GBLS / GBAW).
 * Variance of one discrete boxcar of width L = 2r + 1 is (L^2 - 1) / (12 N^2);
 * 4 passes yield variance (L^2 - 1) / (3 N^2), sigma = sqrt((L^2 - 1) / 3) / N.
 */
static inline sort_mode_t sort_resolve_gb(sort_mode_t requested, uint32_t n, int r) {
    if (requested != SORT_MODE_AUTO) return requested;
    if (n == 0U) return SORT_MODE_CSORT_10;
    double L = (2.0 * (double)r) + 1.0;
    double var = ((L * L) - 1.0) / 3.0;
    if (!(var > 0.0)) return SORT_MODE_RHSORT_16;
    double sigma = sqrt(var) / (double)n;
    return sort_select_for_sigma(sigma);
}

/*
 * Auto-select sort mode for Box Least Squares (BLS) based on the narrowest
 * boxcar width W_min (in samples out of N).
 * Uniform boxcar of relative width w = W_min / N has sigma = w / sqrt(12).
 */
static inline sort_mode_t sort_resolve_bls(sort_mode_t requested, uint32_t n, int min_width) {
    if (requested != SORT_MODE_AUTO) return requested;
    if (n == 0U) return SORT_MODE_RHSORT_16;
    if (min_width < 1) min_width = 1;
    double sigma = ((double)min_width / (double)n) / sqrt(12.0);
    return sort_select_for_sigma(sigma);
}

static inline unsigned sort_mode_bits(sort_mode_t resolved) {
    switch (resolved) {
        case SORT_MODE_CSORT_6:
            return 6U;
        case SORT_MODE_CSORT_7:
            return 7U;
        case SORT_MODE_CSORT_8:
            return 8U;
        case SORT_MODE_CSORT_9:
            return 9U;
        case SORT_MODE_CSORT_10:
            return 10U;
        case SORT_MODE_RHSORT_16:
        default:
            return 16U;
    }
}

static inline uint16_t phase_key_for_mode(double phase, sort_mode_t resolved) {
    switch (resolved) {
        case SORT_MODE_CSORT_6:
            return phase_key_bits(phase, 6U);
        case SORT_MODE_CSORT_7:
            return phase_key_bits(phase, 7U);
        case SORT_MODE_CSORT_8:
            return phase_key_bits(phase, 8U);
        case SORT_MODE_CSORT_9:
            return phase_key_bits(phase, 9U);
        case SORT_MODE_CSORT_10:
            return phase_key_10(phase);
        case SORT_MODE_RHSORT_16:
        default:
            return phase_key_16(phase);
    }
}

static inline void phase_sort64(const uint64_t* in, size_t n, uint64_t* out, sort_mode_t resolved, uint64_t* rh_aux, size_t rh_aux_cap) {
    switch (resolved) {
        case SORT_MODE_CSORT_6:
            csort64_fixed(in, n, out, 64U);
            return;
        case SORT_MODE_CSORT_7:
            csort64_fixed(in, n, out, 128U);
            return;
        case SORT_MODE_CSORT_8:
            csort64_fixed(in, n, out, 256U);
            return;
        case SORT_MODE_CSORT_9:
            csort64_fixed(in, n, out, 512U);
            return;
        case SORT_MODE_CSORT_10:
            csort64_fixed(in, n, out, 1024U);
            return;
        case SORT_MODE_RHSORT_16:
        default:
            rhsort64_16(in, n, out, rh_aux, rh_aux_cap);
            return;
    }
}

#endif /* IHSNPEAKS_SORT_H */
