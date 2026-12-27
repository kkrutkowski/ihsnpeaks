#ifndef IHSNPEAKS_BLS_H
#define IHSNPEAKS_BLS_H

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef IHSNPEAKS_CONV_KERNELS_ONLY
#    include <fdist.h>

#    include "common.h"
#    include "sort.h"
#endif
#include "conv_scaling.h"
#include "gb.h"
#include "simd.h"

typedef struct {
    float likelihood;
    float stat;
    float amp;
    float width;
    bool valid;
} eval_result_t;

typedef struct {
    double max_dev;
    double best_in_y;
    int best_start;
} bls_width_best_t;

#ifndef IHSNPEAKS_CONV_KERNELS_ONLY
/* Legacy BLS running-sum helpers kept for downstream/lc-qt compatibility. */
typedef struct {
    double y;
    double y2;
} bls_sums_t;

static inline void bls_add_index(const buffer_t* buffer, uint32_t idx, double sign, bls_sums_t* sums) {
    double y = (double)buffer->y[idx];
    sums->y += sign * y;
    sums->y2 += sign * y * y;
}

static inline void bls_add_sorted(const buffer_t* buffer, const uint64_t* sorted, int pos, double sign, bls_sums_t* sums) {
    int n = (int)buffer->n;
    if (pos >= n) pos %= n;
    if (pos < 0) pos = wrapidx(pos, n);
    bls_add_index(buffer, phase_unpack_index(sorted[pos]), sign, sums);
}

static inline double bls_relative_width_at(const parameters* params, int idx) {
    double min_width = params->blsMinRelWidth > 0.0 ? params->blsMinRelWidth : 0.01;
    double max_width = params->blsMaxRelWidth > 0.0 ? params->blsMaxRelWidth : 0.5;
    int count = params->blsWidthCount > 0 ? params->blsWidthCount : 10;
    if (max_width < min_width) {
        double tmp = min_width;
        min_width = max_width;
        max_width = tmp;
    }
    if (count <= 1 || min_width == max_width) return min_width;
    double t = (double)idx / (double)(count - 1);
    return exp(log(min_width) + (log(max_width) - log(min_width)) * t);
}

static inline float bls_float_value(double value) {
    if (!double_is_finite_bits(value) || value <= 0.0) return 0.0f;
    if (value > (double)FLT_MAX) return FLT_MAX;
    return (float)value;
}

static inline void bls_width_bounds(const parameters* params, int n, int* out_w_min, int* out_w_max) {
    double min_rel = params->blsMinRelWidth > 0.0 ? params->blsMinRelWidth : 0.01;
    double max_rel = params->blsMaxRelWidth > 0.0 ? params->blsMaxRelWidth : 0.5;
    if (max_rel < min_rel) {
        double tmp = min_rel;
        min_rel = max_rel;
        max_rel = tmp;
    }
    int w_min = (int)ceil(min_rel * (double)n);
    int w_max = (int)ceil(max_rel * (double)n);
    if (w_min < 1) w_min = 1;
    if (w_min >= n) w_min = n - 1;
    if (w_max < w_min) w_max = w_min;
    if (w_max >= n) w_max = n - 1;
    *out_w_min = w_min;
    *out_w_max = w_max;
}
#endif /* IHSNPEAKS_CONV_KERNELS_ONLY */

/* ========================================================================= */
/* Single-Width BLS Boxcar Max-Deviation Kernels (4 Double-Precision Modes)  */
/* ========================================================================= */

/* Strategy 0: Branch-free circular-extended scalar sliding window. */
static inline bls_width_best_t bls_single_scalar(const double* y_ext, int n, int W, double mean_w) {
    bls_width_best_t best = {.max_dev = -1.0, .best_in_y = 0.0, .best_start = -1};
    double in_y = 0.0;
    for (int j = 0; j < W; ++j) in_y += y_ext[j];
    double d0 = fabs(in_y - mean_w);
    best.max_dev = d0;
    best.best_in_y = in_y;
    best.best_start = 0;

    for (int s = 0; s + 1 < n; ++s) {
        in_y += y_ext[s + W] - y_ext[s];
        double dev = fabs(in_y - mean_w);
        if (dev > best.max_dev) {
            best.max_dev = dev;
            best.best_in_y = in_y;
            best.best_start = s + 1;
        }
    }
    return best;
}

/* Flat SIMD scan of a single width W over precomputed exclusive prefix sum Py[0..n+W]. */
static inline bls_width_best_t bls_scan_prefix_width_flat(const double* Py, int n, int W, double mean_w) {
    bls_width_best_t best = {.max_dev = -1.0, .best_in_y = 0.0, .best_start = -1};
    const DVEC vmean = SET_DVEC(mean_w);
    const int BLOCK = 16 * DVEC_LEN;

    int s = 0;
    while (s + DVEC_LEN <= n) {
        int block_end = s + BLOCK;
        if (block_end > n) block_end = n;
        int vec_end = s + (((block_end - s) / DVEC_LEN) * DVEC_LEN);

        DVEC vmax = SET_DVEC(-1.0);
        for (int j = s; j < vec_end; j += DVEC_LEN) {
            DVEC hi = dvec_loadu(Py + j + W);
            DVEC lo = dvec_loadu(Py + j);
            DVEC dev = dvec_abs((DVEC){.data = (hi.data - lo.data) - vmean.data});
            vmax = dvec_max(vmax, dev);
        }
        double blk_max = dvec_hmax(vmax);
        if (blk_max > best.max_dev) {
            for (int j = s; j < vec_end; ++j) {
                double in_y = Py[j + W] - Py[j];
                double dev = fabs(in_y - mean_w);
                if (dev > best.max_dev) {
                    best.max_dev = dev;
                    best.best_in_y = in_y;
                    best.best_start = j;
                }
            }
        }
        s = vec_end;
    }
    for (; s < n; ++s) {
        double in_y = Py[s + W] - Py[s];
        double dev = fabs(in_y - mean_w);
        if (dev > best.max_dev) {
            best.max_dev = dev;
            best.best_in_y = in_y;
            best.best_start = s;
        }
    }
    return best;
}

/* Strategy 1 (single-width): Vectorized double exclusive prefix sum + SIMD scan. */
static inline bls_width_best_t bls_single_prefix(const double* y_ext, double* Py, int n, int W, double mean_w) {
    dvec_prefix_exclusive(y_ext, Py, n + W - 1);
    return bls_scan_prefix_width_flat(Py, n, W, mean_w);
}

/* Strategy 2 (single-width): Direct intra-register SIMD scan recurrence. */
static inline bls_width_best_t bls_single_intrareg(const double* y_ext, int n, int W, double mean_w) {
    bls_width_best_t best = {.max_dev = -1.0, .best_in_y = 0.0, .best_start = -1};
    double sum0 = 0.0;
    for (int j = 0; j < W; ++j) sum0 += y_ext[j];
    best.max_dev = fabs(sum0 - mean_w);
    best.best_in_y = sum0;
    best.best_start = 0;

    DVEC carry = SET_DVEC(sum0);
    const DVEC vmean = SET_DVEC(mean_w);
    const int m = n - 1;
    int s = 0;

    for (; s + DVEC_LEN <= m; s += DVEC_LEN) {
        DVEC va = dvec_loadu(y_ext + s + W);
        DVEC vs = dvec_loadu(y_ext + s);
        DVEC v = dvec_scan_inclusive((DVEC){.data = va.data - vs.data});
        DVEC in_y = {.data = v.data + carry.data};
        DVEC dev = dvec_abs((DVEC){.data = in_y.data - vmean.data});
        double vmax = dvec_hmax(dev);
        if (vmax > best.max_dev) {
            for (int k = 0; k < DVEC_LEN; ++k) {
                if (dev.values[k] > best.max_dev) {
                    best.max_dev = dev.values[k];
                    best.best_in_y = in_y.values[k];
                    best.best_start = s + 1 + k;
                }
            }
        }
        carry.data = carry.data + dvec_broadcast_last(v).data;
    }

    double sc = carry.values[0];
    for (; s < m; ++s) {
        sc += y_ext[s + W] - y_ext[s];
        double dev = fabs(sc - mean_w);
        if (dev > best.max_dev) {
            best.max_dev = dev;
            best.best_in_y = sc;
            best.best_start = s + 1;
        }
    }
    return best;
}

/* Strategy 3 (single-width): Chunked V-lane recurrence with V x V transpose. */
static inline bls_width_best_t bls_single_chunked(const double* y_ext, int n, int W, double mean_w) {
    const int V = DVEC_LEN;
    const int m = n - 1;
    const int C = m / V;
    if (C < 2 * V) {
        return bls_single_intrareg(y_ext, n, W, mean_w);
    }

    bls_width_best_t best = {.max_dev = -1.0, .best_in_y = 0.0, .best_start = -1};
    DVEC carry;
    double s0 = 0.0;
    for (int j = 0; j < W; ++j) s0 += y_ext[j];
    carry.values[0] = s0;
    best.max_dev = fabs(s0 - mean_w);
    best.best_in_y = s0;
    best.best_start = 0;

    for (int c = 1; c < V; ++c) {
        int base = c * C;
        double sc = 0.0;
        for (int j = 0; j < W; ++j) sc += y_ext[base + j];
        carry.values[c] = sc;
    }

    const DVEC vmean = SET_DVEC(mean_w);
    int k = 0;
    for (; k + V <= C; k += V) {
        DVEC diff_rows[DVEC_LEN];
        for (int c = 0; c < V; ++c) {
            int idx = (c * C) + k;
            DVEC va = dvec_loadu(y_ext + idx + W);
            DVEC vs = dvec_loadu(y_ext + idx);
            diff_rows[c].data = va.data - vs.data;
        }
        dvec_transpose_vxv(diff_rows);
        for (int t = 0; t < V; ++t) {
            carry.data = carry.data + diff_rows[t].data;
            DVEC dev = dvec_abs((DVEC){.data = carry.data - vmean.data});
            double vmax = dvec_hmax(dev);
            if (vmax > best.max_dev) {
                for (int c = 0; c < V; ++c) {
                    if (dev.values[c] > best.max_dev) {
                        best.max_dev = dev.values[c];
                        best.best_in_y = carry.values[c];
                        best.best_start = (c * C) + k + t + 1;
                    }
                }
            }
        }
    }
    for (; k < C; ++k) {
        for (int c = 0; c < V; ++c) {
            int idx = (c * C) + k;
            carry.values[c] += y_ext[idx + W] - y_ext[idx];
            double dev = fabs(carry.values[c] - mean_w);
            if (dev > best.max_dev) {
                best.max_dev = dev;
                best.best_in_y = carry.values[c];
                best.best_start = idx + 1;
            }
        }
    }
    double tail_sum = carry.values[V - 1];
    for (int j = V * C; j < m; ++j) {
        tail_sum += y_ext[j + W] - y_ext[j];
        double dev = fabs(tail_sum - mean_w);
        if (dev > best.max_dev) {
            best.max_dev = dev;
            best.best_in_y = tail_sum;
            best.best_start = j + 1;
        }
    }
    return best;
}

static inline bls_width_best_t bls_run_single_width(const double* y_ext, double* Py, int n, int W, double mean_w, conv_strat_t strat) {
    switch (strat) {
        case CONV_STRAT_PREFIX:
            return bls_single_prefix(y_ext, Py, n, W, mean_w);
        case CONV_STRAT_INTRAREG:
            return bls_single_intrareg(y_ext, n, W, mean_w);
        case CONV_STRAT_CHUNKED:
            return bls_single_chunked(y_ext, n, W, mean_w);
        case CONV_STRAT_SCALAR:
        default:
            return bls_single_scalar(y_ext, n, W, mean_w);
    }
}

/* ========================================================================= */
/* Multi-Width BLS Prefix-Sum Scanners (Flat vs Cache-Tiled 4-Width)         */
/* ========================================================================= */

typedef struct {
    double best_score;
    double best_in_y;
    int best_start;
    int best_width;
} bls_overall_best_t;

static inline void bls_update_overall(bls_overall_best_t* ov, const bls_width_best_t* wb, int width, int n, double total_y) {
    if (wb->best_start < 0 || !(wb->max_dev >= 0.0)) return;
    double denom = (double)width * (double)(n - width);
    if (!(denom > 0.0)) return;
    double explained = (wb->max_dev * wb->max_dev) * ((double)n / denom);
    if (double_is_finite_bits(explained) && explained > ov->best_score) {
        ov->best_score = explained;
        ov->best_in_y = wb->best_in_y;
        ov->best_start = wb->best_start;
        ov->best_width = width;
    }
    (void)total_y;
}

/* Multi-width Strategy 0: Flat prefix scan width-by-width. */
static inline bls_overall_best_t bls_multi_scan_flat(const double* Py, int n, const int* widths, int num_widths, double total_y) {
    bls_overall_best_t ov = {.best_score = -1.0, .best_in_y = 0.0, .best_start = -1, .best_width = 0};
    const double mean_y = total_y / (double)n;
    for (int wi = 0; wi < num_widths; ++wi) {
        int W = widths[wi];
        bls_width_best_t wb = bls_scan_prefix_width_flat(Py, n, W, mean_y * (double)W);
        bls_update_overall(&ov, &wb, W, n, total_y);
    }
    return ov;
}

/* Multi-width Strategy 1: Cache-tiled 4-width SIMD scan sharing Py[s] loads. */
static inline bls_overall_best_t bls_multi_scan_tiled(const double* Py, int n, const int* widths, int num_widths, double total_y) {
    bls_overall_best_t ov = {.best_score = -1.0, .best_in_y = 0.0, .best_start = -1, .best_width = 0};
    const double mean_y = total_y / (double)n;
    const int TILE = 512;

    int wi = 0;
    for (; wi + 4 <= num_widths; wi += 4) {
        const int w0 = widths[wi + 0];
        const int w1 = widths[wi + 1];
        const int w2 = widths[wi + 2];
        const int w3 = widths[wi + 3];
        const double m0 = mean_y * (double)w0;
        const double m1 = mean_y * (double)w1;
        const double m2 = mean_y * (double)w2;
        const double m3 = mean_y * (double)w3;
        const DVEC vm0 = SET_DVEC(m0);
        const DVEC vm1 = SET_DVEC(m1);
        const DVEC vm2 = SET_DVEC(m2);
        const DVEC vm3 = SET_DVEC(m3);

        bls_width_best_t b0 = {.max_dev = -1.0, .best_in_y = 0.0, .best_start = -1};
        bls_width_best_t b1 = {.max_dev = -1.0, .best_in_y = 0.0, .best_start = -1};
        bls_width_best_t b2 = {.max_dev = -1.0, .best_in_y = 0.0, .best_start = -1};
        bls_width_best_t b3 = {.max_dev = -1.0, .best_in_y = 0.0, .best_start = -1};

        for (int t0 = 0; t0 < n; t0 += TILE) {
            int t_end = t0 + TILE;
            if (t_end > n) t_end = n;
            int vec_end = t0 + (((t_end - t0) / DVEC_LEN) * DVEC_LEN);

            DVEC mx0 = SET_DVEC(-1.0);
            DVEC mx1 = SET_DVEC(-1.0);
            DVEC mx2 = SET_DVEC(-1.0);
            DVEC mx3 = SET_DVEC(-1.0);

            for (int s = t0; s < vec_end; s += DVEC_LEN) {
                DVEC lo = dvec_loadu(Py + s);
                DVEC d0 = dvec_abs((DVEC){.data = (dvec_loadu(Py + s + w0).data - lo.data) - vm0.data});
                DVEC d1 = dvec_abs((DVEC){.data = (dvec_loadu(Py + s + w1).data - lo.data) - vm1.data});
                DVEC d2 = dvec_abs((DVEC){.data = (dvec_loadu(Py + s + w2).data - lo.data) - vm2.data});
                DVEC d3 = dvec_abs((DVEC){.data = (dvec_loadu(Py + s + w3).data - lo.data) - vm3.data});
                mx0 = dvec_max(mx0, d0);
                mx1 = dvec_max(mx1, d1);
                mx2 = dvec_max(mx2, d2);
                mx3 = dvec_max(mx3, d3);
            }

            if (dvec_hmax(mx0) > b0.max_dev) {
                for (int s = t0; s < vec_end; ++s) {
                    double in_y = Py[s + w0] - Py[s];
                    double dev = fabs(in_y - m0);
                    if (dev > b0.max_dev) {
                        b0.max_dev = dev;
                        b0.best_in_y = in_y;
                        b0.best_start = s;
                    }
                }
            }
            if (dvec_hmax(mx1) > b1.max_dev) {
                for (int s = t0; s < vec_end; ++s) {
                    double in_y = Py[s + w1] - Py[s];
                    double dev = fabs(in_y - m1);
                    if (dev > b1.max_dev) {
                        b1.max_dev = dev;
                        b1.best_in_y = in_y;
                        b1.best_start = s;
                    }
                }
            }
            if (dvec_hmax(mx2) > b2.max_dev) {
                for (int s = t0; s < vec_end; ++s) {
                    double in_y = Py[s + w2] - Py[s];
                    double dev = fabs(in_y - m2);
                    if (dev > b2.max_dev) {
                        b2.max_dev = dev;
                        b2.best_in_y = in_y;
                        b2.best_start = s;
                    }
                }
            }
            if (dvec_hmax(mx3) > b3.max_dev) {
                for (int s = t0; s < vec_end; ++s) {
                    double in_y = Py[s + w3] - Py[s];
                    double dev = fabs(in_y - m3);
                    if (dev > b3.max_dev) {
                        b3.max_dev = dev;
                        b3.best_in_y = in_y;
                        b3.best_start = s;
                    }
                }
            }

            for (int s = vec_end; s < t_end; ++s) {
                double in0 = Py[s + w0] - Py[s];
                double d0 = fabs(in0 - m0);
                if (d0 > b0.max_dev) {
                    b0.max_dev = d0;
                    b0.best_in_y = in0;
                    b0.best_start = s;
                }
                double in1 = Py[s + w1] - Py[s];
                double d1 = fabs(in1 - m1);
                if (d1 > b1.max_dev) {
                    b1.max_dev = d1;
                    b1.best_in_y = in1;
                    b1.best_start = s;
                }
                double in2 = Py[s + w2] - Py[s];
                double d2 = fabs(in2 - m2);
                if (d2 > b2.max_dev) {
                    b2.max_dev = d2;
                    b2.best_in_y = in2;
                    b2.best_start = s;
                }
                double in3 = Py[s + w3] - Py[s];
                double d3 = fabs(in3 - m3);
                if (d3 > b3.max_dev) {
                    b3.max_dev = d3;
                    b3.best_in_y = in3;
                    b3.best_start = s;
                }
            }
        }

        bls_update_overall(&ov, &b0, w0, n, total_y);
        bls_update_overall(&ov, &b1, w1, n, total_y);
        bls_update_overall(&ov, &b2, w2, n, total_y);
        bls_update_overall(&ov, &b3, w3, n, total_y);
    }

    for (; wi < num_widths; ++wi) {
        int W = widths[wi];
        bls_width_best_t wb = bls_scan_prefix_width_flat(Py, n, W, mean_y * (double)W);
        bls_update_overall(&ov, &wb, W, n, total_y);
    }
    return ov;
}

#ifndef IHSNPEAKS_CONV_KERNELS_ONLY
/* ========================================================================= */
/* Main BLS Evaluation Entry Point                                           */
/* ========================================================================= */

static inline eval_result_t get_bls_result(buffer_t* buffer, const parameters* params, double freq, bool prewhiten) {
    eval_result_t result = {0};
    if (!buffer || !params || !buffer->buf || !buffer->buf[0] || !buffer->buf[1] || buffer->n <= 2U) return result;

    const int n = (int)buffer->n;
    int w_min = 1;
    int w_max = n - 1;
    bls_width_bounds(params, n, &w_min, &w_max);

    const sort_mode_t resolved_sort = sort_resolve_bls(params->sortMode, buffer->n, w_min);

    uint64_t* input = (uint64_t*)buffer->buf[0];
    uint64_t* sorted = (uint64_t*)buffer->buf[1];
    double total_y = 0.0;
    double total_y2 = 0.0;
    for (int i = 0; i < n; ++i) {
        uint16_t key = phase_key_for_mode(buffer->x[i] * freq, resolved_sort);
        input[i] = phase_pack_index(key, (uint32_t)i);
        double yv = (double)buffer->y[i];
        total_y += yv;
        total_y2 += yv * yv;
    }

    double ref_sse = total_y2 - ((total_y * total_y) / (double)n);
    if (!(ref_sse > 0.0) || !double_is_finite_bits(ref_sse)) return result;

    phase_sort64(input, buffer->n, sorted, resolved_sort, buffer->rhAux, buffer->rhAuxCap);

    /* Build width list: dense bls[a,b,0] (all integer widths w_min..w_max) or deduplicated log-spaced widths. */
    int stack_widths[256];
    int* widths = stack_widths;
    int* owned_widths = NULL;
    int num_widths = 0;

    if (params->blsWidthCount == 0) {
        int needed = (w_max - w_min) + 1;
        if (needed > (int)(sizeof(stack_widths) / sizeof(stack_widths[0]))) {
            owned_widths = (int*)malloc((size_t)needed * sizeof(int));
            if (!owned_widths) return result;
            widths = owned_widths;
        }
        for (int w = w_min; w <= w_max; ++w) {
            widths[num_widths++] = w;
        }
    } else {
        int req = params->blsWidthCount > 0 ? params->blsWidthCount : 10;
        if (req > (int)(sizeof(stack_widths) / sizeof(stack_widths[0]))) {
            owned_widths = (int*)malloc((size_t)req * sizeof(int));
            if (!owned_widths) return result;
            widths = owned_widths;
        }
        int prev_w = -1;
        for (int wi = 0; wi < req; ++wi) {
            double rel_width = bls_relative_width_at(params, wi);
            if (!(rel_width > 0.0) || !double_is_finite_bits(rel_width)) continue;
            int w = (int)ceil(rel_width * (double)n);
            if (w < 1) w = 1;
            if (w >= n) w = n - 1;
            if (w != prev_w) {
                widths[num_widths++] = w;
                prev_w = w;
            }
        }
    }

    if (num_widths <= 0) {
        free(owned_widths);
        return result;
    }

    const int max_w = widths[num_widths - 1];
    bls_overall_best_t best = {.best_score = -1.0, .best_in_y = 0.0, .best_start = -1, .best_width = 0};

    /* Fast vectorized path when circular-extended scratch buffers are available. */
    if (buffer->buf[2] && buffer->gbBufElems >= (size_t)(n + max_w + 8)) {
        double* y_ext = (double*)buffer->buf[0];
        double* Py = (double*)buffer->buf[2];
        for (int i = 0; i < n; ++i) {
            y_ext[i] = (double)buffer->y[phase_unpack_index(sorted[i])];
        }
        memcpy(y_ext + n, y_ext, (size_t)max_w * sizeof(double));

        const int bucket = conv_n_bucket(n);
        const conv_scaling_t* sc = conv_get_scaling();
        if (num_widths == 1) {
            int W = widths[0];
            double mean_w = (total_y / (double)n) * (double)W;
            bls_width_best_t wb = bls_run_single_width(y_ext, Py, n, W, mean_w, (conv_strat_t)sc->bls_single_strat[bucket]);
            bls_update_overall(&best, &wb, W, n, total_y);
        } else {
            dvec_prefix_exclusive(y_ext, Py, n + max_w - 1);
            if (sc->bls_multi_strat[bucket] == BLS_MULTI_PREFIX_TILED) {
                best = bls_multi_scan_tiled(Py, n, widths, num_widths, total_y);
            } else {
                best = bls_multi_scan_flat(Py, n, widths, num_widths, total_y);
            }
        }
    } else {
        /* Legacy n-sized buffer fallback (in-bounds scalar sliding window). */
        const double mean_y = total_y / (double)n;
        for (int wi = 0; wi < num_widths; ++wi) {
            int W = widths[wi];
            double mean_w = mean_y * (double)W;
            double in_y = 0.0;
            for (int j = 0; j < W; ++j) {
                in_y += (double)buffer->y[phase_unpack_index(sorted[j])];
            }
            bls_width_best_t wb = {.max_dev = fabs(in_y - mean_w), .best_in_y = in_y, .best_start = 0};
            for (int s = 0; s + 1 < n; ++s) {
                int add_pos = s + W;
                if (add_pos >= n) add_pos -= n;
                in_y += (double)buffer->y[phase_unpack_index(sorted[add_pos])] - (double)buffer->y[phase_unpack_index(sorted[s])];
                double dev = fabs(in_y - mean_w);
                if (dev > wb.max_dev) {
                    wb.max_dev = dev;
                    wb.best_in_y = in_y;
                    wb.best_start = s + 1;
                }
            }
            bls_update_overall(&best, &wb, W, n, total_y);
        }
    }

    free(owned_widths);

    if (best.best_start < 0 || !(best.best_score >= 0.0)) return result;

    double best_r2 = best.best_score / ref_sse;
    if (best_r2 < 0.0) best_r2 = 0.0;
    if (best_r2 > 1.0 - 1.0e-15) best_r2 = 1.0 - 1.0e-15;

    int out_count = n - best.best_width;
    double best_in_level = best.best_in_y / (double)best.best_width;
    double best_out_level = (total_y - best.best_in_y) / (double)out_count;
    double best_amp = fabs(best_in_level - best_out_level);

    double best_nll = lnFAP(2, 1, best_r2, n);
    float likelihood = bls_float_value(best_nll);
    if (!float_is_finite_bits(likelihood) || likelihood <= 0.0f) return result;

    if (prewhiten) {
        for (int i = 0; i < n; ++i) {
            buffer->y[i] -= (float)best_out_level;
        }
        double delta = best_in_level - best_out_level;
        for (int j = 0; j < best.best_width; ++j) {
            int pos = best.best_start + j;
            if (pos >= n) pos %= n;
            uint32_t idx = phase_unpack_index(sorted[pos]);
            buffer->y[idx] -= (float)delta;
        }
    }

    result.likelihood = likelihood;
    result.stat = bls_float_value(best_r2);
    result.amp = bls_float_value(best_amp);
    result.width = bls_float_value((double)best.best_width / (double)n);
    result.valid = true;
    return result;
}
#endif /* IHSNPEAKS_CONV_KERNELS_ONLY */

/* ========================================================================= */
/* Runtime & Build-Time Calibration for BLS Single-Width & Multi-Width       */
/* ========================================================================= */

static inline int bls_calibrate_runtime(conv_scaling_t* out, int level) {
    if (!out) return -1;
    const int rounds = (level <= 0) ? 3 : ((level == 1) ? 5 : 9);
    const int max_n = CONV_BUCKET_CALIB_N[CONV_N_BUCKETS - 1];
    const size_t scratch_elems = gb_scratch_elems((size_t)max_n);
    const size_t alloc_bytes = ((scratch_elems * sizeof(double)) + 63U) & ~((size_t)63U);

    double* y_ext = (double*)aligned_alloc(64, alloc_bytes);
    double* Py = (double*)aligned_alloc(64, alloc_bytes);
    if (!y_ext || !Py) {
        free(y_ext);
        free(Py);
        return -1;
    }

    for (int i = 0; i < max_n; ++i) {
        y_ext[i] = sin((double)i * 0.029) + 0.25 * cos((double)i * 0.17);
        if ((i % 97) < 5) y_ext[i] -= 1.5; /* synthetic transit dip */
    }

    double single_samples[CONV_STRAT_COUNT][16];
    double multi_samples[BLS_MULTI_STRAT_COUNT][16];
    volatile double sink = 0.0;

    for (int b = 0; b < CONV_N_BUCKETS; ++b) {
        int n = CONV_BUCKET_CALIB_N[b];
        int w_single = (int)ceil(0.05 * (double)n);
        if (w_single < 1) w_single = 1;
        if (w_single >= n) w_single = n - 1;

        int widths[12];
        int num_widths = 0;
        int prev_w = -1;
        for (int k = 0; k < 12; ++k) {
            double t = (double)k / 11.0;
            double rel = exp(log(0.01) + (log(0.5) - log(0.01)) * t);
            int w = (int)ceil(rel * (double)n);
            if (w < 1) w = 1;
            if (w >= n) w = n - 1;
            if (w != prev_w) {
                widths[num_widths++] = w;
                prev_w = w;
            }
        }
        int max_w = widths[num_widths - 1];
        memcpy(y_ext + n, y_ext, (size_t)max_w * sizeof(double));

        double total_y = 0.0;
        for (int i = 0; i < n; ++i) total_y += y_ext[i];
        double mean_w = (total_y / (double)n) * (double)w_single;

        /* 1. Single-width BLS (K = 1) accuracy check & interleaved benchmark */
        bls_width_best_t ref1 = bls_single_scalar(y_ext, n, w_single, mean_w);
        bool valid_s[CONV_STRAT_COUNT] = {true, true, true, true};
        for (int s = 1; s < CONV_STRAT_COUNT; ++s) {
            bls_width_best_t got = bls_run_single_width(y_ext, Py, n, w_single, mean_w, (conv_strat_t)s);
            double tol = 1e-9 * (fabs(ref1.max_dev) + 1.0);
            if (!double_is_finite_bits(got.max_dev) || fabs(got.max_dev - ref1.max_dev) > tol) {
                valid_s[s] = false;
            }
        }

        int iters1 = (n <= 256) ? 400 : ((n <= 2048) ? 120 : ((n <= 16384) ? 32 : 10));
        if (level <= 0 && iters1 > 20) iters1 /= 2;
        for (int rnd = 0; rnd < rounds; ++rnd) {
            for (int k = 0; k < CONV_STRAT_COUNT; ++k) {
                int s = (k + rnd) % CONV_STRAT_COUNT;
                if (!valid_s[s]) {
                    single_samples[s][rnd] = 1e30;
                    continue;
                }
                double t0 = gb_cal_now_sec();
                double acc = 0.0;
                for (int it = 0; it < iters1; ++it) {
                    bls_width_best_t wb = bls_run_single_width(y_ext, Py, n, w_single, mean_w, (conv_strat_t)s);
                    acc += wb.max_dev;
                }
                single_samples[s][rnd] = (gb_cal_now_sec() - t0) / (double)iters1;
                sink += acc;
            }
        }

        int best_s1 = CONV_STRAT_SCALAR;
        double best_t1 = 1e30;
        for (int s = 0; s < CONV_STRAT_COUNT; ++s) {
            if (!valid_s[s]) continue;
            double med = gb_cal_median(single_samples[s], rounds);
            if (med < best_t1) {
                best_t1 = med;
                best_s1 = s;
            }
        }
        out->bls_single_strat[b] = (uint8_t)best_s1;

        /* 2. Multi-width BLS (K = 12) accuracy check & interleaved benchmark */
        dvec_prefix_exclusive(y_ext, Py, n + max_w - 1);
        bls_overall_best_t refm = bls_multi_scan_flat(Py, n, widths, num_widths, total_y);
        bls_overall_best_t gotm = bls_multi_scan_tiled(Py, n, widths, num_widths, total_y);
        double tolm = 1e-9 * (fabs(refm.best_score) + 1.0);
        bool tiled_ok = double_is_finite_bits(gotm.best_score) && fabs(gotm.best_score - refm.best_score) <= tolm;

        int itersm = (n <= 256) ? 120 : ((n <= 2048) ? 40 : ((n <= 16384) ? 12 : 4));
        if (level <= 0 && itersm > 12) itersm /= 2;
        for (int rnd = 0; rnd < rounds; ++rnd) {
            for (int k = 0; k < BLS_MULTI_STRAT_COUNT; ++k) {
                int s = (k + rnd) % BLS_MULTI_STRAT_COUNT;
                if (s == BLS_MULTI_PREFIX_TILED && !tiled_ok) {
                    multi_samples[s][rnd] = 1e30;
                    continue;
                }
                double t0 = gb_cal_now_sec();
                double acc = 0.0;
                for (int it = 0; it < itersm; ++it) {
                    bls_overall_best_t ov = (s == BLS_MULTI_PREFIX_TILED) ? bls_multi_scan_tiled(Py, n, widths, num_widths, total_y)
                                                                          : bls_multi_scan_flat(Py, n, widths, num_widths, total_y);
                    acc += ov.best_score;
                }
                multi_samples[s][rnd] = (gb_cal_now_sec() - t0) / (double)itersm;
                sink += acc;
            }
        }
        double med_flat = gb_cal_median(multi_samples[BLS_MULTI_PREFIX_FLAT], rounds);
        double med_tiled = tiled_ok ? gb_cal_median(multi_samples[BLS_MULTI_PREFIX_TILED], rounds) : 1e30;
        out->bls_multi_strat[b] = (med_tiled < med_flat) ? BLS_MULTI_PREFIX_TILED : BLS_MULTI_PREFIX_FLAT;
    }

    (void)sink;
    out->valid = 1U;
    free(y_ext);
    free(Py);
    return 0;
}

static inline int conv_calibrate_runtime(conv_scaling_t* out, int level) {
    if (!out) return -1;
    *out = *conv_get_scaling();
    int rc_gb = gb_calibrate_runtime(out, level);
    int rc_bls = bls_calibrate_runtime(out, level);
    return (rc_gb == 0 && rc_bls == 0) ? 0 : -1;
}

#endif /* IHSNPEAKS_BLS_H */
