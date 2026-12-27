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
    double in_y = gb_sum_dvec(y_ext, W);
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
    double sum0 = gb_sum_dvec(y_ext, W);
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
    double s0 = gb_sum_dvec(y_ext, W);
    carry.values[0] = s0;
    best.max_dev = fabs(s0 - mean_w);
    best.best_in_y = s0;
    best.best_start = 0;

    for (int c = 1; c < V; ++c) {
        carry.values[c] = gb_sum_dvec(y_ext + (c * C), W);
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

/* ========================================================================= */
/* Centered Prefix Sum & Branchless Two-Stage / Dense Shift-Register BLS     */
/* ========================================================================= */

/*
 * Fused packed-kvpair -> centered double exclusive prefix sum with circular
 * wrap extension Py[0 .. n + ext_len]. Eliminates the intermediate y_ext buffer
 * and circular memcpy (~2.4x less memory traffic under SMT).
 */
static inline void bls_unpack_centered_prefix(const uint64_t* restrict sorted, double* restrict Py, int n, int ext_len, double mean_y) {
    Py[0] = 0.0;
    const DVEC vmean = SET_DVEC(mean_y);
    DVEC carry = SET_DVEC(0.0);
    int i = 0;

#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__)) && defined(__BYTE_ORDER__) && \
    (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
    const __m512i vperm16 = _mm512_setr_epi32(1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
    __m512d vm512, vc512;
    memcpy(&vm512, &vmean.data, sizeof(vm512));
    vc512 = _mm512_setzero_pd();
    for (; i + 16 <= n; i += 16) {
        __m512 a = _mm512_loadu_ps((const float*)(sorted + i));
        __m512 b = _mm512_loadu_ps((const float*)(sorted + i + 8));
        __m512 yf = _mm512_permutex2var_ps(a, vperm16, b);

        __m512d d0m = _mm512_sub_pd(_mm512_cvtps_pd(_mm512_castps512_ps256(yf)), vm512);
        DVEC d0;
        memcpy(&d0.data, &d0m, sizeof(d0m));
        DVEC s0 = dvec_scan_inclusive(d0);
        __m512d s0m;
        memcpy(&s0m, &s0.data, sizeof(s0m));
        _mm512_storeu_pd(Py + i + 1, _mm512_add_pd(s0m, vc512));
        vc512 = _mm512_add_pd(vc512, _mm512_permutexvar_pd(_mm512_set1_epi64(7), s0m));

        __m512d d1m = _mm512_sub_pd(_mm512_cvtps_pd(_mm512_extractf32x8_ps(yf, 1)), vm512);
        DVEC d1;
        memcpy(&d1.data, &d1m, sizeof(d1m));
        DVEC s1 = dvec_scan_inclusive(d1);
        __m512d s1m;
        memcpy(&s1m, &s1.data, sizeof(s1m));
        _mm512_storeu_pd(Py + i + 9, _mm512_add_pd(s1m, vc512));
        vc512 = _mm512_add_pd(vc512, _mm512_permutexvar_pd(_mm512_set1_epi64(7), s1m));
    }
    memcpy(&carry.data, &vc512, sizeof(vc512));
#endif
    for (; i + DVEC_LEN <= n; i += DVEC_LEN) {
        DVEC yd = kv_load_val_dvec(sorted + i);
        DVEC s = dvec_scan_inclusive((DVEC){.data = yd.data - vmean.data});
        dvec_storeu(Py + i + 1, (DVEC){.data = s.data + carry.data});
        carry.data = carry.data + dvec_broadcast_last(s).data;
    }

    double sc = carry.values[0];
    for (; i < n; ++i) {
        uint32_t u = (uint32_t)(sorted[i] >> 32U);
        float fv;
        memcpy(&fv, &u, sizeof(fv));
        sc += (double)fv - mean_y;
        Py[i + 1] = sc;
    }

    /* Circular wrap extension: Py[n + k] = Py[n] + Py[k] for k = 1 .. ext_len.
     * SIMD loop runs strictly while k + DVEC_LEN <= n (no self-overlap); scalar
     * tail handles remaining entries including tiny n < ext_len wrap-around. */
    const int vec_lim = (ext_len < n) ? ext_len : n;
    const DVEC base = SET_DVEC(sc);
    int k = 1;
    for (; k + DVEC_LEN <= vec_lim + 1; k += DVEC_LEN) {
        DVEC v = dvec_loadu(Py + k);
        dvec_storeu(Py + n + k, (DVEC){.data = base.data + v.data});
    }
    for (; k <= ext_len; ++k) {
        Py[n + k] = sc + Py[k];
    }
}

/* Build centered prefix sum Py[0 .. n + ext_len] from an existing double array y_in[0..n-1]. */
static inline void bls_build_centered_prefix_from_double(const double* restrict y_in, double* restrict Py, int n, int ext_len, double mean_y) {
    Py[0] = 0.0;
    const DVEC vmean = SET_DVEC(mean_y);
    DVEC carry = SET_DVEC(0.0);
    int i = 0;
    for (; i + DVEC_LEN <= n; i += DVEC_LEN) {
        DVEC yd = dvec_loadu(y_in + i);
        DVEC s = dvec_scan_inclusive((DVEC){.data = yd.data - vmean.data});
        dvec_storeu(Py + i + 1, (DVEC){.data = s.data + carry.data});
        carry.data = carry.data + dvec_broadcast_last(s).data;
    }
    double sc = carry.values[0];
    for (; i < n; ++i) {
        sc += y_in[i] - mean_y;
        Py[i + 1] = sc;
    }
    const int vec_lim = (ext_len < n) ? ext_len : n;
    const DVEC base = SET_DVEC(sc);
    int k = 1;
    for (; k + DVEC_LEN <= vec_lim + 1; k += DVEC_LEN) {
        DVEC v = dvec_loadu(Py + k);
        dvec_storeu(Py + n + k, (DVEC){.data = base.data + v.data});
    }
    for (; k <= ext_len; ++k) {
        Py[n + k] = sc + Py[k];
    }
}

/* Cold path: locate exact first best_start achieving target_dev (SIMD early-exit, scalar fallback). */
static inline int bls_locate_start_centered(const double* restrict Py, int n, int W, double* out_signed) {
    double best_dev = -1.0;
    double best_sgn = 0.0;
    int best_s = 0;
    for (int s = 0; s < n; ++s) {
        double d = Py[s + W] - Py[s];
        double a = fabs(d);
        if (a > best_dev) {
            best_dev = a;
            best_sgn = d;
            best_s = s;
        }
    }
    *out_signed = best_sgn;
    return best_s;
}

static inline int bls_locate_start_centered_target(const double* restrict Py, int n, int W, double target_dev, double* out_signed) {
    int s = 0;
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    const __m512i absmask = _mm512_set1_epi64(0x7FFFFFFFFFFFFFFFLL);
    const __m512d v_tgt = _mm512_set1_pd(target_dev);
    for (; s + 8 <= n; s += 8) {
        __m512d diff = _mm512_sub_pd(_mm512_loadu_pd(Py + s + W), _mm512_loadu_pd(Py + s));
        __m512d dev = _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(diff), absmask));
        __mmask8 m = _mm512_cmp_pd_mask(dev, v_tgt, _CMP_GE_OQ);
        if (m) {
            int idx = s + __builtin_ctz((unsigned)m);
            *out_signed = Py[idx + W] - Py[idx];
            return idx;
        }
    }
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    const __m256d signmask = _mm256_set1_pd(-0.0);
    const __m256d v_tgt = _mm256_set1_pd(target_dev);
    for (; s + 4 <= n; s += 4) {
        __m256d diff = _mm256_sub_pd(_mm256_loadu_pd(Py + s + W), _mm256_loadu_pd(Py + s));
        __m256d dev = _mm256_andnot_pd(signmask, diff);
        int m = _mm256_movemask_pd(_mm256_cmp_pd(dev, v_tgt, _CMP_GE_OQ));
        if (m) {
            int idx = s + __builtin_ctz((unsigned)m);
            *out_signed = Py[idx + W] - Py[idx];
            return idx;
        }
    }
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    const __m128d signmask = _mm_set1_pd(-0.0);
    const __m128d v_tgt = _mm_set1_pd(target_dev);
    for (; s + 2 <= n; s += 2) {
        __m128d diff = _mm_sub_pd(_mm_loadu_pd(Py + s + W), _mm_loadu_pd(Py + s));
        __m128d dev = _mm_andnot_pd(signmask, diff);
        int m = _mm_movemask_pd(_mm_cmpge_pd(dev, v_tgt));
        if (m) {
            int idx = s + __builtin_ctz((unsigned)m);
            *out_signed = Py[idx + W] - Py[idx];
            return idx;
        }
    }
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    const float64x2_t v_tgt = vdupq_n_f64(target_dev);
    for (; s + 2 <= n; s += 2) {
        float64x2_t diff = vsubq_f64(vld1q_f64(Py + s + W), vld1q_f64(Py + s));
        uint64x2_t ge = vcgeq_f64(vabsq_f64(diff), v_tgt);
        if (vgetq_lane_u64(ge, 0)) {
            *out_signed = Py[s + W] - Py[s];
            return s;
        }
        if (vgetq_lane_u64(ge, 1)) {
            *out_signed = Py[s + 1 + W] - Py[s + 1];
            return s + 1;
        }
    }
#endif
    for (; s < n; ++s) {
        double d = Py[s + W] - Py[s];
        if (fabs(d) >= target_dev) {
            *out_signed = d;
            return s;
        }
    }
    return bls_locate_start_centered(Py, n, W, out_signed);
}

/* Branchless 2x-unrolled max |Py[s + W] - Py[s]| over centered Py. */
static inline double bls_maxdev_centered_u2(const double* restrict Py, int n, int W) {
    DVEC mx0 = SET_DVEC(-1.0);
    DVEC mx1 = SET_DVEC(-1.0);
    int s = 0;
    for (; s + (2 * DVEC_LEN) <= n; s += 2 * DVEC_LEN) {
        DVEC d0 = dvec_abs((DVEC){.data = dvec_loadu(Py + s + W).data - dvec_loadu(Py + s).data});
        DVEC d1 = dvec_abs((DVEC){.data = dvec_loadu(Py + s + DVEC_LEN + W).data - dvec_loadu(Py + s + DVEC_LEN).data});
        mx0 = dvec_max(mx0, d0);
        mx1 = dvec_max(mx1, d1);
    }
    for (; s + DVEC_LEN <= n; s += DVEC_LEN) {
        DVEC d0 = dvec_abs((DVEC){.data = dvec_loadu(Py + s + W).data - dvec_loadu(Py + s).data});
        mx0 = dvec_max(mx0, d0);
    }
    double m = dvec_hmax(dvec_max(mx0, mx1));
    for (; s < n; ++s) {
        double a = fabs(Py[s + W] - Py[s]);
        if (a > m) m = a;
    }
    return m;
}

/* Deferred tracking: record only (best_score, best_max_dev, best_width) during width scans,
 * and resolve best_start / best_in_y ONCE at the end via SIMD bls_locate_start_centered_target(). */
static inline void bls_track_best_width(bls_overall_best_t* ov, double* best_dev_out, int n, int W, double max_dev) {
    if (!(max_dev >= 0.0)) return;
    double denom = (double)W * (double)(n - W);
    if (!(denom > 0.0)) return;
    double explained = (max_dev * max_dev) * ((double)n / denom);
    if (double_is_finite_bits(explained) && explained > ov->best_score) {
        ov->best_score = explained;
        ov->best_width = W;
        *best_dev_out = max_dev;
    }
}

static inline void bls_finalize_centered_best(bls_overall_best_t* ov, const double* restrict Py, int n, double best_dev, double mean_y) {
    if (ov->best_width <= 0 || !(ov->best_score >= 0.0)) return;
    double sgn = 0.0;
    ov->best_start = bls_locate_start_centered_target(Py, n, ov->best_width, best_dev, &sgn);
    ov->best_in_y = sgn + (mean_y * (double)ov->best_width);
}

static inline void bls_commit_width_if_better(bls_overall_best_t* ov, const double* restrict Py, int n, int W, double max_dev, double mean_y) {
    double best_dev = -1.0;
    bls_track_best_width(ov, &best_dev, n, W, max_dev);
    if (best_dev >= 0.0) {
        bls_finalize_centered_best(ov, Py, n, best_dev, mean_y);
    }
}

/* Multi-width Strategy 0 (centered): branchless two-stage 2x-unrolled flat scan. */
static inline bls_overall_best_t bls_multi_scan_flat_centered(const double* restrict Py, int n, const int* widths, int num_widths, double total_y) {
    bls_overall_best_t ov = {.best_score = -1.0, .best_in_y = 0.0, .best_start = -1, .best_width = 0};
    double best_dev = -1.0;
    for (int wi = 0; wi < num_widths; ++wi) {
        int W = widths[wi];
        double md = bls_maxdev_centered_u2(Py, n, W);
        bls_track_best_width(&ov, &best_dev, n, W, md);
    }
    bls_finalize_centered_best(&ov, Py, n, best_dev, total_y / (double)n);
    return ov;
}

/* Multi-width Strategy 1 (centered): branchless outer-tiled scan keeping Py[t0..t0+TILE] L1D-hot across widths. */
static inline bls_overall_best_t bls_multi_scan_tiled_centered(const double* restrict Py, int n, const int* widths, int num_widths, double total_y) {
    bls_overall_best_t ov = {.best_score = -1.0, .best_in_y = 0.0, .best_start = -1, .best_width = 0};
    double best_dev = -1.0;
    const int TILE = 1024;
    enum { WBATCH = 32 };

    for (int wb = 0; wb < num_widths; wb += WBATCH) {
        int K = num_widths - wb;
        if (K > WBATCH) K = WBATCH;
        DVEC mxv[WBATCH];
        double mxs[WBATCH];
        for (int k = 0; k < K; ++k) {
            mxv[k] = SET_DVEC(-1.0);
            mxs[k] = -1.0;
        }

        for (int t0 = 0; t0 < n; t0 += TILE) {
            int t_end = t0 + TILE;
            if (t_end > n) t_end = n;
            const int step2 = 2 * DVEC_LEN;
            int vec2_end = t0 + (((t_end - t0) / step2) * step2);
            int vec_end = vec2_end;
            if (vec_end + DVEC_LEN <= t_end) vec_end += DVEC_LEN;

            for (int k = 0; k < K; ++k) {
                int W = widths[wb + k];
                DVEC m0 = mxv[k];
                DVEC m1 = SET_DVEC(-1.0);
                int s = t0;
                for (; s < vec2_end; s += step2) {
                    DVEC d0 = dvec_abs((DVEC){.data = dvec_loadu(Py + s + W).data - dvec_loadu(Py + s).data});
                    DVEC d1 = dvec_abs((DVEC){.data = dvec_loadu(Py + s + DVEC_LEN + W).data - dvec_loadu(Py + s + DVEC_LEN).data});
                    m0 = dvec_max(m0, d0);
                    m1 = dvec_max(m1, d1);
                }
                if (s < vec_end) {
                    DVEC d0 = dvec_abs((DVEC){.data = dvec_loadu(Py + s + W).data - dvec_loadu(Py + s).data});
                    m0 = dvec_max(m0, d0);
                    s += DVEC_LEN;
                }
                mxv[k] = dvec_max(m0, m1);

                double ms = mxs[k];
                for (; s < t_end; ++s) {
                    double a = fabs(Py[s + W] - Py[s]);
                    if (a > ms) ms = a;
                }
                mxs[k] = ms;
            }
        }

        for (int k = 0; k < K; ++k) {
            double md = dvec_hmax(mxv[k]);
            if (mxs[k] > md) md = mxs[k];
            bls_track_best_width(&ov, &best_dev, n, widths[wb + k], md);
        }
    }
    bls_finalize_centered_best(&ov, Py, n, best_dev, total_y / (double)n);
    return ov;
}

/*
 * Dedicated shift-register scanner for dense all-width BLS (bls[a,b,0]):
 * processes DVEC_LEN consecutive widths simultaneously with only 2 loads per
 * DVEC_LEN x DVEC_LEN (s, W) pairs via in-register vector shifts, completely
 * branch-free until the single final winning width is resolved.
 * Requires centered Py extended through n + w_max + DVEC_LEN.
 */
static inline bls_overall_best_t bls_dense_scan_centered(const double* restrict Py, int n, int w_min, int w_max, double total_y) {
    bls_overall_best_t ov = {.best_score = -1.0, .best_in_y = 0.0, .best_start = -1, .best_width = 0};
    double best_dev = -1.0;
    const int vec_n = (n / DVEC_LEN) * DVEC_LEN;
    int w = w_min;

#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    const __m512i absmask = _mm512_set1_epi64(0x7FFFFFFFFFFFFFFFLL);
    for (; w + 8 <= w_max + 1; w += 8) {
        __m512d mx0 = _mm512_set1_pd(-1.0), mx1 = _mm512_set1_pd(-1.0);
        __m512d mx2 = _mm512_set1_pd(-1.0), mx3 = _mm512_set1_pd(-1.0);
        __m512d mx4 = _mm512_set1_pd(-1.0), mx5 = _mm512_set1_pd(-1.0);
        __m512d mx6 = _mm512_set1_pd(-1.0), mx7 = _mm512_set1_pd(-1.0);

        if (vec_n > 0) {
            __m512d hi_a = _mm512_loadu_pd(Py + w);
            for (int s = 0; s < vec_n; s += 8) {
                __m512d lo = _mm512_loadu_pd(Py + s);
                __m512d hi_b = _mm512_loadu_pd(Py + s + w + 8);
                __m512i ia = _mm512_castpd_si512(hi_a);
                __m512i ib = _mm512_castpd_si512(hi_b);

                __m512d h1 = _mm512_castsi512_pd(_mm512_alignr_epi64(ib, ia, 1));
                __m512d h2 = _mm512_castsi512_pd(_mm512_alignr_epi64(ib, ia, 2));
                __m512d h3 = _mm512_castsi512_pd(_mm512_alignr_epi64(ib, ia, 3));
                __m512d h4 = _mm512_castsi512_pd(_mm512_alignr_epi64(ib, ia, 4));
                __m512d h5 = _mm512_castsi512_pd(_mm512_alignr_epi64(ib, ia, 5));
                __m512d h6 = _mm512_castsi512_pd(_mm512_alignr_epi64(ib, ia, 6));
                __m512d h7 = _mm512_castsi512_pd(_mm512_alignr_epi64(ib, ia, 7));

                mx0 = _mm512_max_pd(mx0, _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(_mm512_sub_pd(hi_a, lo)), absmask)));
                mx1 = _mm512_max_pd(mx1, _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(_mm512_sub_pd(h1, lo)), absmask)));
                mx2 = _mm512_max_pd(mx2, _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(_mm512_sub_pd(h2, lo)), absmask)));
                mx3 = _mm512_max_pd(mx3, _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(_mm512_sub_pd(h3, lo)), absmask)));
                mx4 = _mm512_max_pd(mx4, _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(_mm512_sub_pd(h4, lo)), absmask)));
                mx5 = _mm512_max_pd(mx5, _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(_mm512_sub_pd(h5, lo)), absmask)));
                mx6 = _mm512_max_pd(mx6, _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(_mm512_sub_pd(h6, lo)), absmask)));
                mx7 = _mm512_max_pd(mx7, _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(_mm512_sub_pd(h7, lo)), absmask)));

                hi_a = hi_b;
            }
        }
        double mds[8] = {_mm512_reduce_max_pd(mx0), _mm512_reduce_max_pd(mx1), _mm512_reduce_max_pd(mx2), _mm512_reduce_max_pd(mx3),
                         _mm512_reduce_max_pd(mx4), _mm512_reduce_max_pd(mx5), _mm512_reduce_max_pd(mx6), _mm512_reduce_max_pd(mx7)};
        for (int s = vec_n; s < n; ++s) {
            double lo = Py[s];
            for (int k = 0; k < 8; ++k) {
                double a = fabs(Py[s + w + k] - lo);
                if (a > mds[k]) mds[k] = a;
            }
        }
        for (int k = 0; k < 8; ++k) {
            bls_track_best_width(&ov, &best_dev, n, w + k, mds[k]);
        }
    }
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    const __m256d signmask = _mm256_set1_pd(-0.0);
    for (; w + 4 <= w_max + 1; w += 4) {
        __m256d mx0 = _mm256_set1_pd(-1.0), mx1 = _mm256_set1_pd(-1.0);
        __m256d mx2 = _mm256_set1_pd(-1.0), mx3 = _mm256_set1_pd(-1.0);

        if (vec_n > 0) {
            __m256d hi_a = _mm256_loadu_pd(Py + w);
            for (int s = 0; s < vec_n; s += 4) {
                __m256d lo = _mm256_loadu_pd(Py + s);
                __m256d hi_b = _mm256_loadu_pd(Py + s + w + 4);
                __m256d h2 = _mm256_permute2f128_pd(hi_a, hi_b, 0x21);
                __m256d h1 = _mm256_shuffle_pd(hi_a, h2, 0x5);
                __m256d h3 = _mm256_shuffle_pd(h2, hi_b, 0x5);

                mx0 = _mm256_max_pd(mx0, _mm256_andnot_pd(signmask, _mm256_sub_pd(hi_a, lo)));
                mx1 = _mm256_max_pd(mx1, _mm256_andnot_pd(signmask, _mm256_sub_pd(h1, lo)));
                mx2 = _mm256_max_pd(mx2, _mm256_andnot_pd(signmask, _mm256_sub_pd(h2, lo)));
                mx3 = _mm256_max_pd(mx3, _mm256_andnot_pd(signmask, _mm256_sub_pd(h3, lo)));

                hi_a = hi_b;
            }
        }
        DVEC v0, v1, v2, v3;
        memcpy(&v0.data, &mx0, sizeof(mx0));
        memcpy(&v1.data, &mx1, sizeof(mx1));
        memcpy(&v2.data, &mx2, sizeof(mx2));
        memcpy(&v3.data, &mx3, sizeof(mx3));
        double mds[4] = {dvec_hmax(v0), dvec_hmax(v1), dvec_hmax(v2), dvec_hmax(v3)};
        for (int s = vec_n; s < n; ++s) {
            double lo = Py[s];
            for (int k = 0; k < 4; ++k) {
                double a = fabs(Py[s + w + k] - lo);
                if (a > mds[k]) mds[k] = a;
            }
        }
        for (int k = 0; k < 4; ++k) {
            bls_track_best_width(&ov, &best_dev, n, w + k, mds[k]);
        }
    }
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    const __m128d signmask = _mm_set1_pd(-0.0);
    for (; w + 2 <= w_max + 1; w += 2) {
        __m128d mx0 = _mm_set1_pd(-1.0), mx1 = _mm_set1_pd(-1.0);
        if (vec_n > 0) {
            __m128d hi_a = _mm_loadu_pd(Py + w);
            for (int s = 0; s < vec_n; s += 2) {
                __m128d lo = _mm_loadu_pd(Py + s);
                __m128d hi_b = _mm_loadu_pd(Py + s + w + 2);
                __m128d h1 = _mm_shuffle_pd(hi_a, hi_b, 1);

                mx0 = _mm_max_pd(mx0, _mm_andnot_pd(signmask, _mm_sub_pd(hi_a, lo)));
                mx1 = _mm_max_pd(mx1, _mm_andnot_pd(signmask, _mm_sub_pd(h1, lo)));
                hi_a = hi_b;
            }
        }
        DVEC v0, v1;
        memcpy(&v0.data, &mx0, sizeof(mx0));
        memcpy(&v1.data, &mx1, sizeof(mx1));
        double mds[2] = {dvec_hmax(v0), dvec_hmax(v1)};
        for (int s = vec_n; s < n; ++s) {
            double lo = Py[s];
            for (int k = 0; k < 2; ++k) {
                double a = fabs(Py[s + w + k] - lo);
                if (a > mds[k]) mds[k] = a;
            }
        }
        for (int k = 0; k < 2; ++k) {
            bls_track_best_width(&ov, &best_dev, n, w + k, mds[k]);
        }
    }
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    for (; w + 2 <= w_max + 1; w += 2) {
        float64x2_t mx0 = vdupq_n_f64(-1.0), mx1 = vdupq_n_f64(-1.0);
        if (vec_n > 0) {
            float64x2_t hi_a = vld1q_f64(Py + w);
            for (int s = 0; s < vec_n; s += 2) {
                float64x2_t lo = vld1q_f64(Py + s);
                float64x2_t hi_b = vld1q_f64(Py + s + w + 2);
                float64x2_t h1 = vextq_f64(hi_a, hi_b, 1);

                mx0 = vmaxq_f64(mx0, vabsq_f64(vsubq_f64(hi_a, lo)));
                mx1 = vmaxq_f64(mx1, vabsq_f64(vsubq_f64(h1, lo)));
                hi_a = hi_b;
            }
        }
        double mds[2] = {vmaxvq_f64(mx0), vmaxvq_f64(mx1)};
        for (int s = vec_n; s < n; ++s) {
            double lo = Py[s];
            for (int k = 0; k < 2; ++k) {
                double a = fabs(Py[s + w + k] - lo);
                if (a > mds[k]) mds[k] = a;
            }
        }
        for (int k = 0; k < 2; ++k) {
            bls_track_best_width(&ov, &best_dev, n, w + k, mds[k]);
        }
    }
#endif
    for (; w <= w_max; ++w) {
        double md = bls_maxdev_centered_u2(Py, n, w);
        bls_track_best_width(&ov, &best_dev, n, w, md);
    }
    bls_finalize_centered_best(&ov, Py, n, best_dev, total_y / (double)n);
    return ov;
}

#ifndef IHSNPEAKS_CONV_KERNELS_ONLY
/* ========================================================================= */
/* Main BLS Evaluation Entry Point                                           */
/* ========================================================================= */

static inline eval_result_t bls_evaluate_ex(buffer_t* buffer, const parameters* params, double freq, bool prewhiten, float* model_out, uint32_t* mid_idx_out) {
    eval_result_t result = {0};
    if (!buffer || !params || !buffer->buf || !buffer->buf[0] || !buffer->buf[1] || !buffer->buf[2] || buffer->n <= 2U) return result;

    const int n = (int)buffer->n;
    int w_min = 1;
    int w_max = n - 1;
    bls_width_bounds(params, n, &w_min, &w_max);

    const bool keep_indices = prewhiten || (model_out != NULL) || (mid_idx_out != NULL);
    const sort_mode_t resolved_sort = sort_resolve_bls(params->sortMode, buffer->n, w_min);

    uint64_t* input = (uint64_t*)buffer->buf[0];
    uint64_t* sorted = (uint64_t*)buffer->buf[1];
    double total_y = 0.0;
    double total_y2 = 0.0;
    if (keep_indices) {
        phase_pack_kv_index_sums(buffer->x, buffer->y, buffer->n, freq, resolved_sort, input, &total_y, &total_y2);
    } else {
        /* Non-index path packs y directly in kvpair + fuses histogram with sort,
         * eliminating all random indirect buffer->y[idx] gather accesses. */
        phase_pack_and_sort_val_sums(buffer->x, buffer->y, buffer->n, freq, resolved_sort, input, sorted, buffer->rhAux, buffer->rhAuxCap, &total_y, &total_y2);
    }

    double ref_sse = total_y2 - ((total_y * total_y) / (double)n);
    if (!(ref_sse > 0.0) || !double_is_finite_bits(ref_sse)) return result;

    if (keep_indices) {
        phase_sort64(input, buffer->n, sorted, resolved_sort, buffer->rhAux, buffer->rhAuxCap);
    }

    /* Build width list: dense bls[a,b,0] (all integer widths w_min..w_max) or deduplicated log-spaced widths. */
    int stack_widths[256];
    int* widths = stack_widths;
    int* owned_widths = NULL;
    int num_widths = 0;
    const bool is_dense = (params->blsWidthCount == 0);

    if (is_dense) {
        num_widths = (w_max - w_min) + 1;
    } else {
        int req = params->blsWidthCount > 0 ? params->blsWidthCount : 10;
        if (req > (int)(sizeof(stack_widths) / sizeof(stack_widths[0]))) {
            owned_widths = (int*)malloc((size_t)req * sizeof(int));
            if (!owned_widths) return result;
            widths = owned_widths;
        }
        double min_rel = params->blsMinRelWidth > 0.0 ? params->blsMinRelWidth : 0.01;
        double max_rel = params->blsMaxRelWidth > 0.0 ? params->blsMaxRelWidth : 0.5;
        if (max_rel < min_rel) {
            double tmp_rel = min_rel;
            min_rel = max_rel;
            max_rel = tmp_rel;
        }
        double ratio = (req > 1 && max_rel > min_rel) ? exp((log(max_rel) - log(min_rel)) / (double)(req - 1)) : 1.0;
        double rel = min_rel;
        int prev_w = -1;
        for (int wi = 0; wi < req; ++wi) {
            double cur_rel = (wi + 1 == req) ? max_rel : rel;
            rel *= ratio;
            if (!(cur_rel > 0.0) || !double_is_finite_bits(cur_rel)) continue;
            int w = (int)ceil(cur_rel * (double)n);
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

    const int max_w = is_dense ? w_max : widths[num_widths - 1];
    if (buffer->gbBufElems < (size_t)(n + max_w + DVEC_LEN + 2)) {
        free(owned_widths);
        return result;
    }

    bls_overall_best_t best = {.best_score = -1.0, .best_in_y = 0.0, .best_start = -1, .best_width = 0};
    const double mean_y = total_y / (double)n;
    double* y_ext = (double*)buffer->buf[0];
    double* Py = (double*)buffer->buf[2];
    const int bucket = conv_n_bucket(n);
    const conv_scaling_t* sc = conv_get_scaling();

    if (num_widths == 1) {
        int W = is_dense ? w_min : widths[0];
        if (!keep_indices && sc->bls_single_strat[bucket] == CONV_STRAT_PREFIX) {
            bls_unpack_centered_prefix(sorted, Py, n, W, mean_y);
            double md = bls_maxdev_centered_u2(Py, n, W);
            bls_commit_width_if_better(&best, Py, n, W, md, mean_y);
        } else {
            if (keep_indices) {
                kv_unpack_idx_to_double(sorted, buffer->y, y_ext, n);
            } else {
                kv_unpack_val_to_double(sorted, y_ext, n);
            }
            memcpy(y_ext + n, y_ext, (size_t)W * sizeof(double));
            double mean_w = mean_y * (double)W;
            bls_width_best_t wb = bls_run_single_width(y_ext, Py, n, W, mean_w, (conv_strat_t)sc->bls_single_strat[bucket]);
            bls_update_overall(&best, &wb, W, n, total_y);
        }
    } else {
        const int ext_len = is_dense ? (max_w + DVEC_LEN) : max_w;
        if (keep_indices) {
            kv_unpack_idx_to_double(sorted, buffer->y, y_ext, n);
            bls_build_centered_prefix_from_double(y_ext, Py, n, ext_len, mean_y);
        } else {
            bls_unpack_centered_prefix(sorted, Py, n, ext_len, mean_y);
        }

        if (is_dense) {
            best = bls_dense_scan_centered(Py, n, w_min, w_max, total_y);
        } else if (sc->bls_multi_strat[bucket] == BLS_MULTI_PREFIX_TILED) {
            best = bls_multi_scan_tiled_centered(Py, n, widths, num_widths, total_y);
        } else {
            best = bls_multi_scan_flat_centered(Py, n, widths, num_widths, total_y);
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

    if (mid_idx_out) {
        int pos = (best.best_start + (best.best_width / 2)) % n;
        *mid_idx_out = phase_unpack_index(sorted[pos]);
    }
    if (model_out) {
        const float out_f = (float)best_out_level;
        const float in_f = (float)best_in_level;
        for (int i = 0; i < n; ++i) model_out[i] = out_f;
        for (int j = 0; j < best.best_width; ++j) {
            int pos = best.best_start + j;
            if (pos >= n) pos -= n;
            uint32_t idx = phase_unpack_index(sorted[pos]);
            if (idx < (uint32_t)n) model_out[idx] = in_f;
        }
    }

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

static inline eval_result_t get_bls_result(buffer_t* buffer, const parameters* params, double freq, bool prewhiten) {
    return bls_evaluate_ex(buffer, params, freq, prewhiten, NULL, NULL);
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

        /* 2. Multi-width BLS (K = 12) accuracy check & interleaved benchmark on centered Py */
        bls_build_centered_prefix_from_double(y_ext, Py, n, max_w, total_y / (double)n);
        bls_overall_best_t refm = bls_multi_scan_flat_centered(Py, n, widths, num_widths, total_y);
        bls_overall_best_t gotm = bls_multi_scan_tiled_centered(Py, n, widths, num_widths, total_y);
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
                    bls_overall_best_t ov = (s == BLS_MULTI_PREFIX_TILED) ? bls_multi_scan_tiled_centered(Py, n, widths, num_widths, total_y)
                                                                          : bls_multi_scan_flat_centered(Py, n, widths, num_widths, total_y);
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
    int rc_unp = kv_unpack_calibrate_runtime(out, level);
    return (rc_gb == 0 && rc_bls == 0 && rc_unp == 0) ? 0 : -1;
}

#endif /* IHSNPEAKS_BLS_H */
