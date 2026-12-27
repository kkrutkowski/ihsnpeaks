#ifndef IHSNPEAKS_GB_H
#define IHSNPEAKS_GB_H

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef IHSNPEAKS_CONV_KERNELS_ONLY
#    include <fdist.h>

#    include "common.h"
#    include "sort.h"
#else
#    ifndef M_PI
#        define M_PI 3.14159265358979323846
#    endif
static inline int gb_convolution_radius(uint32_t n, float gbAlpha) {
    int r = (int)ceil((double)n * 0.25 * (sqrt(12.0) / M_PI) * (double)gbAlpha);
    r >>= 1;
    if (r < 1) r = 1;
    return r;
}
static inline size_t gb_scratch_elems(size_t max_len) { return (2U * max_len) + 16U; }
#endif
#include "conv_scaling.h"
#include "simd.h"

#ifndef M_LN2
#    define M_LN2 0.69314718055994530942
#endif

/* ========================================================================= */
/* Double-Precision SIMD Primitives for Boxcar & Prefix-Sum Convolutions     */
/* ========================================================================= */

static inline DVEC dvec_loadu(const double* p) {
    DVEC v;
    memcpy(&v.data, p, sizeof(DVEC));
    return v;
}

static inline void dvec_storeu(double* p, DVEC v) { memcpy(p, &v.data, sizeof(DVEC)); }

static inline DVEC dvec_abs(DVEC v) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d d;
    memcpy(&d, &v.data, sizeof(d));
    __m512i mask = _mm512_set1_epi64(0x7FFFFFFFFFFFFFFFLL);
    d = _mm512_castsi512_pd(_mm512_and_si512(_mm512_castpd_si512(d), mask));
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d d;
    memcpy(&d, &v.data, sizeof(d));
    d = _mm256_andnot_pd(_mm256_set1_pd(-0.0), d);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d d;
    memcpy(&d, &v.data, sizeof(d));
    d = _mm_andnot_pd(_mm_set1_pd(-0.0), d);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t d;
    memcpy(&d, &v.data, sizeof(d));
    d = vabsq_f64(d);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#else
    union {
        vecd_data d;
        vecu64_data u;
    } cast = {.d = v.data};
    cast.u = cast.u & SET_ULVEC(0x7FFFFFFFFFFFFFFFULL).data;
    return (DVEC){.data = cast.d};
#endif
}

static inline DVEC dvec_max(DVEC a, DVEC b) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d va, vb;
    memcpy(&va, &a.data, sizeof(va));
    memcpy(&vb, &b.data, sizeof(vb));
    va = _mm512_max_pd(va, vb);
    memcpy(&a.data, &va, sizeof(va));
    return a;
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d va, vb;
    memcpy(&va, &a.data, sizeof(va));
    memcpy(&vb, &b.data, sizeof(vb));
    va = _mm256_max_pd(va, vb);
    memcpy(&a.data, &va, sizeof(va));
    return a;
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d va, vb;
    memcpy(&va, &a.data, sizeof(va));
    memcpy(&vb, &b.data, sizeof(vb));
    va = _mm_max_pd(va, vb);
    memcpy(&a.data, &va, sizeof(va));
    return a;
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t va, vb;
    memcpy(&va, &a.data, sizeof(va));
    memcpy(&vb, &b.data, sizeof(vb));
    va = vmaxq_f64(va, vb);
    memcpy(&a.data, &va, sizeof(va));
    return a;
#else
    DVEC r;
    for (int k = 0; k < DVEC_LEN; ++k) {
        r.values[k] = (a.values[k] > b.values[k]) ? a.values[k] : b.values[k];
    }
    return r;
#endif
}

static inline double dvec_hmax(DVEC v) {
    double m = v.values[0];
    for (int k = 1; k < DVEC_LEN; ++k) {
        if (v.values[k] > m) m = v.values[k];
    }
    return m;
}

/* Intra-register Hillis-Steele inclusive prefix scan across DVEC_LEN doubles. */
static inline DVEC dvec_scan_inclusive(DVEC v) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d d;
    memcpy(&d, &v.data, sizeof(d));
    __m512i z = _mm512_setzero_si512();
    __m512d s1 = _mm512_castsi512_pd(_mm512_alignr_epi64(_mm512_castpd_si512(d), z, 7));
    d = _mm512_add_pd(d, s1);
    __m512d s2 = _mm512_castsi512_pd(_mm512_alignr_epi64(_mm512_castpd_si512(d), z, 6));
    d = _mm512_add_pd(d, s2);
    __m512d s4 = _mm512_castsi512_pd(_mm512_alignr_epi64(_mm512_castpd_si512(d), z, 4));
    d = _mm512_add_pd(d, s4);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d d;
    memcpy(&d, &v.data, sizeof(d));
    __m256d z = _mm256_setzero_pd();
    __m256d s1 = _mm256_unpacklo_pd(z, d);
    d = _mm256_add_pd(d, s1);
    __m256d hi = _mm256_permute2f128_pd(d, d, 0x08);
    hi = _mm256_permute_pd(hi, 0x0C);
    d = _mm256_add_pd(d, hi);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d d;
    memcpy(&d, &v.data, sizeof(d));
    __m128d s1 = _mm_unpacklo_pd(_mm_setzero_pd(), d);
    d = _mm_add_pd(d, s1);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t d;
    memcpy(&d, &v.data, sizeof(d));
    float64x2_t s1 = vextq_f64(vdupq_n_f64(0.0), d, 1);
    d = vaddq_f64(d, s1);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#else
    for (int k = 1; k < DVEC_LEN; ++k) {
        v.values[k] += v.values[k - 1];
    }
    return v;
#endif
}

/* Broadcast the highest lane (DVEC_LEN - 1) of v to all lanes. */
static inline DVEC dvec_broadcast_last(DVEC v) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d d;
    memcpy(&d, &v.data, sizeof(d));
    d = _mm512_permutexvar_pd(_mm512_set1_epi64(7), d);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 32) && defined(__AVX2__) && (defined(__x86_64__) || defined(__i386__))
    __m256d d;
    memcpy(&d, &v.data, sizeof(d));
    d = _mm256_permute4x64_pd(d, 0xFF);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d d;
    memcpy(&d, &v.data, sizeof(d));
    __m256d hi = _mm256_permute2f128_pd(d, d, 0x11);
    d = _mm256_permute_pd(hi, 0x0F);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d d;
    memcpy(&d, &v.data, sizeof(d));
    d = _mm_unpackhi_pd(d, d);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t d;
    memcpy(&d, &v.data, sizeof(d));
    d = vdupq_laneq_f64(d, 1);
    memcpy(&v.data, &d, sizeof(d));
    return v;
#else
    return SET_DVEC(v.values[DVEC_LEN - 1]);
#endif
}

/* In-register V x V double transpose (V = DVEC_LEN: 2, 4, or 8). */
static inline void dvec_transpose_vxv(DVEC rows[DVEC_LEN]) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d r0, r1, r2, r3, r4, r5, r6, r7;
    memcpy(&r0, &rows[0].data, sizeof(r0));
    memcpy(&r1, &rows[1].data, sizeof(r1));
    memcpy(&r2, &rows[2].data, sizeof(r2));
    memcpy(&r3, &rows[3].data, sizeof(r3));
    memcpy(&r4, &rows[4].data, sizeof(r4));
    memcpy(&r5, &rows[5].data, sizeof(r5));
    memcpy(&r6, &rows[6].data, sizeof(r6));
    memcpy(&r7, &rows[7].data, sizeof(r7));

    __m512d a0 = _mm512_unpacklo_pd(r0, r1);
    __m512d a1 = _mm512_unpackhi_pd(r0, r1);
    __m512d a2 = _mm512_unpacklo_pd(r2, r3);
    __m512d a3 = _mm512_unpackhi_pd(r2, r3);
    __m512d a4 = _mm512_unpacklo_pd(r4, r5);
    __m512d a5 = _mm512_unpackhi_pd(r4, r5);
    __m512d a6 = _mm512_unpacklo_pd(r6, r7);
    __m512d a7 = _mm512_unpackhi_pd(r6, r7);

    __m512d b0 = _mm512_shuffle_f64x2(a0, a2, 0x88);
    __m512d b2 = _mm512_shuffle_f64x2(a0, a2, 0xDD);
    __m512d b4 = _mm512_shuffle_f64x2(a4, a6, 0x88);
    __m512d b6 = _mm512_shuffle_f64x2(a4, a6, 0xDD);

    __m512d b1 = _mm512_shuffle_f64x2(a1, a3, 0x88);
    __m512d b3 = _mm512_shuffle_f64x2(a1, a3, 0xDD);
    __m512d b5 = _mm512_shuffle_f64x2(a5, a7, 0x88);
    __m512d b7 = _mm512_shuffle_f64x2(a5, a7, 0xDD);

    r0 = _mm512_shuffle_f64x2(b0, b4, 0x88);
    r4 = _mm512_shuffle_f64x2(b0, b4, 0xDD);
    r2 = _mm512_shuffle_f64x2(b2, b6, 0x88);
    r6 = _mm512_shuffle_f64x2(b2, b6, 0xDD);

    r1 = _mm512_shuffle_f64x2(b1, b5, 0x88);
    r5 = _mm512_shuffle_f64x2(b1, b5, 0xDD);
    r3 = _mm512_shuffle_f64x2(b3, b7, 0x88);
    r7 = _mm512_shuffle_f64x2(b3, b7, 0xDD);

    memcpy(&rows[0].data, &r0, sizeof(r0));
    memcpy(&rows[1].data, &r1, sizeof(r1));
    memcpy(&rows[2].data, &r2, sizeof(r2));
    memcpy(&rows[3].data, &r3, sizeof(r3));
    memcpy(&rows[4].data, &r4, sizeof(r4));
    memcpy(&rows[5].data, &r5, sizeof(r5));
    memcpy(&rows[6].data, &r6, sizeof(r6));
    memcpy(&rows[7].data, &r7, sizeof(r7));
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d r0, r1, r2, r3;
    memcpy(&r0, &rows[0].data, sizeof(r0));
    memcpy(&r1, &rows[1].data, sizeof(r1));
    memcpy(&r2, &rows[2].data, sizeof(r2));
    memcpy(&r3, &rows[3].data, sizeof(r3));

    __m256d t0 = _mm256_unpacklo_pd(r0, r1);
    __m256d t1 = _mm256_unpackhi_pd(r0, r1);
    __m256d t2 = _mm256_unpacklo_pd(r2, r3);
    __m256d t3 = _mm256_unpackhi_pd(r2, r3);

    r0 = _mm256_permute2f128_pd(t0, t2, 0x20);
    r1 = _mm256_permute2f128_pd(t1, t3, 0x20);
    r2 = _mm256_permute2f128_pd(t0, t2, 0x31);
    r3 = _mm256_permute2f128_pd(t1, t3, 0x31);

    memcpy(&rows[0].data, &r0, sizeof(r0));
    memcpy(&rows[1].data, &r1, sizeof(r1));
    memcpy(&rows[2].data, &r2, sizeof(r2));
    memcpy(&rows[3].data, &r3, sizeof(r3));
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d r0, r1;
    memcpy(&r0, &rows[0].data, sizeof(r0));
    memcpy(&r1, &rows[1].data, sizeof(r1));
    __m128d t0 = _mm_unpacklo_pd(r0, r1);
    __m128d t1 = _mm_unpackhi_pd(r0, r1);
    memcpy(&rows[0].data, &t0, sizeof(t0));
    memcpy(&rows[1].data, &t1, sizeof(t1));
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t r0, r1;
    memcpy(&r0, &rows[0].data, sizeof(r0));
    memcpy(&r1, &rows[1].data, sizeof(r1));
    float64x2_t t0 = vtrn1q_f64(r0, r1);
    float64x2_t t1 = vtrn2q_f64(r0, r1);
    memcpy(&rows[0].data, &t0, sizeof(t0));
    memcpy(&rows[1].data, &t1, sizeof(t1));
#else
    for (int i = 0; i < DVEC_LEN; ++i) {
        for (int j = i + 1; j < DVEC_LEN; ++j) {
            double tmp = rows[i].values[j];
            rows[i].values[j] = rows[j].values[i];
            rows[j].values[i] = tmp;
        }
    }
#endif
}

/* Vectorized double-precision exclusive prefix sum: out[0] = 0.0, out[i+1] = sum_{0..i} in[k]. */
static inline void dvec_prefix_exclusive(const double* in, double* out, int len) {
    out[0] = 0.0;
    DVEC carry = SET_DVEC(0.0);
    int i = 0;
    for (; i + DVEC_LEN <= len; i += DVEC_LEN) {
        DVEC v = dvec_scan_inclusive(dvec_loadu(in + i));
        DVEC res = {.data = v.data + carry.data};
        dvec_storeu(out + i + 1, res);
        carry.data = carry.data + dvec_broadcast_last(v).data;
    }
    double sc = carry.values[0];
    for (; i < len; ++i) {
        sc += in[i];
        out[i + 1] = sc;
    }
}

/* Vectorized double-precision inclusive prefix sum in-place: a[i] = sum_{0..i} a[k]. */
static inline void dvec_prefix_inclusive_inplace(double* a, int len) {
    DVEC carry = SET_DVEC(0.0);
    int i = 0;
    for (; i + DVEC_LEN <= len; i += DVEC_LEN) {
        DVEC v = dvec_scan_inclusive(dvec_loadu(a + i));
        DVEC res = {.data = v.data + carry.data};
        dvec_storeu(a + i, res);
        carry.data = carry.data + dvec_broadcast_last(v).data;
    }
    double sc = carry.values[0];
    for (; i < len; ++i) {
        sc += a[i];
        a[i] = sc;
    }
}

/* ========================================================================= */
/* Gaussian Blur Helpers & 4 Double-Precision Boxcar Pass Implementations    */
/* ========================================================================= */

// Computes the values of self-correlation of the convolved array elements
static inline double corr(int r) {
    double L = (2.0 * (double)r) + 1.0;
    return (((2.0 * L * L) + 1.0) / (3.0 * L * L * L));
}

/* Soft-clamp OLS scale in log2 space for range > 1.0, fix to 1.0 at range == 1.0
 * (rejecting scale <= 0.0), or disable clamping entirely when range < 1.0. */
static inline double clamp_gbls_scale(double scale, double range) {
    if (range < 1.0) {
        return scale;
    }
    if (scale <= 0.0) {
        return 0.0;
    }
    if (range == 1.0) {
        return 1.0;
    }
    double logrange = log2(range);
    double arg = log2(scale) / logrange;
    return pow(2.0, tanh(arg) * logrange);
}

/* Convert symmetric two-sided NLL to exact one-sided NLL for positive correlation. */
static inline double gbls_one_sided_nll(double two_sided_nll, bool positive_corr) {
    if (!double_is_finite_bits(two_sided_nll) || two_sided_nll < 0.0) two_sided_nll = 0.0;
    if (positive_corr) {
        return two_sided_nll + M_LN2;
    }
    double half_tail = 0.5 * exp(-two_sided_nll);
    if (half_tail >= 1.0) return 0.0;
    double val = -log1p(-half_tail);
    return (val > 0.0 && double_is_finite_bits(val)) ? val : 0.0;
}

static inline int32_t wrapidx(int32_t idx, int32_t n) {
    while (idx < 0) idx += n;
    while (idx >= n) idx -= n;
    return idx;
}

/* Exact wrap-safe fallback for tiny n <= 2*r+1 or legacy n-sized scratch buffers. */
static inline void gb_convolve_exact_wrap_scalar(const double* in, double* temp, double* out, int r, int n) {
    if (n <= 0) return;
    if (out != in) {
        memcpy(out, in, (size_t)n * sizeof(double));
    }
    double width = (2.0 * (double)r) + 1.0;
    double inv_width = 1.0 / width;
    double norm = inv_width * inv_width;
    norm *= norm;

    int W = (2 * r) + 1;
    int wraps = W / n;
    int rem = W % n;

    for (int pass = 0; pass < 4; ++pass) {
        const double* src = (pass & 1) ? temp : out;
        double* dst = (pass & 1) ? out : temp;
        double base = 0.0;
        if (wraps > 0) {
            double total = 0.0;
            for (int j = 0; j < n; ++j) total += src[j];
            base = (double)wraps * total;
        }
        int start = wrapidx(-r, n);
        double val = base;
        for (int k = 0; k < rem; ++k) {
            int idx = start + k;
            if (idx >= n) idx -= n;
            val += src[idx];
        }
        dst[0] = val;
        int idx_lo = start;
        int idx_hi = start + rem;
        if (idx_hi >= n) idx_hi -= n;
        for (int j = 1; j < n; ++j) {
            val += src[idx_hi] - src[idx_lo];
            dst[j] = val;
            if (++idx_hi >= n) idx_hi = 0;
            if (++idx_lo >= n) idx_lo = 0;
        }
    }
    for (int j = 0; j < n; ++j) {
        out[j] *= norm;
    }
}

/* Fill circular halo around payload residing at ext[r .. r + n - 1] (requires r < n). */
static inline void gb_fill_halo_inplace(double* ext, int r, int n) {
    memcpy(ext, ext + n, (size_t)r * sizeof(double));
    memcpy(ext + r + n, ext + r, (size_t)r * sizeof(double));
}

/* Strategy 0: Branch-free halo-padded scalar sliding window (single pass). */
static inline void gb_boxcar_pass_scalar(const double* ext, double* dst, int W, int n, double scale) {
    double sum = 0.0;
    for (int k = 0; k < W; ++k) sum += ext[k];
    if (scale == 1.0) {
        dst[0] = sum;
        for (int j = 0; j + 1 < n; ++j) {
            sum += ext[j + W] - ext[j];
            dst[j + 1] = sum;
        }
    } else {
        dst[0] = sum * scale;
        for (int j = 0; j + 1 < n; ++j) {
            sum += ext[j + W] - ext[j];
            dst[j + 1] = sum * scale;
        }
    }
}

/* Strategy 1: Vectorized double inclusive prefix sum (in-place on ext) + SIMD diff. */
static inline void gb_boxcar_pass_prefix(double* ext, double* dst, int W, int n, double scale) {
    const int ext_len = n + W - 1;
    dvec_prefix_inclusive_inplace(ext, ext_len);
    if (scale == 1.0) {
        dst[0] = ext[W - 1];
        int j = 1;
        for (; j + DVEC_LEN <= n; j += DVEC_LEN) {
            DVEC hi = dvec_loadu(ext + j + W - 1);
            DVEC lo = dvec_loadu(ext + j - 1);
            DVEC diff = {.data = hi.data - lo.data};
            dvec_storeu(dst + j, diff);
        }
        for (; j < n; ++j) {
            dst[j] = ext[j + W - 1] - ext[j - 1];
        }
    } else {
        DVEC vscale = SET_DVEC(scale);
        dst[0] = ext[W - 1] * scale;
        int j = 1;
        for (; j + DVEC_LEN <= n; j += DVEC_LEN) {
            DVEC hi = dvec_loadu(ext + j + W - 1);
            DVEC lo = dvec_loadu(ext + j - 1);
            DVEC diff = {.data = (hi.data - lo.data) * vscale.data};
            dvec_storeu(dst + j, diff);
        }
        for (; j < n; ++j) {
            dst[j] = (ext[j + W - 1] - ext[j - 1]) * scale;
        }
    }
}

/* Strategy 2: Direct intra-register double Hillis-Steele SIMD scan recurrence. */
static inline void gb_boxcar_pass_intrareg(const double* ext, double* dst, int W, int n, double scale) {
    double sum0 = 0.0;
    for (int k = 0; k < W; ++k) sum0 += ext[k];
    DVEC carry = SET_DVEC(sum0);
    int j = 0;
    const int m = n - 1;
    if (scale == 1.0) {
        dst[0] = sum0;
        for (; j + DVEC_LEN <= m; j += DVEC_LEN) {
            DVEC v_add = dvec_loadu(ext + j + W);
            DVEC v_sub = dvec_loadu(ext + j);
            DVEC v = {.data = v_add.data - v_sub.data};
            v = dvec_scan_inclusive(v);
            DVEC out = {.data = v.data + carry.data};
            dvec_storeu(dst + j + 1, out);
            carry.data = carry.data + dvec_broadcast_last(v).data;
        }
        double sc = carry.values[0];
        for (; j < m; ++j) {
            sc += ext[j + W] - ext[j];
            dst[j + 1] = sc;
        }
    } else {
        DVEC vscale = SET_DVEC(scale);
        dst[0] = sum0 * scale;
        for (; j + DVEC_LEN <= m; j += DVEC_LEN) {
            DVEC v_add = dvec_loadu(ext + j + W);
            DVEC v_sub = dvec_loadu(ext + j);
            DVEC v = {.data = v_add.data - v_sub.data};
            v = dvec_scan_inclusive(v);
            DVEC out = {.data = (v.data + carry.data) * vscale.data};
            dvec_storeu(dst + j + 1, out);
            carry.data = carry.data + dvec_broadcast_last(v).data;
        }
        double sc = carry.values[0];
        for (; j < m; ++j) {
            sc += ext[j + W] - ext[j];
            dst[j + 1] = sc * scale;
        }
    }
}

/* Strategy 3: Chunked V-lane parallel recurrence with in-register V x V transpose. */
static inline void gb_boxcar_pass_chunked(const double* ext, double* dst, int W, int n, double scale) {
    const int V = DVEC_LEN;
    const int m = n - 1;
    const int C = m / V;
    if (C < 2 * V) {
        gb_boxcar_pass_intrareg(ext, dst, W, n, scale);
        return;
    }

    /* Compute initial window sum for each of the V chunk starting points. */
    DVEC carry;
    double s0 = 0.0;
    for (int k = 0; k < W; ++k) s0 += ext[k];
    carry.values[0] = s0;
    dst[0] = (scale == 1.0) ? s0 : (s0 * scale);
    for (int c = 1; c < V; ++c) {
        int base = c * C;
        double sc = 0.0;
        for (int k = 0; k < W; ++k) sc += ext[base + k];
        carry.values[c] = sc;
    }

    int k = 0;
    if (scale == 1.0) {
        for (; k + V <= C; k += V) {
            DVEC diff_rows[DVEC_LEN];
            for (int c = 0; c < V; ++c) {
                int idx = (c * C) + k;
                DVEC va = dvec_loadu(ext + idx + W);
                DVEC vs = dvec_loadu(ext + idx);
                diff_rows[c].data = va.data - vs.data;
            }
            dvec_transpose_vxv(diff_rows);
            for (int t = 0; t < V; ++t) {
                carry.data = carry.data + diff_rows[t].data;
                diff_rows[t] = carry;
            }
            dvec_transpose_vxv(diff_rows);
            for (int c = 0; c < V; ++c) {
                int idx = (c * C) + k;
                dvec_storeu(dst + idx + 1, diff_rows[c]);
            }
        }
        for (; k < C; ++k) {
            for (int c = 0; c < V; ++c) {
                int idx = (c * C) + k;
                carry.values[c] += ext[idx + W] - ext[idx];
                dst[idx + 1] = carry.values[c];
            }
        }
        double tail_sum = carry.values[V - 1];
        for (int j = V * C; j < m; ++j) {
            tail_sum += ext[j + W] - ext[j];
            dst[j + 1] = tail_sum;
        }
    } else {
        DVEC vscale = SET_DVEC(scale);
        for (; k + V <= C; k += V) {
            DVEC diff_rows[DVEC_LEN];
            for (int c = 0; c < V; ++c) {
                int idx = (c * C) + k;
                DVEC va = dvec_loadu(ext + idx + W);
                DVEC vs = dvec_loadu(ext + idx);
                diff_rows[c].data = va.data - vs.data;
            }
            dvec_transpose_vxv(diff_rows);
            for (int t = 0; t < V; ++t) {
                carry.data = carry.data + diff_rows[t].data;
                diff_rows[t].data = carry.data * vscale.data;
            }
            dvec_transpose_vxv(diff_rows);
            for (int c = 0; c < V; ++c) {
                int idx = (c * C) + k;
                dvec_storeu(dst + idx + 1, diff_rows[c]);
            }
        }
        for (; k < C; ++k) {
            for (int c = 0; c < V; ++c) {
                int idx = (c * C) + k;
                carry.values[c] += ext[idx + W] - ext[idx];
                dst[idx + 1] = carry.values[c] * scale;
            }
        }
        double tail_sum = carry.values[V - 1];
        for (int j = V * C; j < m; ++j) {
            tail_sum += ext[j + W] - ext[j];
            dst[j + 1] = tail_sum * scale;
        }
    }
}

static inline void gb_run_pass(double* ext, double* dst, int W, int n, double scale, conv_strat_t strat) {
    switch (strat) {
        case CONV_STRAT_PREFIX:
            gb_boxcar_pass_prefix(ext, dst, W, n, scale);
            return;
        case CONV_STRAT_INTRAREG:
            gb_boxcar_pass_intrareg(ext, dst, W, n, scale);
            return;
        case CONV_STRAT_CHUNKED:
            gb_boxcar_pass_chunked(ext, dst, W, n, scale);
            return;
        case CONV_STRAT_SCALAR:
        default:
            gb_boxcar_pass_scalar(ext, dst, W, n, scale);
            return;
    }
}

/*
 * 4-pass double-precision circular Gaussian-blur convolution with explicit strategy
 * selection. Requires `temp` and `out` to each hold at least `n + 2*r + 16` doubles
 * (checked via `scratch_elems`); otherwise falls back to exact in-bounds scalar wrap.
 */
static inline void convolve_array_with_strat(const double* in, double* temp, double* out, int r, int n, size_t scratch_elems, conv_strat_t strat) {
    if (n <= 0) return;
    if (r <= 0) {
        if (out != in) memcpy(out, in, (size_t)n * sizeof(double));
        return;
    }
    const int W = (2 * r) + 1;
    if (W >= n || scratch_elems < (size_t)(n + (2 * r) + 8)) {
        gb_convolve_exact_wrap_scalar(in, temp, out, r, n);
        return;
    }

    double width = (double)W;
    double inv_width = 1.0 / width;
    double norm = inv_width * inv_width;
    norm *= norm;

    /* Prepare pass 0 input at out[r .. r + n - 1] with circular halo [0..r-1] & [r+n..n+2r-1]. */
    if (out == in) {
        memmove(out + r, in, (size_t)n * sizeof(double));
    } else {
        memcpy(out + r, in, (size_t)n * sizeof(double));
    }
    gb_fill_halo_inplace(out, r, n);

    /* Pass 0: out -> temp + r */
    gb_run_pass(out, temp + r, W, n, 1.0, strat);
    gb_fill_halo_inplace(temp, r, n);

    /* Pass 1: temp -> out + r */
    gb_run_pass(temp, out + r, W, n, 1.0, strat);
    gb_fill_halo_inplace(out, r, n);

    /* Pass 2: out -> temp + r */
    gb_run_pass(out, temp + r, W, n, 1.0, strat);
    gb_fill_halo_inplace(temp, r, n);

    /* Pass 3: temp -> out[0..n-1] with fused * norm */
    gb_run_pass(temp, out, W, n, norm, strat);
}

static inline void convolve_array_ext(const double* in, double* temp, double* out, int r, int n, size_t scratch_elems) {
    conv_strat_t strat = (conv_strat_t)conv_get_scaling()->gb_strat[conv_n_bucket(n)];
    convolve_array_with_strat(in, temp, out, r, n, scratch_elems, strat);
}

/* Backwards-compatible signature (legacy callers with unknown scratch size). */
static inline void convolve_array(const double* in, double* temp, double* out, int r, int n) { gb_convolve_exact_wrap_scalar(in, temp, out, r, n); }

#ifndef IHSNPEAKS_CONV_KERNELS_ONLY
static inline void convolve_ext(const kvpair* in, double* temp, double* out, int r, int n, size_t scratch_elems) {
    for (int j = 0; j < n; j++) {
        out[j] = (double)in[j].parts.val;
    }
    convolve_array_ext(out, temp, out, r, n, scratch_elems);
}

static inline void convolve(kvpair* in, double* temp, double* out, int r, int n) {
    for (int j = 0; j < n; j++) {
        out[j] = (double)in[j].parts.val;
    }
    convolve_array(out, temp, out, r, n);
}

/* ========================================================================= */
/* GBLS / GBAW Projection & Evaluation                                       */
/* ========================================================================= */

typedef struct {
    kvpair* sorted;
    double* model;
    double scale;
    double min_model;
    double max_model;
    double Sxx;
    double Syy;
    double Sxy;
    double stat;
    double likelihood;
    int n;
} gb_projection_t;

static inline float gb_sorted_y(const buffer_t* buffer, const kvpair* sorted, bool keep_indices, int i) {
    return keep_indices ? buffer->y[phase_unpack_index(((const uint64_t*)sorted)[i])] : sorted[i].parts.val;
}

static inline bool gb_prepare_projection_ex(buffer_t* buffer, double freq, bool keep_indices, float gbAlpha, double model_multiplier, double gbClamp,
                                            norm_type norm, sort_mode_t sort_mode, gb_projection_t* projection) {
    if (!buffer || !projection || !buffer->buf || !buffer->buf[0] || !buffer->buf[1] || !buffer->buf[2] || buffer->n == 0) return false;

    kvpair* input = (kvpair*)(buffer->buf[0]);
    kvpair* sorted = (kvpair*)(buffer->buf[1]);
    uint64_t* sort_in = (uint64_t*)(buffer->buf[0]);
    uint64_t* sort_out = (uint64_t*)(buffer->buf[1]);

    int r = gb_convolution_radius(buffer->n, gbAlpha);
    int n = (int)buffer->n;
    size_t scratch_elems = buffer->gbBufElems;
    sort_mode_t resolved_sort = sort_resolve_gb(sort_mode, buffer->n, r);

    if (keep_indices) {
        /* Prewhitening path: pack full 32-bit index so n > 65535 never truncates */
        for (uint32_t i = 0; i < buffer->n; i++) {
            sort_in[i] = phase_pack_index(phase_key_for_mode(buffer->x[i] * freq, resolved_sort), i);
        }
    } else if (norm == NORM_L1) {
        uint16_t w_one = float_to_bf16(1.0f);
        for (uint32_t i = 0; i < buffer->n; i++) {
            input[i].packed.key = phase_key_for_mode(buffer->x[i] * freq, resolved_sort);
            input[i].packed.weight = w_one;
            input[i].packed.val = buffer->y[i];
        }
    } else {
        for (uint32_t i = 0; i < buffer->n; i++) {
            input[i].parts.key = phase_key_for_mode(buffer->x[i] * freq, resolved_sort);
            input[i].parts.idx = 0U;
            input[i].parts.val = buffer->y[i];
        }
    }

    phase_sort64(sort_in, buffer->n, sort_out, resolved_sort, buffer->rhAux, buffer->rhAuxCap);

    if (norm == NORM_L1 && buffer->buf[3] && buffer->buf[4]) {
        double* conv_w = (double*)(buffer->buf[0]);
        double* model = (double*)(buffer->buf[2]);
        double* w = (double*)(buffer->buf[3]);
        double* tmp = (double*)(buffer->buf[4]);

        double correction = corr(r);
        double min_model = 0.0;
        double max_model = 0.0;
        double Sxx = 0.0, Syy = 0.0, Sxy = 0.0;

        /* Iteration 0: uniform weights (Cw == 1), convolve y once */
        if (keep_indices) {
            for (int i = 0; i < n; i++) model[i] = (double)gb_sorted_y(buffer, sorted, true, i);
            convolve_array_ext(model, tmp, model, r, n, scratch_elems);
        } else {
            convolve_ext(sorted, tmp, model, r, n, scratch_elems);
        }

        for (int i = 0; i < n; i++) {
            double y_val = (double)gb_sorted_y(buffer, sorted, keep_indices, i);
            double smooth_val = (model[i] - (correction * y_val)) * model_multiplier;
            model[i] = smooth_val;
            if (i == 0 || smooth_val < min_model) min_model = smooth_val;
            if (i == 0 || smooth_val > max_model) max_model = smooth_val;

            Sxx += smooth_val * smooth_val;
            Syy += y_val * y_val;
            Sxy += y_val * smooth_val;
        }

        double raw_scale = 0.0;
        double scale = 0.0;
        if (Sxx > 0.0 && Syy > 0.0) {
            raw_scale = Sxy / Sxx;
            scale = clamp_gbls_scale(raw_scale, gbClamp);
        }

        double sum_abs_y = 0.0;
        for (int i = 0; i < n; i++) {
            sum_abs_y += fabs((double)gb_sorted_y(buffer, sorted, keep_indices, i));
        }
        double mean_abs_y = n > 0 ? (sum_abs_y / (double)n) : 0.0;
        double delta = 1e-4 * mean_abs_y;
        if (delta < 1e-6) delta = 1e-6;

        if (!keep_indices) {
            for (int i = 0; i < n; i++) {
                double y_val = (double)(sorted[i].packed.val);
                double res = fabs(y_val - scale * model[i]);
                float wi = (float)(1.0 / (res > delta ? res : delta));
                sorted[i].packed.weight = float_to_bf16(wi);
            }
        } else {
            for (int i = 0; i < n; i++) {
                double y_val = (double)gb_sorted_y(buffer, sorted, true, i);
                double res = fabs(y_val - scale * model[i]);
                w[i] = 1.0 / (res > delta ? res : delta);
            }
        }

        double prev_scale = scale;
        const int max_iter = 6;
        for (int iter = 1; iter < max_iter; iter++) {
            if (!keep_indices) {
                for (int i = 0; i < n; i++) {
                    w[i] = (double)bf16_to_float(sorted[i].packed.weight);
                }
            }

            /* 1. Convolve weights w into conv_w (buf[0]) */
            convolve_array_ext(w, tmp, conv_w, r, n, scratch_elems);

            /* 2. Prepare weighted flux w * y in model (buf[2]), then convolve in-place */
            for (int i = 0; i < n; i++) {
                model[i] = w[i] * (double)gb_sorted_y(buffer, sorted, keep_indices, i);
            }
            convolve_array_ext(model, tmp, model, r, n, scratch_elems);

            /* 3. Compute smoothed model and sums */
            min_model = 0.0;
            max_model = 0.0;
            double Swxx = 0.0, Swyy = 0.0, Swxy = 0.0;
            Sxx = 0.0;
            Syy = 0.0;
            Sxy = 0.0;

            for (int i = 0; i < n; i++) {
                double y_val = (double)gb_sorted_y(buffer, sorted, keep_indices, i);
                double denom = conv_w[i] - (correction * w[i]);
                if (fabs(denom) < 1e-12) {
                    denom = (denom >= 0.0) ? 1e-12 : -1e-12;
                }
                double num = model[i] - (correction * w[i] * y_val);
                double smooth_val = (num / denom) * model_multiplier;
                model[i] = smooth_val;

                if (i == 0 || smooth_val < min_model) min_model = smooth_val;
                if (i == 0 || smooth_val > max_model) max_model = smooth_val;

                double wi = w[i];
                Swxx += wi * smooth_val * smooth_val;
                Swyy += wi * y_val * y_val;
                Swxy += wi * y_val * smooth_val;

                Sxx += smooth_val * smooth_val;
                Syy += y_val * y_val;
                Sxy += y_val * smooth_val;
            }

            scale = 0.0;
            if (Swxx > 0.0 && Swyy > 0.0) {
                raw_scale = Swxy / Swxx;
                scale = clamp_gbls_scale(raw_scale, gbClamp);
            } else {
                raw_scale = 0.0;
            }

            if (fabs(scale - prev_scale) < 1e-4) {
                break;
            }
            prev_scale = scale;

            if (iter + 1 < max_iter) {
                if (!keep_indices) {
                    for (int i = 0; i < n; i++) {
                        double y_val = (double)(sorted[i].packed.val);
                        double res = fabs(y_val - scale * model[i]);
                        float wi = (float)(1.0 / (res > delta ? res : delta));
                        sorted[i].packed.weight = float_to_bf16(wi);
                    }
                } else {
                    for (int i = 0; i < n; i++) {
                        double y_val = (double)gb_sorted_y(buffer, sorted, true, i);
                        double res = fabs(y_val - scale * model[i]);
                        w[i] = 1.0 / (res > delta ? res : delta);
                    }
                }
            }
        }

        double sae1 = 0.0;
        double sae0 = 0.0;
        for (int i = 0; i < n; i++) {
            double y_val = (double)gb_sorted_y(buffer, sorted, keep_indices, i);
            sae1 += fabs(y_val - scale * model[i]);
            sae0 += fabs(y_val);
        }

        double R1 = 0.0;
        if (sae0 > 0.0) {
            R1 = 1.0 - (sae1 / sae0);
            if (R1 < 0.0) R1 = 0.0;
            if (R1 > (1.0 - 1e-15)) R1 = 1.0 - 1e-15;
        }

        double likelihood = 0.0;
        if (gbClamp >= 1.0) {
            if (n > 2 && Sxx > 0.0 && Syy > 0.0) {
                if (raw_scale > 0.0) {
                    double two_nll = 0.0;
                    if (R1 > 0.0 && R1 < 1.0) {
                        two_nll = -((double)n) * log1p(-R1);
                    } else if (R1 >= 1.0 - 1e-15) {
                        two_nll = -((double)n) * log(1e-15);
                    }
                    likelihood = gbls_one_sided_nll(two_nll, true);
                } else {
                    double sae_neg = 0.0;
                    for (int i = 0; i < n; i++) {
                        double y_val = (double)gb_sorted_y(buffer, sorted, keep_indices, i);
                        sae_neg += fabs(y_val - raw_scale * model[i]);
                    }
                    double r1_neg = 0.0;
                    if (sae0 > 0.0) {
                        r1_neg = 1.0 - (sae_neg / sae0);
                        if (r1_neg < 0.0) r1_neg = 0.0;
                        if (r1_neg > (1.0 - 1e-15)) r1_neg = 1.0 - 1e-15;
                    }
                    double two_nll_neg = 0.0;
                    if (r1_neg > 0.0 && r1_neg < 1.0) {
                        two_nll_neg = -((double)n) * log1p(-r1_neg);
                    } else if (r1_neg >= 1.0 - 1e-15) {
                        two_nll_neg = -((double)n) * log(1e-15);
                    }
                    likelihood = gbls_one_sided_nll(two_nll_neg, false);
                }
            }
        } else {
            if (R1 > 0.0 && R1 < 1.0) {
                likelihood = -((double)n) * log1p(-R1);
            } else if (R1 >= 1.0 - 1e-15) {
                likelihood = -((double)n) * log(1e-15);
            }
        }

        projection->sorted = sorted;
        projection->model = model;
        projection->scale = scale;
        projection->min_model = min_model;
        projection->max_model = max_model;
        projection->Sxx = Sxx;
        projection->Syy = Syy;
        projection->Sxy = Sxy;
        projection->stat = R1;
        projection->likelihood = likelihood;
        projection->n = n;
        return true;
    }

    /* NORM_L2 unweighted fast path */
    double* tmp = (double*)(buffer->buf[0]);
    double* output = (double*)(buffer->buf[2]);
    if (keep_indices) {
        for (int i = 0; i < n; i++) output[i] = (double)gb_sorted_y(buffer, sorted, true, i);
        convolve_array_ext(output, tmp, output, r, n, scratch_elems);
    } else {
        convolve_ext(sorted, tmp, output, r, n, scratch_elems);
    }

    double min_model = 0.0;
    double max_model = 0.0;
    double Sxx = 0.0;
    double Syy = 0.0;
    double Sxy = 0.0;
    double correction = corr(r);
    for (int i = 0; i < n; i++) {
        double y_val = (double)gb_sorted_y(buffer, sorted, keep_indices, i);
        double smooth_val = (output[i] - (correction * y_val)) * model_multiplier;
        output[i] = smooth_val;
        if (i == 0 || smooth_val < min_model) min_model = smooth_val;
        if (i == 0 || smooth_val > max_model) max_model = smooth_val;

        Sxx += smooth_val * smooth_val;
        Syy += y_val * y_val;
        Sxy += y_val * smooth_val;
    }

    double scale = 0.0;
    double R2 = 0.0;
    double likelihood = 0.0;
    if (Sxx > 0.0 && Syy > 0.0) {
        double raw_scale = Sxy / Sxx;
        scale = clamp_gbls_scale(raw_scale, gbClamp);
        double explained = ((2.0 * scale * Sxy) - (scale * scale * Sxx)) / Syy;
        R2 = explained;
        if (R2 <= 0.0) R2 = 0.0;
        if (R2 > (1.0 - 1e-15)) R2 = 1.0 - 1e-15;

        if (gbClamp >= 1.0) {
            if (n > 2) {
                if (raw_scale > 0.0) {
                    likelihood = gbls_one_sided_nll(lnFAP(2, 1, R2, n), true);
                } else {
                    double neg_r2 = (raw_scale * Sxy) / Syy;
                    if (neg_r2 < 0.0) neg_r2 = 0.0;
                    if (neg_r2 > (1.0 - 1e-15)) neg_r2 = 1.0 - 1e-15;
                    likelihood = gbls_one_sided_nll(lnFAP(2, 1, neg_r2, n), false);
                }
            }
        } else {
            likelihood = lnFAP(2, 1, R2, n);
        }
    }

    projection->sorted = sorted;
    projection->model = output;
    projection->scale = scale;
    projection->min_model = min_model;
    projection->max_model = max_model;
    projection->Sxx = Sxx;
    projection->Syy = Syy;
    projection->Sxy = Sxy;
    projection->stat = R2;
    projection->likelihood = likelihood;
    projection->n = n;
    return true;
}

/* Backwards-compatible wrapper defaulting to SORT_MODE_AUTO. */
static inline bool gb_prepare_projection(buffer_t* buffer, double freq, bool keep_indices, float gbAlpha, double model_multiplier, double gbClamp,
                                         norm_type norm, gb_projection_t* projection) {
    return gb_prepare_projection_ex(buffer, freq, keep_indices, gbAlpha, model_multiplier, gbClamp, norm, SORT_MODE_AUTO, projection);
}

static inline float get_r2_ex(buffer_t* buffer, double freq, float* amp, bool prewhiten, float gbAlpha, double gbClamp, norm_type norm, sort_mode_t sort_mode,
                              float* likelihood_out) {
    gb_projection_t projection = {0};
    if (!gb_prepare_projection_ex(buffer, freq, prewhiten, gbAlpha, 1.0, gbClamp, norm, sort_mode, &projection)) return 0.0f;

    float stat = (float)projection.stat;
    if (likelihood_out) {
        *likelihood_out = (float)projection.likelihood;
    }
    if (amp) {
        *amp = (float)(fabs(projection.scale) * (projection.max_model - projection.min_model));
    }
    if (prewhiten) {
        const uint64_t* sorted_u64 = (const uint64_t*)projection.sorted;
        for (int i = 0; i < projection.n; i++) {
            buffer->y[phase_unpack_index(sorted_u64[i])] -= (float)(projection.scale * projection.model[i]);
        }
    }
    return stat;
}

static inline float get_r2(buffer_t* buffer, double freq, float* amp, bool prewhiten, float gbAlpha, double gbClamp, norm_type norm, float* likelihood_out) {
    return get_r2_ex(buffer, freq, amp, prewhiten, gbAlpha, gbClamp, norm, SORT_MODE_AUTO, likelihood_out);
}

static inline float get_gbaw_t_ex(buffer_t* buffer, double freq, float* amp, float gbAlpha, double gbClamp, sort_mode_t sort_mode) {
    if (!buffer || buffer->n == 0) return 0.0f;
    double ref = 0.0;
    double res = 0.0;

    int r = gb_convolution_radius(buffer->n, gbAlpha);
    double correction = corr(r);
    double multiplier = 1.0 / (1.0 - correction);
    gb_projection_t projection = {0};
    if (!gb_prepare_projection_ex(buffer, freq, false, gbAlpha, multiplier, gbClamp, NORM_L2, sort_mode, &projection)) return 0.0f;

    for (int i = 0; i < projection.n; i++) {
        double y_val = (double)(projection.sorted[i].parts.val);
        double model = projection.model[i];
        res += (y_val - model) * (y_val - model);
        ref += (y_val + model) * (y_val + model);
    }

    if (amp) {
        *amp = (float)(fabs(projection.scale) * (projection.max_model - projection.min_model));
    }
    return (float)(ref / res);
}

static inline float get_gbaw_t(buffer_t* buffer, double freq, float* amp, float gbAlpha, double gbClamp) {
    return get_gbaw_t_ex(buffer, freq, amp, gbAlpha, gbClamp, SORT_MODE_AUTO);
}
#endif /* IHSNPEAKS_CONV_KERNELS_ONLY */

/* ========================================================================= */
/* Runtime & Build-Time Calibration for GB 4-Pass Convolution                */
/* ========================================================================= */

static inline double gb_cal_now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static inline int gb_cal_cmp_double(const void* a, const void* b) {
    double da = *(const double*)a;
    double db = *(const double*)b;
    return (da > db) - (da < db);
}

static inline double gb_cal_median(double* v, int n) {
    qsort(v, (size_t)n, sizeof(double), gb_cal_cmp_double);
    return v[n / 2];
}

/*
 * Benchmark all 4 double-precision GB strategies across the 6 N buckets
 * (64, 256, 1024, 4096, 16384, 65536), verify numerical accuracy against the
 * scalar reference, and populate out->gb_strat[0..5].
 * level: 0 = fast, 1 = standard, 2 = exhaustive.
 */
static inline int gb_calibrate_runtime(conv_scaling_t* out, int level) {
    if (!out) return -1;
    const int rounds = (level <= 0) ? 3 : ((level == 1) ? 5 : 9);
    const int max_n = CONV_BUCKET_CALIB_N[CONV_N_BUCKETS - 1];
    const size_t scratch_elems = gb_scratch_elems((size_t)max_n);
    const size_t alloc_bytes = ((scratch_elems * sizeof(double)) + 63U) & ~((size_t)63U);

    double* src = (double*)aligned_alloc(64, alloc_bytes);
    double* tmp = (double*)aligned_alloc(64, alloc_bytes);
    double* dst = (double*)aligned_alloc(64, alloc_bytes);
    double* ref = (double*)aligned_alloc(64, alloc_bytes);
    if (!src || !tmp || !dst || !ref) {
        free(src);
        free(tmp);
        free(dst);
        free(ref);
        return -1;
    }

    for (int i = 0; i < max_n; ++i) {
        src[i] = sin((double)i * 0.037) + 0.35 * cos((double)i * 0.113) + 0.05 * sin((double)i * 0.71);
    }

    double samples[CONV_STRAT_COUNT][16];
    for (int b = 0; b < CONV_N_BUCKETS; ++b) {
        int n = CONV_BUCKET_CALIB_N[b];
        int r = gb_convolution_radius((uint32_t)n, 0.125f);
        int iters = (n <= 256) ? 200 : ((n <= 2048) ? 60 : ((n <= 16384) ? 16 : 6));
        if (level <= 0 && iters > 20) iters /= 2;

        /* Reference output (scalar) & accuracy verification of all strategies. */
        convolve_array_with_strat(src, tmp, ref, r, n, scratch_elems, CONV_STRAT_SCALAR);
        double ref_norm = 1e-12;
        for (int i = 0; i < n; ++i) {
            double av = fabs(ref[i]);
            if (av > ref_norm) ref_norm = av;
        }

        bool valid_strat[CONV_STRAT_COUNT] = {true, true, true, true};
        for (int s = 1; s < CONV_STRAT_COUNT; ++s) {
            convolve_array_with_strat(src, tmp, dst, r, n, scratch_elems, (conv_strat_t)s);
            double max_err = 0.0;
            for (int i = 0; i < n; ++i) {
                double e = fabs(dst[i] - ref[i]);
                if (!double_is_finite_bits(dst[i]) || e > max_err) max_err = e;
            }
            if (!double_is_finite_bits(max_err) || max_err > 1e-9 * ref_norm) {
                valid_strat[s] = false;
            }
        }

        /* Interleaved timing rounds to suppress frequency scaling & thermal drift. */
        for (int rnd = 0; rnd < rounds; ++rnd) {
            for (int k = 0; k < CONV_STRAT_COUNT; ++k) {
                int s = (k + rnd) % CONV_STRAT_COUNT;
                if (!valid_strat[s]) {
                    samples[s][rnd] = 1e30;
                    continue;
                }
                double t0 = gb_cal_now_sec();
                for (int it = 0; it < iters; ++it) {
                    convolve_array_with_strat(src, tmp, dst, r, n, scratch_elems, (conv_strat_t)s);
                }
                samples[s][rnd] = (gb_cal_now_sec() - t0) / (double)iters;
            }
        }

        int best_s = CONV_STRAT_SCALAR;
        double best_t = 1e30;
        for (int s = 0; s < CONV_STRAT_COUNT; ++s) {
            if (!valid_strat[s]) continue;
            double med = gb_cal_median(samples[s], rounds);
            if (med < best_t) {
                best_t = med;
                best_s = s;
            }
        }
        out->gb_strat[b] = (uint8_t)best_s;
    }

    out->valid = 1U;
    free(src);
    free(tmp);
    free(dst);
    free(ref);
    return 0;
}

#endif /* IHSNPEAKS_GB_H */
