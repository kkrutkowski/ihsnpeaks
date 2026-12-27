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

static inline DVEC dvec_min(DVEC a, DVEC b) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d va, vb;
    memcpy(&va, &a.data, sizeof(va));
    memcpy(&vb, &b.data, sizeof(vb));
    va = _mm512_min_pd(va, vb);
    memcpy(&a.data, &va, sizeof(va));
    return a;
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d va, vb;
    memcpy(&va, &a.data, sizeof(va));
    memcpy(&vb, &b.data, sizeof(vb));
    va = _mm256_min_pd(va, vb);
    memcpy(&a.data, &va, sizeof(va));
    return a;
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d va, vb;
    memcpy(&va, &a.data, sizeof(va));
    memcpy(&vb, &b.data, sizeof(vb));
    va = _mm_min_pd(va, vb);
    memcpy(&a.data, &va, sizeof(va));
    return a;
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t va, vb;
    memcpy(&va, &a.data, sizeof(va));
    memcpy(&vb, &b.data, sizeof(vb));
    va = vminq_f64(va, vb);
    memcpy(&a.data, &va, sizeof(va));
    return a;
#else
    DVEC r;
    for (int k = 0; k < DVEC_LEN; ++k) {
        r.values[k] = (a.values[k] < b.values[k]) ? a.values[k] : b.values[k];
    }
    return r;
#endif
}

static inline double dvec_hmax(DVEC v) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d d;
    memcpy(&d, &v.data, sizeof(d));
    return _mm512_reduce_max_pd(d);
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d d;
    memcpy(&d, &v.data, sizeof(d));
    __m128d lo = _mm256_castpd256_pd128(d);
    __m128d hi = _mm256_extractf128_pd(d, 1);
    __m128d m = _mm_max_pd(lo, hi);
    return _mm_cvtsd_f64(_mm_max_sd(m, _mm_unpackhi_pd(m, m)));
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d d;
    memcpy(&d, &v.data, sizeof(d));
    return _mm_cvtsd_f64(_mm_max_sd(d, _mm_unpackhi_pd(d, d)));
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t d;
    memcpy(&d, &v.data, sizeof(d));
    return vmaxvq_f64(d);
#else
    double m = v.values[0];
    for (int k = 1; k < DVEC_LEN; ++k) {
        if (v.values[k] > m) m = v.values[k];
    }
    return m;
#endif
}

static inline double dvec_hmin(DVEC v) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d d;
    memcpy(&d, &v.data, sizeof(d));
    return _mm512_reduce_min_pd(d);
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d d;
    memcpy(&d, &v.data, sizeof(d));
    __m128d lo = _mm256_castpd256_pd128(d);
    __m128d hi = _mm256_extractf128_pd(d, 1);
    __m128d m = _mm_min_pd(lo, hi);
    return _mm_cvtsd_f64(_mm_min_sd(m, _mm_unpackhi_pd(m, m)));
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d d;
    memcpy(&d, &v.data, sizeof(d));
    return _mm_cvtsd_f64(_mm_min_sd(d, _mm_unpackhi_pd(d, d)));
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t d;
    memcpy(&d, &v.data, sizeof(d));
    return vminvq_f64(d);
#else
    double m = v.values[0];
    for (int k = 1; k < DVEC_LEN; ++k) {
        if (v.values[k] < m) m = v.values[k];
    }
    return m;
#endif
}

static inline double dvec_hsum(DVEC v) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d d;
    memcpy(&d, &v.data, sizeof(d));
    return _mm512_reduce_add_pd(d);
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d d;
    memcpy(&d, &v.data, sizeof(d));
    __m128d lo = _mm256_castpd256_pd128(d);
    __m128d hi = _mm256_extractf128_pd(d, 1);
    __m128d s = _mm_add_pd(lo, hi);
    return _mm_cvtsd_f64(_mm_add_sd(s, _mm_unpackhi_pd(s, s)));
#elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128d d;
    memcpy(&d, &v.data, sizeof(d));
    return _mm_cvtsd_f64(_mm_add_sd(d, _mm_unpackhi_pd(d, d)));
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t d;
    memcpy(&d, &v.data, sizeof(d));
    return vaddvq_f64(d);
#else
    double s = v.values[0];
    for (int k = 1; k < DVEC_LEN; ++k) s += v.values[k];
    return s;
#endif
}

/* Vectorized double-precision sum of p[0..len-1] (avoids serial vaddsd init chain). */
static inline double gb_sum_dvec(const double* p, int len) {
    DVEC acc = SET_DVEC(0.0);
    int k = 0;
    for (; k + DVEC_LEN <= len; k += DVEC_LEN) {
        acc.data = acc.data + dvec_loadu(p + k).data;
    }
    double s = dvec_hsum(acc);
    for (; k < len; ++k) s += p[k];
    return s;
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

/* Exact wrap-safe fallback for tiny n <= 2*r+1 (boxcar wraps around phase [0, 1)). */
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
    double sum = gb_sum_dvec(ext, W);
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
    double sum0 = gb_sum_dvec(ext, W);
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
    double s0 = gb_sum_dvec(ext, W);
    carry.values[0] = s0;
    dst[0] = (scale == 1.0) ? s0 : (s0 * scale);
    for (int c = 1; c < V; ++c) {
        carry.values[c] = gb_sum_dvec(ext + (c * C), W);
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

static inline void convolve_array_preloaded_with_strat(double* temp, double* out, int r, int n, conv_strat_t strat) {
    const int W = (2 * r) + 1;
    double width = (double)W;
    double inv_width = 1.0 / width;
    double norm = inv_width * inv_width;
    norm *= norm;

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

static inline void convolve_array_preloaded_ext(double* temp, double* out, int r, int n) {
    conv_strat_t strat = (conv_strat_t)conv_get_scaling()->gb_strat[conv_n_bucket(n)];
    convolve_array_preloaded_with_strat(temp, out, r, n, strat);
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

    /* Prepare pass 0 input at out[r .. r + n - 1] with circular halo [0..r-1] & [r+n..n+2r-1]. */
    if (out == in) {
        memmove(out + r, in, (size_t)n * sizeof(double));
    } else {
        memcpy(out + r, in, (size_t)n * sizeof(double));
    }
    convolve_array_preloaded_with_strat(temp, out, r, n, strat);
}

static inline void convolve_array_ext(const double* in, double* temp, double* out, int r, int n, size_t scratch_elems) {
    conv_strat_t strat = (conv_strat_t)conv_get_scaling()->gb_strat[conv_n_bucket(n)];
    convolve_array_with_strat(in, temp, out, r, n, scratch_elems, strat);
}

/* ========================================================================= */
/* Calibrated kvpair -> double Unpack Kernels (Scalar / Shuffle / vgather)   */
/* ========================================================================= */

static inline void kv_unpack_val_to_double_strat(const uint64_t* restrict src, double* restrict dst, int n, kv_unpack_val_strat_t strat) {
    if (n <= 0) return;
#if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
    if (strat == KV_UNPACK_VAL_GATHER) {
#    if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
        const __m512i vidx16 = _mm512_setr_epi32(1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
        int i = 0;
        for (; i + 16 <= n; i += 16) {
            __m512 yf = _mm512_i32gather_ps(vidx16, (const float*)(src + i), 4);
            _mm512_storeu_pd(dst + i, _mm512_cvtps_pd(_mm512_castps512_ps256(yf)));
            _mm512_storeu_pd(dst + i + 8, _mm512_cvtps_pd(_mm512_extractf32x8_ps(yf, 1)));
        }
        for (; i < n; ++i) {
            uint32_t u = (uint32_t)(src[i] >> 32U);
            float f;
            memcpy(&f, &u, sizeof(f));
            dst[i] = (double)f;
        }
        return;
#    elif (VEC_BYTES == 32) && defined(__AVX2__) && (defined(__x86_64__) || defined(__i386__))
        const __m128i vidx = _mm_setr_epi32(1, 3, 5, 7);
        int i = 0;
        for (; i + 4 <= n; i += 4) {
            __m128 yf = _mm_i32gather_ps((const float*)(src + i), vidx, 4);
            __m256d yd = _mm256_cvtps_pd(yf);
            _mm256_storeu_pd(dst + i, yd);
        }
        for (; i < n; ++i) {
            uint32_t u = (uint32_t)(src[i] >> 32U);
            float f;
            memcpy(&f, &u, sizeof(f));
            dst[i] = (double)f;
        }
        return;
#    else
        strat = KV_UNPACK_VAL_SHUFFLE;
#    endif
    }

    if (strat == KV_UNPACK_VAL_SHUFFLE) {
        int i = 0;
#    if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
        const __m512i vperm = _mm512_setr_epi32(1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
        for (; i + 16 <= n; i += 16) {
            __m512 a = _mm512_loadu_ps((const float*)(src + i));
            __m512 b = _mm512_loadu_ps((const float*)(src + i + 8));
            __m512 yf = _mm512_permutex2var_ps(a, vperm, b);
            _mm512_storeu_pd(dst + i, _mm512_cvtps_pd(_mm512_castps512_ps256(yf)));
            _mm512_storeu_pd(dst + i + 8, _mm512_cvtps_pd(_mm512_extractf32x8_ps(yf, 1)));
        }
#    elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
        for (; i + 4 <= n; i += 4) {
            __m128 a0 = _mm_loadu_ps((const float*)(src + i));
            __m128 a1 = _mm_loadu_ps((const float*)(src + i + 2));
            __m128 yf = _mm_shuffle_ps(a0, a1, _MM_SHUFFLE(3, 1, 3, 1));
            _mm256_storeu_pd(dst + i, _mm256_cvtps_pd(yf));
        }
#    elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
        for (; i + 4 <= n; i += 4) {
            __m128 a0 = _mm_loadu_ps((const float*)(src + i));
            __m128 a1 = _mm_loadu_ps((const float*)(src + i + 2));
            __m128 yf = _mm_shuffle_ps(a0, a1, _MM_SHUFFLE(3, 1, 3, 1));
            _mm_storeu_pd(dst + i, _mm_cvtps_pd(yf));
            _mm_storeu_pd(dst + i + 2, _mm_cvtps_pd(_mm_movehl_ps(yf, yf)));
        }
#    elif (VEC_BYTES == 16) && defined(__aarch64__)
        for (; i + 4 <= n; i += 4) {
            float32x4_t a0 = vld1q_f32((const float*)(src + i));
            float32x4_t a1 = vld1q_f32((const float*)(src + i + 2));
            float32x4_t yf = vuzp2q_f32(a0, a1);
            vst1q_f64(dst + i, vcvt_f64_f32(vget_low_f32(yf)));
            vst1q_f64(dst + i + 2, vcvt_high_f64_f32(yf));
        }
#    else
        for (; i + DVEC_LEN <= n; i += DVEC_LEN) {
            vecu64_data v;
            memcpy(&v, src + i, sizeof(v));
            vecu32_half u32 = __builtin_convertvector(v >> 32U, vecu32_half);
            vecf_half vf;
            memcpy(&vf, &u32, sizeof(vf));
            vecd_data vd = __builtin_convertvector(vf, vecd_data);
            memcpy(dst + i, &vd, sizeof(vd));
        }
#    endif
        for (; i < n; ++i) {
            uint32_t u = (uint32_t)(src[i] >> 32U);
            float f;
            memcpy(&f, &u, sizeof(f));
            dst[i] = (double)f;
        }
        return;
    }

    int i = 0;
    for (; i + 4 <= n; i += 4) {
        uint32_t u0 = (uint32_t)(src[i + 0] >> 32U);
        uint32_t u1 = (uint32_t)(src[i + 1] >> 32U);
        uint32_t u2 = (uint32_t)(src[i + 2] >> 32U);
        uint32_t u3 = (uint32_t)(src[i + 3] >> 32U);
        float f0, f1, f2, f3;
        memcpy(&f0, &u0, sizeof(f0));
        memcpy(&f1, &u1, sizeof(f1));
        memcpy(&f2, &u2, sizeof(f2));
        memcpy(&f3, &u3, sizeof(f3));
        dst[i + 0] = (double)f0;
        dst[i + 1] = (double)f1;
        dst[i + 2] = (double)f2;
        dst[i + 3] = (double)f3;
    }
    for (; i < n; ++i) {
        uint32_t u = (uint32_t)(src[i] >> 32U);
        float f;
        memcpy(&f, &u, sizeof(f));
        dst[i] = (double)f;
    }
#else
    (void)strat;
    for (int i = 0; i < n; ++i) {
        float f;
        memcpy(&f, ((const char*)(src + i)) + 4, sizeof(f));
        dst[i] = (double)f;
    }
#endif
}

static inline void kv_unpack_idx_to_double_strat(const uint64_t* restrict sorted, const float* restrict y, double* restrict dst, int n,
                                                 kv_unpack_idx_strat_t strat) {
    if (n <= 0) return;
    if (strat == KV_UNPACK_IDX_GATHER) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
        int i = 0;
        for (; i + 16 <= n; i += 16) {
            __m512i s0 = _mm512_loadu_si512((const void*)(sorted + i));
            __m512i s1 = _mm512_loadu_si512((const void*)(sorted + i + 8));
            __m256i idx0 = _mm512_cvtepi64_epi32(_mm512_srli_epi64(s0, 16));
            __m256i idx1 = _mm512_cvtepi64_epi32(_mm512_srli_epi64(s1, 16));
            __m512i idx16 = _mm512_inserti64x4(_mm512_castsi256_si512(idx0), idx1, 1);
            __m512 yf = _mm512_i32gather_ps(idx16, y, 4);
            _mm512_storeu_pd(dst + i, _mm512_cvtps_pd(_mm512_castps512_ps256(yf)));
            _mm512_storeu_pd(dst + i + 8, _mm512_cvtps_pd(_mm512_extractf32x8_ps(yf, 1)));
        }
        for (; i < n; ++i) {
            dst[i] = (double)y[(uint32_t)(sorted[i] >> 16U)];
        }
        return;
#elif (VEC_BYTES == 32) && defined(__AVX2__) && (defined(__x86_64__) || defined(__i386__))
        const __m256i perm = _mm256_setr_epi32(0, 2, 4, 6, 0, 0, 0, 0);
        int i = 0;
        for (; i + 4 <= n; i += 4) {
            __m256i s = _mm256_loadu_si256((const __m256i*)(sorted + i));
            __m256i sh = _mm256_srli_epi64(s, 16);
            __m128i idx = _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(sh, perm));
            __m128 yf = _mm_i32gather_ps(y, idx, 4);
            __m256d yd = _mm256_cvtps_pd(yf);
            _mm256_storeu_pd(dst + i, yd);
        }
        for (; i < n; ++i) {
            dst[i] = (double)y[(uint32_t)(sorted[i] >> 16U)];
        }
        return;
#endif
    }

    int i = 0;
    for (; i + 4 <= n; i += 4) {
        dst[i + 0] = (double)y[(uint32_t)(sorted[i + 0] >> 16U)];
        dst[i + 1] = (double)y[(uint32_t)(sorted[i + 1] >> 16U)];
        dst[i + 2] = (double)y[(uint32_t)(sorted[i + 2] >> 16U)];
        dst[i + 3] = (double)y[(uint32_t)(sorted[i + 3] >> 16U)];
    }
    for (; i < n; ++i) {
        dst[i] = (double)y[(uint32_t)(sorted[i] >> 16U)];
    }
}

static inline void kv_unpack_val_to_double(const uint64_t* src, double* dst, int n) {
    kv_unpack_val_strat_t strat = (kv_unpack_val_strat_t)conv_get_scaling()->unpack_val_strat[conv_n_bucket(n)];
    kv_unpack_val_to_double_strat(src, dst, n, strat);
}

static inline void kv_unpack_idx_to_double(const uint64_t* sorted, const float* y, double* dst, int n) {
    kv_unpack_idx_strat_t strat = (kv_unpack_idx_strat_t)conv_get_scaling()->unpack_idx_strat[conv_n_bucket(n)];
    kv_unpack_idx_to_double_strat(sorted, y, dst, n, strat);
}

/* Register-level load of DVEC_LEN packed kvpair float values as doubles. */
static inline DVEC kv_load_val_dvec(const uint64_t* p) {
#if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
#    if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m256 a0 = _mm256_loadu_ps((const float*)p);
    __m256 a1 = _mm256_loadu_ps((const float*)(p + 4));
    __m256 sh = _mm256_shuffle_ps(a0, a1, _MM_SHUFFLE(3, 1, 3, 1));
    __m256 yf = _mm256_permutevar8x32_ps(sh, _mm256_setr_epi32(0, 1, 4, 5, 2, 3, 6, 7));
    __m512d d = _mm512_cvtps_pd(yf);
    DVEC out;
    memcpy(&out.data, &d, sizeof(d));
    return out;
#    elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m128 a0 = _mm_loadu_ps((const float*)p);
    __m128 a1 = _mm_loadu_ps((const float*)(p + 2));
    __m128 yf = _mm_shuffle_ps(a0, a1, _MM_SHUFFLE(3, 1, 3, 1));
    __m256d d = _mm256_cvtps_pd(yf);
    DVEC out;
    memcpy(&out.data, &d, sizeof(d));
    return out;
#    elif (VEC_BYTES == 16) && defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__))
    __m128 a0 = _mm_loadu_ps((const float*)p);
    __m128 yf = _mm_shuffle_ps(a0, a0, _MM_SHUFFLE(3, 1, 3, 1));
    __m128d d = _mm_cvtps_pd(yf);
    DVEC out;
    memcpy(&out.data, &d, sizeof(d));
    return out;
#    elif (VEC_BYTES == 16) && defined(__aarch64__)
    float32x4_t a0 = vld1q_f32((const float*)p);
    float32x2_t yf = vget_low_f32(vuzp2q_f32(a0, a0));
    float64x2_t d = vcvt_f64_f32(yf);
    DVEC out;
    memcpy(&out.data, &d, sizeof(d));
    return out;
#    else
    DVEC out;
    for (int k = 0; k < DVEC_LEN; ++k) {
        uint32_t u = (uint32_t)(p[k] >> 32U);
        float fv;
        memcpy(&fv, &u, sizeof(fv));
        out.values[k] = (double)fv;
    }
    return out;
#    endif
#else
    DVEC out;
    for (int k = 0; k < DVEC_LEN; ++k) {
        float fv;
        memcpy(&fv, ((const char*)(p + k)) + 4, sizeof(fv));
        out.values[k] = (double)fv;
    }
    return out;
#endif
}

typedef struct {
    double Sxx;
    double Syy;
    double Sxy;
    double min_model;
    double max_model;
    double res;
    double ref;
} gb_l2_reduce_t;

/*
 * Pass 3 of 4-pass circular Gaussian blur fused directly with double-precision
 * SIMD OLS (GBLS) or residual/reference (GBAW) reduction.
 * Eliminates writing Pass-3 outputs to memory, re-reading them in a 5th OLS
 * pass, writing smooth_val back to output[], and (for GBAW) buf[3] y_sorted.
 */
static inline gb_l2_reduce_t gb_convolve_pass3_reduce_l2(const uint64_t* restrict sorted, double* restrict temp, double* restrict out, int r, int n,
                                                         double correction, double model_multiplier, bool is_gbaw, bool need_amp) {
    const int W = (2 * r) + 1;
    const double inv_width = 1.0 / (double)W;
    double norm = inv_width * inv_width;
    norm *= norm;

    const conv_strat_t strat = (conv_strat_t)conv_get_scaling()->gb_strat[conv_n_bucket(n)];

    /* Unpack into out + r and run Passes 0, 1, 2 using calibrated strategy. */
    kv_unpack_val_to_double(sorted, out + r, n);
    gb_fill_halo_inplace(out, r, n);

    gb_run_pass(out, temp + r, W, n, 1.0, strat);
    gb_fill_halo_inplace(temp, r, n);

    gb_run_pass(temp, out + r, W, n, 1.0, strat);
    gb_fill_halo_inplace(out, r, n);

    gb_run_pass(out, temp + r, W, n, 1.0, strat);
    gb_fill_halo_inplace(temp, r, n);

    /* Pass 3 fused with double-precision SIMD reduction in registers. */
    double sum0 = gb_sum_dvec(temp, W);
    uint32_t u0 = (uint32_t)(sorted[0] >> 32U);
    float f0;
    memcpy(&f0, &u0, sizeof(f0));
    double y0 = (double)f0;
    double sm0 = ((sum0 * norm) - (correction * y0)) * model_multiplier;

    double Sxx = (!is_gbaw || need_amp) ? (sm0 * sm0) : 0.0;
    double Syy = (!is_gbaw || need_amp) ? (y0 * y0) : 0.0;
    double Sxy = (!is_gbaw || need_amp) ? (y0 * sm0) : 0.0;
    double min_m = sm0;
    double max_m = sm0;
    double res = is_gbaw ? ((y0 - sm0) * (y0 - sm0)) : 0.0;
    double ref = is_gbaw ? ((y0 + sm0) * (y0 + sm0)) : 0.0;

    const int m = n - 1;
    int j = 0;

    if (strat == CONV_STRAT_SCALAR) {
        double sc = sum0;
        for (; j < m; ++j) {
            sc += temp[j + W] - temp[j];
            uint32_t u = (uint32_t)(sorted[j + 1] >> 32U);
            float fv;
            memcpy(&fv, &u, sizeof(fv));
            double yv = (double)fv;
            double sm = ((sc * norm) - (correction * yv)) * model_multiplier;
            if (!is_gbaw || need_amp) {
                Sxx += sm * sm;
                Syy += yv * yv;
                Sxy += yv * sm;
            }
            if (need_amp) {
                if (sm < min_m) min_m = sm;
                if (sm > max_m) max_m = sm;
            }
            if (is_gbaw) {
                double d = yv - sm;
                double s = yv + sm;
                res += d * d;
                ref += s * s;
            }
        }
        return (gb_l2_reduce_t){Sxx, Syy, Sxy, min_m, max_m, res, ref};
    }

    const DVEC v_norm = SET_DVEC(norm);
    const DVEC v_corr = SET_DVEC(correction);
    const DVEC v_mult = SET_DVEC(model_multiplier);
    const bool apply_mult = (model_multiplier != 1.0);
    const bool do_ols = (!is_gbaw || need_amp);
    DVEC carry = SET_DVEC(sum0);
    DVEC v_Sxx = SET_DVEC(0.0);
    DVEC v_Syy = SET_DVEC(0.0);
    DVEC v_Sxy = SET_DVEC(0.0);
    DVEC v_min = SET_DVEC(sm0);
    DVEC v_max = SET_DVEC(sm0);
    DVEC v_res = SET_DVEC(0.0);
    DVEC v_ref = SET_DVEC(0.0);

#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__)) && defined(__BYTE_ORDER__) && \
    (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
    const __m512i vperm16 = _mm512_setr_epi32(1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
    for (; j + 16 <= m; j += 16) {
        __m512 a = _mm512_loadu_ps((const float*)(sorted + j + 1));
        __m512 b = _mm512_loadu_ps((const float*)(sorted + j + 9));
        __m512 yf = _mm512_permutex2var_ps(a, vperm16, b);

        /* First 8 lanes */
        DVEC d0 = {.data = dvec_loadu(temp + j + W).data - dvec_loadu(temp + j).data};
        DVEC sc0 = dvec_scan_inclusive(d0);
        DVEC p3_0 = {.data = sc0.data + carry.data};
        carry.data = carry.data + dvec_broadcast_last(sc0).data;

        __m512d yd0_m = _mm512_cvtps_pd(_mm512_castps512_ps256(yf));
        DVEC yd0;
        memcpy(&yd0.data, &yd0_m, sizeof(yd0_m));
        DVEC sm_0 = {.data = (p3_0.data * v_norm.data) - (v_corr.data * yd0.data)};
        if (apply_mult) sm_0.data *= v_mult.data;
        if (do_ols) {
            v_Sxx.data += sm_0.data * sm_0.data;
            v_Syy.data += yd0.data * yd0.data;
            v_Sxy.data += yd0.data * sm_0.data;
        }
        if (need_amp) {
            v_min = dvec_min(v_min, sm_0);
            v_max = dvec_max(v_max, sm_0);
        }
        if (is_gbaw) {
            vecd_data dd = yd0.data - sm_0.data;
            vecd_data ss = yd0.data + sm_0.data;
            v_res.data += dd * dd;
            v_ref.data += ss * ss;
        }

        /* Second 8 lanes */
        DVEC d1 = {.data = dvec_loadu(temp + j + 8 + W).data - dvec_loadu(temp + j + 8).data};
        DVEC sc1 = dvec_scan_inclusive(d1);
        DVEC p3_1 = {.data = sc1.data + carry.data};
        carry.data = carry.data + dvec_broadcast_last(sc1).data;

        __m512d yd1_m = _mm512_cvtps_pd(_mm512_extractf32x8_ps(yf, 1));
        DVEC yd1;
        memcpy(&yd1.data, &yd1_m, sizeof(yd1_m));
        DVEC sm_1 = {.data = (p3_1.data * v_norm.data) - (v_corr.data * yd1.data)};
        if (apply_mult) sm_1.data *= v_mult.data;
        if (do_ols) {
            v_Sxx.data += sm_1.data * sm_1.data;
            v_Syy.data += yd1.data * yd1.data;
            v_Sxy.data += yd1.data * sm_1.data;
        }
        if (need_amp) {
            v_min = dvec_min(v_min, sm_1);
            v_max = dvec_max(v_max, sm_1);
        }
        if (is_gbaw) {
            vecd_data dd = yd1.data - sm_1.data;
            vecd_data ss = yd1.data + sm_1.data;
            v_res.data += dd * dd;
            v_ref.data += ss * ss;
        }
    }
#endif
    for (; j + DVEC_LEN <= m; j += DVEC_LEN) {
        DVEC d = {.data = dvec_loadu(temp + j + W).data - dvec_loadu(temp + j).data};
        DVEC sc = dvec_scan_inclusive(d);
        DVEC p3 = {.data = sc.data + carry.data};
        carry.data = carry.data + dvec_broadcast_last(sc).data;

        DVEC yd = kv_load_val_dvec(sorted + j + 1);
        DVEC sm = {.data = (p3.data * v_norm.data) - (v_corr.data * yd.data)};
        if (apply_mult) sm.data *= v_mult.data;
        if (do_ols) {
            v_Sxx.data += sm.data * sm.data;
            v_Syy.data += yd.data * yd.data;
            v_Sxy.data += yd.data * sm.data;
        }
        if (need_amp) {
            v_min = dvec_min(v_min, sm);
            v_max = dvec_max(v_max, sm);
        }
        if (is_gbaw) {
            vecd_data dd = yd.data - sm.data;
            vecd_data ss = yd.data + sm.data;
            v_res.data += dd * dd;
            v_ref.data += ss * ss;
        }
    }

    if (do_ols) {
        Sxx += dvec_hsum(v_Sxx);
        Syy += dvec_hsum(v_Syy);
        Sxy += dvec_hsum(v_Sxy);
    }
    if (need_amp) {
        min_m = dvec_hmin(v_min);
        max_m = dvec_hmax(v_max);
    }
    if (is_gbaw) {
        res += dvec_hsum(v_res);
        ref += dvec_hsum(v_ref);
    }

    double sc = carry.values[0];
    for (; j < m; ++j) {
        sc += temp[j + W] - temp[j];
        uint32_t u = (uint32_t)(sorted[j + 1] >> 32U);
        float fv;
        memcpy(&fv, &u, sizeof(fv));
        double yv = (double)fv;
        double sm = ((sc * norm) - (correction * yv)) * model_multiplier;
        if (do_ols) {
            Sxx += sm * sm;
            Syy += yv * yv;
            Sxy += yv * sm;
        }
        if (need_amp) {
            if (sm < min_m) min_m = sm;
            if (sm > max_m) max_m = sm;
        }
        if (is_gbaw) {
            double d = yv - sm;
            double s = yv + sm;
            res += d * d;
            ref += s * s;
        }
    }

    return (gb_l2_reduce_t){Sxx, Syy, Sxy, min_m, max_m, res, ref};
}

#ifndef IHSNPEAKS_CONV_KERNELS_ONLY
static inline void convolve_ext(const kvpair* in, double* temp, double* out, int r, int n, size_t scratch_elems) {
    if (n <= 0) return;
    const int W = (2 * r) + 1;
    if (r > 0 && W < n && scratch_elems >= (size_t)(n + (2 * r) + 8)) {
        kv_unpack_val_to_double((const uint64_t*)in, out + r, n);
        convolve_array_preloaded_ext(temp, out, r, n);
        return;
    }
    kv_unpack_val_to_double((const uint64_t*)in, out, n);
    convolve_array_ext(out, temp, out, r, n, scratch_elems);
}

/* ========================================================================= */
/* GBLS / GBAW Projection & Evaluation                                       */
/* ========================================================================= */

typedef struct {
    kvpair* sorted;
    double* model;
    const double* y_sorted;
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

static inline bool gb_prepare_projection(buffer_t* buffer, double freq, bool keep_indices, bool keep_y_sorted, float gbAlpha, double model_multiplier,
                                         double gbClamp, norm_type norm, sort_mode_t sort_mode, gb_projection_t* projection) {
    if (!buffer || !projection || !buffer->buf || !buffer->buf[0] || !buffer->buf[1] || !buffer->buf[2] || buffer->n == 0) return false;

    kvpair* sorted = (kvpair*)(buffer->buf[1]);
    uint64_t* sort_in = (uint64_t*)(buffer->buf[0]);
    uint64_t* sort_out = (uint64_t*)(buffer->buf[1]);

    int r = gb_convolution_radius(buffer->n, gbAlpha);
    int n = (int)buffer->n;
    size_t scratch_elems = buffer->gbBufElems;
    sort_mode_t resolved_sort = sort_resolve_gb(sort_mode, buffer->n, r);

    if (keep_indices) {
        /* Prewhitening path: pack full 32-bit index so n > 65535 never truncates */
        phase_pack_kv_index(buffer->x, buffer->n, freq, resolved_sort, sort_in);
        phase_sort64(sort_in, buffer->n, sort_out, resolved_sort, buffer->rhAux, buffer->rhAuxCap);
    } else if (norm == NORM_L1) {
        uint16_t w_one = float_to_bf16(1.0f);
        phase_pack_and_sort_val(buffer->x, buffer->y, buffer->n, freq, resolved_sort, w_one, sort_in, sort_out, buffer->rhAux, buffer->rhAuxCap);
    } else {
        phase_pack_and_sort_val(buffer->x, buffer->y, buffer->n, freq, resolved_sort, 0U, sort_in, sort_out, buffer->rhAux, buffer->rhAuxCap);
    }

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
            const int W0 = (2 * r) + 1;
            if (r > 0 && W0 < n && scratch_elems >= (size_t)(n + (2 * r) + 8)) {
                kv_unpack_idx_to_double(sort_out, buffer->y, model + r, n);
                convolve_array_preloaded_ext(tmp, model, r, n);
            } else {
                kv_unpack_idx_to_double(sort_out, buffer->y, model, n);
                convolve_array_ext(model, tmp, model, r, n, scratch_elems);
            }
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
        projection->y_sorted = NULL;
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
    double* y_sorted = (keep_y_sorted && buffer->buf[3]) ? (double*)(buffer->buf[3]) : NULL;
    const int W_l2 = (2 * r) + 1;
    const bool can_preload = (r > 0 && W_l2 < n && scratch_elems >= (size_t)(n + (2 * r) + 8));
    if (y_sorted) {
        if (keep_indices) {
            kv_unpack_idx_to_double(sort_out, buffer->y, y_sorted, n);
        } else {
            kv_unpack_val_to_double(sort_out, y_sorted, n);
        }
        convolve_array_ext(y_sorted, tmp, output, r, n, scratch_elems);
    } else if (keep_indices) {
        if (can_preload) {
            kv_unpack_idx_to_double(sort_out, buffer->y, output + r, n);
            convolve_array_preloaded_ext(tmp, output, r, n);
        } else {
            kv_unpack_idx_to_double(sort_out, buffer->y, output, n);
            convolve_array_ext(output, tmp, output, r, n, scratch_elems);
        }
    } else {
        convolve_ext(sorted, tmp, output, r, n, scratch_elems);
    }

    double min_model = 0.0;
    double max_model = 0.0;
    double Sxx = 0.0;
    double Syy = 0.0;
    double Sxy = 0.0;
    double correction = corr(r);
    if (y_sorted) {
        for (int i = 0; i < n; i++) {
            double y_val = y_sorted[i];
            double smooth_val = (output[i] - (correction * y_val)) * model_multiplier;
            output[i] = smooth_val;
            if (i == 0 || smooth_val < min_model) min_model = smooth_val;
            if (i == 0 || smooth_val > max_model) max_model = smooth_val;

            Sxx += smooth_val * smooth_val;
            Syy += y_val * y_val;
            Sxy += y_val * smooth_val;
        }
    } else {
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
    projection->y_sorted = y_sorted;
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

static inline double gb_l2_compute_likelihood(double Sxx, double Syy, double Sxy, double gbClamp, int n, double* scale_out, double* r2_out) {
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
    if (scale_out) *scale_out = scale;
    if (r2_out) *r2_out = R2;
    return likelihood;
}

static inline float get_r2(buffer_t* buffer, double freq, float* amp, bool prewhiten, float gbAlpha, double gbClamp, norm_type norm, sort_mode_t sort_mode,
                           float* likelihood_out) {
    /* Fast fused Pass-3 + SIMD OLS path for unweighted non-prewhitening GBLS
     * (all direct-grid sweeps and peak scoring): skips Pass-3 output writes and
     * the 5th OLS pass completely. */
    if (!prewhiten && norm == NORM_L2 && buffer && buffer->buf && buffer->buf[0] && buffer->buf[1] && buffer->buf[2] && buffer->n > 0U) {
        int r = gb_convolution_radius(buffer->n, gbAlpha);
        int n = (int)buffer->n;
        int W = (2 * r) + 1;
        if (r > 0 && W < n && buffer->gbBufElems >= (size_t)(n + (2 * r) + 8)) {
            uint64_t* sort_in = (uint64_t*)(buffer->buf[0]);
            uint64_t* sort_out = (uint64_t*)(buffer->buf[1]);
            sort_mode_t resolved_sort = sort_resolve_gb(sort_mode, buffer->n, r);
            phase_pack_and_sort_val(buffer->x, buffer->y, buffer->n, freq, resolved_sort, 0U, sort_in, sort_out, buffer->rhAux, buffer->rhAuxCap);

            double* tmp = (double*)(buffer->buf[0]);
            double* output = (double*)(buffer->buf[2]);
            gb_l2_reduce_t red = gb_convolve_pass3_reduce_l2(sort_out, tmp, output, r, n, corr(r), 1.0, false, amp != NULL);

            double scale = 0.0, R2 = 0.0;
            double likelihood = gb_l2_compute_likelihood(red.Sxx, red.Syy, red.Sxy, gbClamp, n, &scale, &R2);
            if (likelihood_out) *likelihood_out = (float)likelihood;
            if (amp) *amp = (float)(fabs(scale) * (red.max_model - red.min_model));
            return (float)R2;
        }
    }

    gb_projection_t projection = {0};
    if (!gb_prepare_projection(buffer, freq, prewhiten, false, gbAlpha, 1.0, gbClamp, norm, sort_mode, &projection)) return 0.0f;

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

static inline float get_gbaw_t(buffer_t* buffer, double freq, float* amp, float gbAlpha, double gbClamp, sort_mode_t sort_mode) {
    if (!buffer || buffer->n == 0) return 0.0f;

    int r = gb_convolution_radius(buffer->n, gbAlpha);
    int n = (int)buffer->n;
    double correction = corr(r);
    double multiplier = 1.0 / (1.0 - correction);
    int W = (2 * r) + 1;

    /* Fast fused Pass-3 + SIMD GBAW path: eliminates buf[3] y_sorted copy,
     * Pass-3 output writes, second residual loop, and dead lnFAP evaluation. */
    if (buffer->buf && buffer->buf[0] && buffer->buf[1] && buffer->buf[2] && r > 0 && W < n && buffer->gbBufElems >= (size_t)(n + (2 * r) + 8)) {
        uint64_t* sort_in = (uint64_t*)(buffer->buf[0]);
        uint64_t* sort_out = (uint64_t*)(buffer->buf[1]);
        sort_mode_t resolved_sort = sort_resolve_gb(sort_mode, buffer->n, r);
        phase_pack_and_sort_val(buffer->x, buffer->y, buffer->n, freq, resolved_sort, 0U, sort_in, sort_out, buffer->rhAux, buffer->rhAuxCap);

        double* tmp = (double*)(buffer->buf[0]);
        double* output = (double*)(buffer->buf[2]);
        gb_l2_reduce_t red = gb_convolve_pass3_reduce_l2(sort_out, tmp, output, r, n, correction, multiplier, true, amp != NULL);
        if (amp) {
            double scale = (red.Sxx > 0.0 && red.Syy > 0.0) ? clamp_gbls_scale(red.Sxy / red.Sxx, gbClamp) : 0.0;
            *amp = (float)(fabs(scale) * (red.max_model - red.min_model));
        }
        return (float)(red.ref / red.res);
    }

    double ref = 0.0;
    double res = 0.0;
    gb_projection_t projection = {0};
    if (!gb_prepare_projection(buffer, freq, false, true, gbAlpha, multiplier, gbClamp, NORM_L2, sort_mode, &projection)) return 0.0f;

    if (projection.y_sorted) {
        for (int i = 0; i < projection.n; i++) {
            double y_val = projection.y_sorted[i];
            double model = projection.model[i];
            res += (y_val - model) * (y_val - model);
            ref += (y_val + model) * (y_val + model);
        }
    } else {
        for (int i = 0; i < projection.n; i++) {
            double y_val = (double)(projection.sorted[i].parts.val);
            double model = projection.model[i];
            res += (y_val - model) * (y_val - model);
            ref += (y_val + model) * (y_val + model);
        }
    }

    if (amp) {
        *amp = (float)(fabs(projection.scale) * (projection.max_model - projection.min_model));
    }
    return (float)(ref / res);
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

/*
 * Benchmark kvpair -> double unpack strategies (packed value & indexed gather)
 * across the 6 N buckets using realistic phase-permuted indices, verify bit-exact
 * equality against scalar, and populate out->unpack_val_strat & unpack_idx_strat.
 */
static inline int kv_unpack_calibrate_runtime(conv_scaling_t* out, int level) {
    if (!out) return -1;
    const int rounds = (level <= 0) ? 3 : ((level == 1) ? 5 : 9);
    const int max_n = CONV_BUCKET_CALIB_N[CONV_N_BUCKETS - 1];
    const size_t bytes_u64 = (((size_t)max_n * sizeof(uint64_t)) + 63U) & ~((size_t)63U);
    const size_t bytes_f32 = (((size_t)max_n * sizeof(float)) + 63U) & ~((size_t)63U);
    const size_t bytes_f64 = (((size_t)max_n * sizeof(double)) + 63U) & ~((size_t)63U);

    uint64_t* kv_val = (uint64_t*)aligned_alloc(64, bytes_u64);
    uint64_t* kv_idx = (uint64_t*)aligned_alloc(64, bytes_u64);
    float* y = (float*)aligned_alloc(64, bytes_f32);
    double* dst = (double*)aligned_alloc(64, bytes_f64);
    double* ref = (double*)aligned_alloc(64, bytes_f64);
    if (!kv_val || !kv_idx || !y || !dst || !ref) {
        free(kv_val);
        free(kv_idx);
        free(y);
        free(dst);
        free(ref);
        return -1;
    }

    for (int i = 0; i < max_n; ++i) {
        float fv = (float)(sin((double)i * 0.037) + 0.35 * cos((double)i * 0.113));
        y[i] = fv;
        uint32_t fb;
        memcpy(&fb, &fv, sizeof(fb));
        kv_val[i] = (((uint64_t)fb) << 32U) | (uint64_t)((unsigned)i & 0xFFFFU);
    }

    double val_samples[KV_UNPACK_VAL_STRAT_COUNT][16];
    double idx_samples[KV_UNPACK_IDX_STRAT_COUNT][16];
    volatile double sink = 0.0;

#if (VEC_BYTES == 64 && defined(__AVX512F__)) || (VEC_BYTES == 32 && defined(__AVX2__))
    const int val_strat_count = KV_UNPACK_VAL_STRAT_COUNT;
    const int idx_strat_count = KV_UNPACK_IDX_STRAT_COUNT;
#else
    const int val_strat_count = 2; /* scalar vs shuffle; no hardware vgatherdps */
    const int idx_strat_count = 1; /* scalar only; no hardware vgatherdps */
#endif

    for (int b = 0; b < CONV_N_BUCKETS; ++b) {
        int n = CONV_BUCKET_CALIB_N[b];
        /* Construct a realistic coprime phase permutation of [0..n-1] for indexed gather. */
        uint32_t stride = (uint32_t)((n > 7) ? ((n * 618033U) / 1000000U) | 1U : 1U);
        uint32_t mask = (uint32_t)(n - 1); /* all calibration N are powers of two */
        for (int i = 0; i < n; ++i) {
            uint32_t idx = ((uint32_t)i * stride) & mask;
            kv_idx[i] = (((uint64_t)idx) << 16U) | (uint64_t)((unsigned)i & 0xFFFFU);
        }

        int iters = (n <= 256) ? 1000 : ((n <= 2048) ? 300 : ((n <= 16384) ? 80 : 24));
        if (level <= 0 && iters > 40) iters /= 2;

        /* 1. Packed-value unpack calibration */
        kv_unpack_val_to_double_strat(kv_val, ref, n, KV_UNPACK_VAL_SCALAR);
        bool valid_v[KV_UNPACK_VAL_STRAT_COUNT] = {true, false, false};
        for (int s = 1; s < val_strat_count; ++s) {
            kv_unpack_val_to_double_strat(kv_val, dst, n, (kv_unpack_val_strat_t)s);
            valid_v[s] = (memcmp(dst, ref, (size_t)n * sizeof(double)) == 0);
        }
        for (int rnd = 0; rnd < rounds; ++rnd) {
            for (int k = 0; k < val_strat_count; ++k) {
                int s = (k + rnd) % val_strat_count;
                if (!valid_v[s]) {
                    val_samples[s][rnd] = 1e30;
                    continue;
                }
                double t0 = gb_cal_now_sec();
                for (int it = 0; it < iters; ++it) {
                    kv_unpack_val_to_double_strat(kv_val, dst, n, (kv_unpack_val_strat_t)s);
                    sink += dst[it & mask];
                }
                val_samples[s][rnd] = (gb_cal_now_sec() - t0) / (double)iters;
            }
        }
        int best_v = KV_UNPACK_VAL_SCALAR;
        double best_tv = 1e30;
        for (int s = 0; s < val_strat_count; ++s) {
            if (!valid_v[s]) continue;
            double med = gb_cal_median(val_samples[s], rounds);
            if (med < best_tv) {
                best_tv = med;
                best_v = s;
            }
        }
        out->unpack_val_strat[b] = (uint8_t)best_v;

        /* 2. Indexed-gather unpack calibration */
        if (idx_strat_count <= 1) {
            out->unpack_idx_strat[b] = KV_UNPACK_IDX_SCALAR;
        } else {
            kv_unpack_idx_to_double_strat(kv_idx, y, ref, n, KV_UNPACK_IDX_SCALAR);
            kv_unpack_idx_to_double_strat(kv_idx, y, dst, n, KV_UNPACK_IDX_GATHER);
            bool gather_ok = (memcmp(dst, ref, (size_t)n * sizeof(double)) == 0);
            for (int rnd = 0; rnd < rounds; ++rnd) {
                for (int k = 0; k < idx_strat_count; ++k) {
                    int s = (k + rnd) % idx_strat_count;
                    if (s == KV_UNPACK_IDX_GATHER && !gather_ok) {
                        idx_samples[s][rnd] = 1e30;
                        continue;
                    }
                    double t0 = gb_cal_now_sec();
                    for (int it = 0; it < iters; ++it) {
                        kv_unpack_idx_to_double_strat(kv_idx, y, dst, n, (kv_unpack_idx_strat_t)s);
                        sink += dst[it & mask];
                    }
                    idx_samples[s][rnd] = (gb_cal_now_sec() - t0) / (double)iters;
                }
            }
            double med_s = gb_cal_median(idx_samples[KV_UNPACK_IDX_SCALAR], rounds);
            double med_g = gather_ok ? gb_cal_median(idx_samples[KV_UNPACK_IDX_GATHER], rounds) : 1e30;
            out->unpack_idx_strat[b] = (med_g < med_s) ? KV_UNPACK_IDX_GATHER : KV_UNPACK_IDX_SCALAR;
        }
    }

    (void)sink;
    out->valid = 1U;
    free(kv_val);
    free(kv_idx);
    free(y);
    free(dst);
    free(ref);
    return 0;
}

#endif /* IHSNPEAKS_GB_H */
