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

/* ========================================================================= */
/* Vectorized kvpair Phase-Key Generation & Packing                          */
/* ========================================================================= */

static inline void phase_pack_kv_val_scalar(const double* x, const float* y, uint32_t n, double freq, sort_mode_t resolved, uint16_t mid16, uint64_t* out) {
    kvpair* kv = (kvpair*)out;
    const unsigned bits = sort_mode_bits(resolved);
    const double scale = (double)(1U << bits);
    const unsigned mask = (1U << bits) - 1U;
    for (uint32_t i = 0U; i < n; ++i) {
        double ph = x[i] * freq;
        double frac = ph - floor(ph);
        uint16_t key = (uint16_t)((unsigned)(frac * scale) & mask);
        kv[i].packed.key = key;
        kv[i].packed.weight = mid16;
        kv[i].packed.val = y[i];
    }
}

static inline void phase_pack_kv_index_scalar(const double* x, uint32_t n, double freq, sort_mode_t resolved, uint64_t* out) {
    const unsigned bits = sort_mode_bits(resolved);
    const double scale = (double)(1U << bits);
    const unsigned mask = (1U << bits) - 1U;
    for (uint32_t i = 0U; i < n; ++i) {
        double ph = x[i] * freq;
        double frac = ph - floor(ph);
        uint16_t key = (uint16_t)((unsigned)(frac * scale) & mask);
        out[i] = phase_pack_index(key, i);
    }
}

static inline void phase_pack_kv_index_sums_scalar(const double* x, const float* y, uint32_t n, double freq, sort_mode_t resolved, uint64_t* out,
                                                   double* total_y_out, double* total_y2_out) {
    const unsigned bits = sort_mode_bits(resolved);
    const double scale = (double)(1U << bits);
    const unsigned mask = (1U << bits) - 1U;
    double total_y = 0.0;
    double total_y2 = 0.0;
    for (uint32_t i = 0U; i < n; ++i) {
        double ph = x[i] * freq;
        double frac = ph - floor(ph);
        uint16_t key = (uint16_t)((unsigned)(frac * scale) & mask);
        out[i] = phase_pack_index(key, i);
        double yv = (double)y[i];
        total_y += yv;
        total_y2 += yv * yv;
    }
    *total_y_out = total_y;
    *total_y2_out = total_y2;
}

static inline void phase_pack_kv_val(const double* x, const float* y, uint32_t n, double freq, sort_mode_t resolved, uint16_t mid16, uint64_t* out) {
#if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) && \
    (defined(__SSE4_1__) || defined(__AVX__) || defined(__AVX512F__) || defined(__aarch64__))
    const unsigned bits = sort_mode_bits(resolved);
    const double scale = (double)(1U << bits);
    const uint64_t mask = (uint64_t)((1U << bits) - 1U);
    uint32_t i = 0U;
#    if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    const __m512d v_freq = _mm512_set1_pd(freq);
    const __m512d v_scale = _mm512_set1_pd(scale);
    const __m256i v_mask32 = _mm256_set1_epi32((int)mask);
    const __m512i v_mid = _mm512_set1_epi64((long long)(((uint64_t)mid16) << 16U));
    for (; i + 8U <= n; i += 8U) {
        __m512d vx = _mm512_loadu_pd(x + i);
        __m512d ph = _mm512_mul_pd(vx, v_freq);
        __m512d fl = _mm512_roundscale_pd(ph, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
        __m512d frac = _mm512_sub_pd(ph, fl);
        __m256i km = _mm256_and_si256(_mm512_cvttpd_epi32(_mm512_mul_pd(frac, v_scale)), v_mask32);
        __m512i k64 = _mm512_cvtepu32_epi64(km);
        __m256i y32 = _mm256_loadu_si256((const __m256i*)(y + i));
        __m512i y64 = _mm512_slli_epi64(_mm512_cvtepu32_epi64(y32), 32);
        __m512i packed = _mm512_or_si512(_mm512_or_si512(y64, v_mid), k64);
        _mm512_storeu_si512((void*)(out + i), packed);
    }
#    else
    const vecd_data v_freq = SET_DVEC(freq).data;
    const vecd_data v_scale = SET_DVEC(scale).data;
    const vecu64_data v_mask = SET_ULVEC(mask).data;
    const vecu64_data v_mid = SET_ULVEC(((uint64_t)mid16) << 16U).data;
    for (; i + (uint32_t)DVEC_LEN <= n; i += (uint32_t)DVEC_LEN) {
        vecd_data vx;
        memcpy(&vx, x + i, sizeof(vx));
        vecd_data ph = vx * v_freq;
        DVEC fl = dvec_floor((DVEC){.data = ph});
        vecd_data frac = ph - fl.data;
        veci32_half k32 = __builtin_convertvector(frac * v_scale, veci32_half);
        vecu64_data k64 = __builtin_convertvector(k32, vecu64_data) & v_mask;

        vecu32_half y32;
        memcpy(&y32, y + i, sizeof(y32));
        vecu64_data y64 = __builtin_convertvector(y32, vecu64_data);
        vecu64_data packed = (y64 << 32U) | v_mid | k64;
        memcpy(out + i, &packed, sizeof(packed));
    }
#    endif

    kvpair* kv = (kvpair*)out;
    for (; i < n; ++i) {
        double ph = x[i] * freq;
        double frac = ph - floor(ph);
        uint16_t key = (uint16_t)((unsigned)(frac * scale) & (unsigned)mask);
        kv[i].packed.key = key;
        kv[i].packed.weight = mid16;
        kv[i].packed.val = y[i];
    }
#else
    phase_pack_kv_val_scalar(x, y, n, freq, resolved, mid16, out);
#endif
}

static inline void phase_pack_kv_index(const double* x, uint32_t n, double freq, sort_mode_t resolved, uint64_t* out) {
#if defined(__SSE4_1__) || defined(__AVX__) || defined(__AVX512F__) || defined(__aarch64__)
    const unsigned bits = sort_mode_bits(resolved);
    const double scale = (double)(1U << bits);
    const uint64_t mask = (uint64_t)((1U << bits) - 1U);
    uint32_t i = 0U;
#    if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    const __m512d v_freq = _mm512_set1_pd(freq);
    const __m512d v_scale = _mm512_set1_pd(scale);
    const __m256i v_mask32 = _mm256_set1_epi32((int)mask);
    const __m512i v_step = _mm512_set1_epi64((long long)(8ULL << 16U));
    __m512i v_idx = _mm512_setr_epi64(0LL << 16, 1LL << 16, 2LL << 16, 3LL << 16, 4LL << 16, 5LL << 16, 6LL << 16, 7LL << 16);
    for (; i + 8U <= n; i += 8U) {
        __m512d vx = _mm512_loadu_pd(x + i);
        __m512d ph = _mm512_mul_pd(vx, v_freq);
        __m512d fl = _mm512_roundscale_pd(ph, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
        __m512d frac = _mm512_sub_pd(ph, fl);
        __m256i km = _mm256_and_si256(_mm512_cvttpd_epi32(_mm512_mul_pd(frac, v_scale)), v_mask32);
        __m512i k64 = _mm512_cvtepu32_epi64(km);
        _mm512_storeu_si512((void*)(out + i), _mm512_or_si512(v_idx, k64));
        v_idx = _mm512_add_epi64(v_idx, v_step);
    }
#    else
    const vecd_data v_freq = SET_DVEC(freq).data;
    const vecd_data v_scale = SET_DVEC(scale).data;
    const vecu64_data v_mask = SET_ULVEC(mask).data;
    const vecu64_data v_step = SET_ULVEC(((uint64_t)DVEC_LEN) << 16U).data;
    ULVEC idx_init;
    for (int lane = 0; lane < DVEC_LEN; ++lane) {
        idx_init.values[lane] = ((uint64_t)lane) << 16U;
    }
    vecu64_data v_idx = idx_init.data;
    for (; i + (uint32_t)DVEC_LEN <= n; i += (uint32_t)DVEC_LEN) {
        vecd_data vx;
        memcpy(&vx, x + i, sizeof(vx));
        vecd_data ph = vx * v_freq;
        DVEC fl = dvec_floor((DVEC){.data = ph});
        vecd_data frac = ph - fl.data;
        veci32_half k32 = __builtin_convertvector(frac * v_scale, veci32_half);
        vecu64_data k64 = __builtin_convertvector(k32, vecu64_data) & v_mask;
        vecu64_data packed = v_idx | k64;
        memcpy(out + i, &packed, sizeof(packed));
        v_idx += v_step;
    }
#    endif

    for (; i < n; ++i) {
        double ph = x[i] * freq;
        double frac = ph - floor(ph);
        uint16_t key = (uint16_t)((unsigned)(frac * scale) & (unsigned)mask);
        out[i] = phase_pack_index(key, i);
    }
#else
    phase_pack_kv_index_scalar(x, n, freq, resolved, out);
#endif
}

static inline void phase_pack_kv_index_sums(const double* x, const float* y, uint32_t n, double freq, sort_mode_t resolved, uint64_t* out, double* total_y_out,
                                            double* total_y2_out) {
#if defined(__SSE4_1__) || defined(__AVX__) || defined(__AVX512F__) || defined(__aarch64__)
    const unsigned bits = sort_mode_bits(resolved);
    const double scale = (double)(1U << bits);
    const uint64_t mask = (uint64_t)((1U << bits) - 1U);
    uint32_t i = 0U;
    double total_y = 0.0;
    double total_y2 = 0.0;
#    if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    const __m512d v_freq = _mm512_set1_pd(freq);
    const __m512d v_scale = _mm512_set1_pd(scale);
    const __m256i v_mask32 = _mm256_set1_epi32((int)mask);
    const __m512i v_step = _mm512_set1_epi64((long long)(8ULL << 16U));
    __m512i v_idx = _mm512_setr_epi64(0LL << 16, 1LL << 16, 2LL << 16, 3LL << 16, 4LL << 16, 5LL << 16, 6LL << 16, 7LL << 16);
    __m512d v_sum_y = _mm512_setzero_pd();
    __m512d v_sum_y2 = _mm512_setzero_pd();
    for (; i + 8U <= n; i += 8U) {
        __m512d vx = _mm512_loadu_pd(x + i);
        __m512d ph = _mm512_mul_pd(vx, v_freq);
        __m512d fl = _mm512_roundscale_pd(ph, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
        __m512d frac = _mm512_sub_pd(ph, fl);
        __m256i km = _mm256_and_si256(_mm512_cvttpd_epi32(_mm512_mul_pd(frac, v_scale)), v_mask32);
        __m512i k64 = _mm512_cvtepu32_epi64(km);
        _mm512_storeu_si512((void*)(out + i), _mm512_or_si512(v_idx, k64));
        v_idx = _mm512_add_epi64(v_idx, v_step);

        __m256 yf = _mm256_loadu_ps(y + i);
        __m512d yd = _mm512_cvtps_pd(yf);
        v_sum_y = _mm512_add_pd(v_sum_y, yd);
        v_sum_y2 = _mm512_fmadd_pd(yd, yd, v_sum_y2);
    }
    total_y = _mm512_reduce_add_pd(v_sum_y);
    total_y2 = _mm512_reduce_add_pd(v_sum_y2);
#    else
    const vecd_data v_freq = SET_DVEC(freq).data;
    const vecd_data v_scale = SET_DVEC(scale).data;
    const vecu64_data v_mask = SET_ULVEC(mask).data;
    const vecu64_data v_step = SET_ULVEC(((uint64_t)DVEC_LEN) << 16U).data;
    ULVEC idx_init;
    for (int lane = 0; lane < DVEC_LEN; ++lane) {
        idx_init.values[lane] = ((uint64_t)lane) << 16U;
    }
    vecu64_data v_idx = idx_init.data;
    vecd_data v_sum_y = SET_DVEC(0.0).data;
    vecd_data v_sum_y2 = SET_DVEC(0.0).data;
    for (; i + (uint32_t)DVEC_LEN <= n; i += (uint32_t)DVEC_LEN) {
        vecd_data vx;
        memcpy(&vx, x + i, sizeof(vx));
        vecd_data ph = vx * v_freq;
        DVEC fl = dvec_floor((DVEC){.data = ph});
        vecd_data frac = ph - fl.data;
        veci32_half k32 = __builtin_convertvector(frac * v_scale, veci32_half);
        vecu64_data k64 = __builtin_convertvector(k32, vecu64_data) & v_mask;
        vecu64_data packed = v_idx | k64;
        memcpy(out + i, &packed, sizeof(packed));
        v_idx += v_step;

        vecf_half yf;
        memcpy(&yf, y + i, sizeof(yf));
        vecd_data yd = __builtin_convertvector(yf, vecd_data);
        v_sum_y += yd;
        v_sum_y2 += yd * yd;
    }
    DVEC sy = {.data = v_sum_y};
    DVEC sy2 = {.data = v_sum_y2};
    for (int lane = 0; lane < DVEC_LEN; ++lane) {
        total_y += sy.values[lane];
        total_y2 += sy2.values[lane];
    }
#    endif

    for (; i < n; ++i) {
        double ph = x[i] * freq;
        double frac = ph - floor(ph);
        uint16_t key = (uint16_t)((unsigned)(frac * scale) & (unsigned)mask);
        out[i] = phase_pack_index(key, i);
        double yv = (double)y[i];
        total_y += yv;
        total_y2 += yv * yv;
    }
    *total_y_out = total_y;
    *total_y2_out = total_y2;
#else
    phase_pack_kv_index_sums_scalar(x, y, n, freq, resolved, out, total_y_out, total_y2_out);
#endif
}

/* ========================================================================= */
/* Fused Phase-Pack + Histogram + Sort (specialized, zero STLF stalls)       */
/* ========================================================================= */

static inline void phase_pack_and_csort_val_impl(const double* restrict x, const float* restrict y, uint32_t n, double freq, unsigned bits, uint16_t mid16,
                                                 uint64_t* restrict tmp, uint64_t* restrict out, double* total_y_out, double* total_y2_out) {
    const unsigned nbins = 1U << bits;
    const double scale = (double)nbins;
    const unsigned mask = nbins - 1U;
    const bool want_sums = (total_y_out != NULL && total_y2_out != NULL);

    uint32_t counts[1024];
    memset(counts, 0, (size_t)nbins * sizeof(uint32_t));

    double total_y = 0.0;
    double total_y2 = 0.0;
    uint32_t i = 0U;

#if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) && \
    (defined(__SSE4_1__) || defined(__AVX__) || defined(__AVX512F__) || defined(__aarch64__))
#    if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    const __m512d v_freq = _mm512_set1_pd(freq);
    const __m512d v_scale = _mm512_set1_pd(scale);
    const __m256i v_mask32 = _mm256_set1_epi32((int)mask);
    const __m512i v_mid = _mm512_set1_epi64((long long)(((uint64_t)mid16) << 16U));
    __m512d v_sy = _mm512_setzero_pd();
    __m512d v_sy2 = _mm512_setzero_pd();

    for (; i + 8U <= n; i += 8U) {
        __m512d vx = _mm512_loadu_pd(x + i);
        __m512d ph = _mm512_mul_pd(vx, v_freq);
        __m512d fl = _mm512_roundscale_pd(ph, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
        __m512d frac = _mm512_sub_pd(ph, fl);
        __m256i km = _mm256_and_si256(_mm512_cvttpd_epi32(_mm512_mul_pd(frac, v_scale)), v_mask32);
        __m512i k64 = _mm512_cvtepu32_epi64(km);
        __m256 yf = _mm256_loadu_ps(y + i);
        if (want_sums) {
            __m512d yd = _mm512_cvtps_pd(yf);
            v_sy = _mm512_add_pd(v_sy, yd);
            v_sy2 = _mm512_fmadd_pd(yd, yd, v_sy2);
        }
        __m512i y64 = _mm512_slli_epi64(_mm512_cvtepu32_epi64(_mm256_castps_si256(yf)), 32);
        _mm512_storeu_si512((void*)(tmp + i), _mm512_or_si512(_mm512_or_si512(y64, v_mid), k64));

        /* Direct XMM -> GPR extraction avoids 256-bit->32-bit STLF stalls. */
        __m128i lo = _mm256_castsi256_si128(km);
        __m128i hi = _mm256_extracti128_si256(km, 1);
        uint64_t q0 = (uint64_t)_mm_cvtsi128_si64(lo);
        uint64_t q1 = (uint64_t)_mm_extract_epi64(lo, 1);
        uint64_t q2 = (uint64_t)_mm_cvtsi128_si64(hi);
        uint64_t q3 = (uint64_t)_mm_extract_epi64(hi, 1);
        counts[(uint32_t)q0]++;
        counts[(uint32_t)(q0 >> 32U)]++;
        counts[(uint32_t)q1]++;
        counts[(uint32_t)(q1 >> 32U)]++;
        counts[(uint32_t)q2]++;
        counts[(uint32_t)(q2 >> 32U)]++;
        counts[(uint32_t)q3]++;
        counts[(uint32_t)(q3 >> 32U)]++;
    }
    if (want_sums) {
        total_y = _mm512_reduce_add_pd(v_sy);
        total_y2 = _mm512_reduce_add_pd(v_sy2);
    }
#    else
    const vecd_data v_freq = SET_DVEC(freq).data;
    const vecd_data v_scale = SET_DVEC(scale).data;
    const vecu64_data v_mask = SET_ULVEC((uint64_t)mask).data;
    const vecu64_data v_mid = SET_ULVEC(((uint64_t)mid16) << 16U).data;
    vecd_data v_sy = SET_DVEC(0.0).data;
    vecd_data v_sy2 = SET_DVEC(0.0).data;

    for (; i + (uint32_t)DVEC_LEN <= n; i += (uint32_t)DVEC_LEN) {
        vecd_data vx;
        memcpy(&vx, x + i, sizeof(vx));
        vecd_data ph = vx * v_freq;
        DVEC fl = dvec_floor((DVEC){.data = ph});
        vecd_data frac = ph - fl.data;
        veci32_half k32 = __builtin_convertvector(frac * v_scale, veci32_half);
        vecu64_data k64 = __builtin_convertvector(k32, vecu64_data) & v_mask;

        vecf_half yf;
        memcpy(&yf, y + i, sizeof(yf));
        if (want_sums) {
            vecd_data yd = __builtin_convertvector(yf, vecd_data);
            v_sy += yd;
            v_sy2 += yd * yd;
        }
        vecu32_half y32;
        memcpy(&y32, &yf, sizeof(y32));
        vecu64_data y64 = __builtin_convertvector(y32, vecu64_data);
        vecu64_data packed = (y64 << 32U) | v_mid | k64;
        memcpy(tmp + i, &packed, sizeof(packed));

        ULVEC ku = {.data = k64};
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            counts[(uint32_t)ku.values[lane]]++;
        }
    }
    if (want_sums) {
        DVEC sy = {.data = v_sy};
        DVEC sy2 = {.data = v_sy2};
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            total_y += sy.values[lane];
            total_y2 += sy2.values[lane];
        }
    }
#    endif
#endif

    kvpair* kv = (kvpair*)tmp;
    for (; i < n; ++i) {
        double ph = x[i] * freq;
        double frac = ph - floor(ph);
        uint16_t key = (uint16_t)((unsigned)(frac * scale) & mask);
        kv[i].packed.key = key;
        kv[i].packed.weight = mid16;
        kv[i].packed.val = y[i];
        counts[key]++;
        if (want_sums) {
            double yv = (double)y[i];
            total_y += yv;
            total_y2 += yv * yv;
        }
    }
    if (want_sums) {
        *total_y_out = total_y;
        *total_y2_out = total_y2;
    }
    csort64_scatter_fixed(tmp, (size_t)n, out, counts, nbins);
}

static inline void phase_pack_and_radix16_val_impl(const double* restrict x, const float* restrict y, uint32_t n, double freq, uint16_t mid16,
                                                   uint64_t* restrict tmp, uint64_t* restrict out, uint64_t* restrict rh_aux, size_t rh_aux_cap,
                                                   double* total_y_out, double* total_y2_out) {
    const bool want_sums = (total_y_out != NULL && total_y2_out != NULL);
    uint32_t c0[256];
    uint32_t c1[256];
    memset(c0, 0, sizeof(c0));
    memset(c1, 0, sizeof(c1));

    double total_y = 0.0;
    double total_y2 = 0.0;
    uint32_t i = 0U;

#if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) && \
    (defined(__SSE4_1__) || defined(__AVX__) || defined(__AVX512F__) || defined(__aarch64__))
#    if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    const __m512d v_freq = _mm512_set1_pd(freq);
    const __m512d v_scale = _mm512_set1_pd(65536.0);
    const __m256i v_mask32 = _mm256_set1_epi32(0xFFFF);
    const __m512i v_mid = _mm512_set1_epi64((long long)(((uint64_t)mid16) << 16U));
    __m512d v_sy = _mm512_setzero_pd();
    __m512d v_sy2 = _mm512_setzero_pd();

    for (; i + 8U <= n; i += 8U) {
        __m512d vx = _mm512_loadu_pd(x + i);
        __m512d ph = _mm512_mul_pd(vx, v_freq);
        __m512d fl = _mm512_roundscale_pd(ph, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
        __m512d frac = _mm512_sub_pd(ph, fl);
        __m256i km = _mm256_and_si256(_mm512_cvttpd_epi32(_mm512_mul_pd(frac, v_scale)), v_mask32);
        __m512i k64 = _mm512_cvtepu32_epi64(km);
        __m256 yf = _mm256_loadu_ps(y + i);
        if (want_sums) {
            __m512d yd = _mm512_cvtps_pd(yf);
            v_sy = _mm512_add_pd(v_sy, yd);
            v_sy2 = _mm512_fmadd_pd(yd, yd, v_sy2);
        }
        __m512i y64 = _mm512_slli_epi64(_mm512_cvtepu32_epi64(_mm256_castps_si256(yf)), 32);
        _mm512_storeu_si512((void*)(tmp + i), _mm512_or_si512(_mm512_or_si512(y64, v_mid), k64));

        __m128i lo = _mm256_castsi256_si128(km);
        __m128i hi = _mm256_extracti128_si256(km, 1);
        uint64_t q0 = (uint64_t)_mm_cvtsi128_si64(lo);
        uint64_t q1 = (uint64_t)_mm_extract_epi64(lo, 1);
        uint64_t q2 = (uint64_t)_mm_cvtsi128_si64(hi);
        uint64_t q3 = (uint64_t)_mm_extract_epi64(hi, 1);
        c0[q0 & 0xFFU]++;
        c1[(q0 >> 8U) & 0xFFU]++;
        c0[(q0 >> 32U) & 0xFFU]++;
        c1[(q0 >> 40U) & 0xFFU]++;
        c0[q1 & 0xFFU]++;
        c1[(q1 >> 8U) & 0xFFU]++;
        c0[(q1 >> 32U) & 0xFFU]++;
        c1[(q1 >> 40U) & 0xFFU]++;
        c0[q2 & 0xFFU]++;
        c1[(q2 >> 8U) & 0xFFU]++;
        c0[(q2 >> 32U) & 0xFFU]++;
        c1[(q2 >> 40U) & 0xFFU]++;
        c0[q3 & 0xFFU]++;
        c1[(q3 >> 8U) & 0xFFU]++;
        c0[(q3 >> 32U) & 0xFFU]++;
        c1[(q3 >> 40U) & 0xFFU]++;
    }
    if (want_sums) {
        total_y = _mm512_reduce_add_pd(v_sy);
        total_y2 = _mm512_reduce_add_pd(v_sy2);
    }
#    else
    const vecd_data v_freq = SET_DVEC(freq).data;
    const vecd_data v_scale = SET_DVEC(65536.0).data;
    const vecu64_data v_mask = SET_ULVEC(0xFFFFULL).data;
    const vecu64_data v_mid = SET_ULVEC(((uint64_t)mid16) << 16U).data;
    vecd_data v_sy = SET_DVEC(0.0).data;
    vecd_data v_sy2 = SET_DVEC(0.0).data;

    for (; i + (uint32_t)DVEC_LEN <= n; i += (uint32_t)DVEC_LEN) {
        vecd_data vx;
        memcpy(&vx, x + i, sizeof(vx));
        vecd_data ph = vx * v_freq;
        DVEC fl = dvec_floor((DVEC){.data = ph});
        vecd_data frac = ph - fl.data;
        veci32_half k32 = __builtin_convertvector(frac * v_scale, veci32_half);
        vecu64_data k64 = __builtin_convertvector(k32, vecu64_data) & v_mask;

        vecf_half yf;
        memcpy(&yf, y + i, sizeof(yf));
        if (want_sums) {
            vecd_data yd = __builtin_convertvector(yf, vecd_data);
            v_sy += yd;
            v_sy2 += yd * yd;
        }
        vecu32_half y32;
        memcpy(&y32, &yf, sizeof(y32));
        vecu64_data y64 = __builtin_convertvector(y32, vecu64_data);
        vecu64_data packed = (y64 << 32U) | v_mid | k64;
        memcpy(tmp + i, &packed, sizeof(packed));

        ULVEC ku = {.data = k64};
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            uint32_t k = (uint32_t)ku.values[lane];
            c0[k & 0xFFU]++;
            c1[k >> 8U]++;
        }
    }
    if (want_sums) {
        DVEC sy = {.data = v_sy};
        DVEC sy2 = {.data = v_sy2};
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            total_y += sy.values[lane];
            total_y2 += sy2.values[lane];
        }
    }
#    endif
#endif

    kvpair* kv = (kvpair*)tmp;
    for (; i < n; ++i) {
        double ph = x[i] * freq;
        double frac = ph - floor(ph);
        uint16_t key = (uint16_t)((unsigned)(frac * 65536.0) & 0xFFFFU);
        kv[i].packed.key = key;
        kv[i].packed.weight = mid16;
        kv[i].packed.val = y[i];
        c0[key & 0xFFU]++;
        c1[key >> 8U]++;
        if (want_sums) {
            double yv = (double)y[i];
            total_y += yv;
            total_y2 += yv * yv;
        }
    }
    if (want_sums) {
        *total_y_out = total_y;
        *total_y2_out = total_y2;
    }
    radix_sort64_16_from_hist(tmp, (size_t)n, out, rh_aux, rh_aux_cap, c0, c1);
}

static inline void phase_pack_and_sort_val_core(const double* restrict x, const float* restrict y, uint32_t n, double freq, sort_mode_t resolved,
                                                uint16_t mid16, uint64_t* restrict tmp, uint64_t* restrict out, uint64_t* restrict rh_aux, size_t rh_aux_cap,
                                                double* total_y_out, double* total_y2_out) {
    if (resolved == SORT_MODE_RHSORT_16) {
        if (n <= 128U) {
            phase_pack_kv_val(x, y, n, freq, resolved, mid16, tmp);
            if (total_y_out && total_y2_out) {
                double sy = 0.0, sy2 = 0.0;
                for (uint32_t i = 0U; i < n; ++i) {
                    double yv = (double)y[i];
                    sy += yv;
                    sy2 += yv * yv;
                }
                *total_y_out = sy;
                *total_y2_out = sy2;
            }
            rhsort64_16(tmp, (size_t)n, out, rh_aux, rh_aux_cap);
            return;
        }
        phase_pack_and_radix16_val_impl(x, y, n, freq, mid16, tmp, out, rh_aux, rh_aux_cap, total_y_out, total_y2_out);
        return;
    }
    phase_pack_and_csort_val_impl(x, y, n, freq, sort_mode_bits(resolved), mid16, tmp, out, total_y_out, total_y2_out);
}

static inline void phase_pack_and_sort_val(const double* x, const float* y, uint32_t n, double freq, sort_mode_t resolved, uint16_t mid16, uint64_t* tmp,
                                           uint64_t* out, uint64_t* rh_aux, size_t rh_aux_cap) {
    phase_pack_and_sort_val_core(x, y, n, freq, resolved, mid16, tmp, out, rh_aux, rh_aux_cap, NULL, NULL);
}

static inline void phase_pack_and_sort_val_sums(const double* x, const float* y, uint32_t n, double freq, sort_mode_t resolved, uint64_t* tmp, uint64_t* out,
                                                uint64_t* rh_aux, size_t rh_aux_cap, double* total_y_out, double* total_y2_out) {
    phase_pack_and_sort_val_core(x, y, n, freq, resolved, 0U, tmp, out, rh_aux, rh_aux_cap, total_y_out, total_y2_out);
}

#endif /* IHSNPEAKS_SORT_H */
