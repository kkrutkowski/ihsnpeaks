#ifndef SIMD_H
#define SIMD_H

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#if (defined(__SSE2__) || defined(__AVX__) || defined(__AVX512F__)) && (defined(__x86_64__) || defined(__i386__))
#    include <immintrin.h>
#elif defined(__aarch64__)
#    include <arm_neon.h>
#endif

#ifndef VEC_BYTES
#    ifdef __AVX512F__
#        define VEC_BYTES 64
#    elif defined(__AVX__)
#        define VEC_BYTES 32
#    else
#        define VEC_BYTES 16
#    endif
#endif

#define VEC_LEN (VEC_BYTES / (int)sizeof(float))
#define DVEC_LEN (VEC_BYTES / (int)sizeof(double))
#define IVEC_LEN (VEC_BYTES / (int)sizeof(int32_t))
#define LVEC_LEN (VEC_BYTES / (int)sizeof(int64_t))

typedef float vecf_data __attribute__((vector_size(VEC_BYTES)));
typedef double vecd_data __attribute__((vector_size(VEC_BYTES)));
typedef int32_t veci_data __attribute__((vector_size(VEC_BYTES)));
typedef uint32_t vecu_data __attribute__((vector_size(VEC_BYTES)));
typedef int64_t vecl_data __attribute__((vector_size(VEC_BYTES)));
typedef uint64_t vecu64_data __attribute__((vector_size(VEC_BYTES)));

/* Half-width vectors holding DVEC_LEN 32-bit lanes (for double <-> int32/float conversions). */
typedef int32_t veci32_half __attribute__((vector_size(VEC_BYTES / 2)));
typedef uint32_t vecu32_half __attribute__((vector_size(VEC_BYTES / 2)));
typedef float vecf_half __attribute__((vector_size(VEC_BYTES / 2)));

typedef union {
    vecf_data data;
    vecf_data gdata;
    float values[VEC_LEN];
} VEC;

typedef union {
    vecd_data data;
    vecd_data gdata;
    double values[DVEC_LEN];
} DVEC;

typedef union {
    veci_data data;
    veci_data gdata;
    int32_t values[IVEC_LEN];
} IVEC;

typedef union {
    vecu_data data;
    vecu_data gdata;
    uint32_t values[IVEC_LEN];
} UVEC;

typedef union {
    vecl_data data;
    vecl_data gdata;
    int64_t values[LVEC_LEN];
} LVEC;

typedef union {
    vecu64_data data;
    vecu64_data gdata;
    uint64_t values[LVEC_LEN];
} ULVEC;

#define SET_VEC(val) ((VEC){.data = (vecf_data){} + (float)(val)})
#define SET_DVEC(val) ((DVEC){.data = (vecd_data){} + (double)(val)})
#define SET_IVEC(val) ((IVEC){.data = (veci_data){} + (int32_t)(val)})
#define SET_UVEC(val) ((UVEC){.data = (vecu_data){} + (uint32_t)(val)})
#define SET_LVEC(val) ((LVEC){.data = (vecl_data){} + (int64_t)(val)})
#define SET_ULVEC(val) ((ULVEC){.data = (vecu64_data){} + (uint64_t)(val)})

#ifndef AOV_R2_MAX
#    define AOV_R2_MAX (1.0f - 1.0e-7f)
#endif

#ifndef AOV_CONDITION_LIMIT
#    define AOV_CONDITION_LIMIT 5.0e4f
#endif

#ifndef float_is_finite_bits
static inline bool float_is_finite_bits_simd(float v) {
    union {
        float f;
        uint32_t u;
    } cast = {.f = v};
    return (cast.u & 0x7F800000U) != 0x7F800000U;
}
#    define float_is_finite_bits(v) float_is_finite_bits_simd(v)
#endif

#ifndef double_is_finite_bits
static inline bool double_is_finite_bits_simd(double v) {
    union {
        double d;
        uint64_t u;
    } cast = {.d = v};
    return (cast.u & 0x7FF0000000000000ULL) != 0x7FF0000000000000ULL;
}
#    define double_is_finite_bits(v) double_is_finite_bits_simd(v)
#endif

/* ========================================================================= */
/* Fast SIMD Logarithm Implementations (Float32 and Float64)                 */
/* ========================================================================= */

static inline VEC ln_ps(const VEC x) {
    const IVEC mant_mask = SET_IVEC(0x007FFFFF);
    const VEC ln2_vec = SET_VEC(0.69314718f);
    const IVEC exp_bias = SET_IVEC(127);
    const IVEC set_1 = SET_IVEC(0x3F800000);
    const VEC c[6] = {SET_VEC(-1.936759742e0f), SET_VEC(3.514087297e0f),  SET_VEC(-2.440029763e0f),
                      SET_VEC(1.116090027e0f),  SET_VEC(-2.83826848e-1f), SET_VEC(3.04490045e-2f)};

    union {
        vecf_data f;
        veci_data i;
    } x_cast = {.f = x.gdata};
    IVEC x_bits = {.data = x_cast.i};
    IVEC exp_bits = {.data = (x_bits.data >> 23) & SET_IVEC(0xFF).data};
    IVEC unbiased_exp = {.data = exp_bits.data - exp_bias.data};
    IVEC mant_bits = {.data = (x_bits.data & mant_mask.data) | set_1.data};
    union {
        veci_data i;
        vecf_data f;
    } mant_cast = {.i = mant_bits.gdata};
    VEC mant_vec = {.data = mant_cast.f};

    VEC exp_float = {.data = __builtin_convertvector(unbiased_exp.data, vecf_data)};
    VEC ln_mant = c[5];
    ln_mant.data = ln_mant.data * mant_vec.data + c[4].data;
    ln_mant.data = ln_mant.data * mant_vec.data + c[3].data;
    ln_mant.data = ln_mant.data * mant_vec.data + c[2].data;
    ln_mant.data = ln_mant.data * mant_vec.data + c[1].data;
    ln_mant.data = ln_mant.data * mant_vec.data + c[0].data;

    return (VEC){.data = exp_float.data * ln2_vec.data + ln_mant.data};
}

static inline DVEC ln_pd(const DVEC x) {
    const LVEC mant_mask = SET_LVEC(0x000FFFFFFFFFFFFFULL);
    const DVEC ln2_vec = SET_DVEC(0.693147180559945309417232);
    const LVEC exp_bias = SET_LVEC(1023LL);
    const LVEC set_1 = SET_LVEC(0x3FF0000000000000LL);
    const DVEC c[6] = {SET_DVEC(-1.936759742), SET_DVEC(3.514087297),  SET_DVEC(-2.440029763),
                       SET_DVEC(1.116090027),  SET_DVEC(-0.283826848), SET_DVEC(0.0304490045)};

    union {
        vecd_data d;
        vecl_data l;
    } x_cast = {.d = x.gdata};
    LVEC x_bits = {.data = x_cast.l};
    LVEC exp_bits = {.data = (x_bits.data >> 52) & SET_LVEC(0x7FFLL).data};
    LVEC unbiased_exp = {.data = exp_bits.data - exp_bias.data};
    LVEC mant_bits = {.data = (x_bits.data & mant_mask.data) | set_1.data};
    union {
        vecl_data l;
        vecd_data d;
    } mant_cast = {.l = mant_bits.data};
    DVEC mant_vec = {.data = mant_cast.d};

    DVEC exp_double = {.data = __builtin_convertvector(unbiased_exp.data, vecd_data)};
    DVEC ln_mant = c[5];
    ln_mant.data = ln_mant.data * mant_vec.data + c[4].data;
    ln_mant.data = ln_mant.data * mant_vec.data + c[3].data;
    ln_mant.data = ln_mant.data * mant_vec.data + c[2].data;
    ln_mant.data = ln_mant.data * mant_vec.data + c[1].data;
    ln_mant.data = ln_mant.data * mant_vec.data + c[0].data;

    return (DVEC){.data = exp_double.data * ln2_vec.data + ln_mant.data};
}

/* ========================================================================= */
/* IHS Rayleigh Power Correction                                             */
/* ========================================================================= */

static inline VEC correctPower(const VEC K, const float nInv) {
    const VEC n = SET_VEC(nInv);
    VEC term1 = {.data = ((SET_VEC(2.0f).data * K.data) - (K.data * K.data)) * (SET_VEC(0.25f).data * n.data)};
    VEC term2 = {.data = ((SET_VEC(24.0f).data * K.data) - (SET_VEC(132.0f).data * K.data * K.data) + (SET_VEC(76.0f).data * K.data * K.data * K.data) -
                          (SET_VEC(9.0f).data * K.data * K.data * K.data * K.data)) *
                         (n.data * n.data * SET_VEC(1.0f / 288.0f).data)};
    VEC inside_log = {.data = SET_VEC(1.0f).data + term1.data - term2.data};
    VEC log_result = ln_ps(inside_log);
    VEC out = {.data = K.data - log_result.data};

    /*
     * Wilkie's quartic expansion is only valid near the Rayleigh critical
     * region.  For large K the bracket can become non-positive, in which case
     * the reference implementation falls back to the uncorrected power.
     */
    for (int lane = 0; lane < VEC_LEN; ++lane) {
        float bracket = inside_log.values[lane];
        float corrected = out.values[lane];
        if (!(bracket > 0.0f) || !float_is_finite_bits(bracket) || !(corrected > 0.0f) || !float_is_finite_bits(corrected)) {
            out.values[lane] = K.values[lane];
        }
    }
    return out;
}

static inline float correct_power_scalar(float K, float nInv) {
    if (!(K > 0.0f) || !float_is_finite_bits(K) || !(nInv > 0.0f) || !float_is_finite_bits(nInv)) return K;

    float K2 = K * K;
    float K3 = K2 * K;
    float K4 = K3 * K;
    float term1 = ((2.0f * K) - K2) * (0.25f * nInv);
    float term2 = ((24.0f * K) - (132.0f * K2) + (76.0f * K3) - (9.0f * K4)) * (nInv * nInv * (1.0f / 288.0f));
    float delta = term1 - term2;
    float bracket = 1.0f + delta;
    if (!(bracket > 0.0f) || !float_is_finite_bits(bracket)) return K;

    float corrected = K - log1pf(delta);
    return (corrected > 0.0f && float_is_finite_bits(corrected)) ? corrected : K;
}

/* ========================================================================= */
/* Robust Vectorized Multi-Harmonic Pochhammer Loops (Float32 and Float64)   */
/* ========================================================================= */

static inline float nll_exact_pochhammer_scalar_f32(int d, float r2, float b) {
    if (!float_is_finite_bits(r2) || r2 <= 0.0f) return 0.0f;
    if (r2 > AOV_R2_MAX) r2 = AOV_R2_MAX;

    float term0 = -b * log1pf(-r2);
    if (d <= 1) {
        return (term0 > 0.0f && float_is_finite_bits(term0)) ? term0 : 0.0f;
    }

    double c = 1.0;
    double s_minus_1 = 0.0;
    double b_d = (double)b;
    double r2_d = (double)r2;
    for (int k = 1; k < d; ++k) {
        c *= (b_d + (double)(k - 1)) / (double)k * r2_d;
        s_minus_1 += c;
    }

    double ln_s = log1p(s_minus_1);
    double nll = (double)term0 - ln_s;
    return (nll > 0.0 && double_is_finite_bits(nll)) ? (float)nll : 0.0f;
}

static inline double nll_exact_pochhammer_scalar_f64(int d, double r2, double b) {
    if (!double_is_finite_bits(r2) || r2 <= 0.0) return 0.0;
    if (r2 > (double)AOV_R2_MAX) r2 = (double)AOV_R2_MAX;

    double term0 = -b * log1p(-r2);
    if (d <= 1) {
        return (term0 > 0.0 && double_is_finite_bits(term0)) ? term0 : 0.0;
    }

    double c = 1.0;
    double s_minus_1 = 0.0;
    for (int k = 1; k < d; ++k) {
        c *= (b + (double)(k - 1)) / (double)k * r2;
        s_minus_1 += c;
    }

    double ln_s = log1p(s_minus_1);
    double nll = term0 - ln_s;
    return (nll > 0.0 && double_is_finite_bits(nll)) ? nll : 0.0;
}

static inline VEC nll_exact_pochhammer_vec(int d, const VEC R2, float b) {
    VEC out;
    for (int lane = 0; lane < VEC_LEN; ++lane) {
        out.values[lane] = nll_exact_pochhammer_scalar_f32(d, R2.values[lane], b);
    }
    return out;
}

static inline DVEC nll_exact_pochhammer_dvec(int d, const DVEC R2, double b) {
    DVEC out;
    for (int lane = 0; lane < DVEC_LEN; ++lane) {
        out.values[lane] = nll_exact_pochhammer_scalar_f64(d, R2.values[lane], b);
    }
    return out;
}

/* ========================================================================= */
/* Robust Vectorized GBLS Continued Fractions (Float32 and Float64)          */
/* ========================================================================= */

static inline float fast_lbetaf_simd(float a, float b) { return lgammaf(a) + lgammaf(b) - lgammaf(a + b); }

static inline double fast_lbeta_simd(double a, double b) { return lgamma(a) + lgamma(b) - lgamma(a + b); }

static inline float fast_lbetaf_half(float b) {
    if (b >= 8.0f) {
        double bd = (double)b;
        double inv_b = 1.0 / bd;
        double inv_b2 = inv_b * inv_b;
        /* ln(Gamma(0.5)) + ln(Gamma(b)) - ln(Gamma(b + 0.5)) via Tricomi-Erdelyi expansion (< 6e-10 abs err for b >= 8). */
        return (float)(0.572364942924700087 - 0.5 * log(bd) + inv_b * (0.125 - inv_b2 * ((1.0 / 192.0) - inv_b2 * (1.0 / 640.0))));
    }
    return fast_lbetaf_simd(0.5f, b);
}

static inline float nll_gbls_scalar_f32_pre(float r2, float b, float ln_beta, float split_threshold) {
    if (!float_is_finite_bits(r2) || r2 <= 0.0f) return 0.0f;
    if (r2 > AOV_R2_MAX) r2 = AOV_R2_MAX;

    const float a = 0.5f;
    float y = 1.0f - r2;
    float x = r2;

    if (y < split_threshold) {
        /* Tail evaluation: Iy(b, a) */
        float ln_front = b * logf(y) + a * logf(x) - logf(b) - ln_beta;
        float f = 1.0f, c = 1.0f, d_cf = 1.0f - (a + b) * y / (b + 1.0f);
        if (fabsf(d_cf) < 1.0e-30f) d_cf = 1.0e-30f;
        d_cf = 1.0f / d_cf;
        f *= d_cf;

        for (int m = 1; m <= 25; ++m) {
            float dm = (float)m;
            float num_even = dm * (a - dm) * y / ((b + 2.0f * dm - 1.0f) * (b + 2.0f * dm));
            d_cf = 1.0f + num_even * d_cf;
            if (fabsf(d_cf) < 1.0e-30f) d_cf = 1.0e-30f;
            c = 1.0f + num_even / c;
            if (fabsf(c) < 1.0e-30f) c = 1.0e-30f;
            d_cf = 1.0f / d_cf;
            f *= (c * d_cf);

            float num_odd = -(b + dm) * (a + b + dm) * y / ((b + 2.0f * dm) * (b + 2.0f * dm + 1.0f));
            d_cf = 1.0f + num_odd * d_cf;
            if (fabsf(d_cf) < 1.0e-30f) d_cf = 1.0e-30f;
            c = 1.0f + num_odd / c;
            if (fabsf(c) < 1.0e-30f) c = 1.0e-30f;
            d_cf = 1.0f / d_cf;
            float delta = c * d_cf;
            f *= delta;
            if (fabsf(delta - 1.0f) < 1.0e-7f) break;
        }
        float val = -(ln_front + logf(f));
        return (val > 0.0f && float_is_finite_bits(val)) ? val : 0.0f;
    } else {
        /* Small R2 evaluation: Ix(a, b) */
        float front = expf(a * logf(x) + b * logf(y) - ln_beta) / a;
        float f = 1.0f, c = 1.0f, d_cf = 1.0f - (a + b) * x / (a + 1.0f);
        if (fabsf(d_cf) < 1.0e-30f) d_cf = 1.0e-30f;
        d_cf = 1.0f / d_cf;
        f *= d_cf;

        for (int m = 1; m <= 25; ++m) {
            float dm = (float)m;
            float num_even = dm * (b - dm) * x / ((a + 2.0f * dm - 1.0f) * (a + 2.0f * dm));
            d_cf = 1.0f + num_even * d_cf;
            if (fabsf(d_cf) < 1.0e-30f) d_cf = 1.0e-30f;
            c = 1.0f + num_even / c;
            if (fabsf(c) < 1.0e-30f) c = 1.0e-30f;
            d_cf = 1.0f / d_cf;
            f *= (c * d_cf);

            float num_odd = -(a + dm) * (a + b + dm) * x / ((a + 2.0f * dm) * (a + 2.0f * dm + 1.0f));
            d_cf = 1.0f + num_odd * d_cf;
            if (fabsf(d_cf) < 1.0e-30f) d_cf = 1.0e-30f;
            c = 1.0f + num_odd / c;
            if (fabsf(c) < 1.0e-30f) c = 1.0e-30f;
            d_cf = 1.0f / d_cf;
            float delta = c * d_cf;
            f *= delta;
            if (fabsf(delta - 1.0f) < 1.0e-7f) break;
        }
        float Ix = front * f;
        float val = (Ix <= 0.0f) ? 0.0f : -log1pf(-Ix);
        return (val > 0.0f && float_is_finite_bits(val)) ? val : 0.0f;
    }
}

static inline float nll_gbls_scalar_f32(float r2, float b) {
    const float ln_beta = fast_lbetaf_half(b);
    const float split_threshold = (b + 1.0f) / (2.5f + b);
    return nll_gbls_scalar_f32_pre(r2, b, ln_beta, split_threshold);
}

static inline VEC nll_gbls_vec(const VEC R2, float b) {
    const float ln_beta = fast_lbetaf_half(b);
    const float split_threshold = (b + 1.0f) / (2.5f + b);

    VEC out;
    for (int lane = 0; lane < VEC_LEN; ++lane) {
        out.values[lane] = nll_gbls_scalar_f32_pre(R2.values[lane], b, ln_beta, split_threshold);
    }
    return out;
}

static inline DVEC nll_gbls_dvec(const DVEC R2, double b) {
    const double a = 0.5;
    const double ln_beta = fast_lbeta_simd(a, b);
    const double split_threshold = (b + 1.0) / (a + b + 2.0);

    DVEC out;
    for (int lane = 0; lane < DVEC_LEN; ++lane) {
        double r2 = R2.values[lane];
        if (!double_is_finite_bits(r2) || r2 <= 0.0) {
            out.values[lane] = 0.0;
            continue;
        }
        if (r2 > (double)AOV_R2_MAX) r2 = (double)AOV_R2_MAX;

        double y = 1.0 - r2;
        double x = r2;

        if (y < split_threshold) {
            /* Tail evaluation: Iy(b, a) */
            double ln_front = b * log(y) + a * log(x) - log(b) - ln_beta;
            double f = 1.0, c = 1.0, d_cf = 1.0 - (a + b) * y / (b + 1.0);
            if (fabs(d_cf) < 1.0e-30) d_cf = 1.0e-30;
            d_cf = 1.0 / d_cf;
            f *= d_cf;

            for (int m = 1; m <= 35; ++m) {
                double dm = (double)m;
                double num_even = dm * (a - dm) * y / ((b + 2.0 * dm - 1.0) * (b + 2.0 * dm));
                d_cf = 1.0 + num_even * d_cf;
                if (fabs(d_cf) < 1.0e-30) d_cf = 1.0e-30;
                c = 1.0 + num_even / c;
                if (fabs(c) < 1.0e-30) c = 1.0e-30;
                d_cf = 1.0 / d_cf;
                f *= (c * d_cf);

                double num_odd = -(b + dm) * (a + b + dm) * y / ((b + 2.0 * dm) * (b + 2.0 * dm + 1.0));
                d_cf = 1.0 + num_odd * d_cf;
                if (fabs(d_cf) < 1.0e-30) d_cf = 1.0e-30;
                c = 1.0 + num_odd / c;
                if (fabs(c) < 1.0e-30) c = 1.0e-30;
                d_cf = 1.0 / d_cf;
                double delta = c * d_cf;
                f *= delta;
                if (fabs(delta - 1.0) < 1.0e-15) break;
            }
            double val = -(ln_front + log(f));
            out.values[lane] = (val > 0.0 && double_is_finite_bits(val)) ? val : 0.0;
        } else {
            /* Small R2 evaluation: Ix(a, b) */
            double front = exp(a * log(x) + b * log(y) - ln_beta) / a;
            double f = 1.0, c = 1.0, d_cf = 1.0 - (a + b) * x / (a + 1.0);
            if (fabs(d_cf) < 1.0e-30) d_cf = 1.0e-30;
            d_cf = 1.0 / d_cf;
            f *= d_cf;

            for (int m = 1; m <= 35; ++m) {
                double dm = (double)m;
                double num_even = dm * (b - dm) * x / ((a + 2.0 * dm - 1.0) * (a + 2.0 * dm));
                d_cf = 1.0 + num_even * d_cf;
                if (fabs(d_cf) < 1.0e-30) d_cf = 1.0e-30;
                c = 1.0 + num_even / c;
                if (fabs(c) < 1.0e-30) c = 1.0e-30;
                d_cf = 1.0 / d_cf;
                f *= (c * d_cf);

                double num_odd = -(a + dm) * (a + b + dm) * x / ((a + 2.0 * dm) * (a + 2.0 * dm + 1.0));
                d_cf = 1.0 + num_odd * d_cf;
                if (fabs(d_cf) < 1.0e-30) d_cf = 1.0e-30;
                c = 1.0 + num_odd / c;
                if (fabs(c) < 1.0e-30) c = 1.0e-30;
                d_cf = 1.0 / d_cf;
                double delta = c * d_cf;
                f *= delta;
                if (fabs(delta - 1.0) < 1.0e-15) break;
            }
            double Ix = front * f;
            double val = (Ix <= 0.0) ? 0.0 : -log1p(-Ix);
            out.values[lane] = (val > 0.0 && double_is_finite_bits(val)) ? val : 0.0;
        }
    }
    return out;
}

/* ========================================================================= */
/* Unified lnFAP & Spectrum Batch Converter via Pure Vectorized Routines    */
/* ========================================================================= */

static inline double lnFAP_fast(int dK, int dH, double R2, int N) {
    if (!double_is_finite_bits(R2) || R2 <= 0.0) return 0.0;
    if (R2 >= 1.0) return INFINITY;

    int d = dK - dH;
    int Nk = N - dK;
    if (d < 1 || Nk < 1) return 0.0;

    if ((d % 2) == 0) {
        int degree = d / 2;
        if (degree <= 8) {
            return (double)nll_exact_pochhammer_scalar_f32(degree, (float)R2, 0.5f * (float)Nk);
        } else {
            return nll_exact_pochhammer_scalar_f64(degree, R2, 0.5 * (double)Nk);
        }
    }

    /* GBLS / BLS / odd d (e.g. d = 1) */
    return (double)nll_gbls_scalar_f32((float)R2, 0.5f * (float)Nk);
}

static inline float lnFAP_fast_f32(int dK, int dH, float R2, int N) {
    if (!float_is_finite_bits(R2) || R2 <= 0.0f) return 0.0f;
    if (R2 >= 1.0f) return INFINITY;

    int d = dK - dH;
    int Nk = N - dK;
    if (d < 1 || Nk < 1) return 0.0f;

    if ((d % 2) == 0) {
        int degree = d / 2;
        if (degree <= 8) {
            return nll_exact_pochhammer_scalar_f32(degree, R2, 0.5f * (float)Nk);
        } else {
            return (float)nll_exact_pochhammer_scalar_f64(degree, (double)R2, 0.5 * (double)Nk);
        }
    }

    return nll_gbls_scalar_f32(R2, 0.5f * (float)Nk);
}

/* Fast batch converter for full spectrum arrays (used by AoV and GBLS) */
static inline void nll_convert_spectrum_batch(const float *r2_in, float *nll_out, size_t count, int degree, int n_eff) {
    if (count == 0) return;
    if (n_eff <= 2 * degree + 1) {
        memset(nll_out, 0, count * sizeof(float));
        return;
    }
    float b_f = 0.5f * (float)(n_eff - (2 * degree + 1));
    double b_d = 0.5 * (double)(n_eff - (2 * degree + 1));
    size_t i = 0;

    if (degree <= 8) {
        for (; i + VEC_LEN <= count; i += VEC_LEN) {
            VEC r2_chunk;
            memcpy(r2_chunk.values, r2_in + i, sizeof(float) * VEC_LEN);
            VEC out = nll_exact_pochhammer_vec(degree, r2_chunk, b_f);
            memcpy(nll_out + i, out.values, sizeof(float) * VEC_LEN);
        }
    } else {
        for (; i + DVEC_LEN <= count; i += DVEC_LEN) {
            DVEC r2_chunk;
            for (int lane = 0; lane < DVEC_LEN; ++lane) r2_chunk.values[lane] = (double)r2_in[i + lane];
            DVEC out = nll_exact_pochhammer_dvec(degree, r2_chunk, b_d);
            for (int lane = 0; lane < DVEC_LEN; ++lane) nll_out[i + lane] = (float)out.values[lane];
        }
    }

    if (i < count) {
        size_t rem = count - i;
        if (degree <= 8) {
            VEC r2_pad = {0};
            for (size_t k = 0; k < rem; ++k) r2_pad.values[k] = r2_in[i + k];
            VEC out = nll_exact_pochhammer_vec(degree, r2_pad, b_f);
            for (size_t k = 0; k < rem; ++k) nll_out[i + k] = out.values[k];
        } else {
            DVEC d_pad = {0};
            for (size_t k = 0; k < rem; ++k) d_pad.values[k] = (double)r2_in[i + k];
            DVEC out = nll_exact_pochhammer_dvec(degree, d_pad, b_d);
            for (size_t k = 0; k < rem; ++k) nll_out[i + k] = (float)out.values[k];
        }
    }
}

/* ========================================================================= */
/* Cybenko Condition Number & Bayes Laplace Distribution Routines           */
/* ========================================================================= */

typedef struct {
    double var_S;
    double mean_S;
    double k_eff;     /* shape parameter a */
    double theta_eff; /* scale parameter theta */
    double lgamma_k;  /* ln(Gamma(k_eff)) cached */
    double sum_N_eff; /* sum_{j=1}^{2d} (M-j)^2 / M */
    double inv_2d;    /* 1.0 / (2.0 * d) */
} cybenko_model_t;

static inline cybenko_model_t cybenko_model_init(int d, int M) {
    cybenko_model_t m;
    double d_dbl = (double)d;
    double M_dbl = (double)M;
    double inv_M = 1.0 / M_dbl;
    double inv_M2 = inv_M * inv_M;

    /* Exact 3rd-order Edgeworth expansion for Var(S) */
    double term1 = 2.0 * d_dbl;
    double term2 = (8.0 * d_dbl * d_dbl - 14.0 * d_dbl) * inv_M;
    double term3 = ((184.0 / 3.0) * d_dbl * d_dbl * d_dbl - 98.0 * d_dbl * d_dbl + (158.0 / 3.0) * d_dbl) * inv_M2;
    m.var_S = term1 + term2 + term3;

    m.mean_S = 2.0 * d_dbl;
    m.k_eff = (m.mean_S * m.mean_S) / m.var_S;
    m.theta_eff = m.var_S / m.mean_S;
    m.lgamma_k = lgamma(m.k_eff);
    m.inv_2d = 1.0 / (2.0 * d_dbl);

    double n = 2.0 * d_dbl;
    m.sum_N_eff = n * M_dbl - n * (n + 1.0) + (n * (n + 1.0) * (2.0 * n + 1.0)) / (6.0 * M_dbl);

    return m;
}

static inline double cybenko_kappa_to_S(double kappa, const cybenko_model_t *m) {
    if (kappa <= 1.0 || !double_is_finite_bits(kappa)) return 0.0;
    if (kappa > (double)AOV_CONDITION_LIMIT) kappa = (double)AOV_CONDITION_LIMIT;
    double pow_k = pow(kappa, m->inv_2d);
    double k_val = (pow_k - 1.0) / (pow_k + 1.0);
    double k2 = k_val * k_val;
    return m->sum_N_eff * k2;
}

/* Vectorized Cybenko condition NLL: fp32 Erlang for d <= 2, fp32 Hybrid for d >= 3 */
static inline VEC nll_cybenko_vec(const VEC kappa, const cybenko_model_t *m, int d) {
    VEC s_vec;
    for (int lane = 0; lane < VEC_LEN; ++lane) {
        float k = kappa.values[lane];
        s_vec.values[lane] = (float)cybenko_kappa_to_S((double)k, m);
    }

    float k_eff_f = (float)m->k_eff;
    float th_eff_f = (float)m->theta_eff;
    float lg_k_f = (float)m->lgamma_k;

    if (d <= 2) {
        /* Single-precision Erlang polynomial + perturbation */
        const VEC z = {.data = s_vec.data / SET_VEC(th_eff_f).data};
        const int order = 2 * d;
        const float delta = k_eff_f - (float)order;

        VEC c = SET_VEC(1.0f);
        VEC poly = SET_VEC(1.0f);
        VEC d_poly = SET_VEC(0.0f);

        for (int k = 1; k < order; ++k) {
            float factor = 1.0f / (float)k;
            c.data = c.data * (z.data * SET_VEC(factor).data);
            poly.data += c.data;

            if (fabsf(delta) > 1.0e-5f) {
                float H_k = 0.0f;
                for (int i = 1; i <= k; ++i) H_k += 1.0f / (float)i;
                d_poly.data += c.data * SET_VEC(-H_k).data;
            }
        }

        VEC ln_poly = ln_ps(poly);
        VEC nll = {.data = z.data - ln_poly.data};

        if (fabsf(delta) > 1.0e-5f) {
            VEC ln_z = ln_ps(z);
            /* Reference scalar formula: nll -= delta * (ln(z) + d_poly / poly). */
            VEC corr = {.data = SET_VEC(delta).data * (ln_z.data + d_poly.data / poly.data)};
            nll.data -= corr.data;
        }

        VEC out;
        for (int lane = 0; lane < VEC_LEN; ++lane) {
            float val = nll.values[lane];
            out.values[lane] = (val > 0.0f && float_is_finite_bits(val) && s_vec.values[lane] > 0.0f) ? val : 0.0f;
        }
        return out;
    } else {
        /* Single-precision Hybrid Asymptotic engine */
        VEC z_safe;
        for (int lane = 0; lane < VEC_LEN; ++lane) {
            float s = s_vec.values[lane];
            z_safe.values[lane] = (s > 0.0f && float_is_finite_bits(s)) ? (s / th_eff_f) : 1.0f;
        }
        const VEC z = z_safe;
        const VEC inv_z = {.data = SET_VEC(1.0f).data / z.data};
        const float a = k_eff_f;

        VEC t1 = {.data = SET_VEC(a - 1.0f).data * inv_z.data};
        VEC t2 = {.data = t1.data * (SET_VEC(a - 2.0f).data * inv_z.data)};
        VEC t3 = {.data = t2.data * (SET_VEC(a - 3.0f).data * inv_z.data)};
        VEC t4 = {.data = t3.data * (SET_VEC(a - 4.0f).data * inv_z.data)};
        VEC poly = {.data = SET_VEC(1.0f).data + t1.data + t2.data + t3.data + t4.data};

        VEC ln_z = ln_ps(z);
        VEC ln_poly = ln_ps(poly);
        VEC nll_asymp = {.data = z.data - (SET_VEC(a - 1.0f).data * ln_z.data) + SET_VEC(lg_k_f).data - ln_poly.data};

        VEC out;
        for (int lane = 0; lane < VEC_LEN; ++lane) {
            float s = s_vec.values[lane];
            if (s <= 0.0f || !float_is_finite_bits(s)) {
                out.values[lane] = 0.0f;
                continue;
            }
            float z_val = z.values[lane];
            if (z_val >= a + 3.0f) {
                float val = nll_asymp.values[lane];
                out.values[lane] = (val > 0.0f && float_is_finite_bits(val)) ? val : 0.0f;
            } else {
                double term = 1.0 / (double)a;
                double sum_val = term;
                double z_d = (double)z_val;
                double a_d = (double)a;
                for (int n = 1; n < 25; ++n) {
                    term *= z_d / (a_d + (double)n);
                    sum_val += term;
                    if (term < 1.0e-15 * sum_val) break;
                }
                double ln_P = a_d * log(z_d) - z_d - (double)lg_k_f + log(sum_val);
                if (ln_P >= 0.0) {
                    out.values[lane] = 0.0f;
                } else {
                    double P = exp(ln_P);
                    out.values[lane] = (P < 1.0) ? (float)-log1p(-P) : 0.0f;
                }
            }
        }
        return out;
    }
}

/* Scalar Laplace Bayes combination */
static inline double compute_bayes_laplace(double nll_r2, double nll_cond) {
    if (!double_is_finite_bits(nll_r2) || nll_r2 <= 0.0) return 0.0;
    if (!double_is_finite_bits(nll_cond) || nll_cond < 0.0) nll_cond = 0.0;
    double delta = nll_r2 - nll_cond;
    if (delta >= 0.0) {
        return delta + 0.6931471805599453; /* + ln(2) */
    } else {
        double p = 0.5 * exp(delta);
        return (p < 1.0 && p > 0.0) ? -log1p(-p) : 0.0;
    }
}

/* Vectorized Laplace Bayes combination */
static inline VEC compute_bayes_laplace_vec(const VEC nll_r2, const VEC nll_cond) {
    const float ln2 = 0.69314718f;
    VEC out;
    for (int lane = 0; lane < VEC_LEN; ++lane) {
        float r2_nll = nll_r2.values[lane];
        if (!float_is_finite_bits(r2_nll) || r2_nll <= 0.0f) {
            out.values[lane] = 0.0f;
            continue;
        }
        float cond_nll = nll_cond.values[lane];
        if (!float_is_finite_bits(cond_nll) || cond_nll < 0.0f) cond_nll = 0.0f;
        float delta = r2_nll - cond_nll;
        if (delta >= 0.0f) {
            out.values[lane] = delta + ln2;
        } else {
            float p = 0.5f * expf(delta);
            out.values[lane] = (p < 1.0f && p > 0.0f) ? -log1pf(-p) : 0.0f;
        }
    }
    return out;
}

/* Batch converter for Bayes NLL (using R^2 and condition array).
 *
 * cond_in carries the Toeplitz condition upper bound (2*degree + 1) * P.
 * The Cybenko NLL consumes the reflection-coefficient product P, so the
 * dimensional factor is removed here.  This keeps both the CLI and the
 * downstream Qt backend on the same contract. */
static inline void nll_convert_spectrum_bayes_batch(const float *r2_in, const float *cond_in, float *nll_out, size_t count, int degree, int n_eff) {
    if (count == 0) return;
    if (n_eff <= 2 * degree + 1) {
        memset(nll_out, 0, count * sizeof(float));
        return;
    }
    float b_f = 0.5f * (float)(n_eff - (2 * degree + 1));
    const float inv_dim = 1.0f / (float)((2 * degree) + 1);
    cybenko_model_t m = cybenko_model_init(degree, n_eff);
    size_t i = 0;

    for (; i + VEC_LEN <= count; i += VEC_LEN) {
        VEC r2_chunk, cond_chunk;
        memcpy(r2_chunk.values, r2_in + i, sizeof(float) * VEC_LEN);
        if (cond_in) {
            memcpy(cond_chunk.values, cond_in + i, sizeof(float) * VEC_LEN);
            cond_chunk.data *= SET_VEC(inv_dim).data;
        } else {
            cond_chunk = SET_VEC(1.0f);
        }

        VEC nll_r2 = nll_exact_pochhammer_vec(degree, r2_chunk, b_f);
        VEC nll_cond = nll_cybenko_vec(cond_chunk, &m, degree);
        VEC out = compute_bayes_laplace_vec(nll_r2, nll_cond);
        memcpy(nll_out + i, out.values, sizeof(float) * VEC_LEN);
    }

    if (i < count) {
        size_t rem = count - i;
        VEC r2_pad = {0}, cond_pad = SET_VEC(1.0f);
        for (size_t k = 0; k < rem; ++k) {
            r2_pad.values[k] = r2_in[i + k];
            if (cond_in) cond_pad.values[k] = cond_in[i + k] * inv_dim;
        }
        VEC nll_r2 = nll_exact_pochhammer_vec(degree, r2_pad, b_f);
        VEC nll_cond = nll_cybenko_vec(cond_pad, &m, degree);
        VEC out = compute_bayes_laplace_vec(nll_r2, nll_cond);
        for (size_t k = 0; k < rem; ++k) nll_out[i + k] = out.values[k];
    }
}

#ifndef lnFAP
#    define lnFAP(dK, dH, R2, N) lnFAP_fast((dK), (dH), (double)(R2), (N))
#endif

static inline VEC vecf_sqrt(VEC v) {
#if defined(__SSE2__) && (defined(__x86_64__) || defined(__i386__)) && \
    ((VEC_BYTES == 64 && defined(__AVX512F__)) || (VEC_BYTES == 32 && defined(__AVX__)) || VEC_BYTES == 16)
#    if VEC_BYTES == 64
    return (VEC){.data = (vecf_data)_mm512_sqrt_ps((__m512)v.data)};
#    elif VEC_BYTES == 32
    return (VEC){.data = (vecf_data)_mm256_sqrt_ps((__m256)v.data)};
#    else
    return (VEC){.data = (vecf_data)_mm_sqrt_ps((__m128)v.data)};
#    endif
#elif defined(__aarch64__) && VEC_BYTES == 16
    return (VEC){.data = (vecf_data)vsqrtq_f32((float32x4_t)v.data)};
#else
    VEC r = {0};
    for (int i = 0; i < VEC_LEN; ++i) r.values[i] = sqrtf(v.values[i]);
    return r;
#endif
}

static inline VEC vecf_select_f(UVEC mask, VEC a, VEC b) {
    vecu_data ab, bb, rb;
    memcpy(&ab, &a.data, sizeof(ab));
    memcpy(&bb, &b.data, sizeof(bb));
    rb = (ab & mask.data) | (bb & ~mask.data);
    VEC r;
    memcpy(&r.data, &rb, sizeof(r.data));
    return r;
}

static inline DVEC dvec_floor(DVEC x) {
#if (VEC_BYTES == 64) && defined(__AVX512F__) && (defined(__x86_64__) || defined(__i386__))
    __m512d d;
    memcpy(&d, &x.data, sizeof(d));
    d = _mm512_roundscale_pd(d, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    DVEC k;
    memcpy(&k.data, &d, sizeof(d));
    return k;
#elif (VEC_BYTES == 32) && defined(__AVX__) && (defined(__x86_64__) || defined(__i386__))
    __m256d d;
    memcpy(&d, &x.data, sizeof(d));
    d = _mm256_floor_pd(d);
    DVEC k;
    memcpy(&k.data, &d, sizeof(d));
    return k;
#elif (VEC_BYTES == 16) && defined(__SSE4_1__) && (defined(__x86_64__) || defined(__i386__))
    __m128d d;
    memcpy(&d, &x.data, sizeof(d));
    d = _mm_floor_pd(d);
    DVEC k;
    memcpy(&k.data, &d, sizeof(d));
    return k;
#elif (VEC_BYTES == 16) && defined(__aarch64__)
    float64x2_t d;
    memcpy(&d, &x.data, sizeof(d));
    d = vrndmq_f64(d);
    DVEC k;
    memcpy(&k.data, &d, sizeof(d));
    return k;
#else
    /* Baseline SSE2 (no roundsd): int64_t truncation avoids libm calls for
     * |x| < 2^52 and falls back to floor() only on out-of-range lanes. */
    const DVEC one = SET_DVEC(1.0);
    const DVEC lim = SET_DVEC(4503599627370496.0);
    vecl_data big = (vecl_data)(x.data >= lim.data) | (vecl_data)(x.data <= -lim.data) | (vecl_data)(x.data != x.data);
    LVEC big_u = {.data = big};
    DVEC k;
    int64_t any = 0;
    for (int i = 0; i < DVEC_LEN; ++i) any |= big_u.values[i];
    if (__builtin_expect(any != 0, 0)) {
        for (int i = 0; i < DVEC_LEN; ++i) k.values[i] = floor(x.values[i]);
        return k;
    }
    for (int i = 0; i < DVEC_LEN; ++i) k.values[i] = (double)(int64_t)x.values[i];
    vecl_data gt = (vecl_data)(k.data > x.data);
    vecl_data one_b;
    memcpy(&one_b, &one.data, sizeof(one_b));
    one_b &= gt;
    vecd_data adj;
    memcpy(&adj, &one_b, sizeof(adj));
    k.data -= adj;
    return k;
#endif
}

/* Unaligned VEC load/store.  memcpy keeps the type punning well-defined and
 * still lowers to a single movups/vmovups.  Note: deliberately not named
 * loadu_vecf/storeu_vecf -- src/nufft/nufft1.c defines same-named helpers for
 * its raw VECF type and release builds compile both files into one TU. */
static inline VEC load_vecf_u(const float *src) {
    VEC out;
    memcpy(&out.data, src, sizeof(out.data));
    return out;
}

static inline void store_vecf_u(float *dst, VEC val) { memcpy(dst, &val.data, sizeof(val.data)); }

#endif  // SIMD_H
