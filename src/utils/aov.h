#ifndef AOV_H
#define AOV_H

#include <fdist.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "common.h"
#include "readout.h"
#include "simd.h"
#include "strings.h"
#include "trig.h"

#ifndef M_SQRT1_2
#    define M_SQRT1_2 0.70710678118654752440
#endif

#define AOV_R2_MAX (1.0f - 1.0e-7f)

typedef struct {
    float ws;
    float ymean;
    float yws;
    float chi2_ref;
} aov_reference_t;

static inline float aov_invalid_value(void) { return NAN; }

static inline bool aov_target_has_dof(const buffer_t *buffer, int degree) { return periodogram_effective_n(buffer) > (2 * degree + 1); }

static inline size_t aov_single_scratch_len(int degree) {
    if (degree <= 0) return 0U;
    int norder = (2 * degree) + 1;
    return (size_t)(2 * (norder + 1) + 6 * norder);
}

static inline float aov_clamp_r2(float r2) {
    if (!float_is_finite_bits(r2)) return aov_invalid_value();
    if (r2 < 0.0f) return 0.0f;
    if (r2 > AOV_R2_MAX) return AOV_R2_MAX;
    return r2;
}

static inline float aov_likelihood_from_r2(float r2, int degree, int n_eff) {
    if (n_eff <= 2 * degree + 1 || !float_is_finite_bits(r2)) return 0.0f;
    r2 = aov_clamp_r2(r2);
    if (!float_is_finite_bits(r2)) return 0.0f;
    return (float)lnFAP((2 * degree) + 1, 1, (double)r2, n_eff);
}

static inline bool aov_prepare_reference(const buffer_t *buffer, float epsilon, aov_reference_t *ref) {
    float ws = 0.0f;
    float wy = 0.0f;
    for (uint32_t i = 0; i < buffer->n; ++i) {
        float weight = 1.0f / ((buffer->dy[i] * buffer->dy[i]) + epsilon);
        ws += weight;
        wy += weight * buffer->y[i];
    }
    if (ws == 0.0f || !float_is_finite_bits(ws)) return false;

    float ymean = wy / ws;
    float yws = 0.0f;
    float chi2_ref = 0.0f;
    for (uint32_t i = 0; i < buffer->n; ++i) {
        float weight = 1.0f / ((buffer->dy[i] * buffer->dy[i]) + epsilon);
        float yc = buffer->y[i] - ymean;
        float yw = yc * weight;
        yws += yw;
        chi2_ref += yc * yw;
    }
    if (chi2_ref == 0.0f || !float_is_finite_bits(chi2_ref)) return false;

    ref->ws = ws;
    ref->ymean = ymean;
    ref->yws = yws;
    ref->chi2_ref = chi2_ref;
    return true;
}

static inline VEC aov_reflection_condition_step_vec(VEC abs2) {
    VEC out;
    for (int lane = 0; lane < VEC_LEN; ++lane) {
        float abs_reflection = sqrtf(abs2.values[lane]);
        out.values[lane] = (1.0f + abs_reflection) / (1.0f - abs_reflection);
    }
    return out;
}

static inline float aov_reflection_condition_step(float abs2) {
    float abs_reflection = sqrtf(abs2);
    return (1.0f + abs_reflection) / (1.0f - abs_reflection);
}

static inline float aov_clamp_reflection_abs2(float abs2) {
    const float limit = 0.9999999f;
    if (!(abs2 >= 0.0f) || abs2 > limit) return limit;
    return abs2;
}

static inline bool aov_condition_is_singular(float condition_bound) {
    return float_is_nan_bits(condition_bound) || condition_bound < 0.0f || condition_bound > AOV_CONDITION_LIMIT;
}

static inline VEC aov_solve_levinson_vec(size_t n, const VEC *restrict Rr, const VEC *restrict Ri, const VEC *restrict Yr, const VEC *restrict Yi,
                                         VEC *restrict Xr, VEC *restrict Xi, VEC *restrict Ar, VEC *restrict Ai) {
    const vecf_data one = SET_VEC(1.0f).data;
    const vecf_data zero = SET_VEC(0.0f).data;
    vecf_data E = Rr[0].data;
    vecf_data inv_E = one / E;
    const vecf_data y0r = Yr[0].data;
    const vecf_data y0i = Yi[0].data;
    vecf_data r2 = (y0r * y0r + y0i * y0i) * inv_E;
    vecf_data cond_num = SET_VEC((float)n).data;
    vecf_data cond_den = one;
    veci_data singular = (veci_data)(E <= zero);

    Ar[0].data = one;
    Ai[0].data = zero;

    for (size_t k = 1; k < n; ++k) {
        /* 4-way unrolled reflection inner product: lambda = sum_{i=0}^{k-1} R[k-i] * a[i] */
        vecf_data lr0 = Rr[k].data, li0 = Ri[k].data; /* i = 0: a[0] == 1 + 0i */
        vecf_data lr1 = zero, li1 = zero;
        vecf_data lr2 = zero, li2 = zero;
        vecf_data lr3 = zero, li3 = zero;
        size_t i = 1;
        for (; i + 3 < k; i += 4) {
            vecf_data r0r = Rr[k - i].data, r0i = Ri[k - i].data, a0r = Ar[i].data, a0i = Ai[i].data;
            lr0 += r0r * a0r - r0i * a0i;
            li0 += r0r * a0i + r0i * a0r;

            vecf_data r1r = Rr[k - i - 1].data, r1i = Ri[k - i - 1].data, a1r = Ar[i + 1].data, a1i = Ai[i + 1].data;
            lr1 += r1r * a1r - r1i * a1i;
            li1 += r1r * a1i + r1i * a1r;

            vecf_data r2r = Rr[k - i - 2].data, r2i = Ri[k - i - 2].data, a2r = Ar[i + 2].data, a2i = Ai[i + 2].data;
            lr2 += r2r * a2r - r2i * a2i;
            li2 += r2r * a2i + r2i * a2r;

            vecf_data r3r = Rr[k - i - 3].data, r3i = Ri[k - i - 3].data, a3r = Ar[i + 3].data, a3i = Ai[i + 3].data;
            lr3 += r3r * a3r - r3i * a3i;
            li3 += r3r * a3i + r3i * a3r;
        }
        for (; i < k; ++i) {
            vecf_data rr = Rr[k - i].data, ri = Ri[k - i].data, ar = Ar[i].data, ai = Ai[i].data;
            lr0 += rr * ar - ri * ai;
            li0 += rr * ai + ri * ar;
        }
        vecf_data lambda_r = (lr0 + lr1) + (lr2 + lr3);
        vecf_data lambda_i = (li0 + li1) + (li2 + li3);

        vecf_data gamma_r = -lambda_r * inv_E;
        vecf_data gamma_i = -lambda_i * inv_E;

        /* Overlap 1/E and sqrt(|gamma|^2) with the O(k) symmetric update + xi work. */
        vecf_data abs2_gamma = gamma_r * gamma_r + gamma_i * gamma_i;
        singular |= (veci_data)(abs2_gamma >= one);
        vecf_data abs_gamma = vecf_sqrt((VEC){.data = abs2_gamma}).data;
        E *= one - abs2_gamma;
        inv_E = one / E;

        /* a[k] = gamma; initialize xi with i=0 and i=k terms. */
        Ar[k].data = gamma_r;
        Ai[k].data = gamma_i;
        vecf_data xr0 = Yr[k].data + (gamma_r * y0r - gamma_i * y0i);
        vecf_data xi0 = Yi[k].data + (gamma_r * y0i + gamma_i * y0r);
        vecf_data xr1 = zero, xi1 = zero;

        /* Paired in-place symmetric update of (a[lo], a[hi]) fused with xi accumulation. */
        size_t lo = 1, hi = k - 1;
        for (; lo < hi; ++lo, --hi) {
            vecf_data alr = Ar[lo].data, ali = Ai[lo].data;
            vecf_data ahr = Ar[hi].data, ahi = Ai[hi].data;

            vecf_data nlr = alr + (gamma_r * ahr + gamma_i * ahi);
            vecf_data nli = ali + (gamma_i * ahr - gamma_r * ahi);
            vecf_data nhr = ahr + (gamma_r * alr + gamma_i * ali);
            vecf_data nhi = ahi + (gamma_i * alr - gamma_r * ali);

            Ar[lo].data = nlr;
            Ai[lo].data = nli;
            Ar[hi].data = nhr;
            Ai[hi].data = nhi;

            vecf_data yhr = Yr[hi].data, yhi = Yi[hi].data;
            vecf_data ylr = Yr[lo].data, yli = Yi[lo].data;
            xr0 += nlr * yhr - nli * yhi;
            xi0 += nlr * yhi + nli * yhr;
            xr1 += nhr * ylr - nhi * yli;
            xi1 += nhr * yli + nhi * ylr;
        }
        if (lo == hi) {
            vecf_data alr = Ar[lo].data, ali = Ai[lo].data;
            vecf_data nlr = alr + (gamma_r * alr + gamma_i * ali);
            vecf_data nli = ali + (gamma_i * alr - gamma_r * ali);
            Ar[lo].data = nlr;
            Ai[lo].data = nli;
            vecf_data ylr = Yr[lo].data, yli = Yi[lo].data;
            xr0 += nlr * ylr - nli * yli;
            xi0 += nlr * yli + nli * ylr;
        }

        cond_num *= one + abs_gamma;
        cond_den *= one - abs_gamma;

        vecf_data xr = xr0 + xr1;
        vecf_data xi = xi0 + xi1;
        vecf_data abs2_xi = xr * xr + xi * xi;
        r2 += abs2_xi * inv_E;
    }

    Xr[0].data = r2;
    Xi[0].data = zero;
    vecf_data cond = cond_num / cond_den;
    vecf_data neg_one = SET_VEC(-1.0f).data;
    veci_data cond_bits, neg_bits;
    memcpy(&cond_bits, &cond, sizeof(cond_bits));
    memcpy(&neg_bits, &neg_one, sizeof(neg_bits));
    cond_bits = (cond_bits & ~singular) | (neg_bits & singular);
    memcpy(&cond, &cond_bits, sizeof(cond));
    return (VEC){.data = cond};
}

static inline float aov_solve_levinson_scalar(size_t n, const float *restrict Rr, const float *restrict Ri, const float *restrict Yr, const float *restrict Yi,
                                              float *restrict Xr, float *restrict Xi, float *restrict Ar, float *restrict Ai) {
    float E = Rr[0];
    if (!(E > 0.0f)) {
        Xr[0] = 0.0f;
        Xi[0] = 0.0f;
        return -1.0f;
    }
    float inv_E = 1.0f / E;
    const float y0r = Yr[0];
    const float y0i = Yi[0];
    float r2 = ((y0r * y0r) + (y0i * y0i)) * inv_E;
    float cond_num = (float)n;
    float cond_den = 1.0f;

    Ar[0] = 1.0f;
    Ai[0] = 0.0f;

    for (size_t k = 1; k < n; ++k) {
        /* 4-way unrolled reflection inner product: lambda = sum_{i=0}^{k-1} R[k-i] * a[i] */
        float lr0 = Rr[k], li0 = Ri[k];
        float lr1 = 0.0f, li1 = 0.0f;
        float lr2 = 0.0f, li2 = 0.0f;
        float lr3 = 0.0f, li3 = 0.0f;
        size_t i = 1;
        for (; i + 3 < k; i += 4) {
            float r0r = Rr[k - i], r0i = Ri[k - i], a0r = Ar[i], a0i = Ai[i];
            lr0 += r0r * a0r - r0i * a0i;
            li0 += r0r * a0i + r0i * a0r;

            float r1r = Rr[k - i - 1], r1i = Ri[k - i - 1], a1r = Ar[i + 1], a1i = Ai[i + 1];
            lr1 += r1r * a1r - r1i * a1i;
            li1 += r1r * a1i + r1i * a1r;

            float r2r = Rr[k - i - 2], r2i = Ri[k - i - 2], a2r = Ar[i + 2], a2i = Ai[i + 2];
            lr2 += r2r * a2r - r2i * a2i;
            li2 += r2r * a2i + r2i * a2r;

            float r3r = Rr[k - i - 3], r3i = Ri[k - i - 3], a3r = Ar[i + 3], a3i = Ai[i + 3];
            lr3 += r3r * a3r - r3i * a3i;
            li3 += r3r * a3i + r3i * a3r;
        }
        for (; i < k; ++i) {
            float rr = Rr[k - i], ri = Ri[k - i], ar = Ar[i], ai = Ai[i];
            lr0 += rr * ar - ri * ai;
            li0 += rr * ai + ri * ar;
        }
        float lambda_r = (lr0 + lr1) + (lr2 + lr3);
        float lambda_i = (li0 + li1) + (li2 + li3);

        float gamma_r = -lambda_r * inv_E;
        float gamma_i = -lambda_i * inv_E;

        float abs2_gamma = gamma_r * gamma_r + gamma_i * gamma_i;
        if (!(abs2_gamma < 1.0f)) {
            Xr[0] = 0.0f;
            Xi[0] = 0.0f;
            return -1.0f;
        }
        float abs_gamma = sqrtf(abs2_gamma);
        E *= 1.0f - abs2_gamma;
        inv_E = 1.0f / E;

        Ar[k] = gamma_r;
        Ai[k] = gamma_i;
        float xr0 = Yr[k] + (gamma_r * y0r - gamma_i * y0i);
        float xi0 = Yi[k] + (gamma_r * y0i + gamma_i * y0r);
        float xr1 = 0.0f, xi1 = 0.0f;

        size_t lo = 1, hi = k - 1;
        for (; lo < hi; ++lo, --hi) {
            float alr = Ar[lo], ali = Ai[lo];
            float ahr = Ar[hi], ahi = Ai[hi];

            float nlr = alr + (gamma_r * ahr + gamma_i * ahi);
            float nli = ali + (gamma_i * ahr - gamma_r * ahi);
            float nhr = ahr + (gamma_r * alr + gamma_i * ali);
            float nhi = ahi + (gamma_i * alr - gamma_r * ali);

            Ar[lo] = nlr;
            Ai[lo] = nli;
            Ar[hi] = nhr;
            Ai[hi] = nhi;

            float yhr = Yr[hi], yhi = Yi[hi];
            float ylr = Yr[lo], yli = Yi[lo];
            xr0 += nlr * yhr - nli * yhi;
            xi0 += nlr * yhi + nli * yhr;
            xr1 += nhr * ylr - nhi * yli;
            xi1 += nhr * yli + nhi * ylr;
        }
        if (lo == hi) {
            float alr = Ar[lo], ali = Ai[lo];
            float nlr = alr + (gamma_r * alr + gamma_i * ali);
            float nli = ali + (gamma_i * alr - gamma_r * ali);
            Ar[lo] = nlr;
            Ai[lo] = nli;
            float ylr = Yr[lo], yli = Yi[lo];
            xr0 += nlr * ylr - nli * yli;
            xi0 += nlr * yli + nli * ylr;
        }

        cond_num *= 1.0f + abs_gamma;
        cond_den *= 1.0f - abs_gamma;

        float xr = xr0 + xr1;
        float xi = xi0 + xi1;
        float abs2_xi = xr * xr + xi * xi;
        r2 += abs2_xi * inv_E;
    }

    Xr[0] = r2;
    Xi[0] = 0.0f;
    return cond_num / cond_den;
}

static inline void aov_gls_impl(const float *Sw, const float *Cw, const float *Syw, const float *Cyw, int nfreq, float ws, float yws, float chi2_ref,
                                float *power, float *condition_out) {
    float inv_ws = 1.0f / ws;
    float inv_chi2_ref = 1.0f / chi2_ref;
    float half = 0.5f;
    float sqrt_half = (float)M_SQRT1_2;

    for (int idx = 0; idx < nfreq; ++idx) {
        float S = Sw[(size_t)nfreq + idx];
        float C = Cw[(size_t)nfreq + idx];
        float S2 = Sw[(size_t)2 * (size_t)nfreq + idx];
        float C2 = Cw[(size_t)2 * (size_t)nfreq + idx];
        float Sh = Syw[(size_t)nfreq + idx];
        float Ch = Cyw[(size_t)nfreq + idx];

        float num = S2 - (2.0f * S * C * inv_ws);
        float den = C2 - ((C * C - S * S) * inv_ws);
        float radius = sqrtf((num * num) + (den * den));

        float S2w = 0.0f;
        float C2w = 1.0f;
        if (radius != 0.0f) {
            float den_abs = den;
            float den_sign = 1.0f;
            if (den < 0.0f) {
                den_abs = -den;
                den_sign = -1.0f;
            }
            S2w = den_sign * num / radius;
            C2w = den_abs / radius;
        }

        float one_plus_c2 = 1.0f + C2w;
        float one_minus_c2 = 1.0f - C2w;
        if (one_plus_c2 < 0.0f) one_plus_c2 = 0.0f;
        if (one_minus_c2 < 0.0f) one_minus_c2 = 0.0f;

        float Ctau = sqrt_half * sqrtf(one_plus_c2);
        float Stau = 0.0f;
        if (S2w > 0.0f)
            Stau = sqrt_half * sqrtf(one_minus_c2);
        else if (S2w < 0.0f)
            Stau = -sqrt_half * sqrtf(one_minus_c2);

        float YC = (Ch * Ctau) + (Sh * Stau);
        float YS = (Sh * Ctau) - (Ch * Stau);
        float XC = (C * Ctau) + (S * Stau);
        float XS = (S * Ctau) - (C * Stau);

        float CC = half * (ws + ((C2 * C2w) + (S2 * S2w)));
        float SS = half * (ws - ((C2 * C2w) + (S2 * S2w)));
        CC -= (XC * XC) * inv_ws;
        SS -= (XS * XS) * inv_ws;
        YC -= (yws * XC) * inv_ws;
        YS -= (yws * XS) * inv_ws;

        power[idx] = aov_clamp_r2((((YC * YC) / CC) + ((YS * YS) / SS)) * inv_chi2_ref);
        if (condition_out) {
            /*
             * Cybenko product P for the 3x3 Toeplitz matrix
             * R0 = ws, R1 = C - iS, R2 = C2 - iS2:
             *   |k1| = |R1| / R0
             *   |k2| = |R0 R2 - R1^2| / (R0^2 - |R1|^2)
             * The condition value is n * P with n = 3.
             */
            float c = C * inv_ws;
            float s = S * inv_ws;
            float c2 = C2 * inv_ws;
            float s2 = S2 * inv_ws;
            float c2_plus_s2 = (c * c) + (s * s);
            float k1_abs2 = aov_clamp_reflection_abs2(c2_plus_s2);
            float k2_num_r = c2 - (c * c) + (s * s);
            float k2_num_i = s2 - (2.0f * c * s);
            float k2_den = 1.0f - c2_plus_s2;
            float max_abs2 = aov_clamp_reflection_abs2(10.0f);
            float k2_abs2 = max_abs2;
            if (k2_den > 0.0f) {
                k2_abs2 = aov_clamp_reflection_abs2(((k2_num_r * k2_num_r) + (k2_num_i * k2_num_i)) / (k2_den * k2_den));
            }
            condition_out[idx] = 3.0f * aov_reflection_condition_step(k1_abs2) * aov_reflection_condition_step(k2_abs2);
        }
    }
}

static inline float aov_solve_single_from_sums(const float *Sw, const float *Cw, const float *Syw, const float *Cyw, int degree, float chi2_ref, float *scratch,
                                               size_t scratch_len) {
    if (degree == 1) {
        float power = aov_invalid_value();
        aov_gls_impl(Sw, Cw, Syw, Cyw, 1, Cw[0], Cyw[0], chi2_ref, &power, NULL);
        return power;
    }

    int norder = (2 * degree) + 1;
    size_t required = ((size_t)norder + 1U) * 2U + ((size_t)norder * 6U);
    if (!scratch || scratch_len < required) return aov_invalid_value();

    size_t offset = 0;
    float *Rr = scratch + offset;
    offset += (size_t)norder + 1U;
    float *Ri = scratch + offset;
    offset += (size_t)norder + 1U;
    float *Yr = scratch + offset;
    offset += (size_t)norder;
    float *Yi = scratch + offset;
    offset += (size_t)norder;
    float *Xr = scratch + offset;
    offset += (size_t)norder;
    float *Xi = scratch + offset;
    offset += (size_t)norder;
    float *Ar = scratch + offset;
    offset += (size_t)norder;
    float *Ai = scratch + offset;

    for (int k = 0; k < norder; ++k) {
        Rr[k] = Cw[k];
        Ri[k] = -Sw[k];
        int h = k - degree;
        if (h == 0) {
            Yr[k] = Cyw[0];
            Yi[k] = 0.0f;
        } else if (h > 0) {
            Yr[k] = Cyw[h];
            Yi[k] = -Syw[h];
        } else {
            Yr[k] = Cyw[-h];
            Yi[k] = Syw[-h];
        }
    }
    Rr[norder] = 0.0f;
    Ri[norder] = 0.0f;

    float condition = aov_solve_levinson_scalar((size_t)norder, Rr, Ri, Yr, Yi, Xr, Xi, Ar, Ai);
    if (aov_condition_is_singular(condition)) return aov_invalid_value();

    float dot = Xr[0];
    return aov_clamp_r2(dot / chi2_ref);
}

static inline int aov_solve_periodogram_vec(const float *Sw, const float *Cw, const float *Syw, const float *Cyw, int nfreq, int degree, float chi2_ref,
                                            float *power, float *condition_out, buffer_t *buffer) {
    int norder = (2 * degree) + 1;
    if (!buffer_ensure_aov_solver_vec(buffer, degree)) return -1;
    /* Row scratch lives in the buffer: no per-block allocation in the hot path.
     * Layout: Rr/Ri (norder+1) then six norder-long VEC rows. */
    VEC *rows = (VEC *)buffer->aovSolverVec;
    if (!rows || buffer->aovSolverVecCap < (size_t)(2 * (norder + 1) + 6 * norder)) return -1;
    VEC *Rr = rows;
    VEC *Ri = Rr + (size_t)norder + 1U;
    VEC *Yr = Ri + (size_t)norder + 1U;
    VEC *Yi = Yr + (size_t)norder;
    VEC *Xr = Yi + (size_t)norder;
    VEC *Xi = Xr + (size_t)norder;
    VEC *Ar = Xi + (size_t)norder;
    VEC *Ai = Ar + (size_t)norder;

    float inv_chi2_ref = 1.0f / chi2_ref;
    for (int base = 0; base < nfreq; base += VEC_LEN) {
        if (base + VEC_LEN <= nfreq) {
            /* Every sum row is contiguous: one vector load per row instead of
             * VEC_LEN scalar loads. Same bits, same order. */
            for (int k = 0; k < norder; ++k) {
                int h = k - degree;
                const size_t off = (size_t)k * (size_t)nfreq + (size_t)base;
                Rr[k].data = load_vecf_u(Cw + off).data;
                Ri[k].data = -load_vecf_u(Sw + off).data;
                if (h == 0) {
                    Yr[k].data = load_vecf_u(Cyw + base).data;
                    Yi[k].data = SET_VEC(0.0f).data;
                } else if (h > 0) {
                    const size_t yoff = (size_t)h * (size_t)nfreq + (size_t)base;
                    Yr[k].data = load_vecf_u(Cyw + yoff).data;
                    Yi[k].data = -load_vecf_u(Syw + yoff).data;
                } else {
                    const size_t yoff = (size_t)(-h) * (size_t)nfreq + (size_t)base;
                    Yr[k].data = load_vecf_u(Cyw + yoff).data;
                    Yi[k].data = load_vecf_u(Syw + yoff).data;
                }
            }
        } else {
            for (int k = 0; k < norder; ++k) {
                int h = k - degree;
                for (int lane = 0; lane < VEC_LEN; ++lane) {
                    int idx = base + lane;
                    if (idx >= nfreq) idx = nfreq - 1;
                    Rr[k].values[lane] = Cw[(size_t)k * (size_t)nfreq + (size_t)idx];
                    Ri[k].values[lane] = -Sw[(size_t)k * (size_t)nfreq + (size_t)idx];
                    if (h == 0) {
                        Yr[k].values[lane] = Cyw[idx];
                        Yi[k].values[lane] = 0.0f;
                    } else if (h > 0) {
                        Yr[k].values[lane] = Cyw[(size_t)h * (size_t)nfreq + (size_t)idx];
                        Yi[k].values[lane] = -Syw[(size_t)h * (size_t)nfreq + (size_t)idx];
                    } else {
                        int ah = -h;
                        Yr[k].values[lane] = Cyw[(size_t)ah * (size_t)nfreq + (size_t)idx];
                        Yi[k].values[lane] = Syw[(size_t)ah * (size_t)nfreq + (size_t)idx];
                    }
                }
            }
        }
        Rr[norder] = SET_VEC(0.0f);
        Ri[norder] = SET_VEC(0.0f);

        VEC condition = aov_solve_levinson_vec((size_t)norder, Rr, Ri, Yr, Yi, Xr, Xi, Ar, Ai);
        for (int lane = 0; lane < VEC_LEN; ++lane) {
            int idx = base + lane;
            if (idx >= nfreq) continue;
            float cond_val = condition.values[lane];
            if (condition_out) condition_out[idx] = cond_val;
            if (aov_condition_is_singular(cond_val)) {
                power[idx] = aov_invalid_value();
                continue;
            }
            float dot = Xr[0].values[lane];
            power[idx] = aov_clamp_r2(dot * inv_chi2_ref);
        }
    }
    return 0;
}

static inline bool aov_quadratic_peak_position(double freq, double fstep, float left, float center, float right, float oversampling, double *peak_freq,
                                               float *peak_magnitude) {
    if (!float_is_finite_bits(left) || !float_is_finite_bits(center) || !float_is_finite_bits(right)) return false;
    *peak_freq = freq;
    *peak_magnitude = center;
    if (oversampling < 3.0f) return true;

    double x0 = freq - fstep;
    double x1 = freq;
    double x2 = freq + fstep;
    double slope01 = ((double)center - (double)left) / (x1 - x0);
    double slope12 = ((double)right - (double)center) / (x2 - x1);
    double curvature = (slope12 - slope01) / (x2 - x0);
    if (curvature == 0.0) return true;

    double linear = slope01 - curvature * (x0 + x1);
    double vx = -linear / (2.0 * curvature);
    double vy = (double)left + slope01 * (vx - x0) + curvature * (vx - x0) * (vx - x1);
    float vyf = (float)vy;
    if (double_is_finite_bits(vx) && float_is_finite_bits(vyf) && vx >= x0 && vx <= x2) {
        *peak_freq = vx;
        *peak_magnitude = vyf;
    }
    return true;
}

typedef struct {
    bool has_left;
    bool has_center;
    uint32_t left_idx;
    uint32_t center_idx;
    double left_freq;
    double center_freq;
    float left_value;
    float center_value;
    float left_r2;
    float center_r2;
} aov_peak_stream_t;

static inline void aov_append_peak(buffer_t *buffer, const parameters *params, double freq, float stat, float r2, double df);

static inline void aov_stream_peak_value(aov_peak_stream_t *stream, buffer_t *buffer, const parameters *params, double freq, float value, float r2,
                                         uint32_t idx, uint32_t nfreq, float threshold, double fstep, double df, char *stringBuff, int precision,
                                         bool write_spectrum, bool scan_peaks) {
    if (write_spectrum) {
        float magnitude =
            (target_statistic(buffer, params) == STATISTIC_BAYES) ? value : aov_likelihood_from_r2(value, params->nterms, periodogram_effective_n(buffer));
        if (!float_is_finite_bits(magnitude) || magnitude < 0.0f) magnitude = 0.0f;
        appendFreq(freq, magnitude, precision, params->outputPeriod, &buffer->spectrum, stringBuff);
    }

    if (scan_peaks && stream->has_left && stream->has_center && stream->center_idx > 0U && idx < nfreq) {
        double peak_freq = stream->center_freq;
        float peak_magnitude = stream->center_value;
        if (aov_quadratic_peak_position(stream->center_freq, fstep, stream->left_value, stream->center_value, value, params->oversamplingFactor, &peak_freq,
                                        &peak_magnitude) &&
            stream->center_value > stream->left_value && stream->center_value > value &&
            (stream->center_value > threshold || mode_evaluates_all_local_peaks(params->mode))) {
            float peak_r2 = (target_statistic(buffer, params) == STATISTIC_BAYES) ? stream->center_r2 : peak_magnitude;
            aov_append_peak(buffer, params, peak_freq, peak_magnitude, peak_r2, df);
        }
    }

    stream->has_left = stream->has_center;
    stream->left_idx = stream->center_idx;
    stream->left_freq = stream->center_freq;
    stream->left_value = stream->center_value;
    stream->left_r2 = stream->center_r2;
    stream->has_center = true;
    stream->center_idx = idx;
    stream->center_freq = freq;
    stream->center_value = value;
    stream->center_r2 = r2;
}

static inline void aov_gls_breadth(const VEC *Sw, const VEC *Cw, const VEC *Syw, const VEC *Cyw, int nslots, float chi2_ref, const float *slot_dec,
                                   VEC *power_out, VEC *condition_out) {
    const float inv_chi2_ref = 1.0f / chi2_ref;
    const vecf_data v_half = SET_VEC(0.5f).data;
    const vecf_data v_sqrt_half = SET_VEC((float)M_SQRT1_2).data;
    const vecf_data v_zero = SET_VEC(0.0f).data;
    const vecf_data v_one = SET_VEC(1.0f).data;
    const vecf_data v_two = SET_VEC(2.0f).data;
    const vecf_data v_three = SET_VEC(3.0f).data;
    const vecf_data v_limit = SET_VEC(0.9999999f).data;

    for (int s = 0; s < nslots; ++s) {
        const vecf_data ws = Cw[s].data;
        const vecf_data yws = Cyw[s].data;
        const vecf_data inv_ws = v_one / ws;

        const vecf_data S = Sw[(size_t)nslots + (size_t)s].data;
        const vecf_data C = Cw[(size_t)nslots + (size_t)s].data;
        const vecf_data S2 = Sw[(size_t)2 * (size_t)nslots + (size_t)s].data;
        const vecf_data C2 = Cw[(size_t)2 * (size_t)nslots + (size_t)s].data;
        const vecf_data Sh = Syw[(size_t)nslots + (size_t)s].data;
        const vecf_data Ch = Cyw[(size_t)nslots + (size_t)s].data;

        const vecf_data num = S2 - (v_two * S * C * inv_ws);
        const vecf_data den = C2 - ((C * C - S * S) * inv_ws);
        const vecf_data radius = vecf_sqrt((VEC){.data = num * num + den * den}).data;

        const veci_data nz = (radius != v_zero);
        const veci_data den_neg = (den < v_zero);
        const vecf_data den_abs = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)den_neg}, (VEC){.data = -den}, (VEC){.data = den}).data;
        const vecf_data den_sign = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)den_neg}, SET_VEC(-1.0f), SET_VEC(1.0f)).data;
        const vecf_data safe_rad = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)nz}, (VEC){.data = radius}, SET_VEC(1.0f)).data;
        const vecf_data S2w = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)nz}, (VEC){.data = den_sign * num / safe_rad}, SET_VEC(0.0f)).data;
        const vecf_data C2w = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)nz}, (VEC){.data = den_abs / safe_rad}, SET_VEC(1.0f)).data;

        vecf_data one_plus_c2 = v_one + C2w;
        vecf_data one_minus_c2 = v_one - C2w;
        one_plus_c2 = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(one_plus_c2 < v_zero)}, SET_VEC(0.0f), (VEC){.data = one_plus_c2}).data;
        one_minus_c2 = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(one_minus_c2 < v_zero)}, SET_VEC(0.0f), (VEC){.data = one_minus_c2}).data;

        const vecf_data Ctau = v_sqrt_half * vecf_sqrt((VEC){.data = one_plus_c2}).data;
        const vecf_data abs_Stau = v_sqrt_half * vecf_sqrt((VEC){.data = one_minus_c2}).data;
        vecf_data Stau = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(S2w > v_zero)}, (VEC){.data = abs_Stau}, SET_VEC(0.0f)).data;
        Stau = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(S2w < v_zero)}, (VEC){.data = -abs_Stau}, (VEC){.data = Stau}).data;

        vecf_data YC = Ch * Ctau + Sh * Stau;
        vecf_data YS = Sh * Ctau - Ch * Stau;
        const vecf_data XC = C * Ctau + S * Stau;
        const vecf_data XS = S * Ctau - C * Stau;

        vecf_data CC = v_half * (ws + C2 * C2w + S2 * S2w);
        vecf_data SS = v_half * (ws - (C2 * C2w + S2 * S2w));
        CC -= (XC * XC) * inv_ws;
        SS -= (XS * XS) * inv_ws;
        YC -= (yws * XC) * inv_ws;
        YS -= (yws * XS) * inv_ws;

        const float dec = slot_dec ? slot_dec[s] : 1.0f;
        const vecf_data raw_r2 = ((YC * YC) / CC + (YS * YS) / SS) * SET_VEC(dec * inv_chi2_ref).data;
        VEC clamped;
        for (int v = 0; v < VEC_LEN; ++v) clamped.values[v] = aov_clamp_r2(((VEC){.data = raw_r2}).values[v]);
        power_out[s] = clamped;

        if (condition_out) {
            const vecf_data c = C * inv_ws;
            const vecf_data sn = S * inv_ws;
            const vecf_data c2 = C2 * inv_ws;
            const vecf_data s2 = S2 * inv_ws;
            const vecf_data c2_plus_s2 = c * c + sn * sn;
            const vecf_data k2_num_r = c2 - c * c + sn * sn;
            const vecf_data k2_num_i = s2 - v_two * c * sn;
            const vecf_data k2_den = v_one - c2_plus_s2;

            vecf_data k1_abs2 = c2_plus_s2;
            k1_abs2 = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(k1_abs2 > v_limit)}, (VEC){.data = v_limit}, (VEC){.data = k1_abs2}).data;
            k1_abs2 = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(k1_abs2 >= v_zero)}, (VEC){.data = k1_abs2}, (VEC){.data = v_limit}).data;

            const vecf_data k2_den_safe = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(k2_den > v_zero)}, (VEC){.data = k2_den}, SET_VEC(1.0f)).data;
            const vecf_data k2_ratio = (k2_num_r * k2_num_r + k2_num_i * k2_num_i) / (k2_den_safe * k2_den_safe);
            vecf_data k2_abs2 = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(k2_den > v_zero)}, (VEC){.data = k2_ratio}, (VEC){.data = v_limit}).data;
            k2_abs2 = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(k2_abs2 > v_limit)}, (VEC){.data = v_limit}, (VEC){.data = k2_abs2}).data;
            k2_abs2 = (vecf_data)vecf_select_f((UVEC){.data = (vecu_data)(k2_abs2 >= v_zero)}, (VEC){.data = k2_abs2}, (VEC){.data = v_limit}).data;

            const vecf_data r1 = vecf_sqrt((VEC){.data = k1_abs2}).data;
            const vecf_data r2 = vecf_sqrt((VEC){.data = k2_abs2}).data;
            condition_out[s].data = v_three * ((v_one + r1) / (v_one - r1)) * ((v_one + r2) / (v_one - r2));
        }
    }
}

static inline int aov_solve_periodogram_breadth(const VEC *Sw, const VEC *Cw, const VEC *Syw, const VEC *Cyw, int nslots, int degree, float chi2_ref,
                                                const float *slot_dec, VEC *power_out, VEC *condition_out, buffer_t *buffer) {
    int norder = (2 * degree) + 1;
    if (!buffer_ensure_aov_solver_vec(buffer, degree)) return -1;
    VEC *rows = (VEC *)buffer->aovSolverVec;
    if (!rows || buffer->aovSolverVecCap < (size_t)(2 * (norder + 1) + 6 * norder)) return -1;
    VEC *Rr = rows;
    VEC *Ri = Rr + (size_t)norder + 1U;
    VEC *Yr = Ri + (size_t)norder + 1U;
    VEC *Yi = Yr + (size_t)norder;
    VEC *Xr = Yi + (size_t)norder;
    VEC *Xi = Xr + (size_t)norder;
    VEC *Ar = Xi + (size_t)norder;
    VEC *Ai = Ar + (size_t)norder;

    const float inv_chi2_ref = 1.0f / chi2_ref;
    for (int s = 0; s < nslots; ++s) {
        for (int k = 0; k < norder; ++k) {
            int h = k - degree;
            const size_t off = (size_t)k * (size_t)nslots + (size_t)s;
            Rr[k].data = Cw[off].data;
            Ri[k].data = -Sw[off].data;
            if (h == 0) {
                Yr[k].data = Cyw[s].data;
                Yi[k].data = SET_VEC(0.0f).data;
            } else if (h > 0) {
                const size_t yoff = (size_t)h * (size_t)nslots + (size_t)s;
                Yr[k].data = Cyw[yoff].data;
                Yi[k].data = -Syw[yoff].data;
            } else {
                const size_t yoff = (size_t)(-h) * (size_t)nslots + (size_t)s;
                Yr[k].data = Cyw[yoff].data;
                Yi[k].data = Syw[yoff].data;
            }
        }
        Rr[norder] = SET_VEC(0.0f);
        Ri[norder] = SET_VEC(0.0f);

        VEC cond = aov_solve_levinson_vec((size_t)norder, Rr, Ri, Yr, Yi, Xr, Xi, Ar, Ai);
        if (condition_out) condition_out[s] = cond;

        const float scale = (slot_dec ? slot_dec[s] : 1.0f) * inv_chi2_ref;
        VEC out;
        for (int lane = 0; lane < VEC_LEN; ++lane) {
            if (aov_condition_is_singular(cond.values[lane])) {
                out.values[lane] = aov_invalid_value();
            } else {
                out.values[lane] = aov_clamp_r2(Xr[0].values[lane] * scale);
            }
        }
        power_out[s] = out;
    }
    return 0;
}

static inline void aov_emit_zero_blocks(const sweep_observer_t *obs, uint32_t emit_core_begin, uint32_t emit_core_end, uint32_t global_base) {
    if (!obs || !obs->on_block || emit_core_end <= emit_core_begin) return;
    float zeros[256] = {0};
    uint32_t pos = emit_core_begin;
    while (pos < emit_core_end) {
        uint32_t cnt = emit_core_end - pos;
        if (cnt > 256U) cnt = 256U;
        obs->on_block(obs->ctx, global_base + pos, cnt, zeros);
        pos += cnt;
    }
}

static inline int execute_aov_sweep_range(buffer_t *buffer, parameters *params, double fmin, double fstep, uint32_t nfreq, float threshold, double df,
                                          bool write_spectrum, bool store_power, bool scan_peaks, int precision, char *stringBuff,
                                          const aov_reference_t *precomputed_ref, uint32_t emit_core_begin, uint32_t emit_core_end, uint32_t global_base) {
    if (nfreq == 0) return 0;
    const sweep_observer_t *obs = params->sweepObserver;
    if (store_power && !buffer_ensure_power(buffer, (size_t)nfreq + 1U)) return -1;
    if (!aov_target_has_dof(buffer, params->nterms)) {
        if (write_spectrum || store_power) {
            for (uint32_t i = 0; i < nfreq; ++i) {
                double freq = fmin + ((double)i * fstep);
                if (store_power) buffer->power[i] = 0.0f;
                if (write_spectrum) appendFreq(freq, 0.0f, precision, params->outputPeriod, &buffer->spectrum, stringBuff);
            }
        }
        if (__builtin_expect(obs != NULL, 0)) aov_emit_zero_blocks(obs, emit_core_begin, emit_core_end, global_base);
        return 0;
    }

    aov_reference_t ref;
    if (precomputed_ref) {
        ref = *precomputed_ref;
    } else if (!aov_prepare_reference(buffer, params->epsilon, &ref)) {
        if (write_spectrum || store_power) {
            for (uint32_t i = 0; i < nfreq; ++i) {
                double freq = fmin + ((double)i * fstep);
                if (store_power) buffer->power[i] = 0.0f;
                if (write_spectrum) appendFreq(freq, 0.0f, precision, params->outputPeriod, &buffer->spectrum, stringBuff);
            }
        }
        if (__builtin_expect(obs != NULL, 0)) aov_emit_zero_blocks(obs, emit_core_begin, emit_core_end, global_base);
        return 0;
    }

    int degree = params->nterms;
    int max_factor = 2 * degree;
    uint32_t block_len = buffer->activeOutputLen;
    if (block_len == 0U) return -1;

    if (!buffer_ensure_aov_arrays(buffer, (size_t)block_len, params->nterms)) return -1;
    if (!buffer_ensure_aov_weights(buffer, (size_t)buffer->n)) return -1;
    if ((!buffer->fftReal2 || !buffer->fftImag2) && buffer->nufftWorkspace) {
        nufft1_external_sizes sz = nufft1_external_sizes_for_plan((int)buffer->activeGridLen, params->gridMode);
        if (!buffer->fftReal2) buffer->fftReal2 = aligned_alloc(64, round_buffer(sz.fft_len * sizeof(float)));
        if (!buffer->fftImag2) buffer->fftImag2 = aligned_alloc(64, round_buffer(sz.fft_len * sizeof(float)));
        if (!buffer->fftReal2 || !buffer->fftImag2) return -1;
        nufft1_workspace_set_pair_buffers(buffer->nufftWorkspace, buffer->fftReal2, buffer->fftImag2);
    }

    float *__restrict w_arr = buffer->aovWeights;
    float *__restrict yw_arr = buffer->aovYWeights;
    for (uint32_t m = 0; m < buffer->n; ++m) {
        float w = 1.0f / ((buffer->dy[m] * buffer->dy[m]) + params->epsilon);
        w_arr[m] = w;
        yw_arr[m] = w * (buffer->y[m] - ref.ymean);
    }

    if (nufft1_workspace_get_active_mpoints(buffer->nufftWorkspace) != (int)buffer->n) {
        nufft1_precompute(buffer->nufftWorkspace, buffer->x, (int)buffer->n, fstep);
    }

    size_t num_blocks = ((size_t)nfreq + (size_t)block_len - 1U) / (size_t)block_len;
    int status = 0;
    aov_peak_stream_t stream = {0};
    int n_eff = periodogram_effective_n(buffer);
    bool is_bayes = (target_statistic(buffer, params) == STATISTIC_BAYES);

    const bool deferred = nufft1_workspace_slots_ok(buffer->nufftWorkspace) != 0;
    const int exec_mode = deferred ? NUFFT1_OUT_SLOTS_RAW : NUFFT1_OUT_NATURAL;
    const float *slot_phi = deferred ? nufft1_slot_phi_hat(params->nufftPlan) : NULL;
    const float *slot_dec = deferred ? nufft1_slot_deconv(params->nufftPlan) : NULL;
    if (deferred && (!slot_phi || !slot_dec)) return -1;

    VEC *Sw_v = (VEC *)buffer->aovSw;
    VEC *Cw_v = (VEC *)buffer->aovCw;
    VEC *Syw_v = (VEC *)buffer->aovSyw;
    VEC *Cyw_v = (VEC *)buffer->aovCyw;
    VEC *power_v = (VEC *)buffer->aovPower;
    VEC *cond_v = is_bayes ? (VEC *)buffer->aovCondition : NULL;

    const vecf_data v_zero = SET_VEC(0.0f).data;
    const vecf_data v_ws = SET_VEC(ref.ws).data;
    const vecf_data v_yws = SET_VEC(ref.yws).data;
    if (slot_phi) {
        for (uint32_t s = 0; s < block_len; ++s) {
            const vecf_data phi = SET_VEC(slot_phi[s]).data;
            Sw_v[s].data = v_zero;
            Cw_v[s].data = v_ws * phi;
            Syw_v[s].data = v_zero;
            Cyw_v[s].data = v_yws * phi;
        }
    } else {
        for (uint32_t s = 0; s < block_len; ++s) {
            Sw_v[s].data = v_zero;
            Cw_v[s].data = v_ws;
            Syw_v[s].data = v_zero;
            Cyw_v[s].data = v_yws;
        }
    }

    const size_t row_floats = (size_t)block_len * (size_t)VEC_LEN;
    float *bayes_arr = buffer->blockReal;

    for (size_t block_base = 0; block_base < num_blocks; block_base += (size_t)VEC_LEN) {
        if (__builtin_expect(obs != NULL && obs->is_cancelled != NULL && obs->is_cancelled(obs->ctx), 0)) {
            status = -2;
            break;
        }
        const size_t rem_blocks = num_blocks - block_base;
        const int active_lanes = (rem_blocks < (size_t)VEC_LEN) ? (int)rem_blocks : VEC_LEN;
        const uint32_t base = (uint32_t)(block_base * (size_t)block_len);
        const int total_remaining = (int)(nfreq - base);

        for (int q = 1; q <= degree; ++q) {
            const size_t qoff = (size_t)q * row_floats;
            nufft1_execute_breadth_pair(buffer->nufftWorkspace, buffer->x, w_arr, yw_arr, fmin, (int)block_len, (int)block_base, q, exec_mode,
                                        buffer->aovCw + qoff, buffer->aovSw + qoff, buffer->aovCyw + qoff, buffer->aovSyw + qoff);
        }
        for (int q = degree + 1; q <= max_factor; ++q) {
            const size_t qoff = (size_t)q * row_floats;
            nufft1_execute_breadth(buffer->nufftWorkspace, buffer->x, w_arr, fmin, (int)block_len, (int)block_base, q, exec_mode, buffer->aovCw + qoff,
                                   buffer->aovSw + qoff);
        }

        if (degree == 1) {
            aov_gls_breadth(Sw_v, Cw_v, Syw_v, Cyw_v, (int)block_len, ref.chi2_ref, slot_dec, power_v, cond_v);
        } else {
            status = aov_solve_periodogram_breadth(Sw_v, Cw_v, Syw_v, Cyw_v, (int)block_len, degree, ref.chi2_ref, slot_dec, power_v, cond_v, buffer);
            if (status != 0) break;
        }

        if (deferred) {
            nufft1_finish_slots_breadth(buffer->nufftWorkspace, buffer->aovPower, buffer->aovPowerGrid, (int)block_len, active_lanes, total_remaining);
            if (is_bayes)
                nufft1_finish_slots_breadth(buffer->nufftWorkspace, buffer->aovCondition, buffer->aovConditionGrid, (int)block_len, active_lanes,
                                            total_remaining);
        } else {
            for (int v = 0; v < active_lanes; ++v) {
                const uint32_t lane_base = base + (uint32_t)v * block_len;
                if (lane_base >= nfreq) break;
                uint32_t count_v = block_len;
                if (lane_base + count_v > nfreq) count_v = nfreq - lane_base;
                float *pdst = buffer->aovPowerGrid + (size_t)v * (size_t)block_len;
                float *cdst = is_bayes ? (buffer->aovConditionGrid + (size_t)v * (size_t)block_len) : NULL;
                for (uint32_t k = 0; k < count_v; ++k) {
                    pdst[k] = power_v[k].values[v];
                    if (cdst) cdst[k] = cond_v[k].values[v];
                }
            }
        }

        for (int v = 0; v < active_lanes; ++v) {
            const uint32_t lane_base = base + (uint32_t)v * block_len;
            if (lane_base >= nfreq) break;
            uint32_t count_v = block_len;
            if (lane_base + count_v > nfreq) count_v = nfreq - lane_base;
            const float *power_grid = buffer->aovPowerGrid + (size_t)v * (size_t)block_len;
            if (is_bayes) {
                const float *cond_grid = buffer->aovConditionGrid + (size_t)v * (size_t)block_len;
                nll_convert_spectrum_bayes_batch(power_grid, cond_grid, bayes_arr, count_v, degree, n_eff);
            }
            for (uint32_t i = 0; i < count_v; ++i) {
                const uint32_t idx = lane_base + i;
                const double freq = fmin + ((double)idx * fstep);
                const float r2_val = power_grid[i];
                const float stream_val = is_bayes ? bayes_arr[i] : r2_val;
                if (store_power) buffer->power[idx] = stream_val;
                aov_stream_peak_value(&stream, buffer, params, freq, stream_val, r2_val, idx, nfreq, threshold, fstep, df, stringBuff, precision,
                                      write_spectrum, scan_peaks);
            }
            if (__builtin_expect(obs != NULL && obs->on_block != NULL, 0)) {
                uint32_t lo = lane_base > emit_core_begin ? lane_base : emit_core_begin;
                uint32_t hi = (lane_base + count_v) < emit_core_end ? (lane_base + count_v) : emit_core_end;
                if (lo < hi) {
                    uint32_t off = lo - lane_base;
                    uint32_t cnt = hi - lo;
                    if (is_bayes) {
                        obs->on_block(obs->ctx, global_base + lo, cnt, bayes_arr + off);
                    } else {
                        nll_convert_spectrum_batch(power_grid + off, bayes_arr, cnt, degree, n_eff);
                        obs->on_block(obs->ctx, global_base + lo, cnt, bayes_arr);
                    }
                }
            }
        }
    }
    return status;
}

static inline int execute_aov_sweep(buffer_t *buffer, parameters *params, double fmin, double fstep, uint32_t nfreq, float threshold, double df,
                                    bool write_spectrum, bool store_power, bool scan_peaks, int precision, char *stringBuff,
                                    const aov_reference_t *precomputed_ref) {
    return execute_aov_sweep_range(buffer, params, fmin, fstep, nfreq, threshold, df, write_spectrum, store_power, scan_peaks, precision, stringBuff,
                                   precomputed_ref, 0U, nfreq, 0U);
}

static inline float aov_get_stat(buffer_t *buffer, const parameters *params, double freq) {
    int degree = params->nterms;
    if (degree <= 0 || !aov_target_has_dof(buffer, degree)) return aov_invalid_value();

    aov_reference_t ref;
    if (!aov_prepare_reference(buffer, params->epsilon, &ref)) return aov_invalid_value();

    int trig_len = (2 * degree) + 1;
    int ytrig_len = degree + 1;
    size_t scratch_len = aov_single_scratch_len(degree);
    size_t required_len = (size_t)(2 * trig_len + 2 * ytrig_len) + scratch_len;
    if (!buffer->aovScratch || buffer->aovScratchLen < required_len) return aov_invalid_value();
    float *scratch = buffer->aovScratch;
    size_t offset = 0;
    float *Sw = scratch + offset;
    offset += (size_t)trig_len;
    float *Cw = scratch + offset;
    offset += (size_t)trig_len;
    float *Syw = scratch + offset;
    offset += (size_t)ytrig_len;
    float *Cyw = scratch + offset;
    offset += (size_t)ytrig_len;

    Cw[0] = ref.ws;
    Sw[0] = 0.0f;
    Cyw[0] = ref.yws;
    Syw[0] = 0.0f;

    for (int k = 1; k <= 2 * degree; ++k) {
        Cw[k] = 0.0f;
        Sw[k] = 0.0f;
    }
    for (int k = 1; k <= degree; ++k) {
        Cyw[k] = 0.0f;
        Syw[k] = 0.0f;
    }

    for (uint32_t i = 0; i < buffer->n; ++i) {
        float weight = 1.0f / ((buffer->dy[i] * buffer->dy[i]) + params->epsilon);
        float yw = weight * (buffer->y[i] - ref.ymean);
        /* Fold the phase in double: at high frequency x*freq reaches far past
         * float's integer precision, which used to cost ~1e-2 cycles here. */
        double phase = buffer->x[i] * freq;
        phase -= trunc(phase);
        for (int k = 1; k <= 2 * degree; ++k) {
            float kphase = (float)(phase * (double)k);
            float c, s;
            sincos2pif_tls(kphase, &c, &s);
            Cw[k] += weight * c;
            Sw[k] += weight * s;
            if (k <= degree) {
                Cyw[k] += yw * c;
                Syw[k] += yw * s;
            }
        }
    }

    return aov_solve_single_from_sums(Sw, Cw, Syw, Cyw, degree, ref.chi2_ref, scratch + offset, buffer->aovScratchLen - offset);
}

static inline void aov_binsearch_peak(peak_t *peak, buffer_t *buffer, const parameters *params, double df) {
    float center = aov_get_stat(buffer, params, peak->freq);
    if (float_is_finite_bits(center)) peak->r2 = center;
    double step = df;
    for (int i = 0; i < 12; ++i) {
        step *= 0.5;
        double freq_tmp = peak->freq - step;
        float stat = aov_get_stat(buffer, params, freq_tmp);
        if (float_is_finite_bits(stat) && stat > peak->r2) {
            peak->r2 = stat;
            peak->freq = freq_tmp;
        }
        freq_tmp = peak->freq + step;
        stat = aov_get_stat(buffer, params, freq_tmp);
        if (float_is_finite_bits(stat) && stat > peak->r2) {
            peak->r2 = stat;
            peak->freq = freq_tmp;
        }
    }
}

static inline void aov_append_peak(buffer_t *buffer, const parameters *params, double freq, float stat, float r2, double df) {
    if (params->npeaks <= 0) return;
    if (!float_is_finite_bits(stat)) return;
    const eval_method_t *method = eval_method_for_params(params);
    peak_t appended = {0};
    appended.freq = freq;
    appended.r2 = float_is_finite_bits(r2) ? r2 : 0.0f;
    appended.p = stat;

    float rank = stat;
    if (!mode_defers_peak_evaluation(params->mode)) {
        if (mode_eagerly_refines_peaks(params->mode)) {
            binsearch_peak(&appended, buffer, params, method, df);
        } else {
            evaluate_peak_at_current_frequency(&appended, buffer, params, method);
        }
        rank = eval_peak_rank(method, &appended);
        if (!float_is_finite_bits(rank)) return;
    }

    int idx = (int)buffer->nPeaks;
    float last_rank =
        mode_defers_peak_evaluation(params->mode) ? buffer->peaks[params->npeaks - 1].p : eval_peak_rank(method, &buffer->peaks[params->npeaks - 1]);
    if (idx >= params->npeaks && rank <= last_rank) return;
    while (idx > 0) {
        float prev_rank = mode_defers_peak_evaluation(params->mode) ? buffer->peaks[idx - 1].p : eval_peak_rank(method, &buffer->peaks[idx - 1]);
        if (rank <= prev_rank) break;
        --idx;
    }
    if (buffer->nPeaks < (uint32_t)params->npeaks) ++buffer->nPeaks;
    for (int i = (int)buffer->nPeaks - 1; i > idx; --i) buffer->peaks[i] = buffer->peaks[i - 1];
    if (idx < params->npeaks) buffer->peaks[idx] = appended;
}

static inline void aov_sort_peaks(peak_t *peaks, int length, buffer_t *buffer, const parameters *params, double df) {
    const eval_method_t *method = eval_method_for_params(params);
    int n_eff = periodogram_effective_n(buffer);
    if (params->mode == 0) {
        if (target_statistic(buffer, params) != STATISTIC_BAYES) {
            for (int i = 0; i < length; ++i) peaks[i].p = aov_likelihood_from_r2(peaks[i].r2, params->nterms, n_eff);
        }
        return;
    }

    for (int i = 0; i < length; ++i) {
        if (mode_defers_peak_evaluation(params->mode)) evaluate_peak_at_current_frequency(&peaks[i], buffer, params, method);
        if (mode_refines_retained_peaks(params->mode)) {
            binsearch_peak(&peaks[i], buffer, params, method, df);
        } else if (eval_peak_needs_result(&peaks[i])) {
            evaluate_peak_at_current_frequency(&peaks[i], buffer, params, method);
        }
    }

    for (int i = 1; i < length; ++i) {
        peak_t key = peaks[i];
        int j = i - 1;
        while (j >= 0 && eval_peak_rank(method, &peaks[j]) < eval_peak_rank(method, &key)) {
            peaks[j + 1] = peaks[j];
            --j;
        }
        peaks[j + 1] = key;
    }
}

#endif
