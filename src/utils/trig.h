#ifndef TRIG_H
#define TRIG_H

#include <math.h>
#include <stdint.h>
#include <string.h>

#include "simd.h"

/* =========================================================================
 * Fast octant-reduced 2*pi-periodic trig kernels (from Toeplitz-LS).
 *
 * Reducing to [-0.125, 0.125] (f^2 <= 1/64) cuts the minimax polynomial
 * degree to 4 terms while achieving < 0.5 ULP accuracy and exact cos(0) = 1.
 * The octant index q lets us evaluate sin and cos together branchlessly via
 * bitwise select and IEEE-754 sign-bit XOR.
 * ========================================================================= */

#define TLS_COS2PIF_C3 (-83.5918198f)
#define TLS_COS2PIF_C2 64.9212341f
#define TLS_COS2PIF_C1 (-19.7391529f)
#define TLS_COS2PIF_C0 1.0f

#define TLS_SIN2PIF_S3 (-75.4016113f)
#define TLS_SIN2PIF_S2 81.5925446f
#define TLS_SIN2PIF_S1 (-41.3416634f)
#define TLS_SIN2PIF_S0 6.28318548f

static inline float tls_cos2pif_oct1(float f2) {
    float p = f2 * TLS_COS2PIF_C3 + TLS_COS2PIF_C2;
    p = p * f2 + TLS_COS2PIF_C1;
    return p * f2 + TLS_COS2PIF_C0;
}

static inline float tls_sin2pif_oct1(float f, float f2) {
    float p = f2 * TLS_SIN2PIF_S3 + TLS_SIN2PIF_S2;
    p = p * f2 + TLS_SIN2PIF_S1;
    p = p * f2 + TLS_SIN2PIF_S0;
    return p * f;
}

static inline void sincos2pif_tls(float x, float *c_out, float *s_out) {
#if defined(__SSE4_1__) || defined(__AVX__) || defined(__AVX512F__) || defined(__aarch64__)
    const float k = rintf(x * 4.0f);
    const float r = x - k * 0.25f;
    const uint32_t q = (uint32_t)(int32_t)k;
#else
    float f = x - (float)((int32_t)x);
    if (f < 0.0f) f += 1.0f;
    const uint32_t q = (uint32_t)(int32_t)(f * 4.0f + 0.5f);
    const float r = f - (float)q * 0.25f;
#endif
    const float f2 = r * r;
    const float pc = tls_cos2pif_oct1(f2);
    const float ps = tls_sin2pif_oct1(r, f2);
    const float cm = (q & 1u) ? ps : pc;
    const float sm = (q & 1u) ? pc : ps;
    *c_out = ((q + 1u) & 2u) ? -cm : cm;
    *s_out = (q & 2u) ? -sm : sm;
}

static inline float sin2pif_tls(float x) {
    float c, s;
    sincos2pif_tls(x, &c, &s);
    return s;
}

static inline float cos2pif_tls(float x) {
    float c, s;
    sincos2pif_tls(x, &c, &s);
    return c;
}

/* =========================================================================
 * Vector octant kernels and double->float phase reduction.
 * ========================================================================= */

typedef float trig_half_vecf __attribute__((vector_size(VEC_BYTES / 2)));

typedef union {
    vecf_data data;
    trig_half_vecf halves[2];
} trig_vecf_pair;

/* Exact fractional part of a double phase: phase - trunc(phase), |result| < 1. */
static inline DVEC aov_fold_phase_dvec(DVEC phase) {
    DVEC out;
    const DVEC lim = SET_DVEC(4503599627370496.0);
    vecl_data big = (vecl_data)(phase.data >= lim.data) | (vecl_data)(phase.data <= -lim.data) | (vecl_data)(phase.data != phase.data);
    int64_t any = 0;
    LVEC big_u = {.data = big};
    for (int i = 0; i < DVEC_LEN; ++i) any |= big_u.values[i];
    if (__builtin_expect(any != 0, 0)) {
        for (int i = 0; i < DVEC_LEN; ++i) out.values[i] = phase.values[i] - trunc(phase.values[i]);
        return out;
    }
    vecl_data trunc_int = __builtin_convertvector(phase.data, vecl_data);
    out.data = phase.data - __builtin_convertvector(trunc_int, vecd_data);
    return out;
}

/* Concatenate two DVEC fractional phases into one VEC (lane order preserved). */
static inline VEC aov_dvec_pair_to_vecf(DVEC lo, DVEC hi) {
    trig_vecf_pair pair;
    pair.halves[0] = __builtin_convertvector(lo.data, trig_half_vecf);
    pair.halves[1] = __builtin_convertvector(hi.data, trig_half_vecf);
    return (VEC){.data = pair.data};
}

static inline void sincos2pif_octant_vec(VEC r, UVEC q, VEC *c_out, VEC *s_out) {
    const vecf_data f2 = r.data * r.data;

    vecf_data ps = f2 * TLS_SIN2PIF_S3 + TLS_SIN2PIF_S2;
    ps = ps * f2 + TLS_SIN2PIF_S1;
    ps = ps * f2 + TLS_SIN2PIF_S0;
    const VEC s_oct = {.data = ps * r.data};

    vecf_data pc = f2 * TLS_COS2PIF_C3 + TLS_COS2PIF_C2;
    pc = pc * f2 + TLS_COS2PIF_C1;
    const VEC c_oct = {.data = pc * f2 + TLS_COS2PIF_C0};

    const vecu_data one = (vecu_data){} + 1u;
    const vecu_data two = (vecu_data){} + 2u;
    const UVEC swap = {.data = (vecu_data)((q.data & one) != (vecu_data){})};
    const VEC cm = vecf_select_f(swap, s_oct, c_oct);
    const VEC sm = vecf_select_f(swap, c_oct, s_oct);

    vecu_data sb, cb;
    memcpy(&sb, &sm.data, sizeof(sb));
    memcpy(&cb, &cm.data, sizeof(cb));
    sb ^= (q.data & two) << 30;
    cb ^= ((q.data + one) & two) << 30;
    memcpy(&s_out->data, &sb, sizeof(s_out->data));
    memcpy(&c_out->data, &cb, sizeof(c_out->data));
}

/* Simultaneous sin & cos of two DVEC double phases (x_lo, x_hi), packed into one
 * float VEC after modulo-1 reduction in double precision.  Avoids any int32
 * phase range limit even on multi-decade time baselines. */
static inline void sincos2pif_d_vec(DVEC x_lo, DVEC x_hi, VEC *c_out, VEC *s_out) {
    const DVEC r_lo = {.data = x_lo.data - dvec_floor(x_lo).data};
    const DVEC r_hi = {.data = x_hi.data - dvec_floor(x_hi).data};
    const VEC f = aov_dvec_pair_to_vecf(r_lo, r_hi);

#if defined(__SSE4_1__) || defined(__AVX__) || defined(__AVX512F__) || defined(__aarch64__)
    VEC k = {0};
    for (int i = 0; i < VEC_LEN; ++i) k.values[i] = rintf(f.values[i] * 4.0f);
    const VEC r = {.data = f.data - k.data * 0.25f};
    UVEC q = {0};
    for (int i = 0; i < VEC_LEN; ++i) q.values[i] = (uint32_t)(int32_t)k.values[i];
#else
    const veci_data qi = __builtin_convertvector(f.data * 4.0f + 0.5f, veci_data);
    const UVEC q = {.data = (vecu_data)qi};
    const VEC r = {.data = f.data - __builtin_convertvector(qi, vecf_data) * 0.25f};
#endif

    sincos2pif_octant_vec(r, q, c_out, s_out);
}

static inline void sincos2pif_vec(VEC x, VEC *c_out, VEC *s_out) {
#if defined(__SSE4_1__) || defined(__AVX__) || defined(__AVX512F__) || defined(__aarch64__)
    VEC k = {0};
    for (int i = 0; i < VEC_LEN; ++i) k.values[i] = rintf(x.values[i] * 4.0f);
    const VEC r = {.data = x.data - k.data * 0.25f};
    UVEC q = {0};
    for (int i = 0; i < VEC_LEN; ++i) q.values[i] = (uint32_t)(int32_t)k.values[i];
#else
    vecf_data f = x.data - __builtin_convertvector(__builtin_convertvector(x.data, veci_data), vecf_data);
    const veci_data neg = f < (vecf_data){};
    f = f - __builtin_convertvector(neg, vecf_data);
    const veci_data qi = __builtin_convertvector(f * 4.0f + 0.5f, veci_data);
    const UVEC q = {.data = (vecu_data)qi};
    const VEC r = {.data = f - __builtin_convertvector(qi, vecf_data) * 0.25f};
#endif

    sincos2pif_octant_vec(r, q, c_out, s_out);
}

static inline VEC sin2pif_vec(VEC x) {
    VEC c, s;
    sincos2pif_vec(x, &c, &s);
    return s;
}

static inline VEC cos2pif_vec(VEC x) {
    VEC c, s;
    sincos2pif_vec(x, &c, &s);
    return c;
}

#endif  // TRIG_H
