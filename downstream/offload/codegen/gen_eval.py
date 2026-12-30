"""Modular GLSL compute shader codegen for GPU GBLS, GBAW, and BLS (modes m3-m6).

Decomposes GPU evaluation into short, focused, -O0-compiled sub-shaders (mirroring
the FFT/NuFFT/AoV pipeline) with ZERO dynamically indexed local arrays so every
hot accumulator stays in hardware registers even under -O0 SPIR-V:

  Tier 1 (M <= 1024, shared-memory resident, WG=128):
    - eval_bls_smem_{df,d}_{vk11,vk13}        : log-spaced multi-width BLS
    - eval_bls_dense_smem_{df,d}_{vk11,vk13}  : dense all-width BLS
    - eval_gb_smem_{df,d}_{vk11,vk13}         : 4-pass circular boxcar GBLS/GBAW

  Tier 2 (M > 1024, L2-hot per-slot sub-shaders, WG=256):
    - eval_sort_global_{df,d}_{vk11,vk13}     : fast phase fold + stable 1-pass (<=8b) /
                                                2-pass LSD (>8b) IPT=4 WLMS sort +
                                                IPT=4 block-scanned centered Py (BLS)
    - eval_bls_scan_global_{df,d}_{vk11,vk13} : register-unrolled 8-width BLS scan +
                                                single-barrier batched 8-width reduction
    - eval_bls_dense_global_{df,d}_{vk11,vk13}: 2D smem-tiled dense BLS (TS=256 x TW=8) +
                                                single-barrier batched 8-width reduction
    - eval_gb_conv_global_{df,d}_{vk11,vk13}  : IPT=4 4-pass circular boxcar + fused OLS/GBAW

  Helpers:
    - eval_binsearch_step_{df,d}              : 12-step binsearch state machine (1 WG)
    - eval_peak_gather_topk                   : compact top-K VkEvalPeakOut readback

All eval_* shaders emit both Vulkan 1.3 (subgroupShuffleUp / subgroupInclusiveAdd(double))
and portable Vulkan 1.1 fallback variants, and compile with SPIR-V -O0 (preserving
NoContraction on every DF Fma op).
"""

from __future__ import annotations

from common_glsl import fmt_df, fmt_f32, glsl_df_math, glsl_header


def _glsl_common_twiddle_and_wlms() -> str:
    return """
bool f_is_finite(float v) { return (floatBitsToUint(v) & 0x7f800000u) != 0x7f800000u; }

uint float_to_desc_u32(float v) {
    if (!f_is_finite(v)) return 0xFFFFFFFFu;
    uint bits = floatBitsToUint(v);
    uint mask = ((bits & 0x80000000u) != 0u) ? 0xFFFFFFFFu : 0x80000000u;
    return ~(bits ^ mask);
}

void wlms_rank_8bit(uint digit, bool valid, out uint peer_rank, out uint peer_count, out bool is_first) {
    uvec4 match = subgroupBallot(valid);
    bool b0 = ((digit >> 0u) & 1u) != 0u; uvec4 q0 = subgroupBallot(b0); match &= b0 ? q0 : ~q0;
    bool b1 = ((digit >> 1u) & 1u) != 0u; uvec4 q1 = subgroupBallot(b1); match &= b1 ? q1 : ~q1;
    bool b2 = ((digit >> 2u) & 1u) != 0u; uvec4 q2 = subgroupBallot(b2); match &= b2 ? q2 : ~q2;
    bool b3 = ((digit >> 3u) & 1u) != 0u; uvec4 q3 = subgroupBallot(b3); match &= b3 ? q3 : ~q3;
    bool b4 = ((digit >> 4u) & 1u) != 0u; uvec4 q4 = subgroupBallot(b4); match &= b4 ? q4 : ~q4;
    bool b5 = ((digit >> 5u) & 1u) != 0u; uvec4 q5 = subgroupBallot(b5); match &= b5 ? q5 : ~q5;
    bool b6 = ((digit >> 6u) & 1u) != 0u; uvec4 q6 = subgroupBallot(b6); match &= b6 ? q6 : ~q6;
    bool b7 = ((digit >> 7u) & 1u) != 0u; uvec4 q7 = subgroupBallot(b7); match &= b7 ? q7 : ~q7;
    peer_rank  = subgroupBallotExclusiveBitCount(match);
    peer_count = subgroupBallotBitCount(match);
    is_first   = valid && (peer_rank == 0u);
}
"""


def _glsl_scan_256_helpers(wg128: bool = False) -> str:
    if wg128:
        return """
void scan_256_exclusive_wg128(uint tid, uint sg_id) {
    uint n_sg = gl_NumSubgroups;
    uint v0 = s_pool[1024u + tid];
    uint v1 = s_pool[1024u + tid + 128u];
    uint e0 = subgroupExclusiveAdd(v0);
    uint s0 = subgroupAdd(v0);
    if (subgroupElect()) s_sg_tot[sg_id] = s0;
    uint e1 = subgroupExclusiveAdd(v1);
    uint s1 = subgroupAdd(v1);
    if (subgroupElect()) s_sg_tot[sg_id + n_sg] = s1;
    barrier();
    if (sg_id == 0u) {
        uint lane = gl_SubgroupInvocationID;
        uint n_tot = 2u * n_sg;
        uint t = (lane < n_tot) ? s_sg_tot[lane] : 0u;
        uint te = subgroupExclusiveAdd(t);
        if (lane < n_tot) s_sg_tot[lane] = te;
    }
    barrier();
    s_pool[1024u + tid]        = e0 + s_sg_tot[sg_id];
    s_pool[1024u + tid + 128u] = e1 + s_sg_tot[sg_id + n_sg];
    barrier();
}
"""
    return """
void scan_256_exclusive(uint tid, uint sg_id) {
    uint val = (tid < 256u) ? s_scan[tid] : 0u;
    uint excl = subgroupExclusiveAdd(val);
    uint sg_sum = subgroupAdd(val);
    if (tid < 256u && subgroupElect()) {
        s_sg_tot[sg_id] = sg_sum;
    }
    barrier();
    if (sg_id == 0u) {
        uint n_active_sg = (256u + gl_SubgroupSize - 1u) / gl_SubgroupSize;
        uint lane = gl_SubgroupInvocationID;
        uint t = (lane < n_active_sg) ? s_sg_tot[lane] : 0u;
        uint t_excl = subgroupExclusiveAdd(t);
        if (lane < n_active_sg) s_sg_tot[lane] = t_excl;
    }
    barrier();
    if (tid < 256u) {
        s_scan[tid] = excl + s_sg_tot[sg_id];
    }
    barrier();
}
"""


def _glsl_real_ops(prec: str, include_shuffle: bool = True, include_transcendentals: bool = True) -> str:
    if prec == "df":
        ln2_df = fmt_df(0.693147180559945309417232121458176568)
        inv_ln2_df = fmt_df(1.442695040888963407359924681001892137)
        inv3_df = fmt_df(1.0 / 3.0)
        inv5_df = fmt_df(1.0 / 5.0)
        inv7_df = fmt_df(1.0 / 7.0)
        base = f"""
#define real_t df_t
real_t r_zero() {{ return vec2(0.0f, 0.0f); }}
real_t r_one()  {{ return vec2(1.0f, 0.0f); }}
real_t r_from_f(float x) {{ return vec2(x, 0.0f); }}
real_t r_from_pair(float hi, float lo) {{ return vec2(hi, lo); }}
real_t r_unpack_pair(uvec2 u) {{ return vec2(uintBitsToFloat(u.x), uintBitsToFloat(u.y)); }}
uvec2  r_pack_pair(real_t f) {{ return uvec2(floatBitsToUint(f.x), floatBitsToUint(f.y)); }}
float  r_to_f(real_t a) {{ return a.x; }}

real_t r_add(real_t a, real_t b) {{ return df_add(a, b); }}
real_t r_sub(real_t a, real_t b) {{ return df_sub(a, b); }}
real_t r_mul(real_t a, real_t b) {{ return df_mul(a, b); }}
real_t r_mul_f(real_t a, float b) {{ return df_mul_f(a, b); }}
real_t r_sqr(real_t a) {{ return df_sqr(a); }}
real_t r_div(real_t a, real_t b) {{ return df_div(a, b); }}
real_t r_div_fast(real_t a, real_t b) {{ return df_div_fast(a, b); }}
real_t r_rcp_fast(real_t b) {{ return df_rcp_fast(b); }}
real_t r_neg(real_t a) {{ return df_neg(a); }}
real_t r_abs(real_t a) {{ return df_abs(a); }}
real_t r_floor(real_t a) {{ return df_floor(a); }}

real_t r_add_f(real_t a, float b) {{
    float r, e;
    df_two_sum(a.x, b, r, e);
    precise float e1 = e + a.y;
    float oh, ol;
    df_two_sum_quick(r, e1, oh, ol);
    return vec2(oh, ol);
}}

real_t r_sub_f(real_t a, float b) {{
    float r, e;
    df_two_difference(a.x, b, r, e);
    precise float e1 = e + a.y;
    float oh, ol;
    df_two_sum_quick(r, e1, oh, ol);
    return vec2(oh, ol);
}}

float r_sub_to_f32(real_t a, real_t b) {{
    float r, e;
    df_two_difference(a.x, b.x, r, e);
    precise float e1 = e + a.y;
    precise float e2 = e1 - b.y;
    return r + e2;
}}

bool r_gt(real_t a, real_t b) {{ return (a.x > b.x) || (a.x == b.x && a.y > b.y); }}
bool r_lt(real_t a, real_t b) {{ return (a.x < b.x) || (a.x == b.x && a.y < b.y); }}
bool r_ge(real_t a, real_t b) {{ return !r_lt(a, b); }}
bool r_gt_zero(real_t a) {{ return (a.x > 0.0f) || (a.x == 0.0f && a.y > 0.0f); }}
bool r_is_finite(real_t a) {{ return f_is_finite(a.x) && f_is_finite(a.y); }}

{"real_t r_shuffle(real_t v, uint lane) { return vec2(subgroupShuffle(v.x, lane), subgroupShuffle(v.y, lane)); }" if include_shuffle else ""}

real_t r_grid_freq(real_t f0, real_t fstep, uint idx) {{
    float hi = float(idx & 0xFFFF0000u);
    float lo = float(idx & 0x0000FFFFu);
    return df_add(f0, df_add(df_mul_f(fstep, hi), df_mul_f(fstep, lo)));
}}

real_t r_peak_freq(real_t f0, real_t fstep, uvec2 meta) {{
    real_t base = r_grid_freq(f0, fstep, meta.x);
    float du = uintBitsToFloat(meta.y);
    return df_add(base, df_mul_f(fstep, du));
}}

/* Fast exact phase key: ph.x - floor(ph.x) is exact (Sterbenz), adding ph.y yields >=24-bit frac.
 * Guards against FP32 rounding of (1.0 - eps) -> 1.0 wrapping bin `mask` to 0. */
uint r_phase_key(real_t x, real_t freq, float scale, uint mask) {{
    df_t ph = df_mul(x, freq);
    float frac = (ph.x - floor(ph.x)) + ph.y;
    if (frac < 0.0f) {{
        frac += 1.0f;
        if (frac >= 1.0f) return mask;
    }} else if (frac >= 1.0f) {{
        frac -= 1.0f;
    }}
    return min(uint(frac * scale), mask);
}}
"""
        if not include_transcendentals:
            return base
        return (
            base
            + f"""
const df_t kLn2_df    = {ln2_df};
const df_t kInvLn2_df = {inv_ln2_df};
const df_t kInv3_df   = {inv3_df};
const df_t kInv5_df   = {inv5_df};
const df_t kInv7_df   = {inv7_df};

real_t r_log(real_t a) {{
    if (!(a.x > 0.0f)) return vec2(-1e30f, 0.0f);
    uint bits = floatBitsToUint(a.x);
    int e = int((bits >> 23u) & 0xFFu) - 127;
    float sc = uintBitsToFloat(uint(127 - e) << 23u);
    df_t m = df_scale_pow2(a, sc);
    if (m.x > 1.41421356f) {{ m = df_scale_pow2(m, 0.5f); e += 1; }}
    else if (m.x < 0.70710678f) {{ m = df_scale_pow2(m, 2.0f); e -= 1; }}
    df_t t = df_div(df_sub(m, vec2(1.0f, 0.0f)), df_add(m, vec2(1.0f, 0.0f)));
    df_t t2 = df_sqr(t);
    float p_hi = fma(t2.x, {fmt_f32(1.0 / 13.0)}, {fmt_f32(1.0 / 11.0)});
    p_hi = fma(p_hi, t2.x, {fmt_f32(1.0 / 9.0)});
    df_t p = df_add(df_mul_f(t2, p_hi), kInv7_df);
    p = df_add(df_mul(p, t2), kInv5_df);
    p = df_add(df_mul(p, t2), kInv3_df);
    p = df_add(df_mul(p, t2), vec2(1.0f, 0.0f));
    df_t ln_m = df_scale_pow2(df_mul(t, p), 2.0f);
    return df_add(df_mul_f(kLn2_df, float(e)), ln_m);
}}

real_t r_log1p(real_t x) {{
    if (abs(x.x) < 0.25f) {{
        df_t t = df_div(x, df_add(x, vec2(2.0f, 0.0f)));
        df_t t2 = df_sqr(t);
        float p_hi = fma(t2.x, {fmt_f32(1.0 / 13.0)}, {fmt_f32(1.0 / 11.0)});
        p_hi = fma(p_hi, t2.x, {fmt_f32(1.0 / 9.0)});
        df_t p = df_add(df_mul_f(t2, p_hi), kInv7_df);
        p = df_add(df_mul(p, t2), kInv5_df);
        p = df_add(df_mul(p, t2), kInv3_df);
        p = df_add(df_mul(p, t2), vec2(1.0f, 0.0f));
        return df_scale_pow2(df_mul(t, p), 2.0f);
    }}
    return r_log(df_add(vec2(1.0f, 0.0f), x));
}}

real_t r_clamp_gbls_scale(real_t scale, float range) {{
    if (range < 1.0f) return scale;
    if (!r_gt_zero(scale)) return r_zero();
    if (range == 1.0f) return r_one();
    float logrange = log2(range);
    float log2s = r_to_f(df_mul(r_log(scale), kInvLn2_df));
    float arg = log2s / logrange;
    float e2 = exp2(tanh(arg) * logrange);
    return r_from_f(e2);
}}
"""
        )
    else:
        base = (
            """
#define real_t double

real_t r_zero() { return 0.0lf; }
real_t r_one()  { return 1.0lf; }
real_t r_from_f(float x) { return double(x); }
real_t r_from_pair(float lo_bits_f, float hi_bits_f) {
    return packDouble2x32(uvec2(floatBitsToUint(lo_bits_f), floatBitsToUint(hi_bits_f)));
}
real_t r_unpack_pair(uvec2 u) { return packDouble2x32(u); }
uvec2  r_pack_pair(real_t f)  { return unpackDouble2x32(f); }
float  r_to_f(real_t a) { return float(a); }

real_t r_add(real_t a, real_t b) { return a + b; }
real_t r_sub(real_t a, real_t b) { return a - b; }
real_t r_mul(real_t a, real_t b) { return a * b; }
real_t r_mul_f(real_t a, float b) { return a * double(b); }
real_t r_sqr(real_t a) { return a * a; }
real_t r_div(real_t a, real_t b) { return a / b; }
real_t r_div_fast(real_t a, real_t b) { return a / b; }
real_t r_rcp_fast(real_t b) { return 1.0lf / b; }
real_t r_neg(real_t a) { return -a; }
real_t r_abs(real_t a) { return abs(a); }
real_t r_floor(real_t a) { return floor(a); }
real_t r_add_f(real_t a, float b) { return a + double(b); }
real_t r_sub_f(real_t a, float b) { return a - double(b); }
float  r_sub_to_f32(real_t a, real_t b) { return float(a - b); }

bool r_gt(real_t a, real_t b) { return a > b; }
bool r_lt(real_t a, real_t b) { return a < b; }
bool r_ge(real_t a, real_t b) { return a >= b; }
bool r_gt_zero(real_t a) { return a > 0.0lf; }
bool r_is_finite(real_t a) {
    uvec2 u = unpackDouble2x32(a);
    return (u.y & 0x7ff00000u) != 0x7ff00000u;
}
"""
            + (
                """
real_t r_shuffle(real_t v, uint lane) {
    uvec2 u = unpackDouble2x32(v);
    return packDouble2x32(uvec2(subgroupShuffle(u.x, lane), subgroupShuffle(u.y, lane)));
}
"""
                if include_shuffle
                else ""
            )
            + """
real_t r_grid_freq(real_t f0, real_t fstep, uint idx) {
    return f0 + double(idx) * fstep;
}

real_t r_peak_freq(real_t f0, real_t fstep, uvec2 meta) {
    return f0 + (double(meta.x) + double(uintBitsToFloat(meta.y))) * fstep;
}

uint r_phase_key(real_t x, real_t freq, float scale, uint mask) {
    double ph = x * freq;
    double frac = ph - floor(ph);
    return uint(frac * double(scale)) & mask;
}
"""
        )
        if not include_transcendentals:
            return base
        return (
            base
            + """
real_t r_log(real_t a) {
    if (!(a > 0.0lf)) return -1e300lf;
    uvec2 u = unpackDouble2x32(a);
    int e = int((u.y >> 20u) & 0x7FFu) - 1023;
    u.y = (u.y & 0x000FFFFFu) | (1023u << 20u);
    double m = packDouble2x32(u);
    if (m > 1.4142135623730951lf) { m *= 0.5lf; e += 1; }
    double t = (m - 1.0lf) / (m + 1.0lf);
    double t2 = t * t;
    double p = fma(t2, 1.0lf / 19.0lf, 1.0lf / 17.0lf);
    p = fma(p, t2, 1.0lf / 15.0lf);
    p = fma(p, t2, 1.0lf / 13.0lf);
    p = fma(p, t2, 1.0lf / 11.0lf);
    p = fma(p, t2, 1.0lf / 9.0lf);
    p = fma(p, t2, 1.0lf / 7.0lf);
    p = fma(p, t2, 1.0lf / 5.0lf);
    p = fma(p, t2, 1.0lf / 3.0lf);
    p = fma(p, t2, 1.0lf);
    return double(e) * 0.69314718055994530942lf + 2.0lf * t * p;
}

real_t r_log1p(real_t x) {
    if (abs(x) < 0.25lf) {
        double t = x / (x + 2.0lf);
        double t2 = t * t;
        double p = fma(t2, 1.0lf / 19.0lf, 1.0lf / 17.0lf);
        p = fma(p, t2, 1.0lf / 15.0lf);
        p = fma(p, t2, 1.0lf / 13.0lf);
        p = fma(p, t2, 1.0lf / 11.0lf);
        p = fma(p, t2, 1.0lf / 9.0lf);
        p = fma(p, t2, 1.0lf / 7.0lf);
        p = fma(p, t2, 1.0lf / 5.0lf);
        p = fma(p, t2, 1.0lf / 3.0lf);
        p = fma(p, t2, 1.0lf);
        return 2.0lf * t * p;
    }
    return r_log(1.0lf + x);
}

real_t r_clamp_gbls_scale(real_t scale, float range) {
    if (range < 1.0f) return scale;
    if (!(scale > 0.0lf)) return 0.0lf;
    if (range == 1.0f) return 1.0lf;
    double logrange = double(log2(range));
    double arg = (r_log(scale) * 1.44269504088896340736lf) / logrange;
    double th = double(tanh(float(arg)));
    return double(exp2(float(th * logrange)));
}
"""
        )


def _glsl_stat_helpers(prec: str, include_gb: bool = True) -> str:
    tiny_lit = "vec2(1e-30f, 0.0f)" if prec == "df" else "1e-30lf"
    stop_lit = "1e-7f" if prec == "df" else "1e-13f"
    f32_helper = """
float betacf_eval_f32(float aa, float bb, float xx) {
    const float kTiny = 1e-30f;
    float qab = aa + bb;
    float qap = aa + 1.0f;
    float qam = aa - 1.0f;
    float c = 1.0f;
    float d = 1.0f - (qab * xx) / qap;
    if (abs(d) < kTiny) d = kTiny;
    d = 1.0f / d;
    float h = d;
    for (int m = 1; m <= 200; ++m) {
        float fm = float(m);
        float fm2 = 2.0f * fm;
        float num_e = ((bb - fm) * fm * xx) / ((qam + fm2) * (aa + fm2));
        d = 1.0f + num_e * d;
        if (abs(d) < kTiny) d = kTiny;
        c = 1.0f + num_e / c;
        if (abs(c) < kTiny) c = kTiny;
        d = 1.0f / d;
        h *= d * c;

        float num_o = -((aa + fm) * (qab + fm) * xx) / ((aa + fm2) * (qap + fm2));
        d = 1.0f + num_o * d;
        if (abs(d) < kTiny) d = kTiny;
        c = 1.0f + num_o / c;
        if (abs(c) < kTiny) c = kTiny;
        d = 1.0f / d;
        float del = d * c;
        h *= del;
        if (abs(del - 1.0f) < 1e-6f) break;
    }
    return h;
}
""" if prec == "df" else ""
    fast_entry = """
    if (xx.x <= 0.998f) {
        return r_from_f(betacf_eval_f32(aa.x, bb.x, xx.x));
    }
""" if prec == "df" else ""
    core = f32_helper + f"""
real_t betacf_eval(real_t aa, real_t bb, real_t xx) {{
{fast_entry}
    const real_t kTiny = {tiny_lit};
    real_t qab = r_add(aa, bb);
    real_t qap = r_add_f(aa, 1.0f);
    real_t qam = r_sub_f(aa, 1.0f);
    real_t c = r_one();
    real_t d = r_sub(r_one(), r_div_fast(r_mul(qab, xx), qap));
    if (abs(r_to_f(d)) < 1e-30f) d = kTiny;
    d = r_rcp_fast(d);
    real_t h = d;
    for (int m = 1; m <= 200; ++m) {{
        float fm = float(m);
        float fm2 = 2.0f * fm;
        real_t num_e = r_div_fast(r_mul(r_mul_f(r_sub_f(bb, fm), fm), xx),
                                  r_mul(r_add_f(qam, fm2), r_add_f(aa, fm2)));
        d = r_add(r_one(), r_mul(num_e, d));
        if (abs(r_to_f(d)) < 1e-30f) d = kTiny;
        c = r_add(r_one(), r_div_fast(num_e, c));
        if (abs(r_to_f(c)) < 1e-30f) c = kTiny;
        d = r_rcp_fast(d);
        h = r_mul(h, r_mul(d, c));

        real_t num_o = r_neg(r_div_fast(r_mul(r_mul(r_add_f(aa, fm), r_add_f(qab, fm)), xx),
                                        r_mul(r_add_f(aa, fm2), r_add_f(qap, fm2))));
        d = r_add(r_one(), r_mul(num_o, d));
        if (abs(r_to_f(d)) < 1e-30f) d = kTiny;
        c = r_add(r_one(), r_div_fast(num_o, c));
        if (abs(r_to_f(c)) < 1e-30f) c = kTiny;
        d = r_rcp_fast(d);
        real_t del = r_mul(d, c);
        h = r_mul(h, del);
        if (abs(r_to_f(r_sub(del, r_one()))) < {stop_lit}) break;
    }}
    return h;
}}

float eval_lnfap_2_1(real_t R2, uint n, real_t ln_beta) {{
    if (n <= 2u || !r_gt_zero(R2) || !r_is_finite(R2)) return 0.0f;
    real_t one_m_eps = r_sub_f(r_one(), 1e-15f);
    if (r_gt(R2, one_m_eps)) R2 = one_m_eps;
    real_t x = r_sub(r_one(), R2);
    if (!r_gt_zero(x)) return 0.0f;

    float bf = 0.5f * float(n - 2u);
    real_t b = r_from_f(bf);
    real_t a = r_from_f(0.5f);
    float split_r2 = 1.5f / (bf + 2.5f);
    real_t log_x = r_log1p(r_neg(R2));
    real_t log_r2 = r_log(R2);

    if (r_to_f(R2) > split_r2) {{
        real_t cf = betacf_eval(b, a, x);
        real_t ln_Ix = r_sub(r_add(r_mul(b, log_x), r_mul_f(log_r2, 0.5f)),
                             r_add(r_log(b), ln_beta));
        ln_Ix = r_add(ln_Ix, r_log(cf));
        float res = r_to_f(r_neg(ln_Ix));
        return (f_is_finite(res) && res > 0.0f) ? res : 0.0f;
    }} else {{
        real_t cf = betacf_eval(a, b, R2);
        real_t ln_Ic = r_sub(r_add(r_mul_f(log_r2, 0.5f), r_mul(b, log_x)),
                             r_add(r_log(a), ln_beta));
        ln_Ic = r_add(ln_Ic, r_log(cf));
        float ic = exp(r_to_f(ln_Ic));
        if (ic >= 1.0f || !f_is_finite(ic)) return 0.0f;
        float res = -r_to_f(r_log1p(r_from_f(-ic)));
        return (f_is_finite(res) && res > 0.0f) ? res : 0.0f;
    }}
}}
"""
    if not include_gb:
        return core
    return (
        core
        + """
float eval_get_z(real_t R, uint n, real_t ln_beta) {
    if (n < 2u || !r_gt_zero(R) || !r_is_finite(R)) return 0.0f;
    real_t p = r_from_f(float(n) - 1.5f);
    real_t w = r_div(r_one(), r_add(r_one(), R));
    if (r_ge(w, r_one())) return 0.0f;
    if (!r_gt_zero(w)) return 0.0f;
    if (abs(r_to_f(r_sub_f(w, 0.5f))) < 1e-12f) return 0.69314718f;

    bool upper = r_gt(w, r_from_f(0.5f));
    real_t x = upper ? r_sub(r_one(), w) : w;
    real_t ln_front = r_sub(r_mul(p, r_add(r_log(x), r_log1p(r_neg(x)))),
                            r_add(r_log(p), ln_beta));
    real_t cf = betacf_eval(p, p, x);
    real_t ln_Ix = r_add(ln_front, r_log(cf));
    if (!upper) {
        float res = r_to_f(r_neg(ln_Ix));
        return (f_is_finite(res) && res > 0.0f) ? res : 0.0f;
    }
    float ix = exp(r_to_f(ln_Ix));
    if (ix >= 1.0f || !f_is_finite(ix)) return 0.0f;
    float res = -r_to_f(r_log1p(r_from_f(-ix)));
    return (f_is_finite(res) && res > 0.0f) ? res : 0.0f;
}

float eval_gbls_one_sided_nll(float two_sided_nll, bool positive_corr) {
    if (!f_is_finite(two_sided_nll) || two_sided_nll < 0.0f) two_sided_nll = 0.0f;
    if (positive_corr) {
        return two_sided_nll + 0.6931471805599453f;
    }
    float half_tail = 0.5f * exp(-two_sided_nll);
    if (half_tail >= 1.0f) return 0.0f;
    float val = -r_to_f(r_log1p(r_from_f(-half_tail)));
    return (val > 0.0f && f_is_finite(val)) ? val : 0.0f;
}
"""
    )


def _glsl_wg_real_scan_and_reduce(prec: str, modern_vk13: bool, need_real_scan: bool = True, need_f32_minmax: bool = True) -> str:
    parts: list[str] = []
    if need_real_scan:
        if modern_vk13 and prec == "d":
            parts.append("real_t sg_scan_inclusive_real(real_t v) { return subgroupInclusiveAdd(v); }")
        elif modern_vk13 and prec == "df":
            parts.append("""
real_t sg_scan_inclusive_real(real_t v) {
    uint lane = gl_SubgroupInvocationID;
    uint sg_sz = gl_SubgroupSize;
    real_t p;
    p = vec2(subgroupShuffleUp(v.x, 1u),  subgroupShuffleUp(v.y, 1u));  if (lane >= 1u)  v = r_add(v, p);
    p = vec2(subgroupShuffleUp(v.x, 2u),  subgroupShuffleUp(v.y, 2u));  if (lane >= 2u)  v = r_add(v, p);
    p = vec2(subgroupShuffleUp(v.x, 4u),  subgroupShuffleUp(v.y, 4u));  if (lane >= 4u)  v = r_add(v, p);
    p = vec2(subgroupShuffleUp(v.x, 8u),  subgroupShuffleUp(v.y, 8u));  if (lane >= 8u)  v = r_add(v, p);
    p = vec2(subgroupShuffleUp(v.x, 16u), subgroupShuffleUp(v.y, 16u)); if (lane >= 16u) v = r_add(v, p);
    if (sg_sz > 32u) {
        p = vec2(subgroupShuffleUp(v.x, 32u), subgroupShuffleUp(v.y, 32u)); if (lane >= 32u) v = r_add(v, p);
    }
    return v;
}
""")
        else:
            parts.append("""
real_t sg_scan_inclusive_real(real_t v) {
    uint lane = gl_SubgroupInvocationID;
    uint sg_sz = gl_SubgroupSize;
    real_t p;
    p = r_shuffle(v, (lane >= 1u)  ? (lane - 1u)  : 0u); if (lane >= 1u)  v = r_add(v, p);
    p = r_shuffle(v, (lane >= 2u)  ? (lane - 2u)  : 0u); if (lane >= 2u)  v = r_add(v, p);
    p = r_shuffle(v, (lane >= 4u)  ? (lane - 4u)  : 0u); if (lane >= 4u)  v = r_add(v, p);
    p = r_shuffle(v, (lane >= 8u)  ? (lane - 8u)  : 0u); if (lane >= 8u)  v = r_add(v, p);
    p = r_shuffle(v, (lane >= 16u) ? (lane - 16u) : 0u); if (lane >= 16u) v = r_add(v, p);
    if (sg_sz > 32u) {
        p = r_shuffle(v, (lane >= 32u) ? (lane - 32u) : 0u); if (lane >= 32u) v = r_add(v, p);
    }
    return v;
}
""")
        parts.append("""
/* Double-buffered 2-barrier scan helper: bank = 0 or 16 eliminates trailing barrier! */
void wg_scan_both_real_db(real_t v, uint sg_id, uint num_sg, real_t carry, uint bank_off,
                          out real_t out_excl, out real_t out_incl, out real_t next_carry) {
    real_t sv = sg_scan_inclusive_real(v);
    uint lane = gl_SubgroupInvocationID;
    uint sg_sz = gl_SubgroupSize;
    if (lane == sg_sz - 1u) s_red[bank_off + sg_id] = sv;
    barrier();
    if (sg_id == 0u) {
        real_t t = (lane < num_sg) ? s_red[bank_off + lane] : r_zero();
        real_t st = sg_scan_inclusive_real(t);
        if (lane < num_sg) s_red[bank_off + lane] = st;
    }
    barrier();
    real_t sg_prefix = (sg_id > 0u) ? s_red[bank_off + sg_id - 1u] : r_zero();
    next_carry = r_add(carry, s_red[bank_off + num_sg - 1u]);
    real_t base_c = r_add(carry, sg_prefix);
    out_incl = r_add(base_c, sv);
    out_excl = r_sub(out_incl, v);
}

real_t wg_scan_inclusive_real(real_t v, uint tid, uint sg_id, uint num_sg, real_t carry, out real_t next_carry) {
    real_t ex, inc;
    wg_scan_both_real_db(v, sg_id, num_sg, carry, 0u, ex, inc, next_carry);
    barrier();
    return inc;
}

real_t wg_reduce_sum_real(real_t v, uint tid, uint sg_id, uint num_sg) {
    real_t sv = sg_scan_inclusive_real(v);
    uint lane = gl_SubgroupInvocationID;
    uint sg_sz = gl_SubgroupSize;
    if (lane == sg_sz - 1u) s_red[sg_id] = sv;
    barrier();
    if (sg_id == 0u) {
        real_t t = (lane < num_sg) ? s_red[lane] : r_zero();
        real_t st = sg_scan_inclusive_real(t);
        if (lane == num_sg - 1u) s_red[0] = st;
    }
    barrier();
    real_t res = s_red[0];
    barrier();
    return res;
}
""")
    if need_f32_minmax:
        parts.append("""
float wg_reduce_max_f32(float v, uint tid, uint sg_id, uint num_sg) {
    float sm = subgroupMax(v);
    if (subgroupElect()) s_f_red[sg_id] = sm;
    barrier();
    if (sg_id == 0u) {
        uint lane = gl_SubgroupInvocationID;
        float t = (lane < num_sg) ? s_f_red[lane] : -1e30f;
        float m = subgroupMax(t);
        if (lane == 0u) s_f_red[0] = m;
    }
    barrier();
    float res = s_f_red[0];
    barrier();
    return res;
}

float wg_reduce_min_f32(float v, uint tid, uint sg_id, uint num_sg) {
    float sm = subgroupMin(v);
    if (subgroupElect()) s_f_red[sg_id] = sm;
    barrier();
    if (sg_id == 0u) {
        uint lane = gl_SubgroupInvocationID;
        float t = (lane < num_sg) ? s_f_red[lane] : 1e30f;
        float m = subgroupMin(t);
        if (lane == 0u) s_f_red[0] = m;
    }
    barrier();
    float res = s_f_red[0];
    barrier();
    return res;
}
""")
    return "\n".join(parts)


def _glsl_push_constants() -> str:
    return """
layout(push_constant) uniform PC {
    uint  M;
    uint  count;
    uint  grid_base;
    uint  batch_off;
    uint  sort_bits;
    uint  flags;
    uint  param_a;
    uint  param_b;
    uint  slot_stride_k;
    uint  slot_stride_p;
    uint  bs_step;
    float gb_clamp;
    float f0_a;
    float f0_b;
    float fstep_a;
    float fstep_b;
    float df_a;
    float df_b;
    float c0_a;
    float c0_b;
    float c1_a;
    float c1_b;
    float lnbeta_a;
    float lnbeta_b;
    float total_y_a;
    float total_y_b;
} pc;
"""


# =============================================================================
# TIER 1: Shared-Memory Resident Shaders (M <= 1024, WG=128)
# =============================================================================


def _glsl_smem_bindings() -> str:
    return """
layout(std430, binding = 0) readonly  buffer XBuf       { real_t d_x[]; };
layout(std430, binding = 1) readonly  buffer YBuf       { float  d_y[]; };
layout(std430, binding = 2) readonly  buffer WidthBuf   { uint   d_widths[]; };
layout(std430, binding = 3) readonly  buffer PeakInBuf  { uvec2  d_peak_meta[]; };
layout(std430, binding = 4) readonly  buffer PeakHdrBuf { uint   d_peak_hdr[]; };
layout(std430, binding = 5) writeonly buffer OutGridBuf { float  d_power[]; };
layout(std430, binding = 6) writeonly buffer OutKeyBuf  { uint   d_eval_keys[]; };
layout(std430, binding = 7) writeonly buffer OutValBuf  { uint   d_eval_vals[]; };
layout(std430, binding = 8) writeonly buffer OutResBuf  { uvec4  d_eval_res[]; };
"""


def _glsl_smem_peak_driver(eval_call_expr: str, rank_by_likelihood: bool) -> str:
    rank_expr = "ev_p" if rank_by_likelihood else "ev_stat"
    nll_in_search = "true" if rank_by_likelihood else "false"
    need_final_nll = "false" if rank_by_likelihood else "true"
    return f"""
void main() {{
    uint tid = gl_LocalInvocationID.x;
    uint exec_mode = (pc.flags >> 4u) & 3u;
    bool need_amp_base = ((pc.flags & 4u) != 0u) || (exec_mode != 0u);

    uint total_jobs = pc.count;
    if (exec_mode != 0u) {{
        uint pcnt = d_peak_hdr[0];
        uint ovf  = d_peak_hdr[1];
        if (ovf != 0u || pcnt == 0u) return;
        total_jobs = min(pcnt, pc.count);
    }}

    real_t f0    = r_from_pair(pc.f0_a, pc.f0_b);
    real_t fstep = r_from_pair(pc.fstep_a, pc.fstep_b);
    real_t df_in = r_from_pair(pc.df_a, pc.df_b);

    uint wg_id = gl_WorkGroupID.x;
    uint num_wgs = gl_NumWorkGroups.x;
    uint max_steps = (exec_mode == 2u) ? ({'25u' if rank_by_likelihood else '26u'}) : 1u;

    for (uint job = wg_id; job < total_jobs; job += num_wgs) {{
        real_t best_freq = (exec_mode == 0u)
                               ? r_grid_freq(f0, fstep, pc.grid_base + job)
                               : r_peak_freq(f0, fstep, d_peak_meta[job]);
        real_t step_sz = df_in;
        float best_p = 0.0f, best_stat = 0.0f, best_amp = 0.0f, best_width = 0.0f;
        float best_rank = -1e30f;
        bool best_ok = false;

        for (uint st = 0u; st < max_steps; ++st) {{
            real_t cur_freq = best_freq;
            bool cur_need_amp = (exec_mode == 2u) ? true : need_amp_base;
            bool cur_need_nll = true;
            bool do_eval = true;

            if (st > 0u) {{
                if (st <= 24u) {{
                    uint side = (st - 1u) & 1u;
                    if (side == 0u) {{
                        step_sz = r_mul_f(step_sz, 0.5f);
                        cur_freq = r_sub(best_freq, step_sz);
                    }} else {{
                        cur_freq = r_add(best_freq, step_sz);
                    }}
                    cur_need_nll = {nll_in_search};
                    do_eval = r_gt_zero(cur_freq);
                }} else {{
                    cur_freq = best_freq;
                    cur_need_nll = true;
                    do_eval = best_ok && {need_final_nll};
                }}
            }}

            if (do_eval) {{
                float ev_p, ev_stat, ev_amp, ev_width;
                bool ev_ok;
                {eval_call_expr}(cur_freq, cur_need_amp, cur_need_nll, ev_p, ev_stat, ev_amp, ev_width, ev_ok);
                if (st == 0u) {{
                    best_ok    = ev_ok;
                    best_p     = ev_ok ? ev_p : 0.0f;
                    best_stat  = ev_ok ? ev_stat : 0.0f;
                    best_amp   = ev_ok ? ev_amp : 0.0f;
                    best_width = ev_ok ? ev_width : 0.0f;
                    best_rank  = ev_ok ? {rank_expr} : -1e30f;
                }} else if (st <= 24u) {{
                    float crk = {rank_expr};
                    if (ev_ok && f_is_finite(crk) && crk > best_rank) {{
                        best_rank  = crk;
                        best_freq  = cur_freq;
                        best_p     = ev_p;
                        best_stat  = ev_stat;
                        best_amp   = ev_amp;
                        best_width = ev_width;
                        best_ok    = true;
                    }}
                }} else if (ev_ok) {{
                    best_p     = ev_p;
                    best_stat  = ev_stat;
                    best_amp   = ev_amp;
                    best_width = ev_width;
                }}
            }}
        }}

        if (tid == 0u) {{
            if (exec_mode == 0u) {{
                d_power[pc.batch_off + job] = (best_ok && f_is_finite(best_p)) ? best_p : 0.0f;
            }} else {{
                d_eval_keys[job] = best_ok ? float_to_desc_u32(best_rank) : 0xFFFFFFFFu;
                d_eval_vals[job] = job;
                uvec2 fq = r_pack_pair(best_freq);
                d_eval_res[job * 2u + 0u] = uvec4(fq.x, fq.y, floatBitsToUint(best_ok ? best_p : 0.0f), floatBitsToUint(best_ok ? best_stat : 0.0f));
                d_eval_res[job * 2u + 1u] = uvec4(floatBitsToUint(best_ok ? best_amp : 0.0f), floatBitsToUint(best_ok ? best_width : 0.0f), best_ok ? 1u : 0u, 0u);
            }}
        }}
        barrier();
    }}
}}
"""


def _glsl_smem_pool_accessors(prec: str) -> str:
    if prec == "df":
        return """
real_t s_pool_get_real(uint idx) {
    uint base = idx * 2u;
    return vec2(uintBitsToFloat(s_pool[base]), uintBitsToFloat(s_pool[base + 1u]));
}
void s_pool_set_real(uint idx, real_t v) {
    uint base = idx * 2u;
    s_pool[base]      = floatBitsToUint(v.x);
    s_pool[base + 1u] = floatBitsToUint(v.y);
}
"""
    return """
real_t s_pool_get_real(uint idx) {
    uint base = idx * 2u;
    return packDouble2x32(uvec2(s_pool[base], s_pool[base + 1u]));
}
void s_pool_set_real(uint idx, real_t v) {
    uint base = idx * 2u;
    uvec2 u = unpackDouble2x32(v);
    s_pool[base]      = u.x;
    s_pool[base + 1u] = u.y;
}
"""


def _gen_smem_sort_fn() -> str:
    return """
void smem_fold_and_sort_y(real_t freq, uint M, uint sort_bits) {
    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    uint lane = gl_SubgroupInvocationID;
    uint sg_sz = gl_SubgroupSize;
    uint sg_base = sg_id * (sg_sz * 8u);

    float scale = float(1u << sort_bits);
    uint mask = (1u << sort_bits) - 1u;

    uint keys[8];
    uint ybits[8];
    for (uint r = 0u; r < 8u; ++r) {
        uint idx = sg_base + r * sg_sz + lane;
        if (idx < M) {
            keys[r]  = r_phase_key(d_x[idx], freq, scale, mask);
            ybits[r] = floatBitsToUint(d_y[idx]);
        } else {
            keys[r]  = 0xFFFFFFFFu;
            ybits[r] = 0u;
        }
    }

    uint npasses = (sort_bits <= 8u) ? 1u : 2u;
    uint shift0  = 0u;
    uint mask0   = (sort_bits <= 8u) ? mask : ((sort_bits == 16u) ? 0xFFu : ((1u << (sort_bits - 8u)) - 1u));
    uint shift1  = (sort_bits == 16u) ? 8u : (sort_bits - 8u);

    for (uint pass = 0u; pass < npasses; ++pass) {
        uint sh = (pass == 0u) ? shift0 : shift1;
        uint dm = (pass == 0u) ? mask0 : 0xFFu;

        for (uint h = tid; h < num_sg * 256u; h += 128u) s_pool[h] = 0u;
        barrier();

        uint ranks[8];
        for (uint r = 0u; r < 8u; ++r) {
            uint idx = sg_base + r * sg_sz + lane;
            bool valid = (idx < M);
            uint d = valid ? ((keys[r] >> sh) & dm) : 0u;
            uint pr, pc_cnt;
            bool first;
            wlms_rank_8bit(d, valid, pr, pc_cnt, first);
            uint base_w = s_pool[sg_id * 256u + d];
            subgroupBarrier();
            ranks[r] = base_w + pr;
            if (first) s_pool[sg_id * 256u + d] = base_w + pc_cnt;
            subgroupMemoryBarrierShared();
            subgroupBarrier();
        }
        barrier();

        for (uint b = tid; b < 256u; b += 128u) {
            uint sum = 0u;
            for (uint w = 0u; w < num_sg; ++w) {
                uint c = s_pool[w * 256u + b];
                s_pool[w * 256u + b] = sum;
                sum += c;
            }
            s_pool[1024u + b] = sum;
        }
        barrier();

        scan_256_exclusive_wg128(tid, sg_id);

        uint dsts[8];
        for (uint r = 0u; r < 8u; ++r) {
            uint idx = sg_base + r * sg_sz + lane;
            if (idx < M) {
                uint d = (keys[r] >> sh) & dm;
                dsts[r] = s_pool[1024u + d] + s_pool[sg_id * 256u + d] + ranks[r];
                s_y[dsts[r]] = uintBitsToFloat(ybits[r]);
            }
        }
        barrier();
        if (pass + 1u < npasses) {
            for (uint r = 0u; r < 8u; ++r) {
                uint idx = sg_base + r * sg_sz + lane;
                if (idx < M) ybits[r] = floatBitsToUint(s_y[idx]);
            }
            barrier();
            for (uint r = 0u; r < 8u; ++r) {
                uint idx = sg_base + r * sg_sz + lane;
                if (idx < M) s_y[dsts[r]] = uintBitsToFloat(keys[r]);
            }
            barrier();
            for (uint r = 0u; r < 8u; ++r) {
                uint idx = sg_base + r * sg_sz + lane;
                if (idx < M) keys[r] = floatBitsToUint(s_y[idx]);
            }
            barrier();
        }
    }
}
"""


def _gen_bls_smem_shader(prec: str, modern_vk13: bool, dense: bool) -> str:
    hdr = glsl_header(
        prec,
        subgroups=True,
        subgroup_shuffle=not modern_vk13,
        subgroup_shuffle_relative=modern_vk13 and prec == "df",
        subgroup_arith=True,
        subgroup_ballot=True,
    )
    df_block = glsl_df_math() if prec == "df" else ""
    if not dense:
        scan_body = """
    uint nw = pc.param_a;
    for (uint wb = 0u; wb < nw; wb += 8u) {
        uint K = min(8u, nw - wb);
        uint w0 = d_widths[wb + 0u];
        uint w1 = (K > 1u) ? d_widths[wb + 1u] : w0;
        uint w2 = (K > 2u) ? d_widths[wb + 2u] : w0;
        uint w3 = (K > 3u) ? d_widths[wb + 3u] : w0;
        uint w4 = (K > 4u) ? d_widths[wb + 4u] : w0;
        uint w5 = (K > 5u) ? d_widths[wb + 5u] : w0;
        uint w6 = (K > 6u) ? d_widths[wb + 6u] : w0;
        uint w7 = (K > 7u) ? d_widths[wb + 7u] : w0;
        float m0 = -1.0f, m1 = -1.0f, m2 = -1.0f, m3 = -1.0f;
        float m4 = -1.0f, m5 = -1.0f, m6 = -1.0f, m7 = -1.0f;
        for (uint s = tid; s < M; s += 128u) {
            real_t lo = s_pool_get_real(s);
            uint j0 = s + w0; m0 = max(m0, abs(r_sub_to_f32((j0 <= M) ? s_pool_get_real(j0) : r_add(s_pool_get_real(j0 - M), py_total), lo)));
            uint j1 = s + w1; m1 = max(m1, abs(r_sub_to_f32((j1 <= M) ? s_pool_get_real(j1) : r_add(s_pool_get_real(j1 - M), py_total), lo)));
            uint j2 = s + w2; m2 = max(m2, abs(r_sub_to_f32((j2 <= M) ? s_pool_get_real(j2) : r_add(s_pool_get_real(j2 - M), py_total), lo)));
            uint j3 = s + w3; m3 = max(m3, abs(r_sub_to_f32((j3 <= M) ? s_pool_get_real(j3) : r_add(s_pool_get_real(j3 - M), py_total), lo)));
            if (K > 4u) {
                uint j4 = s + w4; m4 = max(m4, abs(r_sub_to_f32((j4 <= M) ? s_pool_get_real(j4) : r_add(s_pool_get_real(j4 - M), py_total), lo)));
                uint j5 = s + w5; m5 = max(m5, abs(r_sub_to_f32((j5 <= M) ? s_pool_get_real(j5) : r_add(s_pool_get_real(j5 - M), py_total), lo)));
                uint j6 = s + w6; m6 = max(m6, abs(r_sub_to_f32((j6 <= M) ? s_pool_get_real(j6) : r_add(s_pool_get_real(j6 - M), py_total), lo)));
                uint j7 = s + w7; m7 = max(m7, abs(r_sub_to_f32((j7 <= M) ? s_pool_get_real(j7) : r_add(s_pool_get_real(j7 - M), py_total), lo)));
            }
        }
        float r0 = subgroupMax(m0), r1 = subgroupMax(m1), r2 = subgroupMax(m2), r3 = subgroupMax(m3);
        float r4 = subgroupMax(m4), r5 = subgroupMax(m5), r6 = subgroupMax(m6), r7 = subgroupMax(m7);
        if (subgroupElect()) {
            s_w_red[sg_id * 8u + 0u] = r0; s_w_red[sg_id * 8u + 1u] = r1;
            s_w_red[sg_id * 8u + 2u] = r2; s_w_red[sg_id * 8u + 3u] = r3;
            s_w_red[sg_id * 8u + 4u] = r4; s_w_red[sg_id * 8u + 5u] = r5;
            s_w_red[sg_id * 8u + 6u] = r6; s_w_red[sg_id * 8u + 7u] = r7;
        }
        barrier();
        if (tid == 0u) {
            for (uint k = 0u; k < K; ++k) {
                float md = s_w_red[k];
                for (uint g = 1u; g < num_sg; ++g) md = max(md, s_w_red[g * 8u + k]);
                uint W = d_widths[wb + k];
                float denom = float(W) * float(M - W);
                if (denom > 0.0f && md >= 0.0f) {
                    float sc = (md * md) * (float(M) / denom);
                    if (f_is_finite(sc) && sc > best_score) {
                        best_score = sc; best_dev = md; best_w = W;
                    }
                }
            }
        }
        barrier();
    }
"""
    else:
        scan_body = """
    uint w_min = pc.param_a;
    uint w_max = pc.param_b;
    for (uint w0 = w_min; w0 <= w_max; w0 += 8u) {
        uint tw = min(8u, (w_max - w0) + 1u);
        float m0 = -1.0f, m1 = -1.0f, m2 = -1.0f, m3 = -1.0f;
        float m4 = -1.0f, m5 = -1.0f, m6 = -1.0f, m7 = -1.0f;
        for (uint s = tid; s < M; s += 128u) {
            real_t lo = s_pool_get_real(s);
            uint j0 = s + w0 + 0u; m0 = max(m0, abs(r_sub_to_f32((j0 <= M) ? s_pool_get_real(j0) : r_add(s_pool_get_real(j0 - M), py_total), lo)));
            if (tw > 1u) { uint j1 = s + w0 + 1u; m1 = max(m1, abs(r_sub_to_f32((j1 <= M) ? s_pool_get_real(j1) : r_add(s_pool_get_real(j1 - M), py_total), lo))); }
            if (tw > 2u) { uint j2 = s + w0 + 2u; m2 = max(m2, abs(r_sub_to_f32((j2 <= M) ? s_pool_get_real(j2) : r_add(s_pool_get_real(j2 - M), py_total), lo))); }
            if (tw > 3u) { uint j3 = s + w0 + 3u; m3 = max(m3, abs(r_sub_to_f32((j3 <= M) ? s_pool_get_real(j3) : r_add(s_pool_get_real(j3 - M), py_total), lo))); }
            if (tw > 4u) { uint j4 = s + w0 + 4u; m4 = max(m4, abs(r_sub_to_f32((j4 <= M) ? s_pool_get_real(j4) : r_add(s_pool_get_real(j4 - M), py_total), lo))); }
            if (tw > 5u) { uint j5 = s + w0 + 5u; m5 = max(m5, abs(r_sub_to_f32((j5 <= M) ? s_pool_get_real(j5) : r_add(s_pool_get_real(j5 - M), py_total), lo))); }
            if (tw > 6u) { uint j6 = s + w0 + 6u; m6 = max(m6, abs(r_sub_to_f32((j6 <= M) ? s_pool_get_real(j6) : r_add(s_pool_get_real(j6 - M), py_total), lo))); }
            if (tw > 7u) { uint j7 = s + w0 + 7u; m7 = max(m7, abs(r_sub_to_f32((j7 <= M) ? s_pool_get_real(j7) : r_add(s_pool_get_real(j7 - M), py_total), lo))); }
        }
        float r0 = subgroupMax(m0), r1 = subgroupMax(m1), r2 = subgroupMax(m2), r3 = subgroupMax(m3);
        float r4 = subgroupMax(m4), r5 = subgroupMax(m5), r6 = subgroupMax(m6), r7 = subgroupMax(m7);
        if (subgroupElect()) {
            s_w_red[sg_id * 8u + 0u] = r0; s_w_red[sg_id * 8u + 1u] = r1;
            s_w_red[sg_id * 8u + 2u] = r2; s_w_red[sg_id * 8u + 3u] = r3;
            s_w_red[sg_id * 8u + 4u] = r4; s_w_red[sg_id * 8u + 5u] = r5;
            s_w_red[sg_id * 8u + 6u] = r6; s_w_red[sg_id * 8u + 7u] = r7;
        }
        barrier();
        if (tid == 0u) {
            for (uint k = 0u; k < tw; ++k) {
                float md = s_w_red[k];
                for (uint g = 1u; g < num_sg; ++g) md = max(md, s_w_red[g * 8u + k]);
                uint W = w0 + k;
                float denom = float(W) * float(M - W);
                if (denom > 0.0f && md >= 0.0f) {
                    float sc = (md * md) * (float(M) / denom);
                    if (f_is_finite(sc) && sc > best_score) {
                        best_score = sc; best_dev = md; best_w = W;
                    }
                }
            }
        }
        barrier();
    }
"""
    return (
        hdr
        + """
layout(constant_id = 0) const uint WG_SIZE = 128u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;
"""
        + df_block
        + _glsl_common_twiddle_and_wlms()
        + _glsl_real_ops(prec, include_shuffle=not modern_vk13)
        + _glsl_stat_helpers(prec, include_gb=False)
        + _glsl_push_constants()
        + _glsl_smem_bindings()
        + """
shared uint   s_pool[2050u];
shared uint   s_sg_tot[16u];
shared float  s_y[1024u];
shared real_t s_red[32u];
shared float  s_f_red[16u];
shared float  s_w_red[4u * 8u];
shared uint   s_flag;
"""
        + _glsl_smem_pool_accessors(prec)
        + _glsl_scan_256_helpers(wg128=True)
        + _glsl_wg_real_scan_and_reduce(prec, modern_vk13, need_real_scan=True, need_f32_minmax=False)
        + _gen_smem_sort_fn()
        + """
void eval_bls_one(real_t freq, bool need_amp, bool need_nll,
                  out float out_p, out float out_r2, out float out_amp, out float out_width, out bool out_ok) {
    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    uint M = pc.M;

    smem_fold_and_sort_y(freq, M, pc.sort_bits);

    real_t mean_y = r_from_pair(pc.c0_a, pc.c0_b);
    uint i0 = tid * 8u;
    real_t a0 = (i0 + 0u < M) ? r_sub(r_from_f(s_y[i0 + 0u]), mean_y) : r_zero();
    real_t a1 = (i0 + 1u < M) ? r_add(a0, r_sub(r_from_f(s_y[i0 + 1u]), mean_y)) : a0;
    real_t a2 = (i0 + 2u < M) ? r_add(a1, r_sub(r_from_f(s_y[i0 + 2u]), mean_y)) : a1;
    real_t a3 = (i0 + 3u < M) ? r_add(a2, r_sub(r_from_f(s_y[i0 + 3u]), mean_y)) : a2;
    real_t a4 = (i0 + 4u < M) ? r_add(a3, r_sub(r_from_f(s_y[i0 + 4u]), mean_y)) : a3;
    real_t a5 = (i0 + 5u < M) ? r_add(a4, r_sub(r_from_f(s_y[i0 + 5u]), mean_y)) : a4;
    real_t a6 = (i0 + 6u < M) ? r_add(a5, r_sub(r_from_f(s_y[i0 + 6u]), mean_y)) : a5;
    real_t a7 = (i0 + 7u < M) ? r_add(a6, r_sub(r_from_f(s_y[i0 + 7u]), mean_y)) : a6;
    real_t pfx, inc, nc;
    wg_scan_both_real_db(a7, sg_id, num_sg, r_zero(), 0u, pfx, inc, nc);
    if (tid == 0u) s_pool_set_real(0u, r_zero());
    if (i0 + 0u < M) s_pool_set_real(i0 + 1u, r_add(pfx, a0));
    if (i0 + 1u < M) s_pool_set_real(i0 + 2u, r_add(pfx, a1));
    if (i0 + 2u < M) s_pool_set_real(i0 + 3u, r_add(pfx, a2));
    if (i0 + 3u < M) s_pool_set_real(i0 + 4u, r_add(pfx, a3));
    if (i0 + 4u < M) s_pool_set_real(i0 + 5u, r_add(pfx, a4));
    if (i0 + 5u < M) s_pool_set_real(i0 + 6u, r_add(pfx, a5));
    if (i0 + 6u < M) s_pool_set_real(i0 + 7u, r_add(pfx, a6));
    if (i0 + 7u < M) s_pool_set_real(i0 + 8u, inc);
    barrier();
    real_t py_total = s_pool_get_real(M);

    float best_score = -1.0f;
    float best_dev   = -1.0f;
    uint  best_w     = 0u;
"""
        + scan_body
        + """
    if (tid == 0u) {
        s_sg_tot[0] = best_w;
        s_f_red[0]  = best_dev;
        s_f_red[1]  = best_score;
    }
    barrier();
    best_w = s_sg_tot[0];
    best_dev = s_f_red[0];
    best_score = s_f_red[1];
    barrier();

    if (best_w == 0u || !(best_score >= 0.0f)) {
        out_p = 0.0f; out_r2 = 0.0f; out_amp = 0.0f; out_width = 0.0f; out_ok = false;
        return;
    }

    float signed_dev = best_dev;
    if (need_amp && tid == 0u) {
        float m_exact = -1.0f;
        float sgn_ex = 0.0f;
        for (uint s = 0u; s < M; ++s) {
            uint j = s + best_w;
            real_t hi = (j <= M) ? s_pool_get_real(j) : r_add(s_pool_get_real(j - M), py_total);
            float d = r_sub_to_f32(hi, s_pool_get_real(s));
            if (abs(d) > m_exact) { m_exact = abs(d); sgn_ex = d; }
        }
        signed_dev = sgn_ex;
        best_dev = m_exact;
    }

    if (tid == 0u) {
        real_t ref_sse = r_from_pair(pc.c1_a, pc.c1_b);
        real_t md_r = r_from_f(best_dev);
        real_t denom = r_mul_f(r_from_f(float(best_w)), float(M - best_w));
        real_t explained = r_mul(r_sqr(md_r), r_div(r_from_f(float(M)), denom));
        real_t r2_r = r_div(explained, ref_sse);
        if (!r_gt_zero(r2_r)) r2_r = r_zero();
        real_t cap = r_sub_f(r_one(), 1e-15f);
        if (r_gt(r2_r, cap)) r2_r = cap;

        float nll = need_nll ? eval_lnfap_2_1(r2_r, M, r_from_pair(pc.lnbeta_a, pc.lnbeta_b)) : r_to_f(r2_r);
        float amp_v = 0.0f;
        if (need_amp) {
            real_t total_y = r_from_pair(pc.total_y_a, pc.total_y_b);
            real_t in_y = r_add(r_from_f(signed_dev), r_mul_f(mean_y, float(best_w)));
            real_t in_lvl = r_div(in_y, r_from_f(float(best_w)));
            real_t out_lvl = r_div(r_sub(total_y, in_y), r_from_f(float(M - best_w)));
            amp_v = abs(r_to_f(r_sub(in_lvl, out_lvl)));
        }
        bool ok = f_is_finite(nll) && nll > 0.0f;
        s_f_red[0] = ok ? nll : 0.0f;
        s_f_red[1] = ok ? r_to_f(r2_r) : 0.0f;
        s_f_red[2] = ok ? amp_v : 0.0f;
        s_f_red[3] = ok ? (float(best_w) / float(M)) : 0.0f;
        s_flag     = ok ? 1u : 0u;
    }
    barrier();
    out_p     = s_f_red[0];
    out_r2    = s_f_red[1];
    out_amp   = s_f_red[2];
    out_width = s_f_red[3];
    out_ok    = (s_flag != 0u);
    barrier();
}
"""
        + _glsl_smem_peak_driver("eval_bls_one", rank_by_likelihood=True)
    )


def _glsl_gb_reduce_to_t0() -> str:
    return """
    uint lane = gl_SubgroupInvocationID;
    uint last_lane = gl_SubgroupSize - 1u;
    if (do_ols) {
        real_t s_sxx = sg_scan_inclusive_real(loc_Sxx);
        real_t s_sxy = sg_scan_inclusive_real(loc_Sxy);
        if (lane == last_lane) {
            s_red[sg_id * 4u + 0u] = s_sxx;
            s_red[sg_id * 4u + 1u] = s_sxy;
        }
    }
    if (is_gbaw) {
        real_t s_res = sg_scan_inclusive_real(loc_res);
        real_t s_ref = sg_scan_inclusive_real(loc_ref);
        if (lane == last_lane) {
            s_red[sg_id * 4u + 2u] = s_res;
            s_red[sg_id * 4u + 3u] = s_ref;
        }
    }
    if (need_amp) {
        float s_mn = subgroupMin(loc_min);
        float s_mx = subgroupMax(loc_max);
        if (subgroupElect()) {
            s_f_red[sg_id * 2u + 0u] = s_mn;
            s_f_red[sg_id * 2u + 1u] = s_mx;
        }
    }
    barrier();

    real_t tot_Sxx = r_zero(), tot_Sxy = r_zero();
    real_t tot_res = r_zero(), tot_ref = r_zero();
    real_t tot_Syy = r_from_pair(pc.total_y_a, pc.total_y_b);
    float  g_min_m = 1e30f, g_max_m = -1e30f;
    if (tid == 0u) {
        for (uint g = 0u; g < num_sg; ++g) {
            if (do_ols) {
                tot_Sxx = r_add(tot_Sxx, s_red[g * 4u + 0u]);
                tot_Sxy = r_add(tot_Sxy, s_red[g * 4u + 1u]);
            }
            if (is_gbaw) {
                tot_res = r_add(tot_res, s_red[g * 4u + 2u]);
                tot_ref = r_add(tot_ref, s_red[g * 4u + 3u]);
            }
            if (need_amp) {
                g_min_m = min(g_min_m, s_f_red[g * 2u + 0u]);
                g_max_m = max(g_max_m, s_f_red[g * 2u + 1u]);
            }
        }
    }
"""


def _glsl_gb_finalize_thread0() -> str:
    return """
    if (tid == 0u) {
        bool is_gbaw = (pc.flags & 1u) != 0u;
        real_t ln_beta = r_from_pair(pc.lnbeta_a, pc.lnbeta_b);
        float stat_v = 0.0f;
        float nll_v  = 0.0f;
        float amp_v  = 0.0f;
        bool ok = false;

        if (is_gbaw) {
            if (r_gt_zero(tot_res) && r_is_finite(tot_ref) && r_is_finite(tot_res)) {
                real_t T_r = r_div(tot_ref, tot_res);
                stat_v = r_to_f(T_r);
                nll_v  = need_nll ? eval_get_z(T_r, M, ln_beta) : stat_v;
                if (need_amp && r_gt_zero(tot_Sxx) && r_gt_zero(tot_Syy)) {
                    real_t sc = r_clamp_gbls_scale(r_div(tot_Sxy, tot_Sxx), pc.gb_clamp);
                    amp_v = abs(r_to_f(sc)) * (g_max_m - g_min_m);
                }
                ok = f_is_finite(stat_v) && f_is_finite(nll_v);
            }
        } else {
            real_t scale = r_zero();
            real_t R2 = r_zero();
            if (r_gt_zero(tot_Sxx) && r_gt_zero(tot_Syy)) {
                real_t raw_scale = r_div(tot_Sxy, tot_Sxx);
                scale = r_clamp_gbls_scale(raw_scale, pc.gb_clamp);
                real_t num = r_sub(r_mul_f(r_mul(scale, tot_Sxy), 2.0f), r_mul(r_sqr(scale), tot_Sxx));
                R2 = r_div(num, tot_Syy);
                if (!r_gt_zero(R2)) R2 = r_zero();
                real_t cap = r_sub_f(r_one(), 1e-15f);
                if (r_gt(R2, cap)) R2 = cap;

                if (need_nll) {
                    if (pc.gb_clamp >= 1.0f) {
                        if (M > 2u) {
                            if (r_gt_zero(raw_scale)) {
                                nll_v = eval_gbls_one_sided_nll(eval_lnfap_2_1(R2, M, ln_beta), true);
                            } else {
                                real_t neg_r2 = r_div(r_mul(raw_scale, tot_Sxy), tot_Syy);
                                if (!r_gt_zero(neg_r2)) neg_r2 = r_zero();
                                if (r_gt(neg_r2, cap)) neg_r2 = cap;
                                nll_v = eval_gbls_one_sided_nll(eval_lnfap_2_1(neg_r2, M, ln_beta), false);
                            }
                        }
                    } else {
                        nll_v = eval_lnfap_2_1(R2, M, ln_beta);
                    }
                } else {
                    nll_v = r_to_f(R2);
                }
            }
            stat_v = r_to_f(R2);
            if (need_amp) amp_v = abs(r_to_f(scale)) * (g_max_m - g_min_m);
            ok = f_is_finite(stat_v) && f_is_finite(nll_v);
        }

        s_f_red[0] = ok ? nll_v  : 0.0f;
        s_f_red[1] = ok ? stat_v : 0.0f;
        s_f_red[2] = ok ? amp_v  : 0.0f;
        s_flag     = ok ? 1u : 0u;
    }
    barrier();
"""


def _gen_gb_smem_shader(prec: str, modern_vk13: bool) -> str:
    hdr = glsl_header(
        prec,
        subgroups=True,
        subgroup_shuffle=not modern_vk13,
        subgroup_shuffle_relative=modern_vk13 and prec == "df",
        subgroup_arith=True,
        subgroup_ballot=True,
    )
    df_block = glsl_df_math() if prec == "df" else ""
    return (
        hdr
        + """
layout(constant_id = 0) const uint WG_SIZE = 128u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;
"""
        + df_block
        + _glsl_common_twiddle_and_wlms()
        + _glsl_real_ops(prec, include_shuffle=not modern_vk13)
        + _glsl_stat_helpers(prec, include_gb=True)
        + _glsl_push_constants()
        + _glsl_smem_bindings()
        + """
shared uint   s_pool[2050u];
shared uint   s_sg_tot[16u];
shared float  s_y[1024u];
shared real_t s_red[32u];
shared float  s_f_red[16u];
shared uint   s_flag;
"""
        + _glsl_smem_pool_accessors(prec)
        + _glsl_scan_256_helpers(wg128=True)
        + _glsl_wg_real_scan_and_reduce(prec, modern_vk13, need_real_scan=True, need_f32_minmax=False)
        + _gen_smem_sort_fn()
        + """
real_t smem_box_from_prefix(uint j, int r, int M_i, real_t P_total) {
    int lo = int(j) - r;
    int hi = int(j) + r + 1;
    if (lo < 0) {
        return r_add(r_sub(P_total, s_pool_get_real(uint(lo + M_i))), s_pool_get_real(uint(hi)));
    } else if (hi > M_i) {
        return r_add(r_sub(P_total, s_pool_get_real(uint(lo))), s_pool_get_real(uint(hi - M_i)));
    } else {
        return r_sub(s_pool_get_real(uint(hi)), s_pool_get_real(uint(lo)));
    }
}

void smem_box8(uint i0, uint M, int r_rad, int M_i, uint W, real_t P_tot,
               out real_t b0, out real_t b1, out real_t b2, out real_t b3,
               out real_t b4, out real_t b5, out real_t b6, out real_t b7) {
    if (int(i0) >= r_rad && int(i0 + 7u) + r_rad < M_i) {
        uint lo = uint(int(i0) - r_rad);
        b0 = r_sub(s_pool_get_real(lo + 0u + W), s_pool_get_real(lo + 0u));
        b1 = r_sub(s_pool_get_real(lo + 1u + W), s_pool_get_real(lo + 1u));
        b2 = r_sub(s_pool_get_real(lo + 2u + W), s_pool_get_real(lo + 2u));
        b3 = r_sub(s_pool_get_real(lo + 3u + W), s_pool_get_real(lo + 3u));
        b4 = r_sub(s_pool_get_real(lo + 4u + W), s_pool_get_real(lo + 4u));
        b5 = r_sub(s_pool_get_real(lo + 5u + W), s_pool_get_real(lo + 5u));
        b6 = r_sub(s_pool_get_real(lo + 6u + W), s_pool_get_real(lo + 6u));
        b7 = r_sub(s_pool_get_real(lo + 7u + W), s_pool_get_real(lo + 7u));
    } else {
        b0 = (i0 + 0u < M) ? smem_box_from_prefix(i0 + 0u, r_rad, M_i, P_tot) : r_zero();
        b1 = (i0 + 1u < M) ? smem_box_from_prefix(i0 + 1u, r_rad, M_i, P_tot) : r_zero();
        b2 = (i0 + 2u < M) ? smem_box_from_prefix(i0 + 2u, r_rad, M_i, P_tot) : r_zero();
        b3 = (i0 + 3u < M) ? smem_box_from_prefix(i0 + 3u, r_rad, M_i, P_tot) : r_zero();
        b4 = (i0 + 4u < M) ? smem_box_from_prefix(i0 + 4u, r_rad, M_i, P_tot) : r_zero();
        b5 = (i0 + 5u < M) ? smem_box_from_prefix(i0 + 5u, r_rad, M_i, P_tot) : r_zero();
        b6 = (i0 + 6u < M) ? smem_box_from_prefix(i0 + 6u, r_rad, M_i, P_tot) : r_zero();
        b7 = (i0 + 7u < M) ? smem_box_from_prefix(i0 + 7u, r_rad, M_i, P_tot) : r_zero();
    }
}

void gb_smem_accum_pt(uint j, uint M, real_t raw_box3, real_t inv_W2, real_t correction, real_t model_mult,
                      bool do_ols, bool need_amp, bool is_gbaw,
                      inout real_t loc_Sxx, inout real_t loc_Sxy,
                      inout real_t loc_res, inout real_t loc_ref,
                      inout float loc_min, inout float loc_max) {
    if (j >= M) return;
    real_t box3 = r_mul(raw_box3, inv_W2);
    float yf = s_y[j];
    real_t sm = r_sub(box3, r_mul_f(correction, yf));
    if (is_gbaw) sm = r_mul(sm, model_mult);
    if (do_ols) {
        loc_Sxx = r_add(loc_Sxx, r_sqr(sm));
        loc_Sxy = r_add(loc_Sxy, r_mul_f(sm, yf));
    }
    if (need_amp) {
        float smf = r_to_f(sm);
        loc_min = min(loc_min, smf);
        loc_max = max(loc_max, smf);
    }
    if (is_gbaw) {
        real_t yv = r_from_f(yf);
        real_t dd = r_sub(yv, sm);
        real_t ss = r_add(yv, sm);
        loc_res = r_add(loc_res, r_sqr(dd));
        loc_ref = r_add(loc_ref, r_sqr(ss));
    }
}

void eval_gb_one(real_t freq, bool need_amp, bool need_nll,
                 out float out_p, out float out_stat, out float out_amp, out float out_width, out bool out_ok) {
    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    uint M = pc.M;
    int  M_i = int(M);
    int  r_rad = int(pc.param_a);
    uint W = pc.param_b;
    real_t inv_W = r_div(r_one(), r_from_f(float(W)));
    real_t inv_W2 = r_sqr(inv_W);

    smem_fold_and_sort_y(freq, M, pc.sort_bits);

    /* Pass 0 (IPT=8 single-iteration scan): s_y -> P0 in s_pool */
    uint i0 = tid * 8u;
    real_t a0 = (i0 + 0u < M) ? r_from_f(s_y[i0 + 0u]) : r_zero();
    real_t a1 = (i0 + 1u < M) ? r_add(a0, r_from_f(s_y[i0 + 1u])) : a0;
    real_t a2 = (i0 + 2u < M) ? r_add(a1, r_from_f(s_y[i0 + 2u])) : a1;
    real_t a3 = (i0 + 3u < M) ? r_add(a2, r_from_f(s_y[i0 + 3u])) : a2;
    real_t a4 = (i0 + 4u < M) ? r_add(a3, r_from_f(s_y[i0 + 4u])) : a3;
    real_t a5 = (i0 + 5u < M) ? r_add(a4, r_from_f(s_y[i0 + 5u])) : a4;
    real_t a6 = (i0 + 6u < M) ? r_add(a5, r_from_f(s_y[i0 + 6u])) : a5;
    real_t a7 = (i0 + 7u < M) ? r_add(a6, r_from_f(s_y[i0 + 7u])) : a6;
    real_t pfx, inc, nc;
    wg_scan_both_real_db(a7, sg_id, num_sg, r_zero(), 0u, pfx, inc, nc);
    if (tid == 0u) s_pool_set_real(0u, r_zero());
    if (i0 + 0u < M) s_pool_set_real(i0 + 1u, r_add(pfx, a0));
    if (i0 + 1u < M) s_pool_set_real(i0 + 2u, r_add(pfx, a1));
    if (i0 + 2u < M) s_pool_set_real(i0 + 3u, r_add(pfx, a2));
    if (i0 + 3u < M) s_pool_set_real(i0 + 4u, r_add(pfx, a3));
    if (i0 + 4u < M) s_pool_set_real(i0 + 5u, r_add(pfx, a4));
    if (i0 + 5u < M) s_pool_set_real(i0 + 6u, r_add(pfx, a5));
    if (i0 + 6u < M) s_pool_set_real(i0 + 7u, r_add(pfx, a6));
    if (i0 + 7u < M) s_pool_set_real(i0 + 8u, inc);
    barrier();

    /* Pass 1 (IPT=8 in-place unscaled boxcar + scan): P0 -> P1 in s_pool */
    real_t P_tot = s_pool_get_real(M);
    real_t b0, b1, b2, b3, b4, b5, b6, b7;
    smem_box8(i0, M, r_rad, M_i, W, P_tot, b0, b1, b2, b3, b4, b5, b6, b7);
    a0 = b0;
    a1 = r_add(a0, b1); a2 = r_add(a1, b2); a3 = r_add(a2, b3);
    a4 = r_add(a3, b4); a5 = r_add(a4, b5); a6 = r_add(a5, b6); a7 = r_add(a6, b7);
    wg_scan_both_real_db(a7, sg_id, num_sg, r_zero(), 16u, pfx, inc, nc);
    if (i0 + 0u < M) s_pool_set_real(i0 + 1u, r_add(pfx, a0));
    if (i0 + 1u < M) s_pool_set_real(i0 + 2u, r_add(pfx, a1));
    if (i0 + 2u < M) s_pool_set_real(i0 + 3u, r_add(pfx, a2));
    if (i0 + 3u < M) s_pool_set_real(i0 + 4u, r_add(pfx, a3));
    if (i0 + 4u < M) s_pool_set_real(i0 + 5u, r_add(pfx, a4));
    if (i0 + 5u < M) s_pool_set_real(i0 + 6u, r_add(pfx, a5));
    if (i0 + 6u < M) s_pool_set_real(i0 + 7u, r_add(pfx, a6));
    if (i0 + 7u < M) s_pool_set_real(i0 + 8u, inc);
    barrier();

    /* Pass 2 (IPT=8 in-place boxcar * inv_W2 + scan): P1 -> P2 in s_pool */
    P_tot = s_pool_get_real(M);
    smem_box8(i0, M, r_rad, M_i, W, P_tot, b0, b1, b2, b3, b4, b5, b6, b7);
    a0 = r_mul(b0, inv_W2);
    a1 = r_add(a0, r_mul(b1, inv_W2)); a2 = r_add(a1, r_mul(b2, inv_W2)); a3 = r_add(a2, r_mul(b3, inv_W2));
    a4 = r_add(a3, r_mul(b4, inv_W2)); a5 = r_add(a4, r_mul(b5, inv_W2)); a6 = r_add(a5, r_mul(b6, inv_W2)); a7 = r_add(a6, r_mul(b7, inv_W2));
    wg_scan_both_real_db(a7, sg_id, num_sg, r_zero(), 0u, pfx, inc, nc);
    if (i0 + 0u < M) s_pool_set_real(i0 + 1u, r_add(pfx, a0));
    if (i0 + 1u < M) s_pool_set_real(i0 + 2u, r_add(pfx, a1));
    if (i0 + 2u < M) s_pool_set_real(i0 + 3u, r_add(pfx, a2));
    if (i0 + 3u < M) s_pool_set_real(i0 + 4u, r_add(pfx, a3));
    if (i0 + 4u < M) s_pool_set_real(i0 + 5u, r_add(pfx, a4));
    if (i0 + 5u < M) s_pool_set_real(i0 + 6u, r_add(pfx, a5));
    if (i0 + 6u < M) s_pool_set_real(i0 + 7u, r_add(pfx, a6));
    if (i0 + 7u < M) s_pool_set_real(i0 + 8u, inc);
    barrier();

    /* Pass 3 (IPT=8 in-place unscaled boxcar + scan): P2 -> P3 in s_pool */
    P_tot = s_pool_get_real(M);
    smem_box8(i0, M, r_rad, M_i, W, P_tot, b0, b1, b2, b3, b4, b5, b6, b7);
    a0 = b0;
    a1 = r_add(a0, b1); a2 = r_add(a1, b2); a3 = r_add(a2, b3);
    a4 = r_add(a3, b4); a5 = r_add(a4, b5); a6 = r_add(a5, b6); a7 = r_add(a6, b7);
    wg_scan_both_real_db(a7, sg_id, num_sg, r_zero(), 16u, pfx, inc, nc);
    if (i0 + 0u < M) s_pool_set_real(i0 + 1u, r_add(pfx, a0));
    if (i0 + 1u < M) s_pool_set_real(i0 + 2u, r_add(pfx, a1));
    if (i0 + 2u < M) s_pool_set_real(i0 + 3u, r_add(pfx, a2));
    if (i0 + 3u < M) s_pool_set_real(i0 + 4u, r_add(pfx, a3));
    if (i0 + 4u < M) s_pool_set_real(i0 + 5u, r_add(pfx, a4));
    if (i0 + 5u < M) s_pool_set_real(i0 + 6u, r_add(pfx, a5));
    if (i0 + 6u < M) s_pool_set_real(i0 + 7u, r_add(pfx, a6));
    if (i0 + 7u < M) s_pool_set_real(i0 + 8u, inc);
    barrier();

    /* Final fused OLS / GBAW reduction reading P3 * inv_W2 + s_y */
    real_t P_tot3 = s_pool_get_real(M);
    smem_box8(i0, M, r_rad, M_i, W, P_tot3, b0, b1, b2, b3, b4, b5, b6, b7);

    bool is_gbaw = (pc.flags & 1u) != 0u;
    bool do_ols = (!is_gbaw || need_amp);
    real_t correction = r_from_pair(pc.c0_a, pc.c0_b);
    real_t model_mult = r_from_pair(pc.c1_a, pc.c1_b);

    real_t loc_Sxx = r_zero(), loc_Sxy = r_zero();
    real_t loc_res = r_zero(), loc_ref = r_zero();
    float  loc_min = 1e30f, loc_max = -1e30f;

    gb_smem_accum_pt(i0 + 0u, M, b0, inv_W2, correction, model_mult, do_ols, need_amp, is_gbaw, loc_Sxx, loc_Sxy, loc_res, loc_ref, loc_min, loc_max);
    gb_smem_accum_pt(i0 + 1u, M, b1, inv_W2, correction, model_mult, do_ols, need_amp, is_gbaw, loc_Sxx, loc_Sxy, loc_res, loc_ref, loc_min, loc_max);
    gb_smem_accum_pt(i0 + 2u, M, b2, inv_W2, correction, model_mult, do_ols, need_amp, is_gbaw, loc_Sxx, loc_Sxy, loc_res, loc_ref, loc_min, loc_max);
    gb_smem_accum_pt(i0 + 3u, M, b3, inv_W2, correction, model_mult, do_ols, need_amp, is_gbaw, loc_Sxx, loc_Sxy, loc_res, loc_ref, loc_min, loc_max);
    gb_smem_accum_pt(i0 + 4u, M, b4, inv_W2, correction, model_mult, do_ols, need_amp, is_gbaw, loc_Sxx, loc_Sxy, loc_res, loc_ref, loc_min, loc_max);
    gb_smem_accum_pt(i0 + 5u, M, b5, inv_W2, correction, model_mult, do_ols, need_amp, is_gbaw, loc_Sxx, loc_Sxy, loc_res, loc_ref, loc_min, loc_max);
    gb_smem_accum_pt(i0 + 6u, M, b6, inv_W2, correction, model_mult, do_ols, need_amp, is_gbaw, loc_Sxx, loc_Sxy, loc_res, loc_ref, loc_min, loc_max);
    gb_smem_accum_pt(i0 + 7u, M, b7, inv_W2, correction, model_mult, do_ols, need_amp, is_gbaw, loc_Sxx, loc_Sxy, loc_res, loc_ref, loc_min, loc_max);
"""
        + _glsl_gb_reduce_to_t0()
        + _glsl_gb_finalize_thread0()
        + """
    out_p     = s_f_red[0];
    out_stat  = s_f_red[1];
    out_amp   = s_f_red[2];
    out_width = 0.0f;
    out_ok    = (s_flag != 0u);
    barrier();
}
"""
        + _glsl_smem_peak_driver("eval_gb_one", rank_by_likelihood=False)
    )


# =============================================================================
# TIER 2: Zero-Spill Modular L2-Hot Sub-Shaders (M > 1024, WG=256)
# =============================================================================


def _gen_sort_global_shader(prec: str, modern_vk13: bool) -> str:
    """Sub-shader 1: Zero-spill IPT=4 1-pass (<=8b) / 2-pass LSD (>8b) stable sort
    + IPT=4 coalesced block-scanned centered Py (BLS) or y_sorted (GB).
    Zero per-bucket loops, zero local arrays, ~10x fewer barriers than MSD Pass 2."""
    hdr = glsl_header(
        prec,
        subgroups=True,
        subgroup_shuffle=not modern_vk13,
        subgroup_shuffle_relative=modern_vk13 and prec == "df",
        subgroup_arith=True,
        subgroup_ballot=True,
    )
    df_block = glsl_df_math() if prec == "df" else ""
    return (
        hdr
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;
"""
        + df_block
        + _glsl_common_twiddle_and_wlms()
        + _glsl_real_ops(prec, include_shuffle=not modern_vk13, include_transcendentals=False)
        + _glsl_push_constants()
        + """
layout(std430, binding = 0) readonly  buffer XBuf       { real_t d_x[]; };
layout(std430, binding = 1) readonly  buffer YBuf       { float  d_y[]; };
layout(std430, binding = 2) readonly  buffer PeakInBuf  { uvec2  d_peak_meta[]; };
layout(std430, binding = 3) readonly  buffer BsStateBuf { uvec4  d_bs_state[]; };
layout(std430, binding = 4) buffer SlotKeyBuf { uint   d_slot_k[]; };
layout(std430, binding = 5) buffer SlotAuxBuf { uvec2  d_slot_aux[]; };
layout(std430, binding = 6) buffer SlotPyBuf  { real_t d_slot_py[]; };

shared uint   s_hist[8u * 256u];  /* 8 KiB: warp-local 256-bin histograms / global prefix */
shared uint   s_scan[256u];       /* 1 KiB */
shared uint   s_sg_tot[16u];
shared uint   s_bkt_off[256u];    /* 1 KiB: pass-1 global bin cursors */
shared uint   s_hi_hist[256u];    /* 1 KiB: pass-2 global bin cursors (dual histogram!) */
shared real_t s_red[32u];         /* double-buffered 2 x 16 */
"""
        + _glsl_scan_256_helpers(wg128=False)
        + _glsl_wg_real_scan_and_reduce(prec, modern_vk13, need_real_scan=True, need_f32_minmax=False)
        + """
/* Zero-spill IPT=8 (2048 items/chunk -> HALF barriers & s_hist clears!) WLMS scatter offset computation. */
void chunk_wlms_dst8_scalars(uint d0, uint d1, uint d2, uint d3, uint d4, uint d5, uint d6, uint d7,
                             bool v0, bool v1, bool v2, bool v3, bool v4, bool v5, bool v6, bool v7,
                             uint tid, uint sg_id, uint num_sg,
                             out uint dst0, out uint dst1, out uint dst2, out uint dst3,
                             out uint dst4, out uint dst5, out uint dst6, out uint dst7) {
    uint w_base = sg_id * 256u;
    for (uint h = tid; h < num_sg * 256u; h += 256u) s_hist[h] = 0u;
    barrier();

    uint pr, cnt, bw;
    bool first;

    wlms_rank_8bit(d0, v0, pr, cnt, first); bw = s_hist[w_base + d0]; subgroupBarrier(); uint r0 = bw + pr; if (first) s_hist[w_base + d0] = bw + cnt; subgroupMemoryBarrierShared(); subgroupBarrier();
    wlms_rank_8bit(d1, v1, pr, cnt, first); bw = s_hist[w_base + d1]; subgroupBarrier(); uint r1 = bw + pr; if (first) s_hist[w_base + d1] = bw + cnt; subgroupMemoryBarrierShared(); subgroupBarrier();
    wlms_rank_8bit(d2, v2, pr, cnt, first); bw = s_hist[w_base + d2]; subgroupBarrier(); uint r2 = bw + pr; if (first) s_hist[w_base + d2] = bw + cnt; subgroupMemoryBarrierShared(); subgroupBarrier();
    wlms_rank_8bit(d3, v3, pr, cnt, first); bw = s_hist[w_base + d3]; subgroupBarrier(); uint r3 = bw + pr; if (first) s_hist[w_base + d3] = bw + cnt; subgroupMemoryBarrierShared(); subgroupBarrier();
    wlms_rank_8bit(d4, v4, pr, cnt, first); bw = s_hist[w_base + d4]; subgroupBarrier(); uint r4 = bw + pr; if (first) s_hist[w_base + d4] = bw + cnt; subgroupMemoryBarrierShared(); subgroupBarrier();
    wlms_rank_8bit(d5, v5, pr, cnt, first); bw = s_hist[w_base + d5]; subgroupBarrier(); uint r5 = bw + pr; if (first) s_hist[w_base + d5] = bw + cnt; subgroupMemoryBarrierShared(); subgroupBarrier();
    wlms_rank_8bit(d6, v6, pr, cnt, first); bw = s_hist[w_base + d6]; subgroupBarrier(); uint r6 = bw + pr; if (first) s_hist[w_base + d6] = bw + cnt; subgroupMemoryBarrierShared(); subgroupBarrier();
    wlms_rank_8bit(d7, v7, pr, cnt, first); bw = s_hist[w_base + d7]; subgroupBarrier(); uint r7 = bw + pr; if (first) s_hist[w_base + d7] = bw + cnt;
    barrier();

    uint acc = s_bkt_off[tid];
    for (uint w = 0u; w < num_sg; ++w) {
        uint c = s_hist[w * 256u + tid];
        s_hist[w * 256u + tid] = acc;
        acc += c;
    }
    s_bkt_off[tid] = acc;
    barrier();

    dst0 = v0 ? (s_hist[w_base + d0] + r0) : 0u;
    dst1 = v1 ? (s_hist[w_base + d1] + r1) : 0u;
    dst2 = v2 ? (s_hist[w_base + d2] + r2) : 0u;
    dst3 = v3 ? (s_hist[w_base + d3] + r3) : 0u;
    dst4 = v4 ? (s_hist[w_base + d4] + r4) : 0u;
    dst5 = v5 ? (s_hist[w_base + d5] + r5) : 0u;
    dst6 = v6 ? (s_hist[w_base + d6] + r6) : 0u;
    dst7 = v7 ? (s_hist[w_base + d7] + r7) : 0u;
    barrier();
}

void main() {
    uint slot = gl_WorkGroupID.x;
    if (slot >= pc.count) return;

    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    uint lane = gl_SubgroupInvocationID;
    uint sg_sz = gl_SubgroupSize;
    uint sg_base8 = sg_id * (sg_sz * 8u);

    uint exec_mode = (pc.flags >> 4u) & 3u;
    real_t freq;
    if (exec_mode == 2u) {
        uvec4 st2 = d_bs_state[slot * 3u + 2u];
        if ((st2.y & 2u) == 0u) return;
        freq = r_unpack_pair(st2.zw);
    } else if (exec_mode == 1u) {
        real_t f0    = r_from_pair(pc.f0_a, pc.f0_b);
        real_t fstep = r_from_pair(pc.fstep_a, pc.fstep_b);
        freq = r_peak_freq(f0, fstep, d_peak_meta[pc.batch_off + slot]);
    } else {
        real_t f0    = r_from_pair(pc.f0_a, pc.f0_b);
        real_t fstep = r_from_pair(pc.fstep_a, pc.fstep_b);
        freq = r_grid_freq(f0, fstep, pc.grid_base + pc.batch_off + slot);
    }

    uint M = pc.M;
    uint sort_bits = pc.sort_bits;
    bool build_centered_py = (pc.flags & 1u) != 0u;
    bool is_dense = (pc.flags & 2u) != 0u;
    real_t mean_y = r_from_pair(pc.c0_a, pc.c0_b);
    uint ext_len = build_centered_py ? (is_dense ? (pc.param_b + 32u) : pc.param_b) : 0u;

    uint k_off   = slot * pc.slot_stride_k;
    uint aux_off = slot * pc.slot_stride_p;
    uint py_off  = slot * pc.slot_stride_p;

    float scale = float(1u << sort_bits);
    uint mask = (1u << sort_bits) - 1u;

    if (sort_bits <= 8u) {
        /* ---- 1-PASS COUNTING SORT (b = 6, 7, 8) ---- */
        s_scan[tid] = 0u;
        barrier();

        /* Pass 0: direct atomicAdd histogram (18x fewer instructions than WLMS histogram!) */
        for (uint i = tid; i < M; i += 256u) {
            uint k = r_phase_key(d_x[i], freq, scale, mask);
            atomicAdd(s_scan[k], 1u);
            d_slot_aux[aux_off + i].x = k;
        }
        barrier();
        scan_256_exclusive(tid, sg_id);
        s_bkt_off[tid] = s_scan[tid];
        barrier();

        /* Pass 1 (IPT=8, 2048 items/chunk): stable scatter of floatBitsToUint(y) into d_slot_k */
        for (uint base = 0u; base < M; base += 2048u) {
            uint i0 = base + sg_base8 + 0u * sg_sz + lane;
            uint i1 = base + sg_base8 + 1u * sg_sz + lane;
            uint i2 = base + sg_base8 + 2u * sg_sz + lane;
            uint i3 = base + sg_base8 + 3u * sg_sz + lane;
            uint i4 = base + sg_base8 + 4u * sg_sz + lane;
            uint i5 = base + sg_base8 + 5u * sg_sz + lane;
            uint i6 = base + sg_base8 + 6u * sg_sz + lane;
            uint i7 = base + sg_base8 + 7u * sg_sz + lane;
            bool v0 = (i0 < M), v1 = (i1 < M), v2 = (i2 < M), v3 = (i3 < M);
            bool v4 = (i4 < M), v5 = (i5 < M), v6 = (i6 < M), v7 = (i7 < M);
            uint k0 = v0 ? d_slot_aux[aux_off + i0].x : 0u;
            uint k1 = v1 ? d_slot_aux[aux_off + i1].x : 0u;
            uint k2 = v2 ? d_slot_aux[aux_off + i2].x : 0u;
            uint k3 = v3 ? d_slot_aux[aux_off + i3].x : 0u;
            uint k4 = v4 ? d_slot_aux[aux_off + i4].x : 0u;
            uint k5 = v5 ? d_slot_aux[aux_off + i5].x : 0u;
            uint k6 = v6 ? d_slot_aux[aux_off + i6].x : 0u;
            uint k7 = v7 ? d_slot_aux[aux_off + i7].x : 0u;
            uint d0, d1, d2, d3, d4, d5, d6, d7;
            chunk_wlms_dst8_scalars(k0, k1, k2, k3, k4, k5, k6, k7, v0, v1, v2, v3, v4, v5, v6, v7,
                                    tid, sg_id, num_sg, d0, d1, d2, d3, d4, d5, d6, d7);
            if (v0) d_slot_k[k_off + d0] = floatBitsToUint(d_y[i0]);
            if (v1) d_slot_k[k_off + d1] = floatBitsToUint(d_y[i1]);
            if (v2) d_slot_k[k_off + d2] = floatBitsToUint(d_y[i2]);
            if (v3) d_slot_k[k_off + d3] = floatBitsToUint(d_y[i3]);
            if (v4) d_slot_k[k_off + d4] = floatBitsToUint(d_y[i4]);
            if (v5) d_slot_k[k_off + d5] = floatBitsToUint(d_y[i5]);
            if (v6) d_slot_k[k_off + d6] = floatBitsToUint(d_y[i6]);
            if (v7) d_slot_k[k_off + d7] = floatBitsToUint(d_y[i7]);
        }
        barrier();
    } else {
        /* ---- 2-PASS COALESCED LSD RADIX SORT (b = 9, 10, 16) ---- */
        uint hi_shift = sort_bits - 8u;
        uint low_mask = (1u << hi_shift) - 1u;

        s_scan[tid] = 0u;
        s_hi_hist[tid] = 0u;
        barrier();

        /* Pass 0: coalesced phase fold + direct atomicAdd dual histogram + store key16 in d_slot_k */
        for (uint i = tid; i < M; i += 256u) {
            uint k = r_phase_key(d_x[i], freq, scale, mask);
            atomicAdd(s_scan[k & low_mask], 1u);
            atomicAdd(s_hi_hist[k >> hi_shift], 1u);
            d_slot_k[k_off + i] = k;
        }
        barrier();

        scan_256_exclusive(tid, sg_id);
        s_bkt_off[tid] = s_scan[tid];
        s_scan[tid] = s_hi_hist[tid];
        barrier();
        scan_256_exclusive(tid, sg_id);
        s_hi_hist[tid] = s_scan[tid];
        barrier();

        /* Pass 1 (LSD low bits, IPT=8): scatter uvec2(hi_digit, y_bits) into d_slot_aux */
        for (uint base = 0u; base < M; base += 2048u) {
            uint i0 = base + sg_base8 + 0u * sg_sz + lane;
            uint i1 = base + sg_base8 + 1u * sg_sz + lane;
            uint i2 = base + sg_base8 + 2u * sg_sz + lane;
            uint i3 = base + sg_base8 + 3u * sg_sz + lane;
            uint i4 = base + sg_base8 + 4u * sg_sz + lane;
            uint i5 = base + sg_base8 + 5u * sg_sz + lane;
            uint i6 = base + sg_base8 + 6u * sg_sz + lane;
            uint i7 = base + sg_base8 + 7u * sg_sz + lane;
            bool v0 = (i0 < M), v1 = (i1 < M), v2 = (i2 < M), v3 = (i3 < M);
            bool v4 = (i4 < M), v5 = (i5 < M), v6 = (i6 < M), v7 = (i7 < M);
            uint k0 = v0 ? d_slot_k[k_off + i0] : 0u;
            uint k1 = v1 ? d_slot_k[k_off + i1] : 0u;
            uint k2 = v2 ? d_slot_k[k_off + i2] : 0u;
            uint k3 = v3 ? d_slot_k[k_off + i3] : 0u;
            uint k4 = v4 ? d_slot_k[k_off + i4] : 0u;
            uint k5 = v5 ? d_slot_k[k_off + i5] : 0u;
            uint k6 = v6 ? d_slot_k[k_off + i6] : 0u;
            uint k7 = v7 ? d_slot_k[k_off + i7] : 0u;
            uint d0, d1, d2, d3, d4, d5, d6, d7;
            chunk_wlms_dst8_scalars(k0 & low_mask, k1 & low_mask, k2 & low_mask, k3 & low_mask,
                                    k4 & low_mask, k5 & low_mask, k6 & low_mask, k7 & low_mask,
                                    v0, v1, v2, v3, v4, v5, v6, v7, tid, sg_id, num_sg,
                                    d0, d1, d2, d3, d4, d5, d6, d7);
            if (v0) d_slot_aux[aux_off + d0] = uvec2(k0 >> hi_shift, floatBitsToUint(d_y[i0]));
            if (v1) d_slot_aux[aux_off + d1] = uvec2(k1 >> hi_shift, floatBitsToUint(d_y[i1]));
            if (v2) d_slot_aux[aux_off + d2] = uvec2(k2 >> hi_shift, floatBitsToUint(d_y[i2]));
            if (v3) d_slot_aux[aux_off + d3] = uvec2(k3 >> hi_shift, floatBitsToUint(d_y[i3]));
            if (v4) d_slot_aux[aux_off + d4] = uvec2(k4 >> hi_shift, floatBitsToUint(d_y[i4]));
            if (v5) d_slot_aux[aux_off + d5] = uvec2(k5 >> hi_shift, floatBitsToUint(d_y[i5]));
            if (v6) d_slot_aux[aux_off + d6] = uvec2(k6 >> hi_shift, floatBitsToUint(d_y[i6]));
            if (v7) d_slot_aux[aux_off + d7] = uvec2(k7 >> hi_shift, floatBitsToUint(d_y[i7]));
        }
        barrier();

        s_bkt_off[tid] = s_hi_hist[tid];
        barrier();

        /* Pass 2 (LSD high 8 bits, IPT=8): scatter final sorted floatBitsToUint(y) into d_slot_k */
        for (uint base = 0u; base < M; base += 2048u) {
            uint i0 = base + sg_base8 + 0u * sg_sz + lane;
            uint i1 = base + sg_base8 + 1u * sg_sz + lane;
            uint i2 = base + sg_base8 + 2u * sg_sz + lane;
            uint i3 = base + sg_base8 + 3u * sg_sz + lane;
            uint i4 = base + sg_base8 + 4u * sg_sz + lane;
            uint i5 = base + sg_base8 + 5u * sg_sz + lane;
            uint i6 = base + sg_base8 + 6u * sg_sz + lane;
            uint i7 = base + sg_base8 + 7u * sg_sz + lane;
            bool v0 = (i0 < M), v1 = (i1 < M), v2 = (i2 < M), v3 = (i3 < M);
            bool v4 = (i4 < M), v5 = (i5 < M), v6 = (i6 < M), v7 = (i7 < M);
            uvec2 q0 = v0 ? d_slot_aux[aux_off + i0] : uvec2(0u);
            uvec2 q1 = v1 ? d_slot_aux[aux_off + i1] : uvec2(0u);
            uvec2 q2 = v2 ? d_slot_aux[aux_off + i2] : uvec2(0u);
            uvec2 q3 = v3 ? d_slot_aux[aux_off + i3] : uvec2(0u);
            uvec2 q4 = v4 ? d_slot_aux[aux_off + i4] : uvec2(0u);
            uvec2 q5 = v5 ? d_slot_aux[aux_off + i5] : uvec2(0u);
            uvec2 q6 = v6 ? d_slot_aux[aux_off + i6] : uvec2(0u);
            uvec2 q7 = v7 ? d_slot_aux[aux_off + i7] : uvec2(0u);
            uint d0, d1, d2, d3, d4, d5, d6, d7;
            chunk_wlms_dst8_scalars(q0.x, q1.x, q2.x, q3.x, q4.x, q5.x, q6.x, q7.x,
                                    v0, v1, v2, v3, v4, v5, v6, v7, tid, sg_id, num_sg,
                                    d0, d1, d2, d3, d4, d5, d6, d7);
            if (v0) d_slot_k[k_off + d0] = q0.y;
            if (v1) d_slot_k[k_off + d1] = q1.y;
            if (v2) d_slot_k[k_off + d2] = q2.y;
            if (v3) d_slot_k[k_off + d3] = q3.y;
            if (v4) d_slot_k[k_off + d4] = q4.y;
            if (v5) d_slot_k[k_off + d5] = q5.y;
            if (v6) d_slot_k[k_off + d6] = q6.y;
            if (v7) d_slot_k[k_off + d7] = q7.y;
        }
        barrier();
    }

    /* BLS centered prefix sum Py[0..M] using IPT=4 double-buffered 2-barrier block scan! */
    if (build_centered_py) {
        if (tid == 0u) d_slot_py[py_off] = r_zero();
        real_t carry = r_zero();
        uint bank = 0u;
        for (uint base = 0u; base < M; base += 1024u) {
            uint i0 = base + tid * 4u;
            real_t a0 = (i0 + 0u < M) ? r_sub(r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 0u])), mean_y) : r_zero();
            real_t a1 = (i0 + 1u < M) ? r_add(a0, r_sub(r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 1u])), mean_y)) : a0;
            real_t a2 = (i0 + 2u < M) ? r_add(a1, r_sub(r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 2u])), mean_y)) : a1;
            real_t a3 = (i0 + 3u < M) ? r_add(a2, r_sub(r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 3u])), mean_y)) : a2;
            real_t pfx, inc, nc;
            wg_scan_both_real_db(a3, sg_id, num_sg, carry, bank, pfx, inc, nc);
            bank ^= 16u;
            if (i0 + 0u < M) d_slot_py[py_off + i0 + 1u] = r_add(pfx, a0);
            if (i0 + 1u < M) d_slot_py[py_off + i0 + 2u] = r_add(pfx, a1);
            if (i0 + 2u < M) d_slot_py[py_off + i0 + 3u] = r_add(pfx, a2);
            if (i0 + 3u < M) d_slot_py[py_off + i0 + 4u] = inc;
            carry = nc;
        }
        barrier();

        if (ext_len > 0u) {
            real_t py_total = d_slot_py[py_off + M];
            for (uint k = 1u + tid; k <= ext_len; k += 256u) {
                uint src = (k <= M) ? k : (k - M);
                real_t add_wrap = (k <= M) ? py_total : r_add(py_total, py_total);
                d_slot_py[py_off + M + k] = r_add(add_wrap, d_slot_py[py_off + src]);
            }
        }
    }
}
"""
    )


def _glsl_global_bls_epilogue() -> str:
    return """
    if (tid == 0u) {
        s_best_w = best_w;
        s_f_red[0] = best_dev;
        s_f_red[1] = best_score;
    }
    barrier();
    best_w = s_best_w;
    best_dev = s_f_red[0];
    best_score = s_f_red[1];
    barrier();

    float out_p = 0.0f, out_r2 = 0.0f, out_amp = 0.0f, out_width = 0.0f;
    bool out_ok = false;

    if (best_w != 0u && best_score >= 0.0f) {
        float signed_dev = best_dev;
        if (need_amp) {
            float loc_best = -1.0f;
            float loc_sgn = 0.0f;
            for (uint s = tid; s < M; s += 256u) {
                float d = r_sub_to_f32(d_slot_py[py_off + s + best_w], d_slot_py[py_off + s]);
                if (abs(d) > loc_best) { loc_best = abs(d); loc_sgn = d; }
            }
            s_amp_best[tid] = loc_best;
            s_amp_sgn[tid]  = loc_sgn;
            barrier();
            if (tid == 0u) {
                float gbest = -1.0f;
                float gsgn = 0.0f;
                for (uint t = 0u; t < 256u; ++t) {
                    if (s_amp_best[t] > gbest) { gbest = s_amp_best[t]; gsgn = s_amp_sgn[t]; }
                }
                signed_dev = gsgn;
                best_dev = gbest;
            }
        }

        if (tid == 0u) {
            real_t mean_y  = r_from_pair(pc.c0_a, pc.c0_b);
            real_t ref_sse = r_from_pair(pc.c1_a, pc.c1_b);
            real_t md_r = r_from_f(best_dev);
            real_t denom = r_mul_f(r_from_f(float(best_w)), float(M - best_w));
            real_t explained = r_mul(r_mul(md_r, md_r), r_div(r_from_f(float(M)), denom));
            real_t r2_r = r_div(explained, ref_sse);
            if (!r_gt_zero(r2_r)) r2_r = r_zero();
            real_t cap = r_sub_f(r_one(), 1e-15f);
            if (r_gt(r2_r, cap)) r2_r = cap;

            float nll = need_nll ? eval_lnfap_2_1(r2_r, M, r_from_pair(pc.lnbeta_a, pc.lnbeta_b)) : r_to_f(r2_r);
            float amp_v = 0.0f;
            if (need_amp) {
                real_t total_y = r_from_pair(pc.total_y_a, pc.total_y_b);
                real_t in_y = r_add(r_from_f(signed_dev), r_mul_f(mean_y, float(best_w)));
                real_t in_lvl = r_div(in_y, r_from_f(float(best_w)));
                real_t out_lvl = r_div(r_sub(total_y, in_y), r_from_f(float(M - best_w)));
                amp_v = abs(r_to_f(r_sub(in_lvl, out_lvl)));
            }
            out_ok    = f_is_finite(nll) && nll > 0.0f;
            out_p     = out_ok ? nll : 0.0f;
            out_r2    = out_ok ? r_to_f(r2_r) : 0.0f;
            out_amp   = out_ok ? amp_v : 0.0f;
            out_width = out_ok ? (float(best_w) / float(M)) : 0.0f;
        }
    }

    if (tid == 0u) {
        if (exec_mode == 0u) {
            d_power[pc.batch_off + slot] = (out_ok && f_is_finite(out_p)) ? out_p : 0.0f;
        } else if (exec_mode == 1u) {
            uint dst = pc.batch_off + slot;
            real_t f0    = r_from_pair(pc.f0_a, pc.f0_b);
            real_t fstep = r_from_pair(pc.fstep_a, pc.fstep_b);
            real_t freq  = r_peak_freq(f0, fstep, d_peak_meta[dst]);
            d_eval_keys[dst] = out_ok ? float_to_desc_u32(out_p) : 0xFFFFFFFFu;
            d_eval_vals[dst] = dst;
            uvec2 fq = r_pack_pair(freq);
            d_eval_res[dst * 2u + 0u] = uvec4(fq.x, fq.y, floatBitsToUint(out_p), floatBitsToUint(out_r2));
            d_eval_res[dst * 2u + 1u] = uvec4(floatBitsToUint(out_amp), floatBitsToUint(out_width), out_ok ? 1u : 0u, 0u);
        } else {
            d_bs_cand[slot * 2u + 0u] = uvec4(floatBitsToUint(out_p), floatBitsToUint(out_r2), floatBitsToUint(out_amp), floatBitsToUint(out_width));
            d_bs_cand[slot * 2u + 1u] = uvec4(out_ok ? 1u : 0u, 1u, 0u, 0u);
        }
    }
}
"""


def _gen_bls_scan_global_shader(prec: str, modern_vk13: bool) -> str:
    """Sub-shader 2a: Zero-spill register-unrolled 8-width BLS scan + single-barrier batched reduction."""
    hdr = glsl_header(
        prec,
        subgroups=True,
        subgroup_shuffle=False,
        subgroup_shuffle_relative=False,
        subgroup_arith=True,
        subgroup_ballot=False,
    )
    df_block = glsl_df_math() if prec == "df" else ""
    return (
        hdr
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;
"""
        + df_block
        + """
bool f_is_finite(float v) { return (floatBitsToUint(v) & 0x7f800000u) != 0x7f800000u; }
uint float_to_desc_u32(float v) {
    if (!f_is_finite(v)) return 0xFFFFFFFFu;
    uint bits = floatBitsToUint(v);
    uint mask = ((bits & 0x80000000u) != 0u) ? 0xFFFFFFFFu : 0x80000000u;
    return ~(bits ^ mask);
}
"""
        + _glsl_real_ops(prec, include_shuffle=False, include_transcendentals=True)
        + _glsl_stat_helpers(prec, include_gb=False)
        + _glsl_push_constants()
        + """
layout(std430, binding = 0) readonly  buffer WidthBuf   { uint   d_widths[]; };
layout(std430, binding = 1) readonly  buffer SlotPyBuf  { real_t d_slot_py[]; };
layout(std430, binding = 2) readonly  buffer BsStateBuf { uvec4  d_bs_state[]; };
layout(std430, binding = 3) writeonly buffer OutGridBuf { float  d_power[]; };
layout(std430, binding = 4) writeonly buffer OutKeyBuf  { uint   d_eval_keys[]; };
layout(std430, binding = 5) writeonly buffer OutValBuf  { uint   d_eval_vals[]; };
layout(std430, binding = 6) writeonly buffer OutResBuf  { uvec4  d_eval_res[]; };
layout(std430, binding = 7) writeonly buffer BsCandBuf  { uvec4  d_bs_cand[]; };
layout(std430, binding = 8) readonly  buffer PeakInBuf  { uvec2  d_peak_meta[]; };

shared float s_f_red[16u];
shared float s_w_red[8u * 8u]; /* 8 subgroups x 8 widths */
shared uint  s_best_w;
shared float s_amp_best[256u];
shared float s_amp_sgn[256u];

void main() {
    uint slot = gl_WorkGroupID.x;
    if (slot >= pc.count) return;

    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    uint exec_mode = (pc.flags >> 4u) & 3u;
    if (exec_mode == 2u) {
        if ((d_bs_state[slot * 3u + 2u].y & 2u) == 0u) return;
    }

    uint M = pc.M;
    uint py_off = slot * pc.slot_stride_p;
    bool need_amp = ((pc.flags & 4u) != 0u) || (exec_mode != 0u);
    bool need_nll = (pc.flags & 8u) == 0u;

    float best_score = -1.0f;
    float best_dev   = -1.0f;
    uint  best_w     = 0u;

    uint nw = pc.param_a;
    for (uint wb = 0u; wb < nw; wb += 8u) {
        uint K = min(8u, nw - wb);
        uint w0 = d_widths[wb + 0u];
        uint w1 = (K > 1u) ? d_widths[wb + 1u] : w0;
        uint w2 = (K > 2u) ? d_widths[wb + 2u] : w0;
        uint w3 = (K > 3u) ? d_widths[wb + 3u] : w0;
        uint w4 = (K > 4u) ? d_widths[wb + 4u] : w0;
        uint w5 = (K > 5u) ? d_widths[wb + 5u] : w0;
        uint w6 = (K > 6u) ? d_widths[wb + 6u] : w0;
        uint w7 = (K > 7u) ? d_widths[wb + 7u] : w0;
        float m0 = -1.0f, m1 = -1.0f, m2 = -1.0f, m3 = -1.0f;
        float m4 = -1.0f, m5 = -1.0f, m6 = -1.0f, m7 = -1.0f;

        if (K == 8u) {
            for (uint s = tid; s < M; s += 256u) {
                uint p = py_off + s;
                real_t lo = d_slot_py[p];
                m0 = max(m0, abs(r_sub_to_f32(d_slot_py[p + w0], lo)));
                m1 = max(m1, abs(r_sub_to_f32(d_slot_py[p + w1], lo)));
                m2 = max(m2, abs(r_sub_to_f32(d_slot_py[p + w2], lo)));
                m3 = max(m3, abs(r_sub_to_f32(d_slot_py[p + w3], lo)));
                m4 = max(m4, abs(r_sub_to_f32(d_slot_py[p + w4], lo)));
                m5 = max(m5, abs(r_sub_to_f32(d_slot_py[p + w5], lo)));
                m6 = max(m6, abs(r_sub_to_f32(d_slot_py[p + w6], lo)));
                m7 = max(m7, abs(r_sub_to_f32(d_slot_py[p + w7], lo)));
            }
        } else {
            for (uint s = tid; s < M; s += 256u) {
                uint p = py_off + s;
                real_t lo = d_slot_py[p];
                m0 = max(m0, abs(r_sub_to_f32(d_slot_py[p + w0], lo)));
                if (K > 1u) m1 = max(m1, abs(r_sub_to_f32(d_slot_py[p + w1], lo)));
                if (K > 2u) m2 = max(m2, abs(r_sub_to_f32(d_slot_py[p + w2], lo)));
                if (K > 3u) m3 = max(m3, abs(r_sub_to_f32(d_slot_py[p + w3], lo)));
                if (K > 4u) m4 = max(m4, abs(r_sub_to_f32(d_slot_py[p + w4], lo)));
                if (K > 5u) m5 = max(m5, abs(r_sub_to_f32(d_slot_py[p + w5], lo)));
                if (K > 6u) m6 = max(m6, abs(r_sub_to_f32(d_slot_py[p + w6], lo)));
            }
        }

        /* Single-barrier batched 8-width reduction across all subgroups */
        float r0 = subgroupMax(m0), r1 = subgroupMax(m1), r2 = subgroupMax(m2), r3 = subgroupMax(m3);
        float r4 = subgroupMax(m4), r5 = subgroupMax(m5), r6 = subgroupMax(m6), r7 = subgroupMax(m7);
        if (subgroupElect()) {
            s_w_red[sg_id * 8u + 0u] = r0; s_w_red[sg_id * 8u + 1u] = r1;
            s_w_red[sg_id * 8u + 2u] = r2; s_w_red[sg_id * 8u + 3u] = r3;
            s_w_red[sg_id * 8u + 4u] = r4; s_w_red[sg_id * 8u + 5u] = r5;
            s_w_red[sg_id * 8u + 6u] = r6; s_w_red[sg_id * 8u + 7u] = r7;
        }
        barrier();
        if (tid == 0u) {
            for (uint k = 0u; k < K; ++k) {
                float md = s_w_red[k];
                for (uint g = 1u; g < num_sg; ++g) md = max(md, s_w_red[g * 8u + k]);
                uint W = d_widths[wb + k];
                float denom = float(W) * float(M - W);
                if (denom > 0.0f && md >= 0.0f) {
                    float sc = (md * md) * (float(M) / denom);
                    if (f_is_finite(sc) && sc > best_score) {
                        best_score = sc; best_dev = md; best_w = W;
                    }
                }
            }
        }
        barrier();
    }
"""
        + _glsl_global_bls_epilogue()
    )


def _gen_bls_dense_global_shader(prec: str, modern_vk13: bool) -> str:
    """Sub-shader 2b: Zero-spill 2D smem-tiled dense all-width BLS (TS=256 x TW=8)."""
    hdr = glsl_header(
        prec,
        subgroups=True,
        subgroup_shuffle=False,
        subgroup_shuffle_relative=False,
        subgroup_arith=True,
        subgroup_ballot=False,
    )
    df_block = glsl_df_math() if prec == "df" else ""
    return (
        hdr
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;
"""
        + df_block
        + """
bool f_is_finite(float v) { return (floatBitsToUint(v) & 0x7f800000u) != 0x7f800000u; }
uint float_to_desc_u32(float v) {
    if (!f_is_finite(v)) return 0xFFFFFFFFu;
    uint bits = floatBitsToUint(v);
    uint mask = ((bits & 0x80000000u) != 0u) ? 0xFFFFFFFFu : 0x80000000u;
    return ~(bits ^ mask);
}
"""
        + _glsl_real_ops(prec, include_shuffle=False, include_transcendentals=True)
        + _glsl_stat_helpers(prec, include_gb=False)
        + _glsl_push_constants()
        + """
layout(std430, binding = 0) readonly  buffer WidthBuf   { uint   d_widths[]; };
layout(std430, binding = 1) readonly  buffer SlotPyBuf  { real_t d_slot_py[]; };
layout(std430, binding = 2) readonly  buffer BsStateBuf { uvec4  d_bs_state[]; };
layout(std430, binding = 3) writeonly buffer OutGridBuf { float  d_power[]; };
layout(std430, binding = 4) writeonly buffer OutKeyBuf  { uint   d_eval_keys[]; };
layout(std430, binding = 5) writeonly buffer OutValBuf  { uint   d_eval_vals[]; };
layout(std430, binding = 6) writeonly buffer OutResBuf  { uvec4  d_eval_res[]; };
layout(std430, binding = 7) writeonly buffer BsCandBuf  { uvec4  d_bs_cand[]; };
layout(std430, binding = 8) readonly  buffer PeakInBuf  { uvec2  d_peak_meta[]; };

shared float  s_f_red[16u];
shared float  s_w_red[8u * 8u];
shared uint   s_best_w;
shared float  s_amp_best[256u];
shared float  s_amp_sgn[256u];
shared real_t s_tile_lo[256u];
shared real_t s_tile_hi[264u];

void main() {
    uint slot = gl_WorkGroupID.x;
    if (slot >= pc.count) return;

    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    uint exec_mode = (pc.flags >> 4u) & 3u;
    if (exec_mode == 2u) {
        if ((d_bs_state[slot * 3u + 2u].y & 2u) == 0u) return;
    }

    uint M = pc.M;
    uint py_off = slot * pc.slot_stride_p;
    bool need_amp = ((pc.flags & 4u) != 0u) || (exec_mode != 0u);
    bool need_nll = (pc.flags & 8u) == 0u;
    uint w_min = pc.param_a;
    uint w_max = pc.param_b;
    uint ext_len = w_max + 32u;

    float best_score = -1.0f;
    float best_dev   = -1.0f;
    uint  best_w     = 0u;

    for (uint w0 = w_min; w0 <= w_max; w0 += 8u) {
        uint tw = min(8u, (w_max - w0) + 1u);
        float m0 = -1.0f, m1 = -1.0f, m2 = -1.0f, m3 = -1.0f;
        float m4 = -1.0f, m5 = -1.0f, m6 = -1.0f, m7 = -1.0f;

        for (uint s0 = 0u; s0 < M; s0 += 256u) {
            uint s = s0 + tid;
            bool valid_s = (s < M);
            s_tile_lo[tid] = valid_s ? d_slot_py[py_off + s] : r_zero();
            s_tile_hi[tid] = d_slot_py[py_off + min(s0 + w0 + tid, M + ext_len)];
            if (tid < 8u) {
                s_tile_hi[256u + tid] = d_slot_py[py_off + min(s0 + w0 + 256u + tid, M + ext_len)];
            }
            barrier();
            if (valid_s) {
                real_t lo = s_tile_lo[tid];
                m0 = max(m0, abs(r_sub_to_f32(s_tile_hi[tid + 0u], lo)));
                if (tw > 1u) m1 = max(m1, abs(r_sub_to_f32(s_tile_hi[tid + 1u], lo)));
                if (tw > 2u) m2 = max(m2, abs(r_sub_to_f32(s_tile_hi[tid + 2u], lo)));
                if (tw > 3u) m3 = max(m3, abs(r_sub_to_f32(s_tile_hi[tid + 3u], lo)));
                if (tw > 4u) m4 = max(m4, abs(r_sub_to_f32(s_tile_hi[tid + 4u], lo)));
                if (tw > 5u) m5 = max(m5, abs(r_sub_to_f32(s_tile_hi[tid + 5u], lo)));
                if (tw > 6u) m6 = max(m6, abs(r_sub_to_f32(s_tile_hi[tid + 6u], lo)));
                if (tw > 7u) m7 = max(m7, abs(r_sub_to_f32(s_tile_hi[tid + 7u], lo)));
            }
            barrier();
        }

        float r0 = subgroupMax(m0), r1 = subgroupMax(m1), r2 = subgroupMax(m2), r3 = subgroupMax(m3);
        float r4 = subgroupMax(m4), r5 = subgroupMax(m5), r6 = subgroupMax(m6), r7 = subgroupMax(m7);
        if (subgroupElect()) {
            s_w_red[sg_id * 8u + 0u] = r0; s_w_red[sg_id * 8u + 1u] = r1;
            s_w_red[sg_id * 8u + 2u] = r2; s_w_red[sg_id * 8u + 3u] = r3;
            s_w_red[sg_id * 8u + 4u] = r4; s_w_red[sg_id * 8u + 5u] = r5;
            s_w_red[sg_id * 8u + 6u] = r6; s_w_red[sg_id * 8u + 7u] = r7;
        }
        barrier();
        if (tid == 0u) {
            for (uint k = 0u; k < tw; ++k) {
                float md = s_w_red[k];
                for (uint g = 1u; g < num_sg; ++g) md = max(md, s_w_red[g * 8u + k]);
                uint W = w0 + k;
                float denom = float(W) * float(M - W);
                if (denom > 0.0f && md >= 0.0f) {
                    float sc = (md * md) * (float(M) / denom);
                    if (f_is_finite(sc) && sc > best_score) {
                        best_score = sc; best_dev = md; best_w = W;
                    }
                }
            }
        }
        barrier();
    }
"""
        + _glsl_global_bls_epilogue()
    )


def _gen_gb_conv_global_shader(prec: str, modern_vk13: bool) -> str:
    """Sub-shader 2c: Fused zero-intermediate ping-pong IPT=4 4-pass circular boxcar + OLS/GBAW.
    Ping-pongs prefix sums directly between d_slot_py (P0, P2) and d_slot_aux (P1, P3),
    computing boxcars on the fly during each scan -> 2x less global memory traffic & 3 fewer passes!"""
    hdr = glsl_header(
        prec,
        subgroups=True,
        subgroup_shuffle=not modern_vk13,
        subgroup_shuffle_relative=modern_vk13 and prec == "df",
        subgroup_arith=True,
        subgroup_ballot=False,
    )
    df_block = glsl_df_math() if prec == "df" else ""
    return (
        hdr
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;
"""
        + df_block
        + """
bool f_is_finite(float v) { return (floatBitsToUint(v) & 0x7f800000u) != 0x7f800000u; }
uint float_to_desc_u32(float v) {
    if (!f_is_finite(v)) return 0xFFFFFFFFu;
    uint bits = floatBitsToUint(v);
    uint mask = ((bits & 0x80000000u) != 0u) ? 0xFFFFFFFFu : 0x80000000u;
    return ~(bits ^ mask);
}
"""
        + _glsl_real_ops(prec, include_shuffle=not modern_vk13, include_transcendentals=True)
        + _glsl_stat_helpers(prec, include_gb=True)
        + _glsl_push_constants()
        + """
layout(std430, binding = 0) readonly  buffer SlotKeyBuf { uint   d_slot_k[]; };
layout(std430, binding = 1) buffer SlotAuxBuf { real_t d_slot_aux[]; };
layout(std430, binding = 2) buffer SlotPyBuf  { real_t d_slot_py[]; };
layout(std430, binding = 3) readonly  buffer PeakInBuf  { uvec2  d_peak_meta[]; };
layout(std430, binding = 4) readonly  buffer BsStateBuf { uvec4  d_bs_state[]; };
layout(std430, binding = 5) writeonly buffer OutGridBuf { float  d_power[]; };
layout(std430, binding = 6) writeonly buffer OutKeyBuf  { uint   d_eval_keys[]; };
layout(std430, binding = 7) writeonly buffer OutValBuf  { uint   d_eval_vals[]; };
layout(std430, binding = 8) writeonly buffer OutResBuf  { uvec4  d_eval_res[]; };
layout(std430, binding = 9) writeonly buffer BsCandBuf  { uvec4  d_bs_cand[]; };

shared real_t s_red[32u];
shared float  s_f_red[16u];
shared uint   s_flag;
"""
        + _glsl_wg_real_scan_and_reduce(prec, modern_vk13, need_real_scan=True, need_f32_minmax=False)
        + """
void fill_halo_py(uint off, uint M, uint r_rad) {
    uint tid = gl_LocalInvocationID.x;
    real_t P_tot = d_slot_py[off + r_rad + M];
    for (uint k = tid; k < r_rad; k += 256u) {
        d_slot_py[off + k] = r_sub(d_slot_py[off + r_rad + (M - r_rad) + k], P_tot);
        d_slot_py[off + r_rad + M + 1u + k] = r_add(P_tot, d_slot_py[off + r_rad + 1u + k]);
    }
    barrier();
}

void fill_halo_aux(uint off, uint M, uint r_rad) {
    uint tid = gl_LocalInvocationID.x;
    real_t P_tot = d_slot_aux[off + r_rad + M];
    for (uint k = tid; k < r_rad; k += 256u) {
        d_slot_aux[off + k] = r_sub(d_slot_aux[off + r_rad + (M - r_rad) + k], P_tot);
        d_slot_aux[off + r_rad + M + 1u + k] = r_add(P_tot, d_slot_aux[off + r_rad + 1u + k]);
    }
    barrier();
}

void main() {
    uint slot = gl_WorkGroupID.x;
    if (slot >= pc.count) return;

    uint tid = gl_LocalInvocationID.x;
    uint sg_id = gl_SubgroupID;
    uint num_sg = gl_NumSubgroups;
    uint exec_mode = (pc.flags >> 4u) & 3u;
    if (exec_mode == 2u) {
        if ((d_bs_state[slot * 3u + 2u].y & 2u) == 0u) return;
    }

    uint M = pc.M;
    uint r_rad = pc.param_a;
    uint W = pc.param_b;
    real_t inv_W = r_div(r_one(), r_from_f(float(W)));
    real_t inv_W2 = r_mul(inv_W, inv_W);
    uint k_off  = slot * pc.slot_stride_k;
    uint p_off  = slot * pc.slot_stride_p;

    bool is_gbaw  = (pc.flags & 1u) != 0u;
    bool need_amp = ((pc.flags & 4u) != 0u) || (exec_mode != 0u);
    bool need_nll = (pc.flags & 8u) == 0u;

    /* Pass 0: y_sorted -> P0 in d_slot_py (IPT=8, 2-barrier double-buffered scan -> 22 iters for 43k!) */
    if (tid == 0u) d_slot_py[p_off + r_rad] = r_zero();
    real_t carry = r_zero();
    uint bank = 0u;
    for (uint base = 0u; base < M; base += 2048u) {
        uint i0 = base + tid * 8u;
        real_t a0 = (i0 + 0u < M) ? r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 0u])) : r_zero();
        real_t a1 = (i0 + 1u < M) ? r_add(a0, r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 1u]))) : a0;
        real_t a2 = (i0 + 2u < M) ? r_add(a1, r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 2u]))) : a1;
        real_t a3 = (i0 + 3u < M) ? r_add(a2, r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 3u]))) : a2;
        real_t a4 = (i0 + 4u < M) ? r_add(a3, r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 4u]))) : a3;
        real_t a5 = (i0 + 5u < M) ? r_add(a4, r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 5u]))) : a4;
        real_t a6 = (i0 + 6u < M) ? r_add(a5, r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 6u]))) : a5;
        real_t a7 = (i0 + 7u < M) ? r_add(a6, r_from_f(uintBitsToFloat(d_slot_k[k_off + i0 + 7u]))) : a6;
        real_t pfx, inc, nc;
        wg_scan_both_real_db(a7, sg_id, num_sg, carry, bank, pfx, inc, nc);
        bank ^= 16u;
        if (i0 + 0u < M) d_slot_py[p_off + r_rad + i0 + 1u] = r_add(pfx, a0);
        if (i0 + 1u < M) d_slot_py[p_off + r_rad + i0 + 2u] = r_add(pfx, a1);
        if (i0 + 2u < M) d_slot_py[p_off + r_rad + i0 + 3u] = r_add(pfx, a2);
        if (i0 + 3u < M) d_slot_py[p_off + r_rad + i0 + 4u] = r_add(pfx, a3);
        if (i0 + 4u < M) d_slot_py[p_off + r_rad + i0 + 5u] = r_add(pfx, a4);
        if (i0 + 5u < M) d_slot_py[p_off + r_rad + i0 + 6u] = r_add(pfx, a5);
        if (i0 + 6u < M) d_slot_py[p_off + r_rad + i0 + 7u] = r_add(pfx, a6);
        if (i0 + 7u < M) d_slot_py[p_off + r_rad + i0 + 8u] = inc;
        carry = nc;
    }
    barrier();
    fill_halo_py(p_off, M, r_rad);

    /* Pass 1 (IPT=8 fused boxcar + scan, unscaled -> scaled by inv_W2 in Pass 2!): P0(py) -> P1(aux) */
    if (tid == 0u) d_slot_aux[p_off + r_rad] = r_zero();
    carry = r_zero();
    bank = 0u;
    for (uint base = 0u; base < M; base += 2048u) {
        uint i0 = base + tid * 8u;
        real_t a0 = (i0 + 0u < M) ? r_sub(d_slot_py[p_off + i0 + 0u + W], d_slot_py[p_off + i0 + 0u]) : r_zero();
        real_t a1 = (i0 + 1u < M) ? r_add(a0, r_sub(d_slot_py[p_off + i0 + 1u + W], d_slot_py[p_off + i0 + 1u])) : a0;
        real_t a2 = (i0 + 2u < M) ? r_add(a1, r_sub(d_slot_py[p_off + i0 + 2u + W], d_slot_py[p_off + i0 + 2u])) : a1;
        real_t a3 = (i0 + 3u < M) ? r_add(a2, r_sub(d_slot_py[p_off + i0 + 3u + W], d_slot_py[p_off + i0 + 3u])) : a2;
        real_t a4 = (i0 + 4u < M) ? r_add(a3, r_sub(d_slot_py[p_off + i0 + 4u + W], d_slot_py[p_off + i0 + 4u])) : a3;
        real_t a5 = (i0 + 5u < M) ? r_add(a4, r_sub(d_slot_py[p_off + i0 + 5u + W], d_slot_py[p_off + i0 + 5u])) : a4;
        real_t a6 = (i0 + 6u < M) ? r_add(a5, r_sub(d_slot_py[p_off + i0 + 6u + W], d_slot_py[p_off + i0 + 6u])) : a5;
        real_t a7 = (i0 + 7u < M) ? r_add(a6, r_sub(d_slot_py[p_off + i0 + 7u + W], d_slot_py[p_off + i0 + 7u])) : a6;
        real_t pfx, inc, nc;
        wg_scan_both_real_db(a7, sg_id, num_sg, carry, bank, pfx, inc, nc);
        bank ^= 16u;
        if (i0 + 0u < M) d_slot_aux[p_off + r_rad + i0 + 1u] = r_add(pfx, a0);
        if (i0 + 1u < M) d_slot_aux[p_off + r_rad + i0 + 2u] = r_add(pfx, a1);
        if (i0 + 2u < M) d_slot_aux[p_off + r_rad + i0 + 3u] = r_add(pfx, a2);
        if (i0 + 3u < M) d_slot_aux[p_off + r_rad + i0 + 4u] = r_add(pfx, a3);
        if (i0 + 4u < M) d_slot_aux[p_off + r_rad + i0 + 5u] = r_add(pfx, a4);
        if (i0 + 5u < M) d_slot_aux[p_off + r_rad + i0 + 6u] = r_add(pfx, a5);
        if (i0 + 6u < M) d_slot_aux[p_off + r_rad + i0 + 7u] = r_add(pfx, a6);
        if (i0 + 7u < M) d_slot_aux[p_off + r_rad + i0 + 8u] = inc;
        carry = nc;
    }
    barrier();
    fill_halo_aux(p_off, M, r_rad);

    /* Pass 2 (IPT=8 fused boxcar * inv_W2 + scan): P1(aux) -> P2(py) */
    if (tid == 0u) d_slot_py[p_off + r_rad] = r_zero();
    carry = r_zero();
    bank = 0u;
    for (uint base = 0u; base < M; base += 2048u) {
        uint i0 = base + tid * 8u;
        real_t a0 = (i0 + 0u < M) ? r_mul(r_sub(d_slot_aux[p_off + i0 + 0u + W], d_slot_aux[p_off + i0 + 0u]), inv_W2) : r_zero();
        real_t a1 = (i0 + 1u < M) ? r_add(a0, r_mul(r_sub(d_slot_aux[p_off + i0 + 1u + W], d_slot_aux[p_off + i0 + 1u]), inv_W2)) : a0;
        real_t a2 = (i0 + 2u < M) ? r_add(a1, r_mul(r_sub(d_slot_aux[p_off + i0 + 2u + W], d_slot_aux[p_off + i0 + 2u]), inv_W2)) : a1;
        real_t a3 = (i0 + 3u < M) ? r_add(a2, r_mul(r_sub(d_slot_aux[p_off + i0 + 3u + W], d_slot_aux[p_off + i0 + 3u]), inv_W2)) : a2;
        real_t a4 = (i0 + 4u < M) ? r_add(a3, r_mul(r_sub(d_slot_aux[p_off + i0 + 4u + W], d_slot_aux[p_off + i0 + 4u]), inv_W2)) : a3;
        real_t a5 = (i0 + 5u < M) ? r_add(a4, r_mul(r_sub(d_slot_aux[p_off + i0 + 5u + W], d_slot_aux[p_off + i0 + 5u]), inv_W2)) : a4;
        real_t a6 = (i0 + 6u < M) ? r_add(a5, r_mul(r_sub(d_slot_aux[p_off + i0 + 6u + W], d_slot_aux[p_off + i0 + 6u]), inv_W2)) : a5;
        real_t a7 = (i0 + 7u < M) ? r_add(a6, r_mul(r_sub(d_slot_aux[p_off + i0 + 7u + W], d_slot_aux[p_off + i0 + 7u]), inv_W2)) : a6;
        real_t pfx, inc, nc;
        wg_scan_both_real_db(a7, sg_id, num_sg, carry, bank, pfx, inc, nc);
        bank ^= 16u;
        if (i0 + 0u < M) d_slot_py[p_off + r_rad + i0 + 1u] = r_add(pfx, a0);
        if (i0 + 1u < M) d_slot_py[p_off + r_rad + i0 + 2u] = r_add(pfx, a1);
        if (i0 + 2u < M) d_slot_py[p_off + r_rad + i0 + 3u] = r_add(pfx, a2);
        if (i0 + 3u < M) d_slot_py[p_off + r_rad + i0 + 4u] = r_add(pfx, a3);
        if (i0 + 4u < M) d_slot_py[p_off + r_rad + i0 + 5u] = r_add(pfx, a4);
        if (i0 + 5u < M) d_slot_py[p_off + r_rad + i0 + 6u] = r_add(pfx, a5);
        if (i0 + 6u < M) d_slot_py[p_off + r_rad + i0 + 7u] = r_add(pfx, a6);
        if (i0 + 7u < M) d_slot_py[p_off + r_rad + i0 + 8u] = inc;
        carry = nc;
    }
    barrier();
    fill_halo_py(p_off, M, r_rad);

    /* Pass 3 (IPT=8 fused boxcar + scan, unscaled -> scaled by inv_W2 in OLS reduction!): P2(py) -> P3(aux) */
    if (tid == 0u) d_slot_aux[p_off + r_rad] = r_zero();
    carry = r_zero();
    bank = 0u;
    for (uint base = 0u; base < M; base += 2048u) {
        uint i0 = base + tid * 8u;
        real_t a0 = (i0 + 0u < M) ? r_sub(d_slot_py[p_off + i0 + 0u + W], d_slot_py[p_off + i0 + 0u]) : r_zero();
        real_t a1 = (i0 + 1u < M) ? r_add(a0, r_sub(d_slot_py[p_off + i0 + 1u + W], d_slot_py[p_off + i0 + 1u])) : a0;
        real_t a2 = (i0 + 2u < M) ? r_add(a1, r_sub(d_slot_py[p_off + i0 + 2u + W], d_slot_py[p_off + i0 + 2u])) : a1;
        real_t a3 = (i0 + 3u < M) ? r_add(a2, r_sub(d_slot_py[p_off + i0 + 3u + W], d_slot_py[p_off + i0 + 3u])) : a2;
        real_t a4 = (i0 + 4u < M) ? r_add(a3, r_sub(d_slot_py[p_off + i0 + 4u + W], d_slot_py[p_off + i0 + 4u])) : a3;
        real_t a5 = (i0 + 5u < M) ? r_add(a4, r_sub(d_slot_py[p_off + i0 + 5u + W], d_slot_py[p_off + i0 + 5u])) : a4;
        real_t a6 = (i0 + 6u < M) ? r_add(a5, r_sub(d_slot_py[p_off + i0 + 6u + W], d_slot_py[p_off + i0 + 6u])) : a5;
        real_t a7 = (i0 + 7u < M) ? r_add(a6, r_sub(d_slot_py[p_off + i0 + 7u + W], d_slot_py[p_off + i0 + 7u])) : a6;
        real_t pfx, inc, nc;
        wg_scan_both_real_db(a7, sg_id, num_sg, carry, bank, pfx, inc, nc);
        bank ^= 16u;
        if (i0 + 0u < M) d_slot_aux[p_off + r_rad + i0 + 1u] = r_add(pfx, a0);
        if (i0 + 1u < M) d_slot_aux[p_off + r_rad + i0 + 2u] = r_add(pfx, a1);
        if (i0 + 2u < M) d_slot_aux[p_off + r_rad + i0 + 3u] = r_add(pfx, a2);
        if (i0 + 3u < M) d_slot_aux[p_off + r_rad + i0 + 4u] = r_add(pfx, a3);
        if (i0 + 4u < M) d_slot_aux[p_off + r_rad + i0 + 5u] = r_add(pfx, a4);
        if (i0 + 5u < M) d_slot_aux[p_off + r_rad + i0 + 6u] = r_add(pfx, a5);
        if (i0 + 6u < M) d_slot_aux[p_off + r_rad + i0 + 7u] = r_add(pfx, a6);
        if (i0 + 7u < M) d_slot_aux[p_off + r_rad + i0 + 8u] = inc;
        carry = nc;
    }
    barrier();
    fill_halo_aux(p_off, M, r_rad);

    /* Final fused OLS / GBAW reduction reading P3(aux) * inv_W2 + y(k) */
    bool do_ols = (!is_gbaw || need_amp);
    real_t correction = r_from_pair(pc.c0_a, pc.c0_b);
    real_t model_mult = r_from_pair(pc.c1_a, pc.c1_b);

    real_t loc_Sxx = r_zero(), loc_Sxy = r_zero();
    real_t loc_res = r_zero(), loc_ref = r_zero();
    float  loc_min = 1e30f, loc_max = -1e30f;

    for (uint j = tid; j < M; j += 256u) {
        real_t box3 = r_mul(r_sub(d_slot_aux[p_off + j + W], d_slot_aux[p_off + j]), inv_W2);
        float yf = uintBitsToFloat(d_slot_k[k_off + j]);
        real_t sm = r_sub(box3, r_mul_f(correction, yf));
        if (is_gbaw) sm = r_mul(sm, model_mult);
        if (do_ols) {
            loc_Sxx = r_add(loc_Sxx, r_sqr(sm));
            loc_Sxy = r_add(loc_Sxy, r_mul_f(sm, yf));
        }
        if (need_amp) {
            float smf = r_to_f(sm);
            loc_min = min(loc_min, smf);
            loc_max = max(loc_max, smf);
        }
        if (is_gbaw) {
            real_t yv = r_from_f(yf);
            real_t dd = r_sub(yv, sm);
            real_t ss = r_add(yv, sm);
            loc_res = r_add(loc_res, r_sqr(dd));
            loc_ref = r_add(loc_ref, r_sqr(ss));
        }
    }
"""
        + _glsl_gb_reduce_to_t0()
        + _glsl_gb_finalize_thread0()
        + """
    if (tid == 0u) {
        bool out_ok  = (s_flag != 0u);
        float out_p  = s_f_red[0];
        float out_st = s_f_red[1];
        float out_am = s_f_red[2];
        if (exec_mode == 0u) {
            d_power[pc.batch_off + slot] = (out_ok && f_is_finite(out_p)) ? out_p : 0.0f;
        } else if (exec_mode == 1u) {
            uint dst = pc.batch_off + slot;
            real_t f0    = r_from_pair(pc.f0_a, pc.f0_b);
            real_t fstep = r_from_pair(pc.fstep_a, pc.fstep_b);
            real_t freq  = r_peak_freq(f0, fstep, d_peak_meta[dst]);
            d_eval_keys[dst] = out_ok ? float_to_desc_u32(out_st) : 0xFFFFFFFFu;
            d_eval_vals[dst] = dst;
            uvec2 fq = r_pack_pair(freq);
            d_eval_res[dst * 2u + 0u] = uvec4(fq.x, fq.y, floatBitsToUint(out_p), floatBitsToUint(out_st));
            d_eval_res[dst * 2u + 1u] = uvec4(floatBitsToUint(out_am), 0u, out_ok ? 1u : 0u, 0u);
        } else {
            d_bs_cand[slot * 2u + 0u] = uvec4(floatBitsToUint(out_p), floatBitsToUint(out_st), floatBitsToUint(out_am), 0u);
            d_bs_cand[slot * 2u + 1u] = uvec4(out_ok ? 1u : 0u, 1u, 0u, 0u);
        }
    }
}
"""
    )


def _gen_binsearch_step_shader(prec: str) -> str:
    hdr = glsl_header(prec, subgroups=False)
    df_block = glsl_df_math() if prec == "df" else ""
    return (
        hdr
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;
"""
        + df_block
        + """
bool f_is_finite(float v) { return (floatBitsToUint(v) & 0x7f800000u) != 0x7f800000u; }
uint float_to_desc_u32(float v) {
    if (!f_is_finite(v)) return 0xFFFFFFFFu;
    uint bits = floatBitsToUint(v);
    uint mask = ((bits & 0x80000000u) != 0u) ? 0xFFFFFFFFu : 0x80000000u;
    return ~(bits ^ mask);
}
"""
        + _glsl_real_ops(prec, include_shuffle=False, include_transcendentals=False)
        + _glsl_push_constants()
        + """
layout(std430, binding = 0) readonly  buffer PeakInBuf  { uvec2 d_peak_meta[]; };
layout(std430, binding = 1) buffer BsStateBuf { uvec4 d_bs_state[]; };
layout(std430, binding = 2) readonly  buffer BsCandBuf  { uvec4 d_bs_cand[]; };
layout(std430, binding = 3) writeonly buffer OutKeyBuf  { uint  d_eval_keys[]; };
layout(std430, binding = 4) writeonly buffer OutValBuf  { uint  d_eval_vals[]; };
layout(std430, binding = 5) writeonly buffer OutResBuf  { uvec4 d_eval_res[]; };

void main() {
    uint slot = gl_GlobalInvocationID.x;
    if (slot >= pc.count) return;

    uint dst = pc.batch_off + slot;
    bool rank_by_p = (pc.flags & 64u) != 0u;
    uint st = pc.bs_step;

    if (st == 0xFFu) {
        real_t f0    = r_from_pair(pc.f0_a, pc.f0_b);
        real_t fstep = r_from_pair(pc.fstep_a, pc.fstep_b);
        real_t df_in = r_from_pair(pc.df_a, pc.df_b);
        real_t freq  = r_peak_freq(f0, fstep, d_peak_meta[dst]);
        uvec2 fq = r_pack_pair(freq);
        uvec2 sq = r_pack_pair(df_in);
        d_bs_state[slot * 3u + 0u] = uvec4(fq.x, fq.y, sq.x, sq.y);
        d_bs_state[slot * 3u + 1u] = uvec4(0u, 0u, 0u, 0u);
        d_bs_state[slot * 3u + 2u] = uvec4(floatBitsToUint(-1e30f), 2u, fq.x, fq.y);
        return;
    }

    uvec4 st0 = d_bs_state[slot * 3u + 0u];
    uvec4 st1 = d_bs_state[slot * 3u + 1u];
    uvec4 st2 = d_bs_state[slot * 3u + 2u];

    real_t best_freq = r_unpack_pair(st0.xy);
    real_t step_sz   = r_unpack_pair(st0.zw);
    float  best_rank = uintBitsToFloat(st2.x);
    bool   best_ok   = (st2.y & 1u) != 0u;
    bool   was_act   = (st2.y & 2u) != 0u;
    real_t cur_freq  = r_unpack_pair(st2.zw);

    if (was_act) {
        uvec4 c0 = d_bs_cand[slot * 2u + 0u];
        uvec4 c1 = d_bs_cand[slot * 2u + 1u];
        bool  c_ok = (c1.x != 0u);
        float c_p  = uintBitsToFloat(c0.x);
        float c_st = uintBitsToFloat(c0.y);
        float crk  = rank_by_p ? c_p : c_st;

        if (st == 0u) {
            best_ok   = c_ok;
            st1       = c_ok ? c0 : uvec4(0u);
            best_rank = c_ok ? crk : -1e30f;
        } else if (st <= 24u) {
            if (c_ok && f_is_finite(crk) && crk > best_rank) {
                best_rank = crk;
                best_freq = cur_freq;
                st1       = c0;
                best_ok   = true;
            }
        } else if (c_ok) {
            st1 = c0;
        }
    }

    if ((st == 24u && rank_by_p) || st == 25u) {
        d_eval_keys[dst] = best_ok ? float_to_desc_u32(best_rank) : 0xFFFFFFFFu;
        d_eval_vals[dst] = dst;
        uvec2 fq = r_pack_pair(best_freq);
        d_eval_res[dst * 2u + 0u] = uvec4(fq.x, fq.y, best_ok ? st1.x : 0u, best_ok ? st1.y : 0u);
        d_eval_res[dst * 2u + 1u] = uvec4(best_ok ? st1.z : 0u, best_ok ? st1.w : 0u, best_ok ? 1u : 0u, 0u);
        return;
    }

    real_t next_freq = best_freq;
    bool   next_act  = false;
    if (st == 24u) {
        next_freq = best_freq;
        next_act  = best_ok;
    } else if ((st & 1u) == 0u) {
        step_sz   = r_mul_f(step_sz, 0.5f);
        next_freq = r_sub(best_freq, step_sz);
        next_act  = r_gt_zero(next_freq);
    } else {
        next_freq = r_add(best_freq, step_sz);
        next_act  = r_gt_zero(next_freq);
    }

    uvec2 bf = r_pack_pair(best_freq);
    uvec2 ss = r_pack_pair(step_sz);
    uvec2 nf = r_pack_pair(next_freq);
    uint flags_y = (best_ok ? 1u : 0u) | (next_act ? 2u : 0u);
    d_bs_state[slot * 3u + 0u] = uvec4(bf.x, bf.y, ss.x, ss.y);
    d_bs_state[slot * 3u + 1u] = st1;
    d_bs_state[slot * 3u + 2u] = uvec4(floatBitsToUint(best_rank), flags_y, nf.x, nf.y);
}
"""
    )


def _gen_eval_peak_gather_topk() -> str:
    hdr = glsl_header(None)
    return (
        hdr
        + """
layout(constant_id = 0) const uint WG_SIZE = 256u;
layout(local_size_x_id = 0, local_size_y = 1, local_size_z = 1) in;

layout(std430, binding = 0) readonly  buffer HdrBuf { uint  d_hdr[]; };
layout(std430, binding = 1) readonly  buffer KeyBuf { uint  d_keys[]; };
layout(std430, binding = 2) readonly  buffer ValBuf { uint  d_vals[]; };
layout(std430, binding = 3) readonly  buffer ResBuf { uvec4 d_res[]; };
layout(std430, binding = 4) writeonly buffer OutBuf { uvec4 d_out[]; };

layout(push_constant) uniform PC {
    uint max_k;
    uint max_cap;
} pc;

void main() {
    uint idx = gl_GlobalInvocationID.x;
    if (idx >= pc.max_k) return;
    if (d_hdr[1] != 0u) return;
    uint count = min(d_hdr[0], pc.max_cap);
    if (idx >= count) return;
    uint orig = d_vals[idx];
    d_out[idx * 2u + 0u] = d_res[orig * 2u + 0u];
    d_out[idx * 2u + 1u] = d_res[orig * 2u + 1u];
}
"""
    )


def generate_eval_shaders() -> dict[str, dict]:
    shaders: dict[str, dict] = {}
    for prec in ("df", "d"):
        is_df = prec == "df"
        for ver_tag, modern_vk13, target_env in (("vk11", False, "vulkan1.1"), ("vk13", True, "vulkan1.3")):
            shaders[f"eval_bls_smem_{prec}_{ver_tag}"] = {
                "source": _gen_bls_smem_shader(prec, modern_vk13, dense=False),
                "target_env": target_env,
                "check_nocontract": is_df,
                "opt_level": "light_opt",
            }
            shaders[f"eval_bls_dense_smem_{prec}_{ver_tag}"] = {
                "source": _gen_bls_smem_shader(prec, modern_vk13, dense=True),
                "target_env": target_env,
                "check_nocontract": is_df,
                "opt_level": "light_opt",
            }
            shaders[f"eval_gb_smem_{prec}_{ver_tag}"] = {
                "source": _gen_gb_smem_shader(prec, modern_vk13),
                "target_env": target_env,
                "check_nocontract": is_df,
                "opt_level": "light_opt",
            }
            shaders[f"eval_sort_global_{prec}_{ver_tag}"] = {
                "source": _gen_sort_global_shader(prec, modern_vk13),
                "target_env": target_env,
                "check_nocontract": is_df,
                "opt_level": "light_opt",
            }
            shaders[f"eval_bls_scan_global_{prec}_{ver_tag}"] = {
                "source": _gen_bls_scan_global_shader(prec, modern_vk13),
                "target_env": target_env,
                "check_nocontract": is_df,
                "opt_level": "light_opt",
            }
            shaders[f"eval_bls_dense_global_{prec}_{ver_tag}"] = {
                "source": _gen_bls_dense_global_shader(prec, modern_vk13),
                "target_env": target_env,
                "check_nocontract": is_df,
                "opt_level": "light_opt",
            }
            shaders[f"eval_gb_conv_global_{prec}_{ver_tag}"] = {
                "source": _gen_gb_conv_global_shader(prec, modern_vk13),
                "target_env": target_env,
                "check_nocontract": is_df,
                "opt_level": "light_opt",
            }
        shaders[f"eval_binsearch_step_{prec}"] = {
            "source": _gen_binsearch_step_shader(prec),
            "target_env": "vulkan1.1",
            "check_nocontract": is_df,
            "opt_level": "light_opt",
        }
    shaders["eval_peak_gather_topk"] = {
        "source": _gen_eval_peak_gather_topk(),
        "target_env": "vulkan1.1",
        "check_nocontract": False,
        "opt_level": "light_opt",
    }
    return shaders
