#ifndef TLS_VK_PLANNER_H
#define TLS_VK_PLANNER_H

/* Plain C23 Hardware-Generalized GPU/CPU Block-Size & Super-Chunk Planner.
 * Zero GPU-model-specific constants; strictly enforces per-stream memory budget
 * of 75% of max device memory / num_streams and safe_max_alloc_bytes(). */

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

#include "common/vk_device.h"
#include "nufft/vk_nufft1.h"

typedef struct VkGpuPlanChoice {
    int N_block;
    int nfft;
    int nout;
    int w;
    int B_total;
    int B_chunk;
    size_t plan_max_bs;
    size_t slot_budget_bytes;
    size_t required_min_bytes;
    bool fits_budget;
    bool use_flat;
    int flat_N_w;
    int flat_N_y;
    int flat_nout_w;
    int flat_nout_y;
    int flat_m0;
    VkPswfMode mode;
} VkGpuPlanChoice;

static inline int vk_kernel_width_for(VkPrecKind prec, VkPswfMode mode) {
    bool m43 = (mode == VK_PSWF43);
    switch (prec) {
        case VK_PREC_HALF:
            return m43 ? 5 : 4;
        case VK_PREC_FLOAT:
            return m43 ? 9 : 8;
        case VK_PREC_DF:
            return m43 ? 16 : 14;
        case VK_PREC_DOUBLE:
            return m43 ? 18 : 16;
    }
    return 9;
}

static inline size_t vk_complex_bytes_for(VkPrecKind prec) {
    switch (prec) {
        case VK_PREC_HALF:
            return 4u;
        case VK_PREC_FLOAT:
            return 8u;
        case VK_PREC_DF:
            return 16u;
        case VK_PREC_DOUBLE:
            return 16u;
    }
    return 8u;
}

static inline size_t vk_scalar_bytes_for(VkPrecKind prec) {
    switch (prec) {
        case VK_PREC_HALF:
            return 2u;
        case VK_PREC_FLOAT:
            return 4u;
        case VK_PREC_DF:
            return 8u;
        case VK_PREC_DOUBLE:
            return 8u;
    }
    return 4u;
}

static inline size_t vk_dev_out_bytes_for(VkPrecKind prec) { return (prec == VK_PREC_HALF || prec == VK_PREC_FLOAT) ? 4u : 8u; }

static inline size_t vk_solve_real_bytes_for(VkPrecKind prec) { return (prec == VK_PREC_HALF || prec == VK_PREC_FLOAT) ? 4u : 8u; }

static inline size_t vk_pow2_floor_sz(size_t v) {
    if (v == 0u) return 1u;
    size_t p = 1u;
    while ((p << 1) <= v && (p << 1) > p) p <<= 1;
    return p;
}

static inline int vk_env_int_or(const char* name, int fallback) {
    const char* v = getenv(name);
    if (v && v[0] != '\0') {
        int parsed = atoi(v);
        if (parsed >= 0) return parsed;
    }
    return fallback;
}

typedef struct VkChunkMemoryFit {
    bool fits;
    int B_chunk;
    size_t plan_max_bs;
    size_t fixed_plus_plan;
    size_t bytes_per_blk;
} VkChunkMemoryFit;

static inline VkChunkMemoryFit vk_evaluate_chunk_memory(int Nf, int M, int degree, bool is_ihs, bool has_cond, VkPswfMode mode, VkPrecKind prec, int N_block,
                                                        const VkDeviceFftConfig* dev_cfg, size_t slot_budget) {
    VkChunkMemoryFit fit = {0};
    int nfft = 2 * N_block;
    int nout = vk_nufft1_nout(N_block, mode);
    int w = vk_kernel_width_for(prec, mode);
    int B_total = (Nf + nout - 1) / nout;
    if (B_total < 1) B_total = 1;

    size_t cbytes = vk_complex_bytes_for(prec);
    size_t sbytes = vk_scalar_bytes_for(prec);
    size_t xbytes = 8u;
    size_t obytes = vk_dev_out_bytes_for(prec);
    size_t max_alloc = vk_device_safe_max_alloc_bytes(dev_cfg);

    size_t x_al = ((size_t)M * xbytes + 63u) & ~(size_t)63u;
    size_t w_al = ((size_t)M * sbytes + 63u) & ~(size_t)63u;
    size_t in_bytes = is_ihs ? (x_al + (size_t)M * sbytes) : (x_al + w_al + (size_t)M * sbytes);
    size_t out_bytes = (size_t)Nf * obytes;
    size_t cond_bytes = (!is_ihs && has_cond) ? out_bytes : 0u;

    size_t per_pt = 4u + sbytes + cbytes + (size_t)w * sbytes;
    size_t plan_pt_bytes = (size_t)M * per_pt * 3u + (size_t)nout * (sbytes * 2u + 4u);

    size_t fft_elem_bytes = (size_t)nfft * cbytes;
    size_t three_pass_min_nfft = (prec == VK_PREC_DOUBLE || prec == VK_PREC_DF) ? ((size_t)1u << 19) : ((size_t)1u << 20);
    size_t scratch_mult = ((size_t)nfft >= three_pass_min_nfft) ? 3u : 2u;
    size_t eff_l2 = vk_device_effective_l2_bytes(dev_cfg);
    size_t a_b = (scratch_mult * fft_elem_bytes > eff_l2) ? (scratch_mult * fft_elem_bytes) : eff_l2;
    size_t s_b = (scratch_mult * fft_elem_bytes > slot_budget / 6u) ? (scratch_mult * fft_elem_bytes) : (slot_budget / 6u);
    if (s_b > max_alloc / 2u) s_b = max_alloc / 2u;
    size_t plan_fft_budget = (a_b < s_b) ? a_b : s_b;
    size_t plan_bs = plan_fft_budget / (scratch_mult * fft_elem_bytes > 0u ? scratch_mult * fft_elem_bytes : 1u);
    if (plan_bs < 2u) plan_bs = 2u;
    if (plan_bs > 512u) plan_bs = 512u;
    if (prec == VK_PREC_HALF && (plan_bs & 1u)) ++plan_bs;
    size_t plan_fft_bytes = scratch_mult * plan_bs * fft_elem_bytes;

    size_t fixed_total = in_bytes + out_bytes + cond_bytes + plan_pt_bytes + plan_fft_bytes;
    fit.plan_max_bs = plan_bs;
    fit.fixed_plus_plan = fixed_total;

    size_t src_per_blk = (is_ihs ? 1u : 2u) * (size_t)M * cbytes;
    size_t trig_per_blk = (is_ihs ? 1u : (size_t)(3 * degree)) * (size_t)nout * cbytes;
    size_t acc_per_blk = (is_ihs && degree > 1) ? ((size_t)nout * obytes) : 0u;
    size_t scr_per_blk = 0u;
    if (!is_ihs && degree > 5) {
        size_t ipb = (prec == VK_PREC_HALF) ? (size_t)(nout >> 1) : (size_t)nout;
        size_t ipb_pad = (ipb + 31u) & ~(size_t)31u;
        scr_per_blk = 2u * (size_t)(2 * degree - 1) * ipb_pad * vk_solve_real_bytes_for(prec);
    }

    size_t per_blk_total = src_per_blk + trig_per_blk + acc_per_blk + scr_per_blk;
    size_t max_single = src_per_blk;
    if (trig_per_blk > max_single) max_single = trig_per_blk;
    if (acc_per_blk > max_single) max_single = acc_per_blk;
    if (scr_per_blk > max_single) max_single = scr_per_blk;
    fit.bytes_per_blk = per_blk_total;

    if (in_bytes > max_alloc || out_bytes > max_alloc || fixed_total >= slot_budget || max_single > max_alloc) {
        fit.fits = false;
        return fit;
    }

    size_t avail = slot_budget - fixed_total;
    if (per_blk_total > avail) {
        fit.fits = false;
        return fit;
    }

    size_t b_chunk = (size_t)B_total;
    size_t b_by_bud = avail / (per_blk_total > 0u ? per_blk_total : 1u);
    size_t b_by_all = max_alloc / (max_single > 0u ? max_single : 1u);
    if (b_by_bud < b_chunk) b_chunk = b_by_bud;
    if (b_by_all < b_chunk) b_chunk = b_by_all;
    if (b_chunk == 0u) {
        fit.fits = false;
        return fit;
    }
    if (prec == VK_PREC_HALF && b_chunk < (size_t)B_total && b_chunk > 1u && (b_chunk & 1u)) {
        --b_chunk;
    }
    fit.B_chunk = (int)(b_chunk > 0u ? b_chunk : 1u);
    fit.fits = true;
    return fit;
}

static inline double vk_eval_fp64_alu_mult(VkPrecKind prec, double fp64_to_fp32_ratio) {
    if (prec == VK_PREC_DOUBLE && fp64_to_fp32_ratio > 0.0 && fp64_to_fp32_ratio < 0.45) {
        double m = sqrt(0.5 / fp64_to_fp32_ratio);
        if (m < 1.0) m = 1.0;
        if (m > 3.0) m = 3.0;
        return m;
    }
    return 1.0;
}

static inline double vk_eval_fft_pass_mult(const VkDeviceFftConfig* dev_cfg, VkPrecKind prec, size_t nfft, bool* out_is_single_pass) {
    size_t smem_elem_bytes = (prec == VK_PREC_HALF) ? 8u : vk_complex_bytes_for(prec);
    size_t smem_usable = dev_cfg->local_mem_size - (dev_cfg->local_mem_size / 16u);
    size_t sp_nfft = 2048u;
    if (dev_cfg->has_native_local_mem && smem_usable >= 4096u) {
        size_t sp_cap = (smem_elem_bytes <= 8u && smem_usable >= 32768u) ? 16384u : 8192u;
        sp_nfft = vk_pow2_floor_sz(smem_usable / smem_elem_bytes) * 2u;
        if (sp_nfft < 1024u) sp_nfft = 1024u;
        if (sp_nfft > sp_cap) sp_nfft = sp_cap;
    }
    if (out_is_single_pass) *out_is_single_pass = (nfft <= sp_nfft);
    size_t three_pass_nfft = (prec == VK_PREC_DOUBLE || prec == VK_PREC_DF) ? ((size_t)1u << 19) : ((size_t)1u << 20);
    if (nfft >= three_pass_nfft) return 1.85;
    if (nfft > 4u * sp_nfft) return 1.40;
    if (nfft > sp_nfft) return 1.12;
    /* Max single-pass FFT saturates SMEM per workgroup and restricts active waves per CU */
    if (dev_cfg->is_gpu && nfft == sp_nfft && smem_elem_bytes <= 8u) return 1.38;
    return 1.0;
}

static inline double vk_eval_gpu_block_cost(int Nf, int M, int degree, bool is_ihs, VkPswfMode mode, VkPrecKind prec, int N_block, int B_chunk,
                                            const VkDeviceFftConfig* dev_cfg, int num_slots, double fp64_to_fp32_ratio) {
    int nout = vk_nufft1_nout(N_block, mode);
    int nfft = 2 * N_block;
    int log_nfft = 0;
    while ((1 << log_nfft) < nfft) ++log_nfft;
    int w = vk_kernel_width_for(prec, mode);
    double B = ceil((double)Nf / (double)nout);
    double B_chk = (B_chunk > 0) ? (double)B_chunk : B;
    if (B_chk > B) B_chk = B;
    double n_chunks = ceil(B / B_chk);
    double n_exec = is_ihs ? (double)degree : (double)(3 * degree);
    double n_factors = is_ihs ? (double)degree : (double)(2 * degree);

    double prec_bytes = (double)vk_complex_bytes_for(prec);
    double fp64_alu_mult = vk_eval_fp64_alu_mult(prec, fp64_to_fp32_ratio);
    bool is_sp = false;
    double fft_pass_mult = vk_eval_fft_pass_mult(dev_cfg, prec, (size_t)nfft, &is_sp);
    double fft_prec_scale =
        (prec == VK_PREC_HALF) ? (((double)nfft * prec_bytes > (double)vk_device_effective_l2_bytes(dev_cfg)) ? 0.65 : 0.90) : (prec_bytes / 8.0);

    double l2_bytes = (double)vk_device_effective_l2_bytes(dev_cfg);
    double active_bs = is_ihs ? B_chk : fmin(B_chk * 2.0, 4.0);
    double fft_work_bytes = active_bs * (double)nfft * ((prec == VK_PREC_HALF) ? 8.0 : prec_bytes);
    double trig_work_bytes = (is_ihs ? 1.0 : (double)(3 * degree)) * B_chk * (double)nout * prec_bytes;
    double l2_ratio = (l2_bytes > 0.0) ? ((fft_work_bytes + 0.5 * trig_work_bytes) / l2_bytes) : 0.0;
    double dram_mult = (l2_ratio > 0.85) ? (1.0 + 0.35 * fmin(4.0, l2_ratio - 0.85)) : 1.0;

    double fft_cost = n_exec * B * (double)nfft * (0.045 + 0.008 * (double)log_nfft) * fft_pass_mult * fft_prec_scale * dram_mult * fp64_alu_mult;

    double spread_alu =
        (((prec == VK_PREC_FLOAT || prec == VK_PREC_HALF) && dev_cfg->has_atomic_f32) || (prec == VK_PREC_DOUBLE && dev_cfg->has_atomic_f64)) ? 0.65 : 1.0;
    /* Point metadata load amortizes over B_chk; atomic/register accumulation scales per batch item */
    double spread_cost = n_exec * (n_chunks * (double)M * (0.8 + 0.15 * (double)w) + B * (double)M * (double)w * 0.18) * fp64_alu_mult * spread_alu * dram_mult;

    double phase_beta = (prec == VK_PREC_DF) ? 1.8 : ((prec == VK_PREC_DOUBLE) ? (1.0 * fp64_alu_mult) : 0.65);
    double phase_cost = n_factors * B * (double)M * phase_beta;
    double chunk_pre_cost = n_chunks * n_factors * ((double)M * (prec == VK_PREC_DOUBLE ? 2.5 : 0.6) + 800.0);
    double solve_cost = (is_ihs ? 0.08 : 0.22 * (double)degree) * B * (double)nout * (prec_bytes / 8.0) * dram_mult * fp64_alu_mult;

    int slot_div = (num_slots > 0) ? num_slots : 1;
    if (slot_div > 4) slot_div = 4;
    double cus_per_slot = (double)dev_cfg->max_compute_units / (double)slot_div;
    if (cus_per_slot < 4.0) cus_per_slot = 4.0;
    double eff_bs = B_chk * (is_ihs ? 1.0 : 1.5);
    double occ_pen = 1.0;
    if (dev_cfg->is_gpu && is_sp && eff_bs < cus_per_slot) {
        /* Single-pass FFT launches 1 WG per batch item; small B under-utilizes wide CUs */
        occ_pen = 1.0 + 0.35 * ((cus_per_slot - eff_bs) / cus_per_slot);
    } else if (dev_cfg->is_gpu && B > 1.0 && eff_bs < cus_per_slot) {
        occ_pen = 1.0 + 0.10 * ((cus_per_slot - eff_bs) / cus_per_slot);
    }

    double launch_overhead = n_exec * n_chunks * 500.0;
    return (fft_cost + spread_cost + phase_cost + solve_cost + launch_overhead) * occ_pen + chunk_pre_cost;
}

static inline size_t vk_estimate_flat_plan_bytes(VkPrecKind prec, int N_block, int M, int w, size_t max_bs) {
    size_t cbytes = vk_complex_bytes_for(prec);
    size_t sbytes = vk_scalar_bytes_for(prec);
    size_t nfft = (size_t)(2 * N_block);
    size_t fft_bytes = max_bs * nfft * cbytes;
    size_t part_cap = ((size_t)8u << 20);
    size_t part_bytes = (fft_bytes < part_cap) ? fft_bytes : part_cap;
    size_t bkt_bytes = 2u * (size_t)M * (8u + cbytes + (size_t)w * sbytes) + (nfft / 64u) * 8u;
    return fft_bytes + part_bytes + bkt_bytes + (size_t)w * 256u * sbytes;
}

static inline bool vk_evaluate_flat_memory(int Nf, int M, int degree, bool has_cond, VkPswfMode mode, VkPrecKind prec, int N_w, int N_y,
                                           const VkDeviceFftConfig* dev_cfg, size_t slot_budget, size_t* out_req_bytes) {
    int nout_w = vk_nufft1_nout(N_w, mode);
    int nout_y = vk_nufft1_nout(N_y, mode);
    size_t cbytes = vk_complex_bytes_for(prec);
    size_t sbytes = vk_scalar_bytes_for(prec);
    size_t obytes = vk_dev_out_bytes_for(prec);
    size_t rbytes = vk_solve_real_bytes_for(prec);
    size_t max_alloc = vk_device_safe_max_alloc_bytes(dev_cfg);
    size_t cap_lim = (slot_budget < max_alloc) ? slot_budget : max_alloc;

    size_t in_bytes = (size_t)M * sbytes * 3u + 192u;
    size_t src_bytes = 2u * (size_t)M * cbytes;
    size_t trig_bytes = ((size_t)nout_w + (size_t)nout_y) * cbytes;
    size_t out_bytes = (size_t)Nf * obytes;
    size_t cond_bytes = has_cond ? out_bytes : 0u;
    size_t items_pad = ((size_t)Nf + 63u) & ~(size_t)63u;
    size_t scr_bytes = (degree >= 6) ? (2u * (size_t)(2 * degree - 1) * items_pad * rbytes) : 0u;

    int w = vk_kernel_width_for(prec, mode);
    size_t max_bs_w = (N_w == N_y) ? 2u : 1u;
    size_t plan_w = vk_estimate_flat_plan_bytes(prec, N_w, M, w, max_bs_w);
    size_t plan_y = (N_w == N_y) ? 0u : vk_estimate_flat_plan_bytes(prec, N_y, M, w, 1u);

    size_t req = in_bytes + src_bytes + trig_bytes + out_bytes + cond_bytes + scr_bytes + plan_w + plan_y;
    if (out_req_bytes) *out_req_bytes = req;
    if (trig_bytes > cap_lim || scr_bytes > cap_lim) return false;
    return req <= slot_budget;
}

static inline double vk_eval_gpu_flat_cost(int Nf, int M, int degree, VkPswfMode mode, VkPrecKind prec, int N_w, int N_y, const VkDeviceFftConfig* dev_cfg,
                                           double fp64_to_fp32_ratio) {
    int w = vk_kernel_width_for(prec, mode);
    int nfft_w = 2 * N_w;
    int nfft_y = 2 * N_y;
    int log_w = 0, log_y = 0;
    while ((1 << log_w) < nfft_w) ++log_w;
    while ((1 << log_y) < nfft_y) ++log_y;

    double prec_bytes = (double)vk_complex_bytes_for(prec);
    double fp64_alu_mult = vk_eval_fp64_alu_mult(prec, fp64_to_fp32_ratio);
    double mw = vk_eval_fft_pass_mult(dev_cfg, prec, (size_t)nfft_w, nullptr);
    double my = vk_eval_fft_pass_mult(dev_cfg, prec, (size_t)nfft_y, nullptr);

    double l2_bytes = (double)vk_device_effective_l2_bytes(dev_cfg);
    double fft_w_bytes = (double)nfft_w * prec_bytes;
    double trig_bytes = (double)(vk_nufft1_nout(N_w, mode) + vk_nufft1_nout(N_y, mode)) * prec_bytes;
    double total_ratio = (l2_bytes > 0.0) ? ((fft_w_bytes + trig_bytes) / l2_bytes) : 1.0;
    double l2_spill = (l2_bytes > 0.0) ? (fft_w_bytes / l2_bytes) : 1.0;
    double dram_mult = (total_ratio > 0.75) ? (1.0 + 1.4 * fmin(6.0, total_ratio - 0.75)) : 1.0;
    /* Flat solve reads strided harmonic offsets h*k across [0, flat_nout_w), amplifying cache misses with degree */
    double solve_spill = 1.6 + 0.45 * (double)degree * fmin(6.0, (l2_bytes > 0.0) ? (trig_bytes / (0.15 * l2_bytes)) : 1.0);
    if (l2_spill > 0.5) solve_spill += 1.5 * fmin(4.0, l2_spill);

    double fft_w_prec = (prec == VK_PREC_HALF) ? (((double)nfft_w * prec_bytes > l2_bytes) ? 0.65 : 0.90) : (prec_bytes / 8.0);
    double fft_cost = ((double)nfft_w * (0.045 + 0.008 * (double)log_w) * mw + (double)nfft_y * (0.045 + 0.008 * (double)log_y) * my) * dram_mult * fft_w_prec *
                      fp64_alu_mult;
    double spread_alu =
        (((prec == VK_PREC_FLOAT || prec == VK_PREC_HALF) && dev_cfg->has_atomic_f32) || (prec == VK_PREC_DOUBLE && dev_cfg->has_atomic_f64)) ? 0.65 : 1.0;
    double n_set = (N_w == N_y) ? 1.0 : 2.0;
    double spread_cost = 2.0 * (double)M * (double)w * (0.45 * fp64_alu_mult * spread_alu) * dram_mult;
    double phase_beta = (prec == VK_PREC_DF) ? 1.8 : ((prec == VK_PREC_DOUBLE) ? (1.0 * fp64_alu_mult) : 0.65);
    double phase_cost = n_set * (double)M * phase_beta;
    double pre_cost = n_set * ((double)M * (prec == VK_PREC_DOUBLE ? 2.5 : 0.8) + 2000.0);
    double solve_cost = 0.22 * (double)degree * (double)Nf * solve_spill * (prec_bytes / 8.0) * fp64_alu_mult;
    return fft_cost + spread_cost + phase_cost + solve_cost + pre_cost + 1500.0;
}

static inline VkGpuPlanChoice vk_choose_gpu_periodogram_plan_ex(int Nf, int M, int degree, bool is_ihs, bool has_cond, VkPswfMode mode, VkPrecKind prec,
                                                                const VkDeviceFftConfig* dev_cfg, int num_slots, double fp64_to_fp32_ratio, double f0,
                                                                double df) {
    VkGpuPlanChoice out = {0};
    out.mode = mode;
    out.w = vk_kernel_width_for(prec, mode);
    out.slot_budget_bytes = vk_device_per_stream_mem_budget(dev_cfg, (size_t)(num_slots > 0 ? num_slots : 1));

    int max_blk_limit = (prec == VK_PREC_HALF || prec == VK_PREC_FLOAT) ? (1 << 23) : (1 << 22);
    int forced = vk_env_int_or("TLS_VK_BLOCK_SIZE", 0);
    int best_block = 512;
    double best_cost = 0.0;
    VkChunkMemoryFit best_fit = {0};
    bool found_any = false;

    if (forced >= 512 && forced <= max_blk_limit && (forced & (forced - 1)) == 0) {
        best_block = forced;
        best_fit = vk_evaluate_chunk_memory(Nf, M, degree, is_ihs, has_cond, mode, prec, best_block, dev_cfg, out.slot_budget_bytes);
        found_any = best_fit.fits;
        best_cost = vk_eval_gpu_block_cost(Nf, M, degree, is_ihs, mode, prec, best_block, best_fit.B_chunk, dev_cfg, num_slots, fp64_to_fp32_ratio);
    } else {
        int max_cand = 512;
        while (max_cand < max_blk_limit && vk_nufft1_nout(max_cand, mode) < Nf) max_cand <<= 1;
        for (int cand = 512; cand <= max_cand; cand <<= 1) {
            VkChunkMemoryFit fit = vk_evaluate_chunk_memory(Nf, M, degree, is_ihs, has_cond, mode, prec, cand, dev_cfg, out.slot_budget_bytes);
            if (!fit.fits) {
                if (!found_any) {
                    best_block = cand;
                    best_fit = fit;
                }
                continue;
            }
            double c = vk_eval_gpu_block_cost(Nf, M, degree, is_ihs, mode, prec, cand, fit.B_chunk, dev_cfg, num_slots, fp64_to_fp32_ratio);
            if (!found_any || c < best_cost) {
                found_any = true;
                best_cost = c;
                best_block = cand;
                best_fit = fit;
            }
        }
    }

    out.N_block = best_block;
    out.nfft = 2 * best_block;
    out.nout = vk_nufft1_nout(best_block, mode);
    out.B_total = (Nf + out.nout - 1) / out.nout;
    if (out.B_total < 1) out.B_total = 1;
    out.B_chunk = best_fit.B_chunk > 0 ? best_fit.B_chunk : 1;
    out.plan_max_bs = best_fit.plan_max_bs > 0 ? best_fit.plan_max_bs : 2u;
    out.required_min_bytes = best_fit.fixed_plus_plan + best_fit.bytes_per_blk;
    out.fits_budget = found_any;

    /* Alternative single-grid ("flat dual-NUFFT") path for multi-harmonic FastChi2 when f0 = m0 * df */
    int env_flat = vk_env_int_or("TLS_VK_FLAT", -1);
    if (forced == 0 && env_flat != 0 && !is_ihs && degree >= 2 && prec != VK_PREC_HALF && df > 0.0 && f0 >= 0.0) {
        double ratio = f0 / df;
        double m0_d = round(ratio);
        if (m0_d >= 0.0 && m0_d <= 1e8 && fabs(ratio - m0_d) <= 1e-11 * fmax(1.0, fabs(m0_d))) {
            int m0 = (int)m0_d;
            uint64_t kmax_w = (uint64_t)(2 * degree) * ((uint64_t)m0 + (uint64_t)(Nf - 1));
            uint64_t kmax_y = (uint64_t)degree * ((uint64_t)m0 + (uint64_t)(Nf - 1));
            int n_w = 512;
            while (n_w <= max_blk_limit && (uint64_t)vk_nufft1_nout(n_w, mode) <= kmax_w) n_w <<= 1;
            int n_y = 512;
            while (n_y <= max_blk_limit && (uint64_t)vk_nufft1_nout(n_y, mode) <= kmax_y) n_y <<= 1;
            if (n_w <= max_blk_limit && n_y <= max_blk_limit) {
                size_t flat_req = 0u;
                if (vk_evaluate_flat_memory(Nf, M, degree, has_cond, mode, prec, n_w, n_y, dev_cfg, out.slot_budget_bytes, &flat_req)) {
                    double fc = vk_eval_gpu_flat_cost(Nf, M, degree, mode, prec, n_w, n_y, dev_cfg, fp64_to_fp32_ratio);
                    if (env_flat == 1 || !out.fits_budget || fc < best_cost) {
                        out.use_flat = true;
                        out.flat_N_w = n_w;
                        out.flat_N_y = n_y;
                        out.flat_nout_w = vk_nufft1_nout(n_w, mode);
                        out.flat_nout_y = vk_nufft1_nout(n_y, mode);
                        out.flat_m0 = m0;
                        out.N_block = n_w;
                        out.nfft = 2 * n_w;
                        out.nout = out.flat_nout_w;
                        out.B_total = 1;
                        out.B_chunk = 1;
                        out.plan_max_bs = (n_w == n_y) ? 2u : 1u;
                        out.required_min_bytes = flat_req;
                        out.fits_budget = true;
                    }
                }
            }
        }
    }
    return out;
}

static inline VkGpuPlanChoice vk_choose_gpu_periodogram_plan(int Nf, int M, int degree, bool is_ihs, bool has_cond, VkPswfMode mode, VkPrecKind prec,
                                                             const VkDeviceFftConfig* dev_cfg, int num_slots, double fp64_to_fp32_ratio) {
    return vk_choose_gpu_periodogram_plan_ex(Nf, M, degree, is_ihs, has_cond, mode, prec, dev_cfg, num_slots, fp64_to_fp32_ratio, 0.0, 0.0);
}

#endif /* TLS_VK_PLANNER_H */
