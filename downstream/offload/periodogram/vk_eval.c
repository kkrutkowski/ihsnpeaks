/* Plain C23 Vulkan Compute Runtime for GBLS, GBAW, and BLS (modes m3-m6).
 * Uses modular -O0-compiled sub-shaders for fast pipeline compilation and minimal
 * register pressure, with Vulkan 1.3 -> 1.1 fallback and DF/FP64 auto-switching. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/layout.h"
#include "common/vk_os.h"
#include "periodogram/vk_eval.h"
#include "periodogram/vk_preprocess.h"
#include "shaders_spv.h"

#ifndef M_PI
#    define M_PI 3.14159265358979323846
#endif

#ifndef VK_EVAL_SMEM_MAX_M
#    define VK_EVAL_SMEM_MAX_M 1024
#endif
#define VK_EVAL_POW_PAD_FLOATS 64u

typedef struct VkEvalPushConst {
    uint32_t M;
    uint32_t count;
    uint32_t grid_base;
    uint32_t batch_off;
    uint32_t sort_bits;
    uint32_t flags;
    uint32_t param_a;
    uint32_t param_b;
    uint32_t slot_stride_k;
    uint32_t slot_stride_p;
    uint32_t bs_step;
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
} VkEvalPushConst;

static_assert(sizeof(VkEvalPushConst) == 104u, "VkEvalPushConst layout must be 104 bytes");

static inline void pack_real_pair(double val, bool use_fp64, float *out_a, float *out_b) {
    if (use_fp64) {
        uint64_t u = 0;
        memcpy(&u, &val, sizeof(u));
        uint32_t lo = (uint32_t)(u & 0xFFFFFFFFULL);
        uint32_t hi = (uint32_t)(u >> 32u);
        memcpy(out_a, &lo, sizeof(float));
        memcpy(out_b, &hi, sizeof(float));
    } else {
        float hi = (float)val;
        float lo = (float)(val - (double)hi);
        *out_a = hi;
        *out_b = lo;
    }
}

static inline double unpack_freq_pair(uint32_t u0, uint32_t u1, bool use_fp64) {
    if (use_fp64) {
        uint64_t u = ((uint64_t)u1 << 32u) | (uint64_t)u0;
        double d = 0.0;
        memcpy(&d, &u, sizeof(d));
        return d;
    }
    float hi = 0.0f, lo = 0.0f;
    memcpy(&hi, &u0, sizeof(float));
    memcpy(&lo, &u1, sizeof(float));
    return (double)hi + (double)lo;
}

static bool es_ensure_buf(VkBufferAlloc *b, VkDeviceContext *ctx, size_t bytes, VkBufferMemKind kind) {
    if (bytes == 0u) bytes = 64u;
    if (b->buffer != VK_NULL_HANDLE && b->size >= bytes) return true;
    size_t nc = (size_t)b->size + ((size_t)b->size >> 1);
    if (nc < bytes) nc = bytes;
    vk_buf_destroy(b);
    return vk_buf_create(ctx, nc, kind, b);
}

void vk_eval_scratch_destroy(VkEvalScratch *es) {
    if (!es) return;
    vk_buf_destroy(&es->h_x);
    vk_buf_destroy(&es->d_x);
    vk_buf_destroy(&es->h_y);
    vk_buf_destroy(&es->d_y);
    vk_buf_destroy(&es->h_widths);
    vk_buf_destroy(&es->d_widths);
    vk_buf_destroy(&es->d_slot_k);
    vk_buf_destroy(&es->d_slot_aux);
    vk_buf_destroy(&es->d_slot_py);
    vk_buf_destroy(&es->d_bs_state);
    vk_buf_destroy(&es->d_bs_cand);
    vk_buf_destroy(&es->d_eval_res);
    vk_buf_destroy(&es->d_eval_out);
    vk_buf_destroy(&es->h_eval_out);
    vk_buf_destroy(&es->d_grid_chunk);
    vk_buf_destroy(&es->h_grid_chunk);
    memset(es, 0, sizeof(*es));
}

/* ============================================================================
 * Pipeline Selection (Vulkan 1.3 -> Vulkan 1.1 Automatic Fallback)
 * ============================================================================ */

static bool eval_can_use_vk13(const VkDeviceFftConfig *cfg, bool use_fp64) {
    if (!cfg || cfg->api_version < VK_API_VERSION_1_3) return false;
    if (use_fp64) return cfg->has_subgroup_arithmetic;
    return cfg->has_subgroup_shuffle_relative && cfg->has_subgroup_arithmetic;
}

/* Returns required subgroup size (0 = device default) or UINT32_MAX if device cannot support >=32.
 * Supports Wave32 (NVIDIA/RDNA), Wave64 (Vega 20 / Radeon Pro VII), and Intel Arc/Xe via SG32 control. */
static uint32_t eval_required_sg_size(const VkDeviceFftConfig *cfg) {
    if (!cfg) return UINT32_MAX;
    if (cfg->sub_group_size >= 32u) return 0u;
    if (cfg->has_subgroup_size_control && vk_device_supports_sg_size(cfg, 32u)) return 32u;
    return UINT32_MAX;
}

static const VkCompiledPipeline *eval_get_pipe_pair(VkDeviceContext *ctx, VkShaderId id_vk13, VkShaderId id_vk11, uint32_t nbinds, uint32_t wg_size,
                                                    bool use_fp64, bool df_veltkamp) {
    const VkDeviceFftConfig *cfg = vk_ctx_config(ctx);
    uint32_t req_sg = eval_required_sg_size(cfg);
    if (req_sg == UINT32_MAX) return NULL;
    const bool try_vk13 = eval_can_use_vk13(cfg, use_fp64);
    VkSpecConstEntry specs[2];
    size_t nspecs = 0u;
    specs[nspecs++] = (VkSpecConstEntry){0u, wg_size};
    if (!use_fp64) {
        specs[nspecs++] = (VkSpecConstEntry){15u, df_veltkamp ? 1u : 0u};
    }
    if (try_vk13 && id_vk13 != id_vk11) {
        const VkCompiledPipeline *p = vk_ctx_get_pipeline(ctx, id_vk13, nbinds, sizeof(VkEvalPushConst), specs, nspecs, req_sg);
        if (p) return p;
    }
    return vk_ctx_get_pipeline(ctx, id_vk11, nbinds, sizeof(VkEvalPushConst), specs, nspecs, req_sg);
}

static const VkCompiledPipeline *eval_get_smem_pipeline(VkDeviceContext *ctx, const VkEvalPreparedJob *job) {
    VkShaderId id13, id11;
    if (job->is_bls) {
        if (job->is_dense_bls) {
            id13 = job->use_fp64 ? VK_SHADER_eval_bls_dense_smem_d_vk13 : VK_SHADER_eval_bls_dense_smem_df_vk13;
            id11 = job->use_fp64 ? VK_SHADER_eval_bls_dense_smem_d_vk11 : VK_SHADER_eval_bls_dense_smem_df_vk11;
        } else {
            id13 = job->use_fp64 ? VK_SHADER_eval_bls_smem_d_vk13 : VK_SHADER_eval_bls_smem_df_vk13;
            id11 = job->use_fp64 ? VK_SHADER_eval_bls_smem_d_vk11 : VK_SHADER_eval_bls_smem_df_vk11;
        }
    } else {
        id13 = job->use_fp64 ? VK_SHADER_eval_gb_smem_d_vk13 : VK_SHADER_eval_gb_smem_df_vk13;
        id11 = job->use_fp64 ? VK_SHADER_eval_gb_smem_d_vk11 : VK_SHADER_eval_gb_smem_df_vk11;
    }
    return eval_get_pipe_pair(ctx, id13, id11, 9u, 128u, job->use_fp64, job->df_veltkamp);
}

static const VkCompiledPipeline *eval_get_sort_global_pipeline(VkDeviceContext *ctx, bool use_fp64, bool df_veltkamp) {
    VkShaderId id13 = use_fp64 ? VK_SHADER_eval_sort_global_d_vk13 : VK_SHADER_eval_sort_global_df_vk13;
    VkShaderId id11 = use_fp64 ? VK_SHADER_eval_sort_global_d_vk11 : VK_SHADER_eval_sort_global_df_vk11;
    return eval_get_pipe_pair(ctx, id13, id11, 7u, 256u, use_fp64, df_veltkamp);
}

static const VkCompiledPipeline *eval_get_score_global_pipeline(VkDeviceContext *ctx, const VkEvalPreparedJob *job) {
    if (job->is_bls) {
        VkShaderId id13, id11;
        if (job->is_dense_bls) {
            id13 = job->use_fp64 ? VK_SHADER_eval_bls_dense_global_d_vk13 : VK_SHADER_eval_bls_dense_global_df_vk13;
            id11 = job->use_fp64 ? VK_SHADER_eval_bls_dense_global_d_vk11 : VK_SHADER_eval_bls_dense_global_df_vk11;
        } else {
            id13 = job->use_fp64 ? VK_SHADER_eval_bls_scan_global_d_vk13 : VK_SHADER_eval_bls_scan_global_df_vk13;
            id11 = job->use_fp64 ? VK_SHADER_eval_bls_scan_global_d_vk11 : VK_SHADER_eval_bls_scan_global_df_vk11;
        }
        return eval_get_pipe_pair(ctx, id13, id11, 9u, 256u, job->use_fp64, job->df_veltkamp);
    }
    VkShaderId id13 = job->use_fp64 ? VK_SHADER_eval_gb_conv_global_d_vk13 : VK_SHADER_eval_gb_conv_global_df_vk13;
    VkShaderId id11 = job->use_fp64 ? VK_SHADER_eval_gb_conv_global_d_vk11 : VK_SHADER_eval_gb_conv_global_df_vk11;
    return eval_get_pipe_pair(ctx, id13, id11, 10u, 256u, job->use_fp64, job->df_veltkamp);
}

static const VkCompiledPipeline *eval_get_binsearch_pipeline(VkDeviceContext *ctx, bool use_fp64, bool df_veltkamp) {
    VkShaderId id = use_fp64 ? VK_SHADER_eval_binsearch_step_d : VK_SHADER_eval_binsearch_step_df;
    return eval_get_pipe_pair(ctx, id, id, 6u, 256u, use_fp64, df_veltkamp);
}

/* ============================================================================
 * L2-Hot Slot Sizing & Push Constant Builders (CU/L2/Autotune Adaptive)
 * ============================================================================ */

static uint32_t eval_max_slots_cap(const VkDeviceFftConfig *cfg) {
    uint32_t cus = (cfg && cfg->max_compute_units > 0u) ? (uint32_t)cfg->max_compute_units : 24u;
    uint32_t cap = cus * 8u;
    if (cap < 256u) cap = 256u;
    if (cap > 2048u) cap = 2048u;
    if (cfg && cfg->max_wg_count_xyz[0] > 0u && cap > cfg->max_wg_count_xyz[0]) {
        cap = cfg->max_wg_count_xyz[0];
    }
    return cap;
}

uint32_t vk_eval_query_waves_per_cu(VkDeviceContext *ctx) {
    const char *env_w = getenv("IHSNPEAKS_VK_EVAL_WAVES");
    if (env_w && env_w[0] != '\0') {
        int v = atoi(env_w);
        if (v >= 1 && v <= 32) return (uint32_t)v;
    }
    if (!ctx) return 2u;
    const VkDeviceFftConfig *cfg = vk_ctx_config(ctx);
    if (!cfg) return 2u;
    char cpath[512] = {0};
    char ckey[384] = {0};
    vk_autotune_resolve_cache_path(NULL, cpath, sizeof(cpath));
    vk_autotune_make_key(cfg, "eval", 0, "eval_waves_v1", 1, ckey, sizeof(ckey));
    VkAutotuneEntry ent = {0};
    if (vk_autotune_cache_get(cpath, ckey, &ent) && ent.pass0_wg >= 1u && ent.pass0_wg <= 32u) {
        return (uint32_t)ent.pass0_wg;
    }
    return 0u; /* Uncalibrated: caller uses L2/CU adaptive heuristic */
}

static uint32_t eval_choose_slots(VkDeviceContext *ctx, const VkDeviceFftConfig *cfg, size_t slot_budget, uint32_t stride_k, uint32_t stride_p,
                                  bool is_bls, uint32_t waves_override) {
    size_t per_slot = (size_t)stride_k * 4u + 2u * (size_t)stride_p * 8u;
    if (per_slot == 0u) return 1u;

    const uint32_t hard_cap = eval_max_slots_cap(cfg);
    const char *env_s = getenv("IHSNPEAKS_VK_EVAL_SLOTS");
    if (env_s && env_s[0] != '\0') {
        int v = atoi(env_s);
        if (v >= 1) return ((uint32_t)v > hard_cap) ? hard_cap : (uint32_t)v;
    }

    size_t l2 = vk_device_effective_l2_bytes(cfg);
    uint32_t cus = (cfg && cfg->max_compute_units > 0u) ? (uint32_t)cfg->max_compute_units : 24u;

    /* Align slot count to an exact multiple of compute units (SMs/CUs) to eliminate tail-wave
     * stalls between sort and score sub-shaders while keeping the active working set L2/VRAM-safe. */
    size_t budget_half = (slot_budget > 0u) ? (slot_budget / 2u) : (256u * 1024u * 1024u);
    size_t max_by_vram = budget_half / per_slot;
    if (max_by_vram < 1u) max_by_vram = 1u;
    if (max_by_vram > (size_t)hard_cap) max_by_vram = (size_t)hard_cap;

    size_t active_bytes = is_bls ? ((size_t)stride_k * 4u + (size_t)stride_p * 8u) : (2u * (size_t)stride_p * 8u);
    uint32_t waves = waves_override;
    if (waves == 0u) waves = vk_eval_query_waves_per_cu(ctx);
    if (waves == 0u) {
        /* Uncalibrated L2/CU-adaptive fallback (no hardcoded 16 MiB L2 floor). */
        waves = (cus <= 8u) ? ((16u + cus - 1u) / cus) : 2u;
        if (waves < 2u) waves = 2u;
        if (l2 > 0u && active_bytes > 0u) {
            if (active_bytes * (size_t)(cus * 4u) <= l2 && waves < 4u) {
                waves = 4u;
            } else if (active_bytes * (size_t)(cus * 3u) <= l2 && waves < 3u) {
                waves = 3u;
            }
        }
    } else if (cus > 8u && l2 > 0u && active_bytes > 0u) {
        /* Keep large-M working sets L2-friendly on multi-SM dGPUs (preventing 8-wave small-M
         * autotune values from thrashing L2 on huge 40k+ TESS curves, while preserving high
         * latency-hiding waves on low-CU iGPUs like Radeon 610M). */
        size_t l2_waves = (l2 * 2u) / (active_bytes * (size_t)cus);
        if (l2_waves < 2u) l2_waves = 2u;
        if ((size_t)waves > l2_waves) waves = (uint32_t)l2_waves;
    }

    uint32_t max_waves_cap = hard_cap / cus;
    if (max_waves_cap < 1u) max_waves_cap = 1u;
    if (waves > max_waves_cap) waves = max_waves_cap;
    uint32_t max_waves_vram = (uint32_t)(max_by_vram / (size_t)cus);
    if (max_waves_vram >= 1u) {
        if (waves > max_waves_vram) waves = max_waves_vram;
        return waves * cus;
    }
    uint32_t target = (uint32_t)max_by_vram;
    if (target < 1u) target = 1u;
    return target;
}

static uint32_t eval_choose_grid_chunk(const VkDeviceFftConfig *dev_cfg, int M, int Nf, const VkEvalConfig *cfg, uint32_t num_slots, bool use_smem) {
    uint64_t cost_per_f = (uint64_t)M;
    if (cfg->method == VK_EVAL_METHOD_BLS) {
        uint64_t nw = (cfg->bls_width_count == 0) ? (uint64_t)(M / 4 + 1) : (uint64_t)cfg->bls_width_count;
        cost_per_f = (uint64_t)M * (4ULL + nw / 4ULL);
    } else {
        cost_per_f = (uint64_t)M * 5ULL;
    }
    if (cfg->do_binsearch) cost_per_f *= 4ULL;
    if (cost_per_f < 1024ULL) cost_per_f = 1024ULL;

    /* Scale per-submit work target linearly with GPU compute units so weak 2-CU iGPUs
     * stay TDR-safe (~50-100 ms/submit) while 170-SM dGPUs amortize submit overhead. */
    uint64_t cus = (dev_cfg && dev_cfg->max_compute_units > 0u) ? (uint64_t)dev_cfg->max_compute_units : 24ULL;
    uint64_t target_work = 25000000ULL * cus;
    if (dev_cfg && !dev_cfg->is_discrete_gpu) target_work = (target_work * 3ULL) / 4ULL;
    uint64_t raw = target_work / cost_per_f;
    uint64_t min_ch = (num_slots > 64u) ? (uint64_t)num_slots : 64ULL;
    uint64_t max_ch = use_smem ? 131072ULL : 65536ULL;
    if (dev_cfg && dev_cfg->max_wg_count_xyz[0] > 0u && max_ch > (uint64_t)dev_cfg->max_wg_count_xyz[0]) {
        max_ch = (uint64_t)dev_cfg->max_wg_count_xyz[0];
    }
    if (raw < min_ch) raw = min_ch;
    if (raw > max_ch) raw = max_ch;
    uint32_t ch = (uint32_t)raw;
    if (num_slots > 1u && ch > num_slots) {
        ch = ((ch + num_slots - 1u) / num_slots) * num_slots;
    }
    if (ch > (uint32_t)Nf) ch = (uint32_t)Nf;
    if (ch < 1u) ch = 1u;
    return ch;
}

static VkEvalPushConst eval_make_pc(const VkEvalPreparedJob *job, uint32_t exec_mode, uint32_t count, uint32_t grid_base, uint32_t batch_off, bool need_amp,
                                    bool skip_nll, uint32_t bs_step, bool for_sort_subshader) {
    VkEvalPushConst pc;
    memset(&pc, 0, sizeof(pc));
    pc.M = (uint32_t)job->M;
    pc.count = count;
    pc.grid_base = grid_base;
    pc.batch_off = batch_off;
    pc.sort_bits = job->sort_bits;
    uint32_t bit0 = for_sort_subshader ? (job->is_bls ? 1u : 0u) : (job->is_gbaw ? 1u : 0u);
    pc.flags = bit0 | (job->is_dense_bls ? 2u : 0u) | (need_amp ? 4u : 0u) | (skip_nll ? 8u : 0u) | ((exec_mode & 3u) << 4u) | (job->is_bls ? 64u : 0u);
    pc.param_a = job->param_a;
    pc.param_b = job->param_b;
    pc.slot_stride_k = job->stride_k;
    pc.slot_stride_p = job->stride_p;
    pc.bs_step = bs_step;
    pc.gb_clamp = job->gb_clamp;
    pack_real_pair(job->f0, job->use_fp64, &pc.f0_a, &pc.f0_b);
    pack_real_pair(job->fstep, job->use_fp64, &pc.fstep_a, &pc.fstep_b);
    pack_real_pair(job->df_step, job->use_fp64, &pc.df_a, &pc.df_b);
    if (job->is_bls) {
        pack_real_pair(job->mean_y, job->use_fp64, &pc.c0_a, &pc.c0_b);
        pack_real_pair(job->ref_sse, job->use_fp64, &pc.c1_a, &pc.c1_b);
    } else {
        pack_real_pair(job->corr_r, job->use_fp64, &pc.c0_a, &pc.c0_b);
        pack_real_pair(job->model_mult, job->use_fp64, &pc.c1_a, &pc.c1_b);
    }
    pack_real_pair(job->ln_beta, job->use_fp64, &pc.lnbeta_a, &pc.lnbeta_b);
    pack_real_pair(job->is_bls ? job->total_y : job->total_y2, job->use_fp64, &pc.total_y_a, &pc.total_y_b);
    return pc;
}

/* ============================================================================
 * Tier-1 & Tier-2 Recording Helpers
 * ============================================================================ */

static bool eval_record_smem_dispatch(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, VkPeakScanScratch *ps, const VkEvalPreparedJob *job,
                                      uint32_t exec_mode, uint32_t count, uint32_t grid_base, bool need_amp, VkBufferSlice out_grid, uint32_t max_cap) {
    const VkCompiledPipeline *pipe = eval_get_smem_pipeline(ctx, job);
    if (!pipe) return false;
    VkEvalPushConst pc = eval_make_pc(job, exec_mode, count, grid_base, 0u, need_amp, false, 0u, false);
    VkBufferSlice dummy = vk_ctx_dummy_buffer(ctx);
    VkBufferSlice s_x = vk_buf_slice(&es->d_x, 0, (size_t)job->M * 8u);
    VkBufferSlice s_y = vk_buf_slice(&es->d_y, 0, (size_t)job->M * 4u);
    VkBufferSlice s_w = (es->d_widths.buffer != VK_NULL_HANDLE) ? vk_buf_slice(&es->d_widths, 0, VK_WHOLE_SIZE) : dummy;
    VkBufferSlice s_meta = (exec_mode != 0u && ps) ? vk_buf_slice(&ps->d_meta, 0, (size_t)max_cap * 8u) : dummy;
    VkBufferSlice s_hdr = (exec_mode != 0u && ps) ? vk_buf_slice(&ps->d_hdr, 0, 16u) : dummy;
    VkBufferSlice s_grid = (exec_mode == 0u && vk_slice_valid(out_grid)) ? out_grid : dummy;
    VkBufferSlice s_keys = (exec_mode != 0u && ps) ? vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u) : dummy;
    VkBufferSlice s_vals = (exec_mode != 0u && ps) ? vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u) : dummy;
    VkBufferSlice s_res = (exec_mode != 0u && es->d_eval_res.buffer != VK_NULL_HANDLE) ? vk_buf_slice(&es->d_eval_res, 0, (size_t)max_cap * 32u) : dummy;
    VkBufferSlice binds[9] = {s_x, s_y, s_w, s_meta, s_hdr, s_grid, s_keys, s_vals, s_res};
    uint32_t gx = (exec_mode != 0u && count > 4096u) ? 4096u : count;
    const VkDeviceFftConfig *dev_cfg = vk_ctx_config(ctx);
    if (dev_cfg && dev_cfg->max_wg_count_xyz[0] > 0u && gx > dev_cfg->max_wg_count_xyz[0]) {
        gx = dev_cfg->max_wg_count_xyz[0];
    }
    if (gx < 1u) gx = 1u;
    return vk_batch_dispatch(batch, pipe, binds, 9u, &pc, sizeof(pc), gx, 1u, 1u);
}

static bool eval_record_global_pair(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, VkPeakScanScratch *ps, const VkEvalPreparedJob *job,
                                    uint32_t exec_mode, uint32_t cur_b, uint32_t grid_base, uint32_t batch_off, bool need_amp, bool skip_nll,
                                    VkBufferSlice out_grid, uint32_t max_cap) {
    const VkCompiledPipeline *p_sort = eval_get_sort_global_pipeline(ctx, job->use_fp64, job->df_veltkamp);
    const VkCompiledPipeline *p_score = eval_get_score_global_pipeline(ctx, job);
    if (!p_sort || !p_score) return false;

    VkBufferSlice dummy = vk_ctx_dummy_buffer(ctx);
    VkBufferSlice s_x = vk_buf_slice(&es->d_x, 0, (size_t)job->M * 8u);
    VkBufferSlice s_y = vk_buf_slice(&es->d_y, 0, (size_t)job->M * 4u);
    VkBufferSlice s_w = (es->d_widths.buffer != VK_NULL_HANDLE) ? vk_buf_slice(&es->d_widths, 0, VK_WHOLE_SIZE) : dummy;
    VkBufferSlice s_meta = (exec_mode != 0u && ps) ? vk_buf_slice(&ps->d_meta, 0, (size_t)max_cap * 8u) : dummy;
    VkBufferSlice s_bs = (es->d_bs_state.buffer != VK_NULL_HANDLE) ? vk_buf_slice(&es->d_bs_state, 0, VK_WHOLE_SIZE) : dummy;
    VkBufferSlice s_cand = (es->d_bs_cand.buffer != VK_NULL_HANDLE) ? vk_buf_slice(&es->d_bs_cand, 0, VK_WHOLE_SIZE) : dummy;
    VkBufferSlice s_sk = vk_buf_slice(&es->d_slot_k, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_sa = vk_buf_slice(&es->d_slot_aux, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_sp = vk_buf_slice(&es->d_slot_py, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_grid = (exec_mode == 0u && vk_slice_valid(out_grid)) ? out_grid : dummy;
    VkBufferSlice s_keys = (exec_mode != 0u && ps) ? vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u) : dummy;
    VkBufferSlice s_vals = (exec_mode != 0u && ps) ? vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u) : dummy;
    VkBufferSlice s_res = (exec_mode != 0u && es->d_eval_res.buffer != VK_NULL_HANDLE) ? vk_buf_slice(&es->d_eval_res, 0, (size_t)max_cap * 32u) : dummy;

    /* Stage A: eval_sort_global -> L2-hot slot buffers */
    VkEvalPushConst pc_sort = eval_make_pc(job, exec_mode, cur_b, grid_base, batch_off, need_amp, skip_nll, 0u, true);
    VkBufferSlice b_sort[7] = {s_x, s_y, s_meta, s_bs, s_sk, s_sa, s_sp};
    if (!vk_batch_dispatch(batch, p_sort, b_sort, 7u, &pc_sort, sizeof(pc_sort), cur_b, 1u, 1u)) return false;

    vk_batch_barrier_c2c(batch);

    /* Stage B: eval_{bls_scan,bls_dense,gb_conv}_global -> reads L2-hot slot buffers */
    VkEvalPushConst pc_score = eval_make_pc(job, exec_mode, cur_b, grid_base, batch_off, need_amp, skip_nll, 0u, false);
    if (job->is_bls) {
        VkBufferSlice b_bls[9] = {s_w, s_sp, s_bs, s_grid, s_keys, s_vals, s_res, s_cand, s_meta};
        if (!vk_batch_dispatch(batch, p_score, b_bls, 9u, &pc_score, sizeof(pc_score), cur_b, 1u, 1u)) return false;
    } else {
        VkBufferSlice b_gb[10] = {s_sk, s_sa, s_sp, s_meta, s_bs, s_grid, s_keys, s_vals, s_res, s_cand};
        if (!vk_batch_dispatch(batch, p_score, b_gb, 10u, &pc_score, sizeof(pc_score), cur_b, 1u, 1u)) return false;
    }
    return true;
}

static bool eval_record_bs_step(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, VkPeakScanScratch *ps, const VkEvalPreparedJob *job,
                                uint32_t cur_b, uint32_t batch_off, uint32_t bs_step, uint32_t max_cap) {
    const VkCompiledPipeline *p_bs = eval_get_binsearch_pipeline(ctx, job->use_fp64, job->df_veltkamp);
    if (!p_bs) return false;
    VkEvalPushConst pc = eval_make_pc(job, 2u, cur_b, 0u, batch_off, true, false, bs_step, false);
    VkBufferSlice s_meta = vk_buf_slice(&ps->d_meta, 0, (size_t)max_cap * 8u);
    VkBufferSlice s_bs = vk_buf_slice(&es->d_bs_state, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_cand = vk_buf_slice(&es->d_bs_cand, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_keys = vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_vals = vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_res = vk_buf_slice(&es->d_eval_res, 0, (size_t)max_cap * 32u);
    VkBufferSlice binds[6] = {s_meta, s_bs, s_cand, s_keys, s_vals, s_res};
    uint32_t gx = (cur_b + 255u) / 256u;
    if (gx < 1u) gx = 1u;
    return vk_batch_dispatch(batch, p_bs, binds, 6u, &pc, sizeof(pc), gx, 1u, 1u);
}

static bool eval_record_grid_chunk(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, const VkEvalPreparedJob *job, uint32_t chunk_valid,
                                   uint32_t chunk_start, VkBufferSlice out_grid) {
    if (job->use_smem) {
        return eval_record_smem_dispatch(ctx, batch, es, NULL, job, 0u, chunk_valid, chunk_start, false, out_grid, 0u);
    }
    uint32_t B = job->num_slots;
    if (B < 1u) B = 1u;
    for (uint32_t off = 0u; off < chunk_valid; off += B) {
        uint32_t cur_b = chunk_valid - off;
        if (cur_b > B) cur_b = B;
        if (!eval_record_global_pair(ctx, batch, es, NULL, job, 0u, cur_b, chunk_start, off, false, false, out_grid, 0u)) {
            return false;
        }
        if (off + cur_b < chunk_valid) {
            vk_batch_barrier_c2c(batch);
        }
    }
    return true;
}

/* ============================================================================
 * Dedicated GB/BLS FP64 vs Dekker DF Autotune (cached in ~/.ihsnpeaks/)
 * ============================================================================ */

typedef struct EvalPrecBenchCtx {
    VkDeviceContext *ctx;
    VkCmdBatch batch;
    VkEvalScratch es_df;
    VkEvalScratch es_d;
    VkEvalPreparedJob job_df;
    VkEvalPreparedJob job_d;
    uint32_t bench_nf;
} EvalPrecBenchCtx;

static bool eval_prec_bench_run(size_t cand_idx, int reps, void *user_data) {
    EvalPrecBenchCtx *bc = (EvalPrecBenchCtx *)user_data;
    bool is_fp64 = (cand_idx == 1u);
    VkEvalScratch *es = is_fp64 ? &bc->es_d : &bc->es_df;
    const VkEvalPreparedJob *job = is_fp64 ? &bc->job_d : &bc->job_df;
    VkBufferSlice out_s = vk_buf_slice(&es->d_grid_chunk, 0, (size_t)bc->bench_nf * sizeof(float));

    if (!vk_batch_begin(&bc->batch)) return false;
    for (int r = 0; r < reps; ++r) {
        if (!eval_record_grid_chunk(bc->ctx, &bc->batch, es, job, bc->bench_nf, 0u, out_s)) return false;
        if (r + 1 < reps) vk_batch_barrier_c2c(&bc->batch);
    }
    return vk_batch_submit_and_wait(&bc->batch);
}

static bool eval_prec_bench_conserv(size_t a, size_t b, void *user_data) {
    (void)b;
    (void)user_data;
    return (a == 0u); /* Conservative tie-breaker prefers Dekker DF */
}

bool vk_eval_query_use_fp64(VkDeviceContext *ctx, bool *out_df_veltkamp) {
    const VkDeviceFftConfig *cfg = vk_ctx_config(ctx);
    VkDeviceProbeResult df_kat = vk_ctx_probe_df_kat(ctx);
    if (out_df_veltkamp) *out_df_veltkamp = df_kat.df_use_veltkamp;

    const char *env = getenv("IHSNPEAKS_VK_EVAL_PREC");
    if (env && env[0] != '\0') {
        if (strcasecmp(env, "df") == 0 || strcasecmp(env, "doublefloat") == 0) return false;
        if (strcasecmp(env, "fp64") == 0 || strcasecmp(env, "d") == 0 || strcasecmp(env, "double") == 0) {
            return cfg && cfg->has_fp64;
        }
    }

    if (!cfg || !cfg->has_fp64) return false;
    if (!df_kat.df_kat_passed) return true;

    char cpath[512] = {0};
    char ckey[384] = {0};
    vk_autotune_resolve_cache_path(NULL, cpath, sizeof(cpath));
    vk_autotune_make_key(cfg, "eval", 0, "eval_prec_v2", 1, ckey, sizeof(ckey));
    VkAutotuneEntry ent = {0};
    if (vk_autotune_cache_get(cpath, ckey, &ent)) {
        return strcmp(ent.variant_id, "fp64") == 0;
    }

    const uint32_t cus = (cfg->max_compute_units > 0u) ? (uint32_t)cfg->max_compute_units : 24u;
    const int M = cfg->is_gpu ? ((cus <= 4u) ? 2048 : 4096) : 1024;
    uint32_t Nf = cfg->is_gpu ? (cus * 4u) : 32u;
    if (Nf < 32u) Nf = 32u;
    if (Nf > 512u) Nf = 512u;
    double *t = (double *)malloc((size_t)M * sizeof(double));
    float *y = (float *)malloc((size_t)M * sizeof(float));
    bool chosen_fp64 = false;

    if (t && y) {
        for (int i = 0; i < M; ++i) {
            t[i] = (double)i * 0.02 + 0.001 * sin((double)i * 0.7);
            y[i] = (float)(sin(2.0 * M_PI * 0.2345 * t[i]) - ((i % 47 < 3) ? 0.5 : 0.0));
        }
        VkEvalConfig bcfg = {0};
        bcfg.method = VK_EVAL_METHOD_BLS;
        bcfg.sort_bits = 16;
        bcfg.bls_min_rel_width = 0.01;
        bcfg.bls_max_rel_width = 0.15;
        bcfg.bls_width_count = 16;
        bcfg.oversampling = 5.0f;

        EvalPrecBenchCtx bc;
        memset(&bc, 0, sizeof(bc));
        bc.ctx = ctx;
        bc.bench_nf = Nf;
        size_t bud = 128u * 1024u * 1024u;
        if (vk_batch_init(&bc.batch, ctx, 0u)) {
            bool ok_df = (vk_eval_prepare_and_upload(ctx, &bc.batch, &bc.es_df, bud, false, df_kat.df_use_veltkamp, t, y, M, 0.1, 1e-4, &bcfg, &bc.job_df) == 0) &&
                         es_ensure_buf(&bc.es_df.d_grid_chunk, ctx, (size_t)Nf * sizeof(float), VK_MEM_DEVICE_LOCAL);
            bool ok_d = (vk_eval_prepare_and_upload(ctx, &bc.batch, &bc.es_d, bud, true, false, t, y, M, 0.1, 1e-4, &bcfg, &bc.job_d) == 0) &&
                        es_ensure_buf(&bc.es_d.d_grid_chunk, ctx, (size_t)Nf * sizeof(float), VK_MEM_DEVICE_LOCAL);
            if (ok_df && ok_d) {
                vk_ctx_autotune_push();
                VkInterleavedBenchResult bres = vk_run_interleaved_bench(2u, eval_prec_bench_run, eval_prec_bench_conserv, &bc, 5, 2.0, 8, 0.015, 0.06);
                vk_ctx_autotune_pop();
                if (bres.ok) {
                    chosen_fp64 = (bres.chosen_idx == 1u);
                    memset(&ent, 0, sizeof(ent));
                    snprintf(ent.variant_id, sizeof(ent.variant_id), "%s", chosen_fp64 ? "fp64" : "df");
                    snprintf(ent.runner_up_id, sizeof(ent.runner_up_id), "%s", chosen_fp64 ? "df" : "fp64");
                    ent.margin_pct = bres.margin_pct;
                    vk_autotune_cache_put(cpath, ckey, &ent);
                }
            }
            vk_eval_scratch_destroy(&bc.es_df);
            vk_eval_scratch_destroy(&bc.es_d);
            vk_batch_destroy(&bc.batch);
        }
    }
    free(t);
    free(y);
    return chosen_fp64;
}

/* ============================================================================
 * Host Prep & Upload
 * ============================================================================ */

static int vk_eval_prepare_internal(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, size_t slot_budget, bool use_fp64, bool df_veltkamp,
                                    const double *t, const float *y, int M, double f0, double fstep, const VkEvalConfig *cfg, bool defer_upload,
                                    bool *out_need_upload, size_t *out_w_bytes, VkEvalPreparedJob *out_job) {
    if (!ctx || !batch || !es || !t || !y || !cfg || !out_job || M <= 2) return TLS_VK_ERR_ARGUMENT;
    memset(out_job, 0, sizeof(*out_job));
    if (out_need_upload) *out_need_upload = false;
    if (out_w_bytes) *out_w_bytes = 0u;

    const VkDeviceFftConfig *dev_cfg = vk_ctx_config(ctx);
    if (!dev_cfg || eval_required_sg_size(dev_cfg) == UINT32_MAX) return TLS_VK_ERR_DEVICE;

    const bool is_bls = (cfg->method == VK_EVAL_METHOD_BLS);
    const bool is_gbaw = (cfg->method == VK_EVAL_METHOD_GBAW);

    double total_y = 0.0, total_y2 = 0.0;
    for (int i = 0; i < M; ++i) {
        double yv = (double)y[i];
        total_y += yv;
        total_y2 += yv * yv;
    }
    double mean_y = total_y / (double)M;
    double ref_sse = total_y2 - (total_y * total_y) / (double)M;
    if (is_bls && (!(ref_sse > 0.0) || !isfinite(ref_sse))) return TLS_VK_ERR_DEGENERATE;

    uint32_t param_a = 0u, param_b = 0u;
    bool is_dense_bls = false;
    uint32_t stack_widths[256];
    uint32_t *widths = stack_widths;
    uint32_t *owned_widths = NULL;
    uint32_t num_widths = 0u;
    double corr_r = 0.0, model_mult = 1.0, ln_beta = 0.0;

    if (is_bls) {
        double min_rel = (cfg->bls_min_rel_width > 0.0) ? cfg->bls_min_rel_width : 0.01;
        double max_rel = (cfg->bls_max_rel_width > 0.0) ? cfg->bls_max_rel_width : 0.5;
        if (max_rel < min_rel) {
            double tmp = min_rel;
            min_rel = max_rel;
            max_rel = tmp;
        }
        int w_min = (int)ceil(min_rel * (double)M);
        int w_max = (int)ceil(max_rel * (double)M);
        if (w_min < 1) w_min = 1;
        if (w_min >= M) w_min = M - 1;
        if (w_max < w_min) w_max = w_min;
        if (w_max >= M) w_max = M - 1;

        is_dense_bls = (cfg->bls_width_count == 0);
        if (is_dense_bls) {
            param_a = (uint32_t)w_min;
            param_b = (uint32_t)w_max;
        } else {
            int req = (cfg->bls_width_count > 0) ? cfg->bls_width_count : 10;
            if (req > 256) {
                owned_widths = (uint32_t *)malloc((size_t)req * sizeof(uint32_t));
                if (!owned_widths) return TLS_VK_ERR_ALLOC;
                widths = owned_widths;
            }
            double ratio = (req > 1 && max_rel > min_rel) ? exp((log(max_rel) - log(min_rel)) / (double)(req - 1)) : 1.0;
            double rel = min_rel;
            int prev_w = -1;
            for (int wi = 0; wi < req; ++wi) {
                double cur_rel = (wi + 1 == req) ? max_rel : rel;
                rel *= ratio;
                if (!(cur_rel > 0.0) || !isfinite(cur_rel)) continue;
                int w = (int)ceil(cur_rel * (double)M);
                if (w < 1) w = 1;
                if (w >= M) w = M - 1;
                if (w != prev_w) {
                    widths[num_widths++] = (uint32_t)w;
                    prev_w = w;
                }
            }
            if (num_widths == 0u) {
                free(owned_widths);
                return TLS_VK_ERR_DEGENERATE;
            }
            param_a = num_widths;
            param_b = widths[num_widths - 1u];
        }
        double b = 0.5 * (double)(M - 2);
        ln_beta = lgamma(b) + lgamma(0.5) - lgamma(b + 0.5);
    } else {
        int r = (int)ceil((double)M * 0.25 * (sqrt(12.0) / M_PI) * (double)cfg->gb_alpha);
        r >>= 1;
        if (r < 1) r = 1;
        int W = 2 * r + 1;
        if (W >= M) return -10;
        double L = (double)W;
        corr_r = ((2.0 * L * L) + 1.0) / (3.0 * L * L * L);
        model_mult = is_gbaw ? (1.0 / (1.0 - corr_r)) : 1.0;
        param_a = (uint32_t)r;
        param_b = (uint32_t)W;
        if (is_gbaw) {
            double p = (double)M - 1.5;
            ln_beta = 2.0 * lgamma(p) - lgamma(2.0 * p);
        } else {
            double b = 0.5 * (double)(M - 2);
            ln_beta = lgamma(b) + lgamma(0.5) - lgamma(b + 0.5);
        }
    }

    const bool use_smem = (M <= VK_EVAL_SMEM_MAX_M) && (dev_cfg->local_mem_size >= 16384u) && (eval_required_sg_size(dev_cfg) != UINT32_MAX);
    uint32_t stride_k = 0u, stride_p = 0u, num_slots = 1u;
    if (!use_smem) {
        stride_k = (uint32_t)((M + 31) & ~31);
        uint32_t pad_p = is_bls ? (param_b + (is_dense_bls ? 40u : 8u)) : (2u * param_a + 8u);
        stride_p = (uint32_t)(((uint32_t)M + pad_p + 31u) & ~31u);
        num_slots = eval_choose_slots(ctx, dev_cfg, slot_budget, stride_k, stride_p, is_bls, 0u);
    }

    const VkBufferMemKind up_kind = dev_cfg->has_host_unified_memory ? VK_MEM_UMA_UPLOAD : VK_MEM_DEVICE_LOCAL;
    const bool uma_up = (up_kind == VK_MEM_UMA_UPLOAD);
    const size_t x_bytes = (size_t)M * 8u;
    const size_t y_bytes = (size_t)M * 4u;
    const size_t w_bytes = (num_widths > 0u) ? ((size_t)num_widths * 4u) : 64u;

    bool ok = (uma_up || es_ensure_buf(&es->h_x, ctx, x_bytes, VK_MEM_HOST_UPLOAD)) && es_ensure_buf(&es->d_x, ctx, x_bytes, up_kind) &&
              (uma_up || es_ensure_buf(&es->h_y, ctx, y_bytes, VK_MEM_HOST_UPLOAD)) && es_ensure_buf(&es->d_y, ctx, y_bytes, up_kind) &&
              (uma_up || es_ensure_buf(&es->h_widths, ctx, w_bytes, VK_MEM_HOST_UPLOAD)) && es_ensure_buf(&es->d_widths, ctx, w_bytes, up_kind);
    if (ok && !use_smem) {
        ok = es_ensure_buf(&es->d_slot_k, ctx, (size_t)num_slots * (size_t)stride_k * 4u, VK_MEM_DEVICE_LOCAL) &&
             es_ensure_buf(&es->d_slot_aux, ctx, (size_t)num_slots * (size_t)stride_p * 8u, VK_MEM_DEVICE_LOCAL) &&
             es_ensure_buf(&es->d_slot_py, ctx, (size_t)num_slots * (size_t)stride_p * 8u, VK_MEM_DEVICE_LOCAL) &&
             es_ensure_buf(&es->d_bs_state, ctx, (size_t)num_slots * 48u, VK_MEM_DEVICE_LOCAL) &&
             es_ensure_buf(&es->d_bs_cand, ctx, (size_t)num_slots * 32u, VK_MEM_DEVICE_LOCAL);
    }
    if (!ok) {
        free(owned_widths);
        return TLS_VK_ERR_ALLOC;
    }

    void *x_dst = uma_up ? es->d_x.mapped : es->h_x.mapped;
    if (use_fp64) {
        memcpy(x_dst, t, x_bytes);
    } else {
        float *xf = (float *)x_dst;
        for (int i = 0; i < M; ++i) {
            float hi = (float)t[i];
            float lo = (float)(t[i] - (double)hi);
            xf[2 * i + 0] = hi;
            xf[2 * i + 1] = lo;
        }
    }
    memcpy(uma_up ? es->d_y.mapped : es->h_y.mapped, y, y_bytes);
    if (num_widths > 0u) {
        memcpy(uma_up ? es->d_widths.mapped : es->h_widths.mapped, widths, (size_t)num_widths * 4u);
    }
    free(owned_widths);

    if (!uma_up) {
        if (defer_upload) {
            if (out_need_upload) *out_need_upload = true;
            if (out_w_bytes) *out_w_bytes = (size_t)num_widths * 4u;
        } else {
            if (!vk_batch_begin(batch)) return TLS_VK_ERR_RUNTIME;
            vk_batch_copy(batch, vk_buf_slice(&es->h_x, 0, x_bytes), vk_buf_slice(&es->d_x, 0, x_bytes), x_bytes);
            vk_batch_copy(batch, vk_buf_slice(&es->h_y, 0, y_bytes), vk_buf_slice(&es->d_y, 0, y_bytes), y_bytes);
            if (num_widths > 0u) {
                vk_batch_copy(batch, vk_buf_slice(&es->h_widths, 0, (size_t)num_widths * 4u), vk_buf_slice(&es->d_widths, 0, (size_t)num_widths * 4u),
                              (size_t)num_widths * 4u);
            }
            if (!vk_batch_submit_and_wait(batch)) return TLS_VK_ERR_RUNTIME;
        }
    }

    out_job->valid = true;
    out_job->use_fp64 = use_fp64;
    out_job->df_veltkamp = df_veltkamp;
    out_job->use_smem = use_smem;
    out_job->is_bls = is_bls;
    out_job->is_gbaw = is_gbaw;
    out_job->is_dense_bls = is_dense_bls;
    out_job->M = M;
    out_job->sort_bits = (uint32_t)((cfg->sort_bits >= 6 && cfg->sort_bits <= 16) ? cfg->sort_bits : 16);
    out_job->param_a = param_a;
    out_job->param_b = param_b;
    out_job->num_slots = num_slots;
    out_job->stride_k = stride_k;
    out_job->stride_p = stride_p;
    out_job->mean_y = mean_y;
    out_job->ref_sse = ref_sse;
    out_job->total_y = total_y;
    out_job->total_y2 = total_y2;
    out_job->corr_r = corr_r;
    out_job->model_mult = model_mult;
    out_job->ln_beta = ln_beta;
    out_job->gb_clamp = (float)cfg->gb_clamp;
    out_job->f0 = f0;
    out_job->fstep = fstep;
    out_job->df_step = cfg->df_step;
    return TLS_VK_OK;
}

int vk_eval_prepare_and_upload(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, size_t slot_budget, bool use_fp64, bool df_veltkamp,
                               const double *t, const float *y, int M, double f0, double fstep, const VkEvalConfig *cfg, VkEvalPreparedJob *out_job) {
    return vk_eval_prepare_internal(ctx, batch, es, slot_budget, use_fp64, df_veltkamp, t, y, M, f0, fstep, cfg, false, NULL, NULL, out_job);
}

/* ============================================================================
 * Host Top-K Merge Helpers
 * ============================================================================ */

static float eval_peak_rank_val(const VkEvalPeakOut *pk, bool is_bls) { return is_bls ? pk->p : pk->r2; }

static void merge_eval_peak_host(VkEvalPeakOut *dst, int *io_n, int max_k, const VkEvalPeakOut *cand, bool is_bls) {
    if (max_k <= 0) return;
    float rk = eval_peak_rank_val(cand, is_bls);
    if (!isfinite(rk)) return;
    int n = *io_n;
    if (n >= max_k && rk <= eval_peak_rank_val(&dst[max_k - 1], is_bls)) return;
    int pos = (n < max_k) ? n++ : (max_k - 1);
    while (pos > 0 && rk > eval_peak_rank_val(&dst[pos - 1], is_bls)) {
        dst[pos] = dst[pos - 1];
        --pos;
    }
    dst[pos] = *cand;
    *io_n = n;
}

static void merge_raw_eval_records(const uint32_t *raw_u32, uint32_t n_new, bool use_fp64, bool is_bls, VkEvalPeakOut *dst, int *io_n, int max_k) {
    for (uint32_t i = 0u; i < n_new; ++i) {
        const uint32_t *r = raw_u32 + (size_t)i * 8u;
        uint32_t valid = r[6];
        if (!valid) continue;
        VkEvalPeakOut pk;
        pk.freq = unpack_freq_pair(r[0], r[1], use_fp64);
        memcpy(&pk.p, &r[2], sizeof(float));
        memcpy(&pk.r2, &r[3], sizeof(float));
        memcpy(&pk.amp, &r[4], sizeof(float));
        memcpy(&pk.width, &r[5], sizeof(float));
        merge_eval_peak_host(dst, io_n, max_k, &pk, is_bls);
    }
}

static void merge_raw_m5_peaks(const uint32_t *raw_uvec4, uint32_t n_new, double f0, double fstep, VkEvalPeakOut *dst, int *io_n, int max_k) {
    for (uint32_t i = 0u; i < n_new; ++i) {
        uint32_t gidx = raw_uvec4[i * 4u + 0u];
        uint32_t du_b = raw_uvec4[i * 4u + 1u];
        uint32_t vy_b = raw_uvec4[i * 4u + 2u];
        float du = 0.0f, vy = 0.0f;
        memcpy(&du, &du_b, sizeof(float));
        memcpy(&vy, &vy_b, sizeof(float));
        if (!isfinite(vy)) continue;
        VkEvalPeakOut pk = {0};
        pk.freq = f0 + ((double)gidx + (double)du) * fstep;
        pk.p = vy;
        merge_eval_peak_host(dst, io_n, max_k, &pk, true);
    }
}

/* ============================================================================
 * Public Entrypoint: Evaluate Already-Extracted Peaks (m3 / m4 / m6 tail)
 * ============================================================================ */

int vk_eval_execute_extracted_peaks(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                    const VkEvalPreparedJob *job, bool do_binsearch, uint32_t max_cap, uint32_t max_k, VkEvalPeakOut *peaks_out,
                                    int *io_npeaks, int *out_overflow) {
    if (!ctx || !batch || !es || !ps || !sc || !job || !job->valid) return TLS_VK_ERR_ARGUMENT;
    const VkDeviceFftConfig *dev_cfg = vk_ctx_config(ctx);
    const VkBufferMemKind rb_kind = (dev_cfg && dev_cfg->has_host_unified_memory) ? VK_MEM_UMA_READBACK : VK_MEM_HOST_READBACK;
    if (!es_ensure_buf(&es->d_eval_res, ctx, (size_t)max_cap * 32u, VK_MEM_DEVICE_LOCAL) ||
        !es_ensure_buf(&es->d_eval_out, ctx, (size_t)max_k * 32u, VK_MEM_DEVICE_LOCAL) ||
        !es_ensure_buf(&es->h_eval_out, ctx, (size_t)max_k * 32u, rb_kind)) {
        return TLS_VK_ERR_ALLOC;
    }

    VkBufferSlice s_res = vk_buf_slice(&es->d_eval_res, 0, (size_t)max_cap * 32u);
    VkBufferSlice s_out = vk_buf_slice(&es->d_eval_out, 0, (size_t)max_k * 32u);
    VkBufferSlice s_hout = vk_buf_slice(&es->h_eval_out, 0, (size_t)max_k * 32u);

    if (job->use_smem) {
        uint32_t exec_mode = do_binsearch ? 2u : 1u;
        vk_batch_barrier_c2c(batch);
        if (!eval_record_smem_dispatch(ctx, batch, es, ps, job, exec_mode, max_cap, 0u, true, (VkBufferSlice){0}, max_cap)) {
            return TLS_VK_ERR_RUNTIME;
        }
        if (!vk_peakscan_record_eval_sort_fastpath(ctx, batch, ps, sc, s_res, s_out, s_hout, max_cap, max_k)) {
            return TLS_VK_ERR_RUNTIME;
        }
        if (!vk_batch_submit_and_wait(batch)) return TLS_VK_ERR_RUNTIME;

        uint32_t n_out = 0u;
        int ovf = 0;
        if (!vk_peakscan_finish_eval_fused(ctx, batch, ps, sc, s_res, s_out, s_hout, max_cap, max_k, &n_out, &ovf)) {
            return TLS_VK_ERR_RUNTIME;
        }
        if (out_overflow && ovf) *out_overflow = 1;
        if (!ovf && n_out > 0u && peaks_out && io_npeaks) {
            merge_raw_eval_records((const uint32_t *)es->h_eval_out.mapped, n_out, job->use_fp64, job->is_bls, peaks_out, io_npeaks, (int)max_k);
        }
        return TLS_VK_OK;
    }

    /* Tier-2 global modular sub-shaders: read exact extracted peak count (16 bytes) first so we
     * never launch wasted empty dispatches and cleanly chunk TDR-safe binsearch batches. */
    vk_batch_barrier_c2t(batch);
    vk_batch_copy(batch, vk_buf_slice(&ps->d_hdr, 0, 16u), vk_buf_slice(&ps->h_hdr, 0, 16u), 16u);
    if (!vk_batch_submit_and_wait(batch)) return TLS_VK_ERR_RUNTIME;

    const uint32_t *hdr = (const uint32_t *)ps->h_hdr.mapped;
    uint32_t pcnt = hdr[0];
    uint32_t ovf_hdr = hdr[1];
    if (ovf_hdr != 0u) {
        if (out_overflow) *out_overflow = 1;
        return TLS_VK_OK;
    }
    if (pcnt == 0u) return TLS_VK_OK;
    if (pcnt > max_cap) pcnt = max_cap;

    const uint32_t B = (job->num_slots > 0u) ? job->num_slots : 1u;
    if (!do_binsearch) {
        /* m3: 1 eval per extracted peak across micro-batches of B slots */
        const uint32_t batches_per_sub = 16u;
        for (uint32_t off = 0u; off < pcnt;) {
            if (!vk_batch_begin(batch)) return TLS_VK_ERR_RUNTIME;
            for (uint32_t bi = 0u; bi < batches_per_sub && off < pcnt; ++bi, off += B) {
                uint32_t cur_b = (pcnt - off < B) ? (pcnt - off) : B;
                if (!eval_record_global_pair(ctx, batch, es, ps, job, 1u, cur_b, 0u, off, true, false, (VkBufferSlice){0}, max_cap)) {
                    return TLS_VK_ERR_RUNTIME;
                }
                if (bi + 1u < batches_per_sub && off + cur_b < pcnt) vk_batch_barrier_c2c(batch);
            }
            if (off >= pcnt) {
                if (!vk_peakscan_record_eval_sort_fastpath(ctx, batch, ps, sc, s_res, s_out, s_hout, max_cap, max_k)) {
                    return TLS_VK_ERR_RUNTIME;
                }
            }
            if (!vk_batch_submit_and_wait(batch)) return TLS_VK_ERR_RUNTIME;
        }
    } else {
        /* m4 / m6: 12-step GPU binsearch driven by eval_binsearch_step */
        const uint32_t max_st = job->is_bls ? 24u : 25u;
        for (uint32_t off = 0u; off < pcnt; off += B) {
            uint32_t cur_b = (pcnt - off < B) ? (pcnt - off) : B;
            if (!vk_batch_begin(batch)) return TLS_VK_ERR_RUNTIME;
            if (!eval_record_bs_step(ctx, batch, es, ps, job, cur_b, off, 0xFFu, max_cap)) return TLS_VK_ERR_RUNTIME;
            for (uint32_t st = 0u; st <= max_st; ++st) {
                bool skip_nll = (!job->is_bls && st >= 1u && st <= 24u);
                vk_batch_barrier_c2c(batch);
                if (!eval_record_global_pair(ctx, batch, es, ps, job, 2u, cur_b, 0u, off, true, skip_nll, (VkBufferSlice){0}, max_cap)) {
                    return TLS_VK_ERR_RUNTIME;
                }
                vk_batch_barrier_c2c(batch);
                if (!eval_record_bs_step(ctx, batch, es, ps, job, cur_b, off, st, max_cap)) return TLS_VK_ERR_RUNTIME;
            }
            if (off + cur_b >= pcnt) {
                if (!vk_peakscan_record_eval_sort_fastpath(ctx, batch, ps, sc, s_res, s_out, s_hout, max_cap, max_k)) {
                    return TLS_VK_ERR_RUNTIME;
                }
            }
            if (!vk_batch_submit_and_wait(batch)) return TLS_VK_ERR_RUNTIME;
        }
    }

    uint32_t n_out = 0u;
    int ovf = 0;
    if (!vk_peakscan_finish_eval_fused(ctx, batch, ps, sc, s_res, s_out, s_hout, max_cap, max_k, &n_out, &ovf)) {
        return TLS_VK_ERR_RUNTIME;
    }
    if (out_overflow && ovf) *out_overflow = 1;
    if (!ovf && n_out > 0u && peaks_out && io_npeaks) {
        merge_raw_eval_records((const uint32_t *)es->h_eval_out.mapped, n_out, job->use_fp64, job->is_bls, peaks_out, io_npeaks, (int)max_k);
    }
    return TLS_VK_OK;
}

/* ============================================================================
 * Public Entrypoint: Direct GB/BLS Grid (m5 & m6)
 * ============================================================================ */

static void eval_precompile_active_job(VkDeviceContext *ctx, const VkEvalPreparedJob *job, bool need_binsearch, bool need_gather) {
    if (!ctx || !job) return;
    const VkDeviceFftConfig *cfg = vk_ctx_config(ctx);
    uint32_t req_sg = eval_required_sg_size(cfg);
    if (req_sg == UINT32_MAX) return;
    const bool use_vk13 = eval_can_use_vk13(cfg, job->use_fp64);
    VkSpecConstEntry sp128[2] = {{0u, 128u}, {15u, job->df_veltkamp ? 1u : 0u}};
    VkSpecConstEntry sp256[2] = {{0u, 256u}, {15u, job->df_veltkamp ? 1u : 0u}};
    size_t ns = job->use_fp64 ? 1u : 2u;
    VkPipeKey keys[8];
    size_t nk = 0u;
    if (job->use_smem) {
        VkShaderId sid;
        if (job->is_bls) {
            sid = job->is_dense_bls ? (job->use_fp64 ? (use_vk13 ? VK_SHADER_eval_bls_dense_smem_d_vk13 : VK_SHADER_eval_bls_dense_smem_d_vk11)
                                                     : (use_vk13 ? VK_SHADER_eval_bls_dense_smem_df_vk13 : VK_SHADER_eval_bls_dense_smem_df_vk11))
                                    : (job->use_fp64 ? (use_vk13 ? VK_SHADER_eval_bls_smem_d_vk13 : VK_SHADER_eval_bls_smem_d_vk11)
                                                     : (use_vk13 ? VK_SHADER_eval_bls_smem_df_vk13 : VK_SHADER_eval_bls_smem_df_vk11));
        } else {
            sid = job->use_fp64 ? (use_vk13 ? VK_SHADER_eval_gb_smem_d_vk13 : VK_SHADER_eval_gb_smem_d_vk11)
                                : (use_vk13 ? VK_SHADER_eval_gb_smem_df_vk13 : VK_SHADER_eval_gb_smem_df_vk11);
        }
        keys[nk++] = vk_pipe_key_make(sid, 9u, sizeof(VkEvalPushConst), sp128, ns, req_sg);
    } else {
        VkShaderId sort_id = job->use_fp64 ? (use_vk13 ? VK_SHADER_eval_sort_global_d_vk13 : VK_SHADER_eval_sort_global_d_vk11)
                                           : (use_vk13 ? VK_SHADER_eval_sort_global_df_vk13 : VK_SHADER_eval_sort_global_df_vk11);
        keys[nk++] = vk_pipe_key_make(sort_id, 7u, sizeof(VkEvalPushConst), sp256, ns, req_sg);
        if (job->is_bls) {
            VkShaderId sid = job->is_dense_bls ? (job->use_fp64 ? (use_vk13 ? VK_SHADER_eval_bls_dense_global_d_vk13 : VK_SHADER_eval_bls_dense_global_d_vk11)
                                                                : (use_vk13 ? VK_SHADER_eval_bls_dense_global_df_vk13 : VK_SHADER_eval_bls_dense_global_df_vk11))
                                               : (job->use_fp64 ? (use_vk13 ? VK_SHADER_eval_bls_scan_global_d_vk13 : VK_SHADER_eval_bls_scan_global_d_vk11)
                                                                : (use_vk13 ? VK_SHADER_eval_bls_scan_global_df_vk13 : VK_SHADER_eval_bls_scan_global_df_vk11));
            keys[nk++] = vk_pipe_key_make(sid, 9u, sizeof(VkEvalPushConst), sp256, ns, req_sg);
        } else {
            VkShaderId sid = job->use_fp64 ? (use_vk13 ? VK_SHADER_eval_gb_conv_global_d_vk13 : VK_SHADER_eval_gb_conv_global_d_vk11)
                                           : (use_vk13 ? VK_SHADER_eval_gb_conv_global_df_vk13 : VK_SHADER_eval_gb_conv_global_df_vk11);
            keys[nk++] = vk_pipe_key_make(sid, 10u, sizeof(VkEvalPushConst), sp256, ns, req_sg);
        }
    }
    if (need_binsearch) {
        VkShaderId bsid = job->use_fp64 ? VK_SHADER_eval_binsearch_step_d : VK_SHADER_eval_binsearch_step_df;
        keys[nk++] = vk_pipe_key_make(bsid, 6u, sizeof(VkEvalPushConst), sp256, ns, req_sg);
    }
    if (need_gather) {
        const VkPeakScanConfig sc = vk_peakscan_select_config(cfg);
        VkSpecConstEntry sp_ex[1] = {{0u, sc.extract_wg}};
        VkSpecConstEntry sp_blk[3] = {{0u, sc.sort_wg}, {1u, sc.block_ipt}, {2u, sc.sort_wg / sc.sg_size}};
        keys[nk++] = vk_pipe_key_make(VK_SHADER_peak_extract, 5u, 28u, sp_ex, 1u, 0u);
        keys[nk++] = vk_pipe_key_make(VK_SHADER_peak_block_radix_sort, 3u, 4u, sp_blk, 3u, 0u);
        keys[nk++] = vk_pipe_key_make(need_binsearch ? VK_SHADER_eval_peak_gather_topk : VK_SHADER_peak_gather_topk, 5u, 8u, sp_ex, 1u, 0u);
    }
    if (nk > 0u) (void)vk_ctx_precompile_pipelines_parallel(ctx, keys, nk, false);
}

int vk_eval_run_direct_grid(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, VkPeakScanScratch *ps, size_t slot_budget, bool use_fp64,
                            bool df_veltkamp, const double *t, const float *y, int M, double f0, double fstep, int Nf, const VkEvalConfig *cfg,
                            float *power_out, VkEvalPeakOut *peaks_out, int *out_npeaks, int *out_overflow) {
    if (!ctx || !batch || !es || !ps || !cfg) return TLS_VK_ERR_ARGUMENT;
    if (out_npeaks) *out_npeaks = 0;
    if (out_overflow) *out_overflow = 0;
    if (Nf <= 0) return TLS_VK_OK;

    VkEvalPreparedJob job;
    bool need_upload = false;
    size_t upload_w_bytes = 0u;
    int rc = vk_eval_prepare_internal(ctx, batch, es, slot_budget, use_fp64, df_veltkamp, t, y, M, f0, fstep, cfg, true, &need_upload, &upload_w_bytes, &job);
    if (rc != TLS_VK_OK) return rc;
    eval_precompile_active_job(ctx, &job, cfg->do_binsearch != 0, peaks_out != NULL);

    const VkDeviceFftConfig *dev_cfg = vk_ctx_config(ctx);
    const VkPeakScanConfig sc = vk_peakscan_select_config(dev_cfg);
    const uint32_t chunk_nf = eval_choose_grid_chunk(dev_cfg, M, Nf, cfg, job.num_slots, job.use_smem);
    const uint32_t max_k = (cfg->max_peaks > 0) ? (uint32_t)cfg->max_peaks : 16u;
    const uint32_t max_cap = (chunk_nf / 2u + 64u > sc.block_sort_cap) ? (chunk_nf / 2u + 64u) : sc.block_sort_cap;

    const size_t grid_buf_bytes = (size_t)(chunk_nf + VK_EVAL_POW_PAD_FLOATS) * sizeof(float);
    const bool want_grid = (cfg->want_grid != 0 && power_out != NULL);
    const bool is_m6 = (cfg->do_binsearch != 0);
    const VkBufferMemKind rb_kind = (dev_cfg && dev_cfg->has_host_unified_memory) ? VK_MEM_UMA_READBACK : VK_MEM_HOST_READBACK;

    if (!es_ensure_buf(&es->d_grid_chunk, ctx, grid_buf_bytes, VK_MEM_DEVICE_LOCAL)) return TLS_VK_ERR_ALLOC;
    if (want_grid && !es_ensure_buf(&es->h_grid_chunk, ctx, (size_t)chunk_nf * sizeof(float), rb_kind)) return TLS_VK_ERR_ALLOC;
    if (peaks_out && !vk_peakscan_scratch_ensure(ps, ctx, max_cap, max_k, &sc)) return TLS_VK_ERR_ALLOC;

    int n_merged = 0;
    int any_ovf = 0;
    bool has_prev_tail = false;

    for (uint32_t chunk_start = 0u; chunk_start < (uint32_t)Nf; chunk_start += chunk_nf) {
        uint32_t chunk_valid = (uint32_t)Nf - chunk_start;
        if (chunk_valid > chunk_nf) chunk_valid = chunk_nf;
        bool is_last = (chunk_start + chunk_valid >= (uint32_t)Nf);

        if (!vk_batch_begin(batch)) return TLS_VK_ERR_RUNTIME;
        if (need_upload) {
            const size_t x_bytes = (size_t)M * 8u;
            const size_t y_bytes = (size_t)M * 4u;
            vk_batch_copy(batch, vk_buf_slice(&es->h_x, 0, x_bytes), vk_buf_slice(&es->d_x, 0, x_bytes), x_bytes);
            vk_batch_copy(batch, vk_buf_slice(&es->h_y, 0, y_bytes), vk_buf_slice(&es->d_y, 0, y_bytes), y_bytes);
            if (upload_w_bytes > 0u) {
                vk_batch_copy(batch, vk_buf_slice(&es->h_widths, 0, upload_w_bytes), vk_buf_slice(&es->d_widths, 0, upload_w_bytes), upload_w_bytes);
            }
            vk_batch_barrier_t2c(batch);
            need_upload = false;
        }
        if (peaks_out) {
            vk_peakscan_record_reset(batch, ps);
        }

        /* 1. Compute direct GB/BLS likelihood grid for this chunk into d_grid_chunk[PAD .. PAD + chunk_valid] */
        VkBufferSlice s_grid_cur = vk_buf_slice(&es->d_grid_chunk, (VkDeviceSize)VK_EVAL_POW_PAD_FLOATS * sizeof(float), (size_t)chunk_valid * sizeof(float));
        if (!eval_record_grid_chunk(ctx, batch, es, &job, chunk_valid, chunk_start, s_grid_cur)) {
            return TLS_VK_ERR_RUNTIME;
        }

        /* 2. Copy grid slice back to host if -s spectrum output requested */
        if (want_grid) {
            vk_batch_barrier_c2t(batch);
            vk_batch_copy(batch, s_grid_cur, vk_buf_slice(&es->h_grid_chunk, 0, (size_t)chunk_valid * sizeof(float)), (size_t)chunk_valid * sizeof(float));
        }

        /* 3. Extract peaks on this chunk (with 2-element overlap across chunk boundaries) */
        if (peaks_out && Nf > 2) {
            uint32_t buf_base = has_prev_tail ? (VK_EVAL_POW_PAD_FLOATS - 2u) : VK_EVAL_POW_PAD_FLOATS;
            uint32_t g_base = has_prev_tail ? (chunk_start - 2u) : 0u;
            int scan_n = (int)(has_prev_tail ? (chunk_valid + 2u) : chunk_valid);
            VkBufferSlice s_grid_full = vk_buf_slice(&es->d_grid_chunk, 0, VK_WHOLE_SIZE);

            vk_batch_barrier_c2c(batch);
            if (!vk_peakscan_record_chunk_extract_ex(ctx, batch, ps, &sc, s_grid_full, buf_base, g_base, scan_n, cfg->threshold, cfg->oversampling, max_cap,
                                                     is_m6 ? 1u : 0u)) {
                return TLS_VK_ERR_RUNTIME;
            }

            if (!is_last && chunk_valid >= 2u) {
                vk_batch_barrier_c2t(batch);
                VkDeviceSize src_off = (VkDeviceSize)(VK_EVAL_POW_PAD_FLOATS + chunk_valid - 2u) * sizeof(float);
                VkDeviceSize dst_off = (VkDeviceSize)(VK_EVAL_POW_PAD_FLOATS - 2u) * sizeof(float);
                vk_batch_copy(batch, vk_buf_slice(&es->d_grid_chunk, src_off, 8u), vk_buf_slice(&es->d_grid_chunk, dst_off, 8u), 8u);
                vk_batch_barrier_t2c(batch);
            }

            if (is_m6) {
                int ovf = 0;
                int erc = vk_eval_execute_extracted_peaks(ctx, batch, es, ps, &sc, &job, true, max_cap, max_k, peaks_out, &n_merged, &ovf);
                if (erc != TLS_VK_OK) return erc;
                if (ovf) any_ovf = 1;
            } else {
                if (!vk_peakscan_record_sort_tail(ctx, batch, ps, &sc, max_cap, max_k)) return TLS_VK_ERR_RUNTIME;
                if (!vk_batch_submit_and_wait(batch)) return TLS_VK_ERR_RUNTIME;

                const uint32_t *raw_out = NULL;
                uint32_t n_out = 0u;
                int ovf = 0;
                if (!vk_peakscan_finish_fused(ctx, batch, ps, &sc, max_cap, max_k, &raw_out, &n_out, &ovf)) return TLS_VK_ERR_RUNTIME;
                if (ovf) any_ovf = 1;
                if (!ovf && raw_out && n_out > 0u) {
                    merge_raw_m5_peaks(raw_out, n_out, f0, fstep, peaks_out, &n_merged, (int)max_k);
                }
            }
        } else {
            if (!vk_batch_submit_and_wait(batch)) return TLS_VK_ERR_RUNTIME;
        }

        if (want_grid) {
            memcpy(power_out + chunk_start, es->h_grid_chunk.mapped, (size_t)chunk_valid * sizeof(float));
        }
        has_prev_tail = (chunk_valid >= 2u);
    }

    if (out_npeaks) *out_npeaks = any_ovf ? 0 : n_merged;
    if (out_overflow) *out_overflow = any_ovf;
    return TLS_VK_OK;
}

/* ============================================================================
 * Pipeline Warmup & Autotune for --generate
 * ============================================================================ */

static void eval_collect_prec_pipe_keys(VkDeviceContext *ctx, bool use_fp64, bool df_vk, VkPipeKey *out, size_t *io_n, size_t cap) {
    const VkDeviceFftConfig *cfg = vk_ctx_config(ctx);
    uint32_t req_sg = eval_required_sg_size(cfg);
    if (req_sg == UINT32_MAX) return;
    const bool use_vk13 = eval_can_use_vk13(cfg, use_fp64);
    const VkShaderId ids[8] = {
        use_fp64 ? (use_vk13 ? VK_SHADER_eval_bls_smem_d_vk13 : VK_SHADER_eval_bls_smem_d_vk11)
                 : (use_vk13 ? VK_SHADER_eval_bls_smem_df_vk13 : VK_SHADER_eval_bls_smem_df_vk11),
        use_fp64 ? (use_vk13 ? VK_SHADER_eval_bls_scan_global_d_vk13 : VK_SHADER_eval_bls_scan_global_d_vk11)
                 : (use_vk13 ? VK_SHADER_eval_bls_scan_global_df_vk13 : VK_SHADER_eval_bls_scan_global_df_vk11),
        use_fp64 ? (use_vk13 ? VK_SHADER_eval_bls_dense_smem_d_vk13 : VK_SHADER_eval_bls_dense_smem_d_vk11)
                 : (use_vk13 ? VK_SHADER_eval_bls_dense_smem_df_vk13 : VK_SHADER_eval_bls_dense_smem_df_vk11),
        use_fp64 ? (use_vk13 ? VK_SHADER_eval_bls_dense_global_d_vk13 : VK_SHADER_eval_bls_dense_global_d_vk11)
                 : (use_vk13 ? VK_SHADER_eval_bls_dense_global_df_vk13 : VK_SHADER_eval_bls_dense_global_df_vk11),
        use_fp64 ? (use_vk13 ? VK_SHADER_eval_gb_smem_d_vk13 : VK_SHADER_eval_gb_smem_d_vk11)
                 : (use_vk13 ? VK_SHADER_eval_gb_smem_df_vk13 : VK_SHADER_eval_gb_smem_df_vk11),
        use_fp64 ? (use_vk13 ? VK_SHADER_eval_gb_conv_global_d_vk13 : VK_SHADER_eval_gb_conv_global_d_vk11)
                 : (use_vk13 ? VK_SHADER_eval_gb_conv_global_df_vk13 : VK_SHADER_eval_gb_conv_global_df_vk11),
        use_fp64 ? (use_vk13 ? VK_SHADER_eval_sort_global_d_vk13 : VK_SHADER_eval_sort_global_d_vk11)
                 : (use_vk13 ? VK_SHADER_eval_sort_global_df_vk13 : VK_SHADER_eval_sort_global_df_vk11),
        use_fp64 ? VK_SHADER_eval_binsearch_step_d : VK_SHADER_eval_binsearch_step_df,
    };
    const uint32_t nbinds[8] = {9u, 9u, 9u, 9u, 9u, 10u, 7u, 6u};
    const uint32_t wgs[8] = {128u, 256u, 128u, 256u, 128u, 256u, 256u, 256u};
    for (int i = 0; i < 8 && *io_n < cap; ++i) {
        VkSpecConstEntry specs[2];
        size_t ns = 0u;
        specs[ns++] = (VkSpecConstEntry){0u, wgs[i]};
        if (!use_fp64) specs[ns++] = (VkSpecConstEntry){15u, df_vk ? 1u : 0u};
        out[(*io_n)++] = vk_pipe_key_make(ids[i], nbinds[i], sizeof(VkEvalPushConst), specs, ns, req_sg);
    }
    if (*io_n < cap) {
        VkSpecConstEntry sp = {0u, 256u};
        out[(*io_n)++] = vk_pipe_key_make(VK_SHADER_eval_peak_gather_topk, 5u, 8u, &sp, 1u, 0u);
    }
}

static void warm_eval_prec_pipelines(VkDeviceContext *ctx, bool use_fp64, bool df_vk) {
    VkPipeKey keys[12];
    size_t nk = 0u;
    eval_collect_prec_pipe_keys(ctx, use_fp64, df_vk, keys, &nk, 12u);
    if (nk > 0u) {
        (void)vk_ctx_precompile_pipelines_parallel(ctx, keys, nk, false);
    }
}

typedef struct EvalWavesBenchCtx {
    VkDeviceContext *ctx;
    VkCmdBatch batch;
    VkEvalScratch es;
    VkEvalPreparedJob job;
    uint32_t cand_slots[8];
    uint32_t cand_waves[8];
    size_t n_cands;
    uint32_t bench_nf;
} EvalWavesBenchCtx;

static bool eval_waves_bench_run(size_t cand_idx, int reps, void *user_data) {
    EvalWavesBenchCtx *bc = (EvalWavesBenchCtx *)user_data;
    VkEvalPreparedJob j = bc->job;
    j.num_slots = bc->cand_slots[cand_idx];
    VkBufferSlice out_s = vk_buf_slice(&bc->es.d_grid_chunk, 0, (size_t)bc->bench_nf * sizeof(float));
    if (!vk_batch_begin(&bc->batch)) return false;
    for (int r = 0; r < reps; ++r) {
        if (!eval_record_grid_chunk(bc->ctx, &bc->batch, &bc->es, &j, bc->bench_nf, 0u, out_s)) return false;
        if (r + 1 < reps) vk_batch_barrier_c2c(&bc->batch);
    }
    return vk_batch_submit_and_wait(&bc->batch);
}

static bool eval_waves_bench_conserv(size_t a, size_t b, void *user_data) {
    const EvalWavesBenchCtx *bc = (const EvalWavesBenchCtx *)user_data;
    return bc->cand_waves[a] < bc->cand_waves[b]; /* Tie-break toward smaller L2/VRAM footprint */
}

uint32_t vk_eval_autotune_waves_per_cu(VkDeviceContext *ctx, bool use_fp64, bool df_veltkamp) {
    if (!ctx) return 2u;
    const VkDeviceFftConfig *cfg = vk_ctx_config(ctx);
    if (!cfg || !cfg->is_gpu || eval_required_sg_size(cfg) == UINT32_MAX) return 2u;

    const uint32_t cus = (cfg->max_compute_units > 0u) ? (uint32_t)cfg->max_compute_units : 24u;
    const uint32_t hard_cap = eval_max_slots_cap(cfg);
    const int M = (cus <= 4u) ? 4096 : 8192;
    const uint32_t w_list_small[] = {2u, 4u, 6u, 8u, 12u, 16u};
    const uint32_t w_list_mid[] = {1u, 2u, 3u, 4u, 6u, 8u};
    const uint32_t w_list_large[] = {1u, 2u, 3u, 4u};
    const uint32_t *w_list = (cus <= 8u) ? w_list_small : ((cus <= 64u) ? w_list_mid : w_list_large);
    const size_t n_list = (cus <= 8u) ? 6u : ((cus <= 64u) ? 6u : 4u);

    size_t slot_budget = vk_device_per_stream_mem_budget(cfg, 2u);
    uint32_t stride_k = (uint32_t)((M + 31) & ~31);
    uint32_t stride_p = (uint32_t)((M + (M / 5) + 64 + 31) & ~31);
    size_t per_slot = (size_t)stride_k * 4u + 2u * (size_t)stride_p * 8u;
    size_t max_by_vram = (slot_budget / 2u) / (per_slot > 0u ? per_slot : 1u);
    if (max_by_vram > (size_t)hard_cap) max_by_vram = (size_t)hard_cap;

    EvalWavesBenchCtx bc;
    memset(&bc, 0, sizeof(bc));
    bc.ctx = ctx;
    uint32_t max_slots = 0u;
    for (size_t i = 0; i < n_list; ++i) {
        uint32_t sl = w_list[i] * cus;
        if (sl < 1u || (size_t)sl > max_by_vram) continue;
        bc.cand_waves[bc.n_cands] = w_list[i];
        bc.cand_slots[bc.n_cands] = sl;
        if (sl > max_slots) max_slots = sl;
        bc.n_cands++;
    }
    if (bc.n_cands < 2u) return (bc.n_cands == 1u) ? bc.cand_waves[0] : 2u;

    uint32_t nf = max_slots * 2u;
    if (nf < 64u) nf = 64u;
    if (nf > 512u) nf = 512u;
    bc.bench_nf = nf;

    double *t = (double *)malloc((size_t)M * sizeof(double));
    float *y = (float *)malloc((size_t)M * sizeof(float));
    uint32_t chosen_waves = bc.cand_waves[0];
    if (t && y) {
        for (int i = 0; i < M; ++i) {
            t[i] = (double)i * 0.02 + 0.001 * sin((double)i * 0.7);
            y[i] = (float)(sin(2.0 * M_PI * 0.2345 * t[i]) - ((i % 47 < 3) ? 0.5 : 0.0));
        }
        VkEvalConfig bcfg = {0};
        bcfg.method = VK_EVAL_METHOD_BLS;
        bcfg.sort_bits = 16;
        bcfg.bls_min_rel_width = 0.01;
        bcfg.bls_max_rel_width = 0.15;
        bcfg.bls_width_count = 24;
        bcfg.oversampling = 5.0f;

        if (vk_batch_init(&bc.batch, ctx, 0u)) {
            bool ok = (vk_eval_prepare_and_upload(ctx, &bc.batch, &bc.es, slot_budget, use_fp64, df_veltkamp, t, y, M, 0.1, 1e-4, &bcfg, &bc.job) == 0) &&
                      es_ensure_buf(&bc.es.d_slot_k, ctx, (size_t)max_slots * (size_t)bc.job.stride_k * 4u, VK_MEM_DEVICE_LOCAL) &&
                      es_ensure_buf(&bc.es.d_slot_aux, ctx, (size_t)max_slots * (size_t)bc.job.stride_p * 8u, VK_MEM_DEVICE_LOCAL) &&
                      es_ensure_buf(&bc.es.d_slot_py, ctx, (size_t)max_slots * (size_t)bc.job.stride_p * 8u, VK_MEM_DEVICE_LOCAL) &&
                      es_ensure_buf(&bc.es.d_bs_state, ctx, (size_t)max_slots * 48u, VK_MEM_DEVICE_LOCAL) &&
                      es_ensure_buf(&bc.es.d_bs_cand, ctx, (size_t)max_slots * 32u, VK_MEM_DEVICE_LOCAL) &&
                      es_ensure_buf(&bc.es.d_grid_chunk, ctx, (size_t)nf * sizeof(float), VK_MEM_DEVICE_LOCAL);
            if (ok) {
                VkInterleavedBenchResult bres = vk_run_interleaved_bench(bc.n_cands, eval_waves_bench_run, eval_waves_bench_conserv, &bc, 5, 3.0, 6, 0.015, 0.05);
                if (bres.ok && bres.chosen_idx < bc.n_cands) {
                    chosen_waves = bc.cand_waves[bres.chosen_idx];
                    char cpath[512] = {0};
                    char ckey[384] = {0};
                    vk_autotune_resolve_cache_path(NULL, cpath, sizeof(cpath));
                    vk_autotune_make_key(cfg, "eval", 0, "eval_waves_v1", 1, ckey, sizeof(ckey));
                    VkAutotuneEntry ent = {0};
                    snprintf(ent.variant_id, sizeof(ent.variant_id), "w%u", chosen_waves);
                    ent.pass0_wg = chosen_waves;
                    ent.margin_pct = bres.margin_pct;
                    if (bres.has_runner_up && bres.runner_up_idx < bc.n_cands) {
                        snprintf(ent.runner_up_id, sizeof(ent.runner_up_id), "w%u", bc.cand_waves[bres.runner_up_idx]);
                    }
                    vk_autotune_cache_put(cpath, ckey, &ent);
                }
            }
            vk_eval_scratch_destroy(&bc.es);
            vk_batch_destroy(&bc.batch);
        }
    }
    free(t);
    free(y);
    return chosen_waves;
}

int vk_eval_warm_device_cache(VkDeviceContext *ctx, int level) {
    if (!ctx) return TLS_VK_ERR_DEVICE;
    const VkDeviceFftConfig *cfg = vk_ctx_config(ctx);
    if (!cfg || eval_required_sg_size(cfg) == UINT32_MAX) return TLS_VK_OK;

    bool df_vk = false;
    bool use_fp64 = vk_eval_query_use_fp64(ctx, &df_vk);
    /* Only warm the WINNING precision (never compile losing !use_fp64 into persistent cache!) */
    warm_eval_prec_pipelines(ctx, use_fp64, df_vk);
    if (level >= 1) {
        (void)vk_eval_autotune_waves_per_cu(ctx, use_fp64, df_vk);
    }
    return TLS_VK_OK;
}
