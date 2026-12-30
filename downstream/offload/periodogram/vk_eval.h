#ifndef TLS_VK_EVAL_H
#define TLS_VK_EVAL_H

/* Plain C23 Vulkan Compute Runtime for GBLS, GBAW, and BLS Periodograms & Peak Evaluation (m3-m6).
 * Supports automatic Dekker Double-Float (DF) vs native FP64 selection (cached in autotune),
 * Vulkan 1.3 subgroup-relative shaders with automatic Vulkan 1.1 fallback, and two-tier
 * shared-memory / L2-persistent workgroup pools. */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "common/vk_context.h"
#include "periodogram/vk_peakscan.h"

#define VK_EVAL_SMEM_MAX_M 1024

typedef enum VkEvalMethodKind {
    VK_EVAL_METHOD_GBLS = 0,
    VK_EVAL_METHOD_GBAW = 1,
    VK_EVAL_METHOD_BLS = 2,
} VkEvalMethodKind;

typedef struct VkEvalConfig {
    int method;               /* VkEvalMethodKind: 0=GBLS, 1=GBAW, 2=BLS */
    int sort_bits;            /* 6..10 or 16 */
    float gb_alpha;
    double gb_clamp;
    double bls_min_rel_width;
    double bls_max_rel_width;
    int bls_width_count;      /* 0 = dense all-width */
    float threshold;          /* detection threshold (for m5) */
    float oversampling;
    double df_step;           /* 1 / baseline_span (for 12-step binsearch in m4/m6) */
    int max_peaks;
    int want_grid;            /* 1 = populate power_out[Nf] (-s), 0 = peaks only */
    int do_binsearch;         /* 1 = m4 / m6 (12-step GPU binsearch), 0 = m3 / m5 */
    int top_n_before_eval;    /* >0: m2 mode (filter top-N NuFFT peaks above threshold before GPU binsearch) */
} VkEvalConfig;

typedef struct VkEvalPeakOut {
    double freq;
    float p;
    float amp;
    float r2;
    float width;
} VkEvalPeakOut;

/* Reusable per-stream GPU & pinned-host scratch buffers for GB/BLS evaluation. */
typedef struct VkEvalScratch {
    VkBufferAlloc h_x;
    VkBufferAlloc d_x;
    VkBufferAlloc h_y;
    VkBufferAlloc d_y;
    VkBufferAlloc h_widths;
    VkBufferAlloc d_widths;

    VkBufferAlloc d_slot_k;
    VkBufferAlloc d_slot_aux;
    VkBufferAlloc d_slot_py;
    VkBufferAlloc d_bs_state;
    VkBufferAlloc d_bs_cand;

    VkBufferAlloc d_eval_res;
    VkBufferAlloc d_eval_out;
    VkBufferAlloc h_eval_out;

    VkBufferAlloc d_grid_chunk;
    VkBufferAlloc h_grid_chunk;
} VkEvalScratch;

void vk_eval_scratch_destroy(VkEvalScratch *es);

/* Query/autotune whether native FP64 or Dekker DF is faster for GB/BLS on this device.
 * Respects IHSNPEAKS_VK_EVAL_PREC=auto|df|fp64 and caches the result in ~/.ihsnpeaks/. */
bool vk_eval_query_use_fp64(VkDeviceContext *ctx, bool *out_df_veltkamp);

/* Query cached (or default L2/CU-adapted) waves-per-CU multiplier for Tier-2 eval slots. */
uint32_t vk_eval_query_waves_per_cu(VkDeviceContext *ctx);

/* Empirically autotune and persist optimal waves-per-CU for this GPU (called by --generate). */
uint32_t vk_eval_autotune_waves_per_cu(VkDeviceContext *ctx, bool use_fp64, bool df_veltkamp);

/* Run m5 or m6 direct GB/BLS evaluation grid on GPU.
 * - m5 (cfg->do_binsearch == 0): computes direct grid, extracts above-threshold peaks via GPU
 *   streaming peak-scan into peaks_out (or copies full power_out when cfg->want_grid != 0).
 * - m6 (cfg->do_binsearch != 0): computes direct grid, extracts ALL local maxima per chunk,
 *   runs 12-step GPU binary search on every peak, radix-sorts & merges top-K into peaks_out.
 * Returns 0 on success, negative error code on failure (or -10 if tiny-M CPU fallback required). */
int vk_eval_run_direct_grid(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, VkPeakScanScratch *ps, size_t slot_budget, bool use_fp64,
                            bool df_veltkamp, const double *t, const float *y, int M, double f0, double fstep, int Nf, const VkEvalConfig *cfg,
                            float *power_out, VkEvalPeakOut *peaks_out, int *out_npeaks, int *out_overflow);

/* Prepare & upload (t, y, widths) once for m3/m4 NuFFT+peak evaluation across one or more chunks. */
typedef struct VkEvalPreparedJob {
    bool valid;
    bool use_fp64;
    bool df_veltkamp;
    bool use_smem;
    bool is_bls;
    bool is_gbaw;
    bool is_dense_bls;
    int M;
    uint32_t sort_bits;
    uint32_t param_a;
    uint32_t param_b;
    uint32_t num_slots;
    uint32_t stride_k;
    uint32_t stride_p;
    double mean_y;
    double ref_sse;
    double total_y;
    double total_y2;
    double corr_r;
    double model_mult;
    double ln_beta;
    float gb_clamp;
    double f0;
    double fstep;
    double df_step;
} VkEvalPreparedJob;

int vk_eval_prepare_and_upload(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, size_t slot_budget, bool use_fp64, bool df_veltkamp,
                               const double *t, const float *y, int M, double f0, double fstep, const VkEvalConfig *cfg, VkEvalPreparedJob *out_job);

/* Evaluate all peaks currently stored in ps->d_meta (count in ps->d_hdr[0]) using
 * EXEC_MODE=1 (m3) or EXEC_MODE=2 (m4), sort by method rank via CUB radix sort, and merge
 * top-K into host peaks_out[*io_npeaks]. */
int vk_eval_execute_extracted_peaks(VkDeviceContext *ctx, VkCmdBatch *batch, VkEvalScratch *es, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                    const VkEvalPreparedJob *job, bool do_binsearch, uint32_t max_cap, uint32_t max_k, VkEvalPeakOut *peaks_out,
                                    int *io_npeaks, int *out_overflow);

/* Warm GB/BLS pipelines (Tier-1 smem + Tier-2 global) and run DF-vs-FP64 autotune for --generate. */
int vk_eval_warm_device_cache(VkDeviceContext *ctx, int level);

#endif /* TLS_VK_EVAL_H */
