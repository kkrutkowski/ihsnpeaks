#ifndef TLS_VK_PEAKSCAN_H
#define TLS_VK_PEAKSCAN_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "common/vk_context.h"

typedef struct VkPeakScanConfig {
    uint32_t extract_wg;
    uint32_t sort_wg;
    uint32_t block_ipt;
    uint32_t device_ipt;
    uint32_t block_sort_cap; /* sort_wg * block_ipt */
    uint32_t tile_size;      /* sort_wg * device_ipt */
    uint32_t sg_size;
    uint32_t hist_wgs;       /* derived from max_compute_units */
} VkPeakScanConfig;

/* Per-stream reusable GPU & pinned-host buffers for peak extraction + KV radix sort. */
typedef struct VkPeakScanScratch {
    VkBufferAlloc d_hdr;       /* 16B: [0]=count, [1]=overflow */
    VkBufferAlloc h_hdr;       /* 16B pinned host readback */
    VkBufferAlloc d_keys_a;    /* max_cap * 4B */
    VkBufferAlloc d_keys_b;    /* max_cap * 4B */
    VkBufferAlloc d_vals_a;    /* max_cap * 4B */
    VkBufferAlloc d_vals_b;    /* max_cap * 4B */
    VkBufferAlloc d_meta;      /* max_cap * 8B (uvec2: grid_idx, du_bits) */
    VkBufferAlloc d_ghist;     /* 4 * 256 * 4B */
    VkBufferAlloc d_lookback;  /* 4 * (max_tiles + 1) * 256 * 4B */
    VkBufferAlloc d_out;       /* max_k * 16B (uvec4: idx, du_bits, vy_bits, 0) */
    VkBufferAlloc h_out;       /* max_k * 16B pinned host readback */
    uint32_t cap_peaks;
    uint32_t cap_tiles;
    uint32_t cap_k;
} VkPeakScanScratch;

/* Derive all peak-scan & radix-sort launch parameters dynamically from VkDeviceFftConfig. */
VkPeakScanConfig vk_peakscan_select_config(const VkDeviceFftConfig *cfg);

/* Compute safe peak buffer capacity from frequency grid size and oversampling. */
uint32_t vk_peakscan_calc_max_cap(int Nf, float oversampling, const VkPeakScanConfig *sc);

void vk_peakscan_scratch_destroy(VkPeakScanScratch *ps);

bool vk_peakscan_scratch_ensure(VkPeakScanScratch *ps, VkDeviceContext *ctx, uint32_t max_cap, uint32_t max_k, const VkPeakScanConfig *sc);

/* Reset d_hdr (count=0, overflow=0) at start of a fused or streaming peak-scan batch. */
void vk_peakscan_record_reset(VkCmdBatch *batch, VkPeakScanScratch *ps);

/* Extract peaks from one chunk of d_power (starting at float index buf_base, spanning
 * scan_nfreq floats with global grid index global_base) and append into ps->d_keys_a/d_vals_a/d_meta.
 * flags bit 0: eval_all (extract every local maximum regardless of threshold). */
bool vk_peakscan_record_chunk_extract_ex(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                         VkBufferSlice d_power, uint32_t buf_base, uint32_t global_base, int scan_nfreq, float threshold, float oversampling,
                                         uint32_t max_cap, uint32_t flags);

bool vk_peakscan_record_chunk_extract(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                      VkBufferSlice d_power, uint32_t buf_base, uint32_t global_base, int scan_nfreq, float threshold, float oversampling,
                                      uint32_t max_cap);

/* Sort arbitrary (d_keys_a, d_vals_a) pairs whose count is stored in ps->d_hdr[0]
 * using BlockRadixSort (fast path <= block_sort_cap) or Onesweep DeviceRadixSort,
 * then gather top-K 32-byte VkEvalPeakOut records via eval_peak_gather_topk. */
bool vk_peakscan_record_eval_sort_fastpath(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                           VkBufferSlice d_eval_res, VkBufferSlice d_eval_out, VkBufferSlice h_eval_out, uint32_t max_cap, uint32_t max_k);

bool vk_peakscan_finish_eval_fused(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, VkBufferSlice d_eval_res,
                                   VkBufferSlice d_eval_out, VkBufferSlice h_eval_out, uint32_t max_cap, uint32_t max_k, uint32_t *out_n,
                                   int *out_overflow);

/* Record speculative Stage 2a (BlockRadixSort) + Stage 3 (gather_topk) + copy(d_hdr & d_out). */
bool vk_peakscan_record_sort_tail(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, uint32_t max_cap,
                                  uint32_t max_k);

/* Record Stage 1 (peak_extract) + speculative Stage 2a (BlockRadixSort) + Stage 3 (gather_topk)
 * + copy(d_hdr & d_out) into the SAME VkCmdBatch as the periodogram sweep (1 submit total
 * whenever count <= block_sort_cap, which covers >99% of light curves). */
bool vk_peakscan_record_fused_fastpath(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                       VkBufferSlice d_power, int Nf, float threshold, float oversampling, uint32_t max_cap, uint32_t max_k);

/* Finish peak-scan after the fused batch completes: if count <= block_sort_cap, returns
 * immediately pointing into ps->h_out.mapped (zero 2nd submit, zero malloc). Only issues
 * a 2nd submit (DeviceRadixSort) in the rare count > block_sort_cap case. */
bool vk_peakscan_finish_fused(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, uint32_t max_cap,
                              uint32_t max_k, const uint32_t **out_uvec4_ptr, uint32_t *out_n, int *out_overflow);

/* Standalone KV radix sort microbenchmark helper (used by CUB parity benchmark). */
bool vk_peakscan_record_sort_only(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, uint32_t count);

#endif /* TLS_VK_PEAKSCAN_H */
