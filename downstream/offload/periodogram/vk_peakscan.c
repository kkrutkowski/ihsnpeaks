#include <math.h>
#include <string.h>

#include "periodogram/vk_peakscan.h"
#include "shaders_spv.h"

VkPeakScanConfig vk_peakscan_select_config(const VkDeviceFftConfig *cfg) {
    VkPeakScanConfig sc = {0};
    uint32_t sg = (cfg && cfg->sub_group_size >= 4u && cfg->sub_group_size <= 64u) ? (uint32_t)cfg->sub_group_size : 32u;
    sc.sg_size = sg;

    /* Extract workgroup: 4-8 subgroups, clamped to device max_work_group_size */
    uint32_t max_wg = (cfg && cfg->max_work_group_size >= 64u) ? (uint32_t)cfg->max_work_group_size : 256u;
    uint32_t ewg = sg * 8u;
    if (ewg > 256u) ewg = 256u;
    if (ewg < 64u) ewg = 64u;
    while (ewg > max_wg && ewg > 64u) ewg >>= 1u;
    sc.extract_wg = ewg;

    /* Sort workgroup: up to 8 subgroups (matches s_hist[256*8]) and <= 256 */
    uint32_t swg = sg * 8u;
    if (swg > 256u) swg = 256u;
    while (swg > max_wg && swg > sg) swg >>= 1u;
    if (swg < sg) swg = sg;
    sc.sort_wg = swg;

    /* Block-sort IPT: single WG can use full local_mem_size (up to 4096 elems). */
    size_t lmem = (cfg && cfg->local_mem_size >= 16384u) ? cfg->local_mem_size : 32768u;
    size_t hist_bytes = (size_t)(swg / sg) * 256u * 4u + 2048u;
    size_t avail_block = (lmem > hist_bytes) ? (lmem - hist_bytes) : 4096u;
    uint32_t max_blk_elems = (uint32_t)(avail_block / 4u);
    if (max_blk_elems > 4096u) max_blk_elems = 4096u;
    uint32_t bipt = max_blk_elems / swg;
    if (bipt > 16u) bipt = 16u;
    uint32_t bipt_p2 = 1u;
    while ((bipt_p2 << 1u) <= bipt) bipt_p2 <<= 1u;
    sc.block_ipt = bipt_p2;
    sc.block_sort_cap = swg * bipt_p2;

    /* Device-sort (Onesweep) IPT: target >= 2 concurrent WGs/SM (smem <= lmem / 2, capped at 2048 elems). */
    size_t half_lmem = lmem / 2u;
    size_t avail_dev = (half_lmem > hist_bytes) ? (half_lmem - hist_bytes) : 4096u;
    uint32_t max_dev_elems = (uint32_t)(avail_dev / 4u);
    if (max_dev_elems > 2048u) max_dev_elems = 2048u;
    uint32_t dipt = max_dev_elems / swg;
    if (dipt > 16u) dipt = 16u;
    uint32_t dipt_p2 = 1u;
    while ((dipt_p2 << 1u) <= dipt) dipt_p2 <<= 1u;
    sc.device_ipt = dipt_p2;
    sc.tile_size = swg * dipt_p2;
    uint32_t cus = (cfg && cfg->max_compute_units > 0u) ? (uint32_t)cfg->max_compute_units : 16u;
    sc.hist_wgs = cus * 8u;
    if (sc.hist_wgs < 32u) sc.hist_wgs = 32u;
    if (sc.hist_wgs > 512u) sc.hist_wgs = 512u;
    return sc;
}

uint32_t vk_peakscan_calc_max_cap(int Nf, float oversampling, const VkPeakScanConfig *sc) {
    if (Nf <= 2) return sc->block_sort_cap;
    double os = (oversampling >= 2.0f) ? (double)oversampling : 2.0;
    double est = ceil((double)Nf / os) + (double)sc->extract_wg;
    uint32_t cap = (est > (double)(Nf / 2 + 2)) ? (uint32_t)(Nf / 2 + 2) : (uint32_t)est;
    if (cap < sc->block_sort_cap) cap = sc->block_sort_cap;
    uint32_t hard_max = (uint32_t)(Nf / 2 + 2);
    if (hard_max < sc->block_sort_cap) hard_max = sc->block_sort_cap;
    if (cap > hard_max) cap = hard_max;
    return cap;
}

void vk_peakscan_scratch_destroy(VkPeakScanScratch *ps) {
    if (!ps) return;
    vk_buf_destroy(&ps->d_hdr);
    vk_buf_destroy(&ps->h_hdr);
    vk_buf_destroy(&ps->d_keys_a);
    vk_buf_destroy(&ps->d_keys_b);
    vk_buf_destroy(&ps->d_vals_a);
    vk_buf_destroy(&ps->d_vals_b);
    vk_buf_destroy(&ps->d_meta);
    vk_buf_destroy(&ps->d_ghist);
    vk_buf_destroy(&ps->d_lookback);
    vk_buf_destroy(&ps->d_out);
    vk_buf_destroy(&ps->h_out);
    memset(ps, 0, sizeof(*ps));
}

static bool ps_ensure_buf(VkBufferAlloc *b, VkDeviceContext *ctx, size_t bytes, VkBufferMemKind kind) {
    if (b->buffer != VK_NULL_HANDLE && b->size >= bytes) return true;
    size_t nc = (size_t)b->size + ((size_t)b->size >> 1);
    if (nc < bytes) nc = bytes;
    vk_buf_destroy(b);
    return vk_buf_create(ctx, nc, kind, b);
}

bool vk_peakscan_scratch_ensure(VkPeakScanScratch *ps, VkDeviceContext *ctx, uint32_t max_cap, uint32_t max_k, const VkPeakScanConfig *sc) {
    if (!ps || !ctx || !sc) return false;
    if (max_cap < sc->block_sort_cap) max_cap = sc->block_sort_cap;
    if (max_k < 16u) max_k = 16u;
    uint32_t max_tiles = (max_cap + sc->tile_size - 1u) / sc->tile_size;
    if (max_tiles < 1u) max_tiles = 1u;

    if (!ps_ensure_buf(&ps->d_hdr, ctx, 16u, VK_MEM_DEVICE_LOCAL)) return false;
    if (!ps_ensure_buf(&ps->h_hdr, ctx, 16u, VK_MEM_HOST_READBACK)) return false;
    if (!ps_ensure_buf(&ps->d_keys_a, ctx, (size_t)max_cap * 4u, VK_MEM_DEVICE_LOCAL)) return false;
    if (!ps_ensure_buf(&ps->d_keys_b, ctx, (size_t)max_cap * 4u, VK_MEM_DEVICE_LOCAL)) return false;
    if (!ps_ensure_buf(&ps->d_vals_a, ctx, (size_t)max_cap * 4u, VK_MEM_DEVICE_LOCAL)) return false;
    if (!ps_ensure_buf(&ps->d_vals_b, ctx, (size_t)max_cap * 4u, VK_MEM_DEVICE_LOCAL)) return false;
    if (!ps_ensure_buf(&ps->d_meta, ctx, (size_t)max_cap * 8u, VK_MEM_DEVICE_LOCAL)) return false;
    if (!ps_ensure_buf(&ps->d_ghist, ctx, 4u * 256u * 4u, VK_MEM_DEVICE_LOCAL)) return false;
    size_t lb_pass_bytes = (size_t)(max_tiles + 1u) * 256u * 4u;
    if (!ps_ensure_buf(&ps->d_lookback, ctx, 4u * lb_pass_bytes, VK_MEM_DEVICE_LOCAL)) return false;
    if (!ps_ensure_buf(&ps->d_out, ctx, (size_t)max_k * 16u, VK_MEM_DEVICE_LOCAL)) return false;
    if (!ps_ensure_buf(&ps->h_out, ctx, (size_t)max_k * 16u, VK_MEM_HOST_READBACK)) return false;

    ps->cap_peaks = max_cap;
    ps->cap_tiles = max_tiles;
    ps->cap_k = max_k;
    return true;
}

void vk_peakscan_record_reset(VkCmdBatch *batch, VkPeakScanScratch *ps) {
    vk_batch_fill(batch, vk_buf_slice(&ps->d_hdr, 0, 16u), 16u, 0u);
    vk_batch_barrier_tc2c(batch);
}

bool vk_peakscan_record_chunk_extract_ex(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                         VkBufferSlice d_power, uint32_t buf_base, uint32_t global_base, int scan_nfreq, float threshold, float oversampling,
                                         uint32_t max_cap, uint32_t flags) {
    if (!ctx || !batch || !ps || !sc) return false;
    if (scan_nfreq <= 2) return true;

    VkSpecConstEntry sp_ex[1] = {{0u, sc->extract_wg}};
    struct {
        uint32_t nfreq;
        uint32_t max_cap;
        float threshold;
        float oversampling;
        uint32_t buf_base;
        uint32_t global_base;
        uint32_t flags;
    } pc_ex = {(uint32_t)scan_nfreq, max_cap, threshold, oversampling, buf_base, global_base, flags};

    const VkCompiledPipeline *p_ex = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_extract, 5u, sizeof(pc_ex), sp_ex, 1u, 0u);
    if (!p_ex) return false;

    VkBufferSlice s_hdr = vk_buf_slice(&ps->d_hdr, 0, 16u);
    VkBufferSlice s_ka = vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_va = vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_meta = vk_buf_slice(&ps->d_meta, 0, (size_t)max_cap * 8u);

    VkBufferSlice b_ex[5] = {d_power, s_hdr, s_ka, s_va, s_meta};
    uint32_t interior = (uint32_t)(scan_nfreq - 2);
    uint32_t gx_ex = (interior + sc->extract_wg - 1u) / sc->extract_wg;
    return vk_batch_dispatch(batch, p_ex, b_ex, 5u, &pc_ex, sizeof(pc_ex), gx_ex, 1u, 1u);
}

bool vk_peakscan_record_chunk_extract(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                      VkBufferSlice d_power, uint32_t buf_base, uint32_t global_base, int scan_nfreq, float threshold, float oversampling,
                                      uint32_t max_cap) {
    return vk_peakscan_record_chunk_extract_ex(ctx, batch, ps, sc, d_power, buf_base, global_base, scan_nfreq, threshold, oversampling, max_cap, 0u);
}

bool vk_peakscan_record_sort_tail(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, uint32_t max_cap,
                                  uint32_t max_k) {
    if (!ctx || !batch || !ps || !sc || max_k == 0u) return false;
    VkBufferSlice s_hdr = vk_buf_slice(&ps->d_hdr, 0, 16u);
    VkBufferSlice s_ka = vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_va = vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_meta = vk_buf_slice(&ps->d_meta, 0, (size_t)max_cap * 8u);
    VkBufferSlice s_out = vk_buf_slice(&ps->d_out, 0, (size_t)max_k * 16u);

    /* Stage 2a (speculative): single-WG BlockRadixSort (no-ops if count == 0 || overflow || count > block_sort_cap) */
    vk_batch_barrier_c2c(batch);
    VkSpecConstEntry sp_blk[3] = {
        {0u, sc->sort_wg},
        {1u, sc->block_ipt},
        {2u, sc->sort_wg / sc->sg_size},
    };
    struct {
        uint32_t max_cap;
    } pc_blk = {max_cap};
    const VkCompiledPipeline *p_blk = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_block_radix_sort, 3u, sizeof(pc_blk), sp_blk, 3u, 0u);
    if (!p_blk) return false;
    VkBufferSlice b_blk[3] = {s_hdr, s_ka, s_va};
    if (!vk_batch_dispatch(batch, p_blk, b_blk, 3u, &pc_blk, sizeof(pc_blk), 1u, 1u, 1u)) return false;

    /* Stage 3 (speculative): gather top-K into d_out */
    vk_batch_barrier_c2c(batch);
    VkSpecConstEntry sp_ex[1] = {{0u, sc->extract_wg}};
    struct {
        uint32_t max_k;
        uint32_t max_cap;
    } pc_g = {max_k, max_cap};
    const VkCompiledPipeline *p_g = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_gather_topk, 5u, sizeof(pc_g), sp_ex, 1u, 0u);
    if (!p_g) return false;
    VkBufferSlice b_g[5] = {s_hdr, s_ka, s_va, s_meta, s_out};
    uint32_t gx_g = (max_k + sc->extract_wg - 1u) / sc->extract_wg;
    if (!vk_batch_dispatch(batch, p_g, b_g, 5u, &pc_g, sizeof(pc_g), gx_g, 1u, 1u)) return false;

    /* Copy 16B header + compact top-K output in the same single submit */
    vk_batch_barrier_c2t(batch);
    vk_batch_copy(batch, s_hdr, vk_buf_slice(&ps->h_hdr, 0, 16u), 16u);
    vk_batch_copy(batch, s_out, vk_buf_slice(&ps->h_out, 0, (size_t)max_k * 16u), (size_t)max_k * 16u);
    return true;
}

bool vk_peakscan_record_fused_fastpath(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                       VkBufferSlice d_power, int Nf, float threshold, float oversampling, uint32_t max_cap, uint32_t max_k) {
    if (!ctx || !batch || !ps || !sc || Nf <= 2 || max_k == 0u) return false;
    /* Parallel precompile of the 3 fused peak-scan pipelines on first launch (instant no-op once cached). */
    VkSpecConstEntry sp_ex[1] = {{0u, sc->extract_wg}};
    VkSpecConstEntry sp_blk[3] = {{0u, sc->sort_wg}, {1u, sc->block_ipt}, {2u, sc->sort_wg / sc->sg_size}};
    VkPipeKey pkeys[3] = {
        vk_pipe_key_make(VK_SHADER_peak_extract, 5u, 28u, sp_ex, 1u, 0u),
        vk_pipe_key_make(VK_SHADER_peak_block_radix_sort, 3u, 4u, sp_blk, 3u, 0u),
        vk_pipe_key_make(VK_SHADER_peak_gather_topk, 5u, 8u, sp_ex, 1u, 0u),
    };
    (void)vk_ctx_precompile_pipelines_parallel(ctx, pkeys, 3u, false);
    vk_peakscan_record_reset(batch, ps);
    if (!vk_peakscan_record_chunk_extract(ctx, batch, ps, sc, d_power, 0u, 0u, Nf, threshold, oversampling, max_cap)) return false;
    return vk_peakscan_record_sort_tail(ctx, batch, ps, sc, max_cap, max_k);
}

static bool record_sort_passes(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, uint32_t count,
                               uint32_t max_cap, uint32_t forced_count) {
    if (count <= 1u) return true;

    if (count <= sc->block_sort_cap) {
        /* Choose smallest power-of-2 IPT that covers count to avoid sorting dummy padding */
        uint32_t dyn_ipt = 4u;
        while (dyn_ipt < sc->block_ipt && sc->sort_wg * dyn_ipt < count) dyn_ipt <<= 1u;
        if (dyn_ipt > sc->block_ipt) dyn_ipt = sc->block_ipt;
        VkSpecConstEntry sp[3] = {
            {0u, sc->sort_wg},
            {1u, dyn_ipt},
            {2u, sc->sort_wg / sc->sg_size},
        };
        struct {
            uint32_t max_cap;
        } pc = {max_cap};
        const VkCompiledPipeline *pipe = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_block_radix_sort, 3u, sizeof(pc), sp, 3u, 0u);
        if (!pipe) return false;
        VkBufferSlice binds[3] = {
            vk_buf_slice(&ps->d_hdr, 0, 16u),
            vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u),
            vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u),
        };
        return vk_batch_dispatch(batch, pipe, binds, 3u, &pc, sizeof(pc), 1u, 1u, 1u);
    }

    /* CUB Onesweep DeviceRadixSort: 1 fused 4-byte hist + 1-WG scan + 4x Onesweep scatter (ends back in A!) */
    uint32_t num_tiles = (count + sc->tile_size - 1u) / sc->tile_size;
    size_t lb_pass_bytes = (size_t)(num_tiles + 1u) * 256u * 4u;

    vk_batch_fill(batch, vk_buf_slice(&ps->d_ghist, 0, 4u * 256u * 4u), 4u * 256u * 4u, 0u);
    vk_batch_fill(batch, vk_buf_slice(&ps->d_lookback, 0, 4u * lb_pass_bytes), 4u * lb_pass_bytes, 0u);
    vk_batch_barrier_t2c(batch);

    VkSpecConstEntry sp_h4[1] = {{0u, sc->extract_wg}};
    VkSpecConstEntry sp_sc[1] = {{0u, 256u}};
    VkSpecConstEntry sp_os[2] = {{0u, sc->sort_wg}, {1u, sc->device_ipt}};

    struct {
        uint32_t forced_count;
    } pc_h4 = {forced_count};
    struct {
        uint32_t pass_idx;
        uint32_t forced_count;
    } pc_os;

    const VkCompiledPipeline *p_h4 = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_radix_hist4, 3u, sizeof(pc_h4), sp_h4, 1u, 0u);
    const VkCompiledPipeline *p_h4s = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_radix_hist4_scan, 1u, 0u, sp_sc, 1u, 0u);
    const VkCompiledPipeline *p_os = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_radix_onesweep, 7u, sizeof(pc_os), sp_os, 2u, 0u);
    if (!p_h4 || !p_h4s || !p_os) return false;

    VkBufferSlice s_hdr = vk_buf_slice(&ps->d_hdr, 0, 16u);
    VkBufferSlice s_ka = vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_kb = vk_buf_slice(&ps->d_keys_b, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_va = vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_vb = vk_buf_slice(&ps->d_vals_b, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_gh = vk_buf_slice(&ps->d_ghist, 0, 4u * 256u * 4u);

    uint32_t h4_wgs = (count + sc->extract_wg * 8u - 1u) / (sc->extract_wg * 8u);
    if (h4_wgs > sc->hist_wgs) h4_wgs = sc->hist_wgs;
    if (h4_wgs < 1u) h4_wgs = 1u;

    VkBufferSlice b_h4[3] = {s_hdr, s_ka, s_gh};
    if (!vk_batch_dispatch(batch, p_h4, b_h4, 3u, &pc_h4, sizeof(pc_h4), h4_wgs, 1u, 1u)) return false;

    vk_batch_barrier_c2c(batch);
    VkBufferSlice b_h4s[1] = {s_gh};
    if (!vk_batch_dispatch(batch, p_h4s, b_h4s, 1u, NULL, 0u, 1u, 1u, 1u)) return false;

    for (uint32_t pass = 0u; pass < 4u; ++pass) {
        vk_batch_barrier_c2c(batch);
        VkBufferSlice kin = (pass & 1u) ? s_kb : s_ka;
        VkBufferSlice vin = (pass & 1u) ? s_vb : s_va;
        VkBufferSlice kout = (pass & 1u) ? s_ka : s_kb;
        VkBufferSlice vout = (pass & 1u) ? s_va : s_vb;
        VkBufferSlice s_lb = vk_buf_slice(&ps->d_lookback, (VkDeviceSize)pass * (VkDeviceSize)lb_pass_bytes, lb_pass_bytes);

        pc_os.pass_idx = pass;
        pc_os.forced_count = forced_count;
        VkBufferSlice b_os[7] = {s_hdr, kin, vin, kout, vout, s_gh, s_lb};
        if (!vk_batch_dispatch(batch, p_os, b_os, 7u, &pc_os, sizeof(pc_os), num_tiles, 1u, 1u)) return false;
    }
    return true;
}

bool vk_peakscan_record_sort_only(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, uint32_t count) {
    if (!ctx || !batch || !ps || !sc) return false;
    if (count <= sc->block_sort_cap) {
        /* For block sort, seed d_hdr[0] = count, d_hdr[1] = 0 via fill/upload beforehand */
        return record_sort_passes(ctx, batch, ps, sc, count, ps->cap_peaks, 0u);
    }
    return record_sort_passes(ctx, batch, ps, sc, count, ps->cap_peaks, count);
}

bool vk_peakscan_finish_fused(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, uint32_t max_cap,
                              uint32_t max_k, const uint32_t **out_uvec4_ptr, uint32_t *out_n, int *out_overflow) {
    const uint32_t *hdr = (const uint32_t *)ps->h_hdr.mapped;
    uint32_t count = hdr[0];
    uint32_t overflow = hdr[1];
    if (out_overflow) *out_overflow = (overflow != 0u) ? 1 : 0;
    if (overflow != 0u || count == 0u) {
        if (out_n) *out_n = 0u;
        if (out_uvec4_ptr) *out_uvec4_ptr = NULL;
        return true;
    }
    if (count > max_cap) count = max_cap;
    uint32_t k = (count < max_k) ? count : max_k;

    /* Fast path (>99% of light curves): already sorted & downloaded in the fused 1st submit! */
    if (count <= sc->block_sort_cap) {
        if (out_uvec4_ptr) *out_uvec4_ptr = (const uint32_t *)ps->h_out.mapped;
        if (out_n) *out_n = k;
        return true;
    }

    /* Slow path (rare >block_sort_cap): 2nd submit for multi-pass Onesweep DeviceRadixSort */
    if (!vk_batch_begin(batch)) return false;
    if (!record_sort_passes(ctx, batch, ps, sc, count, max_cap, 0u)) return false;
    vk_batch_barrier_c2c(batch);

    VkSpecConstEntry sp[1] = {{0u, sc->extract_wg}};
    struct {
        uint32_t max_k;
        uint32_t max_cap;
    } pc = {max_k, max_cap};
    const VkCompiledPipeline *p_gather = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_gather_topk, 5u, sizeof(pc), sp, 1u, 0u);
    if (!p_gather) return false;

    VkBufferSlice b_gather[5] = {
        vk_buf_slice(&ps->d_hdr, 0, 16u),
        vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u),
        vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u),
        vk_buf_slice(&ps->d_meta, 0, (size_t)max_cap * 8u),
        vk_buf_slice(&ps->d_out, 0, (size_t)k * 16u),
    };
    uint32_t gx = (k + sc->extract_wg - 1u) / sc->extract_wg;
    if (!vk_batch_dispatch(batch, p_gather, b_gather, 5u, &pc, sizeof(pc), gx, 1u, 1u)) return false;

    vk_batch_barrier_c2t(batch);
    vk_batch_copy(batch, vk_buf_slice(&ps->d_out, 0, (size_t)k * 16u), vk_buf_slice(&ps->h_out, 0, (size_t)k * 16u), (size_t)k * 16u);
    if (!vk_batch_submit_and_wait(batch)) return false;

    if (out_uvec4_ptr) *out_uvec4_ptr = (const uint32_t *)ps->h_out.mapped;
    if (out_n) *out_n = k;
    return true;
}

bool vk_peakscan_record_eval_sort_fastpath(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc,
                                           VkBufferSlice d_eval_res, VkBufferSlice d_eval_out, VkBufferSlice h_eval_out, uint32_t max_cap, uint32_t max_k) {
    if (!ctx || !batch || !ps || !sc || max_k == 0u) return false;
    VkBufferSlice s_hdr = vk_buf_slice(&ps->d_hdr, 0, 16u);
    VkBufferSlice s_ka = vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u);
    VkBufferSlice s_va = vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u);

    /* Stage 2a (speculative): single-WG BlockRadixSort */
    vk_batch_barrier_c2c(batch);
    VkSpecConstEntry sp_blk[3] = {
        {0u, sc->sort_wg},
        {1u, sc->block_ipt},
        {2u, sc->sort_wg / sc->sg_size},
    };
    struct {
        uint32_t max_cap;
    } pc_blk = {max_cap};
    const VkCompiledPipeline *p_blk = vk_ctx_get_pipeline(ctx, VK_SHADER_peak_block_radix_sort, 3u, sizeof(pc_blk), sp_blk, 3u, 0u);
    if (!p_blk) return false;
    VkBufferSlice b_blk[3] = {s_hdr, s_ka, s_va};
    if (!vk_batch_dispatch(batch, p_blk, b_blk, 3u, &pc_blk, sizeof(pc_blk), 1u, 1u, 1u)) return false;

    /* Stage 3 (speculative): gather top-K 32B eval records */
    vk_batch_barrier_c2c(batch);
    VkSpecConstEntry sp_ex[1] = {{0u, sc->extract_wg}};
    struct {
        uint32_t max_k;
        uint32_t max_cap;
    } pc_g = {max_k, max_cap};
    const VkCompiledPipeline *p_g = vk_ctx_get_pipeline(ctx, VK_SHADER_eval_peak_gather_topk, 5u, sizeof(pc_g), sp_ex, 1u, 0u);
    if (!p_g) return false;
    VkBufferSlice b_g[5] = {s_hdr, s_ka, s_va, d_eval_res, d_eval_out};
    uint32_t gx_g = (max_k + sc->extract_wg - 1u) / sc->extract_wg;
    if (!vk_batch_dispatch(batch, p_g, b_g, 5u, &pc_g, sizeof(pc_g), gx_g, 1u, 1u)) return false;

    vk_batch_barrier_c2t(batch);
    vk_batch_copy(batch, s_hdr, vk_buf_slice(&ps->h_hdr, 0, 16u), 16u);
    vk_batch_copy(batch, d_eval_out, h_eval_out, (size_t)max_k * 32u);
    return true;
}

bool vk_peakscan_finish_eval_fused(VkDeviceContext *ctx, VkCmdBatch *batch, VkPeakScanScratch *ps, const VkPeakScanConfig *sc, VkBufferSlice d_eval_res,
                                   VkBufferSlice d_eval_out, VkBufferSlice h_eval_out, uint32_t max_cap, uint32_t max_k, uint32_t *out_n,
                                   int *out_overflow) {
    const uint32_t *hdr = (const uint32_t *)ps->h_hdr.mapped;
    uint32_t count = hdr[0];
    uint32_t overflow = hdr[1];
    if (out_overflow) *out_overflow = (overflow != 0u) ? 1 : 0;
    if (overflow != 0u || count == 0u) {
        if (out_n) *out_n = 0u;
        return true;
    }
    if (count > max_cap) count = max_cap;
    uint32_t k = (count < max_k) ? count : max_k;

    if (count <= sc->block_sort_cap) {
        if (out_n) *out_n = k;
        return true;
    }

    if (!vk_batch_begin(batch)) return false;
    if (!record_sort_passes(ctx, batch, ps, sc, count, max_cap, 0u)) return false;
    vk_batch_barrier_c2c(batch);

    VkSpecConstEntry sp[1] = {{0u, sc->extract_wg}};
    struct {
        uint32_t max_k;
        uint32_t max_cap;
    } pc = {max_k, max_cap};
    const VkCompiledPipeline *p_g = vk_ctx_get_pipeline(ctx, VK_SHADER_eval_peak_gather_topk, 5u, sizeof(pc), sp, 1u, 0u);
    if (!p_g) return false;
    VkBufferSlice b_g[5] = {
        vk_buf_slice(&ps->d_hdr, 0, 16u),
        vk_buf_slice(&ps->d_keys_a, 0, (size_t)max_cap * 4u),
        vk_buf_slice(&ps->d_vals_a, 0, (size_t)max_cap * 4u),
        d_eval_res,
        d_eval_out,
    };
    uint32_t gx = (k + sc->extract_wg - 1u) / sc->extract_wg;
    if (!vk_batch_dispatch(batch, p_g, b_g, 5u, &pc, sizeof(pc), gx, 1u, 1u)) return false;

    vk_batch_barrier_c2t(batch);
    vk_batch_copy(batch, d_eval_out, h_eval_out, (size_t)k * 32u);
    if (!vk_batch_submit_and_wait(batch)) return false;

    if (out_n) *out_n = k;
    return true;
}
