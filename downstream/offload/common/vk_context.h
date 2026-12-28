#ifndef TLS_VK_CONTEXT_H
#define TLS_VK_CONTEXT_H

/* Plain C23 Vulkan Device Context, Persistent Pipeline Cache, Buffer Allocator,
 * Batched Single-Submit Command Recorder, and Hardware Probes. */

#include <stddef.h>
#include <stdint.h>

#include "common/vk_device.h"
#include "common/vk_os.h"
#include "shaders_spv.h"

typedef enum VkBufferMemKind {
    VK_MEM_DEVICE_LOCAL = 0,
    VK_MEM_HOST_UPLOAD = 1,
    VK_MEM_HOST_READBACK = 2,
    VK_MEM_UMA_UPLOAD = 3,
    VK_MEM_UMA_READBACK = 4
} VkBufferMemKind;

typedef struct VkBufferSlice {
    VkBuffer buffer;
    VkDeviceSize offset;
    VkDeviceSize range;
} VkBufferSlice;

static inline bool vk_slice_valid(VkBufferSlice s) { return s.buffer != VK_NULL_HANDLE && s.range > 0; }

typedef struct VkDeviceContext VkDeviceContext;

typedef struct VkBufferAlloc {
    VkDeviceContext* ctx;
    VkBuffer buffer;
    VkDeviceMemory memory;
    VkDeviceSize size;
    void* mapped;
    VkBufferMemKind kind;
} VkBufferAlloc;

bool vk_buf_create(VkDeviceContext* ctx, size_t bytes, VkBufferMemKind kind, VkBufferAlloc* out);
void vk_buf_destroy(VkBufferAlloc* buf);
VkBufferSlice vk_buf_slice(const VkBufferAlloc* buf, VkDeviceSize off, VkDeviceSize len);

typedef struct VkSpecConstEntry {
    uint32_t constant_id;
    uint32_t value;
} VkSpecConstEntry;

typedef struct VkPipeKey {
    uint32_t shader_id;
    uint32_t num_bindings;
    uint32_t push_const_bytes;
    uint32_t required_subgroup_size;
    uint32_t num_specs;
    VkSpecConstEntry specs[16];
} VkPipeKey;

static inline VkPipeKey vk_pipe_key_make(VkShaderId shader_id, uint32_t num_bindings, uint32_t push_const_bytes, const VkSpecConstEntry* specs,
                                         size_t num_specs, uint32_t required_subgroup_size) {
    VkPipeKey k = {0};
    k.shader_id = (uint32_t)shader_id;
    k.num_bindings = num_bindings;
    k.push_const_bytes = push_const_bytes;
    k.required_subgroup_size = required_subgroup_size;
    size_t ns = (num_specs <= 16u) ? num_specs : 16u;
    k.num_specs = (uint32_t)ns;
    for (size_t i = 0u; i < ns; ++i) k.specs[i] = specs[i];
    return k;
}

typedef struct VkCompiledPipeline {
    VkPipeline pipeline;
    VkPipelineLayout layout;
    VkDescriptorSetLayout ds_layout;
    uint32_t num_bindings;
    uint32_t push_const_bytes;
} VkCompiledPipeline;

typedef struct VkDeviceProbeResult {
    bool sg_probed;
    size_t raw_sg_size;
    size_t effective_sg_size;
    bool sg_linear_ok;
    bool sg_xor_ok;

    bool df_kat_probed;
    bool df_kat_passed;
    bool df_use_veltkamp;
    char df_kat_error[256];

    bool fp16_kat_probed;
    bool fp16_kat_passed;
    char fp16_kat_error[256];

    bool fp64_probed;
    double fp64_to_fp32_ratio;
    bool fp64_compute_heavy;
} VkDeviceProbeResult;

typedef struct VkCmdBatch {
    VkDeviceContext* ctx;
    uint32_t queue_index;
    VkCommandPool cmd_pool;
    VkCommandBuffer cmd_buf;
    VkFence fence;
    VkDescriptorPool ds_pool;
    uint32_t ds_used;
    uint32_t ds_cap;
    VkPipeline last_pipeline;
    bool recording;
    VkBufferAlloc staging_up;
    VkBufferAlloc staging_dn;
} VkCmdBatch;

bool vk_batch_init(VkCmdBatch* b, VkDeviceContext* ctx, uint32_t queue_index);
void vk_batch_destroy(VkCmdBatch* b);
bool vk_batch_begin(VkCmdBatch* b);
void vk_batch_copy(VkCmdBatch* b, VkBufferSlice src, VkBufferSlice dst, VkDeviceSize bytes);
void vk_batch_fill(VkCmdBatch* b, VkBufferSlice dst, VkDeviceSize bytes, uint32_t val);
void vk_batch_barrier_t2c(VkCmdBatch* b);
void vk_batch_barrier_c2c(VkCmdBatch* b);
void vk_batch_barrier_tc2c(VkCmdBatch* b);
void vk_batch_barrier_c2t(VkCmdBatch* b);
void vk_batch_barrier_t2t(VkCmdBatch* b);
void vk_batch_barrier_c2i(VkCmdBatch* b);
void vk_batch_barrier_t2i(VkCmdBatch* b);
bool vk_batch_dispatch(VkCmdBatch* b, const VkCompiledPipeline* pipe, const VkBufferSlice* bindings, uint32_t num_bindings, const void* push_data,
                       uint32_t push_bytes, uint32_t gx, uint32_t gy, uint32_t gz);
bool vk_batch_dispatch_indirect(VkCmdBatch* b, const VkCompiledPipeline* pipe, const VkBufferSlice* bindings, uint32_t num_bindings, const void* push_data,
                                uint32_t push_bytes, VkBufferSlice indirect_buf, VkDeviceSize indirect_offset);
bool vk_batch_submit_and_wait(VkCmdBatch* b);
bool vk_batch_upload_sync(VkCmdBatch* b, const void* host_src, VkBufferSlice dev_dst, size_t bytes);
bool vk_batch_download_sync(VkCmdBatch* b, VkBufferSlice dev_src, void* host_dst, size_t bytes);

/* Device Context API */
VkDeviceContext* vk_ctx_get_shared(int device_id, char* err_out, size_t err_cap);
void vk_ctx_shutdown_all(void);
const VkDeviceDescriptor* vk_ctx_desc(const VkDeviceContext* ctx);
const VkDeviceFftConfig* vk_ctx_config(const VkDeviceContext* ctx);
VkDevice vk_ctx_device(const VkDeviceContext* ctx);
uint32_t vk_ctx_queue_family(const VkDeviceContext* ctx);
uint32_t vk_ctx_queue_count(const VkDeviceContext* ctx);
int vk_ctx_find_memory_type(const VkDeviceContext* ctx, uint32_t type_bits, VkBufferMemKind kind);
VkBufferSlice vk_ctx_dummy_buffer(const VkDeviceContext* ctx);
bool vk_ctx_submit_queue(VkDeviceContext* ctx, uint32_t queue_idx, VkCommandBuffer cmd, VkFence fence);

const VkCompiledPipeline* vk_ctx_get_pipeline(VkDeviceContext* ctx, VkShaderId shader_id, uint32_t num_bindings, uint32_t push_const_bytes,
                                              const VkSpecConstEntry* specs, size_t num_specs, uint32_t required_subgroup_size);

/* Compile a batch of pipelines concurrently across a threadpool.
 * When use_scratch is true, compiles into the non-persistent scratch cache (for autotuning). */
size_t vk_ctx_precompile_pipelines_parallel(VkDeviceContext* ctx, const VkPipeKey* keys, size_t n_keys, bool use_scratch);

/* Thread-local autotune/probe scope: pipelines compiled while depth > 0 go to the
 * throwaway scratch_pipeline_cache and are never persisted to vk_pipe_*.bin. */
void vk_ctx_autotune_push(void);
void vk_ctx_autotune_pop(void);

/* Enable or disable writing vk_pipe_*.bin for this device context (disabled for auto=off GPUs). */
void vk_ctx_set_persist_enabled(VkDeviceContext* ctx, bool enabled);
bool vk_ctx_persist_enabled(const VkDeviceContext* ctx);

/* Rebuild ctx->pipeline_cache from scratch with ONLY the active non-scratch winning
 * pipelines compiled in parallel, then atomically write vk_pipe_*.bin. */
bool vk_ctx_rebuild_clean_pipeline_cache(VkDeviceContext* ctx);

/* Remove stale vk_pipe_<v>_<d>_<old_hash>.bin, disabled-GPU vk_pipe_*.bin, and leftover *.tmp.* files. */
void vk_ctx_prune_cache_files(const uint64_t* keep_vendor_dev, size_t n_keep);

/* Prune stale code-hash rows and disabled-GPU rows from ~/.ihsnpeaks/vulkan_probes.conf. */
void vk_ctx_prune_probes(const char* const* disabled_dev_names, size_t n_disabled);

VkDeviceProbeResult vk_ctx_probe_subgroup(VkDeviceContext* ctx);
VkDeviceProbeResult vk_ctx_probe_df_kat(VkDeviceContext* ctx);
VkDeviceProbeResult vk_ctx_probe_fp16_kat(VkDeviceContext* ctx);
VkDeviceProbeResult vk_ctx_probe_fp64_ratio(VkDeviceContext* ctx);
void vk_ctx_save_pipeline_cache(VkDeviceContext* ctx);
void vk_ctx_save_probes(VkDeviceContext* ctx);
double vk_ctx_init_ms(const VkDeviceContext* ctx);
bool vk_ctx_pipe_cache_loaded_valid(const VkDeviceContext* ctx);
const char* vk_ctx_pipe_cache_path(const VkDeviceContext* ctx);

/* Benchmark true SPIR-V compile latency (empty VkPipelineCache) vs cached load latency
 * (VkPipelineCache initialized from saved file via pInitialData + VkPipelineCacheHeaderVersionOne
 * validation) over representative compiled pipelines from this context.
 * category: 0 = NuFFT/AoV/IHS/peakscan core set, 1 = eval_* (GB/BLS) core set. */
bool vk_ctx_benchmark_pipeline_cache(VkDeviceContext* ctx, int category, double* out_cold_ms, double* out_warm_ms, size_t* out_cache_bytes,
                                     int* out_cache_valid);

/* Benchmark synchronous upload + dispatch + readback fence round-trip latency (ms),
 * sustained device->host readback bandwidth (GB/s), and device-local VRAM copy bandwidth (GB/s). */
bool vk_ctx_benchmark_readback_latency(VkDeviceContext* ctx, double* out_readback_ms, double* out_readback_gb_s, double* out_vram_gb_s);

#endif /* TLS_VK_CONTEXT_H */
