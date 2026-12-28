#if !defined(_WIN32) && !defined(__APPLE__)
#    define _POSIX_C_SOURCE 200809L
#endif

#include <math.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/math.h"
#include "common/vk_context.h"
#include "common/vk_os.h"

typedef struct DslEntry {
    uint32_t num_bindings;
    VkDescriptorSetLayout layout;
} DslEntry;

typedef struct PlEntry {
    uint64_t key;
    VkPipelineLayout layout;
} PlEntry;

typedef struct PipeCacheEntry {
    uint64_t hash;
    VkPipeKey key;
    VkCompiledPipeline* pipe;
    bool occupied;
    bool scratch_only;
} PipeCacheEntry;

static _Thread_local int g_tls_autotune_depth = 0;

void vk_ctx_autotune_push(void) { g_tls_autotune_depth++; }
void vk_ctx_autotune_pop(void) {
    if (g_tls_autotune_depth > 0) g_tls_autotune_depth--;
}

static uint64_t pipe_key_hash(const VkPipeKey* k) {
    uint64_t h = 14695981039346656037ull;
    const uint32_t head[5] = {k->shader_id, k->num_bindings, k->push_const_bytes, k->required_subgroup_size, k->num_specs};
    for (size_t i = 0; i < 5; ++i) {
        h ^= (uint64_t)head[i];
        h *= 1099511628211ull;
    }
    for (uint32_t i = 0; i < k->num_specs; ++i) {
        uint64_t pair = ((uint64_t)k->specs[i].constant_id << 32) | k->specs[i].value;
        h ^= pair;
        h *= 1099511628211ull;
    }
    return h ? h : 1ull;
}

static bool pipe_key_eq(const VkPipeKey* a, const VkPipeKey* b) {
    if (a->shader_id != b->shader_id || a->num_bindings != b->num_bindings || a->push_const_bytes != b->push_const_bytes ||
        a->required_subgroup_size != b->required_subgroup_size || a->num_specs != b->num_specs) {
        return false;
    }
    for (uint32_t i = 0; i < a->num_specs; ++i) {
        if (a->specs[i].constant_id != b->specs[i].constant_id || a->specs[i].value != b->specs[i].value) {
            return false;
        }
    }
    return true;
}

struct VkDeviceContext {
    int device_id;
    VkDeviceDescriptor desc;
    VkDeviceFftConfig cfg;
    VkDevice device;
    PFN_vkCmdPushDescriptorSetKHR pfn_push_desc;
    VkPipelineCache pipeline_cache;
    VkPipelineCache scratch_pipeline_cache;
    char pipeline_cache_path[512];
    bool pipe_cache_loaded_valid;
    bool pipe_cache_dirty;
    bool pipe_cache_persist_enabled;
    bool has_pipe_feedback;
    _Atomic uint64_t pipe_cache_new_misses;
    size_t loaded_pipe_cache_bytes;
    double init_ms;
    VkPhysicalDeviceMemoryProperties mem_props;

    VkQueue queues[8];
    vk_mutex_t queue_mtxs[8];
    uint32_t num_queues;

    vk_rwlock_t pipe_rwlock;
    VkShaderModule modules[VK_SHADER_COUNT];
    DslEntry* dsls;
    size_t num_dsls;
    size_t cap_dsls;
    PlEntry* pls;
    size_t num_pls;
    size_t cap_pls;
    PipeCacheEntry* pipe_buckets; /* open-addressed power-of-2 hash table */
    size_t pipe_mask;
    size_t num_pipes;

    VkBufferAlloc dummy_buf;

    vk_mutex_t probe_mtx;
    VkDeviceProbeResult probe_res;
};

static bool has_dev_ext(VkPhysicalDevice pdev, const char* name) {
    uint32_t n = 0;
    if (vkEnumerateDeviceExtensionProperties(pdev, nullptr, &n, nullptr) != VK_SUCCESS || n == 0) {
        return false;
    }
    VkExtensionProperties* v = (VkExtensionProperties*)malloc(n * sizeof(*v));
    if (!v) return false;
    bool ok = false;
    if (vkEnumerateDeviceExtensionProperties(pdev, nullptr, &n, v) == VK_SUCCESS) {
        for (uint32_t i = 0; i < n; ++i) {
            if (strcmp(v[i].extensionName, name) == 0) {
                ok = true;
                break;
            }
        }
    }
    free(v);
    return ok;
}

static void mkdir_p_parent_ctx(const char* filepath) { vk_os_mkdir_p_parent(filepath); }

static void resolve_pipe_cache_path(const VkDeviceFftConfig* cfg, char* out, size_t out_cap) {
    char dir[384];
    vk_os_default_cache_dir(dir, sizeof(dir));
    snprintf(out, out_cap, "%s/vk_pipe_%x_%x_%s.bin", dir, cfg->vendor_id, cfg->device_id, vk_kernel_code_hash());
}

/* ============================================================================
 * VkBufferAlloc
 * ============================================================================ */
bool vk_buf_create(VkDeviceContext* ctx, size_t bytes, VkBufferMemKind kind, VkBufferAlloc* out) {
    memset(out, 0, sizeof(*out));
    if (!ctx || bytes == 0) return false;

    VkDeviceSize alloc_sz = (bytes < 16u) ? 16u : (VkDeviceSize)bytes;
    VkBufferCreateInfo bci = {0};
    bci.sType = VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO;
    bci.size = alloc_sz;
    bci.usage = VK_BUFFER_USAGE_STORAGE_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_SRC_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT;
    bci.sharingMode = VK_SHARING_MODE_EXCLUSIVE;

    VkBuffer buf = VK_NULL_HANDLE;
    if (vkCreateBuffer(ctx->device, &bci, nullptr, &buf) != VK_SUCCESS) return false;

    VkMemoryRequirements req = {0};
    vkGetBufferMemoryRequirements(ctx->device, buf, &req);
    int mem_idx = vk_ctx_find_memory_type(ctx, req.memoryTypeBits, kind);
    if (mem_idx < 0) {
        vkDestroyBuffer(ctx->device, buf, nullptr);
        return false;
    }

    VkMemoryAllocateInfo mai = {0};
    mai.sType = VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO;
    mai.allocationSize = req.size;
    mai.memoryTypeIndex = (uint32_t)mem_idx;

    VkDeviceMemory mem = VK_NULL_HANDLE;
    if (vkAllocateMemory(ctx->device, &mai, nullptr, &mem) != VK_SUCCESS) {
        vkDestroyBuffer(ctx->device, buf, nullptr);
        return false;
    }
    if (vkBindBufferMemory(ctx->device, buf, mem, 0) != VK_SUCCESS) {
        vkDestroyBuffer(ctx->device, buf, nullptr);
        vkFreeMemory(ctx->device, mem, nullptr);
        return false;
    }

    void* ptr = nullptr;
    if (kind != VK_MEM_DEVICE_LOCAL) {
        if (vkMapMemory(ctx->device, mem, 0, alloc_sz, 0, &ptr) != VK_SUCCESS) {
            vkDestroyBuffer(ctx->device, buf, nullptr);
            vkFreeMemory(ctx->device, mem, nullptr);
            return false;
        }
    }

    out->ctx = ctx;
    out->buffer = buf;
    out->memory = mem;
    out->size = alloc_sz;
    out->mapped = ptr;
    out->kind = kind;
    return true;
}

void vk_buf_destroy(VkBufferAlloc* buf) {
    if (!buf) return;
    if (buf->ctx && buf->ctx->device != VK_NULL_HANDLE) {
        if (buf->mapped && buf->memory != VK_NULL_HANDLE) {
            vkUnmapMemory(buf->ctx->device, buf->memory);
        }
        if (buf->buffer != VK_NULL_HANDLE) {
            vkDestroyBuffer(buf->ctx->device, buf->buffer, nullptr);
        }
        if (buf->memory != VK_NULL_HANDLE) {
            vkFreeMemory(buf->ctx->device, buf->memory, nullptr);
        }
    }
    memset(buf, 0, sizeof(*buf));
}

VkBufferSlice vk_buf_slice(const VkBufferAlloc* buf, VkDeviceSize off, VkDeviceSize len) {
    VkBufferSlice s = {VK_NULL_HANDLE, 0, 0};
    if (!buf || buf->buffer == VK_NULL_HANDLE) return s;
    s.buffer = buf->buffer;
    s.offset = off;
    s.range = (len == VK_WHOLE_SIZE) ? (buf->size - off) : len;
    return s;
}

/* ============================================================================
 * VkCmdBatch
 * ============================================================================ */
bool vk_batch_init(VkCmdBatch* b, VkDeviceContext* ctx, uint32_t queue_index) {
    memset(b, 0, sizeof(*b));
    b->ctx = ctx;
    b->queue_index = queue_index % (ctx->num_queues > 0 ? ctx->num_queues : 1u);

    VkCommandPoolCreateInfo cpci = {0};
    cpci.sType = VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO;
    cpci.flags = VK_COMMAND_POOL_CREATE_RESET_COMMAND_BUFFER_BIT | VK_COMMAND_POOL_CREATE_TRANSIENT_BIT;
    cpci.queueFamilyIndex = ctx->cfg.compute_queue_family;
    if (vkCreateCommandPool(ctx->device, &cpci, nullptr, &b->cmd_pool) != VK_SUCCESS) return false;

    VkCommandBufferAllocateInfo cbai = {0};
    cbai.sType = VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO;
    cbai.commandPool = b->cmd_pool;
    cbai.level = VK_COMMAND_BUFFER_LEVEL_PRIMARY;
    cbai.commandBufferCount = 1;
    if (vkAllocateCommandBuffers(ctx->device, &cbai, &b->cmd_buf) != VK_SUCCESS) {
        vk_batch_destroy(b);
        return false;
    }

    VkFenceCreateInfo fci = {0};
    fci.sType = VK_STRUCTURE_TYPE_FENCE_CREATE_INFO;
    if (vkCreateFence(ctx->device, &fci, nullptr, &b->fence) != VK_SUCCESS) {
        vk_batch_destroy(b);
        return false;
    }

    if (!ctx->pfn_push_desc) {
        b->ds_cap = 2048;
        VkDescriptorPoolSize psz = {VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, b->ds_cap * 12u};
        VkDescriptorPoolCreateInfo dpci = {0};
        dpci.sType = VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO;
        dpci.maxSets = b->ds_cap;
        dpci.poolSizeCount = 1;
        dpci.pPoolSizes = &psz;
        if (vkCreateDescriptorPool(ctx->device, &dpci, nullptr, &b->ds_pool) != VK_SUCCESS) {
            vk_batch_destroy(b);
            return false;
        }
    }
    return true;
}

void vk_batch_destroy(VkCmdBatch* b) {
    if (!b) return;
    vk_buf_destroy(&b->staging_up);
    vk_buf_destroy(&b->staging_dn);
    if (b->ctx && b->ctx->device != VK_NULL_HANDLE) {
        if (b->ds_pool != VK_NULL_HANDLE) vkDestroyDescriptorPool(b->ctx->device, b->ds_pool, nullptr);
        if (b->fence != VK_NULL_HANDLE) vkDestroyFence(b->ctx->device, b->fence, nullptr);
        if (b->cmd_pool != VK_NULL_HANDLE) vkDestroyCommandPool(b->ctx->device, b->cmd_pool, nullptr);
    }
    memset(b, 0, sizeof(*b));
}

bool vk_batch_begin(VkCmdBatch* b) {
    if (vkResetCommandBuffer(b->cmd_buf, 0) != VK_SUCCESS) return false;
    if (b->ds_pool != VK_NULL_HANDLE) {
        if (vkResetDescriptorPool(b->ctx->device, b->ds_pool, 0) != VK_SUCCESS) return false;
    }
    b->ds_used = 0;
    b->last_pipeline = VK_NULL_HANDLE;

    VkCommandBufferBeginInfo bi = {0};
    bi.sType = VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO;
    bi.flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
    if (vkBeginCommandBuffer(b->cmd_buf, &bi) != VK_SUCCESS) return false;
    b->recording = true;
    return true;
}

void vk_batch_copy(VkCmdBatch* b, VkBufferSlice src, VkBufferSlice dst, VkDeviceSize bytes) {
    if (bytes == 0) return;
    VkBufferCopy region = {src.offset, dst.offset, bytes};
    vkCmdCopyBuffer(b->cmd_buf, src.buffer, dst.buffer, 1, &region);
}

void vk_batch_fill(VkCmdBatch* b, VkBufferSlice dst, VkDeviceSize bytes, uint32_t val) {
    if (bytes == 0) return;
    VkDeviceSize aligned = (bytes + 3u) & ~(VkDeviceSize)3u;
    vkCmdFillBuffer(b->cmd_buf, dst.buffer, dst.offset, aligned, val);
}

static void emit_mem_barrier(VkCommandBuffer cmd, VkPipelineStageFlags src_stage, VkAccessFlags src_acc, VkPipelineStageFlags dst_stage,
                             VkAccessFlags dst_acc) {
    VkMemoryBarrier mb = {0};
    mb.sType = VK_STRUCTURE_TYPE_MEMORY_BARRIER;
    mb.srcAccessMask = src_acc;
    mb.dstAccessMask = dst_acc;
    vkCmdPipelineBarrier(cmd, src_stage, dst_stage, 0, 1, &mb, 0, nullptr, 0, nullptr);
}

void vk_batch_barrier_t2c(VkCmdBatch* b) {
    emit_mem_barrier(b->cmd_buf, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                     VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT);
}

void vk_batch_barrier_c2c(VkCmdBatch* b) {
    emit_mem_barrier(b->cmd_buf, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT | VK_PIPELINE_STAGE_DRAW_INDIRECT_BIT, VK_ACCESS_SHADER_WRITE_BIT,
                     VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT);
}

void vk_batch_barrier_tc2c(VkCmdBatch* b) {
    emit_mem_barrier(b->cmd_buf, VK_PIPELINE_STAGE_TRANSFER_BIT | VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT | VK_PIPELINE_STAGE_DRAW_INDIRECT_BIT,
                     VK_ACCESS_TRANSFER_WRITE_BIT | VK_ACCESS_SHADER_WRITE_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                     VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT);
}

void vk_batch_barrier_c2t(VkCmdBatch* b) {
    emit_mem_barrier(b->cmd_buf, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT | VK_PIPELINE_STAGE_DRAW_INDIRECT_BIT, VK_ACCESS_SHADER_WRITE_BIT,
                     VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_TRANSFER_READ_BIT | VK_ACCESS_TRANSFER_WRITE_BIT);
}

void vk_batch_barrier_t2t(VkCmdBatch* b) {
    emit_mem_barrier(b->cmd_buf, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT,
                     VK_ACCESS_TRANSFER_READ_BIT | VK_ACCESS_TRANSFER_WRITE_BIT);
}

void vk_batch_barrier_c2i(VkCmdBatch* b) {
    emit_mem_barrier(b->cmd_buf, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_PIPELINE_STAGE_DRAW_INDIRECT_BIT,
                     VK_ACCESS_INDIRECT_COMMAND_READ_BIT);
}

void vk_batch_barrier_t2i(VkCmdBatch* b) {
    emit_mem_barrier(b->cmd_buf, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_PIPELINE_STAGE_DRAW_INDIRECT_BIT,
                     VK_ACCESS_INDIRECT_COMMAND_READ_BIT);
}

static bool batch_prepare_dispatch(VkCmdBatch* b, const VkCompiledPipeline* pipe, const VkBufferSlice* bindings, uint32_t num_bindings, const void* push_data,
                                   uint32_t push_bytes) {
    const bool use_push = (b->ctx->pfn_push_desc != nullptr);
    if (!use_push && b->ds_used >= b->ds_cap) {
        if (!vk_batch_submit_and_wait(b)) return false;
        if (!vk_batch_begin(b)) return false;
    }

    uint32_t nb = (num_bindings <= 16u) ? num_bindings : 16u;
    VkDescriptorBufferInfo binfos[16];
    VkWriteDescriptorSet writes[16];
    if (nb > 0) {
        VkBufferSlice dummy = vk_ctx_dummy_buffer(b->ctx);
        for (uint32_t i = 0; i < nb; ++i) {
            VkBufferSlice s = (bindings && vk_slice_valid(bindings[i])) ? bindings[i] : dummy;
            binfos[i] = (VkDescriptorBufferInfo){s.buffer, s.offset, s.range};
            writes[i] = (VkWriteDescriptorSet){
                .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
                .pNext = nullptr,
                .dstSet = VK_NULL_HANDLE,
                .dstBinding = i,
                .dstArrayElement = 0,
                .descriptorCount = 1,
                .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
                .pImageInfo = nullptr,
                .pBufferInfo = &binfos[i],
                .pTexelBufferView = nullptr,
            };
        }
    }

    if (b->last_pipeline != pipe->pipeline) {
        vkCmdBindPipeline(b->cmd_buf, VK_PIPELINE_BIND_POINT_COMPUTE, pipe->pipeline);
        b->last_pipeline = pipe->pipeline;
    }

    if (nb > 0) {
        if (use_push) {
            b->ctx->pfn_push_desc(b->cmd_buf, VK_PIPELINE_BIND_POINT_COMPUTE, pipe->layout, 0, nb, writes);
        } else {
            VkDescriptorSet dset = VK_NULL_HANDLE;
            VkDescriptorSetAllocateInfo dsai = {0};
            dsai.sType = VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO;
            dsai.descriptorPool = b->ds_pool;
            dsai.descriptorSetCount = 1;
            dsai.pSetLayouts = &pipe->ds_layout;
            if (vkAllocateDescriptorSets(b->ctx->device, &dsai, &dset) != VK_SUCCESS) return false;
            ++b->ds_used;
            for (uint32_t i = 0; i < nb; ++i) writes[i].dstSet = dset;
            vkUpdateDescriptorSets(b->ctx->device, nb, writes, 0, nullptr);
            vkCmdBindDescriptorSets(b->cmd_buf, VK_PIPELINE_BIND_POINT_COMPUTE, pipe->layout, 0, 1, &dset, 0, nullptr);
        }
    }
    if (push_data && push_bytes > 0) {
        vkCmdPushConstants(b->cmd_buf, pipe->layout, VK_SHADER_STAGE_COMPUTE_BIT, 0, push_bytes, push_data);
    }
    return true;
}

bool vk_batch_dispatch(VkCmdBatch* b, const VkCompiledPipeline* pipe, const VkBufferSlice* bindings, uint32_t num_bindings, const void* push_data,
                       uint32_t push_bytes, uint32_t gx, uint32_t gy, uint32_t gz) {
    if (!pipe) return false;
    if (gx == 0 || gy == 0 || gz == 0) return true;
    if (!batch_prepare_dispatch(b, pipe, bindings, num_bindings, push_data, push_bytes)) return false;
    vkCmdDispatch(b->cmd_buf, gx, gy, gz);
    return true;
}

bool vk_batch_dispatch_indirect(VkCmdBatch* b, const VkCompiledPipeline* pipe, const VkBufferSlice* bindings, uint32_t num_bindings, const void* push_data,
                                uint32_t push_bytes, VkBufferSlice indirect_buf, VkDeviceSize indirect_offset) {
    if (!pipe || !vk_slice_valid(indirect_buf)) return false;
    if (!batch_prepare_dispatch(b, pipe, bindings, num_bindings, push_data, push_bytes)) return false;
    vkCmdDispatchIndirect(b->cmd_buf, indirect_buf.buffer, indirect_buf.offset + indirect_offset);
    return true;
}

bool vk_batch_submit_and_wait(VkCmdBatch* b) {
    if (!b->recording) return true;
    if (vkEndCommandBuffer(b->cmd_buf) != VK_SUCCESS) return false;
    b->recording = false;
    if (vkResetFences(b->ctx->device, 1, &b->fence) != VK_SUCCESS) return false;
    if (!vk_ctx_submit_queue(b->ctx, b->queue_index, b->cmd_buf, b->fence)) return false;
    return vkWaitForFences(b->ctx->device, 1, &b->fence, VK_TRUE, UINT64_MAX) == VK_SUCCESS;
}

static bool batch_ensure_staging(VkCmdBatch* b, size_t bytes, bool upload) {
    VkBufferAlloc* buf = upload ? &b->staging_up : &b->staging_dn;
    if (buf->buffer != VK_NULL_HANDLE && buf->size >= bytes) return true;
    vk_buf_destroy(buf);
    size_t sz = (bytes < 4096u) ? 4096u : bytes;
    return vk_buf_create(b->ctx, sz, upload ? VK_MEM_HOST_UPLOAD : VK_MEM_HOST_READBACK, buf);
}

bool vk_batch_upload_sync(VkCmdBatch* b, const void* host_src, VkBufferSlice dev_dst, size_t bytes) {
    if (bytes == 0) return true;
    if (!batch_ensure_staging(b, bytes, true)) return false;
    memcpy(b->staging_up.mapped, host_src, bytes);
    if (!vk_batch_begin(b)) return false;
    vk_batch_copy(b, vk_buf_slice(&b->staging_up, 0, bytes), dev_dst, bytes);
    return vk_batch_submit_and_wait(b);
}

bool vk_batch_download_sync(VkCmdBatch* b, VkBufferSlice dev_src, void* host_dst, size_t bytes) {
    if (bytes == 0) return true;
    if (!batch_ensure_staging(b, bytes, false)) return false;
    if (!vk_batch_begin(b)) return false;
    vk_batch_copy(b, dev_src, vk_buf_slice(&b->staging_dn, 0, bytes), bytes);
    if (!vk_batch_submit_and_wait(b)) return false;
    memcpy(host_dst, b->staging_dn.mapped, bytes);
    return true;
}

/* ============================================================================
 * VkDeviceContext Implementation
 * ============================================================================ */
static bool validate_pipe_cache_header(const void* blob, size_t sz, const VkDeviceFftConfig* cfg) {
    if (!blob || !cfg || sz < sizeof(VkPipelineCacheHeaderVersionOne)) return false;
    VkPipelineCacheHeaderVersionOne hdr;
    memcpy(&hdr, blob, sizeof(hdr));
    if (hdr.headerSize < sizeof(VkPipelineCacheHeaderVersionOne) || (size_t)hdr.headerSize > sz) return false;
    if (hdr.headerVersion != VK_PIPELINE_CACHE_HEADER_VERSION_ONE) return false;
    if (hdr.vendorID != cfg->vendor_id || hdr.deviceID != cfg->device_id) return false;
    if (memcmp(hdr.pipelineCacheUUID, cfg->pipeline_cache_uuid, VK_UUID_SIZE) != 0) return false;
    return true;
}

static void* read_validated_pipe_cache_file(const char* path, const VkDeviceFftConfig* cfg, size_t* out_sz, bool* out_valid) {
    if (out_sz) *out_sz = 0;
    if (out_valid) *out_valid = false;
    if (!path || path[0] == '\0') return nullptr;
    FILE* fp = fopen(path, "rb");
    if (!fp) return nullptr;
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return nullptr;
    }
    long len = ftell(fp);
    if (len <= 0 || len > (long)(128u * 1024u * 1024u)) {
        fclose(fp);
        return nullptr;
    }
    rewind(fp);
    void* blob = malloc((size_t)len);
    if (!blob) {
        fclose(fp);
        return nullptr;
    }
    if (fread(blob, 1, (size_t)len, fp) != (size_t)len) {
        free(blob);
        fclose(fp);
        return nullptr;
    }
    fclose(fp);
    if (!validate_pipe_cache_header(blob, (size_t)len, cfg)) {
        free(blob);
        return nullptr;
    }
    if (out_sz) *out_sz = (size_t)len;
    if (out_valid) *out_valid = true;
    return blob;
}

static bool device_is_disabled_in_spares_conf(const char* dev_name) {
    if (!dev_name || dev_name[0] == '\0') return false;
    char dir[384], path[512];
    vk_os_default_cache_dir(dir, sizeof(dir));
    snprintf(path, sizeof(path), "%s/vulkan_spares.conf", dir);
    FILE* f = fopen(path, "r");
    if (!f) return false;
    char line[1024];
    bool disabled = false;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        char* p1 = strchr(line, '|');
        if (!p1) continue;
        *p1 = '\0';
        if (strcmp(line, dev_name) != 0) continue;
        int opt_s = 0, auto_ok = 1, ev_cal = 0, bls_sp = -1, gb_sp = -1, ev_auto = 0;
        unsigned long long min_aov = 0ULL, min_ihs = 0ULL;
        unsigned int max_m = 0U;
        double ratio = 0.0, bls_r = 0.0, gb_r = 0.0;
        int nf = sscanf(p1 + 1, "%d|%llu|%llu|%u|%lf|%d|%d|%lf|%lf|%d|%d|%d", &opt_s, &min_aov, &min_ihs, &max_m, &ratio, &auto_ok, &ev_cal, &bls_r, &gb_r,
                        &bls_sp, &gb_sp, &ev_auto);
        if (nf >= 6 && auto_ok == 0 && (nf < 12 || ev_auto == 0)) {
            disabled = true;
        }
        break;
    }
    fclose(f);
    return disabled;
}

static void load_pipe_cache(VkDeviceContext* ctx) {
    VkPipelineCacheCreateInfo scratch_ci = {0};
    scratch_ci.sType = VK_STRUCTURE_TYPE_PIPELINE_CACHE_CREATE_INFO;
    (void)vkCreatePipelineCache(ctx->device, &scratch_ci, nullptr, &ctx->scratch_pipeline_cache);

    size_t sz = 0;
    bool valid = false;
    void* blob = ctx->pipe_cache_persist_enabled ? read_validated_pipe_cache_file(ctx->pipeline_cache_path, &ctx->cfg, &sz, &valid) : nullptr;
    VkPipelineCacheCreateInfo pci = {0};
    pci.sType = VK_STRUCTURE_TYPE_PIPELINE_CACHE_CREATE_INFO;
    pci.initialDataSize = valid ? sz : 0u;
    pci.pInitialData = valid ? blob : nullptr;
    if (vkCreatePipelineCache(ctx->device, &pci, nullptr, &ctx->pipeline_cache) != VK_SUCCESS) {
        valid = false;
        sz = 0;
        pci.initialDataSize = 0;
        pci.pInitialData = nullptr;
        vkCreatePipelineCache(ctx->device, &pci, nullptr, &ctx->pipeline_cache);
    }
    ctx->pipe_cache_loaded_valid = valid;
    ctx->loaded_pipe_cache_bytes = valid ? sz : 0u;
    ctx->pipe_cache_dirty = false;
    atomic_init(&ctx->pipe_cache_new_misses, 0u);
    free(blob);
}

static void save_pipe_cache(VkDeviceContext* ctx) {
    if (!ctx || !ctx->pipe_cache_persist_enabled) return;
    if (ctx->pipeline_cache == VK_NULL_HANDLE || ctx->pipeline_cache_path[0] == '\0') return;
    size_t sz = 0;
    if (vkGetPipelineCacheData(ctx->device, ctx->pipeline_cache, &sz, nullptr) != VK_SUCCESS || sz == 0) return;
    void* blob = malloc(sz);
    if (!blob) return;
    if (vkGetPipelineCacheData(ctx->device, ctx->pipeline_cache, &sz, blob) == VK_SUCCESS && validate_pipe_cache_header(blob, sz, &ctx->cfg)) {
        mkdir_p_parent_ctx(ctx->pipeline_cache_path);
        static _Atomic uint64_t g_pipe_tmp_seq = 0;
        uint64_t seq = atomic_fetch_add_explicit(&g_pipe_tmp_seq, 1u, memory_order_relaxed);
        char tmp[592];
        snprintf(tmp, sizeof(tmp), "%s.tmp.%ld.%llu", ctx->pipeline_cache_path, vk_os_getpid(), (unsigned long long)seq);
        FILE* fp = fopen(tmp, "wb");
        if (fp) {
            bool wrote_ok = (fwrite(blob, 1, sz, fp) == sz);
            fclose(fp);
            if (wrote_ok && vk_os_replace_file(tmp, ctx->pipeline_cache_path)) {
                ctx->pipe_cache_loaded_valid = true;
                ctx->loaded_pipe_cache_bytes = sz;
                ctx->pipe_cache_dirty = false;
                atomic_store_explicit(&ctx->pipe_cache_new_misses, 0u, memory_order_relaxed);
            } else {
                remove(tmp);
            }
        }
    }
    free(blob);
}

void vk_ctx_set_persist_enabled(VkDeviceContext* ctx, bool enabled) {
    if (ctx) ctx->pipe_cache_persist_enabled = enabled;
}

bool vk_ctx_persist_enabled(const VkDeviceContext* ctx) { return ctx ? ctx->pipe_cache_persist_enabled : false; }

void vk_ctx_prune_cache_files(const uint64_t* keep_vendor_dev, size_t n_keep) {
    char dir[384];
    vk_os_default_cache_dir(dir, sizeof(dir));
    vk_os_prune_pipe_caches(dir, vk_kernel_code_hash(), keep_vendor_dev, n_keep);
}

static void probe_cache_path(char* out, size_t out_cap);

void vk_ctx_prune_probes(const char* const* disabled_dev_names, size_t n_disabled) {
    char path[512];
    probe_cache_path(path, sizeof(path));
    FILE* in = fopen(path, "r");
    if (!in) return;
    const char* cur_hash = vk_kernel_code_hash();
    char** kept = nullptr;
    size_t kept_n = 0u, kept_cap = 0u;
    char line[1024];
    while (fgets(line, sizeof(line), in)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        bool drop = false;
        const char* p1 = strchr(line, '|');
        const char* p2 = p1 ? strchr(p1 + 1, '|') : nullptr;
        const char* p3 = p2 ? strchr(p2 + 1, '|') : nullptr;
        if (p1 && p2 && cur_hash && cur_hash[0] != '\0') {
            size_t hlen = (size_t)(p2 - (p1 + 1));
            if (hlen != strlen(cur_hash) || strncmp(p1 + 1, cur_hash, hlen) != 0) drop = true;
        }
        if (!drop && p2 && p3 && disabled_dev_names && n_disabled > 0u) {
            size_t dlen = (size_t)(p3 - (p2 + 1));
            for (size_t d = 0u; d < n_disabled; ++d) {
                if (disabled_dev_names[d] && strlen(disabled_dev_names[d]) == dlen && strncmp(p2 + 1, disabled_dev_names[d], dlen) == 0) {
                    drop = true;
                    break;
                }
            }
        }
        if (!drop) {
            if (kept_n == kept_cap) {
                size_t nc = kept_cap ? kept_cap * 2u : 8u;
                char** nk = (char**)realloc(kept, nc * sizeof(char*));
                if (!nk) break;
                kept = nk;
                kept_cap = nc;
            }
            kept[kept_n++] = strdup(line);
        }
    }
    fclose(in);

    char tmp[592];
    snprintf(tmp, sizeof(tmp), "%s.tmp.%ld", path, vk_os_getpid());
    FILE* fp = fopen(tmp, "w");
    if (fp) {
        fprintf(fp, "# ihsnpeaks vulkan device probe cache v1\n");
        for (size_t i = 0u; i < kept_n; ++i) fputs(kept[i], fp);
        fclose(fp);
        (void)vk_os_replace_file(tmp, path);
    }
    for (size_t i = 0u; i < kept_n; ++i) free(kept[i]);
    free(kept);
}

static void probe_cache_path(char* out, size_t out_cap) {
    char dir[384];
    vk_os_default_cache_dir(dir, sizeof(dir));
    snprintf(out, out_cap, "%s/vulkan_probes.conf", dir);
}

static void probe_cache_key(const VkDeviceFftConfig* cfg, char* out, size_t out_cap) {
    char id_key[384];
    vk_device_identity_key(cfg, id_key, sizeof(id_key));
    snprintf(out, out_cap, "v1|%s|%s", vk_kernel_code_hash(), id_key);
}

static void load_probe_cache(VkDeviceContext* ctx) {
    char path[512];
    probe_cache_path(path, sizeof(path));
    FILE* fp = fopen(path, "r");
    if (!fp) return;
    char want_key[512];
    probe_cache_key(&ctx->cfg, want_key, sizeof(want_key));
    char line[1024];
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        char* tab = strchr(line, '\t');
        if (!tab) continue;
        *tab = '\0';
        if (strcmp(line, want_key) != 0) continue;
        unsigned sg_raw = 0, sg_eff = 0, sg_lin = 0, sg_xor = 0, df_ok = 0, df_vk = 0, f16_ok = 0;
        double f64_ratio = 0.0;
        if (sscanf(tab + 1, "%u %u %u %u %u %u %u %lf", &sg_raw, &sg_eff, &sg_lin, &sg_xor, &df_ok, &df_vk, &f16_ok, &f64_ratio) >= 7) {
            ctx->probe_res.sg_probed = true;
            ctx->probe_res.raw_sg_size = sg_raw;
            ctx->probe_res.effective_sg_size = sg_eff;
            ctx->probe_res.sg_linear_ok = (sg_lin != 0u);
            ctx->probe_res.sg_xor_ok = (sg_xor != 0u);
            ctx->probe_res.df_kat_probed = true;
            ctx->probe_res.df_kat_passed = (df_ok != 0u);
            ctx->probe_res.df_use_veltkamp = (df_vk != 0u);
            ctx->probe_res.fp16_kat_probed = true;
            ctx->probe_res.fp16_kat_passed = (f16_ok != 0u);
            if (f64_ratio > 0.0) {
                ctx->probe_res.fp64_probed = true;
                ctx->probe_res.fp64_to_fp32_ratio = f64_ratio;
            }
        }
        break;
    }
    fclose(fp);
}

void vk_ctx_save_probes(VkDeviceContext* ctx) {
    if (!ctx || !ctx->pipe_cache_persist_enabled) return;
    char path[512];
    probe_cache_path(path, sizeof(path));
    mkdir_p_parent_ctx(path);
    char key[512];
    probe_cache_key(&ctx->cfg, key, sizeof(key));

    /* Preserve other devices' entries */
    char** kept = nullptr;
    size_t kept_n = 0, kept_cap = 0;
    FILE* in = fopen(path, "r");
    if (in) {
        char line[1024];
        while (fgets(line, sizeof(line), in)) {
            if (line[0] == '#' || line[0] == '\n') continue;
            size_t kl = strlen(key);
            if (strncmp(line, key, kl) == 0 && line[kl] == '\t') continue;
            if (kept_n == kept_cap) {
                size_t nc = kept_cap ? kept_cap * 2u : 8u;
                char** nk = (char**)realloc(kept, nc * sizeof(char*));
                if (!nk) break;
                kept = nk;
                kept_cap = nc;
            }
            kept[kept_n++] = strdup(line);
        }
        fclose(in);
    }

    char tmp[592];
    snprintf(tmp, sizeof(tmp), "%s.tmp.%ld", path, vk_os_getpid());
    FILE* fp = fopen(tmp, "w");
    if (fp) {
        fprintf(fp, "# ihsnpeaks vulkan device probe cache v1\n");
        for (size_t i = 0; i < kept_n; ++i) fputs(kept[i], fp);
        fprintf(fp, "%s\t%u %u %u %u %u %u %u %.6f\n", key, (unsigned)ctx->probe_res.raw_sg_size, (unsigned)ctx->probe_res.effective_sg_size,
                ctx->probe_res.sg_linear_ok ? 1u : 0u, ctx->probe_res.sg_xor_ok ? 1u : 0u, ctx->probe_res.df_kat_passed ? 1u : 0u,
                ctx->probe_res.df_use_veltkamp ? 1u : 0u, ctx->probe_res.fp16_kat_passed ? 1u : 0u, ctx->probe_res.fp64_to_fp32_ratio);
        fclose(fp);
        (void)vk_os_replace_file(tmp, path);
    }
    for (size_t i = 0; i < kept_n; ++i) free(kept[i]);
    free(kept);
}

void vk_ctx_save_pipeline_cache(VkDeviceContext* ctx) {
    if (ctx) save_pipe_cache(ctx);
}

static VkDeviceContext* create_vk_context(int device_id, char* err_out, size_t err_cap) {
    double t_init_start = vk_now_ms();
    const VkDeviceDescriptor* devs = nullptr;
    size_t ndevs = vk_enumerate_devices(&devs);
    if (device_id < 0 || (size_t)device_id >= ndevs) {
        if (err_out && err_cap > 0) {
            snprintf(err_out, err_cap, "Invalid Vulkan device ID %d (available: %zu)", device_id, ndevs);
        }
        return nullptr;
    }

    VkDeviceContext* ctx = (VkDeviceContext*)calloc(1, sizeof(*ctx));
    if (!ctx) return nullptr;
    ctx->device_id = device_id;
    ctx->desc = devs[device_id];
    vk_device_fft_config_query(&ctx->desc, &ctx->cfg);
    vkGetPhysicalDeviceMemoryProperties(ctx->desc.phys_dev, &ctx->mem_props);

    uint32_t nq = (ctx->cfg.compute_queue_count < 8u) ? (uint32_t)ctx->cfg.compute_queue_count : 8u;
    if (nq == 0) nq = 1;
    float prio[8];
    for (uint32_t i = 0; i < nq; ++i) prio[i] = 1.0f;

    VkDeviceQueueCreateInfo qci = {0};
    qci.sType = VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO;
    qci.queueFamilyIndex = ctx->cfg.compute_queue_family;
    qci.queueCount = nq;
    qci.pQueuePriorities = prio;

    const char* exts[12];
    uint32_t nexts = 0;
    if (has_dev_ext(ctx->desc.phys_dev, "VK_KHR_portability_subset")) {
        exts[nexts++] = "VK_KHR_portability_subset";
    }

    VkPhysicalDeviceFeatures2 f2 = {0};
    f2.sType = VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_FEATURES_2;
    if (ctx->cfg.has_fp64) f2.features.shaderFloat64 = VK_TRUE;

    VkPhysicalDeviceVulkan12Features f12 = {0};
    f12.sType = VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_VULKAN_1_2_FEATURES;
    VkPhysicalDeviceFloat16Int8FeaturesKHR f16i8 = {0};
    f16i8.sType = VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_FLOAT16_INT8_FEATURES_KHR;
    VkPhysicalDevice16BitStorageFeatures f16s = {0};
    f16s.sType = VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_16BIT_STORAGE_FEATURES;
    VkPhysicalDeviceSubgroupSizeControlFeatures sg_ctrl = {0};
    sg_ctrl.sType = VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_SUBGROUP_SIZE_CONTROL_FEATURES;

    void** tail = &f2.pNext;
    if (ctx->cfg.has_fp16) {
        if (ctx->cfg.api_version >= VK_API_VERSION_1_2) {
            f12.shaderFloat16 = VK_TRUE;
            *tail = &f12;
            tail = &f12.pNext;
            f16s.storageBuffer16BitAccess = VK_TRUE;
            *tail = &f16s;
            tail = &f16s.pNext;
        } else {
            exts[nexts++] = VK_KHR_SHADER_FLOAT16_INT8_EXTENSION_NAME;
            exts[nexts++] = VK_KHR_16BIT_STORAGE_EXTENSION_NAME;
            f16i8.shaderFloat16 = VK_TRUE;
            f16s.storageBuffer16BitAccess = VK_TRUE;
            *tail = &f16i8;
            tail = &f16i8.pNext;
            *tail = &f16s;
            tail = &f16s.pNext;
        }
    }
    if (ctx->cfg.has_subgroup_size_control) {
        if (ctx->cfg.api_version < VK_API_VERSION_1_3 && has_dev_ext(ctx->desc.phys_dev, VK_EXT_SUBGROUP_SIZE_CONTROL_EXTENSION_NAME)) {
            exts[nexts++] = VK_EXT_SUBGROUP_SIZE_CONTROL_EXTENSION_NAME;
        }
        sg_ctrl.subgroupSizeControl = VK_TRUE;
        sg_ctrl.computeFullSubgroups = ctx->cfg.disable_full_subgroups ? VK_FALSE : VK_TRUE;
        *tail = &sg_ctrl;
        tail = &sg_ctrl.pNext;
    }
#ifdef VK_EXT_SHADER_ATOMIC_FLOAT_EXTENSION_NAME
    VkPhysicalDeviceShaderAtomicFloatFeaturesEXT af_feat = {0};
    af_feat.sType = VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_SHADER_ATOMIC_FLOAT_FEATURES_EXT;
    if ((ctx->cfg.has_atomic_f32 || ctx->cfg.has_atomic_f64) && has_dev_ext(ctx->desc.phys_dev, VK_EXT_SHADER_ATOMIC_FLOAT_EXTENSION_NAME)) {
        exts[nexts++] = VK_EXT_SHADER_ATOMIC_FLOAT_EXTENSION_NAME;
        af_feat.shaderBufferFloat32AtomicAdd = ctx->cfg.has_atomic_f32 ? VK_TRUE : VK_FALSE;
        af_feat.shaderBufferFloat64AtomicAdd = ctx->cfg.has_atomic_f64 ? VK_TRUE : VK_FALSE;
        *tail = &af_feat;
        tail = &af_feat.pNext;
    }
#endif
    if (ctx->cfg.has_push_descriptor) {
        exts[nexts++] = VK_KHR_PUSH_DESCRIPTOR_EXTENSION_NAME;
    }
#ifdef VK_EXT_PIPELINE_CREATION_FEEDBACK_EXTENSION_NAME
    if (ctx->cfg.api_version >= VK_API_VERSION_1_3) {
        ctx->has_pipe_feedback = true;
    } else if (has_dev_ext(ctx->desc.phys_dev, VK_EXT_PIPELINE_CREATION_FEEDBACK_EXTENSION_NAME)) {
        exts[nexts++] = VK_EXT_PIPELINE_CREATION_FEEDBACK_EXTENSION_NAME;
        ctx->has_pipe_feedback = true;
    }
#endif

    VkDeviceCreateInfo dci = {0};
    dci.sType = VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO;
    dci.pNext = &f2;
    dci.queueCreateInfoCount = 1;
    dci.pQueueCreateInfos = &qci;
    dci.enabledExtensionCount = nexts;
    dci.ppEnabledExtensionNames = (nexts > 0) ? exts : nullptr;

    VkResult r = vkCreateDevice(ctx->desc.phys_dev, &dci, nullptr, &ctx->device);
    if (r != VK_SUCCESS) {
        if (err_out && err_cap > 0) {
            snprintf(err_out, err_cap, "vkCreateDevice failed on '%s' (VkResult=%d)", ctx->desc.name, (int)r);
        }
        free(ctx);
        return nullptr;
    }

    if (ctx->cfg.has_push_descriptor) {
        ctx->pfn_push_desc = (PFN_vkCmdPushDescriptorSetKHR)vkGetDeviceProcAddr(ctx->device, "vkCmdPushDescriptorSetKHR");
    }

    ctx->num_queues = nq;
    for (uint32_t i = 0; i < nq; ++i) {
        vkGetDeviceQueue(ctx->device, ctx->cfg.compute_queue_family, i, &ctx->queues[i]);
        vk_mutex_init(&ctx->queue_mtxs[i]);
    }
    vk_rwlock_init(&ctx->pipe_rwlock);
    vk_mutex_init(&ctx->probe_mtx);
    ctx->pipe_buckets = (PipeCacheEntry*)calloc(256u, sizeof(PipeCacheEntry));
    ctx->pipe_mask = ctx->pipe_buckets ? 255u : 0u;

    ctx->pipe_cache_persist_enabled = !device_is_disabled_in_spares_conf(ctx->desc.name);
    resolve_pipe_cache_path(&ctx->cfg, ctx->pipeline_cache_path, sizeof(ctx->pipeline_cache_path));
    load_pipe_cache(ctx);
    load_probe_cache(ctx);
    if (!vk_buf_create(ctx, 64, VK_MEM_DEVICE_LOCAL, &ctx->dummy_buf)) {
        if (err_out && err_cap > 0) {
            snprintf(err_out, err_cap, "vk_buf_create failed for Vulkan dummy buffer on '%s'", ctx->desc.name);
        }
        free(ctx->pipe_buckets);
        free(ctx);
        return nullptr;
    }
    ctx->init_ms = vk_now_ms() - t_init_start;
    return ctx;
}

static vk_mutex_t g_ctx_mtx = VK_MUTEX_INITIALIZER;
static VkDeviceContext* g_ctxs[32] = {nullptr};

VkDeviceContext* vk_ctx_get_shared(int device_id, char* err_out, size_t err_cap) {
    if (device_id < 0 || device_id >= 32) {
        if (err_out && err_cap > 0) {
            snprintf(err_out, err_cap, "Invalid Vulkan device ID %d", device_id);
        }
        return nullptr;
    }
    vk_mutex_lock(&g_ctx_mtx);
    VkDeviceContext* ctx = g_ctxs[device_id];
    if (!ctx) {
        ctx = create_vk_context(device_id, err_out, err_cap);
        g_ctxs[device_id] = ctx;
    }
    vk_mutex_unlock(&g_ctx_mtx);
    return ctx;
}

void vk_ctx_shutdown_all(void) {
    vk_mutex_lock(&g_ctx_mtx);
    for (int i = 0; i < 32; ++i) {
        VkDeviceContext* ctx = g_ctxs[i];
        if (!ctx) continue;
        g_ctxs[i] = nullptr;
        if (ctx->device != VK_NULL_HANDLE) {
            if (vkDeviceWaitIdle) vkDeviceWaitIdle(ctx->device);
            if (ctx->pipe_cache_persist_enabled && ctx->pipeline_cache != VK_NULL_HANDLE) {
                uint64_t misses = atomic_load_explicit(&ctx->pipe_cache_new_misses, memory_order_relaxed);
                if ((!ctx->pipe_cache_loaded_valid && ctx->num_pipes > 0u) || misses > 0u) {
                    save_pipe_cache(ctx);
                }
            }
            vk_buf_destroy(&ctx->dummy_buf);
            if (ctx->pipe_buckets) {
                size_t cap = ctx->pipe_mask + 1u;
                for (size_t b = 0; b < cap; ++b) {
                    if (ctx->pipe_buckets[b].occupied && ctx->pipe_buckets[b].pipe) {
                        if (ctx->pipe_buckets[b].pipe->pipeline != VK_NULL_HANDLE) {
                            vkDestroyPipeline(ctx->device, ctx->pipe_buckets[b].pipe->pipeline, nullptr);
                        }
                        free(ctx->pipe_buckets[b].pipe);
                    }
                }
                free(ctx->pipe_buckets);
            }
            for (size_t m = 0; m < (size_t)VK_SHADER_COUNT; ++m) {
                if (ctx->modules[m] != VK_NULL_HANDLE) {
                    vkDestroyShaderModule(ctx->device, ctx->modules[m], nullptr);
                }
            }
            for (size_t p = 0; p < ctx->num_pls; ++p) {
                if (ctx->pls[p].layout != VK_NULL_HANDLE) {
                    vkDestroyPipelineLayout(ctx->device, ctx->pls[p].layout, nullptr);
                }
            }
            free(ctx->pls);
            for (size_t d = 0; d < ctx->num_dsls; ++d) {
                if (ctx->dsls[d].layout != VK_NULL_HANDLE) {
                    vkDestroyDescriptorSetLayout(ctx->device, ctx->dsls[d].layout, nullptr);
                }
            }
            free(ctx->dsls);
            if (ctx->scratch_pipeline_cache != VK_NULL_HANDLE) {
                vkDestroyPipelineCache(ctx->device, ctx->scratch_pipeline_cache, nullptr);
            }
            if (ctx->pipeline_cache != VK_NULL_HANDLE) {
                vkDestroyPipelineCache(ctx->device, ctx->pipeline_cache, nullptr);
            }
            vkDestroyDevice(ctx->device, nullptr);
        }
        for (uint32_t q = 0; q < ctx->num_queues; ++q) {
            vk_mutex_destroy(&ctx->queue_mtxs[q]);
        }
        vk_rwlock_destroy(&ctx->pipe_rwlock);
        vk_mutex_destroy(&ctx->probe_mtx);
        free(ctx);
    }
    vk_mutex_unlock(&g_ctx_mtx);
}

const VkDeviceDescriptor* vk_ctx_desc(const VkDeviceContext* ctx) { return &ctx->desc; }
const VkDeviceFftConfig* vk_ctx_config(const VkDeviceContext* ctx) { return &ctx->cfg; }
VkDevice vk_ctx_device(const VkDeviceContext* ctx) { return ctx->device; }
uint32_t vk_ctx_queue_family(const VkDeviceContext* ctx) { return ctx->cfg.compute_queue_family; }
uint32_t vk_ctx_queue_count(const VkDeviceContext* ctx) { return ctx->num_queues; }
VkBufferSlice vk_ctx_dummy_buffer(const VkDeviceContext* ctx) { return vk_buf_slice(&ctx->dummy_buf, 0, VK_WHOLE_SIZE); }

int vk_ctx_find_memory_type(const VkDeviceContext* ctx, uint32_t type_bits, VkBufferMemKind kind) {
    const VkPhysicalDeviceMemoryProperties* mp = &ctx->mem_props;
    VkMemoryPropertyFlags req_list[3];
    VkMemoryPropertyFlags avoid_list[3];
    int n_tries = 0;

    if (kind == VK_MEM_DEVICE_LOCAL) {
        if (ctx->cfg.is_discrete_gpu) {
            req_list[n_tries] = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT;
            avoid_list[n_tries++] = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT;
        }
        req_list[n_tries] = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT;
        avoid_list[n_tries++] = 0;
        req_list[n_tries] = 0;
        avoid_list[n_tries++] = 0;
    } else if (kind == VK_MEM_UMA_UPLOAD) {
        req_list[n_tries] = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT | VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
        avoid_list[n_tries++] = 0;
        req_list[n_tries] = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
        avoid_list[n_tries++] = 0;
    } else if (kind == VK_MEM_UMA_READBACK) {
        req_list[n_tries] = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT | VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT |
                            VK_MEMORY_PROPERTY_HOST_CACHED_BIT;
        avoid_list[n_tries++] = 0;
        req_list[n_tries] = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT | VK_MEMORY_PROPERTY_HOST_CACHED_BIT;
        avoid_list[n_tries++] = 0;
        req_list[n_tries] = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
        avoid_list[n_tries++] = 0;
    } else if (kind == VK_MEM_HOST_READBACK) {
        req_list[n_tries] = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT | VK_MEMORY_PROPERTY_HOST_CACHED_BIT;
        avoid_list[n_tries++] = 0;
        req_list[n_tries] = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
        avoid_list[n_tries++] = 0;
    } else {
        req_list[n_tries] = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
        avoid_list[n_tries++] = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT;
        req_list[n_tries] = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
        avoid_list[n_tries++] = 0;
    }

    for (int t = 0; t < n_tries; ++t) {
        for (uint32_t i = 0; i < mp->memoryTypeCount; ++i) {
            if (!(type_bits & (1u << i))) continue;
            VkMemoryPropertyFlags f = mp->memoryTypes[i].propertyFlags;
            if ((f & req_list[t]) == req_list[t] && (f & avoid_list[t]) == 0) {
                return (int)i;
            }
        }
    }
    return -1;
}

bool vk_ctx_submit_queue(VkDeviceContext* ctx, uint32_t queue_idx, VkCommandBuffer cmd, VkFence fence) {
    uint32_t qi = queue_idx % ctx->num_queues;
    vk_mutex_lock(&ctx->queue_mtxs[qi]);
    VkSubmitInfo si = {0};
    si.sType = VK_STRUCTURE_TYPE_SUBMIT_INFO;
    si.commandBufferCount = 1;
    si.pCommandBuffers = &cmd;
    VkResult r = vkQueueSubmit(ctx->queues[qi], 1, &si, fence);
    vk_mutex_unlock(&ctx->queue_mtxs[qi]);
    return r == VK_SUCCESS;
}

static VkShaderModule get_or_create_mod_unlocked(VkDeviceContext* ctx, VkShaderId id) {
    if ((unsigned)id >= (unsigned)VK_SHADER_COUNT) return VK_NULL_HANDLE;
    if (ctx->modules[id] != VK_NULL_HANDLE) return ctx->modules[id];
    const VkEmbeddedSpirv* spv = vk_get_embedded_spirv(id);
    if (!spv) return VK_NULL_HANDLE;
    VkShaderModuleCreateInfo ci = {0};
    ci.sType = VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO;
    ci.codeSize = spv->word_count * sizeof(uint32_t);
    ci.pCode = spv->words;
    VkShaderModule mod = VK_NULL_HANDLE;
    if (vkCreateShaderModule(ctx->device, &ci, nullptr, &mod) != VK_SUCCESS) return VK_NULL_HANDLE;
    ctx->modules[id] = mod;
    return mod;
}

static VkDescriptorSetLayout get_or_create_dsl_unlocked(VkDeviceContext* ctx, uint32_t nb) {
    for (size_t i = 0; i < ctx->num_dsls; ++i) {
        if (ctx->dsls[i].num_bindings == nb) return ctx->dsls[i].layout;
    }
    VkDescriptorSetLayoutBinding binds[16];
    uint32_t n = (nb <= 16u) ? nb : 16u;
    for (uint32_t i = 0; i < n; ++i) {
        memset(&binds[i], 0, sizeof(binds[i]));
        binds[i].binding = i;
        binds[i].descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER;
        binds[i].descriptorCount = 1;
        binds[i].stageFlags = VK_SHADER_STAGE_COMPUTE_BIT;
    }
    VkDescriptorSetLayoutCreateInfo ci = {0};
    ci.sType = VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO;
    if (ctx->pfn_push_desc) {
        ci.flags = VK_DESCRIPTOR_SET_LAYOUT_CREATE_PUSH_DESCRIPTOR_BIT_KHR;
    }
    ci.bindingCount = n;
    ci.pBindings = (n > 0) ? binds : nullptr;
    if (ctx->num_dsls == ctx->cap_dsls) {
        size_t ncap = (ctx->cap_dsls == 0u) ? 24u : (ctx->cap_dsls * 2u);
        DslEntry* nd = (DslEntry*)realloc(ctx->dsls, ncap * sizeof(*nd));
        if (!nd) return VK_NULL_HANDLE;
        ctx->dsls = nd;
        ctx->cap_dsls = ncap;
    }
    VkDescriptorSetLayout dsl = VK_NULL_HANDLE;
    if (vkCreateDescriptorSetLayout(ctx->device, &ci, nullptr, &dsl) != VK_SUCCESS) return VK_NULL_HANDLE;
    ctx->dsls[ctx->num_dsls++] = (DslEntry){nb, dsl};
    return dsl;
}

static VkPipelineLayout get_or_create_pl_unlocked(VkDeviceContext* ctx, uint32_t nb, uint32_t pcb) {
    uint64_t key = ((uint64_t)nb << 32) | pcb;
    for (size_t i = 0; i < ctx->num_pls; ++i) {
        if (ctx->pls[i].key == key) return ctx->pls[i].layout;
    }
    if (ctx->num_pls == ctx->cap_pls) {
        size_t ncap = (ctx->cap_pls == 0u) ? 64u : (ctx->cap_pls * 2u);
        PlEntry* np = (PlEntry*)realloc(ctx->pls, ncap * sizeof(*np));
        if (!np) return VK_NULL_HANDLE;
        ctx->pls = np;
        ctx->cap_pls = ncap;
    }
    VkDescriptorSetLayout dsl = get_or_create_dsl_unlocked(ctx, nb);
    if (nb > 0 && dsl == VK_NULL_HANDLE) return VK_NULL_HANDLE;
    VkPushConstantRange pcr = {VK_SHADER_STAGE_COMPUTE_BIT, 0, pcb};
    VkPipelineLayoutCreateInfo ci = {0};
    ci.sType = VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO;
    ci.setLayoutCount = (nb > 0) ? 1u : 0u;
    ci.pSetLayouts = (nb > 0) ? &dsl : nullptr;
    ci.pushConstantRangeCount = (pcb > 0) ? 1u : 0u;
    ci.pPushConstantRanges = (pcb > 0) ? &pcr : nullptr;
    VkPipelineLayout pl = VK_NULL_HANDLE;
    if (vkCreatePipelineLayout(ctx->device, &ci, nullptr, &pl) != VK_SUCCESS) return VK_NULL_HANDLE;
    ctx->pls[ctx->num_pls++] = (PlEntry){key, pl};
    return pl;
}

static PipeCacheEntry* pipe_table_find_entry(VkDeviceContext* ctx, uint64_t h, const VkPipeKey* k) {
    if (!ctx->pipe_buckets) return nullptr;
    size_t idx = (size_t)h & ctx->pipe_mask;
    for (;;) {
        PipeCacheEntry* e = &ctx->pipe_buckets[idx];
        if (!e->occupied) return nullptr;
        if (e->hash == h && pipe_key_eq(&e->key, k)) return e;
        idx = (idx + 1u) & ctx->pipe_mask;
    }
}

static bool pipe_table_grow_unlocked(VkDeviceContext* ctx) {
    size_t old_cap = ctx->pipe_buckets ? (ctx->pipe_mask + 1u) : 0u;
    size_t new_cap = (old_cap == 0u) ? 256u : (old_cap * 2u);
    PipeCacheEntry* nb = (PipeCacheEntry*)calloc(new_cap, sizeof(PipeCacheEntry));
    if (!nb) return false;
    size_t nmask = new_cap - 1u;
    for (size_t i = 0u; i < old_cap; ++i) {
        if (ctx->pipe_buckets[i].occupied) {
            size_t idx = (size_t)ctx->pipe_buckets[i].hash & nmask;
            while (nb[idx].occupied) idx = (idx + 1u) & nmask;
            nb[idx] = ctx->pipe_buckets[i];
        }
    }
    free(ctx->pipe_buckets);
    ctx->pipe_buckets = nb;
    ctx->pipe_mask = nmask;
    return true;
}

static bool compile_single_vk_pipeline(VkDeviceContext* ctx, const VkPipeKey* key, VkShaderModule mod, VkPipelineLayout pl, VkPipelineCache cache,
                                       VkPipeline* out_pipe, bool* out_cache_hit) {
    if (out_pipe) *out_pipe = VK_NULL_HANDLE;
    if (out_cache_hit) *out_cache_hit = false;
    if (!ctx || !key || mod == VK_NULL_HANDLE || pl == VK_NULL_HANDLE) return false;

    VkSpecializationMapEntry entries[16];
    uint32_t vals[16];
    uint32_t ns = (key->num_specs <= 16u) ? key->num_specs : 16u;
    for (uint32_t i = 0u; i < ns; ++i) {
        entries[i].constantID = key->specs[i].constant_id;
        entries[i].offset = (uint32_t)(i * sizeof(uint32_t));
        entries[i].size = sizeof(uint32_t);
        vals[i] = key->specs[i].value;
    }
    VkSpecializationInfo spec_info = {0};
    spec_info.mapEntryCount = ns;
    spec_info.pMapEntries = (ns > 0u) ? entries : nullptr;
    spec_info.dataSize = (size_t)ns * sizeof(uint32_t);
    spec_info.pData = (ns > 0u) ? vals : nullptr;

    VkPipelineShaderStageRequiredSubgroupSizeCreateInfo req_sg = {0};
    req_sg.sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_REQUIRED_SUBGROUP_SIZE_CREATE_INFO;
    req_sg.requiredSubgroupSize = key->required_subgroup_size;

    VkPipelineShaderStageCreateInfo stage = {0};
    stage.sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO;
    stage.stage = VK_SHADER_STAGE_COMPUTE_BIT;
    stage.module = mod;
    stage.pName = "main";
    stage.pSpecializationInfo = (ns > 0u) ? &spec_info : nullptr;
    if (key->required_subgroup_size > 0u && ctx->cfg.has_subgroup_size_control && vk_device_supports_sg_size(&ctx->cfg, key->required_subgroup_size)) {
        stage.pNext = &req_sg;
        if (!ctx->cfg.disable_full_subgroups) {
            stage.flags |= VK_PIPELINE_SHADER_STAGE_CREATE_REQUIRE_FULL_SUBGROUPS_BIT;
        }
    }

    VkComputePipelineCreateInfo cpci = {0};
    cpci.sType = VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO;
    cpci.stage = stage;
    cpci.layout = pl;

#ifdef VK_EXT_PIPELINE_CREATION_FEEDBACK_EXTENSION_NAME
    VkPipelineCreationFeedback fb_pipe = {0};
    VkPipelineCreationFeedback fb_stage = {0};
    VkPipelineCreationFeedbackCreateInfo fb_ci = {0};
    if (ctx->has_pipe_feedback) {
        fb_ci.sType = VK_STRUCTURE_TYPE_PIPELINE_CREATION_FEEDBACK_CREATE_INFO;
        fb_ci.pPipelineCreationFeedback = &fb_pipe;
        fb_ci.pipelineStageCreationFeedbackCount = 1u;
        fb_ci.pPipelineStageCreationFeedbacks = &fb_stage;
        cpci.pNext = &fb_ci;
    }
#endif

    VkPipeline pipe = VK_NULL_HANDLE;
    if (vkCreateComputePipelines(ctx->device, cache, 1, &cpci, nullptr, &pipe) != VK_SUCCESS || pipe == VK_NULL_HANDLE) {
        return false;
    }
    if (out_pipe) *out_pipe = pipe;
#ifdef VK_EXT_PIPELINE_CREATION_FEEDBACK_EXTENSION_NAME
    if (ctx->has_pipe_feedback && out_cache_hit) {
        *out_cache_hit = ((fb_pipe.flags & VK_PIPELINE_CREATION_FEEDBACK_APPLICATION_PIPELINE_CACHE_HIT_BIT) != 0u);
    }
#endif
    return true;
}

const VkCompiledPipeline* vk_ctx_get_pipeline(VkDeviceContext* ctx, VkShaderId shader_id, uint32_t num_bindings, uint32_t push_const_bytes,
                                              const VkSpecConstEntry* specs, size_t num_specs, uint32_t required_subgroup_size) {
    VkPipeKey key = vk_pipe_key_make(shader_id, num_bindings, push_const_bytes, specs, num_specs, required_subgroup_size);
    uint64_t h = pipe_key_hash(&key);
    const bool in_autotune = (g_tls_autotune_depth > 0);

    /* Fast path: concurrent O(1) read-locked lookup */
    vk_rwlock_rdlock(&ctx->pipe_rwlock);
    PipeCacheEntry* e = pipe_table_find_entry(ctx, h, &key);
    const VkCompiledPipeline* hit = (e && (!e->scratch_only || in_autotune)) ? e->pipe : nullptr;
    vk_rwlock_rdunlock(&ctx->pipe_rwlock);
    if (hit) return hit;

    /* Prepare lightweight module/layout under write lock, then RELEASE lock before
     * calling vkCreateComputePipelines() so concurrent threads compile in parallel! */
    vk_rwlock_wrlock(&ctx->pipe_rwlock);
    e = pipe_table_find_entry(ctx, h, &key);
    if (e && (!e->scratch_only || in_autotune)) {
        const VkCompiledPipeline* out = e->pipe;
        vk_rwlock_wrunlock(&ctx->pipe_rwlock);
        return out;
    }
    VkShaderModule mod = get_or_create_mod_unlocked(ctx, shader_id);
    VkDescriptorSetLayout dsl = get_or_create_dsl_unlocked(ctx, num_bindings);
    VkPipelineLayout pl = get_or_create_pl_unlocked(ctx, num_bindings, push_const_bytes);
    VkPipelineCache target_cache = in_autotune ? ctx->scratch_pipeline_cache : ctx->pipeline_cache;
    vk_rwlock_wrunlock(&ctx->pipe_rwlock);

    if (mod == VK_NULL_HANDLE || pl == VK_NULL_HANDLE) return nullptr;

    VkPipeline pipe = VK_NULL_HANDLE;
    bool cache_hit = false;
    if (!compile_single_vk_pipeline(ctx, &key, mod, pl, target_cache, &pipe, &cache_hit)) {
        return nullptr;
    }

    vk_rwlock_wrlock(&ctx->pipe_rwlock);
    e = pipe_table_find_entry(ctx, h, &key);
    if (e) {
        if (!e->scratch_only || in_autotune) {
            /* Another thread raced and inserted a usable pipeline first */
            const VkCompiledPipeline* out = e->pipe;
            vk_rwlock_wrunlock(&ctx->pipe_rwlock);
            vkDestroyPipeline(ctx->device, pipe, nullptr);
            return out;
        }
        /* Promote existing scratch_only entry to active non-scratch (keep old VkPipeline handle
         * alive? No — existing handle is live in pipe->pipeline, destroy our duplicate only after
         * ensuring pipeline_cache now holds the compiled binary!). */
        e->scratch_only = false;
        const VkCompiledPipeline* out = e->pipe;
        if (!ctx->has_pipe_feedback || !cache_hit) {
            atomic_fetch_add_explicit(&ctx->pipe_cache_new_misses, 1u, memory_order_relaxed);
        }
        ctx->pipe_cache_dirty = true;
        vk_rwlock_wrunlock(&ctx->pipe_rwlock);
        vkDestroyPipeline(ctx->device, pipe, nullptr);
        return out;
    }

    VkCompiledPipeline* cp = (VkCompiledPipeline*)malloc(sizeof(VkCompiledPipeline));
    if (!cp) {
        vk_rwlock_wrunlock(&ctx->pipe_rwlock);
        vkDestroyPipeline(ctx->device, pipe, nullptr);
        return nullptr;
    }
    *cp = (VkCompiledPipeline){pipe, pl, dsl, num_bindings, push_const_bytes};

    size_t cap = ctx->pipe_buckets ? (ctx->pipe_mask + 1u) : 0u;
    if (cap == 0u || (ctx->num_pipes + 1u) * 2u > cap) {
        if (!pipe_table_grow_unlocked(ctx)) {
            free(cp);
            vk_rwlock_wrunlock(&ctx->pipe_rwlock);
            vkDestroyPipeline(ctx->device, pipe, nullptr);
            return nullptr;
        }
    }

    size_t idx = (size_t)h & ctx->pipe_mask;
    while (ctx->pipe_buckets[idx].occupied) idx = (idx + 1u) & ctx->pipe_mask;
    PipeCacheEntry* slot = &ctx->pipe_buckets[idx];
    slot->hash = h;
    slot->key = key;
    slot->pipe = cp;
    slot->occupied = true;
    slot->scratch_only = in_autotune;
    ctx->num_pipes++;
    if (!in_autotune) {
        ctx->pipe_cache_dirty = true;
        if (!ctx->has_pipe_feedback || !cache_hit) {
            atomic_fetch_add_explicit(&ctx->pipe_cache_new_misses, 1u, memory_order_relaxed);
        }
    }
    const VkCompiledPipeline* out = cp;

    vk_rwlock_wrunlock(&ctx->pipe_rwlock);
    return out;
}

typedef struct ParPipeItem {
    VkPipeKey key;
    uint64_t hash;
    VkShaderModule mod;
    VkDescriptorSetLayout dsl;
    VkPipelineLayout pl;
    VkPipeline out_pipe;
    bool cache_hit;
} ParPipeItem;

typedef struct ParPipeCompileCtx {
    VkDeviceContext* ctx;
    ParPipeItem* items;
    VkPipelineCache shared_cache; /* non-null => read/compile directly on shared cache */
    VkPipelineCache worker_caches[32];
} ParPipeCompileCtx;

static void par_pipe_compile_worker(size_t idx, size_t worker_id, void* ud) {
    ParPipeCompileCtx* pc = (ParPipeCompileCtx*)ud;
    ParPipeItem* it = &pc->items[idx];
    VkPipelineCache c = (pc->shared_cache != VK_NULL_HANDLE) ? pc->shared_cache : pc->worker_caches[worker_id & 31u];
    (void)compile_single_vk_pipeline(pc->ctx, &it->key, it->mod, it->pl, c, &it->out_pipe, &it->cache_hit);
}

size_t vk_ctx_precompile_pipelines_parallel(VkDeviceContext* ctx, const VkPipeKey* keys, size_t n_keys, bool use_scratch) {
    if (!ctx || !keys || n_keys == 0u || ctx->device == VK_NULL_HANDLE) return 0u;
    ParPipeItem* items = (ParPipeItem*)calloc(n_keys, sizeof(ParPipeItem));
    if (!items) return 0u;

    size_t n_todo = 0u;
    vk_rwlock_wrlock(&ctx->pipe_rwlock);
    for (size_t i = 0u; i < n_keys; ++i) {
        uint64_t h = pipe_key_hash(&keys[i]);
        PipeCacheEntry* existing = pipe_table_find_entry(ctx, h, &keys[i]);
        if (existing && (!existing->scratch_only || use_scratch)) continue;
        bool dup = false;
        for (size_t j = 0u; j < n_todo; ++j) {
            if (items[j].hash == h && pipe_key_eq(&items[j].key, &keys[i])) {
                dup = true;
                break;
            }
        }
        if (dup) continue;
        VkShaderModule mod = get_or_create_mod_unlocked(ctx, (VkShaderId)keys[i].shader_id);
        VkDescriptorSetLayout dsl = get_or_create_dsl_unlocked(ctx, keys[i].num_bindings);
        VkPipelineLayout pl = get_or_create_pl_unlocked(ctx, keys[i].num_bindings, keys[i].push_const_bytes);
        if (mod == VK_NULL_HANDLE || pl == VK_NULL_HANDLE) continue;
        items[n_todo].key = keys[i];
        items[n_todo].hash = h;
        items[n_todo].mod = mod;
        items[n_todo].dsl = dsl;
        items[n_todo].pl = pl;
        n_todo++;
    }
    VkPipelineCache target_cache = use_scratch ? ctx->scratch_pipeline_cache : ctx->pipeline_cache;
    bool use_shared_loaded = (!use_scratch && ctx->pipe_cache_loaded_valid);
    vk_rwlock_wrunlock(&ctx->pipe_rwlock);

    if (n_todo == 0u) {
        free(items);
        return 0u;
    }

    ParPipeCompileCtx pcc;
    memset(&pcc, 0, sizeof(pcc));
    pcc.ctx = ctx;
    pcc.items = items;

    size_t max_w = (size_t)vk_os_cpu_count();
    if (max_w > 16u) max_w = 16u;
    if (max_w > n_todo) max_w = n_todo;
    if (max_w < 1u) max_w = 1u;

    if (use_shared_loaded || max_w == 1u) {
        pcc.shared_cache = target_cache;
        (void)vk_parallel_for(n_todo, max_w, par_pipe_compile_worker, &pcc);
    } else {
        VkPipelineCacheCreateInfo empty_ci = {0};
        empty_ci.sType = VK_STRUCTURE_TYPE_PIPELINE_CACHE_CREATE_INFO;
        for (size_t w = 0u; w < max_w; ++w) {
            if (vkCreatePipelineCache(ctx->device, &empty_ci, nullptr, &pcc.worker_caches[w]) != VK_SUCCESS) {
                pcc.worker_caches[w] = target_cache;
            }
        }
        (void)vk_parallel_for(n_todo, max_w, par_pipe_compile_worker, &pcc);
        VkPipelineCache merge_list[32];
        uint32_t n_merge = 0u;
        for (size_t w = 0u; w < max_w; ++w) {
            if (pcc.worker_caches[w] != VK_NULL_HANDLE && pcc.worker_caches[w] != target_cache) {
                merge_list[n_merge++] = pcc.worker_caches[w];
            }
        }
        if (n_merge > 0u && target_cache != VK_NULL_HANDLE && vkMergePipelineCaches) {
            (void)vkMergePipelineCaches(ctx->device, target_cache, n_merge, merge_list);
        }
        for (uint32_t m = 0u; m < n_merge; ++m) {
            vkDestroyPipelineCache(ctx->device, merge_list[m], nullptr);
        }
    }

    size_t compiled_ok = 0u;
    vk_rwlock_wrlock(&ctx->pipe_rwlock);
    for (size_t i = 0u; i < n_todo; ++i) {
        if (items[i].out_pipe == VK_NULL_HANDLE) continue;
        compiled_ok++;
        PipeCacheEntry* e = pipe_table_find_entry(ctx, items[i].hash, &items[i].key);
        if (e) {
            if (e->scratch_only && !use_scratch) {
                e->scratch_only = false;
                if (!ctx->has_pipe_feedback || !items[i].cache_hit) {
                    atomic_fetch_add_explicit(&ctx->pipe_cache_new_misses, 1u, memory_order_relaxed);
                }
                ctx->pipe_cache_dirty = true;
            }
            vkDestroyPipeline(ctx->device, items[i].out_pipe, nullptr);
            continue;
        }
        VkCompiledPipeline* cp = (VkCompiledPipeline*)malloc(sizeof(VkCompiledPipeline));
        if (!cp) {
            vkDestroyPipeline(ctx->device, items[i].out_pipe, nullptr);
            continue;
        }
        *cp = (VkCompiledPipeline){items[i].out_pipe, items[i].pl, items[i].dsl, items[i].key.num_bindings, items[i].key.push_const_bytes};
        size_t cap = ctx->pipe_buckets ? (ctx->pipe_mask + 1u) : 0u;
        if (cap == 0u || (ctx->num_pipes + 1u) * 2u > cap) {
            if (!pipe_table_grow_unlocked(ctx)) {
                free(cp);
                vkDestroyPipeline(ctx->device, items[i].out_pipe, nullptr);
                continue;
            }
        }
        size_t slot_idx = (size_t)items[i].hash & ctx->pipe_mask;
        while (ctx->pipe_buckets[slot_idx].occupied) slot_idx = (slot_idx + 1u) & ctx->pipe_mask;
        PipeCacheEntry* slot = &ctx->pipe_buckets[slot_idx];
        slot->hash = items[i].hash;
        slot->key = items[i].key;
        slot->pipe = cp;
        slot->occupied = true;
        slot->scratch_only = use_scratch;
        ctx->num_pipes++;
        if (!use_scratch) {
            ctx->pipe_cache_dirty = true;
            if (!ctx->has_pipe_feedback || !items[i].cache_hit) {
                atomic_fetch_add_explicit(&ctx->pipe_cache_new_misses, 1u, memory_order_relaxed);
            }
        }
    }
    vk_rwlock_wrunlock(&ctx->pipe_rwlock);
    free(items);
    return compiled_ok;
}

bool vk_ctx_rebuild_clean_pipeline_cache(VkDeviceContext* ctx) {
    if (!ctx || !ctx->pipe_cache_persist_enabled || ctx->device == VK_NULL_HANDLE) return false;

    /* Collect ONLY active non-scratch winning pipeline keys (no probes, no autotune losers!) */
    vk_rwlock_rdlock(&ctx->pipe_rwlock);
    size_t cap = ctx->pipe_buckets ? (ctx->pipe_mask + 1u) : 0u;
    size_t n_active = 0u;
    for (size_t i = 0u; i < cap; ++i) {
        if (ctx->pipe_buckets[i].occupied && !ctx->pipe_buckets[i].scratch_only) {
            const VkEmbeddedSpirv* spv = vk_get_embedded_spirv((VkShaderId)ctx->pipe_buckets[i].key.shader_id);
            if (spv && spv->name && strncmp(spv->name, "probe_", 6) == 0) continue;
            n_active++;
        }
    }
    ParPipeItem* items = (n_active > 0u) ? (ParPipeItem*)calloc(n_active, sizeof(ParPipeItem)) : nullptr;
    size_t widx = 0u;
    if (items) {
        for (size_t i = 0u; i < cap && widx < n_active; ++i) {
            if (!ctx->pipe_buckets[i].occupied || ctx->pipe_buckets[i].scratch_only) continue;
            const VkPipeKey* k = &ctx->pipe_buckets[i].key;
            const VkEmbeddedSpirv* spv = vk_get_embedded_spirv((VkShaderId)k->shader_id);
            if (spv && spv->name && strncmp(spv->name, "probe_", 6) == 0) continue;
            items[widx].key = *k;
            items[widx].hash = ctx->pipe_buckets[i].hash;
            widx++;
        }
    }
    vk_rwlock_rdunlock(&ctx->pipe_rwlock);
    if (!items || widx == 0u) {
        free(items);
        return false;
    }

    vk_rwlock_wrlock(&ctx->pipe_rwlock);
    for (size_t i = 0u; i < widx; ++i) {
        items[i].mod = get_or_create_mod_unlocked(ctx, (VkShaderId)items[i].key.shader_id);
        items[i].pl = get_or_create_pl_unlocked(ctx, items[i].key.num_bindings, items[i].key.push_const_bytes);
    }
    vk_rwlock_wrunlock(&ctx->pipe_rwlock);

    VkPipelineCacheCreateInfo empty_ci = {0};
    empty_ci.sType = VK_STRUCTURE_TYPE_PIPELINE_CACHE_CREATE_INFO;
    VkPipelineCache fresh_cache = VK_NULL_HANDLE;
    if (vkCreatePipelineCache(ctx->device, &empty_ci, nullptr, &fresh_cache) != VK_SUCCESS) {
        free(items);
        return false;
    }

    ParPipeCompileCtx pcc;
    memset(&pcc, 0, sizeof(pcc));
    pcc.ctx = ctx;
    pcc.items = items;
    size_t max_w = (size_t)vk_os_cpu_count();
    if (max_w > 16u) max_w = 16u;
    if (max_w > widx) max_w = widx;
    if (max_w < 1u) max_w = 1u;

    if (max_w == 1u) {
        pcc.shared_cache = fresh_cache;
        (void)vk_parallel_for(widx, 1u, par_pipe_compile_worker, &pcc);
    } else {
        for (size_t w = 0u; w < max_w; ++w) {
            if (vkCreatePipelineCache(ctx->device, &empty_ci, nullptr, &pcc.worker_caches[w]) != VK_SUCCESS) {
                pcc.worker_caches[w] = fresh_cache;
            }
        }
        (void)vk_parallel_for(widx, max_w, par_pipe_compile_worker, &pcc);
        VkPipelineCache merge_list[32];
        uint32_t n_merge = 0u;
        for (size_t w = 0u; w < max_w; ++w) {
            if (pcc.worker_caches[w] != VK_NULL_HANDLE && pcc.worker_caches[w] != fresh_cache) {
                merge_list[n_merge++] = pcc.worker_caches[w];
            }
        }
        if (n_merge > 0u && vkMergePipelineCaches) {
            (void)vkMergePipelineCaches(ctx->device, fresh_cache, n_merge, merge_list);
        }
        for (uint32_t m = 0u; m < n_merge; ++m) {
            vkDestroyPipelineCache(ctx->device, merge_list[m], nullptr);
        }
    }

    for (size_t i = 0u; i < widx; ++i) {
        if (items[i].out_pipe != VK_NULL_HANDLE) {
            vkDestroyPipeline(ctx->device, items[i].out_pipe, nullptr);
        }
    }
    free(items);

    vk_rwlock_wrlock(&ctx->pipe_rwlock);
    if (ctx->pipeline_cache != VK_NULL_HANDLE) {
        vkDestroyPipelineCache(ctx->device, ctx->pipeline_cache, nullptr);
    }
    ctx->pipeline_cache = fresh_cache;
    save_pipe_cache(ctx);
    vk_rwlock_wrunlock(&ctx->pipe_rwlock);
    return ctx->pipe_cache_loaded_valid;
}

double vk_ctx_init_ms(const VkDeviceContext* ctx) { return ctx ? ctx->init_ms : 0.0; }
bool vk_ctx_pipe_cache_loaded_valid(const VkDeviceContext* ctx) { return ctx ? ctx->pipe_cache_loaded_valid : false; }
const char* vk_ctx_pipe_cache_path(const VkDeviceContext* ctx) { return ctx ? ctx->pipeline_cache_path : ""; }

typedef struct BenchPipeCompileCtx {
    VkDeviceContext* ctx;
    const VkPipeKey* keys;
    VkPipelineLayout* pls;
    VkPipelineCache shared_cache;
    VkPipelineCache worker_caches[32];
} BenchPipeCompileCtx;

static void bench_pipe_compile_worker(size_t i, size_t wid, void* ud) {
    BenchPipeCompileCtx* bc = (BenchPipeCompileCtx*)ud;
    const VkPipeKey* key = &bc->keys[i];
    const VkEmbeddedSpirv* spv = vk_get_embedded_spirv((VkShaderId)key->shader_id);
    if (!spv || bc->pls[i] == VK_NULL_HANDLE) return;
    VkShaderModuleCreateInfo smci = {0};
    smci.sType = VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO;
    smci.codeSize = spv->word_count * sizeof(uint32_t);
    smci.pCode = spv->words;
    VkShaderModule mod = VK_NULL_HANDLE;
    if (vkCreateShaderModule(bc->ctx->device, &smci, nullptr, &mod) != VK_SUCCESS) return;
    VkPipelineCache c = (bc->shared_cache != VK_NULL_HANDLE) ? bc->shared_cache : bc->worker_caches[wid & 31u];
    VkPipeline pipe = VK_NULL_HANDLE;
    if (compile_single_vk_pipeline(bc->ctx, key, mod, bc->pls[i], c, &pipe, nullptr) && pipe != VK_NULL_HANDLE) {
        vkDestroyPipeline(bc->ctx->device, pipe, nullptr);
    }
    vkDestroyShaderModule(bc->ctx->device, mod, nullptr);
}

static double time_compile_pipe_keys(VkDeviceContext* ctx, const VkPipeKey* keys, size_t n_keys, VkPipelineCache cache, bool per_worker_empty) {
    if (!ctx || !keys || n_keys == 0u) return 0.0;
    VkPipelineLayout pls[16];
    if (n_keys > 16u) n_keys = 16u;
    vk_rwlock_wrlock(&ctx->pipe_rwlock);
    for (size_t i = 0u; i < n_keys; ++i) {
        pls[i] = get_or_create_pl_unlocked(ctx, keys[i].num_bindings, keys[i].push_const_bytes);
    }
    vk_rwlock_wrunlock(&ctx->pipe_rwlock);

    BenchPipeCompileCtx bc;
    memset(&bc, 0, sizeof(bc));
    bc.ctx = ctx;
    bc.keys = keys;
    bc.pls = pls;
    size_t max_w = (size_t)vk_os_cpu_count();
    if (max_w > 16u) max_w = 16u;
    if (max_w > n_keys) max_w = n_keys;
    if (max_w < 1u) max_w = 1u;

    VkPipelineCacheCreateInfo empty_ci = {0};
    empty_ci.sType = VK_STRUCTURE_TYPE_PIPELINE_CACHE_CREATE_INFO;
    if (per_worker_empty) {
        for (size_t w = 0u; w < max_w; ++w) {
            (void)vkCreatePipelineCache(ctx->device, &empty_ci, nullptr, &bc.worker_caches[w]);
        }
    } else {
        bc.shared_cache = cache;
    }

    double t0 = vk_now_ms();
    (void)vk_parallel_for(n_keys, max_w, bench_pipe_compile_worker, &bc);
    double dt = vk_now_ms() - t0;

    if (per_worker_empty) {
        for (size_t w = 0u; w < max_w; ++w) {
            if (bc.worker_caches[w] != VK_NULL_HANDLE) vkDestroyPipelineCache(ctx->device, bc.worker_caches[w], nullptr);
        }
    }
    return dt;
}

static bool shader_in_bench_category(VkShaderId id, int category) {
    const VkEmbeddedSpirv* spv = vk_get_embedded_spirv(id);
    if (!spv || !spv->name) return false;
    bool is_eval = (strncmp(spv->name, "eval_", 5) == 0);
    bool is_probe = (strncmp(spv->name, "probe_", 6) == 0);
    if (is_probe) return false;
    return (category == 1) ? is_eval : !is_eval;
}

bool vk_ctx_benchmark_pipeline_cache(VkDeviceContext* ctx, int category, double* out_cold_ms, double* out_warm_ms, size_t* out_cache_bytes,
                                     int* out_cache_valid) {
    if (out_cold_ms) *out_cold_ms = 0.0;
    if (out_warm_ms) *out_warm_ms = 0.0;
    if (out_cache_bytes) *out_cache_bytes = 0u;
    if (out_cache_valid) *out_cache_valid = 0;
    if (!ctx || ctx->device == VK_NULL_HANDLE) return false;

    /* Collect representative unique ACTIVE (non-scratch) compiled pipelines for a single typical launch:
     * category 0 (NuFFT/AoV/IHS): up to 6 distinct shader_ids;
     * category 1 (GB/BLS eval):   up to 4 distinct eval_* shader_ids. */
    const size_t max_sample = (category == 1) ? 4u : 6u;
    VkPipeKey sample[8];
    size_t n_sample = 0u;

    vk_rwlock_rdlock(&ctx->pipe_rwlock);
    if (ctx->pipe_buckets) {
        size_t cap = ctx->pipe_mask + 1u;
        for (size_t i = 0; i < cap && n_sample < max_sample; ++i) {
            if (!ctx->pipe_buckets[i].occupied || ctx->pipe_buckets[i].scratch_only) continue;
            const VkPipeKey* k = &ctx->pipe_buckets[i].key;
            if (!shader_in_bench_category((VkShaderId)k->shader_id, category)) continue;
            bool dup_shader = false;
            for (size_t j = 0; j < n_sample; ++j) {
                if (sample[j].shader_id == k->shader_id) {
                    dup_shader = true;
                    break;
                }
            }
            if (!dup_shader) sample[n_sample++] = *k;
        }
    }
    vk_rwlock_rdunlock(&ctx->pipe_rwlock);
    if (n_sample == 0u) return false;

    /* 1. True parallel cold SPIR-V compilation latency (empty per-worker VkPipelineCaches) */
    double cold_ms = time_compile_pipe_keys(ctx, sample, n_sample, VK_NULL_HANDLE, true);

    /* 2. True parallel warm cached load latency (loaded from saved file via pInitialData + header check) */
    size_t fsz = 0;
    bool fvalid = false;
    void* blob = read_validated_pipe_cache_file(ctx->pipeline_cache_path, &ctx->cfg, &fsz, &fvalid);
    double warm_ms = cold_ms;
    if (fvalid && blob) {
        double t_cache0 = vk_now_ms();
        VkPipelineCacheCreateInfo warm_ci = {0};
        warm_ci.sType = VK_STRUCTURE_TYPE_PIPELINE_CACHE_CREATE_INFO;
        warm_ci.initialDataSize = fsz;
        warm_ci.pInitialData = blob;
        VkPipelineCache warm_cache = VK_NULL_HANDLE;
        if (vkCreatePipelineCache(ctx->device, &warm_ci, nullptr, &warm_cache) == VK_SUCCESS) {
            double create_cache_ms = vk_now_ms() - t_cache0;
            warm_ms = create_cache_ms + time_compile_pipe_keys(ctx, sample, n_sample, warm_cache, false);
            vkDestroyPipelineCache(ctx->device, warm_cache, nullptr);
        }
    }
    free(blob);

    if (out_cold_ms) *out_cold_ms = cold_ms;
    if (out_warm_ms) *out_warm_ms = warm_ms;
    if (out_cache_bytes) *out_cache_bytes = fsz;
    if (out_cache_valid) *out_cache_valid = fvalid ? 1 : 0;
    return true;
}

static int cmp_double_asc(const void* a, const void* b) {
    double da = *(const double*)a, db = *(const double*)b;
    return (da < db) ? -1 : ((da > db) ? 1 : 0);
}

bool vk_ctx_benchmark_readback_latency(VkDeviceContext* ctx, double* out_readback_ms, double* out_readback_gb_s, double* out_vram_gb_s) {
    if (out_readback_ms) *out_readback_ms = 0.0;
    if (out_readback_gb_s) *out_readback_gb_s = 0.0;
    if (out_vram_gb_s) *out_vram_gb_s = 0.0;
    if (!ctx || ctx->device == VK_NULL_HANDLE) return false;

    VkCmdBatch batch;
    if (!vk_batch_init(&batch, ctx, 0u)) return false;

    const size_t small_sz = 4096u;
    const size_t bw_sz = 4u * 1024u * 1024u;
    size_t vram_sz = 32u * 1024u * 1024u;
    if (ctx->cfg.global_mem_size > 0u && vram_sz > ctx->cfg.global_mem_size / 16u) {
        vram_sz = ctx->cfg.global_mem_size / 16u;
    }
    if (vram_sz < bw_sz) vram_sz = bw_sz;

    VkBufferAlloc h_up = {0}, d_buf = {0}, d_buf2 = {0}, h_dn = {0};
    VkBufferMemKind up_k = ctx->cfg.has_host_unified_memory ? VK_MEM_UMA_UPLOAD : VK_MEM_HOST_UPLOAD;
    VkBufferMemKind dn_k = ctx->cfg.has_host_unified_memory ? VK_MEM_UMA_READBACK : VK_MEM_HOST_READBACK;
    bool ok = vk_buf_create(ctx, bw_sz, up_k, &h_up) && vk_buf_create(ctx, vram_sz, VK_MEM_DEVICE_LOCAL, &d_buf) &&
              vk_buf_create(ctx, vram_sz, VK_MEM_DEVICE_LOCAL, &d_buf2) && vk_buf_create(ctx, bw_sz, dn_k, &h_dn);
    if (!ok) {
        vk_buf_destroy(&h_up);
        vk_buf_destroy(&d_buf);
        vk_buf_destroy(&d_buf2);
        vk_buf_destroy(&h_dn);
        vk_batch_destroy(&batch);
        return false;
    }

    memset(h_up.mapped, 0x5A, small_sz);
    /* Warmup */
    for (int w = 0; w < 2; ++w) {
        if (!vk_batch_begin(&batch)) {
            ok = false;
            break;
        }
        vk_batch_copy(&batch, vk_buf_slice(&h_up, 0, small_sz), vk_buf_slice(&d_buf, 0, small_sz), small_sz);
        vk_batch_barrier_t2t(&batch);
        vk_batch_copy(&batch, vk_buf_slice(&d_buf, 0, small_sz), vk_buf_slice(&h_dn, 0, small_sz), small_sz);
        if (!vk_batch_submit_and_wait(&batch)) {
            ok = false;
            break;
        }
    }

    double lat_samples[11];
    int n_lat = 0;
    for (int i = 0; ok && i < 11; ++i) {
        double t0 = vk_now_ms();
        if (!vk_batch_begin(&batch)) {
            ok = false;
            break;
        }
        vk_batch_copy(&batch, vk_buf_slice(&h_up, 0, small_sz), vk_buf_slice(&d_buf, 0, small_sz), small_sz);
        vk_batch_barrier_t2t(&batch);
        vk_batch_copy(&batch, vk_buf_slice(&d_buf, 0, small_sz), vk_buf_slice(&h_dn, 0, small_sz), small_sz);
        if (!vk_batch_submit_and_wait(&batch)) {
            ok = false;
            break;
        }
        lat_samples[n_lat++] = vk_now_ms() - t0;
    }

    double bw_samples[5];
    int n_bw = 0;
    for (int i = 0; ok && i < 5; ++i) {
        double t0 = vk_now_ms();
        if (!vk_batch_begin(&batch)) {
            ok = false;
            break;
        }
        vk_batch_copy(&batch, vk_buf_slice(&d_buf, 0, bw_sz), vk_buf_slice(&h_dn, 0, bw_sz), bw_sz);
        if (!vk_batch_submit_and_wait(&batch)) {
            ok = false;
            break;
        }
        bw_samples[n_bw++] = vk_now_ms() - t0;
    }

    /* Device-local VRAM copy bandwidth (STREAM Copy = read + write = 2 * vram_sz * reps) */
    double vram_samples[5];
    int n_vram = 0;
    const int vram_reps = 4;
    if (ok && vk_batch_begin(&batch)) {
        vk_batch_copy(&batch, vk_buf_slice(&d_buf, 0, vram_sz), vk_buf_slice(&d_buf2, 0, vram_sz), vram_sz);
        (void)vk_batch_submit_and_wait(&batch);
    }
    for (int i = 0; ok && i < 5; ++i) {
        double t0 = vk_now_ms();
        if (!vk_batch_begin(&batch)) {
            ok = false;
            break;
        }
        for (int r = 0; r < vram_reps; ++r) {
            if (r > 0) vk_batch_barrier_t2t(&batch);
            vk_batch_copy(&batch, vk_buf_slice(&d_buf, 0, vram_sz), vk_buf_slice(&d_buf2, 0, vram_sz), vram_sz);
        }
        if (!vk_batch_submit_and_wait(&batch)) {
            ok = false;
            break;
        }
        vram_samples[n_vram++] = vk_now_ms() - t0;
    }

    vk_buf_destroy(&h_up);
    vk_buf_destroy(&d_buf);
    vk_buf_destroy(&d_buf2);
    vk_buf_destroy(&h_dn);
    vk_batch_destroy(&batch);

    if (!ok || n_lat == 0 || n_bw == 0) return false;
    qsort(lat_samples, (size_t)n_lat, sizeof(double), cmp_double_asc);
    qsort(bw_samples, (size_t)n_bw, sizeof(double), cmp_double_asc);
    double med_lat = lat_samples[n_lat / 2];
    double med_bw_ms = bw_samples[n_bw / 2];
    double gb_s = (med_bw_ms > 1e-4) ? (((double)bw_sz / 1e9) / (med_bw_ms / 1000.0)) : 10.0;
    double vram_gb_s = gb_s;
    if (n_vram > 0) {
        qsort(vram_samples, (size_t)n_vram, sizeof(double), cmp_double_asc);
        double med_vram_ms = vram_samples[n_vram / 2];
        if (med_vram_ms > 1e-4) {
            vram_gb_s = ((2.0 * (double)vram_sz * (double)vram_reps) / 1e9) / (med_vram_ms / 1000.0);
        }
    }
    if (out_readback_ms) *out_readback_ms = med_lat;
    if (out_readback_gb_s) *out_readback_gb_s = gb_s;
    if (out_vram_gb_s) *out_vram_gb_s = vram_gb_s;
    return true;
}

/* ============================================================================
 * Hardware Probes
 * ============================================================================ */
VkDeviceProbeResult vk_ctx_probe_subgroup(VkDeviceContext* ctx) {
    vk_mutex_lock(&ctx->probe_mtx);
    if (ctx->probe_res.sg_probed) {
        VkDeviceProbeResult r = ctx->probe_res;
        vk_mutex_unlock(&ctx->probe_mtx);
        return r;
    }
    ctx->probe_res.sg_probed = true;
    ctx->probe_res.raw_sg_size = ctx->cfg.sub_group_size;
    ctx->probe_res.effective_sg_size = 1;

    if (ctx->cfg.has_subgroup_shuffle) {
        size_t wg = ctx->cfg.sub_group_size > 64u ? ctx->cfg.sub_group_size : 64u;
        if (wg > ctx->cfg.max_work_group_size) wg = ctx->cfg.max_work_group_size;
        uint32_t probe_wg = (uint32_t)wg;
        VkBufferAlloc out_buf = {0};
        VkCmdBatch batch = {0};
        if (vk_buf_create(ctx, 16, VK_MEM_DEVICE_LOCAL, &out_buf) && vk_batch_init(&batch, ctx, 0)) {
            uint32_t init_vals[4] = {0u, 1u, 1u, 0u};
            VkSpecConstEntry sp = {0u, probe_wg};
            vk_ctx_autotune_push();
            const VkCompiledPipeline* pipe = vk_ctx_get_pipeline(ctx, VK_SHADER_probe_subgroup, 1, sizeof(uint32_t), &sp, 1, 0);
            vk_ctx_autotune_pop();
            if (pipe && vk_batch_upload_sync(&batch, init_vals, vk_buf_slice(&out_buf, 0, 16), 16)) {
                VkBufferSlice binds[1] = {vk_buf_slice(&out_buf, 0, 16)};
                if (vk_batch_begin(&batch) && vk_batch_dispatch(&batch, pipe, binds, 1, &probe_wg, sizeof(uint32_t), 1, 1, 1) &&
                    vk_batch_submit_and_wait(&batch)) {
                    uint32_t res_vals[4] = {0};
                    if (vk_batch_download_sync(&batch, vk_buf_slice(&out_buf, 0, 16), res_vals, 16)) {
                        ctx->probe_res.raw_sg_size = res_vals[0];
                        ctx->probe_res.sg_linear_ok = (res_vals[1] == 1u);
                        ctx->probe_res.sg_xor_ok = (res_vals[2] == 1u);
                        if (ctx->probe_res.sg_linear_ok && ctx->probe_res.sg_xor_ok && res_vals[0] >= 4u) {
                            ctx->probe_res.effective_sg_size = res_vals[0];
                        }
                    }
                }
            }
        }
        vk_batch_destroy(&batch);
        vk_buf_destroy(&out_buf);
    }

    VkDeviceProbeResult r = ctx->probe_res;
    vk_mutex_unlock(&ctx->probe_mtx);
    return r;
}

VkDeviceProbeResult vk_ctx_probe_df_kat(VkDeviceContext* ctx) {
    vk_mutex_lock(&ctx->probe_mtx);
    if (ctx->probe_res.df_kat_probed) {
        VkDeviceProbeResult r = ctx->probe_res;
        vk_mutex_unlock(&ctx->probe_mtx);
        return r;
    }
    ctx->probe_res.df_kat_probed = true;

    double x_ang = 1.0 / 7.0;
    VkDf ang_df = vk_df_from_double(x_ang);
    float h_in[10] = {1.0f,
                      3.0f * ldexpf(1.0f, -24),
                      1.5f,
                      3.0f * ldexpf(1.0f, -24),
                      1.0f + ldexpf(1.0f, -12),
                      1.0f + ldexpf(1.0f, -13),
                      ldexpf(1.0f, -25),
                      -ldexpf(1.0f, -26),
                      ang_df.hi,
                      ang_df.lo};

    VkBufferAlloc in_buf = {0}, out_buf = {0};
    VkCmdBatch batch = {0};
    bool ok = false;
    bool used_veltkamp = false;
    if (vk_buf_create(ctx, sizeof(h_in), VK_MEM_DEVICE_LOCAL, &in_buf) && vk_buf_create(ctx, 12 * sizeof(float), VK_MEM_DEVICE_LOCAL, &out_buf) &&
        vk_batch_init(&batch, ctx, 0) && vk_batch_upload_sync(&batch, h_in, vk_buf_slice(&in_buf, 0, sizeof(h_in)), sizeof(h_in))) {
        VkBufferSlice binds[2] = {vk_buf_slice(&in_buf, 0, sizeof(h_in)), vk_buf_slice(&out_buf, 0, 12 * sizeof(float))};
        for (uint32_t vmode = 0u; vmode <= 1u && !ok; ++vmode) {
            VkSpecConstEntry sp = {15u, vmode};
            vk_ctx_autotune_push();
            const VkCompiledPipeline* pipe = vk_ctx_get_pipeline(ctx, VK_SHADER_probe_df_kat, 2, 0, &sp, 1, 0);
            vk_ctx_autotune_pop();
            float h_out[12] = {0};
            if (pipe && vk_batch_begin(&batch) && vk_batch_dispatch(&batch, pipe, binds, 2, nullptr, 0, 1, 1, 1) && vk_batch_submit_and_wait(&batch) &&
                vk_batch_download_sync(&batch, binds[1], h_out, sizeof(h_out))) {
                double s0 = (double)h_out[0] + (double)h_out[1];
                double e0 = (double)h_in[0] + (double)h_in[1];
                double s1 = (double)h_out[2] + (double)h_out[3];
                double e1 = (double)h_in[2] - (double)h_in[3];
                double s2 = (double)h_out[4] + (double)h_out[5];
                double e2 = (double)h_in[4] * (double)h_in[5];
                double s3 = (double)h_out[6] + (double)h_out[7];
                double e3 = ((double)h_in[4] + (double)h_in[6]) * (-((double)h_in[5] + (double)h_in[7]));
                double gc = (double)h_out[8] + (double)h_out[9];
                double gs = (double)h_out[10] + (double)h_out[11];
                double ec = cos(2.0 * M_PI * x_ang);
                double es = sin(2.0 * M_PI * x_ang);

                ok = isfinite(s0) && fabs(s0 - e0) <= 1e-14 && h_out[1] != 0.0f && isfinite(s1) && fabs(s1 - e1) <= 1e-14 && h_out[3] != 0.0f && isfinite(s2) &&
                     fabs(s2 - e2) <= 1e-14 && h_out[5] != 0.0f && isfinite(s3) && fabs(s3 - e3) <= 1e-13 && isfinite(gc) && fabs(gc - ec) <= 1e-13 &&
                     isfinite(gs) && fabs(gs - es) <= 1e-13;
                if (ok) {
                    used_veltkamp = (vmode != 0u);
                } else if (vmode == 1u) {
                    snprintf(ctx->probe_res.df_kat_error, sizeof(ctx->probe_res.df_kat_error),
                             "DF KAT failed on '%.80s' (err_terms: %.3e %.3e %.3e, s3=%.12g vs %.12g)", ctx->cfg.device_name, h_out[1], h_out[3], h_out[5], s3,
                             e3);
                }
            }
        }
    }
    vk_batch_destroy(&batch);
    vk_buf_destroy(&in_buf);
    vk_buf_destroy(&out_buf);

    ctx->probe_res.df_kat_passed = ok;
    ctx->probe_res.df_use_veltkamp = used_veltkamp;
    VkDeviceProbeResult r = ctx->probe_res;
    vk_mutex_unlock(&ctx->probe_mtx);
    return r;
}

VkDeviceProbeResult vk_ctx_probe_fp16_kat(VkDeviceContext* ctx) {
    vk_mutex_lock(&ctx->probe_mtx);
    if (ctx->probe_res.fp16_kat_probed) {
        VkDeviceProbeResult r = ctx->probe_res;
        vk_mutex_unlock(&ctx->probe_mtx);
        return r;
    }
    ctx->probe_res.fp16_kat_probed = true;
    if (!ctx->cfg.has_fp16) {
        ctx->probe_res.fp16_kat_passed = false;
        snprintf(ctx->probe_res.fp16_kat_error, sizeof(ctx->probe_res.fp16_kat_error), "Device lacks native FP16");
        VkDeviceProbeResult r = ctx->probe_res;
        vk_mutex_unlock(&ctx->probe_mtx);
        return r;
    }

    uint16_t h_in[6] = {vk_f32_to_f16_bits(1.5f), vk_f32_to_f16_bits(-2.25f), vk_f32_to_f16_bits(3.0f),
                        vk_f32_to_f16_bits(4.0f), vk_f32_to_f16_bits(0.5f),   vk_f32_to_f16_bits(1.25f)};
    VkBufferAlloc in_buf = {0}, out_buf = {0};
    VkCmdBatch batch = {0};
    bool ok = false;
    if (vk_buf_create(ctx, sizeof(h_in), VK_MEM_DEVICE_LOCAL, &in_buf) && vk_buf_create(ctx, 2 * sizeof(float), VK_MEM_DEVICE_LOCAL, &out_buf) &&
        vk_batch_init(&batch, ctx, 0)) {
        vk_ctx_autotune_push();
        const VkCompiledPipeline* pipe = vk_ctx_get_pipeline(ctx, VK_SHADER_probe_fp16_kat, 2, 0, nullptr, 0, 0);
        vk_ctx_autotune_pop();
        if (pipe && vk_batch_upload_sync(&batch, h_in, vk_buf_slice(&in_buf, 0, sizeof(h_in)), sizeof(h_in))) {
            VkBufferSlice binds[2] = {vk_buf_slice(&in_buf, 0, sizeof(h_in)), vk_buf_slice(&out_buf, 0, 2 * sizeof(float))};
            float h_out[2] = {0};
            if (vk_batch_begin(&batch) && vk_batch_dispatch(&batch, pipe, binds, 2, nullptr, 0, 1, 1, 1) && vk_batch_submit_and_wait(&batch) &&
                vk_batch_download_sync(&batch, binds[1], h_out, sizeof(h_out))) {
                ok = fabsf(h_out[0] - 5.0f) < 1e-3f && fabsf(h_out[1] - (-7.75f)) < 1e-3f;
                if (!ok) {
                    snprintf(ctx->probe_res.fp16_kat_error, sizeof(ctx->probe_res.fp16_kat_error), "FP16 KAT mismatch (got %.4f, %.4f)", h_out[0], h_out[1]);
                }
            }
        }
    }
    vk_batch_destroy(&batch);
    vk_buf_destroy(&in_buf);
    vk_buf_destroy(&out_buf);

    ctx->probe_res.fp16_kat_passed = ok;
    VkDeviceProbeResult r = ctx->probe_res;
    vk_mutex_unlock(&ctx->probe_mtx);
    return r;
}

VkDeviceProbeResult vk_ctx_probe_fp64_ratio(VkDeviceContext* ctx) {
    vk_mutex_lock(&ctx->probe_mtx);
    if (ctx->probe_res.fp64_probed) {
        VkDeviceProbeResult r = ctx->probe_res;
        vk_mutex_unlock(&ctx->probe_mtx);
        return r;
    }
    ctx->probe_res.fp64_probed = true;
    ctx->probe_res.fp64_to_fp32_ratio = 1.0 / 16.0;
    ctx->probe_res.fp64_compute_heavy = true;
    if (!ctx->cfg.has_fp64) {
        VkDeviceProbeResult r = ctx->probe_res;
        vk_mutex_unlock(&ctx->probe_mtx);
        return r;
    }

    struct {
        uint32_t iters;
        uint32_t total;
    } pc = {ctx->cfg.is_gpu ? 512u : 128u, ctx->cfg.is_gpu ? 65536u : 4096u};
    uint32_t groups = (pc.total + 255u) / 256u;
    VkBufferAlloc b32 = {0}, b64 = {0};
    VkCmdBatch batch = {0};
    if (vk_buf_create(ctx, pc.total * sizeof(float), VK_MEM_DEVICE_LOCAL, &b32) && vk_buf_create(ctx, pc.total * sizeof(double), VK_MEM_DEVICE_LOCAL, &b64) &&
        vk_batch_init(&batch, ctx, 0)) {
        vk_ctx_autotune_push();
        const VkCompiledPipeline* p32 = vk_ctx_get_pipeline(ctx, VK_SHADER_probe_fp64_ratio_f32, 1, sizeof(pc), nullptr, 0, 0);
        const VkCompiledPipeline* p64 = vk_ctx_get_pipeline(ctx, VK_SHADER_probe_fp64_ratio_f64, 1, sizeof(pc), nullptr, 0, 0);
        vk_ctx_autotune_pop();
        if (p32 && p64) {
            VkBufferSlice s32[1] = {vk_buf_slice(&b32, 0, VK_WHOLE_SIZE)};
            VkBufferSlice s64[1] = {vk_buf_slice(&b64, 0, VK_WHOLE_SIZE)};
            vk_batch_begin(&batch);
            vk_batch_dispatch(&batch, p32, s32, 1, &pc, sizeof(pc), groups, 1, 1);
            vk_batch_dispatch(&batch, p64, s64, 1, &pc, sizeof(pc), groups, 1, 1);
            vk_batch_submit_and_wait(&batch);

            double t0 = vk_now_ms();
            vk_batch_begin(&batch);
            for (int i = 0; i < 3; ++i) {
                vk_batch_dispatch(&batch, p32, s32, 1, &pc, sizeof(pc), groups, 1, 1);
                vk_batch_barrier_c2c(&batch);
            }
            vk_batch_submit_and_wait(&batch);
            double t32 = vk_now_ms() - t0;
            if (t32 < 1e-4) t32 = 1e-4;

            t0 = vk_now_ms();
            vk_batch_begin(&batch);
            for (int i = 0; i < 3; ++i) {
                vk_batch_dispatch(&batch, p64, s64, 1, &pc, sizeof(pc), groups, 1, 1);
                vk_batch_barrier_c2c(&batch);
            }
            vk_batch_submit_and_wait(&batch);
            double t64 = vk_now_ms() - t0;
            if (t64 < 1e-4) t64 = 1e-4;

            ctx->probe_res.fp64_to_fp32_ratio = t32 / t64;
            ctx->probe_res.fp64_compute_heavy = (ctx->probe_res.fp64_to_fp32_ratio < 0.25);
        }
    }
    vk_batch_destroy(&batch);
    vk_buf_destroy(&b32);
    vk_buf_destroy(&b64);

    VkDeviceProbeResult r = ctx->probe_res;
    vk_mutex_unlock(&ctx->probe_mtx);
    return r;
}
