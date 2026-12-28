/* Plain C23 Multi-Stream Vulkan Periodogram Engine (FastChi2 & IHS). */
#if !defined(_WIN32) && !defined(_REENTRANT)
#    define _REENTRANT 1
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/vk_os.h"
#include "linalg/vk_levinson.h"
#include "nufft/vk_nufft1.h"
#include "periodogram/vk_engine.h"
#include "periodogram/vk_eval.h"
#include "periodogram/vk_peakscan.h"
#include "periodogram/vk_planner.h"
#include "periodogram/vk_preprocess.h"
#include "periodogram/vk_subgrid.h"

static _Thread_local char g_tls_vk_last_err[512] = "";

static void set_last_error(const char* msg) {
    if (!msg) {
        g_tls_vk_last_err[0] = '\0';
        return;
    }
    snprintf(g_tls_vk_last_err, sizeof(g_tls_vk_last_err), "%.511s", msg);
}

static void clear_last_error(void) { g_tls_vk_last_err[0] = '\0'; }

typedef struct VkHostTlsBufs {
    VkHostFastChi2Data fc2;
    VkHostIhsData ihs;
} VkHostTlsBufs;

#if defined(_WIN32)
static void WINAPI host_tls_cleanup(PVOID ptr) {
    VkHostTlsBufs* b = (VkHostTlsBufs*)ptr;
    if (!b) return;
    vk_host_fc2_free(&b->fc2);
    vk_host_ihs_free(&b->ihs);
    free(b);
}

static DWORD g_host_fls_idx = FLS_OUT_OF_INDEXES;
static vk_once_t g_host_tls_once = VK_ONCE_INIT;
static void init_host_tls_key(void) { g_host_fls_idx = FlsAlloc(host_tls_cleanup); }

static VkHostTlsBufs* get_host_tls_bufs(void) {
    vk_call_once(&g_host_tls_once, init_host_tls_key);
    if (g_host_fls_idx == FLS_OUT_OF_INDEXES) return nullptr;
    VkHostTlsBufs* b = (VkHostTlsBufs*)FlsGetValue(g_host_fls_idx);
    if (!b) {
        b = (VkHostTlsBufs*)calloc(1, sizeof(*b));
        if (!b) return nullptr;
        if (!FlsSetValue(g_host_fls_idx, b)) {
            free(b);
            return nullptr;
        }
    }
    return b;
}
#else
static void host_tls_cleanup(void* ptr) {
    VkHostTlsBufs* b = (VkHostTlsBufs*)ptr;
    if (!b) return;
    vk_host_fc2_free(&b->fc2);
    vk_host_ihs_free(&b->ihs);
    free(b);
}

static pthread_key_t g_host_tls_key;
static vk_once_t g_host_tls_once = VK_ONCE_INIT;
static void init_host_tls_key(void) { (void)pthread_key_create(&g_host_tls_key, host_tls_cleanup); }

static VkHostTlsBufs* get_host_tls_bufs(void) {
    vk_call_once(&g_host_tls_once, init_host_tls_key);
    VkHostTlsBufs* b = (VkHostTlsBufs*)pthread_getspecific(g_host_tls_key);
    if (!b) {
        b = (VkHostTlsBufs*)calloc(1, sizeof(*b));
        if (!b) return nullptr;
        if (pthread_setspecific(g_host_tls_key, b) != 0) {
            free(b);
            return nullptr;
        }
    }
    return b;
}
#endif

static void set_preprocess_error(int st) {
    if (st == TLS_VK_ERR_ARGUMENT) {
        set_last_error("Invalid input array: non-finite t/y/dy or non-positive dy");
    } else if (st == TLS_VK_ERR_DEGENERATE) {
        set_last_error("Degenerate input: zero total weight or zero signal variance");
    } else if (st == TLS_VK_ERR_ALLOC) {
        set_last_error("Host preprocessing buffer allocation failed");
    } else if (st != TLS_VK_OK) {
        set_last_error("Host preprocessing failed");
    }
}

/* ============================================================================
 * Growable Vulkan Buffer Slab
 * ============================================================================ */

typedef struct VkGrowBuf {
    VkBufferAlloc buf;
    VkBufferMemKind kind;
} VkGrowBuf;

static bool grow_buf_ensure(VkGrowBuf* g, VkDeviceContext* ctx, size_t bytes, size_t max_cap) {
    if (bytes == 0u) return true;
    if (g->buf.buffer != VK_NULL_HANDLE && g->buf.size >= bytes) return true;
    size_t nc = (size_t)g->buf.size + ((size_t)g->buf.size >> 1);
    if (nc < bytes) nc = bytes;
    if (max_cap >= bytes && nc > max_cap) nc = max_cap;
    vk_buf_destroy(&g->buf);
    return vk_buf_create(ctx, nc, g->kind, &g->buf);
}

static void grow_buf_reset(VkGrowBuf* g) { vk_buf_destroy(&g->buf); }

/* ============================================================================
 * Per-Slot Cached NuFFT-1 Plan Table
 * ============================================================================ */

typedef struct VkPlanCacheEntry {
    VkPrecKind prec;
    int N_block;
    VkPswfMode mode;
    bool geo_fp16;
    bool fp64_precomp;
    size_t est_bytes;
    VkNufft1Plan plan;
} VkPlanCacheEntry;

typedef struct VkStreamSlot {
    VkDeviceContext* ctx;
    VkCmdBatch batch;

    VkGrowBuf h_in;
    VkGrowBuf h_power;
    VkGrowBuf h_cond;

    VkGrowBuf d_in;
    VkGrowBuf d_src;
    VkGrowBuf d_trig;
    VkGrowBuf d_ihs_acc;
    VkGrowBuf d_a_scratch;
    VkGrowBuf d_power;
    VkGrowBuf d_cond;

    VkPeakScanScratch peak_scratch;
    VkEvalScratch eval_scratch;

    VkPlanCacheEntry* plans;
    size_t plan_count;
    size_t plan_cap;
    size_t cached_plan_bytes;
} VkStreamSlot;

static size_t slot_slab_bytes(const VkStreamSlot* s) {
    return (size_t)s->d_in.buf.size + (size_t)s->d_src.buf.size + (size_t)s->d_trig.buf.size + (size_t)s->d_ihs_acc.buf.size + (size_t)s->d_a_scratch.buf.size +
           (size_t)s->d_power.buf.size + (size_t)s->d_cond.buf.size;
}

static void slot_clear_plans(VkStreamSlot* s) {
    for (size_t i = 0; i < s->plan_count; ++i) {
        vk_nufft1_plan_destroy(&s->plans[i].plan);
    }
    s->plan_count = 0;
    s->cached_plan_bytes = 0;
}

static void slot_clear_slabs(VkStreamSlot* s) {
    grow_buf_reset(&s->d_in);
    grow_buf_reset(&s->d_src);
    grow_buf_reset(&s->d_trig);
    grow_buf_reset(&s->d_ihs_acc);
    grow_buf_reset(&s->d_a_scratch);
    grow_buf_reset(&s->d_power);
    grow_buf_reset(&s->d_cond);
}

static size_t proj_one(const VkGrowBuf* b, size_t need) { return (need <= (size_t)b->buf.size) ? (size_t)b->buf.size : need; }

static void trim_one(VkGrowBuf* b, size_t need) {
    if (need == 0u || (size_t)b->buf.size > need * 2u) {
        grow_buf_reset(b);
    }
}

static void slot_enforce_budget(VkStreamSlot* s, size_t slot_budget, size_t need_in, size_t need_src, size_t need_trig, size_t need_acc, size_t need_scr,
                                size_t need_pow, size_t need_cond) {
    size_t proj = proj_one(&s->d_in, need_in) + proj_one(&s->d_src, need_src) + proj_one(&s->d_trig, need_trig) + proj_one(&s->d_ihs_acc, need_acc) +
                  proj_one(&s->d_a_scratch, need_scr) + proj_one(&s->d_power, need_pow) + proj_one(&s->d_cond, need_cond) + s->cached_plan_bytes;
    if (proj <= slot_budget) return;

    trim_one(&s->d_in, need_in);
    trim_one(&s->d_src, need_src);
    trim_one(&s->d_trig, need_trig);
    trim_one(&s->d_ihs_acc, need_acc);
    trim_one(&s->d_a_scratch, need_scr);
    trim_one(&s->d_power, need_pow);
    trim_one(&s->d_cond, need_cond);

    size_t after = proj_one(&s->d_in, need_in) + proj_one(&s->d_src, need_src) + proj_one(&s->d_trig, need_trig) + proj_one(&s->d_ihs_acc, need_acc) +
                   proj_one(&s->d_a_scratch, need_scr) + proj_one(&s->d_power, need_pow) + proj_one(&s->d_cond, need_cond) + s->cached_plan_bytes;
    if (after > slot_budget) {
        slot_clear_plans(s);
    }
}

static size_t slot_find_plan_idx(const VkStreamSlot* s, VkPrecKind prec, int N_block, size_t min_bs, VkPswfMode mode, bool geo_fp16, bool fp64_precomp) {
    for (size_t i = 0; i < s->plan_count; ++i) {
        const VkPlanCacheEntry* e = &s->plans[i];
        if (e->prec == prec && e->N_block == N_block && e->mode == mode && e->geo_fp16 == geo_fp16 && e->fp64_precomp == fp64_precomp &&
            e->plan.max_bs >= min_bs) {
            return i;
        }
    }
    return SIZE_MAX;
}

static size_t slot_get_or_create_plan_idx(VkStreamSlot* s, vk_mutex_t* plan_create_mtx, size_t slot_budget, VkPrecKind prec, int M_hint, int N_block, int w,
                                          size_t plan_max_bs, size_t min_bs, VkPswfMode mode, bool geo_fp16, bool fp64_precomp) {
    size_t replace_idx = SIZE_MAX;
    for (size_t i = 0; i < s->plan_count; ++i) {
        VkPlanCacheEntry* e = &s->plans[i];
        if (e->prec == prec && e->N_block == N_block && e->mode == mode && e->geo_fp16 == geo_fp16 && e->fp64_precomp == fp64_precomp) {
            if (e->plan.max_bs >= min_bs) return i;
            replace_idx = i;
            break;
        }
    }

    size_t cbytes = vk_complex_bytes_for(prec);
    size_t sbytes = vk_scalar_bytes_for(prec);
    int init_M = (M_hint > 256) ? M_hint : 256;
    size_t est_bytes = 2u * plan_max_bs * (size_t)(2 * N_block) * cbytes + (size_t)init_M * (4u + sbytes + cbytes + (size_t)w * sbytes) * 3u;
    if (replace_idx != SIZE_MAX) {
        s->cached_plan_bytes -= (s->plans[replace_idx].est_bytes <= s->cached_plan_bytes) ? s->plans[replace_idx].est_bytes : s->cached_plan_bytes;
        vk_nufft1_plan_destroy(&s->plans[replace_idx].plan);
        if (replace_idx + 1u < s->plan_count) {
            s->plans[replace_idx] = s->plans[s->plan_count - 1u];
        }
        s->plan_count--;
    }
    if (slot_slab_bytes(s) + s->cached_plan_bytes + est_bytes > slot_budget && s->cached_plan_bytes > 0u) {
        slot_clear_plans(s);
    }

    if (s->plan_count == s->plan_cap) {
        size_t nc = (s->plan_cap == 0u) ? 8u : (s->plan_cap * 2u);
        VkPlanCacheEntry* np = (VkPlanCacheEntry*)realloc(s->plans, nc * sizeof(VkPlanCacheEntry));
        if (!np) return SIZE_MAX;
        s->plans = np;
        s->plan_cap = nc;
    }

    vk_mutex_lock(plan_create_mtx);
    VkNufft1LaunchConfig cfg = vk_nufft1_launch_config_default();
    cfg.use_geo_scale_fp16 = geo_fp16;
    cfg.use_fp64_precomp = fp64_precomp;
    size_t idx = s->plan_count;
    VkPlanCacheEntry* e = &s->plans[idx];
    memset(e, 0, sizeof(*e));
    bool ok = vk_nufft1_plan_init(&e->plan, s->ctx, prec, +1, init_M, N_block, w, mode, plan_max_bs, &cfg);
    vk_mutex_unlock(plan_create_mtx);
    if (!ok) return SIZE_MAX;

    e->prec = prec;
    e->N_block = N_block;
    e->mode = mode;
    e->geo_fp16 = geo_fp16;
    e->fp64_precomp = fp64_precomp;
    e->est_bytes = est_bytes;
    s->plan_count++;
    s->cached_plan_bytes += est_bytes;
    return idx;
}

static VkNufft1Plan* slot_get_or_create_plan(VkStreamSlot* s, vk_mutex_t* plan_create_mtx, size_t slot_budget, VkPrecKind prec, int M_hint, int N_block, int w,
                                             size_t plan_max_bs, VkPswfMode mode, bool geo_fp16, bool fp64_precomp) {
    size_t idx = slot_get_or_create_plan_idx(s, plan_create_mtx, slot_budget, prec, M_hint, N_block, w, plan_max_bs, 1u, mode, geo_fp16, fp64_precomp);
    return (idx != SIZE_MAX) ? &s->plans[idx].plan : nullptr;
}

/* ============================================================================
 * Per-Device Multi-Stream Runtime Pool
 * ============================================================================ */

typedef struct VkDeviceRuntime {
    VkDeviceContext* ctx;
    int num_slots;
    size_t slot_mem_budget;
    VkStreamSlot* slots;

    vk_mutex_t pool_mtx;
    vk_cond_t pool_cv;
    int* idle_stack;
    int idle_top;

    vk_mutex_t plan_create_mtx;
    vk_mutex_t fp64_probe_mtx;
    bool fp64_probed;
    double fp64_to_fp32_ratio;
    bool precomp_probed[4];
    bool precomp_use_fp64[4];
    bool eval_prec_probed;
    bool eval_use_fp64;
    bool eval_df_veltkamp;
} VkDeviceRuntime;

static vk_mutex_t g_rt_mgr_mtx = VK_MUTEX_INITIALIZER;
static VkDeviceRuntime* g_runtimes[32] = {nullptr};
static int g_override_streams[32] = {0};

static int load_cached_optimal_streams(const char* dev_name) {
    if (!dev_name || dev_name[0] == '\0') return 0;
    char dir[512], path[576];
    dir[0] = '\0';
    vk_os_default_cache_dir(dir, sizeof(dir));
    if (dir[0] == '\0') return 0;
    snprintf(path, sizeof(path), "%s/vulkan_spares.conf", dir);
    FILE* f = fopen(path, "r");
    if (!f) return 0;
    char line[512];
    int opt = 0;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        char* p1 = strchr(line, '|');
        if (!p1) continue;
        *p1 = '\0';
        if (strcmp(line, dev_name) != 0) continue;
        int s = 0;
        if (sscanf(p1 + 1, "%d|", &s) == 1 && s >= 1 && s <= 32) opt = s;
        break;
    }
    fclose(f);
    return opt;
}

static void destroy_device_runtime_locked(int device_id) {
    VkDeviceRuntime* rt = g_runtimes[device_id];
    if (!rt) return;
    for (int i = 0; i < rt->num_slots; ++i) {
        VkStreamSlot* s = &rt->slots[i];
        slot_clear_plans(s);
        free(s->plans);
        slot_clear_slabs(s);
        grow_buf_reset(&s->h_in);
        grow_buf_reset(&s->h_power);
        grow_buf_reset(&s->h_cond);
        vk_peakscan_scratch_destroy(&s->peak_scratch);
        vk_eval_scratch_destroy(&s->eval_scratch);
        vk_batch_destroy(&s->batch);
    }
    free(rt->slots);
    free(rt->idle_stack);
    vk_mutex_destroy(&rt->pool_mtx);
    vk_cond_destroy(&rt->pool_cv);
    vk_mutex_destroy(&rt->plan_create_mtx);
    vk_mutex_destroy(&rt->fp64_probe_mtx);
    free(rt);
    g_runtimes[device_id] = nullptr;
}

static VkDeviceRuntime* get_device_runtime(int device_id) {
    const VkDeviceDescriptor* devs = nullptr;
    size_t ndevs = vk_enumerate_devices(&devs);
    if (device_id < 0 || (size_t)device_id >= ndevs || device_id >= 32) {
        char buf[384];
        const char* lerr = vk_loader_error();
        if (ndevs == 0 && lerr && lerr[0] != '\0') {
            snprintf(buf, sizeof(buf), "No Vulkan devices available (%s)", lerr);
        } else {
            snprintf(buf, sizeof(buf), "Invalid Vulkan device ID %d (available devices: %zu)", device_id, ndevs);
        }
        set_last_error(buf);
        return nullptr;
    }

    vk_mutex_lock(&g_rt_mgr_mtx);
    if (g_runtimes[device_id]) {
        VkDeviceRuntime* rt = g_runtimes[device_id];
        vk_mutex_unlock(&g_rt_mgr_mtx);
        return rt;
    }

    char err[256] = {0};
    VkDeviceContext* ctx = vk_ctx_get_shared(device_id, err, sizeof(err));
    if (!ctx) {
        vk_mutex_unlock(&g_rt_mgr_mtx);
        set_last_error(err[0] ? err : "Failed to initialize Vulkan device context");
        return nullptr;
    }

    VkDeviceRuntime* rt = (VkDeviceRuntime*)calloc(1, sizeof(VkDeviceRuntime));
    if (!rt) {
        vk_mutex_unlock(&g_rt_mgr_mtx);
        set_last_error("Out of host memory allocating Vulkan device runtime");
        return nullptr;
    }
    rt->ctx = ctx;
    const VkDeviceFftConfig* dev_cfg = vk_ctx_config(ctx);
    int env_k = vk_env_int_or("TLS_VK_STREAMS", 0);
    if (g_override_streams[device_id] > 0) {
        rt->num_slots = (g_override_streams[device_id] > 32) ? 32 : g_override_streams[device_id];
    } else if (env_k > 0) {
        rt->num_slots = (env_k > 32) ? 32 : env_k;
    } else {
        int cached_k = load_cached_optimal_streams(devs[device_id].name);
        if (cached_k > 0) {
            rt->num_slots = cached_k;
        } else {
            rt->num_slots = (int)vk_device_recommended_stream_count(dev_cfg);
        }
        if (rt->num_slots < 1) rt->num_slots = 1;
        if (rt->num_slots > 32) rt->num_slots = 32;
    }
    rt->slot_mem_budget = vk_device_per_stream_mem_budget(dev_cfg, (size_t)rt->num_slots);

    vk_mutex_init(&rt->pool_mtx);
    vk_cond_init(&rt->pool_cv);
    vk_mutex_init(&rt->plan_create_mtx);
    vk_mutex_init(&rt->fp64_probe_mtx);

    rt->slots = (VkStreamSlot*)calloc((size_t)rt->num_slots, sizeof(VkStreamSlot));
    rt->idle_stack = (int*)malloc((size_t)rt->num_slots * sizeof(int));
    if (!rt->slots || !rt->idle_stack) {
        free(rt->slots);
        free(rt->idle_stack);
        free(rt);
        vk_mutex_unlock(&g_rt_mgr_mtx);
        set_last_error("Out of host memory allocating Vulkan stream slots");
        return nullptr;
    }

    uint32_t nqueues = vk_ctx_queue_count(ctx);
    const VkBufferMemKind in_kind = dev_cfg->has_host_unified_memory ? VK_MEM_UMA_UPLOAD : VK_MEM_DEVICE_LOCAL;
    const VkBufferMemKind out_kind = dev_cfg->has_uma_cached ? VK_MEM_UMA_READBACK : VK_MEM_DEVICE_LOCAL;
    for (int i = 0; i < rt->num_slots; ++i) {
        VkStreamSlot* s = &rt->slots[i];
        s->ctx = ctx;
        s->h_in.kind = VK_MEM_HOST_UPLOAD;
        s->h_power.kind = VK_MEM_HOST_READBACK;
        s->h_cond.kind = VK_MEM_HOST_READBACK;
        s->d_in.kind = in_kind;
        s->d_src.kind = VK_MEM_DEVICE_LOCAL;
        s->d_trig.kind = VK_MEM_DEVICE_LOCAL;
        s->d_ihs_acc.kind = VK_MEM_DEVICE_LOCAL;
        s->d_a_scratch.kind = VK_MEM_DEVICE_LOCAL;
        s->d_power.kind = out_kind;
        s->d_cond.kind = out_kind;
        if (!vk_batch_init(&s->batch, ctx, (uint32_t)i % (nqueues > 0u ? nqueues : 1u))) {
            for (int j = 0; j < i; ++j) vk_batch_destroy(&rt->slots[j].batch);
            free(rt->slots);
            free(rt->idle_stack);
            free(rt);
            vk_mutex_unlock(&g_rt_mgr_mtx);
            set_last_error("Failed to initialize Vulkan stream command batch");
            return nullptr;
        }
        rt->idle_stack[i] = i;
    }
    rt->idle_top = rt->num_slots;
    g_runtimes[device_id] = rt;
    vk_mutex_unlock(&g_rt_mgr_mtx);
    return rt;
}

static int rt_acquire_slot(VkDeviceRuntime* rt) {
    vk_mutex_lock(&rt->pool_mtx);
    while (rt->idle_top == 0) {
        vk_cond_wait(&rt->pool_cv, &rt->pool_mtx);
    }
    int idx = rt->idle_stack[--rt->idle_top];
    vk_mutex_unlock(&rt->pool_mtx);
    return idx;
}

static void rt_release_slot(VkDeviceRuntime* rt, int idx) {
    vk_mutex_lock(&rt->pool_mtx);
    rt->idle_stack[rt->idle_top++] = idx;
    vk_cond_signal(&rt->pool_cv);
    vk_mutex_unlock(&rt->pool_mtx);
}

static void rt_evict_idle_slots(VkDeviceRuntime* rt, VkStreamSlot* active_slot) {
    if (active_slot) slot_clear_plans(active_slot);
    vk_mutex_lock(&rt->pool_mtx);
    for (int i = 0; i < rt->idle_top; ++i) {
        VkStreamSlot* idle_s = &rt->slots[rt->idle_stack[i]];
        if (idle_s != active_slot) {
            slot_clear_plans(idle_s);
            slot_clear_slabs(idle_s);
        }
    }
    vk_mutex_unlock(&rt->pool_mtx);
}

static bool slot_ensure_workspace_slabs(VkDeviceRuntime* rt, VkStreamSlot* slot, size_t in_bytes, size_t src_bytes, size_t trig_bytes, size_t acc_bytes,
                                        size_t scr_bytes, size_t out_bytes, size_t cond_bytes, size_t cap_limit) {
    slot_enforce_budget(slot, rt->slot_mem_budget, in_bytes, src_bytes, trig_bytes, acc_bytes, scr_bytes, out_bytes, cond_bytes);
    const bool uma_up = (slot->d_in.kind == VK_MEM_UMA_UPLOAD);
    const bool uma_dn = (slot->d_power.kind == VK_MEM_UMA_READBACK);
    for (int attempt = 0; attempt < 2; ++attempt) {
        if ((uma_up || grow_buf_ensure(&slot->h_in, rt->ctx, in_bytes, 0u)) && (uma_dn || grow_buf_ensure(&slot->h_power, rt->ctx, out_bytes, 0u)) &&
            (uma_dn || cond_bytes == 0u || grow_buf_ensure(&slot->h_cond, rt->ctx, cond_bytes, 0u)) &&
            grow_buf_ensure(&slot->d_in, rt->ctx, in_bytes, cap_limit) && grow_buf_ensure(&slot->d_src, rt->ctx, src_bytes, cap_limit) &&
            grow_buf_ensure(&slot->d_trig, rt->ctx, trig_bytes, cap_limit) &&
            (acc_bytes == 0u || grow_buf_ensure(&slot->d_ihs_acc, rt->ctx, acc_bytes, cap_limit)) &&
            grow_buf_ensure(&slot->d_power, rt->ctx, out_bytes, cap_limit) &&
            (cond_bytes == 0u || grow_buf_ensure(&slot->d_cond, rt->ctx, cond_bytes, cap_limit)) &&
            (scr_bytes == 0u || grow_buf_ensure(&slot->d_a_scratch, rt->ctx, scr_bytes, cap_limit))) {
            return true;
        }
        if (attempt == 0) {
            slot_clear_slabs(slot);
            vk_eval_scratch_destroy(&slot->eval_scratch);
            rt_evict_idle_slots(rt, slot);
        }
    }
    return false;
}

static double rt_query_fp64_ratio(VkDeviceRuntime* rt) {
    vk_mutex_lock(&rt->fp64_probe_mtx);
    if (!rt->fp64_probed) {
        VkDeviceProbeResult pr = vk_ctx_probe_fp64_ratio(rt->ctx);
        rt->fp64_to_fp32_ratio = pr.fp64_to_fp32_ratio;
        rt->fp64_probed = true;
    }
    double r = rt->fp64_to_fp32_ratio;
    vk_mutex_unlock(&rt->fp64_probe_mtx);
    return r;
}

static bool rt_query_eval_fp64(VkDeviceRuntime* rt, bool* out_df_veltkamp) {
    vk_mutex_lock(&rt->fp64_probe_mtx);
    if (!rt->eval_prec_probed) {
        rt->eval_use_fp64 = vk_eval_query_use_fp64(rt->ctx, &rt->eval_df_veltkamp);
        rt->eval_prec_probed = true;
    }
    bool v = rt->eval_use_fp64;
    if (out_df_veltkamp) *out_df_veltkamp = rt->eval_df_veltkamp;
    vk_mutex_unlock(&rt->fp64_probe_mtx);
    return v;
}

typedef struct PrecompBenchCtx {
    VkDeviceContext* ctx;
    VkCmdBatch batch;
    VkPrecKind prec;
    int w;
    int M;
    int b_count;
    int nfft;
    size_t wg_size;
    VkBufferAlloc d_x, d_w, d_yw, d_src, d_tbl, d_first, d_shift, d_weights;
} PrecompBenchCtx;

static const char* prec_tag_str(VkPrecKind prec) {
    switch (prec) {
        case VK_PREC_HALF:
            return "h";
        case VK_PREC_FLOAT:
            return "f";
        case VK_PREC_DF:
            return "df";
        case VK_PREC_DOUBLE:
            return "d";
    }
    return "f";
}

static bool precomp_bench_run(size_t cand_idx, int reps, void* user_data) {
    PrecompBenchCtx* bc = (PrecompBenchCtx*)user_data;
    bool fp64 = (cand_idx == 1u);
    VkBufferSlice s_x = vk_buf_slice(&bc->d_x, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_w = vk_buf_slice(&bc->d_w, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_yw = vk_buf_slice(&bc->d_yw, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_src = vk_buf_slice(&bc->d_src, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_tbl = vk_buf_slice(&bc->d_tbl, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_first = vk_buf_slice(&bc->d_first, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_shift = vk_buf_slice(&bc->d_shift, 0, VK_WHOLE_SIZE);
    VkBufferSlice s_weights = vk_buf_slice(&bc->d_weights, 0, VK_WHOLE_SIZE);
    if (!vk_batch_begin(&bc->batch)) return false;
    for (int r = 0; r < reps; ++r) {
        if (!vk_record_build_subgrid_sources(bc->ctx, &bc->batch, bc->prec, false, fp64, s_x, 0u, s_w, 0u, s_yw, 0u, true, s_src, bc->M, 0, bc->b_count, 10.0,
                                             0.01, bc->wg_size)) {
            return false;
        }
        if (!vk_record_nufft1_precomp_bench(bc->ctx, &bc->batch, bc->prec, bc->w, fp64, s_x, s_tbl, s_first, s_shift, s_weights, bc->M, bc->nfft, 1e-4,
                                            bc->wg_size)) {
            return false;
        }
        if (r + 1 < reps) vk_batch_barrier_c2c(&bc->batch);
    }
    return vk_batch_submit_and_wait(&bc->batch);
}

static bool precomp_bench_conserv(size_t a, size_t b, void* user_data) {
    (void)b;
    (void)user_data;
    return (a == 0u); /* Conservative tie-breaker prefers Dekker DF over native FP64 */
}

static bool rt_query_precomp_fp64(VkDeviceRuntime* rt, VkPrecKind prec) {
    const VkDeviceFftConfig* dev_cfg = vk_ctx_config(rt->ctx);
    if (!dev_cfg->has_fp64) return false;
    if (prec == VK_PREC_DOUBLE) return true;

    VkPrecompMode emode = vk_env_precomp_mode();
    if (emode == VK_PRECOMP_DF) return false;
    if (emode == VK_PRECOMP_FP64) return true;

    int pidx = (int)prec;
    vk_mutex_lock(&rt->fp64_probe_mtx);
    if (rt->precomp_probed[pidx]) {
        bool v = rt->precomp_use_fp64[pidx];
        vk_mutex_unlock(&rt->fp64_probe_mtx);
        return v;
    }

    char cpath[512] = {0};
    char ckey[384] = {0};
    vk_autotune_resolve_cache_path(nullptr, cpath, sizeof(cpath));
    vk_autotune_make_key(dev_cfg, prec_tag_str(prec), 0, "precomp", 1, ckey, sizeof(ckey));
    VkAutotuneEntry ent = {0};
    if (vk_autotune_cache_get(cpath, ckey, &ent)) {
        bool chosen = (strcmp(ent.variant_id, "fp64") == 0);
        rt->precomp_probed[pidx] = true;
        rt->precomp_use_fp64[pidx] = chosen;
        vk_mutex_unlock(&rt->fp64_probe_mtx);
        return chosen;
    }

    bool chosen = false;
    PrecompBenchCtx bc = {0};
    bc.ctx = rt->ctx;
    bc.prec = prec;
    bc.w = (prec == VK_PREC_HALF) ? 4 : ((prec == VK_PREC_FLOAT) ? 8 : 14);
    bc.M = dev_cfg->is_gpu ? 2048 : 512;
    bc.b_count = dev_cfg->is_gpu ? 32 : 8;
    bc.nfft = 8192;
    bc.wg_size = vk_device_default_padded_wg(dev_cfg, 256u);

    size_t tbl_bytes = 0u;
    const void* tbl_host = vk_pswf_get_flat_table(prec, bc.w, VK_PSWF43, false, &tbl_bytes);
    size_t sbytes = vk_scalar_bytes_for(prec);
    size_t cbytes = vk_complex_bytes_for(prec);
    VkBufferAlloc h_tbl = {0};
    if (tbl_host && tbl_bytes > 0u && vk_batch_init(&bc.batch, rt->ctx, 0u) && vk_buf_create(rt->ctx, tbl_bytes, VK_MEM_HOST_UPLOAD, &h_tbl) &&
        vk_buf_create(rt->ctx, (size_t)bc.M * 8u, VK_MEM_DEVICE_LOCAL, &bc.d_x) &&
        vk_buf_create(rt->ctx, (size_t)bc.M * sbytes, VK_MEM_DEVICE_LOCAL, &bc.d_w) &&
        vk_buf_create(rt->ctx, (size_t)bc.M * sbytes, VK_MEM_DEVICE_LOCAL, &bc.d_yw) &&
        vk_buf_create(rt->ctx, 2u * (size_t)bc.b_count * (size_t)bc.M * cbytes, VK_MEM_DEVICE_LOCAL, &bc.d_src) &&
        vk_buf_create(rt->ctx, tbl_bytes, VK_MEM_DEVICE_LOCAL, &bc.d_tbl) &&
        vk_buf_create(rt->ctx, (size_t)bc.M * sizeof(int32_t), VK_MEM_DEVICE_LOCAL, &bc.d_first) &&
        vk_buf_create(rt->ctx, (size_t)bc.M * cbytes, VK_MEM_DEVICE_LOCAL, &bc.d_shift) &&
        vk_buf_create(rt->ctx, (size_t)bc.M * (size_t)bc.w * sbytes, VK_MEM_DEVICE_LOCAL, &bc.d_weights)) {
        memcpy(h_tbl.mapped, tbl_host, tbl_bytes);
        if (vk_batch_begin(&bc.batch)) {
            vk_batch_copy(&bc.batch, vk_buf_slice(&h_tbl, 0, tbl_bytes), vk_buf_slice(&bc.d_tbl, 0, tbl_bytes), tbl_bytes);
            vk_batch_fill(&bc.batch, vk_buf_slice(&bc.d_x, 0, VK_WHOLE_SIZE), (VkDeviceSize)bc.d_x.size, 0u);
            vk_batch_fill(&bc.batch, vk_buf_slice(&bc.d_w, 0, VK_WHOLE_SIZE), (VkDeviceSize)bc.d_w.size, 0u);
            vk_batch_fill(&bc.batch, vk_buf_slice(&bc.d_yw, 0, VK_WHOLE_SIZE), (VkDeviceSize)bc.d_yw.size, 0u);
            if (vk_batch_submit_and_wait(&bc.batch)) {
                vk_ctx_autotune_push();
                VkInterleavedBenchResult bres = vk_run_interleaved_bench(2u, precomp_bench_run, precomp_bench_conserv, &bc, 5, 1.5, 16, 0.015, 0.06);
                vk_ctx_autotune_pop();
                if (bres.ok) {
                    chosen = (bres.chosen_idx == 1u);
                    memset(&ent, 0, sizeof(ent));
                    snprintf(ent.variant_id, sizeof(ent.variant_id), "%s", chosen ? "fp64" : "df");
                    snprintf(ent.runner_up_id, sizeof(ent.runner_up_id), "%s", chosen ? "df" : "fp64");
                    ent.margin_pct = bres.margin_pct;
                    vk_autotune_cache_put(cpath, ckey, &ent);
                }
            }
        }
    }
    vk_buf_destroy(&h_tbl);
    vk_batch_destroy(&bc.batch);
    vk_buf_destroy(&bc.d_x);
    vk_buf_destroy(&bc.d_w);
    vk_buf_destroy(&bc.d_yw);
    vk_buf_destroy(&bc.d_src);
    vk_buf_destroy(&bc.d_tbl);
    vk_buf_destroy(&bc.d_first);
    vk_buf_destroy(&bc.d_shift);
    vk_buf_destroy(&bc.d_weights);

    rt->precomp_probed[pidx] = true;
    rt->precomp_use_fp64[pidx] = chosen;
    vk_mutex_unlock(&rt->fp64_probe_mtx);
    return chosen;
}

/* ============================================================================
 * Validation & Output Copy Helpers
 * ============================================================================ */

static int validate_common_args(const void* t, const void* y, const void* dy, const void* power, int M, double f0, double df, int N, int degree) {
    if (!t || !y || !dy || !power || M <= 0 || N <= 0 || degree <= 0 || !isfinite(f0) || !isfinite(df) || f0 < 0.0 || df <= 0.0) {
        set_last_error("Invalid periodogram argument");
        return TLS_VK_ERR_ARGUMENT;
    }
    if (M < 2 * degree + 2) {
        set_last_error("Degenerate input: M < 2 * degree + 2");
        return TLS_VK_ERR_DEGENERATE;
    }
    return TLS_VK_OK;
}

static int parse_backend(int backend, VkPswfMode* out_mode) {
    if (backend == TLS_VK_BACKEND_PSWF43) {
        *out_mode = VK_PSWF43;
        return TLS_VK_OK;
    }
    if (backend == TLS_VK_BACKEND_PSWF21) {
        *out_mode = VK_PSWF21;
        return TLS_VK_OK;
    }
    set_last_error("Unsupported backend; Vulkan offload supports 'pswf43' and 'pswf21'");
    return TLS_VK_ERR_BACKEND;
}

static void copy_dev_out_to_host(VkPrecKind prec, const void* restrict src, void* restrict dst, int Nf) {
    if (prec == VK_PREC_HALF || prec == VK_PREC_FLOAT) {
        memcpy(dst, src, (size_t)Nf * sizeof(float));
    } else if (prec == VK_PREC_DOUBLE) {
        memcpy(dst, src, (size_t)Nf * sizeof(double));
    } else {
        const VkDf* restrict s = (const VkDf*)src;
        double* restrict d = (double*)dst;
        for (int i = 0; i < Nf; ++i) {
            d[i] = (double)s[i].hi + (double)s[i].lo;
        }
    }
}

/* ============================================================================
 * Core FastChi2 Execution (All 4 Precisions)
 * ============================================================================ */

typedef struct VkPeakScanReq {
    float threshold;
    float oversampling;
    int max_peaks;
    VkPeakOut* peaks_out;
    int* out_npeaks;
    int* out_overflow;
    /* Optional m3/m4 on-GPU GB/BLS evaluation of all local peaks from d_power. */
    const VkEvalConfig* eval_cfg;
    const double* raw_t;
    const float* raw_y;
    VkEvalPeakOut* eval_peaks_out;
    float* eval_power_out;
} VkPeakScanReq;

static int run_gpu_nufft_eval_tail(VkDeviceRuntime* rt, VkStreamSlot* slot, const VkDeviceFftConfig* dev_cfg, VkPrecKind prec, VkBufferSlice d_power,
                                   size_t out_bytes, int M, int Nf, double f0, double df, const VkPeakScanReq* req) {
    if (!req || !req->eval_cfg || !req->raw_t || !req->raw_y || !req->eval_peaks_out || req->eval_cfg->max_peaks <= 0) {
        return TLS_VK_ERR_ARGUMENT;
    }
    const bool want_grid = (req->eval_cfg->want_grid != 0 && req->eval_power_out != nullptr);
    const bool uma_dn = (slot->d_power.kind == VK_MEM_UMA_READBACK);

    /* Finish the in-flight NuFFT sweep batch (and copy power_out if -s requested). */
    if (want_grid && !uma_dn) {
        vk_batch_barrier_c2t(&slot->batch);
        vk_batch_copy(&slot->batch, d_power, vk_buf_slice(&slot->h_power.buf, 0, out_bytes), out_bytes);
    }
    if (!vk_batch_submit_and_wait(&slot->batch)) {
        set_last_error("Vulkan command submission failed during NuFFT sweep for m3/m4");
        return TLS_VK_ERR_RUNTIME;
    }
    if (want_grid) {
        copy_dev_out_to_host(prec, uma_dn ? slot->d_power.buf.mapped : slot->h_power.buf.mapped, req->eval_power_out, Nf);
    }

    if (req->out_npeaks) *req->out_npeaks = 0;
    if (req->out_overflow) *req->out_overflow = 0;
    if (Nf <= 2) return TLS_VK_OK;

    bool df_vk = false;
    bool use_fp64 = rt_query_eval_fp64(rt, &df_vk);
    VkEvalPreparedJob job;
    int rc = vk_eval_prepare_and_upload(rt->ctx, &slot->batch, &slot->eval_scratch, rt->slot_mem_budget, use_fp64, df_vk, req->raw_t, req->raw_y, M, f0, df,
                                        req->eval_cfg, &job);
    if (rc != TLS_VK_OK) {
        if (rc == -10) {
            set_last_error("Tiny-M GB wrap requires CPU fallback");
        } else {
            set_last_error("Vulkan GB/BLS peak evaluation prep failed");
        }
        return rc;
    }

    const VkPeakScanConfig sc = vk_peakscan_select_config(dev_cfg);
    /* Window d_power in chunks of <= 65536 bins so peak count per chunk is <= 32768 (zero overflow). */
    const uint32_t win_nf = (Nf > 65536) ? 65536u : (uint32_t)Nf;
    const uint32_t max_cap = (win_nf / 2u + 64u > sc.block_sort_cap) ? (win_nf / 2u + 64u) : sc.block_sort_cap;
    const uint32_t max_k = (uint32_t)req->eval_cfg->max_peaks;
    const uint32_t top_n_pre = (req->eval_cfg->top_n_before_eval > 0) ? (uint32_t)req->eval_cfg->top_n_before_eval : 0u;
    const uint32_t ps_k = (top_n_pre > max_k) ? top_n_pre : max_k;
    if (!vk_peakscan_scratch_ensure(&slot->peak_scratch, rt->ctx, max_cap, ps_k, &sc)) {
        set_last_error("Vulkan m2/m3/m4 peak-scan scratch allocation failed");
        return TLS_VK_ERR_ALLOC;
    }

    int n_merged = 0;
    int any_ovf = 0;
    const bool do_bs = (req->eval_cfg->do_binsearch != 0);

    if (top_n_pre > 0u) {
        /* -m2 on-GPU peak refinement: extract above-threshold NuFFT peaks across windows,
         * merge top-top_n_pre by NuFFT power, upload compact (grid_idx, du) metadata,
         * and run 12-step GPU GB/BLS binsearch on ONLY those retained top-N candidates. */
        uint32_t* top_meta = (uint32_t*)malloc((size_t)top_n_pre * 2u * sizeof(uint32_t));
        float* top_pow = (float*)malloc((size_t)top_n_pre * sizeof(float));
        if (!top_meta || !top_pow) {
            free(top_meta);
            free(top_pow);
            return TLS_VK_ERR_ALLOC;
        }
        uint32_t n_top = 0u;
        for (uint32_t start = 0u; start < (uint32_t)Nf; start += win_nf) {
            uint32_t valid = (uint32_t)Nf - start;
            if (valid > win_nf) valid = win_nf;
            uint32_t buf_base = (start > 0u) ? (start - 2u) : 0u;
            int scan_n = (int)((start > 0u) ? (valid + 2u) : valid);
            if (scan_n <= 2) continue;
            if (!vk_batch_begin(&slot->batch)) {
                free(top_meta);
                free(top_pow);
                return TLS_VK_ERR_RUNTIME;
            }
            vk_peakscan_record_reset(&slot->batch, &slot->peak_scratch);
            if (!vk_peakscan_record_chunk_extract_ex(rt->ctx, &slot->batch, &slot->peak_scratch, &sc, d_power, buf_base, buf_base, scan_n,
                                                     req->eval_cfg->threshold, req->eval_cfg->oversampling, max_cap, 0u) ||
                !vk_peakscan_record_sort_tail(rt->ctx, &slot->batch, &slot->peak_scratch, &sc, max_cap, top_n_pre) ||
                !vk_batch_submit_and_wait(&slot->batch)) {
                free(top_meta);
                free(top_pow);
                return TLS_VK_ERR_RUNTIME;
            }
            const uint32_t* raw_out = nullptr;
            uint32_t n_out = 0u;
            int ovf = 0;
            if (!vk_peakscan_finish_fused(rt->ctx, &slot->batch, &slot->peak_scratch, &sc, max_cap, top_n_pre, &raw_out, &n_out, &ovf)) {
                free(top_meta);
                free(top_pow);
                return TLS_VK_ERR_RUNTIME;
            }
            if (ovf) any_ovf = 1;
            if (!any_ovf && raw_out) {
                for (uint32_t j = 0u; j < n_out; ++j) {
                    uint32_t gidx = raw_out[j * 4u + 0u];
                    uint32_t du_b = raw_out[j * 4u + 1u];
                    uint32_t vy_b = raw_out[j * 4u + 2u];
                    float vy = 0.0f;
                    memcpy(&vy, &vy_b, sizeof(float));
                    if (n_top == top_n_pre && vy <= top_pow[n_top - 1u]) continue;
                    uint32_t pos = (n_top < top_n_pre) ? n_top++ : (top_n_pre - 1u);
                    while (pos > 0u && vy > top_pow[pos - 1u]) {
                        top_pow[pos] = top_pow[pos - 1u];
                        top_meta[pos * 2u + 0u] = top_meta[(pos - 1u) * 2u + 0u];
                        top_meta[pos * 2u + 1u] = top_meta[(pos - 1u) * 2u + 1u];
                        --pos;
                    }
                    top_pow[pos] = vy;
                    top_meta[pos * 2u + 0u] = gidx;
                    top_meta[pos * 2u + 1u] = du_b;
                }
            }
        }
        free(top_pow);
        if (!any_ovf && n_top > 0u) {
            uint32_t hdr_u[4] = {n_top, 0u, 0u, 0u};
            bool up_ok = vk_batch_upload_sync(&slot->batch, top_meta, vk_buf_slice(&slot->peak_scratch.d_meta, 0, (size_t)n_top * 8u), (size_t)n_top * 8u) &&
                         vk_batch_upload_sync(&slot->batch, hdr_u, vk_buf_slice(&slot->peak_scratch.d_hdr, 0, 16u), 16u);
            free(top_meta);
            if (!up_ok || !vk_batch_begin(&slot->batch)) return TLS_VK_ERR_RUNTIME;
            rc = vk_eval_execute_extracted_peaks(rt->ctx, &slot->batch, &slot->eval_scratch, &slot->peak_scratch, &sc, &job, do_bs, max_cap, max_k,
                                                 req->eval_peaks_out, &n_merged, &any_ovf);
            if (rc != TLS_VK_OK) {
                set_last_error("Vulkan m2 GPU peak refinement failed");
                return rc;
            }
        } else {
            free(top_meta);
        }
        if (req->out_npeaks) *req->out_npeaks = any_ovf ? 0 : n_merged;
        if (req->out_overflow) *req->out_overflow = any_ovf;
        return TLS_VK_OK;
    }

    for (uint32_t start = 0u; start < (uint32_t)Nf; start += win_nf) {
        uint32_t valid = (uint32_t)Nf - start;
        if (valid > win_nf) valid = win_nf;
        uint32_t buf_base = (start > 0u) ? (start - 2u) : 0u;
        int scan_n = (int)((start > 0u) ? (valid + 2u) : valid);
        if (scan_n <= 2) continue;

        if (!vk_batch_begin(&slot->batch)) {
            set_last_error("Vulkan m3/m4 batch begin failed");
            return TLS_VK_ERR_RUNTIME;
        }
        vk_peakscan_record_reset(&slot->batch, &slot->peak_scratch);
        if (!vk_peakscan_record_chunk_extract_ex(rt->ctx, &slot->batch, &slot->peak_scratch, &sc, d_power, buf_base, buf_base, scan_n, -3.4e38f,
                                                 req->eval_cfg->oversampling, max_cap, 1u /* eval_all */)) {
            set_last_error("Vulkan m3/m4 peak_extract failed");
            return TLS_VK_ERR_RUNTIME;
        }
        rc = vk_eval_execute_extracted_peaks(rt->ctx, &slot->batch, &slot->eval_scratch, &slot->peak_scratch, &sc, &job, do_bs, max_cap, max_k,
                                             req->eval_peaks_out, &n_merged, &any_ovf);
        if (rc != TLS_VK_OK) {
            set_last_error("Vulkan m3/m4 GPU peak evaluation failed");
            return rc;
        }
    }

    if (req->out_npeaks) *req->out_npeaks = any_ovf ? 0 : n_merged;
    if (req->out_overflow) *req->out_overflow = any_ovf;
    return TLS_VK_OK;
}

static int run_gpu_peakscan_tail(VkDeviceContext* ctx, VkStreamSlot* slot, const VkDeviceFftConfig* dev_cfg, VkBufferSlice d_power, int Nf, double f0,
                                 double df, const VkPeakScanReq* req) {
    if (!req || !req->peaks_out || req->max_peaks <= 0) return TLS_VK_ERR_ARGUMENT;
    VkPeakScanConfig sc = vk_peakscan_select_config(dev_cfg);
    uint32_t max_cap = vk_peakscan_calc_max_cap(Nf, req->oversampling, &sc);
    uint32_t max_k = (uint32_t)req->max_peaks;
    if (!vk_peakscan_scratch_ensure(&slot->peak_scratch, ctx, max_cap, max_k, &sc)) {
        set_last_error("Vulkan peak-scan scratch buffer allocation failed");
        return TLS_VK_ERR_ALLOC;
    }

    vk_batch_barrier_c2c(&slot->batch);
    if (!vk_peakscan_record_fused_fastpath(ctx, &slot->batch, &slot->peak_scratch, &sc, d_power, Nf, req->threshold, req->oversampling, max_cap, max_k)) {
        set_last_error("Vulkan fused peak-scan dispatch recording failed");
        return TLS_VK_ERR_RUNTIME;
    }
    if (!vk_batch_submit_and_wait(&slot->batch)) {
        set_last_error("Vulkan command submission failed during sweep + fused peak scan");
        return TLS_VK_ERR_RUNTIME;
    }

    const uint32_t* raw_out = nullptr;
    uint32_t out_n = 0u;
    int overflow = 0;
    bool ok = vk_peakscan_finish_fused(ctx, &slot->batch, &slot->peak_scratch, &sc, max_cap, max_k, &raw_out, &out_n, &overflow);
    if (!ok) {
        set_last_error("Vulkan GPU radix sort / peak readback failed");
        return TLS_VK_ERR_RUNTIME;
    }
    for (uint32_t i = 0u; i < out_n; ++i) {
        uint32_t idx = raw_out[i * 4u + 0u];
        uint32_t du_bits = raw_out[i * 4u + 1u];
        uint32_t vy_bits = raw_out[i * 4u + 2u];
        float du = 0.0f, vy = 0.0f;
        memcpy(&du, &du_bits, sizeof(float));
        memcpy(&vy, &vy_bits, sizeof(float));
        req->peaks_out[i].freq = f0 + ((double)idx + (double)du) * df;
        req->peaks_out[i].power = vy;
        req->peaks_out[i]._pad = 0.0f;
    }
    if (req->out_npeaks) *req->out_npeaks = (int)out_n;
    if (req->out_overflow) *req->out_overflow = overflow;
    return TLS_VK_OK;
}

/* ============================================================================
 * On-the-fly Chunked GPU Peak Detection + Top-K Truncation (for long grids)
 * ============================================================================ */

#define VK_STREAM_POW_PAD_FLOATS 64u /* 256B aligned prefix holding 2 overlap floats at [62..63] */

typedef struct VkStreamingPeakState {
    bool active;
    VkPeakScanConfig sc;
    uint32_t max_cap;
    uint32_t max_k;
    uint32_t bins_since_flush;
    int n_merged;
    int overflow;
} VkStreamingPeakState;

static int streaming_peaks_init(VkStreamingPeakState* st, VkDeviceContext* ctx, VkStreamSlot* slot, const VkDeviceFftConfig* dev_cfg, int Nf,
                                const VkPeakScanReq* req) {
    memset(st, 0, sizeof(*st));
    if (!req || !req->peaks_out || req->max_peaks <= 0) return TLS_VK_ERR_ARGUMENT;
    st->active = true;
    st->sc = vk_peakscan_select_config(dev_cfg);
    st->max_cap = vk_peakscan_calc_max_cap(Nf, req->oversampling, &st->sc);
    if (st->max_cap > 65536u) st->max_cap = 65536u;
    if (st->max_cap < 4096u) st->max_cap = 4096u;
    st->max_k = (uint32_t)req->max_peaks;
    if (!vk_peakscan_scratch_ensure(&slot->peak_scratch, ctx, st->max_cap, st->max_k, &st->sc)) {
        set_last_error("Vulkan streaming peak-scan scratch allocation failed");
        return TLS_VK_ERR_ALLOC;
    }
    return TLS_VK_OK;
}

static void streaming_peaks_merge(VkStreamingPeakState* st, const uint32_t* raw_out, uint32_t n_new, double f0, double df, const VkPeakScanReq* req) {
    for (uint32_t j = 0u; j < n_new; ++j) {
        uint32_t grid_idx = raw_out[j * 4u + 0u];
        uint32_t du_bits = raw_out[j * 4u + 1u];
        uint32_t vy_bits = raw_out[j * 4u + 2u];
        float du = 0.0f, vy = 0.0f;
        memcpy(&du, &du_bits, sizeof(float));
        memcpy(&vy, &vy_bits, sizeof(float));
        double freq = f0 + ((double)grid_idx + (double)du) * df;

        if (st->n_merged == (int)st->max_k && vy <= req->peaks_out[st->n_merged - 1].power) continue;
        int pos = (st->n_merged < (int)st->max_k) ? st->n_merged++ : (st->n_merged - 1);
        while (pos > 0 && vy > req->peaks_out[pos - 1].power) {
            req->peaks_out[pos] = req->peaks_out[pos - 1];
            --pos;
        }
        req->peaks_out[pos].freq = freq;
        req->peaks_out[pos].power = vy;
        req->peaks_out[pos]._pad = 0.0f;
    }
}

static int streaming_peaks_on_chunk(VkStreamingPeakState* st, VkDeviceContext* ctx, VkStreamSlot* slot, int chunk_start, int chunk_valid, bool is_last,
                                    double f0, double df, const VkPeakScanReq* req) {
    const uint32_t buf_base = (chunk_start == 0) ? VK_STREAM_POW_PAD_FLOATS : (VK_STREAM_POW_PAD_FLOATS - 2u);
    const uint32_t global_base = (chunk_start == 0) ? 0u : (uint32_t)(chunk_start - 2);
    const int scan_nfreq = (chunk_start == 0) ? chunk_valid : (chunk_valid + 2);
    VkBufferSlice d_pow_full = vk_buf_slice(&slot->d_power.buf, 0, VK_WHOLE_SIZE);

    vk_batch_barrier_c2c(&slot->batch);
    if (!vk_peakscan_record_chunk_extract(ctx, &slot->batch, &slot->peak_scratch, &st->sc, d_pow_full, buf_base, global_base, scan_nfreq, req->threshold,
                                          req->oversampling, st->max_cap)) {
        set_last_error("Vulkan streaming chunk peak_extract recording failed");
        return TLS_VK_ERR_RUNTIME;
    }

    if (!is_last && chunk_valid >= 2) {
        vk_batch_barrier_c2t(&slot->batch);
        VkDeviceSize src_off = (VkDeviceSize)(VK_STREAM_POW_PAD_FLOATS + (uint32_t)chunk_valid - 2u) * sizeof(float);
        VkDeviceSize dst_off = (VkDeviceSize)(VK_STREAM_POW_PAD_FLOATS - 2u) * sizeof(float);
        vk_batch_copy(&slot->batch, vk_buf_slice(&slot->d_power.buf, src_off, 8u), vk_buf_slice(&slot->d_power.buf, dst_off, 8u), 8u);
        vk_batch_barrier_t2c(&slot->batch);
    }

    st->bins_since_flush += (uint32_t)chunk_valid;
    const bool do_flush = is_last || (st->bins_since_flush >= st->max_cap * 3u);
    if (!do_flush) return TLS_VK_OK;

    if (!vk_peakscan_record_sort_tail(ctx, &slot->batch, &slot->peak_scratch, &st->sc, st->max_cap, st->max_k)) {
        set_last_error("Vulkan streaming peak-scan sort tail recording failed");
        return TLS_VK_ERR_RUNTIME;
    }
    if (!vk_batch_submit_and_wait(&slot->batch)) {
        set_last_error("Vulkan streaming peak-scan submission failed");
        return TLS_VK_ERR_RUNTIME;
    }

    const uint32_t* raw_out = nullptr;
    uint32_t n_out = 0u;
    int ovf = 0;
    if (!vk_peakscan_finish_fused(ctx, &slot->batch, &slot->peak_scratch, &st->sc, st->max_cap, st->max_k, &raw_out, &n_out, &ovf)) {
        set_last_error("Vulkan streaming peak-scan finish failed");
        return TLS_VK_ERR_RUNTIME;
    }
    if (ovf) st->overflow = 1;
    if (!st->overflow && raw_out && n_out > 0u) {
        streaming_peaks_merge(st, raw_out, n_out, f0, df, req);
    }
    st->bins_since_flush = 0u;

    if (!is_last) {
        if (!vk_batch_begin(&slot->batch)) {
            set_last_error("Vulkan streaming peak-scan next batch begin failed");
            return TLS_VK_ERR_RUNTIME;
        }
        vk_peakscan_record_reset(&slot->batch, &slot->peak_scratch);
    } else {
        if (req->out_overflow) *req->out_overflow = st->overflow;
        if (req->out_npeaks) *req->out_npeaks = st->overflow ? 0 : st->n_merged;
    }
    return TLS_VK_OK;
}

static int execute_fastchi2_common(VkPrecKind prec, const double* t, const float* y_f, const double* y_d, const float* dy_f, const double* dy_d, int M,
                                   double f0, double df, int Nf, int degree, int backend, int normalization, int device_id, void* power_out, void* cond_out,
                                   const VkPeakScanReq* ps_req) {
    clear_last_error();
    const void* y_any = y_d ? (const void*)y_d : (const void*)y_f;
    const void* dy_any = dy_d ? (const void*)dy_d : (const void*)dy_f;
    const void* out_check = ps_req ? (ps_req->eval_peaks_out ? (const void*)ps_req->eval_peaks_out : (const void*)ps_req->peaks_out) : power_out;
    int st = validate_common_args(t, y_any, dy_any, out_check, M, f0, df, Nf, degree);
    if (st != TLS_VK_OK) return st;

    VkPswfMode mode = VK_PSWF43;
    if ((st = parse_backend(backend, &mode)) != TLS_VK_OK) return st;
    if (normalization < 0 || normalization > 3) {
        set_last_error("Invalid FastChi2 normalization");
        return TLS_VK_ERR_ARGUMENT;
    }
    VkNormKind norm = (VkNormKind)normalization;

    /* Validate device ID & native precision support BEFORE initializing plans */
    const VkDeviceDescriptor* devs = nullptr;
    size_t ndevs = vk_enumerate_devices(&devs);
    if (device_id < 0 || (size_t)device_id >= ndevs) {
        char buf[128];
        snprintf(buf, sizeof(buf), "Invalid Vulkan device ID %d (available devices: %zu)", device_id, ndevs);
        set_last_error(buf);
        return TLS_VK_ERR_DEVICE;
    }
    char perr[256] = {0};
    int pv = vk_validate_device_precision(&devs[device_id], prec, false, perr, sizeof(perr));
    if (pv != 0) {
        set_last_error(perr);
        return pv;
    }

    VkDeviceRuntime* rt = get_device_runtime(device_id);
    if (!rt) return TLS_VK_ERR_DEVICE;

    const VkDeviceFftConfig* dev_cfg = vk_ctx_config(rt->ctx);
    double fp64_ratio = (prec == VK_PREC_DOUBLE) ? rt_query_fp64_ratio(rt) : 0.0;
    bool use_fp64_precomp = rt_query_precomp_fp64(rt, prec);

    bool has_cond = (cond_out != nullptr);
    VkGpuPlanChoice choice = vk_choose_gpu_periodogram_plan_ex(Nf, M, degree, false, has_cond, mode, prec, dev_cfg, rt->num_slots, fp64_ratio, f0, df);
    if (!choice.fits_budget) {
        char buf[256];
        snprintf(buf, sizeof(buf),
                 "Lightcurve exceeds per-stream Vulkan device memory budget (required %.2f MiB > budget %.2f MiB; "
                 "75%% of device memory / %d streams)",
                 (double)choice.required_min_bytes / (1024.0 * 1024.0), (double)choice.slot_budget_bytes / (1024.0 * 1024.0), rt->num_slots);
        set_last_error(buf);
        return TLS_VK_ERR_ALLOC;
    }

    VkHostTlsBufs* tls_host = get_host_tls_bufs();
    if (!tls_host) {
        set_last_error("Host TLS buffer allocation failed");
        return TLS_VK_ERR_ALLOC;
    }
    VkHostFastChi2Data* fc2_host = &tls_host->fc2;

    /* Lock-free CPU preprocessing on calling thread */
    st = vk_preprocess_fastchi2(prec, use_fp64_precomp, t, y_f, y_d, dy_f, dy_d, M, degree, choice.nfft, fc2_host);
    if (st != TLS_VK_OK) {
        set_preprocess_error(st);
        return st;
    }

    int slot_idx = rt_acquire_slot(rt);
    VkStreamSlot* slot = &rt->slots[slot_idx];
    int ret = TLS_VK_OK;

    const bool is_half = (prec == VK_PREC_HALF);
    const size_t xbytes = (size_t)M * 8u;
    const size_t sbytes = vk_scalar_bytes_for(prec);
    const size_t cbytes = vk_complex_bytes_for(prec);
    const size_t obytes = vk_dev_out_bytes_for(prec);
    const size_t wbytes = (size_t)M * sbytes;
    const size_t off_w = (xbytes + 63u) & ~(size_t)63u;
    const size_t off_yw = off_w + ((wbytes + 63u) & ~(size_t)63u);
    const size_t in_bytes = off_yw + wbytes;
    const size_t src_bytes = choice.use_flat ? (2u * (size_t)M * cbytes) : (2u * (size_t)choice.B_chunk * (size_t)M * cbytes);
    const size_t chunk_bins_max = (size_t)choice.B_chunk * (size_t)choice.nout;
    const size_t trig_bytes =
        choice.use_flat ? (((size_t)choice.flat_nout_w + (size_t)choice.flat_nout_y) * cbytes) : ((size_t)(3 * degree) * chunk_bins_max * cbytes);
    const bool use_streaming = (ps_req != nullptr && ps_req->eval_cfg == nullptr && !choice.use_flat && choice.B_total > choice.B_chunk &&
                                vk_env_int_or("IHSNPEAKS_GPU_STREAMING_PEAKS", 1) != 0);
    const size_t out_bytes = use_streaming ? ((chunk_bins_max + (size_t)VK_STREAM_POW_PAD_FLOATS) * obytes) : ((size_t)Nf * obytes);
    const size_t cond_bytes = has_cond ? ((size_t)Nf * obytes) : 0u;
    const size_t chunk_items_max = choice.use_flat ? (size_t)Nf : (is_half ? (chunk_bins_max >> 1) : chunk_bins_max);
    const size_t chunk_items_pad = (chunk_items_max + 63u) & ~(size_t)63u;
    const size_t scr_bytes =
        vk_fastchi2_needs_scratch(dev_cfg, prec, degree) ? (2u * (size_t)(2 * degree - 1) * chunk_items_pad * vk_solve_real_bytes_for(prec)) : 0u;
    const size_t max_alloc = vk_device_safe_max_alloc_bytes(dev_cfg);
    const size_t cap_limit = (rt->slot_mem_budget < max_alloc) ? rt->slot_mem_budget : max_alloc;

    if (!slot_ensure_workspace_slabs(rt, slot, in_bytes, src_bytes, trig_bytes, 0u, scr_bytes, out_bytes, cond_bytes, cap_limit)) {
        set_last_error("Vulkan buffer workspace allocation failed");
        ret = TLS_VK_ERR_ALLOC;
        goto cleanup;
    }

    VkNufft1Plan* plan = nullptr;
    VkNufft1Plan* plan_y = nullptr;
    if (choice.use_flat) {
        size_t bs_w = (choice.flat_N_w == choice.flat_N_y) ? 2u : 1u;
        size_t idx_w = SIZE_MAX, idx_y = SIZE_MAX;
        for (int attempt = 0; attempt < 2; ++attempt) {
            idx_w = slot_get_or_create_plan_idx(slot, &rt->plan_create_mtx, rt->slot_mem_budget, prec, M, choice.flat_N_w, choice.w, bs_w, bs_w, mode, false,
                                                use_fp64_precomp);
            if (idx_w != SIZE_MAX) {
                if (choice.flat_N_y != choice.flat_N_w) {
                    (void)slot_get_or_create_plan_idx(slot, &rt->plan_create_mtx, rt->slot_mem_budget, prec, M, choice.flat_N_y, choice.w, 1u, 1u, mode, false,
                                                      use_fp64_precomp);
                    /* Re-locate both by index in case s->plans reallocated or evicted earlier entries */
                    idx_w = slot_find_plan_idx(slot, prec, choice.flat_N_w, bs_w, mode, false, use_fp64_precomp);
                    idx_y = slot_find_plan_idx(slot, prec, choice.flat_N_y, 1u, mode, false, use_fp64_precomp);
                } else {
                    idx_y = idx_w;
                }
            }
            if (idx_w != SIZE_MAX && idx_y != SIZE_MAX && vk_nufft1_ensure_point_capacity(&slot->plans[idx_w].plan, M) &&
                (idx_y == idx_w || vk_nufft1_ensure_point_capacity(&slot->plans[idx_y].plan, M))) {
                plan = &slot->plans[idx_w].plan;
                plan_y = &slot->plans[idx_y].plan;
                break;
            }
            if (attempt == 0) rt_evict_idle_slots(rt, slot);
        }
        if (!plan || !plan_y) {
            set_last_error("Failed to create or resize Vulkan flat NuFFT-1 plans");
            ret = TLS_VK_ERR_ALLOC;
            goto cleanup;
        }
    } else {
        plan = slot_get_or_create_plan(slot, &rt->plan_create_mtx, rt->slot_mem_budget, prec, M, choice.N_block, choice.w, choice.plan_max_bs, mode, false,
                                       use_fp64_precomp);
        if (!plan || !vk_nufft1_ensure_point_capacity(plan, M)) {
            rt_evict_idle_slots(rt, slot);
            plan = slot_get_or_create_plan(slot, &rt->plan_create_mtx, rt->slot_mem_budget, prec, M, choice.N_block, choice.w, choice.plan_max_bs, mode, false,
                                           use_fp64_precomp);
            if (!plan || !vk_nufft1_ensure_point_capacity(plan, M)) {
                set_last_error("Failed to create or resize Vulkan NuFFT-1 plan");
                ret = TLS_VK_ERR_ALLOC;
                goto cleanup;
            }
        }
    }

    const bool uma_up = (slot->d_in.kind == VK_MEM_UMA_UPLOAD);
    const bool uma_dn = (slot->d_power.kind == VK_MEM_UMA_READBACK);

    /* Pack (x, w, yw) directly into UMA d_in (zero-copy) or mapped upload slab -> single H2D copy */
    uint8_t* h_in_ptr = (uint8_t*)(uma_up ? slot->d_in.buf.mapped : slot->h_in.buf.mapped);
    memcpy(h_in_ptr, fc2_host->x, xbytes);
    memcpy(h_in_ptr + off_w, fc2_host->w, wbytes);
    memcpy(h_in_ptr + off_yw, fc2_host->yw, wbytes);

    VkBufferSlice d_in_s = vk_buf_slice(&slot->d_in.buf, 0, in_bytes);
    VkBufferSlice d_x_s = vk_buf_slice(&slot->d_in.buf, 0, xbytes);
    VkBufferSlice d_src_s = vk_buf_slice(&slot->d_src.buf, 0, VK_WHOLE_SIZE);
    VkBufferSlice d_trig_s = vk_buf_slice(&slot->d_trig.buf, 0, VK_WHOLE_SIZE);
    VkBufferSlice d_pow_s = vk_buf_slice(&slot->d_power.buf, 0, VK_WHOLE_SIZE);
    VkBufferSlice d_cnd_s = has_cond ? vk_buf_slice(&slot->d_cond.buf, 0, VK_WHOLE_SIZE) : (VkBufferSlice){0};
    VkBufferSlice d_scr_s = (scr_bytes > 0u) ? vk_buf_slice(&slot->d_a_scratch.buf, 0, VK_WHOLE_SIZE) : (VkBufferSlice){0};

    uint32_t w_off_elems = (uint32_t)(off_w / sbytes);
    uint32_t yw_off_elems = (uint32_t)(off_yw / sbytes);

    /* Single-pass FFTs already fuse row_scale*deconv into the FFT epilogue; use RAW_DECONV
     * for FP16 only on multi-stage global FFTs where it avoids a separate deconv pass. */
    const bool fp16_raw = is_half && !choice.use_flat && plan && (plan->fft_plan.exec_mode == VK_PLAN_MULTISTAGE_GLOBAL) &&
                          (vk_env_int_or("IHSNPEAKS_FP16_RAW_DECONV", 1) != 0);
    const bool use_raw_deconv = (!is_half) || fp16_raw;
    VkNufftOutOrder nufft_order = use_raw_deconv ? VK_NUFFT_ORDER_SLOT_BIT_REVERSED_RAW : VK_NUFFT_ORDER_SLOT_BIT_REVERSED;
    size_t subgrid_wg = vk_device_default_padded_wg(dev_cfg, 256u);
    size_t solve_wg = vk_device_default_padded_wg(dev_cfg, 128u);
    double block_df = (double)choice.nout * df;
    bool df_vk = plan->fft_plan.df_use_veltkamp;

    /* Single batched command submission across all super-chunks (zero inter-chunk CPU stalls;
     * vk_batch_dispatch auto-flushes only if ds_cap is exceeded). */
    VkStreamingPeakState stream_st = {0};
    if (use_streaming) {
        ret = streaming_peaks_init(&stream_st, rt->ctx, slot, dev_cfg, Nf, ps_req);
        if (ret != TLS_VK_OK) goto cleanup;
    }

    if (!vk_batch_begin(&slot->batch)) {
        ret = TLS_VK_ERR_RUNTIME;
        goto cleanup;
    }
    if (use_streaming) {
        vk_peakscan_record_reset(&slot->batch, &slot->peak_scratch);
    }
    if (!uma_up) {
        vk_batch_copy(&slot->batch, vk_buf_slice(&slot->h_in.buf, 0, in_bytes), d_in_s, in_bytes);
        vk_batch_barrier_t2c(&slot->batch);
    }
    if (choice.use_flat) {
        if (!vk_nufft1_record_set_output_scale(plan, &slot->batch, 1.0)) {
            ret = TLS_VK_ERR_RUNTIME;
            goto cleanup;
        }
        if (plan_y != plan) {
            double y_scale = (double)plan_y->nfft / (double)plan->nfft;
            if (!vk_nufft1_record_set_output_scale(plan_y, &slot->batch, y_scale)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
        }
        if (!vk_record_build_subgrid_sources(rt->ctx, &slot->batch, prec, df_vk, use_fp64_precomp, d_in_s, 0u, d_in_s, w_off_elems, d_in_s, yw_off_elems, true,
                                             d_src_s, M, 0, 1, 0.0, 0.0, subgrid_wg)) {
            ret = TLS_VK_ERR_RUNTIME;
            goto cleanup;
        }
        if (!vk_nufft1_record_set_points(plan, &slot->batch, d_x_s, M, df, 1)) {
            ret = TLS_VK_ERR_RUNTIME;
            goto cleanup;
        }
        if (plan_y == plan) {
            if (!vk_nufft1_record_execute(plan, &slot->batch, d_src_s, 0u, d_trig_s, 0u, 2u, VK_NUFFT_ORDER_NATURAL)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
        } else {
            if (!vk_nufft1_record_execute(plan, &slot->batch, d_src_s, 0u, d_trig_s, 0u, 1u, VK_NUFFT_ORDER_NATURAL)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
            vk_batch_barrier_c2c(&slot->batch);
            if (!vk_nufft1_record_set_points(plan_y, &slot->batch, d_x_s, M, df, 1)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
            if (!vk_nufft1_record_execute(plan_y, &slot->batch, d_src_s, (uint32_t)M, d_trig_s, (uint32_t)choice.flat_nout_w, 1u, VK_NUFFT_ORDER_NATURAL)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
        }
        vk_batch_barrier_c2c(&slot->batch);

        VkFastChi2SolveParams sp = {
            degree,   M,    Nf,   choice.nfft,      plan->log_nfft,    choice.flat_nout_w, choice.flat_m0,    0,
            1,        mode, norm, fc2_host->ws_fft, fc2_host->yws_fft, fc2_host->chi2_ref, fc2_host->b_param, fc2_host->cyb,
            solve_wg, true,
        };
        if (!vk_record_fastchi2_solve(rt->ctx, &slot->batch, prec, df_vk, d_trig_s, (VkBufferSlice){0}, (VkBufferSlice){0}, d_scr_s, d_pow_s, d_cnd_s, has_cond,
                                      false, &sp)) {
            ret = TLS_VK_ERR_RUNTIME;
            goto cleanup;
        }
    } else {
        double target_scale = is_half ? fc2_host->row_scale : 1.0;
        if (!vk_nufft1_record_set_output_scale(plan, &slot->batch, target_scale)) {
            ret = TLS_VK_ERR_RUNTIME;
            goto cleanup;
        }

        VkBufferSlice d_phi = use_raw_deconv ? vk_nufft1_get_slot_phi_hat(plan, &slot->batch) : (VkBufferSlice){0};
        VkBufferSlice d_dec = use_raw_deconv ? vk_nufft1_get_slot_deconv(plan, &slot->batch) : (VkBufferSlice){0};
        if (use_raw_deconv && (!vk_slice_valid(d_phi) || !vk_slice_valid(d_dec))) {
            ret = TLS_VK_ERR_ALLOC;
            goto cleanup;
        }

        for (int b_start = 0; b_start < choice.B_total; b_start += choice.B_chunk) {
            if (b_start > 0) vk_batch_barrier_c2c(&slot->batch);
            int b_cnt = (choice.B_total - b_start < choice.B_chunk) ? (choice.B_total - b_start) : choice.B_chunk;
            size_t chunk_bins = (size_t)b_cnt * (size_t)choice.nout;

            for (int harm = 1; harm <= 2 * degree; ++harm) {
                if (harm > 1) vk_batch_barrier_c2c(&slot->batch);
                bool need_yw = (harm <= degree);
                double qf0 = (double)harm * f0;
                double qbdf = (double)harm * block_df;
                /* build_subgrid_sources writes only d_src and reads only d_in (disjoint from
                 * set_points buffers), so placing it before set_points overlaps both on the GPU
                 * and uses set_points' trailing c2c barrier for both! */
                if (!vk_record_build_subgrid_sources(rt->ctx, &slot->batch, prec, df_vk, use_fp64_precomp, d_in_s, 0u, d_in_s, w_off_elems, d_in_s,
                                                     yw_off_elems, need_yw, d_src_s, M, b_start, b_cnt, qf0, qbdf, subgrid_wg)) {
                    ret = TLS_VK_ERR_RUNTIME;
                    goto cleanup;
                }
                if (!vk_nufft1_record_set_points(plan, &slot->batch, d_x_s, M, df, harm)) {
                    ret = TLS_VK_ERR_RUNTIME;
                    goto cleanup;
                }
                size_t row_idx = need_yw ? (size_t)(2 * (harm - 1)) : (size_t)(degree + harm - 1);
                size_t bs = (size_t)(need_yw ? (2 * b_cnt) : b_cnt);
                if (!vk_nufft1_record_execute(plan, &slot->batch, d_src_s, 0u, d_trig_s, (uint32_t)(row_idx * chunk_bins), bs, nufft_order)) {
                    ret = TLS_VK_ERR_RUNTIME;
                    goto cleanup;
                }
            }
            vk_batch_barrier_c2c(&slot->batch);

            int chunk_start = b_start * choice.nout;
            int chunk_valid = Nf - chunk_start;
            if (chunk_valid > (int)chunk_bins) chunk_valid = (int)chunk_bins;
            VkBufferSlice solve_pow =
                use_streaming ? vk_buf_slice(&slot->d_power.buf, (VkDeviceSize)VK_STREAM_POW_PAD_FLOATS * sizeof(float), (size_t)chunk_valid * obytes) : d_pow_s;

            VkFastChi2SolveParams sp = {
                degree,
                M,
                use_streaming ? chunk_valid : Nf,
                choice.nfft,
                plan->log_nfft,
                choice.nout,
                plan->output_shift,
                use_streaming ? 0 : b_start,
                b_cnt,
                mode,
                norm,
                fc2_host->ws_fft,
                fc2_host->yws_fft,
                fc2_host->chi2_ref,
                fc2_host->b_param,
                fc2_host->cyb,
                solve_wg,
                false,
            };
            if (!vk_record_fastchi2_solve(rt->ctx, &slot->batch, prec, df_vk, d_trig_s, d_phi, d_dec, d_scr_s, solve_pow, d_cnd_s, has_cond, use_raw_deconv,
                                          &sp)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
            if (use_streaming) {
                bool is_last = (b_start + choice.B_chunk >= choice.B_total);
                ret = streaming_peaks_on_chunk(&stream_st, rt->ctx, slot, chunk_start, chunk_valid, is_last, f0, df, ps_req);
                if (ret != TLS_VK_OK) goto cleanup;
            }
        }
    }

    if (use_streaming) {
        goto cleanup;
    }
    if (ps_req && ps_req->eval_cfg) {
        ret = run_gpu_nufft_eval_tail(rt, slot, dev_cfg, prec, vk_buf_slice(&slot->d_power.buf, 0, out_bytes), out_bytes, M, Nf, f0, df, ps_req);
        goto cleanup;
    }
    if (ps_req) {
        ret = run_gpu_peakscan_tail(rt->ctx, slot, dev_cfg, vk_buf_slice(&slot->d_power.buf, 0, out_bytes), Nf, f0, df, ps_req);
        goto cleanup;
    }

    if (!uma_dn) {
        vk_batch_barrier_c2t(&slot->batch);
        vk_batch_copy(&slot->batch, vk_buf_slice(&slot->d_power.buf, 0, out_bytes), vk_buf_slice(&slot->h_power.buf, 0, out_bytes), out_bytes);
        if (has_cond) {
            vk_batch_copy(&slot->batch, vk_buf_slice(&slot->d_cond.buf, 0, cond_bytes), vk_buf_slice(&slot->h_cond.buf, 0, cond_bytes), cond_bytes);
        }
    }
    if (!vk_batch_submit_and_wait(&slot->batch)) {
        set_last_error("Vulkan command submission failed during FastChi2 execution");
        ret = TLS_VK_ERR_RUNTIME;
        goto cleanup;
    }

    copy_dev_out_to_host(prec, uma_dn ? slot->d_power.buf.mapped : slot->h_power.buf.mapped, power_out, Nf);
    if (has_cond) {
        copy_dev_out_to_host(prec, uma_dn ? slot->d_cond.buf.mapped : slot->h_cond.buf.mapped, cond_out, Nf);
    }

cleanup:
    rt_release_slot(rt, slot_idx);
    return ret;
}

/* ============================================================================
 * Core IHS Execution (All 4 Precisions)
 * ============================================================================ */

static int execute_ihs_common(VkPrecKind prec, const double* t, const float* y_f, const double* y_d, const float* dy_f, const double* dy_d, int M, double f0,
                              double df, int Nf, int degree, int backend, int normalization, int device_id, void* power_out, const VkPeakScanReq* ps_req) {
    clear_last_error();
    const void* y_any = y_d ? (const void*)y_d : (const void*)y_f;
    const void* dy_any = dy_d ? (const void*)dy_d : (const void*)dy_f;
    const void* out_check = ps_req ? (ps_req->eval_peaks_out ? (const void*)ps_req->eval_peaks_out : (const void*)ps_req->peaks_out) : power_out;
    int st = validate_common_args(t, y_any, dy_any, out_check, M, f0, df, Nf, degree);
    if (st != TLS_VK_OK) return st;

    VkPswfMode mode = VK_PSWF43;
    if ((st = parse_backend(backend, &mode)) != TLS_VK_OK) return st;
    if (normalization != 0 && normalization != 2 && normalization != 4 && normalization != 5 && normalization != 6) {
        set_last_error("Invalid IHS normalization");
        return TLS_VK_ERR_ARGUMENT;
    }
    VkNormKind norm = (VkNormKind)normalization;

    const VkDeviceDescriptor* devs = nullptr;
    size_t ndevs = vk_enumerate_devices(&devs);
    if (device_id < 0 || (size_t)device_id >= ndevs) {
        char buf[128];
        snprintf(buf, sizeof(buf), "Invalid Vulkan device ID %d (available devices: %zu)", device_id, ndevs);
        set_last_error(buf);
        return TLS_VK_ERR_DEVICE;
    }
    char perr[256] = {0};
    int pv = vk_validate_device_precision(&devs[device_id], prec, true, perr, sizeof(perr));
    if (pv != 0) {
        set_last_error(perr);
        return pv;
    }

    VkDeviceRuntime* rt = get_device_runtime(device_id);
    if (!rt) return TLS_VK_ERR_DEVICE;

    const VkDeviceFftConfig* dev_cfg = vk_ctx_config(rt->ctx);
    double fp64_ratio = (prec == VK_PREC_DOUBLE) ? rt_query_fp64_ratio(rt) : 0.0;
    bool use_fp64_precomp = rt_query_precomp_fp64(rt, prec);

    VkGpuPlanChoice choice = vk_choose_gpu_periodogram_plan(Nf, M, degree, true, false, mode, prec, dev_cfg, rt->num_slots, fp64_ratio);
    if (!choice.fits_budget) {
        char buf[256];
        snprintf(buf, sizeof(buf),
                 "Lightcurve exceeds per-stream Vulkan device memory budget (required %.2f MiB > budget %.2f MiB; "
                 "75%% of device memory / %d streams)",
                 (double)choice.required_min_bytes / (1024.0 * 1024.0), (double)choice.slot_budget_bytes / (1024.0 * 1024.0), rt->num_slots);
        set_last_error(buf);
        return TLS_VK_ERR_ALLOC;
    }

    VkHostTlsBufs* tls_host = get_host_tls_bufs();
    if (!tls_host) {
        set_last_error("Host TLS buffer allocation failed");
        return TLS_VK_ERR_ALLOC;
    }
    VkHostIhsData* ihs_host = &tls_host->ihs;

    st = vk_preprocess_ihs(prec, use_fp64_precomp, t, y_f, y_d, dy_f, dy_d, M, choice.nfft, ihs_host);
    if (st != TLS_VK_OK) {
        set_preprocess_error(st);
        return st;
    }

    int slot_idx = rt_acquire_slot(rt);
    VkStreamSlot* slot = &rt->slots[slot_idx];
    int ret = TLS_VK_OK;

    const bool is_half = (prec == VK_PREC_HALF);
    const size_t xbytes = (size_t)M * 8u;
    const size_t sbytes = vk_scalar_bytes_for(prec);
    const size_t cbytes = vk_complex_bytes_for(prec);
    const size_t obytes = vk_dev_out_bytes_for(prec);
    const size_t wbytes = (size_t)M * sbytes;
    const size_t off_wy = (xbytes + 63u) & ~(size_t)63u;
    const size_t in_bytes = off_wy + wbytes;
    const size_t src_bytes = (size_t)choice.B_chunk * (size_t)M * cbytes;
    const size_t chunk_bins_max = (size_t)choice.B_chunk * (size_t)choice.nout;
    const size_t z_bytes = chunk_bins_max * cbytes;
    const size_t acc_bytes = (degree > 1) ? (chunk_bins_max * obytes) : 0u;
    const bool use_streaming =
        (ps_req != nullptr && ps_req->eval_cfg == nullptr && choice.B_total > choice.B_chunk && vk_env_int_or("IHSNPEAKS_GPU_STREAMING_PEAKS", 1) != 0);
    const size_t out_bytes = use_streaming ? ((chunk_bins_max + (size_t)VK_STREAM_POW_PAD_FLOATS) * obytes) : ((size_t)Nf * obytes);
    const size_t max_alloc = vk_device_safe_max_alloc_bytes(dev_cfg);
    const size_t cap_limit = (rt->slot_mem_budget < max_alloc) ? rt->slot_mem_budget : max_alloc;

    if (!slot_ensure_workspace_slabs(rt, slot, in_bytes, src_bytes, z_bytes, acc_bytes, 0u, out_bytes, 0u, cap_limit)) {
        set_last_error("Vulkan buffer workspace allocation failed");
        ret = TLS_VK_ERR_ALLOC;
        goto cleanup;
    }

    VkNufft1Plan* plan = slot_get_or_create_plan(slot, &rt->plan_create_mtx, rt->slot_mem_budget, prec, M, choice.N_block, choice.w, choice.plan_max_bs, mode,
                                                 is_half, use_fp64_precomp);
    if (!plan || !vk_nufft1_ensure_point_capacity(plan, M)) {
        rt_evict_idle_slots(rt, slot);
        plan = slot_get_or_create_plan(slot, &rt->plan_create_mtx, rt->slot_mem_budget, prec, M, choice.N_block, choice.w, choice.plan_max_bs, mode, is_half,
                                       use_fp64_precomp);
        if (!plan || !vk_nufft1_ensure_point_capacity(plan, M)) {
            set_last_error("Failed to create or resize Vulkan NuFFT-1 plan");
            ret = TLS_VK_ERR_ALLOC;
            goto cleanup;
        }
    }

    const bool uma_up = (slot->d_in.kind == VK_MEM_UMA_UPLOAD);
    const bool uma_dn = (slot->d_power.kind == VK_MEM_UMA_READBACK);

    uint8_t* h_in_ptr = (uint8_t*)(uma_up ? slot->d_in.buf.mapped : slot->h_in.buf.mapped);
    memcpy(h_in_ptr, ihs_host->x, xbytes);
    memcpy(h_in_ptr + off_wy, ihs_host->wy, wbytes);

    VkBufferSlice d_in_s = vk_buf_slice(&slot->d_in.buf, 0, in_bytes);
    VkBufferSlice d_x_s = vk_buf_slice(&slot->d_in.buf, 0, xbytes);
    VkBufferSlice d_src_s = vk_buf_slice(&slot->d_src.buf, 0, VK_WHOLE_SIZE);
    VkBufferSlice d_z_s = vk_buf_slice(&slot->d_trig.buf, 0, VK_WHOLE_SIZE);
    VkBufferSlice d_acc_s = (acc_bytes > 0u) ? vk_buf_slice(&slot->d_ihs_acc.buf, 0, VK_WHOLE_SIZE) : (VkBufferSlice){0};
    VkBufferSlice d_pow_s = vk_buf_slice(&slot->d_power.buf, 0, VK_WHOLE_SIZE);

    uint32_t wy_off_elems = (uint32_t)(off_wy / sbytes);
    size_t subgrid_wg = vk_device_default_padded_wg(dev_cfg, 256u);
    size_t solve_wg = vk_device_default_padded_wg(dev_cfg, 128u);
    double block_df = (double)choice.nout * df;
    bool df_vk = plan->fft_plan.df_use_veltkamp;

    VkStreamingPeakState stream_st = {0};
    if (use_streaming) {
        ret = streaming_peaks_init(&stream_st, rt->ctx, slot, dev_cfg, Nf, ps_req);
        if (ret != TLS_VK_OK) goto cleanup;
    }

    if (!vk_batch_begin(&slot->batch)) {
        ret = TLS_VK_ERR_RUNTIME;
        goto cleanup;
    }
    if (use_streaming) {
        vk_peakscan_record_reset(&slot->batch, &slot->peak_scratch);
    }
    if (!uma_up) {
        vk_batch_copy(&slot->batch, vk_buf_slice(&slot->h_in.buf, 0, in_bytes), d_in_s, in_bytes);
        vk_batch_barrier_t2c(&slot->batch);
    }
    if (!vk_nufft1_record_set_output_scale(plan, &slot->batch, 1.0)) {
        ret = TLS_VK_ERR_RUNTIME;
        goto cleanup;
    }
    if (degree == 1) {
        if (!vk_nufft1_record_set_points(plan, &slot->batch, d_x_s, M, df, 1)) {
            ret = TLS_VK_ERR_RUNTIME;
            goto cleanup;
        }
    }

    VkBufferSlice d_dec = is_half ? vk_nufft1_get_slot_deconv_f32(plan, &slot->batch) : vk_nufft1_get_slot_deconv(plan, &slot->batch);
    if (!vk_slice_valid(d_dec)) {
        ret = TLS_VK_ERR_ALLOC;
        goto cleanup;
    }

    for (int b_start = 0; b_start < choice.B_total; b_start += choice.B_chunk) {
        if (b_start > 0) vk_batch_barrier_c2c(&slot->batch);
        int b_cnt = (choice.B_total - b_start < choice.B_chunk) ? (choice.B_total - b_start) : choice.B_chunk;
        int chunk_start = b_start * choice.nout;
        int chunk_bins_cur = b_cnt * choice.nout;
        int chunk_valid = Nf - chunk_start;
        if (chunk_valid > chunk_bins_cur) chunk_valid = chunk_bins_cur;
        VkBufferSlice solve_pow =
            use_streaming ? vk_buf_slice(&slot->d_power.buf, (VkDeviceSize)VK_STREAM_POW_PAD_FLOATS * sizeof(float), (size_t)chunk_valid * obytes) : d_pow_s;

        VkIhsSolveParams sp = {
            degree,
            use_streaming ? chunk_valid : Nf,
            choice.nfft,
            plan->log_nfft,
            choice.nout,
            plan->output_shift,
            use_streaming ? 0 : b_start,
            b_cnt,
            mode,
            norm,
            ihs_host->standard_scale,
            ihs_host->nll_scale,
            ihs_host->norm_neff,
            solve_wg,
        };

        if (degree == 1) {
            if (!vk_record_build_subgrid_sources(rt->ctx, &slot->batch, prec, df_vk, use_fp64_precomp, d_in_s, 0u, d_in_s, wy_off_elems, (VkBufferSlice){0}, 0u,
                                                 false, d_src_s, M, b_start, b_cnt, f0, block_df, subgrid_wg)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
            vk_batch_barrier_c2c(&slot->batch);
            if (!vk_nufft1_record_execute(plan, &slot->batch, d_src_s, 0u, d_z_s, 0u, (size_t)b_cnt, VK_NUFFT_ORDER_SLOT_BIT_REVERSED_RAW)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
            vk_batch_barrier_c2c(&slot->batch);
            if (!vk_record_ihs_single(rt->ctx, &slot->batch, prec, df_vk, d_z_s, d_dec, solve_pow, &sp)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
        } else {
            bool nll_multi = (norm == VK_NORM_NLL || norm == VK_NORM_IHS_WILKIE_RAW);
            for (int harm = 1; harm <= degree; ++harm) {
                if (harm > 1) vk_batch_barrier_c2c(&slot->batch);
                double qf0 = (double)harm * f0;
                double qbdf = (double)harm * block_df;
                if (!vk_record_build_subgrid_sources(rt->ctx, &slot->batch, prec, df_vk, use_fp64_precomp, d_in_s, 0u, d_in_s, wy_off_elems, (VkBufferSlice){0},
                                                     0u, false, d_src_s, M, b_start, b_cnt, qf0, qbdf, subgrid_wg)) {
                    ret = TLS_VK_ERR_RUNTIME;
                    goto cleanup;
                }
                if (!vk_nufft1_record_set_points(plan, &slot->batch, d_x_s, M, df, harm)) {
                    ret = TLS_VK_ERR_RUNTIME;
                    goto cleanup;
                }
                if (!vk_nufft1_record_execute(plan, &slot->batch, d_src_s, 0u, d_z_s, 0u, (size_t)b_cnt, VK_NUFFT_ORDER_SLOT_BIT_REVERSED_RAW)) {
                    ret = TLS_VK_ERR_RUNTIME;
                    goto cleanup;
                }
                vk_batch_barrier_c2c(&slot->batch);
                if (!vk_record_ihs_accum(rt->ctx, &slot->batch, prec, df_vk, d_z_s, nll_multi ? d_dec : (VkBufferSlice){0}, d_acc_s, harm == 1, &sp)) {
                    ret = TLS_VK_ERR_RUNTIME;
                    goto cleanup;
                }
            }
            vk_batch_barrier_c2c(&slot->batch);
            if (!vk_record_ihs_finalize(rt->ctx, &slot->batch, prec, df_vk, d_acc_s, nll_multi ? (VkBufferSlice){0} : d_dec, solve_pow, &sp)) {
                ret = TLS_VK_ERR_RUNTIME;
                goto cleanup;
            }
        }
        if (use_streaming) {
            bool is_last = (b_start + choice.B_chunk >= choice.B_total);
            ret = streaming_peaks_on_chunk(&stream_st, rt->ctx, slot, chunk_start, chunk_valid, is_last, f0, df, ps_req);
            if (ret != TLS_VK_OK) goto cleanup;
        }
    }

    if (use_streaming) {
        goto cleanup;
    }
    if (ps_req && ps_req->eval_cfg) {
        ret = run_gpu_nufft_eval_tail(rt, slot, dev_cfg, prec, vk_buf_slice(&slot->d_power.buf, 0, out_bytes), out_bytes, M, Nf, f0, df, ps_req);
        goto cleanup;
    }
    if (ps_req) {
        ret = run_gpu_peakscan_tail(rt->ctx, slot, dev_cfg, vk_buf_slice(&slot->d_power.buf, 0, out_bytes), Nf, f0, df, ps_req);
        goto cleanup;
    }

    if (!uma_dn) {
        vk_batch_barrier_c2t(&slot->batch);
        vk_batch_copy(&slot->batch, vk_buf_slice(&slot->d_power.buf, 0, out_bytes), vk_buf_slice(&slot->h_power.buf, 0, out_bytes), out_bytes);
    }
    if (!vk_batch_submit_and_wait(&slot->batch)) {
        set_last_error("Vulkan command submission failed during IHS execution");
        ret = TLS_VK_ERR_RUNTIME;
        goto cleanup;
    }

    copy_dev_out_to_host(prec, uma_dn ? slot->d_power.buf.mapped : slot->h_power.buf.mapped, power_out, Nf);

cleanup:
    rt_release_slot(rt, slot_idx);
    return ret;
}

/* ============================================================================
 * Public Engine Entrypoints
 * ============================================================================ */

int vk_engine_device_count(void) {
    const VkDeviceDescriptor* devs = nullptr;
    return (int)vk_enumerate_devices(&devs);
}

int vk_engine_device_info(int device_id, VkCDeviceInfo* out) {
    if (!out) return TLS_VK_ERR_ARGUMENT;
    const VkDeviceDescriptor* devs = nullptr;
    size_t ndevs = vk_enumerate_devices(&devs);
    if (device_id < 0 || (size_t)device_id >= ndevs) return TLS_VK_ERR_DEVICE;
    const VkDeviceDescriptor* d = &devs[device_id];
    memset(out, 0, sizeof(*out));
    out->id = d->id;
    snprintf(out->name, sizeof(out->name), "%.255s", d->name);
    snprintf(out->backend, sizeof(out->backend), "%.31s", d->backend);
    snprintf(out->device_type, sizeof(out->device_type), "%.31s", d->device_type);
    out->max_compute_units = (uint64_t)d->max_compute_units;
    out->global_mem_size = (uint64_t)d->global_mem_size;
    out->is_gpu = d->is_gpu ? 1 : 0;
    out->has_fp64 = d->has_fp64 ? 1 : 0;
    out->has_fp16 = d->has_fp16 ? 1 : 0;
    out->is_discrete_gpu = d->is_discrete_gpu ? 1 : 0;
    out->has_pci_bus = d->has_pci_bus ? 1 : 0;
    out->pci_domain = d->pci_domain;
    out->pci_bus = d->pci_bus;
    out->pci_device = d->pci_device;
    out->pci_function = d->pci_function;
    VkDeviceFftConfig cfg = {0};
    vk_device_fft_config_query(d, &cfg);
    out->recommended_streams = (int)vk_device_recommended_stream_count(&cfg);
    return TLS_VK_OK;
}

const char* vk_engine_last_error(void) { return g_tls_vk_last_err; }

int vk_engine_run_fastchi2_half(const double* t, const float* y_f, const double* y_d, const float* dy_f, const double* dy_d, int M, double f0, double df, int N,
                                int degree, int backend, int normalization, int device_id, float* power, float* cond) {
    return execute_fastchi2_common(VK_PREC_HALF, t, y_f, y_d, dy_f, dy_d, M, f0, df, N, degree, backend, normalization, device_id, power, cond, nullptr);
}

int vk_engine_run_fastchi2_float(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                 int normalization, int device_id, float* power, float* cond) {
    return execute_fastchi2_common(VK_PREC_FLOAT, t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, power, cond, nullptr);
}

int vk_engine_run_fastchi2_df(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend,
                              int normalization, int device_id, double* power, double* cond) {
    (void)t; (void)y; (void)dy; (void)M; (void)f0; (void)df; (void)N; (void)degree; (void)backend; (void)normalization; (void)device_id; (void)power; (void)cond;
    set_last_error("DF precision is disabled in ihsnpeaks FP16+FP32 Vulkan build");
    return TLS_VK_ERR_ARGUMENT;
}

int vk_engine_run_fastchi2_double(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend,
                                  int normalization, int device_id, double* power, double* cond) {
    (void)t; (void)y; (void)dy; (void)M; (void)f0; (void)df; (void)N; (void)degree; (void)backend; (void)normalization; (void)device_id; (void)power; (void)cond;
    set_last_error("FP64 precision is disabled in ihsnpeaks FP16+FP32 Vulkan build");
    return TLS_VK_ERR_ARGUMENT;
}

int vk_engine_run_ihs_half(const double* t, const float* y_f, const double* y_d, const float* dy_f, const double* dy_d, int M, double f0, double df, int N,
                           int degree, int backend, int normalization, int device_id, float* power) {
    return execute_ihs_common(VK_PREC_HALF, t, y_f, y_d, dy_f, dy_d, M, f0, df, N, degree, backend, normalization, device_id, power, nullptr);
}

int vk_engine_run_ihs_float(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                            int device_id, float* power) {
    return execute_ihs_common(VK_PREC_FLOAT, t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, power, nullptr);
}

int vk_engine_run_ihs_df(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                         int device_id, double* power) {
    (void)t; (void)y; (void)dy; (void)M; (void)f0; (void)df; (void)N; (void)degree; (void)backend; (void)normalization; (void)device_id; (void)power;
    set_last_error("DF precision is disabled in ihsnpeaks FP16+FP32 Vulkan build");
    return TLS_VK_ERR_ARGUMENT;
}

int vk_engine_run_ihs_double(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                             int device_id, double* power) {
    (void)t; (void)y; (void)dy; (void)M; (void)f0; (void)df; (void)N; (void)degree; (void)backend; (void)normalization; (void)device_id; (void)power;
    set_last_error("FP64 precision is disabled in ihsnpeaks FP16+FP32 Vulkan build");
    return TLS_VK_ERR_ARGUMENT;
}

int vk_engine_run_fastchi2_peaks_float(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                       int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                       int* out_npeaks, int* out_overflow) {
    VkPeakScanReq req = {.threshold = threshold,
                         .oversampling = oversampling,
                         .max_peaks = max_peaks,
                         .peaks_out = peaks_out,
                         .out_npeaks = out_npeaks,
                         .out_overflow = out_overflow};
    return execute_fastchi2_common(VK_PREC_FLOAT, t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, nullptr, nullptr, &req);
}

int vk_engine_run_fastchi2_peaks_half(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                      int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                      int* out_npeaks, int* out_overflow) {
    VkPeakScanReq req = {.threshold = threshold,
                         .oversampling = oversampling,
                         .max_peaks = max_peaks,
                         .peaks_out = peaks_out,
                         .out_npeaks = out_npeaks,
                         .out_overflow = out_overflow};
    return execute_fastchi2_common(VK_PREC_HALF, t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, nullptr, nullptr, &req);
}

int vk_engine_run_ihs_peaks_float(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                  int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                  int* out_npeaks, int* out_overflow) {
    VkPeakScanReq req = {.threshold = threshold,
                         .oversampling = oversampling,
                         .max_peaks = max_peaks,
                         .peaks_out = peaks_out,
                         .out_npeaks = out_npeaks,
                         .out_overflow = out_overflow};
    return execute_ihs_common(VK_PREC_FLOAT, t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, nullptr, &req);
}

int vk_engine_run_ihs_peaks_half(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                 int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                 int* out_npeaks, int* out_overflow) {
    VkPeakScanReq req = {.threshold = threshold,
                         .oversampling = oversampling,
                         .max_peaks = max_peaks,
                         .peaks_out = peaks_out,
                         .out_npeaks = out_npeaks,
                         .out_overflow = out_overflow};
    return execute_ihs_common(VK_PREC_HALF, t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, nullptr, &req);
}

int vk_engine_generate_device_cache(int device_id, int level) {
    clear_last_error();
    const VkDeviceDescriptor* devs = nullptr;
    size_t ndevs = vk_enumerate_devices(&devs);
    if (device_id < 0 || (size_t)device_id >= ndevs) return TLS_VK_ERR_DEVICE;
    VkDeviceRuntime* rt = get_device_runtime(device_id);
    if (!rt || !rt->ctx) return TLS_VK_ERR_DEVICE;

    const bool screen_only = (level < 0);
    if (screen_only) {
        /* Weak iGPU early-dropout screen: keep everything in throwaway memory, write ZERO files! */
        vk_ctx_set_persist_enabled(rt->ctx, false);
        vk_autotune_set_persist_enabled(false);
        vk_ctx_autotune_push();
    } else {
        vk_ctx_set_persist_enabled(rt->ctx, true);
        vk_autotune_set_persist_enabled(true);
    }

    /* 1. Run hardware capability probes (probes run in scratch cache; persist only for enabled GPUs) */
    (void)vk_ctx_probe_subgroup(rt->ctx);
    (void)vk_ctx_probe_df_kat(rt->ctx);
    if (devs[device_id].has_fp16) (void)vk_ctx_probe_fp16_kat(rt->ctx);
    if (!screen_only) vk_ctx_save_probes(rt->ctx);

    /* 2. In screen-only mode, warm only one minimal d=3 AoV plan + eval precision query in RAM */
    if (screen_only) {
        const int M = 512;
        double t[512];
        float y[512], dy[512];
        for (int i = 0; i < M; ++i) {
            t[i] = (double)i * 0.25 + 0.03 * sin((double)i * 0.7);
            y[i] = (float)(sin(2.0 * M_PI * 1.2345 * t[i]) + 0.1 * cos(2.0 * M_PI * 2.469 * t[i]));
            dy[i] = 0.02f;
        }
        VkPeakOut pk[32];
        int n_pk = 0, ovf = 0;
        (void)vk_engine_run_fastchi2_peaks_float(t, y, dy, M, 0.05, 1e-4, 16384, 3, 1, 0, device_id, 0.2f, 5.0f, 32, pk, &n_pk, &ovf);
        bool dummy_vk = false;
        (void)vk_eval_query_use_fp64(rt->ctx, &dummy_vk);
        vk_ctx_autotune_pop();
        vk_autotune_set_persist_enabled(true);
        return TLS_VK_OK;
    }

    /* 3. Calibrate single-pass FFT & spreading M-bins directly (32..2^18 in exhaustive mode)
     *    so runtime batches with varied M (like LMC_ECL) never hit mid-batch autotune stalls. */
    const VkDeviceFftConfig* dev_cfg = vk_ctx_config(rt->ctx);
    const int n_precs = devs[device_id].has_fp16 ? 2 : 1;
    static const int kMsFast[] = {512, 8192};
    static const int kMsStd[] = {64, 512, 4096, 32768, 131072};
    static const int kMsExh[] = {32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072, 262144};
    const int* m_list = (level == 0) ? kMsFast : ((level == 1) ? kMsStd : kMsExh);
    const int n_ms = (level == 0) ? 2 : ((level == 1) ? 5 : 14);

    static const int kNblkFast[] = {4096, 16384};
    static const int kNblkStd[] = {1024, 4096, 16384};
    static const int kNblkExh[] = {1024, 2048, 4096, 8192, 16384, 32768};
    const int* nb_list = (level == 0) ? kNblkFast : ((level == 1) ? kNblkStd : kNblkExh);
    const int n_nbs = (level == 0) ? 2 : ((level == 1) ? 3 : 6);

    int m_steps_total = n_precs * n_nbs * n_ms;
    int m_steps_done = 0;
    for (int p = 0; p < n_precs; ++p) {
        VkPrecKind prec = (p == 1) ? VK_PREC_HALF : VK_PREC_FLOAT;
        int w = (prec == VK_PREC_HALF) ? 5 : 9;
        bool use_fp64_pre = rt_query_precomp_fp64(rt, prec);
        for (int ni = 0; ni < n_nbs; ++ni) {
            int n_blk = nb_list[ni];
            for (int mi = 0; mi < n_ms; ++mi) {
                int m_val = m_list[mi];
                /* Skip huge-M on tiny-N_block if memory is tight on small-VRAM cards */
                size_t est_b = (size_t)m_val * 256u + (size_t)n_blk * 2u * 16u * 8u;
                if (dev_cfg->global_mem_size > 0u && est_b > dev_cfg->global_mem_size / 3u) {
                    ++m_steps_done;
                    continue;
                }
                VkNufft1LaunchConfig lcfg = vk_nufft1_launch_config_default();
                lcfg.use_geo_scale_fp16 = (prec == VK_PREC_HALF);
                lcfg.use_fp64_precomp = use_fp64_pre;
                lcfg.force_spread_exact = true;
                VkNufft1Plan tmp_plan;
                if (vk_nufft1_plan_init(&tmp_plan, rt->ctx, prec, +1, m_val, n_blk, w, VK_PSWF43, 16u, &lcfg)) {
                    vk_nufft1_plan_destroy(&tmp_plan);
                }
                ++m_steps_done;
                printf("\r    Device [%d] %s: autotuning M-bins %d/%d...", device_id, devs[device_id].name, m_steps_done, m_steps_total);
                fflush(stdout);
            }
        }
    }

    /* 4. Execute representative winning plans (RAW + BAYES + WILKIE) so ONLY winning active
     *    pipelines are registered in ctx->pipe_buckets as non-scratch active entries. */
    const int M = 512;
    double t[512];
    float y[512], dy[512];
    for (int i = 0; i < M; ++i) {
        t[i] = (double)i * 0.25 + 0.03 * sin((double)i * 0.7);
        y[i] = (float)(sin(2.0 * M_PI * 1.2345 * t[i]) + 0.1 * cos(2.0 * M_PI * 2.469 * t[i]));
        dy[i] = 0.02f;
    }
    VkPeakOut pk[32];
    int n_pk = 0, ovf = 0;

    const int degrees_fast[] = {3};
    const int degrees_def[] = {1, 2, 3, 4, 6};
    const int degrees_exh[] = {1, 2, 3, 4, 5, 6, 8, 12};
    const int* degs = (level <= 0) ? degrees_fast : ((level == 1) ? degrees_def : degrees_exh);
    const int n_degs = (level <= 0) ? 1 : ((level == 1) ? 5 : 8);

    const int nfreqs_fast[] = {16384};
    const int nfreqs_def[] = {2048, 16384, 131072};
    const int nfreqs_exh[] = {512, 2048, 8192, 32768, 131072, 524288};
    const int* nfs = (level <= 0) ? nfreqs_fast : ((level == 1) ? nfreqs_def : nfreqs_exh);
    const int n_nfs = (level <= 0) ? 1 : ((level == 1) ? 3 : 6);

    int total_steps = n_degs * n_nfs * n_precs;
    int done = 0;
    for (int p = 0; p < n_precs; ++p) {
        bool fp16 = (p == 1);
        for (int ni = 0; ni < n_nfs; ++ni) {
            int nf = nfs[ni];
            for (int di = 0; di < n_degs; ++di) {
                int d = degs[di];
                if (fp16) {
                    (void)vk_engine_run_fastchi2_peaks_half(t, y, dy, M, 0.05, 1e-4, nf, d, 1, 0, device_id, 0.2f, 5.0f, 32, pk, &n_pk, &ovf);
                    if (ni == 0 && level >= 1) {
                        (void)vk_engine_run_fastchi2_peaks_half(t, y, dy, M, 0.05, 1e-4, nf, d, 1, 3, device_id, 0.2f, 5.0f, 32, pk, &n_pk, &ovf);
                    }
                    if (di == 0) {
                        (void)vk_engine_run_ihs_peaks_half(t, y, dy, M, 0.05, 1e-4, nf, d, 1, 5, device_id, 5.0f, 5.0f, 32, pk, &n_pk, &ovf);
                        if (ni == 0 && level >= 1) {
                            (void)vk_engine_run_ihs_peaks_half(t, y, dy, M, 0.05, 1e-4, nf, d, 1, 6, device_id, 5.0f, 5.0f, 32, pk, &n_pk, &ovf);
                        }
                    }
                } else {
                    (void)vk_engine_run_fastchi2_peaks_float(t, y, dy, M, 0.05, 1e-4, nf, d, 1, 0, device_id, 0.2f, 5.0f, 32, pk, &n_pk, &ovf);
                    if (ni == 0 && level >= 1) {
                        (void)vk_engine_run_fastchi2_peaks_float(t, y, dy, M, 0.05, 1e-4, nf, d, 1, 3, device_id, 0.2f, 5.0f, 32, pk, &n_pk, &ovf);
                    }
                    if (di == 0) {
                        (void)vk_engine_run_ihs_peaks_float(t, y, dy, M, 0.05, 1e-4, nf, d, 1, 5, device_id, 5.0f, 5.0f, 32, pk, &n_pk, &ovf);
                        if (ni == 0 && level >= 1) {
                            (void)vk_engine_run_ihs_peaks_float(t, y, dy, M, 0.05, 1e-4, nf, d, 1, 6, device_id, 5.0f, 5.0f, 32, pk, &n_pk, &ovf);
                        }
                    }
                }
                ++done;
                printf("\r    Device [%d] %s: %d/%d plans warmed...        ", device_id, devs[device_id].name, done, total_steps);
                fflush(stdout);
            }
        }
    }
    printf("\n");
    (void)vk_eval_warm_device_cache(rt->ctx, level);

    /* 5. Build a fresh clean winning-only VkPipelineCache in parallel & atomically overwrite disk file */
    (void)vk_ctx_rebuild_clean_pipeline_cache(rt->ctx);
    return TLS_VK_OK;
}

int vk_engine_finalize_device_caches(const int* enabled_ids, int n_enabled) {
    clear_last_error();
    const VkDeviceDescriptor* devs = nullptr;
    size_t ndevs = vk_enumerate_devices(&devs);
    uint64_t keep_vd[32];
    size_t n_keep = 0u;
    const char* disabled_names[32];
    size_t n_disabled = 0u;

    for (size_t i = 0u; i < ndevs && i < 32u; ++i) {
        if (!devs[i].is_gpu) continue;
        bool is_en = false;
        for (int e = 0; e < n_enabled; ++e) {
            if (enabled_ids && enabled_ids[e] == (int)i) {
                is_en = true;
                break;
            }
        }
        if (is_en) {
            keep_vd[n_keep++] = ((uint64_t)devs[i].vendor_id << 32) | (uint64_t)devs[i].device_id;
            vk_mutex_lock(&g_rt_mgr_mtx);
            VkDeviceRuntime* rt = g_runtimes[i];
            vk_mutex_unlock(&g_rt_mgr_mtx);
            if (rt && rt->ctx) {
                vk_ctx_set_persist_enabled(rt->ctx, true);
                (void)vk_ctx_rebuild_clean_pipeline_cache(rt->ctx);
            }
        } else {
            disabled_names[n_disabled++] = devs[i].name;
            vk_mutex_lock(&g_rt_mgr_mtx);
            VkDeviceRuntime* rt = g_runtimes[i];
            vk_mutex_unlock(&g_rt_mgr_mtx);
            if (rt && rt->ctx) {
                vk_ctx_set_persist_enabled(rt->ctx, false);
            }
        }
    }

    vk_ctx_prune_cache_files(keep_vd, n_keep);
    char auto_path[512] = {0};
    vk_autotune_resolve_cache_path(nullptr, auto_path, sizeof(auto_path));
    vk_autotune_cache_prune(auto_path, vk_kernel_code_hash(), disabled_names, n_disabled);
    vk_ctx_prune_probes(disabled_names, n_disabled);
    return TLS_VK_OK;
}

static void c_eval_cfg_to_internal(const VkCEvalConfig* src, VkEvalConfig* dst) {
    dst->method = src->method;
    dst->sort_bits = src->sort_bits;
    dst->gb_alpha = src->gb_alpha;
    dst->gb_clamp = src->gb_clamp;
    dst->bls_min_rel_width = src->bls_min_rel_width;
    dst->bls_max_rel_width = src->bls_max_rel_width;
    dst->bls_width_count = src->bls_width_count;
    dst->threshold = src->threshold;
    dst->oversampling = src->oversampling;
    dst->df_step = src->df_step;
    dst->max_peaks = src->max_peaks;
    dst->want_grid = src->want_grid;
    dst->do_binsearch = src->do_binsearch;
    dst->top_n_before_eval = src->top_n_before_eval;
}

static_assert(sizeof(VkCEvalPeakOut) == sizeof(VkEvalPeakOut), "VkCEvalPeakOut ABI mismatch");

int vk_engine_run_eval_grid(const double* t, const float* y, int M, double f0, double fstep, int N, const VkCEvalConfig* eval_cfg, int device_id,
                            float* power_out, VkCEvalPeakOut* peaks_out, int* out_npeaks, int* out_overflow) {
    clear_last_error();
    if (!t || !y || !eval_cfg || M <= 2 || N < 0 || !isfinite(f0) || !isfinite(fstep) || f0 < 0.0 || fstep <= 0.0) {
        set_last_error("Invalid eval grid argument");
        return TLS_VK_ERR_ARGUMENT;
    }
    VkDeviceRuntime* rt = get_device_runtime(device_id);
    if (!rt) return TLS_VK_ERR_DEVICE;

    bool df_vk = false;
    bool use_fp64 = rt_query_eval_fp64(rt, &df_vk);
    VkEvalConfig cfg;
    c_eval_cfg_to_internal(eval_cfg, &cfg);

    int slot_idx = rt_acquire_slot(rt);
    VkStreamSlot* slot = &rt->slots[slot_idx];
    int ret = vk_eval_run_direct_grid(rt->ctx, &slot->batch, &slot->eval_scratch, &slot->peak_scratch, rt->slot_mem_budget, use_fp64, df_vk, t, y, M, f0,
                                      fstep, N, &cfg, power_out, (VkEvalPeakOut*)peaks_out, out_npeaks, out_overflow);
    rt_release_slot(rt, slot_idx);
    if (ret != TLS_VK_OK && ret != -10 && g_tls_vk_last_err[0] == '\0') {
        set_last_error("Vulkan GB/BLS direct grid evaluation failed");
    }
    return ret;
}

int vk_engine_run_nufft_eval_peaks(bool fp16, bool use_aov, const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree,
                                   int backend, int normalization, const VkCEvalConfig* eval_cfg, int device_id, float* power_out, VkCEvalPeakOut* peaks_out,
                                   int* out_npeaks, int* out_overflow) {
    clear_last_error();
    if (!eval_cfg || !peaks_out) {
        set_last_error("Invalid m3/m4 eval arguments");
        return TLS_VK_ERR_ARGUMENT;
    }
    VkEvalConfig cfg;
    c_eval_cfg_to_internal(eval_cfg, &cfg);
    VkPeakScanReq req = {0};
    req.threshold = (eval_cfg->top_n_before_eval > 0) ? eval_cfg->threshold : -3.4e38f;
    req.oversampling = eval_cfg->oversampling;
    req.max_peaks = eval_cfg->max_peaks;
    req.out_npeaks = out_npeaks;
    req.out_overflow = out_overflow;
    req.eval_cfg = &cfg;
    req.raw_t = t;
    req.raw_y = y;
    req.eval_peaks_out = (VkEvalPeakOut*)peaks_out;
    req.eval_power_out = power_out;

    VkPrecKind prec = fp16 ? VK_PREC_HALF : VK_PREC_FLOAT;
    if (use_aov) {
        return execute_fastchi2_common(prec, t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, nullptr, nullptr, &req);
    }
    return execute_ihs_common(prec, t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, nullptr, &req);
}

int vk_engine_query_eval_fp64(int device_id) {
    clear_last_error();
    VkDeviceRuntime* rt = get_device_runtime(device_id);
    if (!rt) return TLS_VK_ERR_DEVICE;
    bool df_vk = false;
    return rt_query_eval_fp64(rt, &df_vk) ? 1 : 0;
}

int vk_engine_measure_device_latencies(int device_id, VkCDeviceLatencyInfo* out) {
    clear_last_error();
    if (!out) return TLS_VK_ERR_ARGUMENT;
    memset(out, 0, sizeof(*out));
    VkDeviceRuntime* rt = get_device_runtime(device_id);
    if (!rt || !rt->ctx) return TLS_VK_ERR_DEVICE;

    out->vk_init_ms = vk_ctx_init_ms(rt->ctx);
    out->eval_waves_per_cu = (int)vk_eval_query_waves_per_cu(rt->ctx);
    const VkDeviceFftConfig* dcfg = vk_ctx_config(rt->ctx);
    out->l2_cache_bytes = (uint64_t)vk_device_effective_l2_bytes(dcfg);
    out->smem_eval_max_M = (dcfg && dcfg->local_mem_size >= 28672u) ? VK_EVAL_SMEM_MAX_M : 0;

    size_t cache_bytes = 0u;
    int cache_valid = 0;
    (void)vk_ctx_benchmark_pipeline_cache(rt->ctx, 0, &out->nufft_cold_compile_ms, &out->nufft_warm_load_ms, &cache_bytes, &cache_valid);
    size_t eval_cache_bytes = 0u;
    int eval_cache_valid = 0;
    (void)vk_ctx_benchmark_pipeline_cache(rt->ctx, 1, &out->eval_cold_compile_ms, &out->eval_warm_load_ms, &eval_cache_bytes, &eval_cache_valid);

    out->pipe_cache_bytes = (uint64_t)((cache_bytes > 0u) ? cache_bytes : eval_cache_bytes);
    out->pipe_cache_valid = (cache_valid || eval_cache_valid) ? 1 : 0;

    const char* full_path = vk_ctx_pipe_cache_path(rt->ctx);
    if (full_path && full_path[0] != '\0') {
        const char* base = strrchr(full_path, '/');
        base = base ? (base + 1) : full_path;
        snprintf(out->pipe_cache_file, sizeof(out->pipe_cache_file), "%.127s", base);
    }

    (void)vk_ctx_benchmark_readback_latency(rt->ctx, &out->readback_ms, &out->readback_gb_s, &out->vram_gb_s);
    return TLS_VK_OK;
}

int vk_engine_set_device_streams(int device_id, int n_streams) {
    if (device_id < 0 || device_id >= 32) return TLS_VK_ERR_ARGUMENT;
    if (n_streams < 0) n_streams = 0;
    if (n_streams > 32) n_streams = 32;
    vk_mutex_lock(&g_rt_mgr_mtx);
    g_override_streams[device_id] = n_streams;
    if (g_runtimes[device_id] && (n_streams == 0 || g_runtimes[device_id]->num_slots != n_streams)) {
        destroy_device_runtime_locked(device_id);
    }
    vk_mutex_unlock(&g_rt_mgr_mtx);
    return TLS_VK_OK;
}

void vk_engine_shutdown(void) {
    vk_mutex_lock(&g_rt_mgr_mtx);
    for (int i = 0; i < 32; ++i) {
        if (g_runtimes[i]) {
            destroy_device_runtime_locked(i);
        }
    }
    vk_mutex_unlock(&g_rt_mgr_mtx);
    vk_ctx_shutdown_all();
}
