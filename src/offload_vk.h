#ifndef IHSNPEAKS_OFFLOAD_VK_H
#define IHSNPEAKS_OFFLOAD_VK_H

#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "process.h"

#include "cpu_scaling_cache.h"
#include "hwloc_topo.h"
#include "pool.h"
#include "utils/common.h"

#if defined(IHSNPEAKS_HAS_VULKAN) && IHSNPEAKS_HAS_VULKAN
#    include "common/vk_foreign_bridge.h"

static inline bool offload_vk_runtime_disabled_by_env(void) {
    const char *v = getenv("IHSNPEAKS_VULKAN");
    return v && (strcmp(v, "0") == 0 || strcasecmp(v, "off") == 0 || strcasecmp(v, "false") == 0);
}

static inline void offload_vk_print_devices(FILE *out) {
    if (!out) return;
    if (offload_vk_runtime_disabled_by_env()) {
        fprintf(out, "  (disabled via IHSNPEAKS_VULKAN=0)\n");
        return;
    }
    int count = ihs_vk_device_count();
    if (count <= 0) {
        const char *err = ihs_vk_last_error();
        if (err && err[0] != '\0') {
            fprintf(out, "  (none detected: %s)\n", err);
        } else {
            fprintf(out, "  (none detected)\n");
        }
        return;
    }
    for (int i = 0; i < count; ++i) {
        VkCDeviceInfo info;
        memset(&info, 0, sizeof(info));
        if (ihs_vk_device_info(i, &info) != 0) continue;
        int numa = -1;
        if (info.has_pci_bus) {
            numa = topo_pci_numa_node((int)info.pci_domain, (int)info.pci_bus, (int)info.pci_device, (int)info.pci_function);
        }
        double vram_mib = (double)info.global_mem_size / (1024.0 * 1024.0);
        if (numa >= 0) {
            fprintf(out, "  [%d] %s (%s, %s, %.0f MiB, FP16:%s, NUMA:%d)\n", info.id, info.name, info.device_type, info.backend, vram_mib,
                    info.has_fp16 ? "yes" : "no", numa);
        } else {
            fprintf(out, "  [%d] %s (%s, %s, %.0f MiB, FP16:%s)\n", info.id, info.name, info.device_type, info.backend, vram_mib, info.has_fp16 ? "yes" : "no");
        }
    }
}

typedef struct {
    int optimal_streams;
    uint64_t min_spares_work_aov;
    uint64_t min_spares_work_ihs;
    uint32_t max_spares_M;
    double gpu_vs_cpu_ratio;
    int auto_offload; /* 1 = eligible for --offload=auto, 0 = weak iGPU slower than CPU */
} offload_vk_device_tuning_t;

static inline int offload_vk_spares_path(char *out, size_t out_sz) {
    const char *home = getenv("HOME");
    if (!home || home[0] == '\0') return -1;
    int n = snprintf(out, out_sz, "%s/.ihsnpeaks/vulkan_spares.conf", home);
    return (n > 0 && (size_t)n < out_sz) ? 0 : -1;
}

static inline bool offload_vk_load_device_tuning(const char *dev_name, offload_vk_device_tuning_t *out) {
    if (!dev_name || dev_name[0] == '\0' || !out) return false;
    char path[512];
    if (offload_vk_spares_path(path, sizeof(path)) != 0) return false;
    FILE *f = fopen(path, "r");
    if (!f) return false;
    char line[512];
    bool found = false;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        char *p1 = strchr(line, '|');
        if (!p1) continue;
        *p1 = '\0';
        if (strcmp(line, dev_name) != 0) continue;
        int opt_s = 0, auto_ok = 1;
        unsigned long long min_aov = 0ULL, min_ihs = 0ULL;
        unsigned int max_m = 20000U;
        double ratio = 8.0;
        if (sscanf(p1 + 1, "%d|%llu|%llu|%u|%lf|%d", &opt_s, &min_aov, &min_ihs, &max_m, &ratio, &auto_ok) == 6) {
            out->optimal_streams = (opt_s >= 1 && opt_s <= 32) ? opt_s : 0;
            out->min_spares_work_aov = (uint64_t)min_aov;
            out->min_spares_work_ihs = (uint64_t)min_ihs;
            out->max_spares_M = (uint32_t)max_m;
            out->gpu_vs_cpu_ratio = (ratio > 0.1) ? ratio : 8.0;
            out->auto_offload = auto_ok ? 1 : 0;
            found = true;
            break;
        }
    }
    fclose(f);
    return found;
}

static inline int offload_vk_save_device_tuning(const char *dev_name, const offload_vk_device_tuning_t *t) {
    if (!dev_name || dev_name[0] == '\0' || !t) return -1;
    const char *home = getenv("HOME");
    if (!home || home[0] == '\0') return -1;
    char dir[512], path[512];
    snprintf(dir, sizeof(dir), "%s/.ihsnpeaks", home);
    mkdir(dir, 0755);
    if (offload_vk_spares_path(path, sizeof(path)) != 0) return -1;

    char kept[32][512];
    int n_kept = 0;
    FILE *fr = fopen(path, "r");
    if (fr) {
        char line[512];
        while (fgets(line, sizeof(line), fr) && n_kept < 32) {
            if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
            char *sep = strchr(line, '|');
            if (!sep) continue;
            size_t nlen = (size_t)(sep - line);
            if (nlen == strlen(dev_name) && strncmp(line, dev_name, nlen) == 0) continue;
            size_t len = strlen(line);
            while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) line[--len] = '\0';
            snprintf(kept[n_kept++], sizeof(kept[0]), "%s", line);
        }
        fclose(fr);
    }

    FILE *fw = fopen(path, "w");
    if (!fw) return -1;
    fprintf(fw, "# ihsnpeaks vulkan device tuning (optimal streams, conditional spares & auto_offload)\n");
    fprintf(fw, "# device_name|optimal_streams|min_spares_work_aov|min_spares_work_ihs|max_spares_M|gpu_vs_cpu_ratio|auto_offload\n");
    for (int i = 0; i < n_kept; ++i) fprintf(fw, "%s\n", kept[i]);
    fprintf(fw, "%s|%d|%" PRIu64 "|%" PRIu64 "|%u|%.2f|%d\n", dev_name, t->optimal_streams, t->min_spares_work_aov, t->min_spares_work_ihs, t->max_spares_M,
            t->gpu_vs_cpu_ratio, t->auto_offload ? 1 : 0);
    fclose(fw);
    return 0;
}

static inline int offload_vk_generate_device_cache(int device_id, int level) {
    if (offload_vk_runtime_disabled_by_env()) return -1;
    return ihs_vk_generate_device_cache(device_id, level);
}

static inline int offload_vk_set_device_streams(int device_id, int n_streams) {
    if (offload_vk_runtime_disabled_by_env()) return -1;
    return ihs_vk_set_device_streams(device_id, n_streams);
}

static inline bool offload_vk_auto_should_offload(const parameters *params) {
    if (!params) return false;
    const size_t n_targets = kv_size(params->targets);
    /* Single light curve: Vulkan init latency (~0.43 s) dominates over CPU execution. */
    if (n_targets <= 1U) return false;

    /* Tiny batches: skip auto-offload when estimated CPU runtime is below ~0.50 s. */
    double cpu_lc_per_s = 0.0;
    cpu_scaling_cache_t csc;
    if (cpu_scaling_cache_load(&csc) && csc.cpu_lc_per_s > 1.0) {
        cpu_lc_per_s = csc.cpu_lc_per_s;
    } else {
        cpu_lc_per_s = 300.0;
    }
    const double ref_work = 1125000.0; /* M=500, N=250k, d=3, AoV calibration point */
    double work = (double)batch_spares_work_score(params);
    if (work < 1.0) work = 1.0;
    double method_scale = params_may_use_aov(params) ? 1.0 : 0.35;
    double est_cpu_sec = (double)n_targets * (work / ref_work) * method_scale / cpu_lc_per_s;
    return est_cpu_sec >= 0.50;
}

static inline int offload_vk_fill_desc(const VkCDeviceInfo *info, const topo_config_t *topo, offload_device_desc_t *dst) {
    memset(dst, 0, sizeof(*dst));
    dst->device_id = info->id;
    dst->is_discrete = (info->is_discrete_gpu != 0);
    dst->has_fp16 = (info->has_fp16 != 0);
    dst->recommended_streams = (info->recommended_streams > 0) ? info->recommended_streams : 4;
    dst->optimal_streams = dst->recommended_streams;
    dst->numa_node_idx = -1;
    dst->spares_beneficial = -1; /* Default off on same-NUMA node until --generate proves beneficial */
    dst->min_spares_work_aov = UINT64_MAX;
    dst->min_spares_work_ihs = UINT64_MAX;
    dst->max_spares_M = 20000U;
    dst->gpu_vs_cpu_ratio = 8.0;

    offload_vk_device_tuning_t tun;
    if (offload_vk_load_device_tuning(info->name, &tun)) {
        if (tun.optimal_streams > 0) dst->optimal_streams = tun.optimal_streams;
        dst->min_spares_work_aov = tun.min_spares_work_aov;
        dst->min_spares_work_ihs = tun.min_spares_work_ihs;
        dst->max_spares_M = (tun.max_spares_M > 0U) ? tun.max_spares_M : 20000U;
        dst->gpu_vs_cpu_ratio = tun.gpu_vs_cpu_ratio;
        bool any_spares = (tun.min_spares_work_aov != UINT64_MAX) || (tun.min_spares_work_ihs != UINT64_MAX);
        dst->spares_beneficial = any_spares ? 1 : -1;
    }
    if (info->has_pci_bus) {
        int os_numa = topo_pci_numa_node((int)info->pci_domain, (int)info->pci_bus, (int)info->pci_device, (int)info->pci_function);
        if (os_numa >= 0 && topo) {
            dst->numa_node_idx = topo_find_numa_by_os_index(topo, os_numa);
        } else {
            dst->numa_node_idx = os_numa;
        }
    }
    return 0;
}

/* Resolves active offload devices according to params->offloadMode / offloadDevices.
 * Returns number of active devices (>= 0), or -1 on explicit user error (invalid ID or missing FP16). */
static inline int offload_vk_resolve_devices(const parameters *params, const topo_config_t *topo, offload_device_desc_t *out_devs, int max_devs) {
    if (!params || !out_devs || max_devs <= 0) return 0;
    if (params->mode < 0 || params->mode > 2) return 0; /* m3-m6 never use partial offloading */
    if (params->offloadMode == OFFLOAD_MODE_OFF) return 0;
    if (offload_vk_runtime_disabled_by_env()) return 0;
    /* In auto mode, skip loading Vulkan entirely for single lightcurves & tiny batches. */
    if (params->offloadMode == OFFLOAD_MODE_AUTO && !offload_vk_auto_should_offload(params)) return 0;

    int total = ihs_vk_device_count();
    if (total <= 0) {
        if (params->offloadMode == OFFLOAD_MODE_LIST) {
            fprintf(stderr, "Error: --offload requested explicit Vulkan device(s), but no Vulkan devices were detected (%s).\n", ihs_vk_last_error());
            return -1;
        }
        return 0; /* Graceful CPU fallback for AUTO / ALL */
    }

    int out_n = 0;
    if (params->offloadMode == OFFLOAD_MODE_AUTO) {
        /* Auto-enable on default device 0 if it is a GPU and not flagged auto_offload=0
         * (weak iGPU empirically slower than CPU during --generate). */
        VkCDeviceInfo info;
        memset(&info, 0, sizeof(info));
        if (ihs_vk_device_info(0, &info) == 0 && info.is_gpu) {
            offload_vk_device_tuning_t tun;
            if (!info.is_discrete_gpu && offload_vk_load_device_tuning(info.name, &tun) && tun.auto_offload == 0) {
                return 0; /* Weak iGPU slower than CPU -> stay on CPU under --offload=auto */
            }
            if (params->gridPrecision == GRID_PRECISION_FP16 && !info.has_fp16) {
                fprintf(stderr, "Error: Vulkan device [0] '%s' does not support FP16 compute.\n", info.name);
                return -1;
            }
            offload_vk_fill_desc(&info, topo, &out_devs[out_n++]);
        }
        return out_n;
    }

    if (params->offloadMode == OFFLOAD_MODE_ALL) {
        for (int i = 0; i < total && out_n < max_devs; ++i) {
            VkCDeviceInfo info;
            memset(&info, 0, sizeof(info));
            if (ihs_vk_device_info(i, &info) != 0 || !info.is_gpu) continue;
            if (params->gridPrecision == GRID_PRECISION_FP16 && !info.has_fp16) {
                fprintf(stderr, "Warning: skipping Vulkan device [%d] '%s' (no FP16 support).\n", info.id, info.name);
                continue;
            }
            offload_vk_fill_desc(&info, topo, &out_devs[out_n++]);
        }
        return out_n;
    }

    /* OFFLOAD_MODE_LIST: explicit user-selected device IDs */
    for (int i = 0; i < params->numOffloadDevices && out_n < max_devs; ++i) {
        int id = params->offloadDevices[i];
        if (id < 0 || id >= total) {
            fprintf(stderr, "Error: invalid Vulkan offload device ID %d (detected %d device(s); run with -h to list).\n", id, total);
            return -1;
        }
        VkCDeviceInfo info;
        memset(&info, 0, sizeof(info));
        if (ihs_vk_device_info(id, &info) != 0) {
            fprintf(stderr, "Error: failed to query Vulkan device ID %d.\n", id);
            return -1;
        }
        if (params->gridPrecision == GRID_PRECISION_FP16 && !info.has_fp16) {
            fprintf(stderr, "Error: Vulkan device [%d] '%s' does not support FP16 compute.\n", info.id, info.name);
            return -1;
        }
        /* Deduplicate if user listed same ID twice */
        bool dup = false;
        for (int j = 0; j < out_n; ++j) {
            if (out_devs[j].device_id == id) {
                dup = true;
                break;
            }
        }
        if (!dup) offload_vk_fill_desc(&info, topo, &out_devs[out_n++]);
    }
    return out_n;
}

typedef struct {
    bool use_fp16;
    bool use_gpu_peakscan;
} offload_vk_ctx_t;

static inline int offload_vk_run_sweep(void *user_ctx, int device_id, buffer_t *buffer, const parameters *params, double fmin, double fstep, uint32_t nfreq,
                                       double df, float threshold, bool use_aov, bool want_grid) {
    if (!buffer || !params || nfreq == 0U) return 0;
    const offload_vk_ctx_t *vctx = (const offload_vk_ctx_t *)user_ctx;
    const bool fp16 = vctx ? vctx->use_fp16 : false;
    const bool try_peaks = (vctx && vctx->use_gpu_peakscan && !want_grid && nfreq > 2U);

    const int M = (int)buffer->n;
    const int N = (int)nfreq;
    const int degree = (int)buffer->terms;
    const int backend = (params->gridMode == NUFFT1_PSWF21) ? 2 : 1; /* 1=PSWF43, 2=PSWF21 */

    /* Silently skip degenerate inputs in batch mode (matching CPU path behavior). */
    if (M < 2 * degree + 2) {
        buffer->nPeaks = 0;
        if (want_grid && buffer_ensure_power(buffer, (size_t)nfreq + 1U)) {
            memset(buffer->power, 0, (size_t)nfreq * sizeof(float));
        }
        return 0;
    }

    /* Effective uncertainties matching ihsnpeaks weight = 1 / (dy^2 + epsilon) (reusable TLS scratch) */
    static _Thread_local float *tls_dy_tmp = NULL;
    static _Thread_local size_t tls_dy_cap = 0;
    static _Thread_local ihs_vk_peak_out_t *tls_pk_buf = NULL;
    static _Thread_local size_t tls_pk_cap = 0;

    const float *dy_ptr = buffer->dy;
    if (params->epsilon > 0.0f) {
        if ((size_t)M > tls_dy_cap) {
            size_t nc = (size_t)M + ((size_t)M >> 1);
            float *nb = (float *)realloc(tls_dy_tmp, nc * sizeof(float));
            if (!nb) return -1;
            tls_dy_tmp = nb;
            tls_dy_cap = nc;
        }
        const float eps = params->epsilon;
        for (int i = 0; i < M; ++i) {
            float d = buffer->dy[i];
            tls_dy_tmp[i] = sqrtf(d * d + eps);
        }
        dy_ptr = tls_dy_tmp;
    }

    const statistic_type_t stat = target_statistic(buffer, params);
    int norm = 0;
    if (use_aov) {
        /* STATISTIC_RAW -> VK_NORM_STANDARD (0: R^2); STATISTIC_BAYES -> VK_NORM_REGULARIZED (3: Bayes RER) */
        norm = (stat == STATISTIC_BAYES) ? 3 : 0;
    } else {
        /* STATISTIC_CORRECTED -> VK_NORM_IHS_WILKIE_RAW (6); STATISTIC_RAW -> VK_NORM_IHS_RAW_SUM (5) */
        norm = (stat == STATISTIC_CORRECTED) ? 6 : 5;
    }

    int rc = 0;
    if (try_peaks) {
        int peak_limit = params->npeaks > 0 ? params->npeaks * 16 : 64;
        if (peak_limit < 256) peak_limit = 256;
        if ((uint32_t)peak_limit > nfreq) peak_limit = (int)nfreq;
        if ((size_t)peak_limit > tls_pk_cap) {
            ihs_vk_peak_out_t *nb = (ihs_vk_peak_out_t *)realloc(tls_pk_buf, (size_t)peak_limit * sizeof(ihs_vk_peak_out_t));
            if (nb) {
                tls_pk_buf = nb;
                tls_pk_cap = (size_t)peak_limit;
            }
        }
        if (tls_pk_buf && tls_pk_cap >= (size_t)peak_limit) {
            int out_n = 0;
            int overflow = 0;
            if (use_aov) {
                rc = ihs_vk_run_fastchi2_peaks(fp16, buffer->x, buffer->y, dy_ptr, M, fmin, fstep, N, degree, backend, norm, device_id, threshold,
                                               params->oversamplingFactor, peak_limit, tls_pk_buf, &out_n, &overflow);
            } else {
                rc = ihs_vk_run_ihs_peaks(fp16, buffer->x, buffer->y, dy_ptr, M, fmin, fstep, N, degree, backend, norm, device_id, threshold,
                                          params->oversamplingFactor, peak_limit, tls_pk_buf, &out_n, &overflow);
            }
            if (rc == -4) {
                /* Degenerate input (e.g. zero variance / zero total weight): skip cleanly in batch mode. */
                buffer->nPeaks = 0;
                if (!params->isFile) return 0;
                fprintf(stderr, "Vulkan offload error (device %d, rc=%d): %s\n", device_id, rc, ihs_vk_last_error());
                return rc;
            }
            if (rc == 0 && overflow == 0) {
                buffer->nPeaks = 0;
                for (int i = 0; i < out_n; ++i) {
                    if (use_aov) {
                        aov_append_peak(buffer, params, tls_pk_buf[i].freq, tls_pk_buf[i].power, tls_pk_buf[i].power, df);
                    } else {
                        append_peak(buffer, params, tls_pk_buf[i].freq, tls_pk_buf[i].power, df);
                    }
                }
                return 0;
            }
            /* If GPU peak-scan overflowed, fall back to full-grid readback + CPU scan */
        }
    }

    if (!buffer_ensure_power(buffer, (size_t)nfreq + 1U)) {
        return -1;
    }
    if (use_aov) {
        rc = ihs_vk_run_fastchi2(fp16, buffer->x, buffer->y, dy_ptr, M, fmin, fstep, N, degree, backend, norm, device_id, buffer->power, NULL);
    } else {
        rc = ihs_vk_run_ihs(fp16, buffer->x, buffer->y, dy_ptr, M, fmin, fstep, N, degree, backend, norm, device_id, buffer->power);
    }
    if (rc == -4 && !params->isFile) {
        buffer->nPeaks = 0;
        memset(buffer->power, 0, (size_t)nfreq * sizeof(float));
        return 0;
    }
    if (rc != 0) {
        fprintf(stderr, "Vulkan offload error (device %d, rc=%d): %s\n", device_id, rc, ihs_vk_last_error());
        return rc;
    }
    if (try_peaks) {
        /* Fallback scan when GPU peak-scan overflowed */
        target_grid_info_t g = {0};
        g.fmin = fmin;
        g.fstep = fstep;
        g.df = df;
        g.nfreq = nfreq;
        g.threshold = threshold;
        g.use_aov = use_aov;
        g.threshold_valid = true;
        target_scan_power_peaks(buffer, params, &g);
    }
    return 0;
}

static inline offload_backend_ops_t offload_vk_make_ops(offload_vk_ctx_t *ctx, const parameters *params, bool use_gpu_peakscan) {
    ctx->use_fp16 = (params && params->gridPrecision == GRID_PRECISION_FP16);
    ctx->use_gpu_peakscan = use_gpu_peakscan;
    offload_backend_ops_t ops = {
        .run_sweep = offload_vk_run_sweep,
        .user_ctx = ctx,
        .returns_peaks = use_gpu_peakscan,
    };
    return ops;
}

#else /* !IHSNPEAKS_HAS_VULKAN */

typedef struct {
    bool use_fp16;
    bool use_gpu_peakscan;
} offload_vk_ctx_t;

static inline void offload_vk_print_devices(FILE *out) {
    if (out) fprintf(out, "  (Vulkan offload not compiled into this build)\n");
}

static inline int offload_vk_resolve_devices(const parameters *params, const topo_config_t *topo, offload_device_desc_t *out_devs, int max_devs) {
    (void)topo;
    (void)out_devs;
    (void)max_devs;
    if (params && params->offloadMode == OFFLOAD_MODE_LIST) {
        fprintf(stderr, "Error: --offload requested explicit Vulkan device(s), but this build was compiled with VULKAN=0.\n");
        return -1;
    }
    return 0;
}

static inline offload_backend_ops_t offload_vk_make_ops(offload_vk_ctx_t *ctx, const parameters *params, bool use_gpu_peakscan) {
    (void)ctx;
    (void)params;
    (void)use_gpu_peakscan;
    offload_backend_ops_t ops = {0};
    return ops;
}

static inline int offload_vk_generate_device_cache(int device_id, int level) {
    (void)device_id;
    (void)level;
    return -1;
}

static inline int offload_vk_set_device_streams(int device_id, int n_streams) {
    (void)device_id;
    (void)n_streams;
    return -1;
}

static inline void ihs_vk_shutdown(void) {}

#endif /* IHSNPEAKS_HAS_VULKAN */

#endif /* IHSNPEAKS_OFFLOAD_VK_H */
