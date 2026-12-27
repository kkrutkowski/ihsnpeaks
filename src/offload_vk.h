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
    double gpu_spares_vs_cpu_ratio; /* >0: measured max(GPU, GPU+spares)/CPU ratio for m0-m2 batches */
    int auto_offload;               /* 1 = eligible for --offload=auto, 0 = weak iGPU slower than CPU */
    /* Extended GB/BLS (modes m3-m6) calibration populated by --generate */
    int eval_calibrated;
    double bls_gpu_vs_cpu_ratio;
    double gb_gpu_vs_cpu_ratio;
    int bls_spares_beneficial;
    int gb_spares_beneficial;
    int eval_auto_offload;
    unsigned bls_refine_mask; /* bit0=m2, bit1=m3, bit2=m4, bit3=m6: 1=GPU refine, 0=CPU refine */
    unsigned gb_refine_mask;  /* bit0=m2, bit1=m3, bit2=m4, bit3=m6: 1=GPU refine, 0=CPU refine */
    /* Real benchmarked Vulkan startup, SPIR-V compile, cached load & readout latencies */
    int latency_calibrated;
    double vk_init_ms;
    double nufft_cold_compile_ms;
    double nufft_warm_load_ms;
    double eval_cold_compile_ms;
    double eval_warm_load_ms;
    double readback_ms;
    double readback_gb_s;
    int eval_waves_per_cu;
    char pipe_cache_file[128];
} offload_vk_device_tuning_t;

static inline int offload_vk_spares_path(char *out, size_t out_sz) {
    const char *home = getenv("HOME");
    if (!home || home[0] == '\0') return -1;
    int n = snprintf(out, out_sz, "%s/.ihsnpeaks/vulkan_spares.conf", home);
    return (n > 0 && (size_t)n < out_sz) ? 0 : -1;
}

/* Fast check (no Vulkan init!) whether the saved VkPipelineCache binary exists on disk
 * and carries a valid VkPipelineCacheHeaderVersionOne headerSize/headerVersion prefix. */
static inline bool offload_vk_pipe_cache_exists_valid(const char *pipe_cache_file) {
    if (!pipe_cache_file || pipe_cache_file[0] == '\0' || strcmp(pipe_cache_file, "-") == 0) return false;
    const char *home = getenv("HOME");
    if (!home || home[0] == '\0') return false;
    char path[640];
    int n = snprintf(path, sizeof(path), "%s/.ihsnpeaks/%s", home, pipe_cache_file);
    if (n <= 0 || (size_t)n >= sizeof(path)) return false;
    FILE *fp = fopen(path, "rb");
    if (!fp) return false;
    uint32_t hdr[2] = {0u, 0u};
    bool ok = (fread(hdr, sizeof(uint32_t), 2u, fp) == 2u) && (hdr[0] >= 32u) && (hdr[1] == 1u);
    fclose(fp);
    return ok;
}

static inline bool offload_vk_parse_tuning_line(const char *val_str, offload_vk_device_tuning_t *out) {
    if (!val_str || !out) return false;
    memset(out, 0, sizeof(*out));
    int opt_s = 0, auto_ok = 1;
    unsigned long long min_aov = 0ULL, min_ihs = 0ULL;
    unsigned int max_m = 20000U;
    double ratio = 8.0;
    int ev_cal = 0, bls_sp = -1, gb_sp = -1, ev_auto = 0;
    double bls_rat = 0.0, gb_rat = 0.0;
    double vk_init = 0.0, nc_ms = 0.0, nw_ms = 0.0, ec_ms = 0.0, ew_ms = 0.0, rb_ms = 0.0, rb_gbs = 0.0;
    int ew_waves = 0;
    char pcache[128] = "-";
    double gs_ratio = 0.0;
    unsigned bls_rm = 0xEu, gb_rm = 0xEu; /* default: m3/m4/m6 on GPU, m2 on CPU */
    int nf = sscanf(val_str, "%d|%llu|%llu|%u|%lf|%d|%d|%lf|%lf|%d|%d|%d|%lf|%lf|%lf|%lf|%lf|%lf|%lf|%d|%127[^|\r\n]|%lf|%x|%x", &opt_s, &min_aov, &min_ihs,
                    &max_m, &ratio, &auto_ok, &ev_cal, &bls_rat, &gb_rat, &bls_sp, &gb_sp, &ev_auto, &vk_init, &nc_ms, &nw_ms, &ec_ms, &ew_ms, &rb_ms, &rb_gbs,
                    &ew_waves, pcache, &gs_ratio, &bls_rm, &gb_rm);
    if (nf < 6) return false;
    out->optimal_streams = (opt_s >= 1 && opt_s <= 32) ? opt_s : 0;
    out->min_spares_work_aov = (uint64_t)min_aov;
    out->min_spares_work_ihs = (uint64_t)min_ihs;
    out->max_spares_M = (uint32_t)max_m;
    out->gpu_vs_cpu_ratio = (ratio > 0.05) ? ratio : 8.0;
    out->gpu_spares_vs_cpu_ratio = (nf >= 22 && gs_ratio > 0.05) ? gs_ratio : out->gpu_vs_cpu_ratio;
    out->auto_offload = auto_ok ? 1 : 0;
    out->eval_calibrated = (nf >= 12 && ev_cal != 0) ? 1 : 0;
    out->bls_gpu_vs_cpu_ratio = (nf >= 12 && bls_rat > 0.0) ? bls_rat : 0.0;
    out->gb_gpu_vs_cpu_ratio = (nf >= 12 && gb_rat > 0.0) ? gb_rat : 0.0;
    out->bls_spares_beneficial = (nf >= 12) ? bls_sp : -1;
    out->gb_spares_beneficial = (nf >= 12) ? gb_sp : -1;
    out->eval_auto_offload = (nf >= 12 && ev_auto != 0) ? 1 : 0;
    out->bls_refine_mask = (nf >= 23) ? (bls_rm & 0xFu) : 0xEu;
    out->gb_refine_mask = (nf >= 24) ? (gb_rm & 0xFu) : 0xEu;
    if (nf >= 19) {
        out->latency_calibrated = 1;
        out->vk_init_ms = (vk_init >= 0.0) ? vk_init : 0.0;
        out->nufft_cold_compile_ms = (nc_ms >= 0.0) ? nc_ms : 0.0;
        out->nufft_warm_load_ms = (nw_ms >= 0.0) ? nw_ms : 0.0;
        out->eval_cold_compile_ms = (ec_ms >= 0.0) ? ec_ms : 0.0;
        out->eval_warm_load_ms = (ew_ms >= 0.0) ? ew_ms : 0.0;
        out->readback_ms = (rb_ms >= 0.0) ? rb_ms : 0.0;
        out->readback_gb_s = (rb_gbs > 0.0) ? rb_gbs : 0.0;
    }
    if (nf >= 20) out->eval_waves_per_cu = ew_waves;
    if (nf >= 21 && strcmp(pcache, "-") != 0) {
        snprintf(out->pipe_cache_file, sizeof(out->pipe_cache_file), "%.127s", pcache);
    }
    return true;
}

static inline bool offload_vk_load_device_tuning(const char *dev_name, offload_vk_device_tuning_t *out) {
    if (!dev_name || dev_name[0] == '\0' || !out) return false;
    char path[512];
    if (offload_vk_spares_path(path, sizeof(path)) != 0) return false;
    FILE *f = fopen(path, "r");
    if (!f) return false;
    char line[1024];
    bool found = false;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        char *p1 = strchr(line, '|');
        if (!p1) continue;
        *p1 = '\0';
        if (strcmp(line, dev_name) != 0) continue;
        if (offload_vk_parse_tuning_line(p1 + 1, out)) {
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

    char kept[32][1024];
    int n_kept = 0;
    FILE *fr = fopen(path, "r");
    if (fr) {
        char line[1024];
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
    fprintf(fw, "# ihsnpeaks vulkan device tuning (streams, spares, GB/BLS calibration, compile & readout latencies)\n");
    fprintf(fw,
            "# device_name|streams|min_aov|min_ihs|max_M|ratio|auto|eval_cal|bls_rat|gb_rat|bls_sp|gb_sp|eval_auto|"
            "init_ms|nufft_cold_ms|nufft_warm_ms|eval_cold_ms|eval_warm_ms|rb_ms|rb_gbs|eval_waves|pipe_cache|gs_ratio|bls_rm|gb_rm\n");
    for (int i = 0; i < n_kept; ++i) fprintf(fw, "%s\n", kept[i]);
    const char *pcache = (t->pipe_cache_file[0] != '\0') ? t->pipe_cache_file : "-";
    double gs_rat = (t->gpu_spares_vs_cpu_ratio > t->gpu_vs_cpu_ratio) ? t->gpu_spares_vs_cpu_ratio : t->gpu_vs_cpu_ratio;
    fprintf(fw, "%s|%d|%" PRIu64 "|%" PRIu64 "|%u|%.2f|%d|%d|%.2f|%.2f|%d|%d|%d|%.2f|%.2f|%.2f|%.2f|%.2f|%.3f|%.2f|%d|%s|%.2f|%x|%x\n", dev_name,
            t->optimal_streams, t->min_spares_work_aov, t->min_spares_work_ihs, t->max_spares_M, t->gpu_vs_cpu_ratio, t->auto_offload ? 1 : 0,
            t->eval_calibrated ? 1 : 0, t->bls_gpu_vs_cpu_ratio, t->gb_gpu_vs_cpu_ratio, t->bls_spares_beneficial, t->gb_spares_beneficial,
            t->eval_auto_offload ? 1 : 0, t->vk_init_ms, t->nufft_cold_compile_ms, t->nufft_warm_load_ms, t->eval_cold_compile_ms, t->eval_warm_load_ms,
            t->readback_ms, t->readback_gb_s, t->eval_waves_per_cu, pcache, gs_rat, t->bls_refine_mask & 0xFu, t->gb_refine_mask & 0xFu);
    fclose(fw);
    return 0;
}

static inline int offload_vk_generate_device_cache(int device_id, int level) {
    if (offload_vk_runtime_disabled_by_env()) return -1;
    return ihs_vk_generate_device_cache(device_id, level);
}

static inline int offload_vk_measure_device_latencies(int device_id, VkCDeviceLatencyInfo *out) {
    if (offload_vk_runtime_disabled_by_env()) return -1;
    return ihs_vk_measure_device_latencies(device_id, out);
}

static inline int offload_vk_set_device_streams(int device_id, int n_streams) {
    if (offload_vk_runtime_disabled_by_env()) return -1;
    return ihs_vk_set_device_streams(device_id, n_streams);
}

static inline int offload_vk_query_eval_fp64(int device_id) {
    if (offload_vk_runtime_disabled_by_env()) return 0;
    return ihs_vk_query_eval_fp64(device_id);
}

static inline double offload_vk_estimate_cpu_sec(const parameters *params, const cpu_scaling_cache_t *csc) {
    if (!params) return 0.0;
    const size_t n_targets = kv_size(params->targets);
    if (n_targets == 0U) return 0.0;

    if (params->mode >= 3) {
        double M = (params->avgLen > 0U) ? (double)params->avgLen : (double)params->maxLen;
        double nfreq = (double)params->maxFreqCount;
        double os = (params->oversamplingFactor >= 2.0f) ? (double)params->oversamplingFactor : 2.0;
        double evals_per_target = nfreq;
        if (params->mode == 3) {
            evals_per_target = nfreq / os;
        } else if (params->mode == 4) {
            evals_per_target = (nfreq / os) * 25.0;
        } else if (params->mode == 5) {
            evals_per_target = nfreq;
        } else if (params->mode == 6) {
            evals_per_target = nfreq * (1.0 + 25.0 / os);
        }
        if (params->gbEvalMode == GB_EVAL_BLS) {
            double eff_w = (params->blsWidthCount == 0) ? fmax(1.0, (params->blsMaxRelWidth - params->blsMinRelWidth) * M * 0.25)
                                                        : (double)(params->blsWidthCount > 0 ? params->blsWidthCount : 10);
            double rate = (csc && csc->cpu_bls_pts_per_s > 1e3) ? csc->cpu_bls_pts_per_s : 1.0e9;
            return ((double)n_targets * M * evals_per_target * eff_w) / rate;
        } else {
            double rate = (csc && csc->cpu_gb_pts_per_s > 1e3) ? csc->cpu_gb_pts_per_s : 2.0e8;
            return ((double)n_targets * M * evals_per_target) / rate;
        }
    }

    double cpu_lc_per_s = (csc && csc->cpu_lc_per_s > 1.0) ? csc->cpu_lc_per_s : 300.0;
    const double ref_work = 1125000.0; /* M=500, N=250k, d=3, AoV calibration point */
    double work = (double)batch_spares_work_score(params);
    if (work < 1.0) work = 1.0;
    double method_scale = params_may_use_aov(params) ? 1.0 : 0.35;
    return (double)n_targets * (work / ref_work) * method_scale / cpu_lc_per_s;
}

static inline bool offload_vk_hybrid_eval_available(const parameters *params) {
    if (!params || !mode_uses_direct_eval_grid(params->mode)) return false;
    if (params->idle || params->sweepObserver) return false;
    const char *no_sp = getenv("IHSNPEAKS_NO_SPARES");
    if (no_sp && no_sp[0] != '\0' && strcmp(no_sp, "0") != 0) return false;
    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    int eff = (params->jobs > 0 && params->jobs < ncpu) ? params->jobs : (int)ncpu;
    return eff >= 4;
}

/* Latency-aware cost model comparing predicted wall-clock time on GPU (or GPU+CPU hybrid)
 * including real measured Vulkan init, SPIR-V compile/cached-load, and readback latencies
 * against CPU-only execution. Returns predicted speedup (>1.08 means GPU offload wins). */
static inline double offload_vk_device_predicted_speedup(const parameters *params, const offload_vk_device_tuning_t *tun, bool has_tun, bool is_discrete,
                                                         double cpu_sec) {
    if (!params || !(cpu_sec > 0.0)) return 0.0;
    const bool is_eval = (params->mode >= 3);
    const bool hybrid = is_eval && offload_vk_hybrid_eval_available(params);
    const double n_targets = (double)kv_size(params->targets);

    double ratio = 0.0;
    if (is_eval) {
        if (!has_tun || !tun->eval_calibrated) return 0.0;
        ratio = (params->gbEvalMode == GB_EVAL_BLS) ? tun->bls_gpu_vs_cpu_ratio : tun->gb_gpu_vs_cpu_ratio;
        if (hybrid) {
            if (ratio < 0.15) return 0.0; /* Avoid activating tiny iGPUs that add overhead without meaningful share */
        } else {
            if (ratio < 0.85) return 0.0;
        }
    } else {
        if (!is_discrete && has_tun && tun->auto_offload == 0) return 0.0;
        ratio = (has_tun && tun->gpu_vs_cpu_ratio > 0.05) ? tun->gpu_vs_cpu_ratio : (is_discrete ? 6.0 : 0.5);
        /* For batch m0 with calibrated spares or batch m1/m2 (where CPU cores run concurrent
         * peak reevaluation alongside GPU NuFFT sweeps), account for combined GPU+CPU throughput! */
        if (has_tun && n_targets > 1.0 && !params->idle) {
            bool m0_spares_active = false;
            if (params->mode == 0) {
                uint32_t m_cap = (tun->max_spares_M > 0U) ? tun->max_spares_M : 20000U;
                uint64_t thr = params_may_use_aov(params) ? tun->min_spares_work_aov : tun->min_spares_work_ihs;
                m0_spares_active = (params->avgLen < m_cap) && (thr != UINT64_MAX) && (batch_spares_work_score(params) >= thr);
            }
            if ((m0_spares_active || params->mode >= 1) && tun->gpu_spares_vs_cpu_ratio > ratio) {
                ratio = tun->gpu_spares_vs_cpu_ratio;
            }
        }
    }

    bool cache_warm = has_tun && offload_vk_pipe_cache_exists_valid(tun->pipe_cache_file);
    double init_ms = (has_tun && tun->latency_calibrated && tun->vk_init_ms > 0.0) ? tun->vk_init_ms : 45.0;
    double comp_ms = 0.0;
    if (has_tun && tun->latency_calibrated) {
        if (is_eval) {
            comp_ms = cache_warm ? tun->eval_warm_load_ms : tun->eval_cold_compile_ms;
        } else {
            comp_ms = cache_warm ? tun->nufft_warm_load_ms : tun->nufft_cold_compile_ms;
        }
    } else {
        comp_ms = cache_warm ? 20.0 : (is_eval ? 180.0 : 140.0);
    }
    double rb_ms = (has_tun && tun->latency_calibrated && tun->readback_ms > 0.0) ? tun->readback_ms : 0.25;
    double rb_gbs = (has_tun && tun->latency_calibrated && tun->readback_gb_s > 0.1) ? tun->readback_gb_s : 8.0;
    double grid_xfer_ms = params->spectrum ? (n_targets * (double)params->maxFreqCount * 4.0 / (rb_gbs * 1e6)) : 0.0;
    double overhead_s = (init_ms + comp_ms + n_targets * rb_ms + grid_xfer_ms) / 1000.0;

    double pred_s = hybrid ? (overhead_s + cpu_sec / (1.0 + ratio)) : (overhead_s + cpu_sec / ratio);
    if (!(pred_s > 1e-9)) return 0.0;
    return cpu_sec / pred_s;
}

static inline bool offload_vk_auto_should_offload(const parameters *params) {
    if (!params) return false;
    cpu_scaling_cache_t csc;
    bool has_csc = cpu_scaling_cache_load(&csc);

    /* For m3-m6, stay on CPU until --generate calibrates CPU & GPU throughput + latencies. */
    if (params->mode >= 3) {
        if (!has_csc) return false;
        double rate = (params->gbEvalMode == GB_EVAL_BLS) ? csc.cpu_bls_pts_per_s : csc.cpu_gb_pts_per_s;
        if (!(rate > 1e3)) return false;
    }

    double cpu_sec = offload_vk_estimate_cpu_sec(params, has_csc ? &csc : NULL);
    if (!(cpu_sec > 0.0)) return false;

    /* Fast pre-Vulkan cost check against calibrated devices in ~/.ihsnpeaks/vulkan_spares.conf
     * so short runs never even load libvulkan.so when startup + compile + readout won't pay off! */
    char path[512];
    if (offload_vk_spares_path(path, sizeof(path)) == 0) {
        FILE *f = fopen(path, "r");
        if (f) {
            char line[1024];
            bool saw_entry = false;
            bool any_beneficial = false;
            while (fgets(line, sizeof(line), f)) {
                if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
                char *p1 = strchr(line, '|');
                if (!p1) continue;
                offload_vk_device_tuning_t tun;
                if (!offload_vk_parse_tuning_line(p1 + 1, &tun)) continue;
                saw_entry = true;
                double sp = offload_vk_device_predicted_speedup(params, &tun, true, tun.auto_offload != 0, cpu_sec);
                if (sp >= 1.08) {
                    any_beneficial = true;
                    break;
                }
            }
            fclose(f);
            if (saw_entry) return any_beneficial;
        }
    }

    /* Uncalibrated fallback (no vulkan_spares.conf yet): m3-m6 stays on CPU; m0-m2 uses conservative
     * cold-startup cost inequality assuming typical discrete GPU (~250 ms startup + compile). */
    if (params->mode >= 3) return false;
    if (kv_size(params->targets) <= 1U && (!has_csc || csc.cpu_lc_per_s <= 1.0)) return false;
    return (0.25 + cpu_sec / 6.0) < (cpu_sec * 0.92);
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
    dst->gpu_spares_vs_cpu_ratio = 8.0;
    dst->eval_calibrated = 0;
    dst->bls_gpu_vs_cpu_ratio = 0.0;
    dst->gb_gpu_vs_cpu_ratio = 0.0;
    dst->bls_spares_beneficial = -1;
    dst->gb_spares_beneficial = -1;
    dst->bls_refine_mask = 0xEu;
    dst->gb_refine_mask = 0xEu;

    offload_vk_device_tuning_t tun;
    if (offload_vk_load_device_tuning(info->name, &tun)) {
        if (tun.optimal_streams > 0) dst->optimal_streams = tun.optimal_streams;
        dst->min_spares_work_aov = tun.min_spares_work_aov;
        dst->min_spares_work_ihs = tun.min_spares_work_ihs;
        dst->max_spares_M = (tun.max_spares_M > 0U) ? tun.max_spares_M : 20000U;
        dst->gpu_vs_cpu_ratio = tun.gpu_vs_cpu_ratio;
        dst->gpu_spares_vs_cpu_ratio = (tun.gpu_spares_vs_cpu_ratio > 0.05) ? tun.gpu_spares_vs_cpu_ratio : tun.gpu_vs_cpu_ratio;
        bool any_spares = (tun.min_spares_work_aov != UINT64_MAX) || (tun.min_spares_work_ihs != UINT64_MAX);
        dst->spares_beneficial = any_spares ? 1 : -1;
        dst->eval_calibrated = tun.eval_calibrated;
        dst->bls_gpu_vs_cpu_ratio = tun.bls_gpu_vs_cpu_ratio;
        dst->gb_gpu_vs_cpu_ratio = tun.gb_gpu_vs_cpu_ratio;
        dst->bls_spares_beneficial = tun.bls_spares_beneficial;
        dst->gb_spares_beneficial = tun.gb_spares_beneficial;
        dst->bls_refine_mask = tun.bls_refine_mask;
        dst->gb_refine_mask = tun.gb_refine_mask;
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
    if (params->mode < 0 || params->mode > 6) return 0;
    /* --norm l1 GBLS in m3/m4/m6 uses CPU IRLS; in m5 the L2 grid still runs on GPU and L1 refinement runs on CPU. */
    if (params->norm == NORM_L1 && params->gbEvalMode == GB_EVAL_GBLS && (params->mode == 3 || params->mode == 4 || params->mode == 6)) {
        return 0;
    }
    if (params->offloadMode == OFFLOAD_MODE_OFF) return 0;
    if (offload_vk_runtime_disabled_by_env()) return 0;
    /* In auto mode, skip loading Vulkan entirely for tiny workloads or uncalibrated m3-m6. */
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
        /* Multi-GPU latency-aware auto selection:
         * 1. Evaluate every detected GPU via the real init+compile+readout cost model.
         * 2. Never mix a weak iGPU alongside a discrete GPU (prevents severe batch tail stalls).
         * 3. Only include secondary GPUs with >= 35% of the fastest selected GPU's throughput
         *    (scales cleanly across dual RTX 5090 / multi-dGPU hosts without stalling on slow cards). */
        cpu_scaling_cache_t csc;
        bool has_csc = cpu_scaling_cache_load(&csc);
        double cpu_sec = offload_vk_estimate_cpu_sec(params, has_csc ? &csc : NULL);

        VkCDeviceInfo cand_info[32];
        double cand_ratio[32];
        int n_cand = 0;
        bool has_good_discrete = false;
        double best_ratio = 0.0;

        for (int i = 0; i < total && n_cand < 32; ++i) {
            VkCDeviceInfo info;
            memset(&info, 0, sizeof(info));
            if (ihs_vk_device_info(i, &info) != 0 || !info.is_gpu) continue;
            if (params->gridPrecision == GRID_PRECISION_FP16 && !info.has_fp16) continue;
            offload_vk_device_tuning_t tun;
            bool has_tun = offload_vk_load_device_tuning(info.name, &tun);
            double dev_ratio = 0.0;
            if (params->mode >= 3) {
                if (!has_tun || !tun.eval_calibrated) continue;
                dev_ratio = (params->gbEvalMode == GB_EVAL_BLS) ? tun.bls_gpu_vs_cpu_ratio : tun.gb_gpu_vs_cpu_ratio;
                if (!info.is_discrete_gpu && dev_ratio < 0.35) continue;
                double sp = offload_vk_device_predicted_speedup(params, &tun, true, info.is_discrete_gpu != 0, cpu_sec);
                if (sp < 1.08) continue;
            } else {
                if (!info.is_discrete_gpu && (!has_tun || tun.auto_offload == 0)) continue;
                dev_ratio = (has_tun && tun.gpu_vs_cpu_ratio > 0.05) ? tun.gpu_vs_cpu_ratio : (info.is_discrete_gpu ? 6.0 : 0.5);
                if (has_tun) {
                    double sp = offload_vk_device_predicted_speedup(params, &tun, true, info.is_discrete_gpu != 0, cpu_sec);
                    if (sp < 1.08) continue;
                }
            }
            cand_info[n_cand] = info;
            cand_ratio[n_cand] = dev_ratio;
            n_cand++;
            if (info.is_discrete_gpu) has_good_discrete = true;
            if (dev_ratio > best_ratio) best_ratio = dev_ratio;
        }

        for (int c = 0; c < n_cand && out_n < max_devs; ++c) {
            if (has_good_discrete && !cand_info[c].is_discrete_gpu) continue;
            if (best_ratio > 0.0 && cand_ratio[c] < best_ratio * 0.35) continue;
            offload_vk_fill_desc(&cand_info[c], topo, &out_devs[out_n++]);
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

static inline VkCEvalConfig offload_vk_build_eval_cfg(const parameters *params, const buffer_t *buffer, double df, float threshold, bool do_binsearch,
                                                      bool want_grid) {
    VkCEvalConfig ecfg;
    memset(&ecfg, 0, sizeof(ecfg));
    if (params->gbEvalMode == GB_EVAL_BLS) {
        ecfg.method = 2; /* VK_EVAL_METHOD_BLS */
        int w_min = 1, w_max = 1;
        bls_width_bounds(params, (int)buffer->n, &w_min, &w_max);
        sort_mode_t sm = sort_resolve_bls(params->sortMode, buffer->n, w_min);
        ecfg.sort_bits = (int)sort_mode_bits(sm);
    } else {
        ecfg.method = (params->gbEvalMode == GB_EVAL_GBAW) ? 1 : 0;
        int r = gb_convolution_radius(buffer->n, params->gbAlpha);
        sort_mode_t sm = sort_resolve_gb(params->sortMode, buffer->n, r);
        ecfg.sort_bits = (int)sort_mode_bits(sm);
    }
    ecfg.gb_alpha = params->gbAlpha;
    ecfg.gb_clamp = params->gbClamp;
    ecfg.bls_min_rel_width = params->blsMinRelWidth;
    ecfg.bls_max_rel_width = params->blsMaxRelWidth;
    ecfg.bls_width_count = params->blsWidthCount;
    ecfg.threshold = threshold;
    ecfg.oversampling = params->oversamplingFactor;
    ecfg.df_step = df;
    ecfg.max_peaks = (params->npeaks > 0) ? params->npeaks : 10;
    ecfg.want_grid = want_grid ? 1 : 0;
    ecfg.do_binsearch = do_binsearch ? 1 : 0;
    return ecfg;
}

static inline int offload_vk_run_eval_grid(void *user_ctx, int device_id, buffer_t *buffer, const parameters *params, double fmin, double fstep, uint32_t nfreq,
                                           double df, float threshold, bool do_binsearch, bool want_grid) {
    (void)user_ctx;
    if (!buffer || !params || nfreq == 0U) return 0;
    const int M = (int)buffer->n;
    if (M <= 2) {
        buffer->nPeaks = 0;
        if (want_grid && buffer_ensure_power(buffer, (size_t)nfreq + 1U)) memset(buffer->power, 0, (size_t)nfreq * sizeof(float));
        return 0;
    }
    if (want_grid && !buffer_ensure_power(buffer, (size_t)nfreq + 1U)) return -1;

    static _Thread_local VkCEvalPeakOut *tls_epk_buf = NULL;
    static _Thread_local size_t tls_epk_cap = 0;
    int max_peaks = (params->npeaks > 0) ? params->npeaks : 10;
    if ((size_t)max_peaks > tls_epk_cap) {
        VkCEvalPeakOut *nb = (VkCEvalPeakOut *)realloc(tls_epk_buf, (size_t)max_peaks * sizeof(VkCEvalPeakOut));
        if (!nb) return -1;
        tls_epk_buf = nb;
        tls_epk_cap = (size_t)max_peaks;
    }

    VkCEvalConfig ecfg = offload_vk_build_eval_cfg(params, buffer, df, threshold, do_binsearch, want_grid);
    int out_n = 0, overflow = 0;
    int rc = ihs_vk_run_eval_grid(buffer->x, buffer->y, M, fmin, fstep, (int)nfreq, &ecfg, device_id, want_grid ? buffer->power : NULL,
                                  (params->npeaks > 0) ? tls_epk_buf : NULL, &out_n, &overflow);
    if (rc == -10) return -10; /* Tiny-M wrap fallback to CPU */
    if (rc == -4) {
        buffer->nPeaks = 0;
        if (want_grid) memset(buffer->power, 0, (size_t)nfreq * sizeof(float));
        return 0;
    }
    if (rc != 0) {
        fprintf(stderr, "Vulkan GB/BLS direct grid error (device %d, rc=%d): %s\n", device_id, rc, ihs_vk_last_error());
        return rc;
    }
    if (params->npeaks > 0) {
        int lim = (out_n > params->npeaks) ? params->npeaks : out_n;
        for (int i = 0; i < lim; ++i) {
            buffer->peaks[i].freq = tls_epk_buf[i].freq;
            buffer->peaks[i].p = tls_epk_buf[i].p;
            buffer->peaks[i].amp = tls_epk_buf[i].amp;
            buffer->peaks[i].r2 = tls_epk_buf[i].r2;
            buffer->peaks[i].width = tls_epk_buf[i].width;
        }
        buffer->nPeaks = (uint32_t)lim;
    } else {
        buffer->nPeaks = 0;
    }
    return 0;
}

static inline int offload_vk_run_nufft_eval_peaks(void *user_ctx, int device_id, buffer_t *buffer, const parameters *params, double fmin, double fstep,
                                                  uint32_t nfreq, double df, float threshold, int top_n_before_eval, bool use_aov, bool do_binsearch,
                                                  bool want_grid) {
    if (!buffer || !params || nfreq == 0U) return 0;
    const offload_vk_ctx_t *vctx = (const offload_vk_ctx_t *)user_ctx;
    const bool fp16 = vctx ? vctx->use_fp16 : false;
    const int M = (int)buffer->n;
    const int degree = (int)buffer->terms;
    if (M < 2 * degree + 2) {
        buffer->nPeaks = 0;
        if (want_grid && buffer_ensure_power(buffer, (size_t)nfreq + 1U)) memset(buffer->power, 0, (size_t)nfreq * sizeof(float));
        return 0;
    }
    if (want_grid && !buffer_ensure_power(buffer, (size_t)nfreq + 1U)) return -1;

    static _Thread_local float *tls_dy_m34 = NULL;
    static _Thread_local size_t tls_dy_m34_cap = 0;
    static _Thread_local VkCEvalPeakOut *tls_epk_m34 = NULL;
    static _Thread_local size_t tls_epk_m34_cap = 0;

    const float *dy_ptr = buffer->dy;
    if (params->epsilon > 0.0f) {
        if ((size_t)M > tls_dy_m34_cap) {
            size_t nc = (size_t)M + ((size_t)M >> 1);
            float *nb = (float *)realloc(tls_dy_m34, nc * sizeof(float));
            if (!nb) return -1;
            tls_dy_m34 = nb;
            tls_dy_m34_cap = nc;
        }
        const float eps = params->epsilon;
        for (int i = 0; i < M; ++i) {
            float d = buffer->dy[i];
            tls_dy_m34[i] = sqrtf(d * d + eps);
        }
        dy_ptr = tls_dy_m34;
    }

    int max_peaks = (params->npeaks > 0) ? params->npeaks : 10;
    if ((size_t)max_peaks > tls_epk_m34_cap) {
        VkCEvalPeakOut *nb = (VkCEvalPeakOut *)realloc(tls_epk_m34, (size_t)max_peaks * sizeof(VkCEvalPeakOut));
        if (!nb) return -1;
        tls_epk_m34 = nb;
        tls_epk_m34_cap = (size_t)max_peaks;
    }

    const int backend = (params->gridMode == NUFFT1_PSWF21) ? 2 : 1;
    const statistic_type_t stat = target_statistic(buffer, params);
    int norm = use_aov ? ((stat == STATISTIC_BAYES) ? 3 : 0) : ((stat == STATISTIC_CORRECTED) ? 6 : 5);
    VkCEvalConfig ecfg = offload_vk_build_eval_cfg(params, buffer, df, (top_n_before_eval > 0) ? threshold : -3.4e38f, do_binsearch, want_grid);
    ecfg.top_n_before_eval = top_n_before_eval;
    int out_n = 0, overflow = 0;
    int rc = ihs_vk_run_nufft_eval_peaks(fp16, use_aov, buffer->x, buffer->y, dy_ptr, M, fmin, fstep, (int)nfreq, degree, backend, norm, &ecfg, device_id,
                                         want_grid ? buffer->power : NULL, tls_epk_m34, &out_n, &overflow);
    if (rc == -10) return -10;
    if (rc == -4) {
        buffer->nPeaks = 0;
        if (want_grid) memset(buffer->power, 0, (size_t)nfreq * sizeof(float));
        return 0;
    }
    if (rc != 0) {
        fprintf(stderr, "Vulkan m3/m4 NuFFT+eval error (device %d, rc=%d): %s\n", device_id, rc, ihs_vk_last_error());
        return rc;
    }
    if (params->npeaks > 0) {
        int lim = (out_n > params->npeaks) ? params->npeaks : out_n;
        for (int i = 0; i < lim; ++i) {
            buffer->peaks[i].freq = tls_epk_m34[i].freq;
            buffer->peaks[i].p = tls_epk_m34[i].p;
            buffer->peaks[i].amp = tls_epk_m34[i].amp;
            buffer->peaks[i].r2 = tls_epk_m34[i].r2;
            buffer->peaks[i].width = tls_epk_m34[i].width;
        }
        buffer->nPeaks = (uint32_t)lim;
    } else {
        buffer->nPeaks = 0;
    }
    return 0;
}

static inline unsigned offload_vk_resolve_refine_mask(const parameters *params, const offload_device_desc_t *devs, int ndevs) {
    const char *env = getenv("IHSNPEAKS_VK_PEAK_REFINE");
    if (env && env[0] != '\0') {
        if (strcasecmp(env, "gpu") == 0 || strcmp(env, "1") == 0) return 0xFu;
        if (strcasecmp(env, "cpu") == 0 || strcmp(env, "0") == 0) return 0x0u;
    }
    if (params && devs && ndevs > 0) {
        return (params->gbEvalMode == GB_EVAL_BLS) ? devs[0].bls_refine_mask : devs[0].gb_refine_mask;
    }
    return 0xEu; /* default: m3/m4/m6 on GPU, m2 on CPU */
}

static inline offload_backend_ops_t offload_vk_make_ops(offload_vk_ctx_t *ctx, const parameters *params, bool use_gpu_peakscan, unsigned gpu_refine_mask) {
    ctx->use_fp16 = (params && params->gridPrecision == GRID_PRECISION_FP16);
    ctx->use_gpu_peakscan = use_gpu_peakscan;
    offload_backend_ops_t ops = {
        .run_sweep = offload_vk_run_sweep,
        .run_eval_grid = offload_vk_run_eval_grid,
        .run_nufft_eval_peaks = offload_vk_run_nufft_eval_peaks,
        .user_ctx = ctx,
        .returns_peaks = use_gpu_peakscan,
        .gpu_refine_mask = gpu_refine_mask,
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

static inline unsigned offload_vk_resolve_refine_mask(const parameters *params, const offload_device_desc_t *devs, int ndevs) {
    (void)params;
    (void)devs;
    (void)ndevs;
    return 0u;
}

static inline offload_backend_ops_t offload_vk_make_ops(offload_vk_ctx_t *ctx, const parameters *params, bool use_gpu_peakscan, unsigned gpu_refine_mask) {
    (void)ctx;
    (void)params;
    (void)use_gpu_peakscan;
    (void)gpu_refine_mask;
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

static inline int offload_vk_query_eval_fp64(int device_id) {
    (void)device_id;
    return 0;
}

static inline void ihs_vk_shutdown(void) {}

#endif /* IHSNPEAKS_HAS_VULKAN */

#endif /* IHSNPEAKS_OFFLOAD_VK_H */
