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
    /* Extended v3 hardware & GPU analytical model fields */
    char pci_bdf[24];      /* e.g. "0000:01:00.0" or "" */
    double d3cold_wake_ms; /* PCIe RTD3 wakeup penalty when runtime_status=suspended */
    double vram_gb_s;      /* measured device-local STREAM Copy bandwidth (GB/s) */
    double l2_mib;         /* effective GPU L2 cache size (MiB) */
    int smem_eval_max_M;   /* max M that fits in SMEM for eval_* (e.g. 4096) */
    int gpu_model_calibrated;
    double gpu_nufft_ns_elem;         /* GPU NuFFT spread+FFT effective ns / (n_exec * N_est) */
    double gpu_aov_d2_ns;             /* GPU AoV O(d^2) Levinson solve ns / (N_est * d^2) */
    double gpu_dispatch_us;           /* per-target GPU dispatch/sync floor (us) */
    double gpu_bls_smem_ns_pt;        /* GPU SMEM BLS ns / (M * nfreq * eff_w) */
    double gpu_bls_glob_csort_ns_pt;  /* GPU global 10-bit sort+prefix ns / (M * nfreq) */
    double gpu_bls_glob_rhsort_ns_pt; /* GPU global 16-bit sort+prefix ns / (M * nfreq) */
    double gpu_bls_glob_scan_ns_pt_w; /* GPU global BLS scan ns / (M * nfreq * eff_w) */
    double gpu_gb_smem_ns_pt;         /* GPU SMEM GB ns / (M * nfreq) */
    double gpu_gb_glob_csort_ns_pt;   /* GPU global 10-bit GB ns / (M * nfreq) */
    double gpu_gb_glob_rhsort_ns_pt;  /* GPU global 16-bit GB ns / (M * nfreq) */
} offload_vk_device_tuning_t;

typedef struct {
    double cpu_sec;
    double gpu_only_exec_sec;
    double gpu_exec_sec;
    double gpu_overhead_sec;
    double gpu_total_sec;
    double predicted_speedup;
    double est_nfreq;
    bool pci_suspended;
    bool cache_warm;
    bool gpu_vram_walled;
    bool gpu_host_walled;
    bool hybrid_active;
} offload_vk_cost_report_t;

static inline bool offload_vk_pci_bdf_is_suspended(const char *pci_bdf) {
    if (!pci_bdf || pci_bdf[0] == '\0' || strcmp(pci_bdf, "-") == 0) return false;
#    if defined(__linux__)
    char path[160], buf[64];
    int n = snprintf(path, sizeof(path), "/sys/bus/pci/devices/%.32s/power/runtime_status", pci_bdf);
    if (n <= 0 || (size_t)n >= sizeof(path)) return false;
    FILE *fp = fopen(path, "r");
    if (!fp) return false;
    bool susp = false;
    if (fgets(buf, sizeof(buf), fp)) {
        susp = (strncmp(buf, "suspended", 9) == 0 || strncmp(buf, "suspending", 10) == 0);
    }
    fclose(fp);
    return susp;
#    else
    (void)pci_bdf;
    return false;
#    endif
}

static inline bool offload_vk_pci_bdf_has_auto_pm(const char *pci_bdf) {
    if (!pci_bdf || pci_bdf[0] == '\0' || strcmp(pci_bdf, "-") == 0) return false;
#    if defined(__linux__)
    char path[160], buf[64];
    int n = snprintf(path, sizeof(path), "/sys/bus/pci/devices/%.32s/power/control", pci_bdf);
    if (n <= 0 || (size_t)n >= sizeof(path)) return false;
    FILE *fp = fopen(path, "r");
    if (!fp) return false;
    bool is_auto = false;
    if (fgets(buf, sizeof(buf), fp)) {
        is_auto = (strncmp(buf, "auto", 4) == 0);
    }
    fclose(fp);
    return is_auto;
#    else
    (void)pci_bdf;
    return false;
#    endif
}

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
    char bdf[24] = "-";
    double d3_ms = 0.0, vram_gbs = 0.0, l2_mib = 0.0;
    int smem_m = 4096;
    double g_nufft = 0.0, g_aov2 = 0.0, g_disp = 0.0;
    double g_bsm = 0.0, g_bcs = 0.0, g_brh = 0.0, g_bsc = 0.0, g_gsm = 0.0, g_gcs = 0.0, g_grh = 0.0;
    int nf = sscanf(val_str,
                    "%d|%llu|%llu|%u|%lf|%d|%d|%lf|%lf|%d|%d|%d|%lf|%lf|%lf|%lf|%lf|%lf|%lf|%d|%127[^|\r\n]|%lf|%x|%x|"
                    "%23[^|\r\n]|%lf|%lf|%lf|%d|%lf|%lf|%lf|%lf|%lf|%lf|%lf|%lf|%lf|%lf",
                    &opt_s, &min_aov, &min_ihs, &max_m, &ratio, &auto_ok, &ev_cal, &bls_rat, &gb_rat, &bls_sp, &gb_sp, &ev_auto, &vk_init, &nc_ms, &nw_ms,
                    &ec_ms, &ew_ms, &rb_ms, &rb_gbs, &ew_waves, pcache, &gs_ratio, &bls_rm, &gb_rm, bdf, &d3_ms, &vram_gbs, &l2_mib, &smem_m, &g_nufft, &g_aov2,
                    &g_disp, &g_bsm, &g_bcs, &g_brh, &g_bsc, &g_gsm, &g_gcs, &g_grh);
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
    if (nf >= 25 && strcmp(bdf, "-") != 0) {
        snprintf(out->pci_bdf, sizeof(out->pci_bdf), "%.23s", bdf);
    }
    if (nf >= 26) out->d3cold_wake_ms = (d3_ms >= 0.0) ? d3_ms : 0.0;
    if (nf >= 27) out->vram_gb_s = (vram_gbs > 0.0) ? vram_gbs : 0.0;
    if (nf >= 28) out->l2_mib = (l2_mib > 0.0) ? l2_mib : 0.0;
    if (nf >= 29) out->smem_eval_max_M = smem_m;
    if (nf >= 39 && g_nufft > 0.0) {
        out->gpu_model_calibrated = 1;
        out->gpu_nufft_ns_elem = g_nufft;
        out->gpu_aov_d2_ns = g_aov2;
        out->gpu_dispatch_us = g_disp;
        out->gpu_bls_smem_ns_pt = g_bsm;
        out->gpu_bls_glob_csort_ns_pt = g_bcs;
        out->gpu_bls_glob_rhsort_ns_pt = g_brh;
        out->gpu_bls_glob_scan_ns_pt_w = g_bsc;
        out->gpu_gb_smem_ns_pt = g_gsm;
        out->gpu_gb_glob_csort_ns_pt = g_gcs;
        out->gpu_gb_glob_rhsort_ns_pt = g_grh;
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
    fprintf(fw, "# ihsnpeaks vulkan device tuning v3 (streams, spares, GB/BLS calibration, latencies, PCIe D3cold & memory-wall model)\n");
    fprintf(fw,
            "# device_name|streams|min_aov|min_ihs|max_M|ratio|auto|eval_cal|bls_rat|gb_rat|bls_sp|gb_sp|eval_auto|"
            "init_ms|nufft_cold_ms|nufft_warm_ms|eval_cold_ms|eval_warm_ms|rb_ms|rb_gbs|eval_waves|pipe_cache|gs_ratio|bls_rm|gb_rm|"
            "pci_bdf|d3cold_ms|vram_gbs|l2_mib|smem_M|g_nufft|g_aov2|g_disp|g_bsm|g_bcs|g_brh|g_bsc|g_gsm|g_gcs|g_grh\n");
    for (int i = 0; i < n_kept; ++i) fprintf(fw, "%s\n", kept[i]);
    const char *pcache = (t->pipe_cache_file[0] != '\0') ? t->pipe_cache_file : "-";
    const char *bdf = (t->pci_bdf[0] != '\0') ? t->pci_bdf : "-";
    double gs_rat = (t->gpu_spares_vs_cpu_ratio > t->gpu_vs_cpu_ratio) ? t->gpu_spares_vs_cpu_ratio : t->gpu_vs_cpu_ratio;
    fprintf(fw,
            "%s|%d|%" PRIu64 "|%" PRIu64
            "|%u|%.2f|%d|%d|%.2f|%.2f|%d|%d|%d|%.2f|%.2f|%.2f|%.2f|%.2f|%.3f|%.2f|%d|%s|%.2f|%x|%x|"
            "%s|%.1f|%.2f|%.2f|%d|%.5f|%.5f|%.2f|%.6f|%.6f|%.6f|%.6f|%.6f|%.6f|%.6f\n",
            dev_name, t->optimal_streams, t->min_spares_work_aov, t->min_spares_work_ihs, t->max_spares_M, t->gpu_vs_cpu_ratio, t->auto_offload ? 1 : 0,
            t->eval_calibrated ? 1 : 0, t->bls_gpu_vs_cpu_ratio, t->gb_gpu_vs_cpu_ratio, t->bls_spares_beneficial, t->gb_spares_beneficial,
            t->eval_auto_offload ? 1 : 0, t->vk_init_ms, t->nufft_cold_compile_ms, t->nufft_warm_load_ms, t->eval_cold_compile_ms, t->eval_warm_load_ms,
            t->readback_ms, t->readback_gb_s, t->eval_waves_per_cu, pcache, gs_rat, t->bls_refine_mask & 0xFu, t->gb_refine_mask & 0xFu, bdf, t->d3cold_wake_ms,
            t->vram_gb_s, t->l2_mib, t->smem_eval_max_M, t->gpu_nufft_ns_elem, t->gpu_aov_d2_ns, t->gpu_dispatch_us, t->gpu_bls_smem_ns_pt,
            t->gpu_bls_glob_csort_ns_pt, t->gpu_bls_glob_rhsort_ns_pt, t->gpu_bls_glob_scan_ns_pt_w, t->gpu_gb_smem_ns_pt, t->gpu_gb_glob_csort_ns_pt,
            t->gpu_gb_glob_rhsort_ns_pt);
    fclose(fw);
    return 0;
}

static inline int offload_vk_generate_device_cache(int device_id, int level) {
    if (offload_vk_runtime_disabled_by_env()) return -1;
    return ihs_vk_generate_device_cache(device_id, level);
}

static inline int offload_vk_finalize_device_caches(const int *enabled_ids, int n_enabled) {
    if (offload_vk_runtime_disabled_by_env()) return -1;
    return ihs_vk_finalize_device_caches(enabled_ids, n_enabled);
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

static inline double offload_vk_est_target_nfreq(const parameters *params) {
    if (!params || params->maxFreqCount == 0U) return 1.0;
    const size_t n_targets = kv_size(params->targets);
    double nf = (double)params->maxFreqCount;
    /* In batch mode, metadata.h inflates maxFreqCount by sqrt(3) (Popoviciu upper bound)
     * solely to size buffers safely. Undo sqrt(3) for expected base frequency count. */
    if (n_targets > 1U || params->isList) {
        nf /= 1.7320508075688772;
    }
    return (nf >= 1.0) ? nf : 1.0;
}

static inline double offload_vk_lookup_cpu_fft_ns(const nufft1_scaling_t *sc, int block) {
    int lg = 4;
    while ((1 << lg) < block && lg < 24) ++lg;
    if (sc && sc->phys_valid) {
        int idx = lg - NUFFT1_FFT_LOG_MIN;
        if (idx < 0) idx = 0;
        if (idx < NUFFT1_FFT_TABLE_LEN && sc->fft_breadth_ns[idx] > 0.0) {
            return sc->fft_breadth_ns[idx];
        }
        if (idx >= NUFFT1_FFT_TABLE_LEN && sc->fft_breadth_ns[NUFFT1_FFT_TABLE_LEN - 1] > 0.0) {
            double top_b = (double)(1 << NUFFT1_FFT_LOG_MAX);
            double ratio = ((double)block / top_b) * ((double)(lg + 1) / (double)(NUFFT1_FFT_LOG_MAX + 1));
            return sc->fft_breadth_ns[NUFFT1_FFT_TABLE_LEN - 1] * ratio;
        }
    }
    /* Conservative uncalibrated fallback (~0.8 ns/elem/lane across VEC_LEN breadth lanes) */
    return (double)(2 * block) * (double)VEC_LEN * 0.85 * ((double)(lg + 1) / 10.0);
}

static inline double offload_vk_estimate_cpu_read_1target_ns(const parameters *params, const cpu_scaling_cache_t *csc, double M) {
    (void)params;
    double per_pt = (csc && csc->phys_model_valid && csc->read_ns_per_pt > 0.0) ? csc->read_ns_per_pt : 28.0;
    double per_file = (csc && csc->phys_model_valid && csc->read_file_ns > 0.0) ? csc->read_file_ns : 15000.0;
    return per_file + M * per_pt;
}

static inline double offload_vk_estimate_cpu_eval_1freq_ns(const parameters *params, const cpu_scaling_cache_t *csc, double M, sort_mode_t *out_sm) {
    if (!params || M < 1.0) return 0.0;
    uint32_t m_u32 = (M > (double)UINT32_MAX) ? UINT32_MAX : (uint32_t)M;
    sort_mode_t sm = SORT_MODE_RHSORT_16;
    if (params->gbEvalMode == GB_EVAL_BLS) {
        int w_min = 1, w_max = 1;
        bls_width_bounds(params, (int)m_u32, &w_min, &w_max);
        sm = sort_resolve_bls(params->sortMode, m_u32, w_min);
    } else {
        int r = gb_convolution_radius(m_u32, params->gbAlpha);
        sm = sort_resolve_gb(params->sortMode, m_u32, r);
    }
    if (out_sm) *out_sm = sm;

    const bool has_phys = (csc && csc->phys_model_valid && csc->sort_csort_ns_pt > 0.0);
    double t_sort = 0.0;
    if (sm == SORT_MODE_RHSORT_16) {
        /* rhsort64_16 dispatches to Robin Hood for M <= 128 and 2-pass 8+8-bit LSD radix for M > 128 */
        if (m_u32 <= 128U) {
            double ns_pt = (has_phys && csc->sort_rhsort_ns_pt > 0.0) ? csc->sort_rhsort_ns_pt : 14.0;
            t_sort = M * ns_pt;
        } else {
            double ns_pt = (has_phys && csc->sort_radix_ns_pt > 0.0) ? csc->sort_radix_ns_pt : 9.0;
            t_sort = M * ns_pt;
        }
    } else {
        unsigned bits = sort_mode_bits(sm);
        double bins = (double)(1U << bits);
        double ns_pt = has_phys ? csc->sort_csort_ns_pt : 4.5;
        double ns_bin = (has_phys && csc->sort_csort_bin_ns > 0.0) ? csc->sort_csort_bin_ns : 1.0;
        t_sort = M * ns_pt + bins * ns_bin;
    }

    if (params->gbEvalMode == GB_EVAL_BLS) {
        double eff_w = (params->blsWidthCount == 0) ? fmax(1.0, (params->blsMaxRelWidth - params->blsMinRelWidth) * M * 0.25)
                                                    : (double)(params->blsWidthCount > 0 ? params->blsWidthCount : 10);
        double pre_ns = (has_phys && csc->bls_prefix_ns_pt > 0.0) ? csc->bls_prefix_ns_pt : 2.5;
        double scan_ns = (has_phys && csc->bls_scan_ns_pt_w > 0.0) ? csc->bls_scan_ns_pt_w : 0.45;
        return t_sort + M * (pre_ns + eff_w * scan_ns);
    } else {
        double blur_ns = (has_phys && csc->gb_blur_ns_pt > 0.0) ? csc->gb_blur_ns_pt : 4.0;
        return t_sort + M * blur_ns;
    }
}

/* Single-thread CPU NuFFT + O(d^2) AoV / O(d) IHS periodogram cost (ns) for one target,
 * using the exact runtime nufft1_optimize_plan_size() heuristic + per-size FFT timings.
 * CPU working sets stay L2+L3 cache-resident (no DRAM memory wall assumed). */
static inline double offload_vk_estimate_cpu_nufft_1target_ns(const parameters *params, const cpu_scaling_cache_t *csc, double M, double N_est,
                                                              size_t cache_bytes_per_thread) {
    const nufft1_scaling_t *sc = nufft1_get_scaling();
    const bool is_aov = params_may_use_aov(params);
    const int d = (params->nterms > 0) ? params->nterms : 1;
    const int backend = (params->gridMode == NUFFT1_PSWF21) ? 2 : 1;

    double beta_exec = (params->gridMode == NUFFT1_PSWF21) ? sc->pswf21_beta : sc->pswf43_beta;
    double beta_pre = (params->gridMode == NUFFT1_PSWF21) ? sc->pswf21_pre : sc->pswf43_pre;
    double gamma = (params->gridMode == NUFFT1_PSWF21) ? sc->pswf21_gamma : sc->pswf43_gamma;
    int opt_nf = (N_est > (double)INT_MAX) ? INT_MAX : (int)ceil(N_est);
    int opt_m = (M > (double)INT_MAX) ? INT_MAX : (int)ceil(M);
    if (opt_m < 1) opt_m = 1;

    int block = nufft1_optimize_plan_size(opt_nf, opt_m, d, is_aov ? 1 : 0, sc->f_b_alpha, beta_exec, beta_pre, gamma, sc->f_b_fft_ratio, backend);
    if (block < 16) block = 16;
    if (block > (1 << 20)) block = 1 << 20;
    if (cache_bytes_per_thread > (size_t)(256U * 1024U)) {
        while (block > 128) {
            size_t fft_len = (size_t)block * 2U;
            size_t out_len = (params->gridMode == NUFFT1_PSWF43) ? (size_t)nufft1_pswf43_output_len_for_plan(block) : (size_t)block;
            size_t ws_b = is_aov ? ((4U * fft_len + (6U * (size_t)d + 6U + ((params->statistic == STATISTIC_BAYES) ? 2U : 0U)) * out_len) * (size_t)VEC_BYTES)
                                 : ((2U * fft_len + 3U * out_len) * (size_t)VEC_BYTES);
            if (ws_b <= cache_bytes_per_thread) break;
            block >>= 1;
        }
    }

    double block_eff = (params->gridMode == NUFFT1_PSWF43) ? (double)nufft1_pswf43_output_len_for_plan(block) : (double)block;
    double n_batches = ceil(N_est / ((double)VEC_LEN * block_eff));
    if (n_batches < 1.0) n_batches = 1.0;

    double pre_ns_pt = (sc->phys_valid) ? ((params->gridMode == NUFFT1_PSWF21) ? sc->pswf21_pre_ns_pt : sc->pswf43_pre_ns_pt) : 14.0;
    double spr_ns_pt = (sc->phys_valid) ? ((params->gridMode == NUFFT1_PSWF21) ? sc->pswf21_spread_ns_pt : sc->pswf43_spread_ns_pt) : 45.0;
    if (!(pre_ns_pt > 0.0)) pre_ns_pt = 14.0;
    if (!(spr_ns_pt > 0.0)) spr_ns_pt = 45.0;
    double t_fft = offload_vk_lookup_cpu_fft_ns(sc, block);

    double n_factors = is_aov ? (double)(2 * d) : (double)d;
    /* AoV harmonics 1..d share trig/ppoly spreading via nufft1_execute_breadth_pair (~1.35x spread, 2x FFT),
     * while harmonics d+1..2d run single-input execute_breadth (1x spread, 1x FFT). */
    double n_spread_equiv = is_aov ? (2.35 * (double)d) : (double)d;
    double n_ffts = is_aov ? (3.0 * (double)d) : (double)d;

    double t_pre = n_factors * M * pre_ns_pt;
    double t_batch = n_batches * (n_spread_equiv * M * spr_ns_pt + n_ffts * t_fft);

    const bool has_phys = (csc && csc->phys_model_valid && csc->aov_solve_d2_ns > 0.0);
    double t_solve = 0.0;
    if (is_aov) {
        double c2 = has_phys ? csc->aov_solve_d2_ns : 0.45;
        double c1 = has_phys ? csc->aov_solve_d1_ns : 1.20;
        double c0 = has_phys ? csc->aov_solve_d0_ns : 2.50;
        double bayes = (params->statistic == STATISTIC_BAYES) ? (has_phys ? csc->aov_bayes_extra_ns : 6.0) : 0.0;
        t_solve = N_est * (c2 * (double)(d * d) + c1 * (double)d + c0 + bayes);
    } else {
        double i1 = (has_phys && csc->ihs_d1_ns > 0.0) ? csc->ihs_d1_ns : 0.35;
        double i0 = (has_phys && csc->ihs_d0_ns > 0.0) ? csc->ihs_d0_ns : 0.80;
        t_solve = N_est * (i1 * (double)d + i0);
    }

    double t_read = offload_vk_estimate_cpu_read_1target_ns(params, csc, M);
    return t_read + t_pre + t_batch + t_solve;
}

static inline double offload_vk_effective_cpu_threads(const parameters *params, const cpu_scaling_cache_t *csc, size_t n_targets) {
    long ncpu_l = sysconf(_SC_NPROCESSORS_ONLN);
    double ncpu = (ncpu_l > 0) ? (double)ncpu_l : 1.0;
    double cap = (params->jobs > 0 && (double)params->jobs < ncpu) ? (double)params->jobs : ncpu;
    if (n_targets == 1U && !params->isList) {
        double eff_s = (csc && csc->phys_model_valid && csc->cpu_eff_threads_single > 0.5) ? csc->cpu_eff_threads_single : (ncpu * 0.45);
        if (eff_s > cap) eff_s = cap;
        return (eff_s >= 1.0) ? eff_s : 1.0;
    }
    double eff_b = (csc && csc->phys_model_valid && csc->cpu_eff_threads_batch > 0.5) ? csc->cpu_eff_threads_batch : (ncpu * 0.65);
    if (eff_b > cap) eff_b = cap;
    if ((double)n_targets < eff_b) eff_b = (double)n_targets;
    return (eff_b >= 1.0) ? eff_b : 1.0;
}

static inline size_t offload_vk_cache_bytes_per_thread(const parameters *params, const topo_config_t *topo) {
    if (!params || !topo) return 0U;
    int n_targets = (int)kv_size(params->targets);
    int nw = (params->jobs > 0) ? params->jobs : topo->total_workers;
    if (nw > topo->total_workers && topo->total_workers > 0) nw = topo->total_workers;
    if (n_targets > 1 && nw > n_targets) nw = n_targets;
    if (nw <= 1) return 0U;
    return topo_l2_l3_bytes_per_thread(topo, nw, params->bind_mode != BIND_FALSE);
}

static inline double offload_vk_estimate_cpu_sec(const parameters *params, const cpu_scaling_cache_t *csc, const topo_config_t *topo) {
    if (!params) return 0.0;
    const size_t n_targets = kv_size(params->targets);
    if (n_targets == 0U) return 0.0;

    double M = (params->avgLen > 0U) ? (double)params->avgLen : (double)params->maxLen;
    if (M < 1.0) M = 1.0;
    double N_est = offload_vk_est_target_nfreq(params);
    double eff_threads = offload_vk_effective_cpu_threads(params, csc, n_targets);
    size_t cache_b = offload_vk_cache_bytes_per_thread(params, topo);

    const bool has_phys = (csc && csc->phys_model_valid);
    if (params->mode >= 3) {
        double os = (params->oversamplingFactor >= 2.0f) ? (double)params->oversamplingFactor : 2.0;
        if (has_phys) {
            double eval_1f_ns = offload_vk_estimate_cpu_eval_1freq_ns(params, csc, M, NULL);
            double per_target_ns = 0.0;
            if (params->mode == 3) {
                per_target_ns = offload_vk_estimate_cpu_nufft_1target_ns(params, csc, M, N_est, cache_b) + (N_est / os) * eval_1f_ns;
            } else if (params->mode == 4) {
                per_target_ns = offload_vk_estimate_cpu_nufft_1target_ns(params, csc, M, N_est, cache_b) + (N_est / os) * 25.0 * eval_1f_ns;
            } else if (params->mode == 5) {
                per_target_ns = offload_vk_estimate_cpu_read_1target_ns(params, csc, M) + N_est * eval_1f_ns;
            } else {
                per_target_ns = offload_vk_estimate_cpu_read_1target_ns(params, csc, M) + N_est * (1.0 + 25.0 / os) * eval_1f_ns;
            }
            return ((double)n_targets * per_target_ns * 1e-9) / eff_threads;
        }
        /* Legacy v2 fallback */
        double evals_per_target = N_est;
        if (params->mode == 3)
            evals_per_target = N_est / os;
        else if (params->mode == 4)
            evals_per_target = (N_est / os) * 25.0;
        else if (params->mode == 6)
            evals_per_target = N_est * (1.0 + 25.0 / os);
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

    if (has_phys || nufft1_get_scaling()->phys_valid) {
        double per_target_ns = offload_vk_estimate_cpu_nufft_1target_ns(params, csc, M, N_est, cache_b);
        if (params->mode == 1 || params->mode == 2) {
            double npk = (params->npeaks > 0) ? (double)params->npeaks : 10.0;
            double eval_1f_ns = offload_vk_estimate_cpu_eval_1freq_ns(params, csc, M, NULL);
            per_target_ns += npk * ((params->mode == 2) ? 13.0 : 1.0) * eval_1f_ns;
        }
        return ((double)n_targets * per_target_ns * 1e-9) / eff_threads;
    }

    /* Legacy v2 fallback when cpu_scaling.conf hasn't been regenerated yet */
    double cpu_lc_per_s = (csc && csc->cpu_lc_per_s > 1.0) ? csc->cpu_lc_per_s : 300.0;
    const double ref_work = 1125000.0;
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

/* Latency- and memory-wall-aware analytical cost model comparing predicted wall-clock time
 * on GPU (or GPU+CPU hybrid/spares) including Vulkan init, PCIe D3cold wakeup, SPIR-V
 * compile/cached load, readback, VRAM bandwidth ceiling, and host feeder ceiling against
 * L2/L3-resident CPU execution. */
static inline double offload_vk_device_predicted_speedup_ex(const parameters *params, const cpu_scaling_cache_t *csc, const offload_vk_device_tuning_t *tun,
                                                            bool has_tun, bool is_discrete, double cpu_sec, offload_vk_cost_report_t *out_rep) {
    if (out_rep) memset(out_rep, 0, sizeof(*out_rep));
    if (!params || !(cpu_sec > 0.0)) return 0.0;
    const bool is_eval = (params->mode >= 3);
    bool hybrid = is_eval && offload_vk_hybrid_eval_available(params);
    if (hybrid && has_tun && tun->eval_calibrated) {
        int sp_flag = (params->gbEvalMode == GB_EVAL_BLS) ? tun->bls_spares_beneficial : tun->gb_spares_beneficial;
        if (sp_flag == -1) hybrid = false;
    }
    const double n_targets = (double)kv_size(params->targets);
    double M = (params->avgLen > 0U) ? (double)params->avgLen : (double)params->maxLen;
    if (M < 1.0) M = 1.0;
    double N_est = offload_vk_est_target_nfreq(params);
    const bool is_aov = params_may_use_aov(params);
    const int d = (params->nterms > 0) ? params->nterms : 1;

    if (is_eval) {
        if (!has_tun || !tun->eval_calibrated || tun->eval_auto_offload == 0) return 0.0;
    } else {
        if (!is_discrete && has_tun && tun->auto_offload == 0) return 0.0;
    }

    double rb_ms = (has_tun && tun->latency_calibrated && tun->readback_ms > 0.0) ? tun->readback_ms : 0.25;
    double rb_gbs = (has_tun && tun->latency_calibrated && tun->readback_gb_s > 0.1) ? tun->readback_gb_s : 8.0;
    double vram_gbs = (has_tun && tun->vram_gb_s > 1.0) ? tun->vram_gb_s : (is_discrete ? 250.0 : 40.0);
    double l2_bytes = (has_tun && tun->l2_mib > 0.1) ? (tun->l2_mib * 1048576.0) : (is_discrete ? 16.0 * 1048576.0 : 2.0 * 1048576.0);
    double streams = (has_tun && tun->optimal_streams > 0) ? (double)tun->optimal_streams : 8.0;
    double feeder_w = fmin(n_targets, streams);
    if (feeder_w < 1.0) feeder_w = 1.0;

    /* Host feeder ceiling: file read + preprocess + PCIe upload on feeder threads */
    double t_read_1_ns = offload_vk_estimate_cpu_read_1target_ns(params, csc, M);
    double upload_bytes = M * (is_eval ? 12.0 : 16.0);
    double host_feed_s = (n_targets * (t_read_1_ns * 1e-9 + upload_bytes / (rb_gbs * 1e9))) / feeder_w;

    double gpu_exec_s = 0.0;
    bool vram_walled = false;
    bool host_walled = false;

    if (has_tun && tun->gpu_model_calibrated) {
        if (is_eval) {
            double os = (params->oversamplingFactor >= 2.0f) ? (double)params->oversamplingFactor : 2.0;
            double evals_per_target = N_est;
            if (params->mode == 3)
                evals_per_target = N_est / os;
            else if (params->mode == 4)
                evals_per_target = (N_est / os) * 25.0;
            else if (params->mode == 6)
                evals_per_target = N_est * (1.0 + 25.0 / os);

            sort_mode_t sm = SORT_MODE_RHSORT_16;
            (void)offload_vk_estimate_cpu_eval_1freq_ns(params, csc, M, &sm);
            bool is_rh = (sm == SORT_MODE_RHSORT_16);
            int smem_cap = (tun->smem_eval_max_M > 0) ? tun->smem_eval_max_M : 1024;
            bool use_smem = (M <= (double)smem_cap);

            double gpu_eval_comp_s = 0.0;
            double gpu_eval_mem_s = 0.0;
            if (params->gbEvalMode == GB_EVAL_BLS) {
                double eff_w = (params->blsWidthCount == 0) ? fmax(1.0, (params->blsMaxRelWidth - params->blsMinRelWidth) * M * 0.25)
                                                            : (double)(params->blsWidthCount > 0 ? params->blsWidthCount : 10);
                if (use_smem && tun->gpu_bls_smem_ns_pt > 0.0) {
                    gpu_eval_comp_s = n_targets * evals_per_target * M * eff_w * tun->gpu_bls_smem_ns_pt * 1e-9;
                } else {
                    double sort_ns = is_rh ? tun->gpu_bls_glob_rhsort_ns_pt : tun->gpu_bls_glob_csort_ns_pt;
                    double scan_ns = tun->gpu_bls_glob_scan_ns_pt_w;
                    gpu_eval_comp_s = n_targets * evals_per_target * M * (sort_ns + eff_w * scan_ns) * 1e-9;
                    /* Global VRAM traffic per frequency: radix sort passes + prefix scan */
                    double sort_passes = is_rh ? 4.0 : 2.0;
                    double slot_bytes = M * 24.0;
                    double est_active_slots = fmax(32.0, streams * 16.0);
                    double l2_disc = (est_active_slots * slot_bytes <= l2_bytes) ? 0.35 : 1.0;
                    double dram_b = M * (sort_passes * 16.0 + 16.0) * l2_disc;
                    gpu_eval_mem_s = (n_targets * evals_per_target * dram_b) / (vram_gbs * 1e9);
                }
            } else {
                if (use_smem && tun->gpu_gb_smem_ns_pt > 0.0) {
                    gpu_eval_comp_s = n_targets * evals_per_target * M * tun->gpu_gb_smem_ns_pt * 1e-9;
                } else {
                    double g_ns = is_rh ? tun->gpu_gb_glob_rhsort_ns_pt : tun->gpu_gb_glob_csort_ns_pt;
                    gpu_eval_comp_s = n_targets * evals_per_target * M * g_ns * 1e-9;
                    double sort_passes = is_rh ? 4.0 : 2.0;
                    double slot_bytes = M * 24.0;
                    double est_active_slots = fmax(32.0, streams * 16.0);
                    double l2_disc = (est_active_slots * slot_bytes <= l2_bytes) ? 0.35 : 1.0;
                    double dram_b = M * (sort_passes * 16.0 + 32.0) * l2_disc;
                    gpu_eval_mem_s = (n_targets * evals_per_target * dram_b) / (vram_gbs * 1e9);
                }
            }

            double gpu_nufft_part_s = 0.0;
            if (params->mode == 3 || params->mode == 4) {
                double n_exec = is_aov ? (double)(3 * d) : (double)d;
                gpu_nufft_part_s = n_targets * (n_exec * N_est * tun->gpu_nufft_ns_elem + (is_aov ? N_est * (double)(d * d) * tun->gpu_aov_d2_ns : 0.0)) * 1e-9;
            }
            double eval_raw = gpu_eval_comp_s;
            if (gpu_eval_mem_s > eval_raw) {
                eval_raw = gpu_eval_mem_s;
                vram_walled = true;
            }
            gpu_exec_s = gpu_nufft_part_s + eval_raw;
            if (host_feed_s > gpu_exec_s) {
                gpu_exec_s = host_feed_s;
                host_walled = true;
            }
            double eff_ratio = (gpu_exec_s > 1e-9) ? (cpu_sec / gpu_exec_s) : 0.0;
            if (hybrid) {
                if (eff_ratio < 0.35) return 0.0;
            } else {
                if (eff_ratio < 0.85) return 0.0;
            }
        } else {
            double n_exec = is_aov ? (double)(3 * d) : (double)d;
            double fp16_mult = (params->gridPrecision == GRID_PRECISION_FP16) ? 0.65 : 1.0;
            double cbytes = (params->gridPrecision == GRID_PRECISION_FP16) ? 4.0 : 8.0;
            double w_kern = (params->gridPrecision == GRID_PRECISION_FP16) ? 5.0 : 9.0;
            double comp_1_ns = n_exec * N_est * tun->gpu_nufft_ns_elem * fp16_mult + (is_aov ? N_est * (double)(d * d) * tun->gpu_aov_d2_ns : 0.0) +
                               tun->gpu_dispatch_us * 1e3;
            double gpu_comp_s = n_targets * comp_1_ns * 1e-9;

            /* GPU DRAM memory-wall ceiling for FFT-based periodograms:
             * active stream working set spills L2 when streams * (FFT + trig buffers) > L2. */
            double active_ws_bytes = fmin(n_targets, streams) * (n_exec * (N_est / 0.75) * cbytes * 0.25);
            double l2_spill_factor = (active_ws_bytes > l2_bytes) ? 1.0 : 0.30;
            double dram_bytes_1 = (2.0 * n_exec * (N_est * 1.333) * cbytes + n_exec * M * w_kern * cbytes) * l2_spill_factor + N_est * 4.0;
            double gpu_mem_s = (n_targets * dram_bytes_1) / (vram_gbs * 1e9);

            gpu_exec_s = gpu_comp_s;
            if (gpu_mem_s > gpu_exec_s) {
                gpu_exec_s = gpu_mem_s;
                vram_walled = true;
            }
            if (host_feed_s > gpu_exec_s) {
                gpu_exec_s = host_feed_s;
                host_walled = true;
            }
            /* Account for m1/m2 peak refinement cost (done on CPU or GPU depending on refine mask) */
            if (params->mode == 1 || params->mode == 2) {
                double npk = (params->npeaks > 0) ? (double)params->npeaks : 10.0;
                double eval_1f_ns = offload_vk_estimate_cpu_eval_1freq_ns(params, csc, M, NULL);
                double eff_c = offload_vk_effective_cpu_threads(params, csc, (size_t)n_targets);
                double ref_s = (n_targets * npk * ((params->mode == 2) ? 13.0 : 1.0) * eval_1f_ns * 1e-9) / eff_c;
                gpu_exec_s = fmax(gpu_exec_s, ref_s);
            }
        }
    } else {
        /* Fallback ratio path for uncalibrated / v2 vulkan_spares.conf */
        double ratio = 0.0;
        if (is_eval) {
            ratio = (params->gbEvalMode == GB_EVAL_BLS) ? tun->bls_gpu_vs_cpu_ratio : tun->gb_gpu_vs_cpu_ratio;
            if (hybrid) {
                if (ratio < 0.35) return 0.0;
            } else {
                if (ratio < 0.85) return 0.0;
            }
        } else {
            ratio = (has_tun && tun->gpu_vs_cpu_ratio > 0.05) ? tun->gpu_vs_cpu_ratio : (is_discrete ? 6.0 : 0.5);
        }
        gpu_exec_s = cpu_sec / ratio;
    }

    /* Account for GPU + CPU spares / hybrid co-execution when enabled */
    bool spares_or_hybrid = hybrid;
    double combined_exec_s = gpu_exec_s;
    if (hybrid) {
        /* Dynamic chunk stealing: GPU and CPU workers run in parallel */
        combined_exec_s = 1.0 / ((1.0 / fmax(gpu_exec_s, 1e-9)) + (0.80 / fmax(cpu_sec, 1e-9)));
    } else if (!is_eval && has_tun && n_targets > 1.0 && !params->idle) {
        bool m0_spares = false;
        if (params->mode == 0) {
            uint32_t m_cap = (tun->max_spares_M > 0U) ? tun->max_spares_M : 20000U;
            uint64_t thr = is_aov ? tun->min_spares_work_aov : tun->min_spares_work_ihs;
            m0_spares = (params->avgLen < m_cap) && (thr != UINT64_MAX) && (batch_spares_work_score(params) >= thr);
        }
        if (m0_spares) {
            spares_or_hybrid = true;
            /* Disjoint-core spares add ~0.65x of CPU throughput alongside GPU */
            combined_exec_s = 1.0 / ((1.0 / fmax(gpu_exec_s, 1e-9)) + (0.65 / fmax(cpu_sec, 1e-9)));
        }
    }

    bool cache_warm = has_tun && offload_vk_pipe_cache_exists_valid(tun->pipe_cache_file);
    bool pci_susp = has_tun && offload_vk_pci_bdf_is_suspended(tun->pci_bdf);
    double init_ms = (has_tun && tun->latency_calibrated && tun->vk_init_ms > 0.0) ? tun->vk_init_ms : 45.0;
    if (pci_susp) {
        double d3_ms = (tun->d3cold_wake_ms > 100.0) ? tun->d3cold_wake_ms : 2200.0;
        init_ms += d3_ms;
    }
    double comp_ms = 0.0;
    if (has_tun && tun->latency_calibrated) {
        if (is_eval) {
            comp_ms = cache_warm ? tun->eval_warm_load_ms : tun->eval_cold_compile_ms;
        } else {
            comp_ms = cache_warm ? tun->nufft_warm_load_ms : tun->nufft_cold_compile_ms;
        }
    } else {
        comp_ms = cache_warm ? 10.0 : (is_eval ? 150.0 : 120.0);
    }
    double grid_xfer_ms = params->spectrum ? (n_targets * (double)params->maxFreqCount * 4.0 / (rb_gbs * 1e6)) : 0.0;
    double overhead_s = (init_ms + comp_ms + n_targets * rb_ms + grid_xfer_ms) / 1000.0;

    double pred_s = overhead_s + combined_exec_s;
    double speedup = (pred_s > 1e-9) ? (cpu_sec / pred_s) : 0.0;
    if (out_rep) {
        out_rep->cpu_sec = cpu_sec;
        out_rep->gpu_only_exec_sec = gpu_exec_s;
        out_rep->gpu_exec_sec = combined_exec_s;
        out_rep->gpu_overhead_sec = overhead_s;
        out_rep->gpu_total_sec = pred_s;
        out_rep->predicted_speedup = speedup;
        out_rep->est_nfreq = N_est;
        out_rep->pci_suspended = pci_susp;
        out_rep->cache_warm = cache_warm;
        out_rep->gpu_vram_walled = vram_walled;
        out_rep->gpu_host_walled = host_walled;
        out_rep->hybrid_active = spares_or_hybrid;
    }
    return speedup;
}

static inline double offload_vk_device_predicted_speedup(const parameters *params, const offload_vk_device_tuning_t *tun, bool has_tun, bool is_discrete,
                                                         double cpu_sec) {
    cpu_scaling_cache_t csc;
    bool has_csc = cpu_scaling_cache_load(&csc);
    return offload_vk_device_predicted_speedup_ex(params, has_csc ? &csc : NULL, tun, has_tun, is_discrete, cpu_sec, NULL);
}

static inline bool offload_vk_auto_should_offload(const parameters *params, const topo_config_t *topo) {
    if (!params) return false;
    cpu_scaling_cache_t csc;
    bool has_csc = cpu_scaling_cache_load(&csc);

    /* For m3-m6, stay on CPU until --generate calibrates CPU & GPU throughput + latencies. */
    if (params->mode >= 3) {
        if (!has_csc) return false;
        if (!csc.phys_model_valid) {
            double rate = (params->gbEvalMode == GB_EVAL_BLS) ? csc.cpu_bls_pts_per_s : csc.cpu_gb_pts_per_s;
            if (!(rate > 1e3)) return false;
        }
    }

    double cpu_sec = offload_vk_estimate_cpu_sec(params, has_csc ? &csc : NULL, topo);
    if (!(cpu_sec > 0.0)) return false;

    /* Fast pre-Vulkan cost check against calibrated devices in ~/.ihsnpeaks/vulkan_spares.conf
     * (including zero-cost sysfs PCIe runtime_status D3cold check) so short runs never even load
     * libvulkan.so or wake a suspended discrete GPU when startup + compile + readout won't pay off! */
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
                offload_vk_cost_report_t rep;
                double sp = offload_vk_device_predicted_speedup_ex(params, has_csc ? &csc : NULL, &tun, true, tun.auto_offload != 0, cpu_sec, &rep);
                if (params->debug) {
                    *p1 = '\0';
                    printf("\tOffload cost [%s]: CPU=%.3fs, GPU=%.3fs (exec=%.3fs + oh=%.3fs%s%s%s%s) => %.2fx\n", line, rep.cpu_sec, rep.gpu_total_sec,
                           rep.gpu_exec_sec, rep.gpu_overhead_sec, rep.pci_suspended ? " D3cold" : "", rep.cache_warm ? " warm" : " cold",
                           rep.gpu_vram_walled ? " VRAM-wall" : "", rep.gpu_host_walled ? " host-wall" : "", sp);
                }
                if (sp >= 1.08) {
                    any_beneficial = true;
                    if (!params->debug) break;
                }
            }
            fclose(f);
            if (saw_entry) return any_beneficial;
        }
    }

    /* Uncalibrated fallback (no vulkan_spares.conf yet): m3-m6 stays on CPU; m0-m2 uses conservative
     * cold-startup cost inequality assuming typical discrete GPU (~250 ms startup + compile). */
    if (params->mode >= 3) return false;
    if (kv_size(params->targets) <= 1U && (!has_csc || (!csc.phys_model_valid && csc.cpu_lc_per_s <= 1.0))) return false;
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
    if (params->offloadMode == OFFLOAD_MODE_AUTO && !offload_vk_auto_should_offload(params, topo)) return 0;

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
        double cpu_sec = offload_vk_estimate_cpu_sec(params, has_csc ? &csc : NULL, topo);

        VkCDeviceInfo cand_info[32];
        double cand_ratio[32];
        double cand_exec_ratio[32];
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
            double exec_ratio = 0.0;
            offload_vk_cost_report_t rep;
            memset(&rep, 0, sizeof(rep));
            if (params->mode >= 3) {
                if (!has_tun || !tun.eval_calibrated || tun.eval_auto_offload == 0) continue;
                dev_ratio = (params->gbEvalMode == GB_EVAL_BLS) ? tun.bls_gpu_vs_cpu_ratio : tun.gb_gpu_vs_cpu_ratio;
                if (!info.is_discrete_gpu && dev_ratio < 0.35) continue;
                double sp = offload_vk_device_predicted_speedup_ex(params, has_csc ? &csc : NULL, &tun, true, info.is_discrete_gpu != 0, cpu_sec, &rep);
                if (sp < 1.08) continue;
                if (rep.gpu_only_exec_sec > 1e-9) {
                    exec_ratio = cpu_sec / rep.gpu_only_exec_sec;
                    dev_ratio = exec_ratio;
                }
            } else {
                if (!info.is_discrete_gpu && (!has_tun || tun.auto_offload == 0)) continue;
                dev_ratio = (has_tun && tun.gpu_vs_cpu_ratio > 0.05) ? tun.gpu_vs_cpu_ratio : (info.is_discrete_gpu ? 6.0 : 0.5);
                if (has_tun) {
                    double sp = offload_vk_device_predicted_speedup_ex(params, has_csc ? &csc : NULL, &tun, true, info.is_discrete_gpu != 0, cpu_sec, &rep);
                    if (sp < 1.08) continue;
                    if (tun.gpu_model_calibrated && rep.gpu_only_exec_sec > 1e-9) {
                        exec_ratio = cpu_sec / rep.gpu_only_exec_sec;
                        dev_ratio = exec_ratio;
                    }
                }
            }
            cand_info[n_cand] = info;
            cand_ratio[n_cand] = dev_ratio;
            cand_exec_ratio[n_cand] = exec_ratio;
            n_cand++;
            if (info.is_discrete_gpu) has_good_discrete = true;
            if (dev_ratio > best_ratio) best_ratio = dev_ratio;
        }

        for (int c = 0; c < n_cand && out_n < max_devs; ++c) {
            if (has_good_discrete && !cand_info[c].is_discrete_gpu) continue;
            if (best_ratio > 0.0 && cand_ratio[c] < best_ratio * 0.35) continue;
            offload_vk_fill_desc(&cand_info[c], topo, &out_devs[out_n]);
            if (cand_exec_ratio[c] > 0.05) {
                if (params->mode >= 3) {
                    if (params->gbEvalMode == GB_EVAL_BLS)
                        out_devs[out_n].bls_gpu_vs_cpu_ratio = cand_exec_ratio[c];
                    else
                        out_devs[out_n].gb_gpu_vs_cpu_ratio = cand_exec_ratio[c];
                } else {
                    out_devs[out_n].gpu_vs_cpu_ratio = cand_exec_ratio[c];
                }
            }
            out_n++;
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

static inline int offload_vk_finalize_device_caches(const int *enabled_ids, int n_enabled) {
    (void)enabled_ids;
    (void)n_enabled;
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
