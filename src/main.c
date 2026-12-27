#define DEFAULT_MEASUREMENT_SIZE 24
#define IHSNPEAKS_VERSION "v1.2.0-preview"

#if __STDC_VERSION__ < 202311L  // If C23 is not available
#    define constexpr const
#endif

#include <klib/kthread.h>
#include <libgen.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <unistd.h>

#include "utils/compat.h"

#ifndef HAS_MIMALLOC
#    define HAS_MIMALLOC 0
#endif

#if HAS_MIMALLOC
#    include <mimalloc/mimalloc.h>
#endif

#include "metadata.h"
#include "params.h"
#include "process.h"
#include "utils/readout.h"

#include "cpu_scaling_cache.h"
#include "hwloc_topo.h"
#include "offload_vk.h"
#include "pool.h"

#ifndef IHSNPEAKS_VARIANT_NAME
#    define IHSNPEAKS_VARIANT_NAME "native"
#endif

static int parse_generate_level(const char *s) {
    if (!s || s[0] == '\0' || strcasecmp(s, "exhaustive") == 0 || strcasecmp(s, "full") == 0 || strcasecmp(s, "default") == 0) return 2;
    if (strcasecmp(s, "standard") == 0 || strcasecmp(s, "medium") == 0) return 1;
    if (strcasecmp(s, "fast") == 0 || strcasecmp(s, "quick") == 0) return 0;
    return -1;
}

static bool match_generate_invocation(int argc, char *argv[], int *out_level) {
    if (argc < 2) return false;
    const char *a1 = argv[1];
    if (strcmp(a1, "generate") == 0 || strcmp(a1, "--generate") == 0) {
        int lvl = 2;
        if (argc >= 3 && argv[2][0] != '-') {
            lvl = parse_generate_level(argv[2]);
            if (lvl < 0) {
                fprintf(stderr, "Invalid --generate level '%s' (expected: fast, standard, exhaustive).\n", argv[2]);
                exit(EXIT_FAILURE);
            }
        }
        *out_level = lvl;
        return true;
    }
    if (strncmp(a1, "--generate=", 11) == 0) {
        int lvl = parse_generate_level(a1 + 11);
        if (lvl < 0) {
            fprintf(stderr, "Invalid --generate level '%s' (expected: fast, standard, exhaustive).\n", a1 + 11);
            exit(EXIT_FAILURE);
        }
        *out_level = lvl;
        return true;
    }
    return false;
}

#if defined(IHSNPEAKS_HAS_VULKAN) && IHSNPEAKS_HAS_VULKAN
static double bench_dispatcher_synthetic(const char *dat_path, int n_lcs, double fmax_val, int nterms, double oversampling, bool use_aov, topo_config_t *topo,
                                         int nThreads, int effective_bind_mode, const offload_device_desc_t *devs, int ndevs, const offload_backend_ops_t *ops,
                                         uint64_t *out_work_score) {
    char *fake_argv[4] = {(char *)"ihsnpeaks", (char *)dat_path, (char *)"50.0", NULL};
    parameters p = init_parameters(3, fake_argv);
    p.fmax = fmax_val;
    p.nterms = nterms;
    p.mode = 0;
    p.periodogramMethod = use_aov ? PERIODOGRAM_AOV : PERIODOGRAM_IHS;
    p.statistic = STATISTIC_RAW;
    p.oversamplingFactor = oversampling;
    p.threshold = 10.0;
    p.isFile = false;
    p.maxLen = 500;
    p.avgLen = 500;
    p.maxSize = 32768;
    p.maxFreqCount = (uint32_t)(p.fmax * 1000.0 * p.oversamplingFactor);
    p.autoAllowAov = use_aov;
    p.outFile = (char *)"/dev/null";
    pthread_mutex_init(&p.mutex, NULL);
    p.mutex_initialized = true;
    if (out_work_score) *out_work_score = batch_spares_work_score(&p);

    for (int i = 0; i < n_lcs; ++i) {
        target_t t = {.path = strdup(dat_path), .label = strdup("gen_synth")};
        kv_push(target_t, p.targets, t);
    }

    size_t cache_bytes = (nThreads > 1) ? topo_l2_l3_bytes_per_thread(topo, nThreads, effective_bind_mode != BIND_FALSE) : 0U;
    initialize_nufft_plan(&p, cache_bytes);

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    l3_dispatcher_t *d = l3_dispatcher_create_ex(&p, topo, effective_bind_mode, nThreads, devs, ndevs, ops);
    bool ok = false;
    if (d) {
        d->silent_progress = true;
        ok = l3_dispatcher_run(d);
        l3_dispatcher_destroy(d);
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);

    p.outFile = NULL;
    free_parameters(&p);
    return (ok && dt > 1e-6) ? ((double)n_lcs / dt) : 0.0;
}

static int write_synth_eval_dat(const char *path, int M, double span) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    const double P = 2.3456;
    for (int k = 0; k < M; ++k) {
        double t = (double)k * (span / (double)M) + 0.0017 * sin((double)k * 1.3);
        double ph = fmod(t / P, 1.0);
        if (ph < 0.0) ph += 1.0;
        double y = 12.0 + 0.002 * sin((double)k * 3.1) - ((ph < 0.05) ? 0.015 : 0.0);
        fprintf(f, "%.6f %.6f 0.002000\n", t, y);
    }
    fclose(f);
    return 0;
}

static double bench_eval_synthetic(const char *dat_path, int M, double span, int n_lcs, double fmax_val, bool is_bls, int bls_widths, topo_config_t *topo,
                                   int nThreads, int effective_bind_mode, const offload_device_desc_t *devs, int ndevs, const offload_backend_ops_t *ops) {
    char *fake_argv[4] = {(char *)"ihsnpeaks", (char *)dat_path, (char *)"5.0", NULL};
    parameters p = init_parameters(3, fake_argv);
    p.fmin = 0.0;
    p.fmax = fmax_val;
    p.mode = 5;
    p.gbEvalMode = is_bls ? GB_EVAL_BLS : GB_EVAL_GBLS;
    p.blsMinRelWidth = 0.01;
    p.blsMaxRelWidth = 0.15;
    p.blsWidthCount = bls_widths;
    p.gbAlpha = 0.125f;
    p.oversamplingFactor = 5.0;
    p.threshold = 10.0;
    p.npeaks = 10;
    p.isFile = (n_lcs == 1);
    p.maxLen = (uint32_t)M;
    p.avgLen = (uint32_t)M;
    p.maxSize = (size_t)M * 48U;
    double step_est = is_bls ? bls_direct_frequency_step(span, p.oversamplingFactor, p.blsMinRelWidth)
                             : gb_direct_frequency_step((uint32_t)M, span, p.oversamplingFactor, p.gbAlpha);
    double nfreq_est = (step_est > 0.0) ? (fmax_val / step_est) : 2000.0;
    if (nfreq_est < 64.0) nfreq_est = 64.0;
    p.maxFreqCount = (uint32_t)nfreq_est + 64U;
    p.outFile = (char *)"/dev/null";
    pthread_mutex_init(&p.mutex, NULL);
    p.mutex_initialized = true;

    for (int i = 0; i < n_lcs; ++i) {
        target_t t = {.path = strdup(dat_path), .label = strdup("gen_eval")};
        kv_push(target_t, p.targets, t);
    }

    size_t cache_bytes = (nThreads > 1) ? topo_l2_l3_bytes_per_thread(topo, nThreads, effective_bind_mode != BIND_FALSE) : 0U;
    initialize_nufft_plan(&p, cache_bytes);

    struct timespec t0, t1;
    bool ok = false;
    if (n_lcs == 1) {
        buffer_t buf = {0};
        if (alloc_buffer(&buf, &p) == 0) {
            kt_forpool_t *dp = (!ops && nThreads > 1) ? kt_forpool_init_ex(nThreads, batch_default_compute_sched(&p)) : NULL;
            clock_gettime(CLOCK_MONOTONIC, &t0);
            if (ops && devs && ndevs > 0) {
                process_target_offload(dat_path, "gen_eval", &buf, &p, true, ops, devs[0].device_id);
            } else {
                process_target(dat_path, "gen_eval", &buf, &p, true, dp);
            }
            clock_gettime(CLOCK_MONOTONIC, &t1);
            ok = true;
            if (dp) kt_forpool_destroy(dp);
            free_buffer(&buf);
        }
    } else {
        clock_gettime(CLOCK_MONOTONIC, &t0);
        l3_dispatcher_t *d = l3_dispatcher_create_ex(&p, topo, effective_bind_mode, nThreads, devs, ndevs, ops);
        if (d) {
            d->silent_progress = true;
            ok = l3_dispatcher_run(d);
            l3_dispatcher_destroy(d);
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
    }

    double dt = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);
    double work = (double)n_lcs * (double)M * nfreq_est * (double)(is_bls ? bls_widths : 1);
    p.outFile = NULL;
    free_parameters(&p);
    return (ok && dt > 1e-6) ? (work / dt) : 0.0;
}

/* Measure single-target wall time (seconds) for m2/m3/m4/m6 with on-GPU vs on-CPU peak refinement. */
static double bench_refine_mode(const char *dat_path, int M, double span, int mode, double fmax_val, bool is_bls, int bls_widths, int npeaks,
                                topo_config_t *topo, int nThreads, int effective_bind_mode, int device_id, const offload_backend_ops_t *base_ops,
                                bool gpu_refine) {
    char *fake_argv[4] = {(char *)"ihsnpeaks", (char *)dat_path, (char *)"5.0", NULL};
    parameters p = init_parameters(3, fake_argv);
    p.fmin = 0.0;
    p.fmax = fmax_val;
    p.mode = mode;
    p.nterms = 3;
    p.periodogramMethod = PERIODOGRAM_AUTO;
    p.gbEvalMode = is_bls ? GB_EVAL_BLS : GB_EVAL_GBLS;
    p.blsMinRelWidth = 0.01;
    p.blsMaxRelWidth = 0.15;
    p.blsWidthCount = bls_widths;
    p.gbAlpha = 0.05f;
    p.oversamplingFactor = 5.0;
    p.threshold = 2.0;
    p.npeaks = npeaks;
    p.isFile = true;
    p.maxLen = (uint32_t)M;
    p.avgLen = (uint32_t)M;
    p.maxSize = (size_t)M * 48U;
    double step_est = mode_uses_direct_eval_grid(mode) ? (is_bls ? bls_direct_frequency_step(span, p.oversamplingFactor, p.blsMinRelWidth)
                                                                 : gb_direct_frequency_step((uint32_t)M, span, p.oversamplingFactor, p.gbAlpha))
                                                       : (1.0 / ((double)p.nterms * (double)p.oversamplingFactor * span * 0.5));
    double nfreq_est = (step_est > 0.0) ? (fmax_val / step_est) : 2000.0;
    if (nfreq_est < 64.0) nfreq_est = 64.0;
    p.maxFreqCount = (uint32_t)nfreq_est + 64U;
    p.outFile = (char *)"/dev/null";
    pthread_mutex_init(&p.mutex, NULL);
    p.mutex_initialized = true;
    target_t tgt = {.path = strdup(dat_path), .label = strdup("gen_ref")};
    kv_push(target_t, p.targets, tgt);

    size_t cache_bytes = (nThreads > 1) ? topo_l2_l3_bytes_per_thread(topo, nThreads, effective_bind_mode != BIND_FALSE) : 0U;
    initialize_nufft_plan(&p, cache_bytes);

    offload_backend_ops_t ops = *base_ops;
    ops.gpu_refine_mask = gpu_refine ? 0xFu : 0x0u;

    double dt = 1e9;
    buffer_t buf = {0};
    if (alloc_buffer(&buf, &p) == 0) {
        kt_forpool_t *dp = NULL;
        if (!gpu_refine && nThreads > 1) {
            dp = kt_forpool_init_ex(nThreads, batch_default_compute_sched(&p));
        } else if (gpu_refine && mode == 6 && nThreads >= 4) {
            dp = kt_forpool_init_ex(nThreads - 1, kt_sched_idle());
        }
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        process_target_offload_ex(dat_path, "gen_ref", &buf, &p, false, &ops, &device_id, 1, dp);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        dt = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);
        if (dp) kt_forpool_destroy(dp);
        free_buffer(&buf);
    }
    p.outFile = NULL;
    free_parameters(&p);
    return dt;
}
#endif

static int run_generate_mode(int level) {
    const char *level_name = (level == 0) ? "fast" : (level == 1 ? "standard" : "exhaustive");
    printf("ihsnpeaks %s — generating hardware & calibration profile (level: %s)\n", IHSNPEAKS_VERSION, level_name);
    fflush(stdout);

    int nThreads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    if (nThreads < 1) nThreads = 1;

    /* [1/4] Hardware topology */
    printf("[1/4] Probing hardware topology via hwloc...\n");
    fflush(stdout);
    topo_config_t *topo = probe_topology(nThreads);
    if (!topo) {
        fprintf(stderr, "Failed to probe hardware topology\n");
        return 1;
    }
    int saved_topo = save_topology_config(topo, true);

    /* [2/4] CPU NuFFT + convolution/BLS scaling calibration */
    const char *cpu_done = getenv("IHSNPEAKS_GEN_CPU_DONE");
    if (!cpu_done || cpu_done[0] == '\0' || strcmp(cpu_done, "0") == 0) {
        printf("[2/4] Calibrating CPU NuFFT & convolution/BLS scaling (%s)...\n", IHSNPEAKS_VARIANT_NAME);
        fflush(stdout);
        nufft1_scaling_t sc;
        nufft1_calibrate_runtime(&sc, level);
        nufft1_set_scaling(&sc);
        conv_scaling_t conv_sc;
        conv_calibrate_runtime(&conv_sc, level);
        conv_set_scaling(&conv_sc);
        cpu_scaling_cache_t cache;
        if (!cpu_scaling_cache_load(&cache)) memset(&cache, 0, sizeof(cache));
        cpu_scaling_cache_upsert(&cache, IHSNPEAKS_VARIANT_NAME, &sc, &conv_sc);
        snprintf(cache.best_variant, sizeof(cache.best_variant), "%s", IHSNPEAKS_VARIANT_NAME);
        cpu_scaling_cache_save(&cache);
        char conv_sum[160];
        conv_format_summary(&conv_sc, conv_sum, sizeof(conv_sum));
        printf("      %s: alpha=%.3f b_alpha=%.3f cobravo=%d beta43=%.3f gamma43=%.3f (%.2f ns/pt)\n", IHSNPEAKS_VARIANT_NAME, sc.f_alpha, sc.f_b_alpha,
               sc.f_bitrev_cobravo, sc.pswf43_beta, sc.pswf43_gamma, sc.bench_score_ns);
        printf("      %s conv: %s\n", IHSNPEAKS_VARIANT_NAME, conv_sum);
        fflush(stdout);
    } else {
        printf("[2/4] CPU NuFFT & convolution/BLS scaling already calibrated across all supported ISAs.\n");
        fflush(stdout);
    }

    /* [3/4] Vulkan GPU probes, pipelines & autotune + [4/4] empirical GPU vs GPU+spares */
#if defined(IHSNPEAKS_HAS_VULKAN) && IHSNPEAKS_HAS_VULKAN
    if (!offload_vk_runtime_disabled_by_env()) {
        int ndevs = ihs_vk_device_count();
        int n_gpus = 0;
        for (int i = 0; i < ndevs; ++i) {
            VkCDeviceInfo info;
            memset(&info, 0, sizeof(info));
            if (ihs_vk_device_info(i, &info) == 0 && info.is_gpu) n_gpus++;
        }
        if (n_gpus > 0) {
            /* Prepare synthetic benchmarks & measure CPU baselines FIRST so weak iGPUs can
             * early drop-out in [3/4] without wasting 20+ seconds warming unused plans. */
            char tmp_path[128];
            snprintf(tmp_path, sizeof(tmp_path), "/tmp/ihsnpeaks_gen_%d.dat", (int)getpid());
            FILE *tf = fopen(tmp_path, "w");
            bool has_tmp = false;
            if (tf) {
                const int M = 500;
                for (int k = 0; k < M; ++k) {
                    double t = (double)k * (1000.0 / (double)M) + 0.13 * sin((double)k * 1.7);
                    double y = 15.0 + 0.25 * sin(6.283185307179586 * 1.2345 * t) + 0.01 * cos((double)k * 3.1);
                    fprintf(tf, "%.6f %.6f 0.010000\n", t, y);
                }
                fclose(tf);
                has_tmp = true;
            }

            int eff_bind = (topo->num_numa_nodes > 1) ? BIND_STRICT : BIND_FALSE;
            int min_cpu_lcs = (topo->total_workers > 0) ? topo->total_workers : 16;
            /* Match Step 4b d=3 AoV probe count (128 fast, 256 standard, 512 exhaustive)
             * so CPU vs GPU vs GPU+spares rates are strictly apples-to-apples. */
            int cpu_lcs = (level == 0) ? 128 : (level >= 2 ? 512 : 256);
            if (cpu_lcs < min_cpu_lcs * 4) cpu_lcs = min_cpu_lcs * 4;

            double cpu_rate = 0.0;
            if (has_tmp) {
                (void)bench_dispatcher_synthetic(tmp_path, min_cpu_lcs * 2, 50.0, 3, 5.0, true, topo, topo->total_workers, eff_bind, NULL, 0, NULL, NULL);
                cpu_rate = bench_dispatcher_synthetic(tmp_path, cpu_lcs, 50.0, 3, 5.0, true, topo, topo->total_workers, eff_bind, NULL, 0, NULL, NULL);
            }

            char eval_dat_2k[128], eval_dat_16k[128], eval_dat_43k[128];
            snprintf(eval_dat_2k, sizeof(eval_dat_2k), "/tmp/ihsnpeaks_gen_eval2k_%d.dat", (int)getpid());
            snprintf(eval_dat_16k, sizeof(eval_dat_16k), "/tmp/ihsnpeaks_gen_eval16k_%d.dat", (int)getpid());
            snprintf(eval_dat_43k, sizeof(eval_dat_43k), "/tmp/ihsnpeaks_gen_eval43k_%d.dat", (int)getpid());
            int m_fast = (level == 0) ? 8192 : 2048;
            bool has_2k = (write_synth_eval_dat(eval_dat_2k, m_fast, 100.0) == 0);
            bool has_16k = (level >= 1) && (write_synth_eval_dat(eval_dat_16k, 16384, 100.0) == 0);
            bool has_43k = (level >= 1) && (write_synth_eval_dat(eval_dat_43k, 43600, 100.0) == 0);

            double cpu_bls_2k = 0.0, cpu_gb_2k = 0.0;
            double cpu_bls_16k = 0.0, cpu_gb_16k = 0.0;
            double cpu_bls_43k = 0.0, cpu_gb_43k = 0.0;
            if (has_2k) {
                cpu_bls_2k = bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.4, true, 24, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
                cpu_gb_2k = bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 4.0, false, 0, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
            }
            if (has_16k) {
                cpu_bls_16k = bench_eval_synthetic(eval_dat_16k, 16384, 100.0, 1, 0.3, true, 24, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
                cpu_gb_16k = bench_eval_synthetic(eval_dat_16k, 16384, 100.0, 1, 3.0, false, 0, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
            }
            if (has_43k) {
                cpu_bls_43k = bench_eval_synthetic(eval_dat_43k, 43600, 100.0, 1, 0.4, true, 24, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
                cpu_gb_43k = bench_eval_synthetic(eval_dat_43k, 43600, 100.0, 1, 4.0, false, 0, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
            }
            double cpu_bls_rate = (cpu_bls_43k > 0.0) ? cpu_bls_43k : ((cpu_bls_16k > 0.0) ? cpu_bls_16k : cpu_bls_2k);
            double cpu_gb_rate = (cpu_gb_43k > 0.0) ? cpu_gb_43k : ((cpu_gb_16k > 0.0) ? cpu_gb_16k : cpu_gb_2k);

            /* Persist measured CPU throughput into cpu_scaling.conf */
            cpu_scaling_cache_t csc;
            if (cpu_scaling_cache_load(&csc)) {
                csc.cpu_lc_per_s = cpu_rate;
                if (cpu_bls_rate > 1e3) csc.cpu_bls_pts_per_s = cpu_bls_rate;
                if (cpu_gb_rate > 1e3) csc.cpu_gb_pts_per_s = cpu_gb_rate;
                cpu_scaling_cache_save(&csc);
            }

            printf("[3/4] Warming Vulkan pipeline caches, capability probes & autotune (%d GPU%s)...\n", n_gpus, n_gpus == 1 ? "" : "s");
            fflush(stdout);
            VkCDeviceLatencyInfo lat_info[32];
            memset(lat_info, 0, sizeof(lat_info));
            bool early_dropped[32];
            memset(early_dropped, 0, sizeof(early_dropped));

            for (int i = 0; i < ndevs && i < 32; ++i) {
                VkCDeviceInfo info;
                memset(&info, 0, sizeof(info));
                if (ihs_vk_device_info(i, &info) != 0 || !info.is_gpu) continue;

                /* Early drop-out screen for integrated GPUs: warm minimal 1-plan cache (level 0)
                 * and run a fast AoV + BLS check vs CPU. Weak iGPUs (<0.50x CPU on both) skip
                 * exhaustive warming, stream/spares sweeps, and refinement benchmarks! */
                if (!info.is_discrete_gpu && has_tmp && cpu_rate > 1.0) {
                    offload_vk_generate_device_cache(i, 0);
                    offload_device_desc_t sdesc;
                    offload_vk_fill_desc(&info, topo, &sdesc);
                    sdesc.spares_beneficial = -1;
                    offload_vk_ctx_t sctx = {.use_fp16 = false, .use_gpu_peakscan = true};
                    offload_backend_ops_t sops = {
                        .run_sweep = offload_vk_run_sweep,
                        .run_eval_grid = offload_vk_run_eval_grid,
                        .run_nufft_eval_peaks = offload_vk_run_nufft_eval_peaks,
                        .user_ctx = &sctx,
                        .returns_peaks = true,
                        .gpu_refine_mask = 0xEu,
                    };
                    double ig_aov = bench_dispatcher_synthetic(tmp_path, 32, 50.0, 3, 5.0, true, topo, topo->total_workers, eff_bind, &sdesc, 1, &sops, NULL);
                    double ig_bls =
                        has_2k ? bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.15, true, 24, topo, topo->total_workers, eff_bind, &sdesc, 1, &sops)
                               : 0.0;
                    double r_aov = ig_aov / cpu_rate;
                    double r_bls = (cpu_bls_2k > 1e3) ? (ig_bls / cpu_bls_2k) : 0.0;
                    if (r_aov < 0.50 && r_bls < 0.50) {
                        early_dropped[i] = true;
                        (void)offload_vk_measure_device_latencies(i, &lat_info[i]);
                        offload_vk_device_tuning_t tun = {
                            .optimal_streams = (sdesc.recommended_streams > 0) ? sdesc.recommended_streams : 4,
                            .min_spares_work_aov = UINT64_MAX,
                            .min_spares_work_ihs = UINT64_MAX,
                            .max_spares_M = 20000U,
                            .gpu_vs_cpu_ratio = (r_aov > 0.01) ? r_aov : 0.05,
                            .gpu_spares_vs_cpu_ratio = (r_aov > 0.01) ? r_aov : 0.05,
                            .auto_offload = 0,
                            .eval_calibrated = 1,
                            .bls_gpu_vs_cpu_ratio = (r_bls > 0.01) ? r_bls : 0.05,
                            .gb_gpu_vs_cpu_ratio = (r_bls > 0.01) ? (r_bls * 0.6) : 0.03,
                            .bls_spares_beneficial = 1,
                            .gb_spares_beneficial = 1,
                            .eval_auto_offload = 0,
                            .bls_refine_mask = 0x0u,
                            .gb_refine_mask = 0x0u,
                            .latency_calibrated = 1,
                            .vk_init_ms = lat_info[i].vk_init_ms,
                            .nufft_cold_compile_ms = lat_info[i].nufft_cold_compile_ms,
                            .nufft_warm_load_ms = lat_info[i].nufft_warm_load_ms,
                            .eval_cold_compile_ms = lat_info[i].eval_cold_compile_ms,
                            .eval_warm_load_ms = lat_info[i].eval_warm_load_ms,
                            .readback_ms = lat_info[i].readback_ms,
                            .readback_gb_s = lat_info[i].readback_gb_s,
                            .eval_waves_per_cu = lat_info[i].eval_waves_per_cu,
                        };
                        if (lat_info[i].pipe_cache_file[0] != '\0') {
                            snprintf(tun.pipe_cache_file, sizeof(tun.pipe_cache_file), "%.127s", lat_info[i].pipe_cache_file);
                        }
                        offload_vk_save_device_tuning(info.name, &tun);
                        printf("    Device [%d] %s: weak iGPU (AoV=%.2fx, BLS=%.2fx CPU) — early drop-out, auto=off\n", i, info.name, r_aov, r_bls);
                        fflush(stdout);
                        continue;
                    }
                }

                offload_vk_generate_device_cache(i, level);
                if (offload_vk_measure_device_latencies(i, &lat_info[i]) == 0) {
                    printf(
                        "    Device [%d] %s: init=%.1f ms, NuFFT compile=%.1f ms -> cached=%.1f ms, GB/BLS compile=%.1f ms -> cached=%.1f ms, "
                        "readback=%.2f ms (%.1f GB/s), cache=%.1f KiB (%s), waves/CU=%d\n",
                        i, info.name, lat_info[i].vk_init_ms, lat_info[i].nufft_cold_compile_ms, lat_info[i].nufft_warm_load_ms,
                        lat_info[i].eval_cold_compile_ms, lat_info[i].eval_warm_load_ms, lat_info[i].readback_ms, lat_info[i].readback_gb_s,
                        (double)lat_info[i].pipe_cache_bytes / 1024.0, lat_info[i].pipe_cache_valid ? "valid" : "none", lat_info[i].eval_waves_per_cu);
                    fflush(stdout);
                }
            }

            /* [4/4] Empirical CPU vs GPU vs GPU+spares & m2/m3/m4/m6 refinement benchmark */
            printf("[4/4] Benchmarking CPU vs GPU vs GPU+spares throughput & peak refinement...\n");
            fflush(stdout);
            if (has_tmp) {
                typedef struct {
                    double fmax;
                    int d;
                    double oversamp;
                    bool is_aov;
                    int n_lcs;
                } spares_probe_t;
                const spares_probe_t probes_fast[] = {{50.0, 3, 5.0, true, 128}};
                const spares_probe_t probes_full[] = {
                    {5.0, 1, 10.0, true, 256}, {50.0, 3, 5.0, true, 256}, {50.0, 8, 5.0, true, 64}, {50.0, 3, 5.0, false, 256}, {50.0, 8, 5.0, false, 96},
                };
                const spares_probe_t *probes = (level == 0) ? probes_fast : probes_full;
                const int n_probes = (level == 0) ? 1 : (int)(sizeof(probes_full) / sizeof(probes_full[0]));

                for (int i = 0; i < ndevs; ++i) {
                    if (i < 32 && early_dropped[i]) continue;
                    VkCDeviceInfo info;
                    memset(&info, 0, sizeof(info));
                    if (ihs_vk_device_info(i, &info) != 0 || !info.is_gpu) continue;
                    offload_device_desc_t desc;
                    offload_vk_fill_desc(&info, topo, &desc);

                    offload_vk_ctx_t vctx = {.use_fp16 = false, .use_gpu_peakscan = true};
                    offload_backend_ops_t vops = {
                        .run_sweep = offload_vk_run_sweep,
                        .run_eval_grid = offload_vk_run_eval_grid,
                        .run_nufft_eval_peaks = offload_vk_run_nufft_eval_peaks,
                        .user_ctx = &vctx,
                        .returns_peaks = true,
                        .gpu_refine_mask = 0xEu,
                    };

                    /* 4a. Probe optimal stream count for default & exhaustive levels (skip in fast) */
                    int opt_streams = (desc.recommended_streams > 0) ? desc.recommended_streams : 8;
                    if (level >= 1) {
                        const int cand_streams[] = {4, 6, 8, 12, 16, 20, 24};
                        const int n_cand = (int)(sizeof(cand_streams) / sizeof(cand_streams[0]));
                        const int stream_lcs = (level >= 2) ? 256 : 128;
                        double best_rate = 0.0;
                        int best_s = opt_streams;
                        int max_s = (topo->total_workers < 32) ? topo->total_workers : 32;
                        for (int ci = 0; ci < n_cand; ++ci) {
                            int s = cand_streams[ci];
                            if (s > max_s) break;
                            offload_vk_set_device_streams(info.id, s);
                            desc.optimal_streams = s;
                            desc.spares_beneficial = -1;
                            int warm_s = (s * 2 > 16) ? (s * 2) : 16;
                            (void)bench_dispatcher_synthetic(tmp_path, warm_s, 5.0, 1, 10.0, true, topo, topo->total_workers, eff_bind, &desc, 1, &vops, NULL);
                            double r = bench_dispatcher_synthetic(tmp_path, stream_lcs, 5.0, 1, 10.0, true, topo, topo->total_workers, eff_bind, &desc, 1,
                                                                  &vops, NULL);
                            if (r > best_rate * 1.02) {
                                best_rate = r;
                                best_s = s;
                            }
                        }
                        opt_streams = best_s;
                        offload_vk_set_device_streams(info.id, opt_streams);
                        desc.optimal_streams = opt_streams;
                    }

                    /* 4b. Conditional spares calibration across (M, N, d, AoV/IHS) */
                    uint64_t min_aov = UINT64_MAX;
                    uint64_t min_ihs = UINT64_MAX;
                    double ref_gpu_rate = 0.0;
                    double ref_gs_rate = 0.0;
                    for (int pi = 0; pi < n_probes; ++pi) {
                        const spares_probe_t *pr = &probes[pi];
                        int nl = (level >= 2) ? (pr->n_lcs * 2) : pr->n_lcs;
                        uint64_t wscore = 0ULL;

                        desc.spares_beneficial = -1;
                        int warm_n = (opt_streams * 3 > 32) ? (opt_streams * 3) : 32;
                        (void)bench_dispatcher_synthetic(tmp_path, warm_n, pr->fmax, pr->d, pr->oversamp, pr->is_aov, topo, topo->total_workers, eff_bind,
                                                         &desc, 1, &vops, &wscore);
                        double gpu_rate = bench_dispatcher_synthetic(tmp_path, nl, pr->fmax, pr->d, pr->oversamp, pr->is_aov, topo, topo->total_workers,
                                                                     eff_bind, &desc, 1, &vops, NULL);
                        if (pr->is_aov && pr->d == 3) ref_gpu_rate = gpu_rate;

                        desc.spares_beneficial = 1;
                        desc.min_spares_work_aov = 1ULL;
                        desc.min_spares_work_ihs = 1ULL;
                        desc.gpu_vs_cpu_ratio = (cpu_rate > 1e-6 && gpu_rate > 0.0) ? (gpu_rate / cpu_rate) : 8.0;
                        double gs_rate = bench_dispatcher_synthetic(tmp_path, nl, pr->fmax, pr->d, pr->oversamp, pr->is_aov, topo, topo->total_workers,
                                                                    eff_bind, &desc, 1, &vops, NULL);
                        if (pr->is_aov && pr->d == 3) ref_gs_rate = gs_rate;
                        if (gs_rate > gpu_rate * 1.03) {
                            if (pr->is_aov && wscore < min_aov) min_aov = wscore;
                            if (!pr->is_aov && wscore < min_ihs) min_ihs = wscore;
                        }
                    }

                    /* 4c. GB/BLS (modes m3-m6) GPU throughput & spares calibration */
                    double bls_ratio_sum = 0.0, gb_ratio_sum = 0.0;
                    int bls_ratio_n = 0, gb_ratio_n = 0;
                    double best_bls_ratio = 0.0, best_gb_ratio = 0.0;
                    if (has_2k) {
                        /* Warmup + timed */
                        (void)bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.05, true, 24, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        double g_bls = bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.4, true, 24, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        (void)bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.5, false, 0, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        double g_gb = bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 4.0, false, 0, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        if (cpu_bls_2k > 1e3 && g_bls > 0.0) {
                            double r = g_bls / cpu_bls_2k;
                            bls_ratio_sum += r;
                            bls_ratio_n++;
                            if (r > best_bls_ratio) best_bls_ratio = r;
                        }
                        if (cpu_gb_2k > 1e3 && g_gb > 0.0) {
                            double r = g_gb / cpu_gb_2k;
                            gb_ratio_sum += r;
                            gb_ratio_n++;
                            if (r > best_gb_ratio) best_gb_ratio = r;
                        }
                    }
                    if (has_16k) {
                        double g_bls = bench_eval_synthetic(eval_dat_16k, 16384, 100.0, 1, 0.3, true, 24, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        double g_gb = bench_eval_synthetic(eval_dat_16k, 16384, 100.0, 1, 3.0, false, 0, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        if (cpu_bls_16k > 1e3 && g_bls > 0.0) {
                            double r = g_bls / cpu_bls_16k;
                            bls_ratio_sum += r;
                            bls_ratio_n++;
                            if (r > best_bls_ratio) best_bls_ratio = r;
                        }
                        if (cpu_gb_16k > 1e3 && g_gb > 0.0) {
                            double r = g_gb / cpu_gb_16k;
                            gb_ratio_sum += r;
                            gb_ratio_n++;
                            if (r > best_gb_ratio) best_gb_ratio = r;
                        }
                    }
                    if (has_43k) {
                        double g_bls = bench_eval_synthetic(eval_dat_43k, 43600, 100.0, 1, 0.4, true, 24, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        double g_gb = bench_eval_synthetic(eval_dat_43k, 43600, 100.0, 1, 4.0, false, 0, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        if (cpu_bls_43k > 1e3 && g_bls > 0.0) {
                            double r = g_bls / cpu_bls_43k;
                            bls_ratio_sum += r;
                            bls_ratio_n++;
                            if (r > best_bls_ratio) best_bls_ratio = r;
                        }
                        if (cpu_gb_43k > 1e3 && g_gb > 0.0) {
                            double r = g_gb / cpu_gb_43k;
                            gb_ratio_sum += r;
                            gb_ratio_n++;
                            if (r > best_gb_ratio) best_gb_ratio = r;
                        }
                    }
                    double bls_ratio = (bls_ratio_n > 0) ? (bls_ratio_sum / (double)bls_ratio_n) : 0.0;
                    double gb_ratio = (gb_ratio_n > 0) ? (gb_ratio_sum / (double)gb_ratio_n) : 0.0;

                    int bls_spares_ok = -1;
                    int gb_spares_ok = -1;
                    const char *sp_dat = has_43k ? eval_dat_43k : (has_16k ? eval_dat_16k : (has_2k ? eval_dat_2k : NULL));
                    int sp_M = has_43k ? 43600 : (has_16k ? 16384 : m_fast);
                    if (sp_dat && topo->total_workers >= 4) {
                        int n_batch = (level >= 2) ? 10 : 8;
                        double bls_fmax = has_43k ? 0.45 : (has_16k ? 0.60 : 0.80);
                        double gb_fmax = has_43k ? 4.0 : (has_16k ? 4.0 : 5.0);
                        desc.eval_calibrated = 1;
                        desc.bls_gpu_vs_cpu_ratio = (bls_ratio > 0.1) ? bls_ratio : 1.0;
                        desc.gb_gpu_vs_cpu_ratio = (gb_ratio > 0.1) ? gb_ratio : 1.0;

                        /* Measure spares first then GPU-only to avoid cold-boost bias favoring GPU-only. */
                        desc.bls_spares_beneficial = 1;
                        double g_sp_bls =
                            bench_eval_synthetic(sp_dat, sp_M, 100.0, n_batch, bls_fmax, true, 24, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        desc.bls_spares_beneficial = -1;
                        double g_only_bls =
                            bench_eval_synthetic(sp_dat, sp_M, 100.0, n_batch, bls_fmax, true, 24, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        if (g_sp_bls > g_only_bls * 1.02) bls_spares_ok = 1;

                        desc.gb_spares_beneficial = 1;
                        double g_sp_gb =
                            bench_eval_synthetic(sp_dat, sp_M, 100.0, n_batch, gb_fmax, false, 0, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        desc.gb_spares_beneficial = -1;
                        double g_only_gb =
                            bench_eval_synthetic(sp_dat, sp_M, 100.0, n_batch, gb_fmax, false, 0, topo, topo->total_workers, eff_bind, &desc, 1, &vops);
                        if (g_sp_gb > g_only_gb * 1.02) gb_spares_ok = 1;
                    }
                    /* 4d. Calibrate on-GPU vs on-CPU peak refinement for m2, m3, m4, m6 (BLS & GB) */
                    unsigned bls_rm = 0xEu, gb_rm = 0xEu; /* default: m3/m4/m6 on GPU, m2 on CPU */
                    const char *ref_dat = has_16k ? eval_dat_16k : (has_2k ? eval_dat_2k : NULL);
                    int ref_M = has_16k ? 16384 : m_fast;
                    if (ref_dat) {
                        const int ref_modes[4] = {2, 3, 4, 6};
                        const int ref_npeaks[4] = {64, 10, 10, 10};
                        const double ref_fmax_bls[4] = {10.0, 15.0, 4.0, 0.25};
                        const double ref_fmax_gb[4] = {10.0, 15.0, 4.0, 2.0};
                        bls_rm = 0u;
                        gb_rm = 0u;
                        for (int mi = 0; mi < 4; ++mi) {
                            int md = ref_modes[mi];
                            int npk = ref_npeaks[mi];
                            double t_gpu_b = bench_refine_mode(ref_dat, ref_M, 100.0, md, ref_fmax_bls[mi], true, 24, npk, topo, topo->total_workers, eff_bind,
                                                               info.id, &vops, true);
                            double t_cpu_b = bench_refine_mode(ref_dat, ref_M, 100.0, md, ref_fmax_bls[mi], true, 24, npk, topo, topo->total_workers, eff_bind,
                                                               info.id, &vops, false);
                            if (t_gpu_b <= t_cpu_b * 1.02) bls_rm |= (1u << mi);

                            double t_gpu_g = bench_refine_mode(ref_dat, ref_M, 100.0, md, ref_fmax_gb[mi], false, 0, npk, topo, topo->total_workers, eff_bind,
                                                               info.id, &vops, true);
                            double t_cpu_g = bench_refine_mode(ref_dat, ref_M, 100.0, md, ref_fmax_gb[mi], false, 0, npk, topo, topo->total_workers, eff_bind,
                                                               info.id, &vops, false);
                            if (t_gpu_g <= t_cpu_g * 1.02) gb_rm |= (1u << mi);
                        }
                    }

                    double min_auto_r = info.is_discrete_gpu ? 0.20 : 0.35;
                    int eval_auto_ok = (best_bls_ratio >= min_auto_r || best_gb_ratio >= min_auto_r) ? 1 : 0;
                    int eval_fp64 = offload_vk_query_eval_fp64(info.id);

                    double ratio = (cpu_rate > 1e-6 && ref_gpu_rate > 0.0) ? (ref_gpu_rate / cpu_rate) : 8.0;
                    double best_dev_rate = (ref_gs_rate > ref_gpu_rate) ? ref_gs_rate : ref_gpu_rate;
                    double gs_ratio = (cpu_rate > 1e-6 && best_dev_rate > 0.0) ? (best_dev_rate / cpu_rate) : ratio;
                    /* Discrete GPUs always stay auto-eligible; integrated GPUs are auto-enabled
                     * only when empirically faster than CPU-only by >= 5% (e.g. Vega 11 / Radeon 780M APUs). */
                    int auto_ok = (info.is_discrete_gpu || best_dev_rate >= cpu_rate * 1.05) ? 1 : 0;
                    offload_vk_device_tuning_t tun = {
                        .optimal_streams = opt_streams,
                        .min_spares_work_aov = min_aov,
                        .min_spares_work_ihs = min_ihs,
                        .max_spares_M = 20000U,
                        .gpu_vs_cpu_ratio = ratio,
                        .gpu_spares_vs_cpu_ratio = gs_ratio,
                        .auto_offload = auto_ok,
                        .eval_calibrated = (bls_ratio_n > 0 || gb_ratio_n > 0) ? 1 : 0,
                        .bls_gpu_vs_cpu_ratio = bls_ratio,
                        .gb_gpu_vs_cpu_ratio = gb_ratio,
                        .bls_spares_beneficial = bls_spares_ok,
                        .gb_spares_beneficial = gb_spares_ok,
                        .eval_auto_offload = eval_auto_ok,
                        .bls_refine_mask = bls_rm,
                        .gb_refine_mask = gb_rm,
                        .latency_calibrated = (i < 32) ? 1 : 0,
                        .vk_init_ms = (i < 32) ? lat_info[i].vk_init_ms : 0.0,
                        .nufft_cold_compile_ms = (i < 32) ? lat_info[i].nufft_cold_compile_ms : 0.0,
                        .nufft_warm_load_ms = (i < 32) ? lat_info[i].nufft_warm_load_ms : 0.0,
                        .eval_cold_compile_ms = (i < 32) ? lat_info[i].eval_cold_compile_ms : 0.0,
                        .eval_warm_load_ms = (i < 32) ? lat_info[i].eval_warm_load_ms : 0.0,
                        .readback_ms = (i < 32) ? lat_info[i].readback_ms : 0.0,
                        .readback_gb_s = (i < 32) ? lat_info[i].readback_gb_s : 0.0,
                        .eval_waves_per_cu = (i < 32) ? lat_info[i].eval_waves_per_cu : 0,
                    };
                    if (i < 32 && lat_info[i].pipe_cache_file[0] != '\0') {
                        snprintf(tun.pipe_cache_file, sizeof(tun.pipe_cache_file), "%.127s", lat_info[i].pipe_cache_file);
                    }
                    offload_vk_save_device_tuning(info.name, &tun);

                    char aov_s[32], ihs_s[32];
                    if (min_aov == UINT64_MAX)
                        snprintf(aov_s, sizeof(aov_s), "off");
                    else
                        snprintf(aov_s, sizeof(aov_s), ">=%llu", (unsigned long long)min_aov);
                    if (min_ihs == UINT64_MAX)
                        snprintf(ihs_s, sizeof(ihs_s), "off");
                    else
                        snprintf(ihs_s, sizeof(ihs_s), ">=%llu", (unsigned long long)min_ihs);
                    printf("      [%d] %s: streams=%d, CPU=%.0f lc/s, GPU(d3)=%.0f lc/s (%.2fx, +spares=%.2fx), spares(AoV:%s, IHS:%s), auto=%s\n", info.id,
                           info.name, opt_streams, cpu_rate, ref_gpu_rate, ratio, gs_ratio, aov_s, ihs_s, auto_ok ? "on" : "off");
                    printf("          GB/BLS(m3-m6): prec=%s, BLS=%.2fx (spares:%s), GB=%.2fx (spares:%s), auto=%s\n", eval_fp64 ? "fp64" : "df", bls_ratio,
                           bls_spares_ok > 0 ? "on" : "off", gb_ratio, gb_spares_ok > 0 ? "on" : "off", eval_auto_ok ? "on" : "off");
                    printf("          Peak refine (BLS): m2=%s m3=%s m4=%s m6=%s | (GB): m2=%s m3=%s m4=%s m6=%s\n", (bls_rm & 1u) ? "GPU" : "CPU",
                           (bls_rm & 2u) ? "GPU" : "CPU", (bls_rm & 4u) ? "GPU" : "CPU", (bls_rm & 8u) ? "GPU" : "CPU", (gb_rm & 1u) ? "GPU" : "CPU",
                           (gb_rm & 2u) ? "GPU" : "CPU", (gb_rm & 4u) ? "GPU" : "CPU", (gb_rm & 8u) ? "GPU" : "CPU");
                    fflush(stdout);
                }
                unlink(tmp_path);
            }
            if (has_2k) unlink(eval_dat_2k);
            if (has_16k) unlink(eval_dat_16k);
            if (has_43k) unlink(eval_dat_43k);
        } else {
            printf("[3/4] No Vulkan GPU detected — skipping GPU calibration.\n");
            printf("[4/4] Skipped (CPU-only host).\n");
        }
    } else {
        printf("[3/4] Vulkan disabled via IHSNPEAKS_VULKAN=0 — skipping GPU calibration.\n");
        printf("[4/4] Skipped (Vulkan disabled).\n");
    }
#else
    printf("[3/4] Built without Vulkan offload — skipping GPU calibration.\n");
    printf("[4/4] Skipped (CPU-only build).\n");
#endif

    free_topology(topo);
    ihs_vk_shutdown();
    printf("Calibration profile saved under ~/.ihsnpeaks/\n");
    return saved_topo == 0 ? 0 : 1;
}

/* Returns false when the derived output path does not fit; callers must abort
 * instead of silently writing somewhere else. List targets get ".out.tsv" so the
 * input list is never overwritten. */
static bool build_batch_output_path(const char *target, bool is_list, char *out_file, size_t out_file_size) {
    char target_path[PATH_MAX];
    int written = snprintf(target_path, sizeof(target_path), "%s", target);
    if (written < 0 || (size_t)written >= sizeof(target_path)) return false;

    size_t len = strlen(target_path);
    while (len > 1U && target_path[len - 1U] == '/') {
        target_path[--len] = '\0';
    }

    char *slash = strrchr(target_path, '/');
    char *dot = strrchr(target_path, '.');
    if (dot && (!slash || dot > slash)) {
        *dot = '\0';
    }

    const char *suffix = is_list ? ".out.tsv" : ".tsv";
    written = snprintf(out_file, out_file_size, "%s%s", target_path, suffix);
    return written >= 0 && (size_t)written < out_file_size;
}

int main(int argc, char *argv[]) {
    g_print_offload_devices_fn = offload_vk_print_devices;
    if (argc > 1) {
        if (strcmp(argv[1], "--help") == 0 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "h") == 0) {
            print_help(argv);
            return 0;
        }
        int gen_level = 2;
        if (match_generate_invocation(argc, argv, &gen_level)) {
            return run_generate_mode(gen_level);
        }
    }
    cpu_scaling_apply_cached();
    if (argc < 3) {
        print_help(argv);
        return 1;
    }
    parameters params = read_parameters(argc, argv);
    int mutex_rc = pthread_mutex_init(&params.mutex, NULL);
    if (mutex_rc != 0) {
        fprintf(stderr, "Failed to initialize output mutex: %s\n", strerror(mutex_rc));
        free_parameters(&params);
        return 1;
    }
    params.mutex_initialized = true;
    // A list target is always batch, even when it holds a single file: its
    // results must go to <list>.out.tsv rather than the terminal.
    const bool single_target = (kv_size(params.targets) == 1U && !params.isList);
    int nThreads = sysconf(_SC_NPROCESSORS_ONLN);
    if (nThreads < 1) nThreads = 1;
    if (params.jobs < nThreads && params.jobs > 0) {
        nThreads = params.jobs;
    }

    // Probe hardware topology (L3 domains, cores, SMT).
    // Auto-saves ~/.ihsnpeaks/hwloc_config on first run.
    topo_config_t *topo = NULL;
    bool topology_probed = false;
    if (params.bind_mode == BIND_FALSE) {
        // bind=false: skip hwloc probe entirely (OS handles scheduling).
        topology_probed = false;
    } else {
        topo = load_or_probe_topology(params.generate, nThreads);
        if (!topo) {
            fprintf(stderr, "Failed to probe hardware topology via hwloc\n");
            free_parameters(&params);
            return 1;
        }
        topology_probed = true;
    }

    if (params.generate) {
        if (topo) free_topology(topo);
        free_parameters(&params);
        return 0;
    }

    // Resolve effective bind mode for batch dispatch.
    bool use_hwloc_bind = true;
    if (params.bind_mode == BIND_FALSE) {
        use_hwloc_bind = false;
    } else if (params.bind_mode == BIND_AUTO) {
        if (!topology_probed) {
            topo = load_or_probe_topology(false, nThreads);
            if (!topo) {
                fprintf(stderr, "Failed to probe hardware topology via hwloc\n");
                free_parameters(&params);
                return 1;
            }
            topology_probed = true;
        }
        if (topo->num_numa_nodes > 1) {
            use_hwloc_bind = true;
            params.bind_mode = BIND_STRICT;  // Multi-NUMA: default to strict PU pinning
        } else {
            use_hwloc_bind = false;
        }
    }

    if (topology_probed) {
        if (single_target && topo->total_cores >= 1) {
            // Single target: m5+ direct GB-grid modes can use all logical PUs;
            // m0-m4 NuFFT/AoV sweeps stay capped at one worker per physical core.
            nThreads = mode_uses_direct_gb_grid(params.mode) ? topo->total_workers : topo->total_cores;
        } else {
            nThreads = topo->total_workers;  // batch: use all logical PUs
        }
        if (nThreads < 1) nThreads = 1;
        if (params.jobs > 0 && nThreads > params.jobs) nThreads = params.jobs;  // keep explicit -j cap
    }

    int effective_bind_mode = use_hwloc_bind ? params.bind_mode : BIND_FALSE;

    offload_device_desc_t offload_devs[MAX_OFFLOAD_DEVICES];
    int num_offload_devs = offload_vk_resolve_devices(&params, topo, offload_devs, MAX_OFFLOAD_DEVICES);
    if (num_offload_devs < 0) {
        if (topo) free_topology(topo);
        free_parameters(&params);
        ihs_vk_shutdown();
        return 1;
    }
    offload_vk_ctx_t vk_ctx = {0};
    unsigned refine_mask = offload_vk_resolve_refine_mask(&params, offload_devs, num_offload_devs);
    /* Use on-GPU peak-scan + CUB-parity KV radix sort when -s spectrum output is disabled. */
    offload_backend_ops_t vk_ops = offload_vk_make_ops(&vk_ctx, &params, !params.spectrum, refine_mask);
    const offload_backend_ops_t *active_offload_ops = (num_offload_devs > 0 && vk_ops.run_sweep != NULL) ? &vk_ops : NULL;

    int planned_workers = nThreads;
    bool cache_capped = false;
    if (!single_target && topology_probed && topo) {
        size_t targetCount = kv_size(params.targets);
        int cap_jobs = nThreads;
        if (targetCount > 0U && (size_t)cap_jobs > targetCount) {
            cap_jobs = (targetCount > INT32_MAX) ? INT32_MAX : (int)targetCount;
        }
        batch_role_plan_t preview = batch_plan_roles(topo, &params, offload_devs, num_offload_devs, cap_jobs, effective_bind_mode);
        if (preview.n_workers > 0) {
            planned_workers = preview.n_workers;
            cache_capped = preview.cache_capped;
        }
        batch_role_plan_free(&preview);
    }

    size_t cache_bytes_per_thread = (planned_workers > 1) ? topo_l2_l3_bytes_per_thread(topo, planned_workers, use_hwloc_bind) : 0U;
    initialize_nufft_plan(&params, cache_bytes_per_thread);

    if (params.debug) {
        if (topology_probed) print_topology_summary(topo);
        print_parameters(&params);
        const char *bind_label = "false (OS scheduling)";
        if (effective_bind_mode == BIND_STRICT) {
            bind_label = "strict (hwloc PU pinning)";
        } else if (effective_bind_mode == BIND_CACHE) {
            bind_label = "cache (L3 die affinity)";
        }
        printf("\tEffective bind: %s\n", bind_label);
        kt_thread_sched_t worker_sched = batch_default_compute_sched(&params);
        if (worker_sched.policy == KT_POLICY_IDLE) {
            printf("\tWorker scheduling: SCHED_IDLE\n");
        } else {
            printf("\tWorker scheduling: %s (nice %d)\n", kt_sched_policy_name(worker_sched.policy), (int)worker_sched.nice_val);
        }
        if (!single_target) {
            printf("\tBatch workers: %d%s\n", planned_workers, cache_capped ? " (L2+L3 cache-capped)" : "");
        }
        if (num_offload_devs > 0) {
            printf("\tActive offload devices (%d):", num_offload_devs);
            for (int d = 0; d < num_offload_devs; ++d) {
                int eff_s = (offload_devs[d].optimal_streams > 0) ? offload_devs[d].optimal_streams : offload_devs[d].recommended_streams;
                printf(" [id=%d %s streams=%d NUMA=%d]", offload_devs[d].device_id, offload_devs[d].is_discrete ? "dGPU" : "iGPU", eff_s,
                       offload_devs[d].numa_node_idx);
            }
            printf("\n");
            if (params.mode >= 3) {
                printf("\tOffload GB/BLS precision: %s\n", offload_vk_query_eval_fp64(offload_devs[0].device_id) ? "fp64" : "df");
            }
            if (params.mode == 2 || params.mode == 3 || params.mode == 4 || params.mode == 6) {
                unsigned bit = (params.mode == 2) ? 1u : ((params.mode == 3) ? 2u : ((params.mode == 4) ? 4u : 8u));
                printf("\tPeak refinement (-m%d): %s\n", params.mode, (refine_mask & bit) ? "on-GPU" : "on-CPU");
            }
        } else {
            printf("\tActive offload devices: none (CPU only)\n");
        }
    }
    // Output results
    // for (size_t i = 0; i < kv_size(params.targets); i++) {printf("File: %s\n", kv_A(params.targets, i).path);}
    // printf("File: %s\n", kv_A(params.targets, kv_size(params.targets)-1).path);

    if (single_target) {
        // printf("Single file mode\n");
        buffer_t buffer = {0};  // initalize the pointers to NULL to avoid segfaults
        if (alloc_buffer(&buffer, &params) != 0) {
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }
        const bool single_offload = (active_offload_ops != NULL && params.mode >= 0 && params.mode <= 6);
        const char *no_sp_env = getenv("IHSNPEAKS_NO_SPARES");
        const bool m6_cpu_refine = (params.mode == 6) && ((vk_ops.gpu_refine_mask & 8u) == 0u);
        const bool single_cpu_refine_pool =
            single_offload && nThreads > 1 &&
            ((params.mode == 1) || (params.mode == 2 && ((vk_ops.gpu_refine_mask & 1u) == 0u)) || (params.mode == 3 && ((vk_ops.gpu_refine_mask & 2u) == 0u)) ||
             (params.mode == 4 && ((vk_ops.gpu_refine_mask & 4u) == 0u)) || m6_cpu_refine);
        const bool allow_hybrid_single = single_offload && !m6_cpu_refine && mode_uses_direct_eval_grid(params.mode) && nThreads >= 4 && !params.idle &&
                                         !params.sweepObserver && !(no_sp_env && no_sp_env[0] != '\0' && strcmp(no_sp_env, "0") != 0) &&
                                         (nThreads - num_offload_devs >= 2);
        kt_forpool_t *directPool = NULL;
        kt_thread_sched_t direct_sched = batch_default_compute_sched(&params);
        if (allow_hybrid_single) {
            directPool = kt_forpool_init_ex(nThreads - num_offload_devs, kt_sched_idle());
        } else if (single_cpu_refine_pool) {
            directPool = kt_forpool_init_ex(nThreads, direct_sched);
        } else if (!single_offload && nThreads > 1) {
            if (mode_uses_direct_eval_grid(params.mode)) {
                directPool = kt_forpool_init_ex(nThreads, direct_sched);
            } else if (!mode_uses_direct_gb_grid(params.mode)) {
                // m0-m4: allocate per-worker buffers for parallel NuFFT/AoV sweep.
                // Workers only need their frequency slice of the power grid, which is
                // grown lazily at sweep time, so allocate them without the spectrum-sized
                // power array (aggressive memory reduction).
                params.nbuffers = nThreads;
                if (alloc_buffers(&params) != 0) {
                    free_buffer(&buffer);
                    if (topo) free_topology(topo);
                    free_parameters(&params);
                    return 1;
                }
                bool saved_spectrum = params.spectrum;
                params.spectrum = false;
                for (int i = 0; i < params.nbuffers; i++) {
                    if (alloc_buffer(params.buffers[i], &params) != 0) {
                        params.spectrum = saved_spectrum;
                        free_buffer(&buffer);
                        if (topo) free_topology(topo);
                        free_parameters(&params);
                        return 1;
                    }
                }
                params.spectrum = saved_spectrum;
                directPool = kt_forpool_init_ex(nThreads, direct_sched);
            }
        }
        if (single_offload) {
            int dev_ids[MAX_OFFLOAD_DEVICES];
            for (int d = 0; d < num_offload_devs; ++d) dev_ids[d] = offload_devs[d].device_id;
            process_target_offload_ex(kv_A(params.targets, 0).path, kv_A(params.targets, 0).label, &buffer, &params, false, active_offload_ops, dev_ids,
                                      num_offload_devs, (allow_hybrid_single || single_cpu_refine_pool) ? directPool : NULL);
        } else {
            process_target(kv_A(params.targets, 0).path, kv_A(params.targets, 0).label, &buffer, &params, false, directPool);
        }
        // print_buffer(&buffer);
        // process the data here
        if (directPool) kt_forpool_destroy(directPool);
        free_buffer(&buffer);
        if (topo) free_topology(topo);
        free_parameters(&params);
        ihs_vk_shutdown();
        return 0;
    }  // end the program's execution here if only one target is provided'

    // to avoid asigning more, than 1 thread per target
    else {
        char outputFilePath[PATH_MAX];
        if (!build_batch_output_path(params.target, params.isList, outputFilePath, sizeof(outputFilePath))) {
            fprintf(stderr, "Output path for target '%s' is too long (max %d bytes)\n", params.target, PATH_MAX - 1);
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }

        // Create the output file
        FILE *outputFile = fopen(outputFilePath, "w");
        if (outputFile == NULL) {
            perror("Failed to create the output file");
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }
        const char *coordinateLabel = params.outputPeriod ? "period" : "freq";
        const char *bestFitLabel = params.outputPeriod ? "best_fit_period" : "best_fit_frequency";
        const eval_method_t *evalMethod = eval_method_for_params(&params);
        const char *powerLabel = evalMethod->peak_power_label;
        int hdr_rc = 0;
        if (params_may_use_aov(&params) && params.mode < 1) {
            hdr_rc = fprintf(outputFile, "Input_file\t%s\t%s\t\t[%s, %s, R2]\n", bestFitLabel, powerLabel, coordinateLabel, powerLabel);
        } else if (params.mode < 1) {
            hdr_rc = fprintf(outputFile, "Input_file\t%s\t%s\t\t[%s, %s]\n", bestFitLabel, powerLabel, coordinateLabel, powerLabel);
        } else {
            if (evalMethod->width_label) {
                hdr_rc = fprintf(outputFile, "Input_file\t%s\t%s\t\t[%s, amp, %s, %s]\n", bestFitLabel, powerLabel, coordinateLabel, evalMethod->stat_label,
                                 evalMethod->width_label);
            } else {
                hdr_rc = fprintf(outputFile, "Input_file\t%s\t%s\t\t[%s, amp, %s]\n", bestFitLabel, powerLabel, coordinateLabel, evalMethod->stat_label);
            }
        }
        if (hdr_rc < 0 || ferror(outputFile) || fclose(outputFile) != 0) {
            perror("Failed to write header to output file");
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }

        // Set the params.outFile pointer to the full path
        params.outFile = strdup(outputFilePath);
        if (!params.outFile) {
            fprintf(stderr, "Failed to allocate output file path\n");
            if (topo) free_topology(topo);
            free_parameters(&params);
            return 1;
        }
        printf("Output file's path: %s\n", outputFilePath);
        fflush(stdout);

        size_t targetCount = kv_size(params.targets);
        clock_gettime(CLOCK_MONOTONIC, &params.batch_start_time);
        params.iter_count = 0;

        bool splitDirectBatch = false;
        if (!active_offload_ops && mode_uses_direct_eval_grid(params.mode) && nThreads > 0) {
            size_t filesPerWorker = (targetCount + (size_t)nThreads - 1U) / (size_t)nThreads;
            splitDirectBatch = filesPerWorker < 5U;
        }

        if (splitDirectBatch) {
            params.nbuffers = 1;
            if (alloc_buffers(&params) != 0) {
                if (topo) free_topology(topo);
                free_parameters(&params);
                return 1;
            }
            kt_forpool_t *directPool = NULL;
            if (nThreads > 1) {
                directPool = kt_forpool_init_ex(nThreads, batch_default_compute_sched(&params));
            }
            int permile = (int)targetCount / 1000;
            if (permile == 0) permile = 1;
            if (!params.buffers[0]->allocated) {
                if (alloc_buffer(params.buffers[0], &params) != 0) {
                    if (directPool) kt_forpool_destroy(directPool);
                    if (topo) free_topology(topo);
                    free_parameters(&params);
                    return 1;
                }
            }
            for (size_t i = 0; i < targetCount; ++i) {
                process_target(kv_A(params.targets, i).path, kv_A(params.targets, i).label, params.buffers[0], &params, true, directPool);
                fprint_buffer(params.buffers[0], &params);
                int current = (int)i + 1;
                if (current % permile == 0 || (size_t)current == targetCount) {
                    float progress = (float)current * 100.0f / (float)targetCount;
                    double elapsed = elapsed_seconds_since(&params.batch_start_time);
                    char time_buf[64];
                    if (elapsed > 0.001 && current > 0) {
                        double remaining_sec = (double)(targetCount - (size_t)current) * elapsed / (double)current;
                        format_time_remaining(remaining_sec, time_buf, sizeof(time_buf));
                    } else {
                        snprintf(time_buf, sizeof(time_buf), "calculating...");
                    }
                    printf("\rComputation in progress: %.1f%% complete | %s%s", progress, time_buf, (size_t)current == targetCount ? "\n" : "");
                    fflush(stdout);
                }
            }
            int io_failed = __atomic_load_n(&params.io_error, __ATOMIC_RELAXED);
            if (directPool) kt_forpool_destroy(directPool);
            if (topo) free_topology(topo);
            free_parameters(&params);
            return io_failed ? 1 : 0;
        }

        // Unified barrier-free persistent worker dispatch (handles both bound and unbound modes)
        clock_gettime(CLOCK_MONOTONIC, &params.batch_start_time);
        params.iter_count = 0;
        l3_dispatcher_t *disp = l3_dispatcher_create_ex(&params, topo, effective_bind_mode, nThreads, offload_devs, num_offload_devs, active_offload_ops);
        if (!disp) {
            fprintf(stderr, "Failed to create batch dispatcher\n");
            if (topo) free_topology(topo);
            free_parameters(&params);
            ihs_vk_shutdown();
            return 1;
        }

        bool dispatch_ok = l3_dispatcher_run(disp);

        for (int i = 0; i < params.nbuffers; i++) {
            fprint_buffer(params.buffers[i], &params);
        }

        int io_failed = __atomic_load_n(&params.io_error, __ATOMIC_RELAXED);
        l3_dispatcher_destroy(disp);
        if (topo) free_topology(topo);
        free_parameters(&params);
        ihs_vk_shutdown();

        return (!dispatch_ok || io_failed) ? 1 : 0;
    }
}
