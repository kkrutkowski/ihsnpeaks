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
    int saved_topo = save_topology_config(topo);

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
            printf("[3/4] Warming Vulkan pipeline caches, capability probes & autotune (%d GPU%s)...\n", n_gpus, n_gpus == 1 ? "" : "s");
            fflush(stdout);
            for (int i = 0; i < ndevs; ++i) {
                VkCDeviceInfo info;
                memset(&info, 0, sizeof(info));
                if (ihs_vk_device_info(i, &info) != 0 || !info.is_gpu) continue;
                offload_vk_generate_device_cache(i, level);
            }

            /* [4/4] Empirical CPU vs GPU vs GPU+spares benchmark */
            printf("[4/4] Benchmarking CPU vs GPU vs GPU+spares throughput...\n");
            fflush(stdout);
            char tmp_path[128];
            snprintf(tmp_path, sizeof(tmp_path), "/tmp/ihsnpeaks_gen_%d.dat", (int)getpid());
            FILE *tf = fopen(tmp_path, "w");
            if (tf) {
                const int M = 500;
                for (int k = 0; k < M; ++k) {
                    double t = (double)k * (1000.0 / (double)M) + 0.13 * sin((double)k * 1.7);
                    double y = 15.0 + 0.25 * sin(6.283185307179586 * 1.2345 * t) + 0.01 * cos((double)k * 3.1);
                    fprintf(tf, "%.6f %.6f 0.010000\n", t, y);
                }
                fclose(tf);

                int eff_bind = (topo->num_numa_nodes > 1) ? BIND_STRICT : BIND_FALSE;
                int min_cpu_lcs = (topo->total_workers > 0) ? topo->total_workers : 16;
                int cpu_lcs = (level == 0) ? min_cpu_lcs : (level >= 2 ? min_cpu_lcs * 4 : min_cpu_lcs * 2);

                double cpu_rate = bench_dispatcher_synthetic(tmp_path, cpu_lcs, 50.0, 3, 5.0, true, topo, topo->total_workers, eff_bind, NULL, 0, NULL, NULL);
                /* Persist measured CPU throughput into cpu_scaling.conf */
                cpu_scaling_cache_t csc;
                if (cpu_scaling_cache_load(&csc)) {
                    csc.cpu_lc_per_s = cpu_rate;
                    cpu_scaling_cache_save(&csc);
                }

                typedef struct {
                    double fmax;
                    int d;
                    double oversamp;
                    bool is_aov;
                    int n_lcs;
                } spares_probe_t;
                const spares_probe_t probes_fast[] = {{50.0, 3, 5.0, true, 24}};
                const spares_probe_t probes_full[] = {
                    {5.0, 1, 10.0, true, 128}, {50.0, 3, 5.0, true, 64}, {50.0, 8, 5.0, true, 32}, {50.0, 3, 5.0, false, 64}, {50.0, 8, 5.0, false, 48},
                };
                const spares_probe_t *probes = (level == 0) ? probes_fast : probes_full;
                const int n_probes = (level == 0) ? 1 : (int)(sizeof(probes_full) / sizeof(probes_full[0]));

                for (int i = 0; i < ndevs; ++i) {
                    VkCDeviceInfo info;
                    memset(&info, 0, sizeof(info));
                    if (ihs_vk_device_info(i, &info) != 0 || !info.is_gpu) continue;
                    offload_device_desc_t desc;
                    offload_vk_fill_desc(&info, topo, &desc);

                    offload_vk_ctx_t vctx = {.use_fp16 = false, .use_gpu_peakscan = true};
                    offload_backend_ops_t vops = {.run_sweep = offload_vk_run_sweep, .user_ctx = &vctx, .returns_peaks = true};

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
                            (void)bench_dispatcher_synthetic(tmp_path, s, 5.0, 1, 10.0, true, topo, topo->total_workers, eff_bind, &desc, 1, &vops, NULL);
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
                        (void)bench_dispatcher_synthetic(tmp_path, 8, pr->fmax, pr->d, pr->oversamp, pr->is_aov, topo, topo->total_workers, eff_bind, &desc, 1,
                                                         &vops, &wscore);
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

                    double ratio = (cpu_rate > 1e-6 && ref_gpu_rate > 0.0) ? (ref_gpu_rate / cpu_rate) : 8.0;
                    double best_dev_rate = (ref_gs_rate > ref_gpu_rate) ? ref_gs_rate : ref_gpu_rate;
                    /* Discrete GPUs always stay auto-eligible; integrated GPUs are auto-enabled
                     * only when empirically faster than CPU-only by >= 5% (e.g. Vega 11 / Radeon 780M APUs). */
                    int auto_ok = (info.is_discrete_gpu || best_dev_rate >= cpu_rate * 1.05) ? 1 : 0;
                    offload_vk_device_tuning_t tun = {
                        .optimal_streams = opt_streams,
                        .min_spares_work_aov = min_aov,
                        .min_spares_work_ihs = min_ihs,
                        .max_spares_M = 20000U,
                        .gpu_vs_cpu_ratio = ratio,
                        .auto_offload = auto_ok,
                    };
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
                    printf("      [%d] %s: streams=%d, CPU=%.0f lc/s, GPU(d3)=%.0f lc/s (%.1fx), spares(AoV:%s, IHS:%s), auto=%s\n", info.id, info.name,
                           opt_streams, cpu_rate, ref_gpu_rate, ratio, aov_s, ihs_s, auto_ok ? "on" : "off");
                    fflush(stdout);
                }
                unlink(tmp_path);
            }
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
    /* Use on-GPU peak-scan + CUB-parity KV radix sort when -s spectrum output is disabled. */
    offload_backend_ops_t vk_ops = offload_vk_make_ops(&vk_ctx, &params, !params.spectrum);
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
        kt_forpool_t *directPool = NULL;
        kt_thread_sched_t direct_sched = batch_default_compute_sched(&params);
        if (nThreads > 1) {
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
        if (active_offload_ops && params.mode >= 0 && params.mode <= 2) {
            process_target_offload(kv_A(params.targets, 0).path, kv_A(params.targets, 0).label, &buffer, &params, false, active_offload_ops,
                                   offload_devs[0].device_id);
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
        if (mode_uses_direct_eval_grid(params.mode) && nThreads > 0) {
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
