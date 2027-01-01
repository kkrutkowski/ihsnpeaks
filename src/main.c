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
    p.maxFreqCount = (uint32_t)(p.fmax * 1000.0 * (double)p.oversamplingFactor * (double)p.nterms * 0.5) + 64U;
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

static double bench_eval_synthetic(const char *dat_path, int M, double span, int n_lcs, double fmax_val, bool is_bls, int bls_widths, sort_mode_t sort_mode,
                                   topo_config_t *topo, int nThreads, int effective_bind_mode, const offload_device_desc_t *devs, int ndevs,
                                   const offload_backend_ops_t *ops) {
    char *fake_argv[4] = {(char *)"ihsnpeaks", (char *)dat_path, (char *)"5.0", NULL};
    parameters p = init_parameters(3, fake_argv);
    p.fmin = 0.0;
    p.fmax = fmax_val;
    p.mode = 5;
    p.gbEvalMode = is_bls ? GB_EVAL_BLS : GB_EVAL_GBLS;
    p.sortMode = sort_mode;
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

static double now_mono_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

/* Micro-benchmark single-thread CPU physical cost constants (ns):
 *  - .dat readout + preprocess (slope + per-file overhead)
 *  - AoV O(d^2) Levinson solve (3-point exact quadratic at d=1,3,8) + Bayes lnFAP extra
 *  - IHS per-harmonic power accumulation (d=1 vs d=8)
 *  - All 3 sorting regimes: csort (per-pt + per-bin), rhsort (M<=128), radix (M>128)
 *  - BLS prefix-sum + per-width scan (w=1 vs w=24) & GB 4-pass blur
 * Runs entirely in L2+L3 cache (<60 ms total) with no DRAM wall assumed. */
static void calibrate_cpu_physical_model(cpu_scaling_cache_t *csc) {
    if (!csc) return;
    volatile double sink = 0.0;

    /* 1. .dat readout + preprocess (M=256 vs M=8192) */
    char p256[128], p8192[128];
    snprintf(p256, sizeof(p256), "/tmp/ihsnpeaks_rd256_%d.dat", (int)getpid());
    snprintf(p8192, sizeof(p8192), "/tmp/ihsnpeaks_rd8192_%d.dat", (int)getpid());
    double read_ns_pt = 28.0, read_file_ns = 15000.0;
    if (write_synth_eval_dat(p256, 256, 100.0) == 0 && write_synth_eval_dat(p8192, 8192, 100.0) == 0) {
        char *argv_r[4] = {(char *)"ihsnpeaks", p8192, (char *)"5.0", NULL};
        parameters pr = init_parameters(3, argv_r);
        pr.maxLen = 8192U;
        pr.avgLen = 8192U;
        pr.maxSize = 8192U * 48U;
        pr.maxFreqCount = 256U;
        pr.mode = 0;
        initialize_nufft_plan(&pr, 0U);
        buffer_t br = {0};
        if (alloc_buffer(&br, &pr) == 0) {
            read_dat(p256, &br);
            read_dat(p8192, &br);
            const int r1 = 64, r2 = 16;
            double t0 = now_mono_ns();
            for (int k = 0; k < r1; ++k) {
                read_dat(p256, &br);
                sink += (double)br.y[0];
            }
            double ns256 = (now_mono_ns() - t0) / (double)r1;
            t0 = now_mono_ns();
            for (int k = 0; k < r2; ++k) {
                read_dat(p8192, &br);
                sink += (double)br.y[0];
            }
            double ns8192 = (now_mono_ns() - t0) / (double)r2;
            if (ns8192 > ns256) {
                read_ns_pt = (ns8192 - ns256) / (8192.0 - 256.0);
                if (read_ns_pt < 2.0) read_ns_pt = 2.0;
                read_file_ns = ns256 - 256.0 * read_ns_pt;
                if (read_file_ns < 500.0) read_file_ns = 500.0;
            }
            free_buffer(&br);
        }
        free_parameters(&pr);
    }
    unlink(p256);
    unlink(p8192);

    /* 2. AoV O(d^2) Levinson solve (d=1, 3, 8) + Bayes lnFAP extra */
    VEC Rr[17], Ri[17], Yr[17], Yi[17], Xr[17], Xi[17], Ar[17], Ai[17];
    for (int k = 0; k < 17; ++k) {
        Rr[k] = SET_VEC((k == 0) ? 10.0f : (0.04f / (float)k));
        Ri[k] = SET_VEC((k == 0) ? 0.0f : (-0.02f / (float)k));
        Yr[k] = SET_VEC(0.15f / (float)(k + 1));
        Yi[k] = SET_VEC(-0.10f / (float)(k + 1));
    }
    const int ds[3] = {1, 3, 8};
    double aov_t[3] = {4.0, 12.0, 45.0};
    for (int di = 0; di < 3; ++di) {
        size_t n = (size_t)(2 * ds[di] + 1);
        const int iters = (ds[di] >= 8) ? 2048 : 8192;
        for (int w = 0; w < 64; ++w) {
            VEC c = aov_solve_levinson_vec(n, Rr, Ri, Yr, Yi, Xr, Xi, Ar, Ai);
            sink += (double)c.values[0];
        }
        double best_ns = 1e30;
        for (int rep = 0; rep < 3; ++rep) {
            double t0 = now_mono_ns();
            for (int k = 0; k < iters; ++k) {
                Rr[1].values[0] = 0.04f + 1e-6f * (float)(k & 15);
                VEC c = aov_solve_levinson_vec(n, Rr, Ri, Yr, Yi, Xr, Xi, Ar, Ai);
                sink += (double)c.values[0] + (double)Xr[0].values[0];
            }
            double ns = (now_mono_ns() - t0) / ((double)iters * (double)VEC_LEN);
            if (ns < best_ns) best_ns = ns;
        }
        aov_t[di] = best_ns;
    }
    /* Exact 3-point Lagrange quadratic through (1, t0), (3, t1), (8, t2) */
    double f13 = (aov_t[1] - aov_t[0]) / 2.0;
    double f38 = (aov_t[2] - aov_t[1]) / 5.0;
    double c2 = (f38 - f13) / 7.0;
    double c1 = f13 - 4.0 * c2;
    double c0 = aov_t[0] - f13 + 3.0 * c2;
    if (c2 < 0.02) c2 = 0.02;
    if (c1 < 0.0) c1 = 0.0;
    if (c0 < 0.05) c0 = 0.05;

    float r2_b[256], cond_b[256], nll_b[256];
    for (int k = 0; k < 256; ++k) {
        r2_b[k] = 0.01f + 0.002f * (float)(k & 63);
        cond_b[k] = 15.0f + 0.25f * (float)(k & 31);
    }
    nll_convert_spectrum_bayes_batch(r2_b, cond_b, nll_b, 256U, 3, 500);
    double t0_b = now_mono_ns();
    for (int k = 0; k < 512; ++k) {
        nll_convert_spectrum_bayes_batch(r2_b, cond_b, nll_b, 256U, 3, 500);
        sink += (double)nll_b[k & 255];
    }
    double bayes_ns = (now_mono_ns() - t0_b) / (512.0 * 256.0);
    if (bayes_ns < 0.5) bayes_ns = 0.5;

    /* 3. IHS power accumulation (d=1 vs d=8) */
    float *ihs_r = (float *)malloc(4096U * sizeof(float));
    float *ihs_i = (float *)malloc(4096U * sizeof(float));
    float *ihs_p = (float *)malloc(4096U * sizeof(float));
    double ihs_d1 = 0.35, ihs_d0 = 0.80;
    if (ihs_r && ihs_i && ihs_p) {
        for (int k = 0; k < 4096; ++k) {
            ihs_r[k] = 0.01f * (float)(k & 31);
            ihs_i[k] = -0.01f * (float)((k + 7) & 31);
        }
        double it[2] = {0.5, 3.0};
        const int id[2] = {1, 8};
        for (int di = 0; di < 2; ++di) {
            double t0 = now_mono_ns();
            for (int rep = 0; rep < 256; ++rep) {
                memset(ihs_p, 0, 4096U * sizeof(float));
                for (int h = 0; h < id[di]; ++h) {
                    for (int k = 0; k < 4096; ++k) ihs_p[k] += ihs_r[k] * ihs_r[k] + ihs_i[k] * ihs_i[k];
                }
                sink += (double)ihs_p[rep & 4095];
            }
            it[di] = (now_mono_ns() - t0) / (256.0 * 4096.0);
        }
        ihs_d1 = (it[1] - it[0]) / 7.0;
        if (ihs_d1 < 0.05) ihs_d1 = 0.05;
        ihs_d0 = it[0] - ihs_d1;
        if (ihs_d0 < 0.05) ihs_d0 = 0.05;
    }
    free(ihs_r);
    free(ihs_i);
    free(ihs_p);

    /* 4. Three CPU sorting regimes (csort-6..10, rhsort M<=128, radix M>128) + BLS prefix/scan + GB blur */
    double sort_csort_pt = 4.5, sort_csort_bin = 1.0, sort_rh_pt = 14.0, sort_rad_pt = 9.0;
    double bls_pre_pt = 2.5, bls_scan_pt_w = 0.45, gb_blur_pt = 4.0;
    char pe96[128], pe512[128], pe4096[128];
    snprintf(pe96, sizeof(pe96), "/tmp/ihsnpeaks_ev96_%d.dat", (int)getpid());
    snprintf(pe512, sizeof(pe512), "/tmp/ihsnpeaks_ev512_%d.dat", (int)getpid());
    snprintf(pe4096, sizeof(pe4096), "/tmp/ihsnpeaks_ev4096_%d.dat", (int)getpid());
    if (write_synth_eval_dat(pe96, 96, 100.0) == 0 && write_synth_eval_dat(pe512, 512, 100.0) == 0 && write_synth_eval_dat(pe4096, 4096, 100.0) == 0) {
        char *argv_e[4] = {(char *)"ihsnpeaks", pe4096, (char *)"5.0", NULL};
        parameters pe = init_parameters(3, argv_e);
        pe.maxLen = 4096U;
        pe.avgLen = 4096U;
        pe.maxSize = 4096U * 48U;
        pe.maxFreqCount = 256U;
        pe.mode = 5;
        pe.blsMinRelWidth = 0.01;
        pe.blsMaxRelWidth = 0.15;
        pe.gbAlpha = 0.125f;
        initialize_nufft_plan(&pe, 0U);
        buffer_t b96 = {0}, b512 = {0}, b4096 = {0};
        bool ok96 = (alloc_buffer(&b96, &pe) == 0);
        bool ok512 = ok96 && (alloc_buffer(&b512, &pe) == 0);
        bool ok4096 = ok512 && (alloc_buffer(&b4096, &pe) == 0);
        if (ok4096) {
            read_dat(pe96, &b96);
            read_dat(pe512, &b512);
            read_dat(pe4096, &b4096);

            /* 4a. Pure csort64_fixed at M=4096 (1024 bins) + phase key gen to separate sort vs unpack/prefix */
            uint64_t *kv_in = (uint64_t *)malloc(4096U * sizeof(uint64_t));
            uint64_t *kv_out = (uint64_t *)malloc(4096U * sizeof(uint64_t));
            double t_csort_pure_4096 = 18000.0;
            if (kv_in && kv_out) {
                for (int k = 0; k < 4096; ++k) kv_in[k] = phase_pack_index(phase_key_10(b4096.x[k] * 1.2345), (uint32_t)k);
                csort64_fixed(kv_in, 4096U, kv_out, 1024U);
                double t0 = now_mono_ns();
                for (int r = 0; r < 256; ++r) {
                    double freq = 1.1 + 0.001 * (double)r;
                    for (int k = 0; k < 4096; ++k) kv_in[k] = phase_pack_index(phase_key_10(b4096.x[k] * freq), (uint32_t)k);
                    csort64_fixed(kv_in, 4096U, kv_out, 1024U);
                    sink += (double)kv_out[r & 4095];
                }
                t_csort_pure_4096 = (now_mono_ns() - t0) / 256.0;
            }
            free(kv_in);
            free(kv_out);

            /* 4b. BLS M=4096 csort-10 w=1 vs w=24 -> exact scan slope */
            pe.sortMode = SORT_MODE_CSORT_10;
            pe.blsWidthCount = 1;
            (void)get_bls_result(&b4096, &pe, 1.2345, false);
            double t0 = now_mono_ns();
            for (int r = 0; r < 128; ++r) {
                eval_result_t res = get_bls_result(&b4096, &pe, 1.1 + 0.0017 * (double)r, false);
                sink += (double)res.likelihood;
            }
            double t_bls_c10_w1 = (now_mono_ns() - t0) / 128.0;

            pe.blsWidthCount = 24;
            (void)get_bls_result(&b4096, &pe, 1.2345, false);
            t0 = now_mono_ns();
            for (int r = 0; r < 64; ++r) {
                eval_result_t res = get_bls_result(&b4096, &pe, 1.1 + 0.0017 * (double)r, false);
                sink += (double)res.likelihood;
            }
            double t_bls_c10_w24 = (now_mono_ns() - t0) / 64.0;
            if (t_bls_c10_w24 > t_bls_c10_w1) {
                bls_scan_pt_w = (t_bls_c10_w24 - t_bls_c10_w1) / (23.0 * 4096.0);
                if (bls_scan_pt_w < 0.05) bls_scan_pt_w = 0.05;
            }

            /* 4c. csort-6 vs csort-10 at M=512 (w=1) -> exact per-bin cost */
            pe.blsWidthCount = 1;
            pe.sortMode = SORT_MODE_CSORT_6;
            (void)get_bls_result(&b512, &pe, 1.2345, false);
            t0 = now_mono_ns();
            for (int r = 0; r < 512; ++r) {
                eval_result_t res = get_bls_result(&b512, &pe, 1.1 + 0.0017 * (double)r, false);
                sink += (double)res.likelihood;
            }
            double t_c6_512 = (now_mono_ns() - t0) / 512.0;

            pe.sortMode = SORT_MODE_CSORT_10;
            (void)get_bls_result(&b512, &pe, 1.2345, false);
            t0 = now_mono_ns();
            for (int r = 0; r < 512; ++r) {
                eval_result_t res = get_bls_result(&b512, &pe, 1.1 + 0.0017 * (double)r, false);
                sink += (double)res.likelihood;
            }
            double t_c10_512 = (now_mono_ns() - t0) / 512.0;
            sort_csort_bin = (t_c10_512 - t_c6_512) / (1024.0 - 64.0);
            if (sort_csort_bin < 0.05) sort_csort_bin = 0.05;
            if (sort_csort_bin > 8.0) sort_csort_bin = 8.0;

            sort_csort_pt = (t_csort_pure_4096 - 1024.0 * sort_csort_bin) / 4096.0;
            if (sort_csort_pt < 0.5) sort_csort_pt = 0.5;
            bls_pre_pt = (t_bls_c10_w1 - t_csort_pure_4096) / 4096.0 - bls_scan_pt_w;
            if (bls_pre_pt < 0.25) bls_pre_pt = 0.25;

            /* 4d. Robin Hood sort (M=96 <= 128) and 2-pass LSD radix sort (M=4096 > 128) */
            pe.sortMode = SORT_MODE_RHSORT_16;
            pe.blsWidthCount = 1;
            (void)get_bls_result(&b96, &pe, 1.2345, false);
            t0 = now_mono_ns();
            for (int r = 0; r < 1024; ++r) {
                eval_result_t res = get_bls_result(&b96, &pe, 1.1 + 0.0017 * (double)r, false);
                sink += (double)res.likelihood;
            }
            double t_rh_96 = (now_mono_ns() - t0) / 1024.0;
            sort_rh_pt = (t_rh_96 / 96.0) - bls_pre_pt - bls_scan_pt_w;
            if (sort_rh_pt < 1.0) sort_rh_pt = 1.0;

            (void)get_bls_result(&b4096, &pe, 1.2345, false);
            t0 = now_mono_ns();
            for (int r = 0; r < 128; ++r) {
                eval_result_t res = get_bls_result(&b4096, &pe, 1.1 + 0.0017 * (double)r, false);
                sink += (double)res.likelihood;
            }
            double t_rad_4096 = (now_mono_ns() - t0) / 128.0;
            sort_rad_pt = (t_rad_4096 / 4096.0) - bls_pre_pt - bls_scan_pt_w;
            if (sort_rad_pt < 1.0) sort_rad_pt = 1.0;

            /* 4e. GBLS 4-pass blur at M=4096 (csort-10) */
            pe.sortMode = SORT_MODE_CSORT_10;
            float amp_g = 0.0f, ll_g = 0.0f;
            (void)get_r2(&b4096, 1.2345, &amp_g, false, pe.gbAlpha, pe.gbClamp, NORM_L2, pe.sortMode, &ll_g);
            t0 = now_mono_ns();
            for (int r = 0; r < 128; ++r) {
                float r2 = get_r2(&b4096, 1.1 + 0.0017 * (double)r, &amp_g, false, pe.gbAlpha, pe.gbClamp, NORM_L2, pe.sortMode, &ll_g);
                sink += (double)r2;
            }
            double t_gb_4096 = (now_mono_ns() - t0) / 128.0;
            gb_blur_pt = (t_gb_4096 - (4096.0 * sort_csort_pt + 1024.0 * sort_csort_bin)) / 4096.0;
            if (gb_blur_pt < 0.5) gb_blur_pt = 0.5;
        }
        if (ok96) free_buffer(&b96);
        if (ok512) free_buffer(&b512);
        if (ok4096) free_buffer(&b4096);
        free_parameters(&pe);
    }
    unlink(pe96);
    unlink(pe512);
    unlink(pe4096);
    (void)sink;

    csc->phys_model_valid = 1;
    csc->read_ns_per_pt = read_ns_pt;
    csc->read_file_ns = read_file_ns;
    csc->aov_solve_d2_ns = c2;
    csc->aov_solve_d1_ns = c1;
    csc->aov_solve_d0_ns = c0;
    csc->aov_bayes_extra_ns = bayes_ns;
    csc->ihs_d1_ns = ihs_d1;
    csc->ihs_d0_ns = ihs_d0;
    csc->sort_csort_ns_pt = sort_csort_pt;
    csc->sort_csort_bin_ns = sort_csort_bin;
    csc->sort_rhsort_ns_pt = sort_rh_pt;
    csc->sort_radix_ns_pt = sort_rad_pt;
    csc->bls_prefix_ns_pt = bls_pre_pt;
    csc->bls_scan_ns_pt_w = bls_scan_pt_w;
    csc->gb_blur_ns_pt = gb_blur_pt;

    /* 5. Anchor per-frequency finish/bitrev/peakscan floor (ihs_d0_ns, aov_solve_d0_ns) against
     *    a short single-thread end-to-end process_target() call (~15 ms total) so the analytical
     *    1-thread NuFFT model matches real 1T wall-clock execution without missing transpose/scan overhead. */
    char p500[128];
    snprintf(p500, sizeof(p500), "/tmp/ihsnpeaks_n500_%d.dat", (int)getpid());
    if (write_synth_eval_dat(p500, 500, 1000.0) == 0) {
        const nufft1_scaling_t *sc = nufft1_get_scaling();
        double pre_ns = (sc->phys_valid && sc->pswf43_pre_ns_pt > 0.0) ? sc->pswf43_pre_ns_pt : 14.0;
        double spr_ns = (sc->phys_valid && sc->pswf43_spread_ns_pt > 0.0) ? sc->pswf43_spread_ns_pt : 30.0;
        for (int is_aov = 0; is_aov <= 1; ++is_aov) {
            char *argv_n[4] = {(char *)"ihsnpeaks", p500, (char *)"20.0", NULL};
            parameters pn = init_parameters(3, argv_n);
            pn.fmax = 20.0;
            pn.nterms = 3;
            pn.mode = 0;
            pn.periodogramMethod = is_aov ? PERIODOGRAM_AOV : PERIODOGRAM_IHS;
            pn.statistic = STATISTIC_RAW;
            pn.oversamplingFactor = 5.0;
            pn.threshold = 1000.0;
            pn.isFile = true;
            pn.maxLen = 500U;
            pn.avgLen = 500U;
            pn.maxSize = 32768U;
            double nf = 20.0 * 1000.0 * 5.0 * 3.0 * 0.5; /* 150,000 */
            pn.maxFreqCount = (uint32_t)nf + 64U;
            pn.autoAllowAov = (is_aov != 0);
            pn.outFile = (char *)"/dev/null";
            initialize_nufft_plan(&pn, 0U);
            buffer_t bn = {0};
            if (alloc_buffer(&bn, &pn) == 0) {
                process_target(p500, "cal", &bn, &pn, true, NULL);
                double t0 = now_mono_ns();
                for (int r = 0; r < 3; ++r) process_target(p500, "cal", &bn, &pn, true, NULL);
                double meas_ns = (now_mono_ns() - t0) / 3.0;
                int blk = (int)pn.gridLen;
                double blk_eff = (double)pn.outputLen;
                double n_bat = ceil(nf / ((double)VEC_LEN * blk_eff));
                if (n_bat < 1.0) n_bat = 1.0;
                int lg = 4;
                while ((1 << lg) < blk && lg < 16) ++lg;
                double t_fft = (sc->phys_valid && sc->fft_breadth_ns[lg - NUFFT1_FFT_LOG_MIN] > 0.0) ? sc->fft_breadth_ns[lg - NUFFT1_FFT_LOG_MIN]
                                                                                                     : ((double)(2 * blk * VEC_LEN) * 0.85);
                double n_fac = is_aov ? 6.0 : 3.0;
                double n_spr = is_aov ? (2.35 * 3.0) : 3.0;
                double n_ffts = is_aov ? 9.0 : 3.0;
                double base_ns = (read_file_ns + 500.0 * read_ns_pt) + n_fac * 500.0 * pre_ns + n_bat * (n_spr * 500.0 * spr_ns + n_ffts * t_fft);
                double rem_per_f = (meas_ns - base_ns) / nf;
                if (is_aov) {
                    double d0_eff = rem_per_f - (9.0 * c2 + 3.0 * c1);
                    if (d0_eff > c0) csc->aov_solve_d0_ns = d0_eff;
                } else {
                    double i0_eff = rem_per_f - 3.0 * ihs_d1;
                    if (i0_eff > ihs_d0) csc->ihs_d0_ns = i0_eff;
                }
                free_buffer(&bn);
            }
            pn.outFile = NULL;
            free_parameters(&pn);
        }
        unlink(p500);
    }
}

#if defined(IHSNPEAKS_HAS_VULKAN) && IHSNPEAKS_HAS_VULKAN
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

#if defined(IHSNPEAKS_HAS_VULKAN) && IHSNPEAKS_HAS_VULKAN
static int scan_suspended_pci_gpus(char bdfs[][32], int max_bdfs) {
    int count = 0;
#    if defined(__linux__)
    DIR *dir = opendir("/sys/bus/pci/devices");
    if (!dir) return 0;
    struct dirent *ent;
    while ((ent = readdir(dir)) != NULL && count < max_bdfs) {
        if (ent->d_name[0] == '.') continue;
        char cpath[512], spath[512], buf[64];
        snprintf(cpath, sizeof(cpath), "/sys/bus/pci/devices/%s/class", ent->d_name);
        FILE *cf = fopen(cpath, "r");
        if (!cf) continue;
        bool is_disp = (fgets(buf, sizeof(buf), cf) != NULL && strncmp(buf, "0x03", 4) == 0);
        fclose(cf);
        if (!is_disp) continue;
        snprintf(spath, sizeof(spath), "/sys/bus/pci/devices/%s/power/runtime_status", ent->d_name);
        FILE *sf = fopen(spath, "r");
        if (!sf) continue;
        bool is_susp = (fgets(buf, sizeof(buf), sf) != NULL && strncmp(buf, "suspended", 9) == 0);
        fclose(sf);
        if (is_susp) {
            snprintf(bdfs[count], 32, "%.31s", ent->d_name);
            count++;
        }
    }
    closedir(dir);
#    else
    (void)bdfs;
    (void)max_bdfs;
#    endif
    return count;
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

    /* [2/4] CPU NuFFT + convolution/BLS scaling + physical cost model calibration */
    const char *cpu_done = getenv("IHSNPEAKS_GEN_CPU_DONE");
    cpu_scaling_cache_t csc_mem;
    if (!cpu_scaling_cache_load(&csc_mem)) memset(&csc_mem, 0, sizeof(csc_mem));
    if (!cpu_done || cpu_done[0] == '\0' || strcmp(cpu_done, "0") == 0) {
        printf("[2/4] Calibrating CPU NuFFT & convolution/BLS scaling (%s)...\n", IHSNPEAKS_VARIANT_NAME);
        fflush(stdout);
        nufft1_scaling_t sc;
        nufft1_calibrate_runtime(&sc, level);
        nufft1_set_scaling(&sc);
        conv_scaling_t conv_sc;
        conv_calibrate_runtime(&conv_sc, level);
        conv_set_scaling(&conv_sc);
        calibrate_cpu_physical_model(&csc_mem);
        csc_mem.cpu_eff_threads_batch = (double)nThreads * 0.65;
        csc_mem.cpu_eff_threads_single = (double)nThreads * 0.55;
        cpu_scaling_cache_upsert(&csc_mem, IHSNPEAKS_VARIANT_NAME, &sc, &conv_sc);
        snprintf(csc_mem.best_variant, sizeof(csc_mem.best_variant), "%s", IHSNPEAKS_VARIANT_NAME);
        cpu_scaling_cache_save(&csc_mem);
        char conv_sum[160];
        conv_format_summary(&conv_sc, conv_sum, sizeof(conv_sum));
        printf("      %s: alpha=%.3f b_alpha=%.3f cobravo=%d beta43=%.3f gamma43=%.3f (%.2f ns/pt)\n", IHSNPEAKS_VARIANT_NAME, sc.f_alpha, sc.f_b_alpha,
               sc.f_bitrev_cobravo, sc.pswf43_beta, sc.pswf43_gamma, sc.bench_score_ns);
        printf("      %s conv: %s\n", IHSNPEAKS_VARIANT_NAME, conv_sum);
        fflush(stdout);
    } else {
        if (!csc_mem.phys_model_valid) {
            calibrate_cpu_physical_model(&csc_mem);
            cpu_scaling_cache_save(&csc_mem);
        }
        printf("[2/4] CPU NuFFT & convolution/BLS scaling already calibrated across all supported ISAs.\n");
        fflush(stdout);
    }

    /* Prepare synthetic benchmarks & measure CPU multi-thread scaling baselines (used by
     * both physical CPU model eff_threads and GPU early drop-out / comparisons). */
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
    int m_fast = (level == 0) ? 8192 : 1024;
    bool has_2k = (write_synth_eval_dat(eval_dat_2k, m_fast, 100.0) == 0);
    bool has_16k = (level >= 1) && (write_synth_eval_dat(eval_dat_16k, 16384, 100.0) == 0);
    bool has_43k = (level >= 1) && (write_synth_eval_dat(eval_dat_43k, 43600, 100.0) == 0);

    double cpu_bls_2k = 0.0, cpu_gb_2k = 0.0;
    double cpu_bls_16k = 0.0, cpu_gb_16k = 0.0;
    double cpu_bls_43k = 0.0, cpu_gb_43k = 0.0;
    if (has_2k) {
        cpu_bls_2k = bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.4, true, 24, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
        cpu_gb_2k = bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 4.0, false, 0, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
    }
    if (has_16k) {
        cpu_bls_16k = bench_eval_synthetic(eval_dat_16k, 16384, 100.0, 1, 0.3, true, 24, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
        cpu_gb_16k = bench_eval_synthetic(eval_dat_16k, 16384, 100.0, 1, 3.0, false, 0, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
    }
    if (has_43k) {
        cpu_bls_43k = bench_eval_synthetic(eval_dat_43k, 43600, 100.0, 1, 0.4, true, 24, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
        cpu_gb_43k = bench_eval_synthetic(eval_dat_43k, 43600, 100.0, 1, 4.0, false, 0, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, NULL, 0, NULL);
    }
    double cpu_bls_rate = (cpu_bls_43k > 0.0) ? cpu_bls_43k : ((cpu_bls_16k > 0.0) ? cpu_bls_16k : cpu_bls_2k);
    double cpu_gb_rate = (cpu_gb_43k > 0.0) ? cpu_gb_43k : ((cpu_gb_16k > 0.0) ? cpu_gb_16k : cpu_gb_2k);

    /* Calibrate effective multi-core thread scaling factors from analytical 1T model vs measured */
    if (cpu_scaling_cache_load(&csc_mem)) {
        csc_mem.cpu_lc_per_s = cpu_rate;
        if (cpu_bls_rate > 1e3) csc_mem.cpu_bls_pts_per_s = cpu_bls_rate;
        if (cpu_gb_rate > 1e3) csc_mem.cpu_gb_pts_per_s = cpu_gb_rate;
        if (csc_mem.phys_model_valid) {
            double max_eff = (double)topo->total_workers * 1.15;
            if (max_eff < 1.0) max_eff = 1.0;
            if (cpu_rate > 1.0 && has_tmp) {
                /* 1-thread analytical cost for (M=500, N=375k, d=3, AoV, PSWF43) */
                const nufft1_scaling_t *sc = nufft1_get_scaling();
                const double nf_ref = 50.0 * 1000.0 * 5.0 * 3.0 * 0.5; /* 375,000 */
                int blk =
                    nufft1_optimize_plan_size((int)nf_ref, 500, 3, 1, sc->f_b_alpha, sc->pswf43_beta, sc->pswf43_pre, sc->pswf43_gamma, sc->f_b_fft_ratio, 1);
                if (blk < 16) blk = 16;
                double blk_eff = (double)nufft1_pswf43_output_len_for_plan(blk);
                double n_bat = ceil(nf_ref / ((double)VEC_LEN * blk_eff));
                if (n_bat < 1.0) n_bat = 1.0;
                int lg = 4;
                while ((1 << lg) < blk && lg < 16) ++lg;
                double t_fft = (sc->phys_valid && sc->fft_breadth_ns[lg - NUFFT1_FFT_LOG_MIN] > 0.0) ? sc->fft_breadth_ns[lg - NUFFT1_FFT_LOG_MIN]
                                                                                                     : ((double)(2 * blk * VEC_LEN) * 0.85);
                double pre_ns = (sc->phys_valid && sc->pswf43_pre_ns_pt > 0.0) ? sc->pswf43_pre_ns_pt : 14.0;
                double spr_ns = (sc->phys_valid && sc->pswf43_spread_ns_pt > 0.0) ? sc->pswf43_spread_ns_pt : 30.0;
                double t1_ns = (csc_mem.read_file_ns + 500.0 * csc_mem.read_ns_per_pt) + 6.0 * 500.0 * pre_ns +
                               n_bat * (2.35 * 3.0 * 500.0 * spr_ns + 9.0 * t_fft) +
                               nf_ref * (9.0 * csc_mem.aov_solve_d2_ns + 3.0 * csc_mem.aov_solve_d1_ns + csc_mem.aov_solve_d0_ns);
                double eff_b = (t1_ns * 1e-9) * cpu_rate;
                if (eff_b < 1.0) eff_b = 1.0;
                if (eff_b > max_eff) eff_b = max_eff;
                csc_mem.cpu_eff_threads_batch = eff_b;
            }
            if (cpu_bls_rate > 1e3) {
                double m_ref = (cpu_bls_43k > 0.0) ? 43600.0 : ((cpu_bls_16k > 0.0) ? 16384.0 : (double)m_fast);
                int w_min = (int)ceil(0.01 * m_ref);
                if (w_min < 1) w_min = 1;
                sort_mode_t sm = sort_resolve_bls(SORT_MODE_AUTO, (uint32_t)m_ref, w_min);
                double t_sort_ref = 0.0;
                if (sm == SORT_MODE_RHSORT_16) {
                    t_sort_ref = m_ref * ((m_ref <= 128.0) ? csc_mem.sort_rhsort_ns_pt : csc_mem.sort_radix_ns_pt);
                } else {
                    double bins = (double)(1U << sort_mode_bits(sm));
                    t_sort_ref = m_ref * csc_mem.sort_csort_ns_pt + bins * csc_mem.sort_csort_bin_ns;
                }
                double eval1_ns = t_sort_ref + m_ref * (csc_mem.bls_prefix_ns_pt + 24.0 * csc_mem.bls_scan_ns_pt_w);
                double pred_1t_rate = (m_ref * 24.0) / (eval1_ns * 1e-9);
                double eff_s = (pred_1t_rate > 1.0) ? (cpu_bls_rate / pred_1t_rate) : ((double)topo->total_workers * 0.45);
                if (eff_s < 1.0) eff_s = 1.0;
                if (eff_s > max_eff) eff_s = max_eff;
                csc_mem.cpu_eff_threads_single = eff_s;
            }
            printf(
                "      CPU physical model: read=%.1f ns/pt (+%.1f us/file), AoV=%.2f*d^2+%.2f*d+%.2f ns/f, sort(csort=%.1f, rh=%.1f, radix=%.1f ns/pt), "
                "BLS=%.1f+%.2f*W ns/pt, GB=%.1f ns/pt, eff_threads=%.1f(batch)/%.1f(single)\n",
                csc_mem.read_ns_per_pt, csc_mem.read_file_ns * 1e-3, csc_mem.aov_solve_d2_ns, csc_mem.aov_solve_d1_ns, csc_mem.aov_solve_d0_ns,
                csc_mem.sort_csort_ns_pt, csc_mem.sort_rhsort_ns_pt, csc_mem.sort_radix_ns_pt, csc_mem.bls_prefix_ns_pt, csc_mem.bls_scan_ns_pt_w,
                csc_mem.gb_blur_ns_pt, csc_mem.cpu_eff_threads_batch, csc_mem.cpu_eff_threads_single);
            fflush(stdout);
        }
        cpu_scaling_cache_save(&csc_mem);
    }

    /* [3/4] Vulkan GPU probes, pipelines & autotune + [4/4] empirical GPU vs GPU+spares */
#if defined(IHSNPEAKS_HAS_VULKAN) && IHSNPEAKS_HAS_VULKAN
    if (!offload_vk_runtime_disabled_by_env()) {
        /* Snapshot any PCIe D3cold suspended GPUs BEFORE Vulkan enumerates & wakes them */
        char suspended_bdfs[8][32];
        int n_susp_bdfs = scan_suspended_pci_gpus(suspended_bdfs, 8);
        double t_vk_enum0 = now_mono_ns();
        int ndevs = ihs_vk_device_count();
        double vk_enum_ms = (now_mono_ns() - t_vk_enum0) * 1e-6;

        int n_gpus = 0;
        for (int i = 0; i < ndevs; ++i) {
            VkCDeviceInfo info;
            memset(&info, 0, sizeof(info));
            if (ihs_vk_device_info(i, &info) == 0 && info.is_gpu) n_gpus++;
        }
        if (n_gpus > 0) {
            printf("[3/4] Warming Vulkan pipeline caches, capability probes & autotune (%d GPU%s)...\n", n_gpus, n_gpus == 1 ? "" : "s");
            fflush(stdout);
            VkCDeviceLatencyInfo lat_info[32];
            memset(lat_info, 0, sizeof(lat_info));
            bool early_dropped[32];
            memset(early_dropped, 0, sizeof(early_dropped));
            char dev_bdfs[32][32];
            memset(dev_bdfs, 0, sizeof(dev_bdfs));
            double dev_d3_ms[32];
            memset(dev_d3_ms, 0, sizeof(dev_d3_ms));

            for (int i = 0; i < ndevs && i < 32; ++i) {
                VkCDeviceInfo info;
                memset(&info, 0, sizeof(info));
                if (ihs_vk_device_info(i, &info) != 0 || !info.is_gpu) continue;

                if (info.has_pci_bus) {
                    snprintf(dev_bdfs[i], sizeof(dev_bdfs[i]), "%04x:%02x:%02x.%x", info.pci_domain, info.pci_bus, info.pci_device, info.pci_function);
                } else {
                    snprintf(dev_bdfs[i], sizeof(dev_bdfs[i]), "-");
                }
                bool was_susp = false;
                for (int sb = 0; sb < n_susp_bdfs; ++sb) {
                    if (strcmp(dev_bdfs[i], suspended_bdfs[sb]) == 0) {
                        was_susp = true;
                        break;
                    }
                }
                offload_vk_device_tuning_t prev_tun;
                bool has_prev = offload_vk_load_device_tuning(info.name, &prev_tun);
                if (was_susp && vk_enum_ms > 400.0) {
                    dev_d3_ms[i] = vk_enum_ms - 150.0;
                } else if (has_prev && prev_tun.d3cold_wake_ms > 100.0 && offload_vk_pci_bdf_has_auto_pm(dev_bdfs[i])) {
                    dev_d3_ms[i] = prev_tun.d3cold_wake_ms;
                } else if (info.is_discrete_gpu && offload_vk_pci_bdf_has_auto_pm(dev_bdfs[i])) {
                    dev_d3_ms[i] = 2200.0;
                } else {
                    dev_d3_ms[i] = 0.0;
                }

                /* Early drop-out screen for integrated GPUs: run in-memory throwaway screen
                 * (level = -1 -> zero disk writes). Weak iGPUs (<0.50x CPU on both AoV & BLS)
                 * skip exhaustive warming, latency measurement, and spares/refine sweeps! */
                if (!info.is_discrete_gpu && has_tmp && cpu_rate > 1.0) {
                    offload_vk_generate_device_cache(i, -1);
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
                    double ig_bls = has_2k ? bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.15, true, 24, SORT_MODE_AUTO, topo, topo->total_workers,
                                                                  eff_bind, &sdesc, 1, &sops)
                                           : 0.0;
                    double r_aov = ig_aov / cpu_rate;
                    double r_bls = (cpu_bls_2k > 1e3) ? (ig_bls / cpu_bls_2k) : 0.0;
                    if (r_aov < 0.50 && r_bls < 0.50) {
                        early_dropped[i] = true;
                        offload_vk_device_tuning_t tun;
                        memset(&tun, 0, sizeof(tun));
                        tun.optimal_streams = (sdesc.recommended_streams > 0) ? sdesc.recommended_streams : 4;
                        tun.min_spares_work_aov = UINT64_MAX;
                        tun.min_spares_work_ihs = UINT64_MAX;
                        tun.max_spares_M = 20000U;
                        tun.gpu_vs_cpu_ratio = (r_aov > 0.01) ? r_aov : 0.05;
                        tun.gpu_spares_vs_cpu_ratio = tun.gpu_vs_cpu_ratio;
                        tun.auto_offload = 0;
                        tun.eval_calibrated = 1;
                        tun.bls_gpu_vs_cpu_ratio = (r_bls > 0.01) ? r_bls : 0.05;
                        tun.gb_gpu_vs_cpu_ratio = (r_bls > 0.01) ? (r_bls * 0.6) : 0.03;
                        tun.bls_spares_beneficial = -1;
                        tun.gb_spares_beneficial = -1;
                        tun.eval_auto_offload = 0;
                        tun.bls_refine_mask = 0x0u;
                        tun.gb_refine_mask = 0x0u;
                        snprintf(tun.pipe_cache_file, sizeof(tun.pipe_cache_file), "-");
                        snprintf(tun.pci_bdf, sizeof(tun.pci_bdf), "%.31s", dev_bdfs[i]);
                        tun.d3cold_wake_ms = 0.0;
                        offload_vk_save_device_tuning(info.name, &tun);
                        printf("    Device [%d] %s: weak iGPU (AoV=%.2fx, BLS=%.2fx CPU) — early drop-out, auto=off (no disk cache)\n", i, info.name, r_aov,
                               r_bls);
                        fflush(stdout);
                        continue;
                    }
                }

                offload_vk_generate_device_cache(i, level);
                if (offload_vk_measure_device_latencies(i, &lat_info[i]) == 0) {
                    printf(
                        "    Device [%d] %s: init=%.1f ms (D3cold=%.0f ms), NuFFT compile=%.1f ms -> cached=%.1f ms, GB/BLS compile=%.1f ms -> cached=%.1f ms, "
                        "readback=%.2f ms (%.1f GB/s), VRAM=%.0f GB/s, L2=%.1f MiB, cache=%.1f KiB (%s), waves/CU=%d\n",
                        i, info.name, lat_info[i].vk_init_ms, dev_d3_ms[i], lat_info[i].nufft_cold_compile_ms, lat_info[i].nufft_warm_load_ms,
                        lat_info[i].eval_cold_compile_ms, lat_info[i].eval_warm_load_ms, lat_info[i].readback_ms, lat_info[i].readback_gb_s,
                        lat_info[i].vram_gb_s, (double)lat_info[i].l2_cache_bytes / 1048576.0, (double)lat_info[i].pipe_cache_bytes / 1024.0,
                        lat_info[i].pipe_cache_valid ? "valid" : "none", lat_info[i].eval_waves_per_cu);
                    fflush(stdout);
                }
            }

            /* [4/4] Empirical CPU vs GPU vs GPU+spares & m2/m3/m4/m6 refinement benchmark */
            printf("[4/4] Benchmarking CPU vs GPU vs GPU+spares throughput & peak refinement...\n");
            fflush(stdout);
            int enabled_ids[32];
            int n_enabled = 0;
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

                    /* 4b. Conditional spares calibration across (M, N, d, AoV/IHS) + GPU NuFFT model fit */
                    uint64_t min_aov = UINT64_MAX;
                    uint64_t min_ihs = UINT64_MAX;
                    double ref_gpu_rate = 0.0;
                    double ref_gs_rate = 0.0;
                    double gpu_rate_d1 = 0.0, gpu_rate_d8 = 0.0, gpu_rate_ihs3 = 0.0, gpu_rate_ihs8 = 0.0;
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
                        if (pr->is_aov && pr->d == 1) gpu_rate_d1 = gpu_rate;
                        if (pr->is_aov && pr->d == 3) ref_gpu_rate = gpu_rate;
                        if (pr->is_aov && pr->d == 8) gpu_rate_d8 = gpu_rate;
                        if (!pr->is_aov && pr->d == 3) gpu_rate_ihs3 = gpu_rate;
                        if (!pr->is_aov && pr->d == 8) gpu_rate_ihs8 = gpu_rate;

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

                    /* Fit GPU NuFFT analytical constants from d=1/3/8 AoV & d=3/8 IHS probes.
                     * Actual target frequency counts are N = fmax * span * os * d * 0.5:
                     *  d=1 (fmax=5, os=10): N=25,000; d=3 (fmax=50, os=5): N=375,000; d=8 (fmax=50, os=5): N=1,000,000. */
                    const double nf_d1 = 25000.0, nf_d3 = 375000.0, nf_d8 = 1000000.0;
                    double gpu_nufft_ns = 0.0, gpu_aov_d2_ns = 0.0, gpu_disp_us = 25.0;
                    if (gpu_rate_ihs3 > 1.0 && gpu_rate_ihs8 > 1.0) {
                        double t_i3 = 1e9 / gpu_rate_ihs3;
                        double t_i8 = 1e9 / gpu_rate_ihs8;
                        double el_i3 = 3.0 * nf_d3;
                        double el_i8 = 8.0 * nf_d8;
                        if (t_i8 > t_i3) {
                            gpu_nufft_ns = (t_i8 - t_i3) / (el_i8 - el_i3);
                        } else {
                            gpu_nufft_ns = t_i8 / el_i8;
                        }
                        gpu_disp_us = (t_i3 - el_i3 * gpu_nufft_ns) * 1e-3;
                        if (gpu_rate_d1 > 1.0) {
                            double t_d1 = 1e9 / gpu_rate_d1;
                            double d_est = (t_d1 - 3.0 * nf_d1 * gpu_nufft_ns) * 1e-3;
                            if (d_est > 5.0 && (gpu_disp_us <= 5.0 || d_est < gpu_disp_us)) gpu_disp_us = d_est;
                        }
                    } else if (ref_gpu_rate > 1.0) {
                        double t_d3 = 1e9 / ref_gpu_rate;
                        gpu_nufft_ns = (t_d3 * 0.80) / (9.0 * nf_d3);
                        gpu_aov_d2_ns = (t_d3 * 0.20) / (9.0 * nf_d3);
                    }
                    if (gpu_rate_d8 > 1.0 && ref_gpu_rate > 1.0 && gpu_nufft_ns > 0.0) {
                        double ex_d3 = (1e9 / ref_gpu_rate) - 9.0 * nf_d3 * gpu_nufft_ns;
                        double ex_d8 = (1e9 / gpu_rate_d8) - 24.0 * nf_d8 * gpu_nufft_ns;
                        gpu_aov_d2_ns = (ex_d8 - ex_d3) / (64.0 * nf_d8 - 9.0 * nf_d3);
                    }
                    if (gpu_nufft_ns < 0.005) gpu_nufft_ns = 0.005;
                    if (gpu_aov_d2_ns < 0.002) gpu_aov_d2_ns = 0.002;
                    if (gpu_disp_us < 5.0) gpu_disp_us = 5.0;

                    /* 4c. GB/BLS (modes m3-m6) GPU throughput, sort separation & spares calibration */
                    double bls_ratio_sum = 0.0, gb_ratio_sum = 0.0;
                    int bls_ratio_n = 0, gb_ratio_n = 0;
                    double best_bls_ratio = 0.0, best_gb_ratio = 0.0;
                    double g_bls_smem_rate = 0.0, g_gb_smem_rate = 0.0;
                    double g_bls_glob_rate = 0.0, g_gb_glob_rate = 0.0;
                    double bls_ratio_2k = 0.0, gb_ratio_2k = 0.0;
                    double bls_ratio_16k = 0.0, gb_ratio_16k = 0.0;
                    if (has_2k) {
                        /* Warmup + timed */
                        (void)bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.05, true, 24, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, &desc, 1,
                                                   &vops);
                        double g_bls = bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.4, true, 24, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind,
                                                            &desc, 1, &vops);
                        (void)bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 0.5, false, 0, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, &desc, 1,
                                                   &vops);
                        double g_gb = bench_eval_synthetic(eval_dat_2k, m_fast, 100.0, 1, 4.0, false, 0, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind,
                                                           &desc, 1, &vops);
                        if (m_fast <= 1024) {
                            g_bls_smem_rate = g_bls;
                            g_gb_smem_rate = g_gb;
                        } else {
                            g_bls_glob_rate = g_bls;
                            g_gb_glob_rate = g_gb;
                        }
                        if (cpu_bls_2k > 1e3 && g_bls > 0.0) {
                            double r = g_bls / cpu_bls_2k;
                            bls_ratio_2k = r;
                            bls_ratio_sum += r;
                            bls_ratio_n++;
                            if (r > best_bls_ratio) best_bls_ratio = r;
                        }
                        if (cpu_gb_2k > 1e3 && g_gb > 0.0) {
                            double r = g_gb / cpu_gb_2k;
                            gb_ratio_2k = r;
                            gb_ratio_sum += r;
                            gb_ratio_n++;
                            if (r > best_gb_ratio) best_gb_ratio = r;
                        }
                    }
                    if (has_16k) {
                        double g_bls = bench_eval_synthetic(eval_dat_16k, 16384, 100.0, 1, 0.3, true, 24, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind,
                                                            &desc, 1, &vops);
                        double g_gb = bench_eval_synthetic(eval_dat_16k, 16384, 100.0, 1, 3.0, false, 0, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind,
                                                           &desc, 1, &vops);
                        g_bls_glob_rate = g_bls;
                        g_gb_glob_rate = g_gb;
                        if (cpu_bls_16k > 1e3 && g_bls > 0.0) {
                            double r = g_bls / cpu_bls_16k;
                            bls_ratio_16k = r;
                            bls_ratio_sum += r;
                            bls_ratio_n++;
                            if (r > best_bls_ratio) best_bls_ratio = r;
                        }
                        if (cpu_gb_16k > 1e3 && g_gb > 0.0) {
                            double r = g_gb / cpu_gb_16k;
                            gb_ratio_16k = r;
                            gb_ratio_sum += r;
                            gb_ratio_n++;
                            if (r > best_gb_ratio) best_gb_ratio = r;
                        }
                    }
                    if (has_43k) {
                        double g_bls = bench_eval_synthetic(eval_dat_43k, 43600, 100.0, 1, 0.4, true, 24, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind,
                                                            &desc, 1, &vops);
                        double g_gb = bench_eval_synthetic(eval_dat_43k, 43600, 100.0, 1, 4.0, false, 0, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind,
                                                           &desc, 1, &vops);
                        if (g_bls > 0.0) g_bls_glob_rate = g_bls;
                        if (g_gb > 0.0) g_gb_glob_rate = g_gb;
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

                    /* Separate global GPU sort (csort vs rhsort) & BLS per-width scan costs (~150 ms) */
                    double gpu_bls_smem_ns = (g_bls_smem_rate > 1e3) ? (1e9 / g_bls_smem_rate) : 0.0;
                    double gpu_gb_smem_ns = (g_gb_smem_rate > 1e3) ? (1e9 / g_gb_smem_rate) : 0.0;
                    double gpu_bls_glob_csort_ns = 0.0, gpu_bls_glob_rh_ns = 0.0, gpu_bls_glob_scan_ns = 0.0;
                    double gpu_gb_glob_csort_ns = 0.0, gpu_gb_glob_rh_ns = 0.0;
                    const char *sep_dat = has_16k ? eval_dat_16k : (has_2k ? eval_dat_2k : NULL);
                    int sep_M = has_16k ? 16384 : m_fast;
                    if (sep_dat && g_bls_glob_rate > 1e3) {
                        double t_w24_pt = 24.0 * 1e9 / g_bls_glob_rate;
                        double r_w1 = bench_eval_synthetic(sep_dat, sep_M, 100.0, 1, 0.15, true, 1, SORT_MODE_CSORT_10, topo, topo->total_workers, eff_bind,
                                                           &desc, 1, &vops);
                        double r_rh = bench_eval_synthetic(sep_dat, sep_M, 100.0, 1, 0.15, true, 1, SORT_MODE_RHSORT_16, topo, topo->total_workers, eff_bind,
                                                           &desc, 1, &vops);
                        double t_w1_pt = (r_w1 > 1e3) ? (1e9 / r_w1) : (t_w24_pt * 0.45);
                        double t_rh_pt = (r_rh > 1e3) ? (1e9 / r_rh) : (t_w1_pt * 1.65);
                        gpu_bls_glob_scan_ns = (t_w24_pt > t_w1_pt) ? ((t_w24_pt - t_w1_pt) / 23.0) : (t_w24_pt / 48.0);
                        if (gpu_bls_glob_scan_ns < 0.002) gpu_bls_glob_scan_ns = 0.002;
                        gpu_bls_glob_csort_ns = t_w1_pt - gpu_bls_glob_scan_ns;
                        if (gpu_bls_glob_csort_ns < 0.01) gpu_bls_glob_csort_ns = 0.01;
                        gpu_bls_glob_rh_ns = t_rh_pt - gpu_bls_glob_scan_ns;
                        if (gpu_bls_glob_rh_ns < gpu_bls_glob_csort_ns) gpu_bls_glob_rh_ns = gpu_bls_glob_csort_ns * 1.25;
                    }
                    if (sep_dat && g_gb_glob_rate > 1e3) {
                        gpu_gb_glob_csort_ns = 1e9 / g_gb_glob_rate;
                        double r_gb_rh = bench_eval_synthetic(sep_dat, sep_M, 100.0, 1, 1.5, false, 0, SORT_MODE_RHSORT_16, topo, topo->total_workers, eff_bind,
                                                              &desc, 1, &vops);
                        gpu_gb_glob_rh_ns = (r_gb_rh > 1e3) ? (1e9 / r_gb_rh) : (gpu_gb_glob_csort_ns * 1.45);
                        if (gpu_gb_glob_rh_ns < gpu_gb_glob_csort_ns) gpu_gb_glob_rh_ns = gpu_gb_glob_csort_ns * 1.15;
                    }

                    double bls_ratio = (bls_ratio_n > 0) ? (bls_ratio_sum / (double)bls_ratio_n) : 0.0;
                    double gb_ratio = (gb_ratio_n > 0) ? (gb_ratio_sum / (double)gb_ratio_n) : 0.0;

                    int bls_spares_ok = -1;
                    int gb_spares_ok = -1;
                    const char *sp_dat = has_16k ? eval_dat_16k : (has_2k ? eval_dat_2k : (has_43k ? eval_dat_43k : NULL));
                    int sp_M = has_16k ? 16384 : (has_2k ? m_fast : 43600);
                    if (sp_dat && topo->total_workers >= 4) {
                        int n_batch = (level >= 2) ? 16 : 12;
                        double bls_fmax = has_16k ? 0.35 : (has_2k ? 0.80 : 0.30);
                        double gb_fmax = has_16k ? 2.5 : (has_2k ? 5.0 : 2.5);
                        double sp_bls_r = (has_16k && bls_ratio_16k > 0.05) ? bls_ratio_16k : ((has_2k && bls_ratio_2k > 0.05) ? bls_ratio_2k : bls_ratio);
                        double sp_gb_r = (has_16k && gb_ratio_16k > 0.05) ? gb_ratio_16k : ((has_2k && gb_ratio_2k > 0.05) ? gb_ratio_2k : gb_ratio);
                        desc.eval_calibrated = 1;
                        desc.bls_gpu_vs_cpu_ratio = (sp_bls_r > 0.1) ? sp_bls_r : 1.0;
                        desc.gb_gpu_vs_cpu_ratio = (sp_gb_r > 0.1) ? sp_gb_r : 1.0;

                        /* Brief 2-target warmup so persistent scratch & GPU boost settle before comparison. */
                        desc.bls_spares_beneficial = 1;
                        (void)bench_eval_synthetic(sp_dat, sp_M, 100.0, 2, bls_fmax * 0.5, true, 24, SORT_MODE_AUTO, topo, topo->total_workers, eff_bind, &desc,
                                                   1, &vops);

                        /* Measure spares first then GPU-only; only disable spares when co-execution genuinely regresses. */
                        desc.bls_spares_beneficial = 1;
                        double g_sp_bls = bench_eval_synthetic(sp_dat, sp_M, 100.0, n_batch, bls_fmax, true, 24, SORT_MODE_AUTO, topo, topo->total_workers,
                                                               eff_bind, &desc, 1, &vops);
                        desc.bls_spares_beneficial = -1;
                        double g_only_bls = bench_eval_synthetic(sp_dat, sp_M, 100.0, n_batch, bls_fmax, true, 24, SORT_MODE_AUTO, topo, topo->total_workers,
                                                                 eff_bind, &desc, 1, &vops);
                        if (g_sp_bls >= g_only_bls * 0.99) bls_spares_ok = 1;

                        desc.gb_spares_beneficial = 1;
                        double g_sp_gb = bench_eval_synthetic(sp_dat, sp_M, 100.0, n_batch, gb_fmax, false, 0, SORT_MODE_AUTO, topo, topo->total_workers,
                                                              eff_bind, &desc, 1, &vops);
                        desc.gb_spares_beneficial = -1;
                        double g_only_gb = bench_eval_synthetic(sp_dat, sp_M, 100.0, n_batch, gb_fmax, false, 0, SORT_MODE_AUTO, topo, topo->total_workers,
                                                                eff_bind, &desc, 1, &vops);
                        if (g_sp_gb >= g_only_gb * 0.99) gb_spares_ok = 1;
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
                    bool keep_dev_cache = (auto_ok != 0 || eval_auto_ok != 0);
                    if (keep_dev_cache && n_enabled < 32) enabled_ids[n_enabled++] = info.id;

                    offload_vk_device_tuning_t tun;
                    memset(&tun, 0, sizeof(tun));
                    tun.optimal_streams = opt_streams;
                    tun.min_spares_work_aov = min_aov;
                    tun.min_spares_work_ihs = min_ihs;
                    tun.max_spares_M = 20000U;
                    tun.gpu_vs_cpu_ratio = ratio;
                    tun.gpu_spares_vs_cpu_ratio = gs_ratio;
                    tun.auto_offload = auto_ok;
                    tun.eval_calibrated = (bls_ratio_n > 0 || gb_ratio_n > 0) ? 1 : 0;
                    tun.bls_gpu_vs_cpu_ratio = bls_ratio;
                    tun.gb_gpu_vs_cpu_ratio = gb_ratio;
                    tun.bls_spares_beneficial = bls_spares_ok;
                    tun.gb_spares_beneficial = gb_spares_ok;
                    tun.eval_auto_offload = eval_auto_ok;
                    tun.bls_refine_mask = bls_rm;
                    tun.gb_refine_mask = gb_rm;
                    tun.latency_calibrated = (i < 32) ? 1 : 0;
                    tun.vk_init_ms = (i < 32) ? lat_info[i].vk_init_ms : 0.0;
                    tun.nufft_cold_compile_ms = (i < 32) ? lat_info[i].nufft_cold_compile_ms : 0.0;
                    tun.nufft_warm_load_ms = (i < 32) ? lat_info[i].nufft_warm_load_ms : 0.0;
                    tun.eval_cold_compile_ms = (i < 32) ? lat_info[i].eval_cold_compile_ms : 0.0;
                    tun.eval_warm_load_ms = (i < 32) ? lat_info[i].eval_warm_load_ms : 0.0;
                    tun.readback_ms = (i < 32) ? lat_info[i].readback_ms : 0.0;
                    tun.readback_gb_s = (i < 32) ? lat_info[i].readback_gb_s : 0.0;
                    tun.eval_waves_per_cu = (i < 32) ? lat_info[i].eval_waves_per_cu : 0;
                    if (keep_dev_cache && i < 32 && lat_info[i].pipe_cache_file[0] != '\0') {
                        snprintf(tun.pipe_cache_file, sizeof(tun.pipe_cache_file), "%.127s", lat_info[i].pipe_cache_file);
                    } else {
                        snprintf(tun.pipe_cache_file, sizeof(tun.pipe_cache_file), "-");
                    }
                    snprintf(tun.pci_bdf, sizeof(tun.pci_bdf), "%.31s", (i < 32 && dev_bdfs[i][0]) ? dev_bdfs[i] : "-");
                    tun.d3cold_wake_ms = (i < 32) ? dev_d3_ms[i] : 0.0;
                    tun.vram_gb_s = (i < 32) ? lat_info[i].vram_gb_s : 0.0;
                    tun.l2_mib = (i < 32) ? ((double)lat_info[i].l2_cache_bytes / 1048576.0) : 0.0;
                    tun.smem_eval_max_M = (i < 32) ? lat_info[i].smem_eval_max_M : 0;
                    tun.gpu_model_calibrated = (gpu_nufft_ns > 0.0) ? 1 : 0;
                    tun.gpu_nufft_ns_elem = gpu_nufft_ns;
                    tun.gpu_aov_d2_ns = gpu_aov_d2_ns;
                    tun.gpu_dispatch_us = gpu_disp_us;
                    tun.gpu_bls_smem_ns_pt = gpu_bls_smem_ns;
                    tun.gpu_bls_glob_csort_ns_pt = gpu_bls_glob_csort_ns;
                    tun.gpu_bls_glob_rhsort_ns_pt = gpu_bls_glob_rh_ns;
                    tun.gpu_bls_glob_scan_ns_pt_w = gpu_bls_glob_scan_ns;
                    tun.gpu_gb_smem_ns_pt = gpu_gb_smem_ns;
                    tun.gpu_gb_glob_csort_ns_pt = gpu_gb_glob_csort_ns;
                    tun.gpu_gb_glob_rhsort_ns_pt = gpu_gb_glob_rh_ns;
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
                    printf(
                        "          GPU model: NuFFT=%.3f ns/el, AoV=%.3f*d^2 ns/f, disp=%.0f us, BLS_glob=%.2f(cs)/%.2f(rh)+%.3f*W ns/pt, "
                        "GB_glob=%.2f(cs)/%.2f(rh) ns/pt\n",
                        gpu_nufft_ns, gpu_aov_d2_ns, gpu_disp_us, gpu_bls_glob_csort_ns, gpu_bls_glob_rh_ns, gpu_bls_glob_scan_ns, gpu_gb_glob_csort_ns,
                        gpu_gb_glob_rh_ns);
                    printf("          GB/BLS(m3-m6): prec=%s, BLS=%.2fx (spares:%s), GB=%.2fx (spares:%s), auto=%s\n", eval_fp64 ? "fp64" : "df", bls_ratio,
                           bls_spares_ok > 0 ? "on" : "off", gb_ratio, gb_spares_ok > 0 ? "on" : "off", eval_auto_ok ? "on" : "off");
                    printf("          Peak refine (BLS): m2=%s m3=%s m4=%s m6=%s | (GB): m2=%s m3=%s m4=%s m6=%s\n", (bls_rm & 1u) ? "GPU" : "CPU",
                           (bls_rm & 2u) ? "GPU" : "CPU", (bls_rm & 4u) ? "GPU" : "CPU", (bls_rm & 8u) ? "GPU" : "CPU", (gb_rm & 1u) ? "GPU" : "CPU",
                           (gb_rm & 2u) ? "GPU" : "CPU", (gb_rm & 4u) ? "GPU" : "CPU", (gb_rm & 8u) ? "GPU" : "CPU");
                    fflush(stdout);
                }
            }
            /* Rebuild clean winning-only pipeline caches for enabled GPUs & prune stale/disabled files */
            (void)offload_vk_finalize_device_caches(enabled_ids, n_enabled);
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

    if (has_tmp) unlink(tmp_path);
    if (has_2k) unlink(eval_dat_2k);
    if (has_16k) unlink(eval_dat_16k);
    if (has_43k) unlink(eval_dat_43k);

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
        const bool allow_hybrid_single = single_offload && !m6_cpu_refine && mode_uses_direct_eval_grid(params.mode) && nThreads >= 4 &&
                                         !params.sweepObserver && !(no_sp_env && no_sp_env[0] != '\0' && strcmp(no_sp_env, "0") != 0) &&
                                         (nThreads - num_offload_devs >= 2);
        kt_forpool_t *directPool = NULL;
        kt_thread_sched_t direct_sched = batch_default_compute_sched(&params);
        if (allow_hybrid_single) {
            directPool = kt_forpool_init_ex(nThreads - num_offload_devs, batch_spare_sched(&params));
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
            if (params.idle) (void)kt_apply_thread_sched(kt_sched_idle());
            int dev_ids[MAX_OFFLOAD_DEVICES];
            for (int d = 0; d < num_offload_devs; ++d) dev_ids[d] = offload_devs[d].device_id;
            process_target_offload_ex(kv_A(params.targets, 0).path, kv_A(params.targets, 0).label, &buffer, &params, false, active_offload_ops, dev_ids,
                                      num_offload_devs, (allow_hybrid_single || single_cpu_refine_pool) ? directPool : NULL);
        } else {
            (void)kt_apply_thread_sched(direct_sched);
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
            (void)kt_apply_thread_sched(batch_default_compute_sched(&params));
            int permile = (int)targetCount / 1000;
            if (permile == 0) permile = 1;
            if (!params.buffers[0]->allocated) {
                if (alloc_buffer(params.buffers[0], &params) != 0) {
                    if (directPool) kt_forpool_destroy(directPool);
                    if (topo) free_topology(topo);
                    free_parameters(&params);
                    ihs_vk_shutdown();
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
            ihs_vk_shutdown();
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

        disp->lower_main_sched = true;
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
