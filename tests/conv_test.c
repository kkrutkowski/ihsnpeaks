#ifndef _GNU_SOURCE
#    define _GNU_SOURCE
#endif
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define IHSNPEAKS_CONV_KERNELS_ONLY 1
#include "utils/bls.h"

static int g_failures = 0;

static void check(bool cond, const char* msg) {
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        g_failures++;
    }
}

/* Exact O(N * W) 4-pass circular boxcar reference in long double precision. */
static void gb_reference_ld(const double* in, double* out, int r, int n) {
    long double* a = (long double*)malloc((size_t)n * sizeof(long double));
    long double* b = (long double*)malloc((size_t)n * sizeof(long double));
    if (!a || !b) {
        free(a);
        free(b);
        g_failures++;
        return;
    }
    for (int i = 0; i < n; ++i) a[i] = (long double)in[i];
    long double W = (long double)((2 * r) + 1);
    long double inv = 1.0L / W;
    long double norm = inv * inv * inv * inv;

    for (int pass = 0; pass < 4; ++pass) {
        const long double* src = (pass & 1) ? b : a;
        long double* dst = (pass & 1) ? a : b;
        for (int j = 0; j < n; ++j) {
            long double s = 0.0L;
            for (int k = -r; k <= r; ++k) {
                int idx = (j + k) % n;
                if (idx < 0) idx += n;
                s += src[idx];
            }
            dst[j] = s;
        }
    }
    for (int i = 0; i < n; ++i) out[i] = (double)(a[i] * norm);
    free(a);
    free(b);
}

/* Exact O(N^2) BLS reference in long double precision (explicit in_sse + out_sse). */
static void bls_reference_ld(const double* y, int n, const int* widths, int num_widths, double* best_score_out, int* best_start_out, int* best_width_out) {
    long double tot_y = 0.0L, tot_y2 = 0.0L;
    for (int i = 0; i < n; ++i) {
        long double v = (long double)y[i];
        tot_y += v;
        tot_y2 += v * v;
    }
    long double ref_sse = tot_y2 - (tot_y * tot_y) / (long double)n;
    long double best_score = -1.0L;
    int best_s = -1;
    int best_w = 0;

    for (int wi = 0; wi < num_widths; ++wi) {
        int W = widths[wi];
        int out_n = n - W;
        for (int s = 0; s < n; ++s) {
            long double iy = 0.0L, iy2 = 0.0L;
            for (int k = 0; k < W; ++k) {
                long double v = (long double)y[(s + k) % n];
                iy += v;
                iy2 += v * v;
            }
            long double oy = tot_y - iy;
            long double oy2 = tot_y2 - iy2;
            long double isse = iy2 - (iy * iy) / (long double)W;
            long double osse = oy2 - (oy * oy) / (long double)out_n;
            if (isse < 0.0L) isse = 0.0L;
            if (osse < 0.0L) osse = 0.0L;
            long double exp_sse = ref_sse - (isse + osse);
            if (exp_sse > best_score) {
                best_score = exp_sse;
                best_s = s;
                best_w = W;
            }
        }
    }
    *best_score_out = (double)best_score;
    *best_start_out = best_s;
    *best_width_out = best_w;
}

static void test_gb_accuracy(void) {
    const int ns[] = {3, 7, 15, 16, 17, 63, 64, 65, 127, 256, 513, 1024, 4096};
    const size_t n_cases = sizeof(ns) / sizeof(ns[0]);
    const size_t max_elems = gb_scratch_elems(65536U);
    const size_t bytes = ((max_elems * sizeof(double)) + 63U) & ~63U;

    double* src = (double*)aligned_alloc(64, bytes);
    double* tmp = (double*)aligned_alloc(64, bytes);
    double* dst = (double*)aligned_alloc(64, bytes);
    double* ref = (double*)aligned_alloc(64, bytes);
    check(src && tmp && dst && ref, "gb accuracy alloc");

    for (size_t ci = 0; ci < n_cases; ++ci) {
        int n = ns[ci];
        int radii[5];
        int nr = 0;
        radii[nr++] = 1;
        if (n >= 6) radii[nr++] = 2;
        if (n >= 20) radii[nr++] = 7;
        radii[nr++] = gb_convolution_radius((uint32_t)n, 0.125f);
        if (n <= 65) radii[nr++] = n; /* intentionally tests W >= n full-wrap folding! */

        for (int signal_kind = 0; signal_kind < 2; ++signal_kind) {
            for (int i = 0; i < n; ++i) {
                if (signal_kind == 0) {
                    src[i] = sin((double)i * 0.17) + 0.4 * cos((double)i * 0.53) - 0.1;
                } else {
                    /* High dynamic range: 1e6 spikes on 1e-3 baseline */
                    src[i] = 1e-3 * sin((double)i * 0.31) + ((i % 19 == 0) ? 1e6 : 0.0);
                }
            }
            for (int ri = 0; ri < nr; ++ri) {
                int r = radii[ri];
                if (n <= 1024) {
                    gb_reference_ld(src, ref, r, n);
                } else {
                    convolve_array_with_strat(src, tmp, ref, r, n, max_elems, CONV_STRAT_SCALAR);
                }
                double ref_scale = 1e-12;
                for (int i = 0; i < n; ++i) {
                    double av = fabs(ref[i]);
                    if (av > ref_scale) ref_scale = av;
                }

                for (int s = 0; s < CONV_STRAT_COUNT; ++s) {
                    convolve_array_with_strat(src, tmp, dst, r, n, max_elems, (conv_strat_t)s);
                    double max_err = 0.0;
                    for (int i = 0; i < n; ++i) {
                        double e = fabs(dst[i] - ref[i]);
                        if (!double_is_finite_bits(dst[i]) || e > max_err) max_err = e;
                    }
                    double rel = max_err / ref_scale;
                    double tol = (signal_kind == 0) ? 1e-11 : 1e-9;
                    if (!double_is_finite_bits(rel) || rel > tol) {
                        fprintf(stderr, "FAIL GB accuracy: n=%d r=%d sig=%d strat=%s rel=%.3e (tol=%.1e)\n", n, r, signal_kind, conv_strat_name((unsigned)s),
                                rel, tol);
                        g_failures++;
                    }
                }
            }
        }
    }

    /* Also check large N = 16384 and 65536 cross-strategy parity */
    const int large_ns[] = {16384, 65536};
    for (int li = 0; li < 2; ++li) {
        int n = large_ns[li];
        int r = gb_convolution_radius((uint32_t)n, 0.125f);
        for (int i = 0; i < n; ++i) src[i] = sin((double)i * 0.013) + 0.3 * cos((double)i * 0.071);
        convolve_array_with_strat(src, tmp, ref, r, n, max_elems, CONV_STRAT_SCALAR);
        double ref_scale = 1e-12;
        for (int i = 0; i < n; ++i) {
            double av = fabs(ref[i]);
            if (av > ref_scale) ref_scale = av;
        }
        for (int s = 1; s < CONV_STRAT_COUNT; ++s) {
            convolve_array_with_strat(src, tmp, dst, r, n, max_elems, (conv_strat_t)s);
            double max_err = 0.0;
            for (int i = 0; i < n; ++i) {
                double e = fabs(dst[i] - ref[i]);
                if (!double_is_finite_bits(dst[i]) || e > max_err) max_err = e;
            }
            double rel = max_err / ref_scale;
            if (!double_is_finite_bits(rel) || rel > 1e-11) {
                fprintf(stderr, "FAIL GB large parity: n=%d strat=%s rel=%.3e\n", n, conv_strat_name((unsigned)s), rel);
                g_failures++;
            }
        }
    }

    free(src);
    free(tmp);
    free(dst);
    free(ref);
}

static void test_bls_accuracy(void) {
    const int ns[] = {5, 15, 16, 17, 63, 64, 65, 128, 257};
    const size_t n_cases = sizeof(ns) / sizeof(ns[0]);
    const size_t max_elems = gb_scratch_elems(1024U);
    const size_t bytes = ((max_elems * sizeof(double)) + 63U) & ~63U;

    double* y_ext = (double*)aligned_alloc(64, bytes);
    double* Py = (double*)aligned_alloc(64, bytes);
    check(y_ext && Py, "bls accuracy alloc");

    for (size_t ci = 0; ci < n_cases; ++ci) {
        int n = ns[ci];
        double total_y = 0.0;
        for (int i = 0; i < n; ++i) {
            y_ext[i] = 0.1 * sin((double)i * 0.21) + 0.05 * cos((double)i * 0.47);
            if (i >= n / 3 && i < (n / 3) + (n / 7) + 1) y_ext[i] -= 1.25;
            total_y += y_ext[i];
        }
        int w_min = 1;
        int w_max = (n > 2) ? (n / 2) : 1;
        memcpy(y_ext + n, y_ext, (size_t)w_max * sizeof(double));

        /* 1. Single-width BLS (all 4 strategies vs long double reference) */
        int w1 = (w_min + w_max) / 2;
        if (w1 < 1) w1 = 1;
        double ref_score = 0.0;
        int ref_s = -1, ref_w = 0;
        bls_reference_ld(y_ext, n, &w1, 1, &ref_score, &ref_s, &ref_w);
        double mean_w = (total_y / (double)n) * (double)w1;

        for (int s = 0; s < CONV_STRAT_COUNT; ++s) {
            bls_width_best_t wb = bls_run_single_width(y_ext, Py, n, w1, mean_w, (conv_strat_t)s);
            bls_overall_best_t ov = {.best_score = -1.0, .best_in_y = 0.0, .best_start = -1, .best_width = 0};
            bls_update_overall(&ov, &wb, w1, n, total_y);
            double rel = fabs(ov.best_score - ref_score) / (fabs(ref_score) + 1e-12);
            if (!double_is_finite_bits(rel) || rel > 1e-11 || ov.best_start != ref_s) {
                fprintf(stderr, "FAIL BLS single: n=%d W=%d strat=%s score=%.12g ref=%.12g start=%d ref_s=%d\n", n, w1, conv_strat_name((unsigned)s),
                        ov.best_score, ref_score, ov.best_start, ref_s);
                g_failures++;
            }
        }

        /* 2. Dense all-width BLS (w = w_min .. w_max) flat & tiled vs long double reference */
        int dense_widths[256];
        int nd = 0;
        for (int w = w_min; w <= w_max; ++w) dense_widths[nd++] = w;
        bls_reference_ld(y_ext, n, dense_widths, nd, &ref_score, &ref_s, &ref_w);

        dvec_prefix_exclusive(y_ext, Py, n + w_max - 1);
        bls_overall_best_t flat = bls_multi_scan_flat(Py, n, dense_widths, nd, total_y);
        bls_overall_best_t tiled = bls_multi_scan_tiled(Py, n, dense_widths, nd, total_y);

        double rel_f = fabs(flat.best_score - ref_score) / (fabs(ref_score) + 1e-12);
        double rel_t = fabs(tiled.best_score - ref_score) / (fabs(ref_score) + 1e-12);
        if (rel_f > 1e-11 || flat.best_start != ref_s || flat.best_width != ref_w) {
            fprintf(stderr, "FAIL BLS dense flat: n=%d score=%.12g ref=%.12g (%d,%d) vs (%d,%d)\n", n, flat.best_score, ref_score, flat.best_start,
                    flat.best_width, ref_s, ref_w);
            g_failures++;
        }
        if (rel_t > 1e-11 || tiled.best_start != ref_s || tiled.best_width != ref_w) {
            fprintf(stderr, "FAIL BLS dense tiled: n=%d score=%.12g ref=%.12g (%d,%d) vs (%d,%d)\n", n, tiled.best_score, ref_score, tiled.best_start,
                    tiled.best_width, ref_s, ref_w);
            g_failures++;
        }

        /* 3. Centered prefix (from packed kvpair) + branchless flat / outer-tiled / shift-register dense */
        uint64_t* kv_packed = (uint64_t*)aligned_alloc(64, (((size_t)n * sizeof(uint64_t)) + 63U) & ~63U);
        double total_y_f32 = 0.0;
        for (int i = 0; i < n; ++i) {
            float fv = (float)y_ext[i];
            y_ext[i] = (double)fv;
            total_y_f32 += (double)fv;
            uint32_t fb;
            memcpy(&fb, &fv, sizeof(fb));
            kv_packed[i] = (((uint64_t)fb) << 32U) | (uint64_t)((unsigned)i & 0xFFFFU);
        }
        bls_reference_ld(y_ext, n, dense_widths, nd, &ref_score, &ref_s, &ref_w);
        bls_unpack_centered_prefix(kv_packed, Py, n, w_max + DVEC_LEN, total_y_f32 / (double)n);

        bls_overall_best_t cflat = bls_multi_scan_flat_centered(Py, n, dense_widths, nd, total_y_f32);
        bls_overall_best_t ctiled = bls_multi_scan_tiled_centered(Py, n, dense_widths, nd, total_y_f32);
        bls_overall_best_t cdense = bls_dense_scan_centered(Py, n, w_min, w_max, total_y_f32);
        double rel_cf = fabs(cflat.best_score - ref_score) / (fabs(ref_score) + 1e-12);
        double rel_ct = fabs(ctiled.best_score - ref_score) / (fabs(ref_score) + 1e-12);
        double rel_cd = fabs(cdense.best_score - ref_score) / (fabs(ref_score) + 1e-12);
        if (rel_cf > 1e-11 || cflat.best_start != ref_s || cflat.best_width != ref_w) {
            fprintf(stderr, "FAIL BLS centered flat: n=%d score=%.12g ref=%.12g (%d,%d) vs (%d,%d)\n", n, cflat.best_score, ref_score, cflat.best_start,
                    cflat.best_width, ref_s, ref_w);
            g_failures++;
        }
        if (rel_ct > 1e-11 || ctiled.best_start != ref_s || ctiled.best_width != ref_w) {
            fprintf(stderr, "FAIL BLS centered tiled: n=%d score=%.12g ref=%.12g (%d,%d) vs (%d,%d)\n", n, ctiled.best_score, ref_score, ctiled.best_start,
                    ctiled.best_width, ref_s, ref_w);
            g_failures++;
        }
        if (rel_cd > 1e-11 || cdense.best_start != ref_s || cdense.best_width != ref_w) {
            fprintf(stderr, "FAIL BLS dense shift-reg: n=%d score=%.12g ref=%.12g (%d,%d) vs (%d,%d)\n", n, cdense.best_score, ref_score, cdense.best_start,
                    cdense.best_width, ref_s, ref_w);
            g_failures++;
        }
        free(kv_packed);
    }

    free(y_ext);
    free(Py);
}

static void test_gb_pass3_fused_accuracy(void) {
    const int ns[] = {17, 63, 64, 65, 256, 1024, 4096};
    const size_t max_elems = gb_scratch_elems(4096U);
    const size_t bytes = ((max_elems * sizeof(double)) + 63U) & ~63U;

    double* tmp = (double*)aligned_alloc(64, bytes);
    double* out = (double*)aligned_alloc(64, bytes);
    double* src = (double*)aligned_alloc(64, bytes);
    check(tmp && out && src, "gb pass3 alloc");

    for (size_t ci = 0; ci < sizeof(ns) / sizeof(ns[0]); ++ci) {
        int n = ns[ci];
        int r = gb_convolution_radius((uint32_t)n, 0.125f);
        if ((2 * r) + 1 >= n) continue;
        double c = corr(r);
        double mult = 1.0 / (1.0 - c);
        uint64_t* kv = (uint64_t*)aligned_alloc(64, (((size_t)n * sizeof(uint64_t)) + 63U) & ~63U);
        for (int i = 0; i < n; ++i) {
            float fv = (float)(sin((double)i * 0.17) + 0.35 * cos((double)i * 0.43) - 0.2);
            src[i] = (double)fv;
            uint32_t fb;
            memcpy(&fb, &fv, sizeof(fb));
            kv[i] = (((uint64_t)fb) << 32U) | (uint64_t)((unsigned)i & 0xFFFFU);
        }

        convolve_array_with_strat(src, tmp, out, r, n, max_elems, CONV_STRAT_SCALAR);
        double r_Sxx = 0.0, r_Syy = 0.0, r_Sxy = 0.0, r_min = 0.0, r_max = 0.0;
        double r_res = 0.0, r_ref = 0.0;
        for (int i = 0; i < n; ++i) {
            double yv = src[i];
            double sm = out[i] - (c * yv);
            if (i == 0 || sm < r_min) r_min = sm;
            if (i == 0 || sm > r_max) r_max = sm;
            r_Sxx += sm * sm;
            r_Syy += yv * yv;
            r_Sxy += yv * sm;
            double sm_aw = sm * mult;
            r_res += (yv - sm_aw) * (yv - sm_aw);
            r_ref += (yv + sm_aw) * (yv + sm_aw);
        }

        gb_l2_reduce_t g_gbls = gb_convolve_pass3_reduce_l2(kv, tmp, out, r, n, c, 1.0, false, true);
        gb_l2_reduce_t g_gbaw = gb_convolve_pass3_reduce_l2(kv, tmp, out, r, n, c, mult, true, true);
        double e_gbls = fabs(g_gbls.Sxx - r_Sxx) / (r_Sxx + 1e-12) + fabs(g_gbls.Syy - r_Syy) / (r_Syy + 1e-12) +
                        fabs(g_gbls.Sxy - r_Sxy) / (fabs(r_Sxy) + 1e-12) + fabs(g_gbls.min_model - r_min) / (fabs(r_min) + 1e-12) +
                        fabs(g_gbls.max_model - r_max) / (fabs(r_max) + 1e-12);
        double e_gbaw = fabs(g_gbaw.res - r_res) / (r_res + 1e-12) + fabs(g_gbaw.ref - r_ref) / (r_ref + 1e-12);
        if (!double_is_finite_bits(e_gbls) || e_gbls > 1e-10) {
            fprintf(stderr, "FAIL gb pass3 GBLS: n=%d err=%.3e\n", n, e_gbls);
            g_failures++;
        }
        if (!double_is_finite_bits(e_gbaw) || e_gbaw > 1e-10) {
            fprintf(stderr, "FAIL gb pass3 GBAW: n=%d err=%.3e\n", n, e_gbaw);
            g_failures++;
        }
        free(kv);
    }

    free(tmp);
    free(out);
    free(src);
}

static void test_kv_unpack_accuracy(void) {
    const int ns[] = {0, 1, 2, 3, 7, 8, 9, 15, 16, 17, 63, 64, 65, 1024, 70000};
    for (size_t ci = 0; ci < sizeof(ns) / sizeof(ns[0]); ++ci) {
        int n = ns[ci];
        size_t alloc_n = (n > 0) ? (size_t)n : 1U;
        uint64_t* kv_val = (uint64_t*)aligned_alloc(64, ((alloc_n * sizeof(uint64_t)) + 63U) & ~63U);
        uint64_t* kv_idx = (uint64_t*)aligned_alloc(64, ((alloc_n * sizeof(uint64_t)) + 63U) & ~63U);
        float* y = (float*)aligned_alloc(64, ((alloc_n * sizeof(float)) + 63U) & ~63U);
        double* ref = (double*)aligned_alloc(64, ((alloc_n * sizeof(double)) + 63U) & ~63U);
        double* got = (double*)aligned_alloc(64, ((alloc_n * sizeof(double)) + 63U) & ~63U);
        check(kv_val && kv_idx && y && ref && got, "kv_unpack alloc");

        for (int i = 0; i < n; ++i) {
            float fv = (float)(sin((double)i * 0.13) * 2.5 - 0.37);
            y[i] = fv;
            uint32_t fb;
            memcpy(&fb, &fv, sizeof(fb));
            kv_val[i] = (((uint64_t)fb) << 32U) | (uint64_t)(((unsigned)i * 7U) & 0xFFFFU);
            uint32_t perm = (uint32_t)(((uint64_t)i * 2654435761ULL) % (uint64_t)n);
            kv_idx[i] = (((uint64_t)perm) << 16U) | (uint64_t)((unsigned)i & 0xFFFFU);
        }

        kv_unpack_val_to_double_strat(kv_val, ref, n, KV_UNPACK_VAL_SCALAR);
        for (int s = 1; s < KV_UNPACK_VAL_STRAT_COUNT; ++s) {
            kv_unpack_val_to_double_strat(kv_val, got, n, (kv_unpack_val_strat_t)s);
            if (n > 0 && memcmp(ref, got, (size_t)n * sizeof(double)) != 0) {
                fprintf(stderr, "FAIL kv_unpack_val mismatch: n=%d strat=%s\n", n, kv_unpack_val_strat_name((unsigned)s));
                g_failures++;
            }
        }

        kv_unpack_idx_to_double_strat(kv_idx, y, ref, n, KV_UNPACK_IDX_SCALAR);
        kv_unpack_idx_to_double_strat(kv_idx, y, got, n, KV_UNPACK_IDX_GATHER);
        if (n > 0 && memcmp(ref, got, (size_t)n * sizeof(double)) != 0) {
            fprintf(stderr, "FAIL kv_unpack_idx gather mismatch: n=%d\n", n);
            g_failures++;
        }

        free(kv_val);
        free(kv_idx);
        free(y);
        free(ref);
        free(got);
    }
}

static void benchmark_kv_unpack_buckets(void) {
    const int max_n = CONV_BUCKET_CALIB_N[CONV_N_BUCKETS - 1];
    uint64_t* kv_val = (uint64_t*)aligned_alloc(64, (((size_t)max_n * sizeof(uint64_t)) + 63U) & ~63U);
    uint64_t* kv_idx = (uint64_t*)aligned_alloc(64, (((size_t)max_n * sizeof(uint64_t)) + 63U) & ~63U);
    float* y = (float*)aligned_alloc(64, (((size_t)max_n * sizeof(float)) + 63U) & ~63U);
    double* dst = (double*)aligned_alloc(64, (((size_t)max_n * sizeof(double)) + 63U) & ~63U);
    for (int i = 0; i < max_n; ++i) {
        float fv = (float)(sin((double)i * 0.037) + 0.35 * cos((double)i * 0.113));
        y[i] = fv;
        uint32_t fb;
        memcpy(&fb, &fv, sizeof(fb));
        kv_val[i] = (((uint64_t)fb) << 32U) | (uint64_t)((unsigned)i & 0xFFFFU);
    }

    printf("\nkvpair -> double unpack benchmark (ns/element, DVEC_LEN=%d):\n", DVEC_LEN);
    printf("%8s  %8s  %8s  %8s  %7s  |  %8s  %8s  %7s\n", "N", "val_sc", "val_shf", "val_gth", "winV", "idx_sc", "idx_gth", "winI");
    volatile double sink = 0.0;
    for (int b = 0; b < CONV_N_BUCKETS; ++b) {
        int n = CONV_BUCKET_CALIB_N[b];
        uint32_t stride = (uint32_t)((n > 7) ? ((n * 618033U) / 1000000U) | 1U : 1U);
        uint32_t mask = (uint32_t)(n - 1);
        for (int i = 0; i < n; ++i) {
            uint32_t idx = ((uint32_t)i * stride) & mask;
            kv_idx[i] = (((uint64_t)idx) << 16U) | (uint64_t)((unsigned)i & 0xFFFFU);
        }
        int iters = (n <= 256) ? 2000 : ((n <= 2048) ? 600 : ((n <= 16384) ? 160 : 40));
        double nsv[KV_UNPACK_VAL_STRAT_COUNT];
        int best_v = 0;
        for (int s = 0; s < KV_UNPACK_VAL_STRAT_COUNT; ++s) {
            double samples[5];
            for (int rnd = 0; rnd < 5; ++rnd) {
                double t0 = gb_cal_now_sec();
                for (int it = 0; it < iters; ++it) {
                    kv_unpack_val_to_double_strat(kv_val, dst, n, (kv_unpack_val_strat_t)s);
                    sink += dst[it & mask];
                }
                samples[rnd] = (gb_cal_now_sec() - t0) * 1e9 / ((double)iters * (double)n);
            }
            nsv[s] = gb_cal_median(samples, 5);
            if (nsv[s] < nsv[best_v]) best_v = s;
        }
        double nsi[KV_UNPACK_IDX_STRAT_COUNT];
        for (int s = 0; s < KV_UNPACK_IDX_STRAT_COUNT; ++s) {
            double samples[5];
            for (int rnd = 0; rnd < 5; ++rnd) {
                double t0 = gb_cal_now_sec();
                for (int it = 0; it < iters; ++it) {
                    kv_unpack_idx_to_double_strat(kv_idx, y, dst, n, (kv_unpack_idx_strat_t)s);
                    sink += dst[it & mask];
                }
                samples[rnd] = (gb_cal_now_sec() - t0) * 1e9 / ((double)iters * (double)n);
            }
            nsi[s] = gb_cal_median(samples, 5);
        }
        int best_i = (nsi[1] < nsi[0]) ? 1 : 0;
        printf("%8d  %8.2f  %8.2f  %8.2f  %7s  |  %8.2f  %8.2f  %7s\n", n, nsv[0], nsv[1], nsv[2], kv_unpack_val_strat_name((unsigned)best_v), nsi[0],
               nsi[1], kv_unpack_idx_strat_name((unsigned)best_i));
    }
    (void)sink;
    free(kv_val);
    free(kv_idx);
    free(y);
    free(dst);
}

static void benchmark_all_buckets(void) {
    const int max_n = CONV_BUCKET_CALIB_N[CONV_N_BUCKETS - 1];
    const size_t scratch_elems = gb_scratch_elems((size_t)max_n);
    const size_t bytes = ((scratch_elems * sizeof(double)) + 63U) & ~63U;

    double* src = (double*)aligned_alloc(64, bytes);
    double* tmp = (double*)aligned_alloc(64, bytes);
    double* dst = (double*)aligned_alloc(64, bytes);
    for (int i = 0; i < max_n; ++i) {
        src[i] = sin((double)i * 0.037) + 0.35 * cos((double)i * 0.113);
        if ((i % 97) < 5) src[i] -= 1.5;
    }

    printf("\nGB 4-pass double convolution benchmark (ns/element, DVEC_LEN=%d):\n", DVEC_LEN);
    printf("%8s  %9s  %9s  %9s  %9s  %8s\n", "N", "scalar", "prefix", "intrareg", "chunked", "winner");
    for (int b = 0; b < CONV_N_BUCKETS; ++b) {
        int n = CONV_BUCKET_CALIB_N[b];
        int r = gb_convolution_radius((uint32_t)n, 0.125f);
        int iters = (n <= 256) ? 600 : ((n <= 2048) ? 150 : ((n <= 16384) ? 40 : 12));
        double ns_el[CONV_STRAT_COUNT];
        int best_s = 0;
        for (int s = 0; s < CONV_STRAT_COUNT; ++s) {
            double samples[5];
            convolve_array_with_strat(src, tmp, dst, r, n, scratch_elems, (conv_strat_t)s);
            for (int rnd = 0; rnd < 5; ++rnd) {
                double t0 = gb_cal_now_sec();
                for (int it = 0; it < iters; ++it) {
                    convolve_array_with_strat(src, tmp, dst, r, n, scratch_elems, (conv_strat_t)s);
                }
                samples[rnd] = (gb_cal_now_sec() - t0) * 1e9 / ((double)iters * (double)n);
            }
            ns_el[s] = gb_cal_median(samples, 5);
            if (ns_el[s] < ns_el[best_s]) best_s = s;
        }
        printf("%8d  %9.2f  %9.2f  %9.2f  %9.2f  %8s\n", n, ns_el[0], ns_el[1], ns_el[2], ns_el[3], conv_strat_name((unsigned)best_s));
    }

    printf("\nBLS single-width (K=1) & multi-width (K=12) benchmark (ns/element, DVEC_LEN=%d):\n", DVEC_LEN);
    printf("%8s  %8s  %8s  %8s  %8s  %7s  |  %8s  %8s  %6s\n", "N", "scalar", "prefix", "intrareg", "chunked", "win1", "flat12", "tiled12", "winM");
    volatile double sink = 0.0;
    for (int b = 0; b < CONV_N_BUCKETS; ++b) {
        int n = CONV_BUCKET_CALIB_N[b];
        int w1 = (int)ceil(0.05 * (double)n);
        if (w1 < 1) w1 = 1;
        if (w1 >= n) w1 = n - 1;
        int widths[12];
        int nw = 0, prev_w = -1;
        for (int k = 0; k < 12; ++k) {
            double t = (double)k / 11.0;
            int w = (int)ceil(exp(log(0.01) + (log(0.5) - log(0.01)) * t) * (double)n);
            if (w < 1) w = 1;
            if (w >= n) w = n - 1;
            if (w != prev_w) {
                widths[nw++] = w;
                prev_w = w;
            }
        }
        int max_w = widths[nw - 1];
        memcpy(src + n, src, (size_t)max_w * sizeof(double));
        double total_y = 0.0;
        for (int i = 0; i < n; ++i) total_y += src[i];
        double mean_w = (total_y / (double)n) * (double)w1;

        int iters1 = (n <= 256) ? 800 : ((n <= 2048) ? 200 : ((n <= 16384) ? 50 : 15));
        double ns1[CONV_STRAT_COUNT];
        int best1 = 0;
        for (int s = 0; s < CONV_STRAT_COUNT; ++s) {
            double samples[5];
            for (int rnd = 0; rnd < 5; ++rnd) {
                double t0 = gb_cal_now_sec();
                for (int it = 0; it < iters1; ++it) {
                    sink += bls_run_single_width(src, tmp, n, w1, mean_w, (conv_strat_t)s).max_dev;
                }
                samples[rnd] = (gb_cal_now_sec() - t0) * 1e9 / ((double)iters1 * (double)n);
            }
            ns1[s] = gb_cal_median(samples, 5);
            if (ns1[s] < ns1[best1]) best1 = s;
        }

        bls_build_centered_prefix_from_double(src, tmp, n, max_w, total_y / (double)n);
        int itersm = (n <= 256) ? 200 : ((n <= 2048) ? 60 : ((n <= 16384) ? 16 : 6));
        double nsm[2];
        for (int s = 0; s < 2; ++s) {
            double samples[5];
            for (int rnd = 0; rnd < 5; ++rnd) {
                double t0 = gb_cal_now_sec();
                for (int it = 0; it < itersm; ++it) {
                    bls_overall_best_t ov = (s == 1) ? bls_multi_scan_tiled_centered(tmp, n, widths, nw, total_y)
                                                     : bls_multi_scan_flat_centered(tmp, n, widths, nw, total_y);
                    sink += ov.best_score;
                }
                samples[rnd] = (gb_cal_now_sec() - t0) * 1e9 / ((double)itersm * (double)n);
            }
            nsm[s] = gb_cal_median(samples, 5);
        }
        printf("%8d  %8.2f  %8.2f  %8.2f  %8.2f  %7s  |  %8.2f  %8.2f  %6s\n", n, ns1[0], ns1[1], ns1[2], ns1[3], conv_strat_name((unsigned)best1), nsm[0],
               nsm[1], (nsm[1] < nsm[0]) ? "tiled" : "flat");
    }
    (void)sink;

    conv_scaling_t cal = conv_scaling_defaults();
    check(conv_calibrate_runtime(&cal, 1) == 0, "conv_calibrate_runtime");
    char summary[160];
    conv_format_summary(&cal, summary, sizeof(summary));
    printf("\nCalibrated summary: %s\n", summary);

    free(src);
    free(tmp);
    free(dst);
}

int main(void) {
    test_gb_accuracy();
    test_gb_pass3_fused_accuracy();
    test_bls_accuracy();
    test_kv_unpack_accuracy();
    benchmark_all_buckets();
    benchmark_kv_unpack_buckets();
    if (g_failures > 0) {
        fprintf(stderr, "conv_test: %d FAILURES\n", g_failures);
        return 1;
    }
    printf("conv_test: PASS\n");
    return 0;
}
