#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../utils/compat.h"
#include "nufft1.h"

/* Build the calibration helper as a single translation unit so it can call the
 * static breadth FFT / COBRAVO kernels directly. */
#ifndef NUFFT1_SCALING_BOOTSTRAP
#    define NUFFT1_SCALING_BOOTSTRAP 1
#endif
#include "nufft1.c"

#define IHSNPEAKS_CONV_KERNELS_ONLY 1
#include "../utils/bls.h"

static double now_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1.0e-9 * (double)ts.tv_nsec;
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

static double median_of(double *vals, size_t n) {
    if (!vals || n == 0) return NAN;
    qsort(vals, n, sizeof(double), cmp_double);
    if (n & 1U) return vals[n >> 1U];
    return 0.5 * (vals[(n >> 1U) - 1U] + vals[n >> 1U]);
}

static void fill_inputs(double *x, float *val, int m) {
    srand(1);
    for (int i = 0; i < m; ++i) {
        x[i] = (double)rand() / (double)RAND_MAX;
        val[i] = (float)(2.0 * (double)rand() / (double)RAND_MAX - 1.0);
    }
}

static size_t round64(size_t size) { return (size + 63U) & ~(size_t)63U; }

static float *alloc_aligned_float_local(size_t n) {
    size_t bytes = round64(n * sizeof(float));
    if (bytes < 64U) bytes = 64U;
    float *ptr = (float *)aligned_alloc(64, bytes);
    if (ptr) memset(ptr, 0, bytes);
    return ptr;
}

static VECF *alloc_aligned_bvec_local(size_t n) {
    size_t bytes = round64(n * sizeof(VECF));
    if (bytes < 64U) bytes = 64U;
    VECF *ptr = (VECF *)aligned_alloc(64, bytes);
    if (ptr) memset(ptr, 0, bytes);
    return ptr;
}

static void fill_bfft_inputs(VECF *real, VECF *imag, size_t n, unsigned int seed) {
    srand(seed);
    for (size_t k = 0; k < n; ++k) {
        VECF vr = {}, vi = {};
        for (int l = 0; l < VECF_LEN; ++l) {
            vr[l] = (float)(2.0 * (double)rand() / (double)RAND_MAX - 1.0);
            vi[l] = (float)(2.0 * (double)rand() / (double)RAND_MAX - 1.0);
        }
        real[k] = vr;
        imag[k] = vi;
    }
}

static void naive_dft_lane(const VECF *real, const VECF *imag, int lane, float *out_r, float *out_i, size_t n) {
    for (size_t k = 0; k < n; ++k) {
        double sr = 0.0, si = 0.0;
        for (size_t t = 0; t < n; ++t) {
            double a = 2.0 * M_PI * (double)((k * t) % n) / (double)n;
            double c = cos(a), s = sin(a);
            double rt = (double)real[t][lane];
            double it = (double)imag[t][lane];
            sr += rt * c - it * s;
            si += rt * s + it * c;
        }
        out_r[k] = (float)sr;
        out_i[k] = (float)si;
    }
}

static int bfft_self_test(void) {
    static const uint32_t orders[] = {5U, 8U, 10U};
    for (size_t oi = 0; oi < sizeof(orders) / sizeof(orders[0]); ++oi) {
        uint32_t order = orders[oi];
        uint32_t n = 1U << order;
        VECF *orig_r = alloc_aligned_bvec_local(n);
        VECF *orig_i = alloc_aligned_bvec_local(n);
        VECF *got_r = alloc_aligned_bvec_local(n);
        VECF *got_i = alloc_aligned_bvec_local(n);
        float *tw_r = alloc_aligned_float_local(n);
        float *tw_i = alloc_aligned_float_local(n);
        float *dft_r = (float *)malloc(n * sizeof(float));
        float *dft_i = (float *)malloc(n * sizeof(float));
        if (!orig_r || !orig_i || !got_r || !got_i || !tw_r || !tw_i || !dft_r || !dft_i) {
            free(orig_r);
            free(orig_i);
            free(got_r);
            free(got_i);
            free(tw_r);
            free(tw_i);
            free(dft_r);
            free(dft_i);
            return 1;
        }

        fill_bfft_inputs(orig_r, orig_i, n, 700U + order);
        for (int fuse = 1; fuse <= 4; ++fuse) {
            memcpy(got_r, orig_r, (size_t)n * sizeof(VECF));
            memcpy(got_i, orig_i, (size_t)n * sizeof(VECF));
            memset(tw_r, 0, n * sizeof(float));
            memset(tw_i, 0, n * sizeof(float));
            generate_fft_buffer_breadth(n, tw_r, tw_i, fuse);
            sande_tukey_in_place_breadth_with_fuse(got_r, got_i, tw_r, tw_i, n, fuse);
            table_shuffle_breadth(got_r, got_i, order);

            double max_rel = 0.0;
            for (int lane = 0; lane < VECF_LEN; lane += (VECF_LEN > 4 ? VECF_LEN - 1 : 1)) {
                naive_dft_lane(orig_r, orig_i, lane, dft_r, dft_i, n);
                for (uint32_t k = 0; k < n; ++k) {
                    double dr = fabs((double)got_r[k][lane] - (double)dft_r[k]);
                    double di = fabs((double)got_i[k][lane] - (double)dft_i[k]);
                    double mag = hypot((double)dft_r[k], (double)dft_i[k]);
                    if (mag > 1e-6) {
                        double rel = hypot(dr, di) / mag;
                        if (rel > max_rel) max_rel = rel;
                    }
                }
            }
            if (!(max_rel < 2e-4)) {
                fprintf(stderr, "scaling: breadth FFT N=%u fuse=%d DFT mismatch max_rel=%.3e\n", n, fuse, max_rel);
                free(orig_r);
                free(orig_i);
                free(got_r);
                free(got_i);
                free(tw_r);
                free(tw_i);
                free(dft_r);
                free(dft_i);
                return 1;
            }
        }
        printf("scaling: breadth FFT N=%u fuse=1..4 OK\n", n);
        free(orig_r);
        free(orig_i);
        free(got_r);
        free(got_i);
        free(tw_r);
        free(tw_i);
        free(dft_r);
        free(dft_i);
    }
    return 0;
}

static int bitrev_self_test(void) {
    bcobra_init();
    static const uint32_t orders[] = {8U, 9U, 10U, 12U, 14U};
    VECF *buf_a_r = alloc_aligned_bvec_local(2U * BCOBRA_BLOCK_ELEMS);
    VECF *buf_a_i = alloc_aligned_bvec_local(2U * BCOBRA_BLOCK_ELEMS);
    if (!buf_a_r || !buf_a_i) {
        free(buf_a_r);
        free(buf_a_i);
        return 1;
    }

    int rc = 0;
    for (size_t t = 0; t < sizeof(orders) / sizeof(orders[0]); ++t) {
        uint32_t order = orders[t];
        uint32_t n = 1U << order;
        VECF *ref_r = alloc_aligned_bvec_local(n);
        VECF *ref_i = alloc_aligned_bvec_local(n);
        VECF *got_r = alloc_aligned_bvec_local(n);
        VECF *got_i = alloc_aligned_bvec_local(n);
        if (!ref_r || !ref_i || !got_r || !got_i) {
            rc = 1;
            free(ref_r);
            free(ref_i);
            free(got_r);
            free(got_i);
            break;
        }

        fill_bfft_inputs(ref_r, ref_i, n, 400U + order);
        memcpy(got_r, ref_r, (size_t)n * sizeof(VECF));
        memcpy(got_i, ref_i, (size_t)n * sizeof(VECF));

        table_shuffle_breadth(ref_r, ref_i, order);
        cobravo_shuffle_breadth(got_r, got_i, order, buf_a_r, buf_a_i, buf_a_r + BCOBRA_BLOCK_ELEMS, buf_a_i + BCOBRA_BLOCK_ELEMS);
        if (memcmp(ref_r, got_r, (size_t)n * sizeof(VECF)) != 0 || memcmp(ref_i, got_i, (size_t)n * sizeof(VECF)) != 0) {
            fprintf(stderr, "scaling: breadth COBRAVO mismatch at N=%u\n", n);
            rc = 1;
            free(ref_r);
            free(ref_i);
            free(got_r);
            free(got_i);
            break;
        }

        fill_bfft_inputs(ref_r, ref_i, n, 500U + order);
        memcpy(got_r, ref_r, (size_t)n * sizeof(VECF));
        table_shuffle_1d_breadth(ref_r, order);
        cobravo_shuffle_1d_breadth(got_r, order, buf_a_r, buf_a_r + BCOBRA_BLOCK_ELEMS);
        if (memcmp(ref_r, got_r, (size_t)n * sizeof(VECF)) != 0) {
            fprintf(stderr, "scaling: breadth 1D COBRAVO mismatch at N=%u\n", n);
            rc = 1;
            free(ref_r);
            free(ref_i);
            free(got_r);
            free(got_i);
            break;
        }
        free(ref_r);
        free(ref_i);
        free(got_r);
        free(got_i);
    }
    free(buf_a_r);
    free(buf_a_i);
    return rc;
}

/* Measure single breadth FFT execution (over inner iterations scaled to avoid timer quantization) */
static double run_bfft_batch(VECF *real, VECF *imag, const VECF *orig_r, const VECF *orig_i, const float *tw_r, const float *tw_i, uint32_t n, int fuse,
                             int inner) {
    double dt_sum = 0.0;
    for (int r = 0; r < inner; ++r) {
        memcpy(real, orig_r, (size_t)n * sizeof(VECF));
        memcpy(imag, orig_i, (size_t)n * sizeof(VECF));
        double t0 = now_seconds();
        sande_tukey_in_place_breadth_with_fuse(real, imag, tw_r, tw_i, n, fuse);
        dt_sum += now_seconds() - t0;
    }
    return dt_sum / (double)inner;
}

/* Interleaved breadth FFT fuse selector fitted to median run times across {512, 2048, 8192}. */
static int pick_breadth_fuse(void) {
    static const uint32_t ns[] = {512U, 2048U, 8192U};
    static const int inners[] = {16, 8, 4};
    enum { NS_CNT = 3, FUSE_CNT = 4, TRIALS = 25 };

    double score[FUSE_CNT + 1] = {0};
    for (int ni = 0; ni < NS_CNT; ++ni) {
        uint32_t n = ns[ni];
        VECF *orig_r = alloc_aligned_bvec_local(n);
        VECF *orig_i = alloc_aligned_bvec_local(n);
        VECF *real = alloc_aligned_bvec_local(n);
        VECF *imag = alloc_aligned_bvec_local(n);
        float *tw_r[FUSE_CNT] = {0}, *tw_i[FUSE_CNT] = {0};
        if (!orig_r || !orig_i || !real || !imag) {
            free(orig_r);
            free(orig_i);
            free(real);
            free(imag);
            return 2;
        }
        fill_bfft_inputs(orig_r, orig_i, n, 1234U + (uint32_t)ni);

        for (int fi = 0; fi < FUSE_CNT; ++fi) {
            tw_r[fi] = alloc_aligned_float_local(n);
            tw_i[fi] = alloc_aligned_float_local(n);
            if (!tw_r[fi] || !tw_i[fi]) {
                for (int fj = 0; fj <= fi; ++fj) {
                    free(tw_r[fj]);
                    free(tw_i[fj]);
                }
                free(orig_r);
                free(orig_i);
                free(real);
                free(imag);
                return 2;
            }
            generate_fft_buffer_breadth(n, tw_r[fi], tw_i[fi], fi + 1);
            run_bfft_batch(real, imag, orig_r, orig_i, tw_r[fi], tw_i[fi], n, fi + 1, 2);
        }

        double samples[FUSE_CNT][TRIALS];
        for (int t = 0; t < TRIALS; ++t) {
            for (int k = 0; k < FUSE_CNT; ++k) {
                int fi = (k + t) % FUSE_CNT;
                samples[fi][t] = run_bfft_batch(real, imag, orig_r, orig_i, tw_r[fi], tw_i[fi], n, fi + 1, inners[ni]);
            }
        }
        for (int fi = 0; fi < FUSE_CNT; ++fi) {
            double med = median_of(samples[fi], TRIALS);
            score[fi + 1] += med / (double)n;
            free(tw_r[fi]);
            free(tw_i[fi]);
        }
        free(orig_r);
        free(orig_i);
        free(real);
        free(imag);
    }

    int best_f = 1;
    double best_s = score[1];
    for (int f = 2; f <= 4; ++f) {
        if (score[f] < best_s) {
            best_s = score[f];
            best_f = f;
        }
    }
    printf("scaling: breadth FFT fuse median scores L1=%.3e L2=%.3e L3=%.3e L4=%.3e -> F_B_FFT_FUSE=%d\n", score[1], score[2], score[3], score[4], best_f);
    return best_f;
}

/* Interleaved breadth alpha regression fitted to per-size median run times. */
static int fit_breadth_alpha(int fuse, double *alpha_out, double *unit_bfft_out) {
    static const uint32_t ns[] = {256U, 512U, 1024U, 2048U, 4096U, 8192U};
    static const int inners[] = {32, 24, 16, 8, 6, 4};
    enum { K = 6, TRIALS = 31 };

    VECF *orig_r[K] = {0}, *orig_i[K] = {0}, *real[K] = {0}, *imag[K] = {0};
    float *tw_r[K] = {0}, *tw_i[K] = {0};
    for (int i = 0; i < K; ++i) {
        uint32_t n = ns[i];
        orig_r[i] = alloc_aligned_bvec_local(n);
        orig_i[i] = alloc_aligned_bvec_local(n);
        real[i] = alloc_aligned_bvec_local(n);
        imag[i] = alloc_aligned_bvec_local(n);
        tw_r[i] = alloc_aligned_float_local(n);
        tw_i[i] = alloc_aligned_float_local(n);
        if (!orig_r[i] || !orig_i[i] || !real[i] || !imag[i] || !tw_r[i] || !tw_i[i]) {
            for (int j = 0; j <= i; ++j) {
                free(orig_r[j]);
                free(orig_i[j]);
                free(real[j]);
                free(imag[j]);
                free(tw_r[j]);
                free(tw_i[j]);
            }
            return 1;
        }
        fill_bfft_inputs(orig_r[i], orig_i[i], n, 2000U + (uint32_t)i);
        generate_fft_buffer_breadth(n, tw_r[i], tw_i[i], fuse);
        run_bfft_batch(real[i], imag[i], orig_r[i], orig_i[i], tw_r[i], tw_i[i], n, fuse, 4);
    }

    double samples[K][TRIALS];
    for (int t = 0; t < TRIALS; ++t) {
        for (int s = 0; s < K; ++s) {
            int i = (s + t) % K;
            samples[i][t] = run_bfft_batch(real[i], imag[i], orig_r[i], orig_i[i], tw_r[i], tw_i[i], ns[i], fuse, inners[i]);
        }
    }

    double xs[K], ys[K];
    for (int i = 0; i < K; ++i) {
        double med = median_of(samples[i], TRIALS);
        if (!isfinite(med) || med <= 0.0) return 1;
        xs[i] = log2((double)ns[i]);
        ys[i] = log2(med / (double)ns[i]);
        free(orig_r[i]);
        free(orig_i[i]);
        free(real[i]);
        free(imag[i]);
        free(tw_r[i]);
        free(tw_i[i]);
    }

    double mx = 0.0, my = 0.0;
    for (int i = 0; i < K; ++i) {
        mx += xs[i];
        my += ys[i];
    }
    mx /= (double)K;
    my /= (double)K;
    double num = 0.0, den = 0.0;
    for (int i = 0; i < K; ++i) {
        num += (xs[i] - mx) * (ys[i] - my);
        den += (xs[i] - mx) * (xs[i] - mx);
    }
    if (den <= 0.0) return 1;
    double slope = num / den;
    double intercept = my - slope * mx;
    double b_alpha = fmax(0.05, slope);
    *alpha_out = b_alpha;
    *unit_bfft_out = pow(2.0, intercept);
    return 0;
}

typedef struct {
    nufft1_mode mode;
    nufft1_plan *plan;
    nufft1_workspace *ws;
    float *tw_r, *tw_i, *fft_r, *fft_i, *cob_r, *cob_i, *out_r, *out_i;
    int n, nout;
} bench_bundle_t;

static int alloc_bundle(bench_bundle_t *b, nufft1_mode mode, int m, int n) {
    memset(b, 0, sizeof(*b));
    b->mode = mode;
    b->n = n;
    b->nout = (mode == NUFFT1_PSWF43) ? (n + (n >> 1)) : n;
    nufft1_external_sizes sz = nufft1_external_sizes_for_plan(n, mode);
    b->tw_r = alloc_aligned_float_local(sz.twiddle_len);
    b->tw_i = alloc_aligned_float_local(sz.twiddle_len);
    b->fft_r = alloc_aligned_float_local(sz.fft_len);
    b->fft_i = alloc_aligned_float_local(sz.fft_len);
    b->cob_r = alloc_aligned_float_local(sz.cobra_len);
    b->cob_i = alloc_aligned_float_local(sz.cobra_len);
    b->out_r = alloc_aligned_float_local((size_t)b->nout * (size_t)VECF_LEN);
    b->out_i = alloc_aligned_float_local((size_t)b->nout * (size_t)VECF_LEN);
    b->plan = nufft1_initialize_shared(m, n, 1, mode, b->tw_r, b->tw_i);
    b->ws = nufft1_create_workspace(b->plan, b->fft_r, b->fft_i, b->cob_r, b->cob_i);
    return (b->tw_r && b->tw_i && b->fft_r && b->fft_i && b->cob_r && b->cob_i && b->out_r && b->out_i && b->plan && b->ws) ? 0 : -1;
}

static void free_bundle(bench_bundle_t *b) {
    nufft1_free_workspace(b->ws);
    nufft1_free_plan(b->plan);
    free(b->tw_r);
    free(b->tw_i);
    free(b->fft_r);
    free(b->fft_i);
    free(b->cob_r);
    free(b->cob_i);
    free(b->out_r);
    free(b->out_i);
}

/* Interleaved median calibration for beta_exec, beta_pre, gamma, and COBRAVO across PSWF21/PSWF43. */
static int calibrate_pswf_and_bitrev_interleaved(int fuse, double b_alpha, double unit_bfft, double *beta21_out, double *beta43_out, double *pre21_out,
                                                 double *pre43_out, double *gamma21_out, double *gamma43_out, int *use_cobravo_out) {
    const double unit21 = unit_bfft * pow(2.0, 1.0 + b_alpha);
    const double unit43 = unit21 * (2.0 / 3.0);

    /* Phase A: M >> N regime (N = 64, M = 16384) for interleaved precompute, execute, and FFT baseline */
    const int m_beta = 16384;
    const int n_beta = 64;
    const uint32_t nfft_beta = (uint32_t)(2 * n_beta);
    enum { BETA_TRIALS = 31 };

    double *x = (double *)malloc((size_t)m_beta * sizeof(double));
    float *val = (float *)malloc((size_t)m_beta * sizeof(float));
    if (!x || !val) {
        free(x);
        free(val);
        return 1;
    }
    fill_inputs(x, val, m_beta);

    bench_bundle_t b21 = {0}, b43 = {0};
    if (alloc_bundle(&b21, NUFFT1_PSWF21, m_beta, n_beta) != 0 || alloc_bundle(&b43, NUFFT1_PSWF43, m_beta, n_beta) != 0) {
        free_bundle(&b21);
        free_bundle(&b43);
        free(x);
        free(val);
        return 1;
    }

    VECF *fft_orig_r = alloc_aligned_bvec_local(nfft_beta);
    VECF *fft_orig_i = alloc_aligned_bvec_local(nfft_beta);
    VECF *fft_r = alloc_aligned_bvec_local(nfft_beta);
    VECF *fft_i = alloc_aligned_bvec_local(nfft_beta);
    float *fft_tw_r = alloc_aligned_float_local(nfft_beta);
    float *fft_tw_i = alloc_aligned_float_local(nfft_beta);
    if (!fft_orig_r || !fft_orig_i || !fft_r || !fft_i || !fft_tw_r || !fft_tw_i) {
        free(fft_orig_r);
        free(fft_orig_i);
        free(fft_r);
        free(fft_i);
        free(fft_tw_r);
        free(fft_tw_i);
        free_bundle(&b21);
        free_bundle(&b43);
        free(x);
        free(val);
        return 1;
    }
    fill_bfft_inputs(fft_orig_r, fft_orig_i, nfft_beta, 555U);
    generate_fft_buffer_breadth(nfft_beta, fft_tw_r, fft_tw_i, fuse);

    for (int w = 0; w < 3; ++w) {
        nufft1_precompute(b21.ws, x, m_beta, 1.0);
        nufft1_precompute(b43.ws, x, m_beta, 1.0);
        nufft1_execute_breadth(b21.ws, x, val, 0.125, b21.nout, 0, 1, NUFFT1_OUT_SLOTS_RAW, b21.out_r, b21.out_i);
        nufft1_execute_breadth(b43.ws, x, val, 0.125, b43.nout, 0, 1, NUFFT1_OUT_SLOTS_RAW, b43.out_r, b43.out_i);
        run_bfft_batch(fft_r, fft_i, fft_orig_r, fft_orig_i, fft_tw_r, fft_tw_i, nfft_beta, fuse, 8);
    }

    double s_pre21[BETA_TRIALS], s_pre43[BETA_TRIALS], s_exe21[BETA_TRIALS], s_exe43[BETA_TRIALS], s_fft[BETA_TRIALS];
    for (int t = 0; t < BETA_TRIALS; ++t) {
        for (int k = 0; k < 5; ++k) {
            int slot = (k + t) % 5;
            if (slot == 0) {
                double t0 = now_seconds();
                for (int r = 0; r < 4; ++r) nufft1_precompute(b21.ws, x, m_beta, 1.0);
                s_pre21[t] = (now_seconds() - t0) / 4.0;
            } else if (slot == 1) {
                double t0 = now_seconds();
                for (int r = 0; r < 4; ++r) nufft1_precompute(b43.ws, x, m_beta, 1.0);
                s_pre43[t] = (now_seconds() - t0) / 4.0;
            } else if (slot == 2) {
                double t0 = now_seconds();
                for (int r = 0; r < 4; ++r) nufft1_execute_breadth(b21.ws, x, val, 0.125, b21.nout, 0, 1, NUFFT1_OUT_SLOTS_RAW, b21.out_r, b21.out_i);
                s_exe21[t] = (now_seconds() - t0) / 4.0;
            } else if (slot == 3) {
                double t0 = now_seconds();
                for (int r = 0; r < 4; ++r) nufft1_execute_breadth(b43.ws, x, val, 0.125, b43.nout, 0, 1, NUFFT1_OUT_SLOTS_RAW, b43.out_r, b43.out_i);
                s_exe43[t] = (now_seconds() - t0) / 4.0;
            } else {
                s_fft[t] = run_bfft_batch(fft_r, fft_i, fft_orig_r, fft_orig_i, fft_tw_r, fft_tw_i, nfft_beta, fuse, 16);
            }
        }
    }

    double med_pre21 = median_of(s_pre21, BETA_TRIALS);
    double med_pre43 = median_of(s_pre43, BETA_TRIALS);
    double med_exe21 = median_of(s_exe21, BETA_TRIALS);
    double med_exe43 = median_of(s_exe43, BETA_TRIALS);
    double med_fft = median_of(s_fft, BETA_TRIALS);
    double spread21 = fmax(med_exe21 - med_fft, 0.25 * med_exe21);
    double spread43 = fmax(med_exe43 - med_fft, 0.25 * med_exe43);

    *beta21_out = fmax(0.01, spread21 / ((double)m_beta * unit21));
    *beta43_out = fmax(0.01, spread43 / ((double)m_beta * unit43));
    *pre21_out = fmax(0.01, med_pre21 / ((double)m_beta * unit21));
    *pre43_out = fmax(0.01, med_pre43 / ((double)m_beta * unit43));

    free_bundle(&b21);
    free_bundle(&b43);
    free(fft_orig_r);
    free(fft_orig_i);
    free(fft_r);
    free(fft_i);
    free(fft_tw_r);
    free(fft_tw_i);
    free(x);
    free(val);

    /* Phase B: N >> M regime (N = 16384, M = 4) for interleaved deconv/slot-table setup (gamma) */
    const int n_gamma = 16384;
    const int n_gamma_out21 = n_gamma;
    const int n_gamma_out43 = n_gamma + (n_gamma >> 1);
    const int nfft_gamma = 2 * n_gamma;
    enum { GAMMA_TRIALS = 21 };

    float *g_tw21_r = alloc_aligned_float_local((size_t)nfft_gamma);
    float *g_tw21_i = alloc_aligned_float_local((size_t)nfft_gamma);
    float *g_tw43_r = alloc_aligned_float_local((size_t)nfft_gamma);
    float *g_tw43_i = alloc_aligned_float_local((size_t)nfft_gamma);
    if (!g_tw21_r || !g_tw21_i || !g_tw43_r || !g_tw43_i) {
        free(g_tw21_r);
        free(g_tw21_i);
        free(g_tw43_r);
        free(g_tw43_i);
        return 1;
    }
    generate_fft_buffer_breadth((uint32_t)nfft_gamma, g_tw21_r, g_tw21_i, fuse);
    generate_fft_buffer_breadth((uint32_t)nfft_gamma, g_tw43_r, g_tw43_i, fuse);

    for (int w = 0; w < 2; ++w) {
        nufft1_free_plan(nufft1_initialize_shared_precomputed(4, n_gamma, 1, NUFFT1_PSWF21, g_tw21_r, g_tw21_i));
        nufft1_free_plan(nufft1_initialize_shared_precomputed(4, n_gamma, 1, NUFFT1_PSWF43, g_tw43_r, g_tw43_i));
    }

    double s_dec21[GAMMA_TRIALS], s_dec43[GAMMA_TRIALS];
    for (int t = 0; t < GAMMA_TRIALS; ++t) {
        for (int k = 0; k < 2; ++k) {
            int slot = (k + t) & 1;
            if (slot == 0) {
                double t0 = now_seconds();
                nufft1_plan *p = nufft1_initialize_shared_precomputed(4, n_gamma, 1, NUFFT1_PSWF21, g_tw21_r, g_tw21_i);
                s_dec21[t] = now_seconds() - t0;
                nufft1_free_plan(p);
            } else {
                double t0 = now_seconds();
                nufft1_plan *p = nufft1_initialize_shared_precomputed(4, n_gamma, 1, NUFFT1_PSWF43, g_tw43_r, g_tw43_i);
                s_dec43[t] = now_seconds() - t0;
                nufft1_free_plan(p);
            }
        }
    }

    double med_dec21 = median_of(s_dec21, GAMMA_TRIALS);
    double med_dec43 = median_of(s_dec43, GAMMA_TRIALS);
    *gamma21_out = fmax(0.01, med_dec21 / ((double)n_gamma_out21 * unit21));
    *gamma43_out = fmax(0.01, med_dec43 / ((double)n_gamma_out43 * unit43));
    free(g_tw21_r);
    free(g_tw21_i);
    free(g_tw43_r);
    free(g_tw43_i);

    /* Phase C: Interleaved median bit-reversal comparison at N = 16384 */
    bcobra_init();
    const uint32_t br_order = 14U;
    const uint32_t br_n = 1U << br_order;
    enum { BR_TRIALS = 25 };
    VECF *arr_r = alloc_aligned_bvec_local(br_n);
    VECF *arr_i = alloc_aligned_bvec_local(br_n);
    VECF *buf_a_r = alloc_aligned_bvec_local(2U * BCOBRA_BLOCK_ELEMS);
    VECF *buf_a_i = alloc_aligned_bvec_local(2U * BCOBRA_BLOCK_ELEMS);
    if (!arr_r || !arr_i || !buf_a_r || !buf_a_i) {
        free(arr_r);
        free(arr_i);
        free(buf_a_r);
        free(buf_a_i);
        return 1;
    }
    fill_bfft_inputs(arr_r, arr_i, br_n, 333U);
    table_shuffle_breadth(arr_r, arr_i, br_order);
    cobravo_shuffle_breadth(arr_r, arr_i, br_order, buf_a_r, buf_a_i, buf_a_r + BCOBRA_BLOCK_ELEMS, buf_a_i + BCOBRA_BLOCK_ELEMS);

    double s_tab[BR_TRIALS], s_cbv[BR_TRIALS];
    for (int t = 0; t < BR_TRIALS; ++t) {
        for (int k = 0; k < 2; ++k) {
            if (((k + t) & 1) == 0) {
                double t0 = now_seconds();
                table_shuffle_breadth(arr_r, arr_i, br_order);
                s_tab[t] = now_seconds() - t0;
            } else {
                double t0 = now_seconds();
                cobravo_shuffle_breadth(arr_r, arr_i, br_order, buf_a_r, buf_a_i, buf_a_r + BCOBRA_BLOCK_ELEMS, buf_a_i + BCOBRA_BLOCK_ELEMS);
                s_cbv[t] = now_seconds() - t0;
            }
        }
    }
    double med_tab = median_of(s_tab, BR_TRIALS);
    double med_cbv = median_of(s_cbv, BR_TRIALS);
    *use_cobravo_out = (med_cbv <= med_tab) ? 1 : 0;
    printf("scaling: breadth bit-rev N=%u median table=%.2f us cobravo=%.2f us -> %s\n", br_n, med_tab * 1e6, med_cbv * 1e6,
           *use_cobravo_out ? "COBRAVO" : "table");
    printf("scaling: median pre21=%.2f us pre43=%.2f us exe21=%.2f us exe43=%.2f us fft128=%.2f us dec21=%.2f us dec43=%.2f us\n", med_pre21 * 1e6,
           med_pre43 * 1e6, med_exe21 * 1e6, med_exe43 * 1e6, med_fft * 1e6, med_dec21 * 1e6, med_dec43 * 1e6);

    free(arr_r);
    free(arr_i);
    free(buf_a_r);
    free(buf_a_i);
    return 0;
}

int main(int argc, char **argv) {
    const char *path = argc > 1 ? argv[1] : "scaling.h";

    if (bitrev_self_test() != 0) return 1;
    if (bfft_self_test() != 0) return 1;

    int b_fuse = pick_breadth_fuse();
    double b_alpha = 0.20;
    double unit_bfft = 1e-9;
    if (fit_breadth_alpha(b_fuse, &b_alpha, &unit_bfft) != 0) {
        printf("scaling: breadth alpha fit failed; using fallback %.4f\n", b_alpha);
    } else {
        printf("scaling: median b_alpha=%.6f unit_bfft=%.3e s\n", b_alpha, unit_bfft);
    }

    double b_beta21 = 2.5, b_beta43 = 4.5, b_pre21 = 1.5, b_pre43 = 2.0, gamma21 = 10.0, gamma43 = 20.0;
    int use_cobravo = 1;
    if (calibrate_pswf_and_bitrev_interleaved(b_fuse, b_alpha, unit_bfft, &b_beta21, &b_beta43, &b_pre21, &b_pre43, &gamma21, &gamma43, &use_cobravo) != 0) {
        return 1;
    }
    printf("scaling: fitted beta21=%.4f beta43=%.4f pre21=%.4f pre43=%.4f gamma21=%.4f gamma43=%.4f\n", b_beta21, b_beta43, b_pre21, b_pre43, gamma21, gamma43);

    conv_scaling_t conv_sc = conv_scaling_defaults();
    if (conv_calibrate_runtime(&conv_sc, 1) != 0) {
        printf("scaling: conv/BLS calibration failed; using fallback defaults\n");
    } else {
        char conv_sum[160];
        conv_format_summary(&conv_sc, conv_sum, sizeof(conv_sum));
        printf("scaling: conv/BLS strategies: %s\n", conv_sum);
    }

    FILE *f = fopen(path, "w");
    if (!f) return 1;
    fprintf(f,
            "#define F_ALPHA %.10g\n"
            "#define F_B_ALPHA %.10g\n"
            "#define F_B_FFT_RATIO 1.0\n"
            "#define F_B_FFT_FUSE %d\n"
            "#define F_PSWF21_B_PPOLY_BETA %.10g\n"
            "#define F_PSWF21_B_PPOLY_PRE %.10g\n"
            "#define F_PSWF21_GAMMA %.10g\n"
            "#define F_PSWF43_B_PPOLY_BETA %.10g\n"
            "#define F_PSWF43_B_PPOLY_PRE %.10g\n"
            "#define F_PSWF43_GAMMA %.10g\n"
            "#define F_BITREV_COBRAVO %d\n"
            "#define CONV_GB_STRAT_B0 %u\n"
            "#define CONV_GB_STRAT_B1 %u\n"
            "#define CONV_GB_STRAT_B2 %u\n"
            "#define CONV_GB_STRAT_B3 %u\n"
            "#define CONV_GB_STRAT_B4 %u\n"
            "#define CONV_GB_STRAT_B5 %u\n"
            "#define CONV_BLS_SINGLE_STRAT_B0 %u\n"
            "#define CONV_BLS_SINGLE_STRAT_B1 %u\n"
            "#define CONV_BLS_SINGLE_STRAT_B2 %u\n"
            "#define CONV_BLS_SINGLE_STRAT_B3 %u\n"
            "#define CONV_BLS_SINGLE_STRAT_B4 %u\n"
            "#define CONV_BLS_SINGLE_STRAT_B5 %u\n"
            "#define CONV_BLS_MULTI_STRAT_B0 %u\n"
            "#define CONV_BLS_MULTI_STRAT_B1 %u\n"
            "#define CONV_BLS_MULTI_STRAT_B2 %u\n"
            "#define CONV_BLS_MULTI_STRAT_B3 %u\n"
            "#define CONV_BLS_MULTI_STRAT_B4 %u\n"
            "#define CONV_BLS_MULTI_STRAT_B5 %u\n"
            "#define CONV_UNPACK_VAL_STRAT_B0 %u\n"
            "#define CONV_UNPACK_VAL_STRAT_B1 %u\n"
            "#define CONV_UNPACK_VAL_STRAT_B2 %u\n"
            "#define CONV_UNPACK_VAL_STRAT_B3 %u\n"
            "#define CONV_UNPACK_VAL_STRAT_B4 %u\n"
            "#define CONV_UNPACK_VAL_STRAT_B5 %u\n"
            "#define CONV_UNPACK_IDX_STRAT_B0 %u\n"
            "#define CONV_UNPACK_IDX_STRAT_B1 %u\n"
            "#define CONV_UNPACK_IDX_STRAT_B2 %u\n"
            "#define CONV_UNPACK_IDX_STRAT_B3 %u\n"
            "#define CONV_UNPACK_IDX_STRAT_B4 %u\n"
            "#define CONV_UNPACK_IDX_STRAT_B5 %u\n",
            b_alpha, b_alpha, b_fuse, b_beta21, b_pre21, gamma21, b_beta43, b_pre43, gamma43, use_cobravo, (unsigned)conv_sc.gb_strat[0],
            (unsigned)conv_sc.gb_strat[1], (unsigned)conv_sc.gb_strat[2], (unsigned)conv_sc.gb_strat[3], (unsigned)conv_sc.gb_strat[4],
            (unsigned)conv_sc.gb_strat[5], (unsigned)conv_sc.bls_single_strat[0], (unsigned)conv_sc.bls_single_strat[1], (unsigned)conv_sc.bls_single_strat[2],
            (unsigned)conv_sc.bls_single_strat[3], (unsigned)conv_sc.bls_single_strat[4], (unsigned)conv_sc.bls_single_strat[5],
            (unsigned)conv_sc.bls_multi_strat[0], (unsigned)conv_sc.bls_multi_strat[1], (unsigned)conv_sc.bls_multi_strat[2],
            (unsigned)conv_sc.bls_multi_strat[3], (unsigned)conv_sc.bls_multi_strat[4], (unsigned)conv_sc.bls_multi_strat[5],
            (unsigned)conv_sc.unpack_val_strat[0], (unsigned)conv_sc.unpack_val_strat[1], (unsigned)conv_sc.unpack_val_strat[2],
            (unsigned)conv_sc.unpack_val_strat[3], (unsigned)conv_sc.unpack_val_strat[4], (unsigned)conv_sc.unpack_val_strat[5],
            (unsigned)conv_sc.unpack_idx_strat[0], (unsigned)conv_sc.unpack_idx_strat[1], (unsigned)conv_sc.unpack_idx_strat[2],
            (unsigned)conv_sc.unpack_idx_strat[3], (unsigned)conv_sc.unpack_idx_strat[4], (unsigned)conv_sc.unpack_idx_strat[5]);
    fclose(f);
    return 0;
}
