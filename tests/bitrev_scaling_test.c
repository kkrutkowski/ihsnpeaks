/*
 * Breadth-first COBRAVO bit-reversal, fused DIF FFT, w=9 ppoly,
 * deferred deconvolution, and paired (w, yw) regression/scaling test.
 *
 * Compile once with -DF_BITREV_COBRAVO=0 and once with =1 (via tests/verify_bitrev.sh).
 * Both binaries must print identical permutation and NuFFT hashes across every ISA.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef NUFFT1_SCALING_BOOTSTRAP
#    define NUFFT1_SCALING_BOOTSTRAP 1
#endif
#include "../src/nufft/nufft1.c"

static double now_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1.0e-9 * (double)ts.tv_nsec;
}

static float *alloc_float(size_t n) {
    size_t bytes = ((n * sizeof(float) + 63U) / 64U) * 64U;
    if (bytes < 64U) bytes = 64U;
    float *p = (float *)aligned_alloc(64, bytes);
    if (p) memset(p, 0, bytes);
    return p;
}

static VECF *alloc_bvec(size_t n) {
    size_t bytes = ((n * sizeof(VECF) + 63U) / 64U) * 64U;
    if (bytes < 64U) bytes = 64U;
    VECF *p = (VECF *)aligned_alloc(64, bytes);
    if (p) memset(p, 0, bytes);
    return p;
}

static int check_order_breadth(uint32_t order) {
    size_t n = (size_t)1U << order;
    VECF *ref_r = alloc_bvec(n), *ref_i = alloc_bvec(n);
    VECF *got_r = alloc_bvec(n), *got_i = alloc_bvec(n);
    VECF *a_r = alloc_bvec(2U * (size_t)BCOBRA_BLOCK_ELEMS);
    VECF *a_i = alloc_bvec(2U * (size_t)BCOBRA_BLOCK_ELEMS);
    if (!ref_r || !ref_i || !got_r || !got_i || !a_r || !a_i) return 1;

    for (size_t k = 0; k < n; ++k) {
        VECF vr = {}, vi = {};
        for (int l = 0; l < VECF_LEN; ++l) {
            vr[l] = (float)k + 0.1f * (float)(l + 1);
            vi[l] = -(float)k - 0.05f * (float)(l + 1);
        }
        ref_r[k] = got_r[k] = vr;
        ref_i[k] = got_i[k] = vi;
    }
    table_shuffle_breadth(ref_r, ref_i, order);

    int cobravo_ok = 1;
    if (order >= (uint32_t)F_B_BITREV_MIN_LOG) {
        bcobra_init();
        cobravo_shuffle_breadth(got_r, got_i, order, a_r, a_i, a_r + BCOBRA_BLOCK_ELEMS, a_i + BCOBRA_BLOCK_ELEMS);
        cobravo_ok = (memcmp(ref_r, got_r, n * sizeof(VECF)) == 0 && memcmp(ref_i, got_i, n * sizeof(VECF)) == 0);
    }

    for (size_t k = 0; k < n; ++k) {
        VECF vr = {}, vi = {};
        for (int l = 0; l < VECF_LEN; ++l) {
            vr[l] = (float)k + 0.1f * (float)(l + 1);
            vi[l] = -(float)k - 0.05f * (float)(l + 1);
        }
        got_r[k] = vr;
        got_i[k] = vi;
    }
    bit_reverse_permutation_breadth_impl(got_r, got_i, (uint32_t)n, a_r, a_i, F_BITREV_COBRAVO);
    int selected_ok = (memcmp(ref_r, got_r, n * sizeof(VECF)) == 0 && memcmp(ref_i, got_i, n * sizeof(VECF)) == 0);

    printf("CHECK order=%u N=%zu cobravo=%s selected=%s\n", order, n, order >= (uint32_t)F_B_BITREV_MIN_LOG ? (cobravo_ok ? "OK" : "FAIL") : "n/a",
           selected_ok ? "OK" : "FAIL");
    free(ref_r);
    free(ref_i);
    free(got_r);
    free(got_i);
    free(a_r);
    free(a_i);
    return (cobravo_ok && selected_ok) ? 0 : 1;
}

static double perm_time_breadth(int use_cobravo, uint32_t order, int reps) {
    size_t n = (size_t)1U << order;
    VECF *r = alloc_bvec(n), *i = alloc_bvec(n);
    VECF *a_r = alloc_bvec(2U * (size_t)BCOBRA_BLOCK_ELEMS);
    VECF *a_i = alloc_bvec(2U * (size_t)BCOBRA_BLOCK_ELEMS);
    if (!r || !i || !a_r || !a_i) return NAN;
    for (size_t k = 0; k < n; ++k) {
        r[k] = BREADTH_SPLAT((float)k);
        i[k] = BREADTH_SPLAT(-(float)k);
    }
    bcobra_init();
    for (int w = 0; w < 3; ++w) {
        bit_reverse_permutation_breadth_impl(r, i, (uint32_t)n, a_r, a_i, use_cobravo);
    }
    double best = 1e30;
    for (int rep = 0; rep < reps; ++rep) {
        double t0 = now_seconds();
        bit_reverse_permutation_breadth_impl(r, i, (uint32_t)n, a_r, a_i, use_cobravo);
        double dt = now_seconds() - t0;
        if (dt < best) best = dt;
    }
    free(r);
    free(i);
    free(a_r);
    free(a_i);
    return best;
}

static int check_bfused_fft(uint32_t order) {
    size_t n = (size_t)1U << order;
    VECF *orig_r = alloc_bvec(n), *orig_i = alloc_bvec(n);
    VECF *ref_r = alloc_bvec(n), *ref_i = alloc_bvec(n);
    VECF *got_r = alloc_bvec(n), *got_i = alloc_bvec(n);
    float *tw_ref_r = alloc_float(n), *tw_ref_i = alloc_float(n);
    float *tw_fused_r = alloc_float(n), *tw_fused_i = alloc_float(n);
    VECF *cb_r = alloc_bvec(2U * (size_t)BCOBRA_BLOCK_ELEMS);
    VECF *cb_i = alloc_bvec(2U * (size_t)BCOBRA_BLOCK_ELEMS);
    if (!orig_r || !orig_i || !ref_r || !ref_i || !got_r || !got_i || !tw_ref_r || !tw_ref_i || !tw_fused_r || !tw_fused_i || !cb_r || !cb_i)
        return 1;

    srand(900U + order);
    for (size_t k = 0; k < n; ++k) {
        VECF vr = {}, vi = {};
        for (int l = 0; l < VECF_LEN; ++l) {
            vr[l] = (float)(2.0 * (double)rand() / (double)RAND_MAX - 1.0);
            vi[l] = (float)(2.0 * (double)rand() / (double)RAND_MAX - 1.0);
        }
        orig_r[k] = ref_r[k] = vr;
        orig_i[k] = ref_i[k] = vi;
    }
    generate_fft_buffer_breadth((uint32_t)n, tw_ref_r, tw_ref_i, 1);
    sande_tukey_in_place_breadth_with_fuse(ref_r, ref_i, tw_ref_r, tw_ref_i, (uint32_t)n, 1);
    table_shuffle_breadth(ref_r, ref_i, order);

    int ok = 1;
    double worst_rel = 0.0;
    for (int fuse = 2; fuse <= 4; ++fuse) {
        memcpy(got_r, orig_r, n * sizeof(VECF));
        memcpy(got_i, orig_i, n * sizeof(VECF));
        memset(tw_fused_r, 0, n * sizeof(float));
        memset(tw_fused_i, 0, n * sizeof(float));
        generate_fft_buffer_breadth((uint32_t)n, tw_fused_r, tw_fused_i, fuse);
        sande_tukey_in_place_breadth_with_fuse(got_r, got_i, tw_fused_r, tw_fused_i, (uint32_t)n, fuse);
        bit_reverse_permutation_breadth_impl(got_r, got_i, (uint32_t)n, cb_r, cb_i, F_BITREV_COBRAVO);

        double max_rel = 0.0;
        for (size_t k = 0; k < n; ++k) {
            for (int l = 0; l < VECF_LEN; ++l) {
                double dr = fabs((double)got_r[k][l] - (double)ref_r[k][l]);
                double di = fabs((double)got_i[k][l] - (double)ref_i[k][l]);
                double mag = hypot((double)ref_r[k][l], (double)ref_i[k][l]);
                if (mag > 1e-6) {
                    double rel = hypot(dr, di) / mag;
                    if (rel > max_rel) max_rel = rel;
                }
            }
        }
        if (max_rel > worst_rel) worst_rel = max_rel;
        if (!(max_rel < 5e-4)) ok = 0;
    }

    printf("BFUSED order=%u N=%zu backend=%s max_rel=%.3e %s\n", order, n, F_BITREV_COBRAVO ? "COBRAVO" : "table", worst_rel, ok ? "OK" : "FAIL");
    free(orig_r);
    free(orig_i);
    free(ref_r);
    free(ref_i);
    free(got_r);
    free(got_i);
    free(tw_ref_r);
    free(tw_ref_i);
    free(tw_fused_r);
    free(tw_fused_i);
    free(cb_r);
    free(cb_i);
    return ok ? 0 : 1;
}

static uint64_t hash_floats(const float *r, const float *i, size_t n) {
    uint64_t h = 1469598103934665603ULL;
    for (size_t k = 0; k < n; ++k) {
        uint32_t u;
        memcpy(&u, &r[k], sizeof(u));
        h = (h ^ u) * 1099511628211ULL;
        if (i) {
            memcpy(&u, &i[k], sizeof(u));
            h = (h ^ u) * 1099511628211ULL;
        }
    }
    return h;
}

static int pipeline_case(int N, int M, nufft1_mode mode) {
    nufft1_external_sizes sizes = nufft1_external_sizes_for_plan(N, mode);
    float *tw_r = alloc_float(sizes.twiddle_len), *tw_i = alloc_float(sizes.twiddle_len);
    float *fft_r = alloc_float(sizes.fft_len), *fft_i = alloc_float(sizes.fft_len);
    float *fft_r2 = alloc_float(sizes.fft_len), *fft_i2 = alloc_float(sizes.fft_len);
    float *cob_r = alloc_float(sizes.cobra_len), *cob_i = alloc_float(sizes.cobra_len);
    nufft1_plan *plan = nufft1_initialize_shared(M, N, 2, mode, tw_r, tw_i);
    nufft1_workspace *ws = nufft1_create_workspace(plan, fft_r, fft_i, cob_r, cob_i);
    if (!plan || !ws || !tw_r || !tw_i || !fft_r || !fft_i || !fft_r2 || !fft_i2 || !cob_r || !cob_i) return 1;
    nufft1_workspace_set_pair_buffers(ws, fft_r2, fft_i2);

    double *x = (double *)malloc((size_t)M * sizeof(double));
    float *v1 = (float *)malloc((size_t)M * sizeof(float));
    float *v2 = (float *)malloc((size_t)M * sizeof(float));
    srand(1);
    for (int k = 0; k < M; ++k) {
        x[k] = 50.0 * ((double)rand() / (double)RAND_MAX - 0.5);
        v1[k] = (float)(2.0 * (double)rand() / (double)RAND_MAX - 1.0);
        v2[k] = (float)(2.0 * (double)rand() / (double)RAND_MAX - 1.0);
    }
    const double df = 0.013;
    const double f0 = 0.17;
    nufft1_precompute(ws, x, M, df);

    const int nout = nufft1_output_len(plan);
    const size_t b_elems = (size_t)nout * (size_t)VECF_LEN;
    float *nat_r = alloc_float(b_elems), *nat_i = alloc_float(b_elems);
    float *slt_r = alloc_float(b_elems), *slt_i = alloc_float(b_elems);
    float *raw_r = alloc_float(b_elems), *raw_i = alloc_float(b_elems);
    float *p1_r = alloc_float(b_elems), *p1_i = alloc_float(b_elems);
    float *p2_r = alloc_float(b_elems), *p2_i = alloc_float(b_elems);
    float *s2_r = alloc_float(b_elems), *s2_i = alloc_float(b_elems);
    float *grid_nat_r = alloc_float(b_elems), *grid_slt_r = alloc_float(b_elems), *grid_raw_r = alloc_float(b_elems);

    nufft1_execute_breadth(ws, x, v1, f0, nout, 0, 2, NUFFT1_OUT_NATURAL, nat_r, nat_i);
    nufft1_execute_breadth(ws, x, v2, f0, nout, 0, 2, NUFFT1_OUT_SLOTS_RAW, s2_r, s2_i);
    double best = 1e30;
    for (int rep = 0; rep < 8; ++rep) {
        double t0 = now_seconds();
        nufft1_execute_breadth(ws, x, v1, f0, nout, 0, 2, NUFFT1_OUT_SLOTS_RAW, raw_r, raw_i);
        double dt = now_seconds() - t0;
        if (dt < best) best = dt;
    }
    printf("HASH N=%d mode=%d Nfft=%d M=%d hash=%016llx exec_us=%.2f\n", N, (int)mode, nufft1_plan_len(plan) * 2, M,
           (unsigned long long)hash_floats(nat_r, nat_i, b_elems), best * 1e6);

    /* 1. Verify natural breadth output against brute-force DFT on selected frequencies. */
    double dft_err = 0.0, dft_mag = 0.0;
    for (int lane = 0; lane < VECF_LEN; lane += (VECF_LEN > 2 ? VECF_LEN - 1 : 1)) {
        for (int k = 0; k < nout; k += (nout > 16 ? nout / 11 : 1)) {
            double f = 2.0 * (f0 + (double)(lane * nout + k) * df);
            double sr = 0.0, si = 0.0;
            for (int m = 0; m < M; ++m) {
                double ang = 2.0 * M_PI * x[m] * f;
                sr += (double)v1[m] * cos(ang);
                si += (double)v1[m] * sin(ang);
            }
            double gr = (double)nat_r[(size_t)k * (size_t)VECF_LEN + (size_t)lane];
            double gi = (double)nat_i[(size_t)k * (size_t)VECF_LEN + (size_t)lane];
            double e = hypot(gr - sr, gi - si);
            if (e > dft_err) dft_err = e;
            double mg = hypot(sr, si);
            if (mg > dft_mag) dft_mag = mg;
        }
    }
    int dft_ok = (dft_mag > 0.0) && (dft_err / dft_mag < 1e-4);
    printf("CHECK dft N=%d mode=%d rel=%.3e %s\n", N, (int)mode, dft_err / (dft_mag > 0 ? dft_mag : 1.0), dft_ok ? "OK" : "FAIL");

    /* 2. Verify deferred slots + deferred deconvolution == natural order. */
    int slots_ok = 1;
    if (nufft1_workspace_slots_ok(ws)) {
        nufft1_execute_breadth(ws, x, v1, f0, nout, 0, 2, NUFFT1_OUT_SLOTS, slt_r, slt_i);
        const int active = VECF_LEN;
        const int rem = active * nout - 17; /* include partial tail lane check */
        nufft1_finish_slots_breadth(ws, slt_r, grid_slt_r, nout, active, rem);
        nufft1_finish_slots_breadth(ws, raw_r, grid_raw_r, nout, active, rem);

        const float *deconv = nufft1_deconv(plan);
        for (int v = 0; v < active; ++v) {
            int limit = nout;
            if (v * nout + limit > rem) limit = rem - v * nout;
            for (int k = 0; k < limit; ++k) {
                float expected = nat_r[(size_t)k * (size_t)VECF_LEN + (size_t)v];
                float got_slt = grid_slt_r[(size_t)v * (size_t)nout + (size_t)k];
                float got_raw = grid_raw_r[(size_t)v * (size_t)nout + (size_t)k] * deconv[k];
                if (fabsf(got_slt - expected) > 1e-6f * (1.0f + fabsf(expected)) ||
                    fabsf(got_raw - expected) > 2e-6f * (1.0f + fabsf(expected))) {
                    slots_ok = 0;
                }
            }
        }
        printf("CHECK deferred N=%d mode=%d %s\n", N, (int)mode, slots_ok ? "OK" : "FAIL");
    }

    /* 3. Verify paired execution produces bit-identical output to two single executions. */
    nufft1_execute_breadth_pair(ws, x, v1, v2, f0, nout, 0, 2, NUFFT1_OUT_SLOTS_RAW, p1_r, p1_i, p2_r, p2_i);
    int pair_ok = (memcmp(p1_r, raw_r, b_elems * sizeof(float)) == 0 && memcmp(p1_i, raw_i, b_elems * sizeof(float)) == 0 &&
                   memcmp(p2_r, s2_r, b_elems * sizeof(float)) == 0 && memcmp(p2_i, s2_i, b_elems * sizeof(float)) == 0);
    printf("CHECK pair N=%d mode=%d %s\n", N, (int)mode, pair_ok ? "OK" : "FAIL");

    free(x);
    free(v1);
    free(v2);
    free(nat_r);
    free(nat_i);
    free(slt_r);
    free(slt_i);
    free(raw_r);
    free(raw_i);
    free(p1_r);
    free(p1_i);
    free(p2_r);
    free(p2_i);
    free(s2_r);
    free(s2_i);
    free(grid_nat_r);
    free(grid_slt_r);
    free(grid_raw_r);
    nufft1_free_workspace(ws);
    nufft1_free_plan(plan);
    free(tw_r);
    free(tw_i);
    free(fft_r);
    free(fft_i);
    free(fft_r2);
    free(fft_i2);
    free(cob_r);
    free(cob_i);
    return (dft_ok && slots_ok && pair_ok) ? 0 : 1;
}

int main(void) {
    printf("F_BITREV_COBRAVO=%d VEC_LEN=%d B_MIN_LOG=%d\n", F_BITREV_COBRAVO, VECF_LEN, F_B_BITREV_MIN_LOG);
    int failed = 0;
    for (uint32_t order = 6; order <= 15; ++order) failed |= check_order_breadth(order);
    for (uint32_t order = 5; order <= 14; ++order) failed |= check_bfused_fft(order);

    double t14_t = perm_time_breadth(0, 14, 25);
    double t14_c = perm_time_breadth(1, 14, 25);
    printf("PERM_BREADTH N=16384 table_us=%.3f cobravo_us=%.3f speedup=%.2f\n", t14_t * 1e6, t14_c * 1e6, t14_t / t14_c);

    failed |= pipeline_case(64, 128, NUFFT1_PSWF43);
    failed |= pipeline_case(256, 256, NUFFT1_PSWF43);
    failed |= pipeline_case(256, 256, NUFFT1_PSWF21);
    failed |= pipeline_case(1024, 256, NUFFT1_PSWF43);
    failed |= pipeline_case(4096, 256, NUFFT1_PSWF43);
    failed |= pipeline_case(4096, 256, NUFFT1_PSWF21);
    return failed ? 1 : 0;
}
