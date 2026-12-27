#ifndef _GNU_SOURCE
#    define _GNU_SOURCE
#endif
#define DEFAULT_MEASUREMENT_SIZE 24
#define IHSNPEAKS_VERSION "v1.2.0-preview"

#include <assert.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <klib/kthread.h>
#include "../src/process.h"

static int g_failures = 0;

#define CHECK(cond, msg, ...)                                                              \
    do {                                                                                   \
        if (!(cond)) {                                                                     \
            fprintf(stderr, "FAIL [%s:%d]: " msg "\n", __FILE__, __LINE__, ##__VA_ARGS__); \
            ++g_failures;                                                                  \
        }                                                                                  \
    } while (0)

typedef struct {
    int counter;
} pool_stress_t;

static void pool_stress_worker(void *data, long i, int tid) {
    (void)i;
    (void)tid;
    pool_stress_t *s = (pool_stress_t *)data;
    __atomic_fetch_add(&s->counter, 1, __ATOMIC_RELAXED);
}

static void test_kthread_lifecycle(void) {
    for (int iter = 0; iter < 100; ++iter) {
        kt_forpool_t *pool = (kt_forpool_t *)kt_forpool_init(4, false);
        CHECK(pool != NULL, "kt_forpool_init returned NULL on iter %d", iter);
        if (!pool) return;
        pool_stress_t s = {.counter = 0};
        kt_forpool(pool, pool_stress_worker, &s, 17);
        CHECK(s.counter == 17, "expected 17 tasks executed, got %d", s.counter);
        kt_forpool_destroy(pool);
    }
    kt_forpool_destroy(NULL);
}

static void test_phase_key_10(void) {
    CHECK(phase_key_10(0.0) == 0U, "phase 0.0");
    CHECK(phase_key_10(0.5) == 512U, "phase 0.5");
    CHECK(phase_key_10(-0.25) == 768U, "phase -0.25 -> 768, got %u", phase_key_10(-0.25));
    CHECK(phase_key_10(1000000.5) == 512U, "phase 1e6+0.5 -> 512, got %u", phase_key_10(1000000.5));
    CHECK(phase_key_10(-1000000.25) == 768U, "phase -1e6-0.25 -> 768, got %u", phase_key_10(-1000000.25));
    CHECK(phase_key_10(1e9 + 0.125) == 128U, "phase 1e9+0.125 -> 128, got %u", phase_key_10(1e9 + 0.125));
}

static void test_gbls_prewhiten_large_n(void) {
    const uint32_t n = 70000U;
    const size_t gb_elems = gb_scratch_elems(n);
    const size_t rh_cap = rhsort_scratch_capacity(n);
    buffer_t buf = {0};
    buf.n = n;
    buf.len = n;
    buf.gbBufElems = gb_elems;
    buf.rhAuxCap = rh_cap;
    buf.x = (double *)aligned_alloc(64, ((size_t)n * sizeof(double) + 63U) & ~(size_t)63U);
    buf.y = (float *)aligned_alloc(64, ((size_t)n * sizeof(float) + 63U) & ~(size_t)63U);
    buf.rhAux = (uint64_t *)aligned_alloc(64, ((rh_cap * sizeof(uint64_t)) + 63U) & ~(size_t)63U);
    buf.buf = (void **)calloc(GB_SCRATCH_BUF_COUNT, sizeof(void *));
    assert(buf.x && buf.y && buf.rhAux && buf.buf);
    for (int i = 0; i < GB_SCRATCH_BUF_COUNT; ++i) {
        buf.buf[i] = aligned_alloc(64, ((gb_elems * sizeof(uint64_t)) + 63U) & ~(size_t)63U);
        assert(buf.buf[i]);
    }

    const double freq = 1.37;
    for (uint32_t i = 0; i < n; ++i) {
        buf.x[i] = (double)i * 0.001;
        buf.y[i] = (float)sin(2.0 * M_PI * freq * buf.x[i]);
    }

    float amp = 0.0f, ll = 0.0f;
    float r2 = get_r2(&buf, freq, &amp, true, 0.05f, 4.0, NORM_L2, SORT_MODE_AUTO, &ll);
    CHECK(r2 > 0.95f, "expected R2 > 0.95 for pure sine, got %.4f", r2);

    double rms_lo = 0.0, rms_hi = 0.0;
    uint32_t cnt_hi = n - 65536U;
    for (uint32_t i = 0; i < cnt_hi; ++i) rms_lo += (double)buf.y[i] * (double)buf.y[i];
    for (uint32_t i = 65536U; i < n; ++i) rms_hi += (double)buf.y[i] * (double)buf.y[i];
    rms_lo = sqrt(rms_lo / (double)cnt_hi);
    rms_hi = sqrt(rms_hi / (double)cnt_hi);
    CHECK(rms_lo < 0.05, "early indices double-subtracted? rms_lo=%.4f", rms_lo);
    CHECK(rms_hi < 0.05, "indices >= 65536 not prewhitened! rms_hi=%.4f", rms_hi);

    for (int i = 0; i < GB_SCRATCH_BUF_COUNT; ++i) free(buf.buf[i]);
    free(buf.buf);
    free(buf.rhAux);
    free(buf.x);
    free(buf.y);
}

static void test_gbls_l1_and_bls_large_n(void) {
    const uint32_t n = 70000U;
    const size_t gb_elems = gb_scratch_elems(n);
    const size_t rh_cap = rhsort_scratch_capacity(n);
    buffer_t buf = {0};
    buf.n = n;
    buf.len = n;
    buf.gbBufElems = gb_elems;
    buf.rhAuxCap = rh_cap;
    buf.x = (double *)aligned_alloc(64, ((size_t)n * sizeof(double) + 63U) & ~(size_t)63U);
    buf.y = (float *)aligned_alloc(64, ((size_t)n * sizeof(float) + 63U) & ~(size_t)63U);
    buf.rhAux = (uint64_t *)aligned_alloc(64, ((rh_cap * sizeof(uint64_t)) + 63U) & ~(size_t)63U);
    buf.buf = (void **)calloc(GB_SCRATCH_BUF_COUNT, sizeof(void *));
    assert(buf.x && buf.y && buf.rhAux && buf.buf);
    for (int i = 0; i < GB_SCRATCH_BUF_COUNT; ++i) {
        buf.buf[i] = aligned_alloc(64, ((gb_elems * sizeof(uint64_t)) + 63U) & ~(size_t)63U);
        assert(buf.buf[i]);
    }

    /* 1. GBLS L1 prewhitening with 16-bit rhsort at N = 70000 (> 2^16) */
    const double freq = 1.37;
    for (uint32_t i = 0; i < n; ++i) {
        buf.x[i] = (double)i * 0.001;
        buf.y[i] = (float)sin(2.0 * M_PI * freq * buf.x[i]);
    }
    float amp = 0.0f, ll = 0.0f;
    float r1 = get_r2(&buf, freq, &amp, true, 0.05f, 4.0, NORM_L1, SORT_MODE_RHSORT_16, &ll);
    CHECK(r1 > 0.90f, "expected GBLS L1 R1 > 0.90 at N=70000, got %.4f", r1);
    double rms_lo = 0.0, rms_hi = 0.0;
    uint32_t cnt_hi = n - 65536U;
    for (uint32_t i = 0; i < cnt_hi; ++i) rms_lo += (double)buf.y[i] * (double)buf.y[i];
    for (uint32_t i = 65536U; i < n; ++i) rms_hi += (double)buf.y[i] * (double)buf.y[i];
    rms_lo = sqrt(rms_lo / (double)cnt_hi);
    rms_hi = sqrt(rms_hi / (double)cnt_hi);
    CHECK(rms_lo < 0.05, "GBLS L1 N=70000 early indices corrupted? rms_lo=%.4f", rms_lo);
    CHECK(rms_hi < 0.05, "GBLS L1 N=70000 indices >= 65536 not prewhitened! rms_hi=%.4f", rms_hi);

    /* 2. BLS evaluation + prewhitening at N = 70000 (> 2^16) with 16-bit rhsort */
    const double bls_freq = 0.73;
    for (uint32_t i = 0; i < n; ++i) {
        buf.x[i] = (double)i * 0.001;
        double ph = (buf.x[i] * bls_freq) - floor(buf.x[i] * bls_freq);
        buf.y[i] = (ph >= 0.40 && ph < 0.45) ? -2.0f : 0.1f;
    }
    parameters params = {0};
    params.blsMinRelWidth = 0.025;
    params.blsMaxRelWidth = 0.10;
    params.blsWidthCount = 5; /* grid includes exact 0.05 width */
    params.sortMode = SORT_MODE_RHSORT_16;
    eval_result_t res = get_bls_result(&buf, &params, bls_freq, true);
    CHECK(res.valid && res.stat > 0.99f, "expected BLS R2 > 0.99 at N=70000, got valid=%d stat=%.4f", (int)res.valid, res.stat);

    rms_lo = 0.0;
    rms_hi = 0.0;
    for (uint32_t i = 0; i < cnt_hi; ++i) rms_lo += (double)buf.y[i] * (double)buf.y[i];
    for (uint32_t i = 65536U; i < n; ++i) rms_hi += (double)buf.y[i] * (double)buf.y[i];
    rms_lo = sqrt(rms_lo / (double)cnt_hi);
    rms_hi = sqrt(rms_hi / (double)cnt_hi);
    CHECK(rms_lo < 0.05, "BLS N=70000 early indices corrupted? rms_lo=%.4f", rms_lo);
    CHECK(rms_hi < 0.05, "BLS N=70000 indices >= 65536 not prewhitened! rms_hi=%.4f", rms_hi);

    for (int i = 0; i < GB_SCRATCH_BUF_COUNT; ++i) free(buf.buf[i]);
    free(buf.buf);
    free(buf.rhAux);
    free(buf.x);
    free(buf.y);
}

static void test_custom_ftoa_dtoa(void) {
    char buf[64];
    memset(buf, 'X', sizeof(buf));
    unsigned int len = custom_ftoa(0.0f, 0, buf);
    CHECK(len == 1U && strcmp(buf, "0") == 0, "custom_ftoa(0, 0) -> '%s' (len=%u)", buf, len);

    memset(buf, 'X', sizeof(buf));
    len = custom_ftoa(0.0f, 3, buf);
    CHECK(len == 5U && strcmp(buf, "0.000") == 0, "custom_ftoa(0, 3) -> '%s' (len=%u)", buf, len);

    memset(buf, 'X', sizeof(buf));
    len = custom_ftoa(-12.34f, 2, buf);
    CHECK(buf[0] == '-' && len > 0U, "custom_ftoa(-12.34, 2) -> '%s'", buf);

    memset(buf, 'X', sizeof(buf));
    len = custom_ftoa(NAN, 2, buf);
    CHECK(strcmp(buf, "nan") == 0 && len == 3U, "custom_ftoa(NAN, 2) -> '%s'", buf);

    memset(buf, 'X', sizeof(buf));
    len = custom_dtoa(0.0, 3, buf);
    CHECK(len == 5U && strcmp(buf, "0.000") == 0, "custom_dtoa(0, 3) -> '%s' (len=%u)", buf, len);

    memset(buf, 'X', sizeof(buf));
    len = custom_dtoa(-1.5, 2, buf);
    CHECK(buf[0] == '-' && len > 0U, "custom_dtoa(-1.5, 2) -> '%s'", buf);
}

static void test_levinson_double_sign_flip(void) {
    /* Construct n=3 Toeplitz R = [1, 2, 10] where k=1 has |gamma1|=2 > 1 (E1=-3)
     * and k=2 has |gamma2|=|-(10 + 2*(-2))/(-3)| = 2 > 1, flipping cond_den twice! */
    float Rr[3] = {1.0f, 2.0f, 10.0f};
    float Ri[3] = {0.0f, 0.0f, 0.0f};
    float Yr[3] = {1.0f, 1.0f, 1.0f};
    float Yi[3] = {0.0f, 0.0f, 0.0f};
    float Xr[3] = {0}, Xi[3] = {0}, Ar[3] = {0}, Ai[3] = {0};

    float cond_s = aov_solve_levinson_scalar(3, Rr, Ri, Yr, Yi, Xr, Xi, Ar, Ai);
    CHECK(aov_condition_is_singular(cond_s), "scalar Levinson missed double-sign-flip singularity (cond=%.3f)", cond_s);

    VEC vRr[3], vRi[3], vYr[3], vYi[3], vXr[3], vXi[3], vAr[3], vAi[3];
    for (int k = 0; k < 3; ++k) {
        vRr[k] = SET_VEC(Rr[k]);
        vRi[k] = SET_VEC(Ri[k]);
        vYr[k] = SET_VEC(Yr[k]);
        vYi[k] = SET_VEC(Yi[k]);
    }
    VEC cond_v = aov_solve_levinson_vec(3, vRr, vRi, vYr, vYi, vXr, vXi, vAr, vAi);
    for (int lane = 0; lane < VEC_LEN; ++lane) {
        CHECK(aov_condition_is_singular(cond_v.values[lane]), "vec Levinson lane %d missed double-sign-flip singularity (cond=%.3f)", lane,
              cond_v.values[lane]);
    }
}

static void test_fits_column_classification(void) {
    const char *cols[] = {"TIME", "SAP_FLUX", "SAP_FLUX_ERR", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR"};
    int ct = -1, cf = -1, cfe = -1;
    for (int i = 0; i < 5; ++i) fits_classify_column(cols[i], i, &ct, &cf, &cfe);
    CHECK(ct == 0 && cf == 3 && cfe == 4, "FITS cols expected (0,3,4), got (%d,%d,%d)", ct, cf, cfe);

    const char *cols2[] = {"TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR"};
    ct = cf = cfe = -1;
    for (int i = 0; i < 3; ++i) fits_classify_column(cols2[i], i, &ct, &cf, &cfe);
    CHECK(ct == 0 && cf == 1 && cfe == 2, "FITS cols2 expected (0,1,2), got (%d,%d,%d)", ct, cf, cfe);
}

static void test_correct_ihs_threshold_edge_cases(void) {
    CHECK(correct_ihs_threshold(0.0, 3) == 0.0, "threshold 0");
    CHECK(correct_ihs_threshold(-5.0, 3) == 0.0, "threshold -5");
    CHECK(correct_ihs_threshold(INFINITY, 3) == 0.0, "threshold INF");
    CHECK(correct_ihs_threshold(NAN, 3) == 0.0, "threshold NAN");
    double normal = correct_ihs_threshold(10.0 * M_LN10, 3);
    CHECK(isfinite(normal) && normal > 0.0, "threshold 10 dB -> %.4f", normal);
}

int main(void) {
    test_kthread_lifecycle();
    test_phase_key_10();
    test_gbls_prewhiten_large_n();
    test_gbls_l1_and_bls_large_n();
    test_custom_ftoa_dtoa();
    test_levinson_double_sign_flip();
    test_fits_column_classification();
    test_correct_ihs_threshold_edge_cases();

    if (g_failures > 0) {
        fprintf(stderr, "safety_test: %d FAILURE(S)\n", g_failures);
        return 1;
    }
    printf("safety_test: PASS\n");
    return 0;
}
