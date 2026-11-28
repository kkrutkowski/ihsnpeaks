/*
 * Unit tests for weighted time-variance baseline (1 / (sqrt(3) * sigma_t))
 * across IHS (|wy|), AoV/BLS (w), and Gaussian Blur (unweighted) conventions.
 */
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "utils/common.h"
#include "utils/readout.h"

static int failures;

static void check_close(const char *label, double got, double want, double tol) {
    double diff = fabs(got - want);
    if (!isfinite(got) || !(diff <= tol)) {
        fprintf(stderr, "FAIL %s: got %.12g want %.12g (|diff|=%.3g > %.3g)\n", label, got, want, diff, tol);
        ++failures;
    }
}

static void check_true(const char *label, bool cond) {
    if (!cond) {
        fprintf(stderr, "FAIL %s\n", label);
        ++failures;
    }
}

static buffer_t make_test_buffer(uint32_t n) {
    buffer_t b = {0};
    b.len = n;
    b.n = n;
    b.x = (double *)calloc(n, sizeof(double));
    b.y = (float *)calloc(n, sizeof(float));
    b.dy = (float *)calloc(n, sizeof(float));
    b.wy = (float *)calloc(n, sizeof(float));
    return b;
}

static void free_test_buffer(buffer_t *b) {
    free(b->x);
    free(b->y);
    free(b->dy);
    free(b->wy);
}

static double expected_eff_span(const double *x, const double *p, uint32_t n) {
    double wsum = 0.0, wxsum = 0.0;
    for (uint32_t i = 0; i < n; ++i) {
        wsum += p[i];
        wxsum += p[i] * x[i];
    }
    double mean = wxsum / wsum;
    double m2 = 0.0;
    for (uint32_t i = 0; i < n; ++i) {
        double dt = x[i] - mean;
        m2 += p[i] * dt * dt;
    }
    return sqrt(12.0 * (m2 / wsum));
}

static void test_uniform_asymptotic_equivalence(void) {
    const uint32_t n = 2000;
    buffer_t b = make_test_buffer(n);
    const double dt = 0.05;
    for (uint32_t i = 0; i < n; ++i) {
        b.x[i] = 100.0 + (double)i * dt;
        b.y[i] = (float)sin(2.0 * M_PI * 1.37 * b.x[i]);
        b.dy[i] = 0.05f;
    }
    preprocess_buffer(&b, 1.0e-5, 0, NORM_L2);

    double delta_t = b.x[n - 1] - b.x[0];
    double exact_discrete = delta_t * sqrt((double)(n + 1U) / (double)(n - 1U));
    check_close("uniform effSpanUnweighted", b.effSpanUnweighted, exact_discrete, 1.0e-9);
    check_close("uniform effSpanAov matches unweighted", b.effSpanAov, b.effSpanUnweighted, 1.0e-9);
    /* Asymptotic equivalence: |effSpan / Delta_T - 1| = O(1/N) and oscillating |y| stays close to 1. */
    check_close("uniform effSpanUnweighted / Delta_T ~ 1", b.effSpanUnweighted / delta_t, 1.0, 1.0e-3);
    check_close("uniform effSpanIhs / Delta_T ~ 1", b.effSpanIhs / delta_t, 1.0, 2.0e-2);
    free_test_buffer(&b);
}

static void test_three_weight_conventions_and_selector(void) {
    const uint32_t n = 6;
    buffer_t b = make_test_buffer(n);
    const double times[6] = {0.0, 1.0, 2.0, 3.0, 4.0, 100.0};
    const float vals[6] = {1.0f, -2.0f, 3.0f, -4.0f, 5.0f, 0.2f};
    const float errs[6] = {0.1f, 0.1f, 0.2f, 0.2f, 0.5f, 50.0f};
    for (uint32_t i = 0; i < n; ++i) {
        b.x[i] = times[i];
        b.y[i] = vals[i];
        b.dy[i] = errs[i];
    }

    const double eps = 1.0e-5;
    preprocess_buffer(&b, eps, 0, NORM_L2);

    double w_unif[6], w_aov[6], w_ihs[6];
    for (uint32_t i = 0; i < n; ++i) {
        w_unif[i] = 1.0;
        w_aov[i] = 1.0 / ((double)b.dy[i] * (double)b.dy[i] + eps);
        w_ihs[i] = fabs((double)b.wy[i]);
    }
    double want_unif = expected_eff_span(b.x, w_unif, n);
    double want_aov = expected_eff_span(b.x, w_aov, n);
    double want_ihs = expected_eff_span(b.x, w_ihs, n);

    check_close("effSpanUnweighted exact", b.effSpanUnweighted, want_unif, 1.0e-9);
    check_close("effSpanAov exact", b.effSpanAov, want_aov, 1.0e-9);
    check_close("effSpanIhs exact", b.effSpanIhs, want_ihs, 1.0e-9);
    check_true("unweighted differs strongly from aov", fabs(b.effSpanUnweighted - b.effSpanAov) > 20.0);
    check_true("aov differs from ihs", fabs(b.effSpanAov - b.effSpanIhs) > 0.1);

    parameters p = {0};
    p.mode = 0;
    check_close("selector IHS", buffer_baseline_span(&b, &p, false), b.effSpanIhs, 1.0e-12);
    check_close("selector AoV", buffer_baseline_span(&b, &p, true), b.effSpanAov, 1.0e-12);

    p.mode = 5;
    p.gbEvalMode = GB_EVAL_GBLS;
    check_close("selector GBLS -> unweighted", buffer_baseline_span(&b, &p, false), b.effSpanUnweighted, 1.0e-12);
    p.gbEvalMode = GB_EVAL_GBAW;
    check_close("selector GBAW -> unweighted", buffer_baseline_span(&b, &p, true), b.effSpanUnweighted, 1.0e-12);
    p.gbEvalMode = GB_EVAL_BLS;
    check_close("selector BLS -> AoV w", buffer_baseline_span(&b, &p, false), b.effSpanAov, 1.0e-12);

    free_test_buffer(&b);
}

static void test_bimodal_and_constant_fallback(void) {
    /* Pure bimodal distribution on [0, 100]: sigma_t = 50 -> effSpan = 100 * sqrt(3). */
    const uint32_t n = 100;
    buffer_t b = make_test_buffer(n);
    for (uint32_t i = 0; i < n; ++i) {
        b.x[i] = (i < n / 2U) ? 0.0 : 100.0;
        b.y[i] = 5.0f; /* Constant light curve -> residual wy == 0 -> must fall back to AoV. */
        b.dy[i] = 0.1f;
    }
    preprocess_buffer(&b, 1.0e-5, 0, NORM_L2);

    double want = 100.0 * sqrt(3.0);
    check_close("bimodal unweighted = sqrt(3)*Delta_T", b.effSpanUnweighted, want, 1.0e-9);
    check_close("bimodal aov = sqrt(3)*Delta_T", b.effSpanAov, want, 1.0e-9);
    check_close("constant y ihs falls back cleanly to aov", b.effSpanIhs, b.effSpanAov, 1.0e-9);

    parameters p = {0};
    p.fmin = 0.0f;
    check_close("default fmin = 1/(sqrt(3)*sigma_t)", effective_grid_fmin(&p, b.effSpanAov), 2.0 / want, 1.0e-12);

    free_test_buffer(&b);
}

int main(void) {
    test_uniform_asymptotic_equivalence();
    test_three_weight_conventions_and_selector();
    test_bimodal_and_constant_fallback();

    if (failures != 0) {
        fprintf(stderr, "baseline_test: %d failure(s)\n", failures);
        return 1;
    }
    printf("baseline_test: PASS\n");
    return 0;
}
