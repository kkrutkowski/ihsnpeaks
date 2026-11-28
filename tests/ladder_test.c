/* Regression tests for vector trig kernels (src/utils/trig.h) and
 * breadth-first paired + deferred-deconvolution AoV sweeps (src/utils/aov.h).
 *
 * Build/run via tests/verify_ladder.sh.
 */
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "utils/aov.h"

static int failures;

static void check_close(const char *label, double got, double want, double tol) {
    double diff = fabs(got - want);
    if (!(diff <= tol)) {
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

static uint64_t rng_state = UINT64_C(0x9e3779b97f4a7c15);

static double rnd_unit(void) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return (double)(rng_state >> 11) / (double)(UINT64_C(1) << 53);
}

static void test_vector_trig(void) {
    double max_sin = 0.0;
    double max_cos = 0.0;

    for (int trial = 0; trial < 4000; ++trial) {
        VEC x;
        for (int lane = 0; lane < VEC_LEN; ++lane) {
            double scale = (trial & 1) ? 1.0 : 1.0e5;
            x.values[lane] = (float)((rnd_unit() * 2.0 - 1.0) * scale);
        }
        VEC vs = sin2pif_vec(x);
        VEC vc = cos2pif_vec(x);
        for (int lane = 0; lane < VEC_LEN; ++lane) {
            double ds = fabs((double)vs.values[lane] - (double)sin2pif_tls(x.values[lane]));
            double dc = fabs((double)vc.values[lane] - (double)cos2pif_tls(x.values[lane]));
            if (ds > max_sin) max_sin = ds;
            if (dc > max_cos) max_cos = dc;
        }
    }
    printf("  vector trig vs scalar: max|dsin|=%.3e max|dcos|=%.3e\n", max_sin, max_cos);
    check_close("vector sin parity", max_sin, 0.0, 1.0e-7);
    check_close("vector cos parity", max_cos, 0.0, 1.0e-7);
}

static void test_phase_fold(void) {
    double max_fold = 0.0;
    double max_pair = 0.0;

    for (int trial = 0; trial < 4000; ++trial) {
        double phases[2 * DVEC_LEN];
        double scale = (trial & 1) ? 1.0 : 1.0e6;
        for (int lane = 0; lane < 2 * DVEC_LEN; ++lane) phases[lane] = (rnd_unit() * 2.0 - 1.0) * scale;

        DVEC lo, hi;
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            lo.values[lane] = phases[lane];
            hi.values[lane] = phases[DVEC_LEN + lane];
        }
        DVEC flo = aov_fold_phase_dvec(lo);
        DVEC fhi = aov_fold_phase_dvec(hi);
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            double want_lo = lo.values[lane] - (double)(long long)lo.values[lane];
            double want_hi = hi.values[lane] - (double)(long long)hi.values[lane];
            double d = fabs(flo.values[lane] - want_lo);
            if (d > max_fold) max_fold = d;
            d = fabs(fhi.values[lane] - want_hi);
            if (d > max_fold) max_fold = d;
        }

        VEC pair = aov_dvec_pair_to_vecf(flo, fhi);
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            double d = fabs((double)pair.values[lane] - flo.values[lane]);
            if (d > max_pair) max_pair = d;
            d = fabs((double)pair.values[DVEC_LEN + lane] - fhi.values[lane]);
            if (d > max_pair) max_pair = d;
        }
    }
    printf("  phase fold: max|state-exact|=%.3e  pair concat: max|diff|=%.3e\n", max_fold, max_pair);
    check_close("phase fold", max_fold, 0.0, 1.0e-12);
    check_close("pair concatenation", max_pair, 0.0, 1.0e-7);
}

static void test_sincos_d_vec(void) {
    double max_err = 0.0;
    const double scales[3] = {1.0, 1.0e6, 3.0e9};

    for (int trial = 0; trial < 3000; ++trial) {
        double scale = scales[trial % 3];
        DVEC lo, hi;
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            lo.values[lane] = (rnd_unit() * 2.0 - 1.0) * scale;
            hi.values[lane] = (rnd_unit() * 2.0 - 1.0) * scale;
        }
        VEC vc, vs;
        sincos2pif_d_vec(lo, hi, &vc, &vs);
        for (int lane = 0; lane < DVEC_LEN; ++lane) {
            double ph_lo = lo.values[lane] - floor(lo.values[lane]);
            double ph_hi = hi.values[lane] - floor(hi.values[lane]);
            double dc_lo = fabs((double)vc.values[lane] - cos(2.0 * M_PI * ph_lo));
            double ds_lo = fabs((double)vs.values[lane] - sin(2.0 * M_PI * ph_lo));
            double dc_hi = fabs((double)vc.values[DVEC_LEN + lane] - cos(2.0 * M_PI * ph_hi));
            double ds_hi = fabs((double)vs.values[DVEC_LEN + lane] - sin(2.0 * M_PI * ph_hi));
            if (dc_lo > max_err) max_err = dc_lo;
            if (ds_lo > max_err) max_err = ds_lo;
            if (dc_hi > max_err) max_err = dc_hi;
            if (ds_hi > max_err) max_err = ds_hi;
        }
    }
    printf("  sincos2pif_d_vec (incl. |x| > 2^31): max|err|=%.3e\n", max_err);
    check_close("sincos2pif_d_vec accuracy", max_err, 0.0, 1.0e-6);
}

static void *test_alloc(size_t bytes) {
    size_t rounded = (bytes + 63U) & ~(size_t)63U;
    if (rounded == 0U) rounded = 64U;
    void *p = aligned_alloc(64, rounded);
    if (p) memset(p, 0, rounded);
    return p;
}

static void test_breadth_aov_sweep(int degree, nufft1_mode mode, bool negative_times) {
    enum { TEST_N = 400 };
    const int grid_len = 64;
    const double fmin = 0.0113;
    const double df = 4.0e-5;
    const float eps = 1.0e-6f;
    const double x0 = negative_times ? -500.0 : 0.0;

    rng_state = UINT64_C(0x9e3779b97f4a7c15);
    double *x = test_alloc(TEST_N * sizeof(double));
    float *y = test_alloc(TEST_N * sizeof(float));
    float *dy = test_alloc(TEST_N * sizeof(float));
    for (int i = 0; i < TEST_N; ++i) {
        x[i] = x0 + 0.37 * (double)i + 3.0 * rnd_unit();
        y[i] = (float)(18.0 + 0.4 * sin(2.0 * M_PI * 0.13 * x[i]) + (rnd_unit() - 0.5));
        dy[i] = (float)(0.01 + 0.05 * rnd_unit());
    }

    nufft1_external_sizes sizes = nufft1_external_sizes_for_plan(grid_len, mode);
    parameters params = {0};
    params.nterms = degree;
    params.epsilon = eps;
    params.gridMode = mode;
    params.gridLen = (uint32_t)grid_len;
    params.outputLen = (mode == NUFFT1_PSWF43) ? (uint32_t)nufft1_pswf43_output_len_for_plan(grid_len) : (uint32_t)grid_len;
    params.nufftExternalSizes = sizes;
    params.periodogramMethod = PERIODOGRAM_AOV;
    params.statistic = STATISTIC_RAW;
    params.oversamplingFactor = 5.0f;
    params.nufftTwiddleReal = test_alloc(sizes.twiddle_len * sizeof(float));
    params.nufftTwiddleImag = test_alloc(sizes.twiddle_len * sizeof(float));
    params.nufftPlan = nufft1_initialize_shared(TEST_N, grid_len, 2 * degree, mode, params.nufftTwiddleReal, params.nufftTwiddleImag);

    buffer_t buf = {0};
    buf.len = TEST_N;
    buf.n = TEST_N;
    buf.terms = (uint32_t)degree;
    buf.activeGridLen = params.gridLen;
    buf.activeOutputLen = params.outputLen;
    buf.x = x;
    buf.y = y;
    buf.dy = dy;
    buf.blockReal = test_alloc((size_t)params.outputLen * (size_t)VEC_LEN * sizeof(float));
    buf.blockImag = test_alloc((size_t)params.outputLen * (size_t)VEC_LEN * sizeof(float));
    buf.fftReal = test_alloc(sizes.fft_len * sizeof(float));
    buf.fftImag = test_alloc(sizes.fft_len * sizeof(float));
    buf.fftReal2 = test_alloc(sizes.fft_len * sizeof(float));
    buf.fftImag2 = test_alloc(sizes.fft_len * sizeof(float));
    buf.cobraReal = test_alloc(sizes.cobra_len * sizeof(float));
    buf.cobraImag = test_alloc(sizes.cobra_len * sizeof(float));
    buf.nufftWorkspace = nufft1_create_workspace(params.nufftPlan, buf.fftReal, buf.fftImag, buf.cobraReal, buf.cobraImag);
    nufft1_workspace_set_pair_buffers(buf.nufftWorkspace, buf.fftReal2, buf.fftImag2);
    buf.aovScratchLen = aov_single_scratch_len(degree);
    buf.aovScratch = test_alloc(buf.aovScratchLen * sizeof(float));

    const uint32_t nfreq = (uint32_t)VEC_LEN * params.outputLen + 23U;
    double neff_num = 0.0, neff_den = 0.0;
    for (int i = 0; i < TEST_N; ++i) {
        double w = 1.0 / ((double)dy[i] * (double)dy[i] + (double)eps);
        neff_num += w;
        neff_den += w * w;
    }
    buf.neff = (neff_num * neff_num) / neff_den;
    buf.hasResolvedTargetConfig = true;
    buf.resolvedUseAov = true;
    buf.resolvedStatistic = STATISTIC_RAW;

    char sb[64];
    int status = execute_aov_sweep(&buf, &params, fmin, df, nfreq, 0.0f, df, false, true, false, 6, sb, NULL);
    check_true("execute_aov_sweep", status == 0);

    double max_r2_err = 0.0;
    for (uint32_t idx = 0; idx < nfreq; idx += (nfreq / 31U > 0 ? nfreq / 31U : 1U)) {
        double freq = fmin + (double)idx * df;
        float want = aov_get_stat(&buf, &params, freq);
        float got = buf.power[idx];
        if (float_is_finite_bits(want) && float_is_finite_bits(got)) {
            double d = fabs((double)got - (double)want);
            if (d > max_r2_err) max_r2_err = d;
        }
    }
    printf("  breadth AoV (d=%d, pswf%d, %s): nfreq=%u max|dR2|=%.3e\n", degree, (int)mode, negative_times ? "neg" : "pos", nfreq, max_r2_err);
    check_close("breadth AoV vs scalar reference", max_r2_err, 0.0, 2.0e-5);

    free(buf.blockReal);
    free(buf.blockImag);
    free(buf.fftReal);
    free(buf.fftImag);
    free(buf.fftReal2);
    free(buf.fftImag2);
    free(buf.cobraReal);
    free(buf.cobraImag);
    free(buf.aovScratch);
    free(buf.aovSw);
    free(buf.aovCw);
    free(buf.aovSyw);
    free(buf.aovCyw);
    free(buf.aovPower);
    free(buf.aovCondition);
    free(buf.aovPowerGrid);
    free(buf.aovConditionGrid);
    free(buf.aovWeights);
    free(buf.aovYWeights);
    free(buf.aovSolverVec);
    free(buf.power);
    nufft1_free_workspace(buf.nufftWorkspace);
    nufft1_free_plan(params.nufftPlan);
    free(params.nufftTwiddleReal);
    free(params.nufftTwiddleImag);
    free(x);
    free(y);
    free(dy);
}

int main(void) {
    printf("ladder_test: vector trig and breadth-first paired AoV\n");

    printf("[1] vector trig parity\n");
    test_vector_trig();

    printf("[2] double phase fold & sincos2pif_d_vec\n");
    test_phase_fold();
    test_sincos_d_vec();

    printf("[3] breadth AoV (paired w,yw + deferred deconv) vs exact reference\n");
    test_breadth_aov_sweep(1, NUFFT1_PSWF43, false);
    test_breadth_aov_sweep(3, NUFFT1_PSWF43, true);
    test_breadth_aov_sweep(3, NUFFT1_PSWF21, false);

    if (failures != 0) {
        fprintf(stderr, "ladder_test: %d FAILURE(S)\n", failures);
        return 1;
    }
    printf("ladder_test: PASS\n");
    return 0;
}
