#ifndef NUFFT1_H
#define NUFFT1_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct nufft1_plan nufft1_plan;
typedef struct nufft1_workspace nufft1_workspace;

#define NUFFT1_PSWF_WIDTH 9

typedef enum {
    NUFFT1_PSWF43 = 43,
    NUFFT1_PSWF21 = 21,
} nufft1_mode;

typedef enum {
    NUFFT1_OUT_NATURAL = 0,
    NUFFT1_OUT_SLOTS = 1,
    NUFFT1_OUT_SLOTS_RAW = 2,
} nufft1_out_mode;

typedef struct {
    size_t twiddle_len;
    size_t fft_len;
    size_t cobra_len;
} nufft1_external_sizes;

#define NUFFT1_FFT_LOG_MIN 4  /* block = 16    (Nfft = 32)     */
#define NUFFT1_FFT_LOG_MAX 16 /* block = 65536 (Nfft = 131072) */
#define NUFFT1_FFT_TABLE_LEN (NUFFT1_FFT_LOG_MAX - NUFFT1_FFT_LOG_MIN + 1)

typedef struct {
    double f_alpha;
    double f_b_alpha;
    double f_b_fft_ratio;
    int f_b_fft_fuse;
    int f_bitrev_cobravo;
    double pswf21_beta;
    double pswf21_pre;
    double pswf21_gamma;
    double pswf43_beta;
    double pswf43_pre;
    double pswf43_gamma;
    double bench_score_ns; /* lower = faster (representative NuFFT ns/point for best_variant selection) */
    /* Physical single-thread timing constants (ns) populated by nufft1_calibrate_runtime() */
    int phys_valid;
    double fft_breadth_ns[NUFFT1_FFT_TABLE_LEN]; /* aggregate breadth-batch FFT + bitrev ns for log2(block) = 4..16 */
    double pswf43_pre_ns_pt;
    double pswf43_spread_ns_pt; /* spreading ns per measurement per breadth batch (excl. FFT) */
    double pswf21_pre_ns_pt;
    double pswf21_spread_ns_pt;
} nufft1_scaling_t;

const nufft1_scaling_t *nufft1_get_scaling(void);
void nufft1_set_scaling(const nufft1_scaling_t *scaling);
/* Calibrate CPU NuFFT scaling constants at runtime for the currently compiled ISA.
 * level: 0 = fast, 1 = default, 2 = exhaustive. */
int nufft1_calibrate_runtime(nufft1_scaling_t *out, int level);

/* External buffer sizing for single-precision NuFFT plans. */
nufft1_external_sizes nufft1_external_sizes_for_plan(int N, nufft1_mode mode);

/* Number of frequency blocks processed per breadth-first SIMD batch. */
int nufft1_breadth_lanes(void);

/* Plan lifetime (twiddles & deconvolution tables shared read-only across threads). */
nufft1_plan *nufft1_initialize_shared(int Mpoints, int N, int freq_factor, nufft1_mode mode, float *twiddle_real, float *twiddle_imag);
nufft1_plan *nufft1_initialize_shared_precomputed(int Mpoints, int N, int freq_factor, nufft1_mode mode, float *twiddle_real, float *twiddle_imag);
void nufft1_free_plan(nufft1_plan *plan);

/* Per-worker workspace lifetime. */
nufft1_workspace *nufft1_create_workspace(const nufft1_plan *plan, float *fft_real, float *fft_imag, float *cobra_real, float *cobra_imag);
nufft1_workspace *nufft1_create_workspace_for_capacities(int capacity_mpoints, int capacity_factors, float *fft_real, float *fft_imag, float *cobra_real,
                                                         float *cobra_imag);
int nufft1_workspace_set_plan(nufft1_workspace *workspace, const nufft1_plan *plan);
void nufft1_workspace_set_pair_buffers(nufft1_workspace *workspace, float *fft_real2, float *fft_imag2);
void nufft1_free_workspace(nufft1_workspace *workspace);

/* Precomputation of spreading indices & piecewise-polynomial coordinates (depends only on x and df). */
void nufft1_precompute(nufft1_workspace *workspace, const double *x, int Mpoints, double df);
void nufft1_workspace_copy_precomputed(nufft1_workspace *dst, const nufft1_workspace *src);
int nufft1_workspace_get_active_mpoints(const nufft1_workspace *workspace);

/* Breadth-first Type-1 NuFFT execution over up to nufft1_breadth_lanes() consecutive blocks.
 * Output layout is slot-major / grid-major with SIMD breadth stride nufft1_breadth_lanes() floats. */
void nufft1_execute_breadth(nufft1_workspace *workspace, const double *x, const float *val, double f0, int block, int block_base, int freq_factor, int mode,
                            float *out_real, float *out_imag);

/* Fused dual-input breadth execution sharing trig phase and w=9 ppoly evaluation across (val1, val2). */
void nufft1_execute_breadth_pair(nufft1_workspace *workspace, const double *x, const float *val1, const float *val2, double f0, int block, int block_base,
                                 int freq_factor, int mode, float *out1_real, float *out1_imag, float *out2_real, float *out2_imag);

/* Deferred bit reversal: permute compact breadth slot results back to sequential grid-ordered lanes
 * in out (lane v written to out + v * block for up to total_remaining frequencies). */
void nufft1_finish_slots_breadth(nufft1_workspace *workspace, const float *compact, float *out, int block, int active_lanes, int total_remaining);

int nufft1_workspace_slots_ok(const nufft1_workspace *workspace);
const float *nufft1_deconv(const nufft1_plan *plan);
const float *nufft1_slot_deconv(const nufft1_plan *plan);
const float *nufft1_slot_phi_hat(const nufft1_plan *plan);

int nufft1_plan_len(const nufft1_plan *plan);
int nufft1_output_len(const nufft1_plan *plan);
int nufft1_mpoints(const nufft1_plan *plan);

/* Plan-size selection (breadth-first cost model). */
double nufft1_approximate_cost(int N, int M, int block, int degree, int is_aov, double alpha, double beta_exec, double beta_pre, double gamma,
                               double b_fft_ratio, int backend);
int nufft1_optimize_plan_size(int N, int M, int degree, int is_aov, double alpha, double beta_exec, double beta_pre, double gamma, double b_fft_ratio,
                              int backend);
int nufft1_pswf43_plan_len_from_base(int base_len);
int nufft1_pswf43_output_len_for_plan(int plan_len);

#ifdef __cplusplus
}
#endif

#endif /* NUFFT1_H */
