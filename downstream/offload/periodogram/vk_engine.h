#ifndef TLS_VK_ENGINE_H
#define TLS_VK_ENGINE_H

/* Plain C23 Multi-Stream Vulkan Periodogram Engine (FastChi2 & IHS). */

#include <stdbool.h>
#include <stdint.h>

typedef struct VkCDeviceInfo {
    int id;
    char name[256];
    char backend[32];
    char device_type[32];
    uint64_t max_compute_units;
    uint64_t global_mem_size;
    int is_gpu;
    int has_fp64;
    int has_fp16;
    int is_discrete_gpu;
    int has_pci_bus;
    uint32_t pci_domain;
    uint32_t pci_bus;
    uint32_t pci_device;
    uint32_t pci_function;
    int recommended_streams;
} VkCDeviceInfo;

int vk_engine_device_count(void);
int vk_engine_device_info(int device_id, VkCDeviceInfo* out);
const char* vk_engine_last_error(void);

int vk_engine_run_fastchi2_half(const double* t, const float* y_f, const double* y_d, const float* dy_f, const double* dy_d, int M, double f0, double df, int N,
                                int degree, int backend, int normalization, int device_id, float* power, float* cond);

int vk_engine_run_fastchi2_float(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                 int normalization, int device_id, float* power, float* cond);

int vk_engine_run_fastchi2_df(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend,
                              int normalization, int device_id, double* power, double* cond);

int vk_engine_run_fastchi2_double(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend,
                                  int normalization, int device_id, double* power, double* cond);

int vk_engine_run_ihs_half(const double* t, const float* y_f, const double* y_d, const float* dy_f, const double* dy_d, int M, double f0, double df, int N,
                           int degree, int backend, int normalization, int device_id, float* power);

int vk_engine_run_ihs_float(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                            int device_id, float* power);

int vk_engine_run_ihs_df(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                         int device_id, double* power);

int vk_engine_run_ihs_double(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                             int device_id, double* power);

typedef struct VkPeakOut {
    double freq;
    float power;
    float _pad;
} VkPeakOut;

int vk_engine_run_fastchi2_peaks_float(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                       int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                       int* out_npeaks, int* out_overflow);

int vk_engine_run_fastchi2_peaks_half(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                      int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                      int* out_npeaks, int* out_overflow);

int vk_engine_run_ihs_peaks_float(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                  int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                  int* out_npeaks, int* out_overflow);

int vk_engine_run_ihs_peaks_half(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                 int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                 int* out_npeaks, int* out_overflow);

/* Pre-warm probes, FFT/bitrev autotune, and VkPipelineCache for a Vulkan device.
 * level: -1 = screen-only (in-memory throwaway cache, writes nothing to disk),
 *         0 = fast, 1 = standard, 2 = exhaustive. */
int vk_engine_generate_device_cache(int device_id, int level);

/* Rebuild clean winning-only VkPipelineCaches for enabled_ids[0..n_enabled-1] in parallel,
 * disable disk persistence for all other GPUs, and prune stale hash / disabled-GPU files
 * and rows from ~/.ihsnpeaks/. */
int vk_engine_finalize_device_caches(const int* enabled_ids, int n_enabled);

/* Override/reconfigure active stream slot count for a Vulkan device (0 = reset to default/cached). */
int vk_engine_set_device_streams(int device_id, int n_streams);
void vk_engine_shutdown(void);

/* GB / BLS GPU evaluation config & peak output (modes m3-m6). */
typedef struct VkCEvalConfig {
    int method;               /* 0=GBLS, 1=GBAW, 2=BLS */
    int sort_bits;            /* 6..10 or 16 */
    float gb_alpha;
    double gb_clamp;
    double bls_min_rel_width;
    double bls_max_rel_width;
    int bls_width_count;      /* 0 = dense all-width */
    float threshold;          /* detection threshold (for m5) */
    float oversampling;
    double df_step;           /* 1 / baseline_span (for 12-step binsearch in m4/m6) */
    int max_peaks;
    int want_grid;            /* 1 = populate power_out[N] (-s), 0 = peaks only */
    int do_binsearch;         /* 1 = m4 / m6 (12-step GPU binsearch), 0 = m3 / m5 */
    int top_n_before_eval;    /* >0: m2 mode (filter top-N NuFFT peaks above threshold before GPU binsearch) */
} VkCEvalConfig;

typedef struct VkCEvalPeakOut {
    double freq;
    float p;
    float amp;
    float r2;
    float width;
} VkCEvalPeakOut;

/* Direct GB/BLS grid evaluation on GPU (modes m5 & m6). */
int vk_engine_run_eval_grid(const double* t, const float* y, int M, double f0, double fstep, int N, const VkCEvalConfig* eval_cfg, int device_id,
                            float* power_out, VkCEvalPeakOut* peaks_out, int* out_npeaks, int* out_overflow);

/* Fused NuFFT sweep + GPU all-peak GB/BLS evaluation/refinement (modes m3 & m4). */
int vk_engine_run_nufft_eval_peaks(bool fp16, bool use_aov, const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree,
                                   int backend, int normalization, const VkCEvalConfig* eval_cfg, int device_id, float* power_out, VkCEvalPeakOut* peaks_out,
                                   int* out_npeaks, int* out_overflow);

/* Query active GB/BLS precision on device: 1 = native FP64, 0 = Dekker DF, <0 = error. */
int vk_engine_query_eval_fp64(int device_id);

/* Benchmarked Vulkan startup, SPIR-V compilation, cached pipeline load, and readback latencies. */
typedef struct VkCDeviceLatencyInfo {
    double vk_init_ms;
    double nufft_cold_compile_ms;
    double nufft_warm_load_ms;
    double eval_cold_compile_ms;
    double eval_warm_load_ms;
    double readback_ms;
    double readback_gb_s;
    double vram_gb_s;
    uint64_t l2_cache_bytes;
    int smem_eval_max_M;
    uint64_t pipe_cache_bytes;
    int pipe_cache_valid;
    int eval_waves_per_cu;
    char pipe_cache_file[128];
} VkCDeviceLatencyInfo;

/* Measure true cold SPIR-V compilation latency (empty VkPipelineCache), warm cached load
 * latency (from saved ~/.ihsnpeaks/vk_pipe_*.bin via pInitialData + header check), and
 * host<->device readback latency/bandwidth for a device. */
int vk_engine_measure_device_latencies(int device_id, VkCDeviceLatencyInfo* out);

#endif /* TLS_VK_ENGINE_H */
