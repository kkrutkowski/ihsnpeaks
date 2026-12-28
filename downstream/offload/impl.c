/* Public C23 ABI entrypoints for Toeplitz-LS Vulkan offload module (tls_vulkan.so).
 * Compiled with -fvisibility=hidden; only tls_vk_* symbols are exported. */
#include <stdint.h>

#include "periodogram/vk_engine.h"

#if defined(_WIN32)
#    define TLS_VK_API __declspec(dllexport)
#else
#    define TLS_VK_API __attribute__((visibility("default")))
#endif

typedef struct tls_vk_device_info_t {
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
} tls_vk_device_info_t;

static_assert(sizeof(tls_vk_device_info_t) == sizeof(VkCDeviceInfo), "C ABI device info struct layout mismatch");

TLS_VK_API int tls_vk_abi_version(void) { return 1; }

TLS_VK_API int tls_vk_device_count(void) { return vk_engine_device_count(); }

TLS_VK_API int tls_vk_device_info(int device_id, tls_vk_device_info_t* out) { return vk_engine_device_info(device_id, (VkCDeviceInfo*)out); }

TLS_VK_API const char* tls_vk_last_error(void) { return vk_engine_last_error(); }

/* --- FastChi2 periodograms --- */
TLS_VK_API int tls_vk_h_fastchi2(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                 int normalization, int device_id, float* power, float* cond) {
    return vk_engine_run_fastchi2_half(t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, power, cond);
}

TLS_VK_API int tls_vk_h_fastchi2_d(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend,
                                   int normalization, int device_id, float* power, float* cond) {
    return vk_engine_run_fastchi2_half(t, nullptr, y, nullptr, dy, M, f0, df, N, degree, backend, normalization, device_id, power, cond);
}

TLS_VK_API int tls_vk_f_fastchi2(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                 int normalization, int device_id, float* power, float* cond) {
    return vk_engine_run_fastchi2_float(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, power, cond);
}

TLS_VK_API int tls_vk_df_fastchi2(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend,
                                  int normalization, int device_id, double* power, double* cond) {
    return vk_engine_run_fastchi2_df(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, power, cond);
}

TLS_VK_API int tls_vk_d_fastchi2(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend,
                                 int normalization, int device_id, double* power, double* cond) {
    return vk_engine_run_fastchi2_double(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, power, cond);
}

/* --- IHS periodograms --- */
TLS_VK_API int tls_vk_h_ihs(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                            int device_id, float* power) {
    return vk_engine_run_ihs_half(t, y, nullptr, dy, nullptr, M, f0, df, N, degree, backend, normalization, device_id, power);
}

TLS_VK_API int tls_vk_h_ihs_d(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend,
                              int normalization, int device_id, float* power) {
    return vk_engine_run_ihs_half(t, nullptr, y, nullptr, dy, M, f0, df, N, degree, backend, normalization, device_id, power);
}

TLS_VK_API int tls_vk_f_ihs(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                            int device_id, float* power) {
    return vk_engine_run_ihs_float(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, power);
}

TLS_VK_API int tls_vk_df_ihs(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                             int device_id, double* power) {
    return vk_engine_run_ihs_df(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, power);
}

TLS_VK_API int tls_vk_d_ihs(const double* t, const double* y, const double* dy, int M, double f0, double df, int N, int degree, int backend, int normalization,
                            int device_id, double* power) {
    return vk_engine_run_ihs_double(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, power);
}

/* --- On-GPU Peak Scan + CUB-parity KV Radix Sort --- */
TLS_VK_API int tls_vk_f_fastchi2_peaks(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                       int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                       int* out_npeaks, int* out_overflow) {
    return vk_engine_run_fastchi2_peaks_float(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, threshold, oversampling, max_peaks,
                                              peaks_out, out_npeaks, out_overflow);
}

TLS_VK_API int tls_vk_h_fastchi2_peaks(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                       int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                       int* out_npeaks, int* out_overflow) {
    return vk_engine_run_fastchi2_peaks_half(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, threshold, oversampling, max_peaks,
                                             peaks_out, out_npeaks, out_overflow);
}

TLS_VK_API int tls_vk_f_ihs_peaks(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                  int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                  int* out_npeaks, int* out_overflow) {
    return vk_engine_run_ihs_peaks_float(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, threshold, oversampling, max_peaks,
                                         peaks_out, out_npeaks, out_overflow);
}

TLS_VK_API int tls_vk_h_ihs_peaks(const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree, int backend,
                                  int normalization, int device_id, float threshold, float oversampling, int max_peaks, VkPeakOut* peaks_out,
                                  int* out_npeaks, int* out_overflow) {
    return vk_engine_run_ihs_peaks_half(t, y, dy, M, f0, df, N, degree, backend, normalization, device_id, threshold, oversampling, max_peaks,
                                        peaks_out, out_npeaks, out_overflow);
}

TLS_VK_API int tls_vk_generate_device_cache(int device_id, int level) {
    return vk_engine_generate_device_cache(device_id, level);
}

TLS_VK_API int tls_vk_finalize_device_caches(const int* enabled_ids, int n_enabled) {
    return vk_engine_finalize_device_caches(enabled_ids, n_enabled);
}

TLS_VK_API int tls_vk_set_device_streams(int device_id, int n_streams) {
    return vk_engine_set_device_streams(device_id, n_streams);
}

TLS_VK_API int tls_vk_eval_grid(const double* t, const float* y, int M, double f0, double fstep, int N, const VkCEvalConfig* eval_cfg, int device_id,
                                float* power_out, VkCEvalPeakOut* peaks_out, int* out_npeaks, int* out_overflow) {
    return vk_engine_run_eval_grid(t, y, M, f0, fstep, N, eval_cfg, device_id, power_out, peaks_out, out_npeaks, out_overflow);
}

TLS_VK_API int tls_vk_nufft_eval_peaks(int fp16, int use_aov, const double* t, const float* y, const float* dy, int M, double f0, double df, int N, int degree,
                                       int backend, int normalization, const VkCEvalConfig* eval_cfg, int device_id, float* power_out,
                                       VkCEvalPeakOut* peaks_out, int* out_npeaks, int* out_overflow) {
    return vk_engine_run_nufft_eval_peaks(fp16 != 0, use_aov != 0, t, y, dy, M, f0, df, N, degree, backend, normalization, eval_cfg, device_id, power_out,
                                          peaks_out, out_npeaks, out_overflow);
}

TLS_VK_API int tls_vk_query_eval_fp64(int device_id) { return vk_engine_query_eval_fp64(device_id); }

TLS_VK_API int tls_vk_measure_device_latencies(int device_id, VkCDeviceLatencyInfo* out) {
    return vk_engine_measure_device_latencies(device_id, out);
}

TLS_VK_API void tls_vk_shutdown(void) { vk_engine_shutdown(); }
