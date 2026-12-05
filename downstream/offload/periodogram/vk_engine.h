#ifndef TLS_VK_ENGINE_H
#define TLS_VK_ENGINE_H

/* Plain C23 Multi-Stream Vulkan Periodogram Engine (FastChi2 & IHS). */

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
 * level: 0 = fast, 1 = default (logN 8..18), 2 = exhaustive (logN 6..22). */
int vk_engine_generate_device_cache(int device_id, int level);

/* Override/reconfigure active stream slot count for a Vulkan device (0 = reset to default/cached). */
int vk_engine_set_device_streams(int device_id, int n_streams);

#endif /* TLS_VK_ENGINE_H */
