#ifndef IHS_VK_FOREIGN_BRIDGE_H
#define IHS_VK_FOREIGN_BRIDGE_H

#include <stdbool.h>
#include <stdint.h>

#include "common/vk_bridge_abi.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Unified ihsnpeaks Vulkan offload API.
 * - On static Linux builds (IHSNPEAKS_VK_FOREIGN_BRIDGE=1), marshals calls through
 *   an in-process host ld-linux + glibc worker bridge with zero data copies.
 * - On macOS or dynamic Linux builds (IHSNPEAKS_VK_FOREIGN_BRIDGE=0), calls
 *   vk_engine_* directly in-process. */

bool ihs_vk_available(void);
int ihs_vk_device_count(void);
int ihs_vk_device_info(int device_id, VkCDeviceInfo *out);
const char *ihs_vk_last_error(void);

int ihs_vk_run_fastchi2(bool fp16, const double *t, const float *y, const float *dy, int M, double f0, double df, int N, int degree, int backend,
                        int normalization, int device_id, float *power, float *cond);

int ihs_vk_run_ihs(bool fp16, const double *t, const float *y, const float *dy, int M, double f0, double df, int N, int degree, int backend,
                   int normalization, int device_id, float *power);

int ihs_vk_run_fastchi2_peaks(bool fp16, const double *t, const float *y, const float *dy, int M, double f0, double df, int N, int degree, int backend,
                              int normalization, int device_id, float threshold, float oversampling, int max_peaks, ihs_vk_peak_out_t *peaks_out,
                              int *out_npeaks, int *out_overflow);

int ihs_vk_run_ihs_peaks(bool fp16, const double *t, const float *y, const float *dy, int M, double f0, double df, int N, int degree, int backend,
                         int normalization, int device_id, float threshold, float oversampling, int max_peaks, ihs_vk_peak_out_t *peaks_out,
                         int *out_npeaks, int *out_overflow);

int ihs_vk_generate_device_cache(int device_id, int level);
int ihs_vk_finalize_device_caches(const int *enabled_ids, int n_enabled);
int ihs_vk_set_device_streams(int device_id, int n_streams);

int ihs_vk_run_eval_grid(const double *t, const float *y, int M, double f0, double fstep, int N, const VkCEvalConfig *eval_cfg, int device_id,
                         float *power_out, VkCEvalPeakOut *peaks_out, int *out_npeaks, int *out_overflow);

int ihs_vk_run_nufft_eval_peaks(bool fp16, bool use_aov, const double *t, const float *y, const float *dy, int M, double f0, double df, int N, int degree,
                                int backend, int normalization, const VkCEvalConfig *eval_cfg, int device_id, float *power_out, VkCEvalPeakOut *peaks_out,
                                int *out_npeaks, int *out_overflow);

int ihs_vk_query_eval_fp64(int device_id);
int ihs_vk_measure_device_latencies(int device_id, VkCDeviceLatencyInfo *out);
void ihs_vk_shutdown(void);

#ifdef __cplusplus
}
#endif

#endif /* IHS_VK_FOREIGN_BRIDGE_H */
