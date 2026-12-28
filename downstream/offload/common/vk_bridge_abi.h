#ifndef IHS_VK_BRIDGE_ABI_H
#define IHS_VK_BRIDGE_ABI_H

#include <stddef.h>
#include <stdint.h>

#include "periodogram/vk_engine.h"

/* Compact peak record returned by Phase 2b GPU peak-scan path. */
typedef struct ihs_vk_peak_out_t {
    double freq;
    float power;
    float _pad;
} ihs_vk_peak_out_t;

enum {
    IHS_VK_SLOT_IDLE = 0,
    IHS_VK_SLOT_READY = 1,
    IHS_VK_SLOT_RUNNING = 2,
    IHS_VK_SLOT_DONE = 3,
};

enum {
    IHS_VK_OP_NONE = 0,
    IHS_VK_OP_DEVICE_COUNT = 1,
    IHS_VK_OP_DEVICE_INFO = 2,
    IHS_VK_OP_FASTCHI2_F32 = 3,
    IHS_VK_OP_FASTCHI2_F16 = 4,
    IHS_VK_OP_IHS_F32 = 5,
    IHS_VK_OP_IHS_F16 = 6,
    IHS_VK_OP_FASTCHI2_PEAKS_F32 = 7,
    IHS_VK_OP_FASTCHI2_PEAKS_F16 = 8,
    IHS_VK_OP_IHS_PEAKS_F32 = 9,
    IHS_VK_OP_IHS_PEAKS_F16 = 10,
    IHS_VK_OP_GENERATE_CACHE = 11,
    IHS_VK_OP_SET_DEVICE_STREAMS = 12,
    IHS_VK_OP_EVAL_GRID = 13,
    IHS_VK_OP_NUFFT_EVAL_PEAKS = 14,
    IHS_VK_OP_QUERY_EVAL_FP64 = 15,
    IHS_VK_OP_MEASURE_LATENCIES = 16,
    IHS_VK_OP_FINALIZE_CACHES = 17,
    IHS_VK_OP_SHUTDOWN = 99,
};

typedef struct ihs_vk_bridge_slot_t {
    int32_t state;
    int32_t op;
    int32_t status;
    int32_t worker_spawned;

    /* Shared call arguments (zero-copy pointers in same address space) */
    int device_id;
    VkCDeviceInfo *dev_info_out;

    const double *t;
    const float *y;
    const float *dy;
    int M;
    double f0;
    double df;
    int N;
    int degree;
    int backend;
    int normalization;
    float *power_out;
    float *cond_out;

    /* Phase 2b GPU peak-scan arguments */
    float threshold;
    float oversampling;
    int max_peaks;
    ihs_vk_peak_out_t *peaks_out;
    int *out_npeaks;
    int *out_overflow;

    /* GB / BLS evaluation arguments (modes m3-m6) */
    int eval_fp16;
    int eval_use_aov;
    const VkCEvalConfig *eval_cfg;
    VkCEvalPeakOut *eval_peaks_out;
    VkCDeviceLatencyInfo *latency_out;
    const int *enabled_ids;
    int n_enabled_ids;

    char err_msg[512];
} ihs_vk_bridge_slot_t;

typedef struct ihs_vk_foreign_handoff_t {
    int32_t ready;    /* 0 = booting, 1 = ok, -1 = failed */
    int32_t shutdown; /* 1 = exit stub */
    int32_t notify;   /* doorbell for manager thread */
    int32_t num_slots;
    const uint8_t *engine_so_bytes;
    size_t engine_so_size;
    ihs_vk_bridge_slot_t *slots;
    char err_msg[512];
} ihs_vk_foreign_handoff_t;

#endif /* IHS_VK_BRIDGE_ABI_H */
