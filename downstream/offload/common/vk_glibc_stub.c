/* Tiny dynamically-linked glibc 2.17 PIE stub embedded into static-musl
 * ihsnpeaks. Loaded in-process via host ld-linux on a dedicated bootstrap
 * thread; loads the embedded libihsnpeaks_vk.so via memfd_create +
 * dlopen("/proc/self/fd/...") and serves concurrent Vulkan jobs on native glibc
 * pthreads with zero data copies. */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <dlfcn.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <linux/futex.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/syscall.h>
#include <unistd.h>

#include "common/vk_bridge_abi.h"

#ifndef MFD_CLOEXEC
#define MFD_CLOEXEC 0x0001U
#endif

typedef int (*pfn_device_count)(void);
typedef int (*pfn_device_info)(int, VkCDeviceInfo *);
typedef const char *(*pfn_last_error)(void);
typedef int (*pfn_fastchi2)(const double *, const float *, const float *, int,
                            double, double, int, int, int, int, int, float *,
                            float *);
typedef int (*pfn_ihs)(const double *, const float *, const float *, int,
                       double, double, int, int, int, int, int, float *);
typedef int (*pfn_fastchi2_peaks)(const double *, const float *, const float *,
                                  int, double, double, int, int, int, int, int,
                                  float, float, int, ihs_vk_peak_out_t *, int *,
                                  int *);
typedef int (*pfn_ihs_peaks)(const double *, const float *, const float *, int,
                             double, double, int, int, int, int, int, float,
                             float, int, ihs_vk_peak_out_t *, int *, int *);
typedef int (*pfn_generate_cache)(int, int);
typedef int (*pfn_finalize_caches)(const int *, int);
typedef int (*pfn_eval_grid)(const double *, const float *, int, double, double,
                             int, const VkCEvalConfig *, int, float *,
                             VkCEvalPeakOut *, int *, int *);
typedef int (*pfn_nufft_eval_peaks)(int, int, const double *, const float *,
                                    const float *, int, double, double, int,
                                    int, int, int, const VkCEvalConfig *, int,
                                    float *, VkCEvalPeakOut *, int *, int *);
typedef int (*pfn_query_eval_fp64)(int);
typedef int (*pfn_measure_latencies)(int, VkCDeviceLatencyInfo *);
typedef void (*pfn_shutdown)(void);

static void *g_engine_lib = NULL;
static int g_engine_fd = -1;
static pfn_device_count g_fn_dev_count = NULL;
static pfn_device_info g_fn_dev_info = NULL;
static pfn_last_error g_fn_last_err = NULL;
static pfn_fastchi2 g_fn_f_fc2 = NULL;
static pfn_fastchi2 g_fn_h_fc2 = NULL;
static pfn_ihs g_fn_f_ihs = NULL;
static pfn_ihs g_fn_h_ihs = NULL;
static pfn_fastchi2_peaks g_fn_f_fc2_peaks = NULL;
static pfn_fastchi2_peaks g_fn_h_fc2_peaks = NULL;
static pfn_ihs_peaks g_fn_f_ihs_peaks = NULL;
static pfn_ihs_peaks g_fn_h_ihs_peaks = NULL;
static pfn_generate_cache g_fn_gen_cache = NULL;
static pfn_finalize_caches g_fn_finalize_caches = NULL;
static pfn_generate_cache g_fn_set_streams = NULL;
static pfn_eval_grid g_fn_eval_grid = NULL;
static pfn_nufft_eval_peaks g_fn_nufft_eval_peaks = NULL;
static pfn_query_eval_fp64 g_fn_query_eval_fp64 = NULL;
static pfn_measure_latencies g_fn_measure_latencies = NULL;
static pfn_shutdown g_fn_shutdown = NULL;

static void futex_wait(int32_t *addr, int32_t expected) {
  syscall(SYS_futex, addr, FUTEX_WAIT, expected, NULL, NULL, 0);
}

static void futex_wake(int32_t *addr, int32_t count) {
  syscall(SYS_futex, addr, FUTEX_WAKE, count, NULL, NULL, 0);
}

static int load_embedded_engine(const uint8_t *bytes, size_t size, char *err,
                                size_t err_cap) {
  if (!bytes || size == 0) {
    snprintf(err, err_cap, "embedded Vulkan engine blob is empty");
    return -1;
  }
  int fd = -1;
  char path[128] = "";
  char unlink_path[128] = "";

#ifdef SYS_memfd_create
  fd = (int)syscall(SYS_memfd_create, "ihsnpeaks_vk.so", MFD_CLOEXEC);
#endif
  if (fd >= 0) {
    snprintf(path, sizeof(path), "/proc/self/fd/%d", fd);
  } else {
    snprintf(unlink_path, sizeof(unlink_path), "/dev/shm/.ihsnpeaks_vk_%ld.so",
             (long)getpid());
    fd = open(unlink_path, O_RDWR | O_CREAT | O_EXCL | O_CLOEXEC, 0700);
    if (fd < 0) {
      snprintf(unlink_path, sizeof(unlink_path), "/tmp/.ihsnpeaks_vk_%ld.so",
               (long)getpid());
      fd = open(unlink_path, O_RDWR | O_CREAT | O_EXCL | O_CLOEXEC, 0700);
    }
    if (fd < 0) {
      snprintf(err, err_cap,
               "failed to create memfd/temp file for Vulkan engine (errno=%d)",
               errno);
      return -1;
    }
    snprintf(path, sizeof(path), "%s", unlink_path);
  }

  size_t written = 0;
  while (written < size) {
    ssize_t n = write(fd, bytes + written, size - written);
    if (n < 0) {
      if (errno == EINTR)
        continue;
      snprintf(err, err_cap, "failed to write Vulkan engine blob (errno=%d)",
               errno);
      close(fd);
      if (unlink_path[0])
        unlink(unlink_path);
      return -1;
    }
    written += (size_t)n;
  }

  g_engine_lib = dlopen(path, RTLD_NOW | RTLD_LOCAL);
  if (unlink_path[0])
    unlink(unlink_path);
  if (!g_engine_lib) {
    snprintf(err, err_cap, "dlopen(embedded libihsnpeaks_vk.so) failed: %s",
             dlerror());
    close(fd);
    return -1;
  }
  g_engine_fd = fd;

  g_fn_dev_count = (pfn_device_count)dlsym(g_engine_lib, "tls_vk_device_count");
  g_fn_dev_info = (pfn_device_info)dlsym(g_engine_lib, "tls_vk_device_info");
  g_fn_last_err = (pfn_last_error)dlsym(g_engine_lib, "tls_vk_last_error");
  g_fn_f_fc2 = (pfn_fastchi2)dlsym(g_engine_lib, "tls_vk_f_fastchi2");
  g_fn_h_fc2 = (pfn_fastchi2)dlsym(g_engine_lib, "tls_vk_h_fastchi2");
  g_fn_f_ihs = (pfn_ihs)dlsym(g_engine_lib, "tls_vk_f_ihs");
  g_fn_h_ihs = (pfn_ihs)dlsym(g_engine_lib, "tls_vk_h_ihs");
  g_fn_f_fc2_peaks =
      (pfn_fastchi2_peaks)dlsym(g_engine_lib, "tls_vk_f_fastchi2_peaks");
  g_fn_h_fc2_peaks =
      (pfn_fastchi2_peaks)dlsym(g_engine_lib, "tls_vk_h_fastchi2_peaks");
  g_fn_f_ihs_peaks = (pfn_ihs_peaks)dlsym(g_engine_lib, "tls_vk_f_ihs_peaks");
  g_fn_h_ihs_peaks = (pfn_ihs_peaks)dlsym(g_engine_lib, "tls_vk_h_ihs_peaks");
  g_fn_gen_cache =
      (pfn_generate_cache)dlsym(g_engine_lib, "tls_vk_generate_device_cache");
  g_fn_finalize_caches =
      (pfn_finalize_caches)dlsym(g_engine_lib, "tls_vk_finalize_device_caches");
  g_fn_set_streams =
      (pfn_generate_cache)dlsym(g_engine_lib, "tls_vk_set_device_streams");
  g_fn_eval_grid = (pfn_eval_grid)dlsym(g_engine_lib, "tls_vk_eval_grid");
  g_fn_nufft_eval_peaks =
      (pfn_nufft_eval_peaks)dlsym(g_engine_lib, "tls_vk_nufft_eval_peaks");
  g_fn_query_eval_fp64 =
      (pfn_query_eval_fp64)dlsym(g_engine_lib, "tls_vk_query_eval_fp64");
  g_fn_measure_latencies = (pfn_measure_latencies)dlsym(
      g_engine_lib, "tls_vk_measure_device_latencies");
  g_fn_shutdown = (pfn_shutdown)dlsym(g_engine_lib, "tls_vk_shutdown");

  if (!g_fn_dev_count || !g_fn_dev_info || !g_fn_last_err || !g_fn_f_fc2 ||
      !g_fn_h_fc2 || !g_fn_f_ihs || !g_fn_h_ihs) {
    snprintf(err, err_cap,
             "embedded libihsnpeaks_vk.so missing required tls_vk_* exports");
    return -1;
  }
  return 0;
}

typedef struct {
  ihs_vk_foreign_handoff_t *h;
  int slot_idx;
} bridge_worker_arg_t;

static void *bridge_worker_thread(void *arg) {
  bridge_worker_arg_t *wa = (bridge_worker_arg_t *)arg;
  ihs_vk_foreign_handoff_t *h = wa->h;
  ihs_vk_bridge_slot_t *s = &h->slots[wa->slot_idx];
  free(wa);

  for (;;) {
    int32_t st = __atomic_load_n(&s->state, __ATOMIC_ACQUIRE);
    if (st == IHS_VK_SLOT_READY) {
      if (s->op == IHS_VK_OP_SHUTDOWN)
        break;
      __atomic_store_n(&s->state, IHS_VK_SLOT_RUNNING, __ATOMIC_RELEASE);
      int rc = -1;
      switch (s->op) {
      case IHS_VK_OP_DEVICE_COUNT:
        rc = g_fn_dev_count();
        break;
      case IHS_VK_OP_DEVICE_INFO:
        rc = g_fn_dev_info(s->device_id, s->dev_info_out);
        break;
      case IHS_VK_OP_FASTCHI2_F32:
        rc = g_fn_f_fc2(s->t, s->y, s->dy, s->M, s->f0, s->df, s->N, s->degree,
                        s->backend, s->normalization, s->device_id,
                        s->power_out, s->cond_out);
        break;
      case IHS_VK_OP_FASTCHI2_F16:
        rc = g_fn_h_fc2(s->t, s->y, s->dy, s->M, s->f0, s->df, s->N, s->degree,
                        s->backend, s->normalization, s->device_id,
                        s->power_out, s->cond_out);
        break;
      case IHS_VK_OP_IHS_F32:
        rc = g_fn_f_ihs(s->t, s->y, s->dy, s->M, s->f0, s->df, s->N, s->degree,
                        s->backend, s->normalization, s->device_id,
                        s->power_out);
        break;
      case IHS_VK_OP_IHS_F16:
        rc = g_fn_h_ihs(s->t, s->y, s->dy, s->M, s->f0, s->df, s->N, s->degree,
                        s->backend, s->normalization, s->device_id,
                        s->power_out);
        break;
      case IHS_VK_OP_FASTCHI2_PEAKS_F32:
        rc = g_fn_f_fc2_peaks
                 ? g_fn_f_fc2_peaks(s->t, s->y, s->dy, s->M, s->f0, s->df, s->N,
                                    s->degree, s->backend, s->normalization,
                                    s->device_id, s->threshold, s->oversampling,
                                    s->max_peaks, s->peaks_out, s->out_npeaks,
                                    s->out_overflow)
                 : -7;
        break;
      case IHS_VK_OP_FASTCHI2_PEAKS_F16:
        rc = g_fn_h_fc2_peaks
                 ? g_fn_h_fc2_peaks(s->t, s->y, s->dy, s->M, s->f0, s->df, s->N,
                                    s->degree, s->backend, s->normalization,
                                    s->device_id, s->threshold, s->oversampling,
                                    s->max_peaks, s->peaks_out, s->out_npeaks,
                                    s->out_overflow)
                 : -7;
        break;
      case IHS_VK_OP_IHS_PEAKS_F32:
        rc = g_fn_f_ihs_peaks
                 ? g_fn_f_ihs_peaks(s->t, s->y, s->dy, s->M, s->f0, s->df, s->N,
                                    s->degree, s->backend, s->normalization,
                                    s->device_id, s->threshold, s->oversampling,
                                    s->max_peaks, s->peaks_out, s->out_npeaks,
                                    s->out_overflow)
                 : -7;
        break;
      case IHS_VK_OP_IHS_PEAKS_F16:
        rc = g_fn_h_ihs_peaks
                 ? g_fn_h_ihs_peaks(s->t, s->y, s->dy, s->M, s->f0, s->df, s->N,
                                    s->degree, s->backend, s->normalization,
                                    s->device_id, s->threshold, s->oversampling,
                                    s->max_peaks, s->peaks_out, s->out_npeaks,
                                    s->out_overflow)
                 : -7;
        break;
      case IHS_VK_OP_GENERATE_CACHE:
        rc = g_fn_gen_cache ? g_fn_gen_cache(s->device_id, s->degree) : -7;
        break;
      case IHS_VK_OP_SET_DEVICE_STREAMS:
        rc = g_fn_set_streams ? g_fn_set_streams(s->device_id, s->degree) : -7;
        break;
      case IHS_VK_OP_EVAL_GRID:
        rc = g_fn_eval_grid ? g_fn_eval_grid(s->t, s->y, s->M, s->f0, s->df,
                                             s->N, s->eval_cfg, s->device_id,
                                             s->power_out, s->eval_peaks_out,
                                             s->out_npeaks, s->out_overflow)
                            : -7;
        break;
      case IHS_VK_OP_NUFFT_EVAL_PEAKS:
        rc =
            g_fn_nufft_eval_peaks
                ? g_fn_nufft_eval_peaks(
                      s->eval_fp16, s->eval_use_aov, s->t, s->y, s->dy, s->M,
                      s->f0, s->df, s->N, s->degree, s->backend,
                      s->normalization, s->eval_cfg, s->device_id, s->power_out,
                      s->eval_peaks_out, s->out_npeaks, s->out_overflow)
                : -7;
        break;
      case IHS_VK_OP_QUERY_EVAL_FP64:
        rc = g_fn_query_eval_fp64 ? g_fn_query_eval_fp64(s->device_id) : -7;
        break;
      case IHS_VK_OP_MEASURE_LATENCIES:
        rc = g_fn_measure_latencies
                 ? g_fn_measure_latencies(s->device_id, s->latency_out)
                 : -7;
        break;
      case IHS_VK_OP_FINALIZE_CACHES:
        rc = g_fn_finalize_caches
                 ? g_fn_finalize_caches(s->enabled_ids, s->n_enabled_ids)
                 : -7;
        break;
      default:
        rc = -1;
        break;
      }
      s->status = rc;
      if (rc < 0 && g_fn_last_err) {
        const char *e = g_fn_last_err();
        snprintf(s->err_msg, sizeof(s->err_msg), "%.511s", e ? e : "");
      } else {
        s->err_msg[0] = '\0';
      }
      __atomic_store_n(&s->state, IHS_VK_SLOT_DONE, __ATOMIC_RELEASE);
      futex_wake(&s->state, 1);
    } else {
      if (__atomic_load_n(&h->shutdown, __ATOMIC_ACQUIRE))
        break;
      futex_wait(&s->state, st);
    }
  }
  return NULL;
}

int main(int argc, char **argv) {
  if (argc < 2)
    syscall(SYS_exit, 2);
  uintptr_t ptr = (uintptr_t)strtoull(argv[1], NULL, 16);
  ihs_vk_foreign_handoff_t *h = (ihs_vk_foreign_handoff_t *)ptr;

  if (load_embedded_engine(h->engine_so_bytes, h->engine_so_size, h->err_msg,
                           sizeof(h->err_msg)) != 0) {
    if (g_engine_lib)
      dlclose(g_engine_lib);
    if (g_engine_fd >= 0)
      close(g_engine_fd);
    __atomic_store_n(&h->ready, -1, __ATOMIC_RELEASE);
    futex_wake(&h->ready, 1);
    syscall(SYS_exit, 0);
  }

  int32_t nslots = h->num_slots;
  pthread_t *workers =
      (nslots > 0) ? (pthread_t *)calloc((size_t)nslots, sizeof(pthread_t))
                   : NULL;
  if (!workers) {
    snprintf(h->err_msg, sizeof(h->err_msg),
             "failed to allocate bridge worker table (%d slots)", (int)nslots);
    if (g_engine_lib)
      dlclose(g_engine_lib);
    if (g_engine_fd >= 0)
      close(g_engine_fd);
    __atomic_store_n(&h->ready, -1, __ATOMIC_RELEASE);
    futex_wake(&h->ready, 1);
    syscall(SYS_exit, 0);
  }

  __atomic_store_n(&h->ready, 1, __ATOMIC_RELEASE);
  futex_wake(&h->ready, 1);

  while (!__atomic_load_n(&h->shutdown, __ATOMIC_ACQUIRE)) {
    /* Snapshot notify BEFORE scanning slots so any concurrent submission that
     * misses the scan is guaranteed to advance notify != cur and wake
     * futex_wait immediately. */
    int32_t cur = __atomic_load_n(&h->notify, __ATOMIC_SEQ_CST);
    bool spawned_any = false;
    for (int32_t i = 0; i < nslots; ++i) {
      if (__atomic_load_n(&h->slots[i].state, __ATOMIC_SEQ_CST) ==
              IHS_VK_SLOT_READY &&
          !__atomic_load_n(&h->slots[i].worker_spawned, __ATOMIC_ACQUIRE)) {
        ihs_vk_bridge_slot_t *s = &h->slots[i];
        bridge_worker_arg_t *wa = (bridge_worker_arg_t *)malloc(sizeof(*wa));
        int pt_rc = ENOMEM;
        if (wa) {
          wa->h = h;
          wa->slot_idx = (int)i;
          pt_rc = pthread_create(&workers[i], NULL, bridge_worker_thread, wa);
          if (pt_rc == 0) {
            __atomic_store_n(&s->worker_spawned, 1, __ATOMIC_RELEASE);
            spawned_any = true;
            continue;
          }
          free(wa);
        }
        /* Worker spawn failed (e.g. RLIMIT_NPROC or OOM): fail this slot
         * cleanly so the waiting caller in dispatch_slot() never hangs waiting
         * for SLOT_DONE. */
        s->status = -7;
        snprintf(s->err_msg, sizeof(s->err_msg),
                 "failed to spawn Vulkan bridge worker for slot %d (%s)",
                 (int)i, strerror(pt_rc));
        __atomic_store_n(&s->state, IHS_VK_SLOT_DONE, __ATOMIC_RELEASE);
        futex_wake(&s->state, 1);
      }
    }
    if (spawned_any)
      continue;
    if (!__atomic_load_n(&h->shutdown, __ATOMIC_SEQ_CST)) {
      futex_wait(&h->notify, cur);
    }
  }

  for (int32_t i = 0; i < nslots; ++i) {
    if (__atomic_load_n(&h->slots[i].worker_spawned, __ATOMIC_ACQUIRE)) {
      __atomic_store_n(&h->slots[i].op, IHS_VK_OP_SHUTDOWN, __ATOMIC_RELEASE);
      __atomic_store_n(&h->slots[i].state, IHS_VK_SLOT_READY, __ATOMIC_RELEASE);
      futex_wake(&h->slots[i].state, 1);
      pthread_join(workers[i], NULL);
    }
  }
  free(workers);
  if (g_fn_shutdown)
    g_fn_shutdown();
  if (g_engine_lib)
    dlclose(g_engine_lib);
  if (g_engine_fd >= 0)
    close(g_engine_fd);
  __atomic_store_n(&h->shutdown_done, 1, __ATOMIC_RELEASE);
  futex_wake(&h->shutdown_done, INT32_MAX);
  syscall(SYS_exit, 0);
  return 0;
}
