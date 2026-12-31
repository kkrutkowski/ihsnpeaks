#ifndef KLIB_KTHREAD_H
#define KLIB_KTHREAD_H

#include <limits.h>
#include <pthread.h>
#include <sched.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <unistd.h>

#if defined(__linux__)
#    include <sys/resource.h>
#    include <sys/syscall.h>
#elif defined(__APPLE__)
#    include <pthread/qos.h>
#endif

#include "../../src/params.h"

/*******************************************
 * Per-thread scheduling & nice primitives *
 *******************************************/

typedef enum {
    KT_POLICY_OTHER = 0, /* SCHED_OTHER: low wakeup latency (GPU offload feeders) */
    KT_POLICY_BATCH = 1, /* SCHED_BATCH: throughput compute workers (default) */
    KT_POLICY_IDLE = 2   /* SCHED_IDLE:  -i mode & opportunistic spare CPU workers */
} kt_sched_policy_t;

typedef enum {
    KT_NICE_DEFAULT = 0, /* main thread untouched */
    KT_NICE_4 = 4,       /* +3 steps (~28x CFS weight vs 19): multi-GPU critical tier */
    KT_NICE_9 = 9,       /* +2 steps (~9x CFS weight vs 19):  offload w/ hybrid spares */
    KT_NICE_14 = 14,     /* +1 step  (~3x CFS weight vs 19):  default offload tier */
    KT_NICE_19 = 19      /* baseline compute worker (default SCHED_BATCH) */
} kt_nice_level_t;

typedef struct {
    kt_sched_policy_t policy;
    int nice_val; /* 0, 4, 9, 14, 19 (ignored for KT_POLICY_IDLE) */
} kt_thread_sched_t;

static inline kt_thread_sched_t kt_sched_batch(int nice_val) {
    if (nice_val < 0) nice_val = 0;
    if (nice_val > 19) nice_val = 19;
    kt_thread_sched_t s = {.policy = KT_POLICY_BATCH, .nice_val = nice_val};
    return s;
}

static inline kt_thread_sched_t kt_sched_other(int nice_val) {
    if (nice_val < 0) nice_val = 0;
    if (nice_val > 19) nice_val = 19;
    kt_thread_sched_t s = {.policy = KT_POLICY_OTHER, .nice_val = nice_val};
    return s;
}

static inline kt_thread_sched_t kt_sched_idle(void) {
    kt_thread_sched_t s = {.policy = KT_POLICY_IDLE, .nice_val = KT_NICE_19};
    return s;
}

static inline const char *kt_sched_policy_name(kt_sched_policy_t policy) {
    switch (policy) {
        case KT_POLICY_OTHER:
            return "SCHED_OTHER";
        case KT_POLICY_BATCH:
            return "SCHED_BATCH";
        case KT_POLICY_IDLE:
            return "SCHED_IDLE";
        default:
            return "UNKNOWN";
    }
}

#if defined(__linux__)
/* Local ABI-matched sched_attr to avoid glibc/musl <linux/sched/types.h> conflicts. */
struct kt_linux_sched_attr {
    uint32_t size;
    uint32_t sched_policy;
    uint64_t sched_flags;
    int32_t sched_nice;
    uint32_t sched_priority;
    uint64_t sched_runtime;
    uint64_t sched_deadline;
    uint64_t sched_period;
    uint32_t sched_util_min;
    uint32_t sched_util_max;
};
#endif

/* Apply scheduling policy and nice value to the CALLING thread only.
 * Never mutates the main thread / process-wide priority so unprivileged child
 * threads can independently drop from nice 0 to any target tier (4/9/14/19/IDLE).
 * Advisory: returns 0 on success, -1 if denied by the OS/sandbox. */
static inline int kt_apply_thread_sched(kt_thread_sched_t sched) {
#if defined(__linux__)
    int os_policy = SCHED_OTHER;
    int nice_val = sched.nice_val;
    if (nice_val < 0) nice_val = 0;
    if (nice_val > 19) nice_val = 19;

    if (sched.policy == KT_POLICY_IDLE) {
#    ifdef SCHED_IDLE
        os_policy = SCHED_IDLE;
        nice_val = KT_NICE_19;
#    else
        os_policy = SCHED_OTHER;
        nice_val = KT_NICE_19;
#    endif
    } else if (sched.policy == KT_POLICY_BATCH) {
#    ifdef SCHED_BATCH
        os_policy = SCHED_BATCH;
#    else
        os_policy = SCHED_OTHER;
#    endif
    } else {
        os_policy = SCHED_OTHER;
    }

#    ifdef SYS_sched_setattr
    struct kt_linux_sched_attr attr;
    memset(&attr, 0, sizeof(attr));
    attr.size = (uint32_t)sizeof(attr);
    attr.sched_policy = (uint32_t)os_policy;
    attr.sched_nice = (int32_t)((sched.policy == KT_POLICY_IDLE) ? 0 : nice_val);
    if (syscall(SYS_sched_setattr, (pid_t)0, &attr, (unsigned int)0) == 0) {
        /* Linux ignores attr.sched_nice for SCHED_IDLE, leaving static nice=0 in /proc
         * (which makes htop/top display NI=0). Also set nice=19 via setpriority() so
         * the thread keeps SCHED_IDLE kernel priority AND cleanly reports NI=19 / PRI=39. */
        if (sched.policy == KT_POLICY_IDLE) {
            (void)setpriority(PRIO_PROCESS, 0, KT_NICE_19);
        }
        return 0;
    }
#    endif

    /* Fallback for older kernels or seccomp filters blocking sched_setattr.
     * On Linux, pid=0 in both sched_setscheduler and setpriority(PRIO_PROCESS)
     * targets the calling kernel thread (TID) only. */
    struct sched_param param;
    memset(&param, 0, sizeof(param));
    int rc_pol = sched_setscheduler(0, os_policy, &param);
    int rc_nice = setpriority(PRIO_PROCESS, 0, nice_val);
    return (rc_pol == 0 && rc_nice == 0) ? 0 : -1;
#elif defined(__APPLE__)
    qos_class_t qos = QOS_CLASS_DEFAULT;
    int rel = 0;
    if (sched.policy == KT_POLICY_IDLE) {
        qos = QOS_CLASS_BACKGROUND;
        rel = -15;
    } else if (sched.nice_val >= KT_NICE_19) {
        qos = QOS_CLASS_BACKGROUND;
        rel = 0;
    } else if (sched.nice_val >= KT_NICE_14) {
        qos = QOS_CLASS_UTILITY;
        rel = 0;
    } else {
        qos = QOS_CLASS_DEFAULT;
        rel = 0;
    }
    return pthread_set_qos_class_self_np(qos, rel) == 0 ? 0 : -1;
#else
    (void)sched;
    return 0;
#endif
}

/***************************
 * kt_for with thread pool *
 ***************************/

struct kt_forpool_t;

typedef struct {
    struct kt_forpool_t *t;
    long i;
    int action;
} kto_worker_t;

typedef struct kt_forpool_t {
    int n_threads, n_pending;
    long n;
    pthread_t *tid;
    kto_worker_t *w;
    void (*func)(void *, long, int);
    void *data;
    pthread_mutex_t mutex;
    pthread_cond_t cv_m, cv_s;
    kt_thread_sched_t sched;
    void (*thread_init)(void *, int);
    void *thread_init_ctx;
    void *aux_cache;
    void (*aux_cache_free)(void *);
} kt_forpool_t;

static inline long kt_fp_steal_work(kt_forpool_t *t) {
    int i, min_i = -1;
    long k, min = LONG_MAX;
    for (i = 0; i < t->n_threads; ++i) {
        long cur = __atomic_load_n(&t->w[i].i, __ATOMIC_RELAXED);
        if (min > cur) min = cur, min_i = i;
    }
    if (min_i < 0) return -1;
    k = __sync_fetch_and_add(&t->w[min_i].i, t->n_threads);
    return k >= t->n ? -1 : k;
}

static void *kt_fp_worker(void *data) {
    kto_worker_t *w = (kto_worker_t *)data;
    kt_forpool_t *fp = w->t;
    int tid = (int)(w - fp->w);
    (void)kt_apply_thread_sched(fp->sched);
    if (fp->thread_init) fp->thread_init(fp->thread_init_ctx, tid);
    for (;;) {
        long i;
        int action;
        pthread_mutex_lock(&fp->mutex);
        if (--fp->n_pending == 0) pthread_cond_signal(&fp->cv_m);
        w->action = 0;
        while (w->action == 0) pthread_cond_wait(&fp->cv_s, &fp->mutex);
        action = w->action;
        pthread_mutex_unlock(&fp->mutex);
        if (action < 0) break;
        for (;;) {  // process jobs allocated to this worker
            i = __sync_fetch_and_add(&w->i, fp->n_threads);
            if (i >= fp->n) break;
            fp->func(fp->data, i, w - fp->w);
        }
        while ((i = kt_fp_steal_work(fp)) >= 0)  // steal jobs allocated to other workers
            fp->func(fp->data, i, w - fp->w);
    }
    pthread_exit(0);
}

static void kt_forpool_abort_partial(kt_forpool_t *fp, int created) {
    if (created > 0) {
        pthread_mutex_lock(&fp->mutex);
        fp->n_pending -= (fp->n_threads - created);
        while (fp->n_pending > 0) pthread_cond_wait(&fp->cv_m, &fp->mutex);
        for (int j = 0; j < created; ++j) fp->w[j].action = -1;
        pthread_cond_broadcast(&fp->cv_s);
        pthread_mutex_unlock(&fp->mutex);
        for (int j = 0; j < created; ++j) pthread_join(fp->tid[j], 0);
    }
    pthread_cond_destroy(&fp->cv_s);
    pthread_cond_destroy(&fp->cv_m);
    pthread_mutex_destroy(&fp->mutex);
    free(fp->w);
    free(fp->tid);
    free(fp);
}

static inline void *kt_forpool_init_ex2(int n_threads, kt_thread_sched_t sched, void (*thread_init)(void *, int), void *thread_init_ctx) {
    kt_forpool_t *fp;
    int i, rc;
    if (n_threads <= 0) return NULL;

    fp = (kt_forpool_t *)calloc(1, sizeof(kt_forpool_t));
    if (!fp) return NULL;
    fp->n_threads = fp->n_pending = n_threads;
    fp->sched = sched;
    fp->thread_init = thread_init;
    fp->thread_init_ctx = thread_init_ctx;
    fp->tid = (pthread_t *)calloc((size_t)fp->n_threads, sizeof(pthread_t));
    fp->w = (kto_worker_t *)calloc((size_t)fp->n_threads, sizeof(kto_worker_t));
    if (!fp->tid || !fp->w) {
        free(fp->w);
        free(fp->tid);
        free(fp);
        return NULL;
    }
    for (i = 0; i < fp->n_threads; ++i) fp->w[i].t = fp;
    if ((rc = pthread_mutex_init(&fp->mutex, NULL)) != 0) {
        fprintf(stderr, "pthread_mutex_init: %s\n", strerror(rc));
        free(fp->w);
        free(fp->tid);
        free(fp);
        return NULL;
    }
    if ((rc = pthread_cond_init(&fp->cv_m, NULL)) != 0) {
        fprintf(stderr, "pthread_cond_init: %s\n", strerror(rc));
        pthread_mutex_destroy(&fp->mutex);
        free(fp->w);
        free(fp->tid);
        free(fp);
        return NULL;
    }
    if ((rc = pthread_cond_init(&fp->cv_s, NULL)) != 0) {
        fprintf(stderr, "pthread_cond_init: %s\n", strerror(rc));
        pthread_cond_destroy(&fp->cv_m);
        pthread_mutex_destroy(&fp->mutex);
        free(fp->w);
        free(fp->tid);
        free(fp);
        return NULL;
    }

    for (i = 0; i < fp->n_threads; ++i) {
        if ((rc = pthread_create(&fp->tid[i], NULL, kt_fp_worker, &fp->w[i])) != 0) {
            fprintf(stderr, "pthread_create: %s\n", strerror(rc));
            kt_forpool_abort_partial(fp, i);
            return NULL;
        }
    }

    pthread_mutex_lock(&fp->mutex);
    while (fp->n_pending) pthread_cond_wait(&fp->cv_m, &fp->mutex);
    pthread_mutex_unlock(&fp->mutex);
    return fp;
}

static inline void *kt_forpool_init_ex(int n_threads, kt_thread_sched_t sched) { return kt_forpool_init_ex2(n_threads, sched, NULL, NULL); }

static inline void *kt_forpool_init(int n_threads, bool idle) { return kt_forpool_init_ex(n_threads, idle ? kt_sched_idle() : kt_sched_batch(KT_NICE_19)); }

static inline void kt_forpool_destroy(void *_fp) {
    kt_forpool_t *fp = (kt_forpool_t *)_fp;
    int i;
    if (!fp) return;
    pthread_mutex_lock(&fp->mutex);
    for (i = 0; i < fp->n_threads; ++i) fp->w[i].action = -1;
    pthread_cond_broadcast(&fp->cv_s);
    pthread_mutex_unlock(&fp->mutex);
    for (i = 0; i < fp->n_threads; ++i) pthread_join(fp->tid[i], 0);
    if (fp->aux_cache && fp->aux_cache_free) {
        fp->aux_cache_free(fp->aux_cache);
        fp->aux_cache = NULL;
    }
    pthread_cond_destroy(&fp->cv_s);
    pthread_cond_destroy(&fp->cv_m);
    pthread_mutex_destroy(&fp->mutex);
    free(fp->w);
    free(fp->tid);
    free(fp);
}

static inline void kt_forpool(void *_fp, void (*func)(void *, long, int), void *data, long n) {
    kt_forpool_t *fp = (kt_forpool_t *)_fp;
    long i;
    if (fp && fp->n_threads > 1) {
        pthread_mutex_lock(&fp->mutex);
        fp->n = n, fp->func = func, fp->data = data, fp->n_pending = fp->n_threads;
        for (i = 0; i < fp->n_threads; ++i) fp->w[i].i = i, fp->w[i].action = 1;
        pthread_cond_broadcast(&fp->cv_s);
        while (fp->n_pending) {
            pthread_cond_wait(&fp->cv_m, &fp->mutex);
        };
        pthread_mutex_unlock(&fp->mutex);
    } else
        for (i = 0; i < n; ++i) func(data, i, 0);
}

#endif  // KLIB_KTHREAD_H
