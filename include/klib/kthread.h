#include <limits.h>
#include <pthread.h>
#include <sched.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <unistd.h>

#include "../../src/params.h"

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

#if defined(__GLIBC__) || defined(__APPLE__)
void *kt_forpool_init(int n_threads, bool idle) {
    kt_forpool_t *fp;
    int i, rc;
    if (n_threads <= 0) return NULL;

#    if defined(__linux__)
    // Set the scheduling policy for the entire process (advisory)
    struct sched_param param;
    param.sched_priority = 0;
#        ifdef SCHED_IDLE
    if (idle) {
        if (sched_setscheduler(getpid(), SCHED_IDLE, &param) != 0) {
            perror("Warning: sched_setscheduler (SCHED_IDLE)");
        }
    }
#        endif
#        ifdef SCHED_BATCH
    if (!idle) {
        if (sched_setscheduler(getpid(), SCHED_BATCH, &param) != 0) {
            perror("Warning: sched_setscheduler (SCHED_BATCH)");
        }
    }
#        endif
#    else
    (void)idle;
#    endif

    // Initialize the thread pool
    fp = (kt_forpool_t *)calloc(1, sizeof(kt_forpool_t));
    if (!fp) return NULL;
    fp->n_threads = fp->n_pending = n_threads;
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

    // Create threads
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
#else  // Linux non-glibc
void *kt_forpool_init(int n_threads, bool idle) {
    kt_forpool_t *fp;
    int i, rc;
    if (n_threads <= 0) return NULL;
    fp = (kt_forpool_t *)calloc(1, sizeof(kt_forpool_t));
    if (!fp) return NULL;
    fp->n_threads = fp->n_pending = n_threads;
    fp->tid = (pthread_t *)calloc((size_t)fp->n_threads, sizeof(pthread_t));
    fp->w = (kto_worker_t *)calloc((size_t)fp->n_threads, sizeof(kto_worker_t));
    if (!fp->tid || !fp->w) {
        free(fp->w);
        free(fp->tid);
        free(fp);
        return NULL;
    }
    for (i = 0; i < fp->n_threads; ++i) fp->w[i].t = fp;
    if ((rc = pthread_mutex_init(&fp->mutex, 0)) != 0) {
        fprintf(stderr, "pthread_mutex_init: %s\n", strerror(rc));
        free(fp->w);
        free(fp->tid);
        free(fp);
        return NULL;
    }
    if ((rc = pthread_cond_init(&fp->cv_m, 0)) != 0) {
        fprintf(stderr, "pthread_cond_init: %s\n", strerror(rc));
        pthread_mutex_destroy(&fp->mutex);
        free(fp->w);
        free(fp->tid);
        free(fp);
        return NULL;
    }
    if ((rc = pthread_cond_init(&fp->cv_s, 0)) != 0) {
        fprintf(stderr, "pthread_cond_init: %s\n", strerror(rc));
        pthread_cond_destroy(&fp->cv_m);
        pthread_mutex_destroy(&fp->mutex);
        free(fp->w);
        free(fp->tid);
        free(fp);
        return NULL;
    }

    // Create threads with the appropriate scheduling policy (advisory)
    for (i = 0; i < fp->n_threads; ++i) {
        pthread_attr_t attr;
        bool use_attr = (pthread_attr_init(&attr) == 0);
        bool explicit_sched_ok = false;

        if (use_attr) {
#    ifdef SCHED_IDLE
            if (idle) {
                struct sched_param param;
                param.sched_priority = 0;
                if ((rc = pthread_attr_setschedpolicy(&attr, SCHED_IDLE)) != 0) {
                    fprintf(stderr, "Warning: pthread_attr_setschedpolicy (SCHED_IDLE): %s\n", strerror(rc));
                } else if ((rc = pthread_attr_setschedparam(&attr, &param)) != 0) {
                    fprintf(stderr, "Warning: pthread_attr_setschedparam (SCHED_IDLE): %s\n", strerror(rc));
                } else {
                    explicit_sched_ok = true;
                }
            }
#    else
            (void)idle;
#    endif
#    ifdef SCHED_BATCH
#        ifdef SCHED_IDLE
            else {
#        else
            if (!idle) {
#        endif
                struct sched_param param;
                param.sched_priority = 0;
                if ((rc = pthread_attr_setschedpolicy(&attr, SCHED_BATCH)) != 0) {
                    fprintf(stderr, "Warning: pthread_attr_setschedpolicy (SCHED_BATCH): %s\n", strerror(rc));
                } else if ((rc = pthread_attr_setschedparam(&attr, &param)) != 0) {
                    fprintf(stderr, "Warning: pthread_attr_setschedparam (SCHED_BATCH): %s\n", strerror(rc));
                } else {
                    explicit_sched_ok = true;
                }
            }
#    endif
            if (explicit_sched_ok) {
                if ((rc = pthread_attr_setinheritsched(&attr, PTHREAD_EXPLICIT_SCHED)) != 0) {
                    fprintf(stderr, "Warning: pthread_attr_setinheritsched: %s\n", strerror(rc));
                    explicit_sched_ok = false;
                }
            }
        }

        // Create the thread; fall back to default attributes if explicit scheduling is rejected
        rc = pthread_create(&fp->tid[i], (use_attr && explicit_sched_ok) ? &attr : NULL, kt_fp_worker, &fp->w[i]);
        if (rc != 0 && use_attr && explicit_sched_ok) {
            fprintf(stderr, "Warning: pthread_create with explicit sched failed (%s), retrying with default attributes\n", strerror(rc));
            rc = pthread_create(&fp->tid[i], NULL, kt_fp_worker, &fp->w[i]);
        }
        if (use_attr) pthread_attr_destroy(&attr);
        if (rc != 0) {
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
#endif

void kt_forpool_destroy(void *_fp) {
    kt_forpool_t *fp = (kt_forpool_t *)_fp;
    int i;
    if (!fp) return;
    pthread_mutex_lock(&fp->mutex);
    for (i = 0; i < fp->n_threads; ++i) fp->w[i].action = -1;
    pthread_cond_broadcast(&fp->cv_s);
    pthread_mutex_unlock(&fp->mutex);
    for (i = 0; i < fp->n_threads; ++i) pthread_join(fp->tid[i], 0);
    pthread_cond_destroy(&fp->cv_s);
    pthread_cond_destroy(&fp->cv_m);
    pthread_mutex_destroy(&fp->mutex);
    free(fp->w);
    free(fp->tid);
    free(fp);
}

void kt_forpool(void *_fp, void (*func)(void *, long, int), void *data, long n) {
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
