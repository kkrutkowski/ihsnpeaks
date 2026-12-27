/*
 * lc_period.c — Single C translation unit bridging upstream ihsnpeaks into lc-qt.
 *
 * This is the "backend": it hosts BOTH the light-curve readout loaders AND the
 * multithreaded periodogram/spectrum generator, calling directly into upstream
 * process.h / aov.h / gb.h / bls.h main execution branches via sweep_observer_t.
 * All upstream header-only libraries with non-static definitions (fast_convert.h,
 * qfits.h, sds.h, fdist.h, convolution.h, kthread.h, ...) are compiled here
 * exactly once to avoid duplicate-symbol link errors.
 *
 * The phased model overlay (lc_compute_phased_model) lives in lc_model.c.
 */

#ifndef DEFAULT_MEASUREMENT_SIZE
#    define DEFAULT_MEASUREMENT_SIZE 24
#endif
#ifndef IHSNPEAKS_VERSION
#    define IHSNPEAKS_VERSION "v1.2.0-preview"
#endif

#include <pthread.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <sys/stat.h>
#include <unistd.h>

#include "lc_period.h"

/* kthread.h defines kt_forpool_t and pulls in params.h -> metadata.h -> scaling.h.
 * It must be included before process.h. */
#include <klib/kthread.h>
#include "cpu_scaling_cache.h"
#include "process.h"

/* ===================================================================================
 * Light-curve readout
 * =================================================================================== */

#define LC_MAX_READ_BUF (64U * 1024U * 1024U) /* 64 MB hard cap */

static buffer_t *alloc_read_buffer(uint32_t maxLen, size_t readBufSize) {
    buffer_t *buf = calloc(1, sizeof(buffer_t));
    if (!buf) return NULL;

    buf->len = maxLen;
    buf->spectrum = sdsempty();
    buf->outBuf = sdsempty();

    buf->x = malloc((size_t)maxLen * sizeof(double));
    buf->y = malloc((size_t)maxLen * sizeof(float));
    buf->dy = malloc((size_t)maxLen * sizeof(float));

    if (!buf->x || !buf->y || !buf->dy) goto fail;

    if (readBufSize > 0) {
        buf->readBuf = malloc(readBufSize);
        if (!buf->readBuf) goto fail;
        buf->readBufCap = readBufSize;
    }

    return buf;

fail:
    free(buf->x);
    free(buf->y);
    free(buf->dy);
    free(buf->readBuf);
    sdsfree(buf->spectrum);
    sdsfree(buf->outBuf);
    free(buf);
    return NULL;
}

static void free_read_buffer(buffer_t *buf) {
    if (!buf) return;
    free(buf->x);
    free(buf->y);
    free(buf->dy);
    free(buf->readBuf);
    sdsfree(buf->spectrum);
    sdsfree(buf->outBuf);
    free(buf);
}

static int finalize(buffer_t *buf, lc_data_t *out) {
    if (buf->n == 0) {
        free_read_buffer(buf);
        return -1;
    }
    out->n = buf->n;
    out->x = buf->x;
    out->y = buf->y;
    out->dy = buf->dy;
    out->magnitude = buf->magnitude;
    out->_buf = buf; /* keep shell for detrend */

    buf->x = NULL;
    buf->y = NULL;
    buf->dy = NULL;
    return 0;
}

int lc_load_dat(const char *path, lc_data_t *out) {
    memset(out, 0, sizeof(*out));

    struct stat st;
    if (stat(path, &st) != 0 || st.st_size <= 0) return -1;

    size_t fileSize = (size_t)st.st_size;
    size_t readBufSize = fileSize + 1;
    if (readBufSize > LC_MAX_READ_BUF) readBufSize = LC_MAX_READ_BUF;

    uint32_t maxLen = 0;
    FILE *fp = fopen(path, "rb");
    if (!fp) return -1;
    {
        char chunk[8192];
        size_t rd;
        while ((rd = fread(chunk, 1, sizeof(chunk), fp)) > 0) {
            for (size_t i = 0; i < rd; i++) {
                if (chunk[i] == '\n') maxLen++;
            }
        }
    }
    fclose(fp);
    if (maxLen < UINT32_MAX) maxLen++;

    buffer_t *buf = alloc_read_buffer(maxLen, readBufSize);
    if (!buf) return -1;

    read_dat(path, buf);
    return finalize(buf, out);
}

int lc_load_fits(const char *path, lc_data_t *out) {
    memset(out, 0, sizeof(*out));

    qfits_table *table = qfits_table_open(path, 1);
    if (!table) return -1;
    int nr = table->nr;
    qfits_table_close(table);

    if (nr <= 0) return -1;
    uint32_t maxLen = (uint32_t)nr;

    buffer_t *buf = alloc_read_buffer(maxLen, 0);
    if (!buf) return -1;

    read_fits(path, buf);
    return finalize(buf, out);
}

void lc_detrend(lc_data_t *data) {
    if (!data || data->n == 0 || !data->_buf) return;
    buffer_t *buf = (buffer_t *)data->_buf;

    buf->x = data->x;
    buf->y = data->y;
    buf->dy = data->dy;
    buf->n = data->n;

    double t0 = data->x[0];
    detrend_buffer_szego(buf, 0.001, 3, NORM_L2);

    for (unsigned int i = 0; i < data->n; i++) {
        data->x[i] += t0;
    }
    for (unsigned int i = 0; i < data->n; i++) {
        data->y[i] += buf->magnitude;
    }

    data->magnitude = buf->magnitude;

    buf->x = NULL;
    buf->y = NULL;
    buf->dy = NULL;
}

void lc_free(lc_data_t *data) {
    if (!data) return;
    if (data->_buf) {
        free_read_buffer((buffer_t *)data->_buf);
        data->_buf = NULL;
    }
    free(data->x);
    free(data->y);
    free(data->dy);
    data->x = NULL;
    data->y = NULL;
    data->dy = NULL;
    data->n = 0;
}

/* ===================================================================================
 * Ref-counted zero-copy NLL buffer for live JIT plotting & result handoff
 * =================================================================================== */

struct lc_nll_buf {
    _Atomic uint32_t refcount;
    uint32_t nfreq;
    double fmin;
    double fstep;
    float data[];
};

static lc_nll_buf_t *lc_nll_buf_alloc(uint32_t nfreq, double fmin, double fstep) {
    size_t elems = nfreq > 0U ? (size_t)nfreq : 1U;
    lc_nll_buf_t *buf = (lc_nll_buf_t *)calloc(1U, sizeof(lc_nll_buf_t) + elems * sizeof(float));
    if (!buf) return NULL;
    atomic_init(&buf->refcount, 1U);
    buf->nfreq = nfreq;
    buf->fmin = fmin;
    buf->fstep = fstep;
    return buf;
}

LC_API void lc_nll_buf_retain(lc_nll_buf_t *buf) {
    if (!buf) return;
    atomic_fetch_add_explicit(&buf->refcount, 1U, memory_order_relaxed);
}

LC_API void lc_nll_buf_release(lc_nll_buf_t *buf) {
    if (!buf) return;
    if (atomic_fetch_sub_explicit(&buf->refcount, 1U, memory_order_acq_rel) == 1U) {
        free(buf);
    }
}

LC_API const float *lc_nll_buf_data(const lc_nll_buf_t *buf) { return buf ? buf->data : NULL; }

LC_API uint32_t lc_nll_buf_nfreq(const lc_nll_buf_t *buf) { return buf ? buf->nfreq : 0U; }

LC_API double lc_nll_buf_fmin(const lc_nll_buf_t *buf) { return buf ? buf->fmin : 0.0; }

LC_API double lc_nll_buf_fstep(const lc_nll_buf_t *buf) { return buf ? buf->fstep : 1.0; }

/* ===================================================================================
 * Progress, cancellation & JIT block stream queue
 * =================================================================================== */

struct lc_progress {
    _Atomic uint32_t done;
    _Atomic uint32_t total;
    _Atomic int cancel;

    pthread_mutex_t stream_mtx;
    uint64_t generation;
    lc_nll_buf_t *live_buf;
    lc_block_range_t *pending;
    uint32_t pending_len;
    uint32_t pending_cap;
};

LC_API lc_progress_t *lc_progress_create(void) {
    lc_progress_t *p = (lc_progress_t *)calloc(1, sizeof(lc_progress_t));
    if (!p) return NULL;
    pthread_mutex_init(&p->stream_mtx, NULL);
    return p;
}

LC_API void lc_progress_destroy(lc_progress_t *p) {
    if (!p) return;
    pthread_mutex_lock(&p->stream_mtx);
    lc_nll_buf_t *old = p->live_buf;
    p->live_buf = NULL;
    free(p->pending);
    p->pending = NULL;
    p->pending_len = 0U;
    p->pending_cap = 0U;
    pthread_mutex_unlock(&p->stream_mtx);
    lc_nll_buf_release(old);
    pthread_mutex_destroy(&p->stream_mtx);
    free(p);
}

LC_API uint32_t lc_progress_done(lc_progress_t *p) { return p ? atomic_load_explicit(&p->done, memory_order_acquire) : 0U; }

LC_API uint32_t lc_progress_total(lc_progress_t *p) { return p ? atomic_load_explicit(&p->total, memory_order_acquire) : 0U; }

LC_API void lc_progress_request_cancel(lc_progress_t *p) {
    if (p) atomic_store_explicit(&p->cancel, 1, memory_order_release);
}

LC_API void lc_progress_reset(lc_progress_t *p) {
    if (!p) return;
    atomic_store_explicit(&p->done, 0U, memory_order_relaxed);
    atomic_store_explicit(&p->total, 0U, memory_order_relaxed);
    atomic_store_explicit(&p->cancel, 0, memory_order_release);
    pthread_mutex_lock(&p->stream_mtx);
    lc_nll_buf_t *old = p->live_buf;
    p->live_buf = NULL;
    p->pending_len = 0U;
    pthread_mutex_unlock(&p->stream_mtx);
    lc_nll_buf_release(old);
}

static void lc_progress_begin_stream(lc_progress_t *p, lc_nll_buf_t *buf) {
    if (!p) return;
    atomic_store_explicit(&p->done, 0U, memory_order_relaxed);
    atomic_store_explicit(&p->total, buf ? buf->nfreq : 0U, memory_order_release);
    pthread_mutex_lock(&p->stream_mtx);
    lc_nll_buf_t *old = p->live_buf;
    if (buf) lc_nll_buf_retain(buf);
    p->live_buf = buf;
    p->pending_len = 0U;
    ++p->generation;
    pthread_mutex_unlock(&p->stream_mtx);
    lc_nll_buf_release(old);
}

static void lc_progress_push_block(lc_progress_t *p, uint32_t begin, uint32_t count) {
    if (!p || count == 0U) return;
    pthread_mutex_lock(&p->stream_mtx);
    if (p->pending_len == p->pending_cap) {
        uint32_t next_cap = p->pending_cap ? (p->pending_cap * 2U) : 256U;
        lc_block_range_t *grown = (lc_block_range_t *)realloc(p->pending, (size_t)next_cap * sizeof(lc_block_range_t));
        if (!grown) {
            pthread_mutex_unlock(&p->stream_mtx);
            return;
        }
        p->pending = grown;
        p->pending_cap = next_cap;
    }
    p->pending[p->pending_len].begin = begin;
    p->pending[p->pending_len].count = count;
    ++p->pending_len;
    pthread_mutex_unlock(&p->stream_mtx);
}

LC_API uint32_t lc_progress_take_blocks(lc_progress_t *p, uint64_t *generation_out, lc_nll_buf_t **buf_out, lc_block_range_t *blocks_out,
                                        uint32_t max_blocks) {
    if (generation_out) *generation_out = 0ULL;
    if (buf_out) *buf_out = NULL;
    if (!p) return 0U;

    pthread_mutex_lock(&p->stream_mtx);
    if (generation_out) *generation_out = p->generation;
    if (buf_out && p->live_buf) {
        lc_nll_buf_retain(p->live_buf);
        *buf_out = p->live_buf;
    }
    uint32_t take = 0U;
    if (blocks_out && max_blocks > 0U && p->pending_len > 0U) {
        take = p->pending_len < max_blocks ? p->pending_len : max_blocks;
        memcpy(blocks_out, p->pending, (size_t)take * sizeof(lc_block_range_t));
        uint32_t rem = p->pending_len - take;
        if (rem > 0U) {
            memmove(p->pending, p->pending + take, (size_t)rem * sizeof(lc_block_range_t));
        }
        p->pending_len = rem;
    }
    pthread_mutex_unlock(&p->stream_mtx);
    return take;
}

static int lc_progress_is_cancelled(lc_progress_t *p) { return p ? atomic_load_explicit(&p->cancel, memory_order_relaxed) : 0; }

/* ===================================================================================
 * Upstream sweep_observer_t bridge (shared by IHS, AoV, GB, BLS)
 * =================================================================================== */

typedef struct {
    lc_nll_buf_t *live;
    lc_progress_t *progress;
} lc_sweep_obs_ctx_t;

static bool lc_observer_is_cancelled(void *ctx) {
    lc_sweep_obs_ctx_t *o = (lc_sweep_obs_ctx_t *)ctx;
    return o && o->progress && atomic_load_explicit(&o->progress->cancel, memory_order_relaxed) != 0;
}

static void lc_observer_on_block(void *ctx, uint32_t begin, uint32_t count, const float *values) {
    lc_sweep_obs_ctx_t *o = (lc_sweep_obs_ctx_t *)ctx;
    if (!o || !o->live || !values || count == 0U || begin >= o->live->nfreq) return;
    if (begin + count > o->live->nfreq) count = o->live->nfreq - begin;

    float *dst = o->live->data + begin;
    for (uint32_t k = 0; k < count; ++k) {
        float v = values[k];
        dst[k] = (float_is_finite_bits(v) && v > 0.0f) ? v : 0.0f;
    }

    if (o->progress) {
        lc_progress_push_block(o->progress, begin, count);
        atomic_fetch_add_explicit(&o->progress->done, count, memory_order_release);
    }
}

/* ===================================================================================
 * Periodogram computation & persistent context
 * =================================================================================== */

static int count_physical_cores(void) {
    FILE *fp = fopen("/proc/cpuinfo", "r");
    if (!fp) return (int)sysconf(_SC_NPROCESSORS_ONLN);
    char line[256];
    int phys_id = -1, core_id = -1;
    int count = 0;
    int seen[4096];
    int nseen = 0;
    while (fgets(line, sizeof(line), fp)) {
        if (strncmp(line, "physical id", 11) == 0) {
            phys_id = atoi(strchr(line, ':') + 1);
        } else if (strncmp(line, "core id", 7) == 0) {
            core_id = atoi(strchr(line, ':') + 1);
        } else if (line[0] == '\n' || line[0] == '\0') {
            if (phys_id >= 0 && core_id >= 0) {
                int key = phys_id * 1024 + core_id;
                int dup = 0;
                for (int j = 0; j < nseen; ++j) {
                    if (seen[j] == key) {
                        dup = 1;
                        break;
                    }
                }
                if (!dup && nseen < 4096) {
                    seen[nseen++] = key;
                    count++;
                }
            }
            phys_id = -1;
            core_id = -1;
        }
    }
    if (phys_id >= 0 && core_id >= 0) {
        int key = phys_id * 1024 + core_id;
        int dup = 0;
        for (int j = 0; j < nseen; ++j) {
            if (seen[j] == key) {
                dup = 1;
                break;
            }
        }
        if (!dup && nseen < 4096) count++;
    }
    fclose(fp);
    return count > 0 ? count : (int)sysconf(_SC_NPROCESSORS_ONLN);
}

LC_API void lc_periodogram_result_free(lc_periodogram_result_t *r) {
    if (!r) return;
    if (r->_nll_owner) {
        lc_nll_buf_release(r->_nll_owner);
        r->_nll_owner = NULL;
    } else {
        free(r->nll);
    }
    r->nll = NULL;
    r->nfreq = 0U;
    r->npeaks = 0;
}

struct lc_compute_ctx {
    int nthreads;
    int physical_cores;
    kt_forpool_t *pool;
    parameters params;
    buffer_t primary;
    int primary_allocated;
    int workers_allocated;
    uint32_t cached_maxLen;
    uint32_t cached_maxFreqCount;
    int cached_gridMode;
    int cached_nterms;
    int cached_periodogramMethod;
    float cached_fmax;
    float cached_fmin;
    float cached_oversampling;
    double cached_oversmoothing;
    int cached_nbins;
    int cached_method;
    int cached_statistic;
};

LC_API lc_compute_ctx_t *lc_compute_ctx_create(int nthreads) {
    cpu_scaling_apply_cached();

    lc_compute_ctx_t *ctx = (lc_compute_ctx_t *)calloc(1, sizeof(lc_compute_ctx_t));
    if (!ctx) return NULL;
    ctx->physical_cores = count_physical_cores();
    if (ctx->physical_cores < 1) ctx->physical_cores = 1;
    ctx->nthreads = nthreads > 0 ? nthreads : (int)sysconf(_SC_NPROCESSORS_ONLN);
    if (ctx->nthreads < 1) ctx->nthreads = 1;
    if (ctx->nthreads > 1) ctx->pool = (kt_forpool_t *)kt_forpool_init(ctx->nthreads, false);
    return ctx;
}

LC_API void lc_compute_ctx_destroy(lc_compute_ctx_t *ctx) {
    if (!ctx) return;
    if (ctx->pool) kt_forpool_destroy(ctx->pool);
    if (ctx->workers_allocated) {
        if (ctx->params.buffers) {
            for (int i = 0; i < ctx->params.nbuffers; ++i) {
                if (ctx->params.buffers[i]) {
                    free_buffer(ctx->params.buffers[i]);
                    free(ctx->params.buffers[i]);
                }
            }
            free(ctx->params.buffers);
            ctx->params.buffers = NULL;
        }
        ctx->params.nbuffers = 0;
    }
    if (ctx->primary_allocated) free_buffer(&ctx->primary);
    free_nufft_plan(&ctx->params);
    free(ctx->params.target);
    free_targets(&ctx->params.targets);
    free(ctx);
}

static int ctx_ensure_resources(lc_compute_ctx_t *ctx, uint32_t n, double time_span, const lc_periodogram_config_t *cfg) {
    int gridMode = (cfg->pswf == 21) ? NUFFT1_PSWF21 : NUFFT1_PSWF43;
    int nterms = cfg->nterms > 0 ? cfg->nterms : 3;
    int periMethod = (cfg->method == LC_SPEC_AOV) ? PERIODOGRAM_AOV : PERIODOGRAM_IHS;
    float fmax = cfg->fmax > 0.0 ? (float)cfg->fmax : 24.0f;
    float fmin = (float)cfg->fmin;
    float oversampling = cfg->oversampling > 0.0 ? (float)cfg->oversampling : 5.0f;
    double oversmoothing = cfg->oversmoothing;
    int nbins = cfg->nbins >= 0 ? cfg->nbins : 10;
    int statistic = (cfg->method == LC_SPEC_AOV && cfg->statistic == LC_STAT_RAW)
                        ? STATISTIC_RAW
                        : ((cfg->method == LC_SPEC_AOV) ? STATISTIC_BAYES : STATISTIC_RAW);

    bool need_rebuild = (ctx->cached_maxLen != n || ctx->cached_gridMode != gridMode || ctx->cached_nterms != nterms ||
                         ctx->cached_periodogramMethod != periMethod || ctx->cached_fmax != fmax || ctx->cached_fmin != fmin ||
                         ctx->cached_oversampling != oversampling || ctx->cached_oversmoothing != oversmoothing || ctx->cached_nbins != nbins ||
                         ctx->cached_method != (int)cfg->method || ctx->cached_statistic != statistic || !ctx->primary_allocated);

    if (!need_rebuild) return 0;

    if (ctx->workers_allocated) {
        if (ctx->params.buffers) {
            for (int i = 0; i < ctx->params.nbuffers; ++i) {
                if (ctx->params.buffers[i]) {
                    free_buffer(ctx->params.buffers[i]);
                    free(ctx->params.buffers[i]);
                }
            }
            free(ctx->params.buffers);
            ctx->params.buffers = NULL;
        }
        ctx->params.nbuffers = 0;
        ctx->workers_allocated = 0;
    }
    if (ctx->primary_allocated) {
        free_buffer(&ctx->primary);
        ctx->primary_allocated = 0;
    }
    free_nufft_plan(&ctx->params);
    free(ctx->params.target);
    ctx->params.target = NULL;
    free_targets(&ctx->params.targets);

    char arg0[] = "ihsnpeaks";
    char arg1[] = "lc.dat";
    char arg2[] = "24.0";
    char *fake_argv[3] = {arg0, arg1, arg2};
    ctx->params = init_parameters(3, fake_argv);

    ctx->params.nterms = nterms;
    ctx->params.npeaks = LC_MAX_PEAKS;
    ctx->params.oversamplingFactor = oversampling;
    ctx->params.fmin = fmin;
    ctx->params.fmax = fmax;
    ctx->params.gridMode = gridMode;
    ctx->params.gbAlpha = (float)oversmoothing;
    ctx->params.blsMinRelWidth = oversmoothing;
    ctx->params.blsMaxRelWidth = 0.5;
    ctx->params.blsWidthCount = nbins;
    ctx->params.periodogramMethod = periMethod;
    ctx->params.statistic = (statistic_type_t)statistic;
    ctx->params.mode = (cfg->method == LC_SPEC_GB || cfg->method == LC_SPEC_BLS) ? 5 : 0;
    if (cfg->method == LC_SPEC_GB) ctx->params.gbEvalMode = GB_EVAL_GBLS;
    if (cfg->method == LC_SPEC_BLS) ctx->params.gbEvalMode = GB_EVAL_BLS;

    ctx->params.maxLen = n;
    ctx->params.avgLen = n;
    ctx->params.maxTimeSpan = time_span;
    ctx->params.maxSize = 4096U;
    ctx->params.maxFreqCount = estimate_frequency_count(&ctx->params, time_span * sqrt(3.0));
    initialize_nufft_plan(&ctx->params, 0U);

    memset(&ctx->primary, 0, sizeof(ctx->primary));
    ctx->params.spectrum = 0; /* finalized NLL streams directly into live lc_nll_buf_t via sweepObserver */
    if (alloc_buffer(&ctx->primary, &ctx->params) != 0) return -1;
    ctx->primary_allocated = 1;

    ctx->params.nbuffers = ctx->nthreads;
    ctx->workers_allocated = 1;
    if (alloc_buffers(&ctx->params) != 0) return -1;
    for (int i = 0; i < ctx->params.nbuffers; ++i) {
        if (alloc_buffer(ctx->params.buffers[i], &ctx->params) != 0) return -1;
    }

    ctx->cached_maxLen = n;
    ctx->cached_maxFreqCount = ctx->params.maxFreqCount;
    ctx->cached_gridMode = gridMode;
    ctx->cached_nterms = nterms;
    ctx->cached_periodogramMethod = periMethod;
    ctx->cached_fmax = fmax;
    ctx->cached_fmin = fmin;
    ctx->cached_oversampling = oversampling;
    ctx->cached_oversmoothing = oversmoothing;
    ctx->cached_nbins = nbins;
    ctx->cached_method = (int)cfg->method;
    ctx->cached_statistic = statistic;
    return 0;
}

LC_API int lc_compute_periodogram_ctx(lc_compute_ctx_t *ctx, const lc_data_t *data, const lc_periodogram_config_t *cfg, lc_periodogram_result_t *out,
                                      lc_progress_t *progress) {
    if (!ctx || !data || data->n == 0U || !cfg || !out) return -1;
    memset(out, 0, sizeof(*out));
    lc_progress_reset(progress);

    uint32_t n = data->n;
    double time_span = (n > 1U) ? (data->x[n - 1] - data->x[0]) : 0.0;

    if (ctx_ensure_resources(ctx, n, time_span, cfg) != 0) return -1;

    parameters *params = &ctx->params;
    buffer_t *buf = &ctx->primary;

    params->oversamplingFactor = cfg->oversampling > 0.0 ? (float)cfg->oversampling : 5.0f;
    params->fmin = (float)cfg->fmin;
    params->fmax = cfg->fmax > 0.0 ? (float)cfg->fmax : 24.0f;
    params->gbAlpha = (float)cfg->oversmoothing;
    params->blsMinRelWidth = cfg->oversmoothing;
    params->blsWidthCount = cfg->nbins >= 0 ? cfg->nbins : 10;
    params->npeaks = LC_MAX_PEAKS;
    double threshold_cli = (cfg->peak_threshold > 0.0) ? cfg->peak_threshold : 8.0;
    params->threshold = (float)(threshold_cli * M_LN10);
    params->statistic = (cfg->method == LC_SPEC_AOV && cfg->statistic == LC_STAT_RAW)
                            ? STATISTIC_RAW
                            : ((cfg->method == LC_SPEC_AOV) ? STATISTIC_BAYES : STATISTIC_RAW);
    params->mode = (cfg->method == LC_SPEC_GB || cfg->method == LC_SPEC_BLS) ? 5 : 0;
    if (cfg->method == LC_SPEC_GB) params->gbEvalMode = GB_EVAL_GBLS;
    if (cfg->method == LC_SPEC_BLS) params->gbEvalMode = GB_EVAL_BLS;

    bool use_aov = (cfg->method == LC_SPEC_AOV);
    bool direct_grid = (cfg->method == LC_SPEC_GB || cfg->method == LC_SPEC_BLS);

    for (uint32_t i = 0; i < n; ++i) {
        buf->x[i] = data->x[i];
        buf->y[i] = data->y[i];
        buf->dy[i] = data->dy[i];
    }
    buf->n = n;
    buf->nPeaks = 0U;
    preprocess_buffer(buf, params->epsilon, params->detrend_degree, params->detrend_norm);
    resolve_target_method_and_statistic(buf, params);

    double grid_span = buffer_baseline_span(buf, params, use_aov);
    if (grid_span <= 0.0) grid_span = buf->x[buf->n - 1] - buf->x[0];
    if (grid_span <= 0.0) grid_span = buf->x[buf->n - 1];
    const eval_method_t *eval_method = eval_method_for_params(params);
    double fmin = effective_grid_fmin(params, grid_span);
    double fstep;
    if (mode_uses_direct_eval_grid(params->mode)) {
        fstep = eval_method->direct_frequency_step(buf->n, grid_span, params);
    } else {
        fstep = 1.0 / ((double)params->nterms * (double)params->oversamplingFactor * grid_span * 0.5);
    }
    double df = (grid_span > 0.0) ? (1.0 / grid_span) : 0.0;
    uint32_t nfreq = target_frequency_count(params, fmin, fstep);
    if (nfreq > buf->maxFreqCount) nfreq = buf->maxFreqCount;

    bool aov_valid = !use_aov || aov_target_has_dof(buf, params->nterms);
    bool threshold_valid = direct_grid || aov_valid;
    float threshold = threshold_valid ? (float)correct_threshold(params, buf) : INFINITY;

    lc_nll_buf_t *live = lc_nll_buf_alloc(nfreq, fmin, fstep);
    if (!live) return -1;
    lc_progress_begin_stream(progress, live);

    lc_sweep_obs_ctx_t obs_ctx = {.live = live, .progress = progress};
    sweep_observer_t obs = {
        .ctx = &obs_ctx,
        .is_cancelled = lc_observer_is_cancelled,
        .on_block = lc_observer_on_block,
        .max_slices = direct_grid ? 0U : (uint32_t)ctx->physical_cores,
    };
    params->sweepObserver = &obs;

    bool ok = false;
    kt_forpool_t *pool = ctx->pool;
    if (direct_grid) {
        ok = execute_direct_grid(buf, params, eval_method, pool, fmin, fstep, nfreq, threshold, threshold_valid, df, 6, true, false);
    } else if (use_aov) {
        ok = execute_aov_sweep_parallel(buf, params, pool, fmin, fstep, nfreq, threshold, df, true, false, false, 6);
        if (ok) aov_sort_peaks(buf->peaks, (int)buf->nPeaks, buf, params, df);
    } else {
        ok = execute_nufft_sweep_parallel(buf, params, pool, fmin, fstep, nfreq, threshold, threshold_valid, df, true, false, false, 6);
        if (ok) sortPeaks(buf->peaks, (int)buf->nPeaks, buf, params, df);
    }

    params->sweepObserver = NULL;

    if (lc_progress_is_cancelled(progress)) {
        out->nfreq = nfreq;
        out->fmin = fmin;
        out->fstep = fstep;
        out->nll = live->data;
        out->_nll_owner = live;
        out->npeaks = 0;
        return 1;
    }
    if (!ok) {
        lc_nll_buf_release(live);
        return -1;
    }

    out->nfreq = nfreq;
    out->fmin = fmin;
    out->fstep = fstep;
    out->nll = live->data;
    out->_nll_owner = live;
    int np = (int)buf->nPeaks;
    if (np > LC_MAX_PEAKS) np = LC_MAX_PEAKS;
    out->npeaks = np;
    for (int i = 0; i < np; ++i) {
        out->peaks[i].freq = buf->peaks[i].freq;
        out->peaks[i].nll = (float_is_finite_bits(buf->peaks[i].p) && buf->peaks[i].p > 0.0f) ? buf->peaks[i].p : 0.0f;
    }
    return 0;
}

LC_API int lc_compute_periodogram(const lc_data_t *data, const lc_periodogram_config_t *cfg, lc_periodogram_result_t *out, lc_progress_t *progress) {
    int nthreads = (cfg && cfg->nthreads > 0) ? cfg->nthreads : 0;
    lc_compute_ctx_t *ctx = lc_compute_ctx_create(nthreads);
    if (!ctx) return -1;
    int rc = lc_compute_periodogram_ctx(ctx, data, cfg, out, progress);
    lc_compute_ctx_destroy(ctx);
    return rc;
}

/* Phased model overlay — included here (single-TU) to avoid duplicate symbols from
 * upstream header-only libraries (sds.h, convolution.h) that have non-static defs. */
#include "lc_model.c"
