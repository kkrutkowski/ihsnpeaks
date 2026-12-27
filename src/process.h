#ifndef PROCESS_H
#define PROCESS_H

#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "params.h"
#include "utils/readout.h"

#include "utils/simd.h"
#include "utils/strings.h"
#include "utils/trig.h"

static inline bool execute_nufft_sweep_range(buffer_t *buffer, parameters *params, double fmin, double fstep, uint32_t nfreq, uint32_t emit_core_begin,
                                             uint32_t emit_core_end, uint32_t global_base) {
    if (!buffer_ensure_power(buffer, (size_t)nfreq + 1U)) return false;
    memset(buffer->power, 0, ((size_t)nfreq + 1U) * sizeof(float));
    const sweep_observer_t *obs = params->sweepObserver;

    const bool corrected = (target_statistic(buffer, params) == STATISTIC_CORRECTED);
    const double n_eff = periodogram_wilkie_n_eff(buffer);
    float n_inv = (n_eff > 0.0 && double_is_finite_bits(n_eff)) ? (float)(1.0 / n_eff) : 0.0f;
    if (!(n_inv > 0.0f) || !float_is_finite_bits(n_inv)) n_inv = 0.0f;
    const bool use_corrected = corrected && (n_inv > 0.0f);

    if (nufft1_workspace_get_active_mpoints(buffer->nufftWorkspace) != (int)buffer->n) {
        nufft1_precompute(buffer->nufftWorkspace, buffer->x, (int)buffer->n, fstep);
    }

    const uint32_t block_len = buffer->activeOutputLen;
    if (block_len == 0U || !buffer->blockAcc || !buffer->blockReal || !buffer->blockImag) return false;

    const size_t num_blocks = ((size_t)nfreq + (size_t)block_len - 1U) / (size_t)block_len;
    const bool deferred = nufft1_workspace_slots_ok(buffer->nufftWorkspace) != 0;
    const int exec_mode = deferred ? NUFFT1_OUT_SLOTS_RAW : NUFFT1_OUT_NATURAL;
    const float *deconv = nufft1_deconv(params->nufftPlan);
    const float *slot_dec = deferred ? nufft1_slot_deconv(params->nufftPlan) : NULL;
    if (!deconv || (deferred && !slot_dec)) return false;

    VEC *acc = (VEC *)buffer->blockAcc;
    VEC *out_r = (VEC *)buffer->blockReal;
    VEC *out_i = (VEC *)buffer->blockImag;

    for (size_t block_base = 0; block_base < num_blocks; block_base += (size_t)VEC_LEN) {
        if (__builtin_expect(obs != NULL && obs->is_cancelled != NULL && obs->is_cancelled(obs->ctx), 0)) {
            return false;
        }
        const size_t rem_blocks = num_blocks - block_base;
        const int active_lanes = (rem_blocks < (size_t)VEC_LEN) ? (int)rem_blocks : VEC_LEN;
        const uint32_t base = (uint32_t)(block_base * (size_t)block_len);
        const int total_remaining = (int)(nfreq - base);

        memset(acc, 0, (size_t)block_len * sizeof(VEC));

        const bool wilkie_in_slots = use_corrected && (buffer->terms >= 2U || !deferred);
        for (uint32_t t = 0; t < buffer->terms; ++t) {
            nufft1_execute_breadth(buffer->nufftWorkspace, buffer->x, buffer->wy, fmin, (int)block_len, (int)block_base, (int)(t + 1U), exec_mode,
                                   buffer->blockReal, buffer->blockImag);
            if (wilkie_in_slots) {
                if (deferred) {
                    for (uint32_t s = 0; s < block_len; ++s) {
                        const vecf_data sd = SET_VEC(slot_dec[s]).data;
                        const VEC q = {.data = (out_r[s].data * out_r[s].data + out_i[s].data * out_i[s].data) * (sd * sd)};
                        const VEC corr = correctPower(q, n_inv);
                        acc[s].data += corr.data;
                    }
                } else {
                    for (uint32_t s = 0; s < block_len; ++s) {
                        const VEC q = {.data = out_r[s].data * out_r[s].data + out_i[s].data * out_i[s].data};
                        const VEC corr = correctPower(q, n_inv);
                        acc[s].data += corr.data;
                    }
                }
            } else {
                for (uint32_t s = 0; s < block_len; ++s) {
                    acc[s].data += out_r[s].data * out_r[s].data + out_i[s].data * out_i[s].data;
                }
            }
        }

        if (deferred) {
            nufft1_finish_slots_breadth(buffer->nufftWorkspace, buffer->blockAcc, buffer->power + base, (int)block_len, active_lanes, total_remaining);
            if (!wilkie_in_slots) {
                for (int v = 0; v < active_lanes; ++v) {
                    const uint32_t lane_base = base + (uint32_t)v * block_len;
                    if (lane_base >= nfreq) break;
                    uint32_t count_v = block_len;
                    if (lane_base + count_v > nfreq) count_v = nfreq - lane_base;
                    float *dst = buffer->power + lane_base;
                    uint32_t k = 0;
                    uint32_t n_vec = count_v - (count_v % (uint32_t)VEC_LEN);
                    if (use_corrected) {
                        for (; k < n_vec; k += (uint32_t)VEC_LEN) {
                            VEC d = load_vecf_u(deconv + k);
                            VEC p = load_vecf_u(dst + k);
                            VEC q = {.data = p.data * (d.data * d.data)};
                            store_vecf_u(dst + k, correctPower(q, n_inv));
                        }
                        for (; k < count_v; ++k) {
                            float d = deconv[k];
                            dst[k] = correct_power_scalar(dst[k] * (d * d), n_inv);
                        }
                    } else {
                        for (; k < n_vec; k += (uint32_t)VEC_LEN) {
                            VEC d = load_vecf_u(deconv + k);
                            VEC p = load_vecf_u(dst + k);
                            store_vecf_u(dst + k, (VEC){.data = p.data * (d.data * d.data)});
                        }
                        for (; k < count_v; ++k) {
                            float d = deconv[k];
                            dst[k] *= d * d;
                        }
                    }
                }
            }
        } else {
            for (int v = 0; v < active_lanes; ++v) {
                const uint32_t lane_base = base + (uint32_t)v * block_len;
                if (lane_base >= nfreq) break;
                uint32_t count_v = block_len;
                if (lane_base + count_v > nfreq) count_v = nfreq - lane_base;
                float *dst = buffer->power + lane_base;
                for (uint32_t k = 0; k < count_v; ++k) dst[k] = acc[k].values[v];
            }
        }

        if (__builtin_expect(obs != NULL && obs->on_block != NULL, 0)) {
            float *tmp_nll = buffer->blockReal;
            for (int v = 0; v < active_lanes; ++v) {
                const uint32_t lane_base = base + (uint32_t)v * block_len;
                if (lane_base >= nfreq) break;
                uint32_t count_v = block_len;
                if (lane_base + count_v > nfreq) count_v = nfreq - lane_base;
                uint32_t lo = lane_base > emit_core_begin ? lane_base : emit_core_begin;
                uint32_t hi = (lane_base + count_v) < emit_core_end ? (lane_base + count_v) : emit_core_end;
                if (lo < hi) {
                    uint32_t cnt = hi - lo;
                    const float *src = buffer->power + lo;
                    for (uint32_t k = 0; k < cnt; ++k) {
                        tmp_nll[k] = (float)correct_ihs_res((double)src[k], params->nterms);
                    }
                    obs->on_block(obs->ctx, global_base + lo, cnt, tmp_nll);
                }
            }
        }
    }
    return true;
}

static inline bool execute_nufft_sweep(buffer_t *buffer, parameters *params, double fmin, double fstep, uint32_t nfreq) {
    return execute_nufft_sweep_range(buffer, params, fmin, fstep, nfreq, 0U, nfreq, 0U);
}

// ======================== Peak Merge Utilities ========================

/* Three-point parabola over raw grid values.  Callers evaluate it per interior
 * grid point but only *use* the result for local maxima that clear the detection
 * threshold (or for the explicit all-local-peaks modes); it is never applied to
 * the whole grid.  Keep it that way - see the "Peak scan semantics" bullet in
 * AGENTS.md. */
static inline bool quadratic_peak_position(double freq, double fstep, float left, float center, float right, float oversampling, double *peak_freq,
                                           float *peak_magnitude) {
    if (!float_is_finite_bits(left) || !float_is_finite_bits(center) || !float_is_finite_bits(right)) return false;
    *peak_freq = freq;
    *peak_magnitude = center;
    if (oversampling < 3.0f) return true;

    double x0 = freq - fstep;
    double x1 = freq;
    double x2 = freq + fstep;
    double slope01 = ((double)center - (double)left) / (x1 - x0);
    double slope12 = ((double)right - (double)center) / (x2 - x1);
    double curvature = (slope12 - slope01) / (x2 - x0);
    if (curvature == 0.0) return true;

    double linear = slope01 - curvature * (x0 + x1);
    double vx = -linear / (2.0 * curvature);
    double vy = (double)left + slope01 * (vx - x0) + curvature * (vx - x0) * (vx - x1);
    float vyf = (float)vy;
    if (double_is_finite_bits(vx) && float_is_finite_bits(vyf) && vx >= x0 && vx <= x2) {
        *peak_freq = vx;
        *peak_magnitude = vyf;
    }
    return true;
}

static inline float direct_merge_rank(const parameters *params, const eval_method_t *method, const peak_t *peak) {
    return mode_defers_peak_evaluation(params->mode) ? peak->p : eval_peak_rank(method, peak);
}

static inline void direct_merge_peak_stable(peak_t *dst, uint32_t *dst_count, int max_peaks, const peak_t *peak, const parameters *params,
                                            const eval_method_t *method) {
    if (max_peaks <= 0 || !peak) return;
    float rank = direct_merge_rank(params, method, peak);
    if (!float_is_finite_bits(rank)) return;
    uint32_t count = *dst_count;
    if (count >= (uint32_t)max_peaks) {
        float last_rank = direct_merge_rank(params, method, &dst[max_peaks - 1]);
        if (rank <= last_rank) return;
    }

    uint32_t idx = count;
    while (idx > 0U && rank > direct_merge_rank(params, method, &dst[idx - 1U])) {
        --idx;
    }
    if (count < (uint32_t)max_peaks) {
        ++count;
        *dst_count = count;
    }
    for (uint32_t i = count - 1U; i > idx; --i) dst[i] = dst[i - 1U];
    if (idx < (uint32_t)max_peaks) dst[idx] = *peak;
}

// ======================== Frequency Range Slicing (Parallel Sweep) ========================
// Divides [fmin, fmax] into N contiguous sub-ranges (one per thread).
// Each worker runs the unmodified serial sweep on its sub-range, then results are merged.
// Adjacent sub-ranges overlap by exactly 1 frequency for seamless peak detection.
// Minor FP differences vs full serial (lower accumulated ladder error per worker).

typedef struct {
    uint32_t core_start;   // global disjoint start index owned by this worker
    uint32_t core_end;     // global disjoint end index (exclusive) owned by this worker
    uint32_t freq_start;   // global sweep start (core_start - 1 when scan_peaks && core_start > 0)
    uint32_t slice_nfreq;  // frequencies swept by this worker
    int buffer_idx;        // index into params->buffers
    int status;
    bool power_direct;  // worker wrote its disjoint slice directly into primary->power
} freq_slice_workset_t;

typedef struct {
    buffer_t *primary;
    parameters *params;
    double fmin;
    double fstep;
    uint32_t nfreq;
    freq_slice_workset_t *worksets;
    float threshold;
    bool threshold_valid;
    double df;
    bool scan_peaks;
    bool write_spectrum;
    bool store_power;
    int precision;
    float aov_ref_ws, aov_ref_ymean, aov_ref_yws, aov_ref_chi2_ref;
} freq_slice_context_t;

static inline void init_freq_slice_worksets(freq_slice_workset_t *worksets, uint32_t nworksets, uint32_t nfreq, bool scan_peaks) {
    for (uint32_t w = 0; w < nworksets; ++w) {
        uint32_t c_start = (uint32_t)(((uint64_t)w * (uint64_t)nfreq) / (uint64_t)nworksets);
        uint32_t c_end = (uint32_t)(((uint64_t)(w + 1U) * (uint64_t)nfreq) / (uint64_t)nworksets);
        uint32_t s_start = c_start;
        uint32_t s_end = c_end;
        if (scan_peaks && c_end > c_start) {
            if (s_start > 0U) s_start -= 1U;
            if (s_end < nfreq) s_end += 1U;
        }
        worksets[w].core_start = c_start;
        worksets[w].core_end = c_end;
        worksets[w].freq_start = s_start;
        worksets[w].slice_nfreq = s_end - s_start;
        worksets[w].status = -1;
        worksets[w].power_direct = false;
    }
}

static inline void freq_slice_ihs_worker(void *data, long i, int thread_id) {
    (void)thread_id;
    freq_slice_context_t *ctx = (freq_slice_context_t *)data;
    freq_slice_workset_t *work = &ctx->worksets[i];
    buffer_t *buf = ctx->params->buffers[i];
    buffer_t *primary = ctx->primary;

    work->buffer_idx = (int)i;

    if (work->slice_nfreq == 0) {
        work->status = 0;
        return;
    }

    // Save worker's own allocations before sharing primary's data pointers
    double *own_x = buf->x;
    float *own_y = buf->y;
    float *own_dy = buf->dy;
    float *own_wy = buf->wy;

    // Sync worker buffer metadata from primary (all buffers share params->nufftPlan)
    buf->n = primary->n;
    buf->paddedLen = primary->paddedLen;
    buf->terms = primary->terms;
    buf->neff = primary->neff;
    buf->amp_neff = primary->amp_neff;
    buf->x = primary->x;
    buf->y = primary->y;
    buf->dy = primary->dy;
    buf->wy = primary->wy;
    buf->activeGridLen = primary->activeGridLen;
    buf->activeOutputLen = primary->activeOutputLen;
    buf->hasResolvedTargetConfig = primary->hasResolvedTargetConfig;
    buf->resolvedUseAov = primary->resolvedUseAov;
    buf->resolvedStatistic = primary->resolvedStatistic;

    nufft1_workspace_copy_precomputed(buf->nufftWorkspace, primary->nufftWorkspace);

    // Run serial IHS sweep on this worker's frequency sub-range
    double slice_fmin = ctx->fmin + (double)work->freq_start * ctx->fstep;
    if (!execute_nufft_sweep_range(buf, ctx->params, slice_fmin, ctx->fstep, work->slice_nfreq, work->core_start - work->freq_start,
                                   work->core_end - work->freq_start, work->freq_start)) {
        work->status = -1;
        buf->x = own_x;
        buf->y = own_y;
        buf->dy = own_dy;
        buf->wy = own_wy;
        return;
    }
    work->status = 0;

    // Per-slice peak finding (2-freq overlap guarantees every interior index in [1, nfreq-2] is checked once)
    if (ctx->scan_peaks) {
        buf->nPeaks = 0;
        bool eval_all = ctx->threshold_valid && mode_evaluates_all_local_peaks(ctx->params->mode);
        for (uint32_t j = 1; j + 1 < work->slice_nfreq; ++j) {
            float left = buf->power[j - 1], center = buf->power[j], right = buf->power[j + 1];
            if (center > left && center > right && (center > ctx->threshold || eval_all)) {
                double freq = slice_fmin + (double)j * ctx->fstep;
                double peak_freq = freq;
                float peak_mag = center;
                if (!quadratic_peak_position(freq, ctx->fstep, left, center, right, ctx->params->oversamplingFactor, &peak_freq, &peak_mag)) continue;
                append_peak(buf, ctx->params, peak_freq, peak_mag, ctx->df);
            }
        }
    }

    // Per-slice spectrum output: emit only disjoint [core_start, core_end)
    if (ctx->write_spectrum) {
        sdsclear(buf->spectrum);
        uint32_t emit_begin = work->core_start - work->freq_start;
        uint32_t emit_end = work->core_end - work->freq_start;
        for (uint32_t j = emit_begin; j < emit_end; ++j) {
            double freq = slice_fmin + (double)j * ctx->fstep;
            float magnitude = correct_ihs_res(buf->power[j], ctx->params->nterms);
            if (!float_is_finite_bits(magnitude)) magnitude = 0.0f;
            char sb[64];
            appendFreq(freq, magnitude, ctx->precision, ctx->params->outputPeriod, &buf->spectrum, sb);
        }
    }

    // Restore worker's own pointers so free_buffer doesn't free primary's data
    buf->x = own_x;
    buf->y = own_y;
    buf->dy = own_dy;
    buf->wy = own_wy;
}

static inline bool execute_nufft_sweep_parallel(buffer_t *buffer, parameters *params, kt_forpool_t *pool, double fmin, double fstep, uint32_t nfreq,
                                                float threshold, bool threshold_valid, double df, bool scan_peaks, bool write_spectrum, bool store_power,
                                                int precision) {
    if (nfreq == 0) return true;
    int nthreads = (pool && params->buffers && params->nbuffers >= pool->n_threads) ? pool->n_threads : 1;
    if (params->sweepObserver && params->sweepObserver->max_slices > 0U && (uint32_t)nthreads > params->sweepObserver->max_slices) {
        nthreads = (int)params->sweepObserver->max_slices;
    }
    uint32_t nworksets = (nthreads > 1) ? (uint32_t)nthreads : 1U;
    if (nworksets < 2U || nfreq < 2U * nworksets) {
        if (!execute_nufft_sweep(buffer, params, fmin, fstep, nfreq)) return false;
        if (write_spectrum) {
            sdsclear(buffer->spectrum);
            char sb[64];
            for (uint32_t i = 0; i < nfreq; ++i) {
                double freq = fmin + (double)i * fstep;
                float magnitude = correct_ihs_res(buffer->power[i], params->nterms);
                if (!float_is_finite_bits(magnitude)) magnitude = 0.0f;
                appendFreq(freq, magnitude, precision, params->outputPeriod, &buffer->spectrum, sb);
            }
        }
        if (scan_peaks) {
            buffer->nPeaks = 0;
            bool eval_all = threshold_valid && mode_evaluates_all_local_peaks(params->mode);
            for (uint32_t i = 1; i + 1 < nfreq; ++i) {
                float left = buffer->power[i - 1], center = buffer->power[i], right = buffer->power[i + 1];
                if (center > left && center > right && (center > threshold || eval_all)) {
                    double freq = fmin + (double)i * fstep;
                    double peak_freq = freq;
                    float peak_mag = center;
                    if (!quadratic_peak_position(freq, fstep, left, center, right, params->oversamplingFactor, &peak_freq, &peak_mag)) continue;
                    append_peak(buffer, params, peak_freq, peak_mag, df);
                }
            }
        }
        return true;
    }

    // Keep the primary's full plan (activated with nfreq before this sweep) instead of
    // re-activating a per-thread plan so parallel == serial.
    nufft1_precompute(buffer->nufftWorkspace, buffer->x, (int)buffer->n, fstep);

    freq_slice_workset_t *worksets = calloc(nworksets, sizeof(*worksets));
    if (!worksets) return false;
    init_freq_slice_worksets(worksets, nworksets, nfreq, scan_peaks);

    freq_slice_context_t ctx = {.primary = buffer,
                                .params = params,
                                .fmin = fmin,
                                .fstep = fstep,
                                .nfreq = nfreq,
                                .worksets = worksets,
                                .threshold = threshold,
                                .threshold_valid = threshold_valid,
                                .df = df,
                                .scan_peaks = scan_peaks,
                                .write_spectrum = write_spectrum,
                                .store_power = store_power,
                                .precision = precision};

    kt_forpool(pool, freq_slice_ihs_worker, &ctx, (long)nworksets);

    bool ok = true;
    for (uint32_t w = 0; w < nworksets; ++w) {
        if (worksets[w].status != 0) ok = false;
    }

    // Merge results
    if (ok) {
        if (scan_peaks) {
            const eval_method_t *eval_method = eval_method_for_params(params);
            int max_peaks = params->npeaks > 0 ? params->npeaks : 0;

            buffer->nPeaks = 0;
            if (max_peaks > 0) {
                for (uint32_t w = 0; w < nworksets; ++w) {
                    if (worksets[w].slice_nfreq == 0) continue;
                    buffer_t *buf = params->buffers[w];
                    for (uint32_t p = 0; p < buf->nPeaks; ++p) {
                        direct_merge_peak_stable(buffer->peaks, &buffer->nPeaks, max_peaks, &buf->peaks[p], params, eval_method);
                    }
                }
            }

            if (write_spectrum) {
                sdsclear(buffer->spectrum);
                for (uint32_t w = 0; w < nworksets; ++w) {
                    if (worksets[w].slice_nfreq == 0) continue;
                    buffer_t *buf = params->buffers[w];
                    sds next = sdscatsds(buffer->spectrum, buf->spectrum);
                    if (!next) {
                        ok = false;
                        break;
                    }
                    buffer->spectrum = next;
                }
            }
        }
        if (ok && store_power) {
            if (buffer_ensure_power(buffer, (size_t)nfreq + 1U)) {
                for (uint32_t w = 0; w < nworksets; ++w) {
                    uint32_t core_len = worksets[w].core_end - worksets[w].core_start;
                    if (core_len == 0U) continue;
                    buffer_t *buf = params->buffers[w];
                    uint32_t local_off = worksets[w].core_start - worksets[w].freq_start;
                    memcpy(buffer->power + worksets[w].core_start, buf->power + local_off, (size_t)core_len * sizeof(float));
                }
            } else {
                ok = false;
            }
        }
    }

    free(worksets);
    return ok;
}

#include "utils/aov.h"

// ======================== Parallel AoV Sweep (Frequency Range Slicing) ========================

static inline void freq_slice_aov_worker(void *data, long i, int thread_id) {
    (void)thread_id;
    freq_slice_context_t *ctx = (freq_slice_context_t *)data;
    freq_slice_workset_t *work = &ctx->worksets[i];
    buffer_t *buf = ctx->params->buffers[i];
    buffer_t *primary = ctx->primary;
    parameters *params = ctx->params;

    work->buffer_idx = (int)i;

    if (work->slice_nfreq == 0) {
        work->status = 0;
        return;
    }

    // Save worker's own allocations before sharing primary's data pointers
    double *own_x = buf->x;
    float *own_y = buf->y;
    float *own_dy = buf->dy;
    float *own_wy = buf->wy;
    float *own_power = buf->power;
    size_t own_powerCap = buf->powerCap;

    // Sync worker buffer metadata from primary (all buffers share params->nufftPlan)
    buf->n = primary->n;
    buf->paddedLen = primary->paddedLen;
    buf->terms = primary->terms;
    buf->neff = primary->neff;
    buf->amp_neff = primary->amp_neff;
    buf->x = primary->x;
    buf->y = primary->y;
    buf->dy = primary->dy;
    buf->wy = primary->wy;
    buf->activeGridLen = primary->activeGridLen;
    buf->activeOutputLen = primary->activeOutputLen;
    buf->hasResolvedTargetConfig = primary->hasResolvedTargetConfig;
    buf->resolvedUseAov = primary->resolvedUseAov;
    buf->resolvedStatistic = primary->resolvedStatistic;

    // Copy precomputed spreading indices/weights from primary (hoisted nufft1_precompute)
    nufft1_workspace_copy_precomputed(buf->nufftWorkspace, primary->nufftWorkspace);

    double slice_fmin = ctx->fmin + (double)work->freq_start * ctx->fstep;
    char stringBuff[64];
    buf->nPeaks = 0;
    if (ctx->write_spectrum) sdsclear(buf->spectrum);

    // When scan_peaks is true, slices overlap by 1-2 boundary points, so we must NOT borrow
    // primary->power (which would race) and we emit only [core_start, core_end) for -s spectra.
    bool defer_spectrum_emit = ctx->write_spectrum && ctx->scan_peaks;
    bool need_worker_power = ctx->store_power || defer_spectrum_emit;
    bool power_borrowed = false;
    if (need_worker_power && !ctx->scan_peaks && primary->power) {
        size_t borrowed = (size_t)work->core_start;
        if (primary->powerCap >= borrowed + (size_t)work->slice_nfreq + 1U) {
            buf->power = primary->power + borrowed;
            buf->powerCap = primary->powerCap - borrowed;
            power_borrowed = true;
        }
    }
    work->power_direct = power_borrowed;
    aov_reference_t ref = {.ws = ctx->aov_ref_ws, .ymean = ctx->aov_ref_ymean, .yws = ctx->aov_ref_yws, .chi2_ref = ctx->aov_ref_chi2_ref};
    int status = execute_aov_sweep_range(buf, params, slice_fmin, ctx->fstep, work->slice_nfreq, ctx->threshold, ctx->df,
                                         ctx->write_spectrum && !defer_spectrum_emit, need_worker_power, ctx->scan_peaks, ctx->precision, stringBuff, &ref,
                                         work->core_start - work->freq_start, work->core_end - work->freq_start, work->freq_start);
    if (status == 0 && defer_spectrum_emit) {
        bool is_bayes = (target_statistic(buf, params) == STATISTIC_BAYES);
        int n_eff = periodogram_effective_n(buf);
        uint32_t emit_begin = work->core_start - work->freq_start;
        uint32_t emit_end = work->core_end - work->freq_start;
        for (uint32_t j = emit_begin; j < emit_end; ++j) {
            double freq = slice_fmin + (double)j * ctx->fstep;
            float val = is_bayes ? buf->power[j] : aov_likelihood_from_r2(buf->power[j], params->nterms, n_eff);
            if (!float_is_finite_bits(val)) val = 0.0f;
            appendFreq(freq, val, ctx->precision, params->outputPeriod, &buf->spectrum, stringBuff);
        }
    }
    work->status = (status == 0) ? 0 : -1;

    // Restore worker's own pointers so free_buffer doesn't free primary's data
    if (power_borrowed) {
        buf->power = own_power;
        buf->powerCap = own_powerCap;
    }
    buf->x = own_x;
    buf->y = own_y;
    buf->dy = own_dy;
    buf->wy = own_wy;
}

static inline bool execute_aov_sweep_parallel(buffer_t *buffer, parameters *params, kt_forpool_t *pool, double fmin, double fstep, uint32_t nfreq,
                                              float threshold, double df, bool scan_peaks, bool write_spectrum, bool store_power, int precision) {
    if (nfreq == 0) return true;
    int nthreads = (pool && params->buffers && params->nbuffers >= pool->n_threads) ? pool->n_threads : 1;
    if (params->sweepObserver && params->sweepObserver->max_slices > 0U && (uint32_t)nthreads > params->sweepObserver->max_slices) {
        nthreads = (int)params->sweepObserver->max_slices;
    }
    uint32_t nworksets = (nthreads > 1) ? (uint32_t)nthreads : 1U;
    if (nworksets < 2U || nfreq < 2U * nworksets) {
        char stringBuff[64];
        return execute_aov_sweep(buffer, params, fmin, fstep, nfreq, threshold, df, write_spectrum, store_power, scan_peaks, precision, stringBuff, NULL) == 0;
    }

    // Handle edge cases identically to serial version (including zeroing power / writing zero spectrum)
    aov_reference_t ref;
    if (!aov_target_has_dof(buffer, params->nterms) || !aov_prepare_reference(buffer, params->epsilon, &ref)) {
        if (store_power && !buffer_ensure_power(buffer, (size_t)nfreq + 1U)) return false;
        if (write_spectrum) sdsclear(buffer->spectrum);
        if (write_spectrum || store_power) {
            char sb[64];
            for (uint32_t i = 0; i < nfreq; ++i) {
                double freq = fmin + ((double)i * fstep);
                if (store_power) buffer->power[i] = 0.0f;
                if (write_spectrum) appendFreq(freq, 0.0f, precision, params->outputPeriod, &buffer->spectrum, sb);
            }
        }
        if (params->sweepObserver) aov_emit_zero_blocks(params->sweepObserver, 0U, nfreq, 0U);
        return true;
    }

    // Hoist nufft1_precompute: compute once on primary, workers will copy
    nufft1_precompute(buffer->nufftWorkspace, buffer->x, (int)buffer->n, fstep);

    freq_slice_workset_t *worksets = calloc(nworksets, sizeof(*worksets));
    if (!worksets) return false;
    init_freq_slice_worksets(worksets, nworksets, nfreq, scan_peaks);

    if (store_power && !scan_peaks && !buffer_ensure_power(buffer, (size_t)nfreq + 1U)) {
        free(worksets);
        return false;
    }

    freq_slice_context_t ctx = {.primary = buffer,
                                .params = params,
                                .fmin = fmin,
                                .fstep = fstep,
                                .nfreq = nfreq,
                                .worksets = worksets,
                                .threshold = threshold,
                                .threshold_valid = true,
                                .df = df,
                                .scan_peaks = scan_peaks,
                                .write_spectrum = write_spectrum,
                                .store_power = store_power,
                                .precision = precision,
                                .aov_ref_ws = ref.ws,
                                .aov_ref_ymean = ref.ymean,
                                .aov_ref_yws = ref.yws,
                                .aov_ref_chi2_ref = ref.chi2_ref};

    kt_forpool(pool, freq_slice_aov_worker, &ctx, (long)nworksets);

    bool ok = true;
    for (uint32_t w = 0; w < nworksets; ++w) {
        if (worksets[w].status != 0) ok = false;
    }

    // Merge results
    if (ok) {
        if (scan_peaks) {
            const eval_method_t *eval_method = eval_method_for_params(params);
            int max_peaks = params->npeaks > 0 ? params->npeaks : 0;

            buffer->nPeaks = 0;
            if (max_peaks > 0) {
                for (uint32_t w = 0; w < nworksets; ++w) {
                    if (worksets[w].slice_nfreq == 0) continue;
                    buffer_t *buf = params->buffers[w];
                    for (uint32_t p = 0; p < buf->nPeaks; ++p) {
                        direct_merge_peak_stable(buffer->peaks, &buffer->nPeaks, max_peaks, &buf->peaks[p], params, eval_method);
                    }
                }
            }
        }
        if (write_spectrum) {
            sdsclear(buffer->spectrum);
            for (uint32_t w = 0; w < nworksets; ++w) {
                if (worksets[w].slice_nfreq == 0) continue;
                buffer_t *buf = params->buffers[w];
                sds next = sdscatsds(buffer->spectrum, buf->spectrum);
                if (!next) {
                    ok = false;
                    break;
                }
                buffer->spectrum = next;
            }
        }
        if (ok && store_power) {
            if (buffer_ensure_power(buffer, (size_t)nfreq + 1U)) {
                for (uint32_t w = 0; w < nworksets; ++w) {
                    uint32_t core_len = worksets[w].core_end - worksets[w].core_start;
                    if (core_len == 0U || worksets[w].power_direct) continue;
                    buffer_t *buf = params->buffers[w];
                    uint32_t local_off = worksets[w].core_start - worksets[w].freq_start;
                    memcpy(buffer->power + worksets[w].core_start, buf->power + local_off, (size_t)core_len * sizeof(float));
                }
            } else {
                ok = false;
            }
        }
    }

    free(worksets);
    return ok;
}

static inline void capture_spectrum_column(buffer_t *buffer, const parameters *params, const eval_method_t *eval_method, bool use_aov, bool direct_eval_grid,
                                           int aov_n_eff, double fmin, double fstep, uint32_t nfreq, int nterms, float *spectrum_matrix, uint32_t column) {
    if (!spectrum_matrix) return;
    float *dst = spectrum_matrix + ((size_t)column * (size_t)nfreq);
    parameters grid_params = *params;
    grid_params.norm = NORM_L2;
    for (uint32_t i = 0; i < nfreq; ++i) {
        double freq = fmin + ((double)i * fstep);
        float magnitude;
        if (mode_uses_direct_eval_grid(params->mode)) {
            if (direct_eval_grid) {
                magnitude = buffer->power ? buffer->power[i] : get_eval_likelihood(buffer, &grid_params, eval_method, freq, NULL, NULL);
            } else if (use_aov) {
                float r2 = buffer->power ? buffer->power[i] : aov_get_stat(buffer, params, freq);
                magnitude = (target_statistic(buffer, params) == STATISTIC_BAYES) ? r2 : aov_likelihood_from_r2(r2, nterms, aov_n_eff);
            } else {
                magnitude = buffer->power ? buffer->power[i] : get_eval_likelihood(buffer, &grid_params, eval_method, freq, NULL, NULL);
            }
        } else if (use_aov) {
            float r2 = buffer->power[i];
            magnitude = (target_statistic(buffer, params) == STATISTIC_BAYES) ? r2 : aov_likelihood_from_r2(r2, nterms, aov_n_eff);
        } else {
            magnitude = correct_ihs_res(buffer->power[i], nterms);
        }
        dst[i] = float_is_finite_bits(magnitude) ? magnitude : 0.0f;
    }
}

typedef struct {
    uint32_t core_begin;
    uint32_t core_end;
    uint32_t eval_begin;
    uint32_t eval_end;
    float *values;
    peak_t *peaks;
    uint32_t nPeaks;
    sds spectrum;
    int status;
} direct_grid_workset_t;

typedef struct {
    buffer_t *buffer;
    parameters *params;
    const eval_method_t *eval_method;
    bool threshold_valid;
    bool scan_peaks;
    bool write_spectrum;
    float threshold;
    double fmin;
    double fstep;
    double df;
    uint32_t nfreq;
    uint32_t emit_step;
    int precision;
    buffer_t *scratch;
    direct_grid_workset_t *worksets;
} direct_grid_context_t;

static inline uint32_t direct_grid_chunk_size(uint32_t n) {
    uint32_t chunk = 1U;
    uint64_t product = (uint64_t)n;
    while (product <= (UINT64_C(1) << 20) && chunk < (UINT32_MAX >> 1U)) {
        chunk <<= 1U;
        product = (uint64_t)chunk * (uint64_t)n;
    }
    if (chunk < 128U) chunk = 128U;
    return chunk;
}

static inline float direct_grid_scan_value(buffer_t *buffer, const parameters *params, const eval_method_t *eval_method, double freq) {
    if (params->norm == NORM_L1) {
        parameters grid_params = *params;
        grid_params.norm = NORM_L2;
        return get_eval_likelihood(buffer, &grid_params, eval_method, freq, NULL, NULL);
    }
    return get_eval_likelihood(buffer, params, eval_method, freq, NULL, NULL);
}

static inline float direct_grid_spectrum_value(float scan_value) { return float_is_finite_bits(scan_value) ? scan_value : 0.0f; }

static inline int alloc_direct_scratch(buffer_t *scratch, const buffer_t *source, const parameters *params, bool use_aov) {
    memset(scratch, 0, sizeof(*scratch));
    scratch->allocated = true;
    scratch->len = source->len;
    scratch->n = source->n;
    scratch->terms = source->terms;
    scratch->neff = source->neff;
    scratch->amp_neff = source->amp_neff;
    scratch->hasResolvedTargetConfig = source->hasResolvedTargetConfig;
    scratch->resolvedUseAov = source->resolvedUseAov;
    scratch->resolvedStatistic = source->resolvedStatistic;
    scratch->magnitude = source->magnitude;
    scratch->maxFreqCount = source->maxFreqCount;
    scratch->x = source->x;
    scratch->y = source->y;
    scratch->dy = source->dy;
    scratch->wy = source->wy;

    size_t gb_elems = gb_scratch_elems((size_t)params->maxLen);
    scratch->buf = calloc(GB_SCRATCH_BUF_COUNT, sizeof(void *));
    if (!scratch->buf) return -1;
    for (int i = 0; i < GB_SCRATCH_BUF_COUNT; ++i) {
        scratch->buf[i] = aligned_alloc(64, round_buffer(gb_elems * sizeof(uint64_t)));
        if (!scratch->buf[i]) return -1;
    }
    scratch->gbBufElems = gb_elems;

    size_t rh_cap = rhsort_scratch_capacity((size_t)params->maxLen);
    scratch->rhAux = aligned_alloc(64, round_buffer(rh_cap * sizeof(uint64_t)));
    if (!scratch->rhAux) return -1;
    scratch->rhAuxCap = rh_cap;

    if (use_aov) {
        scratch->aovScratchLen = params->nterms > 0 ? (size_t)(26 * params->nterms + 16) : 0U;
        if (scratch->aovScratchLen > 0U) {
            scratch->aovScratch = aligned_alloc(64, round_buffer(scratch->aovScratchLen * sizeof(float)));
            if (!scratch->aovScratch) return -1;
        }
    }
    return 0;
}

static inline void free_direct_scratch(buffer_t *scratch) {
    if (!scratch->allocated) {
        memset(scratch, 0, sizeof(*scratch));
        return;
    }
    free(scratch->rhAux);
    scratch->rhAux = NULL;
    scratch->rhAuxCap = 0U;
    scratch->gbBufElems = 0U;
    if (scratch->buf) {
        for (int i = 0; i < GB_SCRATCH_BUF_COUNT; ++i) {
            free(scratch->buf[i]);
            scratch->buf[i] = NULL;
        }
        free(scratch->buf);
        scratch->buf = NULL;
    }
    free(scratch->aovScratch);
    scratch->aovScratch = NULL;
    scratch->aovScratchLen = 0U;
    scratch->x = NULL;
    scratch->y = NULL;
    scratch->dy = NULL;
    scratch->wy = NULL;
    scratch->peaks = NULL;
    scratch->nPeaks = 0U;
    scratch->allocated = false;
}

static inline void direct_grid_worker(void *data, long i, int thread_id) {
    direct_grid_context_t *ctx = (direct_grid_context_t *)data;
    direct_grid_workset_t *work = &ctx->worksets[i];
    buffer_t *scratch = &ctx->scratch[thread_id];
    const sweep_observer_t *obs = ctx->params->sweepObserver;
    char stringBuff[64];
    scratch->peaks = work->peaks;
    scratch->nPeaks = 0U;

    if (__builtin_expect(obs != NULL, 0)) {
        uint32_t seg_begin = work->core_begin;
        uint32_t seg_count = 0U;
        const uint32_t emit_step = ctx->emit_step > 0U ? ctx->emit_step : (work->core_end - work->core_begin);
        for (uint32_t idx = work->eval_begin; idx < work->eval_end; ++idx) {
            if (obs->is_cancelled && obs->is_cancelled(obs->ctx)) {
                if (seg_count > 0U && obs->on_block) {
                    obs->on_block(obs->ctx, seg_begin, seg_count, ctx->buffer->power + seg_begin);
                }
                work->status = 1;
                return;
            }
            double freq = ctx->fmin + ((double)idx * ctx->fstep);
            float value = direct_grid_scan_value(scratch, ctx->params, ctx->eval_method, freq);
            work->values[idx - work->eval_begin] = value;
            if (idx >= work->core_begin && idx < work->core_end) {
                ctx->buffer->power[idx] = value;
                if (ctx->write_spectrum) {
                    appendFreq(freq, direct_grid_spectrum_value(value), ctx->precision, ctx->params->outputPeriod, &work->spectrum, stringBuff);
                }
                ++seg_count;
                if (seg_count >= emit_step && obs->on_block) {
                    obs->on_block(obs->ctx, seg_begin, seg_count, ctx->buffer->power + seg_begin);
                    seg_begin += seg_count;
                    seg_count = 0U;
                }
            }
        }
        if (seg_count > 0U && obs->on_block) {
            obs->on_block(obs->ctx, seg_begin, seg_count, ctx->buffer->power + seg_begin);
        }
    } else {
        for (uint32_t idx = work->eval_begin; idx < work->eval_end; ++idx) {
            double freq = ctx->fmin + ((double)idx * ctx->fstep);
            float value = direct_grid_scan_value(scratch, ctx->params, ctx->eval_method, freq);
            work->values[idx - work->eval_begin] = value;
            if (idx >= work->core_begin && idx < work->core_end) {
                ctx->buffer->power[idx] = value;
                if (ctx->write_spectrum) {
                    appendFreq(freq, direct_grid_spectrum_value(value), ctx->precision, ctx->params->outputPeriod, &work->spectrum, stringBuff);
                }
            }
        }
    }

    if (ctx->scan_peaks) {
        for (uint32_t idx = work->core_begin; idx < work->core_end; ++idx) {
            if (idx == 0U || idx + 1U >= ctx->nfreq) continue;
            float left = work->values[(idx - 1U) - work->eval_begin];
            float center = work->values[idx - work->eval_begin];
            float right = work->values[(idx + 1U) - work->eval_begin];
            double freq = ctx->fmin + ((double)idx * ctx->fstep);
            double peak_freq = freq;
            float peak_magnitude = center;
            if (!quadratic_peak_position(freq, ctx->fstep, left, center, right, ctx->params->oversamplingFactor, &peak_freq, &peak_magnitude)) continue;
            if (center > left && center > right && (center > ctx->threshold || (ctx->threshold_valid && mode_evaluates_all_local_peaks(ctx->params->mode)))) {
                append_peak(scratch, ctx->params, peak_freq, peak_magnitude, ctx->df);
            }
        }
    }

    work->nPeaks = scratch->nPeaks;
    work->status = 0;
}

static inline bool execute_direct_grid(buffer_t *buffer, parameters *params, const eval_method_t *eval_method, kt_forpool_t *direct_pool, double fmin,
                                       double fstep, uint32_t nfreq, float threshold, bool threshold_valid, double df, int precision, bool scan_peaks,
                                       bool write_spectrum) {
    if (!buffer_ensure_power(buffer, (size_t)nfreq + 1U)) return false;
    if (nfreq == 0U) {
        buffer->nPeaks = 0U;
        if (write_spectrum) sdsclear(buffer->spectrum);
        return true;
    }
    int nthreads = (direct_pool && direct_pool->n_threads > 1) ? direct_pool->n_threads : 1;
    if (nthreads < 1) nthreads = 1;

    /* Zero-allocation serial fast path (all batch-mode workers and -j 1 runs):
     * reuses caller's already-allocated NUMA-local buffer->buf / rhAux directly
     * without per-file alloc_direct_scratch() or workset heap churn. */
    const sweep_observer_t *obs = params->sweepObserver;
    if (nthreads == 1 || nfreq < 8U) {
        char stringBuff[64];
        buffer->nPeaks = 0U;
        if (write_spectrum) sdsclear(buffer->spectrum);
        const bool eval_all = threshold_valid && mode_evaluates_all_local_peaks(params->mode);

        if (__builtin_expect(obs != NULL, 0)) {
            uint32_t emit_step = nfreq / 256U;
            if (emit_step < 16U) emit_step = 16U;
            if (emit_step > 256U) emit_step = 256U;
            uint32_t seg_begin = 0U;
            uint32_t seg_count = 0U;
            for (uint32_t idx = 0U; idx < nfreq; ++idx) {
                if (obs->is_cancelled && obs->is_cancelled(obs->ctx)) {
                    if (seg_count > 0U && obs->on_block) {
                        obs->on_block(obs->ctx, seg_begin, seg_count, buffer->power + seg_begin);
                    }
                    return false;
                }
                double freq = fmin + ((double)idx * fstep);
                float value = direct_grid_scan_value(buffer, params, eval_method, freq);
                buffer->power[idx] = value;
                if (write_spectrum) {
                    appendFreq(freq, direct_grid_spectrum_value(value), precision, params->outputPeriod, &buffer->spectrum, stringBuff);
                }
                ++seg_count;
                if (seg_count >= emit_step && obs->on_block) {
                    obs->on_block(obs->ctx, seg_begin, seg_count, buffer->power + seg_begin);
                    seg_begin += seg_count;
                    seg_count = 0U;
                }
                if (scan_peaks && idx >= 2U) {
                    uint32_t mid = idx - 1U;
                    float left = buffer->power[mid - 1U];
                    float center = buffer->power[mid];
                    float right = value;
                    double mid_freq = fmin + ((double)mid * fstep);
                    double peak_freq = mid_freq;
                    float peak_magnitude = center;
                    if (quadratic_peak_position(mid_freq, fstep, left, center, right, params->oversamplingFactor, &peak_freq, &peak_magnitude) &&
                        center > left && center > right && (center > threshold || eval_all)) {
                        append_peak(buffer, params, peak_freq, peak_magnitude, df);
                    }
                }
            }
            if (seg_count > 0U && obs->on_block) {
                obs->on_block(obs->ctx, seg_begin, seg_count, buffer->power + seg_begin);
            }
            return true;
        }

        for (uint32_t idx = 0U; idx < nfreq; ++idx) {
            double freq = fmin + ((double)idx * fstep);
            float value = direct_grid_scan_value(buffer, params, eval_method, freq);
            buffer->power[idx] = value;
            if (write_spectrum) {
                appendFreq(freq, direct_grid_spectrum_value(value), precision, params->outputPeriod, &buffer->spectrum, stringBuff);
            }
            if (scan_peaks && idx >= 2U) {
                uint32_t mid = idx - 1U;
                float left = buffer->power[mid - 1U];
                float center = buffer->power[mid];
                float right = value;
                double mid_freq = fmin + ((double)mid * fstep);
                double peak_freq = mid_freq;
                float peak_magnitude = center;
                if (quadratic_peak_position(mid_freq, fstep, left, center, right, params->oversamplingFactor, &peak_freq, &peak_magnitude) && center > left &&
                    center > right && (center > threshold || eval_all)) {
                    append_peak(buffer, params, peak_freq, peak_magnitude, df);
                }
            }
        }
        return true;
    }

    uint32_t max_chunk = direct_grid_chunk_size(buffer->n);
    uint32_t balanced = (nfreq >= (uint32_t)nthreads * 16U) ? ((nfreq + ((uint32_t)nthreads * 2U) - 1U) / ((uint32_t)nthreads * 2U))
                                                            : ((nfreq + (uint32_t)nthreads - 1U) / (uint32_t)nthreads);
    if (balanced < 2U) balanced = 2U;
    uint32_t chunk = (balanced < max_chunk) ? balanced : max_chunk;
    uint32_t nworksets = chunk > 0U ? (nfreq + chunk - 1U) / chunk : 0U;
    if (nworksets == 0U) return true;

    uint32_t emit_step = chunk;
    if (__builtin_expect(obs != NULL, 0)) {
        uint32_t target_step = nfreq / 256U;
        if (target_step < 16U) target_step = 16U;
        if (target_step < emit_step) emit_step = target_step;
    }

    direct_grid_workset_t *worksets = calloc(nworksets, sizeof(*worksets));
    buffer_t *scratch = calloc((size_t)nthreads, sizeof(*scratch));
    if (!worksets || !scratch) {
        free(worksets);
        free(scratch);
        return false;
    }

    bool ok = true;
    const size_t need_gb = gb_scratch_elems((size_t)buffer->n);
    const size_t need_rh = rhsort_scratch_capacity((size_t)buffer->n);
    bool can_reuse = (params->buffers != NULL && params->nbuffers >= nthreads);
    for (int t = 0; can_reuse && t < nthreads; ++t) {
        buffer_t *pb = params->buffers[t];
        if (!pb || !pb->buf || pb->gbBufElems < need_gb || !pb->rhAux || pb->rhAuxCap < need_rh) {
            can_reuse = false;
        }
    }
    if (can_reuse) {
        for (int t = 0; t < nthreads; ++t) {
            buffer_t *pb = params->buffers[t];
            scratch[t].allocated = false;
            scratch[t].len = buffer->len;
            scratch[t].n = buffer->n;
            scratch[t].terms = buffer->terms;
            scratch[t].neff = buffer->neff;
            scratch[t].amp_neff = buffer->amp_neff;
            scratch[t].hasResolvedTargetConfig = buffer->hasResolvedTargetConfig;
            scratch[t].resolvedUseAov = buffer->resolvedUseAov;
            scratch[t].resolvedStatistic = buffer->resolvedStatistic;
            scratch[t].magnitude = buffer->magnitude;
            scratch[t].maxFreqCount = buffer->maxFreqCount;
            scratch[t].x = buffer->x;
            scratch[t].y = buffer->y;
            scratch[t].dy = buffer->dy;
            scratch[t].wy = buffer->wy;
            scratch[t].buf = pb->buf;
            scratch[t].gbBufElems = pb->gbBufElems;
            scratch[t].rhAux = pb->rhAux;
            scratch[t].rhAuxCap = pb->rhAuxCap;
        }
    } else {
        for (int t = 0; t < nthreads; ++t) {
            if (alloc_direct_scratch(&scratch[t], buffer, params, false) != 0) {
                ok = false;
                break;
            }
        }
    }

    int max_peaks = params->npeaks > 0 ? params->npeaks : 0;
    for (uint32_t w = 0; ok && w < nworksets; ++w) {
        uint32_t core_begin = w * chunk;
        uint32_t core_end = core_begin + chunk;
        if (core_end > nfreq) core_end = nfreq;
        uint32_t eval_begin = core_begin > 0U ? core_begin - 1U : core_begin;
        uint32_t eval_end = core_end < nfreq ? core_end + 1U : core_end;
        worksets[w].core_begin = core_begin;
        worksets[w].core_end = core_end;
        worksets[w].eval_begin = eval_begin;
        worksets[w].eval_end = eval_end;
        worksets[w].status = -1;
        worksets[w].spectrum = write_spectrum ? sdsempty() : NULL;
        worksets[w].values = malloc((size_t)(eval_end - eval_begin) * sizeof(float));
        worksets[w].peaks = max_peaks > 0 ? calloc((size_t)max_peaks, sizeof(peak_t)) : NULL;
        if (!worksets[w].values || (write_spectrum && !worksets[w].spectrum) || (max_peaks > 0 && !worksets[w].peaks)) ok = false;
    }

    if (ok) {
        direct_grid_context_t ctx = {.buffer = buffer,
                                     .params = params,
                                     .eval_method = eval_method,
                                     .threshold_valid = threshold_valid,
                                     .scan_peaks = scan_peaks,
                                     .write_spectrum = write_spectrum,
                                     .threshold = threshold,
                                     .fmin = fmin,
                                     .fstep = fstep,
                                     .df = df,
                                     .nfreq = nfreq,
                                     .emit_step = emit_step,
                                     .precision = precision,
                                     .scratch = scratch,
                                     .worksets = worksets};
        if (direct_pool && nthreads > 1) {
            kt_forpool(direct_pool, direct_grid_worker, &ctx, (long)nworksets);
        } else {
            for (uint32_t w = 0; w < nworksets; ++w) direct_grid_worker(&ctx, (long)w, 0);
        }
        for (uint32_t w = 0; w < nworksets; ++w) {
            if (worksets[w].status != 0) ok = false;
        }
    }

    if (ok) {
        buffer->nPeaks = 0U;
        if (scan_peaks && max_peaks > 0) {
            for (uint32_t w = 0; w < nworksets; ++w) {
                for (uint32_t p = 0; p < worksets[w].nPeaks; ++p) {
                    direct_merge_peak_stable(buffer->peaks, &buffer->nPeaks, max_peaks, &worksets[w].peaks[p], params, eval_method);
                }
            }
        }
        if (write_spectrum) {
            sdsclear(buffer->spectrum);
            for (uint32_t w = 0; w < nworksets; ++w) {
                sds next = sdscatsds(buffer->spectrum, worksets[w].spectrum);
                if (!next) {
                    ok = false;
                    break;
                }
                buffer->spectrum = next;
            }
        }
    }

    for (uint32_t w = 0; w < nworksets; ++w) {
        sdsfree(worksets[w].spectrum);
        free(worksets[w].values);
        free(worksets[w].peaks);
    }
    for (int t = 0; t < nthreads; ++t) free_direct_scratch(&scratch[t]);
    free(worksets);
    free(scratch);
    return ok;
}

static inline void resolve_target_method_and_statistic(buffer_t *buffer, const parameters *params) {
    double d4 = threshold_d4(params->nterms);
    bool use_aov = periodogram_uses_aov(params->periodogramMethod);
    if (params->periodogramMethod == PERIODOGRAM_AUTO) {
        use_aov = params->autoAllowAov && !(buffer->amp_neff > d4);
    }
    statistic_type_t stat = params->statistic;
    if (stat == STATISTIC_AUTO) {
        stat = use_aov ? ((10.0 * buffer->neff < d4) ? STATISTIC_BAYES : STATISTIC_RAW) : STATISTIC_RAW;
    }
    buffer->hasResolvedTargetConfig = true;
    buffer->resolvedUseAov = use_aov;
    buffer->resolvedStatistic = stat;
}

typedef struct {
    double baseline_span;
    double fmin;
    double fstep;
    double df;
    uint32_t nfreq;
    float threshold;
    int precision;
    int aov_n_eff;
    bool use_aov;
    bool direct_eval_grid;
    bool aov_valid;
    bool threshold_valid;
} target_grid_info_t;

typedef struct {
    void *user_ctx;
    /* When true (and !params->spectrum), run_sweep populates buffer->peaks and
     * buffer->nPeaks directly (modeling on-GPU top-K peak scanning) and skips
     * allocating/transferring/scanning buffer->power[nfreq] on the host. */
    bool returns_peaks;
    /* Returns 0 on success, non-zero on failure. When want_grid is true,
     * buffer->power[0..nfreq-1] is populated; when returns_peaks && !want_grid,
     * buffer->peaks[0..buffer->nPeaks-1] is populated directly. */
    int (*run_sweep)(void *user_ctx, int device_id, buffer_t *buffer, const parameters *params, double fmin, double fstep, uint32_t nfreq, double df,
                     float threshold, bool use_aov, bool want_grid);
} offload_backend_ops_t;

static inline bool target_prepare_input(const char *in_file, const char *label, buffer_t *buffer, const parameters *params, target_grid_info_t *grid) {
    if (has_fits_suffix(in_file)) {
        read_fits(in_file, buffer);
    } else {
        read_dat(in_file, buffer);
    }
    if (buffer->n == 0U) {
        fprintf(stderr, "No data rows found in '%s', skipping\n", label);
        return false;
    }
    preprocess_buffer(buffer, params->epsilon, params->detrend_degree, params->detrend_norm);
    resolve_target_method_and_statistic(buffer, params);

    const bool use_aov = target_uses_aov(buffer, params);
    const eval_method_t *eval_method = eval_method_for_params(params);
    const bool direct_eval_grid = mode_uses_direct_eval_grid(params->mode);
    double baseline_span = buffer_baseline_span(buffer, params, use_aov);
    if (!(baseline_span > 0.0)) baseline_span = buffer->x[buffer->n - 1];
    const double prec_arg = baseline_span * (double)(params->oversamplingFactor * params->nterms);
    const int precision = (prec_arg > 1.0 && double_is_finite_bits(prec_arg)) ? (1 + (int)log10(prec_arg)) : 1;
    const double fmin = effective_grid_fmin(params, baseline_span);
    const int aov_n_eff = periodogram_effective_n(buffer);
    const bool aov_valid = !use_aov || aov_target_has_dof(buffer, params->nterms);
    const bool threshold_valid = direct_eval_grid || aov_valid;
    const float threshold = threshold_valid ? (float)correct_threshold(params, buffer) : INFINITY;
    double fstep = 0.0;
    if (direct_eval_grid) {
        fstep = eval_method->direct_frequency_step(buffer->n, baseline_span, params);
    } else {
        fstep = 1.0 / ((double)params->nterms * (double)params->oversamplingFactor * baseline_span * 0.5);
    }
    const double df = 1.0 / baseline_span;
    uint32_t nfreq = target_frequency_count(params, fmin, fstep);
    if (nfreq > buffer->maxFreqCount) nfreq = buffer->maxFreqCount;

    grid->baseline_span = baseline_span;
    grid->fmin = fmin;
    grid->fstep = fstep;
    grid->df = df;
    grid->nfreq = nfreq;
    grid->threshold = threshold;
    grid->precision = precision;
    grid->aov_n_eff = aov_n_eff;
    grid->use_aov = use_aov;
    grid->direct_eval_grid = direct_eval_grid;
    grid->aov_valid = aov_valid;
    grid->threshold_valid = threshold_valid;
    return true;
}

static inline void target_scan_power_peaks(buffer_t *buffer, const parameters *params, const target_grid_info_t *grid) {
    const eval_method_t *eval_method = eval_method_for_params(params);
    for (uint32_t i = 1; i + 1 < grid->nfreq; ++i) {
        double freq = grid->fmin + ((double)i * grid->fstep);
        float magnitude = 0.0f;
        float left = 0.0f;
        float right = 0.0f;
        if (!mode_uses_direct_gb_grid(params->mode)) {
            magnitude = buffer->power[i];
            left = buffer->power[i - 1];
            right = buffer->power[i + 1];
        }
        if (grid->direct_eval_grid) {
            magnitude = get_eval_likelihood(buffer, params, eval_method, freq, NULL, NULL);
            left = get_eval_likelihood(buffer, params, eval_method, freq - grid->fstep, NULL, NULL);
            right = get_eval_likelihood(buffer, params, eval_method, freq + grid->fstep, NULL, NULL);
        } else if (grid->use_aov && mode_uses_direct_eval_grid(params->mode)) {
            magnitude = aov_get_stat(buffer, params, freq);
            left = aov_get_stat(buffer, params, freq - grid->fstep);
            right = aov_get_stat(buffer, params, freq + grid->fstep);
        } else if (mode_uses_direct_eval_grid(params->mode)) {
            magnitude = get_eval_likelihood(buffer, params, eval_method, freq, NULL, NULL);
            left = get_eval_likelihood(buffer, params, eval_method, freq - grid->fstep, NULL, NULL);
            right = get_eval_likelihood(buffer, params, eval_method, freq + grid->fstep, NULL, NULL);
        }
        double peak_freq = freq;
        float peak_magnitude = magnitude;
        if (!quadratic_peak_position(freq, grid->fstep, left, magnitude, right, params->oversamplingFactor, &peak_freq, &peak_magnitude)) continue;
        if (magnitude > left && magnitude > right && (magnitude > grid->threshold || (grid->threshold_valid && mode_evaluates_all_local_peaks(params->mode)))) {
            if (grid->use_aov && !grid->direct_eval_grid) {
                aov_append_peak(buffer, params, peak_freq, peak_magnitude, peak_magnitude, grid->df);
            } else {
                append_peak(buffer, params, peak_freq, peak_magnitude, grid->df);
            }
        }
    }
}

static inline void target_finalize_output(const char *in_file, const char *label, buffer_t *buffer, parameters *params, const target_grid_info_t *grid,
                                          bool batch, bool spectrum_prewhiten, const float *spectrum_matrix, uint32_t spectrum_columns, char *stringBuff) {
    if (!batch) {
        print_peaks(buffer, params, grid->precision, stringBuff, label, params->mode, params->gbEvalMode);
    } else {
        append_peaks(buffer, params, grid->precision, stringBuff, label, params->mode, params->gbEvalMode);
    }
    if (params->spectrum) {
        if (spectrum_prewhiten) {
            write_spectrum_matrix_tsv(in_file, grid->fmin, grid->fstep, grid->nfreq, spectrum_columns, spectrum_matrix, grid->precision, params->outputPeriod,
                                      stringBuff);
        } else {
            write_tsv(buffer, in_file);
        }
    }
}

void process_target(const char *in_file, const char *out_label, buffer_t *buffer, parameters *params, const bool batch, kt_forpool_t *direct_pool) {
    const char *label = out_label ? out_label : in_file;
    target_grid_info_t grid = {0};
    if (!target_prepare_input(in_file, label, buffer, params, &grid)) {
        return;
    }

    peak_t *peak_base = buffer->peaks;
    peak_t *selected_peaks = peak_base;
    peak_t *candidate_peaks = params->prewhiten ? peak_base + params->npeaks : peak_base;
    int selected_count = 0;

    const bool use_aov = grid.use_aov;
    const eval_method_t *eval_method = eval_method_for_params(params);
    const bool direct_eval_grid = grid.direct_eval_grid;
    const int n = grid.precision;
    const double fmin = grid.fmin;
    const int aov_n_eff = grid.aov_n_eff;
    const bool threshold_valid = grid.threshold_valid;
    const float threshold = grid.threshold;
    const double fstep = grid.fstep;
    const double df = grid.df;
    const uint32_t nfreq = grid.nfreq;
    const bool spectrum_prewhiten = params->spectrum && params->prewhiten;
    float *spectrum_matrix = NULL;
    uint32_t spectrum_columns = 0U;
    uint32_t spectrum_capacity = 0U;
    if (spectrum_prewhiten) {
        int requested_peaks = params->npeaks > 0 ? params->npeaks : 0;
        spectrum_capacity = (uint32_t)requested_peaks + 1U;
        if (nfreq == 0U) {
            spectrum_matrix = malloc(sizeof(float));
        } else if (spectrum_capacity > 0U && (size_t)nfreq <= SIZE_MAX / (size_t)spectrum_capacity / sizeof(float)) {
            spectrum_matrix = malloc((size_t)nfreq * (size_t)spectrum_capacity * sizeof(float));
        }
        if (!spectrum_matrix) {
            fprintf(stderr, "Failed to allocate prewhitened spectrum matrix for %s\n", in_file);
            goto cleanup;
        }
    }

    if (!batch && params->debug) {
        printf("\tNumber of target frequencies: %u\n\n", nfreq);
    }

    char stringBuff[64];
    bool aov_streamed = false;

    do {
        aov_streamed = false;
        buffer->peaks = candidate_peaks;
        buffer->nPeaks = 0;
        bool direct_grid_evaluated = false;
        if (mode_uses_direct_eval_grid(params->mode)) {
            direct_grid_evaluated = true;
            if (!execute_direct_grid(buffer, params, eval_method, direct_pool, fmin, fstep, nfreq, threshold, threshold_valid, df, n, true,
                                     params->spectrum && !spectrum_prewhiten)) {
                fprintf(stderr, "Direct evaluation grid failed for %s\n", in_file);
                goto cleanup;
            }

        } else if (!mode_uses_direct_gb_grid(params->mode)) {
            if (use_aov) {
                if (direct_pool && direct_pool->n_threads > 1 && params->buffers && params->nbuffers >= direct_pool->n_threads) {
                    aov_streamed = true;
                    if (!execute_aov_sweep_parallel(buffer, params, direct_pool, fmin, fstep, nfreq, threshold, df, true,
                                                    params->spectrum && !spectrum_prewhiten, spectrum_prewhiten, n)) {
                        fprintf(stderr, "AoV periodogram failed for %s\n", in_file);
                        goto cleanup;
                    }
                } else {
                    aov_streamed = true;
                    if (execute_aov_sweep(buffer, params, fmin, fstep, nfreq, threshold, df, params->spectrum && !spectrum_prewhiten, params->spectrum, true, n,
                                          stringBuff, NULL) != 0) {
                        fprintf(stderr, "AoV periodogram failed for %s\n", in_file);
                        goto cleanup;
                    }
                }
            } else {
                if (direct_pool && direct_pool->n_threads > 1 && params->buffers && params->nbuffers >= direct_pool->n_threads) {
                    aov_streamed = true;
                    if (!execute_nufft_sweep_parallel(buffer, params, direct_pool, fmin, fstep, nfreq, threshold, threshold_valid, df, true,
                                                      params->spectrum && !spectrum_prewhiten, spectrum_prewhiten, n)) {
                        fprintf(stderr, "IHS periodogram failed for %s\n", in_file);
                        goto cleanup;
                    }
                } else {
                    if (!execute_nufft_sweep(buffer, params, fmin, fstep, nfreq)) {
                        fprintf(stderr, "IHS periodogram failed for %s\n", in_file);
                        goto cleanup;
                    }
                }
            }
        }

        if (spectrum_prewhiten) {
            if (spectrum_columns < spectrum_capacity) {
                capture_spectrum_column(buffer, params, eval_method, use_aov, direct_eval_grid, aov_n_eff, fmin, fstep, nfreq, params->nterms, spectrum_matrix,
                                        spectrum_columns++);
            }
        } else if (params->spectrum && !aov_streamed && !direct_grid_evaluated) {
            for (uint32_t i = 0; i < nfreq; ++i) {
                double freq = fmin + ((double)i * fstep);
                float magnitude;
                if (direct_eval_grid) {
                    magnitude = get_eval_likelihood(buffer, params, eval_method, freq, NULL, NULL);
                } else if (use_aov) {
                    float r2 = mode_uses_direct_eval_grid(params->mode) ? aov_get_stat(buffer, params, freq) : buffer->power[i];
                    magnitude = aov_likelihood_from_r2(r2, params->nterms, aov_n_eff);
                } else {
                    magnitude = mode_uses_direct_eval_grid(params->mode) ? get_eval_likelihood(buffer, params, eval_method, freq, NULL, NULL)
                                                                         : correct_ihs_res(buffer->power[i], params->nterms);
                }
                if (!float_is_finite_bits(magnitude)) magnitude = 0.0f;
                appendFreq(freq, magnitude, n, params->outputPeriod, &buffer->spectrum, &stringBuff[0]);
            }
        }

        if (!aov_streamed && !direct_grid_evaluated) {
            target_scan_power_peaks(buffer, params, &grid);
        }

        int candidate_count = (int)buffer->nPeaks;
        if (use_aov && !direct_eval_grid) {
            aov_sort_peaks(buffer->peaks, candidate_count, buffer, params, df);
        } else {
            sortPeaks(buffer->peaks, candidate_count, buffer, params, df);
        }

        if (!params->prewhiten) break;
        if (candidate_count <= 0 || selected_count >= params->npeaks) break;

        peak_t selected = buffer->peaks[0];
        if (selected.p <= 0.0f || !float_is_finite_bits(selected.p)) break;

        eval_result_t prewhiten_result = eval_prewhiten(buffer, params, eval_method, selected.freq);
        float threshold_stat = prewhiten_result.stat;
        if (!float_is_finite_bits(threshold_stat) || threshold_stat < params->r2_threshold) break;

        selected_peaks[selected_count++] = selected;
        refresh_weighted_signal_buffer(buffer, params->epsilon);
    } while (params->prewhiten && selected_count < params->npeaks);

    if (spectrum_prewhiten && selected_count > 0 && spectrum_columns == (uint32_t)selected_count && spectrum_columns < spectrum_capacity) {
        bool final_aov_streamed = false;
        if (mode_uses_direct_eval_grid(params->mode)) {
            if (!execute_direct_grid(buffer, params, eval_method, direct_pool, fmin, fstep, nfreq, threshold, threshold_valid, df, n, false, false)) {
                fprintf(stderr, "Direct evaluation grid failed for %s\n", in_file);
                goto cleanup;
            }
        } else if (!mode_uses_direct_gb_grid(params->mode)) {
            if (use_aov) {
                if (direct_pool && direct_pool->n_threads > 1 && params->buffers && params->nbuffers >= direct_pool->n_threads) {
                    if (!execute_aov_sweep_parallel(buffer, params, direct_pool, fmin, fstep, nfreq, threshold, df, false, false, true, n)) {
                        fprintf(stderr, "AoV periodogram failed for %s\n", in_file);
                        goto cleanup;
                    }
                } else {
                    final_aov_streamed = true;
                    if (execute_aov_sweep(buffer, params, fmin, fstep, nfreq, threshold, df, false, true, false, n, stringBuff, NULL) != 0) {
                        fprintf(stderr, "AoV periodogram failed for %s\n", in_file);
                        goto cleanup;
                    }
                }
            } else {
                if (direct_pool && direct_pool->n_threads > 1 && params->buffers && params->nbuffers >= direct_pool->n_threads) {
                    if (!execute_nufft_sweep_parallel(buffer, params, direct_pool, fmin, fstep, nfreq, threshold, threshold_valid, df, false, false, true, n)) {
                        fprintf(stderr, "IHS periodogram failed for %s\n", in_file);
                        goto cleanup;
                    }
                } else {
                    if (!execute_nufft_sweep(buffer, params, fmin, fstep, nfreq)) {
                        fprintf(stderr, "IHS periodogram failed for %s\n", in_file);
                        goto cleanup;
                    }
                }
            }
        }
        (void)final_aov_streamed;
        capture_spectrum_column(buffer, params, eval_method, use_aov, direct_eval_grid, aov_n_eff, fmin, fstep, nfreq, params->nterms, spectrum_matrix,
                                spectrum_columns++);
    }

    if (params->prewhiten) {
        buffer->peaks = selected_peaks;
        buffer->nPeaks = (uint32_t)selected_count;
    }

    target_finalize_output(in_file, label, buffer, params, &grid, batch, spectrum_prewhiten, spectrum_matrix, spectrum_columns, stringBuff);
    free(spectrum_matrix);
    buffer->peaks = peak_base;
    buffer->nPeaks = 0;
    return;

cleanup:
    free(spectrum_matrix);
    buffer->peaks = peak_base;
    buffer->nPeaks = 0;
}

/* Unified offload execution path for modes m0-m2.
 * Modes m3-m6 never use partial offloading and fall back directly to process_target().
 * Keeps buffer_t 100% thread-local across parse -> detrend -> offload sweep -> scan -> m1/m2 -> output. */
static inline void process_target_offload(const char *in_file, const char *out_label, buffer_t *buffer, parameters *params, const bool batch,
                                          const offload_backend_ops_t *ops, int device_id) {
    if (!ops || !ops->run_sweep || params->mode < 0 || params->mode > 2) {
        process_target(in_file, out_label, buffer, params, batch, NULL);
        return;
    }

    const char *label = out_label ? out_label : in_file;
    target_grid_info_t grid = {0};
    if (!target_prepare_input(in_file, label, buffer, params, &grid)) {
        return;
    }

    peak_t *peak_base = buffer->peaks;
    peak_t *selected_peaks = peak_base;
    peak_t *candidate_peaks = params->prewhiten ? peak_base + params->npeaks : peak_base;
    int selected_count = 0;

    const eval_method_t *eval_method = eval_method_for_params(params);
    const bool spectrum_prewhiten = params->spectrum && params->prewhiten;
    const bool want_grid = params->spectrum || !ops->returns_peaks;
    float *spectrum_matrix = NULL;
    uint32_t spectrum_columns = 0U;
    uint32_t spectrum_capacity = 0U;
    if (spectrum_prewhiten) {
        int requested_peaks = params->npeaks > 0 ? params->npeaks : 0;
        spectrum_capacity = (uint32_t)requested_peaks + 1U;
        if (grid.nfreq == 0U) {
            spectrum_matrix = malloc(sizeof(float));
        } else if (spectrum_capacity > 0U && (size_t)grid.nfreq <= SIZE_MAX / (size_t)spectrum_capacity / sizeof(float)) {
            spectrum_matrix = malloc((size_t)grid.nfreq * (size_t)spectrum_capacity * sizeof(float));
        }
        if (!spectrum_matrix) {
            fprintf(stderr, "Failed to allocate prewhitened spectrum matrix for %s\n", in_file);
            goto cleanup;
        }
    }

    if (want_grid && !buffer_ensure_power(buffer, (size_t)grid.nfreq + 1U)) {
        fprintf(stderr, "Failed to allocate power buffer for offloaded target %s\n", in_file);
        goto cleanup;
    }

    char stringBuff[64];
    do {
        buffer->peaks = candidate_peaks;
        buffer->nPeaks = 0;
        if (grid.nfreq > 0U) {
            if (ops->run_sweep(ops->user_ctx, device_id, buffer, params, grid.fmin, grid.fstep, grid.nfreq, grid.df, grid.threshold, grid.use_aov, want_grid) !=
                0) {
                fprintf(stderr, "Offload periodogram failed for %s\n", in_file);
                goto cleanup;
            }
        }

        if (spectrum_prewhiten) {
            if (spectrum_columns < spectrum_capacity) {
                capture_spectrum_column(buffer, params, eval_method, grid.use_aov, false, grid.aov_n_eff, grid.fmin, grid.fstep, grid.nfreq, params->nterms,
                                        spectrum_matrix, spectrum_columns++);
            }
        } else if (params->spectrum) {
            sdsclear(buffer->spectrum);
            for (uint32_t i = 0; i < grid.nfreq; ++i) {
                double freq = grid.fmin + ((double)i * grid.fstep);
                float magnitude = grid.use_aov ? ((target_statistic(buffer, params) == STATISTIC_BAYES)
                                                      ? buffer->power[i]
                                                      : aov_likelihood_from_r2(buffer->power[i], params->nterms, grid.aov_n_eff))
                                               : correct_ihs_res(buffer->power[i], params->nterms);
                if (!float_is_finite_bits(magnitude)) magnitude = 0.0f;
                appendFreq(freq, magnitude, grid.precision, params->outputPeriod, &buffer->spectrum, &stringBuff[0]);
            }
        }

        if (!ops->returns_peaks || want_grid) {
            if (!ops->returns_peaks) {
                target_scan_power_peaks(buffer, params, &grid);
            }
        }

        int candidate_count = (int)buffer->nPeaks;
        if (grid.use_aov) {
            aov_sort_peaks(buffer->peaks, candidate_count, buffer, params, grid.df);
            if (params->mode == 0 && target_statistic(buffer, params) == STATISTIC_BAYES) {
                for (int k = 0; k < candidate_count; ++k) {
                    float r2 = aov_get_stat(buffer, params, buffer->peaks[k].freq);
                    buffer->peaks[k].r2 = float_is_finite_bits(r2) ? r2 : 0.0f;
                }
            }
        } else {
            sortPeaks(buffer->peaks, candidate_count, buffer, params, grid.df);
        }

        if (!params->prewhiten) break;
        if (candidate_count <= 0 || selected_count >= params->npeaks) break;

        peak_t selected = buffer->peaks[0];
        if (selected.p <= 0.0f || !float_is_finite_bits(selected.p)) break;

        eval_result_t prewhiten_result = eval_prewhiten(buffer, params, eval_method, selected.freq);
        float threshold_stat = prewhiten_result.stat;
        if (!float_is_finite_bits(threshold_stat) || threshold_stat < params->r2_threshold) break;

        selected_peaks[selected_count++] = selected;
        refresh_weighted_signal_buffer(buffer, params->epsilon);
    } while (params->prewhiten && selected_count < params->npeaks);

    if (spectrum_prewhiten && selected_count > 0 && spectrum_columns == (uint32_t)selected_count && spectrum_columns < spectrum_capacity) {
        if (grid.nfreq > 0U &&
            ops->run_sweep(ops->user_ctx, device_id, buffer, params, grid.fmin, grid.fstep, grid.nfreq, grid.df, grid.threshold, grid.use_aov, true) != 0) {
            fprintf(stderr, "Offload final spectrum pass failed for %s\n", in_file);
            goto cleanup;
        }
        capture_spectrum_column(buffer, params, eval_method, grid.use_aov, false, grid.aov_n_eff, grid.fmin, grid.fstep, grid.nfreq, params->nterms,
                                spectrum_matrix, spectrum_columns++);
    }

    if (params->prewhiten) {
        buffer->peaks = selected_peaks;
        buffer->nPeaks = (uint32_t)selected_count;
    }

    target_finalize_output(in_file, label, buffer, params, &grid, batch, spectrum_prewhiten, spectrum_matrix, spectrum_columns, stringBuff);
    free(spectrum_matrix);
    buffer->peaks = peak_base;
    buffer->nPeaks = 0;
    return;

cleanup:
    free(spectrum_matrix);
    buffer->peaks = peak_base;
    buffer->nPeaks = 0;
}

void process_targets(void *data, long i, int thread_id) {
    parameters *params = (parameters *)data;

    if (!params->buffers[thread_id]->allocated) {
        if (alloc_buffer(params->buffers[thread_id], params) != 0) {
            exit(EXIT_FAILURE);
        }
    }
    process_target(kv_A(params->targets, i).path, kv_A(params->targets, i).label, params->buffers[thread_id], params, true, NULL);

    int total = (int)kv_size(params->targets);
    int permile = total / 1000;
    if (permile == 0) permile = 1;
    int current = __sync_add_and_fetch(&params->iter_count, 1);
    if (current % permile == 0 || current >= total) {
        float progress = (float)current * 100.0f / (float)total;
        double elapsed = elapsed_seconds_since(&params->batch_start_time);
        char time_buf[64];
        if (elapsed > 0.001 && current > 0) {
            double remaining_sec = (double)(total - current) * elapsed / (double)current;
            format_time_remaining(remaining_sec, time_buf, sizeof(time_buf));
        } else {
            snprintf(time_buf, sizeof(time_buf), "calculating...");
        }
        printf("\rComputation in progress: %.1f%% complete | %s%s", progress, time_buf, current >= total ? "\n" : "");
        fflush(stdout);
    }
}

#endif
