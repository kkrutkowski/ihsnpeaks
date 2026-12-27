#ifndef FTEST_H
#define FTEST_H

#include "bls.h"
#include "common.h"
#include "conv_scaling.h"
#include "gb.h"
#include "simd.h"
#include "sort.h"

typedef eval_result_t (*eval_score_fn)(buffer_t* buffer, const parameters* params, double freq, bool prewhiten);
typedef float (*eval_rank_result_fn)(const eval_result_t* result);
typedef float (*eval_rank_peak_fn)(const peak_t* peak);
typedef double (*eval_direct_step_fn)(uint32_t n, double time_span, const parameters* params);

typedef struct {
    const char* name;
    const char* stat_label;
    const char* width_label;
    const char* peak_power_label;
    eval_score_fn score;
    eval_rank_result_fn rank_result;
    eval_rank_peak_fn rank_peak;
    eval_direct_step_fn direct_frequency_step;
    bool direct_replaces_aov;
    bool uses_duration_grid;
} eval_method_t;

static inline float eval_rank_result_by_stat(const eval_result_t* result) { return result ? result->stat : 0.0f; }

static inline float eval_rank_result_by_likelihood(const eval_result_t* result) { return result ? result->likelihood : 0.0f; }

static inline float eval_rank_peak_by_stat(const peak_t* peak) { return peak ? peak->r2 : 0.0f; }

static inline float eval_rank_peak_by_likelihood(const peak_t* peak) { return peak ? peak->p : 0.0f; }

static inline double eval_gb_direct_frequency_step(uint32_t n, double time_span, const parameters* params) {
    return gb_direct_frequency_step(n, time_span, params->oversamplingFactor, params->gbAlpha);
}

static inline double eval_bls_direct_frequency_step(uint32_t n, double time_span, const parameters* params) {
    (void)n;
    return bls_direct_frequency_step(time_span, params->oversamplingFactor, params->blsMinRelWidth);
}

static inline eval_result_t eval_score_gbls(buffer_t* buffer, const parameters* params, double freq, bool prewhiten) {
    eval_result_t result = {0};
    float likelihood = 0.0f;
    float stat = get_r2(buffer, freq, &result.amp, prewhiten, params->gbAlpha, params->gbClamp, params->norm, params->sortMode, &likelihood);
    if (!float_is_finite_bits(stat)) return result;
    result.stat = stat;
    result.likelihood = likelihood;
    result.valid = float_is_finite_bits(result.likelihood);
    return result;
}

static inline eval_result_t eval_score_gbaw(buffer_t* buffer, const parameters* params, double freq, bool prewhiten) {
    eval_result_t result = {0};
    float likelihood = 0.0f;
    float stat = prewhiten ? get_r2(buffer, freq, &result.amp, true, params->gbAlpha, params->gbClamp, NORM_L2, params->sortMode, &likelihood)
                           : get_gbaw_t(buffer, freq, &result.amp, params->gbAlpha, params->gbClamp, params->sortMode);
    if (!float_is_finite_bits(stat)) return result;
    result.stat = stat;
    result.likelihood = prewhiten ? likelihood : (float)get_z(stat, buffer->n);
    result.valid = float_is_finite_bits(result.likelihood);
    return result;
}

static inline eval_result_t eval_score_bls(buffer_t* buffer, const parameters* params, double freq, bool prewhiten) {
    return get_bls_result(buffer, params, freq, prewhiten);
}

enum { EVAL_METHOD_COUNT = 3 };

static const eval_method_t EVAL_METHODS[EVAL_METHOD_COUNT] = {
    {"gbls", "R2", NULL, "NLL (Base-10)", eval_score_gbls, eval_rank_result_by_stat, eval_rank_peak_by_stat, eval_gb_direct_frequency_step, false, false},
    {"gbaw", "T", NULL, "NLL (Base-10)", eval_score_gbaw, eval_rank_result_by_stat, eval_rank_peak_by_stat, eval_gb_direct_frequency_step, false, false},
    {"bls", "R2", "Duration", "NLL (Base-10)", eval_score_bls, eval_rank_result_by_likelihood, eval_rank_peak_by_likelihood, eval_bls_direct_frequency_step,
     true, true},
};

static inline unsigned eval_method_index(gb_eval_mode mode) {
    unsigned idx = (unsigned)mode;
    return idx < EVAL_METHOD_COUNT ? idx : 0U;
}

static inline const eval_method_t* eval_method_for_mode(gb_eval_mode mode) { return &EVAL_METHODS[eval_method_index(mode)]; }

static inline const eval_method_t* eval_method_for_params(const parameters* params) { return eval_method_for_mode(params->gbEvalMode); }

static inline bool eval_method_uses_direct_grid(const eval_method_t* method, bool use_aov, int mode) {
    return mode_uses_direct_eval_grid(mode) && (!use_aov || (method && method->direct_replaces_aov));
}

static inline eval_result_t get_eval_result(buffer_t* buffer, const parameters* params, const eval_method_t* method, double freq) {
    const eval_method_t* selected = method ? method : eval_method_for_params(params);
    return selected->score(buffer, params, freq, false);
}

static inline float get_eval_likelihood(buffer_t* buffer, const parameters* params, const eval_method_t* method, double freq, float* amp, float* stat) {
    const eval_method_t* selected = method ? method : eval_method_for_params(params);
    if (!amp) {
        if (selected->score == eval_score_gbls) {
            float likelihood = 0.0f;
            float s = get_r2(buffer, freq, NULL, false, params->gbAlpha, params->gbClamp, params->norm, params->sortMode, &likelihood);
            if (stat) *stat = float_is_finite_bits(s) ? s : 0.0f;
            return (float_is_finite_bits(s) && float_is_finite_bits(likelihood)) ? likelihood : 0.0f;
        }
        if (selected->score == eval_score_gbaw) {
            float s = get_gbaw_t(buffer, freq, NULL, params->gbAlpha, params->gbClamp, params->sortMode);
            if (stat) *stat = float_is_finite_bits(s) ? s : 0.0f;
            if (!float_is_finite_bits(s)) return 0.0f;
            float likelihood = (float)get_z(s, buffer->n);
            return float_is_finite_bits(likelihood) ? likelihood : 0.0f;
        }
    }
    eval_result_t result = selected->score(buffer, params, freq, false);
    if (amp) *amp = result.amp;
    if (stat) *stat = result.stat;
    return result.valid ? result.likelihood : 0.0f;
}

static inline float eval_result_rank(const eval_method_t* method, const eval_result_t* result) {
    return method && method->rank_result ? method->rank_result(result) : 0.0f;
}

static inline float eval_peak_rank(const eval_method_t* method, const peak_t* peak) { return method && method->rank_peak ? method->rank_peak(peak) : 0.0f; }

static inline void set_peak_eval_result(peak_t* peak, const eval_result_t* result) {
    peak->p = result->likelihood;
    peak->r2 = result->stat;
    peak->amp = result->amp;
    peak->width = result->width;
}

static inline eval_result_t eval_prewhiten(buffer_t* buffer, const parameters* params, const eval_method_t* method, double freq) {
    const eval_method_t* selected = method ? method : eval_method_for_params(params);
    return selected->score(buffer, params, freq, true);
}

static inline void binsearch_peak(peak_t* peak, buffer_t* buffer, const parameters* params, const eval_method_t* method, double df) {
    const eval_method_t* selected = method ? method : eval_method_for_params(params);
    double step = df;
    eval_result_t best = get_eval_result(buffer, params, selected, peak->freq);
    if (best.valid) {
        set_peak_eval_result(peak, &best);
    } else {
        best.likelihood = peak->p;
        best.stat = peak->r2;
        best.amp = peak->amp;
    }
    float best_rank = eval_result_rank(selected, &best);

    for (int i = 0; i < 12; i++) {
        step *= 0.5;

        double freq_tmp = peak->freq - step;
        if (freq_tmp > 0.0) {
            eval_result_t candidate = get_eval_result(buffer, params, selected, freq_tmp);
            float rank = eval_result_rank(selected, &candidate);
            if (candidate.valid && rank > best_rank) {
                best_rank = rank;
                set_peak_eval_result(peak, &candidate);
                best = candidate;
                peak->freq = freq_tmp;
            }
        }

        freq_tmp = peak->freq + step;
        if (freq_tmp > 0.0) {
            eval_result_t candidate = get_eval_result(buffer, params, selected, freq_tmp);
            float rank = eval_result_rank(selected, &candidate);
            if (candidate.valid && rank > best_rank) {
                best_rank = rank;
                set_peak_eval_result(peak, &candidate);
                best = candidate;
                peak->freq = freq_tmp;
            }
        }
    }
}

static inline bool eval_peak_needs_result(const peak_t* peak) { return !float_is_finite_bits(peak->p) || !float_is_finite_bits(peak->r2) || peak->p <= 0.0f; }

static inline void evaluate_peak_at_current_frequency(peak_t* peak, buffer_t* buffer, const parameters* params, const eval_method_t* method) {
    eval_result_t result = get_eval_result(buffer, params, method, peak->freq);
    if (result.valid) {
        set_peak_eval_result(peak, &result);
    }
}

/* Erlang logarithmic correction.  Reporting transform only: applied to retained
 * peaks (sortPeaks, mode 0) and to spectrum rows, never to the detection grid -
 * params.h pre-inverts it to obtain the raw-sum detection threshold. */
static inline double correct_ihs_res(const double sum, const int n) {
    if (!(sum > 0.0) || !double_is_finite_bits(sum)) return 0.0;

    double logSum = 1.0;
    double term = 1.0;
    for (int i = 1; i < n; i++) {
        term *= sum / (double)i;
        logSum += term;
    }
    if (!(logSum > 0.0) || !double_is_finite_bits(logSum)) return 0.0;

    double result = sum - log(logSum);
    return (result > 0.0 && double_is_finite_bits(result)) ? result : 0.0;
}

static inline void sortPeaks(peak_t* peaks, int length, buffer_t* buf, const parameters* params, double df) {
    const eval_method_t* method = eval_method_for_params(params);
    int i, j;
    peak_t key;

    if (params->mode == 0) {
        for (i = 0; i < length; i++) {
            peaks[i].p = correct_ihs_res(peaks[i].p, params->nterms);
        }  // Erlang's logarithmic correction
    } else {
        for (i = 0; i < length; i++) {
            if (mode_defers_peak_evaluation(params->mode)) {
                evaluate_peak_at_current_frequency(&peaks[i], buf, params, method);
            }
            if (mode_refines_retained_peaks(params->mode)) {
                binsearch_peak(&peaks[i], buf, params, method, df);
            } else if (eval_peak_needs_result(&peaks[i])) {
                evaluate_peak_at_current_frequency(&peaks[i], buf, params, method);
            }
        }

        for (i = 1; i < length; i++) {
            key = peaks[i];
            j = i - 1;
            while (j >= 0 && eval_peak_rank(method, &peaks[j]) < eval_peak_rank(method, &key)) {
                peaks[j + 1] = peaks[j];
                j = j - 1;
            }
            peaks[j + 1] = key;
        }
    }
}

#endif /* FTEST_H */
