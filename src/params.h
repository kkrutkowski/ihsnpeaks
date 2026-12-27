#ifndef PARAMS_H
#define PARAMS_H

#include <errno.h>
#include <klib/ketopt.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "metadata.h"
#include "utils/readout.h"

#include "utils/common.h"

// Function to initialize parameters with default values
static parameters init_parameters(int argc, char *argv[]) {
    parameters params = {0};

    params.target = (char *)malloc((strlen(argv[1]) + 1) * sizeof(char));  // +1 for the null terminator
    if (!params.target) {
        fprintf(stderr, "Failed to allocate target path\n");
        exit(EXIT_FAILURE);
    }
    strcpy(params.target, argv[1]);  // Copy the string

    params.fmax = 0.0f;
    params.threshold = 10.0 * M_LN10;
    params.oversamplingFactor = 5.0;
    params.epsilon = 0.001;
    params.gbAlpha = 0.125f;
    params.gbClamp = 4.0;
    params.blsMinRelWidth = 0.01;
    params.blsMaxRelWidth = 0.5;
    params.blsWidthCount = 10;
    params.npeaks = 10;
    params.columns = 5;
    params.nterms = 3;
    params.detrend_degree = 3;
    params.detrend_norm = NORM_L2;
    params.defaultGridRatio = 128;
    params.gridRatio = 128;
    params.gridMode = NUFFT1_PSWF43;
    params.mode = 2;
    params.r2_threshold = 0.05;
    params.periodogramMethod = PERIODOGRAM_AUTO;
    params.statistic = STATISTIC_AUTO;
    params.gbEvalMode = GB_EVAL_GBLS;
    params.sortMode = SORT_MODE_AUTO;
    params.norm = NORM_L2;
    params.bind_mode = BIND_AUTO;
    params.offloadMode = OFFLOAD_MODE_AUTO;
    params.gridPrecision = GRID_PRECISION_FP32;
    params.numOffloadDevices = 0;

    return params;
}

static void (*g_print_offload_devices_fn)(FILE *) = NULL;

void print_parameters(parameters *params) {
    printf("Parsed parameters:\n");
    printf("\tTarget: %s\n", params->target);
    printf("\tTarget kind: %s\n", params->isList ? "list" : (params->isFile ? "file" : "directory"));
    printf("\tPrefix: %s\n", params->prefix ? params->prefix : "(none)");
    printf("\tMaximum frequency: %.2f\n", params->fmax);
    printf("\tMinimum frequency: %.2f\n", params->fmin);
    printf("\tOversampling Factor: %.2f\n", params->oversamplingFactor);
    printf("\tDetection threshold: %.2f\n", params->threshold * M_LOG10E);
    printf("\tExpected systemic variation: %.1e\n", params->epsilon);
    if (params->periodogramMethod == PERIODOGRAM_AUTO) {
        if (params->isFile && params->hasSingleResolved) {
            printf("\tPeriodogram method: %s (auto)\n", params->singleResolvedUseAov ? "aov" : "ihs");
        } else {
            printf("\tPeriodogram method: auto (%s)\n", params->autoAllowAov ? "AoV enabled" : "IHS only");
        }
    } else {
        printf("\tPeriodogram method: %s\n", periodogram_method_name(params->periodogramMethod));
    }
    if (params->statistic == STATISTIC_AUTO) {
        if (params->isFile && params->hasSingleResolved) {
            printf("\tStatistic: %s (auto)\n", statistic_name(params->singleResolvedStatistic));
        } else {
            printf("\tStatistic: auto\n");
        }
    } else {
        printf("\tStatistic: %s\n", statistic_name(params->statistic));
    }
    printf("\tNorm: %s\n", norm_name(params->norm));
    const eval_method_t *method = eval_method_for_params(params);
    printf("\tPeak evaluation: %s\n", method->name);
    if (method->uses_duration_grid) {
        if (params->blsWidthCount == 0) {
            printf("\tBLS relative durations: %.6g .. %.6g (dense / all widths)\n", params->blsMinRelWidth, params->blsMaxRelWidth);
        } else {
            printf("\tBLS relative durations: %.6g .. %.6g (%d)\n", params->blsMinRelWidth, params->blsMaxRelWidth, params->blsWidthCount);
        }
    } else {
        printf("\tGaussian blur alpha: %.6g\n", params->gbAlpha);
        if (params->gbClamp >= 1.0) {
            printf("\tGaussian blur clamp: %.6g\n", params->gbClamp);
        } else {
            printf("\tGaussian blur clamp: disabled (%.6g)\n", params->gbClamp);
        }
    }
    if (params->sortMode == SORT_MODE_AUTO && params->maxLen > 0U) {
        sort_mode_t resolved_sort;
        if (method->uses_duration_grid) {
            int w_min = 1, w_max = 1;
            bls_width_bounds(params, (int)params->maxLen, &w_min, &w_max);
            resolved_sort = sort_resolve_bls(SORT_MODE_AUTO, params->maxLen, w_min);
        } else {
            int r = gb_convolution_radius(params->maxLen, params->gbAlpha);
            resolved_sort = sort_resolve_gb(SORT_MODE_AUTO, params->maxLen, r);
        }
        printf("\tPhase sort: auto (%s for N=%u)\n", sort_mode_name(resolved_sort), params->maxLen);
    } else {
        printf("\tPhase sort: %s\n", sort_mode_name(params->sortMode));
    }
    {
        char conv_summary[160];
        conv_format_summary(conv_get_scaling(), conv_summary, sizeof(conv_summary));
        printf("\tConvolution strategy: %s\n", conv_summary);
    }
    printf("\tNpeaks: %d\n", params->npeaks);
    printf("\tColumns: %d\n", params->columns);
    printf("\tNterms: %d\n", params->nterms);
    printf("\tDetrending degree: %d\n", params->detrend_degree);
    printf("\tDetrending norm: %s\n", norm_name(params->detrend_norm));
    printf("\tSpectrum: %s\n", params->spectrum ? "true" : "false");
    printf("\tPrewhiten: %s\n", params->prewhiten ? "true" : "false");
    printf("\tOutput period: %s\n", params->outputPeriod ? "true" : "false");
    printf("\tIs file: %s\n", params->isFile ? "true" : "false");
    printf("\tIDLE: %s\n", params->idle ? "true" : "false");
    printf("\tBind: %s\n", params->bind_mode == BIND_FALSE    ? "false"
                           : params->bind_mode == BIND_STRICT ? "strict"
                           : params->bind_mode == BIND_CACHE  ? "cache"
                                                              : "auto");
    printf("\tOffload mode: %s\n", params->offloadMode == OFFLOAD_MODE_OFF    ? "off (CPU only)"
                                   : params->offloadMode == OFFLOAD_MODE_ALL  ? "all GPUs (-1)"
                                   : params->offloadMode == OFFLOAD_MODE_LIST ? "explicit device list"
                                                                              : "auto (default GPU)");
    printf("\tGrid precision: %s\n", params->gridPrecision == GRID_PRECISION_FP16 ? "fp16" : "fp32");
    printf("\tLargest file's length: %i\n", params->maxLen);
    printf("\tAverage file's length: %llu\n", (unsigned long long)params->avgLen);
    printf("\tRead buffer size: %i\n", params->maxSize);
    printf("\tNuFFT grid: pswf%i\n", params->gridMode);
    printf("\tNuFFT plan length: %i\n", params->gridLen);
    printf("\tNuFFT output block length: %i\n", params->outputLen);
    printf("\tNuFFT breadth SIMD lanes: %i\n", nufft1_breadth_lanes());
    printf("\tMaximum target frequencies: %i\n", params->maxFreqCount);
    printf("\tNumber of worker threads available: %i\n", params->jobs);
    if (!params->isFile) {
        printf("\n");
    }
}

static inline int alloc_buffers(parameters *params) {
    if (params->nbuffers <= 0) return 0;
    params->buffers = calloc((size_t)params->nbuffers, sizeof(buffer_t *));
    if (!params->buffers) return -1;
    for (int i = 0; i < params->nbuffers; i++) {
        params->buffers[i] = calloc(1, sizeof(buffer_t));
        if (!params->buffers[i]) return -1;
    }
    return 0;
}

// Free allocated memory for parameters
void free_parameters(parameters *params) {
    free_nufft_plan(params);
    free(params->target);  // Free the allocated string
    free(params->prefix);  // Optional photometry path prefix
    params->prefix = NULL;
    free_targets(&params->targets);
    if (params->buffers) {
        for (int i = 0; i < params->nbuffers; i++) {
            if (params->buffers[i]) {
                free_buffer(params->buffers[i]);
                free(params->buffers[i]);
            }
        }
        free(params->buffers);
        params->buffers = NULL;
    }
    params->nbuffers = 0;
    if (params->outFile) {
        free(params->outFile);
        params->outFile = NULL;
    }
    if (params->mutex_initialized) {
        pthread_mutex_destroy(&params->mutex);
        params->mutex_initialized = false;
    }
}

void print_help(char **argv) {
    printf("ihsnpeaks %s\n", IHSNPEAKS_VERSION);
    printf("Usage: %s target fmax [options]\n", argv[0]);
    printf("\n");
    printf("Positional arguments:\n");
    printf("  target                   .dat/.fits light curve, directory of .dat/.fits files, or a .tsv\n");
    printf("                           list of photometry files (first column, extra columns ignored)\n");
    printf("  fmax                     Upper bound of the frequency grid \n");
    printf("\n");
    printf("Options:\n");
    printf("  -d, --degree, --terms     Set the number of harmonics used for computation (default: 3)\n");
    printf("  -m, --mode                Peak evaluation mode (0-6, default:2):\n");
    printf("                            \t0 NuFFT-based grid only\n");
    printf("                            \t1 reevaluate up to n strongest above-threshold grid peaks\n");
    printf("                            \t2 like 1, plus binary search maximum refinement\n");
    printf("                            \t3 evaluate all local peaks, then binary-search the n strongest\n");
    printf("                            \t4 evaluate and binary-search every local peak\n");
    printf("                            \t5 like 2, but use a dense direct evaluation grid\n");
    printf("                            \t6 like 4, but dense direct evaluation replaces the NuFFT grid\n");
    printf("  -t, --threshold           Set the peak detection threshold (default: 10.0)\n");
    printf("  -e, --eval, --evaluate    Peak evaluation: gbls|gbl, gbaw|gba, or bls; gbls/gbaw accept [alpha], bls accepts [a,b,count]\n");
    printf("                            \t(default: gbls[0.125]; bls default: bls[0.01,0.5,10]; count=0 enables dense all-width BLS)\n");
    printf("  -f, --fmin                Lower bound of the frequency grid (default: 0.0)\n");
    printf("  -g, --g, --grid           Periodogram method: auto (IHS if N_eff > d^4, else AoV; default) or explicit ihs/aov/aovmh/aobmhw/chi/chi2/fastchi2\n");
    printf("  -s, --save, --spectrum    Print generated spectra into .tsv files (default: false)\n");
    printf("  -i, --idle                Use idle-type compute threads (default: false)\n");
    printf("  -o, --oversampling        Set expected number of frequencies per main lobe (default: 5.0)\n");
    printf("  -n, --peaks               Set the maximum number of peaks (default: 10)\n");
    printf("  -c, --columns             Number of top peaks to display in terminal and write to output (default: 5, 0 = all)\n");
    printf("  -j, --jobs                Limit of the number of worker threads used for computation (default: 0)\n");
    printf("  -b, --bind                Thread binding: 0|false|no, 1|true|strict|s, 2|auto (default), 3|cache|c;\n");
    printf(
        "                            shortcuts: -b=s/-bs (strict), -b=c/-bc (cache); long form: --bind=s/--bind=c; auto: strict if multi-NUMA, false "
        "otherwise\n");
    printf("  -p, --prewhiten           Attenuate detected variability modes\n");
    printf("                            \tbefore appending next peaks to the list (default: false)\n");
    printf("      --prefix              Prefix prepended to the photometry file/directory, or to every relative\n");
    printf("                            path listed in a .tsv list. The list file itself is never prefixed.\n");
    printf("                            Relative list entries resolve against the current directory (default: none)\n");
    printf("      --epsilon             Set expected systemic variation (default: 0.001)\n");
    printf("      --statistic           Statistic type: bayes (Relative Evidence Ratio), raw (Classical NLL), or corrected (IHS-only Wilkie correction;\n");
    printf("                            default: raw for IHS and AoV with 10*N_eff >= d^4, bayes for AoV with 10*N_eff < d^4)\n");
    printf("      --norm                Fitting norm: l2 (standard least-squares, default) or l1 (IRLS L1 fitting for gbls)\n");
    printf("      --clamp               Set GBLS scale clamping range (default: 4.0; lower values >= 1.0 correspond to more aggressive clamping,\n");
    printf("                            1.0 locks positive scale to 1.0, and values < 1.0 including zero or negative disable clamping entirely)\n");
    printf("      --sort                Phase-folding sort algorithm (default: auto):\n");
    printf("                            \tauto (pick coarsest 6-10 bit counting sort with bin <= sigma/4, else 16-bit rhsort),\n");
    printf("                            \t6|7|8|9|10 (key bits) or 64|128|256|512|1024 (bins) for counting sort,\n");
    printf("                            \t16|65536|true|exact|strict|rh|rhsort for full 16-bit Robin Hood sort\n");
    printf("      --ddet, --detrending-degree\n");
    printf("                            Trigonometric polynomial detrending degree (default: 3, 0 = constant only)\n");
    printf("      --detrend-norm, --dnorm\n");
    printf("                            Detrending norm: l2 (least-squares, default) or l1 (IRLS L1 fitting)\n");
    printf("      --nfft, --nufft, --nufft1\n");
    printf("                            NuFFT backend: 43|pswf43 or 21|pswf21 (default: pswf43)\n");
    printf("      --offload[=SPEC]      Vulkan GPU offload (modes m0-m6; auto-enabled on device 0 when calibrated/beneficial):\n");
    printf("                            \t0 (default GPU), -1 or - (all GPUs), [0,1,2] (explicit device queue), off|none|cpu (CPU only)\n");
    printf("      --fp16, --precision   Grid precision: fp32 (default) or fp16 (requires GPU FP16 support)\n");
    printf("\n");
    printf("      --debug               Print parameters before the computation (default: false)\n");
    printf("      --period              Print periods instead of frequencies (not recommended; frequency output is preferred)\n");
    printf("      --generate[=LEVEL]    Calibrate hardware topology, CPU NuFFT scaling, Vulkan pipelines/autotune,\n");
    printf("                            and GPU+spares heuristics into ~/.ihsnpeaks/ and exit.\n");
    printf("                            LEVEL: fast (quick), standard, or exhaustive (default)\n\n");
    printf("  -h, --help                Display this help message and exit\n\n");
    printf("Available Vulkan offload targets:\n");
    if (g_print_offload_devices_fn) {
        g_print_offload_devices_fn(stdout);
    } else {
        printf("  (Vulkan offload not compiled into this build)\n");
    }
    printf("\nExample:\n");
    printf("  %s /path/to/target.dat 10.0 -o 10.0 -t15.0 --peaks=5 --debug -s \n", argv[0]);
    printf("  %s /path/to/list.tsv 10.0 --prefix /data/phot/ -o 10.0\n", argv[0]);
    printf("      (reads /data/phot/<entry> for every relative list entry; writes /path/to/list.out.tsv)\n");
}

static bool parse_offload_spec(const char *arg, parameters *params) {
    if (!arg || arg[0] == '\0' || strcasecmp(arg, "auto") == 0) {
        params->offloadMode = OFFLOAD_MODE_AUTO;
        params->numOffloadDevices = 0;
        return true;
    }
    if (strcasecmp(arg, "off") == 0 || strcasecmp(arg, "none") == 0 || strcasecmp(arg, "cpu") == 0 || strcasecmp(arg, "false") == 0) {
        params->offloadMode = OFFLOAD_MODE_OFF;
        params->numOffloadDevices = 0;
        return true;
    }
    if (strcmp(arg, "-") == 0 || strcasecmp(arg, "all") == 0) {
        params->offloadMode = OFFLOAD_MODE_ALL;
        params->numOffloadDevices = 0;
        return true;
    }

    /* Check for single signed integer (negative -> all GPUs, >= 0 -> explicit device ID) */
    const char *p = arg;
    while (*p == ' ' || *p == '\t') ++p;
    if (*p != '[') {
        errno = 0;
        char *end = NULL;
        long single = strtol(p, &end, 10);
        if (errno == 0 && end != p) {
            while (*end == ' ' || *end == '\t') ++end;
            if (*end == '\0') {
                if (single < 0) {
                    params->offloadMode = OFFLOAD_MODE_ALL;
                    params->numOffloadDevices = 0;
                    return true;
                }
                if (single > INT_MAX) return false;
                params->offloadMode = OFFLOAD_MODE_LIST;
                params->offloadDevices[0] = (int)single;
                params->numOffloadDevices = 1;
                return true;
            }
        }
    }

    /* Parse comma-separated list, optionally wrapped in [ ... ] */
    bool bracketed = false;
    if (*p == '[') {
        bracketed = true;
        ++p;
    }
    int count = 0;
    while (*p != '\0') {
        while (*p == ' ' || *p == '\t') ++p;
        if (bracketed && *p == ']') {
            ++p;
            while (*p == ' ' || *p == '\t') ++p;
            if (*p != '\0') return false;
            break;
        }
        errno = 0;
        char *end = NULL;
        long val = strtol(p, &end, 10);
        if (errno != 0 || end == p || val < 0 || val > INT_MAX) return false;
        if (count >= MAX_OFFLOAD_DEVICES) return false;
        params->offloadDevices[count++] = (int)val;
        p = end;
        while (*p == ' ' || *p == '\t') ++p;
        if (*p == ',') {
            ++p;
            continue;
        }
        if (bracketed && *p == ']') {
            ++p;
            while (*p == ' ' || *p == '\t') ++p;
            if (*p != '\0') return false;
            break;
        }
        if (!bracketed && *p == '\0') break;
        return false;
    }
    if (count == 0) return false;
    params->offloadMode = OFFLOAD_MODE_LIST;
    params->numOffloadDevices = count;
    return true;
}

static bool parse_nufft_mode(const char *arg, nufft1_mode *mode) {
    if (strcmp(arg, "43") == 0 || strcmp(arg, "pswf43") == 0) {
        *mode = NUFFT1_PSWF43;
        return true;
    }
    if (strcmp(arg, "21") == 0 || strcmp(arg, "pswf21") == 0) {
        *mode = NUFFT1_PSWF21;
        return true;
    }
    return false;
}

static bool parse_periodogram_method(const char *arg, periodogram_method *method) {
    if (strcmp(arg, "ihs") == 0) {
        *method = PERIODOGRAM_IHS;
        return true;
    }
    if (strcmp(arg, "aov") == 0) {
        *method = PERIODOGRAM_AOV;
        return true;
    }
    if (strcmp(arg, "aovmh") == 0) {
        *method = PERIODOGRAM_AOVMH;
        return true;
    }
    if (strcmp(arg, "aobmhw") == 0) {
        *method = PERIODOGRAM_AOBMHW;
        return true;
    }
    if (strcmp(arg, "chi") == 0) {
        *method = PERIODOGRAM_CHI;
        return true;
    }
    if (strcmp(arg, "chi2") == 0) {
        *method = PERIODOGRAM_CHI2;
        return true;
    }
    if (strcmp(arg, "fastchi2") == 0) {
        *method = PERIODOGRAM_FASTCHI2;
        return true;
    }
    return false;
}

static bool parse_sort_mode(const char *arg, sort_mode_t *out) {
    if (!arg || arg[0] == '\0' || !out) return false;
    if (strcasecmp(arg, "auto") == 0) {
        *out = SORT_MODE_AUTO;
        return true;
    }
    if (strcmp(arg, "6") == 0 || strcmp(arg, "64") == 0) {
        *out = SORT_MODE_CSORT_6;
        return true;
    }
    if (strcmp(arg, "7") == 0 || strcmp(arg, "128") == 0) {
        *out = SORT_MODE_CSORT_7;
        return true;
    }
    if (strcmp(arg, "8") == 0 || strcmp(arg, "256") == 0) {
        *out = SORT_MODE_CSORT_8;
        return true;
    }
    if (strcmp(arg, "9") == 0 || strcmp(arg, "512") == 0) {
        *out = SORT_MODE_CSORT_9;
        return true;
    }
    if (strcmp(arg, "10") == 0 || strcmp(arg, "1024") == 0) {
        *out = SORT_MODE_CSORT_10;
        return true;
    }
    if (strcmp(arg, "16") == 0 || strcmp(arg, "65536") == 0 || strcasecmp(arg, "true") == 0 || strcasecmp(arg, "exact") == 0 ||
        strcasecmp(arg, "strict") == 0 || strcasecmp(arg, "rh") == 0 || strcasecmp(arg, "rhsort") == 0) {
        *out = SORT_MODE_RHSORT_16;
        return true;
    }
    return false;
}

static bool parse_eval(const char *arg, parameters *params) {
    const char *open = strchr(arg, '[');
    const char *name_end = open ? open : arg + strlen(arg);
    size_t name_len = (size_t)(name_end - arg);
    char name[16];
    if (name_len == 0 || name_len >= sizeof(name)) return false;
    memcpy(name, arg, name_len);
    name[name_len] = '\0';

    if (open) {
        const char *close = strchr(open + 1, ']');
        if (!close || close[1] != '\0') return false;
        if (strcmp(name, "bls") == 0) {
            errno = 0;
            char *parse_end = NULL;
            double a = strtod(open + 1, &parse_end);
            if (errno != 0 || parse_end == open + 1 || *parse_end != ',' || !isfinite(a)) return false;
            const char *second = parse_end + 1;
            errno = 0;
            double b = strtod(second, &parse_end);
            if (errno != 0 || parse_end == second || *parse_end != ',' || !isfinite(b)) return false;
            const char *third = parse_end + 1;
            errno = 0;
            long count = strtol(third, &parse_end, 10);
            if (errno != 0 || parse_end == third || parse_end != close || count < 0 || count > INT32_MAX) return false;
            double min_width = a < b ? a : b;
            double max_width = a < b ? b : a;
            if (!(min_width >= 1.0e-3) || !(max_width < 1.0)) {
                fprintf(stderr, "Invalid BLS relative duration bounds %.6g, %.6g. Expected 1e-3 <= min(a,b) <= max(a,b) < 1.\n", a, b);
                return false;
            }
            params->blsMinRelWidth = min_width;
            params->blsMaxRelWidth = max_width;
            params->blsWidthCount = (int)count;
        } else {
            errno = 0;
            char *parse_end = NULL;
            float parsed_alpha = strtof(open + 1, &parse_end);
            if (errno != 0 || parse_end != close || !isfinite(parsed_alpha)) return false;
            if (parsed_alpha < 0.0f) {
                fprintf(stderr, "Warning: Gaussian blur alpha %.6g is below 0.0; clamping to 0.0.\n", parsed_alpha);
                parsed_alpha = 0.0f;
            }
            if (parsed_alpha > 1.0f) {
                fprintf(stderr, "Warning: Gaussian blur alpha %.6g is above 1.0; clamping to 1.0.\n", parsed_alpha);
                parsed_alpha = 1.0f;
            }
            params->gbAlpha = parsed_alpha;
        }
    }

    if (strcmp(name, "gbls") == 0 || strcmp(name, "gbl") == 0) {
        params->gbEvalMode = GB_EVAL_GBLS;
        return true;
    }
    if (strcmp(name, "gbaw") == 0 || strcmp(name, "gba") == 0) {
        params->gbEvalMode = GB_EVAL_GBAW;
        return true;
    }
    if (strcmp(name, "bls") == 0) {
        if (!open) {
            if (!(params->blsMinRelWidth >= 1.0e-3) || !(params->blsMaxRelWidth < 1.0) || params->blsWidthCount < 0) return false;
        }
        params->gbEvalMode = GB_EVAL_BLS;
        return true;
    }
    return false;
}

static const char *find_matching_longopt(const char *token, const ko_longopt_t *longopts) {
    if (!token || !longopts || token[0] != '-' || token[1] == '-' || token[1] == '\0') return NULL;
    const char *body = token + 1;
    const char *eq = strchr(body, '=');
    size_t len = eq ? (size_t)(eq - body) : strlen(body);
    if (len < 3U) return NULL;
    const char *partial = NULL;
    int partial_count = 0;
    for (int k = 0; longopts[k].name != NULL; ++k) {
        if (strncmp(body, longopts[k].name, len) == 0) {
            if (longopts[k].name[len] == '\0') return longopts[k].name;
            partial = longopts[k].name;
            ++partial_count;
        }
    }
    return partial_count == 1 ? partial : NULL;
}

static inline bool parse_strict_int_arg(const char *arg, long min_val, long max_val, int *out) {
    if (!arg || arg[0] == '\0') return false;
    errno = 0;
    char *end = NULL;
    long v = strtol(arg, &end, 10);
    if (errno != 0 || end == arg || *end != '\0' || v < min_val || v > max_val) return false;
    *out = (int)v;
    return true;
}

static inline bool parse_strict_double_arg(const char *arg, double *out) {
    if (!arg || arg[0] == '\0') return false;
    errno = 0;
    char *end = NULL;
    double v = strtod(arg, &end);
    if (end == arg || *end != '\0' || !isfinite(v)) return false;
    if (errno == ERANGE && fabs(v) > 1.0) return false;
    *out = v;
    return true;
}

static void fail_single_hyphen_cluster(int argc, char *argv[], const ketopt_t *opt, const ko_longopt_t *longopts) {
    const char *tok = (opt->i > 0 && opt->i < argc) ? argv[opt->i] : "";
    const char *match = find_matching_longopt(tok, longopts);
    if (match) {
        fprintf(stderr,
                "Invalid single-hyphen option '%s': long options must start with '--' (did you mean '--%s'?). Single-hyphen flag clustering is not allowed.\n",
                tok, match);
    } else {
        fprintf(stderr, "Invalid single-hyphen option '%s': combining flags without spaces is not allowed (separate them with spaces, e.g. '-s -p').\n", tok);
    }
    exit(EXIT_FAILURE);
}

static const char *find_opt_token_for_arg(int argc, char *argv[], const ketopt_t *opt) {
    if (!opt || !opt->arg) return NULL;
    for (int idx = 1; idx < argc; ++idx) {
        if (argv[idx]) {
            size_t len = strlen(argv[idx]);
            if (opt->arg >= argv[idx] && opt->arg <= argv[idx] + len) return argv[idx];
        }
    }
    return NULL;
}

static void fail_numeric_option(const char *opt_name, const char *arg, const char *tok, const char *expected, const ko_longopt_t *longopts) {
    const char *match = (tok && tok[0] == '-' && tok[1] != '-') ? find_matching_longopt(tok, longopts) : NULL;
    if (match) {
        fprintf(stderr, "Invalid single-hyphen option '%s': long options must start with '--' (did you mean '--%s'?).\n", tok, match);
    } else {
        fprintf(stderr, "Invalid value '%s' for option '%s'. Expected %s.\n", arg ? arg : "", opt_name, expected);
    }
    exit(EXIT_FAILURE);
}

static inline void check_unbundled_short_flag(int argc, char *argv[], const ketopt_t *opt, const ko_longopt_t *longopts) {
    if (opt->longidx == -1 && opt->pos > 0 && opt->i > 0 && opt->i < argc && argv[opt->i][opt->pos] != '\0') {
        fail_single_hyphen_cluster(argc, argv, opt, longopts);
    }
}

// Function to parse command-line arguments into a parameters struct
static parameters read_parameters(int argc, char *argv[]) {
    parameters params = init_parameters(argc, &argv[0]);

    enum {
        OPT_CLAMP = 0xF3,
        OPT_DETREND_NORM = 0xF4,
        OPT_DDET = 0xF5,
        OPT_NORM = 0xF6,
        OPT_STATISTIC = 0xF7,
        OPT_PERIOD = 0xF8,
        OPT_EPSILON = 0xF9,
        OPT_NUFFT = 0xFA,
        OPT_DEBUG = 0xFC,
        OPT_STRIP = 0xFD,
        OPT_PACK = 0xFE,
        OPT_GENERATE = 0xFB,
        OPT_PREFIX = 0x100,
        OPT_OFFLOAD = 0x101,
        OPT_FP16 = 0x102,
        OPT_PRECISION = 0x103,
        OPT_SORT = 0x104
    };  // OPT_PREWHITEN = 0xFB,

    // Define long options
    static ko_longopt_t longopts[] = {// impement the "generate mode" separately, precomputing the FFTW plans and saving them to /opt/ihnspeaks
                                      {"peaks", ko_required_argument, 'n'},
                                      {"degree", ko_required_argument, 'd'},
                                      {"terms", ko_required_argument, 'd'},
                                      {"ddet", ko_required_argument, OPT_DDET},
                                      {"detrending-degree", ko_required_argument, OPT_DDET},
                                      {"detrend-norm", ko_required_argument, OPT_DETREND_NORM},
                                      {"dnorm", ko_required_argument, OPT_DETREND_NORM},
                                      {"threshold", ko_required_argument, 't'},
                                      {"fmin", ko_required_argument, 'f'},
                                      {"oversampling", ko_required_argument, 'o'},
                                      {"epsilon", ko_required_argument, OPT_EPSILON},
                                      {"statistic", ko_required_argument, OPT_STATISTIC},
                                      {"norm", ko_required_argument, OPT_NORM},
                                      {"clamp", ko_required_argument, OPT_CLAMP},
                                      {"eval", ko_required_argument, 'e'},
                                      {"evaluate", ko_required_argument, 'e'},
                                      {"mode", ko_required_argument, 'm'},
                                      {"g", ko_required_argument, 'g'},
                                      {"grid", ko_required_argument, 'g'},
                                      {"nfft", ko_required_argument, OPT_NUFFT},
                                      {"nufft", ko_required_argument, OPT_NUFFT},
                                      {"nufft1", ko_required_argument, OPT_NUFFT},
                                      {"jobs", ko_required_argument, 'j'},
                                      {"bind", ko_required_argument, 'b'},
                                      {"save", ko_no_argument, 's'},
                                      {"spectrum", ko_no_argument, 's'},
                                      {"columns", ko_required_argument, 'c'},
                                      {"idle", ko_no_argument, 'i'},
                                      {"prewhiten", ko_no_argument, 'p'},
                                      {"help", ko_no_argument, 'h'},
                                      {"debug", ko_no_argument, OPT_DEBUG},
                                      {"period", ko_no_argument, OPT_PERIOD},
                                      // Negative cases, corresponding to long arguments only;
                                      {"strip", ko_no_argument, OPT_STRIP},
                                      {"pack", ko_no_argument, OPT_PACK},
                                      {"generate", ko_no_argument, OPT_GENERATE},
                                      {"prefix", ko_required_argument, OPT_PREFIX},
                                      {"offload", ko_optional_argument, OPT_OFFLOAD},
                                      {"fp16", ko_no_argument, OPT_FP16},
                                      {"precision", ko_required_argument, OPT_PRECISION},
                                      {"sort", ko_required_argument, OPT_SORT},
                                      {NULL, 0, 0}};

    // Validate positional fmax (argv[2])
    double parsed_fmax = 0.0;
    if (!parse_strict_double_arg(argv[2], &parsed_fmax) || !(parsed_fmax > 0.0) || !float_is_finite_bits((float)parsed_fmax) || !((float)parsed_fmax > 0.0f)) {
        fprintf(stderr, "Invalid fmax '%s'. Expected a positive finite number.\n", argv[2]);
        exit(EXIT_FAILURE);
    }
    params.fmax = (float)parsed_fmax;

    // Initialize ketopt, skipping the first two positional arguments
    ketopt_t opt = KETOPT_INIT;
    opt.ind = 2;  // Start parsing options from argv[2]

    int c;
    while ((c = ketopt(&opt, argc, argv, 1, "o:d:n:c:t:f:e:j:m:g:b:siph", longopts)) != -1) {
        // printf("argument: %c", c);
        switch (c) {
            case 'o': {
                double val = 0.0;
                if (!parse_strict_double_arg(opt.arg, &val) || !(val > 0.0) || !float_is_finite_bits((float)val) || !((float)val > 0.0f)) {
                    fail_numeric_option("-o", opt.arg, find_opt_token_for_arg(argc, argv, &opt), "a positive finite number", longopts);
                }
                params.oversamplingFactor = (float)val;
                break;
            }
            case 'n': {
                int val = 0;
                if (!parse_strict_int_arg(opt.arg, 0, INT_MAX, &val)) {
                    fail_numeric_option("-n", opt.arg, find_opt_token_for_arg(argc, argv, &opt), "a non-negative integer", longopts);
                }
                params.npeaks = val;
                break;
            }
            case 'c': {
                int val = 0;
                if (!parse_strict_int_arg(opt.arg, 0, INT_MAX, &val)) {
                    fail_numeric_option("-c", opt.arg, find_opt_token_for_arg(argc, argv, &opt), "a non-negative integer", longopts);
                }
                params.columns = val;
                break;
            }
            case 'd': {
                int val = 0;
                if (!parse_strict_int_arg(opt.arg, 1, INT_MAX, &val)) {
                    fail_numeric_option("-d", opt.arg, find_opt_token_for_arg(argc, argv, &opt), "a positive integer", longopts);
                }
                params.nterms = val;
                break;
            }
            case 't': {
                double val = 0.0;
                if (!parse_strict_double_arg(opt.arg, &val) || !float_is_finite_bits((float)(val * M_LN10))) {
                    fail_numeric_option("-t", opt.arg, find_opt_token_for_arg(argc, argv, &opt), "a finite number", longopts);
                }
                params.threshold = (float)(val * M_LN10);
                break;
            }
            case 'f': {
                double val = 0.0;
                if (!parse_strict_double_arg(opt.arg, &val) || val < 0.0 || !float_is_finite_bits((float)val)) {
                    fail_numeric_option("-f", opt.arg, find_opt_token_for_arg(argc, argv, &opt), "a non-negative finite number", longopts);
                }
                params.fmin = (float)val;
                break;
            }
            case 'e':
                if (!parse_eval(opt.arg, &params)) {
                    fprintf(stderr, "Invalid evaluation '%s'. Expected gbls/gbl or gbaw/gba with optional [alpha], or bls[a,b,count].\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                break;
            case 'j': {
                int val = 0;
                if (!parse_strict_int_arg(opt.arg, 0, INT_MAX, &val)) {
                    fail_numeric_option("-j", opt.arg, find_opt_token_for_arg(argc, argv, &opt), "a non-negative integer", longopts);
                }
                params.jobs = val;
                break;
            }
            case 'b': {
                const char *bind_arg = opt.arg;
                if (bind_arg[0] == '=') bind_arg++;
                if (strcmp(bind_arg, "0") == 0 || strcmp(bind_arg, "false") == 0 || strcmp(bind_arg, "no") == 0) {
                    params.bind_mode = BIND_FALSE;
                } else if (strcmp(bind_arg, "1") == 0 || strcmp(bind_arg, "true") == 0 || strcmp(bind_arg, "strict") == 0 || strcmp(bind_arg, "s") == 0) {
                    params.bind_mode = BIND_STRICT;
                } else if (strcmp(bind_arg, "2") == 0 || strcmp(bind_arg, "auto") == 0) {
                    params.bind_mode = BIND_AUTO;
                } else if (strcmp(bind_arg, "3") == 0 || strcmp(bind_arg, "cache") == 0 || strcmp(bind_arg, "c") == 0) {
                    params.bind_mode = BIND_CACHE;
                } else {
                    fprintf(stderr, "Invalid bind mode '%s'. Expected 0|false|no, 1|true|strict|s, 2|auto, or 3|cache|c.\n", bind_arg);
                    exit(EXIT_FAILURE);
                }
                break;
            }
            case 'm':
                errno = 0;
                char *mode_end = NULL;
                long parsed_mode = strtol(opt.arg, &mode_end, 10);
                if (errno != 0 || mode_end == opt.arg || *mode_end != '\0' || parsed_mode < 0 || parsed_mode > 6) {
                    fprintf(stderr, "Invalid mode '%s'. Expected an integer from 0 to 6.\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                params.mode = (int)parsed_mode;
                break;
            case 'g':
                if (!parse_periodogram_method(opt.arg, &params.periodogramMethod)) {
                    fprintf(stderr, "Invalid periodogram method '%s'. Expected ihs, aov, aovmh, aobmhw, chi, chi2, or fastchi2.\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                break;
            case 's':
                check_unbundled_short_flag(argc, argv, &opt, longopts);
                params.spectrum = true;
                break;
            case OPT_STATISTIC:
                if (strcmp(opt.arg, "bayes") == 0) {
                    params.statistic = STATISTIC_BAYES;
                } else if (strcmp(opt.arg, "raw") == 0) {
                    params.statistic = STATISTIC_RAW;
                } else if (strcmp(opt.arg, "corrected") == 0) {
                    params.statistic = STATISTIC_CORRECTED;
                } else {
                    fprintf(stderr, "Invalid statistic '%s'. Expected 'bayes', 'raw', or 'corrected'.\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                break;
            case OPT_DDET: {
                int parsed_ddet = 0;
                if (!parse_strict_int_arg(opt.arg, 0, INT_MAX, &parsed_ddet)) {
                    fprintf(stderr, "Invalid detrending degree '%s'. Expected non-negative integer.\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                params.detrend_degree = parsed_ddet;
                break;
            }
            case OPT_DETREND_NORM:
                if (strcasecmp(opt.arg, "l1") == 0) {
                    params.detrend_norm = NORM_L1;
                } else if (strcasecmp(opt.arg, "l2") == 0) {
                    params.detrend_norm = NORM_L2;
                } else {
                    fprintf(stderr, "Invalid detrending norm '%s'. Expected 'l1' or 'l2'.\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                break;
            case OPT_NORM:
                if (strcasecmp(opt.arg, "l1") == 0) {
                    params.norm = NORM_L1;
                } else if (strcasecmp(opt.arg, "l2") == 0) {
                    params.norm = NORM_L2;
                } else {
                    fprintf(stderr, "Invalid norm '%s'. Expected 'l1' or 'l2'.\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                break;
            case OPT_CLAMP: {
                double val = 0.0;
                if (!parse_strict_double_arg(opt.arg, &val)) {
                    fail_numeric_option("--clamp", opt.arg, find_opt_token_for_arg(argc, argv, &opt), "a finite number", longopts);
                }
                params.gbClamp = val;
                break;
            }
            case OPT_EPSILON: {
                double val = 0.0;
                if (!parse_strict_double_arg(opt.arg, &val) || val < 0.0 || !float_is_finite_bits((float)val)) {
                    fail_numeric_option("--epsilon", opt.arg, NULL, "a non-negative finite number", longopts);
                }
                params.epsilon = (float)val;
                break;
            }
            case OPT_NUFFT:
                if (!parse_nufft_mode(opt.arg, &params.gridMode)) {
                    fprintf(stderr, "Invalid NuFFT backend '%s'. Expected 43, pswf43, 21, or pswf21.\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                break;
            case 'p':
                check_unbundled_short_flag(argc, argv, &opt, longopts);
                params.prewhiten = true;
                // printf("Prewhitening\n");
                break;
            case OPT_DEBUG:
                params.debug = true;
                break;
            case OPT_PERIOD:
                params.outputPeriod = true;
                break;
            case 'i':
                check_unbundled_short_flag(argc, argv, &opt, longopts);
                params.idle = true;
                break;
            case 'h':
                check_unbundled_short_flag(argc, argv, &opt, longopts);
                print_help(argv);
                exit(0);
                break;
            case OPT_PACK:
                print_help(argv);
                exit(0);
                break;
            case OPT_STRIP:
                print_help(argv);
                exit(0);
                break;
            case OPT_GENERATE:
                params.generate = true;
                break;
            case OPT_PREFIX:
                free(params.prefix);
                if (opt.arg && opt.arg[0] != '\0') {
                    params.prefix = strdup(opt.arg);
                    if (!params.prefix) {
                        fprintf(stderr, "Failed to allocate prefix string\n");
                        exit(EXIT_FAILURE);
                    }
                } else {
                    params.prefix = NULL;
                }
                break;
            case OPT_OFFLOAD:
                if (!parse_offload_spec(opt.arg, &params)) {
                    fprintf(stderr, "Invalid --offload specification '%s'. Expected auto, off|none|cpu, 0, -1|-, or [0,1,2].\n", opt.arg ? opt.arg : "");
                    exit(EXIT_FAILURE);
                }
                break;
            case OPT_FP16:
                params.gridPrecision = GRID_PRECISION_FP16;
                break;
            case OPT_PRECISION:
                if (strcasecmp(opt.arg, "fp32") == 0 || strcasecmp(opt.arg, "f32") == 0 || strcasecmp(opt.arg, "float") == 0) {
                    params.gridPrecision = GRID_PRECISION_FP32;
                } else if (strcasecmp(opt.arg, "fp16") == 0 || strcasecmp(opt.arg, "f16") == 0 || strcasecmp(opt.arg, "half") == 0) {
                    params.gridPrecision = GRID_PRECISION_FP16;
                } else {
                    fprintf(stderr, "Invalid --precision '%s'. Expected 'fp32' or 'fp16'.\n", opt.arg);
                    exit(EXIT_FAILURE);
                }
                break;
            case OPT_SORT:
                if (!parse_sort_mode(opt.arg, &params.sortMode)) {
                    fprintf(stderr,
                            "Invalid --sort '%s'. Expected auto, 6|7|8|9|10 (bits), 64|128|256|512|1024 (bins), or 16|65536|true|exact|strict|rh|rhsort.\n",
                            opt.arg ? opt.arg : "");
                    exit(EXIT_FAILURE);
                }
                break;
            case '?': {
                const char *bad = NULL;
                if (opt.i > 0 && opt.i < argc && argv[opt.i][0] == '-') {
                    bad = argv[opt.i];
                } else if (opt.i > 0 && opt.i - 1 < argc && argv[opt.i - 1][0] == '-') {
                    bad = argv[opt.i - 1];
                }
                if (bad) {
                    const char *match = find_matching_longopt(bad, longopts);
                    if (match) {
                        fprintf(stderr, "Invalid single-hyphen option '%s': long options must start with '--' (did you mean '--%s'?).\n", bad, match);
                    } else {
                        fprintf(stderr, "Unknown or ambiguous option '%s'\n", bad);
                    }
                } else {
                    fprintf(stderr, "Unknown or ambiguous option\n");
                }
                exit(EXIT_FAILURE);
            }
            case ':': {
                const char *missing = NULL;
                if (opt.i > 0 && opt.i < argc && argv[opt.i][0] == '-') {
                    missing = argv[opt.i];
                } else if (opt.i > 0 && opt.i - 1 < argc && argv[opt.i - 1][0] == '-') {
                    missing = argv[opt.i - 1];
                }
                if (missing) {
                    fprintf(stderr, "Missing argument for option '%s'\n", missing);
                } else {
                    fprintf(stderr, "Missing argument for option\n");
                }
                exit(EXIT_FAILURE);
            }
        }
    }
    if (params.fmax <= params.fmin) {
        fprintf(stderr, "Invalid frequency range: fmax (%.6g) must be greater than fmin (%.6g).\n", (double)params.fmax, (double)params.fmin);
        exit(EXIT_FAILURE);
    }
    if (params.mode == 0 && params.columns > 0 && params.npeaks > params.columns) {
        params.npeaks = params.columns;
    }
    if (params.norm == NORM_L1 && params.gbEvalMode != GB_EVAL_GBLS) {
        fprintf(
            stderr,
            "Warning: --norm=l1 is currently supported only with GBLS evaluation (-e gbls). Ignoring --norm=l1 and using default L2 norm for %s evaluation.\n",
            eval_method_for_mode(params.gbEvalMode)->name);
        params.norm = NORM_L2;
    }
    if (params.periodogramMethod == PERIODOGRAM_AUTO) {
        if (params.statistic == STATISTIC_BAYES) {
            params.periodogramMethod = PERIODOGRAM_AOV;
        } else if (params.statistic == STATISTIC_CORRECTED) {
            params.periodogramMethod = PERIODOGRAM_IHS;
        }
    }
    if (params.statistic == STATISTIC_CORRECTED && periodogram_uses_aov(params.periodogramMethod)) {
        fprintf(stderr, "--statistic corrected is only supported for the IHS periodogram.\n");
        exit(EXIT_FAILURE);
    }
    if (params.statistic == STATISTIC_CORRECTED && mode_uses_direct_eval_grid(params.mode)) {
        fprintf(stderr, "--statistic corrected is not supported with direct-evaluation modes (-m >= 5).\n");
        exit(EXIT_FAILURE);
    }
    if (params.statistic == STATISTIC_BAYES && params.periodogramMethod == PERIODOGRAM_IHS) {
        fprintf(stderr, "--statistic bayes is only supported for the AoV periodogram.\n");
        exit(EXIT_FAILURE);
    }
    params.isFile = process_path(&params);
    return params;
}

// Invert correct_ihs_res using the false position (regula falsi) method.
static inline double correct_ihs_threshold(const double threshold, const int n) {
    if (!double_is_finite_bits(threshold) || threshold <= 0.0) return 0.0;
    const double tol = 1e-5;
    const int max_iter = 10;
    double low = 0.0, high = (threshold > 1.0 ? threshold : 1.0);
    for (int expand = 0; expand < 1024 && correct_ihs_res(high, n) - threshold < 0.0; ++expand) {
        double next_high = high * 2.0;
        if (!double_is_finite_bits(next_high)) return high;
        high = next_high;
    }
    double x = high;
    for (int i = 0; i < max_iter; i++) {
        double f_low = correct_ihs_res(low, n) - threshold;
        double f_high = correct_ihs_res(high, n) - threshold;
        double denom = f_high - f_low;
        if (!double_is_finite_bits(denom) || denom == 0.0) break;
        x = low - f_low * (high - low) / denom;
        double f_x = correct_ihs_res(x, n) - threshold;
        if (fabs(f_x) < tol) break;
        if (f_x * f_low < 0.0)
            high = x;
        else
            low = x;
    }
    return x;
}

static inline double correct_aov_threshold(const double threshold, const int degree, const int n_eff) {
    if (n_eff <= (2 * degree) + 1) return INFINITY;
    double low = 0.0;
    double high = 1.0 - 1.0e-12;
    for (int i = 0; i < 80; ++i) {
        double mid = 0.5 * (low + high);
        double value = lnFAP((2 * degree) + 1, 1, mid, n_eff);
        if (!double_is_finite_bits(value) || value >= threshold) {
            high = mid;
        } else {
            low = mid;
        }
    }
    return high;
}

static inline double correct_threshold(const parameters *params, const buffer_t *buffer) {
    const bool use_aov = target_uses_aov(buffer, params);
    const eval_method_t *method = eval_method_for_params(params);
    if (mode_uses_direct_eval_grid(params->mode)) return params->threshold;
    if (eval_method_uses_direct_grid(method, use_aov, params->mode)) return params->threshold;
    if (use_aov) {
        if (target_statistic(buffer, params) == STATISTIC_BAYES) return params->threshold;
        return correct_aov_threshold(params->threshold, params->nterms, periodogram_effective_n(buffer));
    }
    if (mode_uses_direct_gb_grid(params->mode)) return params->threshold;
    return correct_ihs_threshold(params->threshold, params->nterms);
}

#endif  // PARAMS_H
