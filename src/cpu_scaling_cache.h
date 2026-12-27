#ifndef IHSNPEAKS_CPU_SCALING_CACHE_H
#define IHSNPEAKS_CPU_SCALING_CACHE_H

#include <errno.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include "nufft/nufft1.h"
#include "utils/conv_scaling.h"

#ifndef IHSNPEAKS_VARIANT_NAME
#    define IHSNPEAKS_VARIANT_NAME "native"
#endif

static inline bool cpu_scaling_cache_path(char *out, size_t cap) {
    const char *home = getenv("HOME");
    if (!home || home[0] == '\0') return false;
    int n = snprintf(out, cap, "%s/.ihsnpeaks/cpu_scaling.conf", home);
    return n > 0 && (size_t)n < cap;
}

static inline bool cpu_scaling_load_variant(const char *variant_name, nufft1_scaling_t *out, conv_scaling_t *conv_out, char *best_variant_out, size_t best_cap,
                                            double *cpu_lc_per_s_out) {
    char path[512];
    if (!cpu_scaling_cache_path(path, sizeof(path))) return false;
    FILE *fp = fopen(path, "r");
    if (!fp) return false;

    bool found = false;
    bool in_section = false;
    bool has_conv = false;
    nufft1_scaling_t tmp;
    if (out) {
        tmp = *out;
    } else {
        memset(&tmp, 0, sizeof(tmp));
    }
    conv_scaling_t ctmp = conv_scaling_defaults();
    ctmp.valid = 0U;

    char line[512];
    while (fgets(line, sizeof(line), fp)) {
        size_t len = strlen(line);
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) line[--len] = '\0';
        if (len == 0 || line[0] == '#') continue;
        if (line[0] == '[' && line[len - 1] == ']') {
            line[len - 1] = '\0';
            in_section = (variant_name && strcmp(line + 1, variant_name) == 0);
            if (in_section) found = true;
            continue;
        }
        char *eq = strchr(line, '=');
        if (!eq) continue;
        *eq = '\0';
        const char *k = line;
        const char *v = eq + 1;
        if (!in_section) {
            if (strcmp(k, "best_variant") == 0 && best_variant_out && best_cap > 0) {
                snprintf(best_variant_out, best_cap, "%s", v);
            } else if (strcmp(k, "cpu_lc_per_s") == 0 && cpu_lc_per_s_out) {
                *cpu_lc_per_s_out = strtod(v, NULL);
            }
            continue;
        }
        if (strcmp(k, "f_alpha") == 0)
            tmp.f_alpha = strtod(v, NULL);
        else if (strcmp(k, "f_b_alpha") == 0)
            tmp.f_b_alpha = strtod(v, NULL);
        else if (strcmp(k, "f_b_fft_ratio") == 0)
            tmp.f_b_fft_ratio = strtod(v, NULL);
        else if (strcmp(k, "f_b_fft_fuse") == 0)
            tmp.f_b_fft_fuse = (int)strtol(v, NULL, 10);
        else if (strcmp(k, "f_bitrev_cobravo") == 0)
            tmp.f_bitrev_cobravo = (int)strtol(v, NULL, 10);
        else if (strcmp(k, "pswf21_beta") == 0)
            tmp.pswf21_beta = strtod(v, NULL);
        else if (strcmp(k, "pswf21_pre") == 0)
            tmp.pswf21_pre = strtod(v, NULL);
        else if (strcmp(k, "pswf21_gamma") == 0)
            tmp.pswf21_gamma = strtod(v, NULL);
        else if (strcmp(k, "pswf43_beta") == 0)
            tmp.pswf43_beta = strtod(v, NULL);
        else if (strcmp(k, "pswf43_pre") == 0)
            tmp.pswf43_pre = strtod(v, NULL);
        else if (strcmp(k, "pswf43_gamma") == 0)
            tmp.pswf43_gamma = strtod(v, NULL);
        else if (strcmp(k, "bench_score_ns") == 0)
            tmp.bench_score_ns = strtod(v, NULL);
        else if (strcmp(k, "gb_strat") == 0 && conv_parse_bucket_csv(v, ctmp.gb_strat, CONV_STRAT_COUNT))
            has_conv = true;
        else if (strcmp(k, "bls_single_strat") == 0 && conv_parse_bucket_csv(v, ctmp.bls_single_strat, CONV_STRAT_COUNT))
            has_conv = true;
        else if (strcmp(k, "bls_multi_strat") == 0 && conv_parse_bucket_csv(v, ctmp.bls_multi_strat, BLS_MULTI_STRAT_COUNT))
            has_conv = true;
        else if (strcmp(k, "unpack_val_strat") == 0 && conv_parse_bucket_csv(v, ctmp.unpack_val_strat, KV_UNPACK_VAL_STRAT_COUNT))
            has_conv = true;
        else if (strcmp(k, "unpack_idx_strat") == 0 && conv_parse_bucket_csv(v, ctmp.unpack_idx_strat, KV_UNPACK_IDX_STRAT_COUNT))
            has_conv = true;
    }
    fclose(fp);
    if (found && out) *out = tmp;
    if (found && conv_out) {
        if (has_conv) {
            ctmp.valid = 1U;
            *conv_out = ctmp;
        } else {
            conv_out->valid = 0U;
        }
    }
    return found;
}

typedef struct {
    char name[64];
    nufft1_scaling_t scaling;
    conv_scaling_t conv;
} cpu_scaling_entry_t;

typedef struct {
    char best_variant[64];
    double cpu_lc_per_s;
    double cpu_bls_pts_per_s; /* weighted M * nfreq * widths / s across host CPUs */
    double cpu_gb_pts_per_s;  /* weighted M * nfreq / s across host CPUs */
    cpu_scaling_entry_t entries[32];
    int n_entries;
} cpu_scaling_cache_t;

static inline bool cpu_scaling_cache_load(cpu_scaling_cache_t *cache) {
    if (!cache) return false;
    memset(cache, 0, sizeof(*cache));
    char path[512];
    if (!cpu_scaling_cache_path(path, sizeof(path))) return false;
    FILE *fp = fopen(path, "r");
    if (!fp) return false;

    int cur_idx = -1;
    char line[512];
    while (fgets(line, sizeof(line), fp)) {
        size_t len = strlen(line);
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) line[--len] = '\0';
        if (len == 0 || line[0] == '#') continue;
        if (line[0] == '[' && line[len - 1] == ']') {
            line[len - 1] = '\0';
            if (cache->n_entries < 32) {
                cur_idx = cache->n_entries++;
                snprintf(cache->entries[cur_idx].name, sizeof(cache->entries[cur_idx].name), "%s", line + 1);
                memset(&cache->entries[cur_idx].scaling, 0, sizeof(nufft1_scaling_t));
                cache->entries[cur_idx].conv = conv_scaling_defaults();
                cache->entries[cur_idx].conv.valid = 0U;
            } else {
                cur_idx = -1;
            }
            continue;
        }
        char *eq = strchr(line, '=');
        if (!eq) continue;
        *eq = '\0';
        const char *k = line;
        const char *v = eq + 1;
        if (cur_idx < 0) {
            if (strcmp(k, "best_variant") == 0) {
                snprintf(cache->best_variant, sizeof(cache->best_variant), "%s", v);
            } else if (strcmp(k, "cpu_lc_per_s") == 0) {
                cache->cpu_lc_per_s = strtod(v, NULL);
            } else if (strcmp(k, "cpu_bls_pts_per_s") == 0) {
                cache->cpu_bls_pts_per_s = strtod(v, NULL);
            } else if (strcmp(k, "cpu_gb_pts_per_s") == 0) {
                cache->cpu_gb_pts_per_s = strtod(v, NULL);
            }
            continue;
        }
        nufft1_scaling_t *s = &cache->entries[cur_idx].scaling;
        conv_scaling_t *c = &cache->entries[cur_idx].conv;
        if (strcmp(k, "f_alpha") == 0)
            s->f_alpha = strtod(v, NULL);
        else if (strcmp(k, "f_b_alpha") == 0)
            s->f_b_alpha = strtod(v, NULL);
        else if (strcmp(k, "f_b_fft_ratio") == 0)
            s->f_b_fft_ratio = strtod(v, NULL);
        else if (strcmp(k, "f_b_fft_fuse") == 0)
            s->f_b_fft_fuse = (int)strtol(v, NULL, 10);
        else if (strcmp(k, "f_bitrev_cobravo") == 0)
            s->f_bitrev_cobravo = (int)strtol(v, NULL, 10);
        else if (strcmp(k, "pswf21_beta") == 0)
            s->pswf21_beta = strtod(v, NULL);
        else if (strcmp(k, "pswf21_pre") == 0)
            s->pswf21_pre = strtod(v, NULL);
        else if (strcmp(k, "pswf21_gamma") == 0)
            s->pswf21_gamma = strtod(v, NULL);
        else if (strcmp(k, "pswf43_beta") == 0)
            s->pswf43_beta = strtod(v, NULL);
        else if (strcmp(k, "pswf43_pre") == 0)
            s->pswf43_pre = strtod(v, NULL);
        else if (strcmp(k, "pswf43_gamma") == 0)
            s->pswf43_gamma = strtod(v, NULL);
        else if (strcmp(k, "bench_score_ns") == 0)
            s->bench_score_ns = strtod(v, NULL);
        else if (strcmp(k, "gb_strat") == 0 && conv_parse_bucket_csv(v, c->gb_strat, CONV_STRAT_COUNT))
            c->valid = 1U;
        else if (strcmp(k, "bls_single_strat") == 0 && conv_parse_bucket_csv(v, c->bls_single_strat, CONV_STRAT_COUNT))
            c->valid = 1U;
        else if (strcmp(k, "bls_multi_strat") == 0 && conv_parse_bucket_csv(v, c->bls_multi_strat, BLS_MULTI_STRAT_COUNT))
            c->valid = 1U;
        else if (strcmp(k, "unpack_val_strat") == 0 && conv_parse_bucket_csv(v, c->unpack_val_strat, KV_UNPACK_VAL_STRAT_COUNT))
            c->valid = 1U;
        else if (strcmp(k, "unpack_idx_strat") == 0 && conv_parse_bucket_csv(v, c->unpack_idx_strat, KV_UNPACK_IDX_STRAT_COUNT))
            c->valid = 1U;
    }
    fclose(fp);
    return true;
}

static inline void cpu_scaling_cache_upsert(cpu_scaling_cache_t *cache, const char *name, const nufft1_scaling_t *sc, const conv_scaling_t *conv) {
    if (!cache || !name || !sc) return;
    for (int i = 0; i < cache->n_entries; ++i) {
        if (strcmp(cache->entries[i].name, name) == 0) {
            cache->entries[i].scaling = *sc;
            if (conv && conv->valid) cache->entries[i].conv = *conv;
            return;
        }
    }
    if (cache->n_entries < 32) {
        snprintf(cache->entries[cache->n_entries].name, sizeof(cache->entries[cache->n_entries].name), "%s", name);
        cache->entries[cache->n_entries].scaling = *sc;
        if (conv && conv->valid) {
            cache->entries[cache->n_entries].conv = *conv;
        } else {
            cache->entries[cache->n_entries].conv = conv_scaling_defaults();
            cache->entries[cache->n_entries].conv.valid = 0U;
        }
        cache->n_entries++;
    }
}

static inline bool cpu_scaling_save_entries_ex(const cpu_scaling_entry_t *entries, int n_entries, const char *best_variant, double cpu_lc_per_s,
                                               double cpu_bls_pts_per_s, double cpu_gb_pts_per_s);

static inline bool cpu_scaling_cache_save(const cpu_scaling_cache_t *cache) {
    if (!cache) return false;
    return cpu_scaling_save_entries_ex(cache->entries, cache->n_entries, cache->best_variant, cache->cpu_lc_per_s, cache->cpu_bls_pts_per_s,
                                       cache->cpu_gb_pts_per_s);
}

static inline bool cpu_scaling_save_entries(const cpu_scaling_entry_t *entries, int n_entries, const char *best_variant, double cpu_lc_per_s) {
    return cpu_scaling_save_entries_ex(entries, n_entries, best_variant, cpu_lc_per_s, 0.0, 0.0);
}

static inline bool cpu_scaling_save_entries_ex(const cpu_scaling_entry_t *entries, int n_entries, const char *best_variant, double cpu_lc_per_s,
                                               double cpu_bls_pts_per_s, double cpu_gb_pts_per_s) {
    const char *home = getenv("HOME");
    if (!home || home[0] == '\0') return false;
    char dir[512], path[576], tmp[600];
    snprintf(dir, sizeof(dir), "%s/.ihsnpeaks", home);
    if (mkdir(dir, 0755) != 0 && errno != EEXIST) return false;
    snprintf(path, sizeof(path), "%s/cpu_scaling.conf", dir);
    snprintf(tmp, sizeof(tmp), "%s.tmp", path);

    FILE *fp = fopen(tmp, "w");
    if (!fp) return false;
    fprintf(fp, "# ihsnpeaks host CPU NuFFT + convolution scaling constants v2\n");
    fprintf(fp, "best_variant=%s\n", (best_variant && best_variant[0]) ? best_variant : IHSNPEAKS_VARIANT_NAME);
    fprintf(fp, "cpu_lc_per_s=%.3f\n", cpu_lc_per_s);
    if (cpu_bls_pts_per_s > 0.0) fprintf(fp, "cpu_bls_pts_per_s=%.3f\n", cpu_bls_pts_per_s);
    if (cpu_gb_pts_per_s > 0.0) fprintf(fp, "cpu_gb_pts_per_s=%.3f\n", cpu_gb_pts_per_s);
    fprintf(fp, "\n");
    for (int i = 0; i < n_entries; ++i) {
        const nufft1_scaling_t *s = &entries[i].scaling;
        const conv_scaling_t *c = &entries[i].conv;
        fprintf(fp, "[%s]\n", entries[i].name);
        fprintf(fp, "f_alpha=%.9g\n", s->f_alpha);
        fprintf(fp, "f_b_alpha=%.9g\n", s->f_b_alpha);
        fprintf(fp, "f_b_fft_ratio=%.9g\n", s->f_b_fft_ratio);
        fprintf(fp, "f_b_fft_fuse=%d\n", s->f_b_fft_fuse);
        fprintf(fp, "f_bitrev_cobravo=%d\n", s->f_bitrev_cobravo);
        fprintf(fp, "pswf21_beta=%.9g\n", s->pswf21_beta);
        fprintf(fp, "pswf21_pre=%.9g\n", s->pswf21_pre);
        fprintf(fp, "pswf21_gamma=%.9g\n", s->pswf21_gamma);
        fprintf(fp, "pswf43_beta=%.9g\n", s->pswf43_beta);
        fprintf(fp, "pswf43_pre=%.9g\n", s->pswf43_pre);
        fprintf(fp, "pswf43_gamma=%.9g\n", s->pswf43_gamma);
        fprintf(fp, "bench_score_ns=%.6f\n", s->bench_score_ns);
        if (c->valid) {
            char csv[64];
            conv_format_bucket_csv(c->gb_strat, csv, sizeof(csv));
            fprintf(fp, "gb_strat=%s\n", csv);
            conv_format_bucket_csv(c->bls_single_strat, csv, sizeof(csv));
            fprintf(fp, "bls_single_strat=%s\n", csv);
            conv_format_bucket_csv(c->bls_multi_strat, csv, sizeof(csv));
            fprintf(fp, "bls_multi_strat=%s\n", csv);
            conv_format_bucket_csv(c->unpack_val_strat, csv, sizeof(csv));
            fprintf(fp, "unpack_val_strat=%s\n", csv);
            conv_format_bucket_csv(c->unpack_idx_strat, csv, sizeof(csv));
            fprintf(fp, "unpack_idx_strat=%s\n", csv);
        }
        fprintf(fp, "\n");
    }
    fclose(fp);
    return rename(tmp, path) == 0;
}

static inline void cpu_scaling_apply_cached(void) {
    nufft1_scaling_t sc = *nufft1_get_scaling();
    conv_scaling_t conv = conv_scaling_defaults();
    conv.valid = 0U;
    if (cpu_scaling_load_variant(IHSNPEAKS_VARIANT_NAME, &sc, &conv, NULL, 0, NULL)) {
        nufft1_set_scaling(&sc);
        if (conv.valid) {
            conv_set_scaling(&conv);
        }
    }
    conv_apply_env_override();
}

#endif /* IHSNPEAKS_CPU_SCALING_CACHE_H */
