#ifndef IHSNPEAKS_CONV_SCALING_H
#define IHSNPEAKS_CONV_SCALING_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

#if !defined(NUFFT1_SCALING_BOOTSTRAP) && defined(__has_include)
#    if __has_include("scaling.h")
#        include "scaling.h"
#    endif
#endif
#include "conv_scaling_generic.h"

typedef enum { CONV_STRAT_SCALAR = 0, CONV_STRAT_PREFIX = 1, CONV_STRAT_INTRAREG = 2, CONV_STRAT_CHUNKED = 3, CONV_STRAT_COUNT = 4 } conv_strat_t;

typedef enum { BLS_MULTI_PREFIX_FLAT = 0, BLS_MULTI_PREFIX_TILED = 1, BLS_MULTI_STRAT_COUNT = 2 } bls_multi_strat_t;

typedef enum { KV_UNPACK_VAL_SCALAR = 0, KV_UNPACK_VAL_SHUFFLE = 1, KV_UNPACK_VAL_GATHER = 2, KV_UNPACK_VAL_STRAT_COUNT = 3 } kv_unpack_val_strat_t;

typedef enum { KV_UNPACK_IDX_SCALAR = 0, KV_UNPACK_IDX_GATHER = 1, KV_UNPACK_IDX_STRAT_COUNT = 2 } kv_unpack_idx_strat_t;

enum { CONV_N_BUCKETS = 6 };

static const int CONV_BUCKET_CALIB_N[CONV_N_BUCKETS] = {64, 256, 1024, 4096, 16384, 65536};

static inline int conv_n_bucket(int n) {
    if (n <= 128) return 0;
    if (n <= 512) return 1;
    if (n <= 2048) return 2;
    if (n <= 8192) return 3;
    if (n <= 32768) return 4;
    return 5;
}

typedef struct {
    uint8_t gb_strat[CONV_N_BUCKETS];
    uint8_t bls_single_strat[CONV_N_BUCKETS];
    uint8_t bls_multi_strat[CONV_N_BUCKETS];
    uint8_t unpack_val_strat[CONV_N_BUCKETS];
    uint8_t unpack_idx_strat[CONV_N_BUCKETS];
    uint8_t valid;
} conv_scaling_t;

static inline conv_scaling_t conv_scaling_defaults(void) {
    conv_scaling_t sc = {
        .gb_strat = {CONV_GB_STRAT_B0, CONV_GB_STRAT_B1, CONV_GB_STRAT_B2, CONV_GB_STRAT_B3, CONV_GB_STRAT_B4, CONV_GB_STRAT_B5},
        .bls_single_strat = {CONV_BLS_SINGLE_STRAT_B0, CONV_BLS_SINGLE_STRAT_B1, CONV_BLS_SINGLE_STRAT_B2, CONV_BLS_SINGLE_STRAT_B3, CONV_BLS_SINGLE_STRAT_B4,
                             CONV_BLS_SINGLE_STRAT_B5},
        .bls_multi_strat = {CONV_BLS_MULTI_STRAT_B0, CONV_BLS_MULTI_STRAT_B1, CONV_BLS_MULTI_STRAT_B2, CONV_BLS_MULTI_STRAT_B3, CONV_BLS_MULTI_STRAT_B4,
                            CONV_BLS_MULTI_STRAT_B5},
        .unpack_val_strat = {CONV_UNPACK_VAL_STRAT_B0, CONV_UNPACK_VAL_STRAT_B1, CONV_UNPACK_VAL_STRAT_B2, CONV_UNPACK_VAL_STRAT_B3, CONV_UNPACK_VAL_STRAT_B4,
                             CONV_UNPACK_VAL_STRAT_B5},
        .unpack_idx_strat = {CONV_UNPACK_IDX_STRAT_B0, CONV_UNPACK_IDX_STRAT_B1, CONV_UNPACK_IDX_STRAT_B2, CONV_UNPACK_IDX_STRAT_B3, CONV_UNPACK_IDX_STRAT_B4,
                             CONV_UNPACK_IDX_STRAT_B5},
        .valid = 1U,
    };
    return sc;
}

static inline const char* conv_strat_name(unsigned strat) {
    switch (strat) {
        case CONV_STRAT_SCALAR:
            return "scalar";
        case CONV_STRAT_PREFIX:
            return "prefix";
        case CONV_STRAT_INTRAREG:
            return "intrareg";
        case CONV_STRAT_CHUNKED:
            return "chunked";
        default:
            return "unknown";
    }
}

static inline const char* conv_strat_short(unsigned strat) {
    switch (strat) {
        case CONV_STRAT_SCALAR:
            return "S";
        case CONV_STRAT_PREFIX:
            return "P";
        case CONV_STRAT_INTRAREG:
            return "I";
        case CONV_STRAT_CHUNKED:
            return "C";
        default:
            return "?";
    }
}

static inline const char* bls_multi_strat_name(unsigned strat) {
    switch (strat) {
        case BLS_MULTI_PREFIX_FLAT:
            return "flat";
        case BLS_MULTI_PREFIX_TILED:
            return "tiled";
        default:
            return "unknown";
    }
}

static inline const char* bls_multi_strat_short(unsigned strat) {
    switch (strat) {
        case BLS_MULTI_PREFIX_FLAT:
            return "F";
        case BLS_MULTI_PREFIX_TILED:
            return "T";
        default:
            return "?";
    }
}

static inline const char* kv_unpack_val_strat_name(unsigned strat) {
    switch (strat) {
        case KV_UNPACK_VAL_SCALAR:
            return "scalar";
        case KV_UNPACK_VAL_SHUFFLE:
            return "shuffle";
        case KV_UNPACK_VAL_GATHER:
            return "gather";
        default:
            return "unknown";
    }
}

static inline const char* kv_unpack_val_strat_short(unsigned strat) {
    switch (strat) {
        case KV_UNPACK_VAL_SCALAR:
            return "S";
        case KV_UNPACK_VAL_SHUFFLE:
            return "H";
        case KV_UNPACK_VAL_GATHER:
            return "G";
        default:
            return "?";
    }
}

static inline const char* kv_unpack_idx_strat_name(unsigned strat) {
    switch (strat) {
        case KV_UNPACK_IDX_SCALAR:
            return "scalar";
        case KV_UNPACK_IDX_GATHER:
            return "gather";
        default:
            return "unknown";
    }
}

static inline const char* kv_unpack_idx_strat_short(unsigned strat) {
    switch (strat) {
        case KV_UNPACK_IDX_SCALAR:
            return "S";
        case KV_UNPACK_IDX_GATHER:
            return "G";
        default:
            return "?";
    }
}

static inline conv_scaling_t* conv_scaling_state(void) {
    static conv_scaling_t g_conv_scaling = {
        .gb_strat = {CONV_GB_STRAT_B0, CONV_GB_STRAT_B1, CONV_GB_STRAT_B2, CONV_GB_STRAT_B3, CONV_GB_STRAT_B4, CONV_GB_STRAT_B5},
        .bls_single_strat = {CONV_BLS_SINGLE_STRAT_B0, CONV_BLS_SINGLE_STRAT_B1, CONV_BLS_SINGLE_STRAT_B2, CONV_BLS_SINGLE_STRAT_B3, CONV_BLS_SINGLE_STRAT_B4,
                             CONV_BLS_SINGLE_STRAT_B5},
        .bls_multi_strat = {CONV_BLS_MULTI_STRAT_B0, CONV_BLS_MULTI_STRAT_B1, CONV_BLS_MULTI_STRAT_B2, CONV_BLS_MULTI_STRAT_B3, CONV_BLS_MULTI_STRAT_B4,
                            CONV_BLS_MULTI_STRAT_B5},
        .unpack_val_strat = {CONV_UNPACK_VAL_STRAT_B0, CONV_UNPACK_VAL_STRAT_B1, CONV_UNPACK_VAL_STRAT_B2, CONV_UNPACK_VAL_STRAT_B3, CONV_UNPACK_VAL_STRAT_B4,
                             CONV_UNPACK_VAL_STRAT_B5},
        .unpack_idx_strat = {CONV_UNPACK_IDX_STRAT_B0, CONV_UNPACK_IDX_STRAT_B1, CONV_UNPACK_IDX_STRAT_B2, CONV_UNPACK_IDX_STRAT_B3, CONV_UNPACK_IDX_STRAT_B4,
                             CONV_UNPACK_IDX_STRAT_B5},
        .valid = 1U,
    };
    return &g_conv_scaling;
}

static inline const conv_scaling_t* conv_get_scaling(void) { return conv_scaling_state(); }

static inline void conv_sanitize_scaling(conv_scaling_t* sc) {
    if (!sc) return;
    for (int b = 0; b < CONV_N_BUCKETS; ++b) {
        if (sc->gb_strat[b] >= CONV_STRAT_COUNT) sc->gb_strat[b] = CONV_STRAT_SCALAR;
        if (sc->bls_single_strat[b] >= CONV_STRAT_COUNT) sc->bls_single_strat[b] = CONV_STRAT_SCALAR;
        if (sc->bls_multi_strat[b] >= BLS_MULTI_STRAT_COUNT) sc->bls_multi_strat[b] = BLS_MULTI_PREFIX_FLAT;
        if (sc->unpack_val_strat[b] >= KV_UNPACK_VAL_STRAT_COUNT) sc->unpack_val_strat[b] = KV_UNPACK_VAL_SCALAR;
        if (sc->unpack_idx_strat[b] >= KV_UNPACK_IDX_STRAT_COUNT) sc->unpack_idx_strat[b] = KV_UNPACK_IDX_SCALAR;
    }
}

static inline void conv_set_scaling(const conv_scaling_t* sc) {
    if (!sc || !sc->valid) return;
    conv_scaling_t tmp = *sc;
    conv_sanitize_scaling(&tmp);
    *conv_scaling_state() = tmp;
}

static inline bool conv_parse_strat_name(const char* s, uint8_t* out) {
    if (!s || !out) return false;
    if (strcasecmp(s, "scalar") == 0 || strcmp(s, "0") == 0) {
        *out = CONV_STRAT_SCALAR;
        return true;
    }
    if (strcasecmp(s, "prefix") == 0 || strcmp(s, "1") == 0) {
        *out = CONV_STRAT_PREFIX;
        return true;
    }
    if (strcasecmp(s, "intrareg") == 0 || strcmp(s, "2") == 0) {
        *out = CONV_STRAT_INTRAREG;
        return true;
    }
    if (strcasecmp(s, "chunked") == 0 || strcmp(s, "3") == 0) {
        *out = CONV_STRAT_CHUNKED;
        return true;
    }
    return false;
}

static inline bool conv_parse_bls_multi_name(const char* s, uint8_t* out) {
    if (!s || !out) return false;
    if (strcasecmp(s, "flat") == 0 || strcmp(s, "0") == 0) {
        *out = BLS_MULTI_PREFIX_FLAT;
        return true;
    }
    if (strcasecmp(s, "tiled") == 0 || strcmp(s, "1") == 0) {
        *out = BLS_MULTI_PREFIX_TILED;
        return true;
    }
    return false;
}

static inline bool conv_parse_unpack_val_name(const char* s, uint8_t* out) {
    if (!s || !out) return false;
    if (strcasecmp(s, "scalar") == 0 || strcmp(s, "0") == 0) {
        *out = KV_UNPACK_VAL_SCALAR;
        return true;
    }
    if (strcasecmp(s, "shuffle") == 0 || strcmp(s, "1") == 0) {
        *out = KV_UNPACK_VAL_SHUFFLE;
        return true;
    }
    if (strcasecmp(s, "gather") == 0 || strcmp(s, "2") == 0) {
        *out = KV_UNPACK_VAL_GATHER;
        return true;
    }
    return false;
}

static inline bool conv_parse_unpack_idx_name(const char* s, uint8_t* out) {
    if (!s || !out) return false;
    if (strcasecmp(s, "scalar") == 0 || strcmp(s, "0") == 0) {
        *out = KV_UNPACK_IDX_SCALAR;
        return true;
    }
    if (strcasecmp(s, "gather") == 0 || strcmp(s, "1") == 0) {
        *out = KV_UNPACK_IDX_GATHER;
        return true;
    }
    return false;
}

/* Optional environment overrides for deterministic cross-strategy testing & A/B benchmarks. */
static inline void conv_apply_env_override(void) {
    conv_scaling_t* sc = conv_scaling_state();
    const char* env_conv = getenv("IHSNPEAKS_CONV_STRAT");
    uint8_t forced = 0;
    if (env_conv && env_conv[0] != '\0' && conv_parse_strat_name(env_conv, &forced)) {
        for (int b = 0; b < CONV_N_BUCKETS; ++b) {
            sc->gb_strat[b] = forced;
            sc->bls_single_strat[b] = forced;
        }
    }
    const char* env_multi = getenv("IHSNPEAKS_BLS_MULTI");
    uint8_t forced_multi = 0;
    if (env_multi && env_multi[0] != '\0' && conv_parse_bls_multi_name(env_multi, &forced_multi)) {
        for (int b = 0; b < CONV_N_BUCKETS; ++b) {
            sc->bls_multi_strat[b] = forced_multi;
        }
    }
    const char* env_uv = getenv("IHSNPEAKS_UNPACK_VAL");
    uint8_t forced_uv = 0;
    if (env_uv && env_uv[0] != '\0' && conv_parse_unpack_val_name(env_uv, &forced_uv)) {
        for (int b = 0; b < CONV_N_BUCKETS; ++b) {
            sc->unpack_val_strat[b] = forced_uv;
        }
    }
    const char* env_ui = getenv("IHSNPEAKS_UNPACK_IDX");
    uint8_t forced_ui = 0;
    if (env_ui && env_ui[0] != '\0' && conv_parse_unpack_idx_name(env_ui, &forced_ui)) {
        for (int b = 0; b < CONV_N_BUCKETS; ++b) {
            sc->unpack_idx_strat[b] = forced_ui;
        }
    }
}

static inline bool conv_parse_bucket_csv(const char* csv, uint8_t out[CONV_N_BUCKETS], unsigned max_val) {
    if (!csv || !out) return false;
    uint8_t tmp[CONV_N_BUCKETS];
    const char* p = csv;
    for (int b = 0; b < CONV_N_BUCKETS; ++b) {
        char* end = NULL;
        long v = strtol(p, &end, 10);
        if (end == p || v < 0 || (unsigned long)v >= (unsigned long)max_val) return false;
        tmp[b] = (uint8_t)v;
        p = end;
        if (b + 1 < CONV_N_BUCKETS) {
            if (*p != ',') return false;
            ++p;
        }
    }
    while (*p == ' ' || *p == '\t') ++p;
    if (*p != '\0') return false;
    memcpy(out, tmp, CONV_N_BUCKETS);
    return true;
}

static inline void conv_format_bucket_csv(const uint8_t vals[CONV_N_BUCKETS], char* buf, size_t cap) {
    snprintf(buf, cap, "%u,%u,%u,%u,%u,%u", (unsigned)vals[0], (unsigned)vals[1], (unsigned)vals[2], (unsigned)vals[3], (unsigned)vals[4], (unsigned)vals[5]);
}

static inline void conv_format_summary(const conv_scaling_t* sc, char* buf, size_t cap) {
    if (!sc) {
        snprintf(buf, cap, "(none)");
        return;
    }
    snprintf(buf, cap, "gb=[%s,%s,%s,%s,%s,%s] bls1=[%s,%s,%s,%s,%s,%s] blsM=[%s,%s,%s,%s,%s,%s] uV=[%s,%s,%s,%s,%s,%s] uI=[%s,%s,%s,%s,%s,%s]",
             conv_strat_short(sc->gb_strat[0]), conv_strat_short(sc->gb_strat[1]), conv_strat_short(sc->gb_strat[2]), conv_strat_short(sc->gb_strat[3]),
             conv_strat_short(sc->gb_strat[4]), conv_strat_short(sc->gb_strat[5]), conv_strat_short(sc->bls_single_strat[0]),
             conv_strat_short(sc->bls_single_strat[1]), conv_strat_short(sc->bls_single_strat[2]), conv_strat_short(sc->bls_single_strat[3]),
             conv_strat_short(sc->bls_single_strat[4]), conv_strat_short(sc->bls_single_strat[5]), bls_multi_strat_short(sc->bls_multi_strat[0]),
             bls_multi_strat_short(sc->bls_multi_strat[1]), bls_multi_strat_short(sc->bls_multi_strat[2]), bls_multi_strat_short(sc->bls_multi_strat[3]),
             bls_multi_strat_short(sc->bls_multi_strat[4]), bls_multi_strat_short(sc->bls_multi_strat[5]), kv_unpack_val_strat_short(sc->unpack_val_strat[0]),
             kv_unpack_val_strat_short(sc->unpack_val_strat[1]), kv_unpack_val_strat_short(sc->unpack_val_strat[2]),
             kv_unpack_val_strat_short(sc->unpack_val_strat[3]), kv_unpack_val_strat_short(sc->unpack_val_strat[4]),
             kv_unpack_val_strat_short(sc->unpack_val_strat[5]), kv_unpack_idx_strat_short(sc->unpack_idx_strat[0]),
             kv_unpack_idx_strat_short(sc->unpack_idx_strat[1]), kv_unpack_idx_strat_short(sc->unpack_idx_strat[2]),
             kv_unpack_idx_strat_short(sc->unpack_idx_strat[3]), kv_unpack_idx_strat_short(sc->unpack_idx_strat[4]),
             kv_unpack_idx_strat_short(sc->unpack_idx_strat[5]));
}

#endif /* IHSNPEAKS_CONV_SCALING_H */
