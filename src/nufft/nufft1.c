#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../utils/compat.h"
#include "../utils/trig.h"
#include "nufft1.h"

#if !defined(NUFFT1_SCALING_BOOTSTRAP) && defined(__has_include)
#    if __has_include("scaling.h")
#        include "scaling.h"
#    endif
#endif

#ifndef F_BITREV_COBRAVO
#    define F_BITREV_COBRAVO 1
#endif
#ifndef F_B_FFT_FUSE
#    define F_B_FFT_FUSE 2
#endif
#ifndef F_ALPHA
#    define F_ALPHA 0.13
#endif
#ifndef F_B_ALPHA
#    define F_B_ALPHA F_ALPHA
#endif
#ifndef F_B_FFT_RATIO
#    define F_B_FFT_RATIO 1.0
#endif
#ifndef F_PSWF21_B_PPOLY_BETA
#    define F_PSWF21_B_PPOLY_BETA 1.0
#endif
#ifndef F_PSWF21_B_PPOLY_PRE
#    define F_PSWF21_B_PPOLY_PRE 0.2
#endif
#ifndef F_PSWF21_GAMMA
#    define F_PSWF21_GAMMA 0.05
#endif
#ifndef F_PSWF43_B_PPOLY_BETA
#    define F_PSWF43_B_PPOLY_BETA 1.0
#endif
#ifndef F_PSWF43_B_PPOLY_PRE
#    define F_PSWF43_B_PPOLY_PRE 0.2
#endif
#ifndef F_PSWF43_GAMMA
#    define F_PSWF43_GAMMA 0.05
#endif

static nufft1_scaling_t g_nufft1_scaling = {
    .f_alpha = F_ALPHA,
    .f_b_alpha = F_B_ALPHA,
    .f_b_fft_ratio = F_B_FFT_RATIO,
    .f_b_fft_fuse = F_B_FFT_FUSE,
    .f_bitrev_cobravo = F_BITREV_COBRAVO,
    .pswf21_beta = F_PSWF21_B_PPOLY_BETA,
    .pswf21_pre = F_PSWF21_B_PPOLY_PRE,
    .pswf21_gamma = F_PSWF21_GAMMA,
    .pswf43_beta = F_PSWF43_B_PPOLY_BETA,
    .pswf43_pre = F_PSWF43_B_PPOLY_PRE,
    .pswf43_gamma = F_PSWF43_GAMMA,
    .bench_score_ns = 0.0,
};

const nufft1_scaling_t *nufft1_get_scaling(void) { return &g_nufft1_scaling; }

void nufft1_set_scaling(const nufft1_scaling_t *scaling) {
    if (!scaling) return;
    if (scaling->f_alpha > 0.0 && scaling->f_b_alpha > 0.0 && scaling->pswf21_beta > 0.0 && scaling->pswf43_beta > 0.0) {
        g_nufft1_scaling = *scaling;
        if (g_nufft1_scaling.f_b_fft_fuse < 1 || g_nufft1_scaling.f_b_fft_fuse > 4) g_nufft1_scaling.f_b_fft_fuse = F_B_FFT_FUSE;
        g_nufft1_scaling.f_bitrev_cobravo = g_nufft1_scaling.f_bitrev_cobravo ? 1 : 0;
    }
}
#ifndef F_B_BITREV_MIN_LOG
#    define F_B_BITREV_MIN_LOG 8U
#endif

#ifndef M_PI
#    define M_PI 3.14159265358979323846
#endif

#define VECF_LEN (VEC_BYTES / 4)
typedef float VECF __attribute__((vector_size(VEC_BYTES)));
typedef float ppoly_v4f __attribute__((vector_size(16)));

#if defined(__GNUC__) || defined(__clang__)
#    define LOAD_BVEC(ptr) (*(const VECF *)__builtin_assume_aligned((ptr), VEC_BYTES))
#    define STORE_BVEC(ptr, val) (*(VECF *)__builtin_assume_aligned((ptr), VEC_BYTES) = (val))
#else
#    define LOAD_BVEC(ptr) (*(const VECF *)(ptr))
#    define STORE_BVEC(ptr, val) (*(VECF *)(ptr) = (val))
#endif

#define BREADTH_SPLAT(s) ((VECF){} + (float)(s))

enum {
    PSWF_W = NUFFT1_PSWF_WIDTH,
    PSWF_N_HALF = (PSWF_W + 1) / 2,
    PSWF_N_LEFT = PSWF_W / 2,
    PSWF_N_EVEN = 5,
    PSWF_N_ODD = 4,
    PSWF_BACKEND_43 = 1,
    FFT_ORDER_END = 1,
    FFT_MAX_PASSES = 32,
};

typedef struct {
    int scale_exp;
    float c;
    float prefac;
    float inv_prefac;
    float eta_scale;
    float even[PSWF_N_HALF][PSWF_N_EVEN];
    float odd[PSWF_N_HALF][PSWF_N_ODD];
} pswf_ppoly_table_w9;

/* Exact fp32 w=9 (deg=8) minimax piecewise polynomial tables from Toeplitz-LS. */
static const pswf_ppoly_table_w9 kPswfTable_fp32_w9[2] = {
    /* NUFFT1_PSWF21 */
    {
        6,
        2.115575027e+01f,
        2.452382565e+00f,
        4.077666998e-01f,
        1.336484551e+00f,
        {
            {1.174942474e-03f, 9.169533849e-03f, 6.331850309e-03f, 7.090644795e-04f, -8.779428754e-06f},
            {3.641584516e-01f, 6.249462366e-01f, 7.002405822e-02f, -2.272820566e-03f, -1.430825978e-05f},
            {7.670927525e+00f, 3.484330416e+00f, -1.378321797e-01f, -5.479691899e-04f, 1.420286717e-04f},
            {3.843998337e+01f, -8.954815567e-02f, -1.800960004e-01f, 1.129879337e-02f, -3.579182376e-04f},
            {6.400000000e+01f, -8.057801247e+00f, 4.831556380e-01f, -1.837926731e-02f, 4.756251292e-04f},
        },
        {
            {4.985929932e-03f, 9.612480178e-03f, 2.699167700e-03f, 7.838345482e-05f},
            {7.304193377e-01f, 2.878340185e-01f, 4.410538822e-03f, -5.748805706e-04f},
            {8.593788147e+00f, 3.873771429e-01f, -4.449590668e-02f, 1.420019194e-03f},
            {1.983934975e+01f, -1.676720858e+00f, 6.499520689e-02f, -1.452483120e-03f},
            {0.000000000e+00f, 0.000000000e+00f, 0.000000000e+00f, 0.000000000e+00f},
        },
    },
    /* NUFFT1_PSWF43 */
    {
        5,
        1.762145805e+01f,
        2.687085629e+00f,
        3.721503913e-01f,
        1.604539871e+00f,
        {
            {3.996895161e-03f, 2.031528018e-02f, 7.756773382e-03f, 2.776428009e-04f, -1.222339233e-05f},
            {4.481410980e-01f, 5.043919086e-01f, 2.437497862e-02f, -1.357602072e-03f, 2.097032302e-05f},
            {5.544334412e+00f, 1.581150651e+00f, -7.636199892e-02f, 1.166113303e-03f, 3.755521448e-06f},
            {2.099689674e+01f, -4.406718612e-01f, -3.745332360e-02f, 2.404877217e-03f, -6.757831579e-05f},
            {3.200000000e+01f, -3.330363989e+00f, 1.634148508e-01f, -5.038899835e-03f, 1.057111222e-04f},
        },
        {
            {1.390714571e-02f, 1.627449319e-02f, 2.165202750e-03f, -2.290127122e-05f},
            {7.413086295e-01f, 1.720896959e-01f, -2.372670686e-03f, -1.126053830e-04f},
            {5.130367756e+00f, 4.566193372e-02f, -1.265499089e-02f, 4.339499283e-04f},
            {8.956301689e+00f, -6.724455357e-01f, 2.365279570e-02f, -5.009330926e-04f},
            {0.000000000e+00f, 0.000000000e+00f, 0.000000000e+00f, 0.000000000e+00f},
        },
    },
};

static void *alloc_aligned_bytes(size_t size) {
    if (size > SIZE_MAX - 63U) return NULL;
    size_t alloc_size = size < 64 ? 64 : size;
    alloc_size = (alloc_size + 63) & ~(size_t)63;
    void *ptr = aligned_alloc(64, alloc_size);
    if (!ptr) return NULL;
    memset(ptr, 0, alloc_size);
    return ptr;
}

static float *alloc_aligned_float(size_t n) {
    if (n > (SIZE_MAX - 63U) / sizeof(float)) return NULL;
    return (float *)alloc_aligned_bytes(n * sizeof(float));
}

static inline size_t sz_max(size_t a, size_t b) { return a > b ? a : b; }

static inline int bitceil_int(unsigned int n) {
    if (n <= 1U) return 1;
    if (n > (1U << 30)) return 1 << 30;
    unsigned int v = n - 1U;
    int shift = 0;
    while (v) {
        v >>= 1;
        ++shift;
    }
    return (int)(1U << shift);
}

static int next_fast_len(int n) { return bitceil_int((unsigned int)n); }

static inline bool is_power_of_two(uint32_t n) { return n > 0 && ((n & (n - 1U)) == 0); }

static inline int intlog2(uint32_t x) {
    int r = 0;
    while (x >>= 1U) ++r;
    return r;
}

static inline int positive_mod_int(int a, int m) {
    int r = a % m;
    return (r < 0) ? r + m : r;
}

/* Evaluate unscaled or geo-scaled w=9 piecewise polynomial at |z| <= 1. */
static inline float ppoly_eval_scalar_w9(float z, const pswf_ppoly_table_w9 *tbl, float kernel_scale) {
    float az = fabsf(z);
    if (az > 1.0f) az = 1.0f;
    double pos = 0.5 * (double)PSWF_W * (1.0 - (double)az);
    int j = (int)floor(pos);
    if (j < 0) j = 0;
    if (j > 4) j = 4;
    float u = (float)(2.0 * (pos - (double)j) - 1.0);
    float u2 = u * u;
    const float *e = tbl->even[j];
    float ev = (((e[4] * u2 + e[3]) * u2 + e[2]) * u2 + e[1]) * u2 + e[0];
    if (j == 4) return ev * kernel_scale;
    const float *o = tbl->odd[j];
    float od = ((o[3] * u2 + o[2]) * u2 + o[1]) * u2 + o[0];
    return (ev + u * od) * kernel_scale;
}

/* -------------------------------------------------------------------------
 * Breadth-first DIF FFT & Gather-free COBRAVO Bit-Reversal
 * ------------------------------------------------------------------------- */

enum { BCOBRA_LOG_W3 = 3, BCOBRA_LOG_W4 = 4, BCOBRA_MAX_W = 4, BCOBRA_BLOCK_ELEMS = 1u << (2 * BCOBRA_MAX_W) };

#define BCOBRA_W3_LEN (1u << (2u * BCOBRA_LOG_W3))
#define BCOBRA_W4_LEN (1u << (2u * BCOBRA_LOG_W4))

static const uint16_t bcobra_rev_idx[BCOBRA_W3_LEN + BCOBRA_W4_LEN] = {
    /* 6-bit (64 entries) */
    0U,
    32U,
    16U,
    48U,
    8U,
    40U,
    24U,
    56U,
    4U,
    36U,
    20U,
    52U,
    12U,
    44U,
    28U,
    60U,
    2U,
    34U,
    18U,
    50U,
    10U,
    42U,
    26U,
    58U,
    6U,
    38U,
    22U,
    54U,
    14U,
    46U,
    30U,
    62U,
    1U,
    33U,
    17U,
    49U,
    9U,
    41U,
    25U,
    57U,
    5U,
    37U,
    21U,
    53U,
    13U,
    45U,
    29U,
    61U,
    3U,
    35U,
    19U,
    51U,
    11U,
    43U,
    27U,
    59U,
    7U,
    39U,
    23U,
    55U,
    15U,
    47U,
    31U,
    63U,
    /* 8-bit (256 entries) */
    0U,
    128U,
    64U,
    192U,
    32U,
    160U,
    96U,
    224U,
    16U,
    144U,
    80U,
    208U,
    48U,
    176U,
    112U,
    240U,
    8U,
    136U,
    72U,
    200U,
    40U,
    168U,
    104U,
    232U,
    24U,
    152U,
    88U,
    216U,
    56U,
    184U,
    120U,
    248U,
    4U,
    132U,
    68U,
    196U,
    36U,
    164U,
    100U,
    228U,
    20U,
    148U,
    84U,
    212U,
    52U,
    180U,
    116U,
    244U,
    12U,
    140U,
    76U,
    204U,
    44U,
    172U,
    108U,
    236U,
    28U,
    156U,
    92U,
    220U,
    60U,
    188U,
    124U,
    252U,
    2U,
    130U,
    66U,
    194U,
    34U,
    162U,
    98U,
    226U,
    18U,
    146U,
    82U,
    210U,
    50U,
    178U,
    114U,
    242U,
    10U,
    138U,
    74U,
    202U,
    42U,
    170U,
    106U,
    234U,
    26U,
    154U,
    90U,
    218U,
    58U,
    186U,
    122U,
    250U,
    6U,
    134U,
    70U,
    198U,
    38U,
    166U,
    102U,
    230U,
    22U,
    150U,
    86U,
    214U,
    54U,
    182U,
    118U,
    246U,
    14U,
    142U,
    78U,
    206U,
    46U,
    174U,
    110U,
    238U,
    30U,
    158U,
    94U,
    222U,
    62U,
    190U,
    126U,
    254U,
    1U,
    129U,
    65U,
    193U,
    33U,
    161U,
    97U,
    225U,
    17U,
    145U,
    81U,
    209U,
    49U,
    177U,
    113U,
    241U,
    9U,
    137U,
    73U,
    201U,
    41U,
    169U,
    105U,
    233U,
    25U,
    153U,
    89U,
    217U,
    57U,
    185U,
    121U,
    249U,
    5U,
    133U,
    69U,
    197U,
    37U,
    165U,
    101U,
    229U,
    21U,
    149U,
    85U,
    213U,
    53U,
    181U,
    117U,
    245U,
    13U,
    141U,
    77U,
    205U,
    45U,
    173U,
    109U,
    237U,
    29U,
    157U,
    93U,
    221U,
    61U,
    189U,
    125U,
    253U,
    3U,
    131U,
    67U,
    195U,
    35U,
    163U,
    99U,
    227U,
    19U,
    147U,
    83U,
    211U,
    51U,
    179U,
    115U,
    243U,
    11U,
    139U,
    75U,
    203U,
    43U,
    171U,
    107U,
    235U,
    27U,
    155U,
    91U,
    219U,
    59U,
    187U,
    123U,
    251U,
    7U,
    135U,
    71U,
    199U,
    39U,
    167U,
    103U,
    231U,
    23U,
    151U,
    87U,
    215U,
    55U,
    183U,
    119U,
    247U,
    15U,
    143U,
    79U,
    207U,
    47U,
    175U,
    111U,
    239U,
    31U,
    159U,
    95U,
    223U,
    63U,
    191U,
    127U,
    255U,
};

static inline uint32_t reverse_bits(uint32_t x, uint32_t bits) {
    uint32_t rev = 0;
    for (uint32_t i = 0; i < bits; ++i) {
        rev = (rev << 1U) | (x & 1U);
        x >>= 1U;
    }
    return rev;
}

static inline void bcobra_init(void) {}

static inline const uint16_t *bcobra_idx_table(uint32_t w) {
    if (w == 3U) return bcobra_rev_idx;
    if (w == 4U) return bcobra_rev_idx + BCOBRA_W3_LEN;
    return NULL;
}

static inline void table_shuffle_breadth(VECF *real, VECF *imag, uint32_t log_n) {
    const uint32_t n = 1U << log_n;
    for (uint32_t i = 0; i < n; ++i) {
        const uint32_t j = reverse_bits(i, log_n);
        if (j > i) {
            const VECF tr = real[i];
            const VECF ti = imag[i];
            real[i] = real[j];
            imag[i] = imag[j];
            real[j] = tr;
            imag[j] = ti;
        }
    }
}

static inline void table_shuffle_1d_breadth(VECF *values, uint32_t log_n) {
    const uint32_t n = 1U << log_n;
    for (uint32_t i = 0; i < n; ++i) {
        const uint32_t j = reverse_bits(i, log_n);
        if (j > i) {
            const VECF t = values[i];
            values[i] = values[j];
            values[j] = t;
        }
    }
}

static inline void cobravo_load_tile_breadth(const VECF *src, uint32_t b_shifted, uint32_t shift_top, uint32_t w, VECF *dst) {
    const uint32_t width = 1U << w;
    for (uint32_t a = 0; a < width; ++a) memcpy(dst + (size_t)a * width, src + ((size_t)a << shift_top) + b_shifted, (size_t)width * sizeof(VECF));
}

static inline void cobravo_reverse_tile_breadth(VECF *tile_values, uint32_t w) {
    const uint32_t tile = 1U << (2U * w);
    for (uint32_t i = 0; i < tile; ++i) {
        const uint32_t j = reverse_bits(i, 2U * w);
        if (j > i) {
            const VECF t = tile_values[i];
            tile_values[i] = tile_values[j];
            tile_values[j] = t;
        }
    }
}

static inline void cobravo_store_tile_breadth(const VECF *src, VECF *dst, uint32_t b_shifted, uint32_t shift_top, uint32_t w) {
    const uint32_t width = 1U << w;
    for (uint32_t a = 0; a < width; ++a) memcpy(dst + ((size_t)a << shift_top) + b_shifted, src + (size_t)a * width, (size_t)width * sizeof(VECF));
}

static inline void cobravo_emit_tile_breadth(VECF *src, VECF *dst, uint32_t b_shifted, uint32_t shift_top, uint32_t w) {
    const uint16_t *idx = bcobra_idx_table(w);
    if (idx) {
        const uint32_t width = 1U << w;
        for (uint32_t a = 0; a < width; ++a) {
            VECF *row = dst + ((size_t)a << shift_top) + b_shifted;
            const uint16_t *idx_row = idx + (size_t)a * width;
            for (uint32_t c = 0; c < width; ++c) row[c] = src[idx_row[c]];
        }
        return;
    }
    cobravo_reverse_tile_breadth(src, w);
    cobravo_store_tile_breadth(src, dst, b_shifted, shift_top, w);
}

static inline void cobravo_shuffle_breadth(VECF *real, VECF *imag, uint32_t log_n, VECF *bufA_r, VECF *bufA_i, VECF *bufB_r, VECF *bufB_i) {
    uint32_t w = log_n >> 1U;
    if (w > BCOBRA_MAX_W) w = BCOBRA_MAX_W;
    const uint32_t width = 1U << w;
    const uint32_t num_b_bits = log_n - 2U * w;
    const uint32_t b_size = 1U << num_b_bits;
    const uint32_t shift_top = num_b_bits + w;

    for (uint32_t b = 0; b < b_size; ++b) {
        const uint32_t b_rev = reverse_bits(b, num_b_bits);
        if (b > b_rev) continue;

        const uint32_t b_shifted = b * width;
        const uint32_t b_rev_shifted = b_rev * width;

        cobravo_load_tile_breadth(real, b_shifted, shift_top, w, bufA_r);
        cobravo_load_tile_breadth(imag, b_shifted, shift_top, w, bufA_i);
        if (b != b_rev) {
            cobravo_load_tile_breadth(real, b_rev_shifted, shift_top, w, bufB_r);
            cobravo_load_tile_breadth(imag, b_rev_shifted, shift_top, w, bufB_i);
        }

        cobravo_emit_tile_breadth(bufA_r, real, b_rev_shifted, shift_top, w);
        cobravo_emit_tile_breadth(bufA_i, imag, b_rev_shifted, shift_top, w);
        if (b != b_rev) {
            cobravo_emit_tile_breadth(bufB_r, real, b_shifted, shift_top, w);
            cobravo_emit_tile_breadth(bufB_i, imag, b_shifted, shift_top, w);
        }
    }
}

static inline void cobravo_shuffle_1d_breadth(VECF *values, uint32_t log_n, VECF *bufA, VECF *bufB) {
    uint32_t w = log_n >> 1U;
    if (w > BCOBRA_MAX_W) w = BCOBRA_MAX_W;
    const uint32_t width = 1U << w;
    const uint32_t num_b_bits = log_n - 2U * w;
    const uint32_t b_size = 1U << num_b_bits;
    const uint32_t shift_top = num_b_bits + w;

    for (uint32_t b = 0; b < b_size; ++b) {
        const uint32_t b_rev = reverse_bits(b, num_b_bits);
        if (b > b_rev) continue;

        const uint32_t b_shifted = b * width;
        const uint32_t b_rev_shifted = b_rev * width;

        cobravo_load_tile_breadth(values, b_shifted, shift_top, w, bufA);
        if (b != b_rev) cobravo_load_tile_breadth(values, b_rev_shifted, shift_top, w, bufB);

        cobravo_emit_tile_breadth(bufA, values, b_rev_shifted, shift_top, w);
        if (b != b_rev) cobravo_emit_tile_breadth(bufB, values, b_shifted, shift_top, w);
    }
}

static inline void bit_reverse_permutation_breadth_impl(VECF *real, VECF *imag, uint32_t n, VECF *cobra_real, VECF *cobra_imag, int use_cobravo) {
    const uint32_t order = (uint32_t)intlog2(n);
    if (!use_cobravo || order < (uint32_t)F_B_BITREV_MIN_LOG || !cobra_real || !cobra_imag) {
        table_shuffle_breadth(real, imag, order);
        return;
    }
    cobravo_shuffle_breadth(real, imag, order, cobra_real, cobra_imag, cobra_real + BCOBRA_BLOCK_ELEMS, cobra_imag + BCOBRA_BLOCK_ELEMS);
}

static inline void bit_reverse_permutation_1d_breadth_impl(VECF *values, uint32_t n, VECF *cobra_buf, int use_cobravo) {
    const uint32_t order = (uint32_t)intlog2(n);
    if (!use_cobravo || order < (uint32_t)F_B_BITREV_MIN_LOG || !cobra_buf) {
        table_shuffle_1d_breadth(values, order);
        return;
    }
    cobravo_shuffle_1d_breadth(values, order, cobra_buf, cobra_buf + BCOBRA_BLOCK_ELEMS);
}

/* Fused breadth Radix-2^L DIF pass scheduling and execution (un-normalized +i DFT). */

typedef struct {
    uint32_t step;
    uint32_t shift;
    uint32_t layers;
} fuse_pass_t;

static uint32_t fuse_schedule(uint32_t N, uint32_t stages, uint32_t depth, int order, fuse_pass_t *out) {
    if (stages == 0U) return 0U;
    if (depth < 1U) depth = 1U;
    if (depth > stages) depth = stages;
    uint32_t step = N, shift = 0, n = 0;
    const uint32_t remainder = stages % depth;
    const uint32_t full = stages / depth;

    if (order == FFT_ORDER_END && remainder) {
        out[n++] = (fuse_pass_t){step, shift, remainder};
        shift += step - (step >> remainder);
        step >>= remainder;
    }

    for (uint32_t pass = 0; pass < full; ++pass) {
        out[n++] = (fuse_pass_t){step, shift, depth};
        shift += step - (step >> depth);
        step >>= depth;
    }

    if (order != FFT_ORDER_END && remainder) out[n++] = (fuse_pass_t){step, shift, remainder};
    return n;
}

static void generate_fused_pass(uint32_t step, uint32_t shift, uint32_t layers, float *real_buffer, float *imag_buffer) {
    const uint32_t q = step >> layers;
    const double inv_step = 1.0 / (double)step;
    uint32_t base = shift;
    for (uint32_t t = 0; t < layers; ++t) {
        const uint32_t half = step >> (t + 1U);
        const uint32_t groups = half / q;
        const uint32_t mult = 1U << t;
        const double step_mul = (double)mult * inv_step;
        for (uint32_t m = 0; m < groups; ++m) {
            const uint32_t row_off = base + m * q;
            const uint32_t k_base = m * q;
            uint32_t j = 0;
            for (; j + (uint32_t)VEC_LEN <= q; j += (uint32_t)VEC_LEN) {
                DVEC ang_lo, ang_hi;
                for (int l = 0; l < DVEC_LEN; ++l) {
                    ang_lo.values[l] = (double)(k_base + j + (uint32_t)l) * step_mul;
                    ang_hi.values[l] = (double)(k_base + j + (uint32_t)DVEC_LEN + (uint32_t)l) * step_mul;
                }
                VEC c, s;
                sincos2pif_d_vec(ang_lo, ang_hi, &c, &s);
                memcpy(&real_buffer[row_off + j], &c.data, sizeof(c.data));
                memcpy(&imag_buffer[row_off + j], &s.data, sizeof(s.data));
            }
            for (; j < q; ++j) {
                const double theta = (double)(k_base + j) * step_mul;
                float c, s;
                sincos2pif_tls((float)(theta - floor(theta)), &c, &s);
                real_buffer[row_off + j] = c;
                imag_buffer[row_off + j] = s;
            }
        }
        base += half;
    }
}

static void generate_fft_buffer_breadth(uint32_t N, float *real_buffer, float *imag_buffer, int fuse) {
    if (N <= 1U) return;
    const uint32_t stages = (uint32_t)intlog2(N);
    uint32_t layers = (fuse >= 1) ? (uint32_t)fuse : 1U;
    if (layers > 4U) layers = 4U;
    if (layers > stages) layers = stages;
    fuse_pass_t passes[FFT_MAX_PASSES];
    const uint32_t npass = fuse_schedule(N, stages, layers, FFT_ORDER_END, passes);
    for (uint32_t p = 0; p < npass; ++p) generate_fused_pass(passes[p].step, passes[p].shift, passes[p].layers, real_buffer, imag_buffer);
}

#define NANOFFT_BFUSED_PASS_BODY(L)                                                   \
    {                                                                                 \
        const uint32_t q = step >> (L);                                               \
        uint32_t base[1 << (L)];                                                      \
        {                                                                             \
            uint32_t acc = shift;                                                     \
            for (uint32_t t = 0; t < (L); ++t) {                                      \
                base[t] = acc;                                                        \
                acc += step >> (t + 1U);                                              \
            }                                                                         \
        }                                                                             \
        for (uint32_t i = 0; i < n; i += step) {                                      \
            for (uint32_t j = 0; j < q; ++j) {                                        \
                VECF vr[1 << (L)], vi[1 << (L)];                                      \
                for (uint32_t m = 0; m < (1U << (L)); ++m) {                          \
                    vr[m] = LOAD_BVEC(&real[i + j + m * q]);                          \
                    vi[m] = LOAD_BVEC(&imag[i + j + m * q]);                          \
                }                                                                     \
                for (uint32_t t = 0; t < (L); ++t) {                                  \
                    const uint32_t h = 1U << ((L) - 1U - t);                          \
                    for (uint32_t lo = 0; lo < (1U << (L)); lo += 2U * h) {           \
                        for (uint32_t m = 0; m < h; ++m) {                            \
                            const uint32_t a = lo + m, b = a + h;                     \
                            const VECF wr = BREADTH_SPLAT(tw_r[base[t] + m * q + j]); \
                            const VECF wi = BREADTH_SPLAT(tw_i[base[t] + m * q + j]); \
                            const VECF sr = vr[a] + vr[b];                            \
                            const VECF si = vi[a] + vi[b];                            \
                            const VECF dr = vr[a] - vr[b];                            \
                            const VECF di = vi[a] - vi[b];                            \
                            vr[a] = sr;                                               \
                            vi[a] = si;                                               \
                            vr[b] = dr * wr - di * wi;                                \
                            vi[b] = dr * wi + di * wr;                                \
                        }                                                             \
                    }                                                                 \
                }                                                                     \
                for (uint32_t m = 0; m < (1U << (L)); ++m) {                          \
                    STORE_BVEC(&real[i + j + m * q], vr[m]);                          \
                    STORE_BVEC(&imag[i + j + m * q], vi[m]);                          \
                }                                                                     \
            }                                                                         \
        }                                                                             \
    }

static inline void sande_tukey_bfused_pass(VECF *real, VECF *imag, const float *tw_r, const float *tw_i, uint32_t n, uint32_t step, uint32_t shift,
                                           int layers) {
    switch (layers) {
        case 1:
            NANOFFT_BFUSED_PASS_BODY(1)
            break;
        case 2:
            NANOFFT_BFUSED_PASS_BODY(2)
            break;
        case 3:
            NANOFFT_BFUSED_PASS_BODY(3)
            break;
        case 4:
            NANOFFT_BFUSED_PASS_BODY(4)
            break;
        default:
            break;
    }
}

static void sande_tukey_bstages(VECF *real_signal, VECF *imag_signal, const float *tw_r, const float *tw_i, uint32_t N) {
    uint32_t shift = 0;
    for (uint32_t step = N; step > 1U; step >>= 1U) {
        const uint32_t half_step = step >> 1U;
        for (uint32_t i = 0; i < N; i += step) {
            for (uint32_t j = 0; j < half_step; ++j) {
                const VECF r_even = LOAD_BVEC(&real_signal[i + j]);
                const VECF i_even = LOAD_BVEC(&imag_signal[i + j]);
                const VECF r_odd = LOAD_BVEC(&real_signal[i + j + half_step]);
                const VECF i_odd = LOAD_BVEC(&imag_signal[i + j + half_step]);
                STORE_BVEC(&real_signal[i + j], r_even + r_odd);
                STORE_BVEC(&imag_signal[i + j], i_even + i_odd);
                const VECF r_tmp = r_even - r_odd;
                const VECF i_tmp = i_even - i_odd;
                const VECF br = BREADTH_SPLAT(tw_r[shift + j]);
                const VECF bi = BREADTH_SPLAT(tw_i[shift + j]);
                STORE_BVEC(&real_signal[i + j + half_step], r_tmp * br - i_tmp * bi);
                STORE_BVEC(&imag_signal[i + j + half_step], r_tmp * bi + i_tmp * br);
            }
        }
        shift += half_step;
    }
}

static void sande_tukey_in_place_breadth_with_fuse(VECF *real_signal, VECF *imag_signal, const float *tw_r, const float *tw_i, uint32_t N, int fuse) {
    if (N <= 1U) return;
    const uint32_t stages = (uint32_t)intlog2(N);
    uint32_t layers = (fuse >= 1) ? (uint32_t)fuse : 1U;
    if (layers > 4U) layers = 4U;
    if (layers > stages) layers = stages;
    if (layers == 1U) {
        sande_tukey_bstages(real_signal, imag_signal, tw_r, tw_i, N);
        return;
    }
    fuse_pass_t passes[FFT_MAX_PASSES];
    const uint32_t npass = fuse_schedule(N, stages, layers, FFT_ORDER_END, passes);
    for (uint32_t p = 0; p < npass; ++p)
        sande_tukey_bfused_pass(real_signal, imag_signal, tw_r, tw_i, N, passes[p].step, passes[p].shift, (int)passes[p].layers);
}

typedef struct nufft1_nanofft_plan {
    uint32_t n;
    int fuse;
    float *twiddle_real;
    float *twiddle_imag;
} nufft1_nanofft_plan;

static nufft1_nanofft_plan *nufft1_nanofft_make_plan_breadth(uint32_t n, float *twiddle_real, float *twiddle_imag, bool precomputed_twiddles, int fuse) {
    if (!is_power_of_two(n) || !twiddle_real || !twiddle_imag) return NULL;
    bcobra_init();
    nufft1_nanofft_plan *plan = (nufft1_nanofft_plan *)calloc(1, sizeof(*plan));
    if (!plan) return NULL;
    plan->n = n;
    plan->fuse = (fuse >= 1 && fuse <= 4) ? fuse : g_nufft1_scaling.f_b_fft_fuse;
    plan->twiddle_real = twiddle_real;
    plan->twiddle_imag = twiddle_imag;
    if (!precomputed_twiddles) generate_fft_buffer_breadth(n, plan->twiddle_real, plan->twiddle_imag, plan->fuse);
    return plan;
}

static void nufft1_nanofft_destroy_plan(nufft1_nanofft_plan *plan) {
    if (!plan) return;
    free(plan);
}

/* -------------------------------------------------------------------------
 * NuFFT plan & workspace
 * ------------------------------------------------------------------------- */

struct nufft1_plan {
    int Mpoints;
    int N;
    int Nout;
    int output_shift;
    int Nfft;
    int spread_pad;
    int fft_alloc_len; /* vector elements (VECF count = Nfft + spread_pad) */
    int num_factors;
    float alpha;
    float kernel_scale;
    nufft1_mode mode;

    ppoly_v4f ppoly_evenT[PSWF_N_EVEN];
    ppoly_v4f ppoly_oddT[PSWF_N_ODD];
    float ppoly_center[PSWF_N_EVEN];

    float *phi_hat;
    float *deconv;
    float *slot_phi_hat_compact;
    float *slot_deconv_compact;

    int slots_ok;
    int slot_len;
    int slot_period;
    int slot_per_cycle;
    uint8_t slot_offsets[16];
    float *slot_deconv;
    float *slot_phi_hat;

    nufft1_nanofft_plan *nanofft_p;
};

struct nufft1_workspace {
    const nufft1_plan *plan;
    int capacity_mpoints;
    int capacity_factors;
    int active_mpoints;
    double cached_df;
    int *spread_first_idx;
    float *spread_u;
    VECF *fft_real;
    VECF *fft_imag;
    VECF *fft_real2;
    VECF *fft_imag2;
    VECF *cobra_real;
    VECF *cobra_imag;
};

static int get_lege_roots(int n, float *x, float *w) {
    if (!x || !w || n < 1) return -1;
    int m = (n + 1) / 2;
    double xm = 0.0;
    double xl = 1.0;

    for (int i = 1; i <= m; ++i) {
        double z = cos(M_PI * ((double)i - 0.25) / ((double)n + 0.5));
        double z1 = 0.0;
        double pp = 0.0;

        do {
            double p1 = 1.0;
            double p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = (((2.0 * (double)j - 1.0) * z * p2) - (((double)j - 1.0) * p3)) / (double)j;
            }
            pp = (double)n * (z * p1 - p2) / ((z * z) - 1.0);
            z1 = z;
            z = z1 - p1 / pp;
        } while (fabs(z - z1) > 1e-14);

        x[i - 1] = (float)(xm - xl * z);
        x[n - i] = (float)(xm + xl * z);
        double wgt = 2.0 * xl / ((1.0 - (z * z)) * pp * pp);
        w[i - 1] = (float)wgt;
        w[n - i] = (float)wgt;
    }
    return 0;
}

static int initialize_deconv(nufft1_plan *plan) {
    const pswf_ppoly_table_w9 *tbl = &kPswfTable_fp32_w9[(plan->mode == NUFFT1_PSWF43) ? 1 : 0];
    int p = (plan->mode == NUFFT1_PSWF43) ? (4 * PSWF_W + 16) : (int)(1.5 * PSWF_W + 2);
    int num_gl_nodes = 2 * p;
    float *gl_nodes = alloc_aligned_float((size_t)num_gl_nodes);
    float *gl_weights = alloc_aligned_float((size_t)num_gl_nodes);
    float *psi_raw = alloc_aligned_float((size_t)num_gl_nodes);
    if (!gl_nodes || !gl_weights || !psi_raw) {
        free(psi_raw);
        free(gl_nodes);
        free(gl_weights);
        return -1;
    }

    get_lege_roots(num_gl_nodes, gl_nodes, gl_weights);

    /* Geo-scale = 1 / sqrt(phi(0) * phi(xi_max)) keeps phi_hat ~ 1.0 across the passband. */
    const float fw = (float)PSWF_W;
    const float xi_max = plan->alpha * (float)plan->output_shift;
    float phi0 = 0.0f;
    float phi_edge = 0.0f;
    for (int j = 0; j < p; ++j) {
        float pv = ppoly_eval_scalar_w9(gl_nodes[j], tbl, 1.0f);
        psi_raw[j] = pv * gl_weights[j] * fw;
        phi0 += psi_raw[j];
        phi_edge += psi_raw[j] * cos2pif_tls(xi_max * gl_nodes[j]);
    }
    float prod = phi0 * phi_edge;
    plan->kernel_scale = (prod > 0.0f) ? (1.0f / sqrtf(prod)) : 1.0f;

    /* Populate SIMD-transposed ppoly coefficient tables pre-multiplied by kernel_scale. */
    for (int k = 0; k < PSWF_N_EVEN; ++k) {
        ppoly_v4f v = {};
        for (int j = 0; j < PSWF_N_LEFT; ++j) v[j] = tbl->even[j][k] * plan->kernel_scale;
        plan->ppoly_evenT[k] = v;
        plan->ppoly_center[k] = tbl->even[4][k] * plan->kernel_scale;
    }
    for (int k = 0; k < PSWF_N_ODD; ++k) {
        ppoly_v4f v = {};
        for (int j = 0; j < PSWF_N_LEFT; ++j) v[j] = tbl->odd[j][k] * plan->kernel_scale;
        plan->ppoly_oddT[k] = v;
    }

    for (int j = 0; j < p; ++j) psi_raw[j] *= plan->kernel_scale;

    for (int k = 0; k < plan->Nout; ++k) {
        float xi_k = plan->alpha * (float)(k - plan->output_shift);
        float phi_hat_half = 0.0f;
        for (int j = 0; j < p; ++j) phi_hat_half += psi_raw[j] * cos2pif_tls(xi_k * gl_nodes[j]);
        plan->phi_hat[k] = phi_hat_half;
        plan->deconv[k] = 1.0f / phi_hat_half;
    }

    free(psi_raw);
    free(gl_nodes);
    free(gl_weights);
    return 0;
}

static int initialize_slot_tables(nufft1_plan *plan) {
    const uint32_t log_nfft = (uint32_t)intlog2((uint32_t)plan->Nfft);
    const int first_bin = plan->Nfft - plan->output_shift;
    const int tail = plan->Nout - plan->output_shift;
    plan->slot_len = plan->Nout;
    plan->slot_deconv = alloc_aligned_float((size_t)plan->Nfft);
    plan->slot_phi_hat = alloc_aligned_float((size_t)plan->Nfft);
    plan->slot_deconv_compact = alloc_aligned_float((size_t)plan->slot_len);
    plan->slot_phi_hat_compact = alloc_aligned_float((size_t)plan->slot_len);
    if (!plan->slot_deconv || !plan->slot_phi_hat || !plan->slot_deconv_compact || !plan->slot_phi_hat_compact) return -1;

    for (int p = 0; p < plan->Nfft; ++p) {
        const int bin = (int)reverse_bits((uint32_t)p, log_nfft);
        if (bin >= first_bin) {
            int k = bin - first_bin;
            plan->slot_deconv[p] = plan->deconv[k];
            plan->slot_phi_hat[p] = plan->phi_hat[k];
        } else if (bin < tail) {
            int k = bin + plan->output_shift;
            plan->slot_deconv[p] = plan->deconv[k];
            plan->slot_phi_hat[p] = plan->phi_hat[k];
        } else {
            plan->slot_deconv[p] = 0.0f;
            plan->slot_phi_hat[p] = 0.0f;
        }
    }

    int period = 0;
    for (int candidate = 1; candidate <= (int)sizeof(plan->slot_offsets) && candidate <= plan->Nfft; candidate <<= 1) {
        bool uniform = true;
        for (int p = candidate; p < plan->Nfft && uniform; ++p) {
            const bool here = plan->slot_deconv[p] != 0.0f;
            const bool folded = plan->slot_deconv[p % candidate] != 0.0f;
            uniform = (here == folded);
        }
        if (uniform) {
            period = candidate;
            break;
        }
    }
    if (period == 0) {
        plan->slots_ok = 0;
        return 0;
    }
    plan->slot_period = period;
    plan->slot_per_cycle = 0;
    for (int r = 0; r < period; ++r) {
        if (plan->slot_deconv[r] != 0.0f) plan->slot_offsets[plan->slot_per_cycle++] = (uint8_t)r;
    }
    if ((int64_t)plan->slot_per_cycle * (int64_t)(plan->Nfft / period) != (int64_t)plan->slot_len) {
        plan->slot_period = 0;
        plan->slot_per_cycle = 0;
        plan->slots_ok = 0;
        return 0;
    }

    /* Pack kept slots sequentially into slot_deconv_compact / slot_phi_hat_compact. */
    int s = 0;
    for (int base = 0; base < plan->Nfft; base += period) {
        for (int k = 0; k < plan->slot_per_cycle; ++k) {
            int src = base + (int)plan->slot_offsets[k];
            plan->slot_deconv_compact[s] = plan->slot_deconv[src];
            plan->slot_phi_hat_compact[s] = plan->slot_phi_hat[src];
            ++s;
        }
    }

    /* Breadth-first deferred bitrev + deferred deconv pays off for both PSWF21 (4:2) and PSWF43 (8:6). */
    plan->slots_ok = 1;
    return 0;
}

int nufft1_breadth_lanes(void) { return VECF_LEN; }

nufft1_external_sizes nufft1_external_sizes_for_plan(int N, nufft1_mode mode) {
    nufft1_external_sizes sizes = {0};
    if (N <= 0) return sizes;
    if (mode != NUFFT1_PSWF21 && mode != NUFFT1_PSWF43) return sizes;

    int Nfft = next_fast_len(2 * N);
    sizes.twiddle_len = (size_t)Nfft;
    sizes.fft_len = ((size_t)Nfft + (size_t)PSWF_W) * (size_t)VECF_LEN;
    sizes.cobra_len = 2U * (size_t)BCOBRA_BLOCK_ELEMS * (size_t)VECF_LEN;
    return sizes;
}

static nufft1_plan *nufft1_initialize_shared_impl(int Mpoints, int N, int freq_factor, nufft1_mode mode, float *twiddle_real, float *twiddle_imag,
                                                  bool precomputed_twiddles) {
    if (Mpoints <= 0 || N <= 0 || freq_factor <= 0 || !twiddle_real || !twiddle_imag) return NULL;
    if (mode != NUFFT1_PSWF21 && mode != NUFFT1_PSWF43) return NULL;
    if (mode == NUFFT1_PSWF43 && (N % 4) != 0) return NULL;

    nufft1_plan *plan = (nufft1_plan *)calloc(1, sizeof(*plan));
    if (!plan) return NULL;

    plan->Mpoints = Mpoints;
    plan->N = N;
    plan->Nout = (mode == NUFFT1_PSWF43) ? (N + (N >> 1)) : N;
    plan->output_shift = (mode == NUFFT1_PSWF43) ? (3 * N / 4) : (N / 2);
    plan->mode = mode;
    plan->num_factors = freq_factor;
    plan->Nfft = next_fast_len(2 * N);
    plan->alpha = (float)PSWF_W * 0.5f / (float)plan->Nfft;
    plan->spread_pad = PSWF_W;
    plan->fft_alloc_len = plan->Nfft + plan->spread_pad;

    plan->phi_hat = alloc_aligned_float((size_t)plan->Nout);
    plan->deconv = alloc_aligned_float((size_t)plan->Nout);
    plan->nanofft_p = nufft1_nanofft_make_plan_breadth((uint32_t)plan->Nfft, twiddle_real, twiddle_imag, precomputed_twiddles, g_nufft1_scaling.f_b_fft_fuse);
    if (!plan->phi_hat || !plan->deconv || !plan->nanofft_p || initialize_deconv(plan) != 0 || initialize_slot_tables(plan) != 0) {
        nufft1_free_plan(plan);
        return NULL;
    }
    return plan;
}

nufft1_plan *nufft1_initialize_shared(int Mpoints, int N, int freq_factor, nufft1_mode mode, float *twiddle_real, float *twiddle_imag) {
    return nufft1_initialize_shared_impl(Mpoints, N, freq_factor, mode, twiddle_real, twiddle_imag, false);
}

nufft1_plan *nufft1_initialize_shared_precomputed(int Mpoints, int N, int freq_factor, nufft1_mode mode, float *twiddle_real, float *twiddle_imag) {
    return nufft1_initialize_shared_impl(Mpoints, N, freq_factor, mode, twiddle_real, twiddle_imag, true);
}

nufft1_workspace *nufft1_create_workspace_for_capacities(int capacity_mpoints, int capacity_factors, float *fft_real, float *fft_imag, float *cobra_real,
                                                         float *cobra_imag) {
    if (capacity_mpoints <= 0 || capacity_factors <= 0 || !fft_real || !fft_imag) return NULL;
    nufft1_workspace *workspace = (nufft1_workspace *)calloc(1, sizeof(*workspace));
    if (!workspace) return NULL;

    workspace->plan = NULL;
    workspace->capacity_mpoints = capacity_mpoints;
    workspace->capacity_factors = capacity_factors;
    workspace->active_mpoints = 0;
    workspace->cached_df = 0.0;
    workspace->fft_real = (VECF *)fft_real;
    workspace->fft_imag = (VECF *)fft_imag;
    workspace->fft_real2 = NULL;
    workspace->fft_imag2 = NULL;
    workspace->cobra_real = (VECF *)cobra_real;
    workspace->cobra_imag = (VECF *)cobra_imag;

    size_t total_points = (size_t)capacity_mpoints * (size_t)capacity_factors;
    workspace->spread_first_idx = (int *)alloc_aligned_bytes(total_points * sizeof(int));
    workspace->spread_u = alloc_aligned_float(total_points);
    if (!workspace->spread_first_idx || !workspace->spread_u) {
        nufft1_free_workspace(workspace);
        return NULL;
    }
    return workspace;
}

nufft1_workspace *nufft1_create_workspace(const nufft1_plan *plan, float *fft_real, float *fft_imag, float *cobra_real, float *cobra_imag) {
    if (!plan) return NULL;
    nufft1_workspace *ws = nufft1_create_workspace_for_capacities(plan->Mpoints, plan->num_factors, fft_real, fft_imag, cobra_real, cobra_imag);
    if (!ws) return NULL;
    ws->plan = plan;
    return ws;
}

int nufft1_workspace_set_plan(nufft1_workspace *workspace, const nufft1_plan *plan) {
    if (!workspace || !plan) return -1;
    if (plan->Mpoints > workspace->capacity_mpoints || plan->num_factors > workspace->capacity_factors) return -1;
    workspace->plan = plan;
    workspace->active_mpoints = 0;
    workspace->cached_df = 0.0;
    return 0;
}

void nufft1_workspace_set_pair_buffers(nufft1_workspace *workspace, float *fft_real2, float *fft_imag2) {
    if (!workspace) return;
    workspace->fft_real2 = (VECF *)fft_real2;
    workspace->fft_imag2 = (VECF *)fft_imag2;
}

void nufft1_precompute(nufft1_workspace *workspace, const double *x, int Mpoints, double df) {
    if (!workspace || !workspace->plan || !x || Mpoints <= 0 || Mpoints > workspace->plan->Mpoints) return;
    const nufft1_plan *plan = workspace->plan;
    workspace->active_mpoints = Mpoints;
    workspace->cached_df = df;

    const double n_fft = (double)plan->Nfft;
    const double half_w = 0.5 * (double)PSWF_W;
    const double w_minus_1 = (double)(PSWF_W - 1);

    for (int f_idx = 0; f_idx < plan->num_factors; ++f_idx) {
        int k_factor = f_idx + 1;
        size_t offset = (size_t)f_idx * (size_t)plan->Mpoints;
        int *__restrict first_out = workspace->spread_first_idx + offset;
        float *__restrict u_out = workspace->spread_u + offset;
        const double factor_df = df * (double)k_factor * n_fft;

        for (int m = 0; m < Mpoints; ++m) {
            double x_n = x[m] * factor_df;
            /* Reduce x_n modulo n_fft in double before int conversion to avoid int32 UB on large timestamps. */
            x_n -= floor(x_n / n_fft) * n_fft;
            int m_left = (int)ceil(x_n - half_w);
            double u = 2.0 * ((double)m_left - x_n) + w_minus_1;
            if (u < -1.0) u = -1.0;
            if (u > 1.0) u = 1.0;
            first_out[m] = positive_mod_int(m_left, plan->Nfft);
            u_out[m] = (float)u;
        }
    }
}

void nufft1_workspace_copy_precomputed(nufft1_workspace *dst, const nufft1_workspace *src) {
    if (!dst || !src || !dst->plan || !src->plan) return;
    if (dst->plan != src->plan) return;
    int mp = src->active_mpoints;
    if (mp <= 0 || mp > dst->capacity_mpoints) return;
    dst->active_mpoints = mp;
    dst->cached_df = src->cached_df;
    const nufft1_plan *plan = src->plan;
    size_t total_points = (size_t)plan->num_factors * (size_t)plan->Mpoints;
    memcpy(dst->spread_first_idx, src->spread_first_idx, total_points * sizeof(int));
    memcpy(dst->spread_u, src->spread_u, total_points * sizeof(float));
}

int nufft1_workspace_get_active_mpoints(const nufft1_workspace *workspace) { return workspace ? workspace->active_mpoints : 0; }

/* Evaluate all 9 symmetric PSWF weights at u in [-1, 1] using 4-wide SIMD for outer panels. */
static inline void ppoly_eval_w9(const nufft1_plan *plan, float u, float kval[PSWF_W]) {
    const float u2 = u * u;
    const ppoly_v4f v_u2 = {u2, u2, u2, u2};
    const ppoly_v4f v_u = {u, u, u, u};

    ppoly_v4f ev = plan->ppoly_evenT[4];
    ev = ev * v_u2 + plan->ppoly_evenT[3];
    ev = ev * v_u2 + plan->ppoly_evenT[2];
    ev = ev * v_u2 + plan->ppoly_evenT[1];
    ev = ev * v_u2 + plan->ppoly_evenT[0];

    ppoly_v4f od = plan->ppoly_oddT[3];
    od = od * v_u2 + plan->ppoly_oddT[2];
    od = od * v_u2 + plan->ppoly_oddT[1];
    od = od * v_u2 + plan->ppoly_oddT[0];
    od = od * v_u;

    const ppoly_v4f wl = ev + od;
    const ppoly_v4f wr = ev - od;
    kval[0] = wl[0];
    kval[1] = wl[1];
    kval[2] = wl[2];
    kval[3] = wl[3];

    const float *c = plan->ppoly_center;
    kval[4] = (((c[4] * u2 + c[3]) * u2 + c[2]) * u2 + c[1]) * u2 + c[0];

    kval[5] = wr[3];
    kval[6] = wr[2];
    kval[7] = wr[1];
    kval[8] = wr[0];
}

static void pswf_emit_slots_breadth(const nufft1_plan *plan, const VECF *fr, const VECF *fi, VECF *out_r, VECF *out_i) {
    const int period = plan->slot_period;
    const int nvalid = plan->slot_per_cycle;
    VECF *dst_r = out_r;
    VECF *dst_i = out_i;
    for (int base = 0; base < plan->Nfft; base += period) {
        const float *sd = plan->slot_deconv + base;
        const VECF *sr = fr + base;
        const VECF *si = fi + base;
        for (int k = 0; k < nvalid; ++k) {
            const int src = (int)plan->slot_offsets[k];
            const VECF d = BREADTH_SPLAT(sd[src]);
            STORE_BVEC(dst_r++, LOAD_BVEC(&sr[src]) * d);
            STORE_BVEC(dst_i++, LOAD_BVEC(&si[src]) * d);
        }
    }
}

static void pswf_emit_slots_raw_breadth(const nufft1_plan *plan, const VECF *fr, const VECF *fi, VECF *out_r, VECF *out_i) {
    const int period = plan->slot_period;
    const int nvalid = plan->slot_per_cycle;
    VECF *dst_r = out_r;
    VECF *dst_i = out_i;
    if (period == 8 && nvalid == 6) {
        for (int base = 0; base < plan->Nfft; base += 8) {
            const VECF *sr = fr + base;
            const VECF *si = fi + base;
            dst_r[0] = sr[0];
            dst_i[0] = si[0];
            dst_r[1] = sr[2];
            dst_i[1] = si[2];
            dst_r[2] = sr[3];
            dst_i[2] = si[3];
            dst_r[3] = sr[4];
            dst_i[3] = si[4];
            dst_r[4] = sr[5];
            dst_i[4] = si[5];
            dst_r[5] = sr[7];
            dst_i[5] = si[7];
            dst_r += 6;
            dst_i += 6;
        }
        return;
    }
    if (period == 4 && nvalid == 2) {
        for (int base = 0; base < plan->Nfft; base += 4) {
            const VECF *sr = fr + base;
            const VECF *si = fi + base;
            dst_r[0] = sr[0];
            dst_i[0] = si[0];
            dst_r[1] = sr[3];
            dst_i[1] = si[3];
            dst_r += 2;
            dst_i += 2;
        }
        return;
    }
    for (int base = 0; base < plan->Nfft; base += period) {
        const VECF *sr = fr + base;
        const VECF *si = fi + base;
        for (int k = 0; k < nvalid; ++k) {
            const int src = (int)plan->slot_offsets[k];
            *dst_r++ = sr[src];
            *dst_i++ = si[src];
        }
    }
}

static void finish_fft_breadth(const nufft1_workspace *ws, VECF *fr, VECF *fi, VECF *out_r, VECF *out_i, int mode) {
    const nufft1_plan *plan = ws->plan;
    const int nfft = plan->Nfft;
    for (int i = 0; i < plan->spread_pad; ++i) {
        const int src = nfft + i;
        const int dst = i % nfft;
        STORE_BVEC(&fr[dst], LOAD_BVEC(&fr[dst]) + LOAD_BVEC(&fr[src]));
        STORE_BVEC(&fi[dst], LOAD_BVEC(&fi[dst]) + LOAD_BVEC(&fi[src]));
    }

    sande_tukey_in_place_breadth_with_fuse(fr, fi, plan->nanofft_p->twiddle_real, plan->nanofft_p->twiddle_imag, (uint32_t)nfft, plan->nanofft_p->fuse);

    if ((mode == NUFFT1_OUT_SLOTS || mode == NUFFT1_OUT_SLOTS_RAW) && plan->slots_ok) {
        if (mode == NUFFT1_OUT_SLOTS_RAW)
            pswf_emit_slots_raw_breadth(plan, fr, fi, out_r, out_i);
        else
            pswf_emit_slots_breadth(plan, fr, fi, out_r, out_i);
        return;
    }

    bit_reverse_permutation_breadth_impl(fr, fi, (uint32_t)nfft, ws->cobra_real, ws->cobra_imag, g_nufft1_scaling.f_bitrev_cobravo);

    for (int k = 0; k < plan->Nout; ++k) {
        const int k_prime = k - plan->output_shift;
        const int fft_idx = (k_prime >= 0) ? k_prime : (nfft + k_prime);
        const VECF d = BREADTH_SPLAT(plan->deconv[k]);
        STORE_BVEC(&out_r[k], LOAD_BVEC(&fr[fft_idx]) * d);
        STORE_BVEC(&out_i[k], LOAD_BVEC(&fi[fft_idx]) * d);
    }
}

static inline void compute_breadth_freq_vecs(const nufft1_plan *plan, double df, double f0, int block, int block_base, int freq_factor, DVEC *freq_lo,
                                             DVEC *freq_hi) {
    for (int l = 0; l < DVEC_LEN; ++l) {
        freq_lo->values[l] = (double)freq_factor * (f0 + ((double)(block_base + l) * (double)block + (double)plan->output_shift) * df);
        freq_hi->values[l] = (double)freq_factor * (f0 + ((double)(block_base + DVEC_LEN + l) * (double)block + (double)plan->output_shift) * df);
    }
}

void nufft1_execute_breadth(nufft1_workspace *workspace, const double *x, const float *val, double f0, int block, int block_base, int freq_factor, int mode,
                            float *out_real, float *out_imag) {
    if (!workspace || !workspace->plan || !x || !val || !out_real || !out_imag) return;
    const nufft1_plan *plan = workspace->plan;
    int f_idx = freq_factor - 1;
    if (f_idx < 0 || f_idx >= plan->num_factors || workspace->active_mpoints <= 0) return;

    const size_t offset = (size_t)f_idx * (size_t)plan->Mpoints;
    const int *__restrict first_idx = workspace->spread_first_idx + offset;
    const float *__restrict u_arr = workspace->spread_u + offset;

    VECF *__restrict fr = workspace->fft_real;
    VECF *__restrict fi = workspace->fft_imag;
    memset(fr, 0, (size_t)plan->fft_alloc_len * sizeof(VECF));
    memset(fi, 0, (size_t)plan->fft_alloc_len * sizeof(VECF));

    DVEC freq_lo, freq_hi;
    compute_breadth_freq_vecs(plan, workspace->cached_df, f0, block, block_base, freq_factor, &freq_lo, &freq_hi);

    const int mpoints = workspace->active_mpoints;
    float kval[PSWF_W];
    for (int m = 0; m < mpoints; ++m) {
        const DVEC xm = SET_DVEC(x[m]);
        VEC c, s;
        sincos2pif_d_vec((DVEC){.data = xm.data * freq_lo.data}, (DVEC){.data = xm.data * freq_hi.data}, &c, &s);
        const VECF v = BREADTH_SPLAT(val[m]);
        const VECF sy_r = (VECF)c.data * v;
        const VECF sy_i = (VECF)s.data * v;

        const int first = first_idx[m];
        ppoly_eval_w9(plan, u_arr[m], kval);
        for (int l = 0; l < PSWF_W; ++l) {
            const int idx = first + l;
            const VECF kv = BREADTH_SPLAT(kval[l]);
            STORE_BVEC(&fr[idx], LOAD_BVEC(&fr[idx]) + sy_r * kv);
            STORE_BVEC(&fi[idx], LOAD_BVEC(&fi[idx]) + sy_i * kv);
        }
    }

    finish_fft_breadth(workspace, fr, fi, (VECF *)out_real, (VECF *)out_imag, mode);
}

void nufft1_execute_breadth_pair(nufft1_workspace *workspace, const double *x, const float *val1, const float *val2, double f0, int block, int block_base,
                                 int freq_factor, int mode, float *out1_real, float *out1_imag, float *out2_real, float *out2_imag) {
    if (!workspace || !workspace->plan || !x || !val1 || !val2 || !out1_real || !out1_imag || !out2_real || !out2_imag) return;
    if (!workspace->fft_real2 || !workspace->fft_imag2) {
        nufft1_execute_breadth(workspace, x, val1, f0, block, block_base, freq_factor, mode, out1_real, out1_imag);
        nufft1_execute_breadth(workspace, x, val2, f0, block, block_base, freq_factor, mode, out2_real, out2_imag);
        return;
    }

    const nufft1_plan *plan = workspace->plan;
    int f_idx = freq_factor - 1;
    if (f_idx < 0 || f_idx >= plan->num_factors || workspace->active_mpoints <= 0) return;

    const size_t offset = (size_t)f_idx * (size_t)plan->Mpoints;
    const int *__restrict first_idx = workspace->spread_first_idx + offset;
    const float *__restrict u_arr = workspace->spread_u + offset;

    VECF *__restrict fr1 = workspace->fft_real;
    VECF *__restrict fi1 = workspace->fft_imag;
    VECF *__restrict fr2 = workspace->fft_real2;
    VECF *__restrict fi2 = workspace->fft_imag2;
    memset(fr1, 0, (size_t)plan->fft_alloc_len * sizeof(VECF));
    memset(fi1, 0, (size_t)plan->fft_alloc_len * sizeof(VECF));
    memset(fr2, 0, (size_t)plan->fft_alloc_len * sizeof(VECF));
    memset(fi2, 0, (size_t)plan->fft_alloc_len * sizeof(VECF));

    DVEC freq_lo, freq_hi;
    compute_breadth_freq_vecs(plan, workspace->cached_df, f0, block, block_base, freq_factor, &freq_lo, &freq_hi);

    const int mpoints = workspace->active_mpoints;
    float kval[PSWF_W];
    for (int m = 0; m < mpoints; ++m) {
        const DVEC xm = SET_DVEC(x[m]);
        VEC c, s;
        sincos2pif_d_vec((DVEC){.data = xm.data * freq_lo.data}, (DVEC){.data = xm.data * freq_hi.data}, &c, &s);
        const VECF vc = (VECF)c.data;
        const VECF vs = (VECF)s.data;
        const VECF v1 = BREADTH_SPLAT(val1[m]);
        const VECF v2 = BREADTH_SPLAT(val2[m]);
        const VECF sy1_r = vc * v1;
        const VECF sy1_i = vs * v1;
        const VECF sy2_r = vc * v2;
        const VECF sy2_i = vs * v2;

        const int first = first_idx[m];
        ppoly_eval_w9(plan, u_arr[m], kval);
        for (int l = 0; l < PSWF_W; ++l) {
            const int idx = first + l;
            const VECF kv = BREADTH_SPLAT(kval[l]);
            STORE_BVEC(&fr1[idx], LOAD_BVEC(&fr1[idx]) + sy1_r * kv);
            STORE_BVEC(&fi1[idx], LOAD_BVEC(&fi1[idx]) + sy1_i * kv);
            STORE_BVEC(&fr2[idx], LOAD_BVEC(&fr2[idx]) + sy2_r * kv);
            STORE_BVEC(&fi2[idx], LOAD_BVEC(&fi2[idx]) + sy2_i * kv);
        }
    }

    finish_fft_breadth(workspace, fr1, fi1, (VECF *)out1_real, (VECF *)out1_imag, mode);
    finish_fft_breadth(workspace, fr2, fi2, (VECF *)out2_real, (VECF *)out2_imag, mode);
}

void nufft1_finish_slots_breadth(nufft1_workspace *workspace, const float *compact_in, float *out, int block, int active_lanes, int total_remaining) {
    if (!workspace || !workspace->plan || !compact_in || !out || active_lanes <= 0 || total_remaining <= 0 || block <= 0) return;
    const nufft1_plan *plan = workspace->plan;
    if (!plan->slots_ok || plan->slot_period <= 0 || block > plan->Nout) return;
    if (active_lanes > VECF_LEN) active_lanes = VECF_LEN;

    const VECF *compact = (const VECF *)compact_in;
    /* fft_real is dead between NuFFT batches and has size >= Nfft * sizeof(VECF). */
    VECF *padded = workspace->fft_real;
    memset(padded, 0, (size_t)plan->Nfft * sizeof(VECF));

    int s = 0;
    for (int base = 0; base < plan->Nfft; base += plan->slot_period) {
        for (int k = 0; k < plan->slot_per_cycle; ++k) padded[base + (int)plan->slot_offsets[k]] = compact[s++];
    }

    bit_reverse_permutation_1d_breadth_impl(padded, (uint32_t)plan->Nfft, workspace->cobra_real, g_nufft1_scaling.f_bitrev_cobravo);

    const int split = plan->output_shift;
    const int first_bin = plan->Nfft - split;
    for (int v = 0; v < active_lanes; ++v) {
        const int rem = total_remaining - v * block;
        if (rem <= 0) break;
        const int count_v = (rem < block) ? rem : block;
        const int first = (split < count_v) ? split : count_v;
        float *dst = out + (size_t)v * (size_t)block;
        for (int k = 0; k < first; ++k) dst[k] = padded[first_bin + k][v];
        for (int k = first; k < count_v; ++k) dst[k] = padded[k - split][v];
    }
}

int nufft1_workspace_slots_ok(const nufft1_workspace *workspace) { return (workspace && workspace->plan) ? workspace->plan->slots_ok : 0; }

const float *nufft1_deconv(const nufft1_plan *plan) { return plan ? plan->deconv : NULL; }

const float *nufft1_slot_deconv(const nufft1_plan *plan) { return (plan && plan->slots_ok) ? plan->slot_deconv_compact : NULL; }

const float *nufft1_slot_phi_hat(const nufft1_plan *plan) { return (plan && plan->slots_ok) ? plan->slot_phi_hat_compact : NULL; }

void nufft1_free_workspace(nufft1_workspace *workspace) {
    if (!workspace) return;
    free(workspace->spread_first_idx);
    free(workspace->spread_u);
    free(workspace);
}

void nufft1_free_plan(nufft1_plan *plan) {
    if (!plan) return;
    free(plan->phi_hat);
    free(plan->deconv);
    free(plan->slot_deconv);
    free(plan->slot_phi_hat);
    free(plan->slot_deconv_compact);
    free(plan->slot_phi_hat_compact);
    nufft1_nanofft_destroy_plan(plan->nanofft_p);
    free(plan);
}

int nufft1_plan_len(const nufft1_plan *plan) { return plan ? plan->N : 0; }

int nufft1_output_len(const nufft1_plan *plan) { return plan ? plan->Nout : 0; }

int nufft1_mpoints(const nufft1_plan *plan) { return plan ? plan->Mpoints : 0; }

/* -------------------------------------------------------------------------
 * Breadth-first cost model & block size optimizer (from Toeplitz-LS)
 * ------------------------------------------------------------------------- */

static int bitceil_double(double x) {
    if (x <= 1.0) return 1;
    double capped = x > (double)UINT32_MAX ? (double)UINT32_MAX : x;
    return bitceil_int((unsigned int)ceil(capped));
}

double nufft1_approximate_cost(int N, int M, int block, int degree, int is_aov, double alpha, double beta_exec, double beta_pre, double gamma,
                               double b_fft_ratio, int backend) {
    int block_eff = block;
    if (backend == PSWF_BACKEND_43) block_eff += block_eff >> 1;
    if (block_eff <= 0) block_eff = 1;

    int d = (degree > 0) ? degree : 1;
    double batch_eff = (double)VECF_LEN * (double)block_eff;
    double n_batches = ceil((double)N / batch_eff);
    if (n_batches < 1.0) n_batches = 1.0;

    double n_factors = is_aov ? (double)(2 * d) : (double)d;
    double n_execs = is_aov ? (double)(3 * d) : (double)d;

    double fft_cost = n_execs * n_batches * b_fft_ratio * (double)block_eff * pow((double)block, alpha);
    double exec_cost = beta_exec * n_execs * n_batches * (double)M;
    double pre_cost = beta_pre * n_factors * (double)M;
    double deconv_cost = gamma * (double)block_eff;
    return fft_cost + exec_cost + pre_cost + deconv_cost;
}

int nufft1_optimize_plan_size(int N, int M, int degree, int is_aov, double alpha, double beta_exec, double beta_pre, double gamma, double b_fft_ratio,
                              int backend) {
    const int min_block = 16;
    double target = ceil((double)N / (double)VECF_LEN);
    int n_cap = bitceil_double(target);
    if (n_cap < min_block) n_cap = min_block;
    if (n_cap > (1 << 20)) n_cap = 1 << 20;

    int best_block = min_block;
    double best_cost = nufft1_approximate_cost(N, M, min_block, degree, is_aov, alpha, beta_exec, beta_pre, gamma, b_fft_ratio, backend);
    for (int block = min_block << 1; block <= n_cap; block <<= 1) {
        double cost = nufft1_approximate_cost(N, M, block, degree, is_aov, alpha, beta_exec, beta_pre, gamma, b_fft_ratio, backend);
        if (cost < best_cost) {
            best_cost = cost;
            best_block = block;
        }
    }
    return best_block;
}

int nufft1_pswf43_plan_len_from_base(int base_len) {
    if (base_len <= 0) return 0;
    int plan_len = (base_len * 2 + 2) / 3;
    plan_len = (plan_len + 3) & ~3;
    return plan_len < 4 ? 4 : plan_len;
}

int nufft1_pswf43_output_len_for_plan(int plan_len) {
    if (plan_len <= 0) return 0;
    return plan_len + (plan_len >> 1);
}

#include <time.h>

static double cal_now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int cal_cmp_double(const void *a, const void *b) {
    double x = *(const double *)a;
    double y = *(const double *)b;
    return (x > y) - (x < y);
}

static double cal_median(double *v, int n) {
    qsort(v, (size_t)n, sizeof(double), cal_cmp_double);
    return v[n / 2];
}

int nufft1_calibrate_runtime(nufft1_scaling_t *out, int level) {
    if (!out) return -1;
    *out = g_nufft1_scaling;

    const int rounds = (level <= 0) ? 3 : ((level == 1) ? 5 : 9);
    const int lanes = VECF_LEN;
    const uint32_t max_n = 131072u; /* Nfft up to 2 * 65536 (log2(block) = 4..16) */

    /* 1. Benchmark breadth FFT fuse = 1..4 on N=1024 */
    float *tw_r = (float *)aligned_alloc(64, (size_t)max_n * 4u * sizeof(float));
    float *tw_i = (float *)aligned_alloc(64, (size_t)max_n * 4u * sizeof(float));
    VECF *fr = (VECF *)aligned_alloc(64, (size_t)max_n * sizeof(VECF));
    VECF *fi = (VECF *)aligned_alloc(64, (size_t)max_n * sizeof(VECF));
    VECF *cr = (VECF *)aligned_alloc(64, 4096u * sizeof(VECF));
    VECF *ci = (VECF *)aligned_alloc(64, 4096u * sizeof(VECF));
    if (!tw_r || !tw_i || !fr || !fi || !cr || !ci) {
        free(tw_r);
        free(tw_i);
        free(fr);
        free(fi);
        free(cr);
        free(ci);
        return -1;
    }
    memset(fr, 0, (size_t)max_n * sizeof(VECF));
    memset(fi, 0, (size_t)max_n * sizeof(VECF));
    for (uint32_t i = 0; i < max_n; ++i) {
        VECF zr = {0};
        VECF zi = {0};
        fr[i] = zr + sinf((float)i * 0.013f);
        fi[i] = zi + cosf((float)i * 0.017f);
    }

    int best_fuse = 1;
    double best_fuse_t = 1e30;
    double samples[16];
    for (int f = 1; f <= 4; ++f) {
        nufft1_nanofft_plan *p = nufft1_nanofft_make_plan_breadth(1024u, tw_r, tw_i, 0, f);
        if (!p) continue;
        sande_tukey_in_place_breadth_with_fuse(fr, fi, p->twiddle_real, p->twiddle_imag, 1024u, p->fuse);
        for (int r = 0; r < rounds; ++r) {
            double t0 = cal_now_sec();
            for (int it = 0; it < 40; ++it) sande_tukey_in_place_breadth_with_fuse(fr, fi, p->twiddle_real, p->twiddle_imag, 1024u, p->fuse);
            samples[r] = (cal_now_sec() - t0) / 40.0;
        }
        nufft1_nanofft_destroy_plan(p);
        double med = cal_median(samples, rounds);
        if (med < best_fuse_t) {
            best_fuse_t = med;
            best_fuse = f;
        }
    }
    out->f_b_fft_fuse = best_fuse;

    /* 2. Measure per-size aggregate breadth FFT timings across block = 16..65536 (Nfft = 32..131072)
     *    and fit b_alpha from Nfft = 256..8192 log-log timing. */
    memset(out->fft_breadth_ns, 0, sizeof(out->fft_breadth_ns));
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    int fit_cnt = 0;
    double unit_fft_128 = best_fuse_t / (1024.0 * 10.0) * (128.0 * 7.0);
    for (int logb = NUFFT1_FFT_LOG_MIN; logb <= NUFFT1_FFT_LOG_MAX; ++logb) {
        int idx = logb - NUFFT1_FFT_LOG_MIN;
        if (level <= 0 && ((logb & 1) != 0)) continue; /* fast mode measures even powers & interpolates */
        uint32_t nfft = 1u << (logb + 1);
        int iters = (nfft <= 256u) ? 128 : ((nfft <= 2048u) ? 40 : ((nfft <= 16384u) ? 10 : ((nfft <= 65536u) ? 4 : 2)));
        nufft1_nanofft_plan *p = nufft1_nanofft_make_plan_breadth(nfft, tw_r, tw_i, 0, best_fuse);
        if (!p) continue;
        sande_tukey_in_place_breadth_with_fuse(fr, fi, p->twiddle_real, p->twiddle_imag, nfft, p->fuse);
        for (int r = 0; r < rounds; ++r) {
            double t0 = cal_now_sec();
            for (int it = 0; it < iters; ++it) sande_tukey_in_place_breadth_with_fuse(fr, fi, p->twiddle_real, p->twiddle_imag, nfft, p->fuse);
            samples[r] = (cal_now_sec() - t0) / (double)iters;
        }
        nufft1_nanofft_destroy_plan(p);
        double med = cal_median(samples, rounds);
        out->fft_breadth_ns[idx] = med * 1e9;
        if (nfft == 256u || nfft == 1024u || nfft == 4096u || nfft == 8192u) {
            double x = log((double)nfft);
            double y = log(med / (double)nfft);
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
            fit_cnt++;
        }
    }
    /* Log-interpolate any skipped odd slots in fast mode */
    for (int idx = 1; idx + 1 < NUFFT1_FFT_TABLE_LEN; ++idx) {
        if (!(out->fft_breadth_ns[idx] > 0.0) && out->fft_breadth_ns[idx - 1] > 0.0 && out->fft_breadth_ns[idx + 1] > 0.0) {
            out->fft_breadth_ns[idx] = sqrt(out->fft_breadth_ns[idx - 1] * out->fft_breadth_ns[idx + 1]);
        }
    }
    double denom = (double)fit_cnt * sxx - sx * sx;
    double slope = (fit_cnt >= 2 && denom > 1e-12) ? (((double)fit_cnt * sxy - sx * sy) / denom) : 0.14;
    if (slope < 0.05) slope = 0.05;
    if (slope > 0.45) slope = 0.45;
    out->f_alpha = slope;
    out->f_b_alpha = slope;
    out->f_b_fft_ratio = 1.0;

    /* 3. Bit-reversal COBRA vs COBRAVO on N=16384 */
    double t_tbl = 1e30, t_cob = 1e30;
    for (int r = 0; r < rounds; ++r) {
        double t0 = cal_now_sec();
        for (int it = 0; it < 8; ++it) bit_reverse_permutation_breadth_impl(fr, fi, 16384u, cr, ci, 0);
        samples[r] = (cal_now_sec() - t0) / 8.0;
    }
    t_tbl = cal_median(samples, rounds);
    for (int r = 0; r < rounds; ++r) {
        double t0 = cal_now_sec();
        for (int it = 0; it < 8; ++it) bit_reverse_permutation_breadth_impl(fr, fi, 16384u, cr, ci, 1);
        samples[r] = (cal_now_sec() - t0) / 8.0;
    }
    t_cob = cal_median(samples, rounds);
    out->f_bitrev_cobravo = (t_cob <= t_tbl) ? 1 : 0;

    /* 4. Measure PSWF21 & PSWF43 precompute + execute ratios + physical spreading ns/pt */
    const int M = 1024;
    double *tx = (double *)malloc((size_t)M * sizeof(double));
    float *vy = (float *)malloc((size_t)M * sizeof(float));
    float *out_r = (float *)aligned_alloc(64, 2048u * (size_t)lanes * sizeof(float));
    float *out_i = (float *)aligned_alloc(64, 2048u * (size_t)lanes * sizeof(float));
    if (tx && vy && out_r && out_i) {
        for (int i = 0; i < M; ++i) {
            /* Span [0, 0.99/df) so spreading touches the full FFT grid as in real light curves. */
            tx[i] = ((double)i / (double)M) * 990.0 + 0.01 * sin((double)i);
            vy[i] = sinf((float)i * 0.25f);
        }
        double score_43 = 0.0;
        for (int mi = 0; mi < 2; ++mi) {
            nufft1_mode mode = (mi == 0) ? NUFFT1_PSWF21 : NUFFT1_PSWF43;
            int n_plan = (mode == NUFFT1_PSWF21) ? 1024 : 768;
            nufft1_external_sizes esz = nufft1_external_sizes_for_plan(n_plan, mode);
            float *ptw_r = (float *)aligned_alloc(64, ((esz.twiddle_len * sizeof(float) + 63u) & ~63u));
            float *ptw_i = (float *)aligned_alloc(64, ((esz.twiddle_len * sizeof(float) + 63u) & ~63u));
            float *pfr = (float *)aligned_alloc(64, ((esz.fft_len * sizeof(float) + 63u) & ~63u));
            float *pfi = (float *)aligned_alloc(64, ((esz.fft_len * sizeof(float) + 63u) & ~63u));
            float *pcr = (float *)aligned_alloc(64, ((esz.cobra_len * sizeof(float) + 63u) & ~63u));
            float *pci = (float *)aligned_alloc(64, ((esz.cobra_len * sizeof(float) + 63u) & ~63u));
            nufft1_plan *plan = nufft1_initialize_shared(M, n_plan, 1, mode, ptw_r, ptw_i);
            nufft1_workspace *ws = plan ? nufft1_create_workspace(plan, pfr, pfi, pcr, pci) : NULL;
            if (plan && ws) {
                int out_len = nufft1_output_len(plan);
                nufft1_precompute(ws, tx, M, 1e-3);
                for (int r = 0; r < rounds; ++r) {
                    double t0 = cal_now_sec();
                    for (int it = 0; it < 20; ++it) nufft1_precompute(ws, tx, M, 1e-3);
                    samples[r] = (cal_now_sec() - t0) / 20.0;
                }
                double t_pre = cal_median(samples, rounds);
                nufft1_execute_breadth(ws, tx, vy, 0.1, out_len, 0, 1, NUFFT1_OUT_SLOTS_RAW, out_r, out_i);
                for (int r = 0; r < rounds; ++r) {
                    double t0 = cal_now_sec();
                    for (int it = 0; it < 20; ++it) {
                        nufft1_execute_breadth(ws, tx, vy, 0.1, out_len, 0, 1, NUFFT1_OUT_SLOTS_RAW, out_r, out_i);
                    }
                    samples[r] = (cal_now_sec() - t0) / 20.0;
                }
                double t_exe = cal_median(samples, rounds);
                /* Subtract measured Nfft=2048 breadth FFT time (block=1024 -> idx = 10 - 4 = 6) to isolate pure spreading cost */
                double fft_sub_s = (out->fft_breadth_ns[10 - NUFFT1_FFT_LOG_MIN] > 0.0) ? (out->fft_breadth_ns[10 - NUFFT1_FFT_LOG_MIN] * 1e-9) : 0.0;
                double t_spread_only = (t_exe > fft_sub_s * 1.1) ? (t_exe - fft_sub_s) : (t_exe * 0.5);
                double spread_ns_pt = (t_spread_only * 1e9) / (double)M;
                double pre_ns_pt = (t_pre * 1e9) / (double)M;

                double denom_u = (unit_fft_128 > 1e-12) ? (unit_fft_128 * (double)M / 128.0) : 1e-6;
                double beta = t_exe / denom_u;
                double pre = t_pre / denom_u;
                if (beta < 0.2) beta = 0.2;
                if (beta > 50.0) beta = 50.0;
                if (pre < 0.01) pre = 0.01;
                if (pre > 20.0) pre = 20.0;
                if (mode == NUFFT1_PSWF21) {
                    out->pswf21_beta = beta;
                    out->pswf21_pre = pre;
                    out->pswf21_pre_ns_pt = pre_ns_pt;
                    out->pswf21_spread_ns_pt = spread_ns_pt;
                } else {
                    out->pswf43_beta = beta;
                    out->pswf43_pre = pre;
                    out->pswf43_pre_ns_pt = pre_ns_pt;
                    out->pswf43_spread_ns_pt = spread_ns_pt;
                    score_43 = (t_exe * 1e9) / (double)(out_len * lanes);
                }
            }
            nufft1_free_workspace(ws);
            nufft1_free_plan(plan);
            free(ptw_r);
            free(ptw_i);
            free(pfr);
            free(pfi);
            free(pcr);
            free(pci);
        }
        out->bench_score_ns = score_43;
        out->phys_valid = (out->pswf43_spread_ns_pt > 0.0 && out->fft_breadth_ns[10 - NUFFT1_FFT_LOG_MIN] > 0.0) ? 1 : 0;
    }
    free(tx);
    free(vy);
    free(out_r);
    free(out_i);
    free(tw_r);
    free(tw_i);
    free(fr);
    free(fi);
    free(cr);
    free(ci);
    return 0;
}
