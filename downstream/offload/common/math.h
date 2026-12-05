#ifndef TLS_VK_MATH_H
#define TLS_VK_MATH_H

/* Host-side plain C11 math types and binary16 / Dekker double-float converters. */

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#ifndef M_PI
#    define M_PI 3.14159265358979323846
#endif

static inline uint32_t vk_bit_reverse(uint32_t x, int bits) {
    if (bits <= 0) return 0u;
    x = ((x & 0x55555555u) << 1) | ((x >> 1) & 0x55555555u);
    x = ((x & 0x33333333u) << 2) | ((x >> 2) & 0x33333333u);
    x = ((x & 0x0F0F0F0Fu) << 4) | ((x >> 4) & 0x0F0F0F0Fu);
    x = ((x & 0x00FF00FFu) << 8) | ((x >> 8) & 0x00FF00FFu);
    x = (x << 16) | (x >> 16);
    return x >> (32 - bits);
}

static inline uint32_t vk_f32_to_u32(float f) {
    uint32_t u;
    memcpy(&u, &f, sizeof(u));
    return u;
}

static inline float vk_u32_to_f32(uint32_t u) {
    float f;
    memcpy(&f, &u, sizeof(f));
    return f;
}

static inline uint16_t vk_f32_to_f16_bits(float f) {
    uint32_t u = vk_f32_to_u32(f);
    uint32_t sign = (u >> 16) & 0x8000u;
    uint32_t abs_u = u & 0x7FFFFFFFu;
    if (__builtin_expect(abs_u >= 0x47800000u, 0)) {
        if (abs_u > 0x7F800000u) return (uint16_t)(sign | 0x7E00u);
        return (uint16_t)(sign | 0x7C00u);
    }
    if (__builtin_expect(abs_u < 0x38800000u, 0)) {
        if (abs_u < 0x33000000u) return (uint16_t)sign;
        uint32_t exp = abs_u >> 23;
        uint32_t mant = (abs_u & 0x007FFFFFu) | 0x00800000u;
        int shift = 126 - (int)exp;
        uint32_t round_bit = 1u << (shift - 1);
        uint32_t rem = mant & ((1u << shift) - 1u);
        uint32_t h = mant >> shift;
        if (rem > round_bit || (rem == round_bit && (h & 1u))) ++h;
        return (uint16_t)(sign | h);
    }
    uint32_t h_unrounded = (abs_u - 0x38000000u) >> 13;
    uint32_t rem = abs_u & 0x1FFFu;
    uint32_t inc = (rem > 0x1000u || (rem == 0x1000u && (h_unrounded & 1u))) ? 1u : 0u;
    return (uint16_t)(sign | (h_unrounded + inc));
}

static inline float vk_f16_bits_to_f32(uint16_t h) {
    uint32_t sign = ((uint32_t)h & 0x8000u) << 16;
    uint32_t exp = ((uint32_t)h >> 10) & 0x1Fu;
    uint32_t mant = (uint32_t)h & 0x03FFu;
    uint32_t u = 0;
    if (exp == 0u) {
        if (mant == 0u) {
            u = sign;
        } else {
            uint32_t m = mant;
            uint32_t e = 127u - 14u;
            while ((m & 0x0400u) == 0u) {
                m <<= 1;
                --e;
            }
            m &= 0x03FFu;
            u = sign | (e << 23) | (m << 13);
        }
    } else if (exp == 31u) {
        u = sign | 0x7F800000u | (mant << 13);
    } else {
        u = sign | ((exp + (127u - 15u)) << 23) | (mant << 13);
    }
    return vk_u32_to_f32(u);
}

typedef struct VkComplexh {
    uint16_t re;
    uint16_t im;
} VkComplexh;

typedef struct VkComplexf {
    float re;
    float im;
} VkComplexf;

typedef struct VkComplex {
    double re;
    double im;
} VkComplex;

typedef struct VkDf {
    float hi;
    float lo;
} VkDf;

typedef struct VkComplexdf {
    VkDf re;
    VkDf im;
} VkComplexdf;

_Static_assert(sizeof(VkComplexh) == 4, "VkComplexh must be 4 bytes");
_Static_assert(sizeof(VkComplexf) == 8, "VkComplexf must be 8 bytes");
_Static_assert(sizeof(VkComplex) == 16, "VkComplex must be 16 bytes");
_Static_assert(sizeof(VkDf) == 8, "VkDf must be 8 bytes");
_Static_assert(sizeof(VkComplexdf) == 16, "VkComplexdf must be 16 bytes");

static inline VkDf vk_df_make(float hi, float lo) {
    VkDf v = {hi, lo};
    return v;
}

static inline VkDf vk_df_from_double(double d) {
    float hi = (float)d;
    float lo = (float)(d - (double)hi);
    VkDf v = {hi, lo};
    return v;
}

static inline double vk_df_to_double(VkDf a) { return (double)a.hi + (double)a.lo; }

static inline VkComplexh vk_complexh_from_doubles(double r, double i) {
    VkComplexh c = {vk_f32_to_f16_bits((float)r), vk_f32_to_f16_bits((float)i)};
    return c;
}

#endif /* TLS_VK_MATH_H */
