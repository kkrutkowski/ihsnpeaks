#ifndef IHSNPEAKS_CSORT_H
#define IHSNPEAKS_CSORT_H

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Phase key helpers: low 16 bits of each uint64_t record carry the quantized phase key. */
static inline uint16_t phase_key_bits(double phase, unsigned bits) {
    double frac = phase - floor(phase);
    unsigned scale = 1U << bits;
    unsigned k = (unsigned)(frac * (double)scale);
    return (uint16_t)(k & (scale - 1U));
}

static inline uint16_t phase_key_10(double phase) {
    double frac = phase - floor(phase);
    return (uint16_t)((unsigned)(frac * 1024.0) & 1023U);
}

static inline uint16_t phase_key_16(double phase) {
    double frac = phase - floor(phase);
    return (uint16_t)((unsigned)(frac * 65536.0) & 0xFFFFU);
}

static inline uint16_t extract_key(uint64_t value) { return (uint16_t)(value & 1023U); }

static inline uint16_t extract_key_16(uint64_t value) { return (uint16_t)(value & 0xFFFFU); }

static inline uint64_t phase_pack_index(uint16_t key, uint32_t idx) { return (((uint64_t)idx) << 16U) | (uint64_t)key; }

static inline uint32_t phase_unpack_index(uint64_t value) { return (uint32_t)(value >> 16U); }

/*
 * Scatter-only counting sort stage given a precomputed histogram counts[0..nbins-1].
 * Supports out != in directly; falls back to an internal copy if out == in.
 */
static inline void csort64_scatter_fixed(const uint64_t* in, size_t n, uint64_t* out, uint32_t* counts, unsigned nbins) {
    if (n <= 1U) {
        if (n == 1U && out != in) out[0] = in[0];
        return;
    }

    const uint64_t mask = (uint64_t)(nbins - 1U);
    const uint64_t* src = in;
    uint64_t* owned_copy = NULL;
    if (out == in) {
        owned_copy = (uint64_t*)malloc(n * sizeof(uint64_t));
        if (!owned_copy) return;
        memcpy(owned_copy, in, n * sizeof(uint64_t));
        src = owned_copy;
    }

    uint32_t acc = 0U;
    for (unsigned b = 0U; b < nbins; ++b) {
        uint32_t c = counts[b];
        counts[b] = acc;
        acc += c;
    }

    for (size_t i = 0U; i < n; ++i) {
        uint64_t v = src[i];
        out[counts[v & mask]++] = v;
    }

    if (owned_copy) free(owned_copy);
}

/*
 * Stable, forward-scanning counting sort for 64-bit records keyed by their low
 * `bits` bits (6 <= bits <= 10, i.e., 64..1024 bins).
 * Uses a stack-resident uint32_t histogram (256 B .. 4 KB, always L1-hot).
 * Supports out != in directly; falls back to an internal copy if out == in.
 */
static inline void csort64_fixed(const uint64_t* in, size_t n, uint64_t* out, unsigned nbins) {
    if (n <= 1U) {
        if (n == 1U && out != in) out[0] = in[0];
        return;
    }

    uint32_t counts[1024];
    const uint64_t mask = (uint64_t)(nbins - 1U);
    memset(counts, 0, (size_t)nbins * sizeof(uint32_t));

    size_t i = 0U;
    for (; i + 4U <= n; i += 4U) {
        counts[in[i + 0U] & mask]++;
        counts[in[i + 1U] & mask]++;
        counts[in[i + 2U] & mask]++;
        counts[in[i + 3U] & mask]++;
    }
    for (; i < n; ++i) {
        counts[in[i] & mask]++;
    }

    csort64_scatter_fixed(in, n, out, counts, nbins);
}

static inline void csort64_bits(const uint64_t* in, size_t n, uint64_t* out, unsigned bits) {
    switch (bits) {
        case 6U:
            csort64_fixed(in, n, out, 64U);
            return;
        case 7U:
            csort64_fixed(in, n, out, 128U);
            return;
        case 8U:
            csort64_fixed(in, n, out, 256U);
            return;
        case 9U:
            csort64_fixed(in, n, out, 512U);
            return;
        case 10U:
        default:
            csort64_fixed(in, n, out, 1024U);
            return;
    }
}

/*
 * Scatter passes of 2-pass 8+8-bit LSD radix sort given precomputed byte
 * histograms c0[256] (low byte) and c1[256] (high byte). Safe when out == in.
 */
static inline void radix_sort64_16_from_hist(const uint64_t* in, size_t n, uint64_t* out, uint64_t* tmp, size_t tmp_cap, uint32_t c0[256], uint32_t c1[256]) {
    if (n <= 1U) {
        if (n == 1U && out != in) out[0] = in[0];
        return;
    }

    bool skip_lo = false;
    bool skip_hi = false;
    uint32_t acc0 = 0U;
    uint32_t acc1 = 0U;
    for (unsigned b = 0U; b < 256U; ++b) {
        uint32_t cnt0 = c0[b];
        uint32_t cnt1 = c1[b];
        if (cnt0 == (uint32_t)n) skip_lo = true;
        if (cnt1 == (uint32_t)n) skip_hi = true;
        c0[b] = acc0;
        c1[b] = acc1;
        acc0 += cnt0;
        acc1 += cnt1;
    }

    if (skip_lo && skip_hi) {
        if (out != in) memcpy(out, in, n * sizeof(uint64_t));
        return;
    }

    uint64_t* owned_tmp = NULL;
    uint64_t* scratch = tmp;
    bool needs_scratch = (!skip_lo && !skip_hi) || (out == in);
    if (needs_scratch && (!scratch || tmp_cap < n)) {
        owned_tmp = (uint64_t*)malloc(n * sizeof(uint64_t));
        if (!owned_tmp) return;
        scratch = owned_tmp;
    }

    if (skip_lo) {
        const uint64_t* src = in;
        if (out == in) {
            memcpy(scratch, in, n * sizeof(uint64_t));
            src = scratch;
        }
        for (size_t i = 0U; i < n; ++i) {
            uint64_t v = src[i];
            out[c1[(v >> 8U) & 0xFFU]++] = v;
        }
    } else if (skip_hi) {
        const uint64_t* src = in;
        if (out == in) {
            memcpy(scratch, in, n * sizeof(uint64_t));
            src = scratch;
        }
        for (size_t i = 0U; i < n; ++i) {
            uint64_t v = src[i];
            out[c0[v & 0xFFU]++] = v;
        }
    } else {
        for (size_t i = 0U; i < n; ++i) {
            uint64_t v = in[i];
            scratch[c0[v & 0xFFU]++] = v;
        }
        for (size_t i = 0U; i < n; ++i) {
            uint64_t v = scratch[i];
            out[c1[(v >> 8U) & 0xFFU]++] = v;
        }
    }

    if (owned_tmp) free(owned_tmp);
}

/*
 * Stable, L1-friendly 2-pass 8+8-bit LSD radix sort on the low 16-bit key.
 * Single fused histogram pass over `in`, skipping either pass if its byte is
 * constant across all elements. Uses caller-provided `tmp` (capacity >= n) to
 * avoid hot-path malloc. Safe when out == in.
 */
static inline void radix_sort64_16(const uint64_t* in, size_t n, uint64_t* out, uint64_t* tmp, size_t tmp_cap) {
    if (n <= 1U) {
        if (n == 1U && out != in) out[0] = in[0];
        return;
    }

    uint32_t c0[256];
    uint32_t c1[256];
    memset(c0, 0, sizeof(c0));
    memset(c1, 0, sizeof(c1));

    size_t i = 0U;
    for (; i + 4U <= n; i += 4U) {
        uint64_t v0 = in[i + 0U];
        uint64_t v1 = in[i + 1U];
        uint64_t v2 = in[i + 2U];
        uint64_t v3 = in[i + 3U];
        c0[v0 & 0xFFU]++;
        c1[(v0 >> 8U) & 0xFFU]++;
        c0[v1 & 0xFFU]++;
        c1[(v1 >> 8U) & 0xFFU]++;
        c0[v2 & 0xFFU]++;
        c1[(v2 >> 8U) & 0xFFU]++;
        c0[v3 & 0xFFU]++;
        c1[(v3 >> 8U) & 0xFFU]++;
    }
    for (; i < n; ++i) {
        uint64_t v = in[i];
        c0[v & 0xFFU]++;
        c1[(v >> 8U) & 0xFFU]++;
    }

    radix_sort64_16_from_hist(in, n, out, tmp, tmp_cap, c0, c1);
}

#endif /* IHSNPEAKS_CSORT_H */
