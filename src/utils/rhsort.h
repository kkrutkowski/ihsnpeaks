#ifndef IHSNPEAKS_RHSORT_H
#define IHSNPEAKS_RHSORT_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "csort.h"

#ifndef RHSORT_LIKELY
#    define RHSORT_LIKELY(x) __builtin_expect(!!(x), 1)
#endif
#ifndef RHSORT_UNLIKELY
#    define RHSORT_UNLIKELY(x) __builtin_expect(!!(x), 0)
#endif

#define RHSORT_BLOCK 16U
#define RHSORT_SENTINEL UINT64_MAX

/* Merge pre-sorted slices a[0..l-1] and a[l..n-1] ordered by low 16-bit key. */
static inline void rhsort64_merge(uint64_t* a, size_t l, size_t n, uint64_t* aux) {
    if (extract_key_16(a[l - 1U]) <= extract_key_16(a[l])) return;
    if (extract_key_16(a[n - 1U]) < extract_key_16(a[0]) && l + l == n) {
        uint64_t* b = a + l;
        for (size_t i = 0U; i < l; ++i) {
            uint64_t t = a[i];
            a[i] = b[i];
            b[i] = t;
        }
        return;
    }
    memcpy(aux, a, l * sizeof(uint64_t));
    for (size_t ai = 0U, bi = l, i = 0U; i < bi; ++i) {
        if (bi >= n || extract_key_16(aux[ai]) <= extract_key_16(a[bi])) {
            a[i] = aux[ai++];
        } else {
            a[i] = a[bi++];
        }
    }
}

static inline void rhsort64_mergefrom(uint64_t* x, size_t n, size_t block, uint64_t* aux) {
    for (size_t w = block; w < n; w *= 2U) {
        for (size_t i = 0U, ww = 2U * w; i + w < n; i += ww) {
            size_t len = (n - i < ww) ? (n - i) : ww;
            rhsort64_merge(x + i, w, len, aux);
        }
    }
}

/*
 * Modified Robin Hood sort for 64-bit kvpair records keyed by their full low
 * 16-bit phase key (0..65535).
 *
 * Key adaptations from reference rhsort32:
 *  - Operates on 64-bit records carrying 48-bit payloads (float val + bf16 weight,
 *    or uint32_t index), comparing exclusively on extract_key_16(e).
 *  - Uses UINT64_MAX as the empty-slot sentinel (impossible for finite kvpair
 *    data), so all elements with key == max_k retain their distinct payloads.
 *  - Reuses caller-supplied per-thread scratch `aux` (capacity >= min(5*n, 65536)+64
 *    and >= n) with zero hot-path malloc/free.
 *  - Delegates dense inputs (range/4 < n, i.e., n > 16384 for full 16-bit range)
 *    or inputs containing literal UINT64_MAX to the L1-friendly 2-pass 8+8-bit
 *    LSD radix sort.
 */
static inline void rhsort64_16(const uint64_t* in, size_t n, uint64_t* out, uint64_t* aux, size_t aux_cap) {
    if (n <= 1U) {
        if (n == 1U && out != in) out[0] = in[0];
        return;
    }

    /* Empirically under 32T SMT, 2-pass 8+8-bit LSD radix beats Robin Hood
     * probing by 1.37-1.76x for N >= 256 (while rhsort wins at tiny N <= 128).
     * Dispatch straight to radix_sort64_16 above 128 elements, skipping the
     * min/max scan entirely. */
    if (RHSORT_UNLIKELY(n > 128U)) {
        radix_sort64_16(in, n, out, aux, aux_cap);
        return;
    }

    uint16_t min_k = extract_key_16(in[0]);
    uint16_t max_k = min_k;
    bool has_sentinel = (in[0] == RHSORT_SENTINEL);
    for (size_t i = 1U; i < n; ++i) {
        uint64_t e = in[i];
        uint16_t k = extract_key_16(e);
        if (k < min_k) min_k = k;
        if (k > max_k) max_k = k;
        if (RHSORT_UNLIKELY(e == RHSORT_SENTINEL)) has_sentinel = true;
    }

    size_t range = (size_t)(max_k - min_k) + 1U;
    if (range == 1U) {
        if (out != in) memcpy(out, in, n * sizeof(uint64_t));
        return;
    }

    /* Dense regime or literal sentinel present: 2-pass 8+8-bit LSD radix sort. */
    if (RHSORT_UNLIKELY(has_sentinel || (range / 4U) < n)) {
        radix_sort64_16(in, n, out, aux, aux_cap);
        return;
    }

    /* Contract key span so hash table stays O(n) and cache-resident. */
    unsigned sh = 0U;
    size_t span = range;
    while (span > 5U * n) {
        sh++;
        span >>= 1U;
    }
    /* Exact upper bound on POS(max_k) + 1 so POS(e) is always strictly < r. */
    size_t r = ((size_t)(max_k - min_k) >> sh) + 1U;
    size_t threshold = 2U * RHSORT_BLOCK;
    size_t sz = r + threshold + 2U;
    size_t need = (sz > n) ? sz : n;

    uint64_t* owned_aux = NULL;
    uint64_t* buf = aux;
    if (!buf || aux_cap < need) {
        owned_aux = (uint64_t*)malloc(need * sizeof(uint64_t));
        if (!owned_aux) {
            radix_sort64_16(in, n, out, aux, aux_cap);
            return;
        }
        buf = owned_aux;
    }

    for (size_t i = 0U; i < sz; ++i) {
        buf[i] = RHSORT_SENTINEL;
    }

    uint64_t* xb = out;

    for (size_t i = 0U; i < n; ++i) {
        uint64_t e = in[i];
        uint16_t ek = extract_key_16(e);
        size_t j = (size_t)(ek - min_k) >> sh;
        uint64_t h = buf[j];

        if (RHSORT_LIKELY(h == RHSORT_SENTINEL)) {
            buf[j] = e;
            continue;
        }

        size_t j0 = j;
        size_t f = j;
        do {
            uint64_t next = buf[++f];
            size_t c = (size_t)(ek >= extract_key_16(h));
            j += c;
            buf[f - c] = h;
            h = next;
        } while (h != RHSORT_SENTINEL);
        buf[j] = e;
        f += 1U;

        if (RHSORT_UNLIKELY(f - j0 >= threshold)) {
            threshold = RHSORT_BLOCK;
            while (j0 > 0U && buf[j0 - 1U] != RHSORT_SENTINEL) j0--;
            uint64_t* hj = buf + j0;
            uint64_t* hf = buf + f;
            while (hj <= hf - RHSORT_BLOCK) {
                for (size_t b = 0U; b < RHSORT_BLOCK; ++b) {
                    xb[b] = hj[b];
                    hj[b] = RHSORT_SENTINEL;
                }
                hj += RHSORT_BLOCK;
                xb += RHSORT_BLOCK;
            }
            size_t pr = j0;
            while (hj < hf) {
                uint64_t rem = *hj;
                *hj++ = RHSORT_SENTINEL;
                size_t pp = (size_t)(extract_key_16(rem) - min_k) >> sh;
                if (pp > pr) pr = pp;
                buf[pr++] = rem;
            }
        }
    }

    /* Trim trailing sentinels so compaction never writes past out[n - 1]. */
    while (sz > 0U && buf[sz - 1U] == RHSORT_SENTINEL) sz--;

    uint64_t* xt = xb;
    size_t i = 0U;
    for (; i + 8U <= sz; i += 8U) {
        uint64_t v0 = buf[i + 0U];
        *xt = v0;
        xt += (v0 != RHSORT_SENTINEL);
        uint64_t v1 = buf[i + 1U];
        *xt = v1;
        xt += (v1 != RHSORT_SENTINEL);
        uint64_t v2 = buf[i + 2U];
        *xt = v2;
        xt += (v2 != RHSORT_SENTINEL);
        uint64_t v3 = buf[i + 3U];
        *xt = v3;
        xt += (v3 != RHSORT_SENTINEL);
        uint64_t v4 = buf[i + 4U];
        *xt = v4;
        xt += (v4 != RHSORT_SENTINEL);
        uint64_t v5 = buf[i + 5U];
        *xt = v5;
        xt += (v5 != RHSORT_SENTINEL);
        uint64_t v6 = buf[i + 6U];
        *xt = v6;
        xt += (v6 != RHSORT_SENTINEL);
        uint64_t v7 = buf[i + 7U];
        *xt = v7;
        xt += (v7 != RHSORT_SENTINEL);
    }
    for (; i < sz; ++i) {
        uint64_t v = buf[i];
        *xt = v;
        xt += (v != RHSORT_SENTINEL);
    }

    size_t stolen = (size_t)(xb - out);
    if (stolen > 0U) {
        rhsort64_mergefrom(out, stolen, RHSORT_BLOCK, buf);
        if (stolen < n) {
            rhsort64_merge(out, stolen, n, buf);
        }
    }

    if (owned_aux) free(owned_aux);
}

#endif /* IHSNPEAKS_RHSORT_H */
