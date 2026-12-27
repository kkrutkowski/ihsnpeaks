#ifndef _GNU_SOURCE
#    define _GNU_SOURCE
#endif
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "utils/common.h"
#include "utils/sort.h"

static uint64_t g_rng = 0x9E3779B97F4A7C15ULL;

static uint64_t next_u64(void) {
    uint64_t x = g_rng;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    g_rng = x;
    return x * 0x2545F4914F6CDD1DULL;
}

static int cmp_key16(const void* a, const void* b) {
    uint16_t ka = extract_key_16(*(const uint64_t*)a);
    uint16_t kb = extract_key_16(*(const uint64_t*)b);
    return (int)ka - (int)kb;
}

static int cmp_u64(const void* a, const void* b) {
    uint64_t va = *(const uint64_t*)a;
    uint64_t vb = *(const uint64_t*)b;
    return (va > vb) - (va < vb);
}

static int g_failures = 0;

static void check(bool cond, const char* msg) {
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        g_failures++;
    }
}

static void verify_sorted_and_multiset(const uint64_t* orig, const uint64_t* sorted, size_t n, uint16_t key_mask, bool check_stable, const char* label) {
    for (size_t i = 1; i < n; ++i) {
        uint16_t prev_k = (uint16_t)(sorted[i - 1] & key_mask);
        uint16_t cur_k = (uint16_t)(sorted[i] & key_mask);
        if (prev_k > cur_k) {
            fprintf(stderr, "FAIL [%s]: out of order at %zu: %u > %u\n", label, i, prev_k, cur_k);
            g_failures++;
            return;
        }
        if (check_stable && prev_k == cur_k) {
            uint32_t prev_idx = phase_unpack_index(sorted[i - 1]);
            uint32_t cur_idx = phase_unpack_index(sorted[i]);
            if (prev_idx > cur_idx) {
                fprintf(stderr, "FAIL [%s]: instability at %zu (key=%u): idx %u > %u\n", label, i, cur_k, prev_idx, cur_idx);
                g_failures++;
                return;
            }
        }
    }

    uint64_t* a = (uint64_t*)malloc((n ? n : 1) * sizeof(uint64_t));
    uint64_t* b = (uint64_t*)malloc((n ? n : 1) * sizeof(uint64_t));
    if (!a || !b) {
        free(a);
        free(b);
        g_failures++;
        return;
    }
    memcpy(a, orig, n * sizeof(uint64_t));
    memcpy(b, sorted, n * sizeof(uint64_t));
    qsort(a, n, sizeof(uint64_t), cmp_u64);
    qsort(b, n, sizeof(uint64_t), cmp_u64);
    if (memcmp(a, b, n * sizeof(uint64_t)) != 0) {
        fprintf(stderr, "FAIL [%s]: payload multiset mismatch (n=%zu)\n", label, n);
        g_failures++;
    }
    free(a);
    free(b);
}

typedef enum {
    DIST_UNIFORM = 0,
    DIST_CLUSTERED,
    DIST_ALL_EQUAL,
    DIST_SORTED,
    DIST_REVERSED,
    DIST_MAX_KEY_HEAVY,
    DIST_BIMODAL,
    DIST_LITERAL_SENTINEL,
    DIST_COUNT
} dist_kind_t;

static void fill_dist(uint64_t* arr, size_t n, uint16_t mask, dist_kind_t dist) {
    for (size_t i = 0; i < n; ++i) {
        uint16_t k = 0;
        switch (dist) {
            case DIST_UNIFORM:
                k = (uint16_t)(next_u64() & mask);
                break;
            case DIST_CLUSTERED:
                /* Heavy collision spikes that force rhsort block-stealing + multi-way merges */
                k = (uint16_t)((((next_u64() % 7U) * 8191U) + (next_u64() & 15U)) & mask);
                break;
            case DIST_ALL_EQUAL:
                k = (uint16_t)(0x1234U & mask);
                break;
            case DIST_SORTED:
                k = (uint16_t)(((i * (size_t)mask) / (n > 1 ? n - 1 : 1)) & mask);
                break;
            case DIST_REVERSED:
                k = (uint16_t)((((n - 1 - i) * (size_t)mask) / (n > 1 ? n - 1 : 1)) & mask);
                break;
            case DIST_MAX_KEY_HEAVY:
                k = ((i % 3U) == 0U) ? mask : (((i % 3U) == 1U) ? 0U : (uint16_t)(next_u64() & mask));
                break;
            case DIST_BIMODAL:
                k = (i & 1U) ? (uint16_t)(mask - (next_u64() & 7U)) : (uint16_t)(next_u64() & 7U);
                break;
            case DIST_LITERAL_SENTINEL:
                k = (uint16_t)(next_u64() & mask);
                break;
            default:
                break;
        }
        arr[i] = phase_pack_index(k, (uint32_t)i);
        if (dist == DIST_LITERAL_SENTINEL && (i == 0 || i == n / 2 || i + 1 == n)) {
            arr[i] = UINT64_MAX;
        }
    }
}

static void test_all_sorts(void) {
    const size_t sizes[] = {0, 1, 2, 3, 15, 16, 17, 31, 32, 33, 64, 256, 1024, 4096, 16383, 16384, 16385, 32768, 70000};
    const size_t nsizes = sizeof(sizes) / sizeof(sizes[0]);
    const unsigned bit_modes[] = {6, 7, 8, 9, 10};

    for (size_t si = 0; si < nsizes; ++si) {
        size_t n = sizes[si];
        size_t alloc_n = n > 0 ? n : 1;
        uint64_t* orig = (uint64_t*)malloc(alloc_n * sizeof(uint64_t));
        uint64_t* out = (uint64_t*)malloc(alloc_n * sizeof(uint64_t));
        size_t rh_cap = rhsort_scratch_capacity(n);
        uint64_t* rh_aux = (uint64_t*)malloc(rh_cap * sizeof(uint64_t));
        check(orig && out && rh_aux, "allocation");

        /* Test csort 6..10 bits across distributions */
        for (size_t bi = 0; bi < 5; ++bi) {
            unsigned bits = bit_modes[bi];
            uint16_t mask = (uint16_t)((1U << bits) - 1U);
            for (int d = 0; d < DIST_LITERAL_SENTINEL; ++d) {
                if (n > 4096 && d != DIST_UNIFORM && d != DIST_CLUSTERED) continue;
                fill_dist(orig, n, mask, (dist_kind_t)d);
                csort64_bits(orig, n, out, bits);
                char label[96];
                snprintf(label, sizeof(label), "csort-%u n=%zu dist=%d", bits, n, d);
                verify_sorted_and_multiset(orig, out, n, mask, true, label);
            }
        }

        /* Test radix_sort64_16 and rhsort64_16 across all distributions (including literal UINT64_MAX) */
        for (int d = 0; d < DIST_COUNT; ++d) {
            if (n > 16385 && d != DIST_UNIFORM && d != DIST_CLUSTERED && d != DIST_MAX_KEY_HEAVY && d != DIST_LITERAL_SENTINEL) continue;
            fill_dist(orig, n, 0xFFFFU, (dist_kind_t)d);

            radix_sort64_16(orig, n, out, rh_aux, rh_cap);
            char label[96];
            snprintf(label, sizeof(label), "radix16 n=%zu dist=%d", n, d);
            verify_sorted_and_multiset(orig, out, n, 0xFFFFU, d != DIST_LITERAL_SENTINEL, label);

            rhsort64_16(orig, n, out, rh_aux, rh_cap);
            snprintf(label, sizeof(label), "rhsort16(prealloc) n=%zu dist=%d", n, d);
            verify_sorted_and_multiset(orig, out, n, 0xFFFFU, false, label);

            if (n <= 4096) {
                /* Verify NULL-aux fallback path and in-place (in == out) safety */
                rhsort64_16(orig, n, out, NULL, 0);
                snprintf(label, sizeof(label), "rhsort16(nullaux) n=%zu dist=%d", n, d);
                verify_sorted_and_multiset(orig, out, n, 0xFFFFU, false, label);

                memcpy(out, orig, n * sizeof(uint64_t));
                rhsort64_16(out, n, out, rh_aux, rh_cap);
                snprintf(label, sizeof(label), "rhsort16(inplace) n=%zu dist=%d", n, d);
                verify_sorted_and_multiset(orig, out, n, 0xFFFFU, false, label);
            }
        }

        free(orig);
        free(out);
        free(rh_aux);
    }
}

static void test_auto_selection_rules(void) {
    /* GB default alpha=0.125, N=2000 -> r=34, L=69, sigma=sqrt((69^2-1)/3)/2000=0.01991, sigma/4=0.00498 -> 1/256=0.003906 <= 0.00498 < 1/128 -> 8-bit */
    int r_def = gb_convolution_radius(2000U, 0.125f);
    check(sort_resolve_gb(SORT_MODE_AUTO, 2000U, r_def) == SORT_MODE_CSORT_8, "GB alpha=0.125 N=2000 -> csort-8");

    /* Wide kernel alpha=0.5, N=2000 -> 6-bit (64 bins) */
    int r_wide = gb_convolution_radius(2000U, 0.5f);
    check(sort_resolve_gb(SORT_MODE_AUTO, 2000U, r_wide) == SORT_MODE_CSORT_6, "GB alpha=0.5 N=2000 -> csort-6");

    /* Narrow kernel alpha=0.02, N=4000 -> 16-bit rhsort */
    int r_narrow = gb_convolution_radius(4000U, 0.02f);
    check(sort_resolve_gb(SORT_MODE_AUTO, 4000U, r_narrow) == SORT_MODE_RHSORT_16, "GB alpha=0.02 N=4000 -> rhsort-16");

    /* BLS default min_rel=0.01, N=2000 -> W_min=20, sigma=0.01/sqrt(12)=0.002887, sigma/4=0.000722 < 1/1024 -> rhsort-16 */
    check(sort_resolve_bls(SORT_MODE_AUTO, 2000U, 20) == SORT_MODE_RHSORT_16, "BLS w=0.01 N=2000 -> rhsort-16");

    /* BLS min_rel=0.02, N=2000 -> W_min=40, sigma/4=0.001443 >= 1/1024 -> csort-10 */
    check(sort_resolve_bls(SORT_MODE_AUTO, 2000U, 40) == SORT_MODE_CSORT_10, "BLS w=0.02 N=2000 -> csort-10");

    /* BLS min_rel=0.05, N=2000 -> W_min=100, sigma/4=0.003608 >= 1/512, < 1/256 -> csort-9 */
    check(sort_resolve_bls(SORT_MODE_AUTO, 2000U, 100) == SORT_MODE_CSORT_9, "BLS w=0.05 N=2000 -> csort-9");

    /* Explicit override always respected */
    check(sort_resolve_gb(SORT_MODE_CSORT_7, 2000U, r_narrow) == SORT_MODE_CSORT_7, "explicit override respected for GB");
    check(sort_resolve_bls(SORT_MODE_CSORT_6, 2000U, 20) == SORT_MODE_CSORT_6, "explicit override respected for BLS");
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void benchmark_sorts(void) {
    const size_t ns[] = {64, 256, 1024, 4096, 16384, 65536};
    printf("\nSort throughput benchmark (ns/element, uniform keys):\n");
    printf("%8s  %9s  %9s  %9s  %9s  %9s  %9s\n", "N", "csort-6", "csort-8", "csort-10", "rhsort-16", "radix-16", "qsort");
    for (size_t ni = 0; ni < sizeof(ns) / sizeof(ns[0]); ++ni) {
        size_t n = ns[ni];
        int iters = (n <= 256) ? 2000 : ((n <= 4096) ? 400 : ((n <= 16384) ? 100 : 25));
        uint64_t* orig = (uint64_t*)aligned_alloc(64, ((n * sizeof(uint64_t)) + 63U) & ~63U);
        uint64_t* out = (uint64_t*)aligned_alloc(64, ((n * sizeof(uint64_t)) + 63U) & ~63U);
        size_t rh_cap = rhsort_scratch_capacity(n);
        uint64_t* aux = (uint64_t*)aligned_alloc(64, ((rh_cap * sizeof(uint64_t)) + 63U) & ~63U);
        fill_dist(orig, n, 0xFFFFU, DIST_UNIFORM);

        volatile uint64_t sink = 0;
        double t0, ns_c6, ns_c8, ns_c10, ns_rh, ns_rx, ns_qs;

        t0 = now_sec();
        for (int it = 0; it < iters; ++it) {
            csort64_bits(orig, n, out, 6);
            sink ^= out[it % n];
        }
        ns_c6 = (now_sec() - t0) * 1e9 / ((double)iters * (double)n);

        t0 = now_sec();
        for (int it = 0; it < iters; ++it) {
            csort64_bits(orig, n, out, 8);
            sink ^= out[it % n];
        }
        ns_c8 = (now_sec() - t0) * 1e9 / ((double)iters * (double)n);

        t0 = now_sec();
        for (int it = 0; it < iters; ++it) {
            csort64_bits(orig, n, out, 10);
            sink ^= out[it % n];
        }
        ns_c10 = (now_sec() - t0) * 1e9 / ((double)iters * (double)n);

        t0 = now_sec();
        for (int it = 0; it < iters; ++it) {
            rhsort64_16(orig, n, out, aux, rh_cap);
            sink ^= out[it % n];
        }
        ns_rh = (now_sec() - t0) * 1e9 / ((double)iters * (double)n);

        t0 = now_sec();
        for (int it = 0; it < iters; ++it) {
            radix_sort64_16(orig, n, out, aux, rh_cap);
            sink ^= out[it % n];
        }
        ns_rx = (now_sec() - t0) * 1e9 / ((double)iters * (double)n);

        int qs_iters = iters > 10 ? iters / 4 : 1;
        t0 = now_sec();
        for (int it = 0; it < qs_iters; ++it) {
            memcpy(out, orig, n * sizeof(uint64_t));
            qsort(out, n, sizeof(uint64_t), cmp_key16);
            sink ^= out[it % n];
        }
        ns_qs = (now_sec() - t0) * 1e9 / ((double)qs_iters * (double)n);

        (void)sink;
        printf("%8zu  %9.2f  %9.2f  %9.2f  %9.2f  %9.2f  %9.2f\n", n, ns_c6, ns_c8, ns_c10, ns_rh, ns_rx, ns_qs);
        free(orig);
        free(out);
        free(aux);
    }
}

int main(void) {
    test_all_sorts();
    test_auto_selection_rules();
    benchmark_sorts();
    if (g_failures > 0) {
        fprintf(stderr, "sort_test: %d FAILURES\n", g_failures);
        return 1;
    }
    printf("sort_test: PASS\n");
    return 0;
}
