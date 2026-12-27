#ifndef IHSNPEAKS_CONV_SCALING_GENERIC_H
#define IHSNPEAKS_CONV_SCALING_GENERIC_H

/*
 * Fallback & cross-compile double-precision convolution / BLS strategy presets
 * per microarchitecture tier (buckets: <=128, <=512, <=2048, <=8192, <=32768, >32768).
 * Calibrated empirically across ISA levels via tests/verify_conv.sh.
 *
 * Strategy IDs:
 *   GB / BLS-single:
 *     0 = CONV_STRAT_SCALAR   (branch-free halo-padded scalar sliding window)
 *     1 = CONV_STRAT_PREFIX   (vectorized f64 inclusive prefix sum + SIMD diff)
 *     2 = CONV_STRAT_INTRAREG (direct intra-register f64 Hillis-Steele SIMD scan)
 *     3 = CONV_STRAT_CHUNKED  (V-chunk parallel recurrence with VxV f64 transpose)
 *   BLS-multi (K >= 2 & dense bls[a,b,0]):
 *     0 = BLS_MULTI_PREFIX_FLAT  (single f64 prefix sum + flat SIMD diff/abs/max)
 *     1 = BLS_MULTI_PREFIX_TILED (single f64 prefix sum + L1-tiled 4-width SIMD scan)
 *   kvpair -> double unpack (packed value):
 *     0 = KV_UNPACK_VAL_SCALAR  (4x unrolled scalar)
 *     1 = KV_UNPACK_VAL_SHUFFLE (contiguous float-domain shuffle/permute + vcvtps2pd)
 *     2 = KV_UNPACK_VAL_GATHER  (strided-2 vgatherdps + vcvtps2pd on AVX2/AVX-512)
 *   kvpair -> double unpack (indexed gather):
 *     0 = KV_UNPACK_IDX_SCALAR  (4x unrolled scalar indexed loads; safe default)
 *     1 = KV_UNPACK_IDX_GATHER  (AVX2/AVX-512 vgatherdps + vcvtps2pd; opted in by --generate)
 */

#if defined(__AVX512F__) || (defined(__ARM_FEATURE_SVE_BITS) && __ARM_FEATURE_SVE_BITS >= 512)
/* 512-bit SIMD (x86-64-v4 / ARM64 SVE-512): DVEC_LEN = 8 */
#    ifndef CONV_GB_STRAT_B0
#        define CONV_GB_STRAT_B0 2
#        define CONV_GB_STRAT_B1 2
#        define CONV_GB_STRAT_B2 2
#        define CONV_GB_STRAT_B3 2
#        define CONV_GB_STRAT_B4 2
#        define CONV_GB_STRAT_B5 2
#    endif
#    ifndef CONV_BLS_SINGLE_STRAT_B0
#        define CONV_BLS_SINGLE_STRAT_B0 1
#        define CONV_BLS_SINGLE_STRAT_B1 1
#        define CONV_BLS_SINGLE_STRAT_B2 1
#        define CONV_BLS_SINGLE_STRAT_B3 1
#        define CONV_BLS_SINGLE_STRAT_B4 1
#        define CONV_BLS_SINGLE_STRAT_B5 1
#    endif
/* 512-bit SIMD (x86-64-v4 / ARM64 SVE-512): DVEC_LEN = 8 */
#    ifndef CONV_BLS_MULTI_STRAT_B0
#        define CONV_BLS_MULTI_STRAT_B0 0
#        define CONV_BLS_MULTI_STRAT_B1 0
#        define CONV_BLS_MULTI_STRAT_B2 1
#        define CONV_BLS_MULTI_STRAT_B3 1
#        define CONV_BLS_MULTI_STRAT_B4 1
#        define CONV_BLS_MULTI_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_VAL_STRAT_B0
#        define CONV_UNPACK_VAL_STRAT_B0 1
#        define CONV_UNPACK_VAL_STRAT_B1 1
#        define CONV_UNPACK_VAL_STRAT_B2 1
#        define CONV_UNPACK_VAL_STRAT_B3 1
#        define CONV_UNPACK_VAL_STRAT_B4 1
#        define CONV_UNPACK_VAL_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_IDX_STRAT_B0
#        define CONV_UNPACK_IDX_STRAT_B0 0
#        define CONV_UNPACK_IDX_STRAT_B1 0
#        define CONV_UNPACK_IDX_STRAT_B2 0
#        define CONV_UNPACK_IDX_STRAT_B3 0
#        define CONV_UNPACK_IDX_STRAT_B4 0
#        define CONV_UNPACK_IDX_STRAT_B5 0
#    endif
#elif defined(__AVX2__) || (defined(__ARM_FEATURE_SVE_BITS) && __ARM_FEATURE_SVE_BITS >= 256)
/* 256-bit SIMD + FMA/AVX2 (x86-64-v3 / ARM64 SVE-256): DVEC_LEN = 4 */
#    ifndef CONV_GB_STRAT_B0
#        define CONV_GB_STRAT_B0 2
#        define CONV_GB_STRAT_B1 3
#        define CONV_GB_STRAT_B2 3
#        define CONV_GB_STRAT_B3 3
#        define CONV_GB_STRAT_B4 3
#        define CONV_GB_STRAT_B5 3
#    endif
#    ifndef CONV_BLS_SINGLE_STRAT_B0
#        define CONV_BLS_SINGLE_STRAT_B0 1
#        define CONV_BLS_SINGLE_STRAT_B1 1
#        define CONV_BLS_SINGLE_STRAT_B2 1
#        define CONV_BLS_SINGLE_STRAT_B3 1
#        define CONV_BLS_SINGLE_STRAT_B4 1
#        define CONV_BLS_SINGLE_STRAT_B5 1
#    endif
#    ifndef CONV_BLS_MULTI_STRAT_B0
#        define CONV_BLS_MULTI_STRAT_B0 0
#        define CONV_BLS_MULTI_STRAT_B1 0
#        define CONV_BLS_MULTI_STRAT_B2 1
#        define CONV_BLS_MULTI_STRAT_B3 1
#        define CONV_BLS_MULTI_STRAT_B4 1
#        define CONV_BLS_MULTI_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_VAL_STRAT_B0
#        define CONV_UNPACK_VAL_STRAT_B0 1
#        define CONV_UNPACK_VAL_STRAT_B1 1
#        define CONV_UNPACK_VAL_STRAT_B2 1
#        define CONV_UNPACK_VAL_STRAT_B3 1
#        define CONV_UNPACK_VAL_STRAT_B4 1
#        define CONV_UNPACK_VAL_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_IDX_STRAT_B0
#        define CONV_UNPACK_IDX_STRAT_B0 0
#        define CONV_UNPACK_IDX_STRAT_B1 0
#        define CONV_UNPACK_IDX_STRAT_B2 0
#        define CONV_UNPACK_IDX_STRAT_B3 0
#        define CONV_UNPACK_IDX_STRAT_B4 0
#        define CONV_UNPACK_IDX_STRAT_B5 0
#    endif
#elif defined(__AVX__)
/* 256-bit AVX without AVX2 (x86-64-v2+avx): DVEC_LEN = 4 */
#    ifndef CONV_GB_STRAT_B0
#        define CONV_GB_STRAT_B0 2
#        define CONV_GB_STRAT_B1 3
#        define CONV_GB_STRAT_B2 3
#        define CONV_GB_STRAT_B3 3
#        define CONV_GB_STRAT_B4 3
#        define CONV_GB_STRAT_B5 3
#    endif
#    ifndef CONV_BLS_SINGLE_STRAT_B0
#        define CONV_BLS_SINGLE_STRAT_B0 1
#        define CONV_BLS_SINGLE_STRAT_B1 1
#        define CONV_BLS_SINGLE_STRAT_B2 1
#        define CONV_BLS_SINGLE_STRAT_B3 1
#        define CONV_BLS_SINGLE_STRAT_B4 1
#        define CONV_BLS_SINGLE_STRAT_B5 1
#    endif
#    ifndef CONV_BLS_MULTI_STRAT_B0
#        define CONV_BLS_MULTI_STRAT_B0 0
#        define CONV_BLS_MULTI_STRAT_B1 0
#        define CONV_BLS_MULTI_STRAT_B2 0
#        define CONV_BLS_MULTI_STRAT_B3 0
#        define CONV_BLS_MULTI_STRAT_B4 1
#        define CONV_BLS_MULTI_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_VAL_STRAT_B0
#        define CONV_UNPACK_VAL_STRAT_B0 1
#        define CONV_UNPACK_VAL_STRAT_B1 1
#        define CONV_UNPACK_VAL_STRAT_B2 1
#        define CONV_UNPACK_VAL_STRAT_B3 1
#        define CONV_UNPACK_VAL_STRAT_B4 1
#        define CONV_UNPACK_VAL_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_IDX_STRAT_B0
#        define CONV_UNPACK_IDX_STRAT_B0 0
#        define CONV_UNPACK_IDX_STRAT_B1 0
#        define CONV_UNPACK_IDX_STRAT_B2 0
#        define CONV_UNPACK_IDX_STRAT_B3 0
#        define CONV_UNPACK_IDX_STRAT_B4 0
#        define CONV_UNPACK_IDX_STRAT_B5 0
#    endif
#elif defined(__SSE4_2__) || defined(__aarch64__)
/* 128-bit SSE4.2 / ARMv8 NEON: DVEC_LEN = 2 */
#    ifndef CONV_GB_STRAT_B0
#        define CONV_GB_STRAT_B0 2
#        define CONV_GB_STRAT_B1 3
#        define CONV_GB_STRAT_B2 3
#        define CONV_GB_STRAT_B3 2
#        define CONV_GB_STRAT_B4 2
#        define CONV_GB_STRAT_B5 2
#    endif
#    ifndef CONV_BLS_SINGLE_STRAT_B0
#        define CONV_BLS_SINGLE_STRAT_B0 3
#        define CONV_BLS_SINGLE_STRAT_B1 3
#        define CONV_BLS_SINGLE_STRAT_B2 3
#        define CONV_BLS_SINGLE_STRAT_B3 3
#        define CONV_BLS_SINGLE_STRAT_B4 3
#        define CONV_BLS_SINGLE_STRAT_B5 3
#    endif
#    ifndef CONV_BLS_MULTI_STRAT_B0
#        define CONV_BLS_MULTI_STRAT_B0 0
#        define CONV_BLS_MULTI_STRAT_B1 0
#        define CONV_BLS_MULTI_STRAT_B2 1
#        define CONV_BLS_MULTI_STRAT_B3 1
#        define CONV_BLS_MULTI_STRAT_B4 1
#        define CONV_BLS_MULTI_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_VAL_STRAT_B0
#        define CONV_UNPACK_VAL_STRAT_B0 1
#        define CONV_UNPACK_VAL_STRAT_B1 1
#        define CONV_UNPACK_VAL_STRAT_B2 1
#        define CONV_UNPACK_VAL_STRAT_B3 1
#        define CONV_UNPACK_VAL_STRAT_B4 1
#        define CONV_UNPACK_VAL_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_IDX_STRAT_B0
#        define CONV_UNPACK_IDX_STRAT_B0 0
#        define CONV_UNPACK_IDX_STRAT_B1 0
#        define CONV_UNPACK_IDX_STRAT_B2 0
#        define CONV_UNPACK_IDX_STRAT_B3 0
#        define CONV_UNPACK_IDX_STRAT_B4 0
#        define CONV_UNPACK_IDX_STRAT_B5 0
#    endif
#else
/* 128-bit baseline (x86-64 SSE2): DVEC_LEN = 2 */
#    ifndef CONV_GB_STRAT_B0
#        define CONV_GB_STRAT_B0 2
#        define CONV_GB_STRAT_B1 3
#        define CONV_GB_STRAT_B2 2
#        define CONV_GB_STRAT_B3 2
#        define CONV_GB_STRAT_B4 2
#        define CONV_GB_STRAT_B5 2
#    endif
#    ifndef CONV_BLS_SINGLE_STRAT_B0
#        define CONV_BLS_SINGLE_STRAT_B0 3
#        define CONV_BLS_SINGLE_STRAT_B1 3
#        define CONV_BLS_SINGLE_STRAT_B2 3
#        define CONV_BLS_SINGLE_STRAT_B3 3
#        define CONV_BLS_SINGLE_STRAT_B4 3
#        define CONV_BLS_SINGLE_STRAT_B5 3
#    endif
#    ifndef CONV_BLS_MULTI_STRAT_B0
#        define CONV_BLS_MULTI_STRAT_B0 0
#        define CONV_BLS_MULTI_STRAT_B1 0
#        define CONV_BLS_MULTI_STRAT_B2 0
#        define CONV_BLS_MULTI_STRAT_B3 0
#        define CONV_BLS_MULTI_STRAT_B4 1
#        define CONV_BLS_MULTI_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_VAL_STRAT_B0
#        define CONV_UNPACK_VAL_STRAT_B0 1
#        define CONV_UNPACK_VAL_STRAT_B1 1
#        define CONV_UNPACK_VAL_STRAT_B2 1
#        define CONV_UNPACK_VAL_STRAT_B3 1
#        define CONV_UNPACK_VAL_STRAT_B4 1
#        define CONV_UNPACK_VAL_STRAT_B5 1
#    endif
#    ifndef CONV_UNPACK_IDX_STRAT_B0
#        define CONV_UNPACK_IDX_STRAT_B0 0
#        define CONV_UNPACK_IDX_STRAT_B1 0
#        define CONV_UNPACK_IDX_STRAT_B2 0
#        define CONV_UNPACK_IDX_STRAT_B3 0
#        define CONV_UNPACK_IDX_STRAT_B4 0
#        define CONV_UNPACK_IDX_STRAT_B5 0
#    endif
#endif

#endif /* IHSNPEAKS_CONV_SCALING_GENERIC_H */
