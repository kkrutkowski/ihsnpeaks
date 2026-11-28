/*
 * Fallback & cross-compile NuFFT plan-optimizer scaling presets across all
 * supported target architectures. Calibrated on native host ISA subgroups via
 * interleaved median benchmarks (scaling.c) mapped by vector width & FMA/gather:
 *   - 512-bit SIMD (AVX-512F / SVE-512) -> x86-64-v4
 *   - 256-bit SIMD + FMA/AVX2 (AVX2 / SVE-256) -> x86-64-v3
 *   - 256-bit SIMD w/o AVX2 (AVX) -> x86-64-v2+avx
 *   - 128-bit SIMD w/ SSE4.2 / FMA-NEON (SSE4.2 / ARMv8+ NEON) -> x86-64-v2
 *   - 128-bit baseline (x86-64 SSE2) -> x86-64
 */
#if defined(__AVX512F__) || (defined(__ARM_FEATURE_SVE_BITS) && __ARM_FEATURE_SVE_BITS >= 512)
/* x86-64-v4 (and ARM64 SVE-512 proxy) */
#    define F_ALPHA 0.116725448
#    define F_B_ALPHA 0.116725448
#    define F_B_FFT_RATIO 1.0
#    define F_B_FFT_FUSE 1
#    define F_PSWF21_B_PPOLY_BETA 1.531424157
#    define F_PSWF21_B_PPOLY_PRE 0.0907713806
#    define F_PSWF21_GAMMA 1.243345785
#    define F_PSWF43_B_PPOLY_BETA 2.308499953
#    define F_PSWF43_B_PPOLY_PRE 0.1361934777
#    define F_PSWF43_GAMMA 2.471860369
#    define F_BITREV_COBRAVO 1
#elif defined(__AVX2__) || (defined(__ARM_FEATURE_SVE_BITS) && __ARM_FEATURE_SVE_BITS >= 256)
/* x86-64-v3 (and ARM64 SVE-256 proxy) */
#    define F_ALPHA 0.1348799055
#    define F_B_ALPHA 0.1348799055
#    define F_B_FFT_RATIO 1.0
#    define F_B_FFT_FUSE 1
#    define F_PSWF21_B_PPOLY_BETA 3.29689616
#    define F_PSWF21_B_PPOLY_PRE 0.2333330391
#    define F_PSWF21_GAMMA 5.868012118
#    define F_PSWF43_B_PPOLY_BETA 4.966113346
#    define F_PSWF43_B_PPOLY_PRE 0.3517730245
#    define F_PSWF43_GAMMA 20.44025817
#    define F_BITREV_COBRAVO 1
#elif defined(__AVX__)
/* x86-64-v2+avx */
#    define F_ALPHA 0.1356296197
#    define F_B_ALPHA 0.1356296197
#    define F_B_FFT_RATIO 1.0
#    define F_B_FFT_FUSE 1
#    define F_PSWF21_B_PPOLY_BETA 4.444707943
#    define F_PSWF21_B_PPOLY_PRE 0.2118478188
#    define F_PSWF21_GAMMA 5.472108549
#    define F_PSWF43_B_PPOLY_BETA 6.630856253
#    define F_PSWF43_B_PPOLY_PRE 0.3185388139
#    define F_PSWF43_GAMMA 19.55465311
#    define F_BITREV_COBRAVO 1
#elif defined(__SSE4_2__) || defined(__aarch64__)
/* x86-64-v2 (and ARM64 128-bit NEON proxy) */
#    define F_ALPHA 0.1329873517
#    define F_B_ALPHA 0.1329873517
#    define F_B_FFT_RATIO 1.0
#    define F_B_FFT_FUSE 1
#    define F_PSWF21_B_PPOLY_BETA 2.221366851
#    define F_PSWF21_B_PPOLY_PRE 0.2122770074
#    define F_PSWF21_GAMMA 6.253971822
#    define F_PSWF43_B_PPOLY_BETA 3.319790066
#    define F_PSWF43_B_PPOLY_PRE 0.3184117452
#    define F_PSWF43_GAMMA 20.36408754
#    define F_BITREV_COBRAVO 1
#else
/* x86-64 baseline (SSE2) */
#    define F_ALPHA 0.1228838678
#    define F_B_ALPHA 0.1228838678
#    define F_B_FFT_RATIO 1.0
#    define F_B_FFT_FUSE 1
#    define F_PSWF21_B_PPOLY_BETA 2.886580476
#    define F_PSWF21_B_PPOLY_PRE 0.3314169093
#    define F_PSWF21_GAMMA 8.780722836
#    define F_PSWF43_B_PPOLY_BETA 4.327168671
#    define F_PSWF43_B_PPOLY_PRE 0.4973675887
#    define F_PSWF43_GAMMA 34.98865333
#    define F_BITREV_COBRAVO 1
#endif
