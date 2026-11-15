/*
 * xxhash-lite.h - XXH3_64bits() only
 *
 * A cut-down copy of xxHash 0.8.1 (external/xxHash-dev/xxhash.h) that keeps the one function lcg calls:
 *
 *     uint64_t XXH3_64bits(const void *input, size_t len);
 *
 * It returns the same value as XXH3_64bits() in xxHash for every input.
 *
 * Kept:    the unseeded 64-bit XXH3 hash with the default secret, and for inputs longer than 240 bytes the
 *          NEON (arm64), SSE2 and AVX2 (x86-64) loops. xxHash has no SSE4 code path: a build with SSE4.1 or
 *          SSE4.2 but without AVX2 uses the SSE2 loop here, as it does in xxHash.
 * Removed: XXH32, XXH64, the 128-bit XXH3, seeds, custom secrets, the streaming API, the scalar, AVX-512, VSX
 *          and 32-bit ARM loops, runtime dispatch, big-endian support, 32-bit targets and MSVC.
 *
 * Needs GCC or Clang on a little-endian 64-bit target. Everything is static, so the header can be included
 * from several translation units, in C (C99 or later) or C++. Do not include it together with xxhash.h.
 *
 * ---------------------------------------------------------------------------------------------------------
 * xxHash - Extremely Fast Hash algorithm
 * Copyright (C) 2012-2020 Yann Collet
 *
 * BSD 2-Clause License (https://www.opensource.org/licenses/bsd-license.php)
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are
 * met:
 *
 *    * Redistributions of source code must retain the above copyright
 *      notice, this list of conditions and the following disclaimer.
 *    * Redistributions in binary form must reproduce the above
 *      copyright notice, this list of conditions and the following disclaimer
 *      in the documentation and/or other materials provided with the
 *      distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 * "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 * LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
 * A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
 * OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
 * SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
 * LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
 * DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
 * THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 * OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 *
 * You can contact the author at:
 *   - xxHash homepage: https://www.xxhash.com
 *   - xxHash source repository: https://github.com/Cyan4973/xxHash
 */
#ifndef XXHASH_LITE_H
#define XXHASH_LITE_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if !defined(__GNUC__) || !defined(__SIZEOF_INT128__)
#  error "xxhash-lite.h needs GCC or Clang on a 64-bit target"
#endif
#if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__)
#  error "xxhash-lite.h supports little-endian targets only"
#endif

#if defined(__AVX2__)
#  include <immintrin.h>
#  define XXH_LITE_AVX2
#elif defined(__SSE2__)
#  include <emmintrin.h>
#  define XXH_LITE_SSE2
#elif defined(__aarch64__) || defined(__arm64__)
#  include <arm_neon.h>
#  define XXH_LITE_NEON
#else
#  error "xxhash-lite.h supports arm64 (NEON) and x86-64 (SSE2 or AVX2) only"
#endif

#define XXH_FORCE_INLINE static inline __attribute__((always_inline, unused))
#define XXH_NO_INLINE    static __attribute__((noinline, unused))

#define XXH_PRIME32_1  0x9E3779B1U
#define XXH_PRIME32_2  0x85EBCA77U
#define XXH_PRIME32_3  0xC2B2AE3DU

#define XXH_PRIME64_1  0x9E3779B185EBCA87ULL
#define XXH_PRIME64_2  0xC2B2AE3D27D4EB4FULL
#define XXH_PRIME64_3  0x165667B19E3779F9ULL
#define XXH_PRIME64_4  0x85EBCA77C2B2AE63ULL
#define XXH_PRIME64_5  0x27D4EB2F165667C5ULL

#define XXH_SECRET_DEFAULT_SIZE 192

/* Pseudorandom secret taken directly from FARSH. */
__attribute__((aligned(64))) static const uint8_t XXH3_kSecret[XXH_SECRET_DEFAULT_SIZE] = {
    0xb8, 0xfe, 0x6c, 0x39, 0x23, 0xa4, 0x4b, 0xbe, 0x7c, 0x01, 0x81, 0x2c, 0xf7, 0x21, 0xad, 0x1c,
    0xde, 0xd4, 0x6d, 0xe9, 0x83, 0x90, 0x97, 0xdb, 0x72, 0x40, 0xa4, 0xa4, 0xb7, 0xb3, 0x67, 0x1f,
    0xcb, 0x79, 0xe6, 0x4e, 0xcc, 0xc0, 0xe5, 0x78, 0x82, 0x5a, 0xd0, 0x7d, 0xcc, 0xff, 0x72, 0x21,
    0xb8, 0x08, 0x46, 0x74, 0xf7, 0x43, 0x24, 0x8e, 0xe0, 0x35, 0x90, 0xe6, 0x81, 0x3a, 0x26, 0x4c,
    0x3c, 0x28, 0x52, 0xbb, 0x91, 0xc3, 0x00, 0xcb, 0x88, 0xd0, 0x65, 0x8b, 0x1b, 0x53, 0x2e, 0xa3,
    0x71, 0x64, 0x48, 0x97, 0xa2, 0x0d, 0xf9, 0x4e, 0x38, 0x19, 0xef, 0x46, 0xa9, 0xde, 0xac, 0xd8,
    0xa8, 0xfa, 0x76, 0x3f, 0xe3, 0x9c, 0x34, 0x3f, 0xf9, 0xdc, 0xbb, 0xc7, 0xc7, 0x0b, 0x4f, 0x1d,
    0x8a, 0x51, 0xe0, 0x4b, 0xcd, 0xb4, 0x59, 0x31, 0xc8, 0x9f, 0x7e, 0xc9, 0xd9, 0x78, 0x73, 0x64,
    0xea, 0xc5, 0xac, 0x83, 0x34, 0xd3, 0xeb, 0xc3, 0xc5, 0x81, 0xa0, 0xff, 0xfa, 0x13, 0x63, 0xeb,
    0x17, 0x0d, 0xdd, 0x51, 0xb7, 0xf0, 0xda, 0x49, 0xd3, 0x16, 0x55, 0x26, 0x29, 0xd4, 0x68, 0x9e,
    0x2b, 0x16, 0xbe, 0x58, 0x7d, 0x47, 0xa1, 0xfc, 0x8f, 0xf8, 0xb8, 0xd1, 0x7a, 0xd0, 0x31, 0xce,
    0x45, 0xcb, 0x3a, 0x8f, 0x95, 0x16, 0x04, 0x28, 0xaf, 0xd7, 0xfb, 0xca, 0xbb, 0x4b, 0x40, 0x7e,
};

/* ===== Helpers ===== */

XXH_FORCE_INLINE uint32_t XXH_readLE32(const void *p) { uint32_t v; memcpy(&v, p, sizeof(v)); return v; }
XXH_FORCE_INLINE uint64_t XXH_readLE64(const void *p) { uint64_t v; memcpy(&v, p, sizeof(v)); return v; }

XXH_FORCE_INLINE uint64_t XXH_rotl64(uint64_t x, int r) { return (x << r) | (x >> (64 - r)); }
XXH_FORCE_INLINE uint64_t XXH_xorshift64(uint64_t v64, int shift) { return v64 ^ (v64 >> shift); }

/* 64x64 -> 128-bit multiply, then XOR of the two halves */
XXH_FORCE_INLINE uint64_t XXH3_mul128_fold64(uint64_t lhs, uint64_t rhs)
{
    __uint128_t const product = (__uint128_t)lhs * (__uint128_t)rhs;
    return (uint64_t)product ^ (uint64_t)(product >> 64);
}

XXH_FORCE_INLINE uint64_t XXH64_avalanche(uint64_t h64)
{
    h64 ^= h64 >> 33;
    h64 *= XXH_PRIME64_2;
    h64 ^= h64 >> 29;
    h64 *= XXH_PRIME64_3;
    h64 ^= h64 >> 32;
    return h64;
}

/* A fast avalanche stage, suitable when input bits are already partially mixed */
XXH_FORCE_INLINE uint64_t XXH3_avalanche(uint64_t h64)
{
    h64 = XXH_xorshift64(h64, 37);
    h64 *= 0x165667919E3779F9ULL;
    h64 = XXH_xorshift64(h64, 32);
    return h64;
}

/* A stronger avalanche, inspired by Pelle Evensen's rrmxmx, for input that has not been mixed before */
XXH_FORCE_INLINE uint64_t XXH3_rrmxmx(uint64_t h64, uint64_t len)
{
    h64 ^= XXH_rotl64(h64, 49) ^ XXH_rotl64(h64, 24);
    h64 *= 0x9FB21C651E98DF25ULL;
    h64 ^= (h64 >> 35) + len;
    h64 *= 0x9FB21C651E98DF25ULL;
    return XXH_xorshift64(h64, 28);
}

/* ===== Short keys: 0 to 16 bytes ===== */

XXH_FORCE_INLINE uint64_t XXH3_len_1to3_64b(const uint8_t *input, size_t len, const uint8_t *secret)
{
    /*
     * len = 1: combined = { input[0], 0x01, input[0], input[0] }
     * len = 2: combined = { input[1], 0x02, input[0], input[1] }
     * len = 3: combined = { input[2], 0x03, input[0], input[1] }
     */
    uint8_t  const c1 = input[0];
    uint8_t  const c2 = input[len >> 1];
    uint8_t  const c3 = input[len - 1];
    uint32_t const combined = ((uint32_t)c1 << 16) | ((uint32_t)c2 << 24) | ((uint32_t)c3 << 0) | ((uint32_t)len << 8);
    uint64_t const bitflip = (uint64_t)(XXH_readLE32(secret) ^ XXH_readLE32(secret + 4));
    uint64_t const keyed = (uint64_t)combined ^ bitflip;
    return XXH64_avalanche(keyed);
}

XXH_FORCE_INLINE uint64_t XXH3_len_4to8_64b(const uint8_t *input, size_t len, const uint8_t *secret)
{
    uint32_t const input1 = XXH_readLE32(input);
    uint32_t const input2 = XXH_readLE32(input + len - 4);
    uint64_t const bitflip = XXH_readLE64(secret + 8) ^ XXH_readLE64(secret + 16);
    uint64_t const input64 = input2 + (((uint64_t)input1) << 32);
    uint64_t const keyed = input64 ^ bitflip;
    return XXH3_rrmxmx(keyed, len);
}

XXH_FORCE_INLINE uint64_t XXH3_len_9to16_64b(const uint8_t *input, size_t len, const uint8_t *secret)
{
    uint64_t const bitflip1 = XXH_readLE64(secret + 24) ^ XXH_readLE64(secret + 32);
    uint64_t const bitflip2 = XXH_readLE64(secret + 40) ^ XXH_readLE64(secret + 48);
    uint64_t const input_lo = XXH_readLE64(input)           ^ bitflip1;
    uint64_t const input_hi = XXH_readLE64(input + len - 8) ^ bitflip2;
    uint64_t const acc = len + __builtin_bswap64(input_lo) + input_hi + XXH3_mul128_fold64(input_lo, input_hi);
    return XXH3_avalanche(acc);
}

XXH_FORCE_INLINE uint64_t XXH3_len_0to16_64b(const uint8_t *input, size_t len, const uint8_t *secret)
{
    if (__builtin_expect(len >  8, 1)) return XXH3_len_9to16_64b(input, len, secret);
    if (__builtin_expect(len >= 4, 1)) return XXH3_len_4to8_64b(input, len, secret);
    if (len) return XXH3_len_1to3_64b(input, len, secret);
    return XXH64_avalanche(XXH_readLE64(secret + 56) ^ XXH_readLE64(secret + 64));
}

/* ===== Mid-size keys: 17 to 240 bytes (a Mum-hash variant) ===== */

XXH_FORCE_INLINE uint64_t XXH3_mix16B(const uint8_t *input, const uint8_t *secret)
{
    uint64_t const input_lo = XXH_readLE64(input);
    uint64_t const input_hi = XXH_readLE64(input + 8);
    return XXH3_mul128_fold64(input_lo ^ XXH_readLE64(secret), input_hi ^ XXH_readLE64(secret + 8));
}

XXH_FORCE_INLINE uint64_t XXH3_len_17to128_64b(const uint8_t *input, size_t len, const uint8_t *secret)
{
    uint64_t acc = len * XXH_PRIME64_1;
    if (len > 32) {
        if (len > 64) {
            if (len > 96) {
                acc += XXH3_mix16B(input + 48, secret + 96);
                acc += XXH3_mix16B(input + len - 64, secret + 112);
            }
            acc += XXH3_mix16B(input + 32, secret + 64);
            acc += XXH3_mix16B(input + len - 48, secret + 80);
        }
        acc += XXH3_mix16B(input + 16, secret + 32);
        acc += XXH3_mix16B(input + len - 32, secret + 48);
    }
    acc += XXH3_mix16B(input + 0, secret + 0);
    acc += XXH3_mix16B(input + len - 16, secret + 16);
    return XXH3_avalanche(acc);
}

#define XXH3_MIDSIZE_MAX         240
#define XXH3_MIDSIZE_STARTOFFSET 3
#define XXH3_MIDSIZE_LASTOFFSET  17
#define XXH3_SECRET_SIZE_MIN     136

XXH_NO_INLINE uint64_t XXH3_len_129to240_64b(const uint8_t *input, size_t len, const uint8_t *secret)
{
    uint64_t acc = len * XXH_PRIME64_1;
    int const nbRounds = (int)len / 16;
    int i;
    for (i = 0; i < 8; i++)
        acc += XXH3_mix16B(input + (16 * i), secret + (16 * i));
    acc = XXH3_avalanche(acc);
    for (i = 8; i < nbRounds; i++)
        acc += XXH3_mix16B(input + (16 * i), secret + (16 * (i - 8)) + XXH3_MIDSIZE_STARTOFFSET);
    /* last bytes */
    acc += XXH3_mix16B(input + len - 16, secret + XXH3_SECRET_SIZE_MIN - XXH3_MIDSIZE_LASTOFFSET);
    return XXH3_avalanche(acc);
}

/* ===== Long keys: more than 240 bytes ===== */

#define XXH_STRIPE_LEN             64
#define XXH_SECRET_CONSUME_RATE    8   /* nb of secret bytes consumed at each accumulation */
#define XXH_ACC_NB                 (XXH_STRIPE_LEN / sizeof(uint64_t))
#define XXH_SECRET_LASTACC_START   7   /* not aligned on 8, last secret is different from acc & scrambler */
#define XXH_SECRET_MERGEACCS_START 11  /* not aligned on 8, so that the secret is different from the accumulator */

#ifdef __clang__
#  define XXH_PREFETCH_DIST 320
#else
#  define XXH_PREFETCH_DIST 384
#endif

/*
 * XXH3_accumulate_512() mixes one 64-byte stripe of input into the 8 x 64-bit accumulator `acc`:
 *     acc[i ^ 1] += input[i];  acc[i] += (uint32_t)(input[i] ^ secret[i]) * ((input[i] ^ secret[i]) >> 32);
 * XXH3_scrambleAcc() is applied to the accumulator after each 1024-byte block:
 *     acc[i] = ((acc[i] ^ (acc[i] >> 47)) ^ secret[i]) * XXH_PRIME32_1;
 * `acc` must be aligned on 32 bytes for AVX2 and on 16 bytes for SSE2.
 */
#if defined(XXH_LITE_AVX2)

XXH_FORCE_INLINE void XXH3_accumulate_512(uint64_t *acc, const uint8_t *input, const uint8_t *secret)
{
    __m256i * const xacc = (__m256i *)acc;
    size_t i;
    for (i = 0; i < XXH_STRIPE_LEN / sizeof(__m256i); i++) {
        __m256i const data_vec    = _mm256_loadu_si256((const __m256i *)(input + 32 * i));
        __m256i const key_vec     = _mm256_loadu_si256((const __m256i *)(secret + 32 * i));
        __m256i const data_key    = _mm256_xor_si256(data_vec, key_vec);
        /* data_key_lo = data_key >> 32; */
        __m256i const data_key_lo = _mm256_shuffle_epi32(data_key, _MM_SHUFFLE(0, 3, 0, 1));
        /* product = (data_key & 0xffffffff) * (data_key_lo & 0xffffffff); */
        __m256i const product     = _mm256_mul_epu32(data_key, data_key_lo);
        /* acc += swap(data_vec); */
        __m256i const data_swap   = _mm256_shuffle_epi32(data_vec, _MM_SHUFFLE(1, 0, 3, 2));
        __m256i const sum         = _mm256_add_epi64(_mm256_load_si256(xacc + i), data_swap);
        /* acc += product; */
        _mm256_store_si256(xacc + i, _mm256_add_epi64(product, sum));
    }
}

XXH_FORCE_INLINE void XXH3_scrambleAcc(uint64_t *acc, const uint8_t *secret)
{
    __m256i * const xacc = (__m256i *)acc;
    __m256i const prime32 = _mm256_set1_epi32((int)XXH_PRIME32_1);
    size_t i;
    for (i = 0; i < XXH_STRIPE_LEN / sizeof(__m256i); i++) {
        /* acc ^= (acc >> 47) */
        __m256i const acc_vec     = _mm256_load_si256(xacc + i);
        __m256i const shifted     = _mm256_srli_epi64(acc_vec, 47);
        __m256i const data_vec    = _mm256_xor_si256(acc_vec, shifted);
        /* acc ^= secret */
        __m256i const key_vec     = _mm256_loadu_si256((const __m256i *)(secret + 32 * i));
        __m256i const data_key    = _mm256_xor_si256(data_vec, key_vec);
        /* acc *= XXH_PRIME32_1 */
        __m256i const data_key_hi = _mm256_shuffle_epi32(data_key, _MM_SHUFFLE(0, 3, 0, 1));
        __m256i const prod_lo     = _mm256_mul_epu32(data_key, prime32);
        __m256i const prod_hi     = _mm256_mul_epu32(data_key_hi, prime32);
        _mm256_store_si256(xacc + i, _mm256_add_epi64(prod_lo, _mm256_slli_epi64(prod_hi, 32)));
    }
}

#elif defined(XXH_LITE_SSE2)

/* SSE2 is just a half-scale version of the AVX2 version. */
XXH_FORCE_INLINE void XXH3_accumulate_512(uint64_t *acc, const uint8_t *input, const uint8_t *secret)
{
    __m128i * const xacc = (__m128i *)acc;
    size_t i;
    for (i = 0; i < XXH_STRIPE_LEN / sizeof(__m128i); i++) {
        __m128i const data_vec    = _mm_loadu_si128((const __m128i *)(input + 16 * i));
        __m128i const key_vec     = _mm_loadu_si128((const __m128i *)(secret + 16 * i));
        __m128i const data_key    = _mm_xor_si128(data_vec, key_vec);
        /* data_key_lo = data_key >> 32; */
        __m128i const data_key_lo = _mm_shuffle_epi32(data_key, _MM_SHUFFLE(0, 3, 0, 1));
        /* product = (data_key & 0xffffffff) * (data_key_lo & 0xffffffff); */
        __m128i const product     = _mm_mul_epu32(data_key, data_key_lo);
        /* acc += swap(data_vec); */
        __m128i const data_swap   = _mm_shuffle_epi32(data_vec, _MM_SHUFFLE(1, 0, 3, 2));
        __m128i const sum         = _mm_add_epi64(_mm_load_si128(xacc + i), data_swap);
        /* acc += product; */
        _mm_store_si128(xacc + i, _mm_add_epi64(product, sum));
    }
}

XXH_FORCE_INLINE void XXH3_scrambleAcc(uint64_t *acc, const uint8_t *secret)
{
    __m128i * const xacc = (__m128i *)acc;
    __m128i const prime32 = _mm_set1_epi32((int)XXH_PRIME32_1);
    size_t i;
    for (i = 0; i < XXH_STRIPE_LEN / sizeof(__m128i); i++) {
        /* acc ^= (acc >> 47) */
        __m128i const acc_vec     = _mm_load_si128(xacc + i);
        __m128i const shifted     = _mm_srli_epi64(acc_vec, 47);
        __m128i const data_vec    = _mm_xor_si128(acc_vec, shifted);
        /* acc ^= secret */
        __m128i const key_vec     = _mm_loadu_si128((const __m128i *)(secret + 16 * i));
        __m128i const data_key    = _mm_xor_si128(data_vec, key_vec);
        /* acc *= XXH_PRIME32_1 */
        __m128i const data_key_hi = _mm_shuffle_epi32(data_key, _MM_SHUFFLE(0, 3, 0, 1));
        __m128i const prod_lo     = _mm_mul_epu32(data_key, prime32);
        __m128i const prod_hi     = _mm_mul_epu32(data_key_hi, prime32);
        _mm_store_si128(xacc + i, _mm_add_epi64(prod_lo, _mm_slli_epi64(prod_hi, 32)));
    }
}

#else /* XXH_LITE_NEON */

XXH_FORCE_INLINE void XXH3_accumulate_512(uint64_t *acc, const uint8_t *input, const uint8_t *secret)
{
    size_t i;
    for (i = 0; i < XXH_STRIPE_LEN / sizeof(uint64x2_t); i++) {
        uint64x2_t acc_vec = vld1q_u64(acc + 2 * i);
        uint64x2_t const data_vec = vreinterpretq_u64_u8(vld1q_u8(input + 16 * i));
        uint64x2_t const key_vec  = vreinterpretq_u64_u8(vld1q_u8(secret + 16 * i));
        uint64x2_t const data_key = veorq_u64(data_vec, key_vec);
        /* data_key_lo = (uint32x2_t)(data_key & 0xFFFFFFFF); data_key_hi = (uint32x2_t)(data_key >> 32); */
        uint32x2_t const data_key_lo = vmovn_u64(data_key);
        uint32x2_t const data_key_hi = vshrn_n_u64(data_key, 32);
        /* acc += swap(data_vec); */
        acc_vec = vaddq_u64(acc_vec, vextq_u64(data_vec, data_vec, 1));
        /* acc += (uint64x2_t)data_key_lo * (uint64x2_t)data_key_hi; */
        acc_vec = vmlal_u32(acc_vec, data_key_lo, data_key_hi);
        vst1q_u64(acc + 2 * i, acc_vec);
    }
}

XXH_FORCE_INLINE void XXH3_scrambleAcc(uint64_t *acc, const uint8_t *secret)
{
    uint32x2_t const prime = vdup_n_u32(XXH_PRIME32_1);
    size_t i;
    for (i = 0; i < XXH_STRIPE_LEN / sizeof(uint64x2_t); i++) {
        /* acc ^= (acc >> 47) */
        uint64x2_t const acc_vec  = vld1q_u64(acc + 2 * i);
        uint64x2_t const shifted  = vshrq_n_u64(acc_vec, 47);
        uint64x2_t const data_vec = veorq_u64(acc_vec, shifted);
        /* acc ^= secret */
        uint64x2_t const key_vec  = vreinterpretq_u64_u8(vld1q_u8(secret + 16 * i));
        uint64x2_t const data_key = veorq_u64(data_vec, key_vec);
        /* acc *= XXH_PRIME32_1 */
        uint32x2_t const data_key_lo = vmovn_u64(data_key);
        uint32x2_t const data_key_hi = vshrn_n_u64(data_key, 32);
        /* vmull_u32, not vmul_u32 + vshll_n_u32: see https://bugs.llvm.org/show_bug.cgi?id=39967 */
        uint64x2_t const prod_hi  = vmull_u32(data_key_hi, prime);
        vst1q_u64(acc + 2 * i, vmlal_u32(vshlq_n_u64(prod_hi, 32), data_key_lo, prime));
    }
}

#endif

/* Loops over XXH3_accumulate_512(). nbStripes must not overflow the secret size. */
XXH_FORCE_INLINE void XXH3_accumulate(uint64_t *acc, const uint8_t *input, const uint8_t *secret, size_t nbStripes)
{
    size_t n;
    for (n = 0; n < nbStripes; n++) {
        const uint8_t * const in = input + n * XXH_STRIPE_LEN;
        __builtin_prefetch(in + XXH_PREFETCH_DIST, 0 /* read */, 3 /* locality */);
        XXH3_accumulate_512(acc, in, secret + n * XXH_SECRET_CONSUME_RATE);
    }
}

XXH_FORCE_INLINE uint64_t XXH3_mergeAccs(const uint64_t *acc, const uint8_t *secret, uint64_t start)
{
    uint64_t result64 = start;
    size_t i;
    for (i = 0; i < 4; i++)
        result64 += XXH3_mul128_fold64(acc[2 * i]     ^ XXH_readLE64(secret + 16 * i),
                                       acc[2 * i + 1] ^ XXH_readLE64(secret + 16 * i + 8));
    return XXH3_avalanche(result64);
}

/* Not inlined on purpose: it keeps the code for short keys small. */
XXH_NO_INLINE uint64_t XXH3_hashLong_64b(const uint8_t *input, size_t len, const uint8_t *secret)
{
    __attribute__((aligned(64))) uint64_t acc[XXH_ACC_NB] = {
        XXH_PRIME32_3, XXH_PRIME64_1, XXH_PRIME64_2, XXH_PRIME64_3,
        XXH_PRIME64_4, XXH_PRIME32_2, XXH_PRIME64_5, XXH_PRIME32_1 };
    size_t const nbStripesPerBlock = (XXH_SECRET_DEFAULT_SIZE - XXH_STRIPE_LEN) / XXH_SECRET_CONSUME_RATE;
    size_t const block_len = XXH_STRIPE_LEN * nbStripesPerBlock; /* 1024 bytes */
    size_t const nb_blocks = (len - 1) / block_len;
    size_t n;

    for (n = 0; n < nb_blocks; n++) {
        XXH3_accumulate(acc, input + n * block_len, secret, nbStripesPerBlock);
        XXH3_scrambleAcc(acc, secret + XXH_SECRET_DEFAULT_SIZE - XXH_STRIPE_LEN);
    }
    /* last partial block */
    {   size_t const nbStripes = ((len - 1) - (block_len * nb_blocks)) / XXH_STRIPE_LEN;
        XXH3_accumulate(acc, input + nb_blocks * block_len, secret, nbStripes);
        /* last stripe */
        XXH3_accumulate_512(acc, input + len - XXH_STRIPE_LEN,
                            secret + XXH_SECRET_DEFAULT_SIZE - XXH_STRIPE_LEN - XXH_SECRET_LASTACC_START);
    }
    /* converge into the final hash */
    return XXH3_mergeAccs(acc, secret + XXH_SECRET_MERGEACCS_START, (uint64_t)len * XXH_PRIME64_1);
}

/* ===== Public entry point ===== */

static inline __attribute__((unused)) uint64_t XXH3_64bits(const void *input, size_t len)
{
    const uint8_t * const p = (const uint8_t *)input;
    if (len <= 16)
        return XXH3_len_0to16_64b(p, len, XXH3_kSecret);
    if (len <= 128)
        return XXH3_len_17to128_64b(p, len, XXH3_kSecret);
    if (len <= XXH3_MIDSIZE_MAX)
        return XXH3_len_129to240_64b(p, len, XXH3_kSecret);
    return XXH3_hashLong_64b(p, len, XXH3_kSecret);
}

#endif /* XXHASH_LITE_H */
