#ifndef BPA_H
#define BPA_H

#include <stdint.h>
#include <string.h>
#include <stdlib.h>

typedef struct { // bit-packed integer array
	uint64_t sz:56, b:8;
	uint64_t mask;
	uint64_t *a;
} bpa_t;

static inline uint64_t bpa_n64(int32_t bit, uint64_t sz)
{
	int32_t b = bit < 64? bit : 64;
	return (sz * b + 63) >> 6;
}

static inline void bpa_init(bpa_t *b, int32_t bit, uint64_t sz)
{
	memset(b, 0, sizeof(*b)); // NB: memory leak is b->a is allocated!
	b->b = bit < 64? bit : 64;
	b->mask = bit < 64? (1ULL<<bit) - 1 : (uint64_t)-1;
	b->sz = sz;
	b->a = (uint64_t*)calloc(bpa_n64(b->b, sz), sizeof(uint64_t));
}

static inline __attribute__((always_inline)) void bpa_prefetch(const bpa_t *b, uint64_t i)
{
	__builtin_prefetch(&b->a[i * b->b >> 6]);
}

static inline uint64_t bpa_get(const bpa_t *b, uint64_t i)
{
	uint64_t k = i * b->b, j = k>>6, l = k&0x3f;
	return b->b + l <= 64? b->a[j] >> l & b->mask : b->a[j] >> l | (b->a[j+1] & ((1ULL<<(b->b + l - 64)) - 1)) << (64 - l);
}

static inline void bpa_set0(bpa_t *b, uint64_t i, uint64_t x) // assuming b->a[] is zero-ed out
{
	uint64_t k = i * b->b, j = k>>6, l = k&0x3f;
	b->a[j] |= x << l;
	if (b->b + l > 64) b->a[j+1] |= x >> (64 - l);
}

static inline uint64_t bpa_ns_get(const bpa_t *b, uint64_t i) // ns = no-split; b->b MUST BE a power of 2
{
	uint64_t k = i * b->b;
	return b->a[k>>6] >> (k&0x3f) & b->mask;
}

static inline void bpa_ns_inc(bpa_t *b, uint64_t i)
{
	uint64_t k = i * b->b, j = k>>6, l = k&0x3f;
	b->a[j] += (uint64_t)((b->a[j] >> l & b->mask) < b->mask) << l;
}

static inline void bpa_ns_add(bpa_t *b, uint64_t i, uint64_t x)
{
	uint64_t k = i * b->b, j = k>>6, l = k&0x3f;
	uint64_t d = b->mask - (b->a[j] >> l & b->mask);
	b->a[j] += (x < d? x : d) << l;
}

#endif
