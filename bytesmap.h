#ifndef BYTESMAP_H
#define BYTESMAP_H

#include <stdint.h>
#include <string.h>

typedef struct {
	uint64_t sz:63, large:1;
	uint8_t *buf;
} htb_chunk1_t;

typedef struct {
	uint32_t chunk_bit;
	uint32_t n_chunk, m_chunk;
	uint32_t last; // small blocks allocated from chunk[last]
	uint32_t rest;
	htb_chunk1_t *chunk;
} htb_chunk_t;

typedef struct {
	uint64_t offset;
	uint32_t hash;
} __attribute__ ((__packed__)) htb_key_t;

typedef struct {
	uint32_t count;
	uint16_t bits, salt;
	htb_key_t *keys;
	uint32_t *used;
	htb_chunk_t *ch;
} htb_sub_t;

typedef struct {
	uint64_t count:54, bits:8;
	uint64_t len;
	htb_sub_t *sub;
} htb_map_t;

typedef const uint8_t *htb_uint8_p;

#ifdef __cplusplus
extern "C" {
#endif

htb_chunk_t *htb_chunk_init(uint32_t chunk_bit);
void htb_chunk_destroy(htb_chunk_t *ch);
uint64_t htb_chunk_alloc_offset(htb_chunk_t *ch, uint32_t size);
uint8_t *htb_chunk_alloc(htb_chunk_t *ch, uint32_t size);

htb_map_t *htb_init(int sub_bits, int chunk_bits);
void htb_destroy(htb_map_t *h);
uint32_t htb_get(const htb_map_t *h, uint32_t len, const void *ptr, uint64_t hash64);
uint32_t htb_put(htb_map_t *h, uint32_t len, const void *ptr, uint64_t hash64, int *absent);
uint64_t htb_get_array(const htb_map_t *h, htb_uint8_p *a);

static inline uint8_t *htb_chunk_offset2ptr(const htb_chunk_t *ch, uint64_t offset)
{
	return ch->chunk[offset >> ch->chunk_bit].buf + (offset & ((1U<<ch->chunk_bit) - 1));
}

static inline uint32_t htb_h2b(uint32_t hash, uint32_t salt, uint32_t bits)
{
	return (hash ^ salt) * 2654435769U >> (32 - bits); /* Fibonacci hashing */
}

static inline void htb_prefetch_bucket(const htb_map_t *h, uint64_t hash64)
{
	const htb_sub_t *s = &h->sub[hash64 & ((1U<<h->bits) - 1U)];
	uint32_t i;
	if (s->keys == 0) return;
	i = htb_h2b((uint32_t)(hash64 >> h->bits), s->salt, s->bits);
	__builtin_prefetch(&s->used[i>>5]);
	__builtin_prefetch(&s->keys[i]);
}

static inline const uint8_t *htb_prefetch_blob_ptr(const htb_map_t *h, uint64_t hash64)
{
	const htb_sub_t *s = &h->sub[hash64 & ((1U<<h->bits) - 1U)];
	uint32_t hash = (uint32_t)(hash64 >> h->bits), last, i, mask;
	if (s->keys == 0) return 0;
	i = last = htb_h2b(hash, s->salt, s->bits);
	mask = (1U << s->bits) - 1U;
	while ((s->used[i>>5] >> (i&0x1fU) & 1U) && s->keys[i].hash != hash) {
		i = (i + 1U) & mask;
		if (i == last) return 0;
	}
	if (s->used[i>>5] >> (i&0x1fU) & 1U) {
		const uint8_t *p = htb_chunk_offset2ptr(s->ch, s->keys[i].offset);
		__builtin_prefetch(p);
		return p;
	}
	return 0;
}

static inline void htb_prefetch_blob(const htb_map_t *h, uint64_t hash64)
{
	(void)htb_prefetch_blob_ptr(h, hash64);
}

static inline int htb_blob_eq(const uint8_t *p, uint32_t len, const void *ptr)
{
	uint32_t sz;
	memcpy(&sz, p + 4, 4);
	if (sz != len) return 0;
	if (len <= 32) {
		const uint8_t *a = p + 8, *b = (const uint8_t*)ptr;
		uint32_t i = 0;
		for (; i + 8 <= len; i += 8) {
			uint64_t x, y;
			memcpy(&x, a + i, 8);
			memcpy(&y, b + i, 8);
			if (x != y) return 0;
		}
		if (i + 4 <= len) {
			uint32_t x, y;
			memcpy(&x, a + i, 4);
			memcpy(&y, b + i, 4);
			if (x != y) return 0;
			i += 4;
		}
		for (; i < len; ++i)
			if (a[i] != b[i]) return 0;
		return 1;
	}
	return memcmp(p + 8, ptr, sz) == 0;
}

static inline uint32_t htb_blob_id(const uint8_t *p)
{
	uint32_t id;
	memcpy(&id, p, 4);
	return id;
}

#ifdef __cplusplus
}
#endif

#endif
