#ifndef BYTESMAP_H
#define BYTESMAP_H

#include <stdint.h>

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

htb_map_t *htb_init(int sub_bits, int chunk_bits);
void htb_destroy(htb_map_t *h);
void htb_prefetch_bucket(const htb_map_t *h, uint64_t hash64);
void htb_prefetch_blob(const htb_map_t *h, uint64_t hash64);
uint32_t htb_get(const htb_map_t *h, uint32_t len, const void *ptr, uint64_t hash64);
uint32_t htb_put(htb_map_t *h, uint32_t len, const void *ptr, uint64_t hash64, int *absent);
uint64_t htb_get_array(const htb_map_t *h, htb_uint8_p *a);

static inline uint8_t *htb_chunk_offset2ptr(const htb_chunk_t *ch, uint64_t offset)
{
	return ch->chunk[offset >> ch->chunk_bit].buf + (offset & ((1U<<ch->chunk_bit) - 1));
}

#ifdef __cplusplus
}
#endif

#endif
