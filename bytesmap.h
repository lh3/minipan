#ifndef BYTESMAP_H
#define BYTESMAP_H

#include <stdint.h>

typedef struct {
	uint64_t offset;
	uint32_t hash;
} __attribute__ ((__packed__)) htb_key_t;

struct htb_chunk_s;
typedef struct htb_chunk_s htb_chunk_t;

typedef struct {
	uint32_t count;
	uint16_t bits, salt;
	htb_key_t *keys;
	uint32_t *used;
	htb_chunk_t *ch;
} htb_sub_t;

typedef struct {
	uint64_t count:54, bits:8;
	htb_sub_t *sub;
} htb_t;

#ifdef __cplusplus
extern "C" {
#endif

htb_t *htb_init(int sub_bits, int chunk_bits);
void htb_destroy(htb_t *h);
void htb_prefetch_bucket(const htb_t *h, uint64_t hash64);
void htb_prefetch_blob(const htb_t *h, uint64_t hash64);
uint32_t htb_get(const htb_t *h, uint32_t len, const uint8_t *blob, uint64_t hash64);
uint32_t htb_put(htb_t *h, uint32_t len, const uint8_t *blob, uint64_t hash64, int *absent);

#ifdef __cplusplus
}
#endif

#endif
