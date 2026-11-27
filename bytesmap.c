#include <stdlib.h>
#include <string.h>
#include "bytesmap.h"
#include "kommon.h"

/********************
 * Chunk operations *
 ********************/

htb_chunk_t *htb_chunk_init(uint32_t chunk_bit)
{
	htb_chunk_t *ch;
	ch = kom_calloc(htb_chunk_t, 1);
	ch->chunk_bit = chunk_bit > 0? chunk_bit : 24;
	ch->last = (uint32_t)-1;
	return ch;
}

void htb_chunk_destroy(htb_chunk_t *ch)
{
	uint32_t i;
	for (i = 0; i < ch->n_chunk; ++i)
		free(ch->chunk[i].buf);
	free(ch->chunk); free(ch);
}

uint64_t htb_chunk_alloc_offset(htb_chunk_t *ch, uint32_t size)
{
	if (size <= ch->rest) { // if there is room, allocate
		uint64_t ret = (uint64_t)ch->last << ch->chunk_bit | (ch->chunk[ch->last].sz - ch->rest);
		ch->rest -= size;
		return ret;
	} else { // need to add a new chunk anyway
		htb_chunk1_t *ch1;
		kom_grow(htb_chunk1_t, ch->chunk, ch->n_chunk, ch->m_chunk);
		ch1 = &ch->chunk[ch->n_chunk++];
		if (size > 1U<<ch->chunk_bit>>1) { // then add a large chunk
			ch1->sz = size;
			ch1->large = 1;
			ch1->buf = kom_malloc(uint8_t, ch1->sz);
		} else {
			ch1->sz = 1U<<ch->chunk_bit;
			ch1->large = 0;
			ch1->buf = kom_malloc(uint8_t, ch1->sz);
			ch->last = ch->n_chunk - 1;
			ch->rest = ch1->sz - size;
		}
		return (uint64_t)(ch->n_chunk - 1) << ch->chunk_bit;
	}
}

/******************
 * Sub hash table *
 ******************/

typedef uint32_t khint_t;

#define __kh_used(flag, i)       (flag[i>>5] >> (i&0x1fU) & 1U)
#define __kh_set_used(flag, i)   (flag[i>>5] |= 1U<<(i&0x1fU))
#define __kh_set_unused(flag, i) (flag[i>>5] &= ~(1U<<(i&0x1fU)))

#define __kh_fsize(m) ((m) < 32? 1 : (m)>>5)

#define kh_max_count(cap) (((cap)>>1) + ((cap)>>2)) /* default load factor: 75% */

#define kh_capacity(h) ((h)->keys? 1U<<(h)->bits : 0U)
#define kh_end(h) kh_capacity(h)

static inline khint_t __kh_splitmix32(khint_t *x) { khint_t z = (*x += 0x9e3779b9U); z = (z ^ (z >> 16)) * 0x21f0aaadU; z = (z ^ (z >> 15)) * 0x735a2d97U; return z ^ (z >> 15); }
static inline khint_t __kh_h2b(khint_t hash, khint_t salt, khint_t bits) { return (hash ^ salt) * 2654435769U >> (32 - bits); } /* Fibonacci hashing */

static inline int htb_sub_eq(const htb_chunk_t *ch, htb_key_t x, uint32_t len, const uint8_t *blob, khint_t hash)
{
	uint8_t *p;
	uint32_t sz;
	if (x.hash != hash) return 0;
	p = htb_chunk_offset2ptr(ch, x.offset);
	memcpy(&sz, p + 4, 4);
	if (sz != len) return 0;
	return (memcmp(p + 8, blob, sz) == 0);
}

static inline __attribute__((always_inline)) void htb_sub_prefetch_bucket(const htb_sub_t *h, khint_t hash)
{
	khint_t i;
	if (h->keys == 0) return;
	i = __kh_h2b(hash, h->salt, h->bits);
	__builtin_prefetch(&h->used[i>>5]);
	__builtin_prefetch(&h->keys[i]);
}

static inline __attribute__((always_inline)) void htb_sub_prefetch_blob(const htb_sub_t *h, khint_t hash)
{
	khint_t last, i, mask;
	if (h->keys == 0) return;
	i = last = __kh_h2b(hash, h->salt, h->bits);
	mask = ((khint_t)1U << h->bits) - 1U;
	while (__kh_used(h->used, i) && h->keys[i].hash != hash) {
		i = (i + 1U) & mask;
		if (i == last) return;
	}
	if (__kh_used(h->used, i))
		__builtin_prefetch(htb_chunk_offset2ptr(h->ch, h->keys[i].offset));
}

static inline khint_t htb_sub_get(const htb_sub_t *h, uint32_t len, const uint8_t *blob, khint_t hash)
{
	khint_t i, last, n_buckets, mask;
	if (h->keys == 0) return 0;
	n_buckets = (khint_t)1U << h->bits;
	mask = n_buckets - 1U;
	i = last = __kh_h2b(hash, h->salt, h->bits);
	while (__kh_used(h->used, i) && !htb_sub_eq(h->ch, h->keys[i], len, blob, hash)) {
		i = (i + 1U) & mask;
		if (i == last) return n_buckets;
	}
	return !__kh_used(h->used, i)? n_buckets : i;
}

static inline int htb_sub_resize(htb_sub_t *h, khint_t new_n_buckets)
{
	uint32_t *new_used = 0;
	khint_t j = 0, x = new_n_buckets, n_buckets, new_bits, new_mask;
	while ((x >>= 1) != 0) ++j;
	if (new_n_buckets & (new_n_buckets - 1)) ++j;
	new_bits = j > 2? j : 2;
	if (new_bits == h->bits) return 0; /* same size; no need to rehash */
	new_n_buckets = (khint_t)1U << new_bits;
	if (h->count > kh_max_count(new_n_buckets)) return 0; /* requested size is too small */
	new_used = kom_malloc(uint32_t, __kh_fsize(new_n_buckets));
	if (!new_used) return -1; /* not enough memory */
	memset(new_used, 0, __kh_fsize(new_n_buckets) * sizeof(uint32_t));
	n_buckets = h->keys? (khint_t)1U<<h->bits : 0U;
	if (n_buckets < new_n_buckets) { /* expand */
		htb_key_t *new_keys = kom_realloc(htb_key_t, h->keys, new_n_buckets);
		if (!new_keys) { free(new_used); return -1; }
		h->keys = new_keys;
	}
	new_mask = new_n_buckets - 1;
	for (j = 0; j != n_buckets; ++j) {
		htb_key_t key;
		if (!__kh_used(h->used, j)) continue;
		key = h->keys[j];
		__kh_set_unused(h->used, j);
		while (1) { /* kick-out process; sort of like in Cuckoo hashing */
			khint_t i;
			i = __kh_h2b(key.hash, h->salt, new_bits);
			while (__kh_used(new_used, i)) i = (i + 1U) & new_mask;
			__kh_set_used(new_used, i);
			if (i < n_buckets && __kh_used(h->used, i)) { /* kick out the existing element */
				{ htb_key_t tmp = h->keys[i]; h->keys[i] = key; key = tmp; }
				__kh_set_unused(h->used, i); /* mark it as deleted in the old hash table */
			} else { /* write the element and jump out of the loop */
				h->keys[i] = key;
				break;
			}
		}
	}
	if (n_buckets > new_n_buckets) { /* shrink the hash table */
		htb_key_t *new_keys = kom_realloc(htb_key_t, h->keys, new_n_buckets);
		if (!new_keys) { free(new_used); return -1; }
		h->keys = new_keys;
	}
	free(h->used); /* free the working space */
	h->used = new_used, h->bits = new_bits;
	return 0;
}

static inline khint_t htb_sub_put(htb_sub_t *h, uint32_t len, const uint8_t *blob, khint_t hash, uint32_t id, int *absent)
{
	khint_t n_buckets, i, last, mask;
	n_buckets = h->keys? (khint_t)1U<<h->bits : 0U;
	*absent = -1;
	if (h->count >= kh_max_count(n_buckets)) { /* rehashing */
		if (htb_sub_resize(h, n_buckets + 1U) < 0)
			return n_buckets;
		n_buckets = (khint_t)1U<<h->bits;
	}
	mask = n_buckets - 1;
	i = last = __kh_h2b(hash, h->salt, h->bits);
	while (__kh_used(h->used, i) && !htb_sub_eq(h->ch, h->keys[i], len, blob, hash)) {
		i = (i + 1U) & mask;
		if (i == last) break;
	}
	if (!__kh_used(h->used, i)) { /* not present at all */
		htb_key_t x;
		uint8_t *p;
		x.offset = htb_chunk_alloc_offset(h->ch, len + 8);
		x.hash = hash;
		h->keys[i] = x;
		p = htb_chunk_offset2ptr(h->ch, x.offset);
		memcpy(p, &id, 4);
		memcpy(p + 4, &len, 4);
		memcpy(p + 8, blob, len);
		__kh_set_used(h->used, i);
		++h->count;
		*absent = 1;
	} else *absent = 0; /* Don't touch h->keys[i] if present */
	return i;
}

static inline uint32_t htb_sub_get_id(const htb_sub_t *h, khint_t k)
{
	uint8_t *p;
	uint32_t id;
	if (k == kh_end(h)) return (uint32_t)-1;
	p = htb_chunk_offset2ptr(h->ch, h->keys[k].offset);
	memcpy(&id, p, 4);
	return id;
}

/**************
 * Hash table *
 **************/

htb_map_t *htb_init(int sub_bits, int chunk_bits)
{
	int i;
	htb_map_t *h;
	h = kom_calloc(htb_map_t, 1);
	h->bits = sub_bits;
	h->sub = kom_calloc(htb_sub_t, 1<<h->bits);
	for (i = 0; i < 1<<h->bits; ++i) {
		htb_sub_t *s = &h->sub[i];
		uint32_t x = (uintptr_t)s;
		s->salt = __kh_splitmix32(&x);
		s->ch = htb_chunk_init(chunk_bits);
	}
	return h;
}

void htb_destroy(htb_map_t *h)
{
	int i;
	for (i = 0; i < 1<<h->bits; ++i) {
		htb_sub_t *s = &h->sub[i];
		htb_chunk_destroy(s->ch);
		free(s->keys); free(s->used);
	}
	free(h->sub); free(h);
}

void htb_prefetch_bucket(const htb_map_t *h, uint64_t hash64)
{
	const htb_sub_t *s = &h->sub[hash64 & ((1<<h->bits) - 1)];
	htb_sub_prefetch_bucket(s, hash64 >> h->bits);
}

void htb_prefetch_blob(const htb_map_t *h, uint64_t hash64)
{
	const htb_sub_t *s = &h->sub[hash64 & ((1<<h->bits) - 1)];
	htb_sub_prefetch_blob(s, hash64 >> h->bits);
}

uint32_t htb_get(const htb_map_t *h, uint32_t len, const void *ptr, uint64_t hash64)
{
	khint_t hash, k;
	const htb_sub_t *s;
	hash = hash64 >> h->bits;
	s = &h->sub[hash64 & ((1<<h->bits) - 1)];
	k = htb_sub_get(s, len, (const uint8_t*)ptr, hash);
	return htb_sub_get_id(s, k);
}

uint32_t htb_put(htb_map_t *h, uint32_t len, const void *ptr, uint64_t hash64, int *absent)
{
	khint_t hash, k;
	htb_sub_t *s;
	hash = hash64 >> h->bits;
	s = &h->sub[hash64 & ((1<<h->bits) - 1)];
	k = htb_sub_put(s, len, (const uint8_t*)ptr, hash, h->count, absent);
	if (*absent > 0) h->count++, h->len += len;
	return htb_sub_get_id(s, k);
}

uint64_t htb_get_array(const htb_map_t *h, htb_uint8_p *a)
{
	khint_t i, k;
	for (i = 0; i < 1<<h->bits; ++i) {
		const htb_sub_t *s = &h->sub[i];
		for (k = 0; k < 1U<<s->bits; ++k) {
			uint32_t id;
			uint8_t *p;
			if (!__kh_used(s->used, k)) continue;
			p = htb_chunk_offset2ptr(s->ch, s->keys[k].offset);
			memcpy(&id, p, 4);
			a[id] = p + 4;
		}
	}
	return h->count;
}
