#include <stdlib.h>
#include <assert.h>
#include <string.h>
#include "mppriv.h"
#include "kommon.h"
#include "xxh-lite.h"

static inline mp_fp_t mp_pn_hash_fp(mp_fp_t v)
{
	uint64_t x = v;
	x ^= x >> 30;
	x *= 0xbf58476d1ce4e5b9ULL;
	x ^= x >> 27;
	x *= 0x94d049bb133111ebULL;
	x ^= x >> 31;
	return (mp_fp_t)x;
}

/***********
 * Level 0 *
 ***********/

static inline uint64_t mp_pn_gap_hash0(uint8_t fa, uint8_t fb, const mp_fp_t *f)
{
	uint8_t ra = mp_pn_comp0(fa);
	uint8_t rb = mp_pn_comp0(fb);
	mp_fp_t x[2];
	if (fa < rb || (fa == rb && fb < ra))
		x[0] = f[fa], x[1] = f[fb];
	else
		x[0] = f[rb], x[1] = f[ra];
	return XXH3_64bits(x, sizeof(x));
}

static int32_t mp_pn_strand0(uint64_t len, const uint8_t *str)
{
	uint64_t j;
	for (j = 0; j < (len + 1) >> 1; ++j) {
		uint8_t a = str[j], b = str[len - 1 - j];
		b = mp_pn_comp0(b);
		if (a != b) return a > b? 1 : -1;
	}
	return 0;
}

void mp_pn_phrase0(mp_pn_buf_t *pd, const uint8_t *str, uint64_t st, uint64_t en, const mp_fp_t *f0, mp_lvlb_t *l1)
{
	uint64_t i, hash64;
	int32_t strand;
	const uint8_t *p;
	mp_id_t id1 = (mp_id_t)-1, n10 = l1->h0? l1->h0->count : 0;

	assert(en > st);
	strand = mp_pn_strand0(en - st, &str[st]);
	if (strand < 0) { // add the revcomp
		uint64_t t = (en - st + sizeof(mp_fp_t) - 1) / sizeof(mp_fp_t);
		uint8_t *buf8;
		kom_grow(mp_fp_t, pd->buf, t - 1, pd->m_buf);
		buf8 = (uint8_t*)pd->buf;
		for (i = 0; i < en - st; ++i)
			buf8[en - st - 1 - i] = mp_pn_comp0(str[st + i]);
		p = buf8;
	} else p = &str[st]; // add the original sequence
	hash64 = XXH3_64bits(p, en - st);
	if (l1->h0)
		id1 = htb_get(l1->h0, en - st, p, hash64);
	if (id1 == (mp_id_t)-1) {
		int absent;
		id1 = htb_put(l1->h1, en - st, p, hash64, &absent) + n10;
		assert(absent >= 0); // may happen when there is not enough memory
		if (absent) { // create new ID and fingerprint at level k+1
			uint64_t t;
			kom_grow(mp_fp_t, pd->buf, en - st - 1, pd->m_buf);
			if (strand >= 0) {
				for (i = 0; i < en - st; ++i)
					pd->buf[i] = f0[str[st + i]];
			} else {
				for (i = 0; i < en - st; ++i)
					pd->buf[i] = f0[mp_pn_comp0(str[en - 1 - i])];
			}
			kom_grow(mp_fp_t, l1->f1, (id1 - n10) * 2 + 1, l1->m_f1);
			t = (id1 - n10) << 1;
			l1->f1[t] = (mp_fp_t)XXH3_64bits(pd->buf, (en - st) * sizeof(mp_fp_t));
			if (strand != 0) { // if not palindrome
				mp_fp_t x = mp_pn_hash_fp(l1->f1[t]);
				l1->f1[t^1] = x + (x == l1->f1[t]); // make sure forward and revcomp get different fingerprints
			} else l1->f1[t^1] = l1->f1[t]; // if palindrome, both strands get the same fingerprint
		}
	}
	kom_grow(mp_id_t, pd->str, pd->l_str, pd->m_str);
	pd->str[pd->l_str++] = id1 << 1 | (strand < 0);
}

void mp_pn_parse0(mp_pn_buf_t *pd, uint64_t len, const uint8_t *str, const mp_fp_t *f0, mp_lvlb_t *l1)
{
	uint64_t i, j, i0 = 0, tab[25];
	pd->l_str = 0;
	if (l1->h1 == 0) l1->h1 = htb_init(2, 20);
	if (len >= 4) {
		uint64_t h[3];
		for (i = 0; i < 5; ++i)
			for (j = 0; j < 5; ++j)
				tab[i * 5 + j] = mp_pn_gap_hash0(i, j, f0);
		h[1] = tab[str[0] * 5 + str[1]];
		h[2] = tab[str[1] * 5 + str[2]];
		for (i = 3; i < len; ++i) {
			h[0] = h[1], h[1] = h[2];
			h[2] = tab[str[i-1] * 5 + str[i]];
			if (h[1] < h[0] && h[1] < h[2]) { // cut at offset i
				mp_pn_phrase0(pd, str, i0, i - 1, f0, l1);
				i0 = i - 1;
			}
		}
	} // if len<4, there is only one phrase [0,len)
	mp_pn_phrase0(pd, str, i0, len, f0, l1);
}

/********************
 * Level 1 or above *
 ********************/

#define MP_PN_PREFETCH_DIST 16

static inline const mp_fp_t *mp_pn_fptr(const mp_lvlb_t *l0, uint64_t id0)
{
	uint64_t n0 = l0->h0? l0->h0->count : 0;
	return id0>>1 < n0? &l0->f0[id0] : &l0->f1[id0 - (n0<<1)];
}

static inline uint32_t mp_pn_comp1(const mp_lvlb_t *l0, mp_id_t a)
{
	const mp_fp_t *f = mp_pn_fptr(l0, a & ~(mp_id_t)1);
	return f[0] == f[1]? a : a^1;
}

static inline uint64_t mp_pn_gap_hash1(const mp_lvlb_t *l0, uint32_t a, uint32_t b)
{
	mp_fp_t x[2];
	mp_fp_t ffa = *mp_pn_fptr(l0, a);
	mp_fp_t ffb = *mp_pn_fptr(l0, b);
	mp_fp_t fra = *mp_pn_fptr(l0, a^1);
	mp_fp_t frb = *mp_pn_fptr(l0, b^1);
	if (ffa < frb || (ffa == frb && ffb < fra))
		x[0] = ffa, x[1] = ffb;
	else
		x[0] = frb, x[1] = fra;
	return XXH3_64bits(x, sizeof(x));
}

static int mp_pn_strand1(const mp_lvlb_t *l0, uint64_t len, const uint32_t *str)
{
	uint64_t j;
	for (j = 0; j < (len + 1) >> 1; ++j) {
		mp_fp_t ffa = *mp_pn_fptr(l0, str[j]);
		mp_fp_t frb = *mp_pn_fptr(l0, str[len - 1 - j] ^ 1);
		if (ffa != frb) return ffa > frb? 1 : -1;
	}
	// all fingerprints tie; confirm with symbols in case of fingerprint collisions
	for (j = 0; j < (len + 1) >> 1; ++j)
		if (str[j] != mp_pn_comp1(l0, str[len - 1 - j]))
			return 1; // not a palindrome; keep the phrase as is
	return 0;
}

static const uint32_t *mp_pn_phrase1_hash(mp_pn_buf_t *pd, const mp_lvlb_t *l0, uint64_t st, uint64_t en, int32_t strand, uint64_t *hash)
{
	const uint32_t *p;
	if (strand < 0) { // add the revcomp
		uint64_t i, t = ((en - st) * sizeof(mp_id_t) + sizeof(mp_fp_t) - 1) / sizeof(mp_fp_t);
		mp_id_t *buf;
		kom_grow(mp_fp_t, pd->buf, t - 1, pd->m_buf);
		buf = (mp_id_t*)pd->buf;
		for (i = 0; i < en - st; ++i)
			buf[en - st - 1 - i] = mp_pn_comp1(l0, pd->str[st + i]);
		p = buf;
	} else p = &pd->str[st]; // add the original sequence
	*hash = XXH3_64bits(p, (en - st) * sizeof(mp_id_t));
	return p;
}

static void mp_pn_phrase1_ins(mp_pn_buf_t *pd, const mp_lvlb_t *l0, uint64_t st, uint64_t en, mp_lvlb_t *l1, int32_t strand, mp_id_t id1)
{ // create new ID and fingerprint at level k+1
	uint64_t i, t, n10 = l1->h0? l1->h0->count : 0;
	kom_grow(mp_fp_t, pd->buf, en - st - 1, pd->m_buf);
	if (strand >= 0) {
		for (i = 0; i < en - st; ++i)
			pd->buf[i] = *mp_pn_fptr(l0, pd->str[st + i]);
	} else {
		for (i = 0; i < en - st; ++i)
			pd->buf[i] = *mp_pn_fptr(l0, pd->str[en - 1 - i] ^ 1);
	}
	kom_grow(mp_fp_t, l1->f1, (id1 - n10) * 2 + 1, l1->m_f1);
	t = (id1 - n10) << 1;
	l1->f1[t] = (mp_fp_t)XXH3_64bits(pd->buf, (en - st) * sizeof(mp_fp_t));
	if (strand != 0) { // if not palindrome
		mp_fp_t x = mp_pn_hash_fp(l1->f1[t]);
		l1->f1[t^1] = x + (x == l1->f1[t]); // make sure forward and revcomp get different fingerprints
	} else l1->f1[t^1] = l1->f1[t]; // if palindrome, both strands get the same fingerprint
}

void mp_pn_phrase1(mp_pn_buf_t *pd, const mp_lvlb_t *l0, uint64_t st, uint64_t en, mp_lvlb_t *l1)
{
	uint64_t hash64;
	int32_t strand, absent;
	const uint32_t *p;
	mp_id_t id1 = (mp_id_t)-1, n10 = l1->h0? l1->h0->count : 0;

	assert(en > st);
	strand = mp_pn_strand1(l0, en - st, &pd->str[st]);
	p = mp_pn_phrase1_hash(pd, l0, st, en, strand, &hash64);
	if (l1->h0)
		id1 = htb_get(l1->h0, (en - st) * sizeof(mp_id_t), (const uint8_t*)p, hash64);
	if (id1 == (mp_id_t)-1) {
		id1 = htb_put(l1->h1, (en - st) * sizeof(mp_id_t), (const uint8_t*)p, hash64, &absent) + n10;
		assert(absent >= 0); // may happen when there is not enough memory
		if (absent) mp_pn_phrase1_ins(pd, l0, st, en, l1, strand, id1);
	}
	kom_grow(mp_id_t, pd->str, pd->l_str, pd->m_str);
	pd->str[pd->l_str++] = id1 << 1 | (strand < 0);
}

int64_t mp_pn_parse1(mp_pn_buf_t *pd, const mp_lvlb_t *l0, mp_lvlb_t *l1)
{
	uint64_t i, i0 = 0;
	int64_t l_str0 = pd->l_str;
	pd->l_str = 0;
	if (l1->h1 == 0) l1->h1 = htb_init(2, 20);
	if (l_str0 >= 4) {
		uint64_t h[3];
		h[1] = mp_pn_gap_hash1(l0, pd->str[0], pd->str[1]);
		h[2] = mp_pn_gap_hash1(l0, pd->str[1], pd->str[2]);
		for (i = 3; i < l_str0; ++i) {
			if (i + MP_PN_PREFETCH_DIST < l_str0)
				__builtin_prefetch(mp_pn_fptr(l0, pd->str[i + MP_PN_PREFETCH_DIST] & ~(mp_id_t)1));
			h[0] = h[1], h[1] = h[2];
			h[2] = mp_pn_gap_hash1(l0, pd->str[i-1], pd->str[i]);
			if (h[1] < h[0] && h[1] < h[2]) { // cut at offset i
				mp_pn_phrase1(pd, l0, i0, i - 1, l1);
				i0 = i - 1;
			}
		}
	} // if len<4, there is only one phrase [0,len)
	mp_pn_phrase1(pd, l0, i0, l_str0, l1);
	return pd->l_str == 1? pd->str[0] : -1;
}

/*******************
 * Level-0 batched *
 *******************/

#define MP_PN_BATCH_SIZE   32
#define MP_PN_STACK_BUF    256
#define MP_PN_P0CACHE_BITS 14
#define MP_PN_P0CACHE_SIZE (1U << MP_PN_P0CACHE_BITS)

typedef struct {
	uint32_t key; // 2-bit packed canonical ACGT sequence with leading 1-bit sentinel (len 1..15); 0 = empty
	mp_id_t id1;
} mp_pn_p0cache_t;

typedef struct {
	uint64_t st, en, out_pos, hash;
	const uint8_t *p;
	const uint8_t *cand;
	uint32_t key;
	int32_t strand, absent;
	mp_id_t id1;
} mp_pn_batch0_t;

static inline uint32_t mp_pn_p0cache_idx(uint32_t key)
{
	return (key * 2654435769U) >> (32 - MP_PN_P0CACHE_BITS);
}

static void mp_pn_phrase0_ins(mp_pn_buf_t *pd, const uint8_t *p, uint64_t len, const mp_fp_t *f0, mp_lvlb_t *l1, int32_t strand, mp_id_t id1)
{ // create new fingerprint at level 1 from already-canonical phrase p[0..len-1]
	uint64_t i, t, n10 = l1->h0? l1->h0->count : 0;
	kom_grow(mp_fp_t, pd->buf, len - 1, pd->m_buf);
	for (i = 0; i < len; ++i)
		pd->buf[i] = f0[p[i]];
	kom_grow(mp_fp_t, l1->f1, (id1 - n10) * 2 + 1, l1->m_f1);
	t = (id1 - n10) << 1;
	l1->f1[t] = (mp_fp_t)XXH3_64bits(pd->buf, len * sizeof(mp_fp_t));
	if (strand != 0) { // if not palindrome
		mp_fp_t x = mp_pn_hash_fp(l1->f1[t]);
		l1->f1[t^1] = x + (x == l1->f1[t]); // make sure forward and revcomp get different fingerprints
	} else l1->f1[t^1] = l1->f1[t]; // if palindrome, both strands get the same fingerprint
}

static void mp_pn_phrase0_batch(mp_pn_buf_t *pd, const uint8_t *str, const mp_fp_t *f0, mp_lvlb_t *l1,
                                int32_t n, mp_pn_batch0_t *b, mp_pn_p0cache_t *cache,
                                uint8_t **rc, uint64_t *m_rc, const uint8_t *rc_s)
{
	int32_t j, n_miss = 0, n_ins = 0;
	uint64_t i, tot = 0;
	const htb_map_t *h0 = l1->h0;
	htb_map_t *h1 = l1->h1;
	mp_id_t n10 = h0? h0->count : 0;
	int pref_h1 = (h1->count >= 4096);

	for (j = 0; j < n; ++j) tot += b[j].en - b[j].st;
	if (tot > *m_rc) {
		if (*rc != rc_s) free(*rc);
		*m_rc = tot + (tot >> 1) + 16;
		*rc = kom_malloc(uint8_t, *m_rc);
	}
	for (j = 0, tot = 0; j < n; ++j) {
		mp_pn_batch0_t *q = &b[j];
		uint64_t st = q->st, len = q->en - st;
		if (q->key == 0)
			q->strand = mp_pn_strand0(len, &str[st]);
		if (q->strand < 0) {
			uint8_t *c = &(*rc)[tot];
			for (i = 0; i < len; ++i)
				c[len - 1 - i] = mp_pn_comp0(str[st + i]);
			q->p = c, tot += len;
		} else q->p = &str[st];
		q->hash = XXH3_64bits(q->p, len);
		q->id1 = (mp_id_t)-1, q->absent = 0;
		if (h0) htb_prefetch_bucket(h0, q->hash);
		else if (pref_h1) htb_prefetch_bucket(h1, q->hash);
	}
	if (h0) {
		for (j = 0; j < n; ++j) {
			b[j].cand = htb_prefetch_blob_ptr(h0, b[j].hash);
			if (b[j].cand == 0 && pref_h1)
				htb_prefetch_bucket(h1, b[j].hash);
		}
		for (j = 0; j < n; ++j) {
			mp_pn_batch0_t *q = &b[j];
			uint32_t blen = (uint32_t)(q->en - q->st);
			if (q->cand == 0) {
				++n_miss;
			} else if (htb_blob_eq(q->cand, blen, q->p)) {
				q->id1 = htb_blob_id(q->cand);
			} else { // rare 32-bit hash collision
				q->id1 = htb_get(h0, blen, q->p, q->hash);
				if (q->id1 == (mp_id_t)-1) {
					++n_miss;
					if (pref_h1) htb_prefetch_bucket(h1, q->hash);
				}
			}
		}
	} else {
		n_miss = n;
	}
	if (n_miss > 0) {
		if (pref_h1) {
			for (j = 0; j < n; ++j)
				if (b[j].id1 == (mp_id_t)-1)
					b[j].cand = htb_prefetch_blob_ptr(h1, b[j].hash);
			for (j = 0; j < n; ++j) {
				mp_pn_batch0_t *q = &b[j];
				uint32_t blen;
				if (q->id1 != (mp_id_t)-1) continue;
				blen = (uint32_t)(q->en - q->st);
				if (q->cand && htb_blob_eq(q->cand, blen, q->p)) {
					q->id1 = htb_blob_id(q->cand) + n10;
				} else {
					q->id1 = htb_put(h1, blen, q->p, q->hash, &q->absent) + n10;
					assert(q->absent >= 0);
					n_ins += q->absent;
				}
			}
		} else {
			for (j = 0; j < n; ++j) {
				mp_pn_batch0_t *q = &b[j];
				if (q->id1 != (mp_id_t)-1) continue;
				q->id1 = htb_put(h1, (uint32_t)(q->en - q->st), q->p, q->hash, &q->absent) + n10;
				assert(q->absent >= 0);
				n_ins += q->absent;
			}
		}
		if (n_ins > 0) {
			for (j = 0; j < n; ++j)
				if (b[j].absent)
					mp_pn_phrase0_ins(pd, b[j].p, b[j].en - b[j].st, f0, l1, b[j].strand, b[j].id1);
		}
	}
	for (j = 0; j < n; ++j) {
		mp_pn_batch0_t *q = &b[j];
		pd->str[q->out_pos] = q->id1 << 1 | (q->strand < 0);
		if (q->key != 0) {
			uint32_t idx = mp_pn_p0cache_idx(q->key);
			cache[idx].key = q->key;
			cache[idx].id1 = q->id1;
		}
	}
}

void mp_pn_parse0_batch(mp_pn_buf_t *pd, uint64_t len, const uint8_t *str, const mp_fp_t *f0, mp_lvlb_t *l1)
{
	uint64_t i, i0 = 0, out_pos = 0, tab[25], cut_bits[64], m_rc = 512;
	uint32_t a, b0, c, d, w;
	int32_t n = 0;
	int64_t init_m;
	uint8_t rc_s[512], *rc = rc_s;
	mp_pn_p0cache_t *cache; // HL: for fast processing of short phrases
	mp_pn_batch0_t b[MP_PN_BATCH_SIZE];

	if (len < 2048) {
		mp_pn_parse0(pd, len, str, f0, l1);
		return;
	}
	pd->l_str = 0;
	if (l1->h1 == 0) l1->h1 = htb_init(2, 20);
	init_m = (int64_t)((len >> 2) + (len >> 5) + 64);
	if (init_m > pd->m_str) {
		pd->m_str = init_m;
		pd->str = kom_realloc(mp_id_t, pd->str, pd->m_str);
	}
	cache = kom_calloc(mp_pn_p0cache_t, MP_PN_P0CACHE_SIZE);
	memset(cut_bits, 0, sizeof(cut_bits));
	for (a = 0; a < 5; ++a)
		for (b0 = 0; b0 < 5; ++b0)
			tab[a * 5 + b0] = mp_pn_gap_hash0(a, b0, f0);
	for (a = 0; a < 5; ++a) // HL: cut_bits[] for faster cut query; not sure if this is necessary...
		for (b0 = 0; b0 < 5; ++b0)
			for (c = 0; c < 5; ++c) {
				uint64_t h0 = tab[a * 5 + b0], h1 = tab[b0 * 5 + c];
				if (h1 >= h0) continue;
				for (d = 0; d < 5; ++d) {
					if (h1 < tab[c * 5 + d]) {
						uint32_t k = a<<9 | b0<<6 | c<<3 | d;
						cut_bits[k>>6] |= 1ULL << (k & 63);
					}
				}
			}

	w = (uint32_t)str[0]<<6 | (uint32_t)str[1]<<3 | str[2];
	for (i = 3; i < len; ++i) {
		w = (w<<3 | str[i]) & 0xfffU;
		if (cut_bits[w>>6] >> (w & 63) & 1) { // cut at offset i - 1
			uint64_t en = i - 1, plen = en - i0; // HL: plen = phrase length
			uint32_t key = 0;
			int32_t strand = 0;
			if (__builtin_expect(out_pos >= (uint64_t)pd->m_str, 0))
				kom_grow(mp_id_t, pd->str, out_pos, pd->m_str);
			if (plen <= 15) {
				uint32_t j, fwd = 1, rev = 1, or_all = 0;
				const uint8_t *s = &str[i0];
				for (j = 0; j < (uint32_t)plen; ++j) {
					uint8_t x = s[j];
					or_all |= x;
					fwd = fwd<<2 | x;
					rev = rev<<2 | (3U - s[plen - 1 - j]);
				}
				if (or_all < 4) {
					uint32_t idx;
					key = fwd >= rev? fwd : rev;
					idx = mp_pn_p0cache_idx(key);
					if (cache[idx].key == key) {
						pd->str[out_pos++] = cache[idx].id1 << 1 | (fwd < rev);
						i0 = en;
						continue;
					}
					strand = fwd > rev? 1 : (fwd < rev? -1 : 0);
				}
			}
			b[n].st = i0, b[n].en = en, b[n].out_pos = out_pos++, b[n].key = key, b[n].strand = strand;
			if (++n == MP_PN_BATCH_SIZE) {
				mp_pn_phrase0_batch(pd, str, f0, l1, n, b, cache, &rc, &m_rc, rc_s);
				n = 0;
			}
			i0 = en;
		}
	}
	if (__builtin_expect(out_pos >= (uint64_t)pd->m_str, 0))
		kom_grow(mp_id_t, pd->str, out_pos, pd->m_str);
	b[n].st = i0, b[n].en = len, b[n].out_pos = out_pos++, b[n].key = 0, b[n].strand = 0;
	++n;
	mp_pn_phrase0_batch(pd, str, f0, l1, n, b, cache, &rc, &m_rc, rc_s);
	pd->l_str = out_pos;
	free(cache);
	if (rc != rc_s) free(rc);
}

/*******************
 * Level-1 batched *
 *******************/

typedef struct {
	uint64_t st, en, hash;
	const mp_id_t *p; // canonical phrase: in pd->str[] if on the forward strand; in a side buffer otherwise
	const uint8_t *cand; // candidate blob pointer from htb_prefetch_blob_ptr()
	int32_t strand, absent;
	mp_id_t id1;
} mp_pn_batch1_t;

static inline const mp_fp_t *mp_pn_fptr_fast(uint64_t n0, const mp_fp_t *f0, const mp_fp_t *f1, mp_id_t s)
{
	uint64_t e = s & ~(mp_id_t)1;
	return s>>1 < n0? &f0[e] : &f1[e - (n0<<1)];
}

static inline void mp_pn_load_fp(uint64_t n0, const mp_fp_t *f0, const mp_fp_t *f1, mp_id_t s, mp_fp_t *ff, mp_fp_t *fr)
{
	const mp_fp_t *fp = mp_pn_fptr_fast(n0, f0, f1, s);
	mp_fp_t a = fp[0], b = fp[1];
	*ff = s&1? b : a;
	*fr = s&1? a : b;
}

static inline uint64_t mp_pn_gap_hash1_fp(mp_fp_t ffa, mp_fp_t fra, mp_fp_t ffb, mp_fp_t frb)
{
	mp_fp_t x[2];
	if (ffa < frb || (ffa == frb && ffb < fra))
		x[0] = ffa, x[1] = ffb;
	else
		x[0] = frb, x[1] = fra;
	return XXH3_64bits(x, sizeof(x));
}

static inline int mp_pn_strand1_fp(uint64_t len, const mp_id_t *str, const mp_fp_t *fp_f, const mp_fp_t *fp_r)
{
	uint64_t j;
	for (j = 0; j < (len + 1) >> 1; ++j) {
		mp_fp_t ffa = fp_f[j];
		mp_fp_t frb = fp_r[len - 1 - j];
		if (ffa != frb) return ffa > frb? 1 : -1;
	}
	// all fingerprints tie; confirm with symbols in case of fingerprint collisions
	for (j = 0; j < (len + 1) >> 1; ++j) {
		uint64_t k = len - 1 - j;
		mp_id_t rb = fp_f[k] == fp_r[k]? str[k] : str[k] ^ 1;
		if (str[j] != rb) return 1; // not a palindrome; keep the phrase as is
	}
	return 0;
}

static void mp_pn_phrase1_ins_fp(mp_pn_buf_t *pd, uint64_t len, const mp_fp_t *fp_f, const mp_fp_t *fp_r, mp_lvlb_t *l1, int32_t strand, mp_id_t id1)
{ // create new ID and fingerprint at level k+1
	uint64_t t, n10 = l1->h0? l1->h0->count : 0;
	const mp_fp_t *src;
	if (strand >= 0) {
		src = fp_f;
	} else {
		uint64_t i;
		kom_grow(mp_fp_t, pd->buf, len - 1, pd->m_buf);
		for (i = 0; i < len; ++i)
			pd->buf[i] = fp_r[len - 1 - i];
		src = pd->buf;
	}
	kom_grow(mp_fp_t, l1->f1, (id1 - n10) * 2 + 1, l1->m_f1);
	t = (id1 - n10) << 1;
	l1->f1[t] = (mp_fp_t)XXH3_64bits(src, len * sizeof(mp_fp_t));
	if (strand != 0) { // if not palindrome
		mp_fp_t x = mp_pn_hash_fp(l1->f1[t]);
		l1->f1[t^1] = x + (x == l1->f1[t]); // make sure forward and revcomp get different fingerprints
	} else l1->f1[t^1] = l1->f1[t]; // if palindrome, both strands get the same fingerprint
}

static void mp_pn_grow_fp_slow(mp_fp_t **fp_f, mp_fp_t **fp_r, uint64_t *m_fp, uint64_t k, const mp_fp_t *fp_f_s, const mp_fp_t *fp_r_s)
{
	uint64_t old_m = *m_fp, new_m = k + 1;
	new_m += (new_m >> 1) + 16;
	if (*fp_f == fp_f_s) {
		*fp_f = kom_malloc(mp_fp_t, new_m);
		*fp_r = kom_malloc(mp_fp_t, new_m);
		memcpy(*fp_f, fp_f_s, old_m * sizeof(mp_fp_t));
		memcpy(*fp_r, fp_r_s, old_m * sizeof(mp_fp_t));
	} else {
		*fp_f = kom_realloc(mp_fp_t, *fp_f, new_m);
		*fp_r = kom_realloc(mp_fp_t, *fp_r, new_m);
	}
	*m_fp = new_m;
}

static inline void mp_pn_grow_fp(mp_fp_t **fp_f, mp_fp_t **fp_r, uint64_t *m_fp, uint64_t k, const mp_fp_t *fp_f_s, const mp_fp_t *fp_r_s)
{
	if (__builtin_expect(k >= *m_fp, 0))
		mp_pn_grow_fp_slow(fp_f, fp_r, m_fp, k, fp_f_s, fp_r_s);
}

// Take n phrases through each stage together, such that a prefetch has time to arrive before its data are used.
// New IDs are assigned in one loop in phrase order, so the result is identical to calling mp_pn_phrase1() n times.
static void mp_pn_phrase1_batch(mp_pn_buf_t *pd, mp_lvlb_t *l1, int32_t n, mp_pn_batch1_t *b, uint64_t batch_st,
                                const mp_fp_t *fp_f, const mp_fp_t *fp_r, mp_id_t **rc, uint64_t *m_rc, const mp_id_t *rc_s)
{
	int32_t j, n_miss = 0, n_ins = 0;
	uint64_t i, tot = b[n - 1].en - b[0].st;
	mp_id_t n10 = l1->h0? l1->h0->count : 0;
	const htb_map_t *h0 = l1->h0;
	htb_map_t *h1 = l1->h1;
	int pref_h1 = (h1->count >= 4096);

	if (tot > *m_rc) { // enough even if every phrase is on the reverse strand
		if (*rc != rc_s) free(*rc);
		*m_rc = tot + (tot >> 1) + 16;
		*rc = kom_malloc(mp_id_t, *m_rc);
	}
	for (j = 0, tot = 0; j < n; ++j) { // strand, hash and the first prefetch using cached fingerprints
		mp_pn_batch1_t *q = &b[j];
		uint64_t st = q->st, len = q->en - st;
		const mp_fp_t *f_st = &fp_f[st - batch_st];
		const mp_fp_t *r_st = &fp_r[st - batch_st];
		q->strand = mp_pn_strand1_fp(len, &pd->str[st], f_st, r_st);
		if (q->strand < 0) { // keep the revcomp in rc[]; pd->buf is shared by all phrases and can't hold it
			mp_id_t *c = &(*rc)[tot];
			for (i = 0; i < len; ++i) {
				mp_id_t a = pd->str[st + i];
				c[len - 1 - i] = f_st[i] == r_st[i]? a : a ^ 1;
			}
			q->p = c, tot += len;
		} else q->p = &pd->str[st]; // pd->str[] is not overwritten until the whole batch is done
		q->hash = XXH3_64bits(q->p, len * sizeof(mp_id_t));
		q->id1 = (mp_id_t)-1, q->absent = 0;
		if (h0) htb_prefetch_bucket(h0, q->hash);
		else if (pref_h1) htb_prefetch_bucket(h1, q->hash);
	}
	if (h0) { // look up the frozen global table
		for (j = 0; j < n; ++j) {
			b[j].cand = htb_prefetch_blob_ptr(h0, b[j].hash);
			if (b[j].cand == 0 && pref_h1)
				htb_prefetch_bucket(h1, b[j].hash);
		}
		for (j = 0; j < n; ++j) {
			mp_pn_batch1_t *q = &b[j];
			uint32_t blen = (uint32_t)((q->en - q->st) * sizeof(mp_id_t));
			if (q->cand == 0) {
				++n_miss;
			} else if (htb_blob_eq(q->cand, blen, q->p)) {
				q->id1 = htb_blob_id(q->cand);
			} else { // rare 32-bit hash collision
				q->id1 = htb_get(h0, blen, q->p, q->hash);
				if (q->id1 == (mp_id_t)-1) {
					++n_miss;
					if (pref_h1) htb_prefetch_bucket(h1, q->hash);
				}
			}
		}
	} else {
		n_miss = n;
	}
	if (n_miss > 0) {
		if (pref_h1) {
			for (j = 0; j < n; ++j)
				if (b[j].id1 == (mp_id_t)-1)
					b[j].cand = htb_prefetch_blob_ptr(h1, b[j].hash);
			for (j = 0; j < n; ++j) { // insert in phrase order
				mp_pn_batch1_t *q = &b[j];
				uint32_t blen;
				if (q->id1 != (mp_id_t)-1) continue;
				blen = (uint32_t)((q->en - q->st) * sizeof(mp_id_t));
				if (q->cand && htb_blob_eq(q->cand, blen, q->p)) {
					q->id1 = htb_blob_id(q->cand) + n10;
				} else {
					q->id1 = htb_put(h1, blen, q->p, q->hash, &q->absent) + n10;
					assert(q->absent >= 0); // may happen when there is not enough memory
					n_ins += q->absent;
				}
			}
		} else {
			for (j = 0; j < n; ++j) {
				mp_pn_batch1_t *q = &b[j];
				if (q->id1 != (mp_id_t)-1) continue;
				q->id1 = htb_put(h1, (uint32_t)((q->en - q->st) * sizeof(mp_id_t)), q->p, q->hash, &q->absent) + n10;
				assert(q->absent >= 0);
				n_ins += q->absent;
			}
		}
		if (n_ins > 0) {
			for (j = 0; j < n; ++j) {
				if (b[j].absent) {
					uint64_t off = b[j].st - batch_st;
					mp_pn_phrase1_ins_fp(pd, b[j].en - b[j].st, &fp_f[off], &fp_r[off], l1, b[j].strand, b[j].id1);
				}
			}
		}
	}
	for (j = 0; j < n; ++j) // write in place: pd->l_str <= b[j].st < l_str0 <= pd->m_str
		pd->str[pd->l_str++] = b[j].id1 << 1 | (b[j].strand < 0);
}

int64_t mp_pn_parse1_batch(mp_pn_buf_t *pd, const mp_lvlb_t *l0, mp_lvlb_t *l1)
{
	uint64_t i, i0 = 0, batch_st = 0;
	uint64_t m_rc = MP_PN_STACK_BUF, m_fp = MP_PN_STACK_BUF;
	int64_t l_str0 = pd->l_str;
	int32_t n = 0;
	const uint64_t n0 = l0->h0? l0->h0->count : 0;
	const mp_fp_t * const f0 = l0->f0;
	const mp_fp_t * const f1 = l0->f1;
	mp_id_t rc_s[MP_PN_STACK_BUF], *rc = rc_s;
	mp_fp_t fp_f_s[MP_PN_STACK_BUF], fp_r_s[MP_PN_STACK_BUF];
	mp_fp_t *fp_f = fp_f_s, *fp_r = fp_r_s;
	mp_pn_batch1_t b[MP_PN_BATCH_SIZE];

	pd->l_str = 0;
	if (l1->h1 == 0) l1->h1 = htb_init(2, 20);
	if (l_str0 >= 4) {
		uint64_t h[3];
		mp_fp_t ffa, fra, ffb, frb;
		uint64_t pre_end = (uint64_t)l_str0 < MP_PN_PREFETCH_DIST? (uint64_t)l_str0 : MP_PN_PREFETCH_DIST;
		uint64_t loop_end = (uint64_t)l_str0 > MP_PN_PREFETCH_DIST + 3? (uint64_t)l_str0 - MP_PN_PREFETCH_DIST : 3;
		for (i = 0; i < pre_end; ++i)
			__builtin_prefetch(mp_pn_fptr_fast(n0, f0, f1, pd->str[i]));
		mp_pn_load_fp(n0, f0, f1, pd->str[0], &fp_f[0], &fp_r[0]);
		mp_pn_load_fp(n0, f0, f1, pd->str[1], &fp_f[1], &fp_r[1]);
		mp_pn_load_fp(n0, f0, f1, pd->str[2], &fp_f[2], &fp_r[2]);
		h[1] = mp_pn_gap_hash1_fp(fp_f[0], fp_r[0], fp_f[1], fp_r[1]);
		h[2] = mp_pn_gap_hash1_fp(fp_f[1], fp_r[1], fp_f[2], fp_r[2]);
		ffa = fp_f[2], fra = fp_r[2];
		for (i = 3; i < loop_end; ++i) {
			uint64_t k = i - batch_st;
			__builtin_prefetch(mp_pn_fptr_fast(n0, f0, f1, pd->str[i + MP_PN_PREFETCH_DIST]));
			mp_pn_grow_fp(&fp_f, &fp_r, &m_fp, k, fp_f_s, fp_r_s);
			mp_pn_load_fp(n0, f0, f1, pd->str[i], &ffb, &frb);
			fp_f[k] = ffb, fp_r[k] = frb;
			h[0] = h[1], h[1] = h[2];
			h[2] = mp_pn_gap_hash1_fp(ffa, fra, ffb, frb);
			ffa = ffb, fra = frb;
			if (h[1] < h[0] && h[1] < h[2]) { // cut at offset i - 1
				b[n].st = i0, b[n++].en = i - 1;
				i0 = i - 1;
				if (n == MP_PN_BATCH_SIZE) {
					mp_pn_phrase1_batch(pd, l1, n, b, batch_st, fp_f, fp_r, &rc, &m_rc, rc_s);
					fp_f[0] = fp_f[k - 1], fp_r[0] = fp_r[k - 1];
					fp_f[1] = ffb,         fp_r[1] = frb;
					batch_st = i - 1;
					n = 0;
				}
			}
		}
		for (; i < (uint64_t)l_str0; ++i) {
			uint64_t k = i - batch_st;
			mp_pn_grow_fp(&fp_f, &fp_r, &m_fp, k, fp_f_s, fp_r_s);
			mp_pn_load_fp(n0, f0, f1, pd->str[i], &ffb, &frb);
			fp_f[k] = ffb, fp_r[k] = frb;
			h[0] = h[1], h[1] = h[2];
			h[2] = mp_pn_gap_hash1_fp(ffa, fra, ffb, frb);
			ffa = ffb, fra = frb;
			if (h[1] < h[0] && h[1] < h[2]) { // cut at offset i - 1
				b[n].st = i0, b[n++].en = i - 1;
				i0 = i - 1;
				if (n == MP_PN_BATCH_SIZE) {
					mp_pn_phrase1_batch(pd, l1, n, b, batch_st, fp_f, fp_r, &rc, &m_rc, rc_s);
					fp_f[0] = fp_f[k - 1], fp_r[0] = fp_r[k - 1];
					fp_f[1] = ffb,         fp_r[1] = frb;
					batch_st = i - 1;
					n = 0;
				}
			}
		}
	} else { // if len<4, there is only one phrase [0,len)
		for (i = 0; i < (uint64_t)l_str0; ++i)
			mp_pn_load_fp(n0, f0, f1, pd->str[i], &fp_f[i], &fp_r[i]);
	}
	b[n].st = i0, b[n++].en = l_str0;
	mp_pn_phrase1_batch(pd, l1, n, b, batch_st, fp_f, fp_r, &rc, &m_rc, rc_s);
	if (rc != rc_s) free(rc);
	if (fp_f != fp_f_s) { free(fp_f); free(fp_r); }
	return pd->l_str == 1? pd->str[0] : -1;
}

/**************
 * All levels *
 **************/

uint64_t mp_pn_parse(int32_t n_lvl, mp_lvlb_t *lvl, uint64_t len, const uint8_t *str)
{
	mp_pn_buf_t pd;
	mp_fp_t f0[5];
	int32_t i = 1;
	mp_id_t id_last;
	if (len < 1) return (uint64_t)-1;
	assert(n_lvl > 0);
	mp_gen_fp0(5, f0);
	memset(&pd, 0, sizeof(pd));
	mp_pn_parse0_batch(&pd, len, str, f0, &lvl[1]);
	if (pd.l_str > 1) {
		for (i = 2; i < n_lvl; ++i) {
			mp_pn_parse1_batch(&pd, &lvl[i-1], &lvl[i]);
			if (pd.l_str == 1) break;
		}
	}
	assert(pd.l_str == 1);
	id_last = pd.str[0];
	free(pd.buf); free(pd.str);
	return (uint64_t)id_last<<8 | i;
}
