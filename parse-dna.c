#include <stdlib.h>
#include <assert.h>
#include "mppriv.h"
#include "bytesmap.h"
#include "kommon.h"
#include "xxh-lite.h"

typedef uint32_t mp_id_t;

typedef struct {
	uint64_t n00; // number of IDs at level k
	const uint64_t *f00; // global id->fingerprint table at level k
	const uint64_t *f01; // local id->fingerprint table at level k
	const htb_t *h10; // global phrase->id table at level k+1
	htb_t *h11; // local phrase->id table at level k+1
	int64_t m_f11;
	uint64_t *f11; // local id->fingerprint table at level k+1
	int64_t n_s1, m_s1;
	mp_id_t *s1; // id string at level k+1
	int64_t m_buf;
	uint64_t *buf;
} mp_pd_t;

static inline uint64_t mp_pd_hash64(uint64_t x)
{
	x ^= x >> 30;
	x *= 0xbf58476d1ce4e5b9ULL;
	x ^= x >> 27;
	x *= 0x94d049bb133111ebULL;
	x ^= x >> 31;
	return x;
}

/***********
 * Level 0 *
 ***********/

static inline uint8_t mp_pd_comp0(uint8_t a)
{
	return a >= 1 && a <= 4? 5 - a : a;
}

static inline uint64_t mp_pd_gap_hash0(uint8_t fa, uint8_t fb, const uint64_t *f)
{
	uint8_t ra = mp_pd_comp0(fa);
	uint8_t rb = mp_pd_comp0(fb);
	uint64_t x[2];
	if (fa < rb || (fa == rb && fb < ra))
		x[0] = f[fa], x[1] = f[fb];
	else
		x[0] = f[rb], x[1] = f[ra];
	return XXH3_64bits(x, 16);
}

static int32_t mp_pd_strand0(uint64_t l0, const uint8_t *s0)
{
	uint64_t j;
	for (j = 0; j < (l0 + 1) >> 1; ++j) {
		uint8_t a = s0[j], b = s0[l0 - 1 - j];
		b = mp_pd_comp0(b);
		if (a != b) return a > b? 1 : -1;
	}
	return 0;
}

static void mp_pd_phrase0(mp_pd_t *pd, const uint8_t *s0, uint64_t st, uint64_t en)
{
	uint64_t i, hash64;
	int32_t strand;
	const uint8_t *p;
	mp_id_t id1 = (mp_id_t)-1, n10 = pd->h10? pd->h10->count : 0;

	assert(en > st);
	strand = mp_pd_strand0(en - st, &s0[st]);
	if (strand < 0) { // add the revcomp
		uint64_t t = (en - st + 7) >> 3;
		uint8_t *buf8;
		kom_grow(uint64_t, pd->buf, t - 1, pd->m_buf);
		buf8 = (uint8_t*)pd->buf;
		for (i = 0; i < en - st; ++i)
			buf8[en - st - 1 - i] = mp_pd_comp0(s0[st + i]);
		p = buf8;
	} else p = &s0[st]; // add the original sequence
	hash64 = XXH3_64bits(p, en - st);
	if (pd->h10)
		id1 = htb_get(pd->h10, en - st, p, hash64);
	if (id1 == (mp_id_t)-1) {
		int absent;
		id1 = htb_put(pd->h11, en - st, p, hash64, &absent) + n10;
		assert(absent >= 0); // may happen when there is not enough memory
		if (absent) { // create new ID and fingerprint at level k+1
			uint64_t t;
			kom_grow(uint64_t, pd->buf, en - st - 1, pd->m_buf);
			if (strand >= 0) {
				for (i = 0; i < en - st; ++i)
					pd->buf[i] = pd->f00[s0[st + i]];
			} else {
				for (i = 0; i < en - st; ++i)
					pd->buf[i] = pd->f00[mp_pd_comp0(s0[en - 1 - i])];
			}
			kom_grow(uint64_t, pd->f11, (id1 - n10) * 2 + 1, pd->m_f11);
			t = (id1 - n10) << 1;
			pd->f11[t] = XXH3_64bits(pd->buf, (en - st) * 8);
			if (strand != 0) { // if not palindrome
				uint64_t x = mp_pd_hash64(pd->f11[t]);
				pd->f11[t^1] = x + (x == pd->f11[t]); // make sure forward and revcomp get different fingerprints
			} else pd->f11[t^1] = pd->f11[t]; // if palindrome, both strands get the same fingerprint
		}
	}
	kom_grow(mp_id_t, pd->s1, pd->n_s1, pd->m_s1);
	pd->s1[pd->n_s1++] = id1 << 1 | (strand < 0);
}

void mp_pd_parse0(mp_pd_t *pd, uint64_t l0, const uint8_t *s0)
{
	uint64_t i, i0 = 0;
	pd->n_s1 = 0;
	if (l0 >= 4) {
		uint64_t h[3];
		h[1] = mp_pd_gap_hash0(s0[0], s0[1], pd->f00);
		h[2] = mp_pd_gap_hash0(s0[1], s0[2], pd->f00);
		for (i = 3; i < l0; ++i) {
			h[0] = h[1], h[1] = h[2];
			h[2] = mp_pd_gap_hash0(s0[i-1], s0[i], pd->f00); // TODO: we can skip homopolymer runs; probably negligible in practice
			if (h[1] < h[0] && h[1] < h[2]) { // cut at offset i
				mp_pd_phrase0(pd, s0, i0, i - 1);
				i0 = i - 1;
			}
		}
	} // if len<4, there is only one phrase [0,len)
	mp_pd_phrase0(pd, s0, i0, l0);
}

/********************
 * Level 1 or above *
 ********************/

static inline const uint64_t *mp_pd_fptr(mp_id_t n00, const uint64_t *f00, const uint64_t *f01, uint64_t id0)
{
	return id0>>1 < n00? &f00[id0] : &f01[id0 - (n00<<1)];
}

static inline uint32_t mp_pd_comp1(mp_id_t a, mp_id_t n00, const uint64_t *f00, const uint64_t *f01)
{
	const uint64_t *f = mp_pd_fptr(n00, f00, f01, a & ~(mp_id_t)1);
	return f[0] == f[1]? a : a^1;
}

static inline uint64_t mp_pd_gap_hash1(uint32_t a, uint32_t b, uint64_t n00, const uint64_t *f00, const uint64_t *f01)
{
	uint64_t x[2];
	uint64_t ffa = *mp_pd_fptr(n00, f00, f01, a);
	uint64_t ffb = *mp_pd_fptr(n00, f00, f01, b);
	uint64_t fra = *mp_pd_fptr(n00, f00, f01, a^1);
	uint64_t frb = *mp_pd_fptr(n00, f00, f01, b^1);
	if (ffa < frb || (ffa == frb && ffb < fra))
		x[0] = ffa, x[1] = ffb;
	else
		x[0] = frb, x[1] = fra;
	return XXH3_64bits(x, 16);
}

static int mp_pd_strand1(uint64_t l0, const uint32_t *s0, uint64_t n00, const uint64_t *f00, const uint64_t *f01)
{
	uint64_t j;
	for (j = 0; j < (l0 + 1) >> 1; ++j) {
		uint64_t ffa = *mp_pd_fptr(n00, f00, f01, s0[j]);
		uint64_t frb = *mp_pd_fptr(n00, f00, f01, s0[l0 - 1 - j] ^ 1);
		if (ffa != frb) return ffa > frb? 1 : -1;
	}
	return 0;
}

static void mp_pd_phrase1(mp_pd_t *pd, const uint32_t *s0, uint64_t st, uint64_t en)
{
	uint64_t i, hash64;
	int32_t strand;
	const uint32_t *p;
	mp_id_t id1 = (mp_id_t)-1, n10 = pd->h10? pd->h10->count : 0;

	assert(en > st);
	strand = mp_pd_strand1(en - st, &s0[st], pd->n00, pd->f00, pd->f01);
	if (strand < 0) { // add the revcomp
		uint64_t t = (en - st + 1) >> 1; // TODO: this assumes mp_id_t is uint32_t
		mp_id_t *buf;
		kom_grow(uint64_t, pd->buf, t - 1, pd->m_buf);
		buf = (mp_id_t*)pd->buf;
		for (i = 0; i < en - st; ++i)
			buf[en - st - 1 - i] = mp_pd_comp1(s0[st + i], pd->n00, pd->f00, pd->f01);
		p = buf;
	} else p = &s0[st]; // add the original sequence
	hash64 = XXH3_64bits(p, (en - st) * sizeof(mp_id_t));
	if (pd->h10)
		id1 = htb_get(pd->h10, (en - st) * sizeof(mp_id_t), (const uint8_t*)p, hash64);
	if (id1 == (mp_id_t)-1) {
		int absent;
		id1 = htb_put(pd->h11, (en - st) * sizeof(mp_id_t), (const uint8_t*)p, hash64, &absent) + n10;
		assert(absent >= 0); // may happen when there is not enough memory
		if (absent) { // create new ID and fingerprint at level k+1
			uint64_t t;
			kom_grow(uint64_t, pd->buf, en - st - 1, pd->m_buf);
			if (strand >= 0) {
				for (i = 0; i < en - st; ++i)
					pd->buf[i] = *mp_pd_fptr(pd->n00, pd->f00, pd->f01, s0[st + i]);
			} else {
				for (i = 0; i < en - st; ++i)
					pd->buf[i] = *mp_pd_fptr(pd->n00, pd->f00, pd->f01, mp_pd_comp1(s0[en - 1 - i], pd->n00, pd->f00, pd->f01));
			}
			kom_grow(uint64_t, pd->f11, (id1 - n10) * 2 + 1, pd->m_f11);
			t = (id1 - n10) << 1;
			pd->f11[t] = XXH3_64bits(pd->buf, (en - st) * 8);
			if (strand != 0) { // if not palindrome
				uint64_t x = mp_pd_hash64(pd->f11[t]);
				pd->f11[t^1] = x + (x == pd->f11[t]); // make sure forward and revcomp get different fingerprints
			} else pd->f11[t^1] = pd->f11[t]; // if palindrome, both strands get the same fingerprint
		}
	}
	kom_grow(mp_id_t, pd->s1, pd->n_s1, pd->m_s1);
	pd->s1[pd->n_s1++] = id1 << 1 | (strand < 0);
}

void mp_pd_parse1(mp_pd_t *pd, uint64_t l0, const uint32_t *s0)
{
	uint64_t i, i0 = 0;
	pd->n_s1 = 0;
	if (l0 >= 4) {
		uint64_t h[3];
		h[1] = mp_pd_gap_hash1(s0[0], s0[1], pd->n00, pd->f00, pd->f01);
		h[2] = mp_pd_gap_hash1(s0[1], s0[2], pd->n00, pd->f00, pd->f01);
		for (i = 3; i < l0; ++i) {
			h[0] = h[1], h[1] = h[2];
			h[2] = mp_pd_gap_hash1(s0[i-1], s0[i], pd->n00, pd->f00, pd->f01);
			if (h[1] < h[0] && h[1] < h[2]) { // cut at offset i
				mp_pd_phrase1(pd, s0, i0, i - 1);
				i0 = i - 1;
			}
		}
	} // if len<4, there is only one phrase [0,len)
	mp_pd_phrase1(pd, s0, i0, l0);
}
