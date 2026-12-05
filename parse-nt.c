#include <stdlib.h>
#include <assert.h>
#include <string.h>
#include "mppriv.h"
#include "kommon.h"
#include "xxh-lite.h"

static inline uint64_t mp_pn_hash64(uint64_t x)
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

static inline uint64_t mp_pn_gap_hash0(uint8_t fa, uint8_t fb, const uint64_t *f)
{
	uint8_t ra = mp_pn_comp0(fa);
	uint8_t rb = mp_pn_comp0(fb);
	uint64_t x[2];
	if (fa < rb || (fa == rb && fb < ra))
		x[0] = f[fa], x[1] = f[fb];
	else
		x[0] = f[rb], x[1] = f[ra];
	return XXH3_64bits(x, 16);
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

void mp_pn_phrase0(mp_pn_buf_t *pd, const uint8_t *str, uint64_t st, uint64_t en, const uint64_t *f0, mp_lvlb_t *l1)
{
	uint64_t i, hash64;
	int32_t strand;
	const uint8_t *p;
	mp_id_t id1 = (mp_id_t)-1, n10 = l1->h0? l1->h0->count : 0;

	assert(en > st);
	strand = mp_pn_strand0(en - st, &str[st]);
	if (strand < 0) { // add the revcomp
		uint64_t t = (en - st + 7) >> 3;
		uint8_t *buf8;
		kom_grow(uint64_t, pd->buf, t - 1, pd->m_buf);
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
			kom_grow(uint64_t, pd->buf, en - st - 1, pd->m_buf);
			if (strand >= 0) {
				for (i = 0; i < en - st; ++i)
					pd->buf[i] = f0[str[st + i]];
			} else {
				for (i = 0; i < en - st; ++i)
					pd->buf[i] = f0[mp_pn_comp0(str[en - 1 - i])];
			}
			kom_grow(uint64_t, l1->f1, (id1 - n10) * 2 + 1, l1->m_f1);
			t = (id1 - n10) << 1;
			l1->f1[t] = XXH3_64bits(pd->buf, (en - st) * 8);
			if (strand != 0) { // if not palindrome
				uint64_t x = mp_pn_hash64(l1->f1[t]);
				l1->f1[t^1] = x + (x == l1->f1[t]); // make sure forward and revcomp get different fingerprints
			} else l1->f1[t^1] = l1->f1[t]; // if palindrome, both strands get the same fingerprint
		}
	}
	kom_grow(mp_id_t, pd->str, pd->l_str, pd->m_str);
	pd->str[pd->l_str++] = id1 << 1 | (strand < 0);
}

void mp_pn_parse0(mp_pn_buf_t *pd, uint64_t len, const uint8_t *str, const uint64_t *f0, mp_lvlb_t *l1)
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

static inline const uint64_t *mp_pn_fptr(const mp_lvlb_t *l0, uint64_t id0)
{
	uint64_t n0 = l0->h0? l0->h0->count : 0;
	return id0>>1 < n0? &l0->f0[id0] : &l0->f1[id0 - (n0<<1)];
}

static inline uint32_t mp_pn_comp1(const mp_lvlb_t *l0, mp_id_t a)
{
	const uint64_t *f = mp_pn_fptr(l0, a & ~(mp_id_t)1);
	return f[0] == f[1]? a : a^1;
}

static inline uint64_t mp_pn_gap_hash1(const mp_lvlb_t *l0, uint32_t a, uint32_t b)
{
	uint64_t x[2];
	uint64_t ffa = *mp_pn_fptr(l0, a);
	uint64_t ffb = *mp_pn_fptr(l0, b);
	uint64_t fra = *mp_pn_fptr(l0, a^1);
	uint64_t frb = *mp_pn_fptr(l0, b^1);
	if (ffa < frb || (ffa == frb && ffb < fra))
		x[0] = ffa, x[1] = ffb;
	else
		x[0] = frb, x[1] = fra;
	return XXH3_64bits(x, 16);
}

static int mp_pn_strand1(const mp_lvlb_t *l0, uint64_t len, const uint32_t *str)
{
	uint64_t j;
	for (j = 0; j < (len + 1) >> 1; ++j) {
		uint64_t ffa = *mp_pn_fptr(l0, str[j]);
		uint64_t frb = *mp_pn_fptr(l0, str[len - 1 - j] ^ 1);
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
		uint64_t i, t = (en - st + 1) >> 1; // TODO: this assumes mp_id_t is uint32_t
		mp_id_t *buf;
		kom_grow(uint64_t, pd->buf, t - 1, pd->m_buf);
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
	kom_grow(uint64_t, pd->buf, en - st - 1, pd->m_buf);
	if (strand >= 0) {
		for (i = 0; i < en - st; ++i)
			pd->buf[i] = *mp_pn_fptr(l0, pd->str[st + i]);
	} else {
		for (i = 0; i < en - st; ++i)
			pd->buf[i] = *mp_pn_fptr(l0, mp_pn_comp1(l0, pd->str[en - 1 - i]));
	}
	kom_grow(uint64_t, l1->f1, (id1 - n10) * 2 + 1, l1->m_f1);
	t = (id1 - n10) << 1;
	l1->f1[t] = XXH3_64bits(pd->buf, (en - st) * 8);
	if (strand != 0) { // if not palindrome
		uint64_t x = mp_pn_hash64(l1->f1[t]);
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
 * Level-1 batched *
 *******************/

#define MP_PN_QUEUE_SIZE 8 // MUST BE power of 2

typedef struct {
	int32_t step, strand;
	uint64_t i, hash, id1, m_p;
	uint32_t *p;
} tq_elem_t;

typedef struct { // a simplified version of kdq
	int32_t front, count;
	tq_elem_t a[MP_PN_QUEUE_SIZE];
} tiny_queue_t;

static inline void tq_push(tiny_queue_t *q, tq_elem_t x)
{
	q->a[((q->count++) + q->front) & (MP_PN_QUEUE_SIZE - 1)] = x;
}

static inline tq_elem_t tq_shift(tiny_queue_t *q)
{
	tq_elem_t x;
	x = q->a[q->front++];
	q->front &= MP_PN_QUEUE_SIZE - 1;
	--q->count;
	return x;
}

int64_t mp_pn_parse1_batch(mp_pn_buf_t *pd, const mp_lvlb_t *l0, mp_lvlb_t *l1)
{
	uint64_t i, i0 = 0, k;
	int64_t l_str0 = pd->l_str, n_a = 0, m_a = 0;
	mp128_t *a = 0, *p;
	tiny_queue_t q;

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
				kom_grow(mp128_t, a, n_a, m_a);
				p = &a[n_a++];
				p->x = i0, p->y = i - 1;
				i0 = i - 1;
			}
		}
	} // if len<4, there is only one phrase [0,len)
	kom_grow(mp128_t, a, n_a, m_a);
	p = &a[n_a++];
	p->x = i0, p->y = l_str0;

	memset(&q, 0, sizeof(q));
	for (i = 0; i < MP_PN_QUEUE_SIZE && i < n_a; ++i) {
		tq_elem_t x;
		x.i = i, x.step = 0, x.p = 0, x.m_p = 0;
		tq_push(&q, x);
	}
	k = i;
	while (q.count > 0) {
		tq_elem_t x = tq_shift(&q);
		uint64_t st = a[x.i].x, en = a[x.i].y;
		if (x.step == 0) {
			const uint32_t *p;
			x.strand = mp_pn_strand1(l0, en - st, &pd->str[st]);
			p = mp_pn_phrase1_hash(pd, l0, st, en, x.strand, &x.hash);
			kom_grow(uint32_t, x.p, en - st - 1, x.m_p);
			memcpy(x.p, p, (en - st) * 4);
			if (l1->h0) {
				htb_prefetch_bucket(l1->h0, x.hash);
				x.step = 1;
			} else x.step = 3;
		} else if (x.step == 1) {
			htb_prefetch_blob(l1->h0, x.hash);
			x.step = 2;
		} else if (x.step == 2) {
			x.id1 = htb_get(l1->h0, (en - st) * sizeof(mp_id_t), (const uint8_t*)x.p, x.hash);
			x.step = x.id1 == (mp_id_t)-1? 3 : 7;
		} else if (x.step == 3) {
			htb_prefetch_bucket(l1->h1, x.hash);
			x.step = 4;
		} else if (x.step == 4) {
			htb_prefetch_blob(l1->h1, x.hash);
			x.step = 5;
		} else if (x.step == 5) {
			int32_t absent;
			mp_id_t n10 = l1->h0? l1->h0->count : 0;
			x.id1 = htb_put(l1->h1, (en - st) * sizeof(mp_id_t), (const uint8_t*)x.p, x.hash, &absent) + n10;
			if (absent) {
				if (x.strand > 0) {
					for (i = 0; i < en - st; ++i)
						__builtin_prefetch(mp_pn_fptr(l0, pd->str[st + i]));
				} else {
					for (i = 0; i < en - st; ++i)
						__builtin_prefetch(mp_pn_fptr(l0, mp_pn_comp1(l0, pd->str[en - 1 - i])));
				}
				x.step = 6;
			} else x.step = 7;
		} else if (x.step == 6) {
			mp_pn_phrase1_ins(pd, l0, st, en, l1, x.strand, x.id1);
			x.step = 7;
		} else if (x.step == 7) {
			a[x.i].y = x.id1 << 1 | (x.strand < 0);
			if (k >= n_a) { free(x.p); continue; }
			x.i = k++, x.step = 0;
		}
		tq_push(&q, x);
	}
	pd->l_str = n_a;
	kom_grow(mp_id_t, pd->str, pd->l_str - 1, pd->m_str);
	for (i = 0; i < n_a; ++i)
		pd->str[i] = a[i].y;
	free(a);
	return pd->l_str == 1? pd->str[0] : -1;
}

/**************
 * All levels *
 **************/

uint64_t mp_pn_parse(int32_t n_lvl, mp_lvlb_t *lvl, uint64_t len, const uint8_t *str)
{
	mp_pn_buf_t pd;
	uint64_t f0[5];
	int32_t i = 1;
	mp_id_t id_last;
	if (len < 1) return (uint64_t)-1;
	assert(n_lvl > 0);
	mp_gen_fp0(5, f0);
	memset(&pd, 0, sizeof(pd));
	mp_pn_parse0(&pd, len, str, f0, &lvl[1]);
	if (pd.l_str > 1) {
		for (i = 2; i < n_lvl; ++i) {
			mp_pn_parse1(&pd, &lvl[i-1], &lvl[i]);
			if (pd.l_str == 1) break;
		}
	}
	assert(pd.l_str == 1);
	id_last = pd.str[0];
	free(pd.buf); free(pd.str);
	return (uint64_t)id_last<<8 | i;
}
