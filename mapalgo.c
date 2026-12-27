#include <assert.h>
#include "mppriv.h"
#include "kommon.h"
#include "ksort.h"

#define hit_key(a) ((a).key)
KRADIX_SORT_INIT(mp_hit, mp_hit_t, hit_key, 8)

#define hit_te(a) ((a).te)
KRADIX_SORT_INIT(mp_te, mp_hit_t, hit_te, 8)

/********************
 * Index processing *
 ********************/

uint64_t *mp_map_index_seed(const mp_upidx_t *g, int32_t seed_pre)
{
	uint64_t s, t, *seed_idx;
	int32_t shift = 64 - seed_pre;
	assert(seed_pre >= 1 && seed_pre <= 30);
	seed_idx = kom_calloc(uint64_t, 1ULL<<seed_pre);
	for (t = 1, s = 0; t <= g->n_seed; ++t) { // build seed_idx
		if (t == g->n_seed || g->seed[s].x>>shift != g->seed[t].x>>shift) {
			seed_idx[g->seed[s].x>>shift] = s << 32 | (t - s);
			s = t;
		}
	}
	return seed_idx;
}

mp_midx_t *mp_map_index_load(const char *fn, int32_t seed_pre)
{
	mp_midx_t *g2;
	mp_upidx_t *g = mp_up_read(fn);
	if (g == 0) return 0;
	g2 = kom_calloc(mp_midx_t, 1);
	g2->g = g;
	if (seed_pre <= 0) {
		seed_pre = mp_ceil_log2_u64(g->n_seed / 16);
		if (seed_pre < 8) seed_pre = 8;
		if (seed_pre > 26) seed_pre = 26;
	}
	g2->seed_pre = seed_pre;
	g2->seed_idx = mp_map_index_seed(g, seed_pre);
	return g2;
}

void mp_map_index_destroy(mp_midx_t *g)
{
	mp_up_destroy(g->g);
	free(g->seed_idx);
	free(g);
}

/***********
 * Mapping *
 ***********/

typedef struct {
	int32_t n, m;
	mp_hit_t *a;
} mp_mbucket_t;

static inline int32_t mp_map_level(int32_t n_lvl, const uint64_t *lvl_off, uint64_t x)
{
	int32_t i;
	for (i = 0; i <= n_lvl; ++i)
		if (lvl_off[i] > x)
			break;
	return i - 1;
}

static inline int32_t lvl_cmp(int32_t n_lvl, const uint64_t *lvl_off, uint64_t x)
{
	int32_t l = mp_map_level(n_lvl, lvl_off, x);
	return l < n_lvl? l : MP_LVL_MAX;
}

static uint64_t mp_map_seeding(const mp_midx_t *t, const mp_upidx_t *q, mp_mbucket_t *b) // t for target; q for query
{
	int32_t shift = 64 - t->seed_pre;
	uint64_t i, n_anchor = 0, offmask_g = (1ULL<<t->g->id_shift) - 1, offmask_q = (1ULL<<q->id_shift) - 1;
	if (q->n_seed == 0) return 0;
	assert(q->seed_len);
	for (i = 0; i < q->n_seed; ++i) {
		const mp128_t *sq = &q->seed[i];
		uint64_t x = t->seed_idx[sq->x >> shift];
		uint32_t j, off = x>>32, n = (uint32_t)x;
		for (j = 0; j < n; ++j) {
			const mp128_t *st = &t->g->seed[off + j];
			if (sq->x == st->x) {
				uint32_t slen = q->seed_len[i];
				int32_t lt, lq;
				mp_hit_t *h;
				mp_mbucket_t *bl;
				int64_t ot = (st->y&offmask_g)>>1, oq = (sq->y&offmask_q)>>1;
				if ((st->y&1) && ot < slen)
					continue; // may happen under hash collision
				lt = mp_map_level(t->g->n_lvl, t->g->lvl_off, st->y>>t->g->id_shift);
				lq = mp_map_level(q->n_lvl, q->lvl_off, sq->y>>q->id_shift);
				bl = &b[lt + lq];
				kom_grow(mp_hit_t, bl->a, bl->n, bl->m);
				h = &bl->a[bl->n++];
				h->key = sq->y>>q->id_shift<<33 | st->y>>t->g->id_shift | ((sq->y ^ st->y) & 1);
				h->ts = st->y&1? ot - slen : ot;
				h->te = st->y&1? ot : ot + slen;
				h->qs = sq->y&1? oq - slen : oq;
				h->qe = sq->y&1? oq : oq + slen;
				h->score = slen, h->cnt = 1;
				++n_anchor;
			} else if (st->x > sq->x) {
				break;
			}
		}
	}
	return n_anchor;
}

static void mp_map_flip_tpos(int32_t n, mp_hit_t *a)
{
	int32_t j;
	for (j = 0; j < n; ++j) {
		int64_t t = a[j].ts;
		a[j].ts = INT64_MAX - a[j].te;
		a[j].te = INT64_MAX - t;
	}
}

static inline void mp_map_chain2hit(int32_t n_a, mp_hit_t *a, int32_t score, mp_hit_t *h)
{
	int32_t k;
	memset(h, 0, sizeof(*h));
	h->key = a[0].key;
	h->score = score;
	for (k = 0; k < n_a; ++k)
		h->cnt += a[k].cnt;
	h->qs = a[0].qs, h->qe = a[n_a-1].qe;
	if (h->key&1) {
		mp_map_flip_tpos(n_a, a);
		h->ts = a[n_a-1].ts, h->te = a[0].te;
	} else {
		h->ts = a[0].ts, h->te = a[n_a-1].te;
	}
}

static void mp_map_chain_level(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q, mp_mbucket_t *b, int32_t l)
{
	int32_t i0, i, k;
	mp_mbucket_t *bl = &b[l];
	if (bl->n == 0) return;
	radix_sort_mp_hit(bl->a, bl->a + bl->n); // TODO: faster if sort mp128_t and then reconstruct
	for (i0 = 0, i = 1, k = 0; i <= bl->n; ++i) {
		if (i == bl->n || bl->a[i0].key != bl->a[i].key) {
			int32_t j, sc, n_u;
			uint64_t *u, u0;
			mp_hit_t *a;
			if (bl->a[i0].key&1)
				mp_map_flip_tpos(i - i0, &bl->a[i0]);
			radix_sort_mp_te(&bl->a[i0], &bl->a[i]);
			sc = mp_lchain_check(opt->max_gap, opt->bw, opt->chn_gap_scale, i - i0, &bl->a[i0]);
			if (sc < 0)
				mp_lchain_dp(opt->max_gap, opt->bw, opt->max_chn_skip, opt->max_chn_iter, 1, opt->chn_gap_scale, i - i0, &bl->a[i0], &n_u, &u);
			else n_u = 1, u0 = (uint64_t)sc<<32 | (i - i0), u = &u0;
			for (j = 0, a = &bl->a[i0]; j < n_u; ++j) {
				int32_t n_a = (uint32_t)u[j];
				mp_hit_t h;
				mp_map_chain2hit(n_a, a, u[j]>>32, &h);
				bl->a[k++] = h;
				a += n_a;
			}
			i0 = i;
		}
	}
	bl->n = k;
}

void mp_map_grammar_chain(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q)
{
	int32_t i;
	mp_mbucket_t *b;
	b = kom_calloc(mp_mbucket_t, t->g->n_lvl + q->n_lvl + 1);
	mp_map_seeding(t, q, b);
	for (i = 2; i < t->g->n_lvl + q->n_lvl - 1; ++i)
		mp_map_chain_level(opt, t, q, &b[i], i);
}
