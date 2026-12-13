#include <assert.h>
#include <stdio.h>
#include "mppriv.h"
#include "kommon.h"
#include "kthread.h"

bpa_t *mp_count(const mp_raw_t *r, int32_t bit, const mp_set_t *s, int32_t sid)
{
	int32_t i;
	bpa_t *c;
	assert(bit > 0 && bit <= 64 && (bit & (bit - 1)) == 0); // bit MUST BE a power of 2, required by bpa_ns_*()
	c = kom_calloc(bpa_t, r->n_lvl);
	for (i = 1; i < r->n_lvl; ++i)
		bpa_init(&c[i], bit, r->lvl[i].off.sz - 1);
	if (s && sid >= 0) {
		assert(sid < s->n_set);
		for (i = s->off[sid]; i < s->off[sid + 1]; ++i)
			bpa_ns_inc(&c[r->head[s->a[i]].head&0xff], r->head[s->a[i]].head>>9);
	} else {
		for (i = 0; i < r->n_str; ++i)
			bpa_ns_inc(&c[r->head[i].head&0xff], r->head[i].head>>9);
	}
	for (i = r->n_lvl - 1; i > 1; --i) {
		const mp_lvlr_t *l = &r->lvl[i];
		uint64_t j, n_phrase = l->off.sz - 1;
		for (j = 0; j < n_phrase; ++j) {
			uint64_t k, st, en, cnt_j;
			cnt_j = bpa_ns_get(&c[i], j);
			if (cnt_j == 0) continue;
			st = bpa_get(&l->off, j);
			en = bpa_get(&l->off, j + 1);
			for (k = st; k < en; ++k)
				bpa_ns_add(&c[i-1], bpa_get(&l->a, k) >> 1, cnt_j);
		}
	}
	return c;
}

/****************
 * Unique k-mer *
 ****************/

typedef struct {
	int32_t n_thread;
	int32_t sid0, n;
	const mp_raw_t *r;
	const mp_set_t *s;
	bpa_t **c, *cnt;
} mp_cuaux_t;

static void worker_count(void *data, long i, int32_t tid)
{
	mp_cuaux_t *aux = (mp_cuaux_t*)data;
	aux->c[i] = mp_count(aux->r, 2, aux->s, aux->sid0 + i);
}

static void worker_merge(void *data, long b, int32_t tid)
{
	mp_cuaux_t *aux = (mp_cuaux_t*)data;
	int32_t i, k;
	for (i = 1; i < aux->r->n_lvl; ++i) {
		uint64_t n_phrase = aux->r->lvl[i].off.sz - 1;
		uint64_t n_w = (n_phrase + 31) >> 5; // 32 2-bit entries per uint64_t word
		uint64_t blk_w = ((n_w + aux->n_thread - 1) / aux->n_thread + 3) & ~3ULL; // multiple of 4 words (128 phrases)
		uint64_t st_w = (uint64_t)b * blk_w, en_w = st_w + blk_w, tw;
		if (st_w >= n_w) continue;
		if (en_w > n_w) en_w = n_w;
		for (tw = st_w; tw < en_w; tw += 2048) {
			uint64_t te = tw + 2048 < en_w? tw + 2048 : en_w;
			for (k = 0; k < aux->n; ++k) {
				const uint64_t *ca = aux->c[k][i].a;
				uint64_t wj;
				for (wj = tw; wj < te; ++wj) {
					uint64_t w = ca[wj];
					uint64_t m = w & ~(w >> 1) & 0x5555555555555555ULL; // bits where 2-bit count == 1
					while (m) {
						int bit = __builtin_ctzll(m);
						bpa_ns_inc(&aux->cnt[i], (wj << 5) + (bit >> 1));
						m &= m - 1;
					}
				}
			}
		}
	}
}

bpa_t *mp_count_uniq(const mp_raw_t *r, const mp_set_t *s, int32_t n_thread)
{
	int32_t i;
	mp_cuaux_t aux;
	if (n_thread < 1) n_thread = 1;
	aux.n_thread = n_thread, aux.r = r, aux.s = s;
	aux.c = kom_calloc(bpa_t*, n_thread);
	aux.cnt = kom_calloc(bpa_t, r->n_lvl);
	for (i = 1; i < r->n_lvl; ++i)
		bpa_init(&aux.cnt[i], s->n_set < 0x100? 8 : s->n_set < 0x10000? 16 : 32, r->lvl[i].off.sz - 1);
	for (i = 0; i < s->n_set; i += n_thread) {
		int32_t j, k;
		aux.sid0 = i, aux.n = i + n_thread < s->n_set? n_thread : s->n_set - i;
		kt_for(aux.n, worker_count, &aux, aux.n);
		kt_for(n_thread, worker_merge, &aux, n_thread);
		for (j = 0; j < aux.n; ++j) { // free
			for (k = 1; k < r->n_lvl; ++k)
				free(aux.c[j][k].a);
			free(aux.c[j]);
		}
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::%s::%.3f*%.2f] processed %d string sets\n", __func__, kom_realtime(), kom_percent_cpu(), aux.n);
	}
	free(aux.c);
	return aux.cnt;
}

/*****************
 * Select phrase *
 *****************/

typedef struct {
	int32_t n_thread, min_cnt, min_len, max_len;
	const bpa_t *c;
	const mp_raw_t *r;
	mp_phrase_set_t *a;
} mp_selaux_t;

static void worker_select(void *data, long b, int32_t tid)
{
	mp_selaux_t *aux = (mp_selaux_t*)data;
	const mp_raw_t *r = aux->r;
	mp_phrase_set_t *a = &aux->a[b];
	int32_t i;
	for (i = r->n_lvl - 1; i > 0; --i) {
		const mp_lvlr_t *l = &r->lvl[i];
		uint64_t j, n_phrase = l->off.sz - 1;
		uint64_t blk_sz = (n_phrase + aux->n_thread - 1) / aux->n_thread;
		uint64_t st = blk_sz * b, en = blk_sz * (b + 1);
		en = en < n_phrase? en : n_phrase;
		for (j = st; j < en; ++j) {
			mp_phrase_t *p;
			uint64_t len, cnt = bpa_ns_get(&aux->c[i], j);
			if (cnt < aux->min_cnt) continue;
			len = mp_raw_len(r, i, j);
			if (len < aux->min_len || len > aux->max_len) continue;
			if (i > 1) {
				uint64_t k, st1, en1;
				st1 = bpa_get(&l->off, j);
				en1 = bpa_get(&l->off, j + 1);
				for (k = st1; k < en1; ++k) {
					uint64_t id = bpa_get(&l->a, k) >> 1, len1, cnt1;
					len1 = mp_raw_len(r, i - 1, id);
					if (len1 < aux->min_len) continue;
					cnt1 = bpa_ns_get(&aux->c[i-1], id);
					if (cnt1 >= cnt) break;
				}
				if (k < en1) continue;
			}
			kom_grow(mp_phrase_t, a->a, a->n, a->m);
			p = &a->a[a->n++];
			p->len = len, p->cnt = cnt;
			p->head = j << 9 | i;
			p->str = (char*)htb_chunk_alloc(a->buf, p->len);
			mp_raw_extract_nt_core(r, i, j, 0, p->len, 0, (uint8_t*)p->str);
			if (r->at == MP_AT_NT) {
				uint64_t k;
				for (k = 0; k < len; ++k)
					p->str[k] = "ACGTN"[(uint8_t)p->str[k]];
			}
		}
	}
}

mp_phrase_set_t *mp_uniq_seq(const mp_raw_t *r, const mp_set_t *s, int32_t n_thread, int32_t min_cnt, int32_t min_len, int32_t max_len)
{
	mp_selaux_t aux;
	int32_t i;
	mp_phrase_set_t *ps;
	bpa_t *c;

	if (n_thread < 1) n_thread = 1;
	aux.n_thread = n_thread, aux.min_cnt = min_cnt, aux.min_len = min_len, aux.max_len = max_len;
	aux.r = r;
	aux.c = c = mp_count_uniq(r, s, n_thread);
	aux.a = kom_calloc(mp_phrase_set_t, n_thread);
	for (i = 0; i < n_thread; ++i)
		aux.a[i].buf = htb_chunk_init(18);

	kt_for(n_thread, worker_select, &aux, n_thread);
	for (i = 1; i < r->n_lvl; ++i) free(c[i].a);
	free(c);

	ps = kom_calloc(mp_phrase_set_t, 1);
	ps->buf = htb_chunk_init(20);
	for (i = 0; i < n_thread; ++i)
		ps->m += aux.a[i].n;
	ps->a = kom_calloc(mp_phrase_t, ps->m);
	for (i = 0; i < n_thread; ++i) {
		uint64_t j;
		for (j = 0; j < aux.a[i].n; ++j) {
			mp_phrase_t *q = &aux.a[i].a[j];
			mp_phrase_t *p = &ps->a[ps->n++];
			*p = *q;
			p->str = (char*)htb_chunk_alloc(ps->buf, p->len);
			memcpy(p->str, q->str, p->len);
		}
		free(aux.a[i].a);
		htb_chunk_destroy(aux.a[i].buf);
	}
	free(aux.a);
	return ps;
}
