#include <assert.h>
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
	}
	free(aux.c);
	return aux.cnt;
}
