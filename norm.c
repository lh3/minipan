#include <assert.h>
#include "mppriv.h"
#include "kommon.h"

typedef struct {
	mp_id_t *o2n[MP_LVL_MAX]; // old-to-new
	mp_id_t nid[MP_LVL_MAX]; // incremental ID
} mp_norm_aux_t;

static void mp_norm_aux_init(const mp_dyn_t *d, mp_norm_aux_t *a)
{
	int32_t i;
	memset(a, 0, sizeof(*a));
	for (i = 1; i < d->n_lvl; ++i) {
		mp_id_t j, n_phrase = d->lvl[i].off.sz - 1;
		a->o2n[i] = kom_malloc(mp_id_t, n_phrase);
		for (j = 0; j < n_phrase; ++j)
			a->o2n[i][j] = (mp_id_t)-1;
	}
}

static void mp_norm_regen_recur(const mp_dyn_t *d, mp_norm_aux_t *a, int32_t lvl, mp_id_t sid)
{
	int64_t is, ie, i, st, en, step;
	if (lvl == 0 || a->o2n[lvl][sid>>1] != (mp_id_t)-1) return;
	a->o2n[lvl][sid>>1] = a->nid[lvl]++;
	if (lvl == 1) return; // no need to descend
	st = bpa_get(&d->lvl[lvl].off, sid>>1);
	en = bpa_get(&d->lvl[lvl].off, (sid>>1) + 1);
	is = sid&1? en - 1 : st;
	ie = sid&1? st - 1 : en;
	step = sid&1? -1 : 1;
	for (i = is; i != ie; i += step) {
		uint64_t t = bpa_get(&d->lvl[lvl].a, i);
		if (a->o2n[lvl-1][t>>1] == (mp_id_t)-1)
			mp_norm_regen_recur(d, a, lvl - 1, t ^ (sid&1));
	}
}

static void mp_norm_update(mp_dyn_t *d, mp_norm_aux_t *a, int32_t lvl)
{
	mp_lvld_t *l = &d->lvl[lvl];
	mp_id_t *o2n = a->o2n[lvl], *n2o;
	uint64_t i, n_phrase = l->off.sz - 1, k;
	bpa_t new_off, new_a;
	assert(a->nid[lvl] == n_phrase);
	n2o = kom_malloc(mp_id_t, n_phrase);
	for (i = 0; i < n_phrase; ++i)
		n2o[o2n[i]] = i; // inverse of o2n
	bpa_init(&new_off, l->off.b, l->off.sz);
	bpa_init(&new_a, l->a.b, l->a.sz);
	for (i = k = 0; i < n_phrase; ++i) {
		uint64_t j, st, en;
		st = bpa_get(&l->off, n2o[i]);
		en = bpa_get(&l->off, n2o[i] + 1);
		bpa_set0(&new_off, i, k);
		for (j = st; j < en; ++j) {
			uint64_t t = bpa_get(&l->a, j);
			uint64_t id = t >> 1;
			if (lvl > 1) id = a->o2n[lvl-1][id];
			bpa_set0(&new_a, k++, id << 1 | (t&1));
		}
	}
	bpa_set0(&new_off, i, k);
	assert(k == new_a.sz);
	free(l->off.a); free(l->a.a);
	l->off = new_off, l->a = new_a;
	free(n2o);
	if (lvl > 1) free(a->o2n[lvl-1]); // no longer needed
}

void mp_norm(mp_dyn_t *d)
{
	int32_t i;
	mp_norm_aux_t a;
	if (d->n_lvl == 0) return;
	mp_norm_aux_init(d, &a);
	for (i = 0; i < d->n_str; ++i) // compute a.o2n[][]
		mp_norm_regen_recur(d, &a, d->head[i].head&0xff, d->head[i].head>>8);
	for (i = 0; i < d->n_str; ++i) { // update heads
		uint64_t t = d->head[i].head;
		d->head[i].head = (uint64_t)a.o2n[t&0xff][t>>9] << 9 | (t&0x1ff);
	}
	for (i = 1; i < d->n_lvl; ++i) // convert old ids
		mp_norm_update(d, &a, i);
	free(a.o2n[d->n_lvl-1]);
}
