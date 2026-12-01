#include <assert.h>
#include "mppriv.h"
#include "kommon.h"

typedef struct {
	mp_id_t *nid[MP_LVL_MAX]; // new IDs
	mp_id_t iid[MP_LVL_MAX]; // incremental ID
} mp_norm_aux_t;

static void mp_norm_aux_init(const mp_dyn_t *d, mp_norm_aux_t *a)
{
	int32_t i;
	memset(a, 0, sizeof(*a));
	for (i = 0; i < d->n_lvl; ++i) {
		mp_id_t j, n_phrase = d->lvl[i].off.sz - 1;
		a->nid[i] = kom_malloc(mp_id_t, n_phrase);
		for (j = 0; j < n_phrase; ++j)
			a->nid[i][j] = (mp_id_t)-1;
	}
}

static void mp_norm_regen_recur(const mp_dyn_t *d, mp_norm_aux_t *a, int32_t lvl, mp_id_t sid)
{
	int64_t is, ie, i, st, en, step;
	if (lvl == 0 || a->nid[lvl][sid>>1] != (mp_id_t)-1) return;
	a->nid[lvl][sid>>1] = a->iid[lvl]++;
	if (lvl == 1) return; // no need to descend
	st = bpa_get(&d->lvl[lvl].off, sid>>1);
	en = bpa_get(&d->lvl[lvl].off, (sid>>1) + 1);
	is = sid&1? en - 1 : st;
	ie = sid&1? st - 1 : en;
	step = sid&1? -1 : 1;
	for (i = is; i != ie; i += step) {
		uint64_t t = bpa_get(&d->lvl[lvl].a, i);
		if (a->nid[lvl-1][t>>1] == (mp_id_t)-1)
			mp_norm_regen_recur(d, a, lvl - 1, t);
	}
}

static void mp_norm_update(mp_dyn_t *d, mp_norm_aux_t *a, int32_t lvl, int32_t *nh_acc, uint64_t *new_head)
{
	mp_lvld_t *l = &d->lvl[lvl];
	mp_id_t *inv;
	uint64_t i, n_phrase = l->off.sz - 1, k;
	bpa_t new_off, new_a;
	assert(a->iid[lvl] == n_phrase);
	inv = kom_malloc(mp_id_t, n_phrase);
	for (i = 0; i < n_phrase; ++i)
		inv[a->nid[lvl][i]] = i; // inversion of a->nid
	bpa_init(&new_off, l->off.b, l->off.sz);
	bpa_init(&new_a, l->a.b, l->a.sz);
	for (i = k = 0; i < n_phrase; ++i) {
		uint64_t j, st, en;
		st = bpa_get(&l->off, inv[i]);
		en = bpa_get(&l->off, inv[i] + 1);
		bpa_set0(&new_off, i, k);
		for (j = st; j < en; ++j) {
			uint64_t t = bpa_get(&l->a, j);
			uint64_t nid = t >> 1;
			if (lvl > 1) nid = a->nid[lvl][nid];
			bpa_set0(&new_a, k++, nid << 1 | (t&1));
		}
	}
	bpa_set0(&new_off, i, k);
	free(l->off.a); free(l->a.a);
	l->off = new_off, l->a = new_a;
	for (i = nh_acc[lvl]; i < nh_acc[lvl+1]; ++i)
		new_head[i] = (uint64_t)inv[new_head[i]>>9] << 9 | (new_head[i] & 0x1ff);
	free(inv);
}

void mp_norm(mp_dyn_t *d)
{
	int32_t i, *hi, nh[MP_LVL_MAX], nh_acc[MP_LVL_MAX+1];
	uint64_t *new_head;
	mp_norm_aux_t a;

	assert(d->n_lvl < MP_LVL_MAX - 1); // the following block is a duplication of mp_build_merge()
	new_head = kom_calloc(uint64_t, d->n_str);
	hi = kom_calloc(int32_t, d->n_str);
	memset(nh, 0, sizeof(int32_t) * MP_LVL_MAX);
	for (i = 0; i < d->n_str; ++i)
		++nh[d->head[i].head & 0xff];
	for (i = 1, nh_acc[0] = 0; i < MP_LVL_MAX; ++i) // accumulative count
		nh_acc[i] = nh_acc[i-1] + nh[i-1];
	memset(nh, 0, sizeof(int32_t) * MP_LVL_MAX);
	for (i = 0; i < d->n_str; ++i) {
		int32_t lvl = d->head[i].head & 0xff;
		hi[i] = nh_acc[lvl] + nh[lvl]; // the updated d->head[i].head is stored at new_head[hi[i]]
		new_head[hi[i]] = d->head[i].head;
		++nh[lvl];
	}

	mp_norm_aux_init(d, &a);
	for (i = 0; i < d->n_str; ++i)
		mp_norm_regen_recur(d, &a, d->head[i].head&0xff, d->head[i].head>>8);
	for (i = 1; i < d->n_lvl; ++i)
		mp_norm_update(d, &a, i, nh_acc, new_head);
	for (i = 1; i < d->n_lvl; ++i)
		free(a.nid[i]);
	for (i = 0; i < d->n_str; ++i)
		d->head[i].head = new_head[hi[i]];
	free(hi); free(new_head);
}
