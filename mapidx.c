#include <stdio.h>
#include <assert.h>
#include "mppriv.h"
#include "bpa.h"
#include "kommon.h"

bpa_t *mp_midx_count_up(const mp_raw_t *r)
{
	uint32_t i;
	bpa_t *up_cnt;
	up_cnt = kom_calloc(bpa_t, r->n_lvl);
	for (i = 1; i < r->n_lvl; ++i)
		bpa_init(&up_cnt[i], 2, r->lvl[i].off.sz - 1);
	for (i = 1; i < r->n_lvl - 1; ++i) {
		const mp_lvlr_t *l1 = &r->lvl[i + 1];
		bpa_t *c = &up_cnt[i];
		uint64_t j, n_phrase1 = l1->off.sz - 1;
		for (j = 0; j < n_phrase1; ++j) {
			uint64_t k, st, en;
			st = bpa_get(&l1->off, j);
			en = bpa_get(&l1->off, j + 1);
			for (k = st; k < en; ++k)
				bpa_ns_inc(c, bpa_get(&l1->a, k) >> 1);
		}
	}
	return up_cnt;
}

void mp_midx_cal_lvl_off(const mp_raw_t *r, int32_t min_len, const bpa_t *up_cnt, uint64_t *lvl_off)
{
	uint32_t i;
	memset(lvl_off, 0, sizeof(uint64_t) * (r->n_lvl + 1));
	for (i = 1; i < r->n_lvl; ++i) {
		const mp_lvlr_t *l = &r->lvl[i];
		uint64_t j, n_phrase = l->off.sz - 1;
		for (j = 0; j < n_phrase; ++j)
			if (bpa_ns_get(&up_cnt[i], j) != 1 && mp_raw_len(r, i, j) >= min_len)
				++lvl_off[i];
	}
	for (i = 1; i <= r->n_lvl; ++i) // accumulative count
		lvl_off[i] += lvl_off[i - 1];
}
