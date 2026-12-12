#include <assert.h>
#include "mppriv.h"
#include "kommon.h"

bpa_t *mp_count(const mp_raw_t *r, int32_t bit, const mp_set_t *s, int32_t sid)
{
	int32_t i;
	bpa_t *c;
	assert(bit > 0 && bit <= 64 && (bit & (bit - 1)) == 0); // bit MUST BE a power of 2, required by bpa_ns_*()
	c = kom_calloc(bpa_t, r->n_lvl);
	for (i = 1; i < r->n_lvl; ++i)
		bpa_init(&c[i], bit, r->lvl[i].off.sz - 1);
	if (s && sid >= 0) {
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
