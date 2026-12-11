#include "mppriv.h"
#include "kommon.h"

uint32_t **mp_count(const mp_raw_t *r)
{
	int32_t i;
	uint32_t **c;
	c = kom_calloc(uint32_t*, r->n_lvl);
	for (i = 1; i < r->n_lvl; ++i) {
		uint32_t n_phrase = r->lvl[i].off.sz - 1;
		c[i] = kom_calloc(uint32_t, n_phrase);
	}
	for (i = 0; i < r->n_str; ++i)
		++c[r->head[i].head&0xff][r->head[i].head>>9];
	for (i = r->n_lvl - 1; i > 1; --i) {
		const mp_lvlr_t *l = &r->lvl[i];
		uint64_t j, n_phrase = l->off.sz - 1;
		for (j = 0; j < n_phrase; ++j) {
			uint64_t k, st, en;
			st = bpa_get(&l->off, j);
			en = bpa_get(&l->off, j + 1);
			for (k = st; k < en; ++k) {
				uint64_t id = bpa_get(&l->a, k) >> 1;
				uint64_t t = c[i-1][id];
				c[i-1][id] = t + c[i][j] < UINT32_MAX? t + c[i][j] : UINT32_MAX;
			}
		}
	}
	return c;
}
