#include "mppriv.h"
#include "kommon.h"

static inline int32_t mp_map_level(int32_t n_lvl, const uint64_t *lvl_off, uint64_t x)
{
	int32_t i;
	for (i = 0; i <= n_lvl; ++i)
		if (lvl_off[i] > x)
			break;
	return i - 1;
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
	g2->seed_idx = mp_up_index_seed(g, seed_pre);
	return g2;
}

void mp_map_index_destroy(mp_midx_t *g)
{
	mp_up_destroy(g->g);
	free(g->seed_idx);
	free(g);
}

void mp_map_grammar_chain(const mp_midx_t *g0, const mp_upidx_t *g1)
{
}
