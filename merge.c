#include <assert.h>
#include <stdio.h>
#include "mppriv.h"
#include "kommon.h"

static void mp_build_merge0(mp_pd_buf_t *pd, mp_alphabet_t at, const mp_lvld_t *ld, mp_lvlb_t *l1)
{
	uint64_t i, x0, max_len, n_phrase = ld->off.sz - 1;
	uint8_t *str;
	mp_fp_t f0[256];
	assert(at == MP_AT_NT);
	for (i = 0, x0 = 0, max_len = 0; i < n_phrase; ++i) { // find the buffer size
		uint64_t x = bpa_get(&ld->off, i + 1);
		max_len = max_len > x - x0? max_len : x - x0;
		x0 = x;
	}
	mp_gen_fp0(256, f0);
	kom_grow(uint32_t, pd->str, n_phrase + (max_len + 3) / 4 - 1, pd->m_str);
	str = (uint8_t*)(pd->str + n_phrase);
	pd->l_str = 0;
	for (i = 0, x0 = 0; i < n_phrase; ++i) {
		uint64_t j, x = bpa_get(&ld->off, i + 1);
		for (j = 0; j < x - x0; ++j)
			str[j] = bpa_get(&ld->a, x0 + j);
		mp_pd_phrase0(pd, str, 0, x - x0, f0, l1);
		x0 = x;
	}
}

static void mp_build_merge1(mp_pd_buf_t *pd, mp_alphabet_t at, const mp_lvld_t *ld, const mp_lvlb_t *l0, mp_lvlb_t *l1, const uint32_t *map)
{
	uint64_t i, x0, max_len, n_phrase = ld->off.sz - 1;
	assert(at == MP_AT_NT);
	for (i = 0, x0 = 0, max_len = 0; i < n_phrase; ++i) { // find the buffer size
		uint64_t x = bpa_get(&ld->off, i + 1);
		max_len = max_len > x - x0? max_len : x - x0;
		x0 = x;
	}
	kom_grow(uint32_t, pd->str, n_phrase + max_len, pd->m_str);
	pd->l_str = 0;
	for (i = 0, x0 = 0; i < n_phrase; ++i) {
		uint64_t j, x = bpa_get(&ld->off, i + 1);
		for (j = 0; j < x - x0; ++j) {
			uint64_t t = bpa_get(&ld->a, x0 + j);
			pd->str[n_phrase + j] = map[t>>1] << 1 | (t&1);
		}
		mp_pd_phrase1(pd, l0, n_phrase, n_phrase + (x - x0), l1);
		x0 = x;
	}
	assert(pd->l_str == n_phrase);
}

void mp_build_merge(mp_build_t *b, const mp_dyn_t *d)
{
	uint64_t k, m_map = 0;
	uint32_t *map = 0;
	int32_t i, j, *hi, nh[MP_LVL_MAX], nh_acc[MP_LVL_MAX+1];
	uint64_t *new_head;
	mp_pd_buf_t pd;

	assert(d->n_lvl < MP_LVL_MAX - 1);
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

	memset(&pd, 0, sizeof(pd));
	for (i = 1; i < d->n_lvl; ++i) {
		if (b->lvl[i].h1 == 0) b->lvl[i].h1 = htb_init(2, 20); // may happen if b has lower levels than d
		if (i == 1)
			mp_build_merge0(&pd, d->at, &d->lvl[1], &b->lvl[1]);
		else
			mp_build_merge1(&pd, d->at, &d->lvl[i], &b->lvl[i-1], &b->lvl[i], map);
		kom_grow(uint32_t, map, pd.l_str, m_map);
		for (k = 0; k < pd.l_str; ++k) { // map[] maps old ID to new ID
			assert((pd.str[k] & 1) == 0);
			map[k] = pd.str[k] >> 1;
		}
		for (j = nh_acc[i]; j < nh_acc[i+1]; ++j) // update head
			new_head[j] = (uint64_t)map[new_head[j]>>9] << 9 | (new_head[j] & 0x1ff);
	}
	b->n_lvl = b->n_lvl > d->n_lvl? b->n_lvl : d->n_lvl;
	for (i = 0; i < d->n_str; ++i) // keep string labels in order
		mp_build_add_label(b, d->head[i].label, new_head[hi[i]]);

	free(map);
	free(pd.str);
	free(pd.buf);
	free(hi);
	free(new_head);
}

mp_build_t *mp_build_from_dyn(const mp_dyn_t *d)
{
	mp_build_t *b;
	b = mp_build_init(d->at);
	mp_build_merge(b, d);
	return b;
}
