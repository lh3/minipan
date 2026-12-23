#include <stdio.h>
#include <assert.h>
#include "mppriv.h"
#include "bpa.h"
#include "kommon.h"

static int32_t *group_head_by_level(int32_t n_str, mp_strhead_t *head, int32_t *nh_acc)
{
	int32_t i, nh[MP_LVL_MAX], *hi;
	hi = kom_calloc(int32_t, n_str);
	memset(nh, 0, sizeof(int32_t) * MP_LVL_MAX);
	for (i = 0; i < n_str; ++i)
		++nh[head[i].head & 0xff];
	for (i = 1, nh_acc[0] = 0; i < MP_LVL_MAX; ++i) // accumulative count
		nh_acc[i] = nh_acc[i-1] + nh[i-1];
	memset(nh, 0, sizeof(int32_t) * MP_LVL_MAX);
	for (i = 0; i < n_str; ++i) {
		int32_t lvl = head[i].head & 0xff;
		hi[nh_acc[lvl] + nh[lvl]] = i;
		++nh[lvl];
	}
	return hi;
}

bpa_t *mp_midx_count_up(const mp_raw_t *r)
{
	int32_t acc_head[MP_LVL_MAX], *str_id;
	uint32_t i;
	bpa_t *up_cnt;
	str_id = group_head_by_level(r->n_str, r->head, acc_head);
	up_cnt = kom_calloc(bpa_t, r->n_lvl);
	for (i = 1; i < r->n_lvl; ++i)
		bpa_init(&up_cnt[i], 2, r->lvl[i].off.sz - 1);
	for (i = 1; i < r->n_lvl - 1; ++i) {
		const mp_lvlr_t *l1 = &r->lvl[i + 1];
		bpa_t *c = &up_cnt[i];
		uint64_t j;
		for (j = acc_head[i + 1]; j < acc_head[i + 2]; ++j)
			bpa_ns_inc(c, r->head[str_id[j]].head >> 9);
		for (j = 0; j < l1->a.sz; ++j)
			bpa_ns_inc(c, bpa_get(&l1->a, j) >> 1);
	}
	free(str_id);
	return up_cnt;
}

void mp_midx_cal_lvl_off(const mp_raw_t *r, int32_t min_len, const bpa_t *up_cnt, uint64_t *lvl_off)
{
	uint32_t i;
	uint64_t lvl_cnt[MP_LVL_MAX];
	memset(lvl_cnt, 0, sizeof(uint64_t) * (r->n_lvl + 1));
	for (i = 1; i < r->n_lvl; ++i) {
		const mp_lvlr_t *l = &r->lvl[i];
		uint64_t j, n_phrase = l->off.sz - 1;
		for (j = 0; j < n_phrase; ++j)
			if (bpa_ns_get(&up_cnt[i], j) != 1 && mp_raw_len(r, i, j) >= min_len)
				++lvl_cnt[i];
	}
	for (i = 1, lvl_off[0] = 0; i <= r->n_lvl; ++i) // accumulative count
		lvl_off[i] = lvl_off[i-1] + lvl_cnt[i-1];
}

typedef struct {
	uint64_t n_a;
	uint64_t *a;
	bpa_t off;
} mp_lvlm_t;

mp_midx_t *mp_midx_index(const mp_raw_t *r, int32_t min_len)
{
	uint64_t *prev = 0, n_node;
	int32_t i, *str_by_lvl, acc_head[MP_LVL_MAX];
	mp_midx_t *g;
	bpa_t *up_cnt;
	mp_lvlm_t lvl[MP_LVL_MAX];

	g = kom_calloc(mp_midx_t, 1);
	up_cnt = mp_midx_count_up(r);
	mp_midx_cal_lvl_off(r, min_len, up_cnt, g->lvl_off);
	n_node = g->lvl_off[r->n_lvl];
	g->id_shift = 64 - mp_ceil_log2_u64(n_node);
	str_by_lvl = group_head_by_level(r->n_str, r->head, acc_head);
	memset(lvl, 0, sizeof(mp_lvlm_t) * MP_LVL_MAX);

	for (i = r->n_lvl - 1; i >= 0; --i) {
		const mp_lvlr_t *l0 = &r->lvl[i], *l1 = i < r->n_lvl - 1? &r->lvl[i + 1] : 0;
		mp_lvlm_t *m = &lvl[i];
		uint64_t j, n0 = l0->off.sz - 1, n1 = l1? l1->off.sz - 1 : 0, n_a1;
		uint64_t *curr, n_off, t;
		uint32_t *cnt_off;

		cnt_off = kom_calloc(uint32_t, n0);
		for (j = acc_head[i]; j < acc_head[i + 1]; ++j)
			++cnt_off[r->head[str_by_lvl[j]].head >> 9];
		n_a1 = l1? l1->a.sz : 0;
		for (j = 0; j < n_a1; ++j) // get the full count
			++cnt_off[bpa_get(&l1->a, j) >> 1];

		for (j = 0, n_off = 0, m->n_a = 0; j < n0; ++j) { // calculate n_off
			assert(cnt_off[j] > 0);
			if (cnt_off[j] > 1 && mp_raw_len(r, i, j) >= min_len) {
				uint64_t t = cnt_off[j];
				cnt_off[j] = m->n_a, m->n_a += t, ++n_off;
			} else cnt_off[j] = (uint32_t)-1;
		}
		assert(n_off == g->lvl_off[i + 1] - g->lvl_off[i]);
		assert(m->n_a < UINT32_MAX - 1);
		m->a = kom_calloc(uint64_t, m->n_a);

		curr = kom_calloc(uint64_t, n0);
		for (j = acc_head[i]; j < acc_head[i + 1]; ++j) {
			int32_t str_id = str_by_lvl[j];
			uint64_t head = r->head[str_id].head;
			uint64_t k = head >> 9;
			if (cnt_off[k] == (uint32_t)-1) {
				int32_t rev = head>>8 & 1;
				uint64_t off = !rev? 0 : mp_raw_strlen(r, str_id);
				curr[k] = mp_pack_edge(g->id_shift, n_node + str_id, off, rev);
			} else {
				m->a[cnt_off[k]++] = k; // TODO
			}
		}

		for (j = 0; j < n1; ++j) {
			uint64_t o, st, en;
			st = bpa_get(&l1->off, j);
			en = bpa_get(&l1->off, j + 1);
			for (o = st; o < en; ++o) {
				uint64_t k = bpa_get(&l1->a, o) >> 1;
				if (cnt_off[k>>1] == (uint32_t)-1) {
					curr[k>>1] = prev[j];
				} else {
					m->a[cnt_off[k>>1]++] = k;
				}
			}
		}

		free(prev);
		prev = curr;

		bpa_init(&m->off, mp_ceil_log2_u64(m->n_a + 1), n_off + 1);
		for (j = 0, n_off = 0, t = 0; j < n0; ++j) {
			if (cnt_off[j] == (uint32_t)-1) continue;
			bpa_set0(&m->off, n_off, t);
			t = cnt_off[j], ++n_off;
		}
		bpa_set0(&m->off, n_off, t);
		free(cnt_off);
	}
	free(str_by_lvl);
	return g;
}
