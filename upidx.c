#include <stdio.h>
#include <assert.h>
#include "mppriv.h"
#include "bpa.h"
#include "kommon.h"
#include "xxh-lite.h"
#include "ksort.h"

typedef struct { uint64_t x, y, z; } mp192_t;

#define keyx(a) ((a).x)
KRADIX_SORT_INIT(mp128x, mp128_t, keyx, 8)
KRADIX_SORT_INIT(mp192x, mp192_t, keyx, 8)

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

static bpa_t *mp_up_count_up(const mp_raw_t *r)
{
	int32_t acc_head[MP_LVL_MAX], *str_id;
	uint32_t i;
	bpa_t *up_cnt;
	assert(r->n_lvl < MP_LVL_MAX - 1);
	str_id = group_head_by_level(r->n_str, r->head, acc_head);
	up_cnt = kom_calloc(bpa_t, r->n_lvl);
	for (i = 1; i < r->n_lvl; ++i)
		bpa_init(&up_cnt[i], 2, r->lvl[i].off.sz - 1);
	for (i = 1; i < r->n_lvl; ++i) {
		const mp_lvlr_t *l1 = &r->lvl[i + 1];
		bpa_t *c = &up_cnt[i];
		uint64_t j;
		for (j = acc_head[i]; j < acc_head[i + 1]; ++j)
			bpa_ns_inc(c, r->head[str_id[j]].head >> 9);
		for (j = 0; j < l1->a.sz; ++j)
			bpa_ns_inc(c, bpa_get(&l1->a, j) >> 1);
	}
	free(str_id);
	return up_cnt;
}

static void mp_up_cal_lvl_off(const mp_raw_t *r, int32_t min_len, int32_t min_deg, const bpa_t *up_cnt, uint64_t *lvl_off)
{
	uint32_t i;
	uint64_t lvl_cnt[MP_LVL_MAX];
	memset(lvl_cnt, 0, sizeof(uint64_t) * (r->n_lvl + 1));
	for (i = 1; i < r->n_lvl; ++i) {
		const mp_lvlr_t *l = &r->lvl[i];
		uint64_t j, n_phrase = l->off.sz - 1;
		for (j = 0; j < n_phrase; ++j)
			if (bpa_ns_get(&up_cnt[i], j) >= min_deg && mp_raw_len(r, i, j) >= min_len) // bpa_ns_get(&up_cnt[i], j) CAN'T be 0
				++lvl_cnt[i];
	}
	for (i = 1, lvl_off[0] = 0; i <= r->n_lvl; ++i) // accumulative count
		lvl_off[i] = lvl_off[i-1] + lvl_cnt[i-1];
}

typedef struct { // only used during indexing
	uint64_t n_front;
	uint64_t n_up;
	uint64_t *up; // upward edges
	bpa_t off;
	uint64_t *is_seed; // seed frontier, a bit array of size n_phrase
	uint64_t *pos; // seed position of size n_front
	uint32_t *seed_len;
	mp128_t *h64_pos; // (h64, pos) of size n_front
} mp_lvlm_t;

typedef struct {
	int32_t id_shift, n_lvl, n_str;
	uint64_t lvl_off[MP_LVL_MAX];
	mp_lvlm_t lvl[MP_LVL_MAX];
	int64_t l_labels, *str_len;
	char *labels;
} mp_upidx_pre_t;

static void mp_up_find_seed(const mp_raw_t *r, int32_t min_len, int32_t max_len, int32_t keep_len, mp_upidx_pre_t *g)
{
	int32_t i, max_lvl;
	uint64_t *h64_prev = 0, *buf;
	for (i = r->n_lvl - 1; i >= 1; --i)
		if (g->lvl[i].n_front > 0) break;
	if (i == 0) return; // no seeds
	max_lvl = i;
	buf = kom_calloc(uint64_t, max_len);
	for (i = 1; i <= max_lvl; ++i) {
		const mp_lvlr_t *l = &r->lvl[i];
		mp_lvlm_t *m = &g->lvl[i];
		uint64_t j, t, *h64_curr, n = l->off.sz - 1;
		h64_curr = kom_calloc(uint64_t, n);
		m->h64_pos = kom_calloc(mp128_t, m->n_front);
		m->seed_len = keep_len? kom_calloc(uint32_t, m->n_front) : 0;
		for (j = 0, t = 0; j < n; ++j) {
			uint64_t k, st, en, h64;
			st = bpa_get(&l->off, j);
			en = bpa_get(&l->off, j + 1);
			if (i == 1) {
				uint8_t *buf1 = (uint8_t*)buf;
				if (en - st > max_len) continue;
				for (k = st; k < en; ++k)
					buf1[k - st] = bpa_get(&l->a, k);
				h64 = XXH3_64bits(buf1, en - st);
			} else {
				if (mp_raw_len(r, i, j) > max_len) continue;
				for (k = st; k < en; ++k) {
					uint64_t x = bpa_get(&l->a, k);
					buf[k - st] = (x&1)? mp_hash64(h64_prev[x>>1]) : h64_prev[x>>1];
				}
				h64 = XXH3_64bits(buf, 8 * (en - st));
			}
			h64_curr[j] = h64;
			if (m->n_front > 0 && (m->is_seed[j>>6]>>(j&0x3f)&1)) {
				mp128_t *p = &m->h64_pos[t];
				if (keep_len) m->seed_len[t] = mp_raw_len(r, i, j);
				p->x = h64, p->y = m->pos[t++];
			}
		}
		free(m->pos); free(m->is_seed);
		m->pos = m->is_seed = 0;
		free(h64_prev);
		h64_prev = h64_curr;
	}
	free(h64_prev);
	free(buf);
}

static mp_upidx_pre_t *mp_up_index_pre(const mp_raw_t *r, int32_t min_len, int32_t max_len, int32_t min_deg, int32_t keep_len)
{
	uint64_t *prev = 0, n_node;
	int32_t i, *str_by_lvl, acc_head[MP_LVL_MAX];
	mp_upidx_pre_t *g;
	bpa_t *up_cnt;

	if (r->n_str == 0) return 0;
	g = kom_calloc(mp_upidx_pre_t, 1);
	g->n_lvl = r->n_lvl, g->n_str = r->n_str;
	g->l_labels = r->l_labels;
	if (g->l_labels > 0) {
		g->labels = kom_malloc(char, g->l_labels);
		memcpy(g->labels, r->labels, g->l_labels);
	}
	if (g->n_str > 0) {
		g->str_len = kom_malloc(int64_t, g->n_str);
		for (i = 0; i < g->n_str; ++i)
			g->str_len[i] = mp_raw_strlen(r, i);
	}

	up_cnt = mp_up_count_up(r);
	mp_up_cal_lvl_off(r, min_len, min_deg, up_cnt, g->lvl_off);
	n_node = g->lvl_off[r->n_lvl];
	i = mp_ceil_log2_u64(n_node + r->n_str);
	g->id_shift = 64 - (i > 0? i : 1);
	str_by_lvl = group_head_by_level(r->n_str, r->head, acc_head);

	for (i = 1; i < r->n_lvl; ++i) // up_cnt is only used for precomputing lvl_off[]; no longer needed
		free(up_cnt[i].a);
	free(up_cnt);

	for (i = r->n_lvl - 1; i >= 1; --i) {
		const mp_lvlr_t *l0 = &r->lvl[i], *l1 = i < r->n_lvl - 1? &r->lvl[i + 1] : 0;
		mp_lvlm_t *m = &g->lvl[i];
		uint64_t j, n0 = l0->off.sz - 1, n1 = l1? l1->off.sz - 1 : 0, n_a1;
		uint64_t *curr, n_off, t, *sf1, n_sf1;
		uint32_t *cnt_off;

		// get the full up counts
		cnt_off = kom_calloc(uint32_t, n0);
		for (j = acc_head[i]; j < acc_head[i + 1]; ++j)
			++cnt_off[r->head[str_by_lvl[j]].head >> 9];
		n_a1 = l1? l1->a.sz : 0;
		for (j = 0; j < n_a1; ++j)
			++cnt_off[bpa_get(&l1->a, j) >> 1];

		// calculate n_off and turn cut_off[] to offset in m->a
		for (j = 0, n_off = 0, m->n_up = 0; j < n0; ++j) {
			assert(cnt_off[j] > 0); // when we include string heads, every count should be non-zero
			if (cnt_off[j] >= min_deg && mp_raw_len(r, i, j) >= min_len) {
				uint64_t t = cnt_off[j];
				cnt_off[j] = m->n_up, m->n_up += t, ++n_off;
			} else cnt_off[j] = (uint32_t)-1;
		}
		assert(n_off == g->lvl_off[i + 1] - g->lvl_off[i]);
		assert(m->n_up < UINT32_MAX - 1);
		m->up = kom_calloc(uint64_t, m->n_up);

		// populate m->a and compute curr
		curr = kom_calloc(uint64_t, n0);
		sf1 = kom_calloc(uint64_t, (n1 + 63) / 64); // seed frontier, a bit array
		for (j = acc_head[i]; j < acc_head[i + 1]; ++j) { // from string heads
			int32_t str_id = str_by_lvl[j];
			uint64_t k = r->head[str_id].head >> 8;
			uint64_t off5 = !(k&1)? 0 : mp_raw_strlen(r, str_id);
			uint64_t e = mp_pack_edge(g->id_shift, n_node + str_id, off5, k&1);
			if (cnt_off[k>>1] == (uint32_t)-1) curr[k>>1] = e;
			else m->up[cnt_off[k>>1]++] = e;
		}
		for (j = 0, n_sf1 = 0; j < n1; ++j) { // from the parent level
			uint64_t o, st, en, off = 0, len1;
			int32_t n_short = 0;
			len1 = mp_raw_len(r, i + 1, j);
			if (len1 < min_len) continue;
			st = bpa_get(&l1->off, j);
			en = bpa_get(&l1->off, j + 1);
			for (o = st; o < en; ++o) {
				uint64_t k, len0, off5, off5_pre, rev_pre, off5_rel, e;
				k = bpa_get(&l1->a, o); // id0<<1|rev
				len0 = mp_raw_len(r, i, k>>1); // length of id0
				if (len0 < min_len) { off += len0; ++n_short; continue; } // cut_off[k>>1]==(uint32_t)-1; no need to set curr[k>>1] as it is not used later
				off5 = k&1? off + len0 : off; // offset of the 5'-end of id0
				off5_pre = (prev[j] & ((1ULL<<g->id_shift) - 1)) >> 1; // 5'-end offset of the parent node
				rev_pre = prev[j] & 1; // strand of the parent node
				off5_rel = rev_pre? off5_pre - off5 : off5_pre + off5; // 5'-end offset of id0 relative to the parent node
				e = mp_pack_edge(g->id_shift, prev[j]>>g->id_shift, off5_rel, (k&1) ^ rev_pre); // final edge info
				if (cnt_off[k>>1] == (uint32_t)-1) curr[k>>1] = e;
				else m->up[cnt_off[k>>1]++] = e;
				off += len0;
			}
			if (n_short > 0 && len1 <= max_len) // phrase (i+1, j) is in F
				++n_sf1, sf1[j>>6] |= 1ULL<<(j&0x3f);
		}
		for (j = 0, t = g->lvl_off[i]; j < n0; ++j) // populate curr[] with multiple parents
			if (cnt_off[j] != (uint32_t)-1)
				curr[j] = mp_pack_edge(g->id_shift, t++, 0, 0);

		// collect seeds at level i+1
		if (i < r->n_lvl - 1 && n_sf1 > 0) {
			uint64_t k;
			mp_lvlm_t *m1 = &g->lvl[i + 1];
			m1->n_front = n_sf1;
			m1->is_seed = sf1;
			m1->pos = kom_malloc(uint64_t, m1->n_front);
			for (j = k = 0; j < n1; ++j)
				if (sf1[j>>6]>>(j&0x3f)&1)
					m1->pos[k++] = prev[j];
		} else free(sf1);

		free(prev);
		prev = curr;

		// populate m->off
		if (n_off > 0) {
			bpa_init(&m->off, mp_ceil_log2_u64(m->n_up + 1), n_off + 1);
			for (j = 0, n_off = 0, t = 0; j < n0; ++j) {
				if (cnt_off[j] == (uint32_t)-1) continue;
				bpa_set0(&m->off, n_off, t);
				t = cnt_off[j], ++n_off;
			}
			bpa_set0(&m->off, n_off, t);
		}
		free(cnt_off);
	}
	if (r->n_lvl >= 2) { // collect seeds at level 1
		uint64_t j, k, n0 = r->lvl[1].off.sz - 1;
		mp_lvlm_t *m = &g->lvl[1];
		for (j = k = 0; j < n0; ++j) {
			uint64_t len = mp_raw_len(r, 1, j);
			if (len >= min_len && len <= max_len)
				++k;
		}
		if (k > 0) {
			m->n_front = k;
			m->is_seed = kom_calloc(uint64_t, (n0 + 63) / 64);
			m->pos = kom_malloc(uint64_t, k);
			for (j = k = 0; j < n0; ++j) {
				uint64_t len = mp_raw_len(r, 1, j);
				if (len >= min_len && len <= max_len) {
					m->is_seed[j>>6] |= 1ULL << (j&0x3f);
					m->pos[k++] = prev[j];
				}
			}
		}
	}
	free(prev);
	free(str_by_lvl);
	mp_up_find_seed(r, min_len, max_len, keep_len, g);
	return g;
}

static mp_upidx_t *mp_up_index_collate(mp_upidx_pre_t *g, int32_t min_len, int32_t max_len, int32_t keep_len) // NB: g is destroyed here
{
	int32_t i;
	uint64_t n_off, t, s;
	mp_upidx_t *h;

	h = kom_calloc(mp_upidx_t, 1);
	h->min_len = min_len, h->max_len = max_len;
	h->id_shift = g->id_shift, h->n_lvl = g->n_lvl, h->n_str = g->n_str;
	h->l_labels = g->l_labels, h->labels = g->labels, h->str_len = g->str_len;
	h->str_label = mp_label_split(h->n_str, h->labels);
	memcpy(h->lvl_off, g->lvl_off, MP_LVL_MAX * sizeof(uint64_t));
	for (i = 1, h->n_up = n_off = h->n_seed = 0; i < g->n_lvl; ++i) {
		const mp_lvlm_t *m = &g->lvl[i];
		assert(m->off.sz == 0 || m->off.sz - 1 == g->lvl_off[i + 1] - g->lvl_off[i]);
		h->n_up += m->n_up, h->n_seed += m->n_front;
		n_off += m->off.sz? m->off.sz - 1 : 0;
	}

	// collate off
	if (n_off > 0)
		bpa_init(&h->off, mp_ceil_log2_u64(h->n_up + 1), n_off + 1);
	for (i = 1, t = s = 0; i < g->n_lvl; ++i) {
		mp_lvlm_t *m = &g->lvl[i];
		uint64_t j, n = m->off.sz? m->off.sz - 1 : 0;
		for (j = 0; j < n; ++j) {
			uint64_t x = bpa_get(&m->off, j);
			bpa_set0(&h->off, s + j, t + x);
		}
		s += n, t += m->n_up;
		free(m->off.a);
	}
	if (n_off > 0)
		bpa_set0(&h->off, s, t);

	// collate up
	h->up = kom_malloc(uint64_t, h->n_up);
	for (i = 1, t = 0; i < g->n_lvl; ++i) {
		mp_lvlm_t *m = &g->lvl[i];
		if (m->n_up > 0)
			memcpy(&h->up[t], m->up, m->n_up * 8);
		t += m->n_up;
		free(m->up);
	}

	// collate seed
	h->seed = kom_malloc(mp128_t, h->n_seed);
	h->seed_len = keep_len? kom_malloc(uint32_t, h->n_seed) : 0;
	for (i = 1, t = 0; i < g->n_lvl; ++i) {
		mp_lvlm_t *m = &g->lvl[i];
		if (m->n_front > 0) {
			memcpy(&h->seed[t], m->h64_pos, m->n_front * sizeof(mp128_t));
			if (keep_len) memcpy(&h->seed_len[t], m->seed_len, m->n_front * 4);
		}
		t += m->n_front;
		free(m->h64_pos);
		free(m->seed_len);
	}
	if (h->n_seed > 1) {
		if (keep_len) {
			mp192_t *tmp = kom_calloc(mp192_t, h->n_seed);
			for (t = 0; t < h->n_seed; ++t)
				tmp[t].x = h->seed[t].x, tmp[t].y = h->seed[t].y, tmp[t].z = h->seed_len[t];
			radix_sort_mp192x(tmp, tmp + h->n_seed);
			for (t = 0; t < h->n_seed; ++t)
				h->seed[t].x = tmp[t].x, h->seed[t].y = tmp[t].y, h->seed_len[t] = tmp[t].z;
			free(tmp);
		} else {
			radix_sort_mp128x(h->seed, h->seed + h->n_seed);
		}
	}
	free(g);
	return h;
}

mp_upidx_t *mp_up_index(mp_raw_t *r, int32_t min_len, int32_t max_len, int32_t min_deg, int32_t keep_seed_len, int32_t free_raw)
{
	mp_upidx_pre_t *g;
	if (min_deg > 2) min_deg = 2;
	if (min_deg < 1) min_deg = 1;
	g = mp_up_index_pre(r, min_len, max_len, min_deg, keep_seed_len);
	if (free_raw) mp_raw_destroy(r);
	return mp_up_index_collate(g, min_len, max_len, keep_seed_len);
}

void mp_up_destroy(mp_upidx_t *g)
{
	if (g == 0) return;
	free(g->str_len); free(g->str_label); free(g->labels);
	free(g->seed); free(g->seed_len); free(g->up); free(g->off.a);
	free(g);
}

mp_upidx_t *mp_up_index_strings(int32_t n_str, uint64_t *len, const char **str0, int32_t min_len, int32_t max_len, int32_t min_deg)
{
	uint64_t i, head, sum = 0, max = 0;
	int32_t j, bit_chunk;
	uint8_t *str;
	mp_build_t *b;
	mp_raw_t *r;
	for (j = 0; j < n_str; ++j)
		sum += len[j], max = max > len[j]? max : len[j];
	str = kom_malloc(uint8_t, max);
	b = mp_build_init(MP_AT_NT);
	bit_chunk = mp_ceil_log2_u64(sum);
	if (bit_chunk < 13) bit_chunk = 13;
	if (bit_chunk > 20) bit_chunk = 20;
	for (j = 0; j < n_str; ++j) {
		char name[20];
		for (i = 0; i < len[j]; ++i)
			str[i] = kom_nt4_table[(uint8_t)str0[j][i]];
		assert(len[j] > 0);
		head = mp_pn_parse(MP_LVL_MAX, b->lvl, len[j], str, 0, bit_chunk);
		snprintf(name, 19, "set#0#%d", j + 1);
		mp_build_add_label(b, name, head);
	}
	free(str);
	r = mp_raw_from_build(b, 1); // b is freed here
	return mp_up_index(r, min_len, max_len, min_deg, 1, 1); // r is freed here
}

mp_liftr_t *mp_up_build_liftr(const mp_upidx_t *q)
{ // map each node to the full sequence (i.e., the root) if there is only one path
	uint64_t q_n_node = q->lvl_off[q->n_lvl];
	uint64_t offmask = (1ULL << q->id_shift) - 1;
	mp_liftr_t *ql;
	int64_t vq;
	int32_t l = q->n_lvl - 1;
	if (q_n_node == 0 || q->off.a == 0) return 0;
	ql = kom_calloc(mp_liftr_t, q_n_node);
	for (vq = (int64_t)q_n_node - 1; vq >= 0; --vq) {
		uint64_t sq = bpa_get(&q->off, vq), eq = bpa_get(&q->off, vq + 1);
		while (l > 0 && (uint64_t)vq < q->lvl_off[l]) --l;
		ql[vq].lvl = l;
		if (eq - sq == 1) { // only if there is only one parent
			uint64_t x = q->up[sq]; // edge
			uint64_t p = x >> q->id_shift; // parent ID
			uint64_t off1 = (x & offmask) >> 1;
			int32_t rev1 = (int32_t)(x & 1);
			ql[vq].p1 = x;
			ql[vq].p1_lvl = p >= q_n_node? q->n_lvl : ql[p].lvl;
			if (p >= q_n_node) { // p is a string ID
				ql[vq].root = x;
			} else if (ql[p].root != 0) {
				uint64_t y = ql[p].root;
				uint64_t r = y >> q->id_shift;
				uint64_t off2 = (y & offmask) >> 1;
				int32_t rev2 = (int32_t)(y & 1);
				uint64_t off_new = rev2? off2 - off1 : off2 + off1;
				ql[vq].root = mp_pack_edge(q->id_shift, r, off_new, rev2 ^ rev1);
			}
		}
	}
	return ql;
}
