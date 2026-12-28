#include <assert.h>
#include <stdio.h>
#include "mppriv.h"
#include "kommon.h"
#include "ksort.h"

#define mp64_key(a) (a)
KRADIX_SORT_INIT(mp64, uint64_t, mp64_key, 8)

#define hit_key(a) ((a).key)
KRADIX_SORT_INIT(mp_hit, mp_hit_t, hit_key, 8)

#define hit_te(a) ((a).te)
KRADIX_SORT_INIT(mp_te, mp_hit_t, hit_te, 8)

void radix_sort_mp128x(mp128_t *st, mp128_t *en);

/********************
 * Index processing *
 ********************/

uint64_t *mp_map_index_seed(const mp_upidx_t *g, int32_t seed_pre)
{
	uint64_t s, t, *seed_idx;
	int32_t shift = 64 - seed_pre;
	assert(seed_pre >= 1 && seed_pre <= 30);
	seed_idx = kom_calloc(uint64_t, 1ULL<<seed_pre);
	for (t = 1, s = 0; t <= g->n_seed; ++t) { // build seed_idx
		if (t == g->n_seed || g->seed[s].x>>shift != g->seed[t].x>>shift) {
			seed_idx[g->seed[s].x>>shift] = s << 32 | (t - s);
			s = t;
		}
	}
	return seed_idx;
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
	g2->seed_idx = mp_map_index_seed(g, seed_pre);
	return g2;
}

void mp_map_index_destroy(mp_midx_t *g)
{
	mp_up_destroy(g->g);
	free(g->seed_idx);
	free(g);
}

/**********************************
 * Set primary and secondary hits *
 **********************************/

static void mp_sort_hit(int32_t n, mp_hit_t *a, int by_score)
{
	int32_t i;
	mp_hit_t *b;
	mp128_t *tmp;
	if (n <= 1) return;
	tmp = kom_malloc(mp128_t, n);
	for (i = 0; i < n; ++i) {
		tmp[i].x = by_score? a[i].score : a[i].key;
		tmp[i].y = i;
	}
	radix_sort_mp128x(tmp, tmp + n);
	b = kom_malloc(mp_hit_t, n);
	for (i = 0; i < n; ++i)
		b[i] = a[tmp[i].y];
	memcpy(a, b, n * sizeof(mp_hit_t));
	free(b); free(tmp);
}

#define MP_PARENT_UNSET   (-1)
#define MP_PARENT_TMP_PRI (-2)

static int update_sub(mp_hit_t *ri, mp_hit_t *rp, float mask_level, int mask_len, int sub_diff, int uncov_len) // called by mp_set_parent()
{
	int si = ri->qs, ei = ri->qe, sj = rp->qs, ej = rp->qe, min, max, ol;
	if (ej <= si || sj >= ei) return 0;
	min = ej - sj < ei - si? ej - sj : ei - si;
	max = ej - sj > ei - si? ej - sj : ei - si;
	ol = ej <= si || sj >= ei? 0 : (ej < ei? ej : ei) - (sj > si? sj : si);
	if ((double)ol / min - (double)uncov_len / max > mask_level && uncov_len <= mask_len) {
		int cnt_sub = 0, sci = ri->score;
		ri->parent = rp->parent;
		rp->subsc = rp->subsc > sci? rp->subsc : sci;
		if (cnt_sub) ++rp->n_sub;
		return 1;
	} else return 0;
}

void mp_set_parent(float mask_level, int mask_len, int n, mp_hit_t *r, int sub_diff, int hard_mask_level)
{ // TODO: re-examine the logic for variable-length seeds
	int i, j, k, *w;
	uint64_t *cov;
	if (n <= 0) return;
	for (i = 0; i < n; ++i) r[i].id = i;
	cov = kom_malloc(uint64_t, n);
	w = kom_malloc(int, n);
	w[0] = 0, r[0].parent = 0;
	for (i = 1, k = 1; i < n; ++i) {
		mp_hit_t *ri = &r[i];
		int si = ri->qs, ei = ri->qe, n_cov = 0, uncov_len = 0, max_ol, max_j, n_par = 0;
		if (hard_mask_level) goto skip_uncov;
		for (j = 0; j < k; ++j) {
			const mp_hit_t *rp = &r[w[j]];
			int sj = rp->qs, ej = rp->qe;
			if (ej <= si || sj >= ei) continue;
			if (sj < si) sj = si;
			if (ej > ei) ej = ei;
			cov[n_cov++] = (uint64_t)sj<<32 | ej;
		}
		if (n_cov == 0) {
			goto add_primary;
		} else {
			int j, x = si;
			radix_sort_mp64(cov, cov + n_cov);
			for (j = 0; j < n_cov; ++j) {
				if ((int)(cov[j]>>32) > x) uncov_len += (cov[j]>>32) - x;
				x = (int32_t)cov[j] > x? (int32_t)cov[j] : x;
			}
			if (ei > x) uncov_len += ei - x;
		}
skip_uncov:
		for (j = 0, max_ol = 0, max_j = -1; j < k; ++j) { // find the parent with the maximum overlap
			const mp_hit_t *rp = &r[w[j]];
			int sj = rp->qs, ej = rp->qe;
			int ol = ej <= si || sj >= ei? 0 : (ej < ei? ej : ei) - (sj > si? sj : si);
			if (max_ol < ol) max_ol = ol, max_j = j;
		}
		if (max_j >= 0) {
			n_par += update_sub(ri, &r[w[max_j]], mask_level, mask_len, sub_diff, uncov_len);
			for (j = 0; j < k && n_par == 0; ++j) // if no parent found on the longest overlap, try more
				n_par += update_sub(ri, &r[w[j]], mask_level, mask_len, sub_diff, uncov_len);
		}
add_primary:
		if (n_par == 0) w[k++] = i, ri->parent = i, ri->n_sub = 0;
	}
	free(cov);
	free(w);
}

static void mp_sync_hits(int n_regs, mp_hit_t *regs) // called by mp_select_sub()
{
	int *tmp, i, max_id = -1, n_tmp;
	if (n_regs <= 0) return;
	for (i = 0; i < n_regs; ++i)
		max_id = max_id > regs[i].id? max_id : regs[i].id;
	n_tmp = max_id + 1;
	tmp = kom_malloc(int, n_tmp);
	for (i = 0; i < n_tmp; ++i) tmp[i] = -1;
	for (i = 0; i < n_regs; ++i)
		if (regs[i].id >= 0) tmp[regs[i].id] = i;
	for (i = 0; i < n_regs; ++i) {
		mp_hit_t *r = &regs[i];
		r->id = i;
		if (r->parent == MP_PARENT_TMP_PRI)
			r->parent = i;
		else if (r->parent >= 0 && tmp[r->parent] >= 0)
			r->parent = tmp[r->parent];
		else r->parent = MP_PARENT_UNSET;
	}
	free(tmp);
}

void mp_select_sub(float pri_ratio, int min_diff, int best_n, int *n_, mp_hit_t *r)
{
	if (pri_ratio > 0.0f && *n_ > 0) {
		uint64_t mask33 = (1ULL<<33) - 1;
		int i, k, n = *n_;
		uint8_t *keep = kom_calloc(uint8_t, n);
		int32_t *n_2nd = kom_calloc(int32_t, n);
		for (i = 0; i < n; ++i) {
			int p = r[i].parent;
			if (p == i) {
				keep[i] = 1;
			} else if (n_2nd[p] < best_n) {
				int32_t exp_sc = r[p].score;
				if (r[i].score >= exp_sc * pri_ratio || r[i].score + min_diff >= exp_sc) {
					if (!(r[i].qs == r[p].qs && r[i].qe == r[p].qe && (r[i].key&mask33) == (r[p].key&mask33) && r[i].ts == r[p].ts && r[i].te == r[p].te))
						keep[i] = 1, ++n_2nd[p];
				}
			}
		}
		for (i = k = 0; i < n; ++i)
			if (keep[i]) r[k++] = r[i];
		free(n_2nd);
		free(keep);
		if (k != n) mp_sync_hits(k, r);
		*n_ = k;
	}
}

/***********
 * Mapping *
 ***********/

typedef struct {
	int32_t n, m;
	mp_hit_t *a;
} mp_mbucket_t;

static inline int32_t mp_map_level(int32_t n_lvl, const uint64_t *lvl_off, uint64_t x)
{
	int32_t i;
	for (i = 0; i <= n_lvl; ++i)
		if (lvl_off[i] > x)
			break;
	return i - 1;
}

mp_qlift_t *mp_map_build_qlift(const mp_upidx_t *q)
{
	uint64_t q_n_node = q->lvl_off[q->n_lvl];
	uint64_t offmask = (1ULL << q->id_shift) - 1;
	mp_qlift_t *ql;
	int64_t vq;
	int32_t l = q->n_lvl - 1;
	if (q_n_node == 0 || q->off.a == 0) return 0;
	ql = kom_calloc(mp_qlift_t, q_n_node);
	for (vq = (int64_t)q_n_node - 1; vq >= 0; --vq) {
		uint64_t sq = bpa_get(&q->off, vq), eq = bpa_get(&q->off, vq + 1);
		while (l > 0 && (uint64_t)vq < q->lvl_off[l]) --l;
		ql[vq].lvl = l;
		if (eq - sq == 1) {
			uint64_t x = q->up[sq];
			uint64_t p = x >> q->id_shift;
			uint64_t off1 = (x & offmask) >> 1;
			int32_t rev1 = (int32_t)(x & 1);
			ql[vq].p1 = x;
			ql[vq].p1_lvl = p >= q_n_node? q->n_lvl : ql[p].lvl;
			if (p >= q_n_node) {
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

static inline void mp_map_apply_qedge(uint64_t offmask_q, int32_t id_shift, uint64_t x, mp_hit_t *h)
{
	uint64_t off5 = (x & offmask_q) >> 1;
	h->key = (x >> id_shift) << 33 | ((h->key & ((1ULL << 33) - 1)) ^ (x & 1));
	if (x & 1) { int64_t tmp = h->qs; h->qs = off5 - h->qe; h->qe = off5 - tmp; }
	else { h->qs += off5; h->qe += off5; }
}

static void mp_map_push_qroot_rec(const mp_mopt_t *opt, const mp_upidx_t *q, const mp_qlift_t *ql, mp_mbucket_t *bmax, mp_hit_t h, int32_t *budget)
{
	uint64_t q_n_node = q->lvl_off[q->n_lvl];
	uint64_t offmask_q = (1ULL << q->id_shift) - 1;
	uint64_t vq = h.key >> 33;
	while (vq < q_n_node) {
		if (ql && ql[vq].root != 0) {
			mp_map_apply_qedge(offmask_q, q->id_shift, ql[vq].root, &h);
			break;
		}
		if (ql && ql[vq].p1 != 0) {
			mp_map_apply_qedge(offmask_q, q->id_shift, ql[vq].p1, &h);
			vq = h.key >> 33;
		} else {
			uint64_t sq = bpa_get(&q->off, vq), eq = bpa_get(&q->off, vq + 1), dq = eq - sq, k;
			if (dq == 0 || dq > (uint64_t)opt->max_deg || (int64_t)dq > *budget) return;
			for (k = sq; k < eq && *budget > 0; ++k) {
				mp_hit_t h2 = h;
				mp_map_apply_qedge(offmask_q, q->id_shift, q->up[k], &h2);
				mp_map_push_qroot_rec(opt, q, ql, bmax, h2, budget);
			}
			return;
		}
	}
	if (*budget <= 0) return;
	--(*budget);
	kom_grow(mp_hit_t, bmax->a, bmax->n, bmax->m);
	bmax->a[bmax->n++] = h;
}

static inline void mp_map_push_lift_q(const mp_upidx_t *q, const mp_qlift_t *ql, mp_mbucket_t *b, mp_hit_t h, int32_t lt, int32_t lq)
{
	uint64_t q_n_node = q->lvl_off[q->n_lvl];
	uint64_t offmask_q = (1ULL << q->id_shift) - 1;
	uint64_t vq = h.key >> 33;
	mp_mbucket_t *bn;
	while (lq < lt && vq < q_n_node && ql[vq].p1 != 0) {
		mp_map_apply_qedge(offmask_q, q->id_shift, ql[vq].p1, &h);
		lq = ql[vq].p1_lvl;
		vq = h.key >> 33;
	}
	bn = &b[lt + lq];
	kom_grow(mp_hit_t, bn->a, bn->n, bn->m);
	bn->a[bn->n++] = h;
}

static uint64_t mp_map_seeding(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q, const mp_qlift_t *ql, mp_mbucket_t *b) // t for target; q for query
{
	int32_t shift = 64 - t->seed_pre, l_max = t->g->n_lvl + q->n_lvl;
	uint64_t i, n_anchor = 0, offmask_g = (1ULL<<t->g->id_shift) - 1, offmask_q = (1ULL<<q->id_shift) - 1;
	uint64_t t_n_node = t->g->lvl_off[t->g->n_lvl], q_n_node = q->lvl_off[q->n_lvl];
	if (q->n_seed == 0) return 0;
	assert(q->seed_len);
	for (i = 0; i < q->n_seed; ++i) {
		const mp128_t *sq = &q->seed[i];
		uint64_t x = t->seed_idx[sq->x >> shift];
		uint32_t j, off = x>>32, n = (uint32_t)x;
		for (j = 0; j < n; ++j) {
			const mp128_t *st = &t->g->seed[off + j];
			if (sq->x == st->x) {
				uint32_t slen = q->seed_len[i];
				uint64_t ut = st->y >> t->g->id_shift, vq = sq->y >> q->id_shift;
				mp_hit_t h;
				int64_t ot = (st->y&offmask_g)>>1, oq = (sq->y&offmask_q)>>1;
				if ((st->y&1) && ot < slen)
					continue; // may happen under hash collision
				memset(&h, 0, sizeof(h));
				h.key = vq<<33 | ut<<1 | ((sq->y ^ st->y) & 1);
				h.ts = st->y&1? ot - slen : ot;
				h.te = st->y&1? ot : ot + slen;
				h.qs = sq->y&1? oq - slen : oq;
				h.qe = sq->y&1? oq : oq + slen;
				h.score = slen, h.cnt = 1;
				if (ut >= t_n_node) {
					int32_t budget = opt->max_deg;
					mp_map_push_qroot_rec(opt, q, ql, &b[l_max], h, &budget);
				} else {
					int32_t lt = mp_map_level(t->g->n_lvl, t->g->lvl_off, ut);
					int32_t lq = vq >= q_n_node? q->n_lvl : ql[vq].lvl;
					mp_map_push_lift_q(q, ql, b, h, lt, lq);
				}
				++n_anchor;
			} else if (st->x > sq->x) {
				break;
			}
		}
	}
	return n_anchor;
}

static void mp_map_flip_tpos(int32_t n, mp_hit_t *a)
{
	int32_t j;
	for (j = 0; j < n; ++j) {
		int64_t t = a[j].ts;
		a[j].ts = INT64_MAX - a[j].te;
		a[j].te = INT64_MAX - t;
	}
}

static inline void mp_map_chain2hit(int32_t n_a, mp_hit_t *a, int32_t score, mp_hit_t *h)
{
	int32_t k;
	memset(h, 0, sizeof(*h));
	h->key = a[0].key;
	h->score = score;
	for (k = 0; k < n_a; ++k)
		h->cnt += a[k].cnt;
	h->qs = a[0].qs, h->qe = a[n_a-1].qe;
	if (h->key&1) {
		mp_map_flip_tpos(n_a, a);
		h->ts = a[n_a-1].ts, h->te = a[0].te;
	} else {
		h->ts = a[0].ts, h->te = a[n_a-1].te;
	}
}

static int32_t mp_map_drop_contained_chain(int32_t n, mp_hit_t *h, int32_t max_iter)
{
	int32_t i, j, k, n_flt = 0;
	if (n <= 1) return n;
	radix_sort_mp_te(h, h + n);
	for (i = 1; i < n; ++i) {
		for (j = i - 1, k = 0; j >= 0 && k < max_iter; --j) {
			if (h[j].te <= h[i].ts) break;
			if (h[j].id < 0) continue;
			++k;
			if (h[j].ts >= h[i].ts && h[j].qs >= h[i].qs && h[j].qe <= h[i].qe && h[j].score <= h[i].score) {
				h[j].id = -1, ++n_flt;
			} else if (h[j].te == h[i].te && h[j].ts <= h[i].ts && h[j].qs <= h[i].qs && h[j].qe >= h[i].qe && h[i].score <= h[j].score) {
				h[i].id = -1, ++n_flt;
				break;
			}
		}
	}
	if (n_flt == 0) return n;
	for (i = k = 0; i < n; ++i)
		if (h[i].id >= 0)
			h[k++] = h[i];
	return k;
}

static void mp_map_chain_level(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q, mp_mbucket_t *bl, int32_t l)
{
	int32_t i0, i, k, l_max = t->g->n_lvl + q->n_lvl;
	int32_t bw = l < l_max? opt->bw_mid : opt->bw;
	int32_t max_gap = l < l_max? opt->max_gap_mid : opt->max_gap;
	int32_t max_sc = 0;
	if (bl->n == 0) return;
	mp_sort_hit(bl->n, bl->a, 0);
	for (i0 = 0, i = 1, k = 0; i <= bl->n; ++i) {
		if (i == bl->n || bl->a[i0].key != bl->a[i].key) {
			int32_t j, sc, n_u, k0 = k;
			uint64_t *u, u0;
			mp_hit_t *a;
			if (i - i0 == 1) {
				if (l == l_max && opt->min_chn_sc > 0 && max_sc >= opt->min_chn_sc && bl->a[i0].score < opt->min_chn_sc) {
					i0 = i;
					continue;
				}
				bl->a[k] = bl->a[i0];
				bl->a[k].id = bl->a[k].parent = bl->a[k].subsc = bl->a[k].n_sub = 0;
				if (bl->a[k].score > max_sc) max_sc = bl->a[k].score;
				++k;
				i0 = i;
				continue;
			}
			if (l == l_max && opt->min_chn_sc > 0 && max_sc >= opt->min_chn_sc) {
				int64_t sum = 0;
				for (j = i0; j < i; ++j) sum += bl->a[j].score;
				if (sum < opt->min_chn_sc) {
					i0 = i;
					continue;
				}
			}
			if (bl->a[i0].key&1)
				mp_map_flip_tpos(i - i0, &bl->a[i0]);
			radix_sort_mp_te(&bl->a[i0], &bl->a[i]);
			sc = mp_lchain_check(max_gap, bw, opt->chn_gap_scale, i - i0, &bl->a[i0]);
			if (sc < 0)
				mp_lchain_dp(max_gap, bw, opt->max_chn_skip, opt->max_chn_iter, 1, opt->chn_gap_scale, i - i0, &bl->a[i0], &n_u, &u);
			else n_u = 1, u0 = (uint64_t)sc<<32 | (i - i0), u = &u0;
			for (j = 0, a = &bl->a[i0]; j < n_u; ++j) {
				int32_t n_a = (uint32_t)u[j];
				mp_hit_t h;
				mp_map_chain2hit(n_a, a, u[j]>>32, &h);
				if (h.score > max_sc) max_sc = h.score;
				bl->a[k++] = h;
				a += n_a;
			}
			if (u != &u0) free(u);
			if (k - k0 > 1) k = k0 + mp_map_drop_contained_chain(k - k0, &bl->a[k0], 100);
			i0 = i;
		}
	}
	bl->n = k;
	if (l == l_max && opt->min_chn_sc > 0 && max_sc >= opt->min_chn_sc) {
		for (i = k = 0; i < bl->n; ++i)
			if (bl->a[i].score >= opt->min_chn_sc)
				bl->a[k++] = bl->a[i];
		bl->n = k;
	}
}

static int32_t mp_map_prune_mid(float pri_ratio, int32_t min_diff, int32_t best_n, int32_t n, mp_hit_t *a)
{
	int32_t cov[4096];
	float top_dens[4096];
	int32_t i, k, b_shift = 7, n_bin;
	int64_t max_qe = 0;
	if (pri_ratio <= 0.0f || n <= 1) return n;
	for (i = 0; i < n; ++i)
		if (a[i].qe > max_qe) max_qe = a[i].qe;
	if (max_qe <= 0) return n;
	while ((max_qe >> b_shift) >= 4096) ++b_shift;
	n_bin = (int32_t)((max_qe - 1) >> b_shift) + 1;
	memset(cov, 0, n_bin * sizeof(int32_t));
	memset(top_dens, 0, n_bin * sizeof(float));
	for (i = k = 0; i < n; ++i) {
		int32_t b0 = a[i].qs > 0? (int32_t)(a[i].qs >> b_shift) : 0;
		int32_t b1 = a[i].qe > a[i].qs? (int32_t)((a[i].qe - 1) >> b_shift) : b0;
		int64_t len = a[i].qe - a[i].qs;
		float dens = len > 0? (float)a[i].score / (float)len : 1.0f;
		int32_t b, keep = 0;
		if (b1 >= n_bin) b1 = n_bin - 1;
		for (b = b0; b <= b1; ++b) {
			if (cov[b] == 0) { keep = 1; break; }
			if (cov[b] <= best_n) {
				float exp_sc = top_dens[b] * (float)len;
				if ((float)a[i].score >= exp_sc * pri_ratio || (float)(a[i].score + min_diff) >= exp_sc) {
					keep = 1;
					break;
				}
			}
		}
		if (keep) {
			for (b = b0; b <= b1; ++b) {
				if (cov[b] == 0) top_dens[b] = dens;
				++cov[b];
			}
			a[k++] = a[i];
		}
	}
	return k;
}

static void mp_map_prune(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q, mp_mbucket_t *bl, int32_t l)
{
	int32_t i0, i, k, l_max = t->g->n_lvl + q->n_lvl;
	int32_t is_mid = l < l_max;
	int32_t best_n = is_mid? opt->best_n_mid : opt->best_n;
	for (i0 = 0, i = 1, k = 0; i <= bl->n; ++i) {
		if (i == bl->n || bl->a[i0].key>>33 != bl->a[i].key>>33) {
			int32_t n = i - i0;
			mp_hit_t *a = &bl->a[i0];
			if (is_mid) {
				if (opt->pri_ratio > 0.0f && n > 1) {
					mp_sort_hit(n, a, 1);
					kom_reverse(mp_hit_t, n, a);
					n = mp_map_prune_mid(opt->pri_ratio, 31, best_n, n, a);
				}
			} else {
				mp_sort_hit(n, a, 1);
				kom_reverse(mp_hit_t, n, a);
				mp_set_parent(opt->mask_level, INT32_MAX, n, a, 5, 0);
				mp_select_sub(opt->pri_ratio, 31, best_n, &n, a);
			}
			memmove(&bl->a[k], a, n * sizeof(mp_hit_t));
			k += n;
			i0 = i;
		}
	}
	bl->n = k;
}

#define MP_PROP_BATCH 32

typedef struct {
	int32_t i0, i, lt, lq, lt2, lq2;
	uint64_t vt, vq, st, et, sq, eq;
} mp_prop_item_t;

void mp_map_propagate(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q, const mp_qlift_t *ql, mp_mbucket_t *b, int32_t l)
{
	uint64_t mask33 = (1ULL<<33) - 1;
	uint64_t t_n_node = t->g->lvl_off[t->g->n_lvl], q_n_node = q->lvl_off[q->n_lvl];
	uint64_t offmask_t = (1ULL<<t->g->id_shift) - 1, offmask_q = (1ULL<<q->id_shift) - 1;
	int32_t l_max = t->g->n_lvl + q->n_lvl;
	int32_t i0 = 0, i = 1;
	mp_mbucket_t *bl = &b[l], *bn;
	mp_prop_item_t buf[MP_PROP_BATCH];
	if (l == l_max || bl->n == 0) return;
	while (i0 < bl->n) {
		int32_t nb = 0, m;
		while (i0 < bl->n && nb < MP_PROP_BATCH) { // stage 1: group keys and prefetch t->g->off
			mp_prop_item_t *it = &buf[nb++];
			while (i < bl->n && bl->a[i0].key>>1 == bl->a[i].key>>1) ++i;
			it->i0 = i0, it->i = i;
			it->vt = (bl->a[i0].key & mask33) >> 1;
			it->vq = bl->a[i0].key >> 33;
			if (it->vt < t_n_node && t->g->off.a)
				bpa_prefetch(&t->g->off, it->vt);
			i0 = i, ++i;
		}
		for (m = 0; m < nb; ++m) { // stage 2: decode degree ranges and prefetch t->g->up[st]
			mp_prop_item_t *it = &buf[m];
			it->lt = it->vt >= t_n_node? t->g->n_lvl : mp_map_level(t->g->n_lvl, t->g->lvl_off, it->vt);
			it->lq = it->vq >= q_n_node? q->n_lvl : ql[it->vq].lvl;
			it->lt2 = it->lt < t->g->n_lvl? it->lt : MP_LVL_MAX;
			it->lq2 = it->lq < q->n_lvl? it->lq : MP_LVL_MAX;
			it->st = it->lt < t->g->n_lvl && t->g->off.a? bpa_get(&t->g->off, it->vt) : 0;
			it->et = it->lt < t->g->n_lvl && t->g->off.a? bpa_get(&t->g->off, it->vt + 1) : 0;
			it->sq = it->lq < q->n_lvl && q->off.a? bpa_get(&q->off, it->vq) : 0;
			it->eq = it->lq < q->n_lvl && q->off.a? bpa_get(&q->off, it->vq + 1) : 0;
			if (it->lt2 <= it->lq2 && it->et > it->st && it->et - it->st <= (uint64_t)opt->max_deg)
				__builtin_prefetch(&t->g->up[it->st], 0, 0);
		}
		for (m = 0; m < nb; ++m) { // stage 3: expand
			mp_prop_item_t *it = &buf[m];
			uint64_t dt = it->et - it->st, dq = it->eq - it->sq, k;
			int32_t j;
			mp_hit_t h;
			if (it->lt2 < MP_LVL_MAX && it->lq2 < MP_LVL_MAX && dt * dq > (uint64_t)opt->max_deg_prod)
				continue;
			if (it->lt2 <= it->lq2) { // along t
				if (dt > (uint64_t)opt->max_deg) continue;
				for (j = it->i0; j < it->i; ++j) {
					const mp_hit_t *hj = &bl->a[j];
					int has_qroot = (it->vq >= q_n_node) || (ql && ql[it->vq].root != 0);
					mp_hit_t hq = *hj;
					if (has_qroot && it->vq < q_n_node)
						mp_map_apply_qedge(offmask_q, q->id_shift, ql[it->vq].root, &hq);
					for (k = it->st; k < it->et; ++k) {
						uint64_t x = t->g->up[k], tmp;
						uint64_t off5 = (x & offmask_t) >> 1;
						uint64_t ut = x >> t->g->id_shift;
						if (ut >= t_n_node) {
							if (has_qroot) {
								h = hq;
								h.key = (hq.key & ~mask33) | ut << 1 | ((x ^ hq.key) & 1);
								if (x&1) tmp = h.ts, h.ts = off5 - h.te, h.te = off5 - tmp;
								else h.ts += off5, h.te += off5;
								bn = &b[l_max];
								kom_grow(mp_hit_t, bn->a, bn->n, bn->m);
								bn->a[bn->n++] = h;
							} else {
								int32_t budget = opt->max_deg;
								h = *hj;
								h.key = it->vq << 33 | ut << 1 | ((x ^ hj->key) & 1);
								if (x&1) tmp = h.ts, h.ts = off5 - h.te, h.te = off5 - tmp;
								else h.ts += off5, h.te += off5;
								mp_map_push_qroot_rec(opt, q, ql, &b[l_max], h, &budget);
							}
						} else {
							h = *hj;
							h.key = it->vq << 33 | ut << 1 | ((x ^ hj->key) & 1);
							if (x&1) tmp = h.ts, h.ts = off5 - h.te, h.te = off5 - tmp;
							else h.ts += off5, h.te += off5;
							mp_map_push_lift_q(q, ql, b, h, mp_map_level(t->g->n_lvl, t->g->lvl_off, ut), it->lq);
						}
					}
				}
			} else { // along q
				if (dq > (uint64_t)opt->max_deg) continue;
				for (j = it->i0; j < it->i; ++j) {
					for (k = it->sq; k < it->eq; ++k) {
						uint64_t x = q->up[k];
						uint64_t uq = x >> q->id_shift;
						h = bl->a[j];
						mp_map_apply_qedge(offmask_q, q->id_shift, x, &h);
						mp_map_push_lift_q(q, ql, b, h, it->lt, uq >= q_n_node? q->n_lvl : ql[uq].lvl);
					}
				}
			}
		}
	}
}

mp_hit_t *mp_map_grammar_chain(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q, int32_t *n_hit)
{
	int32_t i, l_max = t->g->n_lvl + q->n_lvl;
	mp_hit_t *ret;
	mp_mbucket_t *b;
	mp_qlift_t *ql;
	*n_hit = 0;
	if (t->g->n_seed == 0 || q->n_seed == 0) return 0;
	ql = mp_map_build_qlift(q);
	b = kom_calloc(mp_mbucket_t, l_max + 1);
	mp_map_seeding(opt, t, q, ql, b);
	for (i = 2; i <= l_max; ++i) {
		mp_map_chain_level(opt, t, q, &b[i], i);
		mp_map_prune(opt, t, q, &b[i], i);
		if (i < l_max) {
			mp_map_propagate(opt, t, q, ql, b, i);
			free(b[i].a);
			b[i].a = 0, b[i].n = b[i].m = 0;
		}
	}
	free(ql);
	*n_hit = b[l_max].n;
	ret = kom_realloc(mp_hit_t, b[l_max].a, b[l_max].n);
	free(b);
	return ret;
}
