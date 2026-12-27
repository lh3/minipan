#include <stdint.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>
#include "mppriv.h"
#include "kommon.h"

void radix_sort_mp128x(mp128_t *st, mp128_t *en);

static int64_t mp_chain_bk_end(int32_t max_drop, const mp128_t *z, const int32_t *f, const int64_t *p, int32_t *t, int64_t k)
{
	int64_t i = z[k].y, end_i = -1, max_i = i;
	int32_t max_s = 0;
	if (i < 0 || t[i] != 0) return i;
	do {
		int32_t s;
		t[i] = 2;
		end_i = i = p[i];
		s = i < 0? z[k].x : (int32_t)z[k].x - f[i];
		if (s > max_s) max_s = s, max_i = i;
		else if (max_s - s > max_drop) break;
	} while (i >= 0 && t[i] == 0);
	for (i = z[k].y; i >= 0 && i != end_i; i = p[i]) // reset modified t[]
		t[i] = 0;
	return max_i;
}

static uint64_t *mp_chain_backtrack(int64_t n, const int32_t *f, const int64_t *p, int32_t *v, int32_t *t, int32_t min_sc, int32_t max_drop, int32_t *n_u_, int32_t *n_v_)
{
	mp128_t *z;
	uint64_t *u;
	int64_t i, k, n_z, n_v;
	int32_t n_u;

	*n_u_ = *n_v_ = 0;
	for (i = 0, n_z = 0; i < n; ++i) // precompute n_z
		if (f[i] >= min_sc) ++n_z;
	if (n_z == 0) return 0;
	z = kom_malloc(mp128_t, n_z);
	for (i = 0, k = 0; i < n; ++i) // populate z[]
		if (f[i] >= min_sc) z[k].x = f[i], z[k++].y = i;
	radix_sort_mp128x(z, z + n_z);

	memset(t, 0, n * 4);
	for (k = n_z - 1, n_v = n_u = 0; k >= 0; --k) { // precompute n_u
		if (t[z[k].y] == 0) {
			int64_t n_v0 = n_v, end_i;
			int32_t sc;
			end_i = mp_chain_bk_end(max_drop, z, f, p, t, k);
			for (i = z[k].y; i != end_i; i = p[i])
				++n_v, t[i] = 1;
			sc = i < 0? z[k].x : (int32_t)z[k].x - f[i];
			if (sc >= min_sc && n_v > n_v0)
				++n_u;
			else n_v = n_v0;
		}
	}
	u = kom_malloc(uint64_t, n_u);
	memset(t, 0, n * 4);
	for (k = n_z - 1, n_v = n_u = 0; k >= 0; --k) { // populate u[]
		if (t[z[k].y] == 0) {
			int64_t n_v0 = n_v, end_i;
			int32_t sc;
			end_i = mp_chain_bk_end(max_drop, z, f, p, t, k);
			for (i = z[k].y; i != end_i; i = p[i])
				v[n_v++] = i, t[i] = 1;
			sc = i < 0? z[k].x : (int32_t)z[k].x - f[i];
			if (sc >= min_sc && n_v > n_v0)
				u[n_u++] = (uint64_t)sc << 32 | (n_v - n_v0);
			else n_v = n_v0;
		}
	}
	free(z);
	assert(n_v < INT32_MAX);
	*n_u_ = n_u, *n_v_ = n_v;
	return u;
}

static void compact_a(int32_t n_u, uint64_t *u, int32_t n_v, int32_t *v, mp_hit_t *a)
{
	mp_hit_t *b;
	mp128_t *w;
	uint64_t *u2;
	int64_t i, j, k;

	// write the result to b[]
	b = kom_malloc(mp_hit_t, n_v);
	for (i = 0, k = 0; i < n_u; ++i) {
		int32_t k0 = k, ni = (int32_t)u[i];
		for (j = 0; j < ni; ++j)
			b[k++] = a[v[k0 + (ni - j - 1)]];
	}
	free(v);

	// sort u[] and a[] by the target position, such that adjacent chains may be joined
	w = kom_malloc(mp128_t, n_u);
	for (i = k = 0; i < n_u; ++i) {
		w[i].x = b[k].ts;
		w[i].y = (uint64_t)k<<32 | i;
		k += (int32_t)u[i];
	}
	radix_sort_mp128x(w, w + n_u);
	u2 = kom_malloc(uint64_t, n_u);
	for (i = k = 0; i < n_u; ++i) {
		int32_t j = (int32_t)w[i].y, n = (int32_t)u[j];
		u2[i] = u[j];
		memcpy(&a[k], &b[w[i].y>>32], n * sizeof(mp_hit_t));
		k += n;
	}
	memcpy(u, u2, n_u * 8);
	free(u2); free(w); free(b);
}

// Compute chaining score between two anchors
static inline int32_t comput_sc(const mp_hit_t *ai, const mp_hit_t *aj, int32_t max_dist_x, int32_t max_dist_y, int32_t bw, float chn_pen_gap)
{
	int64_t oq, ot, dd, sc;
	if (ai->qs - aj->qe > max_dist_y) return INT32_MIN;
	if (ai->ts - aj->te > max_dist_x) return INT32_MIN;
	if (ai->qs <= aj->qs || ai->ts <= aj->ts || ai->qe <= aj->qe || ai->te <= aj->te) return INT32_MIN; // one side contained
	oq = aj->qe - ai->qs, ot = aj->te - ai->ts;
	dd = ot > oq? ot - oq : oq - ot;
	if (dd > bw) return INT32_MIN;
	if (ot > 0 || oq > 0) {
		int64_t pt = ot > 0? ot * ai->score / (ai->te - ai->ts) : 0;
		int64_t pq = oq > 0? oq * ai->score / (ai->qe - ai->qs) : 0;
		sc = ai->score - (pt > pq? pt : pq);
	} else sc = ai->score;
	if (dd) { // with a gap
		float lin_pen, log_pen;
		lin_pen = chn_pen_gap * (float)dd;
		log_pen = dd >= 1? mp_log2(dd + 1) : 0.0f;
		sc -= (int)(lin_pen + .5f * log_pen);
	}
	return sc;
}

/* Output:
 *   n_u: #chains
 *   u[]: score<<32 | #anchors (sum of lower 32 bits of u[] is the returned length of a[])
 * a[] is overwritten, possibly smaller than the original a
 */
void mp_lchain_dp(int max_gap, int bw, int max_skip, int max_iter, int min_sc, float chn_pen_gap,
				  int64_t n, mp_hit_t *a, int *n_u_, uint64_t **_u)
{
	int32_t *f, *t, *v, n_u, n_v, mmax_f = 0, max_drop = bw, max_dist_x = max_gap, max_dist_y = max_gap;
	int64_t *p, i, j, max_ii;
	uint64_t *u;

	if (_u) *_u = 0, *n_u_ = 0;
	if (n == 0 || a == 0) return;
	if (max_dist_x < bw) max_dist_x = bw;
	if (max_dist_y < bw) max_dist_y = bw;
	v = kom_malloc(int32_t, n);
	p = kom_malloc(int64_t, n);
	f = kom_malloc(int32_t, n);
	t = kom_calloc(int32_t, n);

	// fill the score and backtrack arrays
	for (i = 0, max_ii = -1; i < n; ++i) {
		int64_t max_j = -1, end_j;
		int32_t max_f = a[i].score, n_skip = 0;
		for (j = i - 1; j >= 0 && j >= i - max_iter; --j) {
			int32_t sc;
			if (a[i].ts - a[j].te >= max_dist_x) break; // NB: this is not exactly right, but the right solution is more complex
			sc = comput_sc(&a[i], &a[j], max_dist_x, max_dist_y, bw, chn_pen_gap);
			if (sc == INT32_MIN) continue;
			sc += f[j];
			if (sc > max_f) {
				max_f = sc, max_j = j;
				if (n_skip > 0) --n_skip;
			} else if (t[j] == (int32_t)i) {
				if (++n_skip > max_skip)
					break;
			}
			if (p[j] >= 0) t[p[j]] = i;
		}
		end_j = j;
		if (max_ii < 0 || a[i].ts - a[max_ii].te > max_dist_x) {
			int32_t max = INT32_MIN;
			max_ii = -1; // the index of the best score. Rescue in case the best is missed due to the max_skip heuristic
			for (j = i - 1; j >= end_j && j >= 0; --j)
				if (max < f[j]) max = f[j], max_ii = j;
		}
		if (max_ii >= 0 && max_ii < end_j) {
			int32_t tmp;
			tmp = comput_sc(&a[i], &a[max_ii], max_dist_x, max_dist_y, bw, chn_pen_gap);
			if (tmp != INT32_MIN && max_f < tmp + f[max_ii])
				max_f = tmp + f[max_ii], max_j = max_ii;
		}
		f[i] = max_f, p[i] = max_j;
		v[i] = max_j >= 0 && v[max_j] > max_f? v[max_j] : max_f; // v[] keeps the peak score up to i; f[] is the score ending at i, not always the peak
		if (max_ii < 0 || (a[i].ts - a[max_ii].te <= max_dist_x && f[max_ii] < f[i]))
			max_ii = i;
		if (mmax_f < max_f) mmax_f = max_f;
	}

	u = mp_chain_backtrack(n, f, p, v, t, min_sc, max_drop, &n_u, &n_v);
	*n_u_ = n_u, *_u = u; // NB: note that u[] may not be sorted by score here
	free(t); free(f); free(p);
	if (n_u == 0) {
		free(v);
		return;
	}
	compact_a(n_u, u, n_v, v, a);
}

int32_t mp_lchain_check(int max_gap, int bw, float chn_pen_gap, int64_t n, const mp_hit_t *a)
{
	int64_t i, f = a[0].score;
	for (i = 1; i < n; ++i) {
		int32_t sc = comput_sc(&a[i], &a[i-1], max_gap, max_gap, bw, chn_pen_gap);
		if (sc == INT32_MIN) return -1; // failed
		f += sc;
	}
	return f;
}
