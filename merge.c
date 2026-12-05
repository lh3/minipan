#include <assert.h>
#include <stdio.h>
#include "mppriv.h"
#include "kommon.h"
#include "xxh-lite.h"

/*****************
 * Name grouping *
 *****************/

typedef struct {
	int32_t *hi, nh_acc[MP_LVL_MAX+1];
	uint64_t *new_head;
} re_strhead_t;

static void group_head_by_level(re_strhead_t *r, int32_t n_str, mp_strhead_t *head)
{
	int32_t i, nh[MP_LVL_MAX];
	r->new_head = kom_calloc(uint64_t, n_str);
	r->hi = kom_calloc(int32_t, n_str);
	memset(nh, 0, sizeof(int32_t) * MP_LVL_MAX);
	for (i = 0; i < n_str; ++i)
		++nh[head[i].head & 0xff];
	for (i = 1, r->nh_acc[0] = 0; i < MP_LVL_MAX; ++i) // accumulative count
		r->nh_acc[i] = r->nh_acc[i-1] + nh[i-1];
	memset(nh, 0, sizeof(int32_t) * MP_LVL_MAX);
	for (i = 0; i < n_str; ++i) {
		int32_t lvl = head[i].head & 0xff;
		r->hi[i] = r->nh_acc[lvl] + nh[lvl]; // the updated d->head[i].head is stored at new_head[hi[i]]
		r->new_head[r->hi[i]] = head[i].head;
		++nh[lvl];
	}
}

/************************
 * Merge raw into build *
 ************************/

static void mp_build_merge0(mp_pn_buf_t *pd, mp_alphabet_t at, const mp_lvlr_t *ld, mp_lvlb_t *l1)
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
		mp_pn_phrase0(pd, str, 0, x - x0, f0, l1);
		x0 = x;
	}
}

static void mp_build_merge1(mp_pn_buf_t *pd, mp_alphabet_t at, const mp_lvlr_t *ld, const mp_lvlb_t *l0, mp_lvlb_t *l1, const uint32_t *map)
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
		mp_pn_phrase1(pd, l0, n_phrase, n_phrase + (x - x0), l1);
		x0 = x;
	}
	assert(pd->l_str == n_phrase);
}

void mp_build_merge(mp_build_t *b, const mp_raw_t *d)
{
	uint64_t k, m_map = 0;
	uint32_t *map = 0;
	int32_t i, j;
	mp_pn_buf_t pd;
	re_strhead_t r;

	assert(d->n_lvl < MP_LVL_MAX - 1);
	group_head_by_level(&r, d->n_str, d->head);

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
		for (j = r.nh_acc[i]; j < r.nh_acc[i+1]; ++j) // update head
			r.new_head[j] = (uint64_t)map[r.new_head[j]>>9] << 9 | (r.new_head[j] & 0x1ff);
	}
	b->n_lvl = b->n_lvl > d->n_lvl? b->n_lvl : d->n_lvl;
	for (i = 0; i < d->n_str; ++i) // keep string labels in order
		mp_build_add_label(b, d->head[i].label, r.new_head[r.hi[i]]);

	free(map);
	free(pd.str);
	free(pd.buf);
	free(r.hi);
	free(r.new_head);
}

mp_build_t *mp_build_from_raw(const mp_raw_t *d)
{
	mp_build_t *b;
	b = mp_build_init(d->at);
	mp_build_merge(b, d);
	return b;
}

/************************************
 * Merge build into build (batched) *
 ************************************/

#define MP_MG_BATCH_SIZE 32
#define MP_MG_STACK_BUF  256

// Phrases in ls->h1 are already canonical (strand >= 0) with their exact fingerprints in ls->f1,
// so merging only needs child-ID remapping (at level 2+), batched lookup/insertion, and copying
// the 2-word fingerprint pair on newly inserted phrases.
static void mp_mergeb_lvl_batch(const htb_uint8_p *a, uint64_t k0, int32_t nb, uint64_t n, const mp_lvlb_t *ls, mp_lvlb_t *ld,
                                int32_t is_lvl1, uint64_t n0_prev, const uint32_t *map_prev, uint32_t *map_cur,
                                mp_id_t **buf, uint64_t *m_buf, const mp_id_t *buf_s)
{
	int32_t j;
	mp_put_t b[MP_MG_BATCH_SIZE];
	mp_id_t n10 = ld->h0? ld->h0->count : 0;

	if (k0 + nb < n) { // prefetch the next batch's arena pointers
		int32_t np = n - (k0 + nb) < MP_MG_BATCH_SIZE? (int32_t)(n - (k0 + nb)) : MP_MG_BATCH_SIZE;
		for (j = 0; j < np; ++j) __builtin_prefetch(a[k0 + nb + j]);
	}
	if (!is_lvl1 && map_prev) {
		uint64_t tot = 0;
		for (j = 0; j < nb; ++j) {
			uint32_t q, m;
			const uint32_t *p = (const uint32_t*)(a[k0 + j] + 4);
			memcpy(&b[j].len, a[k0 + j], 4);
			m = b[j].len >> 2;
			tot += m;
			for (q = 0; q < m; ++q) {
				uint32_t c = p[q] >> 1;
				if (c >= n0_prev) __builtin_prefetch(&map_prev[c - n0_prev]);
			}
		}
		if (tot > *m_buf) {
			if (*buf != buf_s) free(*buf);
			*m_buf = tot + (tot >> 1) + 16;
			*buf = kom_malloc(mp_id_t, *m_buf);
		}
		for (j = 0, tot = 0; j < nb; ++j) {
			uint32_t r, blen = b[j].len, m = blen >> 2;
			const uint32_t *p = (const uint32_t*)(a[k0 + j] + 4);
			mp_id_t *dst = &(*buf)[tot];
			for (r = 0; r < m; ++r) {
				uint32_t c = p[r] >> 1;
				if (c >= n0_prev) c = map_prev[c - n0_prev];
				dst[r] = c << 1 | (p[r] & 1);
			}
			tot += m;
			mp_put_prep(ld, &b[j], blen, dst, XXH3_64bits(dst, blen));
		}
	} else { // level 1, or level 2+ with no child remapping needed
		for (j = 0; j < nb; ++j) {
			uint32_t blen;
			memcpy(&blen, a[k0 + j], 4);
			mp_put_prep(ld, &b[j], blen, a[k0 + j] + 4, XXH3_64bits(a[k0 + j] + 4, blen));
		}
	}
	if (mp_put_batch(ld, nb, b) > 0) { // this looks up ld->h0 first, if it is present
		for (j = 0; j < nb; ++j) {
			if (b[j].absent) { // a new phrase: copy its fingerprints
				uint64_t ks = (k0 + j) << 1, kd = (uint64_t)(b[j].id - n10) << 1;
				kom_grow(mp_fp_t, ld->f1, kd + 1, ld->m_f1);
				ld->f1[kd]     = ls->f1[ks];
				ld->f1[kd | 1] = ls->f1[ks | 1];
			}
		}
	}
	for (j = 0; j < nb; ++j)
		map_cur[k0 + j] = b[j].id;
}

void mp_build_mergeb_batch(mp_build_t *b_dst, mp_build_t *b_src, const uint64_t *n0) // n0[i]: #phrases at level i of b_dst when b_src was parsed
{
	int32_t i, j, id_map = 1;
	uint32_t *map[MP_LVL_MAX];
	mp_id_t buf_s[MP_MG_STACK_BUF], *buf = buf_s;
	uint64_t m_buf = MP_MG_STACK_BUF;

	memset(map, 0, sizeof(map));
	for (i = 1; i < b_src->n_lvl; ++i) {
		mp_lvlb_t *ls = &b_src->lvl[i], *ld = &b_dst->lvl[i];
		uint64_t k, n = ls->h1? ls->h1->count : 0;
		htb_uint8_p *a;
		if (n == 0) { // no new phrase at this level; higher levels may still have some
			if (n0[i] != 0 || ld->h0 != 0 || (ld->h1 && ld->h1->count > 0)) id_map = 0;
			continue;
		}
		if (id_map && n0[i] == 0 && ld->h0 == 0 && (ld->h1 == 0 || ld->h1->count == 0)) {
			// b_dst is empty up through level i: transfer ownership of ls->h1 and ls->f1 in O(1)
			if (ld->h1) htb_destroy(ld->h1);
			free(ld->f1);
			ld->h1 = ls->h1, ld->f1 = ls->f1, ld->m_f1 = ls->m_f1;
			ls->h1 = 0, ls->f1 = 0, ls->m_f1 = 0;
			continue;
		}
		id_map = 0;
		if (ld->h1 == 0) ld->h1 = htb_init(2, 20);
		a = kom_malloc(htb_uint8_p, n);
		htb_get_array(ls->h1, a);
		map[i] = kom_malloc(uint32_t, n);
		for (k = 0; k < n; k += MP_MG_BATCH_SIZE) {
			int32_t nb = n - k < MP_MG_BATCH_SIZE? (int32_t)(n - k) : MP_MG_BATCH_SIZE;
			mp_mergeb_lvl_batch(a, k, nb, n, ls, ld, i == 1, n0[i - 1], map[i - 1], map[i], &buf, &m_buf, buf_s);
		}
		free(a);
	}
	for (j = 0; j < b_src->n_str; ++j) {
		uint64_t h = b_src->head[j].head, id = h >> 9;
		int32_t l = h & 0xff;
		if (id >= n0[l] && map[l]) id = map[l][id - n0[l]];
		mp_build_add_label(b_dst, b_src->head[j].label, id << 9 | (h & 0x1ff));
	}
	b_dst->n_lvl = b_dst->n_lvl > b_src->n_lvl? b_dst->n_lvl : b_src->n_lvl;
	for (i = 0; i < MP_LVL_MAX; ++i) free(map[i]);
	if (buf != buf_s) free(buf);
	mp_build_destroy(b_src); // frees ::h1 and ::f1 only
	free(b_src);
}
