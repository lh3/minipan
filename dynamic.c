#include <assert.h>
#include "mppriv.h"
#include "kommon.h"

static int mp_alphabet_size[5] = { 0xffff, 5, 22, 255, 256 };

void mp_dyn_destroy(mp_dyn_t *d)
{
	int32_t i;
	for (i = 0; i < d->n_lvl; ++i) {
		free(d->lvl[i].off.a);
		free(d->lvl[i].a.a);
	}
	free(d->labels);
	free(d->head);
	free(d);
}

static inline int mp_ceil_log2_u64(uint64_t n)
{
	return n <= 1? 0 : 64 - __builtin_clzll(n - 1);
}

void mp_dyn_b2d1(const mp_lvlb_t *b, mp_lvld_t *d, int is0, uint64_t n_id)
{
	uint64_t i, off;
	htb_uint8_p *a;
	uint64_t tot = is0? b->h0->len : b->h0->len / 4;
	bpa_init(&d->a, mp_ceil_log2_u64(n_id), tot);
	bpa_init(&d->off, mp_ceil_log2_u64(tot + 1), b->h0->count + 1);
	a = kom_calloc(htb_uint8_p, b->h0->count);
	htb_get_array(b->h0, a);
	for (i = 0, off = 0; i < b->h0->count; ++i) {
		uint32_t j, len;
		bpa_set0(&d->off, i, off);
		memcpy(&len, a[i], 4);
		if (is0) {
			const uint8_t *p = a[i] + 4;
			for (j = 0; j < len; ++j)
				bpa_set0(&d->a, off++, p[j]);
		} else {
			const uint32_t *p = (const uint32_t*)a[i] + 1;
			for (j = 0; j < len>>2; ++j)
				bpa_set0(&d->a, off++, p[j]);
		}
	}
	assert(off == tot);
	bpa_set0(&d->off, i, off);
	free(a);
}

mp_dyn_t *mp_dyn_b2d(mp_alphabet_t at, int32_t n_lvl, mp_lvlb_t *lvl, int32_t n_str, const mp_strhead_t *head)
{
	mp_dyn_t *d;
	uint64_t l_labels, n_id_prev;
	int32_t i;

	d = kom_calloc(mp_dyn_t, 1);
	d->at = at;
	d->l_labels = 0;

	for (i = 0; i < n_str; ++i)
		d->l_labels += strlen(head[i].label) + 1;
	d->n_str = n_str;
	d->head = kom_calloc(mp_strhead_t, n_str);
	d->labels = kom_calloc(char, d->l_labels);
	for (i = 0, l_labels = 0; i < n_str; ++i) {
		int32_t l = strlen(head[i].label);
		d->head[i].label = &d->labels[l_labels];
		d->head[i].head = head[i].head;
		memcpy(&d->labels[l_labels], head[i].label, l + 1);
		l_labels += l + 1;
	}

	mp_dyn_b2d1(&lvl[1], &d->lvl[1], 1, mp_alphabet_size[(int)at]);
	n_id_prev = lvl[1].h0->count;
	htb_destroy((htb_map_t*)lvl[1].h0);
	for (i = 2; i < n_lvl; ++i) {
		if (lvl[i].h0 == 0 || lvl[i].h0->count == 0) break;
		mp_dyn_b2d1(&lvl[i], &d->lvl[i], 0, n_id_prev << 1);
		n_id_prev = lvl[i].h0->count;
		htb_destroy((htb_map_t*)lvl[i].h0);
	}
	d->n_lvl = i;
	return d;
}

static void mp_dyn_d2b0(mp_pd_buf_t *pd, const mp_dyn_t *d, mp_lvlb_t *l1)
{
	const mp_lvld_t *l = &d->lvl[1];
	uint64_t i, x0, max_len, n_phrase = l->off.sz - 1;
	uint8_t *str;
	mp_fp_t f0[256];
	assert(d->at == MP_AT_NT);
	for (i = 0, x0 = 0, max_len = 0; i < n_phrase; ++i) { // find the buffer size
		uint64_t x = bpa_get(&l->off, i + 1);
		max_len = max_len > x - x0? max_len : x - x0;
		x0 = x;
	}
	kom_grow(uint32_t, pd->str, (max_len + 3) / 4 - 1, pd->m_str);
	str = (uint8_t*)pd->str;
	mp_gen_fp0(256, f0);
	for (i = 0, x0 = 0; i < n_phrase; ++i) { // find the buffer size
		uint64_t j, x = bpa_get(&l->off, i + 1);
		pd->l_str = 0;
		for (j = 0; j < x - x0; ++j)
			str[j] = bpa_get(&l->a, x0 + j);
		if (d->at == MP_AT_NT) {
			mp_pd_phrase0(pd, str, 0, x - x0, f0, l1);
			assert(pd->str[0] == i<<1);
		}
		x0 = x;
	}
}

static void mp_dyn_d2b1(mp_pd_buf_t *pd, const mp_dyn_t *d, int32_t lvl, const mp_lvlb_t *l0, mp_lvlb_t *l1)
{
	const mp_lvld_t *l = &d->lvl[lvl];
	uint64_t i, x0, max_len, n_phrase = l->off.sz - 1;
	assert(d->at == MP_AT_NT);
	for (i = 0, x0 = 0, max_len = 0; i < n_phrase; ++i) { // find the buffer size
		uint64_t x = bpa_get(&l->off, i + 1);
		max_len = max_len > x - x0? max_len : x - x0;
		x0 = x;
	}
	kom_grow(uint32_t, pd->str, max_len, pd->m_str);
	for (i = 0, x0 = 0; i < n_phrase; ++i) { // find the buffer size
		uint64_t j, x = bpa_get(&l->off, i + 1);
		pd->l_str = 0;
		for (j = 0; j < x - x0; ++j)
			pd->str[j] = bpa_get(&l->a, x0 + j);
		if (d->at == MP_AT_NT) {
			mp_pd_phrase1(pd, l0, 0, x - x0, l1);
			assert(pd->str[0] == i<<1);
		}
		x0 = x;
	}
}

int32_t mp_dyn_d2b(const mp_dyn_t *d, mp_lvlb_t *lvl)
{
	int32_t i;
	mp_pd_buf_t pd;
	memset(&pd, 0, sizeof(pd));
	mp_dyn_d2b0(&pd, d, &lvl[1]);
	for (i = 2; i < d->n_lvl; ++i)
		mp_dyn_d2b1(&pd, d, i, &lvl[i-1], &lvl[i]);
	free(pd.str);
	free(pd.buf);
	return d->n_lvl;
}
