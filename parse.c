#include <assert.h>
#include <stdlib.h>
#include "kommon.h"
#include "mppriv.h"
#include "xxh-lite.h"

static int mp_alphabet_size[5] = { 0xffff, 5, 22, 255, 256 };

void mp_gen_fp0(uint32_t sz, uint64_t *f)
{
	uint32_t k;
	for (k = 0; k < sz; ++k)
		f[k] = XXH3_64bits(&k, 4);
}

void mp_lvlb_init(int32_t n_lvl, mp_lvlb_t *lvl)
{
	int32_t i;
	memset(lvl, 0, sizeof(mp_lvlb_t) * n_lvl);
	for (i = 0; i < n_lvl; ++i)
		lvl[i].h1 = htb_init(2, 20);
}

static int mp_ceil_log2_u64(uint64_t n)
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
