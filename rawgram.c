#include <assert.h>
#include <stdio.h>
#include "mppriv.h"
#include "kommon.h"
#include "khashl.h"
KHASHL_MAP_INIT(KH_LOCAL, strmap_t, strmap, const char*, int64_t, kh_hash_str, kh_eq_str)

static int mp_alphabet_size[5] = { 0xffff, 5, 22, 255, 256 };

/*****************
 * Expose strmap *
 *****************/

void *mp_strmap_init(void) { return strmap_init(); }
void mp_strmap_destroy(void *h) { strmap_destroy((strmap_t*)h); }
uint32_t mp_strmap_size(void *h) { return kh_size((strmap_t*)h); }

int64_t mp_strmap_get(void *h_, const char *s)
{
	strmap_t *h = (strmap_t*)h_;
	khint_t k = strmap_get(h, s);
	return k == kh_end(h)? -1 : kh_val(h, k);
}

void mp_strmap_put(void *h_, const char *s, int64_t v, int *absent)
{
	strmap_t *h = (strmap_t*)h_;
	khint_t k = strmap_put(h, s, absent);
	kh_val(h, k) = v;
}

/************************
 * Grammar construction *
 ************************/

mp_build_t *mp_build_init(mp_alphabet_t at)
{
	mp_build_t *b;
	b = kom_calloc(mp_build_t, 1);
	b->at = at;
	b->labels = htb_chunk_init(18);
	return b;
}

void mp_build_destroy(mp_build_t *b)
{
	int32_t i;
	htb_chunk_destroy(b->labels);
	free(b->head);
	for (i = 0; i < b->n_lvl; ++i) {
		mp_lvlb_t *l = &b->lvl[i];
		if (l->h1) htb_destroy(l->h1);
		free(l->f1);
	}
}

void mp_build_add_label(mp_build_t *b, const char *label, uint64_t head)
{
	int32_t len = strlen(label);
	uint64_t y = htb_chunk_alloc_offset(b->labels, len + 1);
	uint8_t *t = htb_chunk_offset2ptr(b->labels, y);
	mp_strhead_t *p;
	memcpy(t, label, len + 1);
	kom_grow(mp_strhead_t, b->head, b->n_str, b->m_str);
	p = &b->head[b->n_str++];
	p->head = head, p->label = (char*)t;
}

/********************
 * build => dynamic *
 ********************/

int32_t mp_raw_index_label(mp_raw_t *d)
{
	strmap_t *h;
	int32_t i, n_dup = 0;
	if (d->h) strmap_destroy(d->h); // this requires d->h must be allocated from strmap_init()
	h = strmap_init();
	for (i = 0; i < d->n_str; ++i) {
		int absent;
		khint_t k = strmap_put(h, d->head[i].label, &absent);
		if (!absent) ++n_dup;
		else kh_val(h, k) = i;
	}
	d->h = h;
	return n_dup;
}

static void mp_raw_b2d1(const mp_lvlb_t *b, mp_lvlr_t *d, int is0, uint64_t n_id)
{
	uint64_t i, off;
	htb_uint8_p *a;
	uint64_t tot = is0? b->h1->len : b->h1->len / 4;
	bpa_init(&d->a, mp_ceil_log2_u64(n_id), tot);
	bpa_init(&d->off, mp_ceil_log2_u64(tot + 1), b->h1->count + 1);
	a = kom_calloc(htb_uint8_p, b->h1->count);
	htb_get_array(b->h1, a);
	for (i = 0, off = 0; i < b->h1->count; ++i) {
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

mp_raw_t *mp_raw_from_build(mp_build_t *b, char **label) // b is destroy after the call
{
	mp_raw_t *d;
	uint64_t l_labels, n_id_prev;
	int32_t i, n_dup;

	d = kom_calloc(mp_raw_t, 1);
	d->at = b->at;
	d->l_labels = 0;

	for (i = 0; i < b->n_str; ++i)
		d->l_labels += strlen(b->head[i].label) + 1;
	d->n_str = b->n_str;
	d->head = kom_calloc(mp_strhead_t, b->n_str);
	d->labels = kom_calloc(char, d->l_labels);
	for (i = 0, l_labels = 0; i < b->n_str; ++i) {
		int32_t l = strlen(b->head[i].label);
		d->head[i].label = &d->labels[l_labels];
		d->head[i].head = b->head[i].head;
		memcpy(&d->labels[l_labels], b->head[i].label, l + 1);
		l_labels += l + 1;
	}
	htb_chunk_destroy(b->labels);
	free(b->head);
	for (i = 0; i < b->n_lvl; ++i) free(b->lvl[i].f1); // fingerprints are not needed for conversion

	mp_raw_b2d1(&b->lvl[1], &d->lvl[1], 1, mp_alphabet_size[(int)b->at]);
	n_id_prev = b->lvl[1].h1->count;
	htb_destroy(b->lvl[1].h1);
	for (i = 2; i < b->n_lvl; ++i) {
		if (b->lvl[i].h1 == 0 || b->lvl[i].h1->count == 0) break;
		mp_raw_b2d1(&b->lvl[i], &d->lvl[i], 0, n_id_prev << 1);
		n_id_prev = b->lvl[i].h1->count;
		htb_destroy(b->lvl[i].h1);
	}
	d->n_lvl = i;
	free(b);
	if (label != 0) {
		mp_raw_reorder_label(d, label);
		mp_norm(d);
	}
	mp_raw_infer_len(d);
	n_dup = mp_raw_index_label(d);
	if (kom_verbose >= 2 && n_dup != 0)
		fprintf(stderr, "[W::%s] duplicated string names; only the first is recognized\n", __func__);
	return d;
}

void mp_raw_destroy(mp_raw_t *d)
{
	int32_t i;
	if (d->h) strmap_destroy(d->h);
	for (i = 0; i < d->n_lvl; ++i) {
		free(d->lvl[i].off.a);
		free(d->lvl[i].a.a);
		free(d->lvl[i].len.a);
	}
	free(d->labels);
	free(d->head);
	free(d);
}

/***********************
 * Infer phrase length *
 ***********************/

static void mp_raw_infer_len0(mp_lvlr_t *l)
{
	uint64_t i, max_len, x0, n_phrase = l->off.sz - 1;
	for (i = 0, x0 = 0, max_len = 0; i < n_phrase; ++i) {
		uint64_t x = bpa_get(&l->off, i + 1);
		max_len = max_len > x - x0? max_len : x - x0;
		x0 = x;
	}
	bpa_init(&l->len, mp_ceil_log2_u64(max_len + 1), n_phrase);
	for (i = 0, x0 = 0; i < n_phrase; ++i) {
		uint64_t x = bpa_get(&l->off, i + 1);
		bpa_set0(&l->len, i, x - x0);
		x0 = x;
	}
}

static void mp_raw_infer_len1(const mp_lvlr_t *l0, mp_lvlr_t *l1)
{
	uint64_t i, n_phrase = l1->off.sz - 1, st, *len, max_len;
	len = kom_calloc(uint64_t, n_phrase);
	for (i = 0, st = 0, max_len = 0; i < n_phrase; ++i) {
		uint64_t j, len1, en = bpa_get(&l1->off, i + 1);
		for (j = st, len1 = 0; j < en; ++j) {
			uint64_t id0 = bpa_get(&l1->a, j) >> 1;
			uint64_t len0 = bpa_get(&l0->len, id0);
			len1 += len0;
		}
		len[i] = len1;
		max_len = max_len > len1? max_len : len1;
		st = en;
	}
	bpa_init(&l1->len, mp_ceil_log2_u64(max_len + 1), n_phrase);
	for (i = 0; i < n_phrase; ++i)
		bpa_set0(&l1->len, i, len[i]);
	free(len);
}

void mp_raw_infer_len(mp_raw_t *d) // assuming lvl[].off and lvl[].a are set
{
	int32_t i;
	for (i = 1; i < d->n_lvl; ++i)
		free(d->lvl[i].len.a);
	mp_raw_infer_len0(&d->lvl[1]);
	for (i = 2; i < d->n_lvl; ++i) {
		if (d->lvl[i].off.sz == 0) break;
		mp_raw_infer_len1(&d->lvl[i-1], &d->lvl[i]);
	}
}

/**********************
 * Extract substrings *
 **********************/

static void mp_raw_extract_nt_recur(const mp_raw_t *d, int32_t l, mp_id_t id1, int64_t st, int64_t en, int rev, uint8_t *str)
{
	const mp_lvlr_t *l0 = &d->lvl[l-1], *l1 = &d->lvl[l];
	int64_t i, k, is, ie;
	//fprintf(stderr, "[%d:%d] %ld:%ld,%c\n", l, id1, (long)st, (long)en, "+-"[rev]);
	is = bpa_get(&l1->off, id1);
	ie = bpa_get(&l1->off, id1 + 1);
	if (st >= en) {
		return;
	} else if (l == 1) {
		assert(en <= ie - is);
		if (!rev) {
			for (i = is + st, k = 0; k < en - st; ++i)
				str[k++] = bpa_get(&l1->a, i);
		} else {
			for (i = ie - st - 1, k = 0; k < en - st; --i)
				str[k++] = mp_pn_comp0(bpa_get(&l1->a, i));
		}
	} else {
		int64_t st1 = !rev? is : ie - 1;
		int64_t en1 = !rev? ie : is - 1;
		int64_t step = !rev? 1 : -1, off = 0;
		for (i = st1, k = 0; i != en1; i += step) { // this assumes: 0 <= st < en <= bpa_get(&l1->len, id1)
			uint64_t idr0 = bpa_get(&l1->a, i); // id0 << 1 | strand
			int64_t id0 = idr0 >> 1;
			int64_t len0 = bpa_get(&l0->len, id0);
			if (k + len0 > st) {
				int64_t st2 = k > st? k : st;
				int64_t en2 = k + len0 < en? k + len0 : en;
				mp_raw_extract_nt_recur(d, l - 1, id0, st2 - k, en2 - k, (idr0&1) ^ !!rev, &str[off]);
				off += en2 - st2;
				if (k + len0 >= en) break;
			}
			k += len0;
		}
		assert(off == en - st);
	}
}

int64_t mp_raw_len(const mp_raw_t *d, int32_t i)
{
	return i < 0 || i >= d->n_str? -1 : bpa_get(&d->lvl[d->head[i].head&0xff].len, d->head[i].head>>9);
}

int32_t mp_raw_label2idx(const mp_raw_t *d, const char *label)
{
	strmap_t *h = (strmap_t*)d->h;
	khint_t k = strmap_get(h, label);
	return k == kh_end(h)? -1 : kh_val(h, k);
}

int64_t mp_raw_extract_nt(const mp_raw_t *d, int32_t str_idx, int64_t st, int64_t en, int rev, uint8_t *str) // str[] enough to hold en-st
{
	int64_t len, st1, en1;
	uint64_t head;
	if (str_idx < 0 || str_idx >= d->n_str || st >= en) return -1;
	len = mp_raw_len(d, str_idx);
	st = st > 0? st : 0;
	en = en < len? en : len;
	st1 = !rev? st : len - en;
	en1 = !rev? en : len - st;
	head = d->head[str_idx].head;
	mp_raw_extract_nt_recur(d, head&0xff, head>>9, st1, en1, (head>>8&1) ^ !!rev, str);
	return en - st;
}

/******************
 * Reorder labels *
 ******************/

void mp_raw_reorder_label(mp_raw_t *d, char **label)
{
	int32_t i;
	strmap_t *h;
	char *p;
	mp_strhead_t *new_head;
	h = strmap_init();
	for (i = 0; i < d->n_str; ++i) {
		int absent;
		khint_t k = strmap_put(h, label[i], &absent);
		kh_val(h, k) = i;
		assert(absent == 1); // otherwise, duplicates
	}
	for (i = 0; i < d->n_str; ++i) {
		khint_t k = strmap_get(h, d->head[i].label);
		assert(k != kh_end(h));
		kh_val(h, k) = i;
	}
	new_head = kom_calloc(mp_strhead_t, d->n_str);
	for (i = 0, p = d->labels; i < d->n_str; ++i) {
		int32_t len = strlen(label[i]);
		khint_t k = strmap_get(h, label[i]);
		new_head[i].head = d->head[kh_val(h, k)].head;
		memcpy(p, label[i], len + 1);
		new_head[i].label = p;
		p += len + 1;
	}
	strmap_destroy(h);
	free(d->head);
	d->head = new_head;
}
