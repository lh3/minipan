#include <stdlib.h>
#include "mppriv.h"
#include "kommon.h"

mp_build_t *mp_build_init(mp_alphabet_t at)
{
	mp_build_t *b;
	b = kom_calloc(mp_build_t, 1);
	b->at = at;
	b->labels = htb_chunk_init(14);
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
	if (b->n_lvl < (head&0xff) + 1) b->n_lvl = (head&0xff) + 1;
	memcpy(t, label, len + 1);
	kom_grow(mp_strhead_t, b->head, b->n_str, b->m_str);
	p = &b->head[b->n_str++];
	p->head = head, p->label = (char*)t;
}

int32_t mp_build_reorder_label(mp_build_t *b, int32_t n_label, char **label)
{
	mp_strhead_t *a; // new head
	int32_t i, j, absent, *n2o;
	void *h;

	if (b->n_str < n_label) return -1;
	h = mp_strmap_init();
	for (i = 0; i < n_label; ++i)
		mp_strmap_put(h, label[i], i, &absent);
	if (mp_strmap_size(h) != n_label) { // having duplicates
		mp_strmap_destroy(h);
		return -1;
	}

	a = kom_calloc(mp_strhead_t, b->n_str);
	n2o = kom_calloc(int32_t, n_label);
	for (i = j = 0; i < b->n_str; ++i) {
		int32_t k = mp_strmap_get(h, b->head[i].label);
		if (k < 0) a[j++] = b->head[i];
		else n2o[k] = i;
	}
	mp_strmap_destroy(h);
	if (b->n_str - j != n_label) {
		free(n2o); free(a);
		return -1;
	}

	for (i = 0; i < n_label; ++i)
		a[j++] = b->head[n2o[i]];
	free(n2o);
	free(b->head);
	b->head = a;
	b->m_str = b->n_str; // needed as a[] is exactly n_str in length
	return 0;
}
