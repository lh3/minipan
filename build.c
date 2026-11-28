#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <zlib.h>
#include "mppriv.h"
#include "kommon.h"
#include "ketopt.h"
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

int main_build0(int argc, char *argv[])
{
	int c;
	int64_t i, n_seq = 0, m_seq = 0;
	mp_strhead_t *head = 0;
	ketopt_t o = KETOPT_INIT;
	gzFile fp;
	kseq_t *ks;
	mp_lvlb_t lvl[MP_LVL_MAX];
	htb_chunk_t *name = 0;
	mp_dyn_t *d;
	char *fn_out = 0, *fn_in = 0;

	while ((c = ketopt(&o, argc, argv, 1, "o:i:", 0)) >= 0) {
		if (c == 'o') fn_out = o.arg;
		else if (c == 'i') fn_in = o.arg;
	}
	if (o.ind == argc) {
		fprintf(stderr, "Usage: minipan build0 [options] <in.fa>\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -i FILE      input MPD archive []\n");
		fprintf(stderr, "  -o FILE      output MPD archive []\n");
		return 1;
	}

	fp = strcmp(argv[o.ind], "-") == 0? gzdopen(0, "rb") : gzopen(argv[o.ind], "rb");
	assert(fp);
	ks = kseq_init(fp);

	mp_lvlb_init(MP_LVL_MAX, lvl);
	name = htb_chunk_init(20);
	if (fn_in) {
		d = mp_mpd_read(fn_in);
		assert(d); // TODO: make it a proper check
		mp_dyn_d2b(d, lvl);
		for (i = 0; i < d->n_str; ++i) {
			int32_t l = strlen(d->head[i].label);
			uint64_t y = htb_chunk_alloc_offset(name, l + 1);
			uint8_t *t = htb_chunk_offset2ptr(name, y);
			memcpy(t, d->head[i].label, l + 1);
			kom_grow(mp_strhead_t, head, n_seq, m_seq);
			head[n_seq].head = d->head[i].head;
			head[n_seq++].label = (char*)t;
		}
		mp_dyn_destroy(d);
	}
	while (kseq_read(ks) >= 0) {
		uint64_t x, y;
		uint8_t *t;
		if (ks->seq.l == 0) continue;
		for (i = 0; i < ks->seq.l; ++i)
			ks->seq.s[i] = kom_nt4_table[(uint8_t)ks->seq.s[i]];
		x = mp_pd_parse(MP_LVL_MAX, lvl, ks->seq.l, (uint8_t*)ks->seq.s);
		fprintf(stderr, "%s\t%d\n", ks->name.s, (int)x&0xff);
		y = htb_chunk_alloc_offset(name, ks->name.l + 1);
		t = htb_chunk_offset2ptr(name, y);
		memcpy(t, ks->name.s, ks->name.l + 1);
		kom_grow(mp_strhead_t, head, n_seq, m_seq);
		head[n_seq].head = x;
		head[n_seq++].label = (char*)t;
	}
	for (i = 0; i < MP_LVL_MAX; ++i) lvl[i].h0 = lvl[i].h1, lvl[i].h1 = 0;
	d = mp_dyn_b2d(MP_AT_NT, MP_LVL_MAX, lvl, n_seq, head);
	htb_chunk_destroy(name);
	if (fn_out) mp_mpd_write(fn_out, d);

	kseq_destroy(ks);
	gzclose(fp);
	return 0;
}

int main_build(int argc, char *argv[])
{
	return 0;
}
