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
	int64_t i;
	ketopt_t o = KETOPT_INIT;
	gzFile fp;
	kseq_t *ks;
	mp_build_t *b;
	mp_dyn_t *d;
	mp_alphabet_t at = MP_AT_NT;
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

	if (fn_in) {
		d = mp_mpd_read(fn_in);
		assert(d); // TODO: make it a proper check
		b = mp_build_from_dyn(d);
		mp_dyn_destroy(d);
	} else {
		b = mp_build_init(at);
	}
	while (kseq_read(ks) >= 0) {
		uint64_t x;
		if (ks->seq.l == 0) continue;
		for (i = 0; i < ks->seq.l; ++i)
			ks->seq.s[i] = kom_nt4_table[(uint8_t)ks->seq.s[i]];
		x = mp_pd_parse(MP_LVL_MAX, b->lvl, ks->seq.l, (uint8_t*)ks->seq.s);
		b->n_lvl = b->n_lvl > (x&0xff) + 1? b->n_lvl : (x&0xff) + 1;
		mp_build_add_label(b, ks->name.s, x);
		fprintf(stderr, "%s\t%d\n", ks->name.s, (int)x&0xff);
	}
	for (i = 0; i < b->n_lvl; ++i)
		b->lvl[i].h0 = b->lvl[i].h1, b->lvl[i].h1 = 0;
	d = mp_dyn_from_build(b); // b is destroyed here
	if (fn_out) mp_mpd_write(fn_out, d);

	kseq_destroy(ks);
	gzclose(fp);
	return 0;
}

int main_build(int argc, char *argv[])
{
	return 0;
}
