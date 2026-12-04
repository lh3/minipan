#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <zlib.h>
#include "mppriv.h"
#include "kommon.h"
#include "ketopt.h"
#include "kthread.h"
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
		d = mp_dyn_read(fn_in);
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
	d = mp_dyn_from_build(b); // b is destroyed here
	if (fn_out) mp_dyn_write(fn_out, d);

	kseq_destroy(ks);
	gzclose(fp);
	return 0;
}

typedef struct {
	const mp_bopt_t *opt;
	mp_build_t *b0;
	gzFile fp;
	kseq_t *ks;
	int32_t n_label, m_label;
	char **label;
	void *h;
} pipeline_t;

typedef struct {
	int64_t l_str;
	char *label; // point to pipeline_t::label
	uint8_t *str;
} lstr_t;

typedef struct {
	const pipeline_t *p;
	int32_t n_str, m_str;
	lstr_t *str;
	mp_build_t **b;
} step_t;

static void worker_for_build(void *data, long i, int tid)
{
	step_t *s = (step_t*)data;
	mp_build_t *b = s->b[tid];
	lstr_t *t = &s->str[i];
	uint64_t j, x;
	for (j = 0; j < t->l_str; ++j)
		t->str[j] = kom_nt4_table[t->str[j]];
	x = mp_pd_parse(MP_LVL_MAX, b->lvl, t->l_str, t->str);
	b->n_lvl = b->n_lvl > (x&0xff) + 1? b->n_lvl : (x&0xff) + 1;
	mp_build_add_label(b, t->label, x);
}

static void *worker_pipeline(void *shared, int step, void *in)
{
    pipeline_t *p = (pipeline_t*)shared;
	const mp_bopt_t *opt = p->opt;
	if (step == 0) { // read sequences
		int64_t len = 0;
		step_t *s = kom_calloc(step_t, 1);
		s->p = p;
		while (kseq_read(p->ks) >= 0) {
			char *label;
			lstr_t *q;
			int32_t absent;
			kom_grow(char*, p->label, p->n_label, p->m_label);
			kom_grow(lstr_t, s->str, s->n_str, s->m_str);
			label = kom_strdup(p->ks->name.s);
			p->label[p->n_label++] = label;
			mp_strmap_put(p->h, label, mp_strmap_size(p->h), &absent);
			if (!absent) {
				fprintf(stderr, "[E::%s] sequence label '%s' is duplicated. Abort!\n", __func__, label);
				abort();
			}
			q = &s->str[s->n_str++];
			q->label = label;
			q->l_str = p->ks->seq.l;
			q->str = kom_malloc(uint8_t, q->l_str);
			memcpy(q->str, p->ks->seq.s, q->l_str);
			len += q->l_str;
			if (len >= p->opt->batch_size)
				break;
		}
		if (len > 0) {
			int32_t i, j;
			s->b = kom_malloc(mp_build_t*, opt->n_thread);
			for (i = 0; i < opt->n_thread; ++i) {
				s->b[i] = mp_build_init(opt->at);
				for (j = 0; j < MP_LVL_MAX; ++j) {
					s->b[i]->lvl[j].h0 = p->b0->lvl[j].h1;
					s->b[i]->lvl[j].f0 = p->b0->lvl[j].f1;
				}
			}
			return s;
		} else free(s);
	} else if (step == 1) {
		int32_t i;
		step_t *s = (step_t*)in;
		kt_for(opt->n_thread, worker_for_build, in, s->n_str);
		for (i = 0; i < opt->n_thread; ++i)
			mp_build_mergeb(p->b0, s->b[i]);
		for (i = 0; i < s->n_str; ++i)
			free(s->str[i].str);
		free(s->b); free(s->str); free(s);
	}
	return 0;
}

mp_dyn_t *mp_build_file(const mp_bopt_t *opt, mp_build_t *b0, const char *fn)
{
	mp_dyn_t *d;
	int32_t i, pl_thread;
	pipeline_t pl;

	memset(&pl, 0, sizeof(pl));
	pl.opt = opt;
	pl.fp = strcmp(fn, "-") == 0? gzdopen(0, "rb") : gzopen(fn, "rb");
	if (pl.fp == 0) return 0;
	pl_thread = opt->n_thread == 1? 1 : 2;
	pl.b0 = b0;
	pl.ks = kseq_init(pl.fp);

	if (opt->n_thread == 1) {
		while (kseq_read(pl.ks) >= 0) {
			uint64_t x;
			if (pl.ks->seq.l == 0) continue;
			for (i = 0; i < pl.ks->seq.l; ++i)
				pl.ks->seq.s[i] = kom_nt4_table[(uint8_t)pl.ks->seq.s[i]];
			x = mp_pd_parse(MP_LVL_MAX, pl.b0->lvl, pl.ks->seq.l, (uint8_t*)pl.ks->seq.s);
			pl.b0->n_lvl = pl.b0->n_lvl > (x&0xff) + 1? pl.b0->n_lvl : (x&0xff) + 1;
			mp_build_add_label(pl.b0, pl.ks->name.s, x);
		}
		d = mp_dyn_from_build(pl.b0);
	} else {
		pl.h = mp_strmap_init();
		kt_pipeline(pl_thread, worker_pipeline, &pl, 2);
		mp_strmap_destroy(pl.h);
		d = mp_dyn_from_build(pl.b0);
		mp_dyn_reorder_label(d, pl.label);
		mp_norm(d);
		for (i = 0; i < pl.n_label; ++i) free(pl.label[i]);
		free(pl.label);
	}
	kseq_destroy(pl.ks);
	gzclose(pl.fp);
	return d;
}

int main_build(int argc, char *argv[])
{
	int c;
	ketopt_t o = KETOPT_INIT;
	mp_build_t *b;
	mp_dyn_t *d;
	mp_bopt_t opt;
	char *fn_out = 0, *fn_in = 0;

	mp_bopt_init(&opt);
	while ((c = ketopt(&o, argc, argv, 1, "o:i:t:K:", 0)) >= 0) {
		if (c == 'o') fn_out = o.arg;
		else if (c == 'i') fn_in = o.arg;
		else if (c == 't') opt.n_thread = atoi(o.arg);
		else if (c == 'K') opt.batch_size = kom_parse_num(o.arg, 0);
	}
	if (o.ind == argc) {
		fprintf(stderr, "Usage: minipan %s [options] <in.fa>\n", argv[0]);
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -i FILE      input MPD archive []\n");
		fprintf(stderr, "  -o FILE      output MPD archive []\n");
		fprintf(stderr, "  -t INT       number of threads [%d]\n", opt.n_thread);
		return 1;
	}

	if (fn_in) {
		d = mp_dyn_read(fn_in);
		assert(d); // TODO: make it a proper check
		b = mp_build_from_dyn(d);
		mp_dyn_destroy(d);
	} else {
		b = mp_build_init(opt.at);
	}
	d = mp_build_file(&opt, b, argv[o.ind]); // b is destroyed here
	if (fn_out) mp_dyn_write(fn_out, d);
	return 0;
}
