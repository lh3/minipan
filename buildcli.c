#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include "minigz.h"
#include "mppriv.h"
#include "kommon.h"
#include "ketopt.h"
#include "kthread.h"
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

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
	x = mp_pn_parse(MP_LVL_MAX, b->lvl, t->l_str, t->str, s->p->opt->bit_bucket, s->p->opt->bit_chunk);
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
			if (p->ks->seq.l == 0) continue; // skip empty records, as the single-threaded path does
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
		if (s->n_str > 0) return s;
		free(s);
	} else if (step == 1) {
		int32_t i, j;
		uint64_t n0[MP_LVL_MAX];
		step_t *s = (step_t*)in;
		for (j = 0; j < MP_LVL_MAX; ++j) // the global grammar is not changing now: the previous batch has been merged
			n0[j] = p->b0->lvl[j].h1? p->b0->lvl[j].h1->count : 0;
		s->b = kom_malloc(mp_build_t*, opt->n_thread);
		for (i = 0; i < opt->n_thread; ++i) {
			s->b[i] = mp_build_init(opt->at);
			for (j = 0; j < MP_LVL_MAX; ++j) {
				s->b[i]->lvl[j].h0 = p->b0->lvl[j].h1;
				s->b[i]->lvl[j].f0 = p->b0->lvl[j].f1;
			}
		}
		kt_for(opt->n_thread, worker_for_build, in, s->n_str);
		for (i = 0; i < opt->n_thread; ++i)
			mp_build_mergeb_batch(p->b0, s->b[i], n0);
		if (kom_verbose >= 3) {
			int64_t len = 0, n_phrase = 0;
			for (i = 0; i < s->n_str; ++i) len += s->str[i].l_str;
			for (i = 1; i < p->b0->n_lvl; ++i)
				n_phrase += p->b0->lvl[i].h1->count;
			fprintf(stderr, "[M::%s::%.3f*%.2f] inserted %ld bp in %d strings; %ld phrases in %d levels\n", __func__,
					kom_realtime(), kom_percent_cpu(), (long)len, s->n_str, (long)n_phrase, p->b0->n_lvl);
		}
		for (i = 0; i < s->n_str; ++i)
			free(s->str[i].str);
		free(s->b); free(s->str); free(s);
	}
	return 0;
}

int32_t mp_build_file(const mp_bopt_t *opt, mp_build_t *b0, const char *fn)
{
	int32_t i, ret;
	pipeline_t pl;

	memset(&pl, 0, sizeof(pl));
	pl.opt = opt;
	pl.fp = strcmp(fn, "-") == 0? gzdopen(0, "rb") : gzopen(fn, "rb");
	if (pl.fp == 0) return -1;
	pl.b0 = b0;
	pl.ks = kseq_init(pl.fp);

	if (opt->n_thread <= 1) { // single-threaded mode
		while (kseq_read(pl.ks) >= 0) {
			uint64_t x;
			if (pl.ks->seq.l == 0) continue;
			for (i = 0; i < pl.ks->seq.l; ++i)
				pl.ks->seq.s[i] = kom_nt4_table[(uint8_t)pl.ks->seq.s[i]];
			x = mp_pn_parse(MP_LVL_MAX, pl.b0->lvl, pl.ks->seq.l, (uint8_t*)pl.ks->seq.s, opt->bit_bucket, opt->bit_chunk);
			pl.b0->n_lvl = pl.b0->n_lvl > (x&0xff) + 1? pl.b0->n_lvl : (x&0xff) + 1;
			mp_build_add_label(pl.b0, pl.ks->name.s, x);
		}
	} else { // multi-threaded mode
		pl.h = mp_strmap_init();
		for (i = 0; i < b0->n_str; ++i) { // strings already in the archive given by -i come first
			int32_t absent;
			kom_grow(char*, pl.label, pl.n_label, pl.m_label);
			pl.label[pl.n_label] = kom_strdup(b0->head[i].label);
			mp_strmap_put(pl.h, pl.label[pl.n_label], pl.n_label, &absent);
			++pl.n_label;
		}
		kt_pipeline(2, worker_pipeline, &pl, 2);
		mp_strmap_destroy(pl.h);
		ret = mp_build_reorder_label(pl.b0, pl.n_label, pl.label);
		for (i = 0; i < pl.n_label; ++i) free(pl.label[i]);
		free(pl.label);
		assert(ret >= 0);
	}
	kseq_destroy(pl.ks);
	gzclose(pl.fp);
	return 0;
}

int main_build(int argc, char *argv[])
{
	int32_t i, c;
	ketopt_t o = KETOPT_INIT;
	mp_build_t *b;
	mp_raw_t *d;
	mp_bopt_t opt;
	char *fn_out = 0, *fn_in = 0;

	mp_bopt_init(&opt);
	while ((c = ketopt(&o, argc, argv, 1, "o:i:t:K:O:", 0)) >= 0) {
		if (c == 'o') fn_out = o.arg;
		else if (c == 'i') fn_in = o.arg;
		else if (c == 't') opt.n_thread = atoi(o.arg);
		else if (c == 'K') opt.batch_size = kom_parse_num(o.arg, 0);
		else if (c == 'O') {
			if (*o.arg == 'z') opt.fmt = MP_FMT_MPZ;
			else if (*o.arg == 'r') opt.fmt = MP_FMT_MPR;
			else {
				fprintf(stderr, "ERROR: unrecognized format '%c'\n", *o.arg);
				return 1;
			}
		}
	}
	if (o.ind == argc) {
		fprintf(stderr, "Usage: minipan %s [options] -o <out.mp[zr]> <in.fa> [...]\n", argv[0]);
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -i FILE      input file name (.mp[zr]) []\n");
		fprintf(stderr, "  -o FILE      output file name (required)\n");
		fprintf(stderr, "  -O CHAR      output format: 'z' for compressed or 'r' for raw grammar [z]\n");
		fprintf(stderr, "  -t INT       number of threads [%d]\n", opt.n_thread);
		return 1;
	}
	if (fn_out == 0) {
		fprintf(stderr, "ERROR: option `-o' is required; use `-o /dev/null' to skip output\n");
		return 1;
	}

	if (fn_in) {
		d = mp_read(fn_in, opt.n_thread);
		if (d == 0) {
			fprintf(stderr, "ERROR: failed to open archive \"%s\"\n", fn_in);
			return 1;
		}
		b = mp_build_from_raw(d);
		mp_raw_destroy(d);
	} else {
		b = mp_build_init(opt.at);
	}
	for (i = o.ind; i < argc; ++i) {
		int32_t ret = mp_build_file(&opt, b, argv[i]);
		if (ret < 0) {
			fprintf(stderr, "ERROR: failed to process file \"%s\"\n", argv[i]);
			mp_build_destroy(b);
			return 1;
		}
	}
	d = mp_raw_from_build(b, opt.n_thread > 1? 1 : 0); // b is destroyed after the call
	if (fn_out) {
		int32_t wret;
		if (opt.fmt == MP_FMT_MPZ) {
			mp_zopt_t zo;
			mp_zgram_t *z;
			mp_zopt_init(&zo);
			z = mp_zg_from_raw(d, &zo, opt.n_thread);
			wret = mp_zgram_write(fn_out, z);
			mp_zgram_destroy(z);
		} else {
			wret = mp_raw_write(fn_out, d);
		}
		if (wret < 0) {
			fprintf(stderr, "[E::%s] failed to write archive '%s'\n", __func__, fn_out);
			mp_raw_destroy(d);
			return 1;
		}
	}
	mp_raw_destroy(d);
	return 0;
}
