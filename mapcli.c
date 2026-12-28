#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mppriv.h"
#include "ketopt.h"
#include "kthread.h"
#include "kseq.h"
#include "kommon.h"
#include "minigz.h"
KSEQ_INIT(gzFile, gzread)

typedef struct {
	const mp_mopt_t *opt;
	const mp_midx_t *t;
	int32_t n_thread;
	int64_t batch_size;
	gzFile fp;
	kseq_t *ks;
	FILE *fp_out;
	kstring_t out;
	int32_t write_err;
} map_pl_t;

typedef struct {
	char *name;
	char *seq;
	uint64_t len;
	int32_t n_hit;
	mp_hit_t *h;
} map_seq_t;

typedef struct {
	const map_pl_t *p;
	int32_t n_seq, m_seq;
	map_seq_t *seq;
} map_step_t;

static void worker_for_map(void *data, long i, int tid)
{
	map_step_t *s = (map_step_t*)data;
	const map_pl_t *p = s->p;
	map_seq_t *r = &s->seq[i];
	mp_upidx_t *q;
	(void)tid;
	q = mp_up_index_strings(1, &r->len, (const char**)&r->seq, p->t->g->min_len, p->t->g->max_len, p->opt->min_up_deg);
	r->h = mp_map_grammar_chain(p->opt, p->t, q, &r->n_hit);
	mp_up_destroy(q);
	free(r->seq);
	r->seq = 0;
}

static void *worker_pipeline(void *shared, int step, void *in)
{
	map_pl_t *p = (map_pl_t*)shared;
	if (step == 0) { // read a batch of sequences
		int64_t len = 0;
		map_step_t *s = kom_calloc(map_step_t, 1);
		s->p = p;
		while (kseq_read(p->ks) >= 0) {
			map_seq_t *r;
			if (p->ks->seq.l == 0) continue;
			kom_grow(map_seq_t, s->seq, s->n_seq, s->m_seq);
			r = &s->seq[s->n_seq++];
			r->name = kom_strdup(p->ks->name.s);
			r->len = p->ks->seq.l;
			r->seq = kom_malloc(char, r->len + 1);
			memcpy(r->seq, p->ks->seq.s, r->len + 1);
			r->n_hit = 0;
			r->h = 0;
			len += (int64_t)r->len;
			if (len >= p->batch_size)
				break;
		}
		if (s->n_seq > 0) return s;
		free(s);
	} else if (step == 1) { // map sequences in parallel
		map_step_t *s = (map_step_t*)in;
		kt_for(p->n_thread, worker_for_map, s, s->n_seq);
		return s;
	} else if (step == 2) { // output PAF and free batch
		map_step_t *s = (map_step_t*)in;
		const mp_upidx_t *g = p->t->g;
		uint64_t n_node = g->lvl_off[g->n_lvl];
		uint64_t mask33 = (1ULL<<33) - 1;
		int64_t tot_len = 0;
		int32_t i, j;
		for (i = 0; i < s->n_seq; ++i) {
			map_seq_t *r = &s->seq[i];
			tot_len += (int64_t)r->len;
			p->out.l = 0;
			for (j = 0; j < r->n_hit; ++j) {
				const mp_hit_t *h = &r->h[j];
				uint64_t ut = (h->key & mask33) >> 1;
				int32_t tid;
				assert(ut >= n_node && ut < n_node + (uint64_t)g->n_str);
				tid = (int32_t)(ut - n_node);
				kom_sprintf_lite(&p->out, "%s\t%ld\t%ld\t%ld\t%c\t%s\t%ld\t%ld\t%ld\t0\t0\t0\ttp:A:%c\tAS:i:%d\tns:i:%u\n",
					r->name, (long)r->len, (long)h->qs, (long)h->qe, "+-"[h->key&1],
					g->str_label[tid], (long)g->str_len[tid], (long)h->ts, (long)h->te,
					h->parent == h->id? 'P' : 'S', h->score, h->cnt);
			}
			if (p->out.l > 0 && fwrite(p->out.s, 1, p->out.l, p->fp_out) != p->out.l)
				p->write_err = 1;
			free(r->name);
			free(r->h);
		}
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::%s::%.3f*%.2f] mapped %d sequences (%ld bp)\n", __func__,
					kom_realtime(), kom_percent_cpu(), s->n_seq, (long)tot_len);
		free(s->seq);
		free(s);
	}
	return 0;
}

static int32_t mp_map_file(map_pl_t *pl, const char *fn)
{
	pl->fp = strcmp(fn, "-") == 0? gzdopen(0, "rb") : gzopen(fn, "rb");
	if (pl->fp == 0) return -1;
	pl->ks = kseq_init(pl->fp);
	kt_pipeline(pl->n_thread > 1? 2 : 1, worker_pipeline, pl, 3);
	kseq_destroy(pl->ks);
	gzclose(pl->fp);
	pl->ks = 0, pl->fp = 0;
	return pl->write_err? -2 : 0;
}

int main_map(int argc, char *argv[])
{
	mp_mopt_t mo;
	map_pl_t pl;
	ketopt_t o = KETOPT_INIT;
	int32_t i, c, ret = 0, seed_pre = 0;
	int32_t n_thread = MP_DEFAULT_THREAD;
	int64_t batch_size = 100000000;
	char *p, *fn_out = 0;
	mp_midx_t *t;

	mp_mopt_init(&mo);
	while ((c = ketopt(&o, argc, argv, 1, "t:K:o:r:g:p:N:d:D:S:", 0)) >= 0) {
		if (c == 't') n_thread = atoi(o.arg);
		else if (c == 'K') batch_size = kom_parse_num(o.arg, 0);
		else if (c == 'o') fn_out = o.arg;
		else if (c == 'p') mo.pri_ratio = (float)atof(o.arg);
		else if (c == 'S') seed_pre = atoi(o.arg);
		else if (c == 'd') mo.max_deg = kom_parse_num(o.arg, &p);
		else if (c == 'D') mo.max_deg_prod = kom_parse_num(o.arg, &p);
		else if (c == 'N') {
			mo.best_n_mid = kom_parse_num(o.arg, &p);
			if (*p == ',') mo.best_n = kom_parse_num(p + 1, &p);
		} else if (c == 'g') {
			mo.max_gap_mid = kom_parse_num(o.arg, &p);
			if (*p == ',') mo.max_gap = kom_parse_num(p + 1, &p);
		} else if (c == 'r') {
			mo.bw_mid = kom_parse_num(o.arg, &p);
			if (*p == ',') mo.bw = kom_parse_num(p + 1, &p);
		}
	}
	if (n_thread < 1) n_thread = 1;
	if (batch_size < 1) batch_size = 1;
	if (argc - o.ind < 2) {
		fprintf(stderr, "Usage: minipan %s [options] <idx.mpm> <seq.fa> [...]\n", argv[0]);
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -t INT        number of threads [%d]\n", n_thread);
		fprintf(stderr, "  -K NUM        minibatch size in bases [100M]\n");
		fprintf(stderr, "  -o FILE       output PAF file [stdout]\n");
		fprintf(stderr, "  -r NUM[,NUM]  chaining bandwidth [%d,%d]\n", mo.bw_mid, mo.bw);
		fprintf(stderr, "  -g NUM[,NUM]  max chaining gap [%d,%d]\n", mo.max_gap_mid, mo.max_gap);
		fprintf(stderr, "  -N NUM[,NUM]  max number of secondary alignments [%d,%d]\n", mo.best_n_mid, mo.best_n);
		fprintf(stderr, "  -p FLOAT      secondary-to-primary score ratio [%g]\n", mo.pri_ratio);
		fprintf(stderr, "  -d NUM        max branch node out-degree [%d]\n", mo.max_deg);
		fprintf(stderr, "  -D NUM        max branch node out-degree product [%d]\n", mo.max_deg_prod);
		fprintf(stderr, "  -S INT        seed prefix bits (0 for auto) [%d]\n", seed_pre);
		return 1;
	}

	t = mp_map_index_load(argv[o.ind], seed_pre);
	if (t == 0) {
		fprintf(stderr, "[E::%s] failed to load mapping index '%s'\n", __func__, argv[o.ind]);
		return 1;
	}
	if (kom_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] loaded the index\n", __func__, kom_realtime(), kom_percent_cpu());

	memset(&pl, 0, sizeof(pl));
	pl.opt = &mo;
	pl.t = t;
	pl.n_thread = n_thread;
	pl.batch_size = batch_size;
	pl.fp_out = fn_out && strcmp(fn_out, "-") != 0? fopen(fn_out, "wb") : stdout;
	if (pl.fp_out == 0) {
		fprintf(stderr, "[E::%s] failed to open output file '%s'\n", __func__, fn_out);
		mp_map_index_destroy(t);
		return 1;
	}

	for (i = o.ind + 1; i < argc; ++i) {
		int32_t r = mp_map_file(&pl, argv[i]);
		if (r < 0) {
			if (r == -1)
				fprintf(stderr, "[E::%s] failed to open input file '%s'\n", __func__, argv[i]);
			else
				fprintf(stderr, "[E::%s] failed to write output\n", __func__);
			ret = 1;
			break;
		}
	}

	free(pl.out.s);
	if (ferror(pl.fp_out)) ret = 1;
	if (pl.fp_out == stdout) {
		if (fflush(pl.fp_out) != 0) ret = 1;
	} else {
		if (fclose(pl.fp_out) != 0) ret = 1;
	}
	mp_map_index_destroy(t);
	return ret;
}
