#include <assert.h>
#include <stdio.h>
#include <string.h>
#include "mppriv.h"
#include "ketopt.h"
#include "kthread.h"
#include "kseq.h"
#include "minigz.h"
KSEQ_INIT(gzFile, gzread)

int main_map(int argc, char *argv[])
{
	kseq_t *ks;
	gzFile fp;
	int32_t c, seed_pre = 0;
	ketopt_t o = KETOPT_INIT;
	mp_midx_t *g;
	while ((c = ketopt(&o, argc, argv, 1, "", 0)) >= 0) {
	}
	if (argc - o.ind < 2) {
		fprintf(stderr, "Usage: minipan %s [options] <idx.mpm> <seq.fa>\n", argv[0]);
		return 1;
	}
	g = mp_map_index_load(argv[o.ind], seed_pre);
	assert(g);
	fp = strcmp(argv[o.ind+1], "-") == 0? gzdopen(0, "r") : gzopen(argv[o.ind+1], "r");
	ks = kseq_init(fp);
	while (kseq_read(ks) >= 0) {
		uint64_t len = ks->seq.l;
		mp_upidx_t *q;
		q = mp_up_index_strings(1, &len, (const char**)&ks->seq.s, g->g->min_len, g->g->max_len);
		mp_up_destroy(q);
	}
	kseq_destroy(ks);
	gzclose(fp);
	mp_map_index_destroy(g);
	return 0;
}
