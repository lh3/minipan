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

int main_build_test(int argc, char *argv[])
{
	int c;
	int64_t i, n_seq = 0, m_seq = 0;
	uint64_t *head = 0;
	ketopt_t o = KETOPT_INIT;
	gzFile fp;
	kseq_t *ks;
	mp_lvl_t lvl[MP_MAX_LEVEL];

	while ((c = ketopt(&o, argc, argv, 1, "", 0)) >= 0) {
	}
	if (o.ind == argc) {
		fprintf(stderr, "Usage: minipan build-test <in.fa>\n");
		return 1;
	}

	fp = strcmp(argv[o.ind], "-") == 0? gzdopen(0, "rb") : gzopen(argv[o.ind], "rb");
	assert(fp);
	ks = kseq_init(fp);

	mp_level_init(MP_MAX_LEVEL, lvl);
	while (kseq_read(ks) >= 0) {
		uint64_t x;
		if (ks->seq.l == 0) continue;
		for (i = 0; i < ks->seq.l; ++i)
			ks->seq.s[i] = kom_nt4_table[(uint8_t)ks->seq.s[i]] + 1;
		x = mp_pd_parse(MP_MAX_LEVEL, lvl, ks->seq.l, (uint8_t*)ks->seq.s);
		fprintf(stderr, "%s\t%d\n", ks->name.s, (int)x&0xff);
		kom_grow(uint64_t, head, n_seq, m_seq);
		head[n_seq++] = x;
	}
	for (i = 0; i < MP_MAX_LEVEL; ++i) {
		if (lvl[i].m_str == 0) continue;
		free(lvl[i].str);
		lvl[i].l_str = lvl[i].m_str = 0;
	}

	kseq_destroy(ks);
	gzclose(fp);
	return 0;
}

int main_build(int argc, char *argv[])
{
	return 0;
}
