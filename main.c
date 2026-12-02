#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mppriv.h"
#include "kommon.h"
#include "ketopt.h"

int main_build(int argc, char *argv[]);
int main_build0(int argc, char *argv[]);
int main_extract(int argc, char *argv[]);
int main_merge(int argc, char *argv[]);
int main_norm(int argc, char *argv[]);

static int usage(FILE *fp, int is_long)
{
	fprintf(fp, "Usage: minipan <command> <arguments>\n");
	fprintf(fp, "Commands:\n");
	fprintf(fp, "  build0     build archive on a single thread (for testing)\n");
	fprintf(fp, "  build      build archive (not implemented)\n");
	fprintf(fp, "  merge      merge archives\n");
	fprintf(fp, "  norm       normalize an archive\n");
	fprintf(fp, "  extract    extract a subsequence\n");
	fprintf(fp, "  version    print the version number\n");
	return fp == stdout? 0 : 1;
}

int main(int argc, char *argv[])
{
	int ret = 0;
	kom_realtime();
	if (argc == 1) return usage(stdout, 0);
	else if (strcmp(argv[1], "build") == 0) ret = main_build(argc-1, argv+1);
	else if (strcmp(argv[1], "build0") == 0) ret = main_build0(argc-1, argv+1);
	else if (strcmp(argv[1], "extract") == 0 || strcmp(argv[1], "e") == 0) ret = main_extract(argc-1, argv+1);
	else if (strcmp(argv[1], "merge") == 0 || strcmp(argv[1], "m") == 0) ret = main_merge(argc-1, argv+1);
	else if (strcmp(argv[1], "norm") == 0) ret = main_norm(argc-1, argv+1);
	else if (strcmp(argv[1], "version") == 0) {
		printf("%s\n", MP_VERSION);
		return 0;
	} else {
		fprintf(stderr, "ERROR: unknown command '%s'\n", argv[1]);
		return 1;
	}

	if (kom_verbose >= 3 && argc > 2 && ret == 0) {
		int i;
		fprintf(stderr, "[M::%s] Version: %s\n", __func__, MP_VERSION);
		fprintf(stderr, "[M::%s] CMD:", __func__);
		for (i = 0; i < argc; ++i)
			fprintf(stderr, " %s", argv[i]);
		fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n", __func__, kom_realtime(), kom_cputime(), kom_peakrss() / 1024.0 / 1024.0 / 1024.0);
	}
	return ret;
}

int main_extract(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int i, c, ret = 0;
	mp_dyn_t *d;
	while ((c = ketopt(&o, argc, argv, 1, "", 0)) >= 0) {
	}
	if (argc - o.ind < 2) {
		fprintf(stderr, "Usage: minipan %s <index.mpd> <reg> [...]\n", argv[0]);
		return 1;
	}
	d = mp_dyn_read(argv[o.ind]);
	if (d == 0) {
		fprintf(stderr, "[E::%s] failed to open MPD file '%s'\n", __func__, argv[o.ind]);
		return 1;
	}
	for (i = o.ind + 1; i < argc; ++i) {
		int32_t str_idx, rev;
		int64_t st, en, len;
		str_idx = mp_dyn_parse_reg(d, argv[i], &st, &en, &rev);
		if (str_idx >= 0) {
			int64_t i;
			uint8_t *str;
			str = kom_calloc(uint8_t, en - st + 1);
			len = mp_dyn_extract_nt(d, str_idx, st, en, rev, str);
			for (i = 0; i < len; ++i)
				str[i] = "ACGTN"[str[i]];
			if (!rev) printf(">%s:%ld-%ld\n", d->head[str_idx].label, (long)st + 1, (long)en);
			else printf(">%s:%ld-%ld\n", d->head[str_idx].label, (long)en, (long)st + 1);
			fwrite(str, 1, len, stdout);
			fputc('\n', stdout);
			free(str);
		} else {
			if (kom_verbose >= 1)
				fprintf(stderr, "[E::%s] failed to parse region '%s'; skipped\n", __func__, argv[i]);
			ret = 1;
		}
	}
	return ret;
}

int main_merge(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int i, c;
	mp_build_t *b = 0;
	char *fn_out = 0;
	while ((c = ketopt(&o, argc, argv, 1, "o:", 0)) >= 0) {
		if (c == 'o') fn_out = o.arg;
	}
	if (argc - o.ind < 2) {
		fprintf(stderr, "Usage: minipan %s [-o FILE] <idx1.mpd> <idx2.mpd> [...]\n", argv[0]);
		return 1;
	}
	for (i = o.ind; i < argc; ++i) {
		mp_dyn_t *d = mp_dyn_read(argv[i]);
		if (d == 0) {
			fprintf(stderr, "[E::%s] failed to open MPD file '%s'\n", __func__, argv[i]);
			return 1;
		}
		if (b == 0) b = mp_build_init(d->at);
		mp_build_merge(b, d);
		mp_dyn_destroy(d);
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::%s] processed MPD file '%s'\n", __func__, argv[i]);
	}
	if (fn_out) {
		mp_dyn_t *d;
		for (i = 0; i < b->n_lvl; ++i)
			b->lvl[i].h0 = b->lvl[i].h1, b->lvl[i].h1 = 0;
		d = mp_dyn_from_build(b); // b is destroyed here
		mp_dyn_write(fn_out, d);
		mp_dyn_destroy(d);
	}
	return 0;
}

int main_norm(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c;
	char *fn_out = 0;
	mp_dyn_t *d;
	while ((c = ketopt(&o, argc, argv, 1, "o:", 0)) >= 0) {
		if (c == 'o') fn_out = o.arg;
	}
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: minipan %s [-o FILE] <idx.mpd>\n", argv[0]);
		return 1;
	}
	d = mp_dyn_read(argv[o.ind]);
	if (d == 0) {
		fprintf(stderr, "[E::%s] failed to open MPD file '%s'\n", __func__, argv[o.ind]);
		return 1;
	}
	mp_norm(d);
	mp_dyn_infer_len(d);
	if (fn_out) mp_dyn_write(fn_out, d);
	mp_dyn_destroy(d);
	return 0;
}
