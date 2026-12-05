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
int main_stat(int argc, char *argv[]);

static int usage(FILE *fp, int is_long)
{
	fprintf(fp, "Usage: minipan <command> <arguments>\n");
	fprintf(fp, "Commands:\n");
	fprintf(fp, "  build      build archive\n");
	fprintf(fp, "  merge      merge archives\n");
	fprintf(fp, "  norm       normalize an archive\n");
	fprintf(fp, "  extract    extract a subsequence\n");
	fprintf(fp, "  stat       print archive statistics\n");
	fprintf(fp, "  version    print the version number\n");
	return fp == stdout? 0 : 1;
}

int main(int argc, char *argv[])
{
	int ret = 0;
	kom_realtime();
	if (argc == 1) return usage(stdout, 0);
	else if (strcmp(argv[1], "build") == 0 || strcmp(argv[1], "b") == 0) ret = main_build(argc-1, argv+1);
	else if (strcmp(argv[1], "extract") == 0 || strcmp(argv[1], "e") == 0) ret = main_extract(argc-1, argv+1);
	else if (strcmp(argv[1], "merge") == 0 || strcmp(argv[1], "m") == 0) ret = main_merge(argc-1, argv+1);
	else if (strcmp(argv[1], "norm") == 0 || strcmp(argv[1], "n") == 0) ret = main_norm(argc-1, argv+1);
	else if (strcmp(argv[1], "stat") == 0 || strcmp(argv[1], "s") == 0) ret = main_stat(argc-1, argv+1);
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
	mp_raw_t *d;
	while ((c = ketopt(&o, argc, argv, 1, "", 0)) >= 0) {
	}
	if (argc - o.ind < 2) {
		fprintf(stderr, "Usage: minipan %s <index.mpd> <reg> [...]\n", argv[0]);
		return 1;
	}
	d = mp_raw_read(argv[o.ind]);
	if (d == 0) {
		fprintf(stderr, "[E::%s] failed to open MPD file '%s'\n", __func__, argv[o.ind]);
		return 1;
	}
	for (i = o.ind + 1; i < argc; ++i) {
		int32_t str_idx, rev;
		int64_t st, en, len;
		str_idx = mp_raw_parse_reg(d, argv[i], &st, &en, &rev);
		if (str_idx >= 0) {
			int64_t i;
			uint8_t *str;
			str = kom_calloc(uint8_t, en - st + 1);
			len = mp_raw_extract_nt(d, str_idx, st, en, rev, str);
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
		mp_raw_t *d = mp_raw_read(argv[i]);
		if (d == 0) {
			fprintf(stderr, "[E::%s] failed to open MPD file '%s'\n", __func__, argv[i]);
			return 1;
		}
		if (b == 0) b = mp_build_init(d->at);
		mp_build_merge(b, d);
		mp_raw_destroy(d);
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::%s] processed MPD file '%s'\n", __func__, argv[i]);
	}
	if (fn_out) {
		mp_raw_t *d = mp_raw_from_build(b, 0); // b is destroyed here
		mp_raw_write(fn_out, d);
		mp_raw_destroy(d);
	}
	return 0;
}

int main_norm(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c;
	char *fn_out = 0;
	mp_raw_t *d;
	while ((c = ketopt(&o, argc, argv, 1, "o:", 0)) >= 0) {
		if (c == 'o') fn_out = o.arg;
	}
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: minipan %s [-o FILE] <idx.mpd>\n", argv[0]);
		return 1;
	}
	d = mp_raw_read(argv[o.ind]);
	if (d == 0) {
		fprintf(stderr, "[E::%s] failed to open MPD file '%s'\n", __func__, argv[o.ind]);
		return 1;
	}
	mp_norm(d);
	mp_raw_infer_len(d);
	if (fn_out) mp_raw_write(fn_out, d);
	mp_raw_destroy(d);
	return 0;
}

int main_stat(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c;
	int32_t i, l;
	mp_raw_t *d;
	while ((c = ketopt(&o, argc, argv, 1, "", 0)) >= 0) {
	}
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: minipan %s <idx.mpr>\n", argv[0]);
		return 1;
	}
	d = mp_raw_read(argv[o.ind]);
	if (d == 0) {
		fprintf(stderr, "[E::%s] failed to open MPR file '%s'\n", __func__, argv[o.ind]);
		return 1;
	}
	printf("CC\tNS\tnStrings\n");
	printf("CC\tNL\tnLevels\n");
	printf("CC\tLV\tlevel\tnPhrase\tminPhraseSym\tavgPhraseSym\tmaxPhraseSym\tminPhraseLen\tavgPhraseLen\tmaxPhraseLen\n");
	printf("CC\tSN\tstrLabel\tstrLen\n");
	printf("NS\t%d\n", d->n_str);
	printf("NL\t%d\n", d->n_lvl);
	for (l = 1; l < d->n_lvl; ++l) {
		const mp_lvlr_t *lvl = &d->lvl[l];
		uint64_t j, n_phrase = lvl->off.sz > 0? lvl->off.sz - 1 : 0;
		if (n_phrase == 0) {
			printf("LV\t%d\t0\t0\t0.00\t0\t0\t0.00\t0\n", l);
			continue;
		}
		uint64_t off0 = bpa_get(&lvl->off, 0);
		uint64_t min_sym = UINT64_MAX, max_sym = 0, sum_sym = 0;
		uint64_t min_len = UINT64_MAX, max_len = 0, sum_len = 0;
		for (j = 0; j < n_phrase; ++j) {
			uint64_t off1 = bpa_get(&lvl->off, j + 1);
			uint64_t sym = off1 - off0;
			uint64_t len = bpa_get(&lvl->len, j);
			if (sym < min_sym) min_sym = sym;
			if (sym > max_sym) max_sym = sym;
			sum_sym += sym;
			if (len < min_len) min_len = len;
			if (len > max_len) max_len = len;
			sum_len += len;
			off0 = off1;
		}
		printf("LV\t%d\t%llu\t%llu\t%.2f\t%llu\t%llu\t%.2f\t%llu\n", l,
			(unsigned long long)n_phrase,
			(unsigned long long)min_sym, (double)sum_sym / n_phrase, (unsigned long long)max_sym,
			(unsigned long long)min_len, (double)sum_len / n_phrase, (unsigned long long)max_len);
	}
	for (i = 0; i < d->n_str; ++i)
		printf("SN\t%s\t%lld\n", d->head[i].label, (long long)mp_raw_len(d, i));
	mp_raw_destroy(d);
	return 0;
}
