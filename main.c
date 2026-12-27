#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mppriv.h"
#include "kommon.h"
#include "ketopt.h"

int main_build(int argc, char *argv[]);
int main_mapidx(int argc, char *argv[]);
int main_map(int argc, char *argv[]);
int main_extract(int argc, char *argv[]);
int main_merge(int argc, char *argv[]);
int main_uniq(int argc, char *argv[]);
int main_convert(int argc, char *argv[]);
int main_stat(int argc, char *argv[]);

static int usage(FILE *fp, int is_long)
{
	fprintf(fp, "Usage: minipan <command> <arguments>\n");
	fprintf(fp, "Commands:\n");
	fprintf(fp, "  build      build archive\n");
	fprintf(fp, "  mapidx     index an archive for mapping\n");
	fprintf(fp, "  map        read mapping (no base alignment)\n");
	fprintf(fp, "  merge      merge archives\n");
	fprintf(fp, "  convert    convert or normalize an archive\n");
	fprintf(fp, "  stat       print archive statistics\n");
	fprintf(fp, "  extract    extract a subsequence\n");
	fprintf(fp, "  uniq       extract phrases unique in most string sets\n");
	fprintf(fp, "  version    print the version number\n");
	return fp == stdout? 0 : 1;
}

int main(int argc, char *argv[])
{
	int ret = 0;
	kom_realtime();
	if (argc == 1) return usage(stdout, 0);
	else if (strcmp(argv[1], "build") == 0 || strcmp(argv[1], "b") == 0) ret = main_build(argc-1, argv+1);
	else if (strcmp(argv[1], "mapidx") == 0) ret = main_mapidx(argc-1, argv+1);
	else if (strcmp(argv[1], "map") == 0 || strcmp(argv[1], "m") == 0) ret = main_map(argc-1, argv+1);
	else if (strcmp(argv[1], "extract") == 0 || strcmp(argv[1], "e") == 0) ret = main_extract(argc-1, argv+1);
	else if (strcmp(argv[1], "merge") == 0 || strcmp(argv[1], "m") == 0) ret = main_merge(argc-1, argv+1);
	else if (strcmp(argv[1], "convert") == 0) ret = main_convert(argc-1, argv+1);
	else if (strcmp(argv[1], "uniq") == 0) ret = main_uniq(argc-1, argv+1);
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

static void print_extract_seq(const char *label, int64_t st, int64_t en, int rev, int64_t len, uint8_t *str)
{
	int64_t j;
	for (j = 0; j < len; ++j)
		str[j] = str[j] < 5? "ACGTN"[str[j]] : 'N';
	if (!rev) printf(">%s:%ld-%ld\n", label, (long)st + 1, (long)en);
	else printf(">%s:%ld-%ld\n", label, (long)en, (long)st + 1);
	fwrite(str, 1, len, stdout);
	fputc('\n', stdout);
}

int main_extract(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int i, c, ret = 0;
	int64_t max_mem = 0;
	mp_fmt_t fmt;
	void *p;
	while ((c = ketopt(&o, argc, argv, 1, "m:", 0)) >= 0) {
		if (c == 'm') max_mem = kom_parse_num(o.arg, 0);
	}
	if (max_mem < 0) max_mem = 0;
	if (argc - o.ind < 2) {
		fprintf(stderr, "Usage: minipan %s [-m NUM] <index.mp[rz]> <reg> [...]\n", argv[0]);
		return 1;
	}
	p = mp_read_core(argv[o.ind], &fmt);
	if (p == 0) {
		fprintf(stderr, "[E::%s] failed to read archive '%s'\n", __func__, argv[o.ind]);
		return 1;
	}
	if (fmt == MP_FMT_MPZ) {
		mp_zgram_t *z = (mp_zgram_t*)p;
		mp_zgram_buf_t *buf = mp_zgram_buf_init(z, (size_t)max_mem);
		for (i = o.ind + 1; i < argc; ++i) {
			int32_t str_idx, rev;
			int64_t st, en, len;
			str_idx = mp_zgram_parse_reg(z, buf, argv[i], &st, &en, &rev);
			if (str_idx >= 0) {
				uint8_t *str = kom_calloc(uint8_t, en - st + 1);
				len = mp_zgram_extract_nt(z, buf, str_idx, st, en, rev, str);
				if (len >= 0) {
					print_extract_seq(z->head[str_idx].label, st, en, rev, len, str);
				} else {
					if (kom_verbose >= 1)
						fprintf(stderr, "[E::%s] failed to extract region '%s' (corrupted archive?)\n", __func__, argv[i]);
					ret = 1;
				}
				free(str);
			} else {
				if (kom_verbose >= 1) {
					if (str_idx == -2)
						fprintf(stderr, "[E::%s] failed to decode sequence length for '%s' (corrupted archive?)\n", __func__, argv[i]);
					else
						fprintf(stderr, "[E::%s] failed to parse region '%s'; skipped\n", __func__, argv[i]);
				}
				ret = 1;
			}
		}
		mp_zgram_buf_destroy(buf);
		mp_zgram_destroy(z);
	} else if (fmt == MP_FMT_MPR) {
		mp_raw_t *d = (mp_raw_t*)p;
		for (i = o.ind + 1; i < argc; ++i) {
			int32_t str_idx, rev;
			int64_t st, en, len;
			str_idx = mp_raw_parse_reg(d, argv[i], &st, &en, &rev);
			if (str_idx >= 0) {
				uint8_t *str = kom_calloc(uint8_t, en - st + 1);
				len = mp_raw_extract_nt(d, str_idx, st, en, rev, str);
				print_extract_seq(d->head[str_idx].label, st, en, rev, len, str);
				free(str);
			} else {
				if (kom_verbose >= 1)
					fprintf(stderr, "[E::%s] failed to parse region '%s'; skipped\n", __func__, argv[i]);
				ret = 1;
			}
		}
		mp_raw_destroy(d);
	}
	return ret;
}

int main_merge(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int i, c, is_z = 0, n_thread = MP_DEFAULT_THREAD;
	mp_build_t *b = 0;
	char *fn_out = 0;
	while ((c = ketopt(&o, argc, argv, 1, "o:zt:", 0)) >= 0) {
		if (c == 'o') fn_out = o.arg;
		else if (c == 'z') is_z = 1;
		else if (c == 't') n_thread = atoi(o.arg);
	}
	if (n_thread < 1) n_thread = 1;
	if (argc - o.ind < 2) {
		fprintf(stderr, "Usage: minipan %s [-z] [-t INT] [-o FILE] <idx1.mp[rz]> <idx2.mp[rz]> [...]\n", argv[0]);
		return 1;
	}
	for (i = o.ind; i < argc; ++i) {
		mp_raw_t *d = mp_read(argv[i], n_thread);
		if (d == 0) {
			fprintf(stderr, "[E::%s] failed to open archive '%s'\n", __func__, argv[i]);
			if (b) mp_build_destroy(b);
			return 1;
		}
		if (b == 0) b = mp_build_init(d->at);
		mp_build_merge(b, d);
		mp_raw_destroy(d);
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::%s] processed archive '%s'\n", __func__, argv[i]);
	}
	if (fn_out) {
		mp_raw_t *d = mp_raw_from_build(b, 0); // b is destroyed here
		int32_t wret;
		if (is_z) {
			mp_zopt_t zo;
			mp_zgram_t *z;
			mp_zopt_init(&zo);
			z = mp_zg_from_raw(d, &zo, n_thread);
			wret = mp_zgram_write(fn_out, z);
			mp_zgram_destroy(z);
		} else {
			wret = mp_raw_write(fn_out, d);
		}
		mp_raw_destroy(d);
		if (wret < 0) {
			fprintf(stderr, "[E::%s] failed to write archive '%s'\n", __func__, fn_out);
			return 1;
		}
	} else if (b) {
		mp_build_destroy(b);
	}
	return 0;
}

int main_stat(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c, n_thread = MP_DEFAULT_THREAD;
	int32_t i, l;
	mp_raw_t *d;
	while ((c = ketopt(&o, argc, argv, 1, "t:", 0)) >= 0) {
		if (c == 't') n_thread = atoi(o.arg);
	}
	if (n_thread < 1) n_thread = 1;
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: minipan %s [-t INT] <idx.mp[rz]>\n", argv[0]);
		return 1;
	}
	d = mp_read(argv[o.ind], n_thread);
	if (d == 0) {
		fprintf(stderr, "[E::%s] failed to open archive '%s'\n", __func__, argv[o.ind]);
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
			uint64_t len = l == 1? sym : bpa_get(&lvl->len, j);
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
		printf("SN\t%s\t%lld\n", d->head[i].label, (long long)mp_raw_strlen(d, i));
	mp_raw_destroy(d);
	return 0;
}

int main_convert(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c, n_thread = MP_DEFAULT_THREAD, do_norm = 0, ret = 0;
	char *fn_out = 0;
	mp_fmt_t fmt_in, fmt_out = (mp_fmt_t)0;
	mp_raw_t *d;
	void *p;
	while ((c = ketopt(&o, argc, argv, 1, "o:t:O:n", 0)) >= 0) {
		if (c == 'o') fn_out = o.arg;
		else if (c == 't') n_thread = atoi(o.arg);
		else if (c == 'n') do_norm = 1;
		else if (c == 'O') {
			if (*o.arg == 'z') fmt_out = MP_FMT_MPZ;
			else if (*o.arg == 'r') fmt_out = MP_FMT_MPR;
			else {
				fprintf(stderr, "ERROR: unrecognized format '%c'\n", *o.arg);
				return 1;
			}
		}
	}
	if (n_thread < 1) n_thread = 1;
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: minipan %s [options] -o <out.mp[zr]> <in.mp[zr]>\n", argv[0]);
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -t INT      number of (de)compression threads [1]\n");
		fprintf(stderr, "  -o FILE     output file (required)\n");
		fprintf(stderr, "  -O CHAR     output format: 'z' for compressed or 'r' for raw [opposite of input]\n");
		fprintf(stderr, "  -n          force re-normalization\n");
		return 1;
	}
	if (fn_out == 0) {
		fprintf(stderr, "ERROR: option `-o' is required; use `-o /dev/null' to skip output\n");
		return 1;
	}
	p = mp_read_core(argv[o.ind], &fmt_in);
	if (p == 0) {
		fprintf(stderr, "[E::%s] failed to read archive '%s'\n", __func__, argv[o.ind]);
		return 1;
	}
	if (fmt_out == (mp_fmt_t)0)
		fmt_out = fmt_in == MP_FMT_MPR? MP_FMT_MPZ : MP_FMT_MPR;
	if (fmt_in == MP_FMT_MPZ && fmt_out == MP_FMT_MPZ && !do_norm) {
		if (mp_zgram_write(fn_out, (mp_zgram_t*)p) < 0) {
			fprintf(stderr, "[E::%s] failed to write MPZ file '%s'\n", __func__, fn_out);
			ret = 1;
		}
		mp_zgram_destroy((mp_zgram_t*)p);
		return ret;
	}
	if (fmt_in == MP_FMT_MPZ) {
		d = mp_raw_from_zg((mp_zgram_t*)p, n_thread);
		mp_zgram_destroy((mp_zgram_t*)p);
		if (d == 0) {
			fprintf(stderr, "[E::%s] failed to decode MPZ file '%s'\n", __func__, argv[o.ind]);
			return 1;
		}
	} else {
		d = (mp_raw_t*)p;
	}
	if (do_norm) {
		mp_norm(d);
		mp_raw_infer_len(d);
	}
	if (fmt_out == MP_FMT_MPZ) {
		mp_zopt_t zo;
		mp_zgram_t *z;
		mp_zopt_init(&zo);
		z = mp_zg_from_raw(d, &zo, n_thread);
		mp_raw_destroy(d);
		if (mp_zgram_write(fn_out, z) < 0) {
			fprintf(stderr, "[E::%s] failed to write MPZ file '%s'\n", __func__, fn_out);
			ret = 1;
		}
		mp_zgram_destroy(z);
	} else {
		if (mp_raw_write(fn_out, d) < 0) {
			fprintf(stderr, "[E::%s] failed to write MPR file '%s'\n", __func__, fn_out);
			ret = 1;
		}
		mp_raw_destroy(d);
	}
	return ret;
}

int main_uniq(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int32_t c, n_thread = MP_DEFAULT_THREAD;
	int32_t min_len = 31, max_len = 101, min_cnt;
	double off_frac = 0.02;
	uint64_t i;
	mp_raw_t *d;
	mp_phrase_set_t *ps;
	mp_set_t *ss;
	kstring_t out = {0,0,0};

	while ((c = ketopt(&o, argc, argv, 1, "t:l:L:f:", 0)) >= 0) {
		if (c == 't') n_thread = atoi(o.arg);
		else if (c == 'l') min_len = atoi(o.arg);
		else if (c == 'L') max_len = atoi(o.arg);
		else if (c == 'f') off_frac = atof(o.arg);
	}
	if (n_thread < 1) n_thread = 1;
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: minipan %s [options] <idx.mp[zr]>\n", argv[0]);
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -t INT      number of threads [1]\n");
		fprintf(stderr, "  -l INT      min phrase [%d]\n", min_len);
		fprintf(stderr, "  -L INT      max phrase [%d]\n", max_len);
		fprintf(stderr, "  -f FLOAT    non-unique in FLOAT fraction of string sets [%g]\n", off_frac);
		return 1;
	}

	d = mp_read(argv[o.ind], n_thread);
	if (d == 0) {
		fprintf(stderr, "[E::%s] failed to open archive '%s'\n", __func__, argv[o.ind]);
		return 1;
	}

	ss = mp_set_init(d->n_str, d->head);
	min_cnt = (int32_t)(ss->n_set * (1.0 - off_frac) + .499);
	if (min_cnt < 1) min_cnt = 1;
	ps = mp_uniq_seq(d, ss, n_thread, min_cnt, min_len, max_len);
	for (i = 0; i < ps->n; ++i) {
		mp_phrase_t *p = &ps->a[i];
		out.l = 0;
		kom_sprintf_lite(&out, "%d\t%ld\t%u\t%u\t", (int)(p->head&0xff), (long)(p->head>>9), p->cnt, p->len);
		fwrite(out.s, 1, out.l, stdout);
		fwrite(p->str, 1, p->len, stdout);
		fputc('\n', stdout);
	}
	free(out.s);
	htb_chunk_destroy(ps->buf);
	free(ps->a); free(ps);
	mp_set_destroy(ss);
	mp_raw_destroy(d);
	return 0;
}

int main_mapidx(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c, n_thread = MP_DEFAULT_THREAD, ret = 0;
	int32_t min_len = 31, max_len = 1024;
	char *fn_out = 0, *fn_buf = 0;
	mp_raw_t *d;
	mp_upidx_t *g;
	while ((c = ketopt(&o, argc, argv, 1, "t:l:o:", 0)) >= 0) {
		if (c == 't') n_thread = atoi(o.arg);
		else if (c == 'l') min_len = atoi(o.arg);
		else if (c == 'o') fn_out = o.arg;
	}
	if (n_thread < 1) n_thread = 1;
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: minipan %s [options] <idx.mp[rz]>\n", argv[0]);
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -t INT        number of threads [%d]\n", n_thread);
		fprintf(stderr, "  -l INT        min phrase length [%d]\n", min_len);
		fprintf(stderr, "  -o FILE       output file name [<in>.mpm]\n");
		return 1;
	}
	if (fn_out == 0) {
		if (strcmp(argv[o.ind], "-") == 0) {
			fprintf(stderr, "ERROR: option `-o' is required when reading from stdin\n");
			return 1;
		}
		fn_buf = kom_malloc(char, strlen(argv[o.ind]) + 6);
		snprintf(fn_buf, strlen(argv[o.ind]) + 5, "%s.mpm", argv[o.ind]);
		fn_out = fn_buf;
	}
	d = mp_read(argv[o.ind], n_thread);
	if (d == 0) {
		fprintf(stderr, "[E::%s] failed to open archive '%s'\n", __func__, argv[o.ind]);
		free(fn_buf);
		return 1;
	}
	g = mp_up_index(d, min_len, max_len, 2, 0, 1); // d is destroyed here
	if (mp_up_write(fn_out, g) < 0) {
		fprintf(stderr, "[E::%s] failed to write mapping index '%s'\n", __func__, fn_out);
		ret = 1;
	}
	mp_up_destroy(g);
	free(fn_buf);
	return ret;
}
