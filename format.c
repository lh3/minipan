#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>
#include "mppriv.h"
#include "bpa.h"
#include "kommon.h"

#define MP_RAW_MAGIC "MPR\1"
#define MP_ZGRAM_MAGIC "MPZ\1"
#define MP_MIDX_MAGIC "MPM\1"

/*******************
 * Shared routines *
 *******************/

static void mp_write_hdr(FILE *fp, const char *magic, mp_alphabet_t at, int64_t l_labels, const char *labels, uint32_t n_str, const mp_strhead_t *head, uint32_t n_lvl)
{
	int32_t at_int;
	uint32_t i;
	uint8_t tab[256], zero[8];
	int64_t l_labels8, z = 0;
	at_int = (int32_t)at;
	memset(tab, 0, 256);
	memset(zero, 0, 8);
	l_labels8 = (l_labels + 7) / 8 * 8;
	fwrite(magic, 1, 4, fp);
	fwrite(&at_int, 4, 1, fp);
	z = 1ULL<<8 | sizeof(mp_fp_t); // 1 for XXH3_64bits
	fwrite(&z, 8, 1, fp);
	fwrite(&l_labels8, 8, 1, fp);
	fwrite(&n_str, 4, 1, fp);
	fwrite(&n_lvl, 4, 1, fp);
	fwrite(tab, 1, 256, fp); // placeholder
	if (l_labels > 0) fwrite(labels, 1, l_labels, fp);
	if (l_labels8 > l_labels) // make sure 8-byte aligned
		fwrite(zero, 1, l_labels8 - l_labels, fp);
	for (i = 0; i < n_str; ++i)
		fwrite(&head[i].head, 1, 8, fp);
}

static mp_strhead_t *mp_read_head(FILE *fp, uint32_t n_str, int64_t l_labels, const char *labels)
{
	const char *p;
	uint32_t i;
	mp_strhead_t *head;
	if (l_labels > 0 && labels[l_labels - 1] != 0) return 0;
	head = kom_calloc(mp_strhead_t, n_str);
	for (i = 0, p = labels; i < n_str; ++i) {
		if (p >= labels + l_labels) goto fail_read_head;
		if (fread(&head[i].head, 8, 1, fp) != 1) goto fail_read_head;
		head[i].label = (char*)p;
		p += strlen(p) + 1;
	}
	if (p - labels > l_labels) goto fail_read_head;
	return head;

fail_read_head:
	free(head);
	return 0;
}

/***************
 * Raw grammar *
 ***************/

int32_t mp_raw_write(const char *fn, const mp_raw_t *d)
{
	FILE *fp;
	int32_t i, ret = 0;
	fp = fn && strcmp(fn, "-")? fopen(fn, "wb") : stdout;
	if (fp == 0) return -1;
	mp_write_hdr(fp, MP_RAW_MAGIC, d->at, d->l_labels, d->labels, d->n_str, d->head, d->n_lvl);
	for (i = 1; i < d->n_lvl; ++i) {
		const mp_lvlr_t *l = &d->lvl[i];
		uint64_t x = (uint64_t)l->off.sz<<8 | l->off.b;
		uint64_t y = (uint64_t)l->a.sz<<8   | l->a.b;
		uint64_t z = (uint64_t)l->len.sz<<8 | l->len.b;
		uint64_t nx = bpa_n64(x&0xff, x>>8);
		uint64_t ny = bpa_n64(y&0xff, y>>8);
		uint64_t nz = bpa_n64(z&0xff, z>>8);
		fwrite(&x, 8, 1, fp);
		fwrite(&y, 8, 1, fp);
		fwrite(&z, 8, 1, fp);
		if (nx > 0) fwrite(l->off.a, 8, nx, fp);
		if (ny > 0) fwrite(l->a.a,   8, ny, fp);
		if (nz > 0) fwrite(l->len.a, 8, nz, fp);
	}
	if (ferror(fp)) ret = -1;
	if (fp == stdout) {
		if (fflush(fp) != 0) ret = -1;
	} else {
		if (fclose(fp) != 0) ret = -1;
	}
	return ret;
}

static mp_raw_t *mp_raw_read_body(FILE *fp)
{
	mp_raw_t *d;
	int32_t i, at;
	uint8_t tab[256];
	uint64_t z;
	if (fread(&at, 4, 1, fp) != 1 || fread(&z, 8, 1, fp) != 1) return 0;
	if (z != (1ULL<<8|sizeof(mp_fp_t))) return 0;
	d = kom_calloc(mp_raw_t, 1);
	d->at = (mp_alphabet_t)at;
	if (fread(&d->l_labels, 8, 1, fp) != 1 || fread(&d->n_str, 4, 1, fp) != 1 || fread(&d->n_lvl, 4, 1, fp) != 1) goto fail_raw;
	if (d->n_lvl > MP_LVL_MAX) { d->n_lvl = 0; goto fail_raw; }
	if (fread(tab, 1, 256, fp) != 256) goto fail_raw; // placeholder
	d->labels = kom_calloc(char, d->l_labels);
	if (d->l_labels > 0 && fread(d->labels, 1, d->l_labels, fp) != (size_t)d->l_labels) goto fail_raw;
	if (d->n_str > 0) {
		d->head = mp_read_head(fp, d->n_str, d->l_labels, d->labels);
		if (d->head == 0) goto fail_raw;
	}
	for (i = 1; i < (int32_t)d->n_lvl; ++i) {
		mp_lvlr_t *l = &d->lvl[i];
		uint64_t x, y, w;
		uint64_t nx, ny, nw;
		if (fread(&x, 8, 1, fp) != 1 || fread(&y, 8, 1, fp) != 1 || fread(&w, 8, 1, fp) != 1) goto fail_raw;
		bpa_init(&l->off, x&0xff, x>>8);
		bpa_init(&l->a,   y&0xff, y>>8);
		bpa_init(&l->len, w&0xff, w>>8);
		nx = bpa_n64(x&0xff, x>>8);
		ny = bpa_n64(y&0xff, y>>8);
		nw = bpa_n64(w&0xff, w>>8);
		if (nx > 0 && fread(l->off.a, 8, nx, fp) != nx) goto fail_raw;
		if (ny > 0 && fread(l->a.a,   8, ny, fp) != ny) goto fail_raw;
		if (nw > 0 && fread(l->len.a, 8, nw, fp) != nw) goto fail_raw;
		if (i == 1) {
			free(l->len.a);
			memset(&l->len, 0, sizeof(bpa_t));
		}
	}
	mp_raw_index_label(d);
	return d;

fail_raw:
	mp_raw_destroy(d);
	return 0;
}

mp_raw_t *mp_raw_read(const char *fn)
{
	mp_raw_t *d = 0;
	FILE *fp;
	char magic[4];
	fp = fn && strcmp(fn, "-")? fopen(fn, "rb") : stdin;
	if (fp == 0) return 0;
	if (fread(magic, 1, 4, fp) == 4 && strncmp(magic, MP_RAW_MAGIC, 4) == 0)
		d = mp_raw_read_body(fp);
	if (fp != stdin) fclose(fp);
	return d;
}

/**********************
 * Compressed grammar *
 **********************/

static void zg_write_arr(FILE *fp, const mp_zarr_t *za)
{
	uint8_t zero[8];
	uint64_t hdr[4], data_sz8;
	memset(zero, 0, 8);
	hdr[0] = za->n_elem;
	hdr[1] = (uint64_t)za->blk_sz | (uint64_t)za->n_blk << 32;
	hdr[2] = (uint64_t)za->enc | (uint64_t)za->bit << 8;
	hdr[3] = za->data_sz;
	fwrite(hdr, 8, 4, fp);
	if (za->n_blk > 0) {
		data_sz8 = (za->data_sz + 7) / 8 * 8;
		fwrite(za->blk_off, 8, za->n_blk + 1, fp);
		fwrite(za->data, 1, za->data_sz, fp);
		if (data_sz8 > za->data_sz)
			fwrite(zero, 1, data_sz8 - za->data_sz, fp);
	}
}

static int zg_read_arr(FILE *fp, mp_zarr_t *za)
{
	uint8_t pad[8];
	uint64_t hdr[4], data_sz8;
	memset(za, 0, sizeof(*za));
	if (fread(hdr, 8, 4, fp) != 4) return -1;
	za->n_elem  = hdr[0];
	za->blk_sz  = (uint32_t)(hdr[1] & 0xffffffffU);
	za->n_blk   = (uint32_t)(hdr[1] >> 32);
	za->enc     = (uint8_t)(hdr[2] & 0xff);
	za->bit     = (uint8_t)((hdr[2] >> 8) & 0xff);
	za->data_sz = hdr[3];
	if (za->enc > MP_ZENC_A_4REG || za->bit > 64) return -1;
	if (za->enc == MP_ZENC_RAW_U8 && za->bit > 8) return -1;
	{
		uint64_t n_log = za->enc == MP_ZENC_OFF_DVAR? (za->n_elem > 0? za->n_elem - 1 : 0) : za->n_elem;
		if (za->n_blk == 0) {
			if (n_log > 0 || za->data_sz > 0) return -1;
		} else {
			uint64_t exp_blk;
			uint32_t j;
			if (za->blk_sz < 64 || (za->blk_sz & (za->blk_sz - 1)) != 0) return -1;
			if (n_log == 0 || za->data_sz > UINT64_MAX - 7) return -1;
			exp_blk = (n_log - 1) / za->blk_sz + 1;
			if (exp_blk != za->n_blk) return -1;
			data_sz8 = (za->data_sz + 7) / 8 * 8;
			za->blk_off = kom_malloc(uint64_t, (size_t)za->n_blk + 1);
			za->data = kom_malloc(uint8_t, za->data_sz > 0? za->data_sz : 1);
			if (fread(za->blk_off, 8, (size_t)za->n_blk + 1, fp) != (size_t)za->n_blk + 1) return -1;
			if (za->blk_off[0] != 0 || za->blk_off[za->n_blk] != za->data_sz) return -1;
			for (j = 0; j < za->n_blk; ++j)
				if (za->blk_off[j] > za->blk_off[j + 1]) return -1;
			if (fread(za->data, 1, za->data_sz, fp) != za->data_sz) return -1;
			if (data_sz8 > za->data_sz && fread(pad, 1, data_sz8 - za->data_sz, fp) != data_sz8 - za->data_sz) return -1;
		}
	}
	return 0;
}

int32_t mp_zgram_write(const char *fn, const mp_zgram_t *z)
{
	FILE *fp;
	uint32_t i;
	int32_t ret = 0;
	fp = fn && strcmp(fn, "-")? fopen(fn, "wb") : stdout;
	if (fp == 0) return -1;
	mp_write_hdr(fp, MP_ZGRAM_MAGIC, z->at, z->l_labels, z->labels, z->n_str, z->head, z->n_lvl);
	for (i = 1; i < z->n_lvl; ++i) {
		zg_write_arr(fp, &z->lvl[i].off);
		zg_write_arr(fp, &z->lvl[i].a);
		zg_write_arr(fp, &z->lvl[i].len);
	}
	if (ferror(fp)) ret = -1;
	if (fp == stdout) {
		if (fflush(fp) != 0) ret = -1;
	} else {
		if (fclose(fp) != 0) ret = -1;
	}
	return ret;
}

static mp_zgram_t *mp_zgram_read_body(FILE *fp)
{
	mp_zgram_t *z;
	uint32_t i;
	int32_t at;
	uint8_t tab[256];
	uint64_t zhdr;

	if (fread(&at, 4, 1, fp) != 1 || fread(&zhdr, 8, 1, fp) != 1) return 0;
	if (zhdr != (1ULL << 8 | sizeof(mp_fp_t))) return 0;
	z = kom_calloc(mp_zgram_t, 1);
	z->at = (mp_alphabet_t)at;
	if (fread(&z->l_labels, 8, 1, fp) != 1 ||
	    fread(&z->n_str, 4, 1, fp) != 1 ||
	    fread(&z->n_lvl, 4, 1, fp) != 1 ||
	    z->n_lvl > MP_LVL_MAX ||
	    fread(tab, 1, 256, fp) != 256)
	{
		z->n_lvl = 0;
		goto fail_zgram;
	}
	if (z->l_labels < 0) goto fail_zgram;
	z->labels = kom_calloc(char, z->l_labels > 0? z->l_labels : 1);
	if (z->l_labels > 0 && fread(z->labels, 1, z->l_labels, fp) != (size_t)z->l_labels) goto fail_zgram;
	if (z->n_str > 0) {
		z->head = mp_read_head(fp, z->n_str, z->l_labels, z->labels);
		if (z->head == 0) goto fail_zgram;
	}
	for (i = 1; i < z->n_lvl; ++i) {
		if (zg_read_arr(fp, &z->lvl[i].off) < 0 ||
		    zg_read_arr(fp, &z->lvl[i].a)   < 0 ||
		    zg_read_arr(fp, &z->lvl[i].len) < 0) goto fail_zgram;
		if (z->lvl[i].off.n_blk > 0 && z->lvl[i].off.enc != MP_ZENC_OFF_DVAR) goto fail_zgram;
		if (i == 1 && z->lvl[i].a.n_blk > 0 && z->lvl[i].a.enc != MP_ZENC_RAW_U8 && z->lvl[i].a.enc != MP_ZENC_A_VAR) goto fail_zgram;
		if (i > 1 && z->lvl[i].a.n_blk > 0 && z->lvl[i].a.enc != MP_ZENC_A_VAR && z->lvl[i].a.enc != MP_ZENC_A_4REG) goto fail_zgram;
		if (i > 1 && z->lvl[i].len.n_blk > 0 && z->lvl[i].len.enc != MP_ZENC_LEN_BSHUF) goto fail_zgram;
		if (i > 1) {
			uint64_t n_phrase = z->lvl[i].off.n_elem > 0? z->lvl[i].off.n_elem - 1 : 0;
			if (z->lvl[i].len.n_elem != n_phrase) goto fail_zgram;
		}
	}
	for (i = 0; i < z->n_str; ++i) {
		uint32_t lvl = (uint32_t)(z->head[i].head & 0xff);
		uint64_t id = z->head[i].head >> 9;
		if (lvl < 1 || lvl >= z->n_lvl || id + 1 >= z->lvl[lvl].off.n_elem) goto fail_zgram;
	}
	mp_zgram_index_label(z);
	return z;

fail_zgram:
	mp_zgram_destroy(z);
	return 0;
}

mp_zgram_t *mp_zgram_read(const char *fn)
{
	FILE *fp;
	char magic[4];
	mp_zgram_t *z = 0;

	fp = fn && strcmp(fn, "-")? fopen(fn, "rb") : stdin;
	if (fp == 0) return 0;
	if (fread(magic, 1, 4, fp) == 4 && memcmp(magic, MP_ZGRAM_MAGIC, 4) == 0)
		z = mp_zgram_read_body(fp);
	if (fp != stdin) fclose(fp);
	return z;
}

void *mp_read_core(const char *fn, mp_fmt_t *fmt)
{
	void *ret = 0;
	FILE *fp;
	char magic[4];
	if (fmt) *fmt = (mp_fmt_t)0;
	fp = fn && strcmp(fn, "-")? fopen(fn, "rb") : stdin;
	if (fp == 0) return 0;
	if (fread(magic, 1, 4, fp) == 4) {
		if (strncmp(magic, MP_RAW_MAGIC, 4) == 0) {
			ret = mp_raw_read_body(fp);
			if (ret && fmt) *fmt = MP_FMT_MPR;
		} else if (strncmp(magic, MP_ZGRAM_MAGIC, 4) == 0) {
			ret = mp_zgram_read_body(fp);
			if (ret && fmt) *fmt = MP_FMT_MPZ;
		}
	}
	if (fp != stdin) fclose(fp);
	return ret;
}

mp_raw_t *mp_read(const char *fn, int32_t n_thread)
{
	mp_fmt_t fmt;
	void *p = mp_read_core(fn, &fmt);
	if (p == 0) return 0;
	if (fmt == MP_FMT_MPR) return (mp_raw_t*)p;
	if (fmt == MP_FMT_MPZ) {
		mp_raw_t *d = mp_raw_from_zg((mp_zgram_t*)p, n_thread < 1? 1 : n_thread);
		mp_zgram_destroy((mp_zgram_t*)p);
		return d;
	}
	return 0;
}

/*****************
 * Mapping index *
 *****************/

int32_t mp_midx_write(const char *fn, const mp_midx_t *g)
{
	FILE *fp;
	uint8_t zero[8];
	int32_t ret = 0, pad = 0;
	int64_t l_labels8;
	uint64_t z, off_meta, n_off64, n_idx;

	fp = fn && strcmp(fn, "-")? fopen(fn, "wb") : stdout;
	if (fp == 0) return -1;
	memset(zero, 0, 8);
	l_labels8 = (g->l_labels + 7) / 8 * 8;
	z = 1ULL<<8 | sizeof(mp_fp_t); // 1 for XXH3_64bits
	off_meta = (uint64_t)g->off.sz<<8 | g->off.b;
	n_off64 = bpa_n64(g->off.b, g->off.sz);
	n_idx = 1ULL << g->seed_pre;

	fwrite(MP_MIDX_MAGIC, 1, 4, fp);
	fwrite(&g->id_shift, 4, 1, fp);
	fwrite(&z, 8, 1, fp);
	fwrite(&g->n_lvl, 4, 1, fp);
	fwrite(&g->n_str, 4, 1, fp);
	fwrite(&g->seed_pre, 4, 1, fp);
	fwrite(&pad, 4, 1, fp);
	fwrite(&l_labels8, 8, 1, fp);
	fwrite(&g->n_up, 8, 1, fp);
	fwrite(&g->n_seed, 8, 1, fp);
	fwrite(&off_meta, 8, 1, fp);

	if (g->n_lvl > 0) fwrite(g->lvl_off, 8, (size_t)g->n_lvl + 1, fp);
	if (g->l_labels > 0) fwrite(g->labels, 1, g->l_labels, fp);
	if (l_labels8 > g->l_labels)
		fwrite(zero, 1, l_labels8 - g->l_labels, fp);
	if (g->n_str > 0) fwrite(g->str_len, 8, g->n_str, fp);
	if (n_off64 > 0) fwrite(g->off.a, 8, n_off64, fp);
	if (g->n_up > 0) fwrite(g->up, 8, g->n_up, fp);
	fwrite(g->seed_idx, 8, n_idx, fp);
	if (g->n_seed > 0) fwrite(g->seed, sizeof(mp_seed_t), g->n_seed, fp);

	if (ferror(fp)) ret = -1;
	if (fp == stdout) {
		if (fflush(fp) != 0) ret = -1;
	} else {
		if (fclose(fp) != 0) ret = -1;
	}
	return ret;
}

static mp_midx_t *mp_midx_read_body(FILE *fp)
{
	mp_midx_t *g;
	int32_t pad;
	uint64_t z, off_meta, n_off64, n_idx, i;

	g = kom_calloc(mp_midx_t, 1);
	if (fread(&g->id_shift, 4, 1, fp) != 1 ||
	    fread(&z, 8, 1, fp) != 1 ||
	    fread(&g->n_lvl, 4, 1, fp) != 1 ||
	    fread(&g->n_str, 4, 1, fp) != 1 ||
	    fread(&g->seed_pre, 4, 1, fp) != 1 ||
	    fread(&pad, 4, 1, fp) != 1 ||
	    fread(&g->l_labels, 8, 1, fp) != 1 ||
	    fread(&g->n_up, 8, 1, fp) != 1 ||
	    fread(&g->n_seed, 8, 1, fp) != 1 ||
	    fread(&off_meta, 8, 1, fp) != 1) goto fail_midx;

	if (z != (1ULL<<8 | sizeof(mp_fp_t))) goto fail_midx;
	if (g->id_shift < 1 || g->id_shift > 63) goto fail_midx;
	if (g->n_lvl < 0 || g->n_lvl >= MP_LVL_MAX) goto fail_midx;
	if (g->n_str < 0 || g->l_labels < 0) goto fail_midx;
	if (g->seed_pre < 1 || g->seed_pre > 30) goto fail_midx;
	if ((off_meta & 0xff) > 64) goto fail_midx;

	if (g->n_lvl > 0 && fread(g->lvl_off, 8, (size_t)g->n_lvl + 1, fp) != (size_t)g->n_lvl + 1)
		goto fail_midx;
	if (g->l_labels > 0) {
		g->labels = kom_malloc(char, g->l_labels);
		if (fread(g->labels, 1, g->l_labels, fp) != (size_t)g->l_labels) goto fail_midx;
	}
	if (g->n_str > 0) {
		const char *p, *end;
		if (g->l_labels <= 0 || g->labels[g->l_labels - 1] != 0) goto fail_midx;
		g->str_label = kom_calloc(char*, g->n_str);
		for (i = 0, p = g->labels, end = g->labels + g->l_labels; i < (uint64_t)g->n_str; ++i) {
			if (p >= end) goto fail_midx;
			g->str_label[i] = (char*)p;
			p += strlen(p) + 1;
		}
		if (p > end) goto fail_midx;
		g->str_len = kom_malloc(int64_t, g->n_str);
		if (fread(g->str_len, 8, g->n_str, fp) != (size_t)g->n_str) goto fail_midx;
	}

	if (g->n_up == 0) {
		if (off_meta != 0) goto fail_midx;
	} else {
		uint64_t off_b = off_meta & 0xff, off_sz = off_meta >> 8;
		if (off_b == 0 || off_sz != g->lvl_off[g->n_lvl] + 1) goto fail_midx;
		n_off64 = bpa_n64((int32_t)off_b, off_sz);
		bpa_init(&g->off, (int32_t)off_b, off_sz);
		if (n_off64 > 0 && fread(g->off.a, 8, n_off64, fp) != n_off64) goto fail_midx;
	}
	if (g->n_up > 0) {
		g->up = kom_malloc(uint64_t, g->n_up);
		if (fread(g->up, 8, g->n_up, fp) != g->n_up) goto fail_midx;
	}
	n_idx = 1ULL << g->seed_pre;
	g->seed_idx = kom_malloc(uint64_t, n_idx);
	if (fread(g->seed_idx, 8, n_idx, fp) != n_idx) goto fail_midx;
	for (i = 0; i < n_idx; ++i) {
		uint64_t st = g->seed_idx[i] >> 32, cnt = (uint32_t)g->seed_idx[i];
		if (st > g->n_seed || cnt > g->n_seed - st) goto fail_midx;
	}
	if (g->n_seed > 0) {
		g->seed = kom_malloc(mp_seed_t, g->n_seed);
		if (fread(g->seed, sizeof(mp_seed_t), g->n_seed, fp) != g->n_seed) goto fail_midx;
	}
	return g;

fail_midx:
	mp_midx_destroy(g);
	return 0;
}

mp_midx_t *mp_midx_read(const char *fn)
{
	mp_midx_t *g = 0;
	FILE *fp;
	char magic[4];
	fp = fn && strcmp(fn, "-")? fopen(fn, "rb") : stdin;
	if (fp == 0) return 0;
	if (fread(magic, 1, 4, fp) == 4 && memcmp(magic, MP_MIDX_MAGIC, 4) == 0)
		g = mp_midx_read_body(fp);
	if (fp != stdin) fclose(fp);
	return g;
}
