#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>
#include "mppriv.h"
#include "bpa.h"
#include "kommon.h"

#define MP_RAW_MAGIC "MPR\1"
#define MP_ZGRAM_MAGIC "MPZ\1"

int32_t mp_raw_write(const char *fn, const mp_raw_t *d)
{
	FILE *fp;
	int32_t i, at;
	uint8_t tab[256], zero[8];
	uint64_t l_labels8, z = 0;
	fp = fn && strcmp(fn, "-")? fopen(fn, "wb") : stdout;
	if (fp == 0) return -1;
	at = (int32_t)d->at;
	memset(tab, 0, 256);
	memset(zero, 0, 8);
	l_labels8 = (d->l_labels + 7) / 8 * 8;
	fwrite(MP_RAW_MAGIC, 1, 4, fp);
	fwrite(&at, 4, 1, fp);
	z = 1ULL<<8 | sizeof(mp_fp_t); // 1 for XXH3_64bits
	fwrite(&z, 8, 1, fp);
	fwrite(&l_labels8, 8, 1, fp);
	fwrite(&d->n_str, 4, 1, fp);
	fwrite(&d->n_lvl, 4, 1, fp);
	fwrite(tab, 1, 256, fp); // placeholder
	fwrite(d->labels, 1, d->l_labels, fp);
	if (l_labels8 > d->l_labels) // make sure 8-byte aligned
		fwrite(zero, 1, l_labels8 - d->l_labels, fp);
	for (i = 0; i < d->n_str; ++i)
		fwrite(&d->head[i].head, 1, 8, fp);
	for (i = 1; i < d->n_lvl; ++i) {
		const mp_lvlr_t *l = &d->lvl[i];
		uint64_t x = (uint64_t)l->off.sz<<8 | l->off.b;
		uint64_t y = (uint64_t)l->a.sz<<8   | l->a.b;
		uint64_t z = (uint64_t)l->len.sz<<8 | l->len.b;
		fwrite(&x, 8, 1, fp);
		fwrite(&y, 8, 1, fp);
		fwrite(&z, 8, 1, fp);
		fwrite(l->off.a, 8, bpa_n64(x&0xff, x>>8), fp);
		fwrite(l->a.a,   8, bpa_n64(y&0xff, y>>8), fp);
		fwrite(l->len.a, 8, bpa_n64(z&0xff, z>>8), fp);
	}
	if (fp != stdout) fclose(fp);
	return 0;
}

static mp_raw_t *mp_raw_read_body(FILE *fp)
{
	mp_raw_t *d;
	int32_t i, at;
	uint8_t tab[256];
	char *p;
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
	d->head = kom_calloc(mp_strhead_t, d->n_str);
	for (i = 0, p = d->labels; i < (int32_t)d->n_str; ++i) {
		if (p >= d->labels + d->l_labels) goto fail_raw;
		if (fread(&d->head[i].head, 8, 1, fp) != 1) goto fail_raw;
		d->head[i].label = p;
		p += strlen(p) + 1;
	}
	if (p - d->labels > d->l_labels) goto fail_raw;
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
	if (za->n_blk > 0) {
		if (za->blk_sz < 64 || (za->blk_sz & (za->blk_sz - 1)) != 0) return -1;
		data_sz8 = (za->data_sz + 7) / 8 * 8;
		za->blk_off = kom_malloc(uint64_t, za->n_blk + 1);
		za->data = kom_malloc(uint8_t, za->data_sz > 0? za->data_sz : 1);
		if (fread(za->blk_off, 8, za->n_blk + 1, fp) != za->n_blk + 1) return -1;
		if (fread(za->data, 1, za->data_sz, fp) != za->data_sz) return -1;
		if (data_sz8 > za->data_sz && fread(pad, 1, data_sz8 - za->data_sz, fp) != data_sz8 - za->data_sz) return -1;
	}
	return 0;
}

int32_t mp_zgram_write(const char *fn, const mp_zgram_t *z)
{
	FILE *fp;
	uint32_t i;
	int32_t at;
	uint8_t tab[256], zero[8];
	uint64_t l_labels8, zhdr;

	fp = fn && strcmp(fn, "-")? fopen(fn, "wb") : stdout;
	if (fp == 0) return -1;
	at = (int32_t)z->at;
	memset(tab, 0, 256);
	memset(zero, 0, 8);
	l_labels8 = (z->l_labels + 7) / 8 * 8;
	zhdr = 1ULL << 8 | sizeof(mp_fp_t); // 1 for XXH3_64bits
	fwrite(MP_ZGRAM_MAGIC, 1, 4, fp);
	fwrite(&at, 4, 1, fp);
	fwrite(&zhdr, 8, 1, fp);
	fwrite(&l_labels8, 8, 1, fp);
	fwrite(&z->n_str, 4, 1, fp);
	fwrite(&z->n_lvl, 4, 1, fp);
	fwrite(tab, 1, 256, fp);
	if (z->l_labels > 0) fwrite(z->labels, 1, z->l_labels, fp);
	if (l_labels8 > (uint64_t)z->l_labels)
		fwrite(zero, 1, l_labels8 - z->l_labels, fp);
	for (i = 0; i < z->n_str; ++i)
		fwrite(&z->head[i].head, 8, 1, fp);
	for (i = 1; i < z->n_lvl; ++i) {
		zg_write_arr(fp, &z->lvl[i].off);
		zg_write_arr(fp, &z->lvl[i].a);
		zg_write_arr(fp, &z->lvl[i].len);
	}
	if (fp != stdout) fclose(fp);
	return 0;
}

static mp_zgram_t *mp_zgram_read_body(FILE *fp)
{
	mp_zgram_t *z;
	uint32_t i;
	int32_t at;
	uint8_t tab[256];
	uint64_t zhdr;
	char *p;

	if (fread(&at, 4, 1, fp) != 1 || fread(&zhdr, 8, 1, fp) != 1) return 0;
	if (zhdr != (1ULL << 8 | sizeof(mp_fp_t))) return 0;
	z = kom_calloc(mp_zgram_t, 1);
	z->at = (mp_alphabet_t)at;
	if (fread(&z->l_labels, 8, 1, fp) != 1 ||
	    fread(&z->n_str, 4, 1, fp) != 1 ||
	    fread(&z->n_lvl, 4, 1, fp) != 1 ||
	    z->n_lvl > MP_LVL_MAX ||
	    fread(tab, 1, 256, fp) != 256) {
		z->n_lvl = 0;
		goto fail_zgram;
	}
	z->labels = kom_calloc(char, z->l_labels > 0? z->l_labels : 1);
	if (z->l_labels > 0 && fread(z->labels, 1, z->l_labels, fp) != (size_t)z->l_labels) goto fail_zgram;
	z->head = kom_calloc(mp_strhead_t, z->n_str);
	for (i = 0, p = z->labels; i < z->n_str; ++i) {
		if (p >= z->labels + z->l_labels) goto fail_zgram;
		if (fread(&z->head[i].head, 8, 1, fp) != 1) goto fail_zgram;
		z->head[i].label = p;
		p += strlen(p) + 1;
	}
	if (p - z->labels > z->l_labels) goto fail_zgram;
	for (i = 1; i < z->n_lvl; ++i) {
		if (zg_read_arr(fp, &z->lvl[i].off) < 0 ||
		    zg_read_arr(fp, &z->lvl[i].a)   < 0 ||
		    zg_read_arr(fp, &z->lvl[i].len) < 0) goto fail_zgram;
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

mp_raw_t *mp_read(const char *fn)
{
	mp_fmt_t fmt;
	void *p = mp_read_core(fn, &fmt);
	if (p == 0) return 0;
	if (fmt == MP_FMT_MPR) return (mp_raw_t*)p;
	if (fmt == MP_FMT_MPZ) {
		mp_raw_t *d = mp_raw_from_zg((mp_zgram_t*)p, 1);
		mp_zgram_destroy((mp_zgram_t*)p);
		return d;
	}
	return 0;
}
