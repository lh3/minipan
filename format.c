#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>
#include "mppriv.h"
#include "bpa.h"
#include "kommon.h"

#define MP_RAW_MAGIC "MPR\1"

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
	fclose(fp);
	return 0;
}

mp_raw_t *mp_raw_read(const char *fn)
{
	mp_raw_t *d;
	FILE *fp;
	int32_t i, at;
	uint8_t tab[256];
	char magic[4], *p;
	uint64_t z;
	fp = fn && strcmp(fn, "-")? fopen(fn, "rb") : stdin;
	if (fp == 0) return 0;
	fread(magic, 1, 4, fp);
	fread(&at, 4, 1, fp);
	fread(&z, 8, 1, fp);
	if (strncmp(magic, MP_RAW_MAGIC, 4) != 0 || z != (1ULL<<8|sizeof(mp_fp_t))) {
		fclose(fp);
		return 0;
	}
	d = kom_calloc(mp_raw_t, 1);
	d->at = (mp_alphabet_t)at;
	fread(&d->l_labels, 8, 1, fp);
	fread(&d->n_str, 4, 1, fp);
	fread(&d->n_lvl, 4, 1, fp);
	assert(d->n_lvl <= MP_LVL_MAX);
	fread(tab, 1, 256, fp); // placeholder
	d->labels = kom_calloc(char, d->l_labels);
	fread(d->labels, 1, d->l_labels, fp);
	d->head = kom_calloc(mp_strhead_t, d->n_str);
	for (i = 0, p = d->labels; i < d->n_str; ++i) {
		fread(&d->head[i].head, 8, 1, fp);
		d->head[i].label = p;
		p += strlen(p) + 1;
	}
	assert(p - d->labels <= d->l_labels); // TODO: return an error, not aborting
	for (i = 1; i < d->n_lvl; ++i) {
		mp_lvlr_t *l = &d->lvl[i];
		uint64_t x, y, z;
		fread(&x, 8, 1, fp);
		fread(&y, 8, 1, fp);
		fread(&z, 8, 1, fp);
		bpa_init(&l->off, x&0xff, x>>8);
		bpa_init(&l->a,   y&0xff, y>>8);
		bpa_init(&l->len, z&0xff, z>>8);
		fread(l->off.a, 8, bpa_n64(x&0xff, x>>8), fp);
		fread(l->a.a,   8, bpa_n64(y&0xff, y>>8), fp);
		fread(l->len.a, 8, bpa_n64(z&0xff, z>>8), fp);
	}
	fclose(fp);
	mp_raw_index_label(d);
	return d;
}
