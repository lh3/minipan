#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>
#include <zstd.h>
#include "mppriv.h"
#include "kommon.h"
#include "kthread.h"

/*********************
 * Utility & codecs  *
 *********************/

static inline uint32_t zg_zigzag32(int32_t v)
{
	return ((uint32_t)v << 1) ^ (uint32_t)(v >> 31);
}

static inline int32_t zg_unzigzag32(uint32_t v)
{
	return (int32_t)((v >> 1) ^ -(int32_t)(v & 1));
}

static inline int zg_blk_shift(uint32_t blk_sz)
{
	return __builtin_ctz(blk_sz);
}

static size_t zg_enc_varint_u64(const uint64_t *src, size_t n, uint8_t *dst)
{
	size_t i, p = 0;
	for (i = 0; i < n; ++i) {
		uint64_t v = src[i];
		while (v >= 0x80) {
			dst[p++] = (uint8_t)((v & 0x7f) | 0x80);
			v >>= 7;
		}
		dst[p++] = (uint8_t)v;
	}
	return p;
}

static int zg_dec_varint_u64(const uint8_t *src, size_t src_len, size_t n, uint64_t *dst)
{
	size_t i, p = 0;
	for (i = 0; i < n; ++i) {
		uint64_t v = 0;
		unsigned sh = 0;
		for (;;) {
			uint8_t b;
			if (p >= src_len || sh >= 64) return -1;
			b = src[p++];
			v |= (uint64_t)(b & 0x7f) << sh;
			if (!(b & 0x80)) break;
			sh += 7;
		}
		dst[i] = v;
	}
	return p == src_len? 0 : -1;
}

static size_t zg_enc_varint_u32(const uint32_t *src, size_t n, uint8_t *dst)
{
	size_t i, p = 0;
	for (i = 0; i < n; ++i) {
		uint32_t v = src[i];
		while (v >= 0x80) {
			dst[p++] = (uint8_t)((v & 0x7f) | 0x80);
			v >>= 7;
		}
		dst[p++] = (uint8_t)v;
	}
	return p;
}

static int zg_dec_varint_u32(const uint8_t *src, size_t src_len, size_t n, uint32_t *dst)
{
	size_t i, p = 0;
	for (i = 0; i < n; ++i) {
		uint32_t v = 0;
		unsigned sh = 0;
		for (;;) {
			uint8_t b;
			if (p >= src_len || sh >= 32) return -1;
			b = src[p++];
			v |= (uint32_t)(b & 0x7f) << sh;
			if (!(b & 0x80)) break;
			sh += 7;
		}
		dst[i] = v;
	}
	return p == src_len? 0 : -1;
}

static size_t zg_max_uncomp(uint8_t enc, uint32_t blk_sz)
{
	if (enc == MP_ZENC_RAW_U8) return blk_sz;
	if (enc == MP_ZENC_OFF_DVAR) return 8 + (size_t)blk_sz * 10;
	if (enc == MP_ZENC_LEN_BSHUF) return 1 + (size_t)blk_sz * 8;
	if (enc == MP_ZENC_A_VAR) return (size_t)blk_sz * 5;
	return ((size_t)blk_sz + 7) / 8 + ((size_t)blk_sz + 3) / 4 + (size_t)blk_sz * 5;
}

static size_t zg_encode_block(const bpa_t *src, uint8_t enc, uint64_t es, size_t ne,
                              uint8_t *enc_buf, uint64_t *u64_tmp, uint32_t *u32_tmp)
{
	size_t j;
	if (enc == MP_ZENC_RAW_U8) {
		for (j = 0; j < ne; ++j)
			enc_buf[j] = (uint8_t)bpa_get(src, es + j);
		return ne;
	} else if (enc == MP_ZENC_OFF_DVAR) {
		uint64_t prev = bpa_get(src, es);
		memcpy(enc_buf, &prev, 8);
		for (j = 0; j < ne; ++j) {
			uint64_t cur = bpa_get(src, es + j + 1);
			u64_tmp[j] = cur - prev;
			prev = cur;
		}
		return 8 + zg_enc_varint_u64(u64_tmp, ne, enc_buf + 8);
	} else if (enc == MP_ZENC_LEN_BSHUF) {
		uint64_t max_v = 0;
		int b, nb = 1;
		for (j = 0; j < ne; ++j) {
			uint64_t v = bpa_get(src, es + j);
			u64_tmp[j] = v;
			if (v > max_v) max_v = v;
		}
		while (nb < 8 && (max_v >> (nb * 8)) != 0) ++nb;
		enc_buf[0] = (uint8_t)nb;
		for (b = 0; b < nb; ++b) {
			uint8_t *out = enc_buf + 1 + (size_t)b * ne;
			int sh = b * 8;
			for (j = 0; j < ne; ++j)
				out[j] = (uint8_t)(u64_tmp[j] >> sh);
		}
		return 1 + (size_t)nb * ne;
	} else if (enc == MP_ZENC_A_VAR) {
		for (j = 0; j < ne; ++j)
			u32_tmp[j] = (uint32_t)bpa_get(src, es + j);
		return zg_enc_varint_u32(u32_tmp, ne, enc_buf);
	} else { // MP_ZENC_A_4REG
		size_t sb = (ne + 7) >> 3;
		size_t tb = (ne + 3) >> 2;
		int32_t reg[4] = { 0, 0, 0, 0 };
		memset(enc_buf, 0, sb + tb);
		for (j = 0; j < ne; ++j) {
			uint32_t v = (uint32_t)bpa_get(src, es + j);
			int32_t id = (int32_t)(v >> 1), best_d = 0;
			int r, best = 0;
			uint32_t best_a = 0xffffffffU;
			if (v & 1) enc_buf[j >> 3] |= (uint8_t)(1U << (j & 7));
			for (r = 0; r < 4; ++r) {
				int32_t d = id - reg[r];
				uint32_t a = d < 0? (uint32_t)-d : (uint32_t)d;
				if (a < best_a) best_a = a, best_d = d, best = r;
			}
			reg[best] = id;
			enc_buf[sb + (j >> 2)] |= (uint8_t)(best << ((j & 3) * 2));
			u32_tmp[j] = zg_zigzag32(best_d);
		}
		return sb + tb + zg_enc_varint_u32(u32_tmp, ne, enc_buf + sb + tb);
	}
}

static int zg_decode_block(const mp_zarr_t *za, uint32_t bi, ZSTD_DCtx *dctx,
                           uint8_t *tmp, size_t tmp_cap, void *out)
{
	uint64_t n_log, es;
	size_t ne, j, dsz, csz;
	const uint8_t *csrc;

	if (bi >= za->n_blk) return -1;
	if (za->blk_off[bi] > za->blk_off[bi + 1] || za->blk_off[bi + 1] > za->data_sz) return -1;
	n_log = za->enc == MP_ZENC_OFF_DVAR? (za->n_elem > 0? za->n_elem - 1 : 0) : za->n_elem;
	es = (uint64_t)bi * za->blk_sz;
	if (es >= n_log) return -1;
	ne = es + za->blk_sz <= n_log? za->blk_sz : (size_t)(n_log - es);
	csrc = za->data + za->blk_off[bi];
	csz = (size_t)(za->blk_off[bi + 1] - za->blk_off[bi]);

	if (za->enc == MP_ZENC_RAW_U8) {
		uint8_t *p = (uint8_t*)out;
		if (za->bit > 8) return -1;
		dsz = ZSTD_decompressDCtx(dctx, out, ne, csrc, csz);
		if (ZSTD_isError(dsz) || dsz != ne) return -1;
		if (za->bit < 8) {
			uint8_t bad = 0, mask = (uint8_t)(~((1U << za->bit) - 1));
			for (j = 0; j < ne; ++j) bad |= (uint8_t)(p[j] & mask);
			if (bad) return -1;
		}
		return 0;
	}
	dsz = ZSTD_decompressDCtx(dctx, tmp, tmp_cap, csrc, csz);
	if (ZSTD_isError(dsz)) return -1;

	if (za->enc == MP_ZENC_OFF_DVAR) {
		uint64_t *dst = (uint64_t*)out;
		uint64_t base;
		if (dsz < 8) return -1;
		memcpy(&base, tmp, 8);
		dst[0] = base;
		if (zg_dec_varint_u64(tmp + 8, dsz - 8, ne, dst + 1) < 0) return -1;
		for (j = 0; j < ne; ++j)
			dst[j + 1] += dst[j];
	} else if (za->enc == MP_ZENC_LEN_BSHUF) {
		uint64_t *dst = (uint64_t*)out;
		int b, nb;
		if (dsz < 1) return -1;
		nb = tmp[0];
		if (nb < 1 || nb > 8 || 1 + (size_t)nb * ne != dsz) return -1;
		memset(dst, 0, ne * sizeof(uint64_t));
		for (b = 0; b < nb; ++b) {
			const uint8_t *in = tmp + 1 + (size_t)b * ne;
			int sh = b * 8;
			for (j = 0; j < ne; ++j)
				dst[j] |= (uint64_t)in[j] << sh;
		}
	} else if (za->enc == MP_ZENC_A_VAR) {
		if (zg_dec_varint_u32(tmp, dsz, ne, (uint32_t*)out) < 0) return -1;
	} else if (za->enc == MP_ZENC_A_4REG) {
		uint32_t *dst = (uint32_t*)out;
		size_t sb = (ne + 7) >> 3;
		size_t tb = (ne + 3) >> 2;
		int32_t reg[4] = { 0, 0, 0, 0 };
		if (dsz < sb + tb) return -1;
		if (zg_dec_varint_u32(tmp + sb + tb, dsz - sb - tb, ne, dst) < 0) return -1;
		for (j = 0; j < ne; ++j) {
			uint8_t strand = (tmp[j >> 3] >> (j & 7)) & 1;
			int sel = (tmp[sb + (j >> 2)] >> ((j & 3) * 2)) & 3;
			int32_t id = reg[sel] + zg_unzigzag32(dst[j]);
			reg[sel] = id;
			dst[j] = ((uint32_t)id << 1) | strand;
		}
	} else {
		return -1;
	}
	return 0;
}

/*******************************
 * Parallel array comp/decomp  *
 *******************************/

typedef struct {
	ZSTD_CCtx *cctx;
	uint8_t *enc_buf, *cbuf;
	uint64_t *u64_tmp;
	uint32_t *u32_tmp;
} zg_cwrk_t;

typedef struct {
	const bpa_t *src;
	uint8_t enc;
	uint32_t blk_sz, n_blk;
	int32_t zstd_lvl;
	size_t ccap;
	zg_cwrk_t *w;
	uint8_t **c_ptr;
	size_t *c_len;
} zg_comp_aux_t;

static void worker_comp_blk(void *data, long bi, int tid)
{
	zg_comp_aux_t *a = (zg_comp_aux_t*)data;
	zg_cwrk_t *w = &a->w[tid];
	uint64_t n_log = a->enc == MP_ZENC_OFF_DVAR? a->src->sz - 1 : a->src->sz;
	uint64_t es = (uint64_t)bi * a->blk_sz;
	size_t ne = es + a->blk_sz <= n_log? a->blk_sz : (size_t)(n_log - es);
	size_t usz, csz;
	usz = zg_encode_block(a->src, a->enc, es, ne, w->enc_buf, w->u64_tmp, w->u32_tmp);
	csz = ZSTD_compress2(w->cctx, w->cbuf, a->ccap, w->enc_buf, usz);
	assert(!ZSTD_isError(csz));
	a->c_ptr[bi] = kom_malloc(uint8_t, csz);
	memcpy(a->c_ptr[bi], w->cbuf, csz);
	a->c_len[bi] = csz;
}

static void zg_comp_arr(const bpa_t *src, uint8_t enc, uint32_t blk_sz, int32_t zstd_lvl, int32_t n_thread, mp_zarr_t *za)
{
	uint64_t n_log, off;
	uint32_t bi, n_blk;
	int32_t i, n_t;
	size_t max_u;
	zg_comp_aux_t aux;

	memset(za, 0, sizeof(*za));
	za->n_elem = src->sz;
	za->blk_sz = blk_sz;
	za->enc = enc;
	za->bit = (uint8_t)src->b;
	n_log = enc == MP_ZENC_OFF_DVAR? (src->sz > 0? src->sz - 1 : 0) : src->sz;
	if (n_log == 0) return;

	n_blk = (uint32_t)((n_log + blk_sz - 1) / blk_sz);
	za->n_blk = n_blk;
	n_t = n_thread > 1 && n_blk >= 4? n_thread : 1;
	max_u = zg_max_uncomp(enc, blk_sz);

	memset(&aux, 0, sizeof(aux));
	aux.src = src;
	aux.enc = enc;
	aux.blk_sz = blk_sz;
	aux.n_blk = n_blk;
	aux.zstd_lvl = zstd_lvl;
	aux.ccap = ZSTD_compressBound(max_u) + 16;
	aux.w = kom_calloc(zg_cwrk_t, n_t);
	aux.c_ptr = kom_calloc(uint8_t*, n_blk);
	aux.c_len = kom_calloc(size_t, n_blk);
	for (i = 0; i < n_t; ++i) {
		aux.w[i].cctx = ZSTD_createCCtx();
		ZSTD_CCtx_setParameter(aux.w[i].cctx, ZSTD_c_compressionLevel, zstd_lvl);
		ZSTD_CCtx_setParameter(aux.w[i].cctx, ZSTD_c_checksumFlag, 1);
		aux.w[i].enc_buf = kom_malloc(uint8_t, max_u);
		aux.w[i].cbuf = kom_malloc(uint8_t, aux.ccap);
		if (enc == MP_ZENC_OFF_DVAR || enc == MP_ZENC_LEN_BSHUF)
			aux.w[i].u64_tmp = kom_malloc(uint64_t, blk_sz);
		if (enc == MP_ZENC_A_VAR || enc == MP_ZENC_A_4REG)
			aux.w[i].u32_tmp = kom_malloc(uint32_t, blk_sz);
	}
	kt_for(n_t, worker_comp_blk, &aux, (long)n_blk);

	za->blk_off = kom_malloc(uint64_t, n_blk + 1);
	for (bi = 0, off = 0; bi < n_blk; ++bi) {
		za->blk_off[bi] = off;
		off += aux.c_len[bi];
	}
	za->blk_off[n_blk] = off;
	za->data_sz = off;
	za->data = kom_malloc(uint8_t, off > 0? off : 1);
	for (bi = 0; bi < n_blk; ++bi) {
		memcpy(za->data + za->blk_off[bi], aux.c_ptr[bi], aux.c_len[bi]);
		free(aux.c_ptr[bi]);
	}
	for (i = 0; i < n_t; ++i) {
		ZSTD_freeCCtx(aux.w[i].cctx);
		free(aux.w[i].enc_buf); free(aux.w[i].cbuf);
		free(aux.w[i].u64_tmp); free(aux.w[i].u32_tmp);
	}
	free(aux.w); free(aux.c_ptr); free(aux.c_len);
}

typedef struct {
	ZSTD_DCtx *dctx;
	uint8_t *tmp;
	void *out;
	int err;
} zg_dwrk_t;

typedef struct {
	const mp_zarr_t *za;
	bpa_t *dst;
	size_t tmp_cap;
	zg_dwrk_t *w;
} zg_decomp_aux_t;

static void worker_decomp_blk(void *data, long bi, int tid)
{
	zg_decomp_aux_t *a = (zg_decomp_aux_t*)data;
	const mp_zarr_t *za = a->za;
	zg_dwrk_t *w = &a->w[tid];
	uint64_t n_log = za->enc == MP_ZENC_OFF_DVAR? za->n_elem - 1 : za->n_elem;
	uint64_t es = (uint64_t)bi * za->blk_sz;
	size_t j, ne = es + za->blk_sz <= n_log? za->blk_sz : (size_t)(n_log - es);

	if (w->err) return;
	if (zg_decode_block(za, (uint32_t)bi, w->dctx, w->tmp, a->tmp_cap, w->out) < 0) {
		w->err = 1;
		return;
	}
	if (a->dst->b == 0) return;
	if (za->enc == MP_ZENC_RAW_U8) {
		const uint8_t *v = (const uint8_t*)w->out;
		for (j = 0; j < ne; ++j) bpa_set0(a->dst, es + j, v[j]);
	} else if (za->enc == MP_ZENC_OFF_DVAR || za->enc == MP_ZENC_LEN_BSHUF) {
		const uint64_t *v = (const uint64_t*)w->out;
		for (j = 0; j < ne; ++j) bpa_set0(a->dst, es + j, v[j]);
	} else {
		const uint32_t *v = (const uint32_t*)w->out;
		for (j = 0; j < ne; ++j) bpa_set0(a->dst, es + j, v[j]);
	}
}

static int zg_decomp_arr(const mp_zarr_t *za, int32_t n_thread, bpa_t *dst, uint64_t off_last)
{
	int32_t i, n_t, err = 0;
	size_t out_sz;
	zg_decomp_aux_t aux;

	bpa_init(dst, za->bit, za->n_elem);
	if (za->n_blk == 0) return 0;

	n_t = n_thread > 1 && za->n_blk >= 4? n_thread : 1;
	memset(&aux, 0, sizeof(aux));
	aux.za = za;
	aux.dst = dst;
	aux.tmp_cap = zg_max_uncomp(za->enc, za->blk_sz);
	aux.w = kom_calloc(zg_dwrk_t, n_t);
	if (za->enc == MP_ZENC_RAW_U8) out_sz = za->blk_sz;
	else if (za->enc == MP_ZENC_OFF_DVAR) out_sz = ((size_t)za->blk_sz + 1) * sizeof(uint64_t);
	else if (za->enc == MP_ZENC_LEN_BSHUF) out_sz = (size_t)za->blk_sz * sizeof(uint64_t);
	else out_sz = (size_t)za->blk_sz * sizeof(uint32_t);
	for (i = 0; i < n_t; ++i) {
		aux.w[i].dctx = ZSTD_createDCtx();
		aux.w[i].tmp = kom_malloc(uint8_t, aux.tmp_cap);
		aux.w[i].out = malloc(out_sz);
	}
	kt_for(n_t, worker_decomp_blk, &aux, (long)za->n_blk);
	for (i = 0; i < n_t; ++i) {
		err |= aux.w[i].err;
		ZSTD_freeDCtx(aux.w[i].dctx);
		free(aux.w[i].tmp); free(aux.w[i].out);
	}
	free(aux.w);
	if (err) return -1;
	if (za->enc == MP_ZENC_OFF_DVAR && dst->b > 0)
		bpa_set0(dst, za->n_elem - 1, off_last);
	return 0;
}

/****************************
 * Labels & lifecycle       *
 ****************************/

int32_t mp_zgram_index_label(mp_zgram_t *z)
{
	uint32_t i;
	int32_t n_dup = 0;
	if (z->h) mp_strmap_destroy(z->h);
	z->h = mp_strmap_init();
	for (i = 0; i < z->n_str; ++i) {
		int absent;
		mp_strmap_put(z->h, z->head[i].label, i, &absent);
		if (!absent) ++n_dup;
	}
	if (kom_verbose >= 2 && n_dup != 0)
		fprintf(stderr, "[W::%s] duplicated string names; only the first is recognized\n", __func__);
	return n_dup;
}

int32_t mp_zgram_label2idx(const mp_zgram_t *z, const char *label)
{
	return (int32_t)mp_strmap_get(z->h, label);
}

void mp_zgram_destroy(mp_zgram_t *z)
{
	uint32_t i;
	if (z == 0) return;
	if (z->h) mp_strmap_destroy(z->h);
	for (i = 1; i < z->n_lvl; ++i) {
		free(z->lvl[i].off.blk_off); free(z->lvl[i].off.data);
		free(z->lvl[i].a.blk_off);   free(z->lvl[i].a.data);
		free(z->lvl[i].len.blk_off); free(z->lvl[i].len.data);
	}
	free(z->labels);
	free(z->head);
	free(z);
}

/*******************************
 * Conversion: raw <=> zgram   *
 *******************************/

mp_zgram_t *mp_zg_from_raw(const mp_raw_t *d, const mp_zopt_t *zo, int32_t n_thread)
{
	mp_zopt_t opt;
	mp_zgram_t *z;
	uint32_t i, blk_sz;
	char *p;

	if (zo) opt = *zo;
	else mp_zopt_init(&opt);
	blk_sz = opt.blk_sz < 64? 64U : (uint32_t)opt.blk_sz;
	if (blk_sz & (blk_sz - 1)) kom_roundup32(blk_sz);

	z = kom_calloc(mp_zgram_t, 1);
	z->n_str = d->n_str;
	z->n_lvl = d->n_lvl;
	z->l_labels = d->l_labels;
	z->at = d->at;
	z->labels = kom_calloc(char, z->l_labels > 0? z->l_labels : 1);
	if (d->l_labels > 0) memcpy(z->labels, d->labels, d->l_labels);
	z->head = kom_calloc(mp_strhead_t, z->n_str);
	for (i = 0, p = z->labels; i < z->n_str; ++i) {
		z->head[i].head = d->head[i].head;
		z->head[i].label = p;
		p += strlen(p) + 1;
	}
	for (i = 1; i < d->n_lvl; ++i) {
		uint8_t a_enc = i == 1? (d->lvl[1].a.b <= 8? MP_ZENC_RAW_U8 : MP_ZENC_A_VAR) : (i <= 3? MP_ZENC_A_VAR : MP_ZENC_A_4REG);
		zg_comp_arr(&d->lvl[i].off, MP_ZENC_OFF_DVAR, blk_sz, opt.zstd_lvl, n_thread, &z->lvl[i].off);
		zg_comp_arr(&d->lvl[i].a,   a_enc,            blk_sz, opt.zstd_lvl, n_thread, &z->lvl[i].a);
		if (i > 1)
			zg_comp_arr(&d->lvl[i].len, MP_ZENC_LEN_BSHUF, blk_sz, opt.zstd_lvl, n_thread, &z->lvl[i].len);
	}
	mp_zgram_index_label(z);
	return z;
}

static void zg_infer_len0(mp_lvlr_t *l)
{
	uint64_t i, max_len = 0, x0 = 0, n_phrase = l->off.sz > 0? l->off.sz - 1 : 0;
	for (i = 0; i < n_phrase; ++i) {
		uint64_t x = bpa_get(&l->off, i + 1);
		if (x - x0 > max_len) max_len = x - x0;
		x0 = x;
	}
	bpa_init(&l->len, mp_ceil_log2_u64(max_len + 1), n_phrase);
	if (l->len.b == 0) return;
	for (i = 0, x0 = 0; i < n_phrase; ++i) {
		uint64_t x = bpa_get(&l->off, i + 1);
		bpa_set0(&l->len, i, x - x0);
		x0 = x;
	}
}

mp_raw_t *mp_raw_from_zg(const mp_zgram_t *z, int32_t n_thread)
{
	mp_raw_t *d;
	uint32_t i;
	char *p;

	d = kom_calloc(mp_raw_t, 1);
	d->n_str = z->n_str;
	d->n_lvl = z->n_lvl;
	d->l_labels = z->l_labels;
	d->at = z->at;
	d->labels = kom_calloc(char, d->l_labels > 0? d->l_labels : 1);
	if (z->l_labels > 0) memcpy(d->labels, z->labels, z->l_labels);
	d->head = kom_calloc(mp_strhead_t, d->n_str);
	for (i = 0, p = d->labels; i < d->n_str; ++i) {
		d->head[i].head = z->head[i].head;
		d->head[i].label = p;
		p += strlen(p) + 1;
	}
	for (i = 1; i < z->n_lvl; ++i) {
		if (zg_decomp_arr(&z->lvl[i].off, n_thread, &d->lvl[i].off, z->lvl[i].a.n_elem) < 0 ||
		    zg_decomp_arr(&z->lvl[i].a,   n_thread, &d->lvl[i].a,   0) < 0) {
			mp_raw_destroy(d);
			return 0;
		}
		if (i == 1) zg_infer_len0(&d->lvl[1]);
		else if (zg_decomp_arr(&z->lvl[i].len, n_thread, &d->lvl[i].len, 0) < 0) {
			mp_raw_destroy(d);
			return 0;
		}
	}
	mp_raw_index_label(d);
	return d;
}

/*******************************
 * Lazy block cache & extract  *
 *******************************/

#define MP_ZBUF_MIN_MEM (1ULL << 30)  // 1 GB default floor
#define MP_ZBUF_MAX_MEM (16ULL << 30) // 16 GB default cap

typedef struct {
	uint32_t n_blk;
	void **blk;   // [n_blk] direct pointer to decoded block, or NULL
	uint8_t *ref; // [n_blk] clock reference bit
} mp_zbarr_t;

typedef struct {
	uint32_t bi;
	uint8_t lvl, kind;
	size_t cap;
	void *val;
} mp_zbent_t;

struct mp_zgram_buf_s {
	const mp_zgram_t *z;
	ZSTD_DCtx *dctx;
	size_t m_tmp;
	uint8_t *tmp;
	mp_zbarr_t arr[MP_LVL_MAX][3]; // [lvl][0=off, 1=a, 2=len]
	size_t cur_mem, max_mem;
	int near_cap;                  // 1 once cur_mem >= max_mem / 2
	int32_t hand, n_ent, m_ent;
	mp_zbent_t *ent;
};

static size_t zg_buf_default_mem(const mp_zgram_t *z)
{
	uint64_t comp_sz = 0;
	uint32_t l;
	if (z) {
		for (l = 1; l < z->n_lvl; ++l)
			comp_sz += z->lvl[l].off.data_sz + z->lvl[l].a.data_sz + z->lvl[l].len.data_sz;
	}
	if (comp_sz >= MP_ZBUF_MAX_MEM / 2) return (size_t)MP_ZBUF_MAX_MEM;
	if (comp_sz * 2 <= MP_ZBUF_MIN_MEM) return (size_t)MP_ZBUF_MIN_MEM;
	return (size_t)(comp_sz * 2);
}

mp_zgram_buf_t *mp_zgram_buf_init(const mp_zgram_t *z, size_t max_mem)
{
	mp_zgram_buf_t *buf = kom_calloc(mp_zgram_buf_t, 1);
	buf->z = z;
	buf->dctx = ZSTD_createDCtx();
	buf->max_mem = max_mem > 0? max_mem : zg_buf_default_mem(z);
	return buf;
}

void mp_zgram_buf_destroy(mp_zgram_buf_t *buf)
{
	int32_t i, l, k;
	if (buf == 0) return;
	for (i = 0; i < buf->n_ent; ++i)
		free(buf->ent[i].val);
	for (l = 0; l < MP_LVL_MAX; ++l) {
		for (k = 0; k < 3; ++k) {
			free(buf->arr[l][k].blk);
			free(buf->arr[l][k].ref);
		}
	}
	ZSTD_freeDCtx(buf->dctx);
	free(buf->tmp);
	free(buf->ent);
	free(buf);
}

static const void *zg_get_blk_miss(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t lvl, int32_t kind, uint32_t bi)
{
	const mp_zarr_t *za = kind == 0? &z->lvl[lvl].off : (kind == 1? &z->lvl[lvl].a : &z->lvl[lvl].len);
	mp_zbarr_t *ba = &buf->arr[lvl][kind];
	size_t need_val, need_tmp;
	void *val = 0;
	mp_zbent_t *e;

	assert(buf->z == z);
	if (bi >= za->n_blk) return 0;
	if (ba->blk == 0) {
		ba->n_blk = za->n_blk;
		ba->blk = kom_calloc(void*, za->n_blk);
		ba->ref = kom_calloc(uint8_t, za->n_blk);
	}
	need_tmp = zg_max_uncomp(za->enc, za->blk_sz);
	if (need_tmp > buf->m_tmp) {
		buf->m_tmp = need_tmp;
		buf->tmp = kom_realloc(uint8_t, buf->tmp, buf->m_tmp);
	}
	if (za->enc == MP_ZENC_RAW_U8) need_val = za->blk_sz;
	else if (za->enc == MP_ZENC_OFF_DVAR) need_val = ((size_t)za->blk_sz + 1) * sizeof(uint64_t);
	else if (za->enc == MP_ZENC_LEN_BSHUF) need_val = (size_t)za->blk_sz * sizeof(uint64_t);
	else need_val = (size_t)za->blk_sz * sizeof(uint32_t);

	while (buf->n_ent > 0 && buf->cur_mem + need_val > buf->max_mem) {
		mp_zbent_t *v;
		uint8_t *r;
		if (buf->hand >= buf->n_ent) buf->hand = 0;
		v = &buf->ent[buf->hand];
		r = &buf->arr[v->lvl][v->kind].ref[v->bi];
		if (*r) {
			*r = 0;
			if (++buf->hand >= buf->n_ent) buf->hand = 0;
			continue;
		}
		buf->arr[v->lvl][v->kind].blk[v->bi] = 0;
		buf->cur_mem -= v->cap;
		if (val == 0 && v->cap == need_val) val = v->val;
		else free(v->val);
		buf->ent[buf->hand] = buf->ent[--buf->n_ent];
		if (buf->hand >= buf->n_ent) buf->hand = 0;
	}

	if (val == 0) val = malloc(need_val);
	if (zg_decode_block(za, bi, buf->dctx, buf->tmp, buf->m_tmp, val) < 0) {
		free(val);
		return 0;
	}

	kom_grow(mp_zbent_t, buf->ent, buf->n_ent, buf->m_ent);
	e = &buf->ent[buf->n_ent++];
	e->bi = bi;
	e->lvl = (uint8_t)lvl;
	e->kind = (uint8_t)kind;
	e->cap = need_val;
	e->val = val;
	ba->blk[bi] = val;
	ba->ref[bi] = 1;
	buf->cur_mem += need_val;
	if (!buf->near_cap && buf->cur_mem >= (buf->max_mem >> 1)) buf->near_cap = 1;
	return val;
}

static inline const void *zg_get_blk(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t lvl, int32_t kind, uint32_t bi)
{
	const mp_zbarr_t *ba = &buf->arr[lvl][kind];
	if (ba->blk && bi < ba->n_blk && ba->blk[bi]) {
		if (buf->near_cap && !ba->ref[bi]) ba->ref[bi] = 1;
		return ba->blk[bi];
	}
	return zg_get_blk_miss(z, buf, lvl, kind, bi);
}

static inline int zg_get_off_pair(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t lvl, uint64_t id, int64_t *is, int64_t *ie)
{
	const mp_zarr_t *za = &z->lvl[lvl].off;
	uint32_t sh, bi, pos;
	const uint64_t *v;
	if (za->n_elem < 2 || id >= za->n_elem - 1 || za->n_blk == 0) return -1;
	sh = (uint32_t)zg_blk_shift(za->blk_sz);
	bi = (uint32_t)(id >> sh);
	pos = (uint32_t)(id & (za->blk_sz - 1));
	v = (const uint64_t*)zg_get_blk(z, buf, lvl, 0, bi);
	if (v == 0) return -1;
	*is = (int64_t)v[pos];
	*ie = (int64_t)v[pos + 1];
	if (*is < 0 || *ie < *is || (uint64_t)*ie > z->lvl[lvl].a.n_elem) return -1;
	return 0;
}

static inline int zg_get_a(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t lvl, int64_t idx, uint32_t *out)
{
	const mp_zarr_t *za = &z->lvl[lvl].a;
	uint32_t sh, bi, pos;
	const uint32_t *v;
	if (idx < 0 || (uint64_t)idx >= za->n_elem || za->n_blk == 0) return -1;
	sh = (uint32_t)zg_blk_shift(za->blk_sz);
	bi = (uint32_t)((uint64_t)idx >> sh);
	pos = (uint32_t)((uint64_t)idx & (za->blk_sz - 1));
	v = (const uint32_t*)zg_get_blk(z, buf, lvl, 1, bi);
	if (v == 0) return -1;
	*out = v[pos];
	return 0;
}

static inline int64_t zg_get_len(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t lvl, uint64_t id)
{
	if (lvl < 1 || (uint32_t)lvl >= z->n_lvl) return -1;
	if (lvl == 1) {
		int64_t is, ie;
		if (zg_get_off_pair(z, buf, 1, id, &is, &ie) < 0) return -1;
		return ie - is;
	} else {
		const mp_zarr_t *za = &z->lvl[lvl].len;
		uint32_t sh, bi, pos;
		const uint64_t *v;
		if (id >= za->n_elem || za->n_blk == 0) return -1;
		sh = (uint32_t)zg_blk_shift(za->blk_sz);
		bi = (uint32_t)(id >> sh);
		pos = (uint32_t)(id & (za->blk_sz - 1));
		v = (const uint64_t*)zg_get_blk(z, buf, lvl, 2, bi);
		if (v == 0 || v[pos] > (uint64_t)INT64_MAX) return -1;
		return (int64_t)v[pos];
	}
}

int64_t mp_zgram_len(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t str_idx)
{
	mp_zgram_buf_t *own = 0;
	int64_t len;
	if (str_idx < 0 || (uint32_t)str_idx >= z->n_str) return -1;
	if (buf == 0) buf = own = mp_zgram_buf_init(z, 0);
	assert(buf->z == z);
	len = zg_get_len(z, buf, (int32_t)(z->head[str_idx].head & 0xff), z->head[str_idx].head >> 9);
	if (own) mp_zgram_buf_destroy(own);
	return len;
}

static int mp_zgram_extract_nt_recur(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t l, mp_id_t id1, int64_t st, int64_t en, int rev, uint8_t *str)
{
	int64_t is, ie;
	if (st >= en) return 0;
	if (l < 1 || (uint32_t)l >= z->n_lvl) return -1;
	if (zg_get_off_pair(z, buf, l, id1, &is, &ie) < 0) return -1;
	if (l == 1) {
		const mp_zarr_t *za = &z->lvl[1].a;
		uint32_t sh, mask;
		int64_t rem = en - st, off = 0;
		if (za->n_blk == 0 || en > ie - is) return -1;
		sh = (uint32_t)zg_blk_shift(za->blk_sz);
		mask = za->blk_sz - 1;
		if (!rev) {
			int64_t pos = is + st;
			while (rem > 0) {
				uint32_t bi = (uint32_t)((uint64_t)pos >> sh);
				uint32_t bo = (uint32_t)((uint64_t)pos & mask);
				const uint8_t *blk = (const uint8_t*)zg_get_blk(z, buf, 1, 1, bi);
				int64_t take = (int64_t)za->blk_sz - bo;
				if (blk == 0) return -1;
				if (take > rem) take = rem;
				memcpy(&str[off], &blk[bo], (size_t)take);
				pos += take, off += take, rem -= take;
			}
		} else {
			int64_t pos = ie - st - 1;
			while (rem > 0) {
				uint32_t bi = (uint32_t)((uint64_t)pos >> sh);
				uint32_t bo = (uint32_t)((uint64_t)pos & mask);
				const uint8_t *blk = (const uint8_t*)zg_get_blk(z, buf, 1, 1, bi);
				int64_t j, take = (int64_t)bo + 1;
				if (blk == 0) return -1;
				if (take > rem) take = rem;
				for (j = 0; j < take; ++j)
					str[off + j] = mp_pn_comp0(blk[bo - j]);
				pos -= take, off += take, rem -= take;
			}
		}
	} else {
		int64_t st1 = !rev? is : ie - 1;
		int64_t en1 = !rev? ie : is - 1;
		int64_t step = !rev? 1 : -1, i, k, off = 0;
		for (i = st1, k = 0; i != en1; i += step) {
			uint32_t idr0;
			mp_id_t id0;
			int64_t len0;
			if (zg_get_a(z, buf, l, i, &idr0) < 0) return -1;
			id0 = idr0 >> 1;
			len0 = zg_get_len(z, buf, l - 1, id0);
			if (len0 <= 0 || len0 > INT64_MAX - k) return -1;
			if (k + len0 > st) {
				int64_t st2 = k > st? k : st;
				int64_t en2 = k + len0 < en? k + len0 : en;
				if (mp_zgram_extract_nt_recur(z, buf, l - 1, id0, st2 - k, en2 - k, (idr0 & 1) ^ !!rev, &str[off]) < 0)
					return -1;
				off += en2 - st2;
				if (k + len0 >= en) break;
			}
			k += len0;
		}
		if (off != en - st) return -1;
	}
	return 0;
}

int64_t mp_zgram_extract_nt(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t str_idx, int64_t st, int64_t en, int rev, uint8_t *str)
{
	mp_zgram_buf_t *own = 0;
	int64_t len, st1, en1, ret;
	uint64_t head;
	if (z->at != MP_AT_NT || z->n_lvl < 2 || z->lvl[1].a.enc != MP_ZENC_RAW_U8) return -1;
	if (str_idx < 0 || (uint32_t)str_idx >= z->n_str || st >= en) return -1;
	if (buf == 0) buf = own = mp_zgram_buf_init(z, 0);
	len = mp_zgram_len(z, buf, str_idx);
	if (len < 0) {
		if (own) mp_zgram_buf_destroy(own);
		return -1;
	}
	st = st > 0? st : 0;
	en = en < len? en : len;
	st1 = !rev? st : len - en;
	en1 = !rev? en : len - st;
	head = z->head[str_idx].head;
	if (mp_zgram_extract_nt_recur(z, buf, (int32_t)(head & 0xff), (mp_id_t)(head >> 9), st1, en1, (int)((head >> 8) & 1) ^ !!rev, str) < 0)
		ret = -1;
	else
		ret = en - st;
	if (own) mp_zgram_buf_destroy(own);
	return ret;
}
