#ifndef MP_ZGRAM_H
#define MP_ZGRAM_H

#include <stddef.h>
#include "minipan.h"

typedef enum {
	MP_ZENC_RAW_U8    = 0, // lvl 1 a[]: 1 byte/base + zstd
	MP_ZENC_OFF_DVAR  = 1, // off[]: uint64_t base + LEB128 phrase symbol counts + zstd
	MP_ZENC_LEN_BSHUF = 2, // len[]: 1-byte nb + byte-transposed u32 + zstd
	MP_ZENC_A_VAR     = 3, // a[] (lvl 2-3): unsigned LEB128 + zstd
	MP_ZENC_A_4REG    = 4  // a[] (lvl 4+): 4-reg closest-ID zigzag + LEB128 + zstd
} mp_zenc_t;

typedef struct {
	uint64_t n_elem;   // logical element count (off[]: n_phrase + 1; a[]/len[]: exact count)
	uint32_t blk_sz;   // elements per block (power of 2, >= 64)
	uint32_t n_blk;    // number of compressed blocks
	uint8_t  enc;      // mp_zenc_t
	uint8_t  bit;      // original bpa_t bit width
	uint8_t  pad[6];
	uint64_t data_sz;  // total compressed bytes in data[]
	uint64_t *blk_off; // [n_blk + 1] byte offsets of compressed blocks in data[]
	uint8_t  *data;    // [data_sz] concatenated zstd-compressed blocks
} mp_zarr_t;

typedef struct {
	mp_zarr_t off;
	mp_zarr_t a;
	mp_zarr_t len; // empty (n_blk == 0) at level 1 since len[id] == off[id+1] - off[id]
} mp_lvlz_t;

typedef struct {
	uint32_t n_str, n_lvl;
	int64_t l_labels;
	mp_alphabet_t at;
	mp_strhead_t *head;
	mp_lvlz_t lvl[MP_LVL_MAX];
	char *labels; // concatenated string labels, separated by NULL
	void *h;      // hash table for string label query
} mp_zgram_t;

struct mp_zgram_buf_s;
typedef struct mp_zgram_buf_s mp_zgram_buf_t;

#ifdef __cplusplus
extern "C" {
#endif

mp_zgram_t *mp_zg_from_raw(const mp_raw_t *d, const mp_zopt_t *zo, int32_t n_thread);
mp_raw_t *mp_raw_from_zg(const mp_zgram_t *z, int32_t n_thread);
void mp_zgram_destroy(mp_zgram_t *z);

int32_t mp_zgram_write(const char *fn, const mp_zgram_t *z);
mp_zgram_t *mp_zgram_read(const char *fn);

mp_zgram_buf_t *mp_zgram_buf_init(const mp_zgram_t *z, size_t max_mem); // max_mem==0 for auto
void mp_zgram_buf_destroy(mp_zgram_buf_t *buf);

int32_t mp_zgram_label2idx(const mp_zgram_t *z, const char *label);
int64_t mp_zgram_len(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t str_idx);
int64_t mp_zgram_extract_nt(const mp_zgram_t *z, mp_zgram_buf_t *buf, int32_t str_idx, int64_t st, int64_t en, int rev, uint8_t *str);

#ifdef __cplusplus
}
#endif

#endif
