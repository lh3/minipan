#ifndef MINIPAN_H
#define MINIPAN_H

#include <stdint.h>

#define MP_VERSION "0.1-r142-dirty"

/***************
 * Definitions *
 ***************/

#define MP_LVL_MAX 64

typedef enum { MP_AT_32=0, MP_AT_NT, MP_AT_AA, MP_AT_ASCII, MP_AT_BYTE } mp_alphabet_t;
typedef enum { MP_FMT_MPR=1, MP_FMT_MPZ } mp_fmt_t;

typedef uint32_t mp_id_t;
typedef uint32_t mp_fp_t;

typedef struct {
	char *label;
	uint64_t head;
} mp_strhead_t;

struct mp_build_s;
typedef struct mp_build_s mp_build_t;

struct mp_raw_s;
typedef struct mp_raw_s mp_raw_t;

struct mp_upidx_s;
typedef struct mp_upidx_s mp_upidx_t;

struct mp_midx_s;
typedef struct mp_midx_s mp_midx_t;

typedef struct { // option for grammar construction
	mp_alphabet_t at;
	mp_fmt_t fmt;
	int32_t n_thread;
	int64_t batch_size;
	int32_t bit_bucket, bit_chunk; // to control the size of bytesmap
} mp_bopt_t;

typedef struct { // option for generating compressed grammar
	int32_t zstd_lvl;
	int32_t blk_sz;
} mp_zopt_t;

typedef struct {
	int32_t bw, bw_mid;
	int32_t max_gap, max_gap_mid;
	int32_t min_chn_sc;
	int32_t max_chn_skip, max_chn_iter;
	float chn_gap_scale;
	float mask_level;
	float pri_ratio;
	int32_t best_n, best_n_mid;
	int32_t max_deg, max_deg_prod;
	int32_t min_up_deg;
} mp_mopt_t;

typedef struct {
	uint64_t key; // qid<<33 | tid<<1 | rev
	int64_t ts, te;
	int64_t qs, qe;
	int32_t score;
	uint32_t cnt;
	int32_t id, parent;
	int32_t subsc, n_sub;
} mp_hit_t;

/***************
 * Public APIs *
 ***************/

#ifdef __cplusplus
extern "C" {
#endif

// in option.c
void mp_bopt_init(mp_bopt_t *bo);
void mp_zopt_init(mp_zopt_t *zo);
void mp_mopt_init(mp_mopt_t *mo);

// in rawgram.c
int32_t mp_raw_label2idx(const mp_raw_t *d, const char *label);
int64_t mp_raw_strlen(const mp_raw_t *d, int32_t str_idx);
int64_t mp_raw_extract_nt(const mp_raw_t *d, int32_t str_idx, int64_t st, int64_t en, int rev, uint8_t *str); // str[] enough to hold en-st

// in format.c
int32_t mp_raw_write(const char *fn, const mp_raw_t *d);
mp_raw_t *mp_raw_read(const char *fn);
void *mp_read_core(const char *fn, mp_fmt_t *fmt);
mp_raw_t *mp_read(const char *fn, int32_t n_thread);
int32_t mp_up_write(const char *fn, const mp_upidx_t *g);
mp_upidx_t *mp_up_read(const char *fn);

// in merge.c
void mp_build_merge(mp_build_t *b, const mp_raw_t *d);

// in norm.c
void mp_norm(mp_raw_t *d);

// in mapalgo.c
mp_midx_t *mp_map_index_load(const char *fn, int32_t seed_pre);
void mp_map_index_destroy(mp_midx_t *g);
mp_hit_t *mp_map_grammar_chain(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q, int32_t *n_hit);

#ifdef __cplusplus
}
#endif

#endif
