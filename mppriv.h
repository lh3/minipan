#ifndef MPPRIV_H
#define MPPRIV_H

#include "minipan.h"
#include "zgram.h"
#include "bytesmap.h"
#include "bpa.h"

#define MP_DEFAULT_THREAD 4

typedef struct { uint64_t x, y; } mp128_t;

/************************
 * Grammar construction *
 ************************/

typedef struct { // buffer used for grammar building
	int64_t m_buf;
	mp_fp_t *buf; // buffer for revcomp and fingerprints
	int64_t l_str, m_str;
	mp_id_t *str; // level string
	int32_t bit_bucket, bit_chunk; // for bytesmap
} mp_pn_buf_t;

typedef struct { // a phrase to find or insert with mp_put_batch()
	uint64_t hash;
	const uint8_t *p; // canonical phrase
	const uint8_t *cand; // candidate blob in a hash table; working space of mp_put_batch()
	uint32_t len; // in bytes
	int32_t absent; // 1 if the phrase is new and has been inserted
	mp_id_t id;
} mp_put_t;

typedef struct {
	const htb_map_t *h0;
	htb_map_t *h1;
	const mp_fp_t *f0;
	uint64_t m_f1;
	mp_fp_t *f1;
} mp_lvlb_t;

struct mp_build_s {
	uint32_t n_str, m_str, n_lvl;
	mp_alphabet_t at;
	mp_strhead_t *head;
	mp_lvlb_t lvl[MP_LVL_MAX];
	htb_chunk_t *labels;
};

/***************
 * Raw grammar *
 ***************/

typedef struct {
	int32_t n_set, n_str;
	int32_t *sid; // of length n_str
	int32_t *off; // of length n_set + 1;
	int32_t *a; // of length n_str; [off[i], off[i+1]) gives str_id in set i
	char **name; // set name
	void *h; // name => set_id
} mp_set_t;

typedef struct {
	bpa_t off;
	bpa_t a;
	bpa_t len;
} mp_lvlr_t;

struct mp_raw_s {
	uint32_t n_str, n_lvl;
	int64_t l_labels;
	mp_alphabet_t at;
	mp_strhead_t *head;
	mp_lvlr_t lvl[MP_LVL_MAX];
	char *labels; // concatenated string labels, separated by NULL
	void *h; // hash table for string label query
};

typedef struct {
	uint64_t head;
	uint32_t len, cnt;
	char *str; // *not* NULL-terminated
} mp_phrase_t;

typedef struct {
	uint64_t n, m;
	mp_phrase_t *a;
	htb_chunk_t *buf;
} mp_phrase_set_t;

/*****************
 * Mapping index *
 *****************/

struct mp_upidx_s {
	int32_t id_shift, n_lvl, n_str;
	int32_t min_len, max_len;
	uint64_t lvl_off[MP_LVL_MAX];
	uint64_t n_up, *up;
	bpa_t off;
	uint64_t n_seed;
	mp128_t *seed;
	uint32_t *seed_len; // not always available
	int64_t l_labels, *str_len;
	char *labels, **str_label;
	void *h;
};

struct mp_midx_s {
	int32_t seed_pre;
	mp_upidx_t *g;
	uint64_t *seed_idx;
};

/************
 * Chaining *
 ************/

typedef struct {
	uint64_t root; // packed edge (id<<id_shift | off5<<1 | rev) to unique root, or 0 if branching
	uint64_t p1;   // packed direct parent edge if out-degree == 1, or 0
	int32_t lvl, p1_lvl;
} mp_qlift_t;

typedef struct {
	uint64_t key; // qid<<33 | tid<<1 | rev
	int64_t ts, te;
	int64_t qs, qe;
	int32_t score;
	uint32_t cnt;
	int32_t id, parent;
	int32_t subsc, n_sub;
} mp_hit_t;

/*********************
 * Private functions *
 *********************/

#ifdef __cplusplus
extern "C" {
#endif

// in parse.c
void mp_gen_fp0(uint32_t sz, mp_fp_t *f);
int32_t mp_put_batch(mp_lvlb_t *l, int32_t n, mp_put_t *a);

// in parse-nt.c
int32_t mp_pn_strand0(uint64_t len, const uint8_t *str);
uint64_t mp_pn_parse(int32_t n_lvl, mp_lvlb_t *lvl, uint64_t len, const uint8_t *str, int32_t bit_bucket, int32_t bit_chunk);
void mp_pn_phrase0(mp_pn_buf_t *pd, const uint8_t *str, uint64_t st, uint64_t en, const mp_fp_t *f0, mp_lvlb_t *l1);
void mp_pn_phrase1(mp_pn_buf_t *pd, const mp_lvlb_t *l0, uint64_t st, uint64_t en, mp_lvlb_t *l1);

// in rawgram.c
mp_raw_t *mp_raw_from_build(mp_build_t *b, int32_t norm); // b is destroy after the call
void mp_raw_infer_len(mp_raw_t *d); // assuming lvl[].off and lvl[].a are set
int32_t mp_raw_index_label(mp_raw_t *d);
void mp_raw_destroy(mp_raw_t *d);
void mp_raw_reorder_label(mp_raw_t *d, char **label);
void mp_raw_extract_nt_core(const mp_raw_t *d, int32_t l, mp_id_t id1, int64_t st, int64_t en, int rev, uint8_t *str);

void *mp_strmap_init(void);
void mp_strmap_destroy(void *h);
uint32_t mp_strmap_size(void *h);
int64_t mp_strmap_get(void *h_, const char *s);
void mp_strmap_put(void *h, const char *s, int64_t v, int *absent);

// in build.c
mp_build_t *mp_build_init(mp_alphabet_t at);
void mp_build_destroy(mp_build_t *b);
void mp_build_add_label(mp_build_t *b, const char *label, uint64_t head);
int32_t mp_build_reorder_label(mp_build_t *b, int32_t n_label, char **label);

// in merge.c
mp_build_t *mp_build_from_raw(const mp_raw_t *d);
void mp_build_mergeb_batch(mp_build_t *b_dst, mp_build_t *b_src, const uint64_t *n0);

// in zgram.c
int32_t mp_zgram_index_label(mp_zgram_t *z);

// in misc.c
int32_t mp_raw_parse_reg(const mp_raw_t *d, const char *s, int64_t *st, int64_t *en, int *rev);
int32_t mp_zgram_parse_reg(const mp_zgram_t *z, mp_zgram_buf_t *buf, const char *s, int64_t *st, int64_t *en, int *rev);

mp_set_t *mp_set_init(int32_t n_str, const mp_strhead_t *head);
void mp_set_destroy(mp_set_t *s);

char **mp_label_split(int32_t n_str, char *labels);

// in count.c
bpa_t *mp_count(const mp_raw_t *r, int32_t bit, const mp_set_t *s, int32_t sid);
bpa_t *mp_count_uniq(const mp_raw_t *r, const mp_set_t *s, int32_t n_thread);
mp_phrase_set_t *mp_uniq_seq(const mp_raw_t *r, const mp_set_t *s, int32_t n_thread, int32_t min_cnt, int32_t min_len, int32_t max_len);

// in upidx.c
mp_upidx_t *mp_up_index(mp_raw_t *r, int32_t min_len, int32_t max_len, int32_t min_deg, int32_t keep_len, int32_t free_raw);
mp_upidx_t *mp_up_index_strings(int32_t n_str, uint64_t *len, const char **str0, int32_t min_len, int32_t max_len, int32_t min_deg);
void mp_up_destroy(mp_upidx_t *g);

// in lchain.c
void mp_lchain_dp(int max_gap, int bw, int max_skip, int max_iter, int min_sc, float chn_pen_gap, int64_t n, mp_hit_t *a, int *n_u_, uint64_t **_u);
int32_t mp_lchain_check(int max_gap, int bw, float chn_pen_gap, int64_t n, const mp_hit_t *a);

// in mapalgo.c
mp_qlift_t *mp_map_build_qlift(const mp_upidx_t *q);
mp_hit_t *mp_map_grammar_chain(const mp_mopt_t *opt, const mp_midx_t *t, const mp_upidx_t *q, int32_t *n_hit);

/**************************
 * Shared small functions *
 **************************/

static inline uint8_t mp_pn_comp0(uint8_t a)
{
	return a < 4? 3 - a : a;
}

static inline int mp_ceil_log2_u64(uint64_t n)
{
	return n <= 1? 0 : 64 - __builtin_clzll(n - 1);
}

static inline uint64_t mp_raw_len(const mp_raw_t *d, int32_t l, uint64_t id)
{
	return l > 1? bpa_get(&d->lvl[l].len, id) : bpa_get(&d->lvl[1].off, id + 1) - bpa_get(&d->lvl[1].off, id);
}

static inline uint64_t mp_pack_edge(int32_t id_shift, uint64_t id, uint64_t off5, int32_t rev)
{
	return (uint64_t)id << id_shift | off5 << 1 | rev;
}

static inline uint64_t mp_hash64(uint64_t x)
{
	x ^= x >> 30;
	x *= 0xbf58476d1ce4e5b9ULL;
	x ^= x >> 27;
	x *= 0x94d049bb133111ebULL;
	x ^= x >> 31;
	return x;
}

// Fast log2 approximation (from minimap2)
static inline float mp_log2(float x) // NB: this doesn't work when x<2
{
	union { float f; uint32_t i; } z = { x };
	float log_2 = ((z.i >> 23) & 255) - 128;
	z.i &= ~(255 << 23);
	z.i += 127 << 23;
	log_2 += (-0.34484843f * z.f + 2.02466578f) * z.f - 0.67487759f;
	return log_2;
}

#define MP_H1_PREFETCH_MIN 4096 // a smaller mp_lvlb_t::h1 is not prefetched

// Fill an entry for mp_put_batch() and prefetch the bucket that will be looked at first
static inline void mp_put_prep(const mp_lvlb_t *l, mp_put_t *q, uint32_t len, const void *p, uint64_t hash)
{
	q->hash = hash, q->p = (const uint8_t*)p, q->len = len;
	q->id = (mp_id_t)-1, q->absent = 0;
	if (l->h0) htb_prefetch_bucket(l->h0, hash);
	else if (l->h1->count >= MP_H1_PREFETCH_MIN) htb_prefetch_bucket(l->h1, hash);
}

#ifdef __cplusplus
}
#endif

#endif
