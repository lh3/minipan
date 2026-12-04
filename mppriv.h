#ifndef MPPRIV_H
#define MPPRIV_H

#include "minipan.h"
#include "bytesmap.h"
#include "bpa.h"

#define MP_LVL_MAX 64

typedef struct {
	int64_t m_buf;
	uint64_t *buf; // buffer for revcomp
	int64_t l_str, m_str;
	mp_id_t *str; // level string
} mp_pd_buf_t;

typedef struct {
	const htb_map_t *h0;
	htb_map_t *h1;
	const mp_fp_t *f0;
	uint64_t m_f1;
	mp_fp_t *f1;
} mp_lvlb_t;

typedef struct {
	bpa_t off;
	bpa_t a;
	bpa_t len;
} mp_lvld_t;

typedef struct {
	char *label;
	uint64_t head;
} mp_strhead_t;

typedef struct {
	int32_t nh_acc[MP_LVL_MAX+1], *hi;
	uint64_t *new_head;
} mp_strhead_rev_t;

struct mp_dyn_s {
	int32_t n_str, n_lvl;
	int64_t l_labels;
	mp_alphabet_t at;
	mp_strhead_t *head;
	mp_lvld_t lvl[MP_LVL_MAX];
	char *labels; // concatenated string labels, separated by NULL
	void *h; // hash table for string label query
};

struct mp_build_s {
	int32_t n_str, m_str, n_lvl;
	mp_alphabet_t at;
	mp_strhead_t *head;
	mp_lvlb_t lvl[MP_LVL_MAX];
	htb_chunk_t *labels;
};

// in parse.c
void mp_gen_fp0(uint32_t sz, mp_fp_t *f);

// in parse-dna.c
uint64_t mp_pd_parse(int32_t n_lvl, mp_lvlb_t *lvl, uint64_t len, const uint8_t *str);
void mp_pd_phrase0(mp_pd_buf_t *pd, const uint8_t *str, uint64_t st, uint64_t en, const uint64_t *f0, mp_lvlb_t *l1);
void mp_pd_phrase1(mp_pd_buf_t *pd, const mp_lvlb_t *l0, uint64_t st, uint64_t en, mp_lvlb_t *l1);

// in dynamic.c
mp_build_t *mp_build_init(mp_alphabet_t at);
void mp_build_destroy(mp_build_t *b);
void mp_build_add_label(mp_build_t *b, const char *label, uint64_t head);
mp_dyn_t *mp_dyn_from_build(mp_build_t *b); // b is destroy after the call
void mp_dyn_infer_len(mp_dyn_t *d); // assuming lvl[].off and lvl[].a are set
int32_t mp_dyn_index_label(mp_dyn_t *d);
void mp_dyn_destroy(mp_dyn_t *d);
void mp_dyn_reorder_label(mp_dyn_t *d, char **label);

void *mp_strmap_init(void);
void mp_strmap_destroy(void *h);
uint32_t mp_strmap_size(void *h);
int64_t mp_strmap_get(void *h_, const char *s);
void mp_strmap_put(void *h, const char *s, int64_t v, int *absent);

// in merge.c
mp_build_t *mp_build_from_dyn(const mp_dyn_t *d);
void mp_build_mergeb(mp_build_t *b_dst, mp_build_t *b_src, const uint64_t *n0); // n0[i]: #phrases at level i of b_dst when b_src was parsed

// in misc.c
int32_t mp_dyn_parse_reg(const mp_dyn_t *d, const char *s, int64_t *st, int64_t *en, int *rev);

// auxiliary small functions

static inline uint8_t mp_pd_comp0(uint8_t a)
{
	return a < 4? 3 - a : a;
}

static inline int mp_ceil_log2_u64(uint64_t n)
{
	return n <= 1? 0 : 64 - __builtin_clzll(n - 1);
}

#endif
