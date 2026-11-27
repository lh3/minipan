#ifndef MPPRIV_H
#define MPPRIV_H

#include "minipan.h"
#include "bytesmap.h"
#include "bpa.h"

#define MP_LVL_MAX 64

typedef uint32_t mp_id_t;

typedef struct {
	int64_t m_buf;
	uint64_t *buf; // buffer for revcomp
	int64_t l_str, m_str;
	mp_id_t *str; // level string
} mp_pd_buf_t;

typedef struct {
	const htb_map_t *h0;
	htb_map_t *h1;
	const uint64_t *f0;
	uint64_t m_f1;
	uint64_t *f1;
} mp_lvlb_t;

typedef struct {
	bpa_t off;
	bpa_t a;
} mp_lvld_t;

typedef struct {
	char *label;
	uint64_t head;
} mp_strhead_t;

typedef struct {
	int32_t n_str, n_lvl;
	mp_alphabet_t at;
	mp_strhead_t *head;
	mp_lvld_t lvl[MP_LVL_MAX];
	char *labels;
} mp_dyn_t;

// in parse.c
void mp_gen_fp0(uint32_t sz, uint64_t *f);
void mp_lvlb_init(int32_t n_lvl, mp_lvlb_t *lvl);
mp_dyn_t *mp_dyn_b2d(mp_alphabet_t at, int32_t n_lvl, mp_lvlb_t *lvl, int32_t n_head, const mp_strhead_t *head);

// in parse-dna.c
uint64_t mp_pd_parse(int32_t n_lvl, mp_lvlb_t *lvl, uint64_t len, const uint8_t *str);

#endif
