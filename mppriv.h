#ifndef MPPRIV_H
#define MPPRIV_H

#include "minipan.h"
#include "bytesmap.h"

#define MP_MAX_LEVEL 64

typedef struct {
	const htb_map_t *h0;
	htb_map_t *h1;
	const uint64_t *f0;
	uint64_t m_f1;
	uint64_t *f1;
	int64_t l_str, m_str;
	uint32_t *str;
} mp_lvl_t;

// in parse.c
void mp_gen_fp0(uint32_t sz, uint64_t *f);
void mp_level_init(int32_t n_lvl, mp_lvl_t *lvl);

// in parse-dna.c
uint64_t mp_pd_parse(int32_t n_lvl, mp_lvl_t *lvl, uint64_t len, const uint8_t *str);

#endif
