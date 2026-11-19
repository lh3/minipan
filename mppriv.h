#ifndef MPPRIV_H
#define MPPRIV_H

#include "minipan.h"
#include "bytesmap.h"

#define MP_MAX_LEVEL 64

typedef struct {
	const htb_t *h0;
	htb_t *h1;
	const uint64_t *f0;
	uint64_t m_f1;
	uint64_t *f1;
	int64_t l_str, m_str;
	uint32_t *str;
} mp_lvl_t;

// in parse.c
void mp_pb_gen_fp0(uint32_t sz, uint64_t *f);

#endif
