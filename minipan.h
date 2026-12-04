#ifndef MINIPAN_H
#define MINIPAN_H

#include <stdint.h>

#define MP_VERSION "0.0"

typedef enum { MP_AT_32=0, MP_AT_NT, MP_AT_AA, MP_AT_ASCII, MP_AT_BYTE } mp_alphabet_t;

typedef uint32_t mp_id_t;
typedef uint64_t mp_fp_t;

struct mp_build_s;
typedef struct mp_build_s mp_build_t;

struct mp_raw_s;
typedef struct mp_raw_s mp_raw_t;

typedef struct {
	mp_alphabet_t at;
	int32_t n_thread;
	int64_t batch_size;
} mp_bopt_t;

#ifdef __cplusplus
extern "C" {
#endif

// in option.c
void mp_bopt_init(mp_bopt_t *bo);

// in dynamic.c
int32_t mp_raw_label2idx(const mp_raw_t *d, const char *label);
int64_t mp_raw_len(const mp_raw_t *d, int32_t str_idx);
int64_t mp_raw_extract_nt(const mp_raw_t *d, int32_t str_idx, int64_t st, int64_t en, int rev, uint8_t *str); // str[] enough to hold en-st

// in format.c
int32_t mp_raw_write(const char *fn, const mp_raw_t *d);
mp_raw_t *mp_raw_read(const char *fn);

// in merge.c
void mp_build_merge(mp_build_t *b, const mp_raw_t *d);

// in norm.c
void mp_norm(mp_raw_t *d);

#ifdef __cplusplus
}
#endif

#endif
