#ifndef MINIPAN_H
#define MINIPAN_H

#include <stdint.h>

#define MP_VERSION "0.0"

typedef enum { MP_AT_32=0, MP_AT_NT, MP_AT_AA, MP_AT_ASCII, MP_AT_BYTE } mp_alphabet_t;

typedef uint32_t mp_id_t;
typedef uint64_t mp_fp_t;

struct mp_build_s;
typedef struct mp_build_s mp_build_t;

struct mp_dyn_s;
typedef struct mp_dyn_s mp_dyn_t;

typedef struct {
	mp_alphabet_t at;
	int32_t n_thread;
	int64_t batch_size, batch_size0;
} mp_bopt_t;

#ifdef __cplusplus
extern "C" {
#endif

// in option.c
void mp_bopt_init(mp_bopt_t *bo);

// in dynamic.c
int32_t mp_dyn_label2idx(const mp_dyn_t *d, const char *label);
int64_t mp_dyn_len(const mp_dyn_t *d, int32_t str_idx);
int64_t mp_dyn_extract_nt(const mp_dyn_t *d, int32_t str_idx, int64_t st, int64_t en, int rev, uint8_t *str); // str[] enough to hold en-st

// in format.c
int32_t mp_dyn_write(const char *fn, const mp_dyn_t *d);
mp_dyn_t *mp_dyn_read(const char *fn);

// in merge.c
void mp_build_merge(mp_build_t *b, const mp_dyn_t *d);

// in norm.c
void mp_norm(mp_dyn_t *d);

#ifdef __cplusplus
}
#endif

#endif
