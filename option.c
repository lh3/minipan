#include <string.h>
#include "mppriv.h"

void mp_bopt_init(mp_bopt_t *bo)
{
	memset(bo, 0, sizeof(*bo));
	bo->n_thread = MP_DEFAULT_THREAD;
	bo->at = MP_AT_NT;
	bo->fmt = MP_FMT_MPZ;
	bo->batch_size = 4000000000ULL;
	bo->bit_bucket = 2, bo->bit_chunk = 20;
}

void mp_zopt_init(mp_zopt_t *zo)
{
	memset(zo, 0, sizeof(*zo));
	zo->zstd_lvl = 3;
	zo->blk_sz = 16384;
}

void mp_iopt_init(mp_iopt_t *io)
{
	memset(io, 0, sizeof(*io));
	io->min_len = 31;
	io->max_len = 1024;
}
