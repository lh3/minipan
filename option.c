#include <string.h>
#include "mppriv.h"

void mp_bopt_init(mp_bopt_t *bo)
{
	memset(bo, 0, sizeof(*bo));
	bo->n_thread = 1;
	bo->at = MP_AT_NT;
	bo->batch_size = 7000000000ULL;
}

void mp_zopt_init(mp_zopt_t *zo)
{
	memset(zo, 0, sizeof(*zo));
	zo->zstd_lvl = 3;
	zo->blk_sz = 16384;
}
