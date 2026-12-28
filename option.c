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

void mp_mopt_init(mp_mopt_t *mo)
{
	memset(mo, 0, sizeof(*mo));
	mo->bw = 1000, mo->bw_mid = 100;
	mo->max_gap = 1000, mo->max_gap_mid = 100;
	mo->min_chn_sc = 100;
	mo->max_chn_skip = 25;
	mo->max_chn_iter = 1000;
	mo->chn_gap_scale = 0.8f;
	mo->mask_level = 0.33f;
	mo->pri_ratio = 0.25f;
	mo->best_n = 100, mo->best_n_mid = 200;
	mo->max_deg = 500;
	mo->max_deg_prod = 1000;
	mo->min_up_deg = 1;
}
