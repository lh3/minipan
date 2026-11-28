#include <assert.h>
#include <stdlib.h>
#include "kommon.h"
#include "mppriv.h"
#include "xxh-lite.h"

void mp_gen_fp0(uint32_t sz, uint64_t *f)
{
	uint32_t k;
	for (k = 0; k < sz; ++k)
		f[k] = XXH3_64bits(&k, 4);
}

void mp_lvlb_init(int32_t n_lvl, mp_lvlb_t *lvl)
{
	int32_t i;
	memset(lvl, 0, sizeof(mp_lvlb_t) * n_lvl);
	for (i = 0; i < n_lvl; ++i)
		lvl[i].h1 = htb_init(2, 20);
}
