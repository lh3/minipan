#include <assert.h>
#include <stdlib.h>
#include "kommon.h"
#include "mppriv.h"
#include "xxh-lite.h"

void mp_gen_fp0(uint32_t sz, mp_fp_t *f)
{
	uint32_t k;
	for (k = 0; k < sz; ++k)
		f[k] = (mp_fp_t)XXH3_64bits(&k, 4);
}
