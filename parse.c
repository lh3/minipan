#include "mppriv.h"
#include "xxh-lite.h"

void mp_pb_gen_fp0(uint32_t sz, uint64_t *f)
{
	uint32_t k;
	for (k = 0; k < sz; ++k)
		f[k] = XXH3_64bits(&k, 4);
}
