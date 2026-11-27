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
		lvl[i].h1 = htb_init(8, 20);
}

static int mp_ceil_log2_u64(uint64_t n)
{
	return n <= 1? 0 : 64 - __builtin_clzll(n - 1);
}

void mp_dyn_b2d1(mp_lvlb_t *b, mp_lvld_t *d, int is0, uint64_t n_id)
{
	uint64_t i, off;
	htb_uint8_p *a;
	bpa_init(&d->a, mp_ceil_log2_u64(n_id), b->h0->len);
	bpa_init(&d->off, mp_ceil_log2_u64(b->h0->len), b->h0->count + 1);
	a = kom_calloc(htb_uint8_p, b->h0->count);
	htb_get_array(b->h0, a);
	for (i = 0, off = 0; i < b->h0->count; ++i) {
		uint32_t j, len;
		bpa_set0(&d->off, i, off);
		memcpy(&len, a[i], 4);
		if (is0) {
			const uint8_t *p = a[i] + 4;
			for (j = 0; j < len; ++j)
				bpa_set0(&d->a, off++, p[j]);
		} else {
			const uint32_t *p = (const uint32_t*)a[i] + 1;
			for (j = 0; j < len; ++j)
				bpa_set0(&d->a, off++, p[j]);
		}
	}
	bpa_set0(&d->off, i, off);
}

void mp_dyn_b2d(int32_t n_lvl, mp_lvlb_t *b, mp_dyn_t *d)
{
}
