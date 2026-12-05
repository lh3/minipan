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

// Find n phrases in l->h0 (the frozen table; may be NULL) and then in l->h1; insert a phrase into l->h1 if it is in
// neither. Entries are set with mp_put_prep(). Phrases are inserted in the input order, so the IDs are the same as
// when they are processed one by one. Return the number of new phrases.
int32_t mp_put_batch(mp_lvlb_t *l, int32_t n, mp_put_t *a)
{
	int32_t j, n_miss = 0, n_ins = 0;
	const htb_map_t *h0 = l->h0;
	htb_map_t *h1 = l->h1;
	mp_id_t n10 = h0? h0->count : 0;
	int pref_h1 = (h1->count >= MP_H1_PREFETCH_MIN);

	if (h0) {
		for (j = 0; j < n; ++j) {
			a[j].cand = htb_prefetch_blob_ptr(h0, a[j].hash);
			if (a[j].cand == 0 && pref_h1)
				htb_prefetch_bucket(h1, a[j].hash);
		}
		for (j = 0; j < n; ++j) {
			mp_put_t *q = &a[j];
			if (q->cand == 0) {
				++n_miss;
			} else if (htb_blob_eq(q->cand, q->len, q->p)) {
				q->id = htb_blob_id(q->cand);
			} else { // rare 32-bit hash collision
				q->id = htb_get(h0, q->len, q->p, q->hash);
				if (q->id == (mp_id_t)-1) {
					++n_miss;
					if (pref_h1) htb_prefetch_bucket(h1, q->hash);
				}
			}
		}
	} else n_miss = n;
	if (n_miss == 0) return 0;
	if (pref_h1)
		for (j = 0; j < n; ++j)
			if (a[j].id == (mp_id_t)-1)
				a[j].cand = htb_prefetch_blob_ptr(h1, a[j].hash);
	for (j = 0; j < n; ++j) { // insert in the input order
		mp_put_t *q = &a[j];
		if (q->id != (mp_id_t)-1) continue;
		if (pref_h1 && q->cand && htb_blob_eq(q->cand, q->len, q->p)) { // without pref_h1, q->cand is not about h1
			q->id = htb_blob_id(q->cand) + n10;
		} else {
			q->id = htb_put(h1, q->len, q->p, q->hash, &q->absent) + n10;
			assert(q->absent >= 0); // may happen when there is not enough memory
			n_ins += q->absent;
		}
	}
	return n_ins;
}
