#include "mppriv.h"
#include "xxh-lite.h"

static inline uint64_t mp_pd_gap_hash0(uint8_t fa, uint8_t fb, const uint64_t *f)
{
	uint8_t ra = fa >= 1 && fa <= 4? 5 - fa : fa;
	uint8_t rb = fb >= 1 && fb <= 4? 5 - fb : fb;
	uint64_t x[2];
	if (fa < rb || (fa == rb && fb < ra))
		x[0] = f[fa], x[1] = f[fb];
	else
		x[0] = f[rb], x[1] = f[ra];
	return XXH3_64bits(x, 16);
}

void mp_pd_parse0(uint64_t len, const uint8_t *seq, const uint64_t *f)
{
	uint64_t i, i0 = 0, j;
	if (len >= 4) {
		uint64_t h[3];
		h[1] = mp_pd_gap_hash0(seq[0], seq[1], f);
		h[2] = mp_pd_gap_hash0(seq[1], seq[2], f);
		for (i = 3; i < len; ++i) {
			h[0] = h[1], h[1] = h[2];
			h[2] = mp_pd_gap_hash0(seq[i-1], seq[i], f); // TODO: we can skip homopolymer runs; probably negligible in practice
			if (h[1] < h[0] && h[1] < h[2]) { // cut at offset i
				uint64_t en = i - 1;
				int32_t rev = -1; // -1 for palindrome
				for (j = 0; j < (en - i0 + 1) >> 1; ++j) {
					uint8_t a = seq[i0 + j], b = seq[en - 1 - j];
					b = b >= 1 && b <= 4? 5 - b : b;
					if (a != b) { rev = a > b; break; }
				}
				// TODO: process the phrase [i0,en)
				i0 = en;
			}
		}
	} // if len<4, there is only one phrase [0,len)
	// TODO: process the last phrase [i0,len)
}

static inline uint64_t mp_pd_gap_hash1(uint32_t fa, uint32_t fb, const uint64_t *f)
{
	uint64_t x[2];
	if (f[fa] < f[fb^1] || (f[fa] == f[fb^1] && f[fb] < f[fa^1]))
		x[0] = f[fa], x[1] = f[fb];
	else
		x[0] = f[fb^1], x[1] = f[fa^1];
	return XXH3_64bits(x, 16);
}

void mp_pd_parse1(uint64_t len, const uint32_t *seq, const uint64_t *f)
{
	uint64_t i, i0 = 0, j;
	if (len >= 4) {
		uint64_t h[3];
		h[1] = mp_pd_gap_hash1(seq[0], seq[1], f);
		h[2] = mp_pd_gap_hash1(seq[1], seq[2], f);
		for (i = 3; i < len; ++i) {
			h[0] = h[1], h[1] = h[2];
			h[2] = mp_pd_gap_hash1(seq[i-1], seq[i], f); // TODO: we can skip homopolymer runs; probably negligible in practice
			if (h[1] < h[0] && h[1] < h[2]) { // cut at offset i
				uint64_t en = i - 1;
				int32_t rev = -1; // -1 for palindrome
				for (j = 0; j < (en - i0 + 1) >> 1; ++j) {
					uint64_t a = f[seq[i0 + j]], b = f[seq[en - 1 - j] ^ 1];
					if (a != b) { rev = a > b; break; }
				}
				// TODO: process the phrase [i0,en)
				i0 = en;
			}
		}
	} // if len<4, there is only one phrase [0,len)
	// TODO: process the last phrase [i0,len)
}
