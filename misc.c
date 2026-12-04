#include <stdlib.h>
#include "mppriv.h"
#include "kommon.h"

int32_t mp_raw_parse_reg(const mp_raw_t *d, const char *s, int64_t *st, int64_t *en, int *rev)
{
	int32_t str_idx, i, k, n_hyphen = 0, i_hyphen = -1;
	int64_t len, tmp;
	char buf[44], *buf0, *p;

	// check if s[] is already a label
	str_idx = mp_raw_label2idx(d, s);
	if (str_idx >= 0) {
		*st = 0, *en = mp_raw_len(d, str_idx), *rev = 0;
		return str_idx;
	}

	// parse one or two position(s)
	len = strlen(s);
	for (i = len - 1, k = 0; i >= 0 && k < 44; --i) {
		if (s[i] == ',') continue;
		if (s[i] >= '0' && s[i] <= '9')
			buf[k++] = s[i];
		else if (s[i] == '-')
			buf[k++] = 0, i_hyphen = i, ++n_hyphen;
		else break;
	}
	if (k >= 44 || i <= 0 || n_hyphen >= 2 || s[i] != ':') return -1;
	buf[k] = 0;
	kom_reverse(char, k, buf);
	*st = strtol(buf, &p, 10); // *st is 1-based
	if (*st <= 0) return -1;
	*en = n_hyphen == 1 && i_hyphen != len - 1? strtol(p + 1, &p, 10) : -1;

	// check if label is present
	buf0 = kom_calloc(char, i + 1);
	strncpy(buf0, s, i);
	buf0[i] = 0;
	str_idx = mp_raw_label2idx(d, buf0);
	free(buf0);
	if (str_idx < 0) return -1;

	// adjust *st and *en; set *rev
	len = mp_raw_len(d, str_idx);
	if (*st > len) *st = len;
	if (*en < 0 || *en > len) *en = len;
	if (*st <= *en) *rev = 0;
	else *rev = 1, tmp = *st, *st = *en, *en = tmp;
	--*st; // convert to 0-based
	return str_idx;
}
