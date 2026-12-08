#include <stdlib.h>
#include <string.h>
#include "mppriv.h"
#include "kommon.h"

static int32_t parse_reg_coords(const char *s, int64_t *st, int64_t *en)
{
	int32_t i, k, n_hyphen = 0, i_hyphen = -1;
	int64_t len;
	char buf[44], *p;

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
	return i;
}

static void clamp_reg(int64_t len, int64_t *st, int64_t *en, int *rev)
{
	int64_t tmp;
	if (*st > len) *st = len;
	if (*en < 0 || *en > len) *en = len;
	if (*st <= *en) *rev = 0;
	else *rev = 1, tmp = *st, *st = *en, *en = tmp;
	--*st; // convert to 0-based
}

int32_t mp_raw_parse_reg(const mp_raw_t *d, const char *s, int64_t *st, int64_t *en, int *rev)
{
	int32_t str_idx, l_lbl;
	char *buf0;

	str_idx = mp_raw_label2idx(d, s);
	if (str_idx >= 0) {
		*st = 0, *en = mp_raw_len(d, str_idx), *rev = 0;
		return str_idx;
	}
	l_lbl = parse_reg_coords(s, st, en);
	if (l_lbl < 0) return -1;
	buf0 = kom_calloc(char, l_lbl + 1);
	memcpy(buf0, s, l_lbl);
	buf0[l_lbl] = 0;
	str_idx = mp_raw_label2idx(d, buf0);
	free(buf0);
	if (str_idx < 0) return -1;
	clamp_reg(mp_raw_len(d, str_idx), st, en, rev);
	return str_idx;
}

int32_t mp_zgram_parse_reg(const mp_zgram_t *z, mp_zgram_buf_t *buf, const char *s, int64_t *st, int64_t *en, int *rev)
{
	int32_t str_idx, l_lbl;
	int64_t len;
	char *buf0;

	str_idx = mp_zgram_label2idx(z, s);
	if (str_idx >= 0) {
		len = mp_zgram_len(z, buf, str_idx);
		if (len < 0) return -2;
		*st = 0, *en = len, *rev = 0;
		return str_idx;
	}
	l_lbl = parse_reg_coords(s, st, en);
	if (l_lbl < 0) return -1;
	buf0 = kom_calloc(char, l_lbl + 1);
	memcpy(buf0, s, l_lbl);
	buf0[l_lbl] = 0;
	str_idx = mp_zgram_label2idx(z, buf0);
	free(buf0);
	if (str_idx < 0) return -1;
	len = mp_zgram_len(z, buf, str_idx);
	if (len < 0) return -2;
	clamp_reg(len, st, en, rev);
	return str_idx;
}
