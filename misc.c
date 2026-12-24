#include <stdlib.h>
#include <string.h>
#include "mppriv.h"
#include "kommon.h"

/************************
 * Parse region strings *
 ************************/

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
		*st = 0, *en = mp_raw_strlen(d, str_idx), *rev = 0;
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
	clamp_reg(mp_raw_strlen(d, str_idx), st, en, rev);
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

/**************
 * String set *
 **************/

static int32_t mp_set_parse_name(const char *s, int32_t delim)
{
	int32_t i;
	for (i = strlen(s) - 1; i >= 0; --i)
		if (s[i] == delim) break;
	return i > 0? i : 0; // not distringuishing "chr1" vs "#chr1"
}

mp_set_t *mp_set_init(int32_t n_str, const mp_strhead_t *head)
{
	int32_t i, m_buf = 0, m_set = 0, *ns;
	char *buf = 0;
	mp_set_t *s;

	s = kom_calloc(mp_set_t, 1);
	s->n_str = n_str;
	s->sid = kom_malloc(int32_t, s->n_str);
	s->h = mp_strmap_init();

	// populate s->sid[]
	for (i = 0; i < s->n_str; ++i) {
		int32_t k, absent, plen = mp_set_parse_name(head[i].label, '#');
		kom_grow(char, buf, plen + 1, m_buf);
		memcpy(buf, head[i].label, plen);
		buf[plen] = 0;
		k = mp_strmap_get(s->h, buf);
		if (k < 0) {
			kom_grow(char*, s->name, s->n_set, m_set);
			s->name[s->n_set] = kom_strdup(buf);
			mp_strmap_put(s->h, s->name[s->n_set], s->n_set, &absent);
			k = s->n_set++;
		}
		s->sid[i] = k;
	}
	free(buf);

	// group by sid and populate s->off[] and s->a[]
	ns = kom_calloc(int32_t, s->n_set);
	for (i = 0; i < s->n_str; ++i)
		++ns[s->sid[i]];
	s->off = kom_malloc(int32_t, s->n_set + 1);
	for (i = 0, s->off[0] = 0; i < s->n_set; ++i) // accumulative count
		s->off[i + 1] = s->off[i] + ns[i];
	if (s->n_set > 0) memset(ns, 0, sizeof(int32_t) * s->n_set);
	s->a = kom_malloc(int32_t, s->n_str);
	for (i = 0; i < s->n_str; ++i) {
		int32_t sid = s->sid[i];
		s->a[s->off[sid] + ns[sid]] = i;
		++ns[sid];
	}
	free(ns);
	return s;
}

void mp_set_destroy(mp_set_t *s)
{
	int32_t i;
	free(s->sid); free(s->off); free(s->a);
	for (i = 0; i < s->n_set; ++i) free(s->name[i]);
	free(s->name);
	mp_strmap_destroy(s->h);
	free(s);
}

/*****************
 * Miscellaneous *
 *****************/

char **mp_label_split(int32_t n_str, char *labels)
{
	char **s, *p;
	int32_t i;
	s = kom_calloc(char*, n_str);
	for (i = 0, p = labels; i < n_str; ++i)
		s[i] = p, p += strlen(p) + 1;
	return s;
}
