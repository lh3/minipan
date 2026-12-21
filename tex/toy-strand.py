#!/usr/bin/env python3
"""Generate toy-strand.tex: strand-symmetric locally consistent parsing of two toy DNA strings, and the grammar as stored.

T2 is the reverse complement of T1 with one letter inserted. The two strings are drawn base-paired, T1 from left to
right and T2 from right to left, so that the same piece of double-stranded sequence is in the same column.

Toy rules (minipan does the same with 64-bit hashes):
  * every symbol has a fingerprint f; the same symbol on the reverse strand has fingerprint MOD - f.
    For letters, this makes the fingerprints of complementary bases add up to MOD.
  * the hash of the gap between adjacent symbols Y and Z is the smaller of the pair hash on the two strands:
    min{ (f(Y) + 2 f(Z)) mod MOD, (f(~Z) + 2 f(~Y)) mod MOD }, where ~ denotes the reverse strand
  * a phrase boundary is placed at each gap whose hash is strictly smaller than both neighbouring gaps;
    a string of fewer than four symbols becomes a single phrase
  * a phrase and its reverse complement are the same nonterminal. Its forward strand is the smaller of the two,
    compared symbol by symbol by fingerprint, and its fingerprint is (1*f(Y1) + 2*f(Y2) + ... + k*f(Yk)) mod MOD
    on the forward strand.

Usage: python3 toy-strand.py > toy-strand.tex && pdflatex toy-strand.tex
"""

T1 = "acttggaatgatgcgtgtccac"
INS_POS, INS_BASE = 11, "c"               # T2 is the reverse complement of T1 with INS_BASE inserted before offset INS_POS
F0 = {'a': 2, 'c': 3}                     # fingerprints of a and c; g and t get MOD minus these
MOD = 29
NAMES = ["ABCDEFGHIJKLMNO", "PQRSTUVW", "XYZ"]  # names of nonterminals at levels 1, 2, 3

COMP = {'a': 't', 'c': 'g', 'g': 'c', 't': 'a'}
F = {'a': F0['a'], 'c': F0['c'], 'g': MOD - F0['c'], 't': MOD - F0['a']}


def revcomp(s):
    return ''.join(COMP[c] for c in reversed(s))


T2 = revcomp(T1[:INS_POS] + INS_BASE + T1[INS_POS:])
STRINGS = [T1, T2]


def fp(sym):
    """Fingerprint of an oriented symbol (name, strand). Letters always have strand 0."""
    v = F[sym[0]]
    return v if sym[1] == 0 else (MOD - v) % MOD


def rc(sym):
    return (COMP[sym[0]], 0) if sym[0] in COMP else (sym[0], sym[1] ^ 1)


def HASH(xs):
    return sum((i + 1) * x for i, x in enumerate(xs)) % MOD


def gap_hash(y, z):
    return min(HASH([fp(y), fp(z)]), HASH([fp(rc(z)), fp(rc(y))]))


def parse_level(syms):
    n = len(syms)
    gaps = [gap_hash(syms[j-1], syms[j]) for j in range(1, n)]
    cuts = []
    if n >= 4:
        cuts = [j for j in range(2, n - 1) if gaps[j-1] < gaps[j-2] and gaps[j-1] < gaps[j]]
    b = [0] + cuts + [n]
    return [(b[i], b[i+1]) for i in range(len(b) - 1)], gaps, cuts


def build(strings):
    rules = {}                                   # name -> list of oriented children, on the forward strand of name
    cur = [[((c, 0), i, i + 1) for i, c in enumerate(s)] for s in strings]   # (oriented symbol, start, end)
    rows, gaprows = [cur], []
    lvl = 0
    while any(len(c) > 1 for c in cur):
        d = {}
        nxt, ginfo = [], []
        for c in cur:
            syms = [x[0] for x in c]
            ph, gaps, cuts = parse_level(syms)
            out = []
            for (s, e) in ph:
                seq = syms[s:e]
                rseq = [rc(x) for x in reversed(seq)]
                a, b = [fp(x) for x in seq], [fp(x) for x in rseq]
                assert a != b, "palindromic phrase: not handled by the toy rules"
                strand = 0 if a < b else 1
                key = tuple(seq if strand == 0 else rseq)
                if key not in d:
                    d[key] = NAMES[lvl][len(d)]
                    rules[d[key]] = list(key)
                    F[d[key]] = HASH([fp(x) for x in key])
                    assert F[d[key]] != 0
                out.append(((d[key], strand), c[s][1], c[e-1][2]))
            nxt.append(out)
            ginfo.append((gaps, cuts, len(syms)))
        rows.append(nxt)
        gaprows.append(ginfo)
        cur = nxt
        lvl += 1
    return rows, gaprows, rules


rows, gaprows, rules = build(STRINGS)
n_lvl = len(rows) - 1
level_of, used = {}, {}
for l in range(1, n_lvl + 1):
    for i, r in enumerate(rows[l]):
        for (sym, s, e) in r:
            level_of[sym[0]] = l
            used.setdefault(sym[0], set()).add(i)


def cls(name):
    u = used[name]
    return 'cboth' if len(u) == 2 else ('cone' if 0 in u else 'ctwo')


def expand(sym):
    if sym[0] in COMP: return sym[0]
    ch = rules[sym[0]] if sym[1] == 0 else [rc(x) for x in reversed(rules[sym[0]])]
    return ''.join(expand(c) for c in ch)


def tex(sym):
    return sym[0] if sym[1] == 0 else r"\overline{%s}" % sym[0]


# ---------------------------------------------------------------- geometry
CW = 0.52          # width of one column
BH = 0.48          # height of a box
PITCH = [1.02, 1.02, 0.74]
NCOL = len(T2)     # one column per base pair, including the inserted one


def span(i, s, e):
    """Columns [c0, c1) covered by letters [s, e) of string i."""
    if i == 0:
        col = lambda k: k if k < INS_POS else k + 1
        return col(s), col(e - 1) + 1
    return NCOL - e, NCOL - s


def boundary(i, l, j):
    """x of the gap between symbols j-1 and j of string i at level l."""
    a = span(i, rows[l][i][j-1][1], rows[l][i][j-1][2])
    b = span(i, rows[l][i][j][1], rows[l][i][j][2])
    if i == 0: return (a[1] + b[0]) / 2 * CW
    return (b[1] + a[0]) / 2 * CW


ybase = [0.0]
for l in range(n_lvl):
    ybase.append(ybase[-1] + PITCH[min(l, len(PITCH) - 1)])

out = []
P = out.append
P(r"""% Generated by toy-strand.py; edit that script (or this file) to change the example.
%
% Suggested caption:
%   Strand-symmetric parsing. $T_2$ is the reverse complement of $T_1$ with one base inserted (red frame); the two
%   strings are drawn base-paired, $T_1$ from left to right and $T_2$ from right to left.
%   (a) A symbol $Y$ read on the opposite strand is written $\overline{Y}$ and has its own fingerprint. The hash of a gap
%   is the smaller of the hashes computed on the two strands, here $(f(Y)+2f(Z)) \bmod 29$ and
%   $(f(\overline{Z})+2f(\overline{Y})) \bmod 29$, so both strands get the same phrase boundaries (red).
%   A phrase and its reverse complement become the same nonterminal, whose forward strand is the smaller of the two.
%   As a result $T_2$ is parsed into the same nonterminals as $T_1$ on the opposite strand, except around the insertion.
%   (b) The grammar as it is stored: each level is an array of rules in the order of first occurrence, and each rule
%   is the list of its symbols. Every symbol points to its rule; the edge is dashed if the symbol is on the reverse
%   strand of that rule. A symbol whose rule is already referred to by an earlier symbol (yellow) adds no new rule,
%   so $T_2$ adds three short rules only, and giving it on the opposite strand costs nothing: only its top symbol is
%   marked as reversed.
\documentclass[tikz,border=2pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usetikzlibrary{arrows.meta}
\definecolor{cboth}{RGB}{240,240,240}
\definecolor{cone}{RGB}{160,198,234}
\definecolor{ctwo}{RGB}{250,212,150}
\definecolor{ccut}{RGB}{200,30,30}
\definecolor{crep}{RGB}{255,236,120}
\begin{document}
\begin{tikzpicture}[x=1cm,y=1cm,
  letter/.style={font=\ttfamily\small,text height=1.5ex,text depth=0.25ex,inner sep=0pt},
  sym/.style={font=\small,inner sep=0pt},
  fp/.style={font=\sffamily\fontsize{5.5}{6}\selectfont,text=black!60,inner sep=1pt},
  gap/.style={font=\sffamily\fontsize{6}{7}\selectfont,text=black!65,inner sep=0.6pt,fill=white},
  cut/.style={font=\sffamily\bfseries\fontsize{6}{7}\selectfont,text=ccut,inner sep=0.6pt,fill=white},
  rowlab/.style={font=\scriptsize,anchor=east},
  end/.style={font=\sffamily\fontsize{6}{7}\selectfont,text=black!70,inner sep=1pt},
  key/.style={font=\scriptsize,anchor=north west,align=flush left,inner sep=0pt},
  panel/.style={font=\sffamily\bfseries\small,anchor=north west,inner sep=0pt},
  nt/.style={draw,rounded corners=2pt,minimum width=0.58cm,minimum height=0.48cm,inner sep=1pt,font=\small},
  edge/.style={draw=black!75,line width=0.4pt,-{Stealth[length=2.6pt,width=2.2pt]}},
  redge/.style={edge,densely dashed},
  cell/.style={draw=black!45,line width=0.3pt,fill=white},
  rep/.style={draw=black!45,line width=0.3pt,fill=crep},
]""")

LABX = -0.42       # right end of the row labels


def Y(i, y0, y1):
    """Map a vertical extent of the upper (T1) block to string i; T2 is mirrored below the axis."""
    return (y0, y1) if i == 0 else (-y1, -y0)


def draw_string(i):
    P("%% ---- parsing of T%d" % (i + 1))
    ya, yb = Y(i, 0, BH)
    P(r"\node[rowlab] at (%.3f,%.3f) {$T_%d$};" % (LABX, (ya + yb) / 2, i + 1))
    P(r"\node[end,anchor=east] at (-0.04,%.3f) {%s};" % ((ya + yb) / 2, "5$'$" if i == 0 else "3$'$"))
    P(r"\node[end,anchor=west] at (%.3f,%.3f) {%s};" % (NCOL * CW + 0.04, (ya + yb) / 2, "3$'$" if i == 0 else "5$'$"))
    for l in range(1, n_lvl + 1):
        ya, yb = Y(i, ybase[l], ybase[l] + BH)
        P(r"\node[rowlab] at (%.3f,%.3f) {level %d};" % (LABX, (ya + yb) / 2, l))
    # letters
    ya, yb = Y(i, 0, BH)
    for (sym, s, e) in rows[0][i]:
        c0, c1 = span(i, s, e)
        P(r"\draw[black!45,line width=0.3pt] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (c0 * CW, ya, c1 * CW, yb))
        P(r"\node[letter] at (%.3f,%.3f) {%s};" % ((c0 + c1) / 2 * CW, (ya + yb) / 2, sym[0]))
    if i == 0:      # the column where T2 has an extra base
        P(r"\draw[black!45,line width=0.3pt,densely dotted] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (INS_POS * CW, ya, (INS_POS + 1) * CW, yb))
        P(r"\node[letter,text=black!50] at (%.3f,%.3f) {-};" % ((INS_POS + 0.5) * CW, (ya + yb) / 2))
    else:
        P(r"\draw[ccut,line width=0.9pt] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (INS_POS * CW, ya, (INS_POS + 1) * CW, yb))
    # nonterminals
    for l in range(1, n_lvl + 1):
        ya, yb = Y(i, ybase[l], ybase[l] + BH)
        for (sym, s, e) in rows[l][i]:
            c0, c1 = span(i, s, e)
            P(r"\draw[fill=%s,line width=0.4pt] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (cls(sym[0]), c0 * CW, ya, c1 * CW, yb))
            P(r"\node[sym] at (%.3f,%.3f) {$%s$};" % ((c0 + c1) / 2 * CW, (ya + yb) / 2, tex(sym)))
            P(r"\node[fp,anchor=south east] at (%.3f,%.3f) {%d};" % (c1 * CW - 0.01, ya + 0.005, fp(sym)))
    # gap hashes
    for l in range(n_lvl):
        gaps, cuts, n = gaprows[l][i]
        if n < 4: continue
        ya, yb = Y(i, ybase[l] + BH, ybase[l + 1])
        for j in range(1, n):
            x = boundary(i, l, j)
            if j in cuts:
                P(r"\draw[ccut,line width=0.5pt] (%.3f,%.3f) -- (%.3f,%.3f);" % (x, ya, x, yb))
                P(r"\node[cut] at (%.3f,%.3f) {%d};" % (x, (ya + yb) / 2, gaps[j-1]))
            else:
                P(r"\node[gap] at (%.3f,%.3f) {%d};" % (x, (ya + yb) / 2, gaps[j-1]))


draw_string(0)
draw_string(1)
top = ybase[-1] + BH
width = NCOL * CW
PX = LABX - 1.62
# the two strings, both written from 5' to 3', above the parse; the inserted base of T2 is in red
k = NCOL - 1 - INS_POS                             # offset of the inserted base in T2
t2 = r"%s\textcolor{ccut}{\textbf{%s}}%s" % (T2[:k], T2[k], T2[k+1:])
P(r"\node[font=\small,anchor=south west,align=left,inner sep=0pt] at (0,%.3f) {%%" % (top + 0.20))
P(r"  $T_1=\;$\texttt{%s}\qquad $T_2=\;$\texttt{%s}};" % (T1, t2))
P(r"\node[panel] at (%.3f,%.3f) {(a)};" % (PX, top + 0.56))
P(r"\node[key,text width=%.2fcm] at (0,%.3f) {%%" % (width, -top - 0.18))
P(r"  Fingerprints (grey): " + ", ".join(r"\mbox{$f(\texttt{%s})=%d$}" % (c, F[c]) for c in "acgt") + " for letters,")
P(r"  \mbox{$f(Y_1\cdots Y_k)=\left[\sum_i i\,f(Y_i)\right] \bmod %d$} for a phrase, and \mbox{$f(\overline{Y})=%d-f(Y)$} on the reverse strand." % (MOD, MOD))
P(r"  A phrase and its reverse complement are one nonterminal; the smaller of the two by fingerprint is its forward strand.")
P(r"  Gap hash of $YZ$: \mbox{$\min(f(YZ),f(\overline{Z}\,\overline{Y}))$}.")
P(r"  \textcolor{ccut}{\textbf{Red}}: phrase boundary (smaller than both \mbox{neighbouring} gap hashes).};")

# ---------------------------------------------------------------- the grammar as it is stored
# This follows mp_dyn_t: one array of rules per level, in the order of first occurrence, each rule being the list
# of its symbols. A rule is drawn below the first symbol that refers to it. A symbol that refers to a rule already
# drawn is a repeat: it is highlighted.
P("% ---- the grammar as stored")
by_level = {l: [n for n in rules if level_of[n] == l] for l in range(1, n_lvl + 1)}   # ID order within a level
heads = [rows[n_lvl][i][0][0] for i in range(len(STRINGS))]

first = {}                       # (parent, index of child) -> True if this is the first reference to the child
seen = set()
for l in range(n_lvl, 1, -1):
    for name in by_level[l]:
        for j, c in enumerate(rules[name]):
            first[(name, j)] = c[0] not in seen
            seen.add(c[0])

LW, SW = 0.36, 0.50              # width of a letter cell and of a symbol cell
NH, CH = 0.40, 0.44              # height of the name row and of the cell row of a rule
RPITCH = 1.50                    # vertical distance between levels
YD = -top - 2.36                 # top of the panel
rec = {}                         # name -> (x0, x1, ytop)
ytop = {l: YD - 0.88 - (n_lvl - l) * RPITCH for l in range(1, n_lvl + 1)}
# level 1: spread the rules over the full width
tot = sum(len(rules[n]) for n in by_level[1]) * LW
sep = (width - tot) / max(len(by_level[1]) - 1, 1)
x = 0.0
for n in by_level[1]:
    rec[n] = (x, x + len(rules[n]) * LW, ytop[1])
    x += len(rules[n]) * LW + sep
# higher levels: centre a rule above the rules it refers to for the first time
for l in range(2, n_lvl + 1):
    for n in by_level[l]:
        kids = [c[0] for j, c in enumerate(rules[n]) if first[(n, j)]]
        lo, hi = min(rec[k][0] for k in kids), max(rec[k][1] for k in kids)
        w = len(rules[n]) * SW
        rec[n] = ((lo + hi) / 2 - w / 2, (lo + hi) / 2 + w / 2, ytop[l])

for l in range(n_lvl, 0, -1):
    P(r"\node[rowlab] at (%.3f,%.3f) {level %d};" % (LABX, ytop[l] - (NH + CH) / 2, l))
    cw = LW if l == 1 else SW
    for n in by_level[l]:
        x0, x1, yt = rec[n]
        P(r"\draw[fill=%s,line width=0.4pt] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (cls(n), x0, yt - NH, x1, yt))
        P(r"\node[sym] at (%.3f,%.3f) {$%s$};" % ((x0 + x1) / 2, yt - NH / 2, n))
        for j, c in enumerate(rules[n]):
            cx0 = x0 + j * cw
            if l == 1:
                P(r"\draw[black!45,line width=0.3pt] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (cx0, yt - NH - CH, cx0 + cw, yt - NH))
                P(r"\node[letter] at (%.3f,%.3f) {%s};" % (cx0 + cw / 2, yt - NH - CH / 2, c[0]))
            else:
                st = "cell" if first[(n, j)] else "rep"
                P(r"\draw[%s] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (st, cx0, yt - NH - CH, cx0 + cw, yt - NH))
                P(r"\node[sym] at (%.3f,%.3f) {$%s$};" % (cx0 + cw / 2, yt - NH - CH / 2, tex(c)))
        P(r"\draw[line width=0.4pt] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (x0, yt - NH - CH, x1, yt))
# edges: every symbol points to its rule, dashed if the symbol is on the reverse strand
edges = {}                       # target rule -> list of (source x, source y, strand)
for l in range(n_lvl, 1, -1):
    for n in by_level[l]:
        x0, x1, yt = rec[n]
        for j, c in enumerate(rules[n]):
            edges.setdefault(c[0], []).append((x0 + (j + 0.5) * SW, yt - NH - CH, c[1]))
for tgt, lst in edges.items():
    k0, k1, kt = rec[tgt]
    lst.sort()
    m = len(lst)
    d = min(0.20, 0.6 * (k1 - k0) / m)              # spread the arrow heads along the top of the rule
    for q, (sx, sy, strand) in enumerate(lst):
        P(r"\draw[%s] (%.3f,%.3f) -- (%.3f,%.3f);" % ('redge' if strand else 'edge', sx, sy, (k0 + k1) / 2 + (q - (m - 1) / 2) * d, kt + 0.015))
# the strings: a label above the rule each string refers to
for i, h in enumerate(heads):
    x0, x1, yt = rec[h[0]]
    xc = (x0 + x1) / 2
    P(r"\node[font=\small,anchor=south] at (%.3f,%.3f) {$T_%d=%s$};" % (xc, yt + 0.40, i + 1, tex(h)))
    P(r"\draw[%s] (%.3f,%.3f) -- (%.3f,%.3f);" % ('redge' if h[1] else 'edge', xc, yt + 0.40, xc, yt + 0.015))

# legend, below the rules
ly = ytop[1] - NH - CH - 0.42
lx = 0.0
for (c, t, w) in (('cboth', 'rule used by both strings', 3.75), ('cone', 'only by $T_1$', 1.95), ('ctwo', 'only by $T_2$', 2.05)):
    P(r"\draw[fill=%s,line width=0.3pt] (%.3f,%.3f) rectangle +(0.22,0.16);" % (c, lx, ly - 0.08))
    P(r"\node[font=\sffamily\scriptsize,anchor=west] at (%.3f,%.3f) {%s};" % (lx + 0.27, ly, t))
    lx += w
P(r"\draw[rep] (%.3f,%.3f) rectangle +(0.22,0.16);" % (lx, ly - 0.08))
P(r"\node[font=\sffamily\scriptsize,anchor=west] at (%.3f,%.3f) {repeated symbol};" % (lx + 0.27, ly))
ly -= 0.30
lx = 0.0
for (st, t, w) in (('edge', 'symbol on the forward strand of its rule', 5.3), ('redge', 'on the reverse strand', 0)):
    P(r"\draw[%s] (%.3f,%.3f) -- +(0.42,0);" % (st, lx, ly))
    P(r"\node[font=\sffamily\scriptsize,anchor=west] at (%.3f,%.3f) {%s};" % (lx + 0.47, ly, t))
    lx += w
P(r"\node[panel] at (%.3f,%.3f) {(b)};" % (PX, YD + 0.25))

P(r"\end{tikzpicture}")
P(r"\end{document}")
print('\n'.join(out))
