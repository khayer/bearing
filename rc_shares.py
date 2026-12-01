#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : rc_shares.py
# Version  : 1.4.0
# Date     : 2026-12-01
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# For a BEARING diff stats.tsv:
#   (1) per-track share of the summed per-track differential over a window
#       (or over every region of a regions file), and
#   (2) with --rank, the "would a blind analysis have found it" numbers:
#       where the window's bins fall in the genome-wide p-value and L1
#       rankings, how enriched the window is for below-threshold bins, and
#       where the window ranks in a blind scan of same-sized windows tiled
#       over every chromosome in the file.
#
# v1.4.0  --rank added.  The file is now streamed into compact arrays rather
#         than held as one dict per row, so a 1.3 million row table is fine.
# v1.3.0  schema settled against khayer/bearing @ 431e07f (bearing_pvalue.py):
#           bearing_score_tested  the tested statistic (the L1), a number
#           score_normalised      a "true"/"false" flag
#           kl_*                  per-track contributions
#         parse_qcat applies the --min-signal floor before writing, so every
#         row in the file is a tested bin.
#
# The blind scan is deliberately crude: half-overlapping tiles of the window's
# own span, scored by their count of bins with p below --pthresh, nothing
# excluded.  It answers "how many other places look like this", which is a
# different question from the calibrated regional test of Section 5.4.5 and
# is not a replacement for it.
#
# Track order is self-checking: if the production DN-vs-EbKO run does not put
# RNAseq + near 82 percent over dj_rc, the order is wrong -- pass --names.
#
# Usage:
#   python3 rc_shares.py <diff_*.stats.tsv> [--chrom chr6 --start N --end N]
#   python3 rc_shares.py <diff_*.stats.tsv> --regions regions_manuscript.tsv
#   ... [--rank] [--names "A,B,C,D,E,F"] [--pthresh 0.05] [--top 10]
# ASCII-only source.
from __future__ import print_function

import argparse
import bisect
import re
import sys
from array import array

DEFAULT_NAMES = ['ATAC', 'RNAseq +', 'RNAseq -', 'CTCF', 'Cohesin', 'H3K27ac']


def num(v):
    if v is None or v in ('', 'NA', 'NaN', 'nan', '.'):
        return None
    try:
        return float(v)
    except ValueError:
        return None


ap = argparse.ArgumentParser()
ap.add_argument('path')
ap.add_argument('--chrom', default='chr6')
ap.add_argument('--start', type=int, default=41500000)
ap.add_argument('--end', type=int, default=41551500)
ap.add_argument('--regions', default=None,
                help='regions file: name<TAB>chrom:start-end<TAB>... ; sweeps all of them')
ap.add_argument('--names', default=None)
ap.add_argument('--pthresh', type=float, default=0.05)
ap.add_argument('--rank', action='store_true',
                help='genome-wide ranks, enrichment and a blind same-span window scan')
ap.add_argument('--top', type=int, default=10, help='tiles to list in the blind scan')
a = ap.parse_args()

windows = []
if a.regions:
    with open(a.regions) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('name\t'):
                continue
            f = line.split('\t')
            m = re.match(r'^(\w+):(\d+)-(\d+)$', f[1]) if len(f) > 1 else None
            if m:
                windows.append((f[0], m.group(1), int(m.group(2)), int(m.group(3))))
else:
    windows.append(('window', a.chrom, a.start, a.end))

# ---------------------------------------------------------------- read
fh = open(a.path)
cols = fh.readline().rstrip('\n').split('\t')
ix = dict((c, i) for i, c in enumerate(cols))
kl = sorted([c for c in cols if c.startswith('kl_')],
            key=lambda c: (int(c[3:]) if c[3:].isdigit() else 0, c))
if not kl:
    sys.exit('no kl_* columns; header is:\n  ' + '\n  '.join(cols))
kli = [ix[c] for c in kl]
i_chr, i_start = ix['chrom'], ix['start']
i_p = ix.get('pval')
i_l1 = ix.get('bearing_score_tested')
i_dir = ix.get('direction')
names = a.names.split(',') if a.names else DEFAULT_NAMES
if len(names) != len(kl):
    names = [c[3:] for c in kl]

chrom_ids, chrom_names = {}, []
g_chr = array('i')
g_start = array('l')
g_p = array('d')
g_l1 = array('d')
g_dir = array('b')
W = [dict(tot=[0.0] * len(kl), sig=[0.0] * len(kl), n=0, ns=0, rows=[], pos=0, neg=0)
     for _ in windows]
l1_resid, l1_n = 0.0, 0

for line in fh:
    f = line.rstrip('\n').split('\t')
    c = f[i_chr]
    if c not in chrom_ids:
        chrom_ids[c] = len(chrom_names)
        chrom_names.append(c)
    pos = int(f[i_start])
    vals = [abs(num(f[i]) or 0.0) for i in kli]
    s = sum(vals)
    p = num(f[i_p]) if i_p is not None else None
    l1 = num(f[i_l1]) if i_l1 is not None else None
    if l1 is None:
        l1 = s
    elif l1_n < 5000:
        l1_resid += abs(l1 - s)
        l1_n += 1
    d = 0
    if i_dir is not None:
        d = 1 if f[i_dir] == '+' else (-1 if f[i_dir] == '-' else 0)
    idx = len(g_p)
    g_chr.append(chrom_ids[c])
    g_start.append(pos)
    g_p.append(p if p is not None else 2.0)
    g_l1.append(l1)
    g_dir.append(d)
    is_sig = p is not None and p < a.pthresh
    for w, (label, wc, ws, we) in zip(W, windows):
        if c == wc and ws <= pos < we:
            w['n'] += 1
            w['rows'].append(idx)
            for k, v in enumerate(vals):
                w['tot'][k] += v
            if is_sig:
                w['ns'] += 1
                for k, v in enumerate(vals):
                    w['sig'][k] += v
                if d > 0:
                    w['pos'] += 1
                elif d < 0:
                    w['neg'] += 1
fh.close()
N = len(g_p)
n_sig_genome = sum(1 for p in g_p if p < a.pthresh)

print('file   : %s' % a.path)
print('rows   : %d tested bins genome-wide, %d with p < %g (%.3f %%)'
      % (N, n_sig_genome, a.pthresh, 100.0 * n_sig_genome / max(N, 1)))
print('tracks : %s' % ', '.join('%s=%s' % (c, n) for c, n in zip(kl, names)))
if l1_n:
    print('L1     : bearing_score_tested vs sum|kl_i|, mean abs difference %.3g over %d bins'
          % (l1_resid / l1_n, l1_n))
print('note   : every row is a tested bin (the --min-signal floor is applied before writing)')


def show(tot, indent='   '):
    g = sum(tot)
    if not g:
        print(indent + 'nothing to report')
        return
    for k in sorted(range(len(kl)), key=lambda k: -tot[k]):
        print('%s%-12s %-10s %12.5f   %5.1f %%' % (indent, kl[k], names[k], tot[k],
                                                   100.0 * tot[k] / g))


sorted_p = sorted_l1 = None
if a.rank:
    sorted_p = sorted(g_p)
    sorted_l1 = sorted(g_l1)


def p_rank(p):            # 1 = smallest p; ties share the best rank
    return bisect.bisect_left(sorted_p, p) + 1


def l1_rank(x):           # 1 = largest L1
    return N - bisect.bisect_right(sorted_l1, x) + 1


def blind_scan(wc, ws, we, target_ns):
    """Half-overlapping tiles of the window's own span over every chromosome,
    scored by their count of below-threshold bins."""
    span = we - ws
    step = max(span // 2, 1)
    tiles = {}
    for i in range(N):
        t = g_start[i] // step
        sig = g_p[i] < a.pthresh
        for tt in (t, t - 1):
            if tt < 0:
                continue
            key = (g_chr[i], tt)
            rec = tiles.get(key)
            if rec is None:
                rec = tiles[key] = [0, 0, 0, 0]
            rec[0] += 1
            if sig:
                rec[1] += 1
                if g_dir[i] > 0:
                    rec[2] += 1
                elif g_dir[i] < 0:
                    rec[3] += 1
    counts = [rec[1] for rec in tiles.values()]
    better = sum(1 for c in counts if c > target_ns)
    ties = sum(1 for c in counts if c == target_ns)
    print('  BLIND SCAN: %d half-overlapping tiles of %d bp with at least one tested bin'
          % (len(tiles), span))
    print('    this window has %d bins with p < %g; %d tiles have more, %d have the same'
          % (target_ns, a.pthresh, better, ties))
    print('    -> rank %d of %d (top %.3f %%)' % (better + 1, len(tiles),
                                                  100.0 * (better + 1) / max(len(tiles), 1)))
    order = sorted(tiles.items(), key=lambda kv: (-kv[1][1], -kv[1][0]))
    picked = []
    for (ci, tt), rec in order:
        s0, e0 = tt * step, tt * step + span
        if any(ci == pc and s0 < pe and ps < e0 for pc, ps, pe, _ in picked):
            continue
        picked.append((ci, s0, e0, rec))
        if len(picked) >= a.top:
            break
    print('    top %d non-overlapping tiles by count of p < %g bins:' % (len(picked), a.pthresh))
    print('      %-28s %7s %7s %6s %6s' % ('tile', 'tested', 'below', '+', '-'))
    for ci, s0, e0, rec in picked:
        here = (chrom_names[ci] == wc and s0 < we and ws < e0)
        print('      %-28s %7d %7d %6d %6d%s'
              % ('%s:%d-%d' % (chrom_names[ci], s0, e0), rec[0], rec[1], rec[2], rec[3],
                 '   <-- overlaps this window' if here else ''))


for w, (label, wc, ws, we) in zip(W, windows):
    print('\n=== %s  %s:%d-%d' % (label, wc, ws, we))
    print('    tested bins %d, of which p < %g: %d  (direction + %d, - %d)'
          % (w['n'], a.pthresh, w['ns'], w['pos'], w['neg']))
    if not w['n']:
        continue
    print('  ALL TESTED BINS  (summed |per-track differential| = %.6g)' % sum(w['tot']))
    show(w['tot'])
    if w['ns']:
        print('  p < %g ONLY  (summed = %.6g)' % (a.pthresh, sum(w['sig'])))
        show(w['sig'])
    if not a.rank:
        continue
    pr = sorted(p_rank(g_p[i]) for i in w['rows'])
    lr = sorted(l1_rank(g_l1[i]) for i in w['rows'])
    best_i = min(w['rows'], key=lambda i: g_p[i])
    print('  GENOME-WIDE RANK of this window\'s bins (of %d tested bins)' % N)
    print('    by p-value : best bin rank %d (top %.4f %%), p = %.3g at %s:%d; median rank %d'
          % (pr[0], 100.0 * pr[0] / N, g_p[best_i], wc, g_start[best_i], pr[len(pr) // 2]))
    print('    by L1      : best bin rank %d (top %.4f %%); median rank %d'
          % (lr[0], 100.0 * lr[0] / N, lr[len(lr) // 2]))
    for cut in (100, 1000, 10000):
        print('    bins in the genome-wide top %-6d by p: %d   by L1: %d'
              % (cut, sum(1 for r in pr if r <= cut), sum(1 for r in lr if r <= cut)))
    if n_sig_genome and w['ns']:
        fold = (w['ns'] / float(n_sig_genome)) / (w['n'] / float(N))
        print('  ENRICHMENT: the window holds %d of %d below-threshold bins (%.2f %%) but only '
              '%d of %d tested bins (%.4f %%)  -> %.1f-fold'
              % (w['ns'], n_sig_genome, 100.0 * w['ns'] / n_sig_genome, w['n'], N,
                 100.0 * w['n'] / N, fold))
    blind_scan(wc, ws, we, w['ns'])
