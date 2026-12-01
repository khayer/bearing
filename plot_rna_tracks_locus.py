#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : plot_rna_tracks_locus.py
# Version  : 1.0.1
# Date     : 2026-12-01
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Strand-specific RNA coverage of several samples over one locus, drawn as a
# genome-browser view with the annotation rows on top.  Written to check by
# eye that the DP, CBE3-deletion and DN libraries are comparable between
# Trbv31 and Ephb6 before any number from them is quoted.
#
# Reuses the gene panel and the BED / region helpers of
# bearing_hic_kl_track_plot.py (same repository), so genes look as they do in
# the BEARING figures.  If that import or the GTF parse fails, genes are drawn
# from the GTF gene records with a plain fallback.
#
# Three pages, same data:
#   1  one y-scale for every row            (the honest comparison)
#   2  one y-scale, capped at 1.2 x the highest bin of the --zoom-groups rows
#      inside --zoom-span (default: the first --mark span); bins above the cap
#      are flattened and marked with a black tick  (shows the low samples
#      without rescaling them differently)
#   3  each row on its own scale            (shape only; do not compare heights)
# Forward strand is drawn upward, reverse strand downward and paler.
#
# Usage (from workflow/):
#   python ../plot_rna_tracks_locus.py \
#       --cov-dir /path/to/coverage_no_bl \
#       --samples "DN:R1_3,R1_4;C3KO:CBE3_1,CBE3_2;DP:DP_3,DP_4" \
#       --gtf resources/gencode.vM23.annotation_modified_overlaps_removed_sorted.gtf \
#       --cbe ../annotations/cbe_mm10.bed \
#       --out trbv31_ephb6_rna_tracks.pdf
# Optional:
#   --region chr6:41545000-41628000     --bin 200
#   --pattern "{sample}_{strand}_no_bl_CPM.bw"   (strand is fwd or rev)
#   --norm cpm|chrmean    cpm = BigWig values as they are (default);
#                         chrmean = divided by the chromosome mean of that file
#   --zoom-groups DN,C3KO
#   --mark NAME=START-END  shaded span (repeatable); --point NAME=POS (repeatable)
#   --junction START-END   arc in the annotation row (repeatable)
# ASCII-only source.
from __future__ import print_function

import argparse
import os
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
try:
    from bearing_hic_kl_track_plot import (load_regions_bed, parse_gtf_region, parse_region_str,
                                           render_genes_panel, select_canonical_transcripts)
    HAVE_BEARING = True
except Exception as exc:                                   # noqa: BLE001
    HAVE_BEARING = False
    BEARING_ERR = str(exc)

COLORS = ['#4d4d4d', '#d95f02', '#1b9e77', '#7570b3', '#e7298a', '#66a61e']

ap = argparse.ArgumentParser()
ap.add_argument('--cov-dir', required=True)
ap.add_argument('--samples', required=True,
                help='"GROUP:sample,sample;GROUP:sample,..." in the order to draw')
ap.add_argument('--pattern', default='{sample}_{strand}_no_bl_CPM.bw')
ap.add_argument('--region', default='chr6:41545000-41628000')
ap.add_argument('--bin', type=int, default=200)
ap.add_argument('--norm', choices=['cpm', 'chrmean'], default='cpm')
ap.add_argument('--zoom-groups', default='DN,C3KO')
ap.add_argument('--zoom-span', default=None, help='START-END; default the first --mark span')
ap.add_argument('--gtf', default='resources/gencode.vM23.annotation_modified_overlaps_removed_sorted.gtf')
ap.add_argument('--cbe', default='../annotations/cbe_mm10.bed')
ap.add_argument('--mark', action='append', default=None)
ap.add_argument('--point', action='append', default=None)
ap.add_argument('--junction', action='append', default=[])
ap.add_argument('--out', default='rna_tracks_locus.pdf')
a = ap.parse_args()

if a.mark is None:
    a.mark = ['block=41566000-41602600']
if a.point is None:
    a.point = ['splice donor=41558614']

m = re.match(r'^([^:]+):([0-9,]+)-([0-9,]+)$', a.region)
if not m:
    sys.exit('cannot parse --region %s' % a.region)
CHROM, START, END = m.group(1), int(m.group(2).replace(',', '')), int(m.group(3).replace(',', ''))
NB = max(1, (END - START) // a.bin)

try:
    import pyBigWig
except ImportError:
    sys.exit('pyBigWig is required (it is in the bearing environment)')

# ------------------------------------------------------------------ samples
rows = []                                   # (group, sample, fwd path, rev path)
groups = []
for part in a.samples.split(';'):
    if not part.strip():
        continue
    g, names = part.split(':', 1)
    g = g.strip()
    groups.append(g)
    for s in names.split(','):
        s = s.strip()
        if s:
            rows.append((g, s,
                         os.path.join(a.cov_dir, a.pattern.format(sample=s, strand='fwd')),
                         os.path.join(a.cov_dir, a.pattern.format(sample=s, strand='rev'))))
missing = [p for r in rows for p in r[2:] if not os.path.exists(p)]
if missing:
    sys.exit('missing BigWig(s):\n  ' + '\n  '.join(missing))
gcol = dict((g, COLORS[i % len(COLORS)]) for i, g in enumerate(groups))


def load(path):
    b = pyBigWig.open(path)
    if CHROM not in b.chroms():
        sys.exit('%s has no %s (chromosomes look like: %s)' % (path, CHROM, list(b.chroms())[:3]))
    end = min(END, b.chroms()[CHROM])
    v = b.stats(CHROM, START, end, type='mean', nBins=NB, exact=True)
    v = np.abs(np.array([x if x is not None else 0.0 for x in v], dtype=float))
    scale = 1.0
    if a.norm == 'chrmean':
        n = b.chroms()[CHROM]
        mu = abs(b.stats(CHROM, 0, n, type='mean')[0] or 0.0)
        cov = b.stats(CHROM, 0, n, type='coverage')[0] or 0.0
        scale = mu * cov
        if scale <= 0:
            sys.exit('chromosome mean is zero in %s' % path)
    b.close()
    return v / scale


data = [(g, s, load(f), load(r)) for g, s, f, r in rows]
X = START + (np.arange(NB) + 0.5) * (END - START) / float(NB)
W = (END - START) / float(NB)
UNIT = 'CPM' if a.norm == 'cpm' else 'fold over the %s mean' % CHROM

print('region %s:%d-%d, %d bins of about %d bp, values in %s' % (CHROM, START, END, NB, int(W), UNIT))
print('%-8s %-12s %10s %10s %10s %10s' % ('group', 'sample', 'fwd max', 'fwd mean', 'rev max', 'rev mean'))
for g, s, f, r in data:
    print('%-8s %-12s %10.4g %10.4g %10.4g %10.4g' % (g, s, f.max(), f.mean(), r.max(), r.mean()))

# --------------------------------------------------------------- annotation
cbes = []
if os.path.exists(a.cbe):
    for line in open(a.cbe):
        f = line.split()
        if len(f) >= 4 and f[0] == CHROM and START <= int(f[1]) <= END:
            cbes.append(((int(f[1]) + int(f[2])) // 2, f[3]))
else:
    print('NOTE: CBE bed not found: %s' % a.cbe)
cbes.sort()


def named_spans(items):
    out = []
    for it in items:
        nm, rng = it.split('=', 1)
        s, e = rng.replace(',', '').split('-')
        out.append((nm, int(s), int(e)))
    return out


marks = named_spans(a.mark)
points = [(it.split('=', 1)[0], int(it.split('=', 1)[1].replace(',', ''))) for it in a.point]
juncs = [tuple(int(x) for x in j.replace(',', '').split('-')) for j in a.junction]

gene_mode, canon, exons, simple_genes = None, None, None, []
if os.path.exists(a.gtf):
    if HAVE_BEARING:
        try:
            df = parse_gtf_region(a.gtf, CHROM, START, END, biotype_filter=None)
            if df is not None and len(df):
                canon, exons = select_canonical_transcripts(df)
                if canon is not None and len(canon):
                    gene_mode = 'bearing'
        except Exception as exc:                           # noqa: BLE001
            print('NOTE: BEARING gene panel not used (%s); plain gene records drawn' % exc)
    else:
        print('NOTE: bearing_hic_kl_track_plot not importable (%s)' % BEARING_ERR)
    if gene_mode is None:
        for line in open(a.gtf):
            if line.startswith('#'):
                continue
            f = line.split('\t', 9)
            if len(f) < 9 or f[2] != 'gene' or f[0] not in (CHROM, CHROM.replace('chr', '')):
                continue
            s, e = int(f[3]) - 1, int(f[4])
            if e > START and s < END:
                nm = re.search(r'gene_name "([^"]+)"', f[8])
                simple_genes.append((s, e, f[6], nm.group(1) if nm else '?'))
        gene_mode = 'simple' if simple_genes else None
else:
    print('NOTE: GTF not found: %s' % a.gtf)


def draw_landmarks(ax):
    ax.set_xlim(START, END)
    ax.set_ylim(0, 1)
    ax.axis('off')
    for nm, s, e in marks:
        ax.add_patch(plt.Rectangle((s, 0.05), e - s, 0.16, color='#f0c040', lw=0))
        ax.text((max(s, START) + min(e, END)) / 2.0, 0.24, nm, ha='center', va='bottom', fontsize=6)
    for k, (pos, nm) in enumerate(cbes):
        ax.plot([pos], [0.50], marker='v', color='#c00000', ms=5, clip_on=False)
        ax.text(pos, 0.60 + 0.17 * (k % 2), nm, ha='center', va='bottom', fontsize=6, color='#c00000')
    for nm, pos in points:
        ax.plot([pos, pos], [0.05, 0.42], color='k', lw=0.8)
        ax.text(pos, 0.0, nm, ha='center', va='top', fontsize=6)
    for s, e in juncs:
        t = np.linspace(0, np.pi, 40)
        ax.plot(s + (e - s) * (1 - np.cos(t)) / 2.0, 0.21 + 0.20 * np.sin(t), color='#555555', lw=0.6)


def draw_genes(ax):
    if gene_mode == 'bearing':
        render_genes_panel(ax, canon, exons, START, END, max_labels=40, max_rows=4)
        return
    ax.set_xlim(START, END)
    ax.set_ylim(0, 1)
    ax.axis('off')
    for k, (s, e, strand, nm) in enumerate(sorted(simple_genes)):
        y = 0.75 - 0.3 * (k % 3)
        col = '#1f4e79' if strand == '+' else '#a4262c'
        ax.plot([max(s, START), min(e, END)], [y, y], color=col, lw=3, solid_capstyle='butt')
        ax.text((max(s, START) + min(e, END)) / 2.0, y + 0.06, '%s (%s)' % (nm, strand),
                ha='center', va='bottom', fontsize=6, color=col)


def page(pdf, mode):
    n = len(data)
    fig = plt.figure(figsize=(11, 1.9 + 0.85 * n))
    gs = fig.add_gridspec(n + 2, 1, height_ratios=[0.9, 1.1] + [1.0] * n, hspace=0.12,
                          left=0.13, right=0.93, top=0.93, bottom=0.07)
    draw_landmarks(fig.add_subplot(gs[0]))
    draw_genes(fig.add_subplot(gs[1]))
    zoom = set(x.strip() for x in a.zoom_groups.split(',') if x.strip())
    allmax = max(max(f.max(), r.max()) for _, _, f, r in data)
    if a.zoom_span:
        z0, z1 = [int(x) for x in a.zoom_span.replace(',', '').split('-')]
    elif marks:
        z0, z1 = marks[0][1], marks[0][2]
    else:
        z0, z1 = START, END
    inz = (X >= z0) & (X < z1)
    zvals = [max(f[inz].max(), r[inz].max()) for g, _, f, r in data if g in zoom and inz.any()]
    cap = (max(zvals) if zvals else allmax) * 1.20
    title = {'shared': 'one y-scale for every row (0 to %.3g %s)' % (allmax, UNIT),
             'zoom': 'one y-scale, capped at %.3g %s (1.2 x highest %s bin in %s-%s); black ticks = above cap'
                     % (cap, UNIT, '/'.join(sorted(zoom)) or 'any', format(z0, ','), format(z1, ',')),
             'own': 'each row on its own scale: compare shapes, not heights'}[mode]
    fig.suptitle('%s:%s-%s   %s' % (CHROM, format(START, ','), format(END, ','), title), fontsize=9)
    for i, (g, s, f, r) in enumerate(data):
        ax = fig.add_subplot(gs[i + 2])
        top = {'shared': allmax, 'zoom': cap, 'own': max(f.max(), r.max(), 1e-9)}[mode]
        ff, rr = np.minimum(f, top), np.minimum(r, top)
        ax.bar(X, ff, width=W, color=gcol[g], lw=0)
        ax.bar(X, -rr, width=W, color=gcol[g], alpha=0.45, lw=0)
        if mode == 'zoom':
            ax.plot(X[f > top], np.full((f > top).sum(), top), '|', color='k', ms=3, mew=0.5)
            ax.plot(X[r > top], np.full((r > top).sum(), -top), '|', color='k', ms=3, mew=0.5)
        ax.axhline(0, color='k', lw=0.4)
        ax.set_xlim(START, END)
        ax.set_ylim(-top * 1.05, top * 1.05)
        ax.set_yticks([-top, 0, top])
        ax.set_yticklabels(['%.3g' % top, '0', '%.3g' % top], fontsize=6)
        ax.yaxis.tick_right()
        ax.set_ylabel('%s\n%s' % (g, s), rotation=0, ha='right', va='center', fontsize=8, color=gcol[g])
        for sp in ('top', 'left'):
            ax.spines[sp].set_visible(False)
        for nm, s0, e0 in marks:
            ax.axvspan(s0, e0, color='#f0c040', alpha=0.10, lw=0)
        for pos, _ in cbes:
            ax.axvline(pos, color='#c00000', lw=0.4, ls=':')
        if i < n - 1:
            ax.set_xticklabels([])
        else:
            ticks = [t for t in ax.get_xticks() if START <= t <= END]
            ax.set_xticks(ticks)
            ax.set_xticklabels([format(int(t), ',') for t in ticks], fontsize=7)
            ax.set_xlabel('%s (mm10); forward strand up, reverse strand down and paler; %s'
                          % (CHROM, UNIT), fontsize=8)
    pdf.savefig(fig)
    png = os.path.splitext(a.out)[0] + '_%s.png' % mode
    fig.savefig(png, dpi=160)
    plt.close(fig)
    print('wrote page: %s' % png)


with PdfPages(a.out) as pdf:
    for mode in ('shared', 'zoom', 'own'):
        page(pdf, mode)
print('wrote %s  (gene panel: %s)' % (a.out, gene_mode or 'none'))
