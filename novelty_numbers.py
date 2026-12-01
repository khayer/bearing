#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : novelty_numbers.py
# Version  : 1.1.0
# Date     : 2026-12-01
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# One pass over the BEARING inputs that prints every number the biological
# claims of the manuscript need, per cell type.  Read-only: it writes nothing
# but its report (stdout) and, with --tsv-dir, the same tables as TSV.
#
# Sections
#   S1  genes on chr6 between the recombination centre and the 3-prime end of
#       the self-contact domain, with strand (is Ephb6 on the + strand, and
#       where does it start?)
#   S2  per-sample signal of all six tracks over named regions, as mean and as
#       fold over the chromosome-6 mean of that track in that sample
#   S3  forward- and reverse-strand RNA in 1 kb steps from Ebeta to past
#       Ephb6, per sample (is the DP transcription continuous with Ephb6?)
#   S4  CTCF and cohesin at the recombination-centre and Ephb6 CTCF sites,
#       per sample (is occupancy unchanged in DP?)
#   S5  insulation score per condition and resolution around the
#       recombination centre (how much weaker is the boundary in DP?)
#   S6  boundary strength from the contact maps at the 5-prime (5'PC) and
#       3-prime (CBE3) sides of the recombination centre, and the Ebeta
#       3-prime / 5-prime contact asymmetry toward Ephb6
#   S7  compartment PC1 per condition at each resolution, oriented by gene
#       density (resolves the 500 kb "Tcrb = A in lymphoid" question)
#
# Inputs are taken from the workflow sample sheet, so run it from workflow/.
# Hi-C sections need cooler; if it is missing they are skipped with a note.
#
# Usage (from workflow/):
#   python novelty_numbers.py --sheet config/samples.tsv \
#       --gtf resources/gencode.vM23.annotation_modified_overlaps_removed_sorted.gtf \
#       --cbe ../annotations/cbe_mm10.bed [--tsv-dir novelty_tables] \
#       [--extra-bw C3KO_fwd=/path/a.bw --extra-bw C3KO_rev=/path/b.bw]
# ASCII-only source.
from __future__ import print_function

import argparse
import os
import re
import sys

import numpy as np

np.seterr(all='ignore')

TRACKS = ['ATAC', 'RNA+', 'RNA-', 'CTCF', 'Cohesin', 'H3K27ac']
CHROM = 'chr6'

# mm10.  Tcrb regions as pre-specified in regions_manuscript.tsv; the
# unannotated interval as reported in the manuscript; RC and Trbv31 from
# annotations/tcrb_extension_features.bed.
REGIONS = [
    ('Trbv1',            40880000, 40905000),
    ('Vb_cluster',       41040000, 41290000),
    ('NEGCTL_intercl',   41313087, 41486888),
    ('DJ_RC',            41500000, 41551500),
    ('Eb_CBE3',          41552000, 41562000),
    ('Trbv31',           41557590, 41558435),
    ('Trbv31_to_Ephb6',  41566000, 41602600),
]
GENES_OF_INTEREST = ['Ephb6', 'Trpv6', 'Trpv5', 'Kel', 'Prss2', 'Cd4', 'Cd8a', 'Actb', 'Gapdh']
PROFILE = (41550000, 41626000, 1000)          # S3
INSUL_WIN = (41350000, 41750000)              # S5
PC1_WIN = (40400000, 42400000)                # S7
GENE_WIN = (41480000, 42400000)               # S1

ap = argparse.ArgumentParser()
ap.add_argument('--sheet', default='config/samples.tsv')
ap.add_argument('--gtf', default='resources/gencode.vM23.annotation_modified_overlaps_removed_sorted.gtf')
ap.add_argument('--cbe', default='../annotations/cbe_mm10.bed')
ap.add_argument('--tsv-dir', default=None)
ap.add_argument('--extra-bw', action='append', default=[],
                help='LABEL=path : an extra BigWig reported in S2 and S3 (repeatable)')
ap.add_argument('--skip', default='', help='comma list of sections to skip, e.g. S6,S7')
ap.add_argument('--config', default='config/config.yaml',
                help='workflow config; its data_dir is what the sheet\'s relative paths resolve against')
ap.add_argument('--data-dir', default=None,
                help='overrides data_dir from --config (default: data_dir from the config, else the cwd)')
a = ap.parse_args()

# v1.1.0: the sample sheet's relative paths (../bigwigs, ../hic_files, ../comp)
# resolve against data_dir from the workflow config, exactly as the Snakefile
# does, and not against the directory the script is run from.
DATA_DIR = a.data_dir
if not DATA_DIR and os.path.exists(a.config):
    for _line in open(a.config):
        _m = re.match(r'\s*data_dir\s*:\s*["\']?([^"\'#\n]+)', _line)
        if _m:
            DATA_DIR = _m.group(1).strip()
            break
DATA_DIR = os.path.abspath(DATA_DIR or os.getcwd())


def rp(path):
    """Resolve a sample-sheet path against DATA_DIR unless it is absolute."""
    path = (path or '').strip()
    if not path or os.path.isabs(path):
        return path
    return os.path.normpath(os.path.join(DATA_DIR, path))


SKIP = set(x.strip().upper() for x in a.skip.split(',') if x.strip())
TABLES = {}


def head(t):
    print('\n' + '=' * 78 + '\n' + t + '\n' + '=' * 78)


def table(name, header, rows):
    """Print an aligned table and keep it for --tsv-dir."""
    TABLES[name] = (header, rows)
    cells = [header] + [[('%.4g' % v) if isinstance(v, float) else str(v) for v in r] for r in rows]
    w = [max(len(r[i]) for r in cells) for i in range(len(header))]
    for r in cells:
        print('  ' + '  '.join(c.ljust(w[i]) for i, c in enumerate(r)))


def note(msg):
    print('  NOTE: ' + msg)


# ------------------------------------------------------------ sample sheet
samples, hic = [], {}
with open(a.sheet) as fh:
    cols = None
    for line in fh:
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if cols is None:
            cols = f
            continue
        row = dict(zip(cols, f + [''] * (len(cols) - len(f))))
        bws = [rp(x) for x in row.get('bw', '').split(',') if x.strip()]
        if row.get('sample') and len(bws) == len(TRACKS):
            samples.append((row['sample'], row.get('condition', ''), bws))
        cond = row.get('condition', '')
        cool = row.get('cool', '')
        if cond and cool.endswith('.cool') and '{res}' in cool and cond not in hic:
            hic[cond] = dict(cool=rp(cool), insul=rp(row.get('insul', '')), pca1=rp(row.get('pca1', '')))
print('sample sheet : %s' % a.sheet)
print('data_dir     : %s' % DATA_DIR)
print('BEARING samples: %s' % ', '.join(s[0] for s in samples))
print('Hi-C conditions: %s' % ', '.join(hic))

try:
    import pyBigWig
except ImportError:
    sys.exit('pyBigWig is required (it is in the bearing environment)')

_bw = {}


def bw_open(path):
    if path not in _bw:
        _bw[path] = pyBigWig.open(path) if os.path.exists(path) else None
        if _bw[path] is None:
            note('missing BigWig: %s' % path)
    return _bw[path]


def bw_mean(path, start, end, chrom=CHROM):
    """Mean signal over [start, end); bases without data count as zero."""
    b = bw_open(path)
    if b is None or chrom not in b.chroms():
        return float('nan')
    end = min(end, b.chroms()[chrom])
    v = b.values(chrom, int(start), int(end), numpy=True)
    v = np.abs(np.nan_to_num(v))          # reverse-strand tracks may be negative
    return float(v.mean()) if v.size else float('nan')


_chrmean = {}


def chr_mean(path, chrom=CHROM):
    if (path, chrom) not in _chrmean:
        b = bw_open(path)
        m = float('nan')
        if b is not None and chrom in b.chroms():
            n = b.chroms()[chrom]
            # mean over covered bases x covered fraction = mean over all bases;
            # zoom-level statistics are accurate enough for a chromosome mean
            mu = b.stats(chrom, 0, n, type='mean')[0]
            cov = b.stats(chrom, 0, n, type='coverage')[0]
            m = abs(mu or 0.0) * (cov or 0.0)
        _chrmean[(path, chrom)] = m
    return _chrmean[(path, chrom)]


# ------------------------------------------------------------------ S1 genes
genes = {}          # name -> (chrom, start, end, strand, biotype)
if os.path.exists(a.gtf):
    with open(a.gtf) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t', 9)
            if len(f) < 9 or f[2] != 'gene':
                continue
            m = re.search(r'gene_name "([^"]+)"', f[8])
            t = re.search(r'gene_(?:bio)?type "([^"]+)"', f[8])
            if m:
                genes[m.group(1)] = (f[0], int(f[3]) - 1, int(f[4]), f[6], t.group(1) if t else '')
else:
    note('GTF not found: %s  (S1, gene rows of S2 and the S7 orientation are skipped)' % a.gtf)

if 'S1' not in SKIP and genes:
    head('S1  Genes on %s:%d-%d (GTF gene records; 0-based start)' % ((CHROM,) + GENE_WIN))
    rows = sorted([(g[1], n, g[1], g[2], g[3], g[4]) for n, g in genes.items()
                   if g[0] == CHROM and g[2] > GENE_WIN[0] and g[1] < GENE_WIN[1]])
    table('S1_genes', ['gene', 'start', 'end', 'strand', 'biotype'], [r[1:] for r in rows])
    if 'Ephb6' in genes:
        e = genes['Ephb6']
        print('\n  Ephb6: %s:%d-%d, strand %s.  The DP-higher block ends at 41,602,600, i.e. %d bp'
              ' upstream of the annotated Ephb6 start.' % (e[0], e[1], e[2], e[3], e[1] - 41602600))

# ------------------------------------------------------- S2 regions x tracks
regions = list(REGIONS)
for g in GENES_OF_INTEREST:
    if g in genes:
        regions.append(('gene:' + g,) + genes[g][1:3] + (genes[g][0],))
regions = [r if len(r) == 4 else r + (CHROM,) for r in regions]

if 'S2' not in SKIP:
    head('S2  Signal per sample over named regions: mean, and fold over the chromosome mean')
    rows = []
    for name, s, e, chrom in regions:
        for samp, cond, bws in samples:
            r = [name, samp]
            for p in bws:
                m, c = bw_mean(p, s, e, chrom), chr_mean(p, chrom)
                r += [m, (m / c) if c and c == c else float('nan')]
            rows.append(r)
    hdr = ['region', 'sample']
    for t in TRACKS:
        hdr += [t, t + '_fold']
    table('S2_region_signal', hdr, rows)
    if a.extra_bw:
        print('\n  extra BigWigs:')
        rows = []
        for item in a.extra_bw:
            lab, p = item.split('=', 1)
            for name, s, e, chrom in regions:
                m, c = bw_mean(p, s, e, chrom), chr_mean(p, chrom)
                rows.append([lab, name, m, (m / c) if c and c == c else float('nan')])
        table('S2_extra', ['label', 'region', 'mean', 'fold'], rows)

# ------------------------------------------------------- S3 RNA 1 kb profile
if 'S3' not in SKIP:
    s0, e0, step = PROFILE
    head('S3  RNA per 1 kb, %s:%d-%d (fold over the chromosome mean; + strand then - strand)'
         % (CHROM, s0, e0))
    print('  landmarks: CBE3 41,556,571 | Trbv31 41,557,590-41,558,435 | block 41,566,000-41,602,600'
          ' | 5\'Ephb6 CBE 41,604,487' + (' | Ephb6 %d-%d (%s)' % genes['Ephb6'][1:4]
                                           if 'Ephb6' in genes else ''))
    tracks = [(samp + ' +', bws[1]) for samp, _, bws in samples] + \
             [(samp + ' -', bws[2]) for samp, _, bws in samples] + \
             [tuple(x.split('=', 1)) for x in a.extra_bw]
    rows = []
    for st in range(s0, e0, step):
        r = [st]
        for _, p in tracks:
            c = chr_mean(p)
            m = bw_mean(p, st, st + step)
            r.append(round(m / c, 2) if c and c == c else float('nan'))
        rows.append(r)
    table('S3_rna_profile', ['start'] + [t[0] for t in tracks], rows)

# ------------------------------------------------------------- S4 CBE sites
if 'S4' not in SKIP:
    head('S4  CTCF and cohesin at CTCF-binding elements (+/-250 bp; fold over the chromosome mean)')
    want = ["5'PC_CBE", 'CBE_1', 'CBE_2', 'CBE_3', "5'Ephb6_CBE", "3'Trpv6_CBE", 'V1_CBE']
    sites = []
    if os.path.exists(a.cbe):
        for line in open(a.cbe):
            f = line.split()
            if len(f) >= 4 and f[3] in want:
                sites.append((f[3], (int(f[1]) + int(f[2])) // 2))
    else:
        note('CBE bed not found: %s' % a.cbe)
    sites.sort(key=lambda x: x[1])
    rows = []
    for nm, mid in sites:
        for samp, cond, bws in samples:
            r = [nm, mid, samp]
            for k in (3, 4):
                c = chr_mean(bws[k])
                m = bw_mean(bws[k], mid - 250, mid + 250)
                r.append((m / c) if c and c == c else float('nan'))
            rows.append(r)
    table('S4_cbe_occupancy', ['site', 'pos', 'sample', 'CTCF_fold', 'Cohesin_fold'], rows)

# -------------------------------------------------------------- S5 insulation
if 'S5' not in SKIP:
    head('S5  Insulation (HiCExplorer TAD-separation score) %s:%d-%d' % ((CHROM,) + INSUL_WIN))
    print('  Lower = stronger boundary.  Value shown is the mean over the window sizes in the .bm.')
    for res in (10000, 25000):
        per, bins = {}, set()
        for cond, d in hic.items():
            p = d['insul'].replace('{res}', str(res))
            if not p or not os.path.exists(p):
                continue
            vals = {}
            for line in open(p):
                if line.startswith(('#', 'track', 'browser')):
                    continue
                f = line.split()
                if len(f) < 4 or f[0] != CHROM:
                    continue
                st = int(f[1])
                if INSUL_WIN[0] <= st < INSUL_WIN[1]:
                    try:
                        vals[st] = float(np.mean([float(x) for x in f[3:]]))
                    except ValueError:
                        continue
            if vals:
                per[cond] = vals
                bins |= set(vals)
        if not per:
            note('no insulation files found at %d bp' % res)
            continue
        print('\n  resolution %d bp' % res)
        conds = list(per)
        rows = [[b] + [per[c].get(b, float('nan')) for c in conds] for b in sorted(bins)]
        table('S5_insulation_%d' % res, ['bin_start'] + conds, rows)
        rows = []
        for c in conds:
            near = dict((b, v) for b, v in per[c].items() if 41475000 <= b <= 41600000)
            if near:
                b = min(near, key=lambda k: near[k])
                allv = np.array(list(per[c].values()))
                rows.append([c, b, near[b], float(np.median(allv)), near[b] - float(np.median(allv))])
        print('\n  deepest point within 41.475-41.600 Mb, against the window median:')
        table('S5_minimum_%d' % res, ['condition', 'min_bin', 'min_score', 'window_median', 'depth'],
              rows)

# -------------------------------------------------- S6 contact-map boundaries
if 'S6' not in SKIP:
    head('S6  Boundary strength and Ebeta contact asymmetry from the contact maps (10 kb)')
    try:
        import cooler
    except ImportError:
        cooler = None
        note('cooler not importable in this environment; S6 skipped')
    if cooler is not None:
        res = 10000
        lo, hi = 41000000, 41900000
        SPLITS = [("5'PC (RC 5-prime side)", 41505538), ('CBE3 (RC 3-prime side)', 41556571),
                  ('control inside Vb cluster', 41165000), ("5'Ephb6 CBE", 41604487)]
        FLANK = 100000
        print('  boundary strength = mean contact within each 100 kb flank / mean contact across the')
        print('  split, same geometry in every condition; 1 = no boundary, larger = stronger.')
        rows, rows2 = [], []
        for cond, d in hic.items():
            p = d['cool'].replace('{res}', str(res))
            if not os.path.exists(p):
                note('missing cool: %s' % p)
                continue
            c = cooler.Cooler(p)
            try:
                m = c.matrix(balance=True).fetch('%s:%d-%d' % (CHROM, lo, hi))
            except Exception:
                m = c.matrix(balance=False).fetch('%s:%d-%d' % (CHROM, lo, hi))
                note('%s: no balancing weights, raw counts used' % cond)
            m = np.nan_to_num(np.asarray(m, dtype=float))

            def ix(pos):
                return int((pos - lo) // res)
            r = [cond]
            for _, pos in SPLITS:
                k, w = ix(pos), FLANK // res
                A = slice(k - w, k)
                B = slice(k + 1, k + 1 + w)
                intra = []
                for S in (A, B):
                    sub = m[S, S]
                    iu = np.triu_indices(sub.shape[0], k=1)
                    intra.append(sub[iu].mean())
                inter = m[A, B].mean()
                # distance-match: compare inter with intra at the same mean separation is not
                # possible inside 100 kb flanks, so the ratio is only comparable ACROSS conditions.
                r.append(float(np.mean(intra) / inter) if inter > 0 else float('nan'))
            rows.append(r)
            eb = ix(41555000)
            three = m[eb, ix(41600000):ix(41630000)].mean()      # Ephb6 side, 45-75 kb away
            five = m[eb, ix(41480000):ix(41510000)].mean()       # 5'PC side, 45-75 kb away
            rows2.append([cond, three, five, (three / five) if five > 0 else float('nan')])
        table('S6_boundary_strength', ['condition'] + [s[0] for s in SPLITS], rows)
        print('\n  Ebeta bin (41.55-41.56 Mb) contact with the Ephb6 side (41.60-41.63) against the')
        print('  distance-matched 5-prime side (41.48-41.51):')
        table('S6_ebeta_asymmetry', ['condition', 'to_Ephb6_side', 'to_5prime_side', 'ratio_3p_over_5p'],
              rows2)

# ------------------------------------------------------------ S7 compartments
if 'S7' not in SKIP:
    head('S7  Compartment PC1, oriented by gene density (positive = A)')
    for res in (100000, 250000, 500000):
        per = {}
        orient = {}
        for cond, d in hic.items():
            p = d['pca1'].replace('{res}', str(res))
            if not p or not os.path.exists(p):
                continue
            b = bw_open(p)
            if b is None or CHROM not in b.chroms():
                continue
            n = b.chroms()[CHROM]
            nb = n // res
            pc = np.array([np.nan_to_num(b.stats(CHROM, i * res, (i + 1) * res, type='mean',
                                                  exact=True)[0] or 0.0) for i in range(nb)])
            sign, rho = 1.0, float('nan')
            if genes:
                dens = np.zeros(nb)
                for g in genes.values():
                    if g[0] == CHROM and g[4] == 'protein_coding':
                        k = (g[1] if g[3] == '+' else g[2]) // res
                        if k < nb:
                            dens[k] += 1
                ok = pc != 0
                if ok.sum() > 10:
                    ra = np.argsort(np.argsort(pc[ok])).astype(float)
                    rb = np.argsort(np.argsort(dens[ok])).astype(float)
                    rho = float(np.corrcoef(ra, rb)[0, 1])
                    sign = -1.0 if rho < 0 else 1.0
            orient[cond] = rho
            per[cond] = dict((i * res, sign * pc[i]) for i in range(nb)
                             if PC1_WIN[0] <= i * res < PC1_WIN[1])
        if not per:
            note('no PC1 BigWigs found at %d bp' % res)
            continue
        print('\n  resolution %d bp;  rho(PC1, gene density) before orientation: %s'
              % (res, ', '.join('%s %.2f' % kv for kv in orient.items())))
        conds = list(per)
        bins = sorted(set().union(*[set(v) for v in per.values()]))

        def lab(b):
            out = []
            for nm, s, e in (('Trbv1', 40880000, 40905000), ('Vb', 41040000, 41290000),
                             ('RC', 41500000, 41562000), ('Ephb6', 41605000, 41621000)):
                if b < e and b + res > s:
                    out.append(nm)
            return '+'.join(out)
        rows = [[b, lab(b)] + [per[c].get(b, float('nan')) for c in conds] for b in bins]
        table('S7_pc1_%d' % res, ['bin_start', 'covers'] + conds, rows)

if a.tsv_dir:
    os.makedirs(a.tsv_dir, exist_ok=True)
    for name, (hdr, rows) in TABLES.items():
        with open(os.path.join(a.tsv_dir, name + '.tsv'), 'w') as fh:
            fh.write('\t'.join(hdr) + '\n')
            for r in rows:
                fh.write('\t'.join(('%.6g' % v) if isinstance(v, float) else str(v) for v in r) + '\n')
    print('\nTSV copies written to %s/' % a.tsv_dir)
