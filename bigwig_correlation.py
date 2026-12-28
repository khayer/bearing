#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : bigwig_correlation.py
# Version  : 1.2.0
# Date     : 2026-12-28 (1.2.0: --autosomes keeps chr1-19 only; a
#            <prefix>.chromstats.npz with per-chromosome rank sums and
#            cross-products is written, from which sample_grouping.py makes
#            chromosome-bootstrap intervals; 1.1.0: --qcat-results correlates the per-track
#            BEARING SCORES of a finished run instead of the input BigWigs;
#            1.0.1: relative BigWig paths resolve against --base-dir)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Correlation of the input BigWigs of a BEARING sample sheet with each
# other, before any scoring: do the tracks group by assay or by condition?
#
# Reads the sheet (columns sample, condition, bw; bw = comma-separated
# BigWig paths in panel order; relative paths as in the pipeline, see resolve), takes the mean signal
# in fixed windows over chr1-19 and chrX (chr1-19 only with --autosomes;
# absolute value, so the minus-strand
# RNA track counts as signal), drops windows that are zero in every track,
# and writes
#   <prefix>.spearman.tsv   Spearman correlation, all tracks against all
#   <prefix>.pearson_log1p.tsv  Pearson correlation of log1p(signal)
#   <prefix>.summary.txt    the numbers to quote (see below)
#   <prefix>.heatmap.pdf / .png  clustered Spearman heatmap with two colour
#                           bars (assay, condition)
#   <prefix>.chromstats.npz per chromosome: number of windows, sum of the
#                           (genome-wide) ranks of every track and their
#                           cross-product matrix; the Spearman matrix of any
#                           set of chromosomes follows from these sums
# Summary: mean correlation of track pairs by kind (same assay and same
# condition = replicates; same assay, other condition; other assay, same
# sample or condition; other assay, other condition), the nearest neighbour
# of every track, and how well a cut of the clustering tree matches assay
# and condition (adjusted Rand index; 1 = identical grouping, 0 = chance).
#
# With --qcat-results FOLDER the same is done for the SCORES of a run: for
# every sample of FOLDER/samples.qcat.tsv the per-track scores of
# FOLDER/<sample>.qcat.bgz are summed per window (bins without a score count
# as 0), so "tracks" are then score tracks. Use the same --tracks and
# --bin-size to compare with the BigWig version. Spearman does not change
# under a monotone transform, so a log transform of the RNA BigWigs leaves the
# BigWig correlations as they are; it changes the scores.
#
# Window means come from the BigWig zoom levels by default (fast, little
# disk reading; approximate). --exact reads the full-resolution data.
# Needs pyBigWig, numpy, scipy, matplotlib. Reads only; writes only --out.
# ASCII-only source.
#
# Usage:
#   python3 bigwig_correlation.py --sheet workflow/config/samples.tsv \
#       --base-dir /mnt/isilon/bassing_lab/integration_paper/bearing \
#       --chrom-sizes workflow/resources/mm10.chrom.sizes \
#       --tracks "ATAC,RNAseq +,RNAseq -,CTCF,Cohesin,H3K27ac" \
#       --out bigwig_corr/production
import argparse
import os
import sys
from collections import Counter

import numpy as np


def resolve(p, sheet_dir, base_dir):
    """Relative BigWig paths: --base-dir if given (use the data_dir of the
    workflow config, as the Snakefile does). Without it: the folder two
    levels above the sheet (the repo root for workflow/config/samples.tsv,
    which is the usual data_dir), then one level above, then the sheet's
    own folder; the first that holds the file is used."""
    if os.path.isabs(p):
        return p
    up = os.path.dirname(sheet_dir)
    tries = [base_dir] if base_dir else [os.path.dirname(up), up, sheet_dir]
    for b in tries:
        c = os.path.normpath(os.path.join(b, p))
        if os.path.exists(c):
            return c
    return os.path.normpath(os.path.join(tries[0], p))


def read_sheet(path, base_dir=None):
    rows = []
    base = os.path.dirname(os.path.abspath(path))
    header = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split("\t")
            if header is None:
                header = {h: i for i, h in enumerate(f)}
                for need in ("sample", "condition", "bw"):
                    if need not in header:
                        sys.exit("sheet has no column %r" % need)
                continue
            get = lambda k: f[header[k]].strip() if header[k] < len(f) else ""
            if not get("sample") or not get("bw") or not get("condition"):
                continue                      # Hi-C-only rows
            bws = [p.strip() for p in get("bw").split(",") if p.strip()]
            bws = [resolve(p, base, base_dir) for p in bws]
            rows.append((get("sample"), get("condition"), bws))
    return rows


def read_chroms(path, keep):
    out = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2 and f[0] in keep:
                out.append((f[0], int(f[1])))
    order = {c: i for i, c in enumerate(keep)}
    return sorted(out, key=lambda x: order[x[0]])


def track_vector(path, chroms, bin_size, exact):
    import pyBigWig
    bw = pyBigWig.open(path)
    if bw is None:
        sys.exit("cannot open %s" % path)
    have = bw.chroms()
    parts = []
    for chrom, length in chroms:
        n = length // bin_size
        if n < 1:
            continue
        if chrom not in have:
            parts.append(np.zeros(n))
            continue
        end = min(n * bin_size, have[chrom])
        nb = end // bin_size
        vals = bw.stats(chrom, 0, nb * bin_size, nBins=nb, type="mean", exact=exact)
        v = np.array([0.0 if x is None else x for x in vals], dtype=float)
        v[~np.isfinite(v)] = 0.0
        if nb < n:
            v = np.concatenate([v, np.zeros(n - nb)])
        parts.append(np.abs(v))
    bw.close()
    return np.concatenate(parts)


def read_qcat_sheet(folder):
    path = os.path.join(folder, "samples.qcat.tsv")
    if not os.path.exists(path):
        sys.exit("no samples.qcat.tsv in %s" % folder)
    rows, header = [], None
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = {h: i for i, h in enumerate(f)}
                continue
            if len(f) > max(header["sample"], header["condition"]) and f[header["sample"]]:
                s = f[header["sample"]]
                q = os.path.join(folder, s + ".qcat.bgz")
                if not os.path.exists(q):
                    sys.exit("missing score file: %s" % q)
                rows.append((s, f[header["condition"]], q))
    return rows


PAIR = None


def qcat_matrix(args):
    """Per-track scores of one qcat summed per window: array [windows, tracks]."""
    import gzip
    import re
    path, chroms, bin_size, n_tracks = args
    pair = re.compile(r"\[(-?[0-9.eE+-]+),\s*(\d+)\]")
    offset, start = {}, 0
    for chrom, length in chroms:
        n = length // bin_size
        if n >= 1:
            offset[chrom] = (start, n)
            start += n
    out = np.zeros((start, n_tracks), dtype=np.float64)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 3)
            if len(f) < 4 or f[0] not in offset:
                continue
            o, n = offset[f[0]]
            w = int(f[1]) // bin_size
            if w >= n:
                continue
            i = f[3].find("qcat:")
            if i < 0:
                i = f[3].find('"qcat"')
                if i < 0:
                    continue
            j = f[3].find(",raw:", i)
            for sc, tr in pair.findall(f[3][i:j] if j >= 0 else f[3][i:]):
                t = int(tr) - 1
                if 0 <= t < n_tracks:
                    out[o + w, t] += float(sc)
    return out


def rank_columns(x):
    from scipy.stats import rankdata
    return np.column_stack([rankdata(x[:, j]) for j in range(x.shape[1])])


def adjusted_rand(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    n = len(a)
    comb = lambda k: k * (k - 1) / 2.0
    pairs = Counter(zip(a.tolist(), b.tolist()))
    s_ab = sum(comb(v) for v in pairs.values())
    s_a = sum(comb(v) for v in Counter(a.tolist()).values())
    s_b = sum(comb(v) for v in Counter(b.tolist()).values())
    exp = s_a * s_b / comb(n)
    mx = 0.5 * (s_a + s_b)
    return float("nan") if mx == exp else (s_ab - exp) / (mx - exp)


def write_matrix(path, labels, m):
    with open(path, "w") as fh:
        fh.write("track\t" + "\t".join(labels) + "\n")
        for lab, row in zip(labels, m):
            fh.write(lab + "\t" + "\t".join("%.4f" % v for v in row) + "\n")


def main():
    ap = argparse.ArgumentParser(description="Correlation of the input BigWigs of a BEARING sample sheet")
    ap.add_argument("--sheet", default=None, help="sample sheet with a bw column (input BigWigs)")
    ap.add_argument("--qcat-results", default=None,
                    help="results folder of a finished run: correlate its per-track scores instead")
    ap.add_argument("--jobs", type=int, default=4, help="score files read in parallel (default 4)")
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--tracks", default="ATAC,RNAseq +,RNAseq -,CTCF,Cohesin,H3K27ac",
                    help="track names in panel order, comma-separated")
    ap.add_argument("--base-dir", default=None,
                    help="folder that relative BigWig paths of the sheet start from: data_dir of "
                         "the workflow config (default: tried two and one level above the sheet)")
    ap.add_argument("--bin-size", type=int, default=5000)
    ap.add_argument("--exact", action="store_true", help="read full-resolution data (slower)")
    ap.add_argument("--autosomes", action="store_true",
                    help="chr1-19 only (default: chr1-19 and chrX, as in 1.0.x / 1.1.0)")
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args()

    names = [t.strip() for t in a.tracks.split(",")]
    if bool(a.sheet) == bool(a.qcat_results):
        sys.exit("give exactly one of --sheet and --qcat-results")
    what = "BEARING scores" if a.qcat_results else "Input BigWigs"
    keep = ["chr%d" % i for i in range(1, 20)] + ([] if a.autosomes else ["chrX"])
    chrom_text = "chr1-19" if a.autosomes else "chr1-19 and chrX"
    chroms = read_chroms(a.chrom_sizes, keep)
    if not chroms:
        sys.exit("no chr1-19 / chrX in the chrom sizes file")

    labels, assay, cond, sample, files = [], [], [], [], []
    if a.qcat_results:
        qrows = read_qcat_sheet(a.qcat_results)
        for s, c, _ in qrows:
            for nm in names:
                labels.append("%s | %s" % (s, nm))
                assay.append(nm)
                cond.append(c)
                sample.append(s)
        rows = qrows
    else:
        rows = read_sheet(a.sheet, a.base_dir)
    if not rows:
        sys.exit("no sample rows")
    for s, c, bws in ([] if a.qcat_results else rows):
        if len(bws) != len(names):
            sys.exit("%s: %d BigWigs but %d track names" % (s, len(bws), len(names)))
        for nm, p in zip(names, bws):
            if not os.path.exists(p):
                sys.exit("missing BigWig: %s" % p)
            labels.append("%s | %s" % (s, nm))
            assay.append(nm)
            cond.append(c)
            sample.append(s)
            files.append(p)
    n = len(labels)
    how = "scores summed per window" if a.qcat_results else ("exact means" if a.exact else "zoom-level means")
    print("%s: %d tracks, %d samples, window %d bp, %s" % (what, n, len(rows), a.bin_size, how), flush=True)
    if a.qcat_results:
        import multiprocessing as mp
        jobs = [(q, chroms, a.bin_size, len(names)) for _, _, q in rows]
        with mp.Pool(max(1, min(a.jobs, len(jobs)))) as pool:
            mats = []
            for k, m in enumerate(pool.imap(qcat_matrix, jobs)):
                mats.append(m)
                print("  read %2d/%d %s" % (k + 1, len(jobs), os.path.basename(jobs[k][0])), flush=True)
        x = np.column_stack(mats)
    else:
        cols = []
        for k, p in enumerate(files):
            cols.append(track_vector(p, chroms, a.bin_size, a.exact))
            print("  read %2d/%d %s" % (k + 1, n, os.path.basename(p)), flush=True)
        x = np.column_stack(cols)
    chrom_names = [c for c, length in chroms if length // a.bin_size >= 1]
    chrom_id = np.concatenate([np.full(length // a.bin_size, k, dtype=np.int32)
                               for k, (c, length) in enumerate(
                                   [(c, l) for c, l in chroms if l // a.bin_size >= 1])])
    if len(chrom_id) != x.shape[0]:
        sys.exit("internal error: %d windows but %d chromosome labels" % (x.shape[0], len(chrom_id)))
    nz = (x != 0).any(axis=1)
    x = x[nz]
    chrom_id = chrom_id[nz]
    frac_nonzero = (x != 0).mean(axis=0)
    constant = [labels[j] for j in range(n) if np.ptp(x[:, j]) == 0]
    if constant:
        sys.exit("track(s) without any signal: " + "; ".join(constant))

    ranks = rank_columns(x)
    spear = np.corrcoef(ranks, rowvar=False)
    pear = np.corrcoef(np.log1p(np.abs(x)), rowvar=False)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    write_matrix(a.out + ".spearman.tsv", labels, spear)
    write_matrix(a.out + ".pearson_log1p.tsv", labels, pear)
    # per-chromosome sufficient statistics of the genome-wide ranks (1.2.0)
    cs_n, cs_sum, cs_cross = [], [], []
    for k in range(len(chrom_names)):
        rk = ranks[chrom_id == k]
        cs_n.append(rk.shape[0])
        cs_sum.append(rk.sum(axis=0))
        cs_cross.append(rk.T @ rk)
    np.savez(a.out + ".chromstats.npz", labels=np.array(labels), chroms=np.array(chrom_names),
             n=np.array(cs_n, dtype=np.int64), sums=np.array(cs_sum), cross=np.array(cs_cross),
             what=np.array(what), bin_size=np.array(a.bin_size))
    del ranks

    from scipy.cluster.hierarchy import linkage, fcluster, leaves_list
    from scipy.spatial.distance import squareform
    d = 1.0 - spear
    np.fill_diagonal(d, 0.0)
    d = (d + d.T) / 2.0
    z = linkage(squareform(d, checks=False), method="average")
    order = leaves_list(z)

    assay_set = list(dict.fromkeys(assay))
    cond_set = list(dict.fromkeys(cond))
    a_id = [assay_set.index(v) for v in assay]
    c_id = [cond_set.index(v) for v in cond]
    ari_assay = adjusted_rand(fcluster(z, len(assay_set), "maxclust"), a_id)
    ari_cond = adjusted_rand(fcluster(z, len(cond_set), "maxclust"), c_id)

    kinds = {"same assay, same condition (replicates)": [], "same assay, other condition": [],
             "other assay, same sample": [], "other assay, same condition (other replicate)": [],
             "other assay, other condition": []}
    for i in range(n):
        for j in range(i + 1, n):
            if assay[i] == assay[j]:
                k = "same assay, same condition (replicates)" if cond[i] == cond[j] else "same assay, other condition"
            elif sample[i] == sample[j]:
                k = "other assay, same sample"
            elif cond[i] == cond[j]:
                k = "other assay, same condition (other replicate)"
            else:
                k = "other assay, other condition"
            kinds[k].append(spear[i, j])

    nn_same_assay = nn_same_cond = 0
    nn_lines = []
    for i in range(n):
        r = spear[i].copy()
        r[i] = -np.inf
        j = int(np.argmax(r))
        nn_same_assay += assay[i] == assay[j]
        nn_same_cond += cond[i] == cond[j]
        nn_lines.append("%s\t%s\t%.3f\t%s\t%s" % (labels[i], labels[j], spear[i, j],
                                                  "yes" if assay[i] == assay[j] else "no",
                                                  "yes" if cond[i] == cond[j] else "no"))

    with open(a.out + ".summary.txt", "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("bigwig_correlation.py 1.2.0   %s" % what)
        w("source: %s" % os.path.abspath(a.qcat_results or a.sheet))
        w("tracks: %d (%d samples x %d assays); window %d bp; %s; %s" % (
            n, len(rows), len(names), a.bin_size, how, chrom_text))
        w("windows used (nonzero in at least one track): %d of %d" % (int(nz.sum()), len(nz)))
        w()
        w("Spearman correlation of track pairs, by kind of pair")
        w("kind\tpairs\tmean\tmedian\tmin\tmax")
        for k, v in kinds.items():
            if v:
                w("%s\t%d\t%.3f\t%.3f\t%.3f\t%.3f" % (k, len(v), np.mean(v), np.median(v), np.min(v), np.max(v)))
        w()
        w("Nearest neighbour (highest Spearman) of each track")
        w("same assay: %d of %d; same condition: %d of %d" % (nn_same_assay, n, nn_same_cond, n))
        w()
        w("Average-linkage tree on 1 - Spearman, cut into as many groups as there are assays / conditions")
        w("adjusted Rand index against assay (%d groups): %.3f" % (len(assay_set), ari_assay))
        w("adjusted Rand index against condition (%d groups): %.3f" % (len(cond_set), ari_cond))
        w("(1 = the tree groups reproduce the labels, 0 = no better than chance)")
        w()
        w("Mean Spearman within assay, over conditions (replicate pairs excluded) / replicate pairs")
        for nm in assay_set:
            idx = [i for i in range(n) if assay[i] == nm]
            oth = [spear[i, j] for i in idx for j in idx if i < j and cond[i] != cond[j]]
            rep = [spear[i, j] for i in idx for j in idx if i < j and cond[i] == cond[j]]
            w("%s\t%.3f\t%.3f" % (nm, np.mean(oth) if oth else float("nan"), np.mean(rep) if rep else float("nan")))
        w()
        w("Fraction of used windows with signal, per track")
        for lab, v in zip(labels, frac_nonzero):
            w("%s\t%.3f" % (lab, v))
        w()
        w("track\tnearest neighbour\tSpearman\tsame assay\tsame condition")
        for ln in nn_lines:
            w(ln)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    pal_a = ["#7b3294", "#4393c3", "#053061", "#d6604d", "#67001f", "#1b7837", "#999999", "#b8860b"]
    pal_c = ["#000000", "#e69f00", "#56b4e9", "#009e73", "#cc79a7", "#d55e00", "#0072b2", "#f0e442"]
    m = spear[np.ix_(order, order)]
    size = max(8.0, 0.2 * n + 3.0)
    fig = plt.figure(figsize=(size + 2.2, size))
    gs = fig.add_gridspec(1, 4, width_ratios=[0.03, 0.03, 1.0, 0.04], wspace=0.03,
                          left=0.03, right=0.86, top=0.93, bottom=0.26)
    for k, (ids, pal) in enumerate(((a_id, pal_a), (c_id, pal_c))):
        ax = fig.add_subplot(gs[0, k])
        col = np.array([[matplotlib.colors.to_rgb(pal[ids[i] % len(pal)])] for i in order])
        ax.imshow(col, aspect="auto", interpolation="nearest")
        ax.set_xticks([0])
        ax.set_xticklabels([["assay", "condition"][k]], rotation=90, fontsize=8)
        ax.set_yticks([])
    ax = fig.add_subplot(gs[0, 2])
    im = ax.imshow(m, vmin=min(0.0, float(m.min())), vmax=1.0, cmap="viridis", aspect="auto", interpolation="nearest")
    ax.set_xticks(range(n))
    ax.set_xticklabels([labels[i] for i in order], rotation=90, fontsize=6)
    ax.set_yticks(range(n))
    ax.yaxis.tick_right()
    ax.set_yticklabels([labels[i] for i in order], fontsize=6)
    ax.set_title("%s: Spearman correlation, %d bp windows (order: average-linkage clustering)"
                 % (what, a.bin_size), fontsize=10)
    cax = fig.add_axes([0.05, 0.10, 0.25, 0.015])
    fig.colorbar(im, cax=cax, orientation="horizontal").set_label("Spearman correlation", fontsize=8)
    cax.tick_params(labelsize=7)
    fig.legend(handles=[Patch(color=pal_a[i % len(pal_a)], label=v) for i, v in enumerate(assay_set)],
               title="assay", loc="lower left", bbox_to_anchor=(0.36, 0.03), fontsize=7, title_fontsize=8,
               ncol=2, frameon=False)
    fig.legend(handles=[Patch(color=pal_c[i % len(pal_c)], label=v) for i, v in enumerate(cond_set)],
               title="condition", loc="lower left", bbox_to_anchor=(0.62, 0.03), fontsize=7, title_fontsize=8,
               ncol=2, frameon=False)
    fig.savefig(a.out + ".heatmap.pdf")
    fig.savefig(a.out + ".heatmap.png", dpi=200)
    print(open(a.out + ".summary.txt").read().split("Fraction of used windows")[0])
    print("wrote %s.{spearman.tsv,pearson_log1p.tsv,summary.txt,heatmap.pdf,heatmap.png}" % a.out)


if __name__ == "__main__":
    main()
