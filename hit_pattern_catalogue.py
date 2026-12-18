#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# File:     hit_pattern_catalogue.py
# Authors:  Katharina E. Hayer (Nina) and Claude (co-created)
# Version:  1.4.0
# Date:     2026-12-18
# Purpose:  Catalogue of pattern types among BEARING differential hits.
#           (1) Top-N cutouts per LEAD TRACK from all tested bins, sorted by
#               p-value, plotted whether or not anything is significant.
#           (2) Hits merged into regions, clustered on the per-track
#               differential profile of the anchor bin +- FLANK bins, with
#               counts per class (single-track, mixed, unassigned) and
#               top-N cutouts per cluster.
# Input:    <run>/pvalue/diff_A_vs_B.stats.tsv (bearing_pvalue.py --diff).
#           Every row is a tested bin; a window bin missing from the table
#           was below the testing floor and is drawn as zero on grey.
# 1.1.0:    optional input signal under each cutout: with --samples-tsv the
#           BigWig bin means of one replicate per condition are drawn as two
#           small heat maps (rows = tracks, columns = the window bins). Each
#           track row is scaled to its maximum over BOTH conditions in that
#           window, so the two conditions are comparable within a track.
# 1.2.0:    optional nearest gene from a GTF (--gtf): every cutout title and
#           every row of the output tables says whether the anchor bin lies
#           in a gene or how far upstream / downstream of the nearest one
#           (relative to that gene's strand), plus the signed distance to
#           its TSS (negative = upstream). Cluster summary gains the share
#           of regions in a gene and within 1 kb of a TSS.
# 1.3.0:    with --gtf a gene track is drawn under each cutout, on the same
#           x axis: gene span as a line with strand arrows, exons as boxes
#           (up to three genes). If no gene overlaps the window, the row
#           points to the nearest gene and gives the distance.
# 1.4.0:    reads the stats tables of the independent-scoring runs as well
#           (bearing_swap_pvalue.py: columns kl_<track name>, every bin
#           tested, about ten million rows): track names are taken from the
#           column names, the table is read with less memory, and
#           --cap-mode random draws the capped regions at random, which is
#           the better choice when many p-values are tied.
# Needs:    numpy, pandas, matplotlib, scipy; pyBigWig for the signal rows; scikit-learn >= 1.3 or the
#           hdbscan package for HDBSCAN (otherwise k-means fallback).
# ---------------------------------------------------------------------------
"""Pattern catalogue of BEARING differential hits (cutouts + clustering)."""

import argparse
import gzip
import math
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpecFromSubplotSpec
from matplotlib.patches import Patch

VERSION = "1.4.0"
DEF_NAMES = "ATAC,RNA+,RNA-,CTCF,Cohesin,H3K27ac"
DEF_COLORS = "#be92e0,#6495ed,#1a3a8f,#ff2200,#8b0000,#00e676"
REQUIRED = ["chrom", "start", "end", "bearing_score_tested", "pval",
            "pval_adj_bh"]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stats", required=True, help="diff_A_vs_B.stats.tsv")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--label", default="", help="comparison label for titles")
    ap.add_argument("--names", default=DEF_NAMES,
                    help="track names in kl_1..kl_N order")
    ap.add_argument("--colors", default=DEF_COLORS)
    ap.add_argument("--sets", default="bh,nominal",
                    help="hit sets to cluster: bh, nominal (comma list)")
    ap.add_argument("--p-nominal", type=float, default=0.05)
    ap.add_argument("--merge-gap", type=int, default=1000,
                    help="merge hit bins closer than this (bp)")
    ap.add_argument("--flank", type=int, default=3, help="bins each side")
    ap.add_argument("--top", type=int, default=10, help="cutouts per group")
    ap.add_argument("--method", default="auto",
                    choices=["auto", "hdbscan", "kmeans"])
    ap.add_argument("--min-cluster-size", type=int, default=25)
    ap.add_argument("--k", type=int, default=8, help="k for k-means")
    ap.add_argument("--min-cos", type=float, default=0.5,
                    help="k-means only: below this cosine to the centroid "
                         "a region is left unassigned")
    ap.add_argument("--lead-share", type=float, default=0.6,
                    help="share of one track for a single-track cluster")
    ap.add_argument("--max-regions", type=int, default=20000,
                    help="cluster at most this many regions (lowest p first)")
    ap.add_argument("--cap-mode", default="lowest_p",
                    choices=["lowest_p", "random"],
                    help="which regions to keep above --max-regions")
    ap.add_argument("--max-cluster-pages", type=int, default=30)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--samples-tsv", default="",
                    help="sample sheet with a 'bw' column (comma-separated "
                         "BigWigs in panel order); switches the signal rows on")
    ap.add_argument("--base-dir", default=".",
                    help="directory the relative BigWig paths resolve against")
    ap.add_argument("--cond-a", default="", help="first condition (default: "
                    "from the stats file name diff_A_vs_B)")
    ap.add_argument("--cond-b", default="")
    ap.add_argument("--rep", default="1", help="replicate shown (default 1)")
    ap.add_argument("--gtf", default="", help="GTF for the nearest-gene "
                    "annotation (plain or .gz)")
    ap.add_argument("--gtf-biotypes", default="",
                    help="comma list of gene types to keep, e.g. "
                         "protein_coding (default: all genes)")
    return ap.parse_args()


def load_stats(path, names_arg):
    head = list(pd.read_csv(path, sep="\t", nrows=0).columns)
    miss = [c for c in REQUIRED if c not in head]
    sig_cols = [c for c in head if c.startswith("significant_fdr")]
    if miss or not sig_cols:
        sys.exit("stats table lacks columns: %s"
                 % ", ".join(miss + ([] if sig_cols else ["significant_fdr*"])))
    kl_cols = [c for c in head if c.startswith("kl_")]
    if all(c[3:].isdigit() for c in kl_cols):
        kl_cols = sorted(kl_cols, key=lambda c: int(c[3:]))
        names = [x.strip() for x in names_arg.split(",")]
        if len(kl_cols) != len(names):
            sys.exit("%d kl_ columns but %d track names; pass --names"
                     % (len(kl_cols), len(names)))
    else:
        names = [c[3:] for c in kl_cols]
        print("track names from the table: %s" % ", ".join(names))
    dtypes = {c: "float32" for c in kl_cols}
    dtypes["chrom"] = "category"
    df = pd.read_csv(path, sep="\t", usecols=REQUIRED + sig_cols[:1] + kl_cols,
                     dtype=dtypes)
    df = df.reset_index(drop=True)
    sig = df[sig_cols[0]].astype(str).str.strip().str.lower()
    df["is_bh"] = sig.isin(["1", "1.0", "true", "yes"])
    kl = df[kl_cols].to_numpy(dtype=np.float32)
    kl[~np.isfinite(kl)] = 0.0
    df = df.drop(columns=kl_cols + sig_cols[:1])
    df["lead"] = np.argmax(np.abs(kl), axis=1).astype(np.int8)
    return df, kl, names


def build_lookup(df):
    """chrom -> (sorted bin starts, row index in the same order)."""
    lut = {}
    starts = df["start"].to_numpy()
    groups = df.groupby("chrom", sort=False, observed=True).indices
    for chrom, idx in groups.items():
        s = starts[idx]
        order = np.argsort(s, kind="stable")
        lut[str(chrom)] = (s[order], idx[order])
    return lut


def window(lut, kl, chrom, anchor, binsize, flank):
    """Per-track differential for the anchor bin +- flank bins."""
    n = 2 * flank + 1
    mat = np.zeros((n, kl.shape[1]))
    tested = np.zeros(n, dtype=bool)
    d = lut.get(str(chrom))
    if d is None:
        return mat, tested
    pos = anchor + np.arange(-flank, flank + 1) * binsize
    j = np.minimum(np.searchsorted(d[0], pos), len(d[0]) - 1)
    tested = d[0][j] == pos
    mat[tested] = kl[d[1][j[tested]]]
    return mat, tested


def fmt_bp(x):
    x = abs(float(x))
    if x < 1000:
        return "%d bp" % x
    if x < 1e6:
        return "%.1f kb" % (x / 1e3)
    return "%.2f Mb" % (x / 1e6)


class Genes(object):
    """Gene spans from a GTF; nearest gene to a position."""

    RE_ID = re.compile(r'gene_id "([^"]+)"')
    RE_NAME = re.compile(r'gene_name "([^"]+)"')
    RE_TYPE = re.compile(r'gene_(?:bio)?type "([^"]+)"')
    COLS = ["gene", "gene_strand", "gene_relation", "gene_distance_bp",
            "tss_distance_bp"]

    def __init__(self, path, biotypes):
        keep = set(x.strip() for x in biotypes.split(",") if x.strip())
        agg = {}
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t", 8)
                if len(f) < 9 or f[2] not in ("gene", "transcript", "exon"):
                    continue
                m = self.RE_ID.search(f[8])
                if not m or f[6] not in ("+", "-"):
                    continue
                gid = m.group(1)
                s, e = int(f[3]) - 1, int(f[4])
                g = agg.get(gid)
                if g is None:
                    nm = self.RE_NAME.search(f[8])
                    tp = self.RE_TYPE.search(f[8])
                    g = [f[0], s, e, f[6], nm.group(1) if nm else gid,
                         tp.group(1) if tp else "", set()]
                    agg[gid] = g
                else:
                    if s < g[1]:
                        g[1] = s
                    if e > g[2]:
                        g[2] = e
                if f[2] == "exon":
                    g[6].add((s, e))
        per = {}
        n = 0
        for g in agg.values():
            if keep and g[5] not in keep:
                continue
            per.setdefault(g[0], []).append(g)
            n += 1
        self.by = {}
        for chrom, gs in per.items():
            st = np.array([g[1] for g in gs])
            en = np.array([g[2] for g in gs])
            sg = np.array([1 if g[3] == "+" else -1 for g in gs])
            tss = np.where(sg > 0, st, en - 1)
            self.by[chrom] = (st, en, sg, tss, [g[4] for g in gs],
                              [sorted(g[6]) for g in gs])
        print("genes from %s: %d%s" % (os.path.basename(path), n,
              " (types: %s)" % ",".join(sorted(keep)) if keep else ""))
        if n == 0:
            sys.exit("no genes read from the GTF")

    def nearest(self, chrom, pos):
        """(name, strand, relation, distance to the gene, signed TSS distance)."""
        a = self.by.get(chrom)
        if a is None:
            return ("", "", "no_gene_on_chrom", float("nan"), float("nan"))
        st, en, sg, tss, names = a[:5]
        inside = np.flatnonzero((st <= pos) & (pos < en))
        if len(inside):
            i = inside[np.argmin(np.abs(pos - tss[inside]))]
            rel, dist = "in_gene", 0
        else:
            gap = np.where(pos < st, st - pos, pos - en + 1)
            i = int(np.argmin(gap))
            dist = int(gap[i])
            left = pos < st[i]
            rel = "upstream" if (left == (sg[i] > 0)) else "downstream"
        return (names[i], "+" if sg[i] > 0 else "-", rel, dist,
                int((pos - tss[i]) * sg[i]))

    def in_window(self, chrom, start, end, limit=3):
        """Genes overlapping [start, end): (list of gene tuples, n hidden)."""
        a = self.by.get(chrom)
        if a is None:
            return [], 0
        st, en, sg, tss, names, exons = a
        hit = np.flatnonzero((st < end) & (en > start))
        mid = (start + end) // 2
        hit = hit[np.argsort(np.abs(tss[hit] - mid))]
        out = []
        for i in hit[:limit]:
            ex = [(s, e) for s, e in exons[i] if s < end and e > start]
            out.append((names[i], "+" if sg[i] > 0 else "-", int(st[i]),
                        int(en[i]), ex))
        return out, max(len(hit) - limit, 0)

    @staticmethod
    def label(hit):
        name, strand, rel, dist, tssd = hit
        if not name:
            return "no gene on this chromosome"
        if rel == "in_gene":
            return "in %s (%s), %s from TSS" % (name, strand, fmt_bp(tssd))
        return "%s %s of %s (%s)" % (fmt_bp(dist), rel, name, strand)


class Signal(object):
    """Bin means of the input BigWigs for one replicate of two conditions."""

    def __init__(self, sheet, base_dir, cond_a, cond_b, rep, n_tracks):
        import pyBigWig
        tab = pd.read_csv(sheet, sep="\t", comment="#", dtype=str).fillna("")
        self.labels, self.handles = [], []
        for cond in (cond_a, cond_b):
            hit = tab[(tab["condition"] == cond) & (tab["replicate"] == rep)
                      & (tab["bw"] != "")]
            if len(hit) != 1:
                sys.exit("sample sheet: %d rows for condition %s replicate %s"
                         % (len(hit), cond, rep))
            paths = [x.strip() for x in hit.iloc[0]["bw"].split(",")]
            if len(paths) != n_tracks:
                sys.exit("%s: %d BigWigs, %d tracks expected"
                         % (hit.iloc[0]["sample"], len(paths), n_tracks))
            full = [os.path.normpath(os.path.join(base_dir, x)) for x in paths]
            for f in full:
                if not os.path.exists(f):
                    sys.exit("BigWig not found: %s (check --base-dir)" % f)
            self.labels.append(hit.iloc[0]["sample"])
            self.handles.append([pyBigWig.open(f) for f in full])
            print("signal rows, %s: %s" % (hit.iloc[0]["sample"],
                                           ", ".join(os.path.basename(f)
                                                     for f in full)))

    def fetch(self, chrom, anchor, binsize, flank):
        """Two arrays (bins x tracks) of absolute bin means."""
        start = anchor - flank * binsize
        n = 2 * flank + 1
        out = []
        for handles in self.handles:
            mat = np.zeros((n, len(handles)))
            for t, bw in enumerate(handles):
                size = bw.chroms().get(chrom)
                if size is None:
                    continue
                for k in range(n):
                    s = start + k * binsize
                    e = min(s + binsize, size)
                    if s < 0 or s >= e:
                        continue
                    v = bw.stats(chrom, s, e, type="mean", exact=True)[0]
                    if v is not None and np.isfinite(v):
                        mat[k, t] = abs(v)
            out.append(mat)
        return out


def tag_of(pval, is_bh, p_nominal):
    if is_bh:
        return "BH"
    if pval < p_nominal:
        return "p<%g" % p_nominal
    return "n.s."


def top_by_lead(df, kl, track, top, min_dist):
    """Lowest-p bins led by one track, at least min_dist apart."""
    sub = df[df["lead"] == track]
    if sub.empty:
        return sub, []
    strength = np.abs(kl[sub.index.to_numpy(), track])
    order = np.lexsort((-strength, sub["pval"].to_numpy()))
    picked = []
    seen = {}
    for j in order[:20000]:
        row = sub.iloc[j]
        prev = seen.setdefault(row["chrom"], [])
        if all(abs(int(row["start"]) - s) >= min_dist for s in prev):
            prev.append(int(row["start"]))
            picked.append(sub.index[j])
            if len(picked) >= top:
                break
    return sub, picked


def merge_regions(df, kl, mask, merge_gap):
    sel = df[mask].sort_values(["chrom", "start"])
    if sel.empty:
        return pd.DataFrame()
    chrom = sel["chrom"].to_numpy()
    start = sel["start"].to_numpy()
    end = sel["end"].to_numpy()
    brk = (chrom[1:] != chrom[:-1]) | ((start[1:] - end[:-1]) >= merge_gap)
    rid = np.concatenate([[0], np.cumsum(brk)])
    sel = sel.assign(rid=rid)
    sel["chrom"] = sel["chrom"].astype(str)
    g = sel.groupby("rid", sort=True)
    reg = pd.DataFrame({
        "chrom": g["chrom"].first(),
        "start": g["start"].min(),
        "end": g["end"].max(),
        "n_bins": g.size(),
        "min_pval": g["pval"].min(),
        "min_qval": g["pval_adj_bh"].min(),
        "sum_score": g["bearing_score_tested"].sum(),
        "any_bh": g["is_bh"].any(),
        "anchor_row": g["bearing_score_tested"].idxmax(),
    })
    absum = np.zeros((len(reg), kl.shape[1]))
    np.add.at(absum, rid, np.abs(kl[sel.index.to_numpy()]))
    reg["lead"] = np.argmax(absum, axis=1)
    reg["anchor_start"] = df.loc[reg["anchor_row"], "start"].to_numpy()
    reg["chrom"] = reg["chrom"].astype(str)
    return reg.reset_index(drop=True)


def run_clustering(X, args):
    """Return (labels, method); label -1 = unassigned."""
    n = X.shape[0]
    if n < max(3 * args.min_cluster_size, 30):
        return np.full(n, -1), "none (too few regions: %d)" % n
    if args.method in ("auto", "hdbscan"):
        try:
            from sklearn.cluster import HDBSCAN
            lab = HDBSCAN(min_cluster_size=args.min_cluster_size).fit_predict(X)
            return lab, "HDBSCAN (scikit-learn)"
        except ImportError:
            pass
        try:
            import hdbscan
            lab = hdbscan.HDBSCAN(
                min_cluster_size=args.min_cluster_size).fit_predict(X)
            return lab, "HDBSCAN (hdbscan package)"
        except ImportError:
            if args.method == "hdbscan":
                sys.exit("HDBSCAN not available: install scikit-learn >= 1.3 "
                         "or hdbscan, or use --method kmeans")
    from scipy.cluster.vq import kmeans2
    cent, lab = kmeans2(X, args.k, minit="++", seed=args.seed)
    norm = np.linalg.norm(cent, axis=1, keepdims=True)
    norm[norm == 0] = 1.0
    cos = np.sum(X * (cent / norm)[lab], axis=1)
    lab = lab.copy()
    lab[cos < args.min_cos] = -1
    return lab, "k-means (k=%d, unassigned below cosine %.2f)" % (
        args.k, args.min_cos)


def relabel_by_size(lab):
    ids, counts = np.unique(lab[lab >= 0], return_counts=True)
    order = ids[np.argsort(-counts)]
    mapping = {int(old): new + 1 for new, old in enumerate(order)}
    return np.array([mapping.get(int(v), 0) for v in lab])


def classify(mean_abs, mean_signed, names, lead_share):
    """Class of a cluster from its mean profile (bins x tracks)."""
    per_track = mean_abs.sum(axis=0)
    total = per_track.sum()
    if total <= 0:
        return "mixed", "none", 0.0, "0"
    groups = {}
    for t, nm in enumerate(names):
        key = "RNA" if "RNA" in nm.upper() else nm
        groups.setdefault(key, []).append(t)
    shares = {k: per_track[v].sum() / total for k, v in groups.items()}
    ranked = sorted(shares.items(), key=lambda kv: -kv[1])
    top, share = ranked[0]
    sgn = mean_signed[:, groups[top]].sum()
    direction = "+" if sgn > 0 else "-"
    if share >= lead_share:
        return "single-track", top, share, direction
    second = ranked[1][0] if len(ranked) > 1 else ""
    return "mixed", "%s + %s" % (top, second), share, direction


def draw_panel(ax, mat, tested, colors, flank, binsize, title):
    x = np.arange(-flank, flank + 1)
    for k in range(len(x)):
        if not tested[k]:
            ax.axvspan(x[k] - 0.5, x[k] + 0.5, color="#ececec", zorder=0)
    pos = np.zeros(len(x))
    neg = np.zeros(len(x))
    for t in range(mat.shape[1]):
        v = mat[:, t]
        vp = np.where(v > 0, v, 0.0)
        vn = np.where(v < 0, v, 0.0)
        ax.bar(x, vp, bottom=pos, color=colors[t], width=0.85, zorder=2)
        ax.bar(x, vn, bottom=neg, color=colors[t], width=0.85, zorder=2)
        pos += vp
        neg += vn
    ax.axhline(0, color="black", linewidth=0.6, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(["%d" % (o * binsize) for o in x], fontsize=5,
                       rotation=90)
    ax.tick_params(axis="y", labelsize=5)
    ax.set_title(title, fontsize=5.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def draw_signal(ax, sig, vmax, colors, label, show_max):
    """Heat map: rows = tracks, columns = bins; each row scaled to vmax."""
    nb, nt = sig.shape
    for t in range(nt):
        cmap = LinearSegmentedColormap.from_list("t%d" % t,
                                                 ["#ffffff", colors[t]])
        row = (sig[:, t] / vmax[t]) if vmax[t] > 0 else np.zeros(nb)
        ax.imshow(row[np.newaxis, :], cmap=cmap, vmin=0, vmax=1,
                  extent=(-0.5, nb - 0.5, t + 0.5, t - 0.5), aspect="auto",
                  interpolation="none")
        if show_max:
            ax.text(nb - 0.35, t, "%.2g" % vmax[t], fontsize=3.5,
                    va="center", ha="left", clip_on=False)
    ax.set_xlim(-0.5, nb - 0.5)
    ax.set_ylim(nt - 0.5, -0.5)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_ylabel(label, fontsize=4, rotation=0, ha="right", va="center")
    for side in ax.spines.values():
        side.set_linewidth(0.4)


def draw_genes(ax, track, anchor, binsize, flank):
    """Gene models on the bar axis scale (x = bin offset)."""
    genes, hidden, hit = track
    lo, hi = -flank - 0.5, flank + 0.5

    def to_x(pos):
        return (pos - anchor) / float(binsize) - 0.5

    ax.set_xlim(lo, hi)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    if not genes:
        name, strand, rel, dist, tssd = hit
        if name:
            left = (rel == "upstream") == (strand == "-")
            txt = ("<- %s (%s) %s" if left else "%s (%s) %s ->") % (
                name, strand, fmt_bp(dist))
            ax.text(lo + 0.1 if left else hi - 0.1, 0.5, txt, fontsize=4.5,
                    ha="left" if left else "right", va="center",
                    fontstyle="italic", color="#444444")
        return
    n = len(genes)
    for k, (name, strand, gs, ge, exons) in enumerate(genes):
        y = 1.0 - (k + 0.5) / float(n)
        x0, x1 = max(to_x(gs), lo), min(to_x(ge), hi)
        ax.plot([x0, x1], [y, y], color="#333333", linewidth=0.6, zorder=1)
        marks = np.arange(np.ceil(x0 + 0.25), x1 - 0.2, 1.0)
        if len(marks):
            ax.plot(marks, [y] * len(marks), linestyle="none",
                    marker=">" if strand == "+" else "<", markersize=2.2,
                    color="#333333", zorder=2)
        h = 0.55 / n
        for s, e in exons:
            a, b = max(to_x(s), lo), min(to_x(e), hi)
            ax.add_patch(plt.Rectangle((a, y - h / 2), max(b - a, 0.03), h,
                                       color="#333333", zorder=3))
        ax.text(lo + 0.05, y + h / 2 + 0.02, "%s (%s)" % (name, strand),
                fontsize=4, ha="left", va="bottom", fontstyle="italic")
    if hidden:
        ax.text(hi, 0.02, "+%d more" % hidden, fontsize=3.5, ha="right",
                va="bottom")


def page(pdf, suptitle, panels, names, colors, flank, binsize, ylabel,
         sig_labels=None):
    """panels: (mat, tested, title[, signal[, gene track, anchor]])."""
    ncol = 5
    n = max(len(panels), 1)
    nrow = int(math.ceil(n / float(ncol)))
    with_sig = any(len(p) > 3 and p[3] is not None for p in panels)
    with_gene = any(len(p) > 4 and p[4] is not None for p in panels)
    height = (2.6 + (1.1 if with_sig else 0) + (0.5 if with_gene else 0)) \
        * nrow + 1.3
    fig, cells = plt.subplots(nrow, ncol, figsize=(11, height), squeeze=False)
    xt = np.arange(-flank, flank + 1)
    for i, cell in enumerate(cells.ravel()):
        if i >= len(panels):
            cell.axis("off")
            continue
        mat, tested, title = panels[i][:3]
        sig = panels[i][3] if len(panels[i]) > 3 else None
        track = panels[i][4] if len(panels[i]) > 4 else None
        if sig is None and track is None:
            ax = cell
            bottom = ax
        else:
            spec = cell.get_subplotspec()
            cell.remove()
            ratios = [3.0] + ([1.1, 1.1] if sig is not None else []) \
                + ([0.7] if track is not None else [])
            inner = GridSpecFromSubplotSpec(len(ratios), 1, subplot_spec=spec,
                                            height_ratios=ratios, hspace=0.12)
            ax = fig.add_subplot(inner[0])
            bottom = ax
            row = 1
            if sig is not None:
                vmax = np.maximum(sig[0].max(axis=0), sig[1].max(axis=0))
                for j in (0, 1):
                    sax = fig.add_subplot(inner[row])
                    draw_signal(sax, sig[j], vmax, colors,
                                sig_labels[j] if sig_labels else "", j == 0)
                    row += 1
                bottom = None
            if track is not None:
                gax = fig.add_subplot(inner[row])
                draw_genes(gax, track, panels[i][5], binsize, flank)
                bottom = gax
        draw_panel(ax, mat, tested, colors, flank, binsize, title)
        ax.set_xlim(-flank - 0.5, flank + 0.5)
        if bottom is not ax:
            ax.set_xticklabels([])
            if bottom is not None:
                bottom.set_xticks(xt)
                bottom.set_xticklabels(["%d" % (o * binsize) for o in xt],
                                       fontsize=5, rotation=90)
                bottom.tick_params(axis="x", length=2)
        if i % ncol == 0:
            ax.set_ylabel(ylabel, fontsize=6)
    handles = [Patch(color=colors[t], label=names[t])
               for t in range(len(names))]
    handles.append(Patch(color="#ececec", label="bin not tested (below floor)"))
    fig.legend(handles=handles, loc="lower center", ncol=len(handles),
               fontsize=6, frameon=False)
    fig.suptitle(suptitle, fontsize=9)
    note = "x: offset from the anchor bin (bp). Each panel has its own y scale."
    if with_sig:
        note += (" Heat maps: input signal (bin means) of one replicate per "
                 "condition; each track row is scaled to its maximum over "
                 "both conditions (number at the right).")
    if with_gene:
        note += " Bottom row: genes in the window (boxes = exons)."
    fig.text(0.5, 0.045, note, ha="center", fontsize=5.5)
    fig.tight_layout(rect=(0, 0.07, 1, 0.94))
    pdf.savefig(fig)
    plt.close(fig)


def lead_track_report(df, kl, lut, names, colors, binsize, args, label,
                      signal=None, genes=None):
    min_dist = (2 * args.flank + 1) * binsize + args.merge_gap
    out = "%s.lead_track_top%d.pdf" % (args.out_prefix, args.top)
    rows = []
    print("\n== Lead track over ALL tested bins (%d) ==" % len(df))
    print("track\ttested\tnominal\tBH\tbest_p")
    with PdfPages(out) as pdf:
        for t, nm in enumerate(names):
            sub, picked = top_by_lead(df, kl, t, args.top, min_dist)
            n_nom = int((sub["pval"] < args.p_nominal).sum())
            n_bh = int(sub["is_bh"].sum())
            best = sub["pval"].min() if len(sub) else float("nan")
            print("%s\t%d\t%d\t%d\t%.3g" % (nm, len(sub), n_nom, n_bh, best))
            panels = []
            for rank, i in enumerate(picked, 1):
                r = df.loc[i]
                mat, tested = window(lut, kl, r["chrom"], int(r["start"]),
                                     binsize, args.flank)
                tg = tag_of(r["pval"], r["is_bh"], args.p_nominal)
                title = "%s:%s\np=%.2g q=%.2g [%s]" % (
                    r["chrom"], format(int(r["start"]), ","), r["pval"],
                    r["pval_adj_bh"], tg)
                ghit = ()
                track = None
                if genes:
                    ghit = genes.nearest(r["chrom"],
                                         int(r["start"]) + binsize // 2)
                    title += "\n" + Genes.label(ghit)
                    w0 = int(r["start"]) - args.flank * binsize
                    gl, hid = genes.in_window(
                        r["chrom"], w0, w0 + (2 * args.flank + 1) * binsize)
                    track = (gl, hid, ghit)
                sig = (signal.fetch(r["chrom"], int(r["start"]), binsize,
                                    args.flank) if signal else None)
                panels.append((mat, tested, title, sig, track,
                               int(r["start"])))
                rows.append((nm, rank, r["chrom"], int(r["start"]),
                             int(r["end"]), r["pval"], r["pval_adj_bh"], tg)
                            + tuple(ghit))
            sup = ("%s  |  %s-led bins: %d tested, %d p<%g, %d BH  |  top %d "
                   "by p-value (shown regardless of significance)"
                   % (label, nm, len(sub), n_nom, args.p_nominal, n_bh,
                      len(picked)))
            page(pdf, sup, panels, names, colors, args.flank, binsize,
                 "per-track differential (+ = first condition higher)",
                 signal.labels if signal else None)
    tsv = "%s.lead_track_top%d.tsv" % (args.out_prefix, args.top)
    cols = ["lead_track", "rank", "chrom", "start", "end", "pval", "qval",
            "tag"] + (Genes.COLS if genes else [])
    pd.DataFrame(rows, columns=cols).to_csv(tsv, sep="\t", index=False)
    print("wrote %s\nwrote %s" % (out, tsv))


def cluster_report(df, kl, lut, names, colors, binsize, args, label, setname,
                   signal=None, genes=None):
    if setname == "bh":
        mask = df["is_bh"].to_numpy()
        desc = "BH-significant bins (FDR 0.05)"
    else:
        mask = (df["pval"] < args.p_nominal).to_numpy()
        desc = "nominal bins (p < %g; NOT FDR-controlled)" % args.p_nominal
    print("\n== Hit set '%s': %s ==" % (setname, desc))
    reg = merge_regions(df, kl, mask, args.merge_gap)
    print("bins in set: %d; regions after merging (< %d bp): %d"
          % (int(mask.sum()), args.merge_gap, len(reg)))
    if reg.empty:
        print("no hits in this set; nothing to cluster.")
        return
    if len(reg) > args.max_regions:
        if args.cap_mode == "random":
            reg = reg.sample(n=args.max_regions, random_state=args.seed)
            print("capped to %d regions drawn at random (seed %d)"
                  % (args.max_regions, args.seed))
        else:
            reg = reg.sort_values(["min_pval", "sum_score"],
                                  ascending=[True, False]).head(args.max_regions)
            print("capped to the %d regions with the lowest p-value"
                  % args.max_regions)
        reg = reg.reset_index(drop=True)
    nb = 2 * args.flank + 1
    nt = kl.shape[1]
    mats = np.zeros((len(reg), nb, nt))
    tests = np.zeros((len(reg), nb), dtype=bool)
    for i, (c, a) in enumerate(zip(reg["chrom"], reg["anchor_start"])):
        mats[i], tests[i] = window(lut, kl, c, int(a), binsize, args.flank)
    X = mats.reshape(len(reg), nb * nt)
    norm = np.linalg.norm(X, axis=1, keepdims=True)
    norm[norm == 0] = 1.0
    X = X / norm
    lab, method = run_clustering(X, args)
    lab = relabel_by_size(lab)
    reg["cluster"] = lab
    print("clustering: %s; min_cluster_size %d" % (method,
                                                   args.min_cluster_size))

    summary = []
    cls_of = {0: ("unassigned", "unknown", float("nan"), "")}
    for c in sorted(set(lab.tolist()) - {0}):
        m = lab == c
        Xc = X[m].reshape(-1, nb, nt)
        cls_of[c] = classify(np.abs(Xc).mean(axis=0), Xc.mean(axis=0), names,
                             args.lead_share)
    for c in sorted(set(lab.tolist())):
        m = lab == c
        kind, what, share, direction = cls_of[c]
        summary.append((c, kind, what, direction, int(m.sum()),
                        int(reg.loc[m, "any_bh"].sum()), share,
                        reg.loc[m, "min_pval"].min()))
    summ = pd.DataFrame(summary, columns=[
        "cluster", "class", "tracks", "direction", "n_regions",
        "n_regions_with_BH_bin", "top_share", "best_p"])
    reg["class"] = [cls_of[c][0] for c in lab]
    reg["lead_track"] = [names[t] for t in reg["lead"]]
    if genes:
        hits = [genes.nearest(c, int(a) + binsize // 2)
                for c, a in zip(reg["chrom"], reg["anchor_start"])]
        for k, col in enumerate(Genes.COLS):
            reg[col] = [h[k] for h in hits]
        ing, near = [], []
        for c in summ["cluster"]:
            sub = reg[reg["cluster"] == c]
            ing.append(100.0 * (sub["gene_relation"] == "in_gene").mean())
            near.append(100.0 * (sub["tss_distance_bp"].abs() <= 1000).mean())
        summ["pct_in_gene"] = np.round(ing, 1)
        summ["pct_within_1kb_of_TSS"] = np.round(near, 1)
    total = float(len(reg))
    rna_like = summ[(summ["class"] == "single-track")
                    & (summ["tracks"] == "RNA")]["n_regions"].sum()
    single_other = summ[(summ["class"] == "single-track")
                        & (summ["tracks"] != "RNA")]["n_regions"].sum()
    mixed = summ[summ["class"] == "mixed"]["n_regions"].sum()
    unk = summ[summ["class"] == "unassigned"]["n_regions"].sum()
    print("class\tregions\tpercent")
    for nm, v in (("RNA-like (single-track RNA clusters)", rna_like),
                  ("other single-track clusters", single_other),
                  ("mixed, self-clustering", mixed),
                  ("unknown (unassigned)", unk)):
        print("%s\t%d\t%.1f" % (nm, v, 100.0 * v / total))
    print(summ.to_string(index=False))

    base = "%s.%s" % (args.out_prefix, setname)
    summ.to_csv(base + ".cluster_summary.tsv", sep="\t", index=False)
    reg.drop(columns=["anchor_row", "lead"]).to_csv(
        base + ".regions.tsv", sep="\t", index=False)
    out = base + ".clusters.pdf"
    with PdfPages(out) as pdf:
        ids = [c for c in summ["cluster"] if c != 0]
        panels = []
        for c in ids[:args.max_cluster_pages]:
            Xc = X[lab == c].reshape(-1, nb, nt)
            kind, what, share, direction = cls_of[c]
            title = "cluster %d (n=%d)\n%s: %s" % (c, Xc.shape[0], kind, what)
            panels.append((Xc.mean(axis=0), np.ones(nb, dtype=bool), title))
        if panels:
            page(pdf, "%s  |  %s  |  mean profile per cluster (%s)"
                 % (label, desc, method), panels, names, colors, args.flank,
                 binsize, "mean scaled differential")
        for c in ids[:args.max_cluster_pages] + ([0] if 0 in lab else []):
            sub = reg[reg["cluster"] == c].sort_values(
                ["min_pval", "sum_score"], ascending=[True, False])
            panels = []
            for i in sub.index[:args.top]:
                r = reg.loc[i]
                tg = "BH" if r["any_bh"] else "p<%g" % args.p_nominal
                title = "%s:%s (%d bins)\np=%.2g q=%.2g [%s]" % (
                    r["chrom"], format(int(r["anchor_start"]), ","),
                    r["n_bins"], r["min_pval"], r["min_qval"], tg)
                track = None
                if genes:
                    ghit = tuple(r[c] for c in Genes.COLS)
                    title += "\n" + Genes.label(ghit)
                    w0 = int(r["anchor_start"]) - args.flank * binsize
                    gl, hid = genes.in_window(
                        r["chrom"], w0, w0 + (2 * args.flank + 1) * binsize)
                    track = (gl, hid, ghit)
                sig = (signal.fetch(r["chrom"], int(r["anchor_start"]),
                                    binsize, args.flank) if signal else None)
                panels.append((mats[i], tests[i], title, sig, track,
                               int(r["anchor_start"])))
            kind, what, share, direction = cls_of[c]
            name = "unassigned (unknown)" if c == 0 else "cluster %d" % c
            page(pdf, "%s  |  %s  |  %s, %s: %s, %d regions  |  top %d by "
                 "p-value" % (label, setname, name, kind, what, len(sub),
                              len(panels)), panels, names, colors, args.flank,
                 binsize, "per-track differential (+ = first condition higher)",
                 signal.labels if signal else None)
    print("wrote %s\nwrote %s.cluster_summary.tsv\nwrote %s.regions.tsv"
          % (out, base, base))


def main():
    args = parse_args()
    colors = [s.strip() for s in args.colors.split(",")]
    label = args.label or args.stats.split("/")[-1].replace(".stats.tsv", "")
    print("hit_pattern_catalogue.py %s" % VERSION)
    print("stats: %s" % args.stats)
    df, kl, names = load_stats(args.stats, args.names)
    if len(colors) < len(names):
        cmap = plt.get_cmap("tab10")
        colors = colors + [matplotlib.colors.to_hex(cmap(i % 10))
                           for i in range(len(colors), len(names))]
    binsize = int(np.median(df["end"].to_numpy() - df["start"].to_numpy()))
    print("tested bins: %d; bin size %d bp; window %d bins (%d bp)"
          % (len(df), binsize, 2 * args.flank + 1,
             (2 * args.flank + 1) * binsize))
    print("BH bins: %d; nominal (p < %g): %d"
          % (int(df["is_bh"].sum()), args.p_nominal,
             int((df["pval"] < args.p_nominal).sum())))
    lut = build_lookup(df)
    signal = None
    if args.samples_tsv:
        m = re.search(r"diff_(.+)_vs_(.+?)\.stats", os.path.basename(args.stats))
        cond_a = args.cond_a or (m.group(1) if m else "")
        cond_b = args.cond_b or (m.group(2) if m else "")
        if not cond_a or not cond_b:
            sys.exit("pass --cond-a and --cond-b (not readable from the "
                     "stats file name)")
        signal = Signal(args.samples_tsv, args.base_dir, cond_a, cond_b,
                        args.rep, len(names))
    genes = Genes(args.gtf, args.gtf_biotypes) if args.gtf else None
    lead_track_report(df, kl, lut, names, colors, binsize, args, label, signal,
                      genes)
    for setname in [s.strip() for s in args.sets.split(",") if s.strip()]:
        if setname not in ("bh", "nominal"):
            sys.exit("unknown set: %s" % setname)
        cluster_report(df, kl, lut, names, colors, binsize, args, label,
                       setname, signal, genes)


if __name__ == "__main__":
    main()
