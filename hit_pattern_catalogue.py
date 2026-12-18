#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# File:     hit_pattern_catalogue.py
# Authors:  Katharina E. Hayer (Nina) and Claude (co-created)
# Version:  1.0.0
# Date:     2026-12-16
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
# Needs:    numpy, pandas, matplotlib, scipy; scikit-learn >= 1.3 or the
#           hdbscan package for HDBSCAN (otherwise k-means fallback).
# ---------------------------------------------------------------------------
"""Pattern catalogue of BEARING differential hits (cutouts + clustering)."""

import argparse
import math
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch

VERSION = "1.0.0"
DEF_NAMES = "ATAC,RNA+,RNA-,CTCF,Cohesin,H3K27ac"
DEF_COLORS = "#be92e0,#6495ed,#1a3a8f,#ff2200,#8b0000,#00e676"
REQUIRED = ["chrom", "start", "end", "bearing_score_tested", "pval",
            "pval_adj_bh", "significant_fdr0.05"]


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
    ap.add_argument("--max-cluster-pages", type=int, default=30)
    ap.add_argument("--seed", type=int, default=1)
    return ap.parse_args()


def load_stats(path, names):
    df = pd.read_csv(path, sep="\t", dtype={"chrom": str})
    miss = [c for c in REQUIRED if c not in df.columns]
    if miss:
        sys.exit("stats table lacks columns: %s" % ", ".join(miss))
    kl_cols = sorted([c for c in df.columns if c.startswith("kl_")],
                     key=lambda c: int(c.split("_")[1]))
    if len(kl_cols) != len(names):
        sys.exit("%d kl_ columns but %d track names; pass --names"
                 % (len(kl_cols), len(names)))
    df = df.reset_index(drop=True)
    sig = df["significant_fdr0.05"].astype(str).str.strip().str.lower()
    df["is_bh"] = sig.isin(["1", "1.0", "true", "yes"])
    kl = df[kl_cols].to_numpy(dtype=float)
    kl[~np.isfinite(kl)] = 0.0
    df["lead"] = np.argmax(np.abs(kl), axis=1)
    return df, kl


def build_lookup(df):
    lut = {}
    for chrom, sub in df.groupby("chrom", sort=False):
        lut[chrom] = dict(zip(sub["start"].to_numpy().tolist(),
                              sub.index.to_numpy().tolist()))
    return lut


def window(lut, kl, chrom, anchor, binsize, flank):
    """Per-track differential for the anchor bin +- flank bins."""
    n = 2 * flank + 1
    mat = np.zeros((n, kl.shape[1]))
    tested = np.zeros(n, dtype=bool)
    d = lut.get(chrom, {})
    for k, off in enumerate(range(-flank, flank + 1)):
        i = d.get(anchor + off * binsize)
        if i is not None:
            mat[k] = kl[i]
            tested[k] = True
    return mat, tested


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
    ax.set_title(title, fontsize=6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def page(pdf, suptitle, panels, names, colors, flank, binsize, ylabel):
    ncol = 5
    n = max(len(panels), 1)
    nrow = int(math.ceil(n / float(ncol)))
    fig, axes = plt.subplots(nrow, ncol, figsize=(11, 2.6 * nrow + 1.3),
                             squeeze=False)
    for i, ax in enumerate(axes.ravel()):
        if i >= len(panels):
            ax.axis("off")
            continue
        mat, tested, title = panels[i]
        draw_panel(ax, mat, tested, colors, flank, binsize, title)
        if i % ncol == 0:
            ax.set_ylabel(ylabel, fontsize=6)
    handles = [Patch(color=colors[t], label=names[t])
               for t in range(len(names))]
    handles.append(Patch(color="#ececec", label="bin not tested (below floor)"))
    fig.legend(handles=handles, loc="lower center", ncol=len(handles),
               fontsize=6, frameon=False)
    fig.suptitle(suptitle, fontsize=9)
    fig.text(0.5, 0.045, "x: offset from the anchor bin (bp). Each panel has "
             "its own y scale.", ha="center", fontsize=6)
    fig.tight_layout(rect=(0, 0.07, 1, 0.94))
    pdf.savefig(fig)
    plt.close(fig)


def lead_track_report(df, kl, lut, names, colors, binsize, args, label):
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
                panels.append((mat, tested, title))
                rows.append((nm, rank, r["chrom"], int(r["start"]),
                             int(r["end"]), r["pval"], r["pval_adj_bh"], tg))
            sup = ("%s  |  %s-led bins: %d tested, %d p<%g, %d BH  |  top %d "
                   "by p-value (shown regardless of significance)"
                   % (label, nm, len(sub), n_nom, args.p_nominal, n_bh,
                      len(picked)))
            page(pdf, sup, panels, names, colors, args.flank, binsize,
                 "per-track differential (+ = first condition higher)")
    tsv = "%s.lead_track_top%d.tsv" % (args.out_prefix, args.top)
    pd.DataFrame(rows, columns=["lead_track", "rank", "chrom", "start", "end",
                                "pval", "qval", "tag"]).to_csv(
        tsv, sep="\t", index=False)
    print("wrote %s\nwrote %s" % (out, tsv))


def cluster_report(df, kl, lut, names, colors, binsize, args, label, setname):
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
        reg = reg.sort_values(["min_pval", "sum_score"],
                              ascending=[True, False]).head(args.max_regions)
        reg = reg.reset_index(drop=True)
        print("capped to the %d regions with the lowest p-value"
              % args.max_regions)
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
                panels.append((mats[i], tests[i], title))
            kind, what, share, direction = cls_of[c]
            name = "unassigned (unknown)" if c == 0 else "cluster %d" % c
            page(pdf, "%s  |  %s  |  %s, %s: %s, %d regions  |  top %d by "
                 "p-value" % (label, setname, name, kind, what, len(sub),
                              len(panels)), panels, names, colors, args.flank,
                 binsize, "per-track differential (+ = first condition higher)")
    print("wrote %s\nwrote %s.cluster_summary.tsv\nwrote %s.regions.tsv"
          % (out, base, base))


def main():
    args = parse_args()
    names = [s.strip() for s in args.names.split(",")]
    colors = [s.strip() for s in args.colors.split(",")]
    if len(colors) < len(names):
        cmap = plt.get_cmap("tab10")
        colors = colors + [matplotlib.colors.to_hex(cmap(i % 10))
                           for i in range(len(colors), len(names))]
    label = args.label or args.stats.split("/")[-1].replace(".stats.tsv", "")
    print("hit_pattern_catalogue.py %s" % VERSION)
    print("stats: %s" % args.stats)
    df, kl = load_stats(args.stats, names)
    binsize = int(np.median(df["end"].to_numpy() - df["start"].to_numpy()))
    print("tested bins: %d; bin size %d bp; window %d bins (%d bp)"
          % (len(df), binsize, 2 * args.flank + 1,
             (2 * args.flank + 1) * binsize))
    print("BH bins: %d; nominal (p < %g): %d"
          % (int(df["is_bh"].sum()), args.p_nominal,
             int((df["pval"] < args.p_nominal).sum())))
    lut = build_lookup(df)
    lead_track_report(df, kl, lut, names, colors, binsize, args, label)
    for setname in [s.strip() for s in args.sets.split(",") if s.strip()]:
        if setname not in ("bh", "nominal"):
            sys.exit("unknown set: %s" % setname)
        cluster_report(df, kl, lut, names, colors, binsize, args, label,
                       setname)


if __name__ == "__main__":
    main()
