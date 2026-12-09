#!/usr/bin/env python3
# ----------------------------------------------------------------------
# Title    : plot_genomewide_manhattan.py
# Version  : 1.3.0  (2026-12-08; 1.3.0 --diff-qcat colours a reduced-panel
#            table by its largest kept track; 1.2.0 drops unplaced contigs unless
#            --all-contigs, staggers highlight labels, fixes the empty-set
#            bar; 1.1.0 also reads reduced-panel tables without kl_ or
#            significant_fdr columns)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-08
# ----------------------------------------------------------------------
"""
Genome-wide Manhattan (Miami) plot and lead-track summary for one BEARING
differential stats table (pvalue/diff_<A>_vs_<B>.stats.tsv).

Panel A  every tested bin, x = genome position, y = -log10(p). Bins higher in
         the first-named condition (direction "+") point up, bins higher in
         the second ("-") point down. Dots are coloured by the lead track
         (the kl_ column with the largest absolute value). Bins that pass the
         BH threshold are drawn larger; the others are small and faint.
Panel B  share of bins led by each track, for three sets: all tested bins,
         bins with p < --p-thresh, and BH-significant bins.

Reads only the stats table. Every row of that table is a tested bin (the
testing floor is applied before the table is written). The table is sorted by
adjusted p-value, so rows are re-sorted by position here.

Writes <out>.pdf, <out>.png and <out>_lead_track_counts.tsv.

Example
  python plot_genomewide_manhattan.py \
      --stats results_prior1_n100_l1/pvalue/diff_DN_vs_S3T3.stats.tsv \
      --categories ../categories/mm10_6track_panel.yaml \
      --highlight "Tcrb=chr6:40790000-41690000" "Igh=chr12:113000000-116100000" \
      --out manhattan_DN_vs_S3T3

ASCII only. Reads real data; makes up nothing.
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FALLBACK_COLORS = ["#be92e0", "#6495ed", "#1a3a8f", "#ff2200", "#8b0000",
                   "#2e8b57", "#e6a700", "#708090", "#00a0a0", "#a0522d"]


def chrom_key(c):
    """Sort key: chr1..chr19, then chrX, chrY, chrM, then the rest."""
    s = c[3:] if c.startswith("chr") else c
    if s.isdigit():
        return (0, int(s), "")
    order = {"X": 1, "Y": 2, "M": 3, "MT": 3}
    return (1, order.get(s, 9), s)


def load_categories(path):
    """Return (names, colors) from a BEARING categories YAML."""
    import yaml
    with open(path) as fh:
        doc = yaml.safe_load(fh)
    cats = doc.get("categories", doc)
    names = [str(c["name"]) for c in cats]
    colors = [str(c.get("color", "")) for c in cats]
    return names, colors


def kept_tracks_from_qcat(path, keep, n_rows):
    """Per-track values of the kept tracks for EVERY bin of a diff qcat.bgz,
    in file order (the order dev/track_ablation.py --emit-stats writes).
    Returns (chrom list sample, starts int64, values float32 [n, len(keep)])."""
    import gzip
    import json
    col_of = {k: j for j, k in enumerate(keep)}
    vals = np.zeros((n_rows, len(keep)), dtype=np.float32)
    starts = np.zeros(n_rows, dtype=np.int64)
    chrom_first, chrom_last = None, None
    i = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            col = f[3]
            if col.startswith("{"):
                pairs = json.loads(col).get("qcat", [])
            else:
                qs = col.find("qcat:")
                if qs == -1:
                    continue
                rs = col.find(",raw:", qs)
                pairs = json.loads(col[qs + 5:rs] if rs >= 0 else col[qs + 5:])
            if i >= n_rows:
                sys.exit("--diff-qcat has more bins than the stats table (%d): "
                         "not the same comparison?" % n_rows)
            if chrom_first is None:
                chrom_first = f[0]
            chrom_last = f[0]
            starts[i] = int(f[1])
            for score, idx in pairs:
                j = col_of.get(int(idx))
                if j is not None:
                    vals[i, j] = float(score)
            i += 1
            if i % 2000000 == 0:
                print("  ... %d bins read from the diff qcat" % i)
    if i != n_rows:
        sys.exit("--diff-qcat has %d bins, the stats table %d: not the same "
                 "comparison?" % (i, n_rows))
    return chrom_first, chrom_last, starts, vals


def parse_highlight(items):
    out = []
    for it in items or []:
        m = re.match(r"^(?:(.+)=)?([^:=]+):(\d+)-(\d+)$", it.replace(",", ""))
        if not m:
            sys.exit("cannot read --highlight item %r (want NAME=chr:start-end)" % it)
        name = m.group(1) or "%s:%s" % (m.group(2), m.group(3))
        out.append((name, m.group(2), int(m.group(3)), int(m.group(4))))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stats", required=True, help="diff_<A>_vs_<B>.stats.tsv")
    ap.add_argument("--out", required=True, help="output prefix (no extension)")
    ap.add_argument("--categories", default=None,
                    help="categories YAML of the run (track names and colours)")
    ap.add_argument("--names", default=None,
                    help="comma-separated track names in kl_ column order "
                         "(overrides --categories)")
    ap.add_argument("--keep", default=None,
                    help="1-based track indices to use for the LEAD-TRACK call "
                         "only, e.g. 1,4,5,6 to ask which non-RNA track is "
                         "largest. The p-values are not changed.")
    ap.add_argument("--diff-qcat", default=None,
                    help="for a reduced-panel table (track_ablation.py "
                         "--emit-stats, no kl_ columns): the observed "
                         "compare/diff_<A>_vs_<B>.qcat.bgz it was made from. "
                         "With --keep (the same indices as the ablation) the "
                         "bins are coloured by the largest kept track.")
    ap.add_argument("--p-thresh", type=float, default=0.05)
    ap.add_argument("--fdr", type=float, default=0.05,
                    help="BH level, used only when the table has no "
                         "significant_fdr column")
    ap.add_argument("--highlight", nargs="*", default=None,
                    metavar="NAME=chr:start-end")
    ap.add_argument("--label-a", default=None, help="first-named condition")
    ap.add_argument("--label-b", default=None, help="second-named condition")
    ap.add_argument("--title", default=None)
    ap.add_argument("--all-contigs", action="store_true",
                    help="keep unplaced / random contigs and chrM (default: "
                         "chr1..chrN, chrX, chrY only; counts then refer to "
                         "those chromosomes)")
    ap.add_argument("--max-faint", type=int, default=400000,
                    help="draw at most this many non-significant bins "
                         "(random subsample, seed 1; counts use all bins)")
    a = ap.parse_args()

    df = pd.read_csv(a.stats, sep="\t", dtype={"chrom": str, "direction": str})
    qcat_keep = None
    if a.diff_qcat and not [c for c in df.columns if c.startswith("kl_")]:
        if not a.keep:
            sys.exit("--diff-qcat needs --keep (the track indices of the ablation)")
        qcat_keep = [int(x) for x in a.keep.split(",")]
        print("reading kept tracks %s from %s ..." % (qcat_keep, a.diff_qcat))
        c0, c1, st, vals = kept_tracks_from_qcat(a.diff_qcat, qcat_keep, len(df))
        if (not np.array_equal(st, df["start"].to_numpy(dtype=np.int64))
                or c0 != df["chrom"].iloc[0] or c1 != df["chrom"].iloc[-1]):
            sys.exit("bin order of --diff-qcat and --stats differs: cannot join")
        for j, k in enumerate(qcat_keep):
            df["kl_%d" % k] = vals[:, j]
        del vals, st
        a.keep = None
    if not a.all_contigs:
        canon = df["chrom"].str.match(r"^(chr)?(\d+|X|Y)$")
        n_drop = int((~canon).sum())
        if n_drop:
            print("dropped %d bins on %d unplaced contigs / chrM (--all-contigs keeps them)"
                  % (n_drop, df.loc[~canon, "chrom"].nunique()))
        df = df.loc[canon].reset_index(drop=True)
    need = ["chrom", "start", "end", "pval"]
    miss = [c for c in need if c not in df.columns]
    if miss:
        sys.exit("missing columns in %s: %s" % (a.stats, ", ".join(miss)))
    kl_cols = [c for c in df.columns if c.startswith("kl_")]
    no_kl = not kl_cols
    if no_kl:
        # reduced-panel table from dev/track_ablation.py --emit-stats: no
        # per-track columns, so every bin gets one colour and panel B is one bar
        print("no kl_ columns: drawing all bins in one colour")
        df["kl_panel"] = 1.0
        kl_cols = ["kl_panel"]
    sig_cols = [c for c in df.columns if c.startswith("significant_fdr")]
    if sig_cols:
        sig = df[sig_cols[0]].astype(str).isin(["1", "True", "true", "1.0"]).to_numpy()
    else:
        # no BH column (reduced-panel table): Benjamini-Hochberg over the rows
        # of this table at --fdr
        print("no significant_fdr column: BH computed here over %d rows at %g"
              % (len(df), a.fdr))
        pv = df["pval"].to_numpy(dtype=float)
        order = np.argsort(pv)
        ranked = pv[order] * len(pv) / np.arange(1, len(pv) + 1)
        adj = np.minimum.accumulate(ranked[::-1])[::-1]
        q = np.empty(len(pv))
        q[order] = np.minimum(adj, 1.0)
        sig = q < a.fdr
        sig_cols = ["significant_fdr%g" % a.fdr]

    n_tr = len(kl_cols)
    names = [c[3:] for c in kl_cols]
    colors = list(FALLBACK_COLORS[:n_tr])
    if no_kl:
        names, colors = ["reduced panel"], ["#444444"]
    if a.categories and not no_kl:
        cn, cc = load_categories(a.categories)
        if qcat_keep is not None:
            cn = [cn[k - 1] for k in qcat_keep]
            cc = [cc[k - 1] for k in qcat_keep]
        if len(cn) != n_tr:
            sys.exit("categories file has %d tracks, the table has %d kl_ columns"
                     % (len(cn), n_tr))
        names = cn
        colors = [c if c else FALLBACK_COLORS[i % 10] for i, c in enumerate(cc)]
    if a.names and not no_kl:
        nn = [x.strip() for x in a.names.split(",")]
        if len(nn) != n_tr:
            sys.exit("--names has %d entries, the table has %d kl_ columns"
                     % (len(nn), n_tr))
        names = nn

    kl = np.abs(df[kl_cols].to_numpy(dtype=float))
    keep = list(range(n_tr))
    if a.keep:
        keep = [int(x) - 1 for x in a.keep.split(",")]
        mask = np.zeros(n_tr, dtype=bool)
        mask[keep] = True
        kl = np.where(mask[None, :], kl, -1.0)
    lead = kl.argmax(axis=1)
    # bins in which every (kept) track is exactly 0 have no lead track
    nolead = kl.max(axis=1) <= 0
    if nolead.any():
        print("%d bins have 0 in every kept track: shown as 'no signal'" % int(nolead.sum()))
        lead = np.where(nolead, n_tr, lead)
        names = list(names) + ["no signal"]
        colors = list(colors) + ["#c8c8c8"]
        keep = list(keep) + [n_tr]
        n_tr += 1

    pval = df["pval"].to_numpy(dtype=float)
    pmin_pos = pval[pval > 0].min() if (pval > 0).any() else 1e-300
    y = -np.log10(np.clip(pval, pmin_pos, 1.0))
    if "direction" in df.columns:
        sign = np.where(df["direction"].to_numpy() == "-", -1.0, 1.0)
    else:
        sign = np.where(df["bearing_score"].to_numpy(dtype=float) < 0, -1.0, 1.0)
    ys = y * sign

    chroms = sorted(df["chrom"].unique(), key=chrom_key)
    gap = 0.0
    offs, mids, cum = {}, [], 0.0
    for c in chroms:
        clen = float(df.loc[df["chrom"] == c, "end"].max())
        offs[c] = cum
        mids.append(cum + clen / 2.0)
        cum += clen + gap
    x = df["chrom"].map(offs).to_numpy(dtype=float) + \
        (df["start"].to_numpy(dtype=float) + df["end"].to_numpy(dtype=float)) / 2.0

    # ---- counts (all bins, no subsampling) ----
    sets = [("all tested", np.ones(len(df), dtype=bool)),
            ("p < %g" % a.p_thresh, pval < a.p_thresh),
            ("BH significant", sig)]
    rows = []
    for label, m in sets:
        cnt = np.bincount(lead[m], minlength=n_tr)
        for i in keep:
            rows.append((label, names[i], int(cnt[i]), int(m.sum())))
    cdf = pd.DataFrame(rows, columns=["bin_set", "lead_track", "bins", "bins_in_set"])
    cdf["percent"] = np.where(cdf["bins_in_set"] > 0,
                              100.0 * cdf["bins"] / cdf["bins_in_set"].clip(lower=1), 0.0)
    cdf.to_csv(a.out + "_lead_track_counts.tsv", sep="\t", index=False,
               float_format="%.2f")

    # ---- figure ----
    fig = plt.figure(figsize=(13, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[4.6, 1.0], wspace=0.10)
    ax = fig.add_subplot(gs[0, 0])
    bx = fig.add_subplot(gs[0, 1])

    for k, c in enumerate(chroms):
        if k % 2 == 0:
            clen = float(df.loc[df["chrom"] == c, "end"].max())
            ax.axvspan(offs[c], offs[c] + clen, color="#f2f2f2", lw=0, zorder=0)

    faint = np.where(~sig)[0]
    if faint.size > a.max_faint:
        rng = np.random.default_rng(1)
        faint = rng.choice(faint, size=a.max_faint, replace=False)
    col_arr = np.array(colors, dtype=object)
    ax.scatter(x[faint], ys[faint], s=1.5, c=list(col_arr[lead[faint]]),
               alpha=0.35, linewidths=0, rasterized=True, zorder=2)
    si = np.where(sig)[0]
    if si.size:
        ax.scatter(x[si], ys[si], s=9, c=list(col_arr[lead[si]]), alpha=0.9,
                   linewidths=0, rasterized=True, zorder=3)
        thr = -np.log10(pval[si].max())
        for s_ in (1, -1):
            ax.axhline(s_ * thr, color="black", lw=0.7, ls="--", zorder=1)
        ax.text(1.003, thr, "BH %s" % sig_cols[0].replace("significant_fdr", ""),
                transform=ax.get_yaxis_transform(), va="center", ha="left",
                fontsize=7)
    ax.axhline(0, color="black", lw=0.6)

    ymax = max(1.0, float(np.abs(ys).max()) * 1.12)
    hl = []
    for name, hc, hs, he in parse_highlight(a.highlight):
        if hc not in offs:
            print("highlight %s: %s not in the table, skipped" % (name, hc))
            continue
        hl.append((offs[hc] + (hs + he) / 2.0, name))
    hl.sort()
    level, last_x = 0, None
    for xm, name in hl:
        # labels closer than 6% of the axis go one row lower (up to 4 rows)
        if last_x is not None and (xm - last_x) < 0.06 * cum:
            level = (level + 1) % 4
        else:
            level = 0
        last_x = xm
        ax.axvline(xm, color="black", lw=0.6, ls=":", zorder=1)
        ax.text(xm, ymax * (0.98 - 0.075 * level), name, ha="center", va="top",
                fontsize=8, bbox=dict(fc="white", ec="none", pad=0.8), zorder=5)

    ax.set_xlim(0, cum)
    ax.set_ylim(-ymax, ymax)
    ax.set_xticks(mids)
    ax.set_xticklabels([c.replace("chr", "") for c in chroms], fontsize=8)
    ax.set_xlabel("chromosome")
    ticks = ax.get_yticks()
    ax.set_yticks(ticks)
    ax.set_yticklabels(["%g" % abs(t) for t in ticks])
    ax.set_ylim(-ymax, ymax)
    ax.set_ylabel("-log10 p (permutation)")
    la = a.label_a or "first condition"
    lb = a.label_b or "second condition"
    ax.text(0.005, 0.985, "higher in %s" % la, transform=ax.transAxes,
            va="top", ha="left", fontsize=9)
    ax.text(0.005, 0.015, "higher in %s" % lb, transform=ax.transAxes,
            va="bottom", ha="left", fontsize=9)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    title = a.title or a.stats.split("/")[-1].replace(".stats.tsv", "")
    ax.set_title("%s: %s tested bins, %s BH significant"
                 % (title, format(len(df), ","), format(int(sig.sum()), ",")),
                 fontsize=11, loc="left")

    # lead-track shares, horizontal stacked bars
    ypos = np.arange(len(sets))[::-1]
    for j, (label, m) in enumerate(sets):
        tot = int(m.sum())
        left = 0.0
        if tot == 0:
            bx.text(50, ypos[j], "no bins", ha="center", va="center", fontsize=8)
            continue
        cnt = np.bincount(lead[m], minlength=n_tr)
        for i in keep:
            w = 100.0 * cnt[i] / tot
            bx.barh(ypos[j], w, left=left, color=colors[i], edgecolor="white",
                    linewidth=0.4, height=0.62)
            left += w
    bx.set_yticks(ypos)
    bx.set_yticklabels(["%s\n(n = %s)" % (l, format(int(m.sum()), ","))
                        for l, m in sets], fontsize=8)
    bx.yaxis.tick_right()
    bx.set_xlim(0, 100)
    bx.set_ylim(-0.6, len(sets) - 0.4)
    bx.set_xlabel("bins led by track (%)")
    bx.set_title("lead track" + (" (kept tracks only)" if a.keep else ""),
                 fontsize=10, loc="left")
    for sp in ("top", "left"):
        bx.spines[sp].set_visible(False)
    handles = [plt.Line2D([0], [0], marker="s", ls="", color=colors[i],
                          markersize=7, label=names[i]) for i in keep]
    fig.legend(handles=handles, loc="lower center", ncol=len(keep), frameon=False,
               fontsize=9, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(left=0.06, right=0.90, top=0.92, bottom=0.17)
    fig.savefig(a.out + ".pdf", dpi=300)
    fig.savefig(a.out + ".png", dpi=200)
    print("wrote %s.pdf, %s.png, %s_lead_track_counts.tsv" % (a.out, a.out, a.out))
    print(cdf.to_string(index=False))


if __name__ == "__main__":
    main()
