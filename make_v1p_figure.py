#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : make_v1p_figure.py
# Version  : 1.0.2 (1.0.1: pval_adj_bh recognised as the q column; 1.0.2: lists the
#            null windows >= the focus region, panel D x label)
# Date     : 2026-11-29
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# V1P figure (C7 item 8 / C4-rev2) from results_v1p7ar_prior1_l1:
#   A  RC-anchored O/E virtual-4C channel, DN vs V1P, over the zoom
#   B  BEARING per-bin signed -log10 p (up = first condition higher)
#   C  share of the summed per-track |kl| over the focus region (Trbv1)
#   D  cis-reach null: window sums of the contact category, all windows and
#      the distance band, focus region marked. Recomputed here with the
#      same rules as dev/regional_4c_cis_null.py v1.0, so the log doubles
#      as a check of the readout (expect Trbv1 3 of 496, band 1 of 42).
# Writes <out>.pdf, <out>.png and <out>_numbers.tsv (every number shown).
# Needs: numpy, pandas, matplotlib, pyBigWig, pysam (or the tabix binary).
# ASCII-only source.
import argparse
import json
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

QCAT_RE = re.compile(r"qcat:(\[.*\])")
SHORT = {"Vbeta_cluster_main": "Vb cluster", "NEGCTL_inter_cluster_silent": "neg. ctrl",
         "DJ_RC": "RC", "Ebeta_Trbv31_CBE3": "Eb/CBE3"}


def parse_window(s):
    c, rest = s.split(":")
    a, b = rest.replace(",", "").split("-")
    return c, int(a), int(b)


def read_regions(path, chrom):
    regs = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == chrom:
                regs.append((f[3] if len(f) > 3 else "%s:%s-%s" % tuple(f[:3]), int(f[1]), int(f[2])))
    return regs


def fetch_lines(path, chrom, lo, hi):
    try:
        import pysam
        tb = pysam.TabixFile(path)
        try:
            return list(tb.fetch(chrom, lo, hi))
        finally:
            tb.close()
    except ImportError:
        out = subprocess.run(["tabix", path, "%s:%d-%d" % (chrom, lo + 1, hi)],
                             check=True, capture_output=True, text=True).stdout
        return [x for x in out.split("\n") if x]


def pick(cols, override, exact, contains, what):
    if override:
        if override not in cols:
            sys.exit("column %r not in stats header: %s" % (override, cols))
        return override
    for c in cols:
        if c.lower() in exact:
            return c
    hits = [c for c in cols if any(k in c.lower() for k in contains)]
    if len(hits) == 1:
        return hits[0]
    sys.exit("cannot find the %s column (candidates %s); header: %s - pass --%s-col"
             % (what, hits, cols, what))


def direction_sign(series):
    plus = {"+", "1", "+1", "up", "a", "first", "a_higher"}
    minus = {"-", "-1", "down", "b", "second", "b_higher"}
    vals = series.astype(str).str.strip().str.lower()
    sign = np.where(vals.isin(plus), 1, np.where(vals.isin(minus), -1, 0))
    unknown = sorted(set(vals[(sign == 0)]) - {"0", "nan", "", "none", "."})
    return sign, unknown


def bw_trace(path, chrom, lo, hi, step):
    import pyBigWig
    bw = pyBigWig.open(path)
    n = (hi - lo) // step
    v = bw.stats(chrom, lo, lo + n * step, type="mean", nBins=n)
    bw.close()
    x = lo + step * (np.arange(n) + 0.5)
    return x, np.array([np.nan if a is None else a for a in v], dtype=float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stats", required=True, help="pvalue/diff_A_vs_B.stats.tsv")
    ap.add_argument("--diff-qcat", required=True, help="compare/diff_A_vs_B.qcat.bgz (tabix-indexed)")
    ap.add_argument("--cat", type=int, default=7, help="category number of the contact channel")
    ap.add_argument("--categories", required=True, help="categories JSON (track names + colours)")
    ap.add_argument("--bw-a", required=True, help="contact-channel BigWig, condition A")
    ap.add_argument("--bw-b", required=True, help="contact-channel BigWig, condition B")
    ap.add_argument("--regions", required=True, help="BED of test regions (name in column 4)")
    ap.add_argument("--focus", default="Trbv1", help="region name to highlight / decompose")
    ap.add_argument("--zoom", default="chr6:40700000-41700000")
    ap.add_argument("--reach", default="chr6:35000000-48000000")
    ap.add_argument("--viewpoint", type=int, default=41530000)
    ap.add_argument("--vp-span", default="41500000-41560000", help="anchor bins drawn as the viewpoint bar")
    ap.add_argument("--band", type=float, default=0.5)
    ap.add_argument("--bin", type=int, default=200)
    ap.add_argument("--label-a", default="DN")
    ap.add_argument("--label-b", default="V1P")
    ap.add_argument("--p-col", default=None)
    ap.add_argument("--q-col", default=None)
    ap.add_argument("--dir-col", default=None)
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args()

    chrom, zlo, zhi = parse_window(a.zoom)
    rchrom, rlo, rhi = parse_window(a.reach)
    regs = read_regions(a.regions, chrom)
    focus = [r for r in regs if r[0] == a.focus]
    if len(focus) != 1:
        sys.exit("focus region %r found %d times in %s (names: %s)"
                 % (a.focus, len(focus), a.regions, [r[0] for r in regs]))
    fname, flo, fhi = focus[0]
    with open(a.categories) as fh:
        cats = json.load(fh)
    cats = cats.get("categories", cats)
    nums = []  # rows for the numbers table
    log = lambda k, v: (nums.append((k, v)), print("%-44s %s" % (k, v)))

    # ------------------------------------------------------------ stats table
    st = pd.read_csv(a.stats, sep="\t", low_memory=False)
    cols = list(st.columns)
    c_chr, c_start = cols[0], cols[1]
    c_p = pick(cols, a.p_col, {"p", "pvalue", "p_value", "pval", "emp_p", "perm_p"}, ["pval", "p_value"], "p")
    c_q = pick(cols, a.q_col, {"q", "qvalue", "q_value", "qval", "padj", "fdr", "pval_adj_bh"}, ["qval", "q_value", "padj"], "q")
    c_dir = pick(cols, a.dir_col, {"direction", "dir"}, ["direction"], "dir")
    kl_cols = sorted([c for c in cols if re.fullmatch(r"kl_\d+", c)], key=lambda c: int(c[3:]))
    print("stats columns used: chrom=%s start=%s p=%s q=%s dir=%s kl=%s"
          % (c_chr, c_start, c_p, c_q, c_dir, kl_cols))
    tested = st[st[c_p].notna()]
    log("tested bins (genome)", len(tested))
    log("genome-wide BH bins (q < 0.05)", int((tested[c_q] < 0.05).sum()))
    sign, unknown = direction_sign(st[c_dir])
    if unknown:
        print("WARNING: direction values not understood (treated as 0): %s - check --dir-col" % unknown[:10])
    st["_sign"] = sign
    z = st[(st[c_chr] == chrom) & (st[c_start] >= zlo) & (st[c_start] < zhi) & st[c_p].notna()].copy()
    f = z[(z[c_start] >= flo) & (z[c_start] < fhi)]
    log("%s bins tested" % fname, len(f))
    log("%s bins p<0.05" % fname, int((f[c_p] < 0.05).sum()))
    log("%s bins %s-higher" % (fname, a.label_a), int((f["_sign"] > 0).sum()))
    log("%s bins %s-higher" % (fname, a.label_b), int((f["_sign"] < 0).sum()))
    log("%s min p" % fname, "%.3g" % f[c_p].min())
    log("%s min q" % fname, "%.3g" % f[c_q].min())
    kl_abs = f[kl_cols].abs().sum()
    tot = float(kl_abs.sum())
    shares = []
    for c in kl_cols:
        k = c[3:]
        name, col = cats.get(k, [c, "#888888"])
        sh = 100.0 * float(kl_abs[c]) / tot if tot else float("nan")
        shares.append((name, col, sh))
        log("%s share %s (%s)" % (fname, c, name), "%.1f%%" % sh)
    log("%s sum kl_%d / sum |kl|" % (fname, a.cat),
        "%.3f / %.3f" % (float(f["kl_%d" % a.cat].sum()), tot))

    # ------------------------------------------------------------ cis-reach null (same rules as v1.0)
    d = {}
    for line in fetch_lines(a.diff_qcat, rchrom, rlo, rhi):
        fl = line.split("\t")
        m = QCAT_RE.search(fl[3])
        if not m:
            continue
        for v, c in json.loads(m.group(1)):
            if int(c) == a.cat:
                d[int(fl[1])] = float(v)
                break
    if not d:
        sys.exit("no bins of category %d in %s" % (a.cat, a.reach))
    rregs = [r for r in read_regions(a.regions, rchrom) if r[1] >= rlo and r[2] <= rhi]

    def wsum(lo, hi):
        return sum(d.get(b, 0.0) for b in range(lo - lo % a.bin, hi, a.bin) if lo <= b < hi)

    def mid_dist(lo, hi):
        return abs((lo + hi) // 2 - a.viewpoint)

    w = fhi - flo
    obs = wsum(flo, fhi)
    dist = mid_dist(flo, fhi)
    null, band, wins = [], [], []
    for s in range(rlo + (flo - rlo) % w, rhi - w + 1, w):
        e = s + w
        if any(not (e <= x1 or s >= x2) for _n, x1, x2 in rregs):
            continue
        x = wsum(s, e)
        null.append(x)
        wins.append((s, e, x, mid_dist(s, e)))
        if abs(mid_dist(s, e) - dist) <= a.band * max(dist, 1):
            band.append(x)
    null, band = np.array(null), np.array(band)
    k_all, k_band = int((null >= obs).sum()), int((band >= obs).sum())
    p_all = (1.0 + k_all) / (1.0 + len(null))
    p_band = (1.0 + k_band) / (1.0 + len(band)) if len(band) else float("nan")
    log("cis-null %s obs sum d (cat %d)" % (fname, a.cat), "%.4g" % obs)
    log("cis-null windows (all)", len(null))
    log("cis-null windows >= obs (all)", k_all)
    log("cis-null emp p %s-higher (all)" % a.label_a, "%.3g" % p_all)
    log("cis-null null mean", "%.4g" % null.mean())
    for s_, e_, x_, dd in sorted(wins, key=lambda t: -t[2]):
        if x_ < obs:
            break
        log("cis-null window >= obs", "%s:%d-%d sum %.4g dist_to_vp %d kb%s"
            % (rchrom, s_, e_, x_, dd // 1000, " (in band)" if abs(dd - dist) <= a.band * max(dist, 1) else ""))
    log("cis-null windows (band)", len(band))
    log("cis-null windows >= obs (band)", k_band)
    log("cis-null emp p %s-higher (band)" % a.label_a, "%.3g" % p_band)
    print("(q over the five regions is not recomputed here: see regional_4c_cis_null output)")

    # ------------------------------------------------------------ figure
    fig = plt.figure(figsize=(7.2, 7.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 1.15], hspace=0.55, wspace=0.35)
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, :], sharex=axA)
    axC = fig.add_subplot(gs[2, 0])
    axD = fig.add_subplot(gs[2, 1])
    ca, cb = "#1f4e79", "#c0392b"
    mb = 1e6

    shown = []
    for name, lo, hi in regs:
        if hi > zlo and lo < zhi:
            for ax in (axA, axB):
                ax.axvspan(lo / mb, hi / mb, color="#f2c14e" if name == fname else "#dddddd",
                           alpha=0.45 if name == fname else 0.35, lw=0, zorder=0)
            lab = SHORT.get(name, name.replace("_", " "))
            axA.text((lo + hi) / 2 / mb, 1.02 + 0.09 * (len(shown) % 2), lab, transform=axA.get_xaxis_transform(),
                     ha="center", va="bottom", fontsize=5.5)
            shown.append(name)
    vlo, vhi = [int(x) for x in a.vp_span.split("-")]

    xa, ya = bw_trace(a.bw_a, chrom, zlo, zhi, 10000)
    xb, yb = bw_trace(a.bw_b, chrom, zlo, zhi, 10000)
    axA.step(xa / mb, ya, where="mid", color=ca, lw=0.9, label=a.label_a)
    axA.step(xb / mb, yb, where="mid", color=cb, lw=0.9, label=a.label_b)
    axA.plot([vlo / mb, vhi / mb], [0.02, 0.02], transform=axA.get_xaxis_transform(), color="k", lw=4,
             solid_capstyle="butt")
    axA.text((vlo + vhi) / 2 / mb, 0.06, "viewpoint", transform=axA.get_xaxis_transform(), ha="center",
             fontsize=5)
    axA.set_ylabel("RC 4C (O/E)", fontsize=7)
    axA.legend(fontsize=6, frameon=False, loc="upper left")
    axA.tick_params(labelsize=6, labelbottom=False)
    axA.set_title("A", loc="left", fontsize=9, fontweight="bold", pad=10)

    y = -np.log10(z[c_p].clip(lower=1e-300)) * np.where(z["_sign"] < 0, -1, 1)
    sig = z[c_q] < 0.05
    axB.bar(z[c_start] / mb, y, width=a.bin / mb, color=np.where(y >= 0, ca, cb), lw=0)
    if sig.any():
        axB.scatter(z.loc[sig, c_start] / mb, y[sig], s=4, color="k", zorder=3, label="q < 0.05")
    axB.axhline(0, color="k", lw=0.4)
    for t in (-np.log10(0.05), np.log10(0.05)):
        axB.axhline(t, color="#888888", lw=0.4, ls=":")
    axB.set_ylabel("signed -log10 p\n(up = %s higher)" % a.label_a, fontsize=7)
    axB.set_xlabel("%s (Mb)" % chrom, fontsize=7)
    axB.set_xlim(zlo / mb, zhi / mb)
    axB.tick_params(labelsize=6)
    axB.set_title("B", loc="left", fontsize=9, fontweight="bold")

    order = sorted(shares, key=lambda s: -s[2])
    axC.barh([s[0] for s in order][::-1], [s[2] for s in order][::-1],
             color=[s[1] if s[1].lower() not in ("#ffffff", "white") else "#bbbbbb" for s in order][::-1],
             edgecolor="#444444", lw=0.3)
    for i, s in enumerate(order[::-1]):
        axC.text(s[2] + 1, i, "%.1f%%" % s[2], va="center", fontsize=5.5)
    axC.set_xlim(0, 115)
    axC.set_xlabel("share of summed |kl| over %s bins (%%)" % fname, fontsize=6.5)
    axC.tick_params(labelsize=6)
    axC.set_title("C", loc="left", fontsize=9, fontweight="bold")

    bins = np.linspace(min(null.min(), obs), max(null.max(), obs), 40)
    axD.hist(null, bins=bins, color="#cccccc", label="all windows (n=%d)" % len(null))
    if len(band):
        axD.hist(band, bins=bins, color="#555555", label="distance band (n=%d)" % len(band))
    axD.axvline(obs, color=cb, lw=1.2)
    axD.text(obs, axD.get_ylim()[1] * 0.92, " %s\n p=%.3g\n band p=%.3g" % (fname, p_all, p_band),
             color=cb, fontsize=5.5, ha="right" if obs > np.median(bins) else "left", va="top")
    axD.set_yscale("log")
    axD.set_xlabel("window sum of 4C differential (%s - %s)" % (a.label_a, a.label_b), fontsize=6.5)
    axD.set_ylabel("windows", fontsize=6.5)
    axD.legend(fontsize=5.5, frameon=False, loc="center right")
    axD.tick_params(labelsize=6)
    axD.set_title("D", loc="left", fontsize=9, fontweight="bold")

    for ext in ("pdf", "png"):
        fig.savefig("%s.%s" % (a.out, ext), dpi=300, bbox_inches="tight")
    with open(a.out + "_numbers.tsv", "w") as fh:
        fh.write("quantity\tvalue\n")
        for k, v in nums:
            fh.write("%s\t%s\n" % (k, v))
    print("wrote %s.pdf, %s.png, %s_numbers.tsv" % (a.out, a.out, a.out))


if __name__ == "__main__":
    main()
