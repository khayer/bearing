#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# File:     cluster_recheck.py
# Authors:  Katharina E. Hayer (Nina) and Claude (co-created)
# Version:  1.2.0
# Date:     2026-12-18
# Purpose:  Take the clustered regions of one comparison (output of
#           hit_pattern_catalogue.py) and ask what the SAME bins do in other
#           comparisons. Use: is a cluster found in DN vs 3T3 also there in
#           EbKO vs 3T3 (same stage, other libraries), and does it show up
#           in DN vs EbKO (where a stage-specific signal should be absent)?
# Method:   per region, the window = anchor bin +- FLANK bins. Focus tracks
#           of a cluster = lead tracks of at least 5 percent of its regions.
#           Focus value = sum of the focus-track differential over the
#           window (bins missing from a stats table count as zero: they were
#           below the testing floor in that comparison).
# Input:    --regions  <prefix>.<set>.regions.tsv
#           --orig     the stats.tsv the regions came from
#           --other    LABEL=stats.tsv (repeat)
# 1.1.0:    also reads the independent-scoring tables (kl_<track name>
#           columns, about ten million rows); track names are then taken
#           from the --orig table. Less memory.
# 1.2.0:    --by lead_track groups the regions by their lead track instead
#           of by cluster, and the focus is then that one track. Track
#           names are matched loosely ("RNA+" = "RNAseq +"), so regions of a
#           production run can be looked up in independent-scoring tables.
# Needs:    numpy, pandas.
# ---------------------------------------------------------------------------
"""Re-examine clustered regions in other comparisons."""

import argparse
import sys

import numpy as np
import pandas as pd

VERSION = "1.2.0"
DEF_NAMES = "ATAC,RNA+,RNA-,CTCF,Cohesin,H3K27ac"


def norm(name):
    return str(name).lower().replace("seq", "").replace(" ", "")


def kl_columns(head):
    kl_cols = [c for c in head if c.startswith("kl_")]
    if all(c[3:].isdigit() for c in kl_cols):
        return sorted(kl_cols, key=lambda c: int(c[3:])), None
    return kl_cols, [c[3:] for c in kl_cols]


def load(path, n_tracks):
    head = list(pd.read_csv(path, sep="\t", nrows=0).columns)
    kl_cols, _ = kl_columns(head)
    if n_tracks and len(kl_cols) != n_tracks:
        sys.exit("%s: %d kl_ columns, expected %d" % (path, len(kl_cols),
                                                      n_tracks))
    sig_col = [c for c in head if c.startswith("significant_fdr")][0]
    dtypes = {c: "float32" for c in kl_cols}
    dtypes["chrom"] = "category"
    df = pd.read_csv(path, sep="\t", dtype=dtypes,
                     usecols=["chrom", "start", "end", "pval", sig_col]
                     + kl_cols)
    kl = df[kl_cols].to_numpy(dtype=np.float32)
    kl[~np.isfinite(kl)] = 0.0
    sig = df[sig_col].astype(str).str.strip().str.lower()
    bh = sig.isin(["1", "1.0", "true", "yes"]).to_numpy()
    pv = df["pval"].to_numpy(dtype=float)
    starts = df["start"].to_numpy()
    lut = {}
    for chrom, idx in df.groupby("chrom", sort=False,
                                 observed=True).indices.items():
        s = starts[idx]
        order = np.argsort(s, kind="stable")
        lut[str(chrom)] = (s[order], idx[order])
    binsize = int(np.median(df["end"].to_numpy()[:100000]
                            - starts[:100000]))
    return {"kl": kl, "bh": bh, "pv": pv, "lut": lut, "bin": binsize,
            "n": len(df)}


def window_stats(tab, chrom, anchor, flank, focus):
    """focus value, any bin tested, min p, any BH over the window."""
    d = tab["lut"].get(str(chrom))
    if d is None:
        return 0.0, False, 1.0, False
    pos = anchor + np.arange(-flank, flank + 1) * tab["bin"]
    j = np.minimum(np.searchsorted(d[0], pos), len(d[0]) - 1)
    ok = d[0][j] == pos
    if not ok.any():
        return 0.0, False, 1.0, False
    rows = d[1][j[ok]]
    return (float(tab["kl"][rows][:, focus].sum()), True,
            float(tab["pv"][rows].min()), bool(tab["bh"][rows].any()))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--orig", required=True)
    ap.add_argument("--other", action="append", required=True,
                    help="LABEL=stats.tsv")
    ap.add_argument("--names", default=DEF_NAMES)
    ap.add_argument("--by", default="cluster",
                    choices=["cluster", "lead_track"],
                    help="group the regions by cluster or by lead track")
    ap.add_argument("--flank", type=int, default=3)
    ap.add_argument("--p-nominal", type=float, default=0.05)
    ap.add_argument("--out", required=True, help="output TSV (per region)")
    args = ap.parse_args()

    print("cluster_recheck.py %s" % VERSION)
    head = list(pd.read_csv(args.orig, sep="\t", nrows=0).columns)
    names = kl_columns(head)[1] or [s.strip() for s in args.names.split(",")]
    reg = pd.read_csv(args.regions, sep="\t", dtype={"chrom": str})
    for c in ("chrom", "anchor_start", "cluster", "lead_track"):
        if c not in reg.columns:
            sys.exit("regions table lacks column %s" % c)
    orig = load(args.orig, len(names))
    others = []
    for spec in args.other:
        label, path = spec.split("=", 1)
        others.append((label, load(path, len(names))))
        print("loaded %s: %d tested bins" % (label, others[-1][1]["n"]))

    index_of = {norm(n): i for i, n in enumerate(names)}
    reg["group"] = reg[args.by].astype(str)
    focus_of = {}
    for c, sub in reg.groupby("group"):
        share = sub["lead_track"].value_counts(normalize=True)
        keep = [index_of[norm(t)] for t, s in share.items()
                if s >= 0.05 and norm(t) in index_of]
        if not keep:
            print("NOTE: group %s: no lead track matched a column; using "
                  "all tracks" % c)
        focus_of[c] = keep or list(range(len(names)))

    rows = []
    for r in reg.itertuples(index=False):
        focus = focus_of[r.group]
        v0, _, _, _ = window_stats(orig, r.chrom, int(r.anchor_start),
                                   args.flank, focus)
        row = [r.chrom, int(r.anchor_start), r.group, r.lead_track, v0]
        for _, tab in others:
            v, tested, minp, anybh = window_stats(
                tab, r.chrom, int(r.anchor_start), args.flank, focus)
            row += [v, int(tested), minp, int(anybh)]
        rows.append(row)
    cols = ["chrom", "anchor_start", "group", "lead_track", "orig_value"]
    for label, _ in others:
        cols += [label + "_value", label + "_tested", label + "_minp",
                 label + "_bh"]
    out = pd.DataFrame(rows, columns=cols)
    out.to_csv(args.out, sep="\t", index=False)

    print("\nfocus tracks per %s (lead track of >= 5 percent of its "
          "regions):" % args.by)
    for c in sorted(focus_of):
        print("  %s: %s" % (c, ", ".join(names[t] for t in focus_of[c])))
    print("\nPer cluster and comparison. tested = any window bin above the "
          "testing floor;\nsame_sign = focus value has the sign it has in "
          "the original comparison (of all regions);\nratio = median of "
          "other value / original value (untested regions count as 0).")
    print("group\tn\tcomparison\ttested_pct\tnominal_pct\tBH_pct\t"
          "same_sign_pct\topposite_pct\tmedian_orig\tmedian_other\t"
          "median_ratio")
    for c, sub in out.groupby("group"):
        n = len(sub)
        v0 = sub["orig_value"].to_numpy()
        for label, _ in others:
            v = sub[label + "_value"].to_numpy()
            tested = sub[label + "_tested"].to_numpy().astype(bool)
            nom = tested & (sub[label + "_minp"].to_numpy() < args.p_nominal)
            bh = sub[label + "_bh"].to_numpy().astype(bool)
            same = (np.sign(v) == np.sign(v0)) & (v != 0)
            opp = (np.sign(v) == -np.sign(v0)) & (v != 0)
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = np.where(v0 != 0, v / v0, np.nan)
            print("%s\t%d\t%s\t%.1f\t%.1f\t%.1f\t%.1f\t%.1f\t%.3f\t%.3f\t%.3f"
                  % (c, n, label, 100.0 * tested.mean(), 100.0 * nom.mean(),
                     100.0 * bh.mean(), 100.0 * same.mean(),
                     100.0 * opp.mean(), np.median(v0), np.median(v),
                     np.nanmedian(ratio)))
    print("\nwrote %s" % args.out)


if __name__ == "__main__":
    main()
