#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# File:     rad21_library_qc.py
# Authors:  Katharina E. Hayer (Nina) and Claude (co-created)
# Version:  1.0.0
# Date:     2026-12-18
# Purpose:  Compare coverage BigWigs of one assay (written for the Rad21
#           CUT&RUN / ChIP libraries, task S7a): how noisy is each library,
#           how high are its peaks relative to a reference pair, and which
#           libraries agree with each other.
# Method:   200 bp bin means on the chosen chromosomes; blacklisted bins
#           are set to zero in every library.
#           Per library: share of bins with signal, median non-zero value,
#           signal share of its top 1% bins, top 1% mean over the median
#           non-zero value ("signal to noise").
#           Consensus sites = bins in the top 1% of at least --min-libs
#           libraries. Peak height = median over the consensus sites of
#           library / mean of the reference libraries (--ref).
#           Between libraries: Spearman over the bins that are in the top
#           1% of any library, and the overlap (Jaccard) of the top 1% bins.
# Output:   <prefix>.per_library.tsv, <prefix>.spearman.tsv,
#           <prefix>.top1_jaccard.tsv, <prefix>.pdf (two heat maps).
# Needs:    numpy, pandas, matplotlib, scipy, pyBigWig.
# ---------------------------------------------------------------------------
"""QC across coverage BigWigs of one assay."""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import rankdata

VERSION = "1.0.0"


def read_bins(path, chroms, binsize):
    import pyBigWig
    bw = pyBigWig.open(path)
    sizes = bw.chroms()
    parts = []
    for c in chroms:
        if c not in sizes:
            sys.exit("%s has no chromosome %s" % (path, c))
        n = sizes[c] // binsize
        v = bw.stats(c, 0, n * binsize, nBins=n, type="mean")
        parts.append(np.array([0.0 if x is None else x for x in v]))
    bw.close()
    out = np.abs(np.concatenate(parts))
    out[~np.isfinite(out)] = 0.0
    return out, [sizes[c] // binsize for c in chroms]


def blacklist_mask(path, chroms, nbins, binsize):
    offs = dict(zip(chroms, np.concatenate([[0], np.cumsum(nbins)[:-1]])))
    lim = dict(zip(chroms, nbins))
    mask = np.zeros(int(np.sum(nbins)), dtype=bool)
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 3 or f[0] not in offs:
                continue
            a = int(f[1]) // binsize
            b = min((int(f[2]) - 1) // binsize, lim[f[0]] - 1)
            if b >= a:
                mask[offs[f[0]] + a: offs[f[0]] + b + 1] = True
    return mask


def heat(ax, mat, names, title, vmin, vmax):
    im = ax.imshow(mat, vmin=vmin, vmax=vmax, cmap="viridis")
    ax.set_xticks(range(len(names)))
    ax.set_yticks(range(len(names)))
    ax.set_xticklabels(names, rotation=90, fontsize=5)
    ax.set_yticklabels(names, fontsize=5)
    ax.set_title(title, fontsize=9)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("bigwigs", nargs="+")
    ap.add_argument("--ref", action="append", default=[],
                    help="reference library (file name as given; repeat)")
    ap.add_argument("--chroms", default="chr6,chr12")
    ap.add_argument("--bin", type=int, default=200)
    ap.add_argument("--blacklist", default="", help="BED of regions to zero")
    ap.add_argument("--top-pct", type=float, default=1.0)
    ap.add_argument("--min-libs", type=int, default=0,
                    help="libraries that must share a consensus site "
                         "(default: half of them, at least 2)")
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()

    print("rad21_library_qc.py %s" % VERSION)
    chroms = [c.strip() for c in args.chroms.split(",")]
    names = [os.path.basename(p).replace(".bw", "") for p in args.bigwigs]
    refs = [os.path.basename(r).replace(".bw", "") for r in args.ref]
    for r in refs:
        if r not in names:
            sys.exit("--ref %s is not among the BigWigs" % r)
    mats, nbins = [], None
    for p in args.bigwigs:
        v, nb = read_bins(p, chroms, args.bin)
        if nbins is not None and nb != nbins:
            sys.exit("%s: chromosome sizes differ from the first file" % p)
        nbins = nb
        mats.append(v)
    X = np.vstack(mats)
    if args.blacklist:
        m = blacklist_mask(args.blacklist, chroms, nbins, args.bin)
        X[:, m] = 0.0
        print("blacklist: %d of %d bins set to zero" % (m.sum(), X.shape[1]))
    else:
        print("WARNING: no --blacklist given; artefact regions are kept and "
              "can inflate the agreement between libraries")
    print("%d libraries, %d bins of %d bp on %s"
          % (len(names), X.shape[1], args.bin, ", ".join(chroms)))

    k = max(int(round(X.shape[1] * args.top_pct / 100.0)), 1)
    top = np.zeros(X.shape, dtype=bool)
    rows = []
    for i in range(len(names)):
        v = X[i]
        nz = v[v > 0]
        order = np.argsort(-v, kind="stable")[:k]
        top[i, order[v[order] > 0]] = True
        med = np.median(nz) if nz.size else float("nan")
        rows.append({"library": names[i],
                     "reference": "yes" if names[i] in refs else "",
                     "bins_with_signal_pct": 100.0 * nz.size / v.size,
                     "median_nonzero": med,
                     "top_bins_mean": v[order].mean(),
                     "signal_to_noise": v[order].mean() / med if med else float("nan"),
                     "signal_share_top_bins_pct": 100.0 * v[order].sum() / v.sum()
                     if v.sum() else float("nan")})
    need = args.min_libs or max(2, len(names) // 2)
    cons = top.sum(axis=0) >= need
    print("consensus sites (top %g%% in >= %d libraries): %d bins"
          % (args.top_pct, need, cons.sum()))
    if cons.sum() < 20:
        sys.exit("too few consensus sites; lower --min-libs")
    refmean = X[[names.index(r) for r in refs]].mean(axis=0) if refs else X.mean(axis=0)
    ok = cons & (refmean > 0)
    for i, r in enumerate(rows):
        r["consensus_sites_in_top_pct"] = 100.0 * (top[i] & cons).sum() / cons.sum()
        r["peak_height_vs_reference"] = float(np.median(X[i, ok] / refmean[ok]))
    per = pd.DataFrame(rows)
    per.to_csv(args.out_prefix + ".per_library.tsv", sep="\t", index=False,
               float_format="%.4g")

    union_top = top.any(axis=0)
    R = np.vstack([rankdata(X[i, union_top]) for i in range(len(names))])
    rho = np.corrcoef(R)
    inter = (top[:, None, :] & top[None, :, :]).sum(axis=2).astype(float)
    union = (top[:, None, :] | top[None, :, :]).sum(axis=2).astype(float)
    jac = np.divide(inter, union, out=np.zeros_like(inter), where=union > 0)
    pd.DataFrame(rho, index=names, columns=names).to_csv(
        args.out_prefix + ".spearman.tsv", sep="\t", float_format="%.3f")
    pd.DataFrame(jac, index=names, columns=names).to_csv(
        args.out_prefix + ".top1_jaccard.tsv", sep="\t", float_format="%.3f")

    size = max(6.0, 0.28 * len(names) + 3.0)
    fig, axes = plt.subplots(1, 2, figsize=(2 * size, size))
    heat(axes[0], rho, names, "Spearman over bins in any library's top %g%%" % args.top_pct, 0, 1)
    heat(axes[1], jac, names, "overlap of the top %g%% bins (Jaccard)"
         % args.top_pct, 0, max(0.5, float(jac[~np.eye(len(names), dtype=bool)].max())))
    fig.tight_layout()
    fig.savefig(args.out_prefix + ".pdf")

    pd.set_option("display.width", 250)
    print("\nPer library (reference = %s):" % (", ".join(refs) or "mean of all"))
    print(per.to_string(index=False, float_format=lambda x: "%.3g" % x))
    if refs:
        ri = [names.index(r) for r in refs]
        print("\nAgreement with the reference libraries (mean Spearman / "
              "mean top-bin overlap):")
        for i, n in enumerate(names):
            oth = [j for j in ri if j != i]
            if oth:
                print("%s\t%.3f\t%.3f" % (n, rho[i, oth].mean(), jac[i, oth].mean()))
    print("\nwrote %s.per_library.tsv, .spearman.tsv, .top1_jaccard.tsv, .pdf"
          % args.out_prefix)


if __name__ == "__main__":
    main()
