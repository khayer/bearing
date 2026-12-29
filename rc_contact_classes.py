#!/usr/bin/env python3
# rc_contact_classes.py
# Authors: Katharina E. Hayer (Nina) and Claude, co-created
# Version: 1.1.0   Date: 2026-12-28   (1.1.0: reads HiCExplorer .h5 maps through the hicmatrix package)
#
# Purpose
#   Test of the homotypic-interaction reading at Tcrb (Allyn et al. 2025, Figure 5C):
#   when the enhancer is deleted, do bins that are transcribed lose more contact with
#   the recombination center than silent bins, and is that separate from CTCF sites?
#
#   For two contact maps A and B (for example DN and EbKO) the script takes a viewpoint
#   (default: Dbeta1 to Cbeta2, chr6:41530000-41550000, which leaves out the bin of the
#   deleted enhancer), computes observed/expected contact of every bin of a target window
#   with the viewpoint in each map, and the change
#       delta = log2((OE_A + pseudo) / (OE_B + pseudo))      (positive = lost in B).
#   Target bins are classed by two things that are independent of the contact maps:
#     has_cbe      the bin holds the midpoint of a CTCF site of --cbe
#     transcribed  RNA value of the bin (mean over the --rna BigWigs) in the top
#                  --top-frac of window bins; silent = bottom --bottom-frac; the bins
#                  between are left out of the class comparison
#   Statistic S = median(delta | transcribed) - median(delta | silent), given for bins
#   without a CTCF site, for bins with one, and for all bins.
#   Reference for S: (1) circular shifts of the delta profile along the window against
#   the fixed classes (keeps the correlation of neighbouring bins; one-sided p for
#   "transcribed bins lose more"); (2) the same S for pairs of replicate maps of one
#   condition (--null), where no enhancer differs.
#   Also: Spearman correlation of delta with the RNA value, plain and after removing
#   distance to the viewpoint and CTCF-site presence (rank residuals).
#
# What it is not
#   Observed/expected removes the average distance decay of the chromosome, not the
#   domain structure of the locus. The classes are not randomised: silent bins are
#   mostly the trypsinogen stretches. Few bins (tens), so every p-value is coarse.
#
# Usage
#   python rc_contact_classes.py \
#     --cool DN=DN.cool EbKO=EbKO.cool \
#     --null DN=DN_rep1.cool,DN_rep2.cool --null EbKO=EbKO_rep1.cool,EbKO_rep2.cool \
#     --cbe annotations/cbe_mm10.bed --rna a_fwd.bw a_rev.bw b_fwd.bw b_rev.bw \
#     --out rc_contact
#   For .mcool give --resolution. A path ending in .h5 is read as a HiCExplorer matrix
#   (stored values are used as they are; needs the hicmatrix package, as h5_to_dchic.py).
#   Needs cooler, numpy, pandas, pyBigWig; scipy optional.
# ASCII only.

import argparse
import sys

import numpy as np
import pandas as pd

try:
    import cooler
except ImportError:
    sys.exit("ERROR: this script needs the cooler package")
try:
    import pyBigWig
except ImportError:
    sys.exit("ERROR: this script needs the pyBigWig package")

VERSION = "1.1.0"


def parse_region(text):
    chrom, rest = text.split(":")
    a, b = rest.replace(",", "").split("-")
    return chrom, int(a), int(b)


class H5Map(object):
    """A HiCExplorer .h5 matrix, read through hicmatrix (values as stored)."""

    def __init__(self, path):
        try:
            from hicmatrix import HiCMatrix as hm
        except ImportError:
            sys.exit("ERROR: reading %s needs the hicmatrix package (it ships with HiCExplorer)" % path)
        self.hic = hm.hiCMatrix(path)
        ci = self.hic.cut_intervals
        self.chroms = np.array([c[0].decode() if isinstance(c[0], bytes) else str(c[0]) for c in ci])
        self.starts = np.array([int(c[1]) for c in ci])
        ends = np.array([int(c[2]) for c in ci])
        self.binsize = int(np.median(ends - self.starts))
        nb = self.hic.nan_bins
        self.nan = np.zeros(len(ci), dtype=bool)
        if nb is not None and len(nb):
            self.nan[np.asarray(nb, dtype=int)] = True

    def chrom_matrix(self, chrom):
        idx = np.where(self.chroms == chrom)[0]
        if len(idx) == 0:
            sys.exit("ERROR: no %s in the h5 map" % chrom)
        lo, hi = idx.min(), idx.max() + 1
        mat = self.hic.matrix.tocsr()[lo:hi, lo:hi].tocsr()
        mat.data = np.nan_to_num(mat.data, nan=0.0)
        from scipy.sparse import triu, tril
        if tril(mat, k=-1).nnz == 0 and triu(mat, k=1).nnz > 0:
            mat = (mat + triu(mat, k=1).T).tocsr()
        valid = (~self.nan[lo:hi]) & (np.asarray(mat.sum(axis=1)).ravel() > 0)
        return mat, valid, False, self.starts[lo:hi]


def open_cool(path, resolution):
    if path.endswith(".h5"):
        return H5Map(path)
    if path.endswith(".mcool") or "::" in path:
        uri = path if "::" in path else "%s::/resolutions/%d" % (path, resolution)
        return cooler.Cooler(uri)
    return cooler.Cooler(path)


def load_chrom(clr, chrom, no_balance):
    """Sparse matrix of one chromosome, the valid-bin mask and whether it was balanced."""
    if isinstance(clr, H5Map):
        return clr.chrom_matrix(chrom)
    bins = clr.bins().fetch(chrom)
    balance = ("weight" in bins.columns) and (not no_balance)
    mat = clr.matrix(balance=balance, sparse=True).fetch(chrom).tocsr()
    mat.data = np.nan_to_num(mat.data, nan=0.0)
    if balance:
        valid = ~np.isnan(bins["weight"].to_numpy(dtype=float))
    else:
        valid = np.asarray(mat.sum(axis=1)).ravel() > 0
    return mat, valid, balance, bins["start"].to_numpy()


def expected_by_distance(mat, valid, max_bins):
    """Mean contact per bin separation over valid bin pairs."""
    n = mat.shape[0]
    exp = np.full(max_bins + 1, np.nan)
    for d in range(1, min(max_bins, n - 1) + 1):
        ok = valid[:-d] & valid[d:]
        if ok.sum() == 0:
            continue
        diag = np.asarray(mat.diagonal(d)).ravel()
        exp[d] = diag[ok].sum() / ok.sum()
    return exp


def oe_profile(clr, chrom, vp_lo, vp_hi, win_lo, win_hi, max_dist, no_balance):
    """Observed/expected contact of each window bin with the viewpoint bins (mean over them)."""
    res = clr.binsize
    mat, valid, balance, starts = load_chrom(clr, chrom, no_balance)
    max_bins = int(max_dist // res)
    exp = expected_by_distance(mat, valid, max_bins)
    vp = np.where((starts >= vp_lo) & (starts < vp_hi))[0]
    tg = np.where((starts >= win_lo) & (starts < win_hi))[0]
    if len(vp) == 0 or len(tg) == 0:
        sys.exit("ERROR: viewpoint or window holds no bin at resolution %d" % res)
    acc = np.zeros(len(tg))
    cnt = np.zeros(len(tg))
    raw = np.zeros(len(tg))
    for v in vp:
        if not valid[v]:
            continue
        row = np.asarray(mat[v, :].todense()).ravel()
        d = np.abs(tg - v)
        e = np.where(d <= max_bins, exp[np.minimum(d, max_bins)], np.nan)
        good = valid[tg] & np.isfinite(e) & (e > 0)
        acc[good] += row[tg][good] / e[good]
        raw[good] += row[tg][good]
        cnt[good] += 1
    oe = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan)
    return starts[tg], oe, raw, balance, int(valid[vp].sum()), len(vp)


def bin_means(bw_paths, chrom, starts, res):
    """Mean signal per bin, averaged over the BigWig files."""
    total = np.zeros(len(starts))
    for p in bw_paths:
        bw = pyBigWig.open(p)
        clen = bw.chroms().get(chrom)
        if clen is None:
            sys.exit("ERROR: %s has no %s" % (p, chrom))
        vals = []
        for s in starts:
            e = min(int(s) + res, clen)
            v = bw.stats(chrom, int(s), e, type="mean")[0]
            vals.append(0.0 if v is None or np.isnan(v) else float(v))
        bw.close()
        total += np.array(vals)
    return total / max(len(bw_paths), 1)


def read_bed(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else "."))
    return rows


def med_diff(delta, a, b):
    if a.sum() == 0 or b.sum() == 0:
        return np.nan
    return float(np.median(delta[a]) - np.median(delta[b]))


def shift_p(delta, a, b):
    """One-sided p for S under circular shifts of delta against the fixed classes."""
    obs = med_diff(delta, a, b)
    n = len(delta)
    if not np.isfinite(obs) or n < 3:
        return obs, np.nan, 0
    ge = 0
    for k in range(1, n):
        if med_diff(np.roll(delta, k), a, b) >= obs:
            ge += 1
    return obs, (1.0 + ge) / n, n - 1


def ranks(x):
    return pd.Series(x).rank().to_numpy()


def spearman(x, y):
    if len(x) < 3:
        return np.nan
    rx, ry = ranks(x), ranks(y)
    if rx.std() == 0 or ry.std() == 0:
        return np.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def partial_spearman(x, y, covs):
    """Spearman of x and y after removing covariates (least squares on ranks)."""
    if len(x) < len(covs) + 4:
        return np.nan
    z = np.column_stack([np.ones(len(x))] + [ranks(c) for c in covs])
    rx, ry = ranks(x), ranks(y)
    ex = rx - z @ np.linalg.lstsq(z, rx, rcond=None)[0]
    ey = ry - z @ np.linalg.lstsq(z, ry, rcond=None)[0]
    if ex.std() == 0 or ey.std() == 0:
        return np.nan
    return float(np.corrcoef(ex, ey)[0, 1])


def class_report(name, delta, tr, si, lines):
    obs, p, nshift = shift_p(delta, tr, si)
    line = "  %-22s transcribed n=%d median %.3f | silent n=%d median %.3f | S = %.3f | shift p = %s (%d shifts)" % (
        name, int(tr.sum()), np.median(delta[tr]) if tr.sum() else np.nan,
        int(si.sum()), np.median(delta[si]) if si.sum() else np.nan, obs,
        ("%.4f" % p) if np.isfinite(p) else "NA", nshift)
    try:
        from scipy.stats import mannwhitneyu
        if tr.sum() > 0 and si.sum() > 0:
            u = mannwhitneyu(delta[tr], delta[si], alternative="greater")
            line += " | Mann-Whitney one-sided p = %.4f" % u.pvalue
    except ImportError:
        pass
    lines.append(line)
    return obs


def main():
    ap = argparse.ArgumentParser(description="Contact change with a viewpoint by bin class (version %s)" % VERSION)
    ap.add_argument("--cool", nargs=2, required=True, metavar="LABEL=PATH",
                    help="two maps; delta is first against second")
    ap.add_argument("--null", action="append", default=[], metavar="LABEL=PATH1,PATH2",
                    help="replicate maps of one condition; repeat the option")
    ap.add_argument("--resolution", type=int, default=None, help="needed for .mcool")
    ap.add_argument("--viewpoint", default="chr6:41530000-41550000")
    ap.add_argument("--window", default="chr6:40880000-41500000")
    ap.add_argument("--cbe", required=True, help="BED of CTCF sites")
    ap.add_argument("--rna", nargs="+", required=True, help="RNA BigWigs (both strands, any libraries)")
    ap.add_argument("--top-frac", type=float, default=0.25)
    ap.add_argument("--bottom-frac", type=float, default=0.5)
    ap.add_argument("--max-distance", type=int, default=1500000)
    ap.add_argument("--pseudo", type=float, default=0.1, help="added to observed/expected before the ratio")
    ap.add_argument("--no-balance", action="store_true", help="use stored values even if weights exist")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    chrom, vlo, vhi = parse_region(args.viewpoint)
    wchrom, wlo, whi = parse_region(args.window)
    if wchrom != chrom:
        sys.exit("ERROR: viewpoint and window must be on one chromosome")
    labels, paths = zip(*[x.split("=", 1) for x in args.cool])

    prof = {}
    info = []
    res = None
    for lab, path in zip(labels, paths):
        clr = open_cool(path, args.resolution)
        res = clr.binsize
        starts, oe, raw, bal, nvp, nvp_all = oe_profile(clr, chrom, vlo, vhi, wlo, whi, args.max_distance, args.no_balance)
        prof[lab] = (starts, oe, raw)
        info.append("%s: %s | bin %d bp | balanced weights used: %s | viewpoint bins valid %d of %d | window bins with a value %d of %d" % (
            lab, path, res, bal, nvp, nvp_all, int(np.isfinite(oe).sum()), len(oe)))
    a, b = labels
    starts = prof[a][0]
    if len(prof[b][0]) != len(starts) or (prof[b][0] != starts).any():
        sys.exit("ERROR: the two maps do not share a bin grid")

    def delta_of(oe1, oe2):
        return np.log2((oe1 + args.pseudo) / (oe2 + args.pseudo))

    oe_a, oe_b = prof[a][1], prof[b][1]
    delta = delta_of(oe_a, oe_b)
    ok = np.isfinite(delta)

    cbe = read_bed(args.cbe)
    has_cbe = np.zeros(len(starts), dtype=bool)
    for c, s, e, _ in cbe:
        if c != chrom:
            continue
        mid = (s + e) // 2
        hit = (starts <= mid) & (mid < starts + res)
        has_cbe |= hit
    rna = bin_means(args.rna, chrom, starts, res)

    use = ok.copy()
    n_use = int(use.sum())
    order = np.argsort(-rna[use], kind="stable")
    idx = np.where(use)[0][order]
    n_top = int(round(args.top_frac * n_use))
    n_bot = int(round(args.bottom_frac * n_use))
    transcribed = np.zeros(len(starts), dtype=bool)
    silent = np.zeros(len(starts), dtype=bool)
    transcribed[idx[:n_top]] = True
    silent[idx[n_use - n_bot:]] = True
    dist = np.abs(starts + res // 2 - (vlo + vhi) // 2)

    out = pd.DataFrame({"chrom": chrom, "start": starts, "end": starts + res, "has_cbe": has_cbe.astype(int),
                        "rna_value": np.round(rna, 5), "transcribed": transcribed.astype(int),
                        "silent": silent.astype(int), "oe_%s" % a: np.round(oe_a, 4),
                        "oe_%s" % b: np.round(oe_b, 4), "delta_%s_vs_%s" % (a, b): np.round(delta, 4)})

    lines = ["rc_contact_classes.py %s" % VERSION,
             "viewpoint %s | window %s | pseudo %.3g | top %.2f = transcribed, bottom %.2f = silent" % (
                 args.viewpoint, args.window, args.pseudo, args.top_frac, args.bottom_frac),
             "RNA BigWigs: %d files" % len(args.rna)] + info
    lines.append("window bins used %d: with a CTCF site %d; transcribed %d (lowest RNA value %.4g); silent %d (highest %.4g)" % (
        n_use, int((has_cbe & use).sum()), int(transcribed.sum()),
        rna[transcribed].min() if transcribed.any() else np.nan, int(silent.sum()),
        rna[silent].max() if silent.any() else np.nan))
    lines.append("")
    lines.append("delta = log2((OE_%s + p) / (OE_%s + p)); positive = contact with the viewpoint lower in %s" % (a, b, b))
    lines.append("all window bins: median delta %.3f (n=%d)" % (float(np.median(delta[use])), n_use))

    def all_strata(d, head):
        lines.append(head)
        d_use = d[use]
        tr, si, cb = transcribed[use], silent[use], has_cbe[use]
        s1 = class_report("no CTCF site", d_use[~cb], tr[~cb], si[~cb], lines)
        class_report("with a CTCF site", d_use[cb], tr[cb], si[cb], lines)
        class_report("all bins", d_use, tr, si, lines)
        rho = spearman(d_use, rna[use])
        prho = partial_spearman(d_use, rna[use], [dist[use], cb.astype(float)])
        lines.append("  Spearman delta vs RNA value: %.3f; after distance and CTCF-site presence: %.3f (n=%d)" % (rho, prho, len(d_use)))
        return s1

    s_obs = all_strata(delta, "%s against %s:" % (a, b))

    s_null = []
    for item in args.null:
        lab, pair = item.split("=", 1)
        p1, p2 = pair.split(",")
        o = []
        for p in (p1, p2):
            clr = open_cool(p, args.resolution)
            st, oe, _, _, _, _ = oe_profile(clr, chrom, vlo, vhi, wlo, whi, args.max_distance, args.no_balance)
            if len(st) != len(starts) or (st != starts).any():
                sys.exit("ERROR: %s does not share the bin grid" % p)
            o.append(oe)
        dn = delta_of(o[0], o[1])
        out["delta_%s_rep1_vs_rep2" % lab] = np.round(dn, 4)
        dn = np.where(np.isfinite(dn), dn, 0.0)
        lines.append("")
        s_null.append(all_strata(dn, "replicate maps of %s, first against second (no enhancer difference):" % lab))

    lines.append("")
    if s_null:
        lines.append("S without a CTCF site: observed %.3f; replicate pairs %s" % (
            s_obs, ", ".join("%.3f" % abs(x) for x in s_null) + " (absolute values)"))
    else:
        lines.append("no replicate maps given: S has no replicate reference; read it as descriptive")
    out.to_csv(args.out + ".bins.tsv", sep="\t", index=False)
    with open(args.out + ".summary.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("wrote %s.bins.tsv and %s.summary.txt" % (args.out, args.out))


if __name__ == "__main__":
    main()
