#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : sample_grouping.py
# Version  : 1.1.0
# Date     : 2026-12-28 (1.1.0: reads the <prefix>.chromstats.npz of
#            bigwig_correlation.py 1.2.0 and adds a chromosome bootstrap and
#            leave-one-chromosome-out ranges; 1.0.0: matrices only)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Do the samples group by condition WITHOUT the RNA tracks?
#
# Question (Nina, 2026-12-28): is it a strength of BEARING that samples made
# of libraries from different labs and assay types still have replicates
# that are more like each other than like another condition?
#
# Input, either kind, any number of files:
#   <prefix>.spearman.tsv    Spearman matrix of bigwig_correlation.py (labels
#                            "SAMPLE | ASSAY"); point estimates only
#   <prefix>.chromstats.npz  per-chromosome rank sums and cross-products of
#                            bigwig_correlation.py 1.2.0; point estimates
#                            (identical to the matrix) plus intervals
# Nothing is recomputed from BigWigs or score files.
#
# Method: for a set of assays, the similarity of two samples is the MEAN
# over the assays of the set of the Spearman correlation of that assay
# between the two samples (every assay has one vote; no assay can dominate
# by magnitude). Track sets: all assays; without RNA; RNA only; without RNA
# and ATAC; every assay alone. For every input and track set:
#   nn_rep        samples whose nearest neighbour is their own replicate
#   margin_pos    conditions whose replicate similarity is higher than the
#                 similarity of either replicate to any sample of another
#                 condition (margin = replicate r minus the best such r)
#   nn_merged     as nn_rep, with the conditions of --merge counted as ONE
#                 group (default DN,EbKO: the two differ only around Tcrb,
#                 so they are not expected to separate genome-wide)
#   mean_rep, mean_between, ari_cond, ari_merged  as in 1.0.0 (ARI needs scipy)
# By chance a sample's nearest neighbour is its replicate in 1 of 9 cases.
#
# Intervals (npz input only). Windows next to each other are correlated, so
# windows are not resampled; CHROMOSOMES are. The ranks stay the genome-wide
# ranks; for a resample the correlation is recomputed from the summed
# per-chromosome statistics.
#   bootstrap     --boot resamples (default 2000, seed 1) of the chromosomes
#                 with replacement: median and 2.5 / 97.5 percentiles of
#                 nn_merged and of every margin, share of resamples with
#                 nn_merged of at least n-1 and of n, share with margin > 0
#   leave one out each chromosome left out once: smallest and largest value
#
# EXPECTATIONS, fixed 2026-12-28.
# (a) Before the first real output (1.0.0, chr1-19 and X): "holds without
#     RNA" if, on the SCORES and no_RNA, nn_merged is at least 9 of 10 and
#     pro-B and 3T3 have a positive margin; "RNA-led" if nn_merged is below
#     6 of 10 or pro-B has a negative margin. Result of that run: met
#     (10 of 10; pro-B +0.017), but pro-B negative on no_RNA_no_ATAC.
# (b) Before the autosome run with intervals, for the sentence in the paper:
#     - "the nearest neighbour of every sample was a sample of the same
#       biological group" stands if, for the input AND the scores, no_RNA has
#       nn_merged = 10 of 10 at the point estimate and at least 9 of 10 in
#       95% or more of the resamples. If not, give the count and its range.
#     - "the two pro-B replicates were not each other's nearest neighbours"
#       (no_RNA_no_ATAC) stands if the pro-B margin is negative at the point
#       estimate. If its 95% interval includes zero, say "not reliably".
#     - No claim rests on the pro-B margin of no_RNA (0.017 in run (a)).
#
# Reads only; writes <out>.summary.tsv, .detail.tsv, .nearest.tsv and, with
# npz input, .bootstrap.tsv. ASCII only. Needs numpy; scipy for the ARI.
#
# Usage:
#   python3 sample_grouping.py A.chromstats.npz B.spearman.tsv ... \
#       [--merge DN,EbKO] [--sheet samples.tsv] [--boot 2000] --out folder/grouping
import argparse
import os
import re
import sys

import numpy as np

VERSION = "1.1.0"


def read_matrix(path):
    """(labels, matrix) or None when the file is not a bigwig_correlation.py
    matrix (labels 'SAMPLE | ASSAY')."""
    with open(path) as fh:
        hd = fh.readline().rstrip("\n").split("\t")
        if len(hd) < 3 or not all(" | " in h for h in hd[1:]):
            return None
        labels = hd[1:]
        rows = []
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if len(f) != len(labels) + 1:
                sys.exit("ERROR: %s: a row has %d fields, expected %d" % (path, len(f), len(labels) + 1))
            rows.append([float(v) for v in f[1:]])
    m = np.array(rows, dtype=float)
    if m.shape != (len(labels), len(labels)):
        sys.exit("ERROR: %s: matrix is %s for %d labels" % (path, m.shape, len(labels)))
    return labels, m


def corr_from(st, w):
    """Correlation of the ranks over the chromosomes weighted by w (counts)."""
    w = np.asarray(w, dtype=float)
    n = float((w * st["n"]).sum())
    s = np.tensordot(w, st["sums"], axes=1)
    c = np.tensordot(w, st["cross"], axes=1)
    cov = c - np.outer(s, s) / n
    d = np.sqrt(np.clip(np.diag(cov), 0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        return cov / np.outer(d, d)


def adjusted_rand(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    n = len(a)
    ua, ia = np.unique(a, return_inverse=True)
    ub, ib = np.unique(b, return_inverse=True)
    t = np.zeros((len(ua), len(ub)))
    for i, j in zip(ia, ib):
        t[i, j] += 1
    c2 = lambda x: x * (x - 1) / 2.0
    s = c2(t).sum()
    sa = c2(t.sum(axis=1)).sum()
    sb = c2(t.sum(axis=0)).sum()
    exp = sa * sb / c2(n)
    mx = (sa + sb) / 2.0
    return float("nan") if mx == exp else (s - exp) / (mx - exp)


def tree_ari(sim, groups):
    try:
        from scipy.cluster.hierarchy import fcluster, linkage
        from scipy.spatial.distance import squareform
    except ImportError:
        return float("nan")
    d = 1.0 - sim
    d = (d + d.T) / 2.0
    np.fill_diagonal(d, 0.0)
    d[d < 0] = 0.0
    z = linkage(squareform(d, checks=False), method="average")
    k = len(set(groups))
    return adjusted_rand(fcluster(z, k, "maxclust"), [sorted(set(groups)).index(g) for g in groups])


def metrics(m, dz, full):
    """Per track set: counts and margins from the track-by-track matrix m."""
    out = {}
    n = len(dz["samples"])
    cond, grp = dz["cond"], dz["grp"]
    for name, xs in dz["sets"]:
        sim = np.mean([m[np.ix_(dz["idx"][x], dz["idx"][x])] for x in xs], axis=0)
        off = sim.copy()
        np.fill_diagonal(off, -np.inf)
        nn = off.argmax(axis=1)
        r = {"nn_rep": int(sum(cond[i] == cond[j] for i, j in enumerate(nn))),
             "nn_mrg": int(sum(grp[i] == grp[j] for i, j in enumerate(nn))), "margin": {}}
        rep = []
        for c in dz["conds"]:
            mem, oth = dz["mem"][c], dz["oth"][c]
            if len(mem) < 2 or not oth:
                continue
            rr = float(np.mean([sim[i, j] for i in mem for j in mem if i < j]))
            sub = sim[np.ix_(mem, oth)]
            k = int(sub.argmax())
            bi, bj = mem[k // len(oth)], oth[k % len(oth)]
            bo = float(sim[bi, bj])
            rep.append(rr)
            r["margin"][c] = (rr - bo, rr, bo, bi, bj)
        if full:
            r["nn"] = nn
            r["sim"] = sim
            r["mean_rep"] = float(np.mean(rep))
            r["mean_btw"] = float(np.mean([sim[i, j] for i in range(n) for j in range(i + 1, n) if cond[i] != cond[j]]))
            r["ari_cond"] = tree_ari(sim, cond)
            r["ari_mrg"] = tree_ari(sim, grp)
        out[name] = r
    return out


def main():
    ap = argparse.ArgumentParser(description="Sample grouping by condition with and without RNA, from bigwig_correlation.py output")
    ap.add_argument("inputs", nargs="+", help="<prefix>.chromstats.npz and / or <prefix>.spearman.tsv files")
    ap.add_argument("--merge", default="DN,EbKO", help="conditions counted as one group in nn_merged (empty: none)")
    ap.add_argument("--sheet", default=None, help="optional sample sheet (columns sample, condition)")
    ap.add_argument("--rna-regex", default="RNA")
    ap.add_argument("--atac-regex", default="ATAC")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args()

    cond_of = {}
    if a.sheet:
        with open(a.sheet) as fh:
            lines = [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]
        hd = lines[0].split("\t")
        for l in lines[1:]:
            r = dict(zip(hd, l.split("\t")))
            cond_of[r["sample"]] = r["condition"]
    merge = [c for c in a.merge.split(",") if c]

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    summ = [["input", "track_set", "assays", "nn_rep", "margin_pos", "nn_merged", "mean_rep", "mean_between",
             "ari_cond", "ari_merged", "lowest_margin"]]
    det = [["input", "track_set", "condition", "replicate_r", "best_other_r", "best_other_pair", "margin"]]
    nnl = [["input", "track_set", "sample", "nearest", "r", "nearest_is_replicate"]]
    boo = [["input", "track_set", "quantity", "point", "boot_median", "boot_2.5", "boot_97.5", "share", "loo_min", "loo_max"]]
    print("# sample_grouping.py %s; similarity = mean over the assays of a set of the per-assay Spearman" % VERSION)
    print("# between two samples; merged group: %s" % ("+".join(merge) if merge else "none"))
    used = 0
    for path in a.inputs:
        st = None
        if path.endswith(".npz"):
            z = np.load(path, allow_pickle=False)
            labels = [str(x) for x in z["labels"]]
            st = {"n": z["n"].astype(float), "sums": z["sums"].astype(float), "cross": z["cross"].astype(float),
                  "chroms": [str(x) for x in z["chroms"]]}
            m = corr_from(st, np.ones(len(st["n"])))
        else:
            got = read_matrix(path)
            if got is None:
                print("# skipped (not a 'SAMPLE | ASSAY' matrix): %s" % path)
                continue
            labels, m = got
        samp = [l.split(" | ")[0] for l in labels]
        assay = [l.split(" | ")[1] for l in labels]
        samples = list(dict.fromkeys(samp))
        assays = list(dict.fromkeys(assay))
        pos = {(s, x): k for k, (s, x) in enumerate(zip(samp, assay))}
        if len(pos) != len(samples) * len(assays):
            print("# skipped (not every sample has every assay): %s" % path)
            continue
        cond = []
        for s in samples:
            mm = re.match(r"^(.+?)_rep[0-9]+$", s)
            cond.append(cond_of.get(s, mm.group(1) if mm else s))
        if max(cond.count(c) for c in set(cond)) < 2:
            print("# skipped (no condition with two samples): %s" % path)
            continue
        used += 1
        n = len(samples)
        grp = ["+".join(merge) if (c in merge and len(merge) > 1) else c for c in cond]
        rna = [x for x in assays if re.search(a.rna_regex, x, re.I)]
        non = [x for x in assays if x not in rna]
        non2 = [x for x in non if not re.search(a.atac_regex, x, re.I)]
        sets = [("all", assays)]
        if rna and non:
            sets += [("no_RNA", non), ("RNA_only", rna)]
        if non2 and len(non2) < len(non):
            sets.append(("no_RNA_no_ATAC", non2))
        sets += [("only:" + x, [x]) for x in assays]
        conds = list(dict.fromkeys(cond))
        dz = {"samples": samples, "cond": cond, "grp": grp, "sets": sets, "conds": conds,
              "idx": {x: [pos[(s, x)] for s in samples] for x in assays},
              "mem": {c: [i for i in range(n) if cond[i] == c] for c in conds},
              "oth": {c: [i for i in range(n) if cond[i] != c] for c in conds}}
        lab = path
        where = ("%d chromosomes: %s" % (len(st["chroms"]), ",".join(st["chroms"]))) if st else "matrix file, no intervals"
        print("\n# input %s: %d tracks = %d samples x %d assays; conditions: %s; %s" % (
            lab, len(labels), n, len(assays), ", ".join(conds), where))
        pt = metrics(m, dz, True)
        print("\t".join(summ[0][1:]))
        for name, xs in sets:
            r = pt[name]
            mg = [(v[0], c) for c, v in r["margin"].items()]
            row = [lab, name, ",".join(xs), "%d/%d" % (r["nn_rep"], n), "%d/%d" % (sum(v > 0 for v, _ in mg), len(mg)),
                   "%d/%d" % (r["nn_mrg"], n), "%.3f" % r["mean_rep"], "%.3f" % r["mean_btw"],
                   "%.2f" % r["ari_cond"], "%.2f" % r["ari_mrg"], "%.3f (%s)" % min(mg)]
            summ.append(row)
            print("\t".join(row[1:]))
            for i, j in enumerate(r["nn"]):
                nnl.append([lab, name, samples[i], samples[j], "%.3f" % r["sim"][i, j], "yes" if cond[i] == cond[j] else "no"])
            for c, (d, rr, bo, bi, bj) in r["margin"].items():
                det.append([lab, name, c, "%.3f" % rr, "%.3f" % bo, "%s ~ %s" % (samples[bi], samples[bj]), "%.3f" % d])
        show = [s for s, _ in sets if s in ("all", "no_RNA", "RNA_only", "no_RNA_no_ATAC")]
        print("# per condition, track sets no_RNA and no_RNA_no_ATAC: replicate r, best r to another condition, margin")
        for r in det[1:]:
            if r[0] == lab and r[1] in ("no_RNA", "no_RNA_no_ATAC"):
                print("\t".join(r[1:]))
        if st is None:
            continue
        k = len(st["n"])
        rng = np.random.default_rng(a.seed)
        bs = [metrics(corr_from(st, np.bincount(rng.integers(0, k, k), minlength=k)), dz, False) for _ in range(a.boot)]
        lo = [metrics(corr_from(st, np.array([0.0 if j == i else 1.0 for j in range(k)])), dz, False) for i in range(k)]
        print("# chromosome bootstrap (%d resamples of %d chromosomes, seed %d) and leave-one-chromosome-out" % (a.boot, k, a.seed))
        print("\t".join(boo[0][1:]))
        for name in show:
            for key, text in (("nn_mrg", "nn_merged"), ("nn_rep", "nn_rep")):
                b = np.array([x[name][key] for x in bs], dtype=float)
                l = [x[name][key] for x in lo]
                share = "%.3f at least %d; %.3f all %d" % ((b >= n - 1).mean(), n - 1, (b == n).mean(), n)
                row = [lab, name, text, "%d/%d" % (pt[name][key], n), "%g" % np.median(b), "%g" % np.percentile(b, 2.5),
                       "%g" % np.percentile(b, 97.5), share, "%d" % min(l), "%d" % max(l)]
                boo.append(row)
                print("\t".join(row[1:]))
            for c in pt[name]["margin"]:
                b = np.array([x[name]["margin"][c][0] for x in bs])
                l = [x[name]["margin"][c][0] for x in lo]
                row = [lab, name, "margin " + c, "%.3f" % pt[name]["margin"][c][0], "%.3f" % np.median(b),
                       "%.3f" % np.percentile(b, 2.5), "%.3f" % np.percentile(b, 97.5),
                       "%.3f positive" % (b > 0).mean(), "%.3f" % min(l), "%.3f" % max(l)]
                boo.append(row)
                print("\t".join(row[1:]))
    if not used:
        sys.exit("ERROR: no usable input among the %d files given" % len(a.inputs))
    outs = [(".summary.tsv", summ), (".detail.tsv", det), (".nearest.tsv", nnl)]
    if len(boo) > 1:
        outs.append((".bootstrap.tsv", boo))
    for suffix, rows in outs:
        with open(a.out + suffix, "w") as fh:
            for r in rows:
                fh.write("\t".join(r) + "\n")
    print("\n# written: %s%s" % (a.out, ", ".join(s for s, _ in outs)))


if __name__ == "__main__":
    main()
