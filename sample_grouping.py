#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : sample_grouping.py
# Version  : 1.0.0
# Date     : 2026-12-28
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Do the samples group by condition WITHOUT the RNA tracks?
#
# Question (Nina, 2026-12-28): is it a strength of BEARING that samples made
# of libraries from different labs and assay types still have replicates
# that are more like each other than like another condition? The replicate
# agreement of the scores is carried mostly by RNA, so the claim is only
# worth making if it survives leaving RNA out.
#
# Input: the <prefix>.spearman.tsv matrices that bigwig_correlation.py
# (1.0.1 / 1.1.0) already wrote: Spearman correlation between all tracks
# (labels "SAMPLE | ASSAY"), for the input BigWigs and for the per-track
# scores of a run. Nothing is recomputed from BigWigs or score files.
#
# Method: for a set of assays, the similarity of two samples is the MEAN
# over the assays of the set of the Spearman correlation of that assay
# between the two samples (every assay has one vote; no assay can dominate
# by magnitude). Track sets: all assays; without RNA; RNA only; without RNA
# and ATAC; every assay alone. For every matrix and track set:
#   nn_rep        samples whose nearest neighbour is their own replicate
#   margin_pos    conditions whose replicate similarity is higher than the
#                 similarity of either replicate to any sample of another
#                 condition
#   nn_merged     as nn_rep, with the conditions of --merge counted as ONE
#                 group (default DN,EbKO: the two differ only around Tcrb,
#                 so they are not expected to separate genome-wide)
#   mean_rep, mean_between   mean similarity of replicate pairs / of pairs
#                 from different conditions
#   ari_cond, ari_merged     adjusted Rand index of an average-linkage tree
#                 cut into as many groups as there are conditions / merged
#                 groups (1 = same grouping, 0 = chance); needs scipy
# By chance a sample's nearest neighbour is its replicate in 1 of 9 cases.
#
# EXPECTATIONS, fixed before any real output was seen (2026-12-28):
#   "Grouping by condition does not depend on RNA" holds if, on the SCORES
#   and the track set no_RNA, nn_merged is at least 9 of 10 samples and
#   pro-B and 3T3 both have a positive margin. It is "RNA-led" if nn_merged
#   is below 6 of 10 or pro-B has a negative margin. In between: "partly".
#   Pro-B is the case that tests labs: its two replicates use libraries of
#   different labs for CTCF, cohesin and H3K27ac. In DN, EbKO, DP and 3T3
#   both replicates of a track mostly come from one lab or batch, so pairing
#   there cannot tell condition from batch.
#
# Reads the matrices only; writes <out>.summary.tsv, <out>.detail.tsv and
# <out>.nearest.tsv (nearest neighbour of every sample per track set).
# ASCII only. Needs numpy; scipy only for the two ARI columns.
#
# Usage:
#   python3 sample_grouping.py A.spearman.tsv B.spearman.tsv ... \
#       [--merge DN,EbKO] [--sheet samples.tsv] --out folder/grouping
import argparse
import os
import re
import sys

import numpy as np

VERSION = "1.0.0"


def read_matrix(path):
    """Returns (labels, matrix) or None when the file is not a
    bigwig_correlation.py matrix (labels 'SAMPLE | ASSAY')."""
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


def main():
    ap = argparse.ArgumentParser(description="Sample grouping by condition with and without RNA, from bigwig_correlation.py matrices")
    ap.add_argument("matrices", nargs="+", help="<prefix>.spearman.tsv files of bigwig_correlation.py")
    ap.add_argument("--merge", default="DN,EbKO", help="conditions counted as one group in nn_merged (empty: none)")
    ap.add_argument("--sheet", default=None, help="optional sample sheet (columns sample, condition)")
    ap.add_argument("--rna-regex", default="RNA")
    ap.add_argument("--atac-regex", default="ATAC")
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
    summ = [["matrix", "track_set", "assays", "nn_rep", "margin_pos", "nn_merged", "mean_rep", "mean_between",
             "ari_cond", "ari_merged", "lowest_margin"]]
    det = [["matrix", "track_set", "condition", "replicate_r", "best_other_r", "best_other_pair", "margin"]]
    nnl = [["matrix", "track_set", "sample", "nearest", "r", "nearest_is_replicate"]]
    print("# sample_grouping.py %s; similarity = mean over the assays of a set of the per-assay Spearman" % VERSION)
    print("# between two samples; merged group: %s" % ("+".join(merge) if merge else "none"))
    used = 0
    for path in a.matrices:
        got = read_matrix(path)
        if got is None:
            print("# skipped (not a 'SAMPLE | ASSAY' matrix): %s" % path)
            continue
        labels, m = got
        samp = [l.split(" | ")[0] for l in labels]
        assay = [l.split(" | ")[1] for l in labels]
        samples = list(dict.fromkeys(samp))
        assays = list(dict.fromkeys(assay))
        idx = {(s, x): k for k, (s, x) in enumerate(zip(samp, assay))}
        if len(idx) != len(samples) * len(assays):
            print("# skipped (not every sample has every assay): %s" % path)
            continue
        cond = []
        for s in samples:
            mm = re.match(r"^(.+?)_rep[0-9]+$", s)
            cond.append(cond_of.get(s, mm.group(1) if mm else s))
        grp = ["+".join(merge) if (c in merge and len(merge) > 1) else c for c in cond]
        n = len(samples)
        if max(cond.count(c) for c in set(cond)) < 2:
            print("# skipped (no condition with two samples): %s" % path)
            continue
        used += 1
        per = {}
        for x in assays:
            k = [idx[(s, x)] for s in samples]
            per[x] = m[np.ix_(k, k)]
        rna = [x for x in assays if re.search(a.rna_regex, x, re.I)]
        non = [x for x in assays if x not in rna]
        non2 = [x for x in non if not re.search(a.atac_regex, x, re.I)]
        sets = [("all", assays)]
        if rna and non:
            sets += [("no_RNA", non), ("RNA_only", rna)]
        if non2 and len(non2) < len(non):
            sets.append(("no_RNA_no_ATAC", non2))
        sets += [("only:" + x, [x]) for x in assays]
        lab = path
        print("\n# matrix %s: %d tracks = %d samples x %d assays; conditions: %s" % (
            lab, len(labels), n, len(assays), ", ".join(dict.fromkeys(cond))))
        print("\t".join(summ[0][1:]))
        for name, xs in sets:
            sim = np.mean([per[x] for x in xs], axis=0)
            off = sim.copy()
            np.fill_diagonal(off, -np.inf)
            nn = off.argmax(axis=1)
            nn_rep = sum(cond[i] == cond[j] for i, j in enumerate(nn))
            nn_mrg = sum(grp[i] == grp[j] for i, j in enumerate(nn))
            for i, j in enumerate(nn):
                nnl.append([lab, name, samples[i], samples[j], "%.3f" % sim[i, j], "yes" if cond[i] == cond[j] else "no"])
            rep, btw, margins = [], [], []
            for c in dict.fromkeys(cond):
                mem = [i for i in range(n) if cond[i] == c]
                oth = [i for i in range(n) if cond[i] != c]
                if len(mem) < 2 or not oth:
                    continue
                rr = float(np.mean([sim[i, j] for i in mem for j in mem if i < j]))
                bi, bj = max(((i, j) for i in mem for j in oth), key=lambda t: sim[t[0], t[1]])
                bo = float(sim[bi, bj])
                rep.append(rr)
                margins.append((rr - bo, c))
                det.append([lab, name, c, "%.3f" % rr, "%.3f" % bo, "%s ~ %s" % (samples[bi], samples[bj]), "%.3f" % (rr - bo)])
            for i in range(n):
                for j in range(i + 1, n):
                    if cond[i] != cond[j]:
                        btw.append(sim[i, j])
            lo = min(margins)
            row = [lab, name, ",".join(xs), "%d/%d" % (nn_rep, n), "%d/%d" % (sum(mg > 0 for mg, _ in margins), len(margins)),
                   "%d/%d" % (nn_mrg, n), "%.3f" % np.mean(rep), "%.3f" % np.mean(btw),
                   "%.2f" % tree_ari(sim, cond), "%.2f" % tree_ari(sim, grp), "%.3f (%s)" % lo]
            summ.append(row)
            print("\t".join(row[1:]))
        print("# per condition, track sets no_RNA and no_RNA_no_ATAC: replicate r, best r to another condition, margin")
        for r in det[1:]:
            if r[0] == lab and r[1] in ("no_RNA", "no_RNA_no_ATAC"):
                print("\t".join(r[1:]))
    if not used:
        sys.exit("ERROR: no usable matrix among the %d files given" % len(a.matrices))
    for suffix, rows in ((".summary.tsv", summ), (".detail.tsv", det), (".nearest.tsv", nnl)):
        with open(a.out + suffix, "w") as fh:
            for r in rows:
                fh.write("\t".join(r) + "\n")
    print("\n# written: %s.summary.tsv, .detail.tsv, .nearest.tsv" % a.out)


if __name__ == "__main__":
    main()
