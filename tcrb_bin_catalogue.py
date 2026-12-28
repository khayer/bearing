#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : tcrb_bin_catalogue.py
# Version  : 1.0.0
# Date     : 2026-12-28
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Every tested 200 bp bin of a region (default: the Tcrb recombination
# domain, chr6:40,400,000-42,400,000) in every contrast, with the
# COMBINATION of tracks that carries its differential, and how common each
# combination is in the rest of the genome.
#
# Why: "which track leads" keeps one track per bin. This lists, per bin and
# contrast, every track that carries at least --share (default 0.2) of the
# bin's summed absolute per-track differential (l1), with its direction.
# Nothing is filtered out: every bin of the region that is tested in at
# least one contrast is in the tables; "interesting" is only a set of flags.
#
# Input: a folder of per-bin differential tables diff_<A>_vs_<B>.stats.tsv
# (or .main.stats.tsv, the autosome tables of filter_main_chroms.py).
# Columns used: chrom, start, end, pval, pval_adj_bh, significant_fdr*,
# bearing_score_tested (= l1) and kl_1..kl_N (per-track differential,
# positive = higher in the first-named condition A).
#
# Signature of a bin: the tracks with |kl_i| / l1 >= --share, in panel
# order, each with + (higher in A) or - (higher in B), joined by "|",
# e.g. "RNAp+", "CTCF+|COH+", "RNAp+|COH-". No track above --share: "diffuse".
#
# Output (prefix --out):
#   <out>.bins_long.tsv   one row per region bin x contrast
#   <out>.bins_wide.tsv   one row per region bin: p and signature per contrast,
#                         number of contrasts with p < --pthresh, features
#   <out>.patterns.tsv    per contrast x signature: bins in the region (tested,
#                         p < pthresh), in the locus window, genome-wide, the
#                         share of each, and the ratio region / genome
#   <out>.summary.txt     counts per contrast and the commonest signatures
# Flags per bin x contrast: p05 (p < --pthresh), bh (the table's own
# significant column), top1 (l1 in the top 1 percent of the tested bins of
# that table), run (length of the run of adjacent bins with p < pthresh and
# the same sign of the net differential).
#
# LIMITS, to keep in mind when reading the output:
#  - the ratio region / genome is descriptive. Neighbouring bins are not
#    independent, so no p-value is given for it.
#  - a signature that is common genome-wide in a contrast (for example
#    cohesin higher in DN, which follows the DN cohesin libraries) is not a
#    locus finding just because it also occurs in the region.
#  - the differential is between the means of two replicates per condition;
#    the p-value is the per-bin permutation p of the run.
#
# Usage:
#   python tcrb_bin_catalogue.py --tables DIR --out PREFIX \
#       [--region chr6:40400000-42400000] [--locus chr6:40790000-41690000] \
#       [--features a.bed b.bed ...] [--share 0.2] [--pthresh 0.05] \
#       [--track-names ATAC,RNAp,RNAm,CTCF,COH,K27]
# Reads the tables only; writes the four files. Python 3 with numpy.
# ASCII only.
import argparse
import csv
import glob
import os
import re
import sys

import numpy as np


def parse_region(s):
    m = re.match(r"^([^:]+):([0-9,]+)-([0-9,]+)$", s)
    if not m:
        sys.exit("cannot parse region %r" % s)
    return m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))


def read_features(paths):
    feats = []
    for p in paths or []:
        if not os.path.exists(p):
            print("WARNING: feature file not found, skipped: %s" % p, file=sys.stderr)
            continue
        stem = os.path.basename(p).rsplit(".", 1)[0]
        with open(p) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    f = line.split()
                if len(f) < 3:
                    continue
                try:
                    s, e = int(f[1]), int(f[2])
                except ValueError:
                    continue
                name = f[3] if len(f) > 3 and f[3] else stem
                feats.append((f[0], s, e, name))
    return feats


def annotate(chrom, start, end, feats):
    """Overlapping feature names, else the nearest feature and its distance."""
    over, best = [], None
    for c, s, e, name in feats:
        if c != chrom:
            continue
        if s < end and e > start:
            if name not in over:
                over.append(name)
        else:
            d = s - end if s >= end else start - e
            if best is None or d < best[0]:
                best = (d, name)
    if over:
        return ";".join(over), "", ""
    if best is None:
        return "", "", ""
    return "", best[1], str(best[0])


def signature(kl, l1, share, names):
    if l1 <= 0:
        return "diffuse", "", 0.0
    parts = []
    lead_i = int(np.argmax(np.abs(kl)))
    for i, v in enumerate(kl):
        if abs(v) / l1 >= share:
            parts.append(names[i] + ("+" if v > 0 else "-"))
    return ("|".join(parts) if parts else "diffuse"), names[lead_i], abs(kl[lead_i]) / l1


def main():
    ap = argparse.ArgumentParser(description="Per-bin catalogue of a region with track combinations.")
    ap.add_argument("--tables", required=True, help="folder with diff_*.stats.tsv tables")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--region", default="chr6:40400000-42400000")
    ap.add_argument("--locus", default="chr6:40790000-41690000", help="window flagged as in_locus")
    ap.add_argument("--features", nargs="*", default=[], help="BED files (name in column 4)")
    ap.add_argument("--share", type=float, default=0.2)
    ap.add_argument("--pthresh", type=float, default=0.05)
    ap.add_argument("--track-names", default="ATAC,RNAp,RNAm,CTCF,COH,K27")
    a = ap.parse_args()

    rc, rs, re_ = parse_region(a.region)
    lc, ls, le = parse_region(a.locus)
    feats = read_features(a.features)
    files = sorted(glob.glob(os.path.join(a.tables, "diff_*.stats.tsv")))
    if not files:
        sys.exit("no diff_*.stats.tsv in %s" % a.tables)

    long_rows, pat, totals = [], {}, {}
    contrasts = []
    for path in files:
        con = re.sub(r"^diff_", "", os.path.basename(path))
        con = re.sub(r"(\.main)?\.stats\.tsv$", "", con)
        contrasts.append(con)
        with open(path) as fh:
            rd = csv.reader(fh, delimiter="\t")
            head = next(rd)
            ix = {h: i for i, h in enumerate(head)}
            for need in ("chrom", "start", "end", "pval"):
                if need not in ix:
                    sys.exit("%s: no column %s" % (path, need))
            klc = sorted([h for h in head if re.match(r"^kl_\d+$", h)], key=lambda h: int(h[3:]))
            if not klc:
                sys.exit("%s: no kl_<n> columns; header: %s" % (path, ", ".join(head)))
            names = a.track_names.split(",")
            if len(names) != len(klc):
                sys.exit("%s has %d kl columns, --track-names has %d" % (path, len(klc), len(names)))
            ki = [ix[h] for h in klc]
            sigc = next((h for h in head if h.lower().startswith("significant_fdr")), None)
            ci, si, ei, pi = ix["chrom"], ix["start"], ix["end"], ix["pval"]
            ai = ix.get("pval_adj_bh")
            gsig, gl1, reg = [], [], []
            for f in rd:
                kl = [float(f[i]) for i in ki]
                l1 = sum(abs(v) for v in kl)
                sg, lead, lshare = signature(kl, l1, a.share, names)
                gsig.append(sg)
                gl1.append(l1)
                if f[ci] == rc:
                    s = int(f[si])
                    if rs <= s < re_:
                        reg.append((s, int(f[ei]), float(f[pi]), f[ai] if ai is not None else "",
                                    f[ix[sigc]] if sigc else "", kl, l1, sg, lead, lshare, len(gl1) - 1))
            gl1 = np.asarray(gl1)
            n_g = gl1.size
            top1 = float(np.quantile(gl1, 0.99)) if n_g else float("inf")
            gcount = {}
            for sg in gsig:
                gcount[sg] = gcount.get(sg, 0) + 1
            # runs of adjacent bins with p < pthresh and the same sign of the net differential
            reg.sort()
            runlen = {}
            i = 0
            while i < len(reg):
                s, e, p, _, _, kl, _, _, _, _, _ = reg[i]
                if p >= a.pthresh:
                    i += 1
                    continue
                sign = 1 if sum(kl) > 0 else -1
                j = i
                while (j + 1 < len(reg) and reg[j + 1][0] == reg[j][1] and reg[j + 1][2] < a.pthresh
                       and (1 if sum(reg[j + 1][5]) > 0 else -1) == sign):
                    j += 1
                for k in range(i, j + 1):
                    runlen[reg[k][0]] = j - i + 1
                i = j + 1
            n_reg = len(reg)
            n_p = sum(1 for r in reg if r[2] < a.pthresh)
            n_bh = sum(1 for r in reg if r[4] == "1")
            n_loc = sum(1 for r in reg if rc == lc and ls <= r[0] < le)
            totals[con] = (n_g, n_reg, n_loc, n_p, n_bh, top1)
            for s, e, p, padj, sig, kl, l1, sg, lead, lshare, _ in reg:
                inloc = int(rc == lc and ls <= s < le)
                ov, near, dist = annotate(rc, s, e, feats)
                long_rows.append([rc, s, e, con, "%.6g" % p, padj, sig if sig else "", int(p < a.pthresh),
                                  int(l1 >= top1), runlen.get(s, 0), "+" if sum(kl) > 0 else "-",
                                  "%.4f" % l1, sg, lead, "%.3f" % lshare, inloc, ov, near, dist]
                                 + ["%.4f" % v for v in kl])
                key = (con, sg)
                d = pat.setdefault(key, [0, 0, 0, 0])
                d[0] += 1
                d[1] += int(p < a.pthresh)
                d[2] += inloc
                d[3] += int(inloc and p < a.pthresh)
            for sg, n in gcount.items():
                pat.setdefault((con, sg), [0, 0, 0, 0])
            pat["__g__" + con] = gcount
        print("%s: %d tested bins genome-wide, %d in the region (%d with p < %g, %d BH)"
              % (con, n_g, n_reg, n_p, a.pthresh, n_bh), file=sys.stderr)

    names = a.track_names.split(",")
    with open(a.out + ".bins_long.tsv", "w") as fh:
        fh.write("\t".join(["chrom", "start", "end", "contrast", "pval", "pval_adj_bh", "bh", "p05", "top1",
                            "run", "net_sign", "l1", "signature", "lead", "lead_share", "in_locus",
                            "features", "nearest_feature", "distance"] + ["d_" + n for n in names]) + "\n")
        for r in sorted(long_rows, key=lambda r: (r[1], r[3])):
            fh.write("\t".join(str(x) for x in r) + "\n")

    by_bin = {}
    for r in long_rows:
        by_bin.setdefault(r[1], {})[r[3]] = r
    with open(a.out + ".bins_wide.tsv", "w") as fh:
        cols = ["chrom", "start", "end", "in_locus", "features", "nearest_feature", "distance",
                "n_contrasts_tested", "n_contrasts_p05", "n_contrasts_bh", "any_top1"]
        for con in contrasts:
            cols += ["p_" + con, "sig_" + con]
        fh.write("\t".join(cols) + "\n")
        for s in sorted(by_bin):
            d = by_bin[s]
            any_r = next(iter(d.values()))
            row = [rc, s, any_r[2], any_r[15], any_r[16], any_r[17], any_r[18], len(d),
                   sum(r[7] for r in d.values()), sum(1 for r in d.values() if r[6] == "1"),
                   int(any(r[8] for r in d.values()))]
            for con in contrasts:
                if con in d:
                    row += [d[con][4], d[con][12]]
                else:
                    row += ["", ""]
            fh.write("\t".join(str(x) for x in row) + "\n")

    with open(a.out + ".patterns.tsv", "w") as fh:
        fh.write("\t".join(["contrast", "signature", "n_tracks", "region_tested", "region_p05", "locus_tested",
                            "locus_p05", "genome_tested", "share_of_region", "share_of_genome",
                            "ratio_region_to_genome"]) + "\n")
        for con in contrasts:
            n_g, n_reg = totals[con][0], totals[con][1]
            g = pat["__g__" + con]
            keys = sorted([k for k in pat if isinstance(k, tuple) and k[0] == con],
                          key=lambda k: (-pat[k][1], -pat[k][0], -g.get(k[1], 0)))
            for k in keys:
                d = pat[k]
                ng = g.get(k[1], 0)
                sr = d[0] / n_reg if n_reg else 0.0
                sgn = ng / n_g if n_g else 0.0
                fh.write("\t".join([con, k[1], str(0 if k[1] == "diffuse" else k[1].count("|") + 1), str(d[0]),
                                    str(d[1]), str(d[2]), str(d[3]), str(ng), "%.5f" % sr, "%.5f" % sgn,
                                    ("%.2f" % (sr / sgn)) if sgn > 0 and d[0] else ""]) + "\n")

    with open(a.out + ".summary.txt", "w") as fh:
        fh.write("tcrb_bin_catalogue.py 1.0.0  region %s  locus %s  share >= %g  p < %g\n"
                 % (a.region, a.locus, a.share, a.pthresh))
        fh.write("tracks: %s; + = higher in the first-named condition\n" % ", ".join(names))
        fh.write("bins of the region tested in at least one contrast: %d; with p < %g in at least one: %d\n\n"
                 % (len(by_bin), a.pthresh, sum(1 for d in by_bin.values() if any(r[7] for r in d.values()))))
        for con in contrasts:
            n_g, n_reg, n_loc, n_p, n_bh, top1 = totals[con]
            fh.write("== %s  genome %d tested; region %d tested (%d in the locus window), %d p < %g, %d BH; "
                     "top-1%% l1 threshold %.3f\n" % (con, n_g, n_reg, n_loc, n_p, a.pthresh, n_bh, top1))
            g = pat["__g__" + con]
            keys = sorted([k for k in pat if isinstance(k, tuple) and k[0] == con and pat[k][0] > 0],
                          key=lambda k: (-pat[k][1], -pat[k][0]))[:12]
            fh.write("   %-34s %8s %8s %10s %8s %8s\n" % ("signature", "region", "p<thr", "genome", "reg%", "gen%"))
            for k in keys:
                d = pat[k]
                ng = g.get(k[1], 0)
                fh.write("   %-34s %8d %8d %10d %8.1f %8.1f\n"
                         % (k[1], d[0], d[1], ng, 100.0 * d[0] / n_reg if n_reg else 0, 100.0 * ng / n_g if n_g else 0))
            top = sorted(g.items(), key=lambda kv: -kv[1])[:6]
            fh.write("   commonest genome-wide: %s\n\n" % "; ".join("%s %.1f%%" % (k, 100.0 * v / n_g) for k, v in top))
    print("wrote %s.bins_long.tsv (%d rows), .bins_wide.tsv (%d bins), .patterns.tsv, .summary.txt"
          % (a.out, len(long_rows), len(by_bin)), file=sys.stderr)


if __name__ == "__main__":
    main()
