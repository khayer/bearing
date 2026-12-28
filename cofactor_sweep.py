#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : cofactor_sweep.py
# Version  : 1.0.0
# Date     : 2026-12-27
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Which cofactor c for the RNA log transform x -> log1p(x / c)?
# A quick look on ONE chromosome, scores only, no p-values, before a full
# run is spent on one value.
#
#   run   scores the chosen samples on one chromosome once per cofactor
#         (and once untransformed, "none"), with the pipeline's own scorer
#         (bigwig_to_qcat.py) and the settings of the production run:
#         --min-signal 0.1 --score-method kl --prior-strength 1 and the
#         merged blacklist of the run. Output <out>/c_<value>/<sample>.qcat.bgz
#   read  for every cofactor: the differential of two conditions as the
#         pipeline builds it (mean of replicates minus mean of replicates,
#         per track; statistic = sum of the absolute per-track differences),
#         then for each named window
#           tested      bins of the window with statistic >= --floor (0.5)
#           best_pct    rank of its best bin among all such bins of the
#                       chromosome, in percent (small = near the top)
#           in_top1     window bins among the top 1 percent of the chromosome
#           rna_share   share of RNA+ and RNA- in the window's summed
#                       absolute difference
#         and the replicate agreement of the per-track scores (Spearman of
#         5 kb window sums, replicate 1 against replicate 2, mean over the
#         conditions).
#
# LIMITS: the background of the composition is computed from this one
# chromosome, not the genome, so values differ from a full run; ranks are
# by score, there is no permutation null and no p-value. It shows the
# direction of the trade-off between cofactors, nothing more.
# Reads BigWigs and the run's blacklist; writes only under --out.
# ASCII-only source.
#
# Usage: see the commands given with the script (2026-12-27).
import argparse
import os
import re
import subprocess
import sys

VERSION = "1.0.0"
REAL = {"0.026": (0.02602420747, 0.02689639479)}   # the cofactors of the log-RNA run of 2026-12-23


def read_sheet(path):
    rows = {}
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]
    hd = lines[0].split("\t")
    for l in lines[1:]:
        f = l.split("\t")
        r = dict(zip(hd, f))
        if (r.get("bw") or "").strip():
            rows[r["sample"]] = (r["condition"], [x.strip() for x in r["bw"].split(",")])
    return rows


def cmd_run(a):
    sheet = read_sheet(a.sheet)
    samples = a.samples.split(",")
    for s in samples:
        if s not in sheet:
            sys.exit("ERROR: sample %s not in %s" % (s, a.sheet))
    scorer = os.path.join(a.repo, "bigwig_to_qcat.py")
    for p in (scorer, a.categories, a.chrom_sizes, a.blacklist):
        if not os.path.exists(p):
            sys.exit("ERROR: not found: %s" % p)
    for c in a.cofactors.split(","):
        d = os.path.join(a.out, "c_%s" % c)
        os.makedirs(d, exist_ok=True)
        norm = []
        if c != "none":
            cp, cm = REAL.get(c, (float(c), float(c)))
            cof = os.path.join(d, "cofactors.tsv")
            with open(cof, "w") as fh:
                fh.write("# cofactor_sweep.py %s: fixed cofactor %s for the RNA tracks (2 and 3)\n" % (VERSION, c))
                fh.write("track_index\ttrack\tcofactor\ttransform\tn_nonzero\tn_samples\n")
                for i, (nm, v) in enumerate([("ATAC", None), ("RNAseq +", cp), ("RNAseq -", cm),
                                              ("CTCF", None), ("Cohesin", None), ("H3K27ac", None)]):
                    fh.write("%d\t%s\t%s\t%d\t0\t0\n" % (i + 1, nm, ("%.10g" % v) if v else "NA", 1 if v else 0))
            norm = ["--normalize-tracks", "--normalize-method", "log1p-tracks", "--cohort-reference", cof]
        for s in samples:
            out = os.path.join(d, "%s.qcat.bgz" % s)
            if os.path.exists(out) and os.path.getsize(out) > 0 and not a.force:
                print("exists, skipped: %s" % out, flush=True)
                continue
            bws = [b if os.path.isabs(b) else os.path.normpath(os.path.join(a.base_dir, b)) for b in sheet[s][1]]
            for b in bws:
                if not os.path.exists(b):
                    sys.exit("ERROR: missing BigWig %s" % b)
            cmd = ([sys.executable, scorer, "--bw"] + bws +
                   ["--sample-name", s, "--out", out, "--categories", a.categories,
                    "--chrom-sizes", a.chrom_sizes, "--blacklist", a.blacklist, "--chroms", a.chrom,
                    "--min-signal", "0.1", "--score-method", "kl", "--prior-strength", "1",
                    "--jobs", str(a.jobs)] + norm)
            print("scoring c=%s %s" % (c, s), flush=True)
            with open(os.path.join(d, "%s.log" % s), "w") as lf:
                rc = subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)
            if rc != 0 or not os.path.exists(out):
                sys.exit("ERROR: scoring failed for c=%s %s; see %s" % (c, s, os.path.join(d, "%s.log" % s)))
    print("run done: %s" % a.out)


def load_qcat(bp, path, nbins, np):
    m = np.zeros((nbins, 6), dtype=np.float32)
    for chrom, start, end, tot, per in bp.parse_qcat(path, min_signal=float("-inf")):
        i = start // 200
        if i < nbins:
            for k, v in per.items():
                if 1 <= k <= 6:
                    m[i, k - 1] = v
    return m


def cmd_read(a):
    import numpy as np
    from scipy.stats import spearmanr
    sys.path.insert(0, a.repo)
    import bearing_pvalue as bp
    sheet = read_sheet(a.sheet)
    size = None
    with open(a.chrom_sizes) as fh:
        for l in fh:
            f = l.split()
            if f and f[0] == a.chrom:
                size = int(f[1])
    if size is None:
        sys.exit("ERROR: %s not in %s" % (a.chrom, a.chrom_sizes))
    nbins = size // 200 + 1
    wins = []
    for spec in a.windows.split(","):
        nm, reg = spec.split("=")
        m = re.match(r"(\w+):(\d+)-(\d+)$", reg)
        if m.group(1) != a.chrom:
            sys.exit("ERROR: window %s is not on %s" % (spec, a.chrom))
        wins.append((nm, int(m.group(2)) // 200, int(m.group(3)) // 200 + 1))
    contrasts = [c.split(":") for c in a.contrasts.split(",")]
    names = ["ATAC", "RNA+", "RNA-", "CTCF", "Cohesin", "H3K27ac"]
    step = 25                                    # 25 bins = 5 kb
    out_rows = []
    rep_rows = []
    for c in a.cofactors.split(","):
        d = os.path.join(a.out, "c_%s" % c)
        cond = {}
        for s, (cd, _) in sheet.items():
            p = os.path.join(d, "%s.qcat.bgz" % s)
            if os.path.exists(p):
                cond.setdefault(cd, []).append(load_qcat(bp, p, nbins, np))
        # replicate agreement
        agree = np.full((len(cond), 6), np.nan)
        for ci, (cd, mats) in enumerate(sorted(cond.items())):
            if len(mats) != 2:
                continue
            n5 = nbins // step
            w1 = mats[0][:n5 * step].reshape(n5, step, 6).sum(axis=1)
            w2 = mats[1][:n5 * step].reshape(n5, step, 6).sum(axis=1)
            for t in range(6):
                nz = (w1[:, t] != 0) | (w2[:, t] != 0)
                if nz.sum() > 100:
                    agree[ci, t] = spearmanr(w1[nz, t], w2[nz, t])[0]
        rep_rows.append((c, np.nanmean(agree, axis=0)))
        for ca, cb in contrasts:
            if ca not in cond or cb not in cond:
                sys.exit("ERROR: no scores for %s or %s under %s" % (ca, cb, d))
            diff = np.mean(cond[ca], axis=0) - np.mean(cond[cb], axis=0)
            l1 = np.abs(diff).sum(axis=1)
            tested = l1 >= a.floor
            nt = int(tested.sum())
            srt = np.sort(l1[tested])
            top1 = srt[int(0.99 * nt)] if nt else np.inf
            for nm, i0, i1 in wins:
                w = l1[i0:i1]
                wt = w >= a.floor
                if wt.any():
                    best = float(w.max())
                    rank = nt - int(np.searchsorted(srt, best, "left"))      # bins >= best
                    best_pct = 100.0 * max(rank, 1) / nt
                    ab = np.abs(diff[i0:i1][wt]).sum(axis=0)
                    sh = 100.0 * ab / ab.sum()
                    out_rows.append((c, "%s_vs_%s" % (ca, cb), nm, nt, int(wt.sum()), "%.4f" % best_pct,
                                     int((w >= top1).sum()), "%.1f" % sh[1], "%.1f" % sh[2]))
                else:
                    out_rows.append((c, "%s_vs_%s" % (ca, cb), nm, nt, 0, "NA", 0, "NA", "NA"))
    with open(os.path.join(a.out, "cofactor_sweep.summary.txt"), "w") as fh:
        def w(s=""):
            fh.write(s + "\n")
            print(s)
        w("cofactor_sweep.py %s   chromosome %s, scores only (no p-values); floor %g" % (VERSION, a.chrom, a.floor))
        w("LIMIT: background from this chromosome alone; ranks by score. Direction only.")
        w()
        w("cofactor\tcontrast\twindow\tchrom_tested\twin_tested\tbest_pct\tin_top1\tRNA+_share\tRNA-_share")
        for r in out_rows:
            w("\t".join(str(x) for x in r))
        w()
        w("replicate agreement of the scores (Spearman, 5 kb sums, mean over conditions)")
        w("cofactor\t" + "\t".join(names))
        for c, v in rep_rows:
            w(c + "\t" + "\t".join("%.3f" % x for x in v))


def main():
    ap = argparse.ArgumentParser(description="Cofactor sweep for the RNA log transform on one chromosome")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("run", "read"):
        p = sub.add_parser(name)
        p.add_argument("--sheet", required=True)
        p.add_argument("--repo", required=True, help="folder with bigwig_to_qcat.py and bearing_pvalue.py")
        p.add_argument("--chrom-sizes", required=True)
        p.add_argument("--out", required=True)
        p.add_argument("--chrom", default="chr6")
        p.add_argument("--cofactors", default="none,0.026,0.1,0.3,1,3")
    r = sub.choices["run"]
    r.add_argument("--base-dir", required=True, help="data_dir of the workflow config")
    r.add_argument("--categories", required=True)
    r.add_argument("--blacklist", required=True)
    r.add_argument("--samples", default="DN_rep1,DN_rep2,EbKO_rep1,EbKO_rep2,DP_rep1,DP_rep2")
    r.add_argument("--jobs", type=int, default=8)
    r.add_argument("--force", action="store_true")
    d = sub.choices["read"]
    d.add_argument("--contrasts", default="DN:EbKO,DN:DP")
    d.add_argument("--windows", default="dj_rc=chr6:41500000-41551500,cd4=chr6:124835319-124917623,"
                                        "cd8a=chr6:71301306-71451292,gapdh=chr6:125152671-125178991")
    d.add_argument("--floor", type=float, default=0.5)
    a = ap.parse_args()
    (cmd_run if a.cmd == "run" else cmd_read)(a)


if __name__ == "__main__":
    main()
