#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : cofactor_sweep.py
# Version  : 1.1.0
# Date     : 2026-12-27 (1.1.0: --chrom all = genome-wide scoring without
#            permutations; read works genome-wide, takes finished run
#            folders with --extra, and uses the window rule of
#            bigwig_correlation.py for the replicate agreement)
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

VERSION = "1.1.0"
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
    samples = list(sheet) if a.samples == "all" else a.samples.split(",")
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
                    "--chrom-sizes", a.chrom_sizes, "--blacklist", a.blacklist] +
                   ([] if a.chrom == "all" else ["--chroms", a.chrom]) + [
                    "--min-signal", "0.1", "--score-method", "kl", "--prior-strength", "1",
                    "--jobs", str(a.jobs)] + norm)
            print("scoring c=%s %s" % (c, s), flush=True)
            with open(os.path.join(d, "%s.log" % s), "w") as lf:
                rc = subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)
            if rc != 0 or not os.path.exists(out):
                sys.exit("ERROR: scoring failed for c=%s %s; see %s" % (c, s, os.path.join(d, "%s.log" % s)))
    print("run done: %s" % a.out)


MAIN = re.compile(r"^chr([0-9]+|X)$")
_L = {}


def load_one(path):
    """Per-track scores of one qcat as {chrom: array (bins, 6)} on the kept chromosomes."""
    import numpy as np
    bp = _L["bp"]
    out = {c: np.zeros((n, 6), dtype=np.float32) for c, n in _L["nb"].items()}
    for chrom, start, end, tot, per in bp.parse_qcat(path, min_signal=float("-inf")):
        m = out.get(chrom)
        if m is None:
            continue
        i = start // 200
        if i < len(m):
            for k, v in per.items():
                if 1 <= k <= 6:
                    m[i, k - 1] = v
    return np.concatenate([out[c] for c in _L["order"]])


def cmd_read(a):
    import numpy as np
    from multiprocessing import Pool
    from scipy.stats import spearmanr
    sys.path.insert(0, a.repo)
    import bearing_pvalue as bp
    sheet = read_sheet(a.sheet)
    sizes = {}
    with open(a.chrom_sizes) as fh:
        for l in fh:
            f = l.split()
            if len(f) >= 2 and (f[0] == a.chrom or (a.chrom == "all" and MAIN.match(f[0]))):
                sizes[f[0]] = int(f[1])
    if not sizes:
        sys.exit("ERROR: no chromosome selected from %s" % a.chrom_sizes)
    order = sorted(sizes)
    step = 25                                    # 25 bins = 5 kb
    nb = {c: (sizes[c] // 200 // step + 1) * step for c in order}     # whole 5 kb windows per chromosome
    off, o = {}, 0
    for c in order:
        off[c] = o
        o += nb[c]
    _L.update(bp=bp, nb=nb, order=order)
    wins = []
    for spec in a.windows.split(","):
        nm, reg = spec.split("=")
        m = re.match(r"(\w+):(\d+)-(\d+)$", reg)
        if m.group(1) not in off:
            print("window %s skipped (chromosome not loaded)" % spec, file=sys.stderr)
            continue
        wins.append((nm, off[m.group(1)] + int(m.group(2)) // 200, off[m.group(1)] + int(m.group(3)) // 200 + 1))
    contrasts = [c.split(":") for c in a.contrasts.split(",")]
    names = ["ATAC", "RNA+", "RNA-", "CTCF", "Cohesin", "H3K27ac"]
    sets = [(c, os.path.join(a.out, "c_%s" % c)) for c in a.cofactors.split(",") if c]
    for spec in a.extra:
        lab, folder = spec.split("=", 1)
        sets.append((lab, folder))
    out_rows, rep_rows = [], []
    for c, d in sets:
        have = [(s, cd) for s, (cd, _) in sheet.items() if os.path.exists(os.path.join(d, "%s.qcat.bgz" % s))]
        if not have:
            sys.exit("ERROR: no <sample>.qcat.bgz in %s" % d)
        print("reading %s: %d samples from %s" % (c, len(have), d), file=sys.stderr, flush=True)
        with Pool(min(a.jobs, len(have))) as pool:
            mats = pool.map(load_one, [os.path.join(d, "%s.qcat.bgz" % s) for s, _ in have])
        cond = {}
        for (s, cd), m in zip(have, mats):
            cond.setdefault(cd, []).append(m)
        # replicate agreement: 5 kb sums; windows used = nonzero in at least one track of any sample
        n5 = len(mats[0]) // step
        w5 = {cd: [m.reshape(n5, step, 6).sum(axis=1) for m in ms] for cd, ms in cond.items()}
        used = np.zeros(n5, dtype=bool)
        for ms in w5.values():
            for m in ms:
                used |= (m != 0).any(axis=1)
        for cd in sorted(w5):
            if len(w5[cd]) != 2:
                continue
            v = [spearmanr(w5[cd][0][used, t], w5[cd][1][used, t])[0] for t in range(6)]
            rep_rows.append((c, cd, v))
        del w5
        for ca, cb in contrasts:
            if ca not in cond or cb not in cond:
                print("contrast %s:%s skipped for %s (samples missing)" % (ca, cb, c), file=sys.stderr)
                continue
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
                    rank = max(nt - int(np.searchsorted(srt, best, "left")), 1)
                    ab = np.abs(diff[i0:i1][wt]).sum(axis=0)
                    sh = 100.0 * ab / ab.sum()
                    out_rows.append((c, "%s_vs_%s" % (ca, cb), nm, nt, int(wt.sum()), rank,
                                     "%.4f" % (100.0 * rank / nt), int((w >= top1).sum()),
                                     "%.1f" % sh[1], "%.1f" % sh[2]))
                else:
                    out_rows.append((c, "%s_vs_%s" % (ca, cb), nm, nt, 0, "NA", "NA", 0, "NA", "NA"))
        del cond, mats
    with open(os.path.join(a.out, "cofactor_sweep.summary.txt"), "w") as fh:
        def w(s=""):
            fh.write(s + "\n")
            print(s)
        w("cofactor_sweep.py %s   chromosomes: %s (%d); scores only (no p-values); floor %g"
          % (VERSION, a.chrom, len(order), a.floor))
        w("LIMIT: ranks by score, no permutation null." + ("" if a.chrom == "all" else
          " Background from this chromosome alone: direction only."))
        w()
        w("set\tcontrast\twindow\tbins_tested\twin_tested\tbest_rank\tbest_pct\tin_top1\tRNA+_share\tRNA-_share")
        for r in out_rows:
            w("\t".join(str(x) for x in r))
        w()
        w("replicate agreement of the scores (Spearman of 5 kb sums; windows with a score in any track of any sample)")
        w("set\tcondition\t" + "\t".join(names))
        for c, cd, v in rep_rows:
            w("%s\t%s\t" % (c, cd) + "\t".join("%.3f" % x for x in v))
        for c in dict.fromkeys(r[0] for r in rep_rows):
            v = np.mean([r[2] for r in rep_rows if r[0] == c], axis=0)
            w("%s\tMEAN\t" % c + "\t".join("%.3f" % x for x in v))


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
    r.add_argument("--samples", default="DN_rep1,DN_rep2,EbKO_rep1,EbKO_rep2,DP_rep1,DP_rep2",
                   help="comma list, or all")
    r.add_argument("--jobs", type=int, default=8)
    r.add_argument("--force", action="store_true")
    d = sub.choices["read"]
    d.add_argument("--contrasts", default="DN:EbKO,DN:DP")
    d.add_argument("--windows", default="dj_rc=chr6:41500000-41551500,cd4=chr6:124835319-124917623,"
                                        "cd8a=chr6:71301306-71451292,gapdh=chr6:125152671-125178991,"
                                        "actb=chr5:142895429-142914439,emc7=chr2:112416251-112507459")
    d.add_argument("--floor", type=float, default=0.5)
    d.add_argument("--extra", action="append", default=[], metavar="LABEL=FOLDER",
                   help="a finished run folder with <sample>.qcat.bgz, read like a cofactor set")
    d.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    (cmd_run if a.cmd == "run" else cmd_read)(a)


if __name__ == "__main__":
    main()
