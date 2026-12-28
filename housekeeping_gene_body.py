#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : housekeeping_gene_body.py
# Version  : 1.0.1
# Date     : 2026-12-28
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Gene-body numbers for the housekeeping (or any) genes, mm10.
# The region windows of the pipeline are wider than the genes and can
# contain neighbours that differ for real, so a window maximum says little
# about the gene. This reads, INSIDE the gene body only (first to last
# annotated base of the gene in the GTF):
#   (1) the input signal of every track of every sample: mean per base and
#       maximum (pyBigWig; missing coverage counts as 0; the RNAseq - track
#       is reported as a positive number);
#   (2) for every p-value table given with --stats: bins of the gene body
#       that were tested, bins with p < 0.05, the smallest p, and (new in
#       1.0.1) the bins that are BH-significant and the smallest adjusted p.
#       BH is recomputed here over the kept chromosomes only (--keep-regex,
#       default autosomes chr1..chrN, the decision of 2026-12-28), with the
#       same arithmetic as bearing_pvalue.py / filter_main_chroms.py. The
#       genome-wide BH count of each table is printed as a check.
# 1.0.1: bins_in_body now counts the bins whose start lies in the gene body
#       (1.0.0 printed length // bin, which could be one less than 'tested').
#       A bin belongs to a gene when its start is inside the body.
# and prints, per gene and track, the largest over smallest condition mean.
# Reads only. ASCII only. Needs pyBigWig and numpy.
#
# Usage:
#   python3 housekeeping_gene_body.py --sheet S --base-dir D --gtf G \
#       [--genes Gapdh,Actb,Emc7,Tbp,Sdha,Ppia] [--names ATAC,RNA+,...] \
#       [--stats run/pvalue/diff_DN_vs_DP.stats.tsv ...] \
#       [--keep-regex '^chr[0-9]+$'] [--fdr 0.05] [--bin 200] > out.tsv
import argparse
import os
import re
import sys

VERSION = "1.0.1"


def bh_adjust(pvals):
    """Benjamini-Hochberg adjusted p, as bearing_pvalue.py bh_fdr."""
    import numpy as np
    n = len(pvals)
    if n == 0:
        return np.zeros(0)
    order = np.argsort(pvals)
    ranks = np.empty(n, dtype=np.int64)
    ranks[order] = np.arange(1, n + 1)
    adj = np.minimum(1.0, pvals * n / ranks)
    srt = np.minimum.accumulate(adj[order][::-1])[::-1]
    adj[order] = srt
    return adj


def read_sheet(path):
    rows = {}
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]
    hd = lines[0].split("\t")
    for l in lines[1:]:
        r = dict(zip(hd, l.split("\t")))
        if (r.get("bw") or "").strip():
            rows[r["sample"]] = (r["condition"], [x.strip() for x in r["bw"].split(",")])
    return rows


def gene_bodies(gtf, genes):
    want = set(genes)
    pat = re.compile(r'gene_name "([^"]+)"')
    out = {}
    with open(gtf) as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            f = l.split("\t")
            if len(f) < 9:
                continue
            m = pat.search(f[8])
            if not m or m.group(1) not in want:
                continue
            g = m.group(1)
            s, e = int(f[3]) - 1, int(f[4])
            if g in out:
                c, a, b, st = out[g]
                if c != f[0]:
                    continue
                out[g] = (c, min(a, s), max(b, e), st)
            else:
                out[g] = (f[0], s, e, f[6])
    return out


def main():
    ap = argparse.ArgumentParser(description="Gene-body signal and test results for chosen genes")
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--base-dir", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--genes", default="Gapdh,Actb,Emc7,Tbp,Sdha,Ppia")
    ap.add_argument("--names", default="ATAC,RNA+,RNA-,CTCF,Cohesin,H3K27ac")
    ap.add_argument("--stats", nargs="*", default=[])
    ap.add_argument("--keep-regex", default="^chr[0-9]+$",
                    help="chromosomes kept before BH (default: autosomes)")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--bin", type=int, default=200)
    a = ap.parse_args()
    import pyBigWig
    sheet = read_sheet(a.sheet)
    genes = a.genes.split(",")
    names = a.names.split(",")
    body = gene_bodies(a.gtf, genes)
    print("# housekeeping_gene_body.py %s; gene body = first to last annotated base in %s" % (VERSION, os.path.basename(a.gtf)))
    for g in genes:
        if g not in body:
            print("# gene %s not found in the GTF" % g)
    val = {}
    print("gene\tchrom\tstart\tend\tstrand\tlength\tsample\tcondition\t" +
          "\t".join("mean_%s" % n for n in names) + "\t" + "\t".join("max_%s" % n for n in names))
    for s, (cond, bws) in sheet.items():
        hs = []
        for b in bws:
            p = b if os.path.isabs(b) else os.path.normpath(os.path.join(a.base_dir, b))
            if not os.path.exists(p):
                sys.exit("ERROR: missing BigWig %s" % p)
            hs.append(pyBigWig.open(p))
        if len(hs) != len(names):
            sys.exit("ERROR: sample %s has %d tracks, --names has %d" % (s, len(hs), len(names)))
        for g in genes:
            if g not in body:
                continue
            c, st, en, strand = body[g]
            means, maxs = [], []
            for h in hs:
                if c not in h.chroms():
                    means.append(0.0); maxs.append(0.0); continue
                tot, mx = 0.0, 0.0
                for i0, i1, v in (h.intervals(c, st, en) or []):
                    v = abs(float(v))
                    tot += v * (min(i1, en) - max(i0, st))
                    mx = max(mx, v)
                means.append(tot / (en - st)); maxs.append(mx)
            val[(g, s)] = (cond, means)
            print("\t".join([g, c, str(st), str(en), strand, str(en - st), s, cond] +
                            ["%.4g" % v for v in means] + ["%.4g" % v for v in maxs]))
        for h in hs:
            h.close()
    print("\n# condition means (mean per base inside the gene body) and largest / smallest condition")
    conds = []
    for s, (cond, _) in sheet.items():
        if cond not in conds:
            conds.append(cond)
    print("gene\ttrack\t" + "\t".join(conds) + "\tmax_over_min")
    for g in genes:
        if g not in body:
            continue
        for i, n in enumerate(names):
            cm = []
            for cond in conds:
                v = [val[(g, s)][1][i] for s in sheet if val[(g, s)][0] == cond]
                cm.append(sum(v) / len(v))
            lo = min(cm)
            print("\t".join([g, n] + ["%.4g" % v for v in cm] + ["%.2f" % (max(cm) / lo) if lo > 0 else "NA"]))
    if a.stats:
        import numpy as np
        keep = re.compile(a.keep_regex)
        print("\n# p-value tables: bins of the gene body (bin start inside the body) that were tested,")
        print("# with p < 0.05, smallest p, BH-significant at %g and smallest adjusted p;" % a.fdr)
        print("# BH recomputed over chromosomes matching %s" % a.keep_regex)
        rows = []
        for path in a.stats:
            pv, hits = [], []
            with open(path) as fh:
                hd = fh.readline().rstrip("\n").split("\t")
                try:
                    ic, isx, ip = hd.index("chrom"), hd.index("start"), hd.index("pval")
                except ValueError:
                    sys.exit("ERROR: %s lacks chrom / start / pval in its header (has: %s)" % (path, ",".join(hd[:12])))
                for l in fh:
                    f = l.rstrip("\n").split("\t")
                    c = f[ic]
                    if not keep.match(c):
                        continue
                    k = len(pv)
                    pv.append(float(f[ip]))
                    x = int(f[isx])
                    for g, (gc, st, en, _) in body.items():
                        if c == gc and st <= x < en:
                            hits.append((g, k))
            pv = np.array(pv, dtype=float)
            adj = bh_adjust(pv)
            lab = os.path.basename(os.path.dirname(os.path.dirname(path))) + "/" + os.path.basename(path)
            print("# check %s: %d tested bins kept, %d BH-significant genome-wide" % (lab, len(pv), int((adj <= a.fdr).sum())))
            for g in genes:
                if g not in body:
                    continue
                c, st, en, _ = body[g]
                nb = len(range(-(-st // a.bin) * a.bin, en, a.bin))
                idx = [k for gg, k in hits if gg == g]
                if idx:
                    p, q = pv[idx], adj[idx]
                    rows.append([lab, g, str(nb), str(len(idx)), str(int((p < 0.05).sum())), "%.3g" % p.min(),
                                 str(int((q <= a.fdr).sum())), "%.3g" % q.min()])
                else:
                    rows.append([lab, g, str(nb), "0", "0", "NA", "0", "NA"])
        print("table\tgene\tbins_in_body\ttested\tp_lt_0.05\tmin_p\tbh_sig\tmin_padj")
        for r in rows:
            print("\t".join(r))

if __name__ == "__main__":
    main()
