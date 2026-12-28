#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : housekeeping_gene_body.py
# Version  : 1.0.0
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
#       that were tested, bins with p < 0.05 and the smallest p.
# and prints, per gene and track, the largest over smallest condition mean.
# Reads only. ASCII only. Needs pyBigWig.
#
# Usage:
#   python3 housekeeping_gene_body.py --sheet S --base-dir D --gtf G \
#       [--genes Gapdh,Actb,Emc7,Tbp,Sdha,Ppia] [--names ATAC,RNA+,...] \
#       [--stats run/pvalue/diff_DN_vs_DP.stats.tsv ...] > out.tsv
import argparse
import os
import re
import sys

VERSION = "1.0.0"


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
        print("\n# p-value tables: bins of the gene body tested, with p < 0.05, smallest p")
        print("table\tgene\tbins_in_body\ttested\tp_lt_0.05\tmin_p")
        for path in a.stats:
            acc = {g: [0, 0, 1.0] for g in body}
            with open(path) as fh:
                hd = fh.readline().rstrip("\n").split("\t")
                try:
                    ic, isx, ip = hd.index("chrom"), hd.index("start"), hd.index("pval")
                except ValueError:
                    sys.exit("ERROR: %s lacks chrom / start / pval in its header (has: %s)" % (path, ",".join(hd[:12])))
                for l in fh:
                    f = l.rstrip("\n").split("\t")
                    for g, (c, st, en, _) in body.items():
                        if f[ic] == c and st <= int(f[isx]) < en:
                            p = float(f[ip])
                            acc[g][0] += 1
                            acc[g][1] += p < 0.05
                            acc[g][2] = min(acc[g][2], p)
            lab = os.path.basename(os.path.dirname(os.path.dirname(path))) + "/" + os.path.basename(path)
            for g in genes:
                if g in body:
                    c, st, en, _ = body[g]
                    t, k, mp = acc[g]
                    print("\t".join([lab, g, str((en - st) // 200), str(t), str(k), ("%.3g" % mp) if t else "NA"]))


if __name__ == "__main__":
    main()
