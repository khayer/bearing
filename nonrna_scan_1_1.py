#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : nonrna_scan_1_1.py
# Version  : 1.1.0
# Date     : 2026-12-29
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Where in the genome are the bins whose differential is led by a track
# other than RNA? (Question of 2026-12-28: inside Tcrb nearly every bin
# with p < 0.05 is RNA-led - is that different anywhere else?)
#
# 1.1.0 (2026-12-29): also reads tables whose per-track columns are named
#   (kl_ATAC, "kl_RNAseq +", ... = the independent-scoring tables); the
#   track names are then taken from the header and every track whose name
#   starts with "RNA" counts as RNA. New option --glob to choose the
#   tables. Tables with kl_1..kl_N are read exactly as in 1.0.0.
#   Question of 2026-12-29: is the one-sided direction of the non-RNA
#   leads still there when each track is scored on its own?
#
# Input: folder of diff_<A>_vs_<B>[.main].stats.tsv (chrom, start, end,
# pval, significant_fdr*, kl_1..kl_N or named kl_ columns; kl positive =
# higher in A).
# Per contrast it reports
#   (1) totals: tested bins, bins with p < --pthresh, BH bins, each split by
#       lead track (largest absolute per-track differential), and for every
#       lead track the share of its p < pthresh bins that are higher in A
#       (0.5 = two-sided; near 0 or 1 = one-sided, the mark of a library or
#       platform difference in this project);
#   (2) tiles (--tile bp, not overlapping): number of p < pthresh bins led by
#       a non-RNA track, by track and direction, with the RNA-led count of the
#       same tile; the --top tiles by non-RNA count are written out.
# Output: <out>.totals.tsv, <out>.tiles.tsv (top tiles of every contrast),
#         <out>.summary.txt.
# LIMITS: p is the per-bin permutation p, not adjusted; tiles are a
# description, not a test (neighbouring bins are correlated; no replicate
# baseline here - tile_scan.py showed replicate tiles of up to 69 bins in DP).
#
# Usage: python nonrna_scan_1_1.py --tables DIR --out PREFIX [--tile 50000]
#        [--glob "diff_*.stats.tsv"]
#        [--pthresh 0.05] [--top 25] [--rna RNAp,RNAm]
#        [--track-names ATAC,RNAp,RNAm,CTCF,COH,K27]
# Reads only; Python 3 with numpy. ASCII only.
import argparse
import csv
import glob
import os
import re
import sys

import numpy as np


def main():
    ap = argparse.ArgumentParser(description="Genome-wide scan for bins led by a non-RNA track.")
    ap.add_argument("--tables", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tile", type=int, default=50000)
    ap.add_argument("--pthresh", type=float, default=0.05)
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--track-names", default="ATAC,RNAp,RNAm,CTCF,COH,K27")
    ap.add_argument("--rna", default="RNAp,RNAm")
    ap.add_argument("--glob", default="diff_*.stats.tsv")
    a = ap.parse_args()
    names = a.track_names.split(",")
    rna = set(a.rna.split(","))
    files = sorted(glob.glob(os.path.join(a.tables, a.glob)))
    if not files:
        sys.exit("no %s in %s" % (a.glob, a.tables))
    tot_rows, tile_rows, lines = [], [], []
    for path in files:
        con = re.sub(r"(\.main)?\.stats\.tsv$", "", re.sub(r"^diff_", "", os.path.basename(path)))
        with open(path) as fh:
            rd = csv.reader(fh, delimiter="\t")
            head = next(rd)
            ix = {h: i for i, h in enumerate(head)}
            klc = sorted([h for h in head if re.match(r"^kl_\d+$", h)], key=lambda h: int(h[3:]))
            if not klc:
                # named per-track columns: names and RNA tracks come from the header
                klc = [h for h in head if h.startswith("kl_")]
                names = [h[3:].replace(" ", "") for h in klc]
                rna = set(n for n in names if n.upper().startswith("RNA"))
                if not rna:
                    sys.exit("%s: no kl_ column whose name starts with RNA" % path)
            if len(klc) != len(names):
                sys.exit("%s: %d kl columns, --track-names has %d" % (path, len(klc), len(names)))
            ki = [ix[h] for h in klc]
            sigc = next((h for h in head if h.lower().startswith("significant_fdr")), None)
            ci, si, pi = ix["chrom"], ix["start"], ix["pval"]
            n_t = len(names)
            tested = np.zeros(n_t, int)
            p05 = np.zeros((n_t, 2), int)   # [track, 0 = higher in B, 1 = higher in A]
            bh = np.zeros(n_t, int)
            tiles = {}
            for f in rd:
                kl = [float(f[i]) for i in ki]
                lead = max(range(n_t), key=lambda i: abs(kl[i]))
                tested[lead] += 1
                if sigc and f[ix[sigc]] in ("1", "1.0", "True", "true"):
                    bh[lead] += 1
                if float(f[pi]) < a.pthresh:
                    up = 1 if kl[lead] > 0 else 0
                    p05[lead, up] += 1
                    key = (f[ci], int(f[si]) // a.tile)
                    t = tiles.get(key)
                    if t is None:
                        t = tiles[key] = np.zeros((n_t, 2), int)
                    t[lead, up] += 1
        nonr = [i for i in range(n_t) if names[i] not in rna]
        n05 = int(p05.sum())
        lines.append("== %s  tested %d; p < %g: %d; BH: %d" % (con, int(tested.sum()), a.pthresh, n05, int(bh.sum())))
        lines.append("   %-6s %10s %9s %9s %8s %12s" % ("lead", "tested", "p<thr", "share%", "BH", "higher_in_A%"))
        for i, nm in enumerate(names):
            k = int(p05[i].sum())
            ua = 100.0 * p05[i, 1] / k if k else float("nan")
            lines.append("   %-6s %10d %9d %9.2f %8d %12.1f" % (nm, tested[i], k, 100.0 * k / n05 if n05 else 0, bh[i], ua))
            tot_rows.append([con, nm, tested[i], k, "%.3f" % (100.0 * k / n05 if n05 else 0), bh[i],
                             p05[i, 1], p05[i, 0], ("%.1f" % ua) if k else ""])
        k_non = int(p05[nonr].sum())
        lines.append("   non-RNA-led among p < thr: %d (%.2f%%); among BH: %d of %d"
                     % (k_non, 100.0 * k_non / n05 if n05 else 0, int(bh[nonr].sum()), int(bh.sum())))
        ranked = sorted(tiles.items(), key=lambda kv: -int(kv[1][nonr].sum()))
        n_with = sum(1 for _, v in tiles.items() if v[nonr].sum() >= 5)
        lines.append("   tiles with at least 5 non-RNA-led bins at p < thr: %d; largest: %d"
                     % (n_with, int(ranked[0][1][nonr].sum()) if ranked else 0))
        lines.append("   top tiles (chrom:start, non-RNA bins [track up/down ...], RNA-led bins in the tile):")
        for (chrom, tix), v in ranked[: a.top]:
            nn = int(v[nonr].sum())
            if nn == 0:
                break
            parts = " ".join("%s %d/%d" % (names[i], v[i, 1], v[i, 0]) for i in nonr if v[i].sum())
            rn = int(v.sum()) - nn
            tile_rows.append([con, chrom, tix * a.tile, (tix + 1) * a.tile, nn, rn]
                             + [x for i in range(n_t) for x in (v[i, 1], v[i, 0])])
            if len([r for r in tile_rows if r[0] == con]) <= 10:
                lines.append("     %s:%d  %d  [%s]  RNA %d" % (chrom, tix * a.tile, nn, parts, rn))
        lines.append("")
        print("%s done" % con, file=sys.stderr)
    with open(a.out + ".totals.tsv", "w") as fh:
        fh.write("\t".join(["contrast", "lead_track", "tested", "p05", "share_of_p05_pct", "bh", "p05_higher_in_A",
                            "p05_higher_in_B", "higher_in_A_pct"]) + "\n")
        for r in tot_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(a.out + ".tiles.tsv", "w") as fh:
        fh.write("\t".join(["contrast", "chrom", "start", "end", "nonrna_p05", "rna_p05"]
                           + ["%s_%s" % (n, d) for n in names for d in ("up", "down")]) + "\n")
        for r in tile_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(a.out + ".summary.txt", "w") as fh:
        fh.write("nonrna_scan.py 1.1.0  tile %d bp  p < %g  RNA tracks: %s\n\n" % (a.tile, a.pthresh, ", ".join(sorted(rna))))
        fh.write("\n".join(lines) + "\n")
    print("wrote %s.totals.tsv, .tiles.tsv, .summary.txt" % a.out, file=sys.stderr)


if __name__ == "__main__":
    main()
