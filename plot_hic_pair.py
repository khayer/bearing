#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# File:     plot_hic_pair.py
# Authors:  Katharina E. Hayer (Nina) and Claude (co-created)
# Version:  1.1.0
# Date:     2026-12-17
# Purpose:  Two or more Hi-C contact maps side by side from sparse text
#           dumps, e.g. the Myc locus in mouse and in human.
# Input:    one text file per panel, either
#             juicer_tools dump   (3 columns: pos1 pos2 value), or
#             cooler dump --join  (7 columns; an 8th "balanced" column is
#                                  used when present).
# Panels:   --panel "LABEL|FILE|CHROM:START-END|MARK_POS|MARK_NAME"
#           (MARK_POS and MARK_NAME may be left empty).
# Note:     each panel has its own color scale (maps differ in depth), so
#           the figure compares the SHAPE of the contacts, not their level.
# 1.1.0:    --coarsen N sums N x N bins before plotting (10 kb dumps shown
#           at 20 or 30 kb), so maps of different depth look comparable.
# Needs:    numpy, matplotlib.
# ---------------------------------------------------------------------------
"""Side-by-side Hi-C maps from sparse text dumps."""

import argparse
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

VERSION = "1.1.0"


def parse_region(text):
    chrom, rest = text.split(":")
    start, end = rest.replace(",", "").split("-")
    return chrom, int(start), int(end)


def read_dump(path, start, end, binsize):
    n = int(np.ceil((end - start) / float(binsize)))
    mat = np.zeros((n, n))
    used = 0
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if not f or f[0].startswith("#") or f[0] in ("chrom1", "bin1_id"):
                continue
            try:
                if len(f) == 3:
                    p1, p2, v = int(float(f[0])), int(float(f[1])), float(f[2])
                elif len(f) >= 7:
                    p1, p2 = int(f[1]), int(f[4])
                    v = float(f[7]) if len(f) >= 8 and f[7] != "" else float(f[6])
                else:
                    sys.exit("%s: expected 3 or 7+ columns, found %d"
                             % (path, len(f)))
            except ValueError:
                continue
            if not np.isfinite(v):
                continue
            i = (p1 - start) // binsize
            j = (p2 - start) // binsize
            if 0 <= i < n and 0 <= j < n:
                mat[i, j] = v
                mat[j, i] = v
                used += 1
    if used == 0:
        sys.exit("%s: no contacts inside %d-%d (check chromosome naming and "
                 "the region)" % (path, start, end))
    return mat, used


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel", action="append", required=True,
                    help="LABEL|FILE|CHROM:START-END|MARK_POS|MARK_NAME")
    ap.add_argument("--bin", type=int, default=10000)
    ap.add_argument("--coarsen", type=int, default=1,
                    help="sum N x N bins before plotting (default 1 = off)")
    ap.add_argument("--vmax-pct", type=float, default=99.0,
                    help="upper color limit: percentile of non-zero values")
    ap.add_argument("--cmap", default="Reds")
    ap.add_argument("--out", required=True, help="output file (.pdf or .png)")
    args = ap.parse_args()

    print("plot_hic_pair.py %s" % VERSION)
    n = len(args.panel)
    fig, axes = plt.subplots(1, n, figsize=(5.2 * n, 5.6), squeeze=False)
    for ax, spec in zip(axes[0], args.panel):
        parts = (spec.split("|") + ["", ""])[:5]
        label, path, region, mark_pos, mark_name = [p.strip() for p in parts]
        chrom, start, end = parse_region(region)
        mat, used = read_dump(path, start, end, args.bin)
        if args.coarsen > 1:
            c = args.coarsen
            m = (mat.shape[0] // c) * c
            mat = mat[:m, :m].reshape(m // c, c, m // c, c).sum(axis=(1, 3))
            end = start + m * args.bin
        nz = mat[mat > 0]
        vmax = np.percentile(nz, args.vmax_pct)
        vmin = max(np.percentile(nz, 5.0), vmax / 1000.0)
        print("%s: %s:%d-%d, %d bins, %d contacts read, color %.3g to %.3g"
              % (label, chrom, start, end, mat.shape[0], used, vmin, vmax))
        show = np.where(mat > 0, mat, np.nan)
        im = ax.imshow(show, cmap=args.cmap, norm=LogNorm(vmin=vmin, vmax=vmax),
                       extent=(start / 1e6, end / 1e6, end / 1e6, start / 1e6),
                       interpolation="none")
        ax.set_title(label, fontsize=10, pad=22)
        ax.set_xlabel("%s position (Mb)" % chrom, fontsize=8)
        ax.set_ylabel("%s position (Mb)" % chrom, fontsize=8)
        ax.tick_params(labelsize=7)
        if mark_pos:
            m = int(mark_pos.replace(",", "")) / 1e6
            ax.plot([m], [start / 1e6], marker="v", color="black",
                    markersize=6, clip_on=False)
            ax.plot([start / 1e6], [m], marker=">", color="black",
                    markersize=6, clip_on=False)
            ax.annotate(mark_name or "", (m, start / 1e6), xytext=(0, 8),
                        textcoords="offset points", ha="center", fontsize=8,
                        fontstyle="italic", annotation_clip=False)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.ax.tick_params(labelsize=6)
        cb.set_label("contacts (log scale, own scale per panel)", fontsize=7)
    fig.suptitle("%d kb bins; each panel on its own color scale"
                 % (args.bin * args.coarsen // 1000), fontsize=8, y=0.02)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(args.out, dpi=300)
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
