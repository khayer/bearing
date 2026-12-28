#!/usr/bin/env python3
# tile_genes.py 1.0.0, 2026-12-27. Authors: Katharina E. Hayer (Nina) and Claude (Anthropic), co-created.
# Gene names for tiles of tile_scan.py: for every tile of a .tiles.tsv with more than --min-below bins
# (or for --region chr:start-end), the genes of the GTF that overlap it. Overlapping tiles are merged
# into regions; the region's best tile gives count and direction. Reads only. ASCII-only.
# Usage: python3 tile_genes.py --gtf GTF --tiles X.tiles.tsv --min-below 92 [--autosomes] > out.tsv
import argparse, re, sys
ap = argparse.ArgumentParser()
ap.add_argument("--gtf", required=True)
ap.add_argument("--tiles")
ap.add_argument("--min-below", type=int, default=92)
ap.add_argument("--autosomes", action="store_true", help="skip chrX")
ap.add_argument("--region", action="append", default=[])
ap.add_argument("--max-genes", type=int, default=8)
a = ap.parse_args()
genes = {}
with open(a.gtf) as fh:
    for l in fh:
        if l.startswith("#"):
            continue
        f = l.split("\t", 9)
        if len(f) < 9:
            continue
        m = re.search(r'gene_name "([^"]+)"', f[8])
        if not m:
            continue
        t = re.search(r'gene_(?:bio)?type "([^"]+)"', f[8])
        k = (f[0], m.group(1))
        s, e = int(f[3]), int(f[4])
        g = genes.get(k)
        if g is None:
            genes[k] = [s, e, t.group(1) if t else "NA"]
        else:
            g[0] = min(g[0], s); g[1] = max(g[1], e)
by = {}
for (c, n), (s, e, t) in genes.items():
    by.setdefault(c, []).append((s, e, n, t))
def names(c, s, e):
    hit = [(0 if t == "protein_coding" else 1, -(min(e, ge) - max(s, gs)), n) for gs, ge, n, t in by.get(c, []) if gs < e and ge > s]
    hit.sort()
    out = [n for _, _, n in hit]
    return ",".join(out[:a.max_genes]) + (" (+%d)" % (len(out) - a.max_genes) if len(out) > a.max_genes else "") if out else "none"
for r in a.region:
    m = re.match(r"(\w+):(\d+)-(\d+)$", r.replace(",", ""))
    print("%s\t%s" % (r, names(m.group(1), int(m.group(2)), int(m.group(3)))))
if a.tiles:
    rows = []
    with open(a.tiles) as fh:
        hd = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hd)}
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if int(f[ix["below"]]) > a.min_below and not (a.autosomes and f[0] == "chrX"):
                rows.append((f[0], int(f[1]), int(f[2]), int(f[ix["tested"]]), int(f[ix["below"]]), int(f[ix["plus"]]), int(f[ix["minus"]])))
    rows.sort()
    regs = []
    for r in rows:
        if regs and regs[-1][0] == r[0] and r[1] <= regs[-1][2]:
            g = regs[-1]; g[2] = max(g[2], r[2]); g[3] += 1
            if r[4] > g[4][4]:
                g[4] = r
        else:
            regs.append([r[0], r[1], r[2], 1, r])
    regs.sort(key=lambda g: -g[4][4])
    print("# %d tiles above %d bins, merged into %d regions" % (len(rows), a.min_below, len(regs)))
    print("region\ttiles\tbest_below\tbest_tested\tplus\tminus\tgenes_in_best_tile")
    for c, s, e, n, b in regs:
        print("%s:%d-%d\t%d\t%d\t%d\t%d\t%d\t%s" % (c, s, e, n, b[4], b[3], b[5], b[6], names(c, b[1], b[2])))
