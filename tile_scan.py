#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : tile_scan.py
# Version  : 1.1.0
# Date     : 2026-12-27 (1.1.0: --null-qcat, a null from given differential
#            files, e.g. replicate against replicate; see NOTE below)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Blind tile scan of one BEARING contrast with a permutation null for the
# tile count: where in the genome do bins with a small p-value pile up,
# and is the pile larger than the permutations give?
#
# Why: in contrasts between related cell types (DN vs DP, DN vs EbKO) no
# single 200 bp bin passes Benjamini-Hochberg over 0.5 to 1 million bins,
# although a locus such as Cd4 has more than a hundred bins with p < 0.05.
# Testing tiles instead of bins asks the question at the scale of a locus.
#
# Method
#   1. Observed: <run>/pvalue/diff_<contrast>.stats.tsv. Half-overlapping
#      tiles of --tile bp (default 50,000; step = tile / 2) on the kept
#      chromosomes (default chr1-19 and chrX). Per tile: tested bins, bins
#      with p < --pthresh, and their direction.
#   2. The p-value of the pipeline is a monotone function of the tested
#      statistic (bearing_score_tested). So "p < pthresh" is the same as
#      "statistic >= T", T = the smallest statistic among the observed bins
#      with p < pthresh. The script checks that this is monotone and stops
#      if it is not.
#   3. Null: the permuted differential files of the same contrast,
#      <run>/perm/perm<i>/diff_comparison/diff_<contrast>.qcat.bgz, read with
#      the pipeline's own parser (bearing_pvalue.parse_qcat, same floor and
#      statistic). In each, the same tiling and the count of bins with
#      statistic >= T per tile. Neighbouring bins are correlated; the
#      permuted files carry that correlation, a binomial would not.
#   4. Per observed tile: p_tile = (1 + null tiles with a count >= k) /
#      (1 + all null tiles), pooled over permutations and tiles (tiles with
#      at least one tested bin, as for the observed). BH over the observed
#      tiles. Also the family-wise threshold: the 95th percentile of the
#      largest tile count per permutation.
#   5. Called tiles (BH) are merged into regions; named regions of a
#      regions file (name, chr:start-end) are reported with their best tile.
#
# NOTE (1.1.0, from the first real run): the permuted differential files are
# NOT a usable null for tile counts. The circular shift breaks the
# alignment between the two conditions, so whole gene bodies differ and
# single tiles reach 250 of 250 bins; no real tile can exceed that. The
# permutation null answers "how large is a bin's difference between
# unrelated positions", not "how many such bins cluster". For tiles use
# --null-qcat with the replicate-against-replicate differential files of
# the two conditions (<run>/calibration/<cond>/<cond>/observed/diff_*.qcat.bgz):
# the same genome, the same genes, no difference in condition. Those are
# single replicates (noisier than the mean of two), which makes the null
# conservative.
#
# Limits, to state with any result
#   - Pooling the null over tiles treats tiles as exchangeable. A tile with
#     many tested bins can reach a larger count than one with few.
#     Column "tested" is there to judge this.
#   - The permutation shifts each track along the chromosome, so the null
#     is "no alignment between tracks and position", as in the bin test.
#   - Half-overlapping tiles are not independent; regions, not tiles, are
#     the unit to count.
#   - With N permutations the family-wise threshold rests on N maxima.
# Reads the run folder only; writes only --out. ASCII-only source.
#
# Usage (inside the repo folder, or with --repo):
#   python3 tile_scan.py --run workflow/results_dn_r67_ctcf0821_prior1_n100_l1 \
#       --contrast DN_vs_DP --regions regions_manuscript.tsv --jobs 8 \
#       --out /mnt/isilon/bassing_lab/integration_paper/tile_scan_2026-12-27/newlibs_DN_vs_DP
import argparse
import glob
import os
import re
import sys
from multiprocessing import Pool

import numpy as np

VERSION = "1.1.0"
_G = {}


def tile_counts(starts_by_chrom, step, nstep):
    """Count of positions per half-overlapping tile. Tile j covers
    [j*step, (j+2)*step). Returns {chrom: array of length nstep[chrom]}."""
    out = {}
    for c, n in nstep.items():
        s = starts_by_chrom.get(c)
        per_step = np.zeros(n + 1, dtype=np.int64)
        if s is not None and len(s):
            idx = np.asarray(s, dtype=np.int64) // step
            idx = idx[idx < n]
            per_step[:n] = np.bincount(idx, minlength=n)[:n]
        out[c] = per_step[:n] + per_step[1:n + 1]
    return out


def null_one(path):
    bp = _G["bp"]
    keep = _G["keep"]
    step = _G["step"]
    nstep = _G["nstep"]
    thr = _G["thr"]
    tested = {}
    hit = {}
    n_tested = n_hit = 0
    for chrom, start, end, score, per in bp.parse_qcat(path, min_signal=_G["floor"], diff_mode=True,
                                                         diff_stat=_G["stat"]):
        if chrom not in keep:
            continue
        s = bp.diff_statistic(score, per, _G["stat"])
        tested.setdefault(chrom, []).append(start)
        n_tested += 1
        if s >= thr:
            hit.setdefault(chrom, []).append(start)
            n_hit += 1
    t = tile_counts(tested, step, nstep)
    h = tile_counts(hit, step, nstep)
    counts = np.concatenate([h[c][t[c] > 0] for c in nstep]) if nstep else np.zeros(0, dtype=np.int64)
    hist = np.bincount(counts) if len(counts) else np.zeros(1, dtype=np.int64)
    return path, n_tested, n_hit, hist, int(counts.max()) if len(counts) else 0


def bh(p):
    n = len(p)
    order = np.argsort(p)
    adj = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum(1.0, np.minimum.accumulate(adj[::-1])[::-1])
    out = np.empty(n)
    out[order] = adj
    return out


def main():
    ap = argparse.ArgumentParser(description="Blind tile scan of a BEARING contrast with a permutation null")
    ap.add_argument("--run", required=True, help="results folder of the run")
    ap.add_argument("--contrast", required=True, help="e.g. DN_vs_DP")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--tile", type=int, default=50000, help="tile size in bp (default 50000; step is half)")
    ap.add_argument("--pthresh", type=float, default=0.05)
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--diff-stat", default="l1", choices=["l1", "sum"],
                    help="tested statistic of the run (default l1)")
    ap.add_argument("--min-signal", type=float, default=0.5, help="testing floor of the run (default 0.5)")
    ap.add_argument("--keep-regex", default=r"^chr([0-9]+|X)$")
    ap.add_argument("--regions", default=None, help="TSV: name, chr:start-end (lines with # ignored)")
    ap.add_argument("--repo", default=os.path.dirname(os.path.abspath(__file__)),
                    help="folder with bearing_pvalue.py (default: the folder of this script)")
    ap.add_argument("--max-perms", type=int, default=None, help="use only the first N permutation files")
    ap.add_argument("--observed-qcat", default=None,
                    help="check mode: scan this differential qcat as if it were the observed data "
                         "(e.g. one permutation file, which is then left out of the null)")
    ap.add_argument("--null-qcat", nargs="+", default=None,
                    help="differential qcat files to use as the null INSTEAD of the permutation files, "
                         "e.g. the replicate-against-replicate files of the calibration")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()

    sys.path.insert(0, a.repo)
    try:
        import bearing_pvalue as bp
    except ImportError as e:
        sys.exit("ERROR: cannot import bearing_pvalue.py from %s (%s); pass --repo" % (a.repo, e))
    if a.tile % 400:
        sys.exit("ERROR: --tile must be a multiple of 400 (two steps of whole 200 bp bins)")
    step = a.tile // 2
    keep_re = re.compile(a.keep_regex)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    # ---- observed table ------------------------------------------------
    stats = os.path.join(a.run, "pvalue", "diff_%s.stats.tsv" % a.contrast)
    if not os.path.exists(stats):
        sys.exit("ERROR: not found: %s" % stats)
    chroms, starts, pv, st, dr = [], [], [], [], []
    with open(stats) as fh:
        hd = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hd)}
        for need in ("chrom", "start", "pval", "bearing_score_tested", "direction"):
            if need not in ix:
                sys.exit("ERROR: column %s missing in %s" % (need, stats))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not keep_re.match(f[ix["chrom"]]):
                continue
            chroms.append(f[ix["chrom"]])
            starts.append(int(f[ix["start"]]))
            pv.append(float(f[ix["pval"]]))
            st.append(float(f[ix["bearing_score_tested"]]))
            dr.append(f[ix["direction"]])
    chroms = np.array(chroms)
    starts = np.array(starts, dtype=np.int64)
    pv = np.array(pv)
    st = np.array(st)
    dr = np.array(dr)
    below = pv < a.pthresh
    if not below.any():
        sys.exit("ERROR: no bin with p < %g in %s" % (a.pthresh, stats))
    thr = float(st[below].min())
    top_not = float(st[~below].max()) if (~below).any() else float("-inf")
    # the table prints 6 decimals: allow ties at the printed precision
    if top_not > thr + 1e-6:
        sys.exit("ERROR: p is not a monotone function of bearing_score_tested in %s "
                 "(a bin with p >= %g has statistic %.6f, above the threshold %.6f). "
                 "Check --diff-stat." % (stats, a.pthresh, top_not, thr))

    keep = sorted(set(chroms.tolist()))
    nstep = {c: int(starts[chroms == c].max()) // step + 1 for c in keep}

    if a.null_qcat:
        perm = list(a.null_qcat)
        for p in perm:
            if not os.path.exists(p):
                sys.exit("ERROR: --null-qcat file not found: %s" % p)
    else:
        perm = sorted(glob.glob(os.path.join(a.run, "perm", "perm*", "diff_comparison",
                                             "diff_%s.qcat.bgz" % a.contrast)),
                      key=lambda p: int(re.search(r"perm(\d+)", p.split(os.sep)[-3]).group(1)))
    if a.observed_qcat:
        perm = [p for p in perm if os.path.abspath(p) != os.path.abspath(a.observed_qcat)]
    if a.max_perms:
        perm = perm[:a.max_perms]
    if not perm:
        sys.exit("ERROR: no permuted differential file under %s/perm/perm*/diff_comparison/" % a.run)

    _G.update(bp=bp, keep=set(keep), step=step, nstep=nstep, thr=thr, floor=a.min_signal, stat=a.diff_stat)

    if a.observed_qcat:
        # check mode: bins of this file take the place of the observed table
        c2, s2, st2, d2 = [], [], [], []
        for chrom, start, end, score, per in bp.parse_qcat(a.observed_qcat, min_signal=a.min_signal,
                                                             diff_mode=True, diff_stat=a.diff_stat):
            if chrom in _G["keep"]:
                c2.append(chrom)
                s2.append(start)
                st2.append(bp.diff_statistic(score, per, a.diff_stat))
                d2.append("+" if score > 0 else "-" if score < 0 else "0")
        chroms, starts, st, dr = np.array(c2), np.array(s2, dtype=np.int64), np.array(st2), np.array(d2)
        below = st >= thr

    def by_chrom(mask):
        return {c: starts[(chroms == c) & mask] for c in keep}

    allm = np.ones(len(starts), dtype=bool)
    t_obs = tile_counts(by_chrom(allm), step, nstep)
    k_obs = tile_counts(by_chrom(below), step, nstep)
    plus = tile_counts(by_chrom(below & (dr == "+")), step, nstep)
    minus = tile_counts(by_chrom(below & (dr == "-")), step, nstep)

    # ---- null ----------------------------------------------------------
    print("tile_scan.py %s: %s, %d tested bins on kept chromosomes, %d with p < %g, threshold %.6f; "
          "%d null files, %d jobs" % (VERSION, a.contrast, len(starts), int(below.sum()),
                                             a.pthresh, thr, len(perm), a.jobs), file=sys.stderr)
    hist = np.zeros(1, dtype=np.int64)
    maxima, per_file = [], []
    with Pool(a.jobs) as pool:
        for path, n_tested, n_hit, h, mx in pool.imap_unordered(null_one, perm):
            if n_tested == 0:
                sys.exit("ERROR: %s gave no tested bin" % path)
            if len(h) > len(hist):
                hist = np.concatenate([hist, np.zeros(len(h) - len(hist), dtype=np.int64)])
            hist[:len(h)] += h
            maxima.append(mx)
            per_file.append((path, n_tested, n_hit))
            print("  %s: %d tested, %d at or above the threshold, largest tile %d"
                  % (path, n_tested, n_hit, mx), file=sys.stderr)
    n_null = int(hist.sum())
    ge = np.cumsum(hist[::-1])[::-1]          # ge[k] = null tiles with count >= k
    fwer = float(np.percentile(maxima, 95))

    # ---- tiles ---------------------------------------------------------
    rows = []
    for c in keep:
        for j in np.nonzero(t_obs[c] > 0)[0]:
            rows.append((c, int(j) * step, int(j) * step + a.tile, int(t_obs[c][j]), int(k_obs[c][j]),
                         int(plus[c][j]), int(minus[c][j])))
    k = np.array([r[4] for r in rows])
    p_tile = np.array([(1.0 + (ge[x] if x < len(ge) else 0)) / (1.0 + n_null) for x in k])
    q_tile = bh(p_tile)
    called = q_tile <= a.fdr

    with open(a.out + ".tiles.tsv", "w") as fh:
        fh.write("chrom\tstart\tend\ttested\tbelow\tplus\tminus\tp_tile\tq_tile\tcalled\tabove_fwer\n")
        for r, p, q, cl in zip(rows, p_tile, q_tile, called):
            if r[4] == 0:
                continue
            fh.write("%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.4g\t%.4g\t%d\t%d\n"
                     % (r + (p, q, int(cl), int(r[4] > fwer))))

    # merge called tiles into regions
    regions = []
    for r, p, q, cl in zip(rows, p_tile, q_tile, called):
        if not cl:
            continue
        if regions and regions[-1]["chrom"] == r[0] and r[1] <= regions[-1]["end"]:
            g = regions[-1]
            g["end"] = max(g["end"], r[2])
            g["tiles"] += 1
            if r[4] > g["best_k"]:
                g.update(best_k=r[4], best_tested=r[3], best_plus=r[5], best_minus=r[6], best_q=q,
                         best_tile="%s:%d-%d" % (r[0], r[1], r[2]))
        else:
            regions.append(dict(chrom=r[0], start=r[1], end=r[2], tiles=1, best_k=r[4], best_tested=r[3],
                                best_plus=r[5], best_minus=r[6], best_q=q,
                                best_tile="%s:%d-%d" % (r[0], r[1], r[2])))
    regions.sort(key=lambda g: -g["best_k"])
    with open(a.out + ".regions.tsv", "w") as fh:
        fh.write("chrom\tstart\tend\ttiles\tbest_tile\tbest_below\tbest_tested\tbest_plus\tbest_minus\tbest_q\n")
        for g in regions:
            fh.write("%s\t%d\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%.4g\n"
                     % (g["chrom"], g["start"], g["end"], g["tiles"], g["best_tile"], g["best_k"],
                        g["best_tested"], g["best_plus"], g["best_minus"], g["best_q"]))

    # ---- summary -------------------------------------------------------
    order = np.argsort(-k, kind="stable")
    rank = np.empty(len(k), dtype=np.int64)
    rank[order] = np.arange(1, len(k) + 1)
    null_tested = [t for _, t, _ in per_file]
    null_hit = [h for _, _, h in per_file]
    with open(a.out + ".summary.txt", "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("tile_scan.py %s   contrast %s" % (VERSION, a.contrast))
        w("run: %s" % os.path.abspath(a.run))
        if a.observed_qcat:
            w("CHECK MODE: observed = %s (left out of the null)" % a.observed_qcat)
        w("tiles: %d bp, half-overlapping; chromosomes kept: %s" % (a.tile, a.keep_regex))
        w("observed: %d tested bins, %d with p < %g (%.2f%%); statistic threshold %.6f"
          % (len(starts), int(below.sum()), a.pthresh, 100.0 * below.mean(), thr))
        if a.null_qcat:
            w("NULL FROM --null-qcat (not the permutations): %s" % ", ".join(a.null_qcat))
        w("null: %d files; tested bins per file median %d; share at or above the threshold "
          "median %.2f%% (range %.2f-%.2f%%)"
          % (len(perm), int(np.median(null_tested)),
             100.0 * np.median(np.array(null_hit) / np.array(null_tested, dtype=float)),
             100.0 * min(h / float(t) for t, h in zip(null_tested, null_hit)),
             100.0 * max(h / float(t) for t, h in zip(null_tested, null_hit))))
        w("null tiles (with a tested bin), pooled: %d; smallest possible p_tile %.2g" % (n_null, 1.0 / (1 + n_null)))
        w("largest tile count per null file: median %d, 95th percentile %.1f, maximum %d"
          % (int(np.median(maxima)), fwer, max(maxima)))
        w()
        w("observed tiles with a tested bin: %d" % len(rows))
        w("tiles called at BH %g over tiles: %d, merged into %d regions" % (a.fdr, int(called.sum()), len(regions)))
        w("smallest count that is called: %s" % (int(k[called].min()) if called.any() else "none"))
        w("tiles above the family-wise threshold (count > %.1f): %d" % (fwer, int((k > fwer).sum())))
        w()
        w("top 25 regions by the count of their best tile (plus = first condition higher)")
        w("region\ttiles\tbest_tile\tbelow\ttested\tplus\tminus\tq")
        for g in regions[:25]:
            w("%s:%d-%d\t%d\t%s\t%d\t%d\t%d\t%d\t%.3g" % (g["chrom"], g["start"], g["end"], g["tiles"],
              g["best_tile"], g["best_k"], g["best_tested"], g["best_plus"], g["best_minus"], g["best_q"]))
        if a.regions:
            w()
            w("named regions: the overlapping tile with the largest count")
            w("name\tregion\ttile\tbelow\ttested\tplus\tminus\tp_tile\tq_tile\tcalled\trank_of_%d" % len(rows))
            with open(a.regions) as rf:
                for line in rf:
                    f = line.rstrip("\n").split("\t")
                    if line.startswith("#") or len(f) < 2 or f[0] == "name":
                        continue
                    m = re.match(r"(\w+):(\d+)-(\d+)$", f[1].replace(",", ""))
                    if not m:
                        continue
                    c, s, e = m.group(1), int(m.group(2)), int(m.group(3))
                    best = None
                    for i, r in enumerate(rows):
                        if r[0] == c and r[1] < e and r[2] > s and (best is None or r[4] > rows[best][4]):
                            best = i
                    if best is None:
                        w("%s\t%s\tno tested bin" % (f[0], f[1]))
                        continue
                    r = rows[best]
                    w("%s\t%s\t%s:%d-%d\t%d\t%d\t%d\t%d\t%.3g\t%.3g\t%d\t%d"
                      % (f[0], f[1], r[0], r[1], r[2], r[4], r[3], r[5], r[6], p_tile[best], q_tile[best],
                         int(called[best]), int(rank[best])))
    print("wrote %s.summary.txt, .tiles.tsv, .regions.tsv" % a.out, file=sys.stderr)


if __name__ == "__main__":
    main()
