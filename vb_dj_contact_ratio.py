#!/usr/bin/env python3
# vb_dj_contact_ratio.py
# Authors: Katharina E. Hayer (Nina) with Claude (Opus 5), co-created
# Version: 1.1   Date: 2026-12-13 (1.1: raw contact sums per anchor and replicate, and
#   their totals over replicates, are written too - at capture depth the counts decide
#   what can be said, and they feed a binomial fit directly)
# Purpose: the contact side of the V-by-DJ test (proposal Aim 3.2, three-way version).
#   For every Trbv segment it reports the distance-corrected contact with the DJb1 module
#   and with the DJb2 module, their log2 ratio, and the spread of that ratio over
#   replicates. The ratio is taken WITHIN one V segment, so that segment's capture
#   efficiency divides out; the DJb1-versus-DJb2 capture difference is one fixed factor
#   across V segments and lands in the intercept of any across-V fit, not in the slope.
#
# WHY THE EXPECTED MATTERS
#   Both anchors lie on the same side of every V segment, so without a distance
#   correction the raw ratio drifts with position along the locus, and V usage has
#   position structure too: that alone can manufacture a correlation. Contacts are
#   therefore divided by a distance-decay expectation computed from the same matrix
#   (mean balanced value per diagonal inside --expected-window), which is the
#   enrichment mode of make_oe_4c.py.
#
# THE CHECK IT PRINTS FIRST
#   mean over V segments of the between-replicate SD of log2 ratio   (noise)
#   SD over V segments of the replicate-mean log2 ratio              (signal)
#   If noise is not clearly smaller than signal, the across-V test cannot work and the
#   script says so. Run this before building anything on top of it.
#
# INPUT (one per replicate, repeatable; mix is not allowed)
#   --cool FILE            .cool, or .mcool::/resolutions/N  (needs the cooler package)
#   --dump FILE            juicer short dump, 3 columns: start1, start2, value, one
#                          chromosome, as used for the PHi-C inputs; give --bin-size
#   --vb-bed FILE          BED6 of the V segments, name = gene, strand in column 6
#   --dj1 / --dj2          anchor as chr6:start-end (the DJb1 and DJb2 modules)
#
# OUTPUT (--out PREFIX)
#   PREFIX.per_v.tsv       one row per V segment: positions, per-replicate O/E to each
#                          anchor, log2 ratio per replicate, mean, SD, bins used
#   PREFIX.qc.tsv          the noise-versus-signal table above, plus per-replicate totals
#   PREFIX.pdf             log2 ratio along the locus, one point per V, replicate range
#
# USAGE
#   python vb_dj_contact_ratio.py \
#     --cool mcc_WT_rep1.mcool::/resolutions/1000 --cool mcc_WT_rep2.mcool::/resolutions/1000 \
#     --vb-bed annotations/trbv_segments.bed \
#     --dj1 chr6:41,534,000-41,541,000 --dj2 chr6:41,543,000-41,550,000 \
#     --out out/vb_dj_WT_1kb
#   Join PREFIX.per_v.tsv to the repertoire counts (one row per V: DJb1 and DJb2
#   templates) and fit the binomial GLM; see the companion runsheet.
#
# ASCII only. Reads real matrices; makes up nothing. Where a value cannot be computed it
# is written as NA rather than guessed.

import argparse
import gzip
import math
import os
import re
import sys

import numpy as np


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_region(s):
    m = re.match(r"^([^:]+):([\d,]+)-([\d,]+)$", s.strip())
    if not m:
        sys.exit("region must look like chr6:41,534,000-41,541,000 (got %r)" % s)
    return m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))


def read_bed(path):
    out = []
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            out.append(dict(name=f[3] if len(f) > 3 else "%s:%s" % (f[0], f[1]),
                            chrom=f[0], start=int(f[1]), end=int(f[2]),
                            strand=f[5] if len(f) > 5 and f[5] in "+-" else "."))
    if not out:
        sys.exit("no features in %s" % path)
    return out


class Matrix(object):
    """Balanced cis contacts of one chromosome on a fixed bin grid.

    m[(i, j)] with i <= j, bin index = floor(position / bin_size).
    Missing pair means no contact recorded (treated as 0 observed, still counted in the
    expected), while a bin with no coverage at all is masked out entirely."""

    def __init__(self, label, bin_size, chrom):
        self.label, self.bin_size, self.chrom = label, bin_size, chrom
        self.m = {}
        self.covered = set()

    def add(self, i, j, v):
        if not np.isfinite(v) or v == 0:
            return
        if i > j:
            i, j = j, i
        self.m[(i, j)] = self.m.get((i, j), 0.0) + float(v)
        self.covered.add(i)
        self.covered.add(j)

    def get(self, i, j):
        if i > j:
            i, j = j, i
        return self.m.get((i, j), 0.0)

    def bins(self, start, end):
        lo, hi = start // self.bin_size, (end - 1) // self.bin_size
        return [b for b in range(lo, hi + 1) if b in self.covered]

    def expected(self, lo_bin, hi_bin):
        """Mean value per diagonal over the bins in [lo_bin, hi_bin], covered bins only."""
        present = sorted(b for b in self.covered if lo_bin <= b <= hi_bin)
        if len(present) < 3:
            sys.exit("%s: fewer than three covered bins in the expected window" % self.label)
        idx = set(present)
        tot, cnt = {}, {}
        for (i, j), v in self.m.items():
            if i in idx and j in idx:
                d = j - i
                tot[d] = tot.get(d, 0.0) + v
                cnt[d] = cnt.get(d, 0) + 1
        n = len(present)
        exp = {}
        for d in range(0, present[-1] - present[0] + 1):
            # every pair at separation d whose two bins are both covered
            pairs = sum(1 for b in present if (b + d) in idx)
            if pairs == 0:
                continue
            exp[d] = tot.get(d, 0.0) / float(pairs)
        self.exp = exp
        self.n_expected_bins = n
        return exp


def load_dump(path, bin_size, chrom, label):
    mat = Matrix(label, bin_size, chrom)
    n = 0
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                s1, s2, v = int(float(f[0])), int(float(f[1])), float(f[2])
            except ValueError:
                continue  # header line
            mat.add(s1 // bin_size, s2 // bin_size, v)
            n += 1
    if n == 0:
        sys.exit("no usable rows in %s" % path)
    print("%s: %d rows, %d covered bins" % (label, n, len(mat.covered)))
    return mat


def load_cool(spec, region, label):
    try:
        import cooler
    except ImportError:
        sys.exit("--cool needs the cooler package (conda env bearing has it; otherwise use "
                 "--dump with a juicer short dump and --bin-size)")
    path, _, grp = spec.partition("::")
    c = cooler.Cooler(path + ("::" + grp if grp else ""))
    bin_size = int(c.binsize)
    chrom, lo, hi = region
    mat = Matrix(label, bin_size, chrom)
    reg = "%s:%d-%d" % (chrom, lo, hi)
    try:
        pix = c.matrix(balance=True, as_pixels=True, join=True).fetch(reg)
        col = "balanced"
        if col not in pix.columns or pix[col].isna().all():
            raise ValueError("no weights")
    except Exception as e:  # unbalanced cooler
        sys.stderr.write("%s: balanced values unavailable (%s), using raw counts\n"
                         % (label, e))
        pix = c.matrix(balance=False, as_pixels=True, join=True).fetch(reg)
        col = "count"
    for s1, s2, v in zip(pix["start1"], pix["start2"], pix[col]):
        mat.add(int(s1) // bin_size, int(s2) // bin_size, v)
    print("%s: binsize %d, %d pixels, %d covered bins"
          % (label, bin_size, len(pix), len(mat.covered)))
    return mat


def oe_block(mat, bins_a, bins_b, self_mask_bins):
    """Observed over expected, summed over the bin pairs of two windows."""
    obs = exp = 0.0
    used = 0
    for i in bins_a:
        for j in bins_b:
            d = abs(i - j)
            if d < self_mask_bins:
                continue
            e = mat.exp.get(d)
            if e is None or e <= 0:
                continue
            obs += mat.get(i, j)
            exp += e
            used += 1
    if used == 0 or exp <= 0:
        return float("nan"), 0, 0.0
    return obs / exp, used, obs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cool", action="append", default=[],
                    help="cooler of one replicate; repeat for more")
    ap.add_argument("--dump", action="append", default=[],
                    help="juicer short dump of one replicate; repeat for more")
    ap.add_argument("--bin-size", type=int, default=None, help="required with --dump")
    ap.add_argument("--labels", default=None, help="comma list, one name per replicate")
    ap.add_argument("--vb-bed", required=True)
    ap.add_argument("--dj1", required=True, help="DJb1 module, chr6:start-end")
    ap.add_argument("--dj2", required=True, help="DJb2 module, chr6:start-end")
    ap.add_argument("--expected-window", default=None,
                    help="region the distance decay is estimated on "
                         "(default: the span of the V segments and both anchors, padded "
                         "by --pad)")
    ap.add_argument("--pad", type=int, default=200000)
    ap.add_argument("--self-mask", type=int, default=20000,
                    help="skip bin pairs closer than this (default 20 kb, as make_oe_4c.py)")
    ap.add_argument("--min-ratio-bins", type=int, default=1,
                    help="skip a V segment with fewer usable bin pairs than this")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    if bool(a.cool) == bool(a.dump):
        sys.exit("give either --cool or --dump, at least one, not both")
    if a.dump and not a.bin_size:
        sys.exit("--dump needs --bin-size")

    vbs = read_bed(a.vb_bed)
    c1, s1, e1 = parse_region(a.dj1)
    c2, s2, e2 = parse_region(a.dj2)
    chrom = vbs[0]["chrom"]
    if not (c1 == c2 == chrom):
        sys.exit("the anchors and the V segments must be on one chromosome (%s, %s, %s)"
                 % (c1, c2, chrom))
    lo = min([v["start"] for v in vbs] + [s1, s2]) - a.pad
    hi = max([v["end"] for v in vbs] + [e1, e2]) + a.pad
    lo = max(0, lo)
    if a.expected_window:
        ec, elo, ehi = parse_region(a.expected_window)
        if ec != chrom:
            sys.exit("--expected-window is on another chromosome")
    else:
        elo, ehi = lo, hi

    specs = a.cool or a.dump
    labels = (a.labels.split(",") if a.labels else
              [os.path.basename(s.split("::")[0]).split(".")[0] for s in specs])
    if len(labels) != len(specs):
        sys.exit("--labels must name every replicate")

    mats = []
    for spec, lab in zip(specs, labels):
        m = (load_cool(spec, (chrom, lo, hi), lab) if a.cool
             else load_dump(spec, a.bin_size, chrom, lab))
        m.expected(elo // m.bin_size, (ehi - 1) // m.bin_size)
        mats.append(m)

    rows = []
    for v in vbs:
        r = dict(gene=v["name"], chrom=v["chrom"], start=v["start"], end=v["end"],
                 strand=v["strand"], mid=(v["start"] + v["end"]) // 2)
        r["dist_dj1"] = abs(r["mid"] - (s1 + e1) // 2)
        r["dist_dj2"] = abs(r["mid"] - (s2 + e2) // 2)
        lr = []
        for m in mats:
            sm = int(math.ceil(a.self_mask / float(m.bin_size)))
            bv = m.bins(v["start"], v["end"])
            b1, b2 = m.bins(s1, e1), m.bins(s2, e2)
            o1, u1, n1 = oe_block(m, bv, b1, sm)
            o2, u2, n2 = oe_block(m, bv, b2, sm)
            r["obs_dj1_" + m.label] = n1
            r["obs_dj2_" + m.label] = n2
            r["obs_dj1_total"] = r.get("obs_dj1_total", 0.0) + n1
            r["obs_dj2_total"] = r.get("obs_dj2_total", 0.0) + n2
            r["oe_dj1_" + m.label] = o1
            r["oe_dj2_" + m.label] = o2
            r["bins_" + m.label] = min(u1, u2)
            x = (math.log(o2 / o1, 2) if (np.isfinite(o1) and np.isfinite(o2)
                                          and o1 > 0 and o2 > 0
                                          and min(u1, u2) >= a.min_ratio_bins)
                 else float("nan"))
            r["log2ratio_" + m.label] = x
            lr.append(x)
        lr = np.array(lr, dtype=float)
        ok = np.isfinite(lr)
        r["log2ratio_mean"] = float(np.mean(lr[ok])) if ok.any() else float("nan")
        r["log2ratio_sd"] = (float(np.std(lr[ok], ddof=1)) if ok.sum() > 1
                             else float("nan"))
        r["n_reps_used"] = int(ok.sum())
        rows.append(r)

    def fmt(x):
        if isinstance(x, float):
            return "NA" if not np.isfinite(x) else "%.6g" % x
        return str(x)

    per_rep = ["%s_%s" % (p, m.label) for m in mats
               for p in ("obs_dj1", "obs_dj2", "oe_dj1", "oe_dj2", "log2ratio", "bins")]
    cols = (["gene", "chrom", "start", "end", "strand", "mid", "dist_dj1", "dist_dj2"]
            + per_rep + ["obs_dj1_total", "obs_dj2_total", "log2ratio_mean", "log2ratio_sd",
                         "n_reps_used"])
    with open(a.out + ".per_v.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c, float("nan"))) for c in cols) + "\n")

    # --- the check: replicate noise against across-V spread
    means = np.array([r["log2ratio_mean"] for r in rows], dtype=float)
    sds = np.array([r["log2ratio_sd"] for r in rows], dtype=float)
    signal = float(np.nanstd(means, ddof=1)) if np.isfinite(means).sum() > 1 else float("nan")
    noise = float(np.nanmean(sds)) if np.isfinite(sds).any() else float("nan")
    ratio = signal / noise if (np.isfinite(signal) and np.isfinite(noise) and noise > 0) else float("nan")
    if not np.isfinite(ratio):
        verdict = "cannot be judged: need at least two replicates and two usable V segments"
    elif ratio >= 2.0:
        verdict = "across-V spread clearly exceeds replicate noise: the test can proceed"
    elif ratio >= 1.0:
        verdict = "across-V spread only just exceeds replicate noise: treat any correlation as weak evidence"
    else:
        verdict = "replicate noise exceeds the across-V spread: the across-V test cannot work on this matrix"
    with open(a.out + ".qc.tsv", "w") as fh:
        fh.write("quantity\tvalue\n")
        fh.write("replicates\t%d\n" % len(mats))
        fh.write("bin_size\t%d\n" % mats[0].bin_size)
        fh.write("self_mask_bp\t%d\n" % a.self_mask)
        fh.write("expected_window\t%s:%d-%d\n" % (chrom, elo, ehi))
        fh.write("v_segments_with_a_ratio\t%d\n" % int(np.isfinite(means).sum()))
        fh.write("across_v_sd_of_mean_log2ratio\t%s\n" % fmt(signal))
        fh.write("mean_between_replicate_sd\t%s\n" % fmt(noise))
        fh.write("signal_over_noise\t%s\n" % fmt(ratio))
        fh.write("verdict\t%s\n" % verdict)
    print("signal %s / noise %s = %s" % (fmt(signal), fmt(noise), fmt(ratio)))
    print("VERDICT: %s" % verdict)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        order = np.argsort([r["mid"] for r in rows])
        x = np.array([rows[i]["mid"] for i in order]) / 1e6
        y = np.array([rows[i]["log2ratio_mean"] for i in order])
        e = np.array([rows[i]["log2ratio_sd"] for i in order])
        fig, ax = plt.subplots(figsize=(7.0, 3.1))
        ax.axhline(0, color="#7A7A7A", lw=0.8, ls=(0, (3, 3)))
        ax.errorbar(x, y, yerr=e, fmt="o", ms=4, lw=0.9, color="#4B2E83",
                    ecolor="#8A6FBF", capsize=2)
        for i, idx in enumerate(order):
            ax.annotate(rows[idx]["gene"].replace("Trbv", "V"), (x[i], y[i]), fontsize=5,
                        xytext=(0, 5), textcoords="offset points", ha="center")
        ax.set_xlabel("position on %s (Mb)" % chrom, fontsize=8)
        ax.set_ylabel("log2( O/E to DJb2 / O/E to DJb1 )", fontsize=8)
        ax.set_title("contact preference per V segment, %d replicates, %d bp bins"
                     % (len(mats), mats[0].bin_size), fontsize=9)
        ax.tick_params(labelsize=7)
        fig.tight_layout()
        fig.savefig(a.out + ".pdf")
        print("wrote", a.out + ".pdf")
    except Exception as e:
        sys.stderr.write("figure skipped: %s\n" % e)

    print("wrote %s.per_v.tsv and %s.qc.tsv" % (a.out, a.out))


if __name__ == "__main__":
    main()
