#!/usr/bin/env python3
# ----------------------------------------------------------------------
# Title    : subtract_control_bw.py
# Version  : 1.1.0  (2026-12-08; 1.1.0: --self-match for tracks without a
#            control (ATAC): background from the track itself; --min-fold-by
#            for a different threshold per track)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-08
# ----------------------------------------------------------------------
"""
Smoothed-background subtraction of an IgG / input control from ChIP-seq and
CUT&RUN BigWigs, for a TEST of BEARING on control-subtracted tracks.

WHY
The production tracks are depth-normalised coverage, not compared against a
control. Libraries differ in how much low background they carry (control QC
of 2026-12-08), and BEARING scores compositions, so that background moves
the scores of every track. This script removes an estimate of the background
and writes new BigWigs plus a sample sheet that
dev/rna_dominance_diagnostic.py can read. Nothing of the production run is
touched.

WHAT IT DOES, per track of the controls map (on --chroms, in bins of
--bin-size, the bins BEARING scores)
  1. signal s and control c = mean per bin (NaN = 0, absolute value).
  2. local background of the control, as peak callers build it:
       lam = max( mean of c over 1 kb, over 5 kb, over 10 kb, mean of c on
                  the chromosome )
     The CUT&RUN IgG libraries are sparse (signal in 6-68% of 200-bp bins),
     so the control cannot be used bin by bin; the windows and the
     chromosome-mean floor make it a smooth, non-zero background.
  3. scale k = sum of s / sum of lam over the background bins = all bins
     outside the top 5% of s. (A ratio of sums, not a median of ratios, so
     that it is not thrown by the many empty bins of a sparse library.)
  4. out = max(s - k * lam, 0).
     With --min-fold F (default 0 = off): bins with s < F * k * lam are set
     to 0 first. Subtracting an expected background from a bin that holds a
     single read leaves a small positive remainder; --min-fold removes bins
     that do not exceed the background by the given factor.

     --min-fold-by TRACK=F sets F for one track (for example CTCF=3 to
     keep only strong CTCF peaks).

Tracks without a control row (ATAC, RNA) are passed through unchanged,
unless --self-match names them: a BigWig whose path contains one of the
--self-match words (for example ATAC) has no control, so its background is
taken from the track itself - the same steps with c = s and the wider
--self-windows (default 10 kb and 50 kb, so that a peak of a few hundred bp
hardly counts toward its own background) plus the chromosome mean. This
removes the even low coverage an ATAC library has almost everywhere. It
also lowers broad open domains that are wider than the windows; that is the
price of having no control. RNA should not be given to --self-match:
transcribed regions are broad and would subtract themselves.

OUTPUT (--out-dir, one folder per --tag)
  <signal name>.ctrlsub.bw      values in --bin-size steps on --chroms only
  samples_ctrlsub.tsv           sample sheet (sample, condition, replicate,
                                out, bw) for --conditions, absolute paths;
                                untouched tracks point to the original files
  subtraction_stats.tsv         per track: control used, k, share of the
                                signal kept, share of bins with signal before
                                and after, top-1% share before and after
  replicate_stats.tsv           per condition and track, replicate 1 vs 2,
                                before and after: Pearson of log1p over bins
                                with signal in either, and Jaccard overlap of
                                the top-1% bins
The two tables are printed as well.

EXAMPLE (from workflow/)
  python ../subtract_control_bw.py --map ../controls_map_draft_2026-12-08.tsv \
      --samples config/samples.tsv --base-dir /mnt/isilon/bassing_lab/integration_paper/bearing \
      --conditions DN EbKO --chroms chr6 --tag igB \
      --override DN_rep1:H3K27ac=comb_SO52_SO57_R1KO_IgGcntrl0727CR_DN \
      --out-dir results_prior1_n100_l1/signature_2026-12-08/ctrlsub

ASCII only. Reads BigWigs; writes only under --out-dir.
"""

import argparse
import os
import sys

import numpy as np

SIGNAL_DIR = "/mnt/isilon/bassing_lab/integration_paper/bigwigs"
CONTROL_DIRS = [
    "/mnt/isilon/bassing_lab/integration_paper/bigwigs/input_igg",
    "/mnt/isilon/bassing_lab/projects/oltz_bassing_chip_seq/data/endpoints/05vis_RPGC",
    "/mnt/isilon/bassing_lab/projects/oltz_bassing_chip_seq_single/data/endpoints/05vis_RPGC",
]


def read_tsv(path, need):
    rows, header = [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if header is None:
                header = [h.strip() for h in parts]
                miss = [c for c in need if c not in header]
                if miss:
                    sys.exit("%s lacks the column(s) %s" % (path, ", ".join(miss)))
                continue
            rows.append(dict(zip(header, [p.strip() for p in parts] + [""] * len(header))))
    return rows


def with_bw(name):
    return name if name.endswith(".bw") else name + ".bw"


def find_file(name, dirs):
    name = with_bw(name)
    if os.path.isabs(name):
        return name if os.path.exists(name) else None
    for d in dirs:
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    return None


def read_bins(path, chrom, bin_size):
    """(values per bin incl. a last partial bin, chromosome length)."""
    import pyBigWig
    bw = pyBigWig.open(path)
    clen = bw.chroms(chrom)
    if clen is None:
        bw.close()
        sys.exit("%s has no %s" % (path, chrom))
    clen = int(clen)
    v = bw.values(chrom, 0, clen, numpy=True)
    bw.close()
    v = np.abs(np.nan_to_num(v, nan=0.0)).astype(np.float32)
    n_full = clen // bin_size
    out = v[:n_full * bin_size].reshape(n_full, bin_size).mean(axis=1, dtype=np.float64)
    if clen > n_full * bin_size:
        out = np.append(out, float(v[n_full * bin_size:].mean()))
    return out, clen


def box_mean(x, width_bins):
    """Centred moving average over width_bins bins (edges: shorter window)."""
    w = max(1, int(width_bins))
    if w == 1:
        return x.copy()
    c = np.concatenate([[0.0], np.cumsum(x)])
    n = x.size
    half = w // 2
    lo = np.clip(np.arange(n) - half, 0, n)
    hi = np.clip(np.arange(n) - half + w, 0, n)
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)


def local_background(c, bin_size, windows_bp):
    lam = np.full(c.shape, float(c.mean()))
    for wbp in windows_bp:
        lam = np.maximum(lam, box_mean(c, round(wbp / bin_size)))
    return lam


def top_mask(v, frac):
    n = v.size
    k = max(1, int(round(n * frac)))
    thr = np.partition(v, n - k)[n - k]
    return (v >= thr) if thr > 0 else (v > 0)


def top1_share(v):
    tot = float(v.sum())
    if tot <= 0:
        return float("nan")
    k = max(1, int(round(v.size * 0.01)))
    return float(np.partition(v, v.size - k)[v.size - k:].sum() / tot)


def parse_fold_by(items):
    out = {}
    for it in items or []:
        if "=" not in it:
            sys.exit("cannot read --min-fold-by %r (want TRACK=F)" % it)
        k, v = it.split("=", 1)
        out[k] = float(v)
    return out


def subtract(s, c, bin_size, windows_bp, min_fold):
    lam = local_background(c, bin_size, windows_bp)
    bg = ~top_mask(s, 0.05)
    den = float(lam[bg].sum())
    k = float(s[bg].sum() / den) if den > 0 else 0.0
    out = s - k * lam
    if min_fold > 0:
        out[s < min_fold * k * lam] = 0.0
    return np.clip(out, 0.0, None), k


def write_bw(path, header, per_chrom, bin_size):
    import pyBigWig
    bw = pyBigWig.open(path, "w")
    bw.addHeader(header)
    for chrom, clen in header:
        if chrom not in per_chrom:
            continue
        v = per_chrom[chrom]
        idx = np.nonzero(v > 0)[0]
        if idx.size == 0:
            continue
        starts = idx * bin_size
        ends = np.minimum(starts + bin_size, clen)
        bw.addEntries([chrom] * idx.size, [int(x) for x in starts],
                      ends=[int(x) for x in ends], values=[float(x) for x in v[idx]])
    bw.close()


def fmt(x):
    if isinstance(x, float):
        return "NA" if not np.isfinite(x) else "%.4g" % x
    return str(x)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True, help="controls map TSV")
    ap.add_argument("--samples", required=True, help="BEARING sample sheet (config/samples.tsv)")
    ap.add_argument("--base-dir", required=True,
                    help="directory the relative bw paths of --samples resolve against")
    ap.add_argument("--conditions", nargs="+", required=True)
    ap.add_argument("--chroms", nargs="+", default=["chr6"])
    ap.add_argument("--bin-size", type=int, default=200)
    ap.add_argument("--windows", nargs="+", type=int, default=[1000, 5000, 10000],
                    help="smoothing windows for the control, in bp")
    ap.add_argument("--min-fold", type=float, default=0.0)
    ap.add_argument("--min-fold-by", nargs="*", default=[], metavar="TRACK=F",
                    help="min-fold for one track name of the map, or for a "
                         "--self-match word")
    ap.add_argument("--self-match", nargs="*", default=[],
                    help="words; a BigWig without a control whose path contains "
                         "one of them is background-corrected against itself")
    ap.add_argument("--self-windows", nargs="+", type=int, default=[10000, 50000])
    ap.add_argument("--override", nargs="*", default=[], metavar="SAMPLE:TRACK=CONTROL",
                    help="use another control for one track than the map names")
    ap.add_argument("--control-dirs", nargs="+", default=CONTROL_DIRS)
    ap.add_argument("--tag", required=True, help="name of this variant (sub-folder)")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    cmap = read_tsv(a.map, ["sample", "track", "signal_bw", "control_bw"])
    over = {}
    for o in a.override:
        if "=" not in o or ":" not in o.split("=")[0]:
            sys.exit("cannot read --override %r (want SAMPLE:TRACK=CONTROL)" % o)
        key, ctl = o.split("=", 1)
        over[tuple(key.split(":", 1))] = ctl
    ctl_of = {}       # signal basename -> (sample, track, control name)
    for r in cmap:
        ctl = over.pop((r["sample"], r["track"]), r["control_bw"])
        if ctl:
            ctl_of[os.path.basename(with_bw(r["signal_bw"]))] = (r["sample"], r["track"], ctl)
    if over:
        sys.exit("--override keys not in the map: %s" % ", ".join("%s:%s" % k for k in over))

    sheet = read_tsv(a.samples, ["sample", "condition", "bw"])
    sheet = [r for r in sheet if r["sample"] and r["bw"] and r["condition"] in a.conditions]
    if not sheet:
        sys.exit("no rows of %s for conditions %s" % (a.samples, a.conditions))

    fold_by = parse_fold_by(a.min_fold_by)
    out_dir = os.path.join(a.out_dir, a.tag)
    os.makedirs(out_dir, exist_ok=True)
    srows, new_sheet = [], []
    kept = {}          # (condition, track, sample) -> (before, after) concatenated over chroms
    for r in sheet:
        new_paths = []
        for p in r["bw"].split(","):
            p = p.strip()
            ap_ = p if os.path.isabs(p) else os.path.normpath(os.path.join(a.base_dir, p))
            if not os.path.exists(ap_):
                sys.exit("BigWig not found: %s" % ap_)
            base = os.path.basename(ap_)
            self_word = None
            if base not in ctl_of:
                hits = [w for w in a.self_match if w in ap_]
                if not hits:
                    new_paths.append(ap_)
                    continue
                self_word = hits[0]
                sample, track, cpath = r["sample"], self_word, ap_
                print("%s %s: %s  minus  its own background" % (sample, track, base))
            else:
                sample, track, ctl = ctl_of[base]
                cpath = find_file(ctl, a.control_dirs)
                if cpath is None:
                    sys.exit("control not found for %s %s: %s" % (sample, track, ctl))
                print("%s %s: %s  minus  %s" % (sample, track, base, os.path.basename(cpath)))
            windows = a.self_windows if self_word else a.windows
            mf = fold_by.get(track, a.min_fold)
            import pyBigWig
            bw = pyBigWig.open(ap_)
            header = [(c, int(l)) for c, l in bw.chroms().items()]
            bw.close()
            per_chrom, before, after, ks = {}, [], [], []
            for chrom in a.chroms:
                s, _ = read_bins(ap_, chrom, a.bin_size)
                c, _ = read_bins(cpath, chrom, a.bin_size)
                n = min(s.size, c.size)
                o, k = subtract(s[:n], c[:n], a.bin_size, windows, mf)
                per_chrom[chrom] = o
                before.append(s[:n])
                after.append(o)
                ks.append(k)
            b, f = np.concatenate(before), np.concatenate(after)
            outp = os.path.abspath(os.path.join(out_dir, base[:-3] + ".ctrlsub.bw"))
            write_bw(outp, header, per_chrom, a.bin_size)
            new_paths.append(outp)
            kept[(r["condition"], track, r["sample"])] = (b, f)
            srows.append(dict(sample=sample, track=track, signal=base[:-3],
                              control=("(own background)" if self_word
                                       else os.path.basename(cpath)[:-3]),
                              min_fold=float(mf), k=float(np.mean(ks)),
                              kept=float(f.sum() / b.sum()) if b.sum() > 0 else float("nan"),
                              nonzero_before=float((b > 0).mean()),
                              nonzero_after=float((f > 0).mean()),
                              top1_before=top1_share(b), top1_after=top1_share(f)))
        new_sheet.append([r["sample"], r["condition"], r.get("replicate", ""),
                          r["sample"] + ".ctrlsub.qcat.bgz", ",".join(new_paths)])

    sheet_path = os.path.join(out_dir, "samples_ctrlsub.tsv")
    with open(sheet_path, "w") as fh:
        fh.write("# control-subtracted test sheet, tag %s; subtract_control_bw.py 1.1.0; "
                 "chroms %s; windows %s bp; min-fold %g; min-fold-by %s; self-match %s\n"
                 % (a.tag, ",".join(a.chroms), ",".join(str(w) for w in a.windows), a.min_fold,
                    ",".join(a.min_fold_by) or "-", ",".join(a.self_match) or "-"))
        fh.write("sample\tcondition\treplicate\tout\tbw\n")
        for row in new_sheet:
            fh.write("\t".join(row) + "\n")

    scol = ["sample", "track", "signal", "control", "min_fold", "k", "kept", "nonzero_before",
            "nonzero_after", "top1_before", "top1_after"]
    with open(os.path.join(out_dir, "subtraction_stats.tsv"), "w") as fh:
        fh.write("\t".join(scol) + "\n")
        for r in srows:
            fh.write("\t".join(fmt(r[c]) for c in scol) + "\n")

    # replicate agreement of the raw tracks, before and after
    rrows = []
    groups = {}
    for (cond, track, sample), v in kept.items():
        groups.setdefault((cond, track), []).append((sample, v))
    for (cond, track), lst in sorted(groups.items()):
        lst.sort()
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                row = dict(condition=cond, track=track, sample_a=lst[i][0], sample_b=lst[j][0])
                for label, idx in (("before", 0), ("after", 1)):
                    x, y = lst[i][1][idx], lst[j][1][idx]
                    m = (x > 0) | (y > 0)
                    lx, ly = np.log1p(x[m]), np.log1p(y[m])
                    row["pearson_" + label] = (float(np.corrcoef(lx, ly)[0, 1])
                                               if m.sum() > 2 and lx.std() > 0 and ly.std() > 0
                                               else float("nan"))
                    ta, tb = top_mask(x, 0.01), top_mask(y, 0.01)
                    un = int((ta | tb).sum())
                    row["top1_overlap_" + label] = float((ta & tb).sum()) / un if un else float("nan")
                rrows.append(row)
    rcol = ["condition", "track", "sample_a", "sample_b", "pearson_before", "pearson_after",
            "top1_overlap_before", "top1_overlap_after"]
    with open(os.path.join(out_dir, "replicate_stats.tsv"), "w") as fh:
        fh.write("\t".join(rcol) + "\n")
        for r in rrows:
            fh.write("\t".join(fmt(r[c]) for c in rcol) + "\n")

    print("\n== tag %s, chroms %s, bin %d, windows %s bp, min-fold %g"
          % (a.tag, ",".join(a.chroms), a.bin_size, ",".join(str(w) for w in a.windows),
             a.min_fold))
    print("%-10s %-8s %-42s %4s %6s %6s %9s %9s %8s %8s"
          % ("sample", "track", "control", "fold", "k", "kept", "nz_before", "nz_after",
             "top1_b", "top1_a"))
    for r in srows:
        print("%-10s %-8s %-42s %4s %6s %6s %9s %9s %8s %8s"
              % (r["sample"], r["track"], r["control"][:42], fmt(r["min_fold"]), fmt(r["k"]),
                 fmt(r["kept"]),
                 fmt(r["nonzero_before"]), fmt(r["nonzero_after"]), fmt(r["top1_before"]),
                 fmt(r["top1_after"])))
    print("\nreplicate 1 vs 2 of the raw tracks (Pearson of log1p; top-1% overlap), before -> after")
    for r in rrows:
        print("%-6s %-8s  Pearson %s -> %s   top-1%% overlap %s -> %s"
              % (r["condition"], r["track"], fmt(r["pearson_before"]), fmt(r["pearson_after"]),
                 fmt(r["top1_overlap_before"]), fmt(r["top1_overlap_after"])))
    print("\nwrote %d BigWigs, %s, subtraction_stats.tsv, replicate_stats.tsv in %s"
          % (len(srows), os.path.basename(sheet_path), out_dir))


if __name__ == "__main__":
    main()
