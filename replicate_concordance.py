#!/usr/bin/env python3
# ----------------------------------------------------------------------
# Title    : replicate_concordance.py
# Version  : 2.0.0  (2026-12-08; 2.0.0 reads the raw signal from the
#            BigWigs of the run's sample sheet: the production qcats hold
#            no raw: field, so 1.x could not run on them. 1.1.0 adds score_pearson; the figure and
#            the printed summary use Pearson on the signal_any set, because
#            Spearman inside a top-x% set is lowered by range truncation)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-08
# ----------------------------------------------------------------------
"""
Per-track replicate concordance of the RAW input signal and of the BEARING
SCORE, on the same bins. Scores come from the per-sample qcat files, raw
signal from the BigWigs named in the run's sample sheet.

WHY
compare_qcat.py's spearman.pdf correlates per-bin SCORES over every bin in
which any sample has any score. For peak-type tracks (CTCF, cohesin) most of
those bins are zero or near background, so a low rho there does not say
whether the peaks replicate. This script asks two things per track and per
sample pair:
  (1) does the input signal replicate where the track has signal?
  (2) does the score replicate on those same bins?
If (1) is high and (2) is low, the scoring step loses the information. If
both are low, the input tracks disagree.

HOW
Per-track scores are read from each per-sample qcat (qcat:[[score,idx],..]).
The raw signal is the mean of each BigWig over the same bins (NaN = 0,
absolute value, so the negative-strand RNA track is positive), which is what
bigwig_to_qcat.py feeds into the score before any normalisation. Both are
placed on the fixed bin grid for the chosen chromosomes, so samples are
aligned by position; only bins that have a qcat row in both samples are
used. For every sample pair and track:

  bin sets
    signal_any  bins where the raw signal is > 0 in at least one of the two
    top5, top1  union of each sample's top 5 % / top 1 % bins by raw signal
                (among its bins with raw > 0): a peak-like set
  metrics on each set
    raw_spearman, raw_pearson_log1p   raw signal, sample A vs sample B
    score_spearman, score_pearson     BEARING score of that track, A vs B
    score_nonzero_frac                share of the set with score > 0 in A or B
  overlap (no bin set needed)
    raw_top1_overlap    |top1(A) & top1(B)| / |top1(A) | top1(B)|, raw signal
    score_top1_overlap  the same for the score (among bins with score > 0)

How to read them: Pearson of log1p(raw) on signal_any asks whether peaks
and background agree between the two samples; it is the headline number for
the input. Spearman on signal_any is pulled down by ties and noise in the
many low bins, and Spearman inside top5 / top1 is pulled down because the
range is truncated to bins that are all high. The overlap columns have
neither problem. The figure shows Pearson (signal_any) and the overlaps; the
TSV holds everything.

OUTPUT
  <out>.tsv   one row per pair x track x bin set
  <out>.pdf / .png   four panels: raw Pearson of log1p and score Pearson
              (signal_any set), raw top-1% overlap, score top-1% overlap;
              replicate pairs in colour, between-condition pairs in grey

EXAMPLE (from workflow/)
  python ../replicate_concordance.py \
      --sheet results_prior1_n100_l1/samples.qcat.tsv \
      --bw-sheet config/samples.tsv \
      --base-dir /mnt/isilon/bassing_lab/integration_paper/bearing \
      --categories ../categories/mm10_6track_panel.yaml \
      --chroms chr6 chr12 \
      --out results_prior1_n100_l1/signature_2026-12-08/replicate_concordance_chr6_chr12

ASCII only. Reads real data; makes up nothing.
"""

import argparse
import csv
import itertools
import json
import os
import sys

import numpy as np

COND_COLORS = ["#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00",
               "#a65628", "#f781bf", "#17becf", "#bcbd22", "#555555"]


def read_sheet(path):
    """samples.qcat.tsv: columns sample, condition, replicate, qcat."""
    rows = []
    with open(path) as fh:
        rd = csv.DictReader((l for l in fh if l.strip() and not l.startswith("#")),
                            delimiter="\t")
        need = {"sample", "condition", "qcat"}
        if not need.issubset(set(rd.fieldnames or [])):
            sys.exit("sheet %s needs the columns sample, condition, qcat (found: %s)"
                     % (path, rd.fieldnames))
        for r in rd:
            q = r["qcat"]
            if not os.path.exists(q):
                alt = os.path.join(os.path.dirname(os.path.abspath(path)), q)
                if os.path.exists(alt):
                    q = alt
                else:
                    sys.exit("qcat not found: %s" % r["qcat"])
            rows.append({"sample": r["sample"], "condition": r["condition"], "qcat": q})
    if len(rows) < 2:
        sys.exit("fewer than two samples in %s" % path)
    return rows


def load_categories(path):
    import yaml
    with open(path) as fh:
        doc = yaml.safe_load(fh)
    cats = doc.get("categories", doc)
    return [str(c["name"]) for c in cats]


def parse_meta(meta):
    """Return (pairs, raw_list_or_None) from column 4 of a qcat row."""
    if meta.startswith("{"):
        d = json.loads(meta)
        return d.get("qcat", []), d.get("raw")
    qs = meta.find("qcat:")
    if qs < 0:
        return [], None
    rs = meta.find(",raw:", qs)
    if rs >= 0:
        return json.loads(meta[qs + 5:rs]), json.loads(meta[rs + 5:])
    return json.loads(meta[qs + 5:]), None


def read_bw_sheet(path, base_dir):
    """config/samples.tsv: columns sample, bw (comma-separated BigWigs in
    panel order). Rows may be shorter than the header. Returns
    {sample: [bigwig paths]}; relative paths are tried as given, then under
    --base-dir, then next to the sheet."""
    out, header = {}, None
    sheet_dir = os.path.dirname(os.path.abspath(path))
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if header is None:
                header = [h.strip().lower() for h in parts]
                if "sample" not in header or "bw" not in header:
                    sys.exit("%s needs the columns sample and bw" % path)
                continue
            row = dict(zip(header, [p.strip() for p in parts]))
            if not row.get("sample") or not row.get("bw"):
                continue
            paths = []
            for b in row["bw"].split(","):
                b = b.strip()
                cands = [b]
                if base_dir:
                    cands.append(os.path.join(base_dir, b))
                cands.append(os.path.join(sheet_dir, b))
                hit = [c for c in cands if os.path.exists(c)]
                if not hit:
                    sys.exit("BigWig not found for %s: %s (tried: %s)"
                             % (row["sample"], b, "; ".join(cands)))
                paths.append(hit[0])
            out[row["sample"]] = paths
    return out


def load_scores(qcat_path, chroms, n_tracks, bin_size):
    """Dense per-chromosome score arrays on the bin grid.
    Returns (score, n_tracks, bin_size); score: dict chrom -> float32
    [n_grid, n_tracks], NaN where the sample has no qcat row."""
    import pysam
    tbx = pysam.TabixFile(str(qcat_path))
    score = {}
    for chrom in chroms:
        if chrom not in tbx.contigs:
            print("  %s: %s not in the file, skipped" % (os.path.basename(qcat_path), chrom))
            continue
        starts, pairs_l = [], []
        for rec in tbx.fetch(chrom):
            f = rec.split("\t")
            if len(f) < 4:
                continue
            s, e = int(f[1]), int(f[2])
            if bin_size is None:
                bin_size = e - s
            pairs, _ = parse_meta(f[3])
            if not pairs:
                continue
            starts.append(s)
            pairs_l.append(pairs)
        if not starts:
            continue
        if n_tracks is None:
            n_tracks = max(int(st) for pairs in pairs_l[:5000] for _, st in pairs)
        idx = np.asarray(starts, dtype=np.int64) // bin_size
        sc = np.full((int(idx.max()) + 1, n_tracks), np.nan, dtype=np.float32)
        sc[idx] = 0.0
        for i, pairs in zip(idx, pairs_l):
            for val, st in pairs:
                j = int(st) - 1
                if 0 <= j < n_tracks:
                    sc[i, j] = float(val)
        score[chrom] = sc
    tbx.close()
    if not score:
        sys.exit("no rows read from %s on %s" % (qcat_path, ", ".join(chroms)))
    return score, n_tracks, bin_size


def load_raw(bw_paths, chroms, sizes, bin_size):
    """Mean BigWig signal per grid bin, [n_grid, n_tracks] per chromosome."""
    import pyBigWig
    raw = {c: np.zeros((sizes[c], len(bw_paths)), dtype=np.float32) for c in chroms}
    for t, path in enumerate(bw_paths):
        bw = pyBigWig.open(path)
        for c in chroms:
            clen = bw.chroms(c)
            if clen is None:
                print("  %s: %s not in the BigWig, left at 0" % (os.path.basename(path), c))
                continue
            end = min(int(clen), sizes[c] * bin_size)
            v = bw.values(c, 0, end, numpy=True)
            v = np.abs(np.nan_to_num(v, nan=0.0)).astype(np.float32)
            n_full = end // bin_size
            if n_full:
                raw[c][:n_full, t] = v[:n_full * bin_size].reshape(n_full, bin_size).mean(axis=1)
            if end > n_full * bin_size and n_full < sizes[c]:
                raw[c][n_full, t] = v[n_full * bin_size:].mean()
            del v
        bw.close()
    return raw


def stack(d, chroms, n_tracks, sizes):
    """Concatenate per-chromosome arrays, padded with NaN to common sizes."""
    out = []
    for c in chroms:
        n = sizes[c]
        a = np.full((n, n_tracks), np.nan, dtype=np.float32)
        if c in d:
            a[:d[c].shape[0]] = d[c]
        out.append(a)
    return np.concatenate(out, axis=0)


def spearman(x, y):
    from scipy.stats import spearmanr
    if x.size < 3 or np.all(x == x[0]) or np.all(y == y[0]):
        return np.nan
    return float(spearmanr(x, y)[0])


def pearson(x, y):
    if x.size < 3 or np.std(x) == 0 or np.std(y) == 0:
        return np.nan
    return float(np.corrcoef(x, y)[0, 1])


def top_mask(v, valid, frac):
    """Top `frac` of the bins with v > 0 (within `valid`)."""
    pos = valid & (v > 0)
    m = np.zeros(v.shape, dtype=bool)
    n = int(pos.sum())
    if n == 0:
        return m
    k = max(1, int(round(n * frac)))
    thr = np.partition(v[pos], n - k)[n - k]
    m[pos & (v >= thr)] = True
    return m


def jaccard(a, b):
    u = int((a | b).sum())
    return float((a & b).sum()) / u if u else np.nan


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", required=True, help="samples.qcat.tsv of the run")
    ap.add_argument("--out", required=True, help="output prefix (no extension)")
    ap.add_argument("--bw-sheet", required=True,
                    help="the run's sample sheet with a bw column "
                         "(workflow/config/samples.tsv)")
    ap.add_argument("--base-dir", default=None,
                    help="directory the relative BigWig paths of --bw-sheet "
                         "resolve against (data_dir of config.yaml)")
    ap.add_argument("--chroms", nargs="+", default=["chr6", "chr12"],
                    help="chromosomes to read (default chr6 chr12; every extra "
                         "chromosome costs time and memory in every sample)")
    ap.add_argument("--categories", default=None, help="categories YAML (track names)")
    ap.add_argument("--replicates-only", action="store_true",
                    help="only pairs within one condition")
    a = ap.parse_args()

    samples = read_sheet(a.sheet)
    bws = read_bw_sheet(a.bw_sheet, a.base_dir)
    miss = [s["sample"] for s in samples if s["sample"] not in bws]
    if miss:
        sys.exit("samples of --sheet without a bw row in --bw-sheet: %s" % ", ".join(miss))
    n_tracks, bin_size = None, None
    scores = []
    for s in samples:
        print("reading scores %s ..." % s["sample"])
        sc, n_tracks, bin_size = load_scores(s["qcat"], a.chroms, n_tracks, bin_size)
        scores.append(sc)
    chroms = [c for c in a.chroms if any(c in d for d in scores)]
    sizes = {c: max(d[c].shape[0] for d in scores if c in d) for c in chroms}
    SCO = [stack(d, chroms, n_tracks, sizes) for d in scores]
    del scores
    RAW = []
    for s in samples:
        if len(bws[s["sample"]]) != n_tracks:
            sys.exit("%s: %d BigWigs in --bw-sheet, %d tracks in the qcat"
                     % (s["sample"], len(bws[s["sample"]]), n_tracks))
        print("reading BigWigs %s ..." % s["sample"])
        RAW.append(stack(load_raw(bws[s["sample"]], chroms, sizes, bin_size),
                         chroms, n_tracks, sizes))
    print("bin size %d, %d tracks, %d grid bins on %s"
          % (bin_size, n_tracks, RAW[0].shape[0], ", ".join(chroms)))

    names = ["track_%d" % (i + 1) for i in range(n_tracks)]
    if a.categories:
        cn = load_categories(a.categories)
        if len(cn) == n_tracks:
            names = cn
        else:
            print("categories file has %d tracks, the qcats %d: using track numbers"
                  % (len(cn), n_tracks))

    rows = []
    for i, j in itertools.combinations(range(len(samples)), 2):
        same = samples[i]["condition"] == samples[j]["condition"]
        if a.replicates_only and not same:
            continue
        for t in range(n_tracks):
            ra, rb = RAW[i][:, t], RAW[j][:, t]
            sa, sb = SCO[i][:, t], SCO[j][:, t]
            valid = np.isfinite(sa) & np.isfinite(sb)
            ta1, tb1 = top_mask(ra, valid, 0.01), top_mask(rb, valid, 0.01)
            ta5, tb5 = top_mask(ra, valid, 0.05), top_mask(rb, valid, 0.05)
            sets = [("signal_any", valid & ((ra > 0) | (rb > 0))),
                    ("top5", ta5 | tb5), ("top1", ta1 | tb1)]
            raw_ov = jaccard(ta1, tb1)
            sco_ov = jaccard(top_mask(sa, valid, 0.01), top_mask(sb, valid, 0.01))
            for label, m in sets:
                n = int(m.sum())
                if n >= 3:
                    r_s = spearman(ra[m], rb[m])
                    r_p = pearson(np.log1p(ra[m]), np.log1p(rb[m]))
                    s_s = spearman(sa[m], sb[m])
                    s_p = pearson(sa[m], sb[m])
                    nzf = float(((sa[m] > 0) | (sb[m] > 0)).mean())
                else:
                    r_s = r_p = s_s = s_p = nzf = np.nan
                rows.append({
                    "sample_a": samples[i]["sample"], "sample_b": samples[j]["sample"],
                    "condition_a": samples[i]["condition"],
                    "condition_b": samples[j]["condition"],
                    "pair_type": "replicate" if same else "between",
                    "track": names[t], "bin_set": label, "bins": n,
                    "raw_spearman": r_s, "raw_pearson_log1p": r_p,
                    "score_spearman": s_s, "score_pearson": s_p,
                    "score_nonzero_frac": nzf,
                    "raw_top1_overlap": raw_ov, "score_top1_overlap": sco_ov})

    cols = ["sample_a", "sample_b", "condition_a", "condition_b", "pair_type", "track",
            "bin_set", "bins", "raw_spearman", "raw_pearson_log1p", "score_spearman",
            "score_pearson", "score_nonzero_frac", "raw_top1_overlap", "score_top1_overlap"]
    with open(a.out + ".tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(("%.4f" % r[c]) if isinstance(r[c], float) else str(r[c])
                               for c in cols) + "\n")

    # ---- console summary: replicate pairs, top1 set ----
    print("\nReplicate pairs (mean over conditions; min-max). Pearson on signal_any:")
    print("%-12s %22s %22s %22s %22s" % ("track", "raw Pearson log1p", "score Pearson",
                                         "raw top1 overlap", "score top1 overlap"))
    for t in names:
        sel = [r for r in rows if r["pair_type"] == "replicate"
               and r["track"] == t and r["bin_set"] == "signal_any"]
        cells = []
        for k in ("raw_pearson_log1p", "score_pearson", "raw_top1_overlap",
                  "score_top1_overlap"):
            v = np.array([r[k] for r in sel], dtype=float)
            v = v[np.isfinite(v)]
            cells.append("%.2f (%.2f-%.2f)" % (v.mean(), v.min(), v.max()) if v.size else "NA")
        print("%-12s %22s %22s %22s %22s" % tuple([t[:12]] + cells))

    # ---- figure ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    conds = []
    for s in samples:
        if s["condition"] not in conds:
            conds.append(s["condition"])
    ccol = {c: COND_COLORS[k % len(COND_COLORS)] for k, c in enumerate(conds)}
    panels = [("raw_pearson_log1p", "raw signal, Pearson of log1p\n(bins with signal in either)"),
              ("score_pearson", "BEARING score, Pearson\n(same bins)"),
              ("raw_top1_overlap", "raw signal\ntop-1% overlap (Jaccard)"),
              ("score_top1_overlap", "BEARING score\ntop-1% overlap (Jaccard)")]
    fig, axes = plt.subplots(1, 4, figsize=(15, 4.6), sharey=True)
    rng = np.random.default_rng(1)
    for ax, (key, title) in zip(axes, panels):
        for ti, t in enumerate(names):
            sel = [r for r in rows if r["track"] == t and r["bin_set"] == "signal_any"]
            bt = [r[key] for r in sel if r["pair_type"] == "between"]
            if bt:
                ax.scatter(ti + rng.uniform(-0.22, 0.22, len(bt)), bt, s=9,
                           color="#b0b0b0", alpha=0.6, linewidths=0, zorder=2)
            rp = [r for r in sel if r["pair_type"] == "replicate"]
            off = np.linspace(-0.18, 0.18, max(len(rp), 1))
            for o, r in zip(off, rp):
                ax.scatter(ti + o, r[key], s=46, color=ccol[r["condition_a"]],
                           edgecolors="black", linewidths=0.5, zorder=3)
        ax.axhline(0, color="black", lw=0.6)
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels(names, rotation=40, ha="right", fontsize=9)
        ax.set_title(title, fontsize=10)
        ax.set_ylim(-0.25, 1.02)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0].set_ylabel("replicate concordance")
    handles = [plt.Line2D([0], [0], marker="o", ls="", color=ccol[c], markeredgecolor="black",
                          markersize=7, label="%s rep vs rep" % c) for c in conds]
    if not a.replicates_only:
        handles.append(plt.Line2D([0], [0], marker="o", ls="", color="#b0b0b0",
                                  markersize=4, label="between conditions"))
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=9)
    fig.suptitle("Replicate concordance per track (%s)" % ", ".join(chroms), fontsize=11)
    fig.subplots_adjust(left=0.06, right=0.99, top=0.80, bottom=0.30, wspace=0.08)
    fig.savefig(a.out + ".pdf")
    fig.savefig(a.out + ".png", dpi=200)
    print("\nwrote %s.tsv, %s.pdf, %s.png" % (a.out, a.out, a.out))


if __name__ == "__main__":
    main()
