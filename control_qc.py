#!/usr/bin/env python3
# ----------------------------------------------------------------------
# Title    : control_qc.py
# Version  : 1.0.0  (2026-12-08)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-08
# ----------------------------------------------------------------------
"""
Does each IgG / input BigWig look like a control? QC before any control is
used for subtraction.

A usable control is background: it covers the genome evenly, has no sharp
peaks, and is not enriched where its ChIP / CUT&RUN track has its peaks. This
script measures that from the BigWigs alone, for every control named in the
controls map and, as a reference for what an enriched track looks like, for
every signal track of the map.

PER TRACK (controls and signals), on the bins of --chroms
  frac_nonzero     share of bins with any signal (inputs: near 1; a CUT&RUN
                   IgG is sparser; near 0 = an almost empty library)
  mean, median_nz  mean over all bins; median of the bins with signal (RPGC
                   coverage of a good input is about 1 everywhere)
  top1_share       share of the total signal that lies in the top 1% of bins
                   (flat background: little above 0.01; a peaky track: much more)
  top01_share      the same for the top 0.1%
  gini             0 = perfectly even coverage, 1 = all signal in one bin
  frac_gt10xmean   share of bins above ten times the mean (peak-like bins)
  max_over_mean    highest bin / mean

PER PAIR (control vs the signal track it is assigned to)
  pearson_log1p            correlation of control and signal over all bins
  ctrl_enrich_at_sig_top1  mean control signal in the signal's top-1% bins,
                           divided by the control's mean. About 1 = the control
                           is blind to the peaks (good). Inputs are often
                           mildly raised at open chromatin (1 to 2). Clearly
                           higher = the control carries the same peaks, and
                           subtracting it would remove real signal.
  top1_overlap             Jaccard overlap of the top-1% bins of control and
                           signal (0 = unrelated)
  scale_bg                 median of signal / control over bins outside the
                           signal's top 5% where both are > 0: the factor that
                           brings the control to the signal's background
  kept_scale1, kept_scale_bg
                           share of the signal's total that remains after
                           max(signal - k * control, 0), with k = 1 (plain
                           RPGC subtraction) and k = scale_bg
  top1_kept_scale_bg       share of the signal's top-1% bins that stay > 0
                           after subtraction with k = scale_bg

FLAGS (prompts to look, not verdicts; thresholds are options)
  SPARSE   frac_nonzero below --sparse (default 0.05): too few reads to
           serve as background at this bin size
  PEAKY    top1_share above --peaky (default 0.15)
  TRACKS_SIGNAL  ctrl_enrich_at_sig_top1 above --leak (default 3)

FIGURE (three panels)
  A  fingerprint (as deepTools plotFingerprint): bins sorted by coverage,
     cumulative share of signal. An ideal input follows the diagonal; an
     enriched track stays low and rises at the end. Controls in colour (IgG
     and input), signal tracks in grey.
  B  frac_nonzero against top1_share, one labelled point per control.
  C  ctrl_enrich_at_sig_top1 per pair.

INPUT
  --map   controls map TSV (columns sample, track, signal_bw, control_bw;
          lines starting with # are skipped)
  --extra more control BigWig names to QC although no track uses them

EXAMPLE (from workflow/)
  python ../control_qc.py --map ../controls_map_draft_2026-12-08.tsv \
      --chroms chr6 chr12 \
      --out results_prior1_n100_l1/signature_2026-12-08/control_qc_chr6_chr12

ASCII only. Reads BigWigs; changes nothing.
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


def read_map(path):
    rows, header = [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if header is None:
                header = parts
                for c in ("sample", "track", "signal_bw", "control_bw"):
                    if c not in header:
                        sys.exit("%s needs the column %s" % (path, c))
                continue
            rows.append(dict(zip(header, parts + [""] * (len(header) - len(parts)))))
    return rows


def find_file(name, dirs):
    if not name.endswith(".bw"):
        name = name + ".bw"
    if os.path.isabs(name) and os.path.exists(name):
        return name
    for d in dirs:
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    return None


def read_bins(path, chroms, bin_size):
    """Mean |signal| per bin, the chromosomes concatenated. Missing = 0."""
    import pyBigWig
    out = []
    bw = pyBigWig.open(path)
    for c in chroms:
        clen = bw.chroms(c)
        if clen is None:
            print("  %s: %s not in the file" % (os.path.basename(path), c))
            out.append(np.zeros(0, dtype=np.float32))
            continue
        n = int(clen) // bin_size
        v = bw.values(c, 0, n * bin_size, numpy=True)
        v = np.abs(np.nan_to_num(v, nan=0.0)).astype(np.float32)
        out.append(v.reshape(n, bin_size).mean(axis=1))
        del v
    bw.close()
    return out


def top_mask(v, frac):
    n = v.size
    k = max(1, int(round(n * frac)))
    thr = np.partition(v, n - k)[n - k]
    if thr <= 0:
        return v > 0
    return v >= thr


def track_stats(v):
    tot = float(v.sum())
    nz = v[v > 0]
    mean = float(v.mean()) if v.size else float("nan")
    d = dict(bins=int(v.size), frac_nonzero=float(nz.size) / v.size if v.size else float("nan"),
             mean=mean, median_nz=float(np.median(nz)) if nz.size else 0.0)
    if tot <= 0:
        d.update(top1_share=float("nan"), top01_share=float("nan"), gini=float("nan"),
                 frac_gt10xmean=float("nan"), max_over_mean=float("nan"))
        return d
    s = np.sort(v.astype(np.float64))
    n = s.size
    k1, k01 = max(1, int(round(n * 0.01))), max(1, int(round(n * 0.001)))
    cum = np.cumsum(s)
    gini = float((n + 1 - 2.0 * (cum.sum() / cum[-1])) / n)
    d.update(top1_share=float(s[-k1:].sum() / tot), top01_share=float(s[-k01:].sum() / tot),
             gini=gini, frac_gt10xmean=float((v > 10.0 * mean).mean()),
             max_over_mean=float(s[-1] / mean))
    return d


def pair_stats(sig, ctl):
    d = {}
    ls, lc = np.log1p(sig.astype(np.float64)), np.log1p(ctl.astype(np.float64))
    d["pearson_log1p"] = (float(np.corrcoef(ls, lc)[0, 1])
                          if ls.std() > 0 and lc.std() > 0 else float("nan"))
    st1, ct1 = top_mask(sig, 0.01), top_mask(ctl, 0.01)
    cm = float(ctl.mean())
    d["ctrl_enrich_at_sig_top1"] = float(ctl[st1].mean() / cm) if cm > 0 else float("nan")
    un = int((st1 | ct1).sum())
    d["top1_overlap"] = float((st1 & ct1).sum()) / un if un else float("nan")
    bg = (~top_mask(sig, 0.05)) & (sig > 0) & (ctl > 0)
    k = float(np.median(sig[bg] / ctl[bg])) if int(bg.sum()) >= 100 else float("nan")
    d["scale_bg"] = k
    d["n_bg_bins"] = int(bg.sum())
    tot = float(sig.sum())
    d["kept_scale1"] = float(np.clip(sig - ctl, 0, None).sum() / tot) if tot > 0 else float("nan")
    if np.isfinite(k) and tot > 0:
        sub = np.clip(sig - k * ctl, 0, None)
        d["kept_scale_bg"] = float(sub.sum() / tot)
        d["top1_kept_scale_bg"] = float((sub[st1] > 0).mean())
    else:
        d["kept_scale_bg"] = d["top1_kept_scale_bg"] = float("nan")
    return d


def fmt(x):
    if isinstance(x, float):
        return "NA" if not np.isfinite(x) else ("%.4g" % x)
    return str(x)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True)
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--chroms", nargs="+", default=["chr6", "chr12"])
    ap.add_argument("--bin-size", type=int, default=200)
    ap.add_argument("--signal-dir", default=SIGNAL_DIR)
    ap.add_argument("--control-dirs", nargs="+", default=CONTROL_DIRS)
    ap.add_argument("--extra", nargs="*", default=[],
                    help="further control BigWig names to QC (no pair statistics)")
    ap.add_argument("--sparse", type=float, default=0.05)
    ap.add_argument("--peaky", type=float, default=0.15)
    ap.add_argument("--leak", type=float, default=3.0)
    a = ap.parse_args()

    rows = read_map(a.map)
    ctl_names = []
    for r in rows:
        if r["control_bw"] and r["control_bw"] not in ctl_names:
            ctl_names.append(r["control_bw"])
    for e in a.extra:
        e = e if e.endswith(".bw") else e + ".bw"
        if e not in ctl_names:
            ctl_names.append(e)

    cache, missing = {}, []

    def load(name, dirs, kind):
        if name in cache:
            return cache[name]
        p = find_file(name, dirs)
        if p is None:
            missing.append("%s (%s)" % (name, kind))
            cache[name] = None
            return None
        print("reading %s %s" % (kind, os.path.basename(p)))
        cache[name] = np.concatenate(read_bins(p, a.chroms, a.bin_size))
        return cache[name]

    trows, prows = [], []
    for name in ctl_names:
        v = load(name, a.control_dirs, "control")
        if v is None:
            continue
        users = ["%s:%s" % (r["sample"], r["track"]) for r in rows if r["control_bw"] == name]
        st = track_stats(v)
        flags = []
        if st["frac_nonzero"] < a.sparse:
            flags.append("SPARSE")
        if np.isfinite(st["top1_share"]) and st["top1_share"] > a.peaky:
            flags.append("PEAKY")
        kind = "IgG" if "igg" in name.lower() else "input"
        trows.append(dict(type="control", kind=kind, name=name[:-3], used_by=len(users),
                          users=";".join(users), **st, flags=";".join(flags)))
    for r in rows:
        s = load(r["signal_bw"], [a.signal_dir], "signal")
        if s is None:
            continue
        nm = os.path.basename(r["signal_bw"])[:-3]
        if not any(t["type"] == "signal" and t["name"] == nm for t in trows):
            trows.append(dict(type="signal", kind=r["track"], name=nm, used_by=0,
                              users="%s:%s" % (r["sample"], r["track"]),
                              **track_stats(s), flags=""))
        c = cache.get(r["control_bw"]) if r["control_bw"] else None
        if c is None:
            continue
        ps = pair_stats(s, c)
        flag = "TRACKS_SIGNAL" if (np.isfinite(ps["ctrl_enrich_at_sig_top1"])
                                   and ps["ctrl_enrich_at_sig_top1"] > a.leak) else ""
        prows.append(dict(sample=r["sample"], track=r["track"], signal=nm,
                          control=r["control_bw"][:-3], **ps, flag=flag))
        if flag:
            for t in trows:
                if t["type"] == "control" and t["name"] == r["control_bw"][:-3] \
                        and "TRACKS_SIGNAL" not in t["flags"]:
                    t["flags"] = ";".join([x for x in (t["flags"], "TRACKS_SIGNAL") if x])

    tcols = ["type", "kind", "name", "used_by", "bins", "frac_nonzero", "mean", "median_nz",
             "top1_share", "top01_share", "gini", "frac_gt10xmean", "max_over_mean", "flags",
             "users"]
    pcols = ["sample", "track", "signal", "control", "pearson_log1p",
             "ctrl_enrich_at_sig_top1", "top1_overlap", "scale_bg", "n_bg_bins",
             "kept_scale1", "kept_scale_bg", "top1_kept_scale_bg", "flag"]
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    for path, cols, data in ((a.out + ".tracks.tsv", tcols, trows),
                             (a.out + ".pairs.tsv", pcols, prows)):
        with open(path, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in data:
                fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")

    print("\nbin size %d on %s" % (a.bin_size, ", ".join(a.chroms)))
    if missing:
        print("NOT FOUND: " + "; ".join(missing))
    print("\nCONTROLS (reference: median of the signal tracks in the last row)")
    print("%-44s %-5s %4s %8s %7s %8s %8s %6s  %s"
          % ("control", "kind", "used", "nonzero", "mean", "top1", "top0.1", "gini", "flags"))
    for t in trows:
        if t["type"] == "control":
            print("%-44s %-5s %4d %8s %7s %8s %8s %6s  %s"
                  % (t["name"][:44], t["kind"], t["used_by"], fmt(t["frac_nonzero"]),
                     fmt(t["mean"]), fmt(t["top1_share"]), fmt(t["top01_share"]),
                     fmt(t["gini"]), t["flags"]))
    sg = [t for t in trows if t["type"] == "signal"]
    if sg:
        def med(k):
            x = np.array([t[k] for t in sg], dtype=float)
            x = x[np.isfinite(x)]
            return float(np.median(x)) if x.size else float("nan")
        print("%-44s %-5s %4s %8s %7s %8s %8s %6s"
              % ("(median of %d signal tracks)" % len(sg), "", "", fmt(med("frac_nonzero")),
                 fmt(med("mean")), fmt(med("top1_share")), fmt(med("top01_share")),
                 fmt(med("gini"))))
    print("\nPAIRS")
    print("%-10s %-8s %-40s %7s %8s %8s %8s %8s %8s  %s"
          % ("sample", "track", "control", "pearson", "enrich", "overlap", "scale_bg",
             "kept_k1", "kept_bg", "flag"))
    for p in prows:
        print("%-10s %-8s %-40s %7s %8s %8s %8s %8s %8s  %s"
              % (p["sample"], p["track"], p["control"][:40], fmt(p["pearson_log1p"]),
                 fmt(p["ctrl_enrich_at_sig_top1"]), fmt(p["top1_overlap"]), fmt(p["scale_bg"]),
                 fmt(p["kept_scale1"]), fmt(p["kept_scale_bg"]), p["flag"]))

    # ---- figure ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(17, 5.6),
                                     gridspec_kw=dict(width_ratios=[1.0, 1.0, 1.25]))
    colk = {"IgG": "#d95f02", "input": "#1b9e77"}
    q = np.linspace(0, 1, 501)

    def lorenz(v):
        s = np.sort(v.astype(np.float64))
        tot = s.sum()
        if tot <= 0:
            return None
        cum = np.concatenate([[0.0], np.cumsum(s) / tot])
        return np.interp(q, np.linspace(0, 1, cum.size), cum)

    for t in trows:
        if t["type"] != "signal":
            continue
        lz = lorenz(cache[[r["signal_bw"] for r in rows
                           if os.path.basename(r["signal_bw"])[:-3] == t["name"]][0]])
        if lz is not None:
            ax.plot(q, lz, color="#b5b5b5", lw=0.6, zorder=1)
    for t in trows:
        if t["type"] != "control":
            continue
        lz = lorenz(cache[t["name"] + ".bw"])
        if lz is not None:
            ax.plot(q, lz, color=colk[t["kind"]], lw=1.3, zorder=3,
                    ls="--" if t["flags"] else "-")
    ax.plot([0, 1], [0, 1], color="black", lw=0.6, ls=":")
    ax.set_xlabel("bins, ranked by coverage (share)")
    ax.set_ylabel("cumulative share of signal")
    ax.set_title("A  fingerprint (diagonal = even coverage)", fontsize=10, loc="left")
    ax.legend(handles=[plt.Line2D([0], [0], color=colk["input"], label="input"),
                       plt.Line2D([0], [0], color=colk["IgG"], label="IgG"),
                       plt.Line2D([0], [0], color="black", ls="--", label="control with a flag"),
                       plt.Line2D([0], [0], color="#b5b5b5", label="signal tracks")],
              frameon=False, fontsize=8, loc="upper left")

    cts = [t for t in trows if t["type"] == "control"]
    for i, t in enumerate(cts):
        if not np.isfinite(t["top1_share"]):
            continue
        bx.scatter(t["frac_nonzero"], t["top1_share"], s=40, color=colk[t["kind"]],
                   edgecolors="black", linewidths=0.4, zorder=3)
        bx.annotate(str(i + 1), (t["frac_nonzero"], t["top1_share"]), fontsize=7,
                    xytext=(4, 3), textcoords="offset points")
    if sg:
        bx.scatter([t["frac_nonzero"] for t in sg], [t["top1_share"] for t in sg], s=10,
                   color="#b5b5b5", zorder=1)
    bx.axhline(a.peaky, color="black", lw=0.5, ls=":")
    bx.axvline(a.sparse, color="black", lw=0.5, ls=":")
    bx.set_xlabel("share of bins with signal")
    bx.set_ylabel("share of signal in the top 1% of bins")
    bx.set_title("B  coverage and peakiness (grey = signal tracks)", fontsize=10, loc="left")
    key = "\n".join("%d  %s" % (i + 1, t["name"][:46]) for i, t in enumerate(cts))
    fig.text(0.005, 0.005, key, fontsize=5.5, va="bottom", ha="left", family="monospace")

    if prows:
        yy = np.arange(len(prows))[::-1]
        vals = [p["ctrl_enrich_at_sig_top1"] for p in prows]
        cols = [colk["IgG" if "igg" in p["control"].lower() else "input"] for p in prows]
        cx.barh(yy, [v if np.isfinite(v) else 0 for v in vals], color=cols, height=0.7)
        cx.axvline(1.0, color="black", lw=0.6)
        cx.axvline(a.leak, color="black", lw=0.5, ls=":")
        cx.set_yticks(yy)
        cx.set_yticklabels(["%s %s" % (p["sample"], p["track"]) for p in prows], fontsize=6.5)
        cx.set_xlabel("control signal at the track's top-1% bins / control mean")
        cx.set_title("C  does the control follow the peaks? (1 = no)", fontsize=10, loc="left")
    for axx in (ax, bx, cx):
        for sp in ("top", "right"):
            axx.spines[sp].set_visible(False)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.93,
                        bottom=0.12 + 0.012 * len(cts), wspace=0.28)
    fig.savefig(a.out + ".pdf")
    fig.savefig(a.out + ".png", dpi=170)
    print("\nwrote %s.tracks.tsv, %s.pairs.tsv, %s.pdf, %s.png" % ((a.out,) * 4))


if __name__ == "__main__":
    main()
