#!/usr/bin/env python3
# ----------------------------------------------------------------------
# Title    : indep_all_samples.py
# Version  : 1.0.0
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-09
# ----------------------------------------------------------------------
"""
All samples of the sample sheet at once: does scoring each track on its own
(variant indep of dev/rna_dominance_diagnostic.py 1.5.0) change the
sample-by-sample Spearman picture, and do the scores keep the replicate
agreement of the raw signal?

For every sample of --conditions (default: all in the sheet) on --chroms the
script scores the six tracks with the production scorer and with indep
(c_i = median nonzero raw value of track i pooled over ALL samples read),
using the functions of rna_dominance_diagnostic.py, and writes

  PREFIX.spearman_pairs.tsv   every sample pair x track x variant
                              (production, indep, raw): Spearman over all
                              bins (rho_all, the mode of the genome-wide
                              spearman.pdf), over bins where either value is
                              > 0 (rho_any) and where both are (rho_both),
                              the bin counts, and the Jaccard overlap of the
                              two top-1% sets (top 1% of the bins > 0, as in
                              the diagnostic). "raw" = the clipped,
                              blacklist-zeroed signal itself, on the same
                              bins - the level the scores can be compared to.
  PREFIX.replicates.tsv       the replicate rows of that table (same
                              condition), one line per condition x track,
                              the three variants side by side
  PREFIX.spearman_mean.tsv    sample x sample matrix of rho_all averaged
                              over the six tracks, per variant
  PREFIX.spearman.pdf / .png  the two mean matrices as heatmaps (production,
                              indep) with the values printed, and one small
                              heatmap per track and variant
  PREFIX.summary.txt          replicate table + for each sample whether its
                              replicate is its most similar sample

Reads BigWigs only; writes only PREFIX.*. Scoring only: no differential, no
p-values. Q of each sample is computed from the chromosomes read.

Usage (from workflow/, cluster env; needs rna_dominance_diagnostic.py 1.5.0):
  python ../indep_all_samples.py --samples config/samples.tsv \\
      --base-dir /mnt/isilon/bassing_lab/integration_paper/bearing \\
      --chroms chr6,chr12 --chrom-sizes resources/mm10.chrom.sizes \\
      --categories ../categories/mm10_6track_panel.yaml \\
      --blacklist results_prior1_n100_l1/blacklist/merged_blacklist.bed \\
      --out results_prior1_n100_l1/signature_2026-12-08/indep/all_samples_chr6_chr12

ASCII only.
"""

import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for cand in (os.path.join(HERE, "dev"), HERE, os.path.join(HERE, "..", "dev")):
    if os.path.exists(os.path.join(cand, "rna_dominance_diagnostic.py")):
        sys.path.insert(0, cand)
        break

VERSION = "1.0.0"
VARIANTS = ("production", "indep", "raw")


def rank_cols(m):
    from scipy.stats import rankdata
    return np.column_stack([rankdata(m[:, j]) for j in range(m.shape[1])])


def pearson(a, b):
    if a.size < 3 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def spearman_subset(a, b, mask):
    from scipy.stats import rankdata
    if int(mask.sum()) < 3:
        return float("nan")
    return pearson(rankdata(a[mask]), rankdata(b[mask]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--base-dir", default=None)
    ap.add_argument("--conditions", default=None, help="comma-separated (default: all)")
    ap.add_argument("--chroms", default="chr6,chr12")
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--categories", default=None)
    ap.add_argument("--rna-cols", default=None)
    ap.add_argument("--blacklist", default=None)
    ap.add_argument("--min-signal", type=float, default=0.1)
    ap.add_argument("--prior-strength", type=float, default=1.0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args(argv)

    import rna_dominance_diagnostic as rdd
    if "indep" not in rdd.VARIANTS:
        sys.exit("ERROR: rna_dominance_diagnostic.py %s has no indep variant (need 1.5.0)"
                 % rdd.VERSION)
    b2q = rdd.b2q
    sheet = rdd.read_sample_sheet(a.samples, a.base_dir or os.getcwd())
    conds = [c for c in a.conditions.split(",") if c] if a.conditions else list(sheet)
    miss = [c for c in conds if c not in sheet]
    if miss:
        sys.exit("ERROR: conditions not in the sheet: %s (have %s)" % (miss, sorted(sheet)))
    chroms = [c for c in a.chroms.split(",") if c]
    sizes = rdd.read_chrom_sizes(a.chrom_sizes)
    n_tracks = len(sheet[conds[0]][0][1])
    names, neg = rdd.read_track_names(a.categories, n_tracks)
    ip, im = rdd.find_rna_strands(names, a.rna_cols)
    blacklist = b2q.load_blacklist(a.blacklist) if a.blacklist else None

    data, order = {}, []
    for cond in conds:
        for sample, paths in sheet[cond]:
            print("reading %s" % sample, file=sys.stderr)
            data[sample] = (cond, rdd.read_sample(paths, chroms, sizes, neg, blacklist))
            order.append((sample, cond))
    cof = rdd.track_cofactors(data)

    mats = {v: {} for v in VARIANTS}
    for sample, (cond, sd) in data.items():
        mats["production"][sample] = rdd.score_sample(sd, "production", ip, im, a.min_signal,
                                                      a.prior_strength, cof)[0].astype(np.float64)
        mats["indep"][sample] = rdd.score_sample(sd, "indep", ip, im, a.min_signal,
                                                 a.prior_strength, cof)[0].astype(np.float64)
        mats["raw"][sample] = np.concatenate(
            [np.clip(sd[c][1].astype(np.float64), 0.0, None) for c in sd])
    ranks = {v: {s: rank_cols(mats[v][s]) for s in mats[v]} for v in VARIANTS}

    S = [s for s, _ in order]
    cond_of = dict(order)
    n = len(S)
    prow = []
    mean_all = {v: np.eye(n) for v in VARIANTS}
    per_track = {v: np.ones((n_tracks, n, n)) for v in VARIANTS}
    for v in VARIANTS:
        for x in range(n):
            for y in range(x + 1, n):
                A, B = mats[v][S[x]], mats[v][S[y]]
                RA, RB = ranks[v][S[x]], ranks[v][S[y]]
                acc = []
                for j, name in enumerate(names):
                    aa, bb = A[:, j], B[:, j]
                    r_all = pearson(RA[:, j], RB[:, j])
                    any_ = (aa > 0) | (bb > 0)
                    both = (aa > 0) & (bb > 0)
                    ta, tb = rdd._top_set(aa), rdd._top_set(bb)
                    un = int((ta | tb).sum())
                    prow.append(dict(
                        variant=v, sample_a=S[x], sample_b=S[y],
                        pair=("replicate" if cond_of[S[x]] == cond_of[S[y]] else "between"),
                        condition_a=cond_of[S[x]], condition_b=cond_of[S[y]], track=name,
                        rho_all=r_all, rho_any=spearman_subset(aa, bb, any_),
                        rho_both=spearman_subset(aa, bb, both),
                        n_any=int(any_.sum()), n_both=int(both.sum()),
                        top1_overlap=(float((ta & tb).sum()) / un) if un else float("nan")))
                    per_track[v][j, x, y] = per_track[v][j, y, x] = r_all
                    acc.append(r_all)
                mean_all[v][x, y] = mean_all[v][y, x] = float(np.nanmean(acc))

    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    rdd._write_tsv(a.out + ".spearman_pairs.tsv", prow)
    mrows = []
    for v in VARIANTS:
        for x in range(n):
            mrows.append(dict(variant=v, sample=S[x],
                              **{S[y]: float(mean_all[v][x, y]) for y in range(n)}))
    rdd._write_tsv(a.out + ".spearman_mean.tsv", mrows)

    # replicate table
    text = ["indep_all_samples.py %s  (rna_dominance_diagnostic.py %s)  chroms %s  samples %d"
            % (VERSION, rdd.VERSION, ",".join(chroms), n),
            "replicate 1 vs 2 per condition and track: production | indep | raw",
            "  %-8s %-10s %-26s %-26s %-26s"
            % ("cond", "track", "rho_all  prod indep raw", "rho_both prod indep raw",
               "top1     prod indep raw")]
    rrows = []
    for cond in conds:
        for name in names:
            got = {v: [r for r in prow if r["variant"] == v and r["pair"] == "replicate"
                       and r["condition_a"] == cond and r["track"] == name] for v in VARIANTS}
            if not got["raw"]:
                continue
            r = dict(condition=cond, track=name)
            for key in ("rho_all", "rho_any", "rho_both", "top1_overlap"):
                for v in VARIANTS:
                    r["%s_%s" % (key, v)] = float(np.nanmean([q[key] for q in got[v]]))
            rrows.append(r)
            text.append("  %-8s %-10s %8.2f %5.2f %5.2f      %8.2f %5.2f %5.2f      %8.2f %5.2f %5.2f"
                        % (cond, name, r["rho_all_production"], r["rho_all_indep"], r["rho_all_raw"],
                           r["rho_both_production"], r["rho_both_indep"], r["rho_both_raw"],
                           r["top1_overlap_production"], r["top1_overlap_indep"],
                           r["top1_overlap_raw"]))
    rdd._write_tsv(a.out + ".replicates.tsv", rrows)
    text.append("")
    text.append("mean rho_all over the six tracks: is the replicate the most similar sample?")
    for v in VARIANTS:
        text.append("  %s" % v)
        for x in range(n):
            others = [(mean_all[v][x, y], S[y]) for y in range(n) if y != x]
            best = max(others)
            reps = [val for val, s in others if cond_of[s] == cond_of[S[x]]]
            rep = max(reps) if reps else float("nan")
            nonrep = max([val for val, s in others if cond_of[s] != cond_of[S[x]]] or [float("nan")])
            text.append("    %-12s replicate %.2f  best other condition %.2f  margin %+.2f  %s"
                        % (S[x], rep, nonrep, rep - nonrep,
                           "replicate is closest" if cond_of[best[1]] == cond_of[S[x]]
                           else "closest is %s" % best[1]))
    txt = "\n".join(text) + "\n"
    with open(a.out + ".summary.txt", "w") as fh:
        fh.write(txt)
    sys.stdout.write(txt)

    if not a.no_plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig = plt.figure(figsize=(13, 5.6 + 2.6 * 2))
        gs = fig.add_gridspec(3, 12, height_ratios=[5.6, 2.6, 2.6])
        for k, v in enumerate(("production", "indep")):
            ax = fig.add_subplot(gs[0, k * 6:(k + 1) * 6])
            imh = ax.imshow(mean_all[v], vmin=-1, vmax=1, cmap="RdBu_r")
            ax.set_xticks(range(n))
            ax.set_yticks(range(n))
            ax.set_xticklabels(S, rotation=60, ha="right", fontsize=8)
            ax.set_yticklabels(S, fontsize=8)
            for x in range(n):
                for y in range(n):
                    val = mean_all[v][x, y]
                    ax.text(y, x, "%.2f" % val, ha="center", va="center", fontsize=7,
                            color="white" if abs(val) > 0.6 else "black")
            ax.set_title("%s scoring: Spearman of scores, all bins, mean of %d tracks (%s)"
                         % ("current" if v == "production" else "independent", n_tracks,
                            ",".join(chroms)), fontsize=9)
            fig.colorbar(imh, ax=ax, fraction=0.046, pad=0.04)
        for k, v in enumerate(("production", "indep")):
            for j, name in enumerate(names):
                ax = fig.add_subplot(gs[1 + k, j * 2:(j + 1) * 2])
                ax.imshow(per_track[v][j], vmin=-1, vmax=1, cmap="RdBu_r")
                ax.set_xticks([])
                ax.set_yticks([])
                ax.set_title("%s\n%s" % (name, "current" if v == "production" else "independent"),
                             fontsize=8)
        fig.tight_layout()
        fig.savefig(a.out + ".spearman.pdf")
        fig.savefig(a.out + ".spearman.png", dpi=150)
    return 0


if __name__ == "__main__":
    sys.exit(main())
