#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : dev/rna_dominance_diagnostic.py
# Version  : 1.6.1
# Date     : 2026-12-09 (1.6.1: --swap-null-bed writes the called bins,
#            output only, no number changes. 1.6.0: --swap-null = replicate label-swap null
#            with strata for the bin statistic l1 of every variant
#            (and l1 without cohesin), BH calls, region enrichment;
#            off by default, everything else unchanged.
#            1.5.0: variants indep and xs_match_indep = each
#            track scored against its OWN background, no composition across
#            tracks (test of option F3, claude/scoring_options_2026-12-09.md);
#            existing variants unchanged.
#            1.4.0 2026-12-08: track-swap test, PREFIX.swap.tsv: how much
#            does replicate noise in ONE input track move the score of
#            every track? Scoring unchanged.
#            1.3.0: variants xs_nzq, xs_match and xs_match_nzq =
#            per-track quantile normalisation ACROSS samples, to remove
#            library-wide differences in one track; per-track direction balance of the
#            differential, PREFIX.direction.tsv; replicate concordance of
#            the scores per track and variant, PREFIX.replicates.tsv.
#            Production scoring unchanged.
#            1.2.0 2026-11-08: per-track tail statistics of the raw signal,
#            PREFIX.tail_stats.tsv, and --tail-only; scoring unchanged.
#            1.1.0 2026-11-07: data-dependent transform variants log1p_rna
#            and asinh_auto, known-region check, lead-share of top bins;
#            1.0.0 2026-11-05)
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
"""
rna_dominance_diagnostic.py
===========================
Scoring-only sensitivity check: how much of the RNA dominance of BEARING's
differential calls comes from HOW the panel is scored?

In the l1 production run 83-100% of the genome-wide BH regions are led by an
RNA strand and no region is led by CTCF. Candidate scoring causes:
  * the strand split: one transcribed strand of a gene is ~100% of a bin's
    signal, the most extreme composition BEARING can score;
  * dynamic range: RNA (CPM) and ChIP / CUT&RUN tracks are on different
    scales before the composition is formed (RNA is heavy-tailed: a few
    exonic bins carry values orders of magnitude above the ChIP tracks).
This script rescores two conditions on a few chromosomes under pre-specified
variants and reports which track leads the strongest differential bins and
regions in each:

  production        the production scorer (no normalisation)
  merge_strands     RNA+ and RNA- summed into one RNA track before scoring
  nzq               per-track nonzero-quantile normalisation (the existing
                    bigwig_to_qcat --normalize-method nonzero-quantile)
  merge_strands_nzq both
  log1p_rna         (1.1.0) RNA tracks only: x -> log1p(x / c_i)
  asinh_auto        (1.1.0) every track: x -> asinh(x / c_i)
  xs_nzq            (1.3.0) ACROSS samples, one track at a time: the nonzero
                    values of track i in every sample read (both conditions,
                    all replicates) are mapped by rank onto one shared
                    reference distribution (the production function
                    nonzero_quantile_normalize_columns with samples as
                    columns). A library whose track i is globally higher,
                    lower or more compressed than the same track in the
                    other samples is brought onto the common scale. Zeros
                    stay zero and the rank order inside a sample is kept, so
                    WHERE a sample has its strongest signal is unchanged.
                    Tracks keep their different scales relative to each
                    other (RNA stays heavy-tailed).
  xs_match          (1.3.0) xs_nzq after matching SPARSITY: for track i,
                    every sample keeps only as many bins as the sparsest
                    sample has nonzero (its own highest ones; the rest are
                    set to 0), then xs_nzq. Libraries differ not only in
                    scale but in how much of the genome carries low
                    background signal (for example 21% against 71% nonzero
                    bins in the cohesin tracks); xs_nzq keeps that
                    difference, xs_match removes it.
  xs_match_nzq      (1.3.0) xs_match, then the within-sample nzq of above
                    (tracks also brought onto one scale inside each sample)
  indep             (1.5.0) EACH TRACK SCORED ON ITS OWN. Production forms one
                    composition per bin over all tracks (P_bi = x_bi / sum_j
                    x_bj), so the score of track i moves whenever another
                    track of the bin moves (the coupling the track-swap test
                    shows). indep replaces the composition across tracks by
                    a two-part composition of track i against its own
                    background level c_i:
                        P_bi = x_bi / (x_bi + c_i)
                        Q_i  = mean over all bins read of P_bi (per sample,
                               as production computes Q)
                        s_bi = max( P_bi * log2(P_bi / Q_i), 0 )
                    c_i = the cofactor below (median nonzero raw value of
                    track i, pooled over all samples of both conditions, so
                    between-condition differences are kept). Same KL form
                    as production; no other track enters s_bi. x = 0 gives
                    P = 0 and score 0, so no pseudocount, no composition
                    prior and no low-signal mask are needed (none is
                    applied; c_i plays the role of the prior: a bin far
                    below c_i has P near 0). The maximum score of track i is
                    log2(1 / Q_i): a track with signal almost everywhere
                    (ATAC) has a small range, a sparse track a large one.
                    The track-swap test is trivially 1.00 off the diagonal
                    for this variant (by construction).
  xs_match_indep    (1.5.0) xs_match, then indep (c_i = median nonzero value
                    of the xs_match signal, pooled over the samples)

What the xs_ variants assume: that the distribution of a track over the chromosomes
read is the same in every sample, i.e. that differences between conditions
are local, not global. That is reasonable for two conditions of one cell
stage (DN vs EbKO) and questionable between cell types. With one library
platform per condition a real global difference and a library difference
cannot be told apart; these variants remove both.

c_i is DATA-DEPENDENT: the median of the nonzero raw values of track i, pooled
over all samples of both conditions and all chromosomes read (one cofactor per
track, shared by the samples, so real between-condition differences in a track
are kept). Values well below c_i stay nearly linear; values far above c_i are
compressed logarithmically. Both transforms map 0 to 0, so the low-signal mask
(applied, as in production, to the PRE-transform raw signal) and on/off bins are
unchanged; only the relative weight of large values changes. The cofactors are
written to PREFIX.cofactors.tsv.

Scoring uses the production functions of bigwig_to_qcat.py
(mean_signal_in_bins, negative-strand abs, blacklist zeroing,
normalize_signal_matrix, signals_to_prob, kl_scores_per_bin with the low-
signal mask on the PRE-normalisation signal and the composition prior on the
post-normalisation signal), the differential is mean(A reps) - mean(B reps)
per track (compare_qcat), the bin statistic is l1 = sum_i |d_i| and bins
with l1 >= --floor are "tested", as in bearing_pvalue --diff-stat l1.

REPLICATE LABEL-SWAP NULL (1.6.0, --swap-null; needs exactly two replicates
per condition). The same construction as dev/replicate_swap_null.py 1.0.2,
applied to the scores of each variant in memory:
    observed  d  = (A1 + A2)/2 - (B1 + B2)/2
    swap1        = (A1 + B1)/2 - (A2 + B2)/2
    swap2        = (A1 + B2)/2 - (A2 + B1)/2      (per bin and track)
The A-vs-B effect cancels exactly in both swaps and each has the noise
variance of d, so their l1 values, pooled over bins, are an empirical null
for the observed l1 that contains the real replicate disagreement. Noise
grows with signal, so the null is pooled within --swap-strata quantile
strata of c(b) = mean over the four samples of the summed score, which does
not change under relabeling. Tested bins: c(b) > 0 (at least one sample
scores the bin) - no l1 floor, so the test set does not depend on the score
scale of the variant. p = (1 + #null >= observed) / (1 + #null) within the
stratum; BH over the tested bins (--fdr). Two statistics per variant: l1
over all tracks, and l1_nocoh over all tracks except cohesin (with its own
covariate). Under the indep variants leaving a track out does not change
the scores of the others; under production the other tracks' scores still
carry cohesin through the composition. A library / batch difference that
is confounded with the condition is NOT removed by this null (both
replicates of a condition share it); the batch line reports the spread of
swap1 against swap2 (a replicate-batch effect makes swap1 wider).
Written to PREFIX.swapnull.tsv and the summary: tested bins, BH calls,
fraction p < 0.05, lead tracks of the calls, calls per chromosome, and per
--check-regions region the tested and called bins with the enrichment over
the chromosome-wide call rate, and the same for nominal p < 0.05 (for
contrasts in which the two relabelings leave too little resolution for BH
calls).

What this is NOT (without --swap-null): no permutation null, no p-values. The "strongest" bins are
the top --top-fracs of the tested bins by l1, a proxy for what a test would
call. Q (the background composition) is computed from the chromosomes read
(--chroms), not genome-wide; use more chromosomes for a closer match.

OUTPUT (--out PREFIX)
  PREFIX.lead_tracks.tsv  one row per variant x bin set x unit (bins or
                          regions): counts and shares of the lead track, and
                          (bins) the median lead share = |d_lead| / l1
  PREFIX.regions.tsv      (1.1.0) per variant x --check-regions region: tested
                          bins, bins in the top fractions, best l1 rank
                          percentile among tested bins, lead track
  PREFIX.cofactors.tsv    (1.1.0) c_i per track
  PREFIX.tail_stats.tsv   (1.2.0) per track x group (each condition and
                          both pooled; all replicates of a group together):
                          bins read, fraction of bins > 0, quantiles q50 /
                          q90 / q99 / q99.9 and max of the nonzero raw values
                          (after abs of negative-strand tracks and blacklist
                          zeroing, before any transform), q99/q50 and
                          q99.9/q50 (the dynamic range of the track). With
                          --tail-only only this file and the summary are
                          written (no scoring).
  PREFIX.direction.tsv    (1.3.0) per variant x track: among the tested bins
                          with a nonzero differential in that track, the
                          number of bins and the fraction higher in
                          condition A, the signed sum / absolute sum of the
                          differential (0 = balanced, +1 = all A-higher),
                          and the same two numbers for the bins the track
                          leads. A track that is globally shifted between
                          the two conditions shows a fraction far from 0.5.
  PREFIX.replicates.tsv   (1.3.0) per variant x condition x replicate pair x
                          track: Spearman and Pearson of the per-bin scores
                          over bins where at least one of the two scores > 0
                          (any) and Spearman where both do (both), with the
                          bin counts, and the Jaccard overlap of the two
                          top-1% score sets. "between" rows give the same for
                          one replicate of A against one of B.
  PREFIX.swap.tsv         (1.4.0; skip with --no-swap-test) track-swap test,
                          per variant and condition with two replicates:
                          replicate 1 is rescored with ONE track taken from
                          replicate 2 (the five others stay replicate 1's)
                          and compared with the unchanged replicate 1. One
                          row per swapped track x scored track: Pearson and
                          Spearman over bins where either score is > 0, and
                          the Jaccard overlap of the two top-1% score sets.
                          Reading: the score of track j depends on all
                          tracks of the bin, so its agreement between two
                          replicates cannot be judged against the raw
                          agreement of track j alone. The row "swapped = j,
                          scored = j" shows what track j's own replicate
                          noise does to its score; the rows "swapped = i,
                          scored = j" show how much noise in another track i
                          moves it (1.00 = not at all). The replicate rows of
                          PREFIX.replicates.tsv are the case "all tracks
                          swapped". The swap is done on the signal the
                          variant scores (after its normalisation), together
                          with the matching column of the low-signal mask.
  PREFIX.background_q.tsv background composition Q per variant and sample
  PREFIX.summary.txt      human-readable

Bin sets per variant: all tested bins; top fractions of tested bins by l1;
and "prod_top<f>": the bins that are in the production top fraction, scored
under the variant (same bins, so the change in lead track is directly due to
the scoring). Regions: bins of a set merged when < --gap bp apart; lead
track = largest summed |d_i| over the region.

Usage (from workflow/, cluster env: module purge; conda activate bearing;
env -u PYTHONPATH):
  python ../dev/rna_dominance_diagnostic.py \\
    --samples config/samples.tsv --cond-a DN --cond-b S3T3 --chroms chr6 \\
    --base-dir /mnt/isilon/bassing_lab/integration_paper \\
    --chrom-sizes resources/mm10.chrom.sizes \\
    --categories ../categories/mm10_6track_panel.yaml \\
    --blacklist results_prior1_n100_l1/blacklist/merged_blacklist.bed \\
    --variants production,nzq,log1p_rna,asinh_auto \\
    --out results_prior1_n100_l1/table_sources/rna_dominance_v11_DN_vs_S3T3_chr6

ASCII only. Reads BigWigs; writes nothing else.
"""

import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)

import bigwig_to_qcat as b2q  # noqa: E402  production scorer

VERSION = "1.6.1"
VARIANTS = ("production", "merge_strands", "nzq", "merge_strands_nzq",
            "log1p_rna", "asinh_auto", "xs_nzq", "xs_match", "xs_match_nzq",
            "indep", "xs_match_indep")
XS_VARIANTS = ("xs_nzq", "xs_match", "xs_match_nzq", "xs_match_indep")
INDEP_VARIANTS = ("indep", "xs_match_indep")
DEFAULT_REGIONS = ("DJ_RC=chr6:41500000-41551500,"
                   "Vbeta_cluster=chr6:41040000-41290000,"
                   "Trbv1=chr6:40880000-40905000,"
                   "Cd4=chr6:124825000-124950000")


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def read_sample_sheet(path, base_dir):
    """{condition: [(sample, [bw paths in panel order]), ...]} from the
    BEARING sample sheet (rows with a non-empty bw column)."""
    out = {}
    header = None
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = f
                continue
            row = dict(zip(header, f + [""] * (len(header) - len(f))))
            bw = row.get("bw", "").strip()
            if not bw or not row.get("sample", "").strip():
                continue
            paths = [p if os.path.isabs(p) else os.path.normpath(os.path.join(base_dir, p))
                     for p in bw.split(",")]
            out.setdefault(row["condition"], []).append((row["sample"], paths))
    return out


def read_chrom_sizes(path):
    sizes = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                sizes[f[0]] = int(f[1])
    return sizes


def read_track_names(categories_path, n):
    names, neg = None, set()
    if categories_path:
        cats, neg = b2q.load_categories_yaml(categories_path)
        names = []
        for c in cats:
            if isinstance(c, dict):
                names.append(str(c.get("name", "")))
            elif isinstance(c, (list, tuple)) and c:
                names.append(str(c[0]))
            else:
                names.append(str(c))
    if not names or len(names) != n:
        names = ["track%d" % (i + 1) for i in range(n)]
    return names, set(neg)


def find_rna_strands(names, override=None):
    """0-based indices of RNA+ and RNA- from the track names, or --rna-cols."""
    if override:
        a, b = [int(x) - 1 for x in override.split(",")]
        return a, b
    plus = [i for i, n in enumerate(names) if "rna" in n.lower() and "+" in n]
    minus = [i for i, n in enumerate(names) if "rna" in n.lower() and "-" in n]
    if len(plus) != 1 or len(minus) != 1:
        sys.exit("ERROR: could not identify the two RNA strand tracks from the "
                 "category names %s; pass --rna-cols PLUS,MINUS (1-based)" % names)
    return plus[0], minus[0]


def read_sample(paths, chroms, sizes, neg_states, blacklist):
    """Per chromosome raw signal matrix (bins x tracks), as _compute_chrom_cache
    builds it before normalisation: mean per 200-bp bin, abs() of negative-
    strand tracks, blacklisted bins zeroed. Returns {chrom: (bins, matrix)}."""
    import pyBigWig
    out = {}
    for chrom in chroms:
        bins = b2q.bins_for_chrom(sizes[chrom])
        m = np.zeros((len(bins), len(paths)), dtype=np.float32)
        for si, p in enumerate(paths):
            with pyBigWig.open(p) as bw:
                m[:, si] = b2q.mean_signal_in_bins(bw, chrom, bins)
        for neg_idx in neg_states:
            if neg_idx - 1 < m.shape[1]:
                m[:, neg_idx - 1] = np.abs(m[:, neg_idx - 1])
        if blacklist is not None:
            m[b2q.bins_overlapping_blacklist(bins, blacklist, chrom), :] = 0.0
        out[chrom] = (bins, m)
    return out


def parse_regions(spec):
    """'name=chr:start-end,...' -> [(name, chrom, start, end)]"""
    out = []
    for item in [s for s in (spec or "").split(",") if s.strip()]:
        name, loc = item.split("=")
        chrom, rng = loc.split(":")
        a, b = rng.replace("_", "").split("-")
        out.append((name.strip(), chrom.strip(), int(a), int(b)))
    return out


# ---------------------------------------------------------------------------
# Variants and scoring
# ---------------------------------------------------------------------------

def track_cofactors(data):
    """Median of the nonzero raw values of each track, pooled over every
    sample and chromosome read (data = {sample: (cond, {chrom: (bins, m)})}).
    A track with no nonzero value gets cofactor 1."""
    pooled = None
    for _, (_, sd) in data.items():
        for chrom in sd:
            m = np.clip(sd[chrom][1].astype(np.float64), 0.0, None)
            if pooled is None:
                pooled = [[] for _ in range(m.shape[1])]
            for i in range(m.shape[1]):
                v = m[:, i]
                pooled[i].append(v[v > 0])
    cof = []
    for parts in pooled:
        v = np.concatenate(parts) if parts else np.array([])
        cof.append(float(np.median(v)) if v.size else 1.0)
    return np.array(cof, dtype=np.float64)


def cofactors_from_mats(mats):
    """(1.5.0) Median nonzero value per track, pooled over
    mats = {sample: {chrom: matrix}} (for xs_match_indep). 1 if none."""
    pooled = None
    for sm in mats.values():
        for m in sm.values():
            m = np.clip(np.asarray(m, dtype=np.float64), 0.0, None)
            if pooled is None:
                pooled = [[] for _ in range(m.shape[1])]
            for i in range(m.shape[1]):
                v = m[:, i]
                pooled[i].append(v[v > 0])
    cof = []
    for parts in pooled:
        v = np.concatenate(parts) if parts else np.array([])
        cof.append(float(np.median(v)) if v.size else 1.0)
    return np.array(cof, dtype=np.float64)


def indep_scores(X, cof):
    """(1.5.0) Per-track scores without composition across tracks.
    X = (bins x tracks) signal, cof = per-track background level c_i (> 0).
    P_bi = x / (x + c_i); Q_i = mean_b P_bi; s = max(P log2(P/Q), 0); P = 0
    gives 0. Column i of the result depends only on column i of X."""
    x = np.clip(np.asarray(X, dtype=np.float64), 0.0, None)
    c = np.asarray(cof, dtype=np.float64)
    c = np.where(c > 0, c, 1.0)[np.newaxis, :]
    P = x / (x + c)
    Q = P.mean(axis=0)
    Qb = np.where(Q > 0, Q, 1.0)[np.newaxis, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        s = np.where(P > 0, P * np.log2(P / Qb), 0.0)
    return np.clip(s, 0.0, None), Q


TAIL_QS = (0.5, 0.9, 0.99, 0.999)


def tail_stats(data, names, cond_a, cond_b):
    """Per track and group (cond_a, cond_b, pooled): distribution of the
    nonzero raw values (data = {sample: (cond, {chrom: (bins, m)})}).
    Returns a list of row dicts."""
    groups = ((cond_a, (cond_a,)), (cond_b, (cond_b,)), ("pooled", (cond_a, cond_b)))
    rows = []
    for i, name in enumerate(names):
        for gname, conds in groups:
            parts, n_all = [], 0
            for _, (cond, sd) in data.items():
                if cond not in conds:
                    continue
                for chrom in sd:
                    v = np.clip(sd[chrom][1][:, i].astype(np.float64), 0.0, None)
                    n_all += v.size
                    parts.append(v[v > 0])
            v = np.concatenate(parts) if parts else np.array([])
            r = dict(track=name, group=gname, bins=int(n_all),
                     frac_nonzero=(v.size / n_all) if n_all else float("nan"))
            if v.size:
                qs = np.quantile(v, TAIL_QS)
                for q, x in zip(TAIL_QS, qs):
                    r["q%g" % (100 * q)] = float(x)
                r["max"] = float(v.max())
                r["q99_over_q50"] = float(qs[2] / qs[0]) if qs[0] > 0 else float("nan")
                r["q99.9_over_q50"] = float(qs[3] / qs[0]) if qs[0] > 0 else float("nan")
            else:
                for q in TAIL_QS:
                    r["q%g" % (100 * q)] = float("nan")
                r["max"] = r["q99_over_q50"] = r["q99.9_over_q50"] = float("nan")
            rows.append(r)
    return rows


def tail_text(rows):
    out = ["raw-signal tails (nonzero values; before any transform):",
           "  %-12s %-8s %8s %10s %10s %10s %10s %8s %9s"
           % ("track", "group", "nonzero", "q50", "q90", "q99", "q99.9",
              "q99/q50", "q999/q50")]
    for r in rows:
        out.append("  %-12s %-8s %7.1f%% %10.4g %10.4g %10.4g %10.4g %8.3g %9.3g"
                   % (r["track"], r["group"], 100 * r["frac_nonzero"], r["q50"],
                      r["q90"], r["q99"], r["q99.9"], r["q99_over_q50"],
                      r["q99.9_over_q50"]))
    return out


def merge_strands(x, ip, im):
    """Sum the two RNA strand columns into one (placed at the RNA+ position);
    the RNA- column is dropped."""
    y = np.delete(x, im, axis=1)
    pos = ip if ip < im else ip - 1
    y[:, pos] = x[:, ip] + x[:, im]
    return y


def cross_sample_nzq(data, match_sparsity=False):
    """Per-track nonzero-quantile normalisation ACROSS samples.
    match_sparsity: first keep, in every sample, only its k highest bins of
    the track, k = the smallest number of nonzero bins of that track in any
    sample (ties at the threshold are kept); the other bins are set to 0.
    data = {sample: (cond, {chrom: (bins, m)})}. For each track, the column of
    every sample (chromosomes concatenated) becomes one column of a matrix
    that is passed to the production nonzero_quantile_normalize_columns, so
    the samples share one reference distribution for that track. Returns
    {sample: {chrom: normalised matrix}} with the shapes of the input."""
    samples = list(data)
    chroms = list(data[samples[0]][1])
    lens = [data[samples[0]][1][c][1].shape[0] for c in chroms]
    n_tracks = data[samples[0]][1][chroms[0]][1].shape[1]
    out = {s: {c: np.zeros((lens[k], n_tracks), dtype=np.float64)
               for k, c in enumerate(chroms)} for s in samples}
    for j in range(n_tracks):
        M = np.column_stack([
            np.concatenate([np.clip(data[s][1][c][1][:, j].astype(np.float64), 0.0, None)
                            for c in chroms]) for s in samples])
        if match_sparsity:
            k = int((M > 0).sum(axis=0).min())
            if k == 0:
                M[:] = 0.0
            else:
                for si in range(M.shape[1]):
                    col = M[:, si]
                    if int((col > 0).sum()) > k:
                        thr = np.partition(col, col.size - k)[col.size - k]
                        col[col < thr] = 0.0
        N = b2q.nonzero_quantile_normalize_columns(M)
        for si, s in enumerate(samples):
            a = 0
            for k, c in enumerate(chroms):
                out[s][c][:, j] = N[a:a + lens[k], si]
                a += lens[k]
    return out


def variant_matrix(raw, variant, ip, im, cof=None, xs=None):
    """(signal used for P and the prior, pre-normalisation signal used for the
    low-signal mask) for one chromosome of one sample. For every variant the
    mask signal is the untransformed (clipped, strand-merged where relevant)
    raw signal, so the masked bins are the same as in production. xs = this
    sample's cross-sample-normalised matrix for the chromosome (xs_ variants)."""
    x = np.clip(raw.astype(np.float64), 0.0, None)
    if variant in XS_VARIANTS:
        if xs is None:
            raise ValueError("variant %s needs the cross-sample matrix" % variant)
        pre = x
        x = np.array(xs, dtype=np.float64)
        if variant == "xs_match_nzq":
            x = b2q.normalize_signal_matrix(x, method="nonzero-quantile")
        return x, pre
    if variant in ("merge_strands", "merge_strands_nzq"):
        x = merge_strands(x, ip, im)
    pre = x.copy()
    if variant in ("nzq", "merge_strands_nzq"):
        x = b2q.normalize_signal_matrix(x, method="nonzero-quantile")
    elif variant == "log1p_rna":
        for j in (ip, im):
            x[:, j] = np.log1p(x[:, j] / cof[j])
    elif variant == "asinh_auto":
        x = np.arcsinh(x / cof[np.newaxis, :])
    return x, pre


def score_sample(sample_data, variant, ip, im, min_signal, alpha, cof=None, xs=None,
                 keep=None):
    """KL scores (bins x tracks, chromosomes concatenated) and Q, with Q = the
    mean of P over all bins read, as production computes it genome-wide.
    xs = {chrom: matrix} of this sample from cross_sample_nzq (xs_ variants).
    keep = dict that receives the scored signal X and the mask signal PRE
    (bins x tracks, chromosomes concatenated), for the track-swap test."""
    mats, pres, Ps = [], [], []
    for chrom in sample_data:
        x, pre = variant_matrix(sample_data[chrom][1], variant, ip, im, cof,
                                None if xs is None else xs[chrom])
        mats.append(x)
        pres.append(pre)
        if variant not in INDEP_VARIANTS:
            Ps.append(b2q.signals_to_prob(x))
    X = np.concatenate(mats)
    PRE = np.concatenate(pres)
    if variant in INDEP_VARIANTS:
        s, Q = indep_scores(X, cof)
        if keep is not None:
            keep["X"], keep["PRE"] = X, PRE
        return s.astype(np.float32), Q
    P = np.concatenate(Ps)
    Q = P.mean(axis=0)
    s, _ = b2q.kl_scores_per_bin(P, Q, raw_signal_matrix=PRE, min_signal=min_signal,
                                 prior_strength=alpha, prior_source=X)
    if keep is not None:
        keep["X"], keep["PRE"] = X, PRE
    return s.astype(np.float32), Q


def score_matrices(X, PRE, min_signal, alpha, indep_cof=None):
    """Score a (bins x tracks) signal matrix exactly as score_sample does
    after the variant's normalisation (1.4.0, for the track-swap test).
    indep_cof (1.5.0): score with indep_scores instead (indep variants)."""
    if indep_cof is not None:
        return indep_scores(X, indep_cof)[0].astype(np.float32)
    P = b2q.signals_to_prob(X)
    Q = P.mean(axis=0)
    s, _ = b2q.kl_scores_per_bin(P, Q, raw_signal_matrix=PRE, min_signal=min_signal,
                                 prior_strength=alpha, prior_source=X)
    return s.astype(np.float32)


def swap_rows(base, donor, s_base, names, min_signal, alpha, indep_cof=None):
    """Track-swap test for one replicate pair. base / donor = dicts with the
    scored signal X and the mask signal PRE of two replicates. For each track
    i, base is rescored with column i taken from donor and compared, per
    scored track, with the unchanged base scores s_base."""
    rows = []
    for i, swapped in enumerate(names):
        X = base["X"].copy()
        PRE = base["PRE"].copy()
        X[:, i] = donor["X"][:, i]
        PRE[:, i] = donor["PRE"][:, i]
        s_sw = score_matrices(X, PRE, min_signal, alpha, indep_cof)
        for r in pair_concordance(s_base, s_sw, names):
            rows.append(dict(swapped_track=swapped, scored_track=r["track"],
                             n_any=r["n_any"], pearson_any=r["pearson_any"],
                             spearman_any=r["spearman_any"],
                             top1_overlap=r["top1_overlap"]))
    return rows


def variant_names(names, variant, ip, im):
    if variant in ("merge_strands", "merge_strands_nzq"):
        out = list(names)
        out[ip] = "RNA (both strands)"
        del out[im]
        return out
    return list(names)


# ---------------------------------------------------------------------------
# Direction balance and replicate concordance (1.3.0)
# ---------------------------------------------------------------------------

def direction_rows(d, tested, names):
    """Per track, among tested bins: how one-sided is the differential?"""
    rows = []
    if tested.size == 0:
        return rows
    dt = d[tested]
    lead = np.argmax(np.abs(dt), axis=1)
    for i, name in enumerate(names):
        v = dt[:, i]
        nz = v[v != 0]
        vl = v[lead == i]
        vl = vl[vl != 0]

        def _f(x):
            return float((x > 0).mean()) if x.size else float("nan")

        def _b(x):
            a = float(np.abs(x).sum())
            return float(x.sum() / a) if a > 0 else float("nan")
        rows.append(dict(track=name, n_bins=int(nz.size), frac_a_higher=_f(nz),
                         signed_over_abs=_b(nz), n_lead=int(vl.size),
                         frac_a_higher_lead=_f(vl), signed_over_abs_lead=_b(vl)))
    return rows


def _top_set(v, frac=0.01):
    pos = np.where(v > 0)[0]
    if pos.size == 0:
        return np.zeros(v.shape, dtype=bool)
    k = max(1, int(round(pos.size * frac)))
    thr = np.partition(v[pos], pos.size - k)[pos.size - k]
    return v >= thr


def pair_concordance(sa, sb, names):
    """Per-track concordance of two score matrices (bins x tracks)."""
    from scipy.stats import spearmanr
    rows = []
    for i, name in enumerate(names):
        a = sa[:, i].astype(np.float64)
        b = sb[:, i].astype(np.float64)
        any_ = (a > 0) | (b > 0)
        both = (a > 0) & (b > 0)

        def _sp(m):
            if int(m.sum()) < 3 or np.ptp(a[m]) == 0 or np.ptp(b[m]) == 0:
                return float("nan")
            return float(spearmanr(a[m], b[m])[0])
        pe = float("nan")
        if int(any_.sum()) >= 3 and np.std(a[any_]) > 0 and np.std(b[any_]) > 0:
            pe = float(np.corrcoef(a[any_], b[any_])[0, 1])
        ta, tb = _top_set(a), _top_set(b)
        un = int((ta | tb).sum())
        rows.append(dict(track=name, n_any=int(any_.sum()), n_both=int(both.sum()),
                         spearman_any=_sp(any_), pearson_any=pe,
                         spearman_both=_sp(both),
                         top1_overlap=(float((ta & tb).sum()) / un) if un else float("nan")))
    return rows


# ---------------------------------------------------------------------------
# Lead-track summaries
# ---------------------------------------------------------------------------

def lead_counts_bins(d, idx, n_tracks):
    if idx.size == 0:
        return np.zeros(n_tracks, dtype=int)
    lead = np.argmax(np.abs(d[idx]), axis=1)
    return np.bincount(lead, minlength=n_tracks)


def median_lead_share(d, idx):
    """Median over bins of |d_lead| / l1: 1.0 = a single track carries the
    whole differential (transform-invariant one-track bins)."""
    if idx.size == 0:
        return float("nan")
    a = np.abs(d[idx])
    l1 = a.sum(axis=1)
    ok = l1 > 0
    return float(np.median(a[ok].max(axis=1) / l1[ok])) if ok.any() else float("nan")


def regions_from_bins(idx, chrom_of, start_of, end_of, gap):
    """Merge sorted bin indices into regions (same chromosome, start - previous
    end <= gap). Returns a list of index arrays."""
    if idx.size == 0:
        return []
    idx = np.sort(idx)
    regs, cur = [], [idx[0]]
    for a, b in zip(idx[:-1], idx[1:]):
        if chrom_of[b] == chrom_of[a] and start_of[b] - end_of[a] <= gap:
            cur.append(b)
        else:
            regs.append(np.array(cur))
            cur = [b]
    regs.append(np.array(cur))
    return regs


def lead_counts_regions(d, regs, n_tracks):
    c = np.zeros(n_tracks, dtype=int)
    for r in regs:
        c[int(np.argmax(np.abs(d[r]).sum(axis=0)))] += 1
    return c


def region_check(d, l1, tested, order, top_sets, regions, chroms, chrom_of,
                 start_of, end_of, names):
    """Per known region: tested bins, bins in each top set, best rank
    percentile (0 = strongest tested bin) and the lead track."""
    rank = np.full(l1.size, -1, dtype=np.int64)
    rank[order] = np.arange(order.size)
    tested_mask = np.zeros(l1.size, dtype=bool)
    tested_mask[tested] = True
    out = []
    for name, chrom, a, b in regions:
        if chrom not in chroms:
            continue
        ci = chroms.index(chrom)
        sel = np.where((chrom_of == ci) & (end_of > a) & (start_of < b))[0]
        st = sel[tested_mask[sel]]
        r = dict(region=name, tested=int(st.size))
        for set_name, idx in top_sets:
            r["in_" + set_name] = int(np.isin(st, idx).sum())
        if st.size and order.size:
            r["best_rank_pct"] = 100.0 * rank[st].min() / order.size
            r["lead"] = names[int(np.argmax(np.abs(d[st]).sum(axis=0)))]
        else:
            r["best_rank_pct"] = float("nan")
            r["lead"] = ""
        out.append(r)
    return out


# ---------------------------------------------------------------------------
# 1.6.0: replicate label-swap null
# ---------------------------------------------------------------------------

def bh_adjust(p):
    """Benjamini-Hochberg adjusted p-values (input order)."""
    n = p.size
    if n == 0:
        return p.copy()
    order = np.argsort(p, kind="stable")
    adj = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n, dtype=np.float64)
    out[order] = np.minimum(adj, 1.0)
    return out


def swap_null_test(A1, A2, B1, B2, cols, n_strata):
    """Stratified replicate label-swap null for l1 over the tracks `cols`.
    Returns dict: tested (bin indices), p, q (BH), d (bins x len(cols)),
    obs / swap1 / swap2 l1 of the tested bins."""
    A1, A2, B1, B2 = [m[:, cols].astype(np.float64) for m in (A1, A2, B1, B2)]
    d = (A1 + A2) / 2.0 - (B1 + B2) / 2.0
    obs = np.abs(d).sum(axis=1)
    n1 = np.abs((A1 + B1) / 2.0 - (A2 + B2) / 2.0).sum(axis=1)
    n2 = np.abs((A1 + B2) / 2.0 - (A2 + B1) / 2.0).sum(axis=1)
    cov = (A1 + A2 + B1 + B2).sum(axis=1) / 4.0
    tested = np.where(cov > 0)[0]
    p = np.ones(tested.size, dtype=np.float64)
    if tested.size:
        c = cov[tested]
        k = max(1, int(n_strata))
        edges = np.unique(np.quantile(c, np.linspace(0, 1, k + 1)[1:-1])) if k > 1 else np.array([])
        stratum = np.searchsorted(edges, c, side="right")
        for sidx in np.unique(stratum):
            m = stratum == sidx
            idx = tested[m]
            null = np.sort(np.concatenate([n1[idx], n2[idx]]))
            ge = null.size - np.searchsorted(null, obs[idx] - 1e-12, side="left")
            p[m] = (1.0 + ge) / (1.0 + null.size)
    return dict(tested=tested, p=p, q=bh_adjust(p), d=d, obs=obs[tested],
                swap1=n1[tested], swap2=n2[tested])


def swap_null_rows(res, fdr, names_cols, regions, chroms, chrom_of, start_of, end_of):
    """Summary rows (dicts with a 'kind' key) for one swap-null result."""
    tested, p, q, d = res["tested"], res["p"], res["q"], res["d"]
    sig = q <= fdr
    rows = [dict(kind="all", name="all", tested=int(tested.size), calls=int(sig.sum()),
                 frac_p05=float((p < 0.05).mean()) if tested.size else float("nan"),
                 min_q=float(q.min()) if tested.size else float("nan"),
                 swap1_q99=float(np.quantile(res["swap1"], 0.99)) if tested.size else float("nan"),
                 swap2_q99=float(np.quantile(res["swap2"], 0.99)) if tested.size else float("nan"),
                 obs_q99=float(np.quantile(res["obs"], 0.99)) if tested.size else float("nan"))]
    lead = np.argmax(np.abs(d[tested[sig]]), axis=1) if sig.any() else np.array([], dtype=int)
    for j, nm in enumerate(names_cols):
        rows.append(dict(kind="lead", name=nm, calls=int((lead == j).sum())))
    rate, rate05 = {}, {}
    nom = p < 0.05
    for ci, chrom in enumerate(chroms):
        m = chrom_of[tested] == ci
        rate[ci] = (float(sig[m].mean()) if m.any() else float("nan"))
        rate05[ci] = (float(nom[m].mean()) if m.any() else float("nan"))
        rows.append(dict(kind="chrom", name=chrom, tested=int(m.sum()), calls=int(sig[m].sum()),
                         rate=rate[ci], n_p05=int(nom[m].sum()), rate_p05=rate05[ci]))
    for name, chrom, a, b in regions:
        if chrom not in chroms:
            continue
        ci = chroms.index(chrom)
        m = (chrom_of[tested] == ci) & (end_of[tested] > a) & (start_of[tested] < b)
        nt, ns = int(m.sum()), int(sig[m].sum())
        share = (ns / nt) if nt else float("nan")
        enr = (share / rate[ci]) if (nt and rate[ci] and rate[ci] > 0) else float("nan")
        n5 = int(nom[m].sum())
        share5 = (n5 / nt) if nt else float("nan")
        enr5 = (share5 / rate05[ci]) if (nt and rate05[ci] and rate05[ci] > 0) else float("nan")
        rows.append(dict(kind="region", name=name, tested=nt, calls=ns, rate=share,
                         enrichment=enr, n_p05=n5, rate_p05=share5, enrichment_p05=enr5))
    return rows


def write_swap_calls(path, res, fdr, names_cols, chroms, chrom_of, start_of, end_of):
    """(1.6.1) BED-like table of the bins called by the swap null (q <= fdr),
    in genome order. Columns: chrom, start, end, l1, p, q, lead track, sign of
    the lead track's differential (+ = higher in cond-a)."""
    tested, p, q, d = res["tested"], res["p"], res["q"], res["d"]
    sig = np.where(q <= fdr)[0]
    with open(path, "w") as fh:
        fh.write("#chrom\tstart\tend\tl1\tp\tq\tlead_track\tlead_sign\n")
        for k in sig:
            b = tested[k]
            j = int(np.argmax(np.abs(d[b])))
            fh.write("%s\t%d\t%d\t%.6g\t%.6g\t%.6g\t%s\t%s\n"
                     % (chroms[chrom_of[b]], start_of[b], end_of[b], res["obs"][k],
                        p[k], q[k], names_cols[j], "+" if d[b, j] > 0 else "-"))


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def build_parser():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", required=True, help="BEARING sample sheet (TSV)")
    ap.add_argument("--base-dir", default=None,
                    help="directory the sheet's relative BigWig paths resolve "
                         "against: the config's data_dir, as in the Snakefile "
                         "(default: current directory)")
    ap.add_argument("--cond-a", required=True)
    ap.add_argument("--cond-b", required=True)
    ap.add_argument("--chroms", default="chr6", help="comma-separated")
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--categories", default=None, help="panel YAML (track names, "
                    "negative-strand tracks)")
    ap.add_argument("--rna-cols", default=None,
                    help="1-based PLUS,MINUS RNA columns if names do not show them")
    ap.add_argument("--blacklist", default=None, help="merged blacklist BED")
    ap.add_argument("--min-signal", type=float, default=0.1)
    ap.add_argument("--prior-strength", type=float, default=1.0)
    ap.add_argument("--floor", type=float, default=0.5,
                    help="testing floor on l1 (pvalue_min_signal)")
    ap.add_argument("--top-fracs", default="0.01,0.001")
    ap.add_argument("--gap", type=int, default=1000)
    ap.add_argument("--variants", default=",".join(VARIANTS))
    ap.add_argument("--check-regions", default=DEFAULT_REGIONS,
                    help="name=chr:start-end,... known regions to track across "
                         "variants (default: Tcrb DJ_RC, Vbeta cluster, Trbv1, Cd4)")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--no-swap-test", action="store_true",
                    help="skip the track-swap test (PREFIX.swap.tsv)")
    ap.add_argument("--swap-null", action="store_true",
                    help="(1.6.0) replicate label-swap null with strata for l1 and "
                         "l1 without cohesin, per variant (PREFIX.swapnull.tsv); "
                         "needs exactly two replicates per condition")
    ap.add_argument("--swap-strata", type=int, default=10)
    ap.add_argument("--swap-null-bed", action="store_true",
                    help="(1.6.1) with --swap-null: also write the called bins, "
                         "PREFIX.swapnull_calls.<variant>.<stat>.bed (chrom, start, "
                         "end, l1, p, q, lead track, sign of the lead track's "
                         "differential: + = higher in cond-a). Output only; no "
                         "number of the summary changes")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--tail-only", action="store_true",
                    help="(1.2.0) write only the raw-signal tail statistics "
                         "(PREFIX.tail_stats.tsv + summary); no scoring")
    return ap


def _write_tsv(path, rows):
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(("%.4f" % r[k]) if isinstance(r.get(k), float)
                               else str(r.get(k, "")) for k in cols) + "\n")


def main(argv=None):
    args = build_parser().parse_args(argv)
    base = args.base_dir or os.getcwd()
    sheet = read_sample_sheet(args.samples, base)
    for c in (args.cond_a, args.cond_b):
        if c not in sheet:
            sys.exit("ERROR: condition %s not in %s (have %s)"
                     % (c, args.samples, sorted(sheet)))
    chroms = [c for c in args.chroms.split(",") if c]
    sizes = read_chrom_sizes(args.chrom_sizes)
    missing = [c for c in chroms if c not in sizes]
    if missing:
        sys.exit("ERROR: chromosomes not in %s: %s" % (args.chrom_sizes, missing))
    n_tracks = len(sheet[args.cond_a][0][1])
    names, neg = read_track_names(args.categories, n_tracks)
    ip, im = find_rna_strands(names, args.rna_cols)
    blacklist = b2q.load_blacklist(args.blacklist) if args.blacklist else None
    variants = [v for v in args.variants.split(",") if v]
    bad = [v for v in variants if v not in VARIANTS]
    if bad or "production" not in variants:
        sys.exit("ERROR: --variants must include production and only %s" % (VARIANTS,))
    variants = ["production"] + [v for v in variants if v != "production"]
    fracs = [float(x) for x in args.top_fracs.split(",") if x]
    regions = parse_regions(args.check_regions)

    print("reading %s (%d reps) and %s (%d reps) on %s"
          % (args.cond_a, len(sheet[args.cond_a]), args.cond_b,
             len(sheet[args.cond_b]), ",".join(chroms)), file=sys.stderr)
    data = {}
    for cond in (args.cond_a, args.cond_b):
        for sample, paths in sheet[cond]:
            data[sample] = (cond, read_sample(paths, chroms, sizes, neg, blacklist))
    cof = track_cofactors(data)
    trows = tail_stats(data, names, args.cond_a, args.cond_b)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    _write_tsv(args.out + ".tail_stats.tsv", trows)
    if args.tail_only:
        txt = "\n".join(["rna_dominance_diagnostic.py %s  %s vs %s  chroms %s  "
                         "(--tail-only: raw-signal tails, no scoring)"
                         % (VERSION, args.cond_a, args.cond_b, ",".join(chroms)), ""]
                        + tail_text(trows)) + "\n"
        with open(args.out + ".summary.txt", "w") as fh:
            fh.write(txt)
        sys.stdout.write(txt)
        return [], [], []

    # bin coordinates (identical for every sample)
    any_sample = next(iter(data.values()))[1]
    chrom_of, start_of, end_of = [], [], []
    for ci, chrom in enumerate(chroms):
        bins = any_sample[chrom][0]
        chrom_of.append(np.full(len(bins), ci, dtype=np.int32))
        start_of.append(np.array([b[0] for b in bins], dtype=np.int64))
        end_of.append(np.array([b[1] for b in bins], dtype=np.int64))
    chrom_of = np.concatenate(chrom_of)
    start_of = np.concatenate(start_of)
    end_of = np.concatenate(end_of)

    rows, qrows, rrows, text = [], [], [], []
    drows, crows, srows, nrows = [], [], [], []
    if args.swap_null and not (len(sheet[args.cond_a]) == 2 and len(sheet[args.cond_b]) == 2):
        sys.exit("ERROR: --swap-null needs exactly two replicates per condition")
    xs_all = cross_sample_nzq(data) if "xs_nzq" in variants else None
    xs_match_all = (cross_sample_nzq(data, match_sparsity=True)
                    if any(v in ("xs_match", "xs_match_nzq", "xs_match_indep")
                           for v in variants) else None)
    cof_xs_match = (cofactors_from_mats(xs_match_all)
                    if "xs_match_indep" in variants else None)
    text.append("cofactors c_i (median nonzero raw value, pooled): "
                + "  ".join("%s %.4g" % (names[i], cof[i]) for i in range(len(names))))
    if cof_xs_match is not None:
        text.append("cofactors of xs_match_indep (median nonzero xs_match value, pooled): "
                    + "  ".join("%s %.4g" % (names[i], cof_xs_match[i])
                                for i in range(len(names))))
    text.append("")
    text.extend(tail_text(trows))
    text.append("")
    prod_top = {}
    for variant in variants:
        vn = variant_names(names, variant, ip, im)
        nt = len(vn)
        vcof = cof_xs_match if variant == "xs_match_indep" else cof
        sc = {args.cond_a: [], args.cond_b: []}
        sc_names = {args.cond_a: [], args.cond_b: []}
        sc_mats = {args.cond_a: [], args.cond_b: []}
        for sample, (cond, sd) in data.items():
            kept = None if args.no_swap_test else {}
            s, Q = score_sample(sd, variant, ip, im, args.min_signal,
                                args.prior_strength, vcof,
                                (xs_all[sample] if variant == "xs_nzq"
                                 else xs_match_all[sample] if variant in XS_VARIANTS
                                 else None), keep=kept)
            sc[cond].append(s)
            sc_names[cond].append(sample)
            sc_mats[cond].append(kept)
            qrows.append(dict(variant=variant, sample=sample, condition=cond,
                              **{vn[i]: float(Q[i]) for i in range(nt)}))
        d = np.mean(sc[args.cond_a], axis=0) - np.mean(sc[args.cond_b], axis=0)
        l1 = np.abs(d).sum(axis=1)
        tested = np.where(l1 >= args.floor)[0]
        order = tested[np.argsort(-l1[tested], kind="stable")]
        sets = [("tested", tested)]
        top_sets = []
        for f in fracs:
            k = max(1, int(round(f * tested.size))) if tested.size else 0
            top = np.sort(order[:k])
            sets.append(("top%g" % f, top))
            top_sets.append(("top%g" % f, top))
            if variant == "production":
                prod_top[f] = top
            else:
                sets.append(("prod_top%g" % f, prod_top[f]))
        text.append("== %s  (%d tracks: %s)  tested bins (l1 >= %g): %d"
                    % (variant, nt, ", ".join(vn), args.floor, tested.size))
        for set_name, idx in sets:
            for unit in ("bins", "regions"):
                if unit == "bins":
                    c = lead_counts_bins(d, idx, nt)
                else:
                    c = lead_counts_regions(d, regions_from_bins(
                        idx, chrom_of, start_of, end_of, args.gap), nt)
                tot = int(c.sum())
                rna = [i for i, n in enumerate(vn) if "rna" in n.lower()]
                rna_share = (c[rna].sum() / tot) if tot else float("nan")
                r = dict(variant=variant, set=set_name, unit=unit, n=tot,
                         rna_share=rna_share)
                if unit == "bins":
                    r["median_lead_share"] = median_lead_share(d, idx)
                for i in range(nt):
                    r["n_" + vn[i]] = int(c[i])
                rows.append(r)
                extra = ("  lead share %.2f" % r["median_lead_share"]) if unit == "bins" else ""
                text.append("  %-14s %-7s n=%-7d RNA %5.1f%%%s  | %s"
                            % (set_name, unit, tot, 100 * rna_share if tot else float("nan"),
                               extra,
                               "  ".join("%s %d" % (vn[i], c[i]) for i in range(nt))))
        for r in region_check(d, l1, tested, order, top_sets, regions, chroms,
                              chrom_of, start_of, end_of, vn):
            r = dict(variant=variant, **r)
            rrows.append(r)
            text.append("  region %-14s tested %-5d %s best rank %.2f%%  lead %s"
                        % (r["region"], r["tested"],
                           "  ".join("%s %d" % (k, v) for k, v in r.items() if k.startswith("in_")),
                           r["best_rank_pct"], r["lead"]))
        # 1.3.0: direction balance of the differential, per track
        dr = direction_rows(d, tested, vn)
        for r in dr:
            drows.append(dict(variant=variant, **r))
        text.append("  share of tested bins higher in %s, per track (all bins with a "
                    "differential | bins the track leads):" % args.cond_a)
        text.append("    " + "  ".join("%s %.2f|%.2f" % (r["track"], r["frac_a_higher"],
                                                         r["frac_a_higher_lead"])
                                       for r in dr))
        # 1.3.0: replicate concordance of the scores, per track
        pairs = []
        for cond in (args.cond_a, args.cond_b):
            for x in range(len(sc[cond])):
                for y in range(x + 1, len(sc[cond])):
                    pairs.append(("replicate", cond, sc_names[cond][x], sc_names[cond][y],
                                  sc[cond][x], sc[cond][y]))
        if sc[args.cond_a] and sc[args.cond_b]:
            pairs.append(("between", "%s_vs_%s" % (args.cond_a, args.cond_b),
                          sc_names[args.cond_a][0], sc_names[args.cond_b][0],
                          sc[args.cond_a][0], sc[args.cond_b][0]))
        for kind, cond, na, nb, xa, xb in pairs:
            pc = pair_concordance(xa, xb, vn)
            for r in pc:
                crows.append(dict(variant=variant, pair_type=kind, condition=cond,
                                  sample_a=na, sample_b=nb, **r))
            text.append("  %-9s %-12s Spearman any / both, top-1%% overlap:  %s"
                        % (kind, cond, "  ".join(
                            "%s %.2f/%.2f,%.2f" % (r["track"], r["spearman_any"],
                                                   r["spearman_both"], r["top1_overlap"])
                            for r in pc)))
        # 1.6.0: replicate label-swap null
        if args.swap_null:
            coh = [i for i, n in enumerate(vn) if "cohesin" in n.lower()]
            stats = [("l1", list(range(nt)))]
            if coh and nt - len(coh) >= 1:
                stats.append(("l1_nocoh", [i for i in range(nt) if i not in coh]))
            for sname, cols in stats:
                res = swap_null_test(sc[args.cond_a][0], sc[args.cond_a][1],
                                     sc[args.cond_b][0], sc[args.cond_b][1], cols,
                                     args.swap_strata)
                nr = swap_null_rows(res, args.fdr, [vn[i] for i in cols], regions, chroms,
                                    chrom_of, start_of, end_of)
                for r in nr:
                    nrows.append(dict(variant=variant, stat=sname, **r))
                if args.swap_null_bed:
                    write_swap_calls("%s.swapnull_calls.%s.%s.bed" % (args.out, variant, sname),
                                     res, args.fdr, [vn[i] for i in cols], chroms,
                                     chrom_of, start_of, end_of)
                a0 = nr[0]
                text.append("  swap null %-8s tested %d  BH calls (FDR %g) %d  frac p<0.05 %.3f  "
                            "q99 of l1: observed %.3g  swap1 %.3g  swap2 %.3g"
                            % (sname, a0["tested"], args.fdr, a0["calls"], a0["frac_p05"],
                               a0["obs_q99"], a0["swap1_q99"], a0["swap2_q99"]))
                text.append("    lead of the calls: " + "  ".join(
                    "%s %d" % (r["name"], r["calls"]) for r in nr if r["kind"] == "lead"))
                text.append("    per chromosome: " + "  ".join(
                    "%s %d of %d (%.2f%%; p<0.05 %.2f%%)"
                    % (r["name"], r["calls"], r["tested"], 100 * r["rate"], 100 * r["rate_p05"])
                    for r in nr if r["kind"] == "chrom"))
                for r in nr:
                    if r["kind"] == "region":
                        text.append("    region %-14s tested %-6d calls %-5d (%.2f%%)  enrichment %.1f"
                                    "   p<0.05 %-5d (%.2f%%)  enrichment %.1f"
                                    % (r["name"], r["tested"], r["calls"],
                                       100 * r["rate"] if r["tested"] else float("nan"),
                                       r["enrichment"], r["n_p05"],
                                       100 * r["rate_p05"] if r["tested"] else float("nan"),
                                       r["enrichment_p05"]))
        # 1.4.0: track-swap test (replicate 1 with one track from replicate 2)
        if not args.no_swap_test:
            for cond in (args.cond_a, args.cond_b):
                if len(sc[cond]) < 2:
                    continue
                sw = swap_rows(sc_mats[cond][0], sc_mats[cond][1], sc[cond][0], vn,
                               args.min_signal, args.prior_strength,
                               vcof if variant in INDEP_VARIANTS else None)
                for r in sw:
                    srows.append(dict(variant=variant, condition=cond,
                                      base=sc_names[cond][0], donor=sc_names[cond][1], **r))
                text.append("  track swap %s (%s with one track from %s): top-1%% overlap with "
                            "the unchanged scores; rows = swapped track, columns = scored track"
                            % (cond, sc_names[cond][0], sc_names[cond][1]))
                text.append("    %-12s %s" % ("", "  ".join("%8s" % n[:8] for n in vn)))
                for sn in vn:
                    text.append("    %-12s %s" % (sn[:12], "  ".join(
                        "%8.2f" % r["top1_overlap"] for r in sw if r["swapped_track"] == sn)))
        text.append("")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    _write_tsv(args.out + ".swap.tsv", srows)
    if args.swap_null:
        _write_tsv(args.out + ".swapnull.tsv", nrows)
    _write_tsv(args.out + ".direction.tsv", drows)
    _write_tsv(args.out + ".replicates.tsv", crows)
    _write_tsv(args.out + ".lead_tracks.tsv", rows)
    _write_tsv(args.out + ".background_q.tsv", qrows)
    _write_tsv(args.out + ".regions.tsv", rrows)
    _write_tsv(args.out + ".cofactors.tsv",
               [dict(track=names[i], cofactor=float(cof[i])) for i in range(len(names))])
    head = ["rna_dominance_diagnostic.py %s  %s vs %s  chroms %s  min_signal %g  "
            "prior %g  floor %g  gap %d  (scoring only; no p-values; Q from these "
            "chromosomes)" % (VERSION, args.cond_a, args.cond_b, ",".join(chroms),
                              args.min_signal, args.prior_strength, args.floor, args.gap),
            "lead track = largest |per-track differential| (bins) or largest summed "
            "|differential| over the region (regions); prod_top<f> = the production "
            "top-f bins scored under this variant; lead share = median |d_lead|/l1 "
            "(1 = one track carries the whole differential)", ""]
    txt = "\n".join(head + text) + "\n"
    with open(args.out + ".summary.txt", "w") as fh:
        fh.write(txt)
    sys.stdout.write(txt)
    return rows, qrows, rrows


if __name__ == "__main__":
    main()
