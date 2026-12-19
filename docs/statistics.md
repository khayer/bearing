# BEARING Statistics: Significance, Null Model, and Differential Testing

This document explains the statistical layer of BEARING: what the per-bin
p-value means, how the permutation null is built, what the differential
("diff") score is, and what the differential p-value tests. It is the companion
to [`scoring_method.md`](scoring_method.md), which covers how the per-bin score
itself is computed. Read that one first if you want the score mechanics; read
this one for what the numbers let you *conclude*.

---

## TL;DR -- The Intuition in Plain Language

At every 200 bp window of the genome, BEARING looks at the *mix* of the six
signals (ATAC, RNAseq+, RNAseq-, CTCF, cohesin/Rad21, H3K27ac) -- how much of
the activity here is openness, transcription, CTCF, and so on. Most windows
have an unremarkable, near-average mix. The **BEARING score** flags windows
whose mix stands out from the genome-wide average: places where the assays
pile up together in an unusual way.

But a window could look unusual just by luck. So we play a shuffling game: we
slide each track around its chromosome by a large random offset, which keeps
each signal looking like itself (same peakiness, same coverage) but scrambles
where the different tracks line up relative to each other. We re-score many of
these shuffled genomes. If a real window scores higher than almost any shuffled
window ever does, that is our evidence that the marks are genuinely
co-localized there, not lined up by accident. That evidence is the **p-value**.

The **diff** is the same idea applied to two conditions: at each window, which
marks went up or down going from, say, DN to DP. The **diff p-value** asks
whether that change is bigger than the shuffling noise -- a real, directional
rearrangement of chromatin rather than a coincidence.

One-line analogy: the score finds the genome's unusually busy intersections;
the shuffle test confirms the traffic is really coordinated rather than cars
happening to pass at once; the diff shows which intersections got busier or
quieter between two conditions.

---

## What the BEARING score is (and is not)

For each bin, the six per-track signals are normalized into a **composition**
P (the fraction of this bin's total activity contributed by each assay). The
genome-wide average composition is the **background** Q. The score sums the
per-track epilogos S1 / KL contributions `P_i * log2(P_i / Q_i)` (negatives
clamped to zero). A bin scores high when one or more assays are enriched
*relative to what is typical for that assay in this sample*.

- **It is:** a per-bin, per-assay measure of compositional distinctiveness --
  how unusual this bin's mix of chromatin marks is compared to the rest of the
  sample. It is reference-model-free: Q is the sample's own genome-wide
  average, not an external annotated reference or a trained model.
- **It is not:** an absolute signal level (a bin can have high raw signal but a
  typical composition and score low), a peak call, or a between-condition
  comparison (that is the diff). On its own it carries no significance -- a
  high score could in principle arise by chance, which is what the p-value is
  for.

---

## The statistical question

Two questions, one per analysis mode:

- **Single-sample:** *Where in the genome is a sample's combination of
  chromatin marks more spatially co-localized than chance would produce?*
- **Differential:** *Where does that structure change between two conditions,
  and in which direction?*

---

## The null hypothesis and the permutation null

The null hypothesis is **spatial independence of the assays**: the tracks have
no real positional relationship to one another, so any apparent co-localization
is coincidental.

We realize this null by **circular-shift permutation**. For each input BigWig,
apply a large independent random circular shift along the chromosome, then
re-score. Shifting preserves each track's own statistical character -- its
peakiness, coverage, and autocorrelation are unchanged -- but destroys the
*alignment between tracks*: CTCF peaks no longer sit where they did relative to
ATAC, and so on. The shifted genome is therefore a world in which each assay
still looks normal but their co-occurrence is random. This is exactly the null
we want: it isolates cross-track co-localization as the only thing being
tested.

Each permutation round (`n_perms` in the config) produces a full shuffled,
re-scored genome. Pooling all shuffled bins gives the **null score
distribution**.

Why permutation rather than a parametric model: a 2-component Gamma mixture was
evaluated and **fails on the flat score distributions** seen in broadly active
cell types (e.g. DN thymocytes, S3T3 fibroblasts), where there is no clean
low-score background peak to fit. The empirical permutation null makes no
assumption about the distribution's shape and is valid for any assay
combination, any cell type, and any score distribution.

---

## What the p-value means

The empirical one-sided p-value for a bin is the fraction of null bins scoring
at least as high as the observed bin:

    p = P(null score >= observed score)

Small p means a score this high essentially does not occur when the assays are
spatially decoupled -- so the real bin reflects genuine co-localized chromatin
structure, not coincidence. P-values are corrected across all bins with
Benjamini-Hochberg FDR (default q = 0.05).

Two practical notes:

- The minimum achievable p-value is `1 / (n_null_bins + 1)`, so more
  permutations buy finer resolution at the significant tail.
- The output is a BigWig of `-log10(p)` per bin plus a per-bin statistics TSV,
  so significance can be browsed as a genome track.

---

## What the diff is

The single-sample score says where one sample's composition is distinctive.
The **diff** compares two conditions, computed per bin per assay on the
replicate-averaged scores:

    diff_i = (mean KL in condition A) - (mean KL in condition B)

It is **signed**: positive means assay *i* is more enriched in A at this bin,
negative means more enriched in B. So `diff_DN_vs_DP` shows which marks shifted,
in which direction, between the two stages.

- **It is:** a signed, per-assay change in compositional enrichment between two
  conditions.
- **It is not:** a fold-change in raw signal. And on its own it is only a
  magnitude -- you do not yet know whether a given difference exceeds the noise
  between replicates and shuffles.

---

## What the diff p-value means

Same logic as the single-sample p-value, applied to one test statistic per bin
that is computed from the per-assay differences (next section):

    p = P(null statistic >= observed statistic)

The null here is the differential of the *shifted* data: diff qcats built from
the circularly-shifted tracks, pooled across permutations. A significant diff
p-value means the change between the two conditions at this bin is larger than
what spatially-decoupled assays produce -- a real, directional rearrangement of
chromatin rather than coincidental assay overlap.

The differential output BigWig is **signed**: positive `-log10(p)` where A > B,
negative where B > A, so significance and direction are visible in one track.
The sign is that of the summed per-assay differential, whichever statistic is
tested. FDR-corrected at q = 0.05 over the tested bins.

---

## The differential test statistic: `sum` and `l1`

The per-bin statistic is set with `bearing_pvalue.py --diff-stat` (workflow
config key `diff_stat`):

    sum:  T(b) = | sum_i diff_i(b) |        (command-line and Snakefile default)
    l1:   T(b) =   sum_i | diff_i(b) |

Under `sum`, a bin in which one assay rises and another falls by the same
amount has T = 0 and cannot be called. Under `l1` it can. The analyses in the
manuscript use `l1`. The same statistic is applied to the observed bins, to the
testing floor and to every permutation round, so observed and null values are
on one scale.

## The testing floor

Bins whose statistic is below a floor are not tested: they get no p-value and
do not enter the Benjamini-Hochberg correction. The floor is
`bearing_pvalue.py --min-signal` (workflow config key `pvalue_min_signal`). If
unset it is 0.5 for KL scores and 0.05 for the bounded JSD scale; the workflow
config sets 0.5 explicitly. Two consequences:

- The number of tested bins, and therefore the adjusted p-values, depend on the
  floor. Report it with any result.
- This floor is a threshold on the differential score. It is not the raw-signal
  mask of the scoring step (`bigwig_to_qcat.py --min-signal`, config key
  `min_signal`), which shares the flag name.

## The replicate label-swap null (independent scoring mode only)

With `score_mode: independent` the permutation null is not used. Differentials
are tested with `bearing_swap_pvalue.py`, for a comparison A vs B with exactly
two replicates per condition:

    observed   d = (A1 + A2) / 2 - (B1 + B2) / 2          per assay
    statistic  T = sum_i | d_i |                           (l1)
    null       (A1 + B1) / 2 - (A2 + B2) / 2   and   (A1 + B2) / 2 - (A2 + B1) / 2

In the two relabelings the A-vs-B effect cancels and only replicate
disagreement remains. A bin is compared with the null values of bins of similar
signal (10 quantile strata of the mean summed score of the four samples). Every
bin in which at least one sample scores is tested; there is no floor. P-values
are corrected with Benjamini-Hochberg over the tested bins.

What this null is and is not:

- It is the balanced relabeling of Efron et al. (2001). Southworth, Kim and
  Owen (2009) showed that balanced permutations are not a valid permutation
  test in general and can be too permissive when the pooled null contains true
  differences or correlated features. Neighbouring 200 bp bins are correlated,
  so calibration here rests on simulation (`complementarity_indep_swap.py`),
  not on theory.
- It measures replicate noise. It therefore calls every reproducible difference
  between two conditions, whatever its cause, including differences of assay
  platform or laboratory between the conditions.
- With two relabelings the smallest attainable p-value is
  `1 / (2 x bins in the stratum + 1)`, so the strongest bins are tied and cannot
  be ranked by p-value.

See [`INDEPENDENT_SCORING.md`](INDEPENDENT_SCORING.md).

---

## Summary table

| Quantity            | Question                                                      | Null hypothesis                                            | Output                                  |
|---------------------|---------------------------------------------------------------|------------------------------------------------------------|-----------------------------------------|
| BEARING score       | How distinctive is this bin's chromatin composition?          | (descriptive; no test on its own)                          | per-bin score, qcat track               |
| Single-sample p     | Is the score higher than chance co-localization would give?   | The assays are spatially independent (alignment is random) | `-log10(p)` BigWig, stats TSV, FDR 0.05 |
| Diff                | How does the composition change between two conditions?        | (descriptive; signed magnitude)                            | signed per-assay diff qcat              |
| Diff p              | Is the change larger than shuffling noise, and which way?      | The between-condition difference is no larger than under spatial independence | signed `-log10(p)` BigWig, FDR 0.05     |
| Diff p, swap null (independent mode) | Is the change larger than the disagreement between replicates? | The between-condition difference is no larger than the difference between relabeled replicate pairs | `stats.tsv`, `-log10(p)` BigWig, FDR 0.05 |

---

## A note on wording for write-ups

What the permutation null literally tests is **spatial co-localization /
alignment of the tracks** -- shifting destroys cross-track positional
relationships. It does not test mechanistic or causal coordination. The
defensible phrasing is "non-random spatial co-occurrence of the assays." The
biological motivation (recombination centers, enhancer-promoter modules) can
be stated separately as *why* such co-occurrence is interesting, without
claiming the test itself proves mechanism.

---

## See also

- [`scoring_method.md`](scoring_method.md) -- how the per-bin score is computed
  (KL mechanics, normalization, alternatives).
- `bearing_pvalue.py` -- p-value computation (empirical permutation, with
  Gamma fallbacks documented but not recommended).
- `generate_perm_nulls.py` -- builds the circular-shift permutation nulls
  (observed and differential).
- `bearing_swap_pvalue.py` -- replicate label-swap p-values for the independent
  scoring mode.

References for the swap null: Efron B, Tibshirani R, Storey JD, Tusher V (2001)
J Am Stat Assoc 96:1151-1160, doi:10.1198/016214501753382129. Southworth LK,
Kim SK, Owen AB (2009) J Comput Biol 16:625-638, doi:10.1089/cmb.2008.0144.
