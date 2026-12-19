<!--
File    : docs/INDEPENDENT_SCORING.md
Version : 1.1.0
Date    : 2026-12-18 (1.1.0: matching rule and worked example added; 1.0.0: 2026-12-09)
Authors : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude (Anthropic, Fable 5.2), co-created
-->
# Independent-track scoring (optional; the default is unchanged)

`score_mode: independent` in the workflow config switches BEARING from the composition score to a score in
which every track is measured against its own background. Leave the key out (or `score_mode: composition`) and
every command and every provenance digest is exactly as before.

## What changes
| step | composition (default) | independent |
|---|---|---|
| signal | as given (or `normalize`) | per track, matched across ALL samples of the sheet: every sample keeps the same number of bins of a track (its highest ones), then the kept values are mapped onto one shared distribution (`build_cohort_quantile_reference.py --match-sparsity`, `--normalize-method cohort-match`) |
| P of a track in a bin | share of the six signals in the bin | `x / (x + c)`, `c` = median of the track's shared distribution |
| background Q | genome-wide mean composition of the sample | genome-wide mean of the track's own P in the sample |
| score | `max(P log2(P/Q), 0)` with composition prior and low-signal mask | `max(P log2(P/Q), 0)`; no prior, no mask |
| differential p-values | circular-shift permutations, floor on l1 | replicate label-swap null with strata, no floor (`bearing_swap_pvalue.py`); exactly two replicates per condition; autosomes |
The formula and the procedure are the same for every track. A track's score depends on that track only.

## Run
    cd workflow
    snakemake -s Snakefile --configfile <base config> --rerun-triggers mtime --profile profiles/slurm \
      --keep-going <outdir>/pvalue.done <outdir>/region_qc.done \
      --config score_mode=independent outdir=<new outdir>
No permutation jobs are scheduled. `cohort_match_reference.match_stats.tsv` in the run folder lists, per sample
and track, the bins kept, the threshold and the level `c`.

## What it is and is not
- Checked: the scores equal the `xs_match_indep` variant of `dev/rna_dominance_diagnostic.py` (correlation
  > 0.9999 per track, same zero pattern) and the swap-null p-values equal its `swap_null_test` bin for bin
  (`tests/test_indep_scoring.py`); the default mode's commands are unchanged (1,228 of 1,228 in a dry run).
- Different from the 2026-12-09 analyses: there the signal was matched across the four samples of one contrast;
  here across all samples of the sheet, so one score per sample serves every contrast. Numbers will differ.
- The independent score responds to magnitude as well as to balance: it is not a pure composition test.
- With two relabelings the smallest p-value is 1 / (2 x bins in the stratum + 1).
- Not adapted: the permutation rules, the calibration rule, adaptive binning, and everything downstream of
  `pvalue.done` (regional enrichment, tables, figures) - those run on the new `stats.tsv` files but were written
  for the composition score and a floor of 0.5, and have not been checked in this mode. The Q-comparability
  heat map of the compare step assumes Q is a composition and is not meaningful here.

## The matching rule, and what it depends on
For each track, `k` is the smallest number of non-zero bins of that track in any sample of the sheet. Every
sample keeps its `k` highest bins of the track (ties at the threshold are kept) and the kept values are mapped
onto one shared distribution. Three consequences:
- The sample that sets `k` keeps all of its non-zero bins, noise included. Every other sample is cut at a
  threshold above its noise. "Has signal" therefore does not mean the same signal level in every sample.
- One sparse library sets the matching for the whole cohort. Check `cohort_match_reference.match_stats.tsv`
  before reading any result: if the sample that sets `k` for a track is unusually sparse, every contrast is
  affected.
- Worked example (ten samples of the manuscript panel, mm10, 200 bp, run of 2026-12-13): `k` was set by a DN
  library for RNA (1.98 and 1.91 million bins on the two strands), CTCF (5.2 million) and cohesin (2.7
  million), and by a 3T3 library for ATAC (8.3 million) and H3K27ac (5.8 million). The cohesin threshold was
  0.015 in the library that set `k` and 0.04 to 0.10 in the other samples. One DP cohesin library had 10.3
  million non-zero bins and kept 2.7 million. Rebuilding the reference from the four samples of each contrast
  changed the number of called bins by -23% to +1%, so in that dataset the calls did not depend on which
  library set `k`.

## Limits found on the same run
- The score saturates. With `c` at the median of the shared distribution, a track reaches 85% of its maximum
  score at 10 x `c` and 98% at 100 x `c`. The score registers that a peak is present more than how high it is.
- Calibration was checked in one contrast only: two genotypes of the same cell stage, where 5.4% of tested bins
  had p < 0.05. Between cell stages and cell types, 12% to 28% of tested bins had p < 0.05. Where tracks of the
  two conditions come from different assay platforms or laboratories, these calls cannot be separated from
  platform.
- The null is built from two relabelings and can be permissive with correlated features (see `statistics.md`).
