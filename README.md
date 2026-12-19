# BEARING

![BEARING logo](bearing_logo_v2.svg)

**B**in-level **E**pigenomic **A**ttribution **R**eference-model-free
**I**ntegrated **N**ormalized **G**enomic score.

BEARING converts continuous BigWig signal tracks into per-bin clamped-KL score
vectors, attributes each per-bin score to its component assays, compares those
vectors across conditions, and renders publication figures integrating Hi-C,
per-track decompositions, p-value overlays, and gene annotations. It requires
no pre-trained chromatin-state model. The default significance test is an
empirical permutation null, which needs no replicates. The optional independent
scoring mode (see "Scoring modes" below) uses a replicate label-swap null
instead and needs exactly two replicates per condition.

> **New here?** See [`QUICKSTART.md`](QUICKSTART.md) for a 5-minute, no-data
> path that installs, runs the tests, and scores a simulated chromosome end to
> end -- the same path exercised by CI.

## Install

```bash
# conda / Bioconda (recommended)
conda env create -f environment.yml
conda activate bearing          # installs the package + bearing-* commands

# HPC container -- pull the prebuilt image (built in CI, hosted on GHCR)
# requires apptainer OR singularity on PATH
bash workflow/get_container.sh          # writes ./bearing.sif
# or build it yourself:
apptainer build bearing.sif Apptainer.def
```

`pip install -e .` exposes console entry points: `bearing-score`,
`bearing-compare`, `bearing-pvalue`, `bearing-regional`, `bearing-perm`,
`bearing-shift`, `bearing-rebin`. Add the test tools with
`pip install -e ".[test]"` (the conda environment already includes `pytest`),
then run the suite with `pytest -q`.

## Run the pipeline

The end-to-end pipeline is a Snakemake workflow over five steps; edit
`workflow/config/config.yaml` and:

```bash
snakemake -s workflow/Snakefile --configfile workflow/config/config.yaml --cores 16
```

See `workflow/README.md` for the step-by-step breakdown and
`paper/reproduce_all.sh` for the explicit staged-SLURM equivalents.

### Two different `--min-signal` flags (do not conflate)

Two scripts expose a flag named `--min-signal`, with **different meanings and
different defaults**. They are intentionally not renamed (renaming would break
the CLI); know which is which:

- `bigwig_to_qcat.py --min-signal` is a per-sample **raw-signal** floor
  (default `0.01`; the workflow sets `min_signal: 0.1`). It gates scoring.
- `bearing_pvalue.py --min-signal` is a **|score|** floor on the differential
  (default `0.5` for KL scores, `0.05` for JSD). Bins below it are not tested.

In the workflow these are two separate config keys: `min_signal` (raw-signal,
scoring) and `pvalue_min_signal` (differential score floor, p-value stage). The
latter is set explicitly (`0.5` for the KL configs, `0.05` for the JSD config)
so the historical implicit default is recorded and stays reproducible if the
library default ever changes.

### Composition prior for weak bins

The score stage supports a composition prior via
`bigwig_to_qcat.py --prior-strength` / `config prior_strength`. The command-line
default is `0.0` (off, identical to the legacy scoring path).
`workflow/config/config.yaml` sets `prior_strength: 1`, and the analyses in the
manuscript were run with that value. When `prior_strength > 0`, each bin is
shrunk toward the background composition `Q` before scoring:

```text
P = (x + alpha * Q) / (sum(x) + alpha)
```

This smooths the hard cliff created by the raw-signal floor for barely-detectable
bins while preserving bins with real signal. `alpha` is in the units of the
summed signal of a bin, so with the prior on, the score is no longer exactly
invariant to a common rescaling of all tracks in bins whose summed signal is
comparable to `alpha`. The workflow checks this setting via `score_provenance`
and the permutation workflows pass it through to the null scoring so the
observed and null score scales stay aligned.

Example config:

```yaml
min_signal: 0.1
prior_strength: 1.0
```

Example command:

```bash
python bigwig_to_qcat.py \
  --bw sample1.bw sample2.bw \
  --sample-name sample \
  --categories categories/mm10_6track_panel.yaml \
  --chrom-sizes chrom.sizes --out sample.qcat.bgz \
  --min-signal 0 --prior-strength 1.0
```

A dedicated workflow helper is included for a focused prior sweep:

```bash
bash workflow/run_cluster_prior.sh --alpha 1 --n-perms 10
```

This generates a derived config under `workflow/config/` and reruns the default
p-value path with the composition prior on, keeping the observed and permutation
scores in lockstep.

### Differential test statistic (`diff_stat`)

`bearing_pvalue.py --diff` tests one number per bin, chosen with
`--diff-stat` / `config diff_stat`:

- `sum` (command-line and Snakefile default): the absolute value of the summed
  per-track differential. A bin in which one track rises and another falls by
  the same amount cancels to zero.
- `l1`: the sum of the absolute per-track differentials. It does not cancel.

The analyses in the manuscript were run with `diff_stat: l1`.
`workflow/config/config.yaml` does not set the key, so add `diff_stat: l1` to
your config (or pass `--config diff_stat=l1`) to reproduce them. The statistic
is applied to the observed bins, to the testing floor (`pvalue_min_signal`) and
to the permutation null alike. Details: [`docs/statistics.md`](docs/statistics.md).

### Scoring modes (`score_mode`)

- `composition` (default; also when the key is absent): each track is scored by
  its share of the signal in the bin. This is the method of the manuscript.
- `independent` (optional): each track is scored against its own genome-wide
  background after its signal distribution has been matched across samples, and
  differentials are tested with a replicate label-swap null. It needs exactly
  two replicates per condition and schedules no permutation jobs. It responds to
  signal magnitude as well as to balance, so it answers a different question
  from the composition score; read the limits in
  [`docs/INDEPENDENT_SCORING.md`](docs/INDEPENDENT_SCORING.md) before using it.

## Plotting entry points

- `bearing_hic_combined_plot.py` -- **two-condition** comparison figure
  (Hi-C + per-track differential + p-value overlay), e.g. DN vs DP. This is the
  high-level entry point for the main per-comparison figures.
- `compare_qcat.py` -- plots **all conditions** over a given set of regions, and
  produces the differential qcat, PCA, Spearman, and JSD diagnostics.
- `bearing_hic_plot.py` -- the lower-level **single-region** plotter that the
  combined figure builds on. Use it directly to render one region from explicit
  `--contact`/`--qcat`/`--diff-qcat` inputs; this is the script used in the
  reviewer walkthrough in `docs/working_examples.md`.

## Repository map

```
bigwig_to_qcat.py        BigWig -> qcat scoring (per-bin clamped KL)
compare_qcat.py          multi-sample QC + differential qcat (all conditions)
bearing_pvalue.py        empirical permutation p-values (--diff for differentials)
bearing_swap_pvalue.py   replicate label-swap p-values (score_mode: independent)
build_cohort_quantile_reference.py   cross-sample matching reference (independent mode)
regional_enrichment.py   pre-specified regional enrichment test
consolidate_regional_enrichment.py / render_regional_enrichment_heatmap.py
generate_perm_nulls.py   permutation-null orchestration
shift_bigwig.py          circular-shift null + replicate-shift control
rebin_qcat.py            multi-resolution rendering
bearing_calibration.py   within-condition replicate-differential FDR calibration
diffuse_architecture_top1pct.py   per-track diffuse-vs-focal quantification
bes_hic_correlation.py         within-locus BES-Hi-C co-localization

bearing_hic_combined_plot.py      two-condition figure (entry point)
bearing_hic_plot.py / *_pval_overlay.py / *_triangle.py / bearing_hic_kl_track_plot.py
bearing_kl_track_plot.py          focal-locus per-track tracks
batch_bearing_hic_plots.py / batch_pygenometracks.py

convert_categories.py    convert a JSON/YAML categories file to the standard categories YAML
fetch_geo_bigwigs.py     fetch processed bigWigs from a GEO series into a BEARING-ready
                         layout (writes a manifest + a resumable download script)

hic/                     Hi-C analysis (Figs 3, 4, S7)
  tad_extension_analysis.py, tcrb_contact_isolation.py, compartment_analysis.py,
  bes_hic_crosslocus.py, define_wide_loci.py, per_locus_summary.py, top_diff_sites.py
benchmark/               SYNTHETIC-DATA recovery benchmark (simulated, see its README)
workflow/                Snakemake pipeline + config
categories/              track-panel definitions (mm10_6track_panel.yaml is canonical)
annotations/             region BEDs (Tcrb, Igh, feature sets)
paper/                   figure -> code reproducibility map
docs/                    scoring method, statistics/significance, roadmap, run notes
slurm/                   HPC submission scripts
tests/                   unit + integration tests
bearing/                 shared library modules
```

## Validation

BEARING is validated two ways: (1) a **synthetic benchmark** on simulated data
with known per-bin ground truth (`benchmark/`), which tests whether the method
recovers a planted composition and is stable to its free parameters; and (2)
biological recapitulation on real data, anchored to the previously characterized
DN-vs-Eb-knockout Tcrb comparison and extended to new sample types and the Igh
locus.

## Data availability

Processed BigWig/qcat files and Hi-C matrices: see manuscript Data Availability.
Annotation BEDs used in analyses are in `annotations/`.
