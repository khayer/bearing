#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : indep_full_run_runsheet_2026-12-09.sh
# Version  : 1.0.0
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-09
# Purpose  : First full BEARING run with the independent-track scoring as a
#            pipeline option (score_mode: independent): cohort-matched signal,
#            independent scores, compare step, region QC tracks, swap-null
#            p-values for all ten pairs. No permutation jobs. Writes only to
#            workflow/results_indep_swap/. The default pipeline is unchanged.
# Needs    : bearing_independent_scoring_option_2026-12-09.patch copied from
#            the project into $REPO (applies on commit bcb7371 = the pushed
#            state with diagnostic 1.6.1).
# Paste the blocks one at a time; every line is paste-ready.
# ASCII only.
# ----------------------------------------------------------------------

# ---- block 0: apply the patch, run its tests ------------------------------
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO" || echo "STOP: cd failed"
git status --short | head
git log --oneline -1
git apply --check bearing_independent_scoring_option_2026-12-09.patch && git apply bearing_independent_scoring_option_2026-12-09.patch
env -u PYTHONPATH python -m pytest -q tests/test_indep_scoring.py tests/test_bigwig_to_qcat.py tests/test_prior_strength.py
# expected: all tests pass. STOP and paste if not.

# ---- block 1: run folder, sheets, blacklist reused from the production run --
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow" || echo "STOP: cd failed"
BASE=config/config_results_prior1_n100_l1.generated.yaml
DEST=results_indep_swap
CFG="score_mode=independent outdir=$DEST"
ls -l "$BASE"
env -u PYTHONPATH snakemake -s Snakefile --configfile "$BASE" --rerun-triggers mtime --cores 1 "$PWD/$DEST/samples.bearing.tsv" --config $CFG
cp -rpL results_prior1_n100_l1/blacklist "$DEST"/
touch "$DEST"/blacklist/detected_blacklist.bed; sleep 1; touch "$DEST"/blacklist/detected_merged.bed; sleep 1; touch "$DEST"/blacklist/merged_blacklist.bed
ls -l "$DEST" "$DEST"/blacklist

# ---- block 2: dry run -------------------------------------------------------
TARGETS="$PWD/$DEST/pvalue.done $PWD/$DEST/region_qc.done"
env -u PYTHONPATH snakemake -s Snakefile --configfile "$BASE" --rerun-triggers mtime -n $TARGETS --config $CFG > "$DEST"/dryrun.log 2>&1; awk '/^Job stats:/{f=1} f{print} f&&/^total/{exit}' "$DEST"/dryrun.log; tail -3 "$DEST"/dryrun.log
# expected jobs: cohort_match_reference 1, score_sample 10, score 1,
# score_provenance 1, compare 1, region_qc 1, pvalue_diff_one 10, pvalue_diff 1
# = 26. NO perm_* jobs and no detect_blacklist / merge_blacklist. STOP and
# paste if it differs.

# ---- block 3: submit (run inside screen / tmux; it waits for the jobs) -------
env -u PYTHONPATH snakemake -s Snakefile --configfile "$BASE" --rerun-triggers mtime --profile profiles/slurm --keep-going $TARGETS --config $CFG

# ---- block 4: when done, paste ----------------------------------------------
DEST=results_indep_swap
column -t -s$'\t' "$DEST"/cohort_match_reference.match_stats.tsv
for f in "$DEST"/pvalue/diff_*.swap_summary.txt; do echo "##### $f"; sed -n 5,7p "$f"; done
awk -F'\t' 'NR>1 && $10==1 && $1=="chr6" && $2>=41500000 && $3<=41562000' "$DEST"/pvalue/diff_DN_vs_EbKO.stats.tsv | wc -l
ls "$DEST"/compare | head -40
# look at: $DEST/compare/spearman.pdf, pca.pdf, $DEST/raw_vs_bearing/*.png
