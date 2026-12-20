#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : replicate_checks_runsheet_2026-12-08.sh
# Version  : 1.1.0  (2026-12-08; 1.1.0: check 2 reads the BigWigs of
#            config/samples.tsv - the production qcats hold no raw: field,
#            so job 28871352 of version 1.0.0 could not run)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-08
# Purpose  : Two checks behind the question "does only RNA replicate?"
#            Check 1: Spearman of the SCORES on bins where the track scores
#                     (existing option of compare_qcat.py, off by default).
#            Check 2: replicate concordance of the RAW signal and of the
#                     score on the same bins (replicate_concordance.py 2.0.0;
#                     scores from the per-sample qcats, raw signal from the
#                     BigWigs named in config/samples.tsv).
# Status   : NOT run on real data. bash -n checked; replicate_concordance.py
#            was tested on synthetic qcat files only.
# Use      : it is safe to run as one script (two sbatch jobs, one quick
#            look, nothing is overwritten), or block by block.
# ----------------------------------------------------------------------

# ---- 0. setup --------------------------------------------------------
conda activate bearing 2>/dev/null || true
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow" || exit 1
RUN=results_prior1_n100_l1
CATS="$REPO/categories/mm10_6track_panel.yaml"
OUTD="$RUN/signature_2026-12-08"
mkdir -p "$OUTD/logs"
ls "$REPO/replicate_concordance.py" "$RUN/samples.qcat.tsv" || exit 1
cat "$RUN/samples.qcat.tsv"

ls config/samples.tsv || exit 1

# ---- 1. check 1: nonzero-only Spearman of the scores -----------------
# ALREADY SUBMITTED on 2026-12-08 as jobs 28871350 (both) and 28871351 (any):
# skip this block unless they failed.
# mode both = per pair and track, only bins where BOTH samples score > 0
# mode any  = bins where at least one of the two scores > 0
# Writes spearman_nonzero_only.pdf and spearman_nonzero_diagnostics.tsv
# (rho_all and rho_nonzero side by side, with the number of bins used).
# New output folders; the production compare folder is not touched.
for MODE in both any; do
  sbatch -p defq,dbhiq --mem=200G --time=24:00:00 -c 10 \
    -J "spear_$MODE" -o "$OUTD/logs/spearman_nonzero_${MODE}.%j.log" \
    --wrap "env -u PYTHONPATH python $REPO/compare_qcat.py \
      --sheet $RUN/samples.qcat.tsv --out $OUTD/compare_spearman_nonzero_${MODE} \
      --categories $CATS --skip-diff --skip-pca --skip-q-pair-jsd --no-clip --workers 10 \
      --spearman-nonzero-only --spearman-nonzero-mode $MODE"
done

# ---- 2. check 2: raw signal vs score, same bins ----------------------
# chr6 and chr12 (Tcrb and Igh chromosomes), all 45 sample pairs, 6 tracks.
# Reads ten qcats for two chromosomes: batch job, 32 GB is generous.
sbatch -p defq,dbhiq --mem=32G --time=06:00:00 -c 1 \
  -J repl_conc -o "$OUTD/logs/replicate_concordance.%j.log" \
  --wrap "env -u PYTHONPATH python $REPO/replicate_concordance.py \
    --sheet $RUN/samples.qcat.tsv --bw-sheet config/samples.tsv --base-dir $REPO \
    --categories $CATS --chroms chr6 chr12 \
    --out $OUTD/replicate_concordance_chr6_chr12"

squeue -u "$USER"

# ---- 3. when the jobs are done (paste these three outputs) -----------
# tail -n 12 "$OUTD"/logs/replicate_concordance.*.log
# for M in both any; do
#   awk -F'\t' 'NR==1 || $1 ~ /_rep1$/ && $2 ~ /_rep2$/ && substr($1,1,length($1)-5)==substr($2,1,length($2)-5)' \
#     "$OUTD/compare_spearman_nonzero_$M/spearman_nonzero_diagnostics.tsv" | column -t
# done
# tar czf replicate_checks_2026-12-08.tgz "$OUTD"/logs/spearman_nonzero_* "$OUTD"/logs/replicate_concordance.* \
#   "$OUTD"/replicate_concordance_chr6_chr12.* \
#   "$OUTD"/compare_spearman_nonzero_*/spearman_nonzero_only.pdf \
#   "$OUTD"/compare_spearman_nonzero_*/spearman_nonzero_diagnostics.tsv
