#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : signature_runsheet_2026-12-08.sh
# Version  : 1.0.0  (2026-12-08)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-08
# Purpose  : (1) RNA-free track ablation, (2) sample PCA / Spearman figures,
#            (3) genome-wide Manhattan plots, all from the finished
#            production run. Reads results; writes only into new folders.
# Status   : NOT run on real data. bash -n checked; the Manhattan script was
#            tested on a synthetic table only.
# Use      : run it block by block (copy and paste), not as one script.
#            Blocks 1 and 2b submit batch jobs; block 3 is light enough for
#            an interactive node.
# ----------------------------------------------------------------------

# ---- 0. setup --------------------------------------------------------
module purge
conda activate bearing
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow"
RUN=results_prior1_n100_l1
QN=results_prior1_n100_l1_qnorm
V1P=results_v1p7ar_prior1_l1
CATS="$REPO/categories/mm10_6track_panel.yaml"
OUTD="$RUN/signature_2026-12-08"
mkdir -p "$OUTD/logs"
squeue -u "$USER"
# plot_genomewide_manhattan.py (sent with this sheet) goes in the repo root:
ls "$REPO/plot_genomewide_manhattan.py" "$REPO/dev/track_ablation.py" "$CATS"

# ---- 1. track ablation without RNA ----------------------------------
# Track order: 1 ATAC, 2 RNA+, 3 RNA-, 4 CTCF, 5 Cohesin, 6 H3K27ac.
# noRNA = keep 1,4,5,6. RNAonly = keep 2,3 (the counterpart, same cost).
# Same observed diff qcat and the same 100 permutation rounds as production;
# the null is re-derived for the kept tracks. Rule table_s12_track_ablation
# uses 64 GB and up to 12 h, so these go to the queue.
# What it is NOT: the compositions were scored with RNA in the panel, so
# this is "ignore the RNA columns", not "a panel without RNA".
# Inputs must exist:
ls "$RUN"/compare/diff_DN_vs_{EbKO,DP,S3T3,ProB}.qcat.bgz
ls "$RUN"/perm/perm*/diff_comparison/diff_DN_vs_EbKO.qcat.bgz | wc -l   # expect 100

TCRB_BED="$REPO/annotations/tcrb_regions_v5.bed"; TCRB_WIN=chr6:40790000-41690000
IGH_BED="$REPO/annotations/igh_regions_v4.bed";   IGH_WIN=chr12:113000000-116100000

submit_ablation () {   # args: locus-name  comparison  bed  window  keep  tag
  local loc=$1 cmp=$2 bed=$3 win=$4 keep=$5 tag=$6
  local base="$OUTD/ablation_${loc}_${cmp}_${tag}"
  sbatch -p defq,dbhiq --mem=64G --time=12:00:00 -c 1 \
    -J "abl_${cmp}_${tag}" -o "$OUTD/logs/ablation_${loc}_${cmp}_${tag}.%j.log" \
    --wrap "env -u PYTHONPATH python $REPO/dev/track_ablation.py \
      --diff-qcat $RUN/compare/diff_${cmp}.qcat.bgz \
      --perm-glob '$RUN/perm/perm*/diff_comparison/diff_${cmp}.qcat.bgz' \
      --repo $REPO --regions $bed --locus $win \
      --keep $keep --p-thresh 0.05 --diff-stat l1 \
      --emit-stats ${base}.stats.tsv --out ${base}.tsv"
}

for CMP in DN_vs_EbKO DN_vs_DP DN_vs_S3T3 DN_vs_ProB; do
  submit_ablation tcrb "$CMP" "$TCRB_BED" "$TCRB_WIN" 1,4,5,6 noRNA
  submit_ablation tcrb "$CMP" "$TCRB_BED" "$TCRB_WIN" 2,3     RNAonly
done
submit_ablation igh DN_vs_ProB "$IGH_BED" "$IGH_WIN" 1,4,5,6 noRNA
submit_ablation igh DN_vs_ProB "$IGH_BED" "$IGH_WIN" 2,3     RNAonly

# When the jobs are done: the regional table is printed at the end of each log.
tail -n 14 "$OUTD"/logs/ablation_*.log
# Full-panel values to compare with: $RUN/table_sources/ and Table S11.

# ---- 2. sample PCA / Spearman / JSD figures --------------------------
# 2a. They may already be there. The compare step does not depend on the
#     tested statistic (sum or l1), so the production folder should hold them:
ls -la "$RUN"/compare/{pca,pca_nonzero_only,spearman,spearman_nonzero_only,total_saliency_spearman,jsd_heatmap,q_pair_jsd_heatmap,q_pair_jsd_per_track}.pdf
ls -la "$QN"/compare/{pca,spearman,total_saliency_spearman,jsd_heatmap}.pdf
# If they exist, copy them and stop here:
mkdir -p "$OUTD/compare_l1" "$OUTD/compare_qnorm"
cp -p "$RUN"/compare/{pca,pca_nonzero_only,spearman,spearman_nonzero_only,total_saliency_spearman,jsd_heatmap,q_pair_jsd_heatmap}.pdf "$OUTD/compare_l1/" 2>/dev/null
cp -p "$QN"/compare/{pca,spearman,total_saliency_spearman,jsd_heatmap}.pdf "$OUTD/compare_qnorm/" 2>/dev/null

# 2b. Only if 2a shows they are missing or older than the scores: rebuild
#     them into a NEW folder (the production compare folder is not touched).
#     --skip-diff: no differential qcats are rewritten. No --regions-file:
#     genome-wide figures only. Rule compare asks for 200 GB, 10 cores, 24 h.
ls -la "$RUN/samples.qcat.tsv"
sbatch -p defq,dbhiq --mem=200G --time=24:00:00 -c 10 \
  -J cmp_figs -o "$OUTD/logs/compare_figs.%j.log" \
  --wrap "env -u PYTHONPATH python $REPO/compare_qcat.py \
    --sheet $RUN/samples.qcat.tsv --out $OUTD/compare_l1_rebuild \
    --categories $CATS --skip-diff --no-clip --workers 10"

# ---- 3. genome-wide Manhattan plots ---------------------------------
# Light (one table of 0.3-0.6 million rows per comparison); interactive node.
MAN="$REPO/plot_genomewide_manhattan.py"
HL=("Tcrb=chr6:40790000-41690000" "Igh=chr12:113000000-116100000" "Cd4=chr6:124835319-124917623" "Cd8a=chr6:71301306-71451292")
# Tcrb / Igh = the regional windows of the Snakefile; Cd4 / Cd8a = the rows
# of regions_manuscript.tsv.
mkdir -p "$OUTD/manhattan"

# 3a. production and normalised run, every DN comparison, lead track = all six
for R in "$RUN" "$QN"; do
  for F in "$R"/pvalue/diff_DN_vs_*.stats.tsv; do
    CMP=$(basename "$F" .stats.tsv); CMP=${CMP#diff_}
    B=${CMP#DN_vs_}
    env -u PYTHONPATH python "$MAN" --stats "$F" --categories "$CATS" \
      --label-a DN --label-b "$B" --highlight "${HL[@]}" \
      --title "$CMP ($(basename "$R"))" \
      --out "$OUTD/manhattan/manhattan_$(basename "$R")_${CMP}"
  done
done

# 3b. same tables, lead track chosen among the non-RNA tracks only.
#     The p-values are the production ones; only the colouring changes.
for F in "$RUN"/pvalue/diff_DN_vs_*.stats.tsv; do
  CMP=$(basename "$F" .stats.tsv); CMP=${CMP#diff_}; B=${CMP#DN_vs_}
  env -u PYTHONPATH python "$MAN" --stats "$F" --categories "$CATS" --keep 1,4,5,6 \
    --label-a DN --label-b "$B" --highlight "${HL[@]}" \
    --title "$CMP, lead among non-RNA tracks" \
    --out "$OUTD/manhattan/manhattan_nonRNAlead_${CMP}"
done

# 3c. DN vs V1P, seven-track panel (different track order: RNA+, RNA-, CTCF,
#     cohesin, NIPBL, H3K27ac, 4C-RC)
ls "$V1P"/pvalue/ | grep stats
for F in "$V1P"/pvalue/diff_*.stats.tsv; do
  CMP=$(basename "$F" .stats.tsv); CMP=${CMP#diff_}
  env -u PYTHONPATH python "$MAN" --stats "$F" --categories config/v1_7track_panel.yaml \
    --highlight "Trbv1=chr6:40880000-40905000" "RC=chr6:41500000-41551500" \
    --title "$CMP (v1p7ar)" --out "$OUTD/manhattan/manhattan_v1p7ar_${CMP}"
done

# 3d. after block 1 has finished: Manhattan of the reduced-panel tables.
#     Read with care: these tables hold EVERY bin (no testing floor), the
#     null is pooled inside the locus window only, and BH is computed by the
#     plotting script over all rows. They are for a look, not for a count.
for F in "$OUTD"/ablation_*_noRNA.stats.tsv "$OUTD"/ablation_*_RNAonly.stats.tsv; do
  env -u PYTHONPATH python "$MAN" --stats "$F" --highlight "${HL[@]}" \
    --title "$(basename "$F" .stats.tsv)" \
    --out "$OUTD/manhattan/manhattan_$(basename "$F" .stats.tsv)"
done

# ---- 4. pack what to send back ---------------------------------------
tar czf signature_2026-12-08.tgz \
  "$OUTD"/logs "$OUTD"/ablation_*_noRNA.tsv "$OUTD"/ablation_*_RNAonly.tsv \
  "$OUTD"/compare_l1 "$OUTD"/compare_qnorm \
  "$OUTD"/manhattan/*.png "$OUTD"/manhattan/*.pdf "$OUTD"/manhattan/*_counts.tsv
ls -la signature_2026-12-08.tgz
