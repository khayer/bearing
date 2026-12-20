#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : indep_eval_runsheet_2026-12-09.sh
# Version  : 1.0.0
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-09
# Purpose  : Second round for the independent-track scoring (indep): the
#            other genotypes (DP, ProB, S3T3) and chr12, before the result
#            goes to the advisors. Read against
#            claude/indep_eval_plan_2026-12-09.md (confirm it first).
#            Block 1: all ten samples at once on chr6 + chr12 - replicate
#                     table (production | indep | raw) and the Spearman
#                     heatmaps (indep_all_samples.py 1.0.0).
#            Block 2: contrasts on chr12 (held-out chromosome).
#            Block 3: the two new genotypes on chr6.
# Needs    : dev/rna_dominance_diagnostic.py 1.5.0 (already applied) and
#            indep_all_samples.py copied from the project into $REPO.
# Status   : indep_all_samples.py tested on synthetic BigWigs only.
# ----------------------------------------------------------------------
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow" || exit 1
grep -m1 'VERSION = ' ../dev/rna_dominance_diagnostic.py      # must print 1.5.0
ls "$REPO/indep_all_samples.py" || exit 1
OUTD=results_prior1_n100_l1/signature_2026-12-08
mkdir -p "$OUTD/logs" "$OUTD/indep"
COMMON="--base-dir $REPO --chrom-sizes resources/mm10.chrom.sizes --categories $REPO/categories/mm10_6track_panel.yaml --blacklist results_prior1_n100_l1/blacklist/merged_blacklist.bed"
REG6='DJ_RC=chr6:41500000-41551500,Vbeta_cluster=chr6:41040000-41290000,Ebeta_CBE3=chr6:41552000-41562000,Trbv1=chr6:40880000-40905000,Cd4=chr6:124835319-124917623'
REG12='Igh=chr12:113000000-116100000'

# ---- block 1: all samples, chr6 + chr12 ------------------------------
sbatch -p defq,dbhiq --mem=48G --time=08:00:00 -c 1 \
  -J ind_all -o "$OUTD/logs/indep_all_samples.%j.log" \
  --wrap "env -u PYTHONPATH python $REPO/indep_all_samples.py --samples config/samples.tsv $COMMON \
    --chroms chr6,chr12 --out $OUTD/indep/all_samples_chr6_chr12"

submit_dx () {   # tag, condition B, chromosome, regions
  local tag=$1 condb=$2 chrom=$3 reg=$4
  sbatch -p defq,dbhiq --mem=32G --time=08:00:00 -c 1 \
    -J "ind_$tag" -o "$OUTD/logs/indep_${tag}.%j.log" \
    --wrap "env -u PYTHONPATH python $REPO/dev/rna_dominance_diagnostic.py \
      --samples config/samples.tsv $COMMON --cond-a DN --cond-b $condb --chroms $chrom \
      --variants production,indep,xs_match,xs_match_indep \
      --check-regions '$reg' --out $OUTD/indep/indep_${tag}"
}

# ---- block 2: chr12, all four contrasts ------------------------------
submit_dx chr12_EbKO EbKO chr12 "$REG12"
submit_dx chr12_DP   DP   chr12 "$REG12"
submit_dx chr12_ProB ProB chr12 "$REG12"
submit_dx chr12_S3T3 S3T3 chr12 "$REG12"

# ---- block 3: chr6, the two new genotypes ----------------------------
submit_dx chr6_ProB  ProB chr6 "$REG6"
submit_dx chr6_S3T3  S3T3 chr6 "$REG6"
squeue -u "$USER"

# when all seven are done, paste (two pastes are easier to read):
#   cat "$OUTD"/indep/all_samples_chr6_chr12.summary.txt
#   for T in chr12_EbKO chr12_DP chr12_ProB chr12_S3T3 chr6_ProB chr6_S3T3; do awk '/track swap/{skip=8} skip>0{skip--;next} 1' "$OUTD"/indep/indep_${T}.summary.txt; done
#   (the awk drops the track-swap tables, which are 1.00 by construction under indep)
# and upload  $OUTD/indep/all_samples_chr6_chr12.spearman.png
