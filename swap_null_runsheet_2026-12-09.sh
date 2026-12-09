#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : swap_null_runsheet_2026-12-09.sh
# Version  : 1.0.0
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-09
# Purpose  : Round 3 (item S17): a differential for the independent-track
#            scores with its own null - the replicate label-swap null with
#            strata, no l1 floor - next to the production scores under the
#            SAME null, with and without cohesin. Four contrasts on
#            chr6 + chr12. Read against
#            claude/swap_null_plan_2026-12-09.md (confirm it first).
# Needs    : dev/rna_dominance_diagnostic.py 1.5.0 in the working copy
#            (applied, not committed) + bearing_swap_null_2026-12-09.patch
#            copied from the project into $REPO.
# Status   : patch tested on synthetic BigWigs only (test_swap_null.py:
#            calibration 5.0-5.1% of bins with p < 0.05 and 0 BH calls on
#            data without a condition effect; planted region called).
# ----------------------------------------------------------------------
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO" || exit 1

# ---- block 0: apply the patch (queue must be empty: squeue -u $USER) ----
grep -m1 'VERSION = ' dev/rna_dominance_diagnostic.py      # must print 1.5.0
git apply --check bearing_swap_null_2026-12-09.patch && git apply bearing_swap_null_2026-12-09.patch
grep -m1 'VERSION = ' dev/rna_dominance_diagnostic.py      # must print 1.6.0

cd "$REPO/workflow" || exit 1
OUTD=results_prior1_n100_l1/signature_2026-12-08
mkdir -p "$OUTD/logs" "$OUTD/swapnull"
REG='DJ_RC=chr6:41500000-41551500,Vbeta_cluster=chr6:41040000-41290000,Ebeta_CBE3=chr6:41552000-41562000,Trbv1=chr6:40880000-40905000,Cd4=chr6:124835319-124917623,Igh=chr12:113000000-116100000'

# ---- block 1: four contrasts, chr6 + chr12, swap null ----------------
for B in EbKO DP ProB S3T3; do
  sbatch -p defq,dbhiq --mem=64G --time=08:00:00 -c 1 \
    -J "sn_$B" -o "$OUTD/logs/swapnull_DN_vs_${B}.%j.log" \
    --wrap "env -u PYTHONPATH python $REPO/dev/rna_dominance_diagnostic.py \
      --samples config/samples.tsv --base-dir $REPO --cond-a DN --cond-b $B --chroms chr6,chr12 \
      --chrom-sizes resources/mm10.chrom.sizes --categories $REPO/categories/mm10_6track_panel.yaml \
      --blacklist results_prior1_n100_l1/blacklist/merged_blacklist.bed \
      --variants production,indep,xs_match,xs_match_indep --swap-null --swap-strata 10 --no-swap-test \
      --check-regions '$REG' --out $OUTD/swapnull/swapnull_DN_vs_${B}"
done
squeue -u "$USER"

# when all four are done, paste (from workflow/, same OUTD):
#   for B in EbKO DP ProB S3T3; do echo "##### DN vs $B"; grep -E '^== |swap null|lead of the calls|per chromosome|^    region ' "$OUTD"/swapnull/swapnull_DN_vs_${B}.summary.txt; done
