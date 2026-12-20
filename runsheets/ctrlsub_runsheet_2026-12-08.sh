#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : ctrlsub_runsheet_2026-12-08.sh
# Version  : 1.1.0  (2026-12-08; 1.1.0: three more variants, igB_fold3,
#            igB_fold2_atac and igB_fold3_atac)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-08
# Purpose  : TEST of control-subtracted tracks for DN and EbKO on chr6.
#            Block 1 makes the subtracted BigWigs in six variants and
#            prints what the subtraction did. Block 2 scores them with
#            dev/rna_dominance_diagnostic.py 1.4.0 (DN vs EbKO).
# Variants : igB       controls of the lab sheet, with the combined 0727CR
#                      IgG for the four H3K27ac tracks
#            igA       as igB, but DN_rep1 CTCF with HTS_S070_01_BR1_IgG_DN_A
#            igB_fold2 as igB, and bins below twice the scaled background
#                      are set to 0 (plain subtraction lowers the background
#                      but cannot empty a bin that holds a read)
#            igB_fold3 as igB_fold2 with a factor of 3 (only strong peaks stay)
#            igB_fold2_atac  as igB_fold2, and ATAC (no control exists) is
#                      corrected against its own 10 kb / 50 kb background,
#                      also with factor 2
#            igB_fold3_atac  the same with factor 3 for all tracks and ATAC
# Status   : NOT run on real data; subtract_control_bw.py was tested on
#            synthetic BigWigs only.
# Use      : block 1 can be pasted or run at any time (it reads BigWigs and
#            writes into a new folder). Block 2 needs the repo at 1.4.0
#            (git pull with an empty queue) and the block 1 jobs finished.
# ----------------------------------------------------------------------
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow" || exit 1
OUTD=results_prior1_n100_l1/signature_2026-12-08
MAP="$REPO/controls_map_draft_2026-12-08.tsv"
SUB="$REPO/subtract_control_bw.py"
mkdir -p "$OUTD/logs" "$OUTD/ctrlsub"
ls "$SUB" "$MAP" config/samples.tsv || exit 1

COMB=comb_SO52_SO57_R1KO_IgGcntrl0727CR_DN
OV_H3K27AC="DN_rep1:H3K27ac=$COMB DN_rep2:H3K27ac=$COMB EbKO_rep1:H3K27ac=$COMB EbKO_rep2:H3K27ac=$COMB"

# ---- block 1: subtraction (six small jobs, 16 GB, minutes each) -----
submit_sub () {   # tag, extra options
  local tag=$1; shift
  sbatch -p defq,dbhiq --mem=16G --time=02:00:00 -c 1 \
    -J "sub_$tag" -o "$OUTD/logs/ctrlsub_${tag}.%j.log" \
    --wrap "env -u PYTHONPATH python $SUB --map $MAP --samples config/samples.tsv \
      --base-dir $REPO --conditions DN EbKO --chroms chr6 \
      --out-dir $OUTD/ctrlsub --tag $tag $*"
}
submit_sub igB       --override $OV_H3K27AC
submit_sub igA       --override $OV_H3K27AC DN_rep1:CTCF=HTS_S070_01_BR1_IgG_DN_A
submit_sub igB_fold2 --override $OV_H3K27AC --min-fold 2
submit_sub igB_fold3 --override $OV_H3K27AC --min-fold 3
submit_sub igB_fold2_atac --override $OV_H3K27AC --min-fold 2 --self-match /ATAC/
submit_sub igB_fold3_atac --override $OV_H3K27AC --min-fold 3 --self-match /ATAC/
squeue -u "$USER"

# when they are done, paste this:
#   tail -n 24 "$OUTD"/logs/ctrlsub_ig*.log

# ---- block 2: score the six variants, DN vs EbKO, chr6 --------------
# Run only after: block 1 finished, queue empty, `git pull`, and
#   grep -m1 'VERSION = ' ../dev/rna_dominance_diagnostic.py     -> 1.4.0
# "production" here = the production scoring on the control-subtracted
# tracks; xs_match = the cross-sample step on top of it.
#
# for T in igB igA igB_fold2 igB_fold3 igB_fold2_atac igB_fold3_atac; do
#   sbatch -p defq,dbhiq --mem=32G --time=08:00:00 -c 1 \
#     -J "dx_$T" -o "$OUTD/logs/ctrlsub_diag_${T}.%j.log" \
#     --wrap "env -u PYTHONPATH python $REPO/dev/rna_dominance_diagnostic.py \
#       --samples $OUTD/ctrlsub/$T/samples_ctrlsub.tsv --base-dir $REPO \
#       --cond-a DN --cond-b EbKO --chroms chr6 \
#       --chrom-sizes resources/mm10.chrom.sizes --categories $REPO/categories/mm10_6track_panel.yaml \
#       --blacklist results_prior1_n100_l1/blacklist/merged_blacklist.bed \
#       --variants production,xs_match \
#       --check-regions 'DJ_RC=chr6:41500000-41551500,Vbeta_cluster=chr6:41040000-41290000,Ebeta_CBE3=chr6:41552000-41562000,Trbv1=chr6:40880000-40905000,Cd4=chr6:124835319-124917623' \
#       --out $OUTD/ctrlsub_${T}_DN_vs_EbKO_chr6"
# done
#
# afterwards paste:  for T in igB igA igB_fold2 igB_fold3 igB_fold2_atac igB_fold3_atac; do cat "$OUTD"/ctrlsub_${T}_DN_vs_EbKO_chr6.summary.txt; done
