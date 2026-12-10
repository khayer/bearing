#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : genomewide_swap_null_runsheet_2026-12-09.sh
# Version  : 1.0.0
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-09
# Purpose  : Round 4 part A (item S20): the swap-null differential of round
#            3, genome-wide (chr1-chr19, ONE job per contrast so that Q,
#            cofactors, cross-sample matching, strata and BH are
#            genome-wide). Four contrasts. Read against
#            claude/genomewide_bench_plan_2026-12-09.md (confirm it first).
# Needs    : dev/rna_dominance_diagnostic.py 1.6.0 in the working copy
#            (applied, not committed) + bearing_swap_calls_bed_2026-12-09.patch
#            copied from the project into $REPO (-> 1.6.1, output only).
# Paste the blocks one at a time. Every line is paste-ready.
# Not known: memory and run time genome-wide. Block 0 prints what the
#            chr6 + chr12 jobs used; the genome is about 9 times as many
#            bins. Defaults below: 160G, 24 h - change MEM / TIME in block 1
#            if block 0 says otherwise.
# ASCII only.
# ----------------------------------------------------------------------

# ---- block 0: what round 3 used; apply the patch (queue must be empty) ----
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO" || echo "STOP: cd failed"
squeue -u "$USER"
sacct -j 28920892,28920893,28920894,28920895 --format=JobID%20,JobName%12,Elapsed,MaxRSS,ReqMem,State
grep -m1 'VERSION = ' dev/rna_dominance_diagnostic.py
git apply --check bearing_swap_calls_bed_2026-12-09.patch && git apply bearing_swap_calls_bed_2026-12-09.patch
grep -m1 'VERSION = ' dev/rna_dominance_diagnostic.py
# first grep must print 1.6.0, second 1.6.1. STOP here and paste the output
# if MaxRSS x 9 is above 130G or Elapsed x 9 is above 20 h.

# ---- block 1: four contrasts, chr1-chr19 --------------------------------
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow" || echo "STOP: cd failed"
OUTD=results_prior1_n100_l1/signature_2026-12-08
MEM=160G
TIME=24:00:00
mkdir -p "$OUTD/logs" "$OUTD/swapnull_gw"
CHR=$(printf 'chr%s,' $(seq 1 19)); CHR=${CHR%,}
REG='DJ_RC=chr6:41500000-41551500,Vbeta_cluster=chr6:41040000-41290000,Ebeta_CBE3=chr6:41552000-41562000,Trbv1=chr6:40880000-40905000,Cd4=chr6:124835319-124917623,Igh=chr12:113000000-116100000,Cd8a=chr6:71301306-71451292,Col1a1=chr11:94868948-95020318,Actb=chr5:142895429-142914439,Emc7=chr2:112416251-112507459,Tcra_Tcrd=chr14:52427000-54224000'
for B in EbKO DP ProB S3T3; do
  sbatch -p defq,dbhiq --mem=$MEM --time=$TIME -c 1 \
    -J "gw_$B" -o "$OUTD/logs/swapnull_gw_DN_vs_${B}.%j.log" \
    --wrap "env -u PYTHONPATH python $REPO/dev/rna_dominance_diagnostic.py \
      --samples config/samples.tsv --base-dir $REPO --cond-a DN --cond-b $B --chroms $CHR \
      --chrom-sizes resources/mm10.chrom.sizes --categories $REPO/categories/mm10_6track_panel.yaml \
      --blacklist results_prior1_n100_l1/blacklist/merged_blacklist.bed \
      --variants production,indep,xs_match,xs_match_indep --swap-null --swap-strata 10 --swap-null-bed --no-swap-test \
      --check-regions '$REG' --out $OUTD/swapnull_gw/gw_DN_vs_${B}"
done
squeue -u "$USER"

# ---- block 1b: two contrasts WITHOUT DN, chr6 + chr12 (descriptive: is the
#      cohesin lead tied to the DN libraries?) - same shell as block 1 -------
for PAIR in DP:ProB EbKO:DP; do
  A=${PAIR%%:*}; B=${PAIR##*:}
  sbatch -p defq,dbhiq --mem=64G --time=08:00:00 -c 1 \
    -J "nd_${A}_$B" -o "$OUTD/logs/swapnull_nd_${A}_vs_${B}.%j.log" \
    --wrap "env -u PYTHONPATH python $REPO/dev/rna_dominance_diagnostic.py \
      --samples config/samples.tsv --base-dir $REPO --cond-a $A --cond-b $B --chroms chr6,chr12 \
      --chrom-sizes resources/mm10.chrom.sizes --categories $REPO/categories/mm10_6track_panel.yaml \
      --blacklist results_prior1_n100_l1/blacklist/merged_blacklist.bed \
      --variants production,indep,xs_match,xs_match_indep --swap-null --swap-strata 10 --swap-null-bed --no-swap-test \
      --check-regions '$REG' --out $OUTD/swapnull_gw/nd_${A}_vs_${B}"
done
squeue -u "$USER"

# ---- block 2: when all six are done (from workflow/) ---------------------
OUTD=results_prior1_n100_l1/signature_2026-12-08
sacct -u "$USER" --name=gw_EbKO,gw_DP,gw_ProB,gw_S3T3 --format=JobID%20,JobName%12,Elapsed,MaxRSS,State | tail -12
for B in EbKO DP ProB S3T3; do echo "##### DN vs $B"; grep -E '^== |swap null|lead of the calls|per chromosome|^    region ' "$OUTD"/swapnull_gw/gw_DN_vs_${B}.summary.txt; done
echo "##### DN vs EbKO, primary statistic: calls per chromosome outside chr6:40.4-42.4 Mb, then the 40 smallest q"
F="$OUTD"/swapnull_gw/gw_DN_vs_EbKO.swapnull_calls.xs_match_indep.l1.bed
awk -F'\t' '!/^#/ && !($1=="chr6" && $2>=40400000 && $3<=42400000)' "$F" | cut -f1 | sort | uniq -c | sort -k1,1nr | head -25
awk -F'\t' '!/^#/ && !($1=="chr6" && $2>=40400000 && $3<=42400000)' "$F" | sort -t$'\t' -k6,6g | head -40
echo "##### cohesin-led calls by direction (+ = higher in the first condition), primary statistic"
for P in gw_DN_vs_EbKO gw_DN_vs_DP gw_DN_vs_ProB gw_DN_vs_S3T3 nd_DP_vs_ProB nd_EbKO_vs_DP; do echo "$P: all calls $(grep -vc '^#' "$OUTD"/swapnull_gw/$P.swapnull_calls.xs_match_indep.l1.bed)  cohesin-led by sign: $(awk -F'\t' '$7=="Cohesin"{print $8}' "$OUTD"/swapnull_gw/$P.swapnull_calls.xs_match_indep.l1.bed | sort | uniq -c | tr '\n' ' ')"; done
for P in nd_DP_vs_ProB nd_EbKO_vs_DP; do echo "##### $P"; grep -E '^== |swap null|lead of the calls|per chromosome' "$OUTD"/swapnull_gw/$P.summary.txt; done
