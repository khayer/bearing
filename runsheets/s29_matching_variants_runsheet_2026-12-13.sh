#!/usr/bin/env bash
# s29_matching_variants_runsheet_2026-12-13.sh
# Authors: Katharina E. Hayer (Nina) with Claude (Fable 5.2), co-created
# Version: 1.1   Date: 2026-12-13 (1.1: snakemake prints the command behind the prefix
#   "Shell command: " - it is stripped now; the wrapper is looked for in the repo first)
# Purpose: S29, both variants of the independent-scoring match (see
#   claude/indep_full_run_readout_2026-12-13.md section 3):
#     A  matching per CONTRAST (the four samples of a pair), four contrasts with DN
#     B  matching over all ten samples with a FLOOR on the signal
#   Question for both: do the cross-lineage call counts fall, and does the Tcrb call in
#   DN vs EbKO stay (reference: 165 called, 96 in chr6:41.50-41.562 Mb)?
# Writes only to workflow/results_indep_A_<contrast>/ and workflow/results_indep_B_floor/.
# No git pull, no patch: the checkout is not changed. Paste the blocks one at a time.
# NOT TESTED on the cluster: blocks 0 and the two dry runs are there to catch a wrong
# assumption before anything is submitted. STOP and paste if a check does not match.
# ASCII only.

# ---- block 0: read the pipeline's own commands (paste the output) ----------
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow" || echo "STOP: cd failed"
conda activate bearing 2>/dev/null
BASE=config/config_results_prior1_n100_l1.generated.yaml
REF=results_indep_swap
git log --oneline -1                      # 2a28fa7 or later (f230159 + the S29 files)
head -3 "$REF"/samples.bearing.tsv | cut -c1-300
# the builder command exactly as the pipeline runs it (dry run, nothing is executed):
env -u PYTHONPATH snakemake -s Snakefile --configfile "$BASE" --rerun-triggers mtime -n -p \
  --forcerun cohort_match_reference "$PWD/$REF/cohort_match_reference.npz" \
  --config score_mode=independent outdir=$REF 2>/dev/null \
  | grep -m1 "build_cohort_quantile_reference.py" > $HOME/s29_builder_cmd.txt
cat $HOME/s29_builder_cmd.txt
# expected: one line "python <BIN>/build_cohort_quantile_reference.py --match-sparsity
#   --sheet .../samples.bearing.tsv --chrom-sizes <CS> --blacklist <BL> --categories <CATS>
#   --jobs 10 --out .../cohort_match_reference.npz". STOP if the file is empty.
CMD=$(sed -E 's/^.*Shell command: *//' $HOME/s29_builder_cmd.txt)
echo "$CMD" | cut -c1-80          # must start with: python /
BIN=$(echo "$CMD" | sed -E 's#.*python +([^ ]+)/build_cohort_quantile_reference.py.*#\1#')
CS=$(echo "$CMD" | sed -E 's#.*--chrom-sizes +([^ ]+).*#\1#')
echo "BIN=$BIN"; echo "CS=$CS"; ls "$BIN"/bearing_swap_pvalue.py "$CS"
# the floor wrapper: the copy committed to the repo if there is one, else $HOME
WRAP=$(ls $REPO/build_match_reference_floor.py $REPO/*/build_match_reference_floor.py $HOME/build_match_reference_floor.py 2>/dev/null | head -1)
echo "WRAP=$WRAP"                  # STOP if empty

# ---- helper used by A and B: a run folder with sheet and blacklist ----------
# (same steps as block 1 of indep_full_run_runsheet_2026-12-09.sh)
prep() {  # $1 = run folder
  env -u PYTHONPATH snakemake -s Snakefile --configfile "$BASE" --rerun-triggers mtime \
    --cores 1 "$PWD/$1/samples.bearing.tsv" --config score_mode=independent outdir=$1
  cp -rpL results_prior1_n100_l1/blacklist "$1"/
  touch "$1"/blacklist/detected_blacklist.bed; sleep 1
  touch "$1"/blacklist/detected_merged.bed; sleep 1; touch "$1"/blacklist/merged_blacklist.bed
}

# ================================================================= VARIANT A
# ---- block 1: per-contrast jobs (one sbatch per contrast) -------------------
# Each job: (1) reference from the four samples of the contrast, (2) score those four
# samples with it, (3) swap-null p-values by hand (the pipeline's pvalue rule needs all ten
# samples, so it is not used here). The reference is written AFTER sheet and blacklist, so
# it is newer than its inputs and snakemake does not rebuild it over all ten samples.
for C in DN_vs_EbKO DN_vs_DP DN_vs_ProB DN_vs_S3T3; do
  A=${C%%_vs_*}; B=${C##*_vs_}; D=results_indep_A_$C
  prep $D
  # four-row sheet: header + the rows whose condition is A or B
  awk -F'\t' -v a=$A -v b=$B 'NR==1{for(i=1;i<=NF;i++) if($i=="condition") c=i; print; next}
       $c==a || $c==b' $D/samples.bearing.tsv > $D/samples4.tsv
  echo "$C: $(($(wc -l < $D/samples4.tsv)-1)) samples in the four-row sheet (expected 4)"
  BUILD=$(echo "$CMD" | sed -E "s#--sheet +[^ ]+#--sheet $PWD/$D/samples4.tsv#; s#--out +[^ ]+#--out $PWD/$D/cohort_match_reference.npz#; s#--jobs +[0-9]+#--jobs 4#")
  S=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="sample") c=i; next}{printf "%s ", $c}' $D/samples4.tsv)
  SA=$(awk -F'\t' -v a=$A 'NR==1{for(i=1;i<=NF;i++){if($i=="sample")s=i; if($i=="condition")c=i}; next} $c==a{printf "%s ", $s}' $D/samples4.tsv)
  SB=$(awk -F'\t' -v b=$B 'NR==1{for(i=1;i<=NF;i++){if($i=="sample")s=i; if($i=="condition")c=i}; next} $c==b{printf "%s ", $s}' $D/samples4.tsv)
  T=""; for x in $S; do T="$T $PWD/$D/$x.qcat.bgz"; done
  QA=""; for x in $SA; do QA="$QA $PWD/$D/$x.qcat.bgz"; done
  QB=""; for x in $SB; do QB="$QB $PWD/$D/$x.qcat.bgz"; done
  cat > $D/run_A.sh <<JOB
#!/usr/bin/env bash
set -euo pipefail
cd $PWD
$BUILD
env -u PYTHONPATH snakemake -s Snakefile --configfile $BASE --rerun-triggers mtime --cores 4 $T --config score_mode=independent outdir=$D
mkdir -p $D/pvalue
python $BIN/bearing_swap_pvalue.py --a-qcat $QA --b-qcat $QB --out-prefix $D/pvalue/diff_$C --chrom-sizes $CS --chroms '^chr[0-9]+\$' --strata 10 --fdr 0.05 --sig-bed $D/pvalue/diff_$C.sig.bed
JOB
  echo "---- $D/run_A.sh"; cat $D/run_A.sh
done
# READ the four run_A.sh files: the builder line must name samples4.tsv and the run
# folder's own npz; the snakemake line must list four qcats; --a-qcat and --b-qcat two each.

# ---- block 1b: dry run of the scoring step for one contrast -----------------
D=results_indep_A_DN_vs_EbKO
touch $D/cohort_match_reference.npz    # placeholder so the dry run can resolve the input
env -u PYTHONPATH snakemake -s Snakefile --configfile "$BASE" --rerun-triggers mtime -n \
  "$PWD/$D/DN_rep1.qcat.bgz" --config score_mode=independent outdir=$D | awk '/^Job stats:/{f=1} f{print} f&&/^total/{exit}'
rm $D/cohort_match_reference.npz
# expected: score_sample 1 (plus at most seg / helper jobs), and NO cohort_match_reference
# and NO blacklist job. STOP and paste if it lists more.

# ---- block 1c: submit variant A ---------------------------------------------
for C in DN_vs_EbKO DN_vs_DP DN_vs_ProB DN_vs_S3T3; do
  sbatch -p defq,dbhiq -c 4 --mem=96G -t 12:00:00 -J s29A_$C -o results_indep_A_$C/run_A.%j.log results_indep_A_$C/run_A.sh
done

# ================================================================= VARIANT B
# ---- block 3: reference with a floor, all ten samples -----------------------
# Floors, panel order ATAC, RNA +, RNA -, CTCF, Cohesin, H3K27ac. Each is the smallest
# threshold of the samples that did NOT set k in results_indep_swap, rounded down: bins
# below it were dropped in nine of ten samples anyway. This is a choice; change it here.
FLOORS=0.004,0.003,0.0039,0.02,0.04,0.0075
D=results_indep_B_floor
prep $D
BUILDB=$(echo "$CMD" | sed -E "s#^ *python +[^ ]+#python $WRAP $BIN $FLOORS#; s#--sheet +[^ ]+#--sheet $PWD/$D/samples.bearing.tsv#; s#--out +[^ ]+#--out $PWD/$D/cohort_match_reference.npz#")
echo "$BUILDB"
# expected: python <WRAP> <BIN> <FLOORS> --match-sparsity
#   --sheet .../results_indep_B_floor/samples.bearing.tsv ... --out .../results_indep_B_floor/...npz
sbatch -p defq,dbhiq -c 2 --mem=96G -t 24:00:00 -J s29B_ref -o $D/ref.%j.log --wrap "cd $PWD && $BUILDB"
# serial scan of ten samples: a few hours. When it is done:
column -t -s$'\t' $D/cohort_match_reference.match_stats.tsv | head -70

# ---- block 4: score and test with the floored reference (after block 3) -----
D=results_indep_B_floor
TARGETS="$PWD/$D/pvalue.done"
env -u PYTHONPATH snakemake -s Snakefile --configfile "$BASE" --rerun-triggers mtime -n $TARGETS \
  --config score_mode=independent outdir=$D | awk '/^Job stats:/{f=1} f{print} f&&/^total/{exit}'
# expected: score_sample 10, score 1, score_provenance 1, compare 1, pvalue_diff_one 10,
# pvalue_diff 1 = 24, and NO cohort_match_reference job. STOP and paste if it is listed:
# then the reference would be rebuilt without the floor.
env -u PYTHONPATH snakemake -s Snakefile --configfile "$BASE" --rerun-triggers mtime \
  --profile profiles/slurm --keep-going $TARGETS --config score_mode=independent outdir=$D

# ================================================================= READOUT
# ---- block 5: paste when A and B are done ------------------------------------
for D in results_indep_swap results_indep_A_DN_vs_EbKO results_indep_A_DN_vs_DP \
         results_indep_A_DN_vs_ProB results_indep_A_DN_vs_S3T3 results_indep_B_floor; do
  echo "################ $D"
  [ -f $D/cohort_match_reference.match_stats.tsv ] && \
    awk -F'\t' 'NR==1 || !seen[$2]++ {print $2"\tmatched_k="$6"\tcofactor="$7}' $D/cohort_match_reference.match_stats.tsv
  for f in $D/pvalue/diff_DN_vs_*.swap_summary.txt; do echo "## $f"; sed -n 5,7p "$f"; done
  f=$D/pvalue/diff_DN_vs_EbKO.stats.tsv
  [ -f $f ] && echo "Tcrb window calls: $(awk -F'\t' 'NR>1 && $10==1 && $1=="chr6" && $2>=41500000 && $3<=41562000' $f | wc -l)"
done
column -t -s$'\t' results_indep_B_floor/cohort_match_reference.match_stats.tsv
