#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : v1p7ar_r67_rerun_runsheet_2026-12-27.sh
# Version  : 1.0.0
# Date     : 2026-12-27
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Rerun of the V1P seven-track run (DN vs V1P; manuscript Supp Fig S14,
# Table S6 panel B, Table S17 V1P columns; thesis 5.7.4) with the DN
# libraries of the new main run and the current code (read check, guard v2).
# Old run: config_v1p7ar_prior1_l1.yaml, sheet samples_v1p7ar.tsv, folder
# results_v1p7ar_prior1_l1 (NOT touched).
#
# What changes in the sheet, DN rows only (read from the repo copy 781d94f):
#   RNA   R1_3 -> R1_6 (DN_rep1), R1_4 -> R1_7 (DN_rep2), both strands
#   CTCF  DN_rep1 R1KO_CTCF0821CR_DN_1 -> HTS_S070_11_BR1_CTCF_DN1_B
#         DN_rep2 R1KO_CTCF0905CR_DN_2 -> R1KO_CTCF0821CR_DN_1
#         (the old V1P run already used 0821CR, as replicate 1, next to the
#          weak 0905CR; the new pair is the pair of the new main run)
# What does NOT change, on purpose - confirm (Nina / Craig):
#   H3K27ac of DN stays R1KO_H3K27ac_1116_rep1 / _1209_rep2. The main run
#   uses the 0727CR CUT&RUN pair, but the V1P H3K27ac libraries
#   (V1PKO_H3K27ac_1129_rep1 / _0820_rep2) are of the 1116 / 1209 kind, so
#   the V1P run was matched within platform. Changing it would mix platforms
#   inside the contrast. Rad21, NIPBL, the 4C RC track and all V1P rows stay.
# New: sheet config/samples_v1p7ar_r67.tsv, config
#   config/config_v1p7ar_r67_prior1_l1.yaml, folder results_v1p7ar_r67_prior1_l1.
# Scoring: untransformed (as the main "newlibs" run). Block 4 makes the
#   log-RNA variant; run it only if the production decision asks for it.
# Expectations, fixed before the run is read: the contact track still carries
#   nearly all of the summed differential in the Trbv1 window (old run:
#   98.4 percent; 116 of 125 bins); the V1P-vs-DN RNA and CTCF shares may move
#   because both DN tracks change. No prediction for the calibration.
# Rules: queue empty before block 2; new folder only; paste block by block.
# ASCII only.
# ----------------------------------------------------------------------

# ---- block 0: look (paste) -------------------------------------------------
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow" || echo "STOP: cd failed"
squeue --me -h | wc -l
git -C "$REPO" log --oneline -1; git -C "$REPO" status --short | head -5
grep -v "^#" config/samples_v1p7ar.tsv | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="bw") c=i} NR>1 && $1!=""{print $1; n=split($c,a,","); for(i=1;i<=n;i++) print "   " i " " a[i]}'
ls -d results_v1p7ar_r67_prior1_l1 2>&1 | head -1
ls -la results_v1p7ar_prior1_l1 | head -5; ls results_v1p7ar_prior1_l1/pvalue/*.stats.tsv
ls -t *v1p7ar*.log 2>/dev/null | head -3
df -h /mnt/isilon/bassing_lab | tail -1
# expected: 0 jobs; HEAD 781d94f or later, clean; DN rows as in the header
# above (R1_3 / R1_4, 0821CR / 0905CR); new folder does not exist.

# ---- block 1: write the sheet and the config (paste) ------------------------
cd "$REPO/workflow" || echo "STOP: cd failed"
S=config/samples_v1p7ar_r67.tsv; C=config/config_v1p7ar_r67_prior1_l1.yaml
[ -e "$S" ] || [ -e "$C" ] && echo "STOP: $S or $C already exists" || {
sed -e '/^DN_rep/ s#R1_3_fwd#R1_6_fwd#; /^DN_rep/ s#R1_3_rev#R1_6_rev#' \
    -e '/^DN_rep/ s#R1_4_fwd#R1_7_fwd#; /^DN_rep/ s#R1_4_rev#R1_7_rev#' \
    -e '/^DN_rep1/ s#CTCF/R1KO_CTCF0821CR_DN_1.bw#CTCF/HTS_S070_11_BR1_CTCF_DN1_B.bw#' \
    -e '/^DN_rep2/ s#CTCF/R1KO_CTCF0905CR_DN_2.bw#CTCF/R1KO_CTCF0821CR_DN_1.bw#' \
    config/samples_v1p7ar.tsv > "$S"
sed -e 's#^samples_sheet:.*#samples_sheet: "config/samples_v1p7ar_r67.tsv"#' \
    -e 's#^outdir:.*#outdir: "results_v1p7ar_r67_prior1_l1"#' \
    config/config_v1p7ar_prior1_l1.yaml > "$C"; }
diff <(tr ',\t' '\n\n' < config/samples_v1p7ar.tsv) <(tr ',\t' '\n\n' < "$S")
diff config/config_v1p7ar_prior1_l1.yaml "$C"
grep -c "R1_3\|R1_4\|0905CR" "$S"
for p in $(grep -v "^#" "$S" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="bw") c=i} NR>1{print $c}' | tr ',' '\n'); do
  [ -e "$REPO/$p" ] || echo "MISSING $p"; done; echo "path check done"
# expected: 6 lines out, 6 lines in (four RNA, two CTCF); config diff = the
# samples_sheet and outdir lines only; count 0; no MISSING line.

# ---- block 2: dry run (paste) ----------------------------------------------
cd "$REPO/workflow" || echo "STOP: cd failed"
snakemake -s Snakefile --configfile config/config_v1p7ar_r67_prior1_l1.yaml -n -p --rerun-triggers mtime > v1p7ar_r67_dryrun.log 2>&1
grep -E "^(total|score_sample|perm_sample_one|perm_diff_one|calibration_one|pvalue_diff_one)\s" v1p7ar_r67_dryrun.log
grep -c "results_v1p7ar_prior1_l1/\|results_dn_r67\|results_prior1" v1p7ar_r67_dryrun.log
tail -5 v1p7ar_r67_dryrun.log
# expected: 4 score_sample, 400 perm_sample_one, 100 perm_diff_one,
# 2 calibration_one, 1 pvalue_diff_one; 0 lines naming another results folder.
# STOP and paste if the dry run ends with an error.

# ---- block 3: submit, inside a screen session ------------------------------
screen -S v1p
# then, inside the screen:
conda activate bearing
cd /mnt/isilon/bassing_lab/integration_paper/bearing/workflow || echo "STOP: cd failed"
LOG=v1p7ar_r67_run_$(date +%Y%m%d_%H%M).log
snakemake -s Snakefile --configfile config/config_v1p7ar_r67_prior1_l1.yaml \
  --rerun-triggers mtime --profile profiles/slurm --keep-going 2>&1 | tee "$LOG"
# detach with Ctrl-A then D. No git pull / git am until it ends.
# first check after an hour:
#   grep "steps (" $LOG | tail -1; grep -c "Error in rule" $LOG

# ---- block 4: ONLY IF the log-RNA scoring is wanted for V1P as well ---------
cd /mnt/isilon/bassing_lab/integration_paper/bearing/workflow || echo "STOP: cd failed"
C2=config/config_v1p7ar_r67_prior1_l1_log1prna.yaml
[ -e "$C2" ] && echo "STOP: $C2 exists" || {
sed -e 's#^outdir:.*#outdir: "results_v1p7ar_r67_prior1_l1_log1prna"#' config/config_v1p7ar_r67_prior1_l1.yaml > "$C2"
echo "score_transform: log1p_rna" >> "$C2"; }
diff config/config_v1p7ar_r67_prior1_l1.yaml "$C2"
snakemake -s Snakefile --configfile "$C2" -n -p --rerun-triggers mtime > v1p7ar_r67_log1prna_dryrun.log 2>&1
grep -E "^(total|log_cofactors|score_sample|perm_sample_one)\s" v1p7ar_r67_log1prna_dryrun.log
grep -c "log1p-tracks" v1p7ar_r67_log1prna_dryrun.log
# expected: outdir and score_transform lines only; log_cofactors 1; the
# transform in every scoring command. The cofactors are then computed from
# the four samples of THIS sheet, not from the ten of the main run - say so
# when the two are compared. Submit as block 3 with this config and a
# log name v1p7ar_r67_log1prna_run_<date>.log.
