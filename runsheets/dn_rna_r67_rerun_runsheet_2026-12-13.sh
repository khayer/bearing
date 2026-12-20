#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : dn_rna_r67_rerun_runsheet_2026-12-13.sh
# Version  : 1.0.0  (blocks 0 and 1 only; the submit blocks are written
#            after block 0 is pasted back, because they need the config keys)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-13
# Purpose  : Full BEARING rerun with the DN RNA libraries R1_3 / R1_4
#            replaced by R1_6 / R1_7, into a NEW results folder. Nothing of
#            results_prior1_n100_l1 or results_indep_swap is touched.
# Decision : Nina, 2026-12-13. Rule, written before any result: R1_6 + R1_7
#            are the only two Rag1-/- DN libraries from one sequencing batch
#            (batch 8, lab sheet RNA_seq), and their non-zero coverage is like
#            five of the other six R1 libraries; R1_3 (batch 3) covers 1.5 to
#            1.9 times more of chr6 than any other (readout:
#            claude/s30_r1_rna_libraries_readout_2026-12-13.md).
# What the rerun tests, fixed BEFORE it is read:
#   (1) Reproducibility: the eight samples that do not change (EbKO, DP, ProB,
#       S3T3) must give the same per-sample scores as production, and the six
#       contrasts without DN the same called bins (the permutations are seeded).
#   (2) Robustness: in DN vs EbKO the recombination-center window DJ_RC
#       (chr6:41,500,000-41,551,500) is still the best-ranked region and
#       RNA-led.
#   (3) Every other DN number is reported as it comes out, also if it moves.
#   Adopting the new run for thesis / manuscript is a separate decision after
#   the comparison is read.
# Rules    : no git pull / git am while jobs use the checkout; new folders
#            only. Paste the blocks one at a time. ASCII only.
# ----------------------------------------------------------------------

# ---- block 0: what the production config says (paste the output) ----------
REPO=/mnt/isilon/bassing_lab/integration_paper/bearing
cd "$REPO/workflow" || echo "STOP: cd failed"
squeue --me
git -C "$REPO" status --short | head; git -C "$REPO" log --oneline -1
BASE=config/config_results_prior1_n100_l1.generated.yaml
ls -l "$BASE" config/samples.tsv run_cluster_l1.sh
grep -v '^ *#' "$BASE" | grep -v '^ *$'
sed -n '2,/^# ASCII-only/p' run_cluster_l1.sh | head -60
head -1 config/samples.tsv | tr '\t' '\n' | cat -n
grep -n "R1_3\|R1_4" config/samples.tsv | cut -c1-400
grep -rn "R1_3\|R1_4" config/*.tsv config/*.yaml Snakefile 2>/dev/null | cut -c1-160 | head -20
ls ../../bigwigs/RNA-seq/R1_6_fwd_no_bl_CPM.bw ../../bigwigs/RNA-seq/R1_6_rev_no_bl_CPM.bw \
   ../../bigwigs/RNA-seq/R1_7_fwd_no_bl_CPM.bw ../../bigwigs/RNA-seq/R1_7_rev_no_bl_CPM.bw
ls -d results_prior1_n100_l1 results_prior1_n100 results_indep_swap
ls results_prior1_n100_l1 | head -40
ls results_prior1_n100/*.qcat.bgz | head -12

# ---- block 1: the new sample sheet (paste the output) ----------------------
# Only the four RNA paths of the two DN rows change. The diff must show
# exactly two changed lines.
cd /mnt/isilon/bassing_lab/integration_paper/bearing/workflow || echo "STOP: cd failed"
NEW=config/samples_dn_r67.tsv
sed -e 's#RNA-seq/R1_3_#RNA-seq/R1_6_#g' -e 's#RNA-seq/R1_4_#RNA-seq/R1_7_#g' config/samples.tsv > "$NEW"
diff <(tr '\t,' '\n\n' < config/samples.tsv) <(tr '\t,' '\n\n' < "$NEW")
diff config/samples.tsv "$NEW" | grep -c '^<'
grep -c "R1_3\|R1_4" "$NEW"
# expected: four '<' / four '>' path lines (R1_3 fwd, rev -> R1_6; R1_4 fwd,
# rev -> R1_7), "2" changed rows, and "0" left-over R1_3 / R1_4 mentions.
# STOP and paste if it differs.
