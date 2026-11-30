#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : hic_v1p_matched_check_2026-11-30.sh
# Version  : 1.0.0
# Date     : 2026-11-30
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Step 1 for re-rendering Figure 3A, Figure 4A and Supplementary Figure S7A
# with the depth-matched Arima V1P map (Arima_V1PRO_Rag1KO) instead of dV1P.
# Read-only: shows which Snakemake rules / scripts build
#   hic/tcrb_tad_25000*          (Fig 3A, TAD / insulation landscape)
#   hic/tcrb_isolation_OE_perm*  (Fig S7A, self-contact O/E + permutation)
#   the Fig 4A self-contact traces (O/E 1.93 for V1P in the legend)
# with which arguments, and which Arima V1P / DNAr Hi-C files exist.
# Changes nothing, no analysis, no git, no SLURM.
# USAGE (repo root):  bash hic_v1p_matched_check_2026-11-30.sh 2>&1 | tee hic_v1p_check.log
# ASCII only.
set -uo pipefail
REPO="$(pwd)"
SNK="$REPO/workflow/Snakefile"
OUT="$REPO/workflow/results_prior1_n100_l1"

echo "== 1. rules that write tcrb_tad_ / tcrb_isolation / self-contact / fig4 outputs"
for pat in tcrb_tad_ tcrb_isolation isolation_OE self_contact selfcontact fig4 fig3 anchor_tad oe_contact; do
  grep -n "$pat" "$SNK" "$REPO"/workflow/rules/*.smk 2>/dev/null | head -8
done
for r in $(grep -o "^rule [A-Za-z0-9_]*" "$SNK" | awk '{print $2}' | grep -iE "tad|isolat|self|oe_|anchor|fig3|fig4"); do
  echo "-- rule $r"
  awk -v r="rule $r:" '$0 ~ "^"r {p=1} p && /^rule / && $0 !~ "^"r {exit} p' "$SNK" | head -45
done

echo; echo "== 2. how the Hi-C conditions are chosen (HIC, REF, hic_arg)"
grep -n "^HIC\b\|^HIC *=\|def hic_arg\|HAS_HIC *=" "$SNK" | head
n=$(grep -n "def hic_arg" "$SNK" | head -1 | cut -d: -f1); [ -n "$n" ] && sed -n "${n},$((n+25))p" "$SNK"

echo; echo "== 3. the dV1P / DN Hi-C rows of the main sheet (all columns)"
grep -nE "^(DN_rep1|dV1P_hic)" "$REPO/workflow/config/samples.tsv" | tr '\t' '|'
head -1 "$REPO/workflow/config/samples.tsv" | tr '\t' '|'

echo; echo "== 4. existing outputs (Fig 3A / S7A / 4A) and their age"
ls -la "$OUT"/hic/tcrb_tad_25000* "$OUT"/hic/tcrb_isolation_OE_perm* 2>/dev/null | head -20
ls "$OUT"/hic/ | head -60
ls "$OUT"/paper_figures/ 2>/dev/null | grep -iE "fig3|fig4|s7|isol|self|tad" | head

echo; echo "== 5. Arima V1P and DNAr Hi-C files (cool / tad_score / pca1 / loops)"
D="$REPO/../hic_files"; T="$REPO/../../projects/HiC_V31_NT_allele/data/endpoints/HiC_explorer_mm10/07tad"
C="$REPO/../comp"
for n in Arima_V1PRO_Rag1KO DNAr dV1P DN; do
  echo "-- $n"
  ls "$D"/merged_corrected_KR_${n}_bs_*.cool 2>/dev/null | sed 's/.*bs_/  cool bs_/' | tr '\n' ' '; echo
  ls "$T"/merged_corrected_KR_${n}_bs_*_tad_score.bm 2>/dev/null | sed 's/.*bs_/  tad bs_/' | tr '\n' ' '; echo
  ls "$C"/merged_corrected_KR_${n}_bs_*_pca1.bw 2>/dev/null | sed 's/.*bs_/  pca1 bs_/' | tr '\n' ' '; echo
done

echo; echo "== 6. valid-contact counts (depth): cooler info sum / nnz at 25 kb"
for n in DN DP EBKO ProB s3T3 dV1P DNAr Arima_V1PRO_Rag1KO; do
  f="$D/merged_corrected_KR_${n}_bs_25000.cool"
  [ -e "$f" ] && printf "%-22s %s\n" "$n" "$(cooler info "$f" 2>/dev/null | grep -E '"(nnz|sum)"' | tr -d ' \n')"
done
