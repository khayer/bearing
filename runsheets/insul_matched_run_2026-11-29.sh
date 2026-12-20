#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : insul_matched_run_2026-11-29.sh
# Version  : 1.0.0
# Date     : 2026-11-29
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Option C: insulation-specificity benchmark for V1P on the depth-matched
# Arima maps (DNAr vs Arima_V1PRO_Rag1KO), with the published pair
# (merged DN vs dV1P) rerun the same way as a control.
# Uses the unchanged hic/insulation_specificity.py 2.0.0. The percentile is
# computed within each condition's own genome, so a one-condition run gives
# the same V1P percentile as the full six-condition run (the control pair
# must reproduce the published 0.995 at Trbv1 under quantile).
# Writes only to workflow/results_v1p7ar_prior1_l1/hic/insulation_matched/.
# Interactive node, no SLURM, no git.
# USAGE (repo root):
#   srun -p defq,dbhiq --mem=16G -c 2 --time=2:00:00 --pty bash
#   module purge; conda activate bearing
#   bash insul_matched_run_2026-11-29.sh 2>&1 | tee insul_matched.log
#   -> paste insul_matched.log (upload the folder's Trbv1 PNGs if you want them in S13)
# ASCII only.
set -uo pipefail
REPO="$(pwd)"
TAD="$REPO/../../projects/HiC_V31_NT_allele/data/endpoints/HiC_explorer_mm10/07tad"
OUT="$REPO/workflow/results_v1p7ar_prior1_l1/hic/insulation_matched"
EL_IN="$REPO/annotations/insulation_controls.tsv"
PY="$REPO/hic/insulation_specificity.py"
mkdir -p "$OUT"
# same elements; Trbv1 target renamed to the condition label used here
sed 's/\tdV1P$/\tV1P/' "$EL_IN" > "$OUT/insulation_controls_V1P.tsv"
grep -n "Trbv1" "$OUT/insulation_controls_V1P.tsv"

declare -A REF=( [published]="merged_corrected_KR_DN_bs_25000_tad_score.bm"
                 [matched]="merged_corrected_KR_DNAr_bs_25000_tad_score.bm" )
declare -A CON=( [published]="merged_corrected_KR_dV1P_bs_25000_tad_score.bm"
                 [matched]="merged_corrected_KR_Arima_V1PRO_Rag1KO_bs_25000_tad_score.bm" )

for pair in published matched; do
  for f in "${REF[$pair]}" "${CON[$pair]}"; do
    [ -e "$TAD/$f" ] || { echo "MISSING $TAD/$f"; exit 1; }
  done
  echo; echo "== $pair: DN=${REF[$pair]}  V1P=${CON[$pair]}"
  echo "   autosomal 25 kb bins: DN $(grep -c -E '^chr([0-9]+)\s' "$TAD/${REF[$pair]}")  V1P $(grep -c -E '^chr([0-9]+)\s' "$TAD/${CON[$pair]}")"
  for norm in quantile raw detrend; do
    d="$OUT/$pair"; mkdir -p "$d"
    env -u PYTHONPATH python "$PY" \
      --insul DN="$TAD/${REF[$pair]}" V1P="$TAD/${CON[$pair]}" \
      --reference DN --conditions V1P --elements "$OUT/insulation_controls_V1P.tsv" \
      --norm "$norm" --out-dir "$d" \
      $( [ "$norm" = quantile ] || echo --no-plots ) \
      > "$d/run_$norm.log" 2>&1 || { echo "  $norm FAILED:"; tail -20 "$d/run_$norm.log"; continue; }
    echo "-- $pair / $norm: specificity_$norm.tsv"
    cat "$d/specificity_$norm.tsv"
  done
done

echo; echo "== published table for comparison (V1P column = dV1P, six-condition run, quantile)"
grep -E "^(Trbv1|Actb|Sdha|Tbp|Emc7|Gapdh|Cd4|Cd8a|Col1a1|RC_Eb)\b" \
  "$REPO/paper/expected/insulation_specificity_quantile.tsv" | grep -w dV1P
ls -la "$OUT"/matched | head -30
