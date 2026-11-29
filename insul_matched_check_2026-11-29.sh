#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : insul_matched_check_2026-11-29.sh
# Version  : 1.0.0
# Date     : 2026-11-29
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Step 1 of option C (insulation benchmark on depth-matched maps):
# read-only look at how hic/insulation_specificity.py is called and which
# tad_score files it reads, so Claude can write the exact rerun command.
# Changes nothing, runs no analysis, no git, no SLURM.
# USAGE (repo root):  bash insul_matched_check_2026-11-29.sh 2>&1 | tee insul_check.log
# ASCII only.
set -uo pipefail
REPO="$(pwd)"
echo "== 1. script + help"
ls -la "$REPO"/hic/insulation_specificity.py "$REPO"/hic/bench_normalization.py 2>&1
grep -n "^# *Version\|^__version__\|Version:" "$REPO"/hic/insulation_specificity.py | head -3
env -u PYTHONPATH python "$REPO"/hic/insulation_specificity.py --help 2>&1 | head -80

echo; echo "== 2. Snakemake rule(s) that run it"
grep -rln "insulation_specificity" "$REPO"/workflow/Snakefile "$REPO"/workflow/rules 2>/dev/null
for f in $(grep -rln "insulation_specificity" "$REPO"/workflow/Snakefile "$REPO"/workflow/rules 2>/dev/null); do
  echo "-- $f"
  grep -n -A40 "rule hic_insulation_specificity" "$f" | head -60
done

echo; echo "== 3. controls table header"
head -12 "$REPO"/annotations/insulation_controls.tsv

echo; echo "== 4. tad_score columns in the sample sheets (DN, dV1P, DNAr, Arima_V1PRO)"
for s in workflow/config/samples.tsv workflow/config/samples_v1p7ar.tsv; do
  echo "-- $s"
  awk -F'\t' '{for(i=1;i<=NF;i++) if($i ~ /tad_score/) print $1"\t"$2"\tcol"i"\t"$i}' "$REPO/$s" | head -20
done

echo; echo "== 5. the four 25 kb tad_score files (exist? first lines)"
TAD="$REPO/../../projects/HiC_V31_NT_allele/data/endpoints/HiC_explorer_mm10/07tad"
for n in DN dV1P DNAr Arima_V1PRO_Rag1KO; do
  f="$TAD/merged_corrected_KR_${n}_bs_25000_tad_score.bm"
  if [ -e "$f" ]; then echo "ok  $f ($(wc -l < "$f") lines)"; head -3 "$f" | cut -c1-200
  else echo "MISSING $f"; fi
done
ls "$TAD" | grep -E "DNAr|Arima_V1PRO|dV1P|_DN_" | grep 25000 | head -20

echo; echo "== 6. published outputs (for comparison)"
ls -la "$REPO"/workflow/results_prior1_n100/hic/insulation_specificity/ 2>/dev/null | head -20
ls "$REPO"/paper/expected/insulation_specificity_quantile.tsv 2>/dev/null && head -5 "$REPO"/paper/expected/insulation_specificity_quantile.tsv
