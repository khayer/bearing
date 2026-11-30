#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : bench_norm_matched_run_2026-11-30.sh
# Version  : 1.0.0
# Date     : 2026-11-30
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# M.15 normalisation benchmark (raw / detrend / quantile; AUROC / AP of the
# cis-deletion ground truth, flagged-bin counts, genome blocks) with V1P on
# the depth-matched Arima map. Unchanged hic/bench_normalization.py, called
# as rule hic_bench_normalization does. Two runs:
#   published : DN, DP, ProB, EbKO, S3T3, dV1P vs merged DN, with --expect
#               (control: must reproduce the published 85/88 numbers)
#   matched   : V1P (Arima_V1PRO_Rag1KO) vs DN Arima (DNAr) only; the EbKO
#               numbers stay those of the published run (same maps).
# The benchmark tables name the condition dV1P; copies with V1P are made.
# Writes only to workflow/results_v1p7ar_prior1_l1/hic/bench_norm_matched/.
# Interactive node (rule: 16 GB, <= 2 h). No git, no SLURM.
# USAGE (repo root):
#   srun -p defq,dbhiq --mem=16G -c 2 --time=2:00:00 --pty bash
#   module purge; conda activate bearing
#   bash bench_norm_matched_run_2026-11-30.sh 2>&1 | tee bench_norm_matched.log
#   -> paste the log
# ASCII only.
set -uo pipefail
REPO="$(pwd)"
OUT="$REPO/workflow/results_v1p7ar_prior1_l1/hic/bench_norm_matched"
TAD="$REPO/../../projects/HiC_V31_NT_allele/data/endpoints/HiC_explorer_mm10/07tad"
PY="$REPO/hic/bench_normalization.py"
REG="$REPO/annotations/insulation_benchmark_regions.tsv"
TGT="$REPO/annotations/insulation_benchmark_targets.tsv"
EXP="$REPO/paper/expected/insulation_bench_normalization.tsv"
mkdir -p "$OUT/published" "$OUT/matched"

echo "== inputs"
env -u PYTHONPATH python "$PY" --help 2>&1 | sed -n '1,25p'
for f in "$REG" "$TGT" "$EXP"; do echo "-- $f"; head -12 "$f"; done
grep -n "dV1P" "$REG" "$TGT" | head

# V1P-named copies for the matched run
sed 's/\bdV1P\b/V1P/g' "$REG" > "$OUT/matched/regions_V1P.tsv"
sed 's/\bdV1P\b/V1P/g' "$TGT" > "$OUT/matched/targets_V1P.tsv"

ins() { echo "$1=$TAD/merged_corrected_KR_$2_bs_25000_tad_score.bm"; }

echo; echo "== 1. published maps (control; --expect)"
env -u PYTHONPATH python "$PY" \
  --insul $(ins DN DN) $(ins DP DP) $(ins ProB ProB) $(ins EbKO EBKO) $(ins S3T3 s3T3) $(ins dV1P dV1P) \
  --reference DN --conditions DP,ProB,EbKO,S3T3,dV1P --norms raw,detrend,quantile \
  --regions "$REG" --targets "$TGT" --expect "$EXP" --out-dir "$OUT/published" 2>&1 | tail -40 \
  || echo "  published run FAILED"
ls "$TAD" | grep -iE "_(EBKO|EbKO|s3T3|S3T3|ProB|DP)_bs_25000_tad_score" | head

echo; echo "== 2. matched maps: V1P (Arima) vs DN Arima (DNAr)"
env -u PYTHONPATH python "$PY" \
  --insul $(ins DN DNAr) $(ins V1P Arima_V1PRO_Rag1KO) \
  --reference DN --conditions V1P --norms raw,detrend,quantile \
  --regions "$OUT/matched/regions_V1P.tsv" --targets "$OUT/matched/targets_V1P.tsv" \
  --out-dir "$OUT/matched" 2>&1 | tail -40 || echo "  matched run FAILED"

for d in published matched; do
  echo; echo "== $d outputs"
  for f in bench_summary.md bench_ranking.tsv bench_thresholds.tsv bench_blocks.tsv bench_regions.tsv bench_expect_check.tsv; do
    [ -e "$OUT/$d/$f" ] && { echo "-- $f"; cat "$OUT/$d/$f"; }
  done
done
