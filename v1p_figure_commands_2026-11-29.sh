#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : v1p_figure_commands_2026-11-29.sh
# Version  : 1.0.1 (1.0.1: bigwig paths split at commas; p/q columns named)
# Date     : 2026-11-29
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# V1P figure (C7 item 8) from results_v1p7ar_prior1_l1, interactive node,
# nothing submitted to SLURM, no git. Read-only on the results folder
# except the new folder figs_v1p/.
#
# USAGE (repository root; put make_v1p_figure.py next to this script):
#   srun -p defq,dbhiq --mem=16G -c 2 --time=2:00:00 --pty bash
#   module purge; conda activate bearing
#   bash v1p_figure_commands_2026-11-29.sh check 2>&1 | tee v1p_fig_check.log   # inputs + stats header
#   bash v1p_figure_commands_2026-11-29.sh run   2>&1 | tee v1p_fig.log
#   -> upload workflow/results_v1p7ar_prior1_l1/figs_v1p.tgz + v1p_fig.log
# Expected in the log (readout 2026-11-05): 517,574 tested, 0 BH, Trbv1
# 125 / 116 p<0.05 / 125 DN-higher, min p 2.8e-6, min q 0.056, kl_7 98.4%;
# cis null 3 of 496 (p 0.00805), band 1 of 42 (p 0.0465).
# ASCII only.
set -uo pipefail
MODE="${1:-check}"
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(pwd)"
OUT="$REPO/workflow/results_v1p7ar_prior1_l1"
SHEET="$REPO/workflow/config/samples_v1p7ar.tsv"
STATS="$OUT/pvalue/diff_DN_vs_V1P.stats.tsv"
QCAT="$OUT/compare/diff_DN_vs_V1P.qcat.bgz"
REG="$REPO/annotations/tcrb_regions_v5.bed"
PY="$HERE/make_v1p_figure.py"
FIG="$OUT/figs_v1p"

[ -d "$OUT" ] || { echo "ERROR: $OUT not found - run from the repo root"; exit 1; }
CATS="$(ls "$OUT"/DN_rep1_cats.json 2>/dev/null || ls "$OUT"/*cats*.json 2>/dev/null | head -1)"
BWA="$(grep -o '[^[:space:],]*DNAr_bs_10000_RC_OE4C\.bw' "$SHEET" | sort -u | head -1)"
BWB="$(grep -o '[^[:space:],]*Arima_V1PRO_Rag1KO_bs_10000_RC_OE4C\.bw' "$SHEET" | sort -u | head -1)"
# sheet paths may be relative to workflow/
for v in BWA BWB; do
  p="${!v}"
  if [ -n "$p" ] && [ ! -e "$p" ] && [ -e "$REPO/workflow/$p" ]; then p="$REPO/workflow/$p"; fi
  [ -n "$p" ] && [ -e "$p" ] && p="$(readlink -f "$p")"
  printf -v "$v" '%s' "$p"
done

echo "== inputs"
for f in "$PY" "$STATS" "$QCAT" "$QCAT.tbi" "$REG" "$CATS" "$BWA" "$BWB"; do
  if [ -n "$f" ] && [ -e "$f" ]; then echo "  ok      $f"; else echo "  MISSING '$f'"; fi
done
echo "== stats header (column numbers)"
head -1 "$STATS" | tr '\t' '\n' | cat -n
echo "== categories"; cat "$CATS"; echo
echo "== test regions"; cat "$REG"
python -c "import pyBigWig, pysam, matplotlib, pandas; print('python modules ok')"
echo "== direction values in the stats table (first 200k rows)"
head -200000 "$STATS" | cut -f11 | sort | uniq -c

[ "$MODE" = "run" ] || { echo; echo "check only - paste this log, then run with 'run'"; exit 0; }

mkdir -p "$FIG"
python "$PY" --stats "$STATS" --diff-qcat "$QCAT" --cat 7 --categories "$CATS" \
  --bw-a "$BWA" --bw-b "$BWB" --regions "$REG" --focus Trbv1 \
  --zoom chr6:40700000-41700000 --reach chr6:35000000-48000000 --viewpoint 41530000 \
  --p-col pval --q-col pval_adj_bh --dir-col direction \
  --label-a DN --label-b V1P --out "$FIG/FigV1P_DN_vs_V1P_v1" || echo "  FIGURE FAILED"
echo "== cis-null table from the readout run (for comparison)"
cat "$OUT/table_sources/regional_4c_cis_null_tcrb_DN_vs_V1P.tsv" 2>/dev/null || echo "  (not found)"
( cd "$OUT" && tar czf figs_v1p.tgz figs_v1p ) && ls -lh "$OUT/figs_v1p.tgz"
echo "Upload: $OUT/figs_v1p.tgz and v1p_fig.log"
