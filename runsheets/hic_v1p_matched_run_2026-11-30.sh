#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : hic_v1p_matched_run_2026-11-30.sh
# Version  : 1.0.0
# Date     : 2026-11-30
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Fig 3A and Supp Fig S7A with the depth-matched Arima V1P map
# (Arima_V1PRO_Rag1KO) instead of dV1P; DNAr (DN, Arima only) added as the
# matched DN reference. Unchanged repo scripts:
#   Fig 3A : hic/tad_extension_analysis.py (25 kb domain BEDs, anchor
#            chr6:41550000; same call as rule hic_tad_extension)
#   S7A    : hic/tcrb_contact_isolation.py (same call as rule
#            hic_contact_isolation: target chr6:40850000-41600000, window
#            750 kb, max distance 6 Mb, 200 permutations; 10 kb cools as in
#            config contact_resolution) - the Fig 4A / S7A legend O/E values
#            (DN 1.71, DP 2.03, EbKO 1.61, V1P 1.93, Pro-B 1.36) come from
#            this table (+750 kb downstream window).
# Fig 4A itself (rule fig4a_self_contact_grid) uses LYMPH5 = DN, EbKO, DP,
# ProB, S3T3 - no V1P panel - so its image does not change.
# Writes only to workflow/results_v1p7ar_prior1_l1/hic/v1p_matched_fig3a_s7a/.
# Step "tad" runs here (seconds); step "iso" is submitted with sbatch
# (100 GB, up to 24 h, as the Snakemake rule). No git.
# USAGE (repo root, interactive node):
#   module purge; conda activate bearing
#   bash hic_v1p_matched_run_2026-11-30.sh tad 2>&1 | tee hic_v1p_tad.log
#   bash hic_v1p_matched_run_2026-11-30.sh iso 2>&1 | tee hic_v1p_iso_submit.log
#   (when the job ends) bash hic_v1p_matched_run_2026-11-30.sh collect 2>&1 | tee hic_v1p_collect.log
#   -> paste the logs, upload $OUT/v1p_matched_fig3a_s7a.tgz
# ASCII only.
set -uo pipefail
STEP="${1:-tad}"
REPO="$(pwd)"
OUT="$REPO/workflow/results_v1p7ar_prior1_l1/hic/v1p_matched_fig3a_s7a"
TADS="$(readlink -f "$REPO/../tads")"
HICF="$(readlink -f "$REPO/../hic_files")"
FEAT="$REPO/annotations/tcrb_extension_features.bed"
PUB="$REPO/workflow/results_prior1_n100_l1/hic"
mkdir -p "$OUT"
[ -d "$TADS" ] || { echo "ERROR: $TADS missing"; exit 1; }

if [ "$STEP" = "tad" ]; then
  # tad dir with every published file plus two renamed links:
  #   V1P      -> Arima_V1PRO_Rag1KO
  #   DNArima  -> DNAr
  T="$OUT/tads_links"; rm -rf "$T"; mkdir -p "$T"
  for f in "$TADS"/*; do ln -s "$f" "$T/$(basename "$f")"; done
  for pair in V1P:Arima_V1PRO_Rag1KO DNArima:DNAr; do
    new="${pair%%:*}"; old="${pair##*:}"
    for f in "$TADS"/merged_corrected_KR_${old}_bs_25000_domains.bed*; do
      [ -e "$f" ] && ln -s "$f" "$T/$(basename "$f" | sed "s/_KR_${old}_bs_/_KR_${new}_bs_/")"
    done
  done
  ls -la "$T" | grep -E "_KR_(V1P|DNArima|dV1P|DN|DP|ProB|EbKO|S3T3)_bs_25000_domains"
  echo "== published conditions (rule hic_tad_extension): HIC keys of samples.tsv"
  grep -o "merged_corrected_KR_[A-Za-z0-9_]*_bs_25000_domains.bed" <(ls "$TADS") | sort -u | head -20
  for set in "six:DN DP ProB EbKO S3T3 V1P" "seven:DN DP ProB EbKO S3T3 V1P DNArima" "published:DN DP ProB EbKO S3T3 dV1P"; do
    name="${set%%:*}"; conds="${set#*:}"
    echo; echo "== Fig 3A $name: $conds"
    env -u PYTHONPATH python "$REPO/hic/tad_extension_analysis.py" --tad-dir "$T" --resolution 25000 \
      --conditions $conds --anchor chr6:41550000 --features-bed "$FEAT" \
      --out-prefix "$OUT/tcrb_tad_25000_$name" --plot 2>&1 | tail -60 \
      || echo "  Fig 3A $name FAILED"
  done
  echo; echo "== check: published run (dV1P) must match $PUB/tcrb_tad_25000.anchor_tad.tsv"
  diff <(sort "$OUT/tcrb_tad_25000_published.anchor_tad.tsv") <(sort "$PUB/tcrb_tad_25000.anchor_tad.tsv") \
    && echo "  identical" || echo "  (differences above; the published run also had dV1CTCF)"
  for name in six seven; do
    echo "-- $name: anchor TAD and boundary alignment"
    cat "$OUT/tcrb_tad_25000_$name.anchor_tad.tsv"
    cat "$OUT/tcrb_tad_25000_$name.boundary_alignment.tsv"
  done
fi

if [ "$STEP" = "iso" ]; then
  for n in DN DP ProB EBKO s3T3 Arima_V1PRO_Rag1KO DNAr; do
    f="$HICF/merged_corrected_KR_${n}_bs_10000.cool"; [ -e "$f" ] && echo "ok $f" || echo "MISSING $f"
  done
  echo "== published call (for comparison):"
  cat "$REPO"/workflow/results_prior1_n100_l1/benchmarks/hic_contact_isolation.tsv 2>/dev/null
  grep -c . "$PUB/tcrb_isolation_OE_perm.contact_by_distance.tsv"
  cut -f1 "$PUB/tcrb_isolation_OE_perm.contact_by_distance.tsv" | sort | uniq -c
  sbatch -p defq,dbhiq --mem=100G -c 2 --time=24:00:00 -J iso_v1p -o "$OUT/iso_%j.log" --wrap \
    "module purge; source \$(conda info --base)/etc/profile.d/conda.sh; conda activate bearing; \
     env -u PYTHONPATH python $REPO/hic/tcrb_contact_isolation.py \
       --cool DN=$HICF/merged_corrected_KR_DN_bs_10000.cool DP=$HICF/merged_corrected_KR_DP_bs_10000.cool \
              EbKO=$HICF/merged_corrected_KR_EBKO_bs_10000.cool ProB=$HICF/merged_corrected_KR_ProB_bs_10000.cool \
              S3T3=$HICF/merged_corrected_KR_s3T3_bs_10000.cool \
              V1P=$HICF/merged_corrected_KR_Arima_V1PRO_Rag1KO_bs_10000.cool \
              DNArima=$HICF/merged_corrected_KR_DNAr_bs_10000.cool \
       --target chr6:40850000-41600000 --window-size 750000 --max-distance 6000000 --perm-n 200 \
       --out-prefix $OUT/tcrb_isolation_OE_perm_matched"
  squeue -u "$USER"
fi

if [ "$STEP" = "collect" ]; then
  tail -5 "$OUT"/iso_*.log
  M="$OUT/tcrb_isolation_OE_perm_matched.contact_by_distance.tsv"
  echo "== +750 kb downstream window (Fig 4A / S7A legend values), matched run vs published"
  for f in "$M" "$PUB/tcrb_isolation_OE_perm.contact_by_distance.tsv"; do
    echo "-- $f"
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; print "condition\tmean_contact\tnull_median\tnull_p95\tp_emp"; next}
      $h["distance_to_target_center"]==750000 && $h["side"]=="downstream"{
        print $h["condition"]"\t"$h["mean_contact"]"\t"$h["null_median"]"\t"$h["null_p95"]"\t"$h["p_emp"]}' "$f"
  done
  ( cd "$(dirname "$OUT")" && tar czf "$OUT.tgz" "$(basename "$OUT")" --exclude=tads_links ) && ls -lh "$OUT.tgz"
fi
