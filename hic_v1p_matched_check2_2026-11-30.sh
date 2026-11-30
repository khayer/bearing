#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : hic_v1p_matched_check2_2026-11-30.sh
# Version  : 1.0.0
# Date     : 2026-11-30
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Step 1b for Fig 3A / 4A / S7A on the Arima V1P map. Read-only.
# What check 1 left open:
#   - how hic/tad_extension_analysis.py finds a condition's domain BED
#     (Fig 3A; rule hic_tad_extension passes condition names + --tad-dir)
#   - the arguments of hic/tcrb_contact_isolation.py (S7A) and the config
#     values it gets (contact_resolution, isolation_*)
#   - which conditions LYMPH5 holds (Fig 3B / Fig 4A grids)
#   - Arima_V1PRO_Rag1KO and DNAr have no 25 kb .cool next to the others:
#     is there one elsewhere (the 25 kb tad_score files were made from one)?
# Changes nothing, no analysis, no git, no SLURM.
# USAGE (repo root):  bash hic_v1p_matched_check2_2026-11-30.sh 2>&1 | tee hic_v1p_check2.log
# ASCII only.
set -uo pipefail
REPO="$(pwd)"
SNK="$REPO/workflow/Snakefile"
TADDIR="$REPO/../../projects/HiC_V31_NT_allele/data/endpoints/HiC_explorer_mm10/07tad"

echo "== 1. tad_extension_analysis.py: help + how it builds file names"
env -u PYTHONPATH python "$REPO/hic/tad_extension_analysis.py" --help 2>&1 | head -40
grep -n "glob\|domains\|_bs_\|format(\|% *(" "$REPO/hic/tad_extension_analysis.py" | head -25

echo; echo "== 2. tcrb_contact_isolation.py: help"
env -u PYTHONPATH python "$REPO/hic/tcrb_contact_isolation.py" --help 2>&1 | head -40

echo; echo "== 3. config values and LYMPH5"
grep -n "LYMPH5 *=" "$SNK"
for k in tad_dir tad_anchor tad_resolutions contact_resolution isolation_target isolation_window \
         isolation_max_distance isolation_perm_n features_bed; do
  grep -rn "^\s*$k:" "$REPO"/workflow/config/config*.yaml 2>/dev/null | head -3
done

echo; echo "== 4. domain BEDs for the four maps in the tad dir(s)"
for d in "$TADDIR" "$REPO/../tads"; do
  echo "-- $d"
  ls "$d" 2>/dev/null | grep -E "(Arima_V1PRO_Rag1KO|DNAr|dV1P|_DN)_bs_25000" | grep -v "chr[0-9]*\.bed" | head -20
done

echo; echo "== 5. any 25 kb (or 50/100 kb) cool for the Arima maps anywhere under the project dirs"
find "$REPO/.." "$REPO/../../projects/HiC_V31_NT_allele" -maxdepth 6 \
     \( -name "*Arima_V1PRO_Rag1KO*.cool" -o -name "*Arima_V1PRO_Rag1KO*.h5" -o -name "*Arima_V1PRO_Rag1KO*.mcool" \
        -o -name "*DNAr*.cool" -o -name "*DNAr*.h5" -o -name "*DNAr*.mcool" \) 2>/dev/null | head -40

echo; echo "== 6. are the corrected 5 kb / 10 kb Arima cools balanced in a 'weight' column or stored corrected?"
for f in "$REPO"/../hic_files/merged_corrected_KR_Arima_V1PRO_Rag1KO_bs_5000.cool "$REPO"/../hic_files/merged_corrected_KR_DN_bs_25000.cool; do
  echo "-- $f"; cooler info "$f" 2>/dev/null | head -20; cooler dump --header -t bins "$f" 2>/dev/null | head -2
done
