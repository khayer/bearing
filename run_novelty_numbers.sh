#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : run_novelty_numbers.sh
# Version  : 1.0.0
# Date     : 2026-12-01
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Collects every number the biological claims of the BEARING manuscript need,
# per cell type, into one log and one tarball.  Read-only on the results.
#
# Run from workflow/ in the bearing environment, with novelty_numbers.py,
# rc_shares.py and junctions_from_sam.py in the same directory as this file:
#
#   bash /path/to/run_novelty_numbers.sh [PRODUCTION_DIR] [QNORM_DIR]
#
# Defaults: results_prior1_n100_l1 and results_prior1_n100_l1_qnorm.
# Optional, set before calling if you have them:
#   RNA_BAMS="DN=/path/DN.bam DP=/path/DP.bam"       splice-junction check
#   EXTRA_BW="C3KO_fwd=/path/a.bw C3KO_rev=/path/b.bw" extra RNA tracks
# Then send back novelty_numbers_<stamp>.tgz (or paste the .log).
# ASCII-only source.
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROD="${1:-results_prior1_n100_l1}"
QN="${2:-results_prior1_n100_l1_qnorm}"
STAMP="$(date +%Y%m%d_%H%M)"
LOG="novelty_numbers_${STAMP}.log"
TAB="novelty_tables_${STAMP}"
GTF="resources/gencode.vM23.annotation_modified_overlaps_removed_sorted.gtf"
CBE="../annotations/cbe_mm10.bed"

show () {   # print a TSV if it exists, trimmed to a readable width
  for f in "$@"; do
    if [ -f "$f" ]; then
      echo; echo "----- $f"; column -t -s$'\t' "$f" | cut -c1-240 | head -"${MAXROWS:-80}"
    fi
  done
}

{
echo "##### run_novelty_numbers.sh  $(date)   PROD=$PROD  QNORM=$QN"

echo; echo "################ PART 1  inputs: signal, insulation, contacts, compartments"
EXTRA=()
for x in ${EXTRA_BW:-}; do EXTRA+=(--extra-bw "$x"); done
python "$HERE/novelty_numbers.py" --sheet config/samples.tsv --gtf "$GTF" --cbe "$CBE" \
    --tsv-dir "$TAB" "${EXTRA[@]}"

echo; echo "################ PART 2  BEARING differential in five windows, every DN comparison"
REG="$TAB/windows.tsv"; mkdir -p "$TAB"
printf 'dj_rc\tchr6:41500000-41551500\nattribution_103\tchr6:41500000-41567200\nTrbv31_to_Ephb6\tchr6:41566000-41602600\nEphb6_gene\tchr6:41605482-41620509\nVb_cluster\tchr6:41040000-41290000\n' > "$REG"
for R in "$PROD" "$QN"; do
  for f in "$R"/pvalue/diff_DN_vs_*.stats.tsv; do
    [ -f "$f" ] || continue
    echo; echo "=============== $f"
    python "$HERE/rc_shares.py" "$f" --regions "$REG"
  done
done

echo; echo "################ PART 3  blind rank of the recombination centre (EbKO, DP) and of the block (DP)"
for R in "$PROD" "$QN"; do
  for C in DN_vs_EbKO DN_vs_DP; do
    f="$R/pvalue/diff_${C}.stats.tsv"; [ -f "$f" ] || continue
    echo; echo "=============== $f   dj_rc"
    python "$HERE/rc_shares.py" "$f" --rank
  done
done
f="$PROD/pvalue/diff_DN_vs_DP.stats.tsv"
if [ -f "$f" ]; then
  echo; echo "=============== $f   Trbv31_to_Ephb6 block"
  python "$HERE/rc_shares.py" "$f" --start 41566000 --end 41602600 --rank
fi

echo; echo "################ PART 4  tables the pipeline has already written"
show "$PROD"/table_sources/regional_empirical_*.tsv "$PROD"/regional/consolidated_enrichment_*.tsv
show "$PROD"/hic/tcrb_isolation_OE_perm.contact_by_distance.tsv
show "$PROD"/hic/insulation_specificity/specificity_quantile.tsv
show "$PROD"/table_sources/tcrb_domain_decomp.per_region.tsv
MAXROWS=40 show "$PROD"/hic/tcrb_tad_25000*.tsv "$PROD"/hic/tcrb_compartment_100000*.tsv \
                "$PROD"/hic/tcrb_compartment_500000*.tsv
if [ -f "$PROD/regional/elemclass_consolidated.tsv" ]; then
  echo; echo "----- $PROD/regional/elemclass_consolidated.tsv (header and lncRNA / C-beta rows)"
  { head -1 "$PROD/regional/elemclass_consolidated.tsv"
    grep -i 'lnc\|Cb1\|Cb2\|Trbc' "$PROD/regional/elemclass_consolidated.tsv"; } \
    | column -t -s$'\t' | cut -c1-240
fi
echo; echo "result directories with Hi-C output, in case the names above differ:"
ls -d results*/hic 2>/dev/null

if [ -n "${RNA_BAMS:-}" ]; then
  echo; echo "################ PART 5  splice junctions between the block and Ephb6"
  for kv in $RNA_BAMS; do
    lab="${kv%%=*}"; bam="${kv#*=}"
    echo; echo "=============== $lab  $bam"
    samtools view "$bam" chr6:41560000-41625000 | python "$HERE/junctions_from_sam.py"
  done
else
  echo; echo "PART 5 skipped: set RNA_BAMS=\"DN=/path/DN.bam DP=/path/DP.bam\" to run the junction check"
fi
} 2>&1 | tee "$LOG"

tar czf "novelty_numbers_${STAMP}.tgz" "$LOG" "$TAB" 2>/dev/null
echo; echo "Wrote $LOG and novelty_numbers_${STAMP}.tgz"
