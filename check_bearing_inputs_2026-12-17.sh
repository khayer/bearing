#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : check_bearing_inputs_2026-12-17.sh
# Version  : 1.0.0
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-17
# Purpose  : After sample names / results changed in the CUT&RUN pipeline:
#            check that every BigWig of the BEARING sample sheet still
#            resolves, where it points, and whether it is newer than the
#            production qcat that was scored from it.
# Notes    : READ-ONLY. Creates, changes and deletes nothing.
# Usage    : bash check_bearing_inputs_2026-12-17.sh [days]   (default 14)
#            Override by environment: BASE, SHEET, BW, QDIR
# ----------------------------------------------------------------------
set -u
BASE=${BASE:-/mnt/isilon/bassing_lab/integration_paper/bearing}
SHEET=${SHEET:-$BASE/workflow/config/samples.tsv}
BW=${BW:-/mnt/isilon/bassing_lab/integration_paper/bigwigs}
QDIR=${QDIR:-$BASE/workflow/results_prior1_n100}
DAYS=${1:-14}
SRCS=(/mnt/isilon/bassing_lab/projects/oltz_bassing_chip_seq/data/endpoints/05vis_RPGC
      /mnt/isilon/bassing_lab/projects/oltz_bassing_chip_seq_single/data/endpoints/05vis_RPGC)

[ -f "$SHEET" ] || { echo "sample sheet not found: $SHEET"; exit 1; }

echo "== 1. BigWigs of the sample sheet ($SHEET) =="
echo "status / sample / file / modified / bytes / link target"
awk -F'\t' '
  /^#/ || !NF {next}
  !h {for (i = 1; i <= NF; i++) {if ($i == "sample") s = i; if ($i == "bw") b = i}; h = 1; next}
  s && b && $s != "" && $b != "" {n = split($b, a, ","); for (i = 1; i <= n; i++) print $s "\t" a[i]}
' "$SHEET" > "${TMPDIR:-/tmp}/bearing_bw_list.$$"

n_all=0; n_bad=0; n_new=0
while IFS=$'\t' read -r s p; do
  p=$(echo "$p" | tr -d ' \r')
  case "$p" in /*) f=$p ;; *) f=$BASE/$p ;; esac
  q=$QDIR/$s.qcat.bgz
  tgt="-"; [ -L "$f" ] && tgt=$(readlink "$f")
  mt="-"; sz="-"
  if [ -L "$f" ] && [ ! -e "$f" ]; then st=DANGLING; n_bad=$((n_bad + 1))
  elif [ ! -e "$f" ]; then st=MISSING; n_bad=$((n_bad + 1))
  else
    mt=$(date -d "@$(stat -L -c %Y "$f")" +%Y-%m-%d)
    sz=$(stat -L -c %s "$f")
    if [ ! -e "$q" ]; then st=ok_no_qcat
    elif [ "$(stat -L -c %Y "$f")" -gt "$(stat -L -c %Y "$q")" ]; then st=NEWER_THAN_QCAT; n_new=$((n_new + 1))
    else st=ok; fi
  fi
  n_all=$((n_all + 1))
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$st" "$s" "$(basename "$f")" "$mt" "$sz" "$tgt"
done < "${TMPDIR:-/tmp}/bearing_bw_list.$$"
rm -f "${TMPDIR:-/tmp}/bearing_bw_list.$$"
echo "sheet BigWigs: $n_all   missing or dangling: $n_bad   newer than the qcat: $n_new"
echo "(qcats compared: $QDIR/<sample>.qcat.bgz)"

echo
echo "== 2. dangling links anywhere under $BW =="
find "$BW" -xtype l 2>/dev/null | while read -r l; do echo "$l -> $(readlink "$l")"; done
echo "count: $(find "$BW" -xtype l 2>/dev/null | wc -l)"

echo
echo "== 3. BigWigs under $BW changed in the last $DAYS days (links followed) =="
find -L "$BW" -name '*.bw' -mtime "-$DAYS" -printf '%TY-%Tm-%Td\t%s\t%p\n' 2>/dev/null | sort
echo "count: $(find -L "$BW" -name '*.bw' -mtime "-$DAYS" 2>/dev/null | wc -l)"

echo
echo "== 4. newest entries of the ChIP / CUT&RUN coverage folders =="
for S in "${SRCS[@]}"; do
  echo "-- $S"
  if [ -d "$S" ]; then ls -lt --time-style=long-iso "$S" | head -n 15; else echo "not found"; fi
done

echo
echo "== 5. sample sheet: last change, and git state of the config folder =="
ls -l --time-style=long-iso "$SHEET"
( cd "$BASE" && git status --short workflow/config 2>/dev/null )
