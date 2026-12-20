#!/usr/bin/env bash
# ----------------------------------------------------------------------
# Title    : link_controls_2026-12-08.sh
# Version  : 1.1.0  (2026-12-08; 1.1.0: second source folder, the
#            single-end ChIP project with the public inputs)
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-08
# Purpose  : Put the IgG / input control BigWigs next to the other BEARING
#            BigWigs, as symbolic links in bigwigs/input_igg/.
#            Mode "all"  (default): link every IgG and input BigWig of the
#                         ChIP project folder (see the listing of
#                         2026-12-08), so any of them can be named in a sheet.
#            Mode "map":  link only the control_bw of the rows with use = yes
#                         in the controls map TSV.
# Notes    : Links, not copies (the files are 28 KB to 791 MB each). Existing
#            links are left alone. Nothing is deleted or overwritten.
# Usage    : bash link_controls_2026-12-08.sh            # all
#            bash link_controls_2026-12-08.sh map controls_map_draft_2026-12-08.tsv
# ----------------------------------------------------------------------
set -u
SRCS=(/mnt/isilon/bassing_lab/projects/oltz_bassing_chip_seq/data/endpoints/05vis_RPGC
      /mnt/isilon/bassing_lab/projects/oltz_bassing_chip_seq_single/data/endpoints/05vis_RPGC)
DEST=/mnt/isilon/bassing_lab/integration_paper/bigwigs/input_igg
MODE=${1:-all}
MAP=${2:-}

for S in "${SRCS[@]}"; do [ -d "$S" ] || { echo "source folder not found: $S"; exit 1; }; done
[ -d "$(dirname "$DEST")" ] || { echo "bigwigs folder not found: $(dirname "$DEST")"; exit 1; }
mkdir -p "$DEST"

link_one () {            # file name; searched in the source folders in order
  local f=$1 S hit=""
  for S in "${SRCS[@]}"; do
    if [ -e "$S/$f" ]; then hit="$S/$f"; break; fi
  done
  if [ -z "$hit" ]; then echo "MISSING in both source folders: $f"; return; fi
  if [ -e "$DEST/$f" ] || [ -L "$DEST/$f" ]; then echo "exists, left alone: $f"; return; fi
  ln -s "$hit" "$DEST/$f" && echo "linked: $f"
}

if [ "$MODE" = "all" ]; then
  for S in "${SRCS[@]}"; do
    for p in "$S"/*.bw; do
      f=$(basename "$p")
      case "$f" in
        *[Ii][Gg][Gg]*|*[Ii]nput*) link_one "$f" ;;
      esac
    done
  done
elif [ "$MODE" = "map" ]; then
  [ -f "$MAP" ] || { echo "map file not found: $MAP"; exit 1; }
  awk -F'\t' '!/^#/ && $1 != "sample" && $11 == "yes" && $4 != "" {print $4}' "$MAP" | sort -u |
  while read -r f; do link_one "$f"; done
else
  echo "unknown mode: $MODE (use all or map)"; exit 1
fi

echo
echo "$DEST now holds $(ls "$DEST" | wc -l) entries"
ls -la "$DEST" | head -n 8
