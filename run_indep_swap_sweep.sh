#!/usr/bin/env bash
# ----------------------------------------------------------------------
# File     : benchmark/run_indep_swap_sweep.sh
# Version  : 1.0.0
# Date     : 2026-12-09
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic, Fable 5.2), co-created
# ----------------------------------------------------------------------
# Synthetic benchmark of the independent-track scores with the swap null
# (complementarity_indep_swap.py) over RNA tail x depth x seed, then the
# pooled table and the B1-B3 check of
# claude/genomewide_bench_plan_2026-12-09.md.
# SIMULATED data only. One CPU, a few minutes, < 2 GB. No cluster needed.
# Usage (repository root):  bash benchmark/run_indep_swap_sweep.sh [OUTROOT]
#   QUIET=1 keeps every result off the screen (cells and summary are only
#   written to disk); read later with
#   python3 benchmark/complementarity_indep_swap.py --summarize OUTROOT
# ASCII only.
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
PY=${PYTHON:-python3}
OUTROOT=${1:-indep_swap_sweep}
TAILS=${TAILS:-"0 1.5"}
DEPTHS=${DEPTHS:-"2 8 32"}
SEEDS=${SEEDS:-"1 2 3"}
NPERMS=${NPERMS:-100}
LENGTH=${LENGTH:-20000000}
QUIET=${QUIET:-0}
mkdir -p "$OUTROOT"
for t in $TAILS; do
  for d in $DEPTHS; do
    for s in $SEEDS; do
      od="$OUTROOT/tail${t}_depth${d}_seed${s}"
      if [ -s "$od/arms_per_type.tsv" ]; then echo "[skip] $od"; continue; fi
      echo ">>> tail=$t depth=$d seed=$s"
      "$PY" "$REPO/benchmark/complementarity_indep_swap.py" --outdir "$od" \
          --rna-tail-sigma "$t" --depth "$d" --seed "$s" \
          --n-perms "$NPERMS" --length "$LENGTH" > "$od.log" 2>&1 \
        || { echo "FAILED: see $od.log" >&2; exit 1; }
    done
  done
done
if [ "$QUIET" = "1" ]; then
  echo "cells written under $OUTROOT (not summarised, QUIET=1)"
else
  "$PY" "$REPO/benchmark/complementarity_indep_swap.py" --summarize "$OUTROOT"
fi
