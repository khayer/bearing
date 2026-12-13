#!/usr/bin/env python3
# build_match_reference_floor.py
# Authors: Katharina E. Hayer (Nina) with Claude (Fable 5.2), co-created
# Version: 1.0   Date: 2026-12-13
# Purpose: S29 variant B - the sparsity-matched cohort reference of the independent scoring,
#   with a FLOOR on the signal: bins of a track below its floor do not count as signal in
#   any sample. k (bins kept per track) then becomes the smallest number of bins AT OR
#   ABOVE THE FLOOR in any sample, so no sample keeps its noise-level bins only because it
#   happens to be the sparsest library. Thresholds, value grids, shared distribution and
#   cofactor c all follow from the filtered values, so the reference stays consistent.
#   Nothing in the repository is changed: this wrapper imports
#   build_cohort_quantile_reference.py and filters what its _scan_one() returns.
# Usage:
#   python build_match_reference_floor.py BIN_DIR FLOORS <the builder's own arguments>
#     BIN_DIR  folder that holds build_cohort_quantile_reference.py
#     FLOORS   one number per track in panel order, comma separated,
#              e.g. 0.004,0.003,0.0039,0.02,0.04,0.0075
#   The builder arguments are passed through unchanged, except that --jobs is forced to 1
#   (a worker pool would import the unpatched module).
# ASCII only.

import importlib
import sys

import numpy as np


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__ or "usage: BIN_DIR FLOORS <builder arguments>")
    bin_dir, spec, rest = sys.argv[1], sys.argv[2], sys.argv[3:]
    floors = [float(x) for x in spec.split(",")]
    sys.path.insert(0, bin_dir)
    m = importlib.import_module("build_cohort_quantile_reference")
    for need in ("_scan_one", "main"):
        if not hasattr(m, need):
            sys.exit("STOP: build_cohort_quantile_reference.py has no %s(); paste this "
                     "line to Claude" % need)
    orig = m._scan_one

    def scan(task):
        vals = orig(task)
        if len(vals) != len(floors):
            sys.exit("STOP: %d tracks scanned but %d floors given" % (len(vals), len(floors)))
        out = []
        for v, f in zip(vals, floors):
            v = np.asarray(v)
            kept = v[v >= f]
            print("  floor %-8g kept %9d of %9d nonzero bins (%s)"
                  % (f, kept.size, v.size, task[0]), file=sys.stderr)
            out.append(kept)
        return out

    m._scan_one = scan
    args, skip = [], False
    for a in rest:
        if skip:
            skip = False
            continue
        if a == "--jobs":
            skip = True
            continue
        args.append(a)
    sys.argv = ["build_cohort_quantile_reference.py"] + args + ["--jobs", "1"]
    if "--match-sparsity" not in sys.argv:
        sys.exit("STOP: the builder arguments must contain --match-sparsity")
    m.main()


if __name__ == "__main__":
    main()
