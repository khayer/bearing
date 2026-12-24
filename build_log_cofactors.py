#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : build_log_cofactors.py
# Version  : 1.0.0
# Date     : 2026-12-23
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
"""Cofactor table for bigwig_to_qcat.py --normalize-method log1p-tracks.

For every track chosen for the transform (by default the RNA tracks, found by
"rna" in the category name), c_i = the median of the NONZERO bin values of
that track, pooled over ALL samples of the sheet and all chromosomes of
--chrom-sizes. Bins are built and filled exactly as the scorer builds them
before normalisation (mean per bin, abs() of negative-strand tracks,
blacklisted bins set to 0). This is the definition of the cofactor of the
log1p_rna variant in dev/rna_dominance_diagnostic.py and of --transform
log1p_rna in benchmark/complementarity_benchmark.py, except that it pools the
whole sample sheet instead of the two conditions of one contrast, so every
sample and every permutation is scored with ONE cofactor per track.

A read error on any BigWig stops the script (exit 1): a cofactor built from a
partly read track would change every score of the run.

Output TSV (comment lines start with #):
  track_index  track  cofactor  transform  n_nonzero  n_samples
transform = 1 for the transformed tracks; the others carry cofactor NA and
are left unchanged by the scorer.

ASCII-only.
"""
import argparse
import datetime
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bigwig_to_qcat import (  # noqa: E402
    BIN_SIZE,
    NEGATIVE_STRAND_STATES,
    bins_for_chrom,
    bins_overlapping_blacklist,
    load_blacklist,
    load_categories_yaml,
    mean_signal_in_bins,
)
from build_cohort_quantile_reference import (  # noqa: E402
    read_chrom_sizes,
    read_sheet,
    state_names_from_categories,
)

VERSION = "1.0.0"


def pick_tracks(names, spec=None):
    """0-based indices of the tracks to transform: --tracks (1-based, comma
    separated) or every track whose name contains 'rna'."""
    if spec:
        idx = sorted({int(x) - 1 for x in str(spec).split(",") if x.strip()})
        bad = [i + 1 for i in idx if i < 0 or i >= len(names)]
        if bad:
            sys.exit("ERROR: --tracks %s outside 1..%d" % (bad, len(names)))
        return idx
    idx = [i for i, n in enumerate(names) if "rna" in str(n).lower()]
    if not idx:
        sys.exit("ERROR: no track name contains 'rna' (%s); pass --tracks" % names)
    return idx


def sample_nonzero(task):
    """Nonzero bin values (float32) of the chosen tracks of one sample:
    {track index: 1-D array}. Raises on any read error."""
    name, bw_paths, tracks, chrom_sizes, blacklist, neg_states, bin_size = task
    import pyBigWig
    out = {}
    for si in tracks:
        path = bw_paths[si]
        parts = []
        try:
            bw = pyBigWig.open(str(path))
        except Exception as e:
            raise RuntimeError("cannot open %s (%s, track %d): %s"
                               % (path, name, si + 1, e))
        try:
            listed = set(bw.chroms().keys())
            for chrom, clen in chrom_sizes.items():
                if chrom not in listed:
                    continue  # the scorer gives zeros there too
                bins = bins_for_chrom(clen, bin_size)
                if not bins:
                    continue
                try:
                    col = np.asarray(mean_signal_in_bins(bw, chrom, bins),
                                     dtype=np.float64)
                except Exception as e:
                    raise RuntimeError("read failed: %s %s (%s, track %d): %s"
                                       % (chrom, path, name, si + 1, e))
                if (si + 1) in neg_states:
                    col = np.abs(col)
                if blacklist:
                    bl = bins_overlapping_blacklist(bins, blacklist, chrom)
                    col = col.copy()
                    col[bl] = 0.0
                nz = col[col > 0]
                if nz.size:
                    parts.append(nz.astype(np.float32))
        finally:
            bw.close()
        out[si] = (np.concatenate(parts) if parts
                   else np.zeros(0, dtype=np.float32))
    print("  %s: %s" % (name, ", ".join("track %d %d nonzero bins"
                                        % (i + 1, out[i].size) for i in tracks)),
          file=sys.stderr)
    return out


def cofactors(per_sample, tracks, n_tracks):
    """(cofactor array with NaN for untransformed tracks, n_nonzero array)."""
    cof = np.full(n_tracks, np.nan)
    nnz = np.zeros(n_tracks, dtype=np.int64)
    for i in tracks:
        parts = [d[i] for d in per_sample if d[i].size]
        if not parts:
            sys.exit("ERROR: track %d has no nonzero bin in any sample" % (i + 1))
        v = np.concatenate(parts)
        cof[i] = float(np.median(v.astype(np.float64)))
        nnz[i] = v.size
    return cof, nnz


def write_table(path, names, cof, nnz, tracks, n_samples, header_lines):
    with open(path, "w") as fh:
        for h in header_lines:
            fh.write("# %s\n" % h)
        fh.write("track_index\ttrack\tcofactor\ttransform\tn_nonzero\tn_samples\n")
        for i, nm in enumerate(names):
            t = i in tracks
            fh.write("%d\t%s\t%s\t%d\t%d\t%d\n"
                     % (i + 1, nm, ("%.10g" % cof[i]) if t else "NA",
                        1 if t else 0, nnz[i] if t else 0, n_samples if t else 0))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", required=True,
                    help="BEARING sample sheet (sample<TAB>bw, BigWigs in track order).")
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--blacklist", default=None)
    ap.add_argument("--categories", required=True,
                    help="Category YAML of the run (track names, negative strands).")
    ap.add_argument("--tracks", default=None,
                    help="1-based tracks to transform, comma separated "
                         "(default: names containing 'rna').")
    ap.add_argument("--bin-size", type=int, default=BIN_SIZE)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--out", required=True, help="Output cofactor TSV.")
    a = ap.parse_args(argv)

    samples = read_sheet(a.sheet)
    if not samples:
        sys.exit("ERROR: no samples in %s" % a.sheet)
    n_tracks = len(samples[0][1])
    for nm, paths in samples:
        if len(paths) != n_tracks:
            sys.exit("ERROR: %s has %d tracks (expected %d)" % (nm, len(paths), n_tracks))
    cats = load_categories_yaml(a.categories)
    neg_states = set(cats[1]) if isinstance(cats, tuple) and len(cats) == 2 \
        else set(NEGATIVE_STRAND_STATES)
    names = state_names_from_categories(a.categories, n_tracks)
    tracks = pick_tracks(names, a.tracks)
    chrom_sizes = read_chrom_sizes(a.chrom_sizes)
    blacklist = load_blacklist(a.blacklist) if a.blacklist else None
    print("build_log_cofactors %s: %d samples, tracks %s, %d chromosomes"
          % (VERSION, len(samples), [names[i] for i in tracks], len(chrom_sizes)),
          file=sys.stderr)

    tasks = [(nm, p, tracks, chrom_sizes, blacklist, neg_states, a.bin_size)
             for nm, p in samples]
    if a.jobs > 1:
        with ProcessPoolExecutor(max_workers=a.jobs) as ex:
            per_sample = list(ex.map(sample_nonzero, tasks))
    else:
        per_sample = [sample_nonzero(t) for t in tasks]

    cof, nnz = cofactors(per_sample, tracks, n_tracks)
    hdr = ["build_log_cofactors.py %s, %s" % (VERSION, datetime.date.today().isoformat()),
           "sheet %s" % os.path.abspath(a.sheet),
           "samples %s" % ",".join(nm for nm, _ in samples),
           "chrom sizes %s; blacklist %s; bin size %d"
           % (os.path.abspath(a.chrom_sizes),
              os.path.abspath(a.blacklist) if a.blacklist else "none", a.bin_size),
           "cofactor = median nonzero bin value, pooled over all samples and chromosomes"]
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    write_table(a.out, names, cof, nnz, tracks, len(samples), hdr)
    for i in tracks:
        print("  %s: c = %.6g (%d nonzero bins)" % (names[i], cof[i], nnz[i]),
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except RuntimeError as e:
        sys.exit("ERROR: %s" % e)
