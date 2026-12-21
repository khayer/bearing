#!/usr/bin/env python3
"""Assert a freshly-written qcat has real content; exit non-zero if not.

Used as a post-write gate in the Snakefile perm rule so a permutation qcat that
comes out FULL SIZE but with zero bins above the score floor (the perm34/DP_rep1
failure: 84 MB, 0 usable bins) fails AT CREATION instead of being caught later
by the p-value step. On failure Snakemake deletes the bad output, so the empty
perm can never be recorded as complete.

Counts bins with (|score| in --diff mode) >= --min-signal, early-exiting at
--min-bins, so healthy files (millions of bins) confirm in a fraction of a
second. Mirrors bearing_pvalue.parse_qcat extraction. ASCII only.

  python assert_qcat_nonempty.py FILE.qcat.bgz --min-signal 0.5 [--min-bins 1000] [--diff]

With --reference OBSERVED.qcat.bgz (added 2026-12-20) it also checks that no
track is missing: for every chromosome and track in which the reference has at
least --ref-min-entries bins with a positive score, FILE must have at least
--min-track-frac of that number. A permutation shifts the tracks along the
chromosome; it cannot remove a track from a chromosome. In the runs of October
and December 2026 a few percent of the permutation files had whole tracks
missing (a failed BigWig read was filled with zeros) and still passed the
floor check above. The reference is the observed qcat of the same sample.
Version 2 (2026-12-21): only the main chromosomes are judged (not chrY, chrM
or contigs with an underscore in the name), a pair needs 2000 reference bins
(was 200) and the limit is 0.05 of the reference (was 0.2). Version 1 failed
about 680 healthy permutation files of one run on chrY, where a shifted track
can lose most of its few scored bins; the two real cases of that run (7 of
84,517 and 0 of 46,512 bins on chr16) are still caught.
"""
import argparse
import gzip
import json
import os
import sys


def gzip_intact(path, chunk=1 << 20):
    """Verify the gzip stream is complete by draining to the end (the CRC trailer
    is at the END, so a truncation after a healthy start is only visible on a full
    read). No parsing, just byte decompression. Returns (ok, err)."""
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(chunk):
                pass
        return True, None
    except Exception as e:
        return False, "%s: %s" % (type(e).__name__, e)


def count_above_floor(path, min_signal, min_bins, diff_mode):
    n = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            col = parts[3]
            if col.startswith("{"):
                pairs = json.loads(col).get("qcat", [])
            else:
                i = col.find("qcat:")
                if i < 0:
                    continue
                j = col.find(",raw:", i)
                payload = col[i + 5:j] if j >= 0 else col[i + 5:]
                pairs = json.loads(payload)
            score = sum(s for s, _ in pairs)
            s = abs(score) if diff_mode else score
            if s >= min_signal:
                n += 1
                if n >= min_bins:
                    return n
    return n


def _pairs(col):
    if col.startswith("{"):
        return json.loads(col).get("qcat", [])
    i = col.find("qcat:")
    if i < 0:
        return []
    j = col.find(",raw:", i)
    return json.loads(col[i + 5:j] if j >= 0 else col[i + 5:])


def track_counts(path, diff_mode=False):
    """{(chrom, track): number of bins in which the track has a positive score
    (non-zero in --diff mode)}."""
    counts = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            chrom = parts[0]
            for sc, tr in _pairs(parts[3]):
                if (sc != 0) if diff_mode else (sc > 0):
                    key = (chrom, tr)
                    counts[key] = counts.get(key, 0) + 1
    return counts


def judged(chrom, ignore):
    """Chromosomes the missing-track check looks at. Unplaced and alternate
    contigs (a name with an underscore, e.g. chrUn_JH584304, chr1_GL456210_random)
    and the names in `ignore` (default chrY, chrM) are left out: they hold few
    scored bins, and a shifted track can lose most of them without any fault.
    In the run of 2026-12-20 chrY alone failed about 680 healthy permutation
    files at the first version's settings (0.2 of the reference, 200 bins)."""
    return "_" not in chrom and chrom not in ignore


def missing_tracks(counts, ref_counts, min_frac, ref_min_entries, ignore=("chrY", "chrM")):
    """[(chrom, track, n, n_ref)] where the file falls below min_frac of the
    reference; chromosome / track pairs that are sparse in the reference, and
    chromosomes that are not judged (see judged), are skipped."""
    bad = []
    for key in sorted(ref_counts, key=lambda k: (str(k[0]), str(k[1]))):
        if not judged(str(key[0]), ignore):
            continue
        n_ref = ref_counts[key]
        if n_ref < ref_min_entries:
            continue
        n = counts.get(key, 0)
        if n < min_frac * n_ref:
            bad.append((key[0], key[1], n, n_ref))
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("qcat", help="qcat.bgz to validate")
    ap.add_argument("--min-signal", type=float, default=0.5,
                    help="score floor (0.5 KL, 0.05 JSD).")
    ap.add_argument("--min-bins", type=int, default=1000,
                    help="minimum above-floor bins required (default 1000).")
    ap.add_argument("--diff", action="store_true",
                    help="use |score| (differential qcat).")
    ap.add_argument("--reference", default=None,
                    help="observed qcat.bgz of the same sample; switches on the "
                         "missing-track check. A path that does not exist is "
                         "reported and the check is skipped.")
    ap.add_argument("--min-track-frac", type=float, default=0.05,
                    help="least fraction of the reference's positive-score bins "
                         "per chromosome and track (default 0.05; a zero-filled "
                         "track has none or a handful).")
    ap.add_argument("--ref-min-entries", type=int, default=2000,
                    help="judge a chromosome / track only if the reference has "
                         "at least this many positive-score bins (default 2000).")
    ap.add_argument("--ignore-chroms", default="chrY,chrM",
                    help="comma-separated chromosomes the missing-track check "
                         "skips (default chrY,chrM); names with an underscore "
                         "(unplaced / alternate contigs) are always skipped.")
    args = ap.parse_args()

    if not os.path.exists(args.qcat):
        sys.exit("ASSERT FAIL: qcat does not exist: %s" % args.qcat)
    # Integrity first: a truncated gzip (incomplete stream) would otherwise pass
    # an early-exit content check that stops before reaching the cut point.
    good, err = gzip_intact(args.qcat)
    if not good:
        sys.exit(
            "ASSERT FAIL: %s is a truncated/corrupt gzip stream (%s). The write "
            "did not complete. Failing so this output is not recorded as complete."
            % (args.qcat, err)
        )
    try:
        n = count_above_floor(args.qcat, args.min_signal, args.min_bins, args.diff)
    except Exception as e:
        sys.exit("ASSERT FAIL: could not read %s (%s)" % (args.qcat, e))
    if n < args.min_bins:
        sys.exit(
            "ASSERT FAIL: %s has only %d bins above the min-signal floor "
            "(%g); expected >= %d. The permutation produced no usable signal "
            "(full-size-but-empty). Failing so this output is not recorded as "
            "complete." % (args.qcat, n, args.min_signal, args.min_bins)
        )
    print("OK: %s intact, >= %d bins above floor %g"
          % (args.qcat, args.min_bins, args.min_signal))
    if args.reference is None:
        return
    if not os.path.exists(args.reference):
        print("WARNING: reference %s not found; missing-track check skipped"
              % args.reference, file=sys.stderr)
        return
    try:
        ref = track_counts(args.reference, args.diff)
        got = track_counts(args.qcat, args.diff)
    except Exception as e:
        sys.exit("ASSERT FAIL: could not count tracks (%s)" % e)
    ignore = tuple(c.strip() for c in args.ignore_chroms.split(",") if c.strip())
    bad = missing_tracks(got, ref, args.min_track_frac, args.ref_min_entries, ignore)
    if bad:
        shown = "\n".join("    %s track %s: %d bins (reference %d)" % b
                          for b in bad[:20])
        sys.exit(
            "ASSERT FAIL: %s has %d chromosome / track pair(s) below %g of the "
            "reference %s -- a track is missing (failed BigWig read?). Failing "
            "so this output is not recorded as complete.\n%s%s"
            % (args.qcat, len(bad), args.min_track_frac, args.reference, shown,
               "" if len(bad) <= 20 else "\n    ... and %d more" % (len(bad) - 20)))
    print("OK: no track missing against %s (%d chromosome / track pairs judged)"
          % (args.reference,
             sum(1 for k, v in ref.items()
                 if v >= args.ref_min_entries and judged(str(k[0]), ignore))))


if __name__ == "__main__":
    main()
