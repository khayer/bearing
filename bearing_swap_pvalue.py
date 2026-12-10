#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : bearing_swap_pvalue.py
# Version  : 1.0.0
# Date     : 2026-12-09
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic, Fable 5.2), co-created
# ----------------------------------------------------------------------
"""
Differential p-values from the replicate label-swap null (no permutations).

For a comparison A vs B with exactly two replicates per condition, per-sample
qcats A1, A2, B1, B2 (bigwig_to_qcat.py):

  observed   d = (A1 + A2) / 2 - (B1 + B2) / 2      per track
  statistic  l1 = sum over tracks of |d|
  null       the two ways of swapping replicate labels between the conditions,
             (A1 + B1) / 2 - (A2 + B2) / 2  and  (A1 + B2) / 2 - (A2 + B1) / 2,
             in which the A-vs-B effect cancels and replicate disagreement
             remains
  strata     bins are compared with the null of bins of similar signal:
             --strata quantile strata of the swap-invariant covariate
             (mean summed score of the four samples)
  tested     every bin in which at least one sample scores (covariate > 0) on
             the chromosomes of --chroms; no floor
  p, q       empirical p within the stratum, (1 + #null >= obs) / (1 + #null);
             Benjamini-Hochberg over the tested bins

The arithmetic is swap_null_test of dev/rna_dominance_diagnostic.py 1.6.x
(checked bin for bin in tests/test_swap_pvalue.py). The smallest attainable p
is 1 / (2 x bins in the stratum + 1): with two relabelings the test cannot
grade the strongest bins.

OUTPUT (same layout as bearing_pvalue.py --diff, so downstream rules read it)
  <prefix>.stats.tsv     chrom start end bearing_score bearing_score_tested
                         null_method score_normalised pval pval_adj_bh
                         significant_fdr<fdr> direction kl_<track>...
                         bearing_score = signed sum of d, bearing_score_tested
                         = l1, kl_<track> = d of the track, direction = sign of
                         the signed sum. All tested bins.
  <prefix>.neglog10p.bw  -log10(p) of the tested bins (with --chrom-sizes)
  <prefix>.swap_summary.txt

ASCII only.
"""
import argparse
import gzip
import json
import re
import sys

import numpy as np


def read_qcat_matrix(path, chrom_ok):
    """(chrom codes, chrom names, starts, ends, scores[n, n_tracks]) of one
    qcat, bins on accepted chromosomes, file order. Compact arrays: a genome
    at 200 bp is about 300 MB per sample."""
    from array import array
    code_of, cnames = {}, []
    codes, starts, ends, flat = array("i"), array("q"), array("q"), array("f")
    n_tr = None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            c = f[0]
            k = code_of.get(c)
            if k is None:
                if not chrom_ok(c):
                    code_of[c] = -1
                    continue
                k = code_of[c] = len(cnames)
                cnames.append(c)
            elif k < 0:
                continue
            q = f[3]
            i = q.find("qcat:")
            if i < 0:
                continue
            j = q.find(",raw:", i)
            pairs = json.loads(q[i + 5:j] if j >= 0 else q[i + 5:])
            if n_tr is None:
                n_tr = len(pairs)
            elif len(pairs) != n_tr:
                sys.exit("ERROR: %s: rows with different numbers of tracks" % path)
            v = [0.0] * n_tr
            for sc, idx in pairs:
                v[idx - 1] = sc
            codes.append(k)
            starts.append(int(f[1]))
            ends.append(int(f[2]))
            flat.extend(v)
    n = len(starts)
    m = (np.frombuffer(flat, dtype=np.float32).reshape(n, n_tr) if n
         else np.zeros((0, 0), dtype=np.float32))
    return (np.frombuffer(codes, dtype=np.int32) if n else np.zeros(0, dtype=np.int32),
            cnames, np.frombuffer(starts, dtype=np.int64) if n else np.zeros(0, dtype=np.int64),
            np.frombuffer(ends, dtype=np.int64) if n else np.zeros(0, dtype=np.int64), m)


def bh_adjust(p):
    n = p.size
    if n == 0:
        return p.copy()
    order = np.argsort(p, kind="stable")
    adj = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n, dtype=np.float64)
    out[order] = np.minimum(adj, 1.0)
    return out


def swap_null_test(A1, A2, B1, B2, n_strata):
    """Same arithmetic as dev/rna_dominance_diagnostic.py swap_null_test."""
    A1, A2, B1, B2 = [m.astype(np.float64) for m in (A1, A2, B1, B2)]
    d = (A1 + A2) / 2.0 - (B1 + B2) / 2.0
    obs = np.abs(d).sum(axis=1)
    n1 = np.abs((A1 + B1) / 2.0 - (A2 + B2) / 2.0).sum(axis=1)
    n2 = np.abs((A1 + B2) / 2.0 - (A2 + B1) / 2.0).sum(axis=1)
    cov = (A1 + A2 + B1 + B2).sum(axis=1) / 4.0
    tested = np.where(cov > 0)[0]
    p = np.ones(tested.size, dtype=np.float64)
    if tested.size:
        c = cov[tested]
        k = max(1, int(n_strata))
        edges = (np.unique(np.quantile(c, np.linspace(0, 1, k + 1)[1:-1]))
                 if k > 1 else np.array([]))
        stratum = np.searchsorted(edges, c, side="right")
        for sidx in np.unique(stratum):
            m = stratum == sidx
            idx = tested[m]
            null = np.sort(np.concatenate([n1[idx], n2[idx]]))
            ge = null.size - np.searchsorted(null, obs[idx] - 1e-12, side="left")
            p[m] = (1.0 + ge) / (1.0 + null.size)
    return dict(tested=tested, p=p, q=bh_adjust(p), d=d, obs=obs, swap1=n1, swap2=n2)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a-qcat", nargs=2, required=True, metavar="QCAT",
                    help="the two replicate qcats of condition A (first in the name)")
    ap.add_argument("--b-qcat", nargs=2, required=True, metavar="QCAT")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--cats-json", default=None,
                    help="<sample>_cats.json for track names (default: next to the "
                         "first A qcat)")
    ap.add_argument("--chrom-sizes", default=None, help="write <prefix>.neglog10p.bw")
    ap.add_argument("--chroms", default=r"^chr[0-9]+$",
                    help="regular expression of the chromosomes tested (default: "
                         "autosomes; sex chromosomes differ between samples for "
                         "reasons other than the condition)")
    ap.add_argument("--strata", type=int, default=10)
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--sig-bed", default=None)
    args = ap.parse_args(argv)

    rx = re.compile(args.chroms)
    ok = lambda c: rx.search(c) is not None
    mats, coords = [], None
    for path in list(args.a_qcat) + list(args.b_qcat):
        print("reading %s" % path, file=sys.stderr)
        cd, cn, st, en, m = read_qcat_matrix(path, ok)
        if coords is None:
            coords = (cd, cn, st, en)
        elif (len(st) != len(coords[2]) or cn != coords[1]
              or not np.array_equal(st, coords[2]) or not np.array_equal(cd, coords[0])):
            sys.exit("ERROR: %s does not have the same bins as %s"
                     % (path, args.a_qcat[0]))
        mats.append(m)
    if coords is None or len(coords[2]) == 0:
        sys.exit("ERROR: no bins on chromosomes matching %r" % args.chroms)
    n_tr = mats[0].shape[1]
    if any(m.shape[1] != n_tr for m in mats):
        sys.exit("ERROR: the qcats do not have the same number of tracks")
    cd, cn, st, en = coords
    ch = np.array(cn, dtype=object)[cd]

    cats_path = args.cats_json
    if cats_path is None:
        base = args.a_qcat[0]
        for suf in (".qcat.bgz", ".bgz"):
            if base.endswith(suf):
                base = base[:-len(suf)]
                break
        cats_path = base + "_cats.json"
    names = {}
    try:
        with open(cats_path) as fh:
            for key, val in json.load(fh).get("categories", {}).items():
                names[int(key)] = val[0] if isinstance(val, list) else val.get("name", key)
    except Exception as e:
        print("NOTE: no category names (%s); columns will be kl_1, ..." % e,
              file=sys.stderr)
    tnames = [names.get(i + 1, str(i + 1)) for i in range(n_tr)]

    res = swap_null_test(mats[0], mats[1], mats[2], mats[3], args.strata)
    t, p, q, d = res["tested"], res["p"], res["q"], res["d"]
    sig = q <= args.fdr
    total = d.sum(axis=1)

    tsv = args.out_prefix + ".stats.tsv"
    print("writing %s (%d tested bins)" % (tsv, t.size), file=sys.stderr)
    with open(tsv, "w") as fh:
        fh.write("\t".join(["chrom", "start", "end", "bearing_score",
                            "bearing_score_tested", "null_method", "score_normalised",
                            "pval", "pval_adj_bh", "significant_fdr" + str(args.fdr),
                            "direction"] + ["kl_" + n for n in tnames]) + "\n")
        for k, b in enumerate(t):
            sc = total[b]
            fh.write("%s\t%d\t%d\t%.6f\t%.6f\tswap_null\tfalse\t%.6e\t%.6e\t%s\t%s\t%s\n"
                     % (ch[b], st[b], en[b], sc, res["obs"][b], p[k], q[k],
                        "1" if sig[k] else "0",
                        "+" if sc > 0 else "-" if sc < 0 else "0",
                        "\t".join("%.6f" % x for x in d[b])))
    if args.sig_bed:
        with open(args.sig_bed, "w") as bf:
            for k in np.where(sig)[0][np.argsort(q[sig], kind="stable")]:
                b = t[k]
                bf.write("%s\t%d\t%d\t%.6f\n" % (ch[b], st[b], en[b],
                                                -np.log10(max(q[k], 1e-300))))
    if args.chrom_sizes:
        try:
            import pyBigWig
            sizes = {}
            with open(args.chrom_sizes) as fh:
                for line in fh:
                    f = line.split()
                    if len(f) >= 2:
                        sizes[f[0]] = int(f[1])
            present = [c for c in sizes if c in set(ch[t])]
            bw = pyBigWig.open(args.out_prefix + ".neglog10p.bw", "w")
            bw.addHeader([(c, sizes[c]) for c in present])
            tch = ch[t]
            for c in present:
                m = tch == c
                o = np.argsort(st[t][m], kind="stable")
                bw.addEntries([c] * int(m.sum()), st[t][m][o].tolist(),
                              ends=en[t][m][o].tolist(),
                              values=(-np.log10(p[m][o])).tolist())
            bw.close()
        except Exception as e:
            print("WARNING: no BigWig written: %s" % e, file=sys.stderr)

    lead = np.argmax(np.abs(d[t[sig]]), axis=1) if sig.any() else np.array([], dtype=int)
    lines = ["bearing_swap_pvalue.py 1.0.0",
             "A: %s" % " ".join(args.a_qcat), "B: %s" % " ".join(args.b_qcat),
             "chromosomes %s  strata %d  FDR %g" % (args.chroms, args.strata, args.fdr),
             "bins read %d  tested %d  called %d  share of tested bins with p < 0.05 %.4f"
             % (len(st), t.size, int(sig.sum()),
                float((p < 0.05).mean()) if t.size else float("nan")),
             "smallest p %.3g  q99 of l1: observed %.4g  swap1 %.4g  swap2 %.4g"
             % (float(p.min()) if t.size else float("nan"),
                *(float(np.quantile(res[k][t], 0.99)) if t.size else float("nan")
                  for k in ("obs", "swap1", "swap2"))),
             "lead track of the called bins: " + "  ".join(
                 "%s %d" % (tnames[j], int((lead == j).sum())) for j in range(n_tr))]
    txt = "\n".join(lines) + "\n"
    with open(args.out_prefix + ".swap_summary.txt", "w") as fh:
        fh.write(txt)
    sys.stdout.write(txt)


if __name__ == "__main__":
    main()
