#!/usr/bin/env python3
# ----------------------------------------------------------------------
# Title    : test_swap_null.py
# Version  : 1.0.0
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# Date     : 2026-12-09
# Purpose  : Synthetic tests for dev/rna_dominance_diagnostic.py 1.6.0
#            (--swap-null):
#            1. regression: without --swap-null the output equals 1.5.0;
#            2. calibration: two conditions drawn from the SAME profile
#               (only replicate noise differs) give about 5% of bins with
#               p < 0.05 and (almost) no BH calls, for production and indep;
#            3. power and location: with a planted difference in one region
#               the calls are enriched in that region;
#            4. a planted library difference in cohesin (same in both
#               replicates of one condition) IS called by l1 and is not
#               called by l1_nocoh under indep - the null does not remove
#               a confounded batch, leaving the track out does.
# Use      : python test_swap_null.py OLD_1.5.0_SCRIPT NEW_SCRIPT REPO_DIR
# ASCII only.
# ----------------------------------------------------------------------
import os
import subprocess
import sys
import tempfile

import numpy as np

OLD = NEW = REPO = None
CHROM, CLEN, BIN = "chr6", 4_000_000, 200
NB = CLEN // BIN
TRACKS = ["ATAC", "RNAp", "RNAm", "CTCF", "Coh", "K27"]
R0, R1 = 1_000_000 // BIN, 1_050_000 // BIN          # planted region (250 bins)


def base_profile(seed):
    r = np.random.default_rng(seed)
    m = np.zeros((NB, 6))
    m[:, 0] = r.gamma(2.0, 0.02, NB)
    for j in (1, 2):
        on = r.random(NB) < 0.2
        m[on, j] = r.lognormal(-3, 2, on.sum())
    for j in (3, 4, 5):
        pk = r.choice(NB, 1500, replace=False)
        m[pk, j] = r.gamma(3, 0.4, 1500)
    return m


def replicate(base, seed):
    r = np.random.default_rng(seed)
    m = base * r.lognormal(0, 0.35, base.shape)
    for j in (3, 4, 5):                                   # replicate-specific background
        on = r.random(NB) < 0.3
        m[on, j] += r.gamma(1.5, 0.03, on.sum())
    return m


def write_set(tmp, tag, mats):
    import pyBigWig

    rows = ["sample\tcondition\treplicate\tout\tbw"]
    for (cond, rep), m in mats.items():
        m = m.copy()
        m[:, 2] = -m[:, 2]
        paths = []
        for j, t in enumerate(TRACKS):
            p = os.path.join(tmp, "%s_%s_r%d_%s.bw" % (tag, cond, rep, t))
            bw = pyBigWig.open(p, "w")
            bw.addHeader([(CHROM, CLEN)])
            st = list(range(0, CLEN, BIN))
            bw.addEntries([CHROM] * NB, st, ends=[s + BIN for s in st],
                          values=[float(x) for x in m[:, j]])
            bw.close()
            paths.append(os.path.basename(p))
        rows.append("%s_rep%d\t%s\t%d\tx\t%s" % (cond, rep, cond, rep, ",".join(paths)))
    sheet = os.path.join(tmp, "%s.tsv" % tag)
    open(sheet, "w").write("\n".join(rows) + "\n")
    return sheet


def run(script, sheet, out, tmp, extra):
    cmd = [sys.executable, script, "--samples", sheet, "--base-dir", tmp,
           "--cond-a", "DN", "--cond-b", "EbKO", "--chroms", CHROM,
           "--chrom-sizes", os.path.join(tmp, "sizes"),
           "--categories", os.path.join(REPO, "categories", "mm10_6track_panel.yaml"),
           "--variants", "production,indep", "--no-swap-test",
           "--check-regions", "PLANT=chr6:1000000-1050000", "--out", out] + extra
    p = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=REPO))
    if p.returncode != 0:
        print(p.stderr)
        sys.exit("FAIL: %s exited %d" % (os.path.basename(script), p.returncode))
    return p.stdout


def read_null(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    h = rows[0]
    return [dict(zip(h, r)) for r in rows[1:]]


def get(rows, variant, stat, kind, name):
    for r in rows:
        if r["variant"] == variant and r["stat"] == stat and r["kind"] == kind and r["name"] == name:
            return r
    return None


def main():
    global OLD, NEW, REPO
    if len(sys.argv) != 4:
        sys.exit("usage: python test_swap_null.py OLD_1.5.0_SCRIPT NEW_SCRIPT REPO_DIR")
    OLD, NEW, REPO = sys.argv[1:4]
    ok = True
    with tempfile.TemporaryDirectory() as tmp:
        open(os.path.join(tmp, "sizes"), "w").write("%s\t%d\n" % (CHROM, CLEN))
        base = base_profile(1)
        # A. null: both conditions from the same profile
        null_set = {("DN", 1): replicate(base, 11), ("DN", 2): replicate(base, 12),
                    ("EbKO", 1): replicate(base, 21), ("EbKO", 2): replicate(base, 22)}
        sA = write_set(tmp, "null", null_set)
        # B. planted difference: RNA+ and H3K27ac up in DN inside the region
        bB = base.copy()
        bB[R0:R1, 1] += 2.0
        bB[R0:R1, 5] += 0.8
        eff_set = {("DN", 1): replicate(bB, 11), ("DN", 2): replicate(bB, 12),
                   ("EbKO", 1): replicate(base, 21), ("EbKO", 2): replicate(base, 22)}
        sB = write_set(tmp, "eff", eff_set)
        # C. library difference in cohesin only: EbKO cohesin has peaks at other places
        bC = base.copy()
        r = np.random.default_rng(5)
        bC[:, 4] = 0.0
        pk = r.choice(NB, 1500, replace=False)
        bC[pk, 4] = r.gamma(3, 0.4, 1500)
        lib_set = {("DN", 1): replicate(base, 11), ("DN", 2): replicate(base, 12),
                   ("EbKO", 1): replicate(bC, 21), ("EbKO", 2): replicate(bC, 22)}
        sC = write_set(tmp, "lib", lib_set)

        # 1. regression without --swap-null
        a = run(OLD, sB, os.path.join(tmp, "old"), tmp, [])
        b = run(NEW, sB, os.path.join(tmp, "new"), tmp, [])
        strip = lambda t: "\n".join(l for l in t.splitlines()
                                    if not l.startswith("rna_dominance_diagnostic.py"))
        same = strip(a) == strip(b)
        print("1 output without --swap-null identical to 1.5.0:", "PASS" if same else "FAIL")
        ok &= same

        # 2. calibration
        run(NEW, sA, os.path.join(tmp, "cal"), tmp, ["--swap-null"])
        rows = read_null(os.path.join(tmp, "cal.swapnull.tsv"))
        cal_ok = True
        for v in ("production", "indep"):
            for st in ("l1", "l1_nocoh"):
                r0 = get(rows, v, st, "all", "all")
                f, c, t = float(r0["frac_p05"]), int(r0["calls"]), int(r0["tested"])
                good = 0.03 <= f <= 0.07 and c <= 0.0005 * t
                cal_ok &= good
                print("   null data  %-10s %-8s tested %6d  frac p<0.05 %.3f  BH calls %d  %s"
                      % (v, st, t, f, c, "ok" if good else "NOT ok"))
        print("2 calibration on data without a condition effect:", "PASS" if cal_ok else "FAIL")
        ok &= cal_ok

        # 3. planted difference
        run(NEW, sB, os.path.join(tmp, "eff"), tmp, ["--swap-null"])
        rows = read_null(os.path.join(tmp, "eff.swapnull.tsv"))
        pow_ok = True
        for v in ("production", "indep"):
            rr = get(rows, v, "l1", "region", "PLANT")
            r0 = get(rows, v, "l1", "all", "all")
            calls_in, calls_all = int(rr["calls"]), int(r0["calls"])
            good = calls_in >= 100 and calls_in >= 0.8 * calls_all
            pow_ok &= good
            print("   planted    %-10s calls in region %d of %s tested, all calls %d, enrichment %s  %s"
                  % (v, calls_in, rr["tested"], calls_all, rr["enrichment"], "ok" if good else "NOT ok"))
        print("3 planted difference is called and localised:", "PASS" if pow_ok else "FAIL")
        ok &= pow_ok

        # 4. confounded library difference in cohesin
        run(NEW, sC, os.path.join(tmp, "lib"), tmp, ["--swap-null"])
        rows = read_null(os.path.join(tmp, "lib.swapnull.tsv"))
        c_all = int(get(rows, "indep", "l1", "all", "all")["calls"])
        c_coh = int(get(rows, "indep", "l1", "lead", "Cohesin")["calls"])
        r5 = get(rows, "indep", "l1_nocoh", "all", "all")
        c_no, t_no = int(r5["calls"]), int(r5["tested"])
        lib_ok = c_all >= 500 and c_coh >= 0.9 * c_all and c_no <= 0.0005 * t_no
        print("   library    indep l1 calls %d (cohesin-led %d); l1_nocoh calls %d of %d tested"
              % (c_all, c_coh, c_no, t_no))
        print("4 confounded cohesin library difference: called by l1, gone in l1_nocoh:",
              "PASS" if lib_ok else "FAIL")
        ok &= lib_ok
    print("ALL PASS" if ok else "SOME FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
