#!/usr/bin/env python3
# cbe_rule_check.py
# Authors: Katharina E. Hayer (Nina) and Claude, co-created
# Version: 1.0.0   Date: 2026-12-28
#
# Purpose
#   Does a BEARING differential table show what Allyn et al. 2025 (Figure 5B) report for
#   the enhancer deletion: lower CTCF and RAD21 at 5'PC, CBE1 and CBE3, no RAD21 over the
#   D-J clusters and the enhancer, and loss of H3K27ac across the recombination center?
#   Works on the tables of the composition scoring (columns kl_1..kl_6) and of the
#   independent scoring (columns kl_<track name>, every bin a row). Reads the table once,
#   keeps only the Tcrb domain, changes nothing.
#
# Rule (fixed 2026-12-28 before any table was read)
#   Sites: for every CTCF site of --cbe take the bin holding its midpoint and the bin on
#   either side; value = largest per-track differential over these bins (positive = higher
#   in the first condition). A track counts as "seen at the three sites" only if all three
#   of 5'PC_CBE, CBE_1, CBE_3 are positive AND their median is above the 75th percentile of
#   the V-cluster sites (where the paper reports no CTCF change and a slight RAD21 one).
#   D-J: bins from Trbd1 to the enhancer (--dj). A track counts as "seen over D-J" only if
#   it is higher in the first condition in at least 80 percent of the bins that carry a
#   value AND its median there is above the median of the rest of the domain.
#   Control of the check itself: H3K27ac over D-J (the DN and EbKO H3K27ac libraries are
#   from one batch, and the paper shows the mark lost). If H3K27ac is not "seen over D-J",
#   the table cannot show a loss of this kind and the cohesin answer is not informative.
#
# Usage
#   python cbe_rule_check.py --diff <run>/pvalue/diff_DN_vs_EbKO.stats.tsv \
#       --cbe annotations/cbe_mm10.bed --out check_DN_vs_EbKO
# Needs only the standard library. ASCII only.

import argparse
import gzip
import re
import statistics
import sys

VERSION = "1.0.0"
RC3 = ("5'PC_CBE", "CBE_1", "CBE_3")
FLANK = ("5'Ephb6_CBE", "3'Trpv6_CBE")
ROLE_BY_INDEX = {1: "ATAC", 2: "RNAp", 3: "RNAm", 4: "CTCF", 5: "COH", 6: "K27"}


def opener(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path, "r")


def role_of(col):
    """Track role of a kl_ column: by number (panel order) or by name."""
    key = col[3:]
    if key.isdigit():
        return ROLE_BY_INDEX.get(int(key))
    k = key.lower().replace(" ", "")
    if "ctcf" in k:
        return "CTCF"
    if "cohesin" in k or "rad21" in k:
        return "COH"
    if "k27" in k:
        return "K27"
    if "atac" in k:
        return "ATAC"
    if "rna" in k:
        return "RNAm" if k.endswith("-") or "neg" in k or "minus" in k or "rev" in k else "RNAp"
    return None


def parse_region(text):
    chrom, rest = text.split(":")
    a, b = rest.replace(",", "").split("-")
    return chrom, int(a), int(b)


def quantile(vals, q):
    s = sorted(vals)
    if not s:
        return float("nan")
    pos = q * (len(s) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def fnum(x):
    try:
        v = float(x)
    except ValueError:
        return 0.0
    return v if v == v else 0.0


def main():
    ap = argparse.ArgumentParser(description="CTCF-site and D-J rule on a differential table (version %s)" % VERSION)
    ap.add_argument("--diff", required=True)
    ap.add_argument("--cbe", required=True)
    ap.add_argument("--domain", default="chr6:40400000-42400000")
    ap.add_argument("--dj", default="chr6:41533000-41556000")
    ap.add_argument("--rc-gap", default="chr6:41500000-41562000", help="left out of the rest-of-domain reference")
    ap.add_argument("--bin", type=int, default=200)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    chrom, dlo, dhi = parse_region(args.domain)
    _, jlo, jhi = parse_region(args.dj)
    _, glo, ghi = parse_region(args.rc_gap)

    rows = {}
    with opener(args.diff) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(head)}
        for need in ("chrom", "start", "pval"):
            if need not in ix:
                sys.exit("ERROR: no column %s; header: %s" % (need, ", ".join(head)))
        kl = [h for h in head if h.startswith("kl_")]
        roles = {}
        for c in kl:
            r = role_of(c)
            if r and r not in roles:
                roles[r] = ix[c]
        for need in ("CTCF", "COH", "K27", "RNAp"):
            if need not in roles:
                sys.exit("ERROR: no column found for %s among %s" % (need, ", ".join(kl)))
        sig_i = next((ix[h] for h in head if h.startswith("significant_fdr")), None)
        ci, si, pi = ix["chrom"], ix["start"], ix["pval"]
        n_all = 0
        for line in fh:
            n_all += 1
            f = line.rstrip("\n").split("\t")
            if f[ci] != chrom:
                continue
            s = int(f[si])
            if s < dlo or s >= dhi:
                continue
            sig = sig_i is not None and f[sig_i].strip().lower() in ("1", "1.0", "true", "yes")
            rows[s] = {"p": fnum(f[pi]) if f[pi] not in ("", "NA", "nan") else float("nan"), "sig": sig,
                       "v": {r: fnum(f[i]) for r, i in roles.items()}}
    lines = ["cbe_rule_check.py %s" % VERSION, "table: %s" % args.diff,
             "rows in the table %d; rows in %s: %d; track columns: %s" % (
                 n_all, args.domain, len(rows), ", ".join("%s=%s" % (r, head[i]) for r, i in sorted(roles.items())))]

    # ---- sites
    sites = []
    with open(args.cbe) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != chrom:
                continue
            mid = (int(f[1]) + int(f[2])) // 2
            sites.append((f[3], mid))
    out_rows = []
    per = {}
    for name, mid in sorted(sites, key=lambda x: x[1]):
        b0 = (mid // args.bin) * args.bin
        got = [rows[b] for b in (b0 - args.bin, b0, b0 + args.bin) if b in rows]
        if not got:
            continue
        grp = "RC3" if name in RC3 else ("flank" if name in FLANK else ("CBE_2" if name == "CBE_2" else "Vcluster"))
        rec = {"site": name, "group": grp, "n_bins": len(got), "min_p": min(g["p"] for g in got),
               "called": sum(1 for g in got if g["sig"])}
        for t in ("CTCF", "COH", "K27"):
            rec[t] = max(g["v"][t] for g in got)
        per[name] = rec
        out_rows.append(rec)
    lines.append("")
    lines.append("CTCF sites: largest value over the site bin and its two neighbours (positive = higher in the first condition)")
    lines.append("%-14s %-9s %5s %8s %8s %8s %9s %6s" % ("site", "group", "bins", "CTCF", "cohesin", "H3K27ac", "min_p", "called"))
    for r in sorted(out_rows, key=lambda r: (r["group"], r["site"])):
        lines.append("%-14s %-9s %5d %8.3f %8.3f %8.3f %9.3g %6d" % (
            r["site"], r["group"], r["n_bins"], r["CTCF"], r["COH"], r["K27"], r["min_p"], r["called"]))
    missing = [n for n in RC3 if n not in per]
    if missing:
        lines.append("no bin for: %s" % ", ".join(missing))
    verdict = {}
    for t, label in (("CTCF", "CTCF"), ("COH", "cohesin")):
        v = [r[t] for r in out_rows if r["group"] == "Vcluster"]
        rc = [per[n][t] for n in RC3 if n in per]
        if len(rc) < 3 or len(v) < 4:
            lines.append("rule for %s at the three sites: NOT ASSESSED (sites with a value: %d of 3; V-cluster sites: %d)" % (label, len(rc), len(v)))
            verdict[t] = None
            continue
        q75 = quantile(v, 0.75)
        ok = all(x > 0 for x in rc) and statistics.median(rc) > q75
        verdict[t] = ok
        lines.append("rule for %s at the three sites: values %s, median %.3f; V-cluster median %.3f, 75th percentile %.3f (n=%d) -> %s" % (
            label, ", ".join("%.3f" % x for x in rc), statistics.median(rc), statistics.median(v), q75, len(v),
            "SEEN" if ok else "not seen"))

    # ---- D-J
    lines.append("")
    lines.append("bins from Trbd1 to the enhancer (%s) against the rest of the domain outside %s" % (args.dj, args.rc_gap))
    dj = [r for s, r in rows.items() if jlo <= s < jhi]
    rest = [r for s, r in rows.items() if s < glo or s >= ghi]
    lines.append("bins in the table: D-J %d of %d possible; rest %d; called in D-J: %d; p < 0.05 in D-J: %d" % (
        len(dj), (jhi - jlo) // args.bin, len(rest), sum(1 for r in dj if r["sig"]),
        sum(1 for r in dj if r["p"] < 0.05)))
    lines.append("%-8s %6s %8s %7s %7s %7s | %9s %11s -> rule" % ("track", "n!=0", "median", "pos%", "neg%", "zero%", "rest_med", "rest_pos%"))
    for t, label in (("RNAp", "RNA+"), ("K27", "H3K27ac"), ("COH", "cohesin"), ("CTCF", "CTCF")):
        a = [r["v"][t] for r in dj]
        nz = [x for x in a if x != 0]
        b = [r["v"][t] for r in rest]
        bnz = [x for x in b if x != 0]
        if not nz:
            lines.append("%-8s no bin with a value" % label)
            verdict["dj_" + t] = None
            continue
        pos = sum(1 for x in nz if x > 0) / float(len(nz))
        med = statistics.median(nz)
        rmed = statistics.median(bnz) if bnz else float("nan")
        ok = pos >= 0.8 and (med > rmed if bnz else True)
        verdict["dj_" + t] = ok
        lines.append("%-8s %6d %8.3f %6.0f%% %6.0f%% %6.0f%% | %9.3f %10.0f%% -> %s" % (
            label, len(nz), med, 100 * pos, 100 * (1 - pos), 100.0 * (len(a) - len(nz)) / max(len(a), 1),
            rmed, 100.0 * sum(1 for x in bnz if x > 0) / max(len(bnz), 1), "SEEN" if ok else "not seen"))
    lines.append("(median and shares over the bins where the track has a value; zero% = bins of the table without one)")
    lines.append("")
    ctl = verdict.get("dj_K27")
    lines.append("control (H3K27ac over D-J): %s" % ("passed" if ctl else "NOT passed - the cohesin answer below is not informative"))
    lines.append("cohesin over D-J: %s | cohesin at the three sites: %s | CTCF at the three sites: %s" % tuple(
        {True: "SEEN", False: "not seen", None: "not assessed"}[verdict.get(k)] for k in ("dj_COH", "COH", "CTCF")))

    with open(args.out + ".sites.tsv", "w") as fh:
        fh.write("site\tgroup\tn_bins\tCTCF_max\tcohesin_max\tH3K27ac_max\tmin_p\tcalled_bins\n")
        for r in out_rows:
            fh.write("%s\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4g\t%d\n" % (
                r["site"], r["group"], r["n_bins"], r["CTCF"], r["COH"], r["K27"], r["min_p"], r["called"]))
    with open(args.out + ".summary.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
