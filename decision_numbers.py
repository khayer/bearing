#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : decision_numbers.py
# Version  : 1.0.0
# Date     : 2026-12-27
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# The numbers for deciding which BEARING run becomes production, pulled
# from the result folders of several runs into one table. Reads only.
#
# Per run (--run LABEL=results_folder, repeat):
#   1 calibration   calibration/calibration_summary.tsv (replicate against
#                   replicate: bins, lambda, percent at floor, BH bins, verdict)
#   2 contrasts     every pvalue/*_vs_*.stats.tsv: bins tested, p < 0.05,
#                   BH-significant, and the lead track of the BH bins
#                   (track with the largest |kl_<track>|)
#   3 window        the recombination-center window (default chr6:41,500,000-
#                   41,551,500, as rc_shares.py): bins tested, p < 0.05, BH,
#                   direction of the p < 0.05 bins, per-track share of the
#                   summed |per-track differential| (same definition as
#                   rc_shares.py), and where the window's best bin falls in the
#                   genome-wide ranking by p-value and by the tested statistic
#   4 regional      rows of regional/consolidated_enrichment_<locus>.tsv and
#                   table_sources/regional_empirical_<locus>.tsv whose text
#                   matches --region-pattern (default "rc|igh"), printed as they are
#   5 cofactors     log_cofactors.tsv, if the run has one
# Output: <out>.tsv (long: run, section, contrast, key, value) and a printed
# summary. BH-significant = the file's significant_fdr* column (else
# pval_adj_bh <= 0.05). Ranks count ties as the worst rank.
# Not in here (run separately): rc_shares.py --rank (blind tile scan) and
# replicate_concordance.py (replicate agreement of the scores per track).
# ASCII-only source; standard library only.
#
# Usage (from workflow/):
#   python3 decision_numbers.py --run old=results_prior1_n100_l1 \
#       --run newlibs=results_dn_r67_ctcf0821_prior1_n100_l1 \
#       --run logRNA=results_dn_r67_ctcf0821_prior1_n100_l1_log1prna \
#       --out /mnt/isilon/bassing_lab/integration_paper/decision_2026-12-27/decision
import argparse
import glob
import os
import re
import sys


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def read_stats(path, chrom, start, end):
    """One pass over a diff stats.tsv. Returns a dict of counts and lists."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(header)}
        for need in ("chrom", "start", "end", "pval"):
            if need not in ix:
                return {"error": "no column %s" % need}
        kl = [(h[3:], i) for i, h in enumerate(header) if h.startswith("kl_")]
        sig_col = next((h for h in header if h.lower().startswith("significant_fdr")), None)
        si = ix.get(sig_col) if sig_col else None
        pa = ix.get("pval_adj_bh")
        ti = ix.get("bearing_score_tested")
        di = ix.get("direction")
        ci, bi, ei, pi = ix["chrom"], ix["start"], ix["end"], ix["pval"]
        n = n05 = nbh = 0
        lead = {name: 0 for name, _ in kl}
        bh_dir = {"+": 0, "-": 0, "0": 0}
        w = dict(n=0, n05=0, nbh=0, plus=0, minus=0, best_p=None, best_t=None,
                 share=[0.0] * len(kl))
        pvals, tvals = [], []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            p = num(f[pi]) if pi < len(f) else None
            if p is None:
                continue
            n += 1
            n05 += p < 0.05
            if si is not None and si < len(f):
                sig = f[si].strip().lower() in ("1", "true", "yes")
            else:
                q = num(f[pa]) if pa is not None and pa < len(f) else None
                sig = q is not None and q <= 0.05
            t = num(f[ti]) if ti is not None and ti < len(f) else None
            pvals.append(p)
            if t is not None:
                tvals.append(t)
            vals = [abs(num(f[i]) or 0.0) for _, i in kl]
            d = f[di].strip() if di is not None and di < len(f) else ""
            if sig:
                nbh += 1
                if vals:
                    lead[kl[max(range(len(vals)), key=vals.__getitem__)][0]] += 1
                if d in bh_dir:
                    bh_dir[d] += 1
            if f[ci] == chrom:
                try:
                    bs, be = int(f[bi]), int(f[ei])
                except ValueError:
                    continue
                if be > start and bs < end:
                    w["n"] += 1
                    w["nbh"] += sig
                    if p < 0.05:
                        w["n05"] += 1
                        w["plus"] += d == "+"
                        w["minus"] += d == "-"
                    if w["best_p"] is None or p < w["best_p"]:
                        w["best_p"] = p
                    if t is not None and (w["best_t"] is None or t > w["best_t"]):
                        w["best_t"] = t
                    for k, v in enumerate(vals):
                        w["share"][k] += v
    out = dict(n=n, n05=n05, nbh=nbh, lead=lead, bh_dir=bh_dir, w=w, tracks=[k for k, _ in kl])
    if w["best_p"] is not None and n:
        out["rank_p"] = sum(1 for p in pvals if p <= w["best_p"])
    if w["best_t"] is not None and tvals:
        out["rank_t"] = sum(1 for t in tvals if t >= w["best_t"])
    return out


def main():
    ap = argparse.ArgumentParser(description="Numbers for choosing the production run")
    ap.add_argument("--run", action="append", required=True, metavar="LABEL=FOLDER")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--window", default="chr6:41500000-41551500", help="window for section 3")
    ap.add_argument("--region-pattern", default="rc|igh", help="case-insensitive pattern for section 4 rows")
    ap.add_argument("--loci", default="tcrb,igh")
    a = ap.parse_args()
    m = re.match(r"(\w+):(\d+)-(\d+)$", a.window.replace(",", ""))
    if not m:
        sys.exit("--window must be chr:start-end")
    chrom, start, end = m.group(1), int(m.group(2)), int(m.group(3))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    rows = []
    add = lambda run, sec, con, key, val: rows.append((run, sec, con, key, str(val)))

    for spec in a.run:
        if "=" not in spec:
            sys.exit("--run needs LABEL=FOLDER")
        lab, folder = spec.split("=", 1)
        print("\n" + "=" * 78 + "\nRUN %s   %s\n" % (lab, folder) + "=" * 78)
        if not os.path.isdir(folder):
            print("  FOLDER NOT FOUND")
            continue

        print("\n-- 1 calibration (replicate against replicate)")
        p = os.path.join(folder, "calibration", "calibration_summary.tsv")
        if os.path.exists(p):
            lines = [l.rstrip("\n").split("\t") for l in open(p) if l.strip()]
            for f in lines:
                print("   " + "  ".join("%-14s" % x for x in f))
            for f in lines[1:]:
                for k, v in zip(lines[0][1:], f[1:]):
                    add(lab, "calibration", f[0], k, v)
        else:
            print("   no calibration_summary.tsv")

        print("\n-- 2 contrasts and 3 window %s:%d-%d" % (chrom, start, end))
        files = sorted(f for f in glob.glob(os.path.join(folder, "pvalue", "*.stats.tsv"))
                       if "_vs_" in os.path.basename(f))
        if not files:
            print("   no pvalue/*_vs_*.stats.tsv")
        for f in files:
            con = re.sub(r"^diff_", "", os.path.basename(f)[:-len(".stats.tsv")])
            r = read_stats(f, chrom, start, end)
            if "error" in r:
                print("   %s: %s" % (con, r["error"]))
                continue
            w = r["w"]
            lead = ", ".join("%s %d" % (k, v) for k, v in sorted(r["lead"].items(), key=lambda kv: -kv[1]) if v)
            print("   %-14s tested %9d  p<0.05 %8d  BH %7d  lead of BH bins: %s" % (
                con, r["n"], r["n05"], r["nbh"], lead or "-"))
            for k, v in (("tested", r["n"]), ("p_below_0.05", r["n05"]), ("bh", r["nbh"])):
                add(lab, "contrast", con, k, v)
            for k, v in r["lead"].items():
                add(lab, "contrast", con, "bh_lead_" + k, v)
            for k, v in r["bh_dir"].items():
                add(lab, "contrast", con, "bh_direction_" + k, v)
            tot = sum(w["share"])
            shares = ", ".join("%s %.1f%%" % (t, 100.0 * s / tot) for t, s in zip(r["tracks"], w["share"])) if tot else "-"
            rp = "%d of %d (top %.3f%%)" % (r["rank_p"], r["n"], 100.0 * r["rank_p"] / r["n"]) if "rank_p" in r else "NA"
            rt = "%d (top %.3f%%)" % (r["rank_t"], 100.0 * r["rank_t"] / r["n"]) if "rank_t" in r else "NA"
            print("      window: tested %d, p<0.05 %d (+ %d, - %d), BH %d; best p %s, rank by p %s, by statistic %s" % (
                w["n"], w["n05"], w["plus"], w["minus"], w["nbh"],
                "%.3g" % w["best_p"] if w["best_p"] is not None else "NA", rp, rt))
            print("      window shares: %s" % shares)
            for k, v in (("tested", w["n"]), ("p_below_0.05", w["n05"]), ("p_below_0.05_plus", w["plus"]),
                         ("p_below_0.05_minus", w["minus"]), ("bh", w["nbh"]), ("best_p", w["best_p"]),
                         ("best_bin_rank_by_p", r.get("rank_p", "NA")), ("best_bin_rank_by_statistic", r.get("rank_t", "NA"))):
                add(lab, "window", con, k, v)
            if tot:
                for t, s in zip(r["tracks"], w["share"]):
                    add(lab, "window", con, "share_" + t, "%.4f" % (s / tot))

        print("\n-- 4 regional tables, rows matching '%s'" % a.region_pattern)
        pat = re.compile(a.region_pattern, re.I)
        for locus in [x.strip() for x in a.loci.split(",") if x.strip()]:
            for p in (os.path.join(folder, "regional", "consolidated_enrichment_%s.tsv" % locus),
                      os.path.join(folder, "table_sources", "regional_empirical_%s.tsv" % locus)):
                if not os.path.exists(p):
                    print("   missing: %s" % os.path.relpath(p, folder))
                    continue
                lines = open(p).read().splitlines()
                hit = [l for l in lines[1:] if pat.search(l)]
                print("   %s (%d rows, %d shown)" % (os.path.relpath(p, folder), len(lines) - 1, len(hit)))
                print("     " + lines[0][:400])
                for l in hit[:40]:
                    print("     " + l[:400])
                    add(lab, "regional_" + os.path.basename(p)[:-4], "", "row", l)

        print("\n-- 5 log cofactors")
        p = os.path.join(folder, "log_cofactors.tsv")
        if os.path.exists(p):
            for l in open(p).read().splitlines():
                print("   " + l)
                if not l.startswith("#"):
                    add(lab, "cofactors", "", "row", l)
        else:
            print("   none (no transform in this run)")

    with open(a.out + ".tsv", "w") as fh:
        fh.write("run\tsection\tcontrast\tkey\tvalue\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print("\nwrote %s.tsv (%d rows)" % (a.out, len(rows)))


if __name__ == "__main__":
    main()
