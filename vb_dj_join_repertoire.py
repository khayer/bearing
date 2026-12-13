#!/usr/bin/env python3
# vb_dj_join_repertoire.py
# Authors: Katharina E. Hayer (Nina) with Claude (Fable 5.2), co-created
# Version: 1.1   Date: 2026-12-13
# 1.1: --exclude (segments left out of gate and comparison, e.g. one altered in a replicate set)
# Purpose: R4 of the repertoire line - does a V segment's contact preference for the DJb2
#   over the DJb1 module (capture Hi-C) go with the module it joins in the repertoire?
#   Inputs: PREFIX.per_v.tsv of vb_dj_contact_ratio.py 1.1 (raw counts and O/E per
#   replicate) and rep.module_per_v.tsv of repertoire_vj_tables.py.
#
# ORDER OF WORK, fixed before any result was seen (2026-12-13):
#   1. Units. V segments whose counts are identical in every replicate share their bins
#      (5 kb bins) and are merged into one unit; repertoire counts of the members are added.
#   2. Reliability gate. The contact log2 ratio is computed separately for two sets of
#      replicates (--set-a, --set-b, e.g. R1KO and V1TxS). Their Spearman correlation over
#      the usable units must be at least --min-reliability (default 0.5). The repertoire has
#      the same kind of check behind it (two labs, Spearman 0.81).
#   3. Only if the gate passes: Spearman of the pooled contact ratio with the repertoire
#      log2 odds (DJb2 vs DJb1), its permutation p, and the partial Spearman given position.
#      If the gate fails the comparison is NOT printed unless --allow-exploratory is given,
#      and it is then labelled exploratory.
#   Usable unit = not a pseudogene, at least --min-contacts raw contacts over both anchors
#   and all replicates, and at least --min-templates repertoire templates.
#   Contact ratio of a replicate set = (sum obs2 / sum exp2) / (sum obs1 / sum exp1), with
#   exp = obs / (O/E) per replicate, so deep replicates count for more.
#   Caveat that stays whatever the result: neighbouring units can still share part of their
#   bins, so the permutation p is somewhat optimistic.
# Optional: --tko PREFIX.per_v.tsv of a second genotype: paired shift of the contact ratio
#   against the pooled reference, with the sign test. A deletion inside an anchor window
#   changes what can be captured there; read a shift with that in mind.
# Usage:
#   python vb_dj_join_repertoire.py --contact vb_dj_WT4_5kb.per_v.tsv \
#     --set-a R1KO_rep1,R1KO_rep2 --set-b V1TxS_rep1,V1TxS_rep2 \
#     --repertoire rep.module_per_v.tsv --rep-groups WT_Bassing,WT_Oltz \
#     --tko vb_dj_RCTKO_5kb.per_v.tsv --out vb_dj_vs_repertoire_5kb
# ASCII only. Reads real tables; makes up nothing.

import argparse
import csv
import math
import sys

import numpy as np
from scipy import stats


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def set_ratio(row, labels):
    """log2 of pooled O/E to DJb2 over pooled O/E to DJb1, and the raw contacts used."""
    o1 = o2 = e1 = e2 = 0.0
    for lab in labels:
        a, b = fnum(row["obs_dj1_" + lab]), fnum(row["obs_dj2_" + lab])
        x, y = fnum(row["oe_dj1_" + lab]), fnum(row["oe_dj2_" + lab])
        if not (np.isfinite(x) and np.isfinite(y) and x > 0 and y > 0):
            continue
        o1 += a
        o2 += b
        e1 += a / x
        e2 += b / y
    if o1 <= 0 or o2 <= 0 or e1 <= 0 or e2 <= 0:
        return float("nan"), o1 + o2
    return math.log((o2 / e2) / (o1 / e1), 2), o1 + o2


def perm_p(x, y, n, rng):
    rho = stats.spearmanr(x, y)[0]
    ge = sum(abs(stats.spearmanr(x, rng.permutation(y))[0]) >= abs(rho) - 1e-12
             for _ in range(n))
    return rho, (1.0 + ge) / (1.0 + n)


def partial(x, y, z):
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    A = np.vstack([rz, np.ones(len(rz))]).T
    ex = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
    ey = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
    return float(np.corrcoef(ex, ey)[0, 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--contact", required=True)
    ap.add_argument("--set-a", required=True)
    ap.add_argument("--set-b", required=True)
    ap.add_argument("--repertoire", required=True)
    ap.add_argument("--rep-groups", default="WT_Bassing,WT_Oltz")
    ap.add_argument("--tko", default=None)
    ap.add_argument("--exclude", default="", help="comma list of genes, case-insensitive")
    ap.add_argument("--min-contacts", type=float, default=200)
    ap.add_argument("--min-templates", type=float, default=500)
    ap.add_argument("--min-reliability", type=float, default=0.5)
    ap.add_argument("--allow-exploratory", action="store_true")
    ap.add_argument("--n-perm", type=int, default=10000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rng = np.random.default_rng(20261213)
    A, B = a.set_a.split(","), a.set_b.split(",")
    labs = A + B

    con = read_tsv(a.contact)
    for lab in labs:
        if "obs_dj1_" + lab not in con[0]:
            sys.exit("replicate %s is not in %s (needs vb_dj_contact_ratio.py 1.1)"
                     % (lab, a.contact))
    rep = {}
    pseudo = {}
    for r in read_tsv(a.repertoire):
        if r["group"] in a.rep_groups.split(","):
            d = rep.setdefault(r["gene"], [0.0, 0.0])
            d[0] += fnum(r["n_dj1"])
            d[1] += fnum(r["n_dj2"])
            pseudo[r["gene"]] = r["pseudogene"] == "1"

    # 1. units: identical counts in every replicate = same bins
    units = {}
    for r in con:
        key = tuple(r["obs_dj%d_%s" % (k, lab)] for lab in labs for k in (1, 2))
        units.setdefault(key, []).append(r)
    rows = []
    for key, members in units.items():
        r0 = members[0]
        names = [m["gene"] for m in members]
        n1 = sum(rep.get(g, [0, 0])[0] for g in names)
        n2 = sum(rep.get(g, [0, 0])[1] for g in names)
        la, ca = set_ratio(r0, A)
        lb, cb = set_ratio(r0, B)
        lp, cp = set_ratio(r0, labs)
        rows.append(dict(unit="+".join(names), mid=fnum(r0["mid"]),
                         pseudo=all(pseudo.get(g, True) for g in names),
                         contacts=cp, ratio_a=la, ratio_b=lb, ratio_pooled=lp,
                         n_dj1=n1, n_dj2=n2,
                         rep_log2odds=(math.log((n2 + 0.5) / (n1 + 0.5), 2)
                                       if n1 + n2 > 0 else float("nan"))))
    excl = set(g.strip().lower() for g in a.exclude.split(",") if g.strip())
    use = [r for r in rows if not r["pseudo"]
           and not any(g.lower() in excl for g in r["unit"].split("+")) and r["contacts"] >= a.min_contacts
           and r["n_dj1"] + r["n_dj2"] >= a.min_templates
           and all(np.isfinite(r[k]) for k in ("ratio_a", "ratio_b", "ratio_pooled"))]
    for r in rows:
        r["used"] = int(r in use)

    out = []
    out.append("units %d (from %d V segments); usable %d (functional, >= %g contacts, "
               ">= %g templates)" % (len(rows), len(con), len(use), a.min_contacts,
                                     a.min_templates))
    if len(use) < 8:
        out.append("STOP: fewer than eight usable units")
        print("\n".join(out))
        sys.exit(1)
    xa = np.array([r["ratio_a"] for r in use])
    xb = np.array([r["ratio_b"] for r in use])
    rel, prel = stats.spearmanr(xa, xb)
    ok = rel >= a.min_reliability
    out.append("2. reliability of the contact ratio, set A against set B: Spearman %.3f "
               "(p %.3g, n %d); gate %.2f -> %s" % (rel, prel, len(use), a.min_reliability,
                                                   "PASS" if ok else "FAIL"))
    if ok or a.allow_exploratory:
        tag = "" if ok else "EXPLORATORY (gate failed): "
        x = np.array([r["ratio_pooled"] for r in use])
        y = np.array([r["rep_log2odds"] for r in use])
        z = np.array([r["mid"] for r in use])
        rho, p = perm_p(x, y, a.n_perm, rng)
        out.append("3. %scontact ratio against repertoire log2 odds: Spearman %.3f, "
                   "permutation p %.4g, n %d" % (tag, rho, p, len(use)))
        out.append("   %spartial Spearman given position: %.3f" % (tag, partial(x, y, z)))
        out.append("   %sposition alone against repertoire: Spearman %.3f; against the "
                   "contact ratio: %.3f" % (tag, stats.spearmanr(z, y)[0],
                                             stats.spearmanr(z, x)[0]))
    else:
        out.append("3. not computed: the contact ratio does not reproduce between the two "
                   "replicate sets, so a comparison with the repertoire would not mean "
                   "anything. This is the result to report.")
    if a.tko:
        tk = {r["gene"]: r for r in read_tsv(a.tko)}
        tl = [c[len("obs_dj1_"):] for c in next(iter(tk.values()))
              if c.startswith("obs_dj1_") and c != "obs_dj1_total"]
        d = []
        for r in use:
            g = r["unit"].split("+")[0]
            if g in tk:
                lt, ct = set_ratio(tk[g], tl)
                r["ratio_tko"] = lt
                if np.isfinite(lt) and ct >= a.min_contacts:
                    d.append(lt - r["ratio_pooled"])
        if d:
            d = np.array(d)
            pos = int((d > 0).sum())
            out.append("TKO (%s): contact ratio shift against the reference, n %d units: "
                       "mean %.3f log2 (SD %.3f); %d of %d towards DJb2; sign test p %.3g"
                       % (",".join(tl), d.size, d.mean(), d.std(ddof=1), pos, d.size,
                          stats.binomtest(pos, d.size, 0.5).pvalue))
    print("\n".join(out))
    with open(a.out + ".summary.txt", "w") as fh:
        fh.write("\n".join(out) + "\n")
    keys = ["unit", "mid", "pseudo", "used", "contacts", "ratio_a", "ratio_b",
            "ratio_pooled", "ratio_tko", "n_dj1", "n_dj2", "rep_log2odds"]
    with open(a.out + ".units.tsv", "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in sorted(rows, key=lambda r: r["mid"]):
            fh.write("\t".join(("%.4g" % r[k]) if isinstance(r.get(k), float)
                               else str(r.get(k, "NA")) for k in keys) + "\n")


if __name__ == "__main__":
    main()
