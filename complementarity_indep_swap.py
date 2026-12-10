#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : benchmark/complementarity_indep_swap.py
# Version  : 1.0.0
# Date     : 2026-12-09
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic, Fable 5.2), co-created
# ----------------------------------------------------------------------
"""
Synthetic two-condition benchmark for the independent-track scores with the
replicate label-swap null (round 4, item S20; plan:
claude/genomewide_bench_plan_2026-12-09.md, part B).

EXPERIMENTAL, benchmark only. SIMULATED data only.

Nothing is reimplemented:
  * simulation, block plan, production BEARING arm (circular-shift null) and
    the per-assay arm come UNCHANGED from complementarity_benchmark.py 1.2.0
    (same random streams: seed for the simulation, seed + 1 for the shifts);
  * indep_scores, cross_sample_nzq (xs_match), cofactors_from_mats and
    swap_null_test come from dev/rna_dominance_diagnostic.py 1.6.0, the code
    that runs on the real data.

ARMS (one call set per arm, BH at --fdr)
  production_shift_l1   production scores, l1, circular-shift null (published)
  per_assay             moderated t per track, Simes + BH (published)
  production_swap_l1    production scores, l1, stratified swap null
  indep_swap_l1         indep scores, l1, swap null
  xsmi_swap_l1          xs_match_indep scores, l1, swap null   (PRIMARY)
  xsmi_swap_l1_nocoh    the same without the cohesin (RAD21) track

MODES
  run one cell : --outdir D [simulation options of complementarity_benchmark]
  pool a sweep : --summarize ROOT   (ROOT/<cell>/arms_per_type.tsv), writes
                 ROOT/indep_swap_table.tsv and prints the plan's B1-B3 check

OUTPUTS of one cell (--outdir)
  arms_per_type.tsv  type x arm: bins, called bins (block interiors; null bins)
  arms_fdr.tsv       arm: calls in no-change bins, all calls in scored bins
  summary.txt

ASCII only.
"""

import argparse
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
sys.path.insert(0, HERE)

import complementarity_benchmark as cb  # noqa: E402

VERSION = "1.0.0"
ARMS = ["production_shift_l1", "per_assay", "production_swap_l1",
        "indep_swap_l1", "xsmi_swap_l1", "xsmi_swap_l1_nocoh"]
PRIMARY = "xsmi_swap_l1"
COHESIN_COL = cb.TRACK_NAMES.index("RAD21")
CHROM = "chrSim"


def load_diagnostic():
    path = os.path.join(REPO, "dev", "rna_dominance_diagnostic.py")
    spec = importlib.util.spec_from_file_location("rna_dominance_diagnostic", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    for fn in ("indep_scores", "cross_sample_nzq", "cofactors_from_mats",
               "swap_null_test"):
        if not hasattr(mod, fn):
            sys.exit("ERROR: %s has no %s (needs version 1.6.0, found %s)"
                     % (path, fn, getattr(mod, "VERSION", "?")))
    return mod


def swap_called(rdd, sc, cols, n_strata, fdr, n):
    res = rdd.swap_null_test(sc["A_rep1"], sc["A_rep2"], sc["B_rep1"], sc["B_rep2"],
                             cols, n_strata)
    called = np.zeros(n, dtype=bool)
    called[res["tested"][res["q"] <= fdr]] = True
    return called, int(res["tested"].size), float((res["p"] < 0.05).mean())


def run_arms(samples, truth, args):
    rdd = load_diagnostic()
    n = truth["n"]
    allc = list(range(cb.N_TRACKS))
    noco = [i for i in allc if i != COHESIN_COL]
    calls, info = {}, {}

    bea = cb.run_bearing(samples, args, np.random.default_rng(args.seed + 1))
    calls["production_shift_l1"] = bea["l1"]["called"]
    info["production_shift_l1"] = (int(bea["l1"]["tested"].sum()), float("nan"))
    pa = cb.run_per_assay(samples, args)
    calls["per_assay"] = np.asarray(pa["called"], dtype=bool)
    info["per_assay"] = (n, float("nan"))

    prod = {s: cb.bearing_scores(x, args.min_signal, args.prior_strength)[0]
            for s, x in samples.items()}
    calls["production_swap_l1"], t, f = swap_called(rdd, prod, allc, args.swap_strata,
                                                    args.fdr, n)
    info["production_swap_l1"] = (t, f)

    cof = rdd.cofactors_from_mats({s: {CHROM: x} for s, x in samples.items()})
    ind = {s: rdd.indep_scores(x, cof)[0] for s, x in samples.items()}
    calls["indep_swap_l1"], t, f = swap_called(rdd, ind, allc, args.swap_strata,
                                               args.fdr, n)
    info["indep_swap_l1"] = (t, f)

    data = {s: (s[0], {CHROM: (None, x)}) for s, x in samples.items()}
    xs = rdd.cross_sample_nzq(data, match_sparsity=True)
    cofx = rdd.cofactors_from_mats(xs)
    xsi = {s: rdd.indep_scores(xs[s][CHROM], cofx)[0] for s in samples}
    calls["xsmi_swap_l1"], t, f = swap_called(rdd, xsi, allc, args.swap_strata,
                                              args.fdr, n)
    info["xsmi_swap_l1"] = (t, f)
    calls["xsmi_swap_l1_nocoh"], t, f = swap_called(rdd, xsi, noco, args.swap_strata,
                                                    args.fdr, n)
    info["xsmi_swap_l1_nocoh"] = (t, f)
    return calls, info


def evaluate(truth, calls):
    cfgs, ci = truth["cfgs"], truth["cfg_idx"]
    interior = truth["bclass"] == "interior"
    nullm = truth["bclass"] == "null"
    groups = [(ty, interior & np.isin(ci, [k for k, c in enumerate(cfgs)
                                            if c[1] == ty])) for ty in cb.TYPES]
    groups.append(("null_bins", nullm))
    fn_k = [k for k, c in enumerate(cfgs) if not cb.TRUE_CHANGE[c[1]]]
    nochange = nullm | (interior & np.isin(ci, fn_k))
    scored = nochange | (interior & (ci >= 0))
    trows, frows = [], []
    for arm in ARMS:
        c = calls[arm]
        for ty, m in groups:
            trows.append(dict(type=ty, arm=arm, n_bins=int(m.sum()),
                              n_called=int((c & m).sum())))
        frows.append(dict(arm=arm, false_calls=int((c & nochange).sum()),
                          all_calls=int((c & scored).sum())))
    return trows, frows


def write_tsv(path, rows):
    cols = list(rows[0])
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in fh if ln.strip()]


def _pct(a, b):
    return "%5.1f%%" % (100.0 * a / b) if b else "   n/a"


def table_text(trows, frows, title):
    types = cb.TYPES + ["null_bins"]
    out = [title, "", "called share of bins (block interiors; null_bins = clean null bins)",
           "%-22s" % "arm" + "".join("%13s" % t for t in types) + "%14s" % "empirical FDR"]
    for arm in ARMS:
        ln = "%-22s" % arm
        for ty in types:
            r = [x for x in trows if x["arm"] == arm and x["type"] == ty]
            ln += "%13s" % _pct(sum(int(x["n_called"]) for x in r),
                                sum(int(x["n_bins"]) for x in r))
        fr = [x for x in frows if x["arm"] == arm]
        fa = sum(int(x["false_calls"]) for x in fr)
        al = sum(int(x["all_calls"]) for x in fr)
        ln += "%14s" % ("%s (%d/%d)" % (_pct(fa, al).strip(), fa, al))
        out.append(ln)
    return "\n".join(out) + "\n"


def share(trows, arm, ty):
    r = [x for x in trows if x["arm"] == arm and x["type"] == ty]
    b = sum(int(x["n_bins"]) for x in r)
    return sum(int(x["n_called"]) for x in r) / b if b else float("nan")


def efdr(frows, arm):
    fr = [x for x in frows if x["arm"] == arm]
    al = sum(int(x["all_calls"]) for x in fr)
    return sum(int(x["false_calls"]) for x in fr) / al if al else 0.0


def summarize(root):
    cells = sorted(d for d in os.listdir(root)
                   if os.path.isfile(os.path.join(root, d, "arms_per_type.tsv")))
    if not cells:
        sys.exit("ERROR: no cells under %s" % root)
    settings = {}
    for c in cells:                       # tail<T>_depth<D>_seed<S>
        key = c.rsplit("_seed", 1)[0]
        settings.setdefault(key, []).append(c)
    txt, rows = [], []
    crit = dict(B1=[], B3=[], B2={"switch": [], "both": [], "onoff": []})
    for key in sorted(settings, key=lambda k: (k.split("_depth")[0],
                                               float(k.split("_depth")[1]))):
        tr, fr = [], []
        for c in settings[key]:
            tr += read_tsv(os.path.join(root, c, "arms_per_type.tsv"))
            fr += read_tsv(os.path.join(root, c, "arms_fdr.tsv"))
        txt.append(table_text(tr, fr, "== %s (pooled over %d seeds)"
                              % (key, len(settings[key]))))
        for arm in ARMS:
            r = dict(setting=key, arm=arm)
            for ty in cb.TYPES + ["null_bins"]:
                r[ty] = "%.4f" % share(tr, arm, ty)
            r["empirical_fdr"] = "%.4f" % efdr(fr, arm)
            rows.append(r)
        crit["B1"].append((key, efdr(fr, PRIMARY)))
        crit["B3"].append((key, efdr(fr, PRIMARY), efdr(fr, "per_assay")))
        for ty in crit["B2"]:
            crit["B2"][ty].append((key, share(tr, PRIMARY, ty),
                                   share(tr, "production_shift_l1", ty)))
    write_tsv(os.path.join(root, "indep_swap_table.tsv"), rows)
    n = len(settings)
    need = n if n < 6 else 5
    txt.append("== criteria for the primary arm %s (plan part B; %d settings)" % (PRIMARY, n))
    b1 = all(v <= 0.10 for _, v in crit["B1"])
    txt.append("B1 empirical FDR <= 0.10 in every setting: %s  [%s]"
               % ("MET" if b1 else "NOT MET",
                  ", ".join("%s %.3f" % kv for kv in crit["B1"])))
    b2 = True
    for ty, lst in crit["B2"].items():
        ok = sum(1 for _, a, b in lst if a >= b - 0.05)
        b2 = b2 and ok >= need
        txt.append("B2 %-6s primary >= production - 0.05 in %d of %d settings (need %d): %s  [%s]"
                   % (ty, ok, n, need, "MET" if ok >= need else "NOT MET",
                      ", ".join("%s %.2f vs %.2f" % x for x in lst)))
    ok3 = sum(1 for _, a, b in crit["B3"] if a <= b + 0.02)
    b3 = ok3 >= need
    txt.append("B3 empirical FDR <= per-assay + 0.02 in %d of %d settings (need %d): %s  [%s]"
               % (ok3, n, need, "MET" if b3 else "NOT MET",
                  ", ".join("%s %.3f vs %.3f" % x for x in crit["B3"])))
    txt.append("RESULT: %s" % ("PASS" if (b1 and b2 and b3) else "NOT A PASS"))
    out = "\n".join(txt) + "\n"
    with open(os.path.join(root, "indep_swap_summary.txt"), "w") as fh:
        fh.write(out)
    sys.stdout.write(out)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if "--summarize" in argv:
        summarize(argv[argv.index("--summarize") + 1])
        return
    ap = cb.build_parser()
    ap.add_argument("--swap-strata", type=int, default=10)
    args = ap.parse_args(argv)
    if args.reps != 2:
        sys.exit("ERROR: the swap null needs exactly two replicates (--reps 2)")
    if args.transform != "none":
        sys.exit("ERROR: --transform is not used here")
    args.cofactors = None
    os.makedirs(args.outdir, exist_ok=True)
    samples, truth = cb.simulate(args, np.random.default_rng(args.seed))
    calls, info = run_arms(samples, truth, args)
    trows, frows = evaluate(truth, calls)
    write_tsv(os.path.join(args.outdir, "arms_per_type.tsv"), trows)
    write_tsv(os.path.join(args.outdir, "arms_fdr.tsv"), frows)
    txt = table_text(trows, frows,
                     "complementarity_indep_swap.py %s  depth %g  rna-tail-sigma %g  seed %d  "
                     "FDR %g  swap strata %d" % (VERSION, args.depth, args.rna_tail_sigma,
                                                 args.seed, args.fdr, args.swap_strata))
    txt += "\ntested bins / share of tested bins with p < 0.05 (swap arms):\n"
    for arm in ARMS:
        txt += "  %-22s %8d  %s\n" % (arm, info[arm][0],
                                      "n/a" if info[arm][1] != info[arm][1]
                                      else "%.3f" % info[arm][1])
    with open(os.path.join(args.outdir, "summary.txt"), "w") as fh:
        fh.write(txt)
    sys.stdout.write(txt)


if __name__ == "__main__":
    main()
