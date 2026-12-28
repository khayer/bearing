#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : filter_main_chroms.py
# Version  : 1.0.0
# Date     : 2026-12-27
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Restrict the tested bins of a finished BEARING run to the main
# chromosomes (default chr1-19 and chrX: no chrM, no chrY, no unplaced or
# random contigs) and recompute the Benjamini-Hochberg correction over the
# bins that are kept. No rerun: the raw p-values are taken as they are.
#
# What this does and does not change
#   - pval is NOT changed. It was computed against the pooled permutation
#     null of the run, which still contains permuted bins of the dropped
#     chromosomes. Their share of the null is not measured here.
#   - pval_adj_bh and significant_fdr<alpha> ARE recomputed, with the same
#     formula as bearing_pvalue.py (bh_fdr), over the kept bins only.
#   - As a check, BH is also recomputed over ALL bins and compared with the
#     column in the file (column bh_check of the summary: "ok" if the count
#     of significant bins is identical).
#
# Input : <FOLDER>/pvalue/diff_*.stats.tsv of each --run LABEL=FOLDER
# Output: <OUT>.summary.tsv   one row per run and contrast
#         <OUT>.dropped_sig.tsv   the BH-significant bins that were dropped
#         with --write-stats also
#         <OUT>_<LABEL>/diff_<A>_vs_<B>.main.stats.tsv  (same columns as the
#         input, two columns replaced, dropped rows removed)
# Reads the results folders only; writes only under --out. ASCII-only.
#
# Usage:
#   python3 filter_main_chroms.py \
#       --run newlibs=results_dn_r67_ctcf0821_prior1_n100_l1 \
#       --out /mnt/isilon/bassing_lab/integration_paper/main_chroms_2026-12-27/main \
#       --write-stats
import argparse
import glob
import os
import re
import sys

import numpy as np

VERSION = "1.0.0"
DEFAULT_KEEP = r"^chr([0-9]+|X)$"


def bh_fdr(pvals, alpha):
    """Benjamini-Hochberg, as bearing_pvalue.py bh_fdr (same arithmetic;
    the right-to-left running minimum is vectorised)."""
    n = len(pvals)
    if n == 0:
        return np.zeros(0, dtype=bool), np.zeros(0)
    order = np.argsort(pvals)
    ranks = np.empty(n, dtype=np.int64)
    ranks[order] = np.arange(1, n + 1)
    adj = np.minimum(1.0, pvals * n / ranks)
    s = adj[order]
    s = np.minimum.accumulate(s[::-1])[::-1]
    adj[order] = s
    return adj <= alpha, adj


def chrom_class(c):
    if c == "chrM" or c == "chrMT" or c == "MT":
        return "chrM"
    if c == "chrY":
        return "chrY"
    return "other"


def read_columns(path):
    """Pass 1: chromosome, pval and the significance column of every row."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_c = header.index("chrom")
            i_p = header.index("pval")
            i_a = header.index("pval_adj_bh")
        except ValueError:
            sys.exit("ERROR: %s lacks chrom / pval / pval_adj_bh in its header" % path)
        sig_cols = [k for k, h in enumerate(header) if h.startswith("significant_fdr")]
        if len(sig_cols) != 1:
            sys.exit("ERROR: %s: expected one significant_fdr<alpha> column, found %d"
                     % (path, len(sig_cols)))
        i_s = sig_cols[0]
        alpha = float(header[i_s][len("significant_fdr"):])
        chroms, pv, sig = [], [], []
        need = max(i_c, i_p, i_a, i_s)
        for ln, line in enumerate(fh, 2):
            f = line.rstrip("\n").split("\t")
            if len(f) <= need:
                sys.exit("ERROR: %s line %d has %d fields (truncated file?)" % (path, ln, len(f)))
            chroms.append(f[i_c])
            pv.append(float(f[i_p]))
            sig.append(f[i_s] == "1")
    return header, (i_c, i_p, i_a, i_s), alpha, np.array(chroms), np.array(pv), np.array(sig, dtype=bool)


def main():
    ap = argparse.ArgumentParser(description="Keep main-chromosome bins of BEARING p-value tables and recompute BH")
    ap.add_argument("--run", action="append", required=True, metavar="LABEL=FOLDER",
                    help="results folder of a run (repeat for several runs)")
    ap.add_argument("--out", required=True, help="output prefix (folder is created)")
    ap.add_argument("--keep-regex", default=DEFAULT_KEEP,
                    help="chromosomes to keep (default %s = chr1-19 and chrX in mouse)" % DEFAULT_KEEP)
    ap.add_argument("--pattern", default="pvalue/diff_*.stats.tsv",
                    help="tables to read, relative to the run folder")
    ap.add_argument("--fdr", type=float, default=None,
                    help="BH level (default: the level in the column name of each table)")
    ap.add_argument("--write-stats", action="store_true",
                    help="also write the filtered tables (<OUT>_<LABEL>/...main.stats.tsv)")
    a = ap.parse_args()

    keep_re = re.compile(a.keep_regex)
    outdir = os.path.dirname(os.path.abspath(a.out))
    os.makedirs(outdir, exist_ok=True)

    summ = open(a.out + ".summary.tsv", "w")
    summ.write("\t".join([
        "run", "contrast", "fdr", "tested_all", "tested_kept", "dropped_chrM", "dropped_chrY",
        "dropped_other", "pct_dropped", "bh_sig_all_file", "bh_sig_all_recomputed", "bh_check",
        "bh_sig_kept_file", "bh_sig_kept_new", "gained", "lost", "dropped_sig_chrM",
        "dropped_sig_chrY", "dropped_sig_other", "min_padj_kept_new"]) + "\n")
    drop = open(a.out + ".dropped_sig.tsv", "w")
    drop_header_done = False

    n_tables = 0
    for spec in a.run:
        if "=" not in spec:
            sys.exit("ERROR: --run needs LABEL=FOLDER, got %r" % spec)
        label, folder = spec.split("=", 1)
        if not os.path.isdir(folder):
            sys.exit("ERROR: run folder not found: %s" % folder)
        tables = sorted(glob.glob(os.path.join(folder, a.pattern)))
        if not tables:
            sys.exit("ERROR: no table matches %s in %s" % (a.pattern, folder))
        for path in tables:
            n_tables += 1
            name = os.path.basename(path)
            contrast = name[:-len(".stats.tsv")] if name.endswith(".stats.tsv") else name
            if contrast.startswith("diff_"):
                contrast = contrast[len("diff_"):]
            header, (i_c, i_p, i_a, i_s), alpha_file, chroms, pv, sig_file = read_columns(path)
            alpha = a.fdr if a.fdr is not None else alpha_file
            uniq = np.unique(chroms)
            keep_names = set(c for c in uniq if keep_re.match(c))
            keep = np.isin(chroms, sorted(keep_names))
            cls = {c: chrom_class(c) for c in uniq if c not in keep_names}
            n_all, n_keep = len(pv), int(keep.sum())
            if n_keep == 0:
                sys.exit("ERROR: %s: no bin left after the filter %r" % (path, a.keep_regex))

            rej_all, _ = bh_fdr(pv, alpha)
            rej_keep, adj_keep = bh_fdr(pv[keep], alpha)
            sig_keep_file = sig_file[keep]
            check = "ok" if int(rej_all.sum()) == int(sig_file.sum()) else "DIFFERS"

            dcount = {"chrM": 0, "chrY": 0, "other": 0}
            dsig = {"chrM": 0, "chrY": 0, "other": 0}
            for c, k in cls.items():
                m = chroms == c
                dcount[k] += int(m.sum())
                dsig[k] += int((m & sig_file).sum())

            summ.write("\t".join(str(x) for x in [
                label, contrast, "%g" % alpha, n_all, n_keep, dcount["chrM"], dcount["chrY"],
                dcount["other"], "%.4f" % (100.0 * (n_all - n_keep) / n_all),
                int(sig_file.sum()), int(rej_all.sum()), check,
                int(sig_keep_file.sum()), int(rej_keep.sum()),
                int((rej_keep & ~sig_keep_file).sum()), int((~rej_keep & sig_keep_file).sum()),
                dsig["chrM"], dsig["chrY"], dsig["other"], "%.6e" % adj_keep.min()]) + "\n")
            summ.flush()
            print("%s %s: tested %d -> %d, BH %d -> %d (%s)" % (
                label, contrast, n_all, n_keep, int(sig_file.sum()), int(rej_keep.sum()), check),
                file=sys.stderr)

            # pass 2: dropped significant rows, and the filtered table
            out_fh = None
            if a.write_stats:
                d = "%s_%s" % (a.out, label)
                os.makedirs(d, exist_ok=True)
                base = name[:-len(".stats.tsv")] if name.endswith(".stats.tsv") else name
                out_fh = open(os.path.join(d, base + ".main.stats.tsv"), "w")
                h2 = list(header)
                h2[i_s] = "significant_fdr%g" % alpha if a.fdr is not None else header[i_s]
                out_fh.write("\t".join(h2) + "\n")
            with open(path) as fh:
                fh.readline()
                j = 0
                for i, line in enumerate(fh):
                    if keep[i]:
                        if out_fh is not None:
                            f = line.rstrip("\n").split("\t")
                            f[i_a] = "%.6e" % adj_keep[j]
                            f[i_s] = "1" if rej_keep[j] else "0"
                            out_fh.write("\t".join(f) + "\n")
                        j += 1
                    elif sig_file[i]:
                        if not drop_header_done:
                            drop.write("run\tcontrast\t" + "\t".join(header) + "\n")
                            drop_header_done = True
                        drop.write("%s\t%s\t%s" % (label, contrast, line))
            if out_fh is not None:
                out_fh.close()

    summ.close()
    if not drop_header_done:
        drop.write("# no BH-significant bin was dropped\n")
    drop.close()
    print("filter_main_chroms.py %s: %d table(s); kept %s; wrote %s.summary.tsv and %s.dropped_sig.tsv%s"
          % (VERSION, n_tables, a.keep_regex, a.out, a.out,
             " and the filtered tables" if a.write_stats else ""), file=sys.stderr)


if __name__ == "__main__":
    main()
