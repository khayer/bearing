#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : gene_level_grouping.py
# Version  : 1.1.0
# Date     : 2027-01-01
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# What would a GENE-LEVEL integration of the same libraries show?
#
# Question (Nina, 2026-12-30, defense preparation): if every assay is
# summarised per gene, as cohort studies do (expression per gene, chromatin
# signal at the promoter counted for that gene), do the conditions still
# separate, and what does such an analysis miss?
#
# RECYCLED, not rewritten (repo root; run this script from there):
#   bigwig_correlation.py   read_sheet (sheet + --base-dir), rank_columns,
#                           write_matrix; the output files below have ITS
#                           format, so that
#   sample_grouping.py      runs UNCHANGED on <out>.chromstats.npz and gives
#                           the same nearest-neighbour counts, margins and
#                           chromosome-bootstrap intervals as for the 5 kb
#                           windows (readout of 2026-12-28)
#   housekeeping_gene_body.py  bh_adjust (BH as bearing_pvalue.py), and the
#                           rule "a gene = first to last annotated base of
#                           its GTF lines; a bin belongs where its start is"
#   ephb6_gene_edger.R      is the count-based gene-level TEST (model
#                           pair_DN_EbKO, cell_types). This script makes NO
#                           p-value per gene: two BigWig means per condition
#                           do not support one.
# NEW here: the per-gene feature table for ALL genes, and the split of the
# tested bins into annotated and unannotated.
#
# Per gene (GTF, kept chromosomes, default autosomes) and sample, five
# features:
#   RNA       mean signal per base over the gene body on the track of the
#             gene's own strand (+ gene: the "RNAseq +" track; - gene: the
#             "RNAseq -" track, as a positive number)
#   ATAC, CTCF, Cohesin, H3K27ac
#             mean signal per base in the promoter window, TSS - UP to
#             TSS + DOWN on the gene's strand (default 1000 / 500)
# Missing coverage counts as 0 (as everywhere in the pipeline). Genes that
# are 0 in every sample and feature are dropped.
#
# Output (prefix --out):
#   <out>.genes.tsv         one row per gene, the 5 x samples values
#   <out>.spearman.tsv      Spearman between all "SAMPLE | ASSAY" columns
#                           over genes (format of bigwig_correlation.py)
#   <out>.chromstats.npz    per-chromosome rank sums and cross-products
#                           (format of bigwig_correlation.py 1.2.0)
#   <out>.contrast_A_vs_B.tsv  per gene and feature: condition means, log2
#                           ratio, and whether the replicates agree (both
#                           replicates of one condition above both of the
#                           other); for every --contrast
#   stdout                  the summary to paste
#
# With --stats TABLE ... (diff_*.stats.tsv, or the autosome .main.stats.tsv):
# of the tested bins, the bins with p < 0.05 and the BH-significant bins
# (BH recomputed over the kept chromosomes), how many lie in a gene body or
# promoter window of the GTF ("annotated") and how many do not; the same
# inside --locus. A gene-level analysis cannot report the second kind.
# 1.1.0: two more columns, in_promoter and in_pc_promoter = the bin start
# lies in a promoter window (of any gene / of a protein-coding gene). This
# is all that a promoter-based chromatin summary reads; a bin in a gene body
# but in no promoter window is seen by the RNA feature only.
# --stats-only makes this table without opening a BigWig (needs --gtf and
# --stats; no --sheet, no --out).
#
# History: 1.0.0 (2026-12-30) first version; run on the production sheet,
#   readout claude/gene_level_readout_2027-01-01.md (expectations a and d
#   NOT met, b met at the point only, c met).
# 1.1.0 (2027-01-01) promoter columns and --stats-only. No expectation is
#   set for the promoter columns.
#
# EXPECTATIONS, fixed 2026-12-30 before any real output (Claude; Nina
# agrees with (a)):
# (a) Cell types separate at gene level: in sample_grouping.py on this npz,
#     track sets "all" and "no_RNA" have nn_merged = 10 of 10.
# (b) RNA alone does better per gene than per 5 kb window (7 of 10 there):
#     RNA_only nn_merged at least 9 of 10. If not, the statement "gene-level
#     RNA alone separates the cell types" is wrong and is withdrawn.
# (c) DN and EbKO are NOT separated genome-wide: on "all", the margin of DN
#     or of EbKO is zero or negative.
# (d) In DN vs EbKO the gene-level table does see the recombination center
#     IF the lab GTF annotates its features: at least one feature inside
#     chr6:41,500,000-41,567,200 among the 25 largest replicate-consistent
#     RNA changes. If the GTF has no feature there, that is the finding.
# No expectation is set for the annotated / unannotated split.
#
# Tested on toy data only (--selftest). ASCII-only source.
# Needs pyBigWig, numpy, scipy. Reads only; writes only under --out.
#
# Usage (from the repo root):
#   python3 gene_level_grouping.py \
#       --sheet workflow/config/samples_dn_r67_ctcf0821.tsv \
#       --base-dir /mnt/isilon/bassing_lab/integration_paper/bearing \
#       --gtf workflow/resources/gencode.vM23.annotation_modified_overlaps_removed_sorted.gtf \
#       --contrast DN,EbKO --contrast DN,DP \
#       --stats <regen>/auto_newlibs/diff_DN_vs_EbKO.main.stats.tsv ... \
#       --out <folder>/gene_level
import argparse
import os
import re
import sys

import numpy as np

VERSION = "1.1.0"
ASSAYS = ["RNA", "ATAC", "CTCF", "Cohesin", "H3K27ac"]


def read_genes(gtf, keep):
    """{gene key: [chrom, start0, end, strand, name, biotype]} from all GTF
    lines of a gene (first to last annotated base), kept chromosomes only."""
    pid = re.compile(r'gene_id "([^"]+)"')
    pname = re.compile(r'gene_name "([^"]+)"')
    ptype = re.compile(r'gene_(?:type|biotype) "([^"]+)"')
    out = {}
    with open(gtf) as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            f = l.rstrip("\n").split("\t")
            if len(f) < 9 or not keep.match(f[0]) or f[6] not in "+-":
                continue
            mi, mn = pid.search(f[8]), pname.search(f[8])
            key = mi.group(1) if mi else (mn.group(1) if mn else None)
            if key is None:
                continue
            s, e = int(f[3]) - 1, int(f[4])
            g = out.get(key)
            if g is None:
                mt = ptype.search(f[8])
                out[key] = [f[0], s, e, f[6], mn.group(1) if mn else key, mt.group(1) if mt else "NA"]
            elif g[0] == f[0]:
                g[1], g[2] = min(g[1], s), max(g[2], e)
    return out


def promoter(g, up, down, chrom_len):
    c, s, e, strand = g[0], g[1], g[2], g[3]
    a, b = (s - up, s + down) if strand == "+" else (e - down, e + up)
    a = max(0, a)
    if chrom_len:
        b = min(b, chrom_len)
    return a, max(b, a + 1)


def mean_with_zeros(h, have, c, s, e):
    """Mean per base over [s, e) with uncovered bases as 0, absolute value."""
    if c not in have or s >= have[c]:
        return 0.0
    e2 = min(e, have[c])
    if e2 <= s:
        return 0.0
    m = h.stats(c, s, e2, type="mean", exact=True)[0]
    if m is None or m != m:
        return 0.0
    cov = h.stats(c, s, e2, type="coverage", exact=True)[0] or 0.0
    return abs(float(m)) * float(cov) * (e2 - s) / float(e - s)


def mean_by_intervals(h, have, c, s, e):
    """The same number the slow way (as housekeeping_gene_body.py); used by
    --selftest to check mean_with_zeros."""
    if c not in have:
        return 0.0
    tot = 0.0
    for i0, i1, v in (h.intervals(c, s, min(e, have[c])) or []):
        tot += abs(float(v)) * (min(i1, e) - max(i0, s))
    return tot / float(e - s)


def merged_intervals(genes, up, down, only=None, promoter_only=False):
    """{chrom: (starts, ends)} of gene bodies joined with promoter windows
    (or of the promoter windows alone), overlapping pieces merged."""
    by = {}
    for g in genes.values():
        if only and g[5] != only:
            continue
        a, b = promoter(g, up, down, 0)
        by.setdefault(g[0], []).append((a, b) if promoter_only else (min(g[1], a), max(g[2], b)))
    out = {}
    for c, iv in by.items():
        iv.sort()
        ms, me = [iv[0][0]], [iv[0][1]]
        for s, e in iv[1:]:
            if s <= me[-1]:
                me[-1] = max(me[-1], e)
            else:
                ms.append(s)
                me.append(e)
        out[c] = (np.array(ms, dtype=np.int64), np.array(me, dtype=np.int64))
    return out


def inside(iv, chroms, starts):
    """Boolean per bin: bin start inside an interval of its chromosome."""
    res = np.zeros(len(starts), dtype=bool)
    chroms = np.asarray(chroms)
    for c in set(chroms.tolist()):
        if c not in iv:
            continue
        sel = np.where(chroms == c)[0]
        ms, me = iv[c]
        k = np.searchsorted(ms, starts[sel], side="right") - 1
        ok = k >= 0
        hit = np.zeros(len(sel), dtype=bool)
        hit[ok] = starts[sel][ok] < me[k[ok]]
        res[sel] = hit
    return res


def parse_region(text):
    m = re.match(r"^(\w+):([\d,]+)-([\d,]+)$", text)
    if not m:
        sys.exit("ERROR: region %r is not chrom:start-end" % text)
    return m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))


def stats_split(a, genes, keep, locus):
    """Tested bins, bins with p < 0.05 and BH-significant bins inside and
    outside the annotation; returns the printed rows."""
    from housekeeping_gene_body import bh_adjust
    iv_all = merged_intervals(genes, a.up, a.down)
    iv_pc = merged_intervals(genes, a.up, a.down, only="protein_coding")
    iv_pr = merged_intervals(genes, a.up, a.down, promoter_only=True)
    iv_ppr = merged_intervals(genes, a.up, a.down, only="protein_coding", promoter_only=True)
    out_rows = []
    print("\n## tested bins inside and outside the annotation (gene bodies joined with promoter windows;")
    print("## a bin counts where its start lies; BH recomputed over chromosomes matching %s)" % a.keep_regex)
    print("table\tscope\tset\tbins\tin_any_gene\toutside_any_gene\tin_protein_coding\toutside_protein_coding\tin_promoter\tin_pc_promoter")
    for path in a.stats:
        cs, st, pv = [], [], []
        with open(path) as fh:
            hd = fh.readline().rstrip("\n").split("\t")
            try:
                ic, isx, ipv = hd.index("chrom"), hd.index("start"), hd.index("pval")
            except ValueError:
                sys.exit("ERROR: %s lacks chrom / start / pval in its header (has: %s)" % (path, ",".join(hd[:12])))
            for l in fh:
                f = l.rstrip("\n").split("\t")
                if not keep.match(f[ic]):
                    continue
                cs.append(f[ic])
                st.append(int(f[isx]))
                pv.append(float(f[ipv]))
        st = np.array(st, dtype=np.int64)
        pv = np.array(pv, dtype=float)
        cs = np.array(cs)
        adj = bh_adjust(pv.copy())
        in_all = inside(iv_all, cs, st)
        in_pc = inside(iv_pc, cs, st)
        in_pr = inside(iv_pr, cs, st)
        in_ppr = inside(iv_ppr, cs, st)
        lab = os.path.basename(path)
        scopes = [("kept chromosomes", np.ones(len(pv), dtype=bool))]
        if locus:
            scopes.append((a.locus, (cs == locus[0]) & (st >= locus[1]) & (st < locus[2])))
        for sname, sc in scopes:
            for setname, sel in (("tested", sc), ("p<0.05", sc & (pv < 0.05)), ("BH<=%g" % a.fdr, sc & (adj <= a.fdr))):
                n = int(sel.sum())
                r = [lab, sname, setname, n, int((sel & in_all).sum()), int((sel & ~in_all).sum()),
                     int((sel & in_pc).sum()), int((sel & ~in_pc).sum()), int((sel & in_pr).sum()),
                     int((sel & in_ppr).sum())]
                out_rows.append(r)
                print("\t".join(str(t) for t in r))
    return out_rows


def run(a):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    try:
        from bigwig_correlation import read_sheet, rank_columns, write_matrix
        from housekeeping_gene_body import bh_adjust
    except ImportError as exc:
        sys.exit("ERROR: run this from the repo root (needs bigwig_correlation.py and "
                 "housekeeping_gene_body.py next to it): %s" % exc)
    import pyBigWig

    keep = re.compile(a.keep_regex)
    names = [t.strip() for t in a.tracks.split(",")]
    for need in (a.rna_plus, a.rna_minus):
        if need not in names:
            sys.exit("ERROR: track %r is not in --tracks (%s)" % (need, ", ".join(names)))
    chrom_len = {}
    if a.chrom_sizes:
        with open(a.chrom_sizes) as fh:
            for l in fh:
                f = l.split()
                if len(f) >= 2:
                    chrom_len[f[0]] = int(f[1])
    if a.stats_only:
        genes = read_genes(a.gtf, keep)
        if not genes:
            sys.exit("ERROR: no gene of the GTF is on a kept chromosome")
        print("# gene_level_grouping.py %s, --stats-only" % VERSION)
        print("# GTF %s: %d genes on chromosomes matching %s; promoter window TSS - %d to TSS + %d" % (
            os.path.basename(a.gtf), len(genes), a.keep_regex, a.up, a.down))
        return stats_split(a, genes, keep, parse_region(a.locus) if a.locus else None)
    rows = read_sheet(a.sheet, a.base_dir)
    if not rows:
        sys.exit("ERROR: no sample rows in %s" % a.sheet)
    genes = read_genes(a.gtf, keep)
    if a.biotype:
        genes = {k: g for k, g in genes.items() if g[5] == a.biotype}
    if not genes:
        sys.exit("ERROR: no gene of the GTF is on a kept chromosome")
    keys = sorted(genes, key=lambda k: (genes[k][0], genes[k][1], k))
    print("# gene_level_grouping.py %s" % VERSION)
    print("# GTF %s: %d genes on chromosomes matching %s%s" % (
        os.path.basename(a.gtf), len(keys), a.keep_regex, (", biotype " + a.biotype) if a.biotype else ""))
    print("# promoter window: TSS - %d to TSS + %d on the gene's strand; RNA: gene body, own strand" % (a.up, a.down))
    chrom_idx = {t: names.index(t) for t in ("ATAC", "CTCF", "Cohesin", "H3K27ac") if t in names}
    missing = [t for t in ("ATAC", "CTCF", "Cohesin", "H3K27ac") if t not in chrom_idx]
    if missing:
        sys.exit("ERROR: --tracks lacks %s; name the tracks ATAC, CTCF, Cohesin, H3K27ac" % ", ".join(missing))
    ip, im = names.index(a.rna_plus), names.index(a.rna_minus)
    prom = [promoter(genes[k], a.up, a.down, chrom_len.get(genes[k][0], 0)) for k in keys]

    labels, cond, cols = [], [], []
    for s, c, bws in rows:
        if len(bws) != len(names):
            sys.exit("ERROR: %s has %d BigWigs, --tracks has %d names" % (s, len(bws), len(names)))
        for p in bws:
            if not os.path.exists(p):
                sys.exit("ERROR: missing BigWig %s" % p)
        hs = [pyBigWig.open(p) for p in bws]
        hv = [h.chroms() for h in hs]
        v = np.zeros((len(keys), len(ASSAYS)))
        for j, k in enumerate(keys):
            g = genes[k]
            t = ip if g[3] == "+" else im
            v[j, 0] = mean_with_zeros(hs[t], hv[t], g[0], g[1], g[2])
            for q, nm in enumerate(ASSAYS[1:], 1):
                t2 = chrom_idx[nm]
                v[j, q] = mean_with_zeros(hs[t2], hv[t2], g[0], prom[j][0], prom[j][1])
        for h in hs:
            h.close()
        for q, nm in enumerate(ASSAYS):
            labels.append("%s | %s" % (s, nm))
            cond.append(c)
            cols.append(v[:, q])
        print("  read %s (%s)" % (s, c), flush=True)
    x = np.column_stack(cols)
    nz = (x != 0).any(axis=1)
    print("# genes with signal in at least one sample and feature: %d of %d" % (int(nz.sum()), len(keys)))
    keys = [k for k, f in zip(keys, nz) if f]
    x = x[nz]
    const = [labels[j] for j in range(x.shape[1]) if np.ptp(x[:, j]) == 0]
    if const:
        sys.exit("ERROR: column(s) without any signal: " + "; ".join(const))

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out + ".genes.tsv", "w") as fh:
        fh.write("gene_id\tgene_name\tchrom\tstart\tend\tstrand\tbiotype\t" + "\t".join(labels) + "\n")
        for k, r in zip(keys, x):
            g = genes[k]
            fh.write("\t".join([k, g[4], g[0], str(g[1]), str(g[2]), g[3], g[5]] + ["%.5g" % t for t in r]) + "\n")

    ranks = rank_columns(x)
    spear = np.corrcoef(ranks, rowvar=False)
    write_matrix(a.out + ".spearman.tsv", labels, spear)
    chroms = list(dict.fromkeys(genes[k][0] for k in keys))
    cid = np.array([chroms.index(genes[k][0]) for k in keys])
    cs_n, cs_sum, cs_cross = [], [], []
    for i in range(len(chroms)):
        rk = ranks[cid == i]
        cs_n.append(rk.shape[0])
        cs_sum.append(rk.sum(axis=0))
        cs_cross.append(rk.T @ rk)
    np.savez(a.out + ".chromstats.npz", labels=np.array(labels), chroms=np.array(chroms),
             n=np.array(cs_n, dtype=np.int64), sums=np.array(cs_sum), cross=np.array(cs_cross),
             what=np.array("Gene-level features"), bin_size=np.array(0))
    print("# wrote %s.genes.tsv, .spearman.tsv, .chromstats.npz (%d genes, %d chromosomes)" % (
        a.out, len(keys), len(chroms)))
    print("# next: python3 sample_grouping.py %s.chromstats.npz --out %s.grouping" % (a.out, a.out))

    samples = [s for s, _, _ in rows]
    scond = [c for _, c, _ in rows]
    locus = parse_region(a.locus) if a.locus else None
    for con in a.contrast:
        ca, cb = [t.strip() for t in con.split(",")]
        ia = [i for i, c in enumerate(scond) if c == ca]
        ib = [i for i, c in enumerate(scond) if c == cb]
        if len(ia) < 2 or len(ib) < 2:
            print("# contrast %s vs %s skipped: needs two samples per condition" % (ca, cb))
            continue
        print("\n## contrast %s vs %s (log2 ratio > 0 = higher in %s); no test, replicate agreement only" % (ca, cb, ca))
        print("feature\tgenes_with_signal\treplicates_agree\tagree_and_2fold\tagree_2fold_higher_in_%s\tin_locus_agree_2fold" % ca)
        table = [["gene_id", "gene_name", "chrom", "start", "end", "biotype"]]
        per = []
        for q, nm in enumerate(ASSAYS):
            va = x[:, [i * len(ASSAYS) + q for i in ia]]
            vb = x[:, [i * len(ASSAYS) + q for i in ib]]
            pos = np.concatenate([va, vb], axis=1)
            pos = pos[pos > 0]
            eps = float(np.percentile(pos, 5)) if len(pos) else 1.0
            lr = np.log2((va.mean(axis=1) + eps) / (vb.mean(axis=1) + eps))
            agree = (va.min(axis=1) > vb.max(axis=1)) | (vb.min(axis=1) > va.max(axis=1))
            has = (va.max(axis=1) > 0) | (vb.max(axis=1) > 0)
            big = agree & (np.abs(lr) >= 1)
            inl = np.zeros(len(keys), dtype=bool)
            if locus:
                inl = np.array([genes[k][0] == locus[0] and genes[k][2] > locus[1] and genes[k][1] < locus[2] for k in keys])
            print("%s\t%d\t%d\t%d\t%d\t%d" % (nm, int(has.sum()), int((agree & has).sum()), int(big.sum()),
                                           int((big & (lr > 0)).sum()), int((big & inl).sum())))
            per.append((nm, va.mean(axis=1), vb.mean(axis=1), lr, agree, big, inl))
            table[0] += ["%s_mean_%s" % (nm, ca), "%s_mean_%s" % (nm, cb), "%s_log2" % nm, "%s_agree" % nm]
        for j, k in enumerate(keys):
            g = genes[k]
            r = [k, g[4], g[0], str(g[1]), str(g[2]), g[5]]
            for nm, ma, mb, lr, agree, big, inl in per:
                r += ["%.5g" % ma[j], "%.5g" % mb[j], "%.3f" % lr[j], "1" if agree[j] else "0"]
            table.append(r)
        path = "%s.contrast_%s_vs_%s.tsv" % (a.out, ca, cb)
        with open(path, "w") as fh:
            for r in table:
                fh.write("\t".join(r) + "\n")
        for nm, ma, mb, lr, agree, big, inl in per:
            order = [j for j in np.argsort(-np.abs(lr)) if agree[j]][:a.top]
            print("# top %d %s changes with replicate agreement (rank gene log2 [* = in %s]):" % (a.top, nm, a.locus or "locus"))
            print("#   " + "; ".join("%d %s %+.2f%s" % (r + 1, genes[keys[j]][4], lr[j], " *" if inl[j] else "")
                                       for r, j in enumerate(order)))
            if locus:
                rank_of = {j: r + 1 for r, j in enumerate([j for j in np.argsort(-np.abs(lr)) if agree[j]])}
                hit = sorted((rank_of[j], genes[keys[j]][4], lr[j]) for j in np.where(inl & agree)[0])[:12]
                print("#   locus features with replicate agreement, best ranks: " +
                      ("; ".join("%d %s %+.2f" % t for t in hit) if hit else "none"))
        print("# wrote %s" % path)

    if a.stats:
        stats_split(a, genes, keep, locus)

def selftest():
    """Toy genome, 3 conditions x 2 replicates; checks the reading, the
    output format and the annotated / unannotated split."""
    import tempfile
    import pyBigWig
    rng = np.random.default_rng(7)
    d = tempfile.mkdtemp(prefix="glg_selftest_")
    sizes = [("chr1", 400000), ("chr2", 300000), ("chr3", 200000)]
    with open(os.path.join(d, "sizes"), "w") as fh:
        for c, n in sizes:
            fh.write("%s\t%d\n" % (c, n))
    genes, lines = [], []
    gi = 0
    for c, n in sizes:
        for s in range(5000, n - 12000, 13000):
            gi += 1
            strand = "+" if gi % 2 else "-"
            e = s + 6000
            genes.append((c, s, e, strand, "G%d" % gi))
            for feat, a0, a1 in (("gene", s, e), ("exon", s, s + 800), ("exon", e - 900, e)):
                lines.append('%s\ttoy\t%s\t%d\t%d\t.\t%s\t.\tgene_id "ID%d"; gene_type "%s"; gene_name "G%d";' % (
                    c, feat, a0 + 1, a1, strand, gi, "protein_coding" if gi % 3 else "lncRNA", gi))
    with open(os.path.join(d, "toy.gtf"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    base = rng.gamma(2.0, 1.0, size=len(genes))
    conds = {"DN": base, "EbKO": base.copy(), "DP": base * rng.gamma(2.0, 0.5, size=len(genes))}
    conds["EbKO"][3] = 0.0          # one gene off in EbKO only
    sheet = ["sample\tcondition\tbw"]
    for cname, lev in conds.items():
        for rep in (1, 2):
            paths = []
            for t in ("ATAC", "RNAp", "RNAm", "CTCF", "Cohesin", "H3K27ac"):
                p = os.path.join(d, "%s_rep%d_%s.bw" % (cname, rep, t))
                bw = pyBigWig.open(p, "w")
                bw.addHeader(sizes)
                for c, n in sizes:
                    st, en, va = [], [], []
                    for k, (gc, s, e, strand, _) in enumerate(genes):
                        if gc != c:
                            continue
                        lv = lev[k] * rng.lognormal(0.0, 0.15)
                        if t == "RNAp" and strand == "+":
                            st.append(s); en.append(e); va.append(lv)
                        elif t == "RNAm" and strand == "-":
                            st.append(s); en.append(e); va.append(-lv)
                        elif t not in ("RNAp", "RNAm"):
                            tss = s if strand == "+" else e
                            st.append(max(0, tss - 400)); en.append(tss + 300)
                            va.append(lv * (0.5 + rng.random()))
                    o = np.argsort(st)
                    st, en, va = [st[i] for i in o], [en[i] for i in o], [va[i] for i in o]
                    for i in range(1, len(st)):
                        st[i] = max(st[i], en[i - 1])
                    okk = [i for i in range(len(st)) if en[i] > st[i]]
                    if okk:
                        bw.addEntries([c] * len(okk), [int(st[i]) for i in okk], ends=[int(en[i]) for i in okk],
                                      values=[float(va[i]) for i in okk])
                bw.close()
                paths.append(p)
            sheet.append("%s_rep%d\t%s\t%s" % (cname, rep, cname, ",".join(paths)))
    with open(os.path.join(d, "sheet.tsv"), "w") as fh:
        fh.write("\n".join(sheet) + "\n")
    # a toy p-value table: half of the bins in genes, half in gaps
    with open(os.path.join(d, "diff.stats.tsv"), "w") as fh:
        fh.write("chrom\tstart\tend\tpval\n")
        truth = [0, 0]
        for c, s, e, _, _ in genes[:10]:
            fh.write("%s\t%d\t%d\t0.001\n" % (c, s + 1000, s + 1200)); truth[0] += 1
            fh.write("%s\t%d\t%d\t0.5\n" % (c, e + 3000, e + 3200)); truth[1] += 1
        for c, s, e, strand, _ in genes[:10]:
            t = s + 200 if strand == "+" else e - 400
            fh.write("%s\t%d\t%d\t0.001\n" % (c, t, t + 200)); truth[0] += 1
    # 1. the fast mean equals the interval mean
    h = pyBigWig.open(os.path.join(d, "DN_rep1_RNAm.bw"))
    hv = h.chroms()
    worst = 0.0
    for _ in range(300):
        c, n = sizes[rng.integers(0, 3)]
        s = int(rng.integers(0, n - 20000))
        e = s + int(rng.integers(50, 20000))
        worst = max(worst, abs(mean_with_zeros(h, hv, c, s, e) - mean_by_intervals(h, hv, c, s, e)))
    h.close()
    print("selftest 1: largest difference between fast and interval mean = %.3g" % worst)
    ok = worst < 1e-4
    # 2. full run
    out = os.path.join(d, "out", "toy")
    ns = argparse.Namespace(sheet=os.path.join(d, "sheet.tsv"), base_dir=None, gtf=os.path.join(d, "toy.gtf"),
                            tracks="ATAC,RNAp,RNAm,CTCF,Cohesin,H3K27ac", rna_plus="RNAp", rna_minus="RNAm",
                            up=1000, down=500, keep_regex="^chr[0-9]+$", biotype=None, chrom_sizes=os.path.join(d, "sizes"),
                            contrast=["DN,EbKO"], locus="chr1:0-50000", top=5, stats=[os.path.join(d, "diff.stats.tsv")],
                            fdr=0.05, out=out, stats_only=False)
    run(ns)
    ns.stats_only = True
    sr = run(ns)
    got = [r[3:] for r in sr if r[1] == "kept chromosomes" and r[2] == "tested"][0]
    print("selftest 4: tested bins [all, in gene, outside, in pc, outside pc, in promoter, in pc promoter] = %s "
          "(planted: 30 tested, 20 in a gene, 10 outside, 10 in a promoter)" % got)
    ok4 = got[0] == 30 and got[1] == 20 and got[2] == 10 and got[5] == 10
    z = np.load(out + ".chromstats.npz")
    m = np.loadtxt(out + ".spearman.tsv", skiprows=1, usecols=range(1, 31), delimiter="\t")
    ok = ok and m.shape == (30, 30) and np.allclose(np.diag(m), 1.0, atol=1e-4) and len(z["chroms"]) == 3
    print("selftest 2: matrix %s, %d chromosomes in the npz" % (m.shape, len(z["chroms"])))
    with open(out + ".contrast_DN_vs_EbKO.tsv") as fh:
        hd = fh.readline().rstrip("\n").split("\t")
        rowsx = [l.rstrip("\n").split("\t") for l in fh]
    j = hd.index("RNA_log2")
    best = max(rowsx, key=lambda r: abs(float(r[j])))
    print("selftest 3: largest RNA change is %s (planted: G4), truth of the bin split %s" % (best[1], truth))
    ok = ok and best[1] == "G4" and ok4
    print("SELFTEST %s (files in %s)" % ("PASSED" if ok else "FAILED", d))
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description="Gene-level summary of a BEARING sample sheet, in the format sample_grouping.py reads")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--sheet")
    ap.add_argument("--base-dir", default=None)
    ap.add_argument("--gtf")
    ap.add_argument("--chrom-sizes", default=None, help="optional; clips promoter windows at chromosome ends")
    ap.add_argument("--tracks", default="ATAC,RNAseq +,RNAseq -,CTCF,Cohesin,H3K27ac")
    ap.add_argument("--rna-plus", default="RNAseq +")
    ap.add_argument("--rna-minus", default="RNAseq -")
    ap.add_argument("--up", type=int, default=1000)
    ap.add_argument("--down", type=int, default=500)
    ap.add_argument("--keep-regex", default="^chr[0-9]+$", help="chromosomes kept (default: autosomes)")
    ap.add_argument("--biotype", default=None, help="keep only this gene_type (e.g. protein_coding)")
    ap.add_argument("--contrast", action="append", default=[], help="A,B (repeatable)")
    ap.add_argument("--locus", default="chr6:41500000-41567200",
                    help="window whose features are marked (default: recombination-center attribution window)")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--stats", nargs="*", default=[])
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--stats-only", action="store_true", help="only the annotation split of --stats; no BigWig is opened")
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    for need in (("gtf", "stats") if a.stats_only else ("sheet", "gtf", "out")):
        if not getattr(a, need):
            sys.exit("ERROR: --%s is required" % need)
    run(a)


if __name__ == "__main__":
    main()
