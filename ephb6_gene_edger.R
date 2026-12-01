#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# File     : ephb6_gene_edger.R
# Version  : 1.0.0
# Date     : 2026-12-01
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Gene-level edgeR (quasi-likelihood) of EbKO, C3KO and DP against DN from the
# pipeline's gene count table, to put a proper test behind "Ephb6 is lower in
# EbKO DN thymocytes" and to show the same gene in C3KO and DP for scale.
#
# logFC here is log2(group / DN): NEGATIVE means lower than DN.  (The bin-level
# validation tables use the opposite sign, positive = DN-higher.)
#
# The layout of the count table was not known when this was written, so the
# script prints what it finds and stops with a readable message if it cannot
# identify the gene column or a sample.  It accepts:
#   wide       genes in rows, one numeric column per sample
#   transposed samples in rows, one numeric column per gene
#   long       one row per (gene, sample) with a count column
# Rows named like HTSeq summary lines (__no_feature, N_unmapped, ...) are dropped.
#
# Usage:
#   Rscript ephb6_gene_edger.R all_gene_htseq_counts.csv [GTF] [out_prefix]
# The GTF is only used if the table carries Ensembl ids without gene names.
# NOT TESTED on real data (no R in the authoring environment).
# ASCII-only source.
suppressPackageStartupMessages(library(edgeR))

args <- commandArgs(trailingOnly = TRUE)
counts_csv <- if (length(args) >= 1) args[1] else "all_gene_htseq_counts.csv"
gtf <- if (length(args) >= 2) args[2] else ""
out_prefix <- if (length(args) >= 3) args[3] else "ephb6_gene_edger"

GROUPS <- list(DN = c("R1_3", "R1_4"), EbKO = c("EbKO_1", "EbKO_2"),
               C3KO = c("CBE3_1", "CBE3_2"), DP = c("DP_3", "DP_4"))
GENES <- c("Ephb6", "Trpv6", "Prss2", "Trbv31", "Usp18", "Ifi44", "Oasl2", "Isg15", "Irf7",
           "Actb", "Gapdh", "Cd4", "Cd8a")
ENS <- c(Ephb6 = "ENSMUSG00000029869", Trpv6 = "ENSMUSG00000029868", Trbv31 = "ENSMUSG00000076499")

say <- function(...) cat(sprintf(...), "\n", sep = "")

d <- read.csv(counts_csv, check.names = FALSE, stringsAsFactors = FALSE)
nm <- colnames(d)
nm[is.na(nm) | nm == ""] <- paste0("col", which(is.na(nm) | nm == ""))
colnames(d) <- make.unique(nm)
say("file %s: %d rows x %d columns", counts_csv, nrow(d), ncol(d))
say("first columns: %s", paste(head(colnames(d), 12), collapse = " | "))
say("first row    : %s", paste(substr(as.character(unlist(d[1, seq_len(min(8, ncol(d)))])), 1, 24),
                               collapse = " | "))

is_num <- vapply(d, is.numeric, logical(1))
# drop a written-out row index (0..n-1 or 1..n)
for (j in which(is_num)) {
  v <- d[[j]]
  if (!anyNA(v) && (all(v == seq_len(nrow(d))) || all(v == seq_len(nrow(d)) - 1))) is_num[j] <- NA
}
d <- d[, !is.na(is_num), drop = FALSE]
is_num <- vapply(d, is.numeric, logical(1))
wanted <- unlist(GROUPS, use.names = FALSE)

# ---------------------------------------------------------------- to genes x samples
if (sum(is_num) <= 2 && ncol(d) <= 8) {
  say("layout: long")
  chr_cols <- names(d)[!is_num]
  nuniq <- vapply(d[chr_cols], function(x) length(unique(x)), integer(1))
  samp_col <- chr_cols[which.min(nuniq)]
  gene_col <- chr_cols[which.max(nuniq)]
  num_cols <- names(d)[is_num]
  cnt_col <- num_cols[length(num_cols)]
  say("  gene column '%s', sample column '%s', count column '%s'", gene_col, samp_col, cnt_col)
  m <- unclass(xtabs(d[[cnt_col]] ~ d[[gene_col]] + d[[samp_col]]))
  ids <- data.frame(id = rownames(m), stringsAsFactors = FALSE)
} else if (nrow(d) < 3000 && ncol(d) > 5000) {
  say("layout: transposed (samples in rows)")
  samp <- d[[names(d)[!is_num][1]]]
  m <- t(as.matrix(d[, is_num, drop = FALSE]))
  colnames(m) <- samp
  ids <- data.frame(id = rownames(m), stringsAsFactors = FALSE)
} else {
  say("layout: wide (genes in rows)")
  ids <- d[, !is_num, drop = FALSE]
  if (ncol(ids) == 0) stop("no non-numeric column to use as gene identifier")
  m <- as.matrix(d[, is_num, drop = FALSE])
}
say("matrix: %d genes x %d samples; sample names start: %s", nrow(m), ncol(m),
    paste(head(colnames(m), 8), collapse = " | "))

# ---------------------------------------------------------------- gene labels
lab <- NULL
for (cn in names(ids)) if (any(ids[[cn]] == "Ephb6", na.rm = TRUE)) { lab <- ids[[cn]]; break }
if (is.null(lab)) {
  for (cn in names(ids)) {
    hit <- grepl("^ENSMUSG00000029869", ids[[cn]])
    if (any(hit)) {
      ens <- sub("\\..*$", "", ids[[cn]])
      lab <- ens
      if (nzchar(gtf) && file.exists(gtf)) {
        say("mapping Ensembl ids to names with %s", gtf)
        a <- readLines(pipe(sprintf("awk -F'\\t' '$3==\"gene\"{print $9}' %s", shQuote(gtf))))
        gid <- sub("\\..*$", "", sub('.*gene_id "([^"]+)".*', "\\1", a))
        gnm <- sub('.*gene_name "([^"]+)".*', "\\1", a)
        mp <- setNames(gnm, gid)
        lab <- ifelse(is.na(mp[ens]), ens, mp[ens])
      } else {
        for (g in names(ENS)) lab[ens == ENS[g]] <- g
        say("no GTF given: only %s carry names", paste(names(ENS), collapse = ", "))
      }
      break
    }
  }
}
if (is.null(lab)) stop("could not find Ephb6 (by name or ENSMUSG00000029869) in any identifier column; ",
                       "paste the lines printed above")
m[is.na(m)] <- 0
keep_row <- !grepl("^(__|N_)", lab) & !is.na(lab)
m <- m[keep_row, , drop = FALSE]
rownames(m) <- make.unique(as.character(lab[keep_row]))

# ---------------------------------------------------------------- samples
pick <- function(s) {
  cols <- colnames(m)
  hit <- cols[cols == s]
  if (length(hit) != 1) hit <- cols[grepl(paste0("(^|[^A-Za-z0-9])", s, "($|[^0-9A-Za-z])"), cols)]
  if (length(hit) > 1) {
    h2 <- hit[!grepl("numbered|selected|downsampled", hit)]
    if (length(h2) >= 1) hit <- h2
  }
  hit
}
found <- list()
for (g in names(GROUPS)) {
  cols <- character(0)
  for (s in GROUPS[[g]]) {
    h <- pick(s)
    if (length(h) == 1) cols <- c(cols, h)
    else say("  %s: %d matching columns%s", s, length(h),
             if (length(h)) paste0(" (", paste(h, collapse = ", "), ")") else "")
  }
  if (length(cols) == length(GROUPS[[g]])) found[[g]] <- cols
  else say("group %s skipped: not all samples identified uniquely", g)
}
if (!("DN" %in% names(found)) || length(found) < 2)
  stop("need DN and at least one other group; sample columns look like: ",
       paste(head(colnames(m), 30), collapse = ", "))
for (g in names(found)) say("%-5s %s", g, paste(found[[g]], collapse = ", "))

run <- function(groups, tag) {
  cols <- unlist(found[groups], use.names = FALSE)
  grp <- factor(rep(groups, lengths(found[groups])), levels = groups)
  y <- DGEList(counts = round(m[, cols, drop = FALSE]), group = grp)
  keep <- filterByExpr(y, group = grp)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ grp)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  say("\n================ model: %s   (%d genes tested; library sizes %s)", tag, nrow(y),
      paste(format(round(y$samples$lib.size / 1e6, 1)), collapse = " "))
  if ("Ephb6" %in% rownames(y)) {
    cp <- cpm(y)["Ephb6", ]
    say("Ephb6 CPM (TMM): %s", paste(sprintf("%s=%.2f", colnames(y), cp), collapse = "  "))
  } else say("Ephb6 did not pass filterByExpr in this model")
  for (k in 2:ncol(design)) {
    g <- groups[k]
    tt <- topTags(glmQLFTest(fit, coef = k), n = Inf, sort.by = "PValue")$table
    tt$rank <- seq_len(nrow(tt))
    say("\n--- %s vs DN, logFC = log2(%s / DN): %d genes at FDR < 0.05 (%d higher, %d lower in %s)",
        g, g, sum(tt$FDR < 0.05), sum(tt$FDR < 0.05 & tt$logFC > 0), sum(tt$FDR < 0.05 & tt$logFC < 0), g)
    sel <- tt[rownames(tt) %in% GENES, c("logFC", "logCPM", "PValue", "FDR", "rank")]
    sel <- sel[order(match(rownames(sel), GENES)), ]
    sel$fold <- round(2^sel$logFC, 2)
    print(format(sel, digits = 3))
    write.csv(tt, sprintf("%s_%s_%s_vs_DN.csv", out_prefix, tag, g))
  }
}

run(names(found), "all_groups")
if ("EbKO" %in% names(found)) run(c("DN", "EbKO"), "pair_DN_EbKO")
say("\nwrote %s_*.csv", out_prefix)
