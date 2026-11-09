#!/usr/bin/env Rscript
# Run competing differential-binding methods on one CLIP-DART-format dataset.
#
# Usage: Rscript run_competitors.R counts.tsv samples.tsv outdir control treatment \
#                 methods(comma-separated) flipper_tools_dir [min_ip_count] [block_col]
#
# block_col (optional): a sample-sheet column with a blocking factor (e.g. cell
# line) that varies within condition.  Interaction models then add block and
# block x IP terms, so differences in enrichment between blocks are not treated
# as replicate noise.  Flipper's own formula (~Reps + IP*Trt) has no block x IP
# term; with a block column its Reps factor is set to the block.
#
# Every method sees the same window universe (total IP reads >= min_ip_count)
# and is run with package defaults unless stated.  Output per method:
#   <outdir>/<method>.tsv   window_id, log2FC, pvalue, padj
#   <outdir>/<method>.time  elapsed seconds of the statistical fit
#
# Estimands (log2, treatment vs control):
#   deseq2_ip, edger_ip            change in IP signal (binding x substrate; no input)
#   deseq2_int, edger_int,
#   deseq2_int_paired              change in IP/input ratio, window-level input
#   dewseq                         same coefficient as deseq2_int, but DEWSeq's
#                                  one-sided (gain-only) test + overlap Bonferroni
#   flipper_ING, flipper_INF       Flipper's own process_differential():
#                                  ~Reps + IP*Trt, gene-/feature-level input,
#                                  MOR_hier size factors, fitType = "local"
suppressPackageStartupMessages({
  library(DESeq2); library(edgeR)
})
# Flipper's code requests the coefficient "IPIP.TrtTrt", which exists only when
# factor levels sort "Input" < "IP" (locale-aware collation, as on its authors'
# systems); the bare C locale sorts "IP" first.
invisible(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))
args <- commandArgs(trailingOnly = TRUE)
counts_f <- args[1]; samples_f <- args[2]; outdir <- args[3]
ctrl <- args[4]; trt <- args[5]
methods <- strsplit(args[6], ",")[[1]]
tools_dir <- args[7]
min_ip <- if (length(args) >= 8) as.numeric(args[8]) else 10
block_col <- if (length(args) >= 9 && nzchar(args[9])) args[9] else NULL
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cnt <- read.delim(counts_f, check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = c(window_id = "character", gene_id = "character"))
smp <- read.delim(samples_f, stringsAsFactors = FALSE)
smp <- smp[smp$condition %in% c(ctrl, trt), ]
smp$assay <- toupper(smp$assay)
ip_s <- smp$sample[smp$assay == "IP"]; in_s <- smp$sample[smp$assay == "IN"]
keep <- rowSums(as.matrix(cnt[, ip_s])) >= min_ip
cnt <- cnt[keep, ]
rownames(cnt) <- cnt$window_id
cond_of <- setNames(smp$condition, smp$sample)
rep_of <- setNames(if ("replicate" %in% names(smp)) smp$replicate else ave(seq_len(nrow(smp)),
                   smp$condition, smp$assay, FUN = seq_along), smp$sample)
block_of <- if (is.null(block_col)) NULL else setNames(as.character(smp[[block_col]]), smp$sample)
if (!is.null(block_of)) rep_of <- setNames(as.integer(factor(block_of[smp$sample])), smp$sample)

write_res <- function(name, wid, lfc, p, padj, secs) {
  out <- data.frame(window_id = wid, log2FC = lfc, pvalue = p, padj = padj)
  write.table(out, file.path(outdir, paste0(name, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(sprintf("%.4f", secs), file.path(outdir, paste0(name, ".time")))
}
fac_cond <- function(s) factor(ifelse(cond_of[s] == trt, "trt", "ctrl"), levels = c("ctrl", "trt"))

run_deseq2_ip <- function() {
  t0 <- proc.time()[["elapsed"]]
  cd <- data.frame(condition = fac_cond(ip_s), row.names = ip_s)
  dds <- DESeqDataSetFromMatrix(as.matrix(cnt[, ip_s]), cd, ~condition)
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, name = "condition_trt_vs_ctrl")
  write_res("deseq2_ip", rownames(r), r$log2FoldChange, r$pvalue, r$padj, proc.time()[["elapsed"]] - t0)
}

run_edger_ip <- function() {
  t0 <- proc.time()[["elapsed"]]
  y <- DGEList(as.matrix(cnt[, ip_s]))
  y <- calcNormFactors(y)
  X <- model.matrix(~fac_cond(ip_s))
  y <- estimateDisp(y, X)
  f <- glmQLFit(y, X)
  tt <- topTags(glmQLFTest(f, coef = 2), n = Inf, sort.by = "none")$table
  write_res("edger_ip", rownames(tt), tt$logFC, tt$PValue, tt$FDR, proc.time()[["elapsed"]] - t0)
}

both <- c(ip_s, in_s)
coldata_int <- function() {
  data.frame(assay = factor(ifelse(both %in% ip_s, "IP", "IN"), levels = c("IN", "IP")),
             condition = fac_cond(both),
             lysate = factor(paste(cond_of[both], rep_of[both], sep = "_")),
             row.names = both)
}

# blocked design: per-lysate effects + IP + IP x block + IP x treatment (target column "IPtrt")
blocked_matrix <- function(cd) {
  mm <- model.matrix(~lysate, cd)
  ip <- as.numeric(cd$assay == "IP")
  bl <- model.matrix(~factor(block_of[rownames(cd)]))[, -1, drop = FALSE]
  colnames(bl) <- paste0("IPblock", seq_len(ncol(bl)))
  cbind(mm, IP = ip, bl * ip, IPtrt = as.numeric(cd$assay == "IP" & cd$condition == "trt"))
}

dds_int_cache <- NULL
int_name <- if (is.null(block_col)) "assayIP.conditiontrt" else "IPtrt"
fit_deseq2_int <- function() {
  cd <- coldata_int()
  if (!is.null(block_col)) {
    dds <- DESeqDataSetFromMatrix(as.matrix(cnt[, both]), cd, ~1)
    return(DESeq(dds, full = blocked_matrix(cd), quiet = TRUE))
  }
  dds <- DESeqDataSetFromMatrix(as.matrix(cnt[, both]), cd, ~assay + condition + assay:condition)
  DESeq(dds, quiet = TRUE)
}

run_deseq2_int <- function() {
  t0 <- proc.time()[["elapsed"]]
  dds <- fit_deseq2_int()
  r <- results(dds, name = int_name)
  secs <- proc.time()[["elapsed"]] - t0
  dds_int_cache <<- list(dds = dds, secs = secs)
  write_res("deseq2_int", rownames(r), r$log2FoldChange, r$pvalue, r$padj, secs)
}

run_deseq2_int_paired <- function() {
  t0 <- proc.time()[["elapsed"]]
  cd <- coldata_int()
  # explicit matrix: per-lysate effects + IP enrichment + IP x treatment
  mm <- if (!is.null(block_col)) blocked_matrix(cd) else {
    m0 <- model.matrix(~lysate, cd)
    cbind(m0, IP = as.numeric(cd$assay == "IP"), IPtrt = as.numeric(cd$assay == "IP" & cd$condition == "trt")) }
  dds <- DESeqDataSetFromMatrix(as.matrix(cnt[, both]), cd, ~1)
  dds <- DESeq(dds, full = mm, quiet = TRUE)
  r <- results(dds, name = "IPtrt")
  write_res("deseq2_int_paired", rownames(r), r$log2FoldChange, r$pvalue, r$padj, proc.time()[["elapsed"]] - t0)
}

run_edger_int <- function() {
  t0 <- proc.time()[["elapsed"]]
  cd <- coldata_int()
  y <- DGEList(as.matrix(cnt[, both]))
  y <- calcNormFactors(y)
  X <- if (!is.null(block_col)) blocked_matrix(cd) else model.matrix(~assay * condition, cd)
  y <- estimateDisp(y, X)
  f <- glmQLFit(y, X)
  tt <- topTags(glmQLFTest(f, coef = if (!is.null(block_col)) "IPtrt" else "assayIP:conditiontrt"),
                n = Inf, sort.by = "none")$table
  write_res("edger_int", rownames(tt), tt$logFC, tt$PValue, tt$FDR, proc.time()[["elapsed"]] - t0)
}

run_dewseq <- function() {
  suppressPackageStartupMessages(library(DEWSeq))
  t0 <- proc.time()[["elapsed"]]
  if (is.null(dds_int_cache)) { dds <- fit_deseq2_int(); base <- proc.time()[["elapsed"]] - t0 }
  else { dds <- dds_int_cache$dds; base <- dds_int_cache$secs }
  t1 <- proc.time()[["elapsed"]]
  chr <- if ("chr" %in% names(cnt)) cnt$chr else "chrS"
  st <- if ("start" %in% names(cnt)) cnt$start + 1 else seq_len(nrow(cnt)) * 200
  en <- if ("end" %in% names(cnt)) cnt$end else st + 99
  strand <- if ("strand" %in% names(cnt)) cnt$strand else "+"
  gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(st, en), strand = strand)
  names(gr) <- cnt$window_id
  ann <- S4Vectors::DataFrame(
    unique_id = cnt$window_id, gene_id = cnt$gene_id,
    gene_name = if ("gene_name" %in% names(cnt)) cnt$gene_name else cnt$gene_id,
    gene_type = "protein_coding",
    gene_region = if ("feature_type_top" %in% names(cnt)) cnt$feature_type_top else "exon",
    Nr_of_region = 1L, Total_nr_of_region = 1L, window_number = seq_len(nrow(cnt)))
  # keep DESeq2's result columns (and their 'type' metadata) after the annotation
  old <- S4Vectors::mcols(dds)
  meta <- S4Vectors::mcols(old)
  SummarizedExperiment::rowRanges(dds) <- gr
  new <- cbind(ann, old)
  S4Vectors::mcols(new) <- rbind(S4Vectors::DataFrame(type = rep("input", ncol(ann)),
                                                      description = rep("", ncol(ann))), meta)
  S4Vectors::mcols(dds) <- new
  r <- resultsDEWSeq(dds, name = int_name, tidy = FALSE)
  secs <- base + proc.time()[["elapsed"]] - t1
  # DEWSeq tests only windows with a positive statistic (gain of binding);
  # windows it does not report are given p = 1.
  wid <- cnt$window_id
  p <- rep(1, length(wid)); padj <- rep(1, length(wid)); lfc <- rep(NA_real_, length(wid))
  m <- match(rownames(r), wid)
  p[m] <- r$pSlidingWindows; padj[m] <- r$pSlidingWindows.adj; lfc[m] <- r$log2FoldChange
  # log2FC for all windows from the shared DESeq2 fit, for effect-size scoring
  rr <- results(dds, name = int_name)
  lfc <- rr[wid, "log2FoldChange"]
  write_res("dewseq", wid, lfc, p, padj, secs)
}

run_flipper <- function(substrate = c("INg", "INf")) {
  substrate <- match.arg(substrate)
  suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(tibble); library(glue) })
  source(file.path(tools_dir, "utils.R"))
  t0 <- proc.time()[["elapsed"]]
  id <- if (substrate == "INg") "gene_id" else "feature_id"
  if (!id %in% names(cnt)) id <- if ("base_feature_id" %in% names(cnt)) "base_feature_id" else "gene_id"
  # Flipper sample naming: <cond>_<IP|IN>_<rep>
  fl_name <- function(s) paste(cond_of[s], ifelse(s %in% ip_s, "IP", "IN"), rep_of[s], sep = "_")
  full <- read.delim(counts_f, check.names = FALSE, stringsAsFactors = FALSE,
                     colClasses = c(window_id = "character", gene_id = "character"))
  key <- as.character(full[[id]])
  sub_in <- rowsum(as.matrix(full[, in_s]), key)            # substrate-level input
  sub_in_win <- sub_in[as.character(cnt[[id]]), , drop = FALSE]
  wc <- data.frame(window_id = cnt$window_id, gene_id = cnt$gene_id, check.names = FALSE)
  ipm <- as.matrix(cnt[, ip_s]); colnames(ipm) <- fl_name(ip_s)
  inm <- sub_in_win; colnames(inm) <- fl_name(in_s)
  wc <- cbind(wc, ipm, inm)
  select_cols <- c(fl_name(c(ip_s, in_s)[cond_of[c(ip_s, in_s)] == ctrl]),
                   fl_name(c(ip_s, in_s)[cond_of[c(ip_s, in_s)] == trt]))
  # --- MOR_hier size factors (calc_norm_factors.R logic) ---
  # Skipper's reproducible enriched windows are approximated per condition by
  # windows with normalised IP/input-window enrichment > 2-fold in every
  # replicate (and >= 5 IP reads); the remaining windows are background.
  enriched_in <- function(cond) {
    ips <- ip_s[cond_of[ip_s] == cond]; ins <- in_s[cond_of[in_s] == cond]
    ok <- rep(TRUE, nrow(cnt))
    for (r in unique(rep_of[ips])) {
      a <- cnt[[ips[rep_of[ips] == r]]]; b <- cnt[[ins[rep_of[ins] == r]]]
      e <- log2((a / sum(a) * 1e6 + 1) / (b / sum(b) * 1e6 + 1))
      ok <- ok & e > 1 & a >= 5
    }
    ok
  }
  gene_in <- rowsum(as.matrix(full[, in_s]), as.character(full$gene_id))
  gin <- data.frame(gene_id = rownames(gene_in), gene_in, check.names = FALSE)
  colnames(gin)[-1] <- fl_name(in_s)
  IN_sf <- get_sf_MOR(gin[, c("gene_id", fl_name(in_s))])
  sf_cond <- function(cond, enr) {
    ips <- ip_s[cond_of[ip_s] == cond]
    d <- data.frame(gene_id = cnt$window_id[enr], as.matrix(cnt[enr, ips]), check.names = FALSE)
    colnames(d)[-1] <- fl_name(ips)
    get_sf_MOR(d)
  }
  e_c <- enriched_in(ctrl); e_t <- enriched_in(trt)
  if (sum(e_c) < 20 || sum(e_t) < 20) { e_c <- rep(TRUE, nrow(cnt)); e_t <- e_c }
  temp <- c(sf_cond(trt, e_t), sf_cond(ctrl, e_c), IN_sf)
  bg <- !(e_c | e_t)
  ctrl_ip <- fl_name(ip_s[cond_of[ip_s] == ctrl]); trt_ip <- fl_name(ip_s[cond_of[ip_s] == trt])
  bgd <- data.frame(gene_name = cnt$gene_id[bg])
  bgd[[paste0(ctrl, "_IP_sum")]] <- rowSums(ipm[bg, ctrl_ip, drop = FALSE])
  bgd[[paste0(trt, "_IP_sum")]] <- rowSums(ipm[bg, trt_ip, drop = FALSE])
  bgg <- aggregate(bgd[, -1], by = list(gene_id = bgd$gene_name), FUN = sum)
  IP_backg_sf <- get_sf_MOR(bgg)
  sf <- combine_ip_size_factors(temp, IP_backg_sf, ctrl, trt)
  res <- process_differential(wc, sf, ctrl, trt, select_cols, 0.05, 0)$result_check
  secs <- proc.time()[["elapsed"]] - t0
  res <- res[match(cnt$window_id, res$window_id), ]
  write_res(paste0("flipper_", substrate), cnt$window_id, res$log2FoldChange, res$pval, res$padj, secs)
}

for (m in methods) {
  ok <- tryCatch({
    switch(m,
           deseq2_ip = run_deseq2_ip(), edger_ip = run_edger_ip(),
           deseq2_int = run_deseq2_int(), deseq2_int_paired = run_deseq2_int_paired(),
           edger_int = run_edger_int(), dewseq = run_dewseq(),
           flipper_INg = run_flipper("INg"), flipper_INf = run_flipper("INf"),
           stop("unknown method ", m))
    TRUE
  }, error = function(e) { message("[", m, "] FAILED: ", conditionMessage(e)); FALSE })
  if (!ok) writeLines("NA", file.path(outdir, paste0(m, ".failed")))
}
