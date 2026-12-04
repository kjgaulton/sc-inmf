#!/usr/bin/env Rscript
# ============================================================
# run_fgsea_factor_loadings.R
# Post-hoc fgsea of each factor's OWN gene loadings against an
# external GMT file -- i.e. "what pathways/gene sets does this
# factor's gene program look like?", using no DE data at all.
#
# For each factor, genes are ranked by their loading/importance
# in factor_gene_programs.csv (descending = most defining genes
# for that factor first), and fgsea tests every gene set in the
# GMT for enrichment at the top of that ranking.
#
# NOT the same as run_fgsea_factors.R, which does the opposite:
# it treats factor programs AS gene sets and tests them against a
# DESeq2 ranking. This script has no DE step -- factor loadings
# themselves are the ranking statistic, and an external GMT
# supplies the gene sets being tested.
#
# Works with factor_gene_programs.csv from ANY of the three
# pipelines in this repo (run_curated_nmf.R, run_spectra.py,
# run_liger_nmf.R) -- they share the same genes x factors schema.
#
# Usage:
#   Rscript run_fgsea_factor_loadings.R \
#       --factor_programs /path/to/factor_gene_programs.csv \
#       --gmt              /path/to/gene_sets.gmt \
#       [--factors        "Exhausted,Effector,Memory"] \
#       [--gene_col        gene] \
#       [--out_prefix      /path/to/output/fgsea_loadings] \
#       [--padj_thresh     0.25] \
#       [--min_size        5] \
#       [--max_size        500] \
#       [--nperm           1000] \
#       [--filter_sets     "HALLMARK_"] \
#       [--ignore_case] \
#       [--n_plot          10]
#
# --factors: comma-separated factor/column names to test. Default:
#   every column in --factor_programs except the gene-name column
#   (i.e. every factor, including a Spectra "background" column if present
#   -- exclude those explicitly via --factors if unwanted).
#
# GMT format (tab-delimited, one gene set per line):
#   <set_name> <description> <gene1> <gene2> ...
#
# Outputs (all prefixed with --out_prefix):
#   _results.csv      Full fgsea results, long format (one row per factor x gene set)
#   _significant.csv  Results passing --padj_thresh
#   _plots.pdf        NES heatmap (factors x gene sets) + per-factor barplots
#                     + top individual enrichment plots
#
# Required packages: optparse, fgsea, dplyr, readr, ggplot2, tibble, tidyr, pheatmap
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(fgsea)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tibble)
  library(tidyr)
})

# ---- CLI ---------------------------------------------------
opt_list <- list(
  make_option("--factor_programs", type="character",
              help="factor_gene_programs.csv from any pipeline (required)"),
  make_option("--gmt",             type="character",
              help="Gene set GMT file (required)"),
  make_option("--factors",         type="character", default=NULL,
              help="Comma-separated factor/column names to test [default: all]"),
  make_option("--gene_col",        type="character", default=NULL,
              help="Gene-name column in --factor_programs [default: auto-detect]"),
  make_option("--out_prefix",      type="character", default=NULL,
              help="Output file prefix [default: same dir as --factor_programs, named fgsea_factor_loadings]"),
  make_option("--padj_thresh",     type="double",    default=0.25,
              help="Adjusted p-value threshold for significance [default: 0.25]"),
  make_option("--min_size",        type="integer",   default=5,
              help="Min gene set size for fgsea [default: 5]"),
  make_option("--max_size",        type="integer",   default=500,
              help="Max gene set size for fgsea [default: 500]"),
  make_option("--eps",             type="double",    default=1e-50,
              help="fgseaMultilevel eps: smallest p-value to resolve. 0 can make very strongly enriched sets run for hours; 1e-50 is effectively unbounded but fast [default: 1e-50]"),
  make_option("--nperm",           type="integer",   default=1000,
              help="Permutations for fgseaMultilevel's nPermSimple fallback [default: 1000]"),
  make_option("--filter_sets",     type="character", default=NULL,
              help="Comma-separated substrings; keep only GMT sets whose name contains at least one [optional]"),
  make_option("--n_plot",          type="integer",   default=10,
              help="Max individual enrichment plots, chosen by best padj across all factors [default: 10]"),
  make_option("--seed",            type="integer",   default=42,
              help="Random seed [default: 42]"),
  make_option("--ignore_case",     action="store_true", default=FALSE,
              help="Match gene names case-insensitively (converts both sides to uppercase) [default: FALSE]")
)
opt <- parse_args(OptionParser(option_list=opt_list))

if (is.null(opt$factor_programs)) stop("--factor_programs is required")
if (is.null(opt$gmt))             stop("--gmt is required")

set.seed(opt$seed)

out_prefix <- if (!is.null(opt$out_prefix)) {
  opt$out_prefix
} else {
  file.path(dirname(opt$factor_programs), "fgsea_factor_loadings")
}
dir.create(dirname(out_prefix), showWarnings=FALSE, recursive=TRUE)

message("Factor programs : ", opt$factor_programs)
message("GMT file        : ", opt$gmt)
message("Output prefix   : ", out_prefix)

# ============================================================
# 1. Load factor_gene_programs.csv
# ============================================================
sep <- if (grepl("\\.tsv$|\\.txt$", opt$factor_programs)) "\t" else ","
fp_raw <- read_delim(opt$factor_programs, delim=sep, show_col_types=FALSE)

if (!is.null(opt$gene_col)) {
  gene_col <- opt$gene_col
  if (!gene_col %in% names(fp_raw))
    stop("--gene_col '", gene_col, "' not found. Available: ",
         paste(names(fp_raw), collapse=", "))
} else {
  candidates <- c("gene","gene_name","symbol","hgnc_symbol","gene_id","ensembl_gene_id")
  gene_col   <- candidates[candidates %in% names(fp_raw)][1]
  if (is.na(gene_col)) gene_col <- names(fp_raw)[1]
  message("Auto-detected gene column: '", gene_col, "'")
}

all_factor_cols <- setdiff(names(fp_raw), gene_col)
if (length(all_factor_cols) == 0)
  stop("No factor columns found in --factor_programs besides the gene column.")

if (!is.null(opt$factors)) {
  requested <- trimws(strsplit(opt$factors, ",")[[1]])
  missing   <- setdiff(requested, all_factor_cols)
  if (length(missing) > 0)
    stop("--factors not found in --factor_programs: ", paste(missing, collapse=", "),
         "\n  Available: ", paste(all_factor_cols, collapse=", "))
  factor_cols <- requested
} else {
  factor_cols <- all_factor_cols
}
message(sprintf("Testing %d factor(s): %s", length(factor_cols), paste(factor_cols, collapse=", ")))

# Drop duplicate gene rows (keep the row with the largest |loading| summed
# across tested factors, mirroring the dedup logic in run_fgsea_gmt.R)
fp <- fp_raw %>%
  rename(gene = all_of(gene_col)) %>%
  filter(!is.na(gene), gene != "")
n_dup <- sum(duplicated(fp$gene))
if (n_dup > 0) {
  message(sprintf("Removing %d duplicate gene row(s) (keeping first occurrence).", n_dup))
  fp <- fp %>% distinct(gene, .keep_all=TRUE)
}

# ============================================================
# 2. Parse GMT file
# ============================================================
parse_gmt <- function(path) {
  lines <- readLines(path)
  lines <- lines[nchar(trimws(lines)) > 0]

  sets <- lapply(lines, function(ln) {
    parts <- strsplit(ln, "\t")[[1]]
    if (length(parts) < 2) return(NULL)
    name <- trimws(parts[1])
    desc <- if (length(parts) >= 2) trimws(parts[2]) else ""
    gene_fields <- if (length(parts) >= 3) parts[-(1:2)] else character(0)
    genes <- trimws(unlist(strsplit(gene_fields, ",")))
    genes <- genes[nchar(genes) > 0]
    if (length(genes) == 0) return(NULL)
    list(name=name, description=desc, genes=genes)
  })

  sets <- Filter(Negate(is.null), sets)
  gene_lists   <- lapply(sets, `[[`, "genes")
  names(gene_lists) <- sapply(sets, `[[`, "name")
  descriptions <- setNames(sapply(sets, `[[`, "description"), names(gene_lists))
  list(pathways=gene_lists, descriptions=descriptions)
}

gmt          <- parse_gmt(opt$gmt)
gene_sets    <- gmt$pathways
descriptions <- gmt$descriptions
message(sprintf("GMT loaded: %d gene sets", length(gene_sets)))

if (!is.null(opt$filter_sets)) {
  filters  <- trimws(strsplit(opt$filter_sets, ",")[[1]])
  keep_idx <- sapply(names(gene_sets), function(nm)
    any(sapply(filters, function(f) grepl(f, nm, fixed=TRUE))))
  gene_sets    <- gene_sets[keep_idx]
  descriptions <- descriptions[keep_idx]
  message(sprintf("After filter ('%s'): %d gene sets retained", opt$filter_sets, length(gene_sets)))
}
if (length(gene_sets) == 0)
  stop("No gene sets remain after filtering. Check --filter_sets or the GMT file.")

# ---- Overlap diagnostic (against the full factor-program gene universe) ----
universe <- fp$gene
fp_sample  <- head(universe, 8)
gmt_sample <- head(gene_sets[[1]], 8)
message("Sample factor-program genes: ", paste(fp_sample, collapse=", "))
message("Sample GMT genes           : ", paste(gmt_sample, collapse=", "))

n_in_exact <- sapply(gene_sets, function(gs) sum(gs %in% universe))
pct_exact  <- 100 * mean(n_in_exact / lengths(gene_sets))
universe_upper <- toupper(universe)
n_in_ci    <- sapply(lapply(gene_sets, toupper), function(gs) sum(gs %in% universe_upper))
pct_ci     <- 100 * mean(n_in_ci / lengths(gene_sets))
message(sprintf("Gene coverage: %.0f%% exact match, %.0f%% case-insensitive match", pct_exact, pct_ci))

if (pct_exact == 0 && pct_ci > 20) {
  if (opt$ignore_case) {
    message("  Case mismatch detected — applying case-insensitive matching (--ignore_case).")
  } else {
    stop(
      "0% gene overlap with exact matching, but ", round(pct_ci), "% match case-insensitively.\n",
      "  Fix: add --ignore_case, or ensure both files use the same case."
    )
  }
} else if (pct_exact < 10 && pct_ci < 10) {
  message("  Warning: low overlap even case-insensitively. Check identifier type (symbol vs Ensembl, mouse vs human, etc.).")
}

if (opt$ignore_case) {
  fp$gene   <- toupper(fp$gene)
  gene_sets <- lapply(gene_sets, toupper)
}

# ============================================================
# 3. Run fgsea per factor
# ============================================================
run_fgsea_for_factor <- function(factor_name) {
  ranks_df <- fp %>%
    select(gene, loading = all_of(factor_name)) %>%
    filter(!is.na(loading))
  ranks <- deframe(ranks_df)
  # Sparse loadings (many identical values, e.g. exact zeros) make fgseaMultilevel
  # slow/unstable; break ties with negligible noise (seeded, so reproducible).
  if (anyDuplicated(ranks)) {
    sdv <- sd(ranks); if (!is.finite(sdv) || sdv == 0) sdv <- 1
    ranks <- ranks + rnorm(length(ranks), sd = sdv * 1e-8)
  }
  ranks <- sort(ranks, decreasing=TRUE)

  set_sizes <- sapply(gene_sets, function(gs) sum(gs %in% names(ranks)))
  testable  <- set_sizes >= opt$min_size & set_sizes <= opt$max_size
  if (sum(testable) == 0) {
    message("  [", factor_name, "] No gene sets pass the size filter — skipping.")
    return(NULL)
  }

  message(sprintf("  [%s] Running fgseaMultilevel (%d / %d sets testable)...",
                  factor_name, sum(testable), length(gene_sets)))

  res <- fgseaMultilevel(
    pathways    = gene_sets[testable],
    stats       = ranks,
    minSize     = opt$min_size,
    maxSize     = opt$max_size,
    eps         = opt$eps,
    nPermSimple = opt$nperm
  )
  message(sprintf("  [%s] done", factor_name))

  res %>%
    mutate(
      factor          = factor_name,
      description     = descriptions[pathway],
      n_genes_in_set  = lengths(gene_sets[pathway]),
      n_genes_ranked  = sapply(pathway, function(p) sum(gene_sets[[p]] %in% names(ranks))),
      leadingEdge_str = sapply(leadingEdge, paste, collapse=";"),
      n_leading_edge  = lengths(leadingEdge)
    ) %>%
    select(-leadingEdge) %>%
    rename(gene_set = pathway)
}

results_list <- lapply(factor_cols, run_fgsea_for_factor)
names(results_list) <- factor_cols
results_list <- Filter(Negate(is.null), results_list)

if (length(results_list) == 0)
  stop("No factor produced testable fgsea results. Check --min_size/--max_size and gene overlap.")

res <- bind_rows(results_list) %>%
  arrange(factor, padj, pval) %>%
  relocate(factor, gene_set)

# ============================================================
# 4. Write output tables
# ============================================================
results_path <- paste0(out_prefix, "_results.csv")
write_csv(res, results_path)
message("\nFull results written: ", results_path)

sig <- res %>% filter(padj <= opt$padj_thresh)
sig_path <- paste0(out_prefix, "_significant.csv")
write_csv(sig, sig_path)
message(sprintf("Significant (padj ≤ %.2f): %d / %d  →  %s",
                opt$padj_thresh, nrow(sig), nrow(res), sig_path))

# ============================================================
# 5. Plots
# ============================================================
pdf_path <- paste0(out_prefix, "_plots.pdf")
pdf(pdf_path, width=14, height=9, onefile=TRUE)

theme_gsea <- theme_bw(base_size=11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill="grey92", colour=NA),
        plot.title       = element_text(face="bold", size=12),
        plot.subtitle    = element_text(size=9, colour="grey30"))

clean_name <- function(x, width=50)
  ifelse(nchar(x) > width, paste0(substr(x, 1, width-1), "…"), x)

# ---- 5a: Overview heatmap -- NES across factors x significant gene sets ----
if (nrow(sig) > 0) {
  tryCatch({
    sig_sets <- unique(sig$gene_set)
    hm_df <- res %>%
      filter(gene_set %in% sig_sets) %>%
      select(factor, gene_set, NES) %>%
      pivot_wider(names_from=factor, values_from=NES) %>%
      column_to_rownames("gene_set")
    rownames(hm_df) <- clean_name(rownames(hm_df), 55)

    pheatmap::pheatmap(
      as.matrix(hm_df),
      color         = colorRampPalette(c("#2166ac","white","#d6604d"))(101),
      na_col        = "grey92",
      main          = sprintf("NES: factors × gene sets significant in ≥1 factor (padj ≤ %.2f)",
                              opt$padj_thresh),
      cluster_cols  = ncol(hm_df) > 1,
      cluster_rows  = nrow(hm_df) > 1,
      fontsize      = 8, fontsize_row = 7, fontsize_col = 9,
      border_color  = NA, angle_col = 45
    )
  }, error=function(e) message("Overview heatmap skipped: ", e$message))
}

# ---- 5b: Per-factor top-gene-set NES barplots (one page per factor) ----
for (fct in factor_cols) {
  fct_res <- res %>% filter(factor == fct)
  if (nrow(fct_res) == 0) next

  top_n_bar <- min(30, nrow(fct_res))
  plot_df <- fct_res %>%
    slice_min(padj, n=top_n_bar, with_ties=TRUE) %>%
    mutate(
      is_sig   = padj <= opt$padj_thresh,
      direction = ifelse(NES > 0, "Enriched at top", "Enriched at bottom"),
      label_nm = clean_name(gene_set),
      label_nm = reorder(label_nm, NES)
    )

  p_bar <- ggplot(plot_df, aes(x=label_nm, y=NES, fill=direction, alpha=is_sig)) +
    geom_col(width=0.75) +
    geom_hline(yintercept=0, linewidth=0.4, colour="black") +
    scale_fill_manual(values=c("Enriched at top"="#4E79A7","Enriched at bottom"="#E15759"), name=NULL) +
    scale_alpha_manual(values=c("TRUE"=1.0,"FALSE"=0.3),
                       labels=c("TRUE"=paste0("padj ≤ ",opt$padj_thresh), "FALSE"="not significant"),
                       name=NULL) +
    coord_flip() +
    labs(
      x=NULL, y="Normalised Enrichment Score (NES)",
      title=sprintf("Factor '%s': top gene sets by padj", fct),
      subtitle=sprintf("Genes ranked by loading in this factor  |  GMT: %s  |  %d/%d sets significant",
                       basename(opt$gmt), sum(fct_res$padj <= opt$padj_thresh), nrow(fct_res))
    ) +
    theme_gsea + theme(legend.position="bottom")

  print(p_bar)
}

# ---- 5c: Top individual enrichment plots across all factors ----
top_hits <- res %>% arrange(padj, desc(abs(NES))) %>% head(opt$n_plot)

for (i in seq_len(nrow(top_hits))) {
  fct <- top_hits$factor[i]
  gs  <- top_hits$gene_set[i]
  tryCatch({
    ranks_df <- fp %>% select(gene, loading = all_of(fct)) %>% filter(!is.na(loading))
    ranks    <- sort(deframe(ranks_df), decreasing=TRUE)
    gs_res   <- top_hits[i, ]
    is_sig   <- gs_res$padj <= opt$padj_thresh
    sig_tag  <- if (is_sig) sprintf("padj=%.4f ✓", gs_res$padj) else sprintf("padj=%.3f", gs_res$padj)

    p_enrich <- plotEnrichment(gene_sets[[gs]], ranks) +
      labs(
        title    = sprintf("%s — %s", fct, clean_name(gs, 65)),
        subtitle = sprintf("%s  |  NES=%.3f  |  size=%d (ranked: %d)  |  leading edge: %d genes",
                           sig_tag, gs_res$NES, gs_res$n_genes_in_set,
                           gs_res$n_genes_ranked, gs_res$n_leading_edge),
        x = sprintf("Gene rank (by loading on factor '%s')", fct),
        y = "Enrichment score"
      ) +
      theme_gsea +
      theme(plot.title = element_text(
        face   = if (is_sig) "bold" else "plain",
        colour = if (!is_sig) "grey50" else if (gs_res$NES > 0) "#4E79A7" else "#E15759"
      ))
    print(p_enrich)
  }, error=function(e) message("Skipping enrichment plot for '", fct, " / ", gs, "': ", e$message))
}

dev.off()
message("Plots written: ", pdf_path)

# ============================================================
# 6. Console summary
# ============================================================
cat("\n── fgsea (factor loadings vs. GMT) summary ─────────────\n")
cat(sprintf("  Factors tested : %d (%s)\n", length(factor_cols), paste(factor_cols, collapse=", ")))
cat(sprintf("  GMT file       : %s\n", basename(opt$gmt)))
cat(sprintf("  Gene sets      : %d tested (size %d–%d)\n", length(gene_sets), opt$min_size, opt$max_size))
cat(sprintf("  Significant (padj ≤ %.2f): %d / %d rows\n\n", opt$padj_thresh, nrow(sig), nrow(res)))

if (nrow(sig) > 0) {
  print_cols <- intersect(c("factor","gene_set","NES","pval","padj","n_genes_ranked","n_leading_edge"),
                          names(sig))
  sig_df <- as.data.frame(sig)
  print(sig_df[seq_len(min(25, nrow(sig_df))), print_cols], digits=3, row.names=FALSE)
  if (nrow(sig_df) > 25) cat(sprintf("  ... and %d more (see %s)\n", nrow(sig_df)-25, sig_path))
}
cat("──────────────────────────────────────────────────────────\n")
