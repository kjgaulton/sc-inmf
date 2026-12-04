#!/usr/bin/env Rscript
# ============================================================
# run_fgsea_factors.R
# Run fgsea using NMF / Spectra factor gene programs as gene
# sets, tested against a ranked DESeq2 differential expression
# result.
#
# The top_genes_per_factor.csv produced by the pipeline defines
# one gene set per factor.  Those sets are tested for enrichment
# at the top (positive NES) or bottom (negative NES) of the
# DESeq2 ranking — i.e. whether a factor program is
# preferentially up- or down-regulated in the comparison.
#
# Usage:
#   Rscript run_fgsea_factors.R \
#       --de         /path/to/deseq2_results.csv \
#       --top_genes  /path/to/top_genes_per_factor.csv \
#       [--gene_col      gene] \
#       [--stat_col      stat] \
#       [--out_prefix    /path/to/output/fgsea] \
#       [--padj_thresh   0.25] \
#       [--min_size      5] \
#       [--max_size      500] \
#       [--nperm         1000] \
#       [--label         "condition_A_vs_B"]
#
# --stat_col options:
#   stat              Wald statistic (recommended — encodes both
#                     direction and significance; default)
#   log2FoldChange    Effect size only (ignores precision)
#   signed_log10p     -log10(pvalue) * sign(log2FoldChange)
#                     (useful when stat is not available)
#
# Outputs (all prefixed with --out_prefix):
#   _results.csv      Full fgsea results table
#   _significant.csv  Results passing --padj_thresh
#   _plots.pdf        Summary barplot + per-factor enrichment plots
#
# Required packages: optparse, fgsea, dplyr, readr, ggplot2, tibble
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(fgsea)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tibble)
})

# ---- CLI ---------------------------------------------------
opt_list <- list(
  make_option("--de",          type="character",
              help="DESeq2 results CSV/TSV (required)"),
  make_option("--top_genes",   type="character",
              help="top_genes_per_factor.csv from pipeline (required)"),
  make_option("--gene_col",    type="character", default=NULL,
              help="Gene-name column in --de file [default: auto-detect]"),
  make_option("--stat_col",    type="character", default="stat",
              help="Ranking statistic column: stat | log2FoldChange | signed_log10p [default: stat]"),
  make_option("--out_prefix",  type="character", default=NULL,
              help="Output file prefix [default: same dir as --de, named fgsea_<label>]"),
  make_option("--label",       type="character", default="comparison",
              help="Short label for this DE comparison [default: comparison]"),
  make_option("--padj_thresh", type="double",    default=0.25,
              help="Adjusted p-value threshold for significance [default: 0.25]"),
  make_option("--min_size",    type="integer",   default=5,
              help="Min gene set size passed to fgsea [default: 5]"),
  make_option("--max_size",    type="integer",   default=500,
              help="Max gene set size passed to fgsea [default: 500]"),
  make_option("--eps",         type="double",    default=1e-50,
              help="fgseaMultilevel eps (smallest p-value resolved). 0 can make strongly enriched sets run for hours [default: 1e-50]"),
  make_option("--nperm",       type="integer",   default=1000,
              help="Number of permutations for fgseaSimple [default: 1000]"),
  make_option("--seed",        type="integer",   default=42,
              help="Random seed [default: 42]")
)
opt <- parse_args(OptionParser(option_list=opt_list))

if (is.null(opt$de))        stop("--de is required")
if (is.null(opt$top_genes)) stop("--top_genes is required")

set.seed(opt$seed)

out_prefix <- if (!is.null(opt$out_prefix)) {
  opt$out_prefix
} else {
  file.path(dirname(opt$de), paste0("fgsea_", opt$label))
}
# Ensure output directory exists
dir.create(dirname(out_prefix), showWarnings=FALSE, recursive=TRUE)

message("DESeq2 input  : ", opt$de)
message("Top genes     : ", opt$top_genes)
message("Stat column   : ", opt$stat_col)
message("Output prefix : ", out_prefix)

# ============================================================
# 1. Load DESeq2 results
# ============================================================
sep <- if (grepl("\\.tsv$|\\.txt$", opt$de)) "\t" else ","
de_raw <- read_delim(opt$de, delim=sep, show_col_types=FALSE)

# Auto-detect gene column: first character column, or one named
# gene / gene_name / symbol / hgnc_symbol / ensembl_gene_id
if (!is.null(opt$gene_col)) {
  gene_col <- opt$gene_col
  if (!gene_col %in% names(de_raw))
    stop("--gene_col '", gene_col, "' not found in DE file. ",
         "Available columns: ", paste(names(de_raw), collapse=", "))
} else {
  candidates <- c("gene","gene_name","symbol","hgnc_symbol",
                  "gene_id","ensembl_gene_id","row","Row.names")
  gene_col <- candidates[candidates %in% names(de_raw)][1]
  if (is.na(gene_col)) {
    # Fall back to first column
    gene_col <- names(de_raw)[1]
    message("Auto-detected gene column: '", gene_col, "' (first column)")
  } else {
    message("Auto-detected gene column: '", gene_col, "'")
  }
}

# Build ranking vector
if (opt$stat_col == "signed_log10p") {
  # Derived stat: requires log2FoldChange + pvalue
  for (req in c("log2FoldChange","pvalue")) {
    if (!req %in% names(de_raw))
      stop("signed_log10p requires columns 'log2FoldChange' and 'pvalue' in DE file")
  }
  de_raw <- de_raw %>%
    mutate(.rank_stat = -log10(pvalue) * sign(log2FoldChange))
  rank_col <- ".rank_stat"
} else {
  if (!opt$stat_col %in% names(de_raw))
    stop("--stat_col '", opt$stat_col, "' not found in DE file. ",
         "Available columns: ", paste(names(de_raw), collapse=", "))
  rank_col <- opt$stat_col
}

de <- de_raw %>%
  select(gene = all_of(gene_col), rank_stat = all_of(rank_col)) %>%
  filter(!is.na(rank_stat), !is.na(gene), gene != "") %>%
  # Remove duplicates: keep the row with the largest |stat| per gene
  group_by(gene) %>%
  slice_max(abs(rank_stat), n=1, with_ties=FALSE) %>%
  ungroup()

n_de_total <- nrow(de_raw)
n_de_used  <- nrow(de)
n_na       <- n_de_total - n_de_used
message(sprintf("DE genes: %d total, %d usable (%.0f%% removed — NA stat or duplicate gene ID)",
                n_de_total, n_de_used, 100*n_na/n_de_total))

# Named ranking vector (descending)
ranks <- deframe(de)   # gene → rank_stat
ranks <- sort(ranks, decreasing=TRUE)

# ============================================================
# 2. Build gene sets from top_genes_per_factor.csv
# ============================================================
tg <- read_csv(opt$top_genes, show_col_types=FALSE)

required_cols <- c("factor","gene")
missing <- setdiff(required_cols, names(tg))
if (length(missing) > 0)
  stop("top_genes file is missing columns: ", paste(missing, collapse=", "))

gene_sets <- tg %>%
  filter(!is.na(gene), gene != "", factor != "background") %>%
  group_by(factor) %>%
  summarise(genes = list(unique(gene)), .groups="drop") %>%
  deframe()   # named list: factor → character vector of genes

n_sets      <- length(gene_sets)
set_sizes   <- lengths(gene_sets)
message(sprintf("Gene sets: %d factors, sizes %d – %d genes",
                n_sets, min(set_sizes), max(set_sizes)))

# Overlap between gene set genes and ranked genes
for (fn in names(gene_sets)) {
  n_ov <- sum(gene_sets[[fn]] %in% names(ranks))
  pct  <- 100 * n_ov / length(gene_sets[[fn]])
  if (pct < 50)
    message(sprintf("  Warning: factor '%s' — only %.0f%% of genes found in DE list (%d/%d)",
                    fn, pct, n_ov, length(gene_sets[[fn]])))
}

# ============================================================
# 3. Run fgsea
# ============================================================
message("\nRunning fgseaMultilevel...")
res <- fgseaMultilevel(
  pathways   = gene_sets,
  stats      = ranks,
  minSize    = opt$min_size,
  maxSize    = opt$max_size,
  eps        = opt$eps,
  nPermSimple = opt$nperm
)

# Tidy up: convert leadingEdge list to semicolon-separated string
res <- res %>%
  arrange(padj, pval) %>%
  mutate(
    n_genes_in_set   = lengths(gene_sets[pathway]),
    n_genes_in_de    = sapply(pathway, function(p) sum(gene_sets[[p]] %in% names(ranks))),
    leadingEdge_str  = sapply(leadingEdge, paste, collapse=";"),
    n_leading_edge   = lengths(leadingEdge),
    label            = opt$label,
    stat_col_used    = opt$stat_col
  ) %>%
  select(-leadingEdge)

# Rename pathway → factor for clarity
names(res)[names(res) == "pathway"] <- "factor"

# ============================================================
# 4. Write output tables
# ============================================================
results_path <- paste0(out_prefix, "_results.csv")
write_csv(res, results_path)
message("Full results written: ", results_path)

sig <- res %>% filter(padj <= opt$padj_thresh)
sig_path <- paste0(out_prefix, "_significant.csv")
write_csv(sig, sig_path)
message(sprintf("Significant results (padj <= %.2f): %d / %d factors  →  %s",
                opt$padj_thresh, nrow(sig), nrow(res), sig_path))

# ============================================================
# 5. Diagnostic plots
# ============================================================
pdf_path <- paste0(out_prefix, "_plots.pdf")
pdf(pdf_path, width=12, height=8, onefile=TRUE)

theme_fgsea <- theme_bw(base_size=11) +
  theme(panel.grid.minor  = element_blank(),
        strip.background  = element_rect(fill="grey92", colour=NA),
        plot.title        = element_text(face="bold", size=12),
        plot.subtitle     = element_text(size=9, colour="grey30"))

# ---- 5a: NES summary bar chart (all factors) ---------------
res_plot <- res %>%
  mutate(
    sig        = padj <= opt$padj_thresh,
    direction  = ifelse(NES > 0, "Enriched (up)", "Enriched (down)"),
    factor_ord = reorder(factor, NES),
    bar_label  = sprintf("NES=%.2f  padj=%.3f", NES, padj)
  )

p_nes <- ggplot(res_plot, aes(x=factor_ord, y=NES, fill=direction, alpha=sig)) +
  geom_col(width=0.72) +
  geom_hline(yintercept=0, colour="black", linewidth=0.4) +
  geom_text(aes(label=bar_label,
                hjust=ifelse(NES >= 0, -0.05, 1.05)),
            size=3, colour="grey20") +
  scale_fill_manual(
    values = c("Enriched (up)"="#4E79A7", "Enriched (down)"="#E15759"),
    name   = NULL
  ) +
  scale_alpha_manual(
    values = c("TRUE"=1.0, "FALSE"=0.35),
    labels = c("TRUE"=paste0("padj ≤ ", opt$padj_thresh),
               "FALSE"=paste0("padj > ", opt$padj_thresh)),
    name   = "Significance"
  ) +
  scale_y_continuous(expand=expansion(mult=c(0.05, 0.30))) +
  coord_flip() +
  labs(
    x=NULL, y="Normalised Enrichment Score (NES)",
    title=sprintf("fgsea: factor programs vs. %s", opt$label),
    subtitle=sprintf("Ranking stat: %s  |  Gene sets from top_genes_per_factor.csv  |  %d/%d factors significant (padj ≤ %.2f)",
                     opt$stat_col, nrow(sig), nrow(res), opt$padj_thresh)
  ) +
  theme_fgsea + theme(legend.position="bottom")

print(p_nes)

# ---- 5b: Size vs NES scatter (coloured by significance) ----
p_scatter <- ggplot(res_plot,
                    aes(x=n_genes_in_de, y=NES,
                        colour=direction, alpha=sig, size=sig)) +
  geom_point() +
  {if (requireNamespace("ggrepel", quietly=TRUE))
    ggrepel::geom_text_repel(aes(label=factor), size=3, max.overlaps=20,
                              segment.colour="grey60")
  else
    geom_text(aes(label=factor), size=3, vjust=-0.8)} +
  geom_hline(yintercept=0, linetype="dashed", colour="grey50") +
  scale_colour_manual(values=c("Enriched (up)"="#4E79A7","Enriched (down)"="#E15759"),
                      name=NULL) +
  scale_alpha_manual(values=c("TRUE"=1.0,"FALSE"=0.4), guide="none") +
  scale_size_manual(values=c("TRUE"=3.5,"FALSE"=2.0), guide="none") +
  labs(x="Genes in factor set found in DE list",
       y="Normalised Enrichment Score (NES)",
       title="Gene set size vs. enrichment",
       subtitle="Larger sets generally have more power; small sets with high |NES| are noteworthy") +
  theme_fgsea + theme(legend.position="bottom")

print(p_scatter)

# ---- 5c: Leading-edge size vs NES -------------------------
res_le <- res_plot %>%
  filter(n_leading_edge > 0)

if (nrow(res_le) > 0) {
  p_le <- ggplot(res_le, aes(x=n_leading_edge / n_genes_in_de,
                              y=NES, colour=direction, size=sig, alpha=sig)) +
    geom_point() +
    {if (requireNamespace("ggrepel", quietly=TRUE))
      ggrepel::geom_text_repel(aes(label=factor), size=3, max.overlaps=20,
                                segment.colour="grey60")
    else
      geom_text(aes(label=factor), size=3, vjust=-0.8)} +
    geom_hline(yintercept=0, linetype="dashed", colour="grey50") +
    scale_colour_manual(values=c("Enriched (up)"="#4E79A7","Enriched (down)"="#E15759"),
                        name=NULL) +
    scale_alpha_manual(values=c("TRUE"=1.0,"FALSE"=0.4), guide="none") +
    scale_size_manual(values=c("TRUE"=3.5,"FALSE"=2.0), guide="none") +
    scale_x_continuous(labels=scales::percent_format()) +
    labs(x="Leading-edge genes (fraction of set)",
         y="NES",
         title="Leading-edge fraction vs. enrichment",
         subtitle="High leading-edge fraction = most of the factor program drives the enrichment signal") +
    theme_fgsea + theme(legend.position="bottom")

  print(p_le)
}

# ---- 5d: Per-factor GSEA enrichment plots ------------------
# Sort: significant first by |NES|, then non-significant
factors_ordered <- res %>%
  arrange(desc(padj <= opt$padj_thresh), desc(abs(NES))) %>%
  pull(factor)

# Plot significant first, then remaining (capped at 20 total)
n_plot <- min(length(factors_ordered), 20)
factors_to_plot <- factors_ordered[seq_len(n_plot)]

if (length(factors_to_plot) > 0) {
  for (fn in factors_to_plot) {
    tryCatch({
      fn_res  <- res %>% filter(factor == fn)
      is_sig  <- fn_res$padj <= opt$padj_thresh
      sig_tag <- if (is_sig) sprintf("padj=%.4f", fn_res$padj) else sprintf("padj=%.3f (ns)", fn_res$padj)
      nes_tag <- sprintf("NES=%.3f", fn_res$NES)

      p_enrich <- plotEnrichment(gene_sets[[fn]], ranks) +
        labs(
          title    = fn,
          subtitle = sprintf("%s  |  %s  |  genes in set: %d  |  leading edge: %d",
                             nes_tag, sig_tag,
                             fn_res$n_genes_in_de,
                             fn_res$n_leading_edge),
          x        = sprintf("Gene rank (by %s)", opt$stat_col),
          y        = "Enrichment score"
        ) +
        theme_fgsea +
        {if (is_sig)
          theme(plot.title=element_text(colour=ifelse(fn_res$NES > 0,"#4E79A7","#E15759"),
                                        face="bold"))
        else
          theme(plot.title=element_text(colour="grey50", face="plain"))}

      print(p_enrich)
    }, error=function(e) {
      message("Could not plot enrichment for factor '", fn, "': ", e$message)
    })
  }
}

# ---- 5e: Leading-edge gene heatmap (significant factors) ---
# Show which DE genes appear in the leading edge of each significant factor
if (nrow(sig) > 0) {
  le_data <- sig %>%
    select(factor, leadingEdge_str, NES) %>%
    mutate(genes = strsplit(leadingEdge_str, ";")) %>%
    tidyr::unnest(genes) %>%
    filter(genes != "") %>%
    left_join(de %>% rename(genes=gene), by="genes") %>%
    select(factor, genes, rank_stat, NES)

  # Keep top 40 leading-edge genes by max absolute rank stat across factors
  top_le_genes <- le_data %>%
    group_by(genes) %>%
    summarise(max_abs_stat = max(abs(rank_stat), na.rm=TRUE), .groups="drop") %>%
    slice_max(max_abs_stat, n=40) %>%
    pull(genes)

  le_mat <- le_data %>%
    filter(genes %in% top_le_genes) %>%
    select(factor, genes, rank_stat) %>%
    tidyr::pivot_wider(names_from=factor, values_from=rank_stat, values_fill=NA) %>%
    column_to_rownames("genes")

  if (ncol(le_mat) > 0 && nrow(le_mat) > 0) {
    tryCatch({
      pheatmap::pheatmap(
        le_mat,
        cluster_cols   = ncol(le_mat) > 1,
        cluster_rows   = TRUE,
        color          = colorRampPalette(c("#2166ac","white","#d6604d"))(101),
        main           = sprintf("Leading-edge genes — significant factors (padj ≤ %.2f)\nColour = %s in DE list",
                                 opt$padj_thresh, opt$stat_col),
        na_col         = "grey90",
        fontsize       = 8,
        fontsize_row   = 7,
        border_color   = NA,
        angle_col      = 45
      )
    }, error=function(e) {
      message("Leading-edge heatmap skipped: ", e$message)
    })
  }
}

dev.off()
message("Plots written: ", pdf_path)

# ============================================================
# 6. Console summary
# ============================================================
cat("\n── fgsea results summary ──────────────────────────────\n")
cat(sprintf("  Comparison : %s\n", opt$label))
cat(sprintf("  Stat used  : %s\n", opt$stat_col))
cat(sprintf("  DE genes   : %d ranked\n", length(ranks)))
cat(sprintf("  Gene sets  : %d factors\n", nrow(res)))
cat(sprintf("  Significant (padj ≤ %.2f): %d\n\n", opt$padj_thresh, nrow(sig)))

print_cols <- c("factor","NES","pval","padj","n_genes_in_de","n_leading_edge")
print_cols <- intersect(print_cols, names(res))
res_df <- as.data.frame(res)
print(res_df[, print_cols], digits=3, row.names=FALSE)
cat("────────────────────────────────────────────────────────\n")
