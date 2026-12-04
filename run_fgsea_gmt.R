#!/usr/bin/env Rscript
# ============================================================
# run_fgsea_gmt.R
# Run fgsea against DESeq2 results using gene sets from a
# GMT file (MSigDB hallmarks, GO terms, custom sets, etc.)
#
# Usage:
#   Rscript run_fgsea_gmt.R \
#       --de         /path/to/deseq2_results.csv \
#       --gmt        /path/to/gene_sets.gmt \
#       [--gene_col      gene] \
#       [--stat_col      stat] \
#       [--out_prefix    /path/to/output/fgsea] \
#       [--label         "tumor_vs_normal"] \
#       [--padj_thresh   0.25] \
#       [--min_size      15] \
#       [--max_size      500] \
#       [--nperm         1000] \
#       [--filter_sets   "HALLMARK_"] \
#       [--n_plot        20]
#
# --stat_col options:
#   stat              Wald statistic (recommended; default)
#   log2FoldChange    Effect size only
#   signed_log10p     -log10(pvalue) * sign(log2FoldChange)
#
# --filter_sets: comma-separated prefixes/substrings to keep
#   e.g. "HALLMARK_" keeps only hallmark gene sets
#        "GO_BP_,GO_MF_" keeps GO biological process + molecular function
#   Leave unset to test all sets in the GMT file.
#
# GMT format (tab-delimited, one gene set per line):
#   <set_name> <description> <gene1> <gene2> ...
#
# Outputs (all prefixed with --out_prefix):
#   _results.csv      Full fgsea results table
#   _significant.csv  Results passing --padj_thresh
#   _plots.pdf        Summary barplot + per-pathway enrichment plots
#
# Required packages: optparse, fgsea, dplyr, readr, ggplot2, tibble, tidyr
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
  make_option("--de",          type="character",
              help="DESeq2 results CSV/TSV (required)"),
  make_option("--gmt",         type="character",
              help="Gene set GMT file (required)"),
  make_option("--gene_col",    type="character", default=NULL,
              help="Gene-name column in --de file [default: auto-detect]"),
  make_option("--stat_col",    type="character", default="stat",
              help="Ranking statistic: stat | log2FoldChange | signed_log10p [default: stat]"),
  make_option("--out_prefix",  type="character", default=NULL,
              help="Output file prefix [default: same dir as --de, named fgsea_gmt_<label>]"),
  make_option("--label",       type="character", default="comparison",
              help="Short label for this DE comparison [default: comparison]"),
  make_option("--padj_thresh", type="double",    default=0.25,
              help="Adjusted p-value threshold for significance [default: 0.25]"),
  make_option("--min_size",    type="integer",   default=5,
              help="Min gene set size for fgsea [default: 5]"),
  make_option("--max_size",    type="integer",   default=500,
              help="Max gene set size for fgsea [default: 500]"),
  make_option("--eps",         type="double",    default=1e-50,
              help="fgseaMultilevel eps (smallest p-value resolved). 0 can make strongly enriched sets run for hours [default: 1e-50]"),
  make_option("--nperm",       type="integer",   default=1000,
              help="Permutations for fgseaSimple fallback [default: 1000]"),
  make_option("--filter_sets", type="character", default=NULL,
              help="Comma-separated substrings; keep only sets whose name contains at least one [optional]"),
  make_option("--n_plot",      type="integer",   default=20,
              help="Max enrichment plots to produce (significant first) [default: 20]"),
  make_option("--seed",        type="integer",   default=42,
              help="Random seed [default: 42]"),
  make_option("--ignore_case", action="store_true", default=FALSE,
              help="Match gene names case-insensitively (converts both sides to uppercase) [default: FALSE]")
)
opt <- parse_args(OptionParser(option_list=opt_list))

if (is.null(opt$de))  stop("--de is required")
if (is.null(opt$gmt)) stop("--gmt is required")

set.seed(opt$seed)

out_prefix <- if (!is.null(opt$out_prefix)) {
  opt$out_prefix
} else {
  file.path(dirname(opt$de), paste0("fgsea_gmt_", opt$label))
}
dir.create(dirname(out_prefix), showWarnings=FALSE, recursive=TRUE)

message("DESeq2 input  : ", opt$de)
message("GMT file      : ", opt$gmt)
message("Stat column   : ", opt$stat_col)
message("Output prefix : ", out_prefix)

# ============================================================
# 1. Load and rank DESeq2 results
# ============================================================
sep    <- if (grepl("\\.tsv$|\\.txt$", opt$de)) "\t" else ","
de_raw <- read_delim(opt$de, delim=sep, show_col_types=FALSE)

# Auto-detect gene column
if (!is.null(opt$gene_col)) {
  gene_col <- opt$gene_col
  if (!gene_col %in% names(de_raw))
    stop("--gene_col '", gene_col, "' not found. Available: ",
         paste(names(de_raw), collapse=", "))
} else {
  candidates <- c("gene","gene_name","symbol","hgnc_symbol",
                  "gene_id","ensembl_gene_id","row","Row.names")
  gene_col   <- candidates[candidates %in% names(de_raw)][1]
  if (is.na(gene_col)) gene_col <- names(de_raw)[1]
  message("Auto-detected gene column: '", gene_col, "'")
}

# Build ranking statistic
if (opt$stat_col == "signed_log10p") {
  for (req in c("log2FoldChange","pvalue"))
    if (!req %in% names(de_raw))
      stop("signed_log10p requires 'log2FoldChange' and 'pvalue' columns")
  de_raw <- mutate(de_raw, .rank_stat = -log10(pvalue) * sign(log2FoldChange))
  rank_col <- ".rank_stat"
} else {
  if (!opt$stat_col %in% names(de_raw))
    stop("--stat_col '", opt$stat_col, "' not found. Available: ",
         paste(names(de_raw), collapse=", "))
  rank_col <- opt$stat_col
}

de <- de_raw %>%
  select(gene = all_of(gene_col), rank_stat = all_of(rank_col)) %>%
  filter(!is.na(rank_stat), !is.na(gene), gene != "") %>%
  group_by(gene) %>%
  slice_max(abs(rank_stat), n=1, with_ties=FALSE) %>%
  ungroup()

n_removed <- nrow(de_raw) - nrow(de)
message(sprintf("DE genes: %d total → %d usable (%d removed: NA stat or duplicate)",
                nrow(de_raw), nrow(de), n_removed))

ranks <- sort(deframe(de), decreasing=TRUE)

# ============================================================
# 2. Parse GMT file
# ============================================================
parse_gmt <- function(path) {
  lines <- readLines(path)
  lines <- lines[nchar(trimws(lines)) > 0]   # drop blank lines

  sets <- lapply(lines, function(ln) {
    # GMT is tab-delimited: name \t description \t gene1 \t gene2 ...
    # Some files put all genes comma-separated in a single third field.
    # Handle both by splitting remaining fields then splitting each by comma.
    parts <- strsplit(ln, "\t")[[1]]
    if (length(parts) < 2) return(NULL)

    name <- trimws(parts[1])
    desc <- if (length(parts) >= 2) trimws(parts[2]) else ""

    # Genes: everything after field 2, then split each token on comma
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

gmt         <- parse_gmt(opt$gmt)
gene_sets   <- gmt$pathways
descriptions <- gmt$descriptions
message(sprintf("GMT loaded: %d gene sets", length(gene_sets)))

# Optional filter by name substring
if (!is.null(opt$filter_sets)) {
  filters  <- trimws(strsplit(opt$filter_sets, ",")[[1]])
  keep_idx <- sapply(names(gene_sets), function(nm)
    any(sapply(filters, function(f) grepl(f, nm, fixed=TRUE))))
  gene_sets    <- gene_sets[keep_idx]
  descriptions <- descriptions[keep_idx]
  message(sprintf("After filter ('%s'): %d gene sets retained",
                  opt$filter_sets, length(gene_sets)))
}

if (length(gene_sets) == 0)
  stop("No gene sets remain after filtering. Check --filter_sets or the GMT file.")

# ---- Overlap diagnostic ----------------------------------------
# Print sample gene names from both sources so mismatches are obvious
de_sample  <- head(names(ranks), 8)
gmt_sample <- head(gene_sets[[1]], 8)
message("Sample DE genes  : ", paste(de_sample,  collapse=", "))
message("Sample GMT genes : ", paste(gmt_sample, collapse=", "))

# Check exact overlap first
n_in_de_exact <- sapply(gene_sets, function(gs) sum(gs %in% names(ranks)))
pct_exact <- 100 * mean(n_in_de_exact / lengths(gene_sets))

# Check case-insensitive overlap to auto-diagnose the common problem
de_upper  <- toupper(names(ranks))
gmt_upper <- lapply(gene_sets, toupper)
n_in_de_ci <- sapply(gmt_upper, function(gs) sum(gs %in% de_upper))
pct_ci     <- 100 * mean(n_in_de_ci / lengths(gene_sets))

message(sprintf("Gene coverage: %.0f%% exact match, %.0f%% case-insensitive match",
                pct_exact, pct_ci))

if (pct_exact == 0 && pct_ci > 20) {
  if (opt$ignore_case) {
    message("  Case mismatch detected — applying case-insensitive matching (--ignore_case).")
  } else {
    stop(
      "0% gene overlap with exact matching, but ", round(pct_ci), "% match case-insensitively.\n",
      "  DE gene examples  : ", paste(de_sample, collapse=", "), "\n",
      "  GMT gene examples : ", paste(gmt_sample, collapse=", "), "\n",
      "  Fix: add --ignore_case to the command, or ensure both files use the same case."
    )
  }
} else if (pct_exact < 10) {
  if (pct_ci < 10) {
    # Genuinely low overlap — likely different identifier types
    message(sprintf(
      "  Warning: low overlap even case-insensitively (%.0f%%).\n",
      "  DE examples  : %s\n",
      "  GMT examples : %s\n",
      "  Check whether both files use the same identifier type (gene symbol vs. Ensembl ID, mouse vs. human, etc.).",
      pct_ci, paste(de_sample, collapse=", "), paste(gmt_sample, collapse=", ")
    ))
  } else {
    if (!opt$ignore_case)
      message("  Tip: add --ignore_case to improve matching (case-insensitive overlap is ",
              round(pct_ci), "%).")
  }
} else if (pct_exact < 30) {
  message("  Warning: moderate overlap — verify gene identifiers are consistent.")
}

# Apply case normalisation if requested
if (opt$ignore_case) {
  # Rebuild ranks with uppercase names (preserving values)
  names(ranks) <- toupper(names(ranks))
  gene_sets    <- lapply(gene_sets, toupper)
  # Re-check overlap after normalisation
  n_in_de <- sapply(gene_sets, function(gs) sum(gs %in% names(ranks)))
  pct_final <- 100 * mean(n_in_de / lengths(gene_sets))
  message(sprintf("Gene coverage after case normalisation: %.0f%%", pct_final))
  if (pct_final < 10)
    message("  Warning: still low overlap after case normalisation — check identifier type.")
}

# ============================================================
# 3. Run fgsea
# ============================================================
# Warn about sets that will be dropped by min/max size filters
set_sizes_after <- sapply(gene_sets, function(gs) sum(gs %in% names(ranks)))
n_too_small <- sum(set_sizes_after < opt$min_size)
n_too_large <- sum(set_sizes_after > opt$max_size)
if (n_too_small > 0)
  message(sprintf(
    "  Warning: %d / %d sets have fewer than %d genes in the DE list and will be skipped.",
    n_too_small, length(gene_sets), opt$min_size,
    "\n  Smallest set has %d genes. Use --min_size to lower the threshold.",
    min(set_sizes_after)
  ))
if (n_too_large > 0)
  message(sprintf("  Note: %d sets exceed --max_size %d and will be skipped.",
                  n_too_large, opt$max_size))

n_testable <- sum(set_sizes_after >= opt$min_size & set_sizes_after <= opt$max_size)
if (n_testable == 0)
  stop(sprintf(
    "No gene sets pass the size filter (min=%d, max=%d).\n",
    opt$min_size, opt$max_size,
    "  Set sizes (genes found in DE list): %s\n",
    "  Use --min_size to lower the threshold.",
    paste(sort(set_sizes_after), collapse=", ")
  ))

message("\nRunning fgseaMultilevel (", n_testable, " sets)...")
res <- fgseaMultilevel(
  pathways    = gene_sets,
  stats       = ranks,
  minSize     = opt$min_size,
  maxSize     = opt$max_size,
  eps         = opt$eps,
  nPermSimple = opt$nperm
)

# Add metadata columns
res <- res %>%
  arrange(padj, pval) %>%
  mutate(
    description     = descriptions[pathway],
    n_genes_in_set  = lengths(gene_sets[pathway]),
    n_genes_in_de   = sapply(pathway, function(p) sum(gene_sets[[p]] %in% names(ranks))),
    leadingEdge_str = sapply(leadingEdge, paste, collapse=";"),
    n_leading_edge  = lengths(leadingEdge),
    label           = opt$label,
    stat_col_used   = opt$stat_col
  ) %>%
  select(-leadingEdge) %>%
  rename(gene_set = pathway)

# ============================================================
# 4. Write output tables
# ============================================================
results_path <- paste0(out_prefix, "_results.csv")
write_csv(res, results_path)
message("Full results written: ", results_path)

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

# Helper: clean up long gene set names for labels
clean_name <- function(x, width=55)
  ifelse(nchar(x) > width, paste0(substr(x, 1, width-1), "…"), x)

# ---- 5a: Top significant sets, NES bar chart ---------------
# Show top 30 by padj (or all if fewer)
top_n_bar <- 30
plot_df <- res %>%
  slice_min(padj, n=top_n_bar, with_ties=TRUE) %>%
  mutate(
    sig       = padj <= opt$padj_thresh,
    direction = ifelse(NES > 0, "Up", "Down"),
    label_nm  = clean_name(gene_set),
    label_nm  = reorder(label_nm, NES)
  )

p_bar <- ggplot(plot_df, aes(x=label_nm, y=NES, fill=direction, alpha=sig)) +
  geom_col(width=0.75) +
  geom_hline(yintercept=0, linewidth=0.4, colour="black") +
  scale_fill_manual(values=c("Up"="#4E79A7","Down"="#E15759"), name="Direction") +
  scale_alpha_manual(values=c("TRUE"=1.0,"FALSE"=0.3),
                     labels=c("TRUE"=paste0("padj ≤ ",opt$padj_thresh),
                              "FALSE"="not significant"),
                     name=NULL) +
  coord_flip() +
  labs(
    x=NULL, y="Normalised Enrichment Score (NES)",
    title=sprintf("fgsea: top %d gene sets by padj — %s", top_n_bar, opt$label),
    subtitle=sprintf("GMT: %s  |  stat: %s  |  %d/%d sets significant (padj ≤ %.2f)",
                     basename(opt$gmt), opt$stat_col,
                     nrow(sig), nrow(res), opt$padj_thresh)
  ) +
  theme_gsea + theme(legend.position="bottom")

print(p_bar)

# ---- 5b: Volcano-style: NES vs -log10(padj) ----------------
res_vol <- res %>%
  mutate(
    log10p    = -log10(pmax(padj, 1e-10)),
    sig       = padj <= opt$padj_thresh,
    direction = ifelse(NES > 0, "Up","Down"),
    top_label = sig & (abs(NES) > quantile(abs(NES[sig | TRUE]), 0.80, na.rm=TRUE))
  )

p_vol <- ggplot(res_vol, aes(x=NES, y=log10p, colour=direction, alpha=sig, size=sig)) +
  geom_point() +
  {if (requireNamespace("ggrepel", quietly=TRUE) && any(res_vol$top_label))
    ggrepel::geom_text_repel(
      data=filter(res_vol, top_label),
      aes(label=clean_name(gene_set, 40)),
      size=2.8, max.overlaps=25, segment.colour="grey60",
      show.legend=FALSE
    )
  } +
  geom_hline(yintercept=-log10(opt$padj_thresh), linetype="dashed",
             colour="grey40", linewidth=0.5) +
  geom_vline(xintercept=0, linewidth=0.3, colour="black") +
  scale_colour_manual(values=c("Up"="#4E79A7","Down"="#E15759"), name="Direction") +
  scale_alpha_manual(values=c("TRUE"=0.85,"FALSE"=0.25), guide="none") +
  scale_size_manual(values=c("TRUE"=2.2,"FALSE"=1.2), guide="none") +
  labs(x="NES", y=expression(-log[10](padj)),
       title="NES vs. significance",
       subtitle="Dashed line = padj threshold; labels on top 20% by |NES| among all sets") +
  theme_gsea + theme(legend.position="bottom")

print(p_vol)

# ---- 5c: NES vs gene set size ------------------------------
p_size <- ggplot(res_vol, aes(x=n_genes_in_de, y=NES,
                               colour=direction, alpha=sig, size=sig)) +
  geom_point() +
  geom_hline(yintercept=0, linetype="dashed", colour="grey50", linewidth=0.4) +
  scale_colour_manual(values=c("Up"="#4E79A7","Down"="#E15759"), name="Direction") +
  scale_alpha_manual(values=c("TRUE"=0.85,"FALSE"=0.25), guide="none") +
  scale_size_manual(values=c("TRUE"=2.2,"FALSE"=1.2), guide="none") +
  labs(x="Genes in set found in DE list",
       y="NES",
       title="Gene set size vs. enrichment score",
       subtitle="Narrow sets with high |NES| may reflect data-specific signatures") +
  theme_gsea + theme(legend.position="bottom")

print(p_size)

# ---- 5d: Individual enrichment plots (significant sets first) ----
sets_ordered <- res %>%
  arrange(padj <= opt$padj_thresh, desc(abs(NES))) %>%   # sig first
  pull(gene_set)
sets_to_plot <- head(sets_ordered, opt$n_plot)

for (gs in sets_to_plot) {
  tryCatch({
    gs_res  <- res %>% filter(gene_set == gs)
    is_sig  <- gs_res$padj <= opt$padj_thresh
    sig_tag <- if (is_sig) sprintf("padj=%.4f ✓", gs_res$padj) else sprintf("padj=%.3f", gs_res$padj)

    p_enrich <- plotEnrichment(gene_sets[[gs]], ranks) +
      labs(
        title    = clean_name(gs, 80),
        subtitle = sprintf("%s  |  NES=%.3f  |  size=%d (in DE: %d)  |  leading edge: %d genes",
                           sig_tag, gs_res$NES,
                           gs_res$n_genes_in_set,
                           gs_res$n_genes_in_de,
                           gs_res$n_leading_edge),
        x        = sprintf("Gene rank (by %s)", opt$stat_col),
        y        = "Enrichment score"
      ) +
      theme_gsea +
      theme(plot.title = element_text(
        face   = if (is_sig) "bold" else "plain",
        colour = if (!is_sig) "grey50"
                else if (gs_res$NES > 0) "#4E79A7" else "#E15759"
      ))

    print(p_enrich)
  }, error=function(e) {
    message("Skipping enrichment plot for '", gs, "': ", e$message)
  })
}

# ---- 5e: Leading-edge heatmap (significant sets, top genes) -----
if (nrow(sig) > 0) {
  le_long <- sig %>%
    select(gene_set, leadingEdge_str, NES) %>%
    mutate(genes = strsplit(leadingEdge_str, ";")) %>%
    unnest(genes) %>%
    filter(genes != "") %>%
    left_join(de %>% rename(genes=gene), by="genes")

  # Keep top 50 leading-edge genes by max |rank_stat|
  top_le_genes <- le_long %>%
    group_by(genes) %>%
    summarise(max_abs=max(abs(rank_stat), na.rm=TRUE), .groups="drop") %>%
    slice_max(max_abs, n=50) %>%
    pull(genes)

  le_mat <- le_long %>%
    filter(genes %in% top_le_genes) %>%
    select(gene_set, genes, rank_stat) %>%
    pivot_wider(names_from=gene_set, values_from=rank_stat, values_fill=NA) %>%
    column_to_rownames("genes")

  if (nrow(le_mat) > 1 && ncol(le_mat) >= 1) {
    tryCatch({
      # Trim long column names for display
      colnames(le_mat) <- clean_name(colnames(le_mat), 45)
      pheatmap::pheatmap(
        le_mat,
        cluster_cols  = ncol(le_mat) > 1,
        cluster_rows  = TRUE,
        color         = colorRampPalette(c("#2166ac","white","#d6604d"))(101),
        main          = sprintf("Leading-edge genes — significant gene sets (padj ≤ %.2f)\nColour = %s",
                                opt$padj_thresh, opt$stat_col),
        na_col        = "grey92",
        fontsize      = 8,
        fontsize_row  = 7,
        fontsize_col  = 7,
        border_color  = NA,
        angle_col     = 45
      )
    }, error=function(e) message("Leading-edge heatmap skipped: ", e$message))
  }
}

dev.off()
message("Plots written: ", pdf_path)

# ============================================================
# 6. Console summary
# ============================================================
cat("\n── fgsea (GMT) summary ────────────────────────────────\n")
cat(sprintf("  Comparison  : %s\n", opt$label))
cat(sprintf("  GMT file    : %s\n", basename(opt$gmt)))
cat(sprintf("  Stat used   : %s\n", opt$stat_col))
cat(sprintf("  DE genes    : %d ranked\n", length(ranks)))
cat(sprintf("  Gene sets   : %d tested (size %d–%d)\n",
            nrow(res), opt$min_size, opt$max_size))
cat(sprintf("  Significant (padj ≤ %.2f): %d\n\n", opt$padj_thresh, nrow(sig)))

if (nrow(sig) > 0) {
  print_cols <- intersect(c("gene_set","NES","pval","padj",
                             "n_genes_in_de","n_leading_edge","description"),
                          names(sig))
  sig_df <- as.data.frame(sig)
  print(sig_df[seq_len(min(20, nrow(sig_df))), print_cols],
        digits=3, row.names=FALSE)
  if (nrow(sig_df) > 20) cat(sprintf("  ... and %d more (see %s)\n", nrow(sig_df)-20, sig_path))
}
cat("────────────────────────────────────────────────────────\n")
