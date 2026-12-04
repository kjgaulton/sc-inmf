#!/usr/bin/env Rscript
# ============================================================
# run_fgsea_factor_loadings_directional.R
# Directional variant of run_fgsea_factor_loadings.R: instead of one GMT
# of undirected gene sets, takes TWO GMT files per comparison/condition --
# one of genes UP-regulated in that condition, one of genes DOWN-regulated
# in the SAME condition (paired by identical set name across both files)
# -- and asks a directional question for every factor x comparison pair:
#
#   Does this factor's gene program look like the UP side of this
#   condition (UP genes enriched at the top of the factor's loading
#   ranking, DOWN genes showing no enrichment), the DOWN side (reverse),
#   both (non-specific), or neither?
#
# This is a stricter, more interpretable test than running a single
# undirected GMT: a factor that's merely broadly "busy" (correlated with
# both the up- and down-regulated ends of a condition) is flagged
# separately from one that's cleanly aligned with just one direction.
#
# NOT the same as run_fgsea_factor_loadings.R (single undirected GMT, no
# directional pairing/classification) or run_fgsea_factors.R (factor
# programs AS gene sets tested against a DESeq2 ranking). This script
# still has no DE step of its own -- factor loadings are the ranking
# statistic, exactly as in run_fgsea_factor_loadings.R; the UP/DOWN GMTs
# supply pre-computed directional gene sets (e.g. from your own DESeq2
# up/down splits) to test against that ranking.
#
# Works with factor_gene_programs.csv from ANY of the three pipelines in
# this repo (run_curated_nmf.R, run_spectra.py, run_liger_nmf.R) -- they
# share the same genes x factors schema.
#
# Usage:
#   Rscript run_fgsea_factor_loadings_directional.R \
#       --factor_programs /path/to/factor_gene_programs.csv \
#       --gmt_up           /path/to/up_regulated_gene_sets.gmt \
#       --gmt_down         /path/to/down_regulated_gene_sets.gmt \
#       [--factors        "Exhausted,Effector,Memory"] \
#       [--gene_col        gene] \
#       [--out_prefix      /path/to/output/fgsea_loadings_directional] \
#       [--padj_thresh     0.25] \
#       [--min_size        5] \
#       [--max_size        500] \
#       [--nperm           1000] \
#       [--filter_sets     "Cirrhosis_vs"] \
#       [--ignore_case] \
#       [--n_plot          10]
#
# --gmt_up / --gmt_down: two GMT files. A "comparison" is a set NAME that
#   appears in BOTH files (e.g. "Cirrhosis_vs_Healthy" with an UP gene
#   list in --gmt_up and a DOWN gene list in --gmt_down under that same
#   name) -- any set name present in only one file is skipped with a
#   warning, since a directional test needs both sides.
#
# --factors: comma-separated factor/column names to test. Default:
#   every column in --factor_programs except the gene-name column
#   (i.e. every factor, including a Spectra "background" column if present
#   -- exclude those explicitly via --factors if unwanted).
#
# GMT format (tab-delimited, one gene set per line):
#   <comparison_name> <description> <gene1> <gene2> ...
#
# Classification (per factor x comparison), from each direction's fgsea
# result classified as one of:
#   enriched   padj <= --padj_thresh AND NES > 0 (genes enriched at the
#              TOP of the ranking -- the only sign that means "this
#              factor's defining genes overlap this gene set")
#   discordant padj <= --padj_thresh BUT NES < 0 (genes enriched at the
#              BOTTOM instead -- statistically significant, but not in
#              the direction that would support a real match)
#   null       padj  > --padj_thresh (no significant enrichment either way)
#   untestable gene set didn't pass --min_size/--max_size against this
#              factor's ranking
# combined into one of five categories:
#   up_only        UP enriched,  DOWN null       -- factor tracks the UP side
#   down_only      DOWN enriched, UP null        -- factor tracks the DOWN side
#   both_enriched  UP enriched AND DOWN enriched  -- non-specific
#   neither        UP null AND DOWN null          -- no association
#   discordant     either side is "discordant" (significant, wrong sign)
#   untestable     either side didn't pass the size filter
#
# Outputs (all prefixed with --out_prefix):
#   _results.csv        Full fgsea results, long format: one row per
#                        factor x comparison x direction (up/down)
#   _classification.csv One row per factor x comparison: both directions'
#                        NES/padj side by side, per-direction state, and
#                        the combined category
#   _significant.csv    _classification.csv rows in
#                        {up_only, down_only, both_enriched, discordant}
#                        (i.e. everything but neither/untestable)
#   _plots.pdf           Category heatmap (factors x comparisons) +
#                        per-factor paired UP/DOWN NES barplots (one page
#                        per factor) + up/down enrichment plot pairs for
#                        the top --n_plot up_only/down_only/discordant hits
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
  make_option("--gmt_up",          type="character",
              help="GMT of UP-regulated gene sets, one per comparison/condition (required)"),
  make_option("--gmt_down",        type="character",
              help="GMT of DOWN-regulated gene sets, one per comparison/condition, paired by identical set name with --gmt_up (required)"),
  make_option("--factors",         type="character", default=NULL,
              help="Comma-separated factor/column names to test [default: all]"),
  make_option("--gene_col",        type="character", default=NULL,
              help="Gene-name column in --factor_programs [default: auto-detect]"),
  make_option("--out_prefix",      type="character", default=NULL,
              help="Output file prefix [default: same dir as --factor_programs, named fgsea_loadings_directional]"),
  make_option("--padj_thresh",     type="double",    default=0.25,
              help="Adjusted p-value threshold for significance, used for BOTH the 'enriched' and the 'null' (no change) side [default: 0.25]"),
  make_option("--min_size",        type="integer",   default=5,
              help="Min gene set size for fgsea [default: 5]"),
  make_option("--max_size",        type="integer",   default=500,
              help="Max gene set size for fgsea [default: 500]"),
  make_option("--eps",             type="double",    default=1e-50,
              help="fgseaMultilevel eps (smallest p-value resolved). 0 can make strongly enriched sets run for hours [default: 1e-50]"),
  make_option("--nperm",           type="integer",   default=1000,
              help="Permutations for fgseaMultilevel's nPermSimple fallback [default: 1000]"),
  make_option("--filter_sets",     type="character", default=NULL,
              help="Comma-separated substrings; keep only comparisons whose (paired) name contains at least one [optional]"),
  make_option("--n_plot",          type="integer",   default=10,
              help="Max up/down enrichment plot PAIRS, chosen by best padj among up_only/down_only/discordant hits [default: 10]"),
  make_option("--seed",            type="integer",   default=42,
              help="Random seed [default: 42]"),
  make_option("--ignore_case",     action="store_true", default=FALSE,
              help="Match gene names case-insensitively (converts factor programs and both GMTs to uppercase) [default: FALSE]")
)
opt <- parse_args(OptionParser(option_list=opt_list))

if (is.null(opt$factor_programs)) stop("--factor_programs is required")
if (is.null(opt$gmt_up))          stop("--gmt_up is required")
if (is.null(opt$gmt_down))        stop("--gmt_down is required")

set.seed(opt$seed)

out_prefix <- if (!is.null(opt$out_prefix)) {
  opt$out_prefix
} else {
  file.path(dirname(opt$factor_programs), "fgsea_loadings_directional")
}
dir.create(dirname(out_prefix), showWarnings=FALSE, recursive=TRUE)

message("Factor programs : ", opt$factor_programs)
message("GMT (up)        : ", opt$gmt_up)
message("GMT (down)      : ", opt$gmt_down)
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

# Drop duplicate gene rows (keep first occurrence, mirroring run_fgsea_factor_loadings.R)
fp <- fp_raw %>%
  rename(gene = all_of(gene_col)) %>%
  filter(!is.na(gene), gene != "")
n_dup <- sum(duplicated(fp$gene))
if (n_dup > 0) {
  message(sprintf("Removing %d duplicate gene row(s) (keeping first occurrence).", n_dup))
  fp <- fp %>% distinct(gene, .keep_all=TRUE)
}

# ============================================================
# 2. Parse both GMT files and pair comparisons by set name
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

gmt_up   <- parse_gmt(opt$gmt_up)
gmt_down <- parse_gmt(opt$gmt_down)
message(sprintf("GMT (up)   loaded: %d gene set(s)", length(gmt_up$pathways)))
message(sprintf("GMT (down) loaded: %d gene set(s)", length(gmt_down$pathways)))

only_up   <- setdiff(names(gmt_up$pathways),   names(gmt_down$pathways))
only_down <- setdiff(names(gmt_down$pathways), names(gmt_up$pathways))
if (length(only_up) > 0)
  message(sprintf("Skipping %d comparison(s) present only in --gmt_up (no paired DOWN set): %s",
                  length(only_up), paste(only_up, collapse=", ")))
if (length(only_down) > 0)
  message(sprintf("Skipping %d comparison(s) present only in --gmt_down (no paired UP set): %s",
                  length(only_down), paste(only_down, collapse=", ")))

comparisons <- intersect(names(gmt_up$pathways), names(gmt_down$pathways))
if (length(comparisons) == 0)
  stop("No comparison names are shared between --gmt_up and --gmt_down -- nothing to pair. ",
       "Set names must match EXACTLY across both files.")
message(sprintf("Paired comparisons: %d (%s)", length(comparisons), paste(comparisons, collapse=", ")))

if (!is.null(opt$filter_sets)) {
  filters  <- trimws(strsplit(opt$filter_sets, ",")[[1]])
  keep_idx <- sapply(comparisons, function(nm)
    any(sapply(filters, function(f) grepl(f, nm, fixed=TRUE))))
  comparisons <- comparisons[keep_idx]
  message(sprintf("After filter ('%s'): %d comparison(s) retained", opt$filter_sets, length(comparisons)))
}
if (length(comparisons) == 0)
  stop("No comparisons remain after filtering. Check --filter_sets or the GMT files.")

up_sets    <- gmt_up$pathways[comparisons]
down_sets  <- gmt_down$pathways[comparisons]
up_descs   <- gmt_up$descriptions[comparisons]
down_descs <- gmt_down$descriptions[comparisons]

# ---- Overlap diagnostic (against the full factor-program gene universe) ----
universe <- fp$gene
all_sets_combined <- c(up_sets, down_sets)
fp_sample  <- head(universe, 8)
gmt_sample <- head(all_sets_combined[[1]], 8)
message("Sample factor-program genes: ", paste(fp_sample, collapse=", "))
message("Sample GMT genes           : ", paste(gmt_sample, collapse=", "))

n_in_exact <- sapply(all_sets_combined, function(gs) sum(gs %in% universe))
pct_exact  <- 100 * mean(n_in_exact / lengths(all_sets_combined))
universe_upper <- toupper(universe)
n_in_ci    <- sapply(lapply(all_sets_combined, toupper), function(gs) sum(gs %in% universe_upper))
pct_ci     <- 100 * mean(n_in_ci / lengths(all_sets_combined))
message(sprintf("Gene coverage (up+down combined): %.0f%% exact match, %.0f%% case-insensitive match", pct_exact, pct_ci))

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
  up_sets   <- lapply(up_sets, toupper)
  down_sets <- lapply(down_sets, toupper)
}

# ============================================================
# 3. Run fgsea per factor, per direction
# ============================================================
run_fgsea_one_direction <- function(factor_name, gene_sets, direction_label) {
  ranks_df <- fp %>%
    select(gene, loading = all_of(factor_name)) %>%
    filter(!is.na(loading))
  ranks <- deframe(ranks_df)
  # Sparse loadings (many identical values) slow fgseaMultilevel; break ties with
  # negligible seeded noise.
  if (anyDuplicated(ranks)) {
    sdv <- sd(ranks); if (!is.finite(sdv) || sdv == 0) sdv <- 1
    ranks <- ranks + rnorm(length(ranks), sd = sdv * 1e-8)
  }
  ranks <- sort(ranks, decreasing=TRUE)

  set_sizes <- sapply(gene_sets, function(gs) sum(gs %in% names(ranks)))
  testable  <- set_sizes >= opt$min_size & set_sizes <= opt$max_size
  if (sum(testable) == 0) {
    message(sprintf("  [%s / %s] No comparisons pass the size filter — skipping.", factor_name, direction_label))
    return(NULL)
  }

  message(sprintf("  [%s / %s] Running fgseaMultilevel (%d / %d comparisons testable)...",
                  factor_name, direction_label, sum(testable), length(gene_sets)))

  res <- fgseaMultilevel(
    pathways    = gene_sets[testable],
    stats       = ranks,
    minSize     = opt$min_size,
    maxSize     = opt$max_size,
    eps         = opt$eps,
    nPermSimple = opt$nperm
  )

  desc_lookup <- if (direction_label == "up") up_descs else down_descs

  res %>%
    mutate(
      factor          = factor_name,
      direction       = direction_label,
      description     = desc_lookup[pathway],
      n_genes_in_set  = lengths(gene_sets[pathway]),
      n_genes_ranked  = sapply(pathway, function(p) sum(gene_sets[[p]] %in% names(ranks))),
      leadingEdge_str = sapply(leadingEdge, paste, collapse=";"),
      n_leading_edge  = lengths(leadingEdge)
    ) %>%
    select(-leadingEdge) %>%
    rename(comparison = pathway)
}

results_list <- list()
for (fct in factor_cols) {
  up_res   <- run_fgsea_one_direction(fct, up_sets,   "up")
  down_res <- run_fgsea_one_direction(fct, down_sets, "down")
  results_list <- c(results_list, list(up_res, down_res))
}
results_list <- Filter(Negate(is.null), results_list)

if (length(results_list) == 0)
  stop("No factor produced testable fgsea results for either direction. Check --min_size/--max_size and gene overlap.")

res <- bind_rows(results_list) %>%
  arrange(factor, comparison, direction, padj, pval) %>%
  relocate(factor, comparison, direction)

# ============================================================
# 4. Pair up/down results per (factor, comparison) and classify
# ============================================================
# Per-direction state:
#   enriched   padj <= thresh AND NES > 0 (top of ranking -- the only sign
#              that supports "this factor's program overlaps this set")
#   discordant padj <= thresh but NES < 0 (significant, but enriched at the
#              BOTTOM of the ranking -- not evidence of a real match)
#   null       padj  > thresh (no significant enrichment)
#   untestable this (factor, comparison, direction) triple didn't pass the
#              size filter (no fgsea row at all)
direction_state <- function(padj, nes) {
  if (is.na(padj) || is.na(nes)) return("untestable")
  if (padj <= opt$padj_thresh) {
    if (nes > 0) "enriched" else "discordant"
  } else {
    "null"
  }
}

classify_pair <- function(up_state, down_state) {
  if (up_state == "untestable" || down_state == "untestable") return("untestable")
  if (up_state == "discordant" || down_state == "discordant") return("discordant")
  if (up_state == "enriched"   && down_state == "enriched")   return("both_enriched")
  if (up_state == "enriched"   && down_state == "null")       return("up_only")
  if (up_state == "null"       && down_state == "enriched")   return("down_only")
  "neither"  # up == null && down == null
}

all_pairs <- expand.grid(factor = factor_cols, comparison = comparisons, stringsAsFactors = FALSE)

class_rows <- lapply(seq_len(nrow(all_pairs)), function(i) {
  fct <- all_pairs$factor[i]
  cmp <- all_pairs$comparison[i]

  up_row   <- res %>% filter(factor == fct, comparison == cmp, direction == "up")
  down_row <- res %>% filter(factor == fct, comparison == cmp, direction == "down")

  up_nes   <- if (nrow(up_row) > 0)   up_row$NES[1]   else NA_real_
  up_padj  <- if (nrow(up_row) > 0)   up_row$padj[1]  else NA_real_
  up_pval  <- if (nrow(up_row) > 0)   up_row$pval[1]  else NA_real_
  down_nes  <- if (nrow(down_row) > 0) down_row$NES[1]  else NA_real_
  down_padj <- if (nrow(down_row) > 0) down_row$padj[1] else NA_real_
  down_pval <- if (nrow(down_row) > 0) down_row$pval[1] else NA_real_

  up_state   <- direction_state(up_padj, up_nes)
  down_state <- direction_state(down_padj, down_nes)
  category   <- classify_pair(up_state, down_state)

  data.frame(
    factor       = fct,
    comparison   = cmp,
    up_NES       = up_nes,   up_pval  = up_pval,  up_padj  = up_padj,  up_state   = up_state,
    down_NES     = down_nes, down_pval = down_pval, down_padj = down_padj, down_state = down_state,
    category     = category,
    stringsAsFactors = FALSE
  )
})
classification <- bind_rows(class_rows) %>% arrange(factor, comparison)

# ============================================================
# 5. Write output tables
# ============================================================
results_path <- paste0(out_prefix, "_results.csv")
write_csv(res, results_path)
message("\nFull results written: ", results_path)

class_path <- paste0(out_prefix, "_classification.csv")
write_csv(classification, class_path)
message("Classification written: ", class_path)

sig <- classification %>% filter(category %in% c("up_only", "down_only", "both_enriched", "discordant"))
sig_path <- paste0(out_prefix, "_significant.csv")
write_csv(sig, sig_path)
message(sprintf("Non-null/testable classifications: %d / %d  →  %s", nrow(sig), nrow(classification), sig_path))

cat_counts <- table(factor(classification$category,
                           levels = c("up_only","down_only","both_enriched","neither","discordant","untestable")))
message("\nCategory counts (factor x comparison pairs):")
for (nm in names(cat_counts)) message(sprintf("  %-14s: %d", nm, cat_counts[[nm]]))

# ============================================================
# 6. Plots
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

category_colors <- c(
  up_only       = "#4E79A7",
  down_only     = "#E15759",
  both_enriched = "#B07AA1",
  neither       = "grey85",
  discordant    = "#F28E2B",
  untestable    = "grey95"
)

# ---- 6a: Overview heatmap -- category across factors x comparisons ----
tryCatch({
  hm_df <- classification %>%
    mutate(comparison_label = clean_name(comparison, 55))

  p_heat <- ggplot(hm_df, aes(x = factor, y = comparison_label, fill = category)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = category_colors, name = "Category", drop = FALSE) +
    labs(
      x = NULL, y = NULL,
      title = "Directional classification: factors × comparisons",
      subtitle = sprintf("padj thresh = %.2f (both 'enriched' and 'no change' sides)  |  UP GMT: %s  |  DOWN GMT: %s",
                         opt$padj_thresh, basename(opt$gmt_up), basename(opt$gmt_down))
    ) +
    theme_gsea +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  print(p_heat)
}, error=function(e) message("Overview heatmap skipped: ", e$message))

# ---- 6b: Per-factor paired UP/DOWN NES barplots (one page per factor) ----
for (fct in factor_cols) {
  fct_res <- res %>% filter(factor == fct)
  if (nrow(fct_res) == 0) next

  fct_class <- classification %>% filter(factor == fct)
  # Order comparisons by how "interesting" the result is (non-neutral
  # categories first, then by best padj across both directions)
  fct_class <- fct_class %>%
    mutate(best_padj = pmin(up_padj, down_padj, na.rm = TRUE)) %>%
    arrange(category == "neither", category == "untestable", best_padj)
  top_n_bar <- min(20, nrow(fct_class))
  keep_cmps <- head(fct_class$comparison, top_n_bar)

  plot_df <- fct_res %>%
    filter(comparison %in% keep_cmps) %>%
    mutate(
      is_sig    = padj <= opt$padj_thresh,
      label_nm  = clean_name(comparison),
      direction = factor(direction, levels = c("up","down"), labels = c("UP genes","DOWN genes"))
    )
  plot_df$label_nm <- factor(plot_df$label_nm, levels = rev(unique(clean_name(keep_cmps))))

  p_bar <- ggplot(plot_df, aes(x=label_nm, y=NES, fill=direction, alpha=is_sig)) +
    geom_col(position = position_dodge(width=0.8), width=0.7) +
    geom_hline(yintercept=0, linewidth=0.4, colour="black") +
    scale_fill_manual(values=c("UP genes"="#4E79A7","DOWN genes"="#E15759"), name=NULL) +
    scale_alpha_manual(values=c("TRUE"=1.0,"FALSE"=0.3),
                       labels=c("TRUE"=paste0("padj ≤ ",opt$padj_thresh), "FALSE"="not significant"),
                       name=NULL) +
    coord_flip() +
    labs(
      x=NULL, y="Normalised Enrichment Score (NES)",
      title=sprintf("Factor '%s': UP vs. DOWN gene sets by comparison", fct),
      subtitle=sprintf("Genes ranked by loading in this factor  |  NES > 0 = enriched at top (real match)  |  top %d of %d comparisons shown",
                       top_n_bar, nrow(fct_class))
    ) +
    theme_gsea + theme(legend.position="bottom")

  print(p_bar)
}

# ---- 6c: Up/down enrichment plot PAIRS for top hits ----
# Only pulls from categories where the direction actually means something
# (up_only, down_only, discordant) -- "both_enriched"/"neither" aren't
# informative to look at one comparison at a time the same way.
top_hits <- classification %>%
  filter(category %in% c("up_only","down_only","discordant")) %>%
  mutate(best_padj = pmin(up_padj, down_padj, na.rm = TRUE)) %>%
  arrange(best_padj) %>%
  head(opt$n_plot)

for (i in seq_len(nrow(top_hits))) {
  fct <- top_hits$factor[i]
  cmp <- top_hits$comparison[i]
  hit_category <- top_hits$category[i]

  ranks_df <- fp %>% select(gene, loading = all_of(fct)) %>% filter(!is.na(loading))
  ranks    <- sort(deframe(ranks_df), decreasing=TRUE)

  for (dir_label in c("up","down")) {
    tryCatch({
      gene_sets_this <- if (dir_label == "up") up_sets else down_sets
      row <- top_hits[i, ]
      nes  <- if (dir_label == "up") row$up_NES   else row$down_NES
      padj <- if (dir_label == "up") row$up_padj  else row$down_padj
      state <- if (dir_label == "up") row$up_state else row$down_state
      if (is.na(nes) || is.na(padj)) {
        message(sprintf("Skipping %s/%s (%s): untestable.", fct, cmp, dir_label))
        next
      }
      sig_tag <- sprintf("padj=%.4f [%s]", padj, state)

      p_enrich <- plotEnrichment(gene_sets_this[[cmp]], ranks) +
        labs(
          title    = sprintf("%s — %s (%s genes)", fct, clean_name(cmp, 55), toupper(dir_label)),
          subtitle = sprintf("Category: %s  |  %s  |  NES=%.3f  |  size=%d",
                             hit_category, sig_tag, nes, length(gene_sets_this[[cmp]])),
          x = sprintf("Gene rank (by loading on factor '%s')", fct),
          y = "Enrichment score"
        ) +
        theme_gsea +
        theme(plot.title = element_text(
          face   = if (state == "enriched") "bold" else "plain",
          colour = if (state == "enriched") (if (dir_label=="up") "#4E79A7" else "#E15759")
                   else if (state == "discordant") "#F28E2B" else "grey50"
        ))
      print(p_enrich)
    }, error=function(e) message("Skipping enrichment plot for '", fct, " / ", cmp, " / ", dir_label, "': ", e$message))
  }
}

dev.off()
message("Plots written: ", pdf_path)

# ============================================================
# 7. Console summary
# ============================================================
cat("\n── fgsea (directional factor loadings vs. UP/DOWN GMTs) summary ─────────────\n")
cat(sprintf("  Factors tested   : %d (%s)\n", length(factor_cols), paste(factor_cols, collapse=", ")))
cat(sprintf("  GMT (up)         : %s\n", basename(opt$gmt_up)))
cat(sprintf("  GMT (down)       : %s\n", basename(opt$gmt_down)))
cat(sprintf("  Comparisons      : %d paired (size %d–%d)\n", length(comparisons), opt$min_size, opt$max_size))
cat(sprintf("  padj threshold   : %.2f (both enriched and null sides)\n\n", opt$padj_thresh))

for (nm in names(cat_counts)) cat(sprintf("  %-14s: %d\n", nm, cat_counts[[nm]]))

interesting <- classification %>% filter(category %in% c("up_only","down_only")) %>%
  mutate(best_padj = pmin(up_padj, down_padj, na.rm = TRUE)) %>%
  arrange(best_padj)
if (nrow(interesting) > 0) {
  cat(sprintf("\nTop directional matches (up_only / down_only, padj ≤ %.2f):\n", opt$padj_thresh))
  print_df <- as.data.frame(interesting)[, c("factor","comparison","category","up_NES","up_padj","down_NES","down_padj")]
  print(print_df[seq_len(min(25, nrow(print_df))), ], digits=3, row.names=FALSE)
  if (nrow(print_df) > 25) cat(sprintf("  ... and %d more (see %s)\n", nrow(print_df)-25, class_path))
}
cat("──────────────────────────────────────────────────────────\n")
