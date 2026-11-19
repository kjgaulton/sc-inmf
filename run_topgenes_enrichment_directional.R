#!/usr/bin/env Rscript
# ============================================================
# run_topgenes_enrichment_directional.R
# Sibling of run_fgsea_factor_loadings_directional.R, testing the SAME
# directional question -- does a factor's program look like the UP side
# of a condition, the DOWN side, both, or neither -- but with a simpler,
# non-rank-based test: instead of fgsea against the FULL loading ranking,
# each factor is reduced to its top N genes by loading (--n_top_genes),
# and that fixed gene list is tested for overlap enrichment against each
# paired UP/DOWN gene set via a one-sided Fisher's exact (hypergeometric)
# test, against a defined background gene universe.
#
# Use this instead of the fgsea version when you'd rather reason about
# "does this factor's top N genes overlap this gene set more than
# expected by chance" than "is this gene set enriched at the top of the
# factor's full ranking" -- simpler to interpret, no permutation/ranking
# statistics, but throws away the ranking information below the top N.
#
# NOT the same as run_fgsea_factor_loadings_directional.R (fgsea against
# the full ranking), run_fgsea_factor_loadings.R (single undirected GMT,
# fgsea), or run_fgsea_factors.R (factor programs AS gene sets tested
# against a DESeq2 ranking). This script has no DE step and no ranking
# step -- it's a fixed top-N gene list vs. a fixed gene set, tested for
# overlap.
#
# Works with factor_gene_programs.csv from ANY of the three pipelines in
# this repo (run_curated_nmf.R, run_spectra.py, run_liger_nmf.R) -- they
# share the same genes x factors schema.
#
# Usage:
#   Rscript run_topgenes_enrichment_directional.R \
#       --factor_programs /path/to/factor_gene_programs.csv \
#       --gmt_up           /path/to/up_regulated_gene_sets.gmt \
#       --gmt_down         /path/to/down_regulated_gene_sets.gmt \
#       [--n_top_genes     100] \
#       [--factors        "Exhausted,Effector,Memory"] \
#       [--gene_col        gene] \
#       [--out_prefix      /path/to/output/topgenes_enrichment_directional] \
#       [--padj_thresh     0.25] \
#       [--min_size        5] \
#       [--max_size        500] \
#       [--filter_sets     "Cirrhosis_vs"] \
#       [--ignore_case] \
#       [--n_plot          10] \
#       [--pseudobulk_tpm  /path/to/pseudobulk_donor_tpm.csv]
#
# --gmt_up / --gmt_down: two GMT files. A "comparison" is a set NAME that
#   appears in BOTH files (e.g. "Cirrhosis_vs_Healthy" with an UP gene
#   list in --gmt_up and a DOWN gene list in --gmt_down under that same
#   name) -- any set name present in only one file is skipped with a
#   warning, since a directional test needs both sides.
#
# --n_top_genes: for each factor, the top N genes by loading in
#   --factor_programs become that factor's fixed "program" gene list --
#   same convention as run_cre_homer_enrichment.R.
#
# Background/universe for the Fisher's exact test: the INTERSECTION of
# (a) every gene in --factor_programs and (b) every gene appearing
# anywhere in --gmt_up or --gmt_down (across all comparisons, after
# --filter_sets). This grounds "expected by chance" in genes that were
# both actually measured/factorized AND annotated somewhere in the
# up/down gene sets, rather than inflating the universe with genes
# neither side could ever have flagged.
#
# --factors: comma-separated factor/column names to test. Default:
#   every column in --factor_programs except the gene-name column
#   (i.e. every factor, including a Spectra "background" column if present
#   -- exclude those explicitly via --factors if unwanted).
#
# GMT format (tab-delimited, one gene set per line):
#   <comparison_name> <description> <gene1> <gene2> ...
#
# Test: one-sided Fisher's exact test (alternative="greater", i.e.
# OVER-representation only -- a top-N gene list can't be "depleted" in a
# gene set in any way that supports a directional match, so under-
# representation isn't tested here, unlike a rank-based test where
# "enriched at the wrong end" is a meaningful discordant signal).
#
# Classification (per factor x comparison), from each direction's test
# classified as one of:
#   enriched    padj <= --padj_thresh (top-N genes overlap this gene set
#               more than expected by chance)
#   null        padj  > --padj_thresh (no significant over-representation)
#   untestable  this gene set's size within the universe fell outside
#               --min_size/--max_size
# combined into one of four categories:
#   up_only        UP enriched,  DOWN null       -- factor tracks the UP side
#   down_only      DOWN enriched, UP null        -- factor tracks the DOWN side
#   both_enriched  UP enriched AND DOWN enriched  -- non-specific
#   neither        UP null AND DOWN null          -- no association
#   untestable     either side didn't pass the size filter
#
# Outputs (all prefixed with --out_prefix):
#   _results.csv        Full test results, long format: one row per
#                        factor x comparison x direction (up/down)
#   _classification.csv One row per factor x comparison: both directions'
#                        overlap/odds-ratio/padj side by side, per-
#                        direction state, and the combined category
#   _significant.csv    _classification.csv rows in
#                        {up_only, down_only, both_enriched}
#                        (i.e. everything but neither/untestable)
#   _plots.pdf           Category heatmap (factors x comparisons) +
#                        per-factor paired UP/DOWN -log10(padj) barplots
#                        (one page per factor) + observed-vs-expected
#                        overlap barplots for the top --n_plot
#                        up_only/down_only hits
#
# --pseudobulk_tpm: when a comparison's own name is itself a gene (e.g. a
#   CRISPR knockdown/knockout comparison literally named "RFX3"), pass
#   --pseudobulk_tpm (a pseudobulk_donor_tpm.csv from run_curated_nmf.R /
#   run_liger_nmf.R / run_spectra.py's --donor_col output) to check every
#   comparison name directly against that file's gene list. _results.csv
#   and _classification.csv then gain two columns: comparison_gene (the
#   comparison name, if it matched a gene) and comparison_gene_avg_tpm
#   (that gene's own mean TPM across donors) -- e.g. for a comparison named
#   "RFX3", this is RFX3's own average expression, NOT the top genes or the
#   up/down gene set's expression. Both are NA when the comparison name
#   doesn't match a gene in --pseudobulk_tpm, or --pseudobulk_tpm isn't
#   supplied.
#
# Required packages: optparse, dplyr, readr, ggplot2, tibble, tidyr
# (no fgsea/pheatmap dependency -- lighter than the fgsea sibling script)
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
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
  make_option("--n_top_genes",     type="integer",   default=100,
              help="Top N genes by loading to use as each factor's program gene list [default: 100]"),
  make_option("--factors",         type="character", default=NULL,
              help="Comma-separated factor/column names to test [default: all]"),
  make_option("--gene_col",        type="character", default=NULL,
              help="Gene-name column in --factor_programs [default: auto-detect]"),
  make_option("--out_prefix",      type="character", default=NULL,
              help="Output file prefix [default: same dir as --factor_programs, named topgenes_enrichment_directional]"),
  make_option("--padj_thresh",     type="double",    default=0.25,
              help="Adjusted p-value threshold for significance (one-sided Fisher's exact, BH-adjusted across all factor x comparison x direction tests) [default: 0.25]"),
  make_option("--min_size",        type="integer",   default=5,
              help="Min comparison gene-set size (after restricting to the background universe) to be testable [default: 5]"),
  make_option("--max_size",        type="integer",   default=500,
              help="Max comparison gene-set size (after restricting to the background universe) to be testable [default: 500]"),
  make_option("--filter_sets",     type="character", default=NULL,
              help="Comma-separated substrings; keep only comparisons whose (paired) name contains at least one [optional]"),
  make_option("--n_plot",          type="integer",   default=10,
              help="Max observed-vs-expected overlap plots, chosen by best padj among up_only/down_only hits [default: 10]"),
  make_option("--ignore_case",     action="store_true", default=FALSE,
              help="Match gene names case-insensitively (converts factor programs and both GMTs to uppercase) [default: FALSE]"),
  make_option("--pseudobulk_tpm",  type="character", default=NULL,
              help=paste("Optional path to pseudobulk_donor_tpm.csv (from run_curated_nmf.R /",
                         "run_liger_nmf.R / run_spectra.py's --donor_col output). When set, each",
                         "comparison's own name (the first column/set name in --gmt_up/--gmt_down --",
                         "e.g. a CRISPR knockdown/knockout comparison named for the perturbed gene)",
                         "is checked directly against --pseudobulk_tpm's gene list. If it matches a",
                         "gene there, that gene's average TPM across donors is added as",
                         "comparison_gene/comparison_gene_avg_tpm in _results.csv/_classification.csv;",
                         "if not, both are NA. [default: NULL, off]"))
)
opt <- parse_args(OptionParser(option_list=opt_list))

if (is.null(opt$factor_programs)) stop("--factor_programs is required")
if (is.null(opt$gmt_up))          stop("--gmt_up is required")
if (is.null(opt$gmt_down))        stop("--gmt_down is required")

out_prefix <- if (!is.null(opt$out_prefix)) {
  opt$out_prefix
} else {
  file.path(dirname(opt$factor_programs), "topgenes_enrichment_directional")
}
dir.create(dirname(out_prefix), showWarnings=FALSE, recursive=TRUE)

message("Factor programs : ", opt$factor_programs)
message("GMT (up)        : ", opt$gmt_up)
message("GMT (down)      : ", opt$gmt_down)
message("Top N genes     : ", opt$n_top_genes)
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

# Drop duplicate gene rows (keep first occurrence, mirroring the fgsea sibling script)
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

# ============================================================
# 2b. Per-comparison target gene + its average pseudobulk TPM (optional)
# ============================================================
# When --pseudobulk_tpm is given, each comparison's own name (the GMT set
# name -- e.g. a CRISPR knockdown/knockout comparison named for the
# perturbed gene) is checked directly against --pseudobulk_tpm's gene list.
# If the comparison name matches a gene there, that gene's own average
# expression (mean TPM across donors, from run_curated_nmf.R/
# run_liger_nmf.R/run_spectra.py's --donor_col output) is attached to every
# row for that comparison -- e.g. a comparison literally named "RFX3"
# reports RFX3's own average TPM, not the top genes or the up/down gene
# set. Comparisons whose name doesn't match a gene get NA.
comparison_gene <- setNames(rep(NA_character_, length(comparisons)), comparisons)
comparison_gene_avg_tpm <- setNames(rep(NA_real_, length(comparisons)), comparisons)

if (!is.null(opt$pseudobulk_tpm)) {
  if (!file.exists(opt$pseudobulk_tpm)) {
    stop("--pseudobulk_tpm file not found: ", opt$pseudobulk_tpm, call.=FALSE)
  }
  message("Loading pseudobulk donor TPM: ", opt$pseudobulk_tpm)
  tpm_df <- read_csv(opt$pseudobulk_tpm, show_col_types=FALSE)
  tpm_gene_col <- if ("gene" %in% names(tpm_df)) "gene" else names(tpm_df)[1]
  donor_cols   <- setdiff(names(tpm_df), tpm_gene_col)
  gene_avg_tpm <- rowMeans(as.matrix(tpm_df[, donor_cols, drop=FALSE]), na.rm=TRUE)
  names(gene_avg_tpm) <- tpm_df[[tpm_gene_col]]
  lookup_names <- if (opt$ignore_case) toupper(names(gene_avg_tpm)) else names(gene_avg_tpm)

  for (cmp in comparisons) {
    lookup_cmp <- if (opt$ignore_case) toupper(cmp) else cmp
    hit <- match(lookup_cmp, lookup_names)
    if (!is.na(hit)) {
      comparison_gene[[cmp]]         <- cmp
      comparison_gene_avg_tpm[[cmp]] <- unname(gene_avg_tpm[hit])
    }
  }
  n_matched <- sum(!is.na(comparison_gene))
  message(sprintf("  %d / %d comparison name(s) matched a gene in %s (mean TPM across %d donor column(s)).",
                  n_matched, length(comparisons), basename(opt$pseudobulk_tpm), length(donor_cols)))
}

comparison_gene_df <- data.frame(
  comparison = comparisons,
  comparison_gene = unname(comparison_gene[comparisons]),
  comparison_gene_avg_tpm = unname(comparison_gene_avg_tpm[comparisons]),
  stringsAsFactors = FALSE
)

# ---- Overlap diagnostic (against the full factor-program gene universe) ----
all_sets_combined <- c(up_sets, down_sets)
fp_sample  <- head(fp$gene, 8)
gmt_sample <- head(all_sets_combined[[1]], 8)
message("Sample factor-program genes: ", paste(fp_sample, collapse=", "))
message("Sample GMT genes           : ", paste(gmt_sample, collapse=", "))

n_in_exact <- sapply(all_sets_combined, function(gs) sum(gs %in% fp$gene))
pct_exact  <- 100 * mean(n_in_exact / lengths(all_sets_combined))
fp_gene_upper <- toupper(fp$gene)
n_in_ci    <- sapply(lapply(all_sets_combined, toupper), function(gs) sum(gs %in% fp_gene_upper))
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
# 3. Background universe: intersection of factor-program genes and
#    every gene appearing anywhere in the (paired, filtered) GMTs
# ============================================================
gmt_genes <- unique(unlist(c(up_sets, down_sets), use.names=FALSE))
universe  <- intersect(unique(fp$gene), gmt_genes)
message(sprintf("Background universe: %d genes (intersection of %d factor-program genes and %d GMT genes)",
                length(universe), length(unique(fp$gene)), length(gmt_genes)))
if (length(universe) < 100)
  message("  Warning: small universe (<100 genes) -- Fisher's exact test results may be unstable.")

# ============================================================
# 4. Per-factor top-N gene list
# ============================================================
top_genes_for_factor <- function(factor_name) {
  loadings <- fp[[factor_name]]
  ok <- !is.na(loadings)
  genes_ok <- fp$gene[ok]
  loadings_ok <- loadings[ok]
  ord <- order(loadings_ok, decreasing=TRUE)
  head(genes_ok[ord], opt$n_top_genes)
}

# ============================================================
# 5. Fisher's exact test (one-sided, over-representation) per
#    factor x comparison x direction
# ============================================================
run_fisher_one <- function(top_genes_u, geneset, universe) {
  geneset_u <- intersect(geneset, universe)
  n_geneset <- length(geneset_u)
  if (n_geneset < opt$min_size || n_geneset > opt$max_size) {
    return(list(n_geneset_in_universe=n_geneset, n_top_genes_tested=length(top_genes_u),
               n_overlap=NA_integer_, expected_overlap=NA_real_,
               odds_ratio=NA_real_, pval=NA_real_))
  }
  overlap <- length(intersect(top_genes_u, geneset_u))
  n_both       <- overlap                                   # in top genes AND in gene set
  n_top_only   <- length(top_genes_u) - overlap              # in top genes only
  n_set_only   <- n_geneset - overlap                        # in gene set only
  n_neither    <- length(universe) - n_both - n_top_only - n_set_only
  ft <- fisher.test(matrix(c(n_both, n_top_only, n_set_only, n_neither), nrow=2), alternative="greater")
  expected <- length(top_genes_u) * n_geneset / length(universe)
  list(n_geneset_in_universe=n_geneset, n_top_genes_tested=length(top_genes_u),
      n_overlap=overlap, expected_overlap=expected,
      odds_ratio=unname(ft$estimate), pval=ft$p.value)
}

results_list <- list()
for (fct in factor_cols) {
  top_genes    <- top_genes_for_factor(fct)
  top_genes_u  <- intersect(top_genes, universe)
  message(sprintf("  [%s] %d top gene(s) -> %d within background universe", fct, length(top_genes), length(top_genes_u)))

  for (cmp in comparisons) {
    for (direction_label in c("up","down")) {
      geneset <- if (direction_label == "up") up_sets[[cmp]] else down_sets[[cmp]]
      r <- run_fisher_one(top_genes_u, geneset, universe)
      results_list[[length(results_list)+1]] <- data.frame(
        factor=fct, comparison=cmp, direction=direction_label,
        n_top_genes_tested=r$n_top_genes_tested,
        n_geneset_in_universe=r$n_geneset_in_universe,
        n_overlap=r$n_overlap, expected_overlap=r$expected_overlap,
        odds_ratio=r$odds_ratio, pval=r$pval,
        stringsAsFactors=FALSE
      )
    }
  }
}

res <- bind_rows(results_list)
res$padj <- NA_real_
testable_mask <- !is.na(res$pval)
res$padj[testable_mask] <- p.adjust(res$pval[testable_mask], method="BH")
res <- res %>%
  left_join(comparison_gene_df, by="comparison") %>%
  arrange(factor, comparison, direction) %>%
  relocate(factor, comparison, direction)

# ============================================================
# 6. Pair up/down results per (factor, comparison) and classify
# ============================================================
# Per-direction state:
#   enriched    padj <= thresh (top-N genes overlap this gene set more
#               than expected by chance)
#   null        padj  > thresh (no significant over-representation)
#   untestable  gene set size (within universe) failed --min_size/--max_size
direction_state <- function(padj) {
  if (is.na(padj)) return("untestable")
  if (padj <= opt$padj_thresh) "enriched" else "null"
}

classify_pair <- function(up_state, down_state) {
  if (up_state == "untestable" || down_state == "untestable") return("untestable")
  if (up_state == "enriched" && down_state == "enriched") return("both_enriched")
  if (up_state == "enriched" && down_state == "null")     return("up_only")
  if (up_state == "null"     && down_state == "enriched") return("down_only")
  "neither"
}

all_pairs <- expand.grid(factor = factor_cols, comparison = comparisons, stringsAsFactors = FALSE)

class_rows <- lapply(seq_len(nrow(all_pairs)), function(i) {
  fct <- all_pairs$factor[i]
  cmp <- all_pairs$comparison[i]

  up_row   <- res %>% filter(factor == fct, comparison == cmp, direction == "up")
  down_row <- res %>% filter(factor == fct, comparison == cmp, direction == "down")

  up_state   <- direction_state(up_row$padj[1])
  down_state <- direction_state(down_row$padj[1])
  category   <- classify_pair(up_state, down_state)

  data.frame(
    factor = fct, comparison = cmp,
    up_n_overlap = up_row$n_overlap[1], up_expected = up_row$expected_overlap[1],
    up_odds_ratio = up_row$odds_ratio[1], up_pval = up_row$pval[1], up_padj = up_row$padj[1],
    up_state = up_state,
    down_n_overlap = down_row$n_overlap[1], down_expected = down_row$expected_overlap[1],
    down_odds_ratio = down_row$odds_ratio[1], down_pval = down_row$pval[1], down_padj = down_row$padj[1],
    down_state = down_state,
    category = category,
    stringsAsFactors = FALSE
  )
})
classification <- bind_rows(class_rows) %>%
  left_join(comparison_gene_df, by="comparison") %>%
  arrange(factor, comparison)

# ============================================================
# 7. Write output tables
# ============================================================
results_path <- paste0(out_prefix, "_results.csv")
write_csv(res, results_path)
message("\nFull results written: ", results_path)

class_path <- paste0(out_prefix, "_classification.csv")
write_csv(classification, class_path)
message("Classification written: ", class_path)

sig <- classification %>% filter(category %in% c("up_only", "down_only", "both_enriched"))
sig_path <- paste0(out_prefix, "_significant.csv")
write_csv(sig, sig_path)
message(sprintf("Non-null/testable classifications: %d / %d  →  %s", nrow(sig), nrow(classification), sig_path))

cat_counts <- table(factor(classification$category,
                           levels = c("up_only","down_only","both_enriched","neither","untestable")))
message("\nCategory counts (factor x comparison pairs):")
for (nm in names(cat_counts)) message(sprintf("  %-14s: %d", nm, cat_counts[[nm]]))

# ============================================================
# 8. Plots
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
  untestable    = "grey95"
)

# ---- 8a: Overview heatmap -- category across factors x comparisons ----
tryCatch({
  hm_df <- classification %>%
    mutate(comparison_label = clean_name(comparison, 55))

  p_heat <- ggplot(hm_df, aes(x = factor, y = comparison_label, fill = category)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = category_colors, name = "Category", drop = FALSE) +
    labs(
      x = NULL, y = NULL,
      title = "Directional top-gene enrichment: factors × comparisons",
      subtitle = sprintf("Top %d genes/factor  |  one-sided Fisher's exact, padj thresh = %.2f  |  UP GMT: %s  |  DOWN GMT: %s",
                         opt$n_top_genes, opt$padj_thresh, basename(opt$gmt_up), basename(opt$gmt_down))
    ) +
    theme_gsea +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  print(p_heat)
}, error=function(e) message("Overview heatmap skipped: ", e$message))

# ---- 8b: Per-factor paired UP/DOWN -log10(padj) barplots ----
sig_line <- -log10(opt$padj_thresh)
for (fct in factor_cols) {
  fct_res <- res %>% filter(factor == fct, !is.na(padj))
  if (nrow(fct_res) == 0) next

  fct_class <- classification %>% filter(factor == fct) %>%
    mutate(best_padj = pmin(up_padj, down_padj, na.rm = TRUE)) %>%
    arrange(category == "neither", category == "untestable", best_padj)
  top_n_bar <- min(20, nrow(fct_class))
  keep_cmps <- head(fct_class$comparison, top_n_bar)

  plot_df <- fct_res %>%
    filter(comparison %in% keep_cmps) %>%
    mutate(
      neglog10_padj = -log10(pmax(padj, 1e-300)),
      is_sig    = padj <= opt$padj_thresh,
      label_nm  = clean_name(comparison),
      direction = factor(direction, levels = c("up","down"), labels = c("UP genes","DOWN genes"))
    )
  plot_df$label_nm <- factor(plot_df$label_nm, levels = rev(unique(clean_name(keep_cmps))))

  p_bar <- ggplot(plot_df, aes(x=label_nm, y=neglog10_padj, fill=direction, alpha=is_sig)) +
    geom_col(position = position_dodge(width=0.8), width=0.7) +
    geom_hline(yintercept=sig_line, linewidth=0.4, colour="black", linetype="dashed") +
    scale_fill_manual(values=c("UP genes"="#4E79A7","DOWN genes"="#E15759"), name=NULL) +
    scale_alpha_manual(values=c("TRUE"=1.0,"FALSE"=0.3),
                       labels=c("TRUE"=paste0("padj ≤ ",opt$padj_thresh), "FALSE"="not significant"),
                       name=NULL) +
    coord_flip() +
    labs(
      x=NULL, y="-log10(padj)",
      title=sprintf("Factor '%s': top-%d-gene overlap, UP vs. DOWN by comparison", fct, opt$n_top_genes),
      subtitle=sprintf("One-sided Fisher's exact  |  dashed line = padj %.2f significance threshold  |  top %d of %d comparisons shown",
                       opt$padj_thresh, top_n_bar, nrow(fct_class))
    ) +
    theme_gsea + theme(legend.position="bottom")

  print(p_bar)
}

# ---- 8c: Observed-vs-expected overlap barplots for top hits ----
top_hits <- classification %>%
  filter(category %in% c("up_only","down_only")) %>%
  mutate(best_padj = pmin(up_padj, down_padj, na.rm = TRUE)) %>%
  arrange(best_padj) %>%
  head(opt$n_plot)

for (i in seq_len(nrow(top_hits))) {
  tryCatch({
    row <- top_hits[i, ]
    fct <- row$factor[1]
    cmp <- row$comparison[1]

    bar_df <- tibble::tibble(
      direction = rep(c("UP genes","DOWN genes"), each=2),
      type      = rep(c("Observed overlap","Expected by chance"), times=2),
      count     = c(row$up_n_overlap[1], row$up_expected[1],
                    row$down_n_overlap[1], row$down_expected[1])
    )
    bar_df$direction <- factor(bar_df$direction, levels=c("UP genes","DOWN genes"))
    bar_df$type      <- factor(bar_df$type, levels=c("Observed overlap","Expected by chance"))

    p_ov <- ggplot(bar_df, aes(x=direction, y=count, fill=type)) +
      geom_col(position=position_dodge(width=0.7), width=0.6) +
      geom_text(aes(label=sprintf("%.1f", count)), position=position_dodge(width=0.7), vjust=-0.3, size=3.2) +
      scale_fill_manual(values=c("Observed overlap"="#4E79A7","Expected by chance"="grey60"), name=NULL) +
      labs(
        x=NULL, y="Gene count",
        title=sprintf("%s — %s", fct, clean_name(cmp, 60)),
        subtitle=sprintf("Category: %s  |  UP: OR=%.2f padj=%s  |  DOWN: OR=%.2f padj=%s  |  top %d genes/factor",
                         row$category[1],
                         row$up_odds_ratio[1],   ifelse(is.na(row$up_padj[1]),   "NA", sprintf("%.4f", row$up_padj[1])),
                         row$down_odds_ratio[1], ifelse(is.na(row$down_padj[1]), "NA", sprintf("%.4f", row$down_padj[1])),
                         opt$n_top_genes)
      ) +
      theme_gsea + theme(legend.position="bottom")

    print(p_ov)
  }, error=function(e) message("Skipping overlap plot for '", top_hits$factor[i], " / ", top_hits$comparison[i], "': ", e$message))
}

dev.off()
message("Plots written: ", pdf_path)

# ============================================================
# 9. Console summary
# ============================================================
cat("\n── Top-gene overlap enrichment (directional, UP/DOWN GMTs) summary ─────────────\n")
cat(sprintf("  Factors tested   : %d (%s)\n", length(factor_cols), paste(factor_cols, collapse=", ")))
cat(sprintf("  GMT (up)         : %s\n", basename(opt$gmt_up)))
cat(sprintf("  GMT (down)       : %s\n", basename(opt$gmt_down)))
cat(sprintf("  Comparisons      : %d paired (size %d–%d within a %d-gene universe)\n",
            length(comparisons), opt$min_size, opt$max_size, length(universe)))
cat(sprintf("  Top genes/factor : %d\n", opt$n_top_genes))
cat(sprintf("  padj threshold   : %.2f\n\n", opt$padj_thresh))

for (nm in names(cat_counts)) cat(sprintf("  %-14s: %d\n", nm, cat_counts[[nm]]))

interesting <- classification %>% filter(category %in% c("up_only","down_only")) %>%
  mutate(best_padj = pmin(up_padj, down_padj, na.rm = TRUE)) %>%
  arrange(best_padj)
if (nrow(interesting) > 0) {
  cat(sprintf("\nTop directional matches (up_only / down_only, padj ≤ %.2f):\n", opt$padj_thresh))
  print_df <- as.data.frame(interesting)[, c("factor","comparison","category","up_odds_ratio","up_padj","down_odds_ratio","down_padj")]
  print(print_df[seq_len(min(25, nrow(print_df))), ], digits=3, row.names=FALSE)
  if (nrow(print_df) > 25) cat(sprintf("  ... and %d more (see %s)\n", nrow(print_df)-25, class_path))
}
cat("──────────────────────────────────────────────────────────\n")
