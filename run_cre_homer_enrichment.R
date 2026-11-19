#!/usr/bin/env Rscript
# ============================================================
# run_cre_homer_enrichment.R
# For each factor, takes its top N genes (by gene loading), looks up
# the candidate cis-regulatory elements (cREs) predicted to regulate
# those genes from a cRE-gene link file (e.g. ABC-model-style
# enhancer-gene predictions), and runs HOMER (findMotifsGenome.pl)
# sequence motif enrichment on that factor's cRE set.
#
# Works with output from ANY of the three pipelines in this repo
# (run_curated_nmf.R, run_spectra.py, run_liger_nmf.R) -- they share
# the same factor_gene_programs.csv / top_genes_per_factor.csv schema.
#
# ---- cRE-link file format ----
# Tab-delimited, with a header row. Expected columns (names
# configurable via --cre_*_col options; defaults shown):
#   chr  start  end  name  class  TargetGene  TargetGeneEnsemblID
#   TargetGeneTSS  CellType  Score  DistanceToTSS
#   TargetGeneElementStart  TargetGeneElementEnd
# Only chr/start/end (--cre_chrom_col/--cre_start_col/--cre_end_col),
# TargetGene (--cre_gene_col), and CellType (--cre_celltype_col) are
# actually used; name (--cre_name_col) is used as the HOMER peak ID
# if present. Extra columns are ignored.
#
# ---- Top-N genes ----
# Read from factor_gene_programs.csv in --outdir (genes x factors,
# first column "gene") and ranked fresh by descending loading for
# each factor -- NOT sliced from the pipeline's own
# top_genes_per_factor.csv, since that file only contains however many
# genes the ORIGINAL pipeline run was configured to write (default 50),
# which may be fewer than the --n_top_genes you want here (e.g. 100 or
# 200). Deriving directly from factor_gene_programs.csv (the full
# genes x factors matrix) means --n_top_genes here is never limited by
# what the original run happened to use.
#
# ---- CellType matching ----
# For each factor, its "own identity" is:
#   - the factor's own name, for NMF/Spectra (1:1 factor-to-curated-
#     state naming), or
#   - its best-matching curated state (rank_for_factor == 1 in
#     factor_signature_correlations.csv), for LIGER (generic factor
#     names) -- same convention already used for blacklist identity/
#     lineage exclusion in nmf_utils.R.
# cRE-gene links are restricted to rows whose --cre_celltype_col value
# token-matches the factor's own identity (case-insensitive substring
# match, e.g. "Alpha" matches a CellType value of "Alpha" or
# "pancreas_alpha_cell"), using the shared celltype_tokens()/
# name_matches_celltype() helpers from nmf_utils.R. If nothing matches
# for a factor, ALL CellTypes are used instead (with a warning) rather
# than silently producing an empty cRE set. If the pipeline output's
# cell-type naming doesn't overlap at all with --cre_links' CellType
# vocabulary, pass --celltype_match to supply the exact string to match
# against for every factor in this run (overriding auto-detection).
#
# ---- Background ----
# By default (--bg_mode celltype_cres), HOMER's -bg is set to every unique
# cRE in --cre_links whose CellType matches the factor's own identity
# (same matching as above, but over ALL of that cell type's links, not
# just ones tied to this factor's top genes), minus this factor's own
# target cREs. This measures motif enrichment against the cell type's own
# candidate regulatory landscape rather than a random genome background.
# Falls back to HOMER's own automatic genome-matched background
# (--bg_mode homer_auto, i.e. no -bg passed) if fewer than --min_cres
# cell-type cREs remain after exclusion, or if CellType can't be
# matched/isn't present. An explicit "-bg" in --homer_extra_args always
# wins over either mode.
#
# ---- HOMER ----
# Requires HOMER installed with findMotifsGenome.pl on PATH (or passed
# via --homer_path), and the requested --genome's data package already
# installed (`perl configureHomer.pl -install <genome>`). Runs HOMER's
# normal default behavior (both de novo motif discovery AND known-motif
# enrichment) unless --skip_denovo is set. The de novo results
# (homerResults.html) are left in each factor's own output folder for
# manual review; only the known-motif table (knownResults.txt) is
# parsed into the cross-factor summary, since de novo motifs aren't
# labeled consistently enough to compare directly across factors.
#
# Usage:
#   Rscript run_cre_homer_enrichment.R \
#     --outdir     /path/to/pipeline_output/ \
#     --cre_links  /path/to/cre_gene_links.tsv \
#     --genome     hg38 \
#     [--n_top_genes 100] \
#     [--min_score 0] \
#     [--max_distance Inf] \
#     [--out_prefix /path/to/pipeline_output/cre_homer] \
#     [--homer_size given] \
#     [--threads 4] \
#     [--min_cres 10] \
#     [--n_top_motifs 10] \
#     [--skip_denovo]
#
# Outputs (under --out_prefix, default <outdir>/cre_homer):
#   <factor>/top<N>_cres.bed             HOMER-format peak file used as input
#   <factor>/celltype_background_cres.bed  Background peak file passed via
#                                         -bg (only written when --bg_mode
#                                         celltype_cres is used and enough
#                                         cell-type cREs are available)
#   <factor>/top<N>_homer/                Full HOMER output (knownResults.txt,
#                                         homerResults.html, etc.)
#   cre_motif_summary.csv                Cross-factor top known-motif table
#   run_summary.txt                      Parameters and per-factor cRE counts
#
# Required packages: optparse, dplyr, readr
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(readr)
})

# ---- CLI ---------------------------------------------------
opt_list <- list(
  make_option("--outdir", type = "character",
              help = "Pipeline output directory containing factor_gene_programs.csv (and, for LIGER, factor_signature_correlations.csv) [required]"),
  make_option("--cre_links", type = "character",
              help = "Path to the cRE-gene link file (tab-delimited, with header) [required]"),
  make_option("--genome", type = "character",
              help = "HOMER genome build, e.g. hg38, hg19, mm10 (must already be installed via configureHomer.pl) [required]"),
  make_option("--n_top_genes", type = "integer", default = 100,
              help = "Number of top genes per factor (by gene loading) to look up cREs for [default: 100]"),
  make_option("--min_score", type = "double", default = 0,
              help = "Minimum cRE-gene link Score to retain [default: 0, i.e. no filter]"),
  make_option("--max_distance", type = "double", default = Inf,
              help = "Maximum |DistanceToTSS| (bp) to retain [default: Inf, i.e. no filter]"),
  make_option("--out_prefix", type = "character", default = NULL,
              help = "Output directory [default: <outdir>/cre_homer]"),
  make_option("--cre_chrom_col", type = "character", default = "chr",
              help = "Chromosome column name in --cre_links [default: chr]"),
  make_option("--cre_start_col", type = "character", default = "start",
              help = "Start column name in --cre_links [default: start]"),
  make_option("--cre_end_col", type = "character", default = "end",
              help = "End column name in --cre_links [default: end]"),
  make_option("--cre_name_col", type = "character", default = "name",
              help = "cRE ID column name in --cre_links, used as the HOMER peak ID if present [default: name]"),
  make_option("--cre_gene_col", type = "character", default = "TargetGene",
              help = "Target gene column name in --cre_links [default: TargetGene]"),
  make_option("--cre_celltype_col", type = "character", default = "CellType",
              help = "Cell type column name in --cre_links [default: CellType]"),
  make_option("--cre_score_col", type = "character", default = "Score",
              help = "Link-confidence score column name in --cre_links, used by --min_score [default: Score]"),
  make_option("--cre_distance_col", type = "character", default = "DistanceToTSS",
              help = "Distance-to-TSS column name in --cre_links, used by --max_distance [default: DistanceToTSS]"),
  make_option("--homer_path", type = "character", default = NULL,
              help = "Full path to findMotifsGenome.pl [default: found on PATH]"),
  make_option("--homer_size", type = "character", default = "given",
              help = "HOMER -size argument [default: given, i.e. use each cRE's own coordinates rather than a fixed window]"),
  make_option("--homer_extra_args", type = "character", default = "",
              help = "Extra arguments passed through to findMotifsGenome.pl verbatim [default: none]"),
  make_option("--bg_mode", type = "character", default = "celltype_cres",
              help = paste("HOMER background for motif enrichment. 'celltype_cres' (default): use",
                           "every unique cRE in --cre_links whose CellType matches this factor's",
                           "identity (not just ones linked to its top genes), minus this factor's",
                           "own target cREs, as the -bg peak set -- so enrichment is measured",
                           "against the cell type's own regulatory landscape rather than a random",
                           "genome background. Falls back to 'homer_auto' if fewer than --min_cres",
                           "cell-type cREs remain, or if --cre_celltype_col isn't present/matched.",
                           "'homer_auto': let HOMER pick its own random genome-matched background",
                           "(no -bg passed) -- the old default. Either way, an explicit '-bg' in",
                           "--homer_extra_args always takes precedence [default: celltype_cres]")),
  make_option("--skip_denovo", action = "store_true", default = FALSE,
              help = "Pass -nomotif to HOMER to skip de novo motif discovery (known-motif enrichment only, faster) [default: off]"),
  make_option("--threads", "-p", type = "integer", default = 4,
              help = "Threads for HOMER's -p [default: 4]"),
  make_option("--min_cres", type = "integer", default = 10,
              help = "Minimum unique cREs required to run HOMER for a factor; factors with fewer are skipped with a warning [default: 10]"),
  make_option("--n_top_motifs", type = "integer", default = 10,
              help = "Top N known motifs per factor (by p-value) included in cre_motif_summary.csv [default: 10]"),
  make_option("--factors", type = "character", default = NULL,
              help = "Comma-separated factor/column names to run [default: all factors in factor_gene_programs.csv]"),
  make_option("--celltype_match", type = "character", default = NULL,
              help = paste("Exact string to match against --cre_celltype_col for EVERY factor in",
                           "this run, overriding the auto-detected identity (factor's own name for",
                           "NMF/Spectra, or best-matching curated state for LIGER). Use this when",
                           "cell-type labels differ between the pipeline output and --cre_links",
                           "(e.g. own identity 'Beta' but --cre_links CellType values are",
                           "'pancreatic_beta' or use a totally different vocabulary/ontology)",
                           "[default: auto-detect per factor]"))
)
opt <- parse_args(OptionParser(option_list = opt_list))

if (is.null(opt$outdir))    stop("--outdir is required")
if (is.null(opt$cre_links)) stop("--cre_links is required")
if (is.null(opt$genome))    stop("--genome is required")
if (!dir.exists(opt$outdir)) stop("--outdir not found: ", opt$outdir)
if (!file.exists(opt$cre_links)) stop("--cre_links file not found: ", opt$cre_links)
if (!opt$bg_mode %in% c("celltype_cres", "homer_auto")) {
  stop("--bg_mode must be one of: celltype_cres, homer_auto (got: ", opt$bg_mode, ")")
}

out_prefix <- if (!is.null(opt$out_prefix)) opt$out_prefix else file.path(opt$outdir, "cre_homer")
dir.create(out_prefix, recursive = TRUE, showWarnings = FALSE)

# ---- Locate HOMER --------------------------------------------
homer_bin <- if (!is.null(opt$homer_path)) opt$homer_path else Sys.which("findMotifsGenome.pl")
if (is.null(homer_bin) || !nchar(homer_bin) || homer_bin == "") {
  stop("findMotifsGenome.pl not found on PATH. Install HOMER (http://homer.ucsd.edu/homer/) ",
       "and make sure findMotifsGenome.pl is on PATH, or pass --homer_path explicitly. ",
       "Also make sure the requested genome is installed: perl configureHomer.pl -install ", opt$genome,
       call. = FALSE)
}
message("Using HOMER: ", homer_bin)

# ---- Source shared helpers (celltype_tokens / name_matches_celltype) ----
.args      <- commandArgs(trailingOnly = FALSE)
.file_flag <- grep("^--file=", .args, value = TRUE)
script_dir <- if (length(.file_flag) > 0) {
  normalizePath(dirname(sub("^--file=", "", .file_flag[1])))
} else getwd()
nmf_utils_path <- file.path(script_dir, "nmf_utils.R")
if (!file.exists(nmf_utils_path)) {
  stop("nmf_utils.R not found at ", nmf_utils_path, " -- this script requires it for shared ",
       "cell-type token-matching helpers (celltype_tokens/name_matches_celltype). Keep it in ",
       "the same directory as run_cre_homer_enrichment.R.", call. = FALSE)
}
source(nmf_utils_path)

# ============================================================
# Load top genes per factor (fresh from factor_gene_programs.csv,
# NOT top_genes_per_factor.csv -- see header note on why)
# ============================================================
programs_path <- file.path(opt$outdir, "factor_gene_programs.csv")
if (!file.exists(programs_path)) stop("factor_gene_programs.csv not found in --outdir: ", programs_path)
gene_programs <- read_csv(programs_path, show_col_types = FALSE)

gene_col <- if ("gene" %in% colnames(gene_programs)) "gene" else colnames(gene_programs)[1]
factor_cols <- setdiff(colnames(gene_programs), gene_col)
if (!is.null(opt$factors)) {
  requested <- trimws(strsplit(opt$factors, ",")[[1]])
  missing_f <- setdiff(requested, factor_cols)
  if (length(missing_f) > 0) stop("--factors not found in factor_gene_programs.csv: ", paste(missing_f, collapse = ", "))
  factor_cols <- requested
}

top_genes_by_factor <- lapply(factor_cols, function(fct) {
  ord <- order(gene_programs[[fct]], decreasing = TRUE)
  top_n <- head(ord, opt$n_top_genes)
  gene_programs[[gene_col]][top_n]
})
names(top_genes_by_factor) <- factor_cols
message(sprintf("Loaded top %d genes for %d factor(s) from %s", opt$n_top_genes, length(factor_cols), programs_path))

# ============================================================
# Determine each factor's "own identity" for CellType matching
# (mirrors nmf_utils.R's build_blacklist_exclude_map() convention)
# ============================================================
sig_corr_path <- file.path(opt$outdir, "factor_signature_correlations.csv")
if (file.exists(sig_corr_path)) {
  message("factor_signature_correlations.csv found -- using LIGER-style best-matching curated state as each factor's own identity.")
  sig_corr <- read_csv(sig_corr_path, show_col_types = FALSE)
  best <- sig_corr %>% filter(rank_for_factor == 1)
  own_identity <- setNames(best$state, best$factor)
  own_identity <- own_identity[factor_cols]
  names(own_identity) <- factor_cols
} else {
  own_identity <- setNames(factor_cols, factor_cols)
}

if (!is.null(opt$celltype_match) && nchar(opt$celltype_match) > 0) {
  message("--celltype_match set ('", opt$celltype_match, "') -- using this string for CellType ",
          "matching on every factor in this run, instead of each factor's auto-detected identity.")
  own_identity <- setNames(rep(opt$celltype_match, length(factor_cols)), factor_cols)
}

# ============================================================
# Load and filter the cRE-gene link file
# ============================================================
read_cre_links <- function(path) {
  first_line <- readLines(path, n = 1)
  sep <- if (grepl("\t", first_line)) "\t" else ""
  df <- if (sep == "\t") {
    read.delim(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.table(path, header = TRUE, sep = "", stringsAsFactors = FALSE, check.names = FALSE)
  }
  df
}
cre_links <- read_cre_links(opt$cre_links)

required_cols <- c(opt$cre_chrom_col, opt$cre_start_col, opt$cre_end_col, opt$cre_gene_col)
missing_cols <- setdiff(required_cols, colnames(cre_links))
if (length(missing_cols) > 0) {
  stop("--cre_links is missing required column(s): ", paste(missing_cols, collapse = ", "),
       ". Found columns: ", paste(colnames(cre_links), collapse = ", "), call. = FALSE)
}
has_celltype <- opt$cre_celltype_col %in% colnames(cre_links)
has_name     <- opt$cre_name_col %in% colnames(cre_links)
has_score    <- opt$cre_score_col %in% colnames(cre_links)
has_distance <- opt$cre_distance_col %in% colnames(cre_links)

if (has_score && opt$min_score > 0) {
  before <- nrow(cre_links)
  cre_links <- cre_links[suppressWarnings(as.numeric(cre_links[[opt$cre_score_col]])) >= opt$min_score, ]
  message(sprintf("--min_score %.3g: kept %d / %d cRE-gene link rows", opt$min_score, nrow(cre_links), before))
}
if (has_distance && is.finite(opt$max_distance)) {
  before <- nrow(cre_links)
  cre_links <- cre_links[abs(suppressWarnings(as.numeric(cre_links[[opt$cre_distance_col]]))) <= opt$max_distance, ]
  message(sprintf("--max_distance %.3g: kept %d / %d cRE-gene link rows", opt$max_distance, nrow(cre_links), before))
}
message(sprintf("Loaded %d cRE-gene link rows from %s", nrow(cre_links), opt$cre_links))
if (!has_celltype) {
  message("NOTE: --cre_celltype_col ('", opt$cre_celltype_col, "') not found in --cre_links -- ",
          "cell-type matching will be skipped for every factor (all rows used).")
}

# ============================================================
# Per-factor: filter cRE-gene links -> unique cREs -> HOMER peak file -> run HOMER
# ============================================================
summary_rows <- list()
run_log_rows <- list()

for (fct in factor_cols) {
  message("\n=== Factor: ", fct, " ===")
  top_genes <- top_genes_by_factor[[fct]]
  ident <- own_identity[[fct]]

  rows <- cre_links[cre_links[[opt$cre_gene_col]] %in% top_genes, , drop = FALSE]
  message(sprintf("  %d cRE-gene link row(s) match this factor's top %d genes (any cell type)",
                  nrow(rows), opt$n_top_genes))

  used_all_celltypes <- TRUE
  if (has_celltype && !is.null(ident) && !is.na(ident) && nchar(ident) > 0 && nrow(rows) > 0) {
    ct_match <- sapply(rows[[opt$cre_celltype_col]], name_matches_celltype, celltype_label = ident)
    if (any(ct_match)) {
      message(sprintf("  Restricting to CellType matching factor identity ('%s'): %d / %d rows kept",
                      ident, sum(ct_match), nrow(rows)))
      rows <- rows[ct_match, , drop = FALSE]
      used_all_celltypes <- FALSE
    } else {
      message(sprintf("  WARNING: no cRE-gene link rows had a CellType matching factor identity ('%s') -- ",
                      ident), "using all cell types for this factor instead.")
    }
  }

  # Deduplicate to unique cREs (by name if available, else by chr/start/end)
  if (has_name) {
    dedup_key <- rows[[opt$cre_name_col]]
  } else {
    dedup_key <- paste(rows[[opt$cre_chrom_col]], rows[[opt$cre_start_col]], rows[[opt$cre_end_col]], sep = "_")
  }
  rows <- rows[!duplicated(dedup_key), , drop = FALSE]
  n_cres <- nrow(rows)
  message(sprintf("  %d unique cRE(s) after deduplication", n_cres))

  factor_dir <- file.path(out_prefix, fct)
  dir.create(factor_dir, recursive = TRUE, showWarnings = FALSE)
  bed_path <- file.path(factor_dir, sprintf("top%d_cres.bed", opt$n_top_genes))
  homer_out_dir <- file.path(factor_dir, sprintf("top%d_homer", opt$n_top_genes))

  run_log_rows[[fct]] <- data.frame(
    factor = fct, own_identity = ifelse(is.null(ident), NA_character_, ident),
    n_top_genes = opt$n_top_genes, n_link_rows_matched = nrow(rows), n_unique_cres = n_cres,
    used_all_celltypes = used_all_celltypes, n_bg_cres = NA_integer_,
    bg_status = "not attempted", homer_run = FALSE, homer_status = "not attempted",
    stringsAsFactors = FALSE
  )

  if (n_cres < opt$min_cres) {
    message(sprintf("  Fewer than --min_cres (%d) unique cREs -- skipping HOMER for this factor.", opt$min_cres))
    run_log_rows[[fct]]$homer_status <- sprintf("skipped (only %d cREs, need >= %d)", n_cres, opt$min_cres)
    next
  }

  peak_ids <- if (has_name) rows[[opt$cre_name_col]] else sprintf("%s_cre%d", fct, seq_len(n_cres))
  peak_df <- data.frame(
    id = peak_ids,
    chrom = rows[[opt$cre_chrom_col]],
    start = rows[[opt$cre_start_col]],
    end = rows[[opt$cre_end_col]],
    strand = "+",
    stringsAsFactors = FALSE
  )
  write.table(peak_df, bed_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  message("  HOMER peak file written: ", bed_path)

  # ---- Background: default to all this cell type's cREs (minus this ----
  # ---- factor's own targets), unless disabled or overridden ------------
  bg_path <- NA_character_
  extra_arg_tokens <- if (nchar(opt$homer_extra_args) > 0) strsplit(opt$homer_extra_args, "\\s+")[[1]] else character(0)
  user_supplied_bg <- "-bg" %in% extra_arg_tokens

  if (user_supplied_bg) {
    message("  --homer_extra_args already specifies -bg -- using that instead of the default cell-type background.")
    run_log_rows[[fct]]$bg_status <- "skipped (user -bg in --homer_extra_args)"
  } else if (opt$bg_mode == "homer_auto") {
    run_log_rows[[fct]]$bg_status <- "homer_auto (no -bg passed)"
  } else {
    bg_rows <- cre_links
    if (has_celltype && !is.null(ident) && !is.na(ident) && nchar(ident) > 0) {
      ct_match_bg <- sapply(cre_links[[opt$cre_celltype_col]], name_matches_celltype, celltype_label = ident)
      if (any(ct_match_bg)) {
        bg_rows <- cre_links[ct_match_bg, , drop = FALSE]
      } else {
        message(sprintf("  WARNING: no cRE-gene link rows had a CellType matching factor identity ('%s') -- ",
                        ident), "background will draw from all cell types instead.")
      }
    }

    # Dedup to unique cREs, then drop any already used as this factor's targets
    bg_dedup_key <- if (has_name) bg_rows[[opt$cre_name_col]] else
      paste(bg_rows[[opt$cre_chrom_col]], bg_rows[[opt$cre_start_col]], bg_rows[[opt$cre_end_col]], sep = "_")
    bg_rows <- bg_rows[!duplicated(bg_dedup_key), , drop = FALSE]
    bg_dedup_key <- bg_dedup_key[!duplicated(bg_dedup_key)]
    target_dedup_key <- if (has_name) rows[[opt$cre_name_col]] else
      paste(rows[[opt$cre_chrom_col]], rows[[opt$cre_start_col]], rows[[opt$cre_end_col]], sep = "_")
    bg_rows <- bg_rows[!(bg_dedup_key %in% target_dedup_key), , drop = FALSE]
    n_bg_cres <- nrow(bg_rows)
    run_log_rows[[fct]]$n_bg_cres <- n_bg_cres

    if (n_bg_cres < opt$min_cres) {
      message(sprintf("  Only %d cell-type background cRE(s) available (< --min_cres %d) -- falling back to HOMER's automatic background.",
                      n_bg_cres, opt$min_cres))
      run_log_rows[[fct]]$bg_status <- sprintf("fallback to homer_auto (only %d celltype cREs)", n_bg_cres)
    } else {
      bg_ids <- if (has_name) bg_rows[[opt$cre_name_col]] else sprintf("%s_bgcre%d", fct, seq_len(n_bg_cres))
      bg_df <- data.frame(
        id = bg_ids, chrom = bg_rows[[opt$cre_chrom_col]], start = bg_rows[[opt$cre_start_col]],
        end = bg_rows[[opt$cre_end_col]], strand = "+", stringsAsFactors = FALSE
      )
      bg_path <- file.path(factor_dir, "celltype_background_cres.bed")
      write.table(bg_df, bg_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
      message(sprintf("  Background: %d unique cell-type cRE(s) (excluding this factor's %d target cREs) written to %s",
                      n_bg_cres, n_cres, bg_path))
      run_log_rows[[fct]]$bg_status <- sprintf("celltype_cres (%d cREs)", n_bg_cres)
    }
  }

  homer_args <- c(bed_path, opt$genome, homer_out_dir, "-size", opt$homer_size, "-p", as.character(opt$threads))
  if (!is.na(bg_path)) homer_args <- c(homer_args, "-bg", bg_path)
  if (opt$skip_denovo) homer_args <- c(homer_args, "-nomotif")
  if (length(extra_arg_tokens) > 0) homer_args <- c(homer_args, extra_arg_tokens)

  log_path <- file.path(factor_dir, sprintf("top%d_homer_run.log", opt$n_top_genes))
  message("  Running: ", homer_bin, " ", paste(homer_args, collapse = " "))
  status <- tryCatch({
    system2(homer_bin, args = homer_args, stdout = log_path, stderr = log_path)
  }, error = function(e) {
    message("  ERROR launching HOMER: ", e$message)
    -1L
  })
  run_log_rows[[fct]]$homer_run <- TRUE

  if (is.null(status) || status != 0) {
    message(sprintf("  HOMER exited with status %s for factor '%s' -- see log: %s", status, fct, log_path))
    run_log_rows[[fct]]$homer_status <- sprintf("HOMER exit status %s (see %s)", status, log_path)
    next
  }
  run_log_rows[[fct]]$homer_status <- "ok"

  known_path <- file.path(homer_out_dir, "knownResults.txt")
  if (!file.exists(known_path)) {
    message("  WARNING: HOMER finished but knownResults.txt not found at ", known_path)
    next
  }
  known <- tryCatch(read.delim(known_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE),
                     error = function(e) NULL)
  if (is.null(known) || nrow(known) == 0) {
    message("  WARNING: knownResults.txt was empty or unreadable for factor '", fct, "'")
    next
  }
  colnames(known) <- c("motif_name", "consensus", "p_value", "log_p_value", "q_value_bh",
                        "n_target_seqs", "pct_target_seqs", "n_bg_seqs", "pct_bg_seqs")[seq_len(ncol(known))]
  known$p_value <- suppressWarnings(as.numeric(known$p_value))
  known <- known[order(known$p_value), ]
  top_k <- head(known, opt$n_top_motifs)
  summary_rows[[fct]] <- data.frame(
    factor = fct, n_top_genes = opt$n_top_genes, n_cres = n_cres,
    rank = seq_len(nrow(top_k)),
    top_k[, intersect(c("motif_name", "consensus", "p_value", "log_p_value", "q_value_bh",
                        "pct_target_seqs", "pct_bg_seqs"), colnames(top_k))],
    stringsAsFactors = FALSE
  )
  message(sprintf("  Top known motif: %s (p = %s)", top_k$motif_name[1], top_k$p_value[1]))
}

# ============================================================
# Write cross-factor summary + run log
# ============================================================
if (length(summary_rows) > 0) {
  summary_df <- do.call(rbind, summary_rows)
  summary_path <- file.path(out_prefix, "cre_motif_summary.csv")
  write.csv(summary_df, summary_path, row.names = FALSE, quote = FALSE)
  message("\nCross-factor motif summary written: ", summary_path)
} else {
  message("\nNo factors produced usable HOMER known-motif results -- cre_motif_summary.csv not written.")
}

run_log_df <- do.call(rbind, run_log_rows)
run_log_path <- file.path(out_prefix, "run_summary.txt")
lines <- c(
  "================================================================",
  " CRE-LINK HOMER MOTIF ENRICHMENT -- RUN SUMMARY",
  sprintf(" Generated : %s", format(Sys.time())),
  sprintf(" Outdir    : %s", normalizePath(opt$outdir)),
  sprintf(" cRE links : %s", normalizePath(opt$cre_links)),
  sprintf(" Genome    : %s", opt$genome),
  sprintf(" n_top_genes = %d, min_score = %s, max_distance = %s, min_cres = %d, homer_size = %s, bg_mode = %s",
          opt$n_top_genes, opt$min_score, opt$max_distance, opt$min_cres, opt$homer_size, opt$bg_mode),
  "================================================================",
  ""
)
writeLines(lines, run_log_path)
suppressWarnings(write.table(run_log_df, run_log_path, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
message("Run summary written: ", run_log_path)
