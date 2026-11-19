#!/usr/bin/env Rscript
# ============================================================
# summarize_factors.R
# Overall per-factor summary combining activity, independence,
# technical/QC confounds, and cross-cell-type contamination into one
# human-readable report and one structured table. Similarity to curated
# states and blacklist QC matches are also reported per factor, but are
# INFORMATIONAL ONLY -- neither counts toward n_flags/overall_verdict:
#   - similarity (see --similarity_thresh): a factor can capture a real
#     biological program with no curated gene set behind it, so "no
#     strong match to any curated state" alone isn't evidence of a
#     problem.
#   - blacklist QC (see --blacklist_thresh): a strong blacklist match is
#     worth a human look, but isn't reliable enough on its own to decide
#     a factor is bad -- it's surfaced as its own status/flag-like
#     annotation for review, without dragging down the overall verdict.
# Cross-cell-type contamination (see --contamination_thresh), by contrast,
# DOES count toward n_flags/overall_verdict: a factor strongly enriched in
# a curated state from a DIFFERENT cell type (per the curated-state GMT's
# `cell_type=` field) is a genuine methodological concern -- ambient RNA,
# doublets, or imperfect stratification -- not a benign "could go either
# way" annotation like the two informational-only checks above.
#
# Pipeline-agnostic: works unmodified with output from any of the
# three pipelines in this repo (run_curated_nmf.R, run_spectra.py,
# run_liger_nmf.R), auto-detecting which QC files are present:
#
#   factor_summary.csv                  REQUIRED (activity backbone --
#                                        mean cell score, max gene loading,
#                                        flag_inactive, is_background)
#   qc_factor_factor_correlation.csv    optional (independence/redundancy;
#                                        Spearman-based -- see --redundancy_thresh)
#   qc_signature_score_correlation.csv  optional (Spectra/NMF: factor is
#                                        already 1:1 named after its state;
#                                        Spearman-based -- see --similarity_thresh.
#                                        INFORMATIONAL ONLY, not flagged.)
#   factor_signature_correlations.csv   optional (LIGER: many-to-many;
#                                        best match picked per factor via
#                                        rank_for_factor==1; Spearman-based.
#                                        INFORMATIONAL ONLY, not flagged.)
#   qc_technical_correlations.csv       optional (technical/metadata QC;
#                                        Spearman-based -- see --technical_thresh)
#   qc_blacklist_correlations.csv       optional (all pipelines, many-to-many;
#                                        only present if --blacklist_gmt was
#                                        supplied to the pipeline; best match
#                                        picked per factor by MAX Spearman r
#                                        (matches the file's own Spearman-based
#                                        rank_for_factor) -- see
#                                        --blacklist_thresh.
#                                        INFORMATIONAL ONLY, not flagged.)
#   qc_crosscelltype_correlations.csv   optional (all pipelines, many-to-many;
#                                        every factor x every curated state
#                                        from a DIFFERENT cell type; best
#                                        match picked per factor by MAX of
#                                        gene_loading_corr / cellscore_spearman_r
#                                        -- see --contamination_thresh.
#                                        COUNTS TOWARD n_flags/overall_verdict.)
#
# Any missing file is reported as "unknown" for that dimension rather
# than causing a failure -- only factor_summary.csv is required.
#
# Usage:
#   Rscript summarize_factors.R --outdir /path/to/pipeline_output/ [options]
#
# Outputs (prefixed with --out_prefix, default <outdir>/factor_report):
#   _table.csv   One row per factor: activity/independence/similarity/
#                technical status columns + an overall verdict and flags.
#   .txt         Human-readable narrative report (also printed to stdout).
#
# Required packages: optparse, dplyr, readr, tidyr
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(readr)
  library(tidyr)
})

# ---- CLI ---------------------------------------------------
opt_list <- list(
  make_option("--outdir", type = "character",
              help = "Pipeline output directory [required]"),
  make_option("--out_prefix", type = "character", default = NULL,
              help = "Output prefix [default: <outdir>/factor_report]"),
  make_option("--redundancy_thresh", type = "double", default = 0.8,
              help = paste("Abs. Spearman factor-factor correlation above which two factors are",
                           "flagged as redundant [default: 0.8, matches plot_diagnostics.R and",
                           "qc_factor_factor_correlation.csv, which is itself Spearman-based]")),
  make_option("--similarity_thresh", type = "double", default = 0.3,
              help = paste("Spearman correlation with a curated state below which a factor is",
                           "reported as not tracking any curated program [default: 0.3].",
                           "INFORMATIONAL ONLY -- does not affect n_flags/overall_verdict.")),
  make_option("--technical_thresh", type = "double", default = 0.5,
              help = paste("Abs. Spearman correlation with a technical/metadata covariate above",
                           "which a factor is flagged as a possible artifact [default: 0.5]")),
  make_option("--blacklist_thresh", type = "double", default = 0.7,
              help = paste("Spearman correlation with a QC blacklist signature above which a",
                           "factor is marked as a possible technical-artifact match [default: 0.7].",
                           "INFORMATIONAL ONLY -- reported in blacklist_status/top_blacklist_match",
                           "but does not affect n_flags/overall_verdict.")),
  make_option("--contamination_thresh", type = "double", default = 0.5,
              help = paste("Correlation (gene-loading OR cell-score, whichever is higher) with a",
                           "curated state from a DIFFERENT cell type above which a factor is",
                           "flagged as possible cross-cell-type contamination [default: 0.5].",
                           "Unlike --similarity_thresh/--blacklist_thresh, THIS COUNTS TOWARD",
                           "n_flags/overall_verdict -- see qc_crosscelltype_correlations.csv."))
)
opt <- parse_args(OptionParser(option_list = opt_list))
if (is.null(opt$outdir)) stop("--outdir is required")

out_prefix <- if (!is.null(opt$out_prefix)) opt$out_prefix else file.path(opt$outdir, "factor_report")
dir.create(dirname(out_prefix), showWarnings = FALSE, recursive = TRUE)

message("Output directory : ", opt$outdir)
message("Report prefix    : ", out_prefix)

# ---- Safe CSV reader (mirrors plot_diagnostics.R's convention) ---------
read_csv_safe <- function(path, ...) {
  if (!file.exists(path)) return(NULL)
  tryCatch(
    read_csv(path, show_col_types = FALSE, ...),
    error = function(e) { message("Could not read: ", basename(path), " -- ", e$message); NULL }
  )
}

factor_summary <- read_csv_safe(file.path(opt$outdir, "factor_summary.csv"))
if (is.null(factor_summary)) {
  stop("factor_summary.csv not found in ", opt$outdir, " -- run the main pipeline first ",
       "(the NMF pipeline needs --seurat/--signatures/expr_mat/cell_meta all supplied to ",
       "save_nmf_results() for this file to be written; see nmf_utils.R).")
}

ff_corr       <- read_csv_safe(file.path(opt$outdir, "qc_factor_factor_correlation.csv"))
sig_corr_1to1 <- read_csv_safe(file.path(opt$outdir, "qc_signature_score_correlation.csv"))
sig_corr_many <- read_csv_safe(file.path(opt$outdir, "factor_signature_correlations.csv"))
tech_corr     <- read_csv_safe(file.path(opt$outdir, "qc_technical_correlations.csv"))
blacklist_corr <- read_csv_safe(file.path(opt$outdir, "qc_blacklist_correlations.csv"))
contam_corr    <- read_csv_safe(file.path(opt$outdir, "qc_crosscelltype_correlations.csv"))

if (is.null(ff_corr))       message("Note: qc_factor_factor_correlation.csv not found -- independence will be reported as 'unknown'.")
if (is.null(sig_corr_1to1) && is.null(sig_corr_many))
  message("Note: no signature-correlation file found -- similarity to curated states will be reported as 'unknown'.")
if (is.null(tech_corr))     message("Note: qc_technical_correlations.csv not found -- technical QC will be reported as 'unknown'.")
if (is.null(blacklist_corr)) message("Note: qc_blacklist_correlations.csv not found (no --blacklist_gmt was supplied) -- blacklist QC will be reported as 'unknown'.")
if (is.null(contam_corr))   message("Note: qc_crosscelltype_correlations.csv not found (no curated states had a usable 'cell_type=' field, or the file wasn't written) -- cross-cell-type contamination will be reported as 'unknown'.")

factors <- factor_summary$factor[!factor_summary$is_background]
message(sprintf("\nSummarizing %d factor(s)%s: %s",
                length(factors),
                if (any(factor_summary$is_background)) " (excluding background)" else "",
                paste(factors, collapse = ", ")))

if (length(factors) == 0) stop("No non-background factors found in factor_summary.csv.")

# ============================================================
# Per-dimension lookups
# ============================================================

# ---- Independence: max |Spearman correlation| with any OTHER (non-background)
# factor. qc_factor_factor_correlation.csv is itself Spearman-based (see
# nmf_utils.R / nmf_liger_utils.R / run_spectra.py), so no column selection
# is needed here -- just read the matrix as-is. ----
get_independence <- function(f) {
  if (is.null(ff_corr)) return(list(max_other_corr = NA_real_, most_correlated_with = NA_character_))
  mat <- as.data.frame(ff_corr)
  rn  <- mat[[1]]
  mat <- as.matrix(mat[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- rn
  if (!(f %in% rn)) return(list(max_other_corr = NA_real_, most_correlated_with = NA_character_))

  row <- mat[f, ]
  row <- row[names(row) %in% factors]   # restrict to non-background factors
  row <- row[names(row) != f]           # exclude self
  if (length(row) == 0 || all(is.na(row))) {
    return(list(max_other_corr = NA_real_, most_correlated_with = NA_character_))
  }
  best <- names(row)[which.max(abs(row))]
  list(max_other_corr = unname(row[[best]]), most_correlated_with = best)
}

# ---- Similarity to curated states: best match, whichever schema is present ----
get_similarity <- function(f) {
  if (!is.null(sig_corr_many)) {
    rows <- sig_corr_many %>% filter(factor == f)
    if (nrow(rows) == 0) return(list(state = NA_character_, corr = NA_real_, basis = NA_character_))
    best <- rows %>% filter(rank_for_factor == 1) %>% slice(1)
    if (nrow(best) == 0) best <- rows %>% slice_max(cellscore_spearman_r, n = 1, with_ties = FALSE)
    return(list(state = best$state[1], corr = best$cellscore_spearman_r[1],
               basis = "cell-score vs. curated signature-score (best match among all states)"))
  }
  if (!is.null(sig_corr_1to1)) {
    row <- sig_corr_1to1 %>% filter(factor == f)
    if (nrow(row) == 0) return(list(state = NA_character_, corr = NA_real_, basis = NA_character_))
    return(list(state = f, corr = row$spearman_r[1],
               basis = "cell-score vs. its own assigned curated signature"))
  }
  list(state = NA_character_, corr = NA_real_, basis = NA_character_)
}

# ---- Technical confounds: strongest |spearman_r| across all metadata covariates ----
# Spearman (not Pearson): rank-based, so a single outlier cell doesn't trigger
# a false "confound" flag -- matches --technical_thresh (default 0.5).
get_technical <- function(f) {
  if (is.null(tech_corr)) return(list(covariate = NA_character_, corr = NA_real_))
  row <- tech_corr %>% filter(factor == f)
  if (nrow(row) == 0) return(list(covariate = NA_character_, corr = NA_real_))
  scols <- grep("_spearman_r$", names(row), value = TRUE)
  if (length(scols) == 0) return(list(covariate = NA_character_, corr = NA_real_))
  vals <- as.numeric(row[1, scols])
  names(vals) <- gsub("_spearman_r$", "", scols)
  vals <- vals[!is.na(vals)]
  if (length(vals) == 0) return(list(covariate = NA_character_, corr = NA_real_))
  best <- names(vals)[which.max(abs(vals))]
  list(covariate = best, corr = unname(vals[[best]]))
}

# ---- QC blacklist: this factor's strongest match among ALL blacklist signatures ----
# Always many-to-many (see qc_blacklist_correlations.csv), regardless of pipeline
# -- a factor is never assumed to correspond 1:1 to a technical-artifact signature.
# Uses Spearman (cellscore_spearman_r), matching --blacklist_thresh (default 0.7).
# The file's own rank_for_factor/rank_for_blacklist_signature columns are also
# ranked by Spearman project-wide, so this re-selection is just an explicit,
# self-contained best-match pick rather than a correction of a different rank.
get_blacklist <- function(f) {
  if (is.null(blacklist_corr)) return(list(signature = NA_character_, corr = NA_real_))
  rows <- blacklist_corr %>% filter(factor == f, !is.na(cellscore_spearman_r))
  if (nrow(rows) == 0) return(list(signature = NA_character_, corr = NA_real_))
  best <- rows %>% slice_max(cellscore_spearman_r, n = 1, with_ties = FALSE)
  list(signature = best$blacklist_signature[1], corr = best$cellscore_spearman_r[1])
}

# ---- Cross-cell-type contamination: this factor's strongest match among all
# curated states from a DIFFERENT cell type (qc_crosscelltype_correlations.csv,
# already excludes same-cell-type/unclassified states -- see
# build_celltype_exclude_map() in nmf_utils.R / run_spectra.py). Ranked by
# whichever is higher between gene_loading_corr and cellscore_spearman_r
# (both Spearman-based project-wide), matching the "flag if EITHER metric
# crosses --contamination_thresh" rule used below. ----
get_contamination <- function(f) {
  empty <- list(state = NA_character_, celltype = NA_character_,
               gene_corr = NA_real_, cell_corr = NA_real_, match_metric = NA_real_)
  if (is.null(contam_corr)) return(empty)
  rows <- contam_corr %>% filter(factor == f)
  if (nrow(rows) == 0) return(empty)
  rows$match_metric <- apply(
    rows[, c("gene_loading_corr", "cellscore_spearman_r")], 1,
    function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  )
  rows <- rows[!is.na(rows$match_metric), , drop = FALSE]
  if (nrow(rows) == 0) return(empty)
  best <- rows[which.max(rows$match_metric), ]
  list(state = best$other_state[1], celltype = best$other_cell_type[1],
      gene_corr = best$gene_loading_corr[1], cell_corr = best$cellscore_spearman_r[1],
      match_metric = best$match_metric[1])
}

# ============================================================
# Assemble the per-factor report table
# ============================================================
report_rows <- lapply(factors, function(f) {
  fs  <- factor_summary %>% filter(factor == f)
  ind <- get_independence(f)
  sim <- get_similarity(f)
  tec <- get_technical(f)
  bl  <- get_blacklist(f)
  con <- get_contamination(f)

  activity_status <- if (isTRUE(fs$flag_inactive[1])) "inactive" else "active"
  independence_status <- if (is.na(ind$max_other_corr)) "unknown"
                         else if (abs(ind$max_other_corr) > opt$redundancy_thresh) "redundant"
                         else "independent"
  similarity_status <- if (is.na(sim$corr)) "unknown"
                       else if (sim$corr >= opt$similarity_thresh) "tracks_curated_state"
                       else "no_strong_match"
  technical_status <- if (is.na(tec$corr)) "unknown"
                      else if (abs(tec$corr) > opt$technical_thresh) "possible_confound"
                      else "clean"
  blacklist_status <- if (is.na(bl$corr)) "unknown"
                      else if (bl$corr > opt$blacklist_thresh) "possible_blacklist_match"
                      else "clean"
  contamination_status <- if (is.na(con$match_metric)) "unknown"
                          else if (con$match_metric > opt$contamination_thresh) "possible_contaminant"
                          else "clean"

  # NOTE: similarity_status (tracking a curated state) and blacklist_status
  # (QC blacklist match) are deliberately NOT included below -- both are
  # reported for information only and do not count toward
  # n_flags/overall_verdict.
  #   - similarity: a factor can legitimately capture a real biological
  #     program with no curated gene set behind it, so "no strong match to
  #     any curated state" alone isn't evidence of a problem.
  #   - blacklist: a strong blacklist match is worth a human look, but on
  #     its own isn't reliable enough to mark the whole factor "flagged" --
  #     see top_blacklist_match/blacklist_match_corr/blacklist_status for
  #     the highlighted result instead.
  # contamination_status, by contrast, IS included -- a strong match to a
  # curated state from a DIFFERENT cell type is a real methodological
  # concern (ambient RNA, doublets, imperfect stratification), not a
  # benign "worth a look" annotation.
  flags <- c(
    if (activity_status == "inactive") "INACTIVE",
    if (independence_status == "redundant") sprintf("REDUNDANT_WITH_%s", ind$most_correlated_with),
    if (technical_status == "possible_confound") sprintf("TECHNICAL_CONFOUND_%s", tec$covariate),
    if (contamination_status == "possible_contaminant") sprintf("CONTAMINATION_%s", con$state)
  )

  data.frame(
    factor                  = f,
    mean_cell_score         = fs$mean_cell_score[1],
    max_gene_loading        = fs$max_gene_loading[1],
    activity_status         = activity_status,
    most_correlated_factor  = ind$most_correlated_with,
    max_other_factor_corr   = ind$max_other_corr,
    independence_status     = independence_status,
    best_matching_state     = sim$state,
    best_match_corr         = sim$corr,
    similarity_basis        = sim$basis,
    similarity_status       = similarity_status,
    top_technical_covariate = tec$covariate,
    top_technical_corr      = tec$corr,
    technical_status        = technical_status,
    top_blacklist_match     = bl$signature,
    blacklist_match_corr    = bl$corr,
    blacklist_status        = blacklist_status,
    top_contaminant_state   = con$state,
    top_contaminant_celltype = con$celltype,
    contaminant_gene_loading_corr = con$gene_corr,
    contaminant_cellscore_corr    = con$cell_corr,
    contamination_status    = contamination_status,
    n_flags                 = length(flags),
    flags                   = if (length(flags) == 0) "" else paste(flags, collapse = ";"),
    overall_verdict         = if (length(flags) == 0) "high_confidence" else "flagged",
    stringsAsFactors = FALSE
  )
})
report_df <- do.call(rbind, report_rows)

table_path <- paste0(out_prefix, "_table.csv")
write_csv(report_df, table_path)
message("\nFactor report table written: ", table_path)

# ============================================================
# Human-readable narrative report
# ============================================================
pct <- function(n, total) sprintf("%d (%.0f%%)", n, 100 * n / max(total, 1))

lines <- c(
  "================================================================",
  " FACTOR SUMMARY REPORT",
  sprintf(" Generated : %s", format(Sys.time())),
  sprintf(" Source    : %s", normalizePath(opt$outdir)),
  "================================================================",
  "",
  sprintf("Total factors: %d", nrow(report_df)),
  sprintf("  Active                        : %s", pct(sum(report_df$activity_status == "active"), nrow(report_df))),
  sprintf("  Inactive (flagged)             : %s", pct(sum(report_df$activity_status == "inactive"), nrow(report_df))),
  sprintf("  Independent                    : %s", pct(sum(report_df$independence_status == "independent"), nrow(report_df))),
  sprintf("  Redundant with another factor   : %s", pct(sum(report_df$independence_status == "redundant"), nrow(report_df))),
  sprintf("  Tracks a curated state (informational only, not flagged)        : %s", pct(sum(report_df$similarity_status == "tracks_curated_state"), nrow(report_df))),
  sprintf("  No strong curated-state match (informational only, not flagged) : %s", pct(sum(report_df$similarity_status == "no_strong_match"), nrow(report_df))),
  sprintf("  Clean (no technical confound)   : %s", pct(sum(report_df$technical_status == "clean"), nrow(report_df))),
  sprintf("  Possible technical confound     : %s", pct(sum(report_df$technical_status == "possible_confound"), nrow(report_df))),
  sprintf("  Clean (no blacklist match, informational only, not flagged)      : %s", pct(sum(report_df$blacklist_status == "clean"), nrow(report_df))),
  sprintf("  Possible blacklist/QC match (informational only, not flagged)    : %s", pct(sum(report_df$blacklist_status == "possible_blacklist_match"), nrow(report_df))),
  sprintf("  Clean (no cross-cell-type contamination match) : %s", pct(sum(report_df$contamination_status == "clean"), nrow(report_df))),
  sprintf("  Possible cross-cell-type contamination (flagged) : %s", pct(sum(report_df$contamination_status == "possible_contaminant"), nrow(report_df))),
  "",
  sprintf("High-confidence factors (no flags at all): %s",
          pct(sum(report_df$overall_verdict == "high_confidence"), nrow(report_df))),
  "",
  "----------------------------------------------------------------"
)

for (i in seq_len(nrow(report_df))) {
  r <- report_df[i, ]
  lines <- c(lines,
    sprintf("Factor: %s", r$factor),
    sprintf("  Activity      : %-8s (mean cell score = %.4g, max gene loading = %.4g)",
            toupper(r$activity_status), r$mean_cell_score, r$max_gene_loading),
    if (!is.na(r$most_correlated_factor)) {
      sprintf("  Independence  : %-8s (most correlated with '%s', Spearman r = %.2f)",
              toupper(r$independence_status), r$most_correlated_factor, r$max_other_factor_corr)
    } else if (r$independence_status == "unknown" && is.null(ff_corr)) {
      "  Independence  : UNKNOWN (qc_factor_factor_correlation.csv not found)"
    } else {
      sprintf("  Independence  : %-8s (no correlated factors detected)", toupper(r$independence_status))
    },
    if (!is.na(r$best_matching_state)) {
      sprintf("  Curated state : best match '%s'  (Spearman r = %.2f; %s) [informational only, not flagged]",
              r$best_matching_state, r$best_match_corr, r$similarity_basis)
    } else {
      "  Curated state : UNKNOWN (no signature-correlation file found) [informational only, not flagged]"
    },
    if (!is.na(r$top_technical_covariate)) {
      sprintf("  Technical QC  : %-8s (top covariate '%s', Spearman r = %.2f)",
              toupper(r$technical_status), r$top_technical_covariate, r$top_technical_corr)
    } else if (r$technical_status == "unknown" && is.null(tech_corr)) {
      "  Technical QC  : UNKNOWN (qc_technical_correlations.csv not found)"
    } else {
      sprintf("  Technical QC  : %-8s (no covariates correlated above threshold)", toupper(r$technical_status))
    },
    if (!is.na(r$top_blacklist_match)) {
      sprintf("  Blacklist QC  : %-8s (strongest match '%s', Spearman r = %.2f) [informational only, not flagged]",
              toupper(r$blacklist_status), r$top_blacklist_match, r$blacklist_match_corr)
    } else if (r$blacklist_status == "unknown" && is.null(blacklist_corr)) {
      "  Blacklist QC  : UNKNOWN (no --blacklist_gmt was supplied to the pipeline) [informational only, not flagged]"
    } else {
      sprintf("  Blacklist QC  : %-8s (no blacklist signatures correlated above threshold) [informational only, not flagged]", toupper(r$blacklist_status))
    },
    if (!is.na(r$top_contaminant_state)) {
      sprintf("  Cross-cell-type QC : %-8s (strongest OTHER cell type match '%s' [%s], gene-loading r = %.2f, cellscore r = %s)",
              toupper(r$contamination_status), r$top_contaminant_state, r$top_contaminant_celltype,
              r$contaminant_gene_loading_corr,
              ifelse(is.na(r$contaminant_cellscore_corr), "NA", sprintf("%.2f", r$contaminant_cellscore_corr)))
    } else if (r$contamination_status == "unknown" && is.null(contam_corr)) {
      "  Cross-cell-type QC : UNKNOWN (qc_crosscelltype_correlations.csv not found -- no curated states had a usable 'cell_type=' field)"
    } else {
      sprintf("  Cross-cell-type QC : %-8s (no other-cell-type states correlated above threshold)", toupper(r$contamination_status))
    },
    sprintf("  Overall       : %s%s", toupper(r$overall_verdict),
            if (r$flags != "") paste0("   [", gsub(";", ", ", r$flags), "]") else ""),
    ""
  )
}

lines <- c(lines, "----------------------------------------------------------------")

writeLines(lines, paste0(out_prefix, ".txt"))
message("Factor report written: ", paste0(out_prefix, ".txt"))

cat(paste(lines, collapse = "\n"))
cat("\n")
