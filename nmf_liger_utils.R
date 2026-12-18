# nmf_liger_utils.R
# Utility functions for curated-state-guided LIGER (iNMF) pipeline
# ------------------------------------------------------------------
# Companion to nmf_utils.R. Sourced by run_liger_nmf.R.
#
# Design notes (see README.md "LIGER Pipeline" section for full rationale):
#   * Shared preprocessing (subset, QC filters, gene/cell thresholds, MT/
#     ribo exclusion, HVG selection, subsampling) is handled by the SAME
#     functions used by run_curated_nmf.R / run_spectra.py (nmf_utils.R),
#     applied to a genes x cells matrix built here via extract_counts_matrix().
#   * LIGER's iNMF has no native gene-set prior, so curated signatures do
#     NOT seed the factorization, and factors are NOT renamed/forced to
#     match a curated state. Rank k defaults to the number of curated
#     states (like NMF/Spectra's default), iNMF runs fully unsupervised,
#     and factors keep generic names ("<prefix>_factor<i>", prefix
#     defaulting to "Factor" or the --stratify_col value). Separately,
#     compute_factor_signature_correlations() reports how strongly every
#     factor correlates with every curated state (factor_signature_
#     correlations.csv) -- a many-to-many report, not a 1:1 label.
#   * Multi-batch integration (--batch_col) and per-group stratified runs
#     (--stratify_col) are optional, off by default, so single-population
#     behavior matches run_spectra.py exactly unless explicitly requested.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Matrix)
  library(rliger)
  library(clue)     # Hungarian assignment (solve_LSAP)
})


# ---------------------------------------------------------------------------
# Raw counts extraction (parallel to extract_expression() in nmf_utils.R,
# but WITHOUT log-normalization -- LIGER performs its own normalization).
# ---------------------------------------------------------------------------

#' Extract a genes x cells raw counts matrix from a Seurat object.
#'
#' Applies the same basic gene/cell QC as extract_expression() in
#' nmf_utils.R (min_cells_per_gene, min_genes_per_cell) but does NOT
#' log-normalize -- LIGER's normalize()/scaleNotCenter() need raw counts.
#'
#' @param seurat_obj  A Seurat object, or an "h5ad_data" list from read_h5ad_matrix().
#' @param assay       Assay to use (default "RNA"; ignored for h5ad).
#' @param layer       Layer/slot to extract (default "counts"; ignored for h5ad).
#' @param min_cells   Minimum cells a gene must be detected in.
#' @param min_genes   Minimum genes a cell must express.
#' @return A sparse dgCMatrix, genes x cells, raw (non-negative) counts.
extract_counts_matrix <- function(seurat_obj,
                                  assay      = "RNA",
                                  layer      = "counts",
                                  min_cells  = 10,
                                  min_genes  = 200) {
  # h5ad input: matrix was already read (and layer chosen) by read_h5ad_matrix()
  mat <- if (inherits(seurat_obj, "h5ad_data")) seurat_obj$counts else tryCatch(
    Seurat::GetAssayData(seurat_obj, assay = assay, layer = layer),
    error = function(e)
      Seurat::GetAssayData(seurat_obj, assay = assay, slot = layer)
  )

  if (any(mat < 0)) {
    stop("Expression matrix contains negative values. ",
         "Use layer='counts' for the LIGER pipeline.", call. = FALSE)
  }

  gene_mask <- Matrix::rowSums(mat > 0) >= min_cells
  cell_mask <- Matrix::colSums(mat > 0) >= min_genes
  mat <- mat[gene_mask, cell_mask]

  message(sprintf("Counts matrix: %d genes x %d cells (assay=%s, layer=%s)",
                  nrow(mat), ncol(mat), assay, layer))
  as(mat, "CsparseMatrix")
}


#' Build a lightweight log-normalized matrix purely for HVG ranking.
#'
#' Mirrors the normalization formula in extract_expression()/log_normalize()
#' (log1p(counts / lib_size * scale_factor)). Used ONLY to rank genes by
#' variance for select_hvg(); the LIGER model itself is trained on
#' LIGER's own normalize()/scaleNotCenter() output, not this matrix.
#'
#' @param counts_mat   Genes x cells raw counts (sparse or dense).
#' @param scale_factor Library-size scale factor (default 10000).
#' @return Dense genes x cells log-normalized matrix.
quick_lognorm_for_ranking <- function(counts_mat, scale_factor = 10000) {
  lib_sizes <- Matrix::colSums(counts_mat)
  mat <- Matrix::t(Matrix::t(counts_mat) / pmax(lib_sizes, 1)) * scale_factor
  log1p(as.matrix(mat))
}


# ---------------------------------------------------------------------------
# Batch splitting (generalizes make_liger_object()'s SplitObject step)
# ---------------------------------------------------------------------------

#' Split a genes x cells counts matrix into a named list of per-batch
#' matrices, dropping batches below a minimum cell count.
#'
#' If batch_col is NULL, returns a single-element list named "all_cells"
#' containing the full matrix -- LIGER's iNMF still runs (as a single
#' dataset), just without cross-dataset integration.
#'
#' @param counts_mat          Genes x cells matrix (post shared QC/HVG).
#' @param cell_meta           Data frame of cell metadata, rows aligned to
#'                            colnames(counts_mat).
#' @param batch_col           Metadata column to split on, or NULL.
#' @param min_cells_per_batch Minimum cells to keep a batch (default 30).
#' @return Named list of genes x cells matrices, one per retained batch.
split_by_batch <- function(counts_mat, cell_meta, batch_col = NULL,
                           min_cells_per_batch = 30) {
  if (is.null(batch_col)) {
    return(setNames(list(counts_mat), "all_cells"))
  }
  if (!batch_col %in% colnames(cell_meta)) {
    stop("--batch_col '", batch_col, "' not found in Seurat metadata.",
         call. = FALSE)
  }

  batch_vals <- as.character(cell_meta[colnames(counts_mat), batch_col])
  batches <- split(colnames(counts_mat), batch_vals)

  cell_counts <- sapply(batches, length)
  keep <- names(cell_counts[cell_counts >= min_cells_per_batch])
  dropped <- setdiff(names(batches), keep)
  if (length(dropped) > 0) {
    message(sprintf("Dropping %d batch(es) with < %d cells: %s",
                    length(dropped), min_cells_per_batch,
                    paste(dropped, collapse = ", ")))
  }
  if (length(keep) == 0) {
    stop("No batches retained after --min_cells_per_batch filtering.",
         call. = FALSE)
  }
  message(sprintf("Keeping %d batch(es): %s", length(keep),
                  paste(keep, collapse = ", ")))

  # Sanitize each batch matrix before handing it to LIGER's compiled code
  # (a segfault / heap corruption in scaleNotCenter has been seen on
  # batch-split inputs): force a clean double-typed dgCMatrix with sorted
  # indices and no explicit zeros, and report per-batch sizes so unusually
  # small batches are visible in the log.
  out <- lapply(batches[keep], function(cells) {
    m <- counts_mat[, cells, drop = FALSE]
    m <- as(as(as(m, "generalMatrix"), "CsparseMatrix"), "dMatrix")
    m <- Matrix::drop0(m)
    as(m, "dgCMatrix")
  })
  message("Cells per batch: ",
          paste(sprintf("%s=%d", names(out), vapply(out, ncol, integer(1))), collapse = ", "))
  out
}


# ---------------------------------------------------------------------------
# LIGER object construction
# ---------------------------------------------------------------------------

#' Build and prepare a liger object from a named list of per-batch counts.
#'
#' Runs createLiger -> normalize -> [selectGenes | manual varFeatures] ->
#' scaleNotCenter. Gene selection mirrors --n_hvg semantics: if hvg_genes
#' is provided (from select_hvg() in nmf_utils.R, computed on
#' quick_lognorm_for_ranking()), those exact genes become the LIGER
#' variable-feature set (matching Spectra/NMF's HVG behavior exactly). If
#' NULL, falls back to LIGER's own selectGenes() (its native default
#' variable-gene selection) -- see README for the known deviation this
#' implies from Spectra's exact top-N-by-variance method in that mode.
#'
#' @param counts_list  Named list of genes x cells raw count matrices.
#' @param hvg_genes    Character vector of genes to force as variable
#'                      features, or NULL to use LIGER's selectGenes().
#' @return A prepared liger object with scaleData populated.
build_liger_object <- function(counts_list, hvg_genes = NULL) {
  liger_obj <- createLiger(counts_list)
  liger_obj <- normalize(liger_obj)

  if (!is.null(hvg_genes)) {
    ok <- tryCatch({
      varFeatures(liger_obj) <- hvg_genes
      TRUE
    }, error = function(e) {
      message("varFeatures<- setter unavailable (", e$message, "); ",
              "falling back to selectGenes(). Requires rliger >= 2.0 for ",
              "exact --n_hvg parity with the Spectra/NMF pipelines.")
      FALSE
    })
    if (!ok) liger_obj <- selectGenes(liger_obj)
  } else {
    liger_obj <- selectGenes(liger_obj)
  }

  liger_obj <- scaleNotCenter(liger_obj)
  liger_obj
}


#' Drop datasets with too few cells from an existing liger object.
#' (Post-createLiger safety net; split_by_batch() already filters upstream,
#' but this guards against any per-dataset attrition from normalize()/QC.)
exclude_small_datasets_liger <- function(liger_obj, min_cells = 30) {
  cell_counts <- sapply(liger_obj@datasets, function(d) ncol(d@rawData))
  keep <- names(cell_counts[cell_counts >= min_cells])
  dropped <- setdiff(names(cell_counts), keep)
  if (length(dropped) > 0) {
    message("Dropping small dataset(s) post-QC: ", paste(dropped, collapse = ", "))
  }
  liger_obj@datasets <- liger_obj@datasets[keep]
  liger_obj
}


# ---------------------------------------------------------------------------
# iNMF runner
# ---------------------------------------------------------------------------

#' Run LIGER's integrative NMF (iNMF) and quantile-normalize cell scores.
#'
#' @param liger_obj  Prepared liger object (post scaleNotCenter).
#' @param k          Rank (number of factors).
#' @param lambda     iNMF regularization strength (dataset-alignment
#'                   penalty). NOTE: semantically different from Spectra's
#'                   --lam gene-set prior weight -- see README.
#' @param max_iters  Max ALS block-coordinate iterations.
#' @param seed       RNG seed.
#' @return A liger object with the "W" and "H.norm" matrices populated,
#'   retrievable via getMatrix() (see get_W()/get_liger_cell_scores() below).
run_inmf <- function(liger_obj, k, lambda = 5, max_iters = 30, seed = 42) {
  set.seed(seed)
  message(sprintf("Running LIGER iNMF (k=%d, lambda=%.4g, max_iters=%d, seed=%d)...",
                  k, lambda, max_iters, seed))
  t0 <- Sys.time()
  liger_obj <- runIntegration(
    liger_obj, k = k, method = "iNMF",
    lambda = lambda, maxIter = max_iters, seed = seed
  )
  liger_obj <- quantileNorm(liger_obj)
  message(sprintf("LIGER iNMF complete in %.1f seconds.",
                  as.numeric(Sys.time() - t0, units = "secs")))
  liger_obj
}


#' Strip rliger's auto-added "<dataset>_" cell-barcode prefix.
#'
#' createLiger()'s `addPrefix` defaults to "auto", which detects that plain
#' Seurat barcodes don't already carry a dataset prefix and adds one (e.g.
#' "all_cells_AAACCTGAG...-1") so cell IDs stay unique across datasets. That
#' means getMatrix(liger_obj, "H.norm")'s rownames no longer match
#' colnames(counts_mat) / the original Seurat barcodes anywhere downstream
#' -- every intersect()-based cell alignment in save_liger_results() (and
#' plot_diagnostics.R's UMAP cell_id join) would silently see an empty/tiny
#' overlap without this. Only strips a prefix that's actually present, so
#' it's a no-op if a future rliger version doesn't prefix at all.
#'
#' @param cell_ids       Character vector of (possibly prefixed) cell IDs.
#' @param dataset_names  Character vector of dataset names to check as prefixes.
#' @return Character vector, same length, with any matching prefix removed.
strip_liger_dataset_prefix <- function(cell_ids, dataset_names) {
  out <- cell_ids
  for (d in dataset_names) {
    pat <- paste0("^", d, "_")
    hit <- grepl(pat, out)
    out[hit] <- sub(pat, "", out[hit])
  }
  out
}

#' Extract quantile-normalized cell scores (cells x k), combined across all
#' datasets, with original (unprefixed) cell barcodes as rownames.
#'
#' rliger >= 2.0 does NOT expose "H.norm" as a per-ligerDataset slot the way
#' the pre-2.0 object model did (direct `@H.norm` access on a dataset raises
#' "no slot of name 'H.norm'"). The sanctioned, version-safe accessor is
#' getMatrix(), and for the "H.norm" slot specifically it already returns the
#' cells-across-all-datasets-combined matrix directly -- no manual per-dataset
#' loop/rbind needed. See strip_liger_dataset_prefix() for why the rownames
#' need fixing up afterward.
get_liger_cell_scores <- function(liger_obj, original_ids = NULL) {
  H <- getMatrix(liger_obj, "H.norm")
  # If the input barcodes already carried the dataset name as a prefix (e.g.
  # "<sample>_<barcode>"), rliger leaves them alone, and stripping would wrongly
  # remove the real sample prefix. Only strip IDs that are not original IDs.
  ids <- rownames(H)
  if (!is.null(original_ids)) {
    need <- !(ids %in% original_ids)
  } else {
    need <- rep(TRUE, length(ids))
  }
  ids[need] <- strip_liger_dataset_prefix(ids[need], names(liger_obj@datasets))
  rownames(H) <- ids
  H
}

#' Extract the shared gene-loading matrix (genes x k) via the same
#' version-safe accessor.
get_W <- function(liger_obj) {
  getMatrix(liger_obj, "W")
}


# ---------------------------------------------------------------------------
# Factor naming (generic, no forced identity) + factor <-> signature report
# ---------------------------------------------------------------------------

#' Build generic factor names, independent of any curated-state matching.
#'
#' @param k       Number of factors.
#' @param prefix  Label prefix (e.g. "Factor", or a --stratify_col value
#'                like "Alpha"). Sanitized to be safe in CSV headers/filenames.
#' @return Character vector: "<prefix>_factor1", "<prefix>_factor2", ...
generic_factor_names <- function(k, prefix = "Factor") {
  prefix <- gsub("[^A-Za-z0-9]", "_", as.character(prefix))
  paste0(prefix, "_factor", seq_len(k))
}

#' Restrict curated signatures to those whose NAME matches a given cell
#' type label, by case-insensitive substring token matching.
#'
#' Intended for per-cell-type-stratified LIGER runs: e.g. for the "Alpha"
#' stratum, only compare factors against curated states whose name contains
#' "alpha" (like "pancreas_alpha_cell_alpha_cell_identity"), not unrelated
#' states like "pancreas_ductal_cell_...". Falls back to using ALL
#' signatures (with a warning) if nothing matches, rather than silently
#' producing an empty comparison.
#'
#' @param signatures     Named list of gene vectors from load_signatures().
#' @param celltype_label Free-text cell type name, e.g. a --stratify_col
#'                        value like "Active Stellate" or "Alpha".
#' @return Named list: the subset of signatures whose name contains at
#'   least one token from celltype_label (common filler words like "cell"
#'   or "active" are ignored as tokens so they don't over-match).
#' Uses the shared celltype_tokens()/name_matches_celltype() helpers from
#' nmf_utils.R (also used for identity/lineage blacklist exclusion) so the
#' tokenization/stopword logic is defined in exactly one place.
filter_signatures_by_celltype <- function(signatures, celltype_label) {
  tokens <- celltype_tokens(celltype_label)

  keep <- sapply(names(signatures), function(nm) name_matches_celltype(nm, celltype_label))

  matched <- signatures[keep]
  if (length(matched) == 0) {
    message(sprintf(
      "No curated state names matched cell type '%s' (tokens: %s) -- falling back to all %d states.",
      celltype_label, paste(tokens, collapse=", "), length(signatures)))
    return(signatures)
  }
  message(sprintf("Cell type '%s' matched %d / %d curated state(s) by name: %s",
                  celltype_label, length(matched), length(signatures),
                  paste(names(matched), collapse=", ")))
  matched
}

#' compute_factor_signature_correlations() -- the many-to-many factor x
#' signature correlation report used both for curated-state matching here
#' and for QC blacklist matching in all three pipelines -- now lives in the
#' shared nmf_utils.R (sourced by run_liger_nmf.R alongside this file), so
#' it is not duplicated here. See nmf_utils.R for the full implementation
#' and docs; calls below pass signature_label="state" (the default) for
#' curated-state matching and signature_label="blacklist_signature" for the
#' optional QC blacklist table.


# ---------------------------------------------------------------------------
# Optional: stability-based automatic rank selection (--auto_k)
# Adapted from the user-supplied inmf_liger_v2-4_mod.R script.
# ---------------------------------------------------------------------------

#' Hungarian-matched mean similarity between two factorizations' W matrices.
#' Used only for stability scoring across repeated runs at a fixed k
#' (NOT the same as compute_factor_signature_correlations(), which reports
#' each factor's correlation with curated states, not with other runs).
match_factors_stability <- function(W1, W2) {
  sim <- suppressWarnings(cor(W1, W2))
  sim[!is.finite(sim)] <- 0
  sim[sim < 0] <- 0
  sim[sim > 1] <- 1
  cost <- 1 - sim
  assignment <- clue::solve_LSAP(cost)
  # sim/cost are k x k (k = ncol(W1) = number of factors), NOT genes x genes.
  # Indexing by nrow(W1) here was the bug -- that's the gene count, which
  # goes far out of bounds against a k x k matrix as soon as k < nrow(W1)
  # (always true in practice), causing "subscript out of bounds".
  matched_sim <- sim[cbind(seq_len(ncol(W1)), assignment)]
  mean(matched_sim)
}

#' Repeat LIGER iNMF n_reps times at a fixed k and score run-to-run
#' factor stability via pairwise Hungarian-matched correlation.
stability_for_k <- function(liger_obj, k, lambda, max_iters, n_reps = 10) {
  message("  Stability search: k = ", k)
  Ws <- vector("list", n_reps)
  for (i in seq_len(n_reps)) {
    tmp <- run_inmf(liger_obj, k, lambda = lambda, max_iters = max_iters, seed = i)
    Ws[[i]] <- get_W(tmp)
  }
  pairwise <- combn(n_reps, 2)
  sims <- apply(pairwise, 2, function(idx) match_factors_stability(Ws[[idx[1]]], Ws[[idx[2]]]))
  mean(sims)
}

#' Grid search over k, returning a data.frame(k, stability).
find_best_k <- function(liger_obj, k_grid, lambda, max_iters, n_reps = 10) {
  scores <- sapply(k_grid, function(k) stability_for_k(liger_obj, k, lambda, max_iters, n_reps))
  data.frame(k = k_grid, stability = scores)
}


# ---------------------------------------------------------------------------
# Output extraction and QC tables (parallels extract_and_save_results()
# in run_spectra.py; produces IDENTICAL file names/schemas so
# plot_diagnostics.R works unchanged.)
# ---------------------------------------------------------------------------

#' Save all LIGER pipeline outputs to out_dir. Mostly matches the Spectra/NMF
#' output schema (cell_factor_scores.csv, factor_gene_programs.csv,
#' top_genes_per_factor.csv, factor_summary.csv,
#' qc_factor_factor_correlation.csv, qc_technical_correlations.csv,
#' run_summary.txt) but factors are generically named (no forced identity),
#' and qc_signature_score_correlation.csv is replaced by the many-to-many
#' factor_signature_correlations.csv (see compute_factor_signature_correlations()).
#'
#' @param liger_obj     Post run_inmf() liger object.
#' @param signatures    Named list of gene vectors.
#' @param counts_mat    Genes x cells raw counts (for signature-score QC;
#'                       pre-scaling but post all filtering).
#' @param cell_meta     Full cell metadata data.frame (for technical QC).
#' @param out_dir       Output directory.
#' @param n_top_genes   Top N genes per factor to report.
#' @param params        Named list of run parameters for run_summary.txt.
#' @param scale_factor  Library-size scale factor used ONLY to build a
#'                       log-normalized matrix for the signature-score QC
#'                       table (LIGER's own model is trained on its native
#'                       normalize()/scaleNotCenter() output, unaffected).
#' @param factor_prefix  Label prefix for generic factor names (default
#'                        "Factor"; pass the --stratify_col value when
#'                        looping per group, e.g. "Alpha" -> "Alpha_factor1").
#' @param celltype_label  If set, restricts factor<->signature matching
#'                        (factor_signature_correlations.csv and
#'                        factor_summary.csv's overlap_coef) to curated
#'                        states whose NAME matches this cell type (see
#'                        filter_signatures_by_celltype()). NULL (default):
#'                        no restriction, compare against all signatures --
#'                        appropriate for a flat/whole-population run.
#' @param blacklist       Optional named list of gene vectors from
#'                        load_signatures() representing technical/QC "bad
#'                        cell" signatures (e.g. dissociation stress, ambient
#'                        RNA). NULL (default): skip
#'                        qc_blacklist_correlations.csv. Never restricted by
#'                        celltype_label -- technical artifacts aren't cell
#'                        type specific, so every factor is always compared
#'                        against every blacklist entry regardless of
#'                        --stratify_col.
#' @param technical_vars  Optional character vector of cell_meta column names
#'                        (see read_var_list()/--technical_vars_file) to
#'                        restrict qc_technical_correlations.csv to. NULL
#'                        (default): auto-detect and test every usable
#'                        numeric metadata column, as before.
#' @param blacklist_identity_pattern Regex (case-insensitive) identifying
#'                        which `blacklist` entries are cell-type identity or
#'                        lineage marker sets rather than true technical/QC
#'                        artifact signatures. A factor is never flagged
#'                        against an identity/lineage set that matches its
#'                        OWN identity -- for LIGER, "own identity" is each
#'                        factor's best-matching curated state (top rank in
#'                        factor_signature_correlations.csv), since LIGER
#'                        factors don't have forced 1:1 names. Default
#'                        "identity|lineage".
#' @param blacklist_celltypes_key Description field name (e.g.
#'                        "celltypes=alpha,beta,delta") an identity/lineage
#'                        blacklist entry can use to explicitly declare which
#'                        cell type(s) it covers -- recommended for any entry
#'                        covering more than one cell type. Falls back to
#'                        fuzzy name/description matching for entries without
#'                        this field. Default "celltypes".
#' @param curated_celltype_key Description field name (e.g.
#'                        "cell_type=hepatocyte") each entry in `signatures`
#'                        (the curated-state GMT) must use to declare its own
#'                        cell type, so factors can be checked for
#'                        enrichment in OTHER cell types' curated states --
#'                        a strong match suggests contamination (ambient
#'                        RNA, doublets), not real biology. "Own identity"
#'                        here is the same best-matching curated state used
#'                        for blacklist exclusion above. No fuzzy-matching
#'                        fallback: states missing this field are excluded
#'                        from the check. Default "cell_type".
#' @param contamination_thresh Correlation (gene-loading OR cell-score)
#'                        above which a factor's match to an OTHER cell
#'                        type's curated state is flagged as possible
#'                        contamination. Default 0.5.
#' @param identity_key    Description field name each entry in `signatures`
#'                        can use to declare itself a shared/non-identity
#'                        program (e.g. ER stress, hypoxia, cell cycle) via
#'                        `identity=false`, excluding it as a cross-cell-type
#'                        contamination target for EVERY factor. No field,
#'                        or any value other than false/0/no
#'                        (case-insensitive), means identity=true (no change
#'                        from prior behavior). Default "identity".
#' @param technical_exclude_pattern Optional regex (case-insensitive) matched
#'                        against metadata column names; matching columns
#'                        are excluded from qc_technical_correlations.csv
#'                        entirely -- e.g. disease/condition covariates that
#'                        aren't technical confounds. NULL (default): no
#'                        exclusion.
save_liger_results <- function(liger_obj, signatures, counts_mat, cell_meta,
                               out_dir, n_top_genes = 50, params = list(),
                               scale_factor = 10000, factor_prefix = "Factor",
                               celltype_label = NULL, blacklist = NULL,
                               technical_vars = NULL,
                               blacklist_identity_pattern = "identity|lineage",
                               blacklist_celltypes_key = "celltypes",
                               curated_celltype_key = "cell_type",
                               contamination_thresh = 0.5,
                               identity_key = "identity",
                               technical_exclude_pattern = NULL) {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  W <- get_W(liger_obj)                              # genes x k
  cell_scores_mat <- get_liger_cell_scores(liger_obj, original_ids = colnames(counts_mat)) # cells x k

  factor_names <- generic_factor_names(ncol(W), prefix = factor_prefix)
  colnames(W) <- factor_names
  colnames(cell_scores_mat) <- factor_names

  # Align cell score rows to counts_mat columns where possible
  common_cells <- intersect(rownames(cell_scores_mat), colnames(counts_mat))

  # --- cell_factor_scores.csv (no background factor in LIGER; all real) ---
  cell_scores_df <- as.data.frame(cell_scores_mat)
  cell_scores_df <- cbind(cell_id = rownames(cell_scores_mat), cell_scores_df)
  write.csv(cell_scores_df, file.path(out_dir, "cell_factor_scores.csv"),
            row.names = FALSE, quote = FALSE)
  message("Cell scores written: ", file.path(out_dir, "cell_factor_scores.csv"))

  # --- factor_gene_programs.csv (genes x factors) ---
  gene_programs_df <- as.data.frame(W)
  gene_programs_df <- cbind(gene = rownames(W), gene_programs_df)
  write.csv(gene_programs_df, file.path(out_dir, "factor_gene_programs.csv"),
            row.names = FALSE, quote = FALSE)
  message("Gene programs written: ", file.path(out_dir, "factor_gene_programs.csv"))

  # --- top_genes_per_factor.csv ---
  top_genes_list <- lapply(factor_names, function(fct) {
    ord <- order(W[, fct], decreasing = TRUE)
    top_n <- head(ord, n_top_genes)
    data.frame(factor = fct, rank = seq_along(top_n),
              gene = rownames(W)[top_n], loading = W[top_n, fct],
              stringsAsFactors = FALSE)
  })
  top_genes_df <- do.call(rbind, top_genes_list)
  write.csv(top_genes_df, file.path(out_dir, "top_genes_per_factor.csv"),
            row.names = FALSE, quote = FALSE)
  message("Top genes written: ", file.path(out_dir, "top_genes_per_factor.csv"))

  # --- factor x curated-state correlation table (computed once, used by
  # both factor_summary.csv's overlap_coef and factor_signature_correlations.csv) ---
  # When celltype_label is set (per-stratum runs), restrict to only the
  # curated states whose NAME matches this cell type -- comparing an Alpha
  # stratum's factors against ductal/macrophage/etc. states is not useful.
  matched_signatures <- if (!is.null(celltype_label)) {
    filter_signatures_by_celltype(signatures, celltype_label)
  } else {
    signatures
  }
  lognorm_mat <- quick_lognorm_for_ranking(counts_mat, scale_factor = scale_factor)
  sig_corr_table <- tryCatch(
    compute_factor_signature_correlations(W, cell_scores_mat, matched_signatures, lognorm_mat),
    error = function(e) {
      message("Could not compute factor-signature correlations: ", e$message)
      NULL
    }
  )
  # Each factor's own best gene-loading match to any curated state (not a
  # unique/exclusive assignment -- just this factor's max, for the activity
  # overview page).
  best_gene_loading_by_factor <- if (!is.null(sig_corr_table)) {
    setNames(
      sapply(factor_names, function(fct) max(sig_corr_table$gene_loading_corr[sig_corr_table$factor == fct], na.rm = TRUE)),
      factor_names
    )
  } else {
    setNames(rep(NA_real_, length(factor_names)), factor_names)
  }

  # --- factor_summary.csv ---
  # mean_cell_score / max_gene_loading mirror Spectra's activity checks.
  # overlap_coef = this factor's OWN best gene-loading correlation against
  # any curated state (see compute_factor_signature_correlations() for the
  # full many-to-many picture) -- NOT a forced/unique 1:1 assignment.
  # B_diag is NA -- not applicable to LIGER (no graph prior); plot_diagnostics.R
  # gracefully skips it.
  summary_rows <- lapply(factor_names, function(fct) {
    mean_score  <- mean(cell_scores_mat[, fct])
    max_loading <- max(W[, fct])
    olap        <- best_gene_loading_by_factor[[fct]]
    inactive    <- (mean_score < 1e-4) || (max_loading < 1e-4)
    data.frame(
      factor = fct,
      is_background = FALSE,   # LIGER has no background factor
      mean_cell_score = mean_score,
      max_gene_loading = max_loading,
      B_diag = NA_real_,
      overlap_coef = ifelse(is.na(olap), NA_real_, olap),
      flag_inactive = inactive,
      stringsAsFactors = FALSE
    )
  })
  factor_summary_df <- do.call(rbind, summary_rows)
  write.csv(factor_summary_df, file.path(out_dir, "factor_summary.csv"),
            row.names = FALSE, quote = FALSE)
  message("Factor summary written: ", file.path(out_dir, "factor_summary.csv"))

  inactive_factors <- factor_summary_df$factor[factor_summary_df$flag_inactive]
  if (length(inactive_factors) > 0) {
    message("Potentially inactive factors: ", paste(inactive_factors, collapse = ", "))
  }

  # --- qc_factor_factor_correlation.csv ---
  # Spearman (not Pearson): rank-based, so a few outlier cells with extreme
  # scores don't dominate the redundancy call -- matches summarize_factors.R's
  # --redundancy_thresh, which is checked against this file's values directly.
  tryCatch({
    ff_corr <- cor(cell_scores_mat[common_cells, , drop = FALSE], method = "spearman")
    ff_corr_df <- as.data.frame(ff_corr)
    ff_corr_df <- cbind(" " = rownames(ff_corr), ff_corr_df)
    write.csv(ff_corr_df, file.path(out_dir, "qc_factor_factor_correlation.csv"),
              row.names = FALSE, quote = FALSE)
    message("Factor-factor correlation written: ",
            file.path(out_dir, "qc_factor_factor_correlation.csv"))

    ff_off <- ff_corr
    diag(ff_off) <- 0
    if (any(abs(ff_off) > 0.8)) {
      hi <- which(abs(ff_off) > 0.8, arr.ind = TRUE)
      hi <- hi[hi[, 1] < hi[, 2], , drop = FALSE]
      if (nrow(hi) > 0) {
        pairs <- apply(hi, 1, function(ix)
          paste0(factor_names[ix[1]], " & ", factor_names[ix[2]]))
        message("Highly correlated factor pairs (Spearman |r|>0.8): ", paste(pairs, collapse = "; "))
      }
    }
  }, error = function(e) message("Could not compute factor-factor correlation: ", e$message))

  # --- factor_signature_correlations.csv ---
  # Many-to-many report: every factor x every curated state, both by gene
  # loading and by cell-score-vs-signature-score correlation. This is the
  # deliverable for "which curated states does each (generically-named)
  # factor correlate most strongly with" -- see rank_for_factor==1 for each
  # factor's best match(es), or rank_for_state==1 for each state's.
  if (!is.null(sig_corr_table)) {
    write.csv(sig_corr_table, file.path(out_dir, "factor_signature_correlations.csv"),
              row.names = FALSE, quote = FALSE)
    message("Factor x signature correlations written: ",
            file.path(out_dir, "factor_signature_correlations.csv"))

    best_per_factor <- sig_corr_table[sig_corr_table$rank_for_factor == 1, ]
    for (i in seq_len(nrow(best_per_factor))) {
      message(sprintf("  %s  ->  best match: %s  (gene_loading_r=%.2f, cellscore_spearman_r=%s)",
                      best_per_factor$factor[i], best_per_factor$state[i],
                      best_per_factor$gene_loading_corr[i],
                      ifelse(is.na(best_per_factor$cellscore_spearman_r[i]), "NA",
                             sprintf("%.2f", best_per_factor$cellscore_spearman_r[i]))))
    }
  }

  # --- qc_blacklist_correlations.csv (optional) ---
  # Same many-to-many logic as factor_signature_correlations.csv above, but
  # against technical/QC "bad cell" signatures instead of curated states,
  # and deliberately NEVER restricted by celltype_label -- a dissociation-
  # stress or ambient-RNA signature is not cell-type-specific, so every
  # factor is compared against every blacklist entry regardless of
  # --stratify_col. EXCEPTION: identity/lineage blacklist entries (per
  # blacklist_identity_pattern) are excluded from a factor's own comparison
  # when they token-match that factor's "own identity" -- since LIGER
  # factors are generically named (Factor1, Factor2, ...), own identity here
  # is each factor's best-matching curated state (rank_for_factor==1 in
  # sig_corr_table above), not the factor's own name.
  if (!is.null(blacklist) && length(blacklist) > 0) {
    tryCatch({
      own_identity <- if (!is.null(sig_corr_table)) {
        best <- sig_corr_table[sig_corr_table$rank_for_factor == 1, ]
        setNames(best$state, best$factor)
      } else {
        setNames(rep(NA_character_, length(factor_names)), factor_names)
      }
      exclude_map <- build_blacklist_exclude_map(blacklist, own_identity,
                                                  pattern = blacklist_identity_pattern,
                                                  celltypes_key = blacklist_celltypes_key)
      bl_df <- compute_factor_signature_correlations(
        W, cell_scores_mat, blacklist, lognorm_mat,
        signature_label = "blacklist_signature", exclude_map = exclude_map
      )
      write.csv(bl_df, file.path(out_dir, "qc_blacklist_correlations.csv"),
                row.names = FALSE, quote = FALSE)
      message("Blacklist correlations written: ",
              file.path(out_dir, "qc_blacklist_correlations.csv"))
      best_bl_per_factor <- bl_df[bl_df$rank_for_factor == 1, ]
      flagged <- best_bl_per_factor$factor[!is.na(best_bl_per_factor$cellscore_spearman_r) &
                                           best_bl_per_factor$cellscore_spearman_r > 0.3]
      if (length(flagged) > 0) {
        message("Factors with a possible blacklist/technical-artifact match (cellscore Spearman r>0.3): ",
                paste(flagged, collapse = ", "))
      }
    }, error = function(e) message("Could not compute blacklist correlations: ", e$message))
  }

  # --- qc_crosscelltype_correlations.csv ---
  # Every factor is compared against every curated state belonging to a
  # DIFFERENT cell type from its own -- per the curated-state GMT's
  # `cell_type=` field (see build_celltype_exclude_map() in nmf_utils.R) --
  # as a contamination check (ambient RNA, doublets, imperfect
  # stratification). "Own identity" is the same best-matching curated state
  # (rank_for_factor==1) used for blacklist exclusion above. Unlike
  # factor_signature_correlations.csv or qc_blacklist_correlations.csv, this
  # DOES count toward n_flags/overall_verdict in summarize_factors.R.
  tryCatch({
    own_identity_ct <- if (!is.null(sig_corr_table)) {
      best <- sig_corr_table[sig_corr_table$rank_for_factor == 1, ]
      setNames(best$state, best$factor)
    } else {
      setNames(rep(NA_character_, length(factor_names)), factor_names)
    }
    ct_map <- build_celltype_exclude_map(signatures, own_identity_ct, celltype_key = curated_celltype_key,
                                         identity_key = identity_key)
    ct_df <- compute_factor_signature_correlations(
      W, cell_scores_mat, signatures, lognorm_mat,
      signature_label = "other_state", exclude_map = ct_map$exclude_map
    )
    if (!is.null(ct_df) && nrow(ct_df) > 0) {
      ct_df$other_cell_type <- sapply(ct_df$other_state, function(s)
        paste(ct_map$state_celltypes[[s]], collapse = ","))
      write.csv(ct_df, file.path(out_dir, "qc_crosscelltype_correlations.csv"),
                row.names = FALSE, quote = FALSE)
      message("Cross-cell-type contamination correlations written: ",
              file.path(out_dir, "qc_crosscelltype_correlations.csv"))
      best_per_factor <- ct_df[ct_df$rank_for_factor == 1, ]
      flagged <- best_per_factor$factor[
        (!is.na(best_per_factor$gene_loading_corr) & best_per_factor$gene_loading_corr > contamination_thresh) |
        (!is.na(best_per_factor$cellscore_spearman_r) & best_per_factor$cellscore_spearman_r > contamination_thresh)
      ]
      if (length(flagged) > 0) {
        message(sprintf("Factors with a possible cross-cell-type contamination match (>%.2f): %s",
                        contamination_thresh, paste(flagged, collapse = ", ")))
      }
    }
  }, error = function(e) message("Could not compute cross-cell-type contamination correlations: ", e$message))

  # --- qc_technical_correlations.csv ---
  # By default, tests every numeric metadata column. If `technical_vars` is
  # supplied (see --technical_vars_file), restrict to just those columns.
  tryCatch({
    is_numeric_safe <- function(x) {
      xn <- suppressWarnings(as.numeric(as.character(x)))
      v <- xn[!is.na(xn)]
      length(v) >= 10 && sd(v) > 0 && length(unique(v)) >= 3
    }
    candidate_cols <- if (!is.null(technical_vars)) {
      missing_vars <- setdiff(technical_vars, colnames(cell_meta))
      if (length(missing_vars) > 0) {
        message("technical_vars not found in metadata, skipping: ", paste(missing_vars, collapse = ", "))
      }
      intersect(technical_vars, colnames(cell_meta))
    } else {
      colnames(cell_meta)
    }
    numeric_cols <- candidate_cols[sapply(cell_meta[candidate_cols], is_numeric_safe)]
    if (!is.null(technical_vars)) {
      non_numeric <- setdiff(candidate_cols, numeric_cols)
      if (length(non_numeric) > 0) {
        message("technical_vars present but not usable as numeric (constant, too few values, or non-numeric), skipping: ",
                paste(non_numeric, collapse = ", "))
      }
    }
    if (!is.null(technical_exclude_pattern) && nchar(technical_exclude_pattern) > 0) {
      excluded_by_pattern <- numeric_cols[grepl(technical_exclude_pattern, numeric_cols,
                                                ignore.case = TRUE, perl = TRUE)]
      if (length(excluded_by_pattern) > 0) {
        message("technical_exclude_pattern matched -- excluding from technical-confound check ",
                "(not technical, e.g. disease/condition covariates): ",
                paste(excluded_by_pattern, collapse = ", "))
        numeric_cols <- setdiff(numeric_cols, excluded_by_pattern)
      }
    }

    if (length(numeric_cols) == 0) {
      message("No usable numeric metadata columns found for technical correlations.")
    } else {
      message(sprintf("Technical correlations: %d numeric metadata columns.", length(numeric_cols)))
      sanitize <- function(x) gsub("[^A-Za-z0-9]", "_", x)

      tech_rows <- lapply(factor_names, function(fct) {
        row <- list(factor = fct)
        fs <- cell_scores_mat[common_cells, fct]
        for (col in numeric_cols) {
          cov <- suppressWarnings(as.numeric(as.character(cell_meta[common_cells, col])))
          mask <- !is.na(cov)
          if (sum(mask) < 10) next
          pear <- suppressWarnings(cor.test(fs[mask], cov[mask], method = "pearson"))
          spear <- suppressWarnings(cor.test(fs[mask], cov[mask], method = "spearman", exact = FALSE))
          key <- sanitize(col)
          row[[paste0(key, "_pearson_r")]]  <- round(unname(pear$estimate), 4)
          row[[paste0(key, "_pearson_p")]]  <- pear$p.value
          row[[paste0(key, "_spearman_r")]] <- round(unname(spear$estimate), 4)
          row[[paste0(key, "_spearman_p")]] <- spear$p.value
        }
        as.data.frame(row, stringsAsFactors = FALSE)
      })
      tech_df <- do.call(rbind, tech_rows)
      write.csv(tech_df, file.path(out_dir, "qc_technical_correlations.csv"),
                row.names = FALSE, quote = FALSE)
      message("Technical correlations written: ",
              file.path(out_dir, "qc_technical_correlations.csv"))
    }
  }, error = function(e) message("Could not compute technical correlations: ", e$message))

  # --- run_summary.txt ---
  summary_lines <- c(
    paste("LIGER iNMF run completed:", Sys.time()),
    paste("n_factors (k):", ncol(W)),
    paste("n_genes:", nrow(W)),
    paste("n_cells:", nrow(cell_scores_mat)),
    "",
    "NOTE: LIGER has no background factor (unlike Spectra). Factors are",
    "      generically named (not forced to match a curated state -- see",
    "      factor_signature_correlations.csv for the full factor x state",
    "      correlation report, both by gene loading and by cell-score).",
    if (!is.null(celltype_label))
      sprintf("      celltype_label='%s': matching was restricted to curated states whose name matched this cell type.",
              celltype_label)
    else
      "      celltype_label not set: matched against ALL curated states (no cell-type restriction).",
    if (!is.null(blacklist) && length(blacklist) > 0)
      sprintf("      blacklist QC: %d technical/artifact signature(s) compared against every factor -- see qc_blacklist_correlations.csv.",
              length(blacklist))
    else
      "      blacklist QC not requested (no --blacklist_gmt).",
    ""
  )
  if (length(params) > 0) {
    summary_lines <- c(summary_lines, "Parameters:",
                       paste(names(params), params, sep = " = "))
  }
  writeLines(summary_lines, file.path(out_dir, "run_summary.txt"))
  message("Run summary written: ", file.path(out_dir, "run_summary.txt"))

  invisible(NULL)
}


# ---------------------------------------------------------------------------
# h5ad input support (alternative to a Seurat .rds)
# ---------------------------------------------------------------------------
# An h5ad is read into a plain list of class "h5ad_data" (counts = genes x
# cells, meta = obs). filter_cells() (nmf_utils.R) and extract_counts_matrix()
# (above) accept it in place of a Seurat object; the helpers below cover the
# remaining Seurat touchpoints (@meta.data, [, cells]) in run_liger_nmf.R.

#' Read an .h5ad into an "h5ad_data" list (genes x cells counts + obs).
#'
#' @param path   Path to .h5ad file.
#' @param layer  Optional entry of adata$layers to use INSTEAD of adata$X
#'               (e.g. "counts" if X holds normalized data). NULL = adata$X.
#' @return list(counts = genes x cells dgCMatrix, meta = adata$obs), class "h5ad_data".
read_h5ad_matrix <- function(path, layer = NULL) {
  suppressPackageStartupMessages(library(anndata))
  adata <- anndata::read_h5ad(path)
  X <- adata$X
  if (!is.null(layer)) {
    if (!layer %in% names(adata$layers)) {
      stop("--layer '", layer, "' not found in h5ad layers (available: ",
           paste(names(adata$layers), collapse = ", "), ")", call. = FALSE)
    }
    X <- adata$layers[[layer]]
  }
  # anndata stores cells x genes; LIGER/Seurat convention is genes x cells.
  counts <- Matrix::t(as(X, "CsparseMatrix"))
  rownames(counts) <- rownames(adata$var)
  colnames(counts) <- rownames(adata$obs)
  if (any(counts < 0)) {
    stop("Expression matrix contains negative values. LIGER requires raw ",
         "counts -- check --layer / the h5ad's X matrix.", call. = FALSE)
  }
  message(sprintf("Loaded h5ad: %d genes x %d cells", nrow(counts), ncol(counts)))
  structure(list(counts = counts, meta = as.data.frame(adata$obs)), class = "h5ad_data")
}

#' Cell metadata of a Seurat or "h5ad_data" object.
get_cell_meta <- function(obj) {
  if (inherits(obj, "h5ad_data")) obj$meta else obj@meta.data
}

#' Subset a Seurat or "h5ad_data" object to cells (logical mask or names).
subset_cells <- function(obj, cells) {
  if (inherits(obj, "h5ad_data")) {
    obj$counts <- obj$counts[, cells, drop = FALSE]
    obj$meta   <- obj$meta[colnames(obj$counts), , drop = FALSE]
    return(obj)
  }
  obj[, cells]
}
