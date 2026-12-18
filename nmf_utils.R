# nmf_utils.R
# Utility functions for curated-state-guided NMF pipeline
# -------------------------------------------------------
#
# Shared by run_curated_nmf.R (NMF pipeline) AND run_liger_nmf.R (LIGER
# pipeline) for preprocessing (load_signatures, filter_cells,
# exclude_unwanted_genes, select_hvg, subsample_cells). Only
# run_guided_nmf()/extract_nmf_results()/save_nmf_results() below actually
# use the NMF package, and they already call it via NMF::-qualified
# references -- so it is NOT loaded here. run_curated_nmf.R loads it itself
# before sourcing this file. Do not add a top-level library(NMF) here: it
# would force the LIGER pipeline's Docker image (which never installs NMF)
# to fail at source() time even though it never calls those functions.

suppressPackageStartupMessages({
  library(Matrix)
})


# ---------------------------------------------------------------------------
# Signature loading
# ---------------------------------------------------------------------------

#' Load gene signatures from a GMT file.
#'
#' Each row has three fields separated by tabs:
#'   name <TAB> description <TAB> gene1,gene2,gene3,...
#'
#' The description field is stored as an attribute but not used in NMF.
#' Lines beginning with '#' are treated as comments and skipped.
#'
#' @param path  Path to .gmt file.
#' @return Named list of character vectors: list(state_A = c("GeneA", ...), ...)
#'         Attribute 'descriptions' holds the per-state description strings.
load_signatures <- function(path) {
  lines <- readLines(path)
  lines <- lines[!grepl("^#", lines) & nchar(trimws(lines)) > 0]

  if (length(lines) == 0) stop("No valid entries found in: ", path)

  sigs  <- vector("list", length(lines))
  descs <- character(length(lines))

  for (i in seq_along(lines)) {
    parts <- strsplit(lines[i], "\t")[[1]]
    if (length(parts) < 3) {
      warning(sprintf("Line %d has fewer than 3 tab-delimited fields — skipping: %s",
                      i, lines[i]))
      next
    }
    name  <- trimws(parts[1])
    desc  <- trimws(parts[2])
    # Genes: everything after the description field, comma-separated
    gene_str <- paste(parts[-(1:2)], collapse = ",")
    genes    <- unique(trimws(strsplit(gene_str, ",")[[1]]))
    genes    <- genes[nchar(genes) > 0]

    sigs[[i]]  <- genes
    descs[[i]] <- desc
    names(sigs)[i]  <- name
    names(descs)[i] <- name
  }

  # Drop NULLs from skipped lines
  sigs  <- sigs[!sapply(sigs, is.null)]
  descs <- descs[names(sigs)]

  if (length(sigs) == 0) stop("No valid gene signatures parsed from: ", path)

  attr(sigs, "descriptions") <- descs
  message(sprintf("Loaded %d cell states from GMT: %s",
                  length(sigs), paste(names(sigs), collapse = ", ")))
  sigs
}


#' Read a plain-text list of variable (metadata column) names, one per line.
#'
#' Used by --technical_vars_file (all three pipelines) to restrict
#' qc_technical_correlations.csv to a specific set of metadata columns
#' instead of auto-detecting every numeric column in cell_meta/adata.obs.
#' Blank lines and lines starting with '#' are skipped, mirroring the
#' comment convention used elsewhere in this repo (e.g. load_signatures()).
#'
#' @param path  Path to a text file, one variable name per line.
#' @return Character vector of variable names (trimmed, deduplicated,
#'         order preserved).
read_var_list <- function(path) {
  lines <- readLines(path)
  lines <- trimws(lines)
  lines <- lines[nchar(lines) > 0 & !grepl("^#", lines)]
  vars <- unique(lines)
  if (length(vars) == 0) stop("No variable names found in: ", path)
  message(sprintf("Loaded %d technical variable name(s) from %s: %s",
                  length(vars), path, paste(vars, collapse = ", ")))
  vars
}


# ---------------------------------------------------------------------------
# Cell filtering and subsampling
# ---------------------------------------------------------------------------

#' Filter cells in a Seurat object by QC metrics.
#'
#' Applied after any metadata-based cell subset (--subset_col/--subset_val)
#' and before expression matrix extraction. Subsampling is handled separately
#' (after HVG selection) via subsample_cells().
#'
#' @param seurat_obj   A Seurat object, or an "h5ad_data" list (see
#'                     read_h5ad_matrix() in nmf_liger_utils.R).
#' @param min_umi      Minimum UMI count per cell (NULL = no lower bound).
#' @param max_umi      Maximum UMI count per cell (NULL = no upper bound).
#' @param max_mito     Maximum percent mitochondrial reads, 0–100 (NULL = no filter).
#' @param umi_col      Metadata column for UMI counts [default: "nCount_RNA"].
#' @param mito_col     Metadata column for mito percent [default: "percent.mt"].
#' @return QC-filtered Seurat object.
filter_cells <- function(seurat_obj,
                         min_umi  = NULL,
                         max_umi  = NULL,
                         max_mito = NULL,
                         umi_col  = "nCount_RNA",
                         mito_col = "percent.mt") {
  is_h5ad <- inherits(seurat_obj, "h5ad_data")
  meta    <- if (is_h5ad) seurat_obj$meta else seurat_obj@meta.data
  keep    <- rep(TRUE, nrow(meta))
  n_start <- sum(keep)

  # UMI filters
  if (!is.null(min_umi) || !is.null(max_umi)) {
    if (!umi_col %in% colnames(meta)) {
      stop("UMI column '", umi_col, "' not found in Seurat metadata. ",
           "Use --umi_col to specify the correct column name.", call. = FALSE)
    }
    umi <- meta[[umi_col]]
    if (!is.null(min_umi)) {
      failed <- !is.na(umi) & umi < min_umi
      message(sprintf("  min_umi=%g: removing %d cells", min_umi, sum(failed & keep)))
      keep <- keep & !failed
    }
    if (!is.null(max_umi)) {
      failed <- !is.na(umi) & umi > max_umi
      message(sprintf("  max_umi=%g: removing %d cells", max_umi, sum(failed & keep)))
      keep <- keep & !failed
    }
  }

  # Mito filter
  if (!is.null(max_mito)) {
    if (!mito_col %in% colnames(meta)) {
      stop("Mito column '", mito_col, "' not found in Seurat metadata. ",
           "Use --mito_col to specify the correct column name.", call. = FALSE)
    }
    mito <- meta[[mito_col]]
    failed <- !is.na(mito) & mito > max_mito
    message(sprintf("  max_mito=%.1f%%: removing %d cells", max_mito, sum(failed & keep)))
    keep <- keep & !failed
  }

  n_kept <- sum(keep)
  message(sprintf("QC filtering: %d -> %d cells retained (removed %d)",
                  n_start, n_kept, n_start - n_kept))
  if (is_h5ad) {
    seurat_obj$counts <- seurat_obj$counts[, keep, drop = FALSE]
    seurat_obj$meta   <- meta[keep, , drop = FALSE]
    return(seurat_obj)
  }
  seurat_obj[, keep]
}


#' Subsample columns of a genes x cells expression matrix.
#'
#' Called after HVG selection so that variability is estimated on the full
#' QC-filtered cell population before downsampling.
#'
#' @param mat       Genes x cells matrix.
#' @param max_cells Target number of cells. No-op if ncol(mat) <= max_cells.
#' @param seed      RNG seed [default: 42].
#' @return Matrix with at most max_cells columns.
subsample_cells <- function(mat, max_cells, seed = 42) {
  if (ncol(mat) <= max_cells) return(mat)
  set.seed(seed)
  idx <- sort(sample(ncol(mat), size = max_cells, replace = FALSE))
  message(sprintf("Subsampled to %d cells (from %d)", max_cells, ncol(mat)))
  mat[, idx, drop = FALSE]
}


# ---------------------------------------------------------------------------
# Expression matrix extraction
# ---------------------------------------------------------------------------

#' Extract a genes x cells expression matrix from a Seurat object and
#' apply log normalization.
#'
#' Raw counts are normalized to counts-per-`scale_factor` then log1p-
#' transformed: log1p(counts / colSums(counts) * scale_factor).
#' This matches Seurat's LogNormalize method and produces non-negative
#' values suitable for NMF.
#'
#' @param seurat_obj    A Seurat object.
#' @param assay         Assay to use (default "RNA").
#' @param layer         Layer/slot to extract: "counts" (default), "data", or
#'                      "scale.data". Use "counts" to trigger normalization.
#' @param log_normalize Apply log normalization to extracted counts (default TRUE).
#'                      Set FALSE if layer="data" and data are already normalized.
#' @param scale_factor  Library-size scale factor for normalization (default 10000).
#' @param min_cells     Minimum cells a gene must be detected in (default 10).
#' @param min_genes     Minimum genes a cell must express (default 200).
#' @return A dense numeric matrix, genes x cells, all values >= 0.
extract_expression <- function(seurat_obj,
                               assay         = "RNA",
                               layer         = "counts",
                               log_normalize = TRUE,
                               scale_factor  = 10000,
                               min_cells     = 10,
                               min_genes     = 200) {
  # GetAssayData works for both Seurat v4 and v5.
  # v5 renamed the parameter from slot= to layer=; try layer= first,
  # fall back to slot= for v4.
  mat <- tryCatch(
    Seurat::GetAssayData(seurat_obj, assay = assay, layer = layer),
    error = function(e)
      Seurat::GetAssayData(seurat_obj, assay = assay, slot = layer)
  )

  if (any(mat < 0)) {
    stop("Expression matrix contains negative values. ",
         "Use layer='counts' or layer='data'.", call. = FALSE)
  }

  # Basic QC filters (applied before normalization for efficiency)
  gene_mask <- Matrix::rowSums(mat > 0) >= min_cells
  cell_mask <- Matrix::colSums(mat > 0) >= min_genes
  mat <- mat[gene_mask, cell_mask]

  message(sprintf("Expression matrix: %d genes x %d cells (assay=%s, layer=%s)",
                  nrow(mat), ncol(mat), assay, layer))

  # Log normalization: log1p(counts / lib_size * scale_factor)
  if (log_normalize) {
    lib_sizes <- Matrix::colSums(mat)
    zero_libs <- sum(lib_sizes == 0)
    if (zero_libs > 0) {
      warning(sprintf("%d cells have zero total counts and will produce NaN after normalization.",
                      zero_libs))
    }
    # Scale each cell then log1p; convert to dense matrix for NMF
    mat <- Matrix::t(Matrix::t(mat) / lib_sizes) * scale_factor
    mat <- log1p(as.matrix(mat))
    message(sprintf("Log normalization applied (scale_factor=%g)", scale_factor))
  } else {
    mat <- as.matrix(mat)
  }

  mat
}


# ---------------------------------------------------------------------------
# Gene exclusion (MT / ribosomal)
# ---------------------------------------------------------------------------

#' Remove mitochondrial and ribosomal genes from an expression matrix.
#'
#' Patterns used (case-insensitive to handle human MT- and mouse mt-):
#'   Mitochondrial : ^MT-
#'   Ribosomal     : ^RPL, ^RPS, ^MRPL, ^MRPS
#'
#' Any signature genes that match these patterns are also removed from
#' the expression matrix; a warning is issued so the user is aware.
#'
#' @param mat          Genes x cells matrix.
#' @param signatures   Named list of gene vectors (used only for warning).
#' @param filter_mt    Remove mitochondrial genes (default TRUE).
#' @param filter_ribo  Remove ribosomal genes (default TRUE).
#' @return Filtered matrix with excluded genes removed.
exclude_unwanted_genes <- function(mat,
                                   signatures  = NULL,
                                   filter_mt   = TRUE,
                                   filter_ribo = TRUE) {
  genes   <- rownames(mat)
  exclude <- rep(FALSE, length(genes))

  if (filter_mt) {
    mt_mask  <- grepl("^MT-", genes, ignore.case = TRUE)
    message(sprintf("  Mitochondrial genes removed: %d", sum(mt_mask)))
    exclude  <- exclude | mt_mask
  }

  if (filter_ribo) {
    ribo_mask <- grepl("^(RPL|RPS|MRPL|MRPS)", genes, ignore.case = TRUE)
    message(sprintf("  Ribosomal genes removed: %d", sum(ribo_mask)))
    exclude   <- exclude | ribo_mask
  }

  n_removed <- sum(exclude)
  if (n_removed == 0) {
    message("  No MT/ribosomal genes found to remove.")
    return(mat)
  }

  # Warn if any signature genes are being excluded
  if (!is.null(signatures)) {
    sig_genes    <- unique(unlist(signatures))
    removed_sigs <- intersect(sig_genes, genes[exclude])
    if (length(removed_sigs) > 0) {
      warning(sprintf(
        "%d signature gene(s) matched MT/ribosomal patterns and will be excluded: %s",
        length(removed_sigs), paste(removed_sigs, collapse = ", ")
      ))
    }
  }

  message(sprintf("Gene exclusion: %d -> %d genes (removed %d MT/ribosomal)",
                  length(genes), sum(!exclude), n_removed))
  mat[!exclude, , drop = FALSE]
}


# ---------------------------------------------------------------------------
# Highly variable gene selection
# ---------------------------------------------------------------------------

#' Select the top N most variable genes from a log-normalized expression matrix.
#'
#' Variability is measured as per-gene variance across cells. Signature genes
#' are always retained in the output regardless of their variance rank, so the
#' returned gene set is: top_n_by_variance ∪ signature_genes (intersected with
#' genes present in the matrix).
#'
#' @param mat         Genes x cells matrix (log-normalized).
#' @param n_hvg       Number of top variable genes to select.
#' @param signatures  Named list of gene vectors (from load_signatures()).
#'                    Used to ensure signature genes are always retained.
#' @return Character vector of selected gene names.
select_hvg <- function(mat, n_hvg, signatures = NULL) {
  n_genes <- nrow(mat)
  if (n_hvg >= n_genes) {
    message(sprintf("n_hvg (%d) >= total genes (%d) — keeping all genes.",
                    n_hvg, n_genes))
    return(rownames(mat))
  }

  message(sprintf("Computing per-gene variance across %d cells...", ncol(mat)))
  gene_var <- matrixStats::rowVars(mat)

  # Handle missing matrixStats gracefully
  if (is.null(gene_var)) {
    gene_var <- apply(mat, 1, var)
  }

  names(gene_var) <- rownames(mat)
  ranked <- sort(gene_var, decreasing = TRUE)
  hvg <- names(ranked)[seq_len(n_hvg)]

  # Always retain signature genes
  if (!is.null(signatures)) {
    sig_genes <- intersect(unique(unlist(signatures)), rownames(mat))
    added     <- setdiff(sig_genes, hvg)
    if (length(added) > 0) {
      message(sprintf("  Retaining %d signature gene(s) not in top-%d HVGs",
                      length(added), n_hvg))
      hvg <- union(hvg, added)
    }
  }

  n_sig_in_hvg <- if (!is.null(signatures)) {
    length(intersect(unique(unlist(signatures)), hvg))
  } else NA

  message(sprintf("HVG selection: %d genes (top-%d by variance%s)",
                  length(hvg), n_hvg,
                  if (!is.na(n_sig_in_hvg))
                    sprintf(" + %d signature genes added", length(setdiff(
                      intersect(unique(unlist(signatures)), rownames(mat)), names(ranked)[seq_len(n_hvg)]
                    )))
                  else ""))
  hvg
}


# ---------------------------------------------------------------------------
# H matrix initialization
# ---------------------------------------------------------------------------

#' Build an initial H (gene-program) matrix from curated cell state signatures.
#'
#' Each row corresponds to one cell state (factor). Signature genes receive
#' a high weight (1.0 by default); all other genes receive a small baseline
#' (background_val) so the matrix remains strictly positive (required by NMF).
#'
#' The returned matrix has dimensions: n_states x n_genes,
#' where n_genes is the intersection of signature genes and mat_genes,
#' UNLESS restrict_to_sigs = FALSE, in which case all mat_genes are kept.
#'
#' @param signatures      Named list of gene vectors from load_signatures().
#' @param mat_genes       Character vector of genes present in the expression matrix.
#' @param sig_weight      Weight assigned to signature genes (default 1.0).
#' @param background_val  Weight for non-signature genes (default 0.01).
#' @param restrict_to_sigs If TRUE, subset to genes in at least one signature.
#' @return List with:
#'   $H_init  : matrix (n_states x n_genes), the initialization
#'   $genes   : character vector of genes (column names)
build_H_init <- function(signatures,
                         mat_genes,
                         sig_weight       = 1.0,
                         background_val   = 0.01,
                         restrict_to_sigs = FALSE) {
  all_sig_genes <- unique(unlist(signatures))
  common_genes  <- intersect(all_sig_genes, mat_genes)

  if (length(common_genes) == 0) {
    stop("No overlap between signature genes and expression matrix genes. ",
         "Check gene naming conventions (e.g., HGNC symbols vs Ensembl IDs).")
  }

  pct_found <- round(length(common_genes) / length(all_sig_genes) * 100, 1)
  message(sprintf("Gene overlap: %d / %d signature genes found in matrix (%.1f%%)",
                  length(common_genes), length(all_sig_genes), pct_found))

  if (restrict_to_sigs) {
    gene_universe <- common_genes
  } else {
    gene_universe <- mat_genes
  }

  n_states <- length(signatures)
  n_genes  <- length(gene_universe)
  state_names <- names(signatures)

  # Initialize with background
  H <- matrix(background_val, nrow = n_states, ncol = n_genes,
              dimnames = list(state_names, gene_universe))

  # Set signature weights
  for (s in state_names) {
    sig_in_universe <- intersect(signatures[[s]], gene_universe)
    if (length(sig_in_universe) > 0) {
      H[s, sig_in_universe] <- sig_weight
    }
    message(sprintf("  State '%s': %d / %d signature genes in universe",
                    s, length(sig_in_universe), length(signatures[[s]])))
  }

  list(H_init = H, genes = gene_universe)
}


# ---------------------------------------------------------------------------
# NMF runner
# ---------------------------------------------------------------------------

#' Run curated-state-guided NMF.
#'
#' Uses the NMF package with a custom H initialization derived from curated
#' cell state gene signatures. Rank k is automatically set to the number of
#' cell states in the signatures.
#'
#' @param expr_mat    Genes x cells matrix (non-negative).
#' @param H_init      k x genes initialization matrix from build_H_init().
#' @param genes       Genes (columns of H_init / rows of expr_mat to subset to).
#' @param method      NMF algorithm: "brunet", "lee", "nsNMF", etc.
#' @param nrun        Number of random restarts. With nthreads > 1 these run in
#'                    parallel; the best solution (lowest residual) is kept.
#'                    Set nrun=1 for fastest single-solution output.
#' @param maxIter     Maximum iterations.
#' @param seed_H      If TRUE (default), seed H from H_init. If FALSE, only
#'                    use H_init to set rank; W is randomly initialized.
#' @param seed_rng    RNG seed for reproducibility.
#' @param nthreads    Number of parallel threads for multi-run NMF (default 1).
#'                    Values > 1 require the doParallel package.
#' @param verbose     Print iteration number and residual at each step
#'                    (default TRUE). Passed as '.options = "v"' to NMF.
#' @return An NMFfit object.
run_guided_nmf <- function(expr_mat,
                           H_init,
                           genes,
                           method   = "brunet",
                           nrun     = 1,
                           maxIter  = 2000,
                           seed_H   = TRUE,
                           seed_rng = 42,
                           nthreads = 1,
                           verbose  = TRUE) {
  k <- nrow(H_init)

  # Subset expression matrix to gene universe
  genes_present <- intersect(genes, rownames(expr_mat))
  if (length(genes_present) < length(genes)) {
    message(sprintf("Subsetting expression matrix to %d genes present in H_init",
                    length(genes_present)))
  }
  V <- as.matrix(expr_mat[genes_present, ])
  H_sub <- H_init[, genes_present, drop = FALSE]

  # Register parallel backend when nthreads > 1 and nrun > 1.
  # Parallelism distributes NMF runs across cores; the best solution is kept.
  if (nthreads > 1 && nrun > 1) {
    if (!requireNamespace("doParallel", quietly = TRUE)) {
      warning("doParallel not available — falling back to nthreads=1. ",
              "Install doParallel to enable parallelism.")
      nthreads <- 1L
    } else {
      cl <- parallel::makeCluster(nthreads)
      doParallel::registerDoParallel(cl)
      on.exit({ parallel::stopCluster(cl); foreach::registerDoSEQ() }, add = TRUE)
      message(sprintf("Parallel backend registered: %d threads", nthreads))
    }
  }

  # NMF package: V = W * H  where W is genes x k, H is k x cells
  # Our H_init is k x genes — this seeds the W matrix (transposed)
  # We provide it as the seed model's W = t(H_init)
  set.seed(seed_rng)

  # Set maxIter via nmf.options for compatibility across NMF package versions.
  # 'v' option prints iteration number + residual to stdout at every step.
  nmf_opts <- if (verbose) "v" else ""
  old_opts <- NMF::nmf.options(maxIter = maxIter)
  on.exit(NMF::nmf.options(old_opts), add = TRUE)

  if (seed_H) {
    message(sprintf("Running NMF (method=%s, rank=%d, nrun=%d, threads=%d, seeded)...",
                    method, k, nrun, nthreads))
    # Build seed model: W = genes x k, H = k x cells (random init)
    W_seed <- t(H_sub)   # genes x k
    n_cells <- ncol(V)
    H_rand  <- matrix(runif(k * n_cells, min = 0, max = max(V) * 0.1),
                      nrow = k, ncol = n_cells)
    seed_model <- NMF::nmfModel(W = W_seed, H = H_rand)
    fit <- NMF::nmf(V, rank = k, method = method,
                    seed = seed_model, nrun = nrun, .options = nmf_opts)
  } else {
    message(sprintf("Running NMF (method=%s, rank=%d, nrun=%d, threads=%d)...",
                    method, k, nrun, nthreads))
    fit <- NMF::nmf(V, rank = k, method = method,
                    seed = seed_rng, nrun = nrun, .options = nmf_opts)
  }

  message("NMF complete.")
  fit
}


# ---------------------------------------------------------------------------
# Output extraction
# ---------------------------------------------------------------------------

#' Extract cell scores (W matrix) and gene programs (H matrix) from an NMF fit.
#'
#' Returns results in user-friendly orientation:
#'   - cell_scores:    cells x factors  (each cell's loading on each factor)
#'   - gene_programs:  factors x genes  (each factor's gene weights)
#'
#' @param fit        An NMFfit object from run_guided_nmf().
#' @param state_names Character vector of state/factor names.
#' @return List with $cell_scores and $gene_programs data.frames.
extract_nmf_results <- function(fit, state_names) {
  # NMF package: basis(fit) = W = genes x k; coef(fit) = H = k x cells
  W <- NMF::basis(fit)   # genes x k
  H <- NMF::coef(fit)    # k x cells

  k <- ncol(W)
  if (length(state_names) != k) {
    factor_names <- paste0("Factor_", seq_len(k))
    warning("state_names length (", length(state_names), ") != rank (", k,
            "). Using generic factor names.")
  } else {
    factor_names <- state_names
  }

  colnames(W) <- factor_names
  rownames(H) <- factor_names

  # cell_scores: cells x factors
  cell_scores <- as.data.frame(t(H))
  cell_scores <- cbind(cell_id = rownames(cell_scores), cell_scores)

  # gene_programs: genes x factors
  gene_programs <- as.data.frame(W)
  gene_programs <- cbind(gene = rownames(gene_programs), gene_programs)

  list(cell_scores = cell_scores, gene_programs = gene_programs)
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

#' Build a top-genes-per-factor summary data frame.
#'
#' For each factor, returns the top N genes ranked by descending loading weight.
#'
#' @param gene_programs  genes x factors data.frame from extract_nmf_results()
#'                       (first column is "gene", remaining columns are factors).
#' @param n              Number of top genes per factor (default 50).
#' @return Long-format data.frame: factor | rank | gene | loading
top_genes_per_factor <- function(gene_programs, n = 50) {
  factor_cols <- setdiff(colnames(gene_programs), "gene")
  do.call(rbind, lapply(factor_cols, function(fct) {
    ord <- order(gene_programs[[fct]], decreasing = TRUE)
    top_n <- head(ord, n)
    data.frame(
      factor  = fct,
      rank    = seq_along(top_n),
      gene    = gene_programs$gene[top_n],
      loading = gene_programs[[fct]][top_n],
      stringsAsFactors = FALSE
    )
  }))
}


#' Tokenize a free-text cell type / state label for substring matching.
#'
#' Shared building block for filter_signatures_by_celltype() (LIGER curated-
#' state restriction) and build_blacklist_exclude_map() (identity/lineage
#' blacklist exclusion, all three pipelines). Lowercases, splits on
#' non-alphanumeric characters, and drops common filler words that would
#' otherwise over-match (e.g. "cell", "active").
#'
#' @param label Free-text label, e.g. "Active Stellate" or "pancreas_alpha_cell".
#' @return Character vector of lowercase tokens.
celltype_tokens <- function(label) {
  stopwords <- c("cell", "cells", "type", "positive", "negative",
                "active", "activated", "quiescent", "the", "and", "of", "or")
  tokens <- tolower(strsplit(as.character(label), "[^A-Za-z0-9]+")[[1]])
  tokens <- tokens[nchar(tokens) > 0]
  meaningful <- tokens[!(tokens %in% stopwords)]
  if (length(meaningful) > 0) tokens <- meaningful   # else: all tokens were stopwords -- keep them all rather than match nothing
  tokens
}

#' Does a single signature/state NAME match a cell type label, by
#' case-insensitive substring token matching?
#'
#' @param name           A signature/state name, e.g. "pancreas_alpha_cell_identity".
#' @param celltype_label Free-text cell type label, e.g. "Alpha".
#' @return TRUE if any token derived from celltype_label appears as a
#'   substring of `name` (case-insensitive).
name_matches_celltype <- function(name, celltype_label) {
  tokens <- celltype_tokens(celltype_label)
  name_lower <- tolower(name)
  any(sapply(tokens, function(t) grepl(t, name_lower, fixed = TRUE)))
}

#' Which blacklist signature names look like cell-type IDENTITY/LINEAGE gene
#' sets rather than genuine technical/QC artifact signatures?
#'
#' Some "blacklist" GMT files (e.g. CMD-KP bad-cell-QC collections) mix true
#' QC artifact signatures (dissociation stress, ambient RNA) together with
#' cell identity/lineage marker sets. The latter SHOULD legitimately
#' correlate with a factor that captures that cell type -- that's real
#' biology, not a technical problem -- so they need to be identified and
#' (per-factor, see build_blacklist_exclude_map()) excluded from flagging.
#'
#' Matching is done against both the signature NAME and its GMT description
#' field (if present), so naming conventions in either column are picked up.
#'
#' @param signatures Named list of gene vectors from load_signatures()
#'                   (attr(signatures, "descriptions") used if present).
#' @param pattern    Case-insensitive regex identifying identity/lineage sets
#'                   (default "identity|lineage"; see --blacklist_identity_pattern).
#' @return Character vector: names of signatures considered identity/lineage sets.
identity_signature_names <- function(signatures, pattern = "identity|lineage") {
  nm <- names(signatures)
  is_identity <- grepl(pattern, nm, ignore.case = TRUE)
  descs <- attr(signatures, "descriptions")
  if (!is.null(descs)) {
    descs <- descs[nm]
    is_identity <- is_identity | (!is.na(descs) & grepl(pattern, descs, ignore.case = TRUE))
  }
  nm[is_identity]
}

#' Extract an explicit annotation field from a GMT description string, if
#' present. Lets a blacklist GMT explicitly declare which cell types /
#' curated states an identity/lineage signature covers, rather than relying
#' on fuzzy substring matching against the whole description (which only
#' works by coincidence if some other field, e.g. "source=", happens to
#' spell out every covered subtype). Convention: semicolon-delimited
#' key=value pairs, matching typical GMT description style, e.g.
#' "category=offtarget_identity;celltypes=alpha,beta,delta,pp,gamma;...".
#'
#' @param description Single description string (may be NA/NULL/empty).
#' @param key         Field name to look for (default "celltypes";
#'                     see --blacklist_celltypes_key).
#' @return Character vector of trimmed values, or NULL if the key is absent.
extract_annotation_field <- function(description, key = "celltypes") {
  if (is.null(description) || is.na(description) || !nchar(description)) return(NULL)
  rx <- regexpr(paste0(key, "\\s*=\\s*([^;]+)"), description, ignore.case = TRUE)
  if (rx == -1) return(NULL)
  m <- regmatches(description, rx)
  val <- sub(paste0(".*?", key, "\\s*=\\s*"), "", m, ignore.case = TRUE)
  vals <- trimws(strsplit(val, ",")[[1]])
  vals[nchar(vals) > 0]
}

#' Build a per-factor exclusion map for QC blacklist matching: for each
#' factor, which identity/lineage blacklist signatures should be skipped
#' because they match that factor's OWN cell-type identity?
#'
#' Only identity/lineage-marked signatures (see identity_signature_names())
#' are ever excluded -- genuine technical/QC signatures (dissociation
#' stress, ambient RNA, etc.) are never cell-type-specific and are always
#' compared against every factor regardless of identity.
#'
#' For each identity/lineage entry, the cell type(s) it applies to are
#' determined as follows (first match wins):
#'   1. An explicit `celltypes=a,b,c` field in the description (see
#'      extract_annotation_field()) -- precise, and the recommended
#'      approach for any signature that covers more than one cell type
#'      (e.g. a combined "pan-endocrine" identity set covering alpha, beta,
#'      delta, PP/gamma). Only these explicit labels are matched against.
#'   2. Falling back to fuzzy substring matching of the factor's own
#'      identity against the signature's own name + full description text.
#'      This still works for single-cell-type entries whose name or
#'      description happens to mention that cell type, but is not reliable
#'      for combined/multi-cell-type entries -- annotate those explicitly.
#'
#' @param blacklist    Named list of gene vectors from load_signatures()
#'                     (the --blacklist_gmt signatures).
#' @param own_identity Named character vector: factor name -> that factor's
#'                     own cell-type identity label. For NMF/Spectra (1:1
#'                     factor-to-state naming) this is just the factor's own
#'                     name; for LIGER (generic factor names) this is each
#'                     factor's best-matching curated state (rank_for_factor
#'                     == 1 in the curated-state correlation table). NA/NULL
#'                     entries get no exclusion (compared against the full
#'                     blacklist).
#' @param pattern      Passed to identity_signature_names().
#' @param celltypes_key Description field name for the explicit cell-type
#'                     annotation (default "celltypes"; see
#'                     --blacklist_celltypes_key).
#' @return Named list: factor -> character vector of blacklist signature
#'   names to exclude for that factor. Factors with no exclusions are
#'   simply absent from the list.
build_blacklist_exclude_map <- function(blacklist, own_identity, pattern = "identity|lineage",
                                        celltypes_key = "celltypes") {
  identity_names <- identity_signature_names(blacklist, pattern)
  if (length(identity_names) == 0) return(list())

  descs <- attr(blacklist, "descriptions")

  # Precompute the text each identity signature is matched against: the
  # explicit celltypes= list if present, else name + full description.
  match_text <- sapply(identity_names, function(nm) {
    d <- if (!is.null(descs)) descs[[nm]] else NA
    explicit <- extract_annotation_field(d, celltypes_key)
    if (!is.null(explicit)) {
      paste(explicit, collapse = " ")
    } else {
      paste(nm, if (!is.null(d) && !is.na(d)) d else "")
    }
  })
  names(match_text) <- identity_names

  exclude_map <- list()
  for (fct in names(own_identity)) {
    ident <- own_identity[[fct]]
    if (is.null(ident) || is.na(ident) || !nchar(ident)) next
    matched <- identity_names[sapply(match_text, name_matches_celltype, celltype_label = ident)]
    if (length(matched) > 0) {
      exclude_map[[fct]] <- matched
      message(sprintf(
        "Factor '%s': excluding identity/lineage blacklist signature(s) matching its own identity ('%s'): %s",
        fct, ident, paste(matched, collapse = ", ")))
    }
  }
  exclude_map
}


#' Build a per-factor exclusion map for cross-cell-type CONTAMINATION QC:
#' for each factor, which curated states share its OWN cell type and should
#' therefore be excluded from the "other cell type" comparison. What's left
#' after exclusion is exactly the set of curated states belonging to a
#' DIFFERENT cell type -- a strong match against one of those suggests
#' contamination (ambient RNA, doublets, imperfect stratification) rather
#' than the factor's real identity.
#'
#' Unlike build_blacklist_exclude_map() (which only applies to
#' identity/lineage-*tagged* blacklist entries, and falls back to fuzzy
#' name matching), EVERY curated state participates here, and matching is
#' ALWAYS via the explicit `cell_type=` GMT description field -- no fuzzy
#' fallback. Contamination checking only works if a state's cell type is
#' actually known, so any state missing the field is excluded from the
#' comparison entirely (neither "own" nor "other") and reported once via a
#' warning, rather than guessed at.
#'
#' @param signatures    Named list of gene vectors from load_signatures()
#'                      (the curated-state GMT). Each entry's description
#'                      should include a `cell_type=<value>[,<value>...]`
#'                      field (see extract_annotation_field()); a state can
#'                      list more than one value if it genuinely spans
#'                      multiple cell types.
#' @param own_identity  Named character vector: factor name -> that factor's
#'                      own curated-state identity. For NMF/Spectra (1:1
#'                      factor-to-state naming) this is just the factor's
#'                      own name; for LIGER (generic factor names) this is
#'                      each factor's best-matching curated state
#'                      (rank_for_factor == 1 in the curated-state
#'                      correlation table). NA/NULL/unrecognized entries,
#'                      or an own state with no `cell_type=` field, are
#'                      excluded from EVERY state (not merely left out of
#'                      the map) -- contamination QC is skipped entirely
#'                      for that factor (reported as "unknown" downstream)
#'                      rather than being run unrestricted, which would let
#'                      the factor's own real identity leak in as an
#'                      apparent "other cell type" match.
#' @param celltype_key  Description field name for the explicit cell-type
#'                      annotation (default "cell_type"; see
#'                      --curated_celltype_key).
#' @param identity_key  Description field name for the explicit
#'                      identity-program flag (default "identity"; see
#'                      --identity_key). Some curated states represent
#'                      programs that are legitimately shared ACROSS cell
#'                      types (e.g. ER stress, hypoxia, cell cycle) rather
#'                      than defining a single cell type's identity -- a
#'                      factor correlating with one of these in a different
#'                      cell type isn't evidence of contamination, so these
#'                      states should never be used as "other cell type"
#'                      contamination targets for ANY factor. Annotate such
#'                      a state with `identity=false` in its GMT description
#'                      to exclude it from every factor's comparison set. A
#'                      state with no `identity=` field, or any value other
#'                      than "false"/"0"/"no" (case-insensitive), is treated
#'                      as identity=true -- the default requires no
#'                      annotation and matches prior behavior; only states
#'                      you actively mark as shared/non-identity are
#'                      affected.
#' @return list(
#'   exclude_map      = named list: factor -> character vector of curated
#'                      state names to skip (its own cell type's states,
#'                      every unclassified state, and every state marked
#'                      identity=false),
#'   state_celltypes  = named list: state name -> character vector of its
#'                      cell_type value(s) (empty if missing),
#'   unclassified     = character vector of state names missing the
#'                      cell_type= field,
#'   non_identity     = character vector of state names marked identity=false
#' )
build_celltype_exclude_map <- function(signatures, own_identity, celltype_key = "cell_type",
                                       identity_key = "identity") {
  sig_names <- names(signatures)
  descs     <- attr(signatures, "descriptions")

  state_celltypes <- setNames(
    lapply(sig_names, function(nm) {
      d <- if (!is.null(descs)) descs[[nm]] else NA
      extract_annotation_field(d, celltype_key)
    }),
    sig_names
  )

  unclassified <- sig_names[sapply(state_celltypes, function(x) is.null(x) || length(x) == 0)]
  if (length(unclassified) > 0) {
    message(sprintf(
      "%d curated state(s) missing a '%s=' description field -- excluded from cross-cell-type contamination QC: %s",
      length(unclassified), celltype_key, paste(unclassified, collapse = ", ")))
  }

  falsy <- c("false", "0", "no")
  non_identity <- sig_names[sapply(sig_names, function(nm) {
    d <- if (!is.null(descs)) descs[[nm]] else NA
    flag <- extract_annotation_field(d, identity_key)
    !is.null(flag) && length(flag) > 0 && tolower(flag[1]) %in% falsy
  })]
  if (length(non_identity) > 0) {
    message(sprintf(
      "%d curated state(s) marked '%s=false' -- excluded as cross-cell-type contamination targets for ALL factors (shared/non-identity program): %s",
      length(non_identity), identity_key, paste(non_identity, collapse = ", ")))
  }

  exclude_map <- list()
  skipped <- character(0)
  for (fct in names(own_identity)) {
    ident <- own_identity[[fct]]
    own_ct <- if (!is.null(ident) && !is.na(ident) && nchar(ident) && ident %in% sig_names) {
      state_celltypes[[ident]]
    } else {
      NULL
    }
    if (is.null(own_ct) || length(own_ct) == 0) {
      # Own identity unresolved, or the own state has no cell_type= field --
      # either way we can't tell "same type" from "different type" for this
      # factor. IMPORTANT: exclude it from EVERY state (not just leave it
      # out of exclude_map entirely) -- compute_factor_signature_correlations()
      # only skips a (factor, state) pair when exclude_map[[factor]] names it
      # explicitly, so an absent entry means "compare against everything,"
      # which would let the factor's own real identity leak in as an "other
      # cell type" match and get flagged as a contaminant of itself.
      exclude_map[[fct]] <- sig_names
      skipped <- c(skipped, fct)
      next
    }

    same_type <- sig_names[sapply(state_celltypes, function(ct) length(intersect(ct, own_ct)) > 0)]
    exclude_map[[fct]] <- unique(c(same_type, unclassified, non_identity))
  }
  if (length(skipped) > 0) {
    message(sprintf(
      "%d factor(s) skipped entirely from cross-cell-type contamination QC -- their own curated state is unresolved or missing a '%s=' field, so 'same type' can't be determined: %s",
      length(skipped), celltype_key, paste(skipped, collapse = ", ")))
  }
  list(exclude_map = exclude_map, state_celltypes = state_celltypes,
      unclassified = unclassified, non_identity = non_identity)
}


#' Report how strongly every factor correlates with every gene signature in
#' a named list -- a many-to-many diagnostic, NOT a forced 1:1 assignment.
#'
#' Shared by all three pipelines for two distinct purposes that both need
#' the same many-to-many logic:
#'   1. Curated-state matching for LIGER (factor_signature_correlations.csv),
#'      whose factors are generically named and never forced to a single state.
#'   2. QC "blacklist" signature matching for ALL THREE pipelines
#'      (qc_blacklist_correlations.csv) -- e.g. dissociation-stress or
#'      ambient-RNA gene sets, which are never assumed to map 1:1 onto any
#'      factor regardless of how that pipeline names its factors.
#'
#' Two independent lenses, both reported per factor x signature pair:
#'   gene_loading_corr     Spearman (rank-biserial) correlation between the
#'                         factor's gene loadings (W column) and a binary
#'                         "gene in this signature" indicator -- does this
#'                         factor's gene program overlap this gene set?
#'                         Spearman by default (not Pearson) so a handful
#'                         of extreme-loading genes can't dominate the call.
#'   cellscore_pearson_r/  Correlation between the factor's per-cell score
#'   cellscore_spearman_r  and the mean log-normalized expression of the
#'                         signature's genes per cell -- does this factor's
#'                         activity across cells track this program? BOTH
#'                         are always reported, but Spearman is what drives
#'                         rank_for_factor/rank_for_<signature_label> below
#'                         and every default downstream decision (see
#'                         summarize_factors.R) -- Pearson is kept only as
#'                         supplementary information.
#'
#' rank_for_factor / rank_for_<signature_label> let you pull out "this
#' factor's best-matching signature(s)" or "this signature's best-matching
#' factor(s)" without either side being forced into a unique pairing.
#' Ranked by cellscore_spearman_r (see above).
#'
#' @param W               genes x k matrix of gene loadings (factor-named columns).
#' @param cell_scores_mat cells x k matrix (factor-named columns).
#' @param signatures      Named list of gene vectors from load_signatures().
#' @param lognorm_mat     genes x cells log-normalized matrix (for cell-score corr).
#' @param signature_label Column name for the signature identity (default
#'                        "state", used for curated-state matching; pass
#'                        e.g. "blacklist_signature" for QC blacklist
#'                        matching so the two report types stay semantically
#'                        distinct downstream).
#' @param exclude_map     Optional named list from build_blacklist_exclude_map():
#'                        factor -> character vector of signature names to
#'                        skip entirely for that factor (e.g. an identity/
#'                        lineage blacklist set matching the factor's own
#'                        cell type). NULL (default): no exclusions, every
#'                        factor x signature pair is computed.
#' @return Long-format data.frame, one row per factor x signature pair
#'   (excluding any pairs removed via exclude_map).
compute_factor_signature_correlations <- function(W, cell_scores_mat, signatures,
                                                   lognorm_mat, signature_label = "state",
                                                   exclude_map = NULL) {
  genes        <- rownames(W)
  factor_names <- colnames(W)
  sig_names    <- names(signatures)

  # Binary indicator matrix: genes x n_signatures
  S <- matrix(0, nrow = length(genes), ncol = length(sig_names),
              dimnames = list(genes, sig_names))
  for (s in sig_names) {
    present <- intersect(signatures[[s]], genes)
    S[present, s] <- 1
  }
  gene_corr <- suppressWarnings(cor(W, S, method = "spearman"))   # k x n_signatures, dimnames = factor/signature names
  gene_corr[!is.finite(gene_corr)] <- 0

  common_cells <- intersect(colnames(lognorm_mat), rownames(cell_scores_mat))

  rows <- vector("list", length(sig_names) * length(factor_names))
  idx <- 1L
  for (s in sig_names) {
    sig_genes <- signatures[[s]]
    present   <- intersect(sig_genes, rownames(lognorm_mat))
    sig_score <- if (length(present) > 0) {
      colMeans(lognorm_mat[present, common_cells, drop = FALSE])
    } else NULL

    for (fct in factor_names) {
      # Skip this (factor, signature) pair entirely if it's been excluded --
      # e.g. an identity/lineage blacklist set matching this factor's own
      # cell type (see build_blacklist_exclude_map()). Leave rows[[idx]] as
      # NULL and advance idx so positional indexing below stays correct;
      # do.call(rbind, rows) silently skips NULL entries.
      if (!is.null(exclude_map) && !is.null(exclude_map[[fct]]) && s %in% exclude_map[[fct]]) {
        idx <- idx + 1L
        next
      }
      if (!is.null(sig_score)) {
        fs    <- cell_scores_mat[common_cells, fct]
        pear  <- suppressWarnings(cor.test(fs, sig_score, method = "pearson"))
        spear <- suppressWarnings(cor.test(fs, sig_score, method = "spearman", exact = FALSE))
        pr <- round(unname(pear$estimate), 4);  pp <- pear$p.value
        sr <- round(unname(spear$estimate), 4); sp <- spear$p.value
      } else {
        pr <- NA_real_; pp <- NA_real_; sr <- NA_real_; sp <- NA_real_
      }
      row <- data.frame(
        factor = fct,
        n_sig_genes_in_matrix = length(present),
        gene_loading_corr    = round(unname(gene_corr[fct, s]), 4),
        cellscore_pearson_r  = pr, cellscore_pearson_p  = pp,
        cellscore_spearman_r = sr, cellscore_spearman_p = sp,
        stringsAsFactors = FALSE
      )
      row[[signature_label]] <- s
      rows[[idx]] <- row
      idx <- idx + 1L
    }
  }
  df <- do.call(rbind, rows)
  if (is.null(df) || nrow(df) == 0) {
    warning("compute_factor_signature_correlations(): every factor x signature pair was excluded -- returning an empty table.")
    return(df)
  }
  df <- df[, c("factor", signature_label, "n_sig_genes_in_matrix",
              "gene_loading_corr", "cellscore_pearson_r", "cellscore_pearson_p",
              "cellscore_spearman_r", "cellscore_spearman_p")]

  # Rank within each factor (best-matching signature(s) for this factor) and
  # within each signature (best-matching factor(s) for this signature), by
  # cell-score Spearman r (default metric project-wide -- rank-based, so a
  # few outlier cells can't dominate the call). Ties broken arbitrarily but
  # deterministically (ties.method="first").
  rank_sig_col <- paste0("rank_for_", signature_label)
  df$rank_for_factor <- ave(-df$cellscore_spearman_r, df$factor,
                            FUN = function(x) rank(x, ties.method = "first", na.last = "keep"))
  df[[rank_sig_col]] <- ave(-df$cellscore_spearman_r, df[[signature_label]],
                           FUN = function(x) rank(x, ties.method = "first", na.last = "keep"))

  df[order(df$factor, df$rank_for_factor), ]
}


#' Compute and write factor_summary.csv + QC tables for the NMF pipeline,
#' matching the exact schema written by run_spectra.py / run_liger_nmf.R so
#' plot_diagnostics.R and summarize_factors.R work identically across all
#' three pipelines. Previously the NMF pipeline wrote none of these.
#'
#' Because NMF's factors are seeded from (and named after) their curated
#' state 1:1, "overlap_coef" and the signature-score correlation are
#' naturally each factor's correlation with its OWN assigned state --
#' analogous to Spectra's SPECTRA_overlap / signature-score QC, and simpler
#' than LIGER's many-to-many report (no cross-state comparison needed here).
#'
#' @param cell_scores    cells x factors data.frame from extract_nmf_results()
#'                       (first column "cell_id").
#' @param gene_programs  genes x factors data.frame from extract_nmf_results()
#'                       (first column "gene").
#' @param signatures     Named list of gene vectors from load_signatures().
#' @param expr_mat       Genes x cells LOG-NORMALIZED matrix (same one used
#'                       to fit NMF) for the signature-score correlation.
#' @param cell_meta      Seurat @meta.data data.frame, for technical QC.
#' @param out_dir        Output directory (must already exist).
#' @param blacklist      Optional named list of gene vectors from
#'                       load_signatures() representing technical/QC
#'                       "bad cell" signatures (e.g. dissociation stress,
#'                       ambient RNA). NULL (default): skip
#'                       qc_blacklist_correlations.csv entirely. Unlike
#'                       `signatures`, matching is always many-to-many
#'                       (see compute_factor_signature_correlations()) since
#'                       NMF's 1:1 factor-to-state naming has no bearing on
#'                       which technical artifact(s) a factor might resemble.
#' @param technical_vars Optional character vector of cell_meta column names
#'                       (see read_var_list()/--technical_vars_file) to
#'                       restrict qc_technical_correlations.csv to. NULL
#'                       (default): auto-detect and test every usable
#'                       numeric metadata column, as before.
#' @param blacklist_identity_pattern Regex (case-insensitive) identifying
#'                       which `blacklist` entries are cell-type identity or
#'                       lineage marker sets rather than true technical/QC
#'                       artifact signatures (matched against signature name
#'                       and, if present, its description -- see
#'                       identity_signature_names()). A factor is NEVER
#'                       flagged against an identity/lineage set that matches
#'                       its OWN curated state/cell type (see
#'                       build_blacklist_exclude_map()), since that reflects
#'                       real biology rather than a technical confound.
#'                       Default "identity|lineage".
#' @param blacklist_celltypes_key Description field name (e.g.
#'                       "celltypes=alpha,beta,delta") an identity/lineage
#'                       blacklist entry can use to explicitly declare which
#'                       cell type(s) it covers -- recommended for any entry
#'                       covering more than one cell type (a combined
#'                       "pan-endocrine" identity set, for instance), since
#'                       fuzzy name/description matching alone can't reliably
#'                       tell those apart. Falls back to fuzzy matching for
#'                       entries without this field. Default "celltypes".
#' @param curated_celltype_key Description field name (e.g.
#'                       "cell_type=hepatocyte") each entry in `signatures`
#'                       (the curated-state GMT, NOT the blacklist) must use
#'                       to explicitly declare its own cell type, so factors
#'                       can be checked for enrichment in OTHER cell types'
#'                       curated states (see build_celltype_exclude_map()
#'                       and qc_crosscelltype_correlations.csv) -- a strong
#'                       match there suggests contamination (ambient RNA,
#'                       doublets), not real biology. Unlike
#'                       blacklist_celltypes_key, there is no fuzzy-matching
#'                       fallback: states missing this field are excluded
#'                       from the check. Default "cell_type".
#' @param contamination_thresh Correlation above which a factor's match to
#'                       an OTHER cell type's curated state is flagged as
#'                       possible contamination (checked against BOTH
#'                       gene_loading_corr and cellscore_spearman_r, both
#'                       Spearman-based; either crossing the threshold
#'                       triggers the flag). Default 0.5. See
#'                       --contamination_thresh.
#' @param identity_key   Description field name each entry in `signatures`
#'                       can use to declare itself a shared/non-identity
#'                       program (e.g. ER stress, hypoxia, cell cycle) via
#'                       `identity=false`, excluding it as a cross-cell-type
#'                       contamination target for every factor -- see
#'                       build_celltype_exclude_map(). Default "identity";
#'                       no field / any other value means identity=true (no
#'                       change from prior behavior). See --identity_key.
#' @param technical_exclude_pattern Optional regex (matched case-insensitively
#'                       against metadata column names) excluding matching
#'                       columns from qc_technical_correlations.csv entirely
#'                       -- e.g. disease/condition covariates (diabetes
#'                       status, disease stage) that aren't technical
#'                       confounds and shouldn't be flagged as one. NULL
#'                       (default): no columns excluded. See
#'                       --technical_exclude_pattern.
compute_nmf_qc_tables <- function(cell_scores, gene_programs, signatures,
                                  expr_mat, cell_meta, out_dir, blacklist = NULL,
                                  technical_vars = NULL,
                                  blacklist_identity_pattern = "identity|lineage",
                                  blacklist_celltypes_key = "celltypes",
                                  curated_celltype_key = "cell_type",
                                  contamination_thresh = 0.5,
                                  identity_key = "identity",
                                  technical_exclude_pattern = NULL) {
  factor_cols <- setdiff(colnames(cell_scores), "cell_id")
  gene_names  <- gene_programs$gene

  cell_scores_mat <- as.matrix(cell_scores[, factor_cols, drop = FALSE])
  rownames(cell_scores_mat) <- cell_scores$cell_id
  gene_programs_mat <- as.matrix(gene_programs[, factor_cols, drop = FALSE])
  rownames(gene_programs_mat) <- gene_names

  common_cells <- intersect(rownames(cell_scores_mat), colnames(expr_mat))

  # --- factor_summary.csv ---
  # overlap_coef: Spearman (rank-biserial) correlation between this factor's
  # gene loadings and a binary "gene in its OWN assigned signature" indicator
  # (mirrors Spectra's overlap_coef / LIGER's gene_loading_corr, but 1:1
  # since NMF factors are already state-seeded). Spearman by default, like
  # every other gene_loading_corr in this repo -- see
  # compute_factor_signature_correlations().
  summary_rows <- lapply(factor_cols, function(fct) {
    mean_score  <- mean(cell_scores_mat[, fct])
    max_loading <- max(gene_programs_mat[, fct])
    sig_genes   <- if (fct %in% names(signatures)) signatures[[fct]] else character(0)
    ind         <- as.numeric(gene_names %in% sig_genes)
    olap <- if (length(sig_genes) > 0 && sd(ind) > 0 && sd(gene_programs_mat[, fct]) > 0) {
      suppressWarnings(cor(gene_programs_mat[, fct], ind, method = "spearman"))
    } else NA_real_
    inactive <- (mean_score < 1e-4) || (max_loading < 1e-4)
    data.frame(factor = fct, is_background = FALSE,
              mean_cell_score = mean_score, max_gene_loading = max_loading,
              B_diag = NA_real_, overlap_coef = olap, flag_inactive = inactive,
              stringsAsFactors = FALSE)
  })
  factor_summary_df <- do.call(rbind, summary_rows)
  write.csv(factor_summary_df, file.path(out_dir, "factor_summary.csv"),
            row.names = FALSE, quote = FALSE)
  message("Factor summary written: ", file.path(out_dir, "factor_summary.csv"))

  # --- qc_factor_factor_correlation.csv ---
  # Spearman (not Pearson): rank-based, so a few outlier cells with extreme
  # scores don't dominate the redundancy call -- matches summarize_factors.R's
  # --redundancy_thresh, which is checked against this file's values directly.
  tryCatch({
    ff_corr <- cor(cell_scores_mat[common_cells, , drop = FALSE], method = "spearman")
    ff_df <- as.data.frame(ff_corr)
    ff_df <- cbind(" " = rownames(ff_corr), ff_df)
    write.csv(ff_df, file.path(out_dir, "qc_factor_factor_correlation.csv"),
              row.names = FALSE, quote = FALSE)
    message("Factor-factor correlation written: ",
            file.path(out_dir, "qc_factor_factor_correlation.csv"))
  }, error = function(e) message("Could not compute factor-factor correlation: ", e$message))

  # --- qc_signature_score_correlation.csv ---
  tryCatch({
    rows <- lapply(factor_cols, function(fct) {
      sig_genes <- if (fct %in% names(signatures)) signatures[[fct]] else character(0)
      present <- intersect(sig_genes, rownames(expr_mat))
      if (length(present) == 0) {
        return(data.frame(factor = fct, n_sig_genes_in_matrix = 0,
                          pearson_r = NA_real_, pearson_p = NA_real_,
                          spearman_r = NA_real_, spearman_p = NA_real_))
      }
      sig_score    <- colMeans(expr_mat[present, common_cells, drop = FALSE])
      factor_score <- cell_scores_mat[common_cells, fct]
      pear  <- suppressWarnings(cor.test(sig_score, factor_score, method = "pearson"))
      spear <- suppressWarnings(cor.test(sig_score, factor_score, method = "spearman", exact = FALSE))
      data.frame(factor = fct, n_sig_genes_in_matrix = length(present),
                pearson_r = round(unname(pear$estimate), 4), pearson_p = pear$p.value,
                spearman_r = round(unname(spear$estimate), 4), spearman_p = spear$p.value)
    })
    sig_df <- do.call(rbind, rows)
    write.csv(sig_df, file.path(out_dir, "qc_signature_score_correlation.csv"),
              row.names = FALSE, quote = FALSE)
    message("Signature score correlation written: ",
            file.path(out_dir, "qc_signature_score_correlation.csv"))
  }, error = function(e) message("Could not compute signature score correlations: ", e$message))

  # --- qc_technical_correlations.csv ---
  # By default, tests every numeric metadata column. If `technical_vars` is
  # supplied (see --technical_vars_file), restrict to just those columns
  # instead -- useful when cell_meta has many irrelevant numeric columns and
  # you only want specific covariates (e.g. nCount_RNA, percent.mt, doublet
  # scores) checked and reported on.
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
      sanitize <- function(x) gsub("[^A-Za-z0-9]", "_", x)
      tech_rows <- lapply(factor_cols, function(fct) {
        row <- list(factor = fct)
        fs <- cell_scores_mat[common_cells, fct]
        for (col in numeric_cols) {
          cov  <- suppressWarnings(as.numeric(as.character(cell_meta[common_cells, col])))
          mask <- !is.na(cov)
          if (sum(mask) < 10) next
          pear  <- suppressWarnings(cor.test(fs[mask], cov[mask], method = "pearson"))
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

  # --- qc_blacklist_correlations.csv (optional) ---
  # Many-to-many, unlike qc_signature_score_correlation.csv above: a factor
  # is never assumed to correspond 1:1 to a blacklist signature just because
  # it does to a curated state, so every factor is compared against every
  # blacklist entry (e.g. dissociation-stress, ambient RNA) -- EXCEPT that
  # identity/lineage blacklist entries (per blacklist_identity_pattern) are
  # excluded from a factor's own comparison when they token-match that
  # factor's own name (NMF factors are 1:1 named after their curated state,
  # so "own identity" here is just the factor's own name).
  if (!is.null(blacklist) && length(blacklist) > 0) {
    tryCatch({
      own_identity <- setNames(factor_cols, factor_cols)
      exclude_map <- build_blacklist_exclude_map(blacklist, own_identity,
                                                  pattern = blacklist_identity_pattern,
                                                  celltypes_key = blacklist_celltypes_key)
      bl_df <- compute_factor_signature_correlations(
        gene_programs_mat, cell_scores_mat, blacklist, expr_mat,
        signature_label = "blacklist_signature", exclude_map = exclude_map
      )
      write.csv(bl_df, file.path(out_dir, "qc_blacklist_correlations.csv"),
                row.names = FALSE, quote = FALSE)
      message("Blacklist correlations written: ",
              file.path(out_dir, "qc_blacklist_correlations.csv"))
      best_per_factor <- bl_df[bl_df$rank_for_factor == 1, ]
      flagged <- best_per_factor$factor[!is.na(best_per_factor$cellscore_spearman_r) &
                                        best_per_factor$cellscore_spearman_r > 0.3]
      if (length(flagged) > 0) {
        message("Factors with a possible blacklist/technical-artifact match (cellscore Spearman r>0.3): ",
                paste(flagged, collapse = ", "))
      }
    }, error = function(e) message("Could not compute blacklist correlations: ", e$message))
  }

  # --- qc_crosscelltype_correlations.csv ---
  # Every (non-background) factor is compared against every curated state
  # belonging to a DIFFERENT cell type from its own -- per the curated-state
  # GMT's `cell_type=` field (see build_celltype_exclude_map()) -- as a
  # contamination check (ambient RNA, doublets). Unlike qc_signature_score_
  # correlation.csv (this factor's own 1:1 assigned state) or
  # qc_blacklist_correlations.csv, this DOES count toward n_flags/
  # overall_verdict in summarize_factors.R: a strong match to another cell
  # type's program is a real methodological concern, not just informational.
  tryCatch({
    own_identity <- setNames(factor_cols, factor_cols)  # NMF: factor name == its curated state
    ct_map <- build_celltype_exclude_map(signatures, own_identity, celltype_key = curated_celltype_key,
                                         identity_key = identity_key)
    ct_df <- compute_factor_signature_correlations(
      gene_programs_mat, cell_scores_mat, signatures, expr_mat,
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

  invisible(NULL)
}


#' Save NMF results to output directory.
#'
#' Writes:
#'   - cell_factor_scores.csv      : cells x factors
#'   - factor_gene_programs.csv    : genes x factors
#'   - top_genes_per_factor.csv    : top 50 genes per factor by loading (long format)
#'   - nmf_fit.rds                 : full NMF fit object
#'   - run_summary.txt             : run metadata
#'   - factor_summary.csv, qc_factor_factor_correlation.csv,
#'     qc_signature_score_correlation.csv, qc_technical_correlations.csv :
#'     QC tables (only written if signatures/expr_mat/cell_meta are all
#'     supplied -- see compute_nmf_qc_tables()).
#'   - qc_blacklist_correlations.csv : optional, only written if `blacklist`
#'     is also supplied.
#'   - technical_vars (optional): restricts qc_technical_correlations.csv to
#'     specific metadata columns instead of auto-detecting all numeric ones.
#'   - blacklist_identity_pattern, blacklist_celltypes_key,
#'     curated_celltype_key, contamination_thresh, identity_key,
#'     technical_exclude_pattern: see compute_nmf_qc_tables().
save_nmf_results <- function(results, fit, out_dir, params = list(),
                             n_top_genes = 50, signatures = NULL,
                             expr_mat = NULL, cell_meta = NULL,
                             blacklist = NULL, technical_vars = NULL,
                             blacklist_identity_pattern = "identity|lineage",
                             blacklist_celltypes_key = "celltypes",
                             curated_celltype_key = "cell_type",
                             contamination_thresh = 0.5,
                             identity_key = "identity",
                             technical_exclude_pattern = NULL) {
  out_dir <- normalizePath(out_dir, mustWork = FALSE)
  if (!dir.exists(out_dir)) {
    ok <- dir.create(out_dir, recursive = TRUE)
    if (!ok) stop("Could not create output directory: ", out_dir, call. = FALSE)
  }

  write.csv(results$cell_scores,
            file = file.path(out_dir, "cell_factor_scores.csv"),
            row.names = FALSE, quote = FALSE)

  write.csv(results$gene_programs,
            file = file.path(out_dir, "factor_gene_programs.csv"),
            row.names = FALSE, quote = FALSE)

  top_genes <- top_genes_per_factor(results$gene_programs, n = n_top_genes)
  write.csv(top_genes,
            file = file.path(out_dir, "top_genes_per_factor.csv"),
            row.names = FALSE, quote = FALSE)

  saveRDS(fit, file = file.path(out_dir, "nmf_fit.rds"))

  if (!is.null(signatures) && !is.null(expr_mat) && !is.null(cell_meta)) {
    compute_nmf_qc_tables(results$cell_scores, results$gene_programs,
                          signatures, expr_mat, cell_meta, out_dir,
                          blacklist = blacklist, technical_vars = technical_vars,
                          blacklist_identity_pattern = blacklist_identity_pattern,
                          blacklist_celltypes_key = blacklist_celltypes_key,
                          curated_celltype_key = curated_celltype_key,
                          contamination_thresh = contamination_thresh,
                          identity_key = identity_key,
                          technical_exclude_pattern = technical_exclude_pattern)
  } else {
    message("Skipping QC tables (factor_summary.csv, qc_*.csv) -- ",
            "signatures/expr_mat/cell_meta not all provided to save_nmf_results().")
  }

  # Summary
  summary_lines <- c(
    paste("NMF run completed:", Sys.time()),
    paste("Rank (k):", nrow(NMF::coef(fit))),
    paste("Genes:", nrow(NMF::basis(fit))),
    paste("Cells:", ncol(NMF::coef(fit))),
    paste("Residuals:", round(NMF::residuals(fit), 4))
  )
  if (length(params) > 0) {
    summary_lines <- c(summary_lines, "",
                       "Parameters:",
                       paste(names(params), params, sep = " = "))
  }
  writeLines(summary_lines, file.path(out_dir, "run_summary.txt"))

  message(sprintf("Results saved to: %s", out_dir))
  invisible(NULL)
}


# ---------------------------------------------------------------------------
# Per-donor pseudobulk TPM (shared by run_curated_nmf.R and run_liger_nmf.R
# via --donor_col; run_spectra.py ports the same math in Python and shells
# out to build_gene_lengths.R for the gene-length table itself)
# ---------------------------------------------------------------------------

#' Extract a genes x cells RAW counts matrix from a Seurat object, with
#' optional (default: none) basic gene/cell QC.
#'
#' Functionally identical to nmf_liger_utils.R's own extract_counts_matrix()
#' (kept separately there to avoid run_curated_nmf.R needing to source that
#' file). Used for the --donor_col pseudobulk-TPM step, which intentionally
#' wants ALL genes -- not the HVG/MT/blacklist-restricted gene set used for
#' factorization -- so it defaults to min_cells=0/min_genes=0 (no filtering)
#' rather than the factorization-tuned defaults elsewhere in this file.
#'
#' @param seurat_obj  A Seurat object.
#' @param assay       Assay to use (default "RNA").
#' @param layer       Layer/slot to extract (default "counts").
#' @param min_cells   Minimum cells a gene must be detected in (default 0, i.e. no filter).
#' @param min_genes   Minimum genes a cell must express (default 0, i.e. no filter).
#' @return A sparse dgCMatrix, genes x cells, raw (non-negative) counts.
extract_counts_matrix <- function(seurat_obj,
                                  assay     = "RNA",
                                  layer     = "counts",
                                  min_cells = 0,
                                  min_genes = 0) {
  mat <- tryCatch(
    Seurat::GetAssayData(seurat_obj, assay = assay, layer = layer),
    error = function(e)
      Seurat::GetAssayData(seurat_obj, assay = assay, slot = layer)
  )

  if (any(mat < 0)) {
    stop("Expression matrix contains negative values. Use layer='counts'.", call. = FALSE)
  }

  if (min_cells > 0 || min_genes > 0) {
    gene_mask <- Matrix::rowSums(mat > 0) >= min_cells
    cell_mask <- Matrix::colSums(mat > 0) >= min_genes
    mat <- mat[gene_mask, cell_mask]
  }

  message(sprintf("Raw counts matrix: %d genes x %d cells (assay=%s, layer=%s)",
                  nrow(mat), ncol(mat), assay, layer))
  as(mat, "CsparseMatrix")
}

#' Get (from cache) or build a gene -> length_bp lookup table for TPM
#' normalization.
#'
#' TPM requires each gene's effective (union-exon) length, which isn't part
#' of a Seurat object. This downloads a GENCODE GTF for the requested genome
#' build (once), computes each gene's union-exon length via
#' GenomicRanges::reduce() + width(), and caches the result as a plain
#' <cache_dir>/<genome>_gene_lengths.tsv (columns: gene, length_bp) so
#' later runs -- including run_spectra.py, via build_gene_lengths.R -- reuse
#' it instantly without re-downloading or re-parsing the GTF.
#'
#' @param genome    Genome build name. Built-in GENCODE URLs: hg38, hg19,
#'                  mm10, mm39. Any other value requires gtf_url.
#' @param cache_dir Directory to cache the downloaded GTF and lengths table.
#' @param gtf_url   Override GTF download URL (required for genomes without
#'                  a built-in GENCODE URL).
#' @param force     Recompute even if a cached lengths table already exists.
#' @return A named numeric vector, gene -> length_bp.
get_or_build_gene_lengths <- function(genome, cache_dir, gtf_url = NULL, force = FALSE) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_path <- file.path(cache_dir, paste0(genome, "_gene_lengths.tsv"))

  if (file.exists(cache_path) && !force) {
    message("Using cached gene lengths: ", cache_path)
    tbl <- read.delim(cache_path, stringsAsFactors = FALSE)
    return(setNames(tbl$length_bp, tbl$gene))
  }

  known_gtf_urls <- c(
    hg38 = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz",
    hg19 = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/GRCh37_mapping/gencode.v44lift37.annotation.gtf.gz",
    mm10 = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz",
    mm39 = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M34/gencode.vM34.annotation.gtf.gz"
  )
  url <- if (!is.null(gtf_url)) gtf_url else unname(known_gtf_urls[genome])
  if (is.null(url) || is.na(url)) {
    stop("No built-in GTF URL for genome '", genome, "'. Built-in genomes: ",
         paste(names(known_gtf_urls), collapse = ", "),
         ". Pass --gtf_url explicitly for other builds.", call. = FALSE)
  }

  if (!requireNamespace("rtracklayer", quietly = TRUE) ||
      !requireNamespace("GenomicRanges", quietly = TRUE)) {
    stop("Packages 'rtracklayer' and 'GenomicRanges' (Bioconductor) are required to build ",
         "the gene-length reference. Install them, or pre-build the cache file at ",
         cache_path, " on a machine that has them.", call. = FALSE)
  }

  message("Downloading GTF for gene-length computation: ", url)
  gtf_path <- file.path(cache_dir, paste0(genome, ".gtf.gz"))
  utils::download.file(url, gtf_path, mode = "wb", quiet = FALSE)

  message("Parsing GTF and computing union-exon gene lengths (this can take a few minutes)...")
  gtf <- rtracklayer::import(gtf_path, format = "gtf")
  exons <- gtf[gtf$type == "exon"]
  if (length(exons) == 0) stop("No 'exon' features found in GTF: ", gtf_path, call. = FALSE)

  if (is.null(exons$gene_name)) {
    warning("GTF has no gene_name field -- using gene_id instead.", call. = FALSE)
    gene_key <- exons$gene_id
  } else {
    gene_key <- exons$gene_name
  }

  by_gene <- split(exons, gene_key)
  message(sprintf("Computing union-exon length for %d genes...", length(by_gene)))
  reduced    <- GenomicRanges::reduce(by_gene)
  lengths_bp <- sum(GenomicRanges::width(reduced))

  out_tbl <- data.frame(gene = names(lengths_bp), length_bp = as.integer(lengths_bp),
                        stringsAsFactors = FALSE)
  write.table(out_tbl, cache_path, sep = "\t", quote = FALSE, row.names = FALSE)
  message("Gene lengths cached: ", cache_path, " (", nrow(out_tbl), " genes)")

  setNames(out_tbl$length_bp, out_tbl$gene)
}

#' Compute per-donor pseudobulk TPM for every gene in a raw counts matrix.
#'
#' Sums raw counts across all cells belonging to each donor (a simple
#' cells x donors indicator-matrix product), then normalizes each donor's
#' summed counts to TPM: rate_g = counts_g / (length_g_bp / 1000); TPM_g =
#' rate_g / sum(rate) * 1e6 -- the same "scale each column, then log/etc."
#' idiom already used by extract_expression()'s log-normalization above,
#' just without the log1p.
#'
#' @param counts_mat          Genes x cells RAW counts matrix (sparse or dense).
#' @param cell_meta           Data frame, one row per cell, same order as
#'                            colnames(counts_mat), containing donor_col.
#' @param donor_col           Metadata column identifying donor/sample.
#' @param gene_lengths        Named numeric vector, gene -> length_bp (from
#'                            get_or_build_gene_lengths()).
#' @param min_cells_per_donor Donors with fewer cells than this are still
#'                            computed but flagged in donor_summary (default 10).
#' @return list(tpm = genes x donors matrix, donor_summary = data.frame(donor,
#'         n_cells, low_cells), genes_missing_length = character vector of
#'         genes dropped for lacking a length).
compute_donor_pseudobulk_tpm <- function(counts_mat, cell_meta, donor_col,
                                         gene_lengths, min_cells_per_donor = 10) {
  if (!donor_col %in% colnames(cell_meta)) {
    stop("--donor_col '", donor_col, "' not found in Seurat metadata. Available: ",
         paste(colnames(cell_meta), collapse = ", "), call. = FALSE)
  }
  donor_vec <- as.character(cell_meta[[donor_col]])
  if (length(donor_vec) != ncol(counts_mat)) {
    stop("cell_meta has ", length(donor_vec), " rows but counts_mat has ",
         ncol(counts_mat), " columns -- must be aligned.", call. = FALSE)
  }

  bad <- is.na(donor_vec) | donor_vec == ""
  if (any(bad)) {
    message(sprintf("Dropping %d cell(s) with missing/empty %s.", sum(bad), donor_col))
    counts_mat <- counts_mat[, !bad, drop = FALSE]
    donor_vec  <- donor_vec[!bad]
  }
  if (length(donor_vec) == 0) stop("No cells with a non-missing ", donor_col, " value.", call. = FALSE)

  donors <- sort(unique(donor_vec))
  message(sprintf("Aggregating %d cells into %d donor(s) (%s)...",
                  ncol(counts_mat), length(donors), donor_col))

  # cells x donors indicator matrix; pseudobulk = counts_mat %*% indicator
  ind <- Matrix::sparseMatrix(
    i = seq_along(donor_vec), j = match(donor_vec, donors), x = 1,
    dims = c(length(donor_vec), length(donors)), dimnames = list(NULL, donors)
  )
  pb_counts <- as.matrix(counts_mat %*% ind)
  rownames(pb_counts) <- rownames(counts_mat)

  n_cells <- as.integer(table(factor(donor_vec, levels = donors)))
  donor_summary <- data.frame(
    donor = donors, n_cells = n_cells,
    low_cells = n_cells < min_cells_per_donor,
    stringsAsFactors = FALSE
  )
  n_low <- sum(donor_summary$low_cells)
  if (n_low > 0) {
    message(sprintf(
      "WARNING: %d / %d donor(s) have < --min_cells_per_donor (%d) cells -- included, but flagged 'low_cells=TRUE' in the donor summary.",
      n_low, length(donors), min_cells_per_donor))
  }

  # Restrict to genes with a known length; TPM is undefined without one
  genes_have_length    <- rownames(pb_counts) %in% names(gene_lengths)
  genes_missing_length <- rownames(pb_counts)[!genes_have_length]
  if (length(genes_missing_length) > 0) {
    message(sprintf(
      "%d / %d gene(s) have no matching entry in the gene-length table -- excluded from the TPM output (see genes_missing_length).",
      length(genes_missing_length), nrow(pb_counts)))
  }
  pb_counts <- pb_counts[genes_have_length, , drop = FALSE]
  len_kb    <- gene_lengths[rownames(pb_counts)] / 1000

  rate <- pb_counts / len_kb
  scale_per_donor <- Matrix::colSums(rate)
  scale_per_donor[scale_per_donor == 0] <- NA_real_
  tpm <- t(t(rate) / scale_per_donor * 1e6)

  list(tpm = tpm, donor_summary = donor_summary, genes_missing_length = genes_missing_length)
}

#' Write per-donor pseudobulk TPM outputs (pseudobulk_donor_tpm.csv,
#' pseudobulk_donor_summary.csv, and -- if any genes were dropped --
#' pseudobulk_genes_missing_length.txt) to out_dir.
write_pseudobulk_outputs <- function(pb, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  tpm_path <- file.path(out_dir, "pseudobulk_donor_tpm.csv")
  tpm_df   <- data.frame(gene = rownames(pb$tpm), pb$tpm, check.names = FALSE, stringsAsFactors = FALSE)
  write.csv(tpm_df, tpm_path, row.names = FALSE, quote = FALSE)
  message(sprintf("Per-donor pseudobulk TPM written: %s (%d genes x %d donors)",
                  tpm_path, nrow(pb$tpm), ncol(pb$tpm)))

  summary_path <- file.path(out_dir, "pseudobulk_donor_summary.csv")
  write.csv(pb$donor_summary, summary_path, row.names = FALSE, quote = FALSE)
  message("Per-donor cell-count summary written: ", summary_path)

  if (length(pb$genes_missing_length) > 0) {
    missing_path <- file.path(out_dir, "pseudobulk_genes_missing_length.txt")
    writeLines(pb$genes_missing_length, missing_path)
    message(sprintf("  %d gene(s) excluded (no length available) -> %s",
                    length(pb$genes_missing_length), missing_path))
  }

  invisible(list(tpm_path = tpm_path, summary_path = summary_path))
}
