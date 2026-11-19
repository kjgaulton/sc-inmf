#!/usr/bin/env Rscript
# ============================================================
# cluster_cells_by_factors.R
# Post-hoc step for ANY of the three pipelines (run_curated_nmf.R,
# run_spectra.py, run_liger_nmf.R): clusters cells on their latent-factor
# (program) scores to define discrete cell states / sub-types, then reports
#   (1) how much each program is used in each cluster, and
#   (2) how reproducible each cluster is across studies and samples.
#
# Reads <outdir>/cell_factor_scores.csv (cells x factors; first column is
# the cell id) and, if present, <outdir>/factor_summary.csv (used to drop the
# Spectra "background" factor). Study / sample labels come from cell
# metadata, supplied either as the original Seurat object (--seurat; only its
# @meta.data is used) or as a CSV (--metadata).
#
# Run it once per pipeline output directory -- i.e. once per cell type when
# the pipeline was run per cell type (LIGER --stratify_col writes one folder
# per cell type; point --outdir at each).
#
# ---- Method ----
#   1. Factor scores are z-scored per factor (--no_scale to skip), then each
#      cell's --cluster_k nearest neighbours are found (RANN::nn2).
#   2. A shared-nearest-neighbour graph is built (edge weight = Jaccard
#      overlap of two cells' neighbour sets; edges below --snn_prune are
#      dropped), the same construction Seurat uses.
#   3. Louvain community detection (igraph::cluster_louvain) at
#      --cluster_resolution (higher = more, smaller clusters).
#   4. Clusters smaller than --min_cluster_cells are dissolved: each of their
#      cells joins the majority cluster among its neighbours (or is labelled
#      "unassigned" if none of its neighbours are in a large cluster).
#   5. Clusters are named C1, C2, ... by decreasing size.
#
# ---- Reproducibility across studies / samples (composition-based) ----
# For each cluster, and separately for study and for sample:
#   n_groups_detected  groups with >= --min_cells_per_group cells in the cluster
#   max_fraction       largest share of the cluster's cells from ONE group
#                      (dominant_group names it)
#   norm_entropy       0-1 evenness of the cluster across groups AFTER
#                      correcting for group size: each group's contribution is
#                      the fraction of THAT group's cells that land in the
#                      cluster, so a big study can't make a cluster look
#                      "mixed" just by being big. 1 = every group contributes
#                      equally (relative to its size); 0 = a single group.
#   reproducible       TRUE if n_groups_detected >= --min_studies (studies) or
#                      --min_samples (samples) AND max_fraction <=
#                      --dominance_thresh. NA if the data contain fewer
#                      groups than that minimum (cannot be assessed).
# A cluster seen in only one study or driven by one sample is flagged
# reproducible = FALSE -- a likely batch / donor artifact rather than a
# shared cell state. This is a composition measure; it does not re-cluster
# each study independently.
#
# Usage:
#   Rscript cluster_cells_by_factors.R \
#       --outdir  /path/to/pipeline_output/ \
#       --seurat  /path/to/object.rds \
#       --study_col study --sample_col donor_demux \
#       [--out_dir /path/to/pipeline_output/clustering] \
#       [--cluster_k 20] [--cluster_resolution 0.5] [--snn_prune 0.0667] \
#       [--min_cluster_cells 20] [--no_scale] [--exclude_factors "F3,F7"] \
#       [--min_cells_per_group 10] [--min_studies 2] [--min_samples 3] \
#       [--dominance_thresh 0.8] [--top_programs 3] [--seed 42]
#
# Outputs (in --out_dir, default <outdir>/clustering):
#   cell_clusters.csv                 cell_id, cluster (+ study/sample labels)
#   cluster_summary.csv               one row per cluster: size, top programs,
#                                     study/sample reproducibility metrics
#   cluster_program_usage.csv         long: cluster x factor mean score,
#                                     mean z-score, rank within cluster
#   cluster_program_usage_z_wide.csv  cluster x factor mean z-score matrix
#   cluster_composition_<study|sample>.csv
#                                     long: cluster x group cell counts,
#                                     fraction of cluster, fraction of group
#   cluster_plots.pdf                 sizes, program-usage heatmap, and
#                                     study/sample composition
#   cluster_umaps.pdf                 page 1: UMAP coloured by cluster; then
#                                     one UMAP panel per program coloured by
#                                     its factor score (clipped 2nd-98th pct).
#                                     UMAP is computed on the factor scores
#                                     (uwot) unless --umap_source seurat
#   umap_coords.csv                   UMAP coordinates + cluster per cell
#   cluster_sample_proportions.csv    (with --phenotype_cols) sample x cluster counts/proportions
#   cluster_abundance_tests.csv       (with --phenotype_cols) altered-abundance tests per
#                                     cluster x phenotype term: log-odds, odds ratio, p,
#                                     fdr_term, p_overall / fdr_overall (any-level effect)
#   cluster_abundance.pdf             per-sample cluster proportions by phenotype
#   clustering_run_summary.txt        parameters and counts
#
# ---- Altered abundance (--phenotype_cols) ----
# Tested at the SAMPLE level (--sample_col), not per cell, so cells are not treated
# as replicates. For each cluster: quasi-binomial GLM of cells in / not in the
# cluster per sample ~ [--da_covariates] + phenotype. Categorical phenotypes give one
# row per non-reference level (odds ratio vs --da_reference or the first level);
# numeric phenotypes (>5 distinct values) give a per-unit trend. p_overall is an
# F-test of the phenotype as a whole; FDR is Benjamini-Hochberg across clusters.
# The phenotype (and covariates) must be constant within a sample; samples with
# fewer than --min_cells_per_sample assigned cells and levels with fewer than
# --min_samples_per_level samples are excluded. Note that sample size drives power:
# with few samples per group, treat results as exploratory.
#
# Requires: optparse, Matrix, igraph, RANN (igraph and RANN come with Seurat);
# --seurat also needs Seurat/SeuratObject (and Signac for multiome objects).
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(Matrix)
})

opt_list <- list(
  make_option("--outdir", type = "character", default = NULL,
              help = "Pipeline output directory containing cell_factor_scores.csv [required]"),
  make_option("--seurat", type = "character", default = NULL,
              help = "Seurat .rds the pipeline was run on; only its @meta.data is read (to get study/sample labels). Use this OR --metadata."),
  make_option("--metadata", type = "character", default = NULL,
              help = "CSV of cell metadata (cell ids in a 'cell_id' column, or in the first column). Alternative to --seurat."),
  make_option("--study_col", type = "character", default = NULL,
              help = "Metadata column identifying study/dataset [optional]"),
  make_option("--sample_col", type = "character", default = NULL,
              help = "Metadata column identifying sample/donor [optional]"),
  make_option("--out_dir", type = "character", default = NULL,
              help = "Output directory [default: <outdir>/clustering]"),
  make_option("--cluster_k", type = "integer", default = 20,
              help = "Nearest neighbours per cell for the SNN graph [default: 20]"),
  make_option("--cluster_resolution", type = "double", default = 0.5,
              help = "Louvain resolution; higher gives more, smaller clusters [default: 0.5]"),
  make_option("--snn_prune", type = "double", default = 1 / 15,
              help = "Drop SNN edges with Jaccard weight below this [default: 1/15]"),
  make_option("--min_cluster_cells", type = "integer", default = 20,
              help = "Dissolve clusters with fewer cells than this (cells join their neighbours' majority cluster); 0 disables [default: 20]"),
  make_option("--no_scale", action = "store_true", default = FALSE,
              help = "Cluster on raw factor scores instead of per-factor z-scores [default: off]"),
  make_option("--exclude_factors", type = "character", default = NULL,
              help = "Comma-separated factor names to leave out of clustering (the Spectra background factor is always left out) [default: none]"),
  make_option("--min_cells_per_group", type = "integer", default = 10,
              help = "Min cells a study/sample needs in a cluster to count as 'detected' there [default: 10]"),
  make_option("--min_studies", type = "integer", default = 2,
              help = "Studies a cluster must be detected in to be called reproducible [default: 2]"),
  make_option("--min_samples", type = "integer", default = 3,
              help = "Samples a cluster must be detected in to be called reproducible [default: 3]"),
  make_option("--dominance_thresh", type = "double", default = 0.8,
              help = "A cluster is not reproducible if one study/sample supplies more than this fraction of its cells [default: 0.8]"),
  make_option("--top_programs", type = "integer", default = 3,
              help = "Top programs (by mean z-score) listed per cluster in cluster_summary.csv [default: 3]"),
  make_option("--phenotype_cols", type = "character", default = NULL,
              help = "Comma-separated metadata columns (e.g. disease,sex,age) to test each cluster for altered abundance. Requires --sample_col; each value must be constant within a sample"),
  make_option("--da_covariates", type = "character", default = NULL,
              help = "Comma-separated sample-level metadata columns to adjust for in the abundance tests (e.g. sex,age,study) [default: none]"),
  make_option("--da_reference", type = "character", default = NULL,
              help = "Reference level per categorical phenotype, e.g. 'disease=control,sex=F' [default: first level alphabetically]"),
  make_option("--min_cells_per_sample", type = "integer", default = 20,
              help = "Samples with fewer assigned cells than this are left out of the abundance tests [default: 20]"),
  make_option("--min_samples_per_level", type = "integer", default = 3,
              help = "Phenotype levels with fewer samples than this are dropped from the abundance tests [default: 3]"),
  make_option("--umap_source", type = "character", default = "factors",
              help = "UMAP used in cluster_umaps.pdf: 'factors' = compute on the factor scores (uwot; default), 'seurat' = reuse a UMAP stored in --seurat, 'none' = skip UMAP plots"),
  make_option("--umap_reduction", type = "character", default = NULL,
              help = "Name of the Seurat reduction to use when --umap_source seurat [default: first of umap, wnn.umap, umap.rna found]"),
  make_option("--umap_n_neighbors", type = "integer", default = 30,
              help = "uwot n_neighbors when computing the UMAP [default: 30]"),
  make_option("--umap_min_dist", type = "double", default = 0.3,
              help = "uwot min_dist when computing the UMAP [default: 0.3]"),
  make_option("--max_umap_cells", type = "integer", default = 50000,
              help = "Randomly subsample to this many cells for the UMAP plots (keeps PDFs small); 0 = no limit [default: 50000]"),
  make_option("--programs_per_page", type = "integer", default = 12,
              help = "Program UMAP panels per PDF page [default: 12]"),
  make_option("--seed", type = "integer", default = 42,
              help = "Random seed [default: 42]")
)
opt <- parse_args(OptionParser(option_list = opt_list))

if (is.null(opt$outdir)) stop("--outdir is required", call. = FALSE)
scores_path <- file.path(opt$outdir, "cell_factor_scores.csv")
if (!file.exists(scores_path)) stop("cell_factor_scores.csv not found in --outdir: ", scores_path, call. = FALSE)
if (!is.null(opt$seurat) && !file.exists(opt$seurat)) stop("--seurat file not found: ", opt$seurat, call. = FALSE)
if (!is.null(opt$metadata) && !file.exists(opt$metadata)) stop("--metadata file not found: ", opt$metadata, call. = FALSE)
if ((!is.null(opt$study_col) || !is.null(opt$sample_col)) && is.null(opt$seurat) && is.null(opt$metadata)) {
  stop("--study_col/--sample_col need cell metadata: supply --seurat or --metadata.", call. = FALSE)
}
if (!is.null(opt$phenotype_cols) && (is.null(opt$sample_col) || (is.null(opt$seurat) && is.null(opt$metadata)))) {
  stop("--phenotype_cols requires --sample_col and cell metadata (--seurat or --metadata).", call. = FALSE)
}
if (!opt$umap_source %in% c("factors", "seurat", "none")) stop("--umap_source must be factors, seurat or none", call. = FALSE)
if (opt$umap_source == "seurat" && is.null(opt$seurat)) stop("--umap_source seurat requires --seurat", call. = FALSE)
if (opt$umap_source == "factors" && !requireNamespace("uwot", quietly = TRUE)) {
  stop("Package 'uwot' is required for --umap_source factors (installed with Seurat); or use --umap_source none.", call. = FALSE)
}
for (pkg in c("igraph", "RANN")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Package '", pkg, "' is required (it is installed with Seurat).", call. = FALSE)
}

out_dir <- if (!is.null(opt$out_dir)) opt$out_dir else file.path(opt$outdir, "clustering")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(opt$seed)

# ---- Load factor scores ---------------------------------------------------
sc <- read.csv(scores_path, check.names = FALSE, stringsAsFactors = FALSE)
id_col <- if ("cell_id" %in% names(sc)) "cell_id" else names(sc)[1]
cell_ids <- as.character(sc[[id_col]])
num_cols <- setdiff(names(sc)[vapply(sc, is.numeric, logical(1))], id_col)
X <- as.matrix(sc[, num_cols, drop = FALSE])
rownames(X) <- cell_ids
message(sprintf("Loaded factor scores: %d cells x %d factors", nrow(X), ncol(X)))

drop_f <- character(0)
fs_path <- file.path(opt$outdir, "factor_summary.csv")
if (file.exists(fs_path)) {
  fs <- read.csv(fs_path, stringsAsFactors = FALSE)
  if (all(c("factor", "is_background") %in% names(fs))) {
    drop_f <- fs$factor[which(as.logical(fs$is_background))]
  }
}
if (!is.null(opt$exclude_factors)) drop_f <- c(drop_f, trimws(strsplit(opt$exclude_factors, ",")[[1]]))
drop_f <- intersect(unique(drop_f), colnames(X))
if (length(drop_f) > 0) {
  message("Leaving out of clustering: ", paste(drop_f, collapse = ", "))
  X <- X[, setdiff(colnames(X), drop_f), drop = FALSE]
}
if (ncol(X) < 2) stop("Need at least 2 factors to cluster on.", call. = FALSE)

# ---- Load metadata and align to cells --------------------------------------
meta <- NULL
if (!is.null(opt$seurat)) {
  message("Reading cell metadata from Seurat object: ", opt$seurat)
  obj <- readRDS(opt$seurat)
  meta <- as.data.frame(obj@meta.data)
  if (opt$umap_source == "seurat") {
    red_names <- names(obj@reductions)
    rn <- if (!is.null(opt$umap_reduction)) opt$umap_reduction else red_names[which(red_names %in% c("umap", "wnn.umap", "umap.rna"))[1]]
    if (is.na(rn) || is.null(rn) || !rn %in% red_names) {
      stop("No UMAP reduction found in the Seurat object (available: ", paste(red_names, collapse = ", "),
           "). Use --umap_reduction or --umap_source factors.", call. = FALSE)
    }
    message("Using Seurat UMAP reduction: ", rn)
    e <- obj@reductions[[rn]]@cell.embeddings[, 1:2, drop = FALSE]
    e <- e[match(rownames(meta), rownames(e)), , drop = FALSE]
    meta$.UMAP_1 <- e[, 1]
    meta$.UMAP_2 <- e[, 2]
  }
  rm(obj)
} else if (!is.null(opt$metadata)) {
  meta <- read.csv(opt$metadata, check.names = FALSE, stringsAsFactors = FALSE)
  m_id <- if ("cell_id" %in% names(meta)) "cell_id" else names(meta)[1]
  rownames(meta) <- as.character(meta[[m_id]])
}
if (!is.null(meta)) {
  common <- intersect(rownames(X), rownames(meta))
  if (length(common) == 0) {
    # Fallback: scores carry bare barcodes while the object's cell names have a
    # "<sample>_" prefix. Match on the text after the last "_" (barcodes have none).
    bare <- sub("^.*_", "", rownames(meta))
    hit <- bare %in% rownames(X)
    if (any(hit) && anyDuplicated(bare[hit])) {
      stop("Score ids are bare barcodes, but ", sum(bare[hit] %in% bare[hit][duplicated(bare[hit])]),
           " object cells share a barcode with another sample, so they cannot be matched safely. ",
           "The pipeline's cell ids need to carry the sample prefix.", call. = FALSE)
    } else if (any(hit)) {
      message(sprintf("Cell ids matched after stripping the '<sample>_' prefix from the metadata ids (%d cells).", sum(hit)))
      meta <- meta[hit, , drop = FALSE]
      rownames(meta) <- bare[hit]
      common <- intersect(rownames(X), rownames(meta))
    }
  }
  if (length(common) == 0) {
    stop("No cell ids in common between cell_factor_scores.csv and the metadata.\n  scores ids   : ",
         paste(head(rownames(X), 3), collapse = ", "), "\n  metadata ids : ",
         paste(head(rownames(meta), 3), collapse = ", "), call. = FALSE)
  }
  if (length(common) < nrow(X)) {
    message(sprintf("WARNING: %d / %d scored cells not found in the metadata -- dropped.", nrow(X) - length(common), nrow(X)))
  }
  X <- X[rownames(X) %in% common, , drop = FALSE]
  meta <- meta[rownames(X), , drop = FALSE]
}
for (cc in c(opt$study_col, opt$sample_col)) {
  if (!is.null(cc) && !cc %in% colnames(meta)) {
    stop("Column '", cc, "' not found in metadata. Available: ", paste(colnames(meta), collapse = ", "), call. = FALSE)
  }
}

n <- nrow(X)
if (n < 50) stop("Too few cells (", n, ") to cluster.", call. = FALSE)

# ---- z-score helper ---------------------------------------------------------
zscore <- function(M) {
  mu  <- colMeans(M)
  sdv <- apply(M, 2, sd)
  sdv[!is.finite(sdv) | sdv == 0] <- NA_real_
  Z <- sweep(sweep(M, 2, mu, "-"), 2, sdv, "/")
  Z[!is.finite(Z)] <- 0
  Z
}
Z  <- zscore(X)
Xc <- if (opt$no_scale) X else Z

# ---- kNN -> SNN graph -> Louvain -------------------------------------------
k <- min(opt$cluster_k, n - 2)
message(sprintf("Finding %d nearest neighbours per cell ...", k))
nn_idx <- RANN::nn2(Xc, k = k + 1)$nn.idx          # n x (k+1); column 1 is the cell itself
A <- sparseMatrix(i = rep(seq_len(n), each = k + 1), j = as.vector(t(nn_idx)),
                  x = 1, dims = c(n, n))
message("Building shared-nearest-neighbour graph ...")
S  <- as(as(Matrix::tcrossprod(A), "generalMatrix"), "TsparseMatrix")
ii <- S@i + 1L
jj <- S@j + 1L
w  <- S@x / (2 * (k + 1) - S@x)                    # Jaccard overlap of neighbour sets
keep <- ii < jj & w >= opt$snn_prune
if (!any(keep)) stop("No SNN edges survive --snn_prune; lower --snn_prune or raise --cluster_k.", call. = FALSE)
W <- sparseMatrix(i = ii[keep], j = jj[keep], x = w[keep], dims = c(n, n))
g <- igraph::graph_from_adjacency_matrix(W, mode = "upper", weighted = TRUE)
rm(S, A, W, ii, jj, w, keep)

message(sprintf("Louvain clustering (resolution = %g) ...", opt$cluster_resolution))
lou <- igraph::cluster_louvain(g, weights = igraph::E(g)$weight, resolution = opt$cluster_resolution)
lab <- as.character(igraph::membership(lou))
message(sprintf("  %d raw clusters", length(unique(lab))))

# ---- Dissolve small clusters -------------------------------------------------
if (opt$min_cluster_cells > 0) {
  sizes <- table(lab)
  small <- names(sizes)[sizes < opt$min_cluster_cells]
  if (length(small) > 0) {
    message(sprintf("Dissolving %d cluster(s) smaller than %d cells (%d cells) ...",
                    length(small), opt$min_cluster_cells, sum(lab %in% small)))
    new_lab <- lab
    for (i in which(lab %in% small)) {
      neigh <- lab[nn_idx[i, -1]]
      neigh <- neigh[!(neigh %in% small)]
      new_lab[i] <- if (length(neigh) > 0) names(which.max(table(neigh))) else NA_character_
    }
    lab <- new_lab
  }
}

# ---- Name clusters by size ----------------------------------------------------
tab_sz  <- sort(table(lab[!is.na(lab)]), decreasing = TRUE)
cl_map  <- setNames(paste0("C", seq_along(tab_sz)), names(tab_sz))
cluster <- ifelse(is.na(lab), "unassigned", unname(cl_map[lab]))
cl_levels <- paste0("C", seq_along(tab_sz))
n_unassigned <- sum(cluster == "unassigned")
message(sprintf("Final: %d clusters (%d cells unassigned)", length(cl_levels), n_unassigned))

# ---- Program usage per cluster ------------------------------------------------
cl_idx <- split(seq_len(n), factor(cluster, levels = cl_levels))
mean_usage <- t(vapply(cl_idx, function(ix) colMeans(X[ix, , drop = FALSE]), numeric(ncol(X))))
mean_z     <- t(vapply(cl_idx, function(ix) colMeans(Z[ix, , drop = FALSE]), numeric(ncol(X))))
cl_n <- vapply(cl_idx, length, integer(1))

usage_long <- data.frame(
  cluster    = rep(rownames(mean_usage), times = ncol(mean_usage)),
  factor     = rep(colnames(mean_usage), each = nrow(mean_usage)),
  mean_usage = as.vector(mean_usage),
  mean_z     = as.vector(mean_z),
  stringsAsFactors = FALSE
)
usage_long$n_cells <- unname(cl_n[usage_long$cluster])
usage_long$rank_in_cluster <- ave(-usage_long$mean_z, usage_long$cluster,
                                  FUN = function(v) rank(v, ties.method = "first"))
usage_long <- usage_long[order(match(usage_long$cluster, cl_levels), usage_long$rank_in_cluster), ]

z_wide <- data.frame(cluster = rownames(mean_z), mean_z, check.names = FALSE, stringsAsFactors = FALSE)

top_programs <- vapply(cl_levels, function(cl) {
  v <- sort(mean_z[cl, ], decreasing = TRUE)
  paste(names(v)[seq_len(min(opt$top_programs, length(v)))], collapse = ";")
}, character(1))

# ---- Composition / reproducibility across groups ------------------------------
composition_for <- function(groups, level, min_n) {
  keep <- !is.na(groups) & groups != "" & cluster != "unassigned"
  if (sum(keep) == 0) return(NULL)
  tab <- table(factor(cluster[keep], levels = cl_levels), factor(as.character(groups[keep])))
  tab <- matrix(as.integer(tab), nrow = nrow(tab), dimnames = list(rownames(tab), colnames(tab)))
  G   <- ncol(tab)
  N_c <- rowSums(tab)
  N_g <- colSums(tab)
  frac_cluster <- tab / ifelse(N_c == 0, 1, N_c)
  frac_group   <- sweep(tab, 2, ifelse(N_g == 0, 1, N_g), "/")
  rs <- rowSums(frac_group)
  pn <- frac_group / ifelse(rs == 0, 1, rs)
  ent <- apply(pn, 1, function(p) { p <- p[p > 0]; if (length(p) == 0) NA_real_ else -sum(p * log(p)) })
  norm_ent <- if (G > 1) ent / log(G) else rep(NA_real_, nrow(tab))
  n_det <- rowSums(tab >= opt$min_cells_per_group)
  maxf  <- apply(frac_cluster, 1, max)
  dom   <- colnames(tab)[apply(tab, 1, which.max)]
  repro <- if (G < min_n) rep(NA, nrow(tab)) else (n_det >= min_n) & (maxf <= opt$dominance_thresh)

  metrics <- data.frame(cluster = rownames(tab), n_groups_total = G, n_groups_detected = n_det,
                        max_fraction = round(maxf, 4), dominant_group = dom,
                        norm_entropy = round(norm_ent, 4), reproducible = repro,
                        stringsAsFactors = FALSE)
  names(metrics)[-1] <- paste0(level, "_", names(metrics)[-1])
  long <- data.frame(
    cluster = rep(rownames(tab), times = G), group = rep(colnames(tab), each = nrow(tab)),
    n_cells = as.vector(tab), frac_of_cluster = round(as.vector(frac_cluster), 4),
    frac_of_group = round(as.vector(frac_group), 4), stringsAsFactors = FALSE
  )
  list(metrics = metrics, long = long, frac_group = frac_group, frac_cluster = frac_cluster, G = G)
}

comps <- list()
if (!is.null(opt$study_col)) {
  comps$study  <- composition_for(as.character(meta[[opt$study_col]]), "study", opt$min_studies)
}
if (!is.null(opt$sample_col)) {
  comps$sample <- composition_for(as.character(meta[[opt$sample_col]]), "sample", opt$min_samples)
}
comps <- Filter(Negate(is.null), comps)
if (length(comps) == 0) message("No study/sample columns given -- composition and reproducibility metrics skipped.")

# ---- Write tables ---------------------------------------------------------------
cell_out <- data.frame(cell_id = rownames(X), cluster = cluster, stringsAsFactors = FALSE)
if (!is.null(opt$study_col))  cell_out[[opt$study_col]]  <- as.character(meta[[opt$study_col]])
if (!is.null(opt$sample_col)) cell_out[[opt$sample_col]] <- as.character(meta[[opt$sample_col]])
write.csv(cell_out, file.path(out_dir, "cell_clusters.csv"), row.names = FALSE, quote = FALSE)

summ <- data.frame(cluster = cl_levels, n_cells = unname(cl_n[cl_levels]),
                   frac_cells = round(unname(cl_n[cl_levels]) / n, 4),
                   top_programs = unname(top_programs[cl_levels]),
                   top_program_mean_z = round(apply(mean_z, 1, max)[cl_levels], 3),
                   stringsAsFactors = FALSE)
for (nm in names(comps)) summ <- merge(summ, comps[[nm]]$metrics, by = "cluster", all.x = TRUE, sort = FALSE)
summ <- summ[order(match(summ$cluster, cl_levels)), ]
if (length(comps) > 0) {
  rep_cols <- paste0(names(comps), "_reproducible")
  summ$reproducible <- Reduce(`&`, lapply(rep_cols, function(cn) summ[[cn]]))
}
write.csv(summ, file.path(out_dir, "cluster_summary.csv"), row.names = FALSE, quote = FALSE)
write.csv(usage_long, file.path(out_dir, "cluster_program_usage.csv"), row.names = FALSE, quote = FALSE)
write.csv(z_wide, file.path(out_dir, "cluster_program_usage_z_wide.csv"), row.names = FALSE, quote = FALSE)
for (nm in names(comps)) {
  write.csv(comps[[nm]]$long, file.path(out_dir, paste0("cluster_composition_", nm, ".csv")),
            row.names = FALSE, quote = FALSE)
}

# ---- Plots (base graphics only) ---------------------------------------------------
plot_heat <- function(M, title, pal, zlim, digits = 1, xlab = "", ylab = "") {
  nr <- nrow(M); nc <- ncol(M)
  mb <- min(14, max(5, 0.6 * max(nchar(colnames(M)))))
  op <- par(mar = c(mb, 5, 3, 2)); on.exit(par(op))
  Zr <- t(M[nr:1, , drop = FALSE])
  image(seq_len(nc), seq_len(nr), Zr, col = pal, zlim = zlim, axes = FALSE,
        xlab = xlab, ylab = ylab, main = title)
  axis(1, at = seq_len(nc), labels = colnames(M), las = 2, cex.axis = if (nc > 40) 0.5 else 0.8)
  axis(2, at = seq_len(nr), labels = rev(rownames(M)), las = 1, cex.axis = 0.8)
  box()
  if (nr * nc <= 400) {
    text(rep(seq_len(nc), times = nr), rep(seq_len(nr), each = nc),
         labels = formatC(as.vector(Zr), format = "f", digits = digits), cex = 0.6)
  }
}

pdf(file.path(out_dir, "cluster_plots.pdf"), width = 11, height = 8)
op0 <- par(mar = c(5, 5, 3, 2))
barplot(cl_n[cl_levels], names.arg = cl_levels, col = "grey60", las = 2,
        ylab = "Cells", main = sprintf("Cluster sizes (%d cells, %d unassigned)", n, n_unassigned))
par(op0)

zcap <- max(1, min(3, max(abs(mean_z))))
plot_heat(mean_z, "Mean program usage per cluster (z-score of factor score)",
          colorRampPalette(c("#2166ac", "white", "#b2182b"))(101), c(-zcap, zcap),
          xlab = "Program (factor)")

for (nm in names(comps)) {
  cp <- comps[[nm]]
  plot_heat(cp$frac_group,
            sprintf("Fraction of each %s's cells found in each cluster (reproducible clusters span %ss)", nm, nm),
            colorRampPalette(c("white", "#d95f02"))(101), c(0, max(cp$frac_group, 0.01)),
            digits = 2, xlab = nm)
  if (cp$G <= 20) {
    op1 <- par(mar = c(5, 5, 3, 12), xpd = NA)
    barplot(t(cp$frac_cluster), col = hcl.colors(cp$G, "Dark 3"), las = 2, ylab = paste("Fraction of cluster from each", nm),
            main = paste("Cluster composition by", nm),
            legend.text = colnames(cp$frac_cluster),
            args.legend = list(x = "right", inset = c(-0.2, 0), bty = "n", cex = 0.7))
    par(op1)
  }
}
invisible(dev.off())

# ---- UMAP plots: clusters, then one panel per program ------------------------------
umap_done <- FALSE
if (opt$umap_source != "none") {
  um <- NULL
  if (opt$umap_source == "seurat") {
    um <- cbind(meta$.UMAP_1, meta$.UMAP_2)
    if (all(is.na(um))) { message("WARNING: no Seurat UMAP coordinates matched the scored cells -- UMAP plots skipped."); um <- NULL }
  } else {
    message("Computing UMAP on factor scores ...")
    set.seed(opt$seed)
    um <- uwot::umap(Xc, n_neighbors = min(opt$umap_n_neighbors, n - 1), min_dist = opt$umap_min_dist,
                     n_components = 2, verbose = FALSE)
  }
  if (!is.null(um)) {
    um <- as.matrix(um); rownames(um) <- rownames(X)
    write.csv(data.frame(cell_id = rownames(X), UMAP_1 = um[, 1], UMAP_2 = um[, 2], cluster = cluster),
              file.path(out_dir, "umap_coords.csv"), row.names = FALSE, quote = FALSE)

    set.seed(opt$seed)
    ok <- which(is.finite(um[, 1]) & is.finite(um[, 2]))
    if (opt$max_umap_cells > 0 && length(ok) > opt$max_umap_cells) ok <- sample(ok, opt$max_umap_cells)
    ptcex <- if (length(ok) > 20000) 0.2 else if (length(ok) > 5000) 0.3 else 0.5
    xr <- range(um[ok, 1]); yr <- range(um[ok, 2])

    pdf(file.path(out_dir, "cluster_umaps.pdf"), width = 11, height = 8.5)

    # Page 1: cells coloured by cluster, labelled at cluster medians
    cl_cols <- setNames(hcl.colors(max(length(cl_levels), 3), "Dark 3")[seq_along(cl_levels)], cl_levels)
    cl_cols <- c(cl_cols, unassigned = "grey80")
    op <- par(mar = c(4.5, 4.5, 3, 9), xpd = FALSE)
    plot(um[ok, 1], um[ok, 2], col = cl_cols[cluster[ok]], pch = 16, cex = ptcex,
         xlab = "UMAP 1", ylab = "UMAP 2",
         main = sprintf("Clusters (%d cells shown)", length(ok)))
    for (cl in cl_levels) {
      ix <- ok[cluster[ok] == cl]
      if (length(ix) > 0) text(median(um[ix, 1]), median(um[ix, 2]), cl, font = 2, cex = 0.9)
    }
    par(xpd = NA)
    legend(par("usr")[2], par("usr")[4], legend = cl_levels, col = cl_cols[cl_levels], pch = 16,
           pt.cex = 1.2, bty = "n", cex = 0.8, title = "Cluster")
    par(op)

    # Program panels: colour = factor score (clipped 2nd-98th percentile), low -> high on top
    prog_pal <- colorRampPalette(c("grey90", "#fdae61", "#d7191c", "#67001f"))(100)
    per_page <- max(1, opt$programs_per_page)
    nc_pg <- ceiling(sqrt(per_page * 1.4)); nr_pg <- ceiling(per_page / nc_pg)
    progs <- colnames(X)
    for (start in seq(1, length(progs), by = per_page)) {
      pg <- progs[start:min(start + per_page - 1, length(progs))]
      op <- par(mfrow = c(nr_pg, nc_pg), mar = c(2.2, 2.2, 2.2, 0.8), oma = c(0, 0, 2, 0), mgp = c(1.2, 0.3, 0), tcl = -0.2)
      for (pn in pg) {
        v <- X[ok, pn]
        lo <- quantile(v, 0.02, na.rm = TRUE); hi <- quantile(v, 0.98, na.rm = TRUE)
        if (!is.finite(hi - lo) || hi <= lo) { lo <- min(v, na.rm = TRUE); hi <- max(v, na.rm = TRUE) }
        vc <- pmin(pmax(v, lo), hi)
        bin <- if (hi > lo) pmax(1, pmin(100, 1 + floor(99 * (vc - lo) / (hi - lo)))) else rep(1, length(vc))
        o <- order(vc)
        plot(um[ok, 1][o], um[ok, 2][o], col = prog_pal[bin[o]], pch = 16, cex = ptcex,
             xlim = xr, ylim = yr, xlab = "", ylab = "", main = pn, cex.main = 0.9, cex.axis = 0.6)
      }
      mtext("Program usage on UMAP (factor score, clipped 2nd-98th percentile)", outer = TRUE, cex = 0.9)
      par(op)
    }
    invisible(dev.off())
    umap_done <- TRUE
    message("UMAP plots written: ", file.path(out_dir, "cluster_umaps.pdf"))
  }
}

# ---- Differential abundance of clusters by phenotype ----------------------------------
# Sample-level test (avoids treating cells as replicates): per cluster, a
# quasi-binomial GLM of (cells in cluster, cells not in cluster) per sample on the
# phenotype (+ covariates). Overall phenotype effect = F-test vs the model without it.
da_done <- FALSE
if (!is.null(opt$phenotype_cols)) {
  pheno_cols <- trimws(strsplit(opt$phenotype_cols, ",")[[1]])
  cov_cols   <- if (!is.null(opt$da_covariates)) trimws(strsplit(opt$da_covariates, ",")[[1]]) else character(0)
  ref_map <- character(0)
  if (!is.null(opt$da_reference)) {
    kv <- strsplit(trimws(strsplit(opt$da_reference, ",")[[1]]), "=")
    ref_map <- setNames(vapply(kv, function(x) paste(x[-1], collapse = "="), character(1)), vapply(kv, `[`, character(1), 1))
  }
  bad <- setdiff(c(pheno_cols, cov_cols), colnames(meta))
  if (length(bad) > 0) stop("Metadata column(s) not found for abundance tests: ", paste(bad, collapse = ", "), call. = FALSE)

  samp <- as.character(meta[[opt$sample_col]])
  ok_cell <- cluster != "unassigned" & !is.na(samp) & samp != ""
  cnt <- table(factor(samp[ok_cell]), factor(cluster[ok_cell], levels = cl_levels))
  cnt <- matrix(as.integer(cnt), nrow = nrow(cnt), dimnames = dimnames(cnt))
  tot <- rowSums(cnt)
  keep_s <- tot >= opt$min_cells_per_sample
  message(sprintf("\nAbundance tests: %d / %d samples have >= %d assigned cells", sum(keep_s), length(keep_s), opt$min_cells_per_sample))
  cnt <- cnt[keep_s, , drop = FALSE]; tot <- tot[keep_s]
  props <- cnt / tot

  sample_value <- function(col) {
    v <- as.character(meta[[col]][ok_cell]); s <- samp[ok_cell]
    out <- vapply(split(v, s), function(x) {
      u <- unique(x[!is.na(x)])
      if (length(u) == 1) u else if (length(u) == 0) NA_character_ else "__VARIES__"
    }, character(1))
    out[rownames(cnt)]
  }
  is_numeric_col <- function(col) is.numeric(meta[[col]]) && length(unique(stats::na.omit(meta[[col]]))) > 5

  prop_long <- data.frame(sample = rep(rownames(cnt), times = ncol(cnt)), cluster = rep(colnames(cnt), each = nrow(cnt)),
                          n_cells = as.vector(cnt), n_sample_cells = rep(tot, times = ncol(cnt)),
                          proportion = round(as.vector(props), 5), stringsAsFactors = FALSE)
  write.csv(prop_long, file.path(out_dir, "cluster_sample_proportions.csv"), row.names = FALSE, quote = FALSE)

  da_res <- list(); da_plot <- list()
  for (pc in pheno_cols) {
    sv <- sample_value(pc)
    if (any(sv == "__VARIES__", na.rm = TRUE)) {
      message("  Skipping '", pc, "': value varies within a sample (needs a sample-level phenotype)."); next
    }
    num <- is_numeric_col(pc)
    df <- data.frame(sample = rownames(cnt), tot = tot, stringsAsFactors = FALSE)
    df$pheno <- if (num) suppressWarnings(as.numeric(sv)) else sv
    cov_terms <- character(0)
    for (j in seq_along(cov_cols)) {
      cv <- sample_value(cov_cols[j])
      if (any(cv == "__VARIES__", na.rm = TRUE)) { message("  Dropping covariate '", cov_cols[j], "': varies within a sample."); next }
      nm <- paste0("cov", j)
      df[[nm]] <- if (is_numeric_col(cov_cols[j])) suppressWarnings(as.numeric(cv)) else factor(cv)
      cov_terms <- c(cov_terms, nm)
    }
    df <- df[stats::complete.cases(df), , drop = FALSE]
    if (!num) {
      lv_n <- table(df$pheno)
      df <- df[df$pheno %in% names(lv_n)[lv_n >= opt$min_samples_per_level], , drop = FALSE]
      lv <- sort(unique(df$pheno))
      if (length(lv) < 2) { message("  Skipping '", pc, "': fewer than 2 levels with >= ", opt$min_samples_per_level, " samples."); next }
      ref <- if (!is.na(ref_map[pc]) && ref_map[pc] %in% lv) ref_map[[pc]] else lv[1]
      df$pheno <- relevel(factor(df$pheno, levels = lv), ref = ref)
    } else {
      ref <- NA_character_
      if (nrow(df) < 5) { message("  Skipping '", pc, "': fewer than 5 samples."); next }
    }
    for (cv in cov_terms) if (is.factor(df[[cv]])) df[[cv]] <- droplevels(df[[cv]])
    message(sprintf("  %s: %d samples (%s)%s", pc, nrow(df), if (num) "numeric" else paste(levels(df$pheno), collapse = " vs "),
                    if (length(cov_terms)) paste0(", adjusted for ", paste(cov_cols[match(cov_terms, paste0("cov", seq_along(cov_cols)))], collapse = ", ")) else ""))
    rhs0 <- if (length(cov_terms)) paste(cov_terms, collapse = " + ") else "1"
    f0 <- as.formula(paste("cbind(k, nk) ~", rhs0))
    f1 <- as.formula(paste("cbind(k, nk) ~", rhs0, "+ pheno"))

    rows <- list()
    for (cl in cl_levels) {
      dat <- df
      dat$k <- cnt[dat$sample, cl]; dat$nk <- dat$tot - dat$k
      if (sum(dat$k) == 0 || sum(dat$nk) == 0) next
      fit1 <- tryCatch(suppressWarnings(glm(f1, family = quasibinomial, data = dat)), error = function(e) NULL)
      fit0 <- tryCatch(suppressWarnings(glm(f0, family = quasibinomial, data = dat)), error = function(e) NULL)
      if (is.null(fit1) || is.null(fit0)) next
      sm <- tryCatch(summary(fit1)$coefficients, error = function(e) NULL)
      if (is.null(sm)) next
      pr <- grep("^pheno", rownames(sm))
      if (length(pr) == 0) next
      p_overall <- tryCatch(suppressWarnings(anova(fit0, fit1, test = "F"))[["Pr(>F)"]][2], error = function(e) NA_real_)
      prop_cl <- dat$k / dat$tot
      for (r in pr) {
        term <- if (num) "per_unit_increase" else sub("^pheno", "", rownames(sm)[r])
        rows[[length(rows) + 1]] <- data.frame(
          phenotype = pc, cluster = cl, term = term, reference = ref, n_samples = nrow(dat),
          estimate_logodds = sm[r, 1], odds_ratio = exp(sm[r, 1]), se = sm[r, 2], t_value = sm[r, 3],
          p_term = sm[r, 4], p_overall = p_overall,
          mean_prop_reference = if (num) NA_real_ else mean(prop_cl[dat$pheno == ref]),
          mean_prop_term = if (num) NA_real_ else mean(prop_cl[dat$pheno == term]),
          stringsAsFactors = FALSE)
      }
    }
    if (length(rows) == 0) { message("  No testable clusters for '", pc, "'."); next }
    r <- do.call(rbind, rows)
    r$fdr_term <- p.adjust(r$p_term, method = "BH")
    po <- r[!duplicated(r$cluster), c("cluster", "p_overall")]
    po$fdr_overall <- p.adjust(po$p_overall, method = "BH")
    r$fdr_overall <- po$fdr_overall[match(r$cluster, po$cluster)]
    da_res[[pc]] <- r
    da_plot[[pc]] <- list(df = df, num = num, fdr = setNames(po$fdr_overall, po$cluster))
  }

  if (length(da_res) > 0) {
    da_all <- do.call(rbind, da_res)
    da_all <- da_all[order(da_all$phenotype, da_all$p_term), ]
    write.csv(da_all, file.path(out_dir, "cluster_abundance_tests.csv"), row.names = FALSE, quote = FALSE)

    pdf(file.path(out_dir, "cluster_abundance.pdf"), width = 11, height = 8.5)
    for (pc in names(da_plot)) {
      dp <- da_plot[[pc]]; d <- dp$df
      cls <- intersect(cl_levels, names(dp$fdr))
      for (st in seq(1, length(cls), by = 12)) {
        pg <- cls[st:min(st + 11, length(cls))]
        op <- par(mfrow = c(3, 4), mar = c(4, 4, 2.5, 0.8), oma = c(0, 0, 2, 0))
        for (cl in pg) {
          y <- props[d$sample, cl]
          ttl <- sprintf("%s (FDR %s)", cl, formatC(dp$fdr[[cl]], format = "g", digits = 2))
          if (dp$num) {
            plot(d$pheno, y, pch = 16, xlab = pc, ylab = "Proportion of sample", main = ttl, cex.main = 0.9)
            if (length(unique(d$pheno)) > 1) abline(lm(y ~ d$pheno), col = "#b2182b")
          } else {
            boxplot(y ~ d$pheno, outline = FALSE, xlab = "", ylab = "Proportion of sample", main = ttl, cex.main = 0.9, las = 2, cex.axis = 0.7)
            stripchart(y ~ d$pheno, vertical = TRUE, method = "jitter", pch = 16, cex = 0.6, add = TRUE, col = "#00000080")
          }
        }
        mtext(paste("Cluster abundance by", pc, "(each point = one sample)"), outer = TRUE, cex = 0.9)
        par(op)
      }
    }
    invisible(dev.off())
    da_done <- TRUE
    message("Abundance tests written: ", file.path(out_dir, "cluster_abundance_tests.csv"))
    sg <- da_all[!is.na(da_all$fdr_term) & da_all$fdr_term < 0.05, ]
    message(sprintf("  %d cluster x term test(s) at fdr_term < 0.05", nrow(sg)))
  } else {
    message("No abundance tests could be run.")
  }
}

# ---- Run summary ------------------------------------------------------------------
writeLines(c(
  "================================================================",
  " CLUSTERING ON LATENT FACTORS -- RUN SUMMARY",
  sprintf(" Generated : %s", format(Sys.time())),
  sprintf(" Outdir    : %s", normalizePath(opt$outdir)),
  "================================================================",
  sprintf("cells clustered: %d (unassigned: %d)", n, n_unassigned),
  sprintf("factors used: %d (%s)", ncol(X), paste(colnames(X), collapse = ", ")),
  sprintf("clusters: %d", length(cl_levels)),
  sprintf("cluster_k = %d, cluster_resolution = %g, snn_prune = %g, min_cluster_cells = %d, scaled = %s, seed = %d",
          k, opt$cluster_resolution, opt$snn_prune, opt$min_cluster_cells, !opt$no_scale, opt$seed),
  sprintf("study_col = %s, sample_col = %s", ifelse(is.null(opt$study_col), "NULL", opt$study_col),
          ifelse(is.null(opt$sample_col), "NULL", opt$sample_col)),
  sprintf("phenotype_cols = %s, da_covariates = %s (tests written: %s)", ifelse(is.null(opt$phenotype_cols), "NULL", opt$phenotype_cols),
          ifelse(is.null(opt$da_covariates), "NULL", opt$da_covariates), da_done),
  sprintf("umap_source = %s (plots written: %s), max_umap_cells = %d", opt$umap_source, umap_done, opt$max_umap_cells),
  sprintf("min_cells_per_group = %d, min_studies = %d, min_samples = %d, dominance_thresh = %g",
          opt$min_cells_per_group, opt$min_studies, opt$min_samples, opt$dominance_thresh)
), file.path(out_dir, "clustering_run_summary.txt"))

message("\nDone. Outputs in: ", out_dir)
if ("reproducible" %in% names(summ)) {
  message(sprintf("  %d / %d clusters pass the reproducibility checks (NA = could not be assessed).",
                  sum(summ$reproducible, na.rm = TRUE), nrow(summ)))
}
