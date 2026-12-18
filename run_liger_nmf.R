#!/usr/bin/env Rscript
# run_liger_nmf.R
# -----------------------------------------------------------------------
# Curated-state-guided LIGER (iNMF) pipeline for single-cell RNA-seq data.
#
# Mirrors run_spectra.py's CLI, preprocessing filters, and output/
# diagnostic schema exactly, using rliger's integrative NMF (iNMF) instead
# of SPECTRA or seeded NMF. See README.md "LIGER Pipeline" for the design
# rationale, in particular:
#
#   * LIGER has no native gene-set prior. Curated signatures do NOT seed
#     the factorization AND factors are NOT forced/renamed to match a
#     curated state -- iNMF runs fully unsupervised at rank k (default:
#     number of curated states), and factors keep generic names
#     ("<prefix>_factor<i>", see --factor_prefix). Instead,
#     factor_signature_correlations.csv reports how strongly every factor
#     correlates with every curated state (see
#     compute_factor_signature_correlations() in nmf_liger_utils.R) --
#     a many-to-many report, not a 1:1 label.
#   * --batch_col (optional) splits cells into per-study/batch datasets
#     for LIGER's cross-dataset integration. Off by default (single
#     dataset), so default behavior matches run_spectra.py's single-pass
#     design.
#   * --stratify_col (optional) loops the entire pipeline separately per
#     value of a metadata column (e.g. cell_type), writing outputs to
#     <outdir>/<value>/ subdirectories, and using the stratum value as the
#     factor-name prefix (e.g. "Alpha_factor1") unless --factor_prefix is
#     set explicitly. Off by default.
#   * --auto_k (optional) enables the stability-based rank search from
#     the original user-supplied script; off by default (rank = n_states).
#
# Outputs (per run/stratum; mostly identical filenames/schema to
# run_spectra.py, except factor_signature_correlations.csv replaces
# qc_signature_score_correlation.csv -- see nmf_liger_utils.R):
#   cell_factor_scores.csv, factor_gene_programs.csv,
#   top_genes_per_factor.csv, factor_summary.csv,
#   qc_factor_factor_correlation.csv, factor_signature_correlations.csv,
#   qc_technical_correlations.csv, run_summary.txt
#
# Usage:
#   Rscript run_liger_nmf.R \
#     --seurat      path/to/object.rds \
#     --signatures  path/to/signatures.gmt \
#     --outdir      path/to/output_dir \
#     [options]
#
# (Use --h5ad path/to/data.h5ad instead of --seurat for AnnData input; the
# format is auto-detected and everything else is identical.)
# See Rscript run_liger_nmf.R --help for all options.
# -----------------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(rliger)
})

# ---- Argument parsing (names mirror run_spectra.py exactly where shared) ----

option_list <- list(

  # Required (same as Spectra/NMF)
  make_option(c("--seurat", "-s"), type = "character", default = NULL,
              help = "[REQUIRED, or --h5ad] Path to Seurat object (.rds)"),
  make_option(c("--h5ad", "-a"), type = "character", default = NULL,
              help = paste("[REQUIRED, or --seurat] Path to AnnData file (.h5ad). Input format is",
                           "auto-detected: --h5ad (or a --seurat path ending in .h5ad) is read as",
                           "AnnData; anything else as a Seurat .rds. For h5ad, --assay is ignored",
                           "and --umi_col/--mito_col refer to obs columns.")),
  make_option(c("--signatures", "-g"), type = "character", default = NULL,
              help = paste("[REQUIRED] Path to GMT file (.gmt).",
                           "Format per row: name<TAB>description<TAB>gene1,gene2,...")),
  make_option(c("--outdir", "-o"), type = "character", default = "liger_output",
              help = "Output directory [default: liger_output]"),

  # QC blacklist (optional; off by default)
  make_option("--blacklist_gmt", type = "character", default = NULL,
              help = paste("Optional path to a GMT file of technical/QC 'bad cell' signatures",
                           "(e.g. dissociation stress, ambient RNA contamination) to check factors",
                           "against, in addition to --signatures. Same format as --signatures.",
                           "Every factor is compared against every blacklist entry (many-to-many;",
                           "never restricted by --celltype_label). Writes",
                           "qc_blacklist_correlations.csv. Off by default.")),

  make_option("--blacklist_identity_pattern", type = "character", default = "identity|lineage",
              help = paste("Regex (case-insensitive) identifying which --blacklist_gmt entries are",
                           "cell-type identity/lineage marker sets rather than true technical/QC",
                           "artifact signatures. A factor is never flagged against an",
                           "identity/lineage entry that matches its OWN best-matching curated state",
                           "(real biology, not a technical confound) -- it is still compared",
                           "against that entry for every OTHER factor. Matched against each",
                           "signature's name and description. [default: \"identity|lineage\"]")),

  make_option("--blacklist_celltypes_key", type = "character", default = "celltypes",
              help = paste("Description field name (e.g. 'celltypes=alpha,beta,delta') an",
                           "identity/lineage blacklist entry can use to explicitly declare which",
                           "cell type(s) it covers. Recommended for any entry covering more than",
                           "one cell type (e.g. a combined 'pan-endocrine' identity set), since",
                           "fuzzy name/description matching alone can't reliably tell those apart.",
                           "Falls back to fuzzy matching for entries without this field.",
                           "[default: \"celltypes\"]")),

  # Cross-cell-type contamination QC (optional)
  make_option("--curated_celltype_key", type = "character", default = "cell_type",
              help = paste("Description field name (e.g. 'cell_type=hepatocyte') each entry in",
                           "--signatures (the curated-state GMT) must use to declare its own cell",
                           "type, so factors can be checked for enrichment in curated states from",
                           "OTHER cell types -- a strong match suggests contamination (ambient",
                           "RNA, doublets), not real biology. Writes",
                           "qc_crosscelltype_correlations.csv. Unlike blacklist_celltypes_key,",
                           "there is NO fuzzy-matching fallback: states missing this field are",
                           "excluded from the check. [default: \"cell_type\"]")),
  make_option("--contamination_thresh", type = "double", default = 0.5,
              help = paste("Correlation (gene-loading OR cell-score, whichever is higher) above",
                           "which a factor's match to an OTHER cell type's curated state is",
                           "flagged as possible contamination. This flag DOES count toward",
                           "n_flags/overall_verdict in summarize_factors.R, unlike the blacklist",
                           "and curated-state-similarity checks. [default: 0.5]")),
  make_option("--identity_key", type = "character", default = "identity",
              help = paste("Description field name each entry in --signatures can use to declare",
                           "itself a shared/non-identity program (e.g. ER stress, hypoxia, cell",
                           "cycle) via 'identity=false', excluding it as a cross-cell-type",
                           "contamination target for EVERY factor -- a factor legitimately",
                           "expressing a shared program in another cell type isn't contamination.",
                           "No field, or any value other than false/0/no (case-insensitive), means",
                           "identity=true (no change from prior behavior). [default: \"identity\"]")),

  # Technical correlation variable restriction (optional)
  make_option("--technical_vars_file", type = "character", default = NULL,
              help = paste("Optional path to a text file listing metadata column names",
                           "(one per line, '#' comments allowed) to test in",
                           "qc_technical_correlations.csv. Default: auto-detect and test every",
                           "usable numeric metadata column.")),
  make_option("--technical_exclude_pattern", type = "character", default = NULL,
              help = paste("Optional regex (case-insensitive) matched against metadata column",
                           "names; matching columns are excluded from qc_technical_correlations.csv",
                           "entirely -- e.g. disease/condition covariates (diabetes status, disease",
                           "stage) that aren't technical confounds and shouldn't be flagged as one.",
                           "Applied whether columns come from auto-detection or",
                           "--technical_vars_file. [default: NULL, no exclusion]")),

  # Seurat extraction (same as Spectra)
  make_option("--assay", type = "character", default = "RNA",
              help = "Seurat assay to use [default: RNA]"),
  make_option("--layer", type = "character", default = NULL,
              help = paste("Layer/slot to extract. LIGER requires raw counts. [default: 'counts' for",
                           "Seurat; for h5ad, adata.X unless a layers entry is named here]")),

  # Cell subset (same as Spectra/NMF)
  make_option("--subset_col", type = "character", default = NULL,
              help = "Optional: metadata column to subset cells (e.g. cell_type)"),
  make_option("--subset_val", type = "character", default = NULL,
              help = "Value(s) in --subset_col to keep (comma-separated)"),

  # Cell QC filters (same as Spectra)
  make_option("--min_umi", type = "double", default = NULL,
              help = "Minimum UMI count per cell (default: no filter)"),
  make_option("--max_umi", type = "double", default = NULL,
              help = "Maximum UMI count per cell (default: no filter)"),
  make_option("--max_mito", type = "double", default = NULL,
              help = "Maximum percent mitochondrial reads, 0-100 (default: no filter)"),
  make_option("--umi_col", type = "character", default = "nCount_RNA",
              help = "Metadata column for UMI counts [default: nCount_RNA]"),
  make_option("--mito_col", type = "character", default = "percent.mt",
              help = "Metadata column for mito percent [default: percent.mt]"),

  # Subsampling (same as Spectra)
  make_option("--max_cells", type = "integer", default = NULL,
              help = "Subsample to at most N cells after QC (default: keep all)"),

  # Gene/cell thresholds (same as Spectra)
  make_option("--min_cells_per_gene", type = "integer", default = 10,
              help = "Min cells a gene must be detected in [default: 10]"),
  make_option("--min_genes_per_cell", type = "integer", default = 200,
              help = "Min genes a cell must express [default: 200]"),

  # Normalization (same flag as Spectra; NOTE: LIGER's own normalize()
  # does library-size scaling internally and does not take a
  # user-configurable scale factor -- this value is recorded in
  # run_summary.txt for parity/documentation but does not alter LIGER's
  # normalization step).
  make_option("--scale_factor", type = "double", default = 10000,
              help = paste("Library-size scale factor [default: 10000].",
                           "NOTE: only used for --n_hvg ranking; LIGER's own",
                           "normalize() step is unaffected by this value.")),

  # Gene exclusion (same as Spectra)
  make_option("--no_filter_mt", action = "store_true", default = FALSE,
              help = "Keep mitochondrial genes (^MT-) in the analysis"),
  make_option("--no_filter_ribo", action = "store_true", default = FALSE,
              help = "Keep ribosomal genes (^RPL, ^RPS, ^MRPL, ^MRPS) in the analysis"),

  # HVG (same as Spectra)
  make_option("--n_hvg", type = "integer", default = NULL,
              help = paste("Restrict to the N most variable genes (top-N by variance,",
                           "signature genes always retained), forced as LIGER's variable",
                           "feature set. Default: no HVG filter (falls back to LIGER's",
                           "own selectGenes() -- see README for the parity caveat).")),

  # Reproducibility (same as Spectra)
  make_option("--rng_seed", type = "integer", default = 42,
              help = "Random seed for reproducibility [default: 42]"),

  # Summary (same as Spectra)
  make_option("--n_top_genes", type = "integer", default = 50,
              help = "Number of top genes per factor to report [default: 50]"),

  # --- LIGER-specific (map to Spectra's --lam / --n_factors / --n_iter) ---
  make_option("--lam", type = "double", default = 5,
              help = paste("iNMF regularization strength (lambda). NOTE: semantically",
                           "different from Spectra's --lam (gene-set prior weight) --",
                           "this controls the dataset-alignment penalty [default: 5]")),
  make_option("--n_factors", type = "integer", default = NULL,
              help = "Number of LIGER factors (rank k). Default: number of curated states."),
  make_option("--n_iter", type = "integer", default = 30,
              help = "Max iNMF ALS iterations [default: 30] (LIGER's own scale, not Spectra's epochs)"),
  make_option("--cell_type_col", type = "character", default = NULL,
              help = paste("Accepted for CLI parity with Spectra; recorded in run_summary.txt.",
                           "LIGER has no cell-type-aware joint model -- use --stratify_col",
                           "for per-cell-type separate runs instead.")),

  # --- Factor naming (new; LIGER factors are never renamed to a curated
  # state -- see factor_signature_correlations.csv instead) ---
  make_option("--factor_prefix", type = "character", default = NULL,
              help = paste("Prefix for generic factor names: '<prefix>_factor1', '<prefix>_factor2', ...",
                           "Default: 'Factor', or the --stratify_col value when stratifying",
                           "(e.g. 'Alpha_factor1') unless overridden here.")),

  # --- Cell-type-restricted signature matching (new) ---
  make_option("--celltype_label", type = "character", default = NULL,
              help = paste("Restrict factor<->signature matching (factor_signature_correlations.csv,",
                           "factor_summary.csv's overlap_coef) to curated states whose NAME contains",
                           "this cell type (case-insensitive substring token match, e.g. 'alpha' matches",
                           "'pancreas_alpha_cell_...'). Default: NULL when not stratifying (compare",
                           "against all states); when --stratify_col is set, defaults to the current",
                           "stratum's value automatically unless overridden here.")),

  # --- LIGER batch integration (new; off by default) ---
  make_option("--batch_col", type = "character", default = NULL,
              help = paste("Metadata column identifying study/batch for LIGER's",
                           "cross-dataset integration. Default: NULL (single dataset,",
                           "no integration -- matches Spectra's single-pass behavior).")),
  make_option("--min_cells_per_batch", type = "integer", default = 30,
              help = "Drop batches with fewer than this many cells [default: 30]"),

  # --- Stratified per-group runs (new; off by default) ---
  make_option("--stratify_col", type = "character", default = NULL,
              help = paste("Metadata column to loop over, running the full pipeline",
                           "separately per value and writing to <outdir>/<value>/.",
                           "Default: NULL (single run, flat outdir).")),
  make_option("--min_cells_per_stratum", type = "integer", default = 500,
              help = "Skip a stratum if it has fewer than this many cells [default: 500]"),
  make_option("--max_cells_per_stratum", type = "integer", default = NULL,
              help = "Cap cells per stratum before QC (default: no cap)"),

  # --- Automatic rank selection (new; off by default) ---
  make_option("--auto_k", action = "store_true", default = FALSE,
              help = "Enable stability-based automatic rank search (expensive; off by default)"),
  make_option("--k_grid_min", type = "integer", default = 10,
              help = "Auto-k grid lower bound [default: 10]"),
  make_option("--k_grid_max", type = "integer", default = 24,
              help = "Auto-k grid upper bound [default: 24]"),
  make_option("--k_grid_step", type = "integer", default = 2,
              help = "Auto-k grid step [default: 2]"),
  make_option("--k_grid_reps", type = "integer", default = 10,
              help = "Repeats per k for stability scoring [default: 10]"),

  # --- Diagnostics (same as Spectra) ---
  make_option("--skip_diagnostics", action = "store_true", default = FALSE,
              help = "Skip running plot_diagnostics.R after the pipeline completes"),
  make_option("--diag_meta_cols", type = "character", default = NULL,
              help = "Comma-separated metadata columns to plot on UMAP in the diagnostic PDF"),
  make_option("--diag_n_top", type = "integer", default = 20,
              help = "Top N genes per factor in diagnostic bar charts [default: 20]"),
  make_option("--diag_max_cells", type = "integer", default = 5000,
              help = "Max cells for violin plots in the diagnostic PDF [default: 5000]"),

  # --- Per-donor pseudobulk TPM (optional; off by default) ---
  make_option("--donor_col", type = "character", default = NULL,
              help = paste("Metadata column identifying donor/subject. If set, writes a",
                           "per-donor pseudobulk TPM table for EVERY gene",
                           "(pseudobulk_donor_tpm.csv) -- not just the HVG/MT/blacklist-",
                           "restricted genes used for iNMF -- computed per run (i.e. per",
                           "stratum, when --stratify_col is set) from that run's QC'd cell",
                           "population (post --min_umi/--max_umi/--max_mito, pre HVG/gene-",
                           "exclusion). Requires --genome. [default: NULL, off]")),
  make_option("--genome", type = "character", default = NULL,
              help = paste("Genome build for gene-length lookup (TPM normalization), e.g. hg38,",
                           "hg19, mm10, mm39. Required if --donor_col is set. A matching GENCODE",
                           "GTF is downloaded once and cached under --gene_length_cache_dir.")),
  make_option("--gene_length_cache_dir", type = "character", default = "gene_length_cache",
              help = paste("Directory to cache the gene-length reference (downloaded once per",
                           "genome, reused across runs/strata/cell types) [default: gene_length_cache]")),
  make_option("--gtf_url", type = "character", default = NULL,
              help = "Override GTF download URL for --genome (required for builds without a built-in GENCODE URL)"),
  make_option("--min_cells_per_donor", type = "integer", default = 10,
              help = paste("Donors with fewer cells than this are still included in",
                           "pseudobulk_donor_tpm.csv but flagged low_cells=TRUE in",
                           "pseudobulk_donor_summary.csv [default: 10]"))
)

parser <- OptionParser(
  usage       = "%prog [options]",
  description = "\nCurated-state-guided LIGER (iNMF) on single-cell profiles.\n",
  option_list = option_list
)
opt <- parse_args(parser)

# ---- Validate required inputs ------------------------------------------

if (is.null(opt$seurat) && is.null(opt$h5ad)) { print_help(parser); stop("--seurat or --h5ad is required.", call. = FALSE) }
# Input format detection: --h5ad, or a .h5ad path given via --seurat, means AnnData.
input_path <- if (!is.null(opt$h5ad)) opt$h5ad else opt$seurat
is_h5ad    <- !is.null(opt$h5ad) || grepl("\\.h5ad$", opt$seurat, ignore.case = TRUE)
if (!is_h5ad && is.null(opt$layer)) opt$layer <- "counts"
if (is.null(opt$signatures)) { print_help(parser); stop("--signatures is required.", call. = FALSE) }
if (!is.null(opt$donor_col) && is.null(opt$genome)) {
  stop("--genome is required when --donor_col is set (needed for gene-length/TPM normalization).",
       call. = FALSE)
}
if (!file.exists(input_path))     stop("Input file not found: ", input_path, call. = FALSE)
if (!file.exists(opt$signatures)) stop("Signatures file not found: ", opt$signatures, call. = FALSE)
if (!is.null(opt$blacklist_gmt) && !file.exists(opt$blacklist_gmt))
  stop("Blacklist GMT file not found: ", opt$blacklist_gmt, call. = FALSE)
if (!is.null(opt$technical_vars_file) && !file.exists(opt$technical_vars_file))
  stop("Technical vars file not found: ", opt$technical_vars_file, call. = FALSE)

opt$outdir <- normalizePath(opt$outdir, mustWork = FALSE)
if (!dir.exists(opt$outdir)) dir.create(opt$outdir, recursive = TRUE)
test_file <- file.path(opt$outdir, ".write_test")
tryCatch({ writeLines("", test_file); file.remove(test_file) },
        error = function(e) stop("Output directory is not writable: ", opt$outdir, call. = FALSE))

# ---- Source utilities ---------------------------------------------------

.args      <- commandArgs(trailingOnly = FALSE)
.file_flag <- grep("^--file=", .args, value = TRUE)
script_dir <- if (length(.file_flag) > 0) {
  normalizePath(dirname(sub("^--file=", "", .file_flag[1])))
} else getwd()

source(file.path(script_dir, "nmf_utils.R"))        # shared preprocessing
source(file.path(script_dir, "nmf_liger_utils.R"))  # LIGER-specific

# ---- Load inputs ---------------------------------------------------------

message("\n=== Curated-State LIGER (iNMF) Pipeline ===\n")
message("Loading gene signatures...")
signatures <- load_signatures(opt$signatures)

blacklist <- NULL
if (!is.null(opt$blacklist_gmt)) {
  message("Loading QC blacklist signatures...")
  blacklist <- load_signatures(opt$blacklist_gmt)
}

technical_vars <- NULL
if (!is.null(opt$technical_vars_file)) {
  message("Loading technical correlation variable list...")
  technical_vars <- read_var_list(opt$technical_vars_file)
}

if (is_h5ad) {
  message("\nLoading h5ad: ", input_path)
  seurat_obj_full <- read_h5ad_matrix(input_path, layer = opt$layer)
} else {
  suppressPackageStartupMessages(library(Seurat))  # only needed for .rds input
  message("\nLoading Seurat object: ", input_path)
  seurat_obj_full <- readRDS(input_path)
}

k_grid <- seq(opt$k_grid_min, opt$k_grid_max, by = opt$k_grid_step)

# ---------------------------------------------------------------------------
# Single-run pipeline (called once directly, or once per --stratify_col value)
# ---------------------------------------------------------------------------

run_one_liger_pipeline <- function(seurat_obj, run_outdir, factor_prefix = "Factor", celltype_label = NULL) {
  if (!dir.exists(run_outdir)) dir.create(run_outdir, recursive = TRUE)

  # ---- Optional cell subset (--subset_col/--subset_val) ----
  if (!is.null(opt$subset_col) && !is.null(opt$subset_val)) {
    if (!opt$subset_col %in% colnames(get_cell_meta(seurat_obj))) {
      stop("subset_col '", opt$subset_col, "' not found in cell metadata.", call. = FALSE)
    }
    keep_vals <- trimws(strsplit(opt$subset_val, ",")[[1]])
    cell_mask <- get_cell_meta(seurat_obj)[[opt$subset_col]] %in% keep_vals
    seurat_obj <- subset_cells(seurat_obj, cell_mask)
    message(sprintf("Subset to %d cells where %s in {%s}",
                    sum(cell_mask), opt$subset_col, paste(keep_vals, collapse = ", ")))
  }

  # ---- QC filters (UMI / mito) ----
  any_qc <- !is.null(opt$min_umi) || !is.null(opt$max_umi) || !is.null(opt$max_mito)
  if (any_qc) {
    message("\nApplying QC filters...")
    seurat_obj <- filter_cells(
      seurat_obj, min_umi = opt$min_umi, max_umi = opt$max_umi, max_mito = opt$max_mito,
      umi_col = opt$umi_col, mito_col = opt$mito_col
    )
  }

  # ---- Per-donor pseudobulk TPM (optional; --donor_col) ----
  # Uses this stratum's full QC'd cell population (post UMI/mito filter,
  # pre HVG/MT-ribo/blacklist gene restriction) so the output covers ALL
  # genes, not just the ones LIGER ends up factorizing.
  if (!is.null(opt$donor_col)) {
    message("\nComputing per-donor pseudobulk TPM (all genes)...")
    pb_counts_mat <- extract_counts_matrix(
      seurat_obj, assay = opt$assay, layer = opt$layer,
      min_cells = 0, min_genes = 0
    )
    gene_lengths <- get_or_build_gene_lengths(
      opt$genome, opt$gene_length_cache_dir, gtf_url = opt$gtf_url
    )
    pb <- compute_donor_pseudobulk_tpm(
      pb_counts_mat, get_cell_meta(seurat_obj), opt$donor_col,
      gene_lengths, min_cells_per_donor = opt$min_cells_per_donor
    )
    write_pseudobulk_outputs(pb, run_outdir)
    rm(pb_counts_mat, pb)
  }

  # ---- Extract raw counts + basic gene/cell QC ----
  message("\nExtracting counts matrix...")
  counts_mat <- extract_counts_matrix(
    seurat_obj, assay = opt$assay, layer = opt$layer,
    min_cells = opt$min_cells_per_gene, min_genes = opt$min_genes_per_cell
  )

  # ---- Exclude MT / ribosomal genes ----
  if (!opt$no_filter_mt || !opt$no_filter_ribo) {
    message("\nExcluding MT / ribosomal genes...")
    counts_mat <- exclude_unwanted_genes(
      counts_mat, signatures = signatures,
      filter_mt = !opt$no_filter_mt, filter_ribo = !opt$no_filter_ribo
    )
  }

  # ---- HVG selection (optional; ranked on a throwaway log-norm matrix) ----
  hvg_genes <- NULL
  if (!is.null(opt$n_hvg)) {
    message(sprintf("\nSelecting top %d highly variable genes...", opt$n_hvg))
    lognorm_for_ranking <- quick_lognorm_for_ranking(counts_mat, scale_factor = opt$scale_factor)
    hvg_genes  <- select_hvg(lognorm_for_ranking, n_hvg = opt$n_hvg, signatures = signatures)
    counts_mat <- counts_mat[hvg_genes, , drop = FALSE]
  }

  # ---- Cell subsampling (global --max_cells, before batch split) ----
  if (!is.null(opt$max_cells)) {
    message(sprintf("\nSubsampling cells to max %d...", opt$max_cells))
    counts_mat <- subsample_cells(counts_mat, max_cells = opt$max_cells, seed = opt$rng_seed)
  }

  n_cells_final <- ncol(counts_mat)
  n_genes_final <- nrow(counts_mat)
  message(sprintf("\nFinal matrix for LIGER: %d cells x %d genes", n_cells_final, n_genes_final))

  # ---- Split into per-batch datasets (--batch_col; default = 1 dataset) ----
  message("\nPreparing LIGER dataset(s)...")
  counts_list <- split_by_batch(
    counts_mat, get_cell_meta(seurat_obj),
    batch_col = opt$batch_col, min_cells_per_batch = opt$min_cells_per_batch
  )

  liger_obj <- build_liger_object(counts_list, hvg_genes = hvg_genes)
  liger_obj <- exclude_small_datasets_liger(liger_obj, min_cells = opt$min_cells_per_batch)

  # ---- Determine rank ----
  n_factors <- if (!is.null(opt$n_factors)) opt$n_factors else length(signatures)

  if (opt$auto_k) {
    message(sprintf("\n--auto_k enabled: searching k in [%d, %d] step %d (%d reps each)...",
                    opt$k_grid_min, opt$k_grid_max, opt$k_grid_step, opt$k_grid_reps))
    stab_df <- find_best_k(liger_obj, k_grid, lambda = opt$lam,
                           max_iters = opt$n_iter, n_reps = opt$k_grid_reps)
    write.csv(stab_df, file.path(run_outdir, "k_stability_search.csv"), row.names = FALSE)
    n_factors <- stab_df$k[which.max(stab_df$stability)]
    message(sprintf("Auto-k selected: k=%d (stability=%.4f)", n_factors,
                    max(stab_df$stability)))
  }

  # ---- Run iNMF ----
  message(sprintf("\nRunning LIGER iNMF with rank k=%d...", n_factors))
  liger_obj <- run_inmf(liger_obj, k = n_factors, lambda = opt$lam,
                       max_iters = opt$n_iter, seed = opt$rng_seed)

  # ---- Save results (same schema as Spectra/NMF) ----
  message("\nExtracting and saving results...")
  params <- list(
    seurat = input_path, signatures = opt$signatures, outdir = run_outdir,
    assay = opt$assay, layer = opt$layer,
    subset_col = opt$subset_col, subset_val = opt$subset_val,
    min_umi = opt$min_umi, max_umi = opt$max_umi, max_mito = opt$max_mito,
    umi_col = opt$umi_col, mito_col = opt$mito_col, max_cells = opt$max_cells,
    min_cells_per_gene = opt$min_cells_per_gene, min_genes_per_cell = opt$min_genes_per_cell,
    scale_factor = opt$scale_factor, no_filter_mt = opt$no_filter_mt,
    no_filter_ribo = opt$no_filter_ribo, n_hvg = opt$n_hvg, rng_seed = opt$rng_seed,
    n_top_genes = opt$n_top_genes, lam = opt$lam, n_factors = n_factors,
    n_iter = opt$n_iter, cell_type_col = opt$cell_type_col,
    batch_col = opt$batch_col, min_cells_per_batch = opt$min_cells_per_batch,
    auto_k = opt$auto_k, n_cells_final = n_cells_final, n_genes_final = n_genes_final,
    blacklist_gmt = opt$blacklist_gmt, blacklist_identity_pattern = opt$blacklist_identity_pattern,
    blacklist_celltypes_key = opt$blacklist_celltypes_key,
    curated_celltype_key = opt$curated_celltype_key,
    contamination_thresh = opt$contamination_thresh,
    identity_key = opt$identity_key,
    technical_vars_file = opt$technical_vars_file,
    technical_exclude_pattern = opt$technical_exclude_pattern,
    donor_col = opt$donor_col, genome = opt$genome,
    gene_length_cache_dir = opt$gene_length_cache_dir,
    min_cells_per_donor = opt$min_cells_per_donor
  )

  save_liger_results(
    liger_obj, signatures = signatures, counts_mat = counts_mat,
    cell_meta = get_cell_meta(seurat_obj), out_dir = run_outdir,
    n_top_genes = opt$n_top_genes, params = params, scale_factor = opt$scale_factor,
    factor_prefix = factor_prefix, celltype_label = celltype_label,
    blacklist = blacklist, technical_vars = technical_vars,
    blacklist_identity_pattern = opt$blacklist_identity_pattern,
    blacklist_celltypes_key = opt$blacklist_celltypes_key,
    curated_celltype_key = opt$curated_celltype_key,
    contamination_thresh = opt$contamination_thresh,
    identity_key = opt$identity_key,
    technical_exclude_pattern = opt$technical_exclude_pattern
  )

  if (!is.null(opt$donor_col)) {
    message("  Pseudobulk TPM -> ", file.path(run_outdir, "pseudobulk_donor_tpm.csv"))
  }
  message("\n=== Pipeline complete for: ", run_outdir, " ===")

  # ---- Diagnostic plots (plot_diagnostics.R; unchanged, pipeline-agnostic) ----
  if (!opt$skip_diagnostics) {
    diag_script <- file.path(script_dir, "plot_diagnostics.R")
    if (!file.exists(diag_script)) {
      message("plot_diagnostics.R not found at ", diag_script, " -- skipping diagnostics.")
    } else {
      pdf_path <- file.path(run_outdir, "diagnostics.pdf")
      diag_cmd <- c(
        diag_script, "--outdir", run_outdir, if (is_h5ad) "--h5ad" else "--seurat", input_path,
        "--pdf", pdf_path, "--n_top", opt$diag_n_top, "--max_cells", opt$diag_max_cells
      )
      if (!is.null(opt$cell_type_col)) diag_cmd <- c(diag_cmd, "--cell_type_col", opt$cell_type_col)
      if (!is.null(opt$diag_meta_cols)) diag_cmd <- c(diag_cmd, "--meta_cols", opt$diag_meta_cols)

      message("Running diagnostic plots: Rscript ", paste(diag_cmd, collapse = " "))
      status <- tryCatch(
        system2("Rscript", args = as.character(diag_cmd)),
        error = function(e) { message("Rscript not found on PATH -- skipping diagnostics."); NA }
      )
      if (!is.na(status) && status != 0) {
        message("plot_diagnostics.R exited with status ", status, " -- PDF may be incomplete.")
      } else if (!is.na(status)) {
        message("  Diagnostics PDF -> ", pdf_path)
      }
    }

    # ---- Overall factor summary report (summarize_factors.R; pipeline-agnostic) ----
    summary_script <- file.path(script_dir, "summarize_factors.R")
    if (!file.exists(summary_script)) {
      message("summarize_factors.R not found at ", summary_script, " -- skipping factor summary.")
    } else {
      summary_cmd <- c(summary_script, "--outdir", run_outdir)
      message("Running factor summary: Rscript ", paste(summary_cmd, collapse = " "))
      status2 <- tryCatch(
        system2("Rscript", args = as.character(summary_cmd)),
        error = function(e) { message("Rscript not found on PATH -- skipping factor summary."); NA }
      )
      if (!is.na(status2) && status2 != 0) {
        message("summarize_factors.R exited with status ", status2, " -- report may be incomplete.")
      } else if (!is.na(status2)) {
        message("  Factor report   -> ", file.path(run_outdir, "factor_report.txt"))
      }
    }
  }

  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Dispatch: single run, or one run per --stratify_col value
# ---------------------------------------------------------------------------

if (!is.null(opt$stratify_col)) {
  if (!opt$stratify_col %in% colnames(get_cell_meta(seurat_obj_full))) {
    stop("--stratify_col '", opt$stratify_col, "' not found in cell metadata.", call. = FALSE)
  }
  groups <- unique(get_cell_meta(seurat_obj_full)[[opt$stratify_col]])
  message(sprintf("\n--stratify_col '%s': %d group(s) found: %s",
                  opt$stratify_col, length(groups), paste(groups, collapse = ", ")))

  for (g in groups) {
    message(sprintf("\n\n########## Stratum: %s ##########", g))
    cell_mask <- get_cell_meta(seurat_obj_full)[[opt$stratify_col]] == g
    n_avail <- sum(cell_mask)

    if (n_avail < opt$min_cells_per_stratum) {
      message(sprintf("Skipping '%s': %d cells < --min_cells_per_stratum (%d)",
                      g, n_avail, opt$min_cells_per_stratum))
      next
    }

    cells_keep <- rownames(get_cell_meta(seurat_obj_full))[cell_mask]
    if (!is.null(opt$max_cells_per_stratum) && n_avail > opt$max_cells_per_stratum) {
      set.seed(opt$rng_seed)
      cells_keep <- sample(cells_keep, opt$max_cells_per_stratum)
      message(sprintf("Capped '%s' to %d cells (from %d)", g, length(cells_keep), n_avail))
    }

    seurat_sub <- subset_cells(seurat_obj_full, cells_keep)
    run_outdir <- file.path(opt$outdir, gsub("[^A-Za-z0-9_.-]", "_", as.character(g)))
    # Default factor-name prefix to the stratum value (e.g. "Alpha" ->
    # "Alpha_factor1") so factors stay unique/traceable if outputs from
    # multiple strata are ever combined; --factor_prefix overrides this.
    stratum_prefix <- if (!is.null(opt$factor_prefix)) opt$factor_prefix else g
    # Default cell-type label for signature matching to the stratum value
    # too (e.g. "Alpha" -> only compare against curated states whose name
    # contains "alpha"); --celltype_label overrides this independently of
    # --factor_prefix.
    stratum_celltype <- if (!is.null(opt$celltype_label)) opt$celltype_label else g

    tryCatch(
      run_one_liger_pipeline(seurat_sub, run_outdir, factor_prefix = stratum_prefix,
                             celltype_label = stratum_celltype),
      error = function(e) message("ERROR processing stratum '", g, "': ", e$message)
    )
  }
} else {
  run_one_liger_pipeline(seurat_obj_full, opt$outdir,
                        factor_prefix = if (!is.null(opt$factor_prefix)) opt$factor_prefix else "Factor",
                        celltype_label = opt$celltype_label)
}

message("\n=== All LIGER pipeline runs complete ===")
