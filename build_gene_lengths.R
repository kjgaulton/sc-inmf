#!/usr/bin/env Rscript
# ============================================================
# build_gene_lengths.R
# Standalone CLI wrapper around get_or_build_gene_lengths() (nmf_utils.R).
#
# Downloads (if not already cached) a GENCODE GTF for the requested genome
# build and computes each gene's union-exon length in bp (sum of widths
# after merging overlapping exons per gene), caching the result as a plain
# <cache_dir>/<genome>_gene_lengths.tsv table (columns: gene, length_bp).
#
# This cache is what --donor_col pseudobulk-TPM output uses in
# run_curated_nmf.R, run_liger_nmf.R, and run_spectra.py -- true TPM needs
# each gene's effective length (unlike CPM), and no gene-length reference
# lives anywhere else in this repo.
#
# Safe to run standalone ahead of time (recommended if you're about to
# process many cell types/runs against the same genome -- the download +
# parse only needs to happen once), or let the R pipelines call it
# in-process automatically the first time they need it. run_spectra.py
# shells out to this script (via Rscript) the first time it needs a given
# genome's lengths, since GTF parsing isn't reimplemented in Python.
#
# Usage:
#   Rscript build_gene_lengths.R --genome hg38 --cache_dir gene_length_cache
#   Rscript build_gene_lengths.R --genome hg38 --cache_dir gene_length_cache --force
#   Rscript build_gene_lengths.R --genome my_build --cache_dir gene_length_cache \
#       --gtf_url https://example.org/my_build.gtf.gz
#
# Built-in GTF sources (GENCODE): hg38, hg19, mm10, mm39. Any other genome
# build requires --gtf_url pointing at a gzipped GTF.
#
# Requires: optparse, rtracklayer, GenomicRanges (Bioconductor)
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
})

opt_list <- list(
  make_option("--genome", type = "character", default = NULL,
              help = "Genome build name (hg38, hg19, mm10, mm39, or any label paired with --gtf_url) [required]"),
  make_option("--cache_dir", type = "character", default = "gene_length_cache",
              help = "Directory to cache the downloaded GTF and the resulting lengths table [default: gene_length_cache]"),
  make_option("--gtf_url", type = "character", default = NULL,
              help = "Override GTF download URL (required for genomes without a built-in GENCODE URL)"),
  make_option("--force", action = "store_true", default = FALSE,
              help = "Recompute even if a cached lengths table already exists [default: off]")
)
opt <- parse_args(OptionParser(option_list = opt_list))

if (is.null(opt$genome)) stop("--genome is required")

# ---- Source nmf_utils.R (same directory as this script) ----
.args      <- commandArgs(trailingOnly = FALSE)
.file_flag <- grep("^--file=", .args, value = TRUE)
script_dir <- if (length(.file_flag) > 0) {
  normalizePath(dirname(sub("^--file=", "", .file_flag[1])))
} else getwd()
nmf_utils_path <- file.path(script_dir, "nmf_utils.R")
if (!file.exists(nmf_utils_path)) {
  stop("nmf_utils.R not found at ", nmf_utils_path, " -- this script requires it for ",
       "get_or_build_gene_lengths(). Keep it in the same directory as build_gene_lengths.R.",
       call. = FALSE)
}
source(nmf_utils_path)

lengths_vec <- get_or_build_gene_lengths(opt$genome, opt$cache_dir, gtf_url = opt$gtf_url, force = opt$force)
message(sprintf("Done: %d genes.", length(lengths_vec)))
