#!/usr/bin/env Rscript
# ============================================================
# run_magma_enrichment.R
# Post-hoc step for ANY of the three pipelines (run_curated_nmf.R,
# run_spectra.py, run_liger_nmf.R): tests whether each program's top genes are
# enriched for GWAS signal using MAGMA (de Leeuw et al. 2015) competitive
# gene-set analysis.
#
# ---- Method ----
#   1. Gene sets: for each factor in <outdir>/factor_gene_programs.csv, the
#      top --n_top_genes genes by loading. The Spectra background factor
#      (factor_summary.csv is_background) is skipped.
#      Gene symbols are mapped to the gene IDs in --gene_loc (MAGMA's gene
#      location file: ID chr start stop strand symbol) via its 6th (symbol)
#      column, case-insensitive. If the program genes are already IDs that
#      match the 1st column (e.g. Entrez/Ensembl), those are used directly.
#   2. Gene-level GWAS statistics, per trait, either
#        (a) computed here from summary statistics:
#              magma --annotate window=<--window>        (SNP -> gene)
#              magma --bfile <--bfile> --gene-annot ... --pval ...
#                    --gene-model <--gene_model>         (gene-level z)
#        or (b) supplied precomputed as a MAGMA <prefix>.genes.raw file.
#   3. Competitive gene-set test, one-sided (program genes more associated
#      than all other genes; --two_sided to change):
#              magma --gene-results <trait>.genes.raw --set-annot sets
#                    --model direction-sets=greater
#      The background is every gene in the GWAS gene-level results.
#   4. P-values are BH-adjusted across programs within each trait (fdr_trait)
#      and across all program x trait tests (fdr_all).
#
# ---- GWAS manifest (--gwas_manifest, tab-delimited with header) ----
#   trait        unique label (required)
#   genes_raw    path to an existing MAGMA .genes.raw file -- skips steps 1-2
#   -- or, to compute it from summary statistics --
#   sumstats     path to summary statistics (tsv/csv, .gz ok)
#   snp_col      SNP ID column   [default SNP]   (IDs must match the --bfile .bim)
#   chr_col      chromosome col  [default CHR]
#   pos_col      position col    [default BP]    (build must match --gene_loc / --bfile)
#   p_col        p-value col     [default P]
#   n            sample size (constant), OR
#   n_col        per-SNP sample-size column
# Missing optional columns fall back to the defaults above. Paths should be
# valid where the script runs (inside Docker: under /data).
#
# MAGMA, a gene location file (e.g. GRCh37 NCBI37.3.gene.loc, or GRCh38
# equivalent) and an LD reference panel (--bfile, PLINK .bed/.bim/.fam,
# e.g. 1000 Genomes EUR) come from https://cncr.nl/research/magma/ . Gene
# locations, reference panel and summary-stat positions must share a genome
# build.
#
# Usage:
#   Rscript run_magma_enrichment.R \
#       --outdir /path/to/pipeline_output/ \
#       --gwas_manifest gwas_manifest.tsv \
#       --gene_loc NCBI37.3.gene.loc \
#       --bfile g1000_eur \
#       [--n_top_genes 100] [--window 35,10] [--gene_model snp-wise=mean] \
#       [--factors "F1,F3"] [--two_sided] [--min_genes 10] \
#       [--out_prefix /path/to/out] [--magma_path /usr/local/bin/magma]
#
# Outputs (in --out_prefix, default <outdir>/magma):
#   magma_enrichment_results.csv   one row per trait x factor: n_genes,
#                                  beta, beta_std, se, p, fdr_trait, fdr_all
#   magma_enrichment_wide_p.csv    factor x trait p-value matrix
#   magma_enrichment_heatmap.pdf   -log10(p) heatmap (* = fdr_all < 0.05)
#   magma_gene_sets.txt            MAGMA set file (gene, set)
#   magma_set_gene_mapping.csv     per factor: genes in program, genes mapped
#   <trait>/                       MAGMA intermediate and output files
#   magma_run_summary.txt          parameters
#
# Requires: optparse, vroom (installed with readr) and the MAGMA binary.
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
})

opt_list <- list(
  make_option("--outdir", type = "character", default = NULL,
              help = "Pipeline output directory containing factor_gene_programs.csv [required]"),
  make_option("--gwas_manifest", type = "character", default = NULL,
              help = "Tab-delimited manifest of GWAS traits (see header) [required]"),
  make_option("--gene_loc", type = "character", default = NULL,
              help = "MAGMA gene location file (ID chr start stop strand symbol) [required]"),
  make_option("--bfile", type = "character", default = NULL,
              help = "PLINK LD reference prefix (no extension); required if any trait uses summary statistics"),
  make_option("--n_top_genes", type = "integer", default = 100,
              help = "Top genes per factor (by loading) forming the gene set [default: 100]"),
  make_option("--min_genes", type = "integer", default = 10,
              help = "Skip factors with fewer than this many genes mapped to --gene_loc [default: 10]"),
  make_option("--factors", type = "character", default = NULL,
              help = "Comma-separated factors to test [default: all non-background factors]"),
  make_option("--window", type = "character", default = "35,10",
              help = "SNP-to-gene annotation window in kb upstream,downstream [default: 35,10]"),
  make_option("--gene_model", type = "character", default = "snp-wise=mean",
              help = "MAGMA --gene-model value [default: snp-wise=mean]"),
  make_option("--two_sided", action = "store_true", default = FALSE,
              help = "Two-sided set test instead of one-sided 'greater' [default: off]"),
  make_option("--out_prefix", type = "character", default = NULL,
              help = "Output directory [default: <outdir>/magma]"),
  make_option("--magma_path", type = "character", default = "magma",
              help = "Path to the MAGMA binary [default: magma on PATH]"),
  make_option("--force", action = "store_true", default = FALSE,
              help = "Recompute gene-level results even if <trait>.genes.raw already exists [default: off]")
)
opt <- parse_args(OptionParser(option_list = opt_list))

for (req in c("outdir", "gwas_manifest", "gene_loc")) {
  if (is.null(opt[[req]])) stop("--", req, " is required", call. = FALSE)
}
for (f in c(opt$gwas_manifest, opt$gene_loc)) if (!file.exists(f)) stop("File not found: ", f, call. = FALSE)
magma_ok <- tryCatch(system2(opt$magma_path, "--version", stdout = TRUE, stderr = TRUE), error = function(e) NULL)
if (is.null(magma_ok)) stop("MAGMA binary not found/executable: ", opt$magma_path, " (use --magma_path)", call. = FALSE)
message("MAGMA: ", paste(head(magma_ok, 2), collapse = " | "))

out_dir <- if (!is.null(opt$out_prefix)) opt$out_prefix else file.path(opt$outdir, "magma")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_magma <- function(args, log_file) {
  status <- system2(opt$magma_path, args, stdout = log_file, stderr = log_file)
  if (!identical(as.integer(status), 0L)) {
    tail_log <- if (file.exists(log_file)) paste(tail(readLines(log_file, warn = FALSE), 15), collapse = "\n") else ""
    stop("MAGMA failed (exit ", status, "): magma ", paste(args, collapse = " "), "\n", tail_log, call. = FALSE)
  }
  invisible(TRUE)
}

# ---- Manifest ---------------------------------------------------------------
man <- read.delim(opt$gwas_manifest, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
if (!"trait" %in% names(man)) stop("Manifest needs a 'trait' column.", call. = FALSE)
if (anyDuplicated(man$trait)) stop("Duplicate trait labels in manifest.", call. = FALSE)
if (!any(c("genes_raw", "sumstats") %in% names(man))) stop("Manifest needs a 'genes_raw' and/or 'sumstats' column.", call. = FALSE)
getc <- function(row, col, default = NA_character_) {
  if (col %in% names(row) && !is.na(row[[col]]) && nzchar(row[[col]])) row[[col]] else default
}

# ---- Gene sets from programs ---------------------------------------------------
programs_path <- file.path(opt$outdir, "factor_gene_programs.csv")
if (!file.exists(programs_path)) stop("factor_gene_programs.csv not found in --outdir: ", programs_path, call. = FALSE)
gp <- read.csv(programs_path, check.names = FALSE, stringsAsFactors = FALSE)
gene_col <- if ("gene" %in% colnames(gp)) "gene" else colnames(gp)[1]
factor_cols <- setdiff(colnames(gp)[vapply(gp, is.numeric, logical(1))], gene_col)

fs_path <- file.path(opt$outdir, "factor_summary.csv")
if (file.exists(fs_path)) {
  fs <- read.csv(fs_path, stringsAsFactors = FALSE)
  if (all(c("factor", "is_background") %in% names(fs))) {
    bg <- fs$factor[which(as.logical(fs$is_background))]
    if (length(intersect(bg, factor_cols)) > 0) {
      message("Skipping background factor(s): ", paste(intersect(bg, factor_cols), collapse = ", "))
      factor_cols <- setdiff(factor_cols, bg)
    }
  }
}
if (!is.null(opt$factors)) {
  req <- trimws(strsplit(opt$factors, ",")[[1]])
  miss <- setdiff(req, factor_cols)
  if (length(miss) > 0) stop("--factors not found: ", paste(miss, collapse = ", "), call. = FALSE)
  factor_cols <- req
}

gl <- read.table(opt$gene_loc, sep = "", header = FALSE, quote = "", comment.char = "",
                 stringsAsFactors = FALSE, fill = TRUE, colClasses = "character")
if (ncol(gl) < 5) stop("--gene_loc needs at least 5 columns (ID chr start stop strand [symbol]).", call. = FALSE)
gene_ids <- gl[[1]]
has_sym  <- ncol(gl) >= 6
sym_map  <- if (has_sym) setNames(gene_ids, toupper(gl[[6]])) else NULL
if (!is.null(sym_map)) sym_map <- sym_map[!duplicated(names(sym_map)) & nzchar(names(sym_map))]

prog_genes <- as.character(gp[[gene_col]])
frac_sym <- if (!is.null(sym_map)) mean(toupper(prog_genes) %in% names(sym_map)) else 0
frac_id  <- mean(prog_genes %in% gene_ids)
use_sym  <- frac_sym >= frac_id
message(sprintf("Gene mapping: %.0f%% of program genes match gene_loc symbols, %.0f%% match gene IDs -> using %s",
                100 * frac_sym, 100 * frac_id, if (use_sym) "symbols (6th column)" else "IDs (1st column)"))
if (max(frac_sym, frac_id) < 0.5) {
  stop("Fewer than 50% of program genes match --gene_loc symbols or IDs; check genome build / gene naming.", call. = FALSE)
}

set_name <- function(f) gsub("[[:space:]]+", "_", f)
set_rows <- list(); map_rows <- list()
for (f in factor_cols) {
  ord  <- order(gp[[f]], decreasing = TRUE)
  top  <- unique(prog_genes[head(ord, opt$n_top_genes)])
  mapped <- if (use_sym) unname(sym_map[toupper(top)]) else top[top %in% gene_ids]
  mapped <- unique(mapped[!is.na(mapped)])
  map_rows[[f]] <- data.frame(factor = f, set = set_name(f), n_top = length(top), n_mapped = length(mapped),
                              kept = length(mapped) >= opt$min_genes, stringsAsFactors = FALSE)
  if (length(mapped) >= opt$min_genes) {
    set_rows[[f]] <- data.frame(gene = mapped, set = set_name(f), stringsAsFactors = FALSE)
  } else {
    message(sprintf("  Skipping %s: only %d genes mapped (< --min_genes %d)", f, length(mapped), opt$min_genes))
  }
}
map_df <- do.call(rbind, map_rows)
write.csv(map_df, file.path(out_dir, "magma_set_gene_mapping.csv"), row.names = FALSE, quote = FALSE)
if (length(set_rows) == 0) stop("No factor has >= --min_genes mapped genes.", call. = FALSE)
sets_df <- do.call(rbind, set_rows)
sets_file <- file.path(out_dir, "magma_gene_sets.txt")
write.table(sets_df, sets_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
set_to_factor <- setNames(map_df$factor, map_df$set)
message(sprintf("Testing %d program(s) across %d trait(s).", length(set_rows), nrow(man)))

# ---- Per-trait MAGMA -------------------------------------------------------------
parse_gsa <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^#", lines) & nzchar(trimws(lines))]
  if (length(lines) < 2) return(NULL)
  read.table(text = lines, header = TRUE, stringsAsFactors = FALSE, fill = TRUE, comment.char = "")
}

results <- list()
for (i in seq_len(nrow(man))) {
  row <- as.list(man[i, , drop = FALSE])
  trait <- row$trait
  tdir <- file.path(out_dir, gsub("[^A-Za-z0-9._-]", "_", trait))
  dir.create(tdir, showWarnings = FALSE, recursive = TRUE)
  message("\n=== Trait: ", trait, " ===")

  genes_raw <- getc(row, "genes_raw")
  if (is.na(genes_raw)) {
    genes_raw <- file.path(tdir, "gene_analysis.genes.raw")
    if (!file.exists(genes_raw) || opt$force) {
      ss <- getc(row, "sumstats")
      if (is.na(ss) || !file.exists(ss)) stop("Trait '", trait, "': no genes_raw and sumstats missing/not found.", call. = FALSE)
      if (is.null(opt$bfile)) stop("--bfile is required to compute gene-level results from summary statistics.", call. = FALSE)
      if (!requireNamespace("vroom", quietly = TRUE)) stop("Package 'vroom' is required to read summary statistics.", call. = FALSE)
      snp_c <- getc(row, "snp_col", "SNP"); chr_c <- getc(row, "chr_col", "CHR")
      pos_c <- getc(row, "pos_col", "BP");  p_c   <- getc(row, "p_col", "P")
      n_c   <- getc(row, "n_col");          n_const <- getc(row, "n")
      if (is.na(n_c) && is.na(n_const)) stop("Trait '", trait, "': give 'n' or 'n_col' in the manifest.", call. = FALSE)
      want <- unique(c(snp_c, chr_c, pos_c, p_c, if (!is.na(n_c)) n_c))
      message("  Reading summary statistics: ", ss)
      d <- as.data.frame(vroom::vroom(ss, col_select = want, show_col_types = FALSE, progress = FALSE))
      d <- d[!is.na(d[[snp_c]]) & !is.na(d[[p_c]]) & d[[p_c]] > 0 & d[[p_c]] <= 1, , drop = FALSE]
      d[[chr_c]] <- sub("^chr", "", as.character(d[[chr_c]]), ignore.case = TRUE)
      d <- d[!duplicated(d[[snp_c]]), , drop = FALSE]
      snploc <- data.frame(SNP = d[[snp_c]], CHR = d[[chr_c]], BP = d[[pos_c]])
      pv <- data.frame(SNP = d[[snp_c]], P = d[[p_c]])
      if (!is.na(n_c)) pv$N <- d[[n_c]]
      write.table(snploc, file.path(tdir, "snp_loc.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
      write.table(pv, file.path(tdir, "pval.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
      message(sprintf("  %d SNPs", nrow(d)))

      run_magma(c("--annotate", paste0("window=", opt$window), "--snp-loc", file.path(tdir, "snp_loc.txt"),
                  "--gene-loc", opt$gene_loc, "--out", file.path(tdir, "annot")),
                file.path(tdir, "magma_annotate.log"))
      pval_arg <- c("--pval", file.path(tdir, "pval.txt"),
                    if (!is.na(n_c)) c("use=SNP,P", "ncol=N") else c("use=SNP,P", paste0("N=", n_const)))
      run_magma(c("--bfile", opt$bfile, "--gene-annot", file.path(tdir, "annot.genes.annot"), pval_arg,
                  "--gene-model", opt$gene_model, "--out", file.path(tdir, "gene_analysis")),
                file.path(tdir, "magma_gene_analysis.log"))
    } else {
      message("  Reusing existing ", genes_raw)
    }
  } else if (!file.exists(genes_raw)) {
    stop("Trait '", trait, "': genes_raw not found: ", genes_raw, call. = FALSE)
  }

  model_args <- c("--model", paste0("direction-sets=", if (opt$two_sided) "two-sided" else "greater"))
  gsa_prefix <- file.path(tdir, "gene_set")
  run_magma(c("--gene-results", genes_raw, "--set-annot", sets_file, "gene-col=1", "set-col=2",
              model_args, "--out", gsa_prefix),
            file.path(tdir, "magma_gene_set.log"))
  gsa <- parse_gsa(paste0(gsa_prefix, ".gsa.out"))
  if (is.null(gsa)) { message("  No gene-set results for ", trait); next }
  gsa <- gsa[gsa$VARIABLE %in% names(set_to_factor), , drop = FALSE]
  results[[trait]] <- data.frame(
    trait = trait, factor = unname(set_to_factor[gsa$VARIABLE]), n_genes = gsa$NGENES,
    beta = gsa$BETA, beta_std = gsa$BETA_STD, se = gsa$SE, p = gsa$P, stringsAsFactors = FALSE)
  results[[trait]]$fdr_trait <- p.adjust(results[[trait]]$p, method = "BH")
}

if (length(results) == 0) stop("No MAGMA gene-set results were produced.", call. = FALSE)
res <- do.call(rbind, results)
res$fdr_all <- p.adjust(res$p, method = "BH")
res <- res[order(res$p), ]
write.csv(res, file.path(out_dir, "magma_enrichment_results.csv"), row.names = FALSE, quote = FALSE)

# Wide p-value matrix + heatmap
traits <- unique(res$trait); facs <- unique(res$factor)
Pm <- matrix(NA_real_, nrow = length(facs), ncol = length(traits), dimnames = list(facs, traits))
Qm <- Pm
for (k in seq_len(nrow(res))) { Pm[res$factor[k], res$trait[k]] <- res$p[k]; Qm[res$factor[k], res$trait[k]] <- res$fdr_all[k] }
write.csv(data.frame(factor = facs, Pm, check.names = FALSE), file.path(out_dir, "magma_enrichment_wide_p.csv"),
          row.names = FALSE, quote = FALSE)

L <- -log10(Pm); zmax <- max(3, min(10, max(L, na.rm = TRUE)))
pdf(file.path(out_dir, "magma_enrichment_heatmap.pdf"), width = max(6, 1.2 * length(traits) + 3),
    height = max(5, 0.35 * length(facs) + 3))
op <- par(mar = c(max(6, 0.6 * max(nchar(traits))), max(6, 0.5 * max(nchar(facs))), 3, 2))
nr <- nrow(L); nc <- ncol(L)
image(seq_len(nc), seq_len(nr), t(L[nr:1, , drop = FALSE]), col = colorRampPalette(c("white", "#b2182b"))(101),
      zlim = c(0, zmax), axes = FALSE, xlab = "", ylab = "", main = "MAGMA gene-set enrichment (-log10 p)")
axis(1, at = seq_len(nc), labels = colnames(L), las = 2, cex.axis = 0.8)
axis(2, at = seq_len(nr), labels = rev(rownames(L)), las = 1, cex.axis = 0.7)
for (a in seq_len(nr)) for (b in seq_len(nc)) {
  if (!is.na(Qm[nr + 1 - a, b]) && Qm[nr + 1 - a, b] < 0.05) text(b, a, "*", cex = 1.4)
}
box(); par(op)
invisible(dev.off())

writeLines(c(
  "================================================================",
  " MAGMA PROGRAM x GWAS ENRICHMENT -- RUN SUMMARY",
  sprintf(" Generated : %s", format(Sys.time())),
  sprintf(" Outdir    : %s", normalizePath(opt$outdir)),
  "================================================================",
  paste("MAGMA:", paste(head(magma_ok, 1), collapse = " ")),
  sprintf("traits: %s", paste(man$trait, collapse = ", ")),
  sprintf("programs tested: %d (n_top_genes = %d, min_genes = %d)", length(set_rows), opt$n_top_genes, opt$min_genes),
  sprintf("window = %s, gene_model = %s, direction = %s", opt$window, opt$gene_model,
          if (opt$two_sided) "two-sided" else "greater"),
  sprintf("gene_loc = %s, bfile = %s", opt$gene_loc, ifelse(is.null(opt$bfile), "NULL", opt$bfile))
), file.path(out_dir, "magma_run_summary.txt"))

message("\nDone. Outputs in: ", out_dir)
sig <- res[res$fdr_all < 0.05, ]
message(sprintf("  %d / %d program x trait tests at fdr_all < 0.05", nrow(sig), nrow(res)))
