#!/usr/bin/env Rscript
# ============================================================
# compare_programs_between_celltypes.R
# Compares gene programs between two cell types (or any two pipeline runs)
# using the factor gene loadings. Works on factor_gene_programs.csv
# (genes x factors) from ANY of the pipelines (run_curated_nmf.R,
# run_spectra.py, run_liger_nmf.R).
#
# ---- Method ----
#   1. Load both loading matrices; keep genes present in both (--ignore_case
#      to match symbols case-insensitively). Background/inactive factors
#      (factor_summary.csv is_background) and all-zero factors are dropped.
#   2. Correlate every factor in A with every factor in B across the shared
#      genes, using ALL genes' loadings. Default is Spearman (rank-based), which
#      is robust to loadings being on different scales between runs/pipelines
#      and to their skew; --method pearson is available.
#   3. As a complementary, scale-free view: overlap of each pair's top
#      --n_top_genes genes (Jaccard index and a one-sided hypergeometric
#      p-value against the shared-gene universe, BH-adjusted over all pairs).
#   4. Significance: t-test p-value for each correlation (n = shared genes),
#      BH-adjusted over all A x B pairs. A pair is "significant" if
#      FDR < --fdr_thresh AND correlation >= --min_cor (default 0.2); with
#      thousands of non-independent genes, p-values alone flag trivial
#      correlations. `significant_and_top_overlap` additionally requires the
#      top-gene overlap FDR to pass.
#   5. Best matches: for each factor, the best-correlated factor in the other
#      cell type; pairs that are each other's best match are flagged mutual.
#
# Usage:
#   Rscript compare_programs_between_celltypes.R \
#       --programs_a /path/to/AT2_out   --label_a AT2 \
#       --programs_b /path/to/AT1_out   --label_b AT1 \
#       [--method spearman] [--n_top_genes 100] [--min_shared_genes 1000] \
#       [--exclude_factors_a "AT2_factor3"] [--exclude_factors_b ""] \
#       [--gene_col gene] [--ignore_case] [--out_dir program_correlation]
#
# --programs_a/b accept either a factor_gene_programs.csv file or the
# pipeline output directory containing it.
#
# Outputs (in --out_dir):
#   program_correlation_matrix.csv   factors of A (rows) x factors of B (cols)
#   program_correlation_long.csv     one row per pair: correlation, correlation_p/fdr,
#                                    significant flags, ranks,
#                                    mutual_best flag, top-gene overlap,
#                                    Jaccard, hypergeometric p / FDR
#   program_best_matches.csv         best partner per factor in each direction
#   program_correlation_heatmap.pdf  clustered heatmap of the correlation matrix
#   program_correlation_summary.txt  parameters and counts
#
# Requires: optparse (base R otherwise).
# ============================================================

suppressPackageStartupMessages(library(optparse))

opt_list <- list(
  make_option("--programs_a", type = "character", default = NULL,
              help = "factor_gene_programs.csv (or the output directory containing it) for cell type A [required]"),
  make_option("--programs_b", type = "character", default = NULL,
              help = "Same, for cell type B [required]"),
  make_option("--label_a", type = "character", default = NULL,
              help = "Label for A [default: name of its directory]"),
  make_option("--label_b", type = "character", default = NULL,
              help = "Label for B [default: name of its directory]"),
  make_option("--method", type = "character", default = "spearman",
              help = "Correlation method: spearman (default) or pearson"),
  make_option("--n_top_genes", type = "integer", default = 100,
              help = "Top genes per factor used for the overlap/Jaccard/hypergeometric columns [default: 100]"),
  make_option("--min_cor", type = "double", default = 0.2,
              help = "Minimum correlation for a pair to be called significant (with FDR); with ~10k+ genes tiny correlations are 'significant' by p-value alone [default: 0.2]"),
  make_option("--fdr_thresh", type = "double", default = 0.05,
              help = "FDR threshold for calling a pair significant [default: 0.05]"),
  make_option("--min_shared_genes", type = "integer", default = 1000,
              help = "Stop if fewer than this many genes are shared between A and B [default: 1000]"),
  make_option("--exclude_factors_a", type = "character", default = NULL,
              help = "Comma-separated factors of A to leave out [default: none]"),
  make_option("--exclude_factors_b", type = "character", default = NULL,
              help = "Comma-separated factors of B to leave out [default: none]"),
  make_option("--gene_col", type = "character", default = NULL,
              help = "Gene column name [default: 'gene' if present, else first column]"),
  make_option("--ignore_case", action = "store_true", default = FALSE,
              help = "Match gene symbols case-insensitively [default: off]"),
  make_option("--out_dir", type = "character", default = "program_correlation",
              help = "Output directory [default: program_correlation]")
)
opt <- parse_args(OptionParser(option_list = opt_list))

for (r in c("programs_a", "programs_b")) if (is.null(opt[[r]])) stop("--", r, " is required", call. = FALSE)
if (!opt$method %in% c("spearman", "pearson")) stop("--method must be spearman or pearson", call. = FALSE)

resolve <- function(p) {
  f <- if (dir.exists(p)) file.path(p, "factor_gene_programs.csv") else p
  if (!file.exists(f)) stop("File not found: ", f, call. = FALSE)
  f
}
load_programs <- function(p, label, exclude) {
  f <- resolve(p)
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  gc <- if (!is.null(opt$gene_col)) opt$gene_col else if ("gene" %in% colnames(d)) "gene" else colnames(d)[1]
  if (!gc %in% colnames(d)) stop("Gene column '", gc, "' not found in ", f, call. = FALSE)
  genes <- as.character(d[[gc]])
  num <- setdiff(colnames(d)[vapply(d, is.numeric, logical(1))], gc)
  fs <- file.path(dirname(f), "factor_summary.csv")
  drop <- character(0)
  if (file.exists(fs)) {
    s <- read.csv(fs, stringsAsFactors = FALSE)
    if (all(c("factor", "is_background") %in% names(s))) drop <- s$factor[which(as.logical(s$is_background))]
  }
  if (!is.null(exclude)) drop <- c(drop, trimws(strsplit(exclude, ",")[[1]]))
  drop <- intersect(drop, num)
  if (length(drop) > 0) message(label, ": leaving out ", paste(drop, collapse = ", "))
  num <- setdiff(num, drop)
  M <- as.matrix(d[, num, drop = FALSE]); M[!is.finite(M)] <- 0
  key <- if (opt$ignore_case) toupper(genes) else genes
  keep <- !duplicated(key) & !is.na(key) & nzchar(key)
  M <- M[keep, , drop = FALSE]; rownames(M) <- key[keep]
  flat <- apply(M, 2, function(v) sd(v) == 0)
  if (any(flat)) { message(label, ": dropping constant factor(s): ", paste(colnames(M)[flat], collapse = ", ")); M <- M[, !flat, drop = FALSE] }
  if (ncol(M) == 0) stop("No usable factors for ", label, call. = FALSE)
  message(sprintf("%s: %d genes x %d factors (%s)", label, nrow(M), ncol(M), f))
  M
}
lab <- function(given, p) if (!is.null(given)) given else basename(normalizePath(if (dir.exists(p)) p else dirname(p)))
la <- lab(opt$label_a, opt$programs_a); lb <- lab(opt$label_b, opt$programs_b)
if (la == lb) { la <- paste0(la, "_A"); lb <- paste0(lb, "_B") }

A <- load_programs(opt$programs_a, la, opt$exclude_factors_a)
B <- load_programs(opt$programs_b, lb, opt$exclude_factors_b)

shared <- intersect(rownames(A), rownames(B))
message(sprintf("Shared genes: %d", length(shared)))
if (length(shared) < opt$min_shared_genes) {
  stop(sprintf("Only %d shared genes (< --min_shared_genes %d). Check gene naming (try --ignore_case) or genome/annotation.",
               length(shared), opt$min_shared_genes), call. = FALSE)
}
A <- A[shared, , drop = FALSE]; B <- B[shared, , drop = FALSE]

# ---- Correlation -----------------------------------------------------------------
Cm <- cor(A, B, method = opt$method)   # factors of A x factors of B

# ---- Top-gene overlap ---------------------------------------------------------------
N <- length(shared)
topn <- min(opt$n_top_genes, N)
top_sets <- function(M) setNames(lapply(colnames(M), function(f) shared[order(M[, f], decreasing = TRUE)[seq_len(topn)]]), colnames(M))
tA <- top_sets(A); tB <- top_sets(B)

long <- expand.grid(factor_a = colnames(A), factor_b = colnames(B), stringsAsFactors = FALSE)
long$correlation <- Cm[cbind(long$factor_a, long$factor_b)]
long$n_shared_genes <- N
long$rank_of_b_for_a <- NA_integer_; long$rank_of_a_for_b <- NA_integer_
for (fa in colnames(A)) { i <- long$factor_a == fa; long$rank_of_b_for_a[i] <- rank(-long$correlation[i], ties.method = "min") }
for (fb in colnames(B)) { i <- long$factor_b == fb; long$rank_of_a_for_b[i] <- rank(-long$correlation[i], ties.method = "min") }
long$mutual_best <- long$rank_of_b_for_a == 1 & long$rank_of_a_for_b == 1
ov <- mapply(function(fa, fb) length(intersect(tA[[fa]], tB[[fb]])), long$factor_a, long$factor_b)
long$n_top_overlap <- as.integer(ov)
long$jaccard_top <- round(ov / (2 * topn - ov), 4)
long$overlap_p <- phyper(ov - 1, topn, N - topn, topn, lower.tail = FALSE)
long$overlap_fdr <- p.adjust(long$overlap_p, method = "BH")
# Significance of the correlation itself: two-sided t-approximation (n = shared
# genes), BH over all A x B pairs. Genes are not independent, so p-values are
# optimistic -- hence the --min_cor effect-size requirement for the call.
r <- pmin(pmax(long$correlation, -0.999999), 0.999999)
tstat <- r * sqrt((N - 2) / (1 - r^2))
long$correlation_p <- 2 * pt(-abs(tstat), df = N - 2)
long$correlation_fdr <- p.adjust(long$correlation_p, method = "BH")
long$significant <- long$correlation_fdr < opt$fdr_thresh & long$correlation >= opt$min_cor
long$significant_and_top_overlap <- long$significant & long$overlap_fdr < opt$fdr_thresh
long$correlation <- round(long$correlation, 4)
long <- long[order(-long$correlation), ]

dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(data.frame(factor = rownames(Cm), round(Cm, 4), check.names = FALSE),
          file.path(opt$out_dir, "program_correlation_matrix.csv"), row.names = FALSE, quote = FALSE)
write.csv(long, file.path(opt$out_dir, "program_correlation_long.csv"), row.names = FALSE, quote = FALSE)

# ---- Best matches ------------------------------------------------------------------
best_dir <- function(from, to, fromname, toname, rk) {
  do.call(rbind, lapply(from, function(f) {
    s <- long[long[[fromname]] == f & long[[rk]] == 1, ][1, ]
    data.frame(direction = paste0(fromname, "_to_", toname), factor = f, best_partner = s[[toname]],
               correlation = s$correlation, mutual_best = s$mutual_best, jaccard_top = s$jaccard_top,
               overlap_fdr = s$overlap_fdr, stringsAsFactors = FALSE)
  }))
}
bm <- rbind(best_dir(colnames(A), colnames(B), "factor_a", "factor_b", "rank_of_b_for_a"),
            best_dir(colnames(B), colnames(A), "factor_b", "factor_a", "rank_of_a_for_b"))
write.csv(bm, file.path(opt$out_dir, "program_best_matches.csv"), row.names = FALSE, quote = FALSE)

# ---- Heatmap -----------------------------------------------------------------------
ord <- function(M, by_rows) {
  X <- if (by_rows) M else t(M)
  if (nrow(X) < 3) return(seq_len(nrow(X)))
  tryCatch(hclust(dist(X))$order, error = function(e) seq_len(nrow(X)))
}
ro <- ord(Cm, TRUE); co <- ord(Cm, FALSE)
Mh <- Cm[ro, co, drop = FALSE]
zl <- max(0.1, max(abs(Mh)))
pdf(file.path(opt$out_dir, "program_correlation_heatmap.pdf"),
    width = max(6, 0.45 * ncol(Mh) + 4), height = max(5, 0.4 * nrow(Mh) + 3))
op <- par(mar = c(max(6, 0.5 * max(nchar(colnames(Mh)))), max(6, 0.5 * max(nchar(rownames(Mh)))), 3, 2))
nr <- nrow(Mh); nc <- ncol(Mh)
image(seq_len(nc), seq_len(nr), t(Mh[nr:1, , drop = FALSE]),
      col = colorRampPalette(c("#2166ac", "white", "#b2182b"))(101), zlim = c(-zl, zl),
      axes = FALSE, xlab = lb, ylab = la,
      main = sprintf("Program loading correlation (%s, %d shared genes)", opt$method, N))
axis(1, at = seq_len(nc), labels = colnames(Mh), las = 2, cex.axis = 0.7)
axis(2, at = seq_len(nr), labels = rev(rownames(Mh)), las = 1, cex.axis = 0.7)
if (nr * nc <= 400) {
  text(rep(seq_len(nc), times = nr), rep(seq_len(nr), each = nc),
       labels = formatC(as.vector(t(Mh[nr:1, , drop = FALSE])), format = "f", digits = 2), cex = 0.5)
}
sg <- which(long$significant)
for (k in sg) {
  x <- match(long$factor_b[k], colnames(Mh)); y <- nr + 1 - match(long$factor_a[k], rownames(Mh))
  points(x, y, pch = 8, cex = 0.8)
}
mb <- which(long$mutual_best)
for (k in mb) {
  x <- match(long$factor_b[k], colnames(Mh)); y <- nr + 1 - match(long$factor_a[k], rownames(Mh))
  rect(x - 0.5, y - 0.5, x + 0.5, y + 0.5, border = "black", lwd = 2)
}
box(); par(op)
invisible(dev.off())

writeLines(c(
  "================================================================",
  " PROGRAM LOADING CORRELATION BETWEEN CELL TYPES -- SUMMARY",
  sprintf(" Generated : %s", format(Sys.time())),
  "================================================================",
  sprintf("A = %s (%d factors): %s", la, ncol(A), resolve(opt$programs_a)),
  sprintf("B = %s (%d factors): %s", lb, ncol(B), resolve(opt$programs_b)),
  sprintf("shared genes = %d, method = %s, n_top_genes = %d, ignore_case = %s", N, opt$method, topn, opt$ignore_case),
  sprintf("mutual best-match pairs: %d; significant pairs (FDR < %g and r >= %g): %d", sum(long$mutual_best), opt$fdr_thresh, opt$min_cor, sum(long$significant))
), file.path(opt$out_dir, "program_correlation_summary.txt"))

message(sprintf("\nDone. %d significant pair(s), %d mutual best-match pair(s). Outputs in: %s",
                sum(long$significant), sum(long$mutual_best), opt$out_dir))
print(head(long[long$significant, c("factor_a", "factor_b", "correlation", "correlation_fdr", "mutual_best", "jaccard_top", "overlap_fdr")], 30), row.names = FALSE)
