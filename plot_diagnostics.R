#!/usr/bin/env Rscript
# ============================================================
# plot_diagnostics.R
# Diagnostic plots for NMF / Spectra pipeline outputs
#
# Works with outputs from either run_spectra.py or
# run_curated_nmf.R (both produce the same CSV formats).
#
# Usage:
#   Rscript plot_diagnostics.R \
#       --outdir  /path/to/results \
#       [--seurat /path/to/obj.rds | --h5ad /path/to/data.h5ad] \
#       [--pdf    /path/to/diagnostics.pdf] \
#       [--n_top  20] \
#       [--max_cells 5000] \
#       [--cell_type_col cell_type]
#
# Required packages:
#   ggplot2, dplyr, tidyr, readr, scales, pheatmap, cowplot
# Optional packages (gracefully skipped if absent):
#   ggrepel  — factor scatter labels
#   Seurat/anndata — UMAP feature plots (only with --seurat / --h5ad)
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
  library(pheatmap)
  library(cowplot)
})

has_ggrepel <- requireNamespace("ggrepel", quietly=TRUE)

# ---- CLI ---------------------------------------------------
opt_list <- list(
  make_option("--outdir",        type="character", help="Pipeline output directory [required]"),
  make_option("--seurat",        type="character", default=NULL,
              help="Seurat RDS with UMAP for feature plots [optional]"),
  make_option("--h5ad",          type="character", default=NULL,
              help="AnnData .h5ad with obsm['X_umap'] for feature plots, alternative to --seurat [optional]"),
  make_option("--pdf",           type="character", default=NULL,
              help="Output PDF path [default: <outdir>/diagnostics.pdf]"),
  make_option("--n_top",         type="integer",   default=20,
              help="Top N genes per factor in bar charts [default: 20]"),
  make_option("--max_cells",     type="integer",   default=5000,
              help="Max cells for violin plots (downsampled if larger) [default: 5000]"),
  make_option("--cell_type_col", type="character", default=NULL,
              help="Seurat metadata column to colour UMAP by cell type [optional]"),
  make_option("--meta_cols",     type="character", default=NULL,
              help=paste("Comma-separated Seurat metadata columns to plot on UMAP",
                         "(e.g. disease_status,treatment,batch) [optional]"))
)
opt <- parse_args(OptionParser(option_list=opt_list))

if (is.null(opt$outdir)) stop("--outdir is required")
outdir   <- opt$outdir
pdf_path <- if (is.null(opt$pdf)) file.path(outdir, "diagnostics.pdf") else opt$pdf

message("Output directory : ", outdir)
message("PDF              : ", pdf_path, "\n")

# ---- Safe CSV reader ----------------------------------------
read_csv_safe <- function(path, ...) {
  if (!file.exists(path)) return(NULL)
  tryCatch(
    read_csv(path, show_col_types=FALSE, ...),
    error=function(e) { message("Could not read: ", basename(path), " — ", e$message); NULL }
  )
}

# ---- Load outputs -------------------------------------------
cell_scores    <- read_csv_safe(file.path(outdir, "cell_factor_scores.csv"))
factor_summary <- read_csv_safe(file.path(outdir, "factor_summary.csv"))
top_genes      <- read_csv_safe(file.path(outdir, "top_genes_per_factor.csv"))
ff_corr_raw    <- read_csv_safe(file.path(outdir, "qc_factor_factor_correlation.csv"))
sig_corr       <- read_csv_safe(file.path(outdir, "qc_signature_score_correlation.csv"))
factor_sig_corr_long <- read_csv_safe(file.path(outdir, "factor_signature_correlations.csv"))
tech_corr      <- read_csv_safe(file.path(outdir, "qc_technical_correlations.csv"))
blacklist_corr_long  <- read_csv_safe(file.path(outdir, "qc_blacklist_correlations.csv"))

# Determine ordered factor names (excluding background)
factor_names <- character(0)
if (!is.null(factor_summary)) {
  factor_names <- factor_summary$factor[!factor_summary$is_background]
} else if (!is.null(cell_scores)) {
  factor_names <- setdiff(names(cell_scores), c("cell_id", "background"))
}
n_factors <- length(factor_names)
message("Factors detected: ", paste(factor_names, collapse=", "))

# Per-factor colour palette
palette_base <- c("#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F",
                  "#EDC948","#B07AA1","#FF9DA7","#9C755F","#BAB0AC")
factor_colors <- setNames(
  colorRampPalette(palette_base)(max(n_factors, 1)),
  factor_names
)

# Shared ggplot theme
theme_diag <- theme_bw(base_size=11) +
  theme(
    panel.grid.minor  = element_blank(),
    strip.background  = element_rect(fill="grey92", colour=NA),
    plot.title        = element_text(face="bold", size=12),
    plot.subtitle     = element_text(size=9, colour="grey30"),
    axis.text         = element_text(size=9)
  )

# Open PDF device
pdf(pdf_path, width=14, height=10, onefile=TRUE)

# ============================================================
# PAGE 1: FACTOR ACTIVITY OVERVIEW
# Four panels: mean cell score, max gene loading, overlap, B_diag
# ============================================================
if (!is.null(factor_summary) && n_factors > 0) {
  fs <- factor_summary %>% filter(!is_background) %>%
    mutate(factor = factor(factor, levels=factor_names))

  p_score <- ggplot(fs, aes(x=reorder(factor, mean_cell_score), y=mean_cell_score,
                             fill=flag_inactive)) +
    geom_col(width=0.7) +
    scale_fill_manual(values=c("FALSE"="#4E79A7","TRUE"="#E15759"),
                      labels=c("FALSE"="Active","TRUE"="Flagged inactive"), name=NULL) +
    coord_flip() +
    labs(x=NULL, y="Mean cell score", title="Mean cell score per factor") +
    theme_diag + theme(legend.position="bottom")

  p_load <- ggplot(fs, aes(x=reorder(factor, max_gene_loading), y=max_gene_loading,
                            fill=flag_inactive)) +
    geom_col(width=0.7) +
    scale_fill_manual(values=c("FALSE"="#59A14F","TRUE"="#E15759"), guide="none") +
    coord_flip() +
    labs(x=NULL, y="Max gene loading", title="Max gene loading per factor") +
    theme_diag

  has_overlap <- "overlap_coef" %in% names(fs) && any(!is.na(fs$overlap_coef))
  if (has_overlap) {
    # overlap_coef means different things by pipeline: Spectra's is a true
    # bounded overlap metric (SPECTRA_overlap, 0-1), but NMF/LIGER's is a
    # Spearman correlation between gene loading and gene-set membership,
    # which CAN be negative for a factor that's anti-correlated with its
    # assigned gene set. A hardcoded [0,1] range would silently clip/drop
    # those factors (as NA fill / out-of-scale points) -- compute the range
    # from the actual data instead, always including [0,1] as a reference
    # so well-behaved factors still look the same as before.
    olap_vals <- fs$overlap_coef[is.finite(fs$overlap_coef)]
    olap_lims <- c(min(0, olap_vals), max(1, olap_vals))

    p_overlap <- ggplot(fs, aes(x=reorder(factor, overlap_coef), y=overlap_coef,
                                fill=overlap_coef)) +
      geom_col(width=0.7) +
      geom_hline(yintercept=0.3, linetype="dashed", colour="red", linewidth=0.5) +
      scale_fill_gradient2(low="#b2182b", mid="#deebf7", high="#08519c", midpoint=0,
                          limits=olap_lims, name="Overlap", guide="none") +
      coord_flip() +
      labs(x=NULL, y="Max overlap coef.", title="Gene set overlap coefficient") +
      theme_diag +
      annotate("text", x=Inf, y=0.3, label=" threshold 0.3", hjust=0, vjust=-0.5,
               colour="red", size=3)
  } else {
    p_overlap <- ggplot() + theme_void() +
      annotate("text", x=0.5, y=0.5, label="SPECTRA_overlap\nnot available", size=4,
               hjust=0.5, colour="grey50") +
      labs(title="Gene set overlap (not available)")
  }

  has_bdiag <- "B_diag" %in% names(fs) && any(!is.na(fs$B_diag))
  if (has_bdiag) {
    p_bdiag <- ggplot(fs, aes(x=reorder(factor, B_diag), y=B_diag, fill=B_diag)) +
      geom_col(width=0.7) +
      scale_fill_gradient(low="#fff7ec", high="#7f2704", name="B_diag", guide="none") +
      coord_flip() +
      labs(x=NULL, y="B_diag (eta diagonal)", title="Graph self-interaction (B_diag)") +
      theme_diag
  } else {
    p_bdiag <- ggplot() + theme_void() +
      annotate("text", x=0.5, y=0.5, label="B_diag\nnot available", size=4,
               hjust=0.5, colour="grey50") +
      labs(title="B_diag (not available)")
  }

  top_row <- plot_grid(p_score, p_load, nrow=1, align="h", axis="tb")
  bot_row <- plot_grid(p_overlap, p_bdiag, nrow=1, align="h", axis="tb")
  title   <- ggdraw() +
    draw_label("Factor Activity Overview", fontface="bold", size=14, x=0, hjust=0) +
    theme(plot.margin=margin(0,0,0,10))
  print(plot_grid(title, top_row, bot_row, ncol=1, rel_heights=c(0.08, 1, 1)))

  # Scatter: cell score vs overlap (only if we have overlap)
  if (has_overlap) {
    # Same rationale as the overlap_coef bar chart above: this can be a
    # signed correlation (NMF/LIGER) rather than a bounded [0,1] metric, so
    # use the data's own range (still including [0,1] as a reference)
    # instead of a hardcoded scale_x_continuous(limits=c(0,1)), which was
    # silently dropping any factor with a negative value as "outside the
    # scale range" (geom_point()/geom_text_repel() warnings).
    olap_vals_sc <- fs$overlap_coef[is.finite(fs$overlap_coef)]
    olap_lims_sc <- c(min(0, olap_vals_sc), max(1, olap_vals_sc))

    p_scatter <- ggplot(fs, aes(x=overlap_coef, y=mean_cell_score,
                                colour=flag_inactive)) +
      geom_point(size=4, alpha=0.85) +
      {if (has_ggrepel)
        ggrepel::geom_text_repel(aes(label=factor), size=3, max.overlaps=20,
                                 segment.colour="grey60")
      else
        geom_text(aes(label=factor), size=3, vjust=-0.8)} +
      scale_colour_manual(values=c("FALSE"="#4E79A7","TRUE"="#E15759"),
                          labels=c("FALSE"="Active","TRUE"="Flagged inactive"),
                          name="Status") +
      geom_hline(yintercept=1e-4, linetype="dashed", colour="grey50", linewidth=0.5) +
      geom_vline(xintercept=0.3,  linetype="dashed", colour="grey50", linewidth=0.5) +
      scale_x_continuous(limits=olap_lims_sc) +
      labs(x="Max overlap coefficient (gene set alignment)",
           y="Mean cell score (factor activity)",
           title="Factor quality: activity vs. gene set alignment",
           subtitle="Bottom-left quadrant = low activity AND poor gene set match (most concerning)") +
      theme_diag
    print(p_scatter)
  }
}

# ============================================================
# PAGE 2: FACTOR-FACTOR CORRELATION HEATMAP
# ============================================================
if (!is.null(ff_corr_raw)) {
  tryCatch({
    mat <- as.data.frame(ff_corr_raw)
    rn  <- mat[[1]]
    mat <- mat[, -1, drop=FALSE]
    mat <- as.matrix(mat)
    storage.mode(mat) <- "numeric"
    rownames(mat) <- colnames(mat) <- rn

    # A factor with (near-)zero variance in cell scores -- common for
    # cell-type-stratified runs where most curated states are inactive in
    # that particular stratum -- produces NaN correlations. pheatmap's
    # clustering (hclust/dist) can't handle NA/NaN/Inf at all, so sanitize
    # before plotting; 0 is a reasonable stand-in for "no defined
    # relationship" on a [-1, 1] correlation scale.
    n_bad <- sum(!is.finite(mat))
    if (n_bad > 0) {
      message(sprintf("  %d non-finite entries in factor-factor correlation (likely constant-score factors) -- setting to 0.", n_bad))
      mat[!is.finite(mat)] <- 0
    }

    # Annotation: flag background row/col
    ann_row <- data.frame(Type = ifelse(rn == "background", "Background", "Gene-set factor"),
                          row.names=rn)

    pheatmap(
      mat,
      color        = colorRampPalette(c("#2166ac", "white", "#d6604d"))(101),
      breaks       = seq(-1, 1, length.out=102),
      main         = "Factor-factor correlation of cell scores\n(|r| > 0.8 between non-background factors suggests redundancy)",
      annotation_row = ann_row,
      annotation_colors = list(Type=c("Background"="grey80","Gene-set factor"="#4E79A7")),
      display_numbers = TRUE,
      number_format   = "%.2f",
      number_color    = "black",
      fontsize_number = 7,
      fontsize        = 9,
      border_color    = NA,
      clustering_method = "ward.D2"
    )
  }, error=function(e) {
    plot.new(); title("Factor-factor correlation (rendering error)")
    message("FF corr error: ", e$message)
  })
}

# ============================================================
# PAGE 3: SIGNATURE SCORE CORRELATIONS
# ============================================================
if (!is.null(sig_corr) && nrow(sig_corr) > 0) {
  sc <- sig_corr %>%
    mutate(good  = !is.na(spearman_r) & spearman_r >= 0.3,
           label = sprintf("r=%.2f (n=%d)", spearman_r, n_sig_genes_in_matrix)) %>%
    arrange(spearman_r) %>%
    mutate(factor = factor(factor, levels=factor))

  p_sig <- ggplot(sc, aes(x=factor, y=spearman_r, fill=good)) +
    geom_col(width=0.7) +
    geom_text(aes(label=label,
                  hjust=ifelse(spearman_r >= 0, -0.05, 1.05)),
              size=3, colour="grey20") +
    geom_hline(yintercept=0.3, linetype="dashed", colour="red",  linewidth=0.6) +
    geom_hline(yintercept=0.0, colour="black", linewidth=0.3) +
    scale_fill_manual(values=c("TRUE"="#4E79A7","FALSE"="#E15759"),
                      labels=c("TRUE"="r >= 0.3","FALSE"="r < 0.3 (low)"),
                      name="Correlation") +
    scale_y_continuous(expand=expansion(mult=c(0.05, 0.25))) +
    coord_flip() +
    labs(x=NULL, y="Spearman r",
         title="Signature score correlation",
         subtitle=paste("Spearman r between factor cell scores and mean expression of curated signature genes.",
                        "\nFactors below the dashed line (r < 0.3) are not tracking their intended gene program.")) +
    theme_diag + theme(legend.position="bottom")

  print(p_sig)
}

# ============================================================
# PAGE 3B: FACTOR x CURATED-STATE CORRELATION (unassigned factors --
# e.g. the LIGER pipeline, whose factors are never renamed/forced to
# match a state). Many-to-many: every factor against every state, so
# skip entirely when qc_signature_score_correlation.csv already covered
# it (NMF/Spectra, whose factors ARE 1:1 named after their assigned state).
# ============================================================
if (!is.null(factor_sig_corr_long) && nrow(factor_sig_corr_long) > 0) {
  tryCatch({
    hm_wide <- factor_sig_corr_long %>%
      select(factor, state, cellscore_spearman_r) %>%
      pivot_wider(names_from=state, values_from=cellscore_spearman_r) %>%
      as.data.frame()
    rownames(hm_wide) <- hm_wide$factor
    hm_mat <- as.matrix(hm_wide[, -1, drop=FALSE])
    storage.mode(hm_mat) <- "numeric"
    hm_mat[!is.finite(hm_mat)] <- 0

    pheatmap(
      hm_mat,
      color   = colorRampPalette(c("#2166ac", "white", "#d6604d"))(101),
      breaks  = seq(-1, 1, length.out=102),
      main    = paste("Factor cell-score vs. curated-state signature-score correlation",
                      "(unmatched factors -- see rank_for_factor==1 in",
                      "factor_signature_correlations.csv for each factor's best match)", sep="\n"),
      display_numbers = TRUE, number_format="%.2f", number_color="black",
      fontsize_number = 7, fontsize = 9, border_color = NA,
      cluster_rows = nrow(hm_mat) > 1, cluster_cols = ncol(hm_mat) > 1,
      angle_col = 45
    )
  }, error=function(e) message("Factor x state correlation heatmap skipped: ", e$message))

  # Best-matching state per factor, as a quick bar chart (one bar per
  # factor, height = that factor's best cellscore Spearman r).
  tryCatch({
    best_match <- factor_sig_corr_long %>%
      filter(rank_for_factor == 1) %>%
      mutate(good  = !is.na(cellscore_spearman_r) & cellscore_spearman_r >= 0.3,
             label = sprintf("%s (r=%s)", state,
                             ifelse(is.na(cellscore_spearman_r), "NA", sprintf("%.2f", cellscore_spearman_r)))) %>%
      arrange(cellscore_spearman_r) %>%
      mutate(factor = factor(factor, levels=factor))

    p_best <- ggplot(best_match, aes(x=factor, y=cellscore_spearman_r, fill=good)) +
      geom_col(width=0.7) +
      geom_text(aes(label=label, hjust=ifelse(cellscore_spearman_r >= 0, -0.05, 1.05)),
                size=3, colour="grey20") +
      geom_hline(yintercept=0.3, linetype="dashed", colour="red", linewidth=0.6) +
      geom_hline(yintercept=0.0, colour="black", linewidth=0.3) +
      scale_fill_manual(values=c("TRUE"="#4E79A7","FALSE"="#E15759"),
                        labels=c("TRUE"="r >= 0.3","FALSE"="r < 0.3 (low)"),
                        name="Correlation") +
      scale_y_continuous(expand=expansion(mult=c(0.05, 0.3))) +
      coord_flip() +
      labs(x=NULL, y="Best cellscore Spearman r (any curated state)",
           title="Each factor's best-matching curated state",
           subtitle=paste("Unlike NMF/Spectra, LIGER factors are not renamed to match a state --",
                          "\nthis just shows which state each factor happens to correlate with most.",
                          "See factor_signature_correlations.csv for the full factor x state matrix.")) +
      theme_diag + theme(legend.position="bottom")

    print(p_best)
  }, error=function(e) message("Best-match-per-factor plot skipped: ", e$message))
}

# ============================================================
# PAGE 3C: FACTOR x QC BLACKLIST SIGNATURE CORRELATION (optional --
# only present when --blacklist_gmt was supplied to the pipeline).
# Many-to-many across ALL THREE pipelines: a factor is never assumed to
# correspond 1:1 to a blacklist entry, so every factor is compared against
# every technical/artifact signature (e.g. dissociation stress, ambient RNA).
# Unlike Page 3B, a HIGH correlation here is the concerning result.
# ============================================================
if (!is.null(blacklist_corr_long) && nrow(blacklist_corr_long) > 0) {
  tryCatch({
    hm_wide <- blacklist_corr_long %>%
      select(factor, blacklist_signature, cellscore_spearman_r) %>%
      pivot_wider(names_from=blacklist_signature, values_from=cellscore_spearman_r) %>%
      as.data.frame()
    rownames(hm_wide) <- hm_wide$factor
    hm_mat <- as.matrix(hm_wide[, -1, drop=FALSE])
    storage.mode(hm_mat) <- "numeric"
    hm_mat[!is.finite(hm_mat)] <- 0

    pheatmap(
      hm_mat,
      color   = colorRampPalette(c("#2166ac", "white", "#d6604d"))(101),
      breaks  = seq(-1, 1, length.out=102),
      main    = paste("Factor cell-score vs. QC blacklist signature-score correlation",
                      "(HIGH values are concerning -- see rank_for_factor==1 in",
                      "qc_blacklist_correlations.csv for each factor's strongest technical-artifact match)", sep="\n"),
      display_numbers = TRUE, number_format="%.2f", number_color="black",
      fontsize_number = 7, fontsize = 9, border_color = NA,
      cluster_rows = nrow(hm_mat) > 1, cluster_cols = ncol(hm_mat) > 1,
      angle_col = 45
    )
  }, error=function(e) message("Factor x blacklist correlation heatmap skipped: ", e$message))

  # Worst-matching (highest-correlated) blacklist signature per factor, as
  # a quick bar chart -- flags factors that most resemble a technical
  # artifact rather than a real biological program.
  tryCatch({
    worst_match <- blacklist_corr_long %>%
      filter(rank_for_factor == 1) %>%
      mutate(bad   = !is.na(cellscore_spearman_r) & cellscore_spearman_r > 0.3,
             label = sprintf("%s (r=%s)", blacklist_signature,
                             ifelse(is.na(cellscore_spearman_r), "NA", sprintf("%.2f", cellscore_spearman_r)))) %>%
      arrange(cellscore_spearman_r) %>%
      mutate(factor = factor(factor, levels=factor))

    p_worst <- ggplot(worst_match, aes(x=factor, y=cellscore_spearman_r, fill=bad)) +
      geom_col(width=0.7) +
      geom_text(aes(label=label, hjust=ifelse(cellscore_spearman_r >= 0, -0.05, 1.05)),
                size=3, colour="grey20") +
      geom_hline(yintercept=0.3, linetype="dashed", colour="red", linewidth=0.6) +
      geom_hline(yintercept=0.0, colour="black", linewidth=0.3) +
      scale_fill_manual(values=c("TRUE"="#E15759","FALSE"="#4E79A7"),
                        labels=c("TRUE"="r > 0.3 (possible artifact)","FALSE"="r <= 0.3 (clean)"),
                        name="Blacklist match") +
      scale_y_continuous(expand=expansion(mult=c(0.05, 0.3))) +
      coord_flip() +
      labs(x=NULL, y="Strongest cellscore Spearman r (any blacklist signature)",
           title="Each factor's strongest QC blacklist match",
           subtitle=paste("A high correlation here suggests the factor may be capturing a technical artifact",
                          "\n(e.g. dissociation stress, ambient RNA) rather than a real biological program.",
                          "See qc_blacklist_correlations.csv for the full factor x signature matrix.")) +
      theme_diag + theme(legend.position="bottom")

    print(p_worst)
  }, error=function(e) message("Worst-blacklist-match-per-factor plot skipped: ", e$message))
}

# ============================================================
# PAGE 4: TECHNICAL ARTIFACT CHECK (all metadata covariates)
# ============================================================
if (!is.null(tech_corr) && ncol(tech_corr) > 2) {
  p_cols <- grep("_pearson_r$",  names(tech_corr), value=TRUE)
  s_cols <- grep("_spearman_r$", names(tech_corr), value=TRUE)
  has_spearman <- length(s_cols) > 0

  if (length(p_cols) > 0) {
    # Reshape Pearson into long format
    tc_pearson <- tech_corr %>%
      filter(factor %in% factor_names) %>%
      select(factor, all_of(p_cols)) %>%
      pivot_longer(-factor, names_to="covariate", values_to="r") %>%
      mutate(covariate = gsub("_pearson_r$", "", covariate), method="Pearson")

    if (has_spearman) {
      tc_spearman <- tech_corr %>%
        filter(factor %in% factor_names) %>%
        select(factor, all_of(s_cols)) %>%
        pivot_longer(-factor, names_to="covariate", values_to="r") %>%
        mutate(covariate = gsub("_spearman_r$", "", covariate), method="Spearman")
      tc_long <- bind_rows(tc_pearson, tc_spearman) %>%
        mutate(factor = factor(factor, levels=factor_names),
               method = factor(method, levels=c("Pearson","Spearman")))
    } else {
      tc_long <- tc_pearson %>%
        mutate(factor = factor(factor, levels=factor_names),
               method = factor("Pearson", levels="Pearson"))
    }
    tc_long <- tc_long %>% mutate(suspect = abs(r) > 0.3)

    # Paginate: ≤6 covariates per page to stay readable
    all_covariates <- unique(tc_long$covariate)
    n_covs_per_page <- 6

    for (cov_start in seq(1, length(all_covariates), by=n_covs_per_page)) {
      cov_batch <- all_covariates[cov_start:min(cov_start + n_covs_per_page - 1,
                                                length(all_covariates))]
      tc_page <- tc_long %>% filter(covariate %in% cov_batch)

      # Determine a good facet column count
      n_facets  <- length(cov_batch)
      facet_ncol <- if (n_facets <= 2) n_facets else if (n_facets <= 4) 2 else 3

      p_tech <- ggplot(tc_page,
                       aes(x=reorder(factor, abs(r)), y=r,
                           fill=interaction(suspect, method),
                           alpha=method)) +
        geom_col(position=position_dodge(width=0.75), width=0.65) +
        geom_hline(yintercept= 0.3, linetype="dashed", colour="red", linewidth=0.5) +
        geom_hline(yintercept=-0.3, linetype="dashed", colour="red", linewidth=0.5) +
        geom_hline(yintercept= 0.0, colour="black", linewidth=0.3) +
        scale_fill_manual(
          values=c(
            "FALSE.Pearson"  = "#59A14F", "TRUE.Pearson"  = "#E15759",
            "FALSE.Spearman" = "#59A14F", "TRUE.Spearman" = "#E15759"
          ), guide="none"
        ) +
        scale_alpha_manual(
          values=c("Pearson"=1.0, "Spearman"=0.45),
          name="Method (dark=Pearson, light=Spearman)"
        ) +
        facet_wrap(~covariate, ncol=facet_ncol) +
        coord_flip() +
        labs(
          x=NULL, y="Correlation coefficient (r)",
          title=sprintf("Technical artifact check: metadata correlations (%d/%d)",
                        min(cov_start + n_covs_per_page - 1, length(all_covariates)),
                        length(all_covariates)),
          subtitle=paste(
            "|r| > 0.3 (dashed) suggests possible technical confounding.",
            "Dark bars = Pearson; light bars = Spearman.",
            "Pearson >> Spearman: outlier-driven. Spearman >> Pearson: non-linear.",
            sep="\n"
          )
        ) +
        theme_diag + theme(legend.position="bottom")

      print(p_tech)
    }

    # Discordance scatter (Pearson vs Spearman, one point per factor×covariate)
    if (has_spearman) {
      disc <- inner_join(
        tc_pearson  %>% select(factor, covariate, pearson_r=r),
        tc_spearman %>% select(factor, covariate, spearman_r=r),
        by=c("factor","covariate")
      ) %>%
        mutate(discordance = abs(pearson_r) - abs(spearman_r))

      # Paginate discordance scatter by covariate too
      for (cov_start in seq(1, length(all_covariates), by=n_covs_per_page)) {
        cov_batch <- all_covariates[cov_start:min(cov_start + n_covs_per_page - 1,
                                                  length(all_covariates))]
        disc_page <- disc %>% filter(covariate %in% cov_batch)
        n_facets   <- length(cov_batch)
        facet_ncol <- if (n_facets <= 2) n_facets else if (n_facets <= 4) 2 else 3

        p_disc <- ggplot(disc_page, aes(x=spearman_r, y=pearson_r,
                                         colour=abs(discordance) > 0.15)) +
          geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey50") +
          geom_point(size=2.5, alpha=0.85) +
          {if (has_ggrepel)
            ggrepel::geom_text_repel(
              data=filter(disc_page, abs(discordance) > 0.15),
              aes(label=factor), size=2.8, max.overlaps=15, segment.colour="grey60"
            )
          } +
          scale_colour_manual(
            values=c("FALSE"="#4E79A7","TRUE"="#E15759"),
            labels=c("FALSE"="concordant (diff <= 0.15)","TRUE"="discordant (diff > 0.15)"),
            name=NULL
          ) +
          facet_wrap(~covariate, ncol=facet_ncol) +
          labs(
            x="Spearman r", y="Pearson r",
            title="Pearson vs. Spearman concordance (technical correlations)",
            subtitle=paste(
              "Diagonal = perfect agreement. Red = Pearson/Spearman diverge by >0.15.",
              "Pearson >> Spearman: outlier cells inflate the correlation.",
              "Spearman >> Pearson: monotonic but non-linear relationship.",
              sep="\n"
            )
          ) +
          theme_diag + theme(legend.position="bottom")

        print(p_disc)
      }
    }
  }
}

# ============================================================
# PAGE 5: CELL SCORE DISTRIBUTIONS
# ============================================================
if (!is.null(cell_scores) && n_factors > 0) {
  score_cols <- intersect(factor_names, names(cell_scores))
  if (length(score_cols) > 0) {
    cs <- cell_scores
    n_cells <- nrow(cs)
    if (n_cells > opt$max_cells) {
      set.seed(42)
      cs <- cs[sample(n_cells, opt$max_cells), ]
      ds_note <- sprintf(" (downsampled from %s to %s cells)",
                         format(n_cells, big.mark=","),
                         format(opt$max_cells, big.mark=","))
    } else {
      ds_note <- sprintf(" (%s cells)", format(n_cells, big.mark=","))
    }

    cs_long <- cs %>%
      select(all_of(score_cols)) %>%
      pivot_longer(everything(), names_to="factor", values_to="score") %>%
      mutate(factor = factor(factor, levels=factor_names))

    # pseudo_log_trans(sigma=...) divides by sigma internally, so sigma <= 0
    # sends every transformed value to Inf/NaN (silently dropping the whole
    # plot). The 1st percentile of ALL factors' scores combined is exactly 0
    # whenever enough factors are inactive/constant in this stratum (common
    # for cell-type-stratified runs) -- guard against that by falling back
    # to the smallest nonzero magnitude present, or a tiny epsilon.
    sigma_val <- quantile(cs_long$score, 0.01, na.rm=TRUE)
    if (!is.finite(sigma_val) || sigma_val <= 0) {
      nonzero <- abs(cs_long$score[is.finite(cs_long$score) & cs_long$score != 0])
      sigma_val <- if (length(nonzero) > 0) min(nonzero) else 1e-4
      message(sprintf("  1st-percentile sigma for pseudo-log scale was <= 0 -- using %.4g instead.", sigma_val))
    }

    # Violin + boxplot
    p_viol <- ggplot(cs_long, aes(x=factor, y=score, fill=factor)) +
      geom_violin(scale="width", trim=TRUE, alpha=0.75, linewidth=0.3) +
      geom_boxplot(width=0.07, outlier.size=0.4, fill="white", alpha=0.7, linewidth=0.4) +
      scale_fill_manual(values=factor_colors, guide="none") +
      scale_y_continuous(
        trans   = scales::pseudo_log_trans(sigma=sigma_val),
        labels  = scales::label_number(accuracy=0.001)
      ) +
      labs(x=NULL, y="Cell score (pseudo-log scale)",
           title=paste0("Cell score distributions", ds_note),
           subtitle="Violin width = density; inner box = IQR. A bimodal shape indicates a clear on/off state.") +
      theme_diag +
      theme(axis.text.x=element_text(angle=40, hjust=1))

    print(p_viol)

    # Fraction of cells "active" = above 75th percentile of all scores
    global_q75 <- quantile(cs_long$score, 0.75, na.rm=TRUE)
    frac_hi <- cs_long %>%
      group_by(factor) %>%
      summarise(frac_active = mean(score > global_q75, na.rm=TRUE), .groups="drop") %>%
      mutate(factor = factor(factor, levels=factor_names))

    p_frac <- ggplot(frac_hi, aes(x=reorder(factor, frac_active), y=frac_active,
                                   fill=factor)) +
      geom_col(width=0.7) +
      scale_fill_manual(values=factor_colors, guide="none") +
      scale_y_continuous(labels=scales::percent_format(accuracy=1)) +
      geom_hline(yintercept=1/n_factors, linetype="dashed", colour="grey40", linewidth=0.5) +
      coord_flip() +
      labs(x=NULL, y="Fraction of cells above 75th-percentile score",
           title="Factor selectivity",
           subtitle=sprintf("Dashed line = expected if factors were equally used (1/%d = %.0f%%).",
                            n_factors, 100/n_factors)) +
      theme_diag

    print(p_frac)
  }
}

# ============================================================
# PAGE 6: TOP-GENE BUBBLE PLOT (all factors together)
# ============================================================
if (!is.null(top_genes) && n_factors > 0) {
  n_bubble <- min(opt$n_top, 12)   # cap for readability in a single panel

  tg_bubble <- top_genes %>%
    filter(factor %in% factor_names) %>%
    group_by(factor) %>%
    slice_min(rank, n=n_bubble, with_ties=FALSE) %>%
    ungroup() %>%
    mutate(factor = factor(factor, levels=factor_names))

  # Order genes by the factor that gives each gene its highest loading
  gene_max_factor <- tg_bubble %>%
    group_by(gene) %>%
    slice_max(loading, n=1, with_ties=FALSE) %>%
    ungroup() %>%
    arrange(factor, desc(loading)) %>%
    pull(gene)
  gene_order <- unique(gene_max_factor)
  tg_bubble$gene <- factor(tg_bubble$gene, levels=rev(gene_order))

  p_bubble <- ggplot(tg_bubble, aes(x=factor, y=gene, size=loading, colour=factor)) +
    geom_point(alpha=0.8) +
    scale_size_continuous(range=c(1, 7), name="Loading") +
    scale_colour_manual(values=factor_colors, guide="none") +
    labs(x=NULL, y=NULL,
         title=paste("Top", n_bubble, "genes per factor"),
         subtitle="Dot size = gene loading weight; genes grouped by their highest-loading factor") +
    theme_diag +
    theme(axis.text.x  = element_text(angle=40, hjust=1),
          panel.grid.major = element_line(colour="grey90", linewidth=0.4))

  print(p_bubble)
}

# ============================================================
# PAGES 7+: PER-FACTOR GENE LOADING BAR CHARTS
# ============================================================
if (!is.null(top_genes) && n_factors > 0) {
  n_bar <- min(opt$n_top, 25)

  plots_bar <- lapply(factor_names, function(fn) {
    tg_fn <- top_genes %>%
      filter(factor == fn) %>%
      slice_min(rank, n=n_bar, with_ties=FALSE) %>%
      arrange(loading) %>%
      mutate(gene = factor(gene, levels=gene))

    if (nrow(tg_fn) == 0) return(NULL)
    col <- if (fn %in% names(factor_colors)) factor_colors[[fn]] else "#4E79A7"

    ggplot(tg_fn, aes(x=gene, y=loading)) +
      geom_col(fill=col, alpha=0.85, width=0.7) +
      coord_flip() +
      labs(x=NULL, y="Gene loading", title=fn) +
      theme_diag +
      theme(panel.grid.major.y=element_blank(),
            plot.title=element_text(colour=col, face="bold"))
  })
  plots_bar <- Filter(Negate(is.null), plots_bar)

  # Pack multiple per page (up to 4 columns × 2 rows = 8 per page)
  per_page <- 4
  for (i in seq(1, length(plots_bar), by=per_page)) {
    batch <- plots_bar[i:min(i+per_page-1, length(plots_bar))]
    title_lbl <- ggdraw() +
      draw_label("Top gene loadings per factor", fontface="bold", size=13, x=0, hjust=0) +
      theme(plot.margin=margin(0,0,0,10))
    grid_pg <- plot_grid(plotlist=batch, ncol=min(2, length(batch)), align="hv", axis="tblr")
    print(plot_grid(title_lbl, grid_pg, ncol=1, rel_heights=c(0.05, 1)))
  }
}

# ============================================================
# OPTIONAL: UMAP FEATURE PLOTS (requires --seurat or --h5ad)
# ============================================================
if (!is.null(opt$seurat) || !is.null(opt$h5ad)) {
  tryCatch({
    if (!is.null(opt$h5ad)) {
      suppressPackageStartupMessages(library(anndata))
      message("\nLoading h5ad for UMAP feature plots...")
      adata     <- anndata::read_h5ad(opt$h5ad)
      obj_meta  <- adata$obs
      # scanpy convention: obsm key 'X_umap' (or WNN/RNA-specific variants)
      red_names <- tolower(names(adata$obsm))
      umap_key  <- names(adata$obsm)[which(red_names %in% c("x_umap","x_wnn.umap","x_umap.rna"))[1]]
      umap_emb  <- if (!is.na(umap_key)) { m <- as.matrix(adata$obsm[[umap_key]])[, 1:2]; rownames(m) <- rownames(obj_meta); m }
    } else {
      suppressPackageStartupMessages(library(Seurat))
      message("\nLoading Seurat object for UMAP feature plots...")
      sobj      <- readRDS(opt$seurat)
      obj_meta  <- sobj@meta.data
      red_names <- tolower(names(sobj@reductions))
      umap_key  <- names(sobj@reductions)[which(red_names %in% c("umap","wnn.umap","umap.rna"))[1]]
      umap_emb  <- if (!is.na(umap_key)) sobj@reductions[[umap_key]]@cell.embeddings[, 1:2]
    }

    if (is.na(umap_key)) {
      message("No UMAP reduction found — skipping UMAP plots.")
    } else {
      umap_df <- as.data.frame(umap_emb)
      names(umap_df) <- c("UMAP_1","UMAP_2")
      umap_df$cell_id <- rownames(umap_df)

      # Merge cell scores
      if (!is.null(cell_scores)) {
        cs_umap <- cell_scores %>%
          select(cell_id, all_of(intersect(factor_names, names(cell_scores))))
        umap_df <- left_join(umap_df, cs_umap, by="cell_id")
      }

      # ---- Helper: categorical UMAP for a single metadata column ----
      plot_meta_umap <- function(col_name, title_prefix="UMAP") {
        vals <- obj_meta[umap_df$cell_id, col_name]
        if (is.null(vals) || all(is.na(vals))) {
          message("  Skipping '", col_name, "' — all NA or not found")
          return(invisible(NULL))
        }
        df_tmp <- umap_df
        df_tmp$meta_val <- as.factor(vals)
        n_levels <- nlevels(df_tmp$meta_val)

        # Colour palette: use a colourblind-friendly ramp for ≤12 levels,
        # then fall back to a larger qualitative palette
        pal <- if (n_levels <= 10) {
          c("#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F",
            "#EDC948","#B07AA1","#FF9DA7","#9C755F","#BAB0AC")[seq_len(n_levels)]
        } else {
          colorRampPalette(
            c("#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F",
              "#EDC948","#B07AA1","#FF9DA7","#9C755F","#BAB0AC")
          )(n_levels)
        }

        # For many levels, shrink legend text; for binary/few, keep full size
        leg_text_size <- if (n_levels > 10) 7 else 9
        ncol_leg      <- if (n_levels > 8) 2 else 1

        ggplot(df_tmp, aes(UMAP_1, UMAP_2, colour=meta_val)) +
          geom_point(size=0.35, alpha=0.5) +
          scale_colour_manual(values=pal, name=col_name, na.value="grey85") +
          labs(title=paste0(title_prefix, ": ", col_name)) +
          guides(colour=guide_legend(
            override.aes=list(size=3, alpha=1),
            ncol=ncol_leg
          )) +
          theme_diag +
          theme(axis.text=element_blank(), axis.ticks=element_blank(),
                panel.border=element_blank(), panel.grid=element_blank(),
                legend.text=element_text(size=leg_text_size),
                legend.title=element_text(size=9, face="bold"))
      }

      # ---- Cell type UMAP (--cell_type_col) ----
      if (!is.null(opt$cell_type_col) &&
          opt$cell_type_col %in% names(obj_meta)) {
        print(plot_meta_umap(opt$cell_type_col, "UMAP"))
      }

      # ---- Additional metadata UMAPs (--meta_cols) ----
      if (!is.null(opt$meta_cols)) {
        meta_col_list <- trimws(strsplit(opt$meta_cols, ",")[[1]])
        meta_col_list <- meta_col_list[nchar(meta_col_list) > 0]
        # Remove any already plotted via --cell_type_col to avoid duplicates
        meta_col_list <- setdiff(meta_col_list, opt$cell_type_col)

        valid_meta <- meta_col_list[meta_col_list %in% names(obj_meta)]
        missing    <- setdiff(meta_col_list, valid_meta)
        if (length(missing) > 0)
          message("  --meta_cols not found in Seurat metadata: ",
                  paste(missing, collapse=", "))

        if (length(valid_meta) > 0) {
          meta_plots <- lapply(valid_meta, plot_meta_umap)
          meta_plots <- Filter(Negate(is.null), meta_plots)

          per_meta_page <- 4
          for (i in seq(1, length(meta_plots), by=per_meta_page)) {
            batch <- meta_plots[i:min(i+per_meta_page-1, length(meta_plots))]
            title_lbl <- ggdraw() +
              draw_label("UMAP: sample metadata",
                         fontface="bold", size=13, x=0, hjust=0) +
              theme(plot.margin=margin(0,0,0,10))
            grid_pg <- plot_grid(plotlist=batch,
                                 ncol=min(2, length(batch)), align="hv")
            print(plot_grid(title_lbl, grid_pg, ncol=1,
                            rel_heights=c(0.05, 1)))
          }
        }
      }

      # ---- One feature plot per factor (4 per page) ----
      fn_present <- intersect(factor_names, names(umap_df))
      feature_plots <- lapply(fn_present, function(fn) {
        q_lo <- quantile(umap_df[[fn]], 0.02, na.rm=TRUE)
        q_hi <- quantile(umap_df[[fn]], 0.98, na.rm=TRUE)
        vals <- pmin(pmax(umap_df[[fn]], q_lo), q_hi)

        ggplot(umap_df, aes(UMAP_1, UMAP_2, colour=vals)) +
          geom_point(size=0.3, alpha=0.5) +
          scale_colour_gradientn(
            colours = c("grey92","#fec44f","#fe9929","#d95f0e","#7f2704"),
            name=NULL,
            limits=c(q_lo, q_hi)
          ) +
          labs(title=fn) +
          theme_diag +
          theme(axis.text=element_blank(), axis.ticks=element_blank(),
                panel.border=element_blank(), panel.grid=element_blank(),
                plot.title=element_text(colour=factor_colors[[fn]], face="bold"),
                legend.key.width=unit(0.4,"cm"),
                legend.key.height=unit(0.25,"cm"),
                legend.text=element_text(size=7))
      })

      title_umap <- ggdraw() +
        draw_label("UMAP: factor cell scores (clipped 2-98th pct)",
                   fontface="bold", size=13, x=0, hjust=0) +
        theme(plot.margin=margin(0,0,0,10))

      per_umap_page <- 4
      for (i in seq(1, length(feature_plots), by=per_umap_page)) {
        batch <- feature_plots[i:min(i+per_umap_page-1, length(feature_plots))]
        grid_pg <- plot_grid(plotlist=batch, ncol=min(2, length(batch)), align="hv")
        print(plot_grid(title_umap, grid_pg, ncol=1, rel_heights=c(0.05, 1)))
      }
    }
  }, error=function(e) {
    message("UMAP plots skipped: ", e$message)
  })
}

dev.off()
message("\nDiagnostics PDF written to: ", pdf_path)
