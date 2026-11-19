# -----------------------------------------------------------------------
# Curated-State LIGER (iNMF) Pipeline
# Base: rocker/r-ver 4.4.2 (Ubuntu 22.04)
#
# NOTE: rliger's build requirements (RcppPlanc, HDF5, BLAS/LAPACK) are more
# sensitive to OS/toolchain versions than the NMF or Spectra images. Verify
# against your environment; adjust apt packages as needed for your rliger
# version.
# -----------------------------------------------------------------------
FROM rocker/r-ver:4.4.2

LABEL maintainer="kgaulton@health.ucsd.edu" \
      description="Curated-state-guided LIGER (iNMF) on single-cell profiles"

# -----------------------------------------------------------------------
# System dependencies
# Required by Seurat, rliger/RcppPlanc, and the diagnostics packages
# -----------------------------------------------------------------------
RUN apt-get update && apt-get install -y --no-install-recommends \
        cmake \
        patch \
        libhdf5-dev \
        libcurl4-openssl-dev \
        libssl-dev \
        libxml2-dev \
        libpng-dev \
        libfontconfig1-dev \
        libharfbuzz-dev \
        libfribidi-dev \
        libfreetype6-dev \
        libtiff5-dev \
        libjpeg-dev \
        libglpk-dev \
        libgit2-dev \
        libgsl-dev \
        zlib1g-dev \
        libgeos-dev \
        gfortran \
    && rm -rf /var/lib/apt/lists/*

# RcppPlanc (rliger's iNMF backend) needs CMake >= 3.21 to build its C++
# core (PLANC) -- verify the Ubuntu 22.04 apt version clears that bar.
RUN cmake --version && \
    [ "$(cmake --version | head -1 | grep -oP '\d+\.\d+' | head -1 | cut -d. -f1)" -ge 3 ] && \
    [ "$(cmake --version | head -1 | grep -oP '\d+\.\d+' | head -1 | cut -d. -f2)" -ge 21 ] \
    || (echo "ERROR: apt's cmake is < 3.21 -- RcppPlanc will fail to build. Install a newer cmake (e.g. via pip: 'pip install cmake' or the Kitware apt repo) before proceeding." && exit 1)

# -----------------------------------------------------------------------
# R package installation
# Pinned to a Posit Package Manager CRAN snapshot for reproducibility.
# -----------------------------------------------------------------------
ENV CRAN_SNAPSHOT="https://packagemanager.posit.co/cran/2025-06-01"

# Core utilities (shared with the NMF/Spectra pipelines)
RUN Rscript -e "\
    install.packages( \
        c('optparse', 'Matrix', 'remotes', 'BiocManager', \
          'matrixStats', 'clue', 'proxy'), \
        repos = Sys.getenv('CRAN_SNAPSHOT'), \
        Ncpus = parallel::detectCores() \
    )"

# Diagnostics dependencies (plot_diagnostics.R)
RUN Rscript -e "\
    install.packages( \
        c('ggplot2', 'dplyr', 'tidyr', 'readr', 'scales', \
          'pheatmap', 'cowplot', 'ggrepel'), \
        repos = Sys.getenv('CRAN_SNAPSHOT'), \
        Ncpus = parallel::detectCores() \
    )"

# Seurat (large; own layer)
RUN Rscript -e "\
    install.packages( \
        c('Seurat', 'SeuratObject'), \
        repos = Sys.getenv('CRAN_SNAPSHOT'), \
        Ncpus = parallel::detectCores() \
    )"

# RcppPlanc (rliger's iNMF backend) -- installed and load-checked as its
# OWN layer, separately from rliger, so a build failure here is reported
# immediately with the real compiler/linker error instead of being buried
# inside rliger's `dependencies = TRUE` resolution (which is what silently
# produced a broken rliger install previously: RcppPlanc's native library
# failed to build/link, but install.packages() for rliger itself still
# "succeeded", and requireNamespace(quietly=TRUE) in the old smoke test
# swallowed the actual load error).
RUN Rscript -e "\
    install.packages( \
        'RcppPlanc', \
        repos = Sys.getenv('CRAN_SNAPSHOT'), \
        Ncpus = parallel::detectCores() \
    )" \
    && Rscript -e "library(RcppPlanc); message('OK: RcppPlanc ', as.character(packageVersion('RcppPlanc')))"

# rliger's Bioconductor dependencies. install.packages(dependencies=TRUE)
# only resolves against --repos (the CRAN snapshot), so it can't see these
# -- they must be installed via BiocManager first, same pattern used for
# NMF's Bioc deps (BiocParallel, Biobase) in the base Dockerfile.
RUN Rscript -e "\
    BiocManager::install( \
        c('S4Vectors', 'DelayedArray', 'HDF5Array'), \
        ask = FALSE, update = FALSE \
    )"

# rliger itself (CRAN)
RUN Rscript -e "\
    install.packages( \
        'rliger', \
        repos = Sys.getenv('CRAN_SNAPSHOT'), \
        dependencies = TRUE, \
        Ncpus = parallel::detectCores() \
    )" \
    && Rscript -e "library(rliger); message('OK: rliger ', as.character(packageVersion('rliger')))"

# Gene-length reference (for --donor_col pseudobulk TPM): rtracklayer parses
# the GTF, GenomicRanges computes each gene's union-exon length. Own layer
# since it's only needed the first time a given --genome is used (result is
# cached under --gene_length_cache_dir).
RUN Rscript -e "\
    BiocManager::install( \
        c('rtracklayer', 'GenomicRanges'), \
        ask = FALSE, update = FALSE \
    )"

# Signac: multiome Seurat objects carry a ChromatinAssay (ATAC) alongside
# RNA, and subsetting such an object (e.g. per --stratify_col value) fails
# with "unable to find required package 'Signac'" unless Signac's S4 class
# definitions are installed -- even though only the RNA assay is used here.
# Own layer (incl. the few system libs its Rsamtools dependency needs) so it
# doesn't invalidate the cached layers above.
RUN apt-get update && apt-get install -y --no-install-recommends \
        libbz2-dev liblzma-dev \
    && rm -rf /var/lib/apt/lists/*
RUN Rscript -e "\
    BiocManager::install( \
        c('GenomeInfoDb', 'GenomicRanges', 'IRanges', 'Rsamtools', \
          'S4Vectors', 'BiocGenerics'), \
        ask = FALSE, update = FALSE \
    )" && \
    Rscript -e "\
    install.packages( \
        'Signac', \
        repos = Sys.getenv('CRAN_SNAPSHOT'), \
        Ncpus = parallel::detectCores() \
    )"

# -----------------------------------------------------------------------
# Smoke-test: verify all packages load cleanly.
# Uses library() (not requireNamespace(quietly=TRUE)) so any load failure
# prints the real underlying error instead of a generic "failed to load".
# -----------------------------------------------------------------------
RUN Rscript -e "\
    pkgs <- c('optparse', 'Matrix', 'Seurat', 'RcppPlanc', 'rliger', 'clue', \
              'ggplot2', 'dplyr', 'pheatmap', 'cowplot', 'rtracklayer', 'GenomicRanges', 'Signac'); \
    for (p in pkgs) { \
        library(p, character.only = TRUE); \
        message('OK: ', p, ' ', as.character(packageVersion(p))) \
    }; \
    message('All packages OK')"

# -----------------------------------------------------------------------
# Pipeline scripts
# -----------------------------------------------------------------------
WORKDIR /app
COPY nmf_utils.R nmf_liger_utils.R run_liger_nmf.R plot_diagnostics.R summarize_factors.R build_gene_lengths.R cluster_cells_by_factors.R ./

# COPY preserves the source files' permission bits, which may be owner-only
# (600) on the build host. That's invisible when the container runs as root
# (the default), but breaks as soon as `docker run --user $(id -u):$(id -g)`
# is used (recommended for output file ownership -- see README) since a
# non-root user then can't even open its own entrypoint script. Normalize to
# world-readable/executable regardless of the source mode.
RUN chmod -R a+rX /app

# Mount point for input/output data
RUN mkdir /data
WORKDIR /data

# -----------------------------------------------------------------------
# Entrypoint
# Pass arguments directly:
#   docker run --rm -v $(pwd):/data liger-curated \
#     --seurat /data/obj.rds --signatures /data/sigs.gmt --outdir /data/out/
# -----------------------------------------------------------------------
ENTRYPOINT ["Rscript", "/app/run_liger_nmf.R"]
CMD ["--help"]
