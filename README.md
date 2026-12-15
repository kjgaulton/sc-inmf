# Gene program and cell state inference with iNMF

Integrative NMF (iNMF) of single-cell RNA-seq data using [rliger](https://github.com/welch-lab/liger), plus downstream analyses: diagnostics, factor summary, enrichment tests (fgsea, cRE motif/HOMER, MAGMA GWAS), cell clustering into states, and per-donor pseudobulk TPM.

Sister repositories: [sc-nmf](https://github.com/kjgaulton/sc-nmf) (seeded NMF) and [sc-nmf-spectra](https://github.com/kjgaulton/sc-nmf-spectra) (Spectra). All three write the same core outputs (`cell_factor_scores.csv`, `factor_gene_programs.csv`, ...), so the downstream scripts here also run on their outputs.

> Note: sections below were carried over from the combined repository and may still mention the NMF and Spectra pipelines.

## Repository Contents

| File | Description |
|---|---|
| `run_liger_nmf.R` | Main LIGER (iNMF) pipeline |
| `nmf_liger_utils.R`, `nmf_utils.R` | Helper functions (`nmf_utils.R` is shared across the three pipeline repos) |
| `plot_diagnostics.R`, `summarize_factors.R` | Diagnostic PDF report and per-factor summary (run automatically by the pipeline) |
| `build_gene_lengths.R` | GENCODE gene lengths for the `--donor_col` pseudobulk TPM output |
| `cluster_cells_by_factors.R` | Cluster cells on factor scores; program usage per cluster, reproducibility across studies/samples, UMAPs, differential abundance by phenotype |
| `compare_programs_between_celltypes.R` | Correlate gene-program loadings between two cell types (Spearman by default) with significance, mutual best matches and top-gene overlap |
| `run_cre_homer_enrichment.R` | HOMER motif enrichment in cREs linked to each program's genes |
| `run_magma_enrichment.R` | MAGMA gene-set enrichment of programs for GWAS traits |
| `run_fgsea_factors.R`, `run_fgsea_gmt.R`, `run_fgsea_factor_loadings.R`, `run_fgsea_factor_loadings_directional.R` | fgsea enrichment scripts |
| `run_topgenes_enrichment_directional.R` | Top-gene overlap (Fisher) of programs with up/down gene sets, with optional pseudobulk TPM of the comparison gene |
| `top_genes_to_gmt.py`, `plot_significant_or.py` | Convert top genes to GMT; plot significant odds ratios |
| `Dockerfile` | LIGER pipeline image (also runs `cluster_cells_by_factors.R` via `--entrypoint Rscript`) |
| `Dockerfile.homer`, `Dockerfile.magma` | Images for the HOMER and MAGMA scripts |
| `gmt/` | Example and curated GMT signature files |

---

## Signature File Format (GMT)

Each row is one cell state, tab-delimited:

```
name<TAB>description<TAB>gene1,gene2,gene3,...
```

Example:
```
mature_beta_cell    mature beta cell identity    INS,IAPP,MAFA,PDX1,NKX6-1,NEUROD1
stressed_beta_cell  ER stress / UPR program      DDIT3,ATF4,XBP1,HSPA5,EDEM1
```

Lines beginning with `#` are treated as comments and skipped. Duplicate gene names within a state are silently deduplicated.

---


---

## LIGER Pipeline (R)

LIGER's integrative NMF (iNMF) jointly factorizes one or more datasets into a shared gene-loading matrix (`W`) and dataset-specific cell-loading matrices (`H`), aligned via quantile normalization. Unlike NMF's seeded `H` init or Spectra's Bayesian gene-set prior, **iNMF has no native mechanism for injecting curated gene sets into the factorization itself.** This pipeline:

1. Runs fully unsupervised iNMF at rank `k` = number of curated states (or `--n_factors`)
2. Keeps factors **generically named** — `<prefix>_factor1`, `<prefix>_factor2`, ... (`--factor_prefix`, default `"Factor"`, or the `--stratify_col` value when stratifying, e.g. `Alpha_factor1`) — factors are never renamed or forced to match a curated state
3. Separately reports how strongly **every** factor correlates with **every** *relevant* curated state in `factor_signature_correlations.csv`, by both gene loading (does the factor's gene program overlap this gene set) and cell-score (does the factor's per-cell activity track the mean expression of this gene set) — a many-to-many report, not a 1:1 label. "Relevant" states are determined by `--celltype_label` (see `--stratify_col` above): when stratifying by cell type, only curated states whose *name* matches the stratum (e.g. an "Alpha" stratum only gets compared against states containing "alpha") are used — comparing an Alpha-cell factor against a ductal-cell signature isn't a meaningful QC check.

This means LIGER factor identities are **discovered, not imposed** — a meaningfully different guarantee than NMF/Spectra's seeded approach, and it's on you to interpret which curated state(s) a factor resembles, rather than trusting a column header. Use `factor_signature_correlations.csv`'s `rank_for_factor == 1` rows for each factor's best match(es), or `rank_for_state == 1` for each state's best-matching factor(s); `factor_summary.csv`'s `overlap_coef` column reports each factor's own best gene-loading correlation against any state (not a unique/exclusive assignment) as a quick activity-overview signal.

### Quick start

```bash
Rscript run_liger_nmf.R \
  --seurat     my_cells.rds \
  --signatures my_signatures.gmt \
  --outdir     liger_results/
```

For AnnData input, use `--h5ad my_cells.h5ad` in place of `--seurat` (requires the `anndata` R package; `--assay` is ignored, `--layer` optionally selects an `adata.layers` entry instead of `adata.X`, and `--umi_col`/`--mito_col` name `obs` columns). Everything else is identical.

### Key options

Preprocessing options (`--assay`, `--layer`, `--subset_col`/`--subset_val`, `--min_umi`/`--max_umi`/`--max_mito`, `--umi_col`/`--mito_col`, `--max_cells`, `--min_cells_per_gene`/`--min_genes_per_cell`, `--scale_factor`, `--no_filter_mt`/`--no_filter_ribo`, `--n_hvg`, `--rng_seed`, `--n_top_genes`, `--skip_diagnostics`, `--diag_meta_cols`, `--diag_n_top`, `--diag_max_cells`) are **identical in name and behavior** to the Spectra pipeline — see the table above. Differences and LIGER-specific additions:

| Option | Default | Description |
|---|---|---|
| `--lam` | 5 | iNMF regularization (dataset-alignment penalty). **Semantically different from Spectra's `--lam`** (gene-set prior weight) — same flag name, different meaning. |
| `--n_factors` | # curated states | Rank `k`. Unlike Spectra, there is no background factor. |
| `--n_iter` | 30 | Max iNMF ALS iterations (LIGER's own scale — not comparable to Spectra's training epochs). |
| `--cell_type_col` | — | Accepted for CLI parity with Spectra; recorded in `run_summary.txt` only. LIGER has no cell-type-aware joint model — use `--stratify_col` for separate per-cell-type runs instead. |
| `--factor_prefix` | `"Factor"`, or the `--stratify_col` value when stratifying | Prefix for generic factor names (`<prefix>_factor1`, `<prefix>_factor2`, ...). Factors are never renamed to a curated state — see `factor_signature_correlations.csv`. |
| `--celltype_label` | unset (all states), or the `--stratify_col` value when stratifying | Restrict factor↔signature matching to curated states whose *name* contains this cell type (case-insensitive substring token match — e.g. `"alpha"` matches `pancreas_alpha_cell_...` but not `pancreas_ductal_cell_...`). Falls back to comparing against all states (with a warning) if nothing matches by name. |
| `--batch_col` | — | Metadata column identifying study/batch. When set, splits cells into per-batch datasets for LIGER's cross-dataset integration. **Default: unset — single dataset, no integration**, matching Spectra's single-pass behavior. |
| `--min_cells_per_batch` | 30 | Drop batches with fewer cells than this. |
| `--stratify_col` | — | Metadata column to loop over, running the full pipeline separately per value and writing to `<outdir>/<value>/`. Default: unset (single flat run). |
| `--min_cells_per_stratum` | 500 | Skip a stratum with fewer cells than this. |
| `--max_cells_per_stratum` | — | Cap cells per stratum before QC. |
| `--auto_k` | off | Enable the stability-based automatic rank search (10 reps per k by default; expensive). Off by default — rank defaults to the curated state count, like NMF/Spectra. |
| `--k_grid_min` / `--k_grid_max` / `--k_grid_step` | 10 / 24 / 2 | Rank grid searched when `--auto_k` is set. |
| `--k_grid_reps` | 10 | Repeats per rank for stability scoring. |
| `--blacklist_gmt` | unset | Optional GMT of technical/QC "bad cell" signatures, same as Spectra/NMF. Unlike curated-state matching, **never restricted by `--celltype_label`** — technical artifacts aren't cell-type-specific, so every factor is compared against every blacklist entry regardless of `--stratify_col`. Writes `qc_blacklist_correlations.csv`. Off by default. |
| `--blacklist_identity_pattern` | `identity\|lineage` | Regex (case-insensitive) identifying which `--blacklist_gmt` entries are cell-type identity/lineage marker sets rather than true technical/QC artifact signatures. A factor is never flagged against an identity/lineage entry that matches its own identity; it's still compared against that entry for every other factor. Since LIGER factors are generically named (`Factor1`, `Factor2`, ...), "own identity" here is each factor's best-matching curated state (top rank in `factor_signature_correlations.csv`), not the factor's own name. See "Identity/lineage blacklist exclusion" below. |
| `--blacklist_celltypes_key` | `celltypes` | Description field name (e.g. `celltypes=alpha,beta,delta`) an identity/lineage entry can use to explicitly declare which cell type(s) it covers, same as Spectra/NMF. See "Identity/lineage blacklist exclusion" below. |
| `--curated_celltype_key` | `cell_type` | Description field name each entry in `--signatures` must use to declare its own cell type, same as Spectra/NMF. "Own cell type" here is each factor's best-matching curated state (top rank in `factor_signature_correlations.csv`), same convention as blacklist exclusion above. Writes `qc_crosscelltype_correlations.csv`. See "Cross-cell-type contamination QC" below. |
| `--contamination_thresh` | 0.5 | Correlation (gene-loading OR cell-score) above which a factor's match to an OTHER cell type's curated state is flagged as possible contamination, same as Spectra/NMF. Counts toward `overall_verdict`. |
| `--identity_key` | `identity` | Description field name each entry in `--signatures` can use to declare itself a shared/non-identity program via `identity=false`, excluding it as a cross-cell-type contamination target for EVERY factor, same as Spectra/NMF. See "Cross-cell-type contamination QC" below. |
| `--technical_vars_file` | unset (auto-detect all numeric columns) | Optional path to a text file listing metadata column names (one per line, `#` comments allowed) to test in `qc_technical_correlations.csv`, same as Spectra/NMF. |
| `--technical_exclude_pattern` | unset (no exclusion) | Optional regex (case-insensitive) matched against metadata column names, excluding matches (e.g. disease/condition covariates) from `qc_technical_correlations.csv` entirely, same as Spectra/NMF. |
| `--donor_col` | unset (off) | Metadata column identifying donor/subject. If set, writes a per-donor pseudobulk TPM table for **every gene** to `pseudobulk_donor_tpm.csv`, computed per run (i.e. per stratum, when `--stratify_col` is set — one table per cell type). Requires `--genome`. See "Per-donor pseudobulk TPM" below. |
| `--genome` | unset | Genome build for gene-length lookup (TPM normalization), e.g. `hg38`, `hg19`, `mm10`, `mm39`. Required if `--donor_col` is set. |
| `--gene_length_cache_dir` | `gene_length_cache` | Directory to cache the downloaded/derived gene-length reference (once per genome, reused across runs/strata/cell types). |
| `--gtf_url` | unset | Override GTF download URL for `--genome` (required for genome builds without a built-in GENCODE URL). |
| `--min_cells_per_donor` | 10 | Donors with fewer cells than this are still included in `pseudobulk_donor_tpm.csv` but flagged `low_cells=TRUE` in `pseudobulk_donor_summary.csv`. |

`--n_hvg` behaves slightly differently under the hood: when set, the same top-N-by-variance selection used by Spectra/NMF (signature genes always retained) is forced as LIGER's variable-feature set. When unset, LIGER's own `selectGenes()` picks variable genes using its native method — a known deviation from Spectra's "no HVG filter by default" behavior, since LIGER's standard workflow expects some form of variable gene selection before scaling.

### Docker (LIGER pipeline)

```bash
docker build -t liger-curated .

docker run --rm \
  -v /path/to/data:/data \
  -v /path/to/results:/results \
  liger-curated \
  --seurat /data/my_cells.rds \
  --signatures /data/signatures.gmt \
  --outdir /results/liger_output
```

### Dependencies

```r
install.packages(c("optparse", "Matrix", "matrixStats", "clue", "Seurat", "rliger"))
```

---


## Outputs

All three pipelines write the same core output files (LIGER has no background factor; its factors are generically named rather than curated-state-matched — see below):

| File | Description |
|---|---|
| `cell_factor_scores.csv` | Cells × factors — each cell's loading on each latent factor |
| `factor_gene_programs.csv` | Factors × genes (NMF) or genes × factors (Spectra, LIGER) — gene weights |
| `top_genes_per_factor.csv` | Long format: `factor`, `rank`, `gene`, `loading` |
| `factor_summary.csv` | Per-factor QC: mean cell score, max gene loading, overlap coefficient, B_diag, inactive flag |
| `run_summary.txt` | All parameters, QC stats, and timestamp |

### QC tables (all three pipelines)

| File | Pipelines | Description |
|---|---|---|
| `qc_factor_factor_correlation.csv` | NMF, Spectra, LIGER | Spearman correlation matrix of factor cell scores (rank-based, so outlier cells don't dominate). `\|r\| > 0.8` between non-background factors suggests redundancy — see `--redundancy_thresh` in Factor Summary Report below. |
| `qc_signature_score_correlation.csv` | NMF, Spectra | Pearson and Spearman r between each factor's cell scores and mean expression of *its assigned* curated signature genes (valid because Spectra/NMF factors are 1:1 named after a state). Spearman r < 0.3 flags a factor not tracking its intended program (Spearman is the default metric project-wide; Pearson is also included for reference). |
| `factor_signature_correlations.csv` | LIGER only | The LIGER analog of the table above, generalized to many-to-many since LIGER factors aren't assigned a single state: every factor × every curated state, with both gene-loading and cell-score correlations, plus `rank_for_factor`/`rank_for_state` to pull out best matches from either direction. |
| `qc_technical_correlations.csv` | NMF, Spectra, LIGER | Pearson and Spearman correlation of factor scores with **all numeric metadata columns** by default (UMI count, gene count, mito percent, doublet scores, cell cycle scores, etc.), or with just the columns listed in `--technical_vars_file` if supplied. Columns matching `--technical_exclude_pattern` (e.g. disease/condition covariates) are excluded entirely. Includes discordance metric to distinguish outlier-driven from robust associations. |
| `qc_blacklist_correlations.csv` | NMF, Spectra, LIGER (optional; requires `--blacklist_gmt`) | Every factor × every QC "blacklist" signature (e.g. dissociation stress, ambient RNA contamination), with both gene-loading and cell-score correlations, plus `rank_for_factor`/`rank_for_blacklist_signature`. Always many-to-many across all three pipelines, since a factor is never assumed to correspond 1:1 to a technical-artifact signature. A HIGH correlation here is the concerning result — see `rank_for_factor==1` for each factor's strongest artifact match. Identity/lineage entries matching a factor's own cell type are excluded from that factor's comparisons — see below. |
| `qc_crosscelltype_correlations.csv` | NMF, Spectra, LIGER | Every factor × every curated state from a DIFFERENT cell type (per each state's `cell_type=` field), with both gene-loading and cell-score correlations, plus `rank_for_factor`/`rank_for_other_state`. A HIGH correlation here suggests contamination (ambient RNA, doublets, imperfect stratification), not real biology — see `rank_for_factor==1` for each factor's strongest cross-cell-type match. Unlike `qc_blacklist_correlations.csv`, this **does** feed into `overall_verdict` in the Factor Summary Report. See "Cross-cell-type contamination QC" below. |

#### Identity/lineage blacklist exclusion

Some blacklist GMTs (e.g. the CMD-KP "bad cell QC" collections) mix true technical/QC artifact signatures (dissociation stress, ambient RNA contamination) together with cell-type identity or lineage marker gene sets. A factor genuinely capturing, say, an alpha-cell program will legitimately correlate with an "alpha cell identity" blacklist entry — that's real biology, not a technical confound, and shouldn't be flagged as a possible blacklist match.

All three pipelines handle this automatically: any `--blacklist_gmt` entry whose name or GMT description matches `--blacklist_identity_pattern` (default `identity|lineage`) is treated as an identity/lineage set rather than a technical artifact. Such an entry is excluded from a factor's blacklist comparison **only when it matches that factor's own cell type**, and it is still compared normally against every other factor. "Own cell type" is the factor's own name for NMF and Spectra (1:1 factor-to-state naming), and each factor's best-matching curated state for LIGER (generic factor names). Non-identity/lineage entries (true technical artifacts) are never excluded and are always compared against every factor.

In practice, this means the original, unfiltered blacklist GMT can be passed directly to `--blacklist_gmt` — there's no need to maintain a separate hand-filtered "no identity" copy of the file (e.g. a `*.noidentity.gmt` variant) just to avoid false-positive blacklist flags on a factor's own cell type.

**Which cell type(s) does an identity/lineage entry cover?** For a signature that maps to exactly one cell type, matching against its name or description alone is usually enough (e.g. `qc_pancreatic_alpha_cell_identity` matches an "Alpha" factor by name). But a combined signature covering *multiple* cell types (a pan-endocrine or pan-immune identity set, for example) can't be reliably resolved by fuzzy text matching — its name won't mention every subtype it covers, and relying on some other field (like a `source=` list) to happen to spell them out is fragile.

For this case, annotate the GMT description with an explicit `celltypes=` field (comma-separated), and the pipelines will match against that list directly instead of guessing from free text. `--blacklist_celltypes_key` controls the field name if you'd rather call it something else. For example, your `qc_bad_pancreas_endocrine_identity` signature covers all four endocrine subtypes (it contains INS, GCG, SST, PPY — beta, alpha, delta, and PP/gamma markers together), so it should be annotated like this:

```
qc_bad_pancreas_endocrine_identity	category=offtarget_identity;tier=hard_exclude_if_incompatible;celltypes=alpha,beta,delta,pp,gamma;source=qc_pancreatic_beta_cell_identity,qc_pancreatic_alpha_cell_identity,qc_pancreatic_delta_cell_identity,qc_pancreatic_pp_gamma_cell_identity;n_genes=37;exclude_when=High outside pancreas endocrine cells, or high for the wrong endocrine subtype in subtype-specific analyses.	INS IAPP MAFA PDX1 NKX6-1 NEUROD1 PCSK1 PCSK2 SLC30A8 G6PC2 ERO1B ADCYAP1 RBP4 PAX6 GCG ARX IRX2 TTR TM4SF4 GC DPP4 MAFB FEV MAOB KCNJ3 CHGB SST HHEX LEPR SLC18A1 RGS2 GHSR GPR183 PPY PYY CHGA ISL1
```

With `celltypes=alpha,beta,delta,pp,gamma` added, this entry is excluded from the blacklist comparison for your Alpha, Beta, Delta, and PP/Gamma factors specifically (whichever token matches each factor's own curated state name), while still being compared normally against every other factor (ductal, macrophage, stellate, etc.) — so it still catches an off-target factor that's picked up endocrine identity genes it shouldn't have.

#### Cross-cell-type contamination QC

Beyond checking each factor against its *own* curated state (`qc_signature_score_correlation.csv` / `factor_signature_correlations.csv`) and against technical-artifact blacklist signatures (`qc_blacklist_correlations.csv`), all three pipelines also check every factor against every curated state belonging to a **different** cell type. A factor that's supposed to represent, say, hepatocytes but correlates strongly with an endothelial or immune curated state is a real red flag — ambient RNA, doublets, or imperfect cell-type stratification — not a benign result, which is why (unlike the blacklist and similarity checks above) this **does count toward `overall_verdict`** in the Factor Summary Report.

This requires every entry in the *curated-state* GMT (`--signatures`, not the blacklist) to declare its own cell type via an explicit `cell_type=` description field — there is deliberately **no fuzzy name-matching fallback** here, unlike `--blacklist_celltypes_key`: a state with no `cell_type=` field is excluded from the check entirely (for both "own type" and "other type" purposes) rather than guessed at from its name. `--curated_celltype_key` controls the field name if you'd rather call it something else. For example:

```
pancreas_alpha_cell_identity	cell_type=alpha;source=...	GCG ARX IRX2 ...
pancreas_beta_cell_identity	cell_type=beta;source=...	INS IAPP MAFA ...
liver_hepatocyte_identity	cell_type=hepatocyte;source=...	ALB APOA1 TTR ...
liver_endothelial_identity	cell_type=endothelial;source=...	PECAM1 VWF CDH5 ...
```

A state can list more than one value (`cell_type=alpha,beta`) if it genuinely spans multiple cell types — matching then treats any shared value as "same type." "Own cell type" is looked up the same way "own identity" is for blacklist exclusion: the factor's own name for NMF/Spectra (1:1 factor-to-state naming), and each factor's best-matching curated state for LIGER (generic factor names). If a factor's own state has no `cell_type=` field, its own type can't be determined and it's skipped from this check entirely (contamination QC is reported as "unknown" for that factor in `factor_report_table.csv`).

##### Excluding shared/non-identity programs from contamination targets

Not every curated state is a true cell-type identity program. Some are legitimately shared **across** cell types — ER stress, hypoxia, cell cycle phase, and similar generic stress/state programs can be genuinely active in almost any cell type. If a factor from one cell type correlates with one of these curated states from a *different* cell type, that's not evidence of contamination; it's just the shared program being real in both places. Without a way to say "don't use this state as a contamination target," these shared states would get flagged as false-positive contaminants for otherwise-clean factors.

To fix this, annotate any such state with `identity=false` in its GMT description (field name configurable via `--identity_key`, default `"identity"`). A state marked `identity=false` is excluded as a cross-cell-type contamination **target** for every factor, not just factors of its own cell type — it simply never participates in the "other cell type" comparison. States with no `identity=` field, or any value other than `false`/`0`/`no` (case-insensitive), are treated as `identity=true` — the default requires no annotation at all, so you only need to mark the shared/non-identity states you want excluded:

```
pancreas_alpha_cell_identity	cell_type=alpha;identity=true;source=...	GCG ARX IRX2 ...
liver_hepatocyte_identity	cell_type=hepatocyte;identity=true;source=...	ALB APOA1 TTR ...
er_stress_response	identity=false;source=...	HSPA5 DDIT3 ATF4 XBP1 ...
```

Here, `er_stress_response` has no `cell_type=` field either, so it's already excluded from the check as "unclassified" (per the section above) — `identity=false` matters most for a shared state that *does* have a (possibly multi-value) `cell_type=` field, e.g. a stress program you've validated in several cell types and tagged `cell_type=hepatocyte,myeloid,endothelial`: without `identity=false`, it would still be usable as a contamination target against every OTHER cell type not in that list.

### Per-donor pseudobulk TPM

All three pipelines can optionally write a per-donor pseudobulk expression table for **every gene** in the assay — not just the HVG/MT-ribo/blacklist-restricted genes each pipeline ends up factorizing. Off by default; enabled by passing `--donor_col` (the Seurat metadata column identifying donor/subject) and `--genome` (needed for TPM's length normalization — see below).

| File | Description |
|---|---|
| `pseudobulk_donor_tpm.csv` | Genes × donors. Raw counts are summed across all cells belonging to each donor within this run's QC'd cell population (post `--min_umi`/`--max_umi`/`--max_mito`, but *before* any HVG selection, MT/ribosomal exclusion, or blacklist-driven gene restriction), then TPM-normalized per donor. |
| `pseudobulk_donor_summary.csv` | One row per donor: `donor`, `n_cells`, `low_cells` (TRUE if below `--min_cells_per_donor`, default 10 — such donors are still included in the TPM table, just flagged). |
| `pseudobulk_genes_missing_length.txt` | Written only if some genes had no match in the gene-length reference (see below) — those genes are excluded from `pseudobulk_donor_tpm.csv` since TPM is undefined without a length. |

For the LIGER pipeline specifically, this runs once per invocation — i.e. once per stratum when `--stratify_col` is set, so each `<outdir>/<stratum>/` gets its own `pseudobulk_donor_tpm.csv` scoped to that cell type. NMF and Spectra only support a single `--subset_col`/`--subset_val` subset per invocation (see "Does this script run one cell type at a time?" — run each cell type as a separate invocation for those two pipelines).

**Why TPM needs `--genome`.** Unlike CPM (counts per million), TPM also normalizes for each gene's length, so a longer gene doesn't appear more highly expressed purely because it accumulates more reads. There's no gene-length reference anywhere in this repo, so the first time a given `--genome` build is used, the pipeline downloads a GENCODE GTF and computes each gene's union-exon length (merging overlapping exons, then summing their widths) — built-in URLs are provided for `hg38`, `hg19`, `mm10`, and `mm39`; any other build needs `--gtf_url` pointing at a gzipped GTF. The result is cached under `--gene_length_cache_dir` (default `gene_length_cache`) as a plain `<genome>_gene_lengths.tsv`, so later runs against the same genome (including different cell types/strata) reuse it instantly instead of re-downloading/re-parsing.

This computation lives in `get_or_build_gene_lengths()` in `nmf_utils.R`, requires the `rtracklayer` and `GenomicRanges` Bioconductor packages, and can also be run standalone ahead of time:

```bash
Rscript build_gene_lengths.R --genome hg38 --cache_dir gene_length_cache
```

`run_spectra.py` doesn't reimplement GTF parsing in Python — it shells out to `build_gene_lengths.R` (via `Rscript`) the first time a given genome's cache is missing, then just reads the resulting TSV directly for every run after that (including from the other two pipelines, if they share the same `--gene_length_cache_dir`).

---

## Diagnostic Plots

`plot_diagnostics.R` generates a multi-page PDF from pipeline outputs.

```bash
Rscript plot_diagnostics.R \
  --outdir  spectra_results/ \
  [--seurat my_cells.rds] \
  [--pdf    diagnostics.pdf] \
  [--n_top  20]
```

Pages produced:

1. **Factor activity overview** — mean cell score, max gene loading, overlap coefficient, B_diag; scatter of activity vs. gene set alignment
2. **Factor-factor correlation heatmap** — flags redundant factors
3. **Signature score correlation** *(Spectra/NMF)* — Spearman r bar chart; flags factors not tracking their curated program
3b. **Factor × curated-state correlation** *(LIGER only, requires `factor_signature_correlations.csv`)* — heatmap of every factor against every curated state, plus a bar chart of each factor's single best-matching state
3c. **Factor × QC blacklist correlation** *(any pipeline, requires `--blacklist_gmt` and `qc_blacklist_correlations.csv`)* — heatmap of every factor against every blacklist signature, plus a bar chart of each factor's strongest technical-artifact match (a HIGH value here is the concerning result, unlike 3/3b)
4. **Technical artifact check** — Pearson and Spearman correlation with all numeric metadata columns (UMI, gene count, mito, doublet scores, cell cycle, etc.); paginated at 6 covariates per page; discordance scatter to distinguish outlier-driven from robust correlations
5. **Cell score distributions** — violin + boxplot per factor (pseudo-log scale)
6. **Top-gene bubble plot** — top N genes across all factors simultaneously
7. **Per-factor gene loading bars** — individual bar charts, multiple per page
8. **UMAP feature plots** *(optional, requires `--seurat` or `--h5ad`)* — factor scores projected onto UMAP

### Dependencies

```r
install.packages(c("optparse","ggplot2","dplyr","tidyr","readr",
                   "scales","pheatmap","cowplot"))
# Optional: install.packages("ggrepel")  # better label placement
```

---

## Factor Summary Report

`summarize_factors.R` closes the loop after diagnostics: for every non-background factor it combines activity, independence, technical QC, and cross-cell-type contamination into a single verdict, so you don't have to page through the diagnostics PDF to decide which factors are trustworthy. Similarity to curated states and QC blacklist matches are also reported per factor, but **neither counts toward the verdict** — a factor can capture a real biological program without a matching curated gene set (so a weak similarity match isn't on its own evidence of a problem), and a strong blacklist match is worth a human look but isn't reliable enough on its own to mark a whole factor bad. Both are still clearly surfaced (status columns, `top_blacklist_match`/`blacklist_match_corr`, and their own narrative lines) so you can review them without them dragging down `overall_verdict`. It runs automatically at the end of all three pipelines (right after `plot_diagnostics.R`), unless `--skip_diagnostics` is set, and can also be run standalone on any existing output directory:

```bash
Rscript summarize_factors.R \
  --outdir results_dir/ \
  [--out_prefix results_dir/factor_report] \
  [--redundancy_thresh 0.8] \
  [--similarity_thresh 0.3] \
  [--technical_thresh 0.5] \
  [--blacklist_thresh 0.7] \
  [--contamination_thresh 0.5]
```

It requires only `factor_summary.csv` (present for all three pipelines) and auto-detects whichever QC files are available, reporting a dimension as "unknown" rather than failing if a file is missing. Every dimension is **Spearman**-based by default project-wide (rank-based, so a few outlier cells don't trigger a false flag): independence, technical, similarity, and blacklist checks all rank/flag on Spearman r, and cross-cell-type contamination checks **both** gene-loading and cell-score Spearman correlation, flagging if either crosses threshold. Pearson columns remain in the underlying CSVs as supplementary information but no longer drive any ranking or flag. Four dimensions contribute to flags/`overall_verdict` — activity, independence, technical confounds, and cross-cell-type contamination. Similarity to curated states and QC blacklist match are computed and reported the same way but are both **informational only**:

| Dimension | Source file | Metric | Counts toward verdict? | Logic |
|---|---|---|---|---|
| Activity | `factor_summary.csv` | — | Yes | Flags factors already marked `flag_inactive` |
| Independence | `qc_factor_factor_correlation.csv` | Spearman | Yes | Finds the most correlated other factor; flags "redundant" if `\|r\|` exceeds `--redundancy_thresh` (default **0.8**) |
| Similarity to curated states | `qc_signature_score_correlation.csv` (Spectra/NMF, 1:1) or `factor_signature_correlations.csv` (LIGER, many-to-many — uses each factor's `rank_for_factor == 1` best match) | Spearman | **No — informational only** | Reports "no_strong_match" if the best correlation is below `--similarity_thresh` (default 0.3), but this never adds to `flags` or affects `overall_verdict` |
| Technical confounds | `qc_technical_correlations.csv` | Spearman | Yes | Finds the metadata covariate with the largest `\|r\|`; flags "possible_confound" if it exceeds `--technical_thresh` (default **0.5**) |
| QC blacklist match | `qc_blacklist_correlations.csv` (optional, requires `--blacklist_gmt` on the pipeline run) | Spearman | **No — informational only** | Finds each factor's strongest match among all blacklist signatures by max `cellscore_spearman_r` (matching the file's own Spearman-based `rank_for_factor`); reports "possible_blacklist_match" if it exceeds `--blacklist_thresh` (default **0.7**), surfaced via `blacklist_status`/`top_blacklist_match`/`blacklist_match_corr` and its own narrative line, but never adds to `flags` or affects `overall_verdict` |
| Cross-cell-type contamination | `qc_crosscelltype_correlations.csv` (requires curated states annotated with `cell_type=`, see `--curated_celltype_key`) | Spearman (gene-loading OR cell-score) | **Yes** | Finds each factor's strongest match among curated states from a DIFFERENT cell type, by max of `gene_loading_corr`/`cellscore_spearman_r`; flags "possible_contaminant" if it exceeds `--contamination_thresh` (default **0.5**), surfaced via `contamination_status`/`top_contaminant_state`/`top_contaminant_celltype` and adds `CONTAMINATION_<state>` to `flags` |

Outputs (written next to the pipeline's other results):

| File | Description |
|---|---|
| `factor_report_table.csv` | One row per factor with all status columns (`activity_status`, `independence_status`, `similarity_status`, `technical_status`, `blacklist_status`, `contamination_status`), the specific values/partners behind each, an aggregate `flags` column, and an `overall_verdict` of `high_confidence` or `flagged` |
| `factor_report.txt` | Human-readable narrative: header summary stats across all factors, followed by a per-factor block written in plain language |

---

## Enrichment Analysis

### Against factor gene programs

Tests whether curated factor programs are enriched among DESeq2-ranked genes.

```bash
Rscript run_fgsea_factors.R \
  --de_results   deseq2_results.csv \
  --top_genes    spectra_results/top_genes_per_factor.csv \
  --outdir       fgsea_factors/
```

### Against an external GMT file

Tests arbitrary gene sets (e.g., MSigDB hallmarks) against DESeq2 results.

```bash
Rscript run_fgsea_gmt.R \
  --de_results   deseq2_results.csv \
  --gmt          h.all.v2023.1.Hs.symbols.gmt \
  --outdir       fgsea_gmt/ \
  [--min_size 5] \
  [--ignore_case]
```

Both scripts expect a DESeq2 results CSV with columns: `gene`, `stat` (Wald statistic), `log2FoldChange`, `pvalue`, `padj`. The ranking statistic is configurable (`--rank_by stat|log2FoldChange|signed_log10p`).

### Post-hoc: what does each factor look like, independent of any DE comparison?

`run_fgsea_factor_loadings.R` needs no DESeq2 results at all. For each factor, it ranks every gene by its loading in `factor_gene_programs.csv` (most defining genes for that factor first) and runs fgsea against an external GMT — the reverse direction of `run_fgsea_factors.R`, and useful any time you want to characterize factors on their own terms (e.g. "does the LIGER factor matched to 'stressed_beta_cell' actually look like an ER-stress/UPR program when tested against a curated UPR gene set, or a broader hallmark collection?").

```bash
Rscript run_fgsea_factor_loadings.R \
  --factor_programs  spectra_results/factor_gene_programs.csv \
  --gmt               h.all.v2023.1.Hs.symbols.gmt \
  --out_prefix        fgsea_loadings/hallmark \
  [--factors          "mature_beta_cell,stressed_beta_cell"] \
  [--min_size 5] [--ignore_case]
```

Works unmodified with `factor_gene_programs.csv` from any of the three pipelines (NMF, Spectra, LIGER) since they share the same genes × factors schema. Outputs a per-factor × gene-set results table, a significance-filtered subset, and a PDF with an NES heatmap (factors × significant gene sets), per-factor top-set barplots, and the strongest individual enrichment curves.

---


---

## Downstream analyses

Each script is documented in its header comment (`Rscript <script> --help` for options).

- **Clustering / states**: `cluster_cells_by_factors.R --outdir <liger_out> --seurat obj.rds --study_col study --sample_col donor --phenotype_cols disease` writes clusters, program usage per cluster, study/sample reproducibility, `cluster_umaps.pdf` and abundance tests to `<outdir>/clustering/`. In Docker: `docker run ... --entrypoint Rscript <image> /app/cluster_cells_by_factors.R ...`.
- **Cross-cell-type program comparison**: `compare_programs_between_celltypes.R --programs_a <outA> --label_a AT2 --programs_b <outB> --label_b AT1 --out_dir <dir>` writes the correlation matrix, per-pair significance and a heatmap.
- **cRE motif enrichment**: build `Dockerfile.homer`, then `run_cre_homer_enrichment.R --outdir <liger_out> --cre_links links.tsv --genome hg38`.
- **MAGMA**: build `Dockerfile.magma`, then `run_magma_enrichment.R --outdir <liger_out> --gwas_manifest manifest.tsv --gene_loc NCBI37.3.gene.loc --bfile g1000_eur`.
