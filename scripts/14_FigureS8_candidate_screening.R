#!/usr/bin/env Rscript

# =============================================================================
# Figure2E candidate regulatory-region screening
#
# Goal
# ----
# Identify target-function gene regions containing multiple ATAC peaks with
# heterogeneous response patterns across genotype and stress conditions.
#
# Statistical / descriptive units
# -------------------------------
# 1) DESeq2 interaction test: peak-level (existing input)
# 2) Accessibility pattern screening: peak-level VST group means
# 3) Candidate ranking: gene/region-level aggregation
#
# Experimental groups (from inferred_ATAC_metadata.tsv)
# -----------------------------------------------------
# 8   = WT / normal
# 8N  = WT / stress
# 9   = KO / normal
# 9N  = KO / stress
#
# For each peak:
#   WT stress effect       = WT_stress - WT_normal
#   KO stress effect       = KO_stress - KO_normal
#   normal genotype effect = KO_normal - WT_normal
#   stress genotype effect = KO_stress - WT_stress
#
# Symmetric average main effects:
#   stress_effect_avg =
#       [ (WT_stress - WT_normal) + (KO_stress - KO_normal) ] / 2
#
#   genotype_effect_avg =
#       [ (KO_normal - WT_normal) + (KO_stress - WT_stress) ] / 2
#
# VST-scale interaction:
#   interaction_effect_vst =
#       (KO_stress - KO_normal) - (WT_stress - WT_normal)
#
# Candidate concept
# -----------------
# Highest priority:
#   a target-function gene with >=3 associated tested peaks AND
#   >=1 Stress-dominant peak AND >=1 Genotype-dominant peak.
#
# The script does NOT require every main-effect pattern to be statistically
# significant. This is a candidate/browser-screening analysis; effect magnitude,
# consistency across the two backgrounds/conditions, replicate dispersion, and
# the formal DESeq2 interaction result are retained separately.
#
# Outputs
# -------
# final/core:
#   01_final_candidate_regions_ranked.tsv
#   02_final_recommended_peaks.tsv
#
# full/details:
#   03_full_target_gene_region_summary.tsv
#   04_full_target_peak_response_details.tsv
#   05_candidate_peak_VST_matrix.tsv
#   06_QC_input_summary.tsv
#   07_selection_parameters.tsv
#
# =============================================================================

options(stringsAsFactors = FALSE)

# -----------------------------------------------------------------------------
# 1. User settings
# -----------------------------------------------------------------------------

PROJECT_DIR <- "D:/WJC/others/TW/ATAC"

COUNT_FILE <- file.path(
  PROJECT_DIR,
  "results/counts/consensus_peak_raw_count_matrix.tsv"
)

METADATA_FILE <- file.path(
  PROJECT_DIR,
  "results/counts/inferred_ATAC_metadata.tsv"
)

ALL_POINTS_FILE <- file.path(
  PROJECT_DIR,
  "results/figure2/Figure2E_gene_annotation",
  "Figure2E_all_points_peak_gene_function_statistics.tsv"
)

SIG_FUNCTION_FILE <- file.path(
  PROJECT_DIR,
  "results/figure2/Figure2E_gene_annotation",
  "fig2E_sig_function.txt"
)

INTERACTION_FILE <- file.path(
  PROJECT_DIR,
  "results/deseq2/genotype_stress_interaction.DESeq2.tsv"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "results/figure2/Figure2E_candidate_regions"
)

# ----------------------------- candidate rules -------------------------------

# A region should contain multiple tested peaks to be useful for a browser view.
MIN_PEAKS_PER_REGION <- 3L

# VST effect thresholds. VST values are approximately log-like at moderate/high
# counts, but these are screening thresholds rather than formal fold-change
# cutoffs. They are written to 07_selection_parameters.tsv for audit.
MAIN_EFFECT_MIN <- 0.50
SIMPLE_EFFECT_MIN <- 0.25

# A "dominant" main effect should be clearly larger than the competing main
# effect. Example: |stress| >= 1.5 * |genotype|.
DOMINANCE_RATIO <- 1.50

# A less strict pattern is used only for MEDIUM/EXPLORATORY ranking.
MODERATE_EFFECT_MIN <- 0.35
MODERATE_DOMINANCE_RATIO <- 1.20

# Existing formal interaction significance thresholds.
INTERACTION_FDR_CUTOFF <- 0.05
INTERACTION_ABS_LOG2FC_CUTOFF <- 0.50

# Number of peaks proposed for later browser inspection per candidate region.
RECOMMENDED_PEAKS_PER_REGION <- 4L

# Final core table keeps these tiers. Full details retain every target gene.
FINAL_TIERS <- c("HIGH", "MEDIUM", "EXPLORATORY")

# -----------------------------------------------------------------------------
# 2. Package checks
# -----------------------------------------------------------------------------

required_packages <- c(
  "DESeq2",
  "dplyr",
  "tidyr",
  "readr",
  "tibble",
  "stringr"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    paste0(
      "Missing R packages: ",
      paste(missing_packages, collapse = ", "),
      "\nInstall Bioconductor package DESeq2 with ",
      "BiocManager::install('DESeq2'); install remaining CRAN packages ",
      "with install.packages()."
    ),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
})

# -----------------------------------------------------------------------------
# 3. Helpers
# -----------------------------------------------------------------------------

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

clean_ensembl <- function(x) {
  x <- as.character(x)
  x[x == ""] <- NA_character_
  stringr::str_replace(x, "\\.[0-9]+$", "")
}

logicalize <- function(x) {
  if (is.logical(x)) {
    return(dplyr::coalesce(x, FALSE))
  }
  y <- toupper(trimws(as.character(x)))
  y %in% c("TRUE", "T", "1", "YES", "Y")
}

first_nonblank <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0L) NA_character_ else x[[1L]]
}

collapse_unique <- function(x, sep = ";") {
  x <- as.character(x)
  x <- sort(unique(x[!is.na(x) & x != ""]))
  if (length(x) == 0L) "" else paste(x, collapse = sep)
}

safe_min <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) NA_real_ else min(x)
}

safe_max <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) NA_real_ else max(x)
}

safe_neglog10 <- function(x, cap = 50) {
  ifelse(
    is.na(x),
    NA_real_,
    pmin(-log10(pmax(x, 1e-300)), cap)
  )
}

same_nonzero_sign <- function(a, b) {
  !is.na(a) &
    !is.na(b) &
    a != 0 &
    b != 0 &
    sign(a) == sign(b)
}

check_file <- function(path, label) {
  if (!file.exists(path)) {
    stop(label, " not found: ", path, call. = FALSE)
  }
}

# -----------------------------------------------------------------------------
# 4. Read and validate all inputs
# -----------------------------------------------------------------------------

check_file(COUNT_FILE, "COUNT_FILE")
check_file(METADATA_FILE, "METADATA_FILE")
check_file(ALL_POINTS_FILE, "ALL_POINTS_FILE")
check_file(SIG_FUNCTION_FILE, "SIG_FUNCTION_FILE")
check_file(INTERACTION_FILE, "INTERACTION_FILE")

message("Reading count matrix ...")
counts_df <- readr::read_tsv(
  COUNT_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

message("Reading metadata ...")
metadata <- readr::read_tsv(
  METADATA_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

message("Reading Figure2E all-points annotation ...")
all_points <- readr::read_tsv(
  ALL_POINTS_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

message("Reading targeted-function significant peak table ...")
sig_function <- readr::read_tsv(
  SIG_FUNCTION_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

message("Reading DESeq2 interaction result ...")
interaction <- readr::read_tsv(
  INTERACTION_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

# ----------------------------- required columns ------------------------------

required_metadata <- c(
  "sample", "group", "genotype", "stress", "replicate"
)

required_all <- c(
  "peak",
  "chr",
  "peak_start_bed",
  "peak_end",
  "genomic_annotation",
  "distance_to_TSS",
  "ensembl_gene_id",
  "gene_symbol",
  "gene_full_name",
  "baseMean",
  "log2FoldChange",
  "pvalue",
  "padj",
  "status",
  "significant"
)

required_interaction <- c(
  "peak",
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj"
)

target_columns <- c(
  "DNA_repair",
  "DNA_damage_response",
  "DNA_damage_induced_apoptosis",
  "Growth",
  "Cell_proliferation",
  "Cell_cycle",
  "Aging",
  "Cellular_senescence",
  "Telomere_maintenance",
  "Response_to_oxidative_stress",
  "Oxidative_stress_related_apoptosis",
  "Chromatin_organization",
  "Apoptosis",
  "Autophagy",
  "Mitochondrial_dynamics",
  "Cell_differentiation"
)

required_sig <- c(
  "peak",
  "ensembl_gene_id",
  "gene_symbol",
  "log2FoldChange",
  "padj",
  target_columns
)

assert_columns <- function(dat, required, label) {
  missing <- setdiff(required, colnames(dat))
  if (length(missing) > 0L) {
    stop(
      label,
      " lacks required columns: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

assert_columns(metadata, required_metadata, "METADATA_FILE")
assert_columns(all_points, required_all, "ALL_POINTS_FILE")
assert_columns(sig_function, required_sig, "SIG_FUNCTION_FILE")
assert_columns(interaction, required_interaction, "INTERACTION_FILE")

if (!"peak" %in% colnames(counts_df)) {
  stop(
    "COUNT_FILE must contain a first/identifier column named 'peak'.",
    call. = FALSE
  )
}

# ------------------------------ metadata QC ----------------------------------

metadata <- metadata %>%
  dplyr::mutate(
    sample = as.character(sample),
    group = as.character(group),
    genotype = factor(
      as.character(genotype),
      levels = c("WT", "KO")
    ),
    stress = factor(
      as.character(stress),
      levels = c("normal", "stress")
    ),
    replicate = as.integer(replicate)
  )

if (any(is.na(metadata$genotype))) {
  stop(
    "Metadata genotype must contain only WT/KO under the current script.",
    call. = FALSE
  )
}

if (any(is.na(metadata$stress))) {
  stop(
    "Metadata stress must contain only normal/stress under the current script.",
    call. = FALSE
  )
}

expected_groups <- c("8", "8N", "9", "9N")
missing_groups <- setdiff(expected_groups, unique(metadata$group))

if (length(missing_groups) > 0L) {
  stop(
    "Metadata is missing expected groups: ",
    paste(missing_groups, collapse = ", "),
    call. = FALSE
  )
}

if (anyDuplicated(metadata$sample)) {
  stop("Duplicate sample names detected in metadata.", call. = FALSE)
}

sample_cols <- metadata$sample

missing_sample_cols <- setdiff(sample_cols, colnames(counts_df))
extra_count_sample_cols <- setdiff(
  setdiff(colnames(counts_df), "peak"),
  sample_cols
)

if (length(missing_sample_cols) > 0L) {
  stop(
    "These metadata samples are missing from count matrix: ",
    paste(missing_sample_cols, collapse = ", "),
    call. = FALSE
  )
}

if (length(extra_count_sample_cols) > 0L) {
  warning(
    "Count matrix has extra sample-like columns not listed in metadata: ",
    paste(extra_count_sample_cols, collapse = ", "),
    ". They will be ignored.",
    call. = FALSE
  )
}

# ------------------------------- peak ID QC ----------------------------------

if (anyDuplicated(counts_df$peak)) {
  stop("Duplicate peak IDs detected in count matrix.", call. = FALSE)
}
if (anyDuplicated(all_points$peak)) {
  stop("Duplicate peak IDs detected in all-points annotation.", call. = FALSE)
}
if (anyDuplicated(interaction$peak)) {
  stop("Duplicate peak IDs detected in interaction result.", call. = FALSE)
}

# Normalize key identifiers.
all_points <- all_points %>%
  dplyr::mutate(
    ensembl_gene_id = clean_ensembl(ensembl_gene_id),
    gene_symbol = as.character(gene_symbol),
    peak_start_bed = suppressWarnings(as.numeric(peak_start_bed)),
    peak_end = suppressWarnings(as.numeric(peak_end)),
    distance_to_TSS = suppressWarnings(as.numeric(distance_to_TSS)),
    baseMean = suppressWarnings(as.numeric(baseMean)),
    log2FoldChange = suppressWarnings(as.numeric(log2FoldChange)),
    pvalue = suppressWarnings(as.numeric(pvalue)),
    padj = suppressWarnings(as.numeric(padj)),
    significant = logicalize(significant)
  )

interaction <- interaction %>%
  dplyr::transmute(
    peak = as.character(peak),
    interaction_baseMean = suppressWarnings(as.numeric(baseMean)),
    interaction_log2FoldChange = suppressWarnings(as.numeric(log2FoldChange)),
    interaction_lfcSE = suppressWarnings(as.numeric(lfcSE)),
    interaction_stat = suppressWarnings(as.numeric(stat)),
    interaction_pvalue = suppressWarnings(as.numeric(pvalue)),
    interaction_padj = suppressWarnings(as.numeric(padj))
  )

sig_function <- sig_function %>%
  dplyr::mutate(
    ensembl_gene_id = clean_ensembl(ensembl_gene_id),
    gene_symbol = as.character(gene_symbol),
    log2FoldChange = suppressWarnings(as.numeric(log2FoldChange)),
    padj = suppressWarnings(as.numeric(padj))
  )

for (nm in target_columns) {
  sig_function[[nm]] <- logicalize(sig_function[[nm]])
}

# -----------------------------------------------------------------------------
# 5. Define target-function genes from significant Figure2E peaks
# -----------------------------------------------------------------------------

sig_function <- sig_function %>%
  dplyr::mutate(
    has_any_target_function = rowSums(
      as.data.frame(
        dplyr::select(
          .,
          dplyr::all_of(target_columns)
        )
      ),
      na.rm = TRUE
    ) > 0
  )

# Gene-level target function membership:
# TRUE if any significant Figure2E peak assigned to that gene carries the
# targeted functional annotation.
target_gene_flags <- sig_function %>%
  dplyr::filter(
    has_any_target_function,
    !is.na(ensembl_gene_id),
    ensembl_gene_id != ""
  ) %>%
  dplyr::group_by(ensembl_gene_id) %>%
  dplyr::summarise(
    gene_symbol_target = first_nonblank(gene_symbol),
    dplyr::across(
      dplyr::all_of(target_columns),
      ~ any(.x, na.rm = TRUE)
    ),
    n_target_seed_peaks = dplyr::n_distinct(peak),
    target_seed_peaks = collapse_unique(peak),
    .groups = "drop"
  )

if (nrow(target_gene_flags) == 0L) {
  stop(
    "No target-function genes were identified from SIG_FUNCTION_FILE.",
    call. = FALSE
  )
}

target_gene_flags <- target_gene_flags %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    target_functions = {
      vals <- c_across(dplyr::all_of(target_columns))
      paste(target_columns[which(vals)], collapse = ";")
    },
    n_target_functions = sum(
      c_across(dplyr::all_of(target_columns)),
      na.rm = TRUE
    )
  ) %>%
  dplyr::ungroup()

target_gene_ids <- unique(target_gene_flags$ensembl_gene_id)

# Mark significant target seed peaks individually.
target_seed_peak_info <- sig_function %>%
  dplyr::filter(
    has_any_target_function,
    !is.na(ensembl_gene_id),
    ensembl_gene_id != ""
  ) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    seed_target_functions = {
      vals <- c_across(dplyr::all_of(target_columns))
      paste(target_columns[which(vals)], collapse = ";")
    }
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    peak,
    ensembl_gene_id,
    seed_target_functions
  ) %>%
  dplyr::distinct()

# -----------------------------------------------------------------------------
# 6. Restrict raw counts to the tested Figure2E peak universe and build VST
# -----------------------------------------------------------------------------

tested_peaks <- all_points$peak

count_peak_set <- unique(as.character(counts_df$peak))
all_peak_set <- unique(as.character(all_points$peak))
interaction_peak_set <- unique(as.character(interaction$peak))

missing_in_counts <- setdiff(all_peak_set, count_peak_set)
missing_in_interaction <- setdiff(all_peak_set, interaction_peak_set)
extra_interaction <- setdiff(interaction_peak_set, all_peak_set)

if (length(missing_in_counts) > 0L) {
  stop(
    length(missing_in_counts),
    " all-points peaks are absent from COUNT_FILE. ",
    "First examples: ",
    paste(utils::head(missing_in_counts, 10), collapse = ", "),
    call. = FALSE
  )
}

if (length(missing_in_interaction) > 0L) {
  stop(
    length(missing_in_interaction),
    " all-points peaks are absent from INTERACTION_FILE.",
    call. = FALSE
  )
}

if (length(extra_interaction) > 0L) {
  warning(
    length(extra_interaction),
    " interaction peaks are not present in ALL_POINTS_FILE; they will be ignored.",
    call. = FALSE
  )
}

counts_tested <- counts_df %>%
  dplyr::filter(peak %in% tested_peaks) %>%
  dplyr::select(
    peak,
    dplyr::all_of(sample_cols)
  )

# Preserve all_points order exactly.
counts_tested <- counts_tested[
  match(tested_peaks, counts_tested$peak),
  ,
  drop = FALSE
]

if (!identical(as.character(counts_tested$peak), as.character(tested_peaks))) {
  stop(
    "Failed to reorder count matrix to match all-points peak order.",
    call. = FALSE
  )
}

count_mat <- as.matrix(
  counts_tested[, sample_cols, drop = FALSE]
)

storage.mode(count_mat) <- "numeric"

if (any(is.na(count_mat))) {
  stop("NA values detected in tested count matrix.", call. = FALSE)
}

if (any(count_mat < 0)) {
  stop("Negative counts detected in raw count matrix.", call. = FALSE)
}

if (any(abs(count_mat - round(count_mat)) > 1e-8)) {
  stop(
    "COUNT_FILE contains non-integer values; raw integer counts are required.",
    call. = FALSE
  )
}

storage.mode(count_mat) <- "integer"
rownames(count_mat) <- counts_tested$peak

# Metadata order must match matrix columns.
metadata_deseq <- metadata %>%
  dplyr::filter(sample %in% sample_cols) %>%
  dplyr::arrange(match(sample, sample_cols))

if (!identical(metadata_deseq$sample, colnames(count_mat))) {
  stop("Metadata sample order does not match count matrix columns.", call. = FALSE)
}

col_data <- as.data.frame(metadata_deseq)
rownames(col_data) <- col_data$sample

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = col_data,
  design = ~ genotype * stress
)

dds <- DESeq2::estimateSizeFactors(dds)

message("Calculating variance-stabilized accessibility values ...")
vsd <- DESeq2::vst(
  dds,
  blind = FALSE
)

vst_mat <- SummarizedExperiment::assay(vsd)

# -----------------------------------------------------------------------------
# 7. Compute group means, SDs, and peak-level response patterns
# -----------------------------------------------------------------------------

samples_for <- function(genotype_value, stress_value) {
  metadata_deseq %>%
    dplyr::filter(
      genotype == genotype_value,
      stress == stress_value
    ) %>%
    dplyr::pull(sample)
}

WT_normal_samples <- samples_for("WT", "normal")
WT_stress_samples <- samples_for("WT", "stress")
KO_normal_samples <- samples_for("KO", "normal")
KO_stress_samples <- samples_for("KO", "stress")

group_sample_lists <- list(
  WT_normal = WT_normal_samples,
  WT_stress = WT_stress_samples,
  KO_normal = KO_normal_samples,
  KO_stress = KO_stress_samples
)

if (any(vapply(group_sample_lists, length, integer(1)) < 2L)) {
  warning(
    "At least one experimental group has fewer than 2 samples. ",
    "Replicate dispersion metrics will be less reliable.",
    call. = FALSE
  )
}

row_mean_for <- function(samples) {
  rowMeans(vst_mat[, samples, drop = FALSE], na.rm = TRUE)
}

row_sd_for <- function(samples) {
  if (length(samples) < 2L) {
    return(rep(NA_real_, nrow(vst_mat)))
  }
  apply(
    vst_mat[, samples, drop = FALSE],
    1,
    stats::sd,
    na.rm = TRUE
  )
}

peak_vst_summary <- tibble::tibble(
  peak = rownames(vst_mat),

  WT_normal_mean = row_mean_for(WT_normal_samples),
  WT_stress_mean = row_mean_for(WT_stress_samples),
  KO_normal_mean = row_mean_for(KO_normal_samples),
  KO_stress_mean = row_mean_for(KO_stress_samples),

  WT_normal_sd = row_sd_for(WT_normal_samples),
  WT_stress_sd = row_sd_for(WT_stress_samples),
  KO_normal_sd = row_sd_for(KO_normal_samples),
  KO_stress_sd = row_sd_for(KO_stress_samples)
) %>%
  dplyr::mutate(
    WT_stress_effect =
      WT_stress_mean - WT_normal_mean,

    KO_stress_effect =
      KO_stress_mean - KO_normal_mean,

    normal_genotype_effect =
      KO_normal_mean - WT_normal_mean,

    stress_genotype_effect =
      KO_stress_mean - WT_stress_mean,

    stress_effect_avg =
      (WT_stress_effect + KO_stress_effect) / 2,

    genotype_effect_avg =
      (normal_genotype_effect + stress_genotype_effect) / 2,

    interaction_effect_vst =
      KO_stress_effect - WT_stress_effect,

    stress_simple_same_direction =
      same_nonzero_sign(
        WT_stress_effect,
        KO_stress_effect
      ),

    genotype_simple_same_direction =
      same_nonzero_sign(
        normal_genotype_effect,
        stress_genotype_effect
      ),

    stress_min_simple_abs =
      pmin(
        abs(WT_stress_effect),
        abs(KO_stress_effect),
        na.rm = TRUE
      ),

    genotype_min_simple_abs =
      pmin(
        abs(normal_genotype_effect),
        abs(stress_genotype_effect),
        na.rm = TRUE
      ),

    mean_group_sd =
      rowMeans(
        cbind(
          WT_normal_sd,
          WT_stress_sd,
          KO_normal_sd,
          KO_stress_sd
        ),
        na.rm = TRUE
      ),

    stress_effect_snr =
      abs(stress_effect_avg) /
      (mean_group_sd + 0.10),

    genotype_effect_snr =
      abs(genotype_effect_avg) /
      (mean_group_sd + 0.10)
  )

# Join formal interaction statistics and all-points annotation.
peak_details_all <- all_points %>%
  dplyr::left_join(
    interaction,
    by = "peak"
  ) %>%
  dplyr::left_join(
    peak_vst_summary,
    by = "peak"
  ) %>%
  dplyr::left_join(
    target_seed_peak_info %>%
      dplyr::rename(
        seed_ensembl_gene_id = ensembl_gene_id
      ),
    by = "peak"
  ) %>%
  dplyr::mutate(
    is_target_seed_peak =
      !is.na(seed_target_functions) &
      seed_target_functions != "",

    interaction_significant =
      !is.na(interaction_padj) &
      interaction_padj < INTERACTION_FDR_CUTOFF &
      !is.na(interaction_log2FoldChange) &
      abs(interaction_log2FoldChange) >=
        INTERACTION_ABS_LOG2FC_CUTOFF,

    # Strict stress-dominant pattern:
    # stress effect is moderate/large, clearly exceeds genotype effect, and
    # stress changes in the same direction in WT and KO.
    stress_dominant =
      abs(stress_effect_avg) >= MAIN_EFFECT_MIN &
      abs(stress_effect_avg) >=
        DOMINANCE_RATIO * abs(genotype_effect_avg) &
      stress_simple_same_direction &
      stress_min_simple_abs >= SIMPLE_EFFECT_MIN,

    # Strict genotype-dominant pattern:
    # genotype effect is moderate/large, clearly exceeds stress effect, and
    # KO-vs-WT differences point in the same direction under normal and stress.
    genotype_dominant =
      abs(genotype_effect_avg) >= MAIN_EFFECT_MIN &
      abs(genotype_effect_avg) >=
        DOMINANCE_RATIO * abs(stress_effect_avg) &
      genotype_simple_same_direction &
      genotype_min_simple_abs >= SIMPLE_EFFECT_MIN,

    # Secondary, less strict pattern flags used only for candidate support.
    stress_like_moderate =
      abs(stress_effect_avg) >= MODERATE_EFFECT_MIN &
      abs(stress_effect_avg) >=
        MODERATE_DOMINANCE_RATIO * abs(genotype_effect_avg),

    genotype_like_moderate =
      abs(genotype_effect_avg) >= MODERATE_EFFECT_MIN &
      abs(genotype_effect_avg) >=
        MODERATE_DOMINANCE_RATIO * abs(stress_effect_avg),

    stress_crossover =
      !is.na(WT_stress_effect) &
      !is.na(KO_stress_effect) &
      WT_stress_effect * KO_stress_effect < 0,

    genotype_crossover =
      !is.na(normal_genotype_effect) &
      !is.na(stress_genotype_effect) &
      normal_genotype_effect * stress_genotype_effect < 0,

    interaction_dominant =
      interaction_significant &
      !stress_dominant &
      !genotype_dominant,

    meaningful_main_effect =
      pmax(
        abs(stress_effect_avg),
        abs(genotype_effect_avg),
        na.rm = TRUE
      ) >= MAIN_EFFECT_MIN,

    primary_pattern = dplyr::case_when(
      stress_dominant & !genotype_dominant ~ "Stress-dominant",
      genotype_dominant & !stress_dominant ~ "Genotype-dominant",
      stress_dominant & genotype_dominant ~ "Both-main-effects",
      interaction_dominant ~ "Interaction-dominant",
      stress_crossover | genotype_crossover ~ "Cross-over",
      stress_like_moderate & !genotype_like_moderate ~ "Stress-like-moderate",
      genotype_like_moderate & !stress_like_moderate ~ "Genotype-like-moderate",
      meaningful_main_effect ~ "Mixed-main-effect",
      interaction_significant ~ "Interaction-significant",
      TRUE ~ "Weak/other"
    ),

    stress_rank_score =
      abs(stress_effect_avg) +
      0.25 * stress_min_simple_abs +
      0.10 * pmin(stress_effect_snr, 5),

    genotype_rank_score =
      abs(genotype_effect_avg) +
      0.25 * genotype_min_simple_abs +
      0.10 * pmin(genotype_effect_snr, 5),

    interaction_rank_score =
      dplyr::coalesce(
        abs(interaction_log2FoldChange),
        0
      ) +
      0.10 *
      dplyr::coalesce(
        safe_neglog10(interaction_padj, cap = 20),
        0
      ),

    overall_peak_score =
      pmax(
        stress_rank_score,
        genotype_rank_score,
        interaction_rank_score,
        na.rm = TRUE
      )
  )

# Interaction-file cross-check against all-points statistics.
interaction_qc <- peak_details_all %>%
  dplyr::summarise(
    n_peaks = dplyr::n(),
    n_interaction_missing = sum(
      is.na(interaction_log2FoldChange)
    ),
    max_abs_lfc_difference = max(
      abs(
        log2FoldChange -
          interaction_log2FoldChange
      ),
      na.rm = TRUE
    ),
    max_abs_padj_difference = max(
      abs(
        padj -
          interaction_padj
      ),
      na.rm = TRUE
    )
  )

# -----------------------------------------------------------------------------
# 8. Keep all tested peaks assigned to target-function genes
# -----------------------------------------------------------------------------

target_peak_details <- peak_details_all %>%
  dplyr::filter(
    !is.na(ensembl_gene_id),
    ensembl_gene_id %in% target_gene_ids
  ) %>%
  dplyr::left_join(
    target_gene_flags,
    by = "ensembl_gene_id"
  ) %>%
  dplyr::mutate(
    gene_symbol_final = dplyr::coalesce(
      dplyr::na_if(gene_symbol, ""),
      dplyr::na_if(gene_symbol_target, "")
    )
  )

# -----------------------------------------------------------------------------
# 9. Aggregate peaks to target gene / candidate region
# -----------------------------------------------------------------------------

region_summary <- target_peak_details %>%
  dplyr::group_by(ensembl_gene_id) %>%
  dplyr::summarise(
    gene_symbol = first_nonblank(gene_symbol_final),
    gene_full_name = first_nonblank(gene_full_name),
    chr = first_nonblank(chr),

    region_peak_start = safe_min(peak_start_bed),
    region_peak_end = safe_max(peak_end),
    region_span_bp =
      region_peak_end - region_peak_start,

    target_functions = first_nonblank(target_functions),
    n_target_functions = safe_max(n_target_functions),
    n_target_seed_peaks = safe_max(n_target_seed_peaks),

    n_tested_peaks = dplyr::n_distinct(peak),

    n_interaction_significant_peaks =
      sum(interaction_significant, na.rm = TRUE),

    n_stress_dominant =
      sum(stress_dominant, na.rm = TRUE),

    n_genotype_dominant =
      sum(genotype_dominant, na.rm = TRUE),

    n_interaction_dominant =
      sum(interaction_dominant, na.rm = TRUE),

    n_stress_like_moderate =
      sum(stress_like_moderate, na.rm = TRUE),

    n_genotype_like_moderate =
      sum(genotype_like_moderate, na.rm = TRUE),

    n_crossover =
      sum(
        stress_crossover |
          genotype_crossover,
        na.rm = TRUE
      ),

    n_meaningful_main_effect_peaks =
      sum(meaningful_main_effect, na.rm = TRUE),

    pattern_diversity =
      dplyr::n_distinct(
        primary_pattern[
          primary_pattern != "Weak/other"
        ]
      ),

    max_abs_stress_effect =
      safe_max(abs(stress_effect_avg)),

    max_abs_genotype_effect =
      safe_max(abs(genotype_effect_avg)),

    max_abs_interaction_vst =
      safe_max(abs(interaction_effect_vst)),

    max_abs_interaction_log2FC =
      safe_max(abs(interaction_log2FoldChange)),

    best_interaction_padj =
      safe_min(interaction_padj),

    median_peak_group_sd =
      stats::median(
        mean_group_sd,
        na.rm = TRUE
      ),

    .groups = "drop"
  ) %>%
  dplyr::mutate(
    has_strict_stress_and_genotype =
      n_stress_dominant >= 1L &
      n_genotype_dominant >= 1L,

    has_moderate_stress_and_genotype =
      n_stress_like_moderate >= 1L &
      n_genotype_like_moderate >= 1L,

    has_interaction_support =
      n_interaction_significant_peaks >= 1L,

    candidate_tier = dplyr::case_when(
      n_tested_peaks >= MIN_PEAKS_PER_REGION &
        has_strict_stress_and_genotype &
        has_interaction_support ~ "HIGH",

      n_tested_peaks >= MIN_PEAKS_PER_REGION &
        (
          has_strict_stress_and_genotype |
            (
              has_moderate_stress_and_genotype &
              has_interaction_support
            ) |
            (
              (n_stress_dominant >= 1L |
                 n_genotype_dominant >= 1L) &
                n_interaction_dominant >= 1L
            )
        ) ~ "MEDIUM",

      n_tested_peaks >= MIN_PEAKS_PER_REGION &
        has_interaction_support &
        (
          n_meaningful_main_effect_peaks >= 1L |
            pattern_diversity >= 2L
        ) ~ "EXPLORATORY",

      TRUE ~ "NOT_RECOMMENDED"
    ),

    candidate_score =
      10 * as.numeric(
        has_strict_stress_and_genotype
      ) +
      3 * pmin(n_stress_dominant, 3L) +
      3 * pmin(n_genotype_dominant, 3L) +
      2 * pmin(
        n_interaction_significant_peaks,
        3L
      ) +
      1.5 * pmin(pattern_diversity, 4L) +
      pmin(
        pmax(
          max_abs_stress_effect,
          max_abs_genotype_effect,
          na.rm = TRUE
        ),
        2
      ) +
      0.25 *
      dplyr::coalesce(
        safe_neglog10(
          best_interaction_padj,
          cap = 20
        ),
        0
      ),

    recommendation_reason = dplyr::case_when(
      candidate_tier == "HIGH" ~
        paste0(
          "Target-function region with both strict Stress-dominant and ",
          "Genotype-dominant peaks plus significant interaction support."
        ),

      candidate_tier == "MEDIUM" ~
        paste0(
          "Multiple response patterns are present, but one component is ",
          "moderate or interaction-driven rather than meeting all strict ",
          "HIGH-tier criteria."
        ),

      candidate_tier == "EXPLORATORY" ~
        paste0(
          "Target-function multi-peak region with significant interaction ",
          "and additional accessibility heterogeneity; useful for exploratory ",
          "browser inspection."
        ),

      TRUE ~
        paste0(
          "Does not currently show enough within-region pattern diversity ",
          "for prioritized browser display."
        )
    ),

    tier_order = dplyr::case_when(
      candidate_tier == "HIGH" ~ 1L,
      candidate_tier == "MEDIUM" ~ 2L,
      candidate_tier == "EXPLORATORY" ~ 3L,
      TRUE ~ 4L
    )
  ) %>%
  dplyr::arrange(
    tier_order,
    dplyr::desc(candidate_score),
    best_interaction_padj
  ) %>%
  dplyr::mutate(
    overall_rank = dplyr::row_number(),
    rank_within_tier = ave(
      candidate_score,
      candidate_tier,
      FUN = function(x) rank(-x, ties.method = "first")
    )
  )

# -----------------------------------------------------------------------------
# 10. Select recommended peaks within each candidate region
# -----------------------------------------------------------------------------

candidate_gene_ids <- region_summary %>%
  dplyr::filter(
    candidate_tier %in% FINAL_TIERS
  ) %>%
  dplyr::pull(ensembl_gene_id)

candidate_peak_pool <- target_peak_details %>%
  dplyr::filter(
    ensembl_gene_id %in% candidate_gene_ids
  )

select_recommended_peaks_one_gene <- function(df) {

  picked <- character(0)
  roles <- character(0)

  add_pick <- function(peak_id, role) {
    if (
      length(peak_id) == 0L ||
      is.na(peak_id) ||
      peak_id == "" ||
      peak_id %in% picked
    ) {
      return(invisible(NULL))
    }
    picked <<- c(picked, peak_id)
    roles <<- c(roles, role)
  }

  # 1) Best strict stress-dominant peak
  stress_df <- df %>%
    dplyr::filter(stress_dominant) %>%
    dplyr::arrange(
      dplyr::desc(stress_rank_score),
      interaction_padj
    )

  if (nrow(stress_df) > 0L) {
    add_pick(
      stress_df$peak[[1L]],
      "Best_stress_dominant"
    )
  }

  # 2) Best strict genotype-dominant peak
  geno_df <- df %>%
    dplyr::filter(genotype_dominant) %>%
    dplyr::arrange(
      dplyr::desc(genotype_rank_score),
      interaction_padj
    )

  if (nrow(geno_df) > 0L) {
    add_pick(
      geno_df$peak[[1L]],
      "Best_genotype_dominant"
    )
  }

  # 3) Best formal interaction peak
  int_df <- df %>%
    dplyr::filter(interaction_significant) %>%
    dplyr::arrange(
      interaction_padj,
      dplyr::desc(
        abs(interaction_log2FoldChange)
      )
    )

  if (nrow(int_df) > 0L) {
    add_pick(
      int_df$peak[[1L]],
      "Best_interaction"
    )
  }

  # 4) If strict patterns are absent, try moderate stress/genotype examples.
  if (!any(picked %in% df$peak[df$stress_dominant])) {
    stress_mod_df <- df %>%
      dplyr::filter(stress_like_moderate) %>%
      dplyr::arrange(
        dplyr::desc(stress_rank_score)
      )

    if (nrow(stress_mod_df) > 0L) {
      add_pick(
        stress_mod_df$peak[[1L]],
        "Best_stress_like_moderate"
      )
    }
  }

  if (!any(picked %in% df$peak[df$genotype_dominant])) {
    geno_mod_df <- df %>%
      dplyr::filter(genotype_like_moderate) %>%
      dplyr::arrange(
        dplyr::desc(genotype_rank_score)
      )

    if (nrow(geno_mod_df) > 0L) {
      add_pick(
        geno_mod_df$peak[[1L]],
        "Best_genotype_like_moderate"
      )
    }
  }

  # Fill remaining slots with the most informative unused peaks.
  fill_df <- df %>%
    dplyr::filter(!peak %in% picked) %>%
    dplyr::arrange(
      dplyr::desc(overall_peak_score),
      interaction_padj
    )

  if (length(picked) < RECOMMENDED_PEAKS_PER_REGION) {
    n_needed <- RECOMMENDED_PEAKS_PER_REGION - length(picked)

    if (nrow(fill_df) > 0L) {
      to_add <- utils::head(fill_df$peak, n_needed)

      for (pk in to_add) {
        add_pick(
          pk,
          "Additional_informative_peak"
        )
      }
    }
  }

  if (length(picked) == 0L) {
    return(
      tibble::tibble(
        peak = character(),
        recommended_role = character()
      )
    )
  }

  tibble::tibble(
    peak = picked,
    recommended_role = roles
  )
}

recommended_peak_keys <- split(
  candidate_peak_pool,
  candidate_peak_pool$ensembl_gene_id
) %>%
  lapply(
    function(df) {
      out <- select_recommended_peaks_one_gene(df)
      if (nrow(out) == 0L) {
        return(out)
      }
      out$ensembl_gene_id <- df$ensembl_gene_id[[1L]]
      out
    }
  ) %>%
  dplyr::bind_rows()

recommended_peaks <- recommended_peak_keys %>%
  dplyr::left_join(
    candidate_peak_pool,
    by = c("ensembl_gene_id", "peak")
  ) %>%
  dplyr::left_join(
    region_summary %>%
      dplyr::select(
        ensembl_gene_id,
        candidate_tier,
        candidate_score,
        overall_rank,
        rank_within_tier,
        recommendation_reason
      ),
    by = "ensembl_gene_id"
  ) %>%
  dplyr::arrange(
    overall_rank,
    factor(
      recommended_role,
      levels = c(
        "Best_stress_dominant",
        "Best_genotype_dominant",
        "Best_interaction",
        "Best_stress_like_moderate",
        "Best_genotype_like_moderate",
        "Additional_informative_peak"
      )
    )
  )

# Add recommended peak strings to region-level summary.
recommended_peak_summary <- recommended_peaks %>%
  dplyr::group_by(ensembl_gene_id) %>%
  dplyr::summarise(
    recommended_peaks =
      paste(peak, collapse = ";"),
    recommended_peak_roles =
      paste(
        paste0(
          peak,
          "[",
          recommended_role,
          "]"
        ),
        collapse = ";"
      ),
    .groups = "drop"
  )

region_summary <- region_summary %>%
  dplyr::left_join(
    recommended_peak_summary,
    by = "ensembl_gene_id"
  )

# -----------------------------------------------------------------------------
# 11. Candidate VST sample matrix
# -----------------------------------------------------------------------------

candidate_peak_ids <- unique(recommended_peaks$peak)

candidate_vst_df <- as.data.frame(
  vst_mat[
    rownames(vst_mat) %in% candidate_peak_ids,
    sample_cols,
    drop = FALSE
  ]
) %>%
  tibble::rownames_to_column("peak")

candidate_vst_df <- recommended_peaks %>%
  dplyr::select(
    overall_rank,
    candidate_tier,
    gene_symbol = gene_symbol_final,
    ensembl_gene_id,
    peak,
    recommended_role
  ) %>%
  dplyr::distinct() %>%
  dplyr::left_join(
    candidate_vst_df,
    by = "peak"
  ) %>%
  dplyr::arrange(
    overall_rank,
    gene_symbol,
    peak
  )

# -----------------------------------------------------------------------------
# 12. Output final/core and full/details tables
# -----------------------------------------------------------------------------

# Core region ranking
final_regions <- region_summary %>%
  dplyr::filter(
    candidate_tier %in% FINAL_TIERS
  ) %>%
  dplyr::select(
    overall_rank,
    rank_within_tier,
    candidate_tier,
    candidate_score,

    gene_symbol,
    ensembl_gene_id,
    gene_full_name,
    chr,
    region_peak_start,
    region_peak_end,
    region_span_bp,

    target_functions,
    n_target_functions,

    n_tested_peaks,
    n_target_seed_peaks,
    n_interaction_significant_peaks,

    n_stress_dominant,
    n_genotype_dominant,
    n_interaction_dominant,
    n_stress_like_moderate,
    n_genotype_like_moderate,
    n_crossover,
    pattern_diversity,

    max_abs_stress_effect,
    max_abs_genotype_effect,
    max_abs_interaction_vst,
    max_abs_interaction_log2FC,
    best_interaction_padj,

    recommended_peaks,
    recommended_peak_roles,
    recommendation_reason
  )

# Core recommended peak table: keep dimensions useful for browser selection.
final_recommended_peaks <- recommended_peaks %>%
  dplyr::transmute(
    overall_rank,
    rank_within_tier,
    candidate_tier,
    candidate_score,

    gene_symbol = gene_symbol_final,
    ensembl_gene_id,
    target_functions,

    peak,
    chr,
    peak_start_bed,
    peak_end,
    genomic_annotation,
    distance_to_TSS,

    recommended_role,
    primary_pattern,

    is_target_seed_peak,
    seed_target_functions,

    interaction_significant,
    interaction_log2FoldChange,
    interaction_padj,

    WT_normal_mean,
    WT_stress_mean,
    KO_normal_mean,
    KO_stress_mean,

    WT_stress_effect,
    KO_stress_effect,
    normal_genotype_effect,
    stress_genotype_effect,

    stress_effect_avg,
    genotype_effect_avg,
    interaction_effect_vst,

    stress_dominant,
    genotype_dominant,
    interaction_dominant,

    stress_simple_same_direction,
    genotype_simple_same_direction,
    stress_min_simple_abs,
    genotype_min_simple_abs,

    mean_group_sd,
    stress_effect_snr,
    genotype_effect_snr,

    stress_rank_score,
    genotype_rank_score,
    interaction_rank_score,
    overall_peak_score
  )

# Full peak details for every tested peak assigned to a target-function gene.
full_peak_details <- target_peak_details %>%
  dplyr::left_join(
    region_summary %>%
      dplyr::select(
        ensembl_gene_id,
        candidate_tier,
        candidate_score,
        overall_rank,
        rank_within_tier
      ),
    by = "ensembl_gene_id"
  ) %>%
  dplyr::mutate(
    is_recommended_peak =
      peak %in% recommended_peaks$peak
  ) %>%
  dplyr::arrange(
    overall_rank,
    gene_symbol_final,
    peak_start_bed
  )

# ------------------------------ write outputs --------------------------------

readr::write_tsv(
  final_regions,
  file.path(
    OUT_DIR,
    "01_final_candidate_regions_ranked.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  final_recommended_peaks,
  file.path(
    OUT_DIR,
    "02_final_recommended_peaks.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  region_summary,
  file.path(
    OUT_DIR,
    "03_full_target_gene_region_summary.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  full_peak_details,
  file.path(
    OUT_DIR,
    "04_full_target_peak_response_details.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  candidate_vst_df,
  file.path(
    OUT_DIR,
    "05_candidate_peak_VST_matrix.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 13. QC and parameter audit
# -----------------------------------------------------------------------------

tier_counts <- region_summary %>%
  dplyr::count(
    candidate_tier,
    name = "n_target_genes"
  )

qc_summary <- tibble::tibble(
  Item = c(
    "Raw count peaks",
    "Figure2E all tested peaks",
    "Interaction-result peaks",
    "Target-function significant seed peaks",
    "Target-function genes",
    "Target-function genes with >=3 tested peaks",
    "Target-function tested peaks",
    "HIGH candidate regions",
    "MEDIUM candidate regions",
    "EXPLORATORY candidate regions",
    "Final candidate regions",
    "Recommended peaks",
    "All-points peaks missing from counts",
    "All-points peaks missing from interaction",
    "Max abs all-points vs interaction log2FC difference",
    "Max abs all-points vs interaction padj difference"
  ),
  N = c(
    nrow(counts_df),
    nrow(all_points),
    nrow(interaction),
    sig_function %>%
      dplyr::filter(has_any_target_function) %>%
      dplyr::distinct(peak) %>%
      nrow(),
    nrow(target_gene_flags),
    sum(
      region_summary$n_tested_peaks >=
        MIN_PEAKS_PER_REGION
    ),
    nrow(target_peak_details),
    sum(region_summary$candidate_tier == "HIGH"),
    sum(region_summary$candidate_tier == "MEDIUM"),
    sum(region_summary$candidate_tier == "EXPLORATORY"),
    nrow(final_regions),
    nrow(final_recommended_peaks),
    length(missing_in_counts),
    length(missing_in_interaction),
    interaction_qc$max_abs_lfc_difference[[1L]],
    interaction_qc$max_abs_padj_difference[[1L]]
  )
)

readr::write_tsv(
  qc_summary,
  file.path(
    OUT_DIR,
    "06_QC_input_summary.tsv"
  ),
  na = "NA"
)

parameter_table <- tibble::tibble(
  Parameter = c(
    "MIN_PEAKS_PER_REGION",
    "MAIN_EFFECT_MIN",
    "SIMPLE_EFFECT_MIN",
    "DOMINANCE_RATIO",
    "MODERATE_EFFECT_MIN",
    "MODERATE_DOMINANCE_RATIO",
    "INTERACTION_FDR_CUTOFF",
    "INTERACTION_ABS_LOG2FC_CUTOFF",
    "RECOMMENDED_PEAKS_PER_REGION"
  ),
  Value = c(
    MIN_PEAKS_PER_REGION,
    MAIN_EFFECT_MIN,
    SIMPLE_EFFECT_MIN,
    DOMINANCE_RATIO,
    MODERATE_EFFECT_MIN,
    MODERATE_DOMINANCE_RATIO,
    INTERACTION_FDR_CUTOFF,
    INTERACTION_ABS_LOG2FC_CUTOFF,
    RECOMMENDED_PEAKS_PER_REGION
  ),
  Interpretation = c(
    "Minimum tested peaks assigned to a target gene for candidate ranking.",
    "Minimum absolute average VST main effect for strict dominant pattern.",
    "Minimum absolute simple effect in both backgrounds/conditions.",
    "Strict dominant effect must exceed competing main effect by this ratio.",
    "Minimum absolute average VST main effect for secondary moderate pattern.",
    "Moderate effect must exceed competing main effect by this ratio.",
    "Formal Figure2E interaction FDR threshold.",
    "Formal Figure2E interaction absolute log2FC threshold.",
    "Maximum proposed browser peaks per candidate region."
  )
)

readr::write_tsv(
  parameter_table,
  file.path(
    OUT_DIR,
    "07_selection_parameters.tsv"
  ),
  na = "NA"
)

# Optional compact tier summary
readr::write_tsv(
  tier_counts,
  file.path(
    OUT_DIR,
    "08_candidate_tier_counts.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 14. Console summary
# -----------------------------------------------------------------------------

message("\nCandidate screening completed.")
message("Output directory: ", normalizePath(OUT_DIR, winslash = "/"))
message("\nCandidate tiers:")
print(tier_counts)

message("\nTop candidate regions:")
print(
  final_regions %>%
    dplyr::select(
      overall_rank,
      candidate_tier,
      candidate_score,
      gene_symbol,
      target_functions,
      n_tested_peaks,
      n_stress_dominant,
      n_genotype_dominant,
      n_interaction_significant_peaks,
      recommended_peaks
    ) %>%
    utils::head(20)
)

message(
  "\nInterpretation reminder: VST-based main effects are descriptive screening ",
  "features for candidate/browser selection. Formal inferential evidence in ",
  "this script is the existing DESeq2 genotype×stress interaction result."
)
