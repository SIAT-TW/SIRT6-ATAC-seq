#!/usr/bin/env Rscript

# =============================================================================
# Volcano plots with gene labels:
#   1) 8N vs 8  = stress effect in full-length SIRT6 rescue
#   2) 9N vs 9  = stress effect in SIRT6ΔIDR rescue
#
# Group definitions
# -----------------
# 8   = Sirt6-KO MEF + YFP-mSIRT6 (full-length), normal
# 8N  = Sirt6-KO MEF + YFP-mSIRT6 (full-length), stress
# 9   = Sirt6-KO MEF + YFP-mSIRT6ΔIDR, normal
# 9N  = Sirt6-KO MEF + YFP-mSIRT6ΔIDR, stress
#
# Positive log2FC means higher ATAC accessibility after stress.
# Statistical unit = ATAC peak.
# =============================================================================

options(stringsAsFactors = FALSE)

# -----------------------------------------------------------------------------
# 1. Paths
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

OUT_DIR <- file.path(
  PROJECT_DIR,
  "results/figure2/Figure2E_8N_vs_8_9N_vs_9_volcano"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 2. Parameters
# -----------------------------------------------------------------------------

MIN_COUNT <- 10L
MIN_SAMPLES_WITH_MIN_COUNT <- 3L

PADJ_CUTOFF <- 0.05
ABS_LOG2FC_CUTOFF <- 0.50

TOP_N_LABELS <- 10L
LABEL_ALL_SIGNIFICANT <- FALSE
LABEL_ONE_PEAK_PER_GENE <- TRUE

NEGLOG10_PADJ_CAP <- 300
PNG_DPI <- 600

# -----------------------------------------------------------------------------
# 3. Packages
# -----------------------------------------------------------------------------

required_packages <- c(
  "DESeq2",
  "dplyr",
  "readr",
  "tibble",
  "stringr",
  "ggplot2",
  "ggrepel"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall DESeq2 with BiocManager::install('DESeq2'); ",
    "install CRAN packages with install.packages().",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
})

# -----------------------------------------------------------------------------
# 4. Helpers
# -----------------------------------------------------------------------------

check_file <- function(path, label) {
  if (!file.exists(path)) {
    stop(label, " not found: ", path, call. = FALSE)
  }
}

clean_ensembl <- function(x) {
  x <- as.character(x)
  x[x == ""] <- NA_character_
  stringr::str_replace(x, "\\.[0-9]+$", "")
}

safe_neglog10 <- function(x, cap = NEGLOG10_PADJ_CAP) {
  ifelse(
    is.na(x),
    NA_real_,
    pmin(-log10(pmax(x, 1e-300)), cap)
  )
}

# -----------------------------------------------------------------------------
# 5. Read inputs
# -----------------------------------------------------------------------------

check_file(COUNT_FILE, "COUNT_FILE")
check_file(METADATA_FILE, "METADATA_FILE")
check_file(ALL_POINTS_FILE, "ALL_POINTS_FILE")

counts_df <- readr::read_tsv(
  COUNT_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

metadata <- readr::read_tsv(
  METADATA_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

all_points <- readr::read_tsv(
  ALL_POINTS_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

# -----------------------------------------------------------------------------
# 6. Validate and prepare metadata/counts
# -----------------------------------------------------------------------------

required_metadata <- c(
  "sample", "group", "genotype", "stress", "replicate"
)

required_annotation <- c(
  "peak", "chr", "peak_start_bed", "peak_end",
  "genomic_annotation", "distance_to_TSS",
  "ensembl_gene_id", "gene_symbol", "gene_full_name"
)

missing_meta <- setdiff(required_metadata, colnames(metadata))
missing_ann <- setdiff(required_annotation, colnames(all_points))

if (length(missing_meta) > 0L) {
  stop(
    "Metadata missing columns: ",
    paste(missing_meta, collapse = ", "),
    call. = FALSE
  )
}

if (length(missing_ann) > 0L) {
  stop(
    "Annotation missing columns: ",
    paste(missing_ann, collapse = ", "),
    call. = FALSE
  )
}

if (!"peak" %in% colnames(counts_df)) {
  stop("Count matrix must contain a 'peak' column.", call. = FALSE)
}

if (anyDuplicated(counts_df$peak)) {
  stop("Duplicate peak IDs in count matrix.", call. = FALSE)
}

if (anyDuplicated(all_points$peak)) {
  stop("Duplicate peak IDs in annotation table.", call. = FALSE)
}

metadata <- metadata %>%
  dplyr::mutate(
    sample = as.character(sample),
    group = factor(
      as.character(group),
      levels = c("8", "8N", "9", "9N")
    )
  )

if (any(is.na(metadata$group))) {
  stop("Metadata group values must be 8/8N/9/9N.", call. = FALSE)
}

sample_cols <- metadata$sample

missing_samples <- setdiff(sample_cols, colnames(counts_df))

if (length(missing_samples) > 0L) {
  stop(
    "Samples missing from count matrix: ",
    paste(missing_samples, collapse = ", "),
    call. = FALSE
  )
}

count_mat <- as.matrix(
  counts_df[, sample_cols, drop = FALSE]
)

rownames(count_mat) <- counts_df$peak
storage.mode(count_mat) <- "numeric"

if (any(is.na(count_mat))) {
  stop("NA values detected in raw count matrix.", call. = FALSE)
}

if (any(count_mat < 0)) {
  stop("Negative values detected in raw count matrix.", call. = FALSE)
}

if (any(abs(count_mat - round(count_mat)) > 1e-8)) {
  stop("Raw count matrix contains non-integer values.", call. = FALSE)
}

storage.mode(count_mat) <- "integer"

keep_peak <- rowSums(
  count_mat >= MIN_COUNT
) >= MIN_SAMPLES_WITH_MIN_COUNT

count_mat_filt <- count_mat[
  keep_peak,
  ,
  drop = FALSE
]

message("Raw peaks: ", nrow(count_mat))
message("Filtered peaks: ", nrow(count_mat_filt))

# -----------------------------------------------------------------------------
# 7. DESeq2 model
# -----------------------------------------------------------------------------

col_data <- as.data.frame(metadata)
rownames(col_data) <- col_data$sample

col_data <- col_data[
  colnames(count_mat_filt),
  ,
  drop = FALSE
]

if (!identical(rownames(col_data), colnames(count_mat_filt))) {
  stop("Metadata order does not match count matrix.", call. = FALSE)
}

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = count_mat_filt,
  colData = col_data,
  design = ~ group
)

dds <- DESeq2::DESeq(
  dds,
  quiet = FALSE
)

# -----------------------------------------------------------------------------
# 8. Annotation
# -----------------------------------------------------------------------------

all_points <- all_points %>%
  dplyr::mutate(
    peak = as.character(peak),
    ensembl_gene_id = clean_ensembl(ensembl_gene_id),
    gene_symbol = as.character(gene_symbol),
    peak_start_bed = suppressWarnings(as.numeric(peak_start_bed)),
    peak_end = suppressWarnings(as.numeric(peak_end)),
    distance_to_TSS = suppressWarnings(as.numeric(distance_to_TSS))
  )

annotation_subset <- all_points %>%
  dplyr::select(
    peak,
    chr,
    peak_start_bed,
    peak_end,
    genomic_annotation,
    distance_to_TSS,
    ensembl_gene_id,
    gene_symbol,
    gene_full_name
  )

# -----------------------------------------------------------------------------
# 9. Contrast + volcano function
# -----------------------------------------------------------------------------

run_contrast_volcano <- function(
    numerator_group,
    denominator_group,
    positive_label,
    negative_label,
    title_text,
    subtitle_text,
    file_prefix
) {

  message(
    "\nRunning ",
    numerator_group,
    " vs ",
    denominator_group
  )

  res <- DESeq2::results(
    dds,
    contrast = c(
      "group",
      numerator_group,
      denominator_group
    ),
    alpha = PADJ_CUTOFF
  )

  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("peak") %>%
    dplyr::mutate(
      significant =
        !is.na(padj) &
        padj < PADJ_CUTOFF &
        !is.na(log2FoldChange) &
        abs(log2FoldChange) > ABS_LOG2FC_CUTOFF,

      direction = dplyr::case_when(
        significant & log2FoldChange > 0 ~ positive_label,
        significant & log2FoldChange < 0 ~ negative_label,
        TRUE ~ "NS"
      ),

      neglog10_padj = safe_neglog10(padj)
    ) %>%
    dplyr::left_join(
      annotation_subset,
      by = "peak"
    )

  # Label selection:
  # significant peaks only -> padj -> |log2FC| -> one peak/gene -> Top N
  label_pool <- res_df %>%
    dplyr::filter(
      significant,
      !is.na(gene_symbol),
      gene_symbol != ""
    ) %>%
    dplyr::arrange(
      padj,
      dplyr::desc(abs(log2FoldChange))
    )

  if (LABEL_ONE_PEAK_PER_GENE) {
    label_pool <- label_pool %>%
      dplyr::distinct(
        gene_symbol,
        .keep_all = TRUE
      )
  }

  if (LABEL_ALL_SIGNIFICANT) {
    label_points <- label_pool
  } else {
    label_points <- label_pool %>%
      utils::head(
        n = TOP_N_LABELS
      )
  }

  # Write result tables
  readr::write_tsv(
    res_df,
    file.path(
      OUT_DIR,
      paste0(
        file_prefix,
        "_DESeq2_all.tsv"
      )
    ),
    na = "NA"
  )

  readr::write_tsv(
    res_df %>%
      dplyr::filter(significant),
    file.path(
      OUT_DIR,
      paste0(
        file_prefix,
        "_DESeq2_significant.tsv"
      )
    ),
    na = "NA"
  )

  readr::write_tsv(
    label_points,
    file.path(
      OUT_DIR,
      paste0(
        file_prefix,
        "_points_labelled_on_volcano.tsv"
      )
    ),
    na = "NA"
  )

  # Volcano plot
  direction_levels <- c(
    negative_label,
    "NS",
    positive_label
  )

  direction_colors <- c(
    "#2166AC",
    "#D0D0D0",
    "#B2182B"
  )

  names(direction_colors) <- direction_levels

  plot_df <- res_df %>%
    dplyr::mutate(
      direction = factor(
        direction,
        levels = direction_levels
      )
    )

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = log2FoldChange,
      y = neglog10_padj,
      color = direction
    )
  ) +
    ggplot2::geom_point(
      size = 1,
      alpha = 0.60,
      na.rm = TRUE
    ) +
    ggplot2::geom_vline(
      xintercept = c(
        -ABS_LOG2FC_CUTOFF,
        ABS_LOG2FC_CUTOFF
      ),
      linetype = "dashed",
      linewidth = 0.4,
      color = "grey45"
    ) +
    ggplot2::geom_hline(
      yintercept = -log10(PADJ_CUTOFF),
      linetype = "dashed",
      linewidth = 0.4,
      color = "grey45"
    ) +
    ggrepel::geom_text_repel(
      data = label_points,
      ggplot2::aes(
        label = gene_symbol
      ),
      size = 3.0,
      box.padding = 0.45,
      point.padding = 0.25,
      min.segment.length = 0,
      max.overlaps = Inf,
      seed = 123,
      show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(
      values = direction_colors,
      drop = FALSE
    ) +
    ggplot2::labs(
      title = title_text,
      subtitle = subtitle_text,
      x = paste0(
        "log2 fold change (",
        numerator_group,
        " vs ",
        denominator_group,
        ")"
      ),
      y = expression(
        -log[10](adjusted~P)
      ),
      color = "Peak direction",
      caption = paste0(
        "Significance: adjusted P < ",
        PADJ_CUTOFF,
        " and |log2FC| > ",
        ABS_LOG2FC_CUTOFF,
        ". Labels show nearest gene symbols."
      )
    ) +
    ggplot2::theme_classic(
      base_size = 11
    ) +
    ggplot2::theme(
      legend.position = "top"
    )

  ggplot2::ggsave(
    file.path(
      OUT_DIR,
      paste0(
        file_prefix,
        "_volcano.pdf"
      )
    ),
    p,
    width = 7.5,
    height = 6
  )

  ggplot2::ggsave(
    file.path(
      OUT_DIR,
      paste0(
        file_prefix,
        "_volcano.png"
      )
    ),
    p,
    width = 7.5,
    height = 6,
    units = "in",
    dpi = PNG_DPI,
    bg = "white"
  )

  tibble::tibble(
    Contrast = paste0(
      numerator_group,
      "_vs_",
      denominator_group
    ),
    Positive_direction = positive_label,
    Negative_direction = negative_label,
    Significant_positive = sum(
      res_df$direction == positive_label,
      na.rm = TRUE
    ),
    Significant_negative = sum(
      res_df$direction == negative_label,
      na.rm = TRUE
    ),
    Total_significant = sum(
      res_df$significant,
      na.rm = TRUE
    ),
    Labelled_genes = nrow(label_points)
  )
}

# -----------------------------------------------------------------------------
# 10. 8N vs 8
# -----------------------------------------------------------------------------

summary_8N_vs_8 <- run_contrast_volcano(
  numerator_group = "8N",
  denominator_group = "8",

  positive_label = "8N_higher_accessibility",
  negative_label = "8_higher_accessibility",

  title_text = "ATAC differential accessibility: 8N vs 8",

  subtitle_text = paste0(
    "Full-length SIRT6 rescue: stress vs normal; ",
    "positive log2FC indicates higher accessibility after stress"
  ),

  file_prefix = "8N_vs_8"
)

# -----------------------------------------------------------------------------
# 11. 9N vs 9
# -----------------------------------------------------------------------------

summary_9N_vs_9 <- run_contrast_volcano(
  numerator_group = "9N",
  denominator_group = "9",

  positive_label = "9N_higher_accessibility",
  negative_label = "9_higher_accessibility",

  title_text = "ATAC differential accessibility: 9N vs 9",

  subtitle_text = paste0(
    "SIRT6ΔIDR rescue: stress vs normal; ",
    "positive log2FC indicates higher accessibility after stress"
  ),

  file_prefix = "9N_vs_9"
)

# -----------------------------------------------------------------------------
# 12. Summary / parameters
# -----------------------------------------------------------------------------

contrast_summary <- dplyr::bind_rows(
  summary_8N_vs_8,
  summary_9N_vs_9
)

readr::write_tsv(
  contrast_summary,
  file.path(
    OUT_DIR,
    "00_contrast_summary.tsv"
  ),
  na = "NA"
)

parameter_table <- tibble::tibble(
  Parameter = c(
    "DESeq2_design",
    "Peak_filter",
    "PADJ_CUTOFF",
    "ABS_LOG2FC_CUTOFF",
    "NEGLOG10_PADJ_CAP",
    "TOP_N_LABELS",
    "LABEL_ALL_SIGNIFICANT",
    "LABEL_ONE_PEAK_PER_GENE"
  ),

  Value = c(
    "~ group",
    paste0(
      "count >= ",
      MIN_COUNT,
      " in >= ",
      MIN_SAMPLES_WITH_MIN_COUNT,
      " samples"
    ),
    as.character(PADJ_CUTOFF),
    as.character(ABS_LOG2FC_CUTOFF),
    as.character(NEGLOG10_PADJ_CAP),
    as.character(TOP_N_LABELS),
    as.character(LABEL_ALL_SIGNIFICANT),
    as.character(LABEL_ONE_PEAK_PER_GENE)
  )
)

readr::write_tsv(
  parameter_table,
  file.path(
    OUT_DIR,
    "00_plot_and_analysis_parameters.tsv"
  ),
  na = "NA"
)

capture.output(
  sessionInfo(),
  file = file.path(
    OUT_DIR,
    "sessionInfo.txt"
  )
)

message("\nCompleted.")
message(
  "Output directory: ",
  normalizePath(
    OUT_DIR,
    winslash = "/"
  )
)

print(contrast_summary)
