#!/usr/bin/env Rscript

# =============================================================================
# Figure2E candidate-region visualization v3.2
#
# Main changes from v1
# --------------------
# 1. REMOVE the per-peak raw VST accessibility profile panel.
# 2. ADD a compact ATAC signal track above the genomic/gene structure panel.
#    - Real RPGC-normalized BigWig coverage, averaged across three replicates
#      within each of the four experimental groups.
# 3. EXPAND the genomic structure panel:
#    - candidate peak positions remain colored by response pattern;
#    - gene structures are drawn from GENCODE vM39 GTF;
#    - target gene is highlighted and neighboring genes are grey.
# 4. KEEP the two useful heatmaps:
#    - replicate-level within-peak VST z-score heatmap;
#    - stress/genotype/interaction effect heatmap.
#
# Experimental groups
# -------------------
#   8   = WT / normal
#   8N  = WT / stress
#   9   = KO / normal
#   9N  = KO / stress
#
# Real continuous peak tracks
# ---------------------------
# Continuous browser-like ATAC signal is read directly from the 12 fixed
# RPGC-normalized sample BigWigs under results/bigwig:
#
#      8-1.RPGC.bw,  8-2.RPGC.bw,  8-3.RPGC.bw
#      8N-1.RPGC.bw, 8N-2.RPGC.bw, 8N-3.RPGC.bw
#      9-1.RPGC.bw,  9-2.RPGC.bw,  9-3.RPGC.bw
#      9N-1.RPGC.bw, 9N-2.RPGC.bw, 9N-3.RPGC.bw
#
# The three replicate tracks are averaged within each experimental group.
# All 12 BigWigs are required in this version; there is no VST signal fallback.
#
# =============================================================================

options(stringsAsFactors = FALSE)

# -----------------------------------------------------------------------------
# 1. User settings
# -----------------------------------------------------------------------------

PROJECT_DIR <- "D:/WJC/others/TW/ATAC"

INPUT_DIR <- file.path(
  PROJECT_DIR,
  "results/figure2/Figure2E_candidate_regions"
)

REGION_FILE <- file.path(
  INPUT_DIR,
  "01_final_candidate_regions_ranked.tsv"
)

PEAK_FILE <- file.path(
  INPUT_DIR,
  "02_final_recommended_peaks.tsv"
)

VST_FILE <- file.path(
  INPUT_DIR,
  "05_candidate_peak_VST_matrix.tsv"
)

QC_FILE <- file.path(
  INPUT_DIR,
  "06_QC_input_summary.tsv"
)

GTF_FILE <- file.path(
  PROJECT_DIR,
  "data/annotation/gencode.vM39.annotation.gtf"
)

OUT_DIR <- file.path(
  INPUT_DIR,
  "visualization_v3_2"
)

# -------------------------- candidate selection ------------------------------

# TRUE: all HIGH + top N MEDIUM candidates.
# FALSE: HIGH candidates only.
INCLUDE_TOP_MEDIUM <- TRUE
TOP_MEDIUM_N <- 6L

OVERVIEW_TIERS <- c(
  "HIGH",
  "MEDIUM",
  "EXPLORATORY"
)

TOP_N_OVERVIEW <- 20L

# ----------------------------- genomic window --------------------------------

# The browser window is centered on the selected candidate peaks.
# Neighboring genes overlapping this window are drawn from GENCODE.
WINDOW_PADDING_BP <- 5000L

# To avoid excessive clutter in gene-dense regions.
MAX_GENES_IN_TRACK <- 7L

# ----------------------------- signal tracks ---------------------------------

# Fixed RPGC-normalized BigWig layout
#
# Expected files:
#   results/bigwig/8-1.RPGC.bw
#   results/bigwig/8-2.RPGC.bw
#   results/bigwig/8-3.RPGC.bw
#   results/bigwig/8N-1.RPGC.bw
#   ...
#   results/bigwig/9N-3.RPGC.bw
#
# The three replicate BigWigs are averaged within each group:
#   8   = WT normal
#   8N  = WT stress
#   9   = KO normal
#   9N  = KO stress
#
# These RPGC tracks are used only for visualization. The formal statistical
# classification still comes from the existing DESeq2/VST candidate outputs.

BIGWIG_DIR <- file.path(
  PROJECT_DIR,
  "results/bigwig"
)

BIGWIG_SUFFIX <- ".RPGC.bw"

# This version requires all 12 RPGC BigWigs. If one is missing, stop rather
# than silently substituting a peak-level approximation.
REQUIRE_ALL_RPGC_BIGWIGS <- TRUE

# Number of bins across each browser window.
# 600 is usually smooth enough for a compact browser-style panel.
SIGNAL_N_BINS <- 600L

# IMPORTANT: use the same y-axis scale for all four group tracks within a locus.
# This makes visual height differences directly comparable.
SIGNAL_COMMON_Y_SCALE <- TRUE

# Green browser-like signal.
SIGNAL_TRACK_COLOR <- "#2CA02C"

# By default use the true maximum across all four group-average tracks.
# If an isolated extreme spike makes other peaks unreadable, change to
# SIGNAL_Y_MAX_MODE <- "quantile".
SIGNAL_Y_MAX_MODE <- "max"       # "max" or "quantile"
SIGNAL_Y_QUANTILE <- 0.995

# ------------------------------ output ---------------------------------------

PNG_DPI <- 600

# -----------------------------------------------------------------------------
# 2. Packages
# -----------------------------------------------------------------------------

required_packages <- c(
  "dplyr",
  "tidyr",
  "readr",
  "tibble",
  "stringr",
  "ggplot2",
  "patchwork",
  "scales",
  "rtracklayer",
  "GenomicRanges",
  "IRanges"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  stop(
    paste0(
      "Missing R/Bioconductor packages: ",
      paste(missing_packages, collapse = ", "),
      "\nCRAN packages can be installed with install.packages(). ",
      "Bioconductor packages rtracklayer, GenomicRanges and IRanges can be ",
      "installed with BiocManager::install()."
    ),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(rtracklayer)
  library(GenomicRanges)
  library(IRanges)
})

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# -----------------------------------------------------------------------------
# 3. Helpers
# -----------------------------------------------------------------------------

check_file <- function(path, label) {
  if (!file.exists(path)) {
    stop(
      label,
      " not found: ",
      path,
      call. = FALSE
    )
  }
}

clean_ensembl <- function(x) {
  x <- as.character(x)
  x[x == ""] <- NA_character_
  stringr::str_replace(
    x,
    "\\.[0-9]+$",
    ""
  )
}

first_nonblank <- function(x) {
  x <- as.character(x)
  x <- x[
    !is.na(x) &
      x != ""
  ]
  if (length(x) == 0L) {
    NA_character_
  } else {
    x[[1L]]
  }
}

safe_file_token <- function(x) {
  x <- as.character(x)
  x <- stringr::str_replace_all(
    x,
    "[^A-Za-z0-9._-]+",
    "_"
  )
  x
}

# -----------------------------------------------------------------------------
# 4. Read candidate outputs
# -----------------------------------------------------------------------------

check_file(REGION_FILE, "REGION_FILE")
check_file(PEAK_FILE, "PEAK_FILE")
check_file(VST_FILE, "VST_FILE")
check_file(QC_FILE, "QC_FILE")
check_file(GTF_FILE, "GTF_FILE")

regions <- readr::read_tsv(
  REGION_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

peaks <- readr::read_tsv(
  PEAK_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

vst <- readr::read_tsv(
  VST_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

qc <- readr::read_tsv(
  QC_FILE,
  show_col_types = FALSE,
  na = c("NA", "")
)

# -----------------------------------------------------------------------------
# 5. Validate columns
# -----------------------------------------------------------------------------

required_regions <- c(
  "overall_rank",
  "candidate_tier",
  "candidate_score",
  "gene_symbol",
  "ensembl_gene_id",
  "target_functions",
  "n_tested_peaks",
  "n_stress_dominant",
  "n_genotype_dominant",
  "n_interaction_significant_peaks",
  "recommended_peaks"
)

required_peaks <- c(
  "overall_rank",
  "candidate_tier",
  "gene_symbol",
  "ensembl_gene_id",
  "target_functions",
  "peak",
  "chr",
  "peak_start_bed",
  "peak_end",
  "genomic_annotation",
  "distance_to_TSS",
  "recommended_role",
  "primary_pattern",
  "interaction_log2FoldChange",
  "interaction_padj",
  "WT_normal_mean",
  "WT_stress_mean",
  "KO_normal_mean",
  "KO_stress_mean",
  "stress_effect_avg",
  "genotype_effect_avg"
)

sample_columns <- c(
  "8-1", "8-2", "8-3",
  "8N-1", "8N-2", "8N-3",
  "9-1", "9-2", "9-3",
  "9N-1", "9N-2", "9N-3"
)

required_vst <- c(
  "overall_rank",
  "candidate_tier",
  "gene_symbol",
  "ensembl_gene_id",
  "peak",
  "recommended_role",
  sample_columns
)

assert_columns <- function(
    dat,
    required,
    label
) {

  missing <- setdiff(
    required,
    colnames(dat)
  )

  if (length(missing) > 0L) {
    stop(
      label,
      " is missing columns: ",
      paste(
        missing,
        collapse = ", "
      ),
      call. = FALSE
    )
  }
}

assert_columns(
  regions,
  required_regions,
  "REGION_FILE"
)

assert_columns(
  peaks,
  required_peaks,
  "PEAK_FILE"
)

assert_columns(
  vst,
  required_vst,
  "VST_FILE"
)

regions <- regions %>%
  dplyr::mutate(
    ensembl_gene_id =
      clean_ensembl(
        ensembl_gene_id
      )
  )

peaks <- peaks %>%
  dplyr::mutate(
    ensembl_gene_id =
      clean_ensembl(
        ensembl_gene_id
      ),
    peak_start_bed =
      as.numeric(
        peak_start_bed
      ),
    peak_end =
      as.numeric(
        peak_end
      )
  )

vst <- vst %>%
  dplyr::mutate(
    ensembl_gene_id =
      clean_ensembl(
        ensembl_gene_id
      )
  )

# -----------------------------------------------------------------------------
# 6. Select candidates for visualization
# -----------------------------------------------------------------------------

high_candidates <- regions %>%
  dplyr::filter(
    candidate_tier == "HIGH"
  ) %>%
  dplyr::arrange(
    overall_rank
  )

medium_candidates <- regions %>%
  dplyr::filter(
    candidate_tier == "MEDIUM"
  ) %>%
  dplyr::arrange(
    overall_rank
  ) %>%
  utils::head(
    TOP_MEDIUM_N
  )

if (INCLUDE_TOP_MEDIUM) {

  display_candidates <-
    dplyr::bind_rows(
      high_candidates,
      medium_candidates
    )

} else {

  display_candidates <-
    high_candidates
}

display_candidates <-
  display_candidates %>%
  dplyr::distinct(
    ensembl_gene_id,
    .keep_all = TRUE
  ) %>%
  dplyr::arrange(
    overall_rank
  )

if (nrow(display_candidates) == 0L) {
  stop(
    "No candidates selected for visualization.",
    call. = FALSE
  )
}

display_gene_ids <-
  display_candidates$ensembl_gene_id

readr::write_tsv(
  display_candidates,
  file.path(
    OUT_DIR,
    "candidate_regions_selected_for_visualization.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 7. Experimental metadata and palettes
# -----------------------------------------------------------------------------

sample_meta <- tibble::tribble(
  ~sample, ~group_code, ~group_label, ~genotype, ~stress, ~group_order,
  "8-1",   "8",  "WT normal", "WT", "normal", 1,
  "8-2",   "8",  "WT normal", "WT", "normal", 1,
  "8-3",   "8",  "WT normal", "WT", "normal", 1,

  "8N-1",  "8N", "WT stress", "WT", "stress", 2,
  "8N-2",  "8N", "WT stress", "WT", "stress", 2,
  "8N-3",  "8N", "WT stress", "WT", "stress", 2,

  "9-1",   "9",  "KO normal", "KO", "normal", 3,
  "9-2",   "9",  "KO normal", "KO", "normal", 3,
  "9-3",   "9",  "KO normal", "KO", "normal", 3,

  "9N-1",  "9N", "KO stress", "KO", "stress", 4,
  "9N-2",  "9N", "KO stress", "KO", "stress", 4,
  "9N-3",  "9N", "KO stress", "KO", "stress", 4
)

group_codes <- c(
  "8",
  "8N",
  "9",
  "9N"
)

group_labels <- c(
  "8" = "WT normal",
  "8N" = "WT stress",
  "9" = "KO normal",
  "9N" = "KO stress"
)

pattern_levels <- c(
  "Stress-dominant",
  "Genotype-dominant",
  "Interaction-dominant",
  "Cross-over",
  "Stress-like-moderate",
  "Genotype-like-moderate",
  "Mixed-main-effect",
  "Interaction-significant",
  "Weak/other"
)

pattern_colors <- c(
  "Stress-dominant" = "#0072B2",
  "Genotype-dominant" = "#D55E00",
  "Interaction-dominant" = "#CC79A7",
  "Cross-over" = "#009E73",
  "Stress-like-moderate" = "#56B4E9",
  "Genotype-like-moderate" = "#E69F00",
  "Mixed-main-effect" = "#999999",
  "Interaction-significant" = "#7A5195",
  "Weak/other" = "#D9D9D9"
)

# -----------------------------------------------------------------------------
# 8. Load GENCODE GTF once
# -----------------------------------------------------------------------------

message(
  "Loading GENCODE GTF: ",
  GTF_FILE
)

gtf_gr <- rtracklayer::import(
  GTF_FILE
)

gtf <- as.data.frame(
  gtf_gr
)

if (!"type" %in% colnames(gtf)) {
  stop(
    "Imported GTF lacks a 'type' column.",
    call. = FALSE
  )
}

if (!"gene_id" %in% colnames(gtf)) {
  stop(
    "Imported GTF lacks gene_id.",
    call. = FALSE
  )
}

if (!"gene_name" %in% colnames(gtf)) {
  gtf$gene_name <- NA_character_
}

if (!"transcript_id" %in% colnames(gtf)) {
  gtf$transcript_id <- NA_character_
}

gtf <- gtf %>%
  dplyr::mutate(
    gene_id_clean =
      clean_ensembl(
        gene_id
      ),
    seqnames =
      as.character(
        seqnames
      ),
    strand =
      as.character(
        strand
      )
  )

# -----------------------------------------------------------------------------
# 9. Fixed RPGC BigWig paths and validation
# -----------------------------------------------------------------------------

if (
  !dir.exists(
    BIGWIG_DIR
  )
) {
  stop(
    "BIGWIG_DIR does not exist: ",
    BIGWIG_DIR,
    call. = FALSE
  )
}

sample_bigwig_files <- stats::setNames(
  file.path(
    BIGWIG_DIR,
    paste0(
      sample_columns,
      BIGWIG_SUFFIX
    )
  ),
  sample_columns
)

bigwig_exists <- file.exists(
  sample_bigwig_files
)

bw_qc <- tibble::tibble(
  sample = sample_columns,
  group_code = sample_meta$group_code[
    match(
      sample_columns,
      sample_meta$sample
    )
  ],
  bigwig_file = unname(
    sample_bigwig_files[
      sample_columns
    ]
  ),
  exists = unname(
    bigwig_exists[
      sample_columns
    ]
  )
)

readr::write_tsv(
  bw_qc,
  file.path(
    OUT_DIR,
    "BigWig_sample_detection_QC.tsv"
  ),
  na = "NA"
)

missing_bw <- bw_qc %>%
  dplyr::filter(
    !exists
  )

if (
  nrow(
    missing_bw
  ) > 0L
) {

  message(
    "\nMissing RPGC BigWig files:"
  )
  print(
    missing_bw
  )

  if (
    REQUIRE_ALL_RPGC_BIGWIGS
  ) {
    stop(
      "Missing ",
      nrow(
        missing_bw
      ),
      " required RPGC BigWig file(s). ",
      "Expected filename pattern: <sample>",
      BIGWIG_SUFFIX,
      " under ",
      BIGWIG_DIR,
      call. = FALSE
    )
  }
}

SIGNAL_SOURCE_MODE <- "SAMPLE_RPGC_BIGWIG_AVERAGED"

message(
  "Using RPGC BigWigs from: ",
  BIGWIG_DIR
)

message(
  "Resolved ",
  sum(
    bigwig_exists
  ),
  " / ",
  length(
    sample_bigwig_files
  ),
  " sample BigWigs."
)

readr::write_tsv(
  tibble::tibble(
    Item = c(
      "SIGNAL_SOURCE_MODE",
      "BIGWIG_DIR",
      "BIGWIG_SUFFIX",
      "Resolved sample BigWigs",
      "Expected sample BigWigs",
      "Replicates averaged per group",
      "Common y scale within locus",
      "Y-axis ceiling mode"
    ),
    Value = c(
      SIGNAL_SOURCE_MODE,
      BIGWIG_DIR,
      BIGWIG_SUFFIX,
      as.character(
        sum(
          bigwig_exists
        )
      ),
      as.character(
        length(
          sample_bigwig_files
        )
      ),
      "3",
      as.character(
        SIGNAL_COMMON_Y_SCALE
      ),
      SIGNAL_Y_MAX_MODE
    )
  ),
  file.path(
    OUT_DIR,
    "signal_source_summary.tsv"
  ),
  na = "NA"
)

# 10. Prepare VST tables
# -----------------------------------------------------------------------------

vst_long <- vst %>%
  dplyr::filter(
    ensembl_gene_id %in%
      display_gene_ids
  ) %>%
  tidyr::pivot_longer(
    cols =
      dplyr::all_of(
        sample_columns
      ),
    names_to = "sample",
    values_to = "VST"
  ) %>%
  dplyr::left_join(
    sample_meta,
    by = "sample"
  )

vst_z <- vst_long %>%
  dplyr::group_by(
    ensembl_gene_id,
    peak
  ) %>%
  dplyr::mutate(
    peak_mean =
      mean(
        VST,
        na.rm = TRUE
      ),
    peak_sd =
      stats::sd(
        VST,
        na.rm = TRUE
      ),
    VST_z =
      dplyr::if_else(
        !is.na(
          peak_sd
        ) &
          peak_sd > 0,
        (
          VST -
            peak_mean
        ) /
          peak_sd,
        0
      )
  ) %>%
  dplyr::ungroup()

# -----------------------------------------------------------------------------
# 11. BigWig binning helpers
# -----------------------------------------------------------------------------

import_bigwig_binned <- function(
    bw_file,
    chr,
    region_start,
    region_end,
    n_bins
) {

  if (
    is.na(bw_file) ||
    !file.exists(bw_file)
  ) {
    return(NULL)
  }

  region_start <-
    max(
      1L,
      as.integer(
        floor(
          region_start
        )
      )
    )

  region_end <-
    as.integer(
      ceiling(
        region_end
      )
    )

  if (region_end <= region_start) {
    return(NULL)
  }

  breaks <- seq(
    region_start,
    region_end + 1,
    length.out = n_bins + 1L
  )

  bin_start <- floor(
    breaks[-length(breaks)]
  )

  bin_end <- pmax(
    bin_start,
    floor(
      breaks[-1L] - 1
    )
  )

  bins_gr <- GenomicRanges::GRanges(
    seqnames = chr,
    ranges = IRanges::IRanges(
      start = bin_start,
      end = bin_end
    )
  )

  query_gr <- GenomicRanges::GRanges(
    seqnames = chr,
    ranges = IRanges::IRanges(
      start = region_start,
      end = region_end
    )
  )

  bw_gr <- tryCatch(
    rtracklayer::import(
      bw_file,
      which = query_gr
    ),
    error = function(e) {
      warning(
        "Could not import BigWig region from ",
        bw_file,
        ": ",
        conditionMessage(e),
        call. = FALSE
      )
      NULL
    }
  )

  if (
    is.null(bw_gr) ||
    length(bw_gr) == 0L
  ) {

    return(
      tibble::tibble(
        bin_start = bin_start,
        bin_end = bin_end,
        position =
          (
            bin_start +
              bin_end
          ) /
            2,
        signal = 0
      )
    )
  }

  if (
    !"score" %in%
      colnames(
        S4Vectors::mcols(
          bw_gr
        )
      )
  ) {
    stop(
      "BigWig import did not provide a score column: ",
      bw_file,
      call. = FALSE
    )
  }

  hits <- GenomicRanges::findOverlaps(
    bins_gr,
    bw_gr,
    ignore.strand = TRUE
  )

  signal <- rep(
    0,
    length(
      bins_gr
    )
  )

  if (length(hits) > 0L) {

    qh <-
      S4Vectors::queryHits(
        hits
      )

    sh <-
      S4Vectors::subjectHits(
        hits
      )

    overlap_gr <-
      GenomicRanges::pintersect(
        bins_gr[qh],
        bw_gr[sh]
      )

    overlap_width <-
      GenomicRanges::width(
        overlap_gr
      )

    score <-
      as.numeric(
        S4Vectors::mcols(
          bw_gr
        )$score[sh]
      )

    weighted <-
      tibble::tibble(
        bin = qh,
        numerator =
          overlap_width *
          score
      ) %>%
      dplyr::group_by(
        bin
      ) %>%
      dplyr::summarise(
        numerator =
          sum(
            numerator,
            na.rm = TRUE
          ),
        .groups = "drop"
      )

    signal[
      weighted$bin
    ] <-
      weighted$numerator /
      GenomicRanges::width(
        bins_gr[
          weighted$bin
        ]
      )
  }

  tibble::tibble(
    bin_start = bin_start,
    bin_end = bin_end,
    position =
      (
        bin_start +
          bin_end
      ) /
        2,
    signal = signal
  )
}

get_bigwig_signal <- function(
    chr,
    region_start,
    region_end
) {

  sample_signal <- lapply(
    sample_columns,
    function(s) {

      bw_file <-
        sample_bigwig_files[[s]]

      if (
        is.na(
          bw_file
        ) ||
        !file.exists(
          bw_file
        )
      ) {
        return(NULL)
      }

      x <-
        import_bigwig_binned(
          bw_file = bw_file,
          chr = chr,
          region_start = region_start,
          region_end = region_end,
          n_bins = SIGNAL_N_BINS
        )

      if (
        is.null(
          x
        )
      ) {
        return(NULL)
      }

      x$sample <- s
      x
    }
  ) %>%
    dplyr::bind_rows()

  if (
    nrow(
      sample_signal
    ) == 0L
  ) {
    return(NULL)
  }

  sample_signal %>%
    dplyr::left_join(
      sample_meta %>%
        dplyr::select(
          sample,
          group_code
        ),
      by = "sample"
    ) %>%
    dplyr::group_by(
      group_code,
      bin_start,
      bin_end,
      position
    ) %>%
    dplyr::summarise(
      signal =
        mean(
          signal,
          na.rm = TRUE
        ),
      n_replicates =
        dplyr::n_distinct(
          sample
        ),
      .groups = "drop"
    )
}

# -----------------------------------------------------------------------------
# 12. Gene model helpers
# -----------------------------------------------------------------------------

select_gene_models <- function(
    chr,
    region_start,
    region_end,
    target_gene_id,
    max_genes = MAX_GENES_IN_TRACK
) {

  exon_df <- gtf %>%
    dplyr::filter(
      type == "exon",
      seqnames == chr,
      end >= region_start,
      start <= region_end,
      !is.na(
        gene_id_clean
      ),
      !is.na(
        transcript_id
      )
    )

  if (
    nrow(
      exon_df
    ) == 0L
  ) {
    return(
      list(
        exons =
          tibble::tibble(),
        transcripts =
          tibble::tibble()
      )
    )
  }

  # Choose one representative transcript per gene: transcript with the largest
  # summed exon width inside the imported GTF.
  tx_rank <- exon_df %>%
    dplyr::mutate(
      exon_width =
        end -
        start +
        1
    ) %>%
    dplyr::group_by(
      gene_id_clean,
      gene_name,
      transcript_id,
      strand
    ) %>%
    dplyr::summarise(
      exon_sum =
        sum(
          exon_width,
          na.rm = TRUE
        ),
      tx_start =
        min(
          start,
          na.rm = TRUE
        ),
      tx_end =
        max(
          end,
          na.rm = TRUE
        ),
      .groups = "drop"
    ) %>%
    dplyr::group_by(
      gene_id_clean
    ) %>%
    dplyr::slice_max(
      order_by = exon_sum,
      n = 1,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup()

  # Prioritize target gene, then genes closest to region center.
  region_mid <-
    (
      region_start +
        region_end
    ) /
      2

  tx_rank <- tx_rank %>%
    dplyr::mutate(
      is_target =
        gene_id_clean ==
        target_gene_id,
      tx_mid =
        (
          tx_start +
            tx_end
        ) /
          2,
      distance_to_center =
        abs(
          tx_mid -
            region_mid
        )
    ) %>%
    dplyr::arrange(
      dplyr::desc(
        is_target
      ),
      distance_to_center
    ) %>%
    utils::head(
      max_genes
    ) %>%
    dplyr::mutate(
      gene_row =
        dplyr::row_number()
    )

  selected_tx <-
    tx_rank$transcript_id

  exon_selected <- exon_df %>%
    dplyr::filter(
      transcript_id %in%
        selected_tx
    ) %>%
    dplyr::inner_join(
      tx_rank %>%
        dplyr::select(
          gene_id_clean,
          transcript_id,
          gene_row,
          is_target
        ),
      by = c(
        "gene_id_clean",
        "transcript_id"
      )
    )

  tx_selected <- tx_rank %>%
    dplyr::mutate(
      display_gene =
        dplyr::if_else(
          !is.na(
            gene_name
          ) &
            gene_name != "",
          gene_name,
          gene_id_clean
        )
    )

  list(
    exons =
      exon_selected,
    transcripts =
      tx_selected
  )
}

# -----------------------------------------------------------------------------
# 14. Candidate rank overview
# -----------------------------------------------------------------------------

overview_df <- regions %>%
  dplyr::filter(
    candidate_tier %in%
      OVERVIEW_TIERS
  ) %>%
  dplyr::arrange(
    overall_rank
  ) %>%
  utils::head(
    TOP_N_OVERVIEW
  ) %>%
  dplyr::mutate(
    label =
      paste0(
        overall_rank,
        ". ",
        gene_symbol
      ),
    label =
      factor(
        label,
        levels =
          rev(
            label
          )
      )
  )

p_overview <-
  ggplot2::ggplot(
    overview_df,
    ggplot2::aes(
      x = candidate_score,
      y = label,
      fill = candidate_tier
    )
  ) +
  ggplot2::geom_col(
    width = 0.72
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "HIGH" = "#B2182B",
      "MEDIUM" = "#EF8A62",
      "EXPLORATORY" = "#BDBDBD"
    ),
    drop = FALSE
  ) +
  ggplot2::labs(
    title =
      "Ranked Figure2E candidate regions",
    subtitle =
      paste0(
        "Top ",
        nrow(
          overview_df
        ),
        " candidates; HIGH = strict stress + genotype pattern heterogeneity"
      ),
    x =
      "Candidate score",
    y = NULL,
    fill = "Tier"
  ) +
  ggplot2::theme_classic(
    base_size = 11
  ) +
  ggplot2::theme(
    legend.position =
      "top"
  )

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "candidate_region_ranking_overview.pdf"
  ),
  p_overview,
  width = 8,
  height = 7
)

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "candidate_region_ranking_overview.png"
  ),
  p_overview,
  width = 8,
  height = 7,
  units = "in",
  dpi = PNG_DPI,
  bg = "white"
)

# -----------------------------------------------------------------------------
# 15. Browser-style candidate figure
# -----------------------------------------------------------------------------

make_candidate_browser <- function(
    gene_id,
    save_individual = TRUE
) {

  region_row <-
    display_candidates %>%
    dplyr::filter(
      ensembl_gene_id ==
        gene_id
    ) %>%
    dplyr::slice(1)

  peak_df <-
    peaks %>%
    dplyr::filter(
      ensembl_gene_id ==
        gene_id
    ) %>%
    dplyr::arrange(
      peak_start_bed
    )

  vst_z_gene <-
    vst_z %>%
    dplyr::filter(
      ensembl_gene_id ==
        gene_id
    )

  if (
    nrow(
      region_row
    ) == 0L ||
    nrow(
      peak_df
    ) == 0L ||
    nrow(
      vst_z_gene
    ) == 0L
  ) {

    warning(
      "Skipping ",
      gene_id,
      ": incomplete plotting data.",
      call. = FALSE
    )

    return(NULL)
  }

  gene_symbol <-
    region_row$gene_symbol[[1L]]

  rank <-
    region_row$overall_rank[[1L]]

  tier <-
    region_row$candidate_tier[[1L]]

  peak_df <- peak_df %>%
    dplyr::mutate(
      peak_mid =
        (
          peak_start_bed +
            peak_end
        ) /
          2,
      short_peak =
        paste0(
          "P",
          seq_len(
            dplyr::n()
          )
        ),
      primary_pattern =
        factor(
          primary_pattern,
          levels =
            pattern_levels
        )
    )

  peak_key <- peak_df %>%
    dplyr::select(
      peak,
      short_peak,
      peak_mid,
      peak_start_bed,
      peak_end,
      primary_pattern,
      recommended_role,
      interaction_padj
    )

  vst_z_gene <- vst_z_gene %>%
    dplyr::left_join(
      peak_key,
      by = "peak"
    ) %>%
    dplyr::mutate(
      short_peak =
        factor(
          short_peak,
          levels =
            rev(
              peak_df$short_peak
            )
        ),
      sample =
        factor(
          sample,
          levels =
            sample_columns
        )
    )

  # ------------------------------ plot window --------------------------------

  plot_start <-
    max(
      1,
      floor(
        min(
          peak_df$peak_start_bed,
          na.rm = TRUE
        ) -
          WINDOW_PADDING_BP
      )
    )

  plot_end <-
    ceiling(
      max(
        peak_df$peak_end,
        na.rm = TRUE
      ) +
        WINDOW_PADDING_BP
    )

  chr <-
    peak_df$chr[[1L]]

  # ------------------------- panel A: ATAC signal -----------------------------

  signal_df <-
    get_bigwig_signal(
      chr = chr,
      region_start = plot_start,
      region_end = plot_end
    )

  if (
    is.null(
      signal_df
    ) ||
    nrow(
      signal_df
    ) == 0L
  ) {
    stop(
      "No RPGC BigWig signal could be imported for ",
      gene_symbol,
      " (",
      chr,
      ":",
      plot_start,
      "-",
      plot_end,
      "). Check chromosome naming and BigWig integrity.",
      call. = FALSE
    )
  }

  # Confirm that all four conditions contributed to this locus.
  observed_groups <-
    sort(
      unique(
        as.character(
          signal_df$group_code
        )
      )
    )

  missing_groups <-
    setdiff(
      group_codes,
      observed_groups
    )

  if (
    length(
      missing_groups
    ) > 0L
  ) {
    stop(
      "Signal data are missing group(s) for ",
      gene_symbol,
      ": ",
      paste(
        missing_groups,
        collapse = ", "
      ),
      call. = FALSE
    )
  }

  signal_df <- signal_df %>%
    dplyr::mutate(
      group_code =
        factor(
          group_code,
          levels =
            group_codes
        )
    )

  # Common display ceiling across all four groups within the locus.
  if (
    SIGNAL_Y_MAX_MODE ==
      "quantile"
  ) {

    signal_max <-
      as.numeric(
        stats::quantile(
          signal_df$signal,
          probs =
            SIGNAL_Y_QUANTILE,
          na.rm = TRUE,
          names = FALSE
        )
      )

  } else {

    signal_max <-
      max(
        signal_df$signal,
        na.rm = TRUE
      )
  }

  if (
    !is.finite(
      signal_max
    ) ||
    signal_max <= 0
  ) {
    signal_max <- 1
  }

  signal_df <- signal_df %>%
    dplyr::mutate(
      signal_plot =
        pmin(
          signal,
          signal_max
        )
    )

  p_signal <-
    ggplot2::ggplot(
      signal_df,
      ggplot2::aes(
        x = position,
        y = signal_plot
      )
    ) +
    ggplot2::geom_area(
      fill =
        SIGNAL_TRACK_COLOR,
      color =
        SIGNAL_TRACK_COLOR,
      linewidth = 0.12
    ) +
    ggplot2::facet_grid(
      rows =
        ggplot2::vars(
          group_code
        ),
      scales = "fixed",
      switch = "y"
    ) +
    ggplot2::scale_y_continuous(
      limits = c(
        0,
        signal_max
      ),
      breaks = c(
        0,
        signal_max
      ),
      labels =
        scales::label_number(
          accuracy = 0.1
        ),
      expand = c(
        0,
        0
      )
    ) +
    ggplot2::coord_cartesian(
      xlim = c(
        plot_start,
        plot_end
      ),
      expand = FALSE,
      clip = "on"
    ) +
    ggplot2::labs(
      x = NULL,
      y = "ATAC\nRPGC"
    ) +
    ggplot2::theme_classic(
      base_size = 8.2
    ) +
    ggplot2::theme(
      axis.text.x =
        ggplot2::element_blank(),
      axis.ticks.x =
        ggplot2::element_blank(),
      axis.line.x =
        ggplot2::element_blank(),
      axis.title.y =
        ggplot2::element_text(
          size = 7.5
        ),
      axis.text.y =
        ggplot2::element_text(
          size = 6.0
        ),
      strip.background =
        ggplot2::element_blank(),
      strip.text.y.left =
        ggplot2::element_text(
          angle = 0,
          face = "bold",
          size = 8
        ),
      panel.spacing.y =
        grid::unit(
          0.02,
          "lines"
        ),
      plot.margin =
        ggplot2::margin(
          0, 4, 0, 4
        )
    )

  signal_caption <-
    paste0(
      "ATAC signal: mean of three RPGC-normalized BigWigs per group; ",
      "all four tracks use a common y-axis within this locus"
    )

  if (
    SIGNAL_Y_MAX_MODE ==
      "quantile"
  ) {
    signal_caption <-
      paste0(
        signal_caption,
        "; display capped at the ",
        SIGNAL_Y_QUANTILE * 100,
        "th percentile."
      )
  } else {
    signal_caption <-
      paste0(
        signal_caption,
        "."
      )
  }

  # ---------------- panel B: gene structure + candidate peaks ----------------

  gene_models <-
    select_gene_models(
      chr = chr,
      region_start =
        plot_start,
      region_end =
        plot_end,
      target_gene_id =
        gene_id
    )

  tx_df <-
    gene_models$transcripts

  exon_df <-
    gene_models$exons

  if (
    nrow(
      tx_df
    ) > 0L
  ) {

    # Put candidate peaks on top; gene models below.
    tx_df <- tx_df %>%
      dplyr::mutate(
        y =
          -gene_row,
        gene_color =
          dplyr::if_else(
            is_target,
            "Target gene",
            "Neighbor gene"
          ),
        line_x =
          dplyr::if_else(
            strand == "-",
            tx_end,
            tx_start
          ),
        line_xend =
          dplyr::if_else(
            strand == "-",
            tx_start,
            tx_end
          )
      )

    exon_df <- exon_df %>%
      dplyr::left_join(
        tx_df %>%
          dplyr::select(
            gene_id_clean,
            transcript_id,
            y,
            gene_color
          ),
        by = c(
          "gene_id_clean",
          "transcript_id"
        )
      )

    p_gene <-
      ggplot2::ggplot() +

      # transcript backbone / direction
      ggplot2::geom_segment(
        data = tx_df,
        ggplot2::aes(
          x = line_x,
          xend = line_xend,
          y = y,
          yend = y,
          color = gene_color
        ),
        linewidth = 0.45,
        arrow =
          grid::arrow(
            length =
              grid::unit(
                0.07,
                "inches"
              ),
            type = "closed"
          )
      ) +

      # exons
      ggplot2::geom_rect(
        data = exon_df,
        ggplot2::aes(
          xmin =
            pmax(
              start,
              plot_start
            ),
          xmax =
            pmin(
              end,
              plot_end
            ),
          ymin =
            y - 0.18,
          ymax =
            y + 0.18,
          fill =
            gene_color
        ),
        color = "grey20",
        linewidth = 0.25
      ) +

      # gene labels
      ggplot2::geom_text(
        data = tx_df,
        ggplot2::aes(
          x =
            pmin(
              pmax(
                tx_start,
                plot_start
              ),
              plot_end
            ),
          y =
            y + 0.35,
          label =
            display_gene
        ),
        hjust = 0,
        size = 3.0
      ) +

      # candidate peak rectangles
      ggplot2::geom_rect(
        data = peak_df,
        ggplot2::aes(
          xmin =
            peak_start_bed,
          xmax =
            peak_end,
          ymin = 0.30,
          ymax = 0.72,
          fill =
            primary_pattern
        ),
        color = "grey15",
        linewidth = 0.35
      ) +

      # peak IDs
      ggplot2::geom_text(
        data = peak_df,
        ggplot2::aes(
          x = peak_mid,
          y = 0.96,
          label =
            short_peak
        ),
        size = 3.0,
        vjust = 0
      ) +

      ggplot2::scale_fill_manual(
        name =
          "Peak pattern",
        values =
          c(
            pattern_colors,
            "Target gene" =
              "#377EB8",
            "Neighbor gene" =
              "#A6A6A6"
          ),
        breaks =
          pattern_levels,
        drop = FALSE
      ) +

      ggplot2::scale_color_manual(
        values =
          c(
            "Target gene" =
              "#377EB8",
            "Neighbor gene" =
              "#737373"
          ),
        guide = "none"
      ) +

      ggplot2::scale_x_continuous(
        limits = c(
          plot_start,
          plot_end
        ),
        labels =
          scales::label_number(
            scale = 1e-6,
            accuracy = 0.001
          ),
        expand = c(
          0,
          0
        )
      ) +

      ggplot2::coord_cartesian(
        ylim = c(
          -nrow(
            tx_df
          ) - 0.6,
          1.35
        ),
        clip = "off"
      ) +

      ggplot2::labs(
        x =
          paste0(
            chr,
            " position (Mb)"
          ),
        y = NULL
      ) +

      ggplot2::theme_classic(
        base_size = 9.5
      ) +

      ggplot2::theme(
        axis.text.y =
          ggplot2::element_blank(),
        axis.ticks.y =
          ggplot2::element_blank(),
        axis.line.y =
          ggplot2::element_blank(),
        legend.position =
          "bottom",
        legend.title =
          ggplot2::element_text(
            size = 8.5
          ),
        legend.text =
          ggplot2::element_text(
            size = 7.5
          ),
        plot.margin =
          ggplot2::margin(
            2, 4, 2, 4
          )
      )

  } else {

    # GTF fallback: candidate peak layout remains available.
    p_gene <-
      ggplot2::ggplot(
        peak_df,
        ggplot2::aes(
          x = peak_mid,
          y = 0
        )
      ) +
      ggplot2::geom_rect(
        ggplot2::aes(
          xmin =
            peak_start_bed,
          xmax =
            peak_end,
          ymin = -0.18,
          ymax = 0.18,
          fill =
            primary_pattern
        ),
        color = "grey15",
        linewidth = 0.35
      ) +
      ggplot2::geom_text(
        ggplot2::aes(
          label =
            short_peak
        ),
        y = 0.38,
        size = 3
      ) +
      ggplot2::scale_fill_manual(
        values =
          pattern_colors,
        drop = FALSE
      ) +
      ggplot2::scale_x_continuous(
        limits = c(
          plot_start,
          plot_end
        ),
        labels =
          scales::label_number(
            scale = 1e-6,
            accuracy = 0.001
          ),
        expand = c(
          0,
          0
        )
      ) +
      ggplot2::labs(
        x =
          paste0(
            chr,
            " position (Mb)"
          ),
        y = NULL,
        fill =
          "Peak pattern"
      ) +
      ggplot2::theme_classic(
        base_size = 9.5
      ) +
      ggplot2::theme(
        axis.text.y =
          ggplot2::element_blank(),
        axis.ticks.y =
          ggplot2::element_blank(),
        axis.line.y =
          ggplot2::element_blank(),
        legend.position =
          "bottom"
      )
  }

  # ------------------ panel C: replicate VST heatmap -------------------------

  p_heatmap <-
    ggplot2::ggplot(
      vst_z_gene,
      ggplot2::aes(
        x = sample,
        y = short_peak,
        fill = VST_z
      )
    ) +
    ggplot2::geom_tile(
      color = "white",
      linewidth = 0.35
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(
        -2.5,
        2.5
      ),
      oob =
        scales::squish,
      name =
        "Within-peak\nVST z-score"
    ) +
    ggplot2::labs(
      x = NULL,
      y = NULL,
      title =
        "Replicate-level accessibility pattern"
    ) +
    ggplot2::theme_classic(
      base_size = 9.5
    ) +
    ggplot2::theme(
      axis.text.x =
        ggplot2::element_text(
          angle = 45,
          hjust = 1
        ),
      axis.line =
        ggplot2::element_blank(),
      axis.ticks =
        ggplot2::element_blank(),
      plot.title =
        ggplot2::element_text(
          size = 10,
          face = "bold"
        ),
      legend.position =
        "right"
    )

  # --------------------- panel D: effect heatmap ------------------------------

  effect_df <- peak_df %>%
    dplyr::select(
      short_peak,
      stress_effect_avg,
      genotype_effect_avg,
      interaction_log2FoldChange
    ) %>%
    tidyr::pivot_longer(
      cols = c(
        stress_effect_avg,
        genotype_effect_avg,
        interaction_log2FoldChange
      ),
      names_to = "Effect",
      values_to = "Value"
    ) %>%
    dplyr::mutate(
      Effect =
        dplyr::recode(
          Effect,
          stress_effect_avg =
            "Stress effect",
          genotype_effect_avg =
            "Genotype effect",
          interaction_log2FoldChange =
            "Interaction log2FC"
        ),
      Effect =
        factor(
          Effect,
          levels = c(
            "Stress effect",
            "Genotype effect",
            "Interaction log2FC"
          )
        ),
      short_peak =
        factor(
          short_peak,
          levels =
            rev(
              peak_df$short_peak
            )
        )
    )

  effect_limit <-
    max(
      abs(
        effect_df$Value
      ),
      na.rm = TRUE
    )

  if (
    !is.finite(
      effect_limit
    ) ||
    effect_limit == 0
  ) {
    effect_limit <- 1
  }

  p_effect <-
    ggplot2::ggplot(
      effect_df,
      ggplot2::aes(
        x = Effect,
        y = short_peak,
        fill = Value
      )
    ) +
    ggplot2::geom_tile(
      color = "white",
      linewidth = 0.45
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        label =
          sprintf(
            "%.2f",
            Value
          )
      ),
      size = 3
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(
        -effect_limit,
        effect_limit
      ),
      name = "Effect"
    ) +
    ggplot2::labs(
      x = NULL,
      y = NULL,
      title =
        "Peak response effects"
    ) +
    ggplot2::theme_classic(
      base_size = 9.5
    ) +
    ggplot2::theme(
      axis.text.x =
        ggplot2::element_text(
          angle = 35,
          hjust = 1
        ),
      axis.line =
        ggplot2::element_blank(),
      axis.ticks =
        ggplot2::element_blank(),
      plot.title =
        ggplot2::element_text(
          size = 10,
          face = "bold"
        ),
      legend.position =
        "right"
    )

  # ------------------------------ annotation ---------------------------------

  target_text <-
    region_row$target_functions[[1L]]

  target_text <-
    stringr::str_replace_all(
      target_text,
      ";",
      ", "
    )

  subtitle_text <- paste0(
    "Rank ",
    rank,
    " | ",
    tier,
    " | target functions: ",
    target_text,
    "\n",
    region_row$n_tested_peaks[[1L]],
    " tested peaks in region; ",
    "stress-dominant=",
    region_row$n_stress_dominant[[1L]],
    ", genotype-dominant=",
    region_row$n_genotype_dominant[[1L]],
    ", interaction-significant=",
    region_row$n_interaction_significant_peaks[[1L]]
  )

  # ------------------------------ combine ------------------------------------

  combined <-
    (
      p_signal /
        p_gene /
        (
          p_heatmap |
            p_effect
        )
    ) +
    patchwork::plot_layout(
      heights = c(
        0.80,
        1.45,
        1.35
      )
    ) +
    patchwork::plot_annotation(
      title =
        paste0(
          gene_symbol,
          " candidate regulatory region"
        ),
      subtitle =
        subtitle_text,
      caption =
        paste0(
          signal_caption,
          " Candidate peak colors denote the response-pattern classification. ",
          "Bottom-left: within-peak z-scored VST across 12 replicates. ",
          "Bottom-right: VST-derived stress/genotype effects and formal DESeq2 ",
          "genotype×stress interaction log2FC."
        ),
      theme =
        ggplot2::theme(
          plot.title =
            ggplot2::element_text(
              face = "bold",
              size = 15
            ),
          plot.subtitle =
            ggplot2::element_text(
              size = 9.5
            ),
          plot.caption =
            ggplot2::element_text(
              size = 7.5,
              hjust = 0
            )
        )
    ) &
    ggplot2::theme(
      plot.margin =
        ggplot2::margin(
          4, 6, 4, 6
        )
    )

  # ------------------------------ source data --------------------------------

  source_prefix <-
    paste0(
      sprintf(
        "%02d",
        rank
      ),
      "_",
      safe_file_token(
        gene_symbol
      )
    )

  source_df <- peak_df %>%
    dplyr::select(
      short_peak,
      peak,
      chr,
      peak_start_bed,
      peak_end,
      genomic_annotation,
      distance_to_TSS,
      recommended_role,
      primary_pattern,
      interaction_log2FoldChange,
      interaction_padj,
      WT_normal_mean,
      WT_stress_mean,
      KO_normal_mean,
      KO_stress_mean,
      stress_effect_avg,
      genotype_effect_avg
    )

  readr::write_tsv(
    source_df,
    file.path(
      OUT_DIR,
      paste0(
        source_prefix,
        "_browser_source_data.tsv"
      )
    ),
    na = "NA"
  )

  # Save the RPGC BigWig-derived group-average signal used in the figure.
  # In v3.2 the 12 RPGC BigWigs are required, so signal_df is always real
  # continuous BigWig-derived coverage and no conditional flag is needed.
  readr::write_tsv(
    signal_df,
    file.path(
      OUT_DIR,
      paste0(
        source_prefix,
        "_ATAC_signal_track_data.tsv"
      )
    ),
    na = "NA"
  )

  # ------------------------------- save ---------------------------------------

  if (save_individual) {

    pdf_file <-
      file.path(
        OUT_DIR,
        paste0(
          source_prefix,
          "_candidate_browser_v3_2.pdf"
        )
      )

    png_file <-
      file.path(
        OUT_DIR,
        paste0(
          source_prefix,
          "_candidate_browser_v3_2.png"
        )
      )

    ggplot2::ggsave(
      pdf_file,
      combined,
      width = 12,
      height = 8.2
    )

    ggplot2::ggsave(
      png_file,
      combined,
      width = 12,
      height = 8.2,
      units = "in",
      dpi = PNG_DPI,
      bg = "white"
    )
  }

  combined
}

# -----------------------------------------------------------------------------
# 16. Generate candidate figures
# -----------------------------------------------------------------------------

candidate_plots <- list()

for (
  gene_id in
  display_gene_ids
) {

  message(
    "Rendering candidate: ",
    gene_id
  )

  p <-
    make_candidate_browser(
      gene_id,
      save_individual = TRUE
    )

  if (!is.null(p)) {
    candidate_plots[[gene_id]] <- p
  }
}

# -----------------------------------------------------------------------------
# 17. Multi-page PDF
# -----------------------------------------------------------------------------

multi_pdf <-
  file.path(
    OUT_DIR,
    "all_selected_candidate_browsers_v3_2.pdf"
  )

grDevices::pdf(
  multi_pdf,
  width = 12,
  height = 8.2,
  onefile = TRUE
)

for (
  gene_id in
  names(
    candidate_plots
  )
) {
  print(
    candidate_plots[[gene_id]]
  )
}

grDevices::dev.off()

# -----------------------------------------------------------------------------
# 18. HIGH-only replicate heatmap
# -----------------------------------------------------------------------------

high_gene_ids <-
  high_candidates$ensembl_gene_id

high_peak_key <- peaks %>%
  dplyr::filter(
    ensembl_gene_id %in%
      high_gene_ids
  ) %>%
  dplyr::arrange(
    overall_rank,
    peak_start_bed
  ) %>%
  dplyr::group_by(
    ensembl_gene_id
  ) %>%
  dplyr::mutate(
    local_peak_index =
      dplyr::row_number(),
    display_label =
      paste0(
        gene_symbol,
        " P",
        local_peak_index
      )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    ensembl_gene_id,
    peak,
    display_label,
    overall_rank
  )

high_heat <- vst_z %>%
  dplyr::filter(
    ensembl_gene_id %in%
      high_gene_ids
  ) %>%
  dplyr::inner_join(
    high_peak_key,
    by = c(
      "ensembl_gene_id",
      "peak"
    )
  ) %>%
  dplyr::mutate(
    display_label =
      factor(
        display_label,
        levels =
          rev(
            unique(
              high_peak_key$display_label
            )
          )
      ),
    sample =
      factor(
        sample,
        levels =
          sample_columns
      )
  )

p_high_heat <-
  ggplot2::ggplot(
    high_heat,
    ggplot2::aes(
      x = sample,
      y = display_label,
      fill = VST_z
    )
  ) +
  ggplot2::geom_tile(
    color = "white",
    linewidth = 0.35
  ) +
  ggplot2::scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -2.5,
      2.5
    ),
    oob =
      scales::squish,
    name =
      "Within-peak\nVST z-score"
  ) +
  ggplot2::labs(
    title =
      "HIGH-priority candidate peak accessibility",
    subtitle =
      paste0(
        "Selected peaks from ",
        length(
          high_gene_ids
        ),
        " HIGH candidate regions"
      ),
    x = NULL,
    y = NULL
  ) +
  ggplot2::theme_classic(
    base_size = 10
  ) +
  ggplot2::theme(
    axis.text.x =
      ggplot2::element_text(
        angle = 45,
        hjust = 1
      ),
    axis.line =
      ggplot2::element_blank(),
    axis.ticks =
      ggplot2::element_blank()
  )

high_heat_height <-
  max(
    5,
    0.28 *
      dplyr::n_distinct(
        high_heat$display_label
      ) +
      2.5
  )

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "HIGH_candidate_peak_VST_heatmap.pdf"
  ),
  p_high_heat,
  width = 9,
  height =
    high_heat_height
)

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "HIGH_candidate_peak_VST_heatmap.png"
  ),
  p_high_heat,
  width = 9,
  height =
    high_heat_height,
  units = "in",
  dpi = PNG_DPI,
  bg = "white"
)

# -----------------------------------------------------------------------------
# 19. Console summary
# -----------------------------------------------------------------------------

message(
  "\nVisualization v3.2 complete."
)

message(
  "Output directory: ",
  normalizePath(
    OUT_DIR,
    winslash = "/"
  )
)

message(
  "Signal source mode: ",
  SIGNAL_SOURCE_MODE
)

message(
  "\nCandidates visualized:"
)

print(
  display_candidates %>%
    dplyr::select(
      overall_rank,
      candidate_tier,
      gene_symbol,
      target_functions,
      n_tested_peaks,
      n_stress_dominant,
      n_genotype_dominant,
      n_interaction_significant_peaks
    )
)

message(
  "\nMain visual hierarchy: compact ATAC signal track -> gene/candidate-peak ",
  "structure -> replicate VST heatmap + effect heatmap. ",
  "The previous raw VST accessibility profile panel has been removed."
)
