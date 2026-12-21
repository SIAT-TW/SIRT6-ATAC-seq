#!/usr/bin/env Rscript

# =============================================================================
# Figure2E interaction volcano plot with unified formatting and gene labels
#
# Interaction definition
# ----------------------
#
#   Interaction =
#       (9N - 9) - (8N - 8)
#
# where:
#
#   8   = Sirt6-KO MEF + full-length SIRT6 rescue, normal
#   8N  = Sirt6-KO MEF + full-length SIRT6 rescue, stress
#   9   = Sirt6-KO MEF + SIRT6ΔIDR rescue, normal
#   9N  = Sirt6-KO MEF + SIRT6ΔIDR rescue, stress
#
# Therefore:
#
#   Positive interaction:
#       ΔIDR stress response is shifted in a more positive direction
#       relative to full-length SIRT6.
#
#   Negative interaction:
#       ΔIDR stress response is shifted in a more negative direction
#       relative to full-length SIRT6.
#
# IMPORTANT:
#   Positive/negative interaction does NOT directly mean that accessibility
#   itself is higher/lower in one single group; it refers to the difference
#   between the two stress responses.
#
# Plotting strategy is matched to the current 8-vs-9, 8N-vs-8 and 9N-vs-9
# volcano plots:
#
#   - adjusted P < 0.05
#   - |log2FC| > 0.5
#   - -log10(padj) capped at 300
#   - Negative = blue
#   - NS       = grey
#   - Positive = red
#   - labels only from significant peaks
#   - rank labels by padj, then |log2FC|
#   - one labelled peak per gene by default
#   - top 10 gene labels by default
#
# =============================================================================

options(stringsAsFactors = FALSE)

# -----------------------------------------------------------------------------
# 1. Paths
# -----------------------------------------------------------------------------

PROJECT_DIR <- "D:/WJC/others/TW/ATAC"

INTERACTION_FILE <- file.path(
  PROJECT_DIR,
  "results/deseq2/genotype_stress_interaction.DESeq2.tsv"
)

ALL_POINTS_FILE <- file.path(
  PROJECT_DIR,
  "results/figure2/Figure2E_gene_annotation",
  "Figure2E_all_points_peak_gene_function_statistics.tsv"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "results/figure2/Figure2E_interaction_volcano"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# -----------------------------------------------------------------------------
# 2. Parameters
# -----------------------------------------------------------------------------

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
  "dplyr",
  "readr",
  "tibble",
  "stringr",
  "ggplot2",
  "ggrepel"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (
  length(
    missing_packages
  ) > 0L
) {
  stop(
    "Missing packages: ",
    paste(
      missing_packages,
      collapse = ", "
    ),
    "\nInstall with install.packages().",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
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

check_file <- function(
    path,
    label
) {
  if (
    !file.exists(
      path
    )
  ) {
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

safe_neglog10 <- function(
    x,
    cap = NEGLOG10_PADJ_CAP
) {
  ifelse(
    is.na(x),
    NA_real_,
    pmin(
      -log10(
        pmax(
          x,
          1e-300
        )
      ),
      cap
    )
  )
}

# -----------------------------------------------------------------------------
# 5. Read inputs
# -----------------------------------------------------------------------------

check_file(
  INTERACTION_FILE,
  "INTERACTION_FILE"
)

check_file(
  ALL_POINTS_FILE,
  "ALL_POINTS_FILE"
)

message(
  "Reading formal DESeq2 interaction results ..."
)

interaction <- readr::read_tsv(
  INTERACTION_FILE,
  show_col_types = FALSE,
  na = c(
    "NA",
    ""
  )
)

message(
  "Reading Figure2E peak-to-gene annotation ..."
)

all_points <- readr::read_tsv(
  ALL_POINTS_FILE,
  show_col_types = FALSE,
  na = c(
    "NA",
    ""
  )
)

# -----------------------------------------------------------------------------
# 6. Validate columns
# -----------------------------------------------------------------------------

required_interaction <- c(
  "peak",
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj"
)

required_annotation <- c(
  "peak",
  "chr",
  "peak_start_bed",
  "peak_end",
  "genomic_annotation",
  "distance_to_TSS",
  "ensembl_gene_id",
  "gene_symbol",
  "gene_full_name"
)

missing_interaction <- setdiff(
  required_interaction,
  colnames(
    interaction
  )
)

missing_annotation <- setdiff(
  required_annotation,
  colnames(
    all_points
  )
)

if (
  length(
    missing_interaction
  ) > 0L
) {
  stop(
    "Interaction file missing columns: ",
    paste(
      missing_interaction,
      collapse = ", "
    ),
    call. = FALSE
  )
}

if (
  length(
    missing_annotation
  ) > 0L
) {
  stop(
    "Annotation file missing columns: ",
    paste(
      missing_annotation,
      collapse = ", "
    ),
    call. = FALSE
  )
}

if (
  anyDuplicated(
    interaction$peak
  )
) {
  stop(
    "Duplicate peak IDs detected in interaction result.",
    call. = FALSE
  )
}

if (
  anyDuplicated(
    all_points$peak
  )
) {
  stop(
    "Duplicate peak IDs detected in annotation table.",
    call. = FALSE
  )
}

# -----------------------------------------------------------------------------
# 7. Prepare interaction result
# -----------------------------------------------------------------------------

interaction <- interaction %>%
  dplyr::mutate(
    peak =
      as.character(
        peak
      ),

    baseMean =
      suppressWarnings(
        as.numeric(
          baseMean
        )
      ),

    log2FoldChange =
      suppressWarnings(
        as.numeric(
          log2FoldChange
        )
      ),

    lfcSE =
      suppressWarnings(
        as.numeric(
          lfcSE
        )
      ),

    stat =
      suppressWarnings(
        as.numeric(
          stat
        )
      ),

    pvalue =
      suppressWarnings(
        as.numeric(
          pvalue
        )
      ),

    padj =
      suppressWarnings(
        as.numeric(
          padj
        )
      )
  )

all_points <- all_points %>%
  dplyr::mutate(
    peak =
      as.character(
        peak
      ),

    ensembl_gene_id =
      clean_ensembl(
        ensembl_gene_id
      ),

    gene_symbol =
      as.character(
        gene_symbol
      ),

    peak_start_bed =
      suppressWarnings(
        as.numeric(
          peak_start_bed
        )
      ),

    peak_end =
      suppressWarnings(
        as.numeric(
          peak_end
        )
      ),

    distance_to_TSS =
      suppressWarnings(
        as.numeric(
          distance_to_TSS
        )
      )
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

interaction_annotated <- interaction %>%
  dplyr::left_join(
    annotation_subset,
    by =
      "peak"
  ) %>%
  dplyr::mutate(
    significant =
      !is.na(
        padj
      ) &
      padj <
        PADJ_CUTOFF &
      !is.na(
        log2FoldChange
      ) &
      abs(
        log2FoldChange
      ) >
        ABS_LOG2FC_CUTOFF,

    status =
      dplyr::case_when(
        significant &
          log2FoldChange >
            0 ~
          "Positive interaction",

        significant &
          log2FoldChange <
            0 ~
          "Negative interaction",

        TRUE ~
          "NS"
      ),

    neglog10_padj =
      safe_neglog10(
        padj
      )
  )

# -----------------------------------------------------------------------------
# 8. Peak matching QC
# -----------------------------------------------------------------------------

qc <- tibble::tibble(
  Item = c(
    "Interaction peaks",
    "Annotation peaks",
    "Interaction peaks missing annotation",
    "Annotation peaks absent from interaction result",
    "Significant positive-interaction peaks",
    "Significant negative-interaction peaks"
  ),

  N = c(
    nrow(
      interaction
    ),

    nrow(
      all_points
    ),

    length(
      setdiff(
        interaction$peak,
        all_points$peak
      )
    ),

    length(
      setdiff(
        all_points$peak,
        interaction$peak
      )
    ),

    sum(
      interaction_annotated$status ==
        "Positive interaction",
      na.rm = TRUE
    ),

    sum(
      interaction_annotated$status ==
        "Negative interaction",
      na.rm = TRUE
    )
  )
)

readr::write_tsv(
  qc,
  file.path(
    OUT_DIR,
    "interaction_volcano_QC.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 9. Select gene labels
# -----------------------------------------------------------------------------

# Same rule as current pairwise volcano plots:
# significant peaks -> mapped gene -> padj -> |log2FC| -> one peak/gene -> Top N

label_pool <- interaction_annotated %>%
  dplyr::filter(
    significant,
    !is.na(
      gene_symbol
    ),
    gene_symbol != ""
  ) %>%
  dplyr::arrange(
    padj,
    dplyr::desc(
      abs(
        log2FoldChange
      )
    )
  )

if (
  LABEL_ONE_PEAK_PER_GENE
) {
  label_pool <- label_pool %>%
    dplyr::distinct(
      gene_symbol,
      .keep_all = TRUE
    )
}

if (
  LABEL_ALL_SIGNIFICANT
) {
  label_points <-
    label_pool
} else {
  label_points <-
    label_pool %>%
    utils::head(
      n =
        TOP_N_LABELS
    )
}

# -----------------------------------------------------------------------------
# 10. Write result tables
# -----------------------------------------------------------------------------

readr::write_tsv(
  interaction_annotated,
  file.path(
    OUT_DIR,
    "interaction_DESeq2_all_annotated.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  interaction_annotated %>%
    dplyr::filter(
      significant
    ),
  file.path(
    OUT_DIR,
    "interaction_DESeq2_significant_annotated.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  label_points,
  file.path(
    OUT_DIR,
    "interaction_points_labelled_on_volcano.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 11. Unified interaction volcano
# -----------------------------------------------------------------------------

status_levels <- c(
  "Negative interaction",
  "NS",
  "Positive interaction"
)

interaction_plot <- interaction_annotated %>%
  dplyr::mutate(
    status =
      factor(
        status,
        levels =
          status_levels
      )
  )

status_colors <- c(
  "Negative interaction" =
    "#2166AC",

  "NS" =
    "#D0D0D0",

  "Positive interaction" =
    "#B2182B"
)

p_volcano <- ggplot2::ggplot(
  interaction_plot,
  ggplot2::aes(
    x =
      log2FoldChange,
    y =
      neglog10_padj,
    color =
      status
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
    linetype =
      "dashed",
    linewidth = 0.4,
    color =
      "grey45"
  ) +

  ggplot2::geom_hline(
    yintercept =
      -log10(
        PADJ_CUTOFF
      ),
    linetype =
      "dashed",
    linewidth = 0.4,
    color =
      "grey45"
  ) +

  ggrepel::geom_text_repel(
    data =
      label_points,
    ggplot2::aes(
      label =
        gene_symbol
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
    values =
      status_colors,
    drop = FALSE
  ) +

  ggplot2::labs(
    title =
      "ATAC genotype-by-stress interaction",

    subtitle =
      paste0(
        "Interaction = (9N - 9) - (8N - 8): ",
        "SIRT6ΔIDR stress response - full-length SIRT6 stress response"
      ),

    x =
      paste0(
        "Interaction log2 fold change: ",
        "(ΔIDR stress response) - (full-length stress response)"
      ),

    y =
      expression(
        -log[10](
          adjusted~P
        )
      ),

    color =
      "Interaction direction",

    caption =
      paste0(
        "Significance: adjusted P < ",
        PADJ_CUTOFF,
        " and |interaction log2FC| > ",
        ABS_LOG2FC_CUTOFF,
        ". Positive = ΔIDR response shifted more positively; ",
        "negative = ΔIDR response shifted more negatively. ",
        "Labels show nearest gene symbols."
      )
  ) +

  ggplot2::theme_classic(
    base_size = 11
  ) +

  ggplot2::theme(
    legend.position =
      "top"
  )

# -----------------------------------------------------------------------------
# 12. Save plot
# -----------------------------------------------------------------------------

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "interaction_volcano.pdf"
  ),
  p_volcano,
  width = 7.5,
  height = 6
)

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "interaction_volcano.png"
  ),
  p_volcano,
  width = 7.5,
  height = 6,
  units = "in",
  dpi =
    PNG_DPI,
  bg = "white"
)

# -----------------------------------------------------------------------------
# 13. Parameter audit
# -----------------------------------------------------------------------------

parameter_table <- tibble::tibble(
  Parameter = c(
    "Interaction_definition",
    "PADJ_CUTOFF",
    "ABS_LOG2FC_CUTOFF",
    "NEGLOG10_PADJ_CAP",
    "TOP_N_LABELS",
    "LABEL_ALL_SIGNIFICANT",
    "LABEL_ONE_PEAK_PER_GENE",
    "Positive_color",
    "Negative_color",
    "NS_color"
  ),

  Value = c(
    "(9N - 9) - (8N - 8)",
    as.character(
      PADJ_CUTOFF
    ),
    as.character(
      ABS_LOG2FC_CUTOFF
    ),
    as.character(
      NEGLOG10_PADJ_CAP
    ),
    as.character(
      TOP_N_LABELS
    ),
    as.character(
      LABEL_ALL_SIGNIFICANT
    ),
    as.character(
      LABEL_ONE_PEAK_PER_GENE
    ),
    "#B2182B",
    "#2166AC",
    "#D0D0D0"
  )
)

readr::write_tsv(
  parameter_table,
  file.path(
    OUT_DIR,
    "interaction_volcano_parameters.tsv"
  ),
  na = "NA"
)

capture.output(
  sessionInfo(),
  file =
    file.path(
      OUT_DIR,
      "sessionInfo.txt"
    )
)

# -----------------------------------------------------------------------------
# 14. Console summary
# -----------------------------------------------------------------------------

message(
  "\nInteraction volcano completed."
)

message(
  "Output directory: ",
  normalizePath(
    OUT_DIR,
    winslash = "/"
  )
)

message(
  "\nInteraction definition:"
)

message(
  "  (9N - 9) - (8N - 8)"
)

message(
  "  Positive = ΔIDR stress response shifted more positively."
)

message(
  "  Negative = ΔIDR stress response shifted more negatively."
)

message(
  "\nSignificant peaks:"
)

print(
  interaction_annotated %>%
    dplyr::count(
      status,
      name =
        "n_peaks"
    )
)

message(
  "\nGenes labelled on volcano:"
)

print(
  label_points %>%
    dplyr::select(
      gene_symbol,
      peak,
      log2FoldChange,
      padj,
      status
    )
)
