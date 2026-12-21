#!/usr/bin/env Rscript

# =============================================================================
# Figure2E supplement:
# 8 vs 9 differential ATAC accessibility + gene-level functional enrichment
#
# 8 = WT / normal
# 9 = KO / normal
#
# Contrast is defined as 9 - 8:
#   positive log2FC -> higher accessibility in 9 (KO normal)
#   negative log2FC -> higher accessibility in 8 (WT normal)
#
# IMPORTANT:
# DESeq2 remains PEAK-level. "Differential genes" below means genes associated
# with significant differential-accessibility peaks. We do NOT sum different
# ATAC peaks assigned to the same gene and treat them as RNA-seq gene counts.
#
# Gene direction:
#   9_HIGH = >=1 significant 9-higher peak and no 8-higher peak
#   8_HIGH = >=1 significant 8-higher peak and no 9-higher peak
#   MIXED  = both directions among significant peaks
#   NS     = no significant peak
#
# MIXED genes are retained in QC but excluded from directional enrichment.
# =============================================================================

options(stringsAsFactors = FALSE)

# -----------------------------------------------------------------------------
# 1. Paths and parameters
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
  "results/figure2/Figure2E_8_vs_9_gene_enrichment"
)

GO_SLIM_SUBSET <- "goslim_generic"

GO_SLIM_FILE <- file.path(
  PROJECT_DIR,
  "data/annotation",
  paste0(GO_SLIM_SUBSET, ".obo")
)

GO_SLIM_URL <- paste0(
  "https://current.geneontology.org/ontology/subsets/",
  GO_SLIM_SUBSET,
  ".obo"
)

MIN_COUNT <- 10L
MIN_SAMPLES_WITH_MIN_COUNT <- 3L

PADJ_CUTOFF <- 0.05
ABS_LOG2FC_CUTOFF <- 0.50

# Volcano gene-label settings.
# These follow the same logic as the previously used Figure2E interaction
# volcano: labels are selected only from significant peaks; by default one
# peak is labelled per gene and only the top-ranked genes are shown.
TOP_N_LABELS <- 10L
LABEL_ALL_SIGNIFICANT <- FALSE
LABEL_ONE_PEAK_PER_GENE <- TRUE

GO_SLIM_MIN_BACKGROUND_GENES <- 10L
TOP_GO_SLIM_FOR_PLOT <- 20L

# -----------------------------------------------------------------------------
# 2. Packages
# -----------------------------------------------------------------------------

required_packages <- c(
  "DESeq2",
  "SummarizedExperiment",
  "dplyr",
  "tidyr",
  "readr",
  "tibble",
  "stringr",
  "ggplot2",
  "ggrepel",
  "scales",
  "AnnotationDbi",
  "org.Mm.eg.db",
  "GO.db"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall Bioconductor packages with BiocManager::install().",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(SummarizedExperiment)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(GO.db)
})

subdirs <- c(
  "01_DESeq2_peak_level",
  "02_gene_level",
  "03_targeted_function",
  "04_GO_Slim",
  "05_QC"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

for (x in subdirs) {
  dir.create(
    file.path(OUT_DIR, x),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# -----------------------------------------------------------------------------
# 3. Helpers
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

first_nonblank <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0L) NA_character_ else x[[1L]]
}

safe_min <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) NA_real_ else min(x)
}

safe_max <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) NA_real_ else max(x)
}

safe_neglog10 <- function(x, cap = 300) {
  ifelse(
    is.na(x),
    NA_real_,
    pmin(-log10(pmax(x, 1e-300)), cap)
  )
}

# -----------------------------------------------------------------------------
# 4. Read inputs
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

required_metadata <- c(
  "sample", "group", "genotype", "stress", "replicate"
)

required_all_points <- c(
  "peak", "chr", "peak_start_bed", "peak_end",
  "genomic_annotation", "distance_to_TSS",
  "ensembl_gene_id", "gene_symbol", "gene_full_name"
)

missing_meta <- setdiff(required_metadata, colnames(metadata))
missing_ann <- setdiff(required_all_points, colnames(all_points))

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

# -----------------------------------------------------------------------------
# 5. Metadata and count matrix
# -----------------------------------------------------------------------------

metadata <- metadata %>%
  dplyr::mutate(
    sample = as.character(sample),
    group = factor(
      as.character(group),
      levels = c("8", "8N", "9", "9N")
    )
  )

if (any(is.na(metadata$group))) {
  stop("Metadata group must be 8/8N/9/9N.", call. = FALSE)
}

sample_cols <- metadata$sample

missing_samples <- setdiff(
  sample_cols,
  colnames(counts_df)
)

if (length(missing_samples) > 0L) {
  stop(
    "Samples missing from count matrix: ",
    paste(missing_samples, collapse = ", "),
    call. = FALSE
  )
}

if (anyDuplicated(counts_df$peak)) {
  stop("Duplicate peak IDs in count matrix.", call. = FALSE)
}

count_mat <- as.matrix(
  counts_df[, sample_cols, drop = FALSE]
)

rownames(count_mat) <- counts_df$peak
storage.mode(count_mat) <- "numeric"

if (any(is.na(count_mat))) {
  stop("NA values found in count matrix.", call. = FALSE)
}

if (any(count_mat < 0)) {
  stop("Negative values found in raw counts.", call. = FALSE)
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
# 6. DESeq2 9 vs 8
# -----------------------------------------------------------------------------

# All 12 samples are used for dispersion estimation.
# design ~ group gives the same framework as the previous four-group
# pairwise comparison analysis, and we extract only group 9 vs group 8.

col_data <- as.data.frame(metadata)
rownames(col_data) <- col_data$sample

col_data <- col_data[
  colnames(count_mat_filt),
  ,
  drop = FALSE
]

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = count_mat_filt,
  colData = col_data,
  design = ~ group
)

dds <- DESeq2::DESeq(
  dds,
  quiet = FALSE
)

res <- DESeq2::results(
  dds,
  contrast = c("group", "9", "8"),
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
      significant & log2FoldChange > 0 ~
        "9_higher_accessibility",

      significant & log2FoldChange < 0 ~
        "8_higher_accessibility",

      TRUE ~ "NS"
    ),

    neglog10_padj = safe_neglog10(padj)
  )

# -----------------------------------------------------------------------------
# 7. Join peak-to-gene annotation
# -----------------------------------------------------------------------------

all_points <- all_points %>%
  dplyr::mutate(
    peak = as.character(peak),
    ensembl_gene_id = clean_ensembl(ensembl_gene_id),
    gene_symbol = as.character(gene_symbol),
    peak_start_bed = as.numeric(peak_start_bed),
    peak_end = as.numeric(peak_end),
    distance_to_TSS = as.numeric(distance_to_TSS)
  )

if (anyDuplicated(all_points$peak)) {
  stop("Duplicate peak IDs in annotation table.", call. = FALSE)
}

res_annotated <- res_df %>%
  dplyr::left_join(
    all_points %>%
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
      ),
    by = "peak"
  )

# QC
filtered_peak_ids <- rownames(count_mat_filt)

qc_input <- tibble::tibble(
  Item = c(
    "Raw count peaks",
    "Filtered DESeq2 peaks",
    "Annotation peaks",
    "Filtered peaks missing annotation",
    "Annotation peaks not in filtered universe",
    "Significant 9-higher peaks",
    "Significant 8-higher peaks"
  ),
  N = c(
    nrow(count_mat),
    nrow(count_mat_filt),
    nrow(all_points),
    length(setdiff(filtered_peak_ids, all_points$peak)),
    length(setdiff(all_points$peak, filtered_peak_ids)),
    sum(
      res_annotated$direction == "9_higher_accessibility",
      na.rm = TRUE
    ),
    sum(
      res_annotated$direction == "8_higher_accessibility",
      na.rm = TRUE
    )
  )
)

readr::write_tsv(
  qc_input,
  file.path(
    OUT_DIR,
    "05_QC",
    "input_peak_matching_QC.tsv"
  )
)

readr::write_tsv(
  res_annotated,
  file.path(
    OUT_DIR,
    "01_DESeq2_peak_level",
    "8_vs_9_peak_DESeq2_all.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  res_annotated %>%
    dplyr::filter(significant),
  file.path(
    OUT_DIR,
    "01_DESeq2_peak_level",
    "8_vs_9_peak_DESeq2_significant.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 8. Peak-level volcano with nearest-gene labels
# -----------------------------------------------------------------------------

volcano_df <- res_annotated %>%
  dplyr::mutate(
    direction = factor(
      direction,
      levels = c(
        "8_higher_accessibility",
        "NS",
        "9_higher_accessibility"
      )
    )
  )

# Label selection follows the previous Figure2E interaction-volcano strategy:
#   1. only significant differential-accessibility peaks;
#   2. only peaks with a mapped gene symbol;
#   3. rank by adjusted P value, then by absolute log2FC;
#   4. optionally retain only one peak per gene;
#   5. label either all significant genes or the top N.
label_pool <- volcano_df %>%
  dplyr::filter(
    significant,
    !is.na(gene_symbol),
    gene_symbol != ""
  ) %>%
  dplyr::arrange(
    padj,
    dplyr::desc(
      abs(log2FoldChange)
    )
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

# Audit exactly which peaks/genes were labelled on the volcano.
readr::write_tsv(
  label_points,
  file.path(
    OUT_DIR,
    "01_DESeq2_peak_level",
    "8_vs_9_points_labelled_on_volcano.tsv"
  ),
  na = "NA"
)

p_volcano <- ggplot2::ggplot(
  volcano_df,
  ggplot2::aes(
    x = log2FoldChange,
    y = neglog10_padj,
    color = direction
  )
) +
  ggplot2::geom_point(
    size = 1,
    alpha = 0.6,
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
    values = c(
      "8_higher_accessibility" = "#2166AC",
      "NS" = "#D0D0D0",
      "9_higher_accessibility" = "#B2182B"
    )
  ) +
  ggplot2::labs(
    title = "ATAC differential accessibility: 9 vs 8",
    subtitle = paste0(
      "9 = KO normal; 8 = WT normal; ",
      "positive log2FC indicates higher accessibility in 9"
    ),
    x = "log2 fold change (9 vs 8)",
    y = expression(-log[10](adjusted~P)),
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
    "01_DESeq2_peak_level",
    "8_vs_9_peak_volcano.pdf"
  ),
  p_volcano,
  width = 7.5,
  height = 6
)

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "01_DESeq2_peak_level",
    "8_vs_9_peak_volcano.png"
  ),
  p_volcano,
  width = 7.5,
  height = 6,
  units = "in",
  dpi = 600,
  bg = "white"
)

# -----------------------------------------------------------------------------
# 9. Gene-level conservative direction assignment
# -----------------------------------------------------------------------------

gene_peak_df <- res_annotated %>%
  dplyr::filter(
    !is.na(ensembl_gene_id),
    ensembl_gene_id != ""
  )

gene_summary <- gene_peak_df %>%
  dplyr::group_by(ensembl_gene_id) %>%
  dplyr::summarise(
    gene_symbol = first_nonblank(gene_symbol),
    gene_full_name = first_nonblank(gene_full_name),

    n_tested_peaks = dplyr::n_distinct(peak),
    n_sig_peaks = sum(significant, na.rm = TRUE),

    n_sig_9_higher_peaks = sum(
      direction == "9_higher_accessibility",
      na.rm = TRUE
    ),

    n_sig_8_higher_peaks = sum(
      direction == "8_higher_accessibility",
      na.rm = TRUE
    ),

    best_padj = safe_min(padj),
    max_abs_log2FC = safe_max(abs(log2FoldChange)),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    gene_direction = dplyr::case_when(
      n_sig_9_higher_peaks > 0 &
        n_sig_8_higher_peaks == 0 ~ "9_HIGH",

      n_sig_8_higher_peaks > 0 &
        n_sig_9_higher_peaks == 0 ~ "8_HIGH",

      n_sig_9_higher_peaks > 0 &
        n_sig_8_higher_peaks > 0 ~ "MIXED",

      TRUE ~ "NS"
    )
  )

rep_peak <- gene_peak_df %>%
  dplyr::mutate(
    padj_sort = dplyr::coalesce(padj, Inf),
    abs_lfc_sort = abs(log2FoldChange)
  ) %>%
  dplyr::arrange(
    ensembl_gene_id,
    padj_sort,
    dplyr::desc(abs_lfc_sort)
  ) %>%
  dplyr::group_by(ensembl_gene_id) %>%
  dplyr::slice(1L) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    ensembl_gene_id,
    representative_peak = peak,
    representative_log2FC = log2FoldChange,
    representative_padj = padj,
    representative_chr = chr,
    representative_peak_start = peak_start_bed,
    representative_peak_end = peak_end,
    representative_annotation = genomic_annotation,
    representative_distance_to_TSS = distance_to_TSS
  )

gene_summary <- gene_summary %>%
  dplyr::left_join(
    rep_peak,
    by = "ensembl_gene_id"
  ) %>%
  dplyr::arrange(
    factor(
      gene_direction,
      levels = c("9_HIGH", "8_HIGH", "MIXED", "NS")
    ),
    best_padj
  )

genes_9_high <- gene_summary %>%
  dplyr::filter(gene_direction == "9_HIGH")

genes_8_high <- gene_summary %>%
  dplyr::filter(gene_direction == "8_HIGH")

genes_mixed <- gene_summary %>%
  dplyr::filter(gene_direction == "MIXED")

readr::write_tsv(
  gene_summary,
  file.path(
    OUT_DIR,
    "02_gene_level",
    "8_vs_9_gene_peak_summary.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  genes_9_high,
  file.path(
    OUT_DIR,
    "02_gene_level",
    "9_higher_accessibility_genes.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  genes_8_high,
  file.path(
    OUT_DIR,
    "02_gene_level",
    "8_higher_accessibility_genes.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  genes_mixed,
  file.path(
    OUT_DIR,
    "02_gene_level",
    "mixed_direction_genes.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 10. GO-BP annotation and common enrichment background
# -----------------------------------------------------------------------------

all_peak_genes <- unique(
  gene_summary$ensembl_gene_id[
    !is.na(gene_summary$ensembl_gene_id)
  ]
)

go_raw <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys = all_peak_genes,
  keytype = "ENSEMBL",
  columns = c("GO", "ONTOLOGY")
)

go_bp_long <- go_raw %>%
  dplyr::filter(
    ONTOLOGY == "BP",
    !is.na(GO),
    GO != ""
  ) %>%
  dplyr::transmute(
    ensembl_gene_id = clean_ensembl(ENSEMBL),
    GO_ID = as.character(GO)
  ) %>%
  dplyr::filter(
    !is.na(ensembl_gene_id),
    ensembl_gene_id != ""
  ) %>%
  dplyr::distinct()

background_genes <- sort(
  unique(go_bp_long$ensembl_gene_id)
)

genes_9_high_go <- intersect(
  genes_9_high$ensembl_gene_id,
  background_genes
)

genes_8_high_go <- intersect(
  genes_8_high$ensembl_gene_id,
  background_genes
)

go_mapping_qc <- tibble::tibble(
  Item = c(
    "Peak-associated genes",
    "GO-BP-annotated background genes",
    "9_HIGH genes before GO mapping",
    "9_HIGH genes used for enrichment",
    "8_HIGH genes before GO mapping",
    "8_HIGH genes used for enrichment",
    "MIXED genes excluded from directional enrichment"
  ),
  N = c(
    length(all_peak_genes),
    length(background_genes),
    nrow(genes_9_high),
    length(genes_9_high_go),
    nrow(genes_8_high),
    length(genes_8_high_go),
    nrow(genes_mixed)
  )
)

readr::write_tsv(
  go_mapping_qc,
  file.path(
    OUT_DIR,
    "05_QC",
    "GO_mapping_QC.tsv"
  )
)

# -----------------------------------------------------------------------------
# 11. GO ancestor map
# -----------------------------------------------------------------------------

all_direct_go_ids <- sort(
  unique(go_bp_long$GO_ID)
)

ancestor_raw <- AnnotationDbi::mget(
  all_direct_go_ids,
  GO.db::GOBPANCESTOR,
  ifnotfound = NA
)

go_ancestor_map <- lapply(
  ancestor_raw,
  function(x) {
    if (length(x) == 0L || all(is.na(x))) {
      character(0)
    } else {
      x <- as.character(x)
      unique(x[!is.na(x) & x != ""])
    }
  }
)

names(go_ancestor_map) <- all_direct_go_ids

# -----------------------------------------------------------------------------
# 12. Pre-specified target functions
# -----------------------------------------------------------------------------

# Historical Aging = GO:0007568 is intentionally omitted because that term is
# obsolete in the current GO hierarchy.
#
# GO:0008053 is labelled Mitochondrial_fusion here, rather than the broader
# "Mitochondrial_dynamics", to match its actual ontology meaning.

TARGET_THEMES <- list(
  DNA_repair = "GO:0006281",
  DNA_damage_response = "GO:0006974",
  DNA_damage_induced_apoptosis = "GO:0008630",
  Growth = "GO:0040007",
  Cell_proliferation = "GO:0008283",
  Cell_cycle = "GO:0007049",
  Cellular_senescence = "GO:0090398",
  Telomere_maintenance = "GO:0000723",
  Response_to_oxidative_stress = "GO:0006979",
  Oxidative_stress_related_apoptosis = "GO:1903378",
  Chromatin_organization = "GO:0006325",
  Apoptosis = "GO:0006915",
  Autophagy = "GO:0006914",
  Mitochondrial_fusion = "GO:0008053",
  Cell_differentiation = "GO:0030154"
)

target_definition <- tibble::tibble(
  Function = names(TARGET_THEMES),
  Anchor_GO_ID = unlist(TARGET_THEMES, use.names = FALSE)
)

anchor_terms <- AnnotationDbi::mapIds(
  GO.db,
  keys = unique(target_definition$Anchor_GO_ID),
  keytype = "GOID",
  column = "TERM",
  multiVals = "first"
)

target_definition <- target_definition %>%
  dplyr::mutate(
    Anchor_GO_term = unname(
      anchor_terms[Anchor_GO_ID]
    )
  )

readr::write_tsv(
  target_definition,
  file.path(
    OUT_DIR,
    "05_QC",
    "target_function_definition.tsv"
  ),
  na = "NA"
)

go_matches_anchor <- function(
    direct_go,
    anchor_go
) {

  ancestors <- go_ancestor_map[[direct_go]]

  if (is.null(ancestors)) {
    ancestors <- character(0)
  }

  anchor_go %in% unique(
    c(direct_go, ancestors)
  )
}

target_gene_annotation <- tibble::tibble(
  ensembl_gene_id = background_genes
)

for (theme in names(TARGET_THEMES)) {

  anchor <- TARGET_THEMES[[theme]]

  hit_gene_ids <- go_bp_long %>%
    dplyr::filter(
      vapply(
        GO_ID,
        go_matches_anchor,
        logical(1),
        anchor_go = anchor
      )
    ) %>%
    dplyr::pull(ensembl_gene_id) %>%
    unique()

  target_gene_annotation[[theme]] <-
    target_gene_annotation$ensembl_gene_id %in% hit_gene_ids
}

target_gene_annotation <- target_gene_annotation %>%
  dplyr::left_join(
    gene_summary %>%
      dplyr::select(
        ensembl_gene_id,
        gene_symbol
      ),
    by = "ensembl_gene_id"
  ) %>%
  dplyr::select(
    ensembl_gene_id,
    gene_symbol,
    dplyr::everything()
  )

readr::write_tsv(
  target_gene_annotation,
  file.path(
    OUT_DIR,
    "03_targeted_function",
    "background_target_function_annotation.tsv"
  ),
  na = "NA"
)

gene_symbol_lookup <- gene_summary %>%
  dplyr::select(
    ensembl_gene_id,
    gene_symbol
  ) %>%
  dplyr::distinct()

# -----------------------------------------------------------------------------
# 13. Targeted Fisher enrichment
# -----------------------------------------------------------------------------

run_targeted_enrichment <- function(
    gene_set,
    group_name
) {

  gene_set <- intersect(
    unique(gene_set),
    background_genes
  )

  N <- length(background_genes)
  n <- length(gene_set)

  rows <- lapply(
    names(TARGET_THEMES),
    function(theme) {

      category_genes <- target_gene_annotation %>%
        dplyr::filter(.data[[theme]]) %>%
        dplyr::pull(ensembl_gene_id) %>%
        unique()

      a <- length(
        intersect(
          gene_set,
          category_genes
        )
      )

      b <- n - a

      bg_count <- length(category_genes)

      c <- bg_count - a
      d <- (N - n) - c

      contingency <- matrix(
        c(a, b, c, d),
        nrow = 2,
        byrow = TRUE
      )

      ft <- stats::fisher.test(
        contingency,
        alternative = "greater"
      )

      hit_ids <- sort(
        intersect(
          gene_set,
          category_genes
        )
      )

      hit_symbols <- gene_symbol_lookup$gene_symbol[
        match(
          hit_ids,
          gene_symbol_lookup$ensembl_gene_id
        )
      ]

      hit_symbols <- sort(
        unique(
          hit_symbols[
            !is.na(hit_symbols) &
              hit_symbols != ""
          ]
        )
      )

      gene_ratio <- if (n > 0) a / n else NA_real_
      background_ratio <- bg_count / N

      fold_enrichment <- if (
        background_ratio > 0
      ) {
        gene_ratio / background_ratio
      } else {
        NA_real_
      }

      tibble::tibble(
        Group = group_name,
        Function = theme,

        Gene_count = a,
        Gene_set_size = n,

        Background_count = bg_count,
        Background_size = N,

        Gene_ratio = gene_ratio,
        Background_ratio = background_ratio,

        Fold_enrichment = fold_enrichment,

        Odds_ratio = unname(ft$estimate),
        OR_CI_lower = unname(ft$conf.int[[1L]]),
        OR_CI_upper = unname(ft$conf.int[[2L]]),

        Pvalue = ft$p.value,

        Gene_IDs = paste(
          hit_ids,
          collapse = ";"
        ),

        Gene_symbols = paste(
          hit_symbols,
          collapse = ";"
        )
      )
    }
  ) %>%
    dplyr::bind_rows() %>%
    dplyr::mutate(
      FDR = stats::p.adjust(
        Pvalue,
        method = "BH"
      ),

      Significant_FDR_0.05 =
        !is.na(FDR) &
        FDR < 0.05
    ) %>%
    dplyr::arrange(
      FDR,
      Pvalue
    )

  rows
}

target_9 <- run_targeted_enrichment(
  genes_9_high_go,
  "9_higher_accessibility"
)

target_8 <- run_targeted_enrichment(
  genes_8_high_go,
  "8_higher_accessibility"
)

target_combined <- dplyr::bind_rows(
  target_8,
  target_9
)

readr::write_tsv(
  target_9,
  file.path(
    OUT_DIR,
    "03_targeted_function",
    "9_higher_targeted_enrichment_all.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  target_8,
  file.path(
    OUT_DIR,
    "03_targeted_function",
    "8_higher_targeted_enrichment_all.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  target_combined %>%
    dplyr::filter(
      Significant_FDR_0.05
    ),
  file.path(
    OUT_DIR,
    "03_targeted_function",
    "targeted_enrichment_FDR05_only.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 14. Targeted enrichment plot
# -----------------------------------------------------------------------------

target_plot_df <- target_combined %>%
  dplyr::mutate(
    Group = factor(
      Group,
      levels = c(
        "8_higher_accessibility",
        "9_higher_accessibility"
      ),
      labels = c(
        "8 higher",
        "9 higher"
      )
    ),

    Function = factor(
      Function,
      levels = rev(names(TARGET_THEMES))
    ),

    is_sig =
      !is.na(FDR) &
      FDR < 0.05,

    neglog10_FDR = dplyr::if_else(
      is_sig,
      -log10(pmax(FDR, 1e-300)),
      NA_real_
    )
  )

target_sig <- target_plot_df %>%
  dplyr::filter(is_sig)

target_nonsig <- target_plot_df %>%
  dplyr::filter(!is_sig)

p_target <- ggplot2::ggplot() +
  ggplot2::geom_point(
    data = target_nonsig,
    ggplot2::aes(
      x = Group,
      y = Function,
      size = Gene_count
    ),
    shape = 21,
    fill = "#D9D9D9",
    color = "#8C8C8C",
    stroke = 0.45
  )

if (nrow(target_sig) > 0L) {

  sig_min <- -log10(0.05)

  sig_max <- max(
    target_sig$neglog10_FDR,
    na.rm = TRUE
  )

  sig_max <- max(
    sig_max,
    sig_min + 1e-6
  )

  p_target <- p_target +
    ggplot2::geom_point(
      data = target_sig,
      ggplot2::aes(
        x = Group,
        y = Function,
        size = Gene_count,
        fill = neglog10_FDR
      ),
      shape = 21,
      color = "grey20",
      stroke = 0.55
    ) +
    ggplot2::scale_fill_gradient(
      low = "#FEE8C8",
      high = "#B30000",
      limits = c(
        sig_min,
        sig_max
      ),
      oob = scales::squish,
      name = expression(
        -log[10](FDR)~
          "(FDR < 0.05)"
      )
    )
}

p_target <- p_target +
  ggplot2::scale_size_continuous(
    range = c(2.8, 8)
  ) +
  ggplot2::labs(
    title = "8 vs 9: pre-specified functional enrichment",
    subtitle = paste0(
      "Peak-associated gene enrichment; ",
      "grey = BH-FDR >= 0.05"
    ),
    x = NULL,
    y = NULL,
    size = "Gene count"
  ) +
  ggplot2::theme_classic(
    base_size = 11
  ) +
  ggplot2::theme(
    legend.position = "right"
  )

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "03_targeted_function",
    "targeted_function_enrichment.pdf"
  ),
  p_target,
  width = 8,
  height = 7.5
)

ggplot2::ggsave(
  file.path(
    OUT_DIR,
    "03_targeted_function",
    "targeted_function_enrichment.png"
  ),
  p_target,
  width = 8,
  height = 7.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

# -----------------------------------------------------------------------------
# 15. GO Slim
# -----------------------------------------------------------------------------

download_go_slim_if_needed <- function(
    url,
    cache_file
) {

  if (file.exists(cache_file)) {
    return(
      normalizePath(
        cache_file,
        winslash = "/",
        mustWork = TRUE
      )
    )
  }

  dir.create(
    dirname(cache_file),
    recursive = TRUE,
    showWarnings = FALSE
  )

  status <- tryCatch(
    suppressWarnings(
      utils::download.file(
        url = url,
        destfile = cache_file,
        mode = "wb",
        quiet = FALSE
      )
    ),
    error = function(e) NA_integer_
  )

  if (
    is.na(status) ||
    as.integer(status) != 0L ||
    !file.exists(cache_file)
  ) {
    stop(
      "Could not obtain GO Slim OBO: ",
      cache_file,
      call. = FALSE
    )
  }

  normalizePath(
    cache_file,
    winslash = "/",
    mustWork = TRUE
  )
}

parse_go_slim_obo <- function(
    obo_file,
    subset_name
) {

  lines <- readLines(
    obo_file,
    warn = FALSE,
    encoding = "UTF-8"
  )

  term_starts <- which(
    trimws(lines) == "[Term]"
  )

  term_ends <- c(
    term_starts[-1L] - 1L,
    length(lines)
  )

  get_first_value <- function(
      block,
      prefix
  ) {

    hit <- block[
      startsWith(block, prefix)
    ]

    if (length(hit) == 0L) {
      return(NA_character_)
    }

    substring(
      hit[[1L]],
      nchar(prefix) + 1L
    )
  }

  parsed <- lapply(
    seq_along(term_starts),
    function(i) {

      block <- trimws(
        lines[
          term_starts[[i]]:
            term_ends[[i]]
        ]
      )

      id <- get_first_value(
        block,
        "id: "
      )

      name <- get_first_value(
        block,
        "name: "
      )

      namespace <- get_first_value(
        block,
        "namespace: "
      )

      subset_lines <- block[
        startsWith(
          block,
          "subset: "
        )
      ]

      subsets <- sub(
        "^subset: ",
        "",
        subset_lines
      )

      tibble::tibble(
        GO_Slim_ID = id,
        GO_Slim_term = name,
        namespace = namespace,

        has_requested_subset_tag =
          subset_name %in% subsets,

        is_obsolete =
          any(
            block ==
              "is_obsolete: true"
          )
      )
    }
  ) %>%
    dplyr::bind_rows()

  if (
    !any(
      parsed$has_requested_subset_tag,
      na.rm = TRUE
    )
  ) {
    stop(
      "No subset tag ",
      subset_name,
      " found in GO Slim OBO.",
      call. = FALSE
    )
  }

  parsed %>%
    dplyr::filter(
      has_requested_subset_tag,
      !is_obsolete,
      namespace == "biological_process",
      !is.na(GO_Slim_ID),
      GO_Slim_ID != "",
      GO_Slim_ID != "GO:0008150"
    ) %>%
    dplyr::distinct(
      GO_Slim_ID,
      .keep_all = TRUE
    )
}

GO_SLIM_FILE_USED <- download_go_slim_if_needed(
  GO_SLIM_URL,
  GO_SLIM_FILE
)

go_slim_bp <- parse_go_slim_obo(
  GO_SLIM_FILE_USED,
  GO_SLIM_SUBSET
)

readr::write_tsv(
  go_slim_bp,
  file.path(
    OUT_DIR,
    "04_GO_Slim",
    "GO_Slim_BP_terms_used.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  tibble::tibble(
    Item = c(
      "GO Slim subset",
      "GO Slim source URL",
      "GO Slim cached file",
      "GO Slim BP terms parsed"
    ),
    Value = c(
      GO_SLIM_SUBSET,
      GO_SLIM_URL,
      GO_SLIM_FILE_USED,
      as.character(nrow(go_slim_bp))
    )
  ),
  file.path(
    OUT_DIR,
    "05_QC",
    "GO_Slim_source_metadata.tsv"
  ),
  na = "NA"
)

go_slim_ids <- go_slim_bp$GO_Slim_ID

map_one_go_to_slim <- function(go_id) {

  ancestors <- go_ancestor_map[[go_id]]

  if (is.null(ancestors)) {
    ancestors <- character(0)
  }

  intersect(
    unique(
      c(go_id, ancestors)
    ),
    go_slim_ids
  )
}

go_to_slim_map <- lapply(
  all_direct_go_ids,
  function(go_id) {

    slim_ids <- map_one_go_to_slim(go_id)

    if (length(slim_ids) == 0L) {
      return(
        tibble::tibble(
          Source_GO_ID = character(),
          Broad_GO_ID = character()
        )
      )
    }

    tibble::tibble(
      Source_GO_ID = go_id,
      Broad_GO_ID = slim_ids
    )
  }
) %>%
  dplyr::bind_rows() %>%
  dplyr::distinct()

background_gene_slim <- go_bp_long %>%
  dplyr::inner_join(
    go_to_slim_map,
    by = c(
      "GO_ID" = "Source_GO_ID"
    )
  ) %>%
  dplyr::distinct(
    ensembl_gene_id,
    Broad_GO_ID
  )

broad_category_definition <- background_gene_slim %>%
  dplyr::count(
    Broad_GO_ID,
    name = "Background_count"
  ) %>%
  dplyr::right_join(
    go_slim_bp %>%
      dplyr::transmute(
        Broad_GO_ID = GO_Slim_ID,
        Broad_GO_term = GO_Slim_term
      ),
    by = "Broad_GO_ID"
  ) %>%
  dplyr::mutate(
    Background_count = dplyr::coalesce(
      as.integer(Background_count),
      0L
    ),

    Background_size = length(background_genes),

    Background_ratio =
      Background_count /
      Background_size,

    Eligible_for_ORA =
      Background_count >=
      GO_SLIM_MIN_BACKGROUND_GENES
  ) %>%
  dplyr::arrange(
    dplyr::desc(Background_count),
    Broad_GO_term
  )

readr::write_tsv(
  broad_category_definition,
  file.path(
    OUT_DIR,
    "04_GO_Slim",
    "Broad_GO_BP_category_definition.tsv"
  ),
  na = "NA"
)

eligible_slim <- broad_category_definition %>%
  dplyr::filter(Eligible_for_ORA)

# -----------------------------------------------------------------------------
# 16. GO Slim Fisher enrichment
# -----------------------------------------------------------------------------

run_go_slim_enrichment <- function(
    gene_set,
    group_name
) {

  gene_set <- intersect(
    unique(gene_set),
    background_genes
  )

  N <- length(background_genes)
  n <- length(gene_set)

  rows <- lapply(
    eligible_slim$Broad_GO_ID,
    function(category_id) {

      info <- eligible_slim %>%
        dplyr::filter(
          Broad_GO_ID == category_id
        ) %>%
        dplyr::slice(1L)

      category_genes <- background_gene_slim %>%
        dplyr::filter(
          Broad_GO_ID == category_id
        ) %>%
        dplyr::pull(ensembl_gene_id) %>%
        unique()

      a <- length(
        intersect(
          gene_set,
          category_genes
        )
      )

      b <- n - a
      bg_count <- length(category_genes)
      c <- bg_count - a
      d <- (N - n) - c

      contingency <- matrix(
        c(a, b, c, d),
        nrow = 2,
        byrow = TRUE
      )

      ft <- stats::fisher.test(
        contingency,
        alternative = "greater"
      )

      gene_ratio <- if (n > 0) a / n else NA_real_
      background_ratio <- bg_count / N

      fold_enrichment <- if (
        background_ratio > 0
      ) {
        gene_ratio / background_ratio
      } else {
        NA_real_
      }

      hit_ids <- sort(
        intersect(
          gene_set,
          category_genes
        )
      )

      hit_symbols <- gene_symbol_lookup$gene_symbol[
        match(
          hit_ids,
          gene_symbol_lookup$ensembl_gene_id
        )
      ]

      hit_symbols <- sort(
        unique(
          hit_symbols[
            !is.na(hit_symbols) &
              hit_symbols != ""
          ]
        )
      )

      tibble::tibble(
        Group = group_name,
        Broad_GO_ID = category_id,
        Broad_GO_term = info$Broad_GO_term[[1L]],

        Gene_count = a,
        Gene_set_size = n,

        Background_count = bg_count,
        Background_size = N,

        Gene_ratio = gene_ratio,
        Background_ratio = background_ratio,

        Fold_enrichment = fold_enrichment,

        Odds_ratio = unname(ft$estimate),
        OR_CI_lower = unname(ft$conf.int[[1L]]),
        OR_CI_upper = unname(ft$conf.int[[2L]]),

        Pvalue = ft$p.value,

        Gene_IDs = paste(
          hit_ids,
          collapse = ";"
        ),

        Gene_symbols = paste(
          hit_symbols,
          collapse = ";"
        )
      )
    }
  ) %>%
    dplyr::bind_rows() %>%
    dplyr::mutate(
      FDR = stats::p.adjust(
        Pvalue,
        method = "BH"
      ),

      Significant_FDR_0.05 =
        !is.na(FDR) &
        FDR < 0.05
    ) %>%
    dplyr::arrange(
      FDR,
      Pvalue,
      dplyr::desc(Fold_enrichment)
    )

  rows
}

slim_9 <- run_go_slim_enrichment(
  genes_9_high_go,
  "9_higher_accessibility"
)

slim_8 <- run_go_slim_enrichment(
  genes_8_high_go,
  "8_higher_accessibility"
)

readr::write_tsv(
  slim_9,
  file.path(
    OUT_DIR,
    "04_GO_Slim",
    "9_higher_GO_Slim_BP_all.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  slim_9 %>%
    dplyr::filter(
      Significant_FDR_0.05
    ),
  file.path(
    OUT_DIR,
    "04_GO_Slim",
    "9_higher_GO_Slim_BP_FDR05.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  slim_8,
  file.path(
    OUT_DIR,
    "04_GO_Slim",
    "8_higher_GO_Slim_BP_all.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  slim_8 %>%
    dplyr::filter(
      Significant_FDR_0.05
    ),
  file.path(
    OUT_DIR,
    "04_GO_Slim",
    "8_higher_GO_Slim_BP_FDR05.tsv"
  ),
  na = "NA"
)

# -----------------------------------------------------------------------------
# 17. GO Slim plotting
# -----------------------------------------------------------------------------

plot_go_slim <- function(
    rows,
    title_text,
    file_prefix
) {

  plot_df <- rows %>%
    utils::head(TOP_GO_SLIM_FOR_PLOT) %>%
    dplyr::mutate(
      is_sig =
        !is.na(FDR) &
        FDR < 0.05,

      neglog10_FDR = dplyr::if_else(
        is_sig,
        -log10(pmax(FDR, 1e-300)),
        NA_real_
      ),

      Broad_GO_term = factor(
        Broad_GO_term,
        levels = rev(
          unique(Broad_GO_term)
        )
      )
    )

  sig_df <- plot_df %>%
    dplyr::filter(is_sig)

  nonsig_df <- plot_df %>%
    dplyr::filter(!is_sig)

  p <- ggplot2::ggplot() +
    ggplot2::geom_point(
      data = nonsig_df,
      ggplot2::aes(
        x = Fold_enrichment,
        y = Broad_GO_term,
        size = Gene_count
      ),
      shape = 21,
      fill = "#D9D9D9",
      color = "#8C8C8C",
      stroke = 0.45
    )

  if (nrow(sig_df) > 0L) {

    sig_min <- -log10(0.05)

    sig_max <- max(
      sig_df$neglog10_FDR,
      na.rm = TRUE
    )

    sig_max <- max(
      sig_max,
      sig_min + 1e-6
    )

    p <- p +
      ggplot2::geom_point(
        data = sig_df,
        ggplot2::aes(
          x = Fold_enrichment,
          y = Broad_GO_term,
          size = Gene_count,
          fill = neglog10_FDR
        ),
        shape = 21,
        color = "grey20",
        stroke = 0.55
      ) +
      ggplot2::scale_fill_gradient(
        low = "#FEE8C8",
        high = "#B30000",
        limits = c(
          sig_min,
          sig_max
        ),
        oob = scales::squish,
        name = expression(
          -log[10](FDR)~
            "(FDR < 0.05)"
        )
      )
  }

  n_sig_total <- sum(
    rows$Significant_FDR_0.05,
    na.rm = TRUE
  )

  p <- p +
    ggplot2::scale_size_continuous(
      range = c(2.8, 8)
    ) +
    ggplot2::labs(
      title = title_text,
      subtitle = paste0(
        nrow(eligible_slim),
        " broad categories tested; ",
        n_sig_total,
        " pass BH-FDR < 0.05; grey = FDR >= 0.05"
      ),
      x = "Fold enrichment",
      y = NULL,
      size = "Gene count"
    ) +
    ggplot2::theme_classic(
      base_size = 11
    ) +
    ggplot2::theme(
      legend.position = "right",
      axis.text.y = ggplot2::element_text(
        size = 9.5
      )
    )

  ggplot2::ggsave(
    file.path(
      OUT_DIR,
      "04_GO_Slim",
      paste0(file_prefix, ".pdf")
    ),
    p,
    width = 9,
    height = 7
  )

  ggplot2::ggsave(
    file.path(
      OUT_DIR,
      "04_GO_Slim",
      paste0(file_prefix, ".png")
    ),
    p,
    width = 9,
    height = 7,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}

plot_go_slim(
  slim_9,
  "9 higher accessibility: GO Slim Biological Process enrichment",
  "9_higher_GO_Slim_BP_dotplot"
)

plot_go_slim(
  slim_8,
  "8 higher accessibility: GO Slim Biological Process enrichment",
  "8_higher_GO_Slim_BP_dotplot"
)

# -----------------------------------------------------------------------------
# 18. Final summary / audit
# -----------------------------------------------------------------------------

analysis_summary <- tibble::tibble(
  Item = c(
    "Contrast",
    "Positive log2FC means",
    "Raw peaks",
    "Filtered DESeq2 peaks",
    "Significant 9-higher peaks",
    "Significant 8-higher peaks",
    "9_HIGH genes",
    "8_HIGH genes",
    "MIXED genes",
    "GO-BP background genes",
    "9_HIGH genes used for enrichment",
    "8_HIGH genes used for enrichment",
    "Targeted categories tested",
    "GO Slim categories tested",
    "Targeted significant: 9 higher",
    "Targeted significant: 8 higher",
    "GO Slim significant: 9 higher",
    "GO Slim significant: 8 higher"
  ),
  Value = c(
    "9 vs 8 = KO normal - WT normal",
    "Higher ATAC accessibility in group 9",
    as.character(nrow(count_mat)),
    as.character(nrow(count_mat_filt)),
    as.character(
      sum(
        res_annotated$direction == "9_higher_accessibility",
        na.rm = TRUE
      )
    ),
    as.character(
      sum(
        res_annotated$direction == "8_higher_accessibility",
        na.rm = TRUE
      )
    ),
    as.character(nrow(genes_9_high)),
    as.character(nrow(genes_8_high)),
    as.character(nrow(genes_mixed)),
    as.character(length(background_genes)),
    as.character(length(genes_9_high_go)),
    as.character(length(genes_8_high_go)),
    as.character(length(TARGET_THEMES)),
    as.character(nrow(eligible_slim)),
    as.character(
      sum(
        target_9$Significant_FDR_0.05,
        na.rm = TRUE
      )
    ),
    as.character(
      sum(
        target_8$Significant_FDR_0.05,
        na.rm = TRUE
      )
    ),
    as.character(
      sum(
        slim_9$Significant_FDR_0.05,
        na.rm = TRUE
      )
    ),
    as.character(
      sum(
        slim_8$Significant_FDR_0.05,
        na.rm = TRUE
      )
    )
  )
)

readr::write_tsv(
  analysis_summary,
  file.path(
    OUT_DIR,
    "00_analysis_summary.tsv"
  ),
  na = "NA"
)

selection_parameters <- tibble::tibble(
  Parameter = c(
    "DESeq2_design",
    "Contrast",
    "MIN_COUNT",
    "MIN_SAMPLES_WITH_MIN_COUNT",
    "PADJ_CUTOFF",
    "ABS_LOG2FC_CUTOFF",
    "TOP_N_LABELS",
    "LABEL_ALL_SIGNIFICANT",
    "LABEL_ONE_PEAK_PER_GENE",
    "Gene_direction_rule",
    "MIXED_handling",
    "GO_background",
    "GO_Slim_subset",
    "GO_SLIM_MIN_BACKGROUND_GENES"
  ),
  Value = c(
    "~ group",
    "group 9 vs group 8",
    as.character(MIN_COUNT),
    as.character(MIN_SAMPLES_WITH_MIN_COUNT),
    as.character(PADJ_CUTOFF),
    as.character(ABS_LOG2FC_CUTOFF),
    as.character(TOP_N_LABELS),
    as.character(LABEL_ALL_SIGNIFICANT),
    as.character(LABEL_ONE_PEAK_PER_GENE),
    "Conservative one-direction-only peak assignment",
    "Retain in QC; exclude from directional enrichment",
    "Unique tested peak-associated genes with >=1 GO-BP annotation",
    GO_SLIM_SUBSET,
    as.character(GO_SLIM_MIN_BACKGROUND_GENES)
  )
)

readr::write_tsv(
  selection_parameters,
  file.path(
    OUT_DIR,
    "05_QC",
    "selection_parameters.tsv"
  ),
  na = "NA"
)

capture.output(
  sessionInfo(),
  file = file.path(
    OUT_DIR,
    "05_QC",
    "sessionInfo.txt"
  )
)

message("\n8 vs 9 analysis completed.")
message("Output directory: ", normalizePath(OUT_DIR, winslash = "/"))
print(analysis_summary)
