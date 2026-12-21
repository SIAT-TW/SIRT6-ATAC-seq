#!/usr/bin/env Rscript

# ============================================================================
# Figure 2E: mm39 interaction volcano plot labelled with nearest gene symbols
#             + complete peak-to-gene/function/statistics tables
#
# Expected project structure (inferred from the supplied ATAC scripts):
#   data/annotation/gencode.vM39.annotation.gtf
#   results/deseq2/genotype_stress_interaction.DESeq2.tsv
#
# Run from the ATAC project root in RStudio or with:
#   Rscript Figure2E_gene_annotation_volcano_mm39.R
#
# Important statistical note:
# DESeq2 estimates log2 fold-change coefficients, not odds ratios. Therefore,
# this script reports:
#   interaction_ratio_of_ratios = 2^log2FoldChange
# which is the exponentiated interaction coefficient (a ratio of response
# ratios), NOT an odds ratio. An OR column is retained only when a genuine OR
# already exists in the input; otherwise OR is NA.
# ============================================================================

options(stringsAsFactors = FALSE)

# ----------------------------- user settings --------------------------------
PROJECT_DIR <- "D:/WJC/others/TW/ATAC"  # e.g. "D:/ATAC"; leave as "." when project root is active

DESEQ2_FILE <- file.path(
  PROJECT_DIR,
  "results/deseq2/genotype_stress_interaction.DESeq2.tsv"
)

GTF_FILE <- file.path(
  PROJECT_DIR,
  "data/annotation/gencode.vM39.annotation.gtf"
)

OUT_DIR <- file.path(PROJECT_DIR, "results/figure2/Figure2E_gene_annotation")

FDR_CUTOFF <- 0.05
ABS_LOG2FC_CUTOFF <- 0.5
TOP_N_LABELS <- 10
LABEL_ALL_SIGNIFICANT <- FALSE  # TRUE may produce a very crowded plot
LABEL_ONE_PEAK_PER_GENE <- TRUE

# consensus_peak IDs originate from BED in the supplied workflow. BED starts
# are 0-based; GRanges/GTF coordinates are 1-based. Keep TRUE for this project.
PEAK_START_IS_BED_0_BASED <- TRUE

# Plot wording matched to the biological design described in Figure2E.docx:
# all samples are in a SIRT6-KO background, comparing full-length rescue with
# SIRT6-delta-IDR rescue under normal/stress conditions.
PLOT_TITLE <- "SIRT6 form × stress interaction"
PLOT_SUBTITLE <- "Full-length SIRT6 rescue versus SIRT6ΔIDR rescue"
X_AXIS_TITLE <- paste0(
  "Interaction log2 fold change: ",
  "(ΔIDR stress response) − (full-length stress response)"
)

# Maximum number of direct GO Biological Process terms collapsed into one cell.
# The separate long-format GO table always retains every direct GO-BP record.
MAX_GO_TERMS_IN_MAIN_TABLE <- 20

# ---------------------------- package checks --------------------------------
required_packages <- c(
  "data.table", "dplyr", "tidyr", "stringr", "readr", "tibble",
  "ggplot2", "ggrepel", "ChIPseeker", "GenomicRanges", "IRanges",
  "GenomicFeatures", "GenomeInfoDb", "AnnotationDbi", "org.Mm.eg.db",
  "GO.db"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    paste0(
      "Missing R packages: ", paste(missing_packages, collapse = ", "), "\n",
      "Install CRAN packages with install.packages(), and Bioconductor ",
      "packages with BiocManager::install()."
    ),
    call. = FALSE
  )
}

# NOTE: dplyr verbs are called with explicit dplyr:: prefixes below because
# AnnotationDbi also exports select(), which otherwise masks dplyr::select().
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(ChIPseeker)
  library(GenomicRanges)
  library(IRanges)
  library(GenomicFeatures)
  library(GenomeInfoDb)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(GO.db)
})

# ------------------------------- validation ---------------------------------
if (!file.exists(DESEQ2_FILE)) {
  stop("DESeq2 interaction table not found: ", DESEQ2_FILE, call. = FALSE)
}

if (!file.exists(GTF_FILE)) {
  gtf_candidates <- list.files(
    file.path(PROJECT_DIR, "data/annotation"),
    pattern = "\\.gtf(\\.gz)?$",
    full.names = TRUE
  )
  if (length(gtf_candidates) == 0) {
    stop("No mm39 GTF found under data/annotation.", call. = FALSE)
  }
  GTF_FILE <- gtf_candidates[[1]]
  message("Configured GTF was absent; using: ", GTF_FILE)
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------ helper functions -----------------------------
parse_peak_ids <- function(peak_ids) {
  # Supports chr1_100_200 and chr1:100-200. The first regex is greedy so that
  # contig names containing underscores remain intact.
  m_underscore <- stringr::str_match(
    peak_ids,
    "^(.*)_([0-9]+)_([0-9]+)$"
  )
  m_colon <- stringr::str_match(
    peak_ids,
    "^([^:]+):([0-9]+)-([0-9]+)$"
  )

  use_colon <- is.na(m_underscore[, 1]) & !is.na(m_colon[, 1])
  m_underscore[use_colon, ] <- m_colon[use_colon, ]

  out <- tibble::tibble(
    peak = peak_ids,
    chr = m_underscore[, 2],
    peak_start_bed = suppressWarnings(as.integer(m_underscore[, 3])),
    peak_end = suppressWarnings(as.integer(m_underscore[, 4]))
  )

  bad <- out %>%
    dplyr::filter(is.na(chr) | is.na(peak_start_bed) | is.na(peak_end))

  if (nrow(bad) > 0) {
    stop(
      "Could not parse ", nrow(bad), " peak IDs. Examples: ",
      paste(head(bad$peak, 5), collapse = ", "),
      call. = FALSE
    )
  }

  if (any(out$peak_end <= out$peak_start_bed)) {
    stop("At least one peak has end <= start.", call. = FALSE)
  }

  out %>%
    dplyr::mutate(
      peak_start_granges = if (PEAK_START_IS_BED_0_BASED) {
        peak_start_bed + 1L
      } else {
        peak_start_bed
      }
    )
}

safe_map_ids <- function(keys, column, keytype) {
  result <- rep(NA_character_, length(keys))
  valid <- !is.na(keys) & keys != ""
  if (!any(valid)) return(result)

  mapped <- AnnotationDbi::mapIds(
    org.Mm.eg.db,
    keys = unique(keys[valid]),
    column = column,
    keytype = keytype,
    multiVals = "first"
  )
  result[valid] <- unname(mapped[keys[valid]])
  result
}

collapse_terms <- function(x, max_n = Inf) {
  x <- sort(unique(x[!is.na(x) & x != ""]))
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) {
    x <- c(x[seq_len(max_n)], paste0("... [", length(x) - max_n, " more]"))
  }
  paste(x, collapse = "; ")
}

# ------------------------------ read statistics ------------------------------
res_raw <- data.table::fread(DESEQ2_FILE, data.table = FALSE) %>%
  tibble::as_tibble()

required_columns <- c(
  "peak", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"
)
missing_columns <- setdiff(required_columns, colnames(res_raw))
if (length(missing_columns) > 0) {
  stop(
    "DESeq2 table lacks required columns: ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}

# Preserve a genuine input OR only when one is present.
or_candidates <- c("OR", "odds_ratio", "oddsRatio", "OddsRatio")
or_input_col <- intersect(or_candidates, colnames(res_raw))

if (length(or_input_col) > 0) {
  res_raw$OR <- suppressWarnings(as.numeric(res_raw[[or_input_col[[1]]]]))
  message("Using genuine OR column from input: ", or_input_col[[1]])
} else {
  res_raw$OR <- NA_real_
  warning(
    "No odds-ratio column exists in the DESeq2 input. OR is written as NA. ",
    "Use interaction_ratio_of_ratios = 2^log2FoldChange for the DESeq2 effect size; ",
    "do not describe it as an odds ratio.",
    call. = FALSE
  )
}

res <- res_raw %>%
  dplyr::mutate(
    status = dplyr::case_when(
      !is.na(padj) & padj < FDR_CUTOFF &
        log2FoldChange > ABS_LOG2FC_CUTOFF ~ "Positive interaction",
      !is.na(padj) & padj < FDR_CUTOFF &
        log2FoldChange < -ABS_LOG2FC_CUTOFF ~ "Negative interaction",
      TRUE ~ "NS"
    ),
    padj_for_plot = dplyr::if_else(is.na(padj), 1, padj),
    neglog10_FDR = -log10(pmax(padj_for_plot, 1e-300)),
    interaction_ratio_of_ratios = 2^log2FoldChange,
    significant = status != "NS"
  )

peak_coords <- parse_peak_ids(res$peak)

# ------------------------------ mm39 annotation ------------------------------
message("Building TxDb from: ", GTF_FILE)
txdb <- GenomicFeatures::makeTxDbFromGFF(GTF_FILE, format = "gtf")

gr <- GenomicRanges::GRanges(
  seqnames = peak_coords$chr,
  ranges = IRanges::IRanges(
    start = peak_coords$peak_start_granges,
    end = peak_coords$peak_end
  )
)
gr$peak <- peak_coords$peak
names(gr) <- peak_coords$peak

# Harmonize UCSC/Ensembl naming where possible (e.g. chr1 versus 1).
peak_styles <- GenomeInfoDb::seqlevelsStyle(gr)
txdb_styles <- GenomeInfoDb::seqlevelsStyle(txdb)
if (length(txdb_styles) > 0 && length(peak_styles) > 0 &&
    !any(peak_styles %in% txdb_styles)) {
  try(
    GenomeInfoDb::seqlevelsStyle(gr) <- txdb_styles[[1]],
    silent = TRUE
  )
}

common_seqlevels <- intersect(
  GenomeInfoDb::seqlevels(gr),
  GenomeInfoDb::seqlevels(txdb)
)

if (length(common_seqlevels) == 0) {
  stop(
    "No chromosome names are shared between peak IDs and the GTF/TxDb. ",
    "Check that both use mm39 and compatible chromosome naming.",
    call. = FALSE
  )
}

unmatched_chr <- setdiff(unique(as.character(GenomicRanges::seqnames(gr))), common_seqlevels)
if (length(unmatched_chr) > 0) {
  warning(
    "These peak chromosomes are absent from the GTF and will remain unannotated: ",
    paste(unmatched_chr, collapse = ", "),
    call. = FALSE
  )
}

gr_annotatable <- GenomeInfoDb::keepSeqlevels(
  gr,
  common_seqlevels,
  pruning.mode = "coarse"
)

message("Annotating ", length(gr_annotatable), " peaks against mm39 genes ...")
peak_anno_obj <- ChIPseeker::annotatePeak(
  gr_annotatable,
  TxDb = txdb,
  tssRegion = c(-3000, 3000),
  level = "gene",
  verbose = FALSE
)

peak_anno <- as.data.frame(peak_anno_obj) %>%
  tibble::as_tibble()

if (!"peak" %in% colnames(peak_anno)) {
  stop(
    "ChIPseeker output did not retain the peak metadata column. ",
    "Check the installed ChIPseeker version.",
    call. = FALSE
  )
}

peak_anno_one <- peak_anno %>%
  dplyr::transmute(
    peak = as.character(peak),
    genomic_annotation = as.character(annotation),
    nearest_gene_id_raw = as.character(geneId),
    distance_to_TSS = suppressWarnings(as.integer(distanceToTSS)),
    nearest_transcript_id = if ("transcriptId" %in% colnames(peak_anno)) {
      as.character(transcriptId)
    } else {
      NA_character_
    }
  ) %>%
  dplyr::mutate(abs_distance_to_TSS = abs(distance_to_TSS)) %>%
  dplyr::group_by(peak) %>%
  dplyr::arrange(abs_distance_to_TSS, .by_group = TRUE) %>%
  dplyr::slice(1L) %>%
  dplyr::ungroup() %>%
  dplyr::select(-abs_distance_to_TSS) %>%
  dplyr::mutate(
    nearest_gene_id_clean = stringr::str_replace(
      nearest_gene_id_raw,
      "\\.[0-9]+$",
      ""
    )
  )

# Map either Ensembl gene IDs (typical for GENCODE GTF) or numeric Entrez IDs.
is_entrez <- stringr::str_detect(
  peak_anno_one$nearest_gene_id_clean,
  "^[0-9]+$"
)

ensembl_keys <- ifelse(
  !is_entrez,
  peak_anno_one$nearest_gene_id_clean,
  NA_character_
)
entrez_keys <- ifelse(
  is_entrez,
  peak_anno_one$nearest_gene_id_clean,
  NA_character_
)

symbol_from_ensembl <- safe_map_ids(ensembl_keys, "SYMBOL", "ENSEMBL")
entrez_from_ensembl <- safe_map_ids(ensembl_keys, "ENTREZID", "ENSEMBL")
genename_from_ensembl <- safe_map_ids(ensembl_keys, "GENENAME", "ENSEMBL")

symbol_from_entrez <- safe_map_ids(entrez_keys, "SYMBOL", "ENTREZID")
genename_from_entrez <- safe_map_ids(entrez_keys, "GENENAME", "ENTREZID")

peak_gene <- peak_anno_one %>%
  dplyr::mutate(
    gene_symbol = dplyr::coalesce(symbol_from_ensembl, symbol_from_entrez),
    entrez_id = dplyr::coalesce(entrez_from_ensembl, entrez_keys),
    gene_full_name = dplyr::coalesce(
      genename_from_ensembl,
      genename_from_entrez
    ),
    ensembl_gene_id = dplyr::if_else(
      !is_entrez,
      nearest_gene_id_clean,
      NA_character_
    ),
    # Gene symbol is the figure label. Unmapped IDs are retained in the table
    # but are not used as plot labels, so chromosome positions never reappear.
    plot_gene_label = dplyr::if_else(
      !is.na(gene_symbol) & gene_symbol != "",
      gene_symbol,
      NA_character_
    )
  )

# ----------------------------- gene function / GO ----------------------------
entrez_for_go <- sort(unique(peak_gene$entrez_id))
entrez_for_go <- entrez_for_go[!is.na(entrez_for_go) & entrez_for_go != ""]

if (length(entrez_for_go) > 0) {
  go_bp_long <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys = entrez_for_go,
    keytype = "ENTREZID",
    columns = c("GO", "ONTOLOGY")
  ) %>%
    tibble::as_tibble() %>%
    dplyr::filter(ONTOLOGY == "BP", !is.na(GO), GO != "") %>%
    dplyr::distinct(ENTREZID, GO)

  if (nrow(go_bp_long) > 0) {
    go_terms <- AnnotationDbi::mapIds(
      GO.db,
      keys = unique(go_bp_long$GO),
      keytype = "GOID",
      column = "TERM",
      multiVals = "first"
    )

    go_bp_long <- go_bp_long %>%
      dplyr::mutate(GO_BP_term = unname(go_terms[GO])) %>%
      dplyr::arrange(ENTREZID, GO)

    go_bp_collapsed <- go_bp_long %>%
      dplyr::group_by(ENTREZID) %>%
      dplyr::summarise(
        GO_BP_IDs = collapse_terms(GO, MAX_GO_TERMS_IN_MAIN_TABLE),
        GO_BP_terms = collapse_terms(
          GO_BP_term,
          MAX_GO_TERMS_IN_MAIN_TABLE
        ),
        n_direct_GO_BP_terms = dplyr::n_distinct(GO),
        .groups = "drop"
      ) %>%
      dplyr::rename(entrez_id = ENTREZID)
  } else {
    go_bp_collapsed <- tibble(
      entrez_id = character(),
      GO_BP_IDs = character(),
      GO_BP_terms = character(),
      n_direct_GO_BP_terms = integer()
    )
  }
} else {
  go_bp_long <- tibble(
    ENTREZID = character(),
    GO = character(),
    GO_BP_term = character()
  )
  go_bp_collapsed <- tibble(
    entrez_id = character(),
    GO_BP_IDs = character(),
    GO_BP_terms = character(),
    n_direct_GO_BP_terms = integer()
  )
}

peak_gene <- peak_gene %>%
  dplyr::left_join(go_bp_collapsed, by = "entrez_id")

# ------------------------------- final tables --------------------------------
all_points <- res %>%
  dplyr::left_join(peak_coords, by = "peak") %>%
  dplyr::left_join(peak_gene, by = "peak") %>%
  dplyr::arrange(padj, pvalue) %>%
  dplyr::select(
    peak,
    chr,
    peak_start_bed,
    peak_end,
    genomic_annotation,
    distance_to_TSS,
    nearest_transcript_id,
    nearest_gene_id_raw,
    ensembl_gene_id,
    entrez_id,
    gene_symbol,
    gene_full_name,
    GO_BP_IDs,
    GO_BP_terms,
    n_direct_GO_BP_terms,
    baseMean,
    log2FoldChange,
    interaction_ratio_of_ratios,
    lfcSE,
    stat,
    pvalue,
    padj,
    OR,
    status,
    significant,
    neglog10_FDR,
    everything()
  )

significant_points <- all_points %>%
  dplyr::filter(significant) %>%
  dplyr::arrange(padj, desc(abs(log2FoldChange)))

readr::write_tsv(
  all_points,
  file.path(OUT_DIR, "Figure2E_all_points_peak_gene_function_statistics.tsv"),
  na = "NA"
)

readr::write_tsv(
  significant_points,
  file.path(OUT_DIR, "Figure2E_significant_points_peak_gene_function_statistics.tsv"),
  na = "NA"
)

readr::write_tsv(
  go_bp_long,
  file.path(OUT_DIR, "Figure2E_gene_GO_BP_long.tsv"),
  na = "NA"
)

# ----------------------------- select plot labels ----------------------------
label_pool <- all_points %>%
  dplyr::filter(
    significant,
    !is.na(gene_symbol),
    gene_symbol != ""
  ) %>%
  dplyr::arrange(padj, desc(abs(log2FoldChange)))

if (LABEL_ONE_PEAK_PER_GENE) {
  label_pool <- label_pool %>%
    dplyr::distinct(gene_symbol, .keep_all = TRUE)
}

if (LABEL_ALL_SIGNIFICANT) {
  label_points <- label_pool
} else {
  label_points <- label_pool %>%
    utils::head(n = TOP_N_LABELS)
}

readr::write_tsv(
  label_points,
  file.path(OUT_DIR, "Figure2E_points_labelled_on_plot.tsv"),
  na = "NA"
)

# Optional Excel workbook with three sheets.
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(
    list(
      all_points = all_points,
      significant_points = significant_points,
      labelled_points = label_points,
      gene_GO_BP_long = go_bp_long
    ),
    path = file.path(
      OUT_DIR,
      "Figure2E_peak_gene_function_statistics.xlsx"
    )
  )
} else {
  message(
    "Package 'writexl' is not installed; TSV tables were created. ",
    "Run install.packages('writexl') to also create the Excel workbook."
  )
}

# ---------------------------------- plot --------------------------------------
status_levels <- c("Negative interaction", "NS", "Positive interaction")
all_points$status <- factor(all_points$status, levels = status_levels)

p <- ggplot(
  all_points,
  aes(x = log2FoldChange, y = neglog10_FDR, color = status)
) +
  geom_point(size = 1.15, alpha = 0.72, na.rm = TRUE) +
  geom_vline(
    xintercept = c(-ABS_LOG2FC_CUTOFF, ABS_LOG2FC_CUTOFF),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey35"
  ) +
  geom_hline(
    yintercept = -log10(FDR_CUTOFF),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey35"
  ) +
  ggrepel::geom_text_repel(
    data = label_points,
    aes(label = gene_symbol),
    size = 3.0,
    box.padding = 0.45,
    point.padding = 0.25,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 123,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c(
      "Negative interaction" = "#E76F51",
      "NS" = "#18A558",
      "Positive interaction" = "#4C9BE8"
    ),
    drop = FALSE
  ) +
  labs(
    title = PLOT_TITLE,
    subtitle = PLOT_SUBTITLE,
    x = X_AXIS_TITLE,
    y = expression(-log[10](FDR)),
    color = "Status",
    caption = paste0(
      "Significance: FDR < ", FDR_CUTOFF,
      " and |log2FC| > ", ABS_LOG2FC_CUTOFF,
      ". Labels show nearest mm39 gene symbols."
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    axis.title.x = element_text(margin = margin(t = 8)),
    legend.position = "right"
  )

ggsave(
  file.path(OUT_DIR, "Figure2E_interaction_volcano_gene_labels.pdf"),
  p,
  width = 7.4,
  height = 6.2,
  device = cairo_pdf
)

ggsave(
  file.path(OUT_DIR, "Figure2E_interaction_volcano_gene_labels.png"),
  p,
  width = 7.4,
  height = 6.2,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(OUT_DIR, "Figure2E_interaction_volcano_gene_labels.tiff"),
  p,
  width = 7.4,
  height = 6.2,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# --------------------------------- summary -----------------------------------
summary_table <- tibble::tibble(
  item = c(
    "all_points",
    "significant_points",
    "positive_interaction_points",
    "negative_interaction_points",
    "points_with_gene_symbol",
    "points_labelled_on_plot"
  ),
  n = c(
    nrow(all_points),
    nrow(significant_points),
    sum(all_points$status == "Positive interaction", na.rm = TRUE),
    sum(all_points$status == "Negative interaction", na.rm = TRUE),
    sum(!is.na(all_points$gene_symbol) & all_points$gene_symbol != ""),
    nrow(label_points)
  )
)

readr::write_tsv(
  summary_table,
  file.path(OUT_DIR, "Figure2E_output_summary.tsv")
)

message("Completed. Outputs written to: ", normalizePath(OUT_DIR))
print(summary_table)
