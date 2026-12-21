# Figure 2: pairwise DARs and 2 x 2 interaction effect. Run in RStudio.
library(tidyverse)
library(data.table)
library(DESeq2)
library(ggrepel)

dir.create("results/deseq2", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figure2/volcano", recursive = TRUE, showWarnings = FALSE)

meta <- read_tsv("data/metadata.tsv", show_col_types = FALSE) %>%
  mutate(
    group = factor(group, levels = c("8", "8N", "9", "9N")),
    genotype = factor(genotype, levels = c("WT", "KO")),
    stress = factor(stress, levels = c("normal", "stress"))
  )

cnt <- fread("results/counts/consensus_peak_raw_count_matrix.tsv") %>% as.data.frame()
rownames(cnt) <- cnt$peak
cnt$peak <- NULL
cnt <- cnt[, meta$sample]
mat <- round(as.matrix(cnt))
mode(mat) <- "integer"
mat <- mat[rowSums(mat >= 10) >= 3, ]

# Pairwise comparisons based on group model.
dds_group <- DESeqDataSetFromMatrix(mat, meta, design = ~ group)
dds_group <- DESeq(dds_group)
contrasts <- list(
  "9_vs_8" = c("group", "9", "8"),
  "8N_vs_8" = c("group", "8N", "8"),
  "9N_vs_9" = c("group", "9N", "9"),
  "9N_vs_8N" = c("group", "9N", "8N")
)
for (nm in names(contrasts)) {
  res <- results(dds_group, contrast = contrasts[[nm]])
  write_tsv(as.data.frame(res) %>% rownames_to_column("peak") %>% arrange(padj), paste0("results/deseq2/", nm, ".DESeq2.tsv"))
}

# Interaction model: (KO stress response) - (WT stress response).
dds_inter <- DESeqDataSetFromMatrix(mat, meta, design = ~ genotype + stress + genotype:stress)
dds_inter <- DESeq(dds_inter)
writeLines(resultsNames(dds_inter), "results/deseq2/DESeq2_resultsNames.txt")
iname <- resultsNames(dds_inter)[grepl("genotype.*stress|stress.*genotype", resultsNames(dds_inter))]
if (length(iname) != 1) stop("Cannot uniquely identify interaction term. Check DESeq2_resultsNames.txt")
res_inter <- results(dds_inter, name = iname)
write_tsv(as.data.frame(res_inter) %>% rownames_to_column("peak") %>% arrange(padj), "results/deseq2/genotype_stress_interaction.DESeq2.tsv")

files <- list.files("results/deseq2", pattern = "DESeq2.tsv$", full.names = TRUE)
all_counts <- list()

for (f in files) {
  nm <- basename(f) %>%
    stringr::str_replace("\\.DESeq2\\.tsv$", "")
  
  df <- data.table::fread(f) %>%
    as.data.frame() %>%
    dplyr::mutate(
      status = dplyr::case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange > 0.5  ~ "Open",
        !is.na(padj) & padj < 0.05 & log2FoldChange < -0.5 ~ "Closed",
        TRUE ~ "NS"
      )
    )
  
  all_counts[[nm]] <- df %>%
    dplyr::count(status, name = "n") %>%
    dplyr::mutate(comparison = nm)
  
  df$padj_plot <- ifelse(is.na(df$padj), 1, df$padj)
  df$neglog10 <- -log10(df$padj_plot + 1e-300)
  
  lab <- df %>%
    dplyr::filter(status != "NS") %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = 10)
  
  p <- ggplot2::ggplot(df, ggplot2::aes(log2FoldChange, neglog10, color = status)) +
    ggplot2::geom_point(size = 1, alpha = 0.7) +
    ggplot2::geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    ggrepel::geom_text_repel(
      data = lab,
      ggplot2::aes(label = peak),
      size = 2.3,
      max.overlaps = 20
    ) +
    ggplot2::labs(
      title = nm,
      x = "log2FoldChange",
      y = "-log10(FDR)"
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
    )
  
  ggplot2::ggsave(
    paste0("results/figure2/volcano/", nm, "_volcano.pdf"),
    p,
    width = 6,
    height = 5
  )
}
