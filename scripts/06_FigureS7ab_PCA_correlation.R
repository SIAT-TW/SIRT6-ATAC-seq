# Figure 1: design, PCA, sample correlation. Run in RStudio.
library(tidyverse)
library(data.table)
library(DESeq2)
library(pheatmap)
library(ggrepel)
setwd("D:/WJC/others/TW/ATAC")
dir.create("results/figure1", recursive = TRUE, showWarnings = FALSE)
dir.create("results/deseq2", recursive = TRUE, showWarnings = FALSE)

meta <- read_tsv("data/metadata.tsv", show_col_types = FALSE) %>%
  mutate(
    group = factor(group, levels = c("8", "8N", "9", "9N")),
    genotype = factor(genotype, levels = c("WT", "KO")),
    stress = factor(stress, levels = c("normal", "stress"))
  )

design_df <- tibble(
  genotype = c("WT", "WT", "KO", "KO"),
  stress = c("normal", "stress", "normal", "stress"),
  group = factor(c("8", "8N", "9", "9N"), levels = c("8", "8N", "9", "9N")),
  n = 3
)

p_design <- ggplot(design_df, aes(x = stress, y = genotype, fill = group)) +
  geom_tile(color = "black", linewidth = 0.7, width = 0.9, height = 0.7) +
  geom_text(aes(label = paste0(group, "\n", "n = ", n)), size = 5) +
  labs(title = "2 x 2 ATAC-seq experimental design", x = "Condition", y = "Genotype") +
  theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(), legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("results/figure1/Figure1A_design.pdf", p_design, width = 5.5, height = 4)

cnt <- fread("results/counts/consensus_peak_raw_count_matrix.tsv") %>% as.data.frame()
rownames(cnt) <- cnt$peak
cnt$peak <- NULL
cnt <- cnt[, meta$sample]
mat <- round(as.matrix(cnt))
mode(mat) <- "integer"
keep <- rowSums(mat >= 10) >= 3
mat <- mat[keep, ]

dds <- DESeqDataSetFromMatrix(mat, meta, design = ~ genotype + stress + genotype:stress)
dds <- DESeq(dds)
vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)
write_tsv(as.data.frame(vst_mat) %>% rownames_to_column("peak"), "results/deseq2/consensus_peak_vst_matrix.tsv")

pca <- prcomp(t(vst_mat), center = TRUE, scale. = FALSE)
pca_df <- as.data.frame(pca$x[, 1:2]) %>%
  rownames_to_column("sample") %>%
  left_join(meta, by = "sample")

percentVar <- round(
  100 * (pca$sdev^2 / sum(pca$sdev^2))[1:2],
  1
)

# Export PCA coordinates used for plotting.
write_tsv(
  pca_df,
  "results/figure1/Figure1C_PCA_coordinates.tsv"
)

# Export variance explained by PC1 and PC2.
pca_variance_df <- tibble(
  PC = c("PC1", "PC2"),
  variance_explained_percent = percentVar
)

write_tsv(
  pca_variance_df,
  "results/figure1/Figure1C_PCA_variance_explained.tsv"
)

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = genotype, shape = stress, label = sample)) +
  geom_point(size = 4) + geom_text_repel(size = 3.2) +
  labs(title = "PCA based on VST-normalized ATAC-seq counts", x = paste0("PC1: ", percentVar[1], "%"), y = paste0("PC2: ", percentVar[2], "%")) +
  theme_classic(base_size = 14) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("results/figure1/Figure1C_PCA.pdf", p_pca, width = 6, height = 5)

cor_mat <- cor(vst_mat, method = "pearson")

# Export the exact sample-by-sample Pearson correlation matrix used by pheatmap.
cor_df <- as.data.frame(cor_mat) %>%
  rownames_to_column("sample")

write_tsv(
  cor_df,
  "results/figure1/Figure1D_sample_correlation_matrix.tsv"
)

ann <- as.data.frame(meta[, c("sample", "group", "genotype", "stress")])
rownames(ann) <- ann$sample
ann$sample <- NULL
pdf("results/figure1/Figure1D_sample_correlation_heatmap2.pdf", width = 7, height = 6)
pheatmap(cor_mat, annotation_col = ann, annotation_row = ann, main = "Sample correlation based on VST counts")
dev.off()


message("Figure 1 outputs completed.")
message("PCA coordinates: results/figure1/Figure1C_PCA_coordinates.tsv")
message("PCA variance explained: results/figure1/Figure1C_PCA_variance_explained.tsv")
message("Correlation matrix: results/figure1/Figure1D_sample_correlation_matrix.tsv")
