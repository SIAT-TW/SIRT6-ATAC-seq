# ATAC-seq analysis code for Figure S7 and Figure S8

This repository contains the scripts used for ATAC-seq processing and analysis, from FASTQ files to the final figure panels. Script contents and required input tables have been preserved. Script filenames have been reorganized according to Figure S7, Figure S8, and the analysis order.

```text
ATAC_FigureS7_S8_code/
├── README.md      # Chinese documentation
├── README.en.md   # English documentation
├── scripts/       # 17 workflow scripts and shared dependencies
└── inputs/        # Configuration, sample metadata, and the historical target-function table
```

Large sequencing datasets, reference genome files, and generated results are not included in this code package. Figure S7 comprises the sample correlation heatmap, PCA, volcano plots, and targeted functional enrichment. Figure S8 presents candidate-region browser tracks.

## Input files

The original files listed below are collected in `inputs/`. Before running the analyses, place them at the corresponding locations within the original analysis project. Historical paths inside the scripts have not been rewritten.

| File | Location within the original analysis project |
|---|---|
| atac_config.json | atac_config.json |
| metadata.tsv | data/metadata.tsv |
| sample_manifest.tsv | data/sample_manifest.tsv |
| inferred_ATAC_metadata.tsv | results/counts/inferred_ATAC_metadata.tsv |
| fig2E_sig_function.txt | results/figure2/Figure2E_gene_annotation/fig2E_sig_function.txt |

`metadata.tsv` contains sample identifiers, groups, genotype codes, and stress conditions. `inferred_ATAC_metadata.tsv` additionally includes replicate identifiers. The historical target-function table used in the original analysis contains 3,122 rows and is supplied with the code.

Execution also requires paired-end FASTQ files, the mm39 reference FASTA, the GENCODE vM39 GTF, and the reference resources specified in the configuration. The main input for downstream R analyses is `results/counts/consensus_peak_raw_count_matrix.tsv`. Candidate-region visualization additionally requires the 12 sample-level files named `results/bigwig/<sample>.RPGC.bw`.

Historical Figure1/Figure2E labels, input/output filenames, and directories inside the scripts remain unchanged. These reflect the original project naming scheme rather than the final manuscript figure numbers.

## Groups and contrast directions

| Group | Genotype/stress codes in the scripts | Experimental group |
|---|---|---|
| 8 | WT / normal | Full-length SIRT6, untreated |
| 8N | WT / stress | Full-length SIRT6, damage treatment |
| 9 | KO / normal | SIRT6ΔIDR, untreated |
| 9N | KO / stress | SIRT6ΔIDR, damage treatment |

Each group contains three replicates. Here, WT/KO codes distinguish the two rescue constructs. Contrast directions are 9−8, 8N−8, and 9N−9. The interaction is defined as `(9N−9)−(8N−8)`, representing the difference between treatment responses on the log scale. Differential tests and volcano plots use peaks as the statistical unit; functional enrichment summarizes genes associated with those peaks.

## Execution order

All scripts listed below are located in `scripts/`. Numeric prefixes 00–15 indicate the execution order, while FigureS7/S8 identifies the corresponding manuscript figure. Use the original analysis project as the working directory and locate inputs according to the configurations retained in each script. Keep `common.py` in the same directory as the Python entry-point scripts.

### 1. FASTQ → BAM → peaks → counts

| Step | Script | Input → output |
|---|---|---|
| 00 | 00_make_project_files.py | FASTQ filenames → project directories, metadata, manifest, and default configuration; existing projects should retain their saved files without repeating initialization |
| 01 | 01_fastq_qc_trim.py | FASTQ files → FastQC/MultiQC reports and Trim Galore outputs |
| 02 | 02_prepare_mm39_reference.py | FASTA/GTF → Bowtie2 index, FASTA index, and TSS BED |
| 03 | 03_align_filter_bam.py | Trimmed FASTQ files and reference index → aligned and filtered BAM files and indexes |
| 04 | 04_bam_qc_bigwig_peaks.py | Filtered BAM files → RPGC BigWig files, MACS3 narrowPeak files, and quality-control results |
| 05 | 05_consensus_counts.py | narrowPeak files and filtered BAM files → consensus BED and consensus_peak_raw_count_matrix.tsv |

`common.py` provides shared functions for these Python scripts and is not run separately. Complete both steps 01 and 02 before step 03. The raw count matrix is written to `results/counts/`, and BigWig files are written to `results/bigwig/`.

### 2. Correlation, PCA, and differential analysis

| Script | Input → output | Purpose |
|---|---|---|
| 06_FigureS7ab_PCA_correlation.R | Counts and metadata → VST data, PCA, Pearson correlation plots, and source matrices | Figure S7a: correlation heatmap; S7b: PCA |
| 07_FigureS7_DESeq2_pairwise_interaction.R | Counts and metadata → group comparisons and genotype × stress statistics | Statistical inputs for downstream analyses |

Interaction statistics are saved to `results/deseq2/genotype_stress_interaction.DESeq2.tsv`. PCA and correlation outputs are stored in `results/figure1/`, including PCA coordinates, variance explained, and the correlation matrix.

### 3. Gene and functional annotation

| Script | Input → output |
|---|---|
| 08_FigureS7_peak_gene_annotation.R | Interaction statistics and the vM39 GTF → nearest-gene assignments, GO annotations, and statistics for all tested peaks |
| 09_FigureS7_target_function_annotation.R | Complete peak annotations → membership flags and evidence tables for 16 predefined GO themes |

The main annotation output is `results/figure2/Figure2E_gene_annotation/Figure2E_all_points_peak_gene_function_statistics.tsv`. Downstream enrichment and candidate screening also use the historical `fig2E_sig_function.txt` supplied with this package.

### 4. Functional enrichment and final volcano plots

| Script | Purpose | Final panel |
|---|---|---|
| 10_FigureS7g_functional_enrichment.R | Targeted functional enrichment and GO-Slim analysis of interaction-associated genes | Figure S7g uses the targeted enrichment branch |
| 11_FigureS7c_baseline_volcano.R | Baseline 9−8 statistics and a gene-labelled volcano plot | Figure S7c |
| 12_FigureS7de_stress_volcanoes.R | Within-construct treatment comparisons and gene-labelled volcano plots | Figure S7d: 8N−8; S7e: 9N−9 |
| 13_FigureS7f_interaction_volcano.R | Volcano plot of existing interaction statistics with consistent formatting | Figure S7f |

The main outputs are located under `results/figure2/`:

- Baseline comparison: `Figure2E_8_vs_9_gene_enrichment/01_DESeq2_peak_level/8_vs_9_peak_volcano.pdf`. Although the historical filename contains 8_vs_9, the contrast in the code is 9−8.
- Treatment effects: `Figure2E_8N_vs_8_9N_vs_9_volcano/8N_vs_8_volcano.pdf` and `9N_vs_9_volcano.pdf`.
- Interaction: `Figure2E_interaction_volcano/interaction_volcano.pdf`.
- Targeted functions: `Figure2E_enrichment_gene_level/04_plots/targeted_function_enrichment.pdf`.

### 5. Candidate-region screening and browser plots

| Script | Input → output |
|---|---|
| 14_FigureS8_candidate_screening.R | Counts, inferred metadata, complete annotations, the target-function table, and interaction statistics → candidate rankings, recommended peaks, VST values, and detailed results |
| 15_FigureS8abcd_browser_tracks.R | Candidate tables, the GTF, and 12 BigWig files → signal tracks, gene structures, and two heatmaps |

Candidate results are stored in `results/figure2/Figure2E_candidate_regions/`. The main inputs for browser visualization are tables numbered 01, 02, 05, and 06. The original visualization script writes to the `visualization_v3_2/` subdirectory by default; historically collected plots are also located in `results/figure2/candidate_region_visualization/`.

Figure S8 panels are S8a, Serpine1; S8b, Pim3; S8c, Kalrn; and S8d, Htra1. Their historical output-file prefixes are 01, 04, 05, and 08, respectively.


