#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""BAM QC, fragment size, bigWig, TSS enrichment, and per-sample peak calling."""
from __future__ import annotations

import argparse
from pathlib import Path
from common import Config, read_tsv, run_cmd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="atac_config.json")
    args = ap.parse_args()
    cfg = Config.load(args.config)
    project = cfg.project
    samples = read_tsv(project / "data/sample_manifest.tsv")
    bams = [project / "results/bam_filtered" / f"{x['sample']}.filtered.bam" for x in samples]

    for x, bam in zip(samples, bams):
        s = x["sample"]
        run_cmd(["samtools", "flagstat", str(bam)], log_file=project / "results/qc/bam_flagstat" / f"{s}.flagstat.txt")
        run_cmd(["samtools", "idxstats", str(bam)], log_file=project / "results/qc/bam_flagstat" / f"{s}.idxstats.txt")
        run_cmd(["picard", "CollectInsertSizeMetrics", f"I={bam}",
                 f"O={project / 'results/qc/insert_size' / (s + '.insert_size_metrics.txt')}",
                 f"H={project / 'results/qc/insert_size' / (s + '.insert_size_histogram.pdf')}", "M=0.5"],
                log_file=project / "results/qc/insert_size" / f"{s}.CollectInsertSizeMetrics.log")

    run_cmd(["multiqc", str(project / "results/qc"), str(project / "results/bam"), str(project / "results/bam_filtered"), str(project / "results/trim_galore"),
             "-o", str(project / "results/qc"), "-n", "multiqc_ATAC_pipeline.html"])

    run_cmd(["bamPEFragmentSize", "--bamfiles", *map(str, bams),
             "--histogram", str(project / "results/figure1/Figure1B_fragment_size.pdf"),
             "--plotTitle", "ATAC-seq fragment size distribution", "--maxFragmentLength", "1000",
             "--numberOfProcessors", str(cfg.threads), "--outRawFragmentLengths", str(project / "results/qc/fragment_size/fragment_lengths.tsv")])

    for x, bam in zip(samples, bams):
        s = x["sample"]
        run_cmd(["bamCoverage", "-b", str(bam), "-o", str(project / "results/bigwig" / f"{s}.RPGC.bw"),
                 "--normalizeUsing", "RPGC", "--effectiveGenomeSize", str(cfg.effective_genome_size),
                 "--binSize", "10", "--extendReads", "--numberOfProcessors", str(cfg.threads)])

    bw_files = sorted((project / "results/bigwig").glob("*.RPGC.bw"))
    run_cmd(["computeMatrix", "reference-point", "--referencePoint", "TSS", "-b", "3000", "-a", "3000",
             "-R", str(project / "data/annotation/tss.mm39.bed"), "-S", *map(str, bw_files),
             "--skipZeros", "--missingDataAsZero", "-p", str(cfg.threads), "-o", str(project / "results/qc/TSS_matrix.gz")])
    run_cmd(["plotProfile", "-m", str(project / "results/qc/TSS_matrix.gz"),
             "-out", str(project / "results/figure1/Figure1B_TSS_enrichment_profile.pdf"),
             "--perGroup", "--plotTitle", "TSS enrichment profile"])

    for x, bam in zip(samples, bams):
        s = x["sample"]
        outdir = project / "results/peaks" / s
        outdir.mkdir(parents=True, exist_ok=True)
        run_cmd(["macs3", "callpeak", "-t", str(bam), "-f", "BAMPE", "-g", cfg.macs3_genome_size,
                 "-n", s, "--outdir", str(outdir), "-q", "0.01", "--keep-dup", "all", "-B"],
                log_file=outdir / f"{s}.macs3.callpeak.log")


if __name__ == "__main__":
    main()
