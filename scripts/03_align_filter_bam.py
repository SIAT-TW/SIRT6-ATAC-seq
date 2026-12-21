#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Bowtie2 alignment and ATAC-seq BAM filtering."""
from __future__ import annotations

import argparse
import shutil
from pathlib import Path
from common import Config, read_tsv, run_cmd, run_pipeline


def find_trimmed(project: Path, sample: str) -> tuple[Path, Path]:
    d = project / "results/trim_galore"
    candidates_r1 = sorted(d.glob(f"{sample}*val_1.fq.gz")) + sorted(d.glob(f"{sample}*val_1.fastq.gz"))
    candidates_r2 = sorted(d.glob(f"{sample}*val_2.fq.gz")) + sorted(d.glob(f"{sample}*val_2.fastq.gz"))
    if len(candidates_r1) != 1 or len(candidates_r2) != 1:
        raise FileNotFoundError(f"Cannot uniquely find Trim Galore output for {sample}")
    return candidates_r1[0], candidates_r2[0]


def remove_mito_bam(project: Path, sample: str, in_bam: Path, out_bam: Path, threads: int) -> None:
    idxstats = project / "results/bam_filtered" / f"{sample}.dedup.sorted.idxstats.txt"
    run_cmd(["samtools", "idxstats", str(in_bam)], log_file=idxstats)
    chroms = []
    for line in idxstats.read_text(encoding="utf-8", errors="ignore").splitlines():
        chrom = line.split("\t")[0]
        if chrom not in {"chrM", "MT", "M"} and chrom != "*":
            chroms.append(chrom)
    run_cmd(["samtools", "view", "-@", str(threads), "-b", str(in_bam), *chroms, "-o", str(out_bam)])
    run_cmd(["samtools", "index", str(out_bam)])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="atac_config.json")
    args = ap.parse_args()
    cfg = Config.load(args.config)
    project = cfg.project
    samples = read_tsv(project / "data/sample_manifest.tsv")

    for x in samples:
        sample = x["sample"]
        r1, r2 = find_trimmed(project, sample)
        sorted_bam = project / "results/bam" / f"{sample}.sorted.bam"
        run_pipeline(
            ["bowtie2", "-x", str(cfg.bowtie2_index_prefix), "-1", str(r1), "-2", str(r2),
             "--very-sensitive", "-X", str(cfg.max_insert_size), "-p", str(cfg.threads),      "--rg-id", sample,    "--rg", f"SM:{sample}",    "--rg", f"LB:{sample}",    "--rg", "PL:ILLUMINA",    "--rg", f"PU:{sample}"],
            ["samtools", "sort", "-@", str(cfg.threads), "-o", str(sorted_bam), "-"],
            log_file=project / "results/qc/bowtie2" / f"{sample}.bowtie2_and_sort.log"
        )
        run_cmd(["samtools", "index", str(sorted_bam)])

        mapq_bam = project / "results/bam_filtered" / f"{sample}.mapq{cfg.mapq}.proper.bam"
        run_cmd(["samtools", "view", "-@", str(cfg.threads), "-b", "-q", str(cfg.mapq), "-f", "2", "-F", "1804", str(sorted_bam), "-o", str(mapq_bam)])
        mapq_sorted = project / "results/bam_filtered" / f"{sample}.mapq{cfg.mapq}.proper.sorted.bam"
        run_cmd(["samtools", "sort", "-@", str(cfg.threads), "-o", str(mapq_sorted), str(mapq_bam)])
        run_cmd(["samtools", "index", str(mapq_sorted)])

        markdup_bam = project / "results/bam_filtered" / f"{sample}.markdup.bam"
        markdup_metrics = project / "results/qc/bam" / f"{sample}.markdup.metrics.txt"

        run_cmd([
            "picard", "MarkDuplicates",
            f"I={mapq_sorted}",
            f"O={markdup_bam}",
            f"M={markdup_metrics}",
            "CREATE_INDEX=true",
            "VALIDATION_STRINGENCY=SILENT"
        ], log_file=project / "results/qc/bam" / f"{sample}.picard.MarkDuplicates.log")
        dedup_bam = project / "results/bam_filtered" / f"{sample}.dedup.bam"
        run_cmd(["samtools", "view", "-@", str(cfg.threads), "-b", "-F", "1024", str(markdup_bam), "-o", str(dedup_bam)])
        dedup_sorted = project / "results/bam_filtered" / f"{sample}.dedup.sorted.bam"
        run_cmd(["samtools", "sort", "-@", str(cfg.threads), "-o", str(dedup_sorted), str(dedup_bam)])
        run_cmd(["samtools", "index", str(dedup_sorted)])

        nochrm_bam = project / "results/bam_filtered" / f"{sample}.nochrM.bam"
        remove_mito_bam(project, sample, dedup_sorted, nochrm_bam, cfg.threads)

        filtered_bam = project / "results/bam_filtered" / f"{sample}.filtered.bam"
        if cfg.blacklist and cfg.blacklist.exists():
            tmp = project / "results/bam_filtered" / f"{sample}.filtered.tmp.bam"
            # bedtools writes BAM to stdout, so capture stdout as binary.
            import subprocess
            with tmp.open("wb") as out:
                p = subprocess.run(["bedtools", "intersect", "-v", "-abam", str(nochrm_bam), "-b", str(cfg.blacklist)], stdout=out)
            if p.returncode != 0:
                raise RuntimeError("bedtools blacklist filtering failed")
            run_cmd(["samtools", "sort", "-@", str(cfg.threads), "-o", str(filtered_bam), str(tmp)])
        else:
            shutil.copyfile(nochrm_bam, filtered_bam)
        run_cmd(["samtools", "index", str(filtered_bam)])


if __name__ == "__main__":
    main()
