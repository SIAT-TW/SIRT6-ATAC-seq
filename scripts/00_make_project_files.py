#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create project folders, metadata.tsv, sample_manifest.tsv, and atac_config.json."""
from __future__ import annotations

import argparse
from pathlib import Path
from common import ensure_dirs, write_default_config

SAMPLES = [
    ("8-1", "8", "WT", "normal"), ("8-2", "8", "WT", "normal"), ("8-3", "8", "WT", "normal"),
    ("8N-1", "8N", "WT", "stress"), ("8N-2", "8N", "WT", "stress"), ("8N-3", "8N", "WT", "stress"),
    ("9-1", "9", "KO", "normal"), ("9-2", "9", "KO", "normal"), ("9-3", "9", "KO", "normal"),
    ("9N-1", "9N", "KO", "stress"), ("9N-2", "9N", "KO", "stress"), ("9N-3", "9N", "KO", "stress"),
]

DIRS = [
    "fastq", "data/genome/bowtie2_index", "data/annotation", "data/blacklist",
    "results/fastqc_raw", "results/multiqc_raw", "results/trim_galore", "results/bam",
    "results/bam_filtered", "results/qc/md5", "results/qc/bowtie2", "results/qc/bam",
    "results/qc/bam_flagstat", "results/qc/insert_size", "results/qc/fragment_size",
    "results/bigwig", "results/peaks", "results/consensus_peaks", "results/counts",
    "results/deseq2", "results/figure1", "results/figure2", "results/figure3",
    "results/figure4", "results/figure5", "results/merged_bam", "results/bigwig_group",
    "scripts_python", "scripts_R"
]


def find_pair(fastq_dir: Path, sample: str, r1_suffix: str, r2_suffix: str) -> tuple[Path, Path]:
    r1 = fastq_dir / f"{sample}{r1_suffix}"
    r2 = fastq_dir / f"{sample}{r2_suffix}"
    if not r1.exists() or not r2.exists():
        # fallback: allow common alternative patterns
        r1s = sorted(fastq_dir.glob(f"{sample}*R1*.fastq.gz")) + sorted(fastq_dir.glob(f"{sample}*R1*.fq.gz"))
        r2s = sorted(fastq_dir.glob(f"{sample}*R2*.fastq.gz")) + sorted(fastq_dir.glob(f"{sample}*R2*.fq.gz"))
        if len(r1s) == 1 and len(r2s) == 1:
            return r1s[0], r2s[0]
        raise FileNotFoundError(f"Cannot uniquely find paired FASTQ files for {sample}")
    return r1, r2


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", default=".", help="ATAC project root")
    ap.add_argument("--fastq-dir", default="fastq", help="FASTQ folder relative to project")
    ap.add_argument("--r1-suffix", default="_R1_001.fastq.gz")
    ap.add_argument("--r2-suffix", default="_R2_001.fastq.gz")
    args = ap.parse_args()

    project = Path(args.project).resolve()
    fastq_dir = project / args.fastq_dir
    ensure_dirs(project, DIRS)

    meta = project / "data/metadata.tsv"
    with meta.open("w", encoding="utf-8") as w:
        w.write("sample\tgroup\tgenotype\tstress\n")
        for row in SAMPLES:
            w.write("\t".join(row) + "\n")

    manifest = project / "data/sample_manifest.tsv"
    with manifest.open("w", encoding="utf-8") as w:
        w.write("sample\tR1\tR2\n")
        for sample, *_ in SAMPLES:
            r1, r2 = find_pair(fastq_dir, sample, args.r1_suffix, args.r2_suffix)
            w.write(f"{sample}\t{r1}\t{r2}\n")

    cfg = project / "atac_config.json"
    if not cfg.exists():
        write_default_config(cfg, project)

    print(f"Wrote: {meta}")
    print(f"Wrote: {manifest}")
    print(f"Wrote: {cfg}")
    print("Edit atac_config.json before running reference preparation and alignment.")


if __name__ == "__main__":
    main()
