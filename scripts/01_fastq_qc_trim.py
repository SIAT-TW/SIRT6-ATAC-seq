#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""FASTQ quality control and adapter trimming."""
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
    manifest = project / "data/sample_manifest.tsv"
    samples = read_tsv(manifest)

    raw_fastqs = []
    for x in samples:
        raw_fastqs += [x["R1"], x["R2"]]

    run_cmd(["fastqc", "-t", str(cfg.threads), "-o", str(project / "results/fastqc_raw"), *raw_fastqs])
    run_cmd(["multiqc", str(project / "results/fastqc_raw"), "-o", str(project / "results/multiqc_raw"), "-n", "multiqc_raw_fastq.html"])

    for x in samples:
        run_cmd([
            "trim_galore", "--paired", "--quality", str(cfg.trim_quality), "--length", str(cfg.trim_length),
            "--cores", str(max(1, cfg.threads // 2)), "--fastqc", "--output_dir", str(project / "results/trim_galore"),
            x["R1"], x["R2"]
        ], log_file=project / "results/trim_galore" / f"{x['sample']}.trim_galore.log")

    run_cmd(["multiqc", str(project / "results/trim_galore"), "-o", str(project / "results/trim_galore"), "-n", "multiqc_trimmed_fastq.html"])


if __name__ == "__main__":
    main()
