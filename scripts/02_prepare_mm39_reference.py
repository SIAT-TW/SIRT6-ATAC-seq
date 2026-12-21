#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepare mm39 reference files: bowtie2 index, fasta index, and TSS BED."""
from __future__ import annotations

import argparse
import re
from pathlib import Path
from common import Config, require_files, run_cmd


def gtf_to_tss_bed(gtf: Path, out_bed: Path) -> None:
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    with gtf.open("r", encoding="utf-8", errors="ignore") as f, out_bed.open("w", encoding="utf-8") as w:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.rstrip("\n").split("\t")
            if len(x) < 9 or x[2] != "gene":
                continue
            chrom, start, end, strand, attr = x[0], int(x[3]), int(x[4]), x[6], x[8]
            m = re.search(r'gene_id "([^"]+)"', attr)
            gid = m.group(1) if m else f"{chrom}:{start}-{end}:{strand}"
            if gid in seen:
                continue
            seen.add(gid)
            tss = start - 1 if strand == "+" else end - 1
            w.write(f"{chrom}\t{max(0, tss)}\t{tss + 1}\t{gid}\t0\t{strand}\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="atac_config.json")
    ap.add_argument("--skip-bowtie2-build", action="store_true")
    args = ap.parse_args()
    cfg = Config.load(args.config)
    require_files([cfg.genome_fa, cfg.gtf])

    cfg.bowtie2_index_prefix.parent.mkdir(parents=True, exist_ok=True)
    if not args.skip_bowtie2_build:
        run_cmd(["bowtie2-build", "--threads", "16", str(cfg.genome_fa), str(cfg.bowtie2_index_prefix)], log_file=cfg.project / "results/qc/bowtie2_build_mm39.log")
    run_cmd(["samtools", "faidx", str(cfg.genome_fa)], log_file=cfg.project / "results/qc/samtools_faidx_mm39.log")
    gtf_to_tss_bed(cfg.gtf, cfg.project / "data/annotation/tss.mm39.bed")
    print("Wrote data/annotation/tss.mm39.bed")


if __name__ == "__main__":
    main()
