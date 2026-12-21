#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build consensus peaks and raw count matrix."""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path
from common import Config, read_tsv, run_cmd


def read_intervals(files: list[Path]) -> list[tuple[str, int, int]]:
    intervals = []
    for f in files:
        with f.open("r", encoding="utf-8", errors="ignore") as r:
            for line in r:
                if not line.strip() or line.startswith("#"):
                    continue
                x = line.rstrip("\n").split("\t")
                chrom, start, end = x[0], int(x[1]), int(x[2])
                if chrom in {"chrM", "MT", "M"} or "_" in chrom:
                    continue
                intervals.append((chrom, start, end))
    return intervals


def merge_intervals(intervals: list[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    intervals.sort(key=lambda z: (z[0], z[1], z[2]))
    merged = []
    for chrom, start, end in intervals:
        if not merged or chrom != merged[-1][0] or start > merged[-1][2]:
            merged.append([chrom, start, end])
        else:
            merged[-1][2] = max(merged[-1][2], end)
    return [(a, b, c) for a, b, c in merged]


def write_bed_with_id(intervals: list[tuple[str, int, int]], out_bed: Path) -> None:
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with out_bed.open("w", encoding="utf-8") as w:
        for chrom, start, end in intervals:
            peak_id = f"{chrom}_{start}_{end}"
            w.write(f"{chrom}\t{start}\t{end}\t{peak_id}\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="atac_config.json")
    args = ap.parse_args()
    cfg = Config.load(args.config)
    project = cfg.project
    peak_files = sorted((project / "results/peaks").glob("*/*_peaks.narrowPeak"))
    if not peak_files:
        raise FileNotFoundError("No MACS3 narrowPeak files found under results/peaks/*")

    intervals = merge_intervals(read_intervals(peak_files))
    raw_bed = project / "results/consensus_peaks/consensus_peaks.with_id.raw.bed"
    write_bed_with_id(intervals, raw_bed)

    final_bed = project / "results/consensus_peaks/consensus_peaks.with_id.bed"
    if cfg.blacklist and cfg.blacklist.exists():
        tmp = project / "results/consensus_peaks/consensus_peaks.with_id.noblacklist.bed"
        with tmp.open("w") as out:
            p = subprocess.run(["bedtools", "intersect", "-v", "-a", str(raw_bed), "-b", str(cfg.blacklist)], stdout=out)
        if p.returncode != 0:
            raise RuntimeError("bedtools blacklist filtering failed")
        tmp.replace(final_bed)
    else:
        raw_bed.replace(final_bed)

    samples = read_tsv(project / "data/sample_manifest.tsv")
    bams = [str(project / "results/bam_filtered" / f"{x['sample']}.filtered.bam") for x in samples]
    multicov = project / "results/counts/consensus_peak_counts.bedtools.tsv"
    with multicov.open("w") as out:
        p = subprocess.run(["bedtools", "multicov", "-bams", *bams, "-bed", str(final_bed)], stdout=out)
    if p.returncode != 0:
        raise RuntimeError("bedtools multicov failed")

    matrix = project / "results/counts/consensus_peak_raw_count_matrix.tsv"
    sample_names = [x["sample"] for x in samples]
    with multicov.open("r") as r, matrix.open("w") as w:
        w.write("peak\t" + "\t".join(sample_names) + "\n")
        for line in r:
            x = line.rstrip("\n").split("\t")
            peak_id = x[3]
            counts = x[4:]
            w.write(peak_id + "\t" + "\t".join(counts) + "\n")

    saf = project / "results/consensus_peaks/consensus_peaks.saf"
    with final_bed.open("r") as r, saf.open("w") as w:
        w.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for line in r:
            chrom, start, end, peak = line.rstrip("\n").split("\t")[:4]
            w.write(f"{peak}\t{chrom}\t{int(start)+1}\t{end}\t.\n")

    print(f"Wrote: {final_bed}")
    print(f"Wrote: {matrix}")
    print(f"Wrote optional SAF: {saf}")


if __name__ == "__main__":
    main()
