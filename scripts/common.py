#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Common utilities for the ATAC-seq mm39 Python workflow."""
from __future__ import annotations

import json
import os
import shlex
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Sequence


def project_path(project: Path, *parts: str) -> Path:
    return project.joinpath(*parts)


@dataclass
class Config:
    project: Path
    fastq_dir: Path
    genome_fa: Path
    gtf: Path
    blacklist: Path
    bowtie2_index_prefix: Path
    effective_genome_size: int = 2654621783
    macs3_genome_size: str = "mm"
    threads: int = 8
    mapq: int = 30
    max_insert_size: int = 2000
    trim_quality: int = 20
    trim_length: int = 20

    @staticmethod
    def load(config_json: str | Path) -> "Config":
        p = Path(config_json).resolve()
        x = json.loads(p.read_text(encoding="utf-8"))
        project = Path(x.get("project", p.parent)).resolve()
        def pp(key: str) -> Path:
            v = Path(x[key])
            return v if v.is_absolute() else project / v
        return Config(
            project=project,
            fastq_dir=pp("fastq_dir"),
            genome_fa=pp("genome_fa"),
            gtf=pp("gtf"),
            blacklist=pp("blacklist") if x.get("blacklist") else Path(""),
            bowtie2_index_prefix=pp("bowtie2_index_prefix"),
            effective_genome_size=int(x.get("effective_genome_size", 2654621783)),
            macs3_genome_size=str(x.get("macs3_genome_size", "mm")),
            threads=int(x.get("threads", 8)),
            mapq=int(x.get("mapq", 30)),
            max_insert_size=int(x.get("max_insert_size", 2000)),
            trim_quality=int(x.get("trim_quality", 20)),
            trim_length=int(x.get("trim_length", 20)),
        )


def write_default_config(out_json: Path, project: Path) -> None:
    data = {
        "project": str(project),
        "fastq_dir": "fastq",
        "genome_fa": "data/genome/mm39.fa",
        "gtf": "data/annotation/gencode.vMXX.annotation.gtf",
        "blacklist": "data/blacklist/mm39-blacklist.bed",
        "bowtie2_index_prefix": "data/genome/bowtie2_index/mm39",
        "effective_genome_size": 2654621783,
        "macs3_genome_size": "mm",
        "threads": 8,
        "mapq": 30,
        "max_insert_size": 2000,
        "trim_quality": 20,
        "trim_length": 20
    }
    out_json.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")


def ensure_dirs(project: Path, dirs: Iterable[str]) -> None:
    for d in dirs:
        (project / d).mkdir(parents=True, exist_ok=True)


def run_cmd(cmd: Sequence[str], log_file: Path | None = None, cwd: Path | None = None) -> None:
    """Run a command without shell expansion. Good for reproducibility."""
    msg = " ".join(shlex.quote(str(c)) for c in cmd)
    print(f"[run] {msg}")
    if log_file:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        with log_file.open("w", encoding="utf-8") as log:
            log.write(msg + "\n\n")
            proc = subprocess.run(cmd, cwd=cwd, stdout=log, stderr=subprocess.STDOUT, text=True)
    else:
        proc = subprocess.run(cmd, cwd=cwd, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed with exit code {proc.returncode}: {msg}")


def run_pipeline(cmd1: Sequence[str], cmd2: Sequence[str], log_file: Path | None = None, cwd: Path | None = None) -> None:
    """Run cmd1 | cmd2 without shell=True."""
    msg = " ".join(shlex.quote(str(c)) for c in cmd1) + " | " + " ".join(shlex.quote(str(c)) for c in cmd2)
    print(f"[pipe] {msg}")
    log_handle = None
    if log_file:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        log_handle = log_file.open("w", encoding="utf-8")
        log_handle.write(msg + "\n\n")
    p1 = subprocess.Popen(cmd1, cwd=cwd, stdout=subprocess.PIPE, stderr=log_handle or subprocess.PIPE, text=False)
    p2 = subprocess.Popen(cmd2, cwd=cwd, stdin=p1.stdout, stdout=log_handle or subprocess.PIPE, stderr=log_handle or subprocess.PIPE, text=False)
    assert p1.stdout is not None
    p1.stdout.close()
    p2.communicate()
    p1.wait()
    if log_handle:
        log_handle.close()
    if p1.returncode != 0 or p2.returncode != 0:
        raise RuntimeError(f"Pipeline failed: {msg}")


def read_tsv(path: Path) -> List[dict]:
    lines = path.read_text(encoding="utf-8").strip().splitlines()
    header = lines[0].split("\t")
    out = []
    for line in lines[1:]:
        fields = line.split("\t")
        out.append(dict(zip(header, fields)))
    return out


def require_files(paths: Iterable[Path]) -> None:
    missing = [str(p) for p in paths if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing required file(s):\n" + "\n".join(missing))
