#!/usr/bin/env python3

import argparse
import os
import pandas as pd
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple
from pysradb import SRAweb
from csv import DictWriter
from shutil import rmtree

datasetToSRP = {"pancreatic-endocrinogenesis": "SRP200419"}


def run(cmd: list[str], cwd=None) -> None:
    print("+ " + " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, cwd=cwd)


def get_sra_metadata(project_accession: str) -> pd.DataFrame:
    db = SRAweb()
    df = db.sra_metadata(project_accession, detailed=True)
    return df


def download_srr_to_fastqs(
    acc: str, out_dir: Path, sra_cache: Path, threads: int
) -> Tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    sra_cache.mkdir(parents=True, exist_ok=True)

    run(
        [
            "prefetch",
            acc,
            "--output-directory",
            str(sra_cache),
            "--max-size",
            "0",
        ]
    )

    run(
        [
            "fasterq-dump",
            acc,
            "--split-files",
            "--threads",
            str(threads),
            "--outdir",
            str(out_dir),
            "--temp",
            str(out_dir / "tmp"),
        ],
        str(sra_cache),
    )

    r1 = out_dir / f"{acc}_1.fastq"
    r2 = out_dir / f"{acc}_2.fastq"
    if not (r1.exists() and r2.exists()):
        raise RuntimeError(f"Expected R1.fastq and R2.fastq in {out_dir}")

    run(["pigz", "-f", str(r1)])
    run(["pigz", "-f", str(r2)])

    tmp = out_dir / "tmp"
    if tmp.exists():
        rmtree(tmp, ignore_errors=True)

    (r1.with_suffix(".fastq.gz")).rename(out_dir / "R1.fastq.gz")
    (r2.with_suffix(".fastq.gz")).rename(out_dir / "R2.fastq.gz")

    return (out_dir / "R1.fastq.gz", out_dir / "R2.fastq.gz")


def run_pancreas_download(
    out_dir: Path,
    name: str,
    threads: int,
    download: bool = True,
) -> None:
    fastq_root = out_dir / f"{name}.fastqs"
    sra_cache = out_dir / "_sra_cache"

    fastq_root.mkdir(parents=True, exist_ok=True)

    df = get_sra_metadata(datasetToSRP["pancreatic-endocrinogenesis"])
    df.to_csv(out_dir / f"{name}_sra_metadata.csv", index=False)

    manifest_rows: List[Dict[str, str]] = []
    for _, row in df.iterrows():
        acc = row["run_accession"]
        timepoint = row["source_name"]

        sample_dir = fastq_root / acc

        r1 = sample_dir / "R1.fastq.gz"
        r2 = sample_dir / "R2.fastq.gz"

        if download and not (r1.exists() and r2.exists()):
            rr1, rr2 = download_srr_to_fastqs(acc, sample_dir, sra_cache, threads)
            r1, r2 = rr1, rr2

        manifest_rows.append(
            {
                "accession": acc,
                "tech": "10XV2",
                "read1": str(r1),
                "read2": str(r2),
                "timepoint": timepoint,
            }
        )

    manifest_path = out_dir / f"{name}.manifest.tsv"
    fieldnames = ["accession", "tech", "read1", "read2", "timepoint"]
    with manifest_path.open("w", newline="") as f:
        w = DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(manifest_rows)

    return


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output_dir",
        type=Path,
        help="output directory to store data files.",
        default=os.getcwd(),
    )
    parser.add_argument("--name", type=str, help="name of dataset", required=True)
    parser.add_argument("--threads", type=int, help="number of threads", default=4)
    parser.add_argument(
        "--download",
        help="download dataset",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    args = parser.parse_args()

    if args.name == "panc-endo":
        run_pancreas_download(
            args.output_dir,
            args.name,
            args.threads,
            args.download,
        )


if __name__ == "__main__":
    main()
