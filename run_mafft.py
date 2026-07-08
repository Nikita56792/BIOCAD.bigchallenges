#!/usr/bin/env python3
"""
Small MAFFT runner for the EDU data directory.

Examples:
  python EDU/run_mafft.py \
    --input EDU/data/IMGT_V-QUEST_reference_directory/Bos_taurus/IG/IGHD.fasta \
    --output EDU/results/Bos_taurus_IGHD.aligned.fasta

  python EDU/run_mafft.py --input input.fasta --output aligned.fasta --mode globalpair
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:]
                chunks = []
            else:
                chunks.append(line)

    if header is not None:
        records.append((header, "".join(chunks)))

    return records


def build_mafft_command(args: argparse.Namespace) -> list[str]:
    mafft_args = ["mafft"]

    if args.mode == "auto":
        mafft_args.append("--auto")
    elif args.mode == "globalpair":
        mafft_args.extend(["--globalpair", "--maxiterate", str(args.maxiterate)])
    elif args.mode == "localpair":
        mafft_args.extend(["--localpair", "--maxiterate", str(args.maxiterate)])

    if args.threads is not None:
        mafft_args.extend(["--thread", str(args.threads)])

    mafft_args.append(str(args.input))

    if args.conda_env:
        return ["conda", "run", "-n", args.conda_env, *mafft_args]

    return mafft_args


def run_mafft(args: argparse.Namespace) -> None:
    if not args.input.exists():
        raise FileNotFoundError(f"Input FASTA not found: {args.input}")

    if args.conda_env is None and shutil.which("mafft") is None:
        raise RuntimeError(
            "MAFFT is not available in PATH. Use --conda-env bv2026_msa "
            "or activate an environment with MAFFT."
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    command = build_mafft_command(args)

    with args.output.open("w") as aligned_fasta:
        completed = subprocess.run(
            command,
            stdout=aligned_fasta,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )

    if completed.returncode != 0:
        args.output.unlink(missing_ok=True)
        raise RuntimeError(
            "MAFFT failed with exit code "
            f"{completed.returncode}.\nCommand: {' '.join(command)}\n"
            f"MAFFT stderr:\n{completed.stderr}"
        )


def print_alignment_summary(input_path: Path, output_path: Path) -> None:
    input_records = parse_fasta(input_path)
    output_records = parse_fasta(output_path)
    aligned_lengths = sorted({len(seq) for _, seq in output_records})

    print(f"Input:  {input_path}")
    print(f"Output: {output_path}")
    print(f"Sequences before alignment: {len(input_records)}")
    print(f"Sequences after alignment:  {len(output_records)}")

    if aligned_lengths:
        print(f"Aligned sequence length(s): {aligned_lengths}")
    else:
        print("Aligned sequence length(s): []")

    if len(aligned_lengths) == 1:
        print("Status: OK, all aligned sequences have the same length.")
    else:
        print("Status: WARNING, aligned sequences do not have one common length.")


def make_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run MAFFT multiple sequence alignment and validate the FASTA output."
    )
    parser.add_argument(
        "--input",
        type=Path,
        required=True,
        help="Input FASTA file with two or more sequences.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output aligned FASTA file.",
    )
    parser.add_argument(
        "--conda-env",
        default="bv2026_msa",
        help="Conda environment used to run MAFFT. Use '' to run mafft from PATH.",
    )
    parser.add_argument(
        "--mode",
        choices=["auto", "globalpair", "localpair"],
        default="auto",
        help=(
            "MAFFT strategy. auto is the usual first choice; globalpair is stricter "
            "for globally similar sequences; localpair is better for local similarity."
        ),
    )
    parser.add_argument(
        "--maxiterate",
        type=int,
        default=1000,
        help="Iterative refinement count for globalpair/localpair modes.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help="Number of MAFFT threads. Omit to let MAFFT choose its default.",
    )
    return parser


def main() -> int:
    parser = make_arg_parser()
    args = parser.parse_args()

    if args.conda_env == "":
        args.conda_env = None

    try:
        run_mafft(args)
        print_alignment_summary(args.input, args.output)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
