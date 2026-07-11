#!/usr/bin/env python3
"""Align every grouped FASTA file with MAFFT.

Expected input structure:
    /home/hellstrom/Загрузки/grouped_by_germlines/
        v/
            group1.fasta
        d/
            group2.fasta
        vj/
            group3.fasta

Output structure:
    /home/hellstrom/Загрузки/aligned_sequences/
        v/
            group1_aligned.fasta
        d/
            group2_aligned.fasta
        ...

The paths are specified directly below; command-line arguments are not needed.
"""

from __future__ import annotations

import subprocess
from pathlib import Path


# Прямые пути: при переносе проекта достаточно изменить эти три строки.
INPUT_DIR = Path("/home/hellstrom/Загрузки/grouped_by_germlines")
OUTPUT_DIR = Path("/home/hellstrom/Загрузки/aligned_sequences")
MAFFT_BIN = Path("/home/hellstrom/.conda/envs/bio_env/bin/mafft")

OUTPUT_SUFFIX = "_aligned"


def discover_fasta_files(input_dir: Path) -> list[Path]:
    """Return all FASTA files under the input directory."""
    suffixes = {".fasta", ".fa", ".fna", ".ffn", ".faa"}
    files = [
        path
        for path in input_dir.rglob("*")
        if path.is_file() and path.suffix.lower() in suffixes
    ]
    return sorted(files)


def run_mafft(mafft_bin: Path, input_fasta: Path, output_fasta: Path) -> None:
    """Run MAFFT and write the alignment to the output file."""
    # --preservecase не позволяет MAFFT превращать входные A/C/G/T в строчные.
    command = [
        str(mafft_bin),
        "--auto",
        "--quiet",
        "--preservecase",
        str(input_fasta),
    ]
    try:
        with output_fasta.open("w", encoding="utf-8") as output_handle:
            subprocess.run(command, stdout=output_handle, check=True)
    except Exception:
        # Не оставляем пустой или недописанный файл после ошибки MAFFT.
        output_fasta.unlink(missing_ok=True)
        raise


def main() -> None:
    input_dir = INPUT_DIR
    output_dir = OUTPUT_DIR

    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")
    if not input_dir.is_dir():
        raise NotADirectoryError(f"Input path is not a directory: {input_dir}")

    if not MAFFT_BIN.is_file():
        raise FileNotFoundError(
            f"MAFFT not found: {MAFFT_BIN}. Install MAFFT or change MAFFT_BIN "
            "at the beginning of this script."
        )

    fasta_files = discover_fasta_files(input_dir)
    if not fasta_files:
        raise FileNotFoundError(f"No FASTA files found in: {input_dir}")

    output_dir.mkdir(parents=True, exist_ok=True)

    manifest_lines = ["input_fasta\taligned_fasta"]
    for index, fasta_path in enumerate(fasta_files, start=1):
        rel_path = fasta_path.relative_to(input_dir)
        rel_stem = rel_path.stem
        rel_suffix = rel_path.suffix.lower()
        output_path = output_dir / rel_path.parent / f"{rel_stem}{OUTPUT_SUFFIX}{rel_suffix}"
        output_path.parent.mkdir(parents=True, exist_ok=True)

        print(f"[{index}/{len(fasta_files)}] Aligning {rel_path} -> {output_path.relative_to(output_dir)}")
        run_mafft(MAFFT_BIN, fasta_path, output_path)
        manifest_lines.append(f"{rel_path}\t{output_path.relative_to(output_dir)}")

    manifest_path = output_dir / "manifest.tsv"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    print()
    print(f"MAFFT executable: {MAFFT_BIN}")
    print(f"Input directory: {input_dir}")
    print(f"Output directory: {output_dir}")
    print(f"Aligned FASTA files: {len(fasta_files)}")
    print(f"Manifest: {manifest_path}")


if __name__ == "__main__":
    main()
