#!/usr/bin/env python3
"""
Production-oriented sequence similarity pipeline for EDU data.

Pipeline:
  FASTA/TSV sequences
    -> normalize and deduplicate
    -> optional DNA -> protein translation
    -> MAFFT multiple sequence alignment
    -> pairwise distances on aligned columns
    -> dense Prim minimum spanning tree
    -> TSV/JSON reports and PNG visualizations

Examples:
  conda run -n bv2026_msa python EDU/immune_pipeline.py \
    --input-fasta EDU/data/IMGT_V-QUEST_reference_directory/Bos_taurus/IG/IGHD.fasta \
    --output-dir EDU/results/pipeline_bos_ighd \
    --prefix bos_ighd \
    --mafft-mode globalpair \
    --pics

  conda run -n bv2026_msa python EDU/immune_pipeline.py \
    --input-tsv EDU/data/BCR_data.tsv \
    --tsv-sequence-column sequence_vdj \
    --where locus=IGH \
    --limit 200 \
    --output-dir EDU/results/pipeline_bcr_igh \
    --prefix bcr_igh \
    --mafft-mode auto \
    --pics
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable

try:
    import numpy as np
except Exception:  # pragma: no cover - fallback for minimal Python envs
    np = None


DNA_ALPHABET = set("ACGTRYSWKMBDHVN-")
AA_ALPHABET = set("ARNDCQEGHILKMFPSTWYVBZX*-")

STANDARD_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


@dataclass
class SequenceRecord:
    record_id: str
    sequence: str
    description: str = ""
    count: int = 1
    source_ids: list[str] = field(default_factory=list)
    metadata: dict[str, str] = field(default_factory=dict)


@dataclass
class PipelineStats:
    input_records: int = 0
    kept_records: int = 0
    dropped_empty: int = 0
    dropped_invalid: int = 0
    dropped_post_translation: int = 0
    deduplicated_records: int = 0
    aligned_length: int | None = None
    mst_edges: int = 0
    mst_total_distance: float = 0.0


def sanitize_id(value: str, fallback: str) -> str:
    cleaned = re.sub(r"\s+", "_", value.strip())
    cleaned = re.sub(r"[^A-Za-z0-9_.:|*+=,@/-]", "_", cleaned)
    return cleaned or fallback


def imgt_short_name(header: str) -> str:
    parts = header.split("|")
    if len(parts) >= 2 and parts[1].strip():
        return parts[1].strip()
    return header.split()[0] if header.split() else header


def normalize_sequence(raw: str, alphabet: str) -> str:
    seq = re.sub(r"\s+", "", str(raw)).upper().replace("U", "T")
    seq = seq.replace(".", "-")
    if alphabet == "dna":
        return seq
    if alphabet == "aa":
        return seq
    # Auto keeps the sequence as upper-case; validation determines the alphabet later.
    return seq


def validate_sequence(seq: str, alphabet: str) -> bool:
    if not seq:
        return False
    if alphabet == "dna":
        return set(seq) <= DNA_ALPHABET
    if alphabet == "aa":
        return set(seq) <= AA_ALPHABET
    return set(seq) <= DNA_ALPHABET or set(seq) <= AA_ALPHABET


def read_fasta(path: Path, alphabet: str, stats: PipelineStats) -> list[SequenceRecord]:
    records: list[SequenceRecord] = []
    header: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        nonlocal header, chunks
        if header is None:
            return
        stats.input_records += 1
        seq = normalize_sequence("".join(chunks), alphabet).replace("-", "")
        if not seq:
            stats.dropped_empty += 1
        elif not validate_sequence(seq, alphabet):
            stats.dropped_invalid += 1
        else:
            short_id = sanitize_id(imgt_short_name(header), f"seq_{stats.input_records}")
            records.append(
                SequenceRecord(
                    record_id=short_id,
                    sequence=seq,
                    description=header,
                    source_ids=[header],
                )
            )
        header = None
        chunks = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:]
                chunks = []
            else:
                chunks.append(line)
    flush()

    stats.kept_records = len(records)
    return records


def parse_where_filters(items: list[str]) -> list[tuple[str, str]]:
    filters: list[tuple[str, str]] = []
    for item in items:
        if "=" not in item:
            raise ValueError(f"Filter must use KEY=VALUE syntax: {item}")
        key, value = item.split("=", 1)
        filters.append((key.strip(), value.strip()))
    return filters


def row_matches_filters(row: dict[str, str], filters: list[tuple[str, str]]) -> bool:
    for key, expected in filters:
        if str(row.get(key, "")) != expected:
            return False
    return True


def read_tsv(
    path: Path,
    sequence_column: str,
    id_column: str,
    metadata_columns: list[str],
    filters: list[tuple[str, str]],
    productive_only: bool,
    limit: int | None,
    alphabet: str,
    stats: PipelineStats,
) -> list[SequenceRecord]:
    records: list[SequenceRecord] = []

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"TSV has no header: {path}")
        missing = [c for c in [sequence_column, id_column] if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"Missing TSV columns {missing}; available columns: {reader.fieldnames}")

        for row_index, row in enumerate(reader, start=1):
            stats.input_records += 1
            if productive_only and str(row.get("productive", "")).lower() != "true":
                continue
            if filters and not row_matches_filters(row, filters):
                continue

            seq = normalize_sequence(row.get(sequence_column, ""), alphabet).replace("-", "")
            if not seq or seq.upper() in {"NA", "NAN"}:
                stats.dropped_empty += 1
                continue
            if not validate_sequence(seq, alphabet):
                stats.dropped_invalid += 1
                continue

            if limit is not None and len(records) >= limit:
                break

            raw_id = row.get(id_column, "") or f"row_{row_index}"
            rec = SequenceRecord(
                record_id=sanitize_id(raw_id, f"row_{row_index}"),
                sequence=seq,
                description=raw_id,
                source_ids=[raw_id],
                metadata={col: row.get(col, "") for col in metadata_columns if col in row},
            )
            records.append(rec)

    stats.kept_records = len(records)
    return records


def deduplicate(records: list[SequenceRecord], stats: PipelineStats) -> list[SequenceRecord]:
    by_sequence: dict[str, SequenceRecord] = {}
    for rec in records:
        existing = by_sequence.get(rec.sequence)
        if existing is None:
            by_sequence[rec.sequence] = SequenceRecord(
                record_id=rec.record_id,
                sequence=rec.sequence,
                description=rec.description,
                count=rec.count,
                source_ids=list(rec.source_ids),
                metadata=dict(rec.metadata),
            )
            continue
        existing.count += rec.count
        existing.source_ids.extend(rec.source_ids)

    deduped = list(by_sequence.values())
    stats.deduplicated_records = len(deduped)
    return deduped


def translate_dna(seq: str, frame: int) -> str:
    coding = seq[frame:]
    aa: list[str] = []
    for pos in range(0, len(coding) - 2, 3):
        codon = coding[pos : pos + 3]
        aa.append(STANDARD_CODON_TABLE.get(codon, "X"))
    return "".join(aa)


def translate_records(records: list[SequenceRecord], frame: int, stats: PipelineStats) -> list[SequenceRecord]:
    translated: list[SequenceRecord] = []
    for rec in records:
        aa = translate_dna(rec.sequence, frame)
        if not aa:
            # Sequence shorter than frame + one codon translates to "".
            stats.dropped_post_translation += 1
            continue
        translated.append(
            SequenceRecord(
                record_id=rec.record_id,
                sequence=aa,
                description=rec.description,
                count=rec.count,
                source_ids=list(rec.source_ids),
                metadata={**rec.metadata, "translated_frame": str(frame)},
            )
        )
    return translated


def wrap_sequence(seq: str, width: int = 80) -> Iterable[str]:
    for start in range(0, len(seq), width):
        yield seq[start : start + width]


def uniquify_record_ids(records: list[SequenceRecord]) -> None:
    """Sanitize and de-duplicate record IDs in place.

    Must run before writing *any* per-record output (cleaned FASTA, records
    TSV) so the FASTA header IDs that flow through MAFFT into the aligned
    FASTA, MST, and nodes outputs always agree with records.tsv.
    """
    seen: dict[str, int] = {}
    for rec in records:
        base_id = sanitize_id(rec.record_id, "seq")
        seen[base_id] = seen.get(base_id, 0) + 1
        rec.record_id = base_id if seen[base_id] == 1 else f"{base_id}_{seen[base_id]}"


def write_fasta(path: Path, records: list[SequenceRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for rec in records:
            description = f" count={rec.count}" if rec.count > 1 else ""
            handle.write(f">{rec.record_id}{description}\n")
            for line in wrap_sequence(rec.sequence):
                handle.write(f"{line}\n")


def write_records_tsv(path: Path, records: list[SequenceRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    metadata_keys = sorted({key for rec in records for key in rec.metadata})
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["record_id", "count", "length", "source_ids", *metadata_keys])
        for rec in records:
            writer.writerow(
                [
                    rec.record_id,
                    rec.count,
                    len(rec.sequence),
                    ";".join(rec.source_ids[:20]),
                    *[rec.metadata.get(key, "") for key in metadata_keys],
                ]
            )


def read_reference_fasta(path: Path, alphabet: str) -> list[SequenceRecord]:
    stats = PipelineStats()
    records = read_fasta(path, alphabet=alphabet, stats=stats)
    if not records:
        raise ValueError(f"Reference FASTA has no valid records: {path}")
    return records


def best_reference_hits(
    records: list[SequenceRecord],
    references: list[SequenceRecord],
    mode: str,
) -> list[dict[str, str]]:
    from Bio.Align import PairwiseAligner

    aligner = PairwiseAligner()
    aligner.mode = mode
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -0.5

    hits: list[dict[str, str]] = []
    for rec in records:
        best: dict[str, str] | None = None
        best_score = -math.inf

        for ref in references:
            alignments = aligner.align(ref.sequence, rec.sequence)
            if len(alignments) == 0:
                continue
            alignment = alignments[0]
            score = float(alignment.score)
            if score <= best_score:
                continue

            ref_aligned_blocks, query_aligned_blocks = alignment.aligned
            matches = 0
            aligned_columns = 0
            ref_covered = 0
            query_covered = 0
            for (ref_start, ref_end), (query_start, query_end) in zip(
                ref_aligned_blocks,
                query_aligned_blocks,
            ):
                ref_slice = ref.sequence[ref_start:ref_end]
                query_slice = rec.sequence[query_start:query_end]
                block_len = min(len(ref_slice), len(query_slice))
                matches += sum(
                    ref_slice[index] == query_slice[index]
                    for index in range(block_len)
                )
                aligned_columns += block_len
                ref_covered += ref_end - ref_start
                query_covered += query_end - query_start

            identity = matches / aligned_columns if aligned_columns else 0.0
            best_score = score
            best = {
                "record_id": rec.record_id,
                "best_reference_id": ref.record_id,
                "score": f"{score:.3f}",
                "identity": f"{identity:.6f}",
                "aligned_columns": str(aligned_columns),
                "query_coverage": f"{query_covered / len(rec.sequence):.6f}" if rec.sequence else "0",
                "reference_coverage": f"{ref_covered / len(ref.sequence):.6f}" if ref.sequence else "0",
            }

        if best is None:
            best = {
                "record_id": rec.record_id,
                "best_reference_id": "",
                "score": "",
                "identity": "0",
                "aligned_columns": "0",
                "query_coverage": "0",
                "reference_coverage": "0",
            }
        hits.append(best)

    return hits


def write_reference_hits_tsv(path: Path, hits: list[dict[str, str]]) -> None:
    fieldnames = [
        "record_id",
        "best_reference_id",
        "score",
        "identity",
        "aligned_columns",
        "query_coverage",
        "reference_coverage",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(hits)


def build_mafft_command(
    mafft_binary: str,
    input_path: Path,
    mode: str,
    maxiterate: int,
    threads: int | None,
    conda_env: str | None,
) -> list[str]:
    mafft_args = [mafft_binary]
    if mode == "auto":
        mafft_args.append("--auto")
    elif mode == "globalpair":
        mafft_args.extend(["--globalpair", "--maxiterate", str(maxiterate)])
    elif mode == "localpair":
        mafft_args.extend(["--localpair", "--maxiterate", str(maxiterate)])
    elif mode == "fast":
        mafft_args.extend(["--retree", "2", "--maxiterate", "0"])
    else:
        raise ValueError(f"Unsupported MAFFT mode: {mode}")

    if threads is not None:
        mafft_args.extend(["--thread", str(threads)])
    mafft_args.append(str(input_path))

    if conda_env:
        return ["conda", "run", "-n", conda_env, *mafft_args]
    return mafft_args


MAFFT_STEP_RE = re.compile(r"STEP\s+(\d+)\s*/\s*(\d+)")


def run_mafft(
    input_path: Path,
    output_path: Path,
    mode: str,
    maxiterate: int,
    threads: int | None,
    conda_env: str | None,
    mafft_binary: str,
) -> str:
    if conda_env is None and shutil.which(mafft_binary) is None:
        raise RuntimeError("MAFFT is not available in PATH; pass --conda-env bv2026_msa.")

    command = build_mafft_command(mafft_binary, input_path, mode, maxiterate, threads, conda_env)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Stream MAFFT stderr live so the GUI can show per-step progress (MAFFT
    # can dominate wall time on large TSV inputs). MAFFT writes the alignment
    # to stdout (captured to file) and "STEP n / m" progress to stderr.
    stderr_lines: list[str] = []
    last_reported = -1.0
    with output_path.open("w") as aligned:
        process = subprocess.Popen(
            command,
            stdout=aligned,
            stderr=subprocess.PIPE,
            text=True,
            bufsize=1,
        )
        assert process.stderr is not None
        for raw_line in process.stderr:
            stderr_lines.append(raw_line)
            match = MAFFT_STEP_RE.search(raw_line)
            if match:
                done = int(match.group(1))
                total = max(1, int(match.group(2)))
                fraction = done / total
                # Throttle to ~1% increments to avoid flooding the log.
                if fraction - last_reported >= 0.01 or done >= total:
                    last_reported = fraction
                    print(f"[progress] mafft {done}/{total} ({fraction * 100:.1f}%)", flush=True)
        returncode = process.wait()

    stderr_text = "".join(stderr_lines)
    if returncode != 0:
        output_path.unlink(missing_ok=True)
        raise RuntimeError(
            f"MAFFT failed with exit code {returncode}.\n"
            f"Command: {' '.join(command)}\n{stderr_text}"
        )
    return stderr_text


def read_aligned_fasta(path: Path) -> list[SequenceRecord]:
    records: list[SequenceRecord] = []
    header: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        nonlocal header, chunks
        if header is None:
            return
        seq = normalize_sequence("".join(chunks), "auto")
        count_match = re.search(r"(?:^|\s)count=(\d+)(?:\s|$)", header)
        count = int(count_match.group(1)) if count_match else 1
        records.append(
            SequenceRecord(
                record_id=sanitize_id(header.split()[0], f"seq_{len(records) + 1}"),
                sequence=seq,
                description=header,
                count=count,
                source_ids=[header],
            )
        )
        header = None
        chunks = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:]
            else:
                chunks.append(line)
    flush()
    return records


def assert_aligned(records: list[SequenceRecord]) -> int:
    if len(records) < 2:
        raise ValueError("Need at least two sequences.")
    lengths = {len(rec.sequence) for rec in records}
    if len(lengths) != 1:
        raise ValueError(f"Sequences are not aligned; lengths found: {sorted(lengths)}")
    return next(iter(lengths))


def sequence_distance(seq_a: str, seq_b: str, gap_policy: str, normalize: bool) -> float:
    if len(seq_a) != len(seq_b):
        raise ValueError("Distance requires aligned sequences of equal length.")

    comparable = 0
    distance = 0
    for char_a, char_b in zip(seq_a, seq_b):
        if gap_policy == "ignore-pairwise" and (char_a == "-" or char_b == "-"):
            continue
        if gap_policy == "ignore-double-gap" and char_a == "-" and char_b == "-":
            continue
        comparable += 1
        if char_a != char_b:
            distance += 1

    if not normalize:
        return float(distance)
    if comparable == 0:
        return 0.0
    return distance / comparable


def dense_prim_mst(
    records: list[SequenceRecord],
    gap_policy: str,
    normalize_distances: bool,
    start_index: int = 0,
) -> list[tuple[str, str, float]]:
    n = len(records)
    if n < 2:
        return []

    in_tree = [False] * n
    best_cost = [math.inf] * n
    best_parent = [-1] * n
    best_cost[start_index] = 0.0
    mst: list[tuple[str, str, float]] = []

    for _ in range(n):
        node = -1
        node_cost = math.inf
        for index in range(n):
            if not in_tree[index] and best_cost[index] < node_cost:
                node = index
                node_cost = best_cost[index]
        if node == -1:
            raise ValueError("Could not build MST; graph is disconnected.")

        in_tree[node] = True
        if best_parent[node] != -1:
            mst.append((records[best_parent[node]].record_id, records[node].record_id, best_cost[node]))

        node_seq = records[node].sequence
        for other in range(n):
            if in_tree[other]:
                continue
            cost = sequence_distance(
                node_seq,
                records[other].sequence,
                gap_policy=gap_policy,
                normalize=normalize_distances,
            )
            if cost < best_cost[other]:
                best_cost[other] = cost
                best_parent[other] = node

    return mst


def encode_sequences(records: list[SequenceRecord]):
    return np.array([list(rec.sequence.encode("ascii")) for rec in records], dtype=np.uint8)


def row_distances(encoded, row, gap_policy: str, normalize_distances: bool):
    """Vectorized distance from one encoded row to every row in `encoded`."""
    gap = np.uint8(ord("-"))
    if gap_policy == "ignore-pairwise":
        valid = (encoded != gap) & (row != gap)
        mismatches = (encoded != row) & valid
        distances = mismatches.sum(axis=1, dtype=np.float64)
        if normalize_distances:
            comparable = valid.sum(axis=1, dtype=np.float64)
            distances = np.divide(distances, comparable, out=np.zeros_like(distances), where=comparable > 0)
    elif gap_policy == "ignore-double-gap":
        valid = ~((encoded == gap) & (row == gap))
        mismatches = (encoded != row) & valid
        distances = mismatches.sum(axis=1, dtype=np.float64)
        if normalize_distances:
            comparable = valid.sum(axis=1, dtype=np.float64)
            distances = np.divide(distances, comparable, out=np.zeros_like(distances), where=comparable > 0)
    else:
        mismatches = encoded != row
        distances = mismatches.sum(axis=1, dtype=np.float64)
        if normalize_distances:
            distances = distances / encoded.shape[1]
    return distances


def vectorized_prim_mst(
    records: list[SequenceRecord],
    gap_policy: str,
    normalize_distances: bool,
    start_index: int = 0,
    progress_callback: Callable[[int, int], None] | None = None,
) -> list[tuple[str, str, float]]:
    if np is None:
        return dense_prim_mst(records, gap_policy, normalize_distances, start_index)

    n = len(records)
    if n < 2:
        return []

    encoded = encode_sequences(records)
    in_tree = np.zeros(n, dtype=bool)
    best_cost = np.full(n, np.inf, dtype=np.float64)
    best_parent = np.full(n, -1, dtype=np.int32)
    best_cost[start_index] = 0.0
    mst: list[tuple[str, str, float]] = []

    progress_every = max(1, n // 40)

    for step in range(n):
        masked = np.where(in_tree, np.inf, best_cost)
        node = int(np.argmin(masked))
        if not np.isfinite(masked[node]):
            raise ValueError("Could not build MST; graph is disconnected.")

        in_tree[node] = True
        if best_parent[node] != -1:
            mst.append((records[int(best_parent[node])].record_id, records[node].record_id, float(best_cost[node])))

        distances = row_distances(encoded, encoded[node], gap_policy, normalize_distances)

        update_mask = (~in_tree) & (distances < best_cost)
        best_cost[update_mask] = distances[update_mask]
        best_parent[update_mask] = node

        if progress_callback is not None and (step % progress_every == 0 or step + 1 == n):
            progress_callback(step + 1, n)

    return mst


def prim_mst(
    records: list[SequenceRecord],
    gap_policy: str,
    normalize_distances: bool,
) -> list[tuple[str, str, float]]:
    if np is None:
        return dense_prim_mst(records, gap_policy, normalize_distances)

    def report(done: int, total: int) -> None:
        percent = 100.0 * done / total
        print(f"[progress] mst {done}/{total} ({percent:.1f}%)", flush=True)

    return vectorized_prim_mst(records, gap_policy, normalize_distances, progress_callback=report)


def write_mst_tsv(path: Path, mst: list[tuple[str, str, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["from", "to", "distance"])
        for node_from, node_to, distance in mst:
            writer.writerow([node_from, node_to, format_distance(distance)])


def write_nodes_tsv(path: Path, records: list[SequenceRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["record_id", "count", "aligned_length", "gap_count", "ungapped_length"])
        for rec in records:
            writer.writerow(
                [
                    rec.record_id,
                    rec.count,
                    len(rec.sequence),
                    rec.sequence.count("-"),
                    len(rec.sequence.replace("-", "")),
                ]
            )


def format_distance(value: float) -> str:
    if abs(value - round(value)) < 1e-9:
        return str(int(round(value)))
    return f"{value:.8g}"


def dense_distance_matrix(
    records: list[SequenceRecord],
    gap_policy: str,
    normalize_distances: bool,
) -> list[list[float]]:
    matrix: list[list[float]] = []
    for left in records:
        row: list[float] = []
        for right in records:
            row.append(sequence_distance(left.sequence, right.sequence, gap_policy, normalize_distances))
        matrix.append(row)
    return matrix


def vectorized_distance_matrix(
    records: list[SequenceRecord],
    gap_policy: str,
    normalize_distances: bool,
) -> list[list[float]]:
    encoded = encode_sequences(records)
    matrix = np.empty((len(records), len(records)), dtype=np.float64)
    for index in range(len(records)):
        matrix[index] = row_distances(encoded, encoded[index], gap_policy, normalize_distances)
    return matrix.tolist()


def compute_distance_matrix(
    records: list[SequenceRecord],
    gap_policy: str,
    normalize_distances: bool,
) -> list[list[float]]:
    if np is not None and len(records) >= 2:
        return vectorized_distance_matrix(records, gap_policy, normalize_distances)
    return dense_distance_matrix(records, gap_policy, normalize_distances)


def write_distance_matrix_tsv(path: Path, records: list[SequenceRecord], matrix: list[list[float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["record_id", *[rec.record_id for rec in records]])
        for rec, row in zip(records, matrix):
            writer.writerow([rec.record_id, *[format_distance(value) for value in row]])


def plot_mst_png(path: Path, mst: list[tuple[str, str, float]], records: list[SequenceRecord]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import networkx as nx

    graph = nx.Graph()
    graph.add_nodes_from(rec.record_id for rec in records)
    for node_from, node_to, distance in mst:
        graph.add_edge(node_from, node_to, weight=distance)

    node_count = len(records)
    width = max(10, min(24, 0.5 * node_count))
    height = max(7, min(20, 0.38 * node_count))
    plt.figure(figsize=(width, height))
    pos = nx.spring_layout(graph, seed=42, weight="weight", iterations=200)
    degrees = dict(graph.degree())
    counts = {rec.record_id: rec.count for rec in records}
    node_sizes = [
        220 + 45 * degrees.get(node, 0) + 70 * math.log2(max(1, counts.get(node, 1)))
        for node in graph.nodes
    ]
    edge_widths = [1.0 + min(5.0, graph[u][v]["weight"] / 10.0) for u, v in graph.edges]

    nx.draw_networkx_edges(graph, pos, width=edge_widths, alpha=0.65, edge_color="#59636e")
    nx.draw_networkx_nodes(
        graph,
        pos,
        node_size=node_sizes,
        node_color="#3f88c5",
        edgecolors="#15202b",
        linewidths=0.8,
    )
    nx.draw_networkx_labels(graph, pos, font_size=8)

    edge_labels = {
        (u, v): format_distance(graph[u][v]["weight"])
        for u, v in graph.edges
        if node_count <= 80
    }
    if edge_labels:
        nx.draw_networkx_edge_labels(graph, pos, edge_labels=edge_labels, font_size=7)

    plt.title("Minimum Spanning Tree of Aligned Sequences")
    plt.axis("off")
    plt.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(path, dpi=180)
    plt.close()


def plot_heatmap_png(path: Path, records: list[SequenceRecord], matrix: list[list[float]]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    node_count = len(records)
    width = max(8, min(24, 0.35 * node_count))
    height = max(7, min(22, 0.35 * node_count))
    fig, ax = plt.subplots(figsize=(width, height))
    image = ax.imshow(matrix, cmap="viridis")
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="distance")
    labels = [rec.record_id for rec in records]
    if node_count <= 60:
        ax.set_xticks(range(node_count), labels=labels, rotation=90, fontsize=7)
        ax.set_yticks(range(node_count), labels=labels, fontsize=7)
    else:
        ax.set_xticks([])
        ax.set_yticks([])
    ax.set_title("Pairwise Distance Matrix")
    plt.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(path, dpi=180)
    plt.close()


def write_report(path: Path, report: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")


def make_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Full sequence pipeline: dedup, translate, MAFFT, distances, MST, pictures."
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input-fasta", type=Path, help="Input FASTA file.")
    source.add_argument("--input-tsv", type=Path, help="Input AIRR/10x-like TSV file.")

    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for all outputs.")
    parser.add_argument("--prefix", default="analysis", help="Output file prefix.")
    parser.add_argument("--alphabet", choices=["auto", "dna", "aa"], default="auto")
    parser.add_argument("--dedup", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--translate", action="store_true", help="Translate DNA to amino acids before MAFFT.")
    parser.add_argument("--frame", type=int, choices=[0, 1, 2], default=0, help="DNA translation frame.")
    parser.add_argument(
        "--reference-fasta",
        type=Path,
        default=None,
        help="Optional IMGT/reference FASTA used for best-hit pairwise annotation before MSA.",
    )
    parser.add_argument(
        "--reference-mode",
        choices=["local", "global"],
        default="local",
        help="Biopython PairwiseAligner mode for --reference-fasta annotation.",
    )

    parser.add_argument("--tsv-sequence-column", default="sequence_vdj")
    parser.add_argument("--tsv-id-column", default="sequence_id")
    parser.add_argument(
        "--metadata-columns",
        default="locus,v_call,d_call,j_call,subject_id,day,c_gene,cdr3_aa",
        help="Comma-separated TSV metadata columns to keep in records TSV.",
    )
    parser.add_argument("--where", action="append", default=[], help="TSV filter in KEY=VALUE form.")
    parser.add_argument("--productive-only", action="store_true", help="Keep only productive=True TSV rows.")
    parser.add_argument("--limit", type=int, default=None, help="Limit loaded records after filters.")

    parser.add_argument("--skip-mafft", action="store_true", help="Treat cleaned FASTA as already aligned.")
    parser.add_argument("--conda-env", default="bv2026_msa", help="Conda env used to run MAFFT; '' uses PATH.")
    parser.add_argument("--mafft-binary", default="mafft")
    parser.add_argument("--mafft-mode", choices=["auto", "globalpair", "localpair", "fast"], default="auto")
    parser.add_argument("--maxiterate", type=int, default=1000)
    parser.add_argument("--threads", type=int, default=None)

    parser.add_argument(
        "--gap-policy",
        choices=["count", "ignore-pairwise", "ignore-double-gap"],
        default="count",
        help="How gaps are handled when computing pairwise distances.",
    )
    parser.add_argument(
        "--normalize-distances",
        action="store_true",
        help="Use p-distance instead of raw mismatch counts.",
    )
    parser.add_argument("--matrix-max", type=int, default=300, help="Write distance matrix up to this many records.")
    parser.add_argument("--pics", action="store_true", help="Write MST and heatmap PNG images.")
    parser.add_argument("--pics-max", type=int, default=500, help="Draw pictures up to this many records.")
    return parser


def stage(message: str) -> None:
    print(f"[pipeline] {message}", flush=True)


def run_pipeline(args: argparse.Namespace) -> dict:
    output_dir: Path = args.output_dir
    prefix: str = args.prefix
    output_dir.mkdir(parents=True, exist_ok=True)

    stats = PipelineStats()
    metadata_columns = [col.strip() for col in args.metadata_columns.split(",") if col.strip()]
    filters = parse_where_filters(args.where)

    stage("loading sequences")
    if args.input_fasta is not None:
        records = read_fasta(args.input_fasta, args.alphabet, stats)
        input_path = args.input_fasta
        input_type = "fasta"
    else:
        records = read_tsv(
            args.input_tsv,
            sequence_column=args.tsv_sequence_column,
            id_column=args.tsv_id_column,
            metadata_columns=metadata_columns,
            filters=filters,
            productive_only=args.productive_only,
            limit=args.limit,
            alphabet=args.alphabet,
            stats=stats,
        )
        input_path = args.input_tsv
        input_type = "tsv"

    if len(records) < 2:
        raise ValueError(f"Need at least two valid sequences; got {len(records)}.")

    if args.dedup:
        stage("deduplicating sequences")
        records = deduplicate(records, stats)
    else:
        stats.deduplicated_records = len(records)

    # Reference annotation runs before translation: reference FASTAs (e.g. IMGT
    # germline sets) are nucleotide, so hits must be scored against the
    # not-yet-translated records to stay in the same alphabet.
    reference_hits_tsv: Path | None = None
    if args.reference_fasta is not None:
        stage("annotating best reference hits with Biopython")
        references = read_reference_fasta(args.reference_fasta, args.alphabet)
        hits = best_reference_hits(records, references, mode=args.reference_mode)
        reference_hits_tsv = output_dir / f"{prefix}.01_reference_hits.tsv"
        write_reference_hits_tsv(reference_hits_tsv, hits)

    if args.translate:
        stage(f"translating DNA to amino acids in frame {args.frame}")
        records = translate_records(records, args.frame, stats)

    if len(records) < 2:
        raise ValueError("Need at least two sequences after preprocessing.")

    uniquify_record_ids(records)
    cleaned_fasta = output_dir / f"{prefix}.01_cleaned.fasta"
    records_tsv = output_dir / f"{prefix}.01_records.tsv"
    write_fasta(cleaned_fasta, records)
    write_records_tsv(records_tsv, records)

    aligned_fasta = output_dir / f"{prefix}.02_aligned.fasta"
    mafft_log = ""
    if args.skip_mafft:
        stage("skipping MAFFT; using cleaned FASTA as aligned input")
        shutil.copyfile(cleaned_fasta, aligned_fasta)
    else:
        stage(f"running MAFFT ({args.mafft_mode})")
        conda_env = args.conda_env or None
        mafft_log = run_mafft(
            cleaned_fasta,
            aligned_fasta,
            mode=args.mafft_mode,
            maxiterate=args.maxiterate,
            threads=args.threads,
            conda_env=conda_env,
            mafft_binary=args.mafft_binary,
        )
        (output_dir / f"{prefix}.02_mafft.log").write_text(mafft_log)

    stage("reading aligned FASTA")
    aligned_records = read_aligned_fasta(aligned_fasta)
    stats.aligned_length = assert_aligned(aligned_records)

    stage("building MST with dense Prim")
    mst = prim_mst(
        aligned_records,
        gap_policy=args.gap_policy,
        normalize_distances=args.normalize_distances,
    )
    stats.mst_edges = len(mst)
    stats.mst_total_distance = sum(distance for _, _, distance in mst)

    mst_tsv = output_dir / f"{prefix}.03_mst.tsv"
    nodes_tsv = output_dir / f"{prefix}.03_nodes.tsv"
    write_mst_tsv(mst_tsv, mst)
    write_nodes_tsv(nodes_tsv, aligned_records)

    matrix_tsv: Path | None = None
    matrix: list[list[float]] | None = None
    if len(aligned_records) <= args.matrix_max:
        stage("writing distance matrix")
        matrix = compute_distance_matrix(aligned_records, args.gap_policy, args.normalize_distances)
        matrix_tsv = output_dir / f"{prefix}.03_distance_matrix.tsv"
        write_distance_matrix_tsv(matrix_tsv, aligned_records, matrix)

    mst_png: Path | None = None
    heatmap_png: Path | None = None
    if args.pics and len(aligned_records) <= args.pics_max:
        stage("drawing pictures")
        mst_png = output_dir / f"{prefix}.04_mst.png"
        plot_mst_png(mst_png, mst, aligned_records)
        if matrix is None and len(aligned_records) <= args.matrix_max:
            matrix = compute_distance_matrix(aligned_records, args.gap_policy, args.normalize_distances)
        if matrix is not None:
            heatmap_png = output_dir / f"{prefix}.04_distance_heatmap.png"
            plot_heatmap_png(heatmap_png, aligned_records, matrix)

    report = {
        "input": {"type": input_type, "path": str(input_path)},
        "parameters": {
            "alphabet": args.alphabet,
            "dedup": args.dedup,
            "translate": args.translate,
            "frame": args.frame,
            "reference_fasta": str(args.reference_fasta) if args.reference_fasta else None,
            "reference_mode": args.reference_mode,
            "mafft_mode": args.mafft_mode,
            "gap_policy": args.gap_policy,
            "normalize_distances": args.normalize_distances,
            "filters": args.where,
            "limit": args.limit,
        },
        "stats": {
            "input_records": stats.input_records,
            "kept_records": stats.kept_records,
            "dropped_empty": stats.dropped_empty,
            "dropped_invalid": stats.dropped_invalid,
            "dropped_post_translation": stats.dropped_post_translation,
            "deduplicated_records": stats.deduplicated_records,
            "aligned_records": len(aligned_records),
            "aligned_length": stats.aligned_length,
            "mst_edges": stats.mst_edges,
            "mst_total_distance": stats.mst_total_distance,
        },
        "outputs": {
            "cleaned_fasta": str(cleaned_fasta),
            "records_tsv": str(records_tsv),
            "reference_hits_tsv": str(reference_hits_tsv) if reference_hits_tsv else None,
            "aligned_fasta": str(aligned_fasta),
            "mst_tsv": str(mst_tsv),
            "nodes_tsv": str(nodes_tsv),
            "distance_matrix_tsv": str(matrix_tsv) if matrix_tsv else None,
            "mst_png": str(mst_png) if mst_png else None,
            "distance_heatmap_png": str(heatmap_png) if heatmap_png else None,
        },
    }
    report_path = output_dir / f"{prefix}.00_report.json"
    report["outputs"]["report_json"] = str(report_path)
    write_report(report_path, report)
    return report


def main() -> int:
    parser = make_parser()
    args = parser.parse_args()
    try:
        report = run_pipeline(args)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    stats = report["stats"]
    outputs = report["outputs"]
    print()
    print("Done.")
    print(f"Input records: {stats['input_records']}")
    print(f"Records after preprocessing: {stats['deduplicated_records']}")
    print(f"Aligned records: {stats['aligned_records']}")
    print(f"Aligned length: {stats['aligned_length']}")
    print(f"MST edges: {stats['mst_edges']}")
    print(f"MST total distance: {format_distance(float(stats['mst_total_distance']))}")
    print(f"Report: {outputs['report_json']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
