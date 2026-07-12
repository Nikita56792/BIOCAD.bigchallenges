#!/usr/bin/env python3
"""
Build a minimum spanning tree (MST) for aligned biological sequences.

Input:  aligned FASTA, for example a MAFFT result.
Output: MST edges, where edge cost is sequence distance.

Example:
  python EDU/MST_app.py \
    --input EDU/results/Bos_taurus_IGHD.python_mafft.globalpair.aligned.fasta \
    --output EDU/results/Bos_taurus_IGHD.mst.tsv
"""

from __future__ import annotations

import argparse
import heapq
from pathlib import Path


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    sequence_parts: list[str] = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((short_name(header), "".join(sequence_parts)))
                header = line[1:]
                sequence_parts = []
            else:
                sequence_parts.append(line)

    if header is not None:
        records.append((short_name(header), "".join(sequence_parts)))

    return records


def short_name(fasta_header: str) -> str:
    """Keep the useful gene name from IMGT-like headers."""
    parts = fasta_header.split("|")
    if len(parts) >= 2:
        return parts[1]
    return fasta_header.split()[0]


def hamming_distance(seq_a: str, seq_b: str, ignore_gap_columns: bool = False) -> int:
    if len(seq_a) != len(seq_b):
        raise ValueError("Hamming distance requires aligned sequences of equal length.")

    distance = 0
    for char_a, char_b in zip(seq_a, seq_b):
        if ignore_gap_columns and (char_a == "-" or char_b == "-"):
            continue
        if char_a != char_b:
            distance += 1
    return distance


def build_distance_graph(
    records: list[tuple[str, str]],
    ignore_gap_columns: bool = False,
) -> dict[str, dict[str, int]]:
    graph: dict[str, dict[str, int]] = {record_id: {} for record_id, _ in records}

    for left_index in range(len(records)):
        left_id, left_seq = records[left_index]
        for right_index in range(left_index + 1, len(records)):
            right_id, right_seq = records[right_index]
            distance = hamming_distance(left_seq, right_seq, ignore_gap_columns)
            graph[left_id][right_id] = distance
            graph[right_id][left_id] = distance

    return graph


def prim_algorithm(graph: dict[str, dict[str, int]], start_node: str) -> list[tuple[str, str, int]]:
    mst: list[tuple[str, str, int]] = []
    visited = {start_node}
    available_edges = [
        (cost, start_node, neighbor)
        for neighbor, cost in graph[start_node].items()
    ]

    heapq.heapify(available_edges)

    while available_edges and len(visited) < len(graph):
        cost, node_from, node_to = heapq.heappop(available_edges)

        if node_to in visited:
            continue

        visited.add(node_to)
        mst.append((node_from, node_to, cost))

        for next_neighbor, next_cost in graph[node_to].items():
            if next_neighbor not in visited:
                heapq.heappush(available_edges, (next_cost, node_to, next_neighbor))

    if len(visited) != len(graph):
        raise ValueError("Graph is disconnected; MST cannot include all nodes.")

    return mst


def write_mst(path: Path, mst: list[tuple[str, str, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("from\tto\tdistance\n")
        for node_from, node_to, distance in mst:
            handle.write(f"{node_from}\t{node_to}\t{distance}\n")


def print_summary(
    records: list[tuple[str, str]],
    mst: list[tuple[str, str, int]],
    output: Path | None,
) -> None:
    total_distance = sum(distance for _, _, distance in mst)
    print(f"Sequences: {len(records)}")
    print(f"MST edges: {len(mst)}")
    print(f"Total MST distance: {total_distance}")
    print()
    print("First MST edges:")
    for node_from, node_to, distance in mst[:10]:
        print(f"{node_from}\t--\t{node_to}\tdistance={distance}")

    if output is not None:
        print()
        print(f"Saved TSV: {output}")


def make_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Apply Prim's MST algorithm to MAFFT-aligned FASTA sequences."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("EDU/results/Bos_taurus_IGHD.python_mafft.globalpair.aligned.fasta"),
        help="Aligned FASTA file. All sequences must have the same length.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("EDU/results/Bos_taurus_IGHD.mst.tsv"),
        help="Output TSV file with MST edges.",
    )
    parser.add_argument(
        "--start",
        default=None,
        help="Optional start sequence ID. By default the first FASTA record is used.",
    )
    parser.add_argument(
        "--ignore-gap-columns",
        action="store_true",
        help="Ignore aligned columns where either sequence has a gap '-'.",
    )
    return parser


def main() -> int:
    args = make_parser().parse_args()
    records = read_fasta(args.input)

    if len(records) < 2:
        raise ValueError("Need at least two FASTA records to build an MST.")

    lengths = {len(sequence) for _, sequence in records}
    if len(lengths) != 1:
        raise ValueError(f"Input is not aligned: found sequence lengths {sorted(lengths)}")

    start_node = args.start or records[0][0]
    if start_node not in {record_id for record_id, _ in records}:
        raise ValueError(f"Start node is not present in FASTA records: {start_node}")

    graph = build_distance_graph(records, args.ignore_gap_columns)
    mst = prim_algorithm(graph, start_node)
    write_mst(args.output, mst)
    print_summary(records, mst, args.output)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
