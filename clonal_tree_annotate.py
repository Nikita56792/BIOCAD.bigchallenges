#!/usr/bin/env python3
"""
Создаёт аннотированное клональное дерево из MST + метаданных.
Использует наше MST дерево и добавляет информацию об изотипах/локусах/counts.
"""
import sys
import pandas as pd
from pathlib import Path

def load_data(mst_file, nodes_file, records_file):
    """Load MST, nodes counts, and sequence records."""
    mst = pd.read_csv(mst_file, sep="\t", dtype=str)
    nodes = pd.read_csv(nodes_file, sep="\t", dtype=str)
    records = pd.read_csv(records_file, sep="\t", dtype=str, low_memory=False)
    return mst, nodes, records

def generate_newick(mst_df, nodes_df):
    """Simple Newick format from MST edges."""
    # Build adjacency
    edges = {}
    for _, row in mst_df.iterrows():
        src, dst = row["from"], row["to"]
        if src not in edges:
            edges[src] = []
        edges[src].append((dst, float(row["distance"])))

    # DFS to generate Newick (rooted at arbitrary node)
    root = mst_df.iloc[0]["from"]
    visited = set()

    def dfs(node):
        visited.add(node)
        count = nodes_df[nodes_df["record_id"] == node]["count"].values
        count = int(count[0]) if len(count) > 0 else 1
        label = f"{node}:{count}"

        children = edges.get(node, [])
        children = [(child, dist) for child, dist in children if child not in visited]

        if not children:
            return label

        child_strs = []
        for child, dist in children:
            child_str = dfs(child)
            child_strs.append(f"{child_str}:{dist:.1f}")

        return f"({','.join(child_strs)}){label}"

    newick = dfs(root) + ";"
    return newick

def main():
    mst_file = "perf_tsv_1000.03_mst.tsv"
    nodes_file = "perf_tsv_1000.03_nodes.tsv"
    records_file = "perf_tsv_1000.01_records.tsv"
    output = "perf_tsv_1000_clonal.newick"

    mst, nodes, records = load_data(mst_file, nodes_file, records_file)

    # Generate Newick
    newick = generate_newick(mst, nodes)

    # Save
    with open(output, "w") as f:
        f.write(newick + "\n")

    print(f"Создано: {output}")
    print(f"Nodes: {len(nodes)}, Edges: {len(mst)}")
    print(f"Newick длина: {len(newick)} символов")

    # Also save annotated TSV with isotypes
    if "c_gene" in records.columns:
        records["isotype"] = records["c_gene"].fillna("").str.replace(r"^(IGH[MGD]|IGHA|IGKE|IGLC\d)", r"\1", regex=True)
        anno = records[["record_id", "isotype", "locus"]].drop_duplicates()
        anno.to_csv("perf_tsv_1000_isotypes.csv", index=False)
        print(f"Создано: perf_tsv_1000_isotypes.csv ({len(anno)} уникальных)")

if __name__ == "__main__":
    main()
