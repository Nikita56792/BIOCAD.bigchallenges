#!/usr/bin/env python3
"""
Draw annotated MST tree with node labels and metadata coloring.
Usage: python draw_mst_tree.py <mst.tsv> <nodes.tsv> [metadata.tsv] <output.png>
       python draw_mst_tree.py results/cli_run_20260706_084405/BCR_data.03_mst.tsv \\
                              results/cli_run_20260706_084405/BCR_data.03_nodes.tsv \\
                              data/BCR_data.tsv \\
                              /tmp/mst_tree.png
"""
import sys
import math
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path


def load_mst(mst_file):
    """Load MST edges, return networkx graph."""
    df = pd.read_csv(mst_file, sep="\t", dtype=str)
    G = nx.Graph()
    for _, row in df.iterrows():
        G.add_edge(row["from"], row["to"], weight=int(row["distance"]))
    return G


def load_nodes(nodes_file):
    """Load node metadata (count, gap_count, etc.)"""
    df = pd.read_csv(nodes_file, sep="\t", dtype=str)
    return df.set_index("record_id").to_dict("index")


def load_metadata(meta_file, seq_id_col="sequence_id"):
    """Load sequence metadata (locus, c_gene, duplicate_count, etc.)"""
    df = pd.read_csv(meta_file, sep="\t", dtype=str, low_memory=False)
    # Keep first occurrence if duplicates exist
    df = df.drop_duplicates(subset=[seq_id_col], keep="first")
    return df.set_index(seq_id_col).to_dict("index")


def radial_layout(G, root=None):
    """
    BFS-based radial tree layout.
    Angles allocated equally among children (simple approach).
    """
    if root is None:
        root = list(G.nodes())[0]

    pos = {}
    visited = set()

    def bfs_angle(node, parent, depth, angle_start, angle_span):
        """Recursive DFS to assign angles and radii."""
        visited.add(node)
        radius = depth * 60
        angle = angle_start + angle_span / 2
        pos[node] = (radius * math.cos(angle), radius * math.sin(angle))

        children = [n for n in G.neighbors(node) if n not in visited]
        if not children:
            return

        # Allocate angles equally among children
        child_span = angle_span / len(children) if children else angle_span
        angle_cursor = angle_start
        for child in children:
            bfs_angle(child, node, depth + 1, angle_cursor, child_span)
            angle_cursor += child_span

    bfs_angle(root, None, 0, 0, 2 * math.pi)
    return pos


def get_node_color(node_id, metadata, palette):
    """
    Assign color by locus or isotype.
    palette: dict with keys like "IGH", "IGK", "IGL" or iso classes.
    """
    if not metadata or node_id not in metadata:
        return palette.get("default", "#cccccc")

    meta = metadata[node_id]
    locus = meta.get("locus", "")
    c_gene = meta.get("c_gene", "")

    # Try locus first
    if locus and locus in palette:
        return palette[locus]

    # Try isotype class
    if c_gene:
        if c_gene.startswith("IGHM"):
            return palette.get("IGHM", palette.get("IgM", "#7c93b3"))
        elif c_gene.startswith("IGHD"):
            return palette.get("IGHD", palette.get("IgD", "#a9b8cf"))
        elif c_gene.startswith("IGHG"):
            return palette.get("IGHG", palette.get("IgG", "#d1553e"))
        elif c_gene.startswith("IGHA"):
            return palette.get("IGHA", palette.get("IgA", "#e8a23c"))

    return palette.get("default", "#cccccc")


def get_node_size(node_id, nodes_data):
    """Scale node size by clonal abundance (duplicate_count in metadata)."""
    if not nodes_data or node_id not in nodes_data:
        return 100
    try:
        count = int(nodes_data[node_id]["count"])
        return max(50, min(500, count * 10))
    except (KeyError, ValueError):
        return 100


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)

    mst_file = sys.argv[1]
    nodes_file = sys.argv[2]

    # Optional: metadata file (for coloring), otherwise output file is arg 3
    if len(sys.argv) == 4:
        output_file = sys.argv[3]
        metadata = None
    else:
        metadata_file = sys.argv[3]
        output_file = sys.argv[4]
        metadata = load_metadata(metadata_file)

    # Load graph
    G = load_mst(mst_file)
    nodes_data = load_nodes(nodes_file)

    print(f"Graph: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

    # Layout
    pos = radial_layout(G)

    # Color palette
    palette = {
        "IGH": "#d1553e",
        "IGK": "#7c93b3",
        "IGL": "#e8a23c",
        "IGHM": "#7c93b3",
        "IGHD": "#a9b8cf",
        "IGHG": "#d1553e",
        "IGHA": "#e8a23c",
        "default": "#bbbbbb",
    }

    # Figure
    fig, ax = plt.subplots(figsize=(16, 16), facecolor="white")

    # Draw edges
    nx.draw_networkx_edges(G, pos, ax=ax, edge_color="#e0e0e0", width=0.8, alpha=0.5)

    # Draw nodes
    node_colors = [get_node_color(node, metadata, palette) for node in G.nodes()]
    node_sizes = [get_node_size(node, nodes_data) for node in G.nodes()]
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors, node_size=node_sizes,
                           edgecolors="#333333", linewidths=0.5)

    # Node labels (shortened IDs, skip every Nth for legibility on large graphs)
    if G.number_of_nodes() <= 200:
        label_stride = 1
    elif G.number_of_nodes() <= 1000:
        label_stride = 10
    else:
        label_stride = 50

    labels = {}
    for i, node in enumerate(G.nodes()):
        if i % label_stride == 0:
            # Take last part of record_id (after last underscore)
            short = node.split("_")[-1] if "_" in node else node[:8]
            labels[node] = short

    nx.draw_networkx_labels(G, pos, labels, ax=ax, font_size=5, font_color="#333333")

    ax.set_title(f"Immune Repertoire MST ({G.number_of_nodes()} clonotypes, "
                 f"radial BFS layout, colored by locus)", fontsize=14, fontweight="bold")
    ax.axis("off")

    fig.tight_layout()
    fig.savefig(output_file, dpi=200, bbox_inches="tight", facecolor="white")
    print(f"Saved: {output_file}")


if __name__ == "__main__":
    main()
