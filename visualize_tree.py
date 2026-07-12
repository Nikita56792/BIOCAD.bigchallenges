#!/usr/bin/env python3
"""
Visualize IQ-TREE phylogenetic tree with isotype annotations.
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pandas as pd

# Check if Bio is available
try:
    from Bio import Phylo
    from io import StringIO
except ImportError:
    print("Installing biopython...")
    import subprocess
    subprocess.run(["pip", "install", "biopython"], check=True)
    from Bio import Phylo
    from io import StringIO

def load_tree_and_annotations(treefile, annot_file):
    """Load phylogenetic tree and isotype annotations."""
    tree = Phylo.read(treefile, "newick")
    annot = pd.read_csv(annot_file)
    annot_dict = dict(zip(annot["record_id"], annot["isotype"]))
    return tree, annot_dict

def get_isotype_color(iso):
    """Map isotype to color."""
    colors = {
        "IGHM": "#7c93b3",
        "IGHD": "#a9b8cf",
        "IGHG": "#d1553e",
        "IGHA": "#e8a23c",
        "": "#cccccc",
    }
    return colors.get(iso, "#cccccc")

def plot_tree(tree, annot_dict, output_file, max_taxa=500):
    """Plot tree with isotype coloring (simplified for large trees)."""
    fig, ax = plt.subplots(figsize=(20, 16), facecolor="white")

    # For large trees, draw a simplified dendrogram-style plot
    y_pos = 0
    leaf_positions = {}

    def get_leaf_count(clade):
        """Count leaves in a clade."""
        if clade.is_terminal():
            return 1
        return sum(get_leaf_count(c) for c in clade.clades)

    def draw_clade(clade, x=0, y_min=0, y_max=1, parent_x=None, parent_y=None):
        """Recursively draw clade."""
        nonlocal y_pos

        if clade.is_terminal():
            leaf_name = clade.name
            iso = annot_dict.get(leaf_name, "")
            color = get_isotype_color(iso)
            y_pos += 1

            # Draw line to this leaf
            leaf_y = y_pos
            if parent_x is not None:
                ax.plot([parent_x, x], [parent_y, leaf_y], "k-", lw=0.5, alpha=0.5)

            # Draw leaf point
            ax.scatter([x], [leaf_y], s=30, color=color, edgecolors="#333333", linewidth=0.5, zorder=10)
            leaf_positions[leaf_name] = (x, leaf_y, iso)
            return leaf_y

        # Internal node
        children_y = []
        for child in clade.clades:
            child_dist = child.branch_length if child.branch_length else 0
            child_y = draw_clade(child, x + child_dist, parent_x=x, parent_y=None)
            children_y.append(child_y)

        if children_y:
            min_y, max_y = min(children_y), max(children_y)
            center_y = (min_y + max_y) / 2

            # Draw vertical line connecting children
            ax.plot([x, x], [min_y, max_y], "k-", lw=1, alpha=0.4)

            return center_y
        return y_pos

    # Draw tree
    draw_clade(tree.root)

    ax.set_xlim(-0.5, max(leaf_positions.values(), key=lambda x: x[0])[0] + 1 if leaf_positions else 1)
    ax.set_ylim(0, len(leaf_positions) + 1)
    ax.set_xlabel("Genetic Distance", fontsize=12, fontweight="bold")
    ax.set_ylabel(f"Sequences (N={len(leaf_positions)})", fontsize=12, fontweight="bold")
    ax.set_title("Phylogenetic Tree (IQ-TREE MFP, 1000 bootstrap)", fontsize=14, fontweight="bold")

    # Add legend
    iso_order = ["IGHM", "IGHD", "IGHG", "IGHA"]
    handles = []
    for iso in iso_order:
        color = get_isotype_color(iso)
        handles.append(plt.scatter([], [], s=100, color=color, edgecolors="#333333", linewidth=1, label=iso))

    ax.legend(handles=handles, loc="upper right", fontsize=11, title="Isotype", title_fontsize=12)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches="tight", facecolor="white")
    print(f"Saved: {output_file}")

    # Print stats
    iso_counts = {}
    for _, (_, _, iso) in leaf_positions.items():
        iso_counts[iso] = iso_counts.get(iso, 0) + 1
    print("Isotype counts:", iso_counts)

if __name__ == "__main__":
    tree, annot_dict = load_tree_and_annotations(
        "run1.treefile",
        "perf_tsv_1000_isotypes.csv"
    )
    plot_tree(tree, annot_dict, "iqtree_annotated.png")
