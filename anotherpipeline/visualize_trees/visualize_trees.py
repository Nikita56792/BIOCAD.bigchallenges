import io
import os
import sys

import toyplot.html
import toytree

HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
  body {{ margin: 0; background: white; }}
  .toyplot svg {{ background: white !important; }}
</style>
</head>
<body>
{content}
</body>
</html>"""

INPUT_DIR = sys.argv[1]
OUTPUT_DIR = sys.argv[2]


def parse_support(name):
    if not name or "/" not in str(name):
        return None, None
    parts = str(name).split("/")
    try:
        ufboot = float(parts[0])
        sh_alrt = float(parts[1])
        return ufboot, sh_alrt
    except ValueError:
        return None, None


found = 0
for root, dirs, files in os.walk(INPUT_DIR):
    for f in files:
        if not f.endswith(".treefile"):
            continue
        found = 1
        tree_path = os.path.join(root, f)
        rel = os.path.relpath(root, INPUT_DIR)
        outdir = os.path.join(OUTPUT_DIR, rel)
        os.makedirs(outdir, exist_ok=True)
        basename = f.replace(".treefile", "")

        tree = toytree.tree(tree_path).ladderize()

        nleaves = tree.ntips
        height = max(400, nleaves * 35)

        names = tree.get_node_data("name").to_list()
        dists = tree.get_node_data("dist").to_list()

        node_labels = []
        node_values = []
        node_sizes = []
        node_colors = []

        for n, d in zip(names, dists):
            ufboot, sh_alrt = parse_support(n)
            if ufboot is not None:
                avg_support = (ufboot + sh_alrt) / 2
                node_values.append(avg_support)
                node_labels.append(f"UF: {ufboot:.0f} / SH: {sh_alrt:.0f}")
                node_sizes.append(10 + avg_support * 0.2)
                if avg_support >= 80:
                    node_colors.append("#1b7837")
                elif avg_support >= 50:
                    node_colors.append("#a6d96a")
                else:
                    node_colors.append("#ca0020")
            else:
                node_values.append(0)
                node_labels.append("")
                node_sizes.append(5)
                node_colors.append("white")

        canvas, axes, mark = tree.draw(
            width=1200,
            height=height,
            tip_labels_align=True,
            tip_labels_style={"font-size": "11px", "fill": "#333"},
            node_labels=node_labels,
            node_sizes=node_sizes,
            node_colors=node_colors,
            node_labels_style={"font-size": "8px", "fill": "#222"},
            edge_style={"stroke": "#555", "stroke-width": 2},
        )

        canvas.background = "white"

        buf = io.BytesIO()
        toyplot.html.render(canvas, buf)
        content = buf.getvalue().decode("utf-8")

        html_path = os.path.join(outdir, f"{basename}.html")
        with open(html_path, "w") as out:
            out.write(HTML_TEMPLATE.format(title=basename, content=content))
        print(f"  Saved {html_path}")

if not found:
    print(f"No .treefile files found in {INPUT_DIR}")
    sys.exit(0)
