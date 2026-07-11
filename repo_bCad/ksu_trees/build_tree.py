import json
import networkx as nx
import matplotlib.pyplot as plt


def read_data(path="input.json"):
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    return data["names"], data["matrix"]


def prim(matrix):
    n = len(matrix)
    used = [False] * n
    min_e = [float('inf')] * n
    parent = [-1] * n
    min_e[0] = 0

    for _ in range(n):
        u = min((v for v in range(n) if not used[v]), key=lambda v: min_e[v])
        used[u] = True
        for v in range(n):
            if matrix[u][v] and not used[v] and matrix[u][v] < min_e[v]:
                min_e[v] = matrix[u][v]
                parent[v] = u

    return parent, min_e


def build_tree_dict(names, parent, min_e):
    tree = {names[0]: None}
    tree.update({
        names[v]: {names[parent[v]]: min_e[v]}
        for v in range(len(names)) if parent[v] != -1
    })
    return tree


def short_label(name, max_len=10):
    if len(name) > max_len:
        return name[:max_len] + "…"
    return name


def hierarchy_pos_by_leaves(g, root):
    """Раскладка сверху вниз, где ширина ветки пропорциональна числу её листьев."""
    leaves = {}

    def count_leaves(node, parent):
        children = [c for c in g.neighbors(node) if c != parent]
        if not children:
            leaves[node] = 1
            return 1
        total = sum(count_leaves(c, node) for c in children)
        leaves[node] = total
        return total

    count_leaves(root, None)

    pos = {}

    def _place(node, parent, left, right, depth):
        pos[node] = ((left + right) / 2, -depth)
        children = [c for c in g.neighbors(node) if c != parent]
        cursor = left
        for c in children:
            w = (right - left) * leaves[c] / leaves[node]
            _place(c, node, cursor, cursor + w, depth + 1)
            cursor += w

    _place(root, None, 0, leaves[root], 0)
    return pos


def draw_tree(names, parent, min_e, out_path="tree.png"):
    n = len(names)
    g = nx.Graph()
    g.add_nodes_from(range(n))
    for v, p in enumerate(parent):
        if p != -1:
            g.add_edge(p, v, weight=min_e[v])

    pos = hierarchy_pos_by_leaves(g, 0)

    fig_w = max(10, n * 0.35)
    fig_h = max(6, max(y for _, y in pos.values()) * -1.2 + 3)

    plt.figure(figsize=(fig_w, fig_h))

    # Кривые линии вместо прямых — реже накладываются друг на друга при плотных ветках
    nx.draw_networkx_edges(g, pos, edge_color="#999999", width=0.8,
                            connectionstyle="arc3,rad=0.15",
                            arrows=True, arrowstyle="-")
    nx.draw_networkx_nodes(g, pos, node_color="#FFA726", node_size=40)

    for i in range(n):
        x, y = pos[i]
        plt.text(x, y - 0.15, short_label(names[i]), fontsize=6,
                  ha="center", va="top", rotation=45)

    edge_labels = nx.get_edge_attributes(g, "weight")
    nx.draw_networkx_edge_labels(g, pos, edge_labels=edge_labels, font_size=6)

    plt.axis("off")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    names, matrix = read_data("input_short_names.json")  # <-- УКАЖИ ЗДЕСЬ путь к своему input.json
    parent, min_e = prim(matrix)

    compact_tree = build_tree_dict(names, parent, min_e)
    with open("output.json", "w", encoding="utf-8") as f:
        json.dump(compact_tree, f, ensure_ascii=False, indent=2)
    print(f"Готово, результат в output.json ({len(names)} последовательностей)")

    draw_tree(names, parent, min_e)
    print("Картинка дерева сохранена в tree.png")
