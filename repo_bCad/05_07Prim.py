# import json

# def read_data():
#     data = json.loads(input())
#     return data["names"], data["matrix"]


# def prim(names, matrix):
#     n = len(matrix)
#     used = [False] * n
#     min_e = [float('inf')] * n
#     parent = [-1] * n
#     min_e[0] = 0

#     for _ in range(n):
#         u = min((v for v in range(n) if not used[v]), key=lambda v: min_e[v])
#         used[u] = True
#         for v in range(n):
#             if matrix[u][v] and not used[v] and matrix[u][v] < min_e[v]:
#                 min_e[v] = matrix[u][v]
#                 parent[v] = u

#     tree = {
#         names[v]: {names[parent[v]]: min_e[v]}
#         for v in range(n) if parent[v] != -1
#     }
#     return tree


# names, matrix = read_data()
# tree = prim(names, matrix)
# print(json.dumps(tree, ensure_ascii=False, indent=2))



# {"names": ["seq1","seq2","seq3","seq4"], "matrix": [[0,2,0,6],[2,0,3,8],[0,3,0,5],[6,8,5,0]]}








# import json
# import sys


# def read_data():
#     data_str = sys.stdin.read()
#     if not data_str.strip():
#         raise ValueError("Нет входных данных")
#     data = json.loads(data_str)
#     return data["names"], data["matrix"]


# def prim(names, matrix):
#     n = len(matrix)
#     used = [False] * n
#     min_e = [float('inf')] * n
#     parent = [-1] * n
#     min_e[0] = 0

#     for _ in range(n):
#         u = min((v for v in range(n) if not used[v]), key=lambda v: min_e[v])
#         used[u] = True
#         for v in range(n):
#             # Считаем, что 0 означает отсутствие ребра
#             if matrix[u][v] > 0 and not used[v] and matrix[u][v] < min_e[v]:
#                 min_e[v] = matrix[u][v]
#                 parent[v] = u

#     tree = {
#         names[v]: {names[parent[v]]: min_e[v]}
#         for v in range(n) if parent[v] != -1
#     }
#     return tree, parent, min_e


# def build_adjacency(names, parent, min_e):
#     """Строим список смежности для построения дерева: child -> (parent, weight)"""
#     adj = {}
#     root_idx = None
#     for v, p in enumerate(parent):
#         if p == -1:
#             root_idx = v
#             continue
#         child = names[v]
#         par = names[p]
#         w = min_e[v]
#         adj[child] = (par, w)
#     root = names[root_idx] if root_idx is not None else None
#     return adj, root


# def tree_to_newick(adj, root):
#     """
#     Превращаем дерево (остовное) в Newick-строку.
#     Для остовного дерева от Прима у каждого узла кроме корня ровно один родитель.
#     Мы строим строку вида: (child1:weight1, child2:weight2)parent;
#     """
#     # Сначала построим обратное дерево: parent -> список детей
#     children = {}
#     for child, (par, w) in adj.items():
#         children.setdefault(par, []).append((child, w))

#     def build(node):
#         if node not in children:
#             return node  # лист
#         subtrees = []
#         for child, w in children[node]:
#             sub = build(child)
#             # В Newick вес ребра указывается после поддерева: (subtree):weight
#             subtrees.append(f"{sub}:{w}")
#         return f"({','.join(subtrees)}){node}"

#     if root is None:
#         return ""
#     return build(root) + ";"


# def main():
#     names, matrix = read_data()
#     tree, parent, min_e = prim(names, matrix)

#     # JSON-вывод (формат остаётся как был)
#     result_json = json.dumps(tree, ensure_ascii=False, indent=2)
#     print(result_json)

#     with open("output.json", "w", encoding="utf-8") as f:
#         f.write(result_json)
#     print("Результат сохранён в output.json")

#     # Newick-вывод для Biopython
#     adj, root = build_adjacency(names, parent, min_e)
#     newick_str = tree_to_newick(adj, root)
#     with open("tree.newick", "w", encoding="utf-8") as f:
#         f.write(newick_str)
#     print("Дерево в формате Newick сохранено в tree.newick")


# if __name__ == "__main__":
#     main()



# import json
# from io import StringIO
# from Bio import Phylo
# import matplotlib.pyplot as plt


# def read_data(path="input.json"):
#     with open(path, "r", encoding="utf-8") as f:
#         data = json.load(f)
#     return data["names"], data["matrix"]


# def prim(names, matrix):
#     n = len(matrix)
#     used = [False] * n
#     min_e = [float('inf')] * n
#     parent = [-1] * n
#     min_e[0] = 0

#     for _ in range(n):
#         u = min((v for v in range(n) if not used[v]), key=lambda v: min_e[v])
#         used[u] = True
#         for v in range(n):
#             if matrix[u][v] and not used[v] and matrix[u][v] < min_e[v]:
#                 min_e[v] = matrix[u][v]
#                 parent[v] = u

#     tree = {names[0]: None}
#     tree.update({
#         names[v]: {names[parent[v]]: min_e[v]}
#         for v in range(n) if parent[v] != -1
#     })
#     return tree, parent, min_e


# def to_newick(names, parent, min_e):
#     children = {}
#     root = None
#     for v, p in enumerate(parent):
#         if p == -1:
#             root = v
#         else:
#             children.setdefault(p, []).append(v)

#     def build(node):
#         if node not in children:
#             return names[node]
#         parts = [f"{build(child)}:{min_e[child]}" for child in children[node]]
#         return f"({','.join(parts)}){names[node]}"

#     return build(root) + ";"


# names, matrix = read_data("input_v_gene.json")
# tree, parent, min_e = prim(names, matrix)

# with open("output.json", "w", encoding="utf-8") as f:
#     json.dump(tree, f, ensure_ascii=False, indent=2)
# print("Готово, результат в output.json")

# newick_str = to_newick(names, parent, min_e)
# with open("tree.newick", "w", encoding="utf-8") as f:
#     f.write(newick_str)
# print("Дерево в формате Newick сохранено в tree.newick")

# phylo_tree = Phylo.read(StringIO(newick_str), "newick")

# try:
#     Phylo.draw_ascii(phylo_tree)
# except IndexError:
#     pass  # иногда падает на линейных цепочках без ветвления, не критично

# fig, ax = plt.subplots(figsize=(8, 6))
# Phylo.draw(phylo_tree, axes=ax, do_show=False)
# plt.savefig("tree.png", dpi=150, bbox_inches="tight")
# print("Картинка дерева сохранена в tree.png")



import json
import networkx as nx
import matplotlib.pyplot as plt


def read_data(path="input.json"):
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    return data["names"], data["matrix"]


def prim(names, matrix):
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

    tree = {names[0]: None}
    tree.update({
        names[v]: {names[parent[v]]: min_e[v]}
        for v in range(n) if parent[v] != -1
    })
    return tree, parent, min_e


def hierarchy_pos(g, root, width=1.0, vert_gap=0.2, x_center=0.5):
    """Раскладка дерева сверху вниз: корень наверху, дети под ним."""
    pos = {}

    def _place(node, left, right, depth, visited):
        x = (left + right) / 2
        pos[node] = (x, -depth * vert_gap)
        visited.add(node)
        children = [n for n in g.neighbors(node) if n not in visited]
        if children:
            step = (right - left) / len(children)
            for i, child in enumerate(children):
                _place(child, left + i * step, left + (i + 1) * step, depth + 1, visited)

    _place(root, 0, width, 0, set())
    return pos


def draw_tree(names, parent, min_e, out_path="tree.png"):
    g = nx.Graph()
    g.add_nodes_from(names)
    for v, p in enumerate(parent):
        if p != -1:
            g.add_edge(names[p], names[v], weight=min_e[v])

    root = names[0]
    pos = hierarchy_pos(g, root)

    plt.figure(figsize=(10, 6))
    nx.draw(g, pos, with_labels=True, node_color="#FFD966", node_size=2200,
            font_size=9, edge_color="#555555")
    edge_labels = nx.get_edge_attributes(g, "weight")
    nx.draw_networkx_edge_labels(g, pos, edge_labels=edge_labels, font_size=9)
    plt.axis("off")
    plt.savefig(out_path, dpi=150, bbox_inches="tight")


names, matrix = read_data("input.json")
tree, parent, min_e = prim(names, matrix)

with open("output.json", "w", encoding="utf-8") as f:
    json.dump(tree, f, ensure_ascii=False, indent=2)
print("Готово, результат в output.json")

draw_tree(names, parent, min_e)
print("Картинка дерева сохранена в tree.png")





















# import json

# def read_data(path="input.json"):
#     with open(path, "r", encoding="utf-8") as f:
#         data = json.load(f)
#     return data["names"], data["matrix"]


# def prim(names, matrix):
#     n = len(matrix)
#     used = [False] * n
#     min_e = [float('inf')] * n
#     parent = [-1] * n
#     min_e[0] = 0

#     for _ in range(n):
#         u = min((v for v in range(n) if not used[v]), key=lambda v: min_e[v])
#         used[u] = True
#         for v in range(n):
#             if matrix[u][v] and not used[v] and matrix[u][v] < min_e[v]:
#                 min_e[v] = matrix[u][v]
#                 parent[v] = u

#     tree = {names[0]: None}
#     tree.update({
#         names[v]: {names[parent[v]]: min_e[v]}
#         for v in range(n) if parent[v] != -1
#     })
#     return tree


# names, matrix = read_data("input_v_gene.json")
# tree = prim(names, matrix)

# with open("output.json", "w", encoding="utf-8") as f:
#     json.dump(tree, f, ensure_ascii=False, indent=2)

# print("Готово, результат в output.json")