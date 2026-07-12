"""ШАГ 7 — Построение дерева (по общим мутациям = максимальная экономия).

ИДЕЯ (её же, но по правдоподобию, делает IQ-TREE в проде):
  одинаковая мутация у двух листьев ⇒ у них общий предок с этой мутацией ⇒
  они образуют кладу с внутренним узлом-предком. Так, рекурсивно, собираем
  дерево от корня germline вниз. Внутренним узлам сразу приписываем их
  последовательность (это и есть реконструкция предков, см. шаг 8).

АЛГОРИТМ (рекурсия):
  на каждом узле смотрим мутации листьев ОТНОСИТЕЛЬНО текущего предка;
  берём мутацию, общую для наибольшего собственного подмножества (≥2, но не всех) →
  для этих листьев создаём внутренний узел (предок + эта мутация) и уходим в него;
  остальные листья продолжаем делить под тем же родителем;
  если общих мутаций нет — все листья становятся терминальными потомками.

НАДЁЖНОСТЬ ВЕТОК (support): в проде IQ-TREE даёт UFBoot (бутстрэп, 0–100) и
aLRT. Здесь для внутренних узлов ставим показательное значение 98 (как «сильная»
ветка), чтобы дальше показать выделение уверенных клад (шаг 11).

В реальном пайплайне это `biocode.trees.iqtree.run_iqtree` (ML) и
`biocode.trees.mrbayes` (Байес через NEXUS).
"""
from __future__ import annotations

from collections import Counter

from common import apply_mut, mutations_vs

MOCK_SUPPORT = 98        # в проде — UFBoot из бутстрэпа IQ-TREE


def _muts_vs(germline: str, seq: str) -> frozenset:
    return frozenset((i, seq[i]) for i in mutations_vs(germline, seq))


def build_tree(germline: str, msa: dict[str, str]) -> dict:
    """MSA → дерево. Корень 'GERMLINE'; внутренние узлы N1,N2,…"""
    seq_of = {mid: s for mid, s in msa.items() if mid != "GERMLINE"}
    tree = {
        "root": "GERMLINE",
        "seq": {"GERMLINE": germline},
        "parent": {},
        "children": {"GERMLINE": []},
        "internal": set(),
        "support": {},
    }
    counter = [0]

    def recurse(parent: str, parent_muts: frozenset, leaf_ids: list[str]):
        # мутации каждого листа СВЕРХ того, что уже на пути к parent
        extra = {lid: _muts_vs(germline, seq_of[lid]) - parent_muts for lid in leaf_ids}
        cnt = Counter(m for lid in leaf_ids for m in extra[lid])
        # мутация, общая для подмножества (≥2 и не для всех) → задаёт кладу
        shared = [(m, c) for m, c in cnt.items() if 2 <= c < len(leaf_ids)]
        if shared:
            mut, _ = max(shared, key=lambda x: x[1])
            group = [lid for lid in leaf_ids if mut in extra[lid]]
            rest = [lid for lid in leaf_ids if mut not in extra[lid]]
            counter[0] += 1
            node = f"N{counter[0]}"
            node_muts = parent_muts | {mut}
            pos, base = mut
            tree["seq"][node] = apply_mut(tree["seq"][parent], pos, base)
            tree["internal"].add(node)
            tree["support"][node] = MOCK_SUPPORT
            tree["parent"][node] = parent
            tree["children"][parent].append(node)
            tree["children"][node] = []
            recurse(node, node_muts, group)          # внутрь клады
            if rest:
                recurse(parent, parent_muts, rest)   # остальные под тем же родителем
        else:
            for lid in leaf_ids:                     # листья
                tree["seq"][lid] = seq_of[lid]
                tree["parent"][lid] = parent
                tree["children"][parent].append(lid)
                tree["children"].setdefault(lid, [])

    recurse("GERMLINE", frozenset(), list(seq_of))
    return tree


def print_tree(tree: dict, node: str | None = None, depth: int = 0):
    node = node or tree["root"]
    tag = ""
    if node in tree["internal"]:
        tag = f"  [внутр. узел, support={tree['support'][node]}]"
    elif node == tree["root"]:
        tag = "  [корень]"
    print("    " + "   " * depth + f"{node}: {tree['seq'][node]}{tag}")
    for ch in tree["children"].get(node, []):
        print_tree(tree, ch, depth + 1)


def demo(germline=None, msa=None):
    from common import banner
    if msa is None:
        import example_data
        import step01_read_input
        import step02_annotate
        import step03_validate
        import step04_group
        import step05_align
        grp = step04_group.group(step03_validate.validate(step02_annotate.annotate(
            step01_read_input.read_input(example_data.AIRR_TSV)))[0])[0]
        germline, msa = grp["germline"], step05_align.align(grp)
    banner("ШАГ 7 — Дерево (по общим мутациям; в проде — IQ-TREE ML)")
    tree = build_tree(germline, msa)
    print_tree(tree)
    print("\n→ seq1 и seq2 делят мутацию поз.8 → общий внутренний узел (клада)")
    return tree


if __name__ == "__main__":
    demo()
