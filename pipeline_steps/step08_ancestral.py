"""ШАГ 8 — Реконструкция предков (ancestral state reconstruction, ASR).

ЗАЧЕМ:
  чтобы понять, НА КАКОЙ ВЕТКЕ появилась мутация, нужно знать последовательности
  ВНУТРЕННИХ узлов (предков), которых мы не наблюдали. Тогда мутация ветки =
  разница «последовательность предка → последовательность потомка».

АЛГОРИТМ:
  в нашем построении (шаг 7) внутренний узел уже получил последовательность =
  предок + мутации, определяющие путь к нему. Это и есть реконструкция методом
  экономии (parsimony): внутренний узел несёт ровно общие мутации своей клады.
  В проде IQ-TREE делает это вероятностно (`--ancestral`, маргинальная ASR).

Здесь просто извлекаем и показываем восстановленные последовательности предков.
"""
from __future__ import annotations


def ancestral(tree: dict) -> dict[str, str]:
    """Вернуть {внутренний_узел: восстановленная_последовательность}."""
    return {n: tree["seq"][n] for n in sorted(tree["internal"])}


def demo(tree=None):
    from common import banner
    if tree is None:
        import step07_build_tree
        tree = step07_build_tree.build_tree(*_default())
    banner("ШАГ 8 — Реконструкция предков (внутренние узлы)")
    anc = ancestral(tree)
    if not anc:
        print("  внутренних узлов нет (все листья от корня)")
    for node, seq in anc.items():
        par = tree["parent"][node]
        print(f"  {node} (предок клады) = {seq}   ← от {par}: {tree['seq'][par]}")
    print("\n→ N1 = germline с мутацией поз.8 (G→A): предок пары seq1/seq2")
    return anc


def _default():
    import example_data
    import step01_read_input
    import step02_annotate
    import step03_validate
    import step04_group
    import step05_align
    grp = step04_group.group(step03_validate.validate(step02_annotate.annotate(
        step01_read_input.read_input(example_data.AIRR_TSV)))[0])[0]
    return grp["germline"], step05_align.align(grp)


if __name__ == "__main__":
    demo()
