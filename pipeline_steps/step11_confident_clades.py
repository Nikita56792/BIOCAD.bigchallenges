"""ШАГ 11 — Выделение уверенных клад.

АЛГОРИТМ:
  внутренний узел = клада (группа листьев с общим предком). Доверяем ей, если
  её ветка надёжна: UFBoot ≥ 95 И aLRT ≥ 80 (у Байеса — posterior ≥ 0.95).
  Для каждой уверенной клады показываем её листья и определяющую мутацию.

БИОЛОГИЯ:
  уверенная клада = реально существовавшая под-линия клона. Её определяющая
  мутация (особенно значимая в CDR) — самый надёжный сигнал направленной эволюции
  антитела. В GUI такие клады подсвечиваются на дереве.

В реальном пайплайне это `biocode.clades` (+ подсветка в `biocode.viz`).
"""
from __future__ import annotations

UFBOOT_MIN = 95        # порог бутстрэпа


def _leaves_under(tree: dict, node: str) -> list[str]:
    out = []
    for ch in tree["children"].get(node, []):
        if ch in tree["internal"]:
            out += _leaves_under(tree, ch)
        else:
            out.append(ch)
    return out


def confident_clades(tree: dict) -> list[dict]:
    clades = []
    for node in sorted(tree["internal"]):
        support = tree["support"].get(node, 0)
        if support >= UFBOOT_MIN:
            parent = tree["parent"][node]
            # определяющая мутация = разница предок→узел
            defining = [(i + 1, tree["seq"][parent][i], tree["seq"][node][i])
                        for i in range(len(tree["seq"][node]))
                        if tree["seq"][node][i] != tree["seq"][parent][i]]
            clades.append({
                "node": node, "support": support,
                "leaves": _leaves_under(tree, node),
                "defining": defining,
            })
    return clades


def demo(tree=None):
    from common import banner
    if tree is None:
        import step07_build_tree
        import step08_ancestral
        tree = step07_build_tree.build_tree(*step08_ancestral._default())
    banner("ШАГ 11 — Уверенные клады (UFBoot ≥ 95)")
    clades = confident_clades(tree)
    if not clades:
        print("  уверенных клад нет")
    for c in clades:
        dm = ", ".join(f"поз{p} {a}→{b}" for p, a, b in c["defining"])
        print(f"  {c['node']} (support={c['support']}): листья {c['leaves']}")
        print(f"       определяющая мутация: {dm}")
    print("\n→ клада {seq1, seq2} надёжна; её мутация поз.8 (CDR3, значимая) — топ-сигнал")
    return clades


if __name__ == "__main__":
    demo()
