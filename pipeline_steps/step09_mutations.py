"""ШАГ 9 — Мутации на ветвях + молчащая/значимая (перевод кодона).

АЛГОРИТМ:
  идём по каждому ребру дерева «предок → потомок», сравниваем их
  последовательности → находим позиции-мутации. Для каждой мутации:
    • регион (FR/CDR) по позиции;
    • тип: берём кодон потомка и кодон предка (кодон потомка с предковым
      нуклеотидом), переводим в аминокислоты:
        одинаковые → SYNONYMOUS (молчащая, белок не изменился),
        разные     → REPLACEMENT (значимая, аминокислота изменилась);
    • на внутренней ли ветке (унаследована кладой) и её support.

БИОЛОГИЯ (почему важно):
  много ЗНАЧИМЫХ замен в CDR (высокое R/S) = след антиген-зависимого отбора
  (аффинное созревание — организм подгонял антитело под мишень). В каркасе FR
  значимые замены обычно отбраковываются (белок должен держать форму).

В реальном пайплайне это `biocode.mutations`.
"""
from __future__ import annotations

from common import classify, mutations_vs, region_of


def extract_mutations(tree: dict) -> list[dict]:
    muts = []
    for child, parent in tree["parent"].items():
        pseq, cseq = tree["seq"][parent], tree["seq"][child]
        internal_branch = child in tree["internal"]
        for pos in mutations_vs(pseq, cseq):
            muts.append({
                "branch": f"{parent}→{child}",
                "position": pos + 1,                 # 1-based для показа
                "ref": pseq[pos], "alt": cseq[pos],
                "region": region_of(pos),
                "kind": classify(cseq, pos, pseq[pos]),
                "internal": internal_branch,
                "support": tree["support"].get(child, 0),
            })
    return muts


def demo(tree=None):
    from common import banner
    if tree is None:
        import step07_build_tree
        import step08_ancestral
        tree = step07_build_tree.build_tree(*step08_ancestral._default())
    banner("ШАГ 9 — Мутации на ветвях (+ молчащая/значимая по кодону)")
    muts = extract_mutations(tree)
    print(f"{'ветка':<14}{'поз':>4} {'зам':<5}{'регион':<7}{'тип':<12}{'внутр':<6}support")
    for m in muts:
        print(f"{m['branch']:<14}{m['position']:>4} {m['ref']+'→'+m['alt']:<5}"
              f"{m['region']:<7}{m['kind']:<12}{str(m['internal']):<6}{m['support']}")
    print("\nПример поз.8: кодон GGT→GAT = Gly→Asp = REPLACEMENT (значимая, в CDR3)")
    return muts


if __name__ == "__main__":
    demo()
