"""ОРКЕСТРАТОР — прогоняет все шаги ПОЭТАПНО на игрушечном примере.

Каждый шаг берёт результат предыдущего и печатает свой кусок вычислений.
Запуск:  python run_all.py

Это дидактический двойник настоящего конвейера `biocode.pipeline.process_group`:
файл → разметка → валидация → группы → выравнивание → матрица → дерево →
предки → мутации → ранжирование → уверенные клады.
"""
from __future__ import annotations

import example_data
import step01_read_input as s01
import step02_annotate as s02
import step03_validate as s03
import step04_group as s04
import step05_align as s05
import step06_distance_matrix as s06
import step07_build_tree as s07
import step08_ancestral as s08
import step09_mutations as s09
import step10_rank as s10
import step11_confident_clades as s11
from common import banner


def main():
    banner("BIOCODE — пошаговый прогон конвейера (учебный пример)")

    # 1. читаем «файл»
    records = s01.read_input(example_data.AIRR_TSV)
    print(f"Шаг 1: прочитано {len(records)} записей из AIRR-TSV")

    # 2. размечаем FR/CDR
    records = s02.annotate(records)
    print("Шаг 2: расставлены метки FR3/CDR3/FR4 (границы по якорям Cys/Trp)")

    # 3. валидация
    records, issues = s03.validate(records)
    print(f"Шаг 3: валидация — замечаний: {len(issues)}")

    # 4. группировка + предок
    groups = s04.group(records)
    print(f"Шаг 4: групп по V+J — {len(groups)}")

    # дальше обрабатываем каждую группу (у нас одна)
    for grp in groups:
        banner(f"ГРУППА {grp['key']}  (предок germline = {grp['germline']})")

        msa = s05.align(grp)                                   # 5
        print("Шаг 5: MSA")
        for k, v in msa.items():
            print(f"        {k:<9} {' '.join(v)}")

        D = s06.distance_matrix(msa)                           # 6
        print("Шаг 6: матрица расстояний")
        ids = list(msa)
        print("        " + "".join(f"{i[:7]:>8}" for i in ids))
        for a in ids:
            print(f"        {a[:7]:>7} " + "".join(f"{D[a][b]:>8}" for b in ids))

        tree = s07.build_tree(grp["germline"], msa)            # 7
        print("Шаг 7: дерево")
        s07.print_tree(tree)

        anc = s08.ancestral(tree)                              # 8
        print("Шаг 8: восстановленные предки (внутренние узлы)")
        for node, seq in anc.items():
            print(f"        {node} = {seq}")

        muts = s09.extract_mutations(tree)                     # 9
        print(f"Шаг 9: мутации на ветвях — {len(muts)}")
        for m in muts:
            print(f"        {m['branch']:<14} поз{m['position']:<3} "
                  f"{m['ref']}→{m['alt']}  {m['region']:<5} {m['kind']}")

        cands = s10.rank(muts)                                 # 10
        print("Шаг 10: ранжирование (топ сверху)")
        for i, c in enumerate(cands, 1):
            kind = "replace" if c["replacement"] else "synon"
            print(f"        {i}. поз{c['position']} {c['ref']}→{c['alt']} "
                  f"[{c['region']}/{kind}] скор={c['score']}")

        clades = s11.confident_clades(tree)                    # 11
        print(f"Шаг 11: уверенных клад — {len(clades)}")
        for c in clades:
            dm = ", ".join(f"поз{p} {a}→{b}" for p, a, b in c["defining"])
            print(f"        {c['node']} (support={c['support']}) листья {c['leaves']} | {dm}")

    banner("ГОТОВО — итог: топ-мутация поз.8 G→A (CDR3, значимая, надёжная клада)")


if __name__ == "__main__":
    main()
