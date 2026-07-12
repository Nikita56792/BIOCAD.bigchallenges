"""ШАГ 2 — Разметка FR/CDR (какой нуклеотид к какому региону).

БИОЛОГИЯ (зачем вообще есть границы):
  Вариабельный домен держат КОНСЕРВАТИВНЫЕ аминокислоты-якоря (нумерация IMGT):
    • 1-й цистеин  Cys — позиция 23
    • триптофан    Trp — позиция 41
    • 2-й цистеин  Cys — позиция 104
    • триптофан/фенилаланин Trp/Phe — позиция 118 (мотив W-G-X-G)
  Два цистеина (23 и 104) сшиты дисульфидным мостиком S–S — «скрепка» домена;
  триптофан упакован в ядро. Эти якоря почти не мутируют, поэтому по ним
  надёжно находят петли CDR. ГЛАВНОЕ: CDR3 = участок МЕЖДУ Cys104 и Trp118.

АЛГОРИТМ (счёт по длинам):
  IgBLAST уже нарезал куски (fwr3/cdr3/fwr4). Идём по порядку и копим длину —
  получаем для каждого куска диапазон позиций [start, end). Затем каждому
  нуклеотиду ставим метку региона. Проверка: склейка кусков == sequence_alignment.

В реальном пайплайне это `biocode.annotate` (+ проекция на MSA).
"""
from __future__ import annotations

# Порядок кусков в этом фрагменте V-домена (в полном антителе их 7: FR1..FR4)
_ORDER = ["fwr3", "cdr3", "fwr4"]
_REGION_NAME = {"fwr3": "FR3", "cdr3": "CDR3", "fwr4": "FR4"}


def annotate(records: list[dict]) -> list[dict]:
    """Каждой записи добавляем regions {имя:(start,end)} и labels (по нуклеотидам)."""
    for r in records:
        regions, labels, pos = {}, [], 0
        glued = ""
        for part in _ORDER:
            piece = r[part]
            glued += piece
            regions[_REGION_NAME[part]] = (pos, pos + len(piece))
            labels += [_REGION_NAME[part]] * len(piece)
            pos += len(piece)
        # антигаллюцинация: куски обязаны склеиться в исходную последовательность
        assert glued == r["seq"], f"{r['id']}: склейка кусков != seq"
        r["regions"] = regions
        r["labels"] = labels
    return records


def demo(records=None):
    from common import banner
    if records is None:
        import step01_read_input
        records = step01_read_input.read_input(__import__("example_data").AIRR_TSV)
    banner("ШАГ 2 — Разметка FR/CDR (якоря Cys/Trp → границы, счёт по длинам)")
    records = annotate(records)
    r = records[0]
    print(f"Пример {r['id']}:  fwr3='{r['fwr3']}'  cdr3='{r['cdr3']}'  fwr4='{r['fwr4']}'\n")
    print("  позиция:  " + " ".join(f"{i+1:>2}" for i in range(len(r["seq"]))))
    print("  нуклеот:  " + " ".join(f"{b:>2}" for b in r["seq"]))
    print("  регион :  " + " ".join(f"{x[:2]:>2}" for x in r["labels"]))
    print("\nДиапазоны (0-based):")
    for name, (a, b) in r["regions"].items():
        print(f"  {name}: позиции {a}–{b-1}  (нт {a+1}–{b})")
    print("\n→ петля CDR3 = позиции 7–9 (между условными Cys104 и Trp118) — она узнаёт антиген")
    return records


if __name__ == "__main__":
    demo()
