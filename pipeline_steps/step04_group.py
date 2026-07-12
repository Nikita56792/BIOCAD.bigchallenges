"""ШАГ 4 — Группировка по генам (V+J) и выбор предка (germline).

БИОЛОГИЯ:
  Антитела с одинаковыми генами V и J — из одной B-клеточной линии (клон).
  Их и надо сравнивать между собой: у них общий предок — germline
  (невырожденная V-D-J рекомбинация ДО соматических мутаций). Germline
  ставим КОРНЕМ дерева (outgroup) — он задаёт направление «предок → зрелое».

АЛГОРИТМ:
  ключ = (v_gene, j_gene); складываем записи в словарь по ключу.
  Для каждой группы germline берём из колонки germline_alignment.

В реальном пайплайне это `biocode.grouping.group_records`.
"""
from __future__ import annotations

from collections import defaultdict


def group(records: list[dict]) -> list[dict]:
    """Список записей → список групп {key, germline, members, outgroup_id}."""
    buckets: dict[tuple, list[dict]] = defaultdict(list)
    for r in records:
        buckets[(r["v_gene"], r["j_gene"])].append(r)

    groups = []
    for (v, j), members in buckets.items():
        germ = members[0]["germline"]           # одинаков для всей V+J-семьи
        groups.append({
            "key": f"{v}_{j}",
            "germline": germ,
            "outgroup_id": "GERMLINE",
            "members": members,
        })
    return groups


def demo(records=None):
    from common import banner
    if records is None:
        import step01_read_input
        import step02_annotate
        import step03_validate
        records = step03_validate.validate(step02_annotate.annotate(
            step01_read_input.read_input(__import__("example_data").AIRR_TSV)))[0]
    banner("ШАГ 4 — Группировка по V+J и предок (germline = корень)")
    groups = group(records)
    for g in groups:
        print(f"Группа {g['key']}:")
        print(f"  предок (germline / корень) : {g['germline']}")
        print(f"  членов: {len(g['members'])} → {[m['id'] for m in g['members']]}")
    return groups


if __name__ == "__main__":
    demo()
