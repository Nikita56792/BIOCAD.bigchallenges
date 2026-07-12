"""ШАГ 1 — Чтение файла (AIRR-TSV) → записи.

АЛГОРИТМ:
  1. читаем TSV (табличный текст): первая строка — заголовки колонок;
  2. каждую следующую строку кладём в словарь {колонка: значение};
  3. достаём нужные поля: ген V и J (из v_call/j_call — до звёздочки),
     нуклеотиды антитела (sequence_alignment), предка (germline_alignment),
     куски fwr3/cdr3/fwr4, изотип (c_gene), число копий (duplicate_count).

В реальном пайплайне это `biocode.io.read_airr_tsv`.
"""
from __future__ import annotations

import csv
import io


def read_input(airr_tsv: str) -> list[dict]:
    """TSV-текст → список записей-словарей."""
    reader = csv.DictReader(io.StringIO(airr_tsv), delimiter="\t")
    records = []
    for row in reader:
        records.append({
            "id": row["sequence_id"],
            "v_gene": row["v_call"].split("*")[0],   # IGHV3-23*01 → IGHV3-23
            "j_gene": row["j_call"].split("*")[0],
            "seq": row["sequence_alignment"],
            "germline": row["germline_alignment"],
            "fwr3": row["fwr3"], "cdr3": row["cdr3"], "fwr4": row["fwr4"],
            "isotype": row["c_gene"],
            "duplicate_count": int(row["duplicate_count"]),
        })
    return records


def demo():
    from common import banner
    import example_data
    banner("ШАГ 1 — Чтение файла AIRR-TSV")
    print("Файл на входе (как на диске):\n")
    print(example_data.AIRR_TSV)
    records = read_input(example_data.AIRR_TSV)
    print(f"\nПрочитано записей: {len(records)}\n")
    for r in records:
        print(f"  {r['id']}: V={r['v_gene']} J={r['j_gene']} "
              f"seq={r['seq']} копий={r['duplicate_count']}")
    return records


if __name__ == "__main__":
    demo()
