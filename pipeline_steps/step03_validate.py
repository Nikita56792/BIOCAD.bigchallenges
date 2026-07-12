"""ШАГ 3 — Проверка данных (валидация).

АЛГОРИТМ — простые проверки, отбрасываем/помечаем плохое:
  1. дубли sequence_id (Counter) — оставляем один;
  2. только ACGT (нет N/мусора) в последовательности;
  3. длина кратна 3 (нуклеотиды идут кодонами — иначе рамка сломана);
  4. нет преждевременного стоп-кодона (TAA/TAG/TGA) в рамке;
  5. группе нужно ≥2 последовательности, иначе дерево не построить.

В реальном пайплайне это `biocode.validate` + dedup в `pipeline.run`.
"""
from __future__ import annotations

from collections import Counter

from common import translate_codon

_ACGT = set("ACGT")


def validate(records: list[dict]) -> tuple[list[dict], list[str]]:
    """Возвращает (очищенные записи, список замечаний)."""
    issues: list[str] = []

    # 1. дубли id
    counts = Counter(r["id"] for r in records)
    seen, cleaned = set(), []
    for r in records:
        if r["id"] in seen:
            issues.append(f"дубль id {r['id']} — пропущен")
            continue
        seen.add(r["id"])
        cleaned.append(r)
    for rid, c in counts.items():
        if c > 1:
            issues.append(f"id {rid} встречался {c} раз")

    # 2-4. посимвольные проверки
    for r in cleaned:
        s = r["seq"]
        bad = set(s) - _ACGT
        if bad:
            issues.append(f"{r['id']}: не-ACGT символы {sorted(bad)}")
        if len(s) % 3 != 0:
            issues.append(f"{r['id']}: длина {len(s)} не кратна 3 (рамка)")
        codons = [s[i:i + 3] for i in range(0, len(s) - 2, 3)]
        for k, c in enumerate(codons[:-1]):          # стоп в середине — плохо
            if translate_codon(c) == "*":
                issues.append(f"{r['id']}: стоп-кодон в кодоне {k+1}")

    # 5. размер группы
    if len(cleaned) < 2:
        issues.append("в группе <2 последовательностей — дерево не построить")
    return cleaned, issues


def demo(records=None):
    from common import banner
    if records is None:
        import step01_read_input
        import step02_annotate
        records = step02_annotate.annotate(
            step01_read_input.read_input(__import__("example_data").AIRR_TSV))
    banner("ШАГ 3 — Валидация")
    cleaned, issues = validate(records)
    if issues:
        print("Замечания:")
        for i in issues:
            print(f"  ⚠ {i}")
    else:
        print("✓ Проблем не найдено:")
        print(f"  {len(cleaned)} записей, все ACGT, длина кратна 3, стоп-кодонов нет")
    return cleaned


if __name__ == "__main__":
    demo()
