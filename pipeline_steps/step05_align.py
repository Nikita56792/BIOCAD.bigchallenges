"""ШАГ 5 — Выравнивание (MSA) и подготовка к расстояниям.

ЗАЧЕМ:
  Если последовательности разной длины (были вставки/удаления), нужно поставить
  буквы «друг под друга» — это выравнивание (в проде делает MAFFT). Тогда i-я
  колонка у всех — одна и та же позиция, и их можно честно сравнивать.

АЛГОРИТМ выравнивания (демо — Нидлмана–Вунша для двух строк):
  таблица счёта, ход: совпадение +1, несовпадение −1, гэп (пропуск) −2;
  ищем расстановку с максимальным счётом (динамическое программирование).
  В нашем игрушечном примере все длины равны (12) → выравнивание тривиально:
  germline тоже добавляем как строку выравнивания (он корень).

В реальном пайплайне это `biocode.align` (MAFFT linsi).
"""
from __future__ import annotations


def needleman_wunsch(a: str, b: str, match=1, mismatch=-1, gap=-2):
    """Демонстрация: оптимальное попарное выравнивание двух строк."""
    n, m = len(a), len(b)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        F[i][0] = i * gap
    for j in range(1, m + 1):
        F[0][j] = j * gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = F[i - 1][j - 1] + (match if a[i - 1] == b[j - 1] else mismatch)
            F[i][j] = max(diag, F[i - 1][j] + gap, F[i][j - 1] + gap)
    # трейсбек
    i, j, ra, rb = n, m, "", ""
    while i > 0 or j > 0:
        if i > 0 and j > 0 and F[i][j] == F[i - 1][j - 1] + (match if a[i-1] == b[j-1] else mismatch):
            ra, rb, i, j = a[i-1] + ra, b[j-1] + rb, i - 1, j - 1
        elif i > 0 and F[i][j] == F[i - 1][j] + gap:
            ra, rb, i = a[i-1] + ra, "-" + rb, i - 1
        else:
            ra, rb, j = "-" + ra, b[j-1] + rb, j - 1
    return ra, rb, F[n][m]


def align(grp: dict) -> dict[str, str]:
    """Группа → MSA {id: выровненная_строка}. Корень germline тоже включаем."""
    # игрушечный пример: равные длины → строки уже выровнены
    msa = {"GERMLINE": grp["germline"]}
    for m in grp["members"]:
        msa[m["id"]] = m["seq"]
    return msa


def demo(grp=None):
    from common import banner
    if grp is None:
        import step04_group
        grp = step04_group.demo()  # печатает шаг 4 тоже — ок для standalone
    banner("ШАГ 5 — Выравнивание (MSA)")
    print("Демо алгоритма выравнивания (Нидлман–Вунш) на 'CAGT' vs 'CAGTT':")
    ra, rb, score = needleman_wunsch("CAGT", "CAGTT")
    print(f"    {ra}\n    {rb}    счёт={score}  (3 совпадения, 1 гэп)\n")
    msa = align(grp)
    print("MSA группы (равные длины → колонки уже сопоставлены):")
    for k, v in msa.items():
        print(f"  {k:<9} {' '.join(v)}")
    return msa


if __name__ == "__main__":
    demo()
