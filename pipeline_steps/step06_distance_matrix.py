"""ШАГ 6 — Матрица попарных расстояний (Хэмминга).

АЛГОРИТМ:
  для каждой пары последовательностей считаем расстояние Хэмминга =
  число колонок, где буквы разные. Складываем в симметричную матрицу.
  Это «сырое» число различий — быстрая оценка, кто на кого похож.

В реальном пайплайне матрицу расстояний считает MAFFT/IQ-TREE внутри;
здесь показываем её явно (в проде — вспомогательный шаг, для эвристик/heatmap).
"""
from __future__ import annotations

from common import hamming


def distance_matrix(msa: dict[str, str]) -> dict[str, dict[str, int]]:
    ids = list(msa)
    D = {a: {} for a in ids}
    for a in ids:
        for b in ids:
            D[a][b] = hamming(msa[a], msa[b])
    return D


def demo(msa=None):
    from common import banner
    if msa is None:
        import step05_align
        msa = step05_align.align(__import__("step04_group").group(
            __import__("step03_validate").validate(
                __import__("step02_annotate").annotate(
                    __import__("step01_read_input").read_input(
                        __import__("example_data").AIRR_TSV)))[0])[0])
    banner("ШАГ 6 — Матрица расстояний Хэмминга")
    D = distance_matrix(msa)
    ids = list(msa)
    head = "".join(f"{i[:8]:>9}" for i in ids)
    print(f"{'':>9}{head}")
    for a in ids:
        row = "".join(f"{D[a][b]:>9}" for b in ids)
        print(f"{a[:8]:>9}{row}")
    print("\nПример: GERMLINE↔seq2 = 2 (различия в поз.8 и поз.12)")
    return D


if __name__ == "__main__":
    demo()
