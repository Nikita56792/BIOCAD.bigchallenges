"""Общие утилиты для пошаговых скриптов (генетический код, регионы, расстояния).

Держим здесь то, что нужно нескольким шагам, чтобы каждый шаг оставался коротким.
Всё — чистый Python, без внешних зависимостей: примеры считаются «руками».
"""
from __future__ import annotations

# ── Стандартный генетический код (кодон → аминокислота, 1 буква) ──────────
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate_codon(codon: str) -> str:
    """Кодон (3 буквы) → аминокислота ('X' если непонятно, напр. с N/гэпом)."""
    return CODON_TABLE.get(codon.upper(), "X")


# ── Раскладка регионов для игрушечного примера (12 нт = 4 кодона) ─────────
# В реальности регионов 7 (FR1-CDR1-FR2-CDR2-FR3-CDR3-FR4), границы ставит
# IMGT по консервативным Cys23 / Trp41 / Cys104 / Trp118. Здесь показываем
# «хвост» V-домена: каркас FR3, петля CDR3 (узнаёт антиген), каркас FR4.
REGION_LAYOUT = [("FR3", 0, 6), ("CDR3", 6, 9), ("FR4", 9, 12)]
CDR_REGIONS = {"CDR1", "CDR2", "CDR3"}


def region_of(pos: int) -> str:
    """Регион по позиции нуклеотида (0-based)."""
    for name, a, b in REGION_LAYOUT:
        if a <= pos < b:
            return name
    return "other"


# ── Мелкие операции над последовательностями ─────────────────────────────
def mutations_vs(ref: str, seq: str) -> list[int]:
    """Позиции (0-based), где seq отличается от ref (равные длины)."""
    return [i for i in range(min(len(ref), len(seq))) if seq[i] != ref[i]]


def apply_mut(seq: str, pos: int, base: str) -> str:
    return seq[:pos] + base + seq[pos + 1:]


def hamming(a: str, b: str) -> int:
    """Расстояние Хэмминга: число различающихся позиций."""
    return sum(1 for x, y in zip(a, b) if x != y)


def classify(child_seq: str, pos: int, ref_base: str) -> str:
    """synonymous | replacement — по кодону в рамке потомка.

    Берём кодон потомка вокруг позиции; предковый кодон = тот же, но с предковым
    нуклеотидом на месте мутации; переводим оба в аминокислоты и сравниваем.
    """
    ci = (pos // 3) * 3
    child_codon = child_seq[ci:ci + 3]
    if len(child_codon) != 3:
        return "unknown"
    within = pos % 3
    ref_codon = child_codon[:within] + ref_base + child_codon[within + 1:]
    aa_child, aa_ref = translate_codon(child_codon), translate_codon(ref_codon)
    if "X" in (aa_child, aa_ref):
        return "unknown"
    return "synonymous" if aa_child == aa_ref else "replacement"


def banner(title: str) -> None:
    print("\n" + "═" * 70 + f"\n {title}\n" + "═" * 70)
