"""Игрушечный вход — как реальный файл IgBLAST/AIRR, только маленький.

Одна клональная семья (V=IGHV3-23, J=IGHJ4): предок germline + 4 антитела,
по 12 нуклеотидов (4 кодона). Колонки — как в настоящем `BCR_data.tsv`:
sequence_alignment (нуклеотиды антитела), germline_alignment (предок),
fwr3/cdr3/fwr4 (уже нарезанные куски — их склейка = sequence_alignment).

Мутации относительно предка GCCACTGGTTAC:
  seq1: поз.8 G→A                (CDR3)
  seq2: поз.8 G→A + поз.12 C→T   (CDR3 + FR4)
  seq3: поз.3 C→G                (FR3)
  seq4: поз.9 T→A                (CDR3)
"""
from __future__ import annotations

GERMLINE = "GCCACTGGTTAC"        # предок (невырожденная V-D-J рекомбинация)

# «Файл» AIRR-TSV (строкой) — ровно то, что читаем в step01
_COLS = ["sequence_id", "v_call", "j_call", "sequence_alignment",
         "germline_alignment", "fwr3", "cdr3", "fwr4",
         "productive", "locus", "c_gene", "duplicate_count"]

_ROWS = [
    ["seq1", "IGHV3-23*01", "IGHJ4*02", "GCCACTGATTAC", GERMLINE,
     "GCCACT", "GAT", "TAC", "T", "IGH", "IGHG1", "5"],
    ["seq2", "IGHV3-23*01", "IGHJ4*02", "GCCACTGATTAT", GERMLINE,
     "GCCACT", "GAT", "TAT", "T", "IGH", "IGHG1", "3"],
    ["seq3", "IGHV3-23*01", "IGHJ4*02", "GCGACTGGTTAC", GERMLINE,
     "GCGACT", "GGT", "TAC", "T", "IGH", "IGHG1", "8"],
    ["seq4", "IGHV3-23*01", "IGHJ4*02", "GCCACTGGATAC", GERMLINE,
     "GCCACT", "GGA", "TAC", "T", "IGH", "IGHG1", "2"],
]

# Готовый TSV-текст (табы), как если бы прочитали файл с диска
AIRR_TSV = "\n".join("\t".join(row) for row in [_COLS] + _ROWS)


def write_example_tsv(path: str) -> str:
    """Записать пример на диск (чтобы step01 читал настоящий файл)."""
    with open(path, "w", encoding="utf-8") as f:
        f.write(AIRR_TSV + "\n")
    return path
