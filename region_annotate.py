#!/usr/bin/env python3
"""
region_annotate.py — разметка каркасных (FR) и гипервариабельных (CDR) участков
антител для визуализации на выравнивании / дереве.

Задача (Спринт 2, Miro): «как в сиквенсах определять fr/cdr … чтобы это можно было
визуализировать». Здесь реализован ТОЧНЫЙ, без внешних зависимостей путь для наших
AIRR-данных, плюс описан запасной путь для «голых» FASTA.

--------------------------------------------------------------------------------
КАК ЭТО РАБОТАЕТ (что за «алгоритм» разметки)
--------------------------------------------------------------------------------
Наши данные (BCR_data.tsv, формат AIRR от IgBLAST/Cell Ranger) УЖЕ содержат
столбцы участков: fwr1, cdr1, fwr2, cdr2, fwr3, cdr3, fwr4. Проверено на данных:
их конкатенация в этом порядке ПОБУКВЕННО совпадает с `sequence_alignment`
(IMGT-выравнивание V(D)J) у ~94% продуктивных IGH-строк. Значит:

  • границы FR/CDR = кумулятивные длины столбцов участков в координатах
    `sequence_alignment` — точно, без ANARCI/IgBLAST на нашей стороне;
  • благодаря IMGT-нумерации границы FR1–FR3 ОДИНАКОВЫ у всех
    последовательностей одного V-гена (напр. IGHV1-18: FR1 0–78, CDR1 78–114,
    FR2 114–165, CDR2 165–195, FR3 195–312), меняется только длина CDR3.

Поэтому рабочей последовательностью для FR/CDR-разметки берём `sequence_alignment`
(она IMGT-заякорена), а метку участка «приклеиваем» к каждому нуклеотиду. После
любого выравнивания (MAFFT) метки едут вместе с остатками — см. project_onto_msa().

Запасной путь для FASTA без AIRR-аннотации (напр. чужие данные): прогнать IgBLAST
(даёт те же fwr*/cdr* столбцы) или ANARCI/IMGT-нумерацию — готовые обёртки лежат в
../structural_platform/predict/ (sequences.py + regions.py).
--------------------------------------------------------------------------------

Примеры:
  # разметить группу по V+J гену и получить HTML/TSV
  python EDU/region_annotate.py --tsv EDU/data/BCR_data.tsv \
      --where v_gene=IGHV1-18 --where j_gene=IGHJ4 \
      --out-prefix EDU/results/regions_ighv1-18_ighj4

  # разметить группу, заданную FASTA-файлом id-шников (напр. из anotherpipeline)
  python EDU/region_annotate.py --tsv EDU/data/BCR_data.tsv \
      --ids-from EDU/anotherpipeline/part_1/IGHV1-18_01_IGHJ4_02_aligned.fasta \
      --out-prefix EDU/results/regions_group1
"""
from __future__ import annotations

import argparse
import csv
import html
import sys
from collections import Counter
from pathlib import Path

# столбцы участков в порядке 5'→3' и их «человеческие» метки
AIRR_REGIONS = ["fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4"]
LABEL = {"fwr1": "FR1", "cdr1": "CDR1", "fwr2": "FR2", "cdr2": "CDR2",
         "fwr3": "FR3", "cdr3": "CDR3", "fwr4": "FR4"}
ORDER = ["FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4"]
IS_CDR = {"CDR1", "CDR2", "CDR3"}

# цвета: FR — приглушённые, CDR — яркие (CDR3 самый заметный)
COLORS = {
    "FR1": "#e8edf3", "FR2": "#dbe3ec", "FR3": "#cfd9e6", "FR4": "#c3cfe0",
    "CDR1": "#f4c542", "CDR2": "#f08a3c", "CDR3": "#d94f3d", "-": "#ffffff",
}
GAP_CHARS = "-."


# ─────────────────────────── ядро разметки ────────────────────────────────

def region_spans(row: dict) -> tuple[list[tuple[str, int, int]], bool]:
    """
    Границы участков (region_label, start, end) в координатах sequence_alignment
    (с IMGT-гэпами). ok=True, если конкатенация участков побуквенно совпала с
    sequence_alignment (т.е. разметке можно доверять на 100%).
    """
    spans, off = [], 0
    for col in AIRR_REGIONS:
        piece = row.get(col) or ""
        spans.append((LABEL[col], off, off + len(piece)))
        off += len(piece)
    concat = "".join((row.get(c) or "") for c in AIRR_REGIONS)
    ok = concat == (row.get("sequence_alignment") or "")
    return spans, ok


def labeled_residues(row: dict) -> tuple[str, list[str]]:
    """
    Ungapped-последовательность sequence_alignment + метка участка на КАЖДЫЙ
    нуклеотид. Метки «прилеплены» к остаткам → переживают любое выравнивание.
    """
    seq_chars, labels = [], []
    for col in AIRR_REGIONS:
        piece = row.get(col) or ""
        for ch in piece:
            if ch in GAP_CHARS:
                continue  # IMGT-гэп — это не остаток
            seq_chars.append(ch.upper())
            labels.append(LABEL[col])
    return "".join(seq_chars), labels


def project_onto_msa(labeled: dict[str, list[str]],
                     msa: dict[str, str]) -> list[dict]:
    """
    Проецирует метки участков на колонки готового MSA (напр. вывод MAFFT).
    labeled: id → список меток на каждый НЕгэповый остаток (из labeled_residues).
    msa:     id → строка выравнивания (с '-').
    Возвращает по колонке: доминирующий участок, чистоту (purity), покрытие.
    Метки едут с остатками, поэтому проекция точная независимо от расстановки гэпов.
    """
    width = max((len(s) for s in msa.values()), default=0)
    cols = [Counter() for _ in range(width)]
    for sid, aligned in msa.items():
        labs = labeled.get(sid)
        if not labs:
            continue
        k = 0
        for c, ch in enumerate(aligned):
            if ch in GAP_CHARS:
                continue
            if k < len(labs):
                cols[c][labs[k]] += 1
            k += 1
    track = []
    for c, cnt in enumerate(cols):
        total = sum(cnt.values())
        if total == 0:
            track.append({"column": c, "region": "-", "purity": 0.0, "coverage": 0})
        else:
            region, n = cnt.most_common(1)[0]
            track.append({"column": c, "region": region,
                          "purity": round(n / total, 3), "coverage": total})
    return track


# ─────────────────────────── загрузка групп ───────────────────────────────

def read_ids_from_fasta(path: str) -> list[str]:
    ids = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            ids.append(line[1:].strip().split()[0])
    return ids


def load_group(tsv: str, where: dict[str, str] | None, ids: set[str] | None,
               igh_productive: bool = True) -> list[dict]:
    rows = []
    with open(tsv, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if ids is not None and row.get("sequence_id") not in ids:
                continue
            if where:
                if any((row.get(k) or "") != v for k, v in where.items()):
                    continue
            if igh_productive and ids is None:
                if row.get("locus") != "IGH":
                    continue
                if str(row.get("productive")).lower() not in ("t", "true", "1"):
                    continue
            rows.append(row)
    return rows


# ─────────────────────────── визуализация ─────────────────────────────────

def render_html(rows: list[dict], title: str, max_seqs: int = 80) -> str:
    """
    Самодостаточный HTML: цветная FR/CDR-раскладка в IMGT-координатах
    (sequence_alignment). FR1–FR3 выровнены по столбцам у всех строк, CDR3
    ragged — это и есть «зоны», по которым идёт гипермутагенез.
    """
    shown = rows[:max_seqs]
    width = max((len(r.get("sequence_alignment") or "") for r in shown), default=0)

    # консенсус-трек по IMGT-колонкам (левое выравнивание)
    col_counts = [Counter() for _ in range(width)]
    for r in shown:
        pos = 0
        for col in AIRR_REGIONS:
            for ch in (r.get(col) or ""):
                if pos < width:
                    col_counts[pos][LABEL[col]] += 1
                pos += 1
    track = []
    for cnt in col_counts:
        track.append(cnt.most_common(1)[0][0] if cnt else "-")

    def strip_row(cells):
        return "".join(
            f'<span class="c" style="background:{COLORS.get(lbl, "#fff")}">'
            f'{html.escape(ch)}</span>' for ch, lbl in cells)

    body = []
    # трек-строка
    body.append('<div class="lbl">FR/CDR</div><div class="seq">' +
                "".join(f'<span class="c" style="background:{COLORS[t]}"> </span>'
                        for t in track) + "</div>")
    for r in shown:
        cells, pos = [], 0
        for col in AIRR_REGIONS:
            for ch in (r.get(col) or ""):
                cells.append((ch, LABEL[col]))
                pos += 1
        sid = html.escape((r.get("sequence_id") or "")[:22])
        body.append(f'<div class="lbl">{sid}</div><div class="seq">{strip_row(cells)}</div>')

    legend = " ".join(
        f'<span class="lg" style="background:{COLORS[k]}">{k}</span>' for k in ORDER)

    return f"""<!doctype html><meta charset="utf-8"><title>{html.escape(title)}</title>
<style>
 body{{font-family:Manrope,system-ui,sans-serif;background:#0f1420;color:#e8edf3;margin:0;padding:18px}}
 h1{{font-size:16px;margin:0 0 4px}} .sub{{color:#9fb0c8;font-size:12px;margin-bottom:12px}}
 .legend{{margin:8px 0 14px}} .lg{{color:#111;padding:2px 8px;border-radius:10px;font-size:12px;font-weight:700;margin-right:6px}}
 .grid{{display:grid;grid-template-columns:max-content 1fr;gap:0 10px;overflow-x:auto;white-space:nowrap}}
 .lbl{{font:11px/14px ui-monospace,monospace;color:#9fb0c8;text-align:right;padding:1px 0}}
 .seq{{font:12px/14px ui-monospace,monospace}} .c{{display:inline-block;width:8px;text-align:center;color:#10151f}}
</style>
<h1>{html.escape(title)}</h1>
<div class="sub">IMGT-координаты (sequence_alignment) · показано {len(shown)} из {len(rows)} последовательностей · ширина {width} колонок</div>
<div class="legend">{legend}</div>
<div class="grid">{''.join(body)}</div>
"""


# ─────────────────────────────── CLI ──────────────────────────────────────

def main(argv=None):
    ap = argparse.ArgumentParser(description="Разметка FR/CDR по AIRR-данным и её визуализация.")
    ap.add_argument("--tsv", required=True, help="AIRR TSV (BCR_data.tsv)")
    ap.add_argument("--where", action="append", default=[], metavar="col=value",
                    help="фильтр по столбцу (можно несколько), напр. v_gene=IGHV1-18")
    ap.add_argument("--ids-from", help="FASTA, из заголовков которого брать sequence_id (напр. группа anotherpipeline)")
    ap.add_argument("--out-prefix", required=True, help="префикс для .regions.tsv / .regions.html")
    ap.add_argument("--max-seqs", type=int, default=80, help="сколько последовательностей рисовать в HTML")
    args = ap.parse_args(argv)

    where = dict(kv.split("=", 1) for kv in args.where)
    ids = set(read_ids_from_fasta(args.ids_from)) if args.ids_from else None
    rows = load_group(args.tsv, where or None, ids)
    if not rows:
        print("Не найдено ни одной последовательности по заданным фильтрам.", file=sys.stderr)
        return 1

    ok_n = sum(region_spans(r)[1] for r in rows)
    out = Path(args.out_prefix)
    out.parent.mkdir(parents=True, exist_ok=True)

    # per-column consensus track (IMGT coords)
    width = max(len(r.get("sequence_alignment") or "") for r in rows)
    col_counts = [Counter() for _ in range(width)]
    for r in rows:
        pos = 0
        for col in AIRR_REGIONS:
            for _ in (r.get(col) or ""):
                if pos < width:
                    col_counts[pos][LABEL[col]] += 1
                pos += 1
    tsv_path = out.with_suffix(".regions.tsv")
    with open(tsv_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["imgt_column", "region", "purity", "coverage"])
        for c, cnt in enumerate(col_counts):
            tot = sum(cnt.values())
            reg, n = cnt.most_common(1)[0] if tot else ("-", 0)
            w.writerow([c, reg, round(n / tot, 3) if tot else 0.0, tot])

    html_path = out.with_suffix(".regions.html")
    title = "FR/CDR: " + (", ".join(f"{k}={v}" for k, v in where.items())
                          or (args.ids_from and Path(args.ids_from).name) or "группа")
    html_path.write_text(render_html(rows, title, args.max_seqs), encoding="utf-8")

    print(f"Последовательностей в группе: {len(rows)}  (точная разметка подтверждена: {ok_n}/{len(rows)})")
    print(f"Записано: {tsv_path}")
    print(f"Записано: {html_path}  (открыть в браузере)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
