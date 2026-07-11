import os
import pandas as pd

# ============ ПУТИ (ОБЯЗАТЕЛЬНО поменяй под себя) ============
# <-- УКАЖИ ЗДЕСЬ путь к папке IMGT_V-QUEST_reference_directory/Homo_sapiens/IG на своём компьютере
IMGT_DIR = r"C:\Users\user\workspace\py\sirius_BioCad\IMGT_V-QUEST_reference_directory\IMGT_V-QUEST_reference_directory\Homo_sapiens\IG"
V_FASTA = os.path.join(IMGT_DIR, "IGHV.fasta")
J_FASTA = os.path.join(IMGT_DIR, "IGHJ.fasta")

INPUT_FILE = "BCR_data.tsv"  # <-- УКАЖИ ЗДЕСЬ имя/путь своего исходного файла с BCR-данными
OUTPUT_FILE = "BCR_data_filtered.tsv"  # <-- ЗДЕСЬ можно поменять имя выходного файла, если нужно

MIN_JUNCTION = 15
MAX_JUNCTION = 100
V_MIN_FRACTION = 0.5


def read_germline_lengths(path):
    lengths = {}
    name = None
    chunks = []

    def flush():
        if name is not None:
            lengths[name] = len("".join(chunks))

    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                parts = line[1:].split("|")
                name = parts[1].strip() if len(parts) > 1 else parts[0].strip()
                chunks = []
            else:
                chunks.append(line)
        flush()
    return lengths


def primary_gene(call_str):
    if pd.isna(call_str) or not str(call_str).strip():
        return None
    return str(call_str).split(",")[0].strip()


def lookup_length(gene_name, lengths_dict):
    """Ищет длину гена. Сначала точное совпадение, потом — без учёта аллели (*01, *02...)."""
    if gene_name is None:
        return None
    if gene_name in lengths_dict:
        return lengths_dict[gene_name]

    # fallback: искать без учёта конкретной аллели (до символа *)
    base = gene_name.split("*")[0]
    candidates = [v for k, v in lengths_dict.items() if k.split("*")[0] == base]
    if candidates:
        return sum(candidates) / len(candidates)  # средняя длина по всем аллелям гена
    return None


def read_input(path):
    ext = os.path.splitext(path)[1].lower()
    sep = "\t" if ext == ".tsv" else ","
    return pd.read_csv(path, sep=sep)


def check_row(row, v_lengths, j_lengths, reasons):
    v_gene = primary_gene(row.get("v_call"))
    j_gene = primary_gene(row.get("j_call"))
    seq = row.get("sequence")

    if not isinstance(seq, str) or not seq:
        reasons["нет последовательности"] += 1
        return False
    if v_gene is None or j_gene is None:
        reasons["нет v_call/j_call"] += 1
        return False

    v_len = lookup_length(v_gene, v_lengths)
    j_len = lookup_length(j_gene, j_lengths)
    if v_len is None:
        reasons["V-ген не найден в справочнике"] += 1
        return False
    if j_len is None:
        reasons["J-ген не найден в справочнике"] += 1
        return False

    min_expected = V_MIN_FRACTION * v_len + MIN_JUNCTION + j_len
    max_expected = v_len + MAX_JUNCTION + j_len

    if not (min_expected <= len(seq) <= max_expected):
        reasons["длина вне ожидаемого диапазона"] += 1
        return False

    return True


def main():
    print("Читаю germline-справочники (только длины)...")
    v_lengths = read_germline_lengths(V_FASTA)
    j_lengths = read_germline_lengths(J_FASTA)
    print(f"V-генов: {len(v_lengths)}, J-генов: {len(j_lengths)}")
    print("Пример ключей из V-справочника:", list(v_lengths.keys())[:5])

    print("Читаю входной файл...")
    df = read_input(INPUT_FILE)
    total_before = len(df)
    print("Пример значений v_call в твоих данных:", df["v_call"].dropna().unique()[:5])

    df = df.drop_duplicates(subset="sequence", keep="first")
    after_dedup = len(df)

    from collections import Counter
    reasons = Counter()
    mask = df.apply(lambda row: check_row(row, v_lengths, j_lengths, reasons), axis=1)
    df_valid = df[mask]
    after_length_filter = len(df_valid)

    print(f"\nВсего было: {total_before}")
    print(f"После удаления дубликатов: {after_dedup} (убрано {total_before - after_dedup})")
    print(f"После проверки длины: {after_length_filter} (убрано {after_dedup - after_length_filter})")
    print("\nПричины отбраковки:")
    for reason, count in reasons.most_common():
        print(f"  {reason}: {count}")

    df_valid.to_csv(OUTPUT_FILE, sep="\t", index=False)
    print(f"\nГотово! Отфильтрованные данные сохранены в {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
