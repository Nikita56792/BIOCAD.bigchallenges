# import pandas as pd

# INPUT_FILE = "BCR_data.tsv"  # <-- меняешь только это имя


# def check_duplicates_by_id(df, out_path="input_id.json"):
#     dup = df[df.duplicated(subset="sequence_id", keep=False)]
#     dup.to_json(out_path, orient="records", force_ascii=False, indent=2)
#     return out_path, len(dup)


# def check_duplicates_by_sequence(df, out_path="input_sequence.json"):
#     dup = df[df.duplicated(subset="sequence", keep=False)]
#     dup.to_json(out_path, orient="records", force_ascii=False, indent=2)
#     return out_path, len(dup)


# df = pd.read_csv(INPUT_FILE, sep="\t")

# path_id, count_id = check_duplicates_by_id(df)
# path_seq, count_seq = check_duplicates_by_sequence(df)

# print(f"Дубликаты по sequence_id: {count_id} строк -> сохранено в {path_id}")
# print(f"Дубликаты по последовательности: {count_seq} строк -> сохранено в {path_seq}")


import pandas as pd
import json
from Bio import Align

INPUT_FILE = "BCR_data.tsv"  # <-- меняешь только это имя

df = pd.read_csv(INPUT_FILE, sep="\t")

print("Выбери вариант обработки:")
print("1 - проверка дубликатов (по id и по последовательности)")
print("2 - выравнивание по V-гену и J-гену (матрицы скоров)")
choice = input("Введи 1 или 2: ").strip()


def check_duplicates_by_id(df, out_path="input_id.json"):
    dup = df[df.duplicated(subset="sequence_id", keep=False)]
    dup.to_json(out_path, orient="records", force_ascii=False, indent=2)
    return out_path, len(dup)


def check_duplicates_by_sequence(df, out_path="input_sequence.json"):
    dup = df[df.duplicated(subset="sequence", keep=False)]
    dup.to_json(out_path, orient="records", force_ascii=False, indent=2)
    return out_path, len(dup)


def build_score_matrix(seqs):
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    n = len(seqs)
    matrix = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            score = aligner.score(seqs[i], seqs[j])
            matrix[i][j] = matrix[j][i] = score
    return matrix


def align_by_gene(df, gene_col, out_path):
    result = {}
    for gene, group in df.groupby(gene_col):
        names = group["sequence_id"].tolist()
        seqs = group["sequence"].tolist()
        if len(names) < 2:
            continue
        result[gene] = {
            "names": names,
            "matrix": build_score_matrix(seqs)
        }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
    return out_path, len(result)


if choice == "1":
    path_id, count_id = check_duplicates_by_id(df)
    path_seq, count_seq = check_duplicates_by_sequence(df)
    print(f"Дубликаты по sequence_id: {count_id} строк -> сохранено в {path_id}")
    print(f"Дубликаты по последовательности: {count_seq} строк -> сохранено в {path_seq}")

elif choice == "2":
    path_v, count_v = align_by_gene(df, "v_call", "input_v_gene.json")
    path_j, count_j = align_by_gene(df, "j_call", "input_j_gene.json")
    print(f"Выравнивание по V-гену: {count_v} групп -> сохранено в {path_v}")
    print(f"Выравнивание по J-гену: {count_j} групп -> сохранено в {path_j}")

else:
    print("Некорректный выбор, введи 1 или 2")