import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


INPUT_FILE = "/home/hellstrom/Загрузки/test_output.csv"  # <-- меняешь только это имя


def choose_column(df, variants, purpose):
    for column in variants:
        if column in df.columns:
            return column

    raise ValueError(
        f"Не найдена колонка для {purpose}. "
        f"Пробовал: {', '.join(variants)}. "
        f"В файле есть: {', '.join(df.columns)}"
    )


def read_input_file(input_file):
    return pd.read_csv(input_file, sep=None, engine="python")


def check_duplicates_by_id(df, out_path="input_id.json"):
    dup = df[df.duplicated(subset="sequence_id", keep=False)]
    dup.to_json(out_path, orient="records", force_ascii=False, indent=2)
    return out_path, len(dup)


def check_duplicates_by_sequence(df, sequence_col, out_path="input_sequence.json"):
    dup = df[df.duplicated(subset=sequence_col, keep=False)]
    dup.to_json(out_path, orient="records", force_ascii=False, indent=2)
    return out_path, len(dup)


def find_mafft():
    mafft_path = shutil.which("mafft")
    if mafft_path is not None:
        return mafft_path

    env_mafft_path = Path(sys.executable).parent / "mafft"
    if env_mafft_path.exists():
        return str(env_mafft_path)

    return None


def write_fasta(records, fasta_path):
    with open(fasta_path, "w", encoding="utf-8") as file:
        for index, sequence in enumerate(records):
            safe_sequence = str(sequence).upper().replace(".", "-")
            file.write(f">seq_{index}\n{safe_sequence}\n")


def run_mafft(records):
    mafft_path = find_mafft()
    if mafft_path is None:
        return None

    with tempfile.TemporaryDirectory(prefix="bcr_mafft_") as temp_dir:
        input_fasta = Path(temp_dir) / "input.fasta"
        output_fasta = Path(temp_dir) / "aligned.fasta"
        write_fasta(records, input_fasta)

        with open(output_fasta, "w", encoding="utf-8") as output_file:
            subprocess.run(
                [mafft_path, "--auto", "--quiet", str(input_fasta)],
                stdout=output_file,
                stderr=subprocess.PIPE,
                text=True,
                check=True,
            )

        return [str(record.seq) for record in SeqIO.parse(output_fasta, "fasta")]


def pairwise_strings(first, second, aligner):
    alignment = aligner.align(first, second)[0]
    first_parts = []
    second_parts = []
    first_position = 0
    second_position = 0

    for first_block, second_block in zip(alignment.aligned[0], alignment.aligned[1]):
        first_start, first_end = map(int, first_block)
        second_start, second_end = map(int, second_block)

        first_gap = first[first_position:first_start]
        second_gap = second[second_position:second_start]

        if first_gap:
            first_parts.append(first_gap)
            second_parts.append("-" * len(first_gap))
        if second_gap:
            first_parts.append("-" * len(second_gap))
            second_parts.append(second_gap)

        first_parts.append(first[first_start:first_end])
        second_parts.append(second[second_start:second_end])
        first_position = first_end
        second_position = second_end

    if first_position < len(first):
        tail = first[first_position:]
        first_parts.append(tail)
        second_parts.append("-" * len(tail))
    if second_position < len(second):
        tail = second[second_position:]
        first_parts.append("-" * len(tail))
        second_parts.append(tail)

    return "".join(first_parts), "".join(second_parts)


def merge_sequence_into_alignment(aligned_records, new_record, aligner):
    old_anchor = str(aligned_records[0].seq)
    ungapped_anchor = old_anchor.replace("-", "")
    new_sequence = str(new_record.seq).replace("-", "")
    new_anchor, aligned_new = pairwise_strings(ungapped_anchor, new_sequence, aligner)

    merged_sequences = ["" for _ in aligned_records]
    new_sequence_parts = []
    old_index = 0
    new_index = 0

    while old_index < len(old_anchor) or new_index < len(new_anchor):
        if old_index < len(old_anchor) and old_anchor[old_index] == "-":
            for index, record in enumerate(aligned_records):
                merged_sequences[index] += str(record.seq)[old_index]
            new_sequence_parts.append("-")
            old_index += 1
        elif new_index < len(new_anchor) and new_anchor[new_index] == "-":
            for index in range(len(aligned_records)):
                merged_sequences[index] += "-"
            new_sequence_parts.append(aligned_new[new_index])
            new_index += 1
        else:
            for index, record in enumerate(aligned_records):
                merged_sequences[index] += str(record.seq)[old_index]
            new_sequence_parts.append(aligned_new[new_index])
            old_index += 1
            new_index += 1

    merged_records = [
        SeqRecord(Seq(sequence), id=record.id, description="")
        for record, sequence in zip(aligned_records, merged_sequences)
    ]
    merged_records.append(SeqRecord(Seq("".join(new_sequence_parts)), id=new_record.id, description=""))
    return merged_records


def run_biopython_msa(records):
    seq_records = [
        SeqRecord(Seq(str(sequence).upper().replace(".", "-")), id=f"seq_{index}", description="")
        for index, sequence in enumerate(records)
    ]
    if len(seq_records) <= 1:
        return [str(record.seq) for record in seq_records]

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -8
    aligner.extend_gap_score = -1

    aligned_records = [seq_records[0]]
    for record in seq_records[1:]:
        aligned_records = merge_sequence_into_alignment(aligned_records, record, aligner)

    return [str(record.seq) for record in aligned_records]


def multiple_align(records):
    if len(records) < 2:
        return records

    aligned = run_mafft(records)
    if aligned is not None:
        return aligned

    return run_biopython_msa(records)


def pair_distance(first, second):
    compared = 0
    different = 0

    for first_letter, second_letter in zip(first, second):
        if first_letter == "N" or second_letter == "N":
            continue
        if first_letter == "-" and second_letter == "-":
            continue

        compared += 1
        if first_letter != second_letter:
            different += 1

    if compared == 0:
        return 0

    return round(different / compared * 100)


def build_distance_matrix(aligned_sequences):
    n = len(aligned_sequences)
    matrix = [[0] * n for _ in range(n)]

    for i in range(n):
        for j in range(i + 1, n):
            distance = pair_distance(aligned_sequences[i], aligned_sequences[j])
            matrix[i][j] = matrix[j][i] = distance

    return matrix


def save_result(result, out_path):
    with open(out_path, "w", encoding="utf-8") as file:
        json.dump(result, file, ensure_ascii=False, indent=2)


def align_by_gene(df, gene_col, sequence_col, out_path):
    result = {}
    groups = [(gene, group) for gene, group in df.groupby(gene_col)]
    total_groups = len(groups)

    for group_number, (gene, group) in enumerate(groups, start=1):
        sequences = group[sequence_col].dropna().astype(str).tolist()
        if len(sequences) < 2:
            continue

        print(
            f"{gene_col}: группа {group_number}/{total_groups} ({gene}), "
            f"последовательностей: {len(sequences)}",
            flush=True,
        )
        aligned_sequences = multiple_align(sequences)
        result[str(gene)] = {
            "names": sequences,
            "matrix": build_distance_matrix(aligned_sequences),
        }
        save_result(result, out_path)

    return out_path, len(result)


def get_choice():
    if len(sys.argv) > 1:
        return sys.argv[1].strip()

    print("Выбери вариант обработки:", flush=True)
    print("1 - проверка дубликатов (по id и по последовательности)", flush=True)
    print("2 - выравнивание по V-гену и J-гену (матрицы скоров)", flush=True)
    return input("Введи 1 или 2 и нажми Enter: ").strip()


def main():
    choice = get_choice()

    if choice not in {"1", "2"}:
        print("Некорректный выбор, введи 1 или 2", flush=True)
        return

    print(f"Читаю файл: {INPUT_FILE}", flush=True)
    df = read_input_file(INPUT_FILE)
    print(f"Загружено строк: {len(df)}", flush=True)

    sequence_col = choose_column(df, ["sequence", "sequence_vdj"], "последовательности")
    v_gene_col = choose_column(df, ["v_call", "v_gene"], "V-гена")
    j_gene_col = choose_column(df, ["j_call", "j_gene"], "J-гена")
    print(
        f"Использую колонки: sequence={sequence_col}, V={v_gene_col}, J={j_gene_col}",
        flush=True,
    )

    if choice == "1":
        path_id, count_id = check_duplicates_by_id(df)
        path_seq, count_seq = check_duplicates_by_sequence(df, sequence_col)
        print(f"Дубликаты по sequence_id: {count_id} строк -> сохранено в {path_id}")
        print(f"Дубликаты по последовательности: {count_seq} строк -> сохранено в {path_seq}")

    elif choice == "2":
        mafft_path = find_mafft()
        if mafft_path is None:
            print("MAFFT не найден, будет использован медленный Python-вариант.", flush=True)
        else:
            print(f"MAFFT найден: {mafft_path}", flush=True)

        path_v, count_v = align_by_gene(df, v_gene_col, sequence_col, "input_v_gene.json")
        path_j, count_j = align_by_gene(df, j_gene_col, sequence_col, "input_j_gene.json")
        print(f"Выравнивание по V-гену: {count_v} групп -> сохранено в {path_v}")
        print(f"Выравнивание по J-гену: {count_j} групп -> сохранено в {path_j}")


if __name__ == "__main__":
    main()
