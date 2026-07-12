# pipeline_steps — конвейер по шагам (учебный, «руками»)

Каждый алгоритм классического пайплайна BIOCODE вынесен в **отдельный файл**.
Чистый Python, без внешних зависимостей — всё считается на маленьком примере
(1 клональная семья: предок `germline` + 4 антитела по 12 нуклеотидов), чтобы
можно было проследить вычисления вручную. Это дидактический двойник
продакшн-пакета [`biocode`](../biocode/) (там те же шаги, но MAFFT + IQ-TREE/MrBayes).

## Как запускать

```bash
cd EDU/pipeline_steps

# весь конвейер поэтапно (оркестратор):
python run_all.py

# любой шаг по отдельности (печатает свой кусок вычислений):
python step01_read_input.py
python step02_annotate.py
...
python step11_confident_clades.py
```
Зависимостей нет — подойдёт любой Python 3.9+ (даже без conda-окружения).

## Шаги (файл → что делает → аналог в проде)

| # | Файл | Алгоритм | В проде |
|---|---|---|---|
| — | `common.py` | генетический код, регионы, Хэмминг, классификация кодона | — |
| — | `example_data.py` | игрушечный AIRR-TSV (предок + 4 антитела) | `data/BCR_data.tsv` |
| 1 | `step01_read_input.py` | чтение TSV → записи | `biocode.io` |
| 2 | `step02_annotate.py` | FR/CDR по якорям **Cys/Trp**, счёт по длинам | `biocode.annotate` |
| 3 | `step03_validate.py` | дубли, ACGT, рамка, стоп-кодоны | `biocode.validate` |
| 4 | `step04_group.py` | группировка по V+J, предок = корень | `biocode.grouping` |
| 5 | `step05_align.py` | MSA (демо Нидлмана–Вунша) | `biocode.align` (MAFFT) |
| 6 | `step06_distance_matrix.py` | попарный Хэмминг | внутри IQ-TREE |
| 7 | `step07_build_tree.py` | дерево по общим мутациям | `biocode.trees.iqtree` (ML) / `mrbayes` (NEXUS) |
| 8 | `step08_ancestral.py` | реконструкция предков | IQ-TREE `--ancestral` |
| 9 | `step09_mutations.py` | мутации ветвей + молчащая/значимая | `biocode.mutations` |
| 10 | `step10_rank.py` | композитный скор (5 признаков) | `biocode.ranking` |
| 11 | `step11_confident_clades.py` | уверенные клады (UFBoot≥95) | `biocode.clades` / `viz` |
| — | `run_all.py` | оркестратор — всё поэтапно | `biocode.pipeline` |

## Что должно получиться (итог примера)

Топ-мутация — **поз.8 G→A**: значимая замена (Gly→Asp) в петле **CDR3**, на
надёжной внутренней ветке (клада `{seq1, seq2}`). Это и есть признак
антиген-зависимого отбора — кандидат в «полезные» мутации.

Подробный текстовый разбор с биологией (Cys/Trp, дисульфидный мостик, R/S-отбор,
что делает ML/бутстрэп) — в [../docs/PIPELINE_WALKTHROUGH.md](../docs/PIPELINE_WALKTHROUGH.md).
