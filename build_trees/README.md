# build_trees.sh

Скрипт строит филогенетические деревья по FASTA-выравниваниям через IQ-TREE.

## Требования

- [Miniconda](https://docs.anaconda.com/miniconda/) (или Anaconda)

## Использование

```bash
./build_trees.sh
```

Скрипт сам создаст conda-окружение `trees_building_env`, установит `iqtree` и запустит его для всех `.fa/.fasta/.fas/.aln` файлов из папки `aligned_sequences/`.

## Что делает

- Читает каждый FASTA-файл из `aligned_sequences/`
- Запускает IQ-TREE с параметрами:

  ```
  -m MFP      ModelFinder Plus (подбор модели)
  -B 1000     UFBoot2 (1000 реплик)
  -alrt 1000  SH-aLRT (1000 реплик)
  -T AUTO     число потоков
  -redo       перезапись старых файлов
  ```

- Результаты сохраняет в `trees/<имя_файла>/`

## Вход/выход

```
aligned_sequences/  →  trees/
  file1.fasta           file1/
  file2.fasta           file2/
```

Вся работа происходит внутри conda-окружения `trees_building_env`. Окружение создаётся один раз, при повторных запусках переиспользуется.
