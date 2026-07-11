# visualize_trees.sh

Визуализирует филогенетические деревья в интерактивный HTML.

## Требования

- [Miniconda](https://docs.anaconda.com/miniconda/)

## Использование

```bash
./visualize_trees.sh              # деревья из trees/ → trees_visualization/
./visualize_trees.sh mrbayes      # деревья из mrbayes/ → mrbayes_visualization/
./visualize_trees.sh /путь/до/папки
```

## Что делает

- Находит все `.treefile` (IQ-TREE) и `.con.tre`/`.nex.con.tre` (MrBayes) рекурсивно
- Автоматически определяет источник:
  - **IQ-TREE** — показывает UFBoot / SH-aLRT на узлах
  - **MrBayes** — показывает posterior probability (PP) на узлах
- Рисует дерево через toytree с цветовой кодировкой поддержек
- Сохраняет интерактивный HTML (SVG + zoom/pan)

## Цвета узлов

| Источник | Высокая | Средняя | Низкая |
|---|---|---|---|
| IQ-TREE | зелёный (≥80) | жёлтый (≥50) | красный (<50) |
| MrBayes | зелёный (≥0.95) | жёлтый (≥0.80) | красный (<0.80) |
