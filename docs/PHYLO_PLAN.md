# План: движок филогенетики и анализа мутаций (BIOCODE core)

> Живой чеклист. Отмечаем `[x]` по мере готовности. Ведётся вместе с
> [PHYLO_ARCHITECTURE.md](PHYLO_ARCHITECTURE.md). Область — научное ядро
> `EDU/biocode/` (не GUI-редизайн из `PLAN.md`, не Пайплайн B).
>
> Соответствие задачам Спринта 2 (вайтборд + Miro): аннотация V/D/J → группы →
> MSA → IQ-TREE (ML) + MrBayes (Байес) → сравнение → предки/мутации → метрики
> значимости → уверенные клады → таблица мутаций. Плюс backlog Miro
> (валидация файла, длины, кросс-платформа). Легенда: `[x]` готово ·
> `[~]` частично · `[ ]` не начато.

Прогресс блоков: **B0–B15 ▓ (готовы и протестированы) · B14 в основном ▓ · B16 покрытие растёт ▒**
Полный конвейер работает одной командой `python -m biocode run [--bayes]`: загрузка →
валидация → аннотация/группы/germline → MSA → ML(IQ-TREE)+ASR → [Bayes(MrBayes) +
сравнение ML↔Bayes] → мутации → ранжирование → уверенные клады → отчёты
(mutations.tsv, candidates.tsv, report.json, manifest.json, summary.html) +
графики (tree.png, regions.png). Проверено на реальных данных; **20 юнит-тестов зелёные**.
Готов и протестирован **весь ML-продукт end-to-end**: загрузка → валидация
(+дедуп) → аннотация/группы/germline → MSA(MAFFT) → IQ-TREE(ML+ASR) → мутации →
**ранжирование кандидатов** → **уверенные клады** → отчёты (mutations.tsv,
candidates.tsv, report.json, manifest.json, summary.html), запускается одной
командой `python -m biocode run`. Прогон на реальных данных BCR_data (3 крупнейшие
группы, 122/109/… seq): модель подобрана (TIM+F+I+R3), топ-кандидаты — рекуррентные
replacement-замены в CDR3 на ветвях с UFBoot=100, десятки уверенных клад. 14
юнит-тестов зелёные.

---

## B0 — Каркас пакета и инфраструктура
- [x] Пакет `EDU/biocode/` + `__init__.py` (версия, публичный API)
- [x] `errors.py` — иерархия ошибок (`BiocodeError`, `InputError`, `ToolNotFoundError`, `ToolRunError`, `ConfigError`)
- [x] `logging_.py` — структурный логгер (консоль + файл прогона)
- [x] `config.py` — `RunConfig` (dataclass) + дефолты + валидация + сериализация в манифест
- [x] `model.py` — контракты: `SequenceRecord`, `Group`, `TreeResult`, `Mutation`
- [x] `tools.py` — обнаружение бинарей (mafft/iqtree/mb/igblast) по конфиг/PATH/conda-env, запись версий, безопасный запуск (`subprocess`, без `shell=True`, таймаут)
- [x] `EDU/tests/` + `EDU/biocode/_fixtures/` — каркас тестов

## B1 — Ввод и валидация
- [x] `io.py` — загрузка AIRR-TSV → `SequenceRecord[]` (маппинг колонок, выбор `working_seq`)
- [x] `io.py` — загрузка FASTA (+ join к AIRR-TSV по `sequence_id` для метаданных)
- [x] `io.py` — запись FASTA / TSV / JSON (атомарно, через temp+rename)
- [x] `validate.py` — одиночная последовательность в файле → предупреждение (backlog)
- [x] `validate.py` — проверка длин в файле выравнивания (backlog)
- [x] `validate.py` — аномалии: пустые/дубли id, не-ACGT, стоп-кодоны, смешанные локусы, N<4
- [x] Юнит-тесты B1 на `_fixtures/`

## B2 — Аннотация V/D/J + FR/CDR + germline
- [x] `annotate.py` — FR/CDR из AIRR-столбцов (переиспользовать `region_annotate.py`), проекция на MSA
- [x] `annotate.py` — сбор germline-последовательности записи (из `germline_alignment` / IMGT-референса)
- [~] `annotate.py` — фолбэк для «голых» FASTA: IgBLAST (если есть) → те же поля
- [ ] `annotate.py` — фолбэк ANARCI/IMGT-нумерация (обёртка `structural_platform/predict`)
- [x] Юнит-тесты B2

## B3 — Группировка + outgroup
- [x] `grouping.py` — группировка по V(+J)-гену (настраиваемо: allele/gene, v-only)
- [x] `grouping.py` — построение outgroup = germline-предок группы
- [x] `grouping.py` — политика малых групп (N<4 → skip с причиной)
- [x] Юнит-тесты B3

## B4 — Выравнивание внутри группы
- [x] `align.py` — обёртка MAFFT (`linsi`/`auto`), запуск без `shell=True`, парс прогресса
- [x] `align.py` — добавление outgroup в MSA; кодон-осознанный режим (опция)
- [x] `align.py` — перенос FR/CDR-меток на колонки MSA (`region_annotate.project_onto_msa`)
- [x] Тест на реальной мини-группе (mafft установлен)

## B5 — ML-деревья (IQ-TREE) ← ядро Спринта 2
- [x] `trees/iqtree.py` — запуск IQ-TREE: `-m MFP -B 1000 -alrt 1000 -T AUTO --asr -o <germline>`
- [x] `trees/iqtree.py` — парсинг `.iqtree` (модель, лог-правдоподобие), `.treefile` (Newick+support)
- [x] `trees/iqtree.py` — извлечение UFBoot/aLRT по ветвям в `TreeResult.supports`
- [x] `trees/iqtree.py` — обработка ошибок/таймаутов, версия в манифест
- [x] Интеграционный тест: мини-группа → ML-дерево (iqtree установлен)

## B6 — Байесовские деревья (MrBayes)
- [x] `trees/mrbayes.py` — генерация NEXUS (data + `mrbayes` block: lset GTR+I+G / mcmc / outgroup), санитизация имён таксонов
- [x] `trees/mrbayes.py` — запуск `mb`, парсинг `.con.tre` (posterior по кладам)
- [x] `trees/mrbayes.py` — проверка сходимости (avg std split freq < 0.01) с предупреждением
- [x] Обёртка prod-качества + тесты на фикстурах (NEXUS, парс con.tre, сходимость)
- [x] Интеграционный live-прогон: `mb` установлен в `bv2026_msa`, группа IGHV1-18×IGHJ3 — NEXUS→mb→con.tre→сравнение с ML работает (RF=0.25, обе клады «уверены в обеих моделях», posterior 1.0/0.999). По ходу починен baг: `seed` в mcmc устарел → через `set seed`.
- [x] Опциональный путь в оркестраторе: `--bayes` (устойчиво к отсутствию `mb`)

## B7 — Сравнение ML ↔ Bayes
- [x] `trees/compare.py` — исключение общего outgroup, канонизация биразбиений
- [x] `trees/compare.py` — Robinson–Foulds дистанция (нормализованная, на `Bio.Phylo`)
- [x] `trees/compare.py` — согласие клад: общие биразбиения + ufboot/aLRT/posterior на них
- [~] `trees/compare.py` — корреляция опор (пока таблица согласия; коэффициент — позже)
- [x] Юнит-тесты B7 на фикстурах пары деревьев (RF=0 / RF>0 / agreement)

## B8 — Предки и мутации на ветвях
- [x] `ancestral.py` — парсинг IQ-TREE `.state` → предковые последовательности внутренних узлов
- [x] `mutations.py` — обход дерева (root=germline), для каждой ветви parent→child список замен (pos, ref, alt)
- [x] `mutations.py` — регион FR/CDR для позиции; тип replacement/synonymous (трансляция кодонов)
- [x] `mutations.py` — привязка мутации к support ветви
- [x] Юнит-тесты B8

## B9 — Метрики значимости + ранжирование
- [x] `ranking.py` — recurrence/parallelism (одинаковая замена на независимых ветвях)
- [x] `ranking.py` — вес региона (CDR>FR, CDR3 максимум)
- [x] `ranking.py` — R/S (replacement vs silent) — вклад несинонимичности
- [x] `ranking.py` — вес support ветви; persistence (доля внутренних ветвей)
- [x] `ranking.py` — композитный скор (веса из конфига) + прозрачная раскладка вкладов
- [x] Юнит-тесты B9 (агрегация, порядок, сумма вкладов = score)

## B10 — Уверенные клады (микроскрипт из Miro)
- [x] `clades.py` — извлечение клад с UFBoot≥95 И aLRT≥80 (ML)
- [x] `clades.py` — пересечение с posterior≥0.95 (Bayes) → «уверенные в обеих моделях» (подключено в оркестраторе при `--bayes`)
- [x] `clades.py` — сводка: размер клады, определяющие мутации (в т.ч. CDR), изотипы/дни
- [x] Юнит-тесты B10

## B11 — Отчёты
- [x] `report.py` — `mutations.tsv` по группе и объединённая по всем группам («первая таблица мутаций»)
- [x] `report.py` — `candidates.tsv` (ранжированные кандидаты + раскладка скора)
- [x] `report.py` — `report.json` (группа) + `manifest.json` (прогон, версии инструментов, статусы)
- [x] `report.py` — `summary.html` дашборд (метрики прогона, топ-мутации, статусы групп)
- [~] Golden-тесты таблиц на фиксированном сиде (пока функциональная проверка через прогон)

## B12 — Визуализация деревьев
- [x] `viz.py` — филограмма (`Bio.Phylo`+matplotlib) с раскраской листьев по изотипу, germline-outgroup помечен
- [x] `viz.py` — подсветка уверенных клад (+ posterior при Bayes); ветви окрашены по числу мутаций
- [x] `viz.py` — цветная полоса FR/CDR по колонкам выравнивания (`plot_region_track`)
- [x] Визуальная проверка на реальной группе (IGHV3-30×IGHJ4, 100 листьев, 29 уверенных клад — дерево+полоса отрисованы); подключено в оркестратор (`tree.png`/`regions.png` на группу, флаг `--no-plots`); smoke-тест в наборе

## B13 — Оркестратор + CLI
- [x] `pipeline.py` — end-to-end по группам, параллельно (`--jobs`), resumable (по наличию артефактов; кэш по хешу — позже)
- [x] `pipeline.py` — сбор статусов групп в манифест (ok/failed/skipped + причина) + дедуп по id
- [~] `cli.py` — подкоманда `run` готова; `annotate/group/align/tree/mutations/report` — по мере надобности
- [x] `python -m biocode run --input data/BCR_data.tsv --out …` работает end-to-end
- [x] Прогон на реальных данных BCR_data (3 крупнейшие группы) и проверка артефактов

## B14 — Надёжность, кросс-платформа, backlog
- [x] Все пути через `pathlib`; запуск бинарей списком аргументов, без `shell=True`
- [~] Обнаружение бинаря по конфиг/PATH/conda-env (кросс-ОС по конструкции); тест на другой ОС — не прогонялся
- [x] Таймауты/коды возврата/лог-хвосты для всех внешних вызовов (`tools.run`)
- [x] Частичный сбой группы не роняет прогон; resumable
- [x] Починить `EDU/anotherpipeline/build_trees.sh`: `--asr`→`--ancestral` (IQ-TREE 3.x), INPUT_DIR как аргумент

## B15 — Структурированный интерфейс (UGENE-стиль)
- [x] Новый браузер результатов `biocode/gui.py` (single-file http.server, без сборки): навигатор ГРУПП (V+J) с поиском/сортировкой/бейджами + вкладки Обзор/Дерево/Выравнивание/Мутации/Кандидаты/Клады
- [x] MSA-редактор с раскраской нуклеотидов и FR/CDR-треком (canvas), как в UGENE
- [x] Дашборд прогона (метрики + топ-кандидаты по всем группам); дерево/FR-CDR как изображения
- [x] `python -m biocode gui --run <run> [--port]`; API-эндпойнты проверены, фронтенд отрисован (скриншоты dashboard + alignment через headless Chrome)
- [ ] (опц.) интерактивное дерево/деп-линки/экспорт — при необходимости

## B16 — Тесты и воспроизводимость (сквозной)
- [x] Каркас `EDU/tests` + фикстуры
- [~] Юнит-покрытие модулей (B0–B5, B8–B10: `EDU/tests/test_biocode.py`, 14 тестов зелёные)
- [x] Интеграционный прогон annotate→group→align→ML→ASR→mutations→ranking→clades→reports через `python -m biocode run` на реальных данных
- [x] `python -m unittest tests.test_biocode` (env `bv2026_msa`) — 14/14 зелёные *(pytest в env нет, используем unittest)*
- [x] Версии инструментов в манифесте прогона; сиды инструментов фиксированы (`--seed`)

---

### Порядок реализации (вертикальный срез сначала)
Сначала рабочий путь **ML** целиком (B0→B1→B2→B3→B4→B5→B8), т.к. mafft+iqtree
установлены и его можно гонять вживую. Затем Байес (B6), сравнение (B7), метрики
(B9), клады (B10), отчёты/виз (B11–B12), оркестратор (B13), надёжность (B14).
