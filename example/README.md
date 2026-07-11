# example — сложение двух чисел

Учебный пример: скрипт `sum.py` принимает **два числа** через `argparse` и печатает их сумму.

## Использование

Числа передаются через ключи: `--first`/`-f` и `--second`/`-s`.

```bash
python3 sum.py --first <a> --second <b>
python3 sum.py -f <a> -s <b>
```

### Примеры

```bash
$ python3 sum.py --first 2 --second 3
5

$ python3 sum.py -f 10 -s -4
6

$ python3 sum.py --first 0.5 --second 0.25
0.75

$ python3 sum.py -f -7 -s -8
-15
```

Справка по аргументам:

```bash
$ python3 sum.py --help
usage: sum.py [-h] -f FIRST -s SECOND

Сложить два числа и вывести сумму.

options:
  -h, --help            show this help message and exit
  -f FIRST, --first FIRST
                        первое число
  -s SECOND, --second SECOND
                        второе число
```

## Тесты

В подпапке `tests/`:

- `run_examples.sh` — запуск `sum.py` на 5 примерах;
- `test_sum.py` — модульные тесты функции `add`.

```bash
# примеры запуска
bash tests/run_examples.sh

# юнит-тесты
python3 -m unittest tests/test_sum.py -v
```
