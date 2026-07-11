#!/usr/bin/env python3
"""Пример скрипта: принимает два числа через argparse и печатает их сумму."""
import argparse


def add(a, b):
    """Вернуть сумму двух чисел."""
    return a + b


def fmt(x):
    """Печатать целое без лишнего '.0' (5.0 -> 5), дробное — как есть."""
    return str(int(x)) if float(x).is_integer() else str(x)


def main():
    parser = argparse.ArgumentParser(description="Сложить два числа и вывести сумму.")
    parser.add_argument("-f", "--first", type=float, required=True, help="первое число")
    parser.add_argument("-s", "--second", type=float, required=True, help="второе число")
    args = parser.parse_args()
    print(fmt(add(args.first, args.second)))


if __name__ == "__main__":
    main()
