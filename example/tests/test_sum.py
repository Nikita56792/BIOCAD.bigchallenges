#!/usr/bin/env python3
"""Модульные тесты для sum.py."""
import os
import sys
import subprocess
import unittest

# чтобы импортировать sum.py из родительской папки
EXAMPLE_DIR = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, EXAMPLE_DIR)

from sum import add, fmt  # noqa: E402

SCRIPT = os.path.join(EXAMPLE_DIR, "sum.py")


class TestAdd(unittest.TestCase):
    def test_positive(self):
        self.assertEqual(add(2, 3), 5)

    def test_negative(self):
        self.assertEqual(add(-7, -8), -15)

    def test_mixed_sign(self):
        self.assertEqual(add(10, -4), 6)

    def test_float(self):
        self.assertAlmostEqual(add(0.5, 0.25), 0.75)

    def test_zero(self):
        self.assertEqual(add(0, 0), 0)


class TestFmt(unittest.TestCase):
    def test_integer_like(self):
        self.assertEqual(fmt(5.0), "5")

    def test_float_kept(self):
        self.assertEqual(fmt(0.75), "0.75")


class TestCli(unittest.TestCase):
    """Проверяем скрипт целиком через командную строку (argparse)."""

    def _run(self, *args):
        out = subprocess.run(
            [sys.executable, SCRIPT, *map(str, args)],
            capture_output=True, text=True, check=True,
        )
        return out.stdout.strip()

    def test_cli_long_keys(self):
        self.assertEqual(self._run("--first", 2, "--second", 3), "5")

    def test_cli_short_keys(self):
        self.assertEqual(self._run("-f", -7, "-s", -8), "-15")

    def test_cli_float(self):
        self.assertEqual(self._run("--first", 0.5, "--second", 0.25), "0.75")

    def test_cli_missing_arg_fails(self):
        # без обязательного --second argparse должен завершиться с ошибкой
        res = subprocess.run([sys.executable, SCRIPT, "-f", "1"],
                             capture_output=True, text=True)
        self.assertNotEqual(res.returncode, 0)


if __name__ == "__main__":
    unittest.main()
