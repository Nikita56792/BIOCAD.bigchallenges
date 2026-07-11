"""
Простые тесты для функций из build_tree.py.

Запуск: pytest tests/test_build_tree.py
(или просто: python tests/test_build_tree.py)
"""

import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from importlib import import_module

bt = import_module("build_tree")


def test_prim_simple_chain():
    # 0-1 (вес 2), 1-2 (вес 3), 2-3 (вес 5) — ожидаем цепочку
    matrix = [
        [0, 2, 0, 6],
        [2, 0, 3, 8],
        [0, 3, 0, 5],
        [6, 8, 5, 0],
    ]
    parent, min_e = bt.prim(matrix)
    assert parent == [-1, 0, 1, 2]
    assert min_e == [0, 2, 3, 5]


def test_prim_total_weight():
    matrix = [
        [0, 2, 0, 6],
        [2, 0, 3, 8],
        [0, 3, 0, 5],
        [6, 8, 5, 0],
    ]
    parent, min_e = bt.prim(matrix)
    total = sum(w for w in min_e if w != 0)
    assert total == 10  # 2 + 3 + 5


def test_build_tree_dict_root_has_no_parent():
    names = ["seq1", "seq2", "seq3", "seq4"]
    parent = [-1, 0, 1, 2]
    min_e = [0, 2, 3, 5]
    tree = bt.build_tree_dict(names, parent, min_e)
    assert tree["seq1"] is None


def test_build_tree_dict_structure():
    names = ["seq1", "seq2", "seq3", "seq4"]
    parent = [-1, 0, 1, 2]
    min_e = [0, 2, 3, 5]
    tree = bt.build_tree_dict(names, parent, min_e)
    assert tree["seq2"] == {"seq1": 2}
    assert tree["seq3"] == {"seq2": 3}
    assert tree["seq4"] == {"seq3": 5}


def test_short_label_truncates_long_names():
    long_name = "ACGTACGTACGTACGTACGT"
    result = bt.short_label(long_name, max_len=10)
    assert result == "ACGTACGTAC…"


def test_short_label_keeps_short_names():
    assert bt.short_label("seq1", max_len=10) == "seq1"


if __name__ == "__main__":
    tests = [obj for name, obj in list(globals().items()) if name.startswith("test_")]
    passed, failed = 0, 0
    for test in tests:
        try:
            test()
            print(f"OK   {test.__name__}")
            passed += 1
        except AssertionError as e:
            print(f"FAIL {test.__name__}: {e}")
            failed += 1
    print(f"\n{passed} passed, {failed} failed")
