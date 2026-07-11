"""
Простые тесты для функций из 1_filter_and_save.py и 2_group_by_germlines.py.

Запуск: pytest tests/test_filter_and_group.py
(или просто: python tests/test_filter_and_group.py)
"""

import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from importlib import import_module

filter_script = import_module("1_filter_and_save")
group_script = import_module("2_group_by_germlines")


def test_primary_gene_single():
    assert filter_script.primary_gene("IGHV1-2*02") == "IGHV1-2*02"


def test_primary_gene_multiple_takes_first():
    assert filter_script.primary_gene("IGHV1-2*02,IGHV1-2*04") == "IGHV1-2*02"


def test_primary_gene_empty():
    assert filter_script.primary_gene("") is None
    assert filter_script.primary_gene(None) is None


def test_lookup_length_exact_match():
    lengths = {"IGHV1-2*02": 296}
    assert filter_script.lookup_length("IGHV1-2*02", lengths) == 296


def test_lookup_length_fallback_to_other_allele():
    lengths = {"IGHV1-2*01": 296, "IGHV1-2*03": 300}
    result = filter_script.lookup_length("IGHV1-2*02", lengths)
    assert result == 298  # среднее (296+300)/2


def test_lookup_length_not_found():
    lengths = {"IGHV3-23*01": 296}
    assert filter_script.lookup_length("IGHV9-99*01", lengths) is None


def test_safe_filename_replaces_star():
    assert group_script.safe_filename("IGHV1-2*02") == "IGHV1-2_02"


def test_best_germline_match_finds_closest():
    germlines = {
        "GENE_A": "ACGTACGTACGT",
        "GENE_B": "TTTTTTTTTTTT",
    }
    query = "ACGTACGTACGT"  # идентична GENE_A
    best_name, best_score = group_script.best_germline_match(query, germlines)
    assert best_name == "GENE_A"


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
