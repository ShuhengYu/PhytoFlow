"""Checks shared by the app and standalone parser."""

import unicodedata

import pytest

from phytoflow.evolution.text import integer, label
from phytoflow.evolution.wgdi import gene_ranks


def test_labels_keep_the_unicode_category_policy():
    for char in map(chr, [*range(128), 0x2002, 0x200D, 0xF001, 0xE0101, 0x10FFFF]):
        value = f"A{char}1"
        if unicodedata.category(char).startswith("C"):
            with pytest.raises(ValueError):
                label(value)
        else:
            assert label(value) == value
    assert label(" 白菜_A01 ") == "白菜_A01"
    assert label("A00-03.1") == "A00-03.1"
    with pytest.raises(ValueError):
        label("A" * 201, 200)


def test_integer_coordinates_are_exact():
    for value in ["01", "１", 1, "1.000", "1e0", "0.001e3"]:
        assert integer(value, "rank", 1, 5) == 1
    for value in ["10", "-1", "1.00000000000000001", "1e-999", "-1e-999", "NaN", "inf", ""]:
        with pytest.raises(ValueError):
            integer(value, "rank", 0, 5)
    for end in ("1.000000000000001", "1.0000000000000001", "1000000000001", "0"):
        with pytest.raises(ValueError):
            gene_ranks(f"A01\t白菜\t1\t{end}\t+\t1\n".encode())
