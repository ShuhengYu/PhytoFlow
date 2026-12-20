"""Neither reciprocal file orientation nor identical IDs imply extra duplicates."""

import pytest

from phytoflow.evolution.models import Pair, Project, View
from phytoflow.evolution.study import Source, Study


def read(blocks, values=None, same=False):
    src = {"b": Source("b", blocks.encode())}
    pair = Pair(name="p", left="A", right="A" if same else "B", blocks="b")
    if values:
        pair.ks = "k"
        src["k"] = Source("k", ("id1\tid2\tks_NG86\n" + values).encode())
    return Study(Project(pairs=[pair]), src)


def test_ambiguous_reverse_pair_import_rejected_but_explicit_order_preserved():
    raw = "# Alignment 1: score=15 N=2 c&c minus\nX 1 Y 2 1\nY 2 X 1 1\n"
    with pytest.raises(ValueError, match="Ambiguous reverse Ks"):
        read(raw, "X\tY\t.2\n")
    a = read(raw, "X\tY\t.2\nY\tX\t.4\n")
    assert a.analyse(View(mode="anchors")).current.values.tolist() == [0.2, 0.4]


def test_direction_checked_across_blocks_mixed_orientation_allowed_for_unique_ids():
    raw = "# Alignment 1: score=3 N=1 c&d plus\nX 1 Y 2 1\n# Alignment 2: score=3 N=1 c&d plus\nU 2 V 1 1\n"
    assert read(raw, "Y\tX\t.2\nU\tV\t.4\n").analyse().current.values.tolist() == [0.2, 0.4]
    assert read(raw, "X\tY\t.2\nY\tX\t.2\n").analyse().current.values.tolist() == [0.2]
    with pytest.raises(ValueError, match="Conflicting reverse Ks"):
        read(raw, "X\tY\t.2\nY\tX\t.4\n")
    with pytest.raises(ValueError, match="Ambiguous reverse Ks"):
        read(raw.replace("U 2 V", "Y 2 X"), "Y\tX\t.4\n")


def test_diagonal_excluded_only_for_self_and_coordinates_preserved():
    info = (
        "id,chr1,chr2,start1,end1,start2,end2,length,ks_median,block1,block2,ks\n"
        "1,c,c,1,3,1,5,3,0.2,1_2_3,1_4_5,0_0.2_0.6\n"
    )
    assert read(info).analyse().current.values.tolist() == [0.2]
    a = read(info, same=True)
    s = a.analyse()
    assert s.current.values.tolist() == [0.4] and "self_diagonal" in s.warnings
    assert s.current.anchors == 3 and s.current.blocks["1"].reported == 0.2
    assert a.analyse(View(mode="anchors")).current.values.tolist() == [0.2, 0.6]
    b = read(info.replace("0_0.2_0.6", ""), same=True).analyse()
    assert b.current.missing == 1 and b.current.blocks["1"].ks is None
