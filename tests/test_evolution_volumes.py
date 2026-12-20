"""Only original indexed job identities can be used to open a WGDI slice."""

from hashlib import sha256
from itertools import combinations_with_replacement

import pytest

from phytoflow.evolution.volumes import HEADER, Directory


def row(i=2, a="Bra", b="Cle", oa=0, ob=1, n=2, total=111, job="a" * 64, part=1, file="", sha=""):
    file = file or f"PhytoFlow_Family_{part:012d}.zip"
    sha = sha or f"{part:064d}"
    return "\t".join(map(str, [i, a, b, oa, ob, n, total, job, part, file, sha]))


def raw(*rows):
    return ("\n".join([HEADER, *rows]) + "\n").encode("utf-8-sig")


def test_sparse_directory_keeps_observed_roles_and_row_ids():
    data = raw(row(), row(9, "Cle", "Cpa", 1, 1), row(12, "Cpa", "Cpa", 1, 1, part=2))
    key = sha256(data).hexdigest()
    index = Directory(data, "PhytoFlow_index_" + key[:12] + ".tsv")
    assert index.named and index.sha256 == key
    assert index.roles == {"Bra": False, "Cle": True, "Cpa": True}
    assert [e["row"] for e in index.listing()["entries"]] == [2, 9, 12]
    assert not Directory(data, "renamed.tsv").named
    with pytest.raises(ValueError, match="Index digest"):
        Directory(data, "PhytoFlow_index_1234567890ab.tsv")
    with pytest.raises(ValueError, match="Unknown plan row"):
        index.open(1, b"")
    with pytest.raises(ValueError, match="Wrong volume"):
        index.open(9, b"unrelated")
    assert Directory(raw(row(9, "Cpa", "Cpa", 1, 1))).roles == {"Cpa": True}


@pytest.mark.parametrize(
    "rows",
    [
        [],
        [row(), row(b="other")],
        [row(), row(1, "Cle", "Bra", 1, 0)],
        [row(), row(1, "Bra", "Cpa", 1, 1)],
        [row(), row(1, "bra", "Cpa")],
        [row(), row(1, "O", "Cpa", file="PhytoFlow_Family_1234567890ab.zip")],
        [row(), row(1, "O", "Cpa", sha="e" * 64)],
        [row(part=2)],
        [row(0)],
        [row(1177)],
        [row(1.4)],
        [row(a="../A")],
        [row(a="x" * 29)],
        [row(oa=2)],
        [row(oa="true")],
        [row(n=0)],
        [row(n=112)],
        [row(total=500001)],
        [row(sha="a" * 63)],
        [row(job="x" * 64)],
        [row(file="../PhytoFlow_Family_111111111111.zip")],
        [row(), row(9, "Cpa", "Cpa", 1, 1, part=2, sha=f"{1:064d}")],
        [row(i, str(i), "Cle") for i in range(1, 49)],
        [row(i, str(i), "Cle", total=500000) for i in range(1, 4)],
    ],
)
def test_bad_directory(rows):
    with pytest.raises(ValueError):
        Directory(raw(*rows))


def test_large_index_without_opening_a_whole_plan():
    pairs = list(combinations_with_replacement(range(48), 2))
    data = raw(
        *(
            row(i + 1, f"T{a}", f"T{b}", int(a > 43), int(b > 43), part=1 + i // 48)
            for i, (a, b) in enumerate(pairs)
        )
    )
    index = Directory(data)
    assert len(index.roles) == 48 and sum(index.roles.values()) == 4
    assert len(index.entries) == 1176
    assert index.entries[1176].part == 25
