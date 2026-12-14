"""Cross-taxon marker membership, translation and codon masks."""

import gzip
import json
import subprocess
import sys
import zipfile
from argparse import Namespace

import pytest

from phytoflow.evolution import jobs, markers


def test_complete_consistency_includes_every_outgroup():
    taxa = ["A", "B", "O", "Q"]
    graphs = {
        ("A", "B"): {"a": "b", "bad": "b2"},
        ("A", "O"): {"a": "o", "bad": "o2"},
        ("A", "Q"): {"a": "q", "bad": "q2"},
        ("B", "O"): {"b": "o", "b2": "o2"},
        ("B", "Q"): {"b": "q", "b2": "x"},
    }
    assert list(markers.intersect(taxa, taxa[:2], graphs)) == [("a", "b", "o", "q")]
    graphs["O", "Q"] = {"o": "x"}
    assert not markers.intersect(taxa, taxa[:2], graphs)
    audit = {}
    seen = []

    def load(k):
        seen.append(k)
        return graphs[k]

    keep = markers.intersect(
        taxa, taxa[:2], graphs, load, audit=audit, policy="audit", singletons={("a", "b", "o", "q")}
    )
    assert len(keep) == 1 and audit["baseline"] == audit["single_copy_baseline"] == 1
    assert audit["all_supplied"] == audit["single_copy_all_supplied"] == 0
    assert len(seen) == len(graphs) == len(set(seen)) and seen[-1] == ("O", "Q")
    assert audit["comparisons"][0]["different_partner"] == 1
    assert audit["comparisons"][0]["no_eligible_link"] == 0
    del graphs["A", "O"]
    with pytest.raises(ValueError, match="Missing required"):
        markers.intersect(taxa, taxa[:2], graphs)


def test_competing_partner_in_short_block_is_not_ignored():
    links = b"# Alignment 1: N=3 A&B plus\na 1 u 1 1\nb 2 v 2 1\nc 3 w 3 1\n# Alignment 2: N=2 A&B plus\nb 2 z 7 1\nd 4 w 3 1\n"
    assert markers.edges(links, 3) == {"a": "u"}
    with pytest.raises(ValueError):
        markers.edges(links.replace(b"N=2", b"N=3"), 3)


def test_codon_backprojection_exact_and_no_padding():
    left = markers.checked("MGT*", "ATGGGCACTTAA")
    right = markers.checked("MQT", "ATGCAAACT")
    assert left[0] == "MGT" and right[0] == "MQT"
    assert markers.aligned(["MG-T", "M-QT"], [left, right], "12") == (["ATAC", "ATAC"], [1, 4])
    assert markers.aligned(["MG-T", "M-QT"], [left, right], "3") == (["GT", "GT"], [1, 4])
    assert markers.checked("MQT", "ATGCAAACTT") == "ambiguous_or_partial_cds"
    assert markers.checked("MQT", "ATGCAAAGT") == "translation_mismatch"
    assert markers.checked("MQT", "ATGCAANNN") == "ambiguous_or_partial_cds"
    assert markers.checked("MQT", None) == "missing"
    with pytest.raises(ValueError):
        markers.aligned(["MG-Q", "M-QT"], [left, right], "12")


def test_root_hog_catalog_and_kit_standalone(tmp_path, monkeypatch):
    meta = jobs.FamilyPlan(
        name="markers",
        ingroup=["A", "B"],
        outgroups=["O"],
        reference="O",
        formats={t: "gff3-protein" for t in "ABO"},
        pairs=[["A", "B"], ["B", "O"]],
    )
    with zipfile.ZipFile(jobs.family_kit(tmp_path, meta)) as z:
        z.extractall(tmp_path)
    home = tmp_path / "inputs"
    path = home / "N0.tsv"
    path.write_text(
        "HOG\tOG\tGene Tree Parent Clade\tO\tB\tA\n"
        "N0.HOG0001\tOG0001\tn1\to\tb\ta\n"
        "N0.HOG0002\tOG0002\tn1\to2, o3\tb2\ta2\n"
        "N0.HOG0003\tOG0003\tn3\to4\tb3\ta3\n",
        encoding="utf8",
    )
    groups, _ = markers.single_copy(path, list("ABO"))
    assert groups == {("a", "b", "o"): "N0.HOG0001", ("a3", "b3", "o4"): "N0.HOG0003"}
    with pytest.raises(ValueError, match="outgroups"):
        markers.single_copy(path, ["A", "B"])
    # This executes only the local job script just packaged from the source under test.
    status = subprocess.run(
        [sys.executable, "-I", "build_markers.py", "--check", "--source", "hog"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert status.returncode == 0, status.stderr
    (home / "keep_markers.txt").write_text("N0.HOG0001\n", encoding="ascii")
    for t in "ABO":
        key = t.lower()
        p = home / t
        (p / "proteins.fa").write_text(f">{key}\n" + "MG" * 35 + "\n", encoding="ascii")
        (p / "cds.fa.gz").write_bytes(
            gzip.compress((f">ref [protein_id={key}]\n" + "ATGGGA" * 35 + "TGA\n").encode())
        )
    monkeypatch.setattr(markers, "align_once", lambda tmp, r, threads: [x[0] for x in r])
    monkeypatch.setattr(markers.shutil, "which", lambda c: c)
    monkeypatch.setattr(markers.subprocess, "run", lambda *a, **k: Namespace(stdout="MAFFT test"))
    args = Namespace(
        check=False,
        align=True,
        source="hog",
        limit=10,
        min_block=5,
        min_aa=50,
        min_fraction=0.5,
        positions="12",
        threads=1,
    )
    dest = markers.run(tmp_path, args)
    report = json.loads((dest / "markers.json").read_bytes())
    assert report["sites"] == 140 and report["qc"] == {"keep": 1} and report["outgroups"] == ["O"]
    assert (tmp_path / "measure_orthologs.py").is_file()
    assert (dest / "codons.tsv").read_text().splitlines()[-1] == "N0.HOG0001\tO\t" + "ATGGGA" * 35
    assert (dest / "matrix.phy").read_text().splitlines()[-1].startswith("O  ATGG")
    assert markers.run(tmp_path, args) == dest
    (home / "keep_markers.txt").write_text("N0.HOG0002\n", encoding="ascii")
    with pytest.raises(ValueError, match="unknown"):
        markers.run(tmp_path, args)


def test_prepare_proteomes_has_all_taxa_and_only_selected_proteins(tmp_path):
    meta = jobs.FamilyPlan(
        name="selected",
        ingroup=["A", "B"],
        outgroups=["O"],
        formats={t: "wgdi" for t in "ABO"},
        pairs=[["A", "O"], ["B", "O"]],
    )
    with zipfile.ZipFile(jobs.family_kit(tmp_path, meta)) as z:
        z.extractall(tmp_path)
    parent = tmp_path / "inputs"
    for t in "ABO":
        folder = parent / t
        folder.mkdir(exist_ok=True)
        (folder / "genes.gff").write_text("c\t" + t + "_g1\t1\t21\t+\t1\nc\t" + t + "_g2\t33\t50\t-\t2\n")
        (folder / "proteins.fa.gz").write_bytes(
            gzip.compress((f">{t}_g2 extra\nMMKXT\n>{t}_g1\nmtekfs*\n>discard\nAXX\n").encode())
        )
    cmd = [sys.executable, "-I", str(tmp_path / "build_markers.py"), "--proteomes"]
    subprocess.run(cmd, cwd=tmp_path, check=True)
    (dest,) = tmp_path.glob("orthofinder_input_*")
    stats = json.loads((dest / "proteomes.json").read_bytes())["species"]
    assert set(stats) == set("ABO") and stats["O"]["role"] == "outgroup"
    assert all(
        (r["genes"], r["terminal_stops_trimmed"], r["distinct_lengths"], r["nonstandard_residue_sequences"])
        == (2, 1, 2, 1)
        for r in stats.values()
    )
    assert (dest / "proteomes" / "B.fa").read_text() == ">B_g1\nMTEKFS\n>B_g2\nMMKXT\n"
    subprocess.run(cmd, cwd=tmp_path, check=True)
    (dest / "proteomes" / "B.fa").write_text(">B_g1\nA\n")
    assert subprocess.run(cmd, cwd=tmp_path, capture_output=True).returncode != 0
    arg = Namespace(proteomes=True, project=None, source=None)
    for raw, message in [(">O_g1\nMAA\n", "absent"), (">O_g1\nMA*Q\n>O_g2\nMMK\n", "internal stop")]:
        (parent / "O" / "proteins.fa.gz").write_bytes(gzip.compress(raw.encode()))
        with pytest.raises(ValueError, match=message):
            markers.run(tmp_path, arg)
