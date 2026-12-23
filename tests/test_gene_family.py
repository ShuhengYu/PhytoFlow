"""Unit and End-to-End tests for PhytoFlow M2 One-Click Plant Gene Family Analysis."""

from __future__ import annotations

import time
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree

import pandas as pd
from fastapi.testclient import TestClient
from PIL import Image

from phytoflow.api.app import create_app
from phytoflow.core.gene_family import (
    PLANT_CIS_LIBRARY,
    classify_duplication_mode,
    compute_nei_gojobori_kaks,
    compute_physicochemical_properties,
    scan_plant_cis_elements,
)
from phytoflow.core.gf_report_builder import plot_kaks_selection


def test_expasy_physicochemical_properties() -> None:
    # Basic WRKY-like peptide rich in K/R should have alkaline pI > 8 and negative GRAVY (hydrophilic)
    seq = "MDDGYRWRKYGQKVVKGNPNPRSYYKCTHPGCPVRKHVERASHDPKAVITTYEGKHNHDVP"
    props = compute_physicochemical_properties(seq)
    assert props["length_aa"] == len(seq)
    assert 6.5 <= props["mw_kda"] <= 7.5
    assert props["pi"] > 8.0
    assert props["gravy"] < 0
    assert props["aliphatic_index"] > 30


def test_hydropathy_rounds_exact_midpoints_to_even_in_both_directions() -> None:
    # Synthetic compositions exercise the positive and negative half steps.
    for seq, expected in [
        ("G" * 7 + "K", -0.838),
        ("P" + "T" * 7, -0.812),
        ("R" * 3 + "F" * 5, 0.062),
        ("A" * 5 + "N" * 2 + "Y", 0.088),
    ]:
        for value in (seq, seq[::-1], seq.lower() * 34):
            props = compute_physicochemical_properties(value)
            assert props["gravy"] == expected
            assert props["hydrophilic"] is (expected < 0)


def test_hydropathy_classifies_by_unrounded_sum_and_ignores_unknowns() -> None:
    # 7 x -0.4 + 2.8 is exactly zero. An extremely small negative mean
    # can also print as zero but has a different sign before rounding.
    balanced = "G" * 7 + "F"
    props = compute_physicochemical_properties(balanced + "X*-")
    assert props["length_aa"] == 8 and props["gravy"] == 0
    assert props["hydrophilic"] is False
    tiny = compute_physicochemical_properties(balanced * 120 + "G")
    assert tiny["gravy"] == 0 and tiny["hydrophilic"] is True


def test_weight_and_aliphatic_index_do_not_depend_on_residue_order() -> None:
    for seq, index in [("V" + "G" * 15, 18.12), ("V" * 3 + "G" * 13, 54.38)]:
        props = compute_physicochemical_properties(seq)
        assert props == compute_physicochemical_properties(seq[::-1])
        assert props["aliphatic_index"] == index
    assert compute_physicochemical_properties("V" + "G" * 15)["mw_kda"] == 0.97


def test_nei_gojobori_kaks_pure_synonymous_and_purifying() -> None:
    # 20 identical amino acids with 4 synonymous 3rd-base mutations -> Ka == 0, Ks > 0
    prot = "M" + "G" * 19
    cds1 = "ATG" + "GGT" * 19
    cds2 = "ATG" + "GGC" * 4 + "GGT" * 15
    ka, ks, ratio = compute_nei_gojobori_kaks(prot, prot, cds1, cds2)
    assert ka == 0.0
    assert ks is not None and ks > 0.05
    assert ratio == 0.0


def test_nei_gojobori_kaks_zero_ks_and_saturation_return_none() -> None:
    # Identical sequences -> Ks == 0 -> ratio must be None (never fake 0.0!)
    prot = "M" + "G" * 19
    cds = "ATG" + "GGT" * 19
    ka, ks, ratio = compute_nei_gojobori_kaks(prot, prot, cds, cds)
    assert ka == 0.0
    assert ks == 0.0
    assert ratio is None

    # Saturated synonymous substitutions (every GGT -> GGC -> ps == 1.0 >= 0.74) -> Ks and ratio must be None
    cds_sat = "ATG" + "GGC" * 19
    ka_s, ks_s, ratio_s = compute_nei_gojobori_kaks(prot, prot, cds, cds_sat)
    assert ka_s == 0.0
    assert ks_s is None
    assert ratio_s is None

    # Too few sites -> all None
    assert compute_nei_gojobori_kaks("MG", "MG", "ATGGGT", "ATGGGC") == (None, None, None)


def test_honest_duplication_distance_classification() -> None:
    assert classify_duplication_mode("Chr1", 100_000, "Chr1", 250_000) == "Tandem"
    assert classify_duplication_mode("Chr1", 100_000, "Chr1", 700_000) == "Proximal"
    assert classify_duplication_mode("Chr1", 100_000, "Chr1", 5_000_000) == "Dispersed"
    assert classify_duplication_mode("Chr1", 100_000, "Chr2", 100_000) == "Dispersed"


def test_offline_plant_cis_element_scanner_both_strands() -> None:
    # Plant ABRE (ACGTGG), MeJA (CGTCA), W-box (TTGACT), and reverse-complement MBS (CAGTTG -> CAACTG on -)
    prom = "AAAAA" + "ACGTGG" + "TTTTT" + "CGTCA" + "CCCCC" + "TTGACT" + "GGGGG" + "CAGTTG" + "AAAAA"
    summary, hits = scan_plant_cis_elements({"AT1G01010": prom})
    row = summary.set_index("gene_id").loc["AT1G01010"]
    assert int(row["ABRE"]) >= 1
    assert int(row["CGTCA-motif"]) >= 1
    assert int(row["W-box"]) >= 1
    assert int(row["MBS"]) >= 1
    assert len(hits) >= 4


def test_kaks_small_histogram_has_integer_pair_counts(tmp_path: Path) -> None:
    pairs = pd.DataFrame({"Ka": [.1, .1, .3], "Ks": [1.] * 3, "Ka_Ks": [.1, .1, .3],
                          "duplication_type": ["Dispersed"] * 3})
    files = plot_kaks_selection(pairs, tmp_path / "pairs")
    assert set(files) == {"png", "svg", "pdf"}
    axis = ElementTree.parse(files["svg"]).find(".//*[@id='matplotlib.axis_4']")
    assert axis is not None
    ticks = [node.text for node in axis.findall(".//{*}text") if node.text != "Number of Gene Pairs"]
    assert ticks == ["0", "1", "2"]


def test_local_gene_family_fixture_via_api(tmp_path: Path, monkeypatch) -> None:
    # A parser/report integration test with test-only data and process doubles.
    # External execution is tested separately, never inferred from this test.
    from types import SimpleNamespace
    from legacy_inputs import generate_synthetic_wrky_demo
    from phytoflow.core import local_gf_engine as gf
    from unittest.mock import Mock
    files = generate_synthetic_wrky_demo(tmp_path / "fixture")
    profile = tmp_path / "test.hmm"
    profile.write_text("test fixture", encoding="utf8")
    observed = []

    def process(argv, **kw):
        observed.append(argv[0])
        sequences = gf._read_fasta_dict(Path(argv[-1]))
        assert len(sequences) == 24
        if argv[0] == "fixture_hmmsearch":
            domtbl = Path(argv[argv.index("--domtblout")+1])
            domtbl.write_text("".join(f"{k} - {len(v)} WRKY - 40 1e-7 20 0 1 1 1e-7 1e-7 20 0 1 40 1 40 1 40 1 -\n"
                                       for k,v in sequences.items()), encoding="utf8")
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        assert argv[0] == "fixture_mafft"
        n = max(map(len,sequences.values()))
        text = "".join(f">{k}\n{v.ljust(n,'-')}\n" for k,v in sequences.items())
        return SimpleNamespace(returncode=0, stdout=text, stderr="")

    stub = Mock(wraps=gf.shutil)
    stub.which.side_effect = lambda name: "fixture_" + name
    monkeypatch.setattr(gf, "shutil", stub)
    monkeypatch.setattr(gf, "subprocess", SimpleNamespace(run=process))

    app = create_app(data_dir=tmp_path)
    client = TestClient(app)

    job = client.post(
        "/api/jobs",
        json={
            "job_name": "E2E_WRKY_Local_Demo",
            "plugin_id": "plant-gene-family",
            "execution_mode": "local",
            "input_type": "fastq",
            **files,
            "hmm_profile": str(profile),
            "family_prefix": "AtWRKY",
            "tree_method": "upgma_local",
            "threads": 2,
        },
    ).json()
    job_id = job["job_id"]

    final = None
    for _ in range(80):
        final = client.get(f"/api/jobs/{job_id}").json()
        if final["status"] in ("completed", "failed"):
            break
        time.sleep(0.3)

    assert final is not None
    assert final["status"] == "completed", f"Gene family job failed: {final.get('error')}"
    assert observed == ["fixture_hmmsearch", "fixture_mafft"]
    m = final["summary_metrics"]
    assert m["family_members"] == 24
    assert m["chromosomes"] == 3
    for key in ("four_in_one", "chromosome", "cis", "kaks", "linked_expr"):
        url = f"/api/jobs/{job_id}/file/{key}_"
        with Image.open(BytesIO(client.get(url + "png").content)) as png:
            assert all(abs(dpi - 300) < .01 for dpi in png.info["dpi"])
        assert client.get(url + "pdf").content.startswith(b"%PDF-")
        svg = ElementTree.fromstring(client.get(url + "svg").content)
        assert not svg.findall(".//{*}image")
        if key == "cis":
            labels = {node.text for node in svg.findall(".//{*}text")}
            assert {category for _, category, _, _ in PLANT_CIS_LIBRARY} <= labels
    assert client.get(f"/api/jobs/{job_id}/file/report_html").status_code == 200
