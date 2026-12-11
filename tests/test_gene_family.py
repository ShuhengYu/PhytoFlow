"""Unit and End-to-End tests for PhytoFlow M2 One-Click Plant Gene Family Analysis."""

from __future__ import annotations

import time
from pathlib import Path

from fastapi.testclient import TestClient

from phytoflow.api.app import create_app
from phytoflow.core.gene_family import (
    classify_duplication_mode,
    compute_nei_gojobori_kaks,
    compute_physicochemical_properties,
    scan_plant_cis_elements,
)


def test_expasy_physicochemical_properties() -> None:
    # Basic WRKY-like peptide rich in K/R should have alkaline pI > 8 and negative GRAVY (hydrophilic)
    seq = "MDDGYRWRKYGQKVVKGNPNPRSYYKCTHPGCPVRKHVERASHDPKAVITTYEGKHNHDVP"
    props = compute_physicochemical_properties(seq)
    assert props["length_aa"] == len(seq)
    assert 6.5 <= props["mw_kda"] <= 7.5
    assert props["pi"] > 8.0
    assert props["gravy"] < 0
    assert props["aliphatic_index"] > 30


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
    assert classify_duplication_mode("Chr1", 100_000, "Chr1", 5_000_000) == "Dispersed / WGD-candidate"
    assert classify_duplication_mode("Chr1", 100_000, "Chr2", 100_000) == "Dispersed / WGD-candidate"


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


def test_local_gene_family_demo_e2e_via_api(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path)
    client = TestClient(app)

    job = client.post(
        "/api/jobs",
        json={
            "job_name": "E2E_WRKY_Local_Demo",
            "plugin_id": "plant-gene-family",
            "execution_mode": "local",
            "input_type": "demo",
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
    m = final["summary_metrics"]
    assert m["family_members"] == 24
    assert m["chromosomes"] == 3
    assert client.get(f"/api/jobs/{job_id}/file/four_in_one_svg").status_code == 200
    assert client.get(f"/api/jobs/{job_id}/file/chromosome_svg").status_code == 200
    assert client.get(f"/api/jobs/{job_id}/file/cis_svg").status_code == 200
    assert client.get(f"/api/jobs/{job_id}/file/kaks_svg").status_code == 200
    assert client.get(f"/api/jobs/{job_id}/file/report_html").status_code == 200
