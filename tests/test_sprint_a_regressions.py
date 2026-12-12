"""Sprint A P0 Regression Suite — locks every defect reproduced in docs/review_v0.4.0/."""

from __future__ import annotations

import gzip
import importlib.util
import io
import json
import math
import zipfile
from pathlib import Path
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from phytoflow.api.app import create_app
from phytoflow.charts.engine import BioChartManager, auto_map_columns
from phytoflow.charts.io_parser import parse_delimited_text
from phytoflow.charts.renderers_advanced import render_cluster_heatmap, render_corr_heatmap, render_venn_petal
from phytoflow.charts.renderers_basic import render_pca_score, render_pcoa_plot, render_scatter_reg, render_stacked_bar
from phytoflow.charts.renderers_omics import render_chrom_map, render_volcano_plot
from phytoflow.charts.specs import CHART_SPEC_MAP
from phytoflow.core.gene_family import (
    _NG_S_SITES,
    analyze_duplications_and_kaks,
    compute_nei_gojobori_kaks_detailed,
    deduplicate_cis_canonical_sites,
    scan_plant_cis_elements,
)
from phytoflow.core.job_manager import JobManager
from phytoflow.core.local_engine import (
    run_differential_expression_python,
    run_hypergeometric_enrichment,
    run_local_rnaseq_job,
)
from phytoflow.core.local_gf_engine import run_local_gene_family_job
from phytoflow.core.models import JobConfig, PreflightRequest
from phytoflow.core.mpl_lock import MPL_RENDER_LOCK
from phytoflow.core.preflight import check_pe_library_protocol, normalize_plant_gene_id, run_preflight

ROOT = Path(__file__).resolve().parent.parent


def _load_script_module(name: str, rel_path: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel_path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# 1. Three-way Plant Gene ID Normalization Parity & 3'-UMI Protocol Guard
# ---------------------------------------------------------------------------


def test_three_way_gene_id_normalization_parity() -> None:
    m1 = _load_script_module("m1_remote_check", "plugins/plant-rnaseq/scripts/run_rnaseq_remote.py")
    m2 = _load_script_module("m2_remote_check", "plugins/plant-gene-family/scripts/run_genefamily_remote.py")

    for raw, attrs, expected in [
        ("gene:BjuA001", {}, "BjuA001"),
        ("gene-AT1G01010", {"locus_tag": "AT1G01010"}, "AT1G01010"),
        ("LOC106399999", {"locus_tag": "BnaA01g00010D"}, "BnaA01g00010D"),
    ]:
        got = [
            normalize_plant_gene_id(raw, attrs),
            m1.normalize_plant_gene_id(raw, attrs),
            m2.normalize_gene_id(raw, attrs),
        ]
        assert got == [expected, expected, expected]


def test_3prime_poly_t_protocol_guard_blocks_preflight_and_remote_m1(tmp_path: Path) -> None:
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    r1 = fq_dir / "S1_1.fastq.gz"
    r2 = fq_dir / "S1_2.fastq.gz"
    with gzip.open(r1, "wt", encoding="utf-8") as f1, gzip.open(r2, "wt", encoding="utf-8") as f2:
        for i in range(100):
            # Mimic PRJNA1222333: 90% R1 contains poly(T)10, 2% R2 contains poly(T)10
            s1 = ("ACGTTAGCATGCTAG" + "T" * 20 + "ACGTA") if i < 90 else ("ACGT" * 10)
            s2 = ("ACGTTAGCATGCTAG" + "T" * 20 + "ACGTA") if i < 2 else ("TGCA" * 10)
            f1.write(f"@r{i}/1\n{s1}\n+\n{'I' * len(s1)}\n")
            f2.write(f"@r{i}/2\n{s2}\n+\n{'I' * len(s2)}\n")

    proto = check_pe_library_protocol(r1, r2)
    assert proto["suspicious_3prime"] is True
    assert proto["ok"] is False

    # Remote M1 check agrees
    m1 = _load_script_module("m1_proto_check", "plugins/plant-rnaseq/scripts/run_rnaseq_remote.py")
    ok_r, msg_r = m1.check_pe_library_protocol(r1, r2)
    assert ok_r is False and "PROTOCOL_3PRIME_MISMATCH" in msg_r

    # Preflight emits blocking error
    genome = tmp_path / "g.fa"
    genome.write_text(">Chr1\n" + "ACGT" * 50 + "\n", encoding="utf-8")
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\nChr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=G1\n", encoding="utf-8")
    rep = run_preflight(
        PreflightRequest(
            mode="local",
            input_type="fastq",
            fastq_dir=str(fq_dir),
            genome_fasta=str(genome),
            annotation_gff=str(gff),
        )
    )
    assert rep.ok is False
    assert any(c.code == "PROTOCOL_3PRIME_MISMATCH" and c.severity == "error" for c in rep.checks)


# ---------------------------------------------------------------------------
# 2. Zero Silent Fallbacks in Local M1/M2 & Strict Statistical Guardrails
# ---------------------------------------------------------------------------


def test_local_gf_real_mode_never_fabricates_mock_members(tmp_path: Path) -> None:
    # Build 35 non-WRKY genes (Codex recheck.py probe!)
    genome = tmp_path / "non_wrky.fa"
    gff = tmp_path / "non_wrky.gff3"
    cds_unit = "ATG" + "GCT" * 40 + "TAA"
    seq_parts = []
    gff_lines = ["##gff-version 3"]
    pos = 1
    for i in range(1, 36):
        seq_parts.append("A" * 50 + cds_unit + "C" * 50)
        s = pos + 50
        e = s + len(cds_unit) - 1
        gff_lines.append(f"Chr1\tSim\tgene\t{s}\t{e}\t.\t+\t.\tID=G{i:02d};Name=SYM{i:02d}")
        gff_lines.append(f"Chr1\tSim\tmRNA\t{s}\t{e}\t.\t+\t.\tID=G{i:02d}.1;Parent=G{i:02d}")
        gff_lines.append(f"Chr1\tSim\tCDS\t{s}\t{e}\t.\t+\t.\tID=cds{i:02d};Parent=G{i:02d}.1")
        pos += 100 + len(cds_unit)
    genome.write_text(">Chr1\n" + "".join(seq_parts) + "\n", encoding="utf-8")
    gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

    # 1. Missing genome/gff in real mode MUST raise (never fall back to synthetic WRKY demo)
    cfg_missing = JobConfig(
        job_name="real_missing",
        plugin_id="plant-gene-family",
        execution_mode="local",
        input_type="fastq",
    )
    with pytest.raises(RuntimeError, match="reference genome FASTA"):
        run_local_gene_family_job("j1", cfg_missing, tmp_path / "w1", lambda m: None, lambda *a: None)

    # 2. Missing HMM profile / hmmsearch in real mode MUST raise (never fabricate 30 fake members!)
    cfg_no_hmm = JobConfig(
        job_name="real_no_hmm",
        plugin_id="plant-gene-family",
        execution_mode="local",
        input_type="fastq",
        genome_fasta=str(genome),
        annotation_gff=str(gff),
    )
    with pytest.raises(RuntimeError, match="HMM profile"):
        run_local_gene_family_job("j2", cfg_no_hmm, tmp_path / "w2", lambda m: None, lambda *a: None)

    # 3. Real hmmsearch returning legitimate 0 hits completes honestly with 0 members
    fake_hmm = tmp_path / "fake.hmm"
    fake_hmm.write_text("HMMER3/f\n//\n", encoding="utf-8")
    cfg_zero = JobConfig(
        job_name="real_zero_hits",
        plugin_id="plant-gene-family",
        execution_mode="local",
        input_type="fastq",
        genome_fasta=str(genome),
        annotation_gff=str(gff),
        hmm_profile=str(fake_hmm),
    )

    class _FakeProc:
        returncode = 0
        stdout = ""
        stderr = ""

    def _fake_subproc(cmd, **kwargs):
        # Write header-only domtblout (0 hits)
        dom_idx = cmd.index("--domtblout") + 1
        Path(cmd[dom_idx]).write_text("# empty domtblout\n", encoding="utf-8")
        return _FakeProc()

    with patch("phytoflow.core.local_gf_engine.shutil.which", side_effect=lambda b: "/usr/bin/hmmsearch" if b == "hmmsearch" else None), patch(
        "phytoflow.core.local_gf_engine.subprocess.run", side_effect=_fake_subproc
    ):
        res = run_local_gene_family_job("j3", cfg_zero, tmp_path / "w3", lambda m: None, lambda *a: None)
    assert res["summary_metrics"]["family_members"] == 0
    df_mem = pd.read_csv(res["outputs"]["family_members"], sep="\t")
    assert len(df_mem) == 0


def test_python_de_rejects_typo_groups_and_disables_sig_without_replicates() -> None:
    # Codex recheck.py probe: 1 sample/group, 100 constant rows (10 vs 10) + 1 jump (1 vs 10000)
    rows = [{"gene_id": f"G{i:03d}", "C1": 10, "T1": 10} for i in range(100)]
    rows.append({"gene_id": "G100", "C1": 1, "T1": 10000})
    counts_df = pd.DataFrame(rows)
    sg = {"C1": "Ctrl", "T1": "Trt"}

    # Misspelled group MUST raise ValueError (never switch to first two sorted groups!)
    with pytest.raises(ValueError, match="Available groups"):
        run_differential_expression_python(counts_df, sg, "Control", "Treatment")

    # Valid group names but n=1 per group -> descriptive log2FC only, ALL pvalue & padj strictly NaN!
    res = run_differential_expression_python(counts_df, sg, "Ctrl", "Trt")
    assert res["pvalue"].isna().all()
    assert res["padj"].isna().all()
    assert res["stat"].isna().all()
    g100 = res[res["gene_id"] == "G100"].iloc[0]
    assert g100["log2FoldChange"] > 5.0
    assert g100["de_status"] == "no_replicates"


def test_full_universe_go_enrichment_bh_includes_zero_hit_terms(tmp_path: Path) -> None:
    annot = tmp_path / "go.tsv"
    bg = [f"G{i:03d}" for i in range(100)]
    degs = bg[:10]
    lines = ["gene_id\tterm_id\tterm_name\tontology"]
    # Term 1: 5 hits out of 10 genes
    for g in bg[:5] + bg[10:15]:
        lines.append(f"{g}\tGO:0000001\tHit Term\tBP")
    # Terms 2..10: 9 eligible terms with k == 0 hits (all genes in bg[20..99])
    for t_idx in range(2, 11):
        base = 20 + (t_idx - 2) * 8
        for g in bg[base : base + 8]:
            lines.append(f"{g}\tGO:{t_idx:07d}\tZero Term {t_idx}\tBP")
    annot.write_text("\n".join(lines) + "\n", encoding="utf-8")

    df = run_hypergeometric_enrichment(degs, bg, annot)
    assert len(df) == 1
    row = df.iloc[0]
    assert int(row["eligible_terms_tested"]) == 10
    # BH over m=10 terms multiplies smallest p-value by 10 (not 1!)
    assert float(row["padj"]) == pytest.approx(min(1.0, float(row["pvalue"]) * 10.0), rel=1e-6)


def test_local_matrix_mode_emits_cpm_not_fake_tpm(tmp_path: Path) -> None:
    cnt = tmp_path / "counts.tsv"
    cnt.write_text(
        "gene_id\tC1\tC2\tT1\tT2\n"
        "G1\t100\t110\t900\t950\n"
        "G2\t500\t520\t50\t45\n"
        "G3\t200\t205\t198\t202\n"
        "G4\t300\t310\t295\t305\n"
        "G5\t400\t390\t410\t405\n",
        encoding="utf-8",
    )
    ss = tmp_path / "ss.csv"
    ss.write_text("sample,condition\nC1,Control\nC2,Control\nT1,Treatment\nT2,Treatment\n", encoding="utf-8")
    cfg = JobConfig(
        job_name="matrix_cpm_test",
        plugin_id="plant-rnaseq",
        execution_mode="local",
        input_type="matrix",
        counts_matrix=str(cnt),
        sample_sheet=str(ss),
    )
    res = run_local_rnaseq_job("j_mat", cfg, tmp_path / "w_mat", lambda m: None, lambda *a: None)
    assert "cpm_matrix" in res["outputs"]
    assert "tpm_matrix" not in res["outputs"]
    assert res["summary_metrics"]["expression_unit"] == "CPM"
    assert Path(res["outputs"]["cpm_matrix"]).exists()


def test_job_manager_execution_plan_rejects_unsupported_combinations(tmp_path: Path) -> None:
    jm = JobManager(data_dir=tmp_path)
    with pytest.raises(RuntimeError, match="salmon"):
        jm._validate_execution_plan(
            JobConfig(job_name="bad_aligner", plugin_id="plant-rnaseq", execution_mode="remote_ssh", input_type="fastq", aligner="kallisto")
        )
    with pytest.raises(RuntimeError, match="deseq2"):
        jm._validate_execution_plan(
            JobConfig(job_name="bad_de", plugin_id="plant-rnaseq", execution_mode="remote_ssh", input_type="matrix", de_method="py_nb")
        )
    with pytest.raises(RuntimeError, match="fasttree"):
        jm._validate_execution_plan(
            JobConfig(job_name="bad_tree", plugin_id="plant-gene-family", execution_mode="remote_ssh", input_type="fastq", tree_method="upgma_local")
        )
    with pytest.raises(RuntimeError, match="Unregistered plugin_id"):
        jm._validate_execution_plan(
            JobConfig(job_name="bad_plug", plugin_id="nonexistent-plugin", execution_mode="local", input_type="demo")
        )


# ---------------------------------------------------------------------------
# 3. M2 NG86 Stop-Codon Formula, Descriptive Ka/Ks, Cis Canonical Dedup, Naming
# ---------------------------------------------------------------------------


def test_ng86_stop_codon_denominator_and_saturation_cap() -> None:
    # Nei & Gojobori (1986) Eq. 1: TAT (Tyr) pos 3 has 1 syn (TAC) and 2 stops (TAA, TAG) -> f_s = 1/1 = 1.0!
    assert _NG_S_SITES["TAT"] == pytest.approx(1.0, abs=1e-9)
    assert _NG_S_SITES["TAC"] == pytest.approx(1.0, abs=1e-9)
    # TGT (Cys) pos 3 has 1 syn (TGC), 1 non (TGG), 1 stop (TGA) -> f_s = 1/2 = 0.5!
    assert _NG_S_SITES["TGT"] == pytest.approx(0.5, abs=1e-9)
    assert _NG_S_SITES["TGC"] == pytest.approx(0.5, abs=1e-9)

    # Ks > 2.0 must be flagged saturated_ks_gt2 with Ka_Ks = None
    # Construct 30 Gly codons with 22/30 synonymous diffs -> raw_ps = 22/30 = 0.7333 < 0.74 -> Ks = 2.86 > 2.0
    prot = "M" + "G" * 30
    cds1 = "ATG" + "GGT" * 30
    cds2 = "ATG" + "GGC" * 22 + "GGT" * 8
    det = compute_nei_gojobori_kaks_detailed(prot, prot, cds1, cds2)
    assert det["Ks"] is not None and det["Ks"] > 2.0
    assert det["Ka_Ks"] is None
    assert det["status"] == "saturated_ks_gt2"

    # Descriptive ratio note never emits automatic "Purifying" or "Positive" verdict
    prot_ok = "M" + "G" * 30 + "Y" * 10
    cds_a = "ATG" + "GGT" * 30 + "TAT" * 10
    cds_b = "ATG" + "GGC" * 6 + "GGT" * 24 + "TAC" * 2 + "TAT" * 8
    mem = pd.DataFrame([
        {"gene_id": "G1", "project_id": "PF_WRKY_001", "family_name": "PF_WRKY_001", "chrom": "Chr1", "start": 1000},
        {"gene_id": "G2", "project_id": "PF_WRKY_002", "family_name": "PF_WRKY_002", "chrom": "Chr1", "start": 50000},
    ])
    kdf = analyze_duplications_and_kaks(mem, {"G1": prot_ok, "G2": prot_ok}, {"G1": cds_a, "G2": cds_b})
    assert len(kdf) == 1
    note = str(kdf.iloc[0]["ratio_note"])
    assert "Purifying" not in note and "Positive" not in note
    assert "descriptive" in note.lower()


def test_cis_reverse_complement_canonical_deduplication() -> None:
    # Single CGTCA site on '+' has reverse complement TGACG at the exact same physical coordinate on '-'
    prom = "AAAAA" + "CGTCA" + "TTTTT"
    _, hits_df = scan_plant_cis_elements({"AT1G01010": prom})
    meja_raw = hits_df[hits_df["element"].isin(["CGTCA-motif", "TGACG-motif"])]
    assert len(meja_raw) == 2
    canon_df = deduplicate_cis_canonical_sites(hits_df)
    meja_canon = canon_df[canon_df["canonical_motif"] == "MeJA_CGTCA_TGACG"]
    assert len(meja_canon) == 1
    assert meja_canon.iloc[0]["evidence_type"] == "in_silico_predicted_motif"


# ---------------------------------------------------------------------------
# 4. All 5+ Reproduced BioChart Bugs + Shared MPL_RENDER_LOCK
# ---------------------------------------------------------------------------


def test_venn4_all_15_regions_geometrically_exact() -> None:
    # Codex recheck.py exact geometric hit-test across all 15 non-empty subsets of {A, B, C, D}
    names = ["A", "B", "C", "D"]
    cols = {nm: [] for nm in names}
    expected_counts = {}
    uid = 0
    for mask in range(1, 16):
        cnt = mask * 10 + 3  # unique distinct count per subset
        sub = tuple(i for i in range(4) if (mask >> i) & 1)
        expected_counts["".join(names[i] for i in sub)] = str(cnt)
        for _ in range(cnt):
            uid += 1
            for i in range(4):
                if i in sub:
                    cols[names[i]].append(f"G{uid}")
    max_len = max(len(v) for v in cols.values())
    df = pd.DataFrame({k: v + [""] * (max_len - len(v)) for k, v in cols.items()})

    fig, _ = render_venn_petal(df, {"sets": names}, {"force_petal": False})
    try:
        ax = fig.axes[0]
        ellipses = ax.patches[:4]
        assert len(ellipses) == 4
        mismatches = {}
        for txt in ax.texts:
            s = txt.get_text().strip()
            if not s.isdigit():
                continue
            tx, ty = txt.get_position()
            inside = []
            for idx, ell in enumerate(ellipses):
                cx, cy = ell.center
                ang = math.radians(ell.angle)
                dx, dy = tx - cx, ty - cy
                rx = dx * math.cos(-ang) - dy * math.sin(-ang)
                ry = dx * math.sin(-ang) + dy * math.cos(-ang)
                val = (rx / (ell.width / 2.0)) ** 2 + (ry / (ell.height / 2.0)) ** 2
                if val <= 1.0:
                    inside.append(names[idx])
            actual_region = "".join(inside)
            exp_region = [k for k, v in expected_counts.items() if v == s][0]
            if actual_region != exp_region:
                mismatches[exp_region] = actual_region
        assert mismatches == {}, f"4-set Venn label geometry mismatches: {mismatches}"
    finally:
        plt.close(fig)


def test_volcano_does_not_map_raw_pvalue_to_padj_and_validates_bounds() -> None:
    tsv = "gene_id\tlog2FoldChange\tpvalue\nG1\t2.5\t0.001\nG2\t-2.1\t0.004\nG3\t0.0\t0.001\n"
    tbl = parse_delimited_text(tsv, filename="raw_p_only.tsv")
    mapped = auto_map_columns(CHART_SPEC_MAP["volcano_plot"], tbl)
    # padj MUST stay blank when only raw pvalue is present!
    assert mapped["padj"] == ""

    with pytest.raises(ValueError, match="No significance"):
        render_volcano_plot(tbl.df, mapped, {})

    # Explicit raw P mode succeeds and handles lfc_cut=0 without double-counting lfc==0!
    mapped_raw = {**mapped, "padj": "pvalue"}
    fig, meta = render_volcano_plot(tbl.df, mapped_raw, {"p_scale": "raw_p", "lfc_cut": 0.0, "padj_cut": 0.05})
    try:
        assert meta["n_up"] == 1 and meta["n_down"] == 1
        assert "Raw P-value" in fig.axes[0].get_ylabel()
    finally:
        plt.close(fig)

    # Out-of-range P > 1 rejected
    bad_df = pd.DataFrame({"gene_id": ["G1"], "log2FoldChange": [2.0], "padj": [1.5]})
    with pytest.raises(ValueError, match="outside \\[0, 1\\]"):
        render_volcano_plot(bad_df, {"gene": "gene_id", "lfc": "log2FoldChange", "padj": "padj"}, {})


def test_chrom_map_ignores_length_aa_sorts_naturally_and_handles_10_groups(tmp_path: Path) -> None:
    rows = []
    for i in range(10):
        rows.append(
            {
                "family_name": f"PF_WRKY_{i+1:03d}",
                "gene_id": f"AT{i+1}G00010",
                "chrom": f"ChrA{(10 - i):02d}",
                "start": (i + 1) * 1_000_000,
                "length_aa": 350 + i * 20,
                "group": f"Sub_{i}",
            }
        )
    df = pd.DataFrame(rows)
    tbl = parse_delimited_text(df.to_csv(sep="\t", index=False), filename="family_members.tsv")
    mapped = auto_map_columns(CHART_SPEC_MAP["chrom_map"], tbl)
    # length_aa MUST NOT be mapped as chrom_len!
    assert mapped["chrom_len"] == ""

    # Explicitly mis-mapping length_aa as chrom_len MUST raise clear ValueError
    with pytest.raises(ValueError, match="length_aa"):
        render_chrom_map(df, {**mapped, "chrom_len": "length_aa"}, {})

    # 10 groups render cleanly without KeyError, chromosomes sorted naturally
    fig, meta = render_chrom_map(df, {**mapped, "group": "group"}, {})
    try:
        assert meta["n_groups"] == 10
        assert meta["length_source"] == "relative_max_start"
        chrom_labels = [t.get_text() for t in fig.axes[0].texts if t.get_text().startswith("ChrA")]
        assert chrom_labels[:3] == ["ChrA01", "ChrA02", "ChrA03"]
        assert chrom_labels[-1] == "ChrA10"
    finally:
        plt.close(fig)


def test_hist_50001_rows_zip_is_not_truncated(tmp_path: Path) -> None:
    mgr = BioChartManager(data_dir=tmp_path)
    vals = "\n".join(str(i) for i in range(50_001))
    ds = mgr.parse_upload(chart_id="hist_kde", filename="big50001.tsv", content_text="value\n" + vals + "\n")
    ren = mgr.render_chart(chart_id="hist_kde", dataset_id=ds["dataset_id"], mapping={"value": "value"}, options={"dpi": 120})
    assert ren["stats"]["n_values"] == 50_001
    zip_path = mgr.resolve_render_file(ren["render_id"], "zip")
    assert zip_path is not None
    with zipfile.ZipFile(zip_path) as zf:
        exported = pd.read_csv(io.BytesIO(zf.read("input_data.tsv")), sep="\t")
    assert len(exported) == 50_001
    assert int(exported["value"].max()) == 50_000


def test_pca_501_samples_11_groups_no_truncation_and_exact_95pct_ellipse() -> None:
    rng = np.random.default_rng(42)
    n = 501
    df = pd.DataFrame({
        "sample": [f"S{i:03d}" for i in range(n)],
        "group": [f"G{i % 11:02d}" for i in range(n)],
        "f1": rng.normal(size=n),
        "f2": rng.normal(size=n),
        "f3": rng.normal(size=n),
    })
    fig, meta = render_pca_score(df, {"sample": "sample", "group": "group", "features": ["f1", "f2", "f3"]}, {"ellipse": True})
    try:
        assert meta["n_input"] == 501
        assert meta["n_samples"] == 501
        assert meta["n_visible"] == 501
        assert meta["n_groups"] == 11
        assert meta["ellipse_radius_95"] == pytest.approx(2.4477, abs=1e-3)
        plotted_pts = sum(len(col.get_offsets()) for col in fig.axes[0].collections)
        assert plotted_pts == 501
    finally:
        plt.close(fig)


def test_pcoa_braycurtis_rejects_negatives_and_all_zero_rows() -> None:
    df_neg = pd.DataFrame({
        "sample": ["S1", "S2", "S3", "S4"],
        "group": ["A", "A", "B", "B"],
        "f1": [-2.0, 1.0, 3.0, 4.0],
        "f2": [1.0, 2.0, 3.0, 4.0],
    })
    with pytest.raises(ValueError, match="non-negative"):
        render_pcoa_plot(df_neg, {"sample": "sample", "group": "group", "features": ["f1", "f2"]}, {"metric": "braycurtis"})

    df_zero = pd.DataFrame({
        "sample": ["S1", "S2", "S3", "S4"],
        "group": ["A", "A", "B", "B"],
        "f1": [0.0, 0.0, 3.0, 4.0],
        "f2": [0.0, 0.0, 3.0, 4.0],
    })
    with pytest.raises(ValueError, match="Undefined"):
        render_pcoa_plot(df_zero, {"sample": "sample", "group": "group", "features": ["f1", "f2"]}, {"metric": "braycurtis"})


def test_stacked_bar_13_equal_components_other_before_normalization() -> None:
    df = pd.DataFrame({"x": ["Root"] * 13, "stack": [f"T{i:02d}" for i in range(13)], "y": [10.0] * 13})
    fig, _ = render_stacked_bar(df, {"x": "x", "stack": "stack", "y": "y"}, {"normalize": True})
    try:
        heights = [p.get_height() for p in fig.axes[0].patches]
        assert len(heights) == 13  # 12 + Other
        for h in heights:
            assert h == pytest.approx(100.0 / 13.0, abs=1e-4)
        assert sum(heights) == pytest.approx(100.0, abs=1e-4)
    finally:
        plt.close(fig)


def test_scatter_corr_and_cluster_heatmap_p0_fixes() -> None:
    # 1. Scatter shows BOTH Pearson P and Spearman P distinctly
    df_sc = pd.DataFrame({"x": [1, 2, 3, 4, 5, 6], "y": [1.1, 2.0, 2.9, 4.2, 5.1, 15.0]})
    fig, meta = render_scatter_reg(df_sc, {"x": "x", "y": "y"}, {})
    try:
        assert meta["pearson_p"] is not None and meta["spearman_p"] is not None
        ann_txt = " ".join(t.get_text() for t in fig.axes[0].texts)
        assert "Pearson r =" in ann_txt and "Spearman ρ =" in ann_txt
        assert ann_txt.count("P =") == 2
    finally:
        plt.close(fig)

    # 2. Correlation heatmap shows NA (not 0.0) for constant column
    df_cor = pd.DataFrame({"A": [1, 2, 3, 4], "B": [2, 4, 6, 8], "CONST": [5, 5, 5, 5]})
    fig, _ = render_corr_heatmap(df_cor, {"features": ["A", "B", "CONST"]}, {"show_values": True})
    try:
        texts = [t.get_text().strip() for t in fig.axes[0].texts]
        assert "NA" in texts
        assert "0.00" not in texts
    finally:
        plt.close(fig)

    # 3. Cluster heatmap runs cleanly with unclipped linkage separate from display clipping
    df_hm = pd.DataFrame({
        "gene": ["G1", "G2", "G3", "G4"],
        "S1": [1, 1, 100, 1],
        "S2": [1, 1, 1, 100],
        "S3": [1, 2, 1, 1],
        "S4": [1000, 10, 1, 1],
    })
    fig, meta = render_cluster_heatmap(df_hm, {"row_id": "gene", "values": ["S1", "S2", "S3", "S4"]}, {"preset": "row_zscore"})
    try:
        assert meta["rows"] == 4 and meta["cols"] == 4
    finally:
        plt.close(fig)


def test_global_mpl_render_lock_is_shared(tmp_path: Path) -> None:
    app = create_app(data_dir=tmp_path)
    assert app.state.chart_manager._render_lock is MPL_RENDER_LOCK


def test_gmove_exonless_cds_utr_reconstruction_parity(tmp_path: Path) -> None:
    """Gmove/BnaOmics Darmor-bzh v10 GFF3 has mRNA+CDS+UTR with zero 'exon'/'gene' rows."""
    import importlib.util

    from phytoflow.core.preflight import clean_plant_gff_and_extract_transcripts

    fa = tmp_path / "bna.fa"
    fa.write_text(">A01\n" + ("ACGT" * 800) + "\n", encoding="utf-8")
    # Real Darmor-bzh v10 structure: A01p00020.1_BnaDAR (exons=3, model_size=980)
    gff = tmp_path / "bna_gmove.gff3"
    gff.write_text(
        "A01\tGmove\tmRNA\t1351\t2505\t810\t-\t.\tID=A01p00020.1_BnaDAR;Name=A01p00020.1_BnaDAR\n"
        "A01\tGmove\tUTR\t1351\t1480\t.\t-\t.\tParent=A01p00020.1_BnaDAR\n"
        "A01\tGmove\tCDS\t1481\t1862\t.\t-\t.\tParent=A01p00020.1_BnaDAR\n"
        "A01\tGmove\tCDS\t1953\t2247\t.\t-\t.\tParent=A01p00020.1_BnaDAR\n"
        "A01\tGmove\tCDS\t2333\t2465\t.\t-\t.\tParent=A01p00020.1_BnaDAR\n"
        "A01\tGmove\tUTR\t2466\t2505\t.\t-\t.\tParent=A01p00020.1_BnaDAR\n",
        encoding="utf-8",
    )

    local_out = clean_plant_gff_and_extract_transcripts(fa, gff, tmp_path / "local_ref")
    local_tx = Path(local_out["transcripts_fa"]).read_text(encoding="utf-8").splitlines()
    assert local_tx[0].startswith(">A01p00020.1_BnaDAR")
    local_seq = "".join(local_tx[1:])
    assert len(local_seq) == 980
    local_exons = [ln for ln in Path(local_out["cleaned_gff"]).read_text(encoding="utf-8").splitlines() if "\texon\t" in ln]
    assert len(local_exons) == 3

    # Verify remote M1 worker matches identically
    spec = importlib.util.spec_from_file_location(
        "run_rnaseq_remote",
        Path(__file__).resolve().parent.parent / "plugins" / "plant-rnaseq" / "scripts" / "run_rnaseq_remote.py",
    )
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    clean_gtf, _t2g, remote_tfa, gene_lens = mod.clean_gff_and_extract_transcripts(fa, gff, tmp_path / "remote_ref")
    assert gene_lens["A01p00020.1_BnaDAR"] == 980
    remote_exons = [ln for ln in clean_gtf.read_text(encoding="utf-8").splitlines() if "\texon\t" in ln]
    assert len(remote_exons) == 3
    remote_seq = "".join(remote_tfa.read_text(encoding="utf-8").splitlines()[1:])
    assert remote_seq == local_seq
