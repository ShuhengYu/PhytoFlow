"""Keep the local analysis interfaces consistent across feature modules."""

from fastapi.testclient import TestClient
import pytest

from phytoflow.api.app import create_app
from phytoflow.comparative import formats, tools


@pytest.mark.parametrize("name,module,fields,key,unit", [
    ("asm_files", "M1", "role file_id bytes sha256", "file_id", "bytes"),
    ("asm_hifi_fastq", "M1", "", "", "DNA"),
    ("depth_bams", "M3", "accession assembly_id bam_id index_id source", "accession", "ID"),
    ("depth_targets_bed", "M3", "chrom start end locus_id gene_id subgenome", "chrom start end locus_id gene_id", "bp"),
    ("depth_reference_bed", "M3", "chrom start end", "chrom start end", "bp"),
    ("gsea_ranks", "M4", "gene_id metric", "gene_id", "score"),
    ("gsea_sets", "M4", "set_id gene_id", "set_id gene_id", "ID"),
    ("rna_design", "M4", "sample_id condition", "sample_id", ""),
])
def test_input_identity(name, module, fields, key, unit):
    spec = formats.SCHEMA[name]
    assert spec["module"] == module
    assert spec["kind"] == ("fastq" if name == "asm_hifi_fastq" else name)
    assert spec["fields"] == fields.split() and spec["key"] == key.split()
    assert spec["unit"] == unit
    if name == "rna_design":
        assert spec["optional"] == ["batch", "time"]


def test_selected_commands_and_optional_dependencies():
    expected = {
        "asm_qc": ("quast", "busco"),
        "asm_liftoff": ("liftoff", "minimap2"),
        "asm_hifi": ("hifiasm",),
        "absence": ("tblastn",),
        "absence_miniprot": ("miniprot",),
        "absence_both": ("tblastn", "miniprot"),
        "depth_samtools": ("samtools",),
        "depth_bedtools": ("samtools", "bedtools"),
        "depth_mosdepth": ("samtools", "mosdepth"),
    }
    assert {k: tools.REQUIRES[k] for k in expected} == expected
    assert len(tools.REQUIRES) == 18
    assert set(tools.SPECS) == set().union(*tools.REQUIRES.values())
    assert not {"yahs", "edta", "braker3", "eggnog_mapper"} & set(tools.SPECS)


def test_analysis_routes_and_session_boundaries(tmp_path):
    jobs = {"POST /inputs", "POST /preflight", "POST /jobs", "GET /jobs", "GET /jobs/{key}",
            "POST /jobs/{key}/cancel", "GET /file/{key}/results.zip"}
    groups = {
        "/api/assembly-pipe": jobs | {"POST /jobs/{key}/import-m1", "POST /bundles",
                                     "POST /jobs/{key}/reattach", "POST /jobs/{key}/export-native",
                                     "DELETE /inputs/{file_id}"},
        "/api/comparative/depth": jobs | {"GET /jobs/{key}/depth-input"},
        "/api/comparative/project-builder": {"POST /preview"},
        "/api/rna-analysis": {"POST /gsea", "POST /design", "POST /trends"},
    }
    app = create_app(data_dir=tmp_path, api_token="test-session")
    expected = set()
    for prefix, routes in groups.items():
        for route in routes:
            method, suffix = route.split()
            expected.add((method, prefix + suffix))
    registered = {(method.upper(), path) for path, methods in app.openapi()["paths"].items()
                  if path.startswith(tuple(groups)) for method in methods}
    assert registered == expected
    with TestClient(app) as client:
        for method, path in sorted(expected):
            url = path.format(key="example", file_id="example")
            assert client.request(method, url).status_code == 401, url
