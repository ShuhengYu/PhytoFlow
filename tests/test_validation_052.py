"""Offline consistency checks for the follow-up records. No server or third-party JAR required."""
from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
import json
from pathlib import Path

from phytoflow.core.worker_contract import mafft_command, alignment_record
from phytoflow.charts.specs import CHART_SPECS


ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "docs" / "review_v0.5.2"
SUPP = (ROOT / "manuscript/Supplementary_Information.md").read_text(encoding="utf8")


def load(name):
    return json.loads((REVIEW / f"{name}.json").read_text(encoding="utf8"))


def test_comparison_records():
    data = load("comparison")
    archive = load("../review_v0.5.1/validation")
    assert len(data["overlaps"]) == 5
    for obs, ref in zip(data["overlaps"], archive["compare"], strict=True):
        assert obs["tb_ids_equal"]
        assert obs["species"] == ref["species"] and obs["pair"] == ref["route"]
        assert sum(obs["pf_display"]) == obs["union"] == ref["union"]
        assert obs["pf_display"][2] == obs["shared"] == ref["shared"]
        assert "/".join(map(str,obs["pf_display"])) in SUPP
    assert sum(f["tb_rows"] for f in data["families"]) == 627
    for f, ref in zip(data["families"],archive["family"],strict=True):
        initial, strict, final = f["pf_and_external_summary"]
        assert f["name"] == ref["name"]
        assert f["table_rows_equal"] and f["restored_png"]
        assert f["checked_bars"] == f["tb_rows"]*3
        assert initial == final == [ref[k] for k in ("matched","zero","untested","up","down")]
        assert initial[:3] == strict[:3]
        pairs = [f"{r[3]}/{r[4]}" for r in (initial,strict,final)]
        row = [f['name'],*map(str,initial[:3]),*pairs]
        assert "| " + " | ".join(row) + " |" in SUPP


def test_interval_counts():
    data=load("gffread")
    assert data["version"]=="0.12.7"
    for key, name, n in [("4bd7d6","Darmor-bzh v10",108190), ("c7b73b","Chiifu v4.1",83470)]:
        for mode in ("standard","forced"):
            m=data[key][mode]
            assert n==m["phytoflow"]==m["same_with_cds_fallback"]==m["combined_ids"]
            assert m["extra_in_gffread"]==0
            assert m["gffread"]==m["same"]==n-m["missing_exon_with_cds"]
            assert f"| {name} | {mode.title()} | {n} | {m['gffread']} | {n-m['gffread']} | {n} |" in SUPP
    assert data["4bd7d6"]["standard"]["by_origin"]["cds_only_absent"]==48732


def test_thread_settings_and_alignment_hashes(tmp_path):
    f=tmp_path/"input file"
    a=tmp_path/"aligned"
    f.write_bytes(b"before\n")
    a.write_bytes(b"after\n")
    run=mafft_command("mafft",4,f)
    assert mafft_command("mafft",1,f)==["mafft","--auto","--thread","1",str(f)]
    assert alignment_record(f,a,run)=={
        "flags":["--auto","--thread","4","--threadit","0"],
        "proteins_sha256":sha256(f.read_bytes()).hexdigest(),
        "alignment_sha256":sha256(a.read_bytes()).hexdigest()
    }
    data=load("mafft")
    production=load("mafft_worker")
    assert production["complete"]=="completed"
    assert production["mafft"]==data["version"]
    assert production["flags"]==run[1:-1]
    assert production["proteins_sha256"]==data["input_sha256"]
    assert len(data["runs"])==11 and data["n"]==72
    labels={"one":"One thread", "four":"Four threads", "four_serial_refinement":"Serial refinement"}
    for setting, label in labels.items():
        group=[r for r in data["runs"] if r["group"]==setting]
        assert [r["index"] for r in group]==[1,2,3]
        assert len({r["sha256"] for r in group})==(3 if setting=="four" else 1)
        for r in group:
            if setting=="four_serial_refinement":
                assert r["sha256"]==production["alignment_sha256"]
                assert all(r[k]==production[k] for k in ("pairs","valid","median"))
            median=Decimal(str(r["median"])).quantize(Decimal("0.000001"), rounding=ROUND_HALF_UP)
            index=r["index"] if setting=="four" else "1 to 3"
            assert f"| {label} | {index} | {r['columns']} | {r['pairs']} | {r['valid']} | {median} |" in SUPP


def test_ssh_and_chart_receipts():
    ssh=load("ssh")
    assert all(v is True for k,v in ssh.items() if k!="metrics")
    assert ssh["metrics"]["num_samples"]==6 and ssh["metrics"]["total_genes"]==80
    demos=load("chart_replay")["checks"]
    # This is a frozen v0.5.2 paper receipt. Research charts were added in v0.6.
    assert set(demos)=={spec.id for spec in CHART_SPECS if spec.category in ("basic","advanced","omics")}
    assert len(demos)==24 and all(r["same_pixels"] for r in demos.values())
    assert len({r["pixel_sha256"] for r in demos.values()})==24


def test_native_evidence_scopes():
    for mode in ("native","frozen"):
        data=load(mode)["devices"]
        assert len(data)==4
        assert {(d["native"],d["arch"]) for d in data.values()} == {
            ("gtkwebkit2","x86_64"), ("edgechromium","AMD64"), ("wkwebview","x86_64"), ("wkwebview","arm64")
        }
        for d in data.values():
            assert all(d[k] for k in ("passed","rnaseq","genefamily","pick_file_cancelled","pick_directory_cancelled"))
            if mode=="frozen":
                assert all(d[k] for k in ("frozen","chart_files","replay","same_pixels",
                                           "pick_file_selected","pick_directory_selected"))
    for name in ("windows_save","linux_save","linux_frozen_save"):
        rec=load(name)
        assert rec["frozen"]==(name!="linux_save")
        assert all(rec[k] for k in ("save_cancelled","save_dialog","native_download","replay","same_pixels"))


def test_save_chart(tmp_path):
    from unittest.mock import Mock, patch
    import pytest
    from phytoflow.main import _save_chart
    dialog, manager = Mock(), Mock()
    src = tmp_path/"chart.zip"
    src.write_bytes(b"original")
    dest = tmp_path/"重绘 example.zip"
    manager.resolve_render_file.return_value = None
    with pytest.raises(FileNotFoundError):
        _save_chart(dialog,30,manager,"missing","zip")
    dialog.create_file_dialog.assert_not_called()
    manager.resolve_render_file.return_value = src
    dialog.create_file_dialog.return_value = None
    assert not _save_chart(dialog,30,manager,"abc","zip")
    assert not dest.exists()
    for path in (str(dest), (str(dest),)):
        dialog.create_file_dialog.return_value=path
        assert _save_chart(dialog,30,manager,"abc","zip")
        assert dest.read_bytes()==src.read_bytes()
        dest.write_bytes(b"previous")
        with patch("phytoflow.main.shutil.copyfileobj",side_effect=OSError("disk full")):
            with pytest.raises(OSError):
                _save_chart(dialog,30,manager,"abc","zip")
        assert dest.read_bytes()==b"previous"
        assert set(tmp_path.iterdir())=={src,dest}


def test_replay_consistency():
    snapshot=load("../review_v0.5.1/validation")
    validation=snapshot["refit"]["jobs"]
    records={x["key"]:x for x in load("libraries")}
    assert len(records)==4
    samples={x["sample"]:x["run"] for x in snapshot["samples"]}
    assert sum(int(x["pairs"]) for x in snapshot["samples"])==151287625
    checked=set()
    for species, tag in [("B. napus","bna"),("B. rapa","bra")]:
        hashes=set()
        for tool in ("salmon","hisat2"):
            rec=load(f"{tag}_{tool}")
            key=rec["key"]
            assert rec["resume"] is False and rec["fq_checked"]==12 and rec["same_inputs"]
            counts=records[key]
            assert counts["genes"]==snapshot["de"][key]["rows"]
            assert len(counts["libraries"])==6
            for lib in counts["libraries"]:
                assert samples[lib["sample"]]==lib["run"]
                checked.add(lib["run"])
            hashes.add(counts["read_set_sha256"])
            assert rec["same_counts"]==(rec["counts_sha256"]==validation[key]["counts_sha256"])
            assert rec["same_counts"] and all(r["changed"]==r["max_abs"]==r["sum_abs"]==0 for r in counts["libraries"])
            for engine in (("DESeq2","edgeR") if tool=="salmon" else ("DESeq2",)):
                de=rec[engine.lower()]
                ident=de["key"]
                assert de["old"]==snapshot["de"][ident]["sig"]
                assert de["new"]==de["old"]-de["lost"]+de["gained"]
                assert de["same_table"]==(de["sha256"]==validation[ident]["de_sha256"])
                assert de["same_table"] and de["lost"]==de["gained"]==de["reversed"]==0
                route="Salmon" if tool=="salmon" else "HISAT2"
                assert f"| {species} | {route} | {engine} | {de['old']:,} | {de['new']:,} | 0 | 0 | 0 |" in SUPP
        assert len(hashes)==1
    assert len(checked)==12 and checked==set(samples.values())
