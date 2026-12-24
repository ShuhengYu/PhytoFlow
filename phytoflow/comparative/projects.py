"""Turn a verified example or a data-only upload into a self-contained comparative input."""
from __future__ import annotations

import gzip
import json
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

from phytoflow.core.gene_family import extract_plant_proteome_and_structures
from phytoflow.evolution.jobs import Task, calibrated_tree
from .bridge import unpack
from .family import TAXON, label, validate_taxa
from .pack import asset
from .sequences import NAME
from .tools import hash_file, need, save

FIXED = {"project.json", "family.hmm", "orthologs.tsv", "counts.tsv"}


def example_files(key):
    if key == "family":
        return {"project.json":"wrky.json", "family.hmm":"PF03106.hmm",
                "Ath.jsonl.gz":"Ath.jsonl.gz", "Bra.jsonl.gz":"Bra.jsonl.gz"}
    need(key == "species", "Unknown project example")
    return {"project.json":"five.json", "orthologs.tsv":"orthologs.tsv", "counts.tsv":"counts.tsv"}


def allowed(name):
    return name in FIXED or bool(re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_]{0,11}\.(?:jsonl|fna|gff|faa)\.gz", name))


def from_genome(folder, dest, code, taxon):
    genome, anno = folder / (code+".fna.gz"), folder / (code+".gff.gz")
    need(genome.is_file() and anno.is_file(), f"Supply {code}.jsonl.gz or paired .fna.gz and .gff.gz")
    for f in (genome, anno):
        total = 0
        with gzip.open(f, "rb") as stream:
            while block := stream.read(2**20):
                total += len(block)
                need(total <= 2*1024**3, "Genome or annotation exceeds 2 GiB decompressed")
    with TemporaryDirectory(dir=folder) as td:
        report = dest.parents[1] / "preprocessing"
        report.mkdir(exist_ok=True)
        messages = []
        try:
            result = extract_plant_proteome_and_structures(genome, anno, Path(td), promoter_bp=2000, messages=messages)
        finally:
            save(report / f"{code}.warnings.json", messages)
            audit = Path(td) / "transcript_audit.tsv"
            if audit.is_file():
                shutil.copyfile(audit, report / f"{code}.transcripts.tsv")
        taxon.update(preprocessing=dict(transcript_audit=f"preprocessing/{code}.transcripts.tsv",
                                        warnings=f"preprocessing/{code}.warnings.json",
                                        warning_count=len(messages),
                                        rule="Longest translated isoform of at least 20 residues. Ties by transcript ID."))
        need(result["genes"], "No coding genes in paired FASTA and GFF")
        mapping = {}
        with gzip.open(anno, "rt", encoding="utf-8") as stream:
            for line in stream:
                if "\tCDS\t" not in line:
                    continue
                attrs = dict(s.split("=", 1) for s in line.rstrip().split("\t")[-1].split(";") if "=" in s)
                for tid in attrs.get("Parent", "").split(","):
                    if tid and attrs.get("protein_id"):
                        mapping.setdefault(tid, set()).add(attrs["protein_id"])
        with gzip.GzipFile(filename=str(dest), mode="wb", mtime=0) as out:
            for gid, record in sorted(result["genes"].items()):
                options = mapping.get(record["tx_id"], set())
                row = dict(record, gene_id=gid, promoter=result["get_promoter"](gid),
                           protein_id=next(iter(options)) if len(options)==1 else None, reference_check="unverified")
                out.write((json.dumps(row, separators=(",", ":"))+"\n").encode())
    taxon.update(records=dest.name, records_sha256=hash_file(dest), promoter_bp=2000,
                 inputs={f.name:hash_file(f) for f in (genome, anno)})


def stage(work, task, upload=None, *, family_mode="cross_species", promoter_bp=1000):
    target = work / "inputs"
    target.mkdir()
    if task == "preflight":
        need(upload is None, "Preflight accepts no data")
        return
    family = task.startswith("family")
    if task in {"haplotype","sv"}:
        from .variant_project import stage as variant_stage
        return variant_stage(target,task,upload,promoter_bp)
    if task in {"absence", "micro"}:
        from .locus_project import stage_locus
        return stage_locus(target, task, upload)
    with TemporaryDirectory(dir=work.parent) as td:
        data = Path(td)
        if upload:
            unpack(upload, data, allowed)
        else:
            for name, item in example_files("family" if family else "species").items():
                shutil.copyfile(asset(item), data / name)
        need((data / "project.json").is_file() and (data / "project.json").stat().st_size < 2**20,
             "Supply project.json in the ZIP root")
        meta = json.loads((data / "project.json").read_bytes())
        need(isinstance(meta, dict), "Malformed project")
        if family:
            need(meta.get("format") == "phytoflow.family/1" and isinstance(meta.get("species"), list)
                 and 2 <= len(meta["species"]) <= 26, "Supply 2–26 family assemblies / 请提供 2–26 份组装")
            validate_taxa(meta["species"], family_mode)
            need(meta.get("family_mode", family_mode) == family_mode, "Project mode mismatch / 项目模式不符")
            meta["family_mode"] = family_mode
            hmm = data / "family.hmm"
            need(hmm.is_file() and hmm.stat().st_size < 16*1024**2, "Supply family.hmm")
            shutil.copyfile(hmm, target / "family.hmm")
            meta["profile"] = "family.hmm"
            seen = set()
            sources = {"project.json", "family.hmm"}
            for item in meta["species"]:
                need(isinstance(item,dict) and all(k in item for k in ("code", *TAXON)),
                     "Each species needs code, species, accession, assembly_version and annotation_version")
                code = label(item["code"])
                need(NAME.fullmatch(code) and code.casefold() not in seen, "Use unique ASCII taxon codes")
                seen.add(code.casefold())
                for k in TAXON:
                    label(item[k])
                name = f"{code}.jsonl.gz"
                if (data / name).is_file():
                    sources.add(name)
                    actual = hash_file(data / name)
                    need(not item.get("records_sha256") or item["records_sha256"] == actual, f"{code} SHA-256 mismatch")
                    item.update(records=name, records_sha256=actual)
                    shutil.copyfile(data / name, target / name)
                else:
                    sources.update({code+".fna.gz", code+".gff.gz"})
                    from_genome(data, target / name, code, item)
            need({f.name for f in data.iterdir()}==sources, "Unexpected or ambiguous family project inputs")
        else:
            need(meta.get("format") == "phytoflow.orthology/1" and isinstance(meta.get("taxa"), dict),
                 "Use an orthology project with declared taxa")
            taxa = meta["taxa"]
            need(3 <= len(taxa) <= 128 and all(NAME.fullmatch(code) for code in taxa)
                 and len({c.casefold() for c in taxa}) == len(taxa), "Use unique ASCII species codes")
            files = {f.name for f in data.glob("*.faa.gz")}
            use_proteomes = bool(files) and task in ("orthology", "species")
            if files:
                need(files == {f"{c}.faa.gz" for c in taxa},
                     "Supply one compressed protein FASTA for every species / 蛋白文件需与物种一一对应")
            if use_proteomes:
                for name in sorted(files):
                    shutil.copyfile(data / name, target / name)
            if task in ("orthology", "species"):
                meta["orthology_input"] = "proteomes" if use_proteomes else "marker_panel"
            for filename, tasks in (("orthologs.tsv", {"dating", "species"} if use_proteomes else {"dating", "species", "orthology"}),
                                    ("counts.tsv", {"expansion", "species"})):
                if task in tasks:
                    need((data / filename).is_file(), f"Supply {filename}")
                    shutil.copyfile(data / filename, target / filename)
            if task in ("dating", "species"):
                config = Task(engine="dates", scale=meta["time_unit_ma"], calibrations=meta["calibrations"])
                tree = calibrated_tree(meta["rooted_tree"].encode("utf-8"), config)
                (target / "calibrated.tre").write_bytes(tree)
        meta["origin"] = "user_supplied" if upload else "verified_example"
        save(target / "project.json", meta)
