"""Input-only project ZIP validation. No executables, commands or paths from metadata."""
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

from phytoflow.core.archive_data import json_object
from .bridge import unpack
from .family import TAXON, label
from .pan_inputs import parse
from .sequences import NAME, table
from .tools import need, save, hash_file

SPEC = {
    "micro": ("phytoflow.micro/1", {"targets.tsv":"micro_targets", "homology.tsv":"micro_homology"}),
    "absence": ("phytoflow.absence/1", {"targets.tsv":"absence_targets"}),
}


def stage_locus(target, task, upload):
    need(upload, "Upload a locus ZIP / 需要上传位点项目")
    fmt, tables = SPEC[task]
    fixed = {"project.json", *tables}
    if task == "absence":
        fixed.add("queries.faa")
    def allowed(name):
        return name in fixed or bool(re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_]{0,11}\.(?:fna|gff)\.gz", name))
    with TemporaryDirectory(dir=target.parent.parent) as td:
        data=Path(td)
        unpack(upload,data,allowed)
        files={f.name for f in data.iterdir()}
        need(fixed <= files and (data/"project.json").stat().st_size < 2**20,
             "Check ZIP root / 检查 ZIP 根目录 " + ", ".join(sorted(fixed-files)))
        meta=json_object((data/"project.json").read_bytes())
        taxa=meta.get("species")
        need(meta.get("format")==fmt and isinstance(taxa,list) and
             (2 if task=="micro" else 1)<=len(taxa)<=26, f"Use {fmt} with assembly identities / 请核对项目格式与组装")
        codes=set()
        accessions=set()
        species=[]
        for t in taxa:
            need(isinstance(t,dict) and all(k in t for k in ("code",*TAXON)), "Incomplete taxon / 材料信息不完整")
            row={k:label(t[k]) for k in ("code",*TAXON)}
            need(all(s.casefold() not in {"na","unknown",".","n/a","nan","null"} and not s.startswith(("=","+","-","@")) for s in row.values()),
                 "Empty or unsafe identity / 材料标识不合法")
            code=row["code"]
            need(NAME.fullmatch(code) and code.casefold() not in {c.casefold() for c in codes}
                 and row["accession"].casefold() not in accessions, "Duplicate code or accession / 材料代码或名称重复")
            codes.add(code)
            accessions.add(row["accession"].casefold())
            species.append(row)
            fixed.add(code+".gff.gz")
            if task=="absence":
                fixed.add(code+".fna.gz")
        need(files==fixed,"Missing or unexpected files / 缺失或多余文件 " + ", ".join(sorted(files^fixed)[:6]))
        for name, kind in tables.items():
            f=data/name
            need(0<f.stat().st_size<=48*1024**2,"Empty or oversized TSV / 表格为空或超限")
            _,rows=parse(kind,f.read_text(encoding="utf-8-sig"))
            need({r["code"] for r in rows}==codes,f"{name} must cover all and only project materials / 材料代码不一致")
            table(target/name, rows)
            del rows
        if task=="absence":
            need(0<(data/"queries.faa").stat().st_size<=8*1024**2,"Check query FASTA size / 核对蛋白文件大小")
        for name in sorted(files-{"project.json"}-tables.keys()):
            shutil.copyfile(data/name,target/name)
        save(target/"project.json",dict(format=fmt,species=species,origin="user_supplied",
             original_tables_sha256={name:hash_file(data/name) for name in tables},
             original_project_sha256=hash_file(data/"project.json")))
