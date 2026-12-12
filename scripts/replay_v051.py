"""Create or replay a portable review package from the archived and scaled count tables.

Creation needs the original local archive. Replay needs Python 3.10+, Rscript,
DESeq2 and edgeR. It never modifies the input data or invokes SSH.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile
import csv

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "docs/review_v0.5.1"


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def pack(archive, refits, annot, target):
    frozen = read(D / "validation.json")
    engine = ROOT / "plugins/plant-rnaseq/scripts/run_deseq2_enrich.R"
    if digest(engine) != frozen["refit"]["engine_sha256"]:
        raise ValueError("Engine does not match the refit")
    target.parent.mkdir(parents=True, exist_ok=True)
    seen, runs = set(), {}
    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for p in (engine, Path(__file__), D/"validation.json", D/"worker_checks.json", D/"reference_files.json"):
            z.write(p, p.name)
        z.writestr("README.txt", "PhytoFlow v0.5.1 | Internal review copy\n"
                   "Unzip, then run python replay_v051.py replay --out new-results\n"
                   "Requires Python 3.10+, R 4.5.3, DESeq2 1.50.2, edgeR 4.10.7.\n"
                   "Uses gene-level counts from archived runs. Excludes FASTQ, alignments and genomes.\n"
                   "Confirm redistribution terms for all third-party inputs before sharing.\n")
        for key, meta in frozen["refit"]["jobs"].items():
            results, = archive.glob(f"jobs_store*/jobs/*_{key}/results")
            p = refits/key/"counts_matrix.tsv" if meta["input"]=="scaledTPM" else results/"counts_matrix.tsv"
            if digest(p) != meta["counts_sha256"]:
                raise ValueError(key)
            group = read(results/"sample_groups.json")
            config = read(results/"reproducibility_bundle.json")["parameters"]
            sample_text = "sample,condition\n" + "".join(f"{k},{v}\n" for k,v in group.items())
            runs[key] = {k:config[k] for k in ("control_group", "treatment_group", "de_method")}
            runs[key]["samples"] = sample_text
            inputs = [(p,digest(p))]
            if meta["annotation_sha256"]:
                inputs.append((annot,meta["annotation_sha256"]))
            if meta["input"]=="scaledTPM":
                inputs.append((results/"counts_matrix.tsv",meta["archived_counts_sha256"]))
            for file, sha in inputs:
                if sha != digest(file):
                    raise ValueError(f"Input mismatch {file}")
                if sha not in seen:
                    z.write(file, f"tables/{sha}.tsv")
                    seen.add(sha)
        z.writestr("runs.json", json.dumps(runs, indent=2) + "\n")
    print(target, target.stat().st_size)


def replay(out, rscript, sensitivity):
    here = Path(__file__).resolve().parent
    frozen = read(here/"validation.json")
    engine = here/"run_deseq2_enrich.R"
    if digest(engine) != frozen["refit"]["engine_sha256"]:
        raise ValueError("R engine changed")
    out.mkdir(parents=True, exist_ok=False)

    def table(sha):
        if not sha:
            return "NONE"
        file = here/"tables"/(sha+".tsv")
        if digest(file) != sha:
            raise ValueError("Input checksum mismatch")
        return str(file)

    receipt = {}
    for k,spec in read(here/"runs.json").items():
        m = frozen["refit"]["jobs"][k]
        modes = ["counts"] + (["archived_counts"] if sensitivity and m["input"]=="scaledTPM" else [])
        for mode in modes:
            name = k if mode=="counts" else k+"-raw"
            folder = out/name
            folder.mkdir()
            sheet = folder/"samples.csv"
            sheet.write_text(spec["samples"],encoding="utf-8",newline="\n")
            d, g = folder/"deg_results.tsv", folder/"enrichment_results.tsv"
            subprocess.run([rscript, "--vanilla", str(engine), table(m[mode+"_sha256"]), str(sheet),
                            spec["control_group"], spec["treatment_group"], spec["de_method"], "1", "0.05",
                            table(m["annotation_sha256"]), str(d),str(g)],check=True)
            with d.open(encoding="utf-8") as file:
                n = sum(r["de_status"]=="ok" and float(r["padj"])<.05 and abs(float(r["log2FoldChange"]))>=1
                        for r in csv.DictReader(file,delimiter="\t"))
            expected = frozen["de"][k]["sig" if mode=="counts" else "raw"]
            receipt[name] = {"DEGs": n, "expected": expected, "de_sha256": digest(d)}
            if mode=="counts":
                receipt[name]["same_de_bytes"] = digest(d) == m["de_sha256"]
            if k=="e75a3e":
                with Path(str(g)+".all.tsv").open(encoding="utf-8") as file:
                    terms = list(csv.DictReader(file, delimiter="\t"))
                receipt[name]["eligible"] = len(terms)
                receipt[name]["significant"] = sum(float(r["padj"])<.05 for r in terms)
                receipt[name]["same_go_bytes"] = digest(Path(str(g)+".all.tsv")) == frozen["go_sha256"]
            print(name,receipt[name],flush=True)
    (out/"replay.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    if (any(v["DEGs"]!=v["expected"] for v in receipt.values()) or
        any(receipt["e75a3e"][k]!=frozen["ora"]["ok"][v] for k,v in (("eligible","eligible"),("significant","sig")))):
        raise SystemExit("Summary mismatch")
    if any(not r.get("same_de_bytes",True) or not r.get("same_go_bytes",True) for r in receipt.values()):
        raise SystemExit("Printed tables differ. Compare numerical precision and platform versions.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(required=True, dest="cmd")
    build = sub.add_parser("pack")
    build.add_argument("archive",type=Path)
    build.add_argument("refits",type=Path)
    build.add_argument("annot",type=Path)
    build.add_argument("zip",type=Path)
    run = sub.add_parser("replay")
    run.add_argument("--out", required=True, type=Path)
    run.add_argument("--rscript",default="Rscript")
    run.add_argument("--sensitivity",action="store_true")
    a = ap.parse_args()
    if a.cmd=="pack":
        pack(a.archive,a.refits,a.annot,a.zip)
    else:
        replay(a.out,a.rscript,a.sensitivity)
