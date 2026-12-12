"""Compare isolated v0.5.1 worker runs to the frozen archive. Prints a path-free receipt."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
from collections import Counter, defaultdict


def sha(p):
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def check(jobs, reruns):
    def old(key):
        job, = jobs.glob("pf_20261212_*_" + key)
        return job

    def new(key):
        job = reruns / ("worker_" + key)
        if json.loads((job / "remote_state.json").read_text())["status"] != "completed":
            raise ValueError(f"Incomplete worker {key}")
        return job / "results"

    def structure(p):
        return json.loads((p / "structure_metadata.json").read_text())["structures"]

    data = {}
    gf = new("4455d5")
    s, orig = structure(gf), structure(old("4455d5") / "results")
    exons = defaultdict(list)
    with (old("4cf09a") / "ref_clean/cleaned.gtf").open() as stream:
        for line in stream:
            c = line.split("\t")
            name = re.search(r'gene_id "([^"]+)"', c[8])[1]
            if name in s:
                exons[name].append([int(c[3]), int(c[4])])
    if set(s) != set(orig) or set(s) != set(exons):
        raise ValueError("Family and RNA identifiers do not match")
    data["4455d5"] = {
        "mode": "full genome/GFF/HMM run", "n": len(s),
        "members_sha256": sha(gf / "family_members.tsv"),
        "same_members": sha(gf / "family_members.tsv") == sha(old("4455d5") / "results/family_members.tsv"),
        "old_mismatch": sum(orig[k]["exon_intervals"] != exons[k] for k in s),
        "new_mismatch": sum(s[k]["exon_intervals"] != exons[k] for k in s),
        "sources": dict(Counter(v["exon_source"] for v in s.values())),
        "conflicts": dict(Counter(v["metadata_conflicts"] for v in s.values())),
        "structure_sha256": sha(gf / "structure_metadata.json"),
    }
    for k in ("c7b73b", "7c7a66"):
        r = new(k)
        cfg = json.loads((r / "reproducibility_bundle.json").read_text())["parameters"]
        with (r / "deg_results.tsv").open() as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            n = sum(row["de_status"] == "ok" and float(row["padj"]) < .05 and abs(float(row["log2FoldChange"])) >= 1 for row in rows)
        data[k] = dict(mode="cached BAM, new featureCounts" if k=="c7b73b" else "cold FASTQ to DE",
                       threads=cfg["threads"], de=n, counts_sha256=sha(r / "counts_matrix.tsv"),
                       de_sha256=sha(r / "deg_results.tsv"))
    return data


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("jobs", type=Path)
    ap.add_argument("reruns", type=Path)
    args = ap.parse_args()
    print(json.dumps(check(args.jobs, args.reruns), indent=2))
