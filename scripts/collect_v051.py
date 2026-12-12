"""Collect the v0.5.1 refits and archived family runs. No SSH or access to raw reads."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "docs/review_v0.5.0"
OUTPUT = ROOT / "docs/review_v0.5.1/validation.json"
MARKERS = dict(zip("AT5G45890 AT5G13080 AT5G39610 AT1G69490 AT4G23810 AT1G62300 AT1G67090 AT1G29930".split(),
                   "SAG12 WRKY75 ORE1 NAP WRKY53 WRKY6 RBCS1A CAB1".split()))
PAIRS = [
    ("B. napus", "S/H", "4cf09a", "4bd7d6"), ("B. napus", "D/E", "4cf09a", "0ab05e"),
    ("B. rapa", "S/H", "7c7a66", "c7b73b"), ("B. rapa", "D/E", "7c7a66", "ed41a2"),
    ("A. thaliana", "D/E", "e75a3e", "3441a0"),
]
LINKS = {"4455d5": "4cf09a", "c8ff61": "7c7a66", "406d47": "e75a3e", "a3e152": "e75a3e"}


def sha(p):
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def read(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def collect(refit, archive):
    stats = read(AUDIT / "audit_metrics.json")
    receipt = read(refit / "refit.json")
    engine = ROOT / "plugins/plant-rnaseq/scripts/run_deseq2_enrich.R"
    if sha(engine) != receipt["engine_sha256"]:
        raise ValueError("R engine differs from the recorded refit")
    jobs = {p.parent.name[-6:]: p for p in archive.glob("jobs_store*/jobs/*/results")}
    raw = dict(re.findall(r"^(\w+) raw (\d+) reported", (AUDIT / "full_precision.txt").read_text(), re.M))
    tables, summaries, concordance, family = {}, {}, [], []
    for k, meta in receipt["jobs"].items():
        p = refit / k / "deg_results.tsv"
        if sha(p) != meta["de_sha256"]:
            raise ValueError(f"{k} DEG checksum mismatch")
        df = pd.read_csv(p, sep="\t", index_col="gene_id")
        if not df.index.is_unique:
            raise ValueError("Duplicate gene IDs")
        df["valid"] = (df.de_status == "ok") & np.isfinite(df.padj) & np.isfinite(df.log2FoldChange)
        df["sig"] = df.valid & (df.padj < .05) & (df.log2FoldChange.abs() >= 1)
        df["up"] = df.sig & (df.log2FoldChange > 0)
        df["down"] = df.sig & ~df.up
        tables[k] = df
        summaries[k] = {"rows": len(df), "raw": int(raw[k]), **{c: int(df[c].sum()) for c in ("valid", "sig", "up", "down")}}
    for species, route, left, right in PAIRS:
        a, b = tables[left], tables[right]
        shared = a.index[a.sig].intersection(b.index[b.sig])
        union = a.index[a.sig].union(b.index[b.sig])
        both = a.index[a.valid].intersection(b.index[b.valid])
        x, y = a.loc[both, "log2FoldChange"], b.loc[both, "log2FoldChange"]
        concordance.append(dict(species=species, route=route, a=left, b=right, shared=len(shared),
                                union=len(union), j=len(shared)/len(union), n=len(both), r=x.corr(y),
                                rho=x.corr(y, method="spearman"), opposite=int((x[shared]*y[shared] < 0).sum())))
    for key, k in LINKS.items():
        file = jobs[key] / "family_members.tsv"
        ids = pd.read_csv(file, sep="\t").gene_id
        x = tables[k].loc[tables[k].index.intersection(ids)]
        if len(ids.unique()) != len(ids) or len(ids) != stats["M2"][key]["n"]:
            raise ValueError(key)
        family.append(dict(id=key, name=stats["sprint_runs"][key]["config"]["family_prefix"],
                           sha256=sha(file), members=len(ids), matched=len(x), zero=int((x.de_status=="all_zero").sum()),
                           untested=int((~x.valid).sum()), up=int(x.up.sum()), down=int(x.down.sum())))
    go_path = refit / "e75a3e/enrichment_results.tsv.all.tsv"
    go = pd.read_csv(go_path, sep="\t")
    sig_go = go[go.padj < .05].sort_values("padj")
    ora = stats["GO"]["ok"]
    if (len(go), len(sig_go), int((go["count"]==0).sum()), set(go.M), set(go.N)) != (
            ora["eligible"], ora["sig"], ora["zero"], {summaries["e75a3e"]["valid"]}, {summaries["e75a3e"]["sig"]}):
        raise ValueError("GO totals changed")
    ng = pd.read_csv(AUDIT / "ng86_pairs.tsv", sep="\t")
    err = ng[["abs_delta_Sd", "abs_delta_Nd"]].max(axis=1, skipna=False)
    if err.isna().any():
        raise ValueError("Incomplete NG86 pairs")
    with (AUDIT / "archive_checks.tsv").open() as stream:
        samples = list(csv.DictReader(stream, delimiter="\t"))
    for part, info in stats["PE"].items():
        for metric in ("pairs", "bytes"):
            if sum(int(v[metric]) for v in samples if v["part"] == part) != info[metric]:
                raise ValueError(f"Sample total mismatch for {part} {metric}")
    return dict(version="0.5.1", refit=receipt, de=summaries, compare=concordance, family=family, samples=samples,
                wt=stats["WT"], inputs=stats["PE"], ora=stats["GO"], go_sha256=sha(go_path),
                top_go=sig_go[["term_id", "term_name", "count", "bg_count", "padj"]].head(8).to_dict("records"),
                markers=[dict(gene=g, name=name, **{k: tables[k].loc[g, ["log2FoldChange", "padj"]].to_list()
                           for k in ("e75a3e","3441a0")}) for g,name in MARKERS.items()],
                ng86=dict(n=len(ng), joint_1e3=int((err < .001).sum()), joint_1e4=int((err < .0001).sum()),
                          maximum=err.max(), valid=stats["ng86"]["n"], r=stats["ng86"]["rRatio"]),
                history={k: dict(threads=v["config"]["threads"], seconds=v["elapsed_s_reported"],
                                 method=v["config"].get("family_prefix") or v["config"]["aligner"]+"/"+v["config"]["de_method"])
                         for k,v in stats["sprint_runs"].items()},
                family_history={k: {f:v[f] for f in ["n","ok","pairs","median","cis"]} for k,v in stats["M2"].items()},
                gmove={k:stats["Gmove"][k] for k in ("models","mismatch","M2_exons_ne_union")})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("refit", type=Path)
    ap.add_argument("archive", type=Path)
    args = ap.parse_args()
    data = collect(args.refit, args.archive)
    OUTPUT.parent.mkdir(exist_ok=True)
    OUTPUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
