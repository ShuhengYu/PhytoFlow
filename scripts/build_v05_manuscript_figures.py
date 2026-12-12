"""Rebuild v0.5.1 figures and generated Markdown blocks from the committed receipts.

Human text lives in the Markdown files. Only the contents of explicitly marked
blocks are generated. No server, laboratory paths or case_studies required.
"""
from pathlib import Path
import json
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from phytoflow.core.gene_family import PLANT_CIS_LIBRARY, CIS_CANONICAL_MAP

M = ROOT / "manuscript"
F = M / "figures"
D = ROOT / "docs/review_v0.5.1"
V = json.loads((D / "validation.json").read_text(encoding="utf-8"))
DE, COMP, FAMILY, HIST = (V[k] for k in ("de", "compare", "family", "history"))
NAVY, TEAL, RED = "#193552", "#087E79", "#B04739"
plt.rcParams.update({"font.size": 10, "text.color": NAVY, "axes.labelcolor": NAVY,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "axes.edgecolor": "#B2C6CD", "axes.titleweight": "bold", "svg.fonttype": "none",
                     "svg.hashsalt": "phytoflow-051", "ytick.major.size": 0, "axes.axisbelow": True})


def save(fig, name):
    for ext in ["png", "svg"]:
        fig.savefig(F / f"{name}.{ext}", dpi=310, bbox_inches="tight", pad_inches=.16,
                    metadata={"Date": None} if ext == "svg" else {})
    # Matplotlib inserts spaces before line breaks in SVG path data.
    svg = F / f"{name}.svg"
    lines = svg.read_text(encoding="utf-8").splitlines()
    svg.write_text("".join(s.rstrip() + "\n" for s in lines), encoding="utf-8", newline="\n")
    plt.close(fig)


def plot():
    F.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(8.3, 3.4))
    for i,c in enumerate(COMP):
        ax.plot([c["j"],c["r"]], [i,i], color="#ABBDC4", lw=2)
        for metric, clr, shift, marker in (("j", TEAL, .21, "o"), ("r", RED, -.2, "D")):
            ax.scatter(c[metric], i, s=62, marker=marker, color=clr, zorder=3)
            ax.text(c[metric], i+shift, f"{c[metric]:.3f}", color=clr, ha="center", va="center", fontsize=9)
    ax.set_yticks(range(len(COMP)), [c["species"]+"   "+c["route"] for c in COMP])
    ax.set(xlim=(.30,1.04), ylim=(len(COMP)-.52, -.55))
    ax.grid(axis="x", color="#E5EDEF")
    ax.text(0, 1.06, "DEG overlap  /  Jaccard", transform=ax.transAxes, color=TEAL, weight="bold")
    ax.text(1, 1.06, "Effect correlation  /  Pearson r", transform=ax.transAxes, ha="right", color=RED, weight="bold")
    save(fig, "Fig1_concordance")

    fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.1), layout="constrained")
    for ax, title, keys in zip(axes, ["B. napus", "B. rapa"], [["4cf09a","0ab05e"], ["7c7a66","ed41a2"]]):
        for y,k in enumerate(keys):
            for offset, label, c in [(.17, "raw", NAVY),(-.17,"sig",TEAL)]:
                value = DE[k][label]
                ax.barh(y+offset,value,.27,color=c)
                ax.text(value*1.02,y+offset,f"{value:,}", va="center",fontsize=9)
        ax.set_yticks([0,1], ["DESeq2", "edgeR"])
        ax.set_xlim(0, max(DE[k]["raw"] for k in keys)*1.34)
        ax.set_title(title, loc="left")
        ax.invert_yaxis()
        ax.set_xlabel("Differentially expressed genes")
    fig.legend(handles=[plt.Rectangle((0,0),1,1,color=c) for c in (TEAL,NAVY)],
               labels=["Scaled TPM", "Summed estimated counts"], loc="outside lower center", ncol=2, frameon=False)
    save(fig,"Fig2_count_sensitivity")

    fig, ax = plt.subplots(figsize=(7.9,3.0))
    left = np.zeros(len(FAMILY))
    for label, color, vals in [
        ("Higher", RED, [r["up"] for r in FAMILY]), ("Lower", NAVY, [r["down"] for r in FAMILY]),
        ("Other tested", TEAL, [r["matched"]-r["untested"]-r["up"]-r["down"] for r in FAMILY]),
        ("No valid test", "#CEDBE1", [r["untested"] for r in FAMILY])]:
        ax.barh(range(len(FAMILY)),vals,left=left,color=color,label=label,height=.58)
        left += vals
    for i,total in enumerate(left):
        ax.text(total+4,i,str(int(total)),va="center",weight="bold")
    ax.set_yticks(range(len(FAMILY)), [r["name"] for r in FAMILY])
    ax.set(xlim=(0,max(left)*1.13), xlabel="Family members matched by locus identifier")
    ax.invert_yaxis()
    ax.legend(loc="lower left",bbox_to_anchor=(0,1),ncol=4,frameon=False)
    save(fig,"Fig3_family")

    fig, ax = plt.subplots(figsize=(6,3.1))
    rows = V["top_go"][::-1]
    ax.set_yticks(range(len(rows)), [r["term_name"] for r in rows])
    ax.barh(range(len(rows)), [-np.log10(r["padj"]) for r in rows], height=.62, color=TEAL)
    ax.set_xlabel("−log₁₀(BH-adjusted P)")
    ax.grid(axis="x",color="#E5EDEF")
    save(fig,"Fig4_GO")

    fig, ax = plt.subplots(figsize=(7.3,3.0))
    vals = V["markers"][::-1]
    for k, name, offset, c in [("e75a3e","DESeq2",.11, TEAL),("3441a0","edgeR",-.11, RED)]:
        ax.scatter([r[k][0] for r in vals],np.arange(len(vals))+offset, color=c,s=30,label=name)
    ax.axvline(0, color="#A0B0BA", lw=1)
    ax.set_yticks(range(len(vals)),[r["name"] for r in vals])
    ax.legend(frameon=False,loc="lower right")
    ax.set_xlabel("WT 45 d relative to 25 d, log₂ fold change")
    save(fig, "FigS1_markers")


def table(headers, rows):
    def row(x):
        return "| " + " | ".join(str(v).replace("|", r"\|") for v in x) + " |"
    headers = headers.split("/")
    return "\n".join([row(headers),row(["---"]*len(headers)),*map(row,rows)])


def blocks():
    data = {}
    data["compare"] = table("Species/Pair/Shared/Union/J/n/r/rho", [
        [c["species"], c["route"], f"{c['shared']:,}", f"{c['union']:,}", f"{c['j']:.4f}", f"{c['n']:,}",
         f"{c['r']:.4f}", f"{c['rho']:.4f}"] for c in COMP])
    data["families"] = table("Set/Matched/Zero/Untested/Higher/Lower", [
        [r[k] for k in ("name","matched","zero","untested","up","down")] for r in FAMILY])
    for k, label in (("part3","oil"),("part4","rapa")):
        data[label] = table("Sample/Run/BioSample/Read pairs/Bytes",[
            [v["sample"], v["run"], v["biosample"], f"{int(v['pairs']):,}", f"{int(v['bytes']):,}"]
            for v in V["samples"] if v["part"] == k])
    data["wt"] = table("Sample/GEO/Run/Column sum",[
        [s,v[0],v[4][0],f"{v[1]:,}"] for s,v in V["wt"].items()])
    data["markers"] = table("Locus/Marker/D effect/D adj. P/E effect/E adj. P",[
        [r["gene"], r["name"], *[f"{r[k][a]:+.3f}" if a==0 else f"{r[k][a]:.3g}"
                                  for k in ("e75a3e","3441a0") for a in (0,1)]] for r in V["markers"]])
    data["motifs"] = table("Element/Category/Pattern/Site key",[
        [name,cat,regex,CIS_CANONICAL_MAP.get(name,name)] for name,cat,role,regex in PLANT_CIS_LIBRARY])
    routes = dict(zip("4cf09a 4bd7d6 0ab05e 7c7a66 c7b73b ed41a2 e75a3e 3441a0 4299cd".split(),
                      ["Bna S+D","Bna H+D","Bna S+E","Bra S+D","Bra H+D","Bra S+E","WT D","WT E","WT6 D"]))
    data["runs"] = table("Route/Valid/Higher/Lower/DEGs/Raw/Threads/Time (s)",[
        [label,*[f"{DE[k][v]:,}" for v in ["valid","up","down","sig","raw"]],HIST[k]["threads"],f"{HIST[k]['seconds']:.1f}"]
        for k,label in routes.items()])
    data["history"] = table("Set/Run/Threads/Time (s)/Genes/Valid of all/Median",[
        [HIST[k]["method"],k,HIST[k]["threads"],f"{HIST[k]['seconds']:.1f}",v["n"],f"{v['ok']} of {v['pairs']}", f"{v['median']:.4f}"]
        for k,v in V["family_history"].items()])
    data["go"] = table("Background/Genes/DEGs/Terms/Zero hits/FDR < 0.05",[
        [label,*[f"{V['ora'][k][v]:,}" for v in ["M","N","eligible","zero","sig"]]]
        for k,label in (("ok","Tested"),("ok_annotated","Annotated"),("all","All rows"))])
    return data


def update():
    data = blocks()
    pattern = r"<!-- auto (\w+) -->.*?<!-- end -->"
    seen = []
    def fill(match):
        k = match[1]
        seen.append(k)
        return f"<!-- auto {k} -->\n\n{data[k]}\n\n<!-- end -->"
    for p in (M/"PhytoFlow_Manuscript_Draft.md",M/"Supplementary_Information.md"):
        result = re.sub(pattern,fill,p.read_text(encoding="utf-8"),flags=re.S)
        p.write_text(result,encoding="utf-8",newline="\n")
    if sorted(seen) != sorted(data):
        raise ValueError("Missing or duplicated Markdown blocks")


if __name__ == "__main__":
    update()
    plot()
