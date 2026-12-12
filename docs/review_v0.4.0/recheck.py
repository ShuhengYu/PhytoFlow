"""Read-only checks for the local PhytoFlow c26eb92 case study. No SSH, no pipeline runs.
Use --geo for the six authors' supplementary tables and --md5 for local file hashes.
Reports evidence, not corrected differential expression or publication benchmarks.
"""
from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import io
import json
import runpy
import sys
import tempfile
import urllib.request
import zipfile
from collections import Counter
from datetime import datetime
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.stats import false_discovery_control

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CASE = ROOT / "case_studies" / "PRJNA1222333"
sys.path.insert(0, str(ROOT))
RNA = CASE / "phytoflow_runs" / "jobs"
GF = CASE / "gene_family_runs" / "jobs"
JOBS = {"Salmon": "pf_20261211_101224_f81f9a", "HISAT2_fc": "pf_20261211_103314_201a91"}
FAMS = {"WRKY": "pf_20261211_113550_ac675c", "NAC": "pf_20261211_113111_91806b"}


def read_json(p):
    return json.loads(p.read_text(encoding="utf-8"))


def tab(p):
    return pd.read_csv(p, sep="\t", index_col=0)


def get_bytes(url):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=22) as r:
                return r.read()
        except OSError:
            if attempt == 2:
                raise


def input_check(rows, args):
    metrics, author = {}, {}
    for r in rows:
        sample, run, gsm = r["sample_title"], r["run_accession"], r["sample_alias"]
        m = metrics[sample] = {"run": run, "archive_pairs": int(r["read_count"])}
        for i in (1, 2):
            path = CASE / "fastq" / f"{sample}_{run}_{i}.fastq.gz"
            if args.md5:
                hasher = hashlib.md5()
                with path.open("rb") as f:
                    for chunk in iter(lambda: f.read(1048576), b""):
                        hasher.update(chunk)
                m[f"R{i}_md5_matches_ena"] = hasher.hexdigest() == r["fastq_md5"].split(";")[i-1]
            with gzip.open(path, "rt", encoding="ascii") as f:
                seqs = [line.rstrip() for n, line in zip(range(40000), f) if n % 4 == 1]
            assert len(seqs) == 10000
            m[f"R{i}_polyT10_among_first_10000"] = sum("T"*10 in s for s in seqs)
        if args.geo:
            geo = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}"
            info = get_bytes(geo + "&targ=self&form=text&view=full").decode()
            m["geo"] = geo
            m["geo_3prime_R1_barcode_UMI"] = ("3'RNA-seq" in info and
                                              "R1 (containing barcode and UMI)" in info)
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8788nnn/{gsm}/suppl/{gsm}_{sample}.txt.gz"
            assert url.replace("https:", "ftp:") in info
            data = get_bytes(url)
            m["counts_url"] = url
            m["counts_gz_sha256"] = hashlib.sha256(data).hexdigest()
            col = pd.read_csv(io.BytesIO(gzip.decompress(data)), header=None, sep="\t", index_col=0)
            assert col.index.is_unique and col.shape[1] == 1
            author[sample] = col.iloc[:, 0]
    return metrics, pd.DataFrame(author)


def rna_check(author):
    out = {}
    sets, lfcs, tpms = [], [], []
    a = pd.read_csv(CASE / "ref" / "arabidopsis_tair10_go.tsv", sep="\t")
    a = a[~a.term_id.isin(["GO:0008150", "GO:0003674", "GO:0005575"])]
    for key, jid in JOBS.items():
        path = RNA / jid / "results"
        d, counts = tab(path / "deg_results.tsv"), tab(path / "counts_matrix.tsv")
        tpm = tab(path / "tpm_matrix.tsv")
        stat = read_json(path.parent / "job_state.json")
        b = read_json(path / "reproducibility_bundle.json")
        log = (path.parent / "job.log").read_text(encoding="utf-8").splitlines()
        t = [datetime.fromisoformat(line[1:line.index("]")]) for line in log if line.startswith("[20")]
        sig = set(d[(d.padj < .05) & (d.log2FoldChange.abs() >= 1)].index)
        sets.append(sig)
        lfcs.append(d.log2FoldChange)
        tpms.append(np.log2(tpm+1))
        e = tab(path / "enrichment_results.tsv")
        bg = a[a.gene_id.isin(d.index)].groupby("term_id").gene_id.nunique()
        all_terms = set(bg[bg.between(5, 1500)].index)
        positive = set(a[a.gene_id.isin(sig)].term_id) & all_terms
        assert positive == set(e.term_id) and len(positive) == len(e)
        # Holding the original gene universe fixed, the missing zero-hit terms all have P=1.
        re_bh = false_discovery_control(e.pvalue.tolist() + [1.0] * (len(all_terms)-len(e)))
        m = out[key] = dict(job=jid, app_version=b["app_version"], threads=b["parameters"]["threads"],
            log_span_sec=(t[-1]-t[0]).total_seconds(),
            log_reattach_lines=[i+1 for i,l in enumerate(log) if "Re-attaching" in l],
            log_guardrail_lines=[i+1 for i,l in enumerate(log) if "guardrail set" in l],
            submitted=stat["created_at"], n_genes=len(d), n_allzero=int((counts.sum(axis=1)==0).sum()),
            n_deg=len(sig), go_eligible=len(all_terms), go_nonzero=len(e),
            go_stored_BH_lt_05=int((e.padj < .05).sum()), go_all_eligible_BH_lt_05=int((re_bh < .05).sum()),
            genes_with_annotation_after_root_removal=int(a[a.gene_id.isin(d.index)].gene_id.nunique()))
        if not author.empty:
            ids = author.index.intersection(counts.index)
            assert set(author.columns) == set(counts.columns)
            m["author_rows"] = len(author)
            m["common_exact_gene_ids"] = len(ids)
            m["author_umi_total_all_rows"] = author.sum().to_dict()
            m["job_count_total_all_rows"] = counts.sum().to_dict()
            m["raw_count_spearman_vs_author_on_common_ids"] = {
                s:round(float(spearmanr(author.loc[ids,s], counts.loc[ids,s])[0]),5) for s in author}
    both = sorted(sets[0] & sets[1])
    flips = {k:[float(v.loc[k]) for v in lfcs] for k in both if lfcs[0].loc[k] * lfcs[1].loc[k] < 0}
    out["intersection"] = dict(n=len(both), jaccard=len(both)/len(sets[0]|sets[1]),
        opposite_lfc_salmon_hisat=flips,
        opposite_sign=int((lfcs[0].loc[both]*lfcs[1].loc[both]<0).sum()),
        lfc_r=float(lfcs[0].corr(lfcs[1])),mean_log2tpmp1_r=float(tpms[0].corrwith(tpms[1]).mean()))
    return out


def family_check():
    from phytoflow.charts.engine import auto_map_columns, CHART_SPEC_MAP
    from phytoflow.charts.io_parser import parse_local_file
    out = {}
    # Locus-level counts derived from the two PlantTFDB family pages, frozen for this review.
    external = pd.read_csv(HERE/"family_locus_check.tsv", sep="\t")
    for fam,jid in FAMS.items():
        path = GF / jid / "results"
        st = read_json(path / "structure_metadata.json")
        fm = tab(path/"family_members.tsv")
        rows = external.loc[external.family == fam]
        assert rows.locus_id.is_unique and fm.gene_id.is_unique
        db = set(rows.loc[rows.in_planttfdb == 1, "locus_id"])
        pf = set(fm.gene_id)
        digest = hashlib.sha256(("\n".join(sorted(db))+"\n").encode()).hexdigest()
        comparison = dict(tf_ids=int(rows.planttfdb_tf_ids_at_locus.sum()), db_loci=len(db),
                          db_locus_sha256=digest, source=rows.planttfdb_family_page.iloc[0],
                          overlap=len(pf & db), job_only=sorted(pf-db), db_only=sorted(db-pf),
                          jaccard=len(pf & db)/len(pf | db))
        chrom_map = auto_map_columns(CHART_SPEC_MAP["chrom_map"], parse_local_file(path/"family_members.tsv"))
        cis = pd.read_csv(path/"cis_elements_hits.tsv", sep="\t")
        pair = cis[cis.element.isin(["CGTCA-motif", "TGACG-motif"])]
        motifs = st["motifs"]
        orders = Counter(tuple(h["motif_id"] for h in sorted(motifs.get(g,[]), key=lambda h:h["start"]))
                         for g in st["domains"])
        total = [h for g in motifs for h in motifs[g]]
        covered, complete = {}, 0
        for padding in (0,5):
            hit_genes, n = set(), 0
            for g, ds in st["domains"].items():
                for h in motifs.get(g, []):
                    if any(h["end"] >= d["start"]-padding and h["start"] <= d["end"]+padding for d in ds):
                        n += 1
                        hit_genes.add(g)
                    if padding == 0 and any(h["start"] >= d["start"] and h["end"] <= d["end"] for d in ds):
                        complete += 1
            covered[f"padding_{padding}"] = {"overlaps":n,"members":len(hit_genes)}
        out[fam] = dict(job=jid, members=len(fm), planttfdb_snapshot=comparison,
            motif_hits=len(total), full_inside_domain=complete,
            chromosome_mapping=chrom_map, max_length_aa=int(fm.length_aa.max()), max_start_bp=int(fm.start.max()),
            **covered, all_five_hits=sum(v for k,v in orders.items() if len(set(k))==5),
            all_five_orders={str(k):v for k,v in orders.items() if len(set(k))==5},
            zero_hits=orders[()], cis_rows=len(cis), meJA_label_rows=len(pair),
            meJA_unique_starts=len(pair.drop_duplicates(["gene_id","position_bp"])),
            display_labels=fm[fm.gene_id.isin(["AT5G13080","AT5G39610","AT1G69490"])].gene_id.to_dict())
    b = read_json(ROOT / "manuscript/figures/external_accuracy_benchmark.json")
    points = b["benchmark_2_kaks_vs_kaks_calculator"]["vs_kc_ng"]["points"]
    delta = np.array([p["pf_ratio"] - p["kc_ratio"] for p in points])
    out["kept_pairs"] = dict(n=len(points), kc_ng_ks_gt2=sum(p["kc_ks"] > 2 for p in points),
                             pf_ks_gt2=sum(p["pf_ks"] > 2 for p in points),
                             pf_ratio_lower=int(np.sum(delta < 0)),
                             mean_pf_minus_ng=round(float(delta.mean()),8),
                             median_pf_minus_ng=round(float(np.median(delta)),8),
                             range_pf_minus_ng=[round(float(v),8) for v in (delta.min(),delta.max())],
                             largest_abs_diff=points[int(np.argmax(np.abs(delta)))])
    return out


def checks_in_temp():
    """Small synthetic tables and mocked identifiers, no real local or remote analysis."""
    from phytoflow.charts.engine import BioChartManager, auto_map_columns, CHART_SPEC_MAP
    from phytoflow.charts.io_parser import parse_delimited_text
    from phytoflow.charts.renderers_advanced import render_venn_petal
    from phytoflow.charts.renderers_basic import render_pca_score
    from phytoflow.core import local_gf_engine as local
    from phytoflow.core.models import JobConfig
    from phytoflow.core.preflight import _normalize_plant_gene_id
    import matplotlib.pyplot as plt
    r = runpy.run_path(str(ROOT/"plugins/plant-rnaseq/scripts/run_rnaseq_remote.py"))
    g = runpy.run_path(str(ROOT/"plugins/plant-gene-family/scripts/run_genefamily_remote.py"))
    out = {"gene_id_in_preflight_remoteM1_remoteM2":[f("gene:BjuA001", {}) for f in
           (_normalize_plant_gene_id,r["normalize_plant_gene_id"],g["normalize_gene_id"])]}
    raw_p = parse_delimited_text("gene_id\tlog2FoldChange\tpvalue\ng1\t2\t0.02\ng2\t-2\t0.09")
    out["only_raw_p_volcano_mapping"] = auto_map_columns(CHART_SPEC_MAP["volcano_plot"], raw_p)
    from phytoflow.core.local_engine import run_differential_expression_python
    matrix = pd.DataFrame({"gene_id":[f"g{i}" for i in range(101)],
                           "a":[10]*100+[1], "b":[10]*100+[10000]})
    deg = run_differential_expression_python(matrix, {"a":"C","b":"T"}, "C", "T").set_index("gene_id")
    out["one_sample_per_group_python_g100_padj"] = float(deg.loc["g100","padj"])
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        mgr = BioChartManager(root)
        ds = mgr.store_dataset(parse_delimited_text("value\n" + "\n".join(map(str,range(50001))), delimiter="\t"))
        res = mgr.render_chart(chart_id="hist_kde", dataset_id=ds["dataset_id"], mapping={"value":"value"},
                               options={"show_kde":False,"dpi":120})
        with zipfile.ZipFile(mgr.resolve_render_file(res["render_id"],"zip")) as z:
            bundled = pd.read_csv(io.BytesIO(z.read("input_data.tsv")), sep="\t")
        out["hist"] = {"plotted":res["stats"]["n_values"],"zip_rows":len(bundled),"zip_max":int(bundled.value.max())}
        # Test 15 distinct exclusivity counts. Each value encodes the intended membership bitmask.
        cols = list("ABCD")
        sets = {c:[] for c in cols}
        for mask in range(1,16):
            for j, c in enumerate(cols):
                if mask & (1<<j):
                    sets[c].extend([f"{mask}-{i}" for i in range(mask)])
        df = pd.DataFrame({c:pd.Series(v) for c,v in sets.items()})
        fig, _ = render_venn_petal(df,{"sets":cols},{})
        ax = fig.axes[0]
        mismatch = {}
        for label in ax.texts:
            if not label.get_text().isdigit():
                continue
            expected = int(label.get_text())
            xy = ax.transData.transform(label.get_position())
            actual = "".join(c for c, patch_ in zip(cols,ax.patches)
                             if np.linalg.norm(patch_.get_transform().inverted().transform(xy)) <= 1)
            target = "".join(c for j,c in enumerate(cols) if expected & (1<<j))
            if actual != target:
                mismatch[target] = actual
        plt.close(fig)
        out["Venn4_expected_to_label_center_region_mismatches"] = mismatch
        x = np.arange(501)
        data = pd.DataFrame({"sample":x, "group":x%11, "a":x, "b":x%3})
        fig, stats = render_pca_score(data,{"sample":"sample","group":"group","features":["a","b"]},{"ellipse":False})
        out["PCA"] = dict(input=len(x), stats=stats["n_samples"], visible=sum(len(c.get_offsets()) for c in fig.axes[0].collections))
        plt.close(fig)
        # Stop the local identification check at the first stage that uses its output.
        seqs = {"genes":{f"id{i:02}":{"protein":"M"+"A"*40, "chrom":"1","start":i+1} for i in range(35)}}
        cfg = JobConfig(job_name="test",plugin_id="plant-gene-family",input_type="fastq",
                        genome_fasta="mock.fa",annotation_gff="mock.gff",family_prefix="Example")
        class EndProbe(Exception):
            pass
        def capture(prots):
            out["local_GF_mock_selected_without_HMM_or_WRKY"] = len(prots)
            raise EndProbe
        with patch.object(local,"extract_plant_proteome_and_structures",return_value=seqs), \
             patch.object(local.shutil,"which",return_value=None):
            # Capture the selected set passed by the real identification logic to the alignment step.
            for i, meta in enumerate(seqs["genes"].values()):
                meta.update({"tx_id":f"t{i}","end":i+124,"strand":"+","exon_intervals":[],"cds_intervals":[],"cds":""})
            seqs["get_promoter"] = lambda _: ""
            with patch.object(local,"compute_physicochemical_properties",return_value={"length_aa":41}), \
                 patch.object(local,"_simple_pad_align",side_effect=capture):
                try:
                    local.run_local_gene_family_job("test",cfg,root/"mock",lambda *_:None,lambda *_:None)
                except EndProbe:
                    pass
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--geo", action="store_true")
    p.add_argument("--md5", action="store_true")
    p.add_argument("--probes-only", action="store_true", help="Works without the unpublished case_studies folder.")
    args = p.parse_args()
    result = {"local_probes":checks_in_temp()}
    if not args.probes_only:
        with (HERE/"ena_run_check.tsv").open(encoding="utf-8") as f:
            rows = [r for r in csv.DictReader(f,delimiter="\t") if r["source"] == "input"]
        inputs, author = input_check(rows, args)
        result.update({"inputs":inputs,"rna":rna_check(author),"gene_families":family_check()})
    print(json.dumps(result, indent=2, ensure_ascii=False))
