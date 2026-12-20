"""Local count and native Kallisto workflows for plant RNA-seq."""

from __future__ import annotations

import csv
import gzip
import hashlib
import math
import platform
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

from phytoflow.core import worker_contract as contract
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from phytoflow import __version__
from phytoflow.core.models import JobConfig, ReproducibilityBundle
from phytoflow.core.preflight import (
    check_pe_library_protocol,
    clean_plant_gff_and_extract_transcripts,
    discover_fastq_samples,
    load_sample_sheet,
)
from phytoflow.core import enrichment_counts
from phytoflow.core.report_builder import build_all_plots_and_report


LogFn = Callable[[str], None]
StepFn = Callable[[str, str, int, str], None]


def _bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment matching R p.adjust(..., method='BH')."""
    n = len(pvalues)
    if n == 0:
        return np.array([], dtype=float)
    p = np.clip(np.nan_to_num(pvalues, nan=1.0), 0.0, 1.0)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(n, dtype=float)
    min_val = 1.0
    for i in range(n - 1, -1, -1):
        val = ranked[i] * n / (i + 1)
        min_val = min(min_val, val)
        adj[i] = min_val
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def _sha256_short(path: Path) -> str:
    if not path.exists() or not path.is_file():
        return ""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def compute_tpm_from_counts(counts_df: pd.DataFrame, gene_lengths: Optional[Dict[str, int]] = None) -> pd.DataFrame:
    """Compute TPM (or CPM when gene lengths are absent) from a count matrix."""
    genes = counts_df["gene_id"].astype(str).tolist()
    sample_cols = [c for c in counts_df.columns if c != "gene_id"]
    lengths_kb = np.ones(len(genes), dtype=float)
    if gene_lengths is not None:
        # A missing gene length must not be silently imputed as 1 kb.
        try:
            lengths_kb = np.array([float(gene_lengths[g]) / 1000 for g in genes], dtype=float)
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError("TPM requires a positive length in bp for every gene") from exc
        if not np.isfinite(lengths_kb).all() or (lengths_kb <= 0).any():
            raise ValueError("TPM requires a positive length in bp for every gene")
    out = pd.DataFrame({"gene_id": genes})
    for col in sample_cols:
        arr = counts_df[col].astype(float).to_numpy()
        if not np.isfinite(arr).all() or (arr < 0).any() or not (arr > 0).any():
            raise ValueError(f"Expected nonnegative counts and a positive library size for {col}")
        rpk = arr / lengths_kb
        denom = rpk.sum() / 1e6
        out[col] = rpk / denom
    return out


def run_differential_expression_python(
    counts_df: pd.DataFrame,
    sample_groups: Dict[str, str],
    control_group: str,
    treatment_group: str,
) -> pd.DataFrame:
    """Positive-ratio normalization, moderated t test on log2(normalized counts + 1), and BH.

    Strict statistical guardrails:
    - Never silently switches misspelled control/treatment group names to arbitrary other groups.
    - Never fabricates p-values or FDR when either group has fewer than 2 biological replicates.
    - Leaves untested all-zero / very-low-count genes as NaN rather than backfilling synthetic values.
    """
    contract.validate_samples(list(sample_groups), sample_groups.values(), control_group, treatment_group)
    if set(counts_df.columns) != {"gene_id", *sample_groups} or counts_df.columns.has_duplicates:
        raise ValueError("Sample sheet and count matrix must match exactly")
    avail_groups = sorted(set(sample_groups.values()))
    ctrl_cols = [s for s, g in sample_groups.items() if g == control_group and s in counts_df.columns]
    trt_cols = [s for s, g in sample_groups.items() if g == treatment_group and s in counts_df.columns]
    if not ctrl_cols or not trt_cols:
        raise ValueError(
            f"Requested contrast '{treatment_group}' vs '{control_group}' could not be matched in sample sheet / count matrix. "
            f"Available groups: {avail_groups} (control matched={len(ctrl_cols)}, treatment matched={len(trt_cols)})."
        )

    used_cols = ctrl_cols + trt_cols
    mat = counts_df[used_cols].astype(float).to_numpy()
    genes = counts_df["gene_id"].astype(str).tolist()

    if not np.isfinite(mat).all() or (mat < 0).any() or not (mat > 0).any(axis=0).all():
        raise ValueError("Expected finite nonnegative counts and positive library totals")
    # Use only positive observations in the geometric mean of a sparse row.
    with np.errstate(divide="ignore"):
        log_mat = np.log(np.where(mat > 0, mat, np.nan))
    observed = (mat > 0).sum(axis=1)
    avg_log = np.divide(np.nansum(log_mat, axis=1), observed, out=np.full(len(mat), np.nan), where=observed > 0)
    geo_means = np.exp(avg_log)
    valid_mask = np.isfinite(geo_means) & (geo_means > 0)
    size_factors = np.ones(len(used_cols), dtype=float)
    if valid_mask.sum() >= 5:
        ratios = mat[valid_mask] / geo_means[valid_mask, None]
        for j in range(len(used_cols)):
            pos = ratios[:, j]
            pos = pos[np.isfinite(pos) & (pos > 0)]
            if len(pos) > 0:
                size_factors[j] = float(np.median(pos))
    lib_sizes = mat.sum(axis=0)
    for j in range(len(used_cols)):
        if not np.isfinite(size_factors[j]) or size_factors[j] <= 0:
            size_factors[j] = max(lib_sizes[j] / max(1.0, np.mean(lib_sizes)), 0.1)

    norm_mat = mat / size_factors[None, :]
    n_c = len(ctrl_cols)
    n_t = len(trt_cols)
    c_mat = norm_mat[:, :n_c]
    t_mat = norm_mat[:, n_c:]

    mean_c = c_mat.mean(axis=1)
    mean_t = t_mat.mean(axis=1)
    base_mean = norm_mat.mean(axis=1)
    # Preserve the historical descriptive ratio without using it to sign a test of
    # mean log counts. Unequal dispersion can reverse these two estimands.
    ratio_of_means = np.log2((mean_t + 0.5) / (mean_c + 0.5))
    log_c = np.log2(c_mat + 1.0)
    log_t = np.log2(t_mat + 1.0)
    log2fc = log_t.mean(axis=1) - log_c.mean(axis=1)

    # Without >= 2 biological replicates in BOTH groups, within-group variance is unidentifiable:
    # report descriptive fold-change only and leave stat/pvalue/padj strictly NaN!
    if n_c < 2 or n_t < 2:
        de_status = np.where(base_mean == 0.0, "all_zero", "no_replicates")
        res = pd.DataFrame(
            {
                "gene_id": genes,
                "baseMean": base_mean,
                "control_mean": mean_c,
                "treatment_mean": mean_t,
                "log2FoldChange": log2fc,
                "log2RatioOfMeans": ratio_of_means,
                "stat": np.full(len(genes), np.nan),
                "pvalue": np.full(len(genes), np.nan),
                "padj": np.full(len(genes), np.nan),
                "de_status": de_status,
            }
        )
        return res.sort_values("log2FoldChange", key=lambda s: s.abs(), ascending=False).reset_index(drop=True)

    # Empirical-Bayes moderated variance on log2(norm + 1)
    df_resid = n_c + n_t - 2
    var_c = log_c.var(axis=1, ddof=1)
    var_t = log_t.var(axis=1, ddof=1)
    pooled_var = ((n_c - 1) * var_c + (n_t - 1) * var_t) / df_resid

    # Prior variance shrinkage (limma-style empirical Bayes stabilization)
    d0 = 4.0
    s0_sq = float(np.median(pooled_var[pooled_var > 0])) if np.any(pooled_var > 0) else 0.1
    mod_var = (d0 * s0_sq + df_resid * pooled_var) / (d0 + df_resid)
    se = np.sqrt(np.maximum(mod_var, 1e-8) * (1.0 / n_c + 1.0 / n_t))
    t_stat = log2fc / se
    raw_pvals = 2.0 * stats.t.sf(np.abs(t_stat), df=df_resid + d0)

    tested = base_mean >= 1.0
    pvals = np.where(tested, raw_pvals, np.nan)
    stat_out = np.where(tested, t_stat, np.nan)
    padj = np.full(len(genes), np.nan, dtype=float)
    if np.any(tested):
        padj[tested] = _bh_adjust(pvals[tested])
    de_status = np.where(base_mean == 0.0, "all_zero", np.where(tested, "ok", "low_count_untested"))

    res = pd.DataFrame(
        {
            "gene_id": genes,
            "baseMean": base_mean,
            "control_mean": mean_c,
            "treatment_mean": mean_t,
            "log2FoldChange": log2fc,
            "log2RatioOfMeans": ratio_of_means,
            "stat": stat_out,
            "pvalue": pvals,
            "padj": padj,
            "de_status": de_status,
        }
    )
    return res.sort_values(["padj", "pvalue"], ascending=[True, True], na_position="last").reset_index(drop=True)


def run_hypergeometric_enrichment(
    deg_genes: List[str],
    background_genes: List[str],
    annotation_table: Optional[Path],
    *, all_terms: bool = False,
) -> pd.DataFrame:
    """Exact hypergeometric GO/KEGG enrichment with full-universe BH FDR (including k=0 eligible terms in m)."""
    cols = [
        "ontology", "term_id", "term_name", "count", "bg_count",
        "M", "N", "expected", "fold_enrichment", "rich_factor",
        "eligible_terms_tested", "pvalue", "padj", "genes",
    ]
    if not annotation_table or not background_genes:
        return pd.DataFrame(columns=cols)

    bg_set = set(background_genes)
    deg_set = set(deg_genes) & bg_set


    root_terms = {"GO:0008150", "GO:0003674", "GO:0005575"}
    term_genes: Dict[Tuple[str, str, str], set] = defaultdict(set)
    metadata = {}
    with annotation_table.open("r", encoding="utf-8-sig") as fh:
        header = fh.readline().rstrip("\r\n")
        delim = "\t" if "\t" in header else ","
        fields = header.split(delim)
        required = ["gene_id", "term_id", "term_name"]
        if fields not in (required, required + ["ontology"]):
            raise ValueError("Expected gene_id, term_id, term_name and optional ontology columns")
        for i, line in enumerate(fh, 2):
            if not line.strip():
                continue
            parts = [p.strip() for p in line.split(delim)]
            if len(parts) != len(fields) or not all(parts):
                raise ValueError(f"Missing annotation field on line {i}")
            gid, tid, tname = parts[:3]
            ont = parts[3] if len(parts) == 4 else ("KEGG" if tid.lower().startswith(("ko", "map")) else "GO")
            if metadata.setdefault(tid, (ont, tname)) != (ont, tname):
                raise ValueError(f"Conflicting metadata for term {tid}")
            if gid in bg_set and tid not in root_terms:
                term_genes[(ont, tid, tname)].add(gid)

    M = len(bg_set)
    N = len(deg_set)
    min_bg = 5 if M >= 5000 else 1
    max_bg = 1500 if M >= 5000 else M

    # Evaluate ALL eligible terms (including k == 0 with p = 1.0) so BH denominator m is unbiased!
    all_rows: List[Dict[str, object]] = []
    for (ont, tid, tname), gset in term_genes.items():
        K = len(gset)
        if K < min_bg or K > max_bg:
            continue
        hits = sorted(deg_set & gset)
        k = len(hits)
        pval = float(stats.hypergeom.sf(k - 1, M, K, N)) if k > 0 else 1.0
        exp = (N * K) / max(1, M)
        fe = (k / exp) if exp > 0 else 0.0
        all_rows.append(
            {
                "ontology": ont,
                "term_id": tid,
                "term_name": tname,
                "count": k,
                "bg_count": K,
                "M": M,
                "N": N,
                "expected": round(exp, 4),
                "fold_enrichment": round(fe, 4),
                "rich_factor": round(k / max(1, K), 4),
                "eligible_terms_tested": 0,
                "pvalue": pval,
                "padj": 1.0,
                "genes": ";".join(hits),
            }
        )

    if not all_rows:
        return pd.DataFrame(columns=cols)

    df_all = pd.DataFrame(all_rows, columns=cols)
    df_all["eligible_terms_tested"] = len(df_all)
    df_all["padj"] = _bh_adjust(df_all["pvalue"].to_numpy(dtype=float))
    if all_terms:
        return df_all
    df_hit = df_all[df_all["count"] > 0].copy()
    if df_hit.empty:
        return pd.DataFrame(columns=cols)
    return df_hit.sort_values(["padj", "pvalue", "count"], ascending=[True, True, False]).reset_index(drop=True)


def run_local_rnaseq_job(
    job_id: str,
    config: JobConfig,
    work_dir: Path,
    log: LogFn,
    on_step: StepFn,
) -> Dict[str, object]:
    """Execute the complete one-click plant RNA-seq pipeline locally."""
    config.validate_methods()
    work_dir.mkdir(parents=True, exist_ok=True)
    results_dir = work_dir / "results"
    results_dir.mkdir(exist_ok=True)

    commands: List[str] = []
    tool_versions: Dict[str, str] = {
        "PhytoFlow": __version__,
        "Python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
    }
    checksums: Dict[str, str] = {}
    qc_summary: Dict[str, Dict[str, float]] = {}

    # Step 1: Pre-flight / Input Preparation
    on_step("preflight", "running", 10, "Preparing plant inputs & running GFF3 cleaner")
    case_info = {}
    if config.input_type == "public":
        from phytoflow.plant_studies import asset, provenance
        import gzip
        names = ["WT6_counts.tsv","WT6_groups.csv","TAIR_GO.tsv.gz"]
        counts_path, sample_sheet, go = map(asset,names)
        fastq_dir = genome_fa = gff_path = None
        annot_table = work_dir / "TAIR_GO.tsv"
        with gzip.open(go,"rb") as source, annot_table.open("wb") as target:
            shutil.copyfileobj(source,target)
        case_info = {"public_study":provenance("leaves", names)}
        log("[input] PRJNA1222333 · WT leaves 45 d vs 25 d, 3 + 3. Precomputed HISAT2/featureCounts matrix.")
    else:
        fastq_dir = Path(config.fastq_dir) if config.fastq_dir else None
        genome_fa = Path(config.genome_fasta) if config.genome_fasta else None
        gff_path = Path(config.annotation_gff) if config.annotation_gff else None
        sample_sheet = Path(config.sample_sheet) if config.sample_sheet else None
        annot_table = Path(config.annotation_table) if config.annotation_table else None
        counts_path = Path(config.counts_matrix) if config.counts_matrix else None

    if sample_sheet and sample_sheet.exists():
        samples, checks = load_sample_sheet(sample_sheet)
        errors = [x.detail for x in checks if x.severity == "error"]
        if errors:
            raise ValueError("; ".join(errors))
        contract.validate_samples([s.sample for s in samples], [s.condition for s in samples],
                                  config.control_group, config.treatment_group)
        sample_groups = {s.sample: s.condition for s in samples}
        checksums[sample_sheet.name] = _sha256_short(sample_sheet)
    else:
        raise RuntimeError("Sample grouping sheet is required for differential expression.")

    cleaned_meta: Dict[str, str] = {}
    if config.input_type == "fastq" and genome_fa and gff_path and genome_fa.exists() and gff_path.exists():
        log(f"[preflight] Cleaning plant GFF3 & extracting transcripts from {genome_fa.name}...")
        cleaned_meta = clean_plant_gff_and_extract_transcripts(genome_fa, gff_path, work_dir / "cleaned_ref")
        shutil.copyfile(work_dir / "cleaned_ref/transcript_audit.tsv", results_dir / "transcript_audit.tsv")
        checksums[genome_fa.name] = _sha256_short(genome_fa)
        checksums[gff_path.name] = _sha256_short(gff_path)
        log(
            f"[preflight] Extracted {cleaned_meta['num_genes']} genes / {cleaned_meta['num_transcripts']} transcripts."
        )
    on_step("preflight", "completed", 20, "Pre-flight & plant GFF3 cleanup completed")

    # Step 2 & 3: QC + Quantification
    expression_unit = "TPM"
    if config.input_type in ("matrix","public"):
        on_step("qc", "skipped", 35, "Skipped FASTQ QC (count matrix input)")
        on_step("quant", "running", 45, "Loading and validating expression matrix")
        if not counts_path or not counts_path.exists():
            raise RuntimeError(f"Count matrix not found: {counts_path}")
        cols, rows, _ = contract.read_counts(counts_path, sample_groups)
        counts_df = pd.DataFrame([[g, *v] for g, v in rows], columns=["gene_id", *cols])
        # Without gene lengths, normalized values are CPM (never mislabeled as length-normalized TPM!)
        tpm_df = compute_tpm_from_counts(counts_df, gene_lengths=None)
        expression_unit = "CPM"
        checksums[counts_path.name] = _sha256_short(counts_path)
        on_step("quant", "completed", 55, f"Loaded {len(counts_df)} genes across {len(counts_df.columns) - 1} samples (CPM)")
    else:
        on_step("qc", "running", 30, "Running FASTQ quality & library protocol inspection")
        fq_samples = [(s.sample, Path(s.fastq_1), Path(s.fastq_2) if s.fastq_2 else None) for s in samples if s.fastq_1]
        if not fq_samples and fastq_dir:
            discovered, _ = discover_fastq_samples(fastq_dir)
            fq_samples = [
                (d.sample, Path(d.fastq_1), Path(d.fastq_2) if d.fastq_2 else None) for d in discovered
            ]
        if not fq_samples:
            raise RuntimeError("No FASTQ files found for FASTQ quantification.")
        if len({bool(row[2]) for row in fq_samples}) != 1 or {r[0] for r in fq_samples} != set(sample_groups):
            raise ValueError("Mixed layouts or mismatched FASTQ samples")
        for s_name, fq1, fq2 in fq_samples:
            if not fq1.is_file() or (fq2 and not fq2.is_file()):
                raise ValueError(f"Missing FASTQ file for {s_name}")
            if fq2 and fq1.exists() and fq2.exists():
                proto = check_pe_library_protocol(fq1, fq2)
                if not proto["ok"] and not proto["suspicious_3prime"]:
                    raise ValueError(f"Invalid FASTQ {s_name}: {proto['reason']}")
                if proto["suspicious_3prime"]:
                    raise RuntimeError(
                        f"PROTOCOL_3PRIME_MISMATCH on sample '{s_name}': {proto['reason']}. "
                        "Standard PE alignment is invalid for 3'-tag/UMI/BRB-seq libraries; import UMI-deduplicated counts via Matrix mode."
                    )
        on_step("qc", "completed", 40, f"Validated {len(fq_samples)} FASTQ sample pairs")

        on_step("quant", "running", 48, "Quantifying plant transcripts to gene-level Counts & TPM")
        kallisto_bin = shutil.which("kallisto")
        if kallisto_bin and config.aligner == "kallisto" and cleaned_meta.get("transcripts_fa"):
            log(f"[quant] Found native Kallisto at {kallisto_bin}; indexing and quantifying...")
            idx_path = work_dir / "kallisto.idx"
            cmd_idx = [kallisto_bin, "index", "-i", str(idx_path), cleaned_meta["transcripts_fa"]]
            commands.append(" ".join(cmd_idx))
            subprocess.run(cmd_idx, check=True, capture_output=True)
            tx2gene = dict(
                pd.read_csv(cleaned_meta["tx2gene"], sep="\t").itertuples(index=False, name=None)
            )
            counts_acc: Dict[str, Dict[str, float]] = {}
            tpm_acc: Dict[str, Dict[str, float]] = {}
            for s_name, fq1, fq2 in fq_samples:
                s_out = work_dir / "kallisto_out" / s_name
                s_out.mkdir(parents=True, exist_ok=True)
                cmd_q = [kallisto_bin, "quant", "-i", str(idx_path), "-o", str(s_out), "-t", str(config.threads)]
                if fq2:
                    cmd_q.extend([str(fq1), str(fq2)])
                else:
                    cmd_q.extend(["--single", "-l", "200", "-s", "20", str(fq1)])
                commands.append(" ".join(cmd_q))
                subprocess.run(cmd_q, check=True, capture_output=True)
                ab = pd.read_csv(s_out / "abundance.tsv", sep="\t")
                ab["gene_id"] = ab["target_id"].map(lambda x: tx2gene.get(x, x))
                g_sum = ab.groupby("gene_id")[["est_counts", "tpm"]].sum()
                counts_acc[s_name] = g_sum["est_counts"].round().astype(int).to_dict()
                tpm_acc[s_name] = g_sum["tpm"].to_dict()
            counts_df = pd.DataFrame(counts_acc).fillna(0).astype(int).reset_index().rename(columns={"index": "gene_id"})
            tpm_df = pd.DataFrame(tpm_acc).fillna(0.0).reset_index().rename(columns={"index": "gene_id"})
            tool_versions["quantifier"] = "kallisto (native)"
        else:
            raise RuntimeError(
                f"Local real FASTQ mode requires native '{config.aligner}' on PATH (currently only native 'kallisto' is wired locally). "
                "Switch to Remote SSH Mode for Salmon / HISAT2+featureCounts, or install kallisto locally."
            )
        on_step("quant", "completed", 60, f"Quantified {len(counts_df)} genes across {len(fq_samples)} samples")

    counts_out = results_dir / "counts_matrix.tsv"
    expr_filename = "cpm_matrix.tsv" if expression_unit == "CPM" else "tpm_matrix.tsv"
    tpm_out = results_dir / expr_filename
    counts_df.to_csv(counts_out, sep="\t", index=False)
    tpm_df.to_csv(tpm_out, sep="\t", index=False)

    # Step 4: Differential Expression
    on_step("de", "running", 70, "Running Python Empirical-Bayes moderated t-test differential expression")
    tool_versions["de_engine_executed"] = "python_eb_moderated_t"
    tool_versions["local_effect_definition"] = "mean_log2_norm_plus_one_v2"
    log("[de] Local effect = treatment minus control mean log2(normalized count + 1). "
        "log2RatioOfMeans retains the former descriptive ratio with 0.5 added to each mean.")
    deg_df = run_differential_expression_python(
        counts_df,
        sample_groups=sample_groups,
        control_group=config.control_group,
        treatment_group=config.treatment_group,
    )
    deg_out = results_dir / "deg_results.tsv"
    deg_df.to_csv(deg_out, sep="\t", index=False)
    valid_de = np.isfinite(deg_df["padj"]) & np.isfinite(deg_df["log2FoldChange"])
    sig_up = deg_df[valid_de & (deg_df["log2FoldChange"] != 0) & (deg_df["padj"] < config.padj_threshold) & (deg_df["log2FoldChange"] >= config.log2fc_threshold)]
    sig_down = deg_df[valid_de & (deg_df["log2FoldChange"] != 0) & (deg_df["padj"] < config.padj_threshold) & (deg_df["log2FoldChange"] <= -config.log2fc_threshold)]
    sig_genes = pd.concat([sig_up, sig_down])["gene_id"].astype(str).tolist()
    if deg_df["padj"].isna().all():
        reason = ("fewer than two replicates in at least one group" if (deg_df.de_status == "no_replicates").any()
                  else "no gene passed the minimum mean count")
        log(f"[de] Descriptive effects only ({reason}).")
        on_step("de", "completed", 80, f"No statistical tests ({reason})")
    else:
        log(f"[de] Identified {len(sig_up)} upregulated and {len(sig_down)} downregulated genes.")
        on_step("de", "completed", 80, f"DEGs: {len(sig_up)} Up / {len(sig_down)} Down")

    # Step 5: Functional Enrichment (Non-model plant GO/KEGG)
    enrich_out = results_dir / "enrichment_results.tsv"
    if annot_table:
        shutil.copyfile(annot_table, results_dir / "annotation_input.tsv")
    if deg_df["padj"].isna().all():
        enrich_df = run_hypergeometric_enrichment([], [], None)
        enrich_df.to_csv(enrich_out, sep="\t", index=False)
        on_step("enrich", "skipped", 92, "Skipped GO/KEGG enrichment (no tested genes)")
    else:
        on_step("enrich", "running", 86, "Running non-model plant GO/KEGG hypergeometric enrichment (full-universe BH)")
        enrich_df = run_hypergeometric_enrichment(
            deg_genes=sig_genes,
            background_genes=deg_df.loc[valid_de, "gene_id"].astype(str).tolist(),
            annotation_table=annot_table, all_terms=True,
        )
        enrichment = enrichment_counts.counts(enrich_df, full=True)
        enrich_df.to_csv(str(enrich_out) + ".all.tsv", sep="\t", index=False)
        enrich_df = enrich_df[enrich_df["count"] > 0].sort_values(["padj", "pvalue"])
        enrich_df.to_csv(enrich_out, sep="\t", index=False)
        if annot_table and annot_table.exists():
            checksums[annot_table.name] = _sha256_short(annot_table)
        summary = enrichment_counts.status(enrichment)
        log(f"[enrich] GO/KEGG terms · {summary}")
        on_step("enrich", "completed", 92, summary)

    # Step 6: Publication Plots, Bilingual HTML Report & Reproducibility Bundle
    on_step("report", "running", 95, "Rendering publication-grade SVG/PNG plots and bilingual HTML report")
    # Save the group assignment together with the two tables a family job will read.
    (results_dir / "sample_groups.json").write_text(
        pd.Series(sample_groups).to_json(indent=2), encoding="utf-8"
    )
    if case_info:
        from phytoflow.core.report_study import link_hashes
        case_info["linked_table_sha256"] = link_hashes(results_dir)
    bundle = ReproducibilityBundle(
        app_version=__version__,
        job_id=job_id,
        execution_mode=config.execution_mode,
        platform_info={
            "os": platform.platform(),
            "machine": platform.machine(),
            "python": platform.python_version(),
        },
        tool_versions=tool_versions,
        input_checksums=checksums,
        parameters={**config.model_dump(), **case_info, "expression_unit": expression_unit,
                    "annotation_table_resolved": annot_table.name if case_info else str(annot_table) if annot_table else ""},
        commands=commands,
        citations=[
            f"PhytoFlow v{__version__} (MIT License) — Cross-platform plant multi-omics desktop workbench",
            "Love et al. (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology.",
            "Bray et al. (2016) Near-optimal probabilistic RNA-seq quantification (Kallisto). Nature Biotechnology.",
            "Patro et al. (2017) Salmon provides fast and bias-aware quantification of transcript expression. Nature Methods.",
        ],
    )
    repro_path = results_dir / "reproducibility_bundle.json"
    repro_path.write_text(bundle.model_dump_json(indent=2), encoding="utf-8")

    if qc_summary:
        (results_dir / "qc_summary.json").write_text(
            pd.DataFrame.from_dict(qc_summary, orient="index").to_json(orient="index", indent=2),
            encoding="utf-8",
        )

    report_info = build_all_plots_and_report(
        results_dir=results_dir,
        job_name=config.job_name,
        job_id=job_id,
        sample_groups=sample_groups,
        control_group=config.control_group,
        treatment_group=config.treatment_group,
        log2fc_threshold=config.log2fc_threshold,
        padj_threshold=config.padj_threshold,
        qc_summary=qc_summary,
        repro_bundle=bundle.model_dump(),
    )
    on_step("report", "completed", 100, "Interactive HTML report and vector figures ready")

    expr_key = "cpm_matrix" if expression_unit == "CPM" else "tpm_matrix"
    return {
        "outputs": {
            "counts_matrix": str(counts_out),
            expr_key: str(tpm_out),
            "deg_results": str(deg_out),
            "enrichment_results": str(enrich_out),
            "report_html": report_info["report_html"],
            "reproducibility_bundle": str(repro_path),
            **report_info["plots"],
        },
        "summary_metrics": {
            "total_genes": int(len(counts_df)),
            "num_samples": int(len(counts_df.columns) - 1),
            "up_genes": int(len(sig_up)),
            "down_genes": int(len(sig_down)),
            **report_info["enrichment"],
            "expression_unit": expression_unit,
            "local_effect_definition": tool_versions["local_effect_definition"],
        },
    }
