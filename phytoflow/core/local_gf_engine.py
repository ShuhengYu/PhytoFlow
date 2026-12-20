"""Local Zero-Dependency One-Click Plant Gene Family Engine (Win / macOS / Linux)."""

from __future__ import annotations

import json
import platform
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional

import pandas as pd

from phytoflow import __version__
from phytoflow.core import worker_contract as contract
from phytoflow.core.gene_family import (
    PLANT_CIS_LIBRARY,
    analyze_duplications_and_kaks,
    build_upgma_newick,
    compute_physicochemical_properties,
    deduplicate_cis_canonical_sites,
    discover_conserved_motifs,
    extract_plant_proteome_and_structures,
    scan_plant_cis_elements,
)
from phytoflow.core.gf_report_builder import build_gene_family_report
from phytoflow.core.models import JobConfig, ReproducibilityBundle

LogFn = Callable[[str], None]
StepFn = Callable[[str, str, int, str], None]


def _read_fasta_dict(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur: Optional[str] = None
    buf: List[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = ln[1:].strip().split()[0]
                buf = []
            else:
                buf.append(ln.strip())
        if cur is not None:
            seqs[cur] = "".join(buf)
    return seqs


def run_local_gene_family_job(
    job_id: str,
    config: JobConfig,
    work_dir: Path,
    log: LogFn,
    on_step: StepFn,
    linked_tpm: Optional[Path] = None,
    linked_deg: Optional[Path] = None,
    linked_sample_groups: Optional[Dict[str, str]] = None,
) -> Dict[str, Any]:
    """Run the local gene-family workflow using supplied inputs or verified archived evidence."""
    work_dir.mkdir(parents=True, exist_ok=True)
    results_dir = work_dir / "results"
    results_dir.mkdir(exist_ok=True)
    config.validate_methods()
    public = config.input_type == "public"
    from phytoflow.core.report_study import verified_leaf_link
    public_info = verified_leaf_link(config.linked_rnaseq_job_id, linked_tpm, linked_deg, linked_sample_groups)

    # Step 1: Extract longest-isoform proteome, CDS & promoters
    on_step("extract", "running", 12, "Extracting longest-isoform CDS, proteins & upstream promoters")
    if public:
        from phytoflow.plant_studies import asset, provenance
        names = ["TAIR10.1.fna.gz","TAIR10.1.gff.gz","TCP_domains.json","TCP_mafft.fa"]
        genome_fa, gff_path, domain_table, reference_alignment = map(asset,names)
        public_info["public_study"] = provenance("tcp", names)
        log("[input] TAIR10.1 / GCF_000001735.4. Rechecking PF03634.21 hits and stored alignment.")
    else:
        if not config.genome_fasta or not Path(config.genome_fasta).exists():
            raise RuntimeError(
                f"Real gene family mode requires an existing reference genome FASTA (got: '{config.genome_fasta}'). "
                "PhytoFlow will not silently fall back to synthetic demo data."
            )
        if not config.annotation_gff or not Path(config.annotation_gff).exists():
            raise RuntimeError(
                f"Real gene family mode requires an existing GFF3/GTF annotation file (got: '{config.annotation_gff}'). "
                "PhytoFlow will not silently fall back to synthetic demo data."
            )
        genome_fa = Path(config.genome_fasta)
        gff_path = Path(config.annotation_gff)

    extracted = extract_plant_proteome_and_structures(
        genome_fasta=genome_fa,
        gff_path=gff_path,
        out_dir=work_dir / "proteome",
        promoter_bp=config.promoter_bp,
    )
    shutil.copyfile(work_dir / "proteome/transcript_audit.tsv", results_dir / "transcript_audit.tsv")
    genes_meta: Dict[str, Dict[str, Any]] = extracted["genes"]
    log(f"[extract] Extracted {len(genes_meta)} longest-isoform plant proteins.")
    on_step("extract", "completed", 22, f"Extracted {len(genes_meta)} longest proteins")

    # Step 2: Family Member Identification (strict in real mode; zero fabricated hits)
    on_step("identify", "running", 32, "Checking stored PF03634.21 domain hits against extracted proteins"
            if public else "Identifying family members & conserved domain spans")
    domains_by_gene: Dict[str, List[Dict[str, Any]]] = {}
    hmm_bin = shutil.which("hmmsearch")
    commands: List[str] = []
    tool_versions: Dict[str, str] = {"PhytoFlow": __version__, "Python": platform.python_version()}

    if public:
        domains_by_gene = json.loads(domain_table.read_bytes())
        if len(domains_by_gene) != 24 or not set(domains_by_gene) <= genes_meta.keys():
            raise ValueError("TCP reference IDs mismatch / TCP 参考基因未匹配")
        for gid,hits in domains_by_gene.items():
            if not hits or not all(1 <= h["start"] <= h["end"] <= len(genes_meta[gid]["protein"])
                                   and h["domain"] == "TCP" and 0 <= h["evalue"] <= 1e-5 for h in hits):
                raise ValueError("Inconsistent PF03634.21 evidence / 结构域证据不符")
        tool_versions["identifier"] = "Imported HMMER3 PF03634.21 i-E <= 1e-5 (not rerun)"
    else:
        # Real mode: strictly require HMMER3 + valid HMM profile (never fabricate hits)
        if not config.hmm_profile or not Path(config.hmm_profile).exists():
            raise RuntimeError(
                f"Real gene family mode requires a valid Pfam HMM profile (.hmm), got: '{config.hmm_profile}'. "
                "Provide a .hmm file or select the verified reference study."
            )
        if not hmm_bin:
            raise RuntimeError(
                "Local HMMER3 binary ('hmmsearch') was not found on PATH. "
                "Install HMMER3 locally or switch to Remote SSH Mode; PhytoFlow will not run a regex fallback or fabricate members."
            )
        domtbl = work_dir / "hmm_domtbl.txt"
        cmd = [hmm_bin, "-E", str(config.evalue), "--domtblout", str(domtbl), config.hmm_profile, extracted["protein_fasta"]]
        commands.append(" ".join(cmd))
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"hmmsearch failed (exit {proc.returncode}): {proc.stderr[-500:]}")
        for line in domtbl.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line or line.startswith("#"):
                continue
            cols = line.split()
            if len(cols) < 22:
                continue
            gid = cols[0]
            ievalue = float(cols[12])
            if ievalue <= config.evalue and gid in genes_meta:
                domains_by_gene.setdefault(gid, []).append(
                    {"domain": cols[3], "start": int(cols[19]), "end": int(cols[20]), "evalue": ievalue}
                )
        tool_versions["hmmsearch"] = "native"
        tool_versions["identifier"] = "hmmsearch"

    # Order members by chromosome & physical start coordinate and assign non-colliding project IDs
    matched_ids = sorted(
        domains_by_gene.keys(),
        key=lambda g: (genes_meta[g]["chrom"], int(genes_meta[g]["start"]), g),
    )

    member_cols = [
        "project_id", "family_name", "gene_id", "official_symbol", "tx_id",
        "chrom", "start", "end", "strand", "domain_count", "length_aa",
    ]
    phys_cols = member_cols + [
        "mw_kda", "pi", "gravy", "aliphatic_index", "charged_pos", "charged_neg", "hydrophilic",
    ]
    kaks_cols = [
        "gene_1", "name_1", "gene_2", "name_2", "identity_pct",
        "duplication_type", "valid_codons", "S", "N", "Sd", "Nd",
        "Ka", "Ks", "Ka_Ks", "status", "ratio_note",
    ]
    cis_sum_cols = ["gene_id", "scanned_bp"] + [nm for nm, _, _, _ in PLANT_CIS_LIBRARY]
    cis_hit_cols = [
        "gene_id", "element", "canonical_motif", "category", "role",
        "position_bp", "strand", "matched_seq", "scanned_bp", "evidence_type",
    ]
    cis_canon_cols = [
        "gene_id", "canonical_motif", "category", "role", "position_bp",
        "matched_elements", "strands", "matched_seqs", "scanned_bp", "evidence_type",
    ]

    if not matched_ids:
        # Honest zero-hit completion: write valid empty schema tables and report zero members without fabricating anything
        reason = f"Zero gene family members matched the supplied HMM profile at E <= {config.evalue}."
        log(f"[identify] {reason}")
        pd.DataFrame(columns=member_cols).to_csv(results_dir / "family_members.tsv", sep="\t", index=False)
        pd.DataFrame(columns=phys_cols).to_csv(results_dir / "physicochemical_table.tsv", sep="\t", index=False)
        (results_dir / "phylogeny.nwk").write_text("();\n", encoding="utf-8")
        pd.DataFrame(columns=kaks_cols).to_csv(results_dir / "kaks_pairs.tsv", sep="\t", index=False)
        pd.DataFrame(columns=cis_sum_cols).to_csv(results_dir / "cis_elements_summary.tsv", sep="\t", index=False)
        pd.DataFrame(columns=cis_hit_cols).to_csv(results_dir / "cis_elements_hits.tsv", sep="\t", index=False)
        pd.DataFrame(columns=cis_canon_cols).to_csv(results_dir / "cis_elements_canonical_sites.tsv", sep="\t", index=False)
        (results_dir / "structure_metadata.json").write_text(
            json.dumps(
                {
                    "chrom_lengths": extracted["chrom_lengths"],
                    "structures": {},
                    "domains": {},
                    "motifs": {},
                    "motifs_meta": [],
                    "zero_hit_reason": reason,
                },
                indent=2,
            ),
            encoding="utf-8",
        )
        on_step("identify", "completed", 40, "Identified 0 members (honest zero-hit result)")
        on_step("physico", "skipped", 50, "Skipped physicochemical Table 1 (0 members)")
        on_step("phylo", "skipped", 70, "Skipped phylogeny & motif discovery (0 members)")
        on_step("synteny", "skipped", 83, "Skipped duplication & Ka/Ks (0 members)")
        on_step("cis", "skipped", 93, "Skipped promoter cis scan (0 members)")
        bundle = ReproducibilityBundle(
            app_version=__version__,
            job_id=job_id,
            execution_mode=config.execution_mode,
            platform_info={"os": platform.platform(), "python": platform.python_version()},
            tool_versions=tool_versions,
            parameters={**config.model_dump(), "is_demo": False, "zero_hit_reason": reason},
            commands=commands,
            citations=[
                f"PhytoFlow v{__version__} (MIT License) — One-Click Plant Gene Family & Transcriptomics Workbench",
                "Eddy SR (2011) Accelerated Profile HMM Searches (HMMER3). PLoS Comput Biol.",
            ],
        )
        repro_path = results_dir / "reproducibility_bundle.json"
        repro_path.write_text(bundle.model_dump_json(indent=2), encoding="utf-8")
        on_step("expr", "running", 96, "Rendering zero-member summary HTML report")
        rep = build_gene_family_report(
            results_dir=results_dir,
            job_name=config.job_name,
            job_id=job_id,
            family_prefix=config.family_prefix,
            linked_tpm_path=linked_tpm,
            linked_deg_path=linked_deg,
            linked_sample_groups=linked_sample_groups,
        )
        on_step("expr", "completed", 100, "Zero-member gene family report completed honestly")
        return {
            "outputs": {
                "family_members": str(results_dir / "family_members.tsv"),
                "physicochemical_table": str(results_dir / "physicochemical_table.tsv"),
                "phylogeny": str(results_dir / "phylogeny.nwk"),
                "kaks_pairs": str(results_dir / "kaks_pairs.tsv"),
                "cis_elements_summary": str(results_dir / "cis_elements_summary.tsv"),
                "cis_elements_canonical_sites": str(results_dir / "cis_elements_canonical_sites.tsv"),
                "report_html": rep["report_html"],
                "reproducibility_bundle": str(repro_path),
                **rep["plots"],
            },
            "summary_metrics": {**rep["summary_metrics"], "zero_hit_reason": reason},
        }

    members_rows = []
    phys_rows = []
    fam_proteins: Dict[str, str] = {}
    fam_cds: Dict[str, str] = {}
    fam_structures: Dict[str, Dict[str, Any]] = {}
    fam_promoters: Dict[str, str] = {}

    clean_prefix = re.sub(r"^PF_", "", config.family_prefix.strip() or "Family")
    pad_w = max(3, len(str(len(matched_ids))))

    for idx, gid in enumerate(matched_ids, start=1):
        info = genes_meta[gid]
        # Distinct project-scoped index prevents collisions with official gene symbols (e.g. AtWRKY58 vs WRKY75)
        project_id = f"PF_{clean_prefix}_{idx:0{pad_w}d}"
        official_symbol = str(info.get("official_symbol") or "")
        props = compute_physicochemical_properties(info["protein"])
        fam_proteins[gid] = info["protein"]
        fam_cds[gid] = info["cds"]
        fam_structures[gid] = {
            "chrom": info["chrom"],
            "start": info["start"],
            "end": info["end"],
            "strand": info["strand"],
            "exon_source": info.get("exon_source", "unknown"), "metadata_conflicts": info.get("metadata_conflicts", ""),
            "exon_intervals": info["exon_intervals"],
            "cds_intervals": info["cds_intervals"],
        }
        fam_promoters[gid] = extracted["get_promoter"](gid)
        row_base = {
            "project_id": project_id,
            "family_name": project_id,
            "gene_id": gid,
            "official_symbol": official_symbol,
            "tx_id": info["tx_id"],
            "chrom": info["chrom"],
            "start": info["start"],
            "end": info["end"],
            "strand": info["strand"],
            "domain_count": len(domains_by_gene[gid]),
            "length_aa": props["length_aa"],
        }
        members_rows.append(row_base)
        phys_rows.append({**row_base, **props})

    members_df = pd.DataFrame(members_rows, columns=member_cols)
    phys_df = pd.DataFrame(phys_rows, columns=phys_cols)
    members_df.to_csv(results_dir / "family_members.tsv", sep="\t", index=False)
    phys_df.to_csv(results_dir / "physicochemical_table.tsv", sep="\t", index=False)
    on_step("identify", "completed", 40, f"Identified {len(members_df)} members ({members_rows[0]['project_id']}..{members_rows[-1]['project_id']})")
    on_step("physico", "completed", 50, "Computed ExPASy physicochemical Table 1")

    # Step 4: Alignment, Phylogeny & Conserved Motifs
    on_step("phylo", "running", 58, "Verifying stored MAFFT alignment, building UPGMA tree and finding motifs"
            if public else "Running MSA, phylogeny inference & conserved motif discovery")
    mafft_bin = shutil.which("mafft")
    alignment = {}
    has_real_msa = False
    if public:
        aligned = _read_fasta_dict(reference_alignment)
        if (len(set(map(len,aligned.values()))) != 1 or set(aligned) != set(fam_proteins)
                or any(seq.replace("-","").upper()!=fam_proteins[gid].upper() for gid,seq in aligned.items())):
            raise ValueError("Stored alignment differs from the extracted proteins / 参考比对与提取蛋白不一致")
        alignment = {"method":"imported MAFFT", "proteins_confirmed":len(aligned)}
        tool_versions["msa"] = "Imported MAFFT alignment (not rerun)"
        has_real_msa = True
    elif mafft_bin:
        fam_fa = work_dir / "family_proteins.fa"
        with fam_fa.open("w", encoding="utf-8", newline="\n") as fh:
            for gid, seq in fam_proteins.items():
                fh.write(f">{gid}\n{seq}\n")
        msa_fa = work_dir / "family_mafft.fa"
        cmd_m = contract.mafft_command(mafft_bin, config.threads, fam_fa)
        commands.append(" ".join(cmd_m))
        mp = subprocess.run(cmd_m, capture_output=True, text=True)
        if mp.returncode != 0:
            raise RuntimeError(f"MAFFT failed: {mp.stderr[-400:]}")
        msa_fa.write_text(mp.stdout, encoding="utf-8", newline="\n")
        alignment = contract.alignment_record(fam_fa, msa_fa, cmd_m)
        aligned = _read_fasta_dict(msa_fa)
        tool_versions["msa"] = "mafft (native)"
        has_real_msa = True
    else:
        raise RuntimeError("MAFFT is required to align real proteins before UPGMA or Ka/Ks. Install MAFFT or use SSH.")

    nwk_str = build_upgma_newick(aligned)
    tool_versions["tree_method_executed"] = "upgma_local"
    (results_dir / "phylogeny.nwk").write_text(nwk_str + "\n", encoding="utf-8")
    motifs_meta, motifs_by_gene = discover_conserved_motifs(fam_proteins, n_motifs=8, motif_len=12)
    on_step("phylo", "completed", 70, f"Built phylogeny and discovered {len(motifs_meta)} conserved motifs")

    # Step 5: Duplications & Nei-Gojobori Ka/Ks
    if has_real_msa:
        on_step("synteny", "running", 76, "Classifying distance-based duplicates and computing Nei-Gojobori Ka/Ks")
        kaks_df = analyze_duplications_and_kaks(members_df, aligned, fam_cds)
        kaks_df.to_csv(results_dir / "kaks_pairs.tsv", sep="\t", index=False)
        on_step("synteny", "completed", 83, f"Analyzed {len(kaks_df)} paralogous pairs")
    else:
        kaks_df = pd.DataFrame(columns=kaks_cols)
        kaks_df.to_csv(results_dir / "kaks_pairs.tsv", sep="\t", index=False)
        on_step("synteny", "skipped", 83, "Skipped Ka/Ks (native MAFFT required for codon-aligned real mode)")

    # Step 6: Offline Promoter Cis-Element Scan (honors offline_cis_scan switch!)
    if config.offline_cis_scan:
        on_step("cis", "running", 88, f"Scanning {config.promoter_bp} bp promoters offline (20 plant cis-elements, in silico)")
        cis_summary_df, cis_hits_df = scan_plant_cis_elements(fam_promoters)
        cis_canon_df = deduplicate_cis_canonical_sites(cis_hits_df)
        cis_summary_df.to_csv(results_dir / "cis_elements_summary.tsv", sep="\t", index=False)
        cis_hits_df.to_csv(results_dir / "cis_elements_hits.tsv", sep="\t", index=False)
        cis_canon_df.to_csv(results_dir / "cis_elements_canonical_sites.tsv", sep="\t", index=False)
        on_step(
            "cis",
            "completed",
            93,
            f"Detected {len(cis_hits_df)} raw / {len(cis_canon_df)} canonical in silico cis-element sites",
        )
    else:
        pd.DataFrame(columns=cis_sum_cols).to_csv(results_dir / "cis_elements_summary.tsv", sep="\t", index=False)
        pd.DataFrame(columns=cis_hit_cols).to_csv(results_dir / "cis_elements_hits.tsv", sep="\t", index=False)
        pd.DataFrame(columns=cis_canon_cols).to_csv(results_dir / "cis_elements_canonical_sites.tsv", sep="\t", index=False)
        on_step("cis", "skipped", 93, "Skipped offline promoter cis-element scan (disabled by user)")

    # Save metadata bundle & reproducibility bundle
    (results_dir / "structure_metadata.json").write_text(
        json.dumps(
            {
                "chrom_lengths": extracted["chrom_lengths"],
                "structures": fam_structures,
                "domains": domains_by_gene,
                "motifs": motifs_by_gene,
                "motifs_meta": motifs_meta,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    bundle = ReproducibilityBundle(
        app_version=__version__,
        job_id=job_id,
        execution_mode=config.execution_mode,
        platform_info={"os": platform.platform(), "python": platform.python_version()},
        tool_versions=tool_versions,
        parameters={**config.model_dump(), **public_info, "is_demo": False, "alignment": alignment},
        commands=commands,
        citations=[
            f"PhytoFlow v{__version__} (MIT License) — One-Click Plant Gene Family & Transcriptomics Workbench",
            "Eddy SR (2011) Accelerated Profile HMM Searches (HMMER3). PLoS Comput Biol.",
            "Katoh & Standley (2013) MAFFT Multiple Sequence Alignment Software Version 7. Mol Biol Evol.",
            "Nei & Gojobori (1986) Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. Mol Biol Evol.",
        ],
    )
    repro_path = results_dir / "reproducibility_bundle.json"
    repro_path.write_text(bundle.model_dump_json(indent=2), encoding="utf-8")

    # Step 7: Publication Figures & Linked RNA-seq Report
    on_step("expr", "running", 96, "Rendering 4-in-1 structure, chromosome map, cis heatmap & linked expression report")
    rep = build_gene_family_report(
        results_dir=results_dir,
        job_name=config.job_name,
        job_id=job_id,
        family_prefix=config.family_prefix,
        linked_tpm_path=linked_tpm,
        linked_deg_path=linked_deg,
        linked_sample_groups=linked_sample_groups,
    )
    on_step("expr", "completed", 100, "All 5 gene family publication figures & HTML report ready")

    return {
        "outputs": {
            "family_members": str(results_dir / "family_members.tsv"),
            "physicochemical_table": str(results_dir / "physicochemical_table.tsv"),
            "phylogeny": str(results_dir / "phylogeny.nwk"),
            "kaks_pairs": str(results_dir / "kaks_pairs.tsv"),
            "cis_elements_summary": str(results_dir / "cis_elements_summary.tsv"),
            "cis_elements_canonical_sites": str(results_dir / "cis_elements_canonical_sites.tsv"),
            "report_html": rep["report_html"],
            "reproducibility_bundle": str(repro_path),
            **rep["plots"],
        },
        "summary_metrics": rep["summary_metrics"],
    }
