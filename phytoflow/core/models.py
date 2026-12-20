"""Core Pydantic data contracts for PhytoFlow plugins, pre-flight validation, jobs, and reproducibility."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any, Dict, List, Literal, Optional

from pydantic import BaseModel, Field, model_validator


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


# ---------------------------------------------------------------------------
# Plugin SDK v1 Schema
# ---------------------------------------------------------------------------


class PluginField(BaseModel):
    key: str
    label: str
    label_zh: str
    type: Literal[
        "file",
        "directory",
        "text",
        "number",
        "select",
        "boolean",
        "sample_sheet",
        "textarea",
    ]
    required: bool = False
    default: Any = None
    options: Optional[List[str]] = None
    help: str = ""
    help_zh: str = ""
    section: str = "inputs"


class PluginStepSpec(BaseModel):
    id: str
    name: str
    name_zh: str
    description: str = ""


class PluginManifest(BaseModel):
    schema_version: str = "1.0"
    id: str
    name: str
    name_zh: str
    version: str
    category: Literal["transcriptomics", "gene_family", "comparative", "multiomics", "custom"]
    status: Literal["ready", "beta", "planned"] = "ready"
    summary: str
    summary_zh: str
    supported_modes: List[Literal["local", "remote_ssh"]] = Field(default_factory=lambda: ["local", "remote_ssh"])
    entry_script: Optional[str] = None
    inputs: List[PluginField] = Field(default_factory=list)
    parameters: List[PluginField] = Field(default_factory=list)
    steps: List[PluginStepSpec] = Field(default_factory=list)
    outputs: List[str] = Field(default_factory=list)


# ---------------------------------------------------------------------------
# Plant Pre-flight Validator Schema
# ---------------------------------------------------------------------------


class CheckItem(BaseModel):
    code: str
    severity: Literal["pass", "warn", "error"]
    title: str
    title_zh: str
    detail: str
    suggestion: str = ""


class SampleEntry(BaseModel):
    sample: str
    condition: str
    fastq_1: str = ""
    fastq_2: str = ""
    layout: Literal["PE", "SE", "MATRIX"] = "PE"


class PreflightRequest(BaseModel):
    mode: Literal["local", "remote_ssh"] = "local"
    upload_local_inputs: bool = False
    control_group: str = ""
    treatment_group: str = ""
    input_type: Literal["fastq", "matrix", "demo", "public"] = "fastq"
    fastq_dir: str = ""
    genome_fasta: str = ""
    annotation_gff: str = ""
    counts_matrix: str = ""
    unit: Literal["counts"] | None = None
    sample_sheet: str = ""
    annotation_table: str = ""
    threads: int = Field(default=4, ge=1, le=64)
    auto_clean_gff: bool = True
    server_profile_id: Optional[str] = None


class PreflightReport(BaseModel):
    ok: bool
    summary: str
    summary_zh: str
    checks: List[CheckItem] = Field(default_factory=list)
    detected_samples: List[SampleEntry] = Field(default_factory=list)
    genome_stats: Dict[str, Any] = Field(default_factory=dict)
    gff_stats: Dict[str, Any] = Field(default_factory=dict)
    recommended_engine: Literal["kallisto", "salmon", "hisat2_featurecounts", "matrix_only", "demo_kmer"] = "salmon"


# ---------------------------------------------------------------------------
# Job Configuration, State Machine & Reproducibility Bundle
# ---------------------------------------------------------------------------


class JobConfig(BaseModel):
    @model_validator(mode="before")
    @classmethod
    def local_defaults(cls, values):
        if isinstance(values, dict) and values.get("execution_mode", "local") == "local":
            return {"aligner": "kallisto", "de_method": "py_nb", "tree_method": "upgma_local", **values}
        return values

    def validate_methods(self):
        if self.input_type == "demo":
            raise RuntimeError("Archived synthetic jobs are read-only. Choose public or supply inputs. / 旧合成任务仅可回看，请选择公开案例或导入文件。")
        if self.input_type == "public" and self.execution_mode != "local":
            raise RuntimeError("The bundled public study runs locally / 内置公开案例仅在本机运行")
        if self.input_type == "public":
            if self.plugin_id == "plant-gene-family" and self.evalue != 1e-5:
                raise RuntimeError("The stored TCP profile uses 1e-5 / TCP 案例使用固定的已验证阈值")
            if self.plugin_id == "plant-rnaseq" and (self.control_group,self.treatment_group)!=("Control","Treatment"):
                raise RuntimeError("The reference study uses fixed groups / 内置叶片数据按固定分组运行")
        if self.plugin_id == "plant-gene-family":
            if self.input_type == "matrix":
                raise RuntimeError("Gene-family analysis requires reference files or a local public study.")
            if self.execution_mode == "local" and (self.tree_method != "upgma_local" or self.seed_protein_fasta):
                raise RuntimeError("Local family analysis supports HMM and UPGMA only. Use SSH for seed filtering or ML trees.")
        if self.plugin_id == "plant-rnaseq":
            if self.input_type == "fastq" and not self.auto_clean_gff:
                raise RuntimeError("Transcript extraction requires GFF normalization.")
            if self.execution_mode == "local":
                if self.de_method != "py_nb":
                    raise RuntimeError("Local RNA-seq supports Python moderated t only. Use SSH for DESeq2 or edgeR.")
                if self.input_type == "fastq" and self.aligner != "kallisto":
                    raise RuntimeError("Local FASTQ analysis requires Kallisto. Use SSH for Salmon or HISAT2.")


    job_name: str = Field(..., min_length=1, max_length=120)
    plugin_id: str = "plant-rnaseq"
    execution_mode: Literal["local", "remote_ssh"] = "local"
    input_type: Literal["fastq", "matrix", "demo", "public"] = "fastq"
    server_profile_id: Optional[str] = None
    # File paths (local paths in local mode; remote paths or auto-uploaded local paths in remote mode)
    fastq_dir: str = ""
    genome_fasta: str = ""
    annotation_gff: str = ""
    counts_matrix: str = ""
    unit: Literal["counts"] | None = None
    sample_sheet: str = ""
    annotation_table: str = ""
    # Pipeline parameters
    aligner: Literal["salmon", "hisat2_featurecounts", "kallisto"] = "salmon"
    de_method: Literal["deseq2", "edger", "py_nb"] = "deseq2"
    control_group: str = "Control"
    treatment_group: str = "Treatment"
    log2fc_threshold: float = Field(default=1.0, ge=0.0, le=10.0)
    padj_threshold: float = Field(default=0.05, gt=0.0, le=1.0)
    threads: int = Field(default=4, ge=1, le=32)
    auto_clean_gff: bool = True
    upload_local_inputs: bool = False
    resume: bool = True
    language: Literal["zh", "en", "bilingual"] = "bilingual"
    # M2: One-Click Plant Gene Family parameters (optional; ignored by plant-rnaseq)
    hmm_profile: str = ""
    seed_protein_fasta: str = ""
    family_prefix: str = "AtWRKY"
    evalue: float = Field(default=1e-5, gt=0.0, le=1.0)
    promoter_bp: int = Field(default=2000, ge=200, le=5000)
    tree_method: Literal["fasttree", "iqtree", "upgma_local"] = "fasttree"
    offline_cis_scan: bool = True
    linked_rnaseq_job_id: str = ""
    linked_tpm_matrix: str = ""
    linked_deg_results: str = ""
    linked_sample_groups_json: str = ""


class StepProgress(BaseModel):
    id: str
    name: str
    status: Literal["pending", "running", "completed", "skipped", "failed"] = "pending"
    started_at: Optional[str] = None
    finished_at: Optional[str] = None
    message: str = ""


class JobState(BaseModel):
    job_id: str
    config: JobConfig
    status: Literal["queued", "running", "completed", "failed", "cancelled"] = "queued"
    created_at: str = Field(default_factory=utc_now_iso)
    updated_at: str = Field(default_factory=utc_now_iso)
    progress_pct: int = Field(default=0, ge=0, le=100)
    current_step: str = ""
    steps: List[StepProgress] = Field(default_factory=list)
    local_work_dir: str = ""
    remote_work_dir: str = ""
    remote_pid: Optional[int] = None
    report_html: str = ""
    reproducibility_json: str = ""
    outputs: Dict[str, str] = Field(default_factory=dict)
    summary_metrics: Dict[str, Any] = Field(default_factory=dict)
    error: str = ""


class PlotCustomizeRequest(BaseModel):
    log2fc_threshold: float = Field(default=1.0, ge=0.0, le=10.0)
    padj_threshold: float = Field(default=0.05, gt=0.0, le=1.0)
    palette: Literal["nature", "viridis", "plant_green", "contrast"] = "nature"
    highlight_genes: List[str] = Field(default_factory=list)
    top_n_heatmap: int = Field(default=30, ge=5, le=100)
    top_n_enrich: int = Field(default=15, ge=5, le=40)


class ReproducibilityBundle(BaseModel):
    schema_version: str = "1.0"
    app_name: str = "PhytoFlow"
    app_version: str = "0.1.0"
    job_id: str
    generated_at: str = Field(default_factory=utc_now_iso)
    execution_mode: str
    platform_info: Dict[str, str] = Field(default_factory=dict)
    tool_versions: Dict[str, str] = Field(default_factory=dict)
    input_checksums: Dict[str, str] = Field(default_factory=dict)
    parameters: Dict[str, Any] = Field(default_factory=dict)
    commands: List[str] = Field(default_factory=list)
    citations: List[str] = Field(default_factory=list)
