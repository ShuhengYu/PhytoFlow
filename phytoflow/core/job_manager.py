"""Unified Local & Remote SSH Job Manager with checkpointing, live logs, and interactive re-plotting."""

from __future__ import annotations

import json
import posixpath
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from phytoflow import __version__
from phytoflow.config import ProfileStore, ServerProfile, get_app_data_dir, get_bundle_root
from phytoflow.core.gf_report_builder import build_gene_family_report
from phytoflow.core.local_engine import (
    generate_synthetic_brassicaceae_demo,
    run_hypergeometric_enrichment,
    run_local_rnaseq_job,
)
from phytoflow.core.local_gf_engine import run_local_gene_family_job
from phytoflow.core.models import (
    JobConfig,
    JobState,
    PlotCustomizeRequest,
    StepProgress,
    utc_now_iso,
)
from phytoflow.core.plugins import PluginRegistry
from phytoflow.core.remote_ssh import (
    cancel_remote_job,
    compute_safe_threads,
    download_directory,
    launch_detached_remote_pipeline,
    poll_remote_job,
    probe_server,
    upload_bundle,
)
from phytoflow.core.report_builder import build_all_plots_and_report


class JobManager:
    """Manages local and remote bioinformatics jobs with persistent JSON state."""

    def __init__(
        self,
        data_dir: Optional[Path] = None,
        profile_store: Optional[ProfileStore] = None,
        plugin_registry: Optional[PluginRegistry] = None,
    ) -> None:
        self.data_dir = data_dir or get_app_data_dir()
        self.jobs_root = self.data_dir / "jobs"
        self.jobs_root.mkdir(parents=True, exist_ok=True)
        self.profile_store = profile_store or ProfileStore(self.data_dir)
        self.plugin_registry = plugin_registry or PluginRegistry()
        self._lock = threading.Lock()
        self._executor = ThreadPoolExecutor(max_workers=2, thread_name_prefix="phytoflow-job")
        self._jobs: Dict[str, JobState] = {}
        self._cancel_flags: Dict[str, threading.Event] = {}
        self._load_existing_jobs()

    def _load_existing_jobs(self) -> None:
        for state_file in sorted(self.jobs_root.glob("*/job_state.json")):
            try:
                state = JobState.model_validate_json(state_file.read_text(encoding="utf-8"))
                self._jobs[state.job_id] = state
            except Exception:
                continue

    def _save_state(self, state: JobState) -> None:
        state.updated_at = utc_now_iso()
        job_dir = Path(state.local_work_dir)
        job_dir.mkdir(parents=True, exist_ok=True)
        (job_dir / "job_state.json").write_text(state.model_dump_json(indent=2), encoding="utf-8")

    def _append_log(self, job_id: str, line: str) -> None:
        state = self._jobs.get(job_id)
        if not state:
            return
        log_path = Path(state.local_work_dir) / "job.log"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        stamp = utc_now_iso()
        with log_path.open("a", encoding="utf-8", newline="\n") as fh:
            fh.write(f"[{stamp}] {line}\n")

    def get_logs(self, job_id: str, tail_lines: int = 200) -> str:
        state = self._jobs.get(job_id)
        if not state:
            return ""
        log_path = Path(state.local_work_dir) / "job.log"
        if not log_path.exists():
            return ""
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
        return "\n".join(lines[-tail_lines:])

    def list_jobs(self) -> List[JobState]:
        with self._lock:
            return sorted(self._jobs.values(), key=lambda j: j.created_at, reverse=True)

    def get_job(self, job_id: str) -> Optional[JobState]:
        with self._lock:
            return self._jobs.get(job_id)

    def submit_job(self, config: JobConfig) -> JobState:
        job_id = f"pf_{time.strftime('%Y%m%d_%H%M%S')}_{uuid.uuid4().hex[:6]}"
        local_dir = self.jobs_root / job_id
        local_dir.mkdir(parents=True, exist_ok=True)

        manifest = self.plugin_registry.get(config.plugin_id)
        steps = [
            StepProgress(id=s.id, name=s.name)
            for s in (manifest.steps if manifest else [])
        ] or [
            StepProgress(id="preflight", name="Plant Pre-flight & GFF3 Clean"),
            StepProgress(id="qc", name="FASTQ Quality Control"),
            StepProgress(id="quant", name="Alignment & Quantification"),
            StepProgress(id="de", name="Differential Expression"),
            StepProgress(id="enrich", name="GO / KEGG Functional Enrichment"),
            StepProgress(id="report", name="Interactive Plots & HTML Report"),
        ]

        state = JobState(
            job_id=job_id,
            config=config,
            status="queued",
            steps=steps,
            local_work_dir=str(local_dir),
        )
        with self._lock:
            self._jobs[job_id] = state
            self._cancel_flags[job_id] = threading.Event()
            self._save_state(state)

        self._append_log(job_id, f"Job '{config.job_name}' queued ({config.execution_mode} / {config.input_type}).")
        self._executor.submit(self._run_job, job_id)
        return state

    def cancel_job(self, job_id: str) -> Optional[JobState]:
        with self._lock:
            state = self._jobs.get(job_id)
            if not state:
                return None
            ev = self._cancel_flags.get(job_id)
            if ev:
                ev.set()
            if state.config.execution_mode == "remote_ssh" and state.remote_pid and state.config.server_profile_id:
                profile = self.profile_store.get(state.config.server_profile_id)
                if profile:
                    cancel_remote_job(profile, state.remote_pid)
            if state.status in ("queued", "running"):
                state.status = "cancelled"
                self._save_state(state)
                self._append_log(job_id, "Job cancelled by user.")
            return state

    def _update_step(self, job_id: str, step_id: str, status: str, pct: int, message: str) -> None:
        changed = False
        with self._lock:
            state = self._jobs[job_id]
            if pct > state.progress_pct or state.current_step != step_id:
                state.progress_pct = max(state.progress_pct, pct)
                state.current_step = step_id
                changed = True
            now = utc_now_iso()
            for st in state.steps:
                if st.id == step_id:
                    if st.status != status or st.message != message:
                        changed = True
                        st.status = status  # type: ignore[assignment]
                        st.message = message
                        if status == "running" and not st.started_at:
                            st.started_at = now
                        if status in ("completed", "failed", "skipped"):
                            st.finished_at = now
                    break
            if changed:
                self._save_state(state)
        if changed:
            self._append_log(job_id, f"[{step_id}] ({status}, {pct}%) {message}")

    def _resolve_linked_rnaseq(self, config: JobConfig) -> tuple[Optional[Path], Optional[Path], Dict[str, str]]:
        """Resolve expression matrix, DEG results & sample groups from a linked completed RNA-seq job or explicit paths."""
        tpm_p: Optional[Path] = Path(config.linked_tpm_matrix) if config.linked_tpm_matrix else None
        deg_p: Optional[Path] = Path(config.linked_deg_results) if config.linked_deg_results else None
        groups: Dict[str, str] = {}
        if config.linked_sample_groups_json and Path(config.linked_sample_groups_json).exists():
            groups = json.loads(Path(config.linked_sample_groups_json).read_text(encoding="utf-8"))
        if config.linked_rnaseq_job_id:
            linked = self.get_job(config.linked_rnaseq_job_id)
            if linked and linked.status == "completed":
                rdir = Path(linked.local_work_dir) / "results"
                if (rdir / "tpm_matrix.tsv").exists():
                    tpm_p = rdir / "tpm_matrix.tsv"
                elif (rdir / "cpm_matrix.tsv").exists():
                    tpm_p = rdir / "cpm_matrix.tsv"
                if (rdir / "deg_results.tsv").exists():
                    deg_p = rdir / "deg_results.tsv"
                if (rdir / "sample_groups.json").exists():
                    groups = json.loads((rdir / "sample_groups.json").read_text(encoding="utf-8"))
        return tpm_p, deg_p, groups

    def _validate_execution_plan(self, config: JobConfig) -> None:
        """Fail early on unsupported (plugin, execution_mode, input_type, aligner, de_method) combinations."""
        if not self.plugin_registry.get(config.plugin_id):
            raise RuntimeError(f"Unregistered plugin_id '{config.plugin_id}'.")
        if config.execution_mode == "remote_ssh":
            if config.plugin_id == "plant-rnaseq":
                if config.input_type in ("fastq", "demo") and config.aligner not in ("salmon", "hisat2_featurecounts"):
                    raise RuntimeError(
                        f"Remote SSH RNA-seq supports 'salmon' or 'hisat2_featurecounts', not '{config.aligner}'."
                    )
                if config.de_method not in ("deseq2", "edger"):
                    raise RuntimeError(
                        f"Remote SSH R differential expression supports 'deseq2' or 'edger', not '{config.de_method}'."
                    )
            elif config.plugin_id == "plant-gene-family":
                if config.tree_method not in ("fasttree", "iqtree"):
                    raise RuntimeError(
                        f"Remote SSH Gene Family supports 'fasttree' or 'iqtree', not '{config.tree_method}'."
                    )

    def _run_job(self, job_id: str) -> None:
        with self._lock:
            state = self._jobs[job_id]
            if state.status == "cancelled":
                return
            state.status = "running"
            self._save_state(state)
            config = state.config
            local_dir = Path(state.local_work_dir)

        try:
            self._validate_execution_plan(config)
            if config.execution_mode == "local":
                if config.plugin_id == "plant-gene-family":
                    tpm_p, deg_p, sgroups = self._resolve_linked_rnaseq(config)
                    res = run_local_gene_family_job(
                        job_id=job_id,
                        config=config,
                        work_dir=local_dir,
                        log=lambda m: self._append_log(job_id, m),
                        on_step=lambda sid, st, pct, msg: self._update_step(job_id, sid, st, pct, msg),
                        linked_tpm=tpm_p,
                        linked_deg=deg_p,
                        linked_sample_groups=sgroups,
                    )
                else:
                    res = run_local_rnaseq_job(
                        job_id=job_id,
                        config=config,
                        work_dir=local_dir,
                        log=lambda m: self._append_log(job_id, m),
                        on_step=lambda sid, st, pct, msg: self._update_step(job_id, sid, st, pct, msg),
                    )
                with self._lock:
                    state = self._jobs[job_id]
                    state.status = "completed"
                    state.progress_pct = 100
                    state.outputs = res["outputs"]  # type: ignore[assignment]
                    state.report_html = str(res["outputs"].get("report_html", ""))  # type: ignore[union-attr]
                    state.reproducibility_json = str(res["outputs"].get("reproducibility_bundle", ""))  # type: ignore[union-attr]
                    state.summary_metrics = res["summary_metrics"]  # type: ignore[assignment]
                    self._save_state(state)
            else:
                if config.plugin_id == "plant-gene-family":
                    self._run_remote_gene_family_job(job_id, config, local_dir)
                else:
                    self._run_remote_job(job_id, config, local_dir)
        except Exception as exc:
            self._append_log(job_id, f"ERROR: {exc}")
            with self._lock:
                state = self._jobs[job_id]
                if state.status != "cancelled":
                    state.status = "failed"
                    state.error = str(exc)
                    for st in state.steps:
                        if st.status == "running":
                            st.status = "failed"
                            st.message = str(exc)
                            st.finished_at = utc_now_iso()
                    self._save_state(state)

    def _run_remote_job(self, job_id: str, config: JobConfig, local_dir: Path) -> None:
        if not config.server_profile_id:
            raise RuntimeError("Remote SSH mode requires a configured server_profile_id.")
        profile = self.profile_store.get(config.server_profile_id)
        if not profile:
            raise RuntimeError(f"Server profile '{config.server_profile_id}' not found.")

        self._update_step(job_id, "preflight", "running", 5, f"Probing remote server {profile.name}...")
        probe = probe_server(profile)
        if not probe.get("ok"):
            raise RuntimeError(f"Cannot reach remote server {profile.host}: {probe.get('error')}")

        safe_threads = compute_safe_threads(
            config.threads, profile, int(probe.get("cpus", 1)), float(probe.get("load_1m", 0.0))
        )
        self._append_log(
            job_id,
            f"Remote server {probe['hostname']} connected (CPUs={probe['cpus']}, load1m={probe['load_1m']}, "
            f"availRAM={probe['mem_avail_gb']}GB, freeDisk={probe['disk_free_gb']}GB). "
            f"Thread guardrail set to {safe_threads} threads.",
        )

        remote_job_dir = posixpath.join(profile.remote_work_root, job_id)
        with self._lock:
            self._jobs[job_id].remote_work_dir = remote_job_dir
            self._save_state(self._jobs[job_id])

        # Stage scripts, inputs & job_config in ONE single SSH tar stream (fast & HPC MaxStartups-safe)
        plugin_dir = self.plugin_registry.get_plugin_dir(config.plugin_id) or (
            get_bundle_root() / "plugins" / "plant-rnaseq"
        )
        runner_script = plugin_dir / "scripts" / "run_rnaseq_remote.py"
        r_script = plugin_dir / "scripts" / "run_deseq2_enrich.R"
        remote_runner_path = posixpath.join(remote_job_dir, "run_rnaseq_remote.py")
        remote_r_path = posixpath.join(remote_job_dir, "run_deseq2_enrich.R")

        staged_texts: Dict[str, str] = {
            "run_rnaseq_remote.py": runner_script.read_text(encoding="utf-8"),
            "run_deseq2_enrich.R": r_script.read_text(encoding="utf-8"),
        }
        staged_files: Dict[str, Path] = {}

        remote_inputs: Dict[str, str] = {
            "fastq_dir": config.fastq_dir,
            "genome_fasta": config.genome_fasta,
            "annotation_gff": config.annotation_gff,
            "counts_matrix": config.counts_matrix,
            "sample_sheet": config.sample_sheet,
            "annotation_table": config.annotation_table,
        }

        if config.input_type == "demo":
            self._append_log(job_id, "Generating Brassicaceae synthetic mini dataset and staging to remote server...")
            demo = generate_synthetic_brassicaceae_demo(local_dir / "demo_data")
            remote_demo_dir = posixpath.join(remote_job_dir, "inputs")
            staged_files["inputs/fastq"] = Path(demo["fastq_dir"])
            for key, fname in [
                ("genome_fasta", "brassicaceae_mini.fa"),
                ("annotation_gff", "brassicaceae_mini.gff3"),
                ("annotation_table", "plant_go_kegg.tsv"),
            ]:
                staged_files[f"inputs/{fname}"] = Path(demo[key])
                remote_inputs[key] = posixpath.join(remote_demo_dir, fname)
            ss_df = pd.read_csv(demo["sample_sheet"])
            ss_df["fastq_1"] = ss_df["fastq_1"].map(lambda p: posixpath.join(remote_demo_dir, "fastq", Path(p).name))
            ss_df["fastq_2"] = ss_df["fastq_2"].map(lambda p: posixpath.join(remote_demo_dir, "fastq", Path(p).name))
            staged_texts["inputs/sample_sheet.csv"] = ss_df.to_csv(index=False)
            remote_inputs["fastq_dir"] = posixpath.join(remote_demo_dir, "fastq")
            remote_inputs["sample_sheet"] = posixpath.join(remote_demo_dir, "sample_sheet.csv")
        elif config.upload_local_inputs:
            remote_in = posixpath.join(remote_job_dir, "inputs")
            if config.fastq_dir and Path(config.fastq_dir).exists():
                staged_files["inputs/fastq"] = Path(config.fastq_dir)
                remote_inputs["fastq_dir"] = posixpath.join(remote_in, "fastq")
            for key in ("genome_fasta", "annotation_gff", "counts_matrix", "sample_sheet", "annotation_table"):
                val = getattr(config, key)
                if val and Path(val).exists():
                    fname = Path(val).name
                    staged_files[f"inputs/{fname}"] = Path(val)
                    remote_inputs[key] = posixpath.join(remote_in, fname)

        remote_cfg = {
            "job_id": job_id,
            "job_name": config.job_name,
            "app_version": __version__,
            "work_dir": remote_job_dir,
            "conda_base": profile.conda_base,
            "rna_env": profile.rna_env,
            "r_env": profile.r_env,
            "input_type": "fastq" if config.input_type == "demo" else config.input_type,
            "aligner": config.aligner,
            "de_method": config.de_method,
            "control_group": config.control_group,
            "treatment_group": config.treatment_group,
            "log2fc_threshold": config.log2fc_threshold,
            "padj_threshold": config.padj_threshold,
            "threads": safe_threads,
            "auto_clean_gff": config.auto_clean_gff,
            "resume": config.resume,
            "r_script_path": remote_r_path,
            **remote_inputs,
        }
        remote_cfg_path = posixpath.join(remote_job_dir, "job_config.json")
        staged_texts["job_config.json"] = json.dumps(remote_cfg, indent=2, ensure_ascii=False)
        upload_bundle(profile, remote_job_dir, text_files=staged_texts, local_paths=staged_files)

        # Launch detached remote worker
        pid = launch_detached_remote_pipeline(profile, remote_job_dir, remote_runner_path, remote_cfg_path)
        with self._lock:
            self._jobs[job_id].remote_pid = pid
            self._save_state(self._jobs[job_id])
        self._append_log(job_id, f"Launched detached remote pipeline (PID={pid}) at {remote_job_dir}")

        # Poll remote state until completion or failure (8s cadence avoids sshd MaxStartups on busy HPCs)
        self._poll_and_finalize_remote(job_id, config, profile, local_dir, remote_job_dir, pid)

    def reattach_remote_job(self, job_id: str) -> JobState:
        """Re-attach to a detached remote job (e.g., after laptop sleep or transient disconnect)."""
        with self._lock:
            state = self._jobs.get(job_id)
            if not state:
                raise RuntimeError(f"Job '{job_id}' not found.")
            if state.config.execution_mode != "remote_ssh" or not state.remote_work_dir:
                raise RuntimeError(f"Job '{job_id}' is not a remote SSH job.")
            state.status = "running"
            state.error = ""
            self._cancel_flags[job_id] = threading.Event()
            self._save_state(state)
            config = state.config
            local_dir = Path(state.local_work_dir)
            remote_job_dir = state.remote_work_dir
            pid = state.remote_pid
        profile = self.profile_store.get(config.server_profile_id or "")
        if not profile:
            raise RuntimeError(f"Server profile '{config.server_profile_id}' not found.")
        self._append_log(job_id, f"Re-attaching to detached remote job (PID={pid}) at {remote_job_dir}")

        def _worker() -> None:
            try:
                self._poll_and_finalize_remote(job_id, config, profile, local_dir, remote_job_dir, pid)
            except Exception as exc:
                self._append_log(job_id, f"ERROR: {exc}")
                with self._lock:
                    st = self._jobs[job_id]
                    if st.status != "cancelled":
                        st.status = "failed"
                        st.error = str(exc)
                        self._save_state(st)

        self._executor.submit(_worker)
        return state

    def _poll_and_finalize_remote(
        self,
        job_id: str,
        config: JobConfig,
        profile: ServerProfile,
        local_dir: Path,
        remote_job_dir: str,
        pid: Optional[int],
    ) -> None:
        last_log_tail = ""
        consecutive_poll_errors = 0
        cancel_ev = self._cancel_flags.setdefault(job_id, threading.Event())
        while True:
            if cancel_ev.is_set():
                if pid:
                    cancel_remote_job(profile, pid)
                return
            time.sleep(8.0)
            poll = poll_remote_job(profile, remote_job_dir, pid)
            if not poll.get("ok"):
                consecutive_poll_errors += 1
                self._append_log(job_id, f"[poll retry {consecutive_poll_errors}/15] {poll.get('error')}")
                if consecutive_poll_errors >= 15:
                    raise RuntimeError(f"Lost SSH connectivity after 15 consecutive retries: {poll.get('error')}")
                continue
            consecutive_poll_errors = 0

            log_tail = poll.get("log_tail", "")
            if log_tail and log_tail != last_log_tail:
                prev_lines = set(last_log_tail.splitlines())
                new_lines = [ln for ln in log_tail.splitlines() if ln and ln not in prev_lines]
                for ln in new_lines[-15:]:
                    self._append_log(job_id, f"[remote] {ln}")
                last_log_tail = log_tail

            rstate = poll.get("state", {})
            for sid, sinfo in (rstate.get("steps") or {}).items():
                self._update_step(
                    job_id,
                    sid,
                    sinfo.get("status", "running"),
                    int(rstate.get("progress_pct", 25)),
                    sinfo.get("message", ""),
                )

            r_status = rstate.get("status")
            if r_status == "completed":
                break
            if r_status == "failed":
                raise RuntimeError(rstate.get("error", "Remote pipeline reported failure."))
            if not poll.get("alive") and r_status not in ("completed",):
                raise RuntimeError(f"Remote process PID={pid} terminated unexpectedly. Check job log.")

        # Pull lightweight results/ back to local desktop workspace & build publication plots + HTML report
        final_step = "expr" if config.plugin_id == "plant-gene-family" else "report"
        self._update_step(job_id, final_step, "running", 93, "Pulling compact results from server & building interactive report")
        remote_results_dir = posixpath.join(remote_job_dir, "results")
        download_directory(profile, remote_results_dir, local_dir)
        local_results_dir = local_dir / "results"
        if not local_results_dir.exists():
            raise RuntimeError(f"Expected downloaded results directory missing: {local_results_dir}")

        repro_path = local_results_dir / "reproducibility_bundle.json"

        if config.plugin_id == "plant-gene-family":
            tpm_p, deg_p, sgroups = self._resolve_linked_rnaseq(config)
            rep = build_gene_family_report(
                results_dir=local_results_dir,
                job_name=config.job_name,
                job_id=job_id,
                family_prefix=config.family_prefix,
                linked_tpm_path=tpm_p,
                linked_deg_path=deg_p,
                linked_sample_groups=sgroups,
            )
            self._update_step(job_id, "expr", "completed", 100, "Remote gene family synced and all 5 figures ready")
            with self._lock:
                state = self._jobs[job_id]
                state.status = "completed"
                state.progress_pct = 100
                state.outputs = {
                    "family_members": str(local_results_dir / "family_members.tsv"),
                    "physicochemical_table": str(local_results_dir / "physicochemical_table.tsv"),
                    "phylogeny": str(local_results_dir / "phylogeny.nwk"),
                    "kaks_pairs": str(local_results_dir / "kaks_pairs.tsv"),
                    "cis_elements_summary": str(local_results_dir / "cis_elements_summary.tsv"),
                    "report_html": rep["report_html"],
                    "reproducibility_bundle": str(repro_path),
                    **rep["plots"],
                }
                state.report_html = rep["report_html"]
                state.reproducibility_json = str(repro_path)
                state.summary_metrics = rep["summary_metrics"]
                self._save_state(state)
            return

        sg_path = local_results_dir / "sample_groups.json"
        sample_groups = json.loads(sg_path.read_text(encoding="utf-8")) if sg_path.exists() else {}
        qc_path = local_results_dir / "qc_summary.json"
        qc_summary = json.loads(qc_path.read_text(encoding="utf-8")) if qc_path.exists() else {}
        repro_bundle = json.loads(repro_path.read_text(encoding="utf-8")) if repro_path.exists() else {}

        report_info = build_all_plots_and_report(
            results_dir=local_results_dir,
            job_name=config.job_name,
            job_id=job_id,
            sample_groups=sample_groups,
            control_group=config.control_group,
            treatment_group=config.treatment_group,
            log2fc_threshold=config.log2fc_threshold,
            padj_threshold=config.padj_threshold,
            qc_summary=qc_summary,
            repro_bundle=repro_bundle,
        )

        counts_df = pd.read_csv(local_results_dir / "counts_matrix.tsv", sep="\t")
        enrich_path = local_results_dir / "enrichment_results.tsv"
        enrich_df = pd.read_csv(enrich_path, sep="\t") if enrich_path.exists() else pd.DataFrame()

        expr_key = "tpm_matrix" if (local_results_dir / "tpm_matrix.tsv").exists() else "cpm_matrix"
        expr_path = local_results_dir / (f"{expr_key}.tsv")
        self._update_step(job_id, "report", "completed", 100, "Remote analysis synced and interactive HTML report ready")
        with self._lock:
            state = self._jobs[job_id]
            state.status = "completed"
            state.progress_pct = 100
            state.outputs = {
                "counts_matrix": str(local_results_dir / "counts_matrix.tsv"),
                expr_key: str(expr_path),
                "deg_results": str(local_results_dir / "deg_results.tsv"),
                "enrichment_results": str(enrich_path),
                "report_html": report_info["report_html"],
                "reproducibility_bundle": str(repro_path),
                **report_info["plots"],
            }
            state.report_html = report_info["report_html"]
            state.reproducibility_json = str(repro_path)
            state.summary_metrics = {
                "total_genes": int(len(counts_df)),
                "num_samples": int(len(counts_df.columns) - 1),
                "up_genes": int(report_info["counts"]["up"]),
                "down_genes": int(report_info["counts"]["down"]),
                "enriched_terms_fdr05": int((enrich_df["padj"] < 0.05).sum()) if not enrich_df.empty else 0,
            }
            self._save_state(state)

    def _run_remote_gene_family_job(self, job_id: str, config: JobConfig, local_dir: Path) -> None:
        if not config.server_profile_id:
            raise RuntimeError("Remote SSH mode requires a configured server_profile_id.")
        profile = self.profile_store.get(config.server_profile_id)
        if not profile:
            raise RuntimeError(f"Server profile '{config.server_profile_id}' not found.")

        self._update_step(job_id, "extract", "running", 5, f"Probing remote server {profile.name}...")
        probe = probe_server(profile)
        if not probe.get("ok"):
            raise RuntimeError(f"Cannot reach remote server {profile.host}: {probe.get('error')}")

        safe_threads = compute_safe_threads(
            config.threads, profile, int(probe.get("cpus", 1)), float(probe.get("load_1m", 0.0))
        )
        remote_job_dir = posixpath.join(profile.remote_work_root, job_id)
        with self._lock:
            self._jobs[job_id].remote_work_dir = remote_job_dir
            self._save_state(self._jobs[job_id])

        plugin_dir = self.plugin_registry.get_plugin_dir("plant-gene-family") or (
            get_bundle_root() / "plugins" / "plant-gene-family"
        )
        runner_script = plugin_dir / "scripts" / "run_genefamily_remote.py"
        remote_runner_path = posixpath.join(remote_job_dir, "run_genefamily_remote.py")
        staged_texts: Dict[str, str] = {"run_genefamily_remote.py": runner_script.read_text(encoding="utf-8")}
        staged_files: Dict[str, Path] = {}

        remote_inputs = {
            "genome_fasta": config.genome_fasta,
            "annotation_gff": config.annotation_gff,
            "hmm_profile": config.hmm_profile,
            "seed_protein_fasta": config.seed_protein_fasta,
        }
        if config.upload_local_inputs:
            remote_in = posixpath.join(remote_job_dir, "inputs")
            for k in ("genome_fasta", "annotation_gff", "hmm_profile", "seed_protein_fasta"):
                v = getattr(config, k)
                if v and Path(v).exists():
                    fn = Path(v).name
                    staged_files[f"inputs/{fn}"] = Path(v)
                    remote_inputs[k] = posixpath.join(remote_in, fn)

        remote_cfg = {
            "job_id": job_id,
            "job_name": config.job_name,
            "app_version": __version__,
            "work_dir": remote_job_dir,
            "conda_base": profile.conda_base,
            "gf_env": profile.gf_env,
            "family_prefix": config.family_prefix,
            "evalue": config.evalue,
            "promoter_bp": config.promoter_bp,
            "tree_method": config.tree_method,
            "offline_cis_scan": config.offline_cis_scan,
            "threads": safe_threads,
            **remote_inputs,
        }
        remote_cfg_path = posixpath.join(remote_job_dir, "job_config.json")
        staged_texts["job_config.json"] = json.dumps(remote_cfg, indent=2, ensure_ascii=False)
        upload_bundle(profile, remote_job_dir, text_files=staged_texts, local_paths=staged_files)

        pid = launch_detached_remote_pipeline(profile, remote_job_dir, remote_runner_path, remote_cfg_path)
        with self._lock:
            self._jobs[job_id].remote_pid = pid
            self._save_state(self._jobs[job_id])
        self._append_log(job_id, f"Launched detached remote gene family pipeline (PID={pid}) at {remote_job_dir}")
        self._poll_and_finalize_remote(job_id, config, profile, local_dir, remote_job_dir, pid)

    def replot_job(self, job_id: str, req: PlotCustomizeRequest) -> Dict[str, object]:
        """Interactive Plot Studio: regenerate vector figures & HTML report without re-running upstream alignment."""
        state = self.get_job(job_id)
        if not state or state.status != "completed":
            raise RuntimeError("Job must be completed before customizing plots.")
        results_dir = Path(state.local_work_dir) / "results"
        sg_path = results_dir / "sample_groups.json"
        sample_groups = json.loads(sg_path.read_text(encoding="utf-8")) if sg_path.exists() else {}
        repro_path = results_dir / "reproducibility_bundle.json"
        repro_bundle = json.loads(repro_path.read_text(encoding="utf-8")) if repro_path.exists() else {}

        # If statistical thresholds changed, synchronize GO/KEGG enrichment when local annotation table is available
        thresh_changed = (
            abs(req.log2fc_threshold - state.config.log2fc_threshold) > 1e-9
            or abs(req.padj_threshold - state.config.padj_threshold) > 1e-9
        )
        annot_str = (
            (repro_bundle.get("parameters") or {}).get("annotation_table_resolved")
            or state.config.annotation_table
            or ""
        )
        if thresh_changed and annot_str and Path(annot_str).exists() and (results_dir / "deg_results.tsv").exists():
            deg_df = pd.read_csv(results_dir / "deg_results.tsv", sep="\t")
            deg_df["padj"] = pd.to_numeric(deg_df["padj"], errors="coerce")
            deg_df["log2FoldChange"] = pd.to_numeric(deg_df["log2FoldChange"], errors="coerce")
            valid = deg_df["padj"].notna() & deg_df["log2FoldChange"].notna()
            sig_mask = valid & (deg_df["padj"] < req.padj_threshold) & (
                (deg_df["log2FoldChange"].abs() > 0.0)
                if req.log2fc_threshold == 0.0
                else (deg_df["log2FoldChange"].abs() >= req.log2fc_threshold)
            )
            sig_genes = deg_df.loc[sig_mask, "gene_id"].astype(str).tolist()
            new_enrich = run_hypergeometric_enrichment(
                deg_genes=sig_genes,
                background_genes=deg_df["gene_id"].astype(str).tolist(),
                annotation_table=Path(annot_str),
            )
            new_enrich.to_csv(results_dir / "enrichment_results.tsv", sep="\t", index=False)

        info = build_all_plots_and_report(
            results_dir=results_dir,
            job_name=state.config.job_name,
            job_id=job_id,
            sample_groups=sample_groups,
            control_group=state.config.control_group,
            treatment_group=state.config.treatment_group,
            log2fc_threshold=req.log2fc_threshold,
            padj_threshold=req.padj_threshold,
            palette=req.palette,
            highlight_genes=req.highlight_genes,
            top_n_heatmap=req.top_n_heatmap,
            top_n_enrich=req.top_n_enrich,
            repro_bundle=repro_bundle,
        )
        enrich_path = results_dir / "enrichment_results.tsv"
        enrich_df = pd.read_csv(enrich_path, sep="\t") if enrich_path.exists() else pd.DataFrame()
        with self._lock:
            state.summary_metrics["up_genes"] = int(info["counts"]["up"])
            state.summary_metrics["down_genes"] = int(info["counts"]["down"])
            state.summary_metrics["enriched_terms_fdr05"] = (
                int((pd.to_numeric(enrich_df["padj"], errors="coerce") < 0.05).sum()) if not enrich_df.empty else 0
            )
            self._save_state(state)
        return info
