"""Secure Remote Linux SSH/SCP Runner (No root, No Docker required).

Design invariants:
- Uses native OpenSSH (`ssh`, `scp`) on Windows/macOS/Linux; honors ~/.ssh/config aliases.
- Every remote argument and path is strictly quoted with `shlex.quote`.
- All uploaded scripts and JSON configs are LF-normalized (no Windows CRLF breakage on Linux).
- Detached execution via `setsid nohup ... < /dev/null` so closing laptop never kills remote jobs.
- Built-in shared-server CPU load guardrail to protect multi-user lab servers.
"""

from __future__ import annotations

import io
import json
import os
import posixpath
import re
import shlex
import subprocess
import tarfile
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from phytoflow.config import ServerProfile
from phytoflow.core.worker_contract import result_hashes


def _ssh_base_cmd(profile: ServerProfile, connect_timeout: int = 8) -> List[str]:
    cmd = [
        "ssh",
        "-o",
        f"ConnectTimeout={connect_timeout}",
        "-o",
        "BatchMode=yes",
        "-o",
        "StrictHostKeyChecking=yes",
    ]
    if profile.ssh_alias:
        cmd.append(profile.ssh_alias)
    else:
        if profile.port != 22:
            cmd.extend(["-p", str(profile.port)])
        if profile.identity_file:
            cmd.extend(["-i", profile.identity_file, "-o", "IdentitiesOnly=yes"])
        cmd.append(f"{profile.user}@{profile.host}")
    return cmd


def _scp_target(profile: ServerProfile, remote_path: str) -> Tuple[List[str], str]:
    cmd = [
        "scp",
        "-o",
        "ConnectTimeout=10",
        "-o",
        "BatchMode=yes",
        "-o",
        "StrictHostKeyChecking=yes",
    ]
    if profile.ssh_alias:
        return cmd, f"{profile.ssh_alias}:{remote_path}"
    if profile.port != 22:
        cmd.extend(["-P", str(profile.port)])
    if profile.identity_file:
        cmd.extend(["-i", profile.identity_file, "-o", "IdentitiesOnly=yes"])
    return cmd, f"{profile.user}@{profile.host}:{remote_path}"


def run_ssh_command(profile: ServerProfile, remote_cmd: str, timeout: int = 60, retries: int = 3) -> Tuple[int, str, str]:
    """Execute a command over SSH with transient timeout retry and return (returncode, stdout, stderr)."""
    import time

    cmd = _ssh_base_cmd(profile, connect_timeout=15) + [remote_cmd]
    last_exc: Optional[Exception] = None
    for attempt in range(1, max(1, retries) + 1):
        try:
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=timeout,
            )
            return proc.returncode, proc.stdout, proc.stderr
        except subprocess.TimeoutExpired as exc:
            last_exc = exc
            if attempt < retries:
                time.sleep(3.0 * attempt)
    assert last_exc is not None
    raise last_exc


def upload_text_lf(profile: ServerProfile, content: str, remote_path: str) -> None:
    """Upload text content normalized to Unix LF line endings via SCP."""
    lf_content = content.replace("\r\n", "\n").replace("\r", "\n")
    remote_dir = posixpath.dirname(remote_path)
    rc, _out, err = run_ssh_command(profile, f"mkdir -p {shlex.quote(remote_dir)}", timeout=20)
    if rc != 0:
        raise RuntimeError(f"Failed to create remote dir {remote_dir}: {err}")

    with tempfile.NamedTemporaryFile("w", encoding="utf-8", newline="\n", delete=False) as tmp:
        tmp.write(lf_content)
        tmp_path = Path(tmp.name)
    try:
        base_cmd, target = _scp_target(profile, remote_path)
        proc = subprocess.run(
            base_cmd + [str(tmp_path), target],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=60,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"SCP upload failed to {remote_path}: {proc.stderr}")
    finally:
        tmp_path.unlink(missing_ok=True)


def upload_path(profile: ServerProfile, local_path: Path, remote_path: str, recursive: bool = False) -> None:
    """Upload a local file or directory safely (atomic swap on recursive replace; never deletes before SCP succeeds)."""
    clean_remote = remote_path.rstrip("/")
    if not clean_remote or clean_remote in ("/", "."):
        raise ValueError(f"Refusing unsafe remote upload path: {remote_path!r}")
    parent_dir = posixpath.dirname(clean_remote) or "."
    if recursive:
        staging = f"{clean_remote}.staging_{os.getpid()}"
        run_ssh_command(
            profile,
            f"mkdir -p {shlex.quote(parent_dir)} && rm -rf {shlex.quote(staging)}",
            timeout=30,
        )
        base_cmd, target = _scp_target(profile, staging)
        base_cmd.append("-r")
        proc = subprocess.run(
            base_cmd + [str(local_path), target],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=600,
        )
        if proc.returncode != 0:
            run_ssh_command(profile, f"rm -rf {shlex.quote(staging)}", timeout=20)
            raise RuntimeError(f"SCP upload failed ({local_path} -> {remote_path}): {proc.stderr}")
        rc, _o, err = run_ssh_command(
            profile,
            f"rm -rf {shlex.quote(clean_remote)} && mv {shlex.quote(staging)} {shlex.quote(clean_remote)}",
            timeout=30,
        )
        if rc != 0:
            raise RuntimeError(f"Failed to finalize atomic remote swap to {clean_remote}: {err}")
        return

    run_ssh_command(profile, f"mkdir -p {shlex.quote(parent_dir)}", timeout=30)
    base_cmd, target = _scp_target(profile, clean_remote)
    proc = subprocess.run(
        base_cmd + [str(local_path), target],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=600,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"SCP upload failed ({local_path} -> {remote_path}): {proc.stderr}")


def download_directory(profile: ServerProfile, remote_dir: str, local_dir: Path) -> None:
    """Pull lightweight results directory from remote server back to local desktop workspace."""
    local_dir.mkdir(parents=True, exist_ok=True)
    clean_remote = remote_dir.rstrip("/")
    leaf_name = posixpath.basename(clean_remote)
    if not leaf_name or leaf_name in (".", "..", "/"):
        raise ValueError(f"Refusing unsafe remote_dir for download_directory: {remote_dir!r}")
    resolved_local = local_dir.resolve()
    target_sub = (resolved_local / leaf_name).resolve()
    if target_sub.parent != resolved_local:
        raise ValueError(f"Resolved download target {target_sub} is not a strict child of {resolved_local}")
    if (resolved_local / leaf_name).is_symlink() or target_sub.name != leaf_name:
        raise ValueError("Unexpected download target")
    base_cmd, target = _scp_target(profile, clean_remote)
    with tempfile.TemporaryDirectory(dir=resolved_local, prefix=".incoming-") as tmp:
        proc = subprocess.run(base_cmd + ["-r", target, tmp], capture_output=True, text=True,
                              encoding="utf-8", errors="replace", timeout=300)
        incoming = Path(tmp) / leaf_name
        if proc.returncode or not incoming.is_dir() or incoming.is_symlink() or not any(incoming.iterdir()):
            raise RuntimeError(f"Incomplete SCP download of {remote_dir}: {proc.stderr}")
        if leaf_name == "results":
            bundle = json.loads((incoming / "reproducibility_bundle.json").read_text(encoding="utf-8"))
            manifest = incoming / "transfer_manifest.json"
            # Older jobs predate transfer checksums. Patch upgrades must retain this check.
            version = re.match(r"^v?(\d+)\.(\d+)\.(\d+)", str(bundle.get("app_version", "")))
            requires_manifest = version and tuple(map(int, version.groups())) >= (0, 5, 1)
            if manifest.exists() or requires_manifest:
                if not manifest.is_file() or result_hashes(incoming) != json.loads(manifest.read_text(encoding="utf-8")):
                    raise RuntimeError("Result manifest mismatch. Previous local results were preserved.")
        backup = Path(tmp) / ".previous"
        if target_sub.exists():
            target_sub.rename(backup)
        try:
            incoming.rename(target_sub)
        except OSError:
            if backup.exists():
                backup.rename(target_sub)
            raise


def compute_safe_threads(requested: int, profile: ServerProfile, cpu_count: int, load_1m: float) -> int:
    """Enforce shared-server thread guardrails so lab servers are never saturated."""
    capped = min(max(1, requested), profile.max_threads)
    if cpu_count > 0 and load_1m >= cpu_count * profile.load_guard_ratio:
        return min(capped, 4)
    return capped


def probe_server(profile: ServerProfile) -> Dict[str, Any]:
    """Inspect remote Linux server specs, load, storage, and isolated Conda bioinformatics tools."""
    conda_base_js = json.dumps(profile.conda_base)
    rna_bin_js = json.dumps(posixpath.join(profile.conda_base, "envs", profile.rna_env, "bin"))
    r_bin_js = json.dumps(posixpath.join(profile.conda_base, "envs", profile.r_env, "bin"))
    gf_bin_js = json.dumps(posixpath.join(profile.conda_base, "envs", profile.gf_env, "bin"))
    r_env_js = json.dumps(profile.r_env)
    work_root_js = json.dumps(profile.remote_work_root)

    probe_script = f"""
python3 - <<'PY'
import json, os, shutil, socket
from pathlib import Path

conda_base = os.path.expanduser({conda_base_js})
rna_bin = os.path.expanduser({rna_bin_js})
r_bin = os.path.expanduser({r_bin_js})
gf_bin = os.path.expanduser({gf_bin_js})
work_root = os.path.expanduser({work_root_js})
Path(work_root).mkdir(parents=True, exist_ok=True)

cpus = os.cpu_count() or 1
load1, load5, load15 = os.getloadavg()
mem_total_gb = mem_avail_gb = 0.0
try:
    info = {{}}
    for line in Path('/proc/meminfo').read_text().splitlines():
        k, v = line.split(':', 1)
        info[k.strip()] = int(v.strip().split()[0])
    mem_total_gb = round(info.get('MemTotal', 0) / 1024 / 1024, 1)
    mem_avail_gb = round(info.get('MemAvailable', 0) / 1024 / 1024, 1)
except Exception:
    pass

disk = shutil.disk_usage(work_root)
tools = {{}}
for t in ['fastp', 'hisat2', 'salmon', 'samtools', 'featureCounts', 'seqkit']:
    p = Path(rna_bin) / t
    tools[t] = str(p) if p.exists() else (shutil.which(t) or '')
for t in ['hmmsearch', 'blastp', 'mafft', 'FastTree', 'iqtree3']:
    p = Path(gf_bin) / t
    tools[t] = str(p) if p.exists() else (shutil.which(t) or '')
rscript = Path(r_bin) / 'Rscript'
tools['Rscript'] = str(rscript) if rscript.exists() else (shutil.which('Rscript') or '')

r_lib = Path(conda_base) / 'envs' / {r_env_js} / 'lib' / 'R' / 'library'
r_pkgs = {{p: (r_lib / p).exists() for p in ['DESeq2', 'edgeR', 'limma', 'ggplot2', 'pheatmap']}}

print(json.dumps({{
    'hostname': socket.gethostname(),
    'cpus': cpus,
    'load_1m': round(load1, 2),
    'load_5m': round(load5, 2),
    'mem_total_gb': mem_total_gb,
    'mem_avail_gb': mem_avail_gb,
    'disk_free_gb': round(disk.free / 1024**3, 1),
    'rna_env_exists': Path(rna_bin).exists(),
    'r_env_exists': Path(r_bin).exists(),
    'gf_env_exists': Path(gf_bin).exists(),
    'tools': tools,
    'r_packages': r_pkgs,
}}))
PY
"""
    rc, out, err = run_ssh_command(profile, probe_script, timeout=25)
    if rc != 0:
        return {"ok": False, "error": err.strip() or out.strip() or f"SSH exited with code {rc}"}
    try:
        data = json.loads(out.strip().splitlines()[-1])
        data["ok"] = True
        data["safe_recommended_threads"] = compute_safe_threads(
            profile.max_threads, profile, data.get("cpus", 1), data.get("load_1m", 0.0)
        )
        return data
    except Exception as exc:
        return {"ok": False, "error": f"Failed to parse remote probe output: {exc}", "raw": out}


def upload_bundle(
    profile: ServerProfile,
    remote_root_dir: str,
    text_files: Optional[Dict[str, str]] = None,
    local_paths: Optional[Dict[str, Path]] = None,
    timeout: int = 180,
) -> None:
    """Stage multiple LF-normalized text files and local files/directories in ONE single SSH tar stream.

    Avoids triggering sshd MaxStartups rate limits on busy multi-user university/HPC servers.
    """
    with tempfile.TemporaryFile() as buf:
        with tarfile.open(fileobj=buf, mode="w:gz") as tf:
            for rel_path, content in (text_files or {}).items():
                data = content.replace("\r\n", "\n").replace("\r", "\n").encode("utf-8")
                info = tarfile.TarInfo(name=rel_path.lstrip("/"))
                info.size = len(data)
                info.mode = 0o644
                tf.addfile(info, io.BytesIO(data))
            for rel_path, local_p in (local_paths or {}).items():
                arc = rel_path.lstrip("/")
                if local_p.is_dir():
                    for child in sorted(local_p.rglob("*")):
                        if child.is_file():
                            sub_rel = child.relative_to(local_p).as_posix()
                            tf.add(child, arcname=f"{arc}/{sub_rel}")
                elif local_p.is_file():
                    tf.add(local_p, arcname=arc)

        remote_cmd = f"mkdir -p {shlex.quote(remote_root_dir)} && tar -xzf - -C {shlex.quote(remote_root_dir)}"
        cmd = _ssh_base_cmd(profile, connect_timeout=15) + [remote_cmd]
        import time

        last_exc: Optional[Exception] = None
        for attempt in range(1, 3):
            try:
                buf.seek(0)
                proc = subprocess.run(cmd, stdin=buf, capture_output=True, timeout=timeout)
                if proc.returncode != 0:
                    err = proc.stderr.decode("utf-8", errors="replace")
                    raise RuntimeError(f"SSH tar bundle staging failed to {remote_root_dir}: {err}")
                return
            except subprocess.TimeoutExpired as exc:
                last_exc = exc
                if attempt < 2:
                    time.sleep(4.0)
        assert last_exc is not None
        raise last_exc


def read_remote_pid(profile: ServerProfile, remote_job_dir: str) -> int:
    path = shlex.quote(posixpath.join(remote_job_dir, "runner.pid"))
    rc, out, _ = run_ssh_command(profile, f"cat {path}", timeout=15, retries=1)
    if rc or not out.strip().isdigit() or int(out.strip()) <= 1:
        raise RuntimeError("No confirmed remote worker PID. Check the server job directory.")
    return int(out.strip())


def launch_detached_remote_pipeline(
    profile: ServerProfile,
    remote_job_dir: str,
    remote_script_path: str,
    remote_config_path: str,
) -> int:
    """Launch remote Python orchestrator detached via setsid/nohup and return remote PID."""
    rna_python = posixpath.join(profile.conda_base, "envs", profile.rna_env, "bin", "python3")
    log_path = posixpath.join(remote_job_dir, "runner.log")
    pid_path = posixpath.join(remote_job_dir, "runner.pid")
    launch_mark = posixpath.join(remote_job_dir, ".launched")

    cmd = (
        f"mkdir -p {shlex.quote(remote_job_dir)} || exit 1; "
        f"if ! mkdir {shlex.quote(launch_mark)} 2>/dev/null; then "
        f"cat {shlex.quote(pid_path)}; exit $?; fi; "
        f"PYBIN={shlex.quote(rna_python)}; "
        f"[ -x \"$PYBIN\" ] || PYBIN=$(command -v python3); "
        f"setsid nohup \"$PYBIN\" -u {shlex.quote(remote_script_path)} "
        f"--config {shlex.quote(remote_config_path)} "
        f"> {shlex.quote(log_path)} 2>&1 < /dev/null & "
        f"PID=$!; echo $PID > {shlex.quote(pid_path)}; echo $PID"
    )
    try:
        rc, out, err = run_ssh_command(profile, cmd, timeout=60, retries=1)
    except subprocess.TimeoutExpired:
        return read_remote_pid(profile, remote_job_dir)
    if rc != 0:
        raise RuntimeError(f"Failed to launch remote job: {err}")
    pid_str = out.strip().splitlines()[-1].strip() if out.strip() else ""
    if not pid_str.isdigit() or int(pid_str) <= 1:
        return read_remote_pid(profile, remote_job_dir)
    return int(pid_str)


def poll_remote_job(profile: ServerProfile, remote_job_dir: str, pid: Optional[int]) -> Dict[str, Any]:
    """Read remote_state.json, last 80 log lines, and check PID liveness (resilient to transient SSH timeouts)."""
    state_path = shlex.quote(posixpath.join(remote_job_dir, "remote_state.json"))
    log_path = shlex.quote(posixpath.join(remote_job_dir, "runner.log"))
    pid_check = f"kill -0 {int(pid)} 2>/dev/null && echo ALIVE || echo DEAD" if pid else "echo UNKNOWN"

    script = (
        f"printf '__PID__\\n'; {pid_check}; "
        f"printf '\\n__STATE__\\n'; [ -f {state_path} ] && cat {state_path} || printf '{{}}'; "
        f"printf '\\n__LOG__\\n'; [ -f {log_path} ] && tail -n 80 {log_path} || true"
    )
    try:
        rc, out, err = run_ssh_command(profile, script, timeout=45)
    except subprocess.TimeoutExpired:
        return {"ok": False, "error": "Transient SSH poll timeout (remote job unaffected; will retry)"}
    except Exception as exc:
        return {"ok": False, "error": f"Transient SSH poll error: {exc}"}
    if rc != 0:
        return {"ok": False, "error": err.strip() or f"SSH exit {rc}"}

    sections = {"pid": "", "state": "", "log": ""}
    current = None
    for line in out.splitlines():
        if line == "__PID__":
            current = "pid"
        elif line == "__STATE__":
            current = "state"
        elif line == "__LOG__":
            current = "log"
        elif current:
            sections[current] += line + "\n"

    try:
        state_obj = json.loads(sections["state"].strip() or "{}")
    except json.JSONDecodeError:
        state_obj = {}

    return {
        "ok": True,
        "alive": sections["pid"].strip() == "ALIVE",
        "state": state_obj,
        "log_tail": sections["log"],
    }


def cancel_remote_job(profile: ServerProfile, pid: int) -> bool:
    """Gracefully terminate a detached remote job process group (returns True only if signal succeeded)."""
    if int(pid) <= 1:
        return False
    rc, _, _ = run_ssh_command(
        profile, f"(kill -TERM -{int(pid)} 2>/dev/null || kill -TERM {int(pid)} 2>/dev/null) || exit 1; "
                 f"for n in 1 2 3 4 5; do kill -0 -{int(pid)} 2>/dev/null || exit 0; sleep 1; done; exit 1", retries=1
    )
    return rc == 0
