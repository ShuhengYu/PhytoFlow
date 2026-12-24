"""User-facing requests, immutable file receipts, and conservative admission estimates."""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from phytoflow.comparative.tools import need
from .inputs import FILE_ID, GIB, MAX_ASSEMBLY_BP, MAX_TRANSFER, check_manifest

JOB = re.compile(r"asm_[0-9a-f]{32}")


class Submission(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True, allow_inf_nan=False)
    task: Literal["asm_qc", "asm_hifi"]
    files: list[str] = Field(min_length=1, max_length=18)
    backend: Literal["ssh", "wsl", "native"]
    profile_id: str = Field(default="", max_length=150)
    bin_dirs: list[str] = Field(default_factory=list, max_length=6)
    lineage: str = Field(pattern=r"^[a-zA-Z][a-zA-Z0-9_]{0,80}_odb[0-9]{1,3}(\.[0-9]{1,3})?$")
    threads: int = Field(default=2, ge=1, le=8)
    seed: int = Field(default=731, ge=1, le=2147483647)
    liftoff: bool = False
    min_coverage: float = Field(default=0.5, ge=0, le=1)
    min_identity: float = Field(default=0.5, ge=0, le=1)
    expected_bp: int | None = Field(default=None, ge=1, le=10**12)
    ploidy: int = Field(default=2, ge=1, le=64)
    purge_level: int = Field(default=3, ge=0, le=3)

    @model_validator(mode="after")
    def compatible(self):
        need(all(FILE_ID.fullmatch(k) for k in self.files) and len(set(self.files)) == len(self.files),
             "Check unique input IDs / 请检查文件标识")
        need((self.backend == "ssh") == bool(self.profile_id),
             "Only SSH takes a saved profile / SSH 需选择已保存配置，其他方式不使用配置")
        for d in self.bin_dirs:
            path = PurePosixPath(d)
            need(re.fullmatch(r"/[A-Za-z0-9_.+@/-]{1,700}", d) and path.as_posix() == d
                 and not d.startswith("//") and ".." not in path.parts and path.name == "bin",
                 "Use an absolute Linux bin directory without spaces / 需要无空格的 Linux bin 绝对目录")
        need(self.task != "asm_hifi" or self.expected_bp is not None,
             "Supply an expected haploid size (bp) / 请填写预计单倍体大小（bp）")
        return self


@dataclass(frozen=True)
class Staged:
    key: str
    role: str
    path: Path
    suffix: str
    size: int
    digest: str
    stats: dict
    lengths: dict

    def receipt(self):
        return dict(file_id=self.key, role=self.role, bytes=self.size, sha256=self.digest, **self.stats)


def plan(req, selected):
    """Issue controlled file names. Neither original names nor session capabilities travel."""
    raw = "role\tfile_id\tbytes\tsha256\n" + "".join(
        f"{f.role}\t{f.key}\t{f.size}\t{f.digest}\n" for f in selected)
    check_manifest(raw)
    roles = {f.role: f for f in selected}
    need(("reads" in roles) == (req.task == "asm_hifi"), "Choose matching inputs / 读段或组装与任务不符")
    need(("reference" in roles) == req.liftoff,
         "Choose Liftoff and supply both reference inputs / 选择迁移时需同时提供参考序列与 GFF3")
    if req.liftoff:
        lengths = roles["reference"].lengths
        for seq, end in roles["annotation"].lengths.items():
            need(end <= lengths.get(seq, 0),
                 f"GFF3 outside reference / GFF3 序列名或坐标超出参考范围 {seq}")
    by_name = {(f"reads_{i:02d}" if f.role == "reads" else f.role) + f.suffix: f
               for i, f in enumerate(selected)}
    total_bytes = sum(f.size for f in selected)
    reads_bp = sum(f.stats.get("bases", 0) for f in selected if f.role == "reads")
    estimate = req.expected_bp if req.task == "asm_hifi" else roles["assembly"].stats["bases"]
    reference_bp = roles["reference"].stats["bases"] if req.liftoff else 0
    # Admission hints, not hardware guarantees. Genome structure changes actual peaks.
    memory = 2 * GIB + 12 * estimate + 5 * reads_bp + 6 * reference_bp
    disk = 2 * GIB + total_bytes * 3 + 9 * (estimate + reference_bp) + 4 * reads_bp
    budget = dict(memory_bytes=memory, disk_bytes=disk, upload_bytes=total_bytes, assembly_bp=estimate,
                  reads_bp=reads_bp, input_coverage=reads_bp / estimate if reads_bp else None)
    blockers = []
    if total_bytes > MAX_TRANSFER:
        blockers.append("Combined inputs exceed 1,020 MiB / 输入合计超过 1,020 MiB")
    if max(estimate, reference_bp) > MAX_ASSEMBLY_BP or req.ploidy > 2:
        blockers.append("Only small haploid/diploid inputs up to 500 Mb / 仅直接运行不超过 500 Mb 的单倍体或二倍体")
    if req.task == "asm_hifi" and req.ploidy == 1 and req.purge_level:
        blockers.append("For haploids set purge level to 0 / 单倍体请关闭重复清理")
    params = req.model_dump(exclude={"files", "profile_id"})
    params.update(resources=budget, inputs={k:dict(role=f.role, sha256=f.digest, bytes=f.size)
                                            for k, f in by_name.items()})
    return params, by_name, blockers
