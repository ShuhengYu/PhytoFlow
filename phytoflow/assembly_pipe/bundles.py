"""Auditable offline recipes. Creation has no network, process or scheduler side effects."""
from __future__ import annotations

import hashlib
import io
import json
from typing import Literal
import zipfile

from pydantic import BaseModel, ConfigDict, Field, model_validator

from phytoflow import __version__
from phytoflow.comparative.tools import need


class Bundle(BaseModel):
    model_config = ConfigDict(strict=True, extra="forbid")
    scheduler: Literal["bash", "slurm"] = "bash"
    steps: list[Literal["yahs", "edta", "braker3", "eggnog_mapper"]] = Field(min_length=1, max_length=4)
    threads: int = Field(default=8, ge=1, le=256)
    memory_gib: int = Field(default=32, ge=1, le=4096)

    @model_validator(mode="after")
    def unique(self):
        need(len(set(self.steps)) == len(self.steps), "Duplicate recipe / 请勿重复选择任务")
        return self


RECIPES = {
    "yahs": dict(
        tools=["samtools", "yahs"], versions="samtools 1.x, YaHS 1.2.x",
        inputs=["contigs.fa", "hic.bam"], outputs=["yahs_scaffolds_final.fa", "yahs_scaffolds_final.agp"],
        note="Use deduplicated Hi-C alignments against these exact contigs. / 使用同一组装的已去重 Hi-C 比对结果。",
        mapping="FASTA → assembly, AGP → agp. Verify object names and lengths. / 核对名称与长度。",
        url="https://github.com/c-zhou/yahs",
        command="""cp -- "$inputs/contigs.fa" contigs.fa
samtools quickcheck -v "$inputs/hic.bam"
samtools faidx contigs.fa
yahs -o yahs contigs.fa "$inputs/hic.bam" """.strip()),
    "edta": dict(
        tools=["EDTA.pl"], versions="EDTA 2.x with its complete dependency set",
        inputs=["genome.fa"], outputs=["genome.fa.mod.EDTA.TEanno.gff3", "genome.fa.mod.EDTA.TEanno.sum"],
        note="Check sequence renaming by EDTA. / 检查 EDTA 对序列名的修改。",
        mapping="Check IDs, convert the verified GFF3 intervals to BED4 → repeats. / 恢复原序列名，1 基闭区间转换为 0 基半开 BED4 后导入重复区间。",
        url="https://github.com/oushujun/EDTA",
        command="""cp -- "$inputs/genome.fa" genome.fa
EDTA.pl --genome genome.fa --species others --anno 1 --threads "$threads" """.strip()),
    "braker3": dict(
        tools=["braker.pl", "samtools"], versions="BRAKER3, GeneMark-ETP, AUGUSTUS, samtools 1.x",
        inputs=["softmasked.fa", "rna.bam", "proteins.fa"], outputs=["models/braker.gff3", "models/braker.aa"],
        note="Provide a licensed GeneMark-ETP installation, writable private AUGUSTUS configuration and matched RNA evidence. / 自备合规许可、独立可写配置及匹配的 RNA 证据。",
        mapping="models/braker.gff3 → annotation, paired with softmasked.fa → assembly. / 使用同一软屏蔽组装与 GFF3。",
        url="https://github.com/Gaius-Augustus/BRAKER",
        command="""samtools quickcheck -v "$inputs/rna.bam"
braker.pl --genome="$inputs/softmasked.fa" --prot_seq="$inputs/proteins.fa" --bam="$inputs/rna.bam" --threads="$threads" --workingdir="$PWD/models" --gff3"""),
    "eggnog_mapper": dict(
        tools=["emapper.py", "diamond"], versions="eggNOG-mapper 2.1.x, compatible eggNOG DB and DIAMOND",
        inputs=["proteins.fa", "eggnog.db", "eggnog.taxa.db", "eggnog_proteins.dmnd"],
        outputs=["plant.emapper.annotations"],
        note="Stage the matching databases and gene-model proteins, respecting data terms. / 按许可备好匹配数据库和基因模型蛋白。",
        mapping="plant.emapper.annotations → functions after checking protein identifiers against annotation. / 先核对蛋白与注释标识对应关系。",
        url="https://github.com/eggnogdb/eggnog-mapper",
        command="""emapper.py -i "$inputs/proteins.fa" --itype proteins -m diamond --cpu "$threads" --data_dir "$db_dir" -o plant"""),
}

GUIDE = """PhytoFlow · Offline templates / 离线任务模板
Generated scripts only. No compute job was submitted or validated by generating this ZIP.
本包仅含脚本及清单。导出不会调用外部工具，也不会向计算节点提交任务。

1. Read manifest.json and the scripts. Verify each tool and database release, licenses,
   target genome, memory and disk space before using a compatible Linux compute node.
   No tools, databases, inputs or credentials are included. HTTPS links are references.
   先审阅脚本和清单，在合规的 Linux 节点上自行核对版本、许可、内存、磁盘和组装。
2. Extract to a new private folder. Run sha256sum --strict -c SHA256SUMS.
   Place data under inputs/<step>/ exactly as listed. Links are off by default. Keep a copy of your
   source checksums and environment versions. Each recipe runs independently.
   解压到独立目录并核对校验和。按清单准备各任务的 inputs/<任务名>/，默认禁用链接。
3. Start from the extracted root. Run bash run.sh for Bash, or sbatch run.sh for Slurm.
   PF_THREADS (1–256) and PF_MEMORY_GIB override Bash defaults. The memory value is an estimate,
   enforced only if your scheduler enforces its allocation. No scheduler auto-detection.
   在解压根目录手动启动。Bash 可覆盖线程数和预估内存，实际资源限制以集群配置为准。
4. Re-running resumes by step. Each completed step verifies inputs, commands, executable
   hashes and output checksums before it is skipped. Failed attempts stay in runs/.
   For changed inputs or software, start from a clean extraction. Run bash verify.sh
   after completion, then follow M1_MAPPING.tsv. Scientific validation remains separate.
   再次运行时按任务检查点续跑。失败记录保留。输入或软件变化请重新解压到新目录。
   完成后执行 bash verify.sh，再按 M1_MAPPING.tsv 核查和回导。文件校验不能代替科学复核。
5. PF_EGGNOG_DATA_DIR may point to a shared absolute database directory. Keep proteins.fa
   in inputs/eggnog_mapper/. PF_ALLOW_INPUT_SYMLINKS=1 permits links to readable nonempty
   regular input files. Output and job paths must never be links. Use immutable data.
   PF_EGGNOG_DATA_DIR 可指定共享库绝对目录。蛋白仍放在任务输入目录。显式允许输入文件
   链接时会记录实际路径。请勿对外分发包含本地路径的日志和检查点。
6. PF_INPUT_HASH_MODE defaults to full. quick records byte count, mtime in nanoseconds
   and SHA-256 of the first and last 1 MiB together (whole file up to 2 MiB). Changes
   in the middle can escape detection. Prefer full for final analyses. Keep the same
   mode, threads, paths and link settings for resume and verification. Scripts, tools
   and outputs always use full hashes. Use GNU coreutils, findutils, Bash 4+ and flock.
   quick 仅抽查大文件首尾，可能漏掉中间改动。最终分析建议用默认 full。续跑和核验使用
   相同设置。脚本、工具及输出始终全量校验。
"""

# No free-form strings from requests are inserted into a script.
COMMON = r'''set -Eeuo pipefail
umask 077
export LC_ALL=C
cd -P -- "$ROOT"
ROOT="$PWD"
# Verify the fixed member set as well as its contents, even in quick mode.
kit=(run.sh verify.sh README.txt M1_MAPPING.tsv manifest.json)
for f in SHA256SUMS "${kit[@]}"; do [[ -f $f && ! -L $f ]]; done
sha256sum -- "${kit[@]}" | cmp - SHA256SUMS
sha256sum --strict --check SHA256SUMS
threads=${SLURM_CPUS_PER_TASK-${PF_THREADS-@THREADS@}}
memory_gib=${PF_MEMORY_GIB-@RAM@}
allow_links=${PF_ALLOW_INPUT_SYMLINKS-0}
hash_mode=${PF_INPUT_HASH_MODE-full}
[[ $threads =~ ^[1-9][0-9]{0,2}$ && 10#$threads -le 256 ]] || exit 64
[[ $memory_gib =~ ^[1-9][0-9]{0,3}$ && 10#$memory_gib -le 4096 ]] || exit 64
[[ $allow_links == 0 || $allow_links == 1 ]] || exit 64
[[ $hash_mode == full || $hash_mode == quick ]] || exit 64
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
[[ ! -L runs && ! -L inputs && ! -L runs/.lock ]]
mkdir -p runs
[[ -d runs && ( ! -e runs/.lock || -f runs/.lock ) ]]
exec 9>>runs/.lock
flock -n 9 || { echo "Another run is active" >&2; exit 75; }
printf 'hash_mode=%s allow_input_symlinks=%s\n' "$hash_mode" "$allow_links"
fingerprint=
trap 'if [[ -n $fingerprint && -f $fingerprint && ! -L $fingerprint ]]; then rm -- "$fingerprint"; fi' EXIT

input_record() {
  local f=$1 path="$inputs/$1" resolved bytes stamp ns
  if [[ $step == eggnog_mapper && $f != proteins.fa ]]; then path="$db_dir/$f"; fi
  [[ $allow_links == 1 || ! -L $path ]] || { echo "Linked input $step/$f" >&2; return 1; }
  [[ -f $path && -s $path && -r $path ]] || { echo "Check $step/$f" >&2; return 1; }
  resolved=$(readlink -f -- "$path")
  [[ -f $resolved && -s $resolved && -r $resolved && ! -L $resolved && $path -ef $resolved ]]
  printf 'input=%s path=%q\n' "$f" "$resolved"
  if [[ $hash_mode == full ]]; then
    sha256sum -- "$resolved"
    return
  fi
  bytes=$(stat -Lc '%s' -- "$resolved")
  stamp=$(stat -Lc '%y' -- "$resolved")
  ns=$(date -d "$stamp" '+%s%N')
  printf 'bytes=%s mtime_ns=%s ' "$bytes" "$ns"
  if (( bytes <= 2097152 )); then
    printf 'full_sha256='
    sha256sum < "$resolved"
  else
    printf 'head_tail_sha256='
    { head -c 1048576 -- "$resolved" && tail -c 1048576 -- "$resolved"; } | sha256sum
  fi
}

inspect() {
  local f exe
  sha256sum manifest.json SHA256SUMS
  printf 'threads=%s memory_gib=%s\n' "$threads" "$memory_gib"
  printf 'hash_mode=%s allow_input_symlinks=%s\n' "$hash_mode" "$allow_links"
  if [[ $step == eggnog_mapper ]]; then printf 'db_dir=%q\n' "$db_dir"; fi
  for f in "${sources[@]}"; do input_record "$f"; done
  for exe in "${tools[@]}"; do
    type -P "$exe" >/dev/null || { echo "Missing $exe" >&2; return 1; }
    sha256sum -- "$(type -P "$exe")"
  done
}

check_targets() {
  local target linked
  linked=$(find . -type l -print -quit)
  [[ -z $linked ]] || { echo "Linked output or temporary file refused" >&2; return 1; }
  for target in "${targets[@]}"; do [[ -s $target && -f $target && ! -L $target ]]; done
}

process_step() {
  local inputs="$ROOT/inputs/$step" done_file="runs/$step.done" attempt db_dir marker
  [[ -d "$inputs" && ! -L "$inputs" && ! -L "$done_file" ]]
  if [[ $step == eggnog_mapper ]]; then
    db_dir=${PF_EGGNOG_DATA_DIR:-$inputs}
    [[ $db_dir == /* && -d $db_dir && ! -L $db_dir ]]
    db_dir=$(readlink -f -- "$db_dir")
  fi
  fingerprint=$(mktemp "runs/$step.check.XXXXXX")
  inspect > "$fingerprint"
  if [[ -e "$done_file" ]]; then
    [[ -s $done_file && -f $done_file ]]
    mapfile -t marker < "$done_file"
    [[ ${#marker[@]} == 3 && ${marker[1]} == "hash_mode=$hash_mode" ]] || {
      echo "Checkpoint hash mode changed or invalid" >&2; exit 65;
    }
    attempt=${marker[0]}
    [[ $attempt =~ ^runs/$step\.[A-Za-z0-9]{8}$ && -d $attempt && ! -L $attempt ]]
    (
      cd "$attempt"
      check_targets
      [[ -f inputs.sha256 && -f outputs.sha256 && -d tmp ]]
      [[ ${marker[2]} == "$(sha256sum inputs.sha256 outputs.sha256 | sha256sum)" ]]
      cmp "$ROOT/$fingerprint" inputs.sha256
      sha256sum --strict --check outputs.sha256
    )
    rm -- "$fingerprint"
    fingerprint=
    printf 'Verified %s\n' "$step"
    return
  fi
  [[ $mode == run ]] || { echo "Incomplete $step" >&2; exit 65; }
  attempt=$(mktemp -d "runs/$step.XXXXXXXX")
  mv -- "$fingerprint" "$attempt/inputs.sha256"
  fingerprint=
  (
    cd "$attempt"
    mkdir tmp
    export TMPDIR="$PWD/tmp" TMP="$PWD/tmp" TEMP="$PWD/tmp"
    set -C
    trap 'rc=$?; [[ ! -L exit-code.txt ]] && printf "%s\n" "$rc" > exit-code.txt' EXIT
    printf 'hash_mode=%s allow_input_symlinks=%s\n' "$hash_mode" "$allow_links"
    set -x
    execute_step
    set +x
    check_targets
    sha256sum -- "${targets[@]}" > outputs.sha256
    sha256sum --strict --check outputs.sha256
  ) > "$attempt/stdout.log" 2> "$attempt/stderr.log"
  [[ ! -L runs && ! -L $attempt && ! -L $done_file && ! -L $attempt/after.sha256 ]]
  (set -C; inspect > "$attempt/after.sha256")
  cmp "$attempt/inputs.sha256" "$attempt/after.sha256"
  marker=$(cd "$attempt" && sha256sum inputs.sha256 outputs.sha256 | sha256sum)
  (set -C; printf '%s\nhash_mode=%s\n%s\n' "$attempt" "$hash_mode" "$marker" > "$done_file")
}
'''

def _digest(data):
    return hashlib.sha256(data).hexdigest()


def generate(req):
    scheduler = req.scheduler == "slurm"
    header = "#!/usr/bin/env bash\n"
    if scheduler:
        header += f"#SBATCH --cpus-per-task={req.threads}\n#SBATCH --mem={req.memory_gib}G\n"
        header += '#SBATCH --job-name=plant-review\nROOT="${SLURM_SUBMIT_DIR:?Submit from the extracted folder}"\n'
    else:
        header += 'ROOT="$PWD"\n'
    # The verify script always uses the same resource defaults as the run script.
    scripts = {"run.sh": header + "mode=run\n",
               "verify.sh": '#!/usr/bin/env bash\nROOT="$PWD"\nmode=verify\n'}
    mapping = ["step\toutputs\tM1_transfer"]
    common = COMMON.replace("@THREADS@", str(req.threads)).replace("@RAM@", str(req.memory_gib))
    for name in req.steps:
        item = RECIPES[name]
        mapping.append("\t".join([name, ", ".join(item["outputs"]), item["mapping"]]))
        common += f"\nstep={name}\nsources=({' '.join(item['inputs'])})\n"
        common += f"targets=({' '.join(item['outputs'])})\ntools=({' '.join(item['tools'])})\n"
        common += "execute_step() {\n  " + item["command"].replace("\n", "\n  ") + "\n}\nprocess_step\n"
    files = {key: (prefix + common).encode() for key, prefix in scripts.items()}
    files["README.txt"] = GUIDE.encode()
    files["M1_MAPPING.tsv"] = ("\n".join(mapping) + "\n").encode()
    manifest = dict(format="phytoflow.assembly-bundle/1", version=__version__,
                    status="generated_only", submitted=False, scheduler=req.scheduler,
                    threads=req.threads, memory_gib=req.memory_gib, steps=req.steps,
                    requires=["bash", "coreutils", "findutils", "flock", "cmp"],
                    overrides={
                        "PF_THREADS": {"min":1, "max":256, "precedence":"SLURM_CPUS_PER_TASK first"},
                        "PF_MEMORY_GIB": {"min":1, "max":4096},
                        "PF_EGGNOG_DATA_DIR": {"default":"inputs/eggnog_mapper", "type":"absolute directory",
                                               "files":RECIPES["eggnog_mapper"]["inputs"][1:]},
                        "PF_ALLOW_INPUT_SYMLINKS": {"default":"0", "choices":["0","1"]},
                        "PF_INPUT_HASH_MODE": {"default":"full", "choices":["full","quick"],
                                               "quick":"bytes, mtime_ns, SHA256(head+tail 1 MiB), full at <=2 MiB"}
                    },
                    recipes={key: RECIPES[key] for key in req.steps},
                    sha256={k: _digest(v) for k, v in files.items()})
    files["manifest.json"] = (json.dumps(manifest, ensure_ascii=False, indent=2) + "\n").encode()
    files["SHA256SUMS"] = "".join(f"{_digest(data)}  {name}\n" for name, data in files.items()).encode()
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as package:
        for name, content in files.items():
            entry = zipfile.ZipInfo(name)
            entry.create_system = 3
            entry.external_attr = (0o100700 if name.endswith(".sh") else 0o100600) << 16
            package.writestr(entry, content, compress_type=zipfile.ZIP_DEFLATED)
    return buffer.getvalue()
