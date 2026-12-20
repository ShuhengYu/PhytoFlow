"""Preview and atomically attach independently verified WGDI Ks extensions.

Only the new pairs.ks and sample.json slots cross this boundary. The original
study remains usable on cancellation and every failure. No input script runs.
"""

from __future__ import annotations

from dataclasses import dataclass

from phytoflow.core.archive_data import digest, json_object

from .density import Sample
from .report import restore
from .study import Source, Study
from .text import MAX_TOTAL, check
from .wgdi import pair_values


@dataclass(frozen=True)
class Extension:
    name: str
    estimates: Source
    selection: Source


def _previous(spec, old, replacement):
    if not spec.ks:
        return 0
    check(spec.ks_sample, f"{spec.name} 已有独立 Ks，不能覆盖 / Existing Ks has no sample manifest.")
    a = json_object(old.sources[spec.ks_sample].data)
    b = json_object(replacement.selection.data)
    check(
        not a.get("inputs") or a["inputs"] == b.get("inputs"),
        f"{spec.name} FASTA 文件摘要不同 / FASTA digests differ.",
    )
    check(
        a["selected"].items() <= b["selected"].items(),
        f"{spec.name} 新范围不含原抽样 / Selection is not a superset.",
    )
    prev, _ = pair_values(old.sources[spec.ks].data, spec.method, spec.left == spec.right)
    new, _ = pair_values(replacement.estimates.data, spec.method, spec.left == spec.right)
    check(prev.items() <= new.items(), f"{spec.name} 已有 Ks 估计不同 / Previously recorded Ks differs.")
    return len(a["selected"])


def preview(s, raw, *, progress=None):
    old = s.study
    check(not old.demo, "模拟项目不能整合外部补算 / Open a research project first.")
    incoming = restore(raw, family_only=True, progress=progress).study
    slots = {p.name: p for p in old.project.pairs}
    runs = [r for r in old.receipts if r.engine == "wgdi" and not r.outputs.get("ks")]
    pending = []
    result = dict(sha256=digest(raw), updates=[], events=[], unchanged=[])
    for p in incoming.project.pairs:
        pair = incoming.pairs[p.name]
        if not pair.extension:
            continue
        candidates = [slots[r.comparison] for r in runs if r.job_sha256 == pair.extension["archive"]]
        candidates = [k for k in candidates if (k.left, k.right, k.method) == (p.left, p.right, p.method)]
        check(len(candidates) == 1, f"{p.name} 找不到对应的唯一结构任务 / Expected one matching structural run.")
        target = candidates[0]
        for field in ("blocks", "lens1", "lens2"):
            before = getattr(target, field)
            after = getattr(p, field)
            check(
                before and after and old.sources[before].data == incoming.sources[after].data,
                f"{target.name} 区块或长度表不同 / Original blocks and both lens files must match.",
            )
        item = Extension(target.name, incoming.sources[p.ks], incoming.sources[p.ks_sample])
        count = _previous(target, old, item)
        if count == len(pair.sampled):
            result["unchanged"].append(target.name)
            continue
        check(not any(x.name == target.name for x in pending), "Repeated Ks extension.")
        pending.append(item)
        sample = Sample(pair, s.view, s.out)
        result["updates"].append(
            dict(
                name=item.name,
                before=count,
                after=len(pair.sampled),
                blocks=len(pair.blocks),
                method=pair.method,
                valid=pair.extension["valid"],
                targets=pair.extension["targets"],
            )
        )
        for ev in s.events:
            if ev["source"] == target.name:
                effect = sample.evidence(ev["interval"])
                result["events"].append(
                    dict(name=ev["name"], source=target.name, old=ev["evidence_stats"], new=effect)
                )
    check(pending, "没有可增加的 Ks 区块，请选择新补算的批量结果 / No additional Ks blocks in this family bundle.")
    project, sources = _merged(old, pending)
    check(
        len(sources) <= 300 and sum(len(x.data) for x in sources.values()) <= MAX_TOTAL,
        "合并后超出项目大小限制 / Combined project exceeds file limits.",
    )
    return tuple(pending), result


def _merged(old, pending):
    project = old.project.model_copy(deep=True)
    inputs = old.sources.copy()
    by_name = {p.name: p for p in project.pairs}
    for i, item in enumerate(pending):
        for attr, source in (("ks", item.estimates), ("ks_sample", item.selection)):
            slot = f"extension_{i}_{attr}"
            while slot in inputs:
                slot += "_"
            inputs[slot] = source
            setattr(by_name[item.name], attr, slot)
    return project, {key: inputs[key] for key in project.references()}


def apply(s, pending, *, progress=None):
    project, sources = _merged(s.study, pending)
    updated = Study(project, sources, progress=progress).analyse(s.view)
    check(updated.study.receipts == s.study.receipts, "Structural records changed.")
    return updated
