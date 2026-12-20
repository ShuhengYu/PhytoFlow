"""Navigate a WGDI collection without trusting paths or loading all projects.

The directory is just a coverage list. An entry becomes usable only after
checking the user-selected archive, original run receipts and roles. Missing
pairs are unknown, even in the same file as a full set of controls.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import asdict, dataclass

from phytoflow.core.archive_data import digest

from .family_cli import MAX_PLAN, MAX_SERIES, valid_species_id
from .report import restore
from .text import MIB, check, text
from .wgdi import MAX_ANCHORS, MAX_BLOCKS

HEADER = (
    "plan_row\tleft\tright\toutgroup_left\toutgroup_right\traw_blocks\traw_anchors\t"
    "job_sha256\tpart\tproject\tproject_sha256"
)
MAX_INDEX = MIB


@dataclass(frozen=True, slots=True)
class Entry:
    row: int
    left: str
    right: str
    blocks: int
    anchors: int
    job: str
    part: int
    file: str
    sha256: str


def _number(value, limit, why):
    check(bool(re.fullmatch("[1-9][0-9]{0,6}", value)) and int(value) <= limit, why)
    return int(value)


class Directory:
    def __init__(self, raw, filename=""):
        self.sha256 = digest(raw)
        name = re.fullmatch(r"PhytoFlow_index_([0-9a-f]{12})\.tsv", filename)
        self.named = bool(name)
        check(
            not name or self.sha256.startswith(name[1]),
            "分卷索引摘要不符 / Index digest differs from its file name.",
        )
        lines = text(raw, MAX_INDEX).splitlines()
        check(
            1 < len(lines) <= MAX_PLAN + 1 and lines[0] == HEADER,
            "请选择原始 PhytoFlow_index_*.tsv / Expected a WGDI collection index.",
        )
        self.entries = {}
        self.roles = {}
        parts = {}
        assigned = Counter()
        count = Counter()
        pairs = set()
        for i, line in enumerate(lines[1:], 2):
            why = f"分卷索引 L{i} 格式或数值有误 / Invalid volume index entry."
            fields = line.split("\t")
            check(len(fields) == 11, why)
            row, a, b, oa, ob, n, na, job, part, project, sha = fields
            row = _number(row, MAX_PLAN, why)
            part = _number(part, MAX_PLAN, why)
            blocks = _number(n, MAX_BLOCKS, why)
            anchors = _number(na, MAX_ANCHORS, why)
            check(
                anchors >= blocks
                and re.fullmatch("[a-f0-9]{64}", job)
                and re.fullmatch("[a-f0-9]{64}", sha)
                and re.fullmatch(r"PhytoFlow_Family_[0-9a-f]{12}\.zip", project),
                why,
            )
            for species, out in ((a, oa), (b, ob)):
                check(valid_species_id(species) and species.casefold() != "pairs" and out in ("0", "1"), why)
                check(
                    self.roles.setdefault(species, out == "1") == (out == "1"),
                    f"L{i} 外群标识前后冲突 / Conflicting outgroup role.",
                )
            pair = frozenset((a, b))
            check(
                row not in self.entries and pair not in pairs,
                f"L{i} 重复行或正反向重复 / Repeated plan row or reciprocal pair.",
            )
            pairs.add(pair)
            count[part] += 1
            assigned[part] += anchors
            check(
                parts.setdefault(part, (project, sha)) == (project, sha)
                and count[part] <= MAX_SERIES
                and assigned[part] <= 2 * MAX_ANCHORS,
                why,
            )
            self.entries[row] = Entry(row, a, b, blocks, anchors, job, part, project, sha)
        check(
            len({t.casefold() for t in self.roles}) == len(self.roles) <= 48,
            "物种 ID 重名或超过 48 个 / Taxon count or case collision.",
        )
        check(
            sorted(parts) == list(range(1, len(parts) + 1))
            and len({p for p, _ in parts.values()}) == len({sha for _, sha in parts.values()}) == len(parts),
            "卷号断裂或分卷重复 / Missing or repeated volume numbers or files.",
        )

    def listing(self):
        return dict(
            sha256=self.sha256,
            named=self.named,
            taxa=[dict(id=a, outgroup=is_out) for a, is_out in self.roles.items()],
            entries=[asdict(r) for r in self.entries.values()],
        )

    def open(self, row, raw, *, progress=None):
        selected = self.entries.get(row)
        check(selected, "计划行未收录 / Unknown plan row.")
        check(
            digest(raw) == selected.sha256,
            "ZIP 摘要不符，请核对分卷与批次 / Wrong volume or altered ZIP. Expected " + selected.file,
        )
        s = restore(raw, volume=selected.file, progress=progress)
        wanted = [v for v in self.entries.values() if v.part == selected.part]
        records = {r.comparison: r for r in s.study.receipts}
        check(len(records) == len(wanted) == len(s.samples), "索引与分卷行数不符 / Volume row count mismatch.")
        check(
            all((name in s.out) == out for name, out in self.roles.items() if name in s.study.taxa),
            "分卷的内外群标识与索引不符 / Volume outgroup roles differ from the index.",
        )
        for entry in wanted:
            name = entry.left + " × " + entry.right
            record = records.get(name)
            pair = s.study.pairs.get(name)
            check(
                record
                and pair
                and (pair.left, pair.right) == (entry.left, entry.right)
                and record.job_sha256 == entry.job
                and record.stats.get("blocks") == entry.blocks
                and record.stats.get("anchor_rows") == entry.anchors
                and sum(1 + len(b.reciprocals) for b in pair.blocks) == entry.blocks
                and sum(b.n * (1 + len(b.reciprocals)) for b in pair.blocks) == entry.anchors,
                f"第 {entry.row} 行与分卷中的任务记录不一致 / Mismatched comparison or WGDI receipt.",
            )
        view = s.view.model_copy(
            update=dict(comparison=selected.left + " × " + selected.right, chart="dots", block="")
        )
        return s.study.analyse(view)
