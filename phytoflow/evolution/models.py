"""A portable project only refers to uploaded data slots. It can never start a task."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from .text import check, label

MAX_PAIRS = 48


class Model(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False, str_strip_whitespace=True, validate_default=True)


class Pair(Model):
    name: str = Field(min_length=1, max_length=64)
    left: str = Field(min_length=1, max_length=72)
    right: str = Field(min_length=1, max_length=72)
    blocks: str = ""
    ks: str = ""
    ks_sample: str = ""
    method: Literal["ks_NG86", "ks_YN00", "ks", "Ks", "blockinfo"] = "ks_NG86"
    lens1: str = ""
    lens2: str = ""
    gff1: str = ""
    gff2: str = ""


class Track(Model):
    species: str = Field(default="", max_length=72)
    file: str = Field(min_length=1)
    unit: Literal["order", "bp"] = "order"


class Calibration(Model):
    clade: str = Field(min_length=1, max_length=9600)
    lower: float = Field(gt=0, le=1e7)
    upper: float = Field(gt=0, le=1e7)
    source: str = Field(min_length=1, max_length=300)

    @model_validator(mode="after")
    def bounds(self):
        check(self.lower < self.upper, "校准下界应小于上界 / Check age bounds.")
        label(self.source, 300)
        return self


class Receipt(Model):
    """A portable record of external run settings, attached by exact output digests."""

    engine: Literal["wgdi", "dates", "cafe", "ml"]
    comparison: str = Field(default="", max_length=64)
    calibrations: list[Calibration] = Field(default_factory=list, max_length=127)
    chain: Literal[1, 2] | None = None
    parameters: dict[str, bool | int | float | str] = Field(max_length=16)
    stats: dict[str, int | float | str] = Field(max_length=24)
    toolchain: dict[str, str] = Field(default_factory=dict, max_length=8)
    notes: list[str] = Field(max_length=32)
    outputs: dict[str, str] = Field(max_length=7)
    job_sha256: str = Field(pattern=r"^[a-f0-9]{64}$")
    matrix_sha256: str = Field(default="", pattern=r"^(?:[a-f0-9]{64})?$")

    @model_validator(mode="after")
    def valid(self):
        import re

        check((self.chain is not None) == (self.engine == "dates"), "Inconsistent chain metadata.")
        check(self.engine == "wgdi" or not self.comparison, "Unexpected comparison field.")
        check(self.engine == "cafe" or not self.matrix_sha256, "Unexpected matrix digest.")
        check(self.engine == "dates" or not self.calibrations, "Unexpected calibration record.")
        if self.toolchain:
            primary = {"wgdi": "wgdi", "ml": "iqtree2", "dates": "mcmctree", "cafe": "cafe5"}[self.engine]
            programs = self.toolchain.keys() - {"python"}
            extra = (
                {"diamond", "blastp", "makeblastdb", "mafft", "pal2nal.pl", "yn00"}
                if self.engine == "wgdi"
                else set()
            )
            check(
                re.fullmatch(r"\d+\.\d+\.\d+[a-z0-9.]*", self.toolchain.get("python", ""))
                and primary in programs
                and programs <= extra | {primary}
                and all(re.fullmatch("[0-9a-f]{64}", self.toolchain[k]) for k in programs),
                "Invalid analysis tool fingerprints.",
            )
        for k, v in (*self.stats.items(), *self.parameters.items()):
            check(re.fullmatch(r"[A-Za-z0-9_]{1,64}", k) and len(str(v)) < 128, "Invalid run details.")
            if isinstance(v, str):
                label(v, 128)
        for msg in self.notes:
            label(msg, 600)
        required = {"wgdi": {"blocks"}, "cafe": {"cafe", "report"}, "dates": {"tree"}, "ml": {"tree"}}[self.engine]
        check(
            required <= self.outputs.keys()
            and self.outputs.keys()
            <= {
                "tree",
                "gene_trees",
                "report",
                "cafe",
                "changes",
                "counts",
                "tests",
                "orthogroups",
                "blocks",
                "ks",
                "ks_sample",
                "lens1",
                "lens2",
                "chain1",
                "chain2",
                "clock_nodes",
                "prior1",
                "prior2",
                "gff1",
                "gff2",
            }
            and all(re.fullmatch("[a-f0-9]{64}", v) for v in self.outputs.values()),
            "Invalid output digests.",
        )
        return self


class TimeReference(Model):
    """A second clock analysis never supplies branch counts or event assignments."""

    label: str = Field(default="Clock B", min_length=1, max_length=72)
    scale: float = Field(gt=0, le=1e7)
    tree: str = Field(min_length=1)
    chain1: str = ""
    chain2: str = ""
    prior1: str = ""
    prior2: str = ""
    clock_nodes: str = ""
    receipt: Receipt | None = None

    @model_validator(mode="after")
    def dates_only(self):
        label(self.label)
        check(not self.receipt or self.receipt.engine == "dates", "Expected a dated-tree run record.")
        return self

    def sources(self):
        fields = ("tree", "chain1", "chain2", "prior1", "prior2", "clock_nodes")
        return {k: getattr(self, k) for k in fields if getattr(self, k)}


class FamilyReference(Model):
    """A second fit is compared on shared edges. It cannot populate the primary tree."""

    label: str = Field(default="Fit B", min_length=1, max_length=72)
    clock: Literal["primary", "comparison"] = "primary"
    cafe: str = Field(min_length=1)
    report: str = Field(min_length=1)
    changes: str = Field(min_length=1)
    counts: str = Field(min_length=1)
    tests: str = ""
    receipt: Receipt | None = None

    def sources(self):
        return {k: getattr(self, k) for k in ("cafe", "report", "changes", "counts", "tests") if getattr(self, k)}

    @model_validator(mode="after")
    def validate_refit(self):
        label(self.label)
        check(not self.receipt or self.receipt.engine == "cafe", "Expected a CAFE5 comparison run.")
        return self


class Project(Model):
    name: str = Field(default="Comparative genomics", min_length=1, max_length=72)
    scope: str = Field(default="", max_length=126)
    tree: str = ""
    root_on: list[str] = Field(default_factory=list, max_length=128)
    alt_tree: str = ""
    time_reference: TimeReference | None = None
    family_reference: FamilyReference | None = None
    gene_trees: str = ""
    copy_trees: str = ""
    alt_root_on: list[str] = Field(default_factory=list, max_length=128)
    chain1: str = ""
    chain2: str = ""
    prior1: str = ""
    prior2: str = ""
    clock_nodes: str = ""
    scale: float | None = Field(default=None, gt=0, le=1e7)
    species: str = ""
    rates: str = ""
    orthogroups: str = ""
    cafe: str = ""
    report: str = ""
    changes: str = ""
    counts: str = ""
    tests: str = ""
    pairs: list[Pair] = Field(default_factory=list, max_length=MAX_PAIRS)
    tracks: list[Track] = Field(default_factory=list, max_length=128)
    receipts: list[Receipt] = Field(default_factory=list, max_length=64)

    def references(self):
        names = [
            self.tree,
            self.alt_tree,
            self.gene_trees,
            self.copy_trees,
            self.species,
            self.rates,
            self.orthogroups,
            self.cafe,
            self.report,
            self.changes,
            self.chain1,
            self.chain2,
            self.counts,
            self.tests,
            self.prior1,
            self.prior2,
            self.clock_nodes,
        ]
        for p in self.pairs:
            names.extend((p.blocks, p.ks, p.ks_sample, p.lens1, p.lens2, p.gff1, p.gff2))
        if self.time_reference:
            names.extend(self.time_reference.sources().values())
        if self.family_reference:
            names.extend(self.family_reference.sources().values())
        return list(dict.fromkeys(x for x in names + [t.file for t in self.tracks] if x))


class Event(Model):
    name: str = Field(min_length=1, max_length=36)
    branch: str = Field(min_length=1, max_length=9600)
    kind: Literal["WGD", "WGT", "WGM"] = "WGD"
    status: Literal["candidate", "supported"] = "candidate"
    source: str = Field(default="", max_length=64)
    interval: tuple[float, float] | None = None
    age: float | None = Field(default=None, gt=0, le=1e7)
    evidence: str = Field(default="", max_length=420)

    @model_validator(mode="after")
    def constraints(self):
        label(self.name, 36)
        if self.evidence:
            label(self.evidence, 420)
        check(
            bool(self.source) == (self.interval is not None), "请选择 Ks 对照及区间 / Pair the source and interval."
        )
        check(self.evidence or self.source, "请关联 Ks 或填写证据 / Attach evidence.")
        check(
            self.evidence or (self.status == "candidate" and self.age is None),
            "有独立支持或定年时请注明依据 / State independent support or dating source.",
        )
        if self.interval:
            check(0 <= self.interval[0] < self.interval[1] <= 20, "候选区间无效 / Invalid Ks interval.")
        return self


class Scaffold(Model):
    name: str = Field(min_length=1, max_length=36)
    groups: list[str] = Field(min_length=1, max_length=512)
    intervals: list[tuple[int, int]] = Field(default_factory=list, max_length=512)

    @model_validator(mode="after")
    def coordinates(self):
        if self.intervals:
            check(
                len(self.intervals) == len(self.groups), "模型坐标与区块数量不符 / Provide one interval per group."
            )
            last = 0
            for a, b in self.intervals:
                check(
                    last < a <= b <= 10**12,
                    "模型坐标应从 1 起、递增且不重叠 / Use disjoint ascending one-based model ranks.",
                )
                last = b
        return self


class Arrangement(Model):
    """A proposed order or a reported WGDI paint. No ancestral sequences are inferred."""

    name: str = Field(min_length=1, max_length=36)
    clade: str = Field(min_length=1, max_length=9600)
    source: str = Field(min_length=1, max_length=420)
    chromosomes: list[Scaffold] = Field(min_length=1, max_length=48)

    @model_validator(mode="after")
    def constraints(self):
        label(self.name, 36)
        label(self.source, 420)
        ids = [label(c.name, 36) for c in self.chromosomes]
        groups = [label(g, 40) for c in self.chromosomes for g in c.groups]
        check(len(set(ids)) == len(ids), "模型染色体编号重复 / Duplicate model chromosome.")
        check(
            len({bool(c.intervals) for c in self.chromosomes}) == 1,
            "同一模型不可混用坐标和符号 / Supply either ranks or symbols throughout a model.",
        )
        check(
            len(set(groups)) <= 64 and len(groups) <= 512,
            "模型限 64 个组、512 个区间 / Maximum 64 groups and 512 intervals.",
        )
        if not self.coverage:
            check(
                len(set(groups)) == len(groups),
                "顺序模型内区块组必须唯一 / Each group occurs once in an order model.",
            )
            check(len(groups) > len(ids), "至少需要一对相邻区块 / Include at least one neighboring pair.")
        return self

    @property
    def coverage(self):
        return bool(self.chromosomes[0].intervals)


class OrderQuery(Model):
    selected: str = Field(default="", max_length=36)
    edge: int = Field(default=1, ge=1, le=64)
    row: int = Field(default=1, ge=1, le=176)
    page: int = Field(default=1, ge=1, le=100000)
    min_span: int = Field(default=20, ge=1, le=1000000)
    max_gap: int = Field(default=25, ge=0, le=10000)


class LocusQuery(Model):
    species: str = Field(default="", max_length=72)
    gene: str = Field(default="", max_length=200)
    chromosome: str = Field(default="", max_length=64)
    rank: int | None = Field(default=None, ge=1, le=10**12)
    radius: int = Field(default=18, ge=3, le=100)
    page: int = Field(default=1, ge=1, le=250000)

    @model_validator(mode="after")
    def check_address(self):
        check(
            bool(self.chromosome) == bool(self.rank) and not (self.gene and self.rank),
            "请使用基因 ID 或染色体与序号 / Use gene ID or chromosome and rank.",
        )
        check(self.species or not (self.gene or self.rank), "请选择参考物种 / Specify the focal species.")
        for val in (self.species, self.gene, self.chromosome):
            if val:
                label(val, 200)
        return self


class CopyQuery(Model):
    focus: bool = False
    limits: dict[str, tuple[int | None, int | None]] = Field(default_factory=dict, max_length=128)
    query: str = Field(default="", max_length=160)
    subset: Literal["all", "single", "single_in", "single_diff", "shared", "in_only", "out_only", "multiple"] = (
        "all"
    )
    order: Literal["file", "range", "total", "coverage"] = "file"
    page: int = Field(default=1, ge=1, le=30000)
    family: str = Field(default="", max_length=160)
    species: str = Field(default="", max_length=72)
    members_page: int = Field(default=1, ge=1, le=2000)

    @model_validator(mode="after")
    def ranges(self):
        for name, (lo, hi) in self.limits.items():
            check(
                0 < len(name) <= 72
                and (lo is not None or hi is not None)
                and 0 <= (0 if lo is None else lo) <= (999999 if hi is None else hi) <= 999999,
                "拷贝数区间须为 0–999999 的升序整数 / Check copy-number limits.",
            )
        return self


class MemberGridQuery(Model):
    family: str = Field(default="", max_length=160)
    row: int = Field(default=0, ge=0, le=2_000_000, strict=True)
    column: int = Field(default=0, ge=0, le=2_000_000, strict=True)


class RetentionQuery(Model):
    own: str = Field(default="", max_length=64)
    cross: str = Field(default="", max_length=64)
    chromosome: str = Field(default="", max_length=64)
    query: str = Field(default="", max_length=200)
    subset: Literal["all", "multi", "linked", "estimated", "hit", "triangle", "tri_hit"] = "linked"
    cursor: int = Field(default=1, ge=1, le=1000000)


class RefitQuery(Model):
    branch: str = Field(default="", max_length=9600)
    subset: Literal[
        "different",
        "switch",
        "reverse",
        "magnitude",
        "equal",
        "common",
        "only_a",
        "only_b",
        "bh_switch",
        "bh_both",
        "bh_only_a",
        "bh_only_b",
        "bh_neither",
        "all",
    ] = "different"
    page: int = Field(default=1, ge=1, le=100000)
    query: str = Field(default="", max_length=160)


class LocationQuery(Model):
    branch: str = Field(default="", max_length=9600)
    species: str = Field(default="", max_length=72)
    chromosome: str = Field(default="", max_length=80)
    start: int = Field(default=0, ge=0, le=10**12)
    size: int = Field(default=0, ge=0, le=10**12)
    direction: Literal["both", "gain", "loss", "all"] = "both"
    gate: Literal["all", "bh", "paired"] = "all"
    separate: bool = False
    natural: bool = True
    query: str = Field(default="", max_length=200)
    page: int = Field(default=1, ge=1, le=1000000)


class ParalogQuery(Model):
    sources: dict[str, str] = Field(default_factory=dict, max_length=128)
    subset: Literal["descendant", "shared", "all_descendants", "controls", "paired", "all"] = "descendant"
    controls: Literal["outside", "outgroups", "sisters", "custom"] = "outside"
    selected_controls: list[str] = Field(default_factory=list, max_length=128)
    control_state: Literal["all", "hit", "complete", "incomplete", "some", "none", "few"] = "all"
    change: Literal["all", "gain", "flat", "loss", "unlinked"] = "all"
    query: str = Field(default="", max_length=160)
    species: str = Field(default="", max_length=72)
    family: str = Field(default="", max_length=160)
    page: int = Field(default=1, ge=1, le=100000)
    seq_page: int = Field(default=1, ge=1, le=128)
    pair_page: int = Field(default=1, ge=1, le=200000)

    @model_validator(mode="after")
    def selection(self):
        ids = self.selected_controls
        check(
            bool(ids) == (self.controls == "custom")
            and len(set(ids)) == len(ids)
            and all(0 < len(k) <= 72 for k in ids),
            "自选对照物种必须非空且不重复 / Choose distinct control taxa.",
        )
        return self


class CopyTreeQuery(Model):
    use_copies: bool = False
    support_method: str = Field(default="", max_length=72)
    alrt: float = Field(default=80, ge=0, le=100)
    ufboot: float = Field(default=95, ge=0, le=100)
    self_ks: Literal["all", "every", "complete"] = "all"
    minimum: int = Field(default=2, ge=1, le=64)
    branch: str = Field(default="", max_length=9600)
    family: str = Field(default="", max_length=160)
    subset: Literal["all", "tested", "multiple", "shared", "changed", "anchored", "untested", "joint"] = "all"
    query: str = Field(default="", max_length=160)
    cursor: int = Field(default=1, ge=1, le=24000)
    member: int = Field(default=0, ge=0, le=128)
    group: int = Field(default=1, ge=1, le=128)
    pair_page: int = Field(default=1, ge=1, le=2048)
    rotate: bool = True
    fold: bool = True


class View(Model):
    chart: Literal[
        "atlas",
        "families",
        "karyotype",
        "ks",
        "dots",
        "circle",
        "chromosomes",
        "depth",
        "contrast",
        "projection",
        "outgroups",
        "chains",
        "locus",
        "rates",
        "copies",
        "topology",
        "concordance",
        "ages",
        "retention",
        "refit",
        "locations",
        "paralogs",
        "copytree",
        "ancestry",
    ] = "atlas"
    arrangements: list[Arrangement] = Field(default_factory=list, max_length=8)
    ancestry: OrderQuery = Field(default_factory=OrderQuery)
    paralogs: ParalogQuery = Field(default_factory=ParalogQuery)
    copytree: CopyTreeQuery = Field(default_factory=CopyTreeQuery)
    locations: LocationQuery = Field(default_factory=LocationQuery)
    refit: RefitQuery = Field(default_factory=RefitQuery)
    retention: RetentionQuery = Field(default_factory=RetentionQuery)
    age_focus: str = Field(default="", max_length=9600)
    topology_focus: str = Field(default="", max_length=9600)
    concordance_edge: str = Field(default="", max_length=9600)
    gene_index: int = Field(default=1, ge=1, le=10000)
    copies: CopyQuery = Field(default_factory=CopyQuery)
    member_grid: MemberGridQuery | None = None
    rate_focal: str = Field(default="", max_length=72)
    rate_series: str = Field(default="", max_length=64)
    rate_page: int = Field(default=1, ge=1, le=4096)
    rate_probe: bool = False
    rate_edge: str = Field(default="", max_length=9600)
    rate_probe_page: int = Field(default=1, ge=1, le=4096)
    locus: LocusQuery = Field(default_factory=LocusQuery)
    parameter: str = Field(default="", max_length=24)
    prior_clock: bool = False
    paint_chr: str = Field(default="", max_length=64)
    paint_mode: Literal["chromosomes", "groups"] = "chromosomes"
    paint_min: int = Field(default=5, ge=2, le=1000)
    paint_gap: int = Field(default=25, ge=1, le=10000)
    paint_natural: bool = False
    paint_boundary: int = Field(default=1, ge=1, le=24000)
    paint_detail: bool = False
    paint_page: int = Field(default=1, ge=1, le=100000)
    tree_paint: Literal["auto", "reference", "none"] = "auto"
    tree_order: Literal["input", "outside_last", "outside_first"] = "input"
    tree_flips: list[str] = Field(default_factory=list, max_length=127)
    tree_ages: bool = True
    tree_details: bool = False
    tree_ks: str = Field(default="", max_length=36)
    tree_ks_sources: dict[str, str] = Field(default_factory=dict, max_length=MAX_PAIRS)
    hypothesis: str = Field(default="", max_length=36)
    family: str = Field(default="", max_length=160)
    reference: str = Field(default="", max_length=72)
    outgroups: list[str] = Field(default_factory=list, max_length=128)
    ingroup_only: bool = False
    comparison: str = Field(default="", max_length=64)
    focus: str = Field(default="", max_length=72)
    block: str = Field(default="", max_length=72)
    window: tuple[float, float] | None = None
    mode: Literal["blocks", "anchors"] = "blocks"
    x_max: float = Field(default=2.5, ge=0.1, le=20)
    bandwidth: float = Field(default=0.055, ge=0.003, le=1)
    min_length: int = Field(default=1, ge=1, le=10000)
    max_p: float = Field(default=1, gt=0, le=1)
    show_ci: bool = True
    show_outgroups: bool = True
    ks_overlay: Literal["all", "only", "self", "species", "custom"] = "all"
    ks_taxon: str = Field(default="", max_length=72)
    ks_custom: list[str] = Field(default_factory=list, max_length=MAX_PAIRS)
    ks_omit: bool = False
    ks_omit_page: int = Field(default=1, ge=1, le=32)
    ks_prefix: int = Field(default=0, ge=0, le=40_000, strict=True)
    palette: Literal["coast", "orchid", "accessible"] = "coast"
    events: list[Event] = Field(default_factory=list, max_length=50)

    @model_validator(mode="after")
    def interval(self):
        check(self.bandwidth <= self.x_max, "带宽不能大于横轴范围 / Bandwidth exceeds Ks axis.")
        if self.window:
            check(0 <= self.window[0] < self.window[1] <= 20, "Ks 区间无效 / Invalid Ks window.")
        return self


class NewProject(Model):
    project: Project
    view: View | None = None


class Export(Model):
    fmt: Literal[
        "zip", "pdf", "svg", "png", "table", "book", "html", "tree-one", "tree-list", "ks-compare", "ks-all"
    ]
