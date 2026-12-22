"""Independent layers, immutable data and branch-bound hypotheses for an evolution project."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from hashlib import sha256
from pathlib import Path

from .density import Sample
from .depth import Depth
from .karyotype import annotations, parse_tracks
from .models import Project, View
from .text import MAX_TAXA, MAX_TOTAL, basename, check, label
from .tree import FamilyMatrix, Newick, Tree, read_cafe, root_topology
from .wgdi import MAX_ANCHORS, Comparison


@dataclass(frozen=True)
class Source:
    name: str
    data: bytes

    def __post_init__(self):
        object.__setattr__(self, "name", basename(self.name))


def local_project(directory, config, view=None):
    """For the independent replay script and offline validation. Read only named inputs."""
    project = Project.model_validate(config)
    sources = {}
    for name in project.references():
        check(name == basename(name) and name not in (".", ".."), "Invalid input name.")
        path = Path(directory) / name
        check(not path.is_symlink() and path.is_file(), f"Missing input: {name}")
        sources[name] = Source(name, path.read_bytes())
    return Study(project, sources).analyse(View.model_validate(view) if view else None)


class Study:
    def __init__(self, project: Project, sources: dict[str, Source], demo=False, *, progress=None):
        if progress:
            progress("metadata")
        self.demo = demo
        # Study data are immutable after import. Keep at most one entry per
        # expensive calculation, without retaining a view or a session ID.
        self._layers = {}
        self.project = project
        self.name = label(project.name)
        self.scope = label(project.scope, 126) if project.scope else ""
        names = project.references()
        check(len(names) <= 300, "项目文件过多 / Use up to 300 distinct input slots.")
        check(names and set(names) <= sources.keys(), "缺少已上传文件 / Missing input.")
        self.sources = {k: sources[k] for k in names}
        self.size = sum(len(x.data) for x in self.sources.values())
        check(self.size <= MAX_TOTAL, "输入合计超过 96 MiB / Combined input limit is 96 MiB.")
        from .reference import matches_atlas, matches_evolution
        self.atlas = not demo and matches_atlas(self.sources)
        self.public_study = not demo and matches_evolution(self.sources)

        def get(k):
            return self.sources[k].data if k else None

        if progress and (project.tree or project.time_reference):
            progress("trees")
        self.rooted = None
        if project.root_on:
            check(
                project.tree and project.scale is None and not (project.cafe or project.report or project.changes),
                "按外类群定根只生成拓扑，请移除时间比例及 CAFE5 文件 / "
                "Rooting requires a tree without time scale or CAFE5 inputs.",
            )
            self.rooted = root_topology(get(project.tree), project.root_on)
        self.tree = Tree(self.rooted or get(project.tree), project.scale) if project.tree else None
        self.alternative = self.alt_rooted = None
        check(not project.alt_root_on or project.alt_tree, "请添加对照树 / Missing the comparison tree.")
        if project.alt_tree:
            check(self.tree, "对照树需要一棵主树 / Add a primary tree for comparison.")
            if project.alt_root_on:
                self.alt_rooted = root_topology(get(project.alt_tree), project.alt_root_on)
            self.alternative = Newick(self.alt_rooted or get(project.alt_tree))
            left, right = self.tree.names, self.alternative.names
            check(
                left == right,
                "两棵树物种须完全相同 / Tip sets differ · "
                f"primary only {sorted(left - right)[:4]} · comparison only {sorted(right - left)[:4]}",
            )
        check(
            self.tree or not (project.cafe or project.report or project.scale is not None),
            "CAFE 或时间比例需要物种树 / Supply a species tree.",
        )
        check(
            not (project.report or project.changes) or project.cafe,
            "需要配套的分支表 / Missing CAFE clade results.",
        )
        check(
            not (project.counts or project.tests) or project.changes,
            "拷贝数和家族检验需要配套变化矩阵 / Supply the matching CAFE change.tab.",
        )
        self.notices = ["rooted_topology"] if self.rooted else []
        self.reference_clock = None
        if project.time_reference:
            c = project.time_reference
            check(
                self.tree and self.tree.unit == "Ma",
                "年代对照需要指定主树时间单位 / Set the primary dated tree scale in Ma.",
            )
            reference = Project(
                name=c.label, scale=c.scale, receipts=[c.receipt] if c.receipt else [], **c.sources()
            )
            if progress:
                progress("clock_b")
            other = self.reference_clock = Study(reference, self.sources)
            check(not c.receipt or other.receipts, "对照时间树与任务记录不符 / Mismatched comparison clock.")
            check(
                other.tree.names == self.tree.names,
                "两份时间树须有相同物种 / Dated trees require the same tip IDs.",
            )
            if any(k in other.notices for k in ("mcmc_review", "prior_review")):
                self.notices.append("clock_b_review")
            if "age_outside_interval" in other.tree.warnings:
                self.notices.append("clock_b_interval")
        self.receipts = self._matched_receipts(project, get)
        self.project = project.model_copy(update={"receipts": self.receipts})
        self.concordance = None
        if project.gene_trees:
            from .concordance import Concordance

            check(self.tree, "基因树集还需一棵物种树 / Gene trees require a reference species tree.")
            self.concordance = Concordance(self, get)
            if self.concordance.skipped:
                self.notices.append("unresolved_edges")
        self.diagnostics = None
        self.prior = None
        check(
            not (project.prior1 or project.prior2 or project.clock_nodes) or (project.chain1 and project.chain2),
            "需要完整的后验采样 / Supply both posterior chains.",
        )
        if project.chain1 or project.chain2:
            from .mcmc import Diagnostics

            records = [
                r
                for r in self.receipts
                if r.engine == "dates" and all(k in r.outputs and getattr(project, k) for k in ("chain1", "chain2"))
            ]
            check(
                len(records) == 1,
                "两条链和所选时间树必须来自同次分析 / Need two matching chains and one dated tree.",
            )
            rec = records[0]
            n, thin = rec.parameters.get("samples"), rec.parameters.get("thin")
            check(type(n) is int and type(thin) is int, "Missing chain schedule.")
            if progress:
                progress("posterior")
            self.diagnostics = Diagnostics(
                get(project.chain1), get(project.chain2), n, thin, numbered=get(project.clock_nodes), tree=self.tree
            )
            check(
                self.tree.dated
                and len(self.diagnostics.rows) == len(self.tree.tips) - 1 == rec.stats.get("time_parameters"),
                "时间树和 MCMC 参数数目不符 / Time-tree and parameter counts differ.",
            )
            if self.diagnostics.flags or self.diagnostics.same:
                self.notices.append("mcmc_review")
            if project.prior1 or project.prior2:
                check(
                    project.prior1 and project.prior2 and rec.parameters.get("prior_check") is True,
                    "需要两条配套的先验链 / Need the matching prior-only chains.",
                )
                check(
                    not {rec.outputs[k] for k in ("prior1", "prior2")}.intersection(
                        rec.outputs[k] for k in ("chain1", "chain2")
                    ),
                    "先验采样与后验采样重复 / A prior trace duplicates a posterior trace.",
                )
                if progress:
                    progress("prior")
                self.prior = Diagnostics(
                    get(project.prior1),
                    get(project.prior2),
                    n,
                    thin,
                    numbered=get(project.clock_nodes),
                    tree=self.tree,
                )
                check(
                    self.diagnostics.rows.keys() == self.prior.rows.keys(),
                    "先验与后验的节点不一致 / Prior and posterior time columns differ.",
                )
                if self.prior.flags or self.prior.same:
                    self.notices.append("prior_review")
            elif rec.parameters.get("prior_check"):
                self.notices.append("prior_omitted")
        elif any(r.engine == "dates" for r in self.receipts):
            self.notices.append("traces_omitted")
        for rec in self.receipts:
            if rec.calibrations:
                known = rec.stats.get("ma_per_unit")
                check(
                    type(known) in (int, float)
                    and 0 < known <= 1e7
                    and (project.scale is None or project.scale == known),
                    "时间单位和校准记录不符 / Ma per unit differs from the calibration record.",
                )
                check(
                    all(a.clade in self.tree.bykey and self.tree.bykey[a.clade].children for a in rec.calibrations)
                    and self.tree.root.key in {a.clade for a in rec.calibrations},
                    "时间树不含所选校准分支 / Calibrated clades differ from dated tree.",
                )
            if rec.engine == "dates" and rec.stats.get("rhat_flagged"):
                self.notices.append("mcmc_review")
            if rec.engine == "cafe" and any("lambda near" in t.lower() for t in rec.notes):
                self.notices.append("cafe_boundary")
            if rec.engine == "wgdi" and rec.stats.get("unestimated_pairs"):
                self.notices.append("ks_unestimated")
        if progress and project.cafe:
            progress("families")
        self.matrix = FamilyMatrix()
        self.cafe = (
            read_cafe(
                self.tree,
                get(project.cafe),
                get(project.report),
                self.notices,
                get(project.changes),
                self.matrix,
                get(project.counts),
                get(project.tests),
            )
            if project.cafe
            else {}
        )
        self.tracks, self.units, self.groups = parse_tracks(project.tracks, get)
        self.labels = annotations(get(project.species))
        self.pairs = {}
        gene_pool = {}
        taxa = list(self.tracks)
        self.weight = 0
        for i, spec in enumerate(project.pairs, 1):
            if progress:
                progress("pairs", i, len(project.pairs))
            check(spec.name not in self.pairs, f"比较名称重复 / Repeated comparison: {spec.name}")
            pair = Comparison(spec, get, gene_pool)
            if pair.extension:
                rec = next((r for r in self.receipts if r.engine == "wgdi" and r.comparison == spec.name), None)
                check(
                    not rec or rec.job_sha256 == pair.extension["archive"],
                    "补算与结构任务的来源不一致 / Ks extension and structural run differ.",
                )
            self.pairs[spec.name] = pair
            self.weight += len(pair.pairs) + sum(x.n for x in pair.blocks)
            check(self.weight <= 2 * MAX_ANCHORS, "项目锚点总量超过 100 万 / Project exceeds one million pairs.")
            taxa.extend((pair.left, pair.right))
        del gene_pool
        self.observed = None
        if project.orthogroups or (
            self.matrix.counts and self.tree and all(t in self.matrix.counts for t in self.tree.tips)
        ):
            from .observed import Observed

            if progress:
                progress("copies")
            self.observed = Observed(get(project.orthogroups), self.tree.tips if self.tree else [], self.matrix)
            if not self.tree:
                check(set(taxa) <= set(self.observed.names), "家族表没有覆盖全部物种 / Copy table is missing taxa.")
                taxa = self.observed.names
            self.weight += len(self.observed.ids) + self.observed.values.size // 10
        self.forest = None
        if project.copy_trees:
            from .copy_tree import Forest

            if progress:
                progress("copy_trees")
            self.forest = Forest(self.observed, get(project.copy_trees))
            self.weight += self.forest.tips * 4
        self.refit = None
        if project.family_reference:
            from .refit import Refit

            if progress:
                progress("refit")
            self.refit = Refit(self, get)
            self.weight += len(self.refit.b.ids)
        self.taxa = self.tree.tips if self.tree else list(dict.fromkeys(taxa))
        self.genome_index = None
        if self.tree and self.observed and self.observed.cells and self.observed.linked and self.pairs:
            from .locations import GenomeIndex

            index = GenomeIndex(self, progress=progress)
            if index.axes:
                self.genome_index = index
                self.weight += sum(len(a.coordinates) for a in index.axes.values())
            if any(k != "missing" for k in index.problems.values()):
                self.notices.append("location_unmatched")
        self.rates = []
        if project.rates:
            from .rates import parse_rates

            if progress:
                progress("rates")
            self.rates = parse_rates(get(project.rates), self.tree, self.labels)
        unexpected = (set(taxa) | self.labels.keys()) - set(self.taxa)
        check(
            not unexpected, "额外的物种名，请核对树叶 ID / Unmatched tip ID: " + ", ".join(sorted(unexpected)[:5])
        )
        check(0 < len(self.taxa) <= MAX_TAXA, f"需提供物种树、核型或比较 / Up to {MAX_TAXA} taxa.")
        check(
            len({self.display(t) for t in self.taxa}) == len(self.taxa), "物种显示名冲突 / Duplicate display name."
        )
        if progress:
            progress("derive")

    @staticmethod
    def _matched_receipts(project, get):
        hashes = {}

        def digest(token):
            if token and token not in hashes:
                hashes[token] = sha256(get(token)).hexdigest()
            return hashes.get(token)

        active, used = [], set()
        for r in project.receipts:
            if r.engine == "dates":
                matches = (
                    not project.root_on
                    and digest(project.tree) == r.outputs["tree"]
                    and all(
                        not getattr(project, k) or digest(getattr(project, k)) == r.outputs.get(k)
                        for k in ("chain1", "chain2", "clock_nodes", "prior1", "prior2")
                    )
                )
            elif r.engine == "ml":
                matches = digest(project.tree) == r.outputs["tree"]
                check(
                    not matches or project.root_on,
                    "IQ-TREE 结果需指定定根物种 / Set the rooting split for the unrooted IQ-TREE result.",
                )
                alternative = digest(project.alt_tree) == r.outputs["tree"]
                check(
                    not alternative or project.alt_root_on,
                    "IQ-TREE 对照树需指定定根物种 / Set a rooting split for the IQ-TREE comparison.",
                )
                matches = matches or alternative
                if matches and r.outputs.get("gene_trees") and project.gene_trees:
                    matches = digest(project.gene_trees) == r.outputs["gene_trees"]
            elif r.engine == "cafe":
                matches = all(
                    digest(getattr(project, k)) == r.outputs.get(k)
                    for k in ("cafe", "report", "changes", "counts", "tests")
                )
            else:
                # A receipt belongs to a single comparison, even when two jobs happen
                # to have identical output data. Never attach it to a different method.
                matches = False
                for p in project.pairs:
                    if (
                        r.parameters.get("ks_limit")
                        and digest(p.blocks) == r.outputs.get("blocks")
                        and digest(p.ks) == r.outputs.get("ks")
                    ):
                        check(
                            p.ks_sample and digest(p.ks_sample) == r.outputs.get("ks_sample"),
                            "缺少配套抽样记录 / Missing or mismatched sample.json for sampled Ks.",
                        )
                    # A structural receipt can support an independently sampled Ks overlay.
                    # Match only structural files then. The sample is verified in Comparison.
                    overlay = p.ks_sample and not r.outputs.get("ks") and not r.parameters.get("ks_limit")
                    fields = (
                        ("blocks", "lens1", "lens2") if overlay else ("blocks", "ks", "ks_sample", "lens1", "lens2")
                    )
                    fields += tuple(k for k in ("gff1", "gff2") if k in r.outputs)
                    if p.name in used or not all(digest(getattr(p, k)) == r.outputs.get(k) for k in fields):
                        continue
                    check(
                        (p.left == p.right) == r.parameters.get("self"),
                        "物种 ID 与运行时的自比对设置不符 / Taxon IDs disagree with the WGDI self-comparison setting.",
                    )
                    if p.method != r.parameters.get("method") and (p.method != "blockinfo" or p.ks):
                        continue
                    r = r.model_copy(update={"comparison": p.name})
                    used.add(p.name)
                    matches = True
                    break
            if matches and r not in active:
                active.append(r)
        return active

    def display(self, taxon):
        return self.labels.get(taxon, taxon.replace("_", " "))

    def reuse(self, name, key, compute):
        """Reuse read-only results in this one study. Never share across imports."""
        cached = self._layers.get(name)
        if cached is not None and cached[0] == key:
            return cached[1]
        value = compute()
        self._layers[name] = (key, value)
        return value

    def analyse(self, view=None):
        return Analysis(self, view or View(outgroups=self.project.root_on))


class Analysis:
    def __init__(self, data, view):
        self.study = data
        self.tree = data.tree
        self.view = view.model_copy(deep=True)
        v = self.view
        self.trajectory = data.matrix.trajectory(v.family)
        self.copy_counts = (
            {key: col[data.matrix.lookup[v.family]] for key, col in data.matrix.counts.items()} if v.family else {}
        )
        self.out = set(v.outgroups)
        self.warnings = list(data.notices)
        check(
            len(self.out) == len(v.outgroups) and self.out <= set(data.taxa),
            "外类群物种名无效 / Check outgroup IDs.",
        )
        check(
            set(data.project.root_on) <= self.out,
            "定根物种必须是外类群 / Include the rooting taxa in the outgroups.",
        )
        check(not v.ingroup_only or (self.tree and self.out), "请先设置外类群 / Define outgroups first.")
        check(not v.focus or v.focus in data.taxa, "未知的物种 / Unknown species.")
        self.ingroup = self.tree.ingroup(v.outgroups) if self.tree else None
        self.root = self.ingroup if v.ingroup_only else (self.tree.root if self.tree else None)
        self.visible = {n.key for n in self.root.walk() if n is not self.root} if self.root else set()
        self.children = {}
        self.full_tip_order = []
        self.tip_order = []
        self.node_codes = {}
        if self.root:
            flips = set(v.tree_flips)
            check(
                len(flips) == len(v.tree_flips) and flips <= {n.key for n in self.tree.nodes if n.children},
                "翻转位置需为树上的内部节点 / Rotate only distinct internal nodes.",
            )

            def visit(n):
                if not n.children:
                    self.full_tip_order.append(n.name)
                    return
                children = list(n.children)
                if v.tree_order != "input":
                    children.sort(
                        key=lambda c: (self.role(c) == "out", -len(c.tips)), reverse=v.tree_order == "outside_first"
                    )
                if n.key in flips:
                    children.reverse()
                self.children[n] = children
                for c in children:
                    visit(c)

            visit(self.tree.root)
            visible_tips = set(self.root.tips)
            self.tip_order = [t for t in self.full_tip_order if t in visible_tips]
            # Keep node numbers stable for every rotation of the same visible tree.
            self.node_codes = {
                n.key: "R" if n is self.root else str(i)
                for i, n in enumerate(n for n in self.root.walk() if n.children)
            }
        else:
            v.tree_flips = []
        if self.tree:
            self.warnings.extend(self.tree.warnings)
            if not self.out:
                self.warnings.append("outgroup_unspecified")
            if data.cafe and len(data.cafe) < len(self.tree.nodes) - 1:
                self.warnings.append("partial_counts")
        self.block_key = (v.min_length, v.max_p)
        self.samples = data.reuse(
            "samples",
            (self.block_key, v.mode, v.window, v.x_max, v.bandwidth, frozenset(self.out)),
            lambda: {name: Sample(pair, v, self.out) for name, pair in data.pairs.items()},
        )
        check(not v.comparison or v.comparison in self.samples, "请重新选择比较 / Unknown comparison.")
        allowed = [
            name
            for name, sample in self.samples.items()
            if (
                sample.pair.blocks
                if v.chart in ("dots", "circle")
                else sample.fit["n"]
                if v.chart == "ks"
                else True
            )
        ]
        if allowed and v.comparison not in allowed:
            if v.comparison:
                v.block = ""
                # Never silently transfer the ranking or omission to another comparison.
                v.ks_prefix = 0
                v.ks_omit = False
            v.comparison = allowed[0]
        elif not v.comparison and self.samples:
            v.comparison = next(iter(self.samples))
        self.current = self.samples.get(v.comparison)
        check(
            v.ks_overlay != "species" or v.ks_taxon in data.taxa,
            "请选择要叠加的物种 / Select the taxon for the Ks overlay.",
        )
        check(
            len(v.ks_custom) == len(set(v.ks_custom)) and set(v.ks_custom) <= self.samples.keys(),
            "Ks 叠加比较重复或不存在 / Duplicate or unknown Ks overlay.",
        )
        if v.block:
            check(self.current and v.block in self.current.blocks, "该区块不在筛选范围内 / Block excluded.")
        if self.current:
            self.warnings.extend(self.current.pair.warnings)
            if self.current.omitted_p:
                self.warnings.append("unreported_p")
        if len({s.pair.method for s in self.samples.values() if s.fit["n"]}) > 1:
            self.warnings.append("mixed_methods")
        if len({s.mode for s in self.samples.values() if s.fit["n"]}) > 1:
            self.warnings.append("mixed_units")
        if not v.focus and data.tracks:
            v.focus = next(iter(data.tracks))
        self.available = []
        self.topology = None
        if not data.prior:
            v.prior_clock = False
        if self.tree:
            self.available.append("atlas")
            if data.concordance:
                data.concordance.select(v)
                self.available.append("concordance")
            if data.alternative:
                from .topology import ComparisonTrees

                self.topology = ComparisonTrees(self)
                self.available.append("topology")
                if not self.topology.monophyletic:
                    self.warnings.append("comparison_ingroup")
            if data.diagnostics:
                self.available.append("chains")
                active = data.prior if v.prior_clock else data.diagnostics
                if v.parameter not in active.rows:
                    v.parameter = active.first
            if data.cafe:
                self.available.append("families")
            if data.genome_index:
                self.available.append("locations")
                from .locations import normalize

                normalize(self)
            if data.refit:
                self.available.append("refit")
                if v.refit.branch not in data.refit.rows:
                    v.refit.branch = data.refit.default
                if v.refit.subset.startswith("bh_") and not data.refit.screen:
                    v.refit.subset = "different"
                    v.refit.page = 1
            if data.tracks:
                self.available.append("karyotype")
        self.copies = None
        if data.observed:
            from .observed import Copies

            self.copies = Copies(self)
            self.available.append("copies")
            if data.forest:
                self.available.append("copytree")
        if any(s.fit["n"] for s in self.samples.values()):
            self.available.append("ks")
        self.rates = None
        if data.rates:
            from .rates import Rates

            self.rates = Rates(self)
            self.available.append("rates")
        if any(s.pair.blocks for s in self.samples.values()):
            self.available.extend(["dots", "circle"])
        self.locus_taxa = list(
            dict.fromkeys(
                t
                for sample in self.samples.values()
                if any(b.anchors for b in sample.pair.blocks)
                for t in (sample.pair.left, sample.pair.right)
            )
        )
        if self.locus_taxa:
            self.available.append("locus")
        from .retention import options

        self.retention_pairs = data.reuse("retention_pairs", (), lambda: options(self))
        if self.retention_pairs:
            self.available.append("retention")
        self.references = list(
            dict.fromkeys(
                name
                for pair in data.pairs.values()
                if not pair.self_pair and pair.blocks
                for name in (pair.left, pair.right)
            )
        )
        self.references.sort(key=lambda t: t not in self.out)
        self.depth = None
        if self.references:
            v.reference = v.reference or self.references[0]
            check(v.reference in self.references, "参考物种不在种间比较中 / Invalid reference species.")
            try:
                self.depth_key = (self.block_key, v.reference, tuple(self.full_tip_order))
                self.depth = data.reuse("depth", self.depth_key, lambda: Depth(self, v.reference))
                if self.depth.shared:
                    self.warnings.append("shared_reference")
                self.available.extend(("depth", "projection"))
            except ValueError:
                if v.chart in ("depth", "projection"):
                    raise
                self.warnings.append("reference_conflict")
        from .landmarks import reference_issue

        self.paint_issue = reference_issue(self)
        check(
            v.paint_mode != "groups" or not self.paint_issue,
            "参考区块投射需要同一版本的 lens 与从 1 开始的基因序号核型 / "
            "Group projection requires matching reference lens and one-based gene-order segments.",
        )
        self.paint_keys = (
            list(dict.fromkeys(r.group for rows in data.tracks[v.reference].values() for r in rows))
            if v.paint_mode == "groups"
            else list(self.depth.lens)
            if self.depth
            else []
        )
        if v.paint_chr not in self.paint_keys:
            v.paint_chr = ""
        if v.paint_mode != "groups":
            v.paint_detail = False
            v.paint_boundary = v.paint_page = 1
        else:
            count = sum(
                a.group != b.group for runs in data.tracks[v.reference].values() for a, b in zip(runs, runs[1:])
            )
            if not count:
                v.paint_detail = False
            v.paint_boundary = max(1, min(count, v.paint_boundary))
        if self.tree and self.depth and "karyotype" not in self.available:
            self.available.append("karyotype")
        if v.tree_paint == "reference" and not self.depth:
            check(
                v.chart not in ("atlas", "karyotype") or not self.references,
                "该参考物种的坐标不一致 / Resolve reference lengths before painting the tree.",
            )
            v.tree_paint = "auto"
        if len(self.out) > 1 and any(
            p.blocks and ((p.left in self.out) != (p.right in self.out)) for p in data.pairs.values()
        ):
            self.available.append("outgroups")
            if v.chart == "outgroups" and any(a["status"] == "conflict" for a in self.controls.references):
                self.warnings.append("reference_conflict")
        if data.tracks:
            self.available.append("chromosomes")
        from .ancestry import bind

        self.arrangements = bind(self)
        self.events = []
        seen = set()
        for ev in v.events:
            check(
                self.tree and ev.branch in self.tree.bykey and ev.branch != self.tree.root.key,
                f"{ev.name} 请指定一条非根分支 / Select a non-root branch.",
            )
            check(ev.name not in seen, "事件名称重复 / Duplicate event label.")
            seen.add(ev.name)
            n = self.tree.bykey[ev.branch]
            if ev.age is not None:
                check(
                    self.tree.unit == "Ma" and n.age <= ev.age <= n.parent.age,
                    f"{ev.name} 请先标定单位，年代必须在分支内 / Age must fall on this branch in Ma.",
                )
            summary = None
            if ev.source:
                src = self.samples.get(ev.source)
                check(
                    src and src.pair.self_pair and src.pair.left in n.tips,
                    f"{ev.name} 需要分支后代的自比对，物种间曲线只作对照 / Use a descendant self-comparison.",
                )
                summary = src.evidence(ev.interval)
                summary.update(mode=src.mode)
                if not summary["hits"]:
                    self.warnings.append("empty_evidence")
            self.events.append(dict(**ev.model_dump(), evidence_stats=summary, visible=ev.branch in self.visible))
        if any(not x["visible"] for x in self.events):
            self.warnings.append("hidden_events")
        self.ages = None
        if data.reference_clock:
            from .ages import AgeComparison

            self.ages = AgeComparison(self)
            self.available.append("ages")
            if not self.ages.monophyletic:
                self.warnings.append("clock_b_ingroup")
            if any(r["state"] in ("outside", "different_edge") for r in self.ages.events):
                self.warnings.append("clock_b_events")
        else:
            v.age_focus = ""
        if any(len(x) > 48 for x in data.tracks.values()):
            self.warnings.append("dense_tracks")
        self.contrast = None
        contrasts = [ev for ev in self.events if ev["interval"] and ev["visible"]]
        if contrasts:
            from .contrast import Contrast

            ev = next((e for e in contrasts if e["name"] == v.hypothesis), contrasts[0])
            v.hypothesis = ev["name"]
            self.contrast = Contrast(self, ev)
            self.available.append("contrast")
            from .paralogs import available

            if available(self):
                self.available.append("paralogs")
        else:
            v.hypothesis = ""
        self.tree_profiles = None
        overlay = next((ev for ev in contrasts if ev["name"] == v.tree_ks), None)
        if overlay:
            from .tree_profiles import Profiles

            self.tree_profiles = Profiles(self, overlay)
        else:
            # When pruning hides this hypothesis never substitute another one.
            v.tree_ks = ""
            v.tree_ks_sources = {}
        check(self.available, "没有可用结果 / No usable blocks, tree, karyotype or Ks.")
        if v.chart not in self.available:
            v.chart = self.available[0]
        self.member_grid = None
        if v.member_grid is not None:
            if v.chart == "copies" and self.copies.has_grid:
                from .member_grid import MemberGrid

                self.member_grid = MemberGrid(self)
            else:
                v.member_grid = None
        if v.chart == "chromosomes":
            check(v.focus in data.tracks, "该物种没有核型 / No karyotype for this species.")
        if not (
            v.chart == "ks"
            and v.window
            and self.current
            and self.current.pair.self_pair
            and self.current.pair.blocks
            and v.window[1] <= v.x_max
        ):
            v.ks_omit = False
        if not v.ks_omit:
            v.ks_omit_page = 1
        elif v.ks_omit_page > self.omission.pages:
            v.ks_omit_page = 1
        if v.ks_prefix:
            if (
                v.chart == "ks"
                and not v.ks_omit
                and v.window
                and v.window[1] <= v.x_max
                and self.current
                and self.current.mode == "blocks"
                and self.current.fit["n"]
                and len(self.current.samples) >= 2
            ):
                v.ks_prefix = min(v.ks_prefix, len(self.current.samples))
            else:
                v.ks_prefix = 0
        self.refit = data.refit.info(v.refit, v.chart == "refit") if data.refit else None
        if data.forest:
            # Pin the exact clade before the view is saved, even when showing a different layer.
            from .copy_tree import target_nodes

            choices = [n.key for n in target_nodes(self)]
            if v.copytree.branch not in choices:
                key = self.contrast.event["branch"] if self.contrast else ""
                v.copytree.branch = key if key in choices else next(iter(choices), "")
            if v.chart == "copytree":
                _ = self.copytree
        if v.chart == "paralogs":
            # Normalize pages and the selected cell before serializing the view.
            from .paralogs import Paralogs

            self.paralogs = Paralogs(self)

    @cached_property
    def copytree(self):
        from .copy_tree import CopiesOnTree

        return CopiesOnTree(self) if self.study.forest else None

    @cached_property
    def paralogs(self):
        from .paralogs import Paralogs

        return Paralogs(self) if "paralogs" in self.available else None

    @cached_property
    def locations(self):
        from .locations import Locations

        return Locations(self) if self.study.genome_index else None

    @cached_property
    def omission(self):
        from .sensitivity import Omission

        return Omission(self)

    @cached_property
    def block_selection(self):
        from .block_selection import Selection

        return Selection(self) if self.view.ks_prefix else None

    @cached_property
    def ks_active(self):
        if self.current and self.current.fit["n"]:
            return self.current
        return next((a for a in self.samples.values() if a.fit["n"]), None)

    @cached_property
    def ks_series(self):
        """Limit the displayed overlays only. Retain all evidence and comparisons."""
        v = self.view

        def visible(a):
            if a is self.ks_active:
                return True
            if not v.show_outgroups and a.role.startswith("out"):
                return False
            p = a.pair
            return (
                v.ks_overlay == "all"
                or (v.ks_overlay == "self" and p.self_pair)
                or (v.ks_overlay == "species" and v.ks_taxon in (p.left, p.right))
                or (v.ks_overlay == "custom" and p.name in v.ks_custom)
            )

        return [a for a in self.samples.values() if a.fit["n"] and visible(a)]

    @cached_property
    def retention(self):
        from .retention import Retention

        return Retention(self)

    @cached_property
    def locus(self):
        from .locus import Neighborhood

        return Neighborhood(self)

    def paint_layer(self, chart):
        if chart not in ("atlas", "karyotype") or (chart == "atlas" and self.view.tree_paint == "none"):
            return ""
        if self.depth and (self.view.tree_paint == "reference" or not self.study.tracks):
            return "reference"
        return "segments" if self.study.tracks else ""

    def role(self, node):
        if not self.out:
            return "unassigned"
        group = set(node.tips)
        if group <= self.out:
            return "out"
        return "mixed" if self.out & group else "in"

    @cached_property
    def ancestry(self):
        from .ancestry import OrderTest

        return OrderTest(self) if self.arrangements else None

    @cached_property
    def controls(self):
        from .controls import Controls

        return Controls(self) if "outgroups" in self.available else None

    @cached_property
    def projection(self):
        from .projection import Projection

        if not self.depth:
            return None
        v = self.view
        key = (self.depth_key, v.paint_mode, v.paint_min, v.paint_gap, v.paint_natural)
        base = self.study.reuse("projection", key, lambda: Projection(self))
        return base.select(self)

    @cached_property
    def branches(self):
        if not self.tree:
            return []
        return [
            dict(
                key=n.key,
                tips=n.tips,
                name=n.name,
                role=self.role(n),
                age=n.age if self.tree.dated else None,
                parent_age=n.parent.age if n.parent and self.tree.dated else None,
                interval=n.bounds,
                ci=n.interval,
                counts=self.study.cafe.get(n.key),
                visible=n.key in self.visible,
                change=self.trajectory.get(n.key),
                copies=self.copy_counts.get(n.key),
                verified_zero=n.key in self.study.matrix.zeroes,
                root=n is self.tree.root,
            )
            for n in self.tree.nodes
        ]

    def block_rows(self, query="", page=1, size=20, only_window=False, sort="length"):
        sample = self.current
        if not sample:
            return dict(total=0, rows=[], page=1)
        query = query.casefold().strip()

        def matches(b):
            return (
                not query
                or query in b.id.casefold()
                or query in b.c1.casefold()
                or query in b.c2.casefold()
                or any(query in a.g1.casefold() or query in a.g2.casefold() for a in b.anchors)
            )

        blocks = [b for b in sample.blocks.values() if (not only_window or b.id in sample.hit) and matches(b)]
        if sort == "length":
            blocks.sort(key=lambda b: -b.n)
        if sort == "ks":
            blocks.sort(key=lambda b: (b.ks is None, b.ks))
        page = max(1, min(page, (len(blocks) + size - 1) // size))
        rows = [
            dict(
                id=b.id,
                c1=b.c1,
                c2=b.c2,
                a=b.a,
                b=b.b,
                c=b.c,
                d=b.d,
                n=b.n,
                p=b.filter_p,
                ks=b.ks,
                match=b.id in sample.hit,
                reverse=b.reverse,
                sampled=None if sample.pair.sampled is None else b.id in sample.pair.sampled,
                first=b.anchors[0].g1 if b.anchors else "",
                last=b.anchors[-1].g2 if b.anchors else "",
            )
            for b in blocks[(page - 1) * size : page * size]
        ]
        return dict(total=len(blocks), rows=rows, page=page)

    def selection(self):
        if not self.view.block:
            return None
        block = self.current.blocks[self.view.block]
        stride = max(1, (len(block.anchors) + 999) // 1000)
        return dict(
            id=block.id,
            c1=block.c1,
            c2=block.c2,
            a=block.a,
            b=block.b,
            c=block.c,
            d=block.d,
            sampled=None if self.current.pair.sampled is None else block.id in self.current.pair.sampled,
            ks=block.ks,
            n=block.n,
            p=block.filter_p,
            stride=stride,
            raw_p=block.p,
            reciprocal_count=len(block.reciprocals),
            reciprocals=block.reciprocals[:12],
            points=[(a.x, a.y, a.ks, a.g1, a.g2) for a in block.anchors[::stride]],
        )

    def summary(self):
        from .reference import ATLAS
        return dict(
            name=self.study.name,
            scope=self.study.scope,
            demo=self.study.demo,
            public_study=self.study.public_study,
            atlas=ATLAS if self.study.atlas else None,
            charts=self.available,
            member_grid=self.member_grid.info() if self.member_grid else None,
            copytree=self.copytree.info() if self.view.chart == "copytree" else None,
            tree_panel=self.study.forest.info() if self.study.forest else None,
            tree_for_family=bool(self.study.forest and self.view.family in self.study.forest.parents),
            tree_for_copy=bool(self.study.forest and self.view.copies.family in self.study.forest.parents),
            tree_for_anchor=bool(self.study.forest and self.view.paralogs.family in self.study.forest.parents),
            paralogs=self.paralogs.info() if self.view.chart == "paralogs" else None,
            receipts=[r.model_dump() for r in self.study.receipts],
            view=self.view.model_dump(),
            warnings=list(dict.fromkeys(self.warnings)),
            tips=[
                {
                    "id": t,
                    "label": self.study.display(t),
                    "out": t in self.out,
                    "chromosomes": len(self.study.tracks.get(t, {})),
                    "segment_unit": self.study.units.get(t, ""),
                }
                for t in self.study.taxa
            ],
            tree_unit=self.tree.unit if self.tree else "",
            branches=self.branches,
            events=self.events,
            display_root=self.root.key if self.root else "",
            tip_order=self.tip_order,
            node_codes=self.node_codes,
            nodes_with_counts=len(self.study.cafe),
            series=[s.info() for s in self.samples.values()],
            ks_series=[a.pair.name for a in self.ks_series],
            omission=self.omission.info() if self.view.ks_omit else None,
            block_selection=self.block_selection.info() if self.view.ks_prefix else None,
            refit=self.refit,
            location_branches=list(self.study.matrix.columns) if self.study.genome_index else [],
            locations=self.locations.info() if self.view.chart == "locations" else None,
            families=len(self.study.matrix.ids),
            verified_zeroes=self.study.matrix.zeroes,
            has_counts=bool(self.study.matrix.counts),
            has_tests=bool(self.study.matrix.pvalues),
            bh_families=(self.study.matrix.test_info or {}).get("bh_hits", 0),
            test_info=self.study.matrix.test_info,
            family_test=self.study.matrix.row(self.study.matrix.lookup[self.view.family])
            if self.view.family
            else None,
            copies=self.copies.info() if self.copies else None,
            topology=self.topology.info() if self.topology else None,
            ages=self.ages.info() if self.ages else None,
            concordance=self.study.concordance.info(self.view) if self.study.concordance else None,
            observed_page=(
                self.copies.page_for(self.view.family)
                if self.copies and self.view.family in self.study.observed.linked
                else None
            ),
            anchor_family=(
                self.study.observed.locate(self.locus.species, self.locus.gene)
                if self.view.chart == "locus" and self.copies and not self.locus.problem
                else None
            ),
            tracks=len(self.study.tracks),
            references=self.references,
            paint_issue=self.paint_issue,
            paintable=not self.paint_issue,
            tree_paint=self.paint_layer(self.view.chart),
            order_groups=list(self.study.groups) if self.tree and "order" in self.study.units.values() else [],
            order_reference=self.paint_layer("karyotype") == "reference" and self.view.paint_mode == "groups",
            ancestry=self.ancestry.info() if self.view.chart == "ancestry" else None,
            locus_taxa=self.locus_taxa,
            rates=self.rates.info() if self.rates else None,
            locus=self.locus.info() if self.view.chart == "locus" else None,
            retention_pairs=self.retention_pairs,
            retention=self.retention.info() if self.view.chart == "retention" else None,
            depth=self.depth.info() if self.depth else None,
            diagnostics=self.study.diagnostics.info() if self.study.diagnostics else None,
            prior=self.study.prior.info() if self.study.prior else None,
            controls=self.controls.info() if self.view.chart == "outgroups" else None,
            projection=self.projection.info() if self.view.chart == "projection" else None,
            contrast=self.contrast.info() if self.contrast else None,
            tree_profiles=self.tree_profiles.info() if self.tree_profiles else None,
            window=self.current.evidence(self.view.window) if self.current and self.view.window else None,
            blocks=self.block_rows(),
            selection=self.selection(),
        )
