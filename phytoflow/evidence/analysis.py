"""Compare frozen differential calls and independently ranked expression profiles."""

from __future__ import annotations

import csv
import io
import math
from dataclasses import dataclass
from itertools import combinations

import numpy as np
import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, field_validator

from phytoflow.core.de_table import significant, tested
from phytoflow.evidence.inputs import CONTROL, Source

STATES = ("up", "down", "other", "untested", "absent")
GROUPS = ("called", "other", "independent_filtered", "all_zero", "untested", "absent")
FILTERS = (
    "all",
    "in_a",
    "union",
    "shared",
    "conflict",
    "incomplete",
    "family",
    "unmatched",
    "selected",
    "omitted",
    "extra",
    "untested",
    "missing_matrix",
    "primary",
)


class Settings(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    labels: list[str] = Field(min_length=1, max_length=3)
    lfc: float = Field(default=1.0, ge=0, le=100)
    alpha: float = Field(default=0.05, gt=0, le=1)
    top: int = Field(default=120, ge=1, le=180)
    log: bool = True
    lock_rows: bool = False

    @field_validator("labels")
    @classmethod
    def clean(cls, names):
        labels = [s.strip() for s in names]
        if any(not n or len(n) > 40 or CONTROL.search(n) for n in labels):
            raise ValueError("每个分析需要 1–40 个字符的名称 / Use a short label for each fit.")
        if len({s.casefold() for s in labels}) != len(labels):
            raise ValueError("请使用不同名称 / Use distinct analysis labels.")
        return labels


@dataclass(frozen=True)
class Inputs:
    fits: tuple[Source, ...]
    family: Source | None = None
    matrix: Source | None = None

    def sources(self):
        return {
            **{f"fit_{i + 1}": s for i, s in enumerate(self.fits)},
            **({"family": self.family} if self.family else {}),
            **({"matrix": self.matrix} if self.matrix else {}),
        }


def finite(value):
    return float(value) if pd.notna(value) and math.isfinite(value) else None


def ratio(a, b):
    return a / b if b else None


def _count(mask):
    return int(np.count_nonzero(mask))


def _pattern_keys(n):
    return sorted(range(1, 1 << n), key=lambda x: (-x.bit_count(), -x))


class Study:
    """Immutable after construction. Filter and sort operations never mutate the inputs."""

    def __init__(self, inputs: Inputs, settings: Settings):
        self.inputs, self.settings = inputs, settings
        fits = inputs.fits
        n = len(fits)
        if n != len(settings.labels) or any(s.kind != "fit" for s in fits):
            raise ValueError("分析表和名称不匹配 / Fit and label counts differ.")
        if (inputs.family and inputs.family.kind != "family") or (
            inputs.matrix and inputs.matrix.kind != "matrix"
        ):
            raise ValueError("文件类型不符 / Source type mismatch.")
        self.n = n
        self.all_bits = (1 << n) - 1
        ids = fits[0].frame.index
        for source in fits[1:]:
            ids = ids.union(source.frame.index, sort=False)
        fit_total = len(ids)
        if inputs.family:
            ids = ids.union(inputs.family.frame.index, sort=False)
        if len(ids) > 300_000:
            raise ValueError(
                "不同 ID 总数超过 30 万 / More than 300,000 distinct genes. Check reference versions."
            )
        self.ids = ids.sort_values()
        self.length = len(ids)
        self.table = pd.DataFrame(index=self.ids)
        self.bits = np.zeros(self.length, dtype=np.uint8)
        self.common = np.ones(self.length, dtype=bool)
        self.present = np.ones(self.length, dtype=bool)
        positive = np.zeros(self.length, dtype=bool)
        negative = np.zeros(self.length, dtype=bool)
        studies, self.hits, self.eligible = [], [], []
        for i, (s, name) in enumerate(zip(fits, settings.labels)):
            tag = "ABC"[i]
            df = s.frame.reindex(self.ids)
            valid = tested(df).to_numpy(dtype=bool)
            calls = significant(df, settings.lfc, settings.alpha).to_numpy(dtype=bool)
            effects = df["log2FoldChange"].to_numpy(dtype=float)
            missing = df["de_status"].isna().to_numpy()
            up = calls & (effects > 0)
            down = calls & (effects < 0)
            self.bits |= calls.astype(np.uint8) << (n - i - 1)
            self.common &= valid
            self.present &= ~missing
            positive |= up
            negative |= down
            self.hits.append(calls)
            self.eligible.append(valid)
            self.table[tag + "_log2FC"] = effects
            self.table[tag + "_padj"] = df["padj"]
            self.table[tag + "_reason"] = df["de_status"].fillna("absent")
            self.table[tag + "_state"] = pd.Categorical(
                np.select([up, down, valid, missing], ["up", "down", "other", "absent"], "untested"),
                categories=STATES,
            )
            studies.append(
                {
                    "tag": tag,
                    "label": name,
                    "rows": len(s.frame),
                    "tested": _count(valid),
                    "untested": len(s.frame) - _count(valid),
                    "up": _count(up),
                    "down": _count(down),
                    "called": _count(calls),
                    "absent": self.length - len(s.frame),
                }
            )
        self.conflict = positive & negative
        self.union = self.bits != 0
        self.shared = self.bits == self.all_bits
        self.patterns = [format(i, f"0{n}b") for i in range(1 << n)]
        self.table["pattern"] = pd.Categorical.from_codes(self.bits, categories=self.patterns)
        self.table["all_tested"] = self.common
        self.table["opposing_calls"] = self.conflict
        self.family = (
            self.ids.isin(inputs.family.frame.index) if inputs.family else np.zeros(self.length, dtype=bool)
        )
        self.pool = self.family if inputs.family else self.ids.isin(fits[0].frame.index)
        if inputs.family:
            self.table["family"] = self.family
            for col in inputs.family.frame:
                self.table[col] = inputs.family.frame[col].reindex(self.ids).fillna("")
        self.selected = np.zeros(self.length, dtype=bool)
        self.available = np.zeros(self.length, dtype=bool)
        self.ranked = np.empty(0, dtype=int)
        if self.settings.lock_rows and (self.n < 2 or not inputs.matrix):
            raise ValueError("同步选行需要表达矩阵和至少两套流程 / Locking requires a matrix and at least two fits.")
        self.profile = self._rank()
        self.omitted = (
            self.pool & self.hits[0] & ~self.selected if inputs.matrix else np.zeros(self.length, bool)
        )
        self.extra = self.selected & self.eligible[0] & ~self.hits[0]
        self.summary = self._describe(fit_total, studies)

    def _rank(self):
        src = self.inputs.matrix
        if not src:
            return None
        positions = src.frame.index.get_indexer(self.ids)
        self.available = positions >= 0
        candidates = np.flatnonzero(self.pool & self.available)
        x = src.frame.to_numpy(dtype=float)[positions[candidates]]
        if self.settings.log:
            x = np.log1p(x) / math.log(2)
        varying = np.ptp(x, axis=1) > 0
        with np.errstate(over="ignore", invalid="ignore"):
            var = x.var(axis=1, ddof=1)
        if not np.isfinite(var).all() or np.any(varying & (var <= 0)):
            raise ValueError(
                "表达量超出计算范围 / Expression variance outside numeric range. Check the matrix."
            )
        var[~varying] = 0.0
        variable = np.flatnonzero(varying)
        # ids are lexically sorted; the stable sort makes tie-breaking independent of input order.
        order = variable[np.argsort(-var[variable], kind="stable")]
        varying_total = len(order)
        common_variable = self.shared[candidates[order]]
        if self.settings.lock_rows:
            order = order[common_variable]
        self.ranked = candidates[order]
        self.selected[self.ranked[: self.settings.top]] = True
        self.table["has_profile"] = self.available
        vs, ranks = np.full(self.length, np.nan), np.full(self.length, np.nan)
        vs[candidates] = var
        ranks[self.ranked] = np.arange(1, len(self.ranked) + 1)
        self.table["variance"] = vs
        self.table["variance_rank"] = pd.array(ranks, dtype="Int64")
        self.table["displayed"] = self.selected
        self.table["selection"] = pd.Categorical(
            np.select(
                [~self.pool, ~self.available, vs == 0, ~self.shared & self.settings.lock_rows, self.selected],
                ["outside", "no_matrix", "constant", "not_shared", "selected"],
                "below_rank",
            )
        )
        k = self.settings.top
        return {
            "samples": list(src.frame.columns),
            "matrix_rows": len(src.frame),
            "available": len(candidates),
            "missing": _count(self.pool & ~self.available),
            "varying": varying_total,
            "rank_candidates": len(order),
            "unit": self.inputs.matrix.metadata["unit"],
            "network_intersection": _count(self.shared),
            "pool_intersection": _count(self.shared & self.pool),
            "shared_variable": _count(common_variable),
            "displayed_intersection": _count(self.shared & self.selected),
            "network_rule": "shared_displayed" if self.settings.lock_rows else "fit_specific_calls",
            "heatmap_rule": "shared_variable_variance" if self.settings.lock_rows else "variable_variance",
            "constant": _count(~varying),
            "selected": _count(self.selected),
            "untested_displayed": _count(self.selected & ~self.eligible[0]),
            "cutoff_tie": bool(len(order) > k and var[order[k]] == var[order[k - 1]]),
        }

    def _describe(self, fit_total, fits):
        codes = np.bincount(self.bits, minlength=1 << self.n)
        common_codes = np.bincount(self.bits[self.common], minlength=1 << self.n)
        patterns = [
            {"pattern": self.patterns[i], "count": int(codes[i]), "common": int(common_codes[i])}
            for i in _pattern_keys(self.n)
        ]
        pairs = []
        for i, j in combinations(range(self.n), 2):
            a, b = self.hits[i], self.hits[j]
            eligible = self.eligible[i] & self.eligible[j]
            shared, union = _count(a & b), _count(a | b)
            x, y = [self.table["ABC"[s] + "_log2FC"].to_numpy() for s in (i, j)]
            common_union = _count((a | b) & eligible)
            pairs.append(
                {
                    "pair": "ABC"[i] + "ABC"[j],
                    "shared": shared,
                    "union": union,
                    "jaccard": ratio(shared, union),
                    "common_tested": _count(eligible),
                    "common_union": common_union,
                    "common_jaccard": ratio(shared, common_union),
                    "opposing": _count(a & b & ((x > 0) != (y > 0))),
                }
            )
        state = self.table["A_state"].astype(object).to_numpy()
        reason = self.table["A_reason"].to_numpy()
        groups = np.select(
            [
                self.hits[0],
                self.eligible[0],
                reason == "independent_filtered",
                reason == "all_zero",
                state == "absent",
            ],
            list(GROUPS[:4]) + ["absent"],
            "untested",
        )
        self.groups = groups
        breakdown = []
        for name in GROUPS:
            mask = (groups == name) & self.pool
            breakdown.append(
                {
                    "group": name,
                    "total": _count(mask),
                    "displayed": _count(mask & self.selected) if self.profile else None,
                    "remaining": _count(mask & ~self.selected) if self.profile else None,
                }
            )
        warnings = []
        if len({s.sha256 for s in self.inputs.fits}) < self.n:
            warnings.append("duplicates")
        if self.n > 1 and _count(self.present) < fit_total:
            warnings.append("different_ids")
        if self.n > 1 and not self.common.any():
            warnings.append("no_common")
        if self.inputs.family and (self.family & (state == "absent")).any():
            warnings.append("missing_family")
        if self.profile and self.profile["missing"]:
            warnings.append("missing_matrix")
        if self.profile and self.profile["cutoff_tie"]:
            warnings.append("cutoff_tie")
        if self.profile and not self.profile["selected"]:
            warnings.append("no_variable")
        if (self.conflict).any():
            warnings.append("opposing")
        contrasts = [s.metadata.get("contrast") for s in self.inputs.fits]
        if len({c for c in contrasts if c}) > 1:
            warnings.append("contrast")
        if any(s.metadata.get("demo") for s in self.inputs.sources().values()):
            warnings.append("demo")
        return {
            "settings": self.settings.model_dump(),
            "fits": fits,
            "rows": self.length,
            "fit_ids": fit_total,
            "present_all": _count(self.present),
            "common_tested": _count(self.common),
            "union": _count(self.union),
            "common_union": _count(self.union & self.common),
            "shared": _count(self.shared),
            "opposing": _count(self.conflict),
            "patterns": patterns,
            "pairs": pairs,
            "pool": _count(self.pool),
            "matched": _count(self.pool & (state != "absent")),
            "primary_hits": _count(self.pool & self.hits[0]),
            "retained": _count(self.selected & self.hits[0]),
            "omitted": _count(self.omitted),
            "extra": _count(self.extra),
            "profile": self.profile,
            "breakdown": breakdown,
            "has_family": bool(self.inputs.family),
            "warnings": warnings,
            "sources": {k: s.describe() for k, s in self.inputs.sources().items()},
        }

    def indices(
        self,
        subset="all",
        query="",
        exact=False,
        common=False,
        family=False,
        sort="gene",
        desc=False,
        candidates=(),
    ):
        if subset == "candidates":
            mask = self.ids.isin(candidates)
        elif subset.startswith("pattern:") and subset[8:] in self.patterns:
            mask = self.bits == self.patterns.index(subset[8:])
        elif subset.startswith("group:") and subset[6:] in GROUPS:
            mask = self.pool & (self.groups == subset[6:])
        elif subset in FILTERS:
            mask = {
                "all": np.ones(self.length, dtype=bool),
                "union": self.union,
                "shared": self.shared,
                "in_a": self.table["A_state"].ne("absent").to_numpy(),
                "conflict": self.conflict,
                "incomplete": self.union & ~self.common,
                "family": self.family,
                "unmatched": self.family & self.table["A_state"].eq("absent").to_numpy(),
                "selected": self.selected,
                "omitted": self.omitted,
                "extra": self.extra,
                "untested": self.table["A_state"].eq("untested").to_numpy(),
                "missing_matrix": self.pool & ~self.available
                if self.profile
                else np.zeros(self.length, bool),
                "primary": self.hits[0],
            }[subset].copy()
        else:
            raise ValueError("Unknown subset.")
        if common:
            mask &= self.common
        if family:
            mask &= self.family
        if query.strip():
            value = query.strip()
            if exact:
                mask &= self.ids == value
            else:
                found = self.ids.str.contains(value, regex=False, case=False)
                if "family_name" in self.table:
                    found |= self.table["family_name"].str.contains(value, regex=False, case=False).to_numpy()
                mask &= found
        where = np.flatnonzero(mask)
        if sort == "gene":
            return where[::-1] if desc else where
        if sort not in {"A_padj", "A_log2FC", "variance_rank", "pattern", "abs_lfc"}:
            raise ValueError("Unknown sort column.")
        col = "A_log2FC" if sort == "abs_lfc" else sort
        if col not in self.table:
            raise ValueError("Column not present.")
        vals = self.table[col].iloc[where].reset_index(drop=True)
        if sort == "abs_lfc":
            vals = vals.abs()
        order = vals.sort_values(kind="stable", ascending=not desc, na_position="last").index.to_numpy()
        return where[order]

    def page(self, page=1, size=25, **params):
        rows = self.indices(**params)
        count = len(rows)
        page = max(1, min(page, math.ceil(count / size)))
        start = (page - 1) * size
        df = self.table.iloc[rows[start : start + size]].reset_index().astype(object)
        return {
            "total": count,
            "page": page,
            "size": size,
            "rows": df.where(df.notna(), None).to_dict("records"),
        }

    def detail(self, gene_id):
        if gene_id not in self.ids:
            raise ValueError("未找到该 ID / Gene not found.")
        row = self.table.loc[[gene_id]].reset_index().astype(object)
        item = row.where(row.notna(), None).to_dict("records")[0]
        if self.profile and item["has_profile"]:
            v = self.inputs.matrix.frame.loc[gene_id].to_numpy(dtype=float)
            x = np.log1p(v) / math.log(2) if self.settings.log else v
            std = float(np.std(x))
            z = np.zeros_like(x) if np.ptp(x) == 0 or not std else (x - np.mean(x)) / std
            item["profile"] = [
                {"sample": name, "raw": float(raw), "x": finite(val), "z": finite(score)}
                for name, raw, val, score in zip(self.profile["samples"], v, x, z)
            ]
        return item

    def heat_values(self):
        if not self.profile or not self.profile["selected"]:
            raise ValueError("没有可绘制的变异行 / No variable profiles to plot.")
        df = self.inputs.matrix.frame.loc[self.ids[self.ranked[: self.settings.top]]]
        return np.log1p(df) / math.log(2) if self.settings.log else df.copy()

    def for_workbench(self, chart, common=False, *, tag="A", pins=()):
        if chart == "volcano_plot":
            if tag not in list("ABC"[: self.n]):
                raise ValueError("未载入该差异表 / Fit unavailable.")
            index = "ABC".index(tag)
            if not self.eligible[index].any():
                raise ValueError("该表无有效检验 / No plottable tests in this fit.")
            if any(g not in self.ids or not self.eligible[index][self.ids.get_loc(g)] for g in pins):
                raise ValueError("有候选在本表中缺失或未检验 / The fit lacks a valid test for a pinned ID.")
            frame = self.inputs.fits[index].frame[["log2FoldChange", "padj"]].reset_index()
            text = io.StringIO(newline="")
            csv.writer(text, lineterminator="").writerow(pins)
            return (
                frame,
                {"gene": "gene_id", "lfc": "log2FoldChange", "padj": "padj"},
                {
                    "p_scale": "padj",
                    "lfc_cut": self.settings.lfc,
                    "padj_cut": self.settings.alpha,
                    "top_n": 0 if pins else 10,
                    "pin_genes": text.getvalue(),
                    "title": f"Analysis {tag}",
                },
            )
        if chart == "radial_heatmap":
            frame = self.heat_values().reset_index()
            return (
                frame,
                {"gene": "gene_id", "group": "", "values": self.profile["samples"]},
                {"transform": "z", "view": "full", "title": "Variable expression profiles · " + self.profile["unit"]},
            )
        if chart == "network_venn":
            if self.n < 2:
                raise ValueError("至少两组 / At least two fits are required.")
            groups = []
            for name, mask in zip(self.settings.labels, self.hits):
                if self.settings.lock_rows:
                    ids = self.ids[self.ranked[:self.settings.top]]
                else:
                    ids = self.ids[mask & self.common if common else mask]
                if not len(ids):
                    raise ValueError("存在空集合，请调整筛选条件 / One or more sets are empty.")
                groups.append(pd.DataFrame({"group": name, "member": ids}))
            if sum(map(len, groups)) > 100_000:
                raise ValueError(
                    "集合归属超过 10 万条 / More than 100,000 memberships. Narrow the selection."
                )
            return (
                pd.concat(groups, ignore_index=True),
                {"group": "group", "member": "member", "sets": []},
                {"format": "long", "view": "matrix"},
            )
        raise ValueError("Unknown chart.")
