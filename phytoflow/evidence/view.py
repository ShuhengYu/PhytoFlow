"""User-curated annotations and view state, separate from the statistical results."""

from __future__ import annotations

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from phytoflow.evidence.inputs import CONTROL

Gene = Annotated[str, Field(min_length=1, max_length=256)]
Note = Annotated[str, Field(max_length=320)]
MAX_NOTES = 500


class Subset(BaseModel):
    model_config = ConfigDict(extra="forbid")
    subset: str = Field("all", max_length=48)
    query: str = Field("", max_length=256)
    exact: bool = False
    sort: Literal["gene", "A_padj", "A_log2FC", "variance_rank", "abs_lfc"] = "gene"
    desc: bool = False
    common: bool = False
    family: bool = False

    @field_validator("query")
    @classmethod
    def clean_query(cls, value):
        if CONTROL.search(value):
            raise ValueError("Invalid search text.")
        return value


class RowQuery(Subset):
    candidates: list[Gene] = Field(default_factory=list, max_length=MAX_NOTES)


class View(BaseModel):
    model_config = ConfigDict(extra="forbid")
    filters: Subset = Field(default_factory=Subset)
    page: int = Field(default=1, ge=1, le=300000)
    scope: bool = False
    notes: dict[Gene, Note] = Field(default_factory=dict, max_length=MAX_NOTES)

    @field_validator("notes")
    @classmethod
    def validate_notes(cls, notes):
        if any(CONTROL.search(v) or CONTROL.search(k) for k, v in notes.items()):
            raise ValueError("请使用单行备注 / Use single-line notes.")
        return notes

    def parameters(self, study):
        if any(g not in study.ids for g in self.notes):
            raise ValueError("候选基因与项目不匹配 / An annotated ID is absent from this project.")
        f = self.filters
        if (
            not study.inputs.family
            and (f.family or f.subset in {"family", "unmatched"})
            or not study.profile
            and (f.sort == "variance_rank" or f.subset in {"selected", "extra", "omitted", "missing_matrix"})
            or study.n == 1
            and (
                f.common
                or self.scope
                or f.subset.startswith("pattern:")
                or f.subset in {"union", "shared", "incomplete", "conflict"}
            )
        ):
            raise ValueError("筛选条件与项目不匹配 / The saved filter requires different inputs.")
        return dict(**f.model_dump(), candidates=list(self.notes))

    def table(self, study, *, marked=False):
        """Annotate a copy, never mutate a cached study or its inference fields."""
        params = self.parameters(study)
        if marked:
            ids = study.indices(subset="candidates", candidates=list(self.notes))
        else:
            ids = study.indices(**params)
        frame = study.table.iloc[ids].reset_index()
        if self.notes:
            frame.insert(1, "candidate", frame["gene_id"].isin(self.notes))
            frame.insert(2, "candidate_note", frame["gene_id"].map(self.notes).fillna(""))
        return frame
