"""Keep the tested GO/KEGG universe, overlap and FDR selections separate."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def parse_adjusted(text: str) -> float:
    """Use the same binary float as the saved decimal, including values next to 0.05."""
    try:
        return float(text)
    except (ValueError, TypeError):
        return float("nan")


def counts(terms: pd.DataFrame, *, full: bool) -> dict[str, int | None]:
    """A hit-only export may declare a larger BH universe, never infer it from hits."""
    tested = None
    if full:
        tested = len(terms)
    elif len(terms) and "eligible_terms_tested" in terms:
        sizes = pd.to_numeric(terms["eligible_terms_tested"], errors="coerce")
        if sizes.notna().all() and sizes.nunique() == 1:
            n = float(sizes.iloc[0])
            if n.is_integer() and len(terms) <= n <= 10**12:
                tested = int(n)
    if not len(terms):
        return {
            "enrichment_tested_terms": tested,
            "enrichment_hit_terms": 0 if tested is not None else None,
            "enriched_terms_fdr05": None,
        }
    hits = pd.to_numeric(terms["count"], errors="coerce").gt(0)
    adjusted = pd.to_numeric(terms["padj"], errors="coerce")
    valid = adjusted.between(0, 1)
    return {
        "enrichment_tested_terms": tested,
        "enrichment_hit_terms": int(hits.sum()),
        "enriched_terms_fdr05": int((valid & hits & adjusted.lt(0.05)).sum())
        if valid.any()
        else None,
    }


def report_counts(path: Path, hits: pd.DataFrame) -> dict[str, int | None]:
    universe = path.with_name(path.name + ".all.tsv")
    if universe.is_file():
        # A full table with no hits still records every eligible term.
        all_terms = pd.read_csv(
            universe,
            sep="\t",
            usecols=["count", "padj"],
            converters={"padj": parse_adjusted},
        )
        return counts(all_terms, full=True)
    return counts(hits, full=False)


def status(values: dict[str, int | None]) -> str:
    tested = values["enrichment_tested_terms"]
    hits = values["enrichment_hit_terms"]
    significant = values["enriched_terms_fdr05"]
    if not tested and not hits:
        return "No eligible terms with tests"
    total = f"{tested} tested, " if tested is not None else ""
    result = (
        f"{significant} at FDR < 0.05" if significant is not None else "FDR unavailable"
    )
    return f"{total}{hits} with hits, {result}"


def report_note(values: dict[str, int | None]) -> str:
    tested = values["enrichment_tested_terms"]
    hits = values["enrichment_hit_terms"]
    significant = values["enriched_terms_fdr05"]
    if not tested and not hits:
        return "暂无可报告的条目检验。请核对注释表、可检验基因与条目筛选条件。 / No term tests available. Check the annotation and eligible background."
    n = str(tested) if tested is not None else "—"
    passed = str(significant) if significant is not None else "—"
    return (
        f"参与检验 {n} 项，至少命中一个差异基因 {hits} 项，FDR &lt; 0.05 的有 {passed} 项。"
        "气泡图和下表按调整后 P 值展示有命中的条目，可能包含未达到显著性阈值的结果。"
        f" / Tested {n}, with hits {hits}, at FDR &lt; 0.05 {passed}. "
        "The plots and table rank hits, including terms that may not pass the FDR cutoff."
    )
