"""Common numeric and identifier handling for completed expression tables."""
from pathlib import Path

import numpy as np
import pandas as pd


def read_gene_table(path: Path) -> pd.DataFrame:
    # Preserve identifiers such as 001 and NA. Keep round-trip parsing on pandas 2.
    options = {"float_precision": "round_trip"} if int(pd.__version__.split(".")[0]) < 3 else {}
    table = pd.read_csv(path, sep="\t", dtype={"gene_id": str}, keep_default_na=False, **options)
    if "gene_id" not in table or table.gene_id.duplicated().any() or (table.gene_id == "").any():
        raise ValueError(f"Expected unique, nonempty gene identifiers in {path.name}")
    return table


def read_de_table(path: Path) -> pd.DataFrame:
    table = read_gene_table(path)
    for col in ("log2FoldChange", "padj", "pvalue", "baseMean", "control_mean", "treatment_mean", "stat"):
        if col in table:
            if table[col].dtype == object or pd.api.types.is_string_dtype(table[col]):
                table[col] = table[col].map(_as_float).astype(float)
            table[col] = table[col].where(np.isfinite(table[col]))
    return table


def _as_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def tested(df):
    return np.isfinite(df["log2FoldChange"]) & np.isfinite(df["padj"]) & df["padj"].between(0, 1)


def significant(df, lfc, alpha):
    effect = df["log2FoldChange"].abs()
    return tested(df) & (df["padj"] < alpha) & (effect > 0) & (effect >= lfc)
