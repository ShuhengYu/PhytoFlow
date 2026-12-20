"""Regression and estimand checks for the exploratory local count workflow."""
import warnings

import numpy as np
import pandas as pd
import pytest

from phytoflow.core.local_engine import compute_tpm_from_counts, run_differential_expression_python


def counts():
    groups = {f"{g}{i}": g for g in ["C", "T"] for i in range(3)}
    rows = [[16]*6]*7 + [[10,10,10,0,0,100], [0]*6, [0]*5+[1]]
    data = pd.DataFrame(rows, columns=list(groups))
    data.insert(0, "gene_id", [f"ref{i}" for i in range(7)] + ["skew", "zero", "low"])
    return data, groups


def test_local_effect_matches_stat_and_keeps_old_descriptive_ratio():
    data, groups = counts()
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        out = run_differential_expression_python(data, groups, "C", "T").set_index("gene_id")
    skew = out.loc["skew"]
    assert skew.log2FoldChange == pytest.approx(np.log2(101)/3 - np.log2(11))
    assert skew.log2RatioOfMeans == pytest.approx(np.log2((100/3+.5)/10.5))
    assert skew.stat < 0 and skew.log2FoldChange < 0 < skew.log2RatioOfMeans
    assert out.loc[["zero", "low"], ["stat", "pvalue", "padj"]].isna().all().all()
    assert out.at["zero","de_status"] == "all_zero"
    assert out.at["low","de_status"] == "low_count_untested"
    rev = run_differential_expression_python(data, groups, "T", "C").set_index("gene_id").loc[out.index]
    for field in ("log2FoldChange", "log2RatioOfMeans", "stat"):
        np.testing.assert_allclose(rev[field], -out[field], equal_nan=True, atol=1e-13)
    for field in ("padj", "pvalue"):
        np.testing.assert_allclose(rev[field], out[field], equal_nan=True)


def test_single_replicate_never_gets_a_test():
    data, groups = counts()
    one = {k:v for k,v in groups.items() if k != "T1" and k != "T2"}
    out = run_differential_expression_python(data[["gene_id",*one]], one, "C", "T").set_index("gene_id")
    assert out.loc[:, ["stat","pvalue","padj"]].isna().all().all()
    assert out.at["skew","log2FoldChange"] == pytest.approx(-np.log2(11))
    assert out.at["skew","log2RatioOfMeans"] == pytest.approx(np.log2(.5/10.5))
    assert out.at["skew","de_status"] == "no_replicates"


@pytest.mark.parametrize("value",[0,-1,np.nan,np.inf])
def test_abundance_rejects_invalid_library(value):
    data, groups = counts()
    data["C1"] = value
    with pytest.raises(ValueError, match="library"):
        compute_tpm_from_counts(data)
    with pytest.raises(ValueError, match="library"):
        run_differential_expression_python(data, groups, "C", "T")


def test_cpm_and_tpm_preserve_small_values():
    data = pd.DataFrame({"gene_id":["a","b","c"],"sample":[1,2,10],"sparse":[1,0,10**11]})
    cpm = compute_tpm_from_counts(data)
    tpm = compute_tpm_from_counts(data, {"a":1000,"b":2000,"c":1000})
    assert cpm["sample"].iloc[0] == pytest.approx(1e6/13, abs=1e-10)
    assert tpm["sample"].iloc[0] == pytest.approx(1e6/12, abs=1e-10)
    assert cpm["sparse"].iloc[0] > 0 and tpm["sparse"].iloc[0] > 0
    for df in (cpm,tpm):
        np.testing.assert_allclose(df[["sample","sparse"]].sum(),1e6,rtol=1e-13)


@pytest.mark.parametrize("lengths", [{},{"x":0},{"x":-1},{"x":None},{"x":np.inf},{"x":"nan"}])
def test_tpm_does_not_impute_lengths(lengths):
    with pytest.raises(ValueError, match="positive length"):
        compute_tpm_from_counts(pd.DataFrame({"gene_id":["x"],"s":[2]}),lengths)
