"""FDR discoveries, rows with overlap, and the number of tests are different."""

import pandas as pd

from phytoflow.core.enrichment_counts import counts, report_counts, report_note, status


def test_count_all_terms_preserves_zero_hit_denominator_and_strict_cutoff(tmp_path):
    p = tmp_path / "terms.tsv"
    terms = pd.DataFrame(
        {"count": [3, 1, 0, 5, 1], "padj": [0.05, 0.049999999999999996, 1.0, 0.21, 0.7]}
    )
    terms.to_csv(str(p) + ".all.tsv", sep="\t", index=False)
    expected = {
        "enrichment_tested_terms": 5,
        "enrichment_hit_terms": 4,
        "enriched_terms_fdr05": 1,
    }
    assert counts(terms, full=True) == expected
    assert report_counts(p, terms[terms["count"] > 0]) == expected
    assert "5 tested, 4 with hits, 1 at FDR < 0.05" in status(expected)
    assert "检验 5 项" in report_note(expected)


def test_zero_hits_does_not_mean_missing_tests(tmp_path):
    p = tmp_path / "terms.tsv"
    hits = pd.DataFrame(columns=["count", "padj"])
    missing = report_counts(p, hits)
    assert all(v is None for v in missing.values())
    assert "No term tests" in report_note(missing)
    hits.to_csv(str(p) + ".all.tsv", sep="\t", index=False)
    assert report_counts(p, hits) == {
        "enrichment_tested_terms": 0,
        "enrichment_hit_terms": 0,
        "enriched_terms_fdr05": None,
    }
    pd.DataFrame({"count": [0, 0], "padj": [1, 1]}).to_csv(
        str(p) + ".all.tsv", sep="\t", index=False
    )
    assert report_counts(p, hits) == {
        "enrichment_tested_terms": 2,
        "enrichment_hit_terms": 0,
        "enriched_terms_fdr05": 0,
    }


def test_legacy_hit_table_cannot_supply_an_unknown_denominator(tmp_path):
    p = tmp_path / "terms.tsv"
    hits = pd.DataFrame({"count": [2, 1], "padj": [0.1, 0.5]})
    assert report_counts(p, hits) == {
        "enrichment_tested_terms": None,
        "enrichment_hit_terms": 2,
        "enriched_terms_fdr05": 0,
    }
    hits["eligible_terms_tested"] = [7, 7]
    assert report_counts(p, hits)["enrichment_tested_terms"] == 7
    hits["eligible_terms_tested"] = [7, 9]
    assert report_counts(p, hits)["enrichment_tested_terms"] is None
    hits["padj"] = [None, None]
    assert report_counts(p, hits)["enriched_terms_fdr05"] is None
