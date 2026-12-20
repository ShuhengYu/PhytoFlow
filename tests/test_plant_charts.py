"""Ground truth for the plant renderers. Exercise their exported numbers as well as their figures."""

import csv
import io
import math
from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
import pytest
from scipy.integrate import trapezoid

from phytoflow.charts.engine import ALL_RENDERERS, auto_map_columns
from phytoflow.charts.io_parser import parse_delimited_text
from phytoflow.charts.plant_import import newick_table
from phytoflow.charts.specs import CHART_SPEC_MAP
from phytoflow.charts.style import publication_rc


def render(kind, text, **options):
    ds = parse_delimited_text(text, delimiter=",") if isinstance(text, str) else text
    mapping = auto_map_columns(CHART_SPEC_MAP[kind], ds)
    before = set(plt.get_fignums())
    try:
        with publication_rc():
            fig, stats = ALL_RENDERERS[kind](ds.df, mapping, options)
            fig.canvas.draw()
            for ax in fig.axes:
                for tick in [*ax.get_xticklabels(), *ax.get_yticklabels()]:
                    assert "mathdefault" not in tick.get_text()
            rows = list(csv.DictReader(io.StringIO(stats.pop("_table")), delimiter="\t"))
            assert rows and all(None not in row for row in rows)
            return stats, rows
    finally:
        for num in set(plt.get_fignums()) - before:
            plt.close(num)


def test_upset_ties_follow_first_column_then_mask_before_cutoff():
    # All six pairs have count one. Four are displayed. The first three
    # share the first column even when the final pair has a smaller mask.
    table = parse_delimited_text("A,B,C,D\nc,e,e,d\na,b,c,b\nd,a,f,f", delimiter=",")
    with publication_rc():
        fig, stats = ALL_RENDERERS["upset_plot"](table.df, {"sets": list("ABCD")}, {"max_intersections": 4})
        try:
            assert stats["n_intersections"] == 4
            pairs = [tuple(map(int, curve.get_ydata())) for curve in fig.axes[-1].lines]
            assert pairs == [(0, 1), (0, 2), (0, 3), (1, 2)]
        finally:
            plt.close(fig)


def test_promoter_distinguishes_sites_matches_missing_and_unscanned():
    text = (
        "gene_id,scanned_bp,position_bp,motif,category,expr_a,expr_b\n"
        "A,100,-100,M1,Light,2,6\nA,100,-100,M1,Light,2,6\n"
        "A,100,-100,M2,Stress,2,6\nB,100,,,,3,3\nC,0,,,,,"
    )
    stats, rows = render("cis_track", text)
    assert (stats["sites"], stats["matches"], stats["no_hits"], stats["unscanned"]) == (2, 3, 1, 1)
    assert [r["state"] for r in rows] == ["match", "match", "no_hit", "unscanned"]
    assert [r["raw_matches"] for r in rows] == ["2", "1", "0", "0"]
    assert [r["row_z:expr_a"] for r in rows] == ["-1", "-1", "0", ""]
    assert render("cis_track", text, collapse=False)[0]["sites"] == 3


def test_locus_preserves_strand_and_overlapping_genes():
    _, rows = render(
        "locus_arrows", "region,gene_id,start,end,strand,origin,family\nR,A,8,13,+,10,L\nR,B,12,16,-,10,R"
    )
    assert {r["gene_id"]: r["start_offset"] for r in rows} == {"A": "-2", "B": "2"}
    assert {r["strand"] for r in rows} == {"+", "-"} and len({r["lane"] for r in rows}) == 2


def test_two_substitutions_on_same_residue_keep_both_positions():
    st, rows = render(
        "variant_lollipop", "variant,residue,length_aa,consequence,count\nA5G,5,9,S,3\nA5V,5,9,S,1"
    )
    assert st["positions"] == 1 and st["variants"] == 2
    assert [r["residue"] for r in rows] == ["5", "5"]


@pytest.mark.parametrize("mode,height", [("bits", 2), ("frequency", 1)])
def test_logo_entropy_and_unsmoothed_probabilities(mode, height):
    _, rows = render("sequence_logo", "position,A,C,G,T\n2,1,1,1,1\n1,4,0,0,0", units=mode)
    assert [int(r["position"]) for r in rows] == [1, 2]
    assert float(rows[0]["height_A"]) == height
    assert float(rows[1]["bits"]) == 0 and float(rows[1]["pG"]) == 0.25


@pytest.mark.parametrize("view", ["circle", "rect"])
def test_newick_edge_table_path_lengths_and_internal_label(view):
    raw = "((A:0.1,B:0.2)99:0.3,__node_0:0.5);"
    tree = newick_table("tree.nwk", content_text=raw)
    assert tree.source_meta["tips"] == 3
    assert "99" in set(tree.df.node_label)
    assert "__node_0" not in set(tree.df.parent)
    stats, rows = render("annotated_tree", tree, view=view)
    assert stats["tips"] == 3
    assert {r["child"]: float(r["distance"]) for r in rows if r["is_tip"] == "1"} == pytest.approx(
        {"A": 0.4, "B": 0.5, "__node_0": 0.5}
    )


def test_tree_zero_signal_counts_as_an_annotation():
    tree = "parent,child,group,signal\nR,A,,0\nR,B,,3\nR,C,Root,\nR,D,,"
    stats, rows = render("annotated_tree", tree)
    assert stats["tips"] == 4 and stats["groups"] == 1
    assert stats["unannotated_tips"] == 1
    assert float(next(row["signal"] for row in rows if row["child"] == "A")) == 0


@pytest.mark.parametrize("raw", ["(A:1,B);", "(A:-1,B:2);", "((A,B),A);", "(A,B);(C,D);"])
def test_no_ambiguous_newick(raw):
    with pytest.raises(ValueError):
        newick_table("input.nwk", content_text=raw)


def test_non_overlapping_closed_windows_keep_zeros_and_unknowns():
    st, rows = render("genome_windows", "chrom,start,end,signal,length\n1,3,5,,5\n1,1,2,0,5")
    assert [r["observed"] for r in rows] == ["1", "0"]
    assert st["missing"] == 1 and st["full_lengths"]


def test_nx_at_exact_boundary_includes_ties_and_counts_each_assembly():
    st, rows = render(
        "assembly_nx", "assembly,contig,length_bp\nX,a,30\nX,b,50\nX,c,20\nY,a,10\nY,b,10", nx=80, log_y=True
    )
    assert st["continuity"]["X"] == {"N50": 50, "L50": 1, "N80": 30, "L80": 2}
    assert st["continuity"]["Y"]["L80"] == 2
    assert [r["contig"] for r in rows if r["nx_crossing"] == "1"] == ["a", "b"]


@pytest.mark.parametrize("n", [2, 3, 5, 7, 9])
def test_pan_and_core_match_all_material_subsets(n):
    rng = np.random.default_rng(301 + n)
    sets = [set(np.where(rng.random(50) < 0.54)[0]) | {60} for _ in range(n)]
    occupied = [sum(g in s for s in sets) for g in set.union(*sets)]
    _, rows = render(
        "pan_core_curve",
        "genomes,occupancy,families\n" + "\n".join(f"{n},{k},{occupied.count(k)}" for k in range(n, 0, -1)),
    )
    for m, r in enumerate(rows, 1):
        for fn, key in [(set.union, "expected_pan"), (set.intersection, "expected_core")]:
            expected = np.mean([len(fn(*subset)) for subset in combinations(sets, m)])
            assert float(r[key]) == pytest.approx(expected)


def test_haplotype_display_separates_missing_call_and_absent_pair():
    _, rows = render("haplotype_tile", "haplotype,marker,position,allele\n01,B,7,.\n01,A,3,T\n02,A,3,G")
    assert [(r["marker"], r["status"]) for r in rows] == [
        ("A", "called"),
        ("B", "missing"),
        ("A", "called"),
        ("B", "absent"),
    ]


def test_ld_incomplete_pairs_are_blank_not_zero():
    st, rows = render("ld_triangle", "marker_a,pos_a,marker_b,pos_b,r2\nB,6,C,8,0\nA,2,C,8,.5")
    assert st["missing_pairs"] == 1
    assert {(r["marker_a"], r["marker_b"]): r["r2"] for r in rows} == {
        ("A", "B"): "",
        ("A", "C"): "0.5",
        ("B", "C"): "0",
    }


def test_q_rows_ignore_numeric_metadata_and_repair_only_rounding():
    text = "sample,group,Q1,latitude,Q_2,year\n001,X,.32,38,.6796,2024\n002,X,.1,30,.9,2025"
    st, rows = render("ancestry_q", text, sort_q=False)
    assert st["components"] == 2 and rows[0]["sample"] == "001"
    assert float(rows[0]["input_sum"]) == pytest.approx(0.9996)
    assert float(rows[0]["Q:Q1"]) + float(rows[0]["Q:Q_2"]) == pytest.approx(1.0)


def test_regional_association_does_not_move_reference_or_fill_ld():
    text = "chrom,marker,position,pval,lead,r2\n7,B,9,1e-10,0,\n7,A,6,1e-4,1,1"
    st, rows = render("regional_assoc", text)
    assert st["lead"] == "A" and st["missing_ld"] == 1
    assert [float(r["minus_log10_p"]) for r in rows] == [4, 10]
    assert rows[1]["r2"] == ""
    ds = parse_delimited_text(text.replace("pval", "padj"))
    assert not auto_map_columns(CHART_SPEC_MAP["regional_assoc"], ds)["pval"]


def test_matrix_cell_states_and_adjacent_threshold():
    text = "row,column,size,color,padj\nA,1,0,0,0.05\nA,2,,1,.01\nB,2,3,-1,.05000000000000001"
    stats, rows = render("matrix_bubble", text)
    assert [r["status"] for r in rows] == ["zero", "incomplete", "absent", "observed"]
    assert [r["outlined"] for r in rows] == ["1", "", "", "0"]
    assert stats == {"cells": 2, "missing": 2, "zeros": 1, "outlined": 1}
    ds = parse_delimited_text(text.replace("padj", "pvalue"))
    assert not auto_map_columns(CHART_SPEC_MAP["matrix_bubble"], ds)["padj"]


def test_annotated_heatmap_z_uses_observed_cells_and_constant_rows():
    st, rows = render("annotated_matrix", "row,column,value,row_group\nA,x,1,X\nA,y,3,X\nB,y,7,Y\nB,x,,Y")
    assert st["constant_rows"] == 1 and st["missing"] == 1
    assert [r["plotted"] for r in rows] == ["-1", "1", "", "0"]
    assert [r["row_mean"] for r in rows] == ["2", "2", "7", "7"]


def test_exact_jaccard_cutoff_duplicates_and_disconnected_node():
    text = "term,gene_id,count\nA,g1,2\nA,g1,2\nA,g2,2\nB,g1,4\nB,g3,4\nB,g4,4\nB,g5,4\nC,g7,1"
    st, rows = render("enrichment_map", text, jaccard_pct=20)
    assert (st["edges"], st["isolates"], st["deduplicated"]) == (1, 1, 1)
    r = next(r for r in rows if r["kind"] == "pair" and r["shown"] == "1")
    assert (r["intersection"], r["union"], float(r["jaccard"])) == ("1", "5", 0.2)
    assert len([r for r in rows if r["kind"] == "term"]) == 3


def test_weighted_running_sum_ties_and_formula_safe_output():
    text = "gene_id,metric,hit\nA,1,0\n=demo,3,1\nB,1,1\nC,-2,0"
    st, rows = render("rank_enrichment", text)
    assert st["tied_scores"] == 1 and st["peak_rank"] == 1 and st["ES"] == 0.75
    assert [r["gene_id"] for r in rows] == ["'=demo", "A", "B", "C"]
    assert [float(r["running_es"]) for r in rows] == [0.75, 0.25, 0.5, 0.0]
    late, _ = render("rank_enrichment", "gene_id,metric,hit\na,2,0\nb,0,0\nc,-3,1", weight="equal")
    assert late["ES"] == -1


def test_concordance_respects_zero_and_both_tests_with_fractional_effect_cut():
    st, rows = render(
        "effect_concordance",
        "gene_id,effect_a,effect_b,padj_a,padj_b\na,.5,-1,.05,.05\nb,0,1,0,0\nc,.5,1,.05,.05000000000000001",
        effect_cut=0.5,
    )
    assert st["counts"]["Other"] == 2 and rows[0]["class"] == "Up / down"


def test_correlation_and_external_links_use_separate_domains():
    st, rows = render(
        "corr_links",
        "kind,source,target,coefficient,padj\npair,A,B,-.2,\npair,B,C,.6,\nlink,Z,A,.8,.05\nlink,Z,C,-.4,",
    )
    assert st["missing_pairs"] == 1
    assert {r["status"] for r in rows if r["kind"] == "link"} == {"pass", "unknown"}


def test_chord_flow_conservation_and_same_label_on_both_sides():
    st, rows = render("categorical_chord", "source,target,weight\nA,A,2\nA,A,1\nA,B,3\nB,B,4")
    assert (st["total"], st["flows"]) == (10, 3)
    assert [float(r["weight"]) for r in rows] == [3, 3, 4]
    assert rows[0]["source_sum"] == "6" and rows[-1]["target_sum"] == "7"


def test_network_comparison_uses_shared_coordinates_across_panels():
    _, rows = render("network_comparison", "source,target,condition,weight\nA,B,Wet,.4\nC,A,Dry,-.2")
    coords = []
    for r in rows:
        key = "source" if r["source"] == "A" else "target"
        coords.append((r[key + "_x"], r[key + "_y"]))
    assert len(coords) == 2 and len(set(coords)) == 1


def test_nested_treemap_respects_additive_areas():
    _, rows = render("nested_treemap", "parent,item,weight\nX,A,1\nX,B,3\nY,C,6")
    fractions = [float(r["width"]) * float(r["height"]) for r in rows]
    assert fractions == pytest.approx([float(r["weight"]) / 10 for r in rows])
    assert sum(fractions) == pytest.approx(1)


@pytest.mark.parametrize("mode", ["difference", "ratio", "log_ratio"])
def test_forest_reference_and_interval_inclusion(mode):
    st, rows = render("forest_interval", "label,estimate,low,high\nA,1,.9,2\nB,3,2,7", measure=mode)
    assert st["reference"] == int(mode != "difference")
    assert [int(r["contains_reference"]) for r in rows] == [int(mode != "difference"), 0]


def test_incomplete_pairs_missing_and_blank_and_reverse():
    text = "pair_id,condition,value\n01,A,1\n02,A,\n01,B,2\n03,B,4\n02,B,3"
    for reverse, delta in [(False, 1), (True, -1)]:
        st, rows = render("paired_change", text, reverse=reverse)
        assert st["complete_pairs"] == 1 and st["excluded_pairs"] == 2
        assert st["median_change"] == delta and float(rows[0]["difference"]) == delta
        assert all(not r["difference"] and r["included"] == "0" for r in rows[1:])


def test_ridge_bandwidth_and_integrated_density():
    st, rows = render("ridge_density", "group,value\nA,1\nA,2\nA,3\nB,100\nB,110\nB,140", normalize_peak=True)
    assert st["observations"] == 6
    for g in ("A", "B"):
        data = [row for row in rows if row["group"] == g]
        # Height is in lane-spacing units, independent of the integral of the density.
        assert max(float(r["plotted_height"]) for r in data) == pytest.approx(1.28)
        area = trapezoid([float(r["density"]) for r in data], [float(r["x"]) for r in data])
        assert area == pytest.approx(1, abs=0.002)
    assert float(rows[0]["bandwidth"]) == pytest.approx(3 ** (-0.2))


def test_right_continuous_cdf_keeps_ties():
    for view, expected in [("cdf", [0.5, 0.75, 1]), ("tail", [0.5, 0.25, 0])]:
        _, rows = render("ecdf", "group,value\nA,2\nA,2\nA,4\nA,7", view=view)
        assert [float(r["fraction"]) for r in rows] == expected
        assert rows[0]["ties"] == "2"


def test_ternary_vertices_and_mass_conservation():
    _, rows = render("ternary", "sample,part_a,part_b,part_c\nA,2,0,0\nB,0,3,0\nC,0,0,4\nD,1,1,2")
    assert [float(r["x"]) for r in rows] == [0, 1, 0.5, 0.5]
    assert float(rows[2]["y"]) == pytest.approx(math.sqrt(3) / 2)
    for r in rows:
        assert sum(float(r["fraction_" + k]) for k in "abc") == pytest.approx(1)


def test_marginal_histograms_preserve_endpoint_and_share_bins():
    _, rows = render("joint_marginal", "x,y,group\n0,4,A\n1,2,A\n2,2,B\n3,5,B\n3,5,B", bins=3)
    for axis in "xy":
        groups = [[r for r in rows if r["group"] == key and r["axis"] == axis] for key in "AB"]
        assert [sum(int(r["count"]) for r in data) for data in groups] == [2, 3]
        assert [r["left"] for r in groups[0]] == [r["left"] for r in groups[1]]
        assert [r["includes_right"] for r in groups[0]] == ["0", "0", "1"]


def test_reaction_norm_singletons_missing_combinations_and_standard_error():
    st, rows = render(
        "reaction_norm", "genotype,environment,replicate,value\nW,X,r1,1\nW,X,r2,3\nW,Y,r1,2\nZ,X,r1,3"
    )
    assert (st["singletons"], st["missing_cells"]) == (2, 1)
    assert rows[0]["mean"] == "2" and float(rows[0]["se"]) == 1
    assert all(r["se"] == "" for r in rows[1:])
    assert rows[-1]["n"] == "0" and not rows[-1]["mean"]


def test_field_coordinates_are_not_compressed_across_an_alley():
    st, rows = render("field_layout", "row,column,plot,block,value\n4,1,P1,B1,0\n4,3,P3,B2,")
    assert (st["plots"], st["vacant"], st["missing"]) == (2, 1, 1)
    assert [r["status"] for r in rows] == ["observed", "missing"]


@pytest.mark.parametrize(
    ("kind", "text", "error"),
    [
        ("cis_track", "gene_id,scanned_bp,position_bp,motif,category\nA,30,-31,X,Y", "interval"),
        ("cis_track", "gene_id,scanned_bp,position_bp,motif,category\nA,30,-10,X,Y\nA,30,,,", "no-hit"),
        ("locus_arrows", "region,gene_id,start,end,strand,family\nR,A,8,15,.,TF", "strand"),
        ("variant_lollipop", "variant,residue,length_aa,consequence,count\nA7G,7,6,S,1", "length"),
        ("sequence_logo", "position,A,C,G,T\n1,0,0,0,0", "positive"),
        ("annotated_tree", "parent,child\nR,A\nR,B\nX,Y\nY,X", "cycle"),
        ("annotated_tree", "parent,child\nR,A\nX,A", "duplicate"),
        ("genome_windows", "chrom,start,end,signal\nA,1,11,0\nA,11,20,0", "overlap"),
        ("assembly_nx", "assembly,contig,length_bp\nA,X,0", "integer"),
        ("pan_core_curve", "genomes,occupancy,families\n3,1,2\n3,3,1", "occupancy"),
        ("haplotype_tile", "haplotype,marker,position,allele\nA,X,1,A\nB,X,2,G", "inconsistent"),
        ("ld_triangle", "marker_a,pos_a,marker_b,pos_b,r2\nA,2,B,5,.6\nB,5,A,2,.4", "Duplicate"),
        ("ancestry_q", "sample,K1,K2\nA,.4,.54", "sum"),
        ("regional_assoc", "chrom,marker,position,pval,lead,r2\nA,X,1,0,1,1", "positive"),
        ("regional_assoc", "chrom,marker,position,pval,lead,r2\nA,X,1,.1,1,1\nA,Y,2,.2,1,1", "one reference"),
        ("matrix_bubble", "row,column,size,color\nA,X,-1,0", "size"),
        ("annotated_matrix", "row,column,value,row_group\nA,X,1,Y\nA,Z,2,B", "inconsistent"),
        ("enrichment_map", "term,gene_id,count\nA,G1,388\nB,G2,1", "unique genes"),
        ("rank_enrichment", "gene_id,metric,hit\nA,0,1\nB,1,0", "weights"),
        ("rank_enrichment", "gene_id,metric,hit\nA,1,1\nB,2,1", "non-hits"),
        ("effect_concordance", "gene_id,effect_a,effect_b,padj_a\nA,1,-1,.2", "both"),
        ("corr_links", "kind,source,target,coefficient\npair,A,B,.3\nlink,X,C,.7", "matrix variable"),
        ("categorical_chord", "source,target,weight\nA,B,0", "positive"),
        ("network_comparison", "condition,source,target,weight\nX,A,B,1\nX,B,A,2\nY,A,B,3", "duplicate"),
        ("nested_treemap", "parent,item,weight\nA,B,0", "positive"),
        ("forest_interval", "label,estimate,low,high\nA,2,1,1", "estimate"),
        ("paired_change", "pair_id,condition,value\nA,W,1\nA,W,2\nA,D,3", "duplicate"),
        ("ridge_density", "group,value\nX,1\nX,1\nX,1\nY,1\nY,2\nY,3", "variance"),
        ("ecdf", "group,value\nX,Inf", "value"),
        ("ternary", "sample,part_a,part_b,part_c\nA,0,0,0", "positive"),
        ("joint_marginal", "x,y\n1,not_a_number", "row"),
        ("reaction_norm", "genotype,environment,replicate,value\nA,X,1,2\nA,X,1,3\nB,Y,1,2", "duplicate"),
        ("field_layout", "row,column,plot,block,value\n1,2,P1,A,0\n1,2,P2,B,3", "duplicate"),
    ],
)
def test_invalid_scientific_inputs(kind, text, error):
    with pytest.raises(ValueError, match=error):
        render(kind, text)
