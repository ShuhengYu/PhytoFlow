"""Regression, independent small-case checks and rejection boundaries for the pan workspace."""
import csv
import hashlib
import io
import itertools
import json
import zipfile

import numpy as np
import pytest
from fastapi import HTTPException
from scipy.spatial.distance import pdist, squareform
from scipy.stats import hypergeom
from phytoflow.api.research import analyse, restore_inputs
from phytoflow.comparative.formats import check
from phytoflow.evolution.worker import cafe_screen
from phytoflow.research.genomes import pan, species_copies
from phytoflow.research.pan_heaps import power_fit
from phytoflow.research.pan_structure import tree_result
from phytoflow.research.tables import Inputs, Report, PanOptions

TABLE=("group_id\tA\tB\tC\tD\tOut\n"
       "g1\t1\t2\t2\t1\tNA\n"
       "g2\t1\t1\t1\t0\t0\n"
       "g3\t1\t1\t0\t0\t1\n"
       "g4\t0\t0\t1\t1\t3\n"
       "g5\t0\t0\t0\t1\t0\n"
       "g6\t0\t0\t0\t1\t2\n"
       "g7\tNA\t0\t0\t0\t1\n"
       "g8\t0\t0\t0\t0\t1\n")
MAT=np.array([[1,2,2,1],[1,1,1,0],[1,1,0,0],[0,0,1,1],[0,0,0,1],[0,0,0,1]])
SETTINGS=dict(heaps=True,structure=True,permutations=20,bootstrap=24,seed=419,top=3)
def req(**opt):
    return Inputs(analysis="pan",primary=TABLE,exclude="Out",soft=.75,pan_options={**SETTINGS,**opt})
def run(inp):
    return pan(inp,Report())["plot"]["analyses"]

def test_heaps_means_enumeration_seed_and_scoped_export():
    inp=req()
    a=run(inp)
    assert (a["eligible"],a["excluded_missing"],a["excluded_zero"],a["outgroup"])==(6,1,1,1)
    h=a["heaps"]
    assert h==run(inp)["heaps"] and h!=run(req(seed=420))["heaps"]
    y=[np.any(MAT[:,order],axis=1).sum() for order in itertools.permutations(range(4))]
    assert set(y)=={6}
    exact=[np.mean([np.any(MAT[:,order],axis=1).sum() for order in itertools.combinations(range(4),n)])
           for n in range(1,5)]
    np.testing.assert_allclose([t["exact_pan"] for t in h["curve"]],exact)
    np.testing.assert_allclose([t["exact_new"] for t in h["curve"]],np.diff(exact,prepend=0))
    assert h["curve"][0]["exact_new_fit"] is None and h["curve"][-1]["permutation_pan"]==6
    for item in h["fits"]:
        k=item["method"]+"_"+item["target"]
        obs=[r[k] for r in h["curve"][item["first_n"]-1:]]
        fit=[r[k+"_fit"] for r in h["curve"][item["first_n"]-1:]]
        assert item["sse"]==pytest.approx(sum((u-v)**2 for u,v in zip(obs,fit)))
        assert item["bootstrap_unit"]==("group" if item["method"]=="exact" else "order")
    raw=analyse("pan",inp.model_dump_json().encode(),True).body
    assert restore_inputs(raw)==inp.model_dump()
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert not z.testzip()
        meta=json.loads(z.read("manifest.json"))
        assert meta["pan_options"]["seed"]==419 and meta["pan_methods"]==a["methods"]
        assert meta["input_sha256"]["primary"]==hashlib.sha256(TABLE.encode()).hexdigest()
        assert {"distance.tsv","tree.nwk","heaps_fit.tsv","heaps_curve.tsv","analysis_scope.tsv",
                "ordination.tsv","eigenvalues.tsv","intersections.tsv"}<=set(z.namelist())


def test_exact_powers_and_degenerate_increment():
    x=np.arange(1,61,dtype=float)
    for exponent in (.2,1,2.5):
        result=power_fit(400*x**(-exponent),True)
        assert result["exponent"]==pytest.approx(exponent,abs=1e-6)
        assert result["scale"]==pytest.approx(400)
        assert result["r2"]==pytest.approx(1)
        if exponent==1:
            assert result["exponent"]==1.0
    assert power_fit([8,0,0,0],True) is None
    assert power_fit([8,1,0,0],True) is None
    inp=Inputs(analysis="pan",primary="ID,A,B,C,D\nx,1,1,1,1",pan_options=SETTINGS)
    a=run(inp)
    assert a["heaps"]["fits"][0]["gamma"]==0 and a["heaps"]["fits"][0]["r2"] is None
    assert a["heaps"]["fits"][1]["alpha"] is None
    assert a["heaps"]["fits"][1]["direction"]=="undetermined"
    assert all(r[1:]==[None]*4 for r in a["structure"]["ordination"])
    json.dumps(a,allow_nan=False)


@pytest.mark.parametrize("metric,tree",[("jaccard","upgma"),("bray_curtis","nj")])
def test_distances_scores_and_exclusive_intersections(metric,tree):
    s=run(req(distance=metric,tree=tree))["structure"]
    dist=squareform(pdist(MAT.T if tree=="nj" else MAT.T>0,metric=metric.replace("_","")))
    np.testing.assert_allclose(s["matrix"],dist,atol=1e-14)
    assert sorted(s["tree"]["order"])==list(range(4)) and s["tree"]["newick"].endswith(";")
    assert s["sets"]["patterns"]==5 and s["sets"]["top"][0][1:]==[2,1,"0001"]
    assert s["sets"]["remaining"]==2 and s["names"]==list("ABCD")
    h=np.eye(4)-.25
    np.testing.assert_allclose([r["eigenvalue"] for r in s["pcoa"]],
                               np.linalg.eigvalsh(-.5*h@(dist**2)@h)[::-1],atol=1e-12)
    x=MAT.T-MAT.T.mean(0)
    u,d,_=np.linalg.svd(x,full_matrices=False)
    scores=np.array([r[1:3] for r in s["ordination"]])
    np.testing.assert_allclose(np.abs(scores),np.abs((u*d)[:,:2]),atol=1e-12)
    assert all(0<=sum(row["fraction"] or 0 for row in s[k])<=1.0000001 for k in ("pca","pcoa"))
    json.dumps(s,allow_nan=False)


def test_quoted_newick_negative_limb_distinct_from_zero():
    D=np.array([[0.,.1,.9],[.1,0.,.1],[.9,.1,0.]])
    t=tree_result(D,"nj",["a","b:1","c's"])
    assert "'b:1'" in t["newick"] and "'c''s'" in t["newick"] and t["negative"]==1


@pytest.mark.parametrize("kw",[dict(seed=0),dict(bootstrap=1),dict(structure=1),dict(tree="ward"),
                               dict(permutations=501),dict(top=101),dict(distance="euclidean"),dict(invalid=True)])
def test_options_reject_invalid_values(kw):
    with pytest.raises(ValueError):
        PanOptions(**kw)


@pytest.mark.parametrize("text,flags",[
    ("ID,A,B\nx,1,0",dict(heaps=True)),
    ("ID,A,B\nx,NA,1\ny,0,0",dict(structure=True)),
    ("ID,A,B,C\nx,0,1,0",dict(structure=True)),
    ("ID,A,B\nx,1,1",dict(structure=True,distance="bray_curtis")),
    ("ID,A,B\nx,1,2",dict(structure=True,mapping="gene_id\tgroup_id\na\tx")),
    ("ID,A,B\nx,1,2",{}),
    ("ID,A,B\nx,1,1\nx,1,2",dict(structure=True)),
])
def test_empty_uninformative_or_wrong_combination(text,flags):
    with pytest.raises(ValueError):
        run(Inputs(primary=text,pan_options=flags))


def test_pav_blocked_even_if_binary_type_is_misdeclared(tmp_path):
    for tag in ("presence","copies"):
        i=Inputs(primary="id,A,B,C\na,1,0,1\nb,0,1,1",analysis="pan",matrix_type=tag,
                 pan_options={"structure":True,"distance":"bray_curtis"})
        with pytest.raises(ValueError):
            species_copies(i)
        with pytest.raises(ValueError):
            run(i)
    counts=tmp_path/"families.tsv"
    counts.write_text("Desc\tFamily ID\tA\tB\tC\nx\tg1\t1\t1\t1\n",encoding="utf8")
    with pytest.raises(ValueError,match="PAV"):
        cafe_screen(counts,"((A:1,B:1):1,C:2);",0)
    with pytest.raises(HTTPException):
        analyse("panfamily",json.dumps({"primary":"x","pan_options":SETTINGS}),False)

FEATURES="gene_id\tlength_bp\texon_count\nA\t9\t2\nB\t13\tNA\nC\t32\t2\nD\tNA\t2\nE\t40\t2\nX\t81\t3\nF\t9\t9\n"
MAPPING="gene_id\tgroup_id\nA\tg1\nB\tg1\nC\tg2\nD\tg3\nE\tg5\nF\tg7\n"
TERMS=("gene_id\tterm_id\tterm_name\tontology\n"
       "A\tGO:0001000\tterm\tGO_BP\nB\tGO:0001000\tterm\tGO_BP\n"
       "A\tGO:0008150\troot\tGO_BP\nC\tGO:0001001\ttwo\tGO_CC\n"
       "D\tGO:0001001\ttwo\tGO_CC\nE\tGO:0001000\tterm\tGO_BP\n"
       "A\tath00010\ta\tKEGG\nD\tath00011\tb\tKEGG\n")
def test_group_level_strata_and_full_bh_universe():
    i=req(heaps=False,structure=False,features=FEATURES,mapping=MAPPING,terms=TERMS)
    a=run(i)
    assert a["joins"][0]["reasons"]=={"unmapped_gene":1,"uncertain":1}
    assert a["joins"][0]["matched_groups"]==4
    summary=a["features"]["summary"]
    assert summary[0]["median"]==11 and summary[0]["observed"]==1
    assert summary[2]["observed"]==0 and summary[2]["median"] is None
    tests=a["features"]["tests"]
    assert len(tests)==14 and tests[0]["method"]=="exact_permutation"
    assert tests[1]["method"]=="not_estimable" and tests[1]["padj"] is None
    assert tests[2]["method"]=="exact_permutation" and tests[2]["pvalue"]==1
    info=a["enrichment"]["summary"]
    assert info[0]["background"]==4 and info[0]["enrichment_tested_terms"]==2
    assert info[0]["enrichment_hit_terms"]==1 and info[5]["status"]=="no_contrast"
    assert info[5]["enrichment_tested_terms"] is None
    with zipfile.ZipFile(io.BytesIO(analyse("pan",i.model_dump_json(),True).body)) as z:
        full=list(csv.DictReader(io.StringIO(z.read("enrichment.tsv").decode()),delimiter="\t"))
        assert len(full)==12 and not any(r["term_id"]=="GO:0008150" for r in full)
        for r in full:
            M,K,N,k=[int(r[col]) for col in ("M","bg_count","N","count")]
            assert float(r["pvalue"])==pytest.approx(hypergeom.sf(k-1,M,K,N))
        core=[r for r in full if r["database"]=="GO" and r["stratum"]=="core"]
        assert {float(r["padj"]) for r in core}=={1.0}
        assert z.read("inputs/terms.tsv")==TERMS.encode()
        assert set(json.loads(z.read("manifest.json"))["input_sha256"])=={"primary","features","terms","mapping"}

@pytest.mark.parametrize("options",[
    {"features":"group_id\tx\ng1\tNA"},
    {"features":"gene_id\tlength_bp\nXX\t2"},
    {"features":FEATURES,"mapping":MAPPING+"A\tg2\n"},
    {"features":FEATURES+"A\t123\t3\n","mapping":MAPPING},
    {"features":"group_id\texon_count\ng1\t1.4"},
    {"features":"group_id\tgene_id\ng1\t1"},
    {"terms":TERMS.replace("GO:0001001\ttwo","GO:0001000\ttwo"),"mapping":MAPPING},
    {"terms":"group_id\tterm_id\tterm_name\tontology\ng1\tGO:0008150\troot\tGO_BP"},
    {"terms":"group_id\tterm_id\tterm_name\tontology\ng1\tfake\tbad\tunknown"},
    {"terms":" "},
    {"mapping":MAPPING,"features":"group_id\tq\ng1\t2"},
])
def test_unusable_attachments_are_not_ignored(options):
    with pytest.raises(ValueError):
        run(req(heaps=False,structure=False,**options))


@pytest.mark.parametrize("kind,text",[
    ("pan_scores","sample\taxis1\taxis2\na\t0\t3\nb\t2\t3\nc\t1\tNA"),
    ("pan_distances","material\tA\tB\nA\t0\t.3\nB\t.1\t0\n"),
    ("pan_distances","material\tA\tB\nB\t0\t.3\nA\t.3\t0\n"),
    ("pan_intersections","groups\tA\tB\n3\t1\t0\n2\t1\t0"),
    ("pan_intersections","groups\tA\tB\n4\t0\t0"),
    ("pan_intersections","groups\tA\tB\n2\tNA\t1"),
    ("pan_intersections","groups\tA\tB\n2\t2\t1"),
])
def test_studio_rejects_ambiguous_projections(kind,text):
    with pytest.raises(ValueError):
        check(kind,text)


@pytest.mark.parametrize("kind,text",[
    ("pan_scores","sample\taxis1\taxis2\na\t0\t3\nb\t2\t3\nc\t1\t-2"),
    ("pan_distances","material\tA\tB\nA\t0\t.3\nB\t.3\t0\n"),
    ("pan_intersections","groups\tA\tB\n3\t1\t0\n2\t1\t1"),
    ("pan_features",FEATURES),("pan_map",MAPPING),("pan_terms",TERMS),
])
def test_formats_share_production_checks(kind,text):
    assert check(kind,text)["records"]==len(text.strip().splitlines())-1
