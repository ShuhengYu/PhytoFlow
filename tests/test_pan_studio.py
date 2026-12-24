"""The Studio must preserve precomputed values, vector elements and offline replay."""
import io
import os
import subprocess
import sys
import zipfile

from fastapi.testclient import TestClient
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from phytoflow.api.app import create_app
from phytoflow.charts.engine import ALL_RENDERERS
from phytoflow.charts.style import publication_rc
from phytoflow.research.figure_svg import static_svg


def test_runtime_source_without_zip_compatible_timestamp(tmp_path,monkeypatch):
    from phytoflow.charts import replay_files
    name="source.py"
    staged=tmp_path/"chart_sources"/name
    staged.parent.mkdir()
    staged.write_bytes(b"# chart source\n")
    # Some volumes cannot store pre-1980 times. Present that metadata only
    # for the staged file so the ZIP failure and recovery run on every OS.
    stat = os.stat

    def old_source(path, *args, **kwargs):
        info = stat(path, *args, **kwargs)
        if path == staged or path == str(staged):
            return os.stat_result((*info[:8], 0, info.st_ctime))
        return info

    monkeypatch.setattr(os, "stat", old_source)
    with pytest.raises(ValueError, match="1980"):
        zipfile.ZipInfo.from_file(staged)
    monkeypatch.setattr(sys,"frozen",True,raising=False)
    monkeypatch.setattr(sys,"_MEIPASS",str(tmp_path),raising=False)
    monkeypatch.setattr(replay_files,"SOURCES",[name])
    bundle=io.BytesIO()
    with zipfile.ZipFile(bundle,"w") as z:
        replay_files.add_runtime(z,dict(phytoflow_version="test",chart_id="pca_score"))
    with zipfile.ZipFile(bundle) as z:
        assert z.read("runtime/"+name)==staged.read_bytes()


@pytest.mark.parametrize("kind,name",[("pca_score","PCA"),("pcoa_plot","PCoA")])
def test_precomputed_scores_keep_axis_order_sign_and_scale(kind,name):
    data=pd.DataFrame(dict(sample=["s3","s1","s2","s4"],axis1=[0.,-2.,1.,8.],axis2=[1.,4.,8.,.01]))
    mapping={"sample":"sample","features":["axis1","axis2"]}
    options=dict(scores_only=True,show_labels=False,ellipse=False,scale=True,xlabel="First (62%)",ylabel="Second (14%)")
    with publication_rc():
        fig,stats=ALL_RENDERERS[kind](data,mapping,options)
        try:
            ax=fig.axes[0]
            assert stats["supplied_scores"]==name
            np.testing.assert_allclose(ax.collections[0].get_offsets(),data[["axis1","axis2"]].to_numpy())
            assert ax.get_xlabel()==options["xlabel"] and ax.get_ylabel()==options["ylabel"]
        finally:
            plt.close(fig)
    data.loc[1,"axis1"]=np.nan
    with pytest.raises(ValueError):
        ALL_RENDERERS[kind](data,mapping,options)


def test_vector_distance_order_large_panel_and_no_reclustering():
    n=86
    samples=[f"accession_{i:04}" for i in range(n)]
    d=np.abs(np.subtract.outer(np.arange(n),np.arange(n)))/n
    table=pd.DataFrame(d,columns=samples)
    table.insert(0,"material",samples)
    mapping=dict(row_id="material",values=samples)
    options=dict(preset="distance",cluster_rows=False,cluster_cols=False,width=14,height=14)
    with publication_rc():
        fig,stats=ALL_RENDERERS["cluster_heatmap"](table,mapping,options)
        try:
            assert stats["n_omitted"]==0 and stats["rows"]==stats["cols"]==n
            ax=fig.axes[0]
            assert not ax.images
            np.testing.assert_allclose(np.asarray(ax.collections[0].get_array()).reshape(d.shape),d)
            data=io.BytesIO()
            fig.savefig(data,format="svg")
            svg=data.getvalue()
            assert b"<image" not in svg and svg.count(b"<path")>=n*n
            assert not static_svg(svg.decode()).raster
        finally:
            plt.close(fig)
    with pytest.raises(ValueError):
        ALL_RENDERERS["cluster_heatmap"](table,mapping,dict(options,cluster_cols=True))
    with pytest.raises(ValueError):
        ALL_RENDERERS["cluster_heatmap"](table.iloc[::-1],mapping,options)


@pytest.mark.parametrize("position", ["auto", "right", "bottom"])
def test_stratified_enrichment_color_scale_is_vector(position):
    frame = pd.DataFrame(dict(term=["GO:0006950", "GO:0008150", "ath04075"],
                              ratio=[0.15, 0.75, 0.26], count=[13, 62, 21],
                              padj=[0.001, 0.04, 1.0]))
    with publication_rc():
        fig, stats = ALL_RENDERERS["enrich_bubble"](
            frame, {key: key for key in frame}, dict(style="bubble", legend_pos=position))
        try:
            assert stats["n_terms"] == 3
            np.testing.assert_allclose(fig.axes[0].collections[0].get_array(),
                                       -np.log10([0.001, 1.0, 0.04]))
            assert len(fig.axes) >= 2
            target = io.BytesIO()
            fig.savefig(target, format="svg")
            assert not static_svg(target.getvalue().decode()).raster
            assert b"<image" not in target.getvalue()
        finally:
            plt.close(fig)


def test_exclusive_counts_weight_intersections_and_sets():
    table=pd.DataFrame(dict(groups=[19,10,3],B=[1,0,1],A=[1,1,0],C=[0,1,0]))
    opts=dict(patterns=True)
    with publication_rc():
        fig,stats=ALL_RENDERERS["upset_plot"](table,{"sets":list(table)},opts)
        try:
            assert stats["n_sets"]==3 and stats["n_intersections"]==3
            assert [p.get_height() for p in fig.axes[0].patches]==[19,10,3]
            assert [p.get_width() for p in fig.axes[1].patches]==[22,29,10]
        finally:
            plt.close(fig)
    with pytest.raises(ValueError):
        ALL_RENDERERS["upset_plot"](table,{"sets":["B","A","C"]},opts)


def test_chart_bundle_replays_supplied_scores_without_checkout(tmp_path):
    client=TestClient(create_app(data_dir=tmp_path/"data"))
    chart="pcoa_plot"
    ds=client.post("/api/charts/parse",json=dict(chart_id=chart,filename="axis.tsv",
        content_text="sample\taxis1\taxis2\ns3\t-3\t2\ns1\t-2\t1\ns2\t4\t1.5\ns4\t1\t-4.5\n",
        encoding="utf-8",source_kind="upload"))
    assert ds.status_code==200,ds.text
    render=client.post("/api/charts/render",json=dict(chart_id=chart,dataset_id=ds.json()["dataset_id"],
        mapping=dict(sample="sample",features=["axis1","axis2"]),options=dict(scores_only=True,ellipse=False,dpi=100)))
    assert render.status_code==200,render.text
    links=render.json()["files"]
    svg=client.get(links["svg"]).content
    assert b"<image" not in svg
    archive=client.get(links["zip"]).content
    assert client.post("/api/charts/reopen",content=archive).status_code==200
    restore=tmp_path/"replay"
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        assert "runtime/phytoflow/comparative/pan_views.py" in z.namelist()
        assert "runtime/phytoflow/comparative/schema.json" in z.namelist()
        z.extractall(restore)
    launch=subprocess.run([sys.executable,"-I","-B","reproduce_chart.py"],cwd=restore,
                          capture_output=True,timeout=110)
    assert launch.returncode==0,launch.stderr.decode("utf-8",errors="replace")[-1600:]
    files=list((restore/"reproduced").glob("*.svg"))
    assert len(files)==1 and b"<image" not in files[0].read_bytes()
