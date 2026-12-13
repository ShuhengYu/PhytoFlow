"""Offline PhytoFlow/TBtools-II comparison. Use only a locally installed TBtools-II."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
from xml.etree import ElementTree as ET

import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from phytoflow import __version__
from phytoflow.core.de_table import read_de_table, significant
from phytoflow.core.gf_report_builder import plot_linked_expression_heatmap
from phytoflow.charts.renderers_advanced import render_venn_petal
from matplotlib import pyplot as plt


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def read(path):
    with path.open(encoding='utf-8-sig') as f:
        rows = list(csv.reader(f, delimiter='\t'))[1:]
    data = {r[0]: r[1:] for r in rows}
    if len(data) != len(rows):
        raise ValueError("Nonunique gene identifiers")
    return data


def metrics(mat, effects, threshold):
    zero = {k for k, row in mat.items() if not any(map(float, row))}
    ok = {k:float(r[3]) for k,r in effects.items() if r[7]=='ok' and float(r[6]) < .05}
    return [len(mat), len(zero), sum(r[7]!='ok' for r in effects.values()),
            sum(x>=threshold for x in ok.values()), sum(x<=-threshold for x in ok.values())]


def check_bars(path, ids, effects, cutoff):
    """Read exported bars in plotting order. Expect one bar per input member."""
    axis = ET.parse(path).find(".//*[@id='axes_2']")
    colors = ('e64b35', '3c5488', 'cbd5e1', 'e2e8f0')
    actual = [c for shape in axis.iter() for c in colors if 'fill: #'+c in shape.get('style','').lower()]
    expected = []
    for gene in ids:
        row = effects[gene]
        if row[7]!='ok':
            expected.append(colors[3])
        elif float(row[6])>=.05 or abs(float(row[3]))<cutoff:
            expected.append(colors[2])
        else:
            expected.append(colors[int(float(row[3])<0)])
    assert actual==expected, (path.name,len(actual),len(expected))


def run(tb, out, overlap_refits=None):
    snap = json.loads((ROOT/'docs/review_v0.5.1/validation.json').read_text())
    ref = overlap_refits or ROOT/'case_studies/v051_refit1'
    jobs = {p.parent.name[-6:]:p for p in (ROOT/'case_studies/sprint_b_revalidation').glob('jobs_store*/jobs/*/results')}
    jar = next(tb.glob('TBtools*.jar'))
    jre = tb/'jre/bin'
    command = [str(jre/'java'),'-Djava.awt.headless=true','-cp',os.pathsep.join([str(out),str(jar)]),'TBCompare']
    subprocess.run([str(jre/'javac'),'-cp',str(jar),'-d',str(out),str(Path(__file__).with_name('TBCompare.java'))],check=True)
    receipt = dict(phytoflow=__version__, system=platform.platform(), python=platform.python_version(),
                   jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),
                   java=subprocess.check_output([str(jre/'java'),'-version'],stderr=subprocess.STDOUT,text=True).splitlines()[0],
                   families=[], overlaps=[])
    def invoke(folder, *params):
        with (folder/'log.txt').open('wb') as log:
            subprocess.run([*command,str(folder),*params],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=120)
    families = zip(snap['family'], ('4cf09a','7c7a66','e75a3e','e75a3e'),strict=True)
    for family,key in (() if overlap_refits else families):
        d = out/family['name']
        d.mkdir()
        source = jobs[family['id']]/'family_members.tsv'
        assert sha(source)==family['sha256']
        members = pd.read_csv(source,sep='\t')
        ids = members.gene_id.tolist()
        (d/'members.txt').write_text('\n'.join(ids)+'\n')
        for f in ('counts_matrix.tsv','deg_results.tsv'):
            p = ref/key/f
            shutil.copyfile(p if p.exists() else jobs[key]/f,d/f)
        counts,deg = d/'counts_matrix.tsv',d/'deg_results.tsv'
        meta=snap['refit']['jobs'][key]
        assert sha(counts)==meta['counts_sha256'] and sha(deg)==meta['de_sha256']
        invoke(d,'join',str(d))
        mat = read(d/'tb_counts_matrix.tsv')
        effects = read(d/'tb_deg_results.tsv')
        for actual,p in [(mat,counts),(effects,deg)]:
            original=read(p)
            assert actual=={g:original[g] for g in ids},(family['name'],len(actual))
        trials=[]
        groups=json.loads((jobs[key]/'sample_groups.json').read_text())
        for i,cutoff in enumerate((1,2,1)):
            (d/'reproducibility_bundle.json').write_text(json.dumps({'parameters':{'log2fc_threshold':cutoff,'padj_threshold':.05}}))
            files,pf = plot_linked_expression_heatmap(counts,deg,groups,members,ids,d/f'pass_{i}')
            check_bars(files['svg'],ids,effects,cutoff)
            observed=[pf[k] for k in ('matched_genes','all_zero_genes','untested_genes','family_deg_up','family_deg_down')]
            oracle = metrics(mat,effects,cutoff)
            assert observed==oracle,(observed,oracle)
            trials.append(observed)
        assert trials[0]==trials[2]==[family[k] for k in ('matched','zero','untested','up','down')]
        assert (d/'pass_0.png').read_bytes()==(d/'pass_2.png').read_bytes()
        assert sha(deg)==meta['de_sha256'] and sha(counts)==meta['counts_sha256']
        receipt['families'].append(dict(name=family['name'],refit=key,table_rows_equal=True,
                                          tb_rows=len(mat),pf_and_external_summary=trials,
                                          restored_png=True,checked_bars=3*len(ids)))
        print(family['name'],trials,flush=True)
    for i,pair in enumerate(snap['compare']):
        d=out/f'pair{i}'
        d.mkdir()
        sets={}
        for group,k in zip('AB', (pair['a'],pair['b'])):
            p=ref/k/'deg_results.tsv'
            assert sha(p)==snap['refit']['jobs'][k]['de_sha256']
            df=read_de_table(p)
            sets[group]=sorted(df.loc[significant(df,1,.05),'gene_id'])
            (d/f'{group}.txt').write_text('\n'.join(sets[group])+'\n')
        invoke(d,'venn')
        a,b=map(set,sets.values())
        for name,expected in [('A',a-b),('B',b-a),('AB',a & b)]:
            assert set((d/f'tb_{name}.txt').read_text().splitlines())==expected
        table=pd.DataFrame({n:pd.Series(rows) for n,rows in sets.items()})
        fig,stats=render_venn_petal(table,{'sets':['A','B']},{})
        display=[int(t.get_text()) for t in fig.axes[0].texts if t.get_text().isdigit()]
        fig.savefig(d/'venn.svg')
        plt.close(fig)
        assert display==[len(a-b),len(b-a),len(a & b)]
        assert stats['core_shared']==pair['shared']==len(a & b)
        receipt['overlaps'].append(dict(species=pair['species'],pair=pair['route'],pf_display=display,
                                       tb_ids_equal=True,shared=stats['core_shared'],union=len(a|b)))
    return receipt


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('installation',type=Path)
    ap.add_argument('report',type=Path)
    ap.add_argument('--overlap-refits',type=Path,help='Repeat only Table 2 overlaps using replay_v051.py output')
    args=ap.parse_args()
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    with tempfile.TemporaryDirectory() as tmp:
        result=run(args.installation.resolve(),Path(tmp),args.overlap_refits)
    args.report.parent.mkdir(exist_ok=True,parents=True)
    args.report.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
