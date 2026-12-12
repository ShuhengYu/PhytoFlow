"""Revalidate only the archived plant comparisons. Run from a fresh directory on the original server."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parent


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(2**20), b''):
            h.update(chunk)
    return h.hexdigest()


def calls(p):
    with p.open() as f:
        return {r['gene_id']:1 if float(r['log2FoldChange'])>0 else -1
                for r in csv.DictReader(f,delimiter='\t')
                if r['de_status']=='ok' and float(r['padj'])<.05 and abs(float(r['log2FoldChange']))>=1}


def compare(key, p):
    orig = refits/key/'deg_results.tsv'
    expect = snapshot['refit']['jobs'][key]['de_sha256']
    assert digest(orig)==expect
    a,b = calls(orig),calls(p)
    return dict(key=key, old=len(a), new=len(b), lost=len(a.keys()-b.keys()), gained=len(b.keys()-a.keys()),
                reversed=sum(a[k]!=b[k] for k in a.keys()&b.keys()), same_table=digest(p)==expect,sha256=digest(p))


def run(key):
    old = jobs/snapshot['refit']['jobs'][key]['source']
    cfg=json.loads((old/'job_config.json').read_text())
    out=root/key
    out.mkdir()
    start=time.time()
    cfg.update(work_dir=str(out),job_id='cold_'+key,job_name='Plant replay '+key,app_version='0.5.2',
               resume=False,r_script_path=str(root/'run_deseq2_enrich.R'))
    assert cfg['input_type']=='fastq' and cfg['threads']<=8 and cfg['de_method']=='deseq2'
    path=out/'job_config.json'
    path.write_text(json.dumps(cfg,indent=2))
    with (out/'runner.log').open('w') as log:
        subprocess.run([sys.executable,'-u',str(root/'run_rnaseq_remote.py'),'--config',str(path)],
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    results=out/'results'
    before=json.loads((old/'results/reproducibility_bundle.json').read_text())['input_checksums']
    bundle=json.loads((results/'reproducibility_bundle.json').read_text())
    now=bundle['input_checksums']
    fq={k:v for k,v in before.items() if k.endswith('.fastq.gz')}
    assert len(fq)==12 and all(v==now[k] for k,v in fq.items())
    counts=results/'counts_matrix.tsv'
    counts_hash=digest(counts)
    summary=dict(key=key,resume=False,threads=cfg['threads'],fq_checked=len(fq),same_inputs=before==now,
                 counts_sha256=counts_hash, same_counts=counts_hash==snapshot['refit']['jobs'][key]['counts_sha256'],
                 elapsed_seconds=round(time.time()-start,2),deseq2=compare(key,results/'deg_results.tsv'))
    if key in ('4cf09a','7c7a66'):
        ekey={'4cf09a':'0ab05e','7c7a66':'ed41a2'}[key]
        new=out/'edge.tsv'
        r=Path(cfg['conda_base'])/'envs'/cfg['r_env']/'bin/Rscript'
        with (out/'edge.log').open('w') as log:
            subprocess.run([str(r),'--vanilla',cfg['r_script_path'],str(counts),cfg['sample_sheet'],cfg['control_group'],
                            cfg['treatment_group'],'edger','1','0.05','NONE',str(new),str(out/'edge_enrich.tsv')],
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        summary['edger']=compare(ekey,new)
    (out/'summary.json').write_text(json.dumps(summary,indent=2))
    print(summary,flush=True)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Use python cold_replay.py JOBS REFITS with assertions enabled.")
    snapshot = json.loads((root/'validation.json').read_text())
    jobs, refits = map(Path,sys.argv[1:])
    os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
    assert digest(root/'run_deseq2_enrich.R')==snapshot['refit']['engine_sha256']
    failures = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures={k:pool.submit(run,k) for k in ('4bd7d6','c7b73b','7c7a66','4cf09a')}
        for k,f in futures.items():
            try: f.result()
            except Exception as error:
                failures.append(k)
                print(k,str(error),flush=True)
    if failures:
        raise SystemExit("Incomplete replays: "+", ".join(failures))
