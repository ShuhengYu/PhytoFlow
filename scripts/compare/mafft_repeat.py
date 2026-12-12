"""Repeat only the manuscript's Arabidopsis WRKY alignment with fixed FASTA bytes."""
from pathlib import Path
import hashlib
import subprocess as sp
import json
import csv
import os
import sys
from itertools import combinations

def fasta(p):
    seqs={}
    for line in p.read_text().splitlines():
        if line.startswith('>'):
            item=line[1:].split()[0]
            assert item not in seqs
            seqs[item]=''
        elif line:
            seqs[item]+=line.strip()
    return seqs

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def pairs(seq, ids):
    # Mirror the nearest-neighbour rule. Validate against both original pair tables before using it.
    best={k:(0,None) for k in ids}
    for x,y in combinations(ids,2):
        aligned=[(a,b) for a,b in zip(seq[x],seq[y]) if '-' not in (a,b)]
        if len(aligned)<30:
            continue
        pct=sum(a==b for a,b in aligned)/len(aligned)*100
        for a,b in ((x,y),(y,x)):
            if pct>best[a][0]:
                best[a]=(pct,b)
    return {tuple(sorted((x,y))) for x,(p,y) in best.items() if p>=35}

def run(archive, mafft, output):
    jobs=[next(archive.glob('*_'+k)) for k in ['406d47','fd78c1']]
    files=[j/'family_proteins.fa' for j in jobs]
    assert digest(files[0])==digest(files[1])
    source=fasta(files[0])
    assert len(source)==72
    env=dict(os.environ,PATH=str(mafft.parent)+':'+os.environ['PATH'])
    report={'input_sha256':digest(files[0]),'n':len(source),'version':sp.check_output(
        [str(mafft),'--version'],stderr=sp.STDOUT,env=env,text=True).strip(),'runs':[]}
    observed=[]
    def collect(path,group,index):
        data=fasta(path)
        assert {k:v.replace('-','') for k,v in data.items()}==source
        lengths=set(map(len,data.values()))
        assert len(lengths)==1
        result=pairs(data,list(source))
        observed.append(result)
        report['runs'].append(dict(group=group,index=index,sha256=digest(path),columns=lengths.pop(),pairs=len(result),
            shared_with_first=len(result & observed[0]),pair_digest=hashlib.sha256(json.dumps(sorted(result)).encode()).hexdigest()))
        return result

    for i,j in enumerate(jobs):
        expected=collect(j/'family_mafft.fa','archive',i+1)
        with (j/'results/kaks_pairs.tsv').open() as f:
            assert {tuple(sorted((r['gene_1'],r['gene_2']))) for r in csv.DictReader(f,delimiter='\t')}==expected
    groups={'one':['--thread','1'],'four':['--thread','4'],'four_serial_refinement':['--thread','4','--threadit','0']}
    report['flags']=groups
    for i in range(1,4):
        for group,params in groups.items():
            p=output/f'{group}.{i}.fa'
            with p.open('xb') as dest, p.with_suffix('.log').open('wb') as log:
                sp.run([str(mafft),'--auto',*params,str(files[0])],env=env,stdout=dest,stderr=log,check=True)
            collect(p,group,i)
            print(report['runs'][-1],flush=True)
            (output/'repeat.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Assertions required")
    run(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path.cwd())
