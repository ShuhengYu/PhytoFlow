"""Compare complete PhytoFlow and gffread exon interval sets on the two manuscript references."""
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess as sp
import sys
import tempfile


def intervals(gtf, feature='exon'):
    result=collections.defaultdict(list)
    with gtf.open() as stream:
        for line in stream:
            if line.startswith('#'):
                continue
            row=line.rstrip().split('\t')
            if row[2]==feature:
                tx=re.search(r'transcript_id "([^"]+)"',row[8])[1]
                result[tx].append((row[0],row[6],int(row[3]),int(row[4])))
    return {tx:sorted(segs) for tx,segs in result.items()}


def compare(folder, exe, flags):
    cfg=json.loads((folder/'job_config.json').read_text())
    src=Path(cfg['annotation_gff'])
    audit=folder/'ref_clean/transcript_audit.tsv'
    with audit.open() as f:
        sources={r['transcript_id']:r['exon_source'] for r in csv.DictReader(f,delimiter='\t')}
    pf=intervals(folder/'ref_clean/cleaned.gtf')
    assert pf.keys()==sources.keys()
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        raw=Path(tmp)/'source.gff3'
        target=Path(tmp)/'output.gtf'
        with gzip.open(src,'rb') as i, raw.open('wb') as o:
            shutil.copyfileobj(i,o)
        with (folder/('forced.log' if flags else 'standard.log')).open('wb') as log:
            sp.run([exe,str(raw),'-T',*flags,'-o',str(target)],check=True,stderr=log)
        other=intervals(target)
        cds=intervals(target,'CDS')
    count=collections.Counter()
    missing=[]
    for tx in sorted(pf):
        if tx not in other:
            status='absent'
        elif pf[tx]==other[tx]:
            status='equal'
        else:
            status='different'
        count[sources[tx]+'_'+status]+=1
        if status!='equal':
            missing.append(tx)
    (folder/('forced_diff.txt' if flags else 'standard_diff.txt')).write_text('\n'.join(missing))
    return dict(source=src.name,sha256=hashlib.sha256(src.read_bytes()).hexdigest(),phytoflow=len(pf),gffread=len(other),
                extra_in_gffread=len(other.keys()-pf.keys()),same=len(pf)-len(missing),by_origin=dict(count),
                gffread_cds=len(cds), combined_ids=len(set(cds)|set(other)),
                missing_exon_with_cds=sum(tx in cds and tx not in other for tx in pf),
                same_with_cds_fallback=sum(other.get(tx,cds.get(tx))==pf[tx] for tx in pf))


if __name__=='__main__':
    if not __debug__ or len(sys.argv)<3:
        raise SystemExit("Use python compare_gff.py GFFREAD JOB_DIRECTORY ... with assertions enabled.")
    exe=sys.argv[1]
    data={'version':sp.check_output([exe,'--version'],text=True,stderr=sp.STDOUT).strip()}
    for folder in sys.argv[2:]:
        data[folder]={mode:compare(Path(folder),exe,flags) for mode,flags in
                      [('standard',[]),('forced',['--force-exons'])]}
    print(json.dumps(data,indent=2))
