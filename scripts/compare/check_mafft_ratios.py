"""Quantify only the effect of archived/new alignments on the exploratory WRKY summaries."""
import csv
import json
import statistics
from pathlib import Path
import sys

from mafft_repeat import digest, fasta, pairs
import run_genefamily_remote as model


def evaluate(jobs, receipt):
    archived=[next(jobs.glob('*_'+k)) for k in ['406d47','fd78c1']]
    cfg=json.loads((archived[0]/'job_config.json').read_text())
    source=fasta(archived[0]/'family_proteins.fa')
    ref=model.read_fasta(Path(cfg['genome_fasta']))
    with model.open_maybe_gz(Path(cfg['annotation_gff'])) as fh:
        _,_,features,_,_,_=model.contract.parse_models(fh,ref,model.parse_gff_attrs,model.normalize_gene_id,coding=True)
    coding={}
    with (archived[0]/'results/family_members.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            parts=features[row['tx_id']]
            rev=parts[0][3]=='-'
            parts=sorted(parts,key=lambda r:r[1],reverse=rev)
            seq=''.join(model.revcomp(ref[c][a-1:b].upper()) if rev else ref[c][a-1:b].upper() for c,a,b,_,_ in parts)
            gene=row['gene_id']
            coding[gene]=seq[parts[0][4]:]
            assert model.translate_cds(coding[gene])==source[gene],gene
    data=json.loads(receipt.read_text())
    assert len(data['runs'])==11 and len(coding)==72
    for trial in data['runs']:
        group,i=trial['group'],trial['index']
        p=archived[i-1]/'family_mafft.fa' if group=='archive' else receipt.parent/f'{group}.{i}.fa'
        assert digest(p)==trial['sha256']
        aligned=fasta(p)
        selected=pairs(aligned,list(source))
        assert len(selected)==trial['pairs']
        values={}
        for a,b in sorted(selected):
            ratio=model.compute_kaks_detailed(aligned[a],aligned[b],coding[a],coding[b])['Ka_Ks']
            if ratio is not None:
                values[(a,b)]=ratio
        if group=='archive':
            with (archived[i-1]/'results/kaks_pairs.tsv').open() as f:
                expected={(r['gene_1'],r['gene_2']):float(r['Ka_Ks']) for r in csv.DictReader(f,delimiter='\t') if r['Ka_Ks']}
                assert values==expected
        trial.update(valid=len(values),median=statistics.median(values.values()))
    print(json.dumps(data,indent=2))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions required")
    evaluate(Path(sys.argv[1]),Path(sys.argv[2]))
