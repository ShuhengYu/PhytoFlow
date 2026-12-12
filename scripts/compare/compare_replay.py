"""Cross-check the crop replays one library at a time without publishing raw data."""
import csv
import hashlib
import json
from pathlib import Path
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def counts(path):
    with path.open() as f:
        rows = csv.reader(f, delimiter='\t')
        header = next(rows)
        assert header[0] == "gene_id" and len(set(header)) == len(header) == 7
        matrix = {}
        for gene, *cells in rows:
            assert len(cells) == 6 and gene and gene not in matrix
            matrix[gene] = tuple(float(x) for x in cells)
    return header[1:], matrix


def compare(root, jobs, refits, key):
    snapshot = json.loads((root/'validation.json').read_text())
    evidence = json.loads((root/key/'summary.json').read_text())
    meta = snapshot['refit']['jobs'][key]
    old = jobs/meta['source']/'results'
    original = (refits/key if meta['input']=='scaledTPM' else old)/'counts_matrix.tsv'
    new = root/key/'results'
    replay = new/'counts_matrix.tsv'
    assert digest(original) == meta['counts_sha256']
    assert digest(replay) == evidence['counts_sha256']
    names, a = counts(original)
    columns, b = counts(replay)
    assert set(names)==set(columns) and a.keys()==b.keys()
    runs = {r['sample']:r['run'] for r in snapshot['samples']}
    before = json.loads((old/'reproducibility_bundle.json').read_text())['input_checksums']
    after = json.loads((new/'reproducibility_bundle.json').read_text())['input_checksums']
    assert before == after
    checks = sorted(h for name,h in after.items() if name.endswith('.fastq.gz'))
    assert len(set(checks)) == 12 and all(len(h)==16 for h in checks)
    summary = []
    for i, name in enumerate(names):
        j = columns.index(name)
        deltas = [abs(a[g][i] - b[g][j]) for g in a]
        summary.append(dict(run=runs[name], sample=name, changed=sum(d!=0 for d in deltas),
                            max_abs=max(deltas), sum_abs=sum(deltas)))
    return dict(key=key, genes=len(a), libraries=summary,
                read_set_sha256=hashlib.sha256('\n'.join(checks).encode('ascii')).hexdigest())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    jobs, refits = map(Path,sys.argv[1:3])
    print(json.dumps([compare(Path.cwd(),jobs,refits,key) for key in sys.argv[3:]],indent=2))
