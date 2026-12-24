"""Portable alignment worker. Fixed aliases and arguments, one independent MSA per locus."""
from __future__ import annotations

import json
import re

if __package__:
    from .sequences import save_fasta, alignment, backtranslate
    from .tools import need
else:
    from sequences import save_fasta, alignment, backtranslate
    from tools import need


def align_loci(run):
    panels=json.loads((run.inputs/"alignment.json").read_bytes())
    stats=[]
    for lid,panel in panels.items():
        entries=panel["alleles"]
        need(re.fullmatch("H[0-9]{4}",lid) and panel["reference"] in entries
             and 2<=len(entries)<=128 and all(re.fullmatch("S[0-9]{4}",n) for n in entries),
             "Unexpected alignment panel / 比对编号或序列数量错误")
        p=run.out/lid
        p.mkdir()
        protein={n:r["protein"] for n,r in entries.items()}
        cds={n:r["cds"] for n,r in entries.items()}
        flanks={n:r["promoter"] for n,r in entries.items() if "promoter" in r}
        save_fasta(p/"proteins.faa",protein)
        run.run("mafft",["--amino","--auto","--thread",1,"proteins.faa"],cwd=p,
                output=p/"protein.afa",expect=["protein.afa"])
        aa=alignment(p/"protein.afa",protein,protein)
        codons=backtranslate(run,p,protein,cds,aa)
        if len(flanks)>=2:
            save_fasta(p/"promoters.fna",flanks)
            run.run("mafft",["--nuc","--auto","--thread",1,"promoters.fna"],cwd=p,
                    output=p/"promoter.afa",expect=["promoter.afa"])
            alignment(p/"promoter.afa",flanks,flanks)
        stats.append(dict(id=lid,sequences=len(entries),codon_columns=len(next(iter(codons.values())))//3,
                          upstream=len(flanks),promoters_aligned=len(flanks)>=2))
    need(stats,"No eligible loci / 没有合格位点")
    run.stats.update(aligned=stats)
