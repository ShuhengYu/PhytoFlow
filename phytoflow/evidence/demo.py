"""Small, deterministic illustration. No project data is embedded in the application."""

from phytoflow.evidence.analysis import Inputs, Settings
from phytoflow.evidence.inputs import parse_source


def demonstration():
    names = ("Salmon · DESeq2", "Salmon · edgeR", "HISAT2 · DESeq2")
    genes = [f"Demo{arm}{i:02}" for i in range(1, 19) for arm in ("A", "C")]
    patterns = ["111", "111", "110", "100", "101", "000", "011", "010", "001", "111", "010", "000"]
    fits = []
    for j in range(3):
        rows = ["gene_id\tlog2FoldChange\tpadj\tde_status"]
        for i, gene in enumerate(genes):
            if i == 33 and j == 2:
                continue
            called = patterns[i % len(patterns)][j] == "1"
            sign = -1 if i % 4 in (2, 3) else 1
            if i in (1, 9) and j == 1:
                sign *= -1
            effect = round((1.1 + i % 7 * 0.38 + 0.19 * j if called else 0.45 + 0.15 * j) * sign, 3)
            adj = round(0.001 + 0.004 * (i % 8) if called else 0.21 + 0.02 * (i % 10), 4)
            if i in (4, 11):
                rows.append(f"{gene}\tNA\tNA\tall_zero")
            elif i == 8 and j == 0:
                rows.append(f"{gene}\t{effect}\tNA\tindependent_filtered")
            else:
                rows.append(f"{gene}\t{effect}\t{adj}\tok")
        fits.append(parse_source("fit", f"demo_{'ABC'[j]}.tsv", "\n".join(rows).encode(), {"demo": True}))
    family = ["gene_id\tfamily_name\tchrom"]
    matrix = ["gene_id\tMock_1\tMock_2\tMock_3\tStress_1\tStress_2\tStress_3"]
    for i, gene in enumerate(genes):
        if i < 18:
            family.append(f"{gene}\tWRKY{i + 1:02}\t{gene[4]}{i % 8 + 1:02}")
        a = 7 + i % 7
        b = a * (1 + (i * 5 + 1) % 13)
        values = [a, a + 2, a + 1, b, b + 3, b + 1]
        if i % 4 in (2, 3):
            values.reverse()
        if i in (4, 11):
            values = [0] * 6
        matrix.append("\t".join([gene, *map(str, values)]))
    fam = parse_source("family", "demo_members.tsv", "\n".join(family).encode(), {"demo": True})
    tpm = parse_source("matrix", "demo_tpm.tsv", "\n".join(matrix).encode(), {"demo": True})
    return Inputs(tuple(fits), fam, tpm), Settings(labels=list(names), top=10)
