"""Synthetic panels illustrating linkage, family annotation and gene content."""

from collections import Counter
from itertools import combinations

import numpy as np

from .series_common import (
    bivariate,
    heat,
    map_sites,
    member_frame,
    radial,
    sets_frame,
    table,
    triangle,
    values,
    wide,
)


def _haplotypes(templates, assignments, markers, positions):
    order = sorted(range(len(templates)), key=lambda i: -int((assignments == i).sum()))
    labels = {idx: f"H{i + 1}" for i, idx in enumerate(order)}
    hap = table(
        "haplotype marker position allele lines",
        (
            [labels[i], m, p, "AG"[v], int((assignments == i).sum())]
            for i in order
            for m, p, v in zip(markers, positions, templates[i])
        ),
    )
    return hap, [labels[i] for i in assignments]


def _panel(tea, rng):
    origins = ["Hills", "River", "Plateau", "South"] if tea else ["North", "West", "South"]
    locations = [(109, 27), (117, 29), (101, 25), (112, 23)] if tea else [(124, 45), (105, 36), (113, 30)]
    k = len(origins)
    samples = [f"{'Tea' if tea else 'Zm'}{i + 1:03}" for i in range(36 * k)]
    n = len(samples)
    groups = np.repeat(origins, 36)
    coord = []
    for x, y in locations:
        for j in range(3):
            coord.extend([(x + 1.6 * j, y - 0.77 * j)] * 12)
    q = np.array([rng.dirichlet(np.eye(k)[i // 36] * 5 + 1) for i in range(n)])
    q_frame = wide(samples, groups, [f"Q{i + 1}" for i in range(k)], q)
    m = 14 if tea else 16
    lead = m // 2
    chrom = "Chr4" if tea else "Chr2"
    positions = 8000000 + np.cumsum(rng.integers(2800, 6400, m))
    markers = [f"{'T' if tea else 'M'}{j + 1:02}" for j in range(m)]
    # Observations are single, simulated haplotype calls. The SNP patterns
    # and the number of lines carrying each determine all pairwise r² values.
    patterns = np.array(
        [
            "1000000000111000",
            "0001100111100011",
            "0111100110100000",
            "0010101101000101",
            "1101010000111000",
            "1110111111010100",
            "0000000000001111",
            "1011111110011010",
        ]
    )
    templates = np.array([[int(v) for v in t[:m]] for t in patterns])
    if tea:
        templates = templates[:, ::-1].copy()
    assignments = np.concatenate(
        [np.arange(8), rng.choice(8, n - 8, p=[0.26, 0.19, 0.16, 0.11, 0.1, 0.07, 0.06, 0.05])]
    )
    rng.shuffle(assignments)
    calls = templates[assignments]
    hap, labels = _haplotypes(templates, assignments, markers, positions)
    r2 = np.clip(np.corrcoef(calls.T) ** 2, 0.0, 1.0)
    np.fill_diagonal(r2, 1.0)
    lead_ld = r2[:, lead]
    probs = 10 ** (-(0.5 + lead_ld * 7 + rng.uniform(0, 1.1, m)))
    probs[lead] = 2.6e-11 if tea else 9.8e-12
    region = table(
        "chrom marker position pval lead r2 recombination",
        (
            [
                chrom,
                name,
                positions[i],
                probs[i],
                int(i == lead),
                lead_ld[i],
                0.5 + (1.43 + np.sin(i / 2)) ** 2,
            ]
            for i, name in enumerate(markers)
        ),
    )
    ld = table(
        "marker_a pos_a marker_b pos_b r2 chrom",
        (
            [markers[i], positions[i], markers[j], positions[j], r2[i, j], chrom]
            for i, j in combinations(range(m), 2)
        ),
    )
    scan = []
    for j in range(6):
        ch = f"Chr{j + 1}"
        for i in range(125):
            bp = 150000 * (i + 1)
            if ch == chrom and positions[0] <= bp <= positions[-1]:
                continue
            scan.append([f"V{j + 1}_{i + 1:03}", ch, bp, rng.uniform(0.00001, 1.0)])
        if ch == chrom:
            scan.extend([name, ch, bp, p] for name, bp, p in zip(markers, positions, probs))
    scan.sort(key=lambda a: (a[1], a[2]))
    out = {
        "sample_map": map_sites(samples, groups, coord),
        "ancestry_q": q_frame,
        "gwas_manhattan": table("SNP CHR BP P", scan),
        "gwas_qq": table("SNP P", ([s, p] for s, _, _, p in scan)),
        "regional_assoc": region,
        "ld_triangle": ld,
        "haplotype_tile": hap,
    }
    loc = np.arange(n) // 36
    if tea:
        cate = 123 + calls[:, lead] * 15 + loc * 4 + rng.normal(0, 10, n)
        comp = np.column_stack((cate, rng.normal(32, 3.2, n), rng.normal(16, 2.6, n)))
        out["violin_box"] = values(labels, cate)
        out["ternary"] = triangle(samples, groups, ["catechins", "caffeine", "theanine"], comp)
        out["ecdf"] = values(groups, cate)
    else:
        days = 72 + calls[:, lead] * 4 + loc * 2 + rng.normal(0, 2.7, n)
        height = 178 + (days - 70) * 2 + rng.normal(0, 9, n)
        geno = rng.binomial(1, q @ rng.uniform(0.02, 0.98, (k, 24))) * 2
        out["box_jitter"] = values(labels, days)
        out["joint_marginal"] = bivariate(groups, days, height)
        out["pca_score"] = wide(samples, groups, [f"D{v + 1:02}" for v in range(24)], geno)
    return out


def _genomes(bean, rng):
    taxa = [f"{'Leg' if bean else 'Acc'}{i + 1}" for i in range(6 if bean else 8)]
    n = len(taxa)
    m = 315 if bean else 480
    ids = np.array([f"OG{i + 1:04}" for i in range(m)])
    k = np.r_[np.full(m // 2, n), rng.integers(1, n, m - m // 2)]
    rng.shuffle(k)
    copies = np.zeros((m, n), int)
    for i, num in enumerate(k):
        copies[i, rng.choice(n, num, replace=False)] = rng.choice([1, 2, 3], num, p=[0.68, 0.25, 0.07])
    classes = np.where(k == n, "Core", np.where(k == 1, "Private", "Shared"))
    functions = rng.choice(["Metabolic", "Transport", "Signalling", "Flowering", "Defence"], m)
    patterns = {s: ids[copies[:, j] > 0] for j, s in enumerate(taxa)}
    freq = Counter(k)
    nx = []
    lengths = {}
    for j, s in enumerate(taxa[: 2 if bean else 3]):
        # Chromosomes in the legume track have equal-sized, contiguous windows.
        # The separate input for Nx gives all pre-scaffolding contigs.
        lens = rng.lognormal(13.3 - 0.13 * j, 0.78, 126 + 26 * j).astype(int)
        lengths[s] = np.array_split(lens, 4)
        for i, v in enumerate(lens):
            nx.append([s, f"{s}.{i + 1:03}", v])
    function_counts = Counter(zip(functions, classes))
    out = {
        "assembly_nx": table("assembly contig length_bp", nx),
        "pan_core_curve": table("genomes occupancy families", ([n, i, freq[i]] for i in range(1, n + 1))),
        "upset_plot": sets_frame({t: patterns[t] for t in taxa[: 6 if bean else 5]}),
        "nested_treemap": table(
            "parent item weight",
            ([f, f"{f[:3]} {cls}", count] for (f, cls), count in function_counts.items()),
        ),
    }
    if not bean:
        rows = []
        for j, taxon in enumerate(taxa):
            x = copies[:, j]
            rows.extend(
                [
                    [taxon, "Zero", int((x == 0).sum())],
                    [taxon, "Single", int((x == 1).sum())],
                    [taxon, "Multiple", int((x > 1).sum())],
                ]
            )
        cl = ["Core", "Shared", "Private"]
        sel = np.concatenate([np.flatnonzero(classes == g)[:4] for g in cl])
        fsets = [i for g in cl for i in np.flatnonzero((functions == "Flowering") & (classes == g))[:3]]
        status = np.where(copies.max(axis=1) > 1, "With duplicates", "Single only")
        flow = Counter(zip(classes, status)) + Counter(zip(status, functions))
        aa = rng.lognormal(np.where(classes == "Core", 6.16, 5.72), 0.43).round().astype(int)
        out.update(
            {
                "stacked_bar": table("Sample Category Count", rows),
                "pie_donut": table("Category Count", Counter(classes).items()),
                "annotated_matrix": heat(
                    ids[sel], classes[sel], taxa, ["Panel A"] * 4 + ["Panel B"] * 4, copies[sel]
                ),
                "matrix_bubble": table(
                    "row column copies score",
                    (
                        [ids[i], s, copies[i, j], copies[i, j] - copies[i].mean()]
                        for i in fsets
                        for j, s in enumerate(taxa)
                    ),
                ),
                "sankey_alluvial": table("Source Target Value", ([a, b, v] for (a, b), v in flow.items())),
                "hist_kde": table("gene_id group length", zip(ids, classes, aa)),
            }
        )
    else:
        detected = Counter((taxa[j], classes[i]) for i, j in zip(*np.where(copies > 0)))
        subset = {
            s: [g for g, f, v in zip(ids, functions, copies[:, j]) if f == "Metabolic" and v]
            for j, s in enumerate(taxa[:3])
        }
        out["stacked_bar"] = table("Sample Category Count", ([s, cls, v] for (s, cls), v in detected.items()))
        out["network_venn"] = member_frame(subset)
        out.update(_anchors(rng, taxa[:2], lengths))
    return out


def _anchors(rng, species, lengths):
    windows, anchors, local, circos = [], [], [], []
    spans = {s: [int(x.sum()) for x in lengths[s]] for s in species}
    for j, size in enumerate(spans[species[0]]):
        chrom = f"A{j + 1}"
        for start in range(1, size + 1, 500000):
            end = min(size, start + 499999)
            repeat = float(rng.uniform(0.1, 0.85))
            density = rng.poisson((1 - repeat) * 35 * (end - start + 1) / 500000)
            windows.append([chrom, start, end, size, density])
            circos.append([chrom, start, end, size, repeat, density])
        for block in range(2):
            other = (j + block) % 4
            span_b = spans[species[1]][other]
            identifier = f"B{j * 2 + block + 1:02}"
            for i in range(7):
                row = [identifier]
                direction = -1 if block and j % 2 else 1
                for side, (s, c, span) in enumerate(zip(species, [chrom, f"B{other + 1}"], [size, span_b])):
                    idx = 6 - i if side and direction == -1 else i
                    base = int(span * (0.15 + 0.50 * block))
                    x = base + idx * 22000
                    stop = x + int(rng.integers(2700, 11000))
                    gene = f"{s}.{j * 2 + block + 1}.{i + 1}"
                    strand = "-" if ((i + 1) % 3 == 0) ^ (side == 1 and direction == -1) else "+"
                    row.extend([s, c, span, x, stop, gene, strand])
                    if identifier == "B01":
                        local.append([s, gene, x, stop, strand, f"Pair {i + 1}", base])
                anchors.append(row)
    fields = [
        "block",
        *[f"{k}_{s}" for s in "ab" for k in ("genome", "chr", "length", "start", "end", "gene", "strand")],
    ]
    return {
        "synteny_atlas": table(fields, anchors),
        "locus_arrows": table("region gene_id start end strand family origin", local),
        "genome_windows": table("chrom start end length signal", windows),
        "genome_circos": table("chrom start end length heat bar", circos),
    }


def _family(pepper, rng):
    n = 12 if pepper else 18
    genes = [f"{'CaC' if pepper else 'BoTF'}{i + 1:02}" for i in range(n)]
    clades = np.repeat(["Clade I", "Clade II", "Clade III"], n // 3)
    aa = rng.integers(245, 570, n)
    span = 1800
    positions = [int((i // 3 + 1) * 4100000 + rng.integers(100000, 880000)) for i in range(n)]
    chromosomes = [f"Chr{i % 3 + 1}" for i in range(n)]
    organs = ["Leaf", "Root", "Flower", "Fruit" if pepper else "Seed"]
    means = rng.lognormal(2.6, 0.82, (n, 4))
    abundance = rng.lognormal(np.log(means)[:, :, None], 0.14, (n, 4, 3))
    mean = abundance.mean(2)
    tree = []
    for i in range(3):
        tree.append(["Root", f"N{i}", rng.uniform(0.12, 0.2), "", ""])
        for j in range(n // 6):
            k = i * (n // 3) + j * 2
            tree.append([f"N{i}", f"P{k}", rng.uniform(0.03, 0.13), "", ""])
            for a in (k, k + 1):
                tree.append(
                    [f"P{k}", genes[a], rng.uniform(0.025, 0.12), clades[a], mean[a, 3] if pepper else aa[a]]
                )
    cds = []
    for i, g in enumerate(genes[:8]):
        start = 1
        cds.append([g, "UTR", start, 93])
        start = 94
        segments = rng.multinomial(int(aa[i]), np.full(4 + i % 3, 1 / (4 + i % 3)))
        for j, seg in enumerate(segments):
            end = start + int(3 * seg) - 1
            cds.append([g, "CDS", start, end])
            start = end + int(rng.integers(61, 271))
        cds.append([g, "UTR", end + 1, end + 134])
    cis = []
    motifs = ["M1", "M2", "M3", "M4"]
    categories = ["Light", "Hormone", "Stress", "Growth"]
    for i, g in enumerate(genes):
        where = rng.choice(np.arange(-span, -15), size=int(rng.integers(5, 13)), replace=False)
        for x in sorted(where):
            idx = int(rng.integers(4))
            cis.append([g, span, x, motifs[idx], categories[idx], *mean[i]])
    motif_count = sum(r[3] == "M1" for r in cis)
    logo = []
    for i, b in enumerate("CTACTAGCTAGT" if pepper else "GGCTACGTTGA"):
        p = np.full(4, 0.25)
        if i not in (0, 1, 9):
            p *= 0.24
            p["ACGT".index(b)] += 0.76
        logo.append([i + 1, *rng.multinomial(motif_count, p)])
    regions = []
    for j in range(3):
        central = 0 if pepper else j * (n // 3)
        pivot = positions[central] + (j * 807 if pepper else 0)
        region = f"Line {j + 1}" if pepper else genes[central]
        for d in range(-2, 3):
            gene = genes[central] if d == 0 else f"g{j + 1}.{d + 3}"
            x = pivot + d * 12500
            strand = "-" if d in ((-1, 2) if j % 2 else (-2, 1)) else "+"
            regions.append(
                [
                    region,
                    gene,
                    x,
                    x + int(rng.integers(3900, 8600)),
                    strand,
                    "Anchor" if d == 0 else "Flank" if abs(d) == 1 else "Neighbour",
                    pivot,
                ]
            )
    residues = np.rint((np.linspace(0.06, 0.93, 9) + rng.uniform(-0.025, 0.025, 9)) * aa[0]).astype(int)
    alphabet = "AGKRVSPYFT"
    patterns = np.array(
        [
            [0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 1, 0, 0, 1, 0, 1, 0, 0],
            [1, 0, 0, 0, 0, 1, 1, 0, 0],
            [1, 1, 1, 0, 0, 1, 1, 0, 0],
            [0, 1, 0, 1, 1, 0, 1, 1, 1],
            [0, 0, 1, 1, 0, 1, 0, 1, 1],
        ]
    )
    assignment = np.repeat(np.arange(6), [21, 16, 15, 13, 9, 7])
    counts = patterns[assignment].sum(0)
    variants = [f"{alphabet[i]}{pos}{alphabet[i + 1]}" for i, pos in enumerate(residues)]
    out = {
        "annotated_tree": table("parent child length group signal", tree),
        "cis_track": table(
            ["gene_id", "scanned_bp", "position_bp", "motif", "category", *["TPM_" + k for k in organs]], cis
        ),
        "chrom_map": table(
            "gene_id chrom start chrom_len group",
            (
                [g, chromosomes[i], positions[i], 30000000 + 5000000 * (i % 3), clades[i]]
                for i, g in enumerate(genes)
            ),
        ),
        "gene_structure_track": table("gene_id feature start end", cds),
        "sequence_logo": table("position A C G T", logo),
        "locus_arrows": table("region gene_id start end strand family origin", regions),
        "variant_lollipop": table(
            "variant residue length_aa consequence count",
            ([v, pos, aa[0], "Missense", w] for v, pos, w in zip(variants, residues, counts)),
        ),
    }
    if pepper:
        # Calls are simulated marker tags. They are not inferred codon translations.
        pos = np.cumsum(rng.integers(80, 155, 9)) + positions[0]
        hap, labels = _haplotypes(patterns, assignment, [f"Tag{i + 1}" for i in range(9)], pos)
        colors = (
            rng.normal(0, 4, (len(assignment), 3))
            + np.array([13, 39, 72])
            + np.array([2, -2, 6, -5, 15, -8])[assignment, None]
        )
        out["haplotype_tile"] = hap
        out["grouped_bar"] = table(
            "Category Condition Value",
            (
                [stage, g, v]
                for i, stage in enumerate(["Green", "Turning", "Ripe"])
                for g, v in zip(labels, colors[:, i])
            ),
        )
        out["box_jitter"] = values(labels, colors[:, -1])
    else:
        out["hist_kde"] = table("gene_id group Length_aa", zip(genes, clades, aa))
        out["annotated_matrix"] = heat(
            genes,
            clades,
            [f"{g}.{j + 1}" for g in organs for j in range(3)],
            np.repeat(organs, 3),
            abundance.reshape(n, 12),
        )
        out["radial_heatmap"] = radial(genes, clades, organs, mean)
    return out


def genomic_data(study, rng):
    if study in {"canola", "bean"}:
        return _genomes(study == "bean", rng)
    if study in {"maize", "tea"}:
        return _panel(study == "tea", rng)
    return _family(study == "pepper", rng)
