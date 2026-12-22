"""Deterministic format probes for the chart workbench. No biological observations.

The rows are hand-specified or computed from indices. They do not read the demo
tables or the plant case library. IDs deliberately include leading zeroes.
"""

from __future__ import annotations

import csv
import io
import math
from itertools import combinations, product


def probes():
    data = {}

    def add(ids, names, rows):
        out = io.StringIO(newline="")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(names.split())
        count = 0
        for line in rows:
            assert len(line) == len(names.split()), (ids, line)
            writer.writerow(line)
            count += 1
        assert count > 0
        for chart in ids.split():
            assert chart not in data
            data[chart] = out.getvalue()

    def signal(i, j=0):
        return round(5 + 1.1 * math.sin(i * 1.2 + j) + j * 0.7 + i * 0.13, 4)

    groups = ["North", "East", "West"]
    add("grouped_bar", "Gene Condition TPM Replicate",
        ((f"G{i}", g, signal(k, j+i), f"R{k}") for i, (j, g), k in product(range(3), enumerate(groups), range(5))))
    add("stacked_bar", "Species Subfamily Count",
        ((g, f"Class{i}", 6+j*4+i*i) for (j, g), i in product(enumerate(groups), range(4))))
    add("pie_donut", "Category Count", zip(groups, [17, 24, 11]))
    add("radar_chart", "Trait Trial1 Trial2 Trial3",
        ((f"T{i}", signal(i), signal(i, 1), signal(i, 2)) for i in range(6)))
    add("hist_kde", "Gene Family MW_kDa",
        ((f"G{i}", groups[i%3], signal(i, i%3)) for i in range(45)))
    add("box_jitter violin_box raincloud", "Sample Group Log2_TPM",
        ((f"S{i:03d}", groups[i%3], signal(i, i%3)) for i in range(39)))
    add("scatter_reg", "Pair Family Ks Ka",
        ((f"P{i}", groups[i%3], 0.1*i, signal(i)/10) for i in range(1, 37)))
    add("line_area", "Time_h Gene Relative_Expression",
        ((i*4, g, signal(k+i, j)) for i, (j, g), k in product(range(6), enumerate(groups), range(3))))
    add("pca_score pcoa_plot", "Sample Group Gene_01 Gene_02 Gene_03 Gene_04 Gene_05",
        ((f"S{i:02}", groups[i%3], *(signal(i, j+i%3) for j in range(5))) for i in range(18)))
    add("corr_heatmap", "Sample Intensity Weight Score Height Distance",
        ((f"S{i}", *(signal(i, j) for j in range(5))) for i in range(17)))
    add("cluster_heatmap", "gene_id A1 A2 A3 B1 B2 B3",
        ((f"X{i:03}", *(signal(i, j) for j in range(6))) for i in range(11)))
    add("venn_petal upset_plot", "Set1 Set2 Set3 Set4",
        ((f"E{i}", f"E{i+2}", f"E{i+4}", f"E{i+6}") for i in range(11)))
    add("sankey_alluvial", "Source Target Value",
        ((g, f"Class{j}", i+j+2) for (i, g), j in product(enumerate(groups), range(3))))
    add("volcano_plot ma_plot", "gene_id baseMean log2FoldChange padj",
        ((f"X{i:04}", i*4+1, round(3*math.cos(i), 4), 10**(-(i%7)-1)) for i in range(40)))
    add("enrich_bubble", "ontology term_name count rich_factor padj",
        (("BP", f"Class {i}", i+4, round(i/20, 3), 10**(-i)) for i in range(1, 10)))
    add("chrom_map", "gene_id chrom start end chrom_len group",
        ((f"X{i}", f"Chr{i%3+1}", i*120000, i*120000+999, 3000000, groups[i%3]) for i in range(1, 22)))
    add("gene_structure_track", "gene_id feature start end",
        ((f"T{i}", name, x, y+i) for i, (name,x,y) in product(range(4), [("UTR",1,50),("CDS",100,200),("CDS",350,600)])))
    add("gwas_manhattan gwas_qq", "SNP CHR BP P",
        ((f"M{i:04d}", f"Chr{i%4+1}", i*4100, (1e-10 if i==63 else (i+1)/161)) for i in range(160)))
    add("synteny_atlas", "block genome_a chr_a length_a start_a end_a gene_a strand_a genome_b chr_b length_b start_b end_b gene_b strand_b",
        ((f"K{i}", "Left", f"L{i}", 1000000, j*55000, j*55000+560, f"L{i}X{j}", "+",
          "Right", f"R{i}", 1000000, j*65000, j*65000+785, f"R{i}X{j}", "+")
         for i, j in product([1,2], range(1,12))))
    add("genome_circos", "chrom start end length label expression density to_chr to_pos",
        ((f"S{i}", j*100000+1, (j+1)*100000, 1000000, "", signal(i,j), i+j,
          "S2" if i==1 and j==4 else "", 80000 if i==1 and j==4 else "")
         for i,j in product([1,2,3], range(10))))
    add("network_venn", "group member", ((g, f"X{i+j}") for (i,g),j in product(enumerate(groups),range(7))))
    add("interaction_network", "source target weight relation",
        ((f"K{i}", f"K{(i+1)%9}", i+0.5, "edge") for i in range(9)))
    add("radial_heatmap", "gene group CK1 CK2 CK3 T1 T2 T3",
        ((f"X{i}", groups[i%3], *(signal(i,j) for j in range(6))) for i in range(13)))
    add("sample_map", "sample lon lat group",
        ((f"S{i}", 10*i-80, 19+i, groups[i%3]) for i in range(15)))
    add("module_trait", "module trait r padj",
        ((f"M{i}", t, (i-j)/5, (j+1)*0.02) for i,(j,t) in product(range(5), enumerate(groups))))
    add("cis_track", "gene_id scanned_bp position_bp motif category",
        ((f"X{i}", 1000, -50-200*j-i*3, f"Site{j}", groups[j]) for i,j in product(range(4),range(3))))
    add("locus_arrows", "region gene_id start end strand family origin",
        ((f"Group{i}", f"X{i}{j}", j*1000+1, j*1000+790, ["+","-"][j%2], f"K{j}", 1)
         for i,j in product([1,2], range(6))))
    add("variant_lollipop", "variant residue length_aa consequence count",
        ((f"M{i}", i*18, 300, groups[i%3], i+1) for i in range(1,14)))
    add("sequence_logo", "position A C G T",
        ((i, i+1, 4, 24-i, 8) for i in range(1,12)))
    add("annotated_tree", "parent child length group signal",
        [("Root","N1",0.2,"",""), ("Root","N2",0.3,"",""), ("N1","T1",0.1,"G1",3.1),
         ("N1","T2",0.4,"G1",2.9), ("N2","T3",0.2,"G2",4.2), ("N2","T4",0.3,"G2",3.7)])
    add("genome_windows", "chrom start end signal length",
        ((f"S{i}", j*10000+1, (j+1)*10000, signal(i,j), 200000) for i,j in product([1,2],range(20)) if j!=7))
    add("assembly_nx", "assembly contig length_bp",
        ((g,f"C{j}",(i+1)*10000+j*4900) for (i,g),j in product(enumerate(groups),range(12))))
    add("pan_core_curve", "occupancy families genomes",
        ((i, i*i+5, 8) for i in range(1,9)))
    add("haplotype_tile", "haplotype marker position allele",
        ((f"H{i}", f"M{j}", j*700, "ACGT"[(i+j)%4]) for i,j in product(range(4),range(1,10))))
    add("ld_triangle", "marker_a pos_a marker_b pos_b r2 chrom",
        ((f"T{i}", i*60, f"T{j}", j*60, round(1/(j-i),4), "S2") for i,j in combinations(range(1,9),2)))
    add("ancestry_q", "sample group K1 K2 K3",
        ((f"S{i}", groups[i%3], i/20, (18-i)/20, 0.1) for i in range(1,17)))
    add("regional_assoc", "chrom marker position pval lead r2 recombination",
        (("S3",f"M{i}", i*2500, (1e-8 if i==9 else 0.3/i), int(i==9), round(1/(abs(i-9)+1),4), i/8)
         for i in range(1,19)))
    add("matrix_bubble", "row column size color padj",
        ((f"T{i}", g, i+j+3, i-j, (j+1)/50) for i,(j,g) in product(range(6),enumerate(groups))))
    add("annotated_matrix", "row column row_group col_group value",
        ((f"T{i}", f"C{j}", groups[i%3], f"B{j%2}", signal(i,j)) for i,j in product(range(6), range(4))))
    add("enrichment_map", "term gene_id count padj description",
        ((f"Term{i}", f"X{i+j}", 6, 0.001*(i+1), f"Function {i}") for i,j in product(range(7),range(6))))
    add("rank_enrichment", "gene_id metric hit",
        ((f"X{i:03}", 32-i, int(i%5==2 or i<5)) for i in range(64)))
    add("corr_links", "kind source target coefficient padj",
        [("pair", a, b, 0.31, "") for a,b in combinations(groups,2)] +
        [("link","Index",g,0.4+j/10,0.03) for j,g in enumerate(groups)])
    add("categorical_chord", "source target weight",
        ((g, f"K{j}", i+j+1) for (i,g),j in product(enumerate(groups),range(3))))
    add("network_comparison", "condition source target weight",
        ((g,f"K{j}",f"K{(j+1)%7}", i+j+0.1) for (i,g),j in product(enumerate(groups),range(7))))
    add("nested_treemap", "parent item weight",
        ((g, f"X{i}{j}", signal(i,j)) for (i,g),j in product(enumerate(groups),range(4))))
    add("effect_concordance", "gene_id effect_a effect_b padj_a padj_b",
        ((f"X{i}", round(math.sin(i)*2, 10), round(math.cos(i)*2, 10), (i%3+1)/40, (i%4+1)/40) for i in range(35)))
    add("forest_interval", "label estimate low high group",
        ((f"T{i}", i, i-1.5, i+1.7, groups[i%3]) for i in range(1,8)))
    add("paired_change", "pair_id condition value",
        ((f"X{i}", g, signal(i,j)) for i,(j,g) in product(range(9),enumerate(groups[:2]))))
    add("ridge_density ecdf", "group value",
        ((g, signal(i,j)) for i,(j,g) in product(range(18),enumerate(groups))))
    add("ternary", "sample root stem leaf group",
        ((f"S{i}", i+1, 22-i, i%5+2, groups[i%3]) for i in range(18)))
    add("joint_marginal", "x y group",
        ((signal(i), signal(i,2), groups[i%3]) for i in range(24)))
    add("reaction_norm", "genotype environment replicate value",
        ((f"T{i}", g, f"R{h}", signal(i+h,j)) for i,(j,g),h in product(range(4),enumerate(groups),range(3))))
    add("field_layout", "row column plot block genotype value",
        ((i, j, f"P{i}{j}", f"B{i}", groups[(i+j)%3], signal(i,j)) for i,j in product(range(1,5),range(1,7))))
    return data


if __name__ == "__main__":
    import json
    print(json.dumps(probes(), ensure_ascii=True))
