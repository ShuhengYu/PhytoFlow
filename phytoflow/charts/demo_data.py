"""Built-in simulated plant datasets and downloadable table templates."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .studio_demo import demo_table, STUDIO_IDS
from .plant_catalog import PLANT_IDS
from .plant_examples import plant_table


def _df_to_tsv(df: pd.DataFrame) -> str:
    return df.to_csv(sep="\t", index=False)


def get_demo_tsv(chart_id: str) -> str:
    if chart_id in PLANT_IDS:
        return _df_to_tsv(plant_table(chart_id))
    if chart_id in STUDIO_IDS:
        return _df_to_tsv(demo_table(chart_id))
    rng = np.random.default_rng(202604)

    if chart_id == "grouped_bar":
        rows = []
        genes = ["AtWRKY75", "AtORE1", "AtNAP", "AtSAG12", "AtRBCS1A"]
        conds = [
            ("Control_25d", [12.4, 8.2, 15.1, 1.2, 185.0]),
            ("Drought_6h", [34.8, 22.5, 42.3, 9.4, 112.0]),
            ("Senescence_45d", [148.5, 118.2, 86.4, 210.5, 14.2]),
        ]
        for cond, means in conds:
            for g, mu in zip(genes, means):
                for rep in range(1, 5):
                    val = max(0.2, mu * (1.0 + rng.normal(0, 0.09)))
                    rows.append({"Gene": g, "Condition": cond, "TPM": round(val, 2), "Replicate": f"R{rep}"})
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "stacked_bar":
        rows = [
            {"Species": "A. thaliana (2n)", "Subfamily": "Group I", "Count": 14},
            {"Species": "A. thaliana (2n)", "Subfamily": "Group IIa-c", "Count": 31},
            {"Species": "A. thaliana (2n)", "Subfamily": "Group IId-e", "Count": 14},
            {"Species": "A. thaliana (2n)", "Subfamily": "Group III", "Count": 13},
            {"Species": "B. rapa (2n)", "Subfamily": "Group I", "Count": 28},
            {"Species": "B. rapa (2n)", "Subfamily": "Group IIa-c", "Count": 62},
            {"Species": "B. rapa (2n)", "Subfamily": "Group IId-e", "Count": 29},
            {"Species": "B. rapa (2n)", "Subfamily": "Group III", "Count": 26},
            {"Species": "B. oleracea (2n)", "Subfamily": "Group I", "Count": 27},
            {"Species": "B. oleracea (2n)", "Subfamily": "Group IIa-c", "Count": 60},
            {"Species": "B. oleracea (2n)", "Subfamily": "Group IId-e", "Count": 31},
            {"Species": "B. oleracea (2n)", "Subfamily": "Group III", "Count": 27},
            {"Species": "B. napus (4n)", "Subfamily": "Group I", "Count": 56},
            {"Species": "B. napus (4n)", "Subfamily": "Group IIa-c", "Count": 124},
            {"Species": "B. napus (4n)", "Subfamily": "Group IId-e", "Count": 59},
            {"Species": "B. napus (4n)", "Subfamily": "Group III", "Count": 52},
            {"Species": "B. juncea (4n)", "Subfamily": "Group I", "Count": 58},
            {"Species": "B. juncea (4n)", "Subfamily": "Group IIa-c", "Count": 128},
            {"Species": "B. juncea (4n)", "Subfamily": "Group IId-e", "Count": 57},
            {"Species": "B. juncea (4n)", "Subfamily": "Group III", "Count": 54},
        ]
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "pie_donut":
        rows = [
            {"Category": "Dispersed", "Count": 142},
            {"Category": "Tandem duplication", "Count": 38},
            {"Category": "Proximal duplication", "Count": 16},
            {"Category": "Singleton", "Count": 24},
            {"Category": "Transposed", "Count": 19},
        ]
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "radar_chart":
        rows = [
            {"Trait": "Drought_Tolerance", "Col0_WT": 62, "WRKY75_OE": 88, "wrky75_KO": 41},
            {"Trait": "Salt_Tolerance", "Col0_WT": 58, "WRKY75_OE": 82, "wrky75_KO": 44},
            {"Trait": "ROS_Scavenging", "Col0_WT": 55, "WRKY75_OE": 91, "wrky75_KO": 37},
            {"Trait": "Proline_Content", "Col0_WT": 48, "WRKY75_OE": 85, "wrky75_KO": 39},
            {"Trait": "Chlorophyll_SPAD", "Col0_WT": 79, "WRKY75_OE": 68, "wrky75_KO": 84},
            {"Trait": "Root_Length", "Col0_WT": 71, "WRKY75_OE": 80, "wrky75_KO": 59},
        ]
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "hist_kde":
        rows = []
        for fam, mu, sd, n in [("AtWRKY", 41.5, 11.2, 72), ("AtNAC", 37.8, 9.6, 114)]:
            vals = np.clip(rng.normal(mu, sd, n), 14.0, 95.0)
            for i, v in enumerate(vals, 1):
                rows.append({"Gene": f"{fam}{i}", "Family": fam, "MW_kDa": round(float(v), 2)})
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id in ("box_jitter", "violin_box", "raincloud"):
        rows = []
        groups = [
            ("Control_25d", 2.8, 0.55, 22),
            ("MeJA_3h", 4.1, 0.70, 22),
            ("Drought_12h", 5.2, 0.78, 22),
            ("Senescence_45d", 6.4, 0.85, 22),
        ]
        for grp, mu, sd, n in groups:
            vals = np.clip(rng.normal(mu, sd, n), 0.4, 10.5)
            for i, v in enumerate(vals, 1):
                rows.append({"Sample": f"{grp}_{i}", "Group": grp, "Log2_TPM": round(float(v), 3)})
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "scatter_reg":
        rows = []
        for fam, slope, intercept, n in [("AtWRKY", 0.25, 0.03, 28), ("AtNAC", 0.27, 0.02, 42)]:
            ks = rng.uniform(0.18, 1.85, n)
            ka = np.clip(ks * slope + intercept + rng.normal(0, 0.045, n), 0.02, 0.95)
            for i, (x, y) in enumerate(zip(ks, ka), 1):
                rows.append({"Pair": f"{fam}_P{i}", "Family": fam, "Ks": round(float(x), 4), "Ka": round(float(y), 4)})
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "line_area":
        rows = []
        times = [0, 3, 6, 12, 24, 48]
        curves = {
            "AtWRKY75": [1.0, 2.4, 5.1, 8.8, 11.2, 9.6],
            "AtORE1": [1.0, 1.6, 3.2, 6.4, 10.5, 13.8],
            "AtRBCS1A": [12.5, 11.8, 9.5, 6.2, 3.8, 2.1],
        }
        for gene, means in curves.items():
            for t, mu in zip(times, means):
                for rep in range(1, 5):
                    rows.append(
                        {
                            "Time_h": t,
                            "Gene": gene,
                            "Relative_Expression": round(max(0.1, mu + rng.normal(0, mu * 0.09 + 0.15)), 3),
                        }
                    )
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id in ("pca_score", "pcoa_plot"):
        rows = []
        groups = [
            ("WT_25d", np.array([2.2, 1.8, -1.5, 2.0, -1.8, 1.5, -1.2, 1.9, -2.1, 1.4])),
            ("WT_45d", np.array([-2.1, -1.9, 2.3, -1.7, 2.4, -1.6, 2.1, -1.8, 2.2, -1.7])),
            ("Drought_25d", np.array([0.4, -1.6, 1.2, 1.8, 0.3, -2.0, -0.8, 1.5, 0.9, -1.5])),
            ("MeJA_25d", np.array([-0.6, 2.1, 1.4, -1.3, 0.8, 1.9, 1.6, -1.2, -0.5, 2.0])),
        ]
        for grp, center in groups:
            for r in range(1, 5):
                vec = center + rng.normal(0, 0.42, len(center))
                row = {"Sample": f"{grp}_{r}", "Group": grp}
                for j, val in enumerate(vec, 1):
                    row[f"Gene_{j:02d}"] = round(float(val + 5.0), 3)
                rows.append(row)
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "corr_heatmap":
        n = 36
        base_a = rng.normal(0, 1, n)
        base_b = rng.normal(0, 1, n)
        df = pd.DataFrame(
            {
                "Sample": [f"Leaf_{i:02d}" for i in range(1, n + 1)],
                "SAG12": np.round(base_a * 1.4 + rng.normal(0, 0.25, n), 3),
                "WRKY75": np.round(base_a * 1.2 + rng.normal(0, 0.32, n), 3),
                "ORE1": np.round(base_a * 1.1 + rng.normal(0, 0.36, n), 3),
                "NAP": np.round(base_a * 0.9 + rng.normal(0, 0.45, n), 3),
                "ABA_Level": np.round(base_a * 0.8 + base_b * 0.3 + rng.normal(0, 0.4, n), 3),
                "H2O2": np.round(base_a * 0.75 + rng.normal(0, 0.48, n), 3),
                "RBCS1A": np.round(-base_a * 1.3 + rng.normal(0, 0.30, n), 3),
                "CAB1": np.round(-base_a * 1.25 + rng.normal(0, 0.32, n), 3),
                "Chlorophyll": np.round(-base_a * 1.15 + rng.normal(0, 0.38, n), 3),
                "Fv_Fm": np.round(-base_a * 0.95 + base_b * 0.2 + rng.normal(0, 0.42, n), 3),
            }
        )
        return _df_to_tsv(df)

    if chart_id == "cluster_heatmap":
        genes = [
            "AtSAG12", "AtWRKY75", "AtORE1", "AtNAP", "AtORS1", "AtANAC046",
            "AtWRKY45", "AtWRKY28", "AtJAZ1", "AtMYC2", "AtNCED3", "AtRD29A",
            "AtRBCS1A", "AtCAB1", "AtLHCB2", "AtPSBA", "AtPORB", "AtCHLH",
        ]
        samples = ["WT_25d_1", "WT_25d_2", "WT_25d_3", "Drought_1", "Drought_2", "Drought_3", "WT_45d_1", "WT_45d_2", "WT_45d_3"]
        rows = []
        for idx, g in enumerate(genes):
            if idx < 8:
                pat = [1.8, 1.9, 1.7, 4.2, 4.5, 4.1, 8.9, 9.2, 8.6]
            elif idx < 12:
                pat = [2.1, 2.0, 2.3, 8.2, 8.6, 7.9, 4.4, 4.1, 4.5]
            else:
                pat = [9.4, 9.1, 9.5, 5.2, 4.8, 5.1, 1.4, 1.6, 1.3]
            row = {"gene_id": g}
            for s, mu in zip(samples, pat):
                row[s] = round(float(max(0.1, mu + rng.normal(0, 0.35))), 3)
            rows.append(row)
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id in ("venn_petal", "upset_plot"):
        # Multi-column gene membership table (each column = one set of DEG IDs)
        universe = [f"AT{c}G{10000 + i * 10:05d}" for c in range(1, 6) for i in range(60)]
        core = universe[:28]
        sets = {
            "Senescence_45d": core + universe[28:110],
            "Drought_12h": core + universe[45:95] + universe[110:155],
            "Salt_24h": core + universe[60:105] + universe[130:185],
            "MeJA_6h": core[:18] + universe[80:115] + universe[170:220],
        }
        if chart_id == "upset_plot":
            sets["ABA_6h"] = core[:22] + universe[40:75] + universe[140:168] + universe[210:245]
        max_len = max(len(v) for v in sets.values())
        data = {k: v + [""] * (max_len - len(v)) for k, v in sets.items()}
        return _df_to_tsv(pd.DataFrame(data))

    if chart_id == "sankey_alluvial":
        rows = [
            {"Source": "WRKY_Family", "Target": "Senescence_Up", "Value": 29},
            {"Source": "WRKY_Family", "Target": "Senescence_Down", "Value": 2},
            {"Source": "WRKY_Family", "Target": "Unchanged", "Value": 41},
            {"Source": "NAC_Family", "Target": "Senescence_Up", "Value": 37},
            {"Source": "NAC_Family", "Target": "Senescence_Down", "Value": 5},
            {"Source": "NAC_Family", "Target": "Unchanged", "Value": 72},
            {"Source": "MYB_Family", "Target": "Senescence_Up", "Value": 18},
            {"Source": "MYB_Family", "Target": "Senescence_Down", "Value": 24},
            {"Source": "MYB_Family", "Target": "Unchanged", "Value": 56},
            {"Source": "Senescence_Up", "Target": "ABA_JA_Signaling", "Value": 48},
            {"Source": "Senescence_Up", "Target": "ROS_Autophagy", "Value": 36},
            {"Source": "Senescence_Down", "Target": "Chloroplast_Photosyn", "Value": 25},
            {"Source": "Senescence_Down", "Target": "Cell_Wall_Growth", "Value": 6},
        ]
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id in ("volcano_plot", "ma_plot"):
        n = 420
        base_mean = 10 ** rng.uniform(0.8, 4.3, n)
        lfc = rng.normal(0, 1.55, n)
        pvals = np.clip(10 ** (-np.abs(lfc) * rng.uniform(0.8, 2.8, n) - rng.uniform(0, 0.8, n)), 1e-45, 1.0)
        padj = np.clip(pvals * 4.5, 1e-42, 1.0)
        genes = [f"AT{(i % 5) + 1}G{10100 + i * 20:05d}" for i in range(n)]
        # Plant senescence canonical landmarks
        markers = [
            (0, "SAG12", 4820.0, 9.45, 1.2e-34),
            (1, "WRKY75", 1960.0, 7.82, 4.5e-26),
            (2, "ORE1", 2310.0, 5.68, 2.1e-22),
            (3, "NAP", 1540.0, 3.42, 6.4e-15),
            (4, "RBCS1A", 14200.0, -5.12, 3.8e-29),
            (5, "CAB1", 9850.0, -5.64, 1.5e-24),
            (6, "LHCB1.3", 6400.0, -4.35, 8.9e-18),
            (7, "WRKY45", 890.0, 4.21, 9.1e-16),
        ]
        for idx, name, bm, fc, pa in markers:
            genes[idx] = name
            base_mean[idx] = bm
            lfc[idx] = fc
            padj[idx] = pa
        df = pd.DataFrame(
            {
                "gene_id": genes,
                "baseMean": np.round(base_mean, 2),
                "log2FoldChange": np.round(lfc, 4),
                "padj": [f"{v:.3e}" for v in padj],
            }
        )
        return _df_to_tsv(df)

    if chart_id == "enrich_bubble":
        rows = [
            {"ontology": "GO_CC", "term_name": "chloroplast stroma", "count": 388, "rich_factor": 0.635, "padj": 4.3e-141},
            {"ontology": "GO_CC", "term_name": "chloroplast thylakoid membrane", "count": 212, "rich_factor": 0.671, "padj": 1.2e-98},
            {"ontology": "GO_CC", "term_name": "chloroplast envelope", "count": 286, "rich_factor": 0.589, "padj": 5.4e-91},
            {"ontology": "GO_MF", "term_name": "structural constituent of ribosome", "count": 195, "rich_factor": 0.618, "padj": 2.9e-84},
            {"ontology": "GO_BP", "term_name": "photosynthesis, light harvesting", "count": 58, "rich_factor": 0.784, "padj": 1.8e-42},
            {"ontology": "GO_BP", "term_name": "leaf senescence", "count": 64, "rich_factor": 0.520, "padj": 3.2e-28},
            {"ontology": "GO_BP", "term_name": "response to abscisic acid", "count": 132, "rich_factor": 0.368, "padj": 8.7e-24},
            {"ontology": "GO_BP", "term_name": "response to jasmonic acid", "count": 88, "rich_factor": 0.412, "padj": 2.1e-19},
            {"ontology": "GO_BP", "term_name": "response to oxidative stress", "count": 106, "rich_factor": 0.349, "padj": 4.6e-16},
            {"ontology": "GO_MF", "term_name": "DNA-binding TF activity (WRKY/NAC)", "count": 164, "rich_factor": 0.295, "padj": 1.4e-13},
            {"ontology": "KEGG", "term_name": "Photosynthesis - antenna proteins", "count": 24, "rich_factor": 0.857, "padj": 6.2e-18},
            {"ontology": "KEGG", "term_name": "Plant hormone signal transduction", "count": 78, "rich_factor": 0.342, "padj": 9.8e-12},
        ]
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "chrom_map":
        chrom_lens = {"Chr1": 30427671, "Chr2": 19698289, "Chr3": 23459830, "Chr4": 18585056, "Chr5": 26975502}
        rows = []
        idx = 1
        for ch, clen in chrom_lens.items():
            positions = sorted(rng.integers(600_000, clen - 600_000, size=6))
            # Inject one tight tandem cluster on Chr1 and Chr5
            if ch in ("Chr1", "Chr5"):
                positions.insert(2, positions[1] + 120_000)
            for p in positions:
                rows.append(
                    {
                        "gene_id": f"AtWRKY{idx}",
                        "chrom": ch,
                        "start": int(p),
                        "end": int(p + 2800),
                        "chrom_len": clen,
                        "group": "Tandem" if (ch in ("Chr1", "Chr5") and abs(p - positions[1]) <= 150_000) else "Dispersed",
                    }
                )
                idx += 1
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id == "gene_structure_track":
        rows = [
            {"gene_id": "AtWRKY1", "feature": "UTR", "start": 1, "end": 180},
            {"gene_id": "AtWRKY1", "feature": "CDS", "start": 181, "end": 620},
            {"gene_id": "AtWRKY1", "feature": "CDS", "start": 880, "end": 1410},
            {"gene_id": "AtWRKY1", "feature": "CDS", "start": 1650, "end": 2180},
            {"gene_id": "AtWRKY1", "feature": "UTR", "start": 2181, "end": 2360},
            {"gene_id": "AtWRKY18", "feature": "UTR", "start": 1, "end": 140},
            {"gene_id": "AtWRKY18", "feature": "CDS", "start": 141, "end": 540},
            {"gene_id": "AtWRKY18", "feature": "CDS", "start": 790, "end": 1350},
            {"gene_id": "AtWRKY18", "feature": "CDS", "start": 1620, "end": 1980},
            {"gene_id": "AtWRKY18", "feature": "UTR", "start": 1981, "end": 2120},
            {"gene_id": "AtWRKY40", "feature": "CDS", "start": 1, "end": 490},
            {"gene_id": "AtWRKY40", "feature": "CDS", "start": 740, "end": 1290},
            {"gene_id": "AtWRKY40", "feature": "CDS", "start": 1520, "end": 1890},
            {"gene_id": "AtWRKY53", "feature": "UTR", "start": 1, "end": 160},
            {"gene_id": "AtWRKY53", "feature": "CDS", "start": 161, "end": 710},
            {"gene_id": "AtWRKY53", "feature": "CDS", "start": 1020, "end": 1660},
            {"gene_id": "AtWRKY53", "feature": "UTR", "start": 1661, "end": 1840},
            {"gene_id": "AtWRKY75", "feature": "UTR", "start": 1, "end": 110},
            {"gene_id": "AtWRKY75", "feature": "CDS", "start": 111, "end": 480},
            {"gene_id": "AtWRKY75", "feature": "CDS", "start": 710, "end": 1090},
            {"gene_id": "AtWRKY75", "feature": "UTR", "start": 1091, "end": 1260},
            {"gene_id": "AtORE1", "feature": "UTR", "start": 1, "end": 190},
            {"gene_id": "AtORE1", "feature": "CDS", "start": 191, "end": 640},
            {"gene_id": "AtORE1", "feature": "CDS", "start": 940, "end": 1480},
            {"gene_id": "AtORE1", "feature": "CDS", "start": 1810, "end": 2410},
            {"gene_id": "AtORE1", "feature": "UTR", "start": 2411, "end": 2600},
        ]
        return _df_to_tsv(pd.DataFrame(rows))

    if chart_id in ("gwas_manhattan", "gwas_qq"):
        rows = []
        chroms = ["ChrA01", "ChrA02", "ChrA03", "ChrA04", "ChrA05", "ChrC01", "ChrC02", "ChrC03"]
        snp_idx = 1
        for ci, ch in enumerate(chroms):
            n_snps = 130
            pos = np.sort(rng.integers(100_000, 28_000_000, size=n_snps))
            pvals = rng.uniform(1e-4, 1.0, size=n_snps)
            # Plant flowering-time GWAS peak on ChrA02 (FLC) & ChrC02 (FT)
            if ch == "ChrA02":
                peak = np.abs(pos - 6_500_000) < 1_800_000
                pvals[peak] = 10 ** (-rng.uniform(4.5, 9.8, size=int(peak.sum())))
                best = int(np.argmin(pvals))
            elif ch == "ChrC02":
                peak = np.abs(pos - 16_200_000) < 1_800_000
                pvals[peak] = 10 ** (-rng.uniform(4.2, 8.6, size=int(peak.sum())))
                best = int(np.argmin(pvals))
            else:
                best = -1
            for j, (bp, pv) in enumerate(zip(pos, pvals)):
                snp_name = f"BnaFLC_A02" if (ch == "ChrA02" and j == best) else (
                    f"BnaFT_C02" if (ch == "ChrC02" and j == best) else f"SNP_{snp_idx:04d}"
                )
                rows.append({"SNP": snp_name, "CHR": ch, "BP": int(bp), "P": f"{float(pv):.3e}"})
                snp_idx += 1
        return _df_to_tsv(pd.DataFrame(rows))

    raise ValueError(f"No built-in demo dataset registered for chart '{chart_id}'.")
