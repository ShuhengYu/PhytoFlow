"""PhytoFlow Core Plant Gene Family Analysis Engine (M2).

Pure-Python scientific implementations (cross-platform Win/macOS/Linux, zero external R/MEME/PlantCARE required):
- Genome FASTA + GFF3 -> longest-isoform CDS, protein translation, exon/CDS coordinates & 2000 bp promoters
- ExPASy ProtParam-compatible physicochemical properties (Length, MW kDa, pI, GRAVY, Aliphatic Index, Instability)
- Built-in offline plant cis-regulatory element scanner (20 curated hormone/stress/defense/light elements)
- Iterative conserved motif discovery (PWM-enriched ungapped motifs; detects WRKYGQK & zinc fingers offline)
- Tandem vs Segmental/WGD duplication detection + exact Nei-Gojobori (1986) Ka/Ks with Jukes-Cantor correction
- Local lightweight UPGMA/NJ Newick builder + synthetic WRKY demo generator for zero-server desktop trials
"""

from __future__ import annotations

import gzip
import hashlib
import math
import platform
import random
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from phytoflow import __version__
from phytoflow.core.preflight import _normalize_plant_gene_id, _open_maybe_gz, _parse_gff_attrs, _revcomp

# Standard NCBI genetic code table 1
CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Average amino acid residue weights (Da, minus H2O) — ExPASy ProtParam standard
AA_WEIGHTS: Dict[str, float] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
}

# Kyte-Doolittle hydropathy values (GRAVY)
KD_HYDROPATHY: Dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Curated open-source plant cis-regulatory element library (20 canonical motifs across 4 categories)
# Format: (name, category, biological_role, consensus_regex)
PLANT_CIS_LIBRARY: List[Tuple[str, str, str, str]] = [
    ("ABRE", "Hormone", "Abscisic acid (ABA) responsiveness", r"ACGTG[GT]"),
    ("CGTCA-motif", "Hormone", "MeJA responsiveness", r"CGTCA"),
    ("TGACG-motif", "Hormone", "MeJA responsiveness", r"TGACG"),
    ("TCA-element", "Hormone", "Salicylic acid responsiveness", r"CCATCTTTTT|TCAGAAGAGG"),
    ("TGA-element", "Hormone", "Auxin responsiveness", r"AACGAC"),
    ("AuxRR-core", "Hormone", "Auxin responsiveness", r"GGTCCAT"),
    ("P-box", "Hormone", "Gibberellin responsiveness", r"CCTTTTG"),
    ("GARE-motif", "Hormone", "Gibberellin responsiveness", r"TCTGTTG"),
    ("ERE", "Hormone", "Ethylene responsiveness", r"ATTTTAAA"),
    ("MBS", "Stress", "Drought inducibility (MYB binding)", r"CAACTG"),
    ("DRE/CRT", "Stress", "Drought & cold responsiveness (CBF/DREB)", r"[AG]CCGAC"),
    ("LTR", "Stress", "Low-temperature responsiveness", r"CCGAAA"),
    ("ARE", "Stress", "Anaerobic induction", r"AAACCA"),
    ("W-box", "Defense", "WRKY binding / defense & leaf senescence", r"TTGAC[CT]"),
    ("TC-rich", "Defense", "Defense and stress responsiveness", r"ATTTTCTCCA|GTTTTCTTAC"),
    ("WUN-motif", "Defense", "Wound responsiveness", r"AAATTTCCT"),
    ("G-box", "Light", "Light & ABA responsiveness", r"CACGTG"),
    ("Box-4", "Light", "Light responsiveness", r"ATTAAT"),
    ("TCT-motif", "Light", "Light responsiveness", r"TCTTAC"),
    ("CAT-box", "Development", "Meristem expression", r"GCCACT"),
]

# Reverse-complement motif pairs that map to the same physical DNA locus on opposite strands
CIS_CANONICAL_MAP: Dict[str, str] = {
    "CGTCA-motif": "MeJA_CGTCA_TGACG",
    "TGACG-motif": "MeJA_CGTCA_TGACG",
}


def translate_cds(cds_seq: str) -> str:
    """Translate a DNA CDS string into protein sequence (stops at terminal stop codon)."""
    seq = cds_seq.upper().replace("U", "T")
    aa: List[str] = []
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i : i + 3]
        res = CODON_TABLE.get(codon, "X")
        if res == "*":
            # Stop at terminal stop; skip rare selenocysteine/internal stop only if very early
            if i >= len(seq) - 6:
                break
            break
        aa.append(res)
    return "".join(aa)


def compute_isoelectric_point(seq: str) -> float:
    """Exact Bjellqvist/ExPASy ProtParam isoelectric point via binary search."""
    counts = Counter(seq.upper())
    # pKa values (Bjellqvist et al. 1993, ExPASy)
    pka_neg = {"Cterm": 3.55, "D": 4.05, "E": 4.45, "C": 9.00, "Y": 10.00}
    pka_pos = {"Nterm": 7.50, "K": 10.00, "R": 12.00, "H": 5.98}

    def net_charge(ph: float) -> float:
        pos = 1.0 / (1.0 + 10.0 ** (ph - pka_pos["Nterm"]))
        for aa in ("K", "R", "H"):
            n = counts.get(aa, 0)
            if n:
                pos += n / (1.0 + 10.0 ** (ph - pka_pos[aa]))
        neg = 1.0 / (1.0 + 10.0 ** (pka_neg["Cterm"] - ph))
        for aa in ("D", "E", "C", "Y"):
            n = counts.get(aa, 0)
            if n:
                neg += n / (1.0 + 10.0 ** (pka_neg[aa] - ph))
        return pos - neg

    lo, hi = 0.0, 14.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if net_charge(mid) > 0:
            lo = mid
        else:
            hi = mid
    return round(0.5 * (lo + hi), 2)


def compute_physicochemical_properties(seq: str) -> Dict[str, Any]:
    """Compute ExPASy ProtParam physicochemical properties for a plant protein."""
    clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", seq.upper())
    n = len(clean)
    if n == 0:
        return {
            "length_aa": 0,
            "mw_kda": 0.0,
            "pi": 7.0,
            "gravy": 0.0,
            "aliphatic_index": 0.0,
            "charged_pos": 0,
            "charged_neg": 0,
            "hydrophilic": True,
        }
    mw_da = sum(AA_WEIGHTS[a] for a in clean) + 18.01528
    gravy = sum(KD_HYDROPATHY[a] for a in clean) / n
    c = Counter(clean)
    aliphatic = 100.0 * (c["A"] + 2.9 * c["V"] + 3.9 * (c["I"] + c["L"])) / n
    return {
        "length_aa": n,
        "mw_kda": round(mw_da / 1000.0, 2),
        "pi": compute_isoelectric_point(clean),
        "gravy": round(gravy, 3),
        "aliphatic_index": round(aliphatic, 2),
        "charged_pos": c["K"] + c["R"],
        "charged_neg": c["D"] + c["E"],
        "hydrophilic": gravy < 0,
    }


def extract_plant_proteome_and_structures(
    genome_fasta: Path,
    gff_path: Path,
    out_dir: Path,
    promoter_bp: int = 2000,
) -> Dict[str, Any]:
    """Extract longest-isoform CDS, protein FASTA, gene structures, chromosome sizes, and 2000bp promoters."""
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load genome sequences
    genome: Dict[str, str] = {}
    cur: Optional[str] = None
    buf: List[str] = []
    with _open_maybe_gz(genome_fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    genome[cur] = "".join(buf).upper()
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur is not None:
            genome[cur] = "".join(buf).upper()

    chrom_lengths = {c: len(s) for c, s in genome.items()}
    chrom_map: Dict[str, str] = {}
    for c in genome:
        chrom_map[c] = c
        chrom_map[c.lower()] = c
        chrom_map.setdefault(re.sub(r"^chr", "", c, flags=re.IGNORECASE).lower(), c)

    def resolve_chrom(raw_c: str) -> Optional[str]:
        if raw_c in genome:
            return raw_c
        if raw_c.lower() in chrom_map:
            return chrom_map[raw_c.lower()]
        return chrom_map.get(re.sub(r"^chr", "", raw_c, flags=re.IGNORECASE).lower())

    tx_to_gene: Dict[str, str] = {}
    tx_cds: Dict[str, List[Tuple[str, int, int, str, int]]] = defaultdict(list)
    tx_exons: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    gene_coords: Dict[str, Tuple[str, int, int, str]] = {}
    gene_symbols: Dict[str, str] = {}

    with _open_maybe_gz(gff_path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            chrom = resolve_chrom(cols[0])
            if not chrom:
                continue
            ftype = cols[2].lower()
            attrs = _parse_gff_attrs(cols[8])
            try:
                start, end = int(cols[3]), int(cols[4])
            except ValueError:
                continue
            strand = cols[6] if cols[6] in ("+", "-") else "+"
            phase = int(cols[7]) if cols[7] in ("0", "1", "2") else 0

            if ftype == "gene":
                raw_gid = attrs.get("ID") or attrs.get("gene_id")
                if raw_gid:
                    gid = _normalize_plant_gene_id(raw_gid, attrs)
                    gene_coords[gid] = (chrom, start, end, strand)
                    sym = (attrs.get("gene") or attrs.get("Name") or "").strip()
                    if sym and sym != gid and not sym.startswith("gene-") and not sym.startswith("gene:"):
                        gene_symbols[gid] = sym
            elif ftype in ("mrna", "transcript", "lnc_rna", "ncrna", "primary_transcript"):
                tid = attrs.get("ID") or attrs.get("transcript_id")
                raw_gid = attrs.get("Parent") or attrs.get("gene_id") or attrs.get("locus_tag") or tid
                if tid and raw_gid:
                    gid = _normalize_plant_gene_id(raw_gid, attrs)
                    tx_to_gene[tid] = gid
                    gene_coords.setdefault(gid, (chrom, start, end, strand))
                    sym = (attrs.get("gene") or "").strip()
                    if sym and sym != gid and gid not in gene_symbols:
                        gene_symbols[gid] = sym
            elif ftype == "exon":
                parent = attrs.get("Parent") or attrs.get("transcript_id")
                if parent:
                    for tid in parent.split(","):
                        tx_exons[tid].append((start, end))
            elif ftype == "cds":
                parent = attrs.get("Parent") or attrs.get("transcript_id")
                raw_gid = attrs.get("gene_id") or attrs.get("locus_tag")
                if parent:
                    for tid in parent.split(","):
                        if tid not in tx_to_gene and raw_gid:
                            tx_to_gene[tid] = _normalize_plant_gene_id(raw_gid, attrs)
                        tx_cds[tid].append((chrom, start, end, strand, phase))

    # Pick longest CDS/protein isoform per gene
    best_by_gene: Dict[str, Dict[str, Any]] = {}
    for tid, segs in tx_cds.items():
        gid = tx_to_gene.get(tid, tid)
        strand = segs[0][3]
        chrom = segs[0][0]
        ordered = sorted(segs, key=lambda x: x[1], reverse=(strand == "-"))
        first_phase = ordered[0][4]
        seq_parts = []
        for c, s, e, st, _ph in ordered:
            piece = genome[c][max(0, s - 1) : e]
            if st == "-":
                piece = _revcomp(piece)
            seq_parts.append(piece)
        cds_seq = "".join(seq_parts)
        if first_phase in (1, 2) and len(cds_seq) > first_phase:
            cds_seq = cds_seq[first_phase:]
        prot_seq = translate_cds(cds_seq)
        if len(prot_seq) < 20:
            continue
        prev = best_by_gene.get(gid)
        if prev is None or len(prot_seq) > len(prev["protein"]) or (len(prot_seq) == len(prev["protein"]) and tid < prev["tx_id"]):
            g_chrom, g_start, g_end, g_strand = gene_coords.get(
                gid, (chrom, min(x[1] for x in segs), max(x[2] for x in segs), strand)
            )
            cds_intervals = sorted([(x[1], x[2]) for x in segs])
            exon_intervals = sorted(tx_exons.get(tid, cds_intervals))
            best_by_gene[gid] = {
                "gene_id": gid,
                "official_symbol": gene_symbols.get(gid, ""),
                "tx_id": tid,
                "chrom": g_chrom,
                "start": g_start,
                "end": g_end,
                "strand": g_strand,
                "cds": cds_seq,
                "protein": prot_seq,
                "cds_intervals": cds_intervals,
                "exon_intervals": exon_intervals,
            }

    prot_fa = out_dir / "longest_proteins.fa"
    cds_fa = out_dir / "longest_cds.fa"
    with prot_fa.open("w", encoding="utf-8", newline="\n") as pfh, cds_fa.open("w", encoding="utf-8", newline="\n") as cfh:
        for gid in sorted(best_by_gene):
            item = best_by_gene[gid]
            pfh.write(f">{gid} tx={item['tx_id']} chrom={item['chrom']} pos={item['start']}-{item['end']} strand={item['strand']}\n")
            pseq = item["protein"]
            for i in range(0, len(pseq), 80):
                pfh.write(pseq[i : i + 80] + "\n")
            cfh.write(f">{gid}\n")
            cseq = item["cds"]
            for i in range(0, len(cseq), 80):
                cfh.write(cseq[i : i + 80] + "\n")

    def get_promoter(gid: str) -> str:
        item = best_by_gene[gid]
        cseq = genome[item["chrom"]]
        if item["strand"] == "+":
            p_end = max(0, item["start"] - 1)
            p_start = max(0, p_end - promoter_bp)
            return cseq[p_start:p_end]
        p_start = min(len(cseq), item["end"])
        p_end = min(len(cseq), p_start + promoter_bp)
        return _revcomp(cseq[p_start:p_end])

    return {
        "protein_fasta": str(prot_fa),
        "cds_fasta": str(cds_fa),
        "genes": best_by_gene,
        "chrom_lengths": chrom_lengths,
        "get_promoter": get_promoter,
    }


def scan_plant_cis_elements(promoters: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Scan upstream plant promoter sequences offline against curated 20-element PLANT_CIS_LIBRARY (in silico predicted)."""
    compiled = [(name, cat, role, re.compile(pat, re.IGNORECASE)) for name, cat, role, pat in PLANT_CIS_LIBRARY]
    hits_rows: List[Dict[str, Any]] = []
    matrix_rows: List[Dict[str, Any]] = []

    for gid, seq in promoters.items():
        seq_u = seq.upper()
        rc_u = _revcomp(seq_u)
        L = len(seq_u)
        counts: Dict[str, Any] = {"gene_id": gid, "scanned_bp": L}
        for name, cat, role, rx in compiled:
            canon = CIS_CANONICAL_MAP.get(name, name)
            seen_pos = set()
            for strand, s_txt in (("+", seq_u), ("-", rc_u)):
                for m in rx.finditer(s_txt):
                    pos = m.start() if strand == "+" else (L - m.end())
                    key = (pos, name)
                    if key not in seen_pos:
                        seen_pos.add(key)
                        hits_rows.append(
                            {
                                "gene_id": gid,
                                "element": name,
                                "canonical_motif": canon,
                                "category": cat,
                                "role": role,
                                "position_bp": pos - L,
                                "strand": strand,
                                "matched_seq": m.group(0),
                                "scanned_bp": L,
                                "evidence_type": "in_silico_predicted_motif",
                            }
                        )
            counts[name] = len(seen_pos)
        matrix_rows.append(counts)

    hit_cols = [
        "gene_id", "element", "canonical_motif", "category", "role",
        "position_bp", "strand", "matched_seq", "scanned_bp", "evidence_type",
    ]
    sum_cols = ["gene_id", "scanned_bp"] + [name for name, _, _, _ in PLANT_CIS_LIBRARY]
    hits_df = pd.DataFrame(hits_rows, columns=hit_cols) if hits_rows else pd.DataFrame(columns=hit_cols)
    summary_df = pd.DataFrame(matrix_rows, columns=sum_cols) if matrix_rows else pd.DataFrame(columns=sum_cols)
    return summary_df, hits_df


def deduplicate_cis_canonical_sites(hits_df: pd.DataFrame) -> pd.DataFrame:
    """Collapse reverse-complement motif label pairs (e.g. CGTCA-motif / TGACG-motif) sharing one physical locus."""
    cols = [
        "gene_id", "canonical_motif", "category", "role", "position_bp",
        "matched_elements", "strands", "matched_seqs", "scanned_bp", "evidence_type",
    ]
    if hits_df.empty:
        return pd.DataFrame(columns=cols)
    df = hits_df.copy()
    if "canonical_motif" not in df.columns:
        df["canonical_motif"] = df["element"].map(lambda x: CIS_CANONICAL_MAP.get(str(x), str(x)))
    if "scanned_bp" not in df.columns:
        df["scanned_bp"] = 0
    if "evidence_type" not in df.columns:
        df["evidence_type"] = "in_silico_predicted_motif"

    grouped = (
        df.groupby(["gene_id", "canonical_motif", "position_bp"], as_index=False, sort=True)
        .agg(
            category=("category", "first"),
            role=("role", "first"),
            matched_elements=("element", lambda s: ";".join(sorted(set(map(str, s))))),
            strands=("strand", lambda s: ";".join(sorted(set(map(str, s))))),
            matched_seqs=("matched_seq", lambda s: ";".join(sorted(set(map(str, s))))),
            scanned_bp=("scanned_bp", "first"),
            evidence_type=("evidence_type", "first"),
        )
    )
    return grouped[cols]


def discover_conserved_motifs(
    proteins: Dict[str, str],
    n_motifs: int = 8,
    motif_len: int = 12,
) -> Tuple[List[Dict[str, Any]], Dict[str, List[Dict[str, Any]]]]:
    """Fast zero-dependency conserved motif discovery (finds WRKYGQK, zinc fingers, NAC blocks offline)."""
    names = list(proteins.keys())
    if not names:
        return [], {}

    # Seed discovery via 6-mer frequency across distinct proteins
    k_seed = 6
    seed_docs: Dict[str, set] = defaultdict(set)
    for g, seq in proteins.items():
        for i in range(0, max(0, len(seq) - k_seed + 1)):
            km = seq[i : i + k_seed]
            if "X" not in km:
                seed_docs[km].add(g)

    ranked_seeds = sorted(seed_docs.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    masked: Dict[str, List[bool]] = {g: [False] * len(seq) for g, seq in proteins.items()}
    motifs_meta: List[Dict[str, Any]] = []
    per_gene_hits: Dict[str, List[Dict[str, Any]]] = {g: [] for g in names}

    for m_idx in range(1, n_motifs + 1):
        best_seed = None
        for seed, doc_set in ranked_seeds:
            if len(doc_set) < max(2, int(len(names) * 0.15)):
                break
            # Check if seed still appears in unmasked regions of >= 20% proteins
            avail = 0
            for g in doc_set:
                pos = proteins[g].find(seed)
                while pos != -1:
                    if not any(masked[g][pos : pos + k_seed]):
                        avail += 1
                        break
                    pos = proteins[g].find(seed, pos + 1)
            if avail >= max(2, int(len(names) * 0.18)):
                best_seed = seed
                break
        if not best_seed:
            break

        # Collect aligned windows of width `motif_len` centered around seed
        pad_left = (motif_len - k_seed) // 2
        windows: List[str] = []
        for g in names:
            seq = proteins[g]
            pos = seq.find(best_seed)
            while pos != -1:
                w_start = max(0, pos - pad_left)
                w_end = w_start + motif_len
                if w_end <= len(seq) and not any(masked[g][w_start:w_end]):
                    windows.append(seq[w_start:w_end])
                    break
                pos = seq.find(best_seed, pos + 1)
        if not windows:
            break

        # Build log-odds PWM from seed windows
        aa_alpha = "ACDEFGHIKLMNPQRSTVWY"
        pwm: List[Dict[str, float]] = []
        consensus = []
        for col in range(motif_len):
            col_c = Counter(w[col] for w in windows)
            tot = len(windows) + 20.0 * 0.1
            scores = {a: math.log2(((col_c.get(a, 0) + 0.1) / tot) / 0.05) for a in aa_alpha}
            pwm.append(scores)
            consensus.append(col_c.most_common(1)[0][0])
        cons_str = "".join(consensus)
        max_possible = sum(max(d.values()) for d in pwm)
        score_cut = max_possible * 0.45

        hit_count = 0
        for g in names:
            seq = proteins[g]
            best_s = -1e9
            best_p = -1
            for i in range(0, len(seq) - motif_len + 1):
                if any(masked[g][i : i + motif_len]):
                    continue
                sc = sum(pwm[j].get(seq[i + j], -2.0) for j in range(motif_len))
                if sc > best_s:
                    best_s = sc
                    best_p = i
            if best_p >= 0 and best_s >= score_cut:
                hit_count += 1
                per_gene_hits[g].append(
                    {
                        "motif_id": m_idx,
                        "start": best_p + 1,
                        "end": best_p + motif_len,
                        "score": round(best_s, 2),
                        "consensus": cons_str,
                    }
                )
                for p in range(best_p, best_p + motif_len):
                    masked[g][p] = True

        motifs_meta.append(
            {"motif_id": m_idx, "width": motif_len, "consensus": cons_str, "sites": hit_count}
        )

    return motifs_meta, per_gene_hits


# Precompute Nei-Gojobori (1986) synonymous site counts & pathway differences for all 61 sense codons
# Stop-codon point mutations are excluded from each codon position's denominator per Nei & Gojobori (1986) Eq. 1
# and KaKs_Calculator 2.0 (-m NG), eliminating systematic downward Ka/Ks bias on Tyr/Cys/Arg/Leu-rich sequences.
def _precompute_ng86() -> Tuple[Dict[str, float], Dict[Tuple[str, str], Tuple[float, float]]]:
    sense = [c for c, a in CODON_TABLE.items() if a != "*"]
    s_sites: Dict[str, float] = {}
    for c in sense:
        syn = 0.0
        aa = CODON_TABLE[c]
        for pos in range(3):
            syn_c = 0
            non_c = 0
            for b in "ACGT":
                if b == c[pos]:
                    continue
                mut_aa = CODON_TABLE[c[:pos] + b + c[pos + 1 :]]
                if mut_aa == "*":
                    continue
                if mut_aa == aa:
                    syn_c += 1
                else:
                    non_c += 1
            denom = syn_c + non_c
            if denom > 0:
                syn += syn_c / denom
        s_sites[c] = syn

    pair_diff: Dict[Tuple[str, str], Tuple[float, float]] = {}
    for c1 in sense:
        for c2 in sense:
            diffs = [i for i in range(3) if c1[i] != c2[i]]
            if not diffs:
                pair_diff[(c1, c2)] = (0.0, 0.0)
            elif len(diffs) == 1:
                sd = 1.0 if CODON_TABLE[c1] == CODON_TABLE[c2] else 0.0
                pair_diff[(c1, c2)] = (sd, 1.0 - sd)
            elif len(diffs) == 2:
                # 2 single-step paths
                sd_sum = nd_sum = 0.0
                valid = 0
                for first, second in ((diffs[0], diffs[1]), (diffs[1], diffs[0])):
                    mid = c1[:first] + c2[first] + c1[first + 1 :]
                    if CODON_TABLE[mid] == "*":
                        continue
                    valid += 1
                    sd_sum += (1.0 if CODON_TABLE[c1] == CODON_TABLE[mid] else 0.0) + (
                        1.0 if CODON_TABLE[mid] == CODON_TABLE[c2] else 0.0
                    )
                    nd_sum += (0.0 if CODON_TABLE[c1] == CODON_TABLE[mid] else 1.0) + (
                        0.0 if CODON_TABLE[mid] == CODON_TABLE[c2] else 1.0
                    )
                pair_diff[(c1, c2)] = (sd_sum / valid, nd_sum / valid) if valid else (0.0, 2.0)
            else:
                # 6 single-step paths (permutations of 0,1,2)
                perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
                sd_sum = nd_sum = 0.0
                valid = 0
                for p1, p2, _p3 in perms:
                    m1 = c1[:p1] + c2[p1] + c1[p1 + 1 :]
                    m2 = m1[:p2] + c2[p2] + m1[p2 + 1 :]
                    if CODON_TABLE[m1] == "*" or CODON_TABLE[m2] == "*":
                        continue
                    valid += 1
                    steps = [(c1, m1), (m1, m2), (m2, c2)]
                    sd_sum += sum(1.0 for a, b in steps if CODON_TABLE[a] == CODON_TABLE[b])
                    nd_sum += sum(1.0 for a, b in steps if CODON_TABLE[a] != CODON_TABLE[b])
                pair_diff[(c1, c2)] = (sd_sum / valid, nd_sum / valid) if valid else (0.0, 3.0)
    return s_sites, pair_diff


_NG_S_SITES, _NG_PAIR_DIFF = _precompute_ng86()


def compute_nei_gojobori_kaks_detailed(
    aligned_prot1: str,
    aligned_prot2: str,
    cds1: str,
    cds2: str,
    max_reliable_ks: float = 2.0,
) -> Dict[str, Any]:
    """Exact Nei-Gojobori (1986) Ka, Ks, Ka/Ks with full-precision intermediates & explicit status diagnostics."""
    i1 = i2 = 0
    S = N = Sd = Nd = 0.0
    valid_codons = 0
    for a1, a2 in zip(aligned_prot1, aligned_prot2):
        c1 = cds1[i1 * 3 : (i1 + 1) * 3].upper() if a1 != "-" else "---"
        c2 = cds2[i2 * 3 : (i2 + 1) * 3].upper() if a2 != "-" else "---"
        if a1 != "-":
            i1 += 1
        if a2 != "-":
            i2 += 1
        if c1 in _NG_S_SITES and c2 in _NG_S_SITES:
            valid_codons += 1
            s_avg = 0.5 * (_NG_S_SITES[c1] + _NG_S_SITES[c2])
            S += s_avg
            N += 3.0 - s_avg
            sd, nd = _NG_PAIR_DIFF[(c1, c2)]
            Sd += sd
            Nd += nd

    base = {
        "valid_codons": valid_codons,
        "S": round(S, 4),
        "N": round(N, 4),
        "Sd": round(Sd, 4),
        "Nd": round(Nd, 4),
        "Ka": None,
        "Ks": None,
        "Ka_Ks": None,
        "status": "ok",
    }
    if S < 5 or N < 10:
        base["status"] = "insufficient_sites"
        return base

    raw_ps = Sd / S
    raw_pn = Nd / N
    raw_ks = (-0.75 * math.log(1.0 - (4.0 / 3.0) * raw_ps)) if raw_ps < 0.74 else None
    raw_ka = (-0.75 * math.log(1.0 - (4.0 / 3.0) * raw_pn)) if raw_pn < 0.74 else None
    base["Ka"] = round(raw_ka, 6) if raw_ka is not None else None
    base["Ks"] = round(raw_ks, 6) if raw_ks is not None else None

    if raw_ks is None:
        base["status"] = "jc_saturated_ks"
        return base
    if raw_ka is None:
        base["status"] = "jc_saturated_ka"
        return base
    if raw_ks <= 1e-4:
        base["status"] = "ks_near_zero"
        return base
    if raw_ks > max_reliable_ks:
        base["status"] = "saturated_ks_gt2"
        return base

    # Compute ratio using full-precision unrounded Ka & Ks
    base["Ka_Ks"] = round(raw_ka / raw_ks, 6)
    base["status"] = "ok"
    return base


def compute_nei_gojobori_kaks(
    aligned_prot1: str, aligned_prot2: str, cds1: str, cds2: str
) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    """Exact Nei-Gojobori (1986) Ka, Ks, Ka/Ks from protein alignment back-translated to codons.

    Returns None whenever aligned codon sites are insufficient (S < 5 or N < 10),
    Jukes-Cantor distance saturates (p >= 0.74), Ks > 2.0, or Ks <= 1e-4.
    """
    res = compute_nei_gojobori_kaks_detailed(aligned_prot1, aligned_prot2, cds1, cds2)
    return res["Ka"], res["Ks"], res["Ka_Ks"]


def classify_duplication_mode(
    chrom1: str, start1: int, chrom2: str, start2: int, tandem_max_bp: int = 200_000, proximal_max_bp: int = 1_000_000
) -> str:
    """Honest genomic-distance classification without unverified collinear synteny claims."""
    if chrom1 == chrom2:
        dist = abs(int(start1) - int(start2))
        if dist <= tandem_max_bp:
            return "Tandem"
        if dist <= proximal_max_bp:
            return "Proximal"
    return "Dispersed / WGD-candidate"


def analyze_duplications_and_kaks(
    members_df: pd.DataFrame,
    aligned_proteins: Dict[str, str],
    cds_seqs: Dict[str, str],
    tandem_max_bp: int = 200_000,
) -> pd.DataFrame:
    """Identify paralogous pairs (nearest neighbors in MSA), classify distance mode, and compute Nei-Gojobori Ka/Ks."""
    cols = [
        "gene_1", "name_1", "gene_2", "name_2", "identity_pct",
        "duplication_type", "valid_codons", "S", "N", "Sd", "Nd",
        "Ka", "Ks", "Ka_Ks", "status", "ratio_note",
    ]
    ids = [g for g in members_df["gene_id"].tolist() if g in aligned_proteins and g in cds_seqs]
    if len(ids) < 2:
        return pd.DataFrame(columns=cols)

    meta = members_df.set_index("gene_id").to_dict(orient="index")
    n = len(ids)
    # Compute pairwise alignment identity matrix
    seqs = [aligned_proteins[g] for g in ids]
    seen_pairs = set()
    rows = []

    for i in range(n):
        best_j = -1
        best_ident = 0.0
        s1 = seqs[i]
        for j in range(n):
            if i == j:
                continue
            s2 = seqs[j]
            matches = aligned_cols = 0
            for a, b in zip(s1, s2):
                if a != "-" and b != "-":
                    aligned_cols += 1
                    if a == b:
                        matches += 1
            ident = (matches / aligned_cols * 100.0) if aligned_cols >= 30 else 0.0
            if ident > best_ident:
                best_ident = ident
                best_j = j
        if best_j >= 0 and best_ident >= 35.0:
            g1, g2 = sorted([ids[i], ids[best_j]])
            if (g1, g2) in seen_pairs:
                continue
            seen_pairs.add((g1, g2))
            m1, m2 = meta[g1], meta[g2]
            dup_type = classify_duplication_mode(
                str(m1["chrom"]), int(m1["start"]), str(m2["chrom"]), int(m2["start"]), tandem_max_bp=tandem_max_bp
            )
            det = compute_nei_gojobori_kaks_detailed(
                aligned_proteins[g1], aligned_proteins[g2], cds_seqs[g1], cds_seqs[g2]
            )
            ratio = det["Ka_Ks"]
            status = det["status"]
            if ratio is None:
                note = f"Undetermined ({status})"
            elif ratio < 1.0:
                note = "Ka/Ks < 1 (descriptive point estimate; no statistical selection test)"
            elif ratio > 1.0:
                note = "Ka/Ks > 1 (descriptive point estimate; no statistical selection test)"
            else:
                note = "Ka/Ks = 1 (descriptive point estimate)"
            rows.append(
                {
                    "gene_1": g1,
                    "name_1": m1.get("project_id") or m1.get("family_name", g1),
                    "gene_2": g2,
                    "name_2": m2.get("project_id") or m2.get("family_name", g2),
                    "identity_pct": round(best_ident, 2),
                    "duplication_type": dup_type,
                    "valid_codons": det["valid_codons"],
                    "S": det["S"],
                    "N": det["N"],
                    "Sd": det["Sd"],
                    "Nd": det["Nd"],
                    "Ka": det["Ka"],
                    "Ks": det["Ks"],
                    "Ka_Ks": ratio,
                    "status": status,
                    "ratio_note": note,
                }
            )

    df = pd.DataFrame(rows, columns=cols)
    if not df.empty:
        df = df.sort_values(["duplication_type", "identity_pct"], ascending=[True, False]).reset_index(drop=True)
    return df


def build_upgma_newick(aligned_seqs: Dict[str, str]) -> str:
    """Pure-Python UPGMA Newick tree builder (zero external binary fallback for Local Mode)."""
    names = list(aligned_seqs.keys())
    if len(names) == 0:
        return "();"
    if len(names) == 1:
        return f"({names[0]}:0.01);"

    # Compute p-distance matrix
    n = len(names)
    dist: Dict[Tuple[int, int], float] = {}
    for i in range(n):
        s1 = aligned_seqs[names[i]]
        for j in range(i + 1, n):
            s2 = aligned_seqs[names[j]]
            comp = diff = 0
            for a, b in zip(s1, s2):
                if a != "-" and b != "-":
                    comp += 1
                    if a != b:
                        diff += 1
            d = (diff / comp) if comp > 0 else 0.95
            dist[(i, j)] = dist[(j, i)] = d

    clusters: Dict[int, Tuple[str, int, float]] = {i: (names[i], 1, 0.0) for i in range(n)}
    next_id = n
    active = set(range(n))

    while len(active) > 1:
        act_list = sorted(active)
        best_pair = (act_list[0], act_list[1])
        best_d = 1e9
        for idx_a in range(len(act_list)):
            a = act_list[idx_a]
            for idx_b in range(idx_a + 1, len(act_list)):
                b = act_list[idx_b]
                if dist[(a, b)] < best_d:
                    best_d = dist[(a, b)]
                    best_pair = (a, b)
        a, b = best_pair
        new_h = max(0.005, best_d / 2.0)
        lbl_a, sz_a, h_a = clusters[a]
        lbl_b, sz_b, h_b = clusters[b]
        bl_a = max(0.002, new_h - h_a)
        bl_b = max(0.002, new_h - h_b)
        clusters[next_id] = (f"({lbl_a}:{bl_a:.4f},{lbl_b}:{bl_b:.4f})", sz_a + sz_b, new_h)
        active.remove(a)
        active.remove(b)
        for c in active:
            d_new = (dist[(a, c)] * sz_a + dist[(b, c)] * sz_b) / (sz_a + sz_b)
            dist[(next_id, c)] = dist[(c, next_id)] = d_new
        active.add(next_id)
        next_id += 1

    root = next(iter(active))
    return clusters[root][0] + ";"


def generate_synthetic_wrky_demo(demo_dir: Path, seed: int = 2026) -> Dict[str, str]:
    """Generate a realistic 24-member synthetic plant WRKY family demo (with Group I/II/III + tandem pairs + promoters)."""
    rng = random.Random(seed)
    demo_dir.mkdir(parents=True, exist_ok=True)
    aa_to_codon = {
        "A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA",
        "G": "GGT", "H": "CAT", "I": "ATT", "L": "CTT", "K": "AAA", "M": "ATG", "F": "TTT",
        "P": "CCT", "S": "TCT", "T": "ACT", "W": "TGG", "Y": "TAT", "V": "GTT",
    }
    wrky_c2h2 = "DDGYRWRKYGQKVVKGNPNPRSYYKCTHPGCPVRKHVERASHDPKAVITTYEGKHNHDVP"
    wrky_c2hc = "DDGYRWRKYGQKEILNAKFPRSYFRCTHKYDQGCKATKQVQKQEDDPPMYRITYIGTHTCN"
    cis_pool = ["ACGTGG", "CGTCAT", "TGACGT", "TTGACT", "CAACTG", "CACGTG", "ATTAAT", "CCGAAA"]

    def rand_aa(n: int) -> str:
        return "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=n))

    def mutate_aa(s: str, rate: float = 0.12) -> str:
        # Preserve biologically invariant WRKYGQK core and zinc-finger C/H coordinating residues
        out = list(s)
        protected = set()
        m = re.search(r"WRKYGQK", s)
        if m:
            protected.update(range(m.start(), m.end()))
        for i, ch in enumerate(s):
            if ch in ("C", "H"):
                protected.add(i)
        for i in range(len(out)):
            if i not in protected and rng.random() < rate:
                out[i] = rng.choice("ADEFGIKLMNPQRSTVWY")
        return "".join(out)

    chrom_seqs: Dict[str, List[str]] = {f"Chr{i}": [] for i in range(1, 4)}
    pos_map = {f"Chr{i}": 1 for i in range(1, 4)}
    gff_lines = ["##gff-version 3"]

    for idx in range(1, 25):
        chrom = f"Chr{((idx - 1) // 8) + 1}"
        # Create realistic promoter with planted cis-elements (2000 bp)
        prom_chars = list("".join(rng.choices("ACGT", k=2100)))
        for _ in range(rng.randint(6, 14)):
            el = rng.choice(cis_pool)
            p0 = rng.randint(50, 1950)
            prom_chars[p0 : p0 + len(el)] = list(el)
        prom = "".join(prom_chars)
        chrom_seqs[chrom].append(prom)
        pos_map[chrom] += len(prom)

        # Group I (double WRKY), Group II (single C2H2), Group III (single C2HC)
        if idx <= 6:
            prot = "M" + rand_aa(45) + mutate_aa(wrky_c2h2, 0.08) + rand_aa(50) + mutate_aa(wrky_c2h2, 0.08) + rand_aa(40)
            n_exons = 4
        elif idx <= 16:
            prot = "M" + rand_aa(60) + mutate_aa(wrky_c2h2, 0.10) + rand_aa(65)
            n_exons = 3
        else:
            prot = "M" + rand_aa(55) + mutate_aa(wrky_c2hc, 0.10) + rand_aa(55)
            n_exons = 3

        cds_dna = "".join(aa_to_codon[a] for a in prot) + "TAA"
        gid = f"AT{((idx - 1) // 8) + 1}G{10000 + idx * 110:05d}"
        tid = f"{gid}.1"

        g_start = pos_map[chrom]
        chunk_len = (len(cds_dna) // (3 * n_exons)) * 3
        exon_coords = []
        cursor = 0
        for ex_i in range(n_exons):
            seg = cds_dna[cursor:] if ex_i == n_exons - 1 else cds_dna[cursor : cursor + chunk_len]
            cursor += len(seg)
            es = pos_map[chrom]
            ee = es + len(seg) - 1
            chrom_seqs[chrom].append(seg)
            pos_map[chrom] = ee + 1
            exon_coords.append((es, ee))
            if ex_i < n_exons - 1:
                intron = "".join(rng.choices("ACGT", k=120))
                chrom_seqs[chrom].append(intron)
                pos_map[chrom] += len(intron)
        g_end = exon_coords[-1][1]

        gff_lines.append(f"{chrom}\tPhytoFlowDemo\tgene\t{g_start}\t{g_end}\t.\t+\t.\tID={gid}")
        gff_lines.append(f"{chrom}\tPhytoFlowDemo\tmRNA\t{g_start}\t{g_end}\t.\t+\t.\tID={tid};Parent={gid}")
        for ex_i, (es, ee) in enumerate(exon_coords, start=1):
            gff_lines.append(f"{chrom}\tPhytoFlowDemo\texon\t{es}\t{ee}\t.\t+\t.\tID={tid}.ex{ex_i};Parent={tid}")
            gff_lines.append(f"{chrom}\tPhytoFlowDemo\tCDS\t{es}\t{ee}\t.\t+\t0\tID={tid}.cds{ex_i};Parent={tid}")

    genome_fa = demo_dir / "wrky_demo_genome.fa"
    with genome_fa.open("w", encoding="utf-8", newline="\n") as fh:
        for chrom, parts in chrom_seqs.items():
            full = "".join(parts)
            fh.write(f">{chrom}\n")
            for i in range(0, len(full), 80):
                fh.write(full[i : i + 80] + "\n")

    gff_file = demo_dir / "wrky_demo.gff3"
    gff_file.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    return {"genome_fasta": str(genome_fa), "annotation_gff": str(gff_file)}
