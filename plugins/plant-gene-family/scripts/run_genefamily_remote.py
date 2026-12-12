#!/usr/bin/env python3
"""Self-contained Remote Linux One-Click Plant Gene Family Orchestrator (Python stdlib ONLY).

Runs detached on Linux servers (e.g., gls) inside user-space Conda env `phytoflow_gf` (no root / no Docker):
  1. Genome FASTA + GFF3 -> longest-isoform CDS/Proteins, exon/CDS coordinates & 2000 bp promoters
  2. Real HMMER3 (`hmmsearch --domtblout`) + optional `makeblastdb`/`blastp` identification
  3. Exact ExPASy ProtParam physicochemical Table 1
  4. Real `mafft` MSA + real `FastTree` / `iqtree3` ML phylogeny + conserved motif discovery
  5. Tandem vs WGD/Segmental duplication classification + exact Nei-Gojobori (1986) Ka/Ks from MAFFT alignment
  6. Offline 2000 bp plant cis-regulatory element scanner (20 curated hormone/stress/defense/light elements)
  7. Emits compact results/ directory + reproducibility_bundle.json for desktop figure & linked RNA-seq rendering
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import traceback
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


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

AA_WEIGHTS: Dict[str, float] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
}

KD_HYDROPATHY: Dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

PLANT_CIS_LIBRARY = [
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

CIS_CANONICAL_MAP: Dict[str, str] = {
    "CGTCA-motif": "MeJA_CGTCA_TGACG",
    "TGACG-motif": "MeJA_CGTCA_TGACG",
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def open_maybe_gz(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def parse_gff_attrs(attr_str: str) -> Dict[str, str]:
    attrs: Dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = v.strip().strip('"')
        else:
            parts = item.split(None, 1)
            if len(parts) == 2:
                attrs[parts[0].strip()] = parts[1].strip().strip('"')
    return attrs


def normalize_gene_id(raw_id: str, attrs: Dict[str, str]) -> str:
    gid = raw_id.split(",")[0].strip()
    if gid.startswith("gene-") or gid.startswith("gene:"):
        gid = gid[5:]
    locus = (attrs.get("locus_tag") or "").strip()
    if locus and (gid.startswith("LOC") or gid.isdigit() or gid == locus):
        return locus
    return gid


def translate_cds(cds_seq: str) -> str:
    seq = cds_seq.upper().replace("U", "T")
    aa = []
    for i in range(0, len(seq) - 2, 3):
        r = CODON_TABLE.get(seq[i : i + 3], "X")
        if r == "*":
            break
        aa.append(r)
    return "".join(aa)


def compute_pi(seq: str) -> float:
    counts = Counter(seq.upper())
    pka_neg = {"Cterm": 3.55, "D": 4.05, "E": 4.45, "C": 9.00, "Y": 10.00}
    pka_pos = {"Nterm": 7.50, "K": 10.00, "R": 12.00, "H": 5.98}

    def charge(ph: float) -> float:
        pos = 1.0 / (1.0 + 10.0 ** (ph - pka_pos["Nterm"]))
        for a in ("K", "R", "H"):
            pos += counts.get(a, 0) / (1.0 + 10.0 ** (ph - pka_pos[a]))
        neg = 1.0 / (1.0 + 10.0 ** (pka_neg["Cterm"] - ph))
        for a in ("D", "E", "C", "Y"):
            neg += counts.get(a, 0) / (1.0 + 10.0 ** (pka_neg[a] - ph))
        return pos - neg

    lo, hi = 0.0, 14.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if charge(mid) > 0:
            lo = mid
        else:
            hi = mid
    return round(0.5 * (lo + hi), 2)


def compute_physico(seq: str) -> Dict[str, Any]:
    clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", seq.upper())
    n = len(clean)
    if n == 0:
        return {"length_aa": 0, "mw_kda": 0.0, "pi": 7.0, "gravy": 0.0, "aliphatic_index": 0.0}
    mw_da = sum(AA_WEIGHTS[a] for a in clean) + 18.01528
    gravy = sum(KD_HYDROPATHY[a] for a in clean) / n
    c = Counter(clean)
    aliphatic = 100.0 * (c["A"] + 2.9 * c["V"] + 3.9 * (c["I"] + c["L"])) / n
    return {
        "length_aa": n,
        "mw_kda": round(mw_da / 1000.0, 2),
        "pi": compute_pi(clean),
        "gravy": round(gravy, 3),
        "aliphatic_index": round(aliphatic, 2),
    }


def precompute_ng86():
    sense = [c for c, a in CODON_TABLE.items() if a != "*"]
    s_sites = {}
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
    pair_diff = {}
    for c1 in sense:
        for c2 in sense:
            diffs = [i for i in range(3) if c1[i] != c2[i]]
            if not diffs:
                pair_diff[(c1, c2)] = (0.0, 0.0)
            elif len(diffs) == 1:
                sd = 1.0 if CODON_TABLE[c1] == CODON_TABLE[c2] else 0.0
                pair_diff[(c1, c2)] = (sd, 1.0 - sd)
            elif len(diffs) == 2:
                sd_s = nd_s = 0.0
                val = 0
                for f, s in ((diffs[0], diffs[1]), (diffs[1], diffs[0])):
                    mid = c1[:f] + c2[f] + c1[f + 1 :]
                    if CODON_TABLE[mid] == "*":
                        continue
                    val += 1
                    sd_s += (1.0 if CODON_TABLE[c1] == CODON_TABLE[mid] else 0.0) + (1.0 if CODON_TABLE[mid] == CODON_TABLE[c2] else 0.0)
                    nd_s += (0.0 if CODON_TABLE[c1] == CODON_TABLE[mid] else 1.0) + (0.0 if CODON_TABLE[mid] == CODON_TABLE[c2] else 1.0)
                pair_diff[(c1, c2)] = (sd_s / val, nd_s / val) if val else (0.0, 2.0)
            else:
                perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
                sd_s = nd_s = 0.0
                val = 0
                for p1, p2, _ in perms:
                    m1 = c1[:p1] + c2[p1] + c1[p1 + 1 :]
                    m2 = m1[:p2] + c2[p2] + m1[p2 + 1 :]
                    if CODON_TABLE[m1] == "*" or CODON_TABLE[m2] == "*":
                        continue
                    val += 1
                    steps = [(c1, m1), (m1, m2), (m2, c2)]
                    sd_s += sum(1.0 for a, b in steps if CODON_TABLE[a] == CODON_TABLE[b])
                    nd_s += sum(1.0 for a, b in steps if CODON_TABLE[a] != CODON_TABLE[b])
                pair_diff[(c1, c2)] = (sd_s / val, nd_s / val) if val else (0.0, 3.0)
    return s_sites, pair_diff


NG_S, NG_DIFF = precompute_ng86()


def compute_kaks_detailed(
    ap1: str, ap2: str, cds1: str, cds2: str, max_reliable_ks: float = 2.0
) -> Dict[str, Any]:
    i1 = i2 = 0
    S = N = Sd = Nd = 0.0
    valid_codons = 0
    for a1, a2 in zip(ap1, ap2):
        c1 = cds1[i1 * 3 : (i1 + 1) * 3].upper() if a1 != "-" else "---"
        c2 = cds2[i2 * 3 : (i2 + 1) * 3].upper() if a2 != "-" else "---"
        if a1 != "-":
            i1 += 1
        if a2 != "-":
            i2 += 1
        if c1 in NG_S and c2 in NG_S:
            valid_codons += 1
            sa = 0.5 * (NG_S[c1] + NG_S[c2])
            S += sa
            N += 3.0 - sa
            sd, nd = NG_DIFF[(c1, c2)]
            Sd += sd
            Nd += nd
    out: Dict[str, Any] = {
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
        out["status"] = "insufficient_sites"
        return out
    raw_ps = Sd / S
    raw_pn = Nd / N
    raw_ks = (-0.75 * math.log(1.0 - (4.0 / 3.0) * raw_ps)) if raw_ps < 0.74 else None
    raw_ka = (-0.75 * math.log(1.0 - (4.0 / 3.0) * raw_pn)) if raw_pn < 0.74 else None
    out["Ka"] = round(raw_ka, 6) if raw_ka is not None else None
    out["Ks"] = round(raw_ks, 6) if raw_ks is not None else None
    if raw_ks is None:
        out["status"] = "jc_saturated_ks"
        return out
    if raw_ka is None:
        out["status"] = "jc_saturated_ka"
        return out
    if raw_ks <= 1e-4:
        out["status"] = "ks_near_zero"
        return out
    if raw_ks > max_reliable_ks:
        out["status"] = "saturated_ks_gt2"
        return out
    out["Ka_Ks"] = round(raw_ka / raw_ks, 6)
    out["status"] = "ok"
    return out


def compute_kaks(
    ap1: str, ap2: str, cds1: str, cds2: str
) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    d = compute_kaks_detailed(ap1, ap2, cds1, cds2)
    return d["Ka"], d["Ks"], d["Ka_Ks"]


def discover_motifs(proteins: Dict[str, str], n_motifs: int = 8, motif_len: int = 12):
    names = list(proteins.keys())
    k_seed = 6
    seed_docs: Dict[str, set] = defaultdict(set)
    for g, seq in proteins.items():
        for i in range(0, max(0, len(seq) - k_seed + 1)):
            km = seq[i : i + k_seed]
            if "X" not in km:
                seed_docs[km].add(g)
    ranked = sorted(seed_docs.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    masked = {g: [False] * len(seq) for g, seq in proteins.items()}
    meta = []
    hits: Dict[str, List[Dict[str, Any]]] = {g: [] for g in names}

    for mid in range(1, n_motifs + 1):
        best_seed = None
        for seed, dset in ranked:
            if len(dset) < max(2, int(len(names) * 0.15)):
                break
            avail = 0
            for g in dset:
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
        pad = (motif_len - k_seed) // 2
        wins = []
        for g in names:
            seq = proteins[g]
            pos = seq.find(best_seed)
            while pos != -1:
                ws = max(0, pos - pad)
                we = ws + motif_len
                if we <= len(seq) and not any(masked[g][ws:we]):
                    wins.append(seq[ws:we])
                    break
                pos = seq.find(best_seed, pos + 1)
        if not wins:
            break
        alpha = "ACDEFGHIKLMNPQRSTVWY"
        pwm = []
        cons = []
        for col in range(motif_len):
            cc = Counter(w[col] for w in wins)
            tot = len(wins) + 2.0
            pwm.append({a: math.log2(((cc.get(a, 0) + 0.1) / tot) / 0.05) for a in alpha})
            cons.append(cc.most_common(1)[0][0])
        cstr = "".join(cons)
        cut = sum(max(d.values()) for d in pwm) * 0.45
        cnt = 0
        for g in names:
            seq = proteins[g]
            bs, bp = -1e9, -1
            for i in range(0, len(seq) - motif_len + 1):
                if any(masked[g][i : i + motif_len]):
                    continue
                sc = sum(pwm[j].get(seq[i + j], -2.0) for j in range(motif_len))
                if sc > bs:
                    bs, bp = sc, i
            if bp >= 0 and bs >= cut:
                cnt += 1
                hits[g].append({"motif_id": mid, "start": bp + 1, "end": bp + motif_len, "score": round(bs, 2), "consensus": cstr})
                for p in range(bp, bp + motif_len):
                    masked[g][p] = True
        meta.append({"motif_id": mid, "width": motif_len, "consensus": cstr, "sites": cnt})
    return meta, hits


class StateWriter:
    def __init__(self, path: Path) -> None:
        self.path = path
        self.state = {"status": "running", "progress_pct": 0, "updated_at": utc_now(), "steps": {}, "error": ""}
        self._flush()

    def set_step(self, sid: str, status: str, pct: int, msg: str = "") -> None:
        self.state["progress_pct"] = pct
        self.state["updated_at"] = utc_now()
        self.state["steps"][sid] = {"status": status, "message": msg}
        print(f"[{utc_now()}] [{sid}] ({status}, {pct}%) {msg}", flush=True)
        self._flush()

    def finish(self, status: str, error: str = "") -> None:
        self.state["status"] = status
        if status == "completed":
            self.state["progress_pct"] = 92
        self.state["error"] = error
        self.state["updated_at"] = utc_now()
        self._flush()

    def _flush(self) -> None:
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.state, indent=2) + "\n", encoding="utf-8")
        tmp.replace(self.path)


def read_fasta(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur = None
    buf: List[str] = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur is not None:
            seqs[cur] = "".join(buf)
    return seqs


def get_ver(binary: str, flag: str, env: Dict[str, str]) -> str:
    if not shutil.which(binary, path=env.get("PATH")):
        return "not_found"
    try:
        p = subprocess.run([binary, flag], env=env, capture_output=True, text=True, timeout=10)
        lines = [ln.strip() for ln in (p.stdout + "\n" + p.stderr).splitlines() if ln.strip()]
        return lines[0][:100] if lines else "installed"
    except Exception:
        return "installed"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()

    cfg = json.loads(Path(args.config).read_text(encoding="utf-8"))
    work_dir = Path(cfg["work_dir"])
    results_dir = work_dir / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    state = StateWriter(work_dir / "remote_state.json")

    conda_base = os.path.expanduser(cfg["conda_base"])
    gf_bin = os.path.join(conda_base, "envs", cfg.get("gf_env", "phytoflow_gf"), "bin")
    env = os.environ.copy()
    env["PATH"] = f"{gf_bin}:{env.get('PATH', '')}"
    threads = max(1, min(int(cfg.get("threads", 4)), 16))
    commands: List[str] = []

    try:
        # Step 1: Extract longest-isoform proteins, CDS & promoters
        state.set_step("extract", "running", 10, "Extracting longest-isoform CDS, proteins & promoters from plant genome")
        genome_fa = Path(cfg["genome_fasta"])
        gff_path = Path(cfg["annotation_gff"])
        promoter_bp = int(cfg.get("promoter_bp", 2000))

        genome = {k: v.upper() for k, v in read_fasta(genome_fa).items()}
        chrom_lengths = {c: len(s) for c, s in genome.items()}
        chrom_map: Dict[str, str] = {}
        for c in genome:
            chrom_map[c] = c
            chrom_map[c.lower()] = c
            chrom_map.setdefault(re.sub(r"^chr", "", c, flags=re.IGNORECASE).lower(), c)

        def res_chr(raw_c: str) -> Optional[str]:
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

        with open_maybe_gz(gff_path) as fh:
            for raw in fh:
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue
                cols = line.split("\t")
                if len(cols) < 9:
                    continue
                chrom = res_chr(cols[0])
                if not chrom:
                    continue
                ftype = cols[2].lower()
                attrs = parse_gff_attrs(cols[8])
                try:
                    s, e = int(cols[3]), int(cols[4])
                except ValueError:
                    continue
                st = cols[6] if cols[6] in ("+", "-") else "+"
                ph = int(cols[7]) if cols[7] in ("0", "1", "2") else 0
                if ftype == "gene":
                    rg = attrs.get("ID") or attrs.get("gene_id")
                    if rg:
                        gid = normalize_gene_id(rg, attrs)
                        gene_coords[gid] = (chrom, s, e, st)
                        sym = (attrs.get("gene") or attrs.get("Name") or "").strip()
                        if sym and sym != gid and not sym.startswith("gene-") and not sym.startswith("gene:"):
                            gene_symbols[gid] = sym
                elif ftype in ("mrna", "transcript", "lnc_rna", "ncrna", "primary_transcript"):
                    tid = attrs.get("ID") or attrs.get("transcript_id")
                    rg = attrs.get("Parent") or attrs.get("gene_id") or attrs.get("locus_tag") or tid
                    if tid and rg:
                        gid = normalize_gene_id(rg, attrs)
                        tx_to_gene[tid] = gid
                        gene_coords.setdefault(gid, (chrom, s, e, st))
                        sym = (attrs.get("gene") or "").strip()
                        if sym and sym != gid and gid not in gene_symbols:
                            gene_symbols[gid] = sym
                elif ftype == "exon":
                    par = attrs.get("Parent") or attrs.get("transcript_id")
                    if par:
                        for tid in par.split(","):
                            tx_exons[tid].append((s, e))
                elif ftype == "cds":
                    par = attrs.get("Parent") or attrs.get("transcript_id")
                    rg = attrs.get("gene_id") or attrs.get("locus_tag")
                    if par:
                        for tid in par.split(","):
                            if tid not in tx_to_gene and rg:
                                tx_to_gene[tid] = normalize_gene_id(rg, attrs)
                            tx_cds[tid].append((chrom, s, e, st, ph))

        best_gene: Dict[str, Dict[str, Any]] = {}
        for tid, segs in tx_cds.items():
            gid = tx_to_gene.get(tid, tid)
            st = segs[0][3]
            chrom = segs[0][0]
            ordered = sorted(segs, key=lambda x: x[1], reverse=(st == "-"))
            fph = ordered[0][4]
            parts = []
            for c, s, e, strand, _ in ordered:
                piece = genome[c][max(0, s - 1) : e]
                if strand == "-":
                    piece = revcomp(piece)
                parts.append(piece)
            cds_seq = "".join(parts)
            if fph in (1, 2) and len(cds_seq) > fph:
                cds_seq = cds_seq[fph:]
            prot_seq = translate_cds(cds_seq)
            if len(prot_seq) < 20:
                continue
            prev = best_gene.get(gid)
            if prev is None or len(prot_seq) > len(prev["protein"]) or (len(prot_seq) == len(prev["protein"]) and tid < prev["tx_id"]):
                gc, gs, ge, gst = gene_coords.get(gid, (chrom, min(x[1] for x in segs), max(x[2] for x in segs), st))
                cds_iv = sorted([(x[1], x[2]) for x in segs])
                ex_iv = sorted(tx_exons.get(tid, cds_iv))
                best_gene[gid] = {
                    "gene_id": gid, "official_symbol": gene_symbols.get(gid, ""), "tx_id": tid,
                    "chrom": gc, "start": gs, "end": ge, "strand": gst,
                    "cds": cds_seq, "protein": prot_seq, "cds_intervals": cds_iv, "exon_intervals": ex_iv,
                }

        prot_fa = work_dir / "longest_proteins.fa"
        with prot_fa.open("w", encoding="utf-8", newline="\n") as fh:
            for gid in sorted(best_gene):
                fh.write(f">{gid}\n")
                ps = best_gene[gid]["protein"]
                for i in range(0, len(ps), 80):
                    fh.write(ps[i : i + 80] + "\n")
        state.set_step("extract", "completed", 22, f"Extracted {len(best_gene)} longest-isoform plant proteins")

        # Step 2: HMMER3 + optional BLASTP identification (strict validation, honest empty intersection)
        state.set_step("identify", "running", 30, "Running HMMER3 (hmmsearch) family identification")
        evalue = float(cfg.get("evalue", 1e-5))
        hmm_path = (cfg.get("hmm_profile") or "").strip()
        seed_fa = (cfg.get("seed_protein_fasta") or "").strip()
        if not hmm_path and not seed_fa:
            raise RuntimeError("At least one of hmm_profile (.hmm) or seed_protein_fasta (.fa) must be specified.")
        if hmm_path and not Path(hmm_path).exists():
            raise RuntimeError(f"Specified HMM profile does not exist on remote host: {hmm_path}")
        if seed_fa and not Path(seed_fa).exists():
            raise RuntimeError(f"Specified seed protein FASTA does not exist on remote host: {seed_fa}")

        domains_by_gene: Dict[str, List[Dict[str, Any]]] = defaultdict(list)

        if hmm_path:
            if not shutil.which("hmmsearch", path=env["PATH"]):
                raise RuntimeError("hmmsearch binary not found in remote gf_env PATH.")
            domtbl = work_dir / "hmm_domtbl.txt"
            cmd = ["hmmsearch", "--cpu", str(threads), "-E", str(evalue), "--domtblout", str(domtbl), hmm_path, str(prot_fa)]
            commands.append(" ".join(cmd))
            proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
            if proc.returncode != 0:
                raise RuntimeError(f"hmmsearch failed: {proc.stderr[-500:]}")
            for line in domtbl.read_text(encoding="utf-8", errors="replace").splitlines():
                if not line or line.startswith("#"):
                    continue
                cols = line.split()
                if len(cols) < 22:
                    continue
                gid = cols[0]
                ie = float(cols[12])
                if ie <= evalue and gid in best_gene:
                    domains_by_gene[gid].append({"domain": cols[3], "start": int(cols[19]), "end": int(cols[20]), "evalue": ie})

        if seed_fa:
            if not shutil.which("makeblastdb", path=env["PATH"]) or not shutil.which("blastp", path=env["PATH"]):
                raise RuntimeError("makeblastdb/blastp not found in remote gf_env PATH.")
            db_pref = work_dir / "proteome_db"
            c_db = ["makeblastdb", "-in", str(prot_fa), "-dbtype", "prot", "-out", str(db_pref)]
            c_bl = ["blastp", "-query", seed_fa, "-db", str(db_pref), "-evalue", str(evalue), "-num_threads", str(threads), "-outfmt", "6 qseqid sseqid pident length evalue bitscore sstart send"]
            commands.append(" ".join(c_db))
            commands.append(" ".join(c_bl))
            subprocess.run(c_db, env=env, check=True, capture_output=True)
            bp = subprocess.run(c_bl, env=env, check=True, capture_output=True, text=True)
            blast_hits = set()
            for ln in bp.stdout.splitlines():
                parts = ln.split("\t")
                if len(parts) >= 8 and parts[1] in best_gene:
                    blast_hits.add(parts[1])
                    if not hmm_path:
                        domains_by_gene[parts[1]].append({"domain": "BLAST_hit", "start": int(parts[6]), "end": int(parts[7]), "evalue": float(parts[4])})
            if hmm_path:
                # Strict intersection when both HMM and BLAST seed are supplied — even when blast_hits is empty!
                domains_by_gene = defaultdict(list, {g: d for g, d in domains_by_gene.items() if g in blast_hits})

        matched_ids = sorted(domains_by_gene.keys(), key=lambda g: (best_gene[g]["chrom"], int(best_gene[g]["start"]), g))
        prefix = cfg.get("family_prefix", "Family")
        clean_prefix = re.sub(r"^PF_", "", str(prefix).strip() or "Family")
        tree_method = str(cfg.get("tree_method", "fasttree"))
        offline_cis_scan = bool(cfg.get("offline_cis_scan", True))
        app_version = str(cfg.get("app_version", "0.5.0"))

        members_tsv = results_dir / "family_members.tsv"
        phys_tsv = results_dir / "physicochemical_table.tsv"
        nwk_path = results_dir / "phylogeny.nwk"
        kaks_tsv = results_dir / "kaks_pairs.tsv"
        cis_sum_tsv = results_dir / "cis_elements_summary.tsv"
        cis_hits_tsv = results_dir / "cis_elements_hits.tsv"
        cis_canon_tsv = results_dir / "cis_elements_canonical_sites.tsv"

        if not matched_ids:
            reason = f"Zero gene family members matched supplied HMM/seed inputs at E <= {evalue}."
            members_tsv.write_text("project_id\tfamily_name\tgene_id\tofficial_symbol\ttx_id\tchrom\tstart\tend\tstrand\tdomain_count\tlength_aa\n", encoding="utf-8")
            phys_tsv.write_text("project_id\tfamily_name\tgene_id\tofficial_symbol\ttx_id\tchrom\tstart\tend\tstrand\tdomain_count\tlength_aa\tmw_kda\tpi\tgravy\taliphatic_index\n", encoding="utf-8")
            nwk_path.write_text("();\n", encoding="utf-8")
            kaks_tsv.write_text("gene_1\tname_1\tgene_2\tname_2\tidentity_pct\tduplication_type\tvalid_codons\tS\tN\tSd\tNd\tKa\tKs\tKa_Ks\tstatus\tratio_note\n", encoding="utf-8")
            cis_sum_tsv.write_text("gene_id\tscanned_bp\t" + "\t".join(nm for nm, _, _, _ in PLANT_CIS_LIBRARY) + "\n", encoding="utf-8")
            cis_hits_tsv.write_text("gene_id\telement\tcanonical_motif\tcategory\trole\tposition_bp\tstrand\tmatched_seq\tscanned_bp\tevidence_type\n", encoding="utf-8")
            cis_canon_tsv.write_text("gene_id\tcanonical_motif\tcategory\trole\tposition_bp\tmatched_elements\tstrands\tmatched_seqs\tscanned_bp\tevidence_type\n", encoding="utf-8")
            (results_dir / "structure_metadata.json").write_text(
                json.dumps({"chrom_lengths": chrom_lengths, "structures": {}, "domains": {}, "motifs": {}, "motifs_meta": [], "zero_hit_reason": reason}, indent=2),
                encoding="utf-8",
            )
            state.set_step("identify", "completed", 40, "Identified 0 members (honest zero-hit result)")
            state.set_step("physico", "skipped", 48, "Skipped physicochemical table (0 members)")
            state.set_step("phylo", "skipped", 70, "Skipped phylogeny & motifs (0 members)")
            state.set_step("synteny", "skipped", 83, "Skipped Ka/Ks (0 members)")
            state.set_step("cis", "skipped", 91, "Skipped cis scan (0 members)")
            repro = {
                "schema_version": "1.0",
                "app_name": "PhytoFlow",
                "app_version": app_version,
                "job_id": cfg["job_id"],
                "generated_at": utc_now(),
                "execution_mode": "remote_ssh",
                "platform_info": {"os": platform.platform(), "hostname": platform.node(), "python": platform.python_version()},
                "tool_versions": {"hmmsearch": get_ver("hmmsearch", "-h", env), "blastp": get_ver("blastp", "-version", env)},
                "parameters": {"family_prefix": prefix, "evalue": evalue, "promoter_bp": promoter_bp, "tree_method": tree_method, "offline_cis_scan": offline_cis_scan, "threads": threads, "zero_hit_reason": reason},
                "commands": commands,
                "citations": [f"PhytoFlow v{app_version} (MIT License)", "Eddy SR (2011) Accelerated Profile HMM Searches (HMMER3). PLoS Comput Biol."],
            }
            (results_dir / "reproducibility_bundle.json").write_text(json.dumps(repro, indent=2), encoding="utf-8")
            state.finish("completed")
            return

        fam_members = []
        fam_prots: Dict[str, str] = {}
        fam_cds: Dict[str, str] = {}
        fam_structs: Dict[str, Any] = {}
        fam_promoters: Dict[str, str] = {}
        fam_prot_fa = work_dir / "family_proteins.fa"
        pad_w = max(3, len(str(len(matched_ids))))

        with members_tsv.open("w", encoding="utf-8", newline="\n") as mfh, phys_tsv.open(
            "w", encoding="utf-8", newline="\n"
        ) as pfh, fam_prot_fa.open("w", encoding="utf-8", newline="\n") as fafh:
            mfh.write("project_id\tfamily_name\tgene_id\tofficial_symbol\ttx_id\tchrom\tstart\tend\tstrand\tdomain_count\tlength_aa\n")
            pfh.write("project_id\tfamily_name\tgene_id\tofficial_symbol\ttx_id\tchrom\tstart\tend\tstrand\tdomain_count\tlength_aa\tmw_kda\tpi\tgravy\taliphatic_index\n")
            for idx, gid in enumerate(matched_ids, start=1):
                info = best_gene[gid]
                project_id = f"PF_{clean_prefix}_{idx:0{pad_w}d}"
                official_symbol = str(info.get("official_symbol") or "")
                pr = compute_physico(info["protein"])
                fam_members.append({"project_id": project_id, "family_name": project_id, **info})
                fam_prots[gid] = info["protein"]
                fam_cds[gid] = info["cds"]
                fam_structs[gid] = {
                    "chrom": info["chrom"], "start": info["start"], "end": info["end"], "strand": info["strand"],
                    "exon_intervals": info["exon_intervals"], "cds_intervals": info["cds_intervals"],
                }
                cseq = genome[info["chrom"]]
                if info["strand"] == "+":
                    pe = max(0, info["start"] - 1)
                    ps = max(0, pe - promoter_bp)
                    fam_promoters[gid] = cseq[ps:pe]
                else:
                    ps = min(len(cseq), info["end"])
                    pe = min(len(cseq), ps + promoter_bp)
                    fam_promoters[gid] = revcomp(cseq[ps:pe])

                mfh.write(f"{project_id}\t{project_id}\t{gid}\t{official_symbol}\t{info['tx_id']}\t{info['chrom']}\t{info['start']}\t{info['end']}\t{info['strand']}\t{len(domains_by_gene[gid])}\t{pr['length_aa']}\n")
                pfh.write(f"{project_id}\t{project_id}\t{gid}\t{official_symbol}\t{info['tx_id']}\t{info['chrom']}\t{info['start']}\t{info['end']}\t{info['strand']}\t{len(domains_by_gene[gid])}\t{pr['length_aa']}\t{pr['mw_kda']}\t{pr['pi']}\t{pr['gravy']}\t{pr['aliphatic_index']}\n")
                fafh.write(f">{gid}\n{info['protein']}\n")

        state.set_step("identify", "completed", 40, f"Identified {len(matched_ids)} members ({fam_members[0]['project_id']}..{fam_members[-1]['project_id']})")
        state.set_step("physico", "completed", 48, "Computed ExPASy ProtParam physicochemical Table 1")

        # Step 4: MAFFT MSA + FastTree/IQ-TREE phylogeny (strictly no silent iqtree->FastTree switch!)
        state.set_step("phylo", "running", 54, f"Running MAFFT MSA + {tree_method} phylogeny ({threads} threads)")
        msa_fa = work_dir / "family_mafft.fa"
        mafft_cmd = ["mafft", "--auto", "--thread", str(threads), str(fam_prot_fa)]
        commands.append(" ".join(mafft_cmd) + f" > {msa_fa}")
        mp = subprocess.run(mafft_cmd, env=env, capture_output=True, text=True)
        if mp.returncode != 0:
            raise RuntimeError(f"MAFFT failed: {mp.stderr[-400:]}")
        msa_fa.write_text(mp.stdout, encoding="utf-8")
        aligned_prots = read_fasta(msa_fa)

        if tree_method == "iqtree":
            iq = shutil.which("iqtree3", path=env["PATH"]) or shutil.which("iqtree2", path=env["PATH"]) or shutil.which("iqtree", path=env["PATH"])
            if not iq:
                raise RuntimeError("Requested tree_method='iqtree', but iqtree/iqtree2/iqtree3 is not installed in remote gf_env. Refusing to silently fall back to FastTree.")
            iq_pref = work_dir / "iqtree_run"
            iq_cmd = [str(iq), "-s", str(msa_fa), "-m", "MFP", "-B", "1000", "-T", str(threads), "--prefix", str(iq_pref), "-redo"]
            commands.append(" ".join(iq_cmd))
            subprocess.run(iq_cmd, env=env, check=True, capture_output=True)
            nwk_path.write_text(Path(f"{iq_pref}.treefile").read_text(encoding="utf-8"), encoding="utf-8")
        elif tree_method == "fasttree":
            ft_bin = shutil.which("FastTree", path=env["PATH"]) or shutil.which("fasttree", path=env["PATH"])
            if not ft_bin:
                raise RuntimeError("Requested tree_method='fasttree', but FastTree binary was not found in remote gf_env.")
            ft_cmd = [ft_bin, "-lg", "-gamma", str(msa_fa)]
            commands.append(" ".join(ft_cmd) + f" > {nwk_path}")
            fp = subprocess.run(ft_cmd, env=env, capture_output=True, text=True)
            if fp.returncode != 0:
                raise RuntimeError(f"FastTree failed: {fp.stderr[-400:]}")
            nwk_path.write_text(fp.stdout, encoding="utf-8")
        else:
            raise RuntimeError(f"Unsupported remote tree_method '{tree_method}'. Supported remote methods: 'fasttree', 'iqtree'.")

        motifs_meta, motifs_hits = discover_motifs(fam_prots, n_motifs=8, motif_len=12)
        state.set_step("phylo", "completed", 70, f"MAFFT + {tree_method} phylogeny + {len(motifs_meta)} conserved motifs done")

        # Step 5: Distance-based duplication & exact Nei-Gojobori Ka/Ks (descriptive ratio only)
        state.set_step("synteny", "running", 76, "Classifying distance-based duplicates and computing Nei-Gojobori Ka/Ks")
        n_m = len(matched_ids)
        seen_pairs = set()
        kaks_rows = []
        id_to_meta = {m["gene_id"]: m for m in fam_members}
        for i in range(n_m):
            g1 = matched_ids[i]
            s1 = aligned_prots.get(g1, "")
            best_j, best_id = -1, 0.0
            for j in range(n_m):
                if i == j:
                    continue
                s2 = aligned_prots.get(matched_ids[j], "")
                mat = aln = 0
                for a, b in zip(s1, s2):
                    if a != "-" and b != "-":
                        aln += 1
                        if a == b:
                            mat += 1
                pct = (mat / aln * 100.0) if aln >= 30 else 0.0
                if pct > best_id:
                    best_id, best_j = pct, j
            if best_j >= 0 and best_id >= 35.0:
                a_id, b_id = sorted([g1, matched_ids[best_j]])
                if (a_id, b_id) in seen_pairs:
                    continue
                seen_pairs.add((a_id, b_id))
                m1, m2 = id_to_meta[a_id], id_to_meta[b_id]
                same_c = m1["chrom"] == m2["chrom"]
                dist = abs(int(m1["start"]) - int(m2["start"])) if same_c else 10**9
                if same_c and dist <= 200_000:
                    dtype = "Tandem"
                elif same_c and dist <= 1_000_000:
                    dtype = "Proximal"
                else:
                    dtype = "Dispersed / WGD-candidate"
                det = compute_kaks_detailed(aligned_prots[a_id], aligned_prots[b_id], fam_cds[a_id], fam_cds[b_id])
                ratio = det["Ka_Ks"]
                st_code = det["status"]
                if ratio is None:
                    note = f"Undetermined ({st_code})"
                elif ratio < 1.0:
                    note = "Ka/Ks < 1 (descriptive point estimate; no statistical selection test)"
                elif ratio > 1.0:
                    note = "Ka/Ks > 1 (descriptive point estimate; no statistical selection test)"
                else:
                    note = "Ka/Ks = 1 (descriptive point estimate)"
                kaks_rows.append(
                    (
                        a_id,
                        m1["project_id"],
                        b_id,
                        m2["project_id"],
                        round(best_id, 2),
                        dtype,
                        det["valid_codons"],
                        det["S"],
                        det["N"],
                        det["Sd"],
                        det["Nd"],
                        "" if det["Ka"] is None else det["Ka"],
                        "" if det["Ks"] is None else det["Ks"],
                        "" if ratio is None else ratio,
                        st_code,
                        note,
                    )
                )

        with kaks_tsv.open("w", encoding="utf-8", newline="\n") as kfh:
            kfh.write("gene_1\tname_1\tgene_2\tname_2\tidentity_pct\tduplication_type\tvalid_codons\tS\tN\tSd\tNd\tKa\tKs\tKa_Ks\tstatus\tratio_note\n")
            for r in sorted(kaks_rows, key=lambda x: (x[5], -x[4])):
                kfh.write("\t".join(str(v) for v in r) + "\n")
        state.set_step("synteny", "completed", 83, f"Classified {len(kaks_rows)} paralogous pairs (Ka/Ks computed)")

        # Step 6: Offline promoter cis-element scanner (honors offline_cis_scan flag + canonical deduplication)
        if offline_cis_scan:
            state.set_step("cis", "running", 87, f"Scanning {promoter_bp} bp promoters offline (20 plant cis-elements, in silico)")
            compiled = [(nm, cat, role, re.compile(pat, re.IGNORECASE)) for nm, cat, role, pat in PLANT_CIS_LIBRARY]
            total_hits = 0
            canon_map: Dict[Tuple[str, str, int], Dict[str, Any]] = {}
            with cis_sum_tsv.open("w", encoding="utf-8", newline="\n") as sfh, cis_hits_tsv.open(
                "w", encoding="utf-8", newline="\n"
            ) as hfh:
                sfh.write("gene_id\tscanned_bp\t" + "\t".join(nm for nm, _, _, _ in compiled) + "\n")
                hfh.write("gene_id\telement\tcanonical_motif\tcategory\trole\tposition_bp\tstrand\tmatched_seq\tscanned_bp\tevidence_type\n")
                for gid in matched_ids:
                    pseq = fam_promoters[gid].upper()
                    rc_p = revcomp(pseq)
                    L = len(pseq)
                    row_counts = []
                    for nm, cat, role, rx in compiled:
                        cm = CIS_CANONICAL_MAP.get(nm, nm)
                        seen = set()
                        for st_ch, txt in (("+", pseq), ("-", rc_p)):
                            for m in rx.finditer(txt):
                                pos = m.start() if st_ch == "+" else (L - m.end())
                                if (pos, nm) not in seen:
                                    seen.add((pos, nm))
                                    total_hits += 1
                                    rel_pos = pos - L
                                    hfh.write(f"{gid}\t{nm}\t{cm}\t{cat}\t{role}\t{rel_pos}\t{st_ch}\t{m.group(0)}\t{L}\tin_silico_predicted_motif\n")
                                    ck = (gid, cm, rel_pos)
                                    if ck not in canon_map:
                                        canon_map[ck] = {
                                            "category": cat, "role": role, "scanned_bp": L,
                                            "elements": {nm}, "strands": {st_ch}, "seqs": {m.group(0)},
                                        }
                                    else:
                                        canon_map[ck]["elements"].add(nm)
                                        canon_map[ck]["strands"].add(st_ch)
                                        canon_map[ck]["seqs"].add(m.group(0))
                        row_counts.append(str(len(seen)))
                    sfh.write(f"{gid}\t{L}\t" + "\t".join(row_counts) + "\n")
            with cis_canon_tsv.open("w", encoding="utf-8", newline="\n") as cfh:
                cfh.write("gene_id\tcanonical_motif\tcategory\trole\tposition_bp\tmatched_elements\tstrands\tmatched_seqs\tscanned_bp\tevidence_type\n")
                for (gid, cm, rel_pos), entry in sorted(canon_map.items()):
                    cfh.write(
                        f"{gid}\t{cm}\t{entry['category']}\t{entry['role']}\t{rel_pos}\t"
                        f"{';'.join(sorted(entry['elements']))}\t{';'.join(sorted(entry['strands']))}\t"
                        f"{';'.join(sorted(entry['seqs']))}\t{entry['scanned_bp']}\tin_silico_predicted_motif\n"
                    )
            state.set_step("cis", "completed", 91, f"Detected {total_hits} raw / {len(canon_map)} canonical in silico cis-element sites")
        else:
            cis_sum_tsv.write_text("gene_id\tscanned_bp\t" + "\t".join(nm for nm, _, _, _ in PLANT_CIS_LIBRARY) + "\n", encoding="utf-8")
            cis_hits_tsv.write_text("gene_id\telement\tcanonical_motif\tcategory\trole\tposition_bp\tstrand\tmatched_seq\tscanned_bp\tevidence_type\n", encoding="utf-8")
            cis_canon_tsv.write_text("gene_id\tcanonical_motif\tcategory\trole\tposition_bp\tmatched_elements\tstrands\tmatched_seqs\tscanned_bp\tevidence_type\n", encoding="utf-8")
            state.set_step("cis", "skipped", 91, "Skipped offline promoter cis-element scan (disabled by user)")

        # Save metadata & reproducibility bundle
        (results_dir / "structure_metadata.json").write_text(
            json.dumps(
                {
                    "chrom_lengths": chrom_lengths,
                    "structures": fam_structs,
                    "domains": dict(domains_by_gene),
                    "motifs": motifs_hits,
                    "motifs_meta": motifs_meta,
                },
                indent=2,
            ),
            encoding="utf-8",
        )
        repro = {
            "schema_version": "1.0",
            "app_name": "PhytoFlow",
            "app_version": app_version,
            "job_id": cfg["job_id"],
            "generated_at": utc_now(),
            "execution_mode": "remote_ssh",
            "platform_info": {"os": platform.platform(), "hostname": platform.node(), "python": platform.python_version()},
            "tool_versions": {
                "hmmsearch": get_ver("hmmsearch", "-h", env),
                "blastp": get_ver("blastp", "-version", env),
                "mafft": get_ver("mafft", "--version", env),
                "FastTree": get_ver("FastTree", "-expert", env),
                "iqtree3": get_ver("iqtree3", "--version", env),
            },
            "parameters": {
                "family_prefix": prefix,
                "evalue": evalue,
                "promoter_bp": promoter_bp,
                "tree_method": tree_method,
                "offline_cis_scan": offline_cis_scan,
                "threads": threads,
            },
            "commands": commands,
            "citations": [
                f"PhytoFlow v{app_version} (MIT License)",
                "Eddy SR (2011) Accelerated Profile HMM Searches (HMMER3). PLoS Comput Biol.",
                "Katoh & Standley (2013) MAFFT v7. Mol Biol Evol.",
                "Price MN et al. (2010) FastTree 2. PLoS ONE.",
                "Nei & Gojobori (1986) Simple methods for estimating Ka and Ks. Mol Biol Evol.",
            ],
        }
        (results_dir / "reproducibility_bundle.json").write_text(json.dumps(repro, indent=2), encoding="utf-8")
        state.finish("completed")
    except Exception as exc:
        traceback.print_exc()
        state.finish("failed", error=str(exc))
        sys.exit(1)


if __name__ == "__main__":
    main()
