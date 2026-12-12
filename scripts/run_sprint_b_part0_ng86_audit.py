#!/usr/bin/env python3
"""Sprint B Part 0 — Reproducible 127-Pair Nei-Gojobori (1986) Ka/Ks Audit vs KaKs_Calculator 2.0 (-m NG).

Pulls the real Arabidopsis WRKY+NAC benchmark alignment (`all_pairs.axt`) and KaKs_Calculator 2.0
`-m NG` output (`kaks_ng.txt`) from `gls` and audits PhytoFlow's Sprint A hardened
`compute_nei_gojobori_kaks_detailed()` implementation across all 127 paralog pairs.
"""

from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from phytoflow.core.gene_family import CODON_TABLE, compute_nei_gojobori_kaks_detailed

OUT_ROOT = ROOT / "case_studies" / "sprint_b_revalidation"
CACHE_DIR = OUT_ROOT / "ng86_bench_cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
REMOTE_DIR = "/dm1/test/test_user/phytoflow_dev/external_accuracy_bench"


def _to_float(val: str) -> Optional[float]:
    v = (val or "").strip()
    if not v or v.upper() in ("NA", "NAN", "INF", "-INF"):
        return None
    try:
        f = float(v)
        return None if (math.isnan(f) or math.isinf(f)) else f
    except ValueError:
        return None


def _ensure_inputs() -> tuple[Path, Path]:
    axt = CACHE_DIR / "all_pairs.axt"
    kc = CACHE_DIR / "kaks_ng.txt"
    for local_p, name in ((axt, "all_pairs.axt"), (kc, "kaks_ng.txt")):
        if not local_p.exists() or local_p.stat().st_size == 0:
            subprocess.check_call(["scp", f"gls:{REMOTE_DIR}/{name}", str(local_p)])
    return axt, kc


def _parse_axt(path: Path) -> Dict[str, tuple[str, str]]:
    pairs: Dict[str, tuple[str, str]] = {}
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    i = 0
    while i + 2 < len(lines):
        name, s1, s2 = lines[i], lines[i + 1].upper(), lines[i + 2].upper()
        pairs[name] = (s1, s2)
        i += 3
    return pairs


def _cds_pair_to_prot_and_cds(s1: str, s2: str) -> tuple[str, str, str, str]:
    p1: List[str] = []
    p2: List[str] = []
    c1_out: List[str] = []
    c2_out: List[str] = []
    n_codons = min(len(s1), len(s2)) // 3
    for k in range(n_codons):
        cod1 = s1[k * 3 : (k + 1) * 3]
        cod2 = s2[k * 3 : (k + 1) * 3]
        g1 = "-" in cod1
        g2 = "-" in cod2
        if g1 and g2:
            continue
        if g1:
            p1.append("-")
            p2.append(CODON_TABLE.get(cod2, "X"))
            c2_out.append(cod2)
        elif g2:
            p1.append(CODON_TABLE.get(cod1, "X"))
            p2.append("-")
            c1_out.append(cod1)
        else:
            p1.append(CODON_TABLE.get(cod1, "X"))
            p2.append(CODON_TABLE.get(cod2, "X"))
            c1_out.append(cod1)
            c2_out.append(cod2)
    return "".join(p1), "".join(p2), "".join(c1_out), "".join(c2_out)


def main() -> None:
    axt_path, kc_path = _ensure_inputs()
    axt_pairs = _parse_axt(axt_path)

    rows_audit: List[Dict[str, Any]] = []
    with kc_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            name = r["Sequence"].strip()
            if name not in axt_pairs:
                continue
            s1, s2 = axt_pairs[name]
            p1, p2, c1, c2 = _cds_pair_to_prot_and_cds(s1, s2)
            pf = compute_nei_gojobori_kaks_detailed(p1, p2, c1, c2, max_reliable_ks=2.0)

            kc_s = _to_float(r.get("S-Sites", ""))
            kc_n = _to_float(r.get("N-Sites", ""))
            kc_sd = _to_float(r.get("S-Substitutions", ""))
            kc_nd = _to_float(r.get("N-Substitutions", ""))
            kc_ka = _to_float(r.get("Ka", ""))
            kc_ks = _to_float(r.get("Ks", ""))
            kc_kaks = _to_float(r.get("Ka/Ks", ""))

            rows_audit.append(
                {
                    "pair": name,
                    "pf_status": pf["status"],
                    "pf_S": pf["S"],
                    "kc_S": kc_s,
                    "pf_N": pf["N"],
                    "kc_N": kc_n,
                    "pf_Sd": pf["Sd"],
                    "kc_Sd": kc_sd,
                    "pf_Nd": pf["Nd"],
                    "kc_Nd": kc_nd,
                    "pf_Ka": pf["Ka"],
                    "kc_Ka": kc_ka,
                    "pf_Ks": pf["Ks"],
                    "kc_Ks": kc_ks,
                    "pf_KaKs": pf["Ka_Ks"],
                    "kc_KaKs": kc_kaks,
                }
            )

    sd_exact = sum(
        1 for x in rows_audit if x["kc_Sd"] is not None and abs(x["pf_Sd"] - x["kc_Sd"]) < 1e-3
    )
    nd_exact = sum(
        1 for x in rows_audit if x["kc_Nd"] is not None and abs(x["pf_Nd"] - x["kc_Nd"]) < 1e-3
    )

    reliable = [
        x
        for x in rows_audit
        if x["pf_status"] == "ok" and x["kc_KaKs"] is not None and x["kc_Ks"] is not None and x["kc_Ks"] <= 2.0
    ]
    pf_ka = np.array([x["pf_Ka"] for x in reliable], dtype=float)
    kc_ka = np.array([x["kc_Ka"] for x in reliable], dtype=float)
    pf_ks = np.array([x["pf_Ks"] for x in reliable], dtype=float)
    kc_ks = np.array([x["kc_Ks"] for x in reliable], dtype=float)
    pf_ratio = np.array([x["pf_KaKs"] for x in reliable], dtype=float)
    kc_ratio = np.array([x["kc_KaKs"] for x in reliable], dtype=float)

    jc_sat_both = sum(
        1 for x in rows_audit if x["pf_status"] == "jc_saturated_ks" and x["kc_Ks"] is None
    )
    jc_sat_kc = sum(1 for x in rows_audit if x["kc_Ks"] is None)
    spot = next(
        (x for x in rows_audit if "AT1G69810" in x["pair"] and "AT5G15130" in x["pair"]),
        None,
    )

    summary: Dict[str, Any] = {
        "n_total_pairs": len(rows_audit),
        "sd_within_0.001": sd_exact,
        "joint_within_0.001": sum(
            max(abs(x["pf_Sd"]-x["kc_Sd"]), abs(x["pf_Nd"]-x["kc_Nd"])) < 1e-3
            for x in rows_audit if x["kc_Sd"] is not None and x["kc_Nd"] is not None
        ),
        "nd_within_0.001": nd_exact,
        "jc_saturated_kc_count": jc_sat_kc,
        "jc_saturated_exact_overlap": jc_sat_both,
        "n_reliable_ks_le_2_both": len(reliable),
        "ka_pearson_r": round(float(stats.pearsonr(pf_ka, kc_ka).statistic), 6),
        "ka_max_abs_diff": round(float(np.max(np.abs(pf_ka - kc_ka))), 6),
        "ks_pearson_r": round(float(stats.pearsonr(pf_ks, kc_ks).statistic), 6),
        "ks_max_abs_diff": round(float(np.max(np.abs(pf_ks - kc_ks))), 6),
        "kaks_pearson_r": round(float(stats.pearsonr(pf_ratio, kc_ratio).statistic), 6),
        "kaks_spearman_rho": round(float(stats.spearmanr(pf_ratio, kc_ratio).statistic), 6),
        "kaks_mean_pf_minus_kc": round(float(np.mean(pf_ratio - kc_ratio)), 6),
        "kaks_max_abs_diff": round(float(np.max(np.abs(pf_ratio - kc_ratio))), 6),
        "spotlight_AT1G69810__AT5G15130": spot,
        "joint_within_0.0001": sum(
            max(abs(x["pf_Sd"]-x["kc_Sd"]), abs(x["pf_Nd"]-x["kc_Nd"])) < 1e-4
            for x in rows_audit if x["kc_Sd"] is not None and x["kc_Nd"] is not None
        ),
        "algorithmic_note": (
            "Use the printed Sd and Nd values for both absolute tolerances. "
            "Reported precision limits interpretation of the smaller differences."
        ),
    }

    out_path = OUT_ROOT / "part0_ng86_kaks_audit.json"
    out_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"\nSaved to {out_path}")


if __name__ == "__main__":
    main()
