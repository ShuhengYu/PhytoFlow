# Stage M4 — PIPELINE Specification (Reproducible Benchmark Compilation & Manuscript QA)

## 1. Benchmark & Manuscript Asset Generation Pipeline

```text
Verified Real Run Outputs (M1 + M2 + M3)
  ├─ M1 RNA-seq Salmon (`pf_20261211_101224_f81f9a`) & HISAT2+fC (`pf_20261211_103314_201a91`)
  ├─ M2 Linked AtWRKY (`pf_20261211_113550_ac675c`)
  ├─ M3 Linked AtNAC (`pf_20261211_113111_91806b`) & 5-DB Stress JSON (`m3_stress_and_nac_summary.json`)
  └─ M3 Standalone EXE Verification (`scripts/verify_exe_bundle.py`, 20/20 pytest)
        │
        ▼
[`scripts/build_m4_benchmark_figure.py`]
  ├─ Recomputes cross-engine log2FC & DEG class scatter directly from raw `deg_results.tsv` tables
  ├─ Plots 5-database genome size / WRKY count / runtime scaling (2n -> 4n polyploid Brassica)
  ├─ Plots linked WRKY & NAC senescence DEG breakdown & manual-step reduction comparison
  ├─ Exports vector `Fig_Benchmark_Summary.svg` + 260-DPI `Fig_Benchmark_Summary.png`
  └─ Packages all 20 case-study SVG/PNG panels + `benchmark_metrics_all.json` in `manuscript/figures/`
        │
        ▼
[Manuscript Authoring + Codex Independent Peer Review]
  ├─ `manuscript/PhytoFlow_Manuscript_Draft.md` (Bioinformatics / Plant Methods / Plant Communications format)
  ├─ `manuscript/Supplementary_Information.md` (Tables S1–S5, reproducibility protocol, OS install notes)
  └─ Codex (`gpt-6.2-sol`) strict reviewer audit -> claim precision, statistical honesty, & revision pass
```

---

## 2. One-Command Reproducibility Verification

```bash
# Re-generate M4 benchmark figures and consolidated JSON from verified M1–M3 outputs
F:\PhytoFlow\.venv\Scripts\python.exe F:\PhytoFlow\scripts\build_m4_benchmark_figure.py

# Re-run full automated software QA & security test suite
F:\PhytoFlow\.venv\Scripts\pytest.exe -v
```
