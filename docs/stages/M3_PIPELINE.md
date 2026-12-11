# Stage M3 — PIPELINE Specification (Hardening, Multi-Database Validation & Packaging)

## 1. Multi-Database Plant Genome Stress-Test Pipeline

```text
5 Heterogeneous Public Plant Genomes (NCBI RefSeq / Ensembl Plants / NGDC GWH / BRAD / BnaOmics)
        │
        ▼
[1. Forgiving Chromosome & Gene-ID Harmonization]
  ├─ Resolves exact, case-insensitive, and Chr-prefix variants against genome FASTA
  ├─ Normalizes NCBI RefSeq `gene-`, Ensembl `gene:`, and `locus_tag` placeholders
  └─ Pre-flight audits EVERY annotated contig -> emits `CHROM_PARTIAL_MISMATCH` warning/error if missing
        │
        ▼
[2. Strand- & Phase-Aware Longest-Isoform Proteome Extraction]
  ├─ Parses multi-isoform GFF3/GTF (`mRNA`, `transcript`, `lnc_RNA`, `CDS`)
  ├─ Applies 5'-most CDS phase (0/1/2) & reverse-complement on `-` strand
  └─ Retains single longest valid protein (>= 20 aa) per gene locus (27k – 108k proteins)
        │
        ▼
[3. Profile HMM Family Scanning (`hmmsearch --cpu 4 -E 1e-5 --domtblout`)]
  ├─ Runs inside isolated user-space Conda (`glsbase` read-only) with strict 4-thread cap
  └─ Outputs validated family counts (72 WRKY in 2n A. thaliana; 175–297 WRKY in 4n Brassica)
```

---

## 2. Hardened Nei-Gojobori $K_a/K_s$ & Distance-Based Duplication Pipeline

```text
MAFFT Protein MSA + Longest CDS Sequences
        │
        ▼
[Nearest-Neighbor Paralog Discovery (>= 35% aligned identity, >= 30 aligned aa)]
        │
        ├──► Distance-Based Mode Classification (Zero unverified synteny overclaiming)
        │      • Same chrom, <= 200 kb       -> "Tandem"
        │      • Same chrom, 200 kb – 1 Mb   -> "Proximal"
        │      • Interchromosomal or > 1 Mb  -> "Dispersed / WGD-candidate"
        │
        └──► Codon Back-Translation -> Nei-Gojobori (1986) + Jukes-Cantor Correction
               • Guardrails: S < 5 or N < 10 -> (None, None, None)
               • Saturation: p_S >= 0.74 or p_N >= 0.74 -> saturated component = None, Ka/Ks = None
               • Zero Ks:    Ks <= 1e-4 -> Ka/Ks = None (NEVER outputs fake Ka/Ks = 0.0)
               • Plotter drops NaN rows transparently and annotates excluded pair count
```

---

## 3. Desktop Security & Cross-Platform Packaging Pipeline

```text
PhytoFlow Launcher (`phytoflow/main.py`)
  ├─ 1. `_bind_loopback_socket()` binds 127.0.0.1 and keeps FD open (no port TOCTOU race)
  ├─ 2. Generates 256-bit `secrets.token_urlsafe(32)` per-launch session token
  ├─ 3. Starts Uvicorn on `sockets=[sock]` with `TrustedHostMiddleware(127.0.0.1/localhost)`
  ├─ 4. Middleware enforces `X-PhytoFlow-Token` on `/api/*` (+ `SameSite=Strict; HttpOnly` cookie for `/file/*`)
  ├─ 5. `_resolve_safe_job_file()` blocks symlink & path-traversal escapes outside `job_root`
  └─ 6. Shared `finally:` cleanly stops server (`should_exit=True`), joins thread, and closes socket

PyInstaller Standalone Build (`phytoflow.spec` + `.github/workflows/ci-build.yml`)
  ├─ Bundles Python runtime, FastAPI/Uvicorn, NumPy/Pandas/SciPy/Matplotlib, pywebview,
  │  decoupled `frontend/`, and declarative `plugins/` manifests & Linux/R orchestrator scripts
  └─ Verified automatically by `scripts/verify_exe_bundle.py` (API auth + plugin discovery + GUI window handle)
```
