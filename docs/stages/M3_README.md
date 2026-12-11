# Stage M3 — README (Multi-Species Stress Testing, Codex Hardening & Standalone Windows Executable)

> **Status**: **Completed & Verified** (`20/20 pytest` passing, 5/5 public plant genome databases passing, *Arabidopsis* NAC `PF02365` linked case study verified, standalone Windows `PhytoFlow.exe` built and boot-verified, 3 rounds of Codex `gpt-6.2-sol` code review resolved).

---

## 1. Stage M3 Deliverables

1. **Five-Database Real Plant Genome Stress Test (`scripts/run_m3_multispecies_stress.py`)**:
   * Validated PhytoFlow's GFF3 normalization, longest-isoform CDS translation, and `hmmsearch` (`PF03106.23` WRKY) across **5 heterogeneous public plant genome repositories** spanning diploid (`2n`) and allotetraploid (`4n`, ~0.9–1.1 Gb) Brassicaceae crops:

| # | Database | Species & Ploidy | Genome Size | Contigs | Longest Proteins | WRKY Members | Runtime (4 threads) | Status |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **NCBI RefSeq** | *Arabidopsis thaliana* (TAIR10.1, `2n`) | 119.7 Mb | 7 | 27,537 | **72** | 9.6 s | **PASS** |
| 2 | **Ensembl Plants** | *Brassica juncea* (ASM1870372v1, `4n` AABB) | 933.5 Mb | 1,544 | 75,016 | **175** | 21.7 s | **PASS** |
| 3 | **NGDC / GWH** | *Brassica carinata* (10167, `4n` BBCC) | 1,067.9 Mb | 262 | 102,123 | **288** | 20.2 s | **PASS** |
| 4 | **BRAD** | *Brassica juncea* (Braju_tum_V2.0, `4n` AABB) | 904.9 Mb | 747 | 100,829 | **297** | 17.1 s | **PASS** |
| 5 | **BnaOmics** | *Brassica napus* (Darmor-bzh v10, `4n` AACC) | 923.8 Mb | 237 | 108,190 | **291** | 19.7 s | **PASS** |

   * Confirms zero-crash handling of RefSeq `gene-`, Ensembl `gene:`, multi-scaffold allotetraploid assemblies, and reproduces the expected ~4× paleohexaploid + allotetraploid *Brassica* WRKY expansion relative to diploid *A. thaliana* (`72` → `288–297`) in **< 22 s per ~1 Gb genome**.

2. **Second Full Linked Gene Family Case Study — *Arabidopsis* NAC (`PF02365`) × `PRJNA1222333`**:
   * Job `pf_20261211_113111_91806b` completed end-to-end on `gls` in **55.1 seconds**.
   * Identified **114 NAC members** (`AtNAC1`–`AtNAC114`) across all 5 nuclear chromosomes (matching canonical TAIR10 literature range `105–117`).
   * Offline zero-dependency motif finder automatically recovered all **5 canonical NAC N-terminal subdomains (A–E)**: `M1: LPPGFRFH`, `M2: TGSGYWKA`, `M3: NWIMHEYR`, `M4: GMKKTLVF`, `M5: GEKEWYFF`.
   * Distance-based duplication & Nei-Gojobori $K_a/K_s$: **13 Tandem**, **3 Proximal**, **61 Dispersed / WGD-candidate** pairs; **47 valid pairs** (median $K_a/K_s = 0.260$, strong purifying selection) with 30 JC-saturated/$K_s=0$ pairs cleanly flagged `Undetermined`.
   * Native `PRJNA1222333` senescence linkage detected **37 Upregulated / 5 Downregulated NAC DEGs**, prominently spotlighting **`ORE1/ANAC092` (`AT5G39610`, $+5.68\;\log_2\text{FC}$)**, **`ORS1/ANAC059` (`AT3G29035`)**, and **`NAP/ANAC029` (`AT1G69490`, $+2.91\;\log_2\text{FC}$)**.

3. **Three Focused Codex (`gpt-6.2-sol`) Code Reviews & Security/Scientific Hardening**:
   * **Review #1 (`phytoflow/core/remote_ssh.py`, session `01a2631f`)**: Strict child-path guard in `download_directory`, atomic staging+`mv` in `upload_path`, honest exit code in `cancel_remote_job`, 3-attempt SSH timeout retry in `run_ssh_command` and `upload_bundle`.
   * **Review #2 (`phytoflow/core/gene_family.py` & `preflight.py`, session `01a26320`)**:
     * Full per-contig FASTA↔GFF validation reporting unmatched contigs (`CHROM_PARTIAL_MISMATCH`) + Ensembl `gene:` prefix normalization.
     * Illumina multi-lane FASTQ detection (`_S\d+_L\d{3}`) emitting explicit pseudoreplication warnings rather than silently creating fake replicates.
     * Elimination of Jukes-Cantor saturation clamping (`Ks = 3.2381` artifact) and $K_s=0$ zero-ratio artifacts — returning `None`/`NaN` (`Undetermined`) whenever $S < 5$, $N < 10$, $p \ge 0.74$, or $K_s \le 10^{-4}$.
     * Honest physical-distance duplication classes (`Tandem` $\le 200\text{ kb}$, `Proximal` $200\text{ kb}\text{–}1\text{ Mb}$, `Dispersed / WGD-candidate` synteny unverified) instead of overclaiming collinear WGD.
   * **Review #3 (`phytoflow/api/app.py` & `phytoflow/main.py`, session `01a26328`)**:
     * `TrustedHostMiddleware` (`127.0.0.1`, `localhost`) blocking DNS rebinding + per-launch 256-bit `X-PhytoFlow-Token` header & `SameSite=Strict; HttpOnly` cookie authentication on `/api/*`.
     * Shared symlink-safe workspace containment check (`_resolve_safe_job_file`) on both `deg-preview` and `/file/{key}`.
     * Race-free bound loopback socket passed directly to `uvicorn.Server.run(sockets=[sock])`, startup readiness assertion, and unified graceful shutdown.

4. **Standalone Double-Click Windows Executable (`dist/PhytoFlow/PhytoFlow.exe`)**:
   * Built via `pyinstaller --clean --noconfirm phytoflow.spec` (**180.8 MB** bundle, zero Python/R/Node installation required by end users).
   * Boot-verified via `scripts/verify_exe_bundle.py`:
     * Headless API `/api/health` HTTP 200, unauthenticated `/api/plugins` blocked (HTTP 401), token-authenticated `/api/plugins` returns `['plant-gene-family', 'plant-rnaseq']` (HTTP 200), static frontend served (HTTP 200).
     * Native Windows EdgeWebView2 GUI opens cleanly in **3.78 s** (`PhytoFlow v0.2.0 — Plant Multi-Omics Workbench`).

---

## 2. How to Reproduce Stage M3

```bash
# 1. Run full 20-test automated QA suite (unit + security + local E2E)
F:\PhytoFlow\.venv\Scripts\pytest.exe -v

# 2. Re-run Arabidopsis NAC (PF02365) linked case study + 5-database plant genome stress test on gls
F:\PhytoFlow\.venv\Scripts\python.exe scripts\run_m3_multispecies_stress.py

# 3. Build and boot-verify standalone Windows executable
F:\PhytoFlow\.venv\Scripts\pyinstaller.exe --clean --noconfirm phytoflow.spec
F:\PhytoFlow\.venv\Scripts\python.exe scripts\verify_exe_bundle.py
```
