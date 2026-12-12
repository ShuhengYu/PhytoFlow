# PhytoFlow 0.5.2

PhytoFlow is a Python desktop workbench for plant RNA sequencing, protein families and 24 offline chart types. It can submit analyses to a Linux system through OpenSSH. English and Chinese interface text, example data and HTML reports are included. See the [patch notes](CHANGELOG.md) and [v0.5.1 scientific verification record](docs/review_v0.5.1/VALIDATION_zh.md).

## Desktop downloads

Use the archive for your processor on the [Releases page](https://github.com/ShuhengYu/PhytoFlow/releases). Check the SHA-256 against SHA256SUMS.txt before extracting. Windows and Linux archives contain a PhytoFlow directory. The macOS archive contains PhytoFlow.app. These builds have no publisher signature or Apple notarization. For a Linux desktop without a supported WebView backend, use `./PhytoFlow/PhytoFlow --web` with the system browser.

The manuscript and its numerical snapshot refer to v0.5.1. The v0.5.2 desktop update retains those analysis methods. The private count-level review archive is distributed separately.

## Start from a checkout

Use Python 3.10 or later and an activated virtual environment. Run these commands in the repository root.

```sh
python -m pip install -r requirements.txt
python -m phytoflow.main
```

Use `python -m phytoflow.main --web` to launch in the default browser. For a packaged build, verify the archive SHA-256 against the release record before extracting the entire directory. Keep the executable together with its dependencies. Follow your institution's rules for unsigned packages.

## First analysis

1. Select the built-in local RNA demonstration, run preflight, then start the job. This uses synthetic data and the demo quantifier.
2. Open the completed report, inspect the count matrix and compare the recorded method with your selection. Replot at a second threshold. Each replot is saved below `results/replots` and the original analysis remains available.
3. For your own data choose one of the routes below. Use exactly two groups. A sample sheet needs unique `sample` and `condition` columns. For reads, add `fastq_1` and, for paired data, `fastq_2`. Use absolute paths accessible in the execution environment. The upload option stages the listed desktop libraries and rewrites the paths for the worker.
4. For a family analysis, supply reference FASTA and GFF3/GTF from the same assembly, a profile HMM, and optionally a completed expression job with matching locus identifiers. Check the matched and untested counts and the interval provenance before interpreting the heatmap.

| Task | Local desktop | SSH Linux |
| --- | --- | --- |
| Real reads | Native Kallisto on PATH | fastp, Salmon or HISAT2 plus samtools and featureCounts |
| Differential expression | Python moderated t test | R with DESeq2 or edgeR |
| Protein family | HMMER, MAFFT and UPGMA | HMMER and/or BLAST seed, MAFFT, FastTree or IQ-TREE |
| Charts | Paste, import or use job results | Rendered on the desktop |

For SSH, first verify the host identity using your normal OpenSSH setup. The app uses batch mode and strict known-host checking. Add your own server profile, an absolute writable Linux work directory, the Conda base and three environment names. Probe the profile before starting. Use Reconnect on an existing job after a connection loss. Creating a new job creates a separate run.

For a count matrix, use unique gene IDs in the first column followed by nonnegative integer counts. The remaining columns must match the sample sheet exactly. Do not supply TPM or CPM. The paired-end guard checks a prefix of up to 2,000 pairs per library. For tagged libraries use appropriately processed gene counts. The annotation table requires `gene_id`, `term_id`, `term_name` and optionally `ontology`, in that order. Convert native GAF and eggNOG output first.

## Results and limitations

The R worker now converts gene-level Salmon TPM to scaled counts before fitting. It uses unrounded effects and adjusted P values for DEG selection. Over-representation uses the genes with valid statistics and retains zero-hit terms in the correction. The local and remote statistical models differ. A replot changes selection thresholds on an existing fit.

| Contrast | Primary DESeq2 calls | Alignment-based DESeq2 calls | Shared |
| --- | ---: | ---: | ---: |
| B. napus 2205, 24 h vs 0 h under NaHCO3 | 15,489 | 16,893 | 13,482 |
| B. rapa BL3F3, CC vs KK | 257 | 331 | 169 |

The [original B. napus study](https://www.mdpi.com/2073-4425/13/8/1493) used line 2205 in this subset. Darmor-bzh v10 is the mapping reference. The [B. rapa study](https://pubmed.ncbi.nlm.nih.gov/37199824/) compared nvQTL7 genotypes. The Arabidopsis analysis uses published [GSE289280](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289280) counts for ten wild-type samples, yielding 8,870 DESeq2 calls and 117 significant GO terms. The [supplement](manuscript/Supplementary_Information.md) lists the individual accessions, count sensitivity and historical thread settings.

Inferred transcript intervals do not establish true exon boundaries. Protein-family calls, distance classes, Ka/Ks ratios and promoter matches are exploratory. The workbench supports a two-group comparison. It does not resolve homeolog-specific read allocation or infer genome duplication from synteny.

## Rebuild the paper and check the software

```sh
python -m pytest -q
python -m pip install "python-docx>=1.1"
python scripts/build_v05_manuscript_figures.py
python scripts/export_manuscript.py
```

The figure script reads [validation.json](docs/review_v0.5.1/validation.json) and the motif library. It replaces only the marked Markdown tables. Edit narrative text in the [manuscript](manuscript/PhytoFlow_Manuscript_Draft.md) and supplement. The exporter reads both source files and bundles only the linked images. Historical Sprint B launchers require the original laboratory environment. The internal count-level replay package and the original reads are separate from this checkout.

## Check the packaged interface

After building the desktop folder, run `python scripts/smoke_desktop.py dist --ui` from the checkout. The optional UI test needs Node.js, Playwright and a Chromium browser on the development machine. Set `PHYTOFLOW_BROWSER=chrome` to use an installed Chrome. End users do not need Node.js or Playwright.

The check launches the packaged service with a temporary data directory and tests both demo workflows, all 24 chart previews, filtering, zoom, export state and responsive layouts in Chinese and English. It uses a browser and leaves verification of the native window and platform file dialogs to a separate desktop test.

The [follow-up validation](docs/review_v0.5.2/VALIDATION_zh.md) distinguishes native UI
checks, saved-file checks and plant reprocessing from the results of the original release.
See the [comparison guide](scripts/compare/README.md) for the experiments behind Tables S7–S10.

## Replay a BioChart export from the candidate build

Each newly exported chart ZIP includes the plotting table, settings, rendering modules,
license, pinned direct Python requirements and a bilingual README. Review the table and
recipe before sharing. In a compatible fresh Python environment, extract the whole ZIP,
install its requirements and run `python reproduce_chart.py`. Rendering is offline once
the dependencies are installed. The desktop executable and a source checkout are not needed.
Older ZIPs do not acquire the new runtime automatically. Re-export them with the updated build.

The script verifies the exact bytes and shape of the normalized table. Preserve line endings
when moving it between operating systems. Review `import_warnings` in `recipe.json` for limits
that applied during import. The table in the ZIP contains all retained rows, including rows
that may be hidden in a plot. The new files are written to `reproduced/` beside the launcher.

## License

[MIT](LICENSE) covers the application. External software and reference data retain their own [licenses and citation requirements](THIRD_PARTY_LICENSES.md).
