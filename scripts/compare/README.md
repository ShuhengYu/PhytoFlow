# Rechecking the PhytoFlow paper

The small JSON files under docs/review_v0.5.2 contain measurements. The tests read these files offline. They do not silently repeat an experiment. Use Python with assertions enabled. The full experiments require the original archived plant inputs. Never copy the archive, machine-specific job configurations or third-party binaries into a public submission.

## TBtools-II

Use the installed directory containing the TBtools JAR and jre/bin/java and jre/bin/javac. Identify the tested JAR by the SHA-256 in comparison.json. A version printed by an installer alone does not identify an updated JAR.

From the repository root, install the application requirements. The review data replay described in Table S4 creates one directory per fit, with deg_results.tsv. To check the five pairs from Table 2 on these files, run

    python scripts/compare/run_comparison.py INSTALLATION overlap.json --overlap-refits REFIT_OUTPUT

The overlap mode checks the input hashes against validation.json before calling TBtools-II. It compares memberships by set arithmetic and compares labels from the actual PhytoFlow Venn renderer. It does not require the member lists.

For the full comparison, supply the original jobs in case_studies/sprint_b_revalidation/jobs_store*/jobs/*/results and the refits in case_studies/v051_refit1. Run

    python scripts/compare/run_comparison.py INSTALLATION comparison.json

The full mode invokes TableRowManipulator twice per family and also checks the four family reports. A separate calculation classifies TBtools-II output rows. The script compares every SVG bar by input order and tests the initial and restored PNG files for byte identity. No GUI elapsed time is measured. The adapter is compiled in a temporary directory. A replacement JAR may have different Java interfaces.

## Original server archive

Use an empty scratch directory on the analysis host. Place the scripts from this directory, docs/review_v0.5.1/validation.json, phytoflow/core/worker_contract.py and the original 0.5.2 RNA and family worker scripts there. Include run_deseq2_enrich.R with its original LF endings. JOBS contains archived job directories with their original configuration files, reads, reference resources and environment paths still accessible. REFITS contains the frozen 0.5.1 outputs. The public count-level package alone cannot substitute for this archive.

    python cold_replay.py JOBS REFITS
    python compare_replay.py JOBS REFITS 4cf09a 4bd7d6 7c7a66 c7b73b > libraries.json
    python compare_gff.py GFFREAD 4bd7d6 c7b73b > gffread.json

The replay runs at most two crop jobs simultaneously and writes new key-specific directories. An existing directory stops that job. Six fresh fits are checked using four newly generated count matrices. The read_set_sha256 field hashes the sorted list of historical 16-character SHA-256 prefixes joined by newlines. It summarizes the input records and cannot substitute for a full digest of a FASTQ file. The gffread comparison writes standard and forced conversion logs and lists of transcript IDs with missing or unequal exon rows to the new job directories.

In a separate fresh directory containing the relevant scripts, worker and contract, the historical Arabidopsis WRKY alignments are checked before interpreting the nine new repeats.

    python mafft_repeat.py JOBS MAFFT
    python check_mafft_ratios.py JOBS repeat.json > mafft.json

The two historical jobs must have byte-identical protein files. All sequences must match after removing alignment gaps. The ratio check requires the two historical pair tables and reference features. A repeat may legitimately produce different results under parallel refinement. The separate mafft_worker.json records a normal candidate family worker run with the revised flags.

## Desktop and exports

The native workflow is in .github/workflows/native-check.yml. It uses a diagnostic entry point in the normal PyInstaller specification. Run it on dedicated GUI runners. The first frozen round checked the chart manager. Only a record with native_download set to true additionally checks a ZIP saved using the workbench and the native save dialog.

For the gallery replay, create an environment without PhytoFlow and install the requirements from a newly exported demo ZIP. From the project environment run

    python scripts/check_chart_archives.py CLEAN_PYTHON chart_replay.json

The clean interpreter runs each extracted launcher in isolated mode outside the checkout. The receipt records RGBA pixel hashes. SVG and PDF are checked for readable output signatures. This is a same-environment image check.
