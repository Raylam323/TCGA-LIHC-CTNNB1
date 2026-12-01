# TCGA-LIHC-CTNNB1

Computational companion to **Caracterização molecular do carcinoma hepatocelular associada às mutações em CTNNB1**, an undergraduate thesis in Biomedical Engineering at the Federal University of Rio Grande do Norte (UFRN), by Raylam Wendel da Silva.

The study integrates clinical, somatic mutation, survival, copy-number, DNA methylation and RNA-seq analyses of TCGA-LIHC, with emphasis on molecular profiles associated with **CTNNB1** mutation status.

**Release status:** the scripts in this repository are newly modularized implementations of the confirmed methods. Recorded thesis results are distributed separately as reference snapshots. The new implementation has been checked statically, but **has not been executed end to end or numerically certified against every historical result**. Repository preparation did not rerun statistical analyses. See [validation status](docs/VALIDATION.md) and [provenance](docs/PROVENANCE.md).

## Objectives

- Characterize the clinical and genomic composition of the cohort.
- Examine survival by clinical characteristics and mutation status.
- Describe recurrent copy-number changes and differential CpG methylation.
- Compare expression and functional enrichment between CTNNB1-mutant and mutation-negative tumors.
- Examine gene-symbol overlap between methylation and expression results.
- Assess expression/GSEA sensitivity to adjustment for sex; retain the paired tissue analysis as a clearly identified complementary analysis.

## Data sources and acquisition

Primary data originate from the [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/), project **TCGA-LIHC**. The study used open-access STAR-Counts (`unstranded`), masked somatic MAFs and Illumina HumanMethylation450 beta-value files. The [GDC API documentation](https://docs.gdc.cancer.gov/API/Users_Guide/Getting_Started/) describes file identifiers, metadata and download endpoints.

The repository records the **1,173 locally observed file IDs** in `data/provenance/gdc_file_inventory.tsv`: 424 RNA files, 372 MAFs and 377 beta-value files. Downloading these files does not itself reproduce cohort selection: the expression analysis uses a specified subset of 362 tumors and 50 non-tumor samples. The downloader rechecks each file's current open-access status and MD5; no token is accepted or stored.

```sh
# Optional: retrieve current metadata/checksums for the recorded IDs
python analysis/01_acquisition/acquire.py --manifest
# Explicitly download open files (several GB; never part of a normal repository check)
python analysis/01_acquisition/acquire.py --download
```

Patient-level clinical exports, curated metadata, mutation-status tables and analysis matrices are **not distributed**. Exact local input names, SHA-256 checksums and dimensions are documented in [DATA.md](docs/DATA.md). GISTIC files came from precomputed cBioPortal output; the exact study snapshot was not recovered. The 196-record etiological supplement also requires independent acquisition and provenance confirmation. A current GDC clinical download cannot silently replace these frozen historical inputs.

The Hallmark and GO:BP collections were from **human MSigDB 2026.1.Hs**, accessed with **msigdbr 26.1.0**. Obtain the matching release independently, subject to [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp). Full gene-set databases, software databases, third-party figures, KEGG diagrams and font files are not bundled. Reference GSEA tables retain numeric statistics but omit `core_enrichment` and `leading_edge` membership columns. See [redistribution notes](docs/REDISTRIBUTION.md).

## Dependencies and versions

The initial processing environment was reported as R 4.4.3. The verified final expression, GSEA and survival work used **R 4.5.1**. Core versions were DESeq2 1.48.1, org.Hs.eg.db 3.21.0, clusterProfiler 4.16.0, fgsea 1.34.2, survival 3.8-3, ggplot2 4.0.0, AnnotationDbi 1.70.0, data.table 1.17.8, dplyr 1.1.4 and BiocParallel 1.42.1. Python 3.9+ and its standard library are sufficient for acquisition, input migration and repository checks.

Historical methods also report maftools 2.18.0, TCGAbiolinks 2.30.0, ComplexHeatmap 2.20.0, ggpubr 0.6.0 and pathview 1.49.0. These belong to different historical environments and **are not a verified single installable lockfile**. Some are not needed by the new implementation. In particular, the new disk-backed methylation module uses base R Wilcoxon/BH instead of loading a large TCGAbiolinks object. The exact old annotation/filtering environment was not fully preserved.

All target versions and their evidence are in [environment/package_versions.csv](environment/package_versions.csv); original session records are in `environment/`. Install dependencies explicitly in an isolated R environment, then inspect:

```sh
Rscript --vanilla scripts/check_environment.R
```

No script installs or upgrades packages automatically. Do not substitute the current MSigDB release or a different annotation database. The expression code requires org.Hs.eg.db 3.21.0. A full `renv.lock` has deliberately not been invented from incomplete historical information.

## Repository structure

```text
analysis/
  01_acquisition/          # recorded GDC IDs; open-access download only
  02_clinical/             # curated distributions, etiology, nominal associations
  03_somatic_mutations/    # MAF characterization and pairwise Fisher/BH
  04_survival/             # Kaplan-Meier, log-rank, unadjusted Cox
  05_copy_number/          # import GISTIC output and derive gene scores
  06_methylation/          # disk-backed beta cache; CTNNB1 and sex contrasts
  07_expression/           # integer STAR matrices and DESeq2 models
  08_enrichment/           # Hallmark and GO:BP GSEA
  09_integration/          # symbol-level methylation/expression overlap
  10_sensitivity/          # sex (reported) and pairing (complementary)
R/                        # shared I/O, expression, enrichment, survival, methylation
config/parameters.R       # confirmed scientific settings
data/provenance/          # file inventory, probe universes, hashes, input contracts
data/input/               # ignored local inputs; empty in publication package
data/raw/                 # ignored downloads; empty in publication package
data/cache/               # ignored, generated locally
results/reference/        # recorded results, not generated by the new scripts
results/generated/        # ignored outputs of explicit future executions
figures/reference/        # study-generated thesis figure snapshots
figures/generated/        # ignored locally produced figures
environment/              # package targets and historical session records
scripts/                  # guarded CLI, migration and static validation
docs/                     # workflow, provenance, limitations and redistribution
```

## Execution order

Run commands from the repository root. The CLI deliberately requires `--execute` before a statistical analysis can run. Each command is independent; the main workflow does not automatically execute sensitivity models.

If the original workspace is available, the optional migration utility copies the required small inputs into ignored directories and records the raw-data location in ignored `config/local.R`. It never changes source files or copies large raw data:

```sh
python scripts/prepare_local_inputs.py --source ..
python scripts/check_local_inputs.py --strict
```

For other users, follow [DATA.md](docs/DATA.md) to acquire the matching inputs. The migration command is a convenience for the original workspace, not a substitute for public data acquisition.

```sh
Rscript --vanilla scripts/run.R clinical --execute
Rscript --vanilla scripts/run.R mutations --execute
Rscript --vanilla scripts/run.R survival --execute
Rscript --vanilla scripts/run.R copy_number --execute
Rscript --vanilla scripts/run.R methylation --execute
Rscript --vanilla scripts/run.R expression --execute
Rscript --vanilla scripts/run.R enrichment --execute
Rscript --vanilla scripts/run.R integration --execute
# Reported briefly in the final monograph; remains separate from the main models
Rscript --vanilla scripts/run.R sex --execute
# Optional complementary analysis, NOT included in the final monograph
Rscript --vanilla scripts/run.R paired --execute
```

An expression stage refuses to overwrite an existing generated fit. Archive previous generated outputs explicitly before repeating a fit. Incomplete beta caches use `.partial` files and are never accepted as completed caches. Disk space for raw data and caches is additional to the small publication package; the beta cache alone is approximately 0.94 GB. Computational speed and memory improvements have not been benchmarked in this release.

## Reproduction and verification

Confirmed settings are centralized in `config/parameters.R`: unadjusted CTNNB1 design `~ CTNNB1`, contrast mutant versus negative, Wald test, `alpha=0.05`, `lfcThreshold=0.32`, `greaterAbs`, BH, default independent filtering, and volcano classification FDR < 0.05 with |log2FC| >= 1. The CTNNB1 analysis retains 60,660 input rows; the tissue contrast retains 49,221 after a total-count >= 10 filter across 412 samples.

GSEA uses a descending log2FC ranking without a significance filter, first occurrence per Entrez ID, exponent 1, gene-set sizes 10–500, BH, seed 2026, `pvalueCutoff=1`, and FDR < 0.05 for interpretation. `nPermSimple` is 1,000 for CTNNB1 and 10,000 for tissue comparisons. Equal ranks and fgsea warnings remain important near the significance threshold.

The methylation module uses the **observed 310,487-probe universe**, groups of 274 negative and 94 mutant samples, Wilcoxon rank-sum (`exact=FALSE`, continuity correction), BH over the tested universe, FDR < 0.01 and |delta beta| >= 0.20. Delta beta is group 1 minus group 2. Sex contrasts use FDR < 0.01 and |delta beta| >= 0.25, with separate 6,096-probe X and 304,391-probe autosomal universes.

Inspect existing snapshots or redraw the GSEA/volcano panels without fitting models:

```sh
Rscript --vanilla scripts/redraw_reference_figures.R --execute
```

Redraws use a system `sans` font by default (`TCC_PLOT_FONT` may select an installed font). They are not claimed to be pixel-identical to the monograph. The reference PNGs retain the original presentation. Numeric comparison of future outputs against reference snapshots is required before using the new code to replace thesis results.

Static checks are safe to run without data downloads or R/Bioconductor analysis packages:

```sh
python scripts/validate_repository.py
Rscript --vanilla scripts/parse_sources.R
Rscript --vanilla scripts/check_cache_io.R
```

`validate_repository.py` checks a **clean publication export**, before local input migration or from a clean Git archive. It deliberately refuses directories containing local inputs/caches/generated outputs, even when Git ignores them. The R syntax and synthetic I/O checks can also run in a normal working copy. Git metadata is excluded from the publication scan.

## Known reproducibility limitations

1. **New implementation:** successful syntax checks are not numerical equivalence tests. No statistical analysis was rerun while preparing this repository.
2. **Clinical curation:** a frozen curated table and an etiological supplement are needed. There was no executable universal 50% completeness filter. Missing values must not become negative diagnoses. The new distribution exports are not an exact layout reconstruction of the hand-edited thesis tables.
3. **Methylation provenance:** the primary 537 CTNNB1 DMCs and 200 controls were previously checked against raw beta files, with agreement to rounding precision; the full historical BH vector was also checked. This validation concerns the earlier analyses, not an execution of the new module. The exact preprocessing behind the auxiliary 327,910-probe stage/vital-status files remains unresolved. Those tests are not silently regenerated from the 310,487-probe universe. The additional 111 complete probes absent from the saved object are not assigned an invented exclusion rule.
4. **Mutation denominators:** 372 MAF files yielded 371 represented samples from 368 patients. One file had only a header. Empty files do not prove an adequately sequenced wild-type patient. CTNNB1 frequencies are conditional on represented records: 96/371 samples and 94/368 patients.
5. **Copy number and pathways:** GISTIC was imported, not rerun. The exact cBioPortal release and the exact old expression vector behind Figure 17 were not recovered. No substitute vector is presented as reproducing that figure. KEGG and literature diagrams are excluded.
6. **Sensitivity is not invariance:** the recorded sex adjustment preserved the principal WNT/metabolic findings, but Interferon Alpha Response lost significance (FDR 0.282). Methylation was not adjusted for sex. The paired model is complementary, uses 48 complete pairs, and changed some signatures; it is not a replacement for the reported unpaired tissue analysis. DESeq2 automatically used a local dispersion trend for the recorded paired fit.
7. **Environment:** historic and final package versions differ. RNG behavior, tied ranks, annotation mapping order and package/API changes can affect results. NA enrichment estimates are not evidence of no enrichment.

## Citation and attribution

Please cite the thesis, TCGA/GDC and the methods/databases used in your analysis. See [CITATION.cff](CITATION.cff) and [method references](docs/CITATIONS.md). Supervision: Beatriz Stransky Ferreira; co-supervision: Epitácio Dantas de Farias Filho. This acknowledgement does not assign code authorship to supervisors.

No repository URL, DOI or software license has been fabricated. The licensing position is stated in [LICENSE.md](LICENSE.md). This folder is prepared for publication; no GitHub repository or remote was created by this preparation.
