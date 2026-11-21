# Manual Workflow and Technical Debt Inventory

This document tracks analyses that were previously performed through temporary PowerShell or Python commands and records whether they have been converted into reproducible project workflows. It also records the current automated test coverage and the remaining reproducibility work.

## A. Existing Saved Scripts and Recovered Workflows

- [x] GSE273926 data preparation
- [x] GSE273926 exploratory quality-control and PCA analysis
- [x] GSE273926 Supplementary Tables S4/S5 extraction and validation
- [x] Published versus reconstructed Log2FC validation for U, D, and FD
- [x] GO API execution and saved-response handling
- [x] Exploratory Figure 1 generation
- [x] Cross-study overlap and statistical validation
- [x] Reproducible ROS/metal candidate table generation
- [x] Reproducible copper-homeostasis comparison tables
- [x] Standalone SPL7 and regulatory-candidate analysis

Core scripts recovered or independently validated during this work include:

- `src/prepare_gse273926.py`
- `src/exploratory_analysis_gse273926.py`
- `src/extract_gse273926_supplementary.py`
- `src/validate_log2fc_estimators.py`
- `src/cross_study_analysis.py`
- `src/extract_go_term_membership.py`
- `src/plot_go_bp_figure.py`
- `src/build_ros_metal_gene_table.py`
- `src/build_copper_homeostasis_tables.py`
- `src/analyze_spl7.py`

### Initial Centralized Configuration Integration

The project now includes an initial centralized configuration layer:

- `config/project_config.json` — versioned project configuration containing dataset paths, sample definitions, and selected analysis parameters.
- `src/project_config.py` — configuration loading, schema validation, dotted-key access, and project-relative path resolution.
- `tests/test_project_config.py` — unit tests for configuration loading and validation.

The first integration target is `src/prepare_gse273926.py`. This script now reads its relevant paths, sample definitions, preparation settings, and primary comparison configuration from the central configuration system.

The migration was validated against the previous preparation outputs:

- The normalized expression matrix for all samples retained its previous SHA-256 hash.
- The normalized expression matrix for the primary undigested subset retained its previous SHA-256 hash.
- The sample metadata output retained its previous SHA-256 hash after preserving the original column ordering.
- The GSE273926 preparation test suite passed with 19 tests.
- The configuration test suite passed with 12 tests.

**Important scope limitation:** This is an initial integration, not a completed repository-wide migration. Other analysis scripts still contain their own paths and parameters. The central end-to-end pipeline, structured logging, and project-wide configuration migration remain open tasks tracked in `docs/ROADMAP.md`.

## B. Manual Workflows to Recover

- [x] Extract and document published Supplementary Tables S4 and S5
- [x] Compare published and reconstructed Log2FC estimates
- [x] Validate directional agreement between estimators, including explicit zero handling
- [x] Generate cross-study DEG overlap tables
- [x] Calculate hypergeometric and Fisher exact tests
- [x] Generate conserved, upregulated, downregulated, and discordant gene sets
- [x] Extract and independently validate GO term-to-gene membership from saved g:Profiler JSON responses
- [x] Generate GO term-to-gene membership tables
- [x] Generate Figure 2 GO enrichment visualization and gene-term network
- [x] Recover reproducible generation of ROS and copper-homeostasis candidate tables
- [x] Recover reproducible generation of copper-homeostasis sample-level comparison tables
- [x] Document exploratory SPL7 and regulatory-gene investigations
- [x] Implement a standalone reproducible SPL7 analysis workflow and reconstruct the curated 15-gene panel

The supplementary extraction workflow reconstructs 32,833 Table S4 gene rows, validates all 14 sample mappings, checks leaf-transcriptome membership, and compares the extracted Table S5 sheets with the previously saved CSV outputs.

The Log2FC workflow reconstructs two estimators from Table S4 using a pseudocount of one. It validates the estimates against published Table S5 results, calculates correlation and error metrics, reconstructs direction comparisons, and checks existing output files before writing.

Some GO, ROS, and copper-homeostasis result tables are saved under `results/cross_study/GO_enrichment/`.

The GO membership extraction and Figure 2 visualization workflows have been recovered into independently tested scripts.

The ROS/metal candidate-table workflow has been recovered into `src/build_ros_metal_gene_table.py`. Its reconstructed output was compared with the existing CSV; all eight selected genes and all nine output columns matched exactly.

The copper-homeostasis comparison workflows have been recovered into `src/build_copper_homeostasis_tables.py`. Both reconstructed outputs matched their existing CSV files exactly:

- `copper_homeostasis_regulon_comparison.csv`
- `copper_homeostasis_sample_level.csv`

The existing result files were preserved during validation.

### Recovered GSE273926 Exploratory Analysis and PCA

The GSE273926 exploratory analysis is implemented as a standalone script:

- Script: `src/exploratory_analysis_gse273926.py`
- Tests: `tests/test_exploratory_analysis_gse273926.py`
- Summary report: `results/GSE273926/GSE273926_QC_PCA_summary.md`

The workflow produces exploratory quality-control summaries and visualizations from the prepared GSE273926 expression data and sample metadata. It includes the 14-sample dataset and retains the experimental-round metadata used in the sample-level summaries.

The script creates a log2-transformed expression matrix for visualization using `log2(expression + 1)`, sample-level QC summaries, PCA coordinates, and a PCA group summary by experimental round and condition. PCA is calculated with the full singular-value decomposition solver. The workflow also generates expression-distribution, sample-correlation, PCA, and expression-heatmap figures under `results/GSE273926/figures/`.

Key generated tabular outputs include:

- `results/GSE273926/GSE273926_log2_normalized_expression.csv`
- `results/GSE273926/sample_qc_summary.csv`
- `results/GSE273926/pca_coordinates.csv`
- `results/GSE273926/pca_group_summary.csv`

This is exploratory quality-control and visualization work. It is not a replacement for formal differential-expression analysis and does not establish biological causality.

### Reconstructed SPL7 and Regulatory-Gene Analysis

The historical exploratory SPL7 investigation has been recovered into a standalone, reproducible workflow.

- Script: `src/analyze_spl7.py`
- Tests: `tests/test_analyze_spl7.py`
- Documentation: `docs/SPL7_ANALYSIS.md`

#### Input Sources

1. **GSE24177 annotated Limma results**
   - `results/limma_early_drought_annotated.csv`
   - Extracted statistics include logFC, P.Value, adj.P.Val, probe ID, regulation, and gene description.

2. **GSE273926 normalized expression**
   - `data/processed/GSE273926/GSE273926_normalized_counts_undigested.csv`
   - Six primary undigested samples: three control and three mild-drought samples.
   - The workflow calculates control mean, drought mean, and a descriptive drought/control ratio.

3. **Published GSE273926 Table S5 U**
   - `results/GSE273926/article_reference/article_table_s5_U.csv`
   - Published baseMean, Log2FC, and adjusted P-value are extracted where available.
   - Membership in the published DEG list is recorded separately.

#### Curated Candidate Panel

The manually curated panel contains 15 genes:

SPL7, HY5, CITF1, bHLH23, COPT1, COPT2, COPT6, FRO4, FRO5, CSD1, CSD2, CCS1, FSD1, CCH, and YSL2.

The candidate panel is manually curated; it is not the output of an automated gene-discovery algorithm.

#### SPL7 Findings

| Analysis | Result |
| --- | ---: |
| Gene ID | `AT5G18830` |
| GSE24177 logFC | 0.29088 |
| GSE24177 P-value | 0.050159 |
| GSE24177 adjusted P-value | 0.278884 |
| GSE24177 significance | Not significant |
| GSE273926 control mean | 1359.67 |
| GSE273926 mild-drought mean | 1401.00 |
| Descriptive drought/control ratio | 1.03040 |
| Listed in published Table S5 U | No |

The descriptive ratio is not a log2 fold-change and does not establish statistically significant differential expression. Absence from the published DEG list should not be interpreted as absence of gene expression.

#### Reconstructed Outputs

- `results/GSE273926/SPL7/spl7_regulatory_candidate_panel.csv`
- `results/GSE273926/SPL7/spl7_candidate_sample_expression.csv`

The workflow reconstructs all 15 candidate genes. Eleven candidates have records in the GSE24177 Limma results, and eight candidates are represented in the published Table S5 U DEG list.

Both reconstructed SPL7 outputs matched their historical copper-homeostasis counterparts exactly:

- `copper_homeostasis_regulon_comparison.csv`
- `copper_homeostasis_sample_level.csv`

The dedicated SPL7 test module completed successfully with eight passing tests.

Default execution validates reconstructed outputs without writing files. Use `--write` to create missing outputs. Existing mismatched outputs are protected unless `--write --force` is explicitly supplied after reviewing the differences.

These analyses remain exploratory and descriptive. They do not establish causal regulatory relationships or experimentally validated SPL7 activity.

## C. Test Coverage and Remaining Work

- [x] Five data-loader unit tests
- [x] Review existing and stale test files
- [x] Add tests for GSE273926 data preparation (19 tests)
- [x] Add metadata validation tests
- [x] Add cross-study analysis tests (17 tests)
- [x] Add statistical calculation tests
- [x] Add Supplementary S4/S5 extraction tests (23 tests)
- [x] Add Log2FC estimator and output-validation tests (35 tests)
- [x] Add GO response parsing tests (12 tests)
- [x] Add Figure 2 plotting tests (8 tests)
- [x] Add cross-study output comparison tests
- [x] Add ROS/metal table reconstruction tests (15 tests)
- [x] Add copper-homeostasis table reconstruction tests (23 tests)
- [x] Add GSE273926 exploratory analysis and PCA tests (11 tests)
- [x] Add standalone SPL7 analysis tests (8 tests)
- [x] Add centralized configuration loading and validation tests (12 tests)
- [ ] Add broader integration tests

Latest verified full test run: **196 tests passed (November 21, 2026).**

Command used to run the full test suite:

```powershell
python -m unittest discover -s tests -v
```

### Test Suite Breakdown

| Test Suite | Number of Tests |
| --- | ---: |
| Cross-study analysis | 17 |
| Data loader | 5 |
| GSE273926 preparation | 19 |
| GEO dataset validation | 8 |
| Supplementary S4/S5 extraction | 23 |
| Log2FC estimator validation | 35 |
| GO membership extraction | 12 |
| Figure 2 plotting | 8 |
| ROS/metal table reconstruction | 15 |
| Copper-homeostasis table generation | 23 |
| Exploratory analysis and PCA | 11 |
| SPL7 analysis | 8 |
| Centralized configuration | 12 |
| **Total tests** | **196** |

The tests use synthetic fixtures where appropriate and are designed to run locally without requiring new GEO downloads or network requests.

Note: `tests/test_gene_analysis.py` was renamed to `tests/test_data_loader.py` in commit `8af0403` with no content changes. The old `.pyc` file is stale cache only.

## D. Reproducibility Requirements

The following project-wide requirements remain tracked as technical debt. Several individual workflows have already been recovered, but the requirements below are not yet considered complete across the entire repository.

- [ ] Every important result must have a corresponding source script
- [ ] Each script must document its input and output files
- [ ] Analysis parameters must be recorded
- [ ] Results must be reproducible from saved inputs
- [ ] No important analysis should depend exclusively on shell history

### Recovered Workflows and Their Main Inputs

| Workflow | Source Script | Main Inputs |
| --- | --- | --- |
| GSE273926 data preparation | `src/prepare_gse273926.py` | Published GSE273926 supplementary expression workbook and sample metadata |
| GSE273926 exploratory QC/PCA | `src/exploratory_analysis_gse273926.py` | Prepared GSE273926 expression matrix and sample metadata |
| Supplementary extraction | `src/extract_gse273926_supplementary.py` | Published S4/S5 supplementary workbooks, sample metadata, and membership metadata |
| Log2FC reconstruction | `src/validate_log2fc_estimators.py` | Extracted Table S4 and Table S5 CSV files |
| Cross-study analysis | `src/cross_study_analysis.py` | GSE24177 Limma results, GSE273926 expression identifiers, and published U DEG table |
| GO membership extraction | `src/extract_go_term_membership.py` | Saved g:Profiler JSON responses and enrichment result tables |
| Figure 2 generation | `src/plot_go_bp_figure.py` | GO enrichment CSV files and GO term-to-gene membership table |
| ROS/metal candidate table | `src/build_ros_metal_gene_table.py` | Conserved 45-gene cross-study signature |
| Copper regulon comparison | `src/build_copper_homeostasis_tables.py` | GSE24177 Limma results, GSE273926 normalized expression, and published Table S5 U |
| Copper sample-level comparison | `src/build_copper_homeostasis_tables.py` | GSE273926 normalized expression and published Table S5 U |
| SPL7 regulatory candidate analysis | `src/analyze_spl7.py` | GSE24177 Limma results, GSE273926 normalized expression, and published Table S5 U |

The Supplementary extraction and Log2FC scripts compare reconstructed outputs with existing saved files before writing.

The Log2FC workflow explicitly preserves zero-valued directions as unresolved and limits automatic corrections to the documented FD zero-direction case involving `AT2G16740`.

Cross-study overlap calculations have been recovered into `src/cross_study_analysis.py`. Their inputs, outputs, parameters, statistical methods, and execution commands are documented in `docs/CROSS_STUDY_ANALYSIS.md`.

The GO membership extraction and Figure 2 generation workflows have been recovered and independently tested.

The ROS/metal and copper-homeostasis table-generation workflows have also been recovered. Their reconstructed outputs were compared against the existing saved CSV files and matched exactly.

The SPL7 workflow validates the curated candidate panel and sample-level expression outputs. Its findings remain descriptive and should not be interpreted as statistical confirmation of SPL7 differential expression or regulatory activity.

The remaining project-wide work includes broader integration tests, a reproducible end-to-end pipeline entry point, structured logging and error handling, and a more complete provenance/configuration strategy. These items should be addressed according to `docs/ROADMAP.md` rather than through isolated ad hoc commands.

## E. Deferred Research Deliverables

- [x] Figure 2: GO functional enrichment visualization
- [x] Functional gene-term network
- [ ] Reproducible HTML research report

**Important:** Existing result files must be preserved while recovering their generating scripts. Do not regenerate or overwrite results until the source workflow has been reviewed and reconstructed outputs have been compared with the saved results.
