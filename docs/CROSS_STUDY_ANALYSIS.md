# Cross-Study Drought Analysis

## Purpose

This document describes the reproducible workflow used to compare drought-responsive genes reported by two independent *Arabidopsis thaliana* transcriptomics studies:

- **GSE24177:** microarray differential-expression results generated with the Bioconductor `limma` package. The project uses the Day 1 moderate-drought-versus-well-watered contrast.
- **GSE273926:** published differential-expression results for the undigested (U) sample group, extracted from the article's Supplementary Table S5.

The workflow harmonizes gene identifiers, constructs an operational comparison universe, compares significant gene sets and effect directions, calculates statistical overlap, and supplies gene sets for downstream functional enrichment.

This is a conditional cross-study comparison using the available published and reconstructed results. It is **not** a new count-based differential-expression analysis of GSE273926 and is **not** a formal effect-size meta-analysis.

## Source Files and Comparisons

### GSE24177

Primary input:

`results/limma_early_drought_annotated.csv`

Relevant columns include:

- `gene_id`
- `probe_id`
- `logFC`
- `adj.P.Val`
- `gene_description`

The significant-result threshold is:

`adj.P.Val < 0.05`

The project uses the Day 1 moderate-drought-versus-control contrast. Positive `logFC` values indicate higher expression in the drought group under the contrast convention used by the Limma workflow; negative values indicate lower expression.

### GSE273926

Expression identifier source:

`data/processed/GSE273926/GSE273926_normalized_counts_all_samples.csv`

Published differential-expression reference:

`results/GSE273926/article_reference/article_table_s5_U.csv`

Relevant Table S5 columns include:

- `Gene`
- `Log2-FC`
- `P (adj.)`

The published significance threshold is:

`P (adj.) < 0.05`

The primary U comparison represents three well-watered undigested samples and three mild-drought undigested samples. The project uses the published Table S5 U differential-expression results; it does not rerun DESeq2 using the normalized expression matrix.

**Important:** Table S5 U is a published, selected DEG table containing 701 entries. It is not a complete result table for all genes tested in the original differential-expression analysis. The normalized expression matrix is used here as a source of gene identifiers, not as input for a new count-based differential-expression analysis.

## Operational Common Gene-Identifier Universe

The script constructs the operational common identifier universe as the intersection of:

1. Gene identifiers present in the GSE273926 normalized expression matrix.
2. Nonblank annotated gene identifiers in the GSE24177 Limma results.

The historical output filename is:

`results/cross_study/common_tested_gene_universe.csv`

The identifier column is:

`gene_id`

The resulting set contains **20,409 unique gene identifiers**.

### Methodological Limitation

Despite the historical filename `common_tested_gene_universe.csv`, this set is an **operational common identifier universe**. It has not been independently established as the complete set of genes tested by both original differential-expression analyses.

The published GSE273926 Table S5 contains selected significant DEG entries, not the complete tested-gene results with adjusted p-values for every tested gene. Therefore, the complete GSE273926 testing universe cannot be reconstructed from Table S5 alone.

All overlap statistics in this document are conditional on the operational universe defined above. A definitive shared tested-gene universe would require complete tested-gene results or independently documented tested-gene sets for both studies.

The identifier audit also confirmed that chloroplast gene identifiers such as `ATCG...` must be retained. A restrictive regular expression that accepts only `AT1G` through `AT5G` identifiers would incorrectly exclude valid chloroplast identifiers and distort the comparison universe.

## Reconstructed Counts

| Quantity | Count |
|---|---:|
| Operational common identifier universe | 20,409 |
| Significant GSE24177 results in the comparison | 192 |
| Published GSE273926 U Table S5 entries | 701 |
| GSE273926 U entries inside the operational universe | 607 |
| GSE273926 U entries outside the operational universe | 94 |
| Shared significant genes | 52 |
| Same-direction shared genes | 45 |
| Opposite-direction shared genes | 7 |
| Shared genes with unresolved direction | 0 |

The 94 GSE273926 U Table S5 entries outside the operational universe are present in the GSE273926 expression matrix but do not have a matching annotated gene identifier in the GSE24177 Limma results. They are not necessarily invalid genes; they cannot be included in this identifier-compatible comparison.

Only the **607** GSE273926 U genes inside the operational common universe are used as the GSE273926 significant set for the overlap calculation. The full set of 701 published Table S5 U entries must not be substituted for this 607-gene set in the calculation.

## Statistical Methods

Let:

- `N` = size of the operational common identifier universe.
- `K1` = number of significant GSE24177 gene identifiers inside that universe.
- `K2` = number of significant GSE273926 U gene identifiers inside that universe.
- `k` = number of shared significant gene identifiers.

For the current analysis:

- `N = 20,409`
- `K1 = 192`
- `K2 = 607`
- `k = 52`

### Expected Overlap

The expected overlap under the hypergeometric model is:

`K1 * K2 / N`

### Fold Enrichment

Fold enrichment is:

`observed overlap / expected overlap`

### Overlap Significance

The hypergeometric test uses the upper-tail probability of observing at least `k` overlapping genes under the specified universe and set sizes.

The overlap Fisher exact test uses a two-sided alternative on the corresponding overlap contingency table.

### Directional Concordance

Directional concordance is evaluated among the 52 genes significant in both studies. The 2 × 2 table is arranged as follows:

|  | GSE273926 up | GSE273926 down |
|---|---:|---:|
| GSE24177 up | up/up | up/down |
| GSE24177 down | down/up | down/down |

A two-sided Fisher exact test is applied to this directional table. Genes with an exact zero `logFC` in either study are classified as unresolved and are excluded from the 2 × 2 direction test. They must remain explicitly reported rather than being silently assigned to the upregulated or downregulated category.

The same-direction percentage is calculated using all shared significant genes as the denominator:

`same-direction shared genes / all shared significant genes * 100`

For the current results, there are no unresolved directions among the 52 shared genes.

## Current Statistical Results

| Statistic | Result |
|---|---:|
| Expected overlap | 5.710422 |
| Observed overlap | 52 |
| Fold enrichment | 9.106157 |
| Hypergeometric p-value | 3.373684e-35 |
| Overlap Fisher odds ratio | 13.15861 |
| Overlap Fisher p-value | 3.373684e-35 |
| Up/up | 29 |
| Up/down | 2 |
| Down/up | 5 |
| Down/down | 16 |
| Direction Fisher odds ratio | 46.4 |
| Direction Fisher p-value | 2.261238e-07 |
| Same-direction percentage | 86.538462% |

The 52 shared significant genes comprise:

- 29 genes upregulated in both studies.
- 16 genes downregulated in both studies.
- 7 genes with opposite differential-expression directions.
- 0 genes with unresolved direction.

The p-values are conditional on the operational identifier universe, the selected significance thresholds, and the published GSE273926 DEG list. They are not proof of biological causality, do not establish that the operational universe is the complete shared testing universe, and are not results of a formal cross-study meta-analysis.

## Functional Enrichment: Gene Ontology Biological Process

Downstream functional enrichment is performed on three gene sets derived from the cross-study comparison:

- **Conserved drought signature:** 45 genes with the same differential-expression direction in both studies.
- **Shared upregulated genes:** 29 genes upregulated in both studies.
- **Shared downregulated genes:** 16 genes downregulated in both studies.

The enrichment workflow uses g:Profiler for *Arabidopsis thaliana* and focuses on Gene Ontology Biological Process (GO:BP) terms. The configured adjusted p-value threshold is 0.05, and the configured background option is `custom_annotated`.

These enrichment results are exploratory functional summaries of the selected gene sets. They do not establish that an enriched process causes drought tolerance, nor that every gene assigned to a term has an identical biological role.

### Gene-to-Term Membership Extraction

The g:Profiler response contains gene-level membership information. The extraction workflow reconstructs the relationship between each significant GO:BP term and its intersecting query genes, preserving the adjusted p-value and available gene identifiers.

The reconstructed membership table contains 358 rows. Its consistency is checked against the saved source enrichment responses and existing output:

| Validation | Count |
|---|---:|
| Expected rows | 358 |
| Existing rows | 358 |
| Missing rows | 0 |
| Extra rows | 0 |
| Rows with changed adjusted p-values | 0 |

The validated membership table is used as an input to the gene-term network visualization.

### Figure 2: GO:BP Enrichment and Gene-Term Network

Figure 2 combines enrichment summaries and gene-to-term membership information.

The enrichment panels show:

- **Panel A:** GO:BP enrichment results for the conserved drought signature.
- **Panel B:** GO:BP enrichment results for the shared upregulated gene set.
- **Panel C:** GO:BP enrichment results for the shared downregulated gene set.

The conserved and shared downregulated panels display up to 10 selected terms each. The shared upregulated panel displays all 5 significant terms identified for that set. Dot size represents the number of query genes intersecting each GO term.

The network panel displays selected GO:BP terms and their associated genes:

- 12 GO:BP terms.
- 27 genes.
- 80 gene-term edges.

Network representation:

- Square nodes represent GO terms.
- GO-term node size reflects the adjusted-p-value significance scale (`-log10` adjusted p-value).
- Circular nodes represent genes.
- Gene-node size reflects connectivity (degree), or the number of selected terms connected to that gene.
- Orange gene nodes highlight genes with degree greater than or equal to 8.
- Edges represent gene membership in a GO term. They are not gene-gene interactions and do not demonstrate direct molecular interactions.

The network summary identifies `AT1G08830`, `AT2G28190`, and `AT4G25100` among the highly connected genes in the selected network. High connectivity indicates repeated membership across the displayed enriched terms. It should not by itself be interpreted as evidence that a gene is a master regulator or causal hub.

The current enrichment summary is:

| Gene set | Input genes | Significant GO:BP terms | Terms displayed |
|---|---:|---:|---:|
| Conserved drought signature | 45 | 52 | 10 |
| Shared upregulated | 29 | 5 | 5 |
| Shared downregulated | 16 | 50 | 10 |

Figure 2 files:

- `results/cross_study/GO_enrichment/figures/figure2_go_bp_enrichment_gene_term_network.png`
- `results/cross_study/GO_enrichment/figures/figure2_go_bp_enrichment_gene_term_network.svg`

The PNG is suitable for viewing and sharing. The SVG preserves vector graphics for further editing and publication-oriented figure preparation.

### Exploratory Figure 1: ROS and Metal-Homeostasis Expression Patterns

The project also generates an exploratory cross-study visualization of selected ROS- and metal-homeostasis-related candidate genes:

- `src/plot_copper_ros_drought_figure.py`
- `results/cross_study/GO_enrichment/figures/figure1_copper_ros_drought_signature.png`
- `results/cross_study/GO_enrichment/figures/figure1_copper_ros_drought_signature.svg`

This figure summarizes selected expression patterns. It is exploratory and does not demonstrate altered ROS concentrations, copper deficiency, enzyme activity, or causal regulatory mechanisms.

### Reproducibility and Validation

The GO membership extraction script supports a dry-run mode and an explicit write mode. Figure 2 generation has dedicated unit tests.

Run membership extraction in dry-run mode:

```powershell
python .\src\extract_go_term_membership.py
```

Write the validated membership output after reviewing the comparison:

```powershell
python .\src\extract_go_term_membership.py --write
```

Generate Figure 2 from the saved enrichment and membership outputs:

```powershell
python .\src\plot_go_bp_figure.py
```

Run the membership extraction tests:

```powershell
python -m unittest discover -s tests -p "test_extract_go_term_membership.py" -v
```

Run the Figure 2 plotting tests:

```powershell
python -m unittest discover -s tests -p "test_plot_go_bp_figure.py" -v
```

The membership extraction tests validate source parsing, gene-to-term relationships, and output consistency. The plotting tests validate input loading and figure-generation behavior. These tests do not replace biological validation of the enrichment findings.

Retrieving fresh enrichment results from g:Profiler requires network access. Membership extraction and figure generation can use the saved enrichment responses and tables; they do not require a new g:Profiler request when those source outputs are already available.

## Generated Cross-Study Outputs

The primary cross-study comparison outputs are saved under:

`results/cross_study/`

| File | Purpose |
|---|---|
| `common_tested_gene_universe.csv` | Operational common identifier universe; not a confirmed complete shared tested-gene universe |
| `cross_study_overlap_summary.csv` | Overlap counts and directional summary |
| `cross_study_statistical_validation.csv` | Overlap and direction statistics |
| `significant_drought_genes_shared.csv` | All 52 shared significant genes |
| `conserved_drought_signature_45_genes.csv` | 45 same-direction shared genes |
| `shared_upregulated_drought_genes_29.csv` | 29 genes upregulated in both studies |
| `shared_downregulated_drought_genes_16.csv` | 16 genes downregulated in both studies |
| `discordant_drought_genes_7.csv` | 7 genes with opposite directions |

GO enrichment outputs, response files, and gene-to-term membership data are saved under:

`results/cross_study/GO_enrichment/`

The PNG and SVG figure files are stored in its `figures/` subdirectory. Other downstream analyses, including the SPL7 candidate analysis, are documented separately so that this document remains focused on the cross-study comparison and its GO enrichment outputs.

## Running the Cross-Study Analysis

Run commands from the repository root.

### Dry Run (Default)

```powershell
python .\src\cross_study_analysis.py
```

The default execution reconstructs the outputs and compares them with saved CSV files. It does not intentionally write or overwrite result files.

### Write Mode

```powershell
python .\src\cross_study_analysis.py --write
```

Write mode proceeds only when the existing output files match the reconstructed results. If unexpected differences are detected, execution stops rather than silently overwriting the saved outputs.

Preserve existing results. Review any mismatch before attempting to write regenerated outputs.

## Testing

Run only the cross-study unit tests:

```powershell
python -m unittest discover -s tests -p "test_cross_study_analysis.py" -v
```

Run the complete project test suite:

```powershell
python -m unittest discover -s tests -v
```

The cross-study analysis currently has **17 dedicated unit tests**. The latest verified full project run completed with **184 tests passing on November 18, 2026**. The complete suite also covers data loading, GSE273926 preparation and exploratory analysis, supplementary-table extraction, Log2FC validation, GO membership extraction, figure generation, ROS/metal and copper-homeostasis outputs, and SPL7 analysis.

The tests use small synthetic datasets where appropriate and do not require network access or fresh GEO downloads.

## Dependencies

The cross-study analysis directly uses NumPy, pandas, and SciPy. SciPy is pinned in `requirements.txt` because the workflow uses:

- `scipy.stats.hypergeom`
- `scipy.stats.fisher_exact`

The downstream enrichment and visualization workflows have their own dependencies and external-service requirements. Fresh g:Profiler requests require network access. Membership extraction and figure generation can operate on saved enrichment outputs.

## Scientific Limitations

- GSE24177 and GSE273926 use different transcriptomics technologies and experimental designs. The current comparison uses the GSE24177 Day 1 moderate-drought contrast and the published GSE273926 undigested (U) comparison.
- GSE273926 U differential-expression results are taken from published Table S5. The project does not use normalized expression values to rerun DESeq2.
- The published Table S5 is a selected DEG list, not a complete table of all tested genes.
- The operational common identifier universe requires further validation against the complete tested-gene sets from both studies.
- Overlap statistics are conditional on the operational universe and the selected published DEG list.
- GO enrichment depends on the selected gene sets, annotation coverage, and configured background.
- The gene-term network represents annotation membership, not physical or regulatory gene-gene interactions.
- Shared differential expression, statistical enrichment, and expression patterns do not establish causal mechanisms.
- The analysis is a cross-study comparison, not a formal effect-size meta-analysis.
- Additional independent datasets, comparable effect-size information, and sensitivity analyses are needed before making broad claims about *Arabidopsis thaliana* drought responses.
