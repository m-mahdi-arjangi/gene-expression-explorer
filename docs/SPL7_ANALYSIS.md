# SPL7 and Regulatory-Gene Candidate Analysis

## Purpose and scope

This workflow reconstructs the project's historical exploratory analysis of the Arabidopsis SPL7 gene (`AT5G18830`) and a manually curated 15-gene regulatory candidate panel. It combines GSE24177 annotated Limma results, GSE273926 normalized expression for the six primary undigested-leaf samples, and the published GSE273926 Table S5 U results.

The analysis is descriptive and intended to make the recovered historical workflow reproducible. It does not establish causal regulation, experimentally validated SPL7 activity, or statistically significant differential expression from the GSE273926 normalized-expression matrix.

## Curated candidate panel

The panel is manually curated; it is not the output of an automated gene-discovery algorithm.

| Gene ID | Symbol |
|---|---|
| `AT5G18830` | SPL7 |
| `AT5G11260` | HY5 |
| `AT1G71200` | CITF1 |
| `AT4G28790` | bHLH23 |
| `AT5G59030` | COPT1 |
| `AT3G46900` | COPT2 |
| `AT2G26975` | COPT6 |
| `AT5G23980` | FRO4 |
| `AT5G23990` | FRO5 |
| `AT1G08830` | CSD1 |
| `AT2G28190` | CSD2 |
| `AT1G12520` | CCS1 |
| `AT4G25100` | FSD1 |
| `AT3G56240` | CCH |
| `AT5G24380` | YSL2 |

## Input data

### GSE24177 annotated Limma results

- File: `results/limma_early_drought_annotated.csv`
- Gene mapping field: `gene_id`
- Additional retained fields include `probe_id`, `logFC`, `P.Value`, `adj.P.Val`, `gene_description`, and `regulation`.
- Candidate-gene records are indexed by gene ID. Duplicate records for a candidate gene are rejected rather than silently selecting or averaging a record.
- Candidate genes absent from the Limma table remain in the output with missing numeric statistics and a `not_found` regulation label.

### GSE273926 normalized expression

- File: `data/processed/GSE273926/GSE273926_normalized_counts_undigested.csv`
- The matrix contains six primary undigested-leaf samples.
- Control samples: `GSM8439682`, `GSM8439683`, `GSM8439684`.
- Mild-drought samples: `GSM8439685`, `GSM8439686`, `GSM8439687`.
- Values are retained as labeled in the source supplementary workbook. They are normalized expression values, not raw counts for a new DESeq2 analysis.

For each candidate, the script calculates the arithmetic mean across the three control samples and the three mild-drought samples. It also calculates the descriptive ratio:

`mild_drought_mean / control_mean`

This ratio is not a log2 fold change and is not a statistical test. If the control mean is not positive, the ratio is undefined (`NaN`). Candidate gene IDs must be present exactly once in the expression matrix; missing or duplicate candidate IDs, non-numeric values, non-finite values, and negative expression values are rejected.

### Published GSE273926 Table S5 U

- File: `results/GSE273926/article_reference/article_table_s5_U.csv`
- Gene identifier field: `Gene`
- Retained statistics include `baseMean`, `Log2-FC`, and `P (adj.)`.
- Duplicate records for a candidate gene are rejected.
- Candidate genes absent from Table S5 U remain in the panel with missing published statistics and a false published-DEG-list membership flag.

The published `Log2-FC` is retained as a distinct statistic. It is not replaced by, or conflated with, the descriptive drought/control expression ratio calculated from the six normalized-expression samples.

## Analysis implementation

- Standalone script: `src/analyze_spl7.py`
- Dedicated unit tests: `tests/test_analyze_spl7.py`
- The script reconstructs the 15-gene panel from the three saved input files.
- Required columns, candidate gene identifiers, duplicate candidate records, and expression/statistical values are validated.
- Missing candidate records in Limma and Table S5 U are represented explicitly rather than causing the candidate to be silently dropped.
- The reconstructed tables are compared with the historical copper-homeostasis regulon and sample-level outputs before any writing occurs.
- Default execution reconstructs and validates outputs without writing files. `--write` creates missing outputs. A mismatched existing output is protected; `--write --force` is required to overwrite it after differences have been reviewed.

## Outputs

The script writes these files under `results/GSE273926/SPL7/`:

1. `spl7_regulatory_candidate_panel.csv` — one row per curated candidate with GSE24177 Limma statistics, GSE273926 control and drought means, the descriptive expression ratio, published Table S5 U statistics, and published DEG-list membership.
2. `spl7_candidate_sample_expression.csv` — one row per curated candidate with the six GSE273926 sample-level expression values and available published Table S5 U statistics.

## Reconstructed SPL7 result

| Metric | Result |
|---|---:|
| Gene ID | `AT5G18830` |
| GSE24177 probe | `AT5G18830_at` |
| GSE24177 logFC | 0.29088 |
| GSE24177 P-value | 0.050159 |
| GSE24177 adjusted P-value | 0.278884 |
| GSE24177 regulation | Not significant |
| GSE273926 control mean | 1359.666667 |
| GSE273926 mild-drought mean | 1401.000000 |
| Descriptive drought/control ratio | 1.03040 |
| Present in published Table S5 U | No |

The six GSE273926 sample-level SPL7 values are:

| Sample | Condition | Normalized expression |
|---|---|---:|
| `GSM8439682` | Control | 1300 |
| `GSM8439683` | Control | 1407 |
| `GSM8439684` | Control | 1372 |
| `GSM8439685` | Mild drought | 1530 |
| `GSM8439686` | Mild drought | 1425 |
| `GSM8439687` | Mild drought | 1248 |

The descriptive means indicate a small increase in the mild-drought samples. The GSE24177 adjusted P-value is not statistically significant under conventional thresholds, and SPL7 is not listed in the published Table S5 U DEG table. Absence from that DEG list does not mean the gene is not expressed.

## Validation record

The standalone workflow was run against the saved project inputs. It reconstructed 15 candidates, found 11 candidates with GSE24177 Limma records, and found 8 candidates in published Table S5 U. Both reconstructed tables matched their historical counterparts exactly:

- `results/cross_study/GO_enrichment/copper_homeostasis_regulon_comparison.csv`
- `results/cross_study/GO_enrichment/copper_homeostasis_sample_level.csv`

The dedicated test module completed successfully: 8 tests passed. The output files were then generated with `python src/analyze_spl7.py --write` and inspected: both contain 15 unique candidate genes, and their SPL7 rows match the reconstructed focal result above.

The complete project test suite was subsequently executed successfully on November 18, 2026, with 184 tests passing, including 8 dedicated SPL7 tests and 11 GSE273926 exploratory-analysis tests.

## Reproduction commands

From the repository root:

```powershell
# Reconstruct in memory and validate existing historical outputs; do not write
python src\analyze_spl7.py

# Run the dedicated tests
python -m unittest discover -s tests -p "test_analyze_spl7.py" -v

# Create missing SPL7 output files
python src\analyze_spl7.py --write
```

Review any reported mismatch before considering `--write --force`. Do not use force merely to silence a mismatch.

## Limitations and interpretation

- The 15-gene panel is manually curated and hypothesis-driven.
- The two transcriptomic datasets differ in study design and measurement context; the outputs should not be treated as a formal meta-analysis.
- The GSE273926 values used here are normalized expression values, not raw counts for a new DESeq2 differential-expression analysis.
- The drought/control ratio is descriptive, not a log2 fold change, inferential statistic, or evidence of statistical significance.
- Presence or absence in published Table S5 U describes membership in that published DEG list only; it does not establish gene expression status.
- These results are exploratory. They do not establish SPL7 activity, causal regulatory relationships, or experimentally validated interactions.