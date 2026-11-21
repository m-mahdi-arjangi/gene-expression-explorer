# Data Directory

This directory contains the source, processed, supplementary, and metadata files used by **Gene Expression Explorer**.

The project currently integrates two publicly available *Arabidopsis thaliana* drought-stress transcriptomics studies:

1. **GSE24177** — microarray expression data and platform annotation.
2. **GSE273926** — bulk RNA-seq study data represented in the project by published supplementary expression data, study metadata, and published reference results.

The studies have different experimental designs and data-generation workflows. Their inputs are therefore documented separately. The presence of SRA metadata does not mean that the corresponding raw sequencing reads are stored in this repository.

## 1. Data Sources

### GSE24177 — Microarray

- **Organism:** *Arabidopsis thaliana*
- **GEO accession:** [GSE24177](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE24177)
- **Platform:** [GPL10948](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10948)
- **Technology:** Microarray
- **Samples in the study:** 12

The dataset contains control and drought-stress samples collected at multiple stages, including Day 1, Day 10, and the wilting stage. The project's initial differential-expression comparison focuses on moderate drought versus control at Day 1.

### GSE273926 — Bulk RNA-seq

- **Organism:** *Arabidopsis thaliana*
- **GEO accession:** [GSE273926](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273926)
- **Technology:** Bulk RNA sequencing
- **Samples represented in the project:** 14
- **Primary analysis subset:** 6 undigested leaf samples (3 control and 3 mild drought)

The primary cross-study comparison uses the six undigested leaf samples. The project also preserves metadata for the broader 14-sample study.

**Important:** GSE273926 is a bulk RNA-seq dataset. The associated single-cell dataset is deposited separately as [GSE273033](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273033). The current project data directory does not contain raw FASTQ reads for GSE273926.

## 2. Directory Structure

The following tree reflects the data files and folders currently present in the project structure. The `raw/GSE273926/` directory is currently empty; it is shown because the directory exists locally, not because raw sequencing files are available there.

```text
data/
|-- metadata/
|   |-- GSE273926_all_RunInfo.csv
|   |-- GSE273926_GEO_SRA_mapping.csv
|   |-- GSE273926_leaf_transcriptome_membership.csv
|   |-- GSE273926_sample_metadata.csv
|   |-- GSE273926_selected_RunInfo.csv
|   |-- GSE273926_selected_undigested_RunInfo.csv
|   |-- GSE273926_sra_records.xml
|   |-- GSE273926_sra_search.json
|   |-- PMC11982798_s3_listing.xml
|   `-- sample_metadata.csv
|-- processed/
|   |-- GSE273926/
|   |   |-- GSE273926_normalized_counts_all_samples.csv
|   |   `-- GSE273926_normalized_counts_undigested.csv
|   `-- GSE24177_expression.csv
|-- raw/
|   |-- GSE273926/  (currently empty; no FASTQ files stored)
|   |-- GPL10948_family.soft.gz
|   `-- GSE24177_series_matrix.txt.gz
|-- supplementary/
|   `-- GSE273926/
|       |-- GSE273926_TenorioBerrio_2024_processed.xlsx
|       |-- NPH-246-840-s001.xlsx
|       `-- NPH-246-840-s010.xlsx
`-- README.md
```

## 3. Raw GEO Source Files

The `raw/` directory contains the original compressed GEO source files currently used by the GSE24177 workflow:

- `GSE24177_series_matrix.txt.gz` — GEO series matrix containing processed microarray expression measurements and sample-related information.
- `GPL10948_family.soft.gz` — GEO platform annotation containing probe and gene annotation information.

The GSE24177 series matrix contains processed expression measurements. It should not be described as raw instrument-level microarray data.

The `raw/GSE273926/` directory is currently empty. The project does not store or process local GSE273926 FASTQ files at this stage. Files such as `GSE273926_all_RunInfo.csv`, `GSE273926_GEO_SRA_mapping.csv`, `GSE273926_sra_records.xml`, and `GSE273926_sra_search.json` are metadata or mapping records; they are not sequencing-read files.

## 4. Processed Expression Data

### GSE24177

File:

```text
data/processed/GSE24177_expression.csv
```

This expression matrix is generated from the GSE24177 GEO series matrix.

- Rows represent microarray probe identifiers.
- Columns represent GEO sample identifiers.
- Values represent the processed expression measurements supplied in the GEO series matrix.

The matrix is used for exploratory analysis, quality assessment, and downstream differential-expression analysis. The Limma analysis is performed by the R workflow using the prepared expression data and the project's sample design.

### GSE273926

Two processed expression matrices are available.

**All samples:**

```text
data/processed/GSE273926/GSE273926_normalized_counts_all_samples.csv
```

This file contains 32,833 gene entries across 14 samples.

**Undigested leaf subset:**

```text
data/processed/GSE273926/GSE273926_normalized_counts_undigested.csv
```

This file contains the six undigested leaf samples selected for the primary comparison: three controls and three mild-drought samples.

Both matrices contain gene-level expression values. Rows represent gene identifiers, and columns represent sample identifiers. The project preserves the source workbook's measurement values as labeled; the filenames should not be taken as evidence that the values are raw sequencing counts.

**Analysis limitation:** These are published, processed expression values, not raw count data. The project does not use these matrices as input to rerun DESeq2 or another count-based differential-expression analysis. Published Table S5 differential-expression results are retained as published reference results.

## 5. Sample and Study Metadata

The `metadata/` directory contains supporting files used to identify samples, track GEO/SRA relationships, and document study membership.

| File | Role |
|---|---|
| `sample_metadata.csv` | GSE24177 sample metadata |
| `GSE273926_sample_metadata.csv` | GSE273926 sample metadata and experimental-group information |
| `GSE273926_all_RunInfo.csv` | SRA RunInfo records associated with the study |
| `GSE273926_selected_RunInfo.csv` | Selected SRA RunInfo records |
| `GSE273926_selected_undigested_RunInfo.csv` | SRA RunInfo records associated with the selected undigested samples |
| `GSE273926_GEO_SRA_mapping.csv` | GEO sample-to-SRA sample/run mapping |
| `GSE273926_leaf_transcriptome_membership.csv` | Leaf-transcriptome membership information |
| `GSE273926_sra_records.xml` | Retrieved SRA record metadata |
| `GSE273926_sra_search.json` | SRA search results and associated metadata |
| `PMC11982798_s3_listing.xml` | Supplementary-file listing metadata associated with the publication |

These files support sample identification, experimental-group assignment, provenance tracking, and reproducibility. They do not contain the raw sequencing reads themselves.

For GSE273926, the distinction between all 14 study samples and the six undigested leaf samples is important. The primary cross-study comparison uses only the latter subset.

## 6. Supplementary Data

The `supplementary/GSE273926/` directory contains published supplementary workbooks associated with the GSE273926 study:

- `GSE273926_TenorioBerrio_2024_processed.xlsx`
- `NPH-246-840-s001.xlsx`
- `NPH-246-840-s010.xlsx`

These workbooks provide processed expression data and supplementary study information used by the GSE273926 preparation and validation workflows. The preparation script preserves the measurement values as labeled in the source workbook and records the associated sample metadata.

Extracted and prepared reference tables are stored separately under:

```text
results/GSE273926/article_reference/
```

The published Table S5 results are used as reference differential-expression results. They are not equivalent to a complete matrix of all genes tested in the original statistical analysis and must not be treated as the complete DESeq2 testing universe.

## 7. Data Processing and Validation

### GSE24177

Prepare the GEO expression matrix using:

```bash
python src/geo_data_loader.py
```

Validate dataset consistency and sample metadata using:

```bash
python src/validate_geo_dataset.py
```

The resulting expression matrix is used in downstream exploratory analysis and differential-expression analysis. The initial Limma comparison is moderate drought versus control at Day 1.

### GSE273926

Prepare the GSE273926 expression matrices and sample metadata using:

```bash
python src/prepare_gse273926.py
```

The preparation workflow uses the available published supplementary expression data and study metadata. It prepares the matrix for all 14 samples and a separate six-sample undigested subset. The source workbook is preserved; the workflow does not convert these processed values into raw counts.

Exploratory quality-control analysis is performed using:

```bash
python src/exploratory_analysis_gse273926.py
```

This workflow generates descriptive quality-control summaries, PCA coordinates and group summaries, and sample-level visualizations. These exploratory outputs do not replace formal differential-expression analysis.

The project preserves the distinction between:

- All 14 samples represented in the study data.
- The six undigested leaf samples selected for the primary comparison.
- Published supplementary differential-expression results.

Published reference results are used as published; they are not presented as results independently recalculated from raw sequencing reads.

## 8. Data Provenance and Reproducibility

The project uses publicly available data from NCBI GEO, SRA-related metadata records, and published supplementary materials associated with GSE273926. The provenance of analysis inputs is recorded through source files, metadata, preparation scripts, and generated results.

When interpreting the outputs, maintain the following distinctions:

- GSE24177 provides GEO series-matrix expression measurements and platform annotations.
- GSE273926 is represented in the current workflow by published supplementary expression values, study metadata, and published reference results.
- The primary GSE273926 cross-study comparison uses the six undigested leaf samples.
- SRA RunInfo, XML, JSON, and GEO-to-SRA mapping files are metadata records, not raw FASTQ files.
- Published differential-expression tables are reference results, not a substitute for raw sequencing data or the complete tested-gene result set.
- The GSE273926 normalized/processed expression matrices must not be treated as raw counts for a new DESeq2 analysis.
- The GSE273926 expression values are suitable for the documented descriptive and reconstruction workflows only within the assumptions stated by those workflows.

These distinctions are essential for reproducibility and for avoiding unsupported conclusions when comparing studies that use different technologies and experimental designs.
