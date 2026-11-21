"""Prepare the GSE273926 supplementary expression workbook.

The workbook is preserved as supplied. This script:
- extracts all 14 samples;
- maps source sample columns to GEO GSM accessions;
- records the FASTQ filenames and experimental metadata;
- creates a separate six-sample undigested matrix for the primary comparison.

Important: outputs retain the measurement values as labeled in the source
workbook. They are not treated as raw counts for DESeq2.

Project paths and analysis settings are loaded from
``config/project_config.json``. The public module-level constants are kept
for backwards compatibility with the existing unit tests, which patch some
of them during synthetic-workbook validation.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook

from project_config import (
    get_config_value,
    load_config,
    resolve_project_path,
)


# --------------------------------------------------
# Project configuration and paths
# --------------------------------------------------

CONFIG = load_config()
ROOT = Path(__file__).resolve().parent.parent

INPUT_FILE = resolve_project_path(
    CONFIG,
    "paths.gse273926.preparation_workbook",
)

ALL_SAMPLES_OUTPUT_FILE = resolve_project_path(
    CONFIG,
    "paths.gse273926.normalized_expression_all_samples",
)

PRIMARY_SAMPLES_OUTPUT_FILE = resolve_project_path(
    CONFIG,
    "paths.gse273926.normalized_expression_undigested",
)

SAMPLE_METADATA_OUTPUT_FILE = resolve_project_path(
    CONFIG,
    "paths.gse273926.sample_metadata",
)

# Preserve the existing directory constants for compatibility and clarity.
OUTPUT_DIR = ALL_SAMPLES_OUTPUT_FILE.parent
METADATA_DIR = SAMPLE_METADATA_OUTPUT_FILE.parent

# Keep output filenames separate so the existing output-directory structure
# remains explicit and easy to override in tests or future pipeline runners.
ALL_SAMPLES_OUTPUT_FILENAME = ALL_SAMPLES_OUTPUT_FILE.name
PRIMARY_SAMPLES_OUTPUT_FILENAME = PRIMARY_SAMPLES_OUTPUT_FILE.name
SAMPLE_METADATA_OUTPUT_FILENAME = SAMPLE_METADATA_OUTPUT_FILE.name

SHEET_NAME = get_config_value(
    CONFIG,
    "analysis.gse273926.preparation.sheet_name",
)

# Preserve the historical six-item tuple structure. Existing tests and helper
# functions rely on positions such as item[0] (source column) and item[3]
# (preparation type), so the JSON objects are converted into that structure.
SAMPLE_DEFINITIONS = [
    (
        item["source_column"],
        item["geo_sample_id"],
        item["condition"],
        item["preparation"],
        item["replicate"],
        item["experiment_round"],
    )
    for item in get_config_value(
        CONFIG,
        "analysis.gse273926.preparation.sample_definitions",
    )
]

VALID_EXPERIMENT_ROUNDS = set(
    get_config_value(
        CONFIG,
        "analysis.gse273926.preparation.valid_experiment_rounds",
    )
)

PRIMARY_COMPARISON_CONFIG = get_config_value(
    CONFIG,
    "analysis.gse273926.primary_comparison",
)
PRIMARY_PREPARATION = PRIMARY_COMPARISON_CONFIG["preparation"]
PRIMARY_CONTROL_CONDITION = PRIMARY_COMPARISON_CONFIG["control_condition"]
PRIMARY_DROUGHT_CONDITION = PRIMARY_COMPARISON_CONFIG["drought_condition"]
PRIMARY_CONTROL_SAMPLES = tuple(
    PRIMARY_COMPARISON_CONFIG["control_samples"]
)
PRIMARY_DROUGHT_SAMPLES = tuple(
    PRIMARY_COMPARISON_CONFIG["drought_samples"]
)


# --------------------------------------------------
# Workbook loading and validation
# --------------------------------------------------

def load_workbook_data():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Supplementary workbook not found: {INPUT_FILE}"
        )

    workbook = load_workbook(
        filename=INPUT_FILE,
        read_only=True,
        data_only=True,
    )

    try:
        if SHEET_NAME not in workbook.sheetnames:
            raise ValueError(
                f"Expected sheet '{SHEET_NAME}' was not found. "
                f"Available sheets: {workbook.sheetnames}"
            )

        sheet = workbook[SHEET_NAME]

        header = next(
            sheet.iter_rows(
                min_row=1,
                max_row=1,
                values_only=True,
            )
        )

        header = list(header)

        expected_source_columns = [
            item[0] for item in SAMPLE_DEFINITIONS
        ]

        if header[0] != "Gene":
            raise ValueError(
                f"Expected first column 'Gene', found: {header[0]}"
            )

        if header[1:] != expected_source_columns:
            raise ValueError(
                "Workbook sample columns do not match the expected "
                "sample mapping.\n"
                f"Found: {header[1:]}\n"
                f"Expected: {expected_source_columns}"
            )

        # The last row contains FASTQ filenames, not gene measurements.
        last_row = list(
            next(
                sheet.iter_rows(
                    min_row=sheet.max_row,
                    max_row=sheet.max_row,
                    values_only=True,
                )
            )
        )

        if last_row[0] != "Geneid":
            raise ValueError(
                "The last workbook row does not contain the expected "
                "'Geneid' FASTQ metadata marker."
            )

        fastq_by_column = {
            source_column: fastq_file
            for source_column, fastq_file in zip(
                header[1:],
                last_row[1:],
            )
        }

        if any(
            not isinstance(filename, str)
            or not filename.strip()
            for filename in fastq_by_column.values()
        ):
            raise ValueError(
                "One or more FASTQ filenames are missing."
            )

        # Exclude the first header row and the final FASTQ metadata row.
        data_rows = list(
            sheet.iter_rows(
                min_row=2,
                max_row=sheet.max_row - 1,
                values_only=True,
            )
        )

    finally:
        workbook.close()

    if not data_rows:
        raise ValueError("No gene expression rows were found.")

    if any(len(row) != len(header) for row in data_rows):
        raise ValueError(
            "At least one data row has an unexpected number of columns."
        )

    expression = pd.DataFrame(
        data_rows,
        columns=header,
    )

    return expression, fastq_by_column


# --------------------------------------------------
# Expression matrix validation
# --------------------------------------------------

def validate_expression(expression):
    gene_ids = expression["Gene"].astype("string").str.strip()

    if gene_ids.isna().any() or gene_ids.eq("").any():
        raise ValueError("Missing or empty gene identifiers found.")

    duplicate_count = int(gene_ids.duplicated().sum())

    if duplicate_count:
        raise ValueError(
            f"Found {duplicate_count} duplicate gene identifiers."
        )

    source_columns = [
        item[0] for item in SAMPLE_DEFINITIONS
    ]

    numeric_data = expression[source_columns].apply(
        pd.to_numeric,
        errors="coerce",
    )

    if numeric_data.isna().any().any():
        raise ValueError(
            "Missing or non-numeric expression values were found."
        )

    values = numeric_data.to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValueError(
            "Infinite or non-finite expression values were found."
        )

    if (values < 0).any():
        raise ValueError(
            "Negative expression values were found."
        )

    return gene_ids, numeric_data


# --------------------------------------------------
# Create sample metadata
# --------------------------------------------------

def create_metadata(fastq_by_column):
    records = []

    for (
        source_column,
        sample_id,
        condition,
        preparation,
        replicate,
        experiment_round,
    ) in SAMPLE_DEFINITIONS:

        if experiment_round not in VALID_EXPERIMENT_ROUNDS:
            raise ValueError(
                f"Invalid experiment round for {sample_id}: "
                f"{experiment_round}"
            )

        fastq_filename = fastq_by_column[source_column]

        records.append(
            {
                "sample_id": sample_id,
                "source_column": source_column,
                "condition": condition,
                "preparation": preparation,
                "replicate": replicate,
                "fastq_filename": fastq_filename,
                "selected_for_primary_comparison": (
                    preparation == PRIMARY_PREPARATION
                ),
                "organism": "Arabidopsis thaliana",
                "geo_series": "GSE273926",
                "measurement_type": (
                    "normalized_counts_as_labeled_in_source_workbook"
                ),
                "experiment_round": experiment_round,
            }
        )

    metadata = pd.DataFrame(records)

    if metadata["sample_id"].duplicated().any():
        raise ValueError("Duplicate GEO sample IDs in metadata.")

    if metadata["fastq_filename"].duplicated().any():
        raise ValueError("Duplicate FASTQ filenames in metadata.")

    return metadata


def get_primary_sample_ids(metadata):
    """Return configured primary samples in control-then-drought order.

    Validate that the configured sample lists agree with the sample metadata
    before they are used to select columns from the expression matrix.
    """
    configured_control = list(PRIMARY_CONTROL_SAMPLES)
    configured_drought = list(PRIMARY_DROUGHT_SAMPLES)
    configured_samples = configured_control + configured_drought

    if len(configured_samples) != len(set(configured_samples)):
        raise ValueError(
            "Configured primary comparison contains duplicate sample IDs."
        )

    selected_metadata = metadata.loc[
        metadata["selected_for_primary_comparison"]
    ].copy()

    selected_ids = selected_metadata["sample_id"].tolist()

    if set(selected_ids) != set(configured_samples):
        raise ValueError(
            "Configured primary sample IDs do not match the samples "
            "selected by the preparation metadata. "
            f"Metadata: {selected_ids}; configuration: {configured_samples}"
        )

    metadata_by_id = metadata.set_index("sample_id")

    for sample_id in configured_control:
        row = metadata_by_id.loc[sample_id]
        if (
            row["condition"] != PRIMARY_CONTROL_CONDITION
            or row["preparation"] != PRIMARY_PREPARATION
        ):
            raise ValueError(
                f"Configured primary control sample has inconsistent "
                f"metadata: {sample_id}"
            )

    for sample_id in configured_drought:
        row = metadata_by_id.loc[sample_id]
        if (
            row["condition"] != PRIMARY_DROUGHT_CONDITION
            or row["preparation"] != PRIMARY_PREPARATION
        ):
            raise ValueError(
                f"Configured primary drought sample has inconsistent "
                f"metadata: {sample_id}"
            )

    # Configuration explicitly defines group order; the current ordering
    # matches the historical three-control then three-drought output.
    return configured_samples


# --------------------------------------------------
# Save outputs
# --------------------------------------------------

def main():
    print("=== GSE273926 Data Preparation ===")

    print("\nLoading supplementary Excel workbook...")

    expression, fastq_by_column = load_workbook_data()

    print(f"Genes found: {len(expression):,}")
    print(f"Samples found: {len(SAMPLE_DEFINITIONS)}")

    gene_ids, numeric_data = validate_expression(expression)

    metadata = create_metadata(fastq_by_column)

    # Rename source columns to their official GEO accessions.
    source_to_geo = {
        source_column: sample_id
        for source_column, sample_id, *_ in SAMPLE_DEFINITIONS
    }

    all_samples = numeric_data.rename(
        columns=source_to_geo
    )

    all_samples.insert(
        0,
        "gene_id",
        gene_ids.to_numpy(),
    )

    # Select the configured primary samples after validating their metadata.
    primary_sample_ids = get_primary_sample_ids(metadata)

    primary_samples = all_samples[
        ["gene_id"] + primary_sample_ids
    ].copy()

    # Output directories
    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    METADATA_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    # Output files are resolved from the central project configuration.
    all_output = OUTPUT_DIR / ALL_SAMPLES_OUTPUT_FILENAME
    primary_output = OUTPUT_DIR / PRIMARY_SAMPLES_OUTPUT_FILENAME
    metadata_output = METADATA_DIR / SAMPLE_METADATA_OUTPUT_FILENAME

    all_samples.to_csv(
        all_output,
        index=False,
    )

    primary_samples.to_csv(
        primary_output,
        index=False,
    )

    metadata.to_csv(
        metadata_output,
        index=False,
    )

    # Summary
    print("\n=== Validation Summary ===")
    print(f"Unique gene IDs: {gene_ids.nunique():,}")
    print("Duplicate gene IDs: 0")
    print("Missing expression values: 0")
    print("Non-finite expression values: 0")
    print("Negative expression values: 0")

    print("\nSamples per condition and preparation:")
    print(
        metadata.groupby(
            ["preparation", "condition"]
        ).size().to_string()
    )

    print("\nSamples per independent experiment:")
    print(
        metadata["experiment_round"]
        .value_counts()
        .sort_index()
        .to_string()
    )

    print("\nPrimary comparison:")
    print(f"Control samples: {len(PRIMARY_CONTROL_SAMPLES)}")
    print(f"Mild drought samples: {len(PRIMARY_DROUGHT_SAMPLES)}")
    print(f"Preparation: {PRIMARY_PREPARATION}")

    print("\nSaved files:")
    print(all_output)
    print(primary_output)
    print(metadata_output)

    print("\nData preparation completed successfully.")


if __name__ == "__main__":
    main()
