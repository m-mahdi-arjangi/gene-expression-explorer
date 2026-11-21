"""Exploratory analysis of GSE273926 undigested leaf samples.

Uses the supplementary normalized expression values for descriptive
visualization only. It does not perform differential expression testing.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA


# --------------------------------------------------
# Project paths and configuration
# --------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent

EXPRESSION_FILE = (
    ROOT
    / "data"
    / "processed"
    / "GSE273926"
    / "GSE273926_normalized_counts_undigested.csv"
)

METADATA_FILE = (
    ROOT
    / "data"
    / "metadata"
    / "GSE273926_sample_metadata.csv"
)

OUTPUT_DIR = ROOT / "results" / "GSE273926"
FIGURES_DIR = OUTPUT_DIR / "figures"

N_TOP_PCA_GENES = 1000
N_HEATMAP_GENES = 50

VALID_CONDITIONS = {
    "control",
    "mild_drought",
}

VALID_EXPERIMENT_ROUNDS = {
    "experiment_1",
    "experiment_2",
}

EXPECTED_PRIMARY_GROUP_SIZES = {
    "control": 3,
    "mild_drought": 3,
}

# Expected design among the six undigested samples selected for the primary
# comparison. Each condition has one biological replicate from experiment_1
# and two from experiment_2. These are independent study experiments, not
# asserted technical sequencing batches.
EXPECTED_PRIMARY_EXPERIMENT_DESIGN = {
    ("control", "experiment_1"): 1,
    ("control", "experiment_2"): 2,
    ("mild_drought", "experiment_1"): 1,
    ("mild_drought", "experiment_2"): 2,
}

REQUIRED_METADATA_COLUMNS = [
    "sample_id",
    "selected_for_primary_comparison",
    "condition",
    "replicate",
    "experiment_round",
]


# --------------------------------------------------
# Shared metadata validation helpers
# --------------------------------------------------

def _align_sample_metadata(sample_ids, metadata, required_columns, context):
    """Validate metadata and align its rows to an expression sample order."""

    missing_columns = [
        column
        for column in required_columns
        if column not in metadata.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing metadata columns for {context}: {missing_columns}"
        )

    if metadata.index.hasnans:
        raise ValueError(
            f"Missing sample IDs in metadata for {context}."
        )

    if metadata.index.duplicated().any():
        raise ValueError(
            f"Duplicate sample IDs in metadata for {context}."
        )

    if len(set(sample_ids)) != len(sample_ids):
        raise ValueError(
            f"Duplicate expression sample IDs for {context}."
        )

    if set(sample_ids) != set(metadata.index):
        raise ValueError(
            f"Expression columns do not match metadata samples for {context}."
        )

    aligned = metadata.loc[list(sample_ids)].copy()

    if aligned[required_columns].isna().any().any():
        raise ValueError(
            f"Missing required metadata values for {context}."
        )

    return aligned


def _validate_primary_comparison_metadata(metadata):
    """Validate the six-sample undigested design used by this analysis."""

    if metadata.empty:
        raise ValueError(
            "No samples are selected for the primary comparison."
        )

    if metadata["condition"].isna().any():
        raise ValueError("Missing condition values in selected metadata.")

    metadata["condition"] = (
        metadata["condition"].astype("string").str.strip()
    )

    unexpected_conditions = (
        set(metadata["condition"].dropna()) - VALID_CONDITIONS
    )

    if unexpected_conditions:
        raise ValueError(
            f"Unexpected condition values in selected metadata: "
            f"{sorted(unexpected_conditions)}"
        )

    if metadata["experiment_round"].isna().any():
        raise ValueError(
            "Missing experiment_round values in selected metadata."
        )

    metadata["experiment_round"] = (
        metadata["experiment_round"].astype("string").str.strip()
    )

    unexpected_rounds = (
        set(metadata["experiment_round"].dropna())
        - VALID_EXPERIMENT_ROUNDS
    )

    if unexpected_rounds:
        raise ValueError(
            "Unexpected experiment_round values in selected metadata: "
            f"{sorted(unexpected_rounds)}"
        )

    if metadata["replicate"].isna().any():
        raise ValueError("Missing replicate values in selected metadata.")

    replicate_values = pd.to_numeric(
        metadata["replicate"],
        errors="coerce",
    )

    if replicate_values.isna().any():
        raise ValueError(
            "Non-numeric replicate values in selected metadata."
        )

    replicate_array = replicate_values.to_numpy(dtype=float)

    if not np.isfinite(replicate_array).all():
        raise ValueError(
            "Non-finite replicate values in selected metadata."
        )

    if not np.equal(replicate_array, np.floor(replicate_array)).all():
        raise ValueError(
            "Replicate values must be integers in selected metadata."
        )

    metadata["replicate"] = replicate_values.astype(int)

    group_sizes = metadata["condition"].value_counts().to_dict()

    if group_sizes != EXPECTED_PRIMARY_GROUP_SIZES:
        raise ValueError(
            "Unexpected experimental group sizes: "
            f"{group_sizes}"
        )

    for condition in VALID_CONDITIONS:
        condition_replicates = metadata.loc[
            metadata["condition"] == condition,
            "replicate",
        ]

        if set(condition_replicates) != {1, 2, 3}:
            raise ValueError(
                f"Unexpected biological replicate labels for {condition}: "
                f"{sorted(set(condition_replicates))}"
            )

        if condition_replicates.duplicated().any():
            raise ValueError(
                f"Duplicate biological replicate labels for {condition}."
            )

    observed_design = pd.crosstab(
        metadata["condition"],
        metadata["experiment_round"],
    )

    expected_design = pd.DataFrame(
        0,
        index=sorted(VALID_CONDITIONS),
        columns=sorted(VALID_EXPERIMENT_ROUNDS),
        dtype=int,
    )

    for (condition, experiment_round), count in (
        EXPECTED_PRIMARY_EXPERIMENT_DESIGN.items()
    ):
        expected_design.loc[condition, experiment_round] = count

    observed_design = observed_design.reindex(
        index=expected_design.index,
        columns=expected_design.columns,
        fill_value=0,
    )

    if not observed_design.equals(expected_design):
        raise ValueError(
            "Unexpected condition-by-experiment design in selected "
            "metadata. Expected:\n"
            f"{expected_design}\nObserved:\n{observed_design}"
        )

    return metadata


# --------------------------------------------------
# Load and validate data
# --------------------------------------------------

def load_data():
    if not EXPRESSION_FILE.exists():
        raise FileNotFoundError(EXPRESSION_FILE)

    if not METADATA_FILE.exists():
        raise FileNotFoundError(METADATA_FILE)

    expression = pd.read_csv(
        EXPRESSION_FILE,
        index_col="gene_id",
    )

    metadata = pd.read_csv(
        METADATA_FILE,
    )

    if expression.index.isna().any():
        raise ValueError("Missing gene identifiers.")

    if expression.index.duplicated().any():
        raise ValueError("Duplicate gene identifiers.")

    missing_metadata_columns = [
        column
        for column in REQUIRED_METADATA_COLUMNS
        if column not in metadata.columns
    ]

    if missing_metadata_columns:
        raise ValueError(
            "Missing required sample metadata columns: "
            f"{missing_metadata_columns}"
        )

    sample_ids = metadata["sample_id"].astype("string").str.strip()

    if sample_ids.isna().any() or sample_ids.eq("").any():
        raise ValueError("Missing or empty sample IDs in metadata.")

    metadata["sample_id"] = sample_ids

    if metadata["sample_id"].duplicated().any():
        raise ValueError("Duplicate sample IDs in metadata.")

    selection = metadata["selected_for_primary_comparison"]

    if selection.isna().any():
        raise ValueError(
            "Missing selected_for_primary_comparison values in metadata."
        )

    if not selection.isin([True, False]).all():
        raise ValueError(
            "selected_for_primary_comparison must contain Boolean values."
        )

    metadata = metadata.loc[selection].copy()

    metadata = metadata.set_index("sample_id")

    metadata = _align_sample_metadata(
        expression.columns,
        metadata,
        ["condition", "replicate", "experiment_round"],
        "primary comparison",
    )

    metadata = _validate_primary_comparison_metadata(metadata)

    expression = expression.apply(
        pd.to_numeric,
        errors="coerce",
    )

    values = expression.to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValueError(
            "Missing or non-finite expression values."
        )

    if (values < 0).any():
        raise ValueError("Negative expression values found.")

    return expression, metadata


# --------------------------------------------------
# Expression distribution
# --------------------------------------------------

def plot_expression_distribution(log_expression):
    fig, ax = plt.subplots(figsize=(12, 6))

    ax.boxplot(
        [
            log_expression[sample].values
            for sample in log_expression.columns
        ],
        tick_labels=log_expression.columns,
        showfliers=False,
    )

    ax.set_title(
        "GSE273926 Expression Distribution Across Samples"
    )
    ax.set_xlabel("GEO Sample")
    ax.set_ylabel("log2(Normalized Expression + 1)")

    plt.xticks(rotation=45)
    fig.tight_layout()

    output = FIGURES_DIR / "expression_distribution.png"

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    print(f"Saved: {output}")


# --------------------------------------------------
# Sample correlation
# --------------------------------------------------

def plot_sample_correlation(log_expression):
    correlation = log_expression.corr(method="pearson")

    fig, ax = plt.subplots(figsize=(9, 7))

    image = ax.imshow(
        correlation.values,
        vmin=-1,
        vmax=1,
        aspect="auto",
    )

    labels = correlation.columns.tolist()

    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(
        labels,
        rotation=90,
        fontsize=8,
    )

    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(
        labels,
        fontsize=8,
    )

    ax.set_title("GSE273926 Sample Correlation")

    fig.colorbar(
        image,
        ax=ax,
        label="Pearson correlation",
    )

    fig.tight_layout()

    output = FIGURES_DIR / "sample_correlation.png"

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    print(f"Saved: {output}")

    return correlation


# --------------------------------------------------
# Principal Component Analysis
# --------------------------------------------------

def plot_pca(log_expression, metadata):
    required_columns = [
        "condition",
        "replicate",
        "experiment_round",
    ]

    if log_expression.columns.has_duplicates:
        raise ValueError("Duplicate expression sample IDs for PCA.")

    metadata = _align_sample_metadata(
        log_expression.columns,
        metadata,
        required_columns,
        "PCA",
    )

    if metadata[required_columns].isna().any().any():
        raise ValueError("Missing required metadata values for PCA.")

    metadata["condition"] = (
        metadata["condition"].astype("string").str.strip()
    )
    metadata["experiment_round"] = (
        metadata["experiment_round"].astype("string").str.strip()
    )

    unexpected_conditions = (
        set(metadata["condition"].dropna()) - VALID_CONDITIONS
    )

    if unexpected_conditions:
        raise ValueError(
            f"Unexpected condition values for PCA: "
            f"{sorted(unexpected_conditions)}"
        )

    unexpected_rounds = (
        set(metadata["experiment_round"].dropna())
        - VALID_EXPERIMENT_ROUNDS
    )

    if unexpected_rounds:
        raise ValueError(
            "Unexpected experiment_round values for PCA: "
            f"{sorted(unexpected_rounds)}"
        )

    replicate_values = pd.to_numeric(
        metadata["replicate"],
        errors="coerce",
    )

    if replicate_values.isna().any():
        raise ValueError("Non-numeric replicate values for PCA.")

    replicate_array = replicate_values.to_numpy(dtype=float)

    if (
        not np.isfinite(replicate_array).all()
        or not np.equal(replicate_array, np.floor(replicate_array)).all()
    ):
        raise ValueError("Replicate values must be finite integers for PCA.")

    metadata["replicate"] = replicate_values.astype(int)

    if log_expression.shape[0] < 2 or log_expression.shape[1] < 2:
        raise ValueError(
            "PCA requires at least two genes and two samples."
        )

    expression_values = log_expression.to_numpy(dtype=float)

    if not np.isfinite(expression_values).all():
        raise ValueError("PCA input contains missing or non-finite values.")

    gene_variances = log_expression.var(axis=1)

    selected_genes = gene_variances.nlargest(
        min(N_TOP_PCA_GENES, len(gene_variances))
    ).index

    if len(selected_genes) < 2:
        raise ValueError(
            "PCA requires at least two genes with available variance values."
        )

    selected = log_expression.loc[selected_genes]

    # Samples are observations; genes are features.
    X = selected.T.to_numpy()

    pca = PCA(
        n_components=2,
        svd_solver="full",
    )
    coordinates = pca.fit_transform(X)

    pca_df = pd.DataFrame(
        coordinates,
        index=selected.columns,
        columns=["PC1", "PC2"],
    )

    # Include experimental round in PCA metadata.
    pca_df = pca_df.join(
        metadata[
            ["condition", "replicate", "experiment_round"]
        ]
    )

    if pca_df[
        ["condition", "replicate", "experiment_round"]
    ].isna().any().any():
        raise ValueError(
            "PCA coordinates could not be matched to complete sample metadata."
        )

    # Save PCA coordinates for reproducibility.
    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    FIGURES_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    pca_output = OUTPUT_DIR / "pca_coordinates.csv"

    pca_df.to_csv(
        pca_output,
        index_label="sample_id",
    )

    print(f"Saved PCA coordinates: {pca_output}")

    print("\nPCA coordinates:")
    print(pca_df.round(3).to_string())

    # Color represents condition.
    condition_colors = {
        "control": "tab:blue",
        "mild_drought": "tab:orange",
    }

    # Marker shape represents the independent study experiment.
    # This is a visualization annotation, not batch correction.
    round_markers = {
        "experiment_1": "o",
        "experiment_2": "s",
    }

    fig, ax = plt.subplots(figsize=(9, 7))

    for (condition, experiment_round), group in pca_df.groupby(
        ["condition", "experiment_round"],
        sort=True,
    ):
        ax.scatter(
            group["PC1"],
            group["PC2"],
            color=condition_colors[condition],
            marker=round_markers[experiment_round],
            label=f"{condition} / {experiment_round}",
            s=110,
            edgecolors="black",
            linewidths=0.6,
        )

        for sample, row in group.iterrows():
            ax.annotate(
                sample,
                (row["PC1"], row["PC2"]),
                xytext=(5, 5),
                textcoords="offset points",
                fontsize=8,
            )

    variance = pca.explained_variance_ratio_ * 100

    ax.set_xlabel(f"PC1 ({variance[0]:.2f}% variance)")
    ax.set_ylabel(f"PC2 ({variance[1]:.2f}% variance)")

    ax.set_title(
        "PCA of GSE273926 Undigested Leaf Samples\n"
        "Color: Condition | Marker: Experiment Round"
    )

    ax.legend(
        title="Condition / Experiment Round",
        fontsize=8,
    )

    fig.tight_layout()

    output = FIGURES_DIR / "pca_samples_condition_and_round.png"

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")

    print("\nExplained variance:")
    print(f"PC1: {variance[0]:.2f}%")
    print(f"PC2: {variance[1]:.2f}%")

    return pca_df

# --------------------------------------------------
# PCA group summary
# --------------------------------------------------

def save_pca_group_summary(pca_df):
    """Save descriptive PCA statistics by experiment and condition."""

    required_columns = [
        "PC1",
        "PC2",
        "condition",
        "experiment_round",
    ]

    missing_columns = [
        column
        for column in required_columns
        if column not in pca_df.columns
    ]

    if missing_columns:
        raise ValueError(
            "Missing required columns for PCA group summary: "
            f"{missing_columns}"
        )

    if pca_df.empty:
        raise ValueError("Cannot summarize an empty PCA result.")

    if pca_df.index.has_duplicates:
        raise ValueError(
            "Duplicate sample IDs in PCA group summary."
        )

    if pca_df[required_columns].isna().any().any():
        raise ValueError(
            "Missing values found in PCA group summary input."
        )

    coordinates = pca_df[["PC1", "PC2"]].apply(
        pd.to_numeric,
        errors="coerce",
    )

    if not np.isfinite(coordinates.to_numpy(dtype=float)).all():
        raise ValueError(
            "Non-numeric or non-finite PCA coordinates found."
        )

    summary_input = pd.DataFrame({
        "sample_id": pca_df.index.astype("string"),
        "condition": pca_df["condition"].astype("string").to_numpy(),
        "experiment_round": (
            pca_df["experiment_round"].astype("string").to_numpy()
        ),
        "PC1": coordinates["PC1"].to_numpy(),
        "PC2": coordinates["PC2"].to_numpy(),
    })

    summary = (
        summary_input.groupby(
            ["experiment_round", "condition"],
            sort=True,
            as_index=False,
        )
        .agg(
            n_samples=("sample_id", "size"),
            mean_PC1=("PC1", "mean"),
            mean_PC2=("PC2", "mean"),
            sd_PC1=("PC1", "std"),
            sd_PC2=("PC2", "std"),
        )
    )

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    output = OUTPUT_DIR / "pca_group_summary.csv"

    summary.to_csv(
        output,
        index=False,
    )

    print(f"Saved PCA group summary: {output}")
    print("\nPCA Group Summary:")
    print(summary.round(3).to_string(index=False))

    return summary

# --------------------------------------------------
# Expression heatmap
# --------------------------------------------------

def plot_expression_heatmap(log_expression):
    gene_variances = log_expression.var(axis=1)

    selected_genes = gene_variances.nlargest(
        min(N_HEATMAP_GENES, len(gene_variances))
    ).index

    selected = log_expression.loc[selected_genes]

    row_means = selected.mean(axis=1)

    row_std = selected.std(axis=1).replace(
        0,
        np.nan,
    )

    standardized = (
        selected
        .sub(row_means, axis=0)
        .div(row_std, axis=0)
        .fillna(0)
    )

    fig, ax = plt.subplots(figsize=(10, 11))

    image = ax.imshow(
        standardized.values,
        aspect="auto",
        interpolation="nearest",
        cmap="coolwarm",
        vmin=-2,
        vmax=2,
    )

    ax.set_xticks(range(len(standardized.columns)))
    ax.set_xticklabels(
        standardized.columns,
        rotation=45,
        ha="right",
        fontsize=8,
    )

    ax.set_yticks(range(len(selected_genes)))
    ax.set_yticklabels(
        selected_genes,
        fontsize=6,
    )

    ax.set_title(
        "Top 50 Most Variable Genes - GSE273926"
    )

    ax.set_xlabel("GEO Samples")
    ax.set_ylabel("Gene IDs")

    fig.colorbar(
        image,
        ax=ax,
        label="Gene-wise Z-score",
    )

    fig.tight_layout()

    output = FIGURES_DIR / "expression_heatmap.png"

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    print(f"Saved: {output}")


# --------------------------------------------------
# Sample quality summary
# --------------------------------------------------

def save_sample_summary(expression, log_expression, metadata):
    required_columns = [
        "condition",
        "replicate",
        "experiment_round",
    ]

    if expression.columns.has_duplicates:
        raise ValueError(
            "Duplicate expression sample IDs for sample QC summary."
        )

    metadata = _align_sample_metadata(
        expression.columns,
        metadata,
        required_columns,
        "sample QC summary",
    )

    summary = pd.DataFrame(index=expression.columns)

    summary["condition"] = metadata["condition"]
    summary["replicate"] = metadata["replicate"]
    summary["experiment_round"] = metadata["experiment_round"]

    summary["mean_expression"] = expression.mean(axis=0)
    summary["median_expression"] = expression.median(axis=0)
    summary["standard_deviation"] = expression.std(axis=0)

    summary["mean_log2_expression"] = log_expression.mean(axis=0)
    summary["median_log2_expression"] = log_expression.median(axis=0)

    summary["zero_fraction"] = (expression == 0).mean(axis=0)

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    output = OUTPUT_DIR / "sample_qc_summary.csv"

    summary.to_csv(output, index_label="sample_id")

    print(f"Saved: {output}")

    print("\nSample QC Summary:")
    print(summary.round(3).to_string())


# --------------------------------------------------
# Main
# --------------------------------------------------

def main():
    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    FIGURES_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("=== GSE273926 Exploratory Analysis ===")

    expression, metadata = load_data()

    print(f"Genes: {expression.shape[0]:,}")
    print(f"Samples: {expression.shape[1]}")

    print("\nExperimental groups:")
    print(metadata["condition"].value_counts())

    print("\nIndependent study experiments:")
    print(metadata["experiment_round"].value_counts().sort_index())

    # Log transformation is used for visualization only.
    log_expression = np.log2(expression + 1)

    transformed_output = (
        OUTPUT_DIR
        / "GSE273926_log2_normalized_expression.csv"
    )

    log_expression.to_csv(
        transformed_output,
        index_label="gene_id",
    )

    print(f"\nSaved transformed matrix: {transformed_output}")

    save_sample_summary(
        expression,
        log_expression,
        metadata,
    )

    plot_expression_distribution(log_expression)

    correlation = plot_sample_correlation(log_expression)

    print("\nSample correlations:")
    print(correlation.round(3).to_string())

    pca_coordinates = plot_pca(
        log_expression,
        metadata,
        )

    save_pca_group_summary(pca_coordinates)

    plot_expression_heatmap(log_expression)

    print("\nExploratory analysis completed successfully.")
    print("No differential expression test was performed.")


if __name__ == "__main__":
    main()
