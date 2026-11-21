"""Reconstruct the SPL7 and curated regulatory-candidate investigation.

This workflow reuses the project's tested 15-gene table builder, enriches the
GSE24177 candidate panel with the additional Limma statistics documented in
the recovered manual workflow, and exports dedicated SPL7-analysis tables.

Default mode is read-only. Use --write to create missing outputs. Existing
mismatched outputs are protected unless --force is supplied together with
--write. Historical copper-homeostasis tables are validation references and
are never overwritten by this script.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import Iterable

import numpy as np
import pandas as pd


ROOT_DIR = Path(__file__).resolve().parents[1]
SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import build_copper_homeostasis_tables as copper_tables  # noqa: E402


LIMMA_INPUT = copper_tables.LIMMA_INPUT
EXPRESSION_INPUT = copper_tables.EXPRESSION_INPUT
S5_INPUT = copper_tables.S5_INPUT

OUTPUT_DIR = ROOT_DIR / "results" / "GSE273926" / "SPL7"
PANEL_OUTPUT = OUTPUT_DIR / "spl7_regulatory_candidate_panel.csv"
SAMPLE_OUTPUT = OUTPUT_DIR / "spl7_candidate_sample_expression.csv"

SPL7_GENE_ID = "AT5G18830"
SPL7_SYMBOL = "SPL7"

LIMMA_DETAIL_COLUMNS = (
    "GSE24177_probe_id",
    "GSE24177_P.Value",
    "GSE24177_gene_description",
)

PANEL_COLUMNS = (
    *copper_tables.REGULON_COLUMNS,
    *LIMMA_DETAIL_COLUMNS,
)
PANEL_NUMERIC_COLUMNS = (
    *copper_tables.REGULON_NUMERIC_COLUMNS,
    "GSE24177_P.Value",
)
SAMPLE_NUMERIC_COLUMNS = copper_tables.SAMPLE_LEVEL_NUMERIC_COLUMNS


def _require_columns(
    frame: pd.DataFrame,
    required: Iterable[str],
    label: str,
) -> None:
    missing = [column for column in required if column not in frame.columns]
    if missing:
        raise ValueError(f"{label} is missing required columns: {missing}")


def _read_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    paths = (LIMMA_INPUT, EXPRESSION_INPUT, S5_INPUT)
    missing = [path for path in paths if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "Required SPL7 input files were not found: "
            + ", ".join(str(path) for path in missing)
        )

    return (
        pd.read_csv(LIMMA_INPUT),
        pd.read_csv(EXPRESSION_INPUT),
        pd.read_csv(S5_INPUT),
    )


def _extract_limma_details(limma: pd.DataFrame) -> pd.DataFrame:
    """Extract documented probe, raw P-value, and description fields.

    Candidate genes missing from Limma remain represented later with missing
    detail values. Multiple Limma probes mapping to the same candidate gene
    are rejected rather than silently selecting or averaging a probe.
    """

    required = ("gene_id", "probe_id", "P.Value", "gene_description")
    _require_columns(limma, required, "GSE24177 Limma results")

    candidate_ids = {gene_id for gene_id, _ in copper_tables.CANDIDATES}
    normalized_ids = limma["gene_id"].astype("string").str.strip()
    mask = normalized_ids.isin(candidate_ids)
    subset = limma.loc[mask, list(required)].copy()
    subset.insert(0, "_candidate_gene_id", normalized_ids.loc[mask].astype(str))

    duplicated = subset.loc[
        subset["_candidate_gene_id"].duplicated(keep=False),
        "_candidate_gene_id",
    ].unique().tolist()
    if duplicated:
        raise ValueError(
            "GSE24177 Limma results contain duplicate candidate gene IDs: "
            f"{sorted(duplicated)}. Resolve probe-to-gene mapping explicitly."
        )

    p_values = pd.to_numeric(subset["P.Value"], errors="coerce")
    p_array = p_values.to_numpy(dtype=float)
    if not np.isfinite(p_array).all():
        raise ValueError(
            "GSE24177 Limma raw P.Value contains missing or non-numeric "
            "candidate values."
        )
    if ((p_array < 0) | (p_array > 1)).any():
        raise ValueError("GSE24177 Limma raw P.Value must be between 0 and 1.")

    probe_ids = subset["probe_id"].astype("string").str.strip()
    descriptions = subset["gene_description"].astype("string").str.strip()
    if probe_ids.isna().any() or probe_ids.eq("").any():
        raise ValueError("GSE24177 Limma candidate probe_id values are missing.")
    if descriptions.isna().any() or descriptions.eq("").any():
        raise ValueError(
            "GSE24177 Limma candidate gene_description values are missing."
        )

    details = pd.DataFrame(
        {
            "gene_id": subset["_candidate_gene_id"].astype(str).to_numpy(),
            "GSE24177_probe_id": probe_ids.to_numpy(),
            "GSE24177_P.Value": p_values.to_numpy(dtype=float),
            "GSE24177_gene_description": descriptions.to_numpy(),
        }
    )
    return details


def reconstruct_spl7_analysis(
    limma: pd.DataFrame,
    expression: pd.DataFrame,
    table_s5: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Reconstruct the 15-gene summary panel and sample-level expression.

    The established copper-homeostasis builder remains the single source of
    truth for sample means, descriptive ratios, Table S5 matching, and sample
    values. This function adds the raw Limma P-value, probe ID, and gene
    description documented in the recovered SPL7 workflow.
    """

    regulon, sample_level = copper_tables.build_copper_homeostasis_tables(
        limma,
        expression,
        table_s5,
    )
    limma_details = _extract_limma_details(limma)

    panel = regulon.merge(
        limma_details,
        on="gene_id",
        how="left",
        validate="one_to_one",
        sort=False,
    )

    expected_gene_order = [gene_id for gene_id, _ in copper_tables.CANDIDATES]
    if panel["gene_id"].tolist() != expected_gene_order:
        raise ValueError(
            "Reconstructed regulatory candidate panel does not preserve "
            "the curated 15-gene order."
        )

    if len(panel.loc[panel["gene_id"] == SPL7_GENE_ID]) != 1:
        raise ValueError("The curated panel must contain exactly one SPL7 record.")

    spl7_symbol = panel.loc[
        panel["gene_id"] == SPL7_GENE_ID,
        "symbol",
    ].iloc[0]
    if spl7_symbol != SPL7_SYMBOL:
        raise ValueError(
            f"Expected {SPL7_GENE_ID} to map to {SPL7_SYMBOL}, "
            f"found {spl7_symbol!r}."
        )

    panel = panel.loc[:, list(PANEL_COLUMNS)].copy()
    for column in ("GSE24177_probe_id", "GSE24177_gene_description"):
        panel[column] = panel[column].fillna("")

    return panel, sample_level


def _validate_historical_outputs(
    panel: pd.DataFrame,
    sample_level: pd.DataFrame,
) -> bool:
    """Compare shared calculations with the established historical outputs."""

    references = (
        (
            copper_tables.REGULON_OUTPUT,
            panel.loc[:, list(copper_tables.REGULON_COLUMNS)],
            copper_tables.REGULON_NUMERIC_COLUMNS,
            "historical copper-homeostasis regulon table",
        ),
        (
            copper_tables.SAMPLE_LEVEL_OUTPUT,
            sample_level,
            copper_tables.SAMPLE_LEVEL_NUMERIC_COLUMNS,
            "historical copper-homeostasis sample-level table",
        ),
    )

    all_match = True
    for path, expected, numeric_columns, label in references:
        if not path.exists():
            print(f"FAIL: Missing {label}: {path}")
            all_match = False
            continue

        observed = pd.read_csv(path)
        if copper_tables.tables_match(expected, observed, numeric_columns):
            print(f"PASS: Reconstructed results match {label}.")
        else:
            print(f"FAIL: Reconstructed results differ from {label}: {path}")
            all_match = False

    return all_match


def _handle_output(
    path: Path,
    expected: pd.DataFrame,
    numeric_columns: Iterable[str],
    label: str,
    *,
    write: bool,
    force: bool,
) -> bool:
    """Validate an existing output or write it under explicit permission."""

    if path.exists():
        observed = pd.read_csv(path)
        if copper_tables.tables_match(expected, observed, numeric_columns):
            print(f"PASS: Existing {label} matches the reconstructed output.")
            print(f"Output preserved: {path}")
            return True

        if not write:
            print(f"FAIL: Existing {label} differs from the reconstructed output.")
            print("No file was changed. Review the differences before writing.")
            return False

        if not force:
            print(f"REFUSED: {label} exists but differs from the reconstructed output.")
            print("Use --write --force only after reviewing and approving the differences.")
            return False
    elif not write:
        print(f"MISSING: {label} does not exist. Use --write to create it.")
        return False

    path.parent.mkdir(parents=True, exist_ok=True)
    expected.to_csv(path, index=False, encoding="utf-8-sig")
    print(f"WROTE: {label}: {path}")
    return True


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="Create missing outputs; matching existing outputs are preserved.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Allow overwriting mismatched outputs (requires --write).",
    )
    args = parser.parse_args(argv)

    if args.force and not args.write:
        parser.error("--force requires --write")

    limma, expression, table_s5 = _read_inputs()
    panel, sample_level = reconstruct_spl7_analysis(
        limma,
        expression,
        table_s5,
    )

    print(f"Curated candidate genes reconstructed: {len(panel)}")
    print(f"Candidates with GSE24177 Limma records: {(panel['GSE24177_regulation'] != 'not_found').sum()}")
    print(f"Candidates listed in published Table S5 U: {panel['GSE273926_in_published_DEG_list'].sum()}")

    spl7 = panel.loc[panel["gene_id"] == SPL7_GENE_ID]
    print("\nSPL7 focal result:")
    print(spl7.to_string(index=False))

    print("\n=== Historical Output Validation ===")
    if not _validate_historical_outputs(panel, sample_level):
        print("Historical validation failed. No SPL7 outputs were written.")
        return 1

    print("\n=== SPL7 Output Validation / Writing ===")
    results = (
        _handle_output(
            PANEL_OUTPUT,
            panel,
            PANEL_NUMERIC_COLUMNS,
            PANEL_OUTPUT.name,
            write=args.write,
            force=args.force,
        ),
        _handle_output(
            SAMPLE_OUTPUT,
            sample_level,
            SAMPLE_NUMERIC_COLUMNS,
            SAMPLE_OUTPUT.name,
            write=args.write,
            force=args.force,
        ),
    )

    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
