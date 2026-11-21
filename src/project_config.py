"""Load and validate the repository-wide project configuration.

Configuration values are stored in config/project_config.json using paths
relative to the repository root. This module deliberately does not import
analysis scripts or change their behavior.
"""

from __future__ import annotations

import json
import math
from pathlib import Path, PureWindowsPath
from typing import Any


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG_PATH = PROJECT_ROOT / "config" / "project_config.json"
SUPPORTED_SCHEMA_VERSION = 1


class ProjectConfigError(ValueError):
    """Raised when the project configuration is malformed or inconsistent."""


def _require_mapping(value: Any, label: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ProjectConfigError(f"Configuration section '{label}' must be an object.")
    return value


def _get_nested(config: dict[str, Any], dotted_key: str) -> Any:
    if not isinstance(dotted_key, str) or not dotted_key.strip():
        raise KeyError("Configuration key must be a non-empty dotted path.")

    current: Any = config
    for part in dotted_key.split("."):
        if not isinstance(current, dict) or part not in current:
            raise KeyError(f"Configuration key not found: {dotted_key}")
        current = current[part]
    return current


def _validate_relative_paths(value: Any, location: str = "paths") -> None:
    if isinstance(value, dict):
        for key, child in value.items():
            _validate_relative_paths(child, f"{location}.{key}")
        return

    if not isinstance(value, str) or not value.strip():
        raise ProjectConfigError(
            f"Path setting '{location}' must be a non-empty string."
        )

    path = Path(value)
    windows_path = PureWindowsPath(value)
    if path.is_absolute() or path.drive or windows_path.is_absolute() or windows_path.drive:
        raise ProjectConfigError(
            f"Path setting '{location}' must be relative to the project root: {value}"
        )
    if ".." in path.parts:
        raise ProjectConfigError(
            f"Path setting '{location}' must not escape the project root: {value}"
        )


def _validate_probability(value: Any, label: str) -> None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ProjectConfigError(f"'{label}' must be a number between 0 and 1.")
    if not math.isfinite(float(value)) or not 0 < float(value) <= 1:
        raise ProjectConfigError(f"'{label}' must be greater than 0 and at most 1.")


def _validate_sample_list(value: Any, label: str) -> list[str]:
    if not isinstance(value, list) or not value:
        raise ProjectConfigError(f"'{label}' must be a non-empty list.")
    if any(not isinstance(item, str) or not item.strip() for item in value):
        raise ProjectConfigError(f"'{label}' must contain non-empty strings only.")
    if len(value) != len(set(value)):
        raise ProjectConfigError(f"'{label}' contains duplicate sample identifiers.")
    return value


def validate_config(config: Any) -> dict[str, Any]:
    """Validate core structure and critical project-specific settings."""
    root = _require_mapping(config, "root")

    version = root.get("schema_version")
    if isinstance(version, bool) or version != SUPPORTED_SCHEMA_VERSION:
        raise ProjectConfigError(
            f"Unsupported configuration schema_version: {version!r}; "
            f"expected {SUPPORTED_SCHEMA_VERSION}."
        )

    paths = _require_mapping(root.get("paths"), "paths")
    analysis = _require_mapping(root.get("analysis"), "analysis")
    _validate_relative_paths(paths)

    # Check the required high-level sections so a partial config cannot pass.
    for section in (
        "gse24177",
        "gse273926",
        "cross_study",
        "go_enrichment",
        "copper_homeostasis",
        "ros_metal",
    ):
        _require_mapping(paths.get(section), f"paths.{section}")

    gse24177 = _require_mapping(analysis.get("gse24177"), "analysis.gse24177")
    control = _validate_sample_list(
        gse24177.get("control_samples"), "analysis.gse24177.control_samples"
    )
    drought = _validate_sample_list(
        gse24177.get("drought_samples"), "analysis.gse24177.drought_samples"
    )
    if set(control) & set(drought):
        raise ProjectConfigError("GSE24177 control and drought samples must not overlap.")
    _validate_probability(gse24177.get("fdr_threshold"), "analysis.gse24177.fdr_threshold")

    gse273926 = _require_mapping(analysis.get("gse273926"), "analysis.gse273926")
    preparation = _require_mapping(
        gse273926.get("preparation"), "analysis.gse273926.preparation"
    )
    rounds = _validate_sample_list(
        preparation.get("valid_experiment_rounds"),
        "analysis.gse273926.preparation.valid_experiment_rounds",
    )
    definitions = preparation.get("sample_definitions")
    if not isinstance(definitions, list) or len(definitions) != 14:
        raise ProjectConfigError(
            "GSE273926 preparation.sample_definitions must contain the 14 documented samples."
        )

    required_sample_fields = {
        "source_column", "geo_sample_id", "condition", "preparation",
        "replicate", "experiment_round",
    }
    source_columns: list[str] = []
    geo_ids: list[str] = []
    for index, definition in enumerate(definitions):
        sample = _require_mapping(
            definition, f"analysis.gse273926.preparation.sample_definitions[{index}]"
        )
        missing = required_sample_fields - set(sample)
        if missing:
            raise ProjectConfigError(
                f"GSE273926 sample definition {index} is missing: {sorted(missing)}"
            )
        source_columns.append(str(sample["source_column"]))
        geo_ids.append(str(sample["geo_sample_id"]))
        if sample["experiment_round"] not in rounds:
            raise ProjectConfigError(
                f"Unknown experiment round in GSE273926 sample definition: "
                f"{sample['experiment_round']}"
            )
        if sample["condition"] not in {"control", "mild_drought"}:
            raise ProjectConfigError(
                f"Unknown GSE273926 condition: {sample['condition']}"
            )
        if sample["preparation"] not in {"undigested", "digested", "fixed_digested"}:
            raise ProjectConfigError(
                f"Unknown GSE273926 preparation: {sample['preparation']}"
            )
        if isinstance(sample["replicate"], bool) or not isinstance(sample["replicate"], int):
            raise ProjectConfigError("GSE273926 replicate values must be integers.")

    if len(source_columns) != len(set(source_columns)):
        raise ProjectConfigError("GSE273926 source_column values must be unique.")
    if len(geo_ids) != len(set(geo_ids)):
        raise ProjectConfigError("GSE273926 GEO sample IDs must be unique.")

    primary = _require_mapping(
        gse273926.get("primary_comparison"),
        "analysis.gse273926.primary_comparison",
    )
    primary_control = _validate_sample_list(
        primary.get("control_samples"),
        "analysis.gse273926.primary_comparison.control_samples",
    )
    primary_drought = _validate_sample_list(
        primary.get("drought_samples"),
        "analysis.gse273926.primary_comparison.drought_samples",
    )
    if set(primary_control) & set(primary_drought):
        raise ProjectConfigError("GSE273926 primary control and drought samples overlap.")

    expected_primary = {
        sample["geo_sample_id"]
        for sample in definitions
        if sample["preparation"] == primary.get("preparation")
    }
    configured_primary = set(primary_control) | set(primary_drought)
    if configured_primary != expected_primary:
        raise ProjectConfigError(
            "GSE273926 primary sample lists do not match the configured preparation subset."
        )

    exploratory = _require_mapping(
        gse273926.get("exploratory"), "analysis.gse273926.exploratory"
    )
    for key in ("pca_top_variable_genes", "heatmap_top_variable_genes", "pca_components"):
        value = exploratory.get(key)
        if isinstance(value, bool) or not isinstance(value, int) or value < 2:
            raise ProjectConfigError(f"analysis.gse273926.exploratory.{key} must be an integer >= 2.")
    if exploratory.get("pca_svd_solver") != "full":
        raise ProjectConfigError(
            "The current validated GSE273926 PCA solver must remain 'full'."
        )
    _validate_probability(
        exploratory.get("pseudocount"),
        "analysis.gse273926.exploratory.pseudocount",
    )

    log2fc = _require_mapping(
        analysis.get("log2fc_reconstruction"), "analysis.log2fc_reconstruction"
    )
    pseudocount = log2fc.get("pseudocount")
    if (
        isinstance(pseudocount, bool)
        or not isinstance(pseudocount, (int, float))
        or not math.isfinite(float(pseudocount))
        or pseudocount < 0
    ):
        raise ProjectConfigError("Log2FC pseudocount must be a finite number >= 0.")
    groups = _require_mapping(log2fc.get("groups"), "analysis.log2fc_reconstruction.groups")
    if set(groups) != {"U", "D", "FD"}:
        raise ProjectConfigError("Log2FC groups must be exactly U, D, and FD.")
    for group_name, group_config in groups.items():
        group = _require_mapping(group_config, f"Log2FC group {group_name}")
        _validate_sample_list(group.get("control_columns"), f"Log2FC {group_name} control_columns")
        _validate_sample_list(group.get("drought_columns"), f"Log2FC {group_name} drought_columns")

    cross_study = _require_mapping(analysis.get("cross_study"), "analysis.cross_study")
    _validate_probability(
        cross_study.get("fdr_threshold"), "analysis.cross_study.fdr_threshold"
    )

    go = _require_mapping(analysis.get("go_enrichment"), "analysis.go_enrichment")
    _validate_probability(
        go.get("significance_threshold"),
        "analysis.go_enrichment.significance_threshold",
    )
    if go.get("organism") != "athaliana":
        raise ProjectConfigError("GO enrichment organism must remain 'athaliana'.")
    if not isinstance(go.get("api_url"), str) or not go["api_url"].startswith("https://"):
        raise ProjectConfigError("GO enrichment api_url must be an HTTPS URL.")

    return root


def load_config(config_path: str | Path | None = None) -> dict[str, Any]:
    """Load JSON configuration and validate it before returning."""
    path = Path(config_path) if config_path is not None else DEFAULT_CONFIG_PATH
    if not path.is_absolute():
        path = PROJECT_ROOT / path

    try:
        with path.open("r", encoding="utf-8-sig") as handle:
            config = json.load(handle)
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"Project configuration not found: {path}") from exc
    except json.JSONDecodeError as exc:
        raise ProjectConfigError(
            f"Invalid JSON in project configuration {path}: {exc}"
        ) from exc

    return validate_config(config)


def get_config_value(config: dict[str, Any], dotted_key: str) -> Any:
    """Return a nested configuration value using a dotted key path."""
    return _get_nested(config, dotted_key)


def resolve_project_path(
    config: dict[str, Any],
    dotted_key: str,
    project_root: str | Path | None = None,
) -> Path:
    """Resolve a configured relative path against the repository root."""
    raw_value = _get_nested(config, dotted_key)
    if not isinstance(raw_value, str) or not raw_value.strip():
        raise ProjectConfigError(f"'{dotted_key}' must contain a relative path string.")

    relative_path = Path(raw_value)
    windows_path = PureWindowsPath(raw_value)
    if (
        relative_path.is_absolute()
        or relative_path.drive
        or windows_path.is_absolute()
        or windows_path.drive
        or ".." in relative_path.parts
        or ".." in windows_path.parts
    ):
        raise ProjectConfigError(
            f"'{dotted_key}' must be a safe path relative to the project root: {raw_value}"
        )

    root = Path(project_root) if project_root is not None else PROJECT_ROOT
    return (root / relative_path).resolve()
