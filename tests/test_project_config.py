"""Tests for the central project configuration loader."""

from __future__ import annotations

import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = PROJECT_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from project_config import (  # noqa: E402
    ProjectConfigError,
    get_config_value,
    load_config,
    resolve_project_path,
    validate_config,
)


class ProjectConfigTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.config = load_config(PROJECT_ROOT / "config" / "project_config.json")

    def test_default_configuration_loads(self) -> None:
        self.assertEqual(self.config["schema_version"], 1)

    def test_gse273926_contains_fourteen_unique_sample_definitions(self) -> None:
        samples = self.config["analysis"]["gse273926"]["preparation"]["sample_definitions"]
        self.assertEqual(len(samples), 14)
        self.assertEqual(len({item["geo_sample_id"] for item in samples}), 14)
        self.assertEqual(len({item["source_column"] for item in samples}), 14)

    def test_primary_undigested_comparison_has_six_samples(self) -> None:
        primary = self.config["analysis"]["gse273926"]["primary_comparison"]
        self.assertEqual(len(primary["control_samples"]), 3)
        self.assertEqual(len(primary["drought_samples"]), 3)

    def test_log2fc_groups_are_u_d_and_fd(self) -> None:
        groups = self.config["analysis"]["log2fc_reconstruction"]["groups"]
        self.assertEqual(set(groups), {"U", "D", "FD"})

    def test_get_nested_value(self) -> None:
        value = get_config_value(self.config, "analysis.gse273926.exploratory.pca_top_variable_genes")
        self.assertEqual(value, 1000)

    def test_resolve_relative_project_path(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir) / "project"
            path = resolve_project_path(
                self.config,
                "paths.gse24177.expression_matrix",
                project_root=root,
            )
            expected = (
                root / "data" / "processed" / "GSE24177_expression.csv"
            ).resolve()
            self.assertEqual(path, expected)

    def test_unknown_dotted_key_raises_key_error(self) -> None:
        with self.assertRaises(KeyError):
            get_config_value(self.config, "analysis.not_a_real_section.value")

    def test_invalid_fdr_threshold_is_rejected(self) -> None:
        invalid = copy.deepcopy(self.config)
        invalid["analysis"]["cross_study"]["fdr_threshold"] = 1.5
        with self.assertRaises(ProjectConfigError):
            validate_config(invalid)

    def test_duplicate_geo_sample_id_is_rejected(self) -> None:
        invalid = copy.deepcopy(self.config)
        samples = invalid["analysis"]["gse273926"]["preparation"]["sample_definitions"]
        samples[1]["geo_sample_id"] = samples[0]["geo_sample_id"]
        with self.assertRaises(ProjectConfigError):
            validate_config(invalid)

    def test_absolute_configured_path_is_rejected(self) -> None:
        invalid = copy.deepcopy(self.config)
        with tempfile.TemporaryDirectory() as temp_dir:
            invalid["paths"]["gse24177"]["expression_matrix"] = str(
                Path(temp_dir) / "expression.csv"
            )
        with self.assertRaises(ProjectConfigError):
            validate_config(invalid)

    def test_parent_directory_path_is_rejected_when_resolved(self) -> None:
        with self.assertRaises(ProjectConfigError):
            resolve_project_path(
                {"paths": {"bad": "../outside.csv"}},
                "paths.bad",
                project_root=PROJECT_ROOT,
            )

    def test_invalid_json_raises_project_config_error(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            invalid_json = Path(temp_dir) / "invalid.json"
            invalid_json.write_text('{ "schema_version": ', encoding="utf-8")
            with self.assertRaises(ProjectConfigError):
                load_config(invalid_json)


if __name__ == "__main__":
    unittest.main()
