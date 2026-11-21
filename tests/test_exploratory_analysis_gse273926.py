"""Tests for GSE273926 exploratory analysis and PCA metadata handling."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd

ROOT_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT_DIR / "src"))

import exploratory_analysis_gse273926 as exploratory


class ExploratoryAnalysisTests(unittest.TestCase):

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)

        root = Path(self.temp_dir.name)
        self.expression_path = root / "expression.csv"
        self.metadata_path = root / "metadata.csv"
        self.output_dir = root / "outputs"
        self.figures_dir = self.output_dir / "figures"

        patchers = [
            patch.object(exploratory, "EXPRESSION_FILE", self.expression_path),
            patch.object(exploratory, "METADATA_FILE", self.metadata_path),
            patch.object(exploratory, "OUTPUT_DIR", self.output_dir),
            patch.object(exploratory, "FIGURES_DIR", self.figures_dir),
        ]

        for patcher in patchers:
            patcher.start()
            self.addCleanup(patcher.stop)

        self.sample_design = [
            ("GSM8439682", "control", 1, "experiment_1"),
            ("GSM8439683", "control", 2, "experiment_2"),
            ("GSM8439684", "control", 3, "experiment_2"),
            ("GSM8439685", "mild_drought", 1, "experiment_1"),
            ("GSM8439686", "mild_drought", 2, "experiment_2"),
            ("GSM8439687", "mild_drought", 3, "experiment_2"),
        ]

        self.write_inputs()

    def make_metadata(self):
        records = []

        for sample_id, condition, replicate, experiment_round in (
            self.sample_design
        ):
            records.append({
                "sample_id": sample_id,
                "selected_for_primary_comparison": True,
                "condition": condition,
                "replicate": replicate,
                "experiment_round": experiment_round,
            })

        return pd.DataFrame(records)

    def make_expression(self, sample_order=None):
        if sample_order is None:
            sample_order = [
                design[0] for design in self.sample_design
            ]

        gene_ids = [f"GENE_{index:02d}" for index in range(1, 9)]
        values = {}

        for sample_index, sample_id in enumerate(sample_order):
            values[sample_id] = [
                float((gene_index + 1) * (sample_index + 2)
                      + ((sample_index + gene_index) % 3))
                for gene_index in range(len(gene_ids))
            ]

        expression = pd.DataFrame(values, index=gene_ids)
        expression.index.name = "gene_id"
        return expression

    def write_inputs(self, expression_order=None, metadata=None):
        expression = self.make_expression(expression_order)

        if metadata is None:
            metadata = self.make_metadata()

        expression.to_csv(self.expression_path)
        metadata.to_csv(self.metadata_path, index=False)

    # --------------------------------------------------
    # Data loading and metadata validation
    # --------------------------------------------------

    def test_load_data_aligns_metadata_to_expression_order(self):
        expression_order = [
            "GSM8439684",
            "GSM8439682",
            "GSM8439686",
            "GSM8439685",
            "GSM8439683",
            "GSM8439687",
        ]
        self.write_inputs(expression_order=expression_order)

        expression, metadata = exploratory.load_data()

        self.assertEqual(
            list(metadata.index),
            list(expression.columns),
        )
        self.assertEqual(expression.shape, (8, 6))
        self.assertEqual(
            metadata["condition"].value_counts().to_dict(),
            {"control": 3, "mild_drought": 3},
        )
        self.assertEqual(
            pd.crosstab(
                metadata["condition"],
                metadata["experiment_round"],
            ).to_dict(),
            {
                "experiment_1": {
                    "control": 1,
                    "mild_drought": 1,
                },
                "experiment_2": {
                    "control": 2,
                    "mild_drought": 2,
                },
            },
        )

    def test_load_data_rejects_missing_experiment_round_column(self):
        metadata = self.make_metadata().drop(columns="experiment_round")
        self.write_inputs(metadata=metadata)

        with self.assertRaisesRegex(
            ValueError,
            "Missing required sample metadata columns",
        ):
            exploratory.load_data()

    def test_load_data_rejects_unknown_experiment_round(self):
        metadata = self.make_metadata()
        metadata.loc[0, "experiment_round"] = "experiment_3"
        self.write_inputs(metadata=metadata)

        with self.assertRaisesRegex(
            ValueError,
            "Unexpected experiment_round values",
        ):
            exploratory.load_data()

    def test_load_data_rejects_incorrect_condition_by_round_design(self):
        metadata = self.make_metadata()
        metadata.loc[0, "experiment_round"] = "experiment_2"
        self.write_inputs(metadata=metadata)

        with self.assertRaisesRegex(
            ValueError,
            "Unexpected condition-by-experiment design",
        ):
            exploratory.load_data()

    def test_load_data_rejects_duplicate_metadata_sample_ids(self):
        metadata = self.make_metadata()
        metadata.loc[1, "sample_id"] = metadata.loc[0, "sample_id"]
        self.write_inputs(metadata=metadata)

        with self.assertRaisesRegex(
            ValueError,
            "Duplicate sample IDs in metadata",
        ):
            exploratory.load_data()

    # --------------------------------------------------
    # PCA tests
    # --------------------------------------------------

    def test_plot_pca_saves_coordinates_and_figure(self):
        expression = self.make_expression()
        log_expression = np.log2(expression + 1)

        metadata = self.make_metadata().set_index("sample_id")
        metadata = metadata.iloc[::-1]

        result = exploratory.plot_pca(log_expression, metadata)

        self.assertEqual(
            list(result.index),
            list(log_expression.columns),
        )
        self.assertEqual(
            list(result.columns),
            ["PC1", "PC2", "condition", "replicate", "experiment_round"],
        )
        self.assertTrue(
            (self.output_dir / "pca_coordinates.csv").exists()
        )
        self.assertTrue(
            (self.figures_dir / "pca_samples_condition_and_round.png").exists()
        )

        saved = pd.read_csv(
            self.output_dir / "pca_coordinates.csv",
            index_col="sample_id",
        )
        self.assertEqual(list(saved.index), list(log_expression.columns))
        self.assertIn("experiment_round", saved.columns)

    def test_plot_pca_uses_full_svd_solver(self):
        expression = self.make_expression()
        log_expression = np.log2(expression + 1)

        metadata = self.make_metadata().set_index("sample_id")

        with patch.object(
            exploratory,
            "PCA",
            wraps=exploratory.PCA,
        ) as pca_factory:
            exploratory.plot_pca(
                log_expression,
                metadata,
            )

        pca_factory.assert_called_once_with(
            n_components=2,
            svd_solver="full",
        )

    def test_plot_pca_rejects_unknown_experiment_round(self):
        expression = self.make_expression()
        log_expression = np.log2(expression + 1)

        metadata = self.make_metadata().set_index("sample_id")
        metadata.loc["GSM8439682", "experiment_round"] = "experiment_3"

        with self.assertRaisesRegex(
            ValueError,
            "Unexpected experiment_round values for PCA",
        ):
            exploratory.plot_pca(log_expression, metadata)

    def test_plot_pca_rejects_mismatched_sample_ids(self):
        expression = self.make_expression()
        log_expression = np.log2(expression + 1)

        metadata = self.make_metadata().set_index("sample_id")
        metadata = metadata.drop(index="GSM8439682")

        with self.assertRaisesRegex(
            ValueError,
            "Expression columns do not match metadata samples for PCA",
        ):
            exploratory.plot_pca(log_expression, metadata)

        # --------------------------------------------------
    # PCA group summary tests
    # --------------------------------------------------

    def test_save_pca_group_summary_calculates_group_statistics(self):
        pca_df = pd.DataFrame(
            [
                [-2.0, 3.0, "control", 1, "experiment_1"],
                [4.0, 5.0, "mild_drought", 1, "experiment_1"],
                [-4.0, -2.0, "control", 2, "experiment_2"],
                [-6.0, -4.0, "control", 3, "experiment_2"],
                [5.0, -6.0, "mild_drought", 2, "experiment_2"],
                [7.0, -8.0, "mild_drought", 3, "experiment_2"],
            ],
            columns=[
                "PC1",
                "PC2",
                "condition",
                "replicate",
                "experiment_round",
            ],
            index=pd.Index(
                [
                    "GSM8439682",
                    "GSM8439683",
                    "GSM8439684",
                    "GSM8439685",
                    "GSM8439686",
                    "GSM8439687",
                ],
                name="sample_id",
            ),
        )

        summary = exploratory.save_pca_group_summary(pca_df)

        output = self.output_dir / "pca_group_summary.csv"

        self.assertTrue(output.exists())
        self.assertEqual(len(summary), 4)

        saved = pd.read_csv(output)

        self.assertEqual(
            list(saved.columns),
            [
                "experiment_round",
                "condition",
                "n_samples",
                "mean_PC1",
                "mean_PC2",
                "sd_PC1",
                "sd_PC2",
            ],
        )

        experiment_1_control = saved.loc[
            (saved["experiment_round"] == "experiment_1")
            & (saved["condition"] == "control")
        ].iloc[0]

        self.assertEqual(experiment_1_control["n_samples"], 1)
        self.assertTrue(pd.isna(experiment_1_control["sd_PC1"]))
        self.assertTrue(pd.isna(experiment_1_control["sd_PC2"]))

        experiment_2_control = saved.loc[
            (saved["experiment_round"] == "experiment_2")
            & (saved["condition"] == "control")
        ].iloc[0]

        self.assertEqual(experiment_2_control["n_samples"], 2)
        self.assertAlmostEqual(
            experiment_2_control["mean_PC1"],
            -5.0,
        )
        self.assertAlmostEqual(
            experiment_2_control["mean_PC2"],
            -3.0,
        )

    # --------------------------------------------------
    # Sample QC summary tests
    # --------------------------------------------------

    def test_sample_summary_includes_experiment_round(self):
        expression = self.make_expression()
        log_expression = np.log2(expression + 1)

        metadata = self.make_metadata().set_index("sample_id")
        metadata = metadata.iloc[::-1]

        exploratory.save_sample_summary(
            expression,
            log_expression,
            metadata,
        )

        output = self.output_dir / "sample_qc_summary.csv"
        self.assertTrue(output.exists())

        summary = pd.read_csv(output, index_col="sample_id")

        self.assertIn("experiment_round", summary.columns)
        self.assertEqual(
            list(summary.index),
            list(expression.columns),
        )
        self.assertEqual(
            summary.loc["GSM8439682", "experiment_round"],
            "experiment_1",
        )
        self.assertEqual(
            summary.loc["GSM8439684", "experiment_round"],
            "experiment_2",
        )


if __name__ == "__main__":
    unittest.main()
