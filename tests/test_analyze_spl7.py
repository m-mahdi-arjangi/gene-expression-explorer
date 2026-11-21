"""Tests for the standalone SPL7 and regulatory-candidate workflow."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

ROOT_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT_DIR / "src"))

import analyze_spl7 as spl7
import build_copper_homeostasis_tables as copper_tables


class Spl7AnalysisTests(unittest.TestCase):
    def setUp(self):
        self.gene_ids = [gene_id for gene_id, _ in copper_tables.CANDIDATES]
        self.symbols = dict(copper_tables.CANDIDATES)
        self.samples = list(copper_tables.ALL_SAMPLES)

        self.limma = pd.DataFrame(
            {
                "probe_id": [f"{gene_id}_at" for gene_id in self.gene_ids],
                "gene_id": self.gene_ids,
                "logFC": [0.25 + index / 100 for index in range(15)],
                "P.Value": [0.02 + index / 100 for index in range(15)],
                "adj.P.Val": [0.20 + index / 100 for index in range(15)],
                "gene_description": [
                    f"Description for {self.symbols[gene_id]}"
                    for gene_id in self.gene_ids
                ],
                "regulation": ["not_significant"] * 15,
            }
        )

        expression_records = []
        for gene_index, gene_id in enumerate(self.gene_ids):
            expression_records.append(
                {
                    "gene_id": gene_id,
                    "GSM8439682": 10.0 + gene_index,
                    "GSM8439683": 20.0 + gene_index,
                    "GSM8439684": 30.0 + gene_index,
                    "GSM8439685": 12.0 + gene_index,
                    "GSM8439686": 22.0 + gene_index,
                    "GSM8439687": 32.0 + gene_index,
                }
            )
        self.expression = pd.DataFrame(expression_records)

        # SPL7 is intentionally absent from Table S5 U: absence means it was
        # not listed in this published DEG table, not that it was unexpressed.
        self.table_s5 = pd.DataFrame(
            {
                "Gene": [self.gene_ids[1]],
                "baseMean": [500.0],
                "Log2-FC": [0.4],
                "lfcSE": [0.1],
                "Stat.": [4.0],
                "P-value": [0.001],
                "P (adj.)": [0.02],
            }
        )

        self.temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.output_dir = Path(self.temp_dir.name)

    def test_reconstructs_curated_panel_and_spl7_summary(self):
        panel, sample_level = spl7.reconstruct_spl7_analysis(
            self.limma,
            self.expression,
            self.table_s5,
        )

        self.assertEqual(len(panel), 15)
        self.assertEqual(panel["gene_id"].tolist(), self.gene_ids)
        self.assertEqual(len(sample_level), 15)
        self.assertEqual(sample_level["gene_id"].tolist(), self.gene_ids)

        focal = panel.loc[panel["gene_id"] == spl7.SPL7_GENE_ID].iloc[0]
        self.assertEqual(focal["symbol"], "SPL7")
        self.assertAlmostEqual(focal["GSE273926_control_mean"], 20.0)
        self.assertAlmostEqual(focal["GSE273926_drought_mean"], 22.0)
        self.assertAlmostEqual(focal["GSE273926_descriptive_ratio"], 1.1)
        self.assertAlmostEqual(focal["GSE24177_P.Value"], 0.02)
        self.assertEqual(focal["GSE24177_probe_id"], "AT5G18830_at")
        self.assertEqual(
            focal["GSE24177_gene_description"],
            "Description for SPL7",
        )
        self.assertFalse(focal["GSE273926_in_published_DEG_list"])
        self.assertTrue(pd.isna(focal["GSE273926_published_log2FC"]))

    def test_missing_limma_candidate_is_preserved_as_not_found(self):
        limma = self.limma.loc[self.limma["gene_id"] != self.gene_ids[1]].copy()

        panel, _ = spl7.reconstruct_spl7_analysis(
            limma,
            self.expression,
            self.table_s5,
        )

        missing_row = panel.loc[panel["gene_id"] == self.gene_ids[1]].iloc[0]
        self.assertEqual(missing_row["GSE24177_regulation"], "not_found")
        self.assertEqual(missing_row["GSE24177_probe_id"], "")
        self.assertTrue(pd.isna(missing_row["GSE24177_P.Value"]))

    def test_rejects_duplicate_limma_candidate_gene_ids(self):
        duplicate = self.limma.iloc[[0]].copy()
        limma = pd.concat([self.limma, duplicate], ignore_index=True)

        with self.assertRaisesRegex(ValueError, "duplicate candidate gene IDs"):
            spl7.reconstruct_spl7_analysis(
                limma,
                self.expression,
                self.table_s5,
            )

    def test_rejects_duplicate_expression_candidate_gene_ids(self):
        expression = pd.concat(
            [self.expression, self.expression.iloc[[0]]],
            ignore_index=True,
        )

        with self.assertRaisesRegex(ValueError, "duplicate candidate gene IDs"):
            spl7.reconstruct_spl7_analysis(
                self.limma,
                expression,
                self.table_s5,
            )

    def test_rejects_duplicate_table_s5_candidate_gene_ids(self):
        duplicate = self.table_s5.copy()
        table_s5 = pd.concat([self.table_s5, duplicate], ignore_index=True)

        with self.assertRaisesRegex(ValueError, "duplicate candidate gene IDs"):
            spl7.reconstruct_spl7_analysis(
                self.limma,
                self.expression,
                table_s5,
            )

    def test_output_missing_is_not_written_without_write_permission(self):
        path = self.output_dir / "result.csv"
        frame = pd.DataFrame({"gene_id": [spl7.SPL7_GENE_ID], "value": [1.0]})

        result = spl7._handle_output(
            path,
            frame,
            ("value",),
            "test output",
            write=False,
            force=False,
        )

        self.assertFalse(result)
        self.assertFalse(path.exists())

    def test_output_write_creates_missing_file(self):
        path = self.output_dir / "result.csv"
        frame = pd.DataFrame({"gene_id": [spl7.SPL7_GENE_ID], "value": [1.0]})

        result = spl7._handle_output(
            path,
            frame,
            ("value",),
            "test output",
            write=True,
            force=False,
        )

        self.assertTrue(result)
        self.assertTrue(path.exists())
        pd.testing.assert_frame_equal(pd.read_csv(path), frame)

    def test_mismatched_existing_output_requires_force(self):
        path = self.output_dir / "result.csv"
        original = pd.DataFrame({"gene_id": [spl7.SPL7_GENE_ID], "value": [1.0]})
        replacement = pd.DataFrame({"gene_id": [spl7.SPL7_GENE_ID], "value": [2.0]})
        original.to_csv(path, index=False)

        refused = spl7._handle_output(
            path,
            replacement,
            ("value",),
            "test output",
            write=True,
            force=False,
        )
        self.assertFalse(refused)
        self.assertEqual(pd.read_csv(path).loc[0, "value"], 1.0)

        written = spl7._handle_output(
            path,
            replacement,
            ("value",),
            "test output",
            write=True,
            force=True,
        )
        self.assertTrue(written)
        self.assertEqual(pd.read_csv(path).loc[0, "value"], 2.0)


if __name__ == "__main__":
    unittest.main()
