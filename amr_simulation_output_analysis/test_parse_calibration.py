from __future__ import annotations

from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from .parse_calibration import (
    _agg_dataframes,
    _table_from_section,
    aggregate,
    parse_file,
)


class FixedWidthParserTests(unittest.TestCase):
    def test_internal_and_trailing_blank_cells_keep_their_positions(self):
        header = f"{'Label':<20}{'First':>10}{'Middle':>10}{'Last':>10}"
        first = f"{'Multi word label':<20}{'1':>10}{'':>10}{'3':>10}"
        second = f"{'Other label':<20}{'4':>10}{'5':>10}{'':>10}"
        frame = _table_from_section(["Synthetic", header, first, second])
        self.assertEqual(frame.columns.tolist(), ["Label", "First", "Middle", "Last"])
        self.assertEqual(frame.iloc[0].tolist(), ["Multi word label", "1", "", "3"])
        self.assertEqual(frame.iloc[1].tolist(), ["Other label", "4", "5", ""])

    def test_compact_complete_rows_remain_supported(self):
        section = [
            "Synthetic",
            "Label  Value  Note",
            "Multi word label  1.5  retained text",
        ]
        frame = _table_from_section(section, require_complete_rows=True)
        self.assertEqual(
            frame.iloc[0].tolist(), ["Multi word label", "1.5", "retained text"]
        )

    def test_ambiguous_incomplete_row_is_rejected_when_required(self):
        with self.assertRaisesRegex(ValueError, "Cannot determine.*column boundaries"):
            _table_from_section(
                ["Synthetic", "Label  First  Last", "row  1"],
                require_complete_rows=True,
            )

    def test_current_calibration_fixture_preserves_wide_cells(self):
        fixture = (
            Path(__file__).resolve().parents[1]
            / "archive"
            / "calibration_snapshots"
            / "calibration_summary_476463.txt"
        )
        parsed = parse_file(fixture)
        benchmarks = parsed["resistance_benchmarks"]
        row = benchmarks[
            (benchmarks["Bacteria"] == "Acinetobacter baumannii")
            & (benchmarks["Drug"] == "piperacillin")
        ].iloc[0]
        self.assertEqual(row["Class"], "Penicillins (J01C)")
        self.assertEqual(row["Inf sim (%)"], 66.48)
        self.assertEqual(row["Inf target (%)"], 70.0)
        self.assertTrue(pd.isna(row["Flags"]) or row["Flags"] == "")


class SemanticAggregationTests(unittest.TestCase):
    def test_reordered_rows_aggregate_by_key_not_position(self):
        first = pd.DataFrame({"Metric": ["A", "B"], "Value": [1.0, 10.0]})
        second = pd.DataFrame({"Metric": ["B", "A"], "Value": [30.0, 3.0]})
        result = _agg_dataframes([first, second], ["Metric"])
        self.assertEqual(result["Metric"].tolist(), ["A", "B"])
        self.assertEqual(result["Value"].tolist(), ["2.0 (1.1–2.9)", "20.0 (11.0–29.0)"])

    def test_subset_rows_and_columns_form_stable_unions(self):
        first = pd.DataFrame({"Metric": ["A", "B"], "Value": [1.0, 2.0]})
        second = pd.DataFrame(
            {"Metric": ["C", "A"], "Value": [4.0, 3.0], "Extra": [8.0, 6.0]}
        )
        result = _agg_dataframes([first, second], ["Metric"])
        self.assertEqual(result["Metric"].tolist(), ["A", "B", "C"])
        self.assertEqual(result.columns.tolist(), ["Metric", "Value", "Extra"])
        self.assertEqual(result.loc[result["Metric"] == "B", "Extra"].item(), "—")
        self.assertEqual(result.loc[result["Metric"] == "C", "Value"].item(), "4.0")

    def test_compound_keys_and_passthrough_targets_are_preserved(self):
        first = pd.DataFrame(
            {
                "Bacteria": ["E. coli", "E. coli"],
                "Drug": ["a", "b"],
                "Simulation": [1.0, 10.0],
                "Target": [5.0, 6.0],
            }
        )
        second = pd.DataFrame(
            {
                "Bacteria": ["E. coli", "E. coli"],
                "Drug": ["b", "a"],
                "Simulation": [30.0, 3.0],
                "Target": [600.0, 500.0],
            }
        )
        result = _agg_dataframes(
            [first, second], ["Bacteria", "Drug"], ["Target"]
        )
        self.assertEqual(result["Drug"].tolist(), ["a", "b"])
        self.assertEqual(result["Target"].tolist(), [5.0, 6.0])
        self.assertEqual(result["Simulation"].tolist(), ["2.0 (1.1–2.9)", "20.0 (11.0–29.0)"])

    def test_bacteria_display_annotation_does_not_split_identity(self):
        first = pd.DataFrame({"Bacteria": ["E. coli *"], "Value": [1.0]})
        second = pd.DataFrame({"Bacteria": ["E. coli"], "Value": [3.0]})
        result = _agg_dataframes([first, second], ["Bacteria"])
        self.assertEqual(len(result), 1)
        self.assertEqual(result.iloc[0]["Bacteria"], "E. coli *")
        self.assertEqual(result.iloc[0]["Value"], "2.0 (1.1–2.9)")

    def test_missing_null_blank_and_duplicate_keys_are_rejected(self):
        cases = [
            (pd.DataFrame({"Value": [1.0]}), "missing key columns"),
            (pd.DataFrame({"Metric": [np.nan], "Value": [1.0]}), "null key"),
            (pd.DataFrame({"Metric": ["  "], "Value": [1.0]}), "blank key"),
            (pd.DataFrame({"Metric": ["A", "A"], "Value": [1.0, 2.0]}), "duplicate keys"),
        ]
        for frame, message in cases:
            with self.subTest(message=message):
                with self.assertRaisesRegex(ValueError, message):
                    _agg_dataframes([frame], ["Metric"])

    def test_duplicate_columns_and_invalid_key_specification_are_rejected(self):
        duplicate_columns = pd.DataFrame([["A", 1.0]], columns=["Metric", "Metric"])
        with self.assertRaisesRegex(ValueError, "duplicate column names"):
            _agg_dataframes([duplicate_columns], ["Metric"])
        with self.assertRaisesRegex(ValueError, "nonempty, distinct key"):
            _agg_dataframes([pd.DataFrame({"Metric": ["A"]})], [])
        with self.assertRaisesRegex(ValueError, "nonempty, distinct key"):
            _agg_dataframes([pd.DataFrame({"Metric": ["A"]})], ["Metric", "Metric"])

    def test_public_aggregate_uses_compound_largest_contributor_identity(self):
        first = {
            "meta": {"run_id": "1"},
            "largest_contributors": pd.DataFrame(
                {
                    "Block": ["Resistance", "Resistance"],
                    "Target": ["A / drug", "B / drug"],
                    "Distance": [1.0, 10.0],
                }
            ),
        }
        second = {
            "meta": {"run_id": "2"},
            "largest_contributors": pd.DataFrame(
                {
                    "Block": ["Resistance", "Resistance"],
                    "Target": ["B / drug", "A / drug"],
                    "Distance": [30.0, 3.0],
                }
            ),
        }
        result = aggregate([first, second])["largest_contributors"]
        self.assertEqual(result["Target"].tolist(), ["A / drug", "B / drug"])
        self.assertEqual(result["Distance"].tolist(), ["2.0 (1.1–2.9)", "20.0 (11.0–29.0)"])


if __name__ == "__main__":
    unittest.main()
