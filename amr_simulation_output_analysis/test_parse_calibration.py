from __future__ import annotations

from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from .make_paper_tables import _figure_20_parse_calibration_summary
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


SERIOUS_TITLE = (
    "Serious Resistance Locus (marker-drug hospital vs community resistance gap)"
)


def _pandas_lines(frame: pd.DataFrame, na_rep: str = "NaN") -> list[str]:
    """Render a table with the pandas call that writes calibration summaries."""
    return frame.to_string(
        index=False, float_format=lambda x: f"{x:,.2f}", na_rep=na_rep
    ).splitlines()


def _parse_lines(lines: list[str]) -> dict:
    with patch(
        "amr_simulation_output_analysis.parse_calibration._read", return_value=lines
    ):
        return parse_file("calibration_summary_000001.txt")


class SingleSpaceColumnTests(unittest.TestCase):
    """pandas leaves one space before a cell or label that fills its column."""

    def serious_frame(self):
        return pd.DataFrame(
            {
                "Bacteria": ["organism with a long name", "organism b", "organism c"],
                "Marker drug(s)": ["drug_a", "synthetic_marker_drug_x", "drug_c, drug_d"],
                "Total New Infections": [12.0, 1234567.0, 5.0],
                "Overall Serious-R (%)": [0.0, 66.82, 1.0],
                "Hospital Serious-R (%)": [0.0, 100.0, np.nan],
                "Community Serious-R (%)": [0.0, 37.3, 1.5],
                "Sim H:C ratio": [np.nan, 2.68, np.nan],
                "Target H:C ratio": [3.5, 1.0, 1.0],
            }
        )

    def read_figure_rows(self, lines):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "calibration_summary_000001.txt"
            path.write_text("\n".join(lines), encoding="utf-8")
            return _figure_20_parse_calibration_summary(path)[0]

    def test_both_serious_locus_readers_keep_a_full_width_marker_apart(self):
        expected = self.serious_frame()
        lines = [
            SERIOUS_TITLE,
            *_pandas_lines(expected),
            "",
            "Syndrome Incidence Breakdown",
        ]
        self.assertIn(" organism b synthetic_marker_drug_x ", lines[3])
        pd.testing.assert_frame_equal(
            _parse_lines(lines)["serious_resistance_locus"], expected
        )
        pd.testing.assert_frame_equal(
            self.read_figure_rows(lines)[expected.columns.tolist()], expected
        )

    def test_misaligned_full_width_row_is_rejected_not_shifted(self):
        lines = [SERIOUS_TITLE, *_pandas_lines(self.serious_frame())]
        lines[3] = lines[3][1:]
        with self.assertRaisesRegex(ValueError, "Cannot determine.*column boundaries"):
            self.read_figure_rows(lines)

    def test_adjacent_numbers_text_labels_and_blanks_keep_their_positions(self):
        headline = pd.DataFrame(
            {
                "Metric": ["first metric", "second metric", "third metric"],
                "Simulation": [86.59, 0.0, np.nan],
                "Target": [100.0, 15.0, 30.0],
                "Delta": [-13.41, -15.0, np.nan],
                "Unit": ["millions", np.nan, "percent"],
            }
        )
        testing = pd.DataFrame(
            {
                "Metric": ["Identification", "Resistance testing"],
                "2025 window mean (%)": [10.24, 0.0],
                "Window": ["2025", "2025"],
                "Notes": ["first synthetic note", "second note"],
            }
        )
        for title, section, expected in (
            ("Headline Metrics", "headline_metrics", headline),
            ("Testing Summary (2025 Calibration Window)", "testing_summary", testing),
        ):
            for na_rep in ("NaN", ""):
                lines = [title, *_pandas_lines(expected, na_rep)]
                for saved in (lines, [line.rstrip() for line in lines]):
                    with self.subTest(
                        section=section, na_rep=na_rep, trimmed=saved is not lines
                    ):
                        pd.testing.assert_frame_equal(
                            _parse_lines(saved)[section], expected
                        )

    def test_repeats_match_contributors_by_full_width_target(self):
        targets = ["organism a / drug_a (Infection resistance)", "Infection deaths"]
        runs = []
        for distance in (4.0, 2.0):
            frame = pd.DataFrame(
                {
                    "Block": ["Infection resistance", "Headline"],
                    "Target": targets,
                    "Distance": [distance, 0.5],
                    "Detail": [f"gap={distance:.2f} pp, scale=1.00 pp", "within tolerance"],
                }
            )
            runs.append(_parse_lines(["Largest Contributors", *_pandas_lines(frame)]))
        result = aggregate(runs)["largest_contributors"]
        self.assertEqual(result["Target"].tolist(), targets)
        self.assertEqual(
            result["Distance"].tolist(), ["3.0 (2.1–3.9)", "0.50 (0.50–0.50)"]
        )

    def test_locus_bullets_are_not_read_as_mortality_rows(self):
        expected = pd.DataFrame(
            {"Bacteria": ["organism a"], "Deaths simulation (millions)": [0.25]}
        )
        parsed = _parse_lines(
            [
                "Bacteria Burden Benchmarks \u2014 Mortality (7)",
                *_pandas_lines(expected),
                "",
                "Resistance Locus Summary (hospital vs community)",
                "- Mean hospital any-R: 50.00%",
            ]
        )
        pd.testing.assert_frame_equal(parsed["bacteria_mortality"], expected)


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
