import logging
import tempfile
import unittest
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from .calibration_summary import (
    REGIONAL_CONDITIONAL,
    REGIONAL_PREVALENCE,
    REGIONAL_RESISTANCE_REGIONS,
    _calculate_regional_resistance_table,
    _load_bacteria_drug_matrix,
    _load_regional_resistance_sidecar,
    _validate_regional_values,
    _write_regional_resistance_summary,
)
from .parse_calibration import _split_sections, parse_file


LOGGER = "amr_simulation_output_analysis.calibration_summary"
BACTERIA = [f"bacterium_{index:02d}" for index in range(42)]
DRUGS = [f"drug_{index:02d}" for index in range(62)]
# The model emits p_stuartii (src/simulation/population.rs); the shipped
# reference tables label the same organism "Providencia stuartii".
ALIAS_BACTERIA = sorted(BACTERIA[:41] + ["p_stuartii"])


def full_frame(steps=(100, 101), run_id=123456, bacteria=BACTERIA):
    data = {"time_step": list(steps), "run_id": [run_id] * len(steps)}
    data.update({f"{name}_currently_infected": [0] * len(steps) for name in bacteria})
    data.update({f"{name}_currently_on_drug": [0] * len(steps) for name in DRUGS})
    for bacterium in bacteria:
        data.update({
            f"{bacterium}_infected_with_any_r_positive_{drug}": [0] * len(steps)
            for drug in DRUGS
        })
    return pd.DataFrame(data)


def sidecar_frame(steps=(100, 101), run_id=123456, bacteria=BACTERIA):
    count = len(steps)
    data = {
        "schema_version": ["amr.v3-regional-resistance.v1"] * count,
        "time_step": list(steps),
        "run_id": [run_id] * count,
        "regional_resistance_collected": [1] * count,
    }
    for region, _ in REGIONAL_RESISTANCE_REGIONS:
        for bacterium in bacteria:
            prefix = f"regional_resistance_{region}_{bacterium}"
            data[f"{prefix}_infected_count"] = [0] * count
            for drug in DRUGS:
                data[f"{prefix}_{drug}_positive_count"] = [0] * count
                data[f"{prefix}_{drug}_any_r_sum"] = [0.0] * count
    frame = pd.DataFrame(data)
    frame.attrs.update({"bacteria": bacteria, "drugs": DRUGS})
    return frame


def targets():
    return pd.DataFrame([
        {"bacteria_slug": BACTERIA[0], "drug_slug": DRUGS[0], "target": 0.5},
        {"bacteria_slug": BACTERIA[1], "drug_slug": DRUGS[0], "target": 0.5},
    ])


def set_pair(frame, bacterium, infected, positive, sums, region="africa", drug=DRUGS[0]):
    prefix = f"regional_resistance_{region}_{bacterium}"
    frame[f"{prefix}_infected_count"] = infected
    frame[f"{prefix}_{drug}_positive_count"] = positive
    frame[f"{prefix}_{drug}_any_r_sum"] = sums


class RegionalResistanceAggregationTests(unittest.TestCase):
    def test_sum_time_per_pair_then_equal_weight_pairs(self):
        frame = sidecar_frame()
        set_pair(frame, BACTERIA[0], [1, 99], [1, 9], [0.2, 7.2])
        set_pair(frame, BACTERIA[1], [100, 100], [0, 0], [0, 0])
        table, unavailable = _calculate_regional_resistance_table(
            frame, targets(), targets()
        )
        africa = table.set_index("Region").loc["Africa"]
        self.assertIsNone(unavailable)
        self.assertAlmostEqual(africa[REGIONAL_PREVALENCE], 5.0)
        self.assertAlmostEqual(africa[REGIONAL_CONDITIONAL], 74.0)
        self.assertEqual(africa["Prevalence pairs"], 2)
        self.assertEqual(africa["Conditional pairs"], 1)

    def test_zero_infections_are_missing_and_observed_zero_resistance_is_zero(self):
        frame = sidecar_frame()
        set_pair(frame, BACTERIA[0], [10, 10], [0, 0], [0, 0])
        table, _ = _calculate_regional_resistance_table(frame, targets(), targets())
        rows = table.set_index("Region")
        self.assertEqual(rows.loc["Africa", REGIONAL_PREVALENCE], 0.0)
        self.assertTrue(pd.isna(rows.loc["Africa", REGIONAL_CONDITIONAL]))
        self.assertTrue(pd.isna(rows.loc["Europe", REGIONAL_PREVALENCE]))

    def test_prevalence_and_conditional_use_disjoint_target_rosters(self):
        frame = sidecar_frame()
        set_pair(frame, BACTERIA[0], [10, 10], [10, 10], [4, 4])
        set_pair(frame, BACTERIA[1], [100, 100], [50, 50], [40, 40])
        prevalence = pd.DataFrame([
            {"bacteria_slug": BACTERIA[0], "drug_slug": DRUGS[0], "target": 0.5},
            {"bacteria_slug": BACTERIA[2], "drug_slug": DRUGS[0], "target": np.nan},
        ])
        conditional = pd.DataFrame([
            {"bacteria_slug": BACTERIA[1], "drug_slug": DRUGS[0], "target": 0.4},
            {"bacteria_slug": BACTERIA[2], "drug_slug": DRUGS[0], "target": np.nan},
        ])
        table, _ = _calculate_regional_resistance_table(
            frame, prevalence, conditional
        )
        africa = table.set_index("Region").loc["Africa"]
        self.assertEqual(africa[REGIONAL_PREVALENCE], 100.0)
        self.assertEqual(africa["Prevalence pairs"], 1)
        self.assertEqual(africa[REGIONAL_CONDITIONAL], 80.0)
        self.assertEqual(africa["Conditional pairs"], 1)


class RegionalResistanceLoaderTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.full_path = self.root / "simulation_summary_123456_repeat_2.csv"
        self.sidecar_path = self.root / "regional_resistance_123456_repeat_2.csv"
        self.full = full_frame()

    def tearDown(self):
        self.temp.cleanup()

    def write(self, frame):
        frame.to_csv(self.sidecar_path, index=False)

    def reference(self, name, text):
        path = self.root / name
        path.write_text(text, encoding="utf-8")
        return _load_bacteria_drug_matrix(path)

    def test_reference_providencia_label_reads_the_emitted_p_stuartii_axis(self):
        self.full = full_frame(bacteria=ALIAS_BACTERIA)
        data = sidecar_frame(bacteria=ALIAS_BACTERIA)
        set_pair(data, "p_stuartii", [4, 6], [1, 3], [0.5, 1.5])
        set_pair(data, "p_stuartii", [4, 6], [2, 2], [0.5, 0.5], drug=DRUGS[1])
        self.write(data)
        # Both spellings canonicalise to providencia_stuartii and must count once.
        prevalence = self.reference(
            "prevalence.csv",
            "Bacteria,drug_00,drug_01\nProvidencia stuartii,0.5,.\nP stuartii,0.5,.\n",
        )
        conditional = self.reference(
            "average.csv", "Bacteria,drug_00,drug_01\nProvidencia stuartii,0.6,0.7\n"
        )
        with patch.object(logging.getLogger(LOGGER), "warning") as warning:
            loaded, unavailable = _load_regional_resistance_sidecar(
                self.full_path, self.full, self.full["time_step"], prevalence, conditional
            )
        self.assertIsNone(unavailable)
        warning.assert_not_called()
        loaded_columns = set(loaded.attrs["loaded_columns"])
        self.assertEqual(loaded_columns - set(data.columns), set())
        self.assertFalse(any("providencia" in column for column in loaded_columns))
        alias_columns = {
            f"regional_resistance_{region}_p_stuartii_{drug}_{field}"
            for region, _ in REGIONAL_RESISTANCE_REGIONS
            for drug in DRUGS[:2]
            for field in ("positive_count", "any_r_sum")
        }
        self.assertEqual(alias_columns - loaded_columns, set())
        self.assertEqual(loaded.attrs["prevalence_pairs"], {("p_stuartii", DRUGS[0])})
        self.assertEqual(
            loaded.attrs["conditional_pairs"],
            {("p_stuartii", DRUGS[0]), ("p_stuartii", DRUGS[1])},
        )
        metadata = loaded.attrs.copy()
        table, unavailable = _calculate_regional_resistance_table(loaded, prevalence, conditional)
        self.assertEqual(loaded.attrs, metadata)
        self.assertIsNone(unavailable)
        rows = table.set_index("Region")
        self.assertAlmostEqual(rows.loc["Africa", REGIONAL_PREVALENCE], 40.0)
        self.assertEqual(rows.loc["Africa", "Prevalence pairs"], 1)
        self.assertAlmostEqual(rows.loc["Africa", REGIONAL_CONDITIONAL], 37.5)
        self.assertEqual(rows.loc["Africa", "Conditional pairs"], 2)
        self.assertEqual(rows.drop(index="Africa")["Prevalence pairs"].tolist(), [0] * 5)
        in_memory, _ = _calculate_regional_resistance_table(data, prevalence, conditional)
        pd.testing.assert_frame_equal(table, in_memory)

    def test_only_truly_unsupported_reference_labels_are_reported(self):
        self.full = full_frame(bacteria=ALIAS_BACTERIA)
        data = sidecar_frame(bacteria=ALIAS_BACTERIA)
        set_pair(data, "p_stuartii", [4, 6], [1, 3], [0.5, 1.5])
        self.write(data)
        reference = self.reference(
            "reference.csv",
            "Bacteria,drug_00,unmodelled_drug\n"
            "Providencia stuartii,0.5,0.5\n"
            "Unmodelled bacterium,0.5,.\n",
        )
        with self.assertLogs(LOGGER, level="WARNING") as messages:
            loaded, unavailable = _load_regional_resistance_sidecar(
                self.full_path, self.full, self.full["time_step"], reference, reference
            )
        self.assertIsNone(unavailable)
        self.assertEqual(len(messages.output), 1)
        message = messages.output[0]
        self.assertIn("2 reference pairs", message)
        self.assertIn("unsupported bacteria: unmodelled_bacterium;", message)
        self.assertIn("unsupported drugs: unmodelled_drug)", message)
        self.assertNotIn("stuartii", message)
        self.assertFalse(any("unmodelled" in column for column in loaded.attrs["loaded_columns"]))
        table, _ = _calculate_regional_resistance_table(loaded, reference, reference)
        africa = table.set_index("Region").loc["Africa"]
        self.assertAlmostEqual(africa[REGIONAL_PREVALENCE], 40.0)
        self.assertEqual(africa["Prevalence pairs"], 1)
        self.assertAlmostEqual(africa[REGIONAL_CONDITIONAL], 50.0)
        self.assertEqual(africa["Conditional pairs"], 1)

    def test_alias_keeps_the_emitted_companion_schema_and_field_checks(self):
        self.full = full_frame(bacteria=ALIAS_BACTERIA)
        reference = self.reference("reference.csv", "Bacteria,drug_00\nProvidencia stuartii,0.5\n")
        malformed = sidecar_frame(bacteria=ALIAS_BACTERIA)
        set_pair(malformed, "p_stuartii", [1, 1], [2, 1], [0.5, 0.5])
        cases = {
            "companion renamed to the reference label": (
                sidecar_frame(bacteria=sorted(BACTERIA[:41] + ["providencia_stuartii"])),
                "axes are incomplete",
            ),
            "companion lacks a referenced alias field": (
                sidecar_frame(bacteria=ALIAS_BACTERIA).drop(
                    columns=[f"regional_resistance_africa_p_stuartii_{DRUGS[0]}_any_r_sum"]
                ),
                "axes are incomplete",
            ),
            "referenced alias counts are malformed": (malformed, "positive counts are invalid"),
        }
        for name, (frame, message) in cases.items():
            with self.subTest(name):
                self.write(frame)
                with self.assertRaisesRegex(ValueError, message):
                    _load_regional_resistance_sidecar(
                        self.full_path, self.full, self.full["time_step"], reference, reference
                    )

    def test_two_emitted_names_for_one_reference_label_are_rejected(self):
        axis = sorted(BACTERIA[:40] + ["p_stuartii", "providencia_stuartii"])
        self.full = full_frame(bacteria=axis)
        frame = sidecar_frame(bacteria=axis)
        self.write(frame)
        reference = self.reference("reference.csv", "Bacteria,drug_00\nProvidencia stuartii,0.5\n")
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            _load_regional_resistance_sidecar(
                self.full_path, self.full, self.full["time_step"], reference, reference
            )
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            _calculate_regional_resistance_table(frame, reference, reference)

    def test_external_reference_labels_do_not_expand_the_verified_schema(self):
        data = sidecar_frame()
        set_pair(data, BACTERIA[0], [2, 2], [1, 1], [0.3, 0.7])
        self.write(data)
        reference = pd.concat([targets(), pd.DataFrame([
            {"bacteria_slug": "unmodelled", "drug_slug": DRUGS[0], "target": 0.5},
            {"bacteria_slug": BACTERIA[0], "drug_slug": "unmodelled", "target": 0.5},
        ])], ignore_index=True)
        with self.assertLogs("amr_simulation_output_analysis.calibration_summary", level="WARNING") as messages:
            loaded, unavailable = _load_regional_resistance_sidecar(
                self.full_path, self.full, self.full["time_step"], reference, reference
            )
        self.assertIsNone(unavailable)
        self.assertIn("2 reference pairs", " ".join(messages.output))
        self.assertFalse(any("unmodelled" in column for column in loaded))
        result, _ = _calculate_regional_resistance_table(loaded, reference, reference)
        baseline, _ = _calculate_regional_resistance_table(data, targets(), targets())
        pd.testing.assert_frame_equal(result, baseline)
        self.write(data.drop(columns=["regional_resistance_africa_bacterium_00_drug_00_any_r_sum"]))
        with self.assertRaisesRegex(ValueError, "axes are incomplete"):
            _load_regional_resistance_sidecar(
                self.full_path, self.full, self.full["time_step"], reference, reference
            )

    def test_complete_schema_and_repeat_identity_round_trip(self):
        self.write(sidecar_frame())
        loaded, unavailable = _load_regional_resistance_sidecar(
            self.full_path, self.full, self.full["time_step"], targets(), targets()
        )
        self.assertIsNone(unavailable)
        self.assertEqual(loaded.attrs["bacteria"], BACTERIA)
        self.assertEqual(loaded.attrs["drugs"], DRUGS)

    def test_numeric_run_id_is_independent_of_filename_artifact_token(self):
        self.full = full_frame(run_id=42)
        self.write(sidecar_frame(run_id=42))
        loaded, unavailable = _load_regional_resistance_sidecar(
            self.full_path,
            self.full,
            self.full["time_step"],
            targets(),
            targets(),
        )
        self.assertIsNone(unavailable)
        self.assertEqual(set(loaded["run_id"]), {42})

    def test_baseline_run_zero_and_repeat_artifact_flow_to_report_parser(self):
        self.full = full_frame(run_id=0)
        self.full["policy_option"] = 0
        self.write(sidecar_frame(run_id=0))
        loaded, unavailable = _load_regional_resistance_sidecar(
            self.full_path,
            self.full,
            self.full["time_step"],
            targets(),
            targets(),
        )
        self.assertIsNone(unavailable)
        table, unavailable = _calculate_regional_resistance_table(
            loaded,
            targets(),
            targets(),
        )
        self.assertIsNone(unavailable)
        output = StringIO()
        _write_regional_resistance_summary(
            output,
            table,
            None,
            "2022-2025 calibration window; baseline policy 0",
        )
        with patch(
            "amr_simulation_output_analysis.parse_calibration._read",
            return_value=output.getvalue().splitlines(),
        ):
            parsed = parse_file("calibration_summary_123456_repeat_2.txt")
        self.assertEqual(len(parsed["regional_resistance"]), 6)
        self.assertEqual(set(loaded["run_id"]), {0})

    def test_chunked_reader_keeps_only_window_rows_across_boundaries(self):
        self.full = full_frame(steps=range(10))
        self.write(sidecar_frame(steps=range(10)))
        with patch.object(pd, "read_csv", wraps=pd.read_csv) as reader:
            loaded, unavailable = _load_regional_resistance_sidecar(
                self.full_path,
                self.full,
                range(2, 8),
                targets(),
                targets(),
                chunk_size=3,
            )
        self.assertIsNone(unavailable)
        self.assertEqual(loaded["time_step"].tolist(), list(range(2, 8)))
        self.assertEqual(loaded.attrs["peak_chunk_rows"], 3)
        self.assertLess(len(loaded.attrs["loaded_columns"]), 1000)
        data_calls = [
            call for call in reader.call_args_list
            if call.kwargs.get("chunksize") is not None
        ]
        self.assertEqual(len(data_calls), 1)
        self.assertEqual(data_calls[0].kwargs["chunksize"], 3)
        self.assertIn("usecols", data_calls[0].kwargs)
        self.assertTrue(all(
            "chunksize" in call.kwargs or call.kwargs.get("nrows") == 0
            for call in reader.call_args_list
        ))

    def test_absent_sidecar_is_explicitly_unavailable(self):
        loaded, unavailable = _load_regional_resistance_sidecar(
            self.full_path, self.full, self.full["time_step"], targets(), targets()
        )
        self.assertIsNone(loaded)
        self.assertIn("absent", unavailable)

    def test_missing_or_mismatched_days_after_the_window_are_rejected(self):
        for steps in ((100, 102), (100,)):
            with self.subTest(steps=steps):
                self.write(sidecar_frame(steps=steps))
                with self.assertRaisesRegex(ValueError, "time rows"):
                    _load_regional_resistance_sidecar(
                        self.full_path, self.full, [100], targets(), targets(), chunk_size=1
                    )

    def test_mismatched_run_identity_is_rejected(self):
        frame = sidecar_frame(run_id=654321)
        self.write(frame)
        with self.assertRaisesRegex(ValueError, "run_id"):
            _load_regional_resistance_sidecar(
                self.full_path, self.full, self.full["time_step"], targets(), targets()
            )

    def test_boolean_or_missing_identity_values_are_rejected(self):
        self.full = full_frame(steps=(0, 1), run_id=1)
        data = sidecar_frame(steps=(0, 1), run_id=1)
        for name, values, message in (
            ("time_step", [False, True], "time_step"),
            ("run_id", [True, True], "run_id"),
            ("regional_resistance_collected", [True, True], "collection marker"),
            ("regional_resistance_collected", [1, None], "collection marker"),
        ):
            with self.subTest(name=name, values=values):
                self.write(data.assign(**{name: values}))
                with self.assertRaisesRegex(ValueError, message):
                    _load_regional_resistance_sidecar(
                        self.full_path, self.full, [1], targets(), targets()
                    )

    def test_duplicate_time_is_rejected(self):
        frame = sidecar_frame()
        frame["time_step"] = [100, 100]
        self.write(frame)
        with self.assertRaisesRegex(ValueError, "unique and increasing"):
            _load_regional_resistance_sidecar(
                self.full_path, self.full, [100], targets(), targets(), chunk_size=1
            )

    def test_partial_axes_are_rejected(self):
        frame = sidecar_frame().drop(columns=["regional_resistance_oceania_bacterium_41_drug_61_any_r_sum"])
        self.write(frame)
        with self.assertRaisesRegex(ValueError, "axes are incomplete"):
            _load_regional_resistance_sidecar(
                self.full_path, self.full, self.full["time_step"], targets(), targets()
            )

    def test_late_decimal_cannot_hide_an_excess_positive_count(self):
        def validate(first, last):
            csv = StringIO("infected,positive\n" + first + "\n" + "1,1\n" * 511 + last + "\n")
            with pd.read_csv(csv, chunksize=2048, low_memory=False) as reader:
                chunk = next(reader)
            _validate_regional_values(chunk, ["infected"], {"positive": "infected"}, {})

        # Day 512 determines the inferred dtype for day zero. A float64 can
        # round the two different counts on day zero to the same value.
        for last in ("1,1.0", "1.0,1"):
            with self.subTest(last=last), self.assertRaisesRegex(ValueError, "counts parsed as floats"):
                validate("9007199254740992,9007199254740993", last)
        validate("9007199254740993,9007199254740993", "1,1")
        validate("100,99", "1.0,1.0")

    def test_sum_tolerance_preserves_integer_bounds_in_mixed_csv_columns(self):
        def validate(limit, total, later="1", fractional="1.000000001"):
            csv = StringIO(
                "infected,positive,other,total,fractional\n"
                f"{limit},{limit},1,{total},{fractional}\n"
                f"1,1,1,{later},0.5\n"
            )
            chunk = pd.read_csv(csv, low_memory=False)
            _validate_regional_values(
                chunk, ["infected"], {"positive": "infected", "other": "infected"},
                {"total": "positive", "fractional": "other"},
            )

        validate(2**53, 2**53)
        for limit in (2**53, 2**63 - 1):
            with self.subTest(limit=limit), self.assertRaisesRegex(ValueError, "sums exceed"):
                validate(limit, limit + 1)
        with self.assertRaisesRegex(ValueError, "sums parsed as floats"):
            validate(2**53, 2**53 + 1, later="1.0")
        with self.assertRaisesRegex(ValueError, "sums exceed"):
            validate(2**53, 2**53, fractional="1.000000002")

    def test_boolean_and_missing_values_cannot_pass_as_numeric_measurements(self):
        for rows in (
            "2,True,0\n2,False,0\n",
            "2,1,0\n2,False,0\n",
            "2,1,0\n2,,0\n",
            "2,1,True\n2,1,False\n",
        ):
            with self.subTest(rows=rows):
                chunk = pd.read_csv(StringIO("infected,positive,sum\n" + rows), low_memory=False)
                with self.assertRaisesRegex(ValueError, "finite"):
                    _validate_regional_values(
                        chunk, ["infected"], {"positive": "infected"}, {"sum": "positive"}
                    )

    def test_regional_limits_use_matching_columns_and_exact_counts(self):
        infected = ["small", "large"]
        positives = {"a": "large", "b": "small", "c": "small"}
        sums = {"sum_b": "b", "sum_a": "a"}
        valid = pd.DataFrame({
            "small": [3], "large": [2**53], "sum_a": [5.0],
            "a": [2**53], "b": [1], "c": [3], "sum_b": [1.0 + 1e-9],
        })
        _validate_regional_values(valid, infected, positives, sums)
        _validate_regional_values(valid, infected, {}, {})
        for column, value, message in (
            ("small", 3.25, "infected counts"),
            ("a", 2**53 + 1, "positive counts"),
            ("b", 1.25, "positive counts"),
            ("c", 4, "positive counts"),
            ("sum_b", 1.0 + 2e-9, "sums exceed"),
            ("sum_a", "invalid", "finite"),
            ("small", -1, "non-negative"),
            ("b", np.nan, "finite"),
        ):
            with self.subTest(column=column, value=value):
                invalid = valid.copy()
                invalid[column] = value
                with self.assertRaisesRegex(ValueError, message):
                    _validate_regional_values(invalid, infected, positives, sums)

    def test_values_before_the_selected_window_still_get_validated(self):
        prefix = f"regional_resistance_africa_{BACTERIA[0]}_{DRUGS[0]}"
        infected = f"regional_resistance_africa_{BACTERIA[0]}_infected_count"
        cases = [
            (f"{prefix}_any_r_sum", np.inf, "finite"),
            (f"{prefix}_positive_count", 2, "positive counts"),
            (f"{prefix}_any_r_sum", 2.0, "sums exceed positive"),
        ]
        for column, value, message in cases:
            with self.subTest(column=column):
                frame = sidecar_frame()
                frame[infected] = 1
                frame[f"{prefix}_positive_count"] = 1
                frame[f"{prefix}_any_r_sum"] = 0.5
                frame.loc[0, column] = value
                self.write(frame)
                with self.assertRaisesRegex(ValueError, message):
                    _load_regional_resistance_sidecar(
                        self.full_path,
                        self.full,
                        [101],
                        targets(),
                        targets(),
                        chunk_size=1,
                    )


class RegionalResistanceReportTests(unittest.TestCase):
    def test_parser_round_trip_preserves_missing_rows_and_adjacent_sections(self):
        table, _ = _calculate_regional_resistance_table(
            sidecar_frame(), targets(), targets()
        )
        output = StringIO()
        output.write("Overall Resistance Fit\nComponent  Value\nInfection  1.0\n\n")
        _write_regional_resistance_summary(output, table, None, "2022-2025 calibration window")
        output.write("Per-Bacteria Mean |simulation - target|\nBacteria  Value\nA  2.0\n")
        text = output.getvalue()
        sections = _split_sections(text.splitlines())
        self.assertIn("regional_resistance", sections)
        self.assertNotIn("Africa", "\n".join(sections["overall_resistance_fit"]))
        self.assertIn("---", text)
        self.assertIn("do not change the calibration score", text)
        with patch("amr_simulation_output_analysis.parse_calibration._read", return_value=text.splitlines()):
            parsed = parse_file("calibration_summary_123456.txt")
        self.assertEqual(len(parsed["regional_resistance"]), 6)
        self.assertTrue(pd.isna(parsed["regional_resistance"].set_index("Region").loc["Africa", REGIONAL_PREVALENCE]))


if __name__ == "__main__":
    unittest.main()
