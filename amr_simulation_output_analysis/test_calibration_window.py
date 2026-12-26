import unittest
from contextlib import ExitStack, contextmanager, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd

from amr_simulation_output_analysis import calibration_summary as calibration
from amr_simulation_output_analysis import regional_overlap
from amr_simulation_output_analysis.config import PlotConfig
from amr_simulation_output_analysis.parse_calibration import parse_file


FIRST_STEP = 33_580
END_STEP = 35_040


def daily_frame(steps=None, *, policy=0, run_id=123456):
    days = np.asarray(
        list(range(FIRST_STEP, END_STEP)) if steps is None else list(steps)
    )
    data = {
        "time_step": days,
        "time_in_years": np.round(days.astype(float) / 365, 3).astype(
            "float32"
        ),
        "policy_option": policy,
        "run_id": run_id,
        "total_population": 1000,
        "deaths_sepsis_model_scope": 0,
        "deaths_infection_non_sepsis_model_scope": 0,
    }
    data.update({
        f"syndrome_{syndrome_id}_infection_acquisition_people_count": 0
        for syndrome_id in range(1, 11)
    })
    return pd.DataFrame(data)


class ExactWindowTests(unittest.TestCase):
    def test_requested_slice_is_exact_end_exclusive_and_never_substituted(self):
        frame = pd.DataFrame(
            {"observation": ["before", "first", "last", "after"]}
        )
        years = pd.Series([2021.999, 2022.0, 2025.999, 2026.0])
        selected = calibration._ensure_year_slice(
            frame, years, 2025, window_years_before=3
        )
        self.assertEqual(selected["observation"].tolist(), ["first", "last"])

        unavailable = calibration._ensure_year_slice(
            frame.iloc[:2], pd.Series([2000.0, 2000.5]), 2025,
            window_years_before=3,
        )
        self.assertTrue(unavailable.empty)
        self.assertEqual(unavailable.columns.tolist(), frame.columns.tolist())

    def test_slice_preserves_mask_alignment_order_and_exact_values(self):
        frame = pd.DataFrame({
            "count": [2**53 + 1, 11, 13, 17],
            "value": np.array([1.0, -0.0, 1 / 3, np.nan], dtype="float32"),
        }, index=[9, 7, 3, 8])
        years = pd.Series([2024, 2025, 2025, pd.NA], index=frame.index, dtype="Int64")
        for calendar in (
            years,
            years.iloc[[1, 2, 3, 0]],
            years.mask(years.index == 9, 2025).mask(years.index == 7, 2024),
        ):
            with self.subTest(calendar=calendar.tolist()):
                expected = frame.loc[calendar.eq(2025)]
                actual = calibration._ensure_year_slice(frame, calendar, 2025)
                pd.testing.assert_frame_equal(actual, expected, check_exact=True)
                self.assertEqual(
                    actual["value"].to_numpy().tobytes(), expected["value"].to_numpy().tobytes()
                )

    def test_complete_window_accepts_shuffled_rows_and_exact_duration(self):
        frame = daily_frame().sample(frac=1, random_state=7)
        original = frame.copy(deep=True)
        duration = calibration._validate_calibration_window(
            frame, 2025, window_years_before=3
        )
        self.assertEqual(duration, 4.0)
        pd.testing.assert_frame_equal(frame, original)

    def test_missing_duplicate_and_substituted_periods_are_rejected(self):
        complete = daily_frame()
        cases = {
            "missing first": complete.iloc[1:],
            "missing last": complete.iloc[:-1],
            "internal gap": complete.drop(index=700),
            "extra duplicate": pd.concat(
                [complete, complete.iloc[[0]]], ignore_index=True
            ),
            "duplicate replacing day": complete.assign(
                time_step=complete["time_step"].mask(complete.index == 1, FIRST_STEP)
            ),
            "wrong interval": daily_frame(range(70 * 365, 74 * 365)),
        }
        for label, frame in cases.items():
            with self.subTest(case=label):
                with self.assertRaises(calibration.CalibrationWindowError):
                    calibration._validate_calibration_window(
                        frame, 2025, window_years_before=3
                    )

    def test_time_step_must_be_present_finite_nonnegative_and_integral(self):
        with self.assertRaises(calibration.CalibrationWindowError):
            calibration._validate_calibration_window(
                daily_frame().drop(columns="time_step"),
                2025,
                window_years_before=3,
            )
        for value in (np.nan, np.inf, -1, float(2**63), FIRST_STEP + 0.5, "bad"):
            with self.subTest(value=value):
                frame = daily_frame()
                frame["time_step"] = frame["time_step"].astype(object)
                frame.loc[0, "time_step"] = value
                with self.assertRaises(calibration.CalibrationWindowError):
                    calibration._validate_calibration_window(
                        frame, 2025, window_years_before=3
                    )

    def test_one_explicit_run_identity_is_required(self):
        cases = {
            "missing column": daily_frame().drop(columns="run_id"),
            "missing value": daily_frame().assign(
                run_id=lambda frame: frame["run_id"].mask(frame.index == 0)
            ),
            "mixed runs": daily_frame().assign(
                run_id=lambda frame: frame["run_id"].mask(
                    frame.index >= 700, 654321
                )
            ),
        }
        for label, frame in cases.items():
            with self.subTest(case=label):
                with self.assertRaises(calibration.CalibrationWindowError):
                    calibration._validate_calibration_window(
                        frame, 2025, window_years_before=3
                    )


class CalibrationContextAdmissionTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.config = PlotConfig(output_dir=self.root)
        self.targets = calibration.CalibrationTargets(
            target_year=2025,
            headline_metrics=[],
            resistance_target_path=self.root / "unused.csv",
            world_population=1000,
            calibration_score_config={"enabled": False},
        )

    @contextmanager
    def source_frame(self, frame, source_path=None):
        cache = Mock()
        cache.get_simulation_data.return_value = frame
        cache.get_simulation_csv_path.return_value = source_path or (
            self.root / "simulation_summary_123456.csv"
        )
        with ExitStack() as stack:
            stack.enter_context(patch.object(calibration, "DataCache", return_value=cache))
            stack.enter_context(
                patch.object(
                    calibration.CalibrationTargets,
                    "load",
                    return_value=self.targets,
                )
            )
            headline = stack.enter_context(
                patch.object(
                    calibration, "_build_headline_table", return_value=pd.DataFrame()
                )
            )
            stack.enter_context(
                patch.object(
                    calibration,
                    "_calculate_testing_summary_table",
                    return_value=pd.DataFrame(),
                )
            )
            stack.enter_context(
                patch.object(
                    calibration,
                    "_calculate_microbiome_resistance_table",
                    return_value=pd.DataFrame(),
                )
            )
            stack.enter_context(
                patch.object(
                    calibration, "_calculate_drug_class_table", return_value=pd.DataFrame()
                )
            )
            stack.enter_context(
                patch.object(
                    calibration,
                    "_calculate_drug_class_history_table",
                    return_value=pd.DataFrame(),
                )
            )
            stack.enter_context(
                patch.object(
                    calibration, "_calculate_resistance_table", return_value=pd.DataFrame()
                )
            )
            yield headline

    def test_short_run_keeps_independent_plots_but_cannot_publish_a_summary(self):
        with self.source_frame(daily_frame([0, 1])) as headline:
            self.assertIsNone(calibration.get_resistance_benchmark_table(self.config))
            with self.assertRaises(calibration.CalibrationWindowError):
                calibration.generate_calibration_summary(self.config)
            headline.assert_not_called()

    def test_optional_panel_does_not_hide_invalid_time_series(self):
        for steps in ([0, 2], [0, 0], [1, 2], [0, 2, 2]):
            with self.subTest(steps=steps), self.source_frame(daily_frame(steps)):
                with self.assertRaises(calibration.CalibrationWindowError):
                    calibration.get_resistance_benchmark_table(self.config)

    def test_figure_12_uses_the_same_benchmark_without_building_the_summary(self):
        # A broken sidecar must still be reported by the summary, but it is
        # not a source for the global resistance series in Figure 12.
        with self.source_frame(daily_frame()) as headline, patch.object(
            calibration, "_load_regional_resistance_sidecar",
            side_effect=ValueError("bad regional data"),
        ) as regional:
            benchmark = calibration.get_resistance_benchmark_table(self.config)
            self.assertIsNotNone(benchmark)
            regional.assert_not_called()
            headline.assert_not_called()
            with self.assertRaisesRegex(ValueError, "bad regional data"):
                calibration._gather_calibration_context(self.config)
            regional.assert_called_once()

    def test_prepared_regional_report_replaces_only_the_serial_read(self):
        prepared = pd.DataFrame(columns=calibration.REGIONAL_COLUMNS)
        prevalence, severity = pd.DataFrame(), pd.DataFrame()
        with (
            self.source_frame(daily_frame()),
            patch.object(calibration, "_load_resistance_targets", return_value=(prevalence, severity)),
            patch.object(regional_overlap, "take_regional_report", return_value=prepared) as take,
            patch.object(calibration, "_load_regional_resistance_sidecar") as serial,
        ):
            context = calibration._gather_calibration_context(self.config)
        serial.assert_not_called()
        self.assertIs(context["regional_resistance_df"], prepared)
        self.assertIsNone(context["regional_resistance_unavailable"])
        # A mismatch here would silently discard every prepared report.
        *_, selected, scored_prevalence, scored_severity = take.call_args.args
        self.assertEqual(selected.tolist(), list(range(FIRST_STEP, END_STEP)))
        self.assertIs(scored_prevalence, prevalence)
        self.assertIs(scored_severity, severity)

    def test_complete_baseline_window_is_sorted_without_mutating_input(self):
        baseline = daily_frame().sample(frac=1, random_state=7)
        outside = daily_frame([0, FIRST_STEP - 1, END_STEP])
        counterfactual = daily_frame(policy=2, run_id=654321)
        frame = pd.concat([outside, counterfactual, baseline], ignore_index=True)
        original = frame.copy(deep=True)
        with self.source_frame(frame):
            context = calibration._gather_calibration_context(self.config)
        self.assertEqual(context["window_years"], 4.0)
        self.assertEqual(
            context["year_df"]["time_step"].tolist(),
            list(range(FIRST_STEP, END_STEP)),
        )
        self.assertEqual(context["year_df"]["run_id"].unique().tolist(), [123456])
        pd.testing.assert_frame_equal(frame, original)

    def test_invalid_window_stops_before_scoring_or_report_replacement(self):
        summary = self.root / "calibration_summary_123456.txt"
        summary.write_text("previous valid summary", encoding="utf-8")
        before = summary.read_bytes()
        with self.source_frame(daily_frame().iloc[1:]) as headline:
            with patch.object(calibration, "_calculate_calibration_score") as score:
                with self.assertRaises(calibration.CalibrationWindowError):
                    calibration.generate_calibration_summary(self.config)
                headline.assert_not_called()
                score.assert_not_called()
        self.assertEqual(summary.read_bytes(), before)

    def test_summary_names_the_verified_reference_set_and_digest(self):
        self.targets = calibration.CalibrationTargets.load(calibration.REPO_ROOT)
        self.targets.calibration_score_config = {"enabled": False}
        with self.source_frame(daily_frame()):
            output = calibration.generate_calibration_summary(self.config)
        report = output.read_text(encoding="utf-8")
        self.assertIn("Summary reference set: amr.v3.summary.v2", report.splitlines())
        self.assertIn(f"Reference manifest SHA-256: {calibration.MANIFEST_SHA256}", report)

    def test_summary_reference_headers_share_one_identity(self):
        snapshot = self.root / "calibration_summary_123456.txt"
        headers = ("Summary reference set:", "V3 summary reference set:")
        for first in headers:
            text = f"Calibration Snapshot\n{first} amr.v3.summary.v2\n"
            snapshot.write_text(text, encoding="utf-8")
            self.assertEqual(parse_file(snapshot)["meta"]["summary_reference_set"], "amr.v3.summary.v2")
            for second in headers:
                with self.subTest(first=first, second=second):
                    snapshot.write_text(text + f"{second} amr.v3.summary.v2\n", encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, "Duplicate summary reference set"):
                        parse_file(snapshot)

    def test_sorted_resistance_display_masks_only_the_negligible_potency_row(self):
        table = pd.DataFrame({
            "Bacteria": ["Beta", "Alpha"], "Drug": ["drug_b", "drug_a"],
            calibration.RESISTANCE_SIM_COL: [91.5, 0.0],
            calibration.RESISTANCE_TARGET_COL: [15.0, 1.25],
            calibration.RESISTANCE_DELTA_COL: [76.5, -1.25],
            "Average resistant simulation": [33.0, np.nan],
            "Infected person-days": [3745.0, 1234.0],
            "Microbiome carrier-days": [100.0, 2345.0],
            "Note": ["Negligible Potency", ""],
        }, index=[9, 3])
        before = table.copy(deep=True)
        with (
            self.source_frame(daily_frame()),
            patch.object(calibration, "_calculate_resistance_table", return_value=table),
        ):
            output = calibration.generate_calibration_summary(self.config)
        section = output.read_text(encoding="utf-8").split(
            "Resistance Benchmarks (percent resistant) (10)\n", 1
        )[1]
        _, first, second = section.splitlines()[:3]
        self.assertEqual(" ".join(first.split()), "Alpha drug_a Other / unspecified 0.00 1.25 --- 1,234 2,345")
        self.assertEqual(" ".join(second.split()), "Beta drug_b Other / unspecified --- --- --- --- --- Negligible Potency")
        pd.testing.assert_frame_equal(table, before, check_exact=True)

    def test_selected_repeat_source_overrides_stale_config_identity(self):
        source = self.root / "simulation_summary_123456_repeat_2.csv"
        self.config.simulation_run_id = "999999"
        with self.source_frame(daily_frame(), source_path=source):
            output = calibration.generate_calibration_summary(self.config)
        self.assertEqual(output.name, "calibration_summary_123456_repeat_2.txt")
        self.assertIn(
            f"Simulation source CSV: {source}",
            output.read_text(encoding="utf-8"),
        )
        self.assertFalse((self.root / "calibration_summary_999999.txt").exists())
        self.assertEqual(self.config.simulation_run_id, "999999")

    def test_regional_incidence_csv_matches_report_identity_and_stale_removal(self):
        source = self.root / "simulation_summary_123456_repeat_2.csv"
        frame = daily_frame()
        regions = (
            "north_america", "south_america", "africa", "asia", "europe", "oceania"
        )
        for region in regions:
            frame[f"{region}_population"] = 365.0
            frame[f"bacterium_a_infection_acquisition_events_home_region_{region}"] = 0.0
        frame.loc[frame.index[:2], "bacterium_a_infection_acquisition_events_home_region_africa"] = [1.0, 2.0]

        with self.source_frame(frame, source_path=source):
            output = calibration.generate_calibration_summary(self.config)

        csv_path = self.root / "infection_incidence_by_region_123456_repeat_2.csv"
        exported = pd.read_csv(csv_path)
        africa = exported.set_index("Region").loc["Africa"]
        self.assertEqual(africa["Acquisition events"], 3.0)
        self.assertEqual(africa["Source artifact identity"], "123456_repeat_2")
        self.assertEqual(africa["Requested window"], "2022-2025")
        self.assertEqual(africa["Observed days"], 1460)
        self.assertIn("Approximate geography", africa["Interpretation"])
        report = output.read_text(encoding="utf-8")
        self.assertIn("Source artifact identity: 123456_repeat_2", report)
        self.assertIn("Observed daily rows: 1460", report)
        self.assertIn("Africa", report)

        with self.source_frame(daily_frame(), source_path=source):
            calibration.generate_calibration_summary(self.config)
        self.assertFalse(csv_path.exists())
        self.assertIn(
            "Unavailable: per-bacterium infection_acquisition_events_home_region fields are absent.",
            output.read_text(encoding="utf-8"),
        )

    def test_regional_death_association_csv_identity_and_stale_removal(self):
        source = self.root / "simulation_summary_123456_repeat_2.csv"
        frame = daily_frame()
        frame["total_deaths"] = 1
        frame["bacterium_a_currently_infected"] = 1
        regions = (
            "north_america", "south_america", "africa", "asia", "europe", "oceania"
        )
        for region in regions:
            frame[f"bacterium_a_deaths_infected_{region}"] = 0
        frame.loc[
            frame.index[:2], "bacterium_a_deaths_infected_africa"
        ] = [1, 1]

        with self.source_frame(frame, source_path=source):
            output = calibration.generate_calibration_summary(self.config)

        csv_path = (
            self.root
            / "all_cause_death_associations_by_bacterium_home_region_123456_repeat_2.csv"
        )
        exported = pd.read_csv(csv_path)
        row = exported.set_index("Bacterium").loc["bacterium a"]
        self.assertEqual(row["Africa"], 0.5)
        self.assertEqual(row["All regions"], 0.5)
        self.assertEqual(row["Source artifact identity"], "123456_repeat_2")
        self.assertEqual(row["Requested window"], "2022-2025")
        self.assertEqual(row["Observed days"], 1460)
        self.assertEqual(row["First observed calendar year"], 2022.0)
        self.assertGreater(row["Last observed calendar year"], 2025.9)
        self.assertIn("rows overlap", row["Interpretation"])
        report = output.read_text(encoding="utf-8")
        self.assertIn("Source artifact identity: 123456_repeat_2", report)
        self.assertIn("No cross-bacterium grand total", report)

        with self.source_frame(daily_frame(), source_path=source):
            calibration.generate_calibration_summary(self.config)
        self.assertFalse(csv_path.exists())
        self.assertIn(
            "Unavailable: per-bacterium deaths_infected_<region> fields are absent",
            output.read_text(encoding="utf-8"),
        )

    def test_arbitrary_selected_source_does_not_inherit_stale_identity(self):
        source = self.root / "candidate.csv"
        self.config.simulation_run_id = "999999_repeat_4"
        with self.source_frame(daily_frame(), source_path=source):
            output = calibration.generate_calibration_summary(self.config)
        self.assertEqual(output.name, "calibration_summary.txt")
        self.assertIn(
            f"Simulation source CSV: {source}",
            output.read_text(encoding="utf-8"),
        )
        self.assertFalse(
            (self.root / "calibration_summary_999999_repeat_4.txt").exists()
        )
        self.assertEqual(self.config.simulation_run_id, "999999_repeat_4")

    def test_counterfactual_rows_cannot_fill_a_missing_baseline_day(self):
        complete = daily_frame()
        replacement = complete.iloc[[700]].copy()
        replacement["policy_option"] = 2
        frame = pd.concat(
            [complete.drop(index=700), replacement], ignore_index=True
        )
        with self.source_frame(frame) as headline:
            with self.assertRaises(calibration.CalibrationWindowError):
                calibration._gather_calibration_context(self.config)
            headline.assert_not_called()


class OptionalHistoryTests(unittest.TestCase):
    def test_partial_history_is_unavailable_while_complete_year_remains(self):
        partial = list(range(20 * 365, 20 * 365 + 10))
        complete = list(range(95 * 365, 96 * 365))
        steps = partial + complete
        frame = pd.DataFrame(
            {
                "time_step": steps,
                "run_id": 123456,
                "drug_a_currently_on_drug": 10,
                "drug_b_currently_on_drug": 30,
                "unrelated": "text",
            }
        )
        years = 1930 + frame["time_step"] / 365
        config = {
            "classes": [
                {"name": "Class A", "drugs": ["drug_a"]},
                {"name": "Class B", "drugs": ["drug_b"]},
            ],
            "history": {"years": [1950, 2025], "share_path": None},
        }
        targets = {
            "Class A": {1950: 20.0, 2025: 30.0},
            "Class B": {1950: 80.0, 2025: 70.0},
        }
        with patch.object(
            calibration, "_load_drug_class_history_targets", return_value=targets
        ), patch.object(
            calibration, "_validate_calibration_window", wraps=calibration._validate_calibration_window
        ) as validate:
            table = calibration._calculate_drug_class_history_table(
                frame, years, config, simulation_start_year=1930
            ).set_index("Class")
        self.assertEqual(validate.call_count, 2)
        for call in validate.call_args_list:
            self.assertEqual(call.args[0].columns.tolist(), frame.columns.drop("unrelated").tolist())
        self.assertIn("unrelated", frame)
        self.assertTrue(table["Share 1950 (%)"].isna().all())
        self.assertEqual(table["Target 1950 (%)"].tolist(), [20.0, 80.0])
        self.assertEqual(table["Share 2025 (%)"].tolist(), [25.0, 75.0])


class CalibrationCallerTests(unittest.TestCase):
    def test_comprehensive_caller_reports_window_failure_as_incomplete(self):
        from amr_simulation_output_analysis import amr_analysis

        output = StringIO()
        with (
            patch.object(amr_analysis, "check_system_memory", return_value=True),
            patch.object(amr_analysis, "create_all_plots"),
            patch.object(
                amr_analysis,
                "generate_calibration_summary",
                side_effect=calibration.CalibrationWindowError("window incomplete"),
            ),
            redirect_stdout(output),
        ):
            status = amr_analysis.main(["--simulation-csv", "fixture.csv"])
        self.assertEqual(status, 1)
        self.assertIn("Analysis Incomplete", output.getvalue())
        self.assertIn("Calibration snapshot was not generated", output.getvalue())
        self.assertNotIn("=== Analysis Complete ===", output.getvalue())


if __name__ == "__main__":
    unittest.main()
