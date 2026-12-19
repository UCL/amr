import unittest
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd

from .column_selector import get_required_columns
from .data_loader import DataCache
from .parse_calibration import aggregate, parse_file
from .regional_incidence import (
    REGIONS,
    TABLE_COLUMNS,
    calculate_regional_infection_incidence,
    write_regional_infection_incidence,
)


BACTERIA = ("escherichia_coli", "klebsiella_pneumoniae")


def regional_frame() -> pd.DataFrame:
    data = {"time_step": [100, 101], "policy_option": [0, 0]}
    for region, _ in REGIONS:
        data[f"{region}_population"] = [0, 0]
        for bacterium in BACTERIA:
            data[f"{bacterium}_infection_acquisition_events_home_region_{region}"] = [0, 0]
    for bacterium in BACTERIA:
        data[f"{bacterium}_currently_infected"] = [10, 10]
    data["africa_population"] = [365, 730]
    data["europe_population"] = [1460, 1460]
    data["escherichia_coli_infection_acquisition_events_home_region_africa"] = [1, 2]
    data["klebsiella_pneumoniae_infection_acquisition_events_home_region_africa"] = [0, 3]
    data["escherichia_coli_infection_acquisition_events_home_region_europe"] = [1, 1]
    return pd.DataFrame(data)


class RegionalIncidenceArithmeticTests(unittest.TestCase):
    def test_varying_population_and_pooled_overall(self):
        frame = regional_frame()
        before = frame.copy(deep=True)
        table, reason = calculate_regional_infection_incidence(frame)
        self.assertIsNone(reason)
        self.assertEqual(table.columns.tolist(), TABLE_COLUMNS)
        self.assertEqual(table["Region"].tolist(), [label for _, label in REGIONS] + ["Overall"])
        rows = table.set_index("Region")
        self.assertEqual(rows.loc["Africa", "Acquisition events"], 6)
        self.assertEqual(rows.loc["Africa", "Mean population"], 547.5)
        self.assertEqual(rows.loc["Africa", "Person-years"], 3)
        self.assertEqual(rows.loc["Africa", "Events per 100 person-years"], 200)
        self.assertEqual(rows.loc["Europe", "Events per 100 person-years"], 25)
        self.assertEqual(rows.loc["Overall", "Acquisition events"], 8)
        self.assertEqual(rows.loc["Overall", "Person-years"], 11)
        self.assertAlmostEqual(rows.loc["Overall", "Events per 100 person-years"], 800 / 11)
        self.assertNotEqual(rows.loc["Overall", "Events per 100 person-years"], 112.5)
        pd.testing.assert_frame_equal(frame, before)

    def test_numerator_ignores_global_total_and_hospital_lookalikes(self):
        frame = regional_frame()
        expected, _ = calculate_regional_infection_incidence(frame)
        frame["infection_acquisition_people_count"] = 900
        frame["infection_acquisition_events_by_bacteria"] = 999
        frame["escherichia_coli_infection_acquisition_events_hospital_africa"] = 800
        for region, _ in REGIONS:
            frame[f"total_infection_acquisition_events_home_region_{region}"] = 500
        actual, reason = calculate_regional_infection_incidence(frame)
        self.assertIsNone(reason)
        pd.testing.assert_frame_equal(actual, expected)

    def test_zero_event_and_zero_denominator_are_distinct(self):
        frame = regional_frame()
        frame["asia_population"] = [365, 365]
        frame["escherichia_coli_infection_acquisition_events_home_region_oceania"] = [1, 0]
        table, reason = calculate_regional_infection_incidence(frame)
        self.assertIsNone(reason)
        rows = table.set_index("Region")
        self.assertEqual(rows.loc["Asia", "Events per 100 person-years"], 0)
        self.assertTrue(pd.isna(rows.loc["Oceania", "Events per 100 person-years"]))
        self.assertEqual(rows.loc["Oceania", "Acquisition events"], 1)

    def test_incomplete_malformed_or_invalid_input_is_unavailable(self):
        cases = []
        cases.append((regional_frame().filter(regex=r"^(?!.*_infection_acquisition_events_home_region_)"), "absent"))
        cases.append((regional_frame().drop(columns="africa_population"), "missing"))
        partial = regional_frame().drop(columns="klebsiella_pneumoniae_infection_acquisition_events_home_region_africa")
        cases.append((partial, "missing"))
        malformed = regional_frame().rename(columns={
            "escherichia_coli_infection_acquisition_events_home_region_africa":
            "escherichia_coli_infection_acquisition_events_home_region_mars"
        })
        cases.append((malformed, "unknown region"))
        mixed = regional_frame()
        mixed["policy_option"] = [0, 1]
        cases.append((mixed, "baseline policy 0"))
        gap = regional_frame()
        gap["time_step"] = [100, 102]
        cases.append((gap, "contiguous"))
        invalid = regional_frame()
        invalid["africa_population"] = [365, np.inf]
        cases.append((invalid, "finite non-negative numeric"))
        duplicate = pd.concat([regional_frame(), regional_frame()[["time_step"]]], axis=1)
        cases.append((duplicate, "duplicate column"))
        for frame, message in cases:
            with self.subTest(message=message):
                table, reason = calculate_regional_infection_incidence(frame)
                self.assertTrue(table.empty)
                self.assertIn(message, reason)


class RegionalIncidenceIntegrationTests(unittest.TestCase):
    def test_complete_s52_and_s84_are_selected(self):
        bacteria = [f"bacterium_{index}" for index in range(42)]
        event_columns = [
            f"{bacterium}_infection_acquisition_events_home_region_{region}"
            for bacterium in bacteria
            for region, _ in REGIONS
        ]
        population_columns = [f"{region}_population" for region, _ in REGIONS]
        source = ["time_step", *event_columns, *population_columns]
        selected = get_required_columns(
            source,
            include_grouped_plots=False,
            include_calibration=True,
        )
        self.assertEqual(len(set(event_columns) & set(selected)), 252)
        self.assertTrue(set(population_columns).issubset(selected))

    def test_real_subset_reload_does_not_reuse_stale_header_context(self):
        with TemporaryDirectory() as temporary:
            source = Path(temporary) / "simulation_summary_123456.csv"
            base = pd.DataFrame({
                "time_step": [1],
                "policy_option": [0],
                **{f"{region}_population": [100] for region, _ in REGIONS},
            })
            base.to_csv(source, index=False)
            cache = DataCache()
            cache._invalidate_simulation_state()
            first = cache.get_simulation_data(csv_file=str(source))
            self.assertFalse(any("_infection_acquisition_events_home_region_" in column for column in first))

            event_columns = {
                f"bacterium_{bacterium}_infection_acquisition_events_home_region_{region}": [0]
                for bacterium in range(42)
                for region, _ in REGIONS
            }
            pd.concat([base, pd.DataFrame(event_columns)], axis=1).to_csv(source, index=False)
            second = cache.get_simulation_data(csv_file=str(source))
            selected_events = [
                column for column in second
                if "_infection_acquisition_events_home_region_" in column
            ]
            self.assertEqual(len(selected_events), 252)
            cache._invalidate_simulation_state()

    def test_report_parser_adjacency_metadata_and_na_roundtrip(self):
        table, reason = calculate_regional_infection_incidence(regional_frame())
        stream = StringIO()
        write_regional_infection_incidence(
            stream,
            table,
            reason,
            "2022-2025",
            requested_window="2022-2025",
            observed_days=1460,
            source_csv="simulation_summary_123456_repeat_2.csv",
            artifact_id="123456_repeat_2",
        )
        stream.write("Headline Metrics\nMetric  Simulation\nExample  1\n\n")
        text = stream.getvalue()
        self.assertIn("Approximate geography", text)
        self.assertIn("Source artifact identity: 123456_repeat_2", text)
        with patch(
            "amr_simulation_output_analysis.parse_calibration._read",
            return_value=text.splitlines(),
        ):
            parsed = parse_file("calibration_summary_123456_repeat_2.txt")
        result = parsed["infection_incidence_by_region"].set_index("Region")
        self.assertEqual(len(result), 7)
        self.assertEqual(result.loc["Africa", "Acquisition events"], 6)
        self.assertAlmostEqual(result.loc["Overall", "Events per 100 person-years"], 72.727)
        self.assertTrue(pd.isna(result.loc["Oceania", "Events per 100 person-years"]))
        self.assertEqual(len(parsed["headline_metrics"]), 1)

    def test_multi_run_aggregation_matches_reordered_regions_by_key(self):
        first = {
            "meta": {"run_id": "1"},
            "infection_incidence_by_region": pd.DataFrame(
                {"Region": ["Africa", "Europe", "Overall"], "Acquisition events": [6.0, 2.0, 8.0]}
            ),
        }
        second = {
            "meta": {"run_id": "2"},
            "infection_incidence_by_region": pd.DataFrame(
                {"Region": ["Overall", "Europe", "Africa"], "Acquisition events": [12.0, 4.0, 8.0]}
            ),
        }
        result = aggregate([first, second])["infection_incidence_by_region"]
        self.assertEqual(result["Region"].tolist(), ["Africa", "Europe", "Overall"])
        self.assertEqual(result["Acquisition events"].tolist(), [
            "7.0 (6.1–7.9)", "3.0 (2.1–3.9)", "10.0 (8.2–11.8)"
        ])

    def test_unavailable_writer_has_reason_and_no_numeric_table(self):
        stream = StringIO()
        write_regional_infection_incidence(
            stream,
            pd.DataFrame(),
            "missing S84 Africa population.",
            "2022-2025",
        )
        self.assertIn("Unavailable: missing S84 Africa population.", stream.getvalue())
        self.assertNotIn("Acquisition events", stream.getvalue())


if __name__ == "__main__":
    unittest.main()
