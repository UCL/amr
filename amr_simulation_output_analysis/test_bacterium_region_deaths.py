import unittest
from io import StringIO
from unittest.mock import patch

import numpy as np
import pandas as pd

from . import calibration_summary as calibration
from .bacterium_region_deaths import (
    REGIONS,
    TABLE_COLUMNS,
    calculate_bacterium_region_death_counts,
)
from .column_selector import get_required_columns
from .parse_calibration import aggregate, parse_file


BACTERIA = ("escherichia_coli", "klebsiella_pneumoniae")


def association_frame() -> pd.DataFrame:
    data = {
        "policy_option": [0, 0],
        "time_step": [100, 101],
        "total_deaths": [1, 2],
    }
    for bacterium in BACTERIA:
        data[f"{bacterium}_currently_infected"] = [2, 2]
        for region, _ in REGIONS:
            data[f"{bacterium}_deaths_infected_{region}"] = [0, 0]
    data["escherichia_coli_deaths_infected_africa"] = [1, 1]
    data["escherichia_coli_deaths_infected_europe"] = [0, 1]
    data["klebsiella_pneumoniae_deaths_infected_africa"] = [1, 0]
    data["klebsiella_pneumoniae_deaths_infected_europe"] = [0, 1]
    return pd.DataFrame(data)


def calculate(
    frame: pd.DataFrame,
    *,
    window_years: float = 4.0,
    scale_factor: float = 1000.0,
):
    return calculate_bacterium_region_death_counts(
        frame,
        window_years=window_years,
        scale_factor=scale_factor,
    )


class BacteriumRegionDeathArithmeticTests(unittest.TestCase):
    def test_scaled_annual_counts_and_within_bacterium_region_total(self):
        frame = association_frame()
        before = frame.copy(deep=True)
        table, reason = calculate(frame)
        self.assertIsNone(reason)
        self.assertEqual(table.columns.tolist(), TABLE_COLUMNS)
        rows = table.set_index("Bacterium")
        self.assertEqual(rows.loc[BACTERIA[0], "Africa"], 500.0)
        self.assertEqual(rows.loc[BACTERIA[0], "Europe"], 250.0)
        self.assertEqual(rows.loc[BACTERIA[0], "All regions"], 750.0)
        self.assertEqual(rows.loc[BACTERIA[1], "All regions"], 500.0)
        self.assertEqual(rows.loc[BACTERIA[0], "Oceania"], 0.0)
        pd.testing.assert_frame_equal(frame, before)

    def test_one_death_can_associate_with_multiple_bacteria_without_grand_total(self):
        table, reason = calculate(
            association_frame(), window_years=1.0, scale_factor=1.0
        )
        self.assertIsNone(reason)
        self.assertEqual(table["Bacterium"].tolist(), list(BACTERIA))
        self.assertEqual(table["All regions"].sum(), 5)
        self.assertGreater(
            table["All regions"].sum(), association_frame()["total_deaths"].sum()
        )
        self.assertNotIn("Total", table["Bacterium"].tolist())

    def test_causal_headline_and_collection_lookalikes_do_not_change_s57(self):
        frame = association_frame()
        expected, _ = calculate(frame)
        frame["deaths_sepsis"] = 0
        frame["deaths_infection_non_sepsis"] = 0
        frame["deaths_sepsis_model_scope"] = 0
        frame["deaths_infection_non_sepsis_model_scope"] = 0
        frame["escherichia_coli_deaths"] = 0
        frame["regional_resistance_collected"] = 0
        actual, reason = calculate(frame)
        self.assertIsNone(reason)
        pd.testing.assert_frame_equal(actual, expected)

    def test_family_fields_supply_roster_and_total_sentinels_are_ignored(self):
        frame = association_frame().drop(
            columns=[f"{bacterium}_currently_infected" for bacterium in BACTERIA]
        )
        for region, _ in REGIONS:
            frame[f"total_deaths_infected_{region}"] = 999
        table, reason = calculate(frame)
        self.assertIsNone(reason)
        self.assertEqual(table["Bacterium"].tolist(), list(BACTERIA))

    def test_complete_known_zero_and_unverifiable_zero_are_distinct(self):
        known = association_frame()
        for column in known:
            if "_deaths_infected_" in column:
                known[column] = 0
        table, reason = calculate(known)
        self.assertIsNone(reason)
        self.assertTrue(table.drop(columns="Bacterium").eq(0).all().all())

        unverified = known.copy()
        for bacterium in BACTERIA:
            unverified[f"{bacterium}_currently_infected"] = 0
        table, reason = calculate(unverified)
        self.assertTrue(table.empty)
        self.assertIn("collection cannot be verified", reason)

    def test_missing_partial_malformed_and_invalid_inputs_fail_closed(self):
        absent = association_frame().filter(regex=r"^(?!.*_deaths_infected_)")
        table, reason = calculate(absent)
        self.assertTrue(table.empty)
        self.assertIn("fields are absent", reason)

        missing = association_frame().drop(
            columns="klebsiella_pneumoniae_deaths_infected_africa"
        )
        table, reason = calculate(missing)
        self.assertTrue(table.empty)
        self.assertIn("fields are missing", reason)

        malformed = association_frame().rename(
            columns={
                "escherichia_coli_deaths_infected_africa":
                "escherichia_coli_deaths_infected_mars"
            }
        )
        with self.assertRaisesRegex(ValueError, "unknown home region"):
            calculate(malformed)

        for value in (-1, 0.5, np.nan, np.inf, "bad"):
            with self.subTest(value=value):
                invalid = association_frame()
                invalid["escherichia_coli_deaths_infected_africa"] = [value, 1]
                with self.assertRaisesRegex(
                    ValueError, "finite non-negative integer counts"
                ):
                    calculate(invalid)

    def test_home_region_sum_cannot_exceed_person_deaths(self):
        frame = association_frame()
        frame["escherichia_coli_deaths_infected_europe"] = [1, 1]
        with self.assertRaisesRegex(ValueError, "mutually exclusive home regions"):
            calculate(frame)

    def test_window_policy_and_scaling_validation(self):
        frame = association_frame()
        frame["time_step"] = [100, 102]
        with self.assertRaisesRegex(ValueError, "contiguous daily window"):
            calculate(frame)
        frame = association_frame()
        frame["policy_option"] = [0, 1]
        with self.assertRaisesRegex(ValueError, "baseline policy 0"):
            calculate(frame)
        for kwargs in (
            {"window_years": 0},
            {"window_years": np.inf},
            {"scale_factor": -1},
            {"scale_factor": np.nan},
        ):
            with self.subTest(kwargs=kwargs), self.assertRaisesRegex(
                ValueError, "positive finite"
            ):
                calculate(association_frame(), **kwargs)


class BacteriumRegionDeathIntegrationTests(unittest.TestCase):
    def test_complete_42_by_6_s57_plane_is_selected(self):
        event_columns = [
            f"bacterium_{index}_deaths_infected_{region}"
            for index in range(42)
            for region, _ in REGIONS
        ]
        selected = get_required_columns(
            ["time_step", *event_columns],
            include_grouped_plots=False,
            include_calibration=True,
        )
        self.assertEqual(len(set(event_columns) & set(selected)), 252)

    def test_report_parser_adjacency_and_no_grand_total(self):
        table, reason = calculate(
            association_frame(), window_years=1.0, scale_factor=1.0
        )
        display = calibration._display_bacterium_region_death_counts(table)
        output = StringIO()
        calibration._write_bacterium_region_death_counts(
            output,
            display,
            reason,
            requested_window="2022-2025",
            observed_window="2022-2025",
            observed_days=1460,
            window_years=4.0,
            scale_factor=1.0,
            source_csv="simulation_summary_123456_repeat_2.csv",
            artifact_id="123456_repeat_2",
        )
        output.write("Infection Incidence Fit Summary\n- Median absolute error: 1\n")
        text = output.getvalue()
        self.assertIn("not deaths attributed causally", text)
        self.assertIn("No cross-bacterium grand total", text)
        with patch(
            "amr_simulation_output_analysis.parse_calibration._read",
            return_value=text.splitlines(),
        ):
            parsed = parse_file("calibration_summary_123456_repeat_2.txt")
        result = parsed["deaths_among_infected_by_bacterium_region"]
        self.assertEqual(len(result), 2)
        self.assertNotIn("Total", result["Bacterium"].tolist())
        self.assertEqual(
            parsed["fit_stats"]["infection_incidence"],
            ["Median absolute error: 1"],
        )

    def test_multi_run_aggregation_matches_reordered_bacteria_by_key(self):
        first = {
            "meta": {"run_id": "1"},
            "deaths_among_infected_by_bacterium_region": pd.DataFrame(
                {
                    "Bacterium": ["E. coli", "K. pneumoniae"],
                    "Africa": [1.0, 10.0],
                }
            ),
        }
        second = {
            "meta": {"run_id": "2"},
            "deaths_among_infected_by_bacterium_region": pd.DataFrame(
                {
                    "Bacterium": ["K. pneumoniae", "E. coli"],
                    "Africa": [30.0, 3.0],
                }
            ),
        }
        result = aggregate([first, second])[
            "deaths_among_infected_by_bacterium_region"
        ]
        self.assertEqual(result["Bacterium"].tolist(), ["E. coli", "K. pneumoniae"])
        self.assertEqual(
            result["Africa"].tolist(),
            ["2.0 (1.1–2.9)", "20.0 (11.0–29.0)"],
        )


if __name__ == "__main__":
    unittest.main()
