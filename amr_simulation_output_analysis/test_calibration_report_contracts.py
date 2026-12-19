from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import tempfile
import unittest

import pandas as pd

from . import calibration_summary as calibration
from .column_selector import get_required_columns
from .config import PlotConfig
from .data_loader import _requested_source_columns
from .parse_calibration import _split_sections, aggregate, parse_file


SCOPE_DEATHS = list(calibration.MODEL_SCOPE_DEATH_COLUMNS)
SYNDROMES = list(calibration.SYNDROME_ACQUISITION_COLUMNS)


def death_targets():
    return SimpleNamespace(
        headline_metrics=[
            {
                "key": "infection_deaths_millions",
                "label": "Infection deaths",
                "target": 6.4,
                "unit": "millions",
            }
        ]
    )


class AcquisitionSummaryTests(unittest.TestCase):
    def test_person_day_incidence_episode_onsets_and_organism_events_are_distinct(self):
        frame = pd.DataFrame({
            **{column: [0, 0] for column in SCOPE_DEATHS},
            "total_population": [80, 120],
            "infection_acquisition_people_count": [1, 3],
            "infection_acquisition_events_by_bacteria": ["1;1", "2;3"],
            "sepsis_episode_onset_people_count": [1, 0],
            "alpha_currently_infected": [5, 1],
            "beta_currently_infected": [0, 0],
            "alpha_sepsis_onset_events": [1, 1],
            "beta_sepsis_onset_events": [1, 0],
            "newly_infected_count": [20, 20],
        })
        targets = SimpleNamespace(headline_metrics=[
            {"key": "annual_infection_incidence_percent"},
            {"key": "sepsis_incident_cases_millions"},
        ])
        result = calibration._build_headline_table(
            frame, frame, targets, scale_factor=1_000_000.0, window_years=2.0,
        )
        self.assertEqual(result["Simulation"].tolist(), [2.0, 0.5])
        counts, events, people = calibration._calculate_calibration_window_new_infection_totals(frame)
        self.assertEqual((events, people), (7, 4))
        self.assertEqual(dict(counts.values), {"alpha": "3", "beta": "4"})

        no_episodes = frame.drop(columns="sepsis_episode_onset_people_count")
        missing = calibration._build_headline_table(
            no_episodes, no_episodes, targets, scale_factor=1_000_000.0, window_years=2.0,
        )
        self.assertTrue(pd.isna(missing.loc[1, "Simulation"]))

    def test_missing_vector_observation_cannot_create_measured_zero(self):
        frame = pd.DataFrame({
            "newly_infected_count": [1, 0],
            "new_active_infections_by_bacteria": ["1;0", "0;0"],
        })
        totals = calibration._calculate_calibration_window_new_infection_totals
        self.assertEqual(totals(frame)[1:], (1, 1))
        frame.loc[1, "new_active_infections_by_bacteria"] = None
        self.assertEqual(totals(frame)[1:], (None, 1))
        frame.loc[0, "newly_infected_count"] = float("nan")
        self.assertEqual(totals(frame)[1:], (None, None))

    def test_hospital_events_are_a_subset_and_stocks_have_their_own_denominators(self):
        slug = "escherichia_coli"
        prefix = slug + "_infection_acquisition_events_"
        data = {
            "total_population": 200,
            slug + "_currently_infected": 20,
            slug + "_currently_infected_hospital_count": 10,
            slug + "_currently_infected_community_count": 10,
            "meropenem_currently_on_drug": 10,
            slug + "_infected_with_any_r_positive_hospital_meropenem": 1,
            slug + "_infected_with_any_r_positive_community_meropenem": 3,
            prefix + "with_any_r_hospital": 2,
            prefix + "with_any_r_community": 3,
            prefix + "under_5": 1,
            prefix + "over_65": 2,
        }
        for region, _ in calibration.REGIONAL_RESISTANCE_REGIONS:
            data[prefix + "home_region_" + region] = 8 if region == "asia" else 0
            data[prefix + "hospital_" + region] = 2 if region == "asia" else 0
        frame = pd.DataFrame([data])
        targets = calibration.CalibrationTargets(2025, [], Path("unused"))
        burden = calibration._calculate_bacteria_burden_table(frame, targets, 1, 2).iloc[0]
        self.assertEqual(burden["Infection simulation (%)"], 2)
        self.assertEqual(burden["Hospital Acquired (%)"], 25)
        self.assertEqual(burden["Infections <5yr (%)"], 12.5)
        self.assertEqual(burden["Infections 65+ (%)"], 25)
        flow = calibration._calculate_resistance_incidence_locus_table(frame).iloc[0]
        self.assertEqual(flow["Total New Infections"], 8)
        self.assertEqual(flow["Hospital any-R (%)"], 100)
        self.assertEqual(flow["Community any-R (%)"], 50)
        stock = calibration._calculate_serious_resistance_locus_table(frame).iloc[0]
        self.assertEqual(stock["Hospital Serious-R (%)"], 10)
        self.assertEqual(stock["Community Serious-R (%)"], 30)

    def test_missing_hospital_counter_and_recorded_zero_are_distinct(self):
        frame = pd.DataFrame([{
            "a_currently_infected": 4,
            "a_newly_infected_carrier": 1,
            "a_newly_infected_non_carrier": 2,
            "a_newly_infected_any_r_hospital": 0,
            "a_newly_infected_any_r_community": 1,
        }])
        table = calibration._calculate_resistance_incidence_locus_table
        self.assertTrue(pd.isna(table(frame).iloc[0]["Community any-R (%)"]))
        for region, _ in calibration.REGIONAL_RESISTANCE_REGIONS:
            frame["a_newly_infected_hospital_" + region] = 0
        current = table(frame).iloc[0]
        self.assertEqual(current["Total New Infections"], 3)
        self.assertAlmostEqual(current["Community any-R (%)"], 100 / 3)
        self.assertTrue(pd.isna(current["Hospital any-R (%)"]))


class ExactGlobalDeathContractTests(unittest.TestCase):
    def test_exact_s98_counts_replace_different_approximate_counts(self):
        frame = pd.DataFrame(
            {
                "deaths_sepsis_model_scope": [2.0],
                "deaths_infection_non_sepsis_model_scope": [3.0],
                "deaths_sepsis": [100.0],
                "deaths_infection_non_sepsis": [80.0],
                "helicobacter_pylori_deaths": [1.0],
                "mdr_mycobacterium_tuberculosis_deaths": [1.0],
            }
        )
        result = calibration._build_headline_table(
            frame,
            frame,
            death_targets(),
            scale_factor=1_000_000.0,
            window_years=1.0,
        )
        self.assertEqual(result.loc[0, "Simulation"], 5.0)

    def test_missing_exact_s98_columns_fail_closed(self):
        cases = ([SCOPE_DEATHS[0]], [SCOPE_DEATHS[1]], SCOPE_DEATHS)
        for missing_columns in cases:
            with self.subTest(missing=missing_columns):
                frame = pd.DataFrame(
                    {
                        column: [1.0]
                        for column in SCOPE_DEATHS
                        if column not in missing_columns
                    }
                )
                frame["deaths_sepsis"] = 10.0
                frame["deaths_infection_non_sepsis"] = 10.0
                with self.assertRaises(ValueError) as raised:
                    calibration._build_headline_table(
                        frame,
                        frame,
                        death_targets(),
                        scale_factor=1.0,
                        window_years=1.0,
                    )
                for missing in missing_columns:
                    self.assertIn(missing, str(raised.exception))


class CompleteSyndromeAdmissionTests(unittest.TestCase):
    def complete_frame(self):
        data = {"total_population": [1000.0]}
        data.update({column: [index] for index, column in enumerate(SYNDROMES, 1)})
        return pd.DataFrame(data)

    def test_all_ten_exact_columns_produce_complete_table(self):
        table = calibration._calculate_syndrome_incidence_table(
            self.complete_frame(), window_years=1.0
        )
        self.assertEqual(len(table), 11)
        self.assertEqual(table.iloc[-1]["Syndrome"], "TOTAL")
        self.assertEqual(table.iloc[-1]["Incidence per 100k per year"], 5500.0)

    def test_partial_syndrome_vectors_fail_closed(self):
        for missing in SYNDROMES:
            with self.subTest(missing=missing):
                frame = self.complete_frame().drop(columns=missing)
                with self.assertRaisesRegex(ValueError, missing):
                    calibration._calculate_syndrome_incidence_table(
                        frame, window_years=1.0
                    )

    def test_complete_zero_vector_is_valid(self):
        frame = self.complete_frame()
        frame[SYNDROMES] = 0
        table = calibration._calculate_syndrome_incidence_table(
            frame, window_years=1.0
        )
        self.assertEqual(table.iloc[-1]["Incidence per 100k per year"], 0.0)
        self.assertEqual(table.iloc[-1]["Share of total (%)"], 0.0)


class LoaderAndCacheContractTests(unittest.TestCase):
    def test_calibration_selector_admits_exact_deaths_and_all_syndromes(self):
        source = ["time_step", *SCOPE_DEATHS, *SYNDROMES]
        selected = get_required_columns(
            source,
            include_grouped_plots=False,
            include_calibration=True,
        )
        self.assertTrue(set(SCOPE_DEATHS + SYNDROMES).issubset(selected))

    def test_cache_contract_rejects_each_missing_required_family(self):
        source = ["time_step", *SCOPE_DEATHS, *SYNDROMES]
        required = _requested_source_columns(
            source,
            use_column_subset=True,
            include_detail_plots=False,
            enabled_detail_plots=None,
        )
        for missing in (SCOPE_DEATHS[0], SCOPE_DEATHS[1], SYNDROMES[4]):
            with self.subTest(missing=missing):
                cached = [column for column in source if column != missing]
                self.assertIn(missing, required)
                self.assertFalse(set(required).issubset(cached))


class AgeRegionParserBoundaryTests(unittest.TestCase):
    def report_lines(self):
        return [
            "Calibration Snapshot",
            "Syndrome Incidence Breakdown",
            "Syndrome  Incidence per 100k per year  Share of total (%)",
            "Urinary tract  1.0  10.0",
            "Infection Death Rates by Age Group and Region "
            "(deaths per 100,000 alive in age group per year)",
            "Age Group  N. America  Europe",
            "0-5yr  2.0  3.0",
            "Infection Incidence Fit Summary",
            "- Median absolute error: 4.0",
        ]

    def test_boundary_and_roundtrip_do_not_swallow_adjacent_sections(self):
        lines = self.report_lines()
        sections = _split_sections(lines)
        self.assertEqual(
            sections["syndrome_incidence"][-1],
            "Urinary tract  1.0  10.0",
        )
        self.assertEqual(
            sections["age_region_death_rates"][-1],
            "0-5yr  2.0  3.0",
        )
        self.assertEqual(
            sections["fit_infection_incidence"][0],
            "Infection Incidence Fit Summary",
        )
        with patch(
            "amr_simulation_output_analysis.parse_calibration._read",
            return_value=lines,
        ):
            parsed = parse_file("calibration_summary_123456.txt")
        self.assertEqual(len(parsed["syndrome_incidence"]), 1)
        self.assertEqual(len(parsed["age_region_death_rates"]), 1)
        self.assertEqual(
            parsed["age_region_death_rates"].iloc[0]["Age Group"],
            "0-5yr",
        )

    def test_multi_run_aggregation_keys_reordered_rows_by_age_group(self):
        first = {
            "meta": {"run_id": "1"},
            "age_region_death_rates": pd.DataFrame(
                {
                    "Age Group": ["0-5yr", "80+yr"],
                    "Europe": [1.0, 10.0],
                }
            ),
        }
        second = {
            "meta": {"run_id": "2"},
            "age_region_death_rates": pd.DataFrame(
                {
                    "Age Group": ["80+yr", "0-5yr"],
                    "Europe": [30.0, 3.0],
                }
            ),
        }
        aggregated = aggregate([first, second])["age_region_death_rates"]
        self.assertEqual(aggregated["Age Group"].tolist(), ["0-5yr", "80+yr"])
        self.assertEqual(
            aggregated["Europe"].tolist(),
            ["2.0 (1.1–2.9)", "20.0 (11.0–29.0)"],
        )


class ReportReplacementFailureTests(unittest.TestCase):
    def test_admission_failure_preserves_existing_report(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "calibration_summary_123456.txt"
            output.write_text("previous accepted report", encoding="utf-8")
            before = output.read_bytes()
            config = PlotConfig(output_dir=Path(temporary), simulation_run_id="123456")
            with patch.object(
                calibration,
                "_gather_calibration_context",
                side_effect=ValueError("missing exact report contract"),
            ):
                with self.assertRaisesRegex(ValueError, "exact report contract"):
                    calibration.generate_calibration_summary(config)
            self.assertEqual(output.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
