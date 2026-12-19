import tempfile
import unittest
from contextlib import ExitStack
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from . import make_paper_tables as paper
from .calibration_summary import _write_scoped_death_reporting
from .column_selector import get_required_columns
from .make_paper_tables import (
    _figure_14_run_counts,
    make_figure_14_infection_deaths_by_region_age,
)
from .parse_calibration import parse_file
from .scoped_deaths import COUNT_COLUMNS, SCOPED_DEATH_SCHEMA, ScopedDeathTables


def tables():
    age = pd.DataFrame({
        "Age Group": ["0-5", "6-14", "15-49", "50-79", "80+", "Total"],
        COUNT_COLUMNS[0]: [1, 2, 3, 4, 0, 10],
        COUNT_COLUMNS[1]: [2.5, 5.0, 7.5, 10.0, 0.0, 25.0],
    })
    region = pd.DataFrame({
        "Region": ["North America", "South America", "Africa", "Asia", "Europe", "Oceania", "Total"],
        COUNT_COLUMNS[0]: [1, 1, 2, 3, 2, 1, 10],
        COUNT_COLUMNS[1]: [2.5, 2.5, 5.0, 7.5, 5.0, 2.5, 25.0],
    })
    rates = pd.DataFrame({
        "Age Group": ["0-5yr", "6-14yr", "15-49yr", "50-79yr", "80+yr"],
        "N. America": [1, 2, 3, 4, 0],
        "S. America": [1, 2, 3, 4, 0],
        "Africa": [1, 2, 3, 4, 0],
        "Asia": [1, 2, 3, 4, 0],
        "Europe": [1, 2, 3, 4, 0],
        "Oceania": [1, 2, 3, 4, 0],
    })
    return ScopedDeathTables(
        age,
        region,
        rates,
        None,
        schema_version=SCOPED_DEATH_SCHEMA,
        source_commit="a" * 40,
        binary_sha256="b" * 64,
        artifact_id="123456_repeat_2",
        numeric_run_id=42,
        observation_window="2022-2025; baseline policy 0",
        sidecar_sha256="c" * 64,
    )


def report_lines(value=None):
    value = value or tables()
    output = StringIO()
    output.write("Calibration Snapshot\n")
    output.write("Simulation source CSV: simulation_summary_123456_repeat_2.csv\n")
    output.write("Target year: 2025\n")
    output.write("Calibration window duration: 4.00 simulated years\n")
    output.write("Population scale factor relative to calibration targets: 10.0000\n")
    output.write(f"Scoped infection-death schema: {value.schema_version}\n")
    output.write(f"Scoped infection-death source commit: {value.source_commit}\n")
    output.write(f"Scoped infection-death executable SHA-256: {value.binary_sha256}\n")
    output.write(f"Scoped infection-death sidecar SHA-256: {value.sidecar_sha256}\n")
    output.write(f"Scoped infection-death artifact identity: {value.artifact_id}\n")
    output.write(f"Scoped infection-death numeric run ID: {value.numeric_run_id}\n")
    output.write(f"Scoped infection-death observation window: {value.observation_window}.\n\n")
    _write_scoped_death_reporting(output, value)
    return output.getvalue().splitlines()


def parsed_run(run_id="123456_repeat_2", source="a" * 40, binary="b" * 64):
    value = tables()
    meta = {
        "run_id": run_id,
        "source_file": f"calibration_summary_{run_id}.txt",
        "target_year": "2025",
        "window_duration": "4.00 simulated years",
        "scale_factor": "10.0000",
        "scoped_death_schema": SCOPED_DEATH_SCHEMA,
        "scoped_death_source_commit": source,
        "scoped_death_binary_sha256": binary,
        "scoped_death_sidecar_sha256": "c" * 64,
        "scoped_death_artifact_id": run_id,
        "scoped_death_numeric_run_id": "42",
        "scoped_death_observation_window": "2022-2025; baseline policy 0.",
    }
    return {
        "meta": meta,
        "infection_deaths_by_age": value.age_table.copy(),
        "infection_deaths_by_region": value.region_table.copy(),
        "headline_metrics": pd.DataFrame(),
    }


class ScopedDeathParserTests(unittest.TestCase):
    def test_round_trip_preserves_both_count_partitions_and_rates(self):
        with patch(
            "amr_simulation_output_analysis.parse_calibration._read",
            return_value=report_lines(),
        ):
            parsed = parse_file("calibration_summary_123456_repeat_2.txt")
        self.assertEqual(parsed["meta"]["scoped_death_schema"], SCOPED_DEATH_SCHEMA)
        self.assertEqual(parsed["infection_deaths_by_age"]["Age Group"].tolist()[-1], "Total")
        self.assertEqual(parsed["infection_deaths_by_region"]["Region"].tolist()[-1], "Total")
        self.assertEqual(len(parsed["age_region_death_rates"]), 5)

    def test_claimed_schema_fails_closed_on_incomplete_axis(self):
        lines = report_lines()
        lines = [line for line in lines if not line.strip().startswith("80+")]
        with patch(
            "amr_simulation_output_analysis.parse_calibration._read",
            return_value=lines,
        ):
            with self.assertRaisesRegex(ValueError, "incomplete axes"):
                parse_file("calibration_summary_123456_repeat_2.txt")

    def test_unavailable_report_has_no_false_numeric_tables(self):
        value = ScopedDeathTables(
            pd.DataFrame(columns=["Age Group", *COUNT_COLUMNS]),
            pd.DataFrame(columns=["Region", *COUNT_COLUMNS]),
            pd.DataFrame(),
            "sidecar absent",
        )
        output = StringIO()
        _write_scoped_death_reporting(output, value)
        self.assertIn("Unavailable: sidecar absent", output.getvalue())


class Figure14Tests(unittest.TestCase):
    def test_calibration_selector_keeps_every_full_reconciliation_input(self):
        columns = [
            "time_step",
            "run_id",
            "policy_option",
            "deaths_sepsis_model_scope",
            "deaths_infection_non_sepsis_model_scope",
            "north_america_prop_age_0_5_deaths_sepsis",
            "north_america_prop_age_0_5_deaths_infection_non_sepsis",
            "north_america_prop_age_0_5",
            "north_america_population",
            "unrelated_large_detail_plane",
        ]
        selected = get_required_columns(
            columns,
            include_grouped_plots=False,
            include_calibration=True,
            include_detail_plots=False,
        )
        self.assertEqual(
            selected,
            columns[:-1],
            "calibration selective loading must retain S98, broad S91 subset checks, and paired denominators",
        )

    def test_single_and_multiple_run_admission(self):
        counts, problems = _figure_14_run_counts([parsed_run()])
        self.assertFalse(problems)
        self.assertEqual(counts["run"].nunique(), 1)
        second = parsed_run("123456_repeat_3")
        second["meta"]["scoped_death_sidecar_sha256"] = "d" * 64
        counts, problems = _figure_14_run_counts([parsed_run(), second])
        self.assertFalse(problems)
        self.assertEqual(counts["run"].nunique(), 2)

    def test_mixed_build_and_incomplete_input_are_placeholder_only(self):
        mixed = parsed_run("123456_repeat_3", binary="d" * 64)
        counts, problems = _figure_14_run_counts([parsed_run(), mixed])
        self.assertTrue(counts.empty)
        self.assertTrue(any("mixed source/executable" in problem for problem in problems))
        incomplete = parsed_run()
        incomplete["infection_deaths_by_age"] = incomplete["infection_deaths_by_age"].iloc[:-1]
        counts, problems = _figure_14_run_counts([incomplete])
        self.assertTrue(counts.empty)
        self.assertTrue(problems)

    def test_real_and_unavailable_figures_are_written_truthfully(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            result = make_figure_14_infection_deaths_by_region_age([parsed_run()], root)
            self.assertEqual(result["generated"], "real data")
            self.assertTrue((root / "Figures" / "Figure_14__infection_deaths_by_region_and_age.html").exists())
            result = make_figure_14_infection_deaths_by_region_age([], root)
            self.assertEqual(result["generated"], "placeholder")

    def test_paper_main_dispatches_figure14_without_syndrome_or_full_csv_inputs(self):
        run = parsed_run()
        self.assertNotIn("syndrome_incidence", run)
        with tempfile.TemporaryDirectory() as directory:
            summary = Path(directory) / "calibration_summary_123456_repeat_2.txt"
            summary.write_text("fixture\n", encoding="utf-8")
            unrelated = [
                "make_t1",
                "make_supplementary_table_s2_resistance_benchmarks",
                "make_figure_1_calibration_headline_metrics",
                "make_figure_2_calibration_resistance_fit",
                "make_figure_3_calibration_drug_class_share",
                "make_figure_4_calibration_infection_deaths",
                "make_figure_5_calibration_carriage_prevalence",
                "make_supplementary_figure_s1_potential_activity_retained",
                "make_supplementary_figure_s2_microbiome_resistance_reservoir",
                "make_supplementary_figure_s3_carrier_vs_non_carrier_incidence",
                "make_supplementary_figure_s4_resistance_mechanisms_by_bacterium",
                "make_supplementary_figure_s5_diagnostic_testing_targeted_treatment_cascade",
                "make_supplementary_figure_s6_new_active_infection_denominators",
                "make_supplementary_figure_s7_active_infection_incidence",
                "make_supplementary_figure_s8_infection_outcome_pathway",
                "make_figure_6_resistance_trend",
                "make_figure_6b_resistance_trend_by_bacterium",
                "make_figure_6c_serious_r_trend_by_bacterium",
                "make_figure_20_serious_r_by_hospital_community",
                "make_figure_7_infection_death_rate_by_region",
                "make_figure_8_antibiotic_use_by_context",
                "make_figure_11_sepsis_context_effective_therapy",
                "make_figure_15_mean_activity_by_bacteria",
                "make_figure_19_antibiotic_exposure_distribution",
                "make_figure_10_resistance_pathway_counterfactuals",
                "make_index",
            ]
            with ExitStack() as stack:
                stack.enter_context(patch.object(paper, "parse_files", return_value=[run]))
                stack.enter_context(
                    patch.object(paper, "aggregate", return_value={"meta": run["meta"], "n_runs": 1})
                )
                stack.enter_context(patch.object(paper, "_discover_f1_simulation_csvs", return_value=[]))
                stack.enter_context(patch.object(paper, "_discover_simulation_csvs_with_scale", return_value=[]))
                stack.enter_context(patch.object(paper, "_prepare_output_dirs"))
                stack.enter_context(patch.object(paper, "_save_figure"))
                for name in unrelated:
                    stack.enter_context(patch.object(paper, name))
                dispatch = stack.enter_context(
                    patch.object(
                        paper,
                        "make_figure_14_infection_deaths_by_region_age",
                        wraps=paper.make_figure_14_infection_deaths_by_region_age,
                    )
                )
                paper.main([str(summary)])
            dispatch.assert_called_once()
            self.assertEqual(dispatch.call_args.args[0], [run])


if __name__ == "__main__":
    unittest.main()
