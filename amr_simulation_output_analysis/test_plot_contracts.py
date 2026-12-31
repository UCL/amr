import unittest
from contextlib import ExitStack, chdir, redirect_stdout
from dataclasses import fields
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import amr_simulation_output_analysis as analysis
from amr_simulation_output_analysis import amr_analysis, calibration_summary
from amr_simulation_output_analysis.column_selector import get_required_columns
from amr_simulation_output_analysis.config import PlotConfig
from amr_simulation_output_analysis.plotting import detail_plots as detail
from amr_simulation_output_analysis.utils import safe_plot_creation


class PlotContractTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.output = Path(temporary.name)
        self.addCleanup(plt.close, "all")

    def config(self, *enabled):
        config = PlotConfig(output_dir=self.output, grouped_plots=False)
        for field in fields(config):
            if isinstance(getattr(config, field.name), bool):
                setattr(config, field.name, False)
        for name in enabled:
            setattr(config, name, True)
        return config

    def test_drug_scores_cannot_stand_in_for_missing_mic_measurements(self):
        flag = "mean_mic_by_drug_for_each_bacteria"
        frame = pd.DataFrame({
            "time_step": [0, 1], "time_in_years": [0., 1 / 365],
            "org_currently_infected": [2, 3], "org_drug_score_sum_agent": [0., 0.],
        })
        with detail.capture_detail_results() as results:
            detail.create_detail_plots(frame, self.config(flag))
        self.assertEqual(results[flag]["status"], "unavailable")
        self.assertIn("No MIC sum columns", results[flag]["reason"])
        self.assertEqual(results[flag]["relative_paths"], [])

    def test_grouped_plots_read_measured_acquisitions_and_clinical_events(self):
        # Real native field names. Deliberately distinct counts expose the
        # difference between a person-day and a bacterium acquisition event.
        raw = pd.DataFrame({
            "time_in_years": [2., 3.], "total_population": [100, 200],
            "number_in_hospital": [8, 9], "number_severely_immunosuppressed": [1, 2],
            "infection_acquisition_people_count": [4, 0],
            "infection_acquisition_people_with_any_r_count": [1, 0],
            "infection_acquisition_people_past_year": [110, 80],
            "new_drug_initiations_count": [9, 3],
            "new_drug_initiations_with_active_infection_count": [4, 1],
            "escherichia_coli_currently_infected": [12, 24],
            "escherichia_coli_number_with_sepsis": [2, 4],
            "escherichia_coli_sepsis_onset_events": [1, 4],
            "escherichia_coli_infection_acquisition_events_carrier_at_acquisition": [3, 0],
            "escherichia_coli_infection_acquisition_events_non_carrier_at_acquisition": [2, 0],
            "escherichia_coli_infections_prevented_by_drug": [4, 3],
        })
        selected = get_required_columns(list(raw.columns), include_calibration=False)
        config = self.config("grouped_plots", *(f"create_grouped_figure_{i}" for i in (1, 2, 3, 4, 9, 10)))
        config.smoothing_window_days = 1
        panels = {}

        def capture(path, **kwargs):
            panels[Path(path).stem] = [
                [line.get_ydata() for line in ax.lines] for ax in plt.gcf().axes
            ]

        with patch.object(plt, "savefig", side_effect=capture):
            analysis.create_grouped_plots(raw[selected], config)

        np.testing.assert_allclose(panels["grouped_figure_1"][1][0], [.1, .2])
        np.testing.assert_allclose(panels["grouped_figure_2"][0][0], [1.1, .4])
        np.testing.assert_allclose(panels["grouped_figure_3"][3][0], [.05, 0])
        np.testing.assert_allclose(panels["grouped_figure_4"][0][0], [.25, np.nan])
        np.testing.assert_allclose(panels["grouped_figure_9"][0], [[9, 3], [4, 1]])
        np.testing.assert_allclose(panels["grouped_figure_10"][1][0], [4, 3])

    def test_stacked_figures_smooth_each_interleaved_policy_in_time_order(self):
        config = self.config("grouped_plots", *(f"create_grouped_figure_{i}" for i in (5, 8, 9)))
        config.smoothing_window_days = 3
        frame = pd.DataFrame({
            "policy_option": [2, 0, 2, 0, 2, 0],
            "time_in_years": [3., 2., 1., 3., 2., 1.],
            "org_immune_clearance": [8, 1, 8, 6, 8, 2],
            "total_currently_infected": [80, 20, 80, 30, 80, 10],
            "currently_taking_drug_count": [40, 6, 40, 9, 40, 3],
            "syndrome_1_infected": 1, "north_america_population": [800, 100] * 3,
            "taking_two_drugs_count": [8, 2, 8, 2, 8, 1],
        })
        original = frame.copy()
        panels = {}

        def capture(path, **kwargs):
            panels[Path(path).relative_to(self.output).as_posix()] = plt.gcf().axes

        with patch.object(plt, "savefig", side_effect=capture):
            analysis.create_grouped_plots(frame, config)
            baseline = frame[frame.policy_option == 0].set_axis([4, 4, 2])
            single = self.config("grouped_plots", "create_grouped_figure_5")
            single.smoothing_window_days = config.smoothing_window_days
            analysis.create_grouped_plots(baseline, single)

        self.assertEqual(len(panels), 7)
        direct = panels["grouped_figure_5.png"]
        first = panels["policy_0/grouped_figure_5.png"]
        second = panels["policy_2/grouped_figure_5.png"]
        np.testing.assert_array_equal(direct[3].lines[0].get_ydata(), first[3].lines[0].get_ydata())
        np.testing.assert_allclose(first[1].lines[0].get_xdata(), [1, 2, 3])
        np.testing.assert_allclose(first[1].lines[0].get_ydata(), [1.5, 3, 3.5])
        np.testing.assert_allclose(first[2].lines[0].get_ydata(), [15, 20, 25])
        np.testing.assert_allclose(first[2].lines[1].get_ydata(), [4.5, 6, 7.5])
        np.testing.assert_allclose(first[3].lines[0].get_ydata(), [10, 15, 14])
        np.testing.assert_allclose(second[1].lines[0].get_ydata(), [8, 8, 8])
        np.testing.assert_allclose(second[3].lines[0].get_ydata(), [10, 10, 10])
        # Figure 9 stacks single users and multiple users. The upper edges
        # are the centred means of single users and all users respectively.
        for policy, population, single_users, all_users in (
            (0, 100, [3, 13 / 3, 5.5], [4.5, 6, 7.5]),
            (2, 800, [32, 32, 32], [40, 40, 40]),
        ):
            region = panels[f"policy_{policy}/grouped_figure_8.png"][1]
            boundary = region.collections[0].get_paths()[0].vertices
            self.assertEqual(boundary[:, 1].max(), population)
            drugs = panels[f"policy_{policy}/grouped_figure_9.png"][1]
            lower = [0, 0, 0]
            for layer, upper in zip(drugs.collections, (single_users, all_users), strict=True):
                x, y = layer.get_paths()[0].vertices.T
                np.testing.assert_allclose([y[x == year].min() for year in (1, 2, 3)], lower)
                np.testing.assert_allclose([y[x == year].max() for year in (1, 2, 3)], upper)
                lower = upper
        pd.testing.assert_frame_equal(frame, original)
        self.assertEqual(config.output_dir, self.output)

    def test_figure_12_rolling_sums_keep_interleaved_policies_separate(self):
        config = self.config("grouped_plots", "create_grouped_figure_12")
        frame = pd.DataFrame({
            "policy_option": [2, 0, 2, 0],
            "time_in_years": [2., 2., 1., 1.],
            "alpha_currently_infected": [20, 30, 20, 10],
            "alpha_infected_with_any_r_positive_drug_a": [16, 6, 20, 0],
        })
        benchmark = pd.DataFrame({
            "Bacteria": ["alpha"], "Drug": ["drug_a"], "Note": [""],
            calibration_summary.RESISTANCE_SIM_COL: [10.],
            calibration_summary.RESISTANCE_TARGET_COL: [0.],
        })
        axes = []
        with (
            patch("amr_simulation_output_analysis.plotting.grouped_plots.get_resistance_benchmark_table",
                  return_value={"data": benchmark}),
            patch.object(plt, "savefig", side_effect=lambda *a, **kw: axes.extend(plt.gcf().axes)),
        ):
            analysis.create_grouped_plots(frame, config)
        self.assertEqual(len(axes[2].lines), 2)
        np.testing.assert_allclose(axes[2].lines[0].get_ydata(), [0, 15])
        np.testing.assert_allclose(axes[2].lines[1].get_ydata(), [100, 90])

    def test_selected_legacy_policy_is_sorted_before_benchmark_and_detail_windows(self):
        config = self.config("grouped_plots", "create_grouped_figure_12", "incidence_of_infection")
        config.legacy_v1 = True
        config.policies_to_plot = [0]
        config.smoothing_window_days = 3
        frame = pd.DataFrame({
            "policy_option": [0, 2, 0, 2, 0], "time_step": [367, 365, 365, 366, 366],
            "alpha_currently_infected": 10,
            "alpha_infected_with_any_r_positive_drug_a": [3, 9, 1, 9, 2],
            "africa_population": 1000, "alpha_newly_infected_africa": [3, 9, 1, 9, 2],
        }, index=[3, 3, 3, 5, 5])
        frame["time_in_years"] = frame["time_step"] / 365
        benchmark = pd.DataFrame({
            "Bacteria": ["alpha"], "Drug": ["drug_a"], "Note": [""],
            calibration_summary.RESISTANCE_SIM_COL: [20.],
            calibration_summary.RESISTANCE_TARGET_COL: [0.],
        })
        cache = Mock()
        cache.get_simulation_data.return_value = cache.get_preprocessed_data.return_value = frame
        cache.get_simulation_csv_path.return_value = None
        panels = {}

        def capture(path, **kwargs):
            panels[Path(path).stem] = plt.gcf().axes

        with (
            patch.object(analysis, "DataCache", return_value=cache),
            patch("amr_simulation_output_analysis.plotting.grouped_plots.get_resistance_benchmark_table",
                  return_value={"data": benchmark}),
            patch.object(plt, "savefig", side_effect=capture),
        ):
            analysis.create_all_plots(config)
        benchmark_line = panels["grouped_figure_12"][2].lines[0]
        incidence = panels["alpha_incidence_by_region"][0].lines[0]
        np.testing.assert_allclose(benchmark_line.get_ydata(), [10, 15, 20])
        np.testing.assert_allclose(incidence.get_xdata(), np.arange(365, 368) / 365)
        np.testing.assert_allclose(incidence.get_ydata(), [1.5, 2, 2.5])

    def test_mixed_legacy_policies_stop_before_detail_rendering(self):
        config = self.config("incidence_of_infection")
        config.legacy_v1 = True
        frame = pd.DataFrame({"policy_option": [0, 2], "time_step": [1, 1]})
        with patch.object(detail, "create_incidence_of_infection_plots") as render:
            with self.assertRaisesRegex(ValueError, "one policy per input"):
                analysis.create_detail_plots(frame, config)
        render.assert_not_called()

    def test_sepsis_onset_proxy_excludes_nonpositive_differences(self):
        # An onset can survive recovery in the event count while a fading
        # sepsis flag remains after the active infection has disappeared.
        frame = pd.DataFrame({
            "time_in_years": [1., 2., 3.],
            "total_population": [100, 100, 100],
            "number_in_hospital": [3, 3, 3],
            "number_severely_immunosuppressed": [0, 0, 0],
            "org_currently_infected": [5, 1, 0],
            "org_number_with_sepsis": [1, 1, 1],
            "org_sepsis_onset_events": [2, 1, 1],
        })
        config = self.config("grouped_plots", "create_grouped_figure_1")
        config.smoothing_window_days = 1
        plotted = []
        with patch.object(plt, "savefig", side_effect=lambda *a, **kw: plotted.append(plt.gcf().axes[1])):
            analysis.create_grouped_plots(frame, config)
        np.testing.assert_allclose(plotted[0].lines[0].get_ydata(), [0.5, np.nan, np.nan])

    def test_resistance_proxy_is_visible_above_one_without_assuming_tb_adjustment(self):
        frame = pd.DataFrame({
            "time_in_years": [1., 2.],
            "total_population": [100, 100],
            "number_in_hospital": [0, 0],
            "number_severely_immunosuppressed": [0, 0],
            "resistance_among_infected": [1.5, 2.],
        })
        config = self.config("grouped_plots", "create_grouped_figure_1")
        config.smoothing_window_days = 1
        panels = []
        with patch.object(plt, "savefig", side_effect=lambda *a, **kw: panels.append(plt.gcf().axes[3])):
            analysis.create_grouped_plots(frame, config)
        np.testing.assert_allclose(panels[0].lines[0].get_ydata(), [1.5, 2.])
        self.assertGreaterEqual(panels[0].get_ylim()[1], 2.)
        self.assertNotIn("MDR-TB", panels[0].get_title())

    def test_figure_11_shows_only_observed_years_from_2024(self):
        config = self.config("grouped_plots", "create_grouped_figure_11")
        config.smoothing_window_days = 1
        days = np.arange(35_040)
        frame = pd.DataFrame({
            "time_in_years": np.round(days / 365, 3),
            "policy_option": 0,
            "deaths_sepsis_past_year": np.where(days < 94 * 365, 999, 1),
            "deaths_infection_non_sepsis_past_year": np.where(days < 95 * 365, 2, 4),
        })
        captured = []
        with patch.object(plt, "savefig", side_effect=lambda *a, **kw: captured.append(plt.gcf().axes)):
            analysis.create_grouped_plots(frame.iloc[:730], config)
            analysis.create_grouped_plots(frame, config)

        (short_plot, short_table), (plot, table) = captured
        self.assertFalse(short_plot.lines)
        self.assertFalse(short_table.tables)
        self.assertTrue(short_table.texts)
        self.assertEqual(len(plot.lines), 1)
        line = plot.lines[0]
        self.assertEqual(line.get_label(), "Policy 0 (2024-2025)")
        np.testing.assert_allclose(line.get_ydata(), np.repeat([3., 5.], 365))
        cells = table.tables[0].get_celld()
        self.assertEqual(cells[1, 1].get_text().get_text(), "2024-2025")
        self.assertEqual(cells[1, 2].get_text().get_text(), "4.0")

    def test_figure_12_counts_each_drug_once_across_care_settings(self):
        config = self.config("grouped_plots", "create_grouped_figure_12")
        config.smoothing_window_days = 1
        totals = pd.DataFrame({
            "time_in_years": [1., 2.],
            "alpha_currently_infected": [10, 10],
            "beta_currently_infected": [30, 30],
            "alpha_infected_with_any_r_positive_drug_a": [6, 6],
            "beta_infected_with_any_r_positive_drug_b": [3, 3],
        })
        split = totals.assign(
            alpha_infected_with_any_r_positive_hospital_drug_a=[2, 6],
            alpha_infected_with_any_r_positive_community_drug_a=[4, 0],
            beta_infected_with_any_r_positive_hospital_drug_b=[1, 0],
            beta_infected_with_any_r_positive_community_drug_b=[2, 3],
        )
        benchmark = pd.DataFrame({
            "Bacteria": ["alpha", "beta"], "Drug": ["drug_a", "drug_b"], "Note": ["", ""],
            calibration_summary.RESISTANCE_SIM_COL: [60., 10.],
            calibration_summary.RESISTANCE_TARGET_COL: [0., np.nan],
        })
        self.assertEqual(calibration_summary._calculate_overall_resistance(benchmark), (60., 0., 1))
        panels = []
        with (
            patch("amr_simulation_output_analysis.plotting.grouped_plots.get_resistance_benchmark_table",
                  return_value={"data": benchmark}),
            patch.object(plt, "savefig", side_effect=lambda *a, **kw: panels.append(plt.gcf().axes)),
        ):
            for frame in (totals, split):
                analysis.create_grouped_plots(frame, config)

        # Volume weights use (6 + 3) / (10 + 30). Equal weights average
        # 6/10 and 3/30. A zero target counts, a missing one does not.
        self.assertEqual(len(panels), 2)
        for weighted, pair_mean, benchmark_panel in panels:
            for panel, expected in ((weighted, 22.5), (pair_mean, 35.), (benchmark_panel, 60.)):
                self.assertEqual(len(panel.lines), 1)
                np.testing.assert_allclose(panel.lines[0].get_ydata(), [expected, expected])

    def test_figure_12_reuses_rolling_counts_only_within_each_bacterium_and_window(self):
        config = self.config("grouped_plots", "create_grouped_figure_12")
        days = np.arange(366)

        def counts(first, last):
            return [first] + [0] * 364 + [last]

        frame = pd.DataFrame({
            "time_in_years": 1. + days / 365.,
            "alpha_currently_infected": counts(10, 10),
            "beta_currently_infected": counts(100, 50),
            "alpha_infected_with_any_r_positive_drug_a": counts(6, 0),
            "beta_infected_with_any_r_positive_drug_a": counts(40, 5),
            "alpha_infected_with_any_r_positive_drug_b": counts(2, 2),
            "alpha_infected_with_any_r_positive_drug_c": counts(10, 10),
        })
        benchmark = pd.DataFrame({
            "Bacteria": ["alpha", "beta", "alpha", "alpha"],
            "Drug": ["drug_a", "drug_a", "drug_b", "drug_c"],
            "Note": [""] * 4,
            calibration_summary.RESISTANCE_SIM_COL: [30., 30., 20., 100.],
            calibration_summary.RESISTANCE_TARGET_COL: [0., 40., 20., np.nan],
        })
        rolling = pd.Series.rolling
        calls = []
        lines = []

        def record_window(series, *args, **kwargs):
            if series.name in ("alpha_currently_infected", "beta_currently_infected"):
                calls.append((series.name, kwargs["window"]))
            return rolling(series, *args, **kwargs)

        def capture(*args, **kwargs):
            lines.append(plt.gcf().axes[2].lines[0].get_ydata())

        for years_before, windows, last in ((1, [365, 730], 20.), (0, [365], 10.)):
            config.calibration_window_years_before = years_before
            calls.clear()
            with (
                self.subTest(years_before=years_before),
                patch("amr_simulation_output_analysis.plotting.grouped_plots.get_resistance_benchmark_table",
                      return_value={"data": benchmark}),
                patch.object(pd.Series, "rolling", record_window),
                patch.object(plt, "savefig", side_effect=capture),
            ):
                analysis.create_grouped_plots(frame, config)
                self.assertCountEqual(calls, [
                    (f"{name}_currently_infected", window)
                    for name in ("alpha", "beta") for window in windows
                ])
                # After day zero leaves the trailing year, alpha can expand
                # from 0% and 20% to 30% and 20%. At 50 cases beta stays
                # at 10%. Drug C has no benchmark target.
                np.testing.assert_array_equal(lines[-1], [40.] * 365 + [last])

    def test_unavailable_target_is_flagged_without_hiding_a_gate_input(self):
        frame = pd.DataFrame({
            "alpha_currently_infected": [100], "drug_a_currently_on_drug": [1],
            "alpha_infected_with_any_r_positive_drug_a": [0], "alpha_sum_any_r_drug_a": [0.],
        })
        path = self.output / "targets.csv"
        path.write_text("Bacteria,drug_a\nalpha,misplaced note\n", encoding="utf-8")
        targets = calibration_summary._load_bacteria_drug_matrix(path, dot_reason="negligible potency")
        table = calibration_summary._calculate_resistance_table(frame, frame, pd.DataFrame(), targets)
        self.assertEqual(table.loc[0, calibration_summary.RESISTANCE_SIM_COL], 0.)
        self.assertIn("infection target unavailable", table.loc[0, "Note"])
        self.assertEqual(len(calibration_summary._filter_resistance_rows_for_fit(table)), 1)
        self.assertEqual(calibration_summary._calculate_overall_resistance(table), (None, None, 0))
        table.loc[0, calibration_summary.RESISTANCE_TARGET_COL] = 1.
        table.loc[0, calibration_summary.RESISTANCE_SIM_COL] = np.inf
        self.assertEqual(calibration_summary._calculate_overall_resistance(table), (None, None, 0))

    def test_regional_death_charts_describe_only_the_reported_causes(self):
        config = self.config("death_rate_by_region", "age_specific_death_rate_by_region")
        data = {
            "time_in_years": [1.], "total_deaths": [10],
            "deaths_sepsis_model_scope": [2], "deaths_infection_non_sepsis_model_scope": [1],
            "africa_prop_age_0_5": [1.],
            "asia_prop_age_0_5": [1.], "asia_prop_age_0_5_deaths_background": [0],
        }
        causes = {"background": 4, "sepsis": 2, "infection_non_sepsis": 1, "drug_toxicity": 1}
        for region in ("north_america", "south_america", "africa", "asia", "europe", "oceania"):
            data[f"{region}_population"] = [100]
            for cause, count in causes.items():
                data[f"{region}_deaths_{cause}"] = [count if region == "africa" else 0]
        for cause, count in causes.items():
            data[f"africa_prop_age_0_5_deaths_{cause}"] = [count]
        frame = pd.DataFrame(data)
        charts = {}

        def capture(path, **kwargs):
            charts[Path(path).name] = plt.gcf().axes[0]

        with patch.object(plt, "savefig", side_effect=capture):
            detail.create_death_rate_by_region_plots(frame, config)
            detail.create_age_specific_death_rate_by_region_plots_working(frame, config)

        regional = charts["africa_death_rate.png"]
        for axis in (regional, charts["africa_age_specific_death_rates.png"]):
            values = {line.get_label(): line.get_ydata()[0] for line in axis.lines}
            self.assertNotIn("All-cause", values)
            self.assertAlmostEqual(values["Combined reported causes"], .08)
            self.assertAlmostEqual(values["Sepsis (model scope)"], .02)
            self.assertAlmostEqual(values["Non-sepsis infection (model scope)"], .01)
        self.assertIn("Deaths shown: 8", regional.texts[0].get_text())
        partial = charts["asia_age_specific_death_rates.png"]
        self.assertEqual([line.get_label() for line in partial.lines], ["Background"])

    def test_death_ratio_axes_include_the_observed_values(self):
        # A small population can lose much more than 0.5% over one year.
        deaths = {"": 6, "_sepsis": 2, "_background": 3,
                  "_infection_non_sepsis": 1, "_drug_toxicity": 0}
        frame = pd.DataFrame({"time_in_years": [1., 2.]})
        for cause, count in deaths.items():
            column = f"deaths{cause}_past_year"
            frame[column] = count
            frame[column + "_proportion"] = count / 122
        config = self.config("grouped_plots", "create_grouped_figure_2", "create_grouped_figure_9")
        limits = {}

        def capture(path, **kwargs):
            ax = plt.gcf().axes[3]
            self.assertTrue(ax.lines)
            limits[Path(path).stem] = ax.get_ylim()

        with patch.object(plt, "savefig", side_effect=capture):
            analysis.create_grouped_plots(frame, config)

        for panel, count in (("grouped_figure_2", 6), ("grouped_figure_9", 2)):
            lower, upper = limits[panel]
            self.assertEqual(lower, 0)
            self.assertGreaterEqual(upper, count / 122)

    def test_activity_uses_matched_exposures_and_an_independent_figure_switch(self):
        raw = pd.DataFrame({
            "time_in_years": [0., 1.],
            "a_applied_activity_sum": [3., 0.],
            "a_max_possible_applied_activity_sum": [4., 0.],
            "a_infected_and_on_any_drug": [7, 2],
            "b_applied_activity_sum": [1., 0.],
            "b_max_possible_applied_activity_sum": [6., 0.],
            "b_infected_and_on_any_drug": [1, 0],
            "unpaired_applied_activity_sum": [90., 90.],
            "helicobacter_pylori_applied_activity_sum": [10., 10.],
            "helicobacter_pylori_max_possible_applied_activity_sum": [10., 10.],
        })
        frame = raw[get_required_columns(list(raw.columns), include_calibration=False)]
        config = self.config("grouped_plots", "create_grouped_figure_6")
        config.smoothing_window_days = 1
        panels = []

        def capture(path, **kwargs):
            panels.extend([line.get_ydata() for line in ax.lines] for ax in plt.gcf().axes)

        with patch.object(plt, "savefig", side_effect=capture):
            analysis.create_grouped_plots(frame, config)

        self.assertEqual(len(panels), 4)
        np.testing.assert_allclose(panels[0][0], [.4, np.nan])
        np.testing.assert_allclose(panels[1][0], [4., 0.])
        np.testing.assert_allclose(panels[2][0], [10., 0.])
        np.testing.assert_allclose(panels[3], [[.75, np.nan], [1 / 6, np.nan]])

    def test_figure_6_matches_fresh_and_cached_activity_precision(self):
        config = self.config("grouped_plots", "create_grouped_figure_6")
        config.smoothing_window_days = 1
        # Adding the small contribution at float32 precision would lose it.
        small = 2.0 ** -10
        totals = []
        for dtype in ("Float32", "float32"):
            frame = pd.DataFrame({
                "time_in_years": [0., 1.],
                "a_applied_activity_sum": [32768., np.nan],
                "a_max_possible_applied_activity_sum": [65536., np.nan],
                "b_applied_activity_sum": [small, np.nan],
                "b_max_possible_applied_activity_sum": [small, np.nan],
            }, dtype=dtype)
            with patch.object(plt, "savefig", side_effect=lambda *a, **kw: totals.append(
                [ax.lines[0].get_ydata() for ax in plt.gcf().axes[1:3]]
            )):
                analysis.create_grouped_plots(frame, config)
        expected = [[32768. + small, np.nan], [65536. + small, np.nan]]
        self.assertEqual(len(totals), 2)
        for panels in totals:
            np.testing.assert_array_equal(panels, expected)

    def test_regional_acquisitions_already_include_hospital_events(self):
        raw = pd.DataFrame({
            "time_in_years": [0., 1.], "africa_population": [1000, 2000],
            "africa_hospital_population": [100, 50],
            "org_infection_acquisition_events_home_region_africa": [3, 4],
            "org_infection_acquisition_events_hospital_africa": [1, 2],
        })
        config = self.config("incidence_of_infection", "incidence_of_infection_hospital")
        config.smoothing_window_days = 1
        observed = {}

        def capture(path, **kwargs):
            line, = plt.gca().lines
            observed[Path(path).stem] = line.get_ydata()

        with patch.object(plt, "savefig", side_effect=capture):
            for flag, render in (
                ("incidence_of_infection", detail.create_incidence_of_infection_plots),
                ("incidence_of_infection_hospital", detail.create_incidence_of_infection_hospital_plots),
            ):
                selected = get_required_columns(
                    list(raw.columns), include_grouped_plots=False,
                    include_calibration=False, enabled_detail_plots=[flag],
                )
                render(raw[selected], config)

        np.testing.assert_allclose(observed["org_incidence_by_region"], [3, 2])
        np.testing.assert_allclose(observed["org_hospital_incidence_by_region"], [.01, .04])

    def test_carrier_incidence_uses_event_status_and_current_population(self):
        # Day 366 drops the initial three acquisitions from the trailing window.
        raw = pd.DataFrame({
            "time_in_years": np.arange(366) / 365,
            "total_population": 100,
            "org_presence_microbiome": [20] * 364 + [0, 25],
            "org_infection_acquisition_events_carrier_at_acquisition": [1] + [0] * 364 + [3],
            "org_infection_acquisition_events_non_carrier_at_acquisition": [2] + [0] * 364 + [1],
            "org_newly_infected_carrier": 80,
            "org_newly_infected_non_carrier": 90,
            "partial_presence_microbiome": 20,
            "partial_infection_acquisition_events_carrier_at_acquisition": 3,
        })
        flag = "carrier_vs_non_carrier_incidence"
        selected = get_required_columns(list(raw), include_grouped_plots=False,
                                        include_calibration=False, enabled_detail_plots=[flag])
        config = self.config(flag)
        config.smoothing_window_days = 1
        figures = []
        with patch.object(plt.Figure, "savefig", lambda fig, *args, **kwargs: figures.append(fig)):
            detail.create_carrier_vs_non_carrier_incidence_plots(raw[selected], config)
        figure, = figures
        carriers, others = figure.axes[0].lines
        np.testing.assert_allclose(carriers.get_ydata()[[0, -2, -1]], [5000, np.nan, 12000])
        np.testing.assert_allclose(others.get_ydata()[[0, -2, -1]], [2500, 2000, 100000 / 75])
        np.testing.assert_allclose(figure.axes[1].lines[0].get_ydata()[[0, -1]], [1 / 3, .75])

    def test_legacy_regional_incidence_combines_the_two_separate_settings(self):
        frame = pd.DataFrame({
            "time_in_years": [0., 1.], "africa_population": [1000, 2000],
            "org_newly_infected_africa": [2, 2], "org_newly_infected_hospital_africa": [1, 2],
        })
        config = self.config("incidence_of_infection")
        config.smoothing_window_days = 1
        observed = []

        def capture(path, **kwargs):
            observed.extend(line.get_ydata() for line in plt.gca().lines)

        with patch.object(plt, "savefig", side_effect=capture):
            detail.create_incidence_of_infection_plots(frame, config)
        np.testing.assert_allclose(observed, [[3, 2]])

    def test_detail_color_map_works_with_the_locked_matplotlib(self):
        frame = pd.DataFrame({
            "time_in_years": [0.0, 1.0],
            "example_currently_infected": [1, 1],
            "example_infected_with_fixture": [0, 1],
        })
        config = self.config("resistance_mechanism_by_bacteria")
        config.dpi = 40
        with patch.object(detail, "extract_resistance_mechanisms_from_csv", return_value=["fixture"]):
            detail.create_resistance_mechanism_by_bacteria_plots(frame, config)
        image = self.output / "resistance_mechanism_by_bacteria" / "example_resistance_mechanism.png"
        self.assertTrue(image.read_bytes().startswith(b"\x89PNG"))
        self.assertFalse(plt.get_fignums())

    def test_final_plot_annotation_uses_last_position_not_series_label(self):
        config = self.config("death_rate_by_bacteria")
        cache = Mock()
        cache.get_simulation_data.return_value = pd.DataFrame({
            "time_in_years": [0.0, 1.0],
            "example_currently_infected": [1, 1],
            "example_infection_resolution_death_from_sepsis": [0, 1],
        }, index=[8, 12])
        annotations = []

        def capture(*args, **kwargs):
            annotations.extend(t.get_text() for t in plt.gca().texts)

        with patch.object(plt, "savefig", side_effect=capture), patch.object(
            detail, "load_empirical_calibration_data", return_value=None, create=True
        ):
            detail.create_death_rate_by_bacteria_plots(config, cache)
        self.assertTrue(any(s.startswith("Final rate: 0.500") for s in annotations), annotations)
        self.assertFalse(plt.get_fignums())

    def test_registry_drives_loader_selection_and_dispatch(self):
        config = self.config("basic_plots")
        config.simulation_csv = self.output / "simulation_summary_123456.csv"
        frame = pd.DataFrame(
            {
                "policy_option": [0],
                "time_step": [0],
                "time_in_years": [0.0],
                "infection_proportion": [0.1],
                "death_proportion": [0.01],
            }
        )
        cache = Mock()
        cache.get_simulation_data.return_value = frame
        cache.get_preprocessed_data.return_value = frame
        cache.get_simulation_csv_path.return_value = config.simulation_csv
        with (
            patch.object(analysis, "DataCache", return_value=cache),
            patch.object(analysis, "create_detail_plots") as dispatch,
            redirect_stdout(StringIO()),
        ):
            analysis.create_all_plots(config)
        self.assertIs(
            cache.get_simulation_data.call_args.kwargs["csv_file"], config.simulation_csv
        )
        self.assertEqual(
            cache.get_simulation_data.call_args.kwargs["enabled_detail_plots"],
            ["basic_plots"],
        )
        dispatch.assert_called_once()
        pd.testing.assert_frame_equal(dispatch.call_args.args[0], frame)
        dispatched_config = dispatch.call_args.args[1]
        self.assertIsNot(dispatched_config, config)
        self.assertEqual(dispatched_config.output_dir, config.output_dir)
        self.assertEqual(dispatched_config.simulation_run_id, "123456")
        self.assertIsNone(config.simulation_run_id)

    def test_missing_preprocessed_frame_stops_before_policy_filtering_and_dispatch(self):
        cache = Mock()
        cache.get_simulation_data.return_value = pd.DataFrame({"policy_option": [0]})
        cache.get_simulation_csv_path.return_value = None
        cache.get_preprocessed_data.return_value = None
        with (
            patch.object(analysis, "DataCache", return_value=cache),
            patch.object(analysis, "create_grouped_plots") as grouped,
            patch.object(analysis, "create_detail_plots") as detail_plots,
            self.assertRaisesRegex(RuntimeError, "Failed to preprocess simulation data"),
        ):
            analysis.create_all_plots(self.config("grouped_plots", "basic_plots"))
        grouped.assert_not_called()
        detail_plots.assert_not_called()

    def test_unsupported_flag_fails_before_cache_read(self):
        config = self.config("proportion_share_among_drug_users")
        with patch.object(analysis, "DataCache") as cache:
            with self.assertRaisesRegex(
                NotImplementedError, "proportion_share_among_drug_users"
            ):
                analysis.create_all_plots(config)
        cache.assert_not_called()

    def test_node_default_dispatches_the_five_catalog_handlers(self):
        config = PlotConfig.for_node(
            self.output / "simulation_summary_123456.csv", self.output,
            {"profile": "default", "detail": [], "grouped": True},
            tuple(flag for flag, _, _ in detail.DETAIL_PLOT_REGISTRY),
        )
        expected = {
            "create_incidence_of_infection_plots",
            "create_death_rate_by_region_plots",
            "create_microbiome_resistance_microbiome_vs_infection_plots",
            "create_carrier_infection_share_plot",
            "create_carriage_duration_distribution_plot",
        }
        frame = pd.DataFrame({"run_id": [123456], "time_step": [0]})
        with ExitStack() as stack:
            cache = stack.enter_context(patch.object(detail, "DataCache"))
            handler_names = {name for _, name, _ in detail.DETAIL_PLOT_REGISTRY}
            handlers = {name: stack.enter_context(patch.object(detail, name)) for name in handler_names}
            detail.create_detail_plots(frame, config)
        cache.assert_not_called()
        self.assertEqual({name for name, mock in handlers.items() if mock.called}, expected)
        for name in expected:
            with self.subTest(handler=name):
                handlers[name].assert_called_once_with(frame, config)

    def test_alias_flags_dispatch_one_shared_handler(self):
        config = self.config(
            "drug_score_summary", "drug_score_analysis_by_bacteria"
        )
        frame = pd.DataFrame({"policy_option": [0], "time_step": [0]})
        with patch.object(detail, "create_drug_score_summary_plots") as handler:
            detail.create_detail_plots(frame, config)
        handler.assert_called_once_with(frame, config)

    def test_summary_only_selects_current_acquisitions_and_stocks(self):
        measures = [
            "sepsis_episode_onset_people_count",
            "infection_acquisition_people_count",
            "infection_acquisition_events_by_bacteria",
            "org_currently_infected",
            "org_currently_infected_hospital_count",
            "org_currently_infected_community_count",
            "org_infection_acquisition_events_with_any_r_hospital",
            "org_infection_acquisition_events_with_any_r_community",
            "org_infection_acquisition_events_hospital_north_america",
            "org_infection_acquisition_events_home_region_north_america",
            "org_infection_acquisition_events_carrier_at_acquisition",
            "org_infection_acquisition_events_non_carrier_at_acquisition",
            "org_infection_acquisition_events_under_5",
            "org_infection_acquisition_events_over_65",
        ]
        selected = get_required_columns(
            measures + ["org_sum_mic_example"], include_grouped_plots=False, include_calibration=True,
        )
        self.assertCountEqual(selected, measures)

    def test_exact_column_selectors_exclude_context_suffixes(self):
        columns = [
            "time_step",
            "entity_currently_infected",
            "entity_presence_microbiome",
            "entity_microbiome_r_positive_agent_a",
            "entity_currently_infected_hospital_count",
            "entity_sum_any_r_hospital_agent_a",
            "entity_infected_with_any_r_positive_agent_a",
            "entity_infected_with_any_r_positive_hospital_agent_a",
            "entity_infected_with_any_r_positive_community_agent_a",
        ]
        microbiome = get_required_columns(
            columns,
            include_grouped_plots=False,
            include_calibration=False,
            enabled_detail_plots=[
                "proportion_of_microbiome_presence_with_resistance_by_drug"
            ],
        )
        self.assertIn("entity_microbiome_r_positive_agent_a", microbiome)
        self.assertIn("entity_presence_microbiome", microbiome)
        hospital = get_required_columns(
            columns,
            include_grouped_plots=False,
            include_calibration=False,
            enabled_detail_plots=["mean_any_r_by_drug_for_each_bacteria_hospital"],
        )
        self.assertIn("entity_sum_any_r_hospital_agent_a", hospital)
        self.assertIn("entity_currently_infected_hospital_count", hospital)
        global_positive = get_required_columns(
            columns,
            include_grouped_plots=False,
            include_calibration=False,
            enabled_detail_plots=[
                "proportion_of_people_with_any_resistance_by_drug_for_each_bacteria"
            ],
        )
        self.assertIn("entity_infected_with_any_r_positive_agent_a", global_positive)
        self.assertNotIn(
            "entity_infected_with_any_r_positive_hospital_agent_a", global_positive
        )
        self.assertNotIn(
            "entity_infected_with_any_r_positive_community_agent_a", global_positive
        )

    def test_cache_handlers_use_selected_frame_without_reload(self):
        config = self.config(
            "proportion_of_microbiome_presence_with_resistance_by_drug",
            "mean_any_r_by_drug_for_each_bacteria_hospital",
            "proportion_of_people_with_any_resistance_by_drug_for_each_bacteria",
        )
        frame = pd.DataFrame(
            {
                "policy_option": [7, 7],
                "time_in_years": [0.0, 1.0],
                "bug_presence_microbiome": [4, 8],
                "bug_microbiome_r_positive_drug_a": [1, 2],
                "bug_sum_any_r_hospital_drug_b": [3, 6],
                "bug_currently_infected_hospital_count": [6, 12],
                "bug_currently_infected": [8, 16],
                "bug_infected_with_any_r_positive_drug_c": [6, 12],
                "bug_infected_with_any_r_positive_hospital_noise": [99, 99],
                "bug_infected_with_any_r_positive_community_noise": [99, 99],
            }
        )
        original = frame.copy(deep=True)
        underlying = Mock()
        underlying.get_data.side_effect = AssertionError("global get_data used")
        underlying.get_simulation_data.side_effect = AssertionError(
            "global simulation reload used"
        )
        underlying.get_preprocessed_data.side_effect = AssertionError(
            "global preprocessing reload used"
        )
        underlying.get_empirical_data.return_value = None
        captured = {}

        def capture_plot(path, *args, **kwargs):
            captured[Path(path).name] = [
                np.asarray(line.get_ydata()) for line in plt.gca().get_lines()
            ]

        with (
            patch.object(detail, "DataCache", return_value=underlying),
            patch.object(detail.plt, "savefig", side_effect=capture_plot),
        ):
            detail.create_detail_plots(frame, config)

        np.testing.assert_allclose(
            captured["microbiome_resistance_drug_a.png"][0], [0.25, 0.25]
        )
        np.testing.assert_allclose(
            captured["hospital_resistance_bug.png"][0], [0.5, 0.5]
        )
        np.testing.assert_allclose(
            captured["proportion_resistance_bug.png"][0], [0.75, 0.75]
        )
        pd.testing.assert_frame_equal(frame, original)
        underlying.get_data.assert_not_called()
        underlying.get_simulation_data.assert_not_called()
        underlying.get_preprocessed_data.assert_not_called()
        self.assertEqual(underlying.get_empirical_data.call_count, 3)

        adapter = detail._FrameDataCache(underlying, frame)
        for alias in ("main", "analysis", "preprocessed", "raw", "simulation"):
            self.assertIs(adapter.get_data(alias), frame)
        with self.assertRaisesRegex(KeyError, "unknown"):
            adapter.get_data("unknown")

    def test_standalone_reports_skips_without_claiming_stale_charts(self):
        config = self.config("carriage_duration_distribution")
        stale = self.output / "carriage_duration_distribution" / "previous.png"
        stale.parent.mkdir()
        stale.write_bytes(b"previous chart")
        summary = self.output / "summary.txt"
        summary.write_text("fixture", encoding="utf-8")
        output = StringIO()

        def render(selected):
            detail.create_detail_plots(pd.DataFrame({"time_in_years": [0.0]}), selected)

        with (
            patch.object(amr_analysis, "PlotConfig", return_value=config),
            patch.object(amr_analysis, "STANDALONE_DETAIL_PLOTS", ()),
            patch.object(amr_analysis, "check_system_memory", return_value=True),
            patch.object(amr_analysis, "create_all_plots", render),
            patch.object(amr_analysis, "generate_calibration_summary", return_value=summary),
            redirect_stdout(output),
        ):
            code = amr_analysis.main(["--simulation-csv", "fixture.csv"])
        self.assertEqual(code, 0)
        self.assertIn("carriage_duration_distribution (unavailable)", output.getvalue())
        self.assertIn("No measured carriage duration", output.getvalue())
        self.assertNotIn("=== Analysis Complete ===", output.getvalue())
        self.assertEqual(stale.read_bytes(), b"previous chart")
        self.assertIsNone(detail._detail_capture.get())

    def test_safe_plot_failure_preserves_existing_figures_and_propagates(self):
        existing = plt.figure()
        original = set(plt.get_fignums())
        error = PermissionError("cannot save")

        @safe_plot_creation
        def failing_plot():
            plt.figure()
            plt.savefig(self.output / "unwritable.png")

        with (
            patch.object(plt, "savefig", side_effect=error),
            self.assertLogs("amr_analysis", level="ERROR"),
        ):
            with self.assertRaises(PermissionError) as caught:
                failing_plot()
        self.assertIs(caught.exception, error)
        self.assertEqual(set(plt.get_fignums()), original)
        self.assertTrue(plt.fignum_exists(existing.number))

    def test_activity_needs_matching_model_inputs_before_writing_a_chart(self):
        frame = pd.DataFrame({"time_step": [0], "time_in_years": [0.0]})
        config = self.config("global_antibiotic_activity")
        with detail.capture_detail_results() as results:
            detail.create_detail_plots(frame, config)
        self.assertEqual(results["global_antibiotic_activity"]["status"], "unavailable")
        self.assertIn("manifest", results["global_antibiotic_activity"]["reason"])

        with (
            patch.object(detail, "activity_input_identity", return_value="0" * 64),
            detail.capture_detail_results() as results,
            self.assertRaisesRegex(ValueError, "scientific inputs differ"),
        ):
            detail.create_detail_plots(frame, config)
        self.assertEqual(results["global_antibiotic_activity"]["status"], "failed")
        self.assertIn("model revision", results["global_antibiotic_activity"]["reason"])
        self.assertFalse((self.output / "global_antibiotic_activity").exists())

    def test_calibration_summary_loads_explicit_csv(self):
        config = self.config()
        config.simulation_csv = self.output / "simulation_summary_123456.csv"
        cache = Mock()
        cache.get_simulation_data.return_value = None
        with (
            patch.object(calibration_summary, "DataCache", return_value=cache),
            patch.object(calibration_summary.CalibrationTargets, "load"),
            redirect_stdout(StringIO()),
        ):
            self.assertIsNone(calibration_summary.generate_calibration_summary(config))

        cache.get_simulation_data.assert_called_once_with(
            csv_file=config.simulation_csv,
            use_column_subset=True,
            include_detail_plots=False,
        )

    def test_cli_routes_run_csv_and_output_directory(self):
        csv_arg = Path("run inputs/simulation_summary_123456.csv")
        output_arg = Path("run plots")
        output_dir = self.output / output_arg
        summary = output_dir / "calibration_summary_123456.txt"
        output_dir.mkdir()
        summary.write_text("fixture", encoding="utf-8")
        output = StringIO()
        with (
            chdir(self.output),
            patch.object(amr_analysis, "check_system_memory", return_value=True),
            patch.object(amr_analysis, "create_all_plots") as plots,
            patch.object(
                amr_analysis, "generate_calibration_summary", return_value=summary
            ) as snapshot,
            redirect_stdout(output),
        ):
            status = amr_analysis.main(
                ["--simulation-csv", str(csv_arg), "--output-dir", str(output_arg)]
            )

        self.assertEqual(status, 0)
        plots.assert_called_once()
        config = plots.call_args.args[0]
        self.assertEqual(config.simulation_csv, self.output / csv_arg)
        self.assertEqual(config.output_dir, output_dir)
        snapshot.assert_called_once_with(config)
        self.assertIn(str(output_dir), output.getvalue())

    def test_cli_returns_nonzero_for_missing_or_unreadable_csv(self):
        cache = analysis.DataCache()
        cache.clear_cache()
        self.addCleanup(cache.clear_cache)
        missing_csv = self.output / "simulation_summary_123456.csv"
        unreadable_csv = self.output / "simulation_summary_654321.csv"
        unreadable_csv.mkdir()
        output_dir = self.output / "run plots"

        for input_csv in (missing_csv, unreadable_csv):
            with self.subTest(csv=input_csv):
                output = StringIO()
                with (
                    patch.object(amr_analysis, "check_system_memory", return_value=True),
                    patch.object(calibration_summary.CalibrationTargets, "load"),
                    self.assertLogs(analysis.data_loader.__name__, level="ERROR") as logs,
                    redirect_stdout(output),
                ):
                    status = amr_analysis.main(
                        [
                            "--simulation-csv", str(input_csv),
                            "--output-dir", str(output_dir),
                        ]
                    )

                self.assertEqual(status, 1)
                message = output.getvalue()
                self.assertIn("=== Analysis Incomplete ===", message)
                self.assertNotIn("=== Analysis Complete ===", message)
                self.assertNotIn("Comprehensive analysis completed successfully", message)
                self.assertIn(str(input_csv.resolve()), "\n".join(logs.output))
                self.assertFalse(output_dir.exists())

    def test_summary_must_be_published_before_reporting_success(self):
        path = self.output / "summary.txt"
        for state in ("missing", "empty"):
            if state == "empty":
                path.touch()
            with (
                self.subTest(state=state),
                patch.object(amr_analysis, "create_all_plots"),
                patch.object(amr_analysis, "generate_calibration_summary", return_value=path),
                redirect_stdout(StringIO()) as output,
            ):
                self.assertEqual(amr_analysis.main(["--simulation-csv", "fixture.csv"]), 1)
                self.assertIn("Calibration snapshot was not generated.", output.getvalue())

    def test_caller_returns_nonzero_after_plot_failure(self):
        config = self.config()
        summary = self.output / "summary.txt"
        summary.write_text("valid", encoding="utf-8")
        output = StringIO()
        with (
            patch.object(amr_analysis, "PlotConfig", return_value=config),
            patch.object(amr_analysis, "check_system_memory", return_value=True),
            patch.object(
                amr_analysis,
                "create_all_plots",
                side_effect=PermissionError("cannot write plot"),
            ),
            patch.object(
                amr_analysis, "generate_calibration_summary", return_value=summary
            ),
            redirect_stdout(output),
        ):
            status = amr_analysis.main(["--simulation-csv", "fixture.csv"])
        self.assertEqual(status, 1)
        self.assertIn("Analysis Incomplete", output.getvalue())
        self.assertNotIn("Comprehensive analysis completed successfully", output.getvalue())

    def test_caller_returns_nonzero_when_summary_is_missing(self):
        config = self.config()
        output = StringIO()
        with (
            patch.object(amr_analysis, "PlotConfig", return_value=config),
            patch.object(amr_analysis, "check_system_memory", return_value=True),
            patch.object(amr_analysis, "create_all_plots"),
            patch.object(amr_analysis, "generate_calibration_summary", return_value=None),
            redirect_stdout(output),
        ):
            status = amr_analysis.main(["--simulation-csv", "fixture.csv"])
        self.assertEqual(status, 1)
        self.assertIn("Analysis Incomplete", output.getvalue())
        self.assertIn("Calibration snapshot was not generated", output.getvalue())
        self.assertNotIn("=== Analysis Complete ===", output.getvalue())

    def test_caller_returns_zero_when_plots_and_summary_succeed(self):
        config = self.config()
        summary = self.output / "summary.txt"
        summary.write_text("valid", encoding="utf-8")
        output = StringIO()
        with (
            patch.object(amr_analysis, "PlotConfig", return_value=config),
            patch.object(amr_analysis, "check_system_memory", return_value=True),
            patch.object(amr_analysis, "create_all_plots"),
            patch.object(
                amr_analysis, "generate_calibration_summary", return_value=summary
            ),
            redirect_stdout(output),
        ):
            status = amr_analysis.main(["--simulation-csv", "fixture.csv"])
        self.assertEqual(status, 0)
        self.assertIn("=== Analysis Complete ===", output.getvalue())
        self.assertIn("Calibration snapshot written", output.getvalue())


if __name__ == "__main__":
    unittest.main()
