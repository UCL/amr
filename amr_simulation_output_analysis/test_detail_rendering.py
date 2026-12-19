"""Synthetic rendering checks for optional detail plots."""

import unittest
from contextlib import ExitStack, chdir, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd

from amr_simulation_output_analysis.config import PlotConfig
from amr_simulation_output_analysis.empirical import data_loader
from amr_simulation_output_analysis.plotting import detail_plots as detail


class DetailRenderingTests(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        output = Path(stack.enter_context(TemporaryDirectory()))
        self.config = PlotConfig(
            output_dir=output,
            smoothing_window_days=1,
            death_rate_by_bacteria=True,
            proportion_of_microbiome_presence_with_resistance_by_drug=True,
            mean_any_r_by_drug_for_each_bacteria_hospital=True,
            proportion_of_people_with_any_resistance_by_drug_for_each_bacteria=True,
        )
        self.cache = Mock()
        self.cache.get_empirical_data.return_value = {"resistance": None}
        stack.enter_context(patch.object(
            data_loader, "load_empirical_calibration_data", return_value={"drug_usage": None}
        ))
        stack.enter_context(redirect_stdout(StringIO()))
        self.axes = {}
        self.initial_figures = set(detail.plt.get_fignums())

        def capture(path, **kwargs):
            key = f"{path.parent.name}/{path.name}"
            self.assertNotIn(key, self.axes)
            fig = detail.plt.gcf()
            self.axes[key] = fig.axes[0]
            # Run the real renderer at low resolution, including marker placement.
            fig.savefig(path, dpi=20)
            self.assertTrue(path.read_bytes().startswith(b"\x89PNG"))

        stack.enter_context(patch.object(detail.plt, "savefig", side_effect=capture))

    def tearDown(self):
        self.assertEqual(set(detail.plt.get_fignums()), self.initial_figures)

    def test_all_six_regions_and_overall_use_each_current_column_once(self):
        regions = ["north_america", "south_america", "africa", "asia", "europe", "oceania"]
        data = {
            "time_step": [0, 1],
            "africa_currently_on_drug_agent_a": [99, 99],
            "sample_currently_on_drug_agent_a": [99, 99],
            "agent_a_currently_on_drug": [99, 99],
        }
        for i, region in enumerate(regions, 1):
            data[f"{region}_population"] = [10 * i, 10 * i]
            data[f"{region}_agent_a_currently_on_drug"] = [1, 0]
        data["asia_currently_on_drug_agent_a"] = [99, 99]
        frame = pd.DataFrame(data, index=[8, 12])
        original = frame.copy(deep=True)
        detail.create_regional_drug_usage_proportion_plots(frame, self.config)
        self.assertEqual(len(self.axes), 7)
        for i, region in enumerate(regions, 1):
            ax = self.axes[f"{region}/agent_a_usage_proportion.png"]
            np.testing.assert_allclose(ax.lines[0].get_ydata(), [10 / i, 0])
        overall = self.axes["overall/agent_a_usage_proportion.png"]
        np.testing.assert_allclose(overall.lines[0].get_ydata(), [100 * 6 / 210, 0])
        pd.testing.assert_frame_equal(frame, original)

    def test_partial_legacy_data_keeps_gaps_through_smoothing(self):
        self.config.smoothing_window_days = 3
        frame = pd.DataFrame({
            "time_in_years": [0, 1, 2],
            "asia_population": [10, 10, 10],
            "asia_currently_on_drug_agent_a": [1, np.nan, 0],
            "europe_agent_a_currently_on_drug": [8, 8, 8],  # No matching population.
            "africa_population": [0, 0, 0],
            "africa_agent_b_currently_on_drug": [0, 0, 0],
        })
        detail.create_regional_drug_usage_proportion_plots(frame, self.config)
        self.assertEqual(len(self.axes), 2)
        for region in ["asia", "overall"]:
            ax = self.axes[f"{region}/agent_a_usage_proportion.png"]
            np.testing.assert_allclose(ax.lines[0].get_ydata(), [10, np.nan, 0])
            self.assertEqual(ax.lines[0].get_markevery(), [0, 2])
        self.assertIn("1 of 6 regions", ax.get_title())

    def render_rates(self, counts, events):
        self.cache.get_simulation_data.return_value = pd.DataFrame({
            "time_in_years": np.arange(len(counts)) / 365,
            "sample_currently_infected": counts,
            "sample_infection_resolution_death_from_sepsis": events,
        }, index=np.arange(len(counts)) + 8)
        detail.create_death_rate_by_bacteria_plots(self.config, self.cache)

    def test_no_rate_chart_for_absent_exposure_or_compatibility_zeros(self):
        self.render_rates([0, 0], [0, 0])
        self.render_rates([2, 2], [0, 0])
        self.render_rates([np.inf, np.nan], [1, 1])
        self.assertFalse(self.axes)

    def test_missing_final_window_does_not_reuse_previous_rate(self):
        self.render_rates([2] + [0] * 30, [1] + [0] * 30)
        ax = self.axes["death_rate_by_bacteria/death_rate_sample.png"]
        np.testing.assert_allclose(ax.lines[0].get_ydata(), [0.5] * 30 + [np.nan])
        self.assertEqual(ax.texts[0].get_text(), "Final rate: unavailable\nMax rate: 0.500")

    def test_missing_count_cannot_be_summed_as_a_zero(self):
        self.render_rates([2, 2], [1, np.nan])
        ax = self.axes["death_rate_by_bacteria/death_rate_sample.png"]
        np.testing.assert_allclose(ax.lines[0].get_ydata(), [0.5, np.nan])
        self.assertEqual(ax.lines[0].get_markevery(), [0])

    def render_optional_plots(self, counts, values):
        self.cache.get_data.return_value = pd.DataFrame({
            "time_in_years": range(len(counts)),
            "sample_presence_microbiome": counts,
            "sample_microbiome_r_positive_agent_a": values,
            "sample_currently_infected_hospital_count": counts,
            "sample_sum_any_r_hospital_agent_a": values,
            "sample_currently_infected": counts,
            "sample_infected_with_any_r_positive_agent_a": values,
        })
        for render in (
            detail.create_proportion_of_microbiome_presence_with_resistance_by_drug_plots,
            detail.create_mean_any_r_by_drug_for_each_bacteria_hospital_plots,
            detail.create_proportion_of_people_with_any_resistance_by_drug_for_each_bacteria_plots,
        ):
            render(self.config, self.cache)

    def test_missing_optional_table_keeps_valid_series_and_gaps(self):
        self.render_optional_plots([2, 0, 2, np.inf, 2], [0, 0, 1, 1, np.nan])
        self.assertEqual(len(self.axes), 3)
        for ax in self.axes.values():
            self.assertEqual(len(ax.lines), 1)
            np.testing.assert_allclose(ax.lines[0].get_ydata(), [0, np.nan, 0.5, np.nan, np.nan])
            self.assertEqual(ax.lines[0].get_markevery(), [0, 2])
            self.assertFalse(ax.texts)

    @staticmethod
    def overlay_fixture():
        return pd.DataFrame({
            "year": [2020, 2021],
            "sample_agent_a_resistance_rate": [25, 0],
            "hospital_sample_agent_a": [0.25, 0],
            "overlay_provenance_class": "observed_comparison",
            "generated": False,
            "generation_method": "not_generated",
            "source_id": "fixture",
            "source_url_or_doi": "https://example.test/data",
            "reference_year": ["2020", "2021"],
            "uncertainty": "fixture",
            "rationale": "test fixture",
            "last_reviewed": "2026-12-16",
        })

    def test_generated_or_unverified_overlays_never_replace_observations(self):
        fixture = self.overlay_fixture()
        for invalid in (
            fixture.drop(columns="last_reviewed"),
            fixture.assign(generated=True),
            fixture.assign(source_quality="synthetic_fallback"),
        ):
            self.assertIsNone(detail._observations(invalid))
            self.assertEqual(detail.get_empirical_data_for_plot(invalid), (None,) * 4)
        self.config.show_synthetic_fallback_data = True
        self.cache.get_empirical_data.return_value = {"resistance": fixture.drop(columns="source_id")}
        self.render_optional_plots([2, 2], [0, 0])
        self.assertEqual(len(self.axes), 3)
        for ax in self.axes.values():
            self.assertEqual(len(ax.lines), 1)
            np.testing.assert_allclose(ax.lines[0].get_ydata(), [0, 0])

    def test_local_deaths_file_cannot_bypass_the_overlay_loader(self):
        with chdir(self.config.output_dir):
            Path("calibration_deaths_empirical.csv").write_text("year,mean\n2001,1\n")
            with (
                patch.object(detail, "DataCache", return_value=self.cache),
                patch.object(pd, "read_csv") as read_csv,
            ):
                detail.create_population_mortality_by_bacteria_region_plots(pd.DataFrame(), self.config)
            read_csv.assert_not_called()
            self.cache.get_empirical_data.assert_called_once()

    def test_mean_resistance_does_not_compare_with_a_prevalence_target(self):
        frame = pd.DataFrame({
            "time_in_years": [0.0, 1.0],
            "sample_currently_infected": [2, 2],
            "sample_sum_any_r_agent_a": [0.5, 0],
        })
        with (
            self.assertLogs(detail.logger, level="INFO") as logs,
            patch.object(pd, "read_csv") as read_csv,
            patch.object(data_loader, "load_empirical_calibration_data") as load_overlay,
        ):
            detail.create_mean_any_r_by_drug_for_each_bacteria_plots(frame, self.config)
        load_overlay.assert_not_called()
        read_csv.assert_not_called()
        self.assertIn("Prevalence marker omitted", "\n".join(logs.output))
        ax = self.axes["mean_any_r_by_drug_for_each_bacteria/sample_mean_any_r_by_drug.png"]
        self.assertFalse(ax.collections)
        self.assertEqual(len(ax.lines), 1)
        np.testing.assert_allclose(ax.lines[0].get_ydata(), [0.25, 0])

    def test_no_mean_resistance_image_without_an_eligible_series(self):
        frame = pd.DataFrame({
            "time_in_years": [0.0, 1.0],
            "sample_currently_infected": [0, 0],
            "sample_sum_any_r_agent_a": [0, 0],
        })
        detail.create_mean_any_r_by_drug_for_each_bacteria_plots(frame, self.config)
        self.assertFalse(self.axes)

    def test_observed_zero_series_and_valid_overlays_both_render(self):
        self.cache.get_empirical_data.return_value = {"resistance": self.overlay_fixture()}
        self.render_optional_plots([2, 2], [0, 0])
        self.assertEqual(len(self.axes), 3)
        for ax in self.axes.values():
            self.assertEqual(len(ax.lines), 2)
            np.testing.assert_allclose(ax.lines[0].get_ydata(), [0, 0])
            np.testing.assert_allclose(ax.lines[1].get_ydata(), [0.25, 0])
        ax = self.axes["proportion_resistance_by_drug_bacteria/proportion_resistance_sample.png"]
        self.assertIn("agent_a: 0.0%", ax.texts[0].get_text())

    def test_absent_measurements_do_not_create_blank_plots(self):
        self.render_optional_plots([0, 2, np.nan], [0, np.nan, 1])
        self.assertFalse(self.axes)
