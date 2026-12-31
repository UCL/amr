"""Optional detail-chart column selection on synthetic and release headers.

Family labels refer to docs/v1_v3_full_field_mapping.tsv. Each chart below
reads an observed family that its own selector entry now loads; the
compatibility-zero (contract-zero) families are never loaded in their place.
"""

import csv
import re
import unittest
from pathlib import Path
from unittest.mock import patch

from amr_simulation_output_analysis import column_selector
from amr_simulation_output_analysis.column_selector import get_required_columns
from amr_simulation_output_analysis.config import PlotConfig
from amr_simulation_output_analysis.plot_provenance import _full_schema
from amr_simulation_output_analysis.plotting.detail_plots import (
    DETAIL_PLOT_REGISTRY,
    enabled_detail_plot_names,
)

# Observed columns each chart reads that were dropped without its own entry.
# Entity names carry '.' and '-' as real organism names do.
DROPPED = {
    "mean_mic_by_drug_for_each_bacteria": (  # S66
        "org_a_sum_mic_agent_x",
        "org_b_spp._sum_mic_agent_y_z",
    ),
    "resistance_mechanism_by_bacteria": (  # S70
        "org_a_infected_with_mech_alpha",
        "non-typhoidal_org_c_infected_with_mech_beta_gamma",
    ),
    "syndrome_distribution_by_bacteria": (  # S83
        "org_a_syndrome_1_infected",
        "org_b_spp._syndrome_10_infected",
    ),
    "distribution_drug_use_by_bacteria": (  # S60
        "org_a_currently_on_drug_agent_x",
        "non-typhoidal_org_c_currently_on_drug_agent_y_z",
    ),
    "age_specific_death_rate_by_region": (  # S91 causes outside calibration
        "north_america_prop_age_0_5_deaths_background",
        "oceania_prop_age_80plus_deaths_drug_toxicity",
    ),
}

# S91 causes that calibration already selects.
CALIBRATION_AGE_DEATHS = (
    "north_america_prop_age_0_5_deaths_sepsis",
    "north_america_prop_age_0_5_deaths_infection_non_sepsis",
)

# Observed families sharing an infix with the families above.
NEIGHBOURS = (
    "org_a_infected_with_test_identified",  # S50
    "org_a_infected_with_test_for_resistance",  # S51
    "org_a_infected_with_any_r_positive_agent_x",  # S63
    "org_a_infected_with_any_r_positive_hospital_agent_x",  # S64
    "org_a_infected_with_any_r_positive_community_agent_x",  # S65
    "org_a_sum_any_r_agent_x",  # S62
    "syndrome_1_infected",  # S81
    "agent_x_currently_on_drug",  # S58
    "north_america_agent_x_currently_on_drug",  # S68
    "north_america_prop_age_0_5",  # S89
)

# Compatibility-zero families next to the charts above.
PLACEHOLDERS = (
    "org_a_presence_microbiome_north_america",  # S33
    "org_a_drug_treatment_day5_events_north_america",  # S49
    "org_a_infection_resolution_death_from_sepsis",  # S75
    "syndrome_1_population_north_america",  # S92
    "org_a_drug_selection_count",  # S95
    "org_a_drug_score_sum_agent_x",  # S96
    "org_b_spp._drug_score_sum_agent_y_z",  # S96
)

CONTEXT = (
    "time_step",
    "policy_option",
    "run_id",
    "total_population",
    "total_currently_infected",
    "org_a_currently_infected",
    "org_b_spp._currently_infected",
    "non-typhoidal_org_c_currently_infected",
    "north_america_population",
    "oceania_population",
)

COLUMNS = (
    CONTEXT
    + CALIBRATION_AGE_DEATHS
    + tuple(column for columns in DROPPED.values() for column in columns)
    + NEIGHBOURS
    + PLACEHOLDERS
)


def select(flags, **kwargs):
    """Select from the synthetic header as the loader does by default."""
    return set(
        get_required_columns(list(COLUMNS), enabled_detail_plots=list(flags), **kwargs)
    )


def profile_flags(profile):
    """Enabled detail flags for a runner profile, as the node CLI builds them."""
    flags = tuple(flag for flag, _, _ in DETAIL_PLOT_REGISTRY)
    config = PlotConfig.for_node(
        Path("simulation_summary_1.csv"),
        Path("plots"),
        {"profile": profile, "detail": [], "grouped": True},
        flags,
    )
    return enabled_detail_plot_names(config)


class DetailColumnSelectionTests(unittest.TestCase):
    def test_combined_patterns_match_individual_families_in_release_order(self):
        columns, placeholders = _full_schema()
        # These calibration groups are added separately from the pattern lists.
        # Use their mapped positions, independently of the selector's regexes.
        mapping = Path(__file__).resolve().parents[1] / "docs/v1_current_v3_full_field_mapping.tsv"
        groups = {"EXTERNAL", "STI", "BJI", "CDI", "BSI", "EPI", "AMU", "ADM", "DX"}
        seen = set()
        calibration = set()
        with mapping.open(encoding="utf-8", newline="") as source:
            for row in csv.DictReader(source, delimiter="\t"):
                group = row["record_id"].partition("_")[0]
                if group not in groups:
                    continue
                seen.add(group)
                for block in range(int(row["blocks"])):
                    start = int(row["first_index"]) + block * int(row["block_stride"])
                    for offset in range(int(row["width"])):
                        calibration.add(columns[start + offset * int(row["step"])])
        self.assertEqual(seen, groups)
        self.assertTrue(calibration.isdisjoint(placeholders))
        required = column_selector.CORE_COLUMNS | calibration
        for profile in ("default", "all"):
            with self.subTest(profile=profile):
                flags = profile_flags(profile)
                expressions = (
                    column_selector.GROUPED_PLOT_PATTERNS + column_selector.CALIBRATION_PATTERNS
                )
                for flag in flags:
                    expressions.extend(column_selector.DETAIL_PLOT_PATTERNS.get(flag, []))
                families = [re.compile(expr) for expr in expressions]
                expected = [
                    name for name in columns
                    if name in required or any(p.match(name) for p in families)
                ]
                actual = get_required_columns(list(columns), enabled_detail_plots=flags)
                self.assertLessEqual(calibration, set(actual))
                self.assertEqual(actual, expected)

    def test_no_optional_families_selects_only_core_names(self):
        self.assertEqual(
            get_required_columns(["time_step", "example"], False, False),
            ["time_step"],
        )

    def test_selector_entries_name_registered_detail_flags(self):
        registered = {flag for flag, _, _ in DETAIL_PLOT_REGISTRY}
        self.assertLessEqual(set(column_selector.DETAIL_PLOT_PATTERNS), registered)

    def test_enabled_chart_loads_the_observed_columns_it_reads(self):
        without_chart = select([])
        for chart, columns in DROPPED.items():
            with self.subTest(chart=chart):
                self.assertTrue(without_chart.isdisjoint(columns))
                self.assertLessEqual(set(columns), select([chart]))

    def test_age_specific_chart_has_all_four_causes_without_regional_chart(self):
        selected = select(["age_specific_death_rate_by_region"])
        self.assertLessEqual(
            set(DROPPED["age_specific_death_rate_by_region"] + CALIBRATION_AGE_DEATHS),
            selected,
        )

    def test_chart_entries_add_no_neighbour_or_placeholder_family(self):
        for chart in DROPPED:
            with self.subTest(chart=chart):
                selected = select(
                    [chart], include_grouped_plots=False, include_calibration=False
                )
                self.assertTrue(selected.isdisjoint(NEIGHBOURS))
                self.assertTrue(selected.isdisjoint(PLACEHOLDERS))

    def test_observed_mic_sums_accompany_every_loaded_score_placeholder(self):
        mean_mic = select(["mean_mic_by_drug_for_each_bacteria"])
        self.assertFalse({c for c in mean_mic if "_drug_score_sum_" in c})
        selected = select(profile_flags("all"))
        counterparts = {
            column.replace("_drug_score_sum_", "_sum_mic_")
            for column in selected
            if "_drug_score_sum_" in column
        }
        self.assertTrue(counterparts)
        self.assertLessEqual(counterparts, selected)

    def test_default_profile_selection_is_unchanged(self):
        flags = profile_flags("default")
        self.assertTrue(set(DROPPED).isdisjoint(flags))
        selected = select(flags)
        with patch.dict(
            column_selector.DETAIL_PLOT_PATTERNS, {chart: [] for chart in DROPPED}
        ):
            self.assertEqual(select(flags), selected)
        # The default regional death chart already loads every *_deaths_* column.
        outside_default = {
            column
            for chart, columns in DROPPED.items()
            if chart != "age_specific_death_rate_by_region"
            for column in columns
        }
        self.assertTrue(selected.isdisjoint(outside_default))

    def test_all_profile_loads_each_observed_family(self):
        selected = select(profile_flags("all"))
        for chart, columns in DROPPED.items():
            with self.subTest(chart=chart):
                self.assertLessEqual(set(columns), selected)


if __name__ == "__main__":
    unittest.main()
