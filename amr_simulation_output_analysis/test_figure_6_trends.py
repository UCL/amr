"""Figure 6 and its retained diagnostics keep runs separate and missing counts visible."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import make_paper_tables as paper

SLUGS = paper._F15_KNOWN_BACTERIA_SLUGS
ECOLI, SAUREUS = "escherichia_coli", "staphylococcus_aureus"
MDR_TB = "mdr_mycobacterium_tuberculosis"
ARCHIVED_NAMES = {
    "infection_acquisition_people_count": "newly_infected_count",
    "infection_acquisition_people_with_any_r_count": "newly_infected_with_resistance_count",
    "infection_acquisition_people_with_serious_r_count": "newly_infected_with_serious_resistance_count",
    "infection_acquisition_events_by_bacteria": "new_active_infections_by_bacteria",
}


def archived_name(column):
    column = ARCHIVED_NAMES.get(column, column)
    column = column.replace("_infection_acquisition_events_with_any_r_", "_newly_infected_any_r_")
    return column.replace("_infection_acquisition_events_hospital_", "_newly_infected_hospital_")


def vector(counts):
    return ";".join(str(counts.get(slug, 0)) for slug in SLUGS)


def day(year, counts, **changes):
    """Counts give events, hospital events, hospital any-R and community any-R by bacterium."""
    row = {"run_id": 123456, "policy_option": 0, "time_in_years": year - 1930 + 0.5}
    for slug in SLUGS:
        _, hospital, hospital_r, community_r = counts.get(slug, (0, 0, 0, 0))
        events = f"{slug}_infection_acquisition_events"
        row |= {f"{events}_hospital_{region}": 0 for region in paper._F6_HOSPITAL_REGIONS}
        row |= {
            f"{events}_hospital_asia": hospital,
            f"{events}_with_any_r_hospital": hospital_r,
            f"{events}_with_any_r_community": community_r,
        }
    resistant = sum(count[2] + count[3] for count in counts.values())
    row |= {
        "infection_acquisition_events_by_bacteria": vector({k: v[0] for k, v in counts.items()}),
        "infection_acquisition_people_count": sum(count[0] for count in counts.values()),
        "infection_acquisition_people_with_any_r_count": resistant,
        "infection_acquisition_people_with_serious_r_count": resistant,
    }
    return row | changes


def load_by_bacterium(path):
    return paper._load_bacteria_trend_rows(path, (), paper._f6b_any_r_columns_for_slug, "any-R")


class Figure6TrendTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.addCleanup(plt.close, "all")
        self.root = Path(temporary.name)

    def write(self, folder, rows):
        # Repeats in separate folders can share both the file name and the run ID.
        path = self.root / folder / "simulation_summary_123456.csv"
        path.parent.mkdir()
        pd.DataFrame(rows).to_csv(path, index=False)
        return path

    def saved(self, make_figure, *paths):
        with patch.object(paper, "_save_figure") as save:
            make_figure(list(paths), self.root)
        return save.call_args

    def test_each_run_has_equal_weight(self):
        # The run means are 40% and 44%. Pooling their events would give 48 of 110.
        paths = []
        for folder, counts in (("a", (10, 5, 1, 3)), ("b", (100, 50, 14, 30))):
            counts = {ECOLI: counts, MDR_TB: (10, 10, 10, 0)}
            paths.append(self.write(folder, [day(2024, counts), day(2025, counts)]))
        call = self.saved(paper.make_figure_6b_resistance_trend_by_bacterium, *paths)
        figure, note = call.args[0], call.args[4]
        self.assertEqual(len(figure.axes), 3)
        axes = figure.axes[1]
        line = axes.lines[0]
        self.assertEqual(line.get_label(), "Escherichia coli")
        np.testing.assert_allclose(line.get_ydata(), [42, 42])
        band = axes.collections[0].get_paths()[0].vertices[:, 1]
        # The standard error is 2 and the critical value for two runs is 12.706.
        np.testing.assert_allclose([band.min(), band.max()], [42 - 25.412, 42 + 25.412])
        self.assertIn("across 2 simulation runs", note)
        self.assertEqual(figure.get_suptitle(), "")
        self.assertIsNone(call.kwargs["status"])

    def test_every_active_bacterium_keeps_its_figure_two_group_without_final_year_data(self):
        counts = {slug: (10, 4, 1, 2) for slug in SLUGS}
        early = day(2024, counts)
        del counts[ECOLI]
        path = self.write("all", [early, day(2025, counts)])
        result = self.saved(paper.make_figure_6b_resistance_trend_by_bacterium, path)
        axes = result.args[0].axes
        self.assertEqual([len(ax.lines) for ax in axes], [9, 16, 15])
        key = paper._f2_slugify_bacteria_value
        for ax, (_, _, group) in zip(axes, paper._F2_PAPER_PARTS.values(), strict=True):
            self.assertEqual([key(line.get_label().replace("P. stuartii", "Providencia stuartii"))
                              for line in ax.lines], [key(name) for name in group])
        np.testing.assert_allclose(axes[1].lines[0].get_ydata(), [30, np.nan])
        self.assertNotIn("highest", result.args[4])

    def test_archived_names_and_other_policies_do_not_change_the_baseline(self):
        counts = {ECOLI: (8, 4, 1, 1), SAUREUS: (5, 1, 0, 2)}
        rows = [day(2024, counts), day(2025, counts)]
        current = self.write("current", rows)
        archived = self.write("archived", [{archived_name(k): v for k, v in row.items()} for row in rows])
        mixed = self.write("mixed", [*rows, day(2025, {ECOLI: (8, 4, 4, 4)}, policy_option=1)])
        for load in (paper._load_resistance_series, load_by_bacterium):
            expected, problem = load(current)
            self.assertFalse(problem)
            for path in (archived, mixed):
                with self.subTest(load=load.__name__, folder=path.parent.name):
                    pd.testing.assert_frame_equal(load(path)[0], expected)
        overall = paper._load_resistance_series(current)[0].loc[2025]
        self.assertAlmostEqual(overall["pct_resistant"], 100 * 4 / 13)
        self.assertAlmostEqual(overall["pct_any_resistant_hospital"], 100 * 1 / 5)
        self.assertAlmostEqual(overall["pct_any_resistant_community"], 100 * 3 / 8)

    def test_missing_and_impossible_counts_are_not_zeros(self):
        counts = {ECOLI: (10, 4, 1, 2), SAUREUS: (10, 4, 0, 0)}
        column = f"{ECOLI}_infection_acquisition_events_with_any_r_community"
        for value in (None, -1, 99):
            with self.subTest(value=value):
                path = self.write(f"value {value}", [
                    day(2024, counts), day(2025, counts), day(2025, counts, **{column: value}),
                ])
                rows, problems = load_by_bacterium(path)
                percent = rows.set_index(["bacterium_slug", "year"])["percent"].to_dict()
                self.assertEqual(percent, {(ECOLI, 2024): 30, (SAUREUS, 2024): 0, (SAUREUS, 2025): 0})
                self.assertIn("missing or impossible", problems[0])
                overall, problem = paper._load_resistance_series(path)
                self.assertAlmostEqual(overall.loc[2025, "pct_any_resistant_community"], 100 * 2 / 12)
                self.assertIn("missing or impossible", problem)
                call = self.saved(paper.make_figure_6b_resistance_trend_by_bacterium, path)
                self.assertEqual(call.kwargs["status"], "partial")

    def test_incomplete_columns_make_a_line_unavailable(self):
        counts = {ECOLI: (10, 4, 1, 2), SAUREUS: (10, 4, 1, 1)}
        rows = [day(2024, counts), day(2025, counts)]
        for row in rows:
            del row[f"{ECOLI}_infection_acquisition_events_with_any_r_community"]
        path = self.write("incomplete", rows)
        by_bacterium, problems = load_by_bacterium(path)
        self.assertEqual(set(by_bacterium["bacterium_slug"]), {SAUREUS})
        self.assertIn("without complete any-R", problems[0])
        call = self.saved(paper.make_figure_6_resistance_trend, path)
        labels = [line.get_label() for line in call.args[0].axes[0].lines]
        self.assertEqual(labels, ["Any resistance, all new infections", "Serious-R marker resistance"])
        self.assertEqual(call.kwargs["status"], "partial")

    def test_years_stay_in_order_and_an_unmeasured_year_is_a_gap(self):
        both = {ECOLI: (10, 4, 1, 2), SAUREUS: (10, 4, 1, 1)}
        later = self.write("later", [day(2024, both), day(2025, both)])
        earlier = self.write("earlier", [day(2022, both), day(2023, {SAUREUS: both[SAUREUS]})])
        call = self.saved(paper.make_figure_6b_resistance_trend_by_bacterium, later, earlier)
        first, axes, third = call.args[0].axes
        self.assertEqual(axes.lines[0].get_label(), "Escherichia coli")
        self.assertEqual(first.lines[0].get_label(), "Staphylococcus aureus")
        np.testing.assert_allclose(axes.lines[0].get_ydata(), [30, np.nan, 30, 30])
        # Only one run covers each year, so no year has a confidence interval.
        self.assertEqual(len(axes.collections), 0)
        oldest = self.write("oldest", [day(2020, both)])
        call = self.saved(paper.make_figure_6_resistance_trend, later, earlier, oldest)
        overall = call.args[0].axes[0].lines[0]
        self.assertEqual(list(overall.get_xdata()), list(range(2020, 2026)))
        measured = np.isfinite(overall.get_ydata())
        self.assertEqual(measured.tolist(), [True, False, True, True, True, True])

    def test_serious_r_diagnostic_needs_counts_by_bacterium(self):
        counts = {ECOLI: (10, 4, 1, 2), MDR_TB: (10, 4, 4, 6)}
        rows = [day(2024, counts), day(2025, counts)]
        make_figure = paper.make_figure_6c_serious_r_trend_by_bacterium
        call = self.saved(make_figure, self.write("current", rows))
        self.assertEqual(call.kwargs["status"], "unavailable")
        self.assertIn("does not split that count by bacterium", " ".join(call.args[5]))

        serious = {"infection_acquisition_events_with_serious_r_by_bacteria": vector({ECOLI: 5, MDR_TB: 5})}
        call = self.saved(make_figure, self.write("counted", [row | serious for row in rows]))
        (line,) = call.args[0].axes[0].lines
        self.assertEqual(line.get_label(), "1. Escherichia coli")
        np.testing.assert_allclose(line.get_ydata(), [50, 50])
        self.assertEqual(call.args[0].get_suptitle(), "Old Figure 6C. Serious-R trends by bacterium")
        self.assertIn("Included bacteria", call.kwargs["extra_html"])

    def test_pages_keep_their_published_names_and_titles(self):
        counts = {ECOLI: (10, 4, 1, 2)}
        path = self.write("run", [day(2024, counts), day(2025, counts)])
        pages = {
            "Figure_6__resistance_trends_by_bacterium": "Figure 6. Resistance Trends by Bacterium",
            "Figure_6A_old__resistance_trends": "Old Figure 6A. Overall Resistance Trends",
            "Figure_6C_old__serious_r_trends_by_bacterium": "Old Figure 6C. Serious-R Trends by Bacterium",
        }
        paper.make_figure_6_resistance_trend([path], self.root)
        paper.make_figure_6b_resistance_trend_by_bacterium([path], self.root)
        paper.make_figure_6c_serious_r_trend_by_bacterium([path], self.root)
        folder = self.root / paper.FIGURES_DIRNAME
        self.assertEqual({page.stem for page in folder.glob("*.html")}, set(pages))
        for stem, title in pages.items():
            self.assertIn(f"<title>{title}</title>", (folder / f"{stem}.html").read_text(encoding="utf-8"))
        # The serious-R page has no counts to chart, so it must not leave an image behind.
        for suffix in ("png", "svg"):
            self.assertEqual({image.stem for image in folder.glob(f"*.{suffix}")}, set(list(pages)[:2]))


if __name__ == "__main__":
    unittest.main()
