"""Checks for the Figure 12 mechanism percentages and Figure 13 infection incidence."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from xml.etree import ElementTree

import numpy as np
import pandas as pd

from . import make_paper_tables as paper
from . import plot_provenance

ACTIVE = "active_infection_days_by_bacteria"
ACQUIRED = "infection_acquisition_events_by_bacteria"
KPC = "escherichia_coli_infected_with_enzyme_kpc"
BACTERIA = ["escherichia_coli", "listeria_monocytogenes", "shigella_spp."]
MECHANISMS = [item for item in paper._SF4_EXACT_MECHANISMS if item["slug"] in ("enzyme_kpc", "enzyme_cat")]


def svg_text(path):
    return " ".join(ElementTree.parse(path).getroot().itertext())


class Figure12Tests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.files = 0

    def use_small_axes(self):
        for name, value in (("_F15_KNOWN_BACTERIA_SLUGS", BACTERIA), ("_SF4_EXACT_MECHANISMS", MECHANISMS)):
            override = patch.object(paper, name, value)
            override.start()
            self.addCleanup(override.stop)

    def frame(self, kpc=5):
        """A complete run with a measured zero for CAT and no active Listeria."""
        frame = pd.DataFrame({"time_step": list(paper._SF4_DAYS)})
        frame = frame.assign(policy_option=0, run_id=7, **{ACTIVE: "10;0;4", ACQUIRED: "1;0;1"})
        for slug in BACTERIA:
            for item in MECHANISMS:
                frame[f"{slug}_infected_with_{item['slug']}"] = 0
        return frame.assign(**{KPC: kpc})

    def csv(self, frame):
        # Column names are cached by path, so every fixture needs its own file.
        self.files += 1
        path = self.root / f"simulation_summary_{self.files:06d}.csv"
        frame.to_csv(path, index=False)
        return path

    def test_every_input_is_measured_by_the_model(self):
        names, unmeasured = plot_provenance._full_schema()
        required = {"time_step", ACTIVE, ACQUIRED, *paper._sf4_exact_required_columns()}
        self.assertEqual(len(required), 3 + 42 * 46)
        self.assertLessEqual(required, set(names))
        self.assertFalse(required & unmeasured)
        self.assertIn("infection_days_with_any_resistance_mechanism_by_bacteria", unmeasured)
        variants = {item["variant"] for item in paper._SF4_EXACT_MECHANISMS}
        self.assertEqual(variants, set(paper._sf4_family_lookup()))

    def test_medians_use_run_percentages_and_keep_zero_apart_from_undefined(self):
        self.use_small_axes()
        paths = [self.csv(self.frame(kpc)) for kpc in (5, 1, 2)]
        summary = paper._sf4_summarise([paper._sf4_run_totals(path) for path in paths])
        self.assertEqual(
            summary["bacterium"].tolist(),
            ["Escherichia coli", "Shigella spp.", "Listeria monocytogenes"],
        )
        self.assertEqual(summary["active_infection_days"].tolist(), [14_600, 5_840, 0])
        self.assertEqual(summary["acquisitions"].tolist(), [1_460, 1_460, 0])
        self.assertEqual(summary["n_runs"].tolist(), [3, 3, 0])
        np.testing.assert_allclose(summary["enzyme_kpc_percent"], [20.0, 0.0, np.nan])
        self.assertEqual(paper._sf4_format_percent(0.0), "0.0")
        self.assertEqual(paper._sf4_format_percent(0.0001), "&lt;0.001")

    def test_missing_invalid_or_inconsistent_days_reject_the_run(self):
        self.use_small_axes()

        def first(column, value):
            return lambda frame: frame.assign(**{column: [value, *frame[column][1:]]})

        cases = {
            "absent day": lambda frame: frame.iloc[1:],
            "repeated day": lambda frame: pd.concat([frame, frame.iloc[:1]]),
            "other policy": lambda frame: frame.assign(policy_option=1),
            "mixed runs": first("run_id", 8),
            "missing column": lambda frame: frame.drop(columns=KPC),
            "blank count": first(KPC, ""),
            "fraction": first(KPC, "0.5"),
            "negative count": first(KPC, -1),
            "overflow": first(KPC, 2**64),
            "inexact total": first(ACTIVE, "999999999999999;0;4"),
            "short vector": first(ACTIVE, "10;0"),
            "blank vector": first(ACTIVE, ""),
            "more than active": lambda frame: frame.assign(**{KPC: 11}),
        }
        paper._sf4_run_totals(self.csv(self.frame()))
        for name, change in cases.items():
            with self.subTest(case=name), self.assertRaises((ValueError, OverflowError)):
                paper._sf4_run_totals(self.csv(change(self.frame())))

    def test_page_reports_unusable_runs(self):
        self.use_small_axes()
        good, short = self.csv(self.frame()), self.csv(self.frame().iloc[1:])
        for status, paths in (("partial", [good, short]), ("unavailable", [short])):
            with self.subTest(status=status), paper.matplotlib.rc_context({"svg.fonttype": "none"}):
                out = self.root / status
                paper.make_figure_12_resistance_mechanisms_by_bacterium(
                    paths, out, agg={"n_runs": 2, "meta": {}},
                )
                stem = out / "Figures" / "Figure_12__modelled_resistance_mechanisms_by_bacterium"
                page = stem.with_suffix(".html").read_text(encoding="utf-8")
                self.assertIn(f'content="{status}"', page)
                self.assertIn(f"{short.name}: expected one baseline observation", page)
                self.assertEqual(stem.with_suffix(".png").is_file(), status == "partial")
                if status == "partial":
                    self.assertNotIn("Runs included", page)
                    self.assertIn("undefined, not zero", page)
                    labels = svg_text(stem.with_suffix(".svg"))
                    for label in (
                        "Resistance mechanism",
                        "Listeria monocytogenes (no active infections)",
                        "No active infection-days (undefined, not zero)",
                    ):
                        self.assertIn(label, labels)
                else:
                    self.assertIn("&lt;bacterium&gt;_infected_with_", page)

    def test_colour_bar_marks_the_cap_only_when_cells_exceed_it(self):
        self.use_small_axes()
        for shigella, cap in ((0, []), (2, ["≥48.0%"])):
            frame = self.frame(kpc=1).assign(**{"shigella_spp._infected_with_enzyme_kpc": shigella})
            with self.subTest(cap=cap), patch.object(paper, "_save_figure") as save:
                paper.make_figure_12_resistance_mechanisms_by_bacterium([self.csv(frame)], self.root)
                fig, notes = save.call_args.args[0], " ".join(save.call_args.args[5])
                self.addCleanup(paper.plt.close, fig)
                labels = [label.get_text() for label in fig.axes[1].get_yticklabels()]
                self.assertEqual([label for label in labels if "≥" in label], cap)
                self.assertEqual("capped at 48.0%" in notes, bool(cap))


class Figure13Tests(unittest.TestCase):
    def summary(self, values, **meta):
        return {
            "meta": {"target_year": "2025", "window_duration": "4.00 simulated years", **meta},
            "bacteria_infections": pd.DataFrame({
                "Bacteria": ["listeria monocytogenes *", "escherichia coli", "shigella spp."],
                "Infection target (%)": [0.0003, 5.0, 5.0],
                "Infection simulation (%)": values,
            }),
        }

    def draw(self, agg, runs=None):
        """Return the plotted medians, axes, footnotes and page options."""
        with patch.object(paper, "_save_figure") as save:
            paper.make_figure_13_active_infection_incidence(agg, Path("unused"), runs=runs)
        fig, notes, options = save.call_args.args[0], save.call_args.args[5], save.call_args.kwargs
        if fig is None:
            return {}, None, " ".join(notes), options
        self.addCleanup(paper.plt.close, fig)
        axis = fig.axes[0]
        names = [label.get_text() for label in axis.get_yticklabels()]
        points = dict(zip(names, axis.containers[0][0].get_xdata(), strict=True))
        return points, axis, " ".join(notes), options

    def test_runs_keep_small_values_that_the_combined_table_rounds_to_zero(self):
        runs = [self.summary([0.0031, 5.0, 0.0]), self.summary([0.0035, 9.0, 0.0])]
        agg = paper.aggregate(runs)
        points, axis, notes, options = self.draw(agg, runs)
        self.assertEqual(list(points), ["escherichia coli", "listeria monocytogenes", "shigella spp."])
        np.testing.assert_allclose(list(points.values()), [7.0, 0.0033, 0.0])
        self.assertGreater(axis.get_xlim()[1], 8.8)  # The upper whisker stays inside the axis.
        self.assertIn("medians across 2 simulation runs", notes)
        self.assertIn("less than 0.00005", notes)
        self.assertIsNone(options["status"])
        self.assertEqual(paper._sf7_format_interval(0.000005, 0.0001), "&lt;0.0001-0.0001")

        points, _, notes, _ = self.draw(agg)
        self.assertEqual(points["listeria monocytogenes"], 0.0)
        self.assertIn("can be a small positive incidence", notes)

    def test_zero_label_does_not_overlap_a_positive_tick(self):
        run = self.summary([0.0009, 6.4, 1.2])
        _, axis, notes, _ = self.draw(paper.aggregate([run]), [run])
        axis.figure.canvas.draw()
        labels = axis.get_xticklabels()
        self.assertEqual([label.get_text() for label in labels], ["0", "0.001", "0.01", "0.1", "1"])
        boxes = [label.get_window_extent() for label in labels]
        for left, right in zip(boxes, boxes[1:]):
            self.assertLess(left.x1, right.x0)
        self.assertEqual(len(axis.xaxis.get_minorticklocs()), 0)
        for text in (axis.get_xlabel(), notes):
            self.assertIn("linear from 0 to 0.0009 and logarithmic above", text)

    def test_missing_and_invalid_values_are_not_plotted_as_zero(self):
        runs = [self.summary([np.nan, 5.0, -1.0]), self.summary([np.nan, 7.0, 2.0])]
        points, _, notes, options = self.draw(paper.aggregate(runs), runs)
        self.assertEqual(points, {"escherichia coli": 6.0, "shigella spp.": 2.0})
        self.assertIn("no usable value was reported: listeria monocytogenes.", notes)
        self.assertEqual(options["status"], "partial")
        # A bacterium missing from every run also leaves the page incomplete.
        absent = [self.summary([np.nan, 5.0, 2.0])]
        self.assertEqual(self.draw(paper.aggregate(absent), absent)[3]["status"], "partial")

    def test_other_reporting_windows_are_excluded_and_named(self):
        full = self.summary([0.1, 5.0, 2.0])
        short = self.summary([0.9, 9.0, 9.0], window_duration="3.11 simulated years", source_file="x/short.txt")
        agg = paper.aggregate([full, short])
        points, _, notes, options = self.draw(agg, [full, short])
        self.assertEqual(points["escherichia coli"], 5.0)
        self.assertIn("short.txt: the summary does not cover", notes)
        self.assertEqual((options["status"], options["agg"]), ("partial", None))
        self.assertEqual(self.draw(agg, [short])[3]["status"], "unavailable")

    def test_page_keeps_the_published_name_and_labels_without_targets(self):
        run = self.summary([0.0031, 5.0, 2.0])
        with TemporaryDirectory() as directory, paper.matplotlib.rc_context({"svg.fonttype": "none"}):
            paper.make_figure_13_active_infection_incidence(paper.aggregate([run]), Path(directory), runs=[run])
            stem = Path(directory) / "Figures" / "Figure_13__active_infection_incidence_by_bacterium"
            page = stem.with_suffix(".html").read_text(encoding="utf-8")
            labels = svg_text(stem.with_suffix(".svg"))
        self.assertIn("Figure 13. Modelled annual infection incidence by bacterium, 2022–2025", page)
        self.assertIn("Annual infection acquisitions per 100 population", labels)
        self.assertIn("0.0031", page)
        self.assertNotIn("monocytogenes *", page + labels)
        self.assertNotIn("Infection target", page)


if __name__ == "__main__":
    unittest.main()
