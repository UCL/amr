"""Figure 2 compares the infection-resistance percentages in the V3 summaries."""

import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np
import pandas as pd

from . import make_paper_tables as paper


def row(drug, sim, target, cls="Tetracyclines (J01A)", days=100):
    return {
        "Bacteria": "Treponema pallidum", "Class": cls, "Drug": drug,
        "Inf sim (%)": sim, "Inf target (%)": target, "Inf days": days, "Flags": "",
    }


def run(*rows):
    # Independent repeat snapshots can carry the same numeric ID.
    return {"meta": {"run_id": 7}, "resistance_benchmarks": pd.DataFrame(rows)}


def bar_labels(svg):
    # The confidence interval note includes "100%" even when a zero label is missing.
    texts = ET.fromstring(svg).iter("{http://www.w3.org/2000/svg}text")
    labels = ("".join(node.itertext()).strip() for node in texts)
    return [label for label in labels if label in {"0%", "N/A"}]


class Figure2ComparisonTests(unittest.TestCase):
    def test_equal_weight_per_run_after_matching_the_drugs(self):
        path = paper.REPO_ROOT / "data/v3/resistance_prevalence_values.csv"
        wide = pd.read_csv(path, index_col="Bacteria", na_values=["."])
        drugs = ["tetracycline", "doxycycline", "minocycline", "tigecycline"]
        # The wide input stores proportions. The parsed summary carries percentages.
        a, b, c, missing = wide.loc["Treponema pallidum", drugs].astype(float) * 100
        self.assertEqual((a, b, c), (8, 6, 5))
        self.assertTrue(pd.isna(missing))
        runs = [
            run(row(drugs[0], 10, a), row(drugs[3], 90, missing), row(drugs[2], None, c)),
            run(row(drugs[1], 50, b), row(drugs[2], 10, c), row(drugs[0], 60, a)),
            run(row(drugs[0], 20, a), row(drugs[1], 20, b)),
            run(row(drugs[3], 90, missing)),
        ]
        before = runs[0]["resistance_benchmarks"].copy()
        # Paired simulation means are 10, 40, 20 and benchmark means are 8, 19/3, 7.
        mean = paper._f2_class_comparisons(runs, "mean_ci").iloc[0]
        self.assertEqual(mean.n_runs, 3)
        self.assertEqual(mean.paired_drugs, "doxycycline, minocycline, tetracycline")
        self.assertAlmostEqual(mean.sim, 70 / 3)
        self.assertAlmostEqual(mean.target, 64 / 9)
        self.assertEqual(mean.lo, 0)
        self.assertAlmostEqual(mean.hi, 70 / 3 + 4.303 * np.sqrt(700 / 9))
        self.assertEqual(mean.simulation_runs, 4)
        self.assertEqual(mean.simulation_only, 50)
        median = paper._f2_class_comparisons(runs, "median_range").iloc[0]
        self.assertEqual(median.n_runs, 3)
        self.assertEqual(median.target, 7)
        np.testing.assert_allclose([median.sim, median.lo, median.hi], [20, 11, 38])
        self.assertEqual(median.simulation_only, 45)
        pd.testing.assert_frame_equal(before, runs[0]["resistance_benchmarks"])

    def test_invalid_percentages_and_absent_denominators_do_not_form_pairs(self):
        for value in (None, "-", "missing 20", np.inf, -1, 101):
            with self.subTest(value=value):
                source = run(
                    row("a", 0, "0%"), row("b", value, 80), row("c", 60, value),
                    row("d", 10, 70, days=0), row("e", 80, 30) | {"Flags": "negligible potency"},
                )
                result = paper._f2_class_comparisons([source], "mean_ci").iloc[0]
                self.assertEqual(result.paired_drugs, "a")
                self.assertEqual((result.sim, result.target), (0, 0))
                self.assertEqual(result.simulation_only, 30)

    def test_duplicate_drug_would_change_its_weight(self):
        source = run(row("a", 20, 40), row("a", 60, 40))
        with self.assertRaisesRegex(ValueError, "one row per bacterium and drug"):
            paper._f2_class_comparisons([source], "mean_ci")

    def test_report_distinguishes_a_zero_benchmark_from_an_unpaired_class(self):
        source = run(row("a", 3, 0), row("b", 45, None, "Other"), row("c", None, 80, "Other"))
        with TemporaryDirectory() as tmp, matplotlib.rc_context({"svg.fonttype": "none"}):
            paper.make_figure_2_calibration_resistance_fit(
                {"n_runs": 1}, Path(tmp), runs=[source], summary_mode="mean_ci",
            )
            folder = Path(tmp) / paper.FIGURES_DIRNAME
            svg = next(folder.glob("Figure_2__*.svg")).read_text(encoding="utf-8")
            html = next(folder.glob("Figure_2__*.html")).read_text(encoding="utf-8")
            data = pd.read_csv(next(folder.glob("*__class_comparison.csv"))).set_index("Class")
        self.assertCountEqual(bar_labels(svg), ["0%", "N/A"])
        self.assertIn("same eligible drugs", html)
        self.assertIn("Calibration benchmark", svg)
        self.assertNotIn("surveillance", html.lower() + svg.lower())
        self.assertEqual(data.loc["Other", "n_runs"], 0)
        self.assertTrue(data.loc["Other", ["sim", "target"]].isna().all())
        self.assertEqual(data.loc["Other", "simulation_only"], 45)
        self.assertEqual(data.loc["Tetracyclines (J01A)", "target"], 0)

    def test_simulation_only_zero_is_partial_and_retains_its_chart(self):
        with TemporaryDirectory() as tmp, matplotlib.rc_context({"svg.fonttype": "none"}):
            paper.make_figure_2_calibration_resistance_fit(run(row("a", 0, None)), Path(tmp))
            folder = Path(tmp) / paper.FIGURES_DIRNAME
            html = next(folder.glob("Figure_2__*.html")).read_text(encoding="utf-8")
            self.assertIn('content="partial"', html)
            svg = next(folder.glob("Figure_2__*.svg")).read_text(encoding="utf-8")
            self.assertCountEqual(bar_labels(svg), ["0%", "N/A"])

    def test_aggregate_alone_cannot_reconstruct_paired_run_means(self):
        aggregate = run(row("a", "40 (20-60)", 40)) | {"n_runs": 3}
        with TemporaryDirectory() as tmp:
            paper.make_figure_2_calibration_resistance_fit(aggregate, Path(tmp), summary_mode="median_range")
            folder = Path(tmp) / paper.FIGURES_DIRNAME
            html = next(folder.glob("Figure_2__*.html")).read_text(encoding="utf-8")
            self.assertIn('name="amr-report-status" content="unavailable"', html)
            self.assertFalse(list(folder.glob("*__class_comparison.csv")))
