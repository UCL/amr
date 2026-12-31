"""Figure 2 compares the infection-resistance percentages in the summaries."""

import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import matplotlib
import numpy as np
import pandas as pd

from . import make_paper_tables as paper
from .report_inputs import DATA_DIR

STEMS = {
    "2i": "Figure_2i__calibration_resistance_gram_positive",
    "2ii": "Figure_2ii__calibration_resistance_enteric_gram_negative",
    "2iii": "Figure_2iii__calibration_resistance_other_bacteria",
}


def row(drug, sim, target, cls="Tetracyclines (J01A)", days=100, bacterium="Treponema pallidum"):
    return {
        "Bacteria": bacterium, "Class": cls, "Drug": drug,
        "Inf sim (%)": sim, "Inf target (%)": target, "Inf days": days, "Flags": "",
    }


def run(*rows):
    # Independent repeat snapshots can carry the same numeric ID.
    return {"meta": {"run_id": 7}, "resistance_benchmarks": pd.DataFrame(rows)}


def svg_texts(svg):
    texts = ET.fromstring(svg).iter("{http://www.w3.org/2000/svg}text")
    return ["".join(node.itertext()).strip() for node in texts]


def bar_labels(svg):
    # The caption names the labels even when they are missing from the bars.
    return [label for label in svg_texts(svg) if label in {"0%", "0.00%", "N/A"}]


class Figure2ComparisonTests(unittest.TestCase):
    def test_ordered_run_means_stay_with_their_own_class_and_organism(self):
        runs = [
            run(row("z", 0.1, 20, "Mixed"), row("a", 0.2, 40, "Mixed"),
                row("u", None, 5, "Target"), row("v", 87, None, "Only"),
                row("z", 3, 5, "Mixed") | {"Bacteria": "A"},
                row("missing", None, None, "Empty")),
            run(row("a", 0.7, 60, "Mixed"), row("b", 90, None, "Mixed")),
        ]
        organism = "Treponema pallidum"
        for mode in ("mean_ci", "median_range"):
            result = paper._f2_class_comparisons(runs, mode).set_index(["Bacteria", "Class"])
            self.assertEqual(list(result.index), [
                ("A", "Mixed"), (organism, "Mixed"), (organism, "Only"), (organism, "Target"),
            ])
            mixed = result.loc[(organism, "Mixed")]
            self.assertEqual((mixed.n_runs, mixed.paired_drugs, mixed.target), (2, "a, z", 45))
            self.assertEqual(mixed.sim.hex(), (((0.1 + 0.2) / 2 + 0.7) / 2).hex())
            self.assertEqual(result.loc[("A", "Mixed"), "sim"], 3)
            self.assertEqual(result.loc[(organism, "Only"), "simulation_only"], 87)
            self.assertEqual(result.loc[(organism, "Target"), "simulation_runs"], 0)
        unpaired = paper._f2_class_comparisons([run(row("a", None, 20))], "mean_ci")
        self.assertEqual(unpaired.iloc[0].paired_drugs, "")

    def test_s2_intervals_match_independent_reductions_including_signed_zero(self):
        for values in (["-"], [-0.0], [0.0], ["0.1%", None], [0.3, "0.1%", np.inf, 0.2]):
            series = pd.Series(values)
            finite = paper._st2_numeric_values(series)
            expected = [paper._st2_median(series)] + [
                float(np.nanpercentile(finite, q)) if len(finite) else np.nan for q in (5, 95)
            ]
            raw, _, _ = paper._st2_rows_from_runs([run(row("a", value, 40)) for value in values])
            actual = paper._st2_summarise_rows(raw).iloc[0]
            self.assertEqual([actual["inf_sim_" + k].hex() for k in ("median", "p5", "p95")],
                             [x.hex() for x in expected])

    def test_equal_weight_per_run_after_matching_the_drugs(self):
        # Use distinct synthetic references to expose weighting errors.
        drugs = ["tetracycline", "doxycycline", "minocycline", "tigecycline"]
        a, b, c, missing = 8, 6, 5, np.nan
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

    def test_interleaved_cells_keep_their_own_drugs_and_run_counts(self):
        runs = [
            run(row("a", None, 20, "A", bacterium="Beta"),
                row("b", 50, 100, "A", bacterium="Alpha"),
                row("d", 0, None, "B", bacterium="Alpha"),
                row("a", 0, 0, "A", bacterium="Alpha"),
                row("c", 100, None, "A", bacterium="Alpha")),
            run(row("d", None, 100, "B", bacterium="Alpha"),
                row("b", 75, 20, "A", bacterium="Alpha"),
                row("c", None, None, "B", bacterium="Beta")),
        ]
        for mode in ("mean_ci", "median_range"):
            with self.subTest(mode=mode):
                result = paper._f2_class_comparisons(runs, mode)
                self.assertEqual(list(zip(result.Bacteria, result.Class)),
                                 [("Alpha", "A"), ("Alpha", "B"), ("Beta", "A")])
                self.assertEqual(result.paired_drugs.tolist(), ["a, b", "", ""])
                self.assertEqual(result.n_runs.tolist(), [2, 0, 0])
                self.assertEqual(result.simulation_runs.tolist(), [2, 1, 0])
                np.testing.assert_equal(result.sim.to_numpy(), [50, np.nan, np.nan])
                np.testing.assert_equal(result.target.to_numpy(), [35, np.nan, np.nan])
                np.testing.assert_equal(result.simulation_only.to_numpy(), [62.5, 0, np.nan])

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

    def test_excluding_only_the_average_does_not_remove_an_infection_comparison(self):
        source = run(
            row("a", 10, 0) | {"Flags": "average target excluded"},
            row("b", 90, 80) | {"Flags": "infection target excluded"},
        )
        result = paper._f2_class_comparisons([source], "mean_ci").iloc[0]
        self.assertEqual((result.paired_drugs, result.sim, result.target), ("a", 10, 0))

    def test_topical_retapamulin_excluded_even_if_a_summary_contains_it(self):
        observed = run(
            row("retapamulin", 80, 60, "Pleuromutilins", bacterium="Staphylococcus aureus"),
            row("fusidic_a", 10, 20, "Fusidic acid (J01XC)", bacterium="Staphylococcus aureus"),
        )
        result = paper._f2_class_comparisons([observed], "mean_ci")
        self.assertEqual(result["Class"].tolist(), ["Fusidic acid (J01XC)"])

    def test_every_eligible_bacterium_is_listed_in_one_part(self):
        path = paper.REPO_ROOT / DATA_DIR / "resistance_targets_v2.csv"
        eligible = [
            name for name in pd.read_csv(path)["bacteria"].unique()
            if paper._f2_slugify_bacteria_value(name) not in paper._F2_EXCLUDED_BACTERIA_SLUGS
        ]
        members, unlisted = paper._f2_part_organisms(eligible)
        self.assertEqual({part: len(names) for part, names in members.items()},
                         {"2i": 9, "2ii": 16, "2iii": 15})
        self.assertEqual(unlisted, [])
        self.assertCountEqual([name for names in members.values() for name in names], eligible)

    def test_unlisted_bacteria_join_the_last_part_and_known_aliases_do_not(self):
        members, unlisted = paper._f2_part_organisms(["Zeta example", "P stuartii", "Alpha example"])
        self.assertIn("P stuartii", members["2ii"])
        self.assertNotIn("Providencia stuartii", members["2ii"])
        self.assertEqual(unlisted, ["Alpha example", "Zeta example"])
        self.assertEqual(members["2iii"][-2:], unlisted)

    def test_parts_split_one_comparison_without_loss_or_overlap(self):
        source = run(
            row("a", 20, 40, bacterium="Staphylococcus aureus"),
            row("b", 10, 0, "Other", bacterium="Staphylococcus aureus"),
            row("a", 20, 40, bacterium="Escherichia coli"),
            row("a", 20, 40),
            row("a", 20, 40, bacterium="Unlisted bacterium"),
            row("a", 20, 40, bacterium="MDR Mycobacterium tuberculosis"),
        )
        with TemporaryDirectory() as tmp, matplotlib.rc_context({"svg.fonttype": "none"}):
            # The single-figure name must save the parts and no combined chart.
            paper.make_figure_2_calibration_resistance_fit(source, Path(tmp), summary_mode="mean_ci")
            folder = Path(tmp) / paper.FIGURES_DIRNAME
            self.assertCountEqual(
                [path.name for path in folder.iterdir()],
                [stem + suffix for stem in STEMS.values()
                 for suffix in (".html", ".png", ".svg", "_comparisons.csv")],
            )
            tables = [pd.read_csv(folder / f"{stem}_comparisons.csv") for stem in STEMS.values()]
            pages = [(folder / f"{stem}.html").read_text(encoding="utf-8") for stem in STEMS.values()]
            texts = svg_texts((folder / f"{STEMS['2i']}.svg").read_text(encoding="utf-8"))
        self.assertEqual(
            [table["Bacteria"].unique().tolist() for table in tables],
            [["Staphylococcus aureus"], ["Escherichia coli"], ["Treponema pallidum", "Unlisted bacterium"]],
        )
        pd.testing.assert_frame_equal(
            pd.concat(tables).sort_values(["Bacteria", "Class"], ignore_index=True),
            paper._f2_class_comparisons([source], "mean_ci"),
            check_dtype=False,
        )
        self.assertEqual(["Unlisted bacterium" in page for page in pages], [False, False, True])
        for stem, page in zip(STEMS.values(), pages):
            self.assertIn(f"href='{stem}_comparisons.csv'", page)
        # Bacteria without data keep their panels and are named on the page.
        listed = paper._F2_PAPER_PARTS["2i"][2]
        self.assertEqual([text for text in texts if text in listed], list(listed))
        self.assertEqual(texts.count("No data"), 8)
        self.assertIn('content="partial"', pages[0])
        self.assertIn("No resistance data were available for Streptococcus pneumoniae, ", pages[0])

    def test_part_without_measurements_has_a_page_but_no_chart_or_table(self):
        source = run(row("a", 20, 40), row("a", None, 40, bacterium="Staphylococcus aureus"))
        with TemporaryDirectory() as tmp:
            folder = Path(tmp) / paper.FIGURES_DIRNAME
            for part, status in (("2i", "no-values"), ("2ii", "unavailable")):
                with self.subTest(part=part):
                    paper.make_figure_2_paper_parts(source, Path(tmp), part=part)
                    html = (folder / f"{STEMS[part]}.html").read_text(encoding="utf-8")
                    self.assertIn(f'name="amr-report-status" content="{status}"', html)
            self.assertCountEqual(
                [path.name for path in folder.iterdir()], [f"{STEMS[part]}.html" for part in ("2i", "2ii")],
            )

    def test_unknown_part_is_rejected_before_writing(self):
        with TemporaryDirectory() as tmp:
            for part in ("", "2", "2A", "2iv"):
                with self.subTest(part=part), self.assertRaisesRegex(ValueError, "2i, 2ii, 2iii"):
                    paper.make_figure_2_paper_parts({}, Path(tmp), part=part)
            self.assertFalse(list(Path(tmp).iterdir()))

    def test_shared_panel_keeps_its_notes_and_the_bar_scale_of_the_whole_table(self):
        source = run(
            *(row(drug, 20, 40, f"Class {drug}") for drug in "abc"),
            row("a", 20, 40, bacterium="Escherichia coli"),
        )
        summary = paper._f2_class_comparisons([source], "mean_ci")
        options = {
            "stem": "example", "title": "Example", "description": "Mean of <5 runs.",
            "organisms": ["Escherichia coli"], "notes": ["Supplied note."],
        }
        with TemporaryDirectory() as tmp, matplotlib.rc_context({"svg.fonttype": "none"}):
            page = Path(tmp) / paper.FIGURES_DIRNAME / "example.html"
            paper._render_resistance_panel(summary, Path(tmp), **options)
            html = page.read_text(encoding="utf-8")
            self.assertIn("<li>Supplied note.</li>", html)
            self.assertIn("<li>Mean of &lt;5 runs.</li>", html)
            self.assertNotIn("amr-report-status", html)
            # The image has no title, so it must carry the description itself.
            texts = svg_texts(page.with_suffix(".svg").read_text(encoding="utf-8"))
            self.assertTrue(any(text.startswith("Mean of <5 runs.") for text in texts))

            with patch.object(paper, "_save_figure") as save:
                paper._render_resistance_panel(summary, Path(tmp), **options)
            fig = save.call_args.args[0]
            self.addCleanup(paper.plt.close, fig)
            # This bacterium has one class. The longest list in the table has three.
            np.testing.assert_allclose(fig.axes[0].get_xlim(), (-0.7, 2.7))

            paper._render_resistance_panel(pd.DataFrame(), Path(tmp), **options)
            html = page.read_text(encoding="utf-8")
            self.assertIn('content="unavailable"', html)
            self.assertIn("<li>Supplied note.</li>", html)

    def test_report_distinguishes_a_zero_benchmark_from_an_unpaired_class(self):
        source = run(row("a", 3, 0), row("b", 45, None, "Other"), row("c", None, 80, "Other"))
        with TemporaryDirectory() as tmp, matplotlib.rc_context({"svg.fonttype": "none"}):
            paper.make_figure_2_paper_parts(
                {"n_runs": 1}, Path(tmp), runs=[source], summary_mode="mean_ci", part="2iii",
            )
            folder = Path(tmp) / paper.FIGURES_DIRNAME
            svg = (folder / f"{STEMS['2iii']}.svg").read_text(encoding="utf-8")
            html = (folder / f"{STEMS['2iii']}.html").read_text(encoding="utf-8")
            data = pd.read_csv(folder / f"{STEMS['2iii']}_comparisons.csv").set_index("Class")
        self.assertCountEqual(bar_labels(svg), ["0.00%", "N/A"])
        self.assertIn("same eligible drugs", html)
        self.assertIn("Review-informed estimate", svg)
        self.assertNotIn("surveillance", html.lower() + svg.lower())
        self.assertEqual(data.loc["Other", "n_runs"], 0)
        self.assertTrue(data.loc["Other", ["sim", "target"]].isna().all())
        self.assertEqual(data.loc["Other", "simulation_only"], 45)
        self.assertEqual(data.loc["Tetracyclines (J01A)", "target"], 0)

    def test_simulation_only_zero_is_partial_and_retains_its_chart(self):
        summary = paper._f2_class_comparisons([run(row("a", 0, None))], "mean_ci")
        with TemporaryDirectory() as tmp, matplotlib.rc_context({"svg.fonttype": "none"}):
            # List only this bacterium, so nothing else can make the page partial.
            paper._render_resistance_panel(
                summary, Path(tmp), stem="example", title="Example", description="Mean.",
                organisms=["Treponema pallidum"],
            )
            folder = Path(tmp) / paper.FIGURES_DIRNAME
            self.assertIn('content="partial"', (folder / "example.html").read_text(encoding="utf-8"))
            svg = (folder / "example.svg").read_text(encoding="utf-8")
            self.assertCountEqual(bar_labels(svg), ["0.00%", "N/A"])

    def chart(self, summary, stem="example"):
        """Return the chart of one bacterium instead of saving it."""
        with TemporaryDirectory() as tmp, patch.object(paper, "_save_figure") as save:
            paper._render_resistance_panel(
                summary, Path(tmp), stem=stem, title="Example", description="Mean.",
                organisms=["Treponema pallidum"],
            )
        fig = save.call_args.args[0]
        self.addCleanup(paper.plt.close, fig)
        return fig

    def test_only_setting_figures_have_exact_zeros_and_a_key_above_the_panels(self):
        summary = paper._f2_class_comparisons(
            [run(row("a", 0, 0), row("b", 0.104, 40, "Other"))], "mean_ci",
        )
        cases = [(figure["stem"], "0%", 2) for figure in paper._F2_SETTING_FIGURES.values()]
        cases += [(stem, "0.00%", 1) for stem in STEMS.values()]
        for stem, zero, keys in cases:
            with self.subTest(stem=stem):
                fig = self.chart(summary, stem)
                # Every benchmark comes from the rounded snapshot, so its zero is never exact.
                self.assertEqual(
                    [text.get_text() for text in fig.axes[0].texts], [zero, "0.00%", "0.10%"],
                )
                caption = " ".join(fig.texts[0].get_text().split())
                self.assertEqual("0% marks a simulated zero" in caption, keys == 2)
                self.assertEqual(len(fig.legends), keys)
                if keys == 2:
                    top, renderer = fig.legends[1], fig.canvas.get_renderer()
                    self.assertEqual(top.get_title().get_text(), "Mean.")
                    self.assertGreater(
                        top.get_window_extent(renderer).y0,
                        fig.axes[0].get_tightbbox(renderer).y1,
                    )

    def test_one_run_preserves_bar_positions_colours_and_label_order(self):
        source = run(row("a", 11, 0, "A"), row("b", 0, None, "B"), row("c", None, 10, "C"))
        summary = paper._f2_class_comparisons([source], "mean_ci")
        axis = self.chart(summary).axes[0]
        bars = axis.patches
        np.testing.assert_allclose([bar.get_x() for bar in bars], [-0.38, 0, 0.62])
        np.testing.assert_equal([bar.get_height() for bar in bars], [11, 0, 0])
        colours = [paper._F2_COLOUR_SIM, paper._F2_COLOUR_TARGET, paper._F2_COLOUR_SIM_ONLY]
        self.assertEqual([bar.get_facecolor() for bar in bars],
                         [matplotlib.colors.to_rgba(c, alpha=0.85) for c in colours])
        self.assertEqual([label.get_text() for label in axis.texts], ["0.00%", "0.00%", "N/A", "N/A"])

    def test_labels_clear_error_bars_and_centre_on_a_class_without_bars(self):
        runs = [run(row("a", sim, 40), row("b", None, 80, "Other")) for sim in (0, 0, 20)]
        summary = paper._f2_class_comparisons(runs, "median_range")
        zero, missing = self.chart(summary).axes[0].texts
        # The median is zero, but the error bar reaches 18%.
        self.assertEqual(zero.get_text(), "0.00%")
        self.assertGreater(zero.get_position()[1], 18)
        self.assertEqual((missing.get_text(), missing.get_position()[0]), ("N/A", 1))

    def test_aggregate_alone_cannot_reconstruct_paired_run_means(self):
        aggregate = run(row("a", "40 (20-60)", 40)) | {"n_runs": 3}
        with TemporaryDirectory() as tmp:
            paper.make_figure_2_paper_parts(aggregate, Path(tmp), summary_mode="median_range")
            pages = list((Path(tmp) / paper.FIGURES_DIRNAME).iterdir())
            self.assertCountEqual([page.name for page in pages], [f"{stem}.html" for stem in STEMS.values()])
            for page in pages:
                self.assertIn(
                    'name="amr-report-status" content="unavailable"', page.read_text(encoding="utf-8"),
                )
