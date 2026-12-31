"""Published style, data selection and disclosure in main Figures 3-5, 7, 9-11 and 14."""

import unittest
from itertools import count
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd
from matplotlib import colors

from . import make_paper_tables as paper
from .test_scoped_death_reporting import parsed_run

# Model days of 2022–2025. The model starts in 1930 and its years have 365 days.
WINDOW = range(33_580, 35_040)
BURGUNDY, GREY = "#8c1d40", "#4d4d4d"
LOCUS_COLUMNS = [
    "Bacteria", "Marker drug(s)", "Total New Infections", "Overall Serious-R (%)",
    "Hospital Serious-R (%)", "Community Serious-R (%)", "Sim H:C ratio", "Target H:C ratio",
]
CONTEXT_COLUMNS = [column for _, column in paper._F8_DETAILED_CONTEXT_COLUMNS]
SEPSIS_COLUMNS = [
    column for _, column in [*paper._F11_CONTEXT_COLUMNS, *paper._F11_REQUIRED_DELAY_COLUMNS]
]
APPLIED_VECTOR = "activity_r_sum_by_bacteria"
MAXIMUM_VECTOR = "max_possible_activity_r_sum_by_bacteria"


def activity_vector(*first, rest=1):
    """One cell with an entry for each of the 42 bacteria."""
    return ";".join(map(str, [*first, *[rest] * (42 - len(first))]))


# The figures that need daily rows: valid columns, then a change that would move their bars.
DAILY_FIGURES = {
    "9": (
        paper.make_figure_8_antibiotic_use_by_context,
        dict.fromkeys(CONTEXT_COLUMNS, 2), {CONTEXT_COLUMNS[0]: 9},
    ),
    "10": (
        paper.make_figure_11_sepsis_context_effective_therapy,
        dict.fromkeys(SEPSIS_COLUMNS, 1), {SEPSIS_COLUMNS[0]: 9},
    ),
    "11 with a column for each bacterium": (
        paper.make_figure_15_mean_activity_by_bacteria,
        {"alpha_applied_activity_sum": 1, "alpha_max_possible_applied_activity_sum": 4},
        {"alpha_applied_activity_sum": 3},
    ),
    "11 with vector columns": (
        paper.make_figure_15_mean_activity_by_bacteria,
        {APPLIED_VECTOR: activity_vector(), MAXIMUM_VECTOR: activity_vector(rest=4)},
        {APPLIED_VECTOR: activity_vector(rest=3)},
    ),
}


def row_labels(axis):
    return [tick.get_text() for tick in axis.get_yticklabels()]


def bar_widths(page):
    return [bar.get_width() for axis in page["figure"].axes for bar in axis.patches]


class PaperMainFigureTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.addCleanup(paper.plt.close, "all")
        self.root = Path(directory.name)

    def render(self, maker, *args):
        """Return what a figure passes to its writer, before the chart is saved and closed."""
        with patch.object(paper, "_save_figure") as save:
            self.result = maker(*args)
        save.assert_called_once()
        names = ("figure", "out_dir", "stem", "title", "note", "footnotes")
        page = {"status": None, "extra_html": "", **dict(zip(names, save.call_args.args))}
        page.update(save.call_args.kwargs)
        page["text"] = " ".join([page["note"], *page["footnotes"], page["extra_html"]])
        return page

    def csv(self, name, columns, days=WINDOW):
        """Write baseline run 1. Given columns can replace its identity and time columns."""
        path = self.root / name
        pd.DataFrame({
            "time_step": list(days),
            "time_in_years": [f"{day / 365:.3f}" for day in days],
            "policy_option": 0,
            "run_id": 1,
            **columns,
        }).to_csv(path, index=False)
        return path

    def daily_page(self, maker, paths):
        """Render a figure from daily CSVs. Figure 9 also takes each run's population scale."""
        if maker is paper.make_figure_8_antibiotic_use_by_context:
            paths = [(path, 1e6) for path in paths]
        return self.render(maker, paths, self.root)

    def locus_snapshot(self, folder, rows):
        path = self.root / folder / "calibration_summary_000001.txt"
        path.parent.mkdir()
        table = pd.DataFrame(rows, columns=LOCUS_COLUMNS)
        path.write_text(
            "Serious Resistance Locus (marker-drug hospital vs community resistance gap)\n"
            + table.to_string(index=False, float_format="{:,.2f}".format) + "\n\n",
            encoding="utf-8",
        )
        return path

    def test_current_antibiotic_panels_and_organism_death_uncertainty(self):
        counts = dict.fromkeys(paper.antibiotic_use.DRUGS, 0)
        counts["rifampicin"] = 20
        counts["amoxicillin"] = 80
        agg = {
            "antibiotic_use": [counts],
            "calibration_target_ranges": paper.load_reference_ranges(paper.load_report_inputs()),
            "headline_metrics": pd.DataFrame({
                "Metric": ["People on antibiotics"], "Simulation": [82], "Target": [np.nan],
            }),
            "drug_class_share": pd.DataFrame({
                "Class": ["Quinolones (J01M)", "Penicillins (J01C)"],
                "Share 2022-2025 (%)": [0, 80],
            }),
        }
        with patch.object(paper, "_use_summary_html", return_value=""):
            one = self.render(paper.make_figure_1_calibration_headline_metrics, agg, self.root)
            three = self.render(paper.make_figure_3_calibration_drug_class_share, agg, self.root)
        ax = one["figure"].axes[0]
        self.assertEqual([b.get_height() for b in ax.patches], [82, 135])
        np.testing.assert_allclose(ax.collections[0].get_segments()[0][:, 1], [100, 170])
        self.assertEqual(len(three["figure"].axes), 1)
        np.testing.assert_allclose(bar_widths(three)[-2:], [9.950249, 17.910448])
        self.assertIn("model 100.00%, WHO 17.9%", three["text"])
        self.assertIn("Access 100.00%", three["text"])
        legend = three["figure"].axes[0].get_legend()
        self.assertIn("Review-informed estimate", [t.get_text() for t in legend.get_texts()])
        self.assertIn("based on judgement", three["text"])
        self.assertNotIn("<br>", three["text"])
        agg["bacteria_mortality"] = pd.DataFrame({
            "Bacteria": ["acinetobacter baumannii", "bacteroides fragilis"],
            "Deaths target (millions)": [.452, .03],
            "Deaths simulation (millions)": [.1, .02],
        })
        four = self.render(paper.make_figure_4_calibration_infection_deaths, agg, self.root)
        ax = four["figure"].axes[0]
        np.testing.assert_allclose(ax.collections[0].get_segments()[1][:, 0], [.269, .693])
        self.assertNotEqual(ax.patches[-1].get_facecolor(), ax.patches[-2].get_facecolor())

    def test_paired_bars_use_published_style_and_name_missing_values(self):
        shares = pd.DataFrame({
            "Class": ["Penicillins (J01C)", "Anti-MRSA Cephalosporins (5G)"],
            "Share 2025 (%)": ["20.0", "—"],
            "Target 2025 (%)": ["18.0", "0.2"],
        })
        page = self.render(
            paper.make_figure_3_calibration_drug_class_share, {"drug_class_share": shares}, self.root,
        )
        axis = page["figure"].axes[0]
        self.assertEqual(page["title"], "Figure 3. Antibiotic use by drug class, 2025")
        self.assertEqual(row_labels(axis), ["Anti-MRSA Cephalosporins (5G)", "Penicillins"])
        self.assertEqual({colors.to_hex(bar.get_facecolor()) for bar in axis.patches}, {BURGUNDY, GREY})
        self.assertEqual([text.get_text().strip() for text in axis.texts], ["not available"])

        deaths = pd.DataFrame({
            "Bacteria": ["escherichia coli *"],
            "Target deaths (millions)": ["0.5"],
            "Simulation deaths (millions)": ["0.4"],
        })
        page = self.render(
            paper.make_figure_4_calibration_infection_deaths, {"bacteria_mortality": deaths}, self.root,
        )
        self.assertEqual(row_labels(page["figure"].axes[0]), ["Escherichia coli"])

    def test_short_bars_carry_their_value_and_names_keep_their_proper_form(self):
        carriage = pd.DataFrame({
            "Bacteria": [
                "escherichia coli", "mdr mycobacterium tuberculosis *",
                "salmonella enterica serovar typhi", "Providencia stuartii",
            ],
            "Carriage simulation (%)": [
                "90.0 (88.0–92.0)", "0.20 (0.10–0.40)", "0.0 (0.0–0.0)", "1.5 (1.0–2.0)",
            ],
            "Carriage target (%)": [95.0, 0.0, "—", 1.0],
        })
        page = self.render(
            paper.make_figure_5_calibration_carriage_prevalence,
            {"bacteria_infections": carriage, "n_runs": 2}, self.root,
        )
        axis = page["figure"].axes[0]
        self.assertEqual(row_labels(axis), [
            "Salmonella enterica serovar Typhi", "MDR Mycobacterium tuberculosis",
            "Providencia stuartii", "Escherichia coli",
        ])
        # Zero, a small positive value and a missing value read differently. The label of the
        # small simulated value starts beyond its 0.1–0.4 range.
        self.assertEqual(
            [(text.get_text().strip(), text.get_position()[0]) for text in axis.texts],
            [("0", 0.0), ("0.2", 0.4), ("not available", 0.0), ("0", 0.0)],
        )
        self.assertIn(paper._PAPER_SHORT_BAR_NOTE, page["note"])

    def test_headlines_use_unrounded_observations_and_count_repeats(self):
        runs = [
            {
                "meta": {"run_id": "1"},
                "headline_metrics": pd.DataFrame({
                    "Metric": ["Infection deaths", "People on antibiotics"],
                    "Simulation": [value, other],
                    "Target": [0.00375, 1.0],
                }),
            }
            for value, other in [(0.003, 0.0), (0.005, np.nan)]
        ]
        for n, expected in [(1, 0.003), (2, 0.004)]:
            with self.subTest(n=n):
                agg = paper.aggregate(runs[:n])
                self.assertTrue(agg["headline_metrics"]["Simulation"].iloc[0].startswith("0.00"))
                page = self.render(paper.make_figure_1_calibration_headline_metrics, agg, self.root)
                first, second = page["figure"].axes
                self.assertAlmostEqual(first.patches[0].get_height(), expected)
                self.assertAlmostEqual(first.patches[1].get_height(), 0.00375)
                self.assertEqual(second.patches[0].get_height(), 0.0)
                self.assertEqual("n=1" in second.get_title(), n == 2)
                if n == 2:
                    bounds = first.collections[0].get_segments()[0][:, 1]
                    np.testing.assert_allclose(bounds, [0.0031, 0.0049])

    def test_paired_figures_keep_small_values_zeros_and_either_side_of_a_pair(self):
        cases = (
            (paper.make_figure_3_calibration_drug_class_share, "drug_class_share",
             "Class", "Share 2025 (%)", "Target 2025 (%)"),
            (paper.make_figure_4_calibration_infection_deaths, "bacteria_mortality",
             "Bacteria", "Deaths simulation (millions)", "Deaths target (millions)"),
            (paper.make_figure_5_calibration_carriage_prevalence, "bacteria_infections",
             "Bacteria", "Carriage simulation (%)", "Carriage target (%)"),
        )
        for maker, section, key, simulation, target in cases:
            runs = []
            for value, other in [(0.003, 0.002), (0.005, np.nan)]:
                frame = pd.DataFrame({
                    key: ["Alpha", "Beta", "Gamma", "Delta"],
                    simulation: [value, other, 0.0, np.inf],
                    target: [np.nan, 0.00375, 0.0, 3.5],
                })
                if section == "bacteria_mortality":
                    frame.loc[len(frame)] = ["helicobacter pylori *", 7.0, 8.0]
                if runs:
                    frame = frame.iloc[::-1]
                runs.append({"meta": {"run_id": "1"}, section: frame})

            for n, expected in [(1, 0.003), (2, 0.004)]:
                with self.subTest(section=section, n=n):
                    page = self.render(maker, paper.aggregate(runs[:n]), self.root)
                    axis = page["figure"].axes[0]
                    self.assertEqual(row_labels(axis), [
                        "Alpha", "Gamma", "Beta (n=1)" if n == 2 else "Beta",
                        "Delta (n=0)" if n == 2 else "Delta",
                    ])
                    self.assertAlmostEqual(axis.patches[0].get_width(), expected)
                    self.assertEqual(axis.patches[1].get_width(), 0.0)
                    self.assertAlmostEqual(axis.patches[2].get_width(), 0.002)
                    self.assertAlmostEqual(axis.patches[6].get_width(), 0.00375)
                    labels = [text.get_text().strip() for text in axis.texts]
                    self.assertIn(str(expected), labels)
                    self.assertEqual(labels.count("0"), 2)
                    self.assertEqual(labels.count("not available"), 2)
                    if n == 2:
                        bounds = axis.collections[0].get_segments()[0][:, 0]
                        np.testing.assert_allclose(bounds, [0.0031, 0.0049])

    def test_targets_without_a_simulation_column_show_no_measured_series(self):
        run = {
            "meta": {},
            "headline_metrics": pd.DataFrame({"Metric": ["Infection deaths"], "Target": [1.0]}),
            "drug_class_share": pd.DataFrame({"Class": ["Alpha"], "Target 2025 (%)": [1.0]}),
        }
        agg = paper.aggregate([run, run])
        for maker in (paper.make_figure_1_calibration_headline_metrics,
                      paper.make_figure_3_calibration_drug_class_share):
            with self.subTest(maker=maker.__name__):
                page = self.render(maker, agg, self.root)
                self.assertEqual(page["status"], "partial")
                self.assertIn("Only review-informed estimates", page["note"])
                axis = page["figure"].axes[0]
                self.assertIn("n=0", axis.get_title() + " ".join(row_labels(axis)))
                self.assertEqual(len(axis.patches), 1)
                self.assertEqual(colors.to_hex(axis.patches[0].get_facecolor()), GREY)

    def test_absent_snapshot_tables_give_an_explicit_page(self):
        for maker in (
            paper.make_figure_1_calibration_headline_metrics,
            paper.make_figure_3_calibration_drug_class_share,
            paper.make_figure_4_calibration_infection_deaths,
            paper.make_figure_5_calibration_carriage_prevalence,
        ):
            with self.subTest(maker=maker.__name__):
                page = self.render(maker, {}, self.root)
                self.assertEqual(page["status"], "unavailable")
                self.assertIsNone(page["figure"])

    def test_old_and_current_summaries_describe_the_same_shared_benchmark(self):
        path = self.root / "calibration_summary_000001.txt"
        for description in (
            "H:C fit |ln(sim/target)|",
            "Distance from the shared any-R H:C benchmark |ln(sim/benchmark)|",
        ):
            with self.subTest(description=description):
                path.write_text(
                    "Serious Resistance Locus Summary (hospital vs community)\n"
                    f"- {description}, infection-weighted: 0.81\n",
                    encoding="utf-8",
                )
                _, summary = paper._figure_20_parse_calibration_summary(path)
                note = paper._figure_20_summary_box([summary], 1)
                self.assertIn("shared any-R H:C benchmark |ln(sim/benchmark)| 0.81", note)
                self.assertNotIn("H:C fit", note)

    def test_location_rows_survive_single_spaces_and_keep_published_groups(self):
        coli = ("escherichia coli", "meropenem", 1200., 10., 20., 8., 2.5, 2.)
        aureus = ("staphylococcus aureus", "flucloxacillin", 900., 30., 40., 25., 1.6, 1.5)
        influenzae = (
            "haemophilus influenzae", "amoxicillin_clavulanate", 300., 5., np.nan, 5., np.nan, 1.5,
        )
        paths = [
            self.locus_snapshot("first", [aureus]),
            self.locus_snapshot("second", [coli, influenzae, aureus]),
        ]
        frame, _ = paper._figure_20_parse_calibration_summary(paths[1])
        self.assertEqual(frame["Marker drug(s)"].tolist(), [row[1] for row in (coli, influenzae, aureus)])
        self.assertEqual(frame["Total New Infections"].tolist(), [1200., 300., 900.])
        self.assertTrue(np.isnan(frame.iloc[1]["Hospital Serious-R (%)"]))
        self.assertEqual(frame.iloc[1]["Community Serious-R (%)"], 5.)
        self.assertEqual(frame.iloc[1]["Target H:C ratio"], 1.5)

        page = self.render(paper.make_figure_20_serious_r_by_hospital_community, paths, self.root)
        axis = page["figure"].axes[0]
        self.assertEqual(
            row_labels(axis), ["Staphylococcus aureus", "Escherichia coli", "Haemophilus influenzae"],
        )
        # The row without a hospital value says so. Its lone mark is not a hidden pair.
        self.assertEqual(
            [text.get_text().strip() for text in axis.texts],
            [*(group for group, _ in paper._F20_GROUPS), "hospital not available"],
        )
        self.assertEqual(axis.get_xlabel(), "Active-infection person-days with serious-R (%)")
        self.assertEqual(self.result["n_runs"], 2)

    def test_marks_at_a_shared_zero_are_whole_and_separate(self):
        aureus = ("staphylococcus aureus", "flucloxacillin", 900., 30., 40., 25., 1.6, 1.5)
        difficile = ("clostridioides difficile", "vancomycin", 400., 0., 0., 0., np.nan, 1.5)
        path = self.locus_snapshot("run", [aureus, difficile])
        page = self.render(paper.make_figure_20_serious_r_by_hospital_community, [path], self.root)
        axis = page["figure"].axes[0]
        self.assertEqual(row_labels(axis), ["Staphylococcus aureus", "Clostridioides difficile"])
        community, hospital = (container.lines[0].get_xydata() for container in axis.containers)
        np.testing.assert_allclose(community[:, 0], [25., 0.])
        np.testing.assert_allclose(hospital[:, 0], [40., 0.])
        # Distinct values share the row line. A covered pair sits above and below it.
        self.assertEqual(community[0, 1], hospital[0, 1])
        self.assertLess(community[1, 1], hospital[1, 1])
        left, right = axis.get_xlim()
        self.assertTrue(left < 0 and right > 100)
        self.assertEqual(axis.get_xticks().tolist(), [0, 20, 40, 60, 80, 100])
        # Zero is a value, so nothing is named as missing.
        self.assertNotIn("not available", " ".join(text.get_text() for text in axis.texts))
        self.assertIn("drawn above the hospital diamond", page["text"])

    def test_daily_figures_need_every_day_of_a_run_exactly_once(self):
        days = list(WINDOW)
        coverage = "expected one baseline observation on each day of 2022–2025; run 1 has "
        incomplete = [
            # Model days, changed columns and the reason that the page must give.
            (days[::365], {}, coverage + "4 rows for 4 of 1,460 days"),
            (days[1:], {}, coverage + "1,459 rows for 1,459 of 1,460 days"),
            ([*days, days[-1]], {}, coverage + "1,461 rows for 1,460 of 1,460 days"),
            ([days[1], *days[1:]], {}, coverage + "1,460 rows for 1,459 of 1,460 days"),
            (days, {"policy_option": [2, *[0] * 1459]}, coverage + "1,459 rows for 1,459 of 1,460 days"),
            # Together, two partial runs supply every day.
            (days, {"run_id": [1] * 730 + [2] * 730}, coverage + "730 rows for 730 of 1,460 days"),
            (days, {"run_id": [None, *[1] * 1459]}, "a baseline row in 2022–2025 has no run ID"),
            (days, {"time_step": [None, *days[1:]]}, "a baseline row has no valid model day"),
            (range(10), {}, "no baseline rows in 2022–2025"),
        ]
        number = count(1)
        for figure, (maker, columns, change) in DAILY_FIGURES.items():
            with self.subTest(figure=figure):
                complete = self.csv(f"simulation_summary_{next(number):06d}.csv", columns)
                excluded = {
                    self.csv(
                        f"simulation_summary_{next(number):06d}.csv", {**columns, **change, **other}, supplied,
                    ): reason
                    for supplied, other, reason in incomplete
                }
                expected = self.daily_page(maker, [complete])
                self.assertIsNone(expected["status"])

                partial = self.daily_page(maker, [complete, *excluded])
                self.assertEqual(partial["status"], "partial")
                self.assertEqual(bar_widths(partial), bar_widths(expected))
                unavailable = self.daily_page(maker, list(excluded))
                self.assertEqual(unavailable["status"], "unavailable")
                for page in (partial, unavailable):
                    for path, reason in excluded.items():
                        self.assertIn(f"{path.name}: {reason}.", page["text"])

    def test_daily_figures_keep_complete_runs_in_other_file_layouts(self):
        number = count(1)
        for figure, (maker, columns, _) in DAILY_FIGURES.items():
            with self.subTest(figure=figure):
                source = self.csv(f"simulation_summary_{next(number):06d}.csv", columns)
                expected = self.daily_page(maker, [source])
                frame = pd.read_csv(source)

                def page(changed):
                    path = self.root / f"simulation_summary_{next(number):06d}.csv"
                    changed.to_csv(path, index=False)
                    return self.daily_page(maker, [path])

                # Years with three decimals identify each day when time_step is absent.
                undated = page(frame.drop(columns=["time_step", "run_id"]))
                self.assertIsNone(undated["status"])
                self.assertEqual(bar_widths(undated), bar_widths(expected))

                two_runs = page(pd.concat([frame, frame.assign(run_id=2)]))
                self.assertIsNone(two_runs["status"])
                self.assertEqual(bar_widths(two_runs), bar_widths(expected))
                self.assertRegex(two_runs["text"], r"across 2 (simulation )?runs|Runs: <strong>2</strong>")

                # Whole years cannot show that every day is present.
                whole_years = frame.drop(columns="time_step")
                whole_years["time_in_years"] = whole_years["time_in_years"] // 1
                rejected = page(whole_years)
                self.assertEqual(rejected["status"], "unavailable")
                self.assertIn("run 1 has 1,460 rows for 4 of 1,460 days", rejected["text"])

    def test_antibiotic_context_covers_four_years_without_zero_filling(self):
        # The counts change each year, so a mean of 3 needs every day of all four years.
        contexts = {column: np.repeat([1, 2, 3, 6], 365) for column in CONTEXT_COLUMNS}
        targeted = dict(paper._F8_DETAILED_CONTEXT_COLUMNS)["Targeted"]
        complete = self.csv("simulation_summary_000001.csv", contexts)
        blank = self.csv("simulation_summary_000002.csv", {**contexts, targeted: np.nan})
        short = self.csv(
            "simulation_summary_000003.csv",
            {column: values[:1095] for column, values in contexts.items()}, WINDOW[:1095],
        )
        one_blank_day = self.csv(
            "simulation_summary_000004.csv", {**contexts, targeted: [np.nan, *contexts[targeted][1:]]},
        )
        zero = self.csv("simulation_summary_000005.csv", {**contexts, targeted: 0})

        page = self.render(paper.make_figure_8_antibiotic_use_by_context, [(zero, 1e6)], self.root)
        self.assertIsNone(page["status"])
        self.assertIn("<td>Targeted</td>\n<td>0.000</td>\n<td>0.0%</td>", page["extra_html"])

        page = self.render(paper.make_figure_8_antibiotic_use_by_context, [(complete, 1e6)], self.root)
        axis = page["figure"].axes[0]
        self.assertIsNone(page["status"])
        self.assertAlmostEqual(axis.patches[0].get_width(), 3.0)
        self.assertEqual(axis.child_axes[0].get_xlabel(), "Percentage of people on antibiotics (%)")
        key = [text.get_text() for text in page["figure"].legends[0].get_texts()]
        self.assertIn("Prophylaxis (14.3%)", key)
        self.assertIn("External treatment only (14.3%)", key)

        page = self.render(
            paper.make_figure_8_antibiotic_use_by_context,
            [(path, 1e6) for path in (complete, blank, short, one_blank_day)], self.root,
        )
        self.assertEqual(page["status"], "partial")
        self.assertAlmostEqual(page["figure"].axes[0].patches[0].get_width(), 3.0)
        self.assertIn("simulation_summary_000002.csv: no usable values for Targeted.", page["text"])
        self.assertIn(
            "simulation_summary_000003.csv: expected one baseline observation on each day of 2022–2025; "
            "run 1 has 1,095 rows for 1,095 of 1,460 days.",
            page["text"],
        )
        self.assertIn("simulation_summary_000004.csv: no usable values for Targeted.", page["text"])

    def test_sepsis_figure_counts_repeats_that_share_a_run_id(self):
        paths = [
            self.csv(name, dict.fromkeys(SEPSIS_COLUMNS, 1))
            for name in ("simulation_summary_000001.csv", "simulation_summary_000001_repeat_2.csv")
        ]
        page = self.render(paper.make_figure_11_sepsis_context_effective_therapy, paths, self.root)
        self.assertIn("Runs: <strong>2</strong>", page["extra_html"])
        self.assertEqual(page["figure"].axes[0].texts[0].get_color(), "#222222")

    def test_sepsis_figure_excludes_blank_counts_and_keeps_measured_zeros(self):
        targeted = paper._F11_CONTEXT_COLUMNS[0][1]
        columns = dict.fromkeys(SEPSIS_COLUMNS, 2)
        zero = self.csv("simulation_summary_000001.csv", {**columns, targeted: 0})
        blank = self.csv(
            "simulation_summary_000002.csv", {**columns, targeted: [np.nan, *[2] * 1459]},
        )
        maker = paper.make_figure_11_sepsis_context_effective_therapy

        page = self.render(maker, [zero, blank], self.root)
        self.assertEqual(page["status"], "partial")
        self.assertIn("Runs: <strong>1</strong>", page["extra_html"])
        self.assertIn("<td>Targeted, effective</td>\n<td>0</td>\n<td>0.0%</td>", page["extra_html"])
        self.assertIn(
            f"simulation_summary_000002.csv: excluded for missing or invalid counts. {targeted}",
            page["text"],
        )

        page = self.render(maker, [blank], self.root)
        self.assertEqual(page["status"], "unavailable")
        self.assertIn(targeted, page["note"])

    def test_retained_activity_reads_applied_fields_without_mixing_definitions(self):
        def activity(name, family, retained):
            return self.csv(name, {
                f"escherichia_coli_{family}": retained,
                f"escherichia_coli_max_possible_{family}": 4.0,
            })

        paths = [
            activity("simulation_summary_000001.csv", "applied_activity_sum", 1.0),
            activity("simulation_summary_000001_repeat_2.csv", "applied_activity_sum", 3.0),
            activity("simulation_summary_000003.csv", "activity_r_sum", 4.0),
        ]
        page = self.render(paper.make_figure_15_mean_activity_by_bacteria, paths, self.root)
        bar = page["figure"].axes[0].patches[0]
        self.assertAlmostEqual(bar.get_width(), 50.0)
        self.assertEqual(colors.to_hex(bar.get_facecolor()), BURGUNDY)
        self.assertEqual(page["status"], "partial")
        self.assertIn("medians across 2 simulation runs", page["text"])
        self.assertIn("simulation_summary_000003.csv: excluded", page["text"])

        page = self.render(paper.make_figure_15_mean_activity_by_bacteria, paths[2:], self.root)
        self.assertAlmostEqual(page["figure"].axes[0].patches[0].get_width(), 100.0)

    def test_retained_activity_never_reads_a_missing_day_as_zero(self):
        first, second = paper._F15_KNOWN_BACTERIA_SLUGS[:2]
        maximum = "max_possible_applied_activity_sum"
        # The first bacterium has a measured zero. The second has no treated-infection activity.
        layouts = {
            "column for each bacterium": (
                {f"{first}_applied_activity_sum": 0.0, f"{first}_{maximum}": 2.0,
                 f"{second}_applied_activity_sum": 0.0, f"{second}_{maximum}": 0.0},
                ["", "bad", -1, np.inf],
            ),
            "vector": (
                {APPLIED_VECTOR: activity_vector(0, 0), MAXIMUM_VECTOR: activity_vector(2, 0)},
                ["", "1;1", activity_vector("", 0), activity_vector("bad", 0), activity_vector(-1, 0),
                 activity_vector("inf", 0)],
            ),
        }
        number = count(1)
        for layout, (columns, damaged_values) in layouts.items():
            with self.subTest(layout=layout):
                measured = self.csv(f"simulation_summary_{next(number):06d}.csv", columns)
                damaged = {
                    self.csv(
                        f"simulation_summary_{next(number):06d}.csv",
                        {**columns, column: [value, *[columns[column]] * 1459]},
                    ): column
                    for column in list(columns)[:2] for value in damaged_values
                }
                for paths, status in (([measured], None), ([measured, *damaged], "partial")):
                    page = self.daily_page(paper.make_figure_15_mean_activity_by_bacteria, paths)
                    self.assertEqual(page["status"], status)
                    self.assertIn(
                        "<td>Acinetobacter baumannii</td>\n<td>1</td>\n<td>0.0</td>", page["extra_html"],
                    )
                    self.assertIn(
                        "Excluded due to no treated-infection activity denominator: Citrobacter spp..",
                        page["text"],
                    )
                for path, column in damaged.items():
                    self.assertIn(
                        f"{path.name}: excluded for missing or invalid activity. {column} requires",
                        page["text"],
                    )

    def test_activity_table_counts_only_runs_contributing_to_each_row(self):
        common = {"alpha_applied_activity_sum": 1., "alpha_max_possible_applied_activity_sum": 2.}
        first = self.csv("simulation_summary_000001.csv", {
            **common, "beta_applied_activity_sum": 3., "beta_max_possible_applied_activity_sum": 4.,
        })
        second = self.csv("simulation_summary_000001_repeat_2.csv", common)
        page = self.render(paper.make_figure_15_mean_activity_by_bacteria, [first, second], self.root)
        self.assertIn("<th>Contributing runs</th>", page["extra_html"])
        self.assertIn("<td>Alpha</td>\n<td>2</td>", page["extra_html"])
        self.assertIn("<td>Beta</td>\n<td>1</td>", page["extra_html"])

    def test_single_and_multiple_snapshots_use_distinct_inputs_for_s6(self):
        paths = [
            self.locus_snapshot(folder, [
                ("escherichia coli", "meropenem", 1200., percent, 20., 8., 2.5, 2.),
            ])
            for folder, percent in (("first", 10.), ("second", 30.))
        ]
        frame, _ = paper._figure_20_parse_calibration_summary(paths[0])
        summary, _ = paper._figure_20_summarise_rows(frame)
        self.assertEqual(summary["n_runs"].tolist(), [1])
        with patch.object(paper, "_figure_20_summarise_rows", wraps=paper._figure_20_summarise_rows) as summarise:
            context = paper._sf6_serious_r_context(paths)
        self.assertEqual(summarise.call_args.args[0]["input_index"].tolist(), [0, 1])
        self.assertEqual(context["Overall serious-R (%)"].tolist(), [20.])

    def test_included_and_excluded_summary_names_omit_private_directories(self):
        included, excluded = parsed_run(), parsed_run()
        included["meta"]["source_file"] = r"C:\private-folder\included.txt"
        excluded["meta"]["source_file"] = "/private-folder/excluded.txt"
        excluded["meta"]["window_duration"] = "1"
        page = self.render(
            paper.make_figure_14_infection_deaths_by_region_age, [included, excluded], self.root,
        )
        self.assertEqual(self.result["n_runs"], 1)
        self.assertIn("Included summaries: included.txt", page["text"])
        self.assertIn("excluded.txt", page["text"])
        self.assertNotIn("private-folder", page["text"])

    def test_death_interval_is_labelled_as_approximate(self):
        second = parsed_run("123456_repeat_3")
        second["meta"]["scoped_death_sidecar_sha256"] = "d" * 64
        page = self.render(
            paper.make_figure_14_infection_deaths_by_region_age, [parsed_run(), second], self.root,
        )
        self.assertIn("approximate two-sided Student-t", page["note"])
        self.assertIn("Approximate 95% CI (lower)", page["extra_html"])

    def test_death_counts_use_published_colour_and_list_their_inputs(self):
        page = self.render(
            paper.make_figure_14_infection_deaths_by_region_age, [parsed_run()], self.root,
        )
        bar = page["figure"].axes[0].patches[0]
        self.assertEqual(colors.to_hex(bar.get_facecolor()), BURGUNDY)
        self.assertIn("Included summaries: ", page["text"])


if __name__ == "__main__":
    unittest.main()
