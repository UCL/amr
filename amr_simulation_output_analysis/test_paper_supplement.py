"""Prerequisite, measured-value and chart checks for Supplementary Figures S1-S3, S6 and S8."""

import csv
import re
import unittest
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd
from matplotlib.text import Text

from . import make_paper_tables as paper


BACTERIA = paper._F15_KNOWN_BACTERIA_SLUGS
REGIONS = paper._F6_HOSPITAL_REGIONS
TOTAL, ACTIVE, TREATED, EFFECTIVE, RESOLVED, DEATHS = paper._ST1_REQUIRED_VECTOR_COLUMNS
FAILURES = paper._ST1_OPTIONAL_VECTOR_COLUMNS[0]
SEPSIS = paper._ST1_REQUIRED_SEPSIS_COLUMNS[0]
HOSPITAL = f"{BACTERIA[0]}_infection_acquisition_events_hospital_{REGIONS[0]}"


def vector(first, rest=0):
    """One value for the first bacterium and a shared value for all others."""
    return ";".join([str(first)] + [str(rest)] * (len(BACTERIA) - 1))


def entry(changes=None):
    """One baseline day in 2023 with every column these figures read."""
    row = {
        "time_in_years": 93.5, "policy_option": 0, "run_id": 7,
        TOTAL: vector(200, 1), ACTIVE: vector(1000, 5), TREATED: vector(400, 2),
        EFFECTIVE: vector(100, 1), RESOLVED: vector(150), DEATHS: vector(30),
        FAILURES: vector(8),
        paper._SF1_NUMERATOR_COLUMN: vector(30.0, 1.0),
        paper._SF1_DENOMINATOR_COLUMN: vector(40.0, 2.0),
    }
    for column, value in zip(paper._SF3_REQUIRED_COLUMNS, (36500, 365000, 50, 150), strict=True):
        row[column] = vector(value)
    for column, value in zip(paper._SF3_ANY_R_COLUMNS, (5, 15), strict=True):
        row[column] = vector(value)
    for index, slug in enumerate(BACTERIA):
        row[f"{slug}_sepsis_onset_events"] = 40 if index == 0 else 0
        for region in REGIONS:
            row[f"{slug}_infection_acquisition_events_hospital_{region}"] = 10 if index == 0 else 0
    row.update(changes or {})
    return row


class SupplementInputTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.counter = 0

    def write(self, *rows):
        self.counter += 1
        path = self.root / f"summary_{self.counter}.csv"
        pd.DataFrame(rows).to_csv(path, index=False)
        return path

    def page(self, stem):
        return (self.root / paper.FIGURES_DIRNAME / f"{stem}.html").read_text(encoding="utf-8")

    def panels(self, render, inputs):
        """Draw the figure that a renderer passes to _save_figure and return its panels."""
        with patch.object(paper, "_save_figure") as save:
            render(inputs, self.root)
        figure = save.call_args.args[0]
        self.addCleanup(paper.plt.close, figure)
        figure.canvas.draw()
        return figure.axes

    def assert_whole_markers(self, ax):
        """The edge of the panel must not cut or hide a marker."""
        for points in ax.collections:
            if points.get_clip_on():
                centres = ax.transData.transform(points.get_offsets())
                radius = np.sqrt(points.get_sizes().max()) / 2 * ax.figure.dpi / 72
                self.assertTrue((centres - radius >= ax.bbox.min).all(), points.get_label())
                self.assertTrue((centres + radius <= ax.bbox.max).all(), points.get_label())

    def test_every_input_is_a_measured_column_of_the_current_output(self):
        header = paper.REPO_ROOT / "inputs" / "full-output-header.csv"
        names = header.read_text(encoding="utf-8").strip().split(",")
        placeholders = set()
        mapping = paper.REPO_ROOT / "docs" / "v1_current_v3_full_field_mapping.tsv"
        with mapping.open(encoding="utf-8", newline="") as handle:
            for family in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
                if family["status_class"] != "compatibility-zero":
                    continue
                first, width, step, blocks, stride = (
                    int(family[key])
                    for key in ("first_index", "width", "step", "blocks", "block_stride")
                )
                placeholders.update(
                    names[first + block * stride + offset * step]
                    for block in range(blocks) for offset in range(width)
                )
        self.assertEqual(len(placeholders), 4285)

        known = set(names)
        hospital = [
            column for slug in BACTERIA
            for column in paper._sf6_hospital_columns_for_slug(slug, known)
        ]
        self.assertEqual(len(hospital), len(BACTERIA) * len(REGIONS))
        stages = [
            column for _, suffix in paper._SF5_SETTINGS
            for column in paper._sf5_stage_columns_for_suffix(suffix)
        ]
        used = {
            paper._SF1_NUMERATOR_COLUMN, paper._SF1_DENOMINATOR_COLUMN,
            *paper._SF3_REQUIRED_COLUMNS, *paper._SF3_ANY_R_COLUMNS,
            paper._SF5_COLLECTION_ENABLED_COLUMN, *stages,
            paper._SF6_TOTAL_COLUMN, *hospital,
            *paper._ST1_REQUIRED_VECTOR_COLUMNS, *paper._ST1_REQUIRED_SEPSIS_COLUMNS,
            *paper._ST1_OPTIONAL_VECTOR_COLUMNS,
        }
        self.assertEqual(sorted(used - known), [])
        self.assertEqual(sorted(used & placeholders), [])
        # Named per-bacterium columns and vector positions follow the same bacterium order.
        start = names.index(SEPSIS)
        self.assertEqual(names[start:start + len(BACTERIA)], paper._ST1_REQUIRED_SEPSIS_COLUMNS)

    def test_s8_uses_acquisition_exposure_and_named_sepsis_columns(self):
        path = self.write(entry(), entry({"time_in_years": 93.6}))
        rows, problem = paper._st1_rows_from_simulation_csv(path)
        self.assertIsNone(problem)
        self.assertEqual(len(rows), len(BACTERIA))
        first = rows[0]
        self.assertEqual(first["bacterium_slug"], BACTERIA[0])
        expected = {
            "new_active_infections": 400, "active_infection_days": 2000,
            "treated_infection_days": 800, "treated_infection_percent": 40.0,
            "effective_treated_infection_days": 200, "effective_treated_percent": 25.0,
            "infection_resolutions": 300, "resolution_rate_per_1000": 750.0,
            "drug_failure_events": 16, "drug_failure_rate_per_1000_treated_days": 20.0,
            "sepsis_onsets": 80, "sepsis_rate_per_1000": 200.0,
            "infection_deaths": 60, "fatality_per_1000": 150.0,
        }
        self.assertEqual({key: first[key] for key in expected}, expected)

        result = paper.make_supplementary_figure_s8_infection_outcome_pathway([path], self.root)
        self.assertEqual(result["generated"], "real data")
        page = self.page(paper._S8_STEM)
        self.assertNotIn("amr-report-status", page)
        self.assertIn("<th>Infection acquisition events</th>", page)
        self.assertIn("Figure 13", page)
        self.assertNotIn("Supplementary Figure S7", page)
        self.assertNotIn("Table S1", page)

    def test_s8_rejects_a_file_that_mixes_baseline_runs(self):
        for other in (8, None):
            with self.subTest(run_id=other):
                rows, problem = paper._st1_rows_from_simulation_csv(self.write(entry(), entry({"run_id": other})))
                self.assertEqual(rows, [])
                self.assertIn("expected one run ID", problem)
        # Rows of another policy are not part of the baseline run.
        path = self.write(entry(), entry({"policy_option": 2, "run_id": 8}))
        rows, problem = paper._st1_rows_from_simulation_csv(path)
        self.assertIsNone(problem)
        self.assertEqual({row["run"] for row in rows}, {"7"})
        self.assertEqual(rows[0]["new_active_infections"], 200)

    def test_damaged_or_absent_values_are_never_counted_as_zero(self):
        for bad in ("", "1;2", vector("x"), vector(-1), vector(1.5), vector("inf"), vector(2**53)):
            with self.subTest(vector=bad[:12]):
                path = self.write(entry({TOTAL: bad}))
                for rows, problem in (paper._st1_rows_from_simulation_csv(path),
                                      paper._sf6_rows_from_simulation_csv(path)):
                    self.assertEqual(rows, [])
                    self.assertIn(TOTAL, problem)
        for bad in ("bad", -1, 1.5, None):
            with self.subTest(sepsis=bad):
                rows, problem = paper._st1_rows_from_simulation_csv(self.write(entry({SEPSIS: bad})))
                self.assertEqual(rows, [])
                self.assertIn(SEPSIS, problem)
        missing = entry()
        del missing[SEPSIS]
        rows, problem = paper._st1_rows_from_simulation_csv(self.write(missing))
        self.assertEqual(rows, [])
        self.assertIn("missing columns " + SEPSIS, problem)

        column = paper._SF3_REQUIRED_COLUMNS[2]
        rows, problems, _ = paper._sf3_rows_from_csvs([self.write(entry({column: "1;2"}))])
        self.assertEqual(rows, [])
        self.assertIn(column, problems[0])
        damaged = entry({paper._SF1_DENOMINATOR_COLUMN: vector("nan", 2.0)})
        rows, problem = paper._sf1_rows_from_simulation_csv(self.write(damaged))
        self.assertEqual(rows, [])
        self.assertIn("non-negative activity sums", problem)

    def test_a_skipped_run_is_partial_and_no_valid_run_is_unavailable(self):
        good, bad = self.write(entry()), self.write(entry({TOTAL: "1;2"}))
        paper.make_supplementary_figure_s8_infection_outcome_pathway([bad], self.root)
        page = self.page(paper._S8_STEM)
        self.assertIn('name="amr-report-status" content="unavailable"', page)
        self.assertIn(bad.name, page)
        chart = self.root / paper.FIGURES_DIRNAME / f"{paper._S8_STEM}.png"
        self.assertFalse(chart.exists())

        paper.make_supplementary_figure_s8_infection_outcome_pathway([good, bad], self.root)
        page = self.page(paper._S8_STEM)
        self.assertIn('name="amr-report-status" content="partial"', page)
        self.assertIn(bad.name, page)
        self.assertTrue(chart.is_file())

    def test_s6_hospital_split_needs_every_region_and_stays_within_the_total(self):
        rows, problem = paper._sf6_rows_from_simulation_csv(self.write(entry()))
        self.assertIsNone(problem)
        first = rows[0]
        counts = [first[f"{key}_new_active_infections"] for key in ("total", "hospital", "community")]
        self.assertEqual(counts, [200, 60, 140])
        self.assertTrue(first["hospital_source_available"])
        self.assertFalse(first["sum_mismatch"])

        absent = entry()
        del absent[HOSPITAL]
        for label, row in (("absent", absent), ("invalid", entry({HOSPITAL: "bad"}))):
            with self.subTest(case=label):
                first = paper._sf6_rows_from_simulation_csv(self.write(row))[0][0]
                self.assertEqual(first["total_new_active_infections"], 200)
                self.assertTrue(np.isnan(first["hospital_new_active_infections"]))
                self.assertTrue(np.isnan(first["community_new_active_infections"]))
                self.assertFalse(first["hospital_source_available"])

        first = paper._sf6_rows_from_simulation_csv(self.write(entry({HOSPITAL: 500})))[0][0]
        self.assertTrue(first["sum_mismatch"])
        self.assertTrue(np.isnan(first["community_new_active_infections"]))

        result = paper.make_supplementary_figure_s6_new_active_infection_denominators(
            [self.write(entry())], [], self.root
        )
        self.assertEqual(result["generated"], "real data")
        page = self.page(paper._SF6_STEM)
        self.assertNotIn("amr-report-status", page)
        for cell in ("200", "60", "140", "30.0"):
            self.assertIn(f"<td>{cell}</td>", page)

    def test_s6_panel_a_names_every_bacterium_in_table_order(self):
        with patch.object(paper, "_save_figure") as save:
            paper.make_supplementary_figure_s6_new_active_infection_denominators(
                [self.write(entry())], [], self.root
            )
        figure = save.call_args.args[0]
        self.addCleanup(paper.plt.close, figure)
        total, *others = figure.axes
        names = [label.get_text() for label in total.get_yticklabels()]
        if not total.yaxis_inverted():
            names.reverse()  # Tick order runs upward. Read the names from the top down.
        table = re.findall(r"<tr>\n<td>(.*?)</td>", save.call_args.kwargs["extra_html"])
        self.assertEqual(len(table), len(BACTERIA))
        self.assertEqual(names, table)
        # The panels share this axis, so panels B and C must hide the names, not clear them.
        self.assertEqual([len(axis.get_yticklabels()) for axis in others], [0, 0])

    def test_s6_repeats_the_serious_r_summary_that_figure_7_displays(self):
        parsed = pd.DataFrame({"bacterium": ["Example"]})
        labels = ["Overall serious-R (%)", "Hospital serious-R (%)", "Community serious-R (%)"]
        for statistic in ("mean", "median"):
            summary = pd.DataFrame({
                "bacterium": ["Example"], "marker_drugs": ["drug"],
                f"overall_{statistic}": [12.5], f"hospital_{statistic}": [20.0],
                f"community_{statistic}": [5.0],
            })
            with self.subTest(statistic=statistic):
                with patch.object(paper, "_figure_20_parse_calibration_summary",
                                  return_value=(parsed, {})), \
                        patch.object(paper, "_figure_20_summarise_rows",
                                     return_value=(summary, [])):
                    context = paper._sf6_serious_r_context(["snapshot.txt"])
                self.assertEqual(context.loc[0, labels].tolist(), [12.5, 20.0, 5.0])
                self.assertEqual(context.loc[0, "bacterium_key"], "example")

    def test_s3_rates_use_the_preexisting_carrier_event_columns(self):
        rows, problems, any_r = paper._sf3_rows_from_csvs([self.write(entry())])
        self.assertEqual(problems, [])
        self.assertTrue(any_r)
        first = rows[0]
        self.assertEqual((first["carrier_py"], first["non_carrier_py"]), (100.0, 1000.0))
        self.assertEqual((first["carrier_events"], first["non_carrier_events"]), (50, 150))
        self.assertAlmostEqual(first["carrier_rate"], 50000.0)
        self.assertAlmostEqual(first["non_carrier_rate"], 15000.0)
        self.assertAlmostEqual(first["rate_ratio"], 10 / 3)
        self.assertAlmostEqual(first["any_r_rate_ratio"], 10 / 3)

    def test_s3_panels_share_rows_and_name_zero_and_undefined_values(self):
        # Person-days at risk, then new infections, for carriers and non-carriers.
        cases = [
            (0, 365000, 0, 150),  # No carriers.
            (36500, 365000, 0, 150),  # No infection among carriers.
            (36500, 365000, 50, 0),  # No infection among non-carriers.
            (36500, 365000, 0, 0),  # No infection in either group.
            (36500, 0, 50, 0),  # No non-carriers.
            (0, 0, 0, 0),  # Nobody at risk.
            (36500000, 3650000, 1, 500),  # A ratio of 0.0002.
        ]
        values = cases + [(36500, 365000, 50, 150)] * (len(BACTERIA) - len(cases))
        changes = {
            column: ";".join(map(str, cells))
            for column, cells in zip(paper._SF3_REQUIRED_COLUMNS, zip(*values), strict=True)
        }
        rates, ratios = self.panels(
            paper.make_supplementary_figure_s3_carrier_vs_non_carrier_incidence,
            [self.write(entry(changes))],
        )

        names = [paper._figure_15_bacterium_label(slug) for slug in BACTERIA]
        shown = [label.get_text() for label in rates.get_yticklabels()]
        self.assertCountEqual(shown, names)
        rows = list(range(len(names)))
        bottom, top = rates.get_ylim()
        self.assertTrue(top < rows[0] and rows[-1] < bottom)
        for ax in (rates, ratios):
            self.assertEqual(ax.get_ylim(), (bottom, top))
            self.assertEqual(list(ax.get_yticks()), rows)
            self.assert_whole_markers(ax)

        self.assertEqual(
            {shown[int(note.xy[1])]: note.get_text() for note in rates.texts},
            {names[0]: "Carrier N/A", names[4]: "Non-carrier N/A", names[5]: "N/A"},
        )
        self.assertEqual(
            {shown[int(note.get_position()[1])]: note.get_text() for note in ratios.texts},
            {names[case]: "N/A" for case in (0, 3, 4, 5)},
        )
        drawn = {
            points.get_label(): [shown[int(row)] for row in points.get_offsets()[:, 1]]
            for points in ratios.collections
        }
        self.assertEqual(drawn["Zero, placed at the left edge"], [names[1]])
        self.assertEqual(drawn["Infinite, capped for display"], [names[2]])
        self.assertCountEqual(drawn["Finite ratio"], names[6:])

    def test_s2_panel_c_separates_labels_and_shows_points_at_the_origin(self):
        benchmarks = pd.DataFrame(
            [
                ("Penicillins (J01C)", 17.0, 57.5), ("Cephalosporins 1-2G", 17.0, 57.5),
                ("Cephalosporins 3G", 17.2, 57.6), ("Cephalosporins 4G", 17.4, 57.7),
                ("Monobactams", 17.4, 57.9), ("Macrolides (J01F)", 20.5, 58.0),
                ("Fidaxomicin", 0.0, 0.0),
            ],
            columns=["Class", "Micro sim (%)", "Inf sim (%)"],
        ).assign(**{"Carrier days": 10**11, "Inf days": 10**8, "Flags": ""})
        bacteria, _, comparison = self.panels(
            paper.make_supplementary_figure_s2_microbiome_resistance_reservoir,
            [{"resistance_benchmarks": benchmarks}],
        )
        self.assert_whole_markers(comparison)

        # An annotation's own extent includes its line, so measure only the text.
        labels = [Text.get_window_extent(label) for label in comparison.texts]
        self.assertEqual(len(labels), 5)
        for first, second in combinations(labels, 2):
            self.assertFalse(first.overlaps(second))
        points = comparison.transData.transform(comparison.collections[0].get_offsets())
        self.assertGreater(min(label.x0 for label in labels), points[:, 0].max())

        # The bacterium table is absent here. Its message must stay inside panel A.
        message = Text.get_window_extent(bacteria.texts[0])
        self.assertTrue(bacteria.bbox.x0 < message.x0 and message.x1 < bacteria.bbox.x1)

    def test_s1_percentage_sums_numerator_and_denominator_first(self):
        path = self.write(entry(), entry({"time_in_years": 93.6}))
        rows, problem = paper._sf1_rows_from_simulation_csv(path)
        self.assertIsNone(problem)
        first = rows[0]
        self.assertEqual(
            (first["year"], first["numerator"], first["denominator"]), (2023, 60.0, 80.0)
        )
        self.assertEqual(paper._sf1_percent(first["numerator"], first["denominator"]), 75.0)

    def test_s1_gives_each_sentinel_bacterium_its_own_line_pattern(self):
        paper.make_supplementary_figure_s1_potential_activity_retained([self.write(entry())], self.root)
        chart = self.root / paper.FIGURES_DIRNAME / f"{paper._SF1_STEM}.svg"
        styles = chart.read_text(encoding="utf-8").split("stroke-dasharray:")[1:]
        dashes = {style.split(";")[0].strip() for style in styles}
        self.assertEqual(len(dashes), len(paper._SF1_SENTINEL_SLUGS) - 1)  # One line is solid.

    def test_matching_basenames_keep_separate_run_shares_and_counts(self):
        paths = []
        # Both paths have run_id 7. The two shares are 10% and 90%.
        for folder, part, total in (("first", 1, 10), ("second", 90, 100)):
            path = self.root / folder / "simulation_summary_000007.csv"
            path.parent.mkdir()
            pd.DataFrame([entry({
                paper._SF1_NUMERATOR_COLUMN: vector(part),
                paper._SF1_DENOMINATOR_COLUMN: vector(total),
                "currently_on_drug_by_bacteria_drug__example__ampicillin": part,
                "currently_on_drug_by_bacteria_drug__example__ceftriaxone": total - part,
            })]).to_csv(path, index=False)
            paths.append(path)

        self.addCleanup(paper.plt.close, "all")
        # The third snapshot has no suitable CSV. Check the metadata as well as the values.
        for renderer, extra in (
            (paper.make_supplementary_figure_s1_potential_activity_retained, ()),
            (paper.make_supplementary_figure_s3_carrier_vs_non_carrier_incidence, ()),
            (paper.make_supplementary_figure_s6_new_active_infection_denominators, ([],)),
            (paper.make_supplementary_figure_s8_infection_outcome_pathway, ()),
            (paper.make_exposure_diagnostic, ()),
        ):
            with (
                self.subTest(figure=renderer.__name__),
                patch.object(paper, "_save_figure") as save,
                patch.object(paper, "_html_table", wraps=paper._html_table) as html,
            ):
                result = renderer(paths, *extra, self.root, agg={"n_runs": 3})
                save.assert_called_once()
                figure, _, stem, _, _, notes = save.call_args.args
                details = save.call_args.kwargs
                self.assertEqual(details["status"], "partial")
                self.assertIsNone(details["agg"])
                self.assertIn("no matching simulation CSV", " ".join(notes) + details["extra_html"])
                if stem == paper._SF1_STEM:
                    np.testing.assert_allclose(figure.axes[0].lines[0].get_ydata(), [50.0])
                    self.assertIn("Runs: 2.", " ".join(notes))
                    self.assertIn("<td>100.00</td>", details["extra_html"])
                elif stem == paper._EXPOSURE_STEM:
                    np.testing.assert_allclose(figure.axes[0].images[0].get_array(), [[50.0, 50.0]])
                    self.assertIn("<td>55</td>", details["extra_html"])
                    self.assertIn("across 2 simulation runs", " ".join(notes))
                elif stem == paper._SF3_STEM:
                    self.assertIn("from 2 simulation runs", " ".join(notes))
                else:
                    self.assertEqual(result["n_runs"], 2)
                    if stem == paper._SF6_STEM:
                        table = html.call_args.args[0]
                        self.assertEqual(set(table["Runs contributing"]), {"2"})

    def test_s3_counts_each_file_as_a_run_and_keeps_repeats_of_the_same_id(self):
        paths = []
        # The rows of a repeat keep the run ID of its base run.
        for token, run_id in (("000007", 7), ("000007_repeat_2", 7), ("000008", 8)):
            paths.append(self.root / f"simulation_summary_{token}.csv")
            pd.DataFrame([entry({"run_id": run_id})]).to_csv(paths[-1], index=False)
        rows, problems, _ = paper._sf3_rows_from_csvs(paths)
        self.assertEqual(problems, [])
        summary = paper._sf3_summarise(rows)
        self.assertEqual(set(summary["n_runs"]), {3})
