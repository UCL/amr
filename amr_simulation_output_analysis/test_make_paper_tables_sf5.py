"""Numerical and rendering checks for the standalone B20 report."""

import re
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from xml.etree import ElementTree

import pandas as pd

from . import make_paper_tables as paper
from . import calibration_summary as calibration, diagnostic_testing as diagnostic


class DiagnosticContactTests(unittest.TestCase):
    def window(self, counts):
        days = range(diagnostic.FIRST_DAY, diagnostic.LAST_DAY + 1)
        data = pd.DataFrame({"time_step": days, diagnostic.COLUMN: "0;0"})
        data.loc[len(days) - 1, diagnostic.COLUMN] = ";".join(map(str, [*counts, *([0] * 81)]))
        return data

    def test_organism_day_denominator_is_pooled_and_paired(self):
        raw = pd.DataFrame({
            "total_currently_infected": [1, 1],
            "a_currently_infected": [1, 1],
            "a_infected_with_test_identified": [1, 0],
            "a_infected_with_test_for_resistance": [0, 0],
            "b_currently_infected": [1, 0],
            "b_infected_with_test_identified": [1, 0],
            "b_infected_with_test_for_resistance": [1, 0],
            "helicobacter_pylori_currently_infected": [100, 100],
            "mdr_mycobacterium_tuberculosis_currently_infected": [10, 10],
        })
        table = calibration._calculate_testing_summary_table(raw, "2022–2025")
        for actual, expected in zip(table.iloc[:, 1], (200 / 3, 100 / 3, 50), strict=True):
            self.assertAlmostEqual(actual, expected)
        raw.loc[0, "b_infected_with_test_identified"] = None
        self.assertTrue(calibration._calculate_testing_summary_table(raw, "2022–2025").empty)

    def test_timing_and_start_percentages_use_independent_denominators(self):
        raw = self.window([10, 8, 6, 2, 1, 2, 3, 3, 1])
        counts = diagnostic.decode(raw)
        coverage, timing, starts = diagnostic.tables([counts])
        self.assertEqual(coverage.iloc[0]["Order without observed result"], "1")
        self.assertEqual(timing.iloc[0]["Before (%)"], "40.0")
        self.assertEqual(timing.iloc[0]["On day (%)"], "20.0")
        self.assertEqual(timing.iloc[0]["After (%)"], "40.0")
        self.assertEqual(starts.iloc[0]["AST available / starts (%)"], "25.0")
        self.assertEqual(starts.iloc[-1]["AST available / starts (%)"], "—")
        zero = diagnostic.decode(self.window([0] * 9))
        self.assertEqual(diagnostic.tables([counts, zero])[1].iloc[0]["After (%)"], "40.0")

    def test_invalid_contact_windows(self):
        good = self.window([10, 8, 6, 2, 1, 2, 3, 3, 1])
        for invalid in (good.iloc[1:], good.assign(time_step=diagnostic.LAST_DAY),
                        good.assign(diagnostic_contact_window="0;0"),
                        self.window([10, 8, 6, 2, 1, 3, 2, 3, 1]),
                        self.window([10, 8, 6, 2, 1, 2, 3, 3, 4])):
            with self.assertRaises(ValueError):
                diagnostic.decode(invalid)



COLUMNS = [
    "diagnostic_cascade_eligible_symptomatic_infections",
    "diagnostic_cascade_bacterial_identification_done",
    "diagnostic_cascade_resistance_testing_done",
    "diagnostic_cascade_targeted_treatment_started",
    "diagnostic_cascade_effective_targeted_treatment_started",
]
FLAG = "diagnostic_cascade_collection_enabled"
SCHEMA = "simulation_summary_schema_version"


def entry(counts=(100, 80, 20, 60, 50), community=None):
    if community is None:
        community = [n // 2 for n in counts]
    data = {SCHEMA: 18, FLAG: 1, "time_in_years": 92, "policy_option": 0, "run_id": 7}
    for column, total, local in zip(COLUMNS, counts, community, strict=True):
        data[column] = total
        data[column + "_community"] = local
        data[column + "_hospital"] = total - local
    return data


def table_rows(table):
    root = ElementTree.fromstring(table)
    headers = [cell.text for cell in root.findall("thead/tr/th")]
    return [dict(zip(headers, (cell.text or "" for cell in row), strict=True))
            for row in root.findall("tbody/tr")]


class StandaloneS5Tests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.counter = 0

    def csv(self, *rows):
        self.counter += 1
        path = self.root / f"summary_{self.counter}.csv"
        pd.DataFrame(rows).to_csv(path, index=False)
        return path

    def render(self, *paths, chart=True):
        paper.make_supplementary_figure_s5_diagnostic_testing_targeted_treatment_cascade(
            list(paths), self.root
        )
        stem = self.root / paper.FIGURES_DIRNAME / paper._SF5_STEM
        for suffix in (".png", ".svg"):
            self.assertEqual(stem.with_suffix(suffix).is_file(), chart)
        if chart:
            self.assertTrue(stem.with_suffix(".png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertGreater(stem.with_suffix(".svg").stat().st_size, 0)
        return stem.with_suffix(".html").read_text(encoding="utf-8")

    def test_contact_table_and_sources_use_the_final_baseline_row(self):
        rows = [entry() | {"time_step": day, "time_in_years": day / 365,
                           diagnostic.COLUMN: "0;0"}
                for day in range(diagnostic.FIRST_DAY, diagnostic.LAST_DAY + 1)]
        rows[-1][diagnostic.COLUMN] = ";".join(map(str, [10, 8, 6, 2, 1, 2, 3, 3, 1] + [0] * 81))
        page = self.render(self.csv(*rows))
        self.assertIn("<h2>Information available at the first targeted start</h2>", page)
        self.assertNotIn("<h3>", page)
        self.assertIn("https://pubmed.ncbi.nlm.nih.gov/30135230/", page)
        self.assertIn("After (%)", page)
        self.assertNotIn("partial results", page)

    def test_branching_percentages_in_both_rendered_tables(self):
        with paper.matplotlib.rc_context({"svg.fonttype": "none"}):
            page = self.render(self.csv(entry(community=[60, 50, 15, 45, 40])))
        svg = self.root / paper.FIGURES_DIRNAME / f"{paper._SF5_STEM}.svg"
        labels = "".join(ElementTree.parse(svg).getroot().itertext())
        for label in ("Community at entry", "Hospital at entry"):
            self.assertIn(label, labels)
            self.assertIn(label, page)
        self.assertNotIn("-onset", labels)
        self.assertIn("excludes H. pylori and TB. T. pallidum remains included.", page)
        overall, settings = map(table_rows, re.findall(r"<table>.*?</table>", page, re.S)[:2])
        self.assertEqual([r["Prerequisite denominator"] for r in overall], ["—", "100", "80", "80", "60"])
        self.assertEqual([r["% of prerequisite stage"] for r in overall], ["—", "80.0", "25.0", "75.0", "83.3"])
        self.assertEqual(overall[2]["Stage"], "AST result before clearance")
        targeted = overall[3]
        self.assertEqual(targeted["Stage"], "Targeted antibiotic treatment started")
        self.assertEqual(targeted["Prerequisite stage"], "Bacterial identification done")
        self.assertEqual(targeted["Raw simulated count"], "60")
        self.assertEqual(targeted["% of eligible episodes"], "60.0")
        self.assertEqual(targeted["Reliability flag"], "")
        split = [r for r in settings if r["Stage"] == targeted["Stage"]]
        self.assertEqual([r["Prerequisite denominator"] for r in split], ["50", "30"])
        self.assertEqual([r["% of prerequisite stage"] for r in split], ["90.0", "50.0"])
        self.assertNotIn("non-monotonic", page)
        self.assertNotIn("previous stage", page)
        self.assertNotIn("300.0", page)

    def test_bar_labels_start_past_their_bar_even_at_100_percent(self):
        self.addCleanup(paper.plt.close, "all")
        with patch.object(paper, "_save_figure") as save:
            paper.make_supplementary_figure_s5_diagnostic_testing_targeted_treatment_cascade(
                [self.csv(entry())], self.root
            )
        axis = save.call_args.args[0].axes[0]
        self.assertEqual(axis.texts[0].get_text(), "100.0%")
        for bar, label in zip(axis.patches, axis.texts, strict=True):
            self.assertGreater(label.get_position()[0], bar.get_width())

    def test_percentages_are_per_run_before_medians_even_for_repeat_ids(self):
        paths = [self.csv(entry()), self.csv(entry([100, 20, 4, 10, 8]))]
        rows, problems = paper._sf5_rows_from_csvs(paths)
        self.assertEqual(problems, [])
        summary = paper._sf5_summarise(rows)
        targeted = summary[(summary.setting == "Overall") & (summary.stage_idx == 3)].iloc[0]
        self.assertEqual(targeted.n_runs, 2)
        self.assertEqual(targeted.pct_of_prerequisite_stage, 62.5)

    def test_zero_count_keeps_zero_and_zero_denominator_has_no_percentage(self):
        page = self.render(self.csv(entry([100, 0, 0, 0, 0])))
        overall = table_rows(re.search(r"<table>.*?</table>", page, re.S).group())
        self.assertEqual(overall[3]["Raw simulated count"], "0")
        self.assertEqual(overall[3]["% of eligible episodes"], "0.0")
        self.assertEqual(overall[3]["% of prerequisite stage"], "—")
        self.assertIn("zero prerequisite denominator", overall[3]["Reliability flag"])

    def test_each_parent_and_entry_setting_are_checked_before_summing(self):
        for counts in ([90, 100, 20, 60, 50], [100, 80, 81, 60, 50],
                       [100, 80, 20, 81, 50], [100, 80, 20, 60, 61]):
            with self.subTest(counts=counts):
                rows, problems = paper._sf5_rows_from_csvs([self.csv(entry(counts), entry())])
                self.assertEqual(rows, [])
                self.assertIn("exceeds prerequisite", problems[0])
        bad_split = entry(community=[60, 40, 10, 41, 35])
        rows, problems = paper._sf5_rows_from_csvs([self.csv(bad_split)])
        self.assertEqual(rows, [])
        self.assertIn("Community", problems[0])

    def test_invalid_observations_do_not_become_measured_zeros(self):
        for bad in ("bad", None, float("inf"), -1, 1.5, True):
            with self.subTest(value=bad):
                row = entry()
                row[COLUMNS[2]] = bad
                rows, problems = paper._sf5_rows_from_csvs([self.csv(row)])
                self.assertEqual(rows, [])
                self.assertIn(COLUMNS[2], problems[0])
        for change, reason in [({COLUMNS[0]: 101}, "community + hospital"),
                               ({FLAG: 0}, "collection is unavailable"),
                               ({FLAG: "unknown"}, "collection is unavailable"),
                               ({SCHEMA: 2}, "unsupported simulation-summary schema")]:
            with self.subTest(change=change):
                rows, problems = paper._sf5_rows_from_csvs([self.csv(entry() | change)])
                self.assertEqual(rows, [])
                self.assertIn(reason, problems[0])

    def test_header_matches_the_native_writer(self):
        header = paper.REPO_ROOT / "inputs" / "full-output-header.csv"
        names = header.read_text(encoding="utf-8").strip().split(",")
        self.assertEqual(names[1:5], [SCHEMA, "policy_option", "run_id", "time_in_years"])
        expected = [column + suffix for suffix in ("", "_community", "_hospital") for column in COLUMNS]
        self.assertEqual(names[34:50], [FLAG, *expected])

    def test_run_id_if_present_is_one_bounded_integer_per_file(self):
        for bad in (None, "NaN", "7.0", "7e0", "7.0000000000000001", 0, -1, 1000001):
            with self.subTest(run_id=bad):
                rows, problems = paper._sf5_rows_from_csvs([self.csv(entry() | {"run_id": bad})])
                self.assertEqual(rows, [])
                self.assertIn("run_id", problems[0])
        mixed = self.csv(entry(), entry() | {"run_id": 8})
        rows, problems = paper._sf5_rows_from_csvs([mixed])
        self.assertEqual(rows, [])
        self.assertIn("run_id", problems[0])

        unnamed = entry()
        del unnamed["run_id"]
        paths = [self.csv(entry() | {"run_id": n}) for n in (1, 1000000)]
        paths.append(self.csv(unnamed))
        rows, problems = paper._sf5_rows_from_csvs(paths)
        self.assertEqual(problems, [])
        self.assertEqual({row["run"] for row in rows}, {"1", "1000000", paths[-1].stem})

    def test_count_tokens_are_checked_before_rounding(self):
        for token in ("20.0000000000000001", "2e1", "2.00000000000000001e1", str(2**64), "1" * 5000):
            with self.subTest(token=token[:30]):
                path = self.csv(entry() | {COLUMNS[2]: token})
                rows, problems = paper._sf5_rows_from_csvs([path])
                self.assertEqual(rows, [])
                self.assertIn(COLUMNS[2], problems[0])

    def test_exact_large_totals_and_half_integer_medians(self):
        largest = {k: str(v) for k, v in entry([2**64 - 1] * 5).items()}
        paths = [self.csv(largest, entry([n] * 5) | {"time_in_years": 93}) for n in (2, 3)]
        rows, problems = paper._sf5_rows_from_csvs(paths)
        self.assertEqual(problems, [])
        self.assertEqual(rows[0]["count"], 2**64 + 1)
        page = self.render(*paths)
        overall = table_rows(re.search(r"<table>.*?</table>", page, re.S).group())
        self.assertEqual(overall[3]["Raw simulated count"], "18,446,744,073,709,551,617.5")
        self.assertEqual(overall[3]["Prerequisite denominator"], "18,446,744,073,709,551,617.5")
        self.assertEqual(overall[3]["% of prerequisite stage"], "100.0")

    def test_no_eligible_episodes_preserves_count_table_without_a_percentage_chart(self):
        page = self.render(self.csv(entry([0] * 5)), chart=False)
        self.assertIn('content="table-only"', page)
        self.assertNotIn("Download:", page)
        overall = table_rows(re.search(r"<table>.*?</table>", page, re.S).group())
        self.assertEqual(overall[0]["Raw simulated count"], "0")
        self.assertEqual(overall[0]["% of eligible episodes"], "—")

    def test_missing_columns_and_partial_results_are_visible(self):
        row = entry()
        del row[COLUMNS[2]]
        missing = self.csv(row)
        page = self.render(missing, chart=False)
        self.assertIn('name="amr-report-status" content="unavailable"', page)
        self.assertIn("missing " + COLUMNS[2], page)
        page = self.render(missing, self.csv(entry()))
        self.assertIn('name="amr-report-status" content="partial"', page)
        self.assertIn("missing " + COLUMNS[2], page)
