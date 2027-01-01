"""Checks for both linked 30-day mortality cohorts in the schema-18 report."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from . import make_paper_tables as paper


class CaseFatalityTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.path = self.root / "simulation_summary_123456.csv"

    def write_run(self, *, path=None, value=1, corrupt=None):
        names = ["time_step", "simulation_summary_schema_version", "policy_option", "run_id",
                 "infection_acquisition_events_by_bacteria", *paper._CFR_COLUMNS, paper._CFR_AST]
        start = (2022 - 1930) * 365
        with (path or self.path).open("w", encoding="utf-8", newline="") as output:
            writer = csv.writer(output, lineterminator="\n")
            writer.writerow(names)
            for i in range(1460):
                # Only the first and last eligible acquisition days count.
                n = value if i in (0, 1429, 1430, 1459) else 0
                vector = ";".join([str(n * 10)] * 42)
                counts = []
                for slug, *_ in paper._CFR_GROUPS:
                    multiple = 2 if slug == "enterobacter_spp" else 1
                    counts.extend([4 * multiple * value, multiple, 6 * multiple * value, multiple]
                                  if i in (30, 1459) else [0] * 4)
                # Different relative risks and denominators from the acquisition cohort.
                ordered = ";".join(map(str, [5*value, 2*value, 1, 3*value, 0] * 23))
                row = [start + i, 18, 0, 123456, vector, *counts, ordered if i == 1459 else "0;0"]
                if corrupt and i == corrupt[0]:
                    row[corrupt[1]] = corrupt[2]
                writer.writerow(row)

    def test_header_and_bands(self):
        header = (paper.REPO_ROOT / "inputs/full-output-header.csv").read_text().strip().split(",")
        self.assertEqual(len(header), 64880)
        self.assertEqual(header[-1], paper._CFR_AST)
        self.assertEqual(header[64704:64796], paper._CFR_COLUMNS)
        tiers = [group[-1] for group in paper._CFR_GROUPS]
        self.assertEqual([tiers.count(i) for i in range(5)], [4, 3, 8, 4, 4])
        self.assertEqual(paper._CFR_GROUPS[7][:2], ("escherichia_coli", "ceftriaxone"))
        self.assertEqual(paper._CFR_GROUPS[15][:2], ("escherichia_coli", "meropenem"))

    def test_follow_up_boundaries_and_relative_risk(self):
        self.write_run()
        orders, counts = paper._cfr_run_counts(self.path)
        self.assertEqual(orders, [[2, 1, 3, 0]] * 23)
        self.assertEqual(counts[0], [8, 2, 12, 2])
        self.assertEqual(counts[9], [16, 4, 24, 4])
        self.assertEqual(counts[-1], counts[9])
        table = paper._cfr_table(counts)
        self.assertEqual(table.loc[0, "R fatality"], "25.00%")
        self.assertEqual(table.loc[0, "S fatality"], "16.67%")
        self.assertEqual(table.loc[0, "Risk ratio (R/S)"], "1.50")

    def test_zero_and_missing_are_different(self):
        table = paper._cfr_table([[0, 0, 3, 0], [2, 0, 4, 1], [2, 1, 4, 0]])
        self.assertEqual(table["R fatality"].tolist(), ["—", "0.00%", "50.00%"])
        self.assertEqual(table["Risk ratio (R/S)"].tolist(), ["—", "0.00", "—"])

    def test_reject_invalid_follow_up_counts_and_mixed_sources(self):
        for change, message in [
            ((0, 5, 1), "before the first"), ((30, 6, 5), "inconsistent follow-up"),
            ((30, 5, 5), "inconsistent follow-up"), ((1459, 6, ""), "invalid count"),
            ((0, 0, 33581), "one baseline observation"), ((30, 1, 17), "schema 18"), ((1, 3, 42), "run ID"),
            ((1459, 2, 1), "one baseline"),
            ((0, -1, "1;1"), "unexpected AST-order"), ((1459, -1, "0;0"), "incomplete AST-order"),
        ]:
            with self.subTest(change=change):
                self.write_run(corrupt=change)
                with self.assertRaisesRegex(ValueError, message):
                    paper._cfr_run_counts(self.path)

    def test_ast_count_consistency_and_paired_markers(self):
        valid = [0] * (23 * 5)
        encode = lambda row: ";".join(map(str, row))
        self.assertEqual(paper._cfr_order_counts(encode(valid)), [[0]*4]*23)
        for bad in ([-1, 0, 0, 0, 0], [2, 1, 0, 0, 0], [1, 1, 2, 0, 0],
                    [1, 0, 0, 1, 2], [2**64, 2**64, 0, 0, 0]):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                paper._cfr_order_counts(encode(bad + valid[5:]))
        valid[35:40] = [5, 4, 1, 1, 0]
        valid[75:80] = [5, 1, 0, 4, 0]
        with self.assertRaisesRegex(ValueError, "disagree"):
            paper._cfr_order_counts(encode(valid))
        valid[79] = 1
        self.assertEqual(paper._cfr_order_counts(encode(valid))[15], [1, 0, 4, 1])

    def test_figure_pools_counts_and_excludes_incomplete_runs(self):
        self.write_run()
        repeat = self.path.with_name("simulation_summary_123456_repeat_1.csv")
        self.write_run(path=repeat, value=3)
        broken = self.root / "simulation_summary_654321.csv"
        broken.write_text("time_step,run_id\n0,654321\n")
        paper.make_figure_15_case_fatality([self.path, repeat, broken], self.root)
        stem = self.root / "Figures" / paper._CFR_STEM
        page = stem.with_suffix(".html").read_text(encoding="utf-8")
        for phrase in ["12.50%", "Table A2.1", "Excluded inputs", "654321", "2 included",
                       "30-day", "Risk ratio", paper._status_tag("partial")]:
            self.assertIn(phrase, page)
        primary, context = page.split("<details><summary>All acquisitions", 1)
        self.assertIn("25.00%", primary)
        self.assertIn("12.50%", context)
        self.assertIn("first AST order", page)
        self.assertIn("Deaths before the result", page)
        self.assertIn("zero weight", page)
        for ext in (".png", ".svg"):
            self.assertTrue(stem.with_suffix(ext).is_file())
