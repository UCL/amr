"""Stage 5B score arithmetic, selection holds, diagnostics and reference integrity."""
import json
import math
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from . import clinical_checks as cc, diagnostic_testing as dt, episode_pathways as ep
from . import make_paper_tables as paper, parse_calibration as parser
from . import paper_score as sc, paper_review as report, reviewed_targets as targets
from .column_selector import get_required_columns


def pair(organism, drug, value, low, high):
    return sc.Measure(sc.RES, "2i", f"{organism} · {drug}", value, (low+high)/2,
                      low, high, 1, (organism, drug), (high-low)/2)


def cohort_with_cases(n, seeded):
    organisms = tuple(x.replace(" ", "_") for x in targets.HOSPITAL) + tuple(sorted(ep.RESERVED))
    cells = np.zeros((42, 10, len(ep.FIELDS)), dtype=np.int64)
    cells[0, 2, ep.INDEX["acquired"]] = n
    cells[0, 2, ep.INDEX["sepsis"]] = seeded
    return ep.Cohort(organisms, cells, 1000000, 8200000000)


class PaperScoreTests(unittest.TestCase):
    def test_contrast_magnitude_keeps_direction_separate_and_excludes_missing(self):
        first = pair("a", "x", 10, 0, 20)
        second = pair("a", "y", 30, 40, 60)
        other = pair("b", "x", 12, 50, 70)

        def score(items):
            return sc.Score("reference", items, list(sc.contrasts(items)))

        reference = score([first, second, other])
        compressed = score([first, replace(second, value=11), replace(other, value=None)])
        table = report._separation(compressed, reference)
        self.assertEqual(table.rows[0][1:], (1, 0, 1, 0, "0.00%", "100.00%"))
        self.assertEqual(table.rows[1][1:], (0, 1, 0, 0, "—", "0.00%"))
        self.assertEqual(table.rows[2][1:], (1, 1, 1, 0, "0.00%", "50.00%"))

    def test_comparison_layout_is_independent_of_the_observed_estimates(self):
        reference = json.loads(sc.REFERENCE.read_text(encoding="utf-8"))
        self.assertEqual(reference["version"], sc.VERSION)
        self.assertEqual(sc.reference_layout(reference), sc.REFERENCE_LAYOUT_SHA256)
        first = next(iter(reference["values"]))
        reference["values"][first] += 1
        reference["run_id"] = "000002"
        self.assertEqual(sc.reference_layout(reference), sc.REFERENCE_LAYOUT_SHA256)
        reference["values"]["different"] = reference["values"].pop(first)
        self.assertNotEqual(sc.reference_layout(reference), sc.REFERENCE_LAYOUT_SHA256)

    def test_snapshot_transports_review_as_data_without_rerunning_scoring(self):
        meta = {"run_id": "035147"}
        sections = [
            report.Table("Clinical checks", ("Status", "Finding"), [("Hold", "<test>")]),
            report.Table("Score · 66.57/100", ("Component", "Points"), [("Resistance", 15.0)]),
        ]
        record = parser.review_record(meta, sections, report.METHOD)
        with TemporaryDirectory() as folder:
            snapshot = Path(folder) / "calibration_summary_035147.txt"
            snapshot.write_text("Calibration Snapshot\n" + report.text_report(sections) +
                                record + "\n", encoding="utf8")
            saved = parser.parse_file(snapshot)["paper_review"]
        self.assertEqual(paper._review_html(*saved, embedded=True),
                         report.html_report(sections, embedded=True))
        self.assertIn("&lt;test&gt;", paper._review_html(*saved))
        self.assertNotIn("<test>", paper._review_html(*saved))

    def test_earlier_review_keeps_its_own_method(self):
        record = parser.review_record({"run_id": "035147"}, [
            report.Table("Score · 80.99/100", ("Component", "Points"), [("Resistance", 17.61)]),
        ], "Full credit inside each range.").replace("5B-v2", "5B-v1")
        with TemporaryDirectory() as folder:
            snapshot = Path(folder) / "calibration_summary_035147.txt"
            snapshot.write_text("Calibration Snapshot\nPaper 1 calibration review (5B-v1)\n" +
                                record + "\n", encoding="utf8")
            tables, method = parser.parse_file(snapshot)["paper_review"]
        self.assertIn("80.99", tables[0].title)
        self.assertEqual(method, "Full credit inside each range.")

    def test_review_tables_require_the_same_source_and_valid_rows(self):
        meta = {"run_id": "035147", "scoped_death_full_sha256": "a" * 64}
        table = report.Table("Score", ("Name", "Points"), [("Users", 8)])
        record = parser.review_record(meta, [table], report.METHOD)
        self.assertIsNone(parser._read_review(meta, ["Older snapshot"]))
        with self.assertRaises(ValueError):
            parser._read_review(meta, [record, record])
        for wrong in (dict(meta, run_id="935689"), dict(meta, scoped_death_full_sha256="b" * 64)):
            with self.assertRaises(ValueError):
                parser._read_review(wrong, [record])
        malformed = parser.review_record(meta, [table._replace(rows=[("Missing",)])], report.METHOD)
        with self.assertRaises(ValueError):
            parser._read_review(meta, [malformed])

    def test_measurement_rule_including_zeros_and_endpoints(self):
        ref = sc.Measure(sc.CLIN, "1", "Sepsis", 70, 70, 50, 100, 5)
        for value, credit in [(0, 0), (25, 1.75), (50, 3.5), (60, 4.25), (70, 5),
                              (80, 4.5), (85, 4.25), (90, 4), (100, 3.5), (200, 1.75)]:
            self.assertAlmostEqual(replace(ref, value=value).points(), credit)
        # A zero central estimate has no lower side. Exact matches still earn full credit.
        one_sided = replace(ref, low=0, centre=0, value=0)
        self.assertEqual(one_sided.points(), 5)
        self.assertAlmostEqual(replace(one_sided, value=50).points(), 4.25)
        self.assertEqual(replace(ref, centre=100, value=100).points(), 5)
        self.assertEqual(replace(ref, low=70, high=70).points(), 5)
        self.assertIsNone(replace(ref, value=None).points())
        for value in (math.inf, math.nan, -1):
            with self.assertRaises(sc.Incomplete):
                replace(ref, value=value).points()
        for centre in (math.inf, math.nan, 49, 101):
            with self.assertRaises(sc.Incomplete):
                replace(ref, centre=centre)

    def test_resistance_uses_unclipped_half_width_and_outside_gap(self):
        for value, credit in [(25, 1), (15, .7), (5, .35), (45, .35), (65, .175)]:
            self.assertAlmostEqual(pair("a", "x", value, 15, 35).points(), credit)
        low = sc.Measure(sc.RES, "2i", "a · x", 0, .1, 0, 20.1, 1, ("a", "x"), 20)
        self.assertAlmostEqual(low.points(), .9985)
        high = replace(low, value=100, centre=97, low=67, high=100, half_width_pp=30)
        self.assertAlmostEqual(high.points(), .97)
        for width in (0, None, math.nan, math.inf):
            with self.assertRaises(sc.Incomplete):
                replace(low, half_width_pp=width)

    def test_inside_range_changes_appear_in_review_and_target_changes_reject_comparison(self):
        m = sc.Measure(sc.CLIN, "1", "Sepsis", 90, 70, 50, 100, 5)
        current = sc.Score("1", [m], [])
        previous = sc.Score("2", [replace(m, value=100)], [])
        lost, gains, _ = report._changes(current, previous)
        self.assertEqual(lost.rows[0][2:], ("70 (50–100)", "1.0000"))
        self.assertEqual(gains.rows[0][-1], "+0.5000")
        with self.assertRaises(sc.Incomplete):
            sc.discrepancies(current, sc.Score("2", [replace(m, centre=80)], []))
        with self.assertRaises(sc.Incomplete):
            current.with_reference(dict(current.as_reference(), version="paper-5B-v1"))

    def test_equal_weights_per_group_ignore_touching_ranges(self):
        a = pair("a", "x", 10, 5, 25)
        b = pair("a", "y", 20, 45, 60)
        c = pair("b", "x", 0, 25 + 1e-14, 30)
        d = pair("b", "y", 0, 80, 90)
        e = pair("b", "z", 0, 80, 90)
        links = list(sc.contrasts([a, b, c, d, e]))
        self.assertEqual(len(links), 4)
        self.assertEqual(sorted(p.weight for p in links), [.5, .5, 1, 2])
        self.assertEqual(sum(p.points() for p in links), .5)
        self.assertEqual(sum(p.weight for p in links), 4)
        self.assertEqual(sum(p.points() for p in sc.contrasts([replace(x, value=20) for x in (a,b,c,d)])), 0)
        self.assertIsNone(next(sc.contrasts([a, replace(b, value=None)])).points())

    def test_missing_does_not_redistribute_and_changes_balance(self):
        m = sc.Measure(sc.INC, "13", "Urinary", 1, 2.5, 2, 3, 4)
        r = sc.Measure(sc.USE, "1", "Daily", 3, 5.5, 5, 6, 8)
        a = sc.Score("1", [m, r], [])
        b = sc.Score("2", [replace(m, value=2), replace(r, value=1)], [])
        c = sc.Score("3", [m, replace(r, value=None)], [])
        self.assertIsNone(c.total())
        self.assertAlmostEqual(c.total(sc.INC), 1.4)
        with self.assertRaises(sc.Incomplete):
            c.as_reference()
        changes = sc.discrepancies(b, a)
        self.assertAlmostEqual(sum(t[0] for t in changes), b.total()-a.total())
        self.assertAlmostEqual(changes[0][0], 1.4)
        self.assertLess(changes[1][0], 0)
        with self.assertRaises(sc.Incomplete):
            sc.discrepancies(a, sc.Score("4", [replace(m, high=4), r], []))
        with self.assertRaises(sc.Incomplete):
            sc.build("partial", [m])

    def test_bundled_comparison_coverage(self):
        ref = json.loads(sc.REFERENCE.read_text(encoding="utf-8"))
        self.assertEqual(ref["version"], sc.VERSION)
        self.assertEqual(len(ref["values"]), 675)
        self.assertTrue(all(math.isfinite(x) for x in ref["values"].values()))
        self.assertEqual(sum(key.startswith("2i") for key in ref["values"]), 492)
        self.assertEqual(sum(key.startswith("13 |") for key in ref["values"]), 28)
        self.assertEqual(sum(sc.WEIGHTS.values()), 100)

    def test_comparison_errors_keep_the_score_and_do_not_publish_exception_details(self):
        score = sc.Score("035147", [sc.Measure(sc.INC, "13", "Example", 2, 2, 1, 3, 4)], [])
        with (TemporaryDirectory() as folder, patch.object(sc, "calculate", return_value=score),
              patch.object(cc, "checks", return_value=[])):
            invalid = Path(folder) / "bad.json"
            invalid.write_text("not JSON", encoding="utf-8")
            for path, reason in ((invalid.with_suffix(".missing"), "missing"),
                                 (Path(folder), "read access"), (invalid, "score definition")):
                with self.subTest(reason=reason), patch.object(sc, "REFERENCE", path):
                    sections = report.evaluate({})
                    record = parser.review_record({"run_id": score.run_id}, sections, report.METHOD)
                    self.assertIn("4.00/100", sections[1].title)
                    self.assertIn(reason, sections[1].note)
                    self.assertNotIn(folder, record + report.text_report(sections) + report.html_report(sections))

    def test_legacy_review_failures_cannot_republish_private_details(self):
        meta = {"run_id": "035147"}
        private = "private-marker"
        old = [
            report.Table("Score", ("Name",), [], f"Comparison unavailable. /tmp/{private}"),
            report.Table("Incomplete Paper 1 review", ("Reason",), [(private,)]),
            report.Table("Checks", ("Status", "Screen", "Finding"),
                         [("Invalid", "Diagnostic contacts", private)]),
        ]
        record = parser.review_record(meta, old, report.METHOD)
        saved, method = parser._read_review(meta, [record])
        self.assertNotIn(private, paper._review_html(saved, method, worker=True))
        self.assertEqual(saved[2].rows[0][:2], ["Invalid", "Diagnostic contacts"])

    def test_invalid_review_details_only_reach_debug_logs(self):
        with (patch.object(sc, "calculate", side_effect=ValueError("private-marker")),
              self.assertLogs(report.__name__, level="DEBUG") as diagnostics):
            tables = report.automatic({})
        self.assertIn("private-marker", diagnostics.output[0])
        self.assertNotIn("private-marker", report.text_report(tables))

    def test_missing_comparator_keeps_score_and_avoids_private_paths(self):
        with TemporaryDirectory() as directory:
            missing = Path(directory) / "private" / "missing.json"
            score = object()
            with (
                patch.object(sc, "REFERENCE", missing),
                patch.object(sc, "calculate", return_value=score),
                patch.object(report, "tables", return_value=[]) as render,
            ):
                report.evaluate({})
            self.assertIs(render.call_args.args[1], score)
            self.assertIsNone(render.call_args.args[2])
            note = render.call_args.kwargs["comparison_note"]
            self.assertIn("Comparison unavailable", note)
            self.assertIn("paper_calibration_reference.json", note)
            self.assertNotIn(directory, note)

    def test_reports_show_no_rank_on_incomplete_snapshot(self):
        tables = report.automatic({"meta":{"run_id":"001"}})
        self.assertIn("Incomplete", report.text_report(tables))
        self.assertIn("No ranking", report.html_report(tables))

    def test_html_and_comparison_limits(self):
        m = sc.Measure(sc.MORT, "4", "<test>", 0, 2.5, 2, 3, 1)
        values = [replace(m, name=f"<row{i}>") for i in range(24)]
        score = sc.Score("2", values, [])
        earlier = sc.Score("1", [replace(x, value=2) for x in values], [])
        tables = list(report._changes(score, earlier))
        self.assertEqual([len(t.rows) for t in tables], [20, 0, 10])
        self.assertIn("&lt;row0&gt;", report.html_report(tables))
        self.assertNotIn("<row0>", report.html_report(tables))
        self.assertEqual(len(list(report._changes(earlier, score))[1].rows), 10)


class ClinicalTests(unittest.TestCase):
    def test_site_tables_use_symptomatic_and_community_denominators(self):
        co = cohort_with_cases(100, 0)
        row = co.cells[0, 0]
        for field, value in {
            "acquired": 4000, "symptomatic": 2000, "severe": 1000, "sepsis": 1600,
            "symptomatic_sepsis": 1200, "hospital_acquired": 1000,
            "symptomatic_hospital_acquired": 1000, "symptomatic_admitted": 500,
            "admitted": 500, "admitted_ordinary": 300, "admitted_drug": 200,
            "death_background": 5, "symptomatic_death_background": 5,
        }.items():
            row[ep.INDEX[field]] = value
        sites, clinical, routes = report._site_tables(co)
        self.assertEqual(sites.rows[0][1:], ("1,000", "500", "50.00%", "182.5", "109.5", "73", "40.00%"))
        self.assertEqual(routes.rows[0][1:], sites.rows[0][1:])
        self.assertEqual(clinical.rows[0][1], "severe, sepsis, admission")
        self.assertEqual(clinical.rows[0][4:6], ("50.00%", "60.00%"))
        self.assertEqual(clinical.rows[0][-2:], ("0.25%", "50.00%"))
        self.assertEqual(len(clinical.rows), 2)
        self.assertEqual(clinical.rows[1][4], "—")
        self.assertEqual(sites.rows[1][3], "—")
        self.assertEqual(cc.site_flags("CNS", row), [])
        row[ep.INDEX["symptomatic_hospital_acquired"]] = 1001
        self.assertNotIn("admission", cc.site_flags("Urinary", row))

    def test_only_review_at_boundary_and_hold_never_claims_impossibility(self):
        self.assertEqual(cc._screen("x", 500, 500, 25, 50).status, "Limited")
        self.assertEqual(cc._screen("x", 250, 1000, 25, 50).status, "Clear")
        self.assertEqual(cc._screen("x", 500, 1000, 25, 50).status, "Review")
        self.assertEqual(cc._screen("x", 501, 1000, 25, 50).status, "Hold")
        # Include septic episodes without ordinary symptoms. Exclude primary bloodstream cases.
        series = cohort_with_cases(1000, 901)
        series.cells[0, 3, ep.INDEX["acquired"]] = 5000
        alerts = list(cc._sepsis(series, None))
        self.assertIn("901/1,000", alerts[0].detail)
        self.assertEqual(alerts[0].status, "Hold")
        self.assertEqual(alerts[-1].status, "Pending")

    def test_first_day_uses_next_review_only_and_checks_identity(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "sample.csv"
            day = dt.FIRST_DAY
            csv = ("schema,run_id,journey_id,bacterium,syndrome,acquisition_day,step,day,sepsis_at_review,sepsis\n"
                   f"v3.5,12,1,Example,3,{day},{day},0,,0\n"
                   f"v3.5,12,1,Example,3,{day},{day+1},1,1,0\n"
                   f"v3.5,12,2,Example,4,{day},{day+1},1,1,1\n"
                   f"v3.5,12,3,Example,3,{day},{day+1},1,,1\n")
            path.write_text(csv, encoding="utf8")
            self.assertEqual(cc.first_day_counts(path, "012"), ({"example":1},{"example":1}))
            with self.assertRaises(ValueError):
                cc.first_day_counts(path, "13")
            path.write_text(csv + csv.splitlines()[2], encoding="utf8")
            with self.assertRaises(ValueError):
                cc.first_day_counts(path, "12")

    def test_diagnostic_timing_counts_and_zero_denominator(self):
        self.assertIn(dt.COLUMN, get_required_columns([dt.COLUMN]))
        self.assertIn("Pending", cc.diagnostic_check(pd.DataFrame()))
        frame = pd.DataFrame({"time_step":range(dt.FIRST_DAY, dt.LAST_DAY+1), dt.COLUMN:"0;0"})
        for vals, expected in [
            ([10, 8, 6, 3, 1, 2, 2, 4, 1], "20.0%"),
            ([10, 8, 6, 3, 1, 2, 2, 4, 4], "Invalid"),
            ([0]*9, "Review"),
        ]:
            frame.loc[len(frame)-1, dt.COLUMN] = ";".join(map(str, vals*10))
            self.assertIn(expected, cc.diagnostic_check(frame))

    def test_joint_mild_disease_uses_community_denominator(self):
        co = cohort_with_cases(1000, 0)
        row = co.cells[0,0]
        row[ep.INDEX["acquired"]] = row[ep.INDEX["symptomatic"]] = 2000
        row[ep.INDEX["hospital_acquired"]] = row[ep.INDEX["symptomatic_hospital_acquired"]] = 1000
        row[ep.INDEX["symptomatic_admitted"]] = 310
        clin = [sc.Measure(sc.INC, "13 clinical", key, 1, 5.5, 5, 6, 4)
                for key in ("Urinary · all organisms", "Shigella · GI", "Campylobacter · GI")]
        results = list(cc._clinical(co, clin))
        self.assertTrue(any(x.area.startswith("Mild disease · Urinary") and x.status == "Hold" for x in results))
        self.assertTrue(any(x.area == "Urinary · admission" and "31.00%" in x.detail for x in results))
