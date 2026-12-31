"""Check the catalog, actual exported calls and single-run rendering together."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

from . import make_paper_tables as paper
from . import report_inputs
from .test_paper_supplement import entry, vector
from .test_publication_inventory import GRAM_POSITIVE, benchmark_run


# Independent regression fixture for releases that predate the catalog.
# Adding a page or changing its filename never requires changing these IDs.
# Keep the original IDs when a change retires a page. Explain it in withdrawals.
_PRE_CATALOG_REQUIRED = {
    "make_t1",
    "make_supplementary_table_s2_resistance_benchmarks",
    "make_figure_1_calibration_headline_metrics",
    "make_figure_2i",
    "make_figure_2ii",
    "make_figure_2iii",
    "make_figure_2a_hospital_resistance_fit",
    "make_figure_2b_community_resistance_fit",
    "make_figure_3_calibration_drug_class_share",
    "make_figure_4_calibration_infection_deaths",
    "make_figure_5_calibration_carriage_prevalence",
    "make_figure_6b_resistance_trend_by_bacterium",
    "make_figure_20_serious_r_by_hospital_community",
    "make_figure_7_infection_death_rate_by_region",
    "make_figure_8_antibiotic_use_by_context",
    "make_figure_11_sepsis_context_effective_therapy",
    "make_figure_15_mean_activity_by_bacteria",
    "make_figure_12_resistance_mechanisms_by_bacterium",
    "make_figure_13_active_infection_incidence",
    "make_figure_14_infection_deaths_by_region_age",
    "make_figure_15_case_fatality",
    "make_supplementary_figure_s1_potential_activity_retained",
    "make_supplementary_figure_s2_microbiome_resistance_reservoir",
    "make_supplementary_figure_s3_carrier_vs_non_carrier_incidence",
    "make_supplementary_figure_s5_diagnostic_testing_targeted_treatment_cascade",
    "make_supplementary_figure_s6_new_active_infection_denominators",
    "make_supplementary_figure_s8_infection_outcome_pathway",
    "make_figure_6_resistance_trend",
}


class PaperInventoryTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.path = Path(temporary.name) / "paper_reports.json"
        self.catalog = json.loads(paper._CATALOG_PATH.read_bytes())
        self.rows = self.catalog["reports"]

    def read(self):
        return self.read_bytes(json.dumps(self.catalog).encode())

    def read_bytes(self, raw):
        self.path.write_bytes(raw)
        with patch.object(paper, "_CATALOG_PATH", self.path):
            return paper._read_paper_catalog()

    def test_export_agrees_with_the_file_standalone_pages_and_verified_reference(self):
        with patch.object(
            paper._PaperCall, "draw", side_effect=AssertionError("Preflight rendered a page")
        ):
            exported = paper.validate_paper_reports()
        self.assertEqual(exported, self.catalog)
        reference = report_inputs.load_report_inputs(paper.REPO_ROOT)
        self.assertEqual(exported["reference"], {
            "id": reference.definition, "manifest_sha256": report_inputs.MANIFEST_SHA256,
        })
        items = [
            (section, key, page, title)
            for section, pages in paper._paper_sections(False).items()
            for key, (page, title) in pages.items()
        ]
        self.assertEqual(items, [
            (row["section"], row["key"], row["stem"], row["title"]) for row in self.rows
        ])
        for row in self.rows:
            suffixes = {
                "table": {".html"},
                "figure": {".html", ".png", ".svg"},
                "comparison": {".html", ".png", ".svg", "_comparisons.csv"},
            }[row["kind"]]
            self.assertEqual(set(paper._output_suffixes(row["stem"])), suffixes)
        exported["reports"].clear()
        self.assertEqual(paper.validate_paper_reports(), self.catalog)

    def test_all_previous_required_pages_remain_required_or_explained(self):
        current = {row["id"] for row in self.rows if row["required"]}
        reasons = set(self.catalog.get("withdrawals", {}))
        self.assertEqual(_PRE_CATALOG_REQUIRED - current - reasons, set())
        self.assertFalse(current & reasons)
        by_id = {row["id"]: row for row in self.rows}
        self.assertFalse(by_id["make_figure_6c_serious_r_trend_by_bacterium"]["required"])
        self.assertNotIn("make_index", by_id)

    def test_bad_callable_and_missing_export_fail_before_drawing(self):
        with patch.object(paper, "make_t1", lambda: None), self.assertRaisesRegex(ValueError, "make_t1"):
            paper.validate_paper_reports()
        calls = paper._paper_calls([], [], {}, self.path.parent, [])
        del calls["make_figure_15_case_fatality"]
        with patch.object(paper, "_paper_calls", return_value=calls), self.assertRaisesRegex(ValueError, "IDs"):
            paper.validate_paper_reports()
        with (
            patch.object(paper, "make_figure_15_case_fatality", None),
            self.assertRaisesRegex(ValueError, "case_fatality"),
        ):
            paper.validate_paper_reports()

    def test_preflight_binds_the_worker_options_without_reading_data(self):
        def old_signature(csv_paths, out_dir, agg=None):
            raise AssertionError("Preflight drew a page")

        with (
            patch.object(paper, "make_supplementary_figure_s1_potential_activity_retained", old_signature),
            self.assertRaisesRegex(ValueError, "figure_s1"),
        ):
            paper.validate_paper_reports()

    def test_compatible_changes_require_a_fresh_import(self):
        original = paper.validate_paper_reports()
        self.rows[0].update(label="Revised label", stem="Tables/Model_summary")
        self.rows[2], self.rows[3] = self.rows[3], self.rows[2]
        self.assertEqual(self.read(), self.catalog)
        with patch.object(paper, "_CATALOG_PATH", self.path), self.assertRaisesRegex(ValueError, "after import"):
            paper.validate_paper_reports()
        self.assertEqual(paper.validate_paper_reports(), original)

    def test_index_preserves_literal_title_text_for_present_and_missing_pages(self):
        title = "Report A &copy; B"
        out = self.path.parent
        (out / "ready.html").write_text("<title>Report</title>", encoding="utf-8")
        with redirect_stdout(StringIO()):
            links = paper._index_existing_link_items(out, [("ready.html", title), ("missing.html", title)])
        self.assertEqual(links.count("Report A &amp;copy; B"), 2)
        self.assertIn("href='ready.html'", links)
        self.assertNotIn("href='missing.html'", links)

    def test_standalone_retires_only_explicit_former_files(self):
        out = self.path.parent
        paper._prepare_output_dirs(out)
        staged = out / "staged"
        staged.mkdir()
        (staged / "index.html").write_text("new report")
        retired = {
            "Tables/Former": paper._TABLE_SUFFIXES,
            "Figures/Moved": paper._COMPARISON_SUFFIXES,
        }
        # A different catalog placed alongside the output cannot authorize cleanup.
        self.rows[0]["stem"] = "Tables/Personal"
        self.path.write_text(json.dumps(self.catalog), encoding="utf-8")
        personal = ["Tables/Personal.html", "Tables/Former.png", "Figures/Moved__class_comparison.csv"]
        earlier = ["Tables/Former.html", "Figures/Moved.html", "Figures/Moved.png",
                   "Figures/Moved.svg", "Figures/Moved_comparisons.csv"]
        for name in earlier + personal:
            (out / name).write_bytes(name.encode())
        with patch.dict(paper._RETIRED_PAGES, retired), redirect_stdout(StringIO()):
            paper._publish_report(staged, out, explicit=False)
        for name in earlier:
            self.assertFalse((out / name).exists(), name)
        for name in personal:
            self.assertEqual((out / name).read_bytes(), name.encode())
        self.assertEqual(json.loads(self.path.read_bytes()), self.catalog)

    def test_malformed_ambiguous_and_unsafe_pages_fail(self):
        table = self.rows[0]
        for update in (
            {"id": "make_index"}, {"id": self.rows[1]["id"]}, {"key": "Exposure"},
            {"key": self.rows[2]["key"]}, {"group": "all"}, {"kind": "figure"},
            {"section": "Figures"}, {"required": 1}, {"title": "<script>"}, {"label": "two\nlines"},
            {"extra": "command"}, {"stem": "Tables/../private"}, {"stem": "Tables/INDEX"},
            {"stem": "Tables/" + self.rows[2]["stem"].split("/")[1].lower()},
            {"stem": "Tables/" + paper._EXPOSURE_STEM},
        ):
            with self.subTest(update=update), patch.dict(table, update), self.assertRaises(ValueError):
                self.read()
        for raw in (b'{"schema": "a", "schema": "b"}', b"[" * 2000, b" " * 65537):
            with self.subTest(length=len(raw)):
                with self.assertRaises(ValueError):
                    self.read_bytes(raw)
                self.assertEqual(self.path.read_bytes(), raw)

    def test_byte_limit_and_duplicate_fields_on_an_otherwise_valid_catalog(self):
        raw = json.dumps(self.catalog, ensure_ascii=False, separators=(",", ":")).encode()
        at_limit = raw.ljust(64 * 1024)
        self.assertEqual(self.read_bytes(at_limit), self.catalog)
        with self.assertRaisesRegex(ValueError, "64 KiB"):
            self.read_bytes(at_limit + b" ")
        with self.assertRaisesRegex(ValueError, "Duplicate paper report field: schema"):
            self.read_bytes(b'{"schema":"amr.paper-reports/v1",' + raw[1:])

    def test_withdrawal_needs_a_reason_for_a_report_no_longer_required(self):
        row = self.rows[0]
        self.catalog["withdrawals"] = {row["id"]: "Replaced by the expanded summary."}
        with self.assertRaises(ValueError):
            self.read()
        row["required"] = False
        self.assertEqual(self.read(), self.catalog)
        self.catalog["withdrawals"][row["id"]] = " "
        with self.assertRaises(ValueError):
            self.read()


class WorkerPaperTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.out = Path(temporary.name).resolve()
        paper._prepare_output_dirs(self.out)
        reference = paper.validate_paper_reports()["reference"]
        self.reference = reference["id"], reference["manifest_sha256"]
        self.full = self.out / "full.csv"
        self.report = self.out / "summary.txt"

    def render(self, name, run, reference=None):
        with redirect_stdout(StringIO()):
            return paper.render_paper_report(
                name, run, [run], self.full, self.report, self.out, reference or self.reference,
            )

    def test_worker_headline_keeps_review_text_without_standalone_styles_or_anchor(self):
        from .parse_calibration import ReviewTable

        name = paper._REPORT_KEYS["1"]
        page = self.out / (paper._REPORTS[name]["stem"] + ".html")
        run = {
            "meta": {"summary_reference_set": self.reference[0]},
            "headline_metrics": pd.DataFrame({"Metric": ["Infection deaths"], "Simulation": [6.5]}),
        }
        with patch("matplotlib.figure.Figure.savefig"):
            self.assertEqual(self.render(name, run), (None, []))
            older = page.read_text(encoding="utf-8")
            self.assertIn("no embedded Paper 1 review", older)
            self.assertNotIn("paper-calibration", older)
            self.assertNotIn("Clinical review thresholds", older)

            checks = ReviewTable("Checks", ("Status", "Screen", "Finding"),
                                 [("Hold", "Deaths", "<test> & text")], "Review each finding.")
            pairs = ReviewTable("Resistance", ("Comparison", "Range"), [("A", "Low")], fold=True)
            run["paper_review"] = ([checks, pairs], "Method <1>")
            self.assertEqual(self.render(name, run), (None, []))
        body = page.read_text(encoding="utf-8").split("<body>", 1)[1]
        self.assertIn("Clinical review thresholds", body)
        for page_text in (older, body):
            self.assertNotIn("135 million", page_text)
            self.assertNotIn("exposure table", page_text)
            self.assertNotIn("Incidence scale", page_text)
            self.assertNotIn("grey sepsis bar", page_text)
            self.assertNotIn("Headline mortality", page_text)
        self.assertIn("<h2>Paper 1 calibration · Checks · Resistance</h2>", body)
        self.assertIn("<p>Review each finding.</p>\n<table>", body)
        self.assertIn("<th>Screen</th><th>Finding</th><th>Status</th>", body)
        self.assertIn("<td>Deaths</td><td>&lt;test&gt; &amp; text</td><td>Hold</td>", body)
        self.assertIn("<details><summary>Resistance</summary>", body)
        self.assertIn("<tr><td>A</td><td>Low</td></tr>", body)
        self.assertIn("<p>Method &lt;1&gt;</p>", body)
        self.assertNotIn("<style>", body)
        self.assertNotIn("paper-calibration", body)
        self.assertNotIn("class='sheet'", body)

    def test_sparse_headline_cites_the_point_shown_with_and_without_supplied_ranges(self):
        name = paper._REPORT_KEYS["1"]
        page = self.out / (paper._REPORTS[name]["stem"] + ".html")
        for custom in (False, True):
            for metric, point, source in (
                ("Infection deaths", 7.7, "Headline mortality"),
                ("People on antibiotics", 100, "historical daily-user proxy"),
                ("Incidence of bacterial infection", 20, "Incidence and sepsis" if custom else "Incidence scale"),
            ):
                with self.subTest(metric=metric, custom=custom), patch("matplotlib.figure.Figure.savefig"):
                    run = {"meta": {"summary_reference_set": self.reference[0]}, "custom_target_ranges": custom,
                           "headline_metrics": pd.DataFrame({"Metric": [metric], "Simulation": [4], "Target": [point]})}
                    self.assertEqual(self.render(name, run), (None, []))
                    html = page.read_text(encoding="utf-8")
                    self.assertIn(source, html)
                    self.assertEqual("daily average" in html, point == 100)
                    self.assertEqual("20 acquisition days" in html, point == 20 and custom)
                    self.assertEqual("35 acquisition days" in html, point == 20 and not custom)
                    self.assertNotIn("135 million", html)
                    self.assertNotIn("exposure table", html)

    def test_table_is_the_same_as_standalone(self):
        self.assertEqual(self.render("make_t1", {}), (None, []))
        standalone = self.out / "standalone"
        with redirect_stdout(StringIO()):
            paper.make_t1(standalone)
        page = paper._REPORTS["make_t1"]["stem"] + ".html"
        self.assertEqual((self.out / page).read_bytes(), (standalone / page).read_bytes())

    def test_wrong_reference_and_undeclared_code_never_render(self):
        with self.assertRaisesRegex(ValueError, "reference"):
            self.render("make_t1", {}, ("wrong", self.reference[1]))
        with self.assertRaisesRegex(ValueError, "declared"):
            self.render("make_index", {})
        self.assertFalse(list(self.out.rglob("*.html")))

    def test_figure_11_and_15_reach_their_distinct_calls(self):
        run = {}
        with (
            patch.object(paper, "make_figure_15_mean_activity_by_bacteria") as activity,
            patch.object(paper, "make_figure_15_case_fatality") as fatality,
        ):
            self.render("make_figure_15_mean_activity_by_bacteria", run)
            activity.assert_called_once_with([self.full], self.out, agg=run)
            fatality.assert_not_called()
            self.render("make_figure_15_case_fatality", run)
            fatality.assert_called_once_with([self.full], self.out, agg=run)
            activity.assert_called_once()

    def test_no_measurement_is_never_replaced_by_a_zero(self):
        with patch.object(paper, "make_figure_14_infection_deaths_by_region_age") as renderer:
            reason, panels = self.render("make_figure_14_infection_deaths_by_region_age", {})
            self.assertIn("no verified", reason)
            self.assertEqual(panels, [])
            renderer.assert_not_called()
        with patch.object(paper, "make_figure_8_antibiotic_use_by_context") as renderer:
            for scale in (None, "1,00", "0", True):
                reason, _ = self.render("make_figure_8_antibiotic_use_by_context", {"meta": {"scale_factor": scale}})
                self.assertIn("usable population scale", reason)
            renderer.assert_not_called()

    def test_simulation_requirement_applies_to_the_selected_chart_table(self):
        cases = (
            ("1", "headline_metrics", "Metric", "Infection deaths", "Simulation", "Target"),
            ("3", "drug_class_share", "Class", "Alpha", "Share 2025 (%)", "Target 2025 (%)"),
            ("4", "bacteria_mortality", "Bacteria", "Alpha", "Deaths simulation", "Deaths target"),
            ("5", "bacteria_infections", "Bacteria", "Alpha", "Carriage simulation (%)", "Carriage target (%)"),
        )
        for key, section, label, row, sim, target in cases:
            name = paper._REPORT_KEYS[key]
            display = pd.DataFrame({label: [row], sim: [0.0], target: [1.0]})
            run = {section: display, "chart_tables": {section: display.drop(columns=sim)}}
            with self.subTest(key=key), patch.object(paper, "_save_figure") as save:
                reason, panels = self.render(name, run)
                self.assertIn("simulation rows", reason)
                self.assertEqual(panels, [])
                save.assert_not_called()
                run["chart_tables"][section] = display
                self.assertEqual(self.render(name, run), (None, []))
                save.assert_called_once()
                chart = save.call_args.args[0]
                self.addCleanup(paper.plt.close, chart)
                self.assertIsNotNone(chart)

    def test_worker_uses_the_validated_s1_renderer_and_reads_daily_rows_once(self):
        pd.DataFrame([entry()]).to_csv(self.full, index=False)
        name = paper._REPORT_KEYS["S1"]
        with (
            patch.object(paper, name, wraps=paper.make_supplementary_figure_s1_potential_activity_retained) as render,
            patch.object(paper, "_sf1_rows_from_simulation_csv", wraps=paper._sf1_rows_from_simulation_csv) as read,
            patch.object(paper, "_render_sf1_rows") as draw,
        ):
            self.assertEqual(self.render(name, {}), (None, []))
        render.assert_called_once()
        read.assert_called_once_with(self.full, input_index=0)
        draw.assert_called_once()
        first = draw.call_args.args[0][0]
        self.assertEqual(paper._sf1_percent(first["numerator"], first["denominator"]), 75.0)

    def test_s1_without_measurements_returns_a_reason_without_a_worker_placeholder(self):
        name = paper._REPORT_KEYS["S1"]
        for row, message in (
            ({"time_step": 1}, "fields are absent"),
            (entry({paper._SF1_DENOMINATOR_COLUMN: vector(0)}), "No usable retained-activity"),
        ):
            with self.subTest(message=message):
                self.full = self.out / f"{len(row)}.csv"
                pd.DataFrame([row]).to_csv(self.full, index=False)
                reason, panels = self.render(name, {})
                self.assertIn(message, reason)
                self.assertEqual(panels, [])
        self.assertFalse(list((self.out / "Figures").iterdir()))

    def test_supplementary_calls_filter_missing_columns_in_both_modes(self):
        for key in ("S3", "S6", "S8"):
            name = paper._REPORT_KEYS[key]
            with self.subTest(key=key), patch.object(paper, name) as renderer, redirect_stdout(StringIO()):
                call = paper._paper_calls([self.report], [{}], {}, self.out, [(self.full, None)])[name]
                for columns, expected in ((set(), []), (set(call.columns), [self.full])):
                    with patch.object(paper, "_simulation_csv_columns", return_value=columns):
                        self.assertEqual(self.render(name, {}), (None, []))
                        call.draw(standalone_label=key)
                    self.assertEqual([args.args[0] for args in renderer.call_args_list], [expected, expected])
                    renderer.reset_mock()

    def test_actual_first_panel_preserves_its_values_and_partial_notice(self):
        run = benchmark_run(["Staphylococcus aureus"])
        run["resistance_benchmarks"]["Flags"] = ""
        run["meta"].update(target_year="2025", summary_reference_set=self.reference[0],
                           reference_manifest_sha256=self.reference[1])
        self.assertEqual(self.render("make_figure_2i", run), (
            None, ["Matched classes (1)", "Classes without a numeric pair (0)"],
        ))
        page = self.out / "Figures" / GRAM_POSITIVE
        self.assertIn('name="amr-report-status" content="partial"', page.with_suffix(".html").read_text("utf-8"))
        csv_file = page.with_name(page.name + "_comparisons.csv")
        rows = paper._paper_comparisons(csv_file.read_text("utf-8"))
        self.assertEqual(len(rows), 1)
        self.assertEqual(float(rows[0]["sim"]), 50.0)
        self.assertEqual(float(rows[0]["target"]), 40.0)
        self.assertEqual(rows[0]["n_runs"], "1")
