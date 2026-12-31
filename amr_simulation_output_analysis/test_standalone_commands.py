"""Regression tests for standalone report destinations and CLI input selection."""

from contextlib import redirect_stderr, redirect_stdout
import dataclasses
import hashlib
from io import StringIO
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
import warnings
from unittest.mock import DEFAULT, patch

import numpy as np
import pandas as pd

from . import make_paper_tables as paper
from . import multi_run_activity_r_plot as activity
from .calibration_summary import _write_scoped_death_header, _write_scoped_death_reporting
from .scoped_deaths import FULL_DEATH_SCHEMA
from .test_scoped_death_reporting import tables as scoped_death_tables


def _render_fixture(paths, runs, agg, out, csv_runs_with_scale):
    """Exercise publication without requiring a complete simulation."""
    paper._prepare_output_dirs(out)
    (out / "Figures" / "example.html").write_bytes(b"new figure")
    (out / "index.html").write_text(f"Snapshots {len(paths)}", encoding="utf-8")


def _record_verified_csv(snapshot, csv):
    """Write the snapshot of a verified run, with its CSV path and digest."""
    artifact = snapshot.stem.removeprefix("calibration_summary_")
    deaths = dataclasses.replace(
        scoped_death_tables(), schema_version=FULL_DEATH_SCHEMA, sidecar_sha256=None,
        full_sha256=hashlib.sha256(csv.read_bytes()).hexdigest(),
        artifact_id=artifact, numeric_run_id=int(artifact.partition("_")[0]),
    )
    with snapshot.open("w", encoding="utf-8") as output:
        output.write(f"Calibration Snapshot\nSimulation source CSV: {csv}\nTarget year: 2025\n")
        _write_scoped_death_header(output, deaths)
        _write_scoped_death_reporting(output, deaths)


class PaperCommandTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.snapshot = self.root / "calibration_summary_123456.txt"
        self.snapshot.write_text("Calibration Snapshot\nTarget year: 2025\n", encoding="utf-8")
        self.assertEqual(paper.OUT_DIR, paper.REPO_ROOT / "paper_reports")
        self.out = self.root / paper.OUT_DIR.name
        override = patch.object(paper, "OUT_DIR", self.out)
        override.start()
        self.addCleanup(override.stop)
        self.legacy = self.root / "paper_tables"
        for folder in (self.out, self.legacy):
            (folder / "Figures").mkdir(parents=True)
            (folder / "Figures" / "notes.txt").write_bytes(b"personal notes")
            (folder / "index.html").write_bytes(b"prior report")

    def assert_prior_files(self):
        for folder in (self.out, self.legacy):
            self.assertEqual((folder / "Figures" / "notes.txt").read_bytes(), b"personal notes")
            self.assertEqual((folder / "index.html").read_bytes(), b"prior report")
        self.assertFalse(list(self.root.glob(".paper-*")))

    def test_model_table_and_run_labels_describe_the_base_workflow(self):
        output = self.root / "reported"
        output.mkdir()
        paper._prepare_output_dirs(output)
        paper.make_t1(output)
        table = (output / "Tables" / "T1__model_summary.html").read_text(encoding="utf-8")
        # Model description, Appendix A. Retapamulin reserves one of 62 drug
        # slots. H. pylori and TB contribute exposure outside the 40 infections.
        for expected in ("1930–2025", "35,040", "1,460", "40 bacterial infection categories",
                         "61 prescribable antibiotics", "46 resistance mechanisms", "H. pylori and TB",
                         "effective configuration", "population size is configurable"):
            self.assertIn(expected, table)
        for obsolete in ("1930–2035", "38,325", "100,000", "Counterfactual"):
            self.assertNotIn(obsolete, table)
        self.assertIn("Table 1. AMR base model", table)
        self.assertIn("README at the Git revision recorded for the run", table)
        self.assertIsNone(re.search(r"\bV[0-9]\b", table))
        agg = {"n_runs": 1, "meta": {}}
        paper.make_index(agg, output)
        index = (output / "index.html").read_text(encoding="utf-8")
        self.assertIn("Runs included: 1", index)
        self.assertIn("do not identify a reference set", index)
        for html in (index, paper._meta_box(agg), paper._meta_footnote(agg)):
            self.assertNotIn("accepted", html.lower())

    def test_index_labels_the_renderer_decision_and_keeps_explanation_links(self):
        output = self.root / "indexed"
        output.mkdir()
        paper._prepare_output_dirs(output)
        log = StringIO()
        with redirect_stdout(log):
            paper.make_figure_6_resistance_trend([], output)
            paper.make_figure_6b_resistance_trend_by_bacterium([], output)
            paper.make_figure_6c_serious_r_trend_by_bacterium([], output)
            paper.make_figure_12_resistance_mechanisms_by_bacterium([], output)
            missing = paper.pd.DataFrame({
                "Bacteria": ["example"], "Infection target (%)": ["—"], "Infection simulation (%)": ["—"],
            })
            paper.make_figure_13_active_infection_incidence({"bacteria_infections": missing}, output)
            paper.make_figure_14_infection_deaths_by_region_age([], output)
            paper.make_supplementary_figure_s3_carrier_vs_non_carrier_incidence([], output)
            paper.make_supplementary_figure_s6_new_active_infection_denominators([], [], output)
            paper.make_supplementary_figure_s8_infection_outcome_pathway([], output)
            paper.make_index({}, output)
        self.assertIn("required columns", log.getvalue())
        index = (output / "index.html").read_text(encoding="utf-8")
        # An item without a page is listed, and every link opens a saved page.
        self.assertIn("<li><strong>Unavailable</strong> · Figure 1. ", index)
        self.assertIn("No supplied run has both complete exact partitions.", index)
        for href in re.findall(r"href='([^']+)'", index):
            self.assertTrue((output / href).is_file(), href)
        for stem, label in (
            ("Figure_6A_old__resistance_trends", "Unavailable"),
            ("Figure_6__resistance_trends_by_bacterium", "Unavailable"),
            ("Figure_6C_old__serious_r_trends_by_bacterium", "Unavailable"),
            ("Figure_12__modelled_resistance_mechanisms_by_bacterium", "Unavailable"),
            ("Figure_13__active_infection_incidence_by_bacterium", "Unavailable — no numeric values"),
            (paper._F14_STEM, "Unavailable — no eligible runs"),
            (paper._SF3_STEM, "Unavailable"),
            (paper._SF6_STEM, "Unavailable"),
            (paper._S8_STEM, "Unavailable"),
        ):
            with self.subTest(stem=stem):
                href = f"Figures/{stem}.html"
                self.assertTrue((output / href).is_file())
                page = (output / href).read_text(encoding="utf-8")
                self.assertNotIn("<img ", page)
                self.assertNotIn("Download:", page)
                for suffix in (".png", ".svg"):
                    self.assertFalse((output / href).with_suffix(suffix).exists())
                self.assertIn(f"<strong>{label}</strong> · <a href='{href}'>", index)

    def test_empty_headline_panels_are_unavailable_and_measured_zero_is_plotted(self):
        for value, available in (("—", False), (0.0, True)):
            with self.subTest(value=value):
                out = self.root / str(available)
                frame = pd.DataFrame({"Metric": ["Infection deaths"], "Simulation": [value]})
                paper.make_figure_1_calibration_headline_metrics({"headline_metrics": frame}, out)
                stem = out / "Figures" / "Figure_1__calibration_headline_metrics"
                page = stem.with_suffix(".html").read_text(encoding="utf-8")
                self.assertEqual("Download:" in page, available)
                self.assertEqual(stem.with_suffix(".png").is_file(), available)
                self.assertEqual(stem.with_suffix(".svg").is_file(), available)
                self.assertEqual('content="no-values"' in page, not available)


    def test_review_link_requires_the_target_in_figure_one(self):
        ref = paper.validate_paper_reports()["reference"]
        meta = {"summary_reference_set": ref["id"], "reference_manifest_sha256": ref["manifest_sha256"]}
        path = "Figures/Figure_1__calibration_headline_metrics.html"
        page = self.out / path
        for status in ("unavailable", "error", None):
            with self.subTest(status=status):
                review = "" if status else "<div id='paper-calibration'>Review</div>"
                page.write_text(paper._html_head("Headline", status=status) + review, encoding="utf-8")
                with redirect_stdout(StringIO()):
                    paper.make_index({"meta": meta}, self.out)
                index = (self.out / "index.html").read_text(encoding="utf-8")
                self.assertIn(f"href='{path}'", index)
                self.assertEqual("#paper-calibration" in index, bool(review))

    def test_index_ignores_words_in_legitimate_page_titles_and_notes(self):
        page = self.root / "figure.html"
        page.write_text(paper._html_head("Planned versus actual") + "Unavailable in some regions.")
        items = [(page.name, "Results")]
        link = paper._index_existing_link_items(self.root, items)
        self.assertIn("<li><a href='figure.html'>", link)
        page.write_text(paper._html_head("Results", status="partial"))
        partial = paper._index_existing_link_items(self.root, items)
        self.assertIn("Partial results", partial)

    def test_index_lists_each_item_once_in_paper_order(self):
        output = self.root / "ordered"
        for items in paper._REPORT_SECTIONS.values():
            for page, label in items.values():
                paper._save(output / f"{page}.html", paper._html_head(label))
        paper.make_index({}, output)
        index = (output / "index.html").read_text(encoding="utf-8")
        self.assertEqual(re.findall(r"href='(?:Tables|Figures)/(\w+?)__", index), [
            "T1", "Supplementary_Table_S2",
            *(f"Figure_{number}" for number in ("1", "2i", "2ii", "2iii", "2A", "2B", *range(3, 17))),
            *(f"Supplementary_Figure_{number}" for number in ("S1", "S2", "S3", "S5", "S6", "S8")),
            "Figure_6A_old", "Figure_6C_old",
        ])

    def test_failed_items_leave_no_files_and_do_not_stop_the_others(self):
        output = self.root / "independent"
        output.mkdir()
        figures = output / "Figures"
        failed = "Figure_1__calibration_headline_metrics"
        undeclared = "Figure_4__calibration_infection_deaths_by_bacteria"
        complete = "Figure_5__calibration_carriage_prevalence_by_bacteria"

        def fail_after_saving_a_chart(agg, out, *, runs, worker=False):
            (figures / f"{failed}.png").write_bytes(b"unfinished chart")
            raise KeyError("<missing> column")

        names = [name for name in vars(paper) if name.startswith("make_") and name != "make_index"]
        log = StringIO()
        with patch.multiple(paper, **dict.fromkeys(names, DEFAULT)) as renderers, redirect_stderr(log):
            renderers["make_figure_1_calibration_headline_metrics"].side_effect = fail_after_saving_a_chart
            renderers["make_figure_4_calibration_infection_deaths"].side_effect = (
                lambda agg, out: (figures / "scratch.csv").write_bytes(b"not listed")
            )
            renderers["make_figure_5_calibration_carriage_prevalence"].side_effect = (
                lambda agg, out: paper._save(figures / f"{complete}.html", paper._html_head("Carriage"))
            )
            errors = paper._render_report([], [], {}, output, [])

        self.assertEqual([error.split(". ")[0] for error in errors], ["Figure 1", "Figure 4"])
        self.assertIn("Unexpected output file: scratch.csv", errors[1])
        self.assertIn("Traceback", log.getvalue())
        self.assertEqual(
            {path.name for path in figures.iterdir()},
            {f"{failed}.html", f"{undeclared}.html", f"{complete}.html"},
        )
        index = (output / "index.html").read_text(encoding="utf-8")
        self.assertEqual(index.count("<strong>Error — not generated</strong>"), 2)
        self.assertIn("&lt;missing&gt; column", index)
        self.assertIn(f"<li><a href='Figures/{complete}.html'>", index)
        parts = [call.kwargs["part"] for call in renderers["make_figure_2_paper_parts"].call_args_list]
        self.assertEqual(parts, ["2i", "2ii", "2iii"])

    def test_multi_run_metadata_does_not_imply_shared_population_settings(self):
        agg = {"n_runs": 2, "meta": {"mean_pop": "1024", "scale_factor": "9999", "target_year": "2025"}}
        for html in (paper._meta_box(agg), paper._meta_footnote(agg)):
            self.assertIn("2025", html)
            self.assertNotIn("1024", html)
            self.assertNotIn("9999", html)

    def test_snapshot_versions_checked_before_aggregation(self):
        from .report_inputs import MANIFEST_SHA256, load_report_inputs

        definition = load_report_inputs().definition
        heading = "Calibration Snapshot\nTarget year: 2025\n"
        identity = f"V3 summary reference set: {definition}\n"
        digest = f"Reference manifest SHA-256: {MANIFEST_SHA256}\n"
        current = heading + identity + digest
        self.snapshot.write_text(current, encoding="utf-8")
        other = self.root / "calibration_summary_234567.txt"
        for invalid in (heading, heading + identity, heading + digest, current + digest,
                        current.replace("2025", "2024"), current.replace(definition, "other"),
                        current.replace(MANIFEST_SHA256, "0" * 64)):
            other.write_text(invalid, encoding="utf-8")
            with self.subTest(invalid=invalid), patch.object(paper, "aggregate") as aggregate:
                with self.assertRaises(ValueError):
                    paper.main([str(self.snapshot), str(other)])
                aggregate.assert_not_called()
                self.assert_prior_files()
        with self.assertRaisesRegex(ValueError, "reference set"):
            paper.main([str(other)])

        other.write_text(current, encoding="utf-8")

        def render_index(paths, runs, agg, out, csv_runs_with_scale):
            paper.make_index(agg, out)

        with patch.object(paper, "_render_report", side_effect=render_index):
            paper.main([str(self.snapshot), str(other)])
        index = (self.out / "index.html").read_text(encoding="utf-8")
        self.assertIn("Runs included: 2", index)
        self.assertIn("AMR reference manifest (SHA-256)", index)
        self.assertIn(MANIFEST_SHA256, index)
        # The digest identifies the references. The internal ID stays in the snapshots.
        self.assertNotIn(definition, index)
        self.assertIn("The AMR model has not been scientifically calibrated.", index)
        self.assertIsNone(re.search(r"\bV[0-9]\b", index))

    def test_conflicting_sources_fail_before_aggregation(self):
        base = self.root / "simulation_summary_123456.csv"
        repeat = self.root / "simulation_summary_123456_repeat_1.csv"
        snapshot = self.root / "calibration_summary_123456_repeat_1.txt"
        for csv in (base, repeat):
            csv.write_text("time_step\n0\n", encoding="utf-8")
        for sources in ((base,), (repeat, base)):
            with self.subTest(sources=sources):
                snapshot.write_text(
                    "Calibration Snapshot\nTarget year: 2025\n"
                    + "".join(f"Simulation source CSV: {csv}\n" for csv in sources),
                    encoding="utf-8",
                )
                with patch.object(paper, "aggregate") as aggregate, patch.object(paper, "_render_report"):
                    with self.assertRaisesRegex(ValueError, "Run ID mismatch|Conflicting simulation sources"):
                        paper.main([str(snapshot)])
                    aggregate.assert_not_called()
                self.assert_prior_files()

    def test_copy_of_a_snapshot_cannot_weight_one_run_twice(self):
        source = self.root / "simulation_summary_123456.csv"
        other = self.root / "download" / self.snapshot.name
        other.parent.mkdir()
        self.snapshot.write_text(
            f"Calibration Snapshot\nTarget year: 2025\nSimulation source CSV: {source}\n",
            encoding="utf-8",
        )
        other.write_bytes(self.snapshot.read_bytes())
        for available in (False, True):
            if available:
                source.write_text("time_step\n0\n", encoding="utf-8")
            with self.subTest(available=available), patch.object(paper, "_render_report"):
                with self.assertRaisesRegex(ValueError, "Same simulation source"):
                    paper.main([str(self.snapshot), str(other)])
                self.assert_prior_files()

    def test_distinct_relative_sources_and_repeats_keep_their_own_files(self):
        paths, expected = [], []
        for directory, token in (("first", "123456"), ("first", "123456_repeat_1"), ("second", "123456")):
            folder = self.root / directory
            folder.mkdir(exist_ok=True)
            csv = folder / f"simulation_summary_{token}.csv"
            csv.write_text("time_step\n0\n", encoding="utf-8")
            # The last snapshot was renamed after download.
            name = "review-202501.txt" if directory == "second" else f"calibration_summary_{token}.txt"
            report = folder / name
            report.write_text(
                f"Calibration Snapshot\nTarget year: 2025\nSimulation source CSV: {csv.name}\n",
                encoding="utf-8",
            )
            paths.append(report)
            expected.append((csv, None))
        self.assertEqual(paper._discover_simulation_csvs_with_scale(paths), expected)

    def test_recorded_digest_keeps_each_repeat_with_its_own_csv(self):
        run = self.root / "run"
        run.mkdir()
        snapshots, csvs = [], []
        for step, token in enumerate(("123456", "123456_repeat_1")):
            csvs.append(run / f"simulation_summary_{token}.csv")
            csvs[-1].write_bytes(b"time_step\n%d\n" % step)
            snapshots.append(self.root / f"calibration_summary_{token}.txt")
            _record_verified_csv(snapshots[-1], csvs[-1])
        base, repeat = csvs
        original = repeat.read_bytes()
        companion = self.root / repeat.name

        def matched():
            with patch.object(paper, "_render_report", return_value=[]) as render:
                paper.main([*map(str, snapshots)])
            return render.call_args.args[-1]

        self.assertEqual(matched(), [(base, None), (repeat, None)])
        repeat.unlink()
        for path in (repeat, companion):
            # The base CSV has the same size, so only its digest tells it apart.
            path.write_bytes(base.read_bytes())
            with self.subTest(folder=path.parent.name), patch.object(paper, "aggregate") as aggregate:
                with self.assertRaisesRegex(ValueError, f"SHA-256 recorded in {snapshots[1].name}") as failure:
                    matched()
                self.assertIn(str(path.resolve()), str(failure.exception))
                aggregate.assert_not_called()
                self.assert_prior_files()
            path.unlink()
        # A run without any copy keeps its snapshot and only lacks daily data.
        self.assertEqual(matched(), [(base, None)])
        companion.write_bytes(original)
        self.assertEqual(matched(), [(base, None), (companion, None)])

    def test_moved_run_keeps_its_exact_csv_when_another_run_reuses_the_path(self):
        run = self.root / "run"
        run.mkdir()
        csv = run / "simulation_summary_123456.csv"
        csv.write_bytes(b"time_step\n0\n")
        _record_verified_csv(run / self.snapshot.name, csv)
        moved = run.rename(self.root / "moved")
        run.mkdir()
        csv.write_bytes(b"time_step\n1\n")
        exact = moved / csv.name

        def check_inputs(paths, runs, agg, out, csv_runs_with_scale):
            self.assertEqual(csv_runs_with_scale, [(exact, None)])
            # Figures 2A and 2B each match the supplied files to their summaries again.
            for _figure in ("2A", "2B"):
                pairs, problems = paper._f2_setting_same_run_csvs(runs, [exact])
                self.assertEqual([path for _run, path in pairs], [exact])
                self.assertEqual(problems, [])

        with (
            patch.object(paper, "_render_report", side_effect=check_inputs) as render,
            patch.object(hashlib, "file_digest", wraps=hashlib.file_digest) as digest,
        ):
            paper.main([str(moved / self.snapshot.name)])
        render.assert_called_once()
        # Each of the two files is hashed once for the whole report.
        self.assertEqual(digest.call_count, 2)

    def test_unsupported_options_cannot_become_paths(self):
        dest = self.root / "new"
        for flags in (
            ["--resistance-only"],
            ["--legacy-without-sf5"],
            ["--resistance-target-set", str(self.snapshot)],
            [f"--resistance-target-set={self.snapshot}"],
            ["--unknown", str(self.snapshot)],
            ["--out-d", str(dest)],
            ["--out-dir="],
            ["--out-dir", str(dest), f"--out-dir={dest}"],
            ["--target-ranges"],
            ["--target-ranges", "--point-targets", str(self.snapshot)],
        ):
            with self.subTest(flags=flags), patch.object(paper, "parse_files") as parse:
                errors = StringIO()
                with redirect_stderr(errors), self.assertRaises(SystemExit) as failure:
                    paper.main([str(self.snapshot), *flags])
                self.assertEqual(failure.exception.code, 2)
                self.assertIn(flags[0].split("=")[0], errors.getvalue())
                parse.assert_not_called()
                self.assertFalse(dest.exists())
                self.assert_prior_files()

    def test_one_bad_input_fails_the_whole_request(self):
        invalid = self.root / "unrelated.txt"
        invalid.write_text("Unrelated text\n", encoding="utf-8")
        for bad in (self.root / "missing.txt", self.root / "missing*.txt", self.root, invalid):
            with self.subTest(path=bad), patch.object(paper, "_render_report") as render:
                with self.assertRaises(ValueError):
                    paper.main([str(self.snapshot), str(bad)])
                render.assert_not_called()
                self.assert_prior_files()

    def test_unverified_matrix_cannot_change_an_existing_report(self):
        from .report_inputs import DATA_DIR

        matrix = self.root / DATA_DIR / "potency_audit_matrix.csv"
        matrix.parent.mkdir(parents=True)
        matrix.write_text("unreviewed input", encoding="utf-8")
        with patch.object(paper, "REPO_ROOT", self.root), patch.object(paper, "_render_report") as render:
            with self.assertRaisesRegex(ValueError, "potency_audit_matrix"):
                paper.main([str(self.snapshot)])
            render.assert_not_called()
        self.assert_prior_files()

    def test_explicit_output_must_be_new_or_empty(self):
        with patch.object(paper, "_render_report", side_effect=_render_fixture) as render:
            with self.assertRaisesRegex(ValueError, "new or empty"):
                paper.main(["--out-dir", str(self.legacy), str(self.snapshot)])
            render.assert_not_called()
            empty = self.root / "empty"
            empty.mkdir()
            for dest, flags in (
                (empty, ["--out-dir", str(empty)]),
                (self.root / "new", [f"--out-dir={self.root / 'new'}"]),
            ):
                # An option between a literal path and a matching glob must
                # select the destination once and count the snapshot once.
                paper.main([str(self.snapshot), *flags, str(self.root / "calibration_*.txt")])
                self.assertEqual((dest / "index.html").read_bytes(), b"Snapshots 1")
                self.assert_prior_files()

    def test_failed_renderer_keeps_previous_report(self):
        def fail_after_writing(*args):
            _render_fixture(*args)
            raise ValueError("late renderer failure")

        with patch.object(paper, "_render_report", side_effect=fail_after_writing):
            with self.assertRaisesRegex(ValueError, "late renderer failure"):
                paper.main([str(self.snapshot)])
        self.assertFalse((self.out / "Figures" / "example.html").exists())
        self.assert_prior_files()

    def test_item_errors_fail_the_command_and_keep_an_earlier_report(self):
        def render_with_error(*args):
            _render_fixture(*args)
            return ["Figure 1. Example: ValueError: invalid value"]

        fresh = self.root / "fresh"
        with patch.object(paper, "_render_report", side_effect=render_with_error):
            with self.assertRaisesRegex(ValueError, "(?s)was not changed.*invalid value"):
                paper.main([str(self.snapshot)])
            self.assertFalse((self.out / "Figures" / "example.html").exists())
            with self.assertRaisesRegex(ValueError, "(?s)is incomplete.*invalid value"):
                paper.main([str(self.snapshot), "--out-dir", str(fresh)])
        self.assertTrue((fresh / "Figures" / "example.html").is_file())
        self.assert_prior_files()

    def test_failed_index_publication_restores_prior_pages_and_removes_new_files(self):
        previous = self.out / "Figures" / "example.html"
        previous.write_bytes(b"prior figure")
        retired = self.out / "Figures" / "Figure_6A__resistance_trends.svg"
        retired.write_bytes(b"retired figure")
        obsolete = self.out / paper.RANGE_PAGE
        obsolete.parent.mkdir()
        obsolete.write_text("<title>Calibration target plausible ranges</title>", encoding="utf-8")
        snapshot = {p: p.read_bytes() for p in self.out.rglob("*") if p.is_file()}
        new = self.out / "Figures" / "another.html"
        replace = Path.replace

        def fail_on_new_index(path, target):
            if target == self.out / "index.html" and path.read_bytes() == b"new index":
                self.assertEqual(previous.read_bytes(), b"new figure")
                self.assertEqual(new.read_bytes(), b"additional figure")
                self.assertFalse(retired.exists())
                raise OSError("late index failure")
            return replace(path, target)

        with TemporaryDirectory(dir=self.root) as temporary:
            staging = Path(temporary)
            paper._prepare_output_dirs(staging)
            (staging / "Figures" / previous.name).write_bytes(b"new figure")
            (staging / "Figures" / new.name).write_bytes(b"additional figure")
            (staging / "index.html").write_bytes(b"new index")
            with patch.object(Path, "replace", fail_on_new_index):
                with self.assertRaisesRegex(OSError, "late index failure"):
                    paper._publish_report(staging, self.out, explicit=False)
        self.assertEqual({p: p.read_bytes() for p in self.out.rglob("*") if p.is_file()}, snapshot)
        self.assert_prior_files()

    def test_default_rerun_preserves_unrelated_and_legacy_outputs(self):
        # A former name, and a chart that this run does not produce.
        outdated = [
            self.out / "Figures" / "Supplementary_Figure_S7__active_infection_incidence_by_bacterium.html",
            self.out / "Figures" / "Figure_8__infection_death_rate_by_region.png",
        ]
        for path in outdated:
            path.write_bytes(b"earlier output")
        with patch.object(paper, "_render_report", side_effect=_render_fixture):
            paper.main([str(self.snapshot)])
        self.assertFalse([path.name for path in outdated if path.exists()])
        self.assertEqual((self.out / "index.html").read_bytes(), b"Snapshots 1")
        self.assertEqual((self.out / "Figures" / "notes.txt").read_bytes(), b"personal notes")
        self.assertEqual((self.legacy / "index.html").read_bytes(), b"prior report")
        self.assertEqual((self.legacy / "Figures" / "notes.txt").read_bytes(), b"personal notes")
        self.assertFalse((self.legacy / "Figures" / "example.html").exists())

    def test_default_rerun_retires_only_files_the_page_can_generate(self):
        (self.out / "Tables").mkdir()
        table = "Tables/T1__model_summary"
        chart = "Figures/Figure_8__infection_death_rate_by_region"
        old = "Figures/Figure_2__calibration_resistance_fit_by_bacteria_drug_class"
        panel = "Figures/Figure_2i__calibration_resistance_gram_positive"
        personal = [
            table + ".png", table + ".svg", chart + "_comparisons.csv",
            old + "_comparisons.csv", panel + "__class_comparison.csv",
        ]
        outdated = [table + ".html", chart + ".svg", old + "__class_comparison.csv", panel + "_comparisons.csv"]
        prior = "Figures/Supplementary_Figure_S9__clinical_pathways_by_bacterium"
        outdated.extend(prior + suffix for suffix in (".html", ".png", ".svg"))
        personal.append(prior + "_notes.txt")
        for name in personal + outdated:
            (self.out / name).write_bytes(name.encode())
        with patch.object(paper, "_render_report", side_effect=_render_fixture):
            paper.main([str(self.snapshot)])
        for name in personal:
            self.assertEqual((self.out / name).read_bytes(), name.encode())
        for name in outdated:
            self.assertFalse((self.out / name).exists(), name)

    def test_linked_subfolder_cannot_redirect_publication(self):
        redirect = self.out / paper.RANGE_PAGE.parent
        redirect.symlink_to(self.legacy, target_is_directory=True)
        with patch.object(paper, "_render_report", side_effect=_render_fixture):
            with self.assertRaisesRegex(ValueError, "link"):
                paper.main([str(self.snapshot)])
        self.assert_prior_files()


class ActivityCommandTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.inputs = self.root / "inputs"
        self.nested = self.inputs / "nested"
        self.nested.mkdir(parents=True)
        self.output = self.root / "plots"
        self.output.mkdir()
        self.flags = ["--csv-dir", str(self.inputs), f"--output-dir={self.output}"]
        for name in (activity.PLOT_NAME, activity.SUMMARY_NAME):
            (self.output / name).write_bytes(b"previous image")

    def assert_previous_plots(self):
        for name in (activity.PLOT_NAME, activity.SUMMARY_NAME):
            self.assertEqual((self.output / name).read_bytes(), b"previous image")
        self.assertFalse(list(self.root.glob(".activity-*")))

    def test_retained_fraction_uses_matched_activity_not_treated_counts(self):
        data = pd.DataFrame({
            "time_step": [1, 0, 1], "policy_option": [0, 0, 1],
            "a_applied_activity_sum": [1., 2., 10.],
            "a_max_possible_applied_activity_sum": [3., 2., 10.],
            "b_applied_activity_sum": [1., 1., 0.],
            "b_max_possible_applied_activity_sum": [5., 2., 0.],
            "a_infected_and_on_any_drug": [1, 1, 1],
            "a_activity_r_sum": [100., 100., 100.],
            "a_max_possible_activity_r_sum": [100., 100., 100.],
            "helicobacter_pylori_applied_activity_sum": [1., 1., 1.],
            "helicobacter_pylori_max_possible_applied_activity_sum": [1., 1., 1.],
        })
        years, values = activity._compute_overall_ratio(data)
        self.assertEqual(years.tolist(), [0., 1 / 365.])
        # Daily fractions are 3/4 and 2/8. Both fall in the centered window.
        self.assertEqual(values.tolist(), [0.5, 0.5])

    def test_unobserved_days_stay_blank_in_the_activity_band(self):
        data = np.array([[np.nan, 0., .25], [np.nan, np.nan, .75]])
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            lower, median, upper = activity._activity_bands(data)
        np.testing.assert_allclose(lower, [np.nan, 0., .275])
        np.testing.assert_allclose(median, [np.nan, 0., .5])
        np.testing.assert_allclose(upper, [np.nan, 0., .725])

    def test_overlay_keeps_run_identity_and_daily_window(self):
        data = pd.DataFrame({
            "time_step": [100, 101], "run_id": [123456, 123456],
            "a_applied_activity_sum": [1., 2.], "a_max_possible_applied_activity_sum": [2., 2.],
        })
        with self.assertRaisesRegex(ValueError, "differs from the CSV filename"):
            activity._compute_overall_ratio(data, expected_run_id=654321)
        for steps in ([100, 102], [100, 100], [100.5, 101.5]):
            with self.subTest(steps=steps), self.assertRaisesRegex(ValueError, "consecutive"):
                activity._compute_overall_ratio(data.assign(time_step=steps))
        old = data.drop(columns="time_step").assign(time_in_years=[0.274, 0.277])
        self.assertEqual(activity._compute_overall_ratio(old)[1].tolist(), [0.75, 0.75])
        with self.assertRaisesRegex(ValueError, "daily observations"):
            activity._compute_overall_ratio(old.assign(time_in_years=[0.274, 0.279]))

    def test_legacy_pairs_and_missing_denominators(self):
        for family in ("activity_r_sum", "activity_r_pure_sum"):
            data = pd.DataFrame({
                "time_step": [0], f"a_{family}": [1.],
                f"a_max_possible_{family}": [4.],
            })
            self.assertEqual(activity._compute_overall_ratio(data)[1].tolist(), [0.25])
            data[f"a_max_possible_{family}"] = 0.
            self.assertTrue(activity._compute_overall_ratio(data)[1].isna().all())
            data["a_applied_activity_sum"] = 1.
            data["a_infected_and_on_any_drug"] = 4
            with self.assertRaisesRegex(ValueError, "Missing matched"):
                activity._compute_overall_ratio(data)

    def test_mixed_activity_definitions_do_not_replace_saved_plots(self):
        for token, family in (("123456", "applied_activity_sum"), ("654321", "activity_r_sum")):
            (self.inputs / f"simulation_summary_{token}.csv").write_text(
                f"time_step,a_{family},a_max_possible_{family}\n0,1,2\n", encoding="utf-8",
            )
        with self.assertRaisesRegex(ValueError, "Different activity fields"):
            activity.main(self.flags)
        self.assert_previous_plots()

    def test_recursive_discovery_and_both_png_destinations(self):
        for token in ("123456", "123456_repeat_1"):
            (self.nested / f"simulation_summary_{token}.csv").write_text(
                "time_step,example_applied_activity_sum,example_max_possible_applied_activity_sum\n"
                "0,1,2\n1,2,3\n", encoding="utf-8",
            )
        with self.assertRaises(FileNotFoundError):
            activity.main(self.flags)
        self.assert_previous_plots()
        activity.main([*self.flags, "--recursive"])
        for name in (activity.PLOT_NAME, activity.SUMMARY_NAME):
            self.assertEqual((self.output / name).read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
            self.assertFalse((self.inputs / name).exists())

    def test_duplicate_run_ids_fail_instead_of_replacing_a_run(self):
        for folder in (self.inputs, self.nested):
            (folder / "simulation_summary_123456.csv").touch()
        with self.assertRaisesRegex(ValueError, "Duplicate run ID 123456"):
            activity.main([*self.flags, "--recursive"])
        self.assert_previous_plots()

    def test_no_plottable_runs_leave_previous_outputs_untouched(self):
        (self.inputs / "simulation_summary_123456.csv").write_text("time_step\n0\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "plottable"):
            activity.main(self.flags)
        self.assert_previous_plots()

    def test_unknown_or_ambiguous_flags_fail_before_discovery(self):
        for bad in ("--unknown", "--rec", "--output-dir=", "--csv-dir=elsewhere"):
            with self.subTest(bad=bad), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                activity.main([*self.flags, bad])
            self.assert_previous_plots()
