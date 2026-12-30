"""Report-scoped source identity and cache isolation checks."""

import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from . import make_paper_tables as paper


class ReportSourceIdentityTests(unittest.TestCase):
    def setUp(self):
        self.work = Path(self.enterContext(TemporaryDirectory())).resolve()
        self.input = self.work / "simulation_summary_654321.csv"
        self.input.write_text("n,m\n1,2\n", encoding="ascii")
        self.out = self.work / "figures"

    def test_a_replaced_source_prevents_publication_even_when_the_length_matches(self):
        with self.assertRaisesRegex(ValueError, "Source changed"):
            with paper._stable_report_sources([(self.input, None)]), paper._share_csv_columns(self.out):
                replacement = self.work / "next.csv"
                replacement.write_text("n,m\n3,4\n", encoding="ascii")
                replacement.replace(self.input)
        self.assertIsNone(paper._shared_csv.get())

    def test_replacement_blocks_the_staged_output(self):
        snapshot = self.work / "calibration_summary_654321.txt"
        snapshot.write_text(
            f"Calibration Snapshot\nSimulation source CSV: {self.input}\nTarget year: 2025\n",
            encoding="utf-8",
        )

        def replace_source(paths, runs, agg, staged, csv_runs):
            self.assertEqual(csv_runs[0][0], self.input)
            (staged / "index.html").write_text("staged", encoding="utf-8")
            replacement = self.work / "changed.csv"
            replacement.write_text("n,m\n9,8\n", encoding="ascii")
            replacement.replace(self.input)
            return []

        with patch.object(paper, "_render_report", side_effect=replace_source):
            with self.assertRaisesRegex(ValueError, "Source changed"):
                paper.main(["--out-dir", str(self.out), str(snapshot)])
        self.assertFalse(self.out.exists())
        self.assertIsNone(paper._shared_csv.get())

    def test_a_file_replaced_after_its_digest_was_checked_blocks_the_report(self):
        digest = hashlib.sha256(self.input.read_bytes()).hexdigest()
        snapshot = self.work / "calibration_summary_654321.txt"
        snapshot.write_text(
            f"Calibration Snapshot\nSimulation source CSV: {self.input}\nTarget year: 2025\n"
            f"Scoped infection-death Full CSV SHA-256: {digest}\n",
            encoding="utf-8",
        )
        aggregate = paper.aggregate

        def replace_source(runs):
            replacement = self.work / "changed.csv"
            replacement.write_text("n,m\n9,8\n", encoding="ascii")
            replacement.replace(self.input)
            return aggregate(runs)

        with (
            patch.object(paper, "aggregate", side_effect=replace_source),
            patch.object(paper, "_render_report", return_value=[]) as render,
        ):
            with self.assertRaisesRegex(ValueError, "Source changed"):
                paper.main(["--out-dir", str(self.out), str(snapshot)])
        render.assert_called_once()
        self.assertFalse(self.out.exists())

    def test_each_report_refreshes_only_its_matched_paths(self):
        other = self.work / "unused.csv"
        with (
            patch.dict(paper._CSV_HEADER_CACHE, {self.input: ("stale",), other: ("unrelated",)}),
            patch.dict(paper._FIGURE_15_ROWS_CACHE, {self.input: object(), other: object()}),
        ):
            with paper._stable_report_sources([(self.input, None)]), paper._share_csv_columns(self.out):
                self.assertNotIn(self.input, paper._CSV_HEADER_CACHE)
                self.assertNotIn(self.input, paper._FIGURE_15_ROWS_CACHE)
                self.assertEqual(paper._simulation_csv_column_names(self.input), ("n", "m"))
                self.assertEqual(paper._CSV_HEADER_CACHE[other], ("unrelated",))
                self.assertIn(other, paper._FIGURE_15_ROWS_CACHE)

    def test_cancellation_is_not_hidden_by_source_validation(self):
        with self.assertRaises(KeyboardInterrupt):
            with paper._stable_report_sources([(self.input, None)]), paper._share_csv_columns(self.out):
                self.input.unlink()
                raise KeyboardInterrupt
        self.assertIsNone(paper._shared_csv.get())

    def test_copy_budget_is_shared_across_sources(self):
        from types import SimpleNamespace
        from . import shared_csv_columns as sharing
        first = self.work / "first.csv"
        second = self.work / "second.csv"
        payload = (
            "value,count," + ",".join(f"x{i}" for i in range(4100)) + "\n"
            + ("10,20" + ",0" * 4100 + "\n") * 2
        )
        # The native writer uses LF. Preserve its byte count on Windows too.
        first.write_text(payload, encoding="ascii", newline="\n")
        second.write_text(payload, encoding="ascii", newline="\n")
        fields = ["value", "count"]
        with (
            patch.object(sharing.shutil, "disk_usage", return_value=SimpleNamespace(free=64)),
            sharing.SharedCsvColumns(lambda _: fields, self.out) as cache,
        ):
            original = cache.read(first, fields, lambda p: p.stat().st_size, mode="literal")
            self.assertEqual(original, 24)
            self.assertIsNone(cache.read(second, fields, lambda p: p.stat().st_size, mode="literal"))

    def test_same_metadata_cannot_hide_changed_content(self):
        from . import shared_csv_columns as sharing
        first = self.work / "source.csv"
        payload = "a,b," + ",".join(f"x{i}" for i in range(4100)) + "\n1,2" + ",0" * 4100 + "\n"
        first.write_text(payload, encoding="ascii", newline="\n")
        fields = ["a", "b"]
        identity = sharing.source_fingerprint(first)
        with (
            patch.object(sharing, "source_fingerprint", return_value=identity),
            sharing.SharedCsvColumns(lambda _: fields, self.out) as cache,
        ):
            self.assertIsNotNone(cache.read(first, fields, lambda p: p.read_bytes(), mode="literal"))
            first.write_text(payload.replace("\n1,2", "\n3,4"), encoding="ascii", newline="\n")
            with self.assertRaisesRegex(ValueError, "Source changed"):
                cache.verify_sources()
