import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from . import cache_provenance
from .config import PlotConfig
from . import make_paper_tables
from . import multi_run_activity_r_plot as activity
from .plotting import detail_plots
from .run_identity import extract_run_artifact_id
from .utils import extract_simulation_run_id


class RepeatArtifactIdentityTests(unittest.TestCase):
    def test_valid_legacy_and_caller_chosen_names(self):
        for token in (
            "123456", "1000000", "123456_repeat_1", "1000000_repeat_27"
        ):
            for name in (
                token,
                f"simulation_summary_{token}.csv",
                f"calibration_summary_{token}.txt",
            ):
                with self.subTest(name=name):
                    self.assertEqual(extract_run_artifact_id(name), token)
                    self.assertEqual(extract_simulation_run_id(name), token)
        self.assertEqual(
            extract_run_artifact_id("calibration_summary_accepted_123456.txt"),
            "123456",
        )
        self.assertIsNone(extract_run_artifact_id("candidate.csv"))

    def test_malformed_repeat_and_incomplete_names_fail_closed(self):
        for name in (
            "simulation_summary_123456_repeat.csv",
            "simulation_summary_123456_repeat_0.csv",
            "simulation_summary_123456_repeat_bad.csv",
            "simulation_summary_123456_repeat_1.csv.incomplete",
            "simulation_summary_123456_repeat_1.parquet",
        ):
            with self.subTest(name=name):
                self.assertIsNone(extract_run_artifact_id(name))

    def test_multi_run_discovery_keeps_base_and_repeats_separate(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            for token in ("123456", "123456_repeat_1", "123456_repeat_2"):
                (root / f"simulation_summary_{token}.csv").write_text(
                    "marker\n", encoding="utf-8"
                )
            with patch.object(activity, "CSV_DIR", root):
                found = activity._collect_run_files()
        self.assertEqual(
            list(found),
            ["123456", "123456_repeat_1", "123456_repeat_2"],
        )

    def test_discovery_rejects_malformed_repeat_names(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "simulation_summary_123456_repeat_bad.csv").write_text(
                "bad\n", encoding="utf-8"
            )
            with patch.object(activity, "CSV_DIR", root):
                with self.assertRaisesRegex(ValueError, "valid positive _repeat_N"):
                    activity._collect_run_files()

    def test_repeat_detail_outputs_are_scoped_without_changing_base_layout(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary) / "plots"
            base = PlotConfig(output_dir=root, simulation_run_id="123456")
            repeat = PlotConfig(
                output_dir=root, simulation_run_id="123456_repeat_2"
            )
            base_dir = detail_plots._repeat_plot_config(base).output_dir
            repeat_dir = detail_plots._repeat_plot_config(repeat).output_dir
            self.assertEqual(base_dir, root)
            self.assertEqual(repeat_dir, root / "run_123456_repeat_2")
            base_dir.mkdir(parents=True)
            repeat_dir.mkdir(parents=True)
            (base_dir / "plot.png").write_bytes(b"base")
            (repeat_dir / "plot.png").write_bytes(b"repeat")
            self.assertEqual((base_dir / "plot.png").read_bytes(), b"base")
            self.assertEqual((repeat_dir / "plot.png").read_bytes(), b"repeat")

    def test_selected_source_overrides_stale_detail_identity(self):
        root = Path("plots")
        stale = PlotConfig(
            output_dir=root, simulation_run_id="999999_repeat_4"
        )
        repeat = detail_plots._repeat_plot_config(
            stale, Path("simulation_summary_123456_repeat_2.csv")
        )
        native = detail_plots._repeat_plot_config(stale, Path("candidate.csv"))
        self.assertEqual(
            repeat.output_dir, root / "run_123456_repeat_2"
        )
        self.assertEqual(repeat.simulation_run_id, "123456_repeat_2")
        self.assertEqual(native.output_dir, root)
        self.assertIsNone(native.simulation_run_id)
        self.assertEqual(stale.simulation_run_id, "999999_repeat_4")

    def test_recorded_job_never_uses_a_different_jobs_cached_csv_with_the_same_id(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            cache = root / "outputs"
            cache.mkdir()
            cached = cache / "simulation_summary_123456.csv"
            cached.write_text("unrelated run", encoding="utf-8")
            report = root / "calibration_summary_123456.txt"
            remote = root / "missing" / cached.name
            with patch.object(make_paper_tables, "SIMULATION_OUTPUTS_DIR", cache):
                report.write_text(f"Simulation source CSV: {remote}\n", encoding="utf-8")
                self.assertEqual(make_paper_tables._discover_f1_simulation_csvs([report]), [])
                report.write_text("Legacy snapshot\n", encoding="utf-8")
                self.assertEqual(make_paper_tables._discover_f1_simulation_csvs([report]), [cached])

    def test_declared_repeat_source_never_falls_back_to_base(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            outputs = root / "outputs"
            outputs.mkdir()
            base = outputs / "simulation_summary_123456.csv"
            repeat = outputs / "simulation_summary_123456_repeat_1.csv"
            base.write_text("base\n", encoding="utf-8")
            report = root / "calibration_summary_123456_repeat_1.txt"
            report.write_text(
                f"Calibration Snapshot\nSimulation source CSV: {repeat}\n",
                encoding="utf-8",
            )
            with (
                patch.object(make_paper_tables, "REPO_ROOT", root),
                patch.object(make_paper_tables, "SIMULATION_OUTPUTS_DIR", outputs),
            ):
                self.assertEqual(
                    make_paper_tables._discover_f1_simulation_csvs([report]), []
                )
                repeat.write_text("repeat\n", encoding="utf-8")
                self.assertEqual(
                    make_paper_tables._discover_f1_simulation_csvs([report]),
                    [repeat],
                )

    def test_downloaded_summary_uses_only_the_exact_readable_companion(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            token = "123456_repeat_2"
            report = root / f"calibration_summary_{token}.txt"
            local = root / f"simulation_summary_{token}.csv"
            remote = root / "server" / local.name
            remote.parent.mkdir()
            remote.write_text("original\n", encoding="utf-8")
            report.write_text(
                f"Simulation source CSV: {remote}\n"
                "Population scale factor relative to calibration targets: 2.5\n",
                encoding="utf-8",
            )
            for wrong_id in ("123456", "123456_repeat_1"):
                (root / f"simulation_summary_{wrong_id}.csv").write_text("other\n", encoding="utf-8")

            is_file = Path.is_file

            def denied(path):
                if path == remote:
                    raise PermissionError("inaccessible server path")
                return is_file(path)

            with (
                patch.object(make_paper_tables, "SIMULATION_OUTPUTS_DIR", root / "outputs"),
                patch.object(Path, "is_file", denied),
            ):
                for discover in (
                    make_paper_tables._discover_f1_simulation_csvs,
                    make_paper_tables._discover_simulation_csvs_with_scale,
                ):
                    with self.assertWarnsRegex(RuntimeWarning, "matching simulation CSV"):
                        self.assertEqual(discover([report]), [])
                    with self.assertRaises(PermissionError):
                        discover([remote])
                local.write_text("local\n", encoding="utf-8")
                with self.assertWarnsRegex(RuntimeWarning, "Cannot read"):
                    self.assertEqual(make_paper_tables._discover_f1_simulation_csvs([report]), [local])
                with self.assertWarnsRegex(RuntimeWarning, "Cannot read"):
                    self.assertEqual(
                        make_paper_tables._discover_simulation_csvs_with_scale([report]),
                        [(local, 2.5)],
                    )
            self.assertEqual(make_paper_tables._discover_f1_simulation_csvs([report]), [remote])

    def test_cache_context_distinguishes_same_content_repeat_sources(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            base = root / "simulation_summary_123456.csv"
            repeat = root / "simulation_summary_123456_repeat_1.csv"
            base.write_bytes(b"same")
            repeat.write_bytes(b"same")
            left = cache_provenance.cache_context(
                cache_provenance.source_fingerprint(base), "raw", {}
            )
            right = cache_provenance.cache_context(
                cache_provenance.source_fingerprint(repeat), "raw", {}
            )
        self.assertNotEqual(left, right)


if __name__ == "__main__":
    unittest.main()
