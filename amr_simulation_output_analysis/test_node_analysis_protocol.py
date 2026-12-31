"""Inert fixtures for the normal node-analysis CLI and provenance exchange."""

from contextlib import ExitStack, chdir, nullcontext, redirect_stderr, redirect_stdout
from copy import deepcopy
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import signal
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

import pandas as pd

from amr_simulation_output_analysis import amr_analysis, wide_csv
from amr_simulation_output_analysis import calibration_summary as calibration
from amr_simulation_output_analysis import node_analysis_protocol as protocol
from amr_simulation_output_analysis.data_loader import DataCache, _disk_cache_config
from amr_simulation_output_analysis.plotting import detail_plots
from amr_simulation_output_analysis.plotting.detail_plots import enabled_detail_plot_names


# Exercise both reviewed consumers during a coordinated upgrade. Only
# their exact bytes may be loaded by these opt-in interoperability tests.
PAIRED_PLATFORM_CONSUMER_DIGESTS = frozenset({
    "37a2cb8f93e584a214231ebb15ba44b656061a4817d30a9ef14108bdb85b3214",
    "02097392ce135b8dbe55db2a41c2098e12efb223022c0b6fefe3244445fa7949",
})
PAIRED_PLATFORM_CONSUMER_PATH = os.environ.get("AMR_NODE_TEST_PAIRED_PLATFORM_CONSUMER")
PAIRED_INTAKE_SHA256 = "718a587e8d765ab7cd90165006d7d110df114d8ea47e29e4be3c1c093f86cca7"
PAIRED_CATALOG_SHA256 = "806bc7c279620c42c8da09cb574c375e2ad39a37ff15ffb5ebb280ad59efea40"
PAIRED_FREEZE_SHA256 = "e13611831a46aad33f0239339b4f29ae4fb3494b4fa52154a078cf114d666c55"

DEFAULT_DETAILS = {
    "incidence_of_infection",
    "death_rate_by_region",
    "microbiome_resistance_microbiome_vs_infection",
    "carrier_infection_share",
    "carriage_duration_distribution",
}


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _write_json(path, document):
    data = json.dumps(document, sort_keys=True).encode()
    path.write_bytes(data)
    return _sha(data)


class NativeArtifactIdentityTests(unittest.TestCase):
    def test_run_and_repeat_bounds_match_the_native_writer(self):
        for run, repeat, artifact, valid in (
            (1, 0, "000001", True),
            (1_000_000, 4_294_967_295, "1000000_repeat_4294967295", True),
            (0, 0, "000000", False),
            (1_000_001, 0, "1000001", False),
            (1, 4_294_967_296, "000001_repeat_4294967296", False),
            (True, 0, "000001", False),
            (1, False, "000001", False),
        ):
            with self.subTest(run=run, repeat=repeat):
                identity = {"run_id": run, "repeat_id": repeat, "artifact_id": artifact}
                self.assertEqual(protocol.matches_native_artifact(identity, artifact), valid)


class NodeAnalysisFixture(unittest.TestCase):
    artifact, run_id, repeat_id = "000017_repeat_2", 17, 2
    run_dir = "run/repo"
    build_dir = "build/repo"
    source_dir = "source-fixture"

    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.addCleanup(DataCache().clear_cache)
        self.job = Path(temporary.name).resolve()
        self.real_version = protocol.metadata.version
        self.unavailable_versions = {}
        self.csv = self.job / self.run_dir / f"simulation_summary_{self.artifact}.csv"
        self.csv.parent.mkdir(parents=True)
        self.csv.write_bytes(b"time_step,total_population,fixture_value\n0,1,7\n")
        self.run_identity = {
            "artifact_id": self.artifact, "run_id": self.run_id, "repeat_id": self.repeat_id,
        }
        self.outputs = self.job / "analysis" / self.artifact / "outputs"
        self.cache = self.outputs.with_name("cache")

    def prepare_native_handoff(self):
        self.outputs.mkdir(parents=True)
        self.cache.mkdir()
        self.paths = protocol.NodePaths.from_cli(
            str(self.csv), self.outputs, self.cache, self.job,
        )
        self.paths.receipt.parent.mkdir()
        self.config_path = self.paths.receipt.with_name("amr-v3-run-config.json")
        self.config_path.write_bytes(b"synthetic config bytes")
        self.binary = self.job / self.build_dir / "target/release/v3_full_horizon"
        self.binary.parent.mkdir(parents=True)
        self.binary.write_bytes(b"non-executable fixture bytes")

        run = {"passes": 1}
        checked = {
            "config": {"sha256": _sha(self.config_path.read_bytes()), "bytes": self.config_path.stat().st_size},
            "binary_sha256": _sha(self.binary.read_bytes()),
            "source_commit": "a" * 40, "run": run, "identity": self.run_identity.copy(),
            "model_inputs": {
                "base_identity_sha256": "b" * 64,
                "resolved_identity_sha256": "c" * 64,
                "compiled_program_root_sha256": "d" * 64,
            },
        }
        self.manifest = {
            "schema": protocol.NATIVE_SCHEMA, **deepcopy(checked),
            "outputs": {
                "full": {"name": self.csv.name, "bytes": self.csv.stat().st_size,
                         "sha256": _sha(self.csv.read_bytes()), "rows": 1, "columns": 3},
                "regional_resistance": None, "scoped_deaths": None,
            },
            "outcome": {"completed_passes": 1},
        }
        self.receipt = {
            "schema_version": "job-platform-amr-v3-execute-receipt/v1",
            "mode": "execute", "execution_mode": "v3_config",
            "status": "completed", "phase": "analysis", "analysis_status": "running",
            "model_started": True, "model_exit_code": 0, "exit_code": 0,
            "job_root": str(self.job), "run_root": str(self.csv.parent), "artifact_id": self.artifact,
            "native_manifest_path": str(self.paths.native_manifest),
            "config_sha256": checked["config"]["sha256"], "binary_sha256": checked["binary_sha256"],
            "config_check": {
                "schema": "amr.v3-run-config-check.v1", **checked,
                "planned_outputs": [self.csv.name, self.paths.native_manifest.name],
            },
        }

    def record_fixture(self):
        self.receipt["native_manifest_sha256"] = _write_json(self.paths.native_manifest, self.manifest)
        _write_json(self.paths.receipt, self.receipt)

    def fixture_package_version(self, name):
        if name in self.unavailable_versions:
            return self.unavailable_versions[name]
        return self.real_version(name)

    def run_cli(self, argv, plots, summary):
        versions = nullcontext()
        if self.unavailable_versions:
            versions = patch.object(protocol.metadata, "version", side_effect=self.fixture_package_version)
        with (
            versions,
            patch.object(amr_analysis, "PROJECT_ROOT", self.source),
            chdir(self.job),
            patch.object(amr_analysis, "create_all_plots", plots),
            patch.object(amr_analysis, "generate_calibration_summary", summary),
            redirect_stderr(io.StringIO()) as errors,
        ):
            code = amr_analysis.main(argv)
        return code, errors.getvalue()

    def render_selected_details(self, config, *, handlers=None):
        """Use real dispatch with inert renderers except the overrides under test."""
        def renderer(name):
            def render(*args):
                selected = args[1] if isinstance(args[0], pd.DataFrame) else args[0]
                directory = selected.output_dir / "fixture"
                directory.mkdir(parents=True, exist_ok=True)
                (directory / f"{name}.png").write_bytes(b"synthetic detail bytes")
            return render

        config.simulation_run_id = self.artifact
        frame = pd.DataFrame({"time_in_years": [0.0]})
        with ExitStack() as stack:
            names = {name for _, name, _ in detail_plots.DETAIL_PLOT_REGISTRY}
            for name in names:
                function = (handlers or {}).get(name, renderer(name))
                stack.enter_context(patch.object(detail_plots, name, function))
            detail_plots.create_detail_plots(frame, config)

    def run_successful_fixture(self, *, render_details=None):
        def plots(config):
            self.assertEqual(config.simulation_csv, self.csv)
            self.assertEqual(config.output_dir, self.outputs)
            self.assertEqual(_disk_cache_config().parquet_cache_path, self.cache)
            self.assertTrue(config.grouped_plots)
            self.assertCountEqual(
                enabled_detail_plot_names(config), DEFAULT_DETAILS.union(self.selection["detail"]),
            )
            frame = DataCache().get_simulation_data(
                csv_file=config.simulation_csv, use_column_subset=False,
            )
            self.assertEqual(frame["fixture_value"].tolist(), [7])
            (config.output_dir / "grouped_figure_1_fixture.png").write_bytes(b"synthetic figure bytes")
            if render_details is not None:
                render_details(frame, config)
            else:
                self.render_selected_details(config)

        def summary(config):
            self.assertEqual(config.simulation_csv, self.csv)
            report = config.output_dir / "calibration_summary_fixture.txt"
            report.write_bytes(b"synthetic summary bytes")
            return report

        code, error = self.run_cli(self.argv, plots, summary)
        self.assertEqual(code, 0, error)
        return json.loads(self.paths.status.read_bytes())


class NodeAnalysisCLIFixture(NodeAnalysisFixture):
    def setUp(self):
        super().setUp()
        self.source = self.job / self.source_dir
        self.source.mkdir(parents=True)
        self.core_versions = {}
        for name in protocol.CORE_PACKAGES:
            try:
                self.core_versions[name] = self.real_version(name)
            except protocol.metadata.PackageNotFoundError:
                self.unavailable_versions[name] = self.core_versions[name] = "0.0.0"
        self.lock = self.source / "requirements-analysis.lock"
        pins = {**self.core_versions, "fixture-helper": "1.0.0"}
        self.lock.write_bytes("".join(f"{name}=={version}\n" for name, version in pins.items()).encode())
        self.compute = self.source / "compute_global_antibiotic_activity.py"
        self.compute.write_bytes(b"# Inert source fixture. Never imported or executed.\n")
        self.reader_inputs = [self.source / "inputs/amr-config.toml", self.source / "src/simulation/population.rs"]
        for path in self.reader_inputs:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("// Inert reader fixture.\n")
        self.prepare_native_handoff()
        self.selection = {
            "enabled": True, "profile": "default", "detail": ["clinical_guideline_analysis"],
            "grouped": True, "summary": True, "overlay": False,
        }
        self.receipt.update({
            "analysis_plan": {
                "source_root": str(self.source), "input_csv": str(self.csv),
                "outputs_root": str(self.outputs), "cache_root": str(self.cache),
                "source_lock_sha256": _sha(self.lock.read_bytes()),
            },
            "analysis_environment_evidence": {
                "schema": "amr.analysis-environment-evidence.v1",
                "ready": True, "offline": True, "freeze_exact": True, "pip_check_passed": True,
                "lock_sha256": _sha(self.lock.read_bytes()),
                "python": {"version_stdout": f"Python {platform.python_version()}\n"},
                "packages": {**self.core_versions, "Fixture_Helper": {"version": pins["fixture-helper"]}},
            },
        })
        self.argv = self.select_request()

    def select_request(self, **overrides):
        """Build the recorded runner argv and plan for an inert fixture case."""
        self.selection.update(overrides)
        argv = [
            "--csv", str(self.csv), "--output-dir", str(self.outputs), "--cache-dir", str(self.cache),
            "--profile", self.selection["profile"],
        ]
        for detail in self.selection["detail"]:
            argv.extend(("--detail", detail))
        if not self.selection["grouped"]:
            argv.append("--no-grouped")
        if not self.selection["summary"]:
            argv.append("--no-summary")
        command = [sys.executable, "-B", "-m", "amr_simulation_output_analysis.amr_analysis", *argv]
        self.receipt["analysis_plan"].update(selectors=deepcopy(self.selection), argv=command)
        self.receipt["analysis_command_argv"] = command
        self.record_fixture()
        return argv

    def unexpected(self, _):
        self.fail("Analysis should not have started")


class NodeAnalysisProtocolTests(NodeAnalysisCLIFixture):
    def test_runner_cli_uses_selected_loader_and_indexes_observed_artifacts(self):
        status = self.run_successful_fixture()
        self.assertEqual(status["schema"], "amr.v3-analysis-status.v2")
        self.assertEqual(status["layout"], "amr.v3-analysis-layout.v2")
        self.assertTrue(Path(self.argv[1]).is_absolute())
        self.assertEqual(status["input"]["given_path"], self.argv[1])
        self.assertEqual(status["input"]["resolved_path"], str(self.csv))
        self.assertEqual(status["input"]["manifest_check"], f"loaded: {self.paths.native_manifest.name}")
        self.assertEqual(status["source_fingerprint"]["sha256"], _sha(self.csv.read_bytes()))
        self.assertEqual(status["run_manifest"]["sha256"], _sha(self.paths.native_manifest.read_bytes()))
        self.assertEqual(status["run_manifest"]["source_commit"], self.manifest["source_commit"])
        self.assertEqual(status["run_manifest"]["resolved_identity_sha256"], "c" * 64)
        self.assertEqual(status["analysis_source"], {
            "python": platform.python_version(), "packages": self.core_versions,
        })
        self.assertEqual({row["id"] for row in status["workflows"]}, {"grouped", "detail", "summary"})
        for row in status["workflows"]:
            self.assertEqual(row["status"], "rendered")
            self.assertIsNone(row["reason"])
            for entry in row["files"]:
                path = self.outputs / entry["relative_path"]
                self.assertEqual(str(path), entry["path"])
                self.assertEqual(path.stat().st_size, entry["bytes"])
                self.assertEqual(_sha(path.read_bytes()), entry["sha256"])
        self.assertFalse(any(self.csv.parent.glob("*.parquet")))
        self.assertIsNone(_disk_cache_config().parquet_cache_path)

        detail = next(row for row in status["workflows"] if row["id"] == "detail")
        self.assertEqual(detail["coverage"], "complete")
        self.assertCountEqual(
            [plot["id"] for plot in detail["plots"]], DEFAULT_DETAILS | set(self.selection["detail"]),
        )
        self.assertTrue(all(
            plot["status"] == "rendered" and plot["reason"] is None
            for plot in detail["plots"]
        ))
        self.assertCountEqual(
            [path for row in detail["plots"] for path in row["relative_paths"]],
            [file["relative_path"] for file in detail["files"]],
        )

    def test_mixed_default_keeps_files_and_explains_both_missing_families(self):
        handlers = {
            "create_incidence_of_infection_plots": detail_plots.create_incidence_of_infection_plots,
            "create_carriage_duration_distribution_plot": detail_plots.create_carriage_duration_distribution_plot,
        }

        def plots(config):
            self.render_selected_details(config, handlers=handlers)

        argv = self.select_request(detail=[], grouped=False, summary=False)
        with self.assertLogs("amr_analysis", level="INFO") as logs:
            code, error = self.run_cli(argv, plots, self.unexpected)
        self.assertEqual(code, 0, error)
        self.assertNotIn("Successfully created plot", "\n".join(logs.output))
        detail, = json.loads(self.paths.status.read_bytes())["workflows"]
        self.assertEqual((detail["status"], detail["coverage"]), ("rendered", "partial"))
        by_id = {row["id"]: row for row in detail["plots"]}
        self.assertCountEqual(by_id, DEFAULT_DETAILS)
        for name, text in (
            ("incidence_of_infection", "regional new-infection"),
            ("carriage_duration_distribution", "measured carriage duration"),
        ):
            self.assertIn(name, detail["reason"])
            self.assertEqual(by_id[name]["status"], "unavailable")
            self.assertIn(text, by_id[name]["reason"])
            self.assertEqual(by_id[name]["relative_paths"], [])
        self.assertEqual(len(detail["files"]), 3)
        self.assertTrue(all(
            entry["relative_path"].startswith(f"run_{self.artifact}/fixture/")
            for entry in detail["files"]
        ))

    def test_no_chart_cannot_be_rescued_by_an_empty_file_or_sidecar(self):
        def sidecar(frame, config):
            config.output_dir.mkdir(parents=True, exist_ok=True)
            (config.output_dir / "summary.csv").write_bytes(b"header")
            (config.output_dir / "empty.png").touch()

        def plots(config):
            handlers = {name: lambda *_: None for _, name, _ in detail_plots.DETAIL_PLOT_REGISTRY}
            handlers["create_carrier_infection_share_plot"] = sidecar
            self.render_selected_details(config, handlers=handlers)

        argv = self.select_request(detail=[], grouped=False, summary=False)
        code, error = self.run_cli(argv, plots, self.unexpected)
        self.assertEqual(code, 1, error)
        detail, = json.loads(self.paths.status.read_bytes())["workflows"]
        self.assertEqual((detail["status"], detail["coverage"]), ("unavailable", "unavailable"))
        self.assertTrue(all(
            row["status"] == "unavailable" and row["reason"] for row in detail["plots"]
        ))
        self.assertEqual([Path(file["path"]).name for file in detail["files"]], ["summary.csv"])

    def test_renderer_failure_preserves_prior_complete_files_and_excludes_partial_chart(self):
        def interrupted(frame, config):
            (config.output_dir / "unfinished.png").write_bytes(b"unfinished")
            raise RuntimeError("private technical detail")

        def plots(config):
            (config.output_dir / "grouped_figure_1_fixture.png").write_bytes(b"grouped")
            self.render_selected_details(config, handlers={"create_death_rate_by_region_plots": interrupted})

        code, error = self.run_cli(self.select_request(detail=[], summary=False), plots, self.unexpected)
        self.assertEqual(code, 1, error)
        grouped, detail = json.loads(self.paths.status.read_bytes())["workflows"]
        self.assertEqual(grouped["status"], "rendered")
        self.assertEqual((detail["status"], detail["coverage"]), ("failed", "failed"))
        self.assertEqual(len(detail["files"]), 1)
        self.assertNotIn("unfinished.png", json.dumps(detail))
        self.assertNotIn("private technical detail", json.dumps(detail))
        by_id = {row["id"]: row for row in detail["plots"]}
        self.assertEqual(by_id["incidence_of_infection"]["status"], "rendered")
        self.assertIn("RuntimeError", by_id["death_rate_by_region"]["reason"])
        self.assertIn("before", by_id["carriage_duration_distribution"]["reason"])

    def test_verified_reference_failures_preserve_recovery_advice(self):
        message = "Missing V3 reference. Restore the complete data directory from the same model revision."

        def reference_error(*args):
            raise protocol.ReportInputError(message)

        def plots(config):
            self.render_selected_details(config, handlers={"create_incidence_of_infection_plots": reference_error})

        code, error = self.run_cli(self.select_request(detail=[], grouped=False), plots, reference_error)
        self.assertEqual(code, 1, error)
        detail, summary = json.loads(self.paths.status.read_bytes())["workflows"]
        self.assertIn(message, detail["reason"])
        self.assertEqual(detail["plots"][0]["reason"], message)
        self.assertEqual(summary["reason"], message)

    def test_non_grouped_file_outside_dispatch_is_not_a_delivered_selection(self):
        def plots(config):
            (config.output_dir / "unrelated.png").write_bytes(b"other")

        argv = self.select_request(detail=[], grouped=False, summary=False)
        code, error = self.run_cli(argv, plots, self.unexpected)
        self.assertEqual(code, 1, error)
        detail, = json.loads(self.paths.status.read_bytes())["workflows"]
        self.assertEqual(detail["status"], "failed")
        self.assertEqual(detail["files"], [])
        self.assertTrue(all(row["reason"] for row in detail["plots"]))

    def test_default_without_global_activity_helper_runs_all_default_workflows(self):
        self.compute.unlink()
        self.argv = self.select_request(detail=[])
        status = self.run_successful_fixture()
        self.assertEqual({row["id"] for row in status["workflows"]}, {"grouped", "detail", "summary"})
        self.assertTrue(all(row["status"] == "rendered" for row in status["workflows"]))

    def assert_adapter_accepts_fixture_status(self, consumer_path):
        path = Path(consumer_path)
        adapter_bytes = path.read_bytes()
        self.assertIn(_sha(adapter_bytes), PAIRED_PLATFORM_CONSUMER_DIGESTS)
        adapter = {"__name__": "amr_node_fixture_adapter", "__file__": str(path)}
        exec(compile(adapter_bytes, str(path), "exec"), adapter)

        status = self.run_successful_fixture()
        counts = adapter["validate_v3_analysis_status"](
            status, self.manifest, self.paths.native_manifest, self.csv, self.lock,
            self.receipt["analysis_environment_evidence"],
        )
        self.assertEqual(counts, {"rendered": 3, "unavailable": 0, "failed": 0})
        declarations = adapter["v3_analysis_declared_output_artifacts"](
            status, self.paths.status, self.outputs, self.cache, self.artifact,
        )
        expected = {str(self.paths.status): _sha(self.paths.status.read_bytes())}
        expected.update({entry["path"]: entry["sha256"] for row in status["workflows"] for entry in row["files"]})
        self.assertEqual({row["source_path"]: row["sha256"] for row in declarations}, expected)

    @unittest.skipUnless(PAIRED_PLATFORM_CONSUMER_PATH, "The paired hash-bound adapter is required")
    def test_real_adapter_accepts_fixture_status_and_declares_its_artifacts(self):
        self.assert_adapter_accepts_fixture_status(PAIRED_PLATFORM_CONSUMER_PATH)

    @unittest.skipUnless(PAIRED_PLATFORM_CONSUMER_PATH, "The paired hash-bound adapter is required")
    def test_paired_adapter_accepts_helper_free_default_and_declares_its_artifacts(self):
        self.compute.unlink()
        self.argv = self.select_request(detail=[])
        self.assert_adapter_accepts_fixture_status(PAIRED_PLATFORM_CONSUMER_PATH)

    def test_all_profile_and_switches_set_existing_plot_controls(self):
        argv = self.select_request(
            profile="all", detail=["clinical_guideline_analysis", "drug_score_summary"],
            grouped=False, summary=False,
        )

        def plots(config):
            self.assertFalse(config.grouped_plots)
            self.assertTrue(config.age_distribution_by_region)
            self.assertTrue(config.drug_score_summary)
            self.assertTrue(config.global_antibiotic_activity)
            self.render_selected_details(config)

        code, error = self.run_cli(argv, plots, self.unexpected)
        self.assertEqual(code, 0, error)
        status = json.loads(self.paths.status.read_bytes())
        self.assertEqual([row["id"] for row in status["workflows"]], ["detail"])
        detail, = status["workflows"]
        rows = {row["id"]: row for row in detail["plots"]}
        self.assertEqual(detail["coverage"], "complete")
        self.assertEqual(
            rows["drug_score_summary"]["relative_paths"],
            rows["drug_score_analysis_by_bacteria"]["relative_paths"],
        )
        paths = [file["relative_path"] for file in detail["files"]]
        self.assertEqual(len(paths), len(set(paths)))
        self.assertEqual(len(paths), len(rows) - 1)

    def test_node_rejects_unknown_or_ambiguous_selectors(self):
        for extra in (
            ["--overlay"], ["--profil", "all"], ["--profile", "unknown"], ["--profile", "all"],
            ["--detail", "unregistered"], ["--detail", "clinical_guideline_analysis"],
            ["--simulation-csv", str(self.csv)],
        ):
            with self.subTest(extra=extra), self.assertRaises(SystemExit) as result:
                self.run_cli(self.argv + extra, self.unexpected, self.unexpected)
            self.assertEqual(result.exception.code, 2)

    def test_node_rejects_changed_selection_before_workflows(self):
        code, error = self.run_cli(self.argv + ["--no-summary"], self.unexpected, self.unexpected)
        self.assertEqual(code, 2)
        self.assertIn("registered selection", error)
        self.assertFalse(self.paths.status.exists())

    def test_source_lock_remains_required_for_default_before_workflows(self):
        self.compute.unlink()
        self.lock.unlink()
        code, error = self.run_cli(self.select_request(detail=[]), self.unexpected, self.unexpected)
        self.assertEqual(code, 2)
        self.assertIn("requirements-analysis.lock", error)
        self.assertNotIn("compute_global_antibiotic_activity.py", error)
        self.assertFalse(self.paths.status.exists())

    def test_global_activity_selections_refuse_missing_helper_before_workflows(self):
        self.compute.unlink()
        for profile, detail in (("default", ["global_antibiotic_activity"]), ("all", [])):
            with self.subTest(profile=profile, detail=detail):
                argv = self.select_request(profile=profile, detail=detail)
                code, error = self.run_cli(argv, self.unexpected, self.unexpected)
                self.assertEqual(code, 2)
                self.assertIn("compute_global_antibiotic_activity.py", error)
                self.assertFalse(self.paths.status.exists())

    def test_global_activity_requires_both_reader_inputs_before_workflows(self):
        for path in self.reader_inputs:
            with self.subTest(path=path):
                data = path.read_bytes()
                path.unlink()
                try:
                    argv = self.select_request(profile="all", detail=[])
                    code, error = self.run_cli(argv, self.unexpected, self.unexpected)
                    self.assertEqual(code, 2)
                    self.assertIn(path.name, error)
                    self.assertFalse(self.paths.status.exists())
                finally:
                    path.write_bytes(data)

    def test_registered_reader_imports_with_the_real_checkout(self):
        from amr_simulation_output_analysis.plotting import detail_plots
        import compute_global_antibiotic_activity as reader

        root = Path(detail_plots.__file__).resolve().parents[2]
        self.assertEqual(Path(reader.__file__).resolve().parent, root)
        path = root / "inputs/amr-config.toml"
        raw, text, days = reader._inputs(path)
        identity = reader._scientific_identity(raw, text, days)
        matrix, introductions = reader.load_activity_tables(path, identity)
        self.assertEqual((len(raw), len(text), len(introductions)), (12_135, 51, 62))
        self.assertEqual(len(matrix), 42)
        self.assertEqual(sum(len(row) for row in matrix.values()), 2_604)
        self.assertEqual(introductions, days)

    def test_explicit_global_activity_keeps_default_details_and_honors_switches(self):
        argv = self.select_request(
            detail=["global_antibiotic_activity"], grouped=False, summary=False,
        )

        def plots(config):
            self.assertFalse(config.grouped_plots)
            self.assertCountEqual(
                enabled_detail_plot_names(config), DEFAULT_DETAILS | {"global_antibiotic_activity"},
            )
            self.render_selected_details(config)

        code, error = self.run_cli(argv, plots, self.unexpected)
        self.assertEqual(code, 0, error)
        status = json.loads(self.paths.status.read_bytes())
        self.assertEqual([row["id"] for row in status["workflows"]], ["detail"])

    def test_closed_environment_rejects_non_core_package_disagreements(self):
        evidence = self.receipt["analysis_environment_evidence"]
        for changes in ({}, {"Fixture_Helper": "99.0.0"}, {
            "Fixture_Helper": "1.0.0", "fixture-unexpected": "1.0.0",
        }):
            with self.subTest(package_names=tuple(changes)):
                evidence["packages"] = {**self.core_versions, **changes}
                self.record_fixture()
                code, error = self.run_cli(self.argv, self.unexpected, self.unexpected)
                self.assertEqual(code, 2)
                self.assertIn("packages differ from the whole lock", error)
                self.assertFalse(self.paths.status.exists())

    def test_native_receipt_rejects_contradictory_or_untyped_model_results(self):
        recorded = deepcopy(self.receipt)
        for field, value in (
            ("model_started", False), ("model_started", 1), ("model_started", None),
            ("model_exit_code", 1), ("model_exit_code", False), ("model_exit_code", 0.0),
            ("model_exit_code", None), ("exit_code", 1), ("exit_code", False),
            ("exit_code", 0.0), ("exit_code", None),
        ):
            with self.subTest(field=field, value=value):
                self.receipt = deepcopy(recorded)
                if value is None:
                    del self.receipt[field]
                else:
                    self.receipt[field] = value
                self.record_fixture()
                code, error = self.run_cli(self.argv, self.unexpected, self.unexpected)
                self.assertEqual(code, 2)
                self.assertIn("successful model completion", error)
                self.assertFalse(self.paths.status.exists())

    def test_altered_selected_csv_is_rejected_even_at_same_size(self):
        self.csv.write_bytes(self.csv.read_bytes().replace(b",7", b",8"))
        code, error = self.run_cli(self.argv, self.unexpected, self.unexpected)
        self.assertEqual(code, 2)
        self.assertIn("selected bytes", error)
        self.assertFalse(self.paths.status.exists())

    def test_adapter_manifest_cannot_be_relabelled_as_native(self):
        self.manifest["producer"] = "amr-v3-launch-bootstrap"
        self.record_fixture()
        code, error = self.run_cli(self.argv, self.unexpected, self.unexpected)
        self.assertEqual(code, 2)
        self.assertIn("native run evidence", error)
        self.assertFalse(self.paths.status.exists())

    def test_native_manifest_requires_a_matching_runner_verification(self):
        self.manifest["model_inputs"]["compiled_program_root_sha256"] = "e" * 64
        self.record_fixture()
        code, error = self.run_cli(self.argv, self.unexpected, self.unexpected)
        self.assertEqual(code, 2)
        self.assertIn("differs from the runner", error)

    def test_altered_binary_and_missing_source_commit_stop_analysis(self):
        self.binary.write_bytes(b"different fixture bytes")
        code, error = self.run_cli(self.argv, self.unexpected, self.unexpected)
        self.assertEqual(code, 2)
        self.assertIn("binary digest differs", error)
        self.manifest["source_commit"] = self.receipt["config_check"]["source_commit"] = None
        self.record_fixture()
        code, error = self.run_cli(self.argv, self.unexpected, self.unexpected)
        self.assertEqual(code, 2)
        self.assertIn("requires a recorded source commit", error)

    def test_analysis_failure_indexes_no_partial_file_or_rendered_workflow(self):
        def interrupted_plots(config):
            (config.output_dir / "partial.png").write_bytes(b"unfinished fixture")
            raise RuntimeError("failure fixture")

        code, _ = self.run_cli(
            self.select_request(summary=False), interrupted_plots, self.unexpected,
        )
        self.assertEqual(code, 1)
        workflows = json.loads(self.paths.status.read_bytes())["workflows"]
        self.assertEqual([row["status"] for row in workflows], ["failed", "failed"])
        self.assertTrue(all(not row["files"] for row in workflows))

    def test_summary_failure_and_regional_cancellation_withhold_status(self):
        from . import regional_overlap

        child = Mock()
        child.poll.return_value = child.wait.return_value = -signal.SIGTERM

        def plots(config):
            regional_overlap._current.get().child = child

        summary = Mock(side_effect=ValueError("failed before consuming the regional report"))
        with self.assertRaises(SystemExit) as cancelled:
            self.run_cli(self.argv, plots, summary)
        self.assertEqual(cancelled.exception.code, 128 + signal.SIGTERM)
        summary.assert_called_once()
        child.wait.assert_called_once_with()
        child.stdout.close.assert_called_once_with()
        self.assertIsNone(regional_overlap._current.get())
        self.assertFalse(self.paths.status.exists())
        self.assertFalse((self.outputs / ".analysis-in-progress").exists())

    def assert_window_status(self, steps, run_ids, expected, reason):
        def plots(config):
            (config.output_dir / "grouped_figure_1_fixture.png").write_bytes(b"grouped")
            self.render_selected_details(config)

        with (
            patch.object(calibration, "DataCache") as cache,
            patch.object(calibration.CalibrationTargets, "load") as targets,
        ):
            targets.return_value.target_year = 2025
            cache.return_value.get_simulation_data.return_value = pd.DataFrame({
                "time_step": steps, "run_id": run_ids,
                "simulation_summary_schema_version": 17, "policy_option": 0,
            })
            cache.return_value.get_simulation_csv_path.return_value = self.csv
            code, error = self.run_cli(self.argv, plots, calibration.generate_calibration_summary)
        self.assertEqual(code, 1, error)
        workflows = {row["id"]: row for row in json.loads(self.paths.status.read_bytes())["workflows"]}
        for name in ("grouped", "detail"):
            self.assertEqual(workflows[name]["status"], "rendered")
            self.assertTrue(workflows[name]["files"])
        self.assertEqual(workflows["summary"]["status"], expected)
        self.assertIn(reason, workflows["summary"]["reason"])
        self.assertEqual(workflows["summary"]["files"], [])

    def test_continuous_short_run_summary_is_unavailable(self):
        self.assert_window_status([0, 1], [17, 17], "unavailable", "observation window")

    def test_gap_in_short_run_fails_summary(self):
        self.assert_window_status([0, 2], [17, 17], "failed", "CalibrationWindowError")

    def test_duplicate_step_in_short_run_fails_summary(self):
        self.assert_window_status([0, 0], [17, 17], "failed", "CalibrationWindowError")

    def test_mixed_run_ids_fail_summary(self):
        self.assert_window_status([0, 1], [17, 18], "failed", "NativeInputError")

    def test_uniform_wrong_run_id_fails_even_after_plot_scope(self):
        self.assert_window_status([0, 1], [18, 18], "failed", "NativeInputError")
        self.assertIsNone(protocol.verified_summary_run_id.get())

    def test_status_is_create_new_and_existing_results_survive_retries(self):
        protocol._write_status(self.paths.status, {"original": True})
        with self.assertRaises(FileExistsError):
            protocol._write_status(self.paths.status, {"original": False})
        code, _ = self.run_cli(self.argv, self.unexpected, self.unexpected)
        self.assertEqual(code, 1)
        self.assertEqual(json.loads(self.paths.status.read_bytes()), {"original": True})
        self.assertEqual(list(self.outputs.iterdir()), [self.paths.status])

    def test_cache_and_output_roots_are_bound_to_one_job(self):
        outside = self.job / "outside"
        outside.mkdir()
        argv = self.argv.copy()
        argv[argv.index(str(self.cache))] = str(outside)
        with self.assertRaises(SystemExit) as result:
            self.run_cli(argv, self.unexpected, self.unexpected)
        self.assertEqual(result.exception.code, 2)
        self.assertEqual(list(outside.iterdir()), [])

    def test_standalone_selected_csv_and_default_output_directory(self):
        self.compute.unlink()
        seen = []

        def plots(config):
            seen.append(config)
            self.assertIsNone(_disk_cache_config().parquet_cache_path)

        def summary(config):
            config.output_dir.mkdir(exist_ok=True)
            path = config.output_dir / "synthetic-result.txt"
            path.write_text("fixture", encoding="utf-8")
            return path

        with redirect_stdout(io.StringIO()):
            code, _ = self.run_cli(
                ["--simulation-csv", "fixture.csv", "--output-dir", "plots"], plots, summary,
            )
            self.assertEqual(code, 0)
            self.assertEqual(self.run_cli(["--simulation-csv", "next.csv"], plots, summary)[0], 0)
        self.assertEqual(seen[0].simulation_csv, self.job / "fixture.csv")
        self.assertEqual(seen[0].output_dir, self.job / "plots")
        self.assertEqual(seen[1].simulation_csv, self.job / "next.csv")
        self.assertEqual(seen[1].output_dir, Path("output_graphs"))
        for config in seen:
            self.assertTrue(config.grouped_plots)
            self.assertCountEqual(enabled_detail_plot_names(config), DEFAULT_DETAILS)

    def test_source_change_withholds_rendered_status(self):
        def plots(config):
            (config.output_dir / "detail.png").write_bytes(b"synthetic detail bytes")
            self.csv.write_bytes(b"changed fixture bytes")

        code, reason = self.run_cli(
            self.select_request(summary=False), plots, self.unexpected,
        )
        self.assertEqual(code, 1)
        self.assertIn("Source changed", reason)
        self.assertFalse(self.paths.status.exists())


class VerifiedNativeLayoutTests(NodeAnalysisCLIFixture):
    artifact, run_id, repeat_id = "467217", 467217, 0
    run_dir = "run"
    build_dir = "build"
    source_dir = "payload/verified-source"

    def setUp(self):
        super().setUp()
        self.compute.unlink()
        self.receipt["analysis_plan"]["paper_tables"] = True
        self.receipt["native_config_envelope"] = self.manifest["config"].copy()
        self.effective = self.csv.parent / f"amr-v3-effective-config_{self.artifact}.json"
        self.effective.write_bytes(b"synthetic effective config")
        for evidence in (self.manifest, self.receipt["config_check"]):
            evidence["effective_config"] = {
                "name": self.effective.name,
                "file": {"bytes": self.effective.stat().st_size, "sha256": _sha(self.effective.read_bytes())},
            }
            evidence["run"].update(population=20, seed=42, epoch_start=0, workers=1)
            evidence["original_run_settings"] = {
                "population_size": 20, "time_steps": 1, "fixed_seed_value": 42,
            }
        self.receipt["native_effective_config"] = deepcopy(self.manifest["effective_config"])
        self.receipt["native_run_summary"] = {
            key: deepcopy(self.manifest[key]) for key in ("run", "identity", "outputs", "outcome")
        }
        self.argv = self.select_request(detail=[])

    def test_default_uses_flat_run_and_build_with_the_verified_source(self):
        self.assertEqual(self.paths.binary, self.binary)
        self.assertEqual(self.paths.native_manifest, self.job / "run/run_manifest_467217.json")
        self.assertEqual(self.paths.receipt, self.job / "manifest/adapter-execute-receipt-467217.json")
        status = self.run_successful_fixture()
        self.assertEqual(status["csv_path"], str(self.csv))
        self.assertEqual(status["source_fingerprint"]["sha256"], _sha(self.csv.read_bytes()))
        self.assertEqual(status["run_manifest"]["identity"], self.run_identity)
        self.assertEqual(status["run_manifest"]["binary_sha256"], _sha(self.binary.read_bytes()))
        self.assertEqual(status["run_manifest"]["config_sha256"], _sha(self.config_path.read_bytes()))
        self.assertEqual({row["id"] for row in status["workflows"]}, {"grouped", "detail", "summary"})

    def assert_rejected(self, reason=None):
        code, error = self.run_cli(self.argv, self.unexpected, self.unexpected)
        self.assertEqual(code, 2, error)
        if reason:
            self.assertIn(reason, error)
        self.assertFalse(self.paths.status.exists())

    def declare_companion(self, kind):
        path = self.csv.with_name(f"{kind}_{self.artifact}.csv")
        path.write_bytes(b"fixture_value\n7\n")
        descriptor = {
            "name": path.name, "bytes": path.stat().st_size, "sha256": _sha(path.read_bytes()),
            "rows": 1, "columns": 1,
        }
        self.manifest["outputs"][kind] = descriptor
        self.receipt["native_run_summary"]["outputs"][kind] = deepcopy(descriptor)
        self.receipt["config_check"]["planned_outputs"].insert(-1, path.name)
        self.record_fixture()
        return path

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux wide reader")
    def test_parallel_verification_rejects_linked_and_mismatched_regional_files(self):
        regional = self.declare_companion("regional_resistance")
        with (
            patch.object(wide_csv, "_MIN_BYTES", 0),
            patch.object(wide_csv, "available_cpus", return_value=2),
            patch.object(wide_csv, "available_memory", return_value=1024**3),
        ):
            original = regional.rename(regional.with_suffix(".original"))
            regional.symlink_to(original)
            with patch.object(protocol.ThreadPoolExecutor, "submit") as start:
                self.assert_rejected("regular nonsymlink file")
                start.assert_not_called()
            regional.unlink()
            original.rename(regional)
            data = regional.read_bytes()
            regional.write_bytes(data.replace(b"7", b"8"))
            self.assert_rejected("selected bytes")
            regional.write_bytes(data)
            status = self.run_successful_fixture()
        self.assertNotIn("row_lengths", status["source_fingerprint"])

    def test_flat_run_requires_unchanged_declared_companions(self):
        regional = self.declare_companion("regional_resistance")
        scoped = self.declare_companion("scoped_deaths")
        for path in (regional, scoped, self.effective):
            with self.subTest(path=path):
                original = path.read_bytes()
                path.write_bytes(original[:-1] + b"!")
                self.assert_rejected("selected bytes")
                path.unlink()
                self.assert_rejected()
                path.write_bytes(original)
        self.run_successful_fixture()

    def test_flat_run_rejects_unrequested_companions_even_if_regular(self):
        for kind in ("regional_resistance", "scoped_deaths"):
            with self.subTest(kind=kind):
                path = self.csv.with_name(f"{kind}_{self.artifact}.csv")
                path.write_bytes(b"fixture_value\n7\n")
                self.assert_rejected("Undeclared native companion")
                path.unlink()

    def test_flat_run_rejects_companion_receipt_disagreements(self):
        regional = self.declare_companion("regional_resistance")
        with patch.dict(self.receipt["native_run_summary"]["outputs"], regional_resistance=None):
            self.record_fixture()
            self.assert_rejected("Native run summary differs")
        with patch.dict(self.receipt["native_effective_config"]["file"], sha256="0" * 64):
            self.record_fixture()
            self.assert_rejected("Native effective config differs")
        self.receipt["config_check"]["planned_outputs"].remove(regional.name)
        self.record_fixture()
        self.assert_rejected("output selection differs")

    def test_companion_name_must_match_selected_artifact_even_when_receipt_agrees(self):
        self.declare_companion("regional_resistance")
        for source in (self.manifest, self.receipt["native_run_summary"]):
            source["outputs"]["regional_resistance"]["name"] = "regional_resistance_999999.csv"
        self.record_fixture()
        self.assert_rejected("Unexpected native filename")

    def test_flat_run_withholds_status_if_companion_changes_during_analysis(self):
        regional = self.declare_companion("regional_resistance")

        def plots(config):
            (config.output_dir / "detail.png").write_bytes(b"synthetic detail bytes")
            regional.write_bytes(b"changed")

        code, reason = self.run_cli(self.select_request(summary=False), plots, self.unexpected)
        self.assertEqual(code, 1)
        self.assertIn("Source changed", reason)
        self.assertFalse(self.paths.status.exists())

    def test_flat_run_withholds_status_if_disabled_companion_appears(self):
        def plots(config):
            (config.output_dir / "detail.png").write_bytes(b"synthetic detail bytes")
            self.csv.with_name(f"scoped_deaths_{self.artifact}.csv").write_bytes(b"undeclared")

        code, reason = self.run_cli(self.select_request(summary=False), plots, self.unexpected)
        self.assertEqual(code, 1)
        self.assertIn("Undeclared native companion", reason)
        self.assertFalse(self.paths.status.exists())

    def test_flat_run_never_falls_back_to_a_nested_binary(self):
        misplaced = self.job / "build/run/target/release/v3_full_horizon"
        misplaced.parent.mkdir(parents=True)
        self.binary.rename(misplaced)
        self.assert_rejected()
        self.binary.write_bytes(b"substituted")
        self.assert_rejected("binary digest differs")

    def test_flat_run_rejects_receipt_identity_and_settings_drift(self):
        for key, value in (
            ("run_root", str(self.job / "run/repo")),
            ("artifact_id", "000017_repeat_2"),
            ("native_manifest_path", str(self.job / "run/run_manifest.json")),
        ):
            with self.subTest(key=key), patch.dict(self.receipt, {key: value}):
                self.record_fixture()
                self.assert_rejected("not attested")
        self.manifest["original_run_settings"]["fixed_seed_value"] = 43
        self.record_fixture()
        self.assert_rejected("differs from the runner's config check")

    def test_flat_run_rejects_changed_input_bytes(self):
        for path, reason in (
            (self.csv, "selected bytes"),
            (self.config_path, "config bytes differ"),
            (self.lock, "lock differs"),
            (self.paths.native_manifest, "not attested"),
        ):
            with self.subTest(path=path):
                original = path.read_bytes()
                path.write_bytes(original + b" ")
                self.assert_rejected(reason)
                path.write_bytes(original)

    def test_flat_run_rejects_other_source_even_when_plan_and_lock_agree(self):
        self.source = self.job / "payload/repo"
        self.source.mkdir()
        (self.source / self.lock.name).write_bytes(self.lock.read_bytes())
        self.receipt["analysis_plan"]["source_root"] = str(self.source)
        self.record_fixture()
        self.assert_rejected("source differs from the job layout")

    def test_flat_run_requires_regular_files_and_directories(self):
        for path in (
            self.paths.receipt, self.paths.native_manifest, self.binary, self.binary.parent,
            self.config_path, self.effective, self.lock, self.source,
        ):
            with self.subTest(path=path):
                moved = path.rename(path.with_suffix(".original"))
                self.assert_rejected()
                path.symlink_to(moved, target_is_directory=moved.is_dir())
                self.assert_rejected()
                path.unlink()
                moved.rename(path)
        for path in (self.csv, self.csv.parent, self.outputs, self.cache):
            with self.subTest(path=path):
                moved = path.rename(path.with_suffix(".original"))
                path.symlink_to(moved, target_is_directory=moved.is_dir())
                with self.assertRaises(SystemExit) as result:
                    self.run_cli(self.argv, self.unexpected, self.unexpected)
                self.assertEqual(result.exception.code, 2)
                path.unlink()
                moved.rename(path)

    def test_flat_run_does_not_admit_other_jobs_or_extra_depth(self):
        for directory in ("other/run", "run/one/two", "outputs", "run/../run"):
            with self.subTest(directory=directory):
                csv = self.job / directory / self.csv.name
                csv.parent.mkdir(parents=True, exist_ok=True)
                if not csv.exists():
                    csv.write_bytes(self.csv.read_bytes())
                with self.assertRaises(protocol.NodeProtocolError):
                    protocol.NodePaths.from_cli(str(csv), self.outputs, self.cache, self.job)


class PinnedDefaultPlanTests(NodeAnalysisFixture):
    @staticmethod
    def git(checkout, *args):
        return subprocess.check_output(
            ["git", "--no-optional-locks", "-c", "core.fsmonitor=false", "-C", str(checkout), *args],
            text=True,
        ).strip()

    def pinned_platform_inputs(self):
        adapter_path = Path(PAIRED_PLATFORM_CONSUMER_PATH).resolve(strict=True)
        platform_root = adapter_path.parents[4]
        pack = platform_root / "workloads/amr"
        self.assertEqual(adapter_path, pack / "adapter/bin/amr_launch_contract_helper.py")
        # Bind the two clean checkouts to the commits under test, including
        # shallow release snapshots. The interface hashes below remain fixed.
        node_root = Path(__file__).resolve().parents[1]
        for checkout, variable in (
            (platform_root, "AMR_NODE_TEST_PLATFORM_COMMIT"),
            (node_root, "AMR_NODE_TEST_MODEL_COMMIT"),
        ):
            expected = os.environ[variable]
            self.assertRegex(expected, r"^[a-f0-9]{40}$")
            self.assertEqual(self.git(checkout, "rev-parse", "HEAD"), expected)
            self.assertEqual(self.git(checkout, "status", "--porcelain", "--untracked-files=all"), "")
        for module in (amr_analysis, protocol, detail_plots):
            self.assertTrue(Path(module.__file__).resolve().is_relative_to(node_root))

        intake_path = pack / "adapter/contracts/workload-input-intake-v1.json"
        catalog_path = pack / "adapter/contracts/amr-analysis-workflow-catalog-v1.json"
        freeze_path = pack / "runtime/locks/amr-analysis-py3135.freeze.txt"
        adapter_bytes = adapter_path.read_bytes()
        self.assertIn(_sha(adapter_bytes), PAIRED_PLATFORM_CONSUMER_DIGESTS)
        self.assertEqual(_sha(intake_path.read_bytes()), PAIRED_INTAKE_SHA256)
        self.assertEqual(_sha(catalog_path.read_bytes()), PAIRED_CATALOG_SHA256)
        freeze_bytes = freeze_path.read_bytes()
        self.assertEqual(_sha(freeze_bytes), PAIRED_FREEZE_SHA256)
        adapter = {"__name__": "amr_pinned_plan_fixture_adapter", "__file__": str(adapter_path)}
        exec(compile(adapter_bytes, str(adapter_path), "exec"), adapter)
        return platform_root, pack, intake_path, catalog_path, freeze_bytes, adapter

    def materialize_default_source(self, select_payload, pack, intake_path, freeze_bytes):
        registered = self.job / "registered/repo"
        self.source = self.job / "payload/repo"
        fixtures = {
            "requirements.txt": b"# inert fixture\n",
            "requirements-analysis.lock": freeze_bytes,
            "docs/v1_current_v3_full_field_mapping.tsv": b"fixture\n",
            "amr_simulation_output_analysis/amr_analysis.py": b"# inert payload fixture, never imported\n",
            "data/fixture.csv": b"fixture\n",
        }
        for relative, content in {**fixtures, "fixture-excluded.txt": b"not retained\n"}.items():
            file = registered / relative
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_bytes(content)

        retained = select_payload(
            project_root=registered, workload_id="amr", workloads_root=pack.parent,
            analysis_enabled=self.selection["enabled"],
        )
        self.assertEqual(retained["contract_status"], "loaded")
        self.assertEqual(Path(retained["contract_path"]), intake_path)
        self.assertEqual(retained["payload_profile_id"], "analysis")
        self.assertFalse(retained["fallback_retained_all_registered_paths"])
        self.assertCountEqual(retained["retained_relative_paths"], fixtures)
        for relative in retained["retained_relative_paths"]:
            target = self.source / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes((registered / relative).read_bytes())
        self.assertFalse((self.source / "compute_global_antibiotic_activity.py").exists())
        self.lock = self.source / "requirements-analysis.lock"

    def accepted_default_plan(self, platform_root, pack, intake_path, catalog_path, freeze_bytes, adapter):
        platform_sources = platform_root / "platform/src"
        with (
            patch.object(sys, "path", [str(platform_sources), *sys.path]),
            patch.object(sys, "dont_write_bytecode", True),
            patch.dict(os.environ, {
                "JOB_PLATFORM_WORKLOADS_ROOT": str(pack.parent),
                "JOB_PLATFORM_AMR_ANALYSIS_ENV_ROOT": str(self.job / "fixture-environment"),
                "JOB_PLATFORM_AMR_ANALYSIS_WHEEL_CACHE": str(self.job / "fixture-wheels"),
            }),
        ):
            from job_platform_backend import job_runner_workload_input_intake as intake
            from job_platform_workloads.amr import analysis, submission_options
            import job_platform_paths

            for module, relative in (
                (intake, "job_platform_backend/job_runner_workload_input_intake.py"),
                (analysis, "job_platform_workloads/amr/analysis.py"),
                (submission_options, "job_platform_workloads/amr/submission_options.py"),
                (job_platform_paths, "job_platform_paths.py"),
            ):
                self.assertEqual(Path(module.__file__).resolve(), platform_sources / relative)
            self.assertEqual(analysis.catalog_path(), catalog_path)
            declaration = submission_options.submission_options()
            request_fields = submission_options.validate_submission_options({
                "declaration_id": declaration["declaration_id"],
                "values": {"analysis": dict(declaration["defaults"]["analysis"], enabled=True)},
            })["request_fields"]
            self.selection = request_fields["analysis"]
            self.assertEqual(self.selection, {
                "enabled": True, "profile": "default", "detail": [],
                "grouped": True, "summary": True, "overlay": False,
            })
            self.assertEqual(declaration["catalog_sha256"], PAIRED_CATALOG_SHA256)
            self.materialize_default_source(
                intake.select_payload_relative_paths_with_workload_input_intake,
                pack, intake_path, freeze_bytes,
            )
            profile = json.loads((pack / "adapter/profiles/amr-v3-smoke-v1.profile.json").read_bytes())
            allocation = {
                "allocation_complete": True, "accepted_cpu_count": 1, "memory_bytes": 4 * 1024**3,
            }
            paths = {
                "source_root": str(self.source), "run_root": str(self.csv.parent),
                "manifest_root": str(self.job / "manifest"),
            }
            plan = analysis.build_analysis_plan(
                job_root=self.job, source_root=self.source, run_root=self.csv.parent,
                manifest_root=Path(paths["manifest_root"]), artifact_id=self.artifact,
                input_name=self.csv.name, selection=self.selection, profile=profile,
                allocation=allocation, pack_root=pack,
            )
            request = {
                "analysis": self.selection, "identity": self.run_identity,
                "outputs": {"regional_resistance": False, "scoped_deaths": False},
            }
            return adapter["validate_v3_analysis_plan"](plan, request, self.job, paths, allocation)

    def render_default_details(self, frame, config):
        directory = config.output_dir / "run_fixture"
        directory.mkdir()
        expected = {
            handler: flag for flag, handler, call_kind in detail_plots.DETAIL_PLOT_REGISTRY
            if flag in DEFAULT_DETAILS and call_kind == "data"
        }
        self.assertCountEqual(expected.values(), DEFAULT_DETAILS)

        def emit(flag):
            def render(selected_frame, selected_config):
                self.assertIs(selected_frame, frame)
                self.assertEqual(selected_config.output_dir, config.output_dir)
                (directory / f"{flag}.png").write_bytes(b"inert selected detail bytes")
            return render

        with ExitStack() as stack:
            names = {handler for _, handler, _ in detail_plots.DETAIL_PLOT_REGISTRY}
            handlers = {
                name: stack.enter_context(patch.object(detail_plots, name, side_effect=emit(expected[name])))
                for name in expected
            }
            for name in names - expected.keys():
                stack.enter_context(patch.object(
                    detail_plots, name, side_effect=AssertionError(f"Unselected detail handler {name}"),
                ))
            detail_plots.create_detail_plots(frame, config)
        for handler in handlers.values():
            handler.assert_called_once()

    @unittest.skipUnless(PAIRED_PLATFORM_CONSUMER_PATH, "The paired platform checkout is required")
    def test_one_pinned_default_plan_from_intake_to_node_artifact_declarations(self):
        platform_root, pack, intake_path, catalog_path, freeze_bytes, adapter = self.pinned_platform_inputs()
        plan = self.accepted_default_plan(platform_root, pack, intake_path, catalog_path, freeze_bytes, adapter)
        self.assertEqual(plan["catalog_identity"]["contract_sha256"], PAIRED_CATALOG_SHA256)
        self.assertEqual(plan["source_lock_sha256"], _sha(self.lock.read_bytes()))
        self.assertEqual(plan["environment_reference"]["lock_sha256"], PAIRED_FREEZE_SHA256)
        self.prepare_native_handoff()

        # Inert package evidence from the exact freeze, without an environment install.
        package_pins = dict(line.split("==") for line in freeze_bytes.decode().splitlines())
        self.unavailable_versions = {name: package_pins[name] for name in protocol.CORE_PACKAGES}
        environment = {
            "schema": "amr.analysis-environment-evidence.v1",
            "ready": True, "offline": True, "freeze_exact": True, "pip_check_passed": True,
            "lock_sha256": plan["environment_reference"]["lock_sha256"],
            "python": {"version_stdout": f"Python {platform.python_version()}\n"},
            "packages": package_pins,
        }
        self.receipt["analysis_plan"] = plan
        self.receipt["analysis_command_argv"] = plan["argv"]
        self.receipt["analysis_environment_evidence"] = environment
        self.record_fixture()
        recorded = json.loads(self.paths.receipt.read_bytes())
        self.assertEqual(recorded["analysis_plan"], plan)
        self.assertEqual(recorded["analysis_command_argv"], plan["argv"])
        self.argv = plan["argv"][4:]
        status = self.run_successful_fixture(render_details=self.render_default_details)

        csv_sha256 = status["source_fingerprint"]["sha256"]
        self.assertEqual(csv_sha256, self.manifest["outputs"]["full"]["sha256"])
        self.assertEqual(csv_sha256, _sha(self.csv.read_bytes()))
        self.assertEqual(status["run_manifest"]["sha256"], self.receipt["native_manifest_sha256"])
        self.assertEqual(status["run_manifest"]["sha256"], _sha(self.paths.native_manifest.read_bytes()))
        self.assertEqual(status["run_manifest"]["config_sha256"], _sha(self.config_path.read_bytes()))
        self.assertEqual(status["run_manifest"]["binary_sha256"], _sha(self.binary.read_bytes()))
        self.assertEqual(status["run_manifest"]["source_commit"], self.manifest["source_commit"])

        counts = adapter["validate_v3_analysis_status"](
            status, self.manifest, self.paths.native_manifest, self.csv, self.lock, environment,
        )
        self.assertEqual(counts, {"rendered": 3, "unavailable": 0, "failed": 0})
        expected_workflow_files = {
            "grouped": {"grouped_figure_1_fixture.png"},
            "detail": {f"run_fixture/{flag}.png" for flag in DEFAULT_DETAILS},
            "summary": {"calibration_summary_fixture.txt"},
        }
        self.assertCountEqual((row["id"] for row in status["workflows"]), expected_workflow_files)
        for row in status["workflows"]:
            self.assertCountEqual(
                (file["relative_path"] for file in row["files"]), expected_workflow_files[row["id"]],
            )
            for file in row["files"]:
                self.assertEqual(file["sha256"], _sha((self.outputs / file["relative_path"]).read_bytes()))

        declarations = adapter["v3_analysis_declared_output_artifacts"](
            status, self.paths.status, self.outputs, self.cache, self.artifact,
        )
        expected_paths = {self.outputs / name for files in expected_workflow_files.values() for name in files}
        expected_paths.add(self.paths.status)
        self.assertCountEqual((row["source_path"] for row in declarations), map(str, expected_paths))
        self.assertEqual(
            {row["source_path"]: row["sha256"] for row in declarations},
            {str(path): _sha(path.read_bytes()) for path in expected_paths},
        )


if __name__ == "__main__":
    unittest.main()
