"""Synthetic chart inputs covering the native/legacy boundary and shared caches."""

from contextlib import redirect_stderr, redirect_stdout
import hashlib
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import matplotlib.pyplot as plt
import pandas as pd

import amr_simulation_output_analysis as analysis
from . import amr_analysis, cache_provenance, calibration_summary, data_loader
from . import node_analysis_protocol as protocol, plot_provenance as provenance
from .cache_provenance import SourceChangedError, source_fingerprint
from .test_detail_column_selection import profile_flags
from .test_node_analysis_protocol import NodeAnalysisCLIFixture


POLYPHARMACY = {"people_on_1_drug", "people_on_2_drugs", "people_on_3plus_drugs"}
HOSPITAL_SUM = "acinetobacter_baumannii_sum_any_r_hospital_sulfanilamide"
HOSPITAL_POSITIVE = "acinetobacter_baumannii_infected_with_any_r_positive_hospital_sulfanilamide"
COMMUNITY_POSITIVE = "acinetobacter_baumannii_infected_with_any_r_positive_community_sulfanilamide"


class MappingTests(unittest.TestCase):
    def test_exact_release_mapping(self):
        names, unavailable = provenance._full_schema()
        # Header identity from ops/bench/validate_v3_current_full_output.py.
        self.assertEqual(
            hashlib.sha256((",".join(names) + "\n").encode()).hexdigest(),
            "8d61b26aff815230dd34ec9e6c9aa87411c8545c2e84b7b254c3d625f0965a36",
        )
        self.assertEqual(len(unavailable), 4285)
        self.assertTrue(POLYPHARMACY <= unavailable)
        self.assertIn("taking_two_drugs_count", names)
        self.assertNotIn("taking_two_drugs_count", unavailable)

    def test_default_projection_omits_only_hospital_sums_with_both_snapshot_counts(self):
        names, _ = provenance._full_schema()
        flags = profile_flags("default")
        original = data_loader._requested_source_columns(names, True, False, flags)
        projected = data_loader._requested_source_columns(
            names, True, False, flags, omit_hospital_sums=True,
        )
        keep = set(projected)
        omitted = set(original) - keep
        self.assertEqual(omitted, {name for name in names if "_sum_any_r_hospital_" in name})
        self.assertEqual(projected, [name for name in original if name not in omitted])
        self.assertIn(HOSPITAL_SUM, omitted)
        for name in omitted:
            bacterium, drug = name.split("_sum_any_r_hospital_")
            self.assertIn(f"{bacterium}_sum_any_r_{drug}", keep)
            self.assertIn(f"{bacterium}_infected_with_any_r_positive_hospital_{drug}", keep)
            self.assertIn(f"{bacterium}_infected_with_any_r_positive_community_{drug}", keep)
            self.assertNotIn(f"hospital_{drug}_currently_on_drug", keep)


class PlotProvenanceTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()
        self.csv = self.root / "simulation_summary_000017_repeat_2.csv"
        self.manifest = self.root / "run_manifest_000017_repeat_2.json"
        self.cache = data_loader.DataCache()
        self.cache.clear_cache()
        self.addCleanup(self.cache.clear_cache)
        self.addCleanup(plt.close, "all")

        # Keep integration tests small while using real names and classifications.
        names, unavailable = provenance._full_schema()
        selected = POLYPHARMACY | {
            "time_step", "simulation_summary_schema_version", "policy_option", "run_id",
            "total_population", "number_in_hospital", "number_severely_immunosuppressed",
            "total_currently_infected", "infected_10_days_count", "infected_21_days_count",
            "total_with_resistance", "taking_two_drugs_count", "total_deaths",
            "currently_taking_drug_count", HOSPITAL_SUM, HOSPITAL_POSITIVE, COMMUNITY_POSITIVE,
        }
        self.columns = [
            name for name in names if name in selected or "_carriage_duration_days_" in name
        ]
        self.enterContext(patch.object(provenance, "_SCHEMA_COLUMNS", len(self.columns)))
        self.enterContext(patch.object(
            provenance, "_full_schema", return_value=(tuple(self.columns), unavailable),
        ))
        self.write_fixture()
        self.config = analysis.PlotConfig(
            output_dir=self.root, simulation_csv=self.csv,
            carriage_duration_distribution=True, drop_raw_data_after_preprocess=False,
        )
        for index in range(1, 13):
            setattr(self.config, f"create_grouped_figure_{index}", index in {1, 5, 9})

    def write_fixture(self, schema=7, runs=(17, 17), population=10, *, last=None):
        rows = [",".join(self.columns)]
        for index, run in enumerate(runs):
            values = dict(time_step=index, simulation_summary_schema_version=schema,
                          run_id=run, total_population=population, total_currently_infected=1)
            if last is not None and index == len(runs) - 1:
                values.update(last)
            rows.append(",".join(str(values.get(name, 0)) for name in self.columns))
        raw = ("\n".join(rows) + "\n").encode()
        self.csv.write_bytes(raw)
        self.record = {
            "schema": protocol.NATIVE_SCHEMA,
            "identity": {"artifact_id": "000017_repeat_2", "run_id": 17, "repeat_id": 2},
            "outputs": {"full": {
                "name": self.csv.name, "columns": len(self.columns), "rows": len(runs),
                "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
            }},
        }
        self.manifest.write_text(json.dumps(self.record))

    def identify(self):
        return provenance.native_plot_columns(self.csv, source_fingerprint(self.csv), self.columns)

    def test_activity_reuses_the_verified_manifest_without_reopening_the_csv(self):
        self.record["model_inputs"] = {"resolved_identity_sha256": "d" * 64}
        self.manifest.write_text(json.dumps(self.record))
        with provenance.standalone_plot_source(self.csv):
            with patch.object(provenance, "_standalone_source", side_effect=AssertionError("reread")):
                self.assertEqual(provenance.activity_input_identity(self.csv), "d" * 64)
        self.manifest.unlink()
        self.assertIsNone(provenance.activity_input_identity(self.csv))

    def test_verified_default_projection_survives_warm_reads_and_supplies_snapshot(self):
        try:
            import pyarrow  # noqa: F401
        except ImportError:
            self.skipTest("Optional Parquet cache requires pyarrow")
        flags = profile_flags("default")
        self.config.drop_raw_data_after_preprocess = True
        original = self.csv.read_bytes()
        with (
            patch.object(data_loader, "_read_simulation_subset", wraps=data_loader._read_simulation_subset) as reads,
            patch.object(data_loader, "preprocess_data", side_effect=lambda frame, **kw: frame.copy()) as preprocess,
            patch.object(protocol, "_digest", wraps=protocol._digest) as digests,
        ):
            for _ in range(2):
                self.cache.clear_cache()
                with provenance.standalone_plot_source(self.csv):
                    raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
                    plotted = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
                    self.assertIsNone(self.cache._simulation_data)
                    benchmark = self.cache.get_simulation_data(self.csv)
                snapshot = self.cache.get_simulation_data(self.csv)
                self.assertIs(snapshot, benchmark)
                for frame in (raw, plotted, snapshot):
                    self.assertNotIn(HOSPITAL_SUM, frame)
                    self.assertIn(HOSPITAL_POSITIVE, frame)
                    self.assertIn(COMMUNITY_POSITIVE, frame)
                self.assertTrue(POLYPHARMACY <= set(snapshot))
                self.assertTrue(POLYPHARMACY.isdisjoint(plotted))
            self.assertEqual(digests.call_count, 2)
            reads.assert_called_once()
            preprocess.assert_called_once()

            # Identical columns on disk do not prove a native producer.
            self.cache.clear_cache()
            self.manifest.unlink()
            legacy = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
            self.assertIn(HOSPITAL_SUM, legacy)
            self.assertEqual(reads.call_count, 2)
            self.assertEqual(self.csv.read_bytes(), original)

    def test_preprocessing_uses_current_projection_when_entering_verified_plots(self):
        flags = profile_flags("default")
        ordinary = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
        self.assertIn(HOSPITAL_SUM, ordinary)
        with (
            provenance.standalone_plot_source(self.csv),
            patch.object(data_loader, "preprocess_data", side_effect=lambda frame, **kw: frame.copy()),
        ):
            plotted = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            self.assertNotIn(HOSPITAL_SUM, plotted)
            self.assertIn(HOSPITAL_POSITIVE, plotted)
            self.assertTrue(POLYPHARMACY.isdisjoint(plotted))
            self.assertIs(plotted, self.cache.get_preprocessed_data(for_plots=True))
        self.assertIn(HOSPITAL_SUM, self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags))

    def test_snapshot_projection_does_not_leak_into_ordinary_or_legacy_preprocessing(self):
        flags = profile_flags("default")
        for legacy in (False, True):
            with self.subTest(legacy=legacy):
                self.cache.clear_cache()
                with provenance.standalone_plot_source(self.csv):
                    self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
                    benchmark = self.cache.get_simulation_data(self.csv)
                self.assertNotIn(HOSPITAL_SUM, benchmark)
                self.assertIs(benchmark, self.cache.get_simulation_data(self.csv))
                self.config.legacy_v1 = legacy
                if legacy:
                    self.manifest.unlink()
                with (
                    patch.object(data_loader, "_read_parquet_cache", return_value=None),
                    patch.object(data_loader, "preprocess_data", side_effect=lambda frame, **kw: frame.copy()),
                ):
                    ordinary = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=legacy)
                    self.assertIn(HOSPITAL_SUM, ordinary)
                    self.assertTrue(POLYPHARMACY <= set(ordinary))
                    self.assertIs(ordinary, self.cache.get_preprocessed_data(
                        plot_config=self.config, for_plots=legacy,
                    ))

    def test_snapshot_only_custom_hospital_and_all_requests_retain_hospital_sums(self):
        flags = profile_flags("default")
        for selection in (
            [], ["carriage_duration_distribution"], flags + ["mean_any_r_by_drug_for_each_bacteria_hospital"],
            profile_flags("all"),
        ):
            with self.subTest(selection=selection), provenance.standalone_plot_source(self.csv):
                self.cache.clear_cache()
                raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=selection)
                self.assertIn(HOSPITAL_SUM, raw)
        with provenance.standalone_plot_source(self.csv):
            raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
            self.assertNotIn(HOSPITAL_SUM, raw)
        self.assertIn(HOSPITAL_SUM, self.cache.get_simulation_data(self.csv, force_reload=True))

    def test_legacy_version_and_partial_header_keep_fallback_and_validation_errors(self):
        flags = profile_flags("default")
        for schema, missing, reason in ((5, None, "schema version"), (7, COMMUNITY_POSITIVE, "header")):
            with self.subTest(schema=schema, missing=missing):
                if missing:
                    self.columns[self.columns.index(missing)] = "historical_field"
                self.write_fixture(schema=schema)
                with provenance.standalone_plot_source(self.csv):
                    raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
                    self.assertIn(HOSPITAL_SUM, raw)
                    with self.assertRaisesRegex(provenance.NativeInputError, reason):
                        self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)

    def test_verified_projection_rejects_new_bytes_even_with_same_file_metadata(self):
        flags = profile_flags("default")
        original = source_fingerprint(self.csv)

        def same_tick(path):
            return original if path == self.csv else source_fingerprint(path)

        with (
            patch.object(data_loader, "source_fingerprint", same_tick),
            patch.object(provenance, "source_fingerprint", same_tick),
            patch.object(cache_provenance, "source_fingerprint", same_tick),
        ):
            for population in (10, 11):
                self.write_fixture(population=population)
                with provenance.standalone_plot_source(self.csv):
                    frame = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
                    self.assertEqual(frame["total_population"].tolist(), [population] * 2)
                    self.assertNotIn(HOSPITAL_SUM, frame)

            # The benchmark has no detail flags. A new verified workflow must
            # not inherit the old plot's projection from an identical stat().
            self.cache.get_simulation_data(self.csv)
            with patch.object(protocol, "_digest", wraps=protocol._digest) as digests:
                for population in (12, 13, 14):
                    self.write_fixture(population=population)
                    if population == 14:
                        # Check the disk cache separately from the singleton.
                        self.cache.clear_cache()
                    with provenance.standalone_plot_source(self.csv):
                        snapshot = self.cache.get_simulation_data(self.csv)
                        self.assertIs(snapshot, self.cache.get_simulation_data(self.csv))
                    self.assertEqual(snapshot["total_population"].tolist(), [population] * 2)
                    self.assertIn(HOSPITAL_SUM, snapshot)
                self.assertEqual(digests.call_count, 3)

    def test_native_plots_show_unavailable_panel_and_preserve_real_zeros(self):
        self.check_rendered_availability("compatibility")

    def test_renamed_csv_hides_unknown_measurements_in_rendered_panels(self):
        self.csv = self.csv.rename(self.root / "download.csv")
        self.config.simulation_csv = self.csv
        self.check_rendered_availability("Unverified preview")

    def check_rendered_availability(self, message):
        original = self.csv.read_bytes()
        annotations = []
        independent_panel = []

        def capture(path, **kwargs):
            if Path(path).name.startswith("grouped_figure_5"):
                axes = plt.gcf().axes
                for index in (0, 1, 3):
                    self.assertFalse(axes[index].axison)
                self.assertTrue(axes[2].axison)
                independent_panel.extend(line.get_label() for line in axes[2].lines)
            if Path(path).name.startswith("grouped_figure_9"):
                panel = plt.gcf().axes[1]
                annotations.extend(text.get_text() for text in panel.texts)
                self.assertFalse(panel.collections)

        with (
            patch.object(data_loader, "is_polars_available", return_value=False),
            patch.object(plt, "savefig", side_effect=capture),
            patch.object(analysis, "create_detail_plots") as dispatch,
            self.assertLogs(provenance.logger, level="WARNING") as warnings,
        ):
            analysis.create_all_plots(self.config)
        self.assertIn("Polypharmacy data\nnot available", annotations)
        self.assertTrue(any(label.startswith("Currently On Drug") for label in independent_panel))
        self.assertTrue(any(label.startswith("Currently Infected") for label in independent_panel))
        self.assertIn(message, warnings.output[0])
        frame = dispatch.call_args.args[0]
        self.assertTrue(POLYPHARMACY.isdisjoint(frame.columns))
        self.assertFalse(any("_carriage_duration_" in name for name in frame.columns))
        self.assertEqual(frame["taking_two_drugs_count"].tolist(), [0, 0])
        self.assertEqual(self.csv.read_bytes(), original)

    @unittest.skipUnless(data_loader.POLARS_AVAILABLE, "Polars unavailable")
    def test_polars_receives_only_available_source_columns(self):
        self.cache.get_simulation_data(self.csv, enabled_detail_plots=["carriage_duration_distribution"])
        with patch.object(
            data_loader, "preprocess_with_polars", wraps=data_loader.preprocess_with_polars,
        ) as backend:
            result = self.cache.get_preprocessed_data(for_plots=True)
        source = backend.call_args.args[0]
        self.assertTrue(POLYPHARMACY.isdisjoint(source.columns))
        self.assertFalse(any("_carriage_duration_" in name for name in source.columns))
        self.assertEqual(result["taking_two_drugs_count"].tolist(), [0, 0])

    def test_calibration_projects_raw_plot_cache_after_preprocessing_releases_memory(self):
        try:
            import pyarrow  # noqa: F401
        except ImportError:
            self.skipTest("Optional Parquet cache requires pyarrow")
        detail = ["carriage_duration_distribution"]
        raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=detail)
        extra = [name for name in raw.columns if "_carriage_duration_days_" in name]
        self.assertTrue(extra)
        expected = raw.drop(columns=extra)
        path = self.csv.with_suffix(".subset.parquet")
        original = path.read_bytes()
        self.config.drop_raw_data_after_preprocess = True
        plotted = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
        self.assertTrue(POLYPHARMACY.isdisjoint(plotted.columns))
        self.assertIsNone(self.cache._simulation_data)

        with patch.object(data_loader, "load_simulation_data", side_effect=AssertionError("CSV reread")):
            summary = self.cache.get_simulation_data(self.csv)
        self.assertTrue(POLYPHARMACY <= set(summary.columns))
        self.assertEqual(list(summary.columns), list(expected.columns))
        self.assertTrue(summary.equals(expected))
        self.assertEqual(path.read_bytes(), original)

    def test_same_csv_switches_between_native_legacy_and_summary_views(self):
        with (
            patch.object(data_loader, "is_polars_available", return_value=False),
            patch.object(data_loader, "preprocess_data", side_effect=lambda frame, **kw: frame.copy()),
        ):
            raw = self.cache.get_simulation_data(self.csv)
            native = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            self.assertTrue(POLYPHARMACY.isdisjoint(native.columns))
            self.assertTrue(POLYPHARMACY <= set(raw.columns))
            self.assertIs(raw, self.cache.get_simulation_data(self.csv))
            ordinary = self.cache.get_preprocessed_data()
            self.assertTrue(POLYPHARMACY <= set(ordinary.columns))
            self.cache.clear_cache()
            self.cache.get_simulation_data(self.csv)
            again = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            self.assertTrue(POLYPHARMACY.isdisjoint(again.columns))
            self.manifest.unlink()
            with self.assertLogs(provenance.logger, level="WARNING") as warnings:
                preview = self.cache.get_preprocessed_data(for_plots=True)
            self.assertIn("Unverified preview", warnings.output[0])
            self.assertTrue(POLYPHARMACY.isdisjoint(preview.columns))
            self.config.legacy_v1 = True
            legacy = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            self.assertTrue(POLYPHARMACY <= set(legacy.columns))
            self.assertEqual(legacy["people_on_1_drug"].tolist(), [0, 0])
            for clear in (False, True):
                if clear:
                    self.cache.clear_cache()
                    self.cache.get_simulation_data(self.csv)
                again = self.cache.get_preprocessed_data(for_plots=True)
                self.assertTrue(POLYPHARMACY.isdisjoint(again.columns))
                self.assertIn("taking_two_drugs_count", again)
            self.manifest.write_text(json.dumps({"schema": "legacy"}))
            self.assertIsNone(self.identify())

    def test_partial_export_preserves_measured_counts_only_by_default(self):
        fields = ["time_step", "taking_two_drugs_count", "people_on_1_drug", "index"]
        with self.assertLogs(provenance.logger, level="WARNING"):
            hidden = provenance.unavailable_plot_fields(fields, None, legacy_v1=False)
        self.assertEqual(hidden, {"people_on_1_drug"})
        self.assertFalse(provenance.unavailable_plot_fields(fields, None, legacy_v1=True))

    def test_legacy_cli_selects_standalone_plots_only(self):
        self.manifest.unlink()
        args = ["--simulation-csv", str(self.csv), "--output-dir", str(self.root), "--legacy-v1"]
        with (
            patch.object(amr_analysis, "create_all_plots") as plots,
            patch.object(amr_analysis, "generate_calibration_summary", return_value=self.csv),
            redirect_stdout(StringIO()),
        ):
            self.assertEqual(amr_analysis.main(args), 0)
        self.assertTrue(plots.call_args.args[0].legacy_v1)
        with self.assertRaises(SystemExit), redirect_stderr(StringIO()) as error:
            amr_analysis.main(["--csv", str(self.csv), "--legacy-v1"])
        self.assertIn("only available with --simulation-csv", error.getvalue())

    def test_legacy_choice_cannot_override_verified_native_input(self):
        with (
            patch.object(amr_analysis, "generate_calibration_summary") as snapshot,
            patch.object(amr_analysis, "create_all_plots") as plots,
            redirect_stdout(StringIO()) as output,
        ):
            code = amr_analysis.main(["--simulation-csv", str(self.csv), "--legacy-v1"])
        self.assertEqual(code, 1)
        self.assertIn("verified V3 manifest", output.getvalue())
        snapshot.assert_not_called()
        plots.assert_not_called()

    def test_invalid_native_identity_stops_both_reports_before_loading(self):
        self.record["identity"]["repeat_id"] = 1
        self.manifest.write_text(json.dumps(self.record))
        with (
            patch.object(amr_analysis, "create_all_plots") as plots,
            patch.object(amr_analysis, "generate_calibration_summary") as summary,
            redirect_stdout(StringIO()) as output,
        ):
            code = amr_analysis.main(["--simulation-csv", str(self.csv)])
        self.assertEqual(code, 1)
        self.assertIn(self.manifest.name, output.getvalue())
        plots.assert_not_called()
        summary.assert_not_called()

    def test_later_native_rows_fail_before_preprocessing_and_snapshot_selection(self):
        for name, bad in (
            ("simulation_summary_schema_version", 5), ("simulation_summary_schema_version", ""),
            ("policy_option", 2), ("policy_option", "False"), ("run_id", 17.0000001),
        ):
            with self.subTest(field=name, bad=bad):
                self.cache.clear_cache()
                self.write_fixture(last={name: bad})
                with (
                    provenance.standalone_plot_source(self.csv),
                    patch.object(data_loader, "preprocess_data") as prep,
                ):
                    raw = self.cache.get_simulation_data(self.csv)
                    self.assertIn("simulation_summary_schema_version", raw)
                    with self.assertRaisesRegex(provenance.NativeInputError, name):
                        self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
                    prep.assert_not_called()
                with (
                    patch.object(calibration_summary.CalibrationTargets, "load"),
                    self.assertRaisesRegex(provenance.NativeInputError, name),
                ):
                    calibration_summary._gather_calibration_context(self.config, expected_run_id=17)

    def test_memory_and_disk_preprocessing_hits_recheck_all_rows(self):
        with (
            provenance.standalone_plot_source(self.csv),
            patch.object(data_loader, "preprocess_data", side_effect=lambda df, **kw: df.copy()),
        ):
            self.cache.get_simulation_data(self.csv)
            plotted = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            plotted.loc[1, "policy_option"] = 2
            with self.assertRaisesRegex(provenance.NativeInputError, "policy_option"):
                self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            self.cache.clear_cache()
            with (
                patch.object(data_loader, "_read_parquet_cache", return_value=plotted) as read,
                patch.object(data_loader.DataCache, "_load_raw_request", side_effect=AssertionError("reread")),
                self.assertRaisesRegex(provenance.NativeInputError, "policy_option"),
            ):
                self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            self.assertEqual(read.call_count, 1)

    def test_previews_and_historical_policies_keep_their_own_contract(self):
        self.write_fixture(schema=4, last={"policy_option": 2})
        self.manifest.unlink()
        with patch.object(data_loader, "preprocess_data", side_effect=lambda df, **kw: df.copy()):
            preview = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            self.assertTrue(POLYPHARMACY.isdisjoint(preview))
            self.config.legacy_v1 = True
            historical = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
            self.assertTrue(POLYPHARMACY <= set(historical))
            self.assertEqual(historical["policy_option"].tolist(), [0, 2])
        provenance.check_run_rows(pd.DataFrame({"time_step": [0, 1]}))

    def test_direct_preprocessing_and_plot_dispatch_reject_cross_run_windows(self):
        rows = pd.DataFrame({"run_id": [17, 18], "policy_option": [0, 0], "time_step": [0, 1]})
        with patch.object(data_loader, "is_polars_available", side_effect=AssertionError("backend reached")):
            for action in (analysis.preprocess_data, analysis.create_grouped_plots, analysis.create_detail_plots):
                with self.subTest(action=action.__name__), self.assertRaisesRegex(ValueError, "run IDs"):
                    if action is analysis.preprocess_data:
                        action(rows)
                    else:
                        action(rows, self.config)

    def test_standalone_snapshot_reuses_manifest_identity_after_plot_scope(self):
        with (
            patch.object(amr_analysis, "create_all_plots"),
            patch.object(amr_analysis, "generate_calibration_summary", return_value=self.csv) as summary,
            patch.object(protocol, "_digest", wraps=protocol._digest) as digest,
            redirect_stdout(StringIO()),
        ):
            self.assertEqual(amr_analysis.main(["--simulation-csv", str(self.csv)]), 0)
        self.assertEqual(summary.call_args.kwargs["expected_run_id"], 17)
        digest.assert_called_once_with(self.csv)

    def test_mixed_run_rows_do_not_fall_through_to_summary(self):
        self.write_fixture(runs=(17, 18))
        with (
            patch.object(amr_analysis, "generate_calibration_summary") as summary,
            redirect_stdout(StringIO()) as output,
        ):
            code = amr_analysis.main(["--simulation-csv", str(self.csv), "--output-dir", str(self.root)])
        self.assertEqual(code, 1)
        self.assertIn("run IDs", output.getvalue())
        summary.assert_not_called()
        self.assertIsNone(protocol.verified_plot_source.get())

    def declare_regional_companion(self):
        companion = self.root / "regional_resistance_000017_repeat_2.csv"
        data = b"time_step,run_id\n0,17\n"
        self.record["outputs"]["regional_resistance"] = {
            "name": companion.name, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest(),
        }
        self.manifest.write_text(json.dumps(self.record))
        return companion, data

    def test_snapshot_only_rejects_wrong_repeat_and_changed_companion_before_loading(self):
        companion, data = self.declare_regional_companion()
        for repeat, content, mismatch in (
            (3, data, self.manifest.name),
            (2, data.replace(b"17", b"18"), companion.name),
        ):
            with self.subTest(repeat=repeat), redirect_stderr(StringIO()) as errors:
                self.record["identity"]["repeat_id"] = repeat
                self.manifest.write_text(json.dumps(self.record))
                companion.write_bytes(content)
                with patch.object(calibration_summary, "generate_calibration_summary") as summary:
                    code = calibration_summary.main(["--simulation-csv", str(self.csv), "--output-dir", str(self.root)])
                self.assertEqual(code, 1)
                self.assertIn(mismatch, errors.getvalue())
                summary.assert_not_called()

    def test_snapshot_only_checks_all_run_ids_and_hashes_each_input_once(self):
        self.write_fixture(runs=(17, 18))
        companion, data = self.declare_regional_companion()
        companion.write_bytes(data)
        with (
            patch.object(protocol, "_digest", wraps=protocol._digest) as digest,
            patch.object(calibration_summary.CalibrationTargets, "load"),
            redirect_stderr(StringIO()) as errors,
        ):
            code = calibration_summary.main(["--simulation-csv", str(self.csv), "--output-dir", str(self.root)])
        self.assertEqual(code, 1)
        self.assertIn("run IDs", errors.getvalue())
        self.assertEqual([call.args[0] for call in digest.call_args_list], [self.csv, companion])
        self.assertFalse(list(self.root.glob("calibration_summary_*.txt")))

    def test_companion_verification_preserves_optional_and_main_only_inputs(self):
        companion, data = self.declare_regional_companion()
        # A partial download can still plot the main file.
        with provenance.standalone_plot_source(self.csv):
            self.assertEqual(self.identify().run_id, 17)
        companion.write_bytes(data)
        with patch.object(protocol, "_digest", wraps=protocol._digest) as digest:
            with provenance.standalone_plot_source(self.csv):
                self.assertEqual(self.identify().run_id, 17)
            # The large main CSV is hashed once. The companion is checked
            # at initial selection and again before summary consumption.
            self.assertEqual([call.args[0] for call in digest.call_args_list], [self.csv, companion, companion])

        with self.assertRaisesRegex(SourceChangedError, companion.name):
            with provenance.standalone_plot_source(self.csv):
                companion.write_bytes(data.replace(b"17", b"18"))
        self.assertIsNone(protocol.verified_plot_source.get())
        with self.assertRaisesRegex(provenance.NativeInputError, companion.name):
            with provenance.standalone_plot_source(self.csv):
                self.fail("Wrong companion hash admitted")
        self.manifest.unlink()
        self.assertIsNone(provenance.standalone_run_id(self.csv))
        with provenance.standalone_plot_source(self.csv):
            self.assertIsNone(self.identify())

    def test_native_claim_requires_exact_identity_and_bytes(self):
        for key, invalid in (
            ("run_id", 18), ("repeat_id", 1), ("repeat_id", True), ("artifact_id", "000017"),
            ("name", "simulation_summary_000017.csv"), ("sha256", "f" * 64),
            ("bytes", 1), ("columns", len(self.columns) - 1),
        ):
            with self.subTest(key=key, invalid=invalid):
                record = json.loads(json.dumps(self.record))
                section = record["identity"] if key in record["identity"] else record["outputs"]["full"]
                section[key] = invalid
                self.manifest.write_text(json.dumps(record))
                with self.assertRaisesRegex(ValueError, "does not match"):
                    self.identify()

    def test_malformed_header_or_wrong_row_identity_is_rejected_even_with_matching_hash(self):
        self.write_fixture(schema=5)
        with self.assertRaisesRegex(ValueError, "schema version"):
            self.identify()
        self.write_fixture(runs=(18, 18))
        with self.assertRaisesRegex(ValueError, "run ID"):
            self.identify()
        self.write_fixture(runs=(17, 18))
        self.cache.get_simulation_data(self.csv)
        with self.assertRaisesRegex(ValueError, "run IDs"):
            self.cache.get_preprocessed_data(for_plots=True)
        self.columns[-2:] = reversed(self.columns[-2:])
        self.write_fixture()
        with self.assertRaisesRegex(ValueError, "header"):
            self.identify()


class RunnerPlotIdentityTests(NodeAnalysisCLIFixture):
    def test_verified_plot_source_is_scoped_to_plot_callback(self):
        seen = []

        def plots(config):
            seen.append(protocol.verified_plot_source.get())
            (config.output_dir / "grouped_figure_9.png").write_bytes(b"fixture")
            self.render_selected_details(config)

        def summary(config):
            seen.append(protocol.verified_plot_source.get())
            path = config.output_dir / "summary.txt"
            path.write_bytes(b"fixture")
            return path

        code, error = self.run_cli(self.argv, plots, summary)
        self.assertEqual(code, 0, error)
        fingerprint = source_fingerprint(self.csv)
        expected = {**fingerprint, "sha256": self.manifest["outputs"]["full"]["sha256"]}
        source = protocol.VerifiedPlotSource(
            expected, self.run_id, self.manifest["model_inputs"]["resolved_identity_sha256"],
        )
        self.assertEqual(seen, [source, None])
        self.assertIsNone(protocol.verified_plot_source.get())
