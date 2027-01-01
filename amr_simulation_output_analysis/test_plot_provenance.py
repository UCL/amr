"""Synthetic chart inputs covering the native/legacy boundary and shared caches."""

from contextlib import redirect_stderr, redirect_stdout
import hashlib
from io import StringIO
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Event
import unittest
import warnings
from unittest.mock import ANY, patch

import matplotlib.pyplot as plt
import pandas as pd

import amr_simulation_output_analysis as analysis
from . import amr_analysis, cache_provenance, calibration_summary, data_loader, regional_overlap, wide_csv
from . import node_analysis_protocol as protocol, plot_provenance as provenance
from .cache_provenance import SourceChangedError, source_fingerprint
from .test_detail_column_selection import profile_flags
from .test_node_analysis_protocol import NodeAnalysisCLIFixture


POLYPHARMACY = {"people_on_1_drug", "people_on_2_drugs", "people_on_3plus_drugs"}
HOSPITAL_SUM = "acinetobacter_baumannii_sum_any_r_hospital_sulfanilamide"
HOSPITAL_POSITIVE = "acinetobacter_baumannii_infected_with_any_r_positive_hospital_sulfanilamide"
COMMUNITY_POSITIVE = "acinetobacter_baumannii_infected_with_any_r_positive_community_sulfanilamide"


class MappingTests(unittest.TestCase):
    def test_downcast_preserves_identity_column_order_and_float_bits(self):
        raw = pd.DataFrame({
            "rate": [-0.0, 1 / 3], "run_id": [float(2**24), float(2**24 + 1)],
            "policy_option": [0.0, 1.0], "cases": [2, 3], "share": [float("nan"), 1.0],
            "simulation_summary_schema_version": [6.0, 6.0], "label": ["a", "b"],
        }, index=[5, 1])
        expected = raw.astype({"rate": "float32", "share": "float32"})
        actual = data_loader.downcast_floats(raw)
        pd.testing.assert_frame_equal(actual, expected, check_exact=True)
        for column in ("rate", "share"):
            self.assertEqual(actual[column].to_numpy().tobytes(), expected[column].to_numpy().tobytes())

    def test_exact_release_mapping(self):
        names, unavailable = provenance._full_schema()
        # Header identity from ops/bench/validate_v3_current_full_output.py.
        self.assertEqual(
            hashlib.sha256((",".join(names) + "\n").encode()).hexdigest(),
            "851308f970219dd05e1c13027d83a5afb3a0b029bbd7125136a548fab9c977d9",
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

    def test_projection_reuse_requires_same_batch_header_and_flags(self):
        detail = "example_infected_carrier_count"
        names = ["time_step", detail, "run_id", HOSPITAL_SUM]

        def project(header, flags=None):
            return data_loader._requested_source_columns(
                header, True, False, flags, omit_hospital_sums=True,
            )

        with patch.object(data_loader, "get_required_columns", wraps=data_loader.get_required_columns) as select:
            with data_loader.batch_frames():
                project(names).clear()
                self.assertEqual(project(list(names)), ["time_step", "run_id"])
                select.assert_called_once()
                self.assertEqual(project(names[::-1]), ["run_id", "time_step"])
                self.assertEqual(project(names, ["carrier_infection_share"]), names[:3])
                unverified = data_loader._requested_source_columns(names, True, False, None)
                self.assertIn(HOSPITAL_SUM, unverified)
                self.assertEqual(select.call_count, 4)
            with data_loader.batch_frames():
                self.assertEqual(project(names), ["time_step", "run_id"])
                self.assertEqual(select.call_count, 5)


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

    def write_fixture(self, schema=18, runs=(17, 17), population=10, *, last=None):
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

    def test_cancellation_survives_source_loss_during_plotting(self):
        for error in (KeyboardInterrupt, SystemExit):
            self.write_fixture()
            with self.subTest(error=error), self.assertRaises(error), provenance.standalone_plot_source(self.csv):
                self.csv.unlink()
                raise error
            self.assertIsNone(protocol.verified_plot_source.get())

    def test_verified_cli_passes_raw_projection_once_without_cache_round_trip(self):
        self.write_fixture(runs=(17,) * 2048)
        self.config.drop_raw_data_after_preprocess = True
        flags = profile_flags("default")
        with (
            patch.object(data_loader.wide_csv, "available_cpus", return_value=8),
            patch.object(data_loader.wide_csv, "available_memory", return_value=100 * 1024**3),
            patch.object(data_loader, "_read_simulation_subset", wraps=data_loader._read_simulation_subset) as reads,
            patch.object(data_loader, "_write_parquet_cache") as write,
            patch.object(data_loader, "preprocess_data",
                         side_effect=lambda frame, **kw: frame.assign(total_population=777)),
            data_loader.batch_frames(),
        ):
            with provenance.standalone_plot_source(self.csv):
                raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
                self.assertTrue(data_loader.retained_batch_frame(raw))
                plotted = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
                self.assertTrue(plotted["total_population"].eq(777).all())
                self.assertTrue(POLYPHARMACY.isdisjoint(plotted))
                self.assertIsNone(self.cache._simulation_data)
                with patch.object(data_loader, "_read_parquet_cache", side_effect=AssertionError("disk reload")):
                    benchmark = self.cache.get_simulation_data(self.csv)
            snapshot = self.cache.get_simulation_data(self.csv)
            self.assertIs(snapshot, benchmark)
            self.assertTrue(snapshot["total_population"].eq(10).all())
            self.assertTrue(POLYPHARMACY <= set(snapshot))
            self.assertNotIn(HOSPITAL_SUM, snapshot)
            pd.testing.assert_frame_equal(snapshot, raw.loc[:, snapshot.columns], check_exact=True)
            reads.assert_called_once()
            write.assert_not_called()
        self.assertFalse(data_loader.retained_batch_frame(raw))

    def test_mixed_batch_projection_can_add_calendar_fields_without_fragmentation(self):
        self.write_fixture(runs=(17,) * 2048)
        with (
            patch.object(data_loader.wide_csv, "available_cpus", return_value=8),
            patch.object(data_loader.wide_csv, "available_memory", return_value=100 * 1024**3),
            data_loader.batch_frames(),
            provenance.standalone_plot_source(self.csv),
        ):
            raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=profile_flags("default"))
            columns = list(raw.columns)
            self.assertGreater(len(columns), 100)
            batch = data_loader._batch_frames.get()
            # Simulate an input whose columns occupied separate parser blocks.
            batch.raw = pd.concat([raw[[name]] for name in columns], axis=1)
            source = batch.context["source"]
            digest = batch.context["options"]["source_sha256"]
            projected = self.cache._read_plot_subset(self.csv, source, columns, digest)
            self.assertIsNone(batch.raw)
            pd.testing.assert_frame_equal(projected, raw, check_exact=True)
            with warnings.catch_warnings():
                warnings.simplefilter("error", pd.errors.PerformanceWarning)
                snapshot = projected.copy(deep=False)
                snapshot["time_in_years"] = snapshot["time_step"] / 365.0
                snapshot["calendar_year"] = 1930 + snapshot["time_in_years"]
            self.assertNotIn("calendar_year", raw)

    def test_configured_cache_is_written_and_reused_across_cli_scopes(self):
        try:
            import pyarrow  # noqa: F401
        except ImportError:
            self.skipTest("Optional Parquet cache requires pyarrow")
        self.write_fixture(runs=(17,) * 2048)
        self.config.drop_raw_data_after_preprocess = True
        flags = profile_flags("default")
        folder = self.root / "explicit"
        folder.mkdir()
        with (
            patch.object(data_loader.wide_csv, "available_cpus", return_value=8),
            patch.object(data_loader.wide_csv, "available_memory", return_value=128 * 1024**3),
            patch.object(data_loader, "_read_simulation_subset", wraps=data_loader._read_simulation_subset) as reads,
            patch.object(data_loader, "preprocess_data", side_effect=lambda frame, **kw: frame.copy()) as preprocess,
            data_loader.node_cache_directory(folder),
        ):
            for fresh in (True, False):
                self.cache.clear_cache()
                with data_loader.batch_frames(), provenance.standalone_plot_source(self.csv):
                    raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
                    self.assertEqual(data_loader.retained_batch_frame(raw), fresh)
                    self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
                    benchmark = self.cache.get_simulation_data(self.csv)
                    self.assertFalse(data_loader.retained_batch_frame(raw))
                    self.assertTrue(benchmark["total_population"].eq(10).all())
                self.assertEqual(len(list(folder.glob("*.parquet"))), 2)
            reads.assert_called_once()
            preprocess.assert_called_once()

    def test_standalone_refreshes_a_partial_cache_and_reuses_it_until_the_source_changes(self):
        try:
            import pyarrow  # noqa: F401
        except ImportError:
            self.skipTest("Optional Parquet cache requires pyarrow")
        flags = profile_flags("default")
        # A previous use left only the preprocessed cache, now unreadable.
        self.csv.with_suffix(".preprocessed.parquet").write_bytes(b"incomplete")
        with (
            patch.object(data_loader.wide_csv, "available_cpus", return_value=8),
            patch.object(data_loader.wide_csv, "available_memory", return_value=128 * 1024**3),
            patch.object(data_loader, "_read_simulation_subset", wraps=data_loader._read_simulation_subset) as reads,
            patch.object(data_loader, "preprocess_data", side_effect=lambda frame, **kw: frame.copy()) as preprocess,
        ):
            for population in (10, 11):
                self.write_fixture(runs=(17,) * 2048, population=population)
                for fresh in (True, False):
                    self.cache.clear_cache()
                    with data_loader.batch_frames(), provenance.standalone_plot_source(self.csv):
                        raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
                        self.assertEqual(data_loader.retained_batch_frame(raw), fresh)
                        plotted = self.cache.get_preprocessed_data(plot_config=self.config, for_plots=True)
                        snapshot = self.cache.get_simulation_data(self.csv)
                        for frame in (raw, plotted, snapshot):
                            self.assertTrue(frame["total_population"].eq(population).all())
            self.assertEqual(reads.call_count, 2)
            self.assertEqual(preprocess.call_count, 2)

    def test_retention_respects_the_whole_active_regional_charge(self):
        self.write_fixture(runs=(17,) * 2048)
        gib = 1024**3
        flags = profile_flags("default")
        for budget, reserved, expected in ((64, 32, True), (64, 40, False), (40, 4, False)):
            self.cache.clear_cache()
            with (
                self.subTest(memory=budget, charge=reserved),
                patch.object(wide_csv, "serial_reload") as reload,
                patch.object(data_loader.wide_csv, "available_cpus", return_value=8),
                patch.object(data_loader.wide_csv, "available_memory", return_value=budget * gib),
                patch.object(data_loader, "_frame_bytes", return_value=4 * gib),
                patch.object(data_loader, "_write_parquet_cache"),
                data_loader.batch_frames(),
                provenance.standalone_plot_source(self.csv),
            ):
                reload.get.return_value = wide_csv.ReadReservation(1, reserved * gib, lambda: None)
                raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=flags)
                self.assertEqual(data_loader.retained_batch_frame(raw), expected)

    def test_batch_cache_keeps_serial_policy_on_low_memory_or_unverified_sources(self):
        self.write_fixture(runs=(17,) * 2048)
        for cpus, memory, verified in (
            (1, 100 * 1024**3, True), (8, None, True), (8, 1024**3, True), (8, 100 * 1024**3, False),
        ):
            self.cache.clear_cache()
            with (
                self.subTest(cpus=cpus, memory=memory, verified=verified),
                patch.object(data_loader.wide_csv, "available_cpus", return_value=cpus),
                patch.object(data_loader.wide_csv, "available_memory", return_value=memory),
                patch.object(data_loader, "_write_parquet_cache") as write,
                data_loader.batch_frames(),
            ):
                if not verified:
                    self.manifest.unlink()
                with provenance.standalone_plot_source(self.csv):
                    raw = self.cache.get_simulation_data(self.csv, enabled_detail_plots=profile_flags("default"))
                    self.assertFalse(data_loader.retained_batch_frame(raw))
                    write.assert_called_once()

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
        for schema, missing, reason in ((5, None, "schema version"), (18, COMMUNITY_POSITIVE, "header")):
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
                annotations.extend(panel.get_legend_handles_labels()[1])
                self.assertEqual(len(panel.collections), 2)

        with (
            patch.object(data_loader, "is_polars_available", return_value=False),
            patch.object(plt, "savefig", side_effect=capture),
            patch.object(analysis, "create_detail_plots") as dispatch,
            self.assertLogs(provenance.logger, level="WARNING") as warnings,
        ):
            analysis.create_all_plots(self.config)
        self.assertEqual(annotations, ["One antibiotic", "Two or more"])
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
        self.assertIn("verified run manifest", output.getvalue())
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

    def enable_digest_overlap(self):
        self.enterContext(patch.object(wide_csv, "_MIN_BYTES", 0))
        self.enterContext(patch.object(wide_csv, "available_cpus", return_value=2))
        self.enterContext(patch.object(wide_csv, "available_memory", return_value=1024**3))
        self.enterContext(patch.object(os, "memfd_create", create=True))
        companion, data = self.declare_regional_companion()
        companion.write_bytes(data)
        return companion

    def enable_csv_rechecks(self):
        if not hasattr(os, "pread"):
            self.skipTest("Independent positional reads required")
        companion = self.enable_digest_overlap()
        self.enterContext(patch.object(protocol, "_readers", return_value=3))
        self.enterContext(patch.object(protocol, "_RANGE", 1024**2 - 3))
        self.enterContext(protocol.csv_rechecks())
        # Exercise exact boundaries and partial final ranges on both routes.
        for path, kind, size in ((self.csv, "full", 3 * 1024**2),
                                 (companion, "regional_resistance", 2 * 1024**2 + 31)):
            data = (b"x" * 1023 + b"\n") * (size // 1024) + b"y" * (size % 1024)
            path.write_bytes(data)
            self.record["outputs"][kind].update(bytes=size, sha256=hashlib.sha256(data).hexdigest())
        self.manifest.write_text(json.dumps(self.record))
        return companion

    def test_recheck_reads_every_range_with_identical_digests_and_lengths(self):
        companion = self.enable_csv_rechecks()
        with patch.object(os, "pread", wraps=os.pread) as reads:
            with provenance.standalone_plot_source(self.csv):
                first = protocol.verified_plot_source.get()
                reads.assert_not_called()
            # The standalone route also checks the companion at the end of plotting.
            self.assertEqual(reads.call_count, 3)
            second = provenance._standalone_source(self.csv, {})
            self.assertEqual(sum(call.args[1] for call in reads.call_args_list),
                             self.csv.stat().st_size + 2 * companion.stat().st_size)
        self.assertEqual(first, second)
        self.assertEqual(len(second.row_lengths), 3072)
        self.assertEqual(first.row_lengths, second.row_lengths)
        with protocol.csv_rechecks():
            self.assertIsNone(protocol._recheck(self.csv))

    def test_recheck_rejects_hidden_edits_and_size_changes_on_both_inputs(self):
        companion = self.enable_csv_rechecks()
        provenance._standalone_source(self.csv, {})
        with patch.object(protocol, "assert_source_unchanged"):
            for path in (self.csv, companion):
                data = path.read_bytes()
                for index in (0, protocol._RANGE - 1, protocol._RANGE, len(data) - 1):
                    with self.subTest(path=path, index=index):
                        path.write_bytes(data[:index] + b"!" + data[index + 1:])
                        with self.assertRaises(SourceChangedError):
                            protocol._recheck(path)
                for edited in (data[:-1], data + b"!"):
                    path.write_bytes(edited)
                    with self.assertRaises(SourceChangedError):
                        protocol._recheck(path)

    def test_recheck_never_retries_a_failed_read_or_a_missing_range(self):
        self.enable_csv_rechecks()
        provenance._standalone_source(self.csv, {})
        for failure in (b"", OSError("read failure"), RuntimeError("reader stopped")):
            with (
                self.subTest(failure=failure),
                patch.object(os, "pread", side_effect=[failure] * 3),
                patch.object(protocol, "_digest_and_lengths", side_effect=AssertionError("silent retry")),
                self.assertRaises((OSError, RuntimeError)),
            ):
                provenance._standalone_source(self.csv, {})

    def test_memory_failure_during_a_range_check_explains_which_input_failed(self):
        self.enable_csv_rechecks()
        provenance._standalone_source(self.csv, {})
        with (
            patch.object(os, "pread", side_effect=MemoryError),
            self.assertRaisesRegex(MemoryError, r"Not enough memory to recheck simulation_summary.*retry"),
        ):
            protocol._recheck(self.csv)

    def test_recheck_falls_back_before_any_read_on_partial_worker_start(self):
        self.enable_csv_rechecks()
        source = provenance._standalone_source(self.csv, {})
        submit = protocol.ThreadPoolExecutor.submit

        def unavailable(pool, task, first, *args, **kwargs):
            if first == 1:
                raise RuntimeError("cannot start thread")
            return submit(pool, task, first, *args, **kwargs)

        with (
            patch.object(protocol.ThreadPoolExecutor, "submit", unavailable),
            patch.object(os, "pread", side_effect=AssertionError("unexpected read")),
            patch.object(protocol, "_digest_and_lengths", wraps=protocol._digest_and_lengths) as ordinary,
        ):
            self.assertEqual(provenance._standalone_source(self.csv, {}), source)
            ordinary.assert_called_once()

    def test_recheck_joins_all_readers_before_closing_a_failed_stream(self):
        self.enable_csv_rechecks()
        provenance._standalone_source(self.csv, {})
        stream = self.csv.open("rb")
        closed = []

        class ObserveShutdown(protocol.ThreadPoolExecutor):
            def shutdown(self, *args, **kwargs):
                super().shutdown(*args, **kwargs)
                closed.append(stream.closed)

        with (
            stream,
            patch.object(Path, "open", return_value=stream),
            patch.object(protocol, "ThreadPoolExecutor", ObserveShutdown),
            patch.object(os, "pread", side_effect=OSError("failed range")),
            self.assertRaisesRegex(OSError, "failed range"),
        ):
            protocol._recheck(self.csv)
        self.assertEqual(closed, [False])
        self.assertTrue(stream.closed)

    def test_recheck_does_not_authorize_another_manifest(self):
        self.enable_csv_rechecks()
        provenance._standalone_source(self.csv, {})
        self.record["outputs"]["full"]["sha256"] = "f" * 64
        self.manifest.write_text(json.dumps(self.record))
        with self.assertRaises(provenance.NativeInputError):
            provenance._standalone_source(self.csv, {})

    def test_companion_verification_failure_blocks_the_cli_snapshot(self):
        companion = self.enable_digest_overlap()
        for error in (OSError, RuntimeError, MemoryError):
            output = StringIO()
            with (
                self.subTest(error=error),
                patch.object(protocol, "_readers", return_value=2),
                patch.object(amr_analysis, "create_all_plots") as plots,
                patch.object(amr_analysis, "generate_calibration_summary") as summary,
                patch.object(os, "pread", side_effect=error),
                redirect_stdout(output),
            ):
                self.assertEqual(amr_analysis.main(["--simulation-csv", str(self.csv), "--output-dir", str(self.root)]), 1)
                plots.assert_called_once()
                summary.assert_not_called()
                self.assertIn(companion.name, output.getvalue())
                self.assertIn("retry", output.getvalue())

    def test_recheck_respects_current_resource_limits(self):
        for cpus, memory in ((7, 1024**3), (12, 256 * 1024**2), (12, None)):
            with (
                self.subTest(cpus=cpus, memory=memory),
                patch.object(wide_csv, "available_cpus", return_value=cpus),
                patch.object(wide_csv, "available_memory", return_value=memory),
            ):
                self.assertEqual(protocol._readers(512 * 1024**2), 0)

    def test_limited_capacity_keeps_serial_digest_checks(self):
        companion = self.enable_digest_overlap()
        gib = 1024**3
        for cpus, memory, reserved in (
            (1, gib, (0, 0)), (2, None, (0, 0)), (2, 256 * 1024**2, (0, 0)),
            # The Full hash may run again before the summary joins the validator.
            (4, 2 * gib, (3, gib)), (8, gib, (3, gib)),
        ):
            with (
                self.subTest(cpus=cpus, memory=memory, reserved=reserved),
                patch.object(regional_overlap, "active_reservation", return_value=reserved),
                patch.object(wide_csv, "available_cpus", return_value=cpus),
                patch.object(wide_csv, "available_memory", return_value=memory),
                patch.object(protocol, "_digest", wraps=protocol._digest) as digest,
            ):
                self.assertEqual(provenance.standalone_run_id(self.csv), 17)
                self.assertEqual([call.args[0] for call in digest.call_args_list], [self.csv, companion])

    def test_overlapped_companion_is_checked_before_and_after_plots(self):
        companion = self.enable_digest_overlap()
        with patch.object(protocol, "_digest", wraps=protocol._digest) as digest:
            with provenance.standalone_plot_source(self.csv):
                digest.assert_called_once_with(companion, stop=ANY)
                verified = protocol.verified_plot_source.get()
                self.assertEqual(verified.fingerprint["sha256"], self.record["outputs"]["full"]["sha256"])
            self.assertEqual(digest.call_count, 2)
        self.assertIsNone(protocol.verified_plot_source.get())

    def test_hashing_rejects_short_reads_and_never_follows_appends(self):
        original = self.csv.read_bytes()
        for mode in ("full", "regional", "serial"):
            for delta in (-1, 1):
                self.csv.write_bytes(original)
                with self.subTest(mode=mode, delta=delta), self.csv.open("rb") as stream:
                    read = stream.read

                    def resize(count):
                        # Mutate after fstat. Fail immediately if a reader
                        # tries to chase the new end of the file.
                        self.assertEqual(reads.call_count, 1)
                        os.truncate(self.csv, len(original) + delta)
                        return read(count)

                    with (
                        patch.object(Path, "open", return_value=stream),
                        patch.object(stream, "read", side_effect=resize) as reads,
                        self.assertRaisesRegex(SourceChangedError, self.csv.name),
                    ):
                        if mode == "full":
                            protocol._digest_and_lengths(stream)
                        else:
                            protocol._digest(self.csv, stop=Event() if mode == "regional" else None)
                    reads.assert_called_once_with(len(original))

    def test_regional_hash_stops_after_current_block_on_failure_or_interrupt(self):
        companion = self.enable_digest_overlap()
        companion.write_bytes(b"x" * (256 * 1024 + 1))
        self.record["outputs"]["regional_resistance"]["bytes"] = companion.stat().st_size
        fingerprint = source_fingerprint(self.csv)
        for operation, error in (("_digest_and_lengths", OSError("full read")), ("wait", KeyboardInterrupt())):
            started, stop = Event(), Event()
            regional = companion.open("rb")
            read = regional.read

            def first_block(count):
                started.set()
                stop.wait(5)
                return read(count)

            def abort(*args):
                self.assertTrue(started.wait(5))
                raise error

            with (
                self.subTest(operation=operation),
                patch.object(protocol, "Event", return_value=stop),
                regional, self.csv.open("rb") as full,
                patch.object(Path, "open", side_effect=(full, regional)),
                patch.object(regional, "read", side_effect=first_block) as reads,
                patch.object(protocol, operation, side_effect=abort),
                self.assertRaises(type(error)) as caught,
            ):
                protocol.NativeDigests(self.csv, self.record["outputs"]).digest(self.csv, fingerprint)
            self.assertIs(caught.exception, error)
            self.assertTrue(regional.closed)
            reads.assert_called_once()

    def test_full_is_rechecked_after_regional_join(self):
        self.enable_digest_overlap()
        with (
            patch.object(protocol, "wait", side_effect=lambda _: self.csv.write_bytes(b"changed")),
            self.assertRaisesRegex(SourceChangedError, self.csv.name),
        ):
            provenance.standalone_run_id(self.csv)

    def test_overlapped_companion_failure_preserves_full_error_priority(self):
        companion = self.enable_digest_overlap()
        valid = self.csv.read_bytes()
        with patch.object(protocol, "_digest", side_effect=OSError("regional read failed")) as regional:
            self.csv.write_bytes(valid[:-1] + b"!")
            with (
                patch.object(protocol, "wait") as join,
                self.assertRaisesRegex(provenance.NativeInputError, self.csv.name),
            ):
                provenance.standalone_run_id(self.csv)
            join.assert_not_called()
            self.assertTrue(regional.call_args.kwargs["stop"].is_set())
            self.csv.write_bytes(valid)
            with self.assertRaisesRegex(OSError, "regional read failed"):
                provenance.standalone_run_id(self.csv)
        with patch.object(protocol.ThreadPoolExecutor, "submit", side_effect=RuntimeError("no thread")):
            self.assertEqual(provenance.standalone_run_id(self.csv), 17)
            companion.write_bytes(companion.read_bytes().replace(b"17", b"18"))
            with self.assertRaisesRegex(provenance.NativeInputError, companion.name):
                provenance.standalone_run_id(self.csv)

    def test_overlapped_companion_cannot_disappear_or_be_replaced(self):
        companion = self.enable_digest_overlap()
        data = companion.read_bytes()
        digest = protocol._digest

        def change(path, *, stop):
            result = digest(path, stop=stop)
            if replace:
                other = companion.with_suffix(".tmp")
                other.write_bytes(data)
                other.replace(companion)
            else:
                companion.unlink()
            return result

        for replace in (True, False):
            with self.subTest(replace=replace), patch.object(protocol, "_digest", side_effect=change):
                with self.assertRaises(SourceChangedError):
                    provenance.standalone_run_id(self.csv)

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
    def test_batch_warns_once_only_after_native_verification(self):
        from types import SimpleNamespace
        from . import batch_reports

        self.select_request(detail=[], summary=False)
        plots = self.job / "plots"
        plots.mkdir()
        (plots / "grouped_figure_1.png").write_bytes(b"checked plot")
        run = SimpleNamespace(
            full=SimpleNamespace(path=self.csv), plots=plots, outputs=self.outputs,
            cache=self.cache, source=self.source, native=self.manifest,
            selection=self.selection, verify=lambda *_: None,
        )
        with (
            patch.object(batch_reports, "_checked_plots", return_value=()),
            patch.object(batch_reports.detail, "enabled_detail_plot_names", return_value=[]),
            patch.object(provenance, "_full_schema", return_value=((), POLYPHARMACY)),
            patch.object(protocol.metadata, "version", side_effect=self.fixture_package_version),
        ):
            original = self.csv.read_bytes()
            self.csv.write_bytes(original + b"changed")
            with self.assertNoLogs(provenance.logger), redirect_stderr(StringIO()):
                self.assertEqual(batch_reports.finish(run), 2)
            self.csv.write_bytes(original)
            with self.assertLogs(provenance.logger, level="WARNING") as warnings:
                self.assertEqual(batch_reports.finish(run), 0)
        self.assertEqual(len(warnings.records), 1)
        self.assertIn(f"{len(POLYPHARMACY)} compatibility fields unmeasured", warnings.records[0].getMessage())

    def _snapshot_inputs(self):
        columns = ("time_step", "simulation_summary_schema_version", "policy_option", "run_id", "total_population")
        rows = [",".join(columns), *(f"{step},18,0,{self.run_id},10" for step in range(2048))]
        self.csv.write_bytes(("\n".join(rows) + "\n").encode())
        regional = self.csv.with_name(f"regional_resistance_{self.artifact}.csv")
        regional.write_bytes(b"time_step,run_id,value\n0,17,10\n")
        for key, path in (("full", self.csv), ("regional_resistance", regional)):
            raw = path.read_bytes()
            self.manifest["outputs"][key] = {
                "name": path.name, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
            }
        self.manifest["outputs"]["full"].update(rows=len(rows) - 1, columns=len(columns))
        self.receipt["config_check"]["planned_outputs"].insert(1, regional.name)
        argv = self.select_request(detail=[])
        self.enterContext(patch.object(provenance, "_SCHEMA_COLUMNS", len(columns)))
        self.enterContext(patch.object(provenance, "_full_schema", return_value=(columns, frozenset())))
        self.enterContext(patch.object(wide_csv, "available_cpus", return_value=24))
        self.enterContext(patch.object(wide_csv, "available_memory", return_value=100 * 1024**3))
        self.enterContext(patch.object(os, "memfd_create", create=True))
        self.enterContext(patch.object(wide_csv, "_MIN_BYTES", 0))
        return argv, regional

    def test_standalone_snapshot_rechecks_full_bytes(self):
        self._check_snapshot_edit(runner=False, companion=False)

    def test_standalone_snapshot_rechecks_regional_bytes(self):
        self._check_snapshot_edit(runner=False, companion=True)

    def test_runner_snapshot_rechecks_full_bytes(self):
        self._check_snapshot_edit(runner=True, companion=False)

    def test_runner_snapshot_rechecks_regional_bytes(self):
        self._check_snapshot_edit(runner=True, companion=True)

    def _check_snapshot_edit(self, *, runner, companion):
        argv, regional = self._snapshot_inputs()
        if not runner:
            argv = ["--simulation-csv", str(self.csv), "--output-dir", str(self.outputs)]
        target = regional if companion else self.csv
        original = source_fingerprint(target)
        cache = data_loader.DataCache()
        projections = []
        rejected = []
        submit = protocol.ThreadPoolExecutor.submit

        def same_tick(path):
            return original if path == target else source_fingerprint(path)

        def finish_read(pool, *args, **kwargs):
            # Any speculative reads at projection must finish before the edit.
            future = submit(pool, *args, **kwargs)
            future.result(timeout=5)
            return future

        def plots(config):
            raw = cache.get_simulation_data(self.csv, enabled_detail_plots=profile_flags("default"))
            self.assertTrue(data_loader.retained_batch_frame(raw))
            with patch.object(protocol.ThreadPoolExecutor, "submit", finish_read):
                projected = cache.get_simulation_data(self.csv)
            self.assertEqual(len(projected), 2048)
            projections.append(projected)
            (config.output_dir / "grouped_figure_1.png").write_bytes(b"fixture")
            if runner:
                self.render_selected_details(config)

        def summary(config, **kwargs):
            # Even standalone's post-plot companion check has finished by now.
            frame = cache.get_simulation_data(self.csv)
            self.assertIs(frame, projections[0])
            with target.open("r+b") as stream:
                stream.seek(-2, os.SEEK_END)
                stream.write(b"1")
            try:
                calibration_summary.load_scoped_death_observations(
                    self.csv, frame, frame["time_step"], loaded_source=cache.get_simulation_source_fingerprint(),
                )
            except provenance.NativeInputError as error:
                rejected.append(str(error))
                raise

        with (
            patch.object(protocol, "source_fingerprint", same_tick),
            patch.object(data_loader, "source_fingerprint", same_tick),
            patch.object(cache_provenance, "source_fingerprint", same_tick),
            patch.object(provenance, "source_fingerprint", same_tick),
            redirect_stdout(StringIO()),
        ):
            code, error = self.run_cli(argv, plots, summary)
        self.assertEqual(code, 1, error)
        self.assertEqual(rejected, [f"Native manifest {self.paths.native_manifest.name} does not match {target.name}"])
        if runner:
            workflows = json.loads(self.paths.status.read_bytes())["workflows"]
            self.assertEqual({row["id"]: row["status"] for row in workflows},
                             {"grouped": "rendered", "detail": "rendered", "summary": "failed"})

    def test_default_projection_miss_reloads_without_speculative_readers(self):
        self._snapshot_inputs()
        cache = data_loader.DataCache()
        with (
            data_loader.batch_frames(runner_cache=self.cache),
            data_loader.node_cache_directory(self.cache),
            provenance.standalone_plot_source(self.csv),
            patch.object(data_loader, "_read_parquet_cache", return_value=None),
            patch.object(data_loader, "_write_parquet_cache"),
        ):
            raw = cache.get_simulation_data(self.csv, enabled_detail_plots=profile_flags("default"))
            self.assertTrue(data_loader.retained_batch_frame(raw))
            # Force both the retained projection and the disk copy to miss.
            data_loader._batch_frames.get().raw = None
            with (
                patch.object(protocol.ThreadPoolExecutor, "submit", side_effect=AssertionError("early reader")),
                patch.object(wide_csv, "read_projection", wraps=wide_csv.read_projection) as reload_csv,
            ):
                projected = cache.get_simulation_data(self.csv)
            reload_csv.assert_called_once()
            pd.testing.assert_frame_equal(projected, raw.loc[:, projected.columns], check_exact=True)

    def test_default_job_reuses_raw_data_without_disposable_cache_writes(self):
        self._check_default_cache(warm=False)

    def test_existing_job_cache_still_gets_both_files_on_miss(self):
        self._check_default_cache(warm=True)

    def _check_default_cache(self, *, warm):
        columns = ("time_step", "simulation_summary_schema_version", "policy_option", "run_id",
                   "total_population", "total_currently_infected", "total_deaths", "total_with_resistance",
                   "infected_10_days_count", "infected_21_days_count", "time_in_years")
        rows = [",".join(columns), *(f"{step},18,0,{self.run_id},10,1,0,0,0,0,0" for step in range(2048))]
        raw = ("\n".join(rows) + "\n").encode()
        self.csv.write_bytes(raw)
        self.manifest["outputs"]["full"].update(
            rows=len(rows) - 1, columns=len(columns), bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(),
        )
        argv = self.select_request(detail=[])
        # Matplotlib and Parquet share this directory on the runner.
        (self.cache / "fontlist-v390.json").write_text("{}")
        if warm:
            (self.cache / "other.parquet").touch()

        cache = data_loader.DataCache()

        def plots(config):
            loaded = cache.get_simulation_data(self.csv, enabled_detail_plots=analysis.enabled_detail_plot_names(config))
            self.assertTrue(data_loader.retained_batch_frame(loaded))
            plotted = cache.get_preprocessed_data(plot_config=config, for_plots=True)
            self.assertEqual(plotted["time_in_years"].iloc[-1], 2047 / 365)
            self.assertTrue(loaded["time_in_years"].eq(0).all())
            (config.output_dir / "grouped_figure_1.png").write_bytes(b"figure")
            self.render_selected_details(config)

        def summary(config):
            frame = cache.get_simulation_data(self.csv)
            self.assertTrue(frame["total_population"].eq(10).all())
            self.assertTrue(frame["time_in_years"].eq(0).all())
            path = config.output_dir / "summary.txt"
            path.write_bytes(b"fixture")
            return path

        with (
            patch.object(provenance, "_full_schema", return_value=(columns, frozenset())),
            patch.object(data_loader.wide_csv, "available_cpus", return_value=8),
            patch.object(data_loader.wide_csv, "available_memory", return_value=100 * 1024**3),
            patch.object(data_loader, "_read_simulation_subset", wraps=data_loader._read_simulation_subset) as reads,
            patch.object(data_loader, "_write_parquet_cache") as write,
            patch.object(data_loader, "is_polars_available", return_value=False),
        ):
            code, error = self.run_cli(argv, plots, summary)
        self.assertEqual(code, 0, error)
        self.assertIsNone(data_loader._batch_frames.get())
        reads.assert_called_once()
        expected = [self.cache / f"{self.csv.stem}.{part}.parquet" for part in ("subset", "preprocessed")]
        self.assertEqual([call.args[1] for call in write.call_args_list], expected if warm else [])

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
