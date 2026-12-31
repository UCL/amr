from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
from types import SimpleNamespace
import tempfile
import threading
import unittest
from unittest import mock

import numpy as np
import pandas as pd

from . import cache_provenance
from . import data_loader
from . import polars_loader


try:
    import pyarrow  # noqa: F401

    HAS_PYARROW = True
except ImportError:
    HAS_PYARROW = False


def _config(cache_path: Path | None, enabled: bool = True):
    return SimpleNamespace(
        simulation_file=Path("unused.csv"),
        enable_parquet_cache=enabled,
        parquet_cache_path=cache_path,
        parquet_cache_compression="snappy",
    )


def _write_csv(path: Path, marker: int, include_extra: bool = True) -> None:
    frame = pd.DataFrame(
        {
            "time_step": [0, 1],
            "total_population": [100, 100],
            "total_currently_infected": [10, 12],
            "total_with_resistance": [2, 3],
            "total_deaths": [0, 1],
            "marker": [marker, marker],
        }
    )
    if include_extra:
        frame["extra"] = [marker + 10, marker + 10]
    frame.to_csv(path, index=False)


class CheckedPoolTests(unittest.TestCase):
    def test_cancellation_in_a_queued_task_survives_failed_thread_start(self):
        release = threading.Event()
        cancelled = KeyboardInterrupt()

        def first():
            release.wait(10)
            raise ValueError("earlier worker failure")

        def refuse_start():
            # The executor has queued the second task without returning a
            # Future. Its only running worker can now drain both tasks.
            release.set()
            raise RuntimeError("cannot start thread")

        with ThreadPoolExecutor(2) as executor:
            pool = cache_provenance.CheckedPool(executor)
            pool.submit(first)
            with (
                mock.patch.object(threading.Thread, "start", side_effect=refuse_start),
                self.assertRaises(KeyboardInterrupt) as caught,
            ):
                pool.submit(mock.Mock(side_effect=cancelled))
            self.assertIs(caught.exception, cancelled)
            self.assertTrue(pool.worker_failed(cancelled))
            pool.shutdown()
            self.assertFalse(pool.worker_failed(cancelled))


class SimulationProjectionTests(unittest.TestCase):
    def test_header_reads_match_pandas_and_follow_same_path_replacements(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.csv"
            for header in (
                "time_step,org_spp._count,drug-b\r\n",
                "time_step,org_spp._count,drug-c\n",
                "time_step,rate,rate.1,rate\n",
                "time_step,,rate\n",
                'time_step,"quoted, name",rate\n',
                "\ufefftime_step,rate\n",
                "time_step,rate",
            ):
                with self.subTest(header=header):
                    source.write_bytes(header.encode("utf-8"))
                    expected = pd.read_csv(source, nrows=0).columns.tolist()
                    self.assertEqual(data_loader.get_csv_columns(source), expected)

    def test_native_batches_match_pandas_before_downcast(self):
        # Integer-only first batch, then missing values and decimal sums.
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.csv"
            source.write_text(
                "time_step,skip,rate,rate,events\n"
                + "".join(f"{day},x,0,{day},1;2\n" for day in range(data_loader._FULL_BATCH_ROWS))
                + f"{data_loader._FULL_BATCH_ROWS},x,0.12345678901234567,,3;4\n"
                + f"{data_loader._FULL_BATCH_ROWS + 1},x,,2,0;0\n",
                encoding="utf-8",
            )
            columns = ["events", "time_step", "rate", "rate.1"]
            expected = pd.read_csv(source, usecols=columns)
            with mock.patch.object(pd, "read_csv", wraps=pd.read_csv) as reader:
                actual = data_loader._read_simulation_subset(source, columns)
            reader.assert_called_once()
            self.assertFalse(reader.call_args.kwargs["low_memory"])
            pd.testing.assert_frame_equal(actual, expected, check_exact=True)

    def test_ambiguous_and_empty_projections_keep_original_inference(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.csv"
            columns = ["time_step", "value"]
            numeric = "".join(f"{day},001\n" for day in range(data_loader._FULL_BATCH_ROWS))
            for rows in (
                "",
                numeric + f"{data_loader._FULL_BATCH_ROWS},label\n",
                numeric + f"{data_loader._FULL_BATCH_ROWS},2;3\n",
                numeric + f"{data_loader._FULL_BATCH_ROWS},True\n",
                numeric + f"{data_loader._FULL_BATCH_ROWS},18446744073709551615\n",
            ):
                with self.subTest(tail=rows[-25:]):
                    source.write_text("time_step,value\n" + rows, encoding="utf-8")
                    expected = pd.read_csv(source, usecols=columns)
                    actual = data_loader._read_simulation_subset(source, columns)
                    pd.testing.assert_frame_equal(actual, expected, check_exact=True)

    def test_unfinished_last_batch_cannot_publish_a_partial_cache(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.csv"
            source.write_text(
                "time_step,total_population\n"
                + "".join(f"{day},100\n" for day in range(data_loader._FULL_BATCH_ROWS))
                + f'{data_loader._FULL_BATCH_ROWS},"unfinished\n',
                encoding="utf-8",
            )
            with mock.patch.object(data_loader, "DataConfig", return_value=_config(None)), \
                    mock.patch.object(data_loader, "write_cache") as write_cache, \
                    self.assertLogs(data_loader.logger, level="ERROR"):
                self.assertIsNone(data_loader.load_simulation_data(str(source)))
            write_cache.assert_not_called()


@unittest.skipUnless(HAS_PYARROW, "pyarrow is required for Parquet provenance tests")
class CacheProvenanceTests(unittest.TestCase):
    def test_context_binds_source_kind_version_options_and_columns(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.csv"
            _write_csv(source, 1)
            fingerprint = cache_provenance.source_fingerprint(source)
            first = cache_provenance.cache_context(
                fingerprint, "raw", {"selected_columns": ["time_step", "marker"]}
            )
            second = cache_provenance.cache_context(
                fingerprint, "raw", {"selected_columns": ["time_step", "extra"]}
            )
            self.assertNotEqual(first, second)

    def test_wrong_source_and_missing_metadata_are_not_reused(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source_a = root / "a.csv"
            source_b = root / "b.csv"
            cache = root / "shared.parquet"
            _write_csv(source_a, 1)
            _write_csv(source_b, 2)
            with mock.patch.object(data_loader, "DataConfig", return_value=_config(cache)), mock.patch.object(
                data_loader, "is_polars_available", return_value=False
            ):
                first = data_loader.load_simulation_data(
                    str(source_a), use_column_subset=False
                )
                self.assertEqual(first["marker"].tolist(), [1, 1])
                second = data_loader.load_simulation_data(
                    str(source_b), use_column_subset=False
                )
                self.assertEqual(second["marker"].tolist(), [2, 2])

                pd.DataFrame({"marker": [999]}).to_parquet(cache, index=False)
                third = data_loader.load_simulation_data(
                    str(source_a), use_column_subset=False
                )
                self.assertEqual(third["marker"].tolist(), [1, 1])

    def test_subset_cache_binds_exact_requested_columns(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.csv"
            cache = root / "shared.parquet"
            _write_csv(source, 4)
            with mock.patch.object(data_loader, "DataConfig", return_value=_config(cache)), mock.patch.object(
                data_loader, "is_polars_available", return_value=False
            ), mock.patch.object(
                data_loader,
                "get_required_columns",
                side_effect=[["time_step", "marker"], ["time_step", "extra"]],
            ):
                first = data_loader.load_simulation_data(
                    str(source), use_column_subset=True
                )
                second = data_loader.load_simulation_data(
                    str(source), use_column_subset=True
                )
            self.assertEqual(first.columns.tolist(), ["time_step", "marker"])
            self.assertEqual(second.columns.tolist(), ["time_step", "extra"])
            self.assertEqual(second["extra"].tolist(), [14, 14])

    def test_calibration_rejects_replaced_plot_cache_and_respects_force_reload(self):
        with tempfile.TemporaryDirectory() as directory, mock.patch.object(data_loader.DataCache, "_instance", None):
            source = Path(directory) / "source.csv"
            other = source.with_name("other.csv")
            _write_csv(source, 3)
            _write_csv(other, 9)
            shared = source.with_name("shared.parquet")
            cache = data_loader.DataCache()
            detail = ["carriage_duration_distribution"]
            with mock.patch.object(data_loader, "DataConfig", return_value=_config(shared)), mock.patch.object(
                data_loader, "get_required_columns",
                side_effect=lambda columns, **kw: columns if kw["enabled_detail_plots"] else ["marker"],
            ):
                cache.get_simulation_data(source, enabled_detail_plots=detail)
                # A separate reader replaces the shared cache with identical
                # column names but different source identity and values.
                data_loader.load_simulation_data(str(other), enabled_detail_plots=detail)
                with mock.patch.object(data_loader.pd, "read_csv", wraps=pd.read_csv) as reads:
                    result = cache.get_simulation_data(source)
                self.assertEqual(result["marker"].tolist(), [3, 3])
                self.assertTrue(any("nrows" not in call.kwargs for call in reads.call_args_list))

                cache.get_simulation_data(source, enabled_detail_plots=detail)
                with mock.patch.object(data_loader.pd, "read_csv", wraps=pd.read_csv) as reads:
                    cache.get_simulation_data(source, force_reload=True)
                self.assertTrue(any("nrows" not in call.kwargs for call in reads.call_args_list))

    def test_metadata_and_values_are_read_from_one_open_handle(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.csv"
            path = root / "cache.parquet"
            replacement = root / "replacement.parquet"
            _write_csv(source, 1)
            context = cache_provenance.cache_context(
                cache_provenance.source_fingerprint(source), "raw", {}
            )
            self.assertTrue(
                cache_provenance.write_cache(
                    pd.DataFrame({"marker": [1]}), path, context
                )
            )
            self.assertTrue(
                cache_provenance.write_cache(
                    pd.DataFrame({"marker": [2]}), replacement, context
                )
            )
            real_matches = data_loader.cache_matches

            def replace_after_metadata(cache_file, expected):
                matched = real_matches(cache_file, expected)
                os.replace(replacement, path)
                return matched

            with mock.patch.object(
                data_loader, "cache_matches", side_effect=replace_after_metadata
            ), mock.patch.object(data_loader, "is_polars_available", return_value=False):
                loaded = data_loader._read_parquet_cache(path, context=context)
            self.assertEqual(loaded["marker"].tolist(), [1])

    def test_atomic_write_failure_preserves_existing_cache(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / "cache.parquet"
            path.write_bytes(b"existing-cache")
            context = cache_provenance.cache_context(
                {"path": "synthetic", "st_size": 1}, "raw", {}
            )
            with mock.patch.object(
                cache_provenance.os, "replace", side_effect=OSError("injected")
            ):
                written = cache_provenance.write_cache(
                    pd.DataFrame({"value": [1]}), path, context
                )
            self.assertFalse(written)
            self.assertEqual(path.read_bytes(), b"existing-cache")
            self.assertEqual(list(root.glob(f".{path.name}.*.tmp")), [])

    def test_missing_pyarrow_keeps_cache_optional(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "cache.parquet"
            context = cache_provenance.cache_context(
                {"path": "synthetic", "st_size": 1}, "raw", {}
            )
            real_import = __import__

            def without_pyarrow(name, globals=None, locals=None, fromlist=(), level=0):
                if name == "pyarrow" or name.startswith("pyarrow."):
                    raise ImportError("injected missing optional pyarrow")
                return real_import(name, globals, locals, fromlist, level)

            with mock.patch("builtins.__import__", side_effect=without_pyarrow):
                written = cache_provenance.write_cache(
                    pd.DataFrame({"value": [1]}), path, context
                )
            self.assertFalse(written)
            self.assertFalse(path.exists())

    def test_source_replacement_during_csv_read_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.csv"
            replacement = root / "replacement.csv"
            _write_csv(source, 1)
            _write_csv(replacement, 2)
            real_read_csv = data_loader.pd.read_csv

            def replace_during_read(*args, **kwargs):
                frame = real_read_csv(*args, **kwargs)
                if "nrows" not in kwargs:
                    os.replace(replacement, source)
                return frame

            with mock.patch.object(data_loader, "DataConfig", return_value=_config(None, False)), mock.patch.object(
                data_loader, "is_polars_available", return_value=False
            ), mock.patch.object(data_loader.pd, "read_csv", side_effect=replace_during_read):
                with self.assertRaises(cache_provenance.SourceChangedError):
                    data_loader.load_simulation_data(
                        str(source), use_column_subset=False
                    )

    def test_singleton_invalidates_cross_source_and_option_changes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source_a = root / "a.csv"
            source_b = root / "b.csv"
            _write_csv(source_a, 1)
            _write_csv(source_b, 2)
            cache = data_loader.DataCache()
            cache.clear_cache()
            with mock.patch.object(data_loader, "DataConfig", return_value=_config(None, False)), mock.patch.object(
                data_loader, "is_polars_available", return_value=False
            ):
                first = cache.get_simulation_data(
                    str(source_a), use_column_subset=False
                )
                second = cache.get_simulation_data(
                    str(source_b), use_column_subset=False
                )
                self.assertEqual(first["marker"].tolist(), [1, 1])
                self.assertEqual(second["marker"].tolist(), [2, 2])
                third = cache.get_simulation_data(
                    str(source_b), use_column_subset=True
                )
                self.assertIsNot(second, third)
            cache.clear_cache()

    def test_cache_failure_and_disabled_cache_preserve_csv_values(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.csv"
            cache_path = root / "cache.parquet"
            _write_csv(source, 7)
            with mock.patch.object(data_loader, "DataConfig", return_value=_config(cache_path)), mock.patch.object(
                data_loader, "is_polars_available", return_value=False
            ), mock.patch.object(data_loader, "write_cache", return_value=False):
                loaded = data_loader.load_simulation_data(
                    str(source), use_column_subset=False
                )
            self.assertEqual(loaded["marker"].tolist(), [7, 7])
            self.assertFalse(cache_path.exists())

            with mock.patch.object(data_loader, "DataConfig", return_value=_config(cache_path, False)), mock.patch.object(
                data_loader, "is_polars_available", return_value=False
            ):
                loaded_disabled = data_loader.load_simulation_data(
                    str(source), use_column_subset=False
                )
            self.assertEqual(loaded_disabled["marker"].tolist(), [7, 7])
            self.assertFalse(cache_path.exists())

    def test_preprocessed_memory_and_disk_context_bind_preprocessing_option(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.csv"
            cache_path = root / "shared.parquet"
            _write_csv(source, 3)
            cache = data_loader.DataCache()
            cache.clear_cache()

            def preprocess(frame, enable_microbiome_aggregates=True):
                return frame.assign(
                    preprocessing_marker=int(enable_microbiome_aggregates)
                )

            disabled = SimpleNamespace(
                grouped_microbiome_acquisition_panel=False,
                microbiome_acquisition_on_off_drug=False,
                microbiome_clearance_on_off_drug=False,
                drop_raw_data_after_preprocess=False,
            )
            enabled = SimpleNamespace(
                grouped_microbiome_acquisition_panel=True,
                microbiome_acquisition_on_off_drug=False,
                microbiome_clearance_on_off_drug=False,
                drop_raw_data_after_preprocess=False,
            )
            with mock.patch.object(data_loader, "DataConfig", return_value=_config(cache_path)), mock.patch.object(
                data_loader, "is_polars_available", return_value=False
            ), mock.patch.object(data_loader, "preprocess_data", side_effect=preprocess):
                cache.get_simulation_data(str(source), use_column_subset=False)
                first = cache.get_preprocessed_data(plot_config=disabled)
                repeated = cache.get_preprocessed_data(plot_config=disabled)
                second = cache.get_preprocessed_data(plot_config=enabled)
            self.assertEqual(first["preprocessing_marker"].tolist(), [0, 0])
            self.assertIs(first, repeated)
            self.assertEqual(second["preprocessing_marker"].tolist(), [1, 1])
            self.assertIsNot(first, second)
            cache.clear_cache()

    def test_partial_cached_projection_cannot_hide_a_setting_denominator(self):
        hospital = "sample_currently_infected_hospital_count"
        community = "sample_currently_infected_community_count"
        frame = pd.DataFrame({"time_step": [0], hospital: [3], community: [7]})
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.csv"
            frame.to_csv(source, index=False)
            for missing in (hospital, community):
                stale = frame.drop(columns=missing).assign(time_step=99)
                with (
                    self.subTest(missing=missing),
                    mock.patch.object(data_loader, "DataConfig", return_value=_config(None)),
                    mock.patch.object(data_loader, "_read_parquet_cache", return_value=stale) as read,
                ):
                    loaded = data_loader.load_simulation_data(str(source))
                    read.assert_called_once()
                    pd.testing.assert_frame_equal(loaded, frame)

    def test_source_changed_during_preprocessing_prevents_publication_and_allows_retry(self):
        with (
            tempfile.TemporaryDirectory() as directory,
            mock.patch.object(data_loader.DataCache, "_instance", None),
        ):
            source = Path(directory) / "source.csv"
            _write_csv(source, 1)
            cache = data_loader.DataCache()

            def replace_while_deriving(frame, **kwargs):
                _write_csv(source, 222)
                return frame.assign(derived=frame.marker * 2)

            with (
                mock.patch.object(data_loader, "DataConfig", return_value=_config(None)),
                mock.patch.object(data_loader, "is_polars_available", return_value=False),
                mock.patch.object(data_loader, "preprocess_data", side_effect=replace_while_deriving) as derive,
            ):
                cache.get_simulation_data(source, use_column_subset=False)
                with self.assertRaises(cache_provenance.SourceChangedError):
                    cache.get_preprocessed_data()
                self.assertFalse(source.with_suffix(".preprocessed.parquet").exists())
                derive.side_effect = lambda frame, **kw: frame.assign(derived=frame.marker * 2)
                self.assertEqual(cache.get_preprocessed_data()["derived"].tolist(), [444, 444])
                source.unlink()
                with self.assertLogs(data_loader.logger, level="ERROR"):
                    self.assertIsNone(cache.get_preprocessed_data())
                    self.assertIsNone(cache.get_simulation_data())

    def test_malformed_cache_metadata_cannot_authorize_reuse(self):
        import pyarrow.parquet as parquet

        context = cache_provenance.cache_context({}, "raw")
        table = pyarrow.table({"value": [42]})
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "raw.parquet"
            for payload in (
                b"invalid json", b"[]",
                b'{"cache_format_version":true,"source":{},"kind":"raw","options":{}}',
            ):
                with self.subTest(payload=payload):
                    metadata = {cache_provenance.CACHE_METADATA_KEY: payload}
                    parquet.write_table(table.replace_schema_metadata(metadata), path)
                    self.assertIsNone(data_loader._read_parquet_cache(path, context=context))


@unittest.skipUnless(HAS_PYARROW and polars_loader.POLARS_AVAILABLE, "Requires Polars and PyArrow")
class WideFrameTests(unittest.TestCase):
    def test_late_text_after_numeric_inference_is_never_silently_replaced(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "mixed.csv"
            path.write_bytes(b"value\n" + b"1\n" * 50_001 + b"late text\n")
            cache = path.with_suffix(".parquet")
            with mock.patch.object(data_loader, "_disk_cache_config", return_value=_config(cache)):
                # Simulate a previously cached partial conversion of this exact file.
                previous = polars_loader.pl.DataFrame({"value": [1] * 50_001 + [None]})
                with (
                    mock.patch.object(cache_provenance, "CACHE_FORMAT_VERSION", 1),
                    mock.patch.object(data_loader, "load_csv_with_polars", return_value=previous),
                ):
                    old = data_loader.load_simulation_data(str(path), use_column_subset=False)
                self.assertTrue(pd.isna(old["value"].iloc[-1]))
                self.assertTrue(cache.is_file())
                result = data_loader.load_simulation_data(str(path), use_column_subset=False)
            self.assertEqual(len(result), 50_002)
            self.assertEqual(result["value"].iloc[-1], "late text")

    def test_wide_derivation_keeps_row_order_and_optional_groups_without_altering_source(self):
        raw = pd.DataFrame({
            "time_step": [365, 366], "time_in_years": [-1., -1.],
            "total_population": [100, 200], "total_currently_infected": [10, 40],
            "total_deaths": [0, 1], "total_with_resistance": [2, 3],
            "sample_microbiome_acquisitions_on_drug": [1, 5],
            "sample_microbiome_acquisitions_off_drug": [4, 3],
            "partial_microbiome_acquisitions_on_drug": [1, 2],
            **{f"extra_{i}": [i, i + 1] for i in range(513)},
            "unsigned": pd.Series([2**63 + 1, 2**63 + 3], dtype="uint64"),
        })
        before = raw.copy(deep=True)
        for enabled in (False, True):
            with self.subTest(enabled=enabled), mock.patch.object(
                data_loader, "safe_divide", side_effect=AssertionError("Unexpected pandas fallback")
            ):
                result = data_loader.preprocess_data(raw, enable_microbiome_aggregates=enabled)
                pd.testing.assert_frame_equal(raw, before)
                np.testing.assert_allclose(result["time_in_years"].tolist(), [1., 366 / 365])
                np.testing.assert_allclose(result["infection_proportion"].tolist(), [0.1, 0.2])
                self.assertEqual(result["unsigned"].tolist(), [2**63 + 1, 2**63 + 3])
                self.assertNotIn("partial_microbiome_acquisitions_total", result)
                total = "sample_microbiome_acquisitions_total"
                if enabled:
                    self.assertEqual(result[total].tolist(), [5, 8])
                else:
                    self.assertNotIn(total, result)

    def test_wide_conversion_preserves_nulls_and_retries_the_entire_frame_on_arrow_failure(self):
        pl = polars_loader.pl
        frame = pl.DataFrame({
            **{f"extra_{i}": [i, i + 1] for i in range(513)},
            "tail": [float("nan"), None],
        })
        actual = polars_loader.polars_to_pandas(frame)
        self.assertEqual(actual.columns.tolist(), frame.columns)
        self.assertEqual(actual["tail"].isna().tolist(), [False, True])
        convert = pl.DataFrame.to_pandas

        def fail_at_tail(part, *args, **kwargs):
            if kwargs.get("use_pyarrow_extension_array") and "tail" in part.columns:
                raise RuntimeError("Arrow conversion failure")
            return convert(part, *args, **kwargs)

        with (
            mock.patch.object(pl.DataFrame, "to_pandas", fail_at_tail),
            self.assertLogs(polars_loader.logger, level="WARNING"),
        ):
            fallback = polars_loader.polars_to_pandas(frame)
        pd.testing.assert_frame_equal(fallback, frame.to_pandas())


if __name__ == "__main__":
    unittest.main()
