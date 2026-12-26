"""Compare native regional validation and the original projection."""

import io
import os
from pathlib import Path
import signal
import tempfile
import threading
import unittest
from unittest.mock import Mock, patch

import pandas as pd

from . import calibration_summary as summary
from . import regional_csv
from .cache_provenance import SourceChangedError
from .test_regional_resistance_sidecar import (
    BACTERIA, DRUGS, full_frame, set_pair, sidecar_frame, targets,
)


class RegionalTileTests(unittest.TestCase):
    def test_index_rejects_excess_window_fields_before_launching_the_parser(self):
        # The omitted first day shares an inference batch with the selected one.
        with self.assertRaisesRegex(ValueError, "window width"):
            regional_csv._index_tiles(io.BytesIO(b"0,0,0\n1,1\n"), 2, 2, {1}, 2)

    def test_window_rejects_structural_bytes_before_pandas(self):
        for row in (b"0,\r1\n", b"0,1\0\n", b'0,"1"\n'):
            with (
                self.subTest(row=row),
                patch.object(os, "pread", return_value=row, create=True),
                patch.object(pd, "read_csv", side_effect=AssertionError("unexpected parse")),
                self.assertRaisesRegex(ValueError, "Unsupported regional window"),
            ):
                regional_csv._window_batch(-1, b"time_step,n\n", 0, len(row), 0, 1, ["time_step"], {0})

    def test_failed_validator_prevents_the_next_window_read(self):
        child = Mock()
        child.poll.return_value = 1
        with (
            patch.object(os, "pread", create=True) as read,
            self.assertRaisesRegex(ValueError, "Incomplete regional validation"),
        ):
            regional_csv._window_batch(-1, b"", 0, 1, 0, 1, [], {0}, {child: (-1, 1)})
        read.assert_not_called()

    def test_compaction_keeps_exact_nonzero_tokens_and_every_infected_count(self):
        body = bytearray(
            b"0,0,0,0,0,0,0,12,0,0,10,0,0,0\n"
            b"3,2,0.0000000001,0,0,3,2.9999999999999996,1,0,0.0,0.0,0,0,0\n"
        )
        read_csv = pd.read_csv
        parsed = []

        def capture(stream, **kwargs):
            parsed.append(stream.getvalue())
            return read_csv(stream, **kwargs)

        with patch.object(pd, "read_csv", side_effect=capture):
            regional_csv._validate_tile(body, 7)
        self.assertEqual(len(parsed), 1)
        self.assertEqual(
            parsed[0],
            b"0,0\n12,0\n10,0\n3,0\n2,0.0000000001\n3,2.9999999999999996\n1,0\n0,0.0\n0.0,0\n",
        )

    def test_compaction_checks_each_group_and_does_not_hide_malformed_pairs(self):
        for group in (
            b"1.5,0,0,0,0,0,0", b"1,2,0,0,0,0,0", b"1,0,0,2,0,0,0", b"1,0,0,0,0,2,0",
            b"1,0,0,0,0.000000002,0,0", b"1,0,0,10,0,0,0", b"1,0,0,0,,0,0",
            b"1,0,0,0;0,0,0,0", b"1,0,0,0\0,0,0,0", b"1,0,0,00,0,0,0",
        ):
            body = b"10,0,0,0,0,0,0," + group + b",10,0,0,0,0,0,0\n"
            with self.subTest(group=group), self.assertRaises(ValueError):
                regional_csv._validate_tile(bytearray(body), 7)

    def test_group_boundaries_missing_values_and_precision(self):
        regional_csv._validate_tile(bytearray(b"1,1,1.000000001,3,2,1.2\n0,0,0,5,1,1\n"), 3)
        for body in (
            b"1,2,0,5,1,1\n", b"2,1,1.000000002\n", b"2,1.5,0\n",
            b"1.1,1,1\n", b"1,,0\n", b"1,1,\n", b"1,True,1\n",
            b"0,00000000000000000001,0\n", b"1,1,0\n00000000000000000001,1,1\n",
            b"9007199254740992,9007199254740993,0\n", b"1,1,NaN\n", b"1,1,-1\n",
        ):
            with self.subTest(body=body), self.assertRaises(ValueError):
                regional_csv._validate_tile(bytearray(body), 3)


@unittest.skipUnless(hasattr(os, "pread"), "Requires independent reads of the same descriptor")
class RegionalReaderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        frame = sidecar_frame(steps=range(8), run_id=0)
        set_pair(frame, BACTERIA[0], [3] * 8, [2] * 8, [1] * 8)
        cls.prefix = f"regional_resistance_africa_{BACTERIA[0]}_{DRUGS[0]}"
        # The omitted first day still affects the first batch's dtype. The
        # final batch is short. No rows in the middle batch are retained.
        frame[cls.prefix + "_any_r_sum"] = [
            "0.12345678901234567", "1", "0", "1", "0", "0", "0.9999999999999998", "0",
        ]
        cls.columns = frame.columns
        cls.lines = frame.to_csv(index=False, lineterminator="\n").encode("ascii").splitlines(True)
        cls.full = full_frame(steps=range(8), run_id=0)

    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.path = Path(root.name) / "simulation_summary_123456_repeat_2.csv"
        self.sidecar = summary._regional_sidecar_path(self.path)
        self.sidecar.write_bytes(b"".join(self.lines))

    def replace(self, day, column, value):
        lines = self.lines.copy()
        fields = lines[day + 1].rstrip(b"\n").split(b",")
        fields[self.columns.get_loc(column)] = value
        lines[day + 1] = b",".join(fields) + b"\n"
        self.sidecar.write_bytes(b"".join(lines))

    def read(self, workers):
        frame, reason = summary._load_regional_resistance_sidecar(
            self.path, self.full, [1, 2, 6], targets(), targets(), chunk_size=3, regional_workers=workers,
        )
        self.assertIsNone(reason)
        return frame

    def test_exact_retained_values_types_attributes_order_and_report(self):
        expected = self.read(1)
        expected_table, _ = summary._calculate_regional_resistance_table(expected, targets(), targets())
        for workers in (2, 4):
            with (
                self.subTest(workers=workers),
                patch.object(summary, "_read_regional_projection", side_effect=AssertionError("fallback")),
                patch.object(regional_csv, "_window_batch", wraps=regional_csv._window_batch) as window,
                patch.object(regional_csv, "_TILE_ROWS", 2),
            ):
                actual = self.read(workers)
                self.assertEqual(window.call_count, 2)
                pd.testing.assert_frame_equal(actual, expected, check_exact=True)
                self.assertEqual(actual.attrs, expected.attrs)
                table, _ = summary._calculate_regional_resistance_table(actual, targets(), targets())
                pd.testing.assert_frame_equal(table, expected_table, check_exact=True)

    def test_validation_still_covers_unselected_days_and_reports_original_errors(self):
        for day, column, value, error in (
            (0, self.prefix + "_positive_count", b"4", "positive counts"),
            (4, self.prefix + "_any_r_sum", b"2.1", "sums exceed"),
            (7, "run_id", b"123456", "run_id"),
            (3, "time_step", b"2", "unique and increasing"),
            (4, "regional_resistance_collected", b"0", "collection marker"),
        ):
            with self.subTest(day=day, column=column):
                self.replace(day, column, value)
                with self.assertRaisesRegex(ValueError, error):
                    self.read(3)

    def test_historical_inputs_and_nonprojected_fields_defer_to_general_reader(self):
        for column, value in (
            (self.prefix + "_positive_count", b'"2"'),
            (self.prefix + "_positive_count", b"00000000000000000002"),
            (self.prefix + "_any_r_sum", b"1e-9"),
            (self.columns[-1], b"3"),
        ):
            with self.subTest(column=column):
                self.replace(4, column, value)
                expected = self.read(1)
                with patch.object(summary, "_read_regional_projection",
                                  wraps=summary._read_regional_projection) as general:
                    actual = self.read(3)
                    general.assert_called_once()
                pd.testing.assert_frame_equal(actual, expected, check_exact=True)

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux isolated validators")
    def test_isolated_workers_check_every_day_and_preserve_window_order(self):
        expected = self.read(1)
        started = []
        launch = regional_csv.subprocess.Popen

        def record(*args, **kwargs):
            child = launch(*args, **kwargs)
            started.append(child)
            return child

        with (
            patch.object(regional_csv, "_PROCESS_MIN_BYTES", 0),
            patch.object(regional_csv, "_TILE_ROWS", 2),
            patch.object(regional_csv.subprocess, "Popen", side_effect=record),
        ):
            with (
                patch.object(summary, "_read_regional_projection", side_effect=AssertionError("fallback")),
                patch.object(regional_csv, "_window_batch", wraps=regional_csv._window_batch) as window,
            ):
                actual = self.read(4)
                self.assertEqual([call.args[4:6] for call in window.call_args_list], [(0, 3), (6, 8)])
                self.assertEqual([child.returncode for child in started], [0, 0, 0])
                pd.testing.assert_frame_equal(actual, expected, check_exact=True)
                self.assertEqual(actual.attrs, expected.attrs)

            self.replace(4, self.prefix + "_positive_count", b"4")
            with self.assertRaisesRegex(ValueError, "positive counts"):
                self.read(3)
            self.assertEqual(len(started), 5)
            self.assertTrue(all(child.returncode is not None for child in started))
            self.assertTrue(any(child.returncode for child in started))

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux isolated validators")
    def test_quoted_window_preserves_general_reader_and_reaps_validators(self):
        self.replace(0, self.prefix + "_positive_count", b'"2"')
        expected = self.read(1)
        children = [Mock(), Mock()]
        for child in children:
            child.poll.return_value = None
            child.wait.return_value = -signal.SIGKILL
        with (
            patch.object(regional_csv, "_PROCESS_MIN_BYTES", 0),
            patch.object(regional_csv.subprocess, "Popen", side_effect=children),
            patch.object(summary, "_read_regional_projection", wraps=summary._read_regional_projection) as general,
        ):
            actual = self.read(3)
            general.assert_called_once()
            pd.testing.assert_frame_equal(actual, expected, check_exact=True)
        for child in children:
            child.kill.assert_called_once()
            child.wait.assert_called_once()

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux isolated validators")
    def test_cancellation_during_tokenization_stops_reads_and_reaps_both_workers(self):
        child, sibling = Mock(), Mock()
        child.poll.return_value = sibling.poll.return_value = None
        sibling.wait.return_value = -signal.SIGKILL
        original = pd.read_csv

        def reading(stream, *args, **kwargs):
            if not isinstance(stream, regional_csv._WindowStream):
                return original(stream, *args, **kwargs)
            self.assertTrue(stream.read(1))
            child.poll.return_value = child.wait.return_value = -signal.SIGTERM
            stream.read1(1)
            self.fail("continued tokenizing after cancellation")

        with (
            patch.object(regional_csv, "_PROCESS_MIN_BYTES", 0),
            patch.object(regional_csv.subprocess, "Popen", side_effect=[child, sibling]),
            patch.object(pd, "read_csv", side_effect=reading),
            patch.object(summary, "_read_regional_projection", side_effect=AssertionError("retry")),
            self.assertRaises(SystemExit) as cancelled,
        ):
            self.read(3)
        self.assertEqual(cancelled.exception.code, 128 + signal.SIGTERM)
        sibling.kill.assert_called_once()
        child.wait.assert_called_once()
        sibling.wait.assert_called_once()

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux isolated validators")
    def test_replaced_source_after_index_aborts_before_launch(self):
        index = regional_csv._index_tiles

        def replace(*args):
            result = index(*args)
            other = self.sidecar.with_suffix(".other")
            other.write_bytes(self.sidecar.read_bytes())
            other.replace(self.sidecar)
            return result

        with (
            patch.object(regional_csv, "_PROCESS_MIN_BYTES", 0),
            patch.object(regional_csv, "_index_tiles", side_effect=replace),
            patch.object(regional_csv.subprocess, "Popen") as launch,
            patch.object(summary, "_read_regional_projection", side_effect=AssertionError("retry")),
            self.assertRaises(SourceChangedError),
        ):
            self.read(3)
        launch.assert_not_called()

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux isolated validators")
    def test_absent_markers_are_incomplete_even_after_a_clean_exit(self):
        children = [Mock(), Mock()]
        for child in children:
            child.poll.return_value = child.wait.return_value = 0
        expected = self.read(1)
        with (
            patch.object(regional_csv, "_PROCESS_MIN_BYTES", 0),
            patch.object(regional_csv.subprocess, "Popen", side_effect=children),
            patch.object(summary, "_read_regional_projection", wraps=summary._read_regional_projection) as general,
        ):
            actual = self.read(3)
            general.assert_called_once()
            pd.testing.assert_frame_equal(actual, expected, check_exact=True)
        for child in children:
            child.wait.assert_called_once()

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux isolated validators")
    def test_partial_start_reaps_the_first_child_and_propagates_cancellation(self):
        for code, error in ((-signal.SIGINT, KeyboardInterrupt), (-signal.SIGTERM, SystemExit)):
            child = Mock()
            child.poll.return_value = None
            child.wait.return_value = code
            with (
                self.subTest(code=code),
                patch.object(regional_csv, "_PROCESS_MIN_BYTES", 0),
                patch.object(regional_csv.subprocess, "Popen", side_effect=[child, OSError("cannot start")]),
                patch.object(summary, "_read_regional_projection", side_effect=AssertionError("retry")),
                self.assertRaises(error),
            ):
                self.read(3)
            child.kill.assert_called_once()
            child.wait.assert_called_once()

    def test_worker_cancellation_joins_threads_and_never_retries(self):
        threads = set()

        def interrupt(*args):
            threads.add(threading.current_thread())
            raise KeyboardInterrupt

        with (
            patch.object(regional_csv, "_validate_tile", side_effect=interrupt),
            patch.object(summary, "_read_regional_projection", side_effect=AssertionError("retry")),
            self.assertRaises(KeyboardInterrupt),
        ):
            self.read(3)
        self.assertTrue(threads)
        self.assertFalse(any(thread.is_alive() for thread in threads))

    def test_source_change_during_failed_read_prevents_retry(self):
        def fail(*args):
            with self.sidecar.open("ab") as handle:
                handle.write(b"\n")
            raise ValueError("parse failed")

        with (
            patch.object(regional_csv, "_validate_tile", side_effect=fail),
            patch.object(summary, "_read_regional_projection", side_effect=AssertionError("retry")),
            self.assertRaises(SourceChangedError),
        ):
            self.read(2)


if __name__ == "__main__":
    unittest.main()
