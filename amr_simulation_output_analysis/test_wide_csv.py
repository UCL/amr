"""Differential and failure checks for the wide CSV reader."""

from __future__ import annotations

from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import redirect_stdout
from functools import partial
import gc
import hashlib
import io
from itertools import combinations
import mmap
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import threading
import traceback
import unittest
from unittest.mock import Mock, patch
import warnings
import weakref

import numpy as np
import pandas as pd

from . import data_loader, node_analysis_protocol as protocol, wide_csv, worker_lifetime
from .cache_provenance import SourceChangedError, source_fingerprint


def _scan_bytes(data):
    with tempfile.TemporaryFile() as source:
        source.write(data)
        source.seek(0)
        return protocol._digest_and_lengths(source)


def _results(frames, positions, *, mapped):
    """Parsed batch frames as the parent loads worker results."""
    results, batches = [], []
    for frame in frames:
        text = frame.select_dtypes(exclude=list(wide_csv._NUMERIC))
        batch = wide_csv._Batch(0, 0, len(frame), len(text.columns), 1 << 20)
        with tempfile.TemporaryFile() as output:
            wide_csv._write_batch(output, frame, batch)
            output.flush()
            output.seek(0)
            source = (mmap.mmap(output.fileno(), 0, access=mmap.ACCESS_READ) if mapped
                      else io.BytesIO(output.read()))
            results.append(wide_csv._load_batch(source, batch, positions))
        batches.append(batch)
    return results, batches


def _reference_counts_only(test):
    """Disable cyclic collection, which would hide a reference cycle."""
    if gc.isenabled():
        gc.disable()
        test.addCleanup(gc.enable)


class _Held:
    """Stands in for the mappings and consolidated arrays behind every copy."""


class WorkerBudgetTests(unittest.TestCase):
    def test_limits_by_memory_affinity_and_useful_batches(self):
        batches = [wide_csv._Batch(0, 2 ** 28, wide_csv.BATCH_ROWS, 0, 0)] * 10

        def workers(cpus, gib, mode="batched"):
            memory = gib * 2 ** 30 if gib is not None else None
            return wide_csv._worker_count(cpus, memory, batches, 60000, 10000, mode)

        self.assertEqual(workers(1, 128), 0)
        self.assertEqual(workers(8, None), 0)
        self.assertLess(workers(8, 8), 2)
        self.assertEqual(workers(3, 128), 3)
        self.assertEqual(workers(20, 128), 5)
        self.assertEqual(workers(20, 128, "inferred"), len(batches))

    def test_verified_full_uses_only_available_slots_after_regional_reservation(self):
        full = wide_csv._Batch(0, 512 * 1024**2, wide_csv.BATCH_ROWS, 0, 0)
        tail = wide_csv._Batch(0, 56 * 1024**2, 224, 0, 0)
        batches = [full] * 17 + [tail]

        def readers(cpus, gib, *, verified=True):
            return wide_csv._worker_count(
                cpus, gib * 1024**3, batches, 64880, 16679, "batched", verified_full=verified,
            )

        # Regional CPUs and memory have already been deducted. Another CPU
        # stays with the parent while it starts and monitors the readers.
        self.assertEqual(readers(48 - 6, 256), 18)
        self.assertEqual(readers(24 - 6, 256), 17)
        self.assertEqual(readers(23 - 6, 256), 9)
        self.assertEqual(readers(48 - 6, 256, verified=False), 9)
        self.assertEqual(readers(48 - 6, 216), 17)
        self.assertEqual(readers(48 - 6, 192), 9)
        self.assertEqual(readers(48 - 6, 96), 6)
        batches[-1] = full
        self.assertEqual(readers(24 - 6, 256), 9)

    def test_capped_full_pool_charges_all_files_and_the_larger_phase(self):
        batches = [wide_csv._Batch(0, 512 * 1024**2, wide_csv.BATCH_ROWS, 0, 0)] * 18
        gib = 1024**3

        def readers(cpus, memory, *, verified=True, mode="batched", selected=16679):
            return wide_csv._worker_count(
                cpus, memory, batches, 64871, selected, mode,
                verified_full=verified, worker_limit=wide_csv._PARSER_LIMIT,
            )

        self.assertEqual(readers(42, 56 * gib), 9)
        self.assertEqual(readers(6, 56 * gib), 5)  # Parent keeps one CPU.
        self.assertEqual(readers(42, 56 * gib, verified=False), 0)
        self.assertEqual(readers(42, 56 * gib, mode="inferred"), 0)
        self.assertEqual(readers(42, 56 * gib, selected=40000), 0)
        self.assertEqual(readers(42, 22 * gib), 0)  # Parent assembly would not fit.
        files = sum(8192 + 32 * 16679 + 8 * b.rows * 16679 for b in batches)
        gross = ((files + 9 * wide_csv._PARSER_LIMIT) * 4 + 2) // 3
        self.assertEqual(readers(42, gross), 9)
        self.assertEqual(readers(42, gross - 1), 8)
        batches[0] = batches[0]._replace(length=gib)
        self.assertEqual(readers(42, 56 * gib), 0)

    @unittest.skipUnless(sys.platform == "linux", "Linux address-space limit")
    def test_worker_never_raises_an_inherited_limit(self):
        import resource

        for soft, hard, expected in (
            (resource.RLIM_INFINITY, resource.RLIM_INFINITY, 90),
            (80, 100, 80), (120, 120, 90),
        ):
            with patch.object(resource, "getrlimit", return_value=(soft, hard)), patch.object(
                resource, "setrlimit"
            ) as install:
                wide_csv._limit_address_space(90)
                install.assert_called_once_with(resource.RLIMIT_AS, (expected, expected))

    @unittest.skipUnless(sys.platform == "linux", "Linux address-space limit")
    def test_bounded_plan_does_not_require_an_unbounded_pool(self):
        batches = [wide_csv._Batch(0, 512 * 1024**2, wide_csv.BATCH_ROWS, 0, 0)] * 18
        args = (42, 34 * 1024**3, batches, 64880, 16743, "batched")
        self.assertLess(wide_csv._worker_count(*args), 2)
        self.assertEqual(wide_csv.reader_plan(*args, verified_full=True), (5, wide_csv._PARSER_LIMIT))
        self.assertLess(wide_csv.reader_plan(*args, verified_full=False)[0], 2)

    def test_verified_full_keeps_smaller_jobs_and_wide_selections_on_original_budget(self):
        batch = wide_csv._Batch(0, 256 * 1024**2, wide_csv.BATCH_ROWS, 0, 0)

        def readers(gib, length, selected):
            return wide_csv._worker_count(
                12, gib * 1024**3, [batch._replace(length=length)] * 6, 8192, selected,
                "batched", verified_full=True,
            )

        self.assertEqual(readers(128, batch.length, 1024), 6)
        self.assertEqual(readers(96, batch.length, 1024), 3)
        self.assertEqual(readers(128, wide_csv._MIN_BYTES - 1, 1024), 3)
        self.assertEqual(readers(128, batch.length, 8192), 3)
        self.assertEqual(wide_csv._worker_count(
            2, 128 * 1024**3, [batch, batch._replace(rows=1)], 8192, 1024,
            "batched", verified_full=True,
        ), 2)

    @unittest.skipUnless(hasattr(os, "sched_getaffinity"), "Linux cgroup budgets")
    def test_tighter_ancestor_limits_both_memory_and_cpu(self):
        with tempfile.TemporaryDirectory() as folder:
            parent = Path(folder)
            child = parent / "attempt"
            child.mkdir()
            (child / "cpu.max").write_text("max 100000")
            (parent / "cpu.max").write_text("280000 100000")
            (child / "memory.max").write_text("4096")
            (child / "memory.current").write_text("1024")
            (parent / "memory.high").write_text("8192")
            (parent / "memory.current").write_text("7800")
            with (
                patch.object(wide_csv.cache_provenance, "active_cgroups", return_value=(child, parent)),
                patch.object(os, "sched_getaffinity", return_value=set(range(8))),
                patch.object(os, "process_cpu_count", return_value=8, create=True),
            ):
                self.assertEqual(wide_csv.available_cpus(), 2)
                self.assertEqual(wide_csv.available_memory(), 392)
                (parent / "cpu.max").write_text("invalid")
                (parent / "memory.current").unlink()
                self.assertEqual(wide_csv.available_cpus(), 1)
                self.assertIsNone(wide_csv.available_memory())

    def test_hash_scan_matches_serial_batches_across_blocks_and_short_tail(self):
        header = ",".join(f"c{i}" for i in range(512)).encode() + b"\n"
        row = b"0;1," + b"0," * 510 + b"1\n"
        data = header + row * wide_csv.BATCH_ROWS + row.replace(b"0;1", b"1;2;3")
        digest, lengths = _scan_bytes(data)
        self.assertEqual(digest, hashlib.sha256(data).hexdigest())
        self.assertEqual(lengths, (len(header),) + (len(row),) * wide_csv.BATCH_ROWS + (len(row) + 2,))
        expected = wide_csv._index(io.BytesIO(data), ["c0", "c1"], "batched", size=len(data))
        stream = io.BytesIO(data)
        with patch.object(stream, "readline", wraps=stream.readline) as reads:
            actual = wide_csv._index(stream, ["c0", "c1"], "batched", size=len(data), lengths=lengths)
        self.assertEqual(expected, actual)
        self.assertEqual(reads.call_count, 3)  # Header and one row per batch
        with self.assertRaises(SourceChangedError):
            wide_csv._index(io.BytesIO(header + b"1" + data[len(header):-1]), ["c0"], "batched", lengths=lengths)

    def test_declined_index_still_hashes_the_entire_stream(self):
        row = b"0," * 511 + b"1\n"
        data = row * 2048
        for raw in (b"\n" + data, data[:-1], data + b"\n"):
            digest, lengths = _scan_bytes(raw)
            self.assertIsNone(lengths)
            self.assertEqual(digest, hashlib.sha256(raw).hexdigest())

    def test_malformed_suffix_cannot_grow_the_index(self):
        header = ",".join(f"c{i}" for i in range(512)).encode() + b"\n"
        row = b"0," * 511 + b"0\n"
        for suffix in (b"\n", row):
            stream = io.BytesIO(header + row + suffix)
            with self.assertRaises(ValueError):
                wide_csv._index(stream, ["c0"], "batched", size=len(header) + len(row))

    def test_vector_and_literal_results_must_fit_before_launch(self):
        # Only one selected column, but 40 result files alone exceed 4 GiB.
        header = ",".join(f"c{i}" for i in range(512)).encode() + b"\n"
        row = b";" * 65536 + b",0" * 511 + b"\n"
        for mode in ("batched", "inferred", "literal"):
            with self.subTest(mode=mode):
                _, _, (batch,) = wide_csv._index(io.BytesIO(header + row), ["c0"], mode)
                self.assertEqual(batch.text_columns, 1)
                self.assertGreaterEqual(batch.text_limit, 65536)
                full = wide_csv._Batch(0, batch.length * 2048, 2048, 1, batch.text_limit * 2048)
                self.assertEqual(wide_csv._worker_count(8, 4 * 2 ** 30, [full] * 40, 512, 1, mode), 0)

    def test_later_text_growth_declines_before_writing(self):
        output = io.BytesIO()
        frame = pd.DataFrame({0: [";", "a;" * 1024]})
        with self.assertRaisesRegex(ValueError, "budget"):
            wide_csv._write_batch(output, frame, wide_csv._Batch(0, 4096, 2, 1, 128))
        self.assertEqual(output.tell(), 0)

    def test_literal_text_round_trip_without_json_expansion(self):
        text = "\x01\\" * 1024
        frame = pd.DataFrame({0: ["", text, ""]}, dtype=str)
        batch = wide_csv._Batch(0, 4096, 3, 1, len(text) + 2)
        output = io.BytesIO()
        wide_csv._write_batch(output, frame, batch)
        self.assertLess(output.tell(), len(text) + 128)
        output.seek(0)
        pd.testing.assert_frame_equal(wide_csv._read_batch(output, batch, [0]), frame)


class ProjectionTests(unittest.TestCase):
    """Fields dropped ahead of pandas must not change the ones it parses."""

    @staticmethod
    def encode(rows, columns):
        return b"".join(b",".join([row[i] for i in columns]) + b"\n" for row in rows)

    @staticmethod
    def project(raw, width, positions):
        stream = wide_csv._project(raw, width, positions)
        return None if stream is None else stream.getvalue()

    def parse(self, rows, positions):
        """One batch as its worker parses it, and the text given to pandas."""
        width = len(rows[0])
        raw = self.encode(rows, range(width))
        batch = wide_csv._Batch(0, len(raw), len(rows), 0, 0)
        with tempfile.TemporaryFile() as source, patch.object(pd, "read_csv", wraps=pd.read_csv) as read:
            source.write(raw)
            source.flush()
            frame = wide_csv._parse(source.fileno(), batch, width, positions, "batched")
        return frame, read.call_args.args[0].getvalue()

    def test_default_report_shape_is_projected(self):
        # The default report selects just over a quarter of its source fields.
        width, count = 64704, 16633
        self.assertTrue(wide_csv._should_project("batched", width, count))
        positions = np.sort(np.random.default_rng(0).choice(width, count, replace=False)).tolist()
        rows = [[b"%d" % (step * i % 1009) for i in range(width)] for step in (1, 2, 3)]
        actual = self.project(self.encode(rows, range(width)), width, positions)
        self.assertEqual(actual, self.encode(rows, positions))

    def test_default_width_contiguous_runs_cross_several_blocks(self):
        width = 64_704
        counts = [13_020] + [201] * 13 + [200] * 5
        wanted = []
        start = 0
        for count in counts:
            wanted.extend(range(start, start + count))
            start += count + 2500
        self.assertEqual(len(wanted), 16_633)
        self.assertLess(wanted[-1], width)
        rows = [[str((i * step + step) % 1009).encode() for i in range(width)] for step in range(1, 5)]
        raw = self.encode(rows, range(width))
        with patch.object(np, "repeat", side_effect=AssertionError("unexpected per-byte gather")):
            for block_size in (1, 256 * 1024):
                with patch.object(wide_csv, "_PROJECT_BYTES", block_size):
                    self.assertEqual(self.project(raw, width, wanted), self.encode(rows, wanted))

    def test_long_run_rejects_ambiguous_or_short_later_rows(self):
        good = b"1," * 63 + b"1\n"
        for later in (b" " + good, b"\t" + good, good[2:], b"1," + good):
            for block_size in (1, 1024):
                with patch.object(wide_csv, "_PROJECT_BYTES", block_size):
                    self.assertIsNone(self.project(good + later, 64, list(range(32))))

    def test_long_runs_copy_only_the_original_bytes_and_exact_row_endings(self):
        rows = [[str(i * j).encode() if i % 11 else b"" for i in range(300)] for j in (0, 3, 11)]
        raw = self.encode(rows, range(300))
        with patch.object(np, "repeat", side_effect=AssertionError("per-byte gather")):
            for positions in (list(range(100)), list(range(1, 99)) + list(range(150, 300)),
                              list(range(0, 55)) + list(range(101, 171)) + list(range(211, 245))):
                self.assertEqual(self.project(raw, 300, positions), self.encode(rows, positions))
            self.assertIsNone(self.project(b" " + raw, 300, list(range(100))))

    def test_oversized_row_returns_to_original_reader_before_allocating_arrays(self):
        raw = b"0," * 511 + b"1" * (1024 * 1024) + b"\n"
        with patch.object(np, "logical_or", side_effect=AssertionError("oversized block")):
            self.assertIsNone(self.project(raw, 512, [0, 1]))

    def test_dense_selections_and_other_modes_keep_the_original_parse(self):
        self.assertTrue(wide_csv._should_project("batched", 512, 256))
        self.assertFalse(wide_csv._should_project("batched", 512, 257))
        for mode in ("inferred", "literal"):
            self.assertFalse(wide_csv._should_project(mode, 64704, 16633))

    def test_every_selection_keeps_exactly_its_own_fields(self):
        values = [b"", b"0", b"-0.0", b"12345", b"1;2 3", b"9007199254740993", b"1.5e-87"]
        width = 6
        # No two rows place their delimiters alike.
        rows = [[values[(5 * row + 3 * i) % len(values)] for i in range(width)] for row in range(5)]
        raw = self.encode(rows, range(width))
        for count in range(1, width + 1):
            for columns in combinations(range(width), count):
                expected = self.encode(rows, columns)
                if b"\n\n" in b"\n" + expected:
                    expected = None  # pandas would skip the empty line
                for size in (1, 50, len(raw)):  # One row, two rows and the whole batch at a time
                    with self.subTest(columns=columns, size=size), patch.object(wide_csv, "_PROJECT_BYTES", size):
                        self.assertEqual(self.project(raw, width, list(columns)), expected)

    def test_unfamiliar_rows_and_orders_decline(self):
        for raw in (
            b"1,2,3,4\n5,6\n", b"1,2\n3,4,5,6\n",  # Enough fields in total, but not in each row
            b"1,2,3\n4,5\n", b"1,2,3\n\n",
            b"1, 2,3\n", b"1,\t2,3\n",  # A blank would move to the start of its line
        ):
            with self.subTest(raw=raw):
                self.assertIsNone(self.project(raw, 3, [1, 2]))
        for positions in ([2, 1], [1, 1]):
            with self.subTest(positions=positions):
                self.assertIsNone(self.project(b"1,2,3\n", 3, positions))
        self.assertEqual(self.project(b" 1,2, 3\n", 3, [1, 2]), b"2, 3\n")

    @unittest.skipUnless(hasattr(os, "pread"), "Requires positioned reads")
    def test_projected_batch_matches_the_original_parse(self):
        selected = {
            2: [b"0", b"-0", b"+7", b"0012", b"-9223372036854775808", b"9223372036854775807"],
            3: [b"-0.0", b"0.123456789012345679", b"", b"1.5e-87", b"4.9e-324", b"1.7e308"],
            4: [b"nan", b"-nan", b"NA", b"null", b"-1.#IND", b"-inf"],
            7: [b"9007199254740993", b"1", b"2", b"3", b"4", b"0.5"],  # Only its last row makes it float64
            8: [b"1;2", b"3; 4", b";", b"NA;", b"-0;", b"5;6"],
            11: [b"1", b"2", b"3", b"4", b"5", b""],
        }
        rows = [[selected[i][row] if i in selected else b" " * (row % 2) + b"x" * (row * i % 5)
                 for i in range(12)] for row in range(6)]
        positions = list(selected)
        with patch.object(wide_csv, "_project", return_value=None):
            expected, text = self.parse(rows, positions)
        self.assertEqual(text, self.encode(rows, range(12)))
        actual, text = self.parse(rows, positions)
        self.assertEqual(text, self.encode(rows, positions))
        pd.testing.assert_frame_equal(actual, expected, check_exact=True)
        for name in expected.select_dtypes(include=["int64", "float64"]):
            # Include signed zero, NaN payloads and large integers.
            self.assertEqual(actual[name].to_numpy().tobytes(), expected[name].to_numpy().tobytes())

    @unittest.skipUnless(hasattr(os, "pread"), "Requires positioned reads")
    def test_projected_batch_still_declines_ambiguous_types(self):
        for values in ((b"True", b"False"), (b"18446744073709551615", b"1"), (b"1;2", b"text")):
            rows = [[b"0", value, b"3;", b"0"] for value in values]
            with self.subTest(values=values), self.assertRaisesRegex(ValueError, "whole-file type inference"):
                self.parse(rows, [1, 2])

    @unittest.skipUnless(hasattr(os, "pread"), "Requires positioned reads")
    def test_declined_batch_reaches_pandas_whole(self):
        rows = [[b"x", b" 1", b"2;", b""], [b"", b"3", b"4;", b"y"]]
        frame, text = self.parse(rows, [1, 2])
        self.assertEqual(text, self.encode(rows, range(4)))
        pd.testing.assert_frame_equal(frame, pd.DataFrame({1: [1, 3], 2: ["2;", "4;"]}))


class AssemblyTests(unittest.TestCase):
    positions = [3, 5, 8, 13, 21, 34]
    # A direct int64 -> float32 cast rounds this value up. pandas first
    # concatenates to float64, then the Full loader's downcast rounds down.
    late = 2 ** 53 + 2 ** 29 + 1

    def frames(self):
        return [
            pd.DataFrame({3: [0, 1], 5: [-0.0, float("nan")], 8: [self.late, 7], 13: ["1;2", "3;4"],
                          21: [9007199254740993, 1], 34: [0.1, 0.2]}),
            pd.DataFrame({3: [2, 3], 5: [0.1, 1.5e-87], 8: [0.5, float("nan")], 13: ["5;6", "7;8"],
                          21: [2, 3], 34: [1e39, 0.3]}),
            pd.DataFrame({3: [4], 5: [16777217.0], 8: [9], 13: ["9;0"], 21: [4], 34: [-1.0]}),
        ]

    def test_mapped_and_streamed_results_match_concatenated_batches(self):
        late = np.array([self.late])
        self.assertNotEqual(late.astype(np.float32)[0], late.astype(np.float64).astype(np.float32)[0])
        expected = pd.concat(self.frames(), ignore_index=True)
        narrowed = expected.astype({5: "float32", 8: "float32"})
        downcast = [position != 34 for position in self.positions]
        for mapped in (False, True):
            results, batches = _results(self.frames(), self.positions, mapped=mapped)
            for result in results if mapped else ():
                for _, _, values in result.numbers:
                    self.assertTrue(values.flags.aligned)
                    self.assertFalse(values.flags.writeable)
            for threads, mask, wanted in ((1, None, expected), (3, downcast, narrowed)):
                with self.subTest(mapped=mapped, threads=threads):
                    actual = wide_csv._assemble(results, batches, self.positions, "batched", mask, threads)
                    pd.testing.assert_frame_equal(actual, wanted, check_exact=True)
                    for name in (3, 5, 8, 21, 34):
                        self.assertEqual(actual[name].to_numpy().tobytes(), wanted[name].to_numpy().tobytes())

    def test_assembly_keeps_batch_type_checks(self):
        vectors = self.frames()
        vectors[1][13] = [1.0, 2.0]
        results, batches = _results(vectors, self.positions, mapped=False)
        with self.assertRaisesRegex(ValueError, "Inconsistent vector columns"):
            wide_csv._assemble(results, batches, self.positions, "batched", None, 1)
        results, batches = _results(self.frames(), self.positions, mapped=False)
        with self.assertRaisesRegex(ValueError, "Mixed batch types"):
            wide_csv._assemble(results, batches, self.positions, "inferred", None, 1)
        with self.assertRaisesRegex(ValueError, "Incomplete result"):
            _results(self.frames()[:1], self.positions + [55], mapped=True)


class CopyLifecycleTests(unittest.TestCase):
    """Copies must not outlive the call, nor keep what they refer to alive."""

    def setUp(self):
        _reference_counts_only(self)
        self.errors, self.ran = {}, []

    def fail_copy(self, kind, key):
        self.errors[key] = kind(key)
        raise self.errors[key]

    def key(self, error):
        """Which of this test's exceptions an object is, or else its type."""
        return next((k for k, known in self.errors.items() if known is error), error and type(error))

    def attempt(self, threads, copy):
        """Assemble and catch like the reader. Only its handler refers to the error."""
        def assemble():
            held = _Held()
            self.held = weakref.ref(held)
            wide_csv._run([partial(copy, held, i) for i in range(4)], threads)

        try:
            assemble()
        except BaseException as error:
            self.assertEqual((error.__cause__, error.__suppress_context__), (None, False))
            self.frames = [frame.f_code.co_name for frame, _ in traceback.walk_tb(error.__traceback__)]
            return self.key(error), self.key(error.__context__)

    def assert_released(self):
        self.errors.clear()
        self.assertIsNone(self.held())
        self.assertFalse([thread for thread in threading.enumerate() if thread.name.startswith("csv-copy")])

    def test_budget_loss_drains_copy_pool_and_finishes_inline(self):
        threads = {}
        readings = Mock(side_effect=[True, False])

        def copy(i):
            threads[i] = threading.current_thread()

        wide_csv._run([partial(copy, i) for i in range(3)], 2, readings)
        self.assertIsNot(threads[0], threading.current_thread())
        self.assertFalse(threads[0].is_alive())
        self.assertIs(threads[1], threading.current_thread())
        self.assertIs(threads[2], threading.current_thread())

    def test_completed_copies_leave_no_thread_or_reference(self):
        self.assertIsNone(self.attempt(2, lambda held, i: self.ran.append(i)))
        self.assertEqual(sorted(self.ran), [0, 1, 2, 3])
        self.assert_released()

    def test_failed_copy_is_raised_unchanged_and_releases_every_copy(self):
        failing = threading.Event()

        def copy(held, i):
            if i == 0:
                failing.wait(30)  # Report the first submitted, not the first to fail
            if i < 2:
                failing.set()
                self.fail_copy(ValueError, i)

        self.assertEqual(self.attempt(2, copy), (0, None))
        self.assertEqual((self.frames[:3], self.frames[-2:]), (["attempt", "assemble", "_run"], ["copy", "fail_copy"]))
        self.assertEqual(sorted(self.errors), [0, 1])
        self.assert_released()

    def test_interrupt_withdraws_queued_copies_and_waits_for_running_ones(self):
        cancel = Future.cancel
        for kind in (KeyboardInterrupt, SystemExit):
            running, finish, withdrawn = threading.Barrier(3), threading.Event(), []
            self.ran.clear()

            def copy(held, i):
                running.wait(30)
                finish.wait(30)
                self.ran.append(i)

            def interrupt(future, timeout=None):
                running.wait(30)  # Two copies are running and two are queued
                self.fail_copy(kind, "interrupt")

            def withdraw(future):
                withdrawn.append(cancel(future))
                if len(withdrawn) == 2:
                    finish.set()
                return withdrawn[-1]

            with (
                self.subTest(kind=kind),
                patch.object(Future, "result", interrupt),
                patch.object(Future, "cancel", withdraw),
            ):
                self.assertEqual(self.attempt(2, copy), ("interrupt", None))
                self.assertEqual((sorted(self.ran), withdrawn), ([0, 1], [True, True]))
                self.assert_released()

    def test_interrupted_shutdown_still_releases_a_failed_copy(self):
        shutdown = ThreadPoolExecutor.shutdown

        def copy(held, i):
            if i == 1:
                self.fail_copy(MemoryError, "copy")

        def interrupted(pool, **options):
            shutdown(pool, **options)
            self.fail_copy(KeyboardInterrupt, "interrupt")

        with patch.object(ThreadPoolExecutor, "shutdown", interrupted):
            self.assertEqual(self.attempt(2, copy), ("interrupt", "copy"))
        self.assert_released()

    def test_copies_finish_in_the_caller_when_a_thread_cannot_start(self):
        def refused(thread):
            raise RuntimeError("can't start new thread")

        for fail, ran, outcome in ((None, [0, 1, 2, 3], None), (2, [0, 1, 2], (2, RuntimeError))):
            self.ran.clear()

            def copy(held, i):
                self.ran.append(i)
                if i == fail:
                    self.fail_copy(ValueError, i)

            with self.subTest(fail=fail):
                with patch.object(threading.Thread, "start", refused):
                    self.assertEqual(self.attempt(2, copy), outcome)
                self.assertEqual(self.ran, ran)
                self.assert_released()

    def test_caller_waits_for_the_pool_when_the_second_thread_cannot_start(self):
        start, shutdown, caller = threading.Thread.start, ThreadPoolExecutor.shutdown, threading.current_thread()
        for fail, ran, outcome in (
            (None, [1, 2, 3], None), (0, [], (0, RuntimeError)), (1, [], (1, RuntimeError)),
        ):
            started, joining, pooled, racing = [], threading.Event(), [], []
            self.ran.clear()

            def limited(thread):
                if started:
                    raise RuntimeError("can't start new thread")
                started.append(thread)
                start(thread)

            def join(pool, **options):
                joining.set()  # Copy 0 is still running, with the refused copy 1 queued behind it
                shutdown(pool, **options)

            def copy(held, i):
                if threading.current_thread() is caller:
                    racing.extend(thread for thread in started if thread.is_alive())
                    joining.set()  # Lets a caller that did not wait finish, to be reported below
                    self.ran.append(i)
                else:
                    joining.wait(30)  # The only thread is busy when the next cannot start
                    pooled.append(i)
                    if i == fail:
                        self.fail_copy(ValueError, i)

            with self.subTest(fail=fail):
                with (
                    patch.object(threading.Thread, "start", limited),
                    patch.object(ThreadPoolExecutor, "shutdown", join),
                ):
                    self.assertEqual(self.attempt(2, copy), outcome)
                # A failure in either copy is terminal, including the one
                # queued without a returned Future.
                self.assertEqual((pooled, self.ran, racing), ([0, 1], ran, []))
                self.assert_released()


class RawFrameTests(unittest.TestCase):
    def test_frame_bytes_matches_deep_memory_usage(self):
        frame = pd.DataFrame({
            "count": [1, 2, 3], "share": np.array([0.5, np.nan, 1.0], dtype="float32"),
            "flag": [True, False, True], "day": pd.to_datetime(["2020-01-01"] * 3),
            "vector": ["1;2", "3;4", "5;6"], "label": pd.Series(["a", None, "c"], dtype=object),
            "group": pd.Categorical(["x", "y", "x"]),
        })
        self.assertEqual(data_loader._frame_bytes(frame), frame.memory_usage(deep=True).sum())

    def test_dense_projection_matches_a_deep_copy_in_one_block_per_dtype(self):
        frame = pd.concat(
            [pd.DataFrame({f"c{i}": np.arange(4, dtype="int64") + i}) for i in range(150)]
            + [pd.DataFrame({"share": np.array([0.5, np.nan, -0.0, 1.0], dtype="float32"),
                             "vector": ["1;2", "3;4", "5;6", "7;8"]})],
            axis=1,
        )
        columns = ["vector", *(f"c{i}" for i in range(149, 20, -1)), "share"]
        projected = data_loader._dense_projection(frame, columns)
        pd.testing.assert_frame_equal(projected, frame.loc[:, columns].copy(deep=True), check_exact=True)
        self.assertEqual(projected["share"].to_numpy().tobytes(), frame["share"].to_numpy().tobytes())
        for name in columns[1:]:
            self.assertFalse(np.shares_memory(projected[name].to_numpy(), frame[name].to_numpy()))
        with warnings.catch_warnings():
            warnings.simplefilter("error", pd.errors.PerformanceWarning)
            projected["calendar_year"] = 1930.0


@unittest.skipUnless(hasattr(os, "memfd_create"), "Requires anonymous Linux descriptors")
class WideCSVTests(unittest.TestCase):
    def setUp(self):
        directory = self.enterContext(tempfile.TemporaryDirectory())
        self.path = Path(directory) / "source.csv"
        # Keep the test small, with two full batches and a distinct short tail.
        # The subprocess, parser, transfer and concatenation are real.
        self.enterContext(patch.object(wide_csv, "_MIN_BYTES", 0))
        self.enterContext(patch.object(wide_csv, "available_cpus", return_value=2))
        self.enterContext(patch.object(wide_csv, "available_memory", return_value=8 * 2 ** 30))
        names = ["time_step", "rate", "events", "run_id", "change", "literal"]
        padding = [f"unused_{i}" for i in range(512 - len(names))]
        self.columns = ["run_id", "events", "rate", "time_step"]
        with self.path.open("w", encoding="ascii", newline="") as output:
            output.write(",".join(names + padding) + "\n")
            for i in range(2 * wide_csv.BATCH_ROWS + 3):
                rate = ["-0.0", "0.123456789012345679", "", "1.5e-87"][i % 4]
                change = "2" if i < wide_csv.BATCH_ROWS else "2.5"
                literal = ["NA", "", "001", "null"][i % 4]
                output.write(f"{i},{rate},{i};0,9007199254740993,{change},{literal}")
                output.write(",0" * len(padding) + "\n")

    def assert_exact(self, actual, expected):
        self.assertIsNotNone(actual)
        pd.testing.assert_frame_equal(actual, expected, check_exact=True)
        for name in expected.select_dtypes(include=["int64", "float64"]):
            # Include signed zero, NaN payloads and large integers.
            self.assertEqual(actual[name].to_numpy().tobytes(), expected[name].to_numpy().tobytes())

    def test_full_reader_before_downcast(self):
        columns = self.columns + ["change"]
        with pd.read_csv(self.path, usecols=columns, low_memory=False,
                         chunksize=wide_csv.BATCH_ROWS) as reader:
            expected = pd.concat(reader, ignore_index=True)
        with patch.object(wide_csv.subprocess, "Popen", wraps=wide_csv.subprocess.Popen) as launch:
            actual = data_loader._read_simulation_subset(self.path, columns)
        self.assertEqual(launch.call_count, 2)
        self.assert_exact(actual, expected)

    def test_verified_full_starts_one_reader_per_batch_after_reservation(self):
        columns = self.columns + ["change"]
        with pd.read_csv(self.path, usecols=columns, low_memory=False,
                         chunksize=wide_csv.BATCH_ROWS) as reader:
            expected = pd.concat(reader, ignore_index=True)
        with self.path.open("rb") as stream:
            digest, lengths = protocol._digest_and_lengths(stream)
        identity = {**source_fingerprint(self.path), "sha256": digest}
        verified = protocol.VerifiedPlotSource(identity, 17, None, row_lengths=lengths)
        token = protocol.verified_plot_source.set(verified)
        self.addCleanup(protocol.verified_plot_source.reset, token)
        reserve = Mock(return_value=(4, 128 * 1024**3))
        budget = wide_csv.full_read_budget.set(reserve)
        self.addCleanup(wide_csv.full_read_budget.reset, budget)
        with (
            patch.object(wide_csv, "available_cpus", return_value=10),
            patch.object(wide_csv, "available_memory", return_value=160 * 1024**3),
            patch.object(wide_csv.subprocess, "Popen", wraps=wide_csv.subprocess.Popen) as launch,
        ):
            actual = wide_csv.read_projection(self.path, columns)
        reserve.assert_called_once()
        self.assertEqual(reserve.call_args.args[-2:], (10, 160 * 1024**3))
        self.assertEqual(launch.call_count, 3)
        self.assert_exact(actual, expected)

        # A declined reservation does not make verified row lengths untrusted.
        reserve.return_value = (10, 160 * 1024**3)
        with (
            patch.object(wide_csv, "available_cpus", return_value=10),
            patch.object(wide_csv, "available_memory", return_value=160 * 1024**3),
            patch.object(wide_csv.subprocess, "Popen", wraps=wide_csv.subprocess.Popen) as launch,
        ):
            actual = wide_csv.read_projection(self.path, columns)
        self.assertEqual(launch.call_count, 3)
        self.assert_exact(actual, expected)

    @unittest.skipUnless(sys.platform == "linux", "Linux address-space limit")
    def test_capped_pool_replays_in_original_pool_only_after_a_worker_error(self):
        self.check_capped_replay(wide_csv._PARSER_LIMIT, [3])
        self.check_capped_replay(1024**2, [3, 2])

        # A leading blank forces full tokenization for the short tail.
        # This too must return to the original, smaller pool.
        with self.path.open("ab") as output:
            output.write(b" 4099,0.5,4099;0,1,2.5,NA" + b",0" * 506 + b"\n")
        self.check_capped_replay(wide_csv._PARSER_LIMIT, [3, 2])

    def check_capped_replay(self, limit, pools):
        columns = self.columns + ["change"]
        with pd.read_csv(self.path, usecols=columns, low_memory=False,
                         chunksize=wide_csv.BATCH_ROWS) as reader:
            expected = pd.concat(reader, ignore_index=True)
        with self.path.open("rb") as stream:
            digest, lengths = protocol._digest_and_lengths(stream)
        identity = {**source_fingerprint(self.path), "sha256": digest}
        verified = protocol.VerifiedPlotSource(identity, 17, None, row_lengths=lengths)
        token = protocol.verified_plot_source.set(verified)
        self.addCleanup(protocol.verified_plot_source.reset, token)
        budget = wide_csv.full_read_budget.set(lambda *args, **kwargs: (4, 32 * 1024**3))
        self.addCleanup(wide_csv.full_read_budget.reset, budget)

        # Exercise the real Linux limit, failure, reaping and replay on a
        # tiny projection. Only the planning decision is forced here.
        def choose(*args, worker_limit=None, **kwargs):
            return 3 if worker_limit is not None else 2

        with (
            patch.object(wide_csv, "_PARSER_LIMIT", limit),
            patch.object(wide_csv, "_worker_count", side_effect=choose),
            patch.object(wide_csv, "available_cpus", return_value=6),
            patch.object(wide_csv, "available_memory", return_value=48 * 1024**3),
            patch.object(wide_csv, "_parallel", wraps=wide_csv._parallel) as read,
        ):
            actual = wide_csv.read_projection(self.path, columns)
            self.assertEqual([call.args[5] for call in read.call_args_list], pools)
            self.assert_exact(actual, expected)

    @unittest.skipUnless(sys.platform == "linux", "Linux address-space limit")
    def test_bounded_retry_releases_validator_and_resamples_capacity(self):
        with self.path.open("rb") as stream:
            digest, lengths = protocol._digest_and_lengths(stream)
        identity = {**source_fingerprint(self.path), "sha256": digest}
        verified = protocol.VerifiedPlotSource(identity, 17, None, row_lengths=lengths)
        token = protocol.verified_plot_source.set(verified)
        self.addCleanup(protocol.verified_plot_source.reset, token)
        for cancelled, remaining in ((False, 0), (False, 2), (True, 0)):
            reservation = None

            def discard():
                wide_csv.serial_reload.reset(reservation)
                if cancelled:
                    raise KeyboardInterrupt

            def reserve(*args, **kwargs):
                nonlocal reservation
                reservation = wide_csv.serial_reload.set(wide_csv.ReadReservation(1, 100, discard))
                return 4, 32 * 1024**3

            def run(*args):
                if wide_csv.serial_reload.get() is not None:
                    raise wide_csv._CappedWorkerError("validator active")
                self.assertEqual(args[5], remaining)
                return pd.DataFrame(columns=self.columns)

            budget = wide_csv.full_read_budget.set(reserve)
            try:
                with (
                    self.subTest(cancelled=cancelled, remaining=remaining),
                    patch.object(wide_csv, "reader_plan", return_value=(4, wide_csv._PARSER_LIMIT)),
                    patch.object(wide_csv, "available_cpus", side_effect=[5, 5, remaining]),
                    patch.object(wide_csv, "_parallel", side_effect=run) as start,
                ):
                    if cancelled:
                        with self.assertRaises(KeyboardInterrupt):
                            wide_csv.read_projection(self.path, self.columns)
                    else:
                        actual = wide_csv.read_projection(self.path, self.columns)
                        self.assertEqual(actual is None, not remaining)
                    self.assertEqual(start.call_count, 2 if remaining else 1)
                    self.assertIsNone(wide_csv.serial_reload.get())
            finally:
                wide_csv.full_read_budget.reset(budget)

    def test_workers_copy_disjoint_long_runs_through_the_final_column(self):
        names = [f"field_{i}" for i in range(512)]
        columns = names[1:41] + names[-40:]
        with self.path.open("w", encoding="ascii", newline="") as f:
            f.write(",".join(names) + "\n")
            for i in range(wide_csv.BATCH_ROWS + 17):
                fields = [str(i * 512 + j) for j in range(512)]
                fields[1] = ["-0.0", "0.125", "NA", "1.5e-87"][i % 4]
                fields[40] = f"{i};0"
                fields[-1] = str(2**53 + i)
                f.write(",".join(fields) + "\n")
        with pd.read_csv(self.path, usecols=columns, low_memory=False, chunksize=wide_csv.BATCH_ROWS) as reader:
            expected = pd.concat(reader, ignore_index=True)
        with patch.object(wide_csv.subprocess, "Popen", wraps=wide_csv.subprocess.Popen) as launch:
            actual = wide_csv.read_projection(self.path, columns)
        self.assertEqual(launch.call_count, 2)
        self.assert_exact(actual, expected)

    def test_original_parse_of_one_batch_joins_the_projected_ones(self):
        # A leading blank sends only the short tail down the original path.
        with self.path.open("ab") as output:
            output.write(b" 4099,0.5,4099;0,1,2.5,NA" + b",0" * 506 + b"\n")
        columns = self.columns + ["change"]
        with pd.read_csv(self.path, usecols=columns, low_memory=False,
                         chunksize=wide_csv.BATCH_ROWS) as reader:
            expected = pd.concat(reader, ignore_index=True)
        self.assert_exact(wide_csv.read_projection(self.path, columns), expected)

    def test_full_reader_downcasts_while_assembling(self):
        columns = self.columns + ["change"]
        with pd.read_csv(self.path, usecols=columns, low_memory=False,
                         chunksize=wide_csv.BATCH_ROWS) as reader:
            stock = pd.concat(reader, ignore_index=True)
        with redirect_stdout(io.StringIO()):
            expected = data_loader.downcast_floats(stock)
        actual = data_loader._read_simulation_subset(self.path, columns, downcast=True)
        self.assertEqual(actual["change"].dtype, "float32")
        self.assert_exact(actual, expected)
        for name in ("rate", "change"):
            self.assertEqual(actual[name].to_numpy().tobytes(), expected[name].to_numpy().tobytes())
        kept = wide_csv.read_projection(self.path, columns, float32_except=("rate",))
        self.assertEqual((kept["rate"].dtype, kept["change"].dtype), ("float64", "float32"))

    def test_verified_lengths_reused_only_for_matching_plot_source(self):
        with self.path.open("rb") as stream:
            digest, lengths = protocol._digest_and_lengths(stream)
        self.assertIsNotNone(lengths)
        identity = {**source_fingerprint(self.path), "sha256": digest}
        expected = pd.read_csv(self.path, usecols=self.columns)
        for fingerprint, hint in ((identity, lengths), ({**identity, "path": "another.csv"}, None)):
            verified = protocol.VerifiedPlotSource(fingerprint, 17, None, row_lengths=lengths)
            token = protocol.verified_plot_source.set(verified)
            try:
                with patch.object(wide_csv, "_index", wraps=wide_csv._index) as index:
                    actual = wide_csv.read_projection(self.path, self.columns)
                self.assertIs(index.call_args.kwargs["lengths"], hint)
                self.assert_exact(actual, expected)
            finally:
                protocol.verified_plot_source.reset(token)

    def test_paper_numeric_and_literal_modes_match_separate_c_reads(self):
        for mode, columns, options in (
            ("inferred", self.columns, {}),
            ("literal", ["literal", "rate", "run_id"], dict(dtype=str, na_filter=False)),
        ):
            with self.subTest(mode=mode):
                expected = pd.read_csv(self.path, usecols=columns, engine="c", **options)
                actual = wide_csv.read_projection(self.path, columns, mode=mode)
                self.assert_exact(actual, expected)
        self.assertIsNone(wide_csv.read_projection(self.path, ["change"], mode="inferred"))

    def test_unfamiliar_records_decline_even_in_unselected_columns(self):
        for row in (b'1,"x"\n', b"1,2,3\n", b"1\n", b"1,x\x00\n", b"1,2\r\n"):
            with self.subTest(row=row), tempfile.TemporaryFile() as data:
                data.write(row)
                data.flush()
                with self.assertRaises(ValueError):
                    batch = wide_csv._Batch(0, len(row), 1, 0, 0)
                    wide_csv._parse(data.fileno(), batch, 2, [0], "batched")

    def test_failed_worker_cannot_return_a_partial_projection(self):
        # A valid width passes indexing. A quoted final field forces the
        # worker to reject its short tail after its first complete batch.
        with self.path.open("ab") as output:
            output.write(b"0," * 511 + b'"x"\n')
        with patch.object(wide_csv.subprocess, "Popen", wraps=wide_csv.subprocess.Popen) as launch:
            self.assertIsNone(wide_csv.read_projection(self.path, self.columns))
        self.assertEqual(launch.call_count, 2)

    def test_failed_copy_releases_every_mapping_and_array_before_the_serial_retry(self):
        load, copy = wide_csv._load_batch, wide_csv._copy_batch
        mappings, arrays, threads = [], [], set()

        def loaded(source, *plan):
            mappings.append(weakref.ref(source))
            return load(source, *plan)

        def failing(result, local, start, *plan):
            arrays.extend(map(weakref.ref, plan[-1]))
            threads.add(threading.current_thread())
            if start:
                raise MemoryError("copy")
            copy(result, local, start, *plan)

        _reference_counts_only(self)
        with patch.object(wide_csv, "_load_batch", loaded), patch.object(wide_csv, "_copy_batch", failing):
            self.assertIsNone(wide_csv.read_projection(self.path, self.columns))
        self.assertNotIn(threading.current_thread(), threads)
        self.assertEqual((len(mappings), len(arrays) >= 6), (3, True))
        self.assertFalse([ref for ref in mappings + arrays if ref() is not None])

    def test_stalled_worker_reaps_the_busy_sibling_and_retries_serially(self):
        expected = pd.read_csv(self.path, usecols=self.columns)
        spawn = wide_csv.subprocess.Popen
        children, outputs = [], []

        def launch(command, **options):
            # Keep real children alive until the reader reaps them. Drive their
            # result writes here so scheduling cannot affect the timeout.
            child = spawn([command[0], "-I", "-B", "-c", "import signal; signal.pause()"], **options)
            self.addCleanup(child.wait)
            self.addCleanup(child.kill)
            children.append(child)
            outputs.append(options["pass_fds"][1])
            return child

        clock = Mock()
        clock.monotonic.return_value = 0

        def advance(_):
            clock.monotonic.return_value += 1
            now = clock.monotonic.return_value
            if now > 5:
                self.fail("Sibling progress hid a stalled CSV worker")
            if now <= 3:
                os.write(outputs[0], b"x")
            os.write(outputs[1], b"y")

        clock.sleep.side_effect = advance
        with (
            patch.object(wide_csv.subprocess, "Popen", side_effect=launch),
            patch.object(wide_csv, "_WORKER_IDLE_TIMEOUT", 2),
            patch.object(worker_lifetime, "time", clock),
        ):
            actual = data_loader._read_simulation_subset(self.path, self.columns)
        self.assertEqual(clock.monotonic.return_value, 5)
        self.assertEqual([child.returncode for child in children], [-signal.SIGKILL] * 2)
        self.assert_exact(actual, expected)

    def test_partial_startup_reaps_sibling_and_preserves_cancellation(self):
        expected = pd.read_csv(self.path, usecols=self.columns)
        for error in (OSError("no more processes"), KeyboardInterrupt()):
            child = Mock()
            child.poll.return_value = None
            with self.subTest(error=error), patch.object(
                wide_csv.subprocess, "Popen", side_effect=[child, error]
            ):
                if isinstance(error, KeyboardInterrupt):
                    with self.assertRaises(KeyboardInterrupt):
                        wide_csv.read_projection(self.path, self.columns)
                else:
                    self.assert_exact(data_loader._read_simulation_subset(self.path, self.columns), expected)
            child.kill.assert_called_once()
            child.wait.assert_called_once()

    def test_cpu_loss_after_index_or_during_staging_prevents_launch(self):
        for samples in ([8, 1], [8, 8, 1]):
            with (
                self.subTest(samples=samples),
                patch.object(wide_csv, "available_cpus", side_effect=samples),
                patch.object(wide_csv, "_parallel", wraps=wide_csv._parallel) as parallel,
                patch.object(wide_csv.subprocess, "Popen") as launch,
            ):
                self.assertIsNone(wide_csv.read_projection(self.path, self.columns))
                self.assertEqual(parallel.called, samples[1] > 1)
                launch.assert_not_called()

    def test_unavailable_memory_skips_the_scan(self):
        with patch.object(wide_csv, "available_memory", return_value=None), patch.object(
            wide_csv, "_index"
        ) as index:
            self.assertIsNone(wide_csv.read_projection(self.path, self.columns))
            index.assert_not_called()

    def test_worker_cancellation_reaps_sibling_without_retry(self):
        for signum, error in ((signal.SIGINT, KeyboardInterrupt), (signal.SIGTERM, SystemExit)):
            cancelled, sibling = Mock(), Mock()
            cancelled.poll.return_value = -signum
            sibling.poll.return_value = None
            with self.subTest(signal=signum), patch.object(
                wide_csv.subprocess, "Popen", side_effect=[cancelled, sibling]
            ), self.assertRaises(error):
                data_loader._read_simulation_subset(self.path, self.columns)
            sibling.kill.assert_called_once()
            sibling.wait.assert_called_once()
            cancelled.wait.assert_called_once()

    def test_cancelled_sibling_prevents_retry_after_startup_failure(self):
        child = Mock()
        child.poll.return_value = -signal.SIGTERM
        with patch.object(wide_csv.subprocess, "Popen", side_effect=[child, OSError("startup")]):
            with self.assertRaises(SystemExit) as outcome:
                wide_csv.read_projection(self.path, self.columns)
        self.assertEqual(outcome.exception.code, 128 + signal.SIGTERM)
        child.wait.assert_called_once_with()

    def test_parent_loss_during_worker_startup(self):
        with patch("ctypes.CDLL") as libc, patch.object(os, "getppid", return_value=1):
            libc.return_value.prctl.return_value = 0
            with self.assertRaises(SystemExit):
                worker_lifetime.watch_parent(123)
            libc.return_value.prctl.assert_called_once_with(1, signal.SIGKILL, 0, 0, 0)

    def test_workers_keep_an_inherited_ignored_interrupt(self):
        # Set both dispositions here, since the suite may itself run in the
        # background. A foreground worker must die at once, with no traceback.
        program = (
            "import os, signal, sys; sys.path.insert(0, sys.argv[1]); "
            "from worker_lifetime import watch_parent; "
            "watch_parent(os.getppid()); signal.raise_signal(signal.SIGINT)"
        )
        command = [sys.executable, "-I", "-B", "-c", program, str(Path(worker_lifetime.__file__).parent)]
        self.addCleanup(signal.signal, signal.SIGINT, signal.getsignal(signal.SIGINT))
        for handler, status in ((signal.SIG_IGN, 0), (signal.default_int_handler, -signal.SIGINT)):
            with self.subTest(handler=handler):
                signal.signal(signal.SIGINT, handler)
                child = subprocess.run(command, capture_output=True)
                self.assertEqual((child.returncode, child.stderr), (status, b""))

    def test_source_change_does_not_mask_interrupt(self):
        def interrupt(*args):
            self.path.unlink()
            raise KeyboardInterrupt

        with patch.object(wide_csv, "_parallel", side_effect=interrupt):
            with self.assertRaises(KeyboardInterrupt):
                data_loader._read_simulation_subset(self.path, self.columns)

    def test_source_change_takes_precedence_over_fallback(self):
        def replace_source(*args):
            replacement = self.path.with_suffix(".new")
            replacement.write_bytes(b"time_step\n1\n")
            replacement.replace(self.path)
            raise OSError("read failed")

        with patch.object(wide_csv, "_parallel", side_effect=replace_source):
            with self.assertRaises(SourceChangedError):
                data_loader._read_simulation_subset(self.path, self.columns)
