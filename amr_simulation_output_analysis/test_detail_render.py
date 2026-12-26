"""PNG parity, resource admission and failure handling for isolated Agg workers."""

from contextlib import closing
import os
from pathlib import Path
import signal
from tempfile import TemporaryDirectory, TemporaryFile
import threading
import unittest
from unittest.mock import Mock, patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import PlotConfig
from .plotting import detail_plots as detail
from .plotting import detail_render as render


def example():
    return pd.DataFrame({
        "time_step": [0, 1, 2, 3],
        "time_in_years": [0.0, 0.02, 0.03, 0.04],
        "africa_population": [120, 0, 300, 10],
        "asia_population": [600, 100, 300, 15],
        "org_infection_acquisition_events_home_region_africa": [1, 0, 0, 1],
        "org_infection_acquisition_events_home_region_asia": [2, 1, 0, 1],
        "org_resistant_microbiome_share": [0.2, np.nan, 0.5, 0.8],
        "org_resistant_infection_share": [0.1, 0.4, 0.2, 0.3],
    })


def config(path):
    return PlotConfig(output_dir=path, dpi=35, smoothing_window_days=1,
                      death_rate_by_region=False, microbiome_resistance_microbiome_vs_infection=True)


class ChartTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.config = config(self.root)
        self.frame = example()
        self.charts = list(detail.preview_detail_charts(self.frame, self.config))
        self.assertEqual(len(self.charts), 2)

    def tearDown(self):
        self.assertIsNone(render._pending.get())

    def test_no_speculation_on_small_or_resource_limited_jobs(self):
        for cpus, memory, rows in (
            (1, 100 * 1024**3, 35040), (3, 100 * 1024**3, 35040),
            (8, 1024**3, 35040), (8, None, 35040),
            (8, 100 * 1024**3, 2047), (8, 100 * 1024**3, 65537),
        ):
            with (
                self.subTest(cpus=cpus, memory=memory, rows=rows),
                patch.object(render.wide_csv, "available_cpus", return_value=cpus),
                patch.object(render.wide_csv, "available_memory", return_value=memory),
                patch.object(render._Batch, "start") as start,
                render.overlap(self.charts, rows),
            ):
                start.assert_not_called()
                self.assertIsNone(render._pending.get())

    def test_chart_key_includes_every_line_label_and_output_option(self):
        chart, other = self.charts
        key = chart.key()
        self.assertNotEqual(key, other.key())
        self.assertNotEqual(key, chart._replace(name="different").key())
        self.assertNotEqual(key, chart._replace(settings={**chart.settings, "dpi": 20}).key())
        for index, line in enumerate(chart.lines):
            lines = list(chart.lines)
            lines[index] = np.asarray(line) + 0.5
            self.assertNotEqual(key, chart._replace(lines=tuple(lines)).key())

    def test_failed_child_discards_results_but_cancellation_is_never_retried(self):
        for status, error in ((1, None), (-signal.SIGINT, KeyboardInterrupt), (-signal.SIGTERM, SystemExit)):
            with self.subTest(status=status):
                child = Mock()
                child.poll.return_value = child.wait.return_value = status
                batch = render._Batch()
                batch.children.add(child)
                batch.outputs[self.charts[0].key()] = Mock()
                if error:
                    with self.assertRaises(error):
                        batch.take(self.charts[0])
                else:
                    self.assertIsNone(batch.take(self.charts[0]))
                    self.assertFalse(batch.outputs)

    def test_custom_parent_style_and_hung_child_do_not_publish(self):
        batch = render._Batch()
        batch.style = render._style_identity()
        batch.outputs[self.charts[0].key()] = Mock()
        with plt.rc_context({"font.size": plt.rcParams["font.size"] + 2}):
            self.assertIsNone(batch.take(self.charts[0]))
        self.assertFalse(batch.outputs)

        stalled = Mock()
        stalled.poll.return_value = None
        stalled.wait.return_value = -signal.SIGKILL if hasattr(signal, "SIGKILL") else 1
        batch = render._Batch()
        batch.outputs[self.charts[0].key()] = Mock()
        batch.children.add(stalled)
        batch.resources.callback(render.worker_lifetime.reap, stalled)
        with patch.object(render, "_JOIN_TIMEOUT", 0):
            self.assertIsNone(batch.take(self.charts[0]))
        stalled.kill.assert_called_once()
        stalled.wait.assert_called_once()
        self.assertFalse(batch.outputs)

    def test_invalid_image_retries_and_write_failures_propagate(self):
        batch = render._Batch()
        batch.style = render._style_identity()
        path = self.root / "truncated.png"
        path.write_bytes(b"\x89PNG\r\n\x1a\n")
        with path.open("r+b") as source:
            source.seek(0, os.SEEK_END)
            batch.outputs[self.charts[0].key()] = source
            self.assertIsNone(batch.take(self.charts[0]))
        batch.take = Mock(return_value=b"png")
        token = render._pending.set(batch)
        try:
            with self.assertRaises(OSError):
                render.publish(self.charts[0], self.root)
        finally:
            render._pending.reset(token)

    def staged_pair(self):
        batch = render._Batch()
        batch.style = render._style_identity()
        for chart in self.charts:
            child = Mock()
            child.poll.return_value = 0
            batch.children.add(child)
            output = batch.resources.enter_context(TemporaryFile())
            output.write(chart.kind.encode())
            output.flush()
            batch.outputs[chart.key()] = output
        return batch

    def test_parallel_checks_wait_for_exit_and_fail_at_the_matching_chart(self):
        for error in (ValueError, KeyboardInterrupt):
            batch = self.staged_pair()
            outputs = list(batch.outputs.values())
            threads = set()
            both = threading.Barrier(2, timeout=10)

            def check(png):
                self.assertFalse(batch.children)
                threads.add(threading.current_thread())
                both.wait()
                if png == b"microbiome":
                    raise error("decode")

            with self.subTest(error=error), closing(batch), patch.object(render, "check_png", check):
                self.assertEqual(batch.take(self.charts[0]), b"incidence")
                self.assertTrue(all(output.closed for output in outputs))
                if error is KeyboardInterrupt:
                    with self.assertRaises(KeyboardInterrupt):
                        batch.take(self.charts[1])
                else:
                    self.assertIsNone(batch.take(self.charts[1]))
                    self.assertFalse(batch.outputs)
            self.assertEqual(len(threads), 2)
            self.assertFalse(any(thread.is_alive() for thread in threads))

    def test_partial_decoder_startup_joins_before_fallback(self):
        batch = self.staged_pair()
        outputs = list(batch.outputs.values())
        threads = []
        submit = render.ThreadPoolExecutor.submit

        def fail_after_submit(pool, *args):
            submit(pool, *args).result(timeout=10)
            raise RuntimeError("decoder startup failed")

        with (
            closing(batch),
            patch.object(render, "check_png", lambda png: threads.append(threading.current_thread())),
            patch.object(render.ThreadPoolExecutor, "submit", fail_after_submit),
        ):
            self.assertIsNone(batch.take(self.charts[0]))
            self.assertTrue(all(output.closed for output in outputs))
            self.assertEqual(len(threads), 1)
            self.assertFalse(threads[0].is_alive())

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux anonymous files required")
    def test_partial_startup_and_parent_interruption_reap_children(self):
        for failure in (True, False):
            child = Mock()
            child.poll.return_value = None
            child.wait.return_value = -signal.SIGKILL
            with (
                self.subTest(failure=failure),
                patch.object(render, "_worker_count", return_value=2),
                patch.object(render.subprocess, "Popen", side_effect=[child, OSError("spawn") if failure else Mock()]),
                self.assertRaises(KeyboardInterrupt),
                render.overlap(self.charts, len(self.frame)),
            ):
                if failure:
                    self.assertIsNone(render._pending.get())
                raise KeyboardInterrupt
            child.kill.assert_called_once_with()
            child.wait.assert_called_once_with()
            self.assertFalse(list(self.root.iterdir()))

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux anonymous files required")
    def test_real_children_match_serial_bytes_and_per_handler_status(self):
        original = self.frame.copy(deep=True)
        with plt.style.context("seaborn-v0_8"):
            with detail.capture_detail_results() as serial:
                detail.create_detail_plots(self.frame, config(self.root / "serial"))
            with (
                patch.object(render, "_worker_count", return_value=2),
                render.overlap(iter(self.charts), len(self.frame)),
                detail.capture_detail_results() as parallel,
                patch.object(detail, "_draw_chart", side_effect=AssertionError("unexpected fallback")),
            ):
                self.assertFalse((self.root / "parallel").exists())
                detail.create_detail_plots(self.frame, config(self.root / "parallel"))
            self.assertEqual(serial, parallel)
            self.assertEqual(len(parallel), 2)
            for row in parallel.values():
                self.assertEqual(row["status"], "rendered")
                path, = row["relative_paths"]
                self.assertEqual((self.root / "serial" / path).read_bytes(),
                                 (self.root / "parallel" / path).read_bytes())
        pd.testing.assert_frame_equal(original, self.frame, check_exact=True)
