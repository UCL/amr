"""Serial equivalence and admission of the default grouped drawing path."""

from contextlib import redirect_stdout
from dataclasses import replace
import io
import json
import os
from pathlib import Path
import signal
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch
import zlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from . import regional_overlap, wide_csv
from .config import PlotConfig
from .plotting import grouped_plots as grouped, grouped_render as render


class GroupedRenderTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.config = PlotConfig(output_dir=self.root)
        self.frame = pd.DataFrame(index=pd.RangeIndex(2048))
        self.size = (16, 10)
        self.run = "718047"

    def test_verified_standalone_chart_preserves_vector_formats(self):
        from .node_analysis_protocol import VerifiedPlotSource, verified_plot_source

        frame = pd.DataFrame({
            "time_in_years": [0., 1.], "total_population": [100, 101],
            "number_in_hospital": [2, 3], "number_severely_immunosuppressed": [1, 1],
            "total_currently_infected": [5, 6], "infection_proportion": [0.05, 0.06],
        })
        token = verified_plot_source.set(VerifiedPlotSource({}, int(self.run), None))
        self.addCleanup(verified_plot_source.reset, token)
        for fmt, marker in (("svg", b"<svg"), ("pdf", b"%PDF-")):
            with self.subTest(fmt=fmt), redirect_stdout(io.StringIO()):
                config = replace(render._only(self.config, 1), figure_format=fmt)
                grouped._render_grouped_plots(frame, config, self.run)
                path = self.root / f"grouped_figure_1_{self.run}.{fmt}"
                self.assertIn(marker, path.read_bytes()[:1024])

    def pending_details(self, workers=4):
        batch = render.detail_render._Batch(len(self.frame))
        batch.children.update(range(workers))
        token = render.detail_render._pending.set(batch)
        self.addCleanup(render.detail_render._pending.reset, token)
        self.addCleanup(batch.close)
        return batch

    def test_requires_default_request_and_budget_after_other_workers(self):
        def eligible(config):
            return render._drawing_plan(self.frame, config, self.run, self.size)

        self.assertFalse(eligible(self.config))
        self.pending_details()
        with (
            patch.object(os, "memfd_create", create=True),
            patch.object(regional_overlap, "active_reservation", return_value=(6, 8 * 1024**3)),
            patch.object(wide_csv, "available_cpus", return_value=16) as cpu,
            patch.object(wide_csv, "available_memory", return_value=90 * 1024**3) as memory,
        ):
            self.assertTrue(eligible(self.config))
            self.assertTrue(render._drawing_plan(self.frame, self.config, "718047_repeat_3", self.size))
            self.assertFalse(render._drawing_plan(self.frame, self.config, "718047_repeat_0", self.size))
            for overrides in (dict(dpi=72), dict(plot_style="classic"), dict(figure_format="svg"),
                              dict(smoothing_window_days=7), dict(policies_to_plot=[2]),
                              dict(create_grouped_figure_5=False), dict(show_plots=True)):
                with self.subTest(overrides=overrides):
                    self.assertFalse(eligible(replace(self.config, **overrides)))
            cpu.return_value = 15
            self.assertEqual(eligible(self.config), render._groups(4))
            cpu.return_value = 12
            self.assertFalse(eligible(self.config))
            cpu.return_value = 20
            for allowance in (48 * 1024**3, None):
                memory.return_value = allowance
                self.assertFalse(eligible(self.config))
            memory.return_value = 110 * 1024**3
            self.pending_details()
            self.assertTrue(eligible(self.config))
            self.frame = self.frame.iloc[:-1]
            self.assertFalse(eligible(self.config))

    def test_partial_budget_fits_only_complete_ordered_plans(self):
        self.pending_details()
        gib = 1024**3
        for slots in range(7):
            with (
                self.subTest(slots=slots),
                patch.object(render.detail_render, "drawing_budget", return_value=(30, (7 + 3 * slots) * gib)),
            ):
                plan = render._groups(render._capacity(len(self.frame)))
                if slots < 2:
                    self.assertEqual(plan, ())
                    continue
                self.assertEqual(len(plan), min(slots, 5))
                self.assertEqual([i for group in plan for i in group], list(range(2, 12)))
                lengths = list(map(len, plan))
                self.assertLessEqual(max(lengths) - min(lengths), 1)
                self.assertTrue(render._admitted(len(self.frame), len(plan)))
                self.assertFalse(render._admitted(len(self.frame), len(plan) + 1))

    def test_arrow_allocation_cannot_consume_a_planned_slot(self):
        self.pending_details()
        gib = 1024**3
        with patch.object(render.detail_render, "drawing_budget") as budget:
            budget.return_value = (41, 19 * gib + 1)
            self.assertEqual(render._capacity(35040, staging=True), 3)
            budget.return_value = (41, 18 * gib + 1)
            self.assertTrue(render._admitted(35040, 3))
            self.assertFalse(render._admitted(35040, 4))

    def test_invalid_plan_rejected_before_reading_any_channel(self):
        for plan in [(), ((2, 3),), ((3, 2), tuple(range(4, 12))), ((2, 2), tuple(range(4, 12)))]:
            with self.subTest(plan=plan), self.assertRaisesRegex(ValueError, "drawing plan"):
                list(render._records(dict.fromkeys(plan)))

    def test_grouped_admission_charges_arrow_staging_and_both_live_cohorts(self):
        gib = 1024**3
        rows = 35040
        with (
            patch.object(regional_overlap, "active_reservation", return_value=(6, 30 * gib)),
            patch.object(wide_csv, "available_cpus") as cpu,
            patch.object(wide_csv, "available_memory") as memory,
        ):
            for detail in (2, 4, 10):
                self.pending_details(detail)
                # Parent, validator, detail slots, Arrow staging, five
                # 3-GiB grouped slots, plus all retained chart artifacts.
                total = (16 + 30 + detail + 3 + 5 * 3) * gib + 128 * (16 * 1024**2 + rows * 7 * 8)
                for cpu_delta, byte_delta in ((0, 0), (-1, 0), (0, -1)):
                    with self.subTest(detail=detail, cpu=cpu_delta, memory=byte_delta):
                        cpu.return_value = 1 + 6 + detail + 5 + cpu_delta
                        memory.return_value = (4 * total + 2) // 3 + byte_delta
                        self.assertEqual(render._admitted(rows, 5), cpu_delta == byte_delta == 0)

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux anonymous files required")
    def test_resource_loss_after_arrow_or_partial_launch_reaps_before_serial_retry(self):
        gib = 1024**3
        for started, quota, memory in ((0, 15, 128), (1, 16, 90), (3, 8, 128)):
            batch = self.pending_details()
            close = Mock()
            batch.resources.callback(close)
            children = [Mock() for _ in range(started)]
            for child in children:
                child.poll.return_value = None
                child.wait.return_value = -signal.SIGKILL
            with (
                self.subTest(started=started, quota=quota, memory=memory),
                patch.object(regional_overlap, "active_reservation", return_value=(6, 30 * gib)),
                patch.object(wide_csv, "available_cpus", side_effect=[16] * (1 + started) + [quota]),
                patch.object(wide_csv, "available_memory",
                             side_effect=[128 * gib] * (1 + started) + [memory * gib]),
                patch.object(render, "_share") as stage,
                patch.object(render.subprocess, "Popen", side_effect=children) as launch,
                patch.object(grouped, "_draw") as draw,
            ):
                self.assertFalse(self.prepare())
                stage.assert_called_once()
                self.assertEqual(launch.call_count, started)
                draw.assert_not_called()
                self.assertEqual(close.called, quota == 8)
            for child in children:
                child.kill.assert_called_once_with()
                child.wait.assert_called_once_with()

    def test_grouped_decoder_does_not_start_another_thread_after_quota_loss(self):
        self.pending_details()
        records = [(2, b"first", "", ""), (3, b"second", "", "")]
        with (
            patch.object(regional_overlap, "active_reservation", return_value=(6, 8 * 1024**3)),
            patch.object(wide_csv, "available_cpus", side_effect=[16, 15]),
            patch.object(wide_csv, "available_memory", return_value=128 * 1024**3),
            patch.object(render, "_records", return_value=iter(records)),
            patch.object(render.detail_render, "check_png") as check,
            self.assertRaisesRegex(RuntimeError, "Grouped PNG budget changed"),
        ):
            render._images(dict.fromkeys(render._groups(5)), 35040)
        self.assertNotIn(b"second", [call.args[0] for call in check.call_args_list])

    def test_new_fields_cannot_silently_disappear_from_a_worker(self):
        values = pd.DataFrame({"x": [1]})
        frame = render._ProjectedFrame(["x", "extra"], values)
        self.assertIn("extra", frame)
        self.assertIn("extra", frame.columns)
        with self.assertRaises(KeyError):
            frame["extra"]
        with self.assertRaises(KeyError):
            frame.loc[:, ["extra"]]

    def prepare(self):
        return render.render_independent_figures(self.frame, self.config, self.run, self.size)

    def record_draw(self, frame, config, run_id, size, savefig, *, before_last=None, native_reductions=False):
        if before_last:
            before_last()
        self.drawn.extend(i for i in range(1, 13) if getattr(config, f"create_grouped_figure_{i}"))

    def test_partial_launch_aborts_and_reaps_before_any_save(self):
        child = Mock()
        child.poll.return_value = None
        child.wait.return_value = 1

        def launch(stack, *args):
            stack.callback(render.worker_lifetime.reap, child)
            raise OSError("spawn")

        with (
            patch.object(render, "_drawing_plan", return_value=render._groups(5)),
            patch.object(render, "_start", side_effect=launch),
            patch.object(grouped, "_draw") as draw,
        ):
            self.assertFalse(self.prepare())
            draw.assert_not_called()
            child.kill.assert_called_once()
            child.wait.assert_called_once()

    def test_worker_failure_replays_from_figure_2_and_cancellation_escapes(self):
        for status, error in ((1, None), (-signal.SIGINT, KeyboardInterrupt), (-signal.SIGTERM, SystemExit)):
            self.drawn = []
            child = Mock()
            child.poll.return_value = status
            with (
                self.subTest(status=status),
                patch.object(render, "_drawing_plan", return_value=render._groups(5)),
                patch.object(render, "_start", return_value=({child}, {})),
                patch.object(grouped, "_draw", side_effect=self.record_draw),
            ):
                if error:
                    with self.assertRaises(error):
                        self.prepare()
                    self.assertEqual(self.drawn, [1])
                else:
                    self.assertTrue(self.prepare())
                    self.assertEqual(self.drawn, list(range(1, 13)))
                self.assertFalse(list(self.root.iterdir()))

    def test_early_reduction_failure_preserves_previous_saves_unless_cancelled(self):
        for error in (ValueError, KeyboardInterrupt):
            with (
                self.subTest(error=error),
                patch.object(render, "_drawing_plan", return_value=render._groups(5)),
                patch.object(render, "_start", return_value=(set(), {})),
                patch.object(render, "_images", return_value=[(2, b"png", "", "")]),
                patch.object(grouped, "_draw", side_effect=[None, error]),
                patch.object(Path, "write_bytes") as save,
                self.assertRaises(error),
            ):
                self.prepare()
            if error is ValueError:
                save.assert_called_once_with(b"png")
            else:
                save.assert_not_called()

    def test_worker_limits_png_and_diagnostics_before_writing_any_record(self):
        def draw(frame, config, run_id, size, savefig):
            print(message)
            savefig(None)

        def encode(png, **kwargs):
            png.write(b"abc")
            png.write(tail)

        for message, tail, reason in (
            ("", b"de", "PNG exceeds"),
            ("x" * 65, b"d", "Excessive grouped diagnostics"),
            ("\u2603" * 12, b"d", "excessive diagnostics"),  # Longer when JSON-escaped
        ):
            output = io.BytesIO()
            with (
                self.subTest(reason=reason),
                patch.object(render, "_MAX_PNG", 4),
                patch.object(render, "_MAX_HEADER", 64),
                patch.object(grouped, "_draw", side_effect=draw),
                patch.object(grouped.plt, "savefig", side_effect=encode),
                self.assertRaisesRegex(ValueError, reason),
            ):
                render._render_image(output, self.frame, 2, self.run, self.size)
            self.assertEqual(output.getvalue(), b"")

    def test_invalid_pixels_or_style_change_discards_every_worker_result(self):
        encoded = io.BytesIO()
        Image.new("RGBA", (4, 4)).save(encoded, format="PNG")
        good = encoded.getvalue()
        # Invalidate the zlib header but keep a correct chunk CRC. Pillow's
        # structural verification alone accepts this image.
        broken = bytearray(good)
        start = broken.index(b"IDAT")
        end = start + 4 + int.from_bytes(broken[start-4:start], "big")
        broken[start+4] ^= 0xff
        broken[end:end+4] = zlib.crc32(broken[start:end]).to_bytes(4, "big")
        with Image.open(io.BytesIO(broken)) as image:
            image.verify()

        staged = {}
        for pair in render._groups(5):
            output = staged[pair] = io.BytesIO()
            for number in pair:
                data = broken if number == 11 else good
                output.write(json.dumps([number, len(data), "", ""]).encode() + b"\n")
                output.write(data)
        for jobs, styles in ((staged, ["a", "a"]), ({}, ["a", "b"])):
            self.drawn = []
            with (
                patch.object(render, "_drawing_plan", return_value=render._groups(5)),
                patch.object(render, "_start", return_value=(set(), jobs)),
                patch.object(render, "_admitted", return_value=True),
                patch.object(render.detail_render, "_style_identity", side_effect=styles),
                patch.object(grouped, "_draw", side_effect=self.record_draw),
            ):
                self.assertTrue(self.prepare())
                self.assertEqual(self.drawn, list(range(1, 13)))
                self.assertFalse(list(self.root.iterdir()))

    def test_parent_output_errors_are_not_retried(self):
        self.drawn = []
        with (
            patch.object(render, "_drawing_plan", return_value=render._groups(5)),
            patch.object(render, "_start", return_value=(set(), {})),
            patch.object(render, "_images", return_value=[(2, b"png", "", "")]),
            patch.object(grouped, "_draw", side_effect=self.record_draw),
            patch.object(Path, "write_bytes", side_effect=OSError("output")) as save,
            self.assertRaisesRegex(OSError, "output"),
        ):
            self.prepare()
        save.assert_called_once_with(b"png")
        self.assertEqual(self.drawn, [1])

    def test_native_pair_panels_match_pandas_lines_and_png_including_sparse_windows(self):
        from .calibration_summary import RESISTANCE_SIM_COL, RESISTANCE_TARGET_COL

        days = np.arange(750)

        def pulses(first, second):
            values = np.zeros_like(days)
            values[[1, 366]] = [first, second]
            return values

        # The first observations have just left the primary window on day
        # 366. Expand for 49, stay at 50, and handle zero in either window.
        data = {
            "time_in_years": 1. + days / 365.,
            "alpha_currently_infected": pulses(7, 49),
            "beta_currently_infected": pulses(11, 50),
            "alpha_infected_with_any_r_positive_drug_a": pulses(5, 13),
            "beta_infected_with_any_r_positive_drug_a": pulses(7, 11),
            "alpha_infected_with_any_r_positive_drug_b": pulses(2, 4),
            "alpha_infected_with_any_r_positive_community_drug_a": pulses(1, 1),
        }
        # Cross the 256-column chunk boundary with repeated denominators
        # and distinct percentages that are sensitive to addition order.
        for i in range(255):
            data[f"alpha_infected_with_any_r_positive_extra_{i}"] = pulses(i % 8, i % 50)
        frame = pd.DataFrame(data).convert_dtypes(dtype_backend="pyarrow")
        original = frame.copy(deep=True)
        benchmark = pd.DataFrame({
            "Bacteria": ["alpha", "beta", "alpha", "alpha"],
            "Drug": ["drug_a", "drug_a", "drug_b", "extra_0"], "Note": [""] * 4,
            RESISTANCE_SIM_COL: [1., 2., 3., 4.], RESISTANCE_TARGET_COL: [0., 0., 1., np.nan],
        })
        config = replace(render._only(self.config, 12), smoothing_window_days=1, dpi=60,
                         calibration_window_years_before=1, calibration_window_years_after=0)
        panels, images, events = [], [], []
        calculate = grouped._native_pair_percentages

        def record(frame, entries, **kwargs):
            result = calculate(frame, entries, **kwargs)
            self.assertIsNotNone(result)
            events.append(("rolling" if kwargs else "daily", len(entries)))
            return result

        def lookup(config):
            events.append("lookup")
            return {"data": benchmark}

        def capture(path, **kwargs):
            panels.append([ax.lines[0].get_ydata().copy() for ax in plt.gcf().axes])
            png = io.BytesIO()
            plt.savefig(png, format="png", **kwargs)
            images.append(png.getvalue())

        with (
            patch.object(grouped, "get_resistance_benchmark_table", side_effect=lookup),
            patch.object(grouped, "_native_pair_percentages", side_effect=record),
        ):
            grouped._draw(frame, config, self.run, self.size, capture)
            grouped._draw(frame, config, self.run, self.size, capture,
                          before_last=lambda: events.append("publish"), native_reductions=True)
        self.assertEqual(events, ["lookup", ("daily", 258), "publish", "lookup", ("rolling", 3)])
        for expected, actual in zip(*panels, strict=True):
            np.testing.assert_array_equal(expected, actual)
        self.assertTrue(images[0] == images[1])
        pd.testing.assert_frame_equal(frame, original, check_exact=True)

    def test_native_pairs_refuse_late_nulls_floats_negatives_and_inexact_prefixes(self):
        entries = [{"numerator_col": name, "denominator_col": "total"} for name in ("a", "b")]
        limit = 2**53 // 4
        frame = pd.DataFrame({"a": [0, 0, 1, 1], "b": [0, 0, 1, 1], "total": [limit] * 4},
                             dtype="int64[pyarrow]")
        for windows in (None, (2, 2, 50.), (2, 4, 50.)):
            with self.subTest(windows=windows):
                self.assertIsNotNone(grouped._native_pair_percentages(frame, entries, windows))
                for invalid in (
                    frame.assign(b=pd.Series([0, 0, 1, None], dtype="int64[pyarrow]")),
                    frame.assign(b=frame["b"].astype("float64[pyarrow]")),
                    frame.assign(b=-frame["b"]),
                    frame.assign(total=frame["total"] + 1),
                    frame.set_index(pd.Index([0, 2, 1, 3])),
                ):
                    self.assertIsNone(grouped._native_pair_percentages(invalid, entries, windows))

    def test_native_pair_sums_check_repeated_denominators_and_single_window(self):
        entries = [{"numerator_col": "a", "denominator_col": "total"}] * 3
        frame = pd.DataFrame({"a": [0, 1], "total": [0, 3]}, dtype="int64[pyarrow]")
        _, mean = grouped._native_pair_percentages(frame, entries, (1, 1, 50.))
        self.assertTrue(np.isnan(mean[0]))
        self.assertEqual(mean[1], 1 / 3 * 100)
        # The per-day sum would exceed exact double storage before the
        # time prefix does. Reject even when all entries share a column.
        frame["total"] = pd.Series([0, 2**53 // 3 + 1], dtype="int64[pyarrow]")
        self.assertIsNone(grouped._native_pair_percentages(frame, entries))

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Linux anonymous files required")
    def test_real_workers_match_every_serial_png_and_status_in_order(self):
        days = np.arange(2048)
        self.frame = pd.DataFrame({
            "time_step": days, "time_in_years": 94 + days / 365.0, "policy_option": 0,
            "total_population": 100 + days, "number_in_hospital": 3,
            "number_severely_immunosuppressed": 2, "infection_acquisition_people_past_year": 7,
            "infection_proportion": (days % 3) / 100, "total_currently_infected": 8,
            "org_infection_acquisition_events_carrier_at_acquisition": days % 6,
            "org_infection_acquisition_events_non_carrier_at_acquisition": 1,
            "infection_acquisition_people_count": 9, "infection_acquisition_people_with_any_r_count": 3,
            "org_infection_resolution_immune_clearance": 3, "currently_taking_drug_count": 2,
            "org_applied_activity_sum": days / 2050, "org_max_possible_applied_activity_sum": 1.0,
            "org_day_7_evaluations": 5, "org_day_7_drug_used": days % 4, "syndrome_1_infected": 4,
            "north_america_population": 50, "new_drug_initiations_count": 3,
            "org_infections_prevented_by_drug": days % 5, "deaths_sepsis_past_year": days % 7,
            "deaths_infection_non_sepsis_past_year": days % 9, "extra_unrelated_matrix": 7,
            "org_currently_infected": days % 8, "org_infected_with_any_r_positive_a": days % 2,
            "org_infected_with_any_r_positive_b": days % 3,
        }).convert_dtypes(dtype_backend="pyarrow")
        original = self.frame.copy(deep=True)
        serial = replace(self.config, output_dir=self.root / "serial")
        serial.output_dir.mkdir()
        expected = io.StringIO()
        with plt.rc_context(), patch.object(grouped, "get_resistance_benchmark_table", return_value=None):
            plt.rcdefaults()
            plt.style.use("seaborn-v0_8")
            with redirect_stdout(expected):
                grouped._draw(self.frame, serial, self.run, self.size, plt.savefig)
            for workers in (2, 4, 5):
                directory = self.root / str(workers)
                directory.mkdir()
                self.config = replace(self.config, output_dir=directory)
                actual = io.StringIO()
                with (
                    self.subTest(workers=workers),
                    redirect_stdout(actual),
                    patch.object(render, "_drawing_plan", return_value=render._groups(workers)),
                    patch.object(render, "_admitted", return_value=True),
                    patch.object(render, "_publish", wraps=render._publish) as publish,
                ):
                    self.assertTrue(self.prepare())
                    publish.assert_called_once()
                    self.assertEqual(expected.getvalue(), actual.getvalue())
                    self.assertEqual(len(list(directory.glob("*.png"))), 12)
                    for path in serial.output_dir.glob("*.png"):
                        self.assertTrue(path.read_bytes() == (directory / path.name).read_bytes(), path.name)
        pd.testing.assert_frame_equal(self.frame, original, check_exact=True)
