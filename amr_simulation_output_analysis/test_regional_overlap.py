"""Regional report lifetime, identity checks and real isolated worker round trip."""

from contextlib import contextmanager
import os
from pathlib import Path
import signal
import tempfile
import unittest
from unittest.mock import Mock, patch

import pandas as pd

from . import calibration_summary as summary
from . import node_analysis_protocol as protocol
from . import regional_overlap as overlap
from .cache_provenance import SourceChangedError, source_fingerprint
from .config import PlotConfig
from .test_regional_resistance_sidecar import (
    BACTERIA, full_frame, set_pair, sidecar_frame, targets,
)


def identity(path):
    return {**source_fingerprint(path), "sha256": protocol._digest(path)}


def full(days):
    return full_frame(steps=range(days)).assign(simulation_summary_schema_version=18, policy_option=0)


class RegionalOverlapTests(unittest.TestCase):
    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.path = Path(root.name).resolve() / "simulation_summary_123456_repeat_2.csv"
        self.path.write_bytes(b"fixture")
        self.sidecar = summary._regional_sidecar_path(self.path)
        self.sidecar.write_bytes(b"companion")
        self.frame = full(3)
        self.window = self.frame["time_step"].iloc[1:]
        self.config = PlotConfig(simulation_csv=self.path)

    def source(self):
        return protocol.VerifiedPlotSource(identity(self.path), 123456, None, identity(self.sidecar))

    def plan(self, references=None):
        references = targets() if references is None else references
        return dict(
            path=str(self.path), full=identity(self.path), regional=identity(self.sidecar),
            request=overlap._request(summary._regional_layout(self.frame), self.window, references, references),
        )

    @contextmanager
    def active(self, enabled=True):
        token = protocol.verified_plot_source.set(self.source())
        try:
            with overlap.regional_overlap(enabled=enabled):
                yield overlap._current.get()
        finally:
            protocol.verified_plot_source.reset(token)

    def take(self, **changes):
        args = dict(path=self.path, loaded_source=source_fingerprint(self.path), frame=self.frame,
                    selected=self.window, prevalence=targets(), conditional=targets())
        return overlap.take_regional_report(**{**args, **changes})

    def test_pinned_targets_and_arrow_identity_produce_complete_window_only(self):
        self.config.start_year = summary.CalibrationTargets.load(summary.REPO_ROOT).target_year
        self.config.calibration_window_years_before = 0
        frame = full(365).astype({"time_step": "int64[pyarrow]", "run_id": "int64[pyarrow]"})
        with patch.object(overlap.wide_csv, "available_memory", return_value=32 * 1024**3):
            request = overlap._plan(frame, self.config, self.source())["request"]
            self.assertEqual((request["first"], request["stop"]), (0, 365))
            with self.assertRaises(summary.CalibrationWindowError):
                overlap._plan(frame.iloc[:-1], self.config, self.source())
        for remaining in (None, 512 * 1024**2):
            with patch.object(overlap.wide_csv, "available_memory", return_value=remaining):
                self.assertIsNone(overlap._plan(frame, self.config, self.source()))

    def test_memory_drop_after_planning_prevents_launch(self):
        self.config.start_year = summary.CalibrationTargets.load(summary.REPO_ROOT).target_year
        self.config.calibration_window_years_before = 0
        frame = full(365)
        capacity = 32 * 1024**3
        for remaining in (None, 0, 1024**3, capacity):
            with (
                self.subTest(remaining=remaining),
                self.active(),
                patch.object(os, "memfd_create", create=True),
                patch.object(overlap.wide_csv, "available_cpus", return_value=8),
                patch.object(overlap.wide_csv, "available_memory", side_effect=[capacity, remaining]) as probe,
                patch.object(overlap, "_launch") as launch,
            ):
                overlap.start_regional_report(frame, self.config)
                self.assertEqual(probe.call_count, 2)
                self.assertEqual(launch.call_count, int(remaining == capacity))

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Requires Linux anonymous files")
    def test_late_validator_rechecks_cpu_after_planning_and_memory_after_staging(self):
        capacity = 32 * 1024**3
        for quotas, memory, expected in (
            ([8, 1], capacity, False),       # Only the parent still fits.
            ([8, 8, 3], capacity, False),    # Three validators plus the parent need four.
            ([8, 8, 4], None, False),
            ([8, 8, 4], capacity, True),
        ):
            with (
                self.subTest(quotas=quotas, memory=memory),
                self.active() as invocation,
                patch.object(overlap, "_plan", return_value=self.plan()),
                patch.object(overlap.wide_csv, "available_cpus", side_effect=quotas),
                patch.object(overlap.wide_csv, "available_memory", side_effect=[capacity, memory]),
                patch.object(overlap.subprocess, "Popen") as launch,
            ):
                overlap.start_regional_report(self.frame, self.config)
                self.assertEqual(launch.called, expected)
                # A drop to one CPU must decline planning itself. The later
                # pre-launch probe must not mask a faulty one-worker floor.
                self.assertEqual(invocation.plan is None, quotas[1] == 1)
                self.assertEqual(invocation.child is not None, expected)
                self.assertEqual(bool(overlap.wide_csv.serial_reload.get()), expected)

    def test_no_work_without_both_workflows_verified_inputs_and_spare_cpu(self):
        with patch.object(overlap, "_plan") as prepare:
            with overlap.regional_overlap():
                overlap.start_regional_report(self.frame, self.config)
            with self.active(enabled=False):
                overlap.start_regional_report(self.frame, self.config)
            with self.active(), patch.object(overlap.wide_csv, "available_cpus", return_value=1):
                overlap.start_regional_report(self.frame, self.config)
            prepare.assert_not_called()

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Requires Linux anonymous files")
    def test_early_plan_reserves_cpu_memory_and_checks_actual_rows(self):
        from . import plot_provenance

        header = tuple(self.frame.columns)
        batches = [overlap.wide_csv._Batch(0, 8192, rows, 0, 0) for rows in (2, 1)]
        capacity = 32 * 1024**3
        child = Mock()
        child.poll.return_value = child.wait.return_value = 0
        with (
            self.active(),
            patch.object(plot_provenance, "_full_schema", return_value=(header, frozenset())),
            patch.object(overlap, "_layout_plan", return_value=self.plan()) as build,
            patch.object(overlap.wide_csv, "available_memory", return_value=capacity),
            patch.object(overlap.wide_csv, "available_cpus", return_value=8),
            patch.object(overlap.subprocess, "Popen", return_value=child) as create,
        ):
            reserve = overlap.wide_csv.full_read_budget.get()
            for cpu, memory in ((2, capacity), (8, None), (8, 256 * 1024**2)):
                self.assertEqual(reserve(self.path, header, batches, 20, cpu, memory), (cpu, memory))
            self.assertEqual(reserve(self.path, header[:-1], batches, 20, 8, capacity), (8, capacity))
            create.assert_not_called()
            cpu, memory = reserve(self.path, header, batches, 20, 8, capacity)
            self.assertEqual(cpu, 5)
            self.assertEqual(build.return_value["workers"], 3)
            self.assertLess(memory, capacity)
            self.assertGreater(memory, 0)
            self.assertEqual(build.call_args.args[0].steps.tolist(), [0, 1, 2])
            overlap.start_regional_report(self.frame, self.config)
            create.assert_called_once()
            self.assertTrue(overlap.wide_csv.serial_reload.get())
            self.assertIsNone(self.take(frame=self.frame.assign(time_step=[0, 1, 3])))
            child.communicate.assert_not_called()
            child.wait.assert_called_once()
        self.assertIsNone(overlap.wide_csv.full_read_budget.get())
        self.assertFalse(overlap.wide_csv.serial_reload.get())

    def test_full_reader_retains_memory_drops_during_regional_admission(self):
        from . import plot_provenance

        # Exercise both real schedulers without allocating the 35,040-day CSV.
        wide = overlap.wide_csv
        gib = 1024**3
        capacity = 256 * gib
        header, _ = plot_provenance._full_schema()
        positions = list(range(16679))
        batches = [wide._Batch(0, 512 * 1024**2, wide.BATCH_ROWS, 0, 0)] * 17
        batches.append(wide._Batch(0, 56 * 1024**2, 224, 0, 0))
        # With 60 GiB the Full reader can admit three readers alone or
        # two with regional validation. A later rebound cannot buy more.
        cases = (
            # Readings after indexing, startup error, launch attempted, Full workers
            ((None,), False, False, 0),
            ((0,), False, False, 0),
            ((40 * gib,), False, False, 0),
            ((60 * gib,), True, True, 3),
            ((60 * gib,), False, True, 2),
            ((capacity, 60 * gib), False, True, 2),
            ((capacity, None), False, True, 0),
            ((capacity, capacity, 60 * gib), False, True, 2),
            ((capacity, capacity, 0), False, True, 0),
            ((capacity, capacity, None), False, True, 0),
        )
        for readings, fail, attempted, expected in cases:
            samples = iter((capacity, capacity, *readings))
            with (
                self.subTest(readings=readings, launch_failure=fail),
                self.active(),
                patch.object(os, "memfd_create", create=True),
                patch.object(wide, "_MIN_BYTES", 0),
                patch.object(wide, "available_cpus", return_value=48),
                patch.object(wide, "available_memory", side_effect=lambda: next(samples, capacity)),
                patch.object(wide, "_index", return_value=(header, positions, batches)),
                patch.object(overlap, "_layout_plan", return_value=self.plan()),
                patch.object(overlap, "_launch", side_effect=OSError() if fail else None) as launch,
                patch.object(wide, "_parallel") as read,
            ):
                result = wide.read_projection(self.path, list(header[:len(positions)]))
                self.assertEqual(launch.called, attempted)
                if expected:
                    read.assert_called_once()
                    self.assertEqual(read.call_args.args[5], expected)
                    self.assertIs(result, read.return_value)
                else:
                    read.assert_not_called()
                    self.assertIsNone(result)

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Requires Linux anonymous files")
    def test_revoked_memory_reaps_regional_reader_before_serial_fallback(self):
        from . import data_loader, plot_provenance

        wide = overlap.wide_csv
        header = tuple(self.frame.columns)
        batches = [wide._Batch(0, 8192, rows, 0, 0) for rows in (2, 1)]
        capacity = 32 * 1024**3
        original_read = pd.read_csv
        for status, changed, error in (
            (None, None, None),
            (None, self.path, SourceChangedError),
            (None, self.sidecar, SourceChangedError),
            (overlap._CHANGED, None, SourceChangedError),
            (-signal.SIGINT, self.path, KeyboardInterrupt),
            (-signal.SIGTERM, None, SystemExit),
        ):
            self.path.write_bytes(b"time_step\n0\n1\n2\n")
            self.sidecar.write_bytes(b"companion")
            child = Mock(returncode=status)
            child.poll.return_value = status

            def wait():
                if changed is not None:
                    changed.write_bytes(b"replacement during cleanup")
                if child.returncode is None:
                    child.returncode = -signal.SIGKILL
                return child.returncode

            def serial(*args, **kwargs):
                child.wait.assert_called_once_with()
                child.stdout.close.assert_called_once_with()
                self.assertIsNone(invocation.child)
                self.assertIsNone(invocation.reload_token)
                self.assertFalse(wide.serial_reload.get())
                return original_read(*args, **kwargs)

            child.wait.side_effect = wait
            with (
                self.subTest(status=status, changed=changed),
                self.active() as invocation,
                patch.object(plot_provenance, "_full_schema", return_value=(header, frozenset())),
                patch.object(wide, "_MIN_BYTES", 0),
                patch.object(wide, "available_cpus", return_value=8),
                patch.object(wide, "available_memory", side_effect=[capacity] * 5 + [0]),
                patch.object(wide, "_index", return_value=(header, [0], batches)),
                patch.object(overlap, "_layout_plan", return_value=self.plan()),
                patch.object(overlap.subprocess, "Popen", return_value=child) as launch,
                patch.object(wide, "_parallel") as parallel,
                patch.object(pd, "read_csv", side_effect=serial) as fallback,
            ):
                if error is None:
                    result = data_loader._read_simulation_subset(self.path, ["time_step"])
                    self.assertEqual(result["time_step"].tolist(), [0, 1, 2])
                    fallback.assert_called_once()
                else:
                    with self.assertRaises(error):
                        data_loader._read_simulation_subset(self.path, ["time_step"])
                    fallback.assert_not_called()
                launch.assert_called_once()
                parallel.assert_not_called()
                self.assertEqual(child.kill.called, status is None)
                child.wait.assert_called_once_with()
                child.stdout.close.assert_called_once_with()
                self.assertIsNone(invocation.child)
                self.assertIsNone(invocation.reload_token)
                self.assertFalse(wide.serial_reload.get())

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Requires Linux anonymous files")
    def test_cpu_or_memory_loss_reaps_readers_and_regional_before_serial_retry(self):
        from . import data_loader, plot_provenance

        wide = overlap.wide_csv
        header = tuple(self.frame.columns)
        batches = [wide._Batch(0, 8192, rows, 0, 0) for rows in (2, 1)]
        self.path.write_bytes(b"time_step\n0\n1\n2\n")
        original_read = pd.read_csv
        # Either reduced allowance still fits two CSV readers on their own.
        # The concurrent regional scan needs three CPUs and over two GiB.
        for launched, quota, gib, status, error in (
            (1, 4, 32, None, None), (2, 4, 32, None, None), (2, 8, 3, None, None),
            (2, 4, 32, -signal.SIGTERM, SystemExit),
            (2, 4, 32, overlap._CHANGED, SourceChangedError),
        ):
            children = [Mock() for _ in range(launched)]
            for index, child in enumerate(children):
                child.poll.return_value = child.returncode = status if index == 0 else None
                child.wait.return_value = child.returncode or -signal.SIGKILL

            def serial(*args, **kwargs):
                self.assertIsNone(invocation.child)
                self.assertFalse(wide.serial_reload.get())
                for child in children:
                    child.wait.assert_called_once_with()
                return original_read(*args, **kwargs)

            with (
                self.subTest(launched=launched, quota=quota, gib=gib, status=status),
                self.active() as invocation,
                patch.object(plot_provenance, "_full_schema", return_value=(header, frozenset())),
                patch.object(wide, "_MIN_BYTES", 0),
                patch.object(wide, "_index", return_value=(header, [0], batches)),
                patch.object(overlap, "_layout_plan", return_value=self.plan()),
                patch.object(wide.subprocess, "Popen", side_effect=children) as launch,
                patch.object(wide, "available_cpus",
                             side_effect=lambda: 8 if launch.call_count < launched else quota),
                patch.object(wide, "available_memory",
                             side_effect=lambda: (32 if launch.call_count < launched else gib) * 1024**3),
                patch.object(pd, "read_csv", side_effect=serial) as fallback,
            ):
                if error is None:
                    result = data_loader._read_simulation_subset(self.path, ["time_step"])
                    self.assertEqual(result["time_step"].tolist(), [0, 1, 2])
                    fallback.assert_called_once()
                else:
                    with self.assertRaises(error):
                        data_loader._read_simulation_subset(self.path, ["time_step"])
                    fallback.assert_not_called()
                self.assertEqual(launch.call_count, launched)
                self.assertFalse(wide.serial_reload.get())
                children[0].stdout.close.assert_called_once_with()
                for child in children:
                    self.assertEqual(child.kill.called, child.returncode is None)
                    child.wait.assert_called_once_with()

    def test_validation_budget_accounts_for_all_participants_and_memory(self):
        reserve = 1024**3
        per_cpu = 384 * 1024**2
        for cpus, gib, workers in ((4, 32, 1), (8, 32, 3), (20, 32, 6), (20, 2, 1), (20, 3, 3)):
            with self.subTest(cpus=cpus, gib=gib):
                plan = {}
                total = overlap._validation_budget(plan, cpus, gib * 1024**3, reserve)
                self.assertEqual(plan["workers"], workers)
                self.assertEqual(total, reserve + (workers * per_cpu if workers > 1 else 0))
                self.assertLessEqual(workers + min(4, cpus - 2) + 1, cpus)
                self.assertLessEqual(total, gib * 1024**3 * 3 // 4)

    def test_active_reservation_tracks_admitted_plan_and_preserves_late_errors(self):
        gib = 1024**3
        self.assertEqual(overlap.active_reservation(), (0, 0))
        with self.active() as invocation:
            invocation.plan = self.plan()
            reserved = overlap._validation_budget(invocation.plan, 16, 96 * gib, 30 * gib)
            self.assertEqual(overlap.active_reservation(), (0, 0))
            child = invocation.child = Mock()
            child.poll.return_value = None
            self.assertEqual(overlap.active_reservation(), (6, reserved))
            self.assertEqual(reserved, 30 * gib + 6 * 384 * 1024**2)
            child.poll.return_value = child.wait.return_value = child.returncode = overlap._CHANGED
            self.assertEqual(overlap.active_reservation(), (0, 0))
            child.communicate.assert_not_called()
            child.stdout.close.assert_not_called()
            child.communicate.return_value = (b"", None)
            with self.assertRaises(SourceChangedError):
                self.take()
            child.wait.assert_called_once_with()
            child.stdout.close.assert_called_once_with()

    @unittest.skipUnless(hasattr(os, "pread"), "Independent positional reads required")
    def test_reread_charges_only_the_live_validator(self):
        mib = 1024**2
        with (
            self.active() as invocation,
            patch.object(overlap.wide_csv, "available_cpus", return_value=8) as cpus,
            patch.object(overlap.wide_csv, "available_memory", return_value=8192 * mib) as memory,
        ):
            invocation.plan = self.plan()
            reserved = overlap._validation_budget(invocation.plan, 8, 8192 * mib, 1024 * mib)
            child = invocation.child = Mock()
            child.poll.return_value = None
            self.assertEqual(protocol._readers(512 * mib), 0)
            # Three slots remain with the validator even if quota changes.
            cpus.return_value = 11
            memory.return_value = reserved + 512 * mib
            self.assertEqual(protocol._readers(512 * mib), 8)
            memory.return_value -= 1
            self.assertEqual(protocol._readers(512 * mib), 0)
            child.poll.return_value = child.wait.return_value = child.returncode = 0
            self.assertEqual(protocol._readers(512 * mib), 11)
            child.communicate.assert_not_called()

    def test_early_child_cancellation_does_not_become_serial_fallback(self):
        child = Mock()
        child.poll.return_value = child.wait.return_value = -signal.SIGTERM
        with self.assertRaises(SystemExit), self.active() as invocation:
            invocation.child = child
        child.stdout.close.assert_called_once()
        child.wait.assert_called_once()
        self.assertIsNone(overlap.wide_csv.full_read_budget.get())

    def test_early_exit_cancels_reaps_and_resets_the_invocation(self):
        child = Mock()
        child.poll.return_value = None
        with self.assertRaises(KeyboardInterrupt), self.active() as invocation:
            invocation.child = child
            raise KeyboardInterrupt
        child.kill.assert_called_once_with()
        child.wait.assert_called_once_with()
        child.stdout.close.assert_called_once_with()
        self.assertIsNone(overlap._current.get())

    def test_different_summary_request_cannot_consume_a_prepared_result(self):
        for change in (
            dict(path=self.path.with_name("simulation_summary_123456.csv")),
            dict(loaded_source=None),
            dict(selected=self.window.iloc[1:]),
            dict(frame=self.frame.assign(time_step=[0, 1, 3])),
            dict(frame=self.frame.assign(run_id=987654)),
            dict(frame=self.frame.drop(columns=[f"{BACTERIA[0]}_currently_infected"])),
            dict(prevalence=targets().assign(target=0.25)),
            dict(prevalence=targets().assign(include_in_score=[True, False])),
            dict(conditional=targets().iloc[:1]),
        ):
            with self.subTest(fields=list(change)), self.active() as invocation:
                child = invocation.child = Mock()
                invocation.plan = self.plan()
                self.assertIsNone(self.take(**change))
                child.communicate.assert_not_called()
                child.wait.assert_called_once_with()

    def test_file_changes_before_and_while_joining_are_fatal(self):
        with self.active() as invocation:
            invocation.child = Mock()
            invocation.plan = self.plan()
            self.sidecar.write_bytes(b"new bytes")
            with self.assertRaises(SourceChangedError):
                self.take()
        with self.active() as invocation:
            child = invocation.child = Mock(returncode=1)
            invocation.plan = self.plan()

            def replace(*, timeout):
                self.path.write_bytes(b"updated input")
                return b"", None

            child.communicate.side_effect = replace
            with self.assertRaises(SourceChangedError):
                self.take()

    def test_malformed_worker_reply_cannot_hide_a_replaced_source(self):
        def replace(*, timeout):
            self.sidecar.write_bytes(b"replacement during join")
            return b"{", None

        with self.active() as invocation:
            child = invocation.child = Mock(returncode=0)
            child.communicate.side_effect = replace
            invocation.plan = self.plan()
            with self.assertRaises(SourceChangedError):
                self.take()

    def test_worker_failures_retry_serial_but_cancellation_propagates(self):
        # A validator-only cancellation is relayed as 128 + signum by
        # the isolated supervisor after it has reaped all its children.
        for code in (1, 0, -signal.SIGINT, -signal.SIGTERM, 128 + signal.SIGINT, 128 + signal.SIGTERM):
            with self.subTest(code=code), self.active() as invocation:
                child = invocation.child = Mock(returncode=code)
                child.communicate.return_value = (b"truncated", None)
                invocation.plan = self.plan()
                if code < 0 or code >= 128:
                    interrupted = code in (-signal.SIGINT, 128 + signal.SIGINT)
                    with self.assertRaises(KeyboardInterrupt if interrupted else SystemExit):
                        self.take()
                else:
                    self.assertIsNone(self.take())
                child.wait.assert_called_once_with()

    @unittest.skipUnless(hasattr(os, "memfd_create"), "Requires Linux anonymous file support")
    def test_isolated_worker_uses_the_serial_loader_and_validates_unselected_days(self):
        data = sidecar_frame(steps=range(3))
        # The second reference is excluded, so its high values must not be averaged.
        set_pair(data, BACTERIA[1], [5, 5, 5], [5, 5, 5], [5, 5, 5])
        scored = targets().assign(include_in_score=[True, False])
        for invalid in (False, True):
            set_pair(data, BACTERIA[0], [1, 10, 20], [2 if invalid else 1, 2, 3], [0.5, 0.5, 0.75])
            data.to_csv(self.sidecar, index=False)
            # Use a compact synthetic two-day window in this process test.
            # The complete annual planning check is exercised separately.
            with (
                self.subTest(invalid=invalid),
                self.active() as invocation,
                patch.object(overlap.wide_csv, "available_cpus", return_value=2),
                patch.object(overlap.wide_csv, "available_memory", return_value=32 * 1024**3),
                patch.object(overlap, "_plan", return_value=self.plan(scored)),
            ):
                overlap.start_regional_report(self.frame, self.config)
                self.assertIsNotNone(invocation.child)
                with (
                    patch.object(overlap.wide_csv, "_MIN_BYTES", 0),
                    patch.object(overlap.wide_csv, "available_cpus") as probe,
                ):
                    self.assertTrue(overlap.wide_csv.serial_reload.get())
                    self.assertIsNone(overlap.wide_csv.read_projection(self.path, ["time_step"]))
                    probe.assert_not_called()
                result = self.take(prevalence=scored, conditional=scored)
                self.assertFalse(overlap.wide_csv.serial_reload.get())
                self.assertIsNone(self.take())

            def load():
                return summary._load_regional_resistance_sidecar(
                    self.path, self.frame, self.window, scored, scored,
                )

            if invalid:
                self.assertIsNone(result)
                with self.assertRaisesRegex(ValueError, "positive counts"):
                    load()
            else:
                sidecar, _ = load()
                expected, _ = summary._calculate_regional_resistance_table(sidecar, scored, scored)
                pd.testing.assert_frame_equal(result, expected, check_exact=True)

                # Even a matching filesystem stamp cannot replace a verified digest.
                changed = self.plan()
                changed["regional"]["sha256"] = "0" * 64
                with (
                    self.active(),
                    patch.object(overlap.wide_csv, "available_cpus", return_value=2),
                    patch.object(overlap.wide_csv, "available_memory", return_value=32 * 1024**3),
                    patch.object(overlap, "_plan", return_value=changed),
                ):
                    overlap.start_regional_report(self.frame, self.config)
                    with self.assertRaises(SourceChangedError):
                        self.take()
