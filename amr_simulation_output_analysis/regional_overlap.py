"""Overlap one verified regional report with grouped plots in the same invocation.

Only the parent writes reports. The worker has no plot/cache state and runs
the ordinary all-day validation and reduction. Unavailable inputs, warnings
from the CSV parser and worker failures return to the original serial path.
"""

from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar, Token
from dataclasses import dataclass
import json
import logging
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import warnings

if __name__ == "__main__" and not __package__:
    # Isolated worker. Import only from the same installation as the parent.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from worker_lifetime import watch_parent

    _worker_plan = json.load(sys.stdin)
    watch_parent(_worker_plan[0])

import pandas as pd

from amr_simulation_output_analysis import calibration_summary as summary
from amr_simulation_output_analysis import node_analysis_protocol as protocol
from amr_simulation_output_analysis import wide_csv, worker_lifetime
from amr_simulation_output_analysis.cache_provenance import SourceChangedError, assert_source_unchanged


_LOG = logging.getLogger(__name__)
_TARGET_COLUMNS = ["bacteria_slug", "drug_slug", "target", "include_in_score"]
_CHANGED = 3


@dataclass(repr=False)
class _Invocation:
    child: subprocess.Popen | None = None
    plan: dict | None = None
    reload_token: Token | None = None

    def close(self):
        if self.reload_token is not None:
            wide_csv.serial_reload.reset(self.reload_token)
            self.reload_token = None
        if self.child is not None:
            try:
                worker_lifetime.reap(self.child)
                # An isolated validator can receive cancellation without its
                # supervisor. The latter reaps its children before relaying it.
                code = self.child.returncode
                if (code in (128 + signal.SIGINT, 128 + signal.SIGTERM)
                        and not isinstance(sys.exc_info()[1], (KeyboardInterrupt, SystemExit))):
                    worker_lifetime.check_cancelled(128 - code)
            finally:
                self.child.stdout.close()
                self.child = None

    def discard_early(self):
        """Release a speculative reader before falling back to the original CSV parser."""
        child = self.child
        self.close()  # Reap and propagate cancellation before checking either input.
        if child is not None:
            if child.returncode == _CHANGED:
                raise SourceChangedError("Source changed during regional reporting")
            _check_files(self.plan)


_current = ContextVar("regional_report", default=None)


@contextmanager
def regional_overlap(*, enabled=True):
    """Own and reap the optional child even if a callback fails or exits early."""
    invocation = _Invocation() if enabled else None
    token = _current.set(invocation)
    budget = wide_csv.full_read_budget.set(_reserve_during_load if enabled else None)
    try:
        yield
    finally:
        wide_csv.full_read_budget.reset(budget)
        _current.reset(token)
        if invocation is not None:
            invocation.close()


def _metadata(identity):
    return {key: value for key, value in identity.items() if key != "sha256"}


def _check_files(plan):
    path = Path(plan["path"])
    sidecar = summary._regional_sidecar_path(path)
    assert_source_unchanged(path, _metadata(plan["full"]))
    assert_source_unchanged(sidecar, _metadata(plan["regional"]))
    return sidecar


def _required_memory(source, request):
    # Allow for plotting and a raw subset reload, file pages, the interpreter,
    # a whole wide tokenizer batch (including strings) and retained window data.
    groups = len(summary.REGIONAL_RESISTANCE_REGIONS) * len(request["bacteria"])
    width = 4 + groups * (1 + 2 * len(request["drugs"]))
    chunk = min(request["days"], summary.REGIONAL_CHUNK_ROWS)
    window_days = request["stop"] - request["first"]
    reserve = source.fingerprint["st_size"] + source.regional_fingerprint["st_size"] + 1024**3
    return reserve + width * (128 * chunk + 24 * window_days)


def _request(layout, selected, prevalence, conditional):
    # Encode runs and windows as ranges only after checking every day.
    first = int(selected.iloc[0])
    stop = first + len(selected)
    if (layout.steps.tolist() != list(range(len(layout.steps)))
            or selected.tolist() != list(range(first, stop))):
        raise ValueError("Expected contiguous model days")

    def targets(matrix):
        # Like the summary, score every finite target in a table without the flag.
        rows = matrix.assign(include_in_score=matrix.get("include_in_score", True))[_TARGET_COLUMNS]
        return [[str(b), str(d), None if pd.isna(t) else float(t), bool(included)]
                for b, d, t, included in rows.itertuples(index=False, name=None)]

    return dict(
        days=len(layout.steps), run_id=layout.run_id, bacteria=layout.bacteria, drugs=layout.drugs,
        first=first, stop=stop, prevalence=targets(prevalence), conditional=targets(conditional),
    )


def _plan(frame, config, source):
    summary.check_snapshot_rows(frame, source.run_id)
    if not pd.api.types.is_integer_dtype(frame["time_step"]):
        return None
    plan = _layout_plan(summary._regional_layout(frame), config, source)
    if _required_memory(source, plan["request"]) > (wide_csv.available_memory() or 0) * 3 // 4:
        return None
    return plan


def _layout_plan(layout, config, source):
    path = Path(config.simulation_csv).resolve()
    plan = dict(path=str(path), full=source.fingerprint.copy(), regional=source.regional_fingerprint.copy())
    _check_files(plan)
    targets = summary.CalibrationTargets.load(summary.REPO_ROOT)
    options = dict(window_years_before=config.calibration_window_years_before,
                   window_years_after=config.calibration_window_years_after)
    rows = pd.DataFrame({"time_step": layout.steps, "run_id": layout.run_id})
    years = config.start_year + layout.steps / 365.0
    window = summary._ensure_year_slice(rows, years, targets.target_year, **options)
    summary._validate_calibration_window(window, targets.target_year,
                                         simulation_start_year=config.start_year, **options)
    plan["request"] = _request(layout, window["time_step"], *summary._load_resistance_targets(targets))
    return plan


def _reader_charge(reserved_bytes):
    # The CSV reader spends three quarters of its input. Round the gross
    # charge up so even the last reserved byte stays with the validator.
    return (4 * reserved_bytes + 2) // 3


def _launch(invocation, plan, *, readers=1):
    invocation.plan = plan
    env = worker_lifetime.worker_environment()
    with os.fdopen(os.memfd_create("regional-plan"), "w+") as stream:
        json.dump([os.getpid(), pd.__version__, plan], stream, allow_nan=False)
        stream.seek(0)
        # The process can still lose quota after admission. Check once more
        # after staging and leave room for the concurrent parent or readers.
        reservation = wide_csv.ReadReservation(
            plan["workers"], _reader_charge(plan["reserved_bytes"]), invocation.discard_early,
        )
        if (wide_csv.available_cpus() < reservation.cpus + readers
                or (wide_csv.available_memory() or 0) < reservation.memory):
            raise ValueError("Regional budget changed before launch")
        invocation.child = subprocess.Popen(
            [sys.executable, "-I", "-B", __file__], stdin=stream,
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=env,
        )
        invocation.reload_token = wide_csv.serial_reload.set(reservation)


def _validation_budget(plan, cpus, memory, reserve):
    # Leave room for the main process and up to four detail renderers
    # even if regional validation is still active when plotting begins.
    # A one-CPU regional read uses the original serial implementation.
    headroom = (memory or 0) * 3 // 4 - reserve
    if cpus < 2 or headroom < 0:
        return None
    per_cpu = 384 * 1024**2
    workers = min(worker_lifetime.MAX_REGIONAL_CPUS, cpus - 1 - worker_lifetime.MAX_DETAIL_WORKERS,
                  headroom // per_cpu)
    plan["workers"] = max(1, workers)
    plan["reserved_bytes"] = reserve + (workers * per_cpu if workers >= 2 else 0)
    return plan["reserved_bytes"]


def active_reservation():
    """Return the admitted CPU count and bytes while the validator is live.

    Polling leaves its reply, exit status and input checks to the normal
    summary and cleanup paths. Never estimate the plan from a later quota.
    """
    invocation = _current.get()
    if invocation is None or invocation.child is None or invocation.child.poll() is not None:
        return 0, 0
    return invocation.plan["workers"], invocation.plan["reserved_bytes"]


def _reserve_during_load(path, header, batches, selected, cpus, memory, *, verified_full=False):
    """Return the Full reader's remaining CPUs and memory after the last check."""
    invocation = _current.get()
    remaining, memory, charge = _start_during_load(
        invocation, path, header, batches, selected, cpus, memory, verified_full=verified_full,
    )
    if memory is None:
        return remaining, None

    # Every sample is gross headroom. Apply the regional allowance once,
    # after the final sample, even if the previous check saw more memory.
    available = max(0, min(memory, wide_csv.available_memory() or 0) - charge)
    if charge:
        remaining = min(remaining, wide_csv.available_cpus() - (cpus - remaining))
    if charge and wide_csv.reader_plan(
        remaining, available, batches, len(header), selected, "batched", verified_full=verified_full,
    )[0] < 2:
        invocation.discard_early()
        # Once admission fails the original parser owns this read.
        return cpus, 0
    return remaining, available


def _start_during_load(invocation, path, header, batches, selected, cpus, memory, *, verified_full):
    """Speculate on contiguous native days, checked against all actual rows at join."""
    source = protocol.verified_plot_source.get()
    if (invocation is None or invocation.plan is not None or source is None
            or not source.regional_fingerprint or cpus < 3 or not memory
            or not hasattr(os, "memfd_create") or len(batches) < 2):
        return cpus, memory, 0
    try:
        from .config import PlotConfig
        from .plot_provenance import _full_schema

        # Use only an already verified source and the complete canonical
        # header. Never allocate arrays using an untrusted manifest count.
        days = sum(batch.rows for batch in batches)
        if (days * 256 > memory // 8 or os.path.normcase(str(path.resolve())) != source.fingerprint["path"]
                or tuple(header) != _full_schema()[0]):
            return cpus, memory, 0
        layout = summary._RegionalLayout(
            pd.Series(range(days), dtype="int64"), source.run_id, *summary._regional_axes(header)
        )
        # Scheduling may assume the default CLI options. The authoritative
        # request is rebuilt from the real config, targets and rows at join.
        plan = _layout_plan(layout, PlotConfig(simulation_csv=path), source)
        reserve = _required_memory(source, plan["request"])
        # Sample here so the Full reader retains the lower limit even when
        # the regional plan is declined or its child fails to start.
        memory = min(memory, wide_csv.available_memory() or 0)
        reserve = _validation_budget(plan, cpus, memory, reserve)
        if reserve is None:
            return cpus, memory, 0
        charge = _reader_charge(reserve)
        remaining = cpus - plan["workers"]
        if wide_csv.reader_plan(
            remaining, memory - charge, batches, len(header), selected, "batched", verified_full=verified_full,
        )[0] < 2:
            return cpus, memory, 0
        _launch(invocation, plan, readers=2)
        _LOG.info("Started regional validation alongside the Full CSV read (%d CPUs)", plan["workers"])
        # Keep the regional allowance even if other jobs acquired memory
        # while we launched. The child may still need its entire budget.
        memory = min(memory, wide_csv.available_memory() or 0)
        return remaining, memory, charge
    except SourceChangedError:
        raise
    except Exception:
        invocation.discard_early()
        _LOG.debug("Deferring regional validation until plotting", exc_info=True)
        return cpus, memory, 0


def start_regional_report(frame, config):
    """Start after native row and header validation and after the CSV readers exit."""
    invocation = _current.get()
    source = protocol.verified_plot_source.get()
    if (invocation is None or invocation.plan is not None or source is None
            or not source.regional_fingerprint or not hasattr(os, "memfd_create")
            or wide_csv.available_cpus() < 2):
        return
    try:
        plan = _plan(frame, config, source)
        if plan is None:
            return
        reserve = _required_memory(source, plan["request"])
        if _validation_budget(plan, wide_csv.available_cpus(), wide_csv.available_memory(), reserve) is None:
            return
        _launch(invocation, plan)
    except SourceChangedError:
        raise
    except Exception:
        # Only the original summary owns diagnostics for unsupported inputs.
        invocation.close()
        _LOG.debug("Using serial regional reporting")


def _read_table(child):
    # A stalled speculative reader must release the ordinary serial path.
    result, _ = child.communicate(timeout=300)
    worker_lifetime.check_cancelled(child.returncode)
    if child.returncode == _CHANGED:
        raise SourceChangedError("Source changed during regional reporting")
    if child.returncode:
        return None
    rows = json.loads(result)
    for row, (_, label) in zip(rows, summary.REGIONAL_RESISTANCE_REGIONS, strict=True):
        if len(row) != len(summary.REGIONAL_COLUMNS) or row[0] != label:
            return None
        for value, count in ((row[1], row[2]), (row[3], row[4])):
            if type(count) is not int or count < 0 or (value is None) != (count == 0):
                return None
            if value is not None and (type(value) is not float or not math.isfinite(value)):
                return None
    return pd.DataFrame(rows, columns=summary.REGIONAL_COLUMNS).astype({
        summary.REGIONAL_PREVALENCE: "float64", summary.REGIONAL_CONDITIONAL: "float64",
    })


def take_regional_report(path, loaded_source, frame, selected, prevalence, conditional):
    """Consume at most once, at the ordinary summary's regional validation step."""
    invocation = _current.get()
    if invocation is None or invocation.child is None:
        return None
    plan = invocation.plan
    try:
        _check_files(plan)
        if str(path) != plan["path"] or loaded_source != _metadata(plan["full"]):
            return None
        summary.check_snapshot_rows(frame, plan["request"]["run_id"])
        layout = summary._regional_layout(frame)
        if _request(layout, selected, prevalence, conditional) != plan["request"]:
            return None
        table = _read_table(invocation.child)
    except SourceChangedError:
        raise
    except Exception:
        _LOG.debug("Discarded a regional report that could not be verified")
        return None
    finally:
        invocation.close()
        # Never retry on different inputs, including after a malformed reply.
        if not isinstance(sys.exc_info()[1], (KeyboardInterrupt, SystemExit)):
            _check_files(plan)
    if table is not None:
        # Emit the usual out-of-axis warning in its original place, once.
        summary._regional_pairs(layout, prevalence, conditional)
        _LOG.info("Reused regional report prepared during plotting")
    return table


def _worker(worker_plan):
    _, version, plan = worker_plan
    if version != pd.__version__:
        return 1
    warnings.simplefilter("error")
    sidecar = _check_files(plan)
    request = plan["request"]
    layout = summary._RegionalLayout(
        pd.Series(range(request["days"]), dtype="int64"), request["run_id"],
        request["bacteria"], request["drugs"],
    )
    prevalence = pd.DataFrame(request["prevalence"], columns=_TARGET_COLUMNS)
    conditional = pd.DataFrame(request["conditional"], columns=_TARGET_COLUMNS)
    selected = range(request["first"], request["stop"])
    frame, reason = summary._load_regional_resistance_sidecar(
        Path(plan["path"]), layout, selected, prevalence, conditional, regional_workers=plan.get("workers", 1),
    )
    if frame is None or reason:
        return 1
    table, reason = summary._calculate_regional_resistance_table(frame, prevalence, conditional)
    if reason:
        return 1
    _check_files(plan)
    if protocol._digest(sidecar) != plan["regional"]["sha256"]:
        return _CHANGED
    _check_files(plan)
    rows = [[None if pd.isna(value) else value for value in row]
            for row in table.itertuples(index=False, name=None)]
    json.dump(rows, sys.stdout, allow_nan=False)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(_worker(_worker_plan))
    except SourceChangedError:
        raise SystemExit(_CHANGED) from None
    except KeyboardInterrupt:
        raise SystemExit(128 + signal.SIGINT) from None
