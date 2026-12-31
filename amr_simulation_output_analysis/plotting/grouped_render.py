"""Draw grouped figures 2–11 concurrently during a verified default CLI report.

The parent draws Figure 1 and computes the all-pair series for Figure 12
while children prepare independent PNGs. It owns every output path.
"""

from __future__ import annotations

from contextlib import ExitStack, redirect_stderr, redirect_stdout
from copy import copy
import io
import json
import logging
import os
from pathlib import Path
import subprocess
import sys

if __name__ == "__main__" and not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from worker_lifetime import watch_parent

    _plan = json.loads(sys.stdin.buffer.readline())
    watch_parent(_plan[0])

import matplotlib
import pandas as pd

if __name__ == "__main__":
    matplotlib.use("Agg")

from amr_simulation_output_analysis import worker_lifetime
from amr_simulation_output_analysis.column_selector import get_required_columns
from amr_simulation_output_analysis.config import PlotConfig, STANDALONE_DETAIL_PLOTS
from amr_simulation_output_analysis.plotting import detail_render, grouped_plots
from amr_simulation_output_analysis.run_identity import extract_run_artifact_id

_LOG = logging.getLogger(__name__)
_MAX_WORKERS = 5
_MAX_PNG = 32 * 1024**2
_MAX_HEADER = 64 * 1024
_GIB = 1024**3


def _drawing_plan(frame, config, run_id, size):
    # This context exists only for a retained, verified default CLI read.
    if (detail_render._pending.get() is None or type(config) is not PlotConfig
            or size != (16, 10) or not isinstance(run_id, str) or extract_run_artifact_id(run_id) != run_id
            or not 2048 <= len(frame) <= 65536 or not hasattr(os, "memfd_create")
            or not frame.index.identical(pd.RangeIndex(len(frame))) or not frame.columns.is_unique):
        return ()
    defaults = PlotConfig(output_dir=config.output_dir, simulation_csv=config.simulation_csv,
                          simulation_run_id=config.simulation_run_id)
    for name in STANDALONE_DETAIL_PLOTS:
        setattr(defaults, name, getattr(config, name))
    if config != defaults:
        return ()

    return _groups(_capacity(len(frame), staging=True))


def _groups(workers):
    """Partition figures 2–11 into contiguous, similarly sized groups in file order."""
    if workers < 2:
        return ()
    # A faster Full read can reach plotting before regional validation ends.
    # Keep its reservation intact and fit fewer drawing processes alongside it.
    return tuple(
        tuple(range(2 + i * 10 // workers, 2 + (i + 1) * 10 // workers))
        for i in range(workers)
    )


def _capacity(rows, *, staging=False):
    """Check both cohorts against a fresh sample after deducting the validator."""
    batch = detail_render._pending.get()
    if batch is None or not batch.children:
        return 0
    detail = len(batch.children)
    cpus, memory = detail_render.drawing_budget(rows)
    if cpus < detail or memory < detail * _GIB:
        # Even the earlier cohort no longer fits. Give the main process
        # the normal serial path after reaping its speculative children.
        batch.close()
        return 0
    # At most 2,048 numeric columns, 65,536 rows and 8 bytes per cell.
    # Count the shared file once and allow for its construction, all staged
    # PNGs and checks, plus three GiB of private scratch per interpreter.
    # The first check precedes staging. The Arrow file will reduce the next
    # sample by up to 1 GiB. Do not assign a worker that would lose its slot
    # to this same file before the first launch.
    staging_bytes = _GIB if staging else 0
    remaining = memory - (detail + 3) * _GIB - staging_bytes
    return max(0, min(_MAX_WORKERS, cpus - detail, remaining // (3 * _GIB)))


def _admitted(rows, workers):
    # Never shrink the plan after launching a child. The parent must receive
    # every figure exactly once, or drain the cohort and replay the whole set.
    return _capacity(rows) >= workers


class _ProjectedFrame:
    """Keep every presence test unchanged, even for a missing projection.

    A read of any omitted column raises in pandas and forces serial replay.
    """
    def __init__(self, columns, values):
        self.columns = pd.Index(columns)
        self.index = values.index
        self.loc = values.loc
        self._values = values

    def __getitem__(self, item):
        return self._values[item]

    def __contains__(self, item):
        return item in self.columns

    def __len__(self):
        return len(self.index)


def _share(frame, stream):
    import pyarrow as pa

    # Figures 2–11 need no organism-by-drug matrix. Include the derived
    # proportions used by the clinical panels and preserve Arrow nulls.
    selected = set(get_required_columns(frame.columns, include_calibration=False))
    columns = {}
    for name, dtype in frame.dtypes.items():
        if name not in selected and not name.endswith("_proportion") and not name.startswith("prop_age_"):
            continue
        if isinstance(dtype, pd.ArrowDtype):
            physical = dtype.pyarrow_dtype
            if pa.types.is_integer(physical) or pa.types.is_floating(physical):
                columns[name] = frame[name].array.__arrow_array__()
    if not columns or len(columns) > 2048:
        raise ValueError("Unsupported grouped projection")
    table = pa.table(columns)
    options = pa.ipc.IpcWriteOptions(use_threads=False)
    with pa.OSFile(f"/proc/self/fd/{stream.fileno()}", "wb") as sink:
        with pa.ipc.new_file(sink, table.schema, options=options) as writer:
            writer.write_table(table)


def _start(stack, frame, run_id, size, style, groups):
    data = stack.enter_context(os.fdopen(os.memfd_create("grouped-columns"), "w+b"))
    _share(frame, data)
    jobs = {}
    children = set()
    env = worker_lifetime.worker_environment()
    for numbers in groups:
        output = stack.enter_context(os.fdopen(os.memfd_create("grouped-images"), "w+b"))
        with os.fdopen(os.memfd_create("grouped-plan"), "w+b") as plan:
            request = [os.getpid(), matplotlib.__version__, style, data.fileno(), output.fileno(),
                       frame.columns.tolist(), str(run_id), size, numbers]
            plan.write(json.dumps(request).encode() + b"\n")
            plan.seek(0)
            # Include Arrow staging, this plan and any launches so far.
            if not _admitted(len(frame), len(groups)):
                raise RuntimeError("Grouped drawing budget changed")
            child = subprocess.Popen(
                [sys.executable, "-I", "-B", __file__], env=env,
                stdin=plan, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                pass_fds=(data.fileno(), output.fileno()),
            )
            stack.callback(worker_lifetime.reap, child)
            children.add(child)
        jobs[numbers] = output
    return children, jobs


def _records(jobs):
    if tuple(i for group in jobs for i in group) != tuple(range(2, 12)):
        raise ValueError("Incomplete or reordered grouped drawing plan")
    for numbers, output in jobs.items():
        output.seek(0)
        for number in numbers:
            header = output.readline(_MAX_HEADER)
            if not header.endswith(b"\n"):
                raise ValueError("Missing or oversized grouped image header")
            index, count, message, warnings = json.loads(header)
            if (type(index) is not int or index != number or type(count) is not int or not 0 < count <= _MAX_PNG
                    or not isinstance(message, str) or not isinstance(warnings, str)):
                raise ValueError("Invalid grouped image")
            png = output.read(count)
            if len(png) != count:
                raise ValueError("Truncated grouped image")
            yield number, png, message, warnings
        if output.read(1):
            raise ValueError("Unexpected grouped output")


def _images(jobs, rows):
    def admitted_records():
        for record in _records(jobs):
            # PNG checks reuse the exited renderers’ slots. Their thread
            # pool can start another thread on any submission.
            if not _admitted(rows, len(jobs)):
                raise RuntimeError("Grouped PNG budget changed")
            yield record

    def checked(record):
        detail_render.check_png(record[1])
        return record

    # Only the parent reads the ordered record streams. Decode immutable
    # payloads in parallel and accept the entire set before the first save.
    with ExitStack() as stack:
        pool = detail_render.png_pool(stack, len(jobs))
        tasks = [pool.submit(checked, record) for record in admitted_records()]
        return [task.result() for task in tasks]


def _only(config, number):
    selected = copy(config)
    for index in range(1, 13):
        setattr(selected, f"create_grouped_figure_{index}", index == number)
    return selected


def render_independent_figures(frame, config, run_id, size):
    """Handle the whole request once launched, including any serial recovery."""
    with ExitStack() as stack:
        try:
            groups = _drawing_plan(frame, config, run_id, size)
            if not groups:
                return False
            style = detail_render._style_identity()
            children, jobs = _start(stack, frame, run_id, size, style, groups)
        except Exception:
            _LOG.debug("Using serial grouped drawing", exc_info=True)
            return False

        grouped_plots._draw(frame, _only(config, 1), run_id, size, grouped_plots.plt.savefig)
        attempted = False

        def finish_middle():
            nonlocal attempted
            attempted = True
            images = None
            try:
                worker_lifetime.wait_for_workers(children, "grouped", timeout=120)
                if style == detail_render._style_identity():
                    images = _images(jobs, len(frame))
            except Exception:
                _LOG.debug("Retrying grouped figures 2–11 in the parent", exc_info=True)
            stack.close()  # Reap before drawing again or consulting the raw cache.
            if images is None:
                middle = copy(config)
                middle.create_grouped_figure_1 = middle.create_grouped_figure_12 = False
                grouped_plots._draw(frame, middle, run_id, size, grouped_plots.plt.savefig)
            else:
                _publish(images, config, run_id)
                _LOG.info("Rendered grouped figures 2–11 with %d isolated workers", len(groups))

        try:
            grouped_plots._draw(frame, _only(config, 12), run_id, size, grouped_plots.plt.savefig,
                                before_last=finish_middle, native_reductions=True)
        except Exception:
            # Preserve preceding outputs if a reduction failed. Never replay
            # a parent save or intercept cancellation during either stage.
            if not attempted:
                finish_middle()
            raise
        return True


def _publish(images, config, run_id):
    # No child knows a report directory. Verify the complete set first.
    # Output failures are authoritative and must never trigger another save.
    for number, image, message, warnings in images:
        path = grouped_plots._grouped_figure_path(number, config, run_id)
        path.write_bytes(image)
        if warnings:
            sys.stderr.write(warnings)
        sys.stdout.write(message)


class _Diagnostics(io.StringIO):
    def write(self, text):
        if self.tell() + len(text) > _MAX_HEADER:
            raise ValueError("Excessive grouped diagnostics")
        return super().write(text)


def _render_image(output, frame, number, run_id, size):
    png = detail_render.PngBuffer(_MAX_PNG)
    message, warnings = _Diagnostics(), _Diagnostics()

    def savefig(path, **kwargs):
        grouped_plots.plt.savefig(png, format="png", **kwargs)

    with redirect_stdout(message), redirect_stderr(warnings):
        grouped_plots._draw(frame, _only(PlotConfig(), number), run_id, size, savefig)
    image = png.getbuffer()
    record = [number, len(image), message.getvalue(), warnings.getvalue()]
    header = json.dumps(record).encode() + b"\n"
    if not image or len(header) > _MAX_HEADER:
        raise ValueError("Invalid grouped image or excessive diagnostics")
    output.write(header)
    output.write(image)


def _worker(plan):
    import pyarrow as pa

    _, version, style, fd, result, columns, run_id, size, numbers = plan
    grouped_plots.plt.style.use("seaborn-v0_8")
    if version != matplotlib.__version__ or style != detail_render._style_identity():
        raise ValueError("Inconsistent Matplotlib settings")
    with pa.memory_map(f"/proc/self/fd/{fd}", "r") as mapped, os.fdopen(result, "wb") as output:
        options = pa.ipc.IpcReadOptions(use_threads=False)
        table = pa.ipc.open_file(mapped, options=options).read_all()
        values = table.to_pandas(types_mapper=pd.ArrowDtype, use_threads=False)
        frame = _ProjectedFrame(columns, values)
        for number in numbers:
            _render_image(output, frame, number, run_id, size)


if __name__ == "__main__":
    _worker(_plan)
