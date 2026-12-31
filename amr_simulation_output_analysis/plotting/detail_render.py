"""Render independent organism charts during grouped plotting on large Linux jobs.

The parent owns the source data, report paths, decoration, status and serial
fallback. Children only see numeric lines, labels and anonymous file handles.
No GUI state, interpreter threads or Python objects cross a fork boundary.
"""

from __future__ import annotations

from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import contextmanager, ExitStack
from contextvars import ContextVar
from hashlib import sha256
import io
from itertools import islice
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
from typing import NamedTuple

if __name__ == "__main__" and not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from worker_lifetime import watch_parent

    _worker_plan = json.loads(sys.stdin.buffer.readline())
    watch_parent(_worker_plan[0])

import matplotlib
import numpy as np

if __name__ == "__main__":
    matplotlib.use("Agg")

from amr_simulation_output_analysis import cache_provenance, wide_csv, worker_lifetime
from amr_simulation_output_analysis.config import PlotConfig


_LOG = logging.getLogger(__name__)
_pending = ContextVar("pending_detail_images", default=None)
_GIB = 1024**3
_MAX_IMAGES = 128
_MAX_PNG = 16 * 1024**2
_JOIN_TIMEOUT = 120


class PngBuffer(io.BytesIO):
    """Limit the encoder's output before it reaches a shared file."""

    def __init__(self, limit):
        super().__init__()
        self.limit = limit

    def write(self, data):
        if self.tell() + memoryview(data).nbytes > self.limit:
            raise ValueError("PNG exceeds worker budget")
        return super().write(data)


def check_png(png):
    """Check chunk integrity and decode the pixels before publication."""
    from PIL import Image

    # Pillow can decode the final pixels even if the IEND checksum was lost.
    if not png.endswith(b"\x00\x00\x00\x00IEND\xaeB\x60\x82"):
        raise ValueError("Missing PNG end marker")
    with Image.open(io.BytesIO(png), formats=["PNG"]) as image:
        # Limit decoded RGBA data to 128 MiB, even for highly compressed input.
        if image.width * image.height > 32 * 1024**2:
            raise ValueError("Oversized worker image")
        image.verify()
    # verify() consumes the stream and checks CRCs without inflating IDAT.
    with Image.open(io.BytesIO(png), formats=["PNG"]) as image:
        image.load()


def check_chart(path):
    """Verify a completed worker image before it leaves private staging."""
    if path.is_symlink() or not path.is_file() or not 0 < path.stat().st_size <= _MAX_PNG:
        raise ValueError("Missing or invalid chart file")
    check_png(path.read_bytes())


def png_pool(resources, workers):
    """Reuse the CPU and scratch allowances of already exited renderers."""
    pool = cache_provenance.CheckedPool(ThreadPoolExecutor(workers, thread_name_prefix="png-check"))
    # Join before the stack closes any anonymous files, including on interrupt
    # or partial submission. Only the parent may publish the checked bytes.
    resources.callback(pool.shutdown, cancel_futures=True)
    return pool


def _read_image(output):
    with output:
        if not 0 < os.fstat(output.fileno()).st_size <= _MAX_PNG:
            raise ValueError("Invalid detail image length")
        output.seek(0)
        png = output.read()
    # Release the shared copy before decoding. Each active check needs at
    # most one extra 16 MiB payload and 128 MiB of pixels in its worker slot.
    check_png(png)
    return png


def _style_identity():
    # In-process callers can override defaults or install a different style.
    # Compare the effective settings in both interpreters and again at save.
    return sha256(repr(sorted(matplotlib.rcParams.items())).encode()).hexdigest()


class Chart(NamedTuple):
    kind: str
    name: str
    settings: dict
    lines: tuple

    def key(self):
        # Match the actual renderer inputs again at publication. This also
        # covers selection, ordering, smoothing and any modified frame values.
        key = sha256(json.dumps([self.kind, self.name, self.settings], allow_nan=False).encode())
        for line in self.lines:
            values = np.ascontiguousarray(line)
            if values.ndim != 1 or values.dtype.kind not in "iuf" or values.dtype.itemsize > 8:
                raise ValueError("Unsupported chart series")
            key.update(f"{values.dtype.str}:{values.size}:".encode())
            key.update(values)
        return key.digest()


def publish(chart, path):
    """Publish only matching, complete PNGs at the ordinary save point."""
    batch = _pending.get()
    if batch is None:
        return False
    image = batch.take(chart)
    if image is None:
        return False
    # Output errors must reach the caller's normal workflow failure handler.
    path.write_bytes(image)
    return True


def _reserve(rows, regional_bytes):
    from ..data_loader import retained_batch_bytes

    # The observed whole drawing stage peaked just above 12 GiB at 35,040
    # days. Round up to 16 GiB for the parent. Scale beyond that for a
    # selection, consolidation and reorder plus 4 GiB of drawing scratch.
    parent = max(16 * _GIB, 4 * _GIB + 3 * retained_batch_bytes())
    # Keep the original combined floor. Charge the active regional plan
    # only once, in spendable bytes, before adding anonymous PNGs and lines.
    return max(24 * _GIB, parent + regional_bytes) + _MAX_IMAGES * (_MAX_PNG + rows * 7 * 8)


def drawing_budget(rows):
    """Remaining slots and bytes for the two drawing pools together."""
    from ..regional_overlap import active_reservation

    regional_cpus, regional_bytes = active_reservation()
    cpus = wide_csv.available_cpus()
    if cpus < 4:
        return 0, 0
    spendable = (wide_csv.available_memory() or 0) * 3 // 4
    return cpus - 1 - regional_cpus, spendable - _reserve(rows, regional_bytes)


def _worker_count(rows):
    if not hasattr(os, "memfd_create") or not 2048 <= rows <= 65536:
        return 0
    cpus, headroom = drawing_budget(rows)
    workers = min(worker_lifetime.MAX_DETAIL_WORKERS, cpus, headroom // _GIB)
    return workers if workers >= 2 else 0


class _Batch:
    def __init__(self, rows=0):
        self.rows = rows
        self.resources = ExitStack()
        self.children = set()
        self.outputs = {}
        self.decoders = None
        self.slots = 0
        self.style = None

    def close(self):
        try:
            self.resources.close()
        finally:
            self.outputs.clear()
            self.children.clear()
            self.decoders = None

    def start(self, charts, workers):
        with matplotlib.style.context("seaborn-v0_8"):
            self.style = _style_identity()
        jobs = [[] for _ in range(workers)]
        for i, chart in enumerate(charts):
            if chart.settings.get("dpi") != PlotConfig.dpi:
                raise ValueError("Detail workers require the default DPI")
            if i >= _MAX_IMAGES:
                raise ValueError("Too many detail figures")
            key = chart.key()
            output = self.resources.enter_context(os.fdopen(os.memfd_create("detail-png"), "w+b"))
            self.outputs[key] = output
            jobs[i % workers].append((chart, output.fileno()))

        env = worker_lifetime.worker_environment()
        for group in jobs:
            if not group:
                continue
            with os.fdopen(os.memfd_create("detail-lines"), "w+b") as plan:
                descriptions = [(chart.kind, chart.name, chart.settings, len(chart.lines), fd)
                                for chart, fd in group]
                header = [os.getpid(), matplotlib.__version__, self.style, descriptions]
                plan.write(json.dumps(header, allow_nan=False).encode() + b"\n")
                for chart, _ in group:
                    for line in chart.lines:
                        np.save(plan, np.asarray(line), allow_pickle=False)
                plan.seek(0)
                # Chart preparation and each preceding launch can take time.
                # Check the whole cohort after writing this child’s plan.
                if _worker_count(self.rows) < workers:
                    raise RuntimeError("Detail drawing budget changed")
                child = subprocess.Popen(
                    [sys.executable, "-I", "-B", __file__], stdin=plan, env=env,
                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                    pass_fds=tuple(fd for _, fd in group),
                )
                self.resources.callback(worker_lifetime.reap, child)
                self.children.add(child)

    def _join(self):
        workers = len(self.children)
        worker_lifetime.wait_for_workers(self.children, "detail", timeout=_JOIN_TIMEOUT)
        _LOG.info("Prepared %d detail PNGs during grouped plotting", len(self.outputs))
        if workers > 1:
            self.decoders = png_pool(self.resources, workers)
            self.slots = workers

    def take(self, chart):
        if not self.outputs:
            return None
        try:
            if self.children:
                self._join()
            if self.style != _style_identity():
                self.close()
                return None
            if self.decoders is not None:
                # Bound outstanding payloads and failed decoder tracebacks
                # even if a handler omits a chart or changes its inputs.
                for key, item in islice(self.outputs.items(), self.slots):
                    if not isinstance(item, Future):
                        # A thread starts lazily on submission. If its pool
                        # no longer fits, drain outstanding checks and read
                        # the remaining PNGs synchronously at publication.
                        if _worker_count(self.rows) < self.slots:
                            self.decoders.shutdown()
                            self.decoders = None
                            break
                        self.outputs[key] = self.decoders.submit(_read_image, item)
            output = self.outputs.pop(chart.key(), None)
            if output is None:
                return None
            return output.result() if isinstance(output, Future) else _read_image(output)
        except Exception:
            self.close()
            _LOG.debug("Retrying detail drawing in the parent", exc_info=True)
            return None


@contextmanager
def overlap(charts, rows):
    """Abandon speculative work on failure or early exit. Never retry cancellation."""
    batch = _Batch(rows)
    try:
        workers = _worker_count(rows)
        if workers:
            try:
                batch.start(charts, workers)
            except Exception:
                batch.close()
                _LOG.debug("Detail preview unavailable", exc_info=True)
        token = _pending.set(batch if batch.outputs else None)
        try:
            yield
        finally:
            _pending.reset(token)
    finally:
        batch.close()


def _worker(worker_plan):
    _, version, style, jobs = worker_plan
    if version != matplotlib.__version__:
        raise ValueError("Inconsistent Matplotlib version")
    from amr_simulation_output_analysis.plotting import detail_plots

    # Mirror the style applied to subsequent charts by grouped rendering.
    detail_plots.plt.style.use("seaborn-v0_8")
    if _style_identity() != style:
        raise ValueError("Inconsistent Matplotlib style")
    for kind, name, settings, count, fd in jobs:
        lines = tuple(np.load(sys.stdin.buffer, allow_pickle=False) for _ in range(count))
        with os.fdopen(fd, "wb") as output, PngBuffer(_MAX_PNG) as png:
            detail_plots._draw_chart(Chart(kind, name, settings, lines), png)
            output.write(png.getbuffer())


if __name__ == "__main__":
    _worker(_worker_plan)
