"""Read the native regional writer's repeated measurement groups.

The writer emits one infected count and 62 (positive count, resistance
sum) pairs per region and bacterium. Folding those groups into short
records lets the C parser and NumPy validate all observations in parallel.
Only whole inference batches touching the calibration window go through
the original wide projection. Its values, types and summation order are
therefore independent of the validation workers.

Only a verified overlap child supplies a CPU budget. Unknown layouts,
ambiguous values and ordinary worker failures defer to the normal reader,
which owns the historical acceptance rules and error messages.
"""

from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import io
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
import warnings

if __name__ == "__main__" and not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import worker_lifetime
else:
    from . import worker_lifetime
    from .cache_provenance import SourceChangedError, assert_source_unchanged, source_fingerprint

if __name__ == "__main__":
    _plan = json.load(sys.stdin)
    worker_lifetime.watch_parent(_plan[0])

import numpy as np
import pandas as pd


_LOG = logging.getLogger(__name__)
_PROCESS_MIN_BYTES = 128 * 1024**2
_TILE_ROWS = 64
_TILE_BYTES = 8 * 1024**2
_MAX_ROW = 512 * 1024
_IDENTITY = ["schema_version", "time_step", "run_id", "regional_resistance_collected"]


def _group_width(names, regions, layout):
    """The caller checked the complete set. Also prove the physical grouping."""
    width = 1 + 2 * len(layout.drugs)
    infected = {
        f"regional_resistance_{region}_{bacterium}_infected_count"
        for region, _ in regions for bacterium in layout.bacteria
    }
    if (names[:4] != _IDENTITY or len(names) != 4 + width * len(infected)
            or set(names[4::width]) != infected):
        raise ValueError("Unsupported regional header order")
    for index in range(4, len(names), width):
        prefix = names[index].removesuffix("_infected_count")
        positive = names[index + 1:index + width:2]
        sums = names[index + 2:index + width:2]
        if (set(positive) != {f"{prefix}_{drug}_positive_count" for drug in layout.drugs}
                or sums != [name.removesuffix("_positive_count") + "_any_r_sum" for name in positive]):
            raise ValueError("Unsupported regional pair order")
    return width


def _validation_rows(body, raw, ends):
    """Keep one (infected, 0) row and every nontrivial pair in each group."""
    # Each slice starts at the delimiter just before the positive count and
    # ends at the sum's delimiter. With empty fields already excluded, a
    # four-byte span can only contain two one-byte fields and two delimiters.
    left, right = ends[:, :-1:2], ends[:, 2::2]
    zero = (right - left == 4) & (raw[left + 1] == ord("0")) & (raw[right - 1] == ord("0"))
    counts = 1 + right.shape[1] - np.count_nonzero(zero, axis=1)

    # Newlines terminate the pairs. Neither NUL nor ';' can occur in a
    # validated input. Delete only the four bytes of each exact 0,0 pair.
    raw[right] = ord("\n")
    raw[ends[:, 0]] = ord(";")
    deleted = right[zero]
    for _ in range(4):
        raw[deleted] = 0
        deleted -= 1
    return body.translate(None, b"\0").replace(b";", b",0\n"), counts


def _validate_tile(body, width):
    # Every input row already has exactly the expected field count. No other
    # byte may act as a delimiter, quote, sign or whitespace for this parser.
    if not body or body.translate(None, b"0123456789.,\n"):
        raise ValueError("Unsupported regional token")
    # The writer never pads with zeros. A long padded integer may exceed
    # the decimal converter's significant-digit limit even when it fits
    # int64. Keep that spelling on the per-column inference path.
    if body.startswith(b"00") or b",00" in body or b"\n00" in body:
        raise ValueError("Padded regional number")
    raw = np.frombuffer(body, dtype=np.uint8)
    delimiters = np.flatnonzero(raw < ord("."))  # comma and newline only
    if (not len(delimiters) or len(delimiters) % width or delimiters[0] == 0
            or delimiters[-1] != len(body) - 1 or (np.diff(delimiters) < 2).any()):
        raise ValueError("Missing regional observation")
    body, counts = _validation_rows(body, raw, delimiters.reshape(-1, width))
    del delimiters, raw

    # Use the same C decimal converter as the report. In the compact view
    # every accepted count must be exactly representable as a double. Larger
    # integers require the original per-column signed/unsigned inference.
    values = pd.read_csv(
        io.BytesIO(body), header=None, dtype=np.float64, na_filter=False, low_memory=False,
    ).to_numpy(copy=False)
    if (values.shape != (counts.sum(), 2) or not np.isfinite(values).all()
            or values.min() < 0 or values.max() >= 2**53):
        raise ValueError("Regional observations need the general parser")
    # The first row of each group is its infected count. It must be the
    # maximum count in that group, even when all drug pairs were zero.
    limits = np.cumsum(counts) - counts
    observed, sums = values.T
    if (not np.equal(observed, np.floor(observed)).all()
            or (np.maximum.reduceat(observed, limits) > observed[limits]).any()
            or (sums > observed + 1e-9).any()):
        raise ValueError("Regional observations need the general validator")


def _poll_validators(pending):
    """Check for an early failure without waiting for a running validator."""
    for child in tuple(pending):
        status = child.poll()
        if status is None:
            continue
        worker_lifetime.check_cancelled(status)
        fd, count = pending.pop(child)
        if status or os.pread(fd, count + 1, 0) != b"." * count:
            raise ValueError("Incomplete regional validation")


class _WindowStream(io.BytesIO):
    """Check validators between tokenizer reads on the projection CPU."""

    def __init__(self, data, pending):
        super().__init__(data)
        self.pending = pending

    def read(self, size=-1):
        if self.pending:
            _poll_validators(self.pending)
        return super().read(size)

    read1 = read


def _window_batch(fd, header, start, length, first, stop, use_columns, selected, pending=None):
    # pread uses the same open file without disturbing the sequential scan.
    if pending:
        _poll_validators(pending)
    data = os.pread(fd, length, start)
    # Physical rows and commas bound the tokenizer only for simple records.
    # Check the bytes it will see, including on the threaded path.
    if len(data) != length or b"\r" in data or b"\0" in data or b'"' in data:
        raise ValueError("Unsupported regional window")
    with _WindowStream(header + data, pending) as stream:
        chunk = pd.read_csv(stream, usecols=use_columns, low_memory=False)
    if pending:
        _poll_validators(pending)
    if (chunk.shape != (stop - first, len(use_columns))
            or chunk["time_step"].tolist() != list(range(first, stop))):
        raise ValueError("Unexpected regional window")
    return chunk.loc[chunk["time_step"].isin(selected)].copy()


def _observations(line, schema, step, run_id, fields):
    prefix = f"{schema},{step},{run_id},1,".encode("ascii")
    if (not line.startswith(prefix) or not line.endswith(b"\n")
            or line.count(b",") != fields - 1):
        raise ValueError("Unexpected regional row")
    return memoryview(line)[len(prefix):]


def _index_tiles(source, days, batch_rows, selected, fields):
    """Bound a tile by both rows and bytes. Never split an inference batch for pandas."""
    batches = {step // batch_rows for step in selected if 0 <= step < days}
    tiles, windows = [], []
    for first in range(0, days, batch_rows):
        start = offset = source.tell()
        stop = min(days, first + batch_rows)
        begin = first
        project = first // batch_rows in batches
        for step in range(first, stop):
            row = source.readline(_MAX_ROW)
            if not row.endswith(b"\n"):
                raise ValueError("Missing or oversized regional row")
            # The wide parser may start before validation finishes. Keep
            # its tokenizer within the field budget even on a malformed day.
            if project and row.count(b",") != fields - 1:
                raise ValueError("Unexpected regional window width")
            end = source.tell()
            if step + 1 - begin == _TILE_ROWS or end - offset >= _TILE_BYTES or step + 1 == stop:
                tiles.append((offset, end - offset, begin, step + 1))
                begin, offset = step + 1, end
        if project:
            windows.append((start, end - start, first, stop))
    if source.read(1):
        raise ValueError("Extra regional days")
    return tiles, windows


def _validate_range(fd, tile, schema, run_id, fields, width):
    start, length, first, stop = tile
    with io.BytesIO(os.pread(fd, length, start)) as data:
        body = bytearray()
        for step in range(first, stop):
            body.extend(_observations(data.readline(_MAX_ROW), schema, step, run_id, fields))
        if data.tell() != length:
            raise ValueError("Regional tile length changed")
    _validate_tile(body, width)


def _tile_worker(plan):
    _, version, fd, tiles, schema, run_id, fields, width = plan
    if version != pd.__version__:
        raise ValueError("Regional parser version differs")
    warnings.simplefilter("error")
    for tile in tiles:
        _validate_range(fd, tile, schema, run_id, fields, width)
        os.write(1, b".")


def _scan_processes(source, header, schema, layout, fields, width, selected, use_columns,
                    batch_rows, capacity, before):
    """Reserve one CPU for window projection and one per isolated validator."""
    tiles, windows = _index_tiles(source, len(layout.steps), batch_rows, selected, fields)
    # Validators and pandas only pread the same, already open descriptor.
    # Reject a replacement during indexing before starting either task.
    assert_source_unchanged(source.name, before)
    fd = source.fileno()
    env = worker_lifetime.worker_environment()
    with ExitStack() as stack:
        results = {}
        for i in range(min(capacity, len(tiles))):
            jobs = tiles[i::capacity]
            result = stack.enter_context(os.fdopen(os.memfd_create("regional-progress"), "w+b"))
            with os.fdopen(os.memfd_create("regional-tiles"), "w+") as plan:
                json.dump([os.getpid(), pd.__version__, fd, jobs, schema, layout.run_id, fields, width], plan)
                plan.seek(0)
                child = subprocess.Popen(
                    [sys.executable, "-I", "-B", __file__], stdin=plan, stdout=result,
                    pass_fds=(fd,), stderr=subprocess.DEVNULL, env=env,
                )
                stack.callback(worker_lifetime.reap, child)
                results[child] = result.fileno(), len(jobs)

        retained = [_window_batch(fd, header, *batch, use_columns, selected, results) for batch in windows]
        worker_lifetime.wait_for_workers(
            set(results), "regional", timeout=300,
            progress=lambda child: os.fstat(results[child][0]).st_size,
        )
        _poll_validators(results)
        if results:
            raise ValueError("Unfinished regional validation")
        return retained


def _scan(source, header, schema, layout, fields, width, selected, use_columns, batch_rows, pool, capacity):
    """Keep at most one wide parse and one tile per validator in flight."""
    days = len(layout.steps)
    batches = {step // batch_rows for step in selected if 0 <= step < days}
    retained = []
    window = None
    pending = deque()
    for first in range(0, days, batch_rows):
        start = source.tell()
        stop = min(days, first + batch_rows)
        body = bytearray()
        for step in range(first, stop):
            line = source.readline(_MAX_ROW)
            body.extend(_observations(line, schema, step, layout.run_id, fields))
            if ((step - first + 1) % _TILE_ROWS == 0
                    or len(body) >= _TILE_BYTES or step + 1 == stop):
                if len(pending) == capacity:
                    pending.popleft().result()
                pending.append(pool.submit(_validate_tile, body, width))
                body = bytearray()
        if first // batch_rows in batches:
            if window is not None:
                retained.append(window.result())
            window = pool.submit(
                _window_batch, source.fileno(), header, start, source.tell() - start,
                first, stop, use_columns, selected,
            )
    if source.read(1):
        raise ValueError("Extra regional days")
    for check in pending:
        check.result()
    if window is not None:
        retained.append(window.result())
    return retained


def read_window(path, names, schema, regions, layout, selected, use_columns, batch_rows, workers):
    """Return retained frames in file order or None for the general reader."""
    if (workers < 2 or not hasattr(os, "pread") or not len(layout.steps)
            or layout.steps.tolist() != list(range(len(layout.steps)))):
        return None
    before = source_fingerprint(path)
    try:
        width = _group_width(names, regions, layout)
        with path.open("rb", buffering=1024**2) as source:
            stat = os.fstat(source.fileno())
            if (stat.st_dev, stat.st_ino) != (before["st_dev"], before["st_ino"]):
                raise SourceChangedError("Regional source replaced before reading")
            header = source.readline(8 * 1024**2)
            if header != (",".join(names) + "\n").encode("ascii"):
                return None
            args = source, header, schema, layout, len(names), width, selected, use_columns, batch_rows
            if workers >= 3 and stat.st_size >= _PROCESS_MIN_BYTES and hasattr(os, "memfd_create"):
                retained = _scan_processes(*args, workers - 1, before)
            else:
                # Small reads or a single validator do not justify extra interpreters.
                with ThreadPoolExecutor(max_workers=workers - 1) as pool:
                    retained = _scan(*args, pool, workers - 1)
        _LOG.info("Validated %d regional days with %d CPUs", len(layout.steps), workers)
        return retained
    except SourceChangedError:
        raise
    except (OSError, ValueError, OverflowError, RuntimeError, subprocess.SubprocessError):
        _LOG.debug("Using the general regional reader", exc_info=True)
        return None
    finally:
        if not isinstance(sys.exc_info()[1], (KeyboardInterrupt, SystemExit)):
            assert_source_unchanged(path, before)


if __name__ == "__main__":
    _tile_worker(_plan)
