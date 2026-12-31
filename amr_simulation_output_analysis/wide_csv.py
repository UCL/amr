"""Bounded pandas reads of large, simple wide CSVs, with a serial fallback.

Workers inherit a read-only handle to the indexed file. For the Full load they
first copy out the selected fields, so pandas does not tokenize the others.
Each worker writes only to one anonymous result file per batch. The CLI, caches
and plotting libraries are never imported by a worker. The parent maps those
files read-only and copies every numeric cell once into consolidated arrays, in
file order. Unsupported layouts use the caller's CSV reader.
"""

from __future__ import annotations

from collections.abc import Callable
from contextlib import ExitStack
from contextvars import ContextVar
from functools import partial
import io
import json
import logging
import mmap
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
from typing import NamedTuple
import warnings

if __name__ == "__main__" and not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
if __package__:
    from . import cache_provenance, worker_lifetime
else:
    import cache_provenance
    import worker_lifetime


def _limit_address_space(limit):
    """Bound one isolated parser before loading the numerical libraries."""
    import resource

    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    # Respect both limits inherited from the job. This worker only ever
    # parses CSVs, so it can permanently drop its own hard limit too.
    ceiling = min(value for value in (soft, hard, limit) if value != resource.RLIM_INFINITY)
    resource.setrlimit(resource.RLIMIT_AS, (ceiling, ceiling))


if __name__ == "__main__":
    _plan = json.load(sys.stdin)
    worker_lifetime.watch_parent(_plan[0])
    if _plan[-1] is not None:
        _limit_address_space(_plan[-1])

import numpy as np
from numpy.lib import format as npy_format
import pandas as pd


# Keep the Full reader's inference boundaries, including the last short batch.
BATCH_ROWS = 2048


class ReadReservation(NamedTuple):
    """Gross CPU and memory allowances withheld from the Full reader."""
    cpus: int
    memory: int
    discard: Callable[[], None]


# Secondary projections stay serial while the original scan owns resources.
serial_reload = ContextVar("serial_csv_reload", default=None)
# A coordinated CLI may use the physical row index to schedule independent
# reporting. The callback must reserve its CPUs and memory before we launch.
full_read_budget = ContextVar("full_read_budget", default=None)
_MIB = 1024 ** 2
_MIN_BYTES = 128 * _MIB
# Linux address-space ceiling for each bounded Full parser, including its
# libraries, tokenizer and conversion scratch across 2048-row batches. For
# a 35,040-day projection (~16,700 of ~64,900 columns), nine such readers
# reserve 31.5 GiB before result files. A lower cap admits more readers
# but risks replaying the entire read after one parser exceeds its limit.
_PARSER_LIMIT = 3584 * _MIB
_WORKER_IDLE_TIMEOUT = 300
_NUMERIC = ("int64", "float64")
# Assembled numeric arrays. The Full loader may ask for float32 storage.
_TARGETS = (np.int64, np.float64, np.float32)
_FLOAT32 = 2
# numpy releases the GIL while copying. More threads only add bandwidth contention.
_MAX_COPY_THREADS = 8
# Project whole rows in blocks of about this size. Larger ones spread the cost
# of the numpy calls further, smaller ones keep their arrays in the CPU caches.
_PROJECT_BYTES = 256 * 1024
# A changed or unusually long record must not grow the temporary index
# without bound. The full-width parser already handles such records.
_PROJECT_BLOCK_LIMIT = 1024 * 1024
_NEWLINE, _COMMA, _SPACE = b"\n, "
_LOG = logging.getLogger(__name__)


available_cpus = cache_provenance.available_cpus


def available_memory() -> int | None:
    """Current headroom in bytes, including ancestor usage and throttling."""
    try:
        info = Path("/proc/meminfo").read_text()
        available = int(info.split("MemAvailable:", 1)[1].split()[0]) * 1024
        for group in cache_provenance.active_cgroups():
            for name in ("memory.max", "memory.high"):
                path = group / name
                if path.exists():
                    limit = path.read_text().strip()
                    if limit != "max":
                        used = int((group / "memory.current").read_text())
                        available = min(available, int(limit) - used)
        return max(available, 0)
    except (OSError, ValueError, IndexError):
        return None


class _Batch(NamedTuple):
    start: int
    length: int
    rows: int
    text_columns: int
    text_limit: int


def _worker_count(cpus, memory, batches, width, selected, mode, *, verified_full=False,
                  worker_limit=None):
    if not memory or cpus < 2 or len(batches) < 2:
        return 0
    # All result files can coexist. Include their payloads, headers and page
    # rounding, plus retained frames, rebuilding and final concatenation.
    # Budget string objects and their contents separately from array slots.
    files = frames = scratch = 0
    for batch in batches:
        cells = batch.rows * selected
        files += 8192 + 32 * selected + 8 * cells + batch.text_limit
        frames += (1024 * selected + 8 * cells + batch.text_limit
                   + 96 * batch.rows * batch.text_columns)
        # The tokenizer sees even unselected fields if _project declines a
        # batch. Malformed data can produce strings in *every* selected cell
        # before we reject it.
        scratch = max(scratch, 16 * width * batch.rows + 4 * batch.length + 128 * cells)
    headroom = memory * 3 // 4 - files - 3 * frames
    if worker_limit is not None:
        # Result files can coexist with either phase. _parallel joins every
        # child before loading its first result or allocating target arrays.
        # Retain the original parent allowance for assembly independently.
        # Avoid likely retries on unusually large records. This is only a
        # prefilter. The kernel enforces the actual ceiling in each worker.
        if (not verified_full or headroom < 0 or not _should_project(mode, width, selected)
                or any(2 * batch.length + 8 * batch.rows * selected > worker_limit // 2
                       for batch in batches)):
            return 0
        return min(cpus - 1, (len(batches) + 1) // 2,
                   (memory * 3 // 4 - files) // worker_limit)
    per_worker = 256 * _MIB + scratch
    limit = max(0, min(cpus, len(batches), headroom // per_worker))
    if mode != "batched":
        return limit

    # Spend extra slots only if every large batch can start at once. One
    # short tail can follow the first batch in the usual round-robin plan.
    # Leave the parent a CPU after regional reservations and keep the
    # existing two-batch policy for jobs with 96 GiB or less available.
    if (verified_full and len(batches) > 2 and memory > 96 * 1024**3
            and _should_project(mode, width, selected)
            and all(batch.length >= _MIN_BYTES for batch in batches[:-1])):
        readers = min(limit, cpus - 1)
        if readers == len(batches) or (
            readers == len(batches) - 1 and batches[-1].rows <= BATCH_ROWS // 4
        ):
            return readers
    return min(limit, max(2, (len(batches) + 1) // 2))


def reader_plan(cpus, memory, batches, width, selected, mode, *, verified_full):
    """Choose one feasible pool. A bounded pool need not fit unbounded scratch."""
    args = (cpus, memory, batches, width, selected, mode)
    workers = _worker_count(*args, verified_full=verified_full)
    if verified_full and sys.platform == "linux":
        bounded = _worker_count(*args, verified_full=True, worker_limit=_PARSER_LIMIT)
        if bounded > workers:
            return bounded, _PARSER_LIMIT
    return workers, None


def _records(source, lengths):
    """The first row in each batch still determines its text allowance."""
    if lengths is None:
        while row := source.readline(8 * _MIB):
            if not row.endswith(b"\n"):
                raise ValueError("Unterminated or oversized record")
            yield len(row), row
        return

    from .cache_provenance import SourceChangedError

    start = source.tell()
    if start != lengths[0]:
        raise SourceChangedError("Full CSV header length changed after verification")
    for i, length in enumerate(lengths[1:]):
        row = None
        if i % BATCH_ROWS == 0:
            source.seek(start)
            row = source.readline(length)
            if len(row) != length or not row.endswith(b"\n"):
                raise SourceChangedError("Full CSV record length changed after verification")
        yield length, row
        start += length


def _index(source, usecols, mode, *, size=None, lengths=None):
    # A bounded scan also tolerates truncation without mapping a changing file.
    header = source.readline(8 * _MIB)
    if header.count(b",") >= 131072 or not re.fullmatch(rb"[A-Za-z0-9_.,-]+\n", header):
        raise ValueError("Non-native header")
    names = header[:-1].decode("ascii").split(",")
    wanted = set(usecols)
    positions = [i for i, name in enumerate(names) if name in wanted]
    # At this width the C low-memory parser's power-of-two blocks divide
    # BATCH_ROWS. Never split a larger inference block across workers.
    if (len(names) < 512 or not all(names) or len(set(names)) != len(names)
            or not positions or len(positions) != len(usecols) or len(positions) != len(wanted)):
        raise ValueError("Unsupported header or projection")
    batches = []
    start = len(header)
    length = count = 0
    for row_size, row in _records(source, lengths):
        # Even an all-empty row needs one delimiter per field and a newline.
        # Guard the scan against sparse malformed data and a growing input.
        if row_size < len(names) or (size is not None and start + length + row_size > size):
            raise ValueError("Impossible record width or growing input")
        if not count:
            # Every accepted vector contains a semicolon in every row. Use
            # the first row to allocate a text allowance, never as a promise
            # about later rows. The writer enforces it before emitting data.
            if row.count(b",") != len(names) - 1:
                raise ValueError("Inconsistent record width")
            fields = row[:-1].split(b",")
            text = [fields[i] for i in positions if mode == "literal" or b";" in fields[i]]
            text_columns = len(text)
            allowance = sum(max(64, 4 * len(value)) for value in text)
            del fields, text
        length += row_size
        count += 1
        if length > 1024 * _MIB:
            raise ValueError("Oversized batch")
        if count == BATCH_ROWS:
            batches.append(_Batch(start, length, count, text_columns, min(length, allowance * count)))
            start += length
            length = count = 0
    if count:
        batches.append(_Batch(start, length, count, text_columns, min(length, allowance * count)))
    return names, positions, batches


def vector_columns(frame):
    """Recognize only the Full reader's numeric and semicolon-vector types."""
    vectors = frame.select_dtypes(exclude=list(_NUMERIC))
    for _, series in vectors.items():
        if (not pd.api.types.is_string_dtype(series)
                or not series.str.contains(";", regex=False, na=False).all()):
            return None
    return vectors.columns


def _should_project(mode, width, selected):
    """Whether dropping fields can spare pandas at least half of its tokens.

    The other modes parse in low-memory blocks, whose length pandas derives
    from the width it sees. They must keep the original width.
    """
    return mode == "batched" and 2 * selected <= width


def _project(raw, width, positions):
    """A stream of only the selected fields, or None to parse every field.

    Each run of adjacent fields is copied with its delimiters. pandas gets the
    same tokens for a column, in the same order, and still converts and infers
    them itself. The caller has ruled out quotes, carriage returns and NULs.
    """
    selected = np.zeros(width, dtype=bool)
    selected[positions] = True
    if np.flatnonzero(selected).tolist() != positions:
        return None
    # The first column of each run, alternating with the first one after it.
    bounds = np.flatnonzero(np.diff(selected, prepend=False, append=False))
    runs = len(bounds) // 2
    source = np.frombuffer(raw, dtype=np.uint8)
    projected = io.BytesIO()
    start = 0
    while start < len(raw):
        last = raw.find(b"\n", min(start + _PROJECT_BYTES, len(raw)) - 1,
                        start + _PROJECT_BLOCK_LIMIT)
        if last < 0:
            return None
        end = last + 1
        block = source[start:end]
        start = end
        newlines = block == _NEWLINE
        marks = np.empty(len(block) + 1, dtype=bool)
        marks[0] = True
        np.logical_or(newlines, block == _COMMA, out=marks[1:])
        # The offset of every field, then of the end of the block.
        edges = np.flatnonzero(marks)
        rows = np.count_nonzero(newlines)
        # A newline must end each row's last field, and occur nowhere else.
        if len(edges) != rows * width + 1 or not newlines[edges[width::width] - 1].all():
            return None
        cuts = edges[np.arange(rows)[:, None] * width + bounds]
        # Long runs are already contiguous in the input. Copy their bytes
        # directly and avoid two machine-word offsets per retained byte.
        if runs * 32 <= len(positions):
            if (block[cuts[:, 0]] <= _SPACE).any():
                return None
            view = memoryview(block)
            for row in cuts.tolist():
                for i in range(0, len(row) - 2, 2):
                    projected.write(view[row[i]:row[i + 1]])
                projected.write(view[row[-2]:row[-1] - 1])
                projected.write(b"\n")
            continue
        stops = cuts[:, 1::2].ravel()
        sizes = stops - cuts[:, ::2].ravel()
        written = np.cumsum(sizes)
        # Every byte of a run moves back by the same distance.
        index = np.repeat(stops - written, sizes)
        index += np.arange(len(index))
        kept = block[index]
        kept[written[runs - 1::runs] - 1] = _NEWLINE
        # pandas skips an empty line and handles leading blanks separately.
        # Leave any row which might now start like that to the original parse.
        if (kept[(written - sizes)[::runs]] <= _SPACE).any():
            return None
        projected.write(kept)
    projected.seek(0)
    return projected


def _parse(source_fd, batch, width, positions, mode, *, require_projection=False):
    start, length, count = batch.start, batch.length, batch.rows
    raw = os.pread(source_fd, length, start)
    if (len(raw) != length or not raw.endswith(b"\n") or not raw.isascii() or b'"' in raw
            or b"\r" in raw or b"\0" in raw):
        raise ValueError("Not simple ASCII records")
    stream = _project(raw, width, positions) if _should_project(mode, width, len(positions)) else None
    if stream is not None:
        # All rows had the right width. Free them before pandas adds its tokens.
        del raw
        columns = dict(names=positions)
    else:
        # A leading blank, for example, can require pandas to tokenize
        # every field. Leave that higher peak to the original reader pool.
        if require_projection:
            raise ValueError("Cannot restrict parser to selected fields")
        stream = io.BytesIO(raw)
        if any(line.count(b",") != width - 1 for line in stream):
            raise ValueError("Inconsistent record width")
        stream.seek(0)
        columns = dict(usecols=positions)
    options = {
        "batched": dict(low_memory=False),
        "inferred": {},
        "literal": dict(dtype=str, na_filter=False),
    }[mode]
    frame = pd.read_csv(stream, header=None, engine="c", **columns, **options)
    if (not frame.index.identical(pd.RangeIndex(count))
            or frame.columns.tolist() != positions):
        raise ValueError("Unexpected row or column order")
    if mode == "literal":
        if not all(pd.api.types.is_string_dtype(d) for d in frame.dtypes) or frame.isna().any().any():
            raise ValueError("Lossy literal conversion")
    elif vector_columns(frame) is None:
        raise ValueError("Requires whole-file type inference")
    return frame


def _write_batch(output, frame, batch):
    # Only column metadata goes through JSON. Native ASCII cells have no
    # newlines, so even literal backslashes and control bytes need no escaping.
    numbers = [frame.select_dtypes(include=[kind]) for kind in _NUMERIC]
    strings = frame.select_dtypes(exclude=list(_NUMERIC))
    if len(strings.columns) != batch.text_columns:
        raise ValueError("Unexpected text columns")
    layout = [block.columns.tolist() for block in numbers]
    texts = []
    remaining = batch.text_limit
    for i, column in strings.items():
        values = column.tolist()
        remaining -= sum(map(len, values)) + len(values) - 1
        if remaining < 0:
            raise ValueError("Text batch exceeds memory budget")
        texts.append((int(i), "\n".join(values).encode("ascii")))
    header = json.dumps([layout, [(i, len(data)) for i, data in texts]]).encode("ascii")
    # np.save pads its own header to 64 bytes. Pad ours too, so a mapped
    # result exposes aligned arrays to numpy's fast conversion loops.
    output.write(header + b" " * (-(len(header) + 1) % 64) + b"\n")
    for block in numbers:
        if len(block.columns):
            np.save(output, block.to_numpy(copy=False).T, allow_pickle=False)
    for _, data in texts:
        output.write(data)


class _Result(NamedTuple):
    """One validated worker result. Numeric arrays can view its mapping."""

    numbers: tuple
    text: pd.DataFrame | None


def _numeric_block(source, kind, shape):
    if isinstance(source, mmap.mmap):
        # Parse the header np.load would read, then view the payload in place.
        version = npy_format.read_magic(source)
        if version not in ((1, 0), (2, 0)):
            raise ValueError("Invalid numeric batch")
        read_header = npy_format.read_array_header_1_0 if version == (1, 0) else npy_format.read_array_header_2_0
        found, fortran_order, dtype = read_header(source)
        if dtype != kind or tuple(found) != shape:
            raise ValueError("Invalid numeric batch")
        offset = source.tell()
        values = np.frombuffer(source, dtype=dtype, count=shape[0] * shape[1], offset=offset)
        source.seek(offset + values.nbytes)
        values = values.reshape(shape[::-1]).T if fortran_order else values.reshape(shape)
    else:
        values = np.load(source, allow_pickle=False)
    if values.dtype != kind or values.shape != shape:
        raise ValueError("Invalid numeric batch")
    return values


def _load_batch(source, batch, positions):
    rows = batch.rows
    layout, texts = json.loads(source.readline())
    numbers = tuple(
        (kind, columns, _numeric_block(source, kind, (len(columns), rows)))
        for kind, columns in zip(_NUMERIC, layout, strict=True) if columns
    )
    text = None
    if texts:
        columns = {}
        for i, size in texts:
            data = source.read(size)
            if len(data) != size:
                raise ValueError("Truncated text batch")
            columns[i] = data.decode("ascii").split("\n")
        text = pd.DataFrame(columns, dtype=str)
    found = [column for _, columns, _ in numbers for column in columns]
    found += [] if text is None else text.columns.tolist()
    if (text is not None and len(text) != rows) or len(found) != len(positions) or set(found) != set(positions):
        raise ValueError("Incomplete result")
    return _Result(numbers, text)


def _read_batch(source, batch, positions):
    """One batch as the DataFrame its worker parsed."""
    result = _load_batch(source, batch, positions)
    parts = [pd.DataFrame(values.T, columns=columns, copy=False) for _, columns, values in result.numbers]
    if result.text is not None:
        parts.append(result.text)
    return pd.concat(parts, axis=1).loc[:, positions]


def _span(indices):
    """Consecutive indices as a slice, so numpy copies without a gather."""
    if len(indices) == 1 or (len(indices) and (np.diff(indices) == 1).all()):
        return slice(int(indices[0]), int(indices[0]) + len(indices))
    return indices


def _copy_batch(result, local, start, rows, target, slots, arrays):
    for (kind, _, values), found in zip(result.numbers, local, strict=True):
        codes = target[found]
        for code in np.unique(codes):
            mine = np.flatnonzero(codes == code)
            chunk = values[_span(mine)]
            if kind == "int64" and code == _FLOAT32:
                # Concatenation upcasts to float64 first. Never round twice differently.
                chunk = chunk.astype(np.float64)
            arrays[code][_span(slots[found[mine]]), start:start + rows] = chunk


def _run(tasks, threads, admitted=None):
    """Run independent copies. Each writes its own rows and can safely be repeated, but never concurrently."""
    if threads < 2 or len(tasks) < 2:
        for task in tasks:
            task()
        return
    from concurrent.futures import ThreadPoolExecutor

    futures = []
    pool = cache_provenance.CheckedPool(ThreadPoolExecutor(threads, thread_name_prefix="csv-copy"))
    try:
        for i, task in enumerate(tasks):
            try:
                if admitted is not None and not admitted(threads):
                    raise RuntimeError("CSV copy budget changed")
                futures.append(pool.submit(task))
            except RuntimeError as error:
                if pool.worker_failed(error):
                    raise
                # Budget loss stops new submissions. A failed thread launch
                # may already have queued this copy for an older thread.
                # Drain the pool before the parent writes any of these rows.
                pool.shutdown()
                for future in futures:
                    future.result()
                # The last copy may or may not have run. It is safe to repeat.
                for remaining in tasks[i:]:
                    remaining()
                break
        for future in futures:
            future.result()
    finally:
        try:
            # Never start queued copies after a failure or an interrupt, and
            # let no running copy outlive this call.
            pool.shutdown(cancel_futures=True)
        finally:
            # A failed future refers to its exception, whose traceback refers
            # to this frame. That cycle would keep every mapping and
            # consolidated array through a serial retry, until some later
            # collection. Break it even if the wait itself is interrupted.
            futures.clear()
            future = None


def _assemble(results, batches, positions, mode, downcast, threads, admitted=None):
    """Equal to concatenating every batch frame, with each value copied once.

    As in pandas, a column read as int64 in one batch and float64 in another
    is float64. ``downcast`` marks positions whose float64 result the Full
    loader stores as float32. Those values still pass through float64 first.
    """
    width = len(positions)
    index = {position: i for i, position in enumerate(positions)}
    first = None
    floats = np.zeros(width, dtype=bool)
    local = []
    for result in results:
        kinds = np.full(width, -1, dtype=np.int8)  # Text
        found = []
        for kind, columns, _ in result.numbers:
            found.append(np.fromiter(map(index.__getitem__, columns), dtype=np.intp, count=len(columns)))
            kinds[found[-1]] = _NUMERIC.index(kind)
        local.append(found)
        if first is None:
            first = kinds
        elif mode == "batched":
            if not np.array_equal(kinds < 0, first < 0):
                raise ValueError("Inconsistent vector columns")
        elif not np.array_equal(kinds, first):
            raise ValueError("Mixed batch types")
        floats |= kinds == 1

    target = floats.astype(np.int8)
    if downcast is not None:
        target[floats & np.asarray(downcast, dtype=bool)] = _FLOAT32
    target[first < 0] = -1
    slots = np.zeros(width, dtype=np.intp)
    total = sum(batch.rows for batch in batches)
    arrays = []
    for code, dtype in enumerate(_TARGETS):
        members = np.flatnonzero(target == code)
        slots[members] = np.arange(len(members))
        arrays.append(np.empty((len(members), total), dtype=dtype))
    tasks = []
    start = 0
    for result, found, batch in zip(results, local, batches, strict=True):
        tasks.append(partial(_copy_batch, result, found, start, batch.rows, target, slots, arrays))
        start += batch.rows
    _run(tasks, threads, admitted)

    parts = [
        pd.DataFrame(values.T, columns=[positions[i] for i in np.flatnonzero(target == code)], copy=False)
        for code, values in enumerate(arrays) if len(values)
    ]
    if (target < 0).any():
        parts.append(pd.concat([result.text for result in results], ignore_index=True))
    frame = parts[0] if len(parts) == 1 else pd.concat(parts, axis=1)
    # Each part keeps file order, so pandas reorders whole blocks as views.
    return frame if frame.columns.tolist() == positions else frame.loc[:, positions]


def _worker():
    _, source_fd, jobs, width, positions, mode, version, worker_limit = _plan
    if version != pd.__version__:
        raise ValueError("Parser version differs")
    warnings.simplefilter("error")
    for fd, entry in jobs:
        batch = _Batch(*entry)
        with os.fdopen(fd, "wb") as output:
            _write_batch(output, _parse(
                source_fd, batch, width, positions, mode, require_projection=worker_limit is not None,
            ), batch)


class _CappedWorkerError(ValueError):
    """A bounded parser exited unsuccessfully before any result was loaded."""


def _parallel(source, batches, width, positions, mode, workers, downcast=None, verified_full=False,
              worker_limit=None):
    reservation = serial_reload.get()

    def admitted(count):
        # Deduct the original reservation from each fresh gross sample.
        # Check the whole planned pool before a process or thread can start.
        cpus, memory = available_cpus(), available_memory() or 0
        if reservation is not None:
            cpus -= reservation.cpus
            memory -= reservation.memory
        return _worker_count(
            cpus, memory, batches, width, len(positions), mode, verified_full=verified_full,
            worker_limit=worker_limit,
        ) >= count

    env = worker_lifetime.worker_environment()
    with ExitStack() as stack:
        pending = set()
        assignments = {}
        outputs = [stack.enter_context(os.fdopen(os.memfd_create("csv-result"), "w+b"))
                   for _ in batches]
        for i in range(workers):
            jobs = [(outputs[j].fileno(), batches[j]) for j in range(i, len(batches), workers)]
            with os.fdopen(os.memfd_create("csv-plan"), "w+") as plan:
                json.dump([os.getpid(), source.fileno(), jobs, width,
                           positions, mode, pd.__version__, worker_limit], plan)
                plan.seek(0)
                if not admitted(workers):
                    if worker_limit is not None:
                        raise _CappedWorkerError("Bounded CSV reader budget changed")
                    raise ValueError("CSV reader budget changed")
                child = subprocess.Popen(
                    [sys.executable, "-I", "-B", __file__], stdin=plan, stdout=subprocess.DEVNULL,
                    pass_fds=(source.fileno(), *(fd for fd, _ in jobs)),
                    stderr=subprocess.DEVNULL, env=env,
                )
                stack.callback(worker_lifetime.reap, child)
                pending.add(child)
                assignments[child] = jobs

        # Workers append to private result files. Allow any number of batches
        # without letting a busy sibling hide a stalled parser.
        def written(child):
            return sum(os.fstat(fd).st_size for fd, _ in assignments[child])

        # Stop all siblings on the first failure, including partial startup.
        try:
            worker_lifetime.wait_for_workers(
                pending, "CSV", timeout=_WORKER_IDLE_TIMEOUT, progress=written,
            )
        except ValueError as error:
            if worker_limit is None:
                raise
            raise _CappedWorkerError(str(error)) from error

        # Rebuilding and concatenating batch frames moved every value twice.
        # A mapping keeps each result until its arrays are released below.
        results = []
        for batch, output in zip(batches, outputs, strict=True):
            mapped = mmap.mmap(output.fileno(), 0, access=mmap.ACCESS_READ)
            output.close()
            results.append(_load_batch(mapped, batch, positions))
        threads = min(workers, len(batches), _MAX_COPY_THREADS)
        return _assemble(results, batches, positions, mode, downcast, threads, admitted)


def read_projection(
    path: Path, usecols: list[str], *, mode: str = "batched", float32_except=None,
) -> pd.DataFrame | None:
    """Read in file order or return None for the caller's original parser.

    'batched' mirrors the Full load. 'inferred' and 'literal' apply only
    to paper readers which have already selected the corresponding C parser.
    Source changes are fatal even when another condition triggers fallback.
    With ``float32_except``, every resulting float64 column not named there
    is stored as float32, like the Full loader's later downcast.
    """
    if __package__:
        from .cache_provenance import assert_source_unchanged, source_fingerprint
    else:
        from cache_provenance import assert_source_unchanged, source_fingerprint

    path = Path(path)
    if serial_reload.get() or path.suffix.lower() != ".csv" or not hasattr(os, "memfd_create"):
        return None
    before = source_fingerprint(path)
    if before["st_size"] < _MIN_BYTES:
        return None
    cpus = available_cpus()
    if cpus < 2 or (available_memory() or 0) < 512 * _MIB:
        return None
    try:
        with path.open("rb") as source:
            info = os.fstat(source.fileno())
            if (not stat.S_ISREG(info.st_mode) or (info.st_dev, info.st_ino)
                    != (before["st_dev"], before["st_ino"])):
                return None
            lengths = None
            if __package__ and mode == "batched":
                from .node_analysis_protocol import verified_plot_source

                verified = verified_plot_source.get()
                if (verified is not None and verified.row_lengths is not None
                        and {k: v for k, v in verified.fingerprint.items() if k != "sha256"} == before):
                    lengths = verified.row_lengths
            names, positions, batches = _index(source, usecols, mode, size=info.st_size, lengths=lengths)
            cpus = min(cpus, available_cpus())
            memory = available_memory()
            reserve = full_read_budget.get()
            verified_full = lengths is not None
            if mode == "batched" and reserve is not None:
                cpus, memory = reserve(
                    path, names, batches, len(positions), cpus, memory, verified_full=verified_full,
                )
            workers, limit = reader_plan(
                cpus, memory, batches, len(names), len(positions), mode, verified_full=verified_full,
            )
            if workers < 2:
                return None
            downcast = None if float32_except is None else [names[i] not in float32_except for i in positions]
            try:
                frame = _parallel(source, batches, len(names), positions, mode, workers,
                                  downcast, verified_full, limit)
            except _CappedWorkerError as error:
                # The failed readers and their result files are gone. Release
                # the speculative validator before measuring unbounded capacity.
                reservation = serial_reload.get()
                if reservation is not None:
                    reservation.discard()
                assert_source_unchanged(path, before)
                _LOG.info("Rechecking CSV capacity after a bounded reader failed: %s", error)
                workers = _worker_count(
                    available_cpus(), available_memory(), batches, len(names), len(positions),
                    mode, verified_full=verified_full,
                )
                if workers < 2:
                    return None
                frame = _parallel(source, batches, len(names), positions, mode, workers,
                                  downcast, verified_full)
            frame.columns = [names[i] for i in positions]
            _LOG.info("Read %d CSV batches with %d workers (%s)", len(batches), workers, mode)
            return frame
    except (OSError, ValueError, MemoryError, EOFError, subprocess.SubprocessError) as error:
        # _parallel has reaped its own children. Do not enter the original
        # parser alongside a speculative validator after a failed admission.
        reservation = serial_reload.get()
        if reservation is not None:
            reservation.discard()
        _LOG.info("Retrying CSV with original parser: %s", error)
        return None
    finally:
        if not isinstance(sys.exc_info()[1], (KeyboardInterrupt, SystemExit)):
            assert_source_unchanged(path, before)


if __name__ == "__main__":
    _worker()
