"""Shared reader limits, source identity and optional Parquet cache checks.

The standalone readers and isolated paper workers already share this
standard-library module. Keep their CPU and thread-start checks here so
CSV copies, input hashing and PNG checks follow the same failure rules
without importing plotting or cache backends into a reader.
"""

from __future__ import annotations

import json
import logging
import os
from pathlib import Path
import tempfile
from typing import BinaryIO, Optional


logger = logging.getLogger(__name__)

# Older full-file reads could turn late nonnumeric text into nulls.
# Derived caches from those reads must be rebuilt as well.
CACHE_FORMAT_VERSION = 3
CACHE_METADATA_KEY = b"amr_cache"


def active_cgroups():
    """Walk the unified hierarchy. A parent can have a tighter limit."""
    root = Path("/sys/fs/cgroup")
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        if line.startswith("0::/"):
            group = root / line[4:].lstrip("/")
            if ".." in group.parts or not group.is_dir():
                break
            while True:
                yield group
                if group == root:
                    return
                group = group.parent
    raise ValueError("Cannot identify the active cgroup")


def available_cpus() -> int:
    """Use whole CPUs allowed by affinity, interpreter and cgroup quota."""
    try:
        count = min(len(os.sched_getaffinity(0)), os.process_cpu_count() or 1)
        for group in active_cgroups():
            path = group / "cpu.max"
            if path.exists():
                quota, period = path.read_text().split()
                if quota != "max":
                    count = min(count, int(quota) // int(period))
        return max(count, 1)
    except (AttributeError, OSError, ValueError, ZeroDivisionError):
        return 1


class CheckedPool:
    """Keep failures observable even if submit queues work and then raises.

    A failed thread start can leave the new task with an older worker and
    the caller without its Future. Join before allowing a serial fallback.
    Normal completions and failures still flow through the returned Futures.
    """

    def __init__(self, pool):
        self.pool = pool
        self._failures = []

    def submit(self, work, *args):
        def checked(*values):
            try:
                return work(*values)
            except BaseException as error:
                self._failures.append(error)
                raise

        try:
            return self.pool.submit(checked, *args)
        except (OSError, RuntimeError, MemoryError) as error:
            self.pool.shutdown(wait=True)
            if not self._failures:
                raise
            # The submit traceback owns the queued Future. Do not retain it
            # as the worker exception's context when that Future also failed.
            error.__traceback__ = None
            for i in range(len(self._failures)):
                if isinstance(self._failures[i], (KeyboardInterrupt, SystemExit)):
                    raise self._failures[i]
            raise self._failures[0]

    def worker_failed(self, error):
        """Distinguish an executed task's exception from a startup refusal."""
        return any(error is failure for failure in self._failures)

    def shutdown(self, *, cancel_futures=False):
        try:
            self.pool.shutdown(wait=True, cancel_futures=cancel_futures)
        finally:
            # A traceback can otherwise keep an entire mapped frame alive.
            self._failures.clear()


class SourceChangedError(RuntimeError):
    """The source changed, or disappeared, while its data was being loaded."""


def source_fingerprint(path: Path) -> dict:
    """Return a stable identity for one source filesystem object."""
    resolved = Path(path).resolve(strict=True)
    stat = resolved.stat()
    return {
        "path": os.path.normcase(str(resolved)),
        "st_size": stat.st_size,
        "st_mtime_ns": stat.st_mtime_ns,
        "st_ctime_ns": stat.st_ctime_ns,
        "st_dev": stat.st_dev,
        "st_ino": stat.st_ino,
    }


def assert_source_unchanged(path: Path, expected: dict) -> None:
    """Reject a load whose source no longer matches its initial fingerprint."""
    try:
        actual = source_fingerprint(path)
    except OSError as error:
        raise SourceChangedError(f"Cannot verify unchanged source {path}: {error}") from error
    if actual != expected:
        raise SourceChangedError(f"Source changed while loading: {path}")


def _encode_context(context: dict) -> bytes:
    return json.dumps(
        context, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode("utf-8")


def cache_context(source: dict, kind: str, options: Optional[dict] = None) -> dict:
    """Return a detached, canonical JSON-safe cache description."""
    context = {
        "cache_format_version": CACHE_FORMAT_VERSION,
        "source": source,
        "kind": kind,
        "options": {} if options is None else options,
    }
    return json.loads(_encode_context(context))


def cache_matches(parquet_file: BinaryIO, context: dict) -> bool:
    """Validate embedded provenance using an already-open cache handle."""
    try:
        import pyarrow.parquet as parquet
    except Exception as error:
        logger.warning("Cannot inspect optional Parquet cache: %s", error)
        return False

    try:
        metadata = parquet.read_metadata(parquet_file).metadata or {}
        encoded = metadata.get(CACHE_METADATA_KEY)
        if encoded is None:
            return False
        stored = json.loads(encoded)
        if (
            not isinstance(stored, dict)
            or type(stored.get("cache_format_version")) is not int
            or stored["cache_format_version"] != CACHE_FORMAT_VERSION
        ):
            return False
        return _encode_context(stored) == _encode_context(context)
    except Exception as error:
        logger.debug("Ignoring unavailable or invalid cache provenance: %s", error)
        return False


def write_cache(
    dataframe,
    path: Path,
    context: dict,
    compression: Optional[str] = "snappy",
) -> bool:
    """Atomically publish a complete optional cache with embedded provenance."""
    temporary_path = None
    try:
        import pyarrow as arrow
        import pyarrow.parquet as parquet

        path = Path(path)
        table = arrow.Table.from_pandas(dataframe, preserve_index=False)
        metadata = dict(table.schema.metadata or {})
        metadata[CACHE_METADATA_KEY] = _encode_context(context)
        table = table.replace_schema_metadata(metadata)

        path.parent.mkdir(parents=True, exist_ok=True)
        descriptor, temporary_name = tempfile.mkstemp(
            prefix=f".{path.name}.", suffix=".tmp", dir=path.parent
        )
        temporary_path = Path(temporary_name)
        os.close(descriptor)
        parquet.write_table(table, temporary_path, compression=compression)
        os.replace(temporary_path, path)
        return True
    except Exception as error:
        logger.warning("Unable to write optional Parquet cache %s: %s", path, error)
        return False
    finally:
        if temporary_path is not None:
            try:
                temporary_path.unlink(missing_ok=True)
            except OSError as error:
                logger.warning(
                    "Unable to remove cache temporary file %s: %s",
                    temporary_path,
                    error,
                )
