"""Let a standalone report read one narrow copy of a very wide simulation CSV.

Each figure needs a small part of the columns, but every read has to pass over all
of them. SharedCsvColumns copies the needed cells once, byte for byte and for every
row, to a private temporary CSV. The figures then read that copy with the pandas
options they would use on the original.

The original is read instead whenever the copy could change a result. pandas infers
types from groups of rows, and a narrower file has larger groups. An inferred value is
therefore accepted only when it cannot depend on the rows beside it. The same fallback
covers unexpected layouts, other pandas releases and failed reads. If a copy has
already supplied a figure, a later fallback cannot undo that use. Check both files
before publishing.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Iterator
from contextlib import suppress
import hashlib
import logging
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory, gettempdir
from typing import BinaryIO, Literal, NamedTuple, TypeVar
import warnings

import numpy as np
import pandas as pd

try:
    from .cache_provenance import source_fingerprint
except ImportError:  # Allows direct script execution from this folder.
    from cache_provenance import source_fingerprint

logger = logging.getLogger(__name__)
Result = TypeVar("Result")

# The checks below rely on how these releases group rows and infer types.
_KNOWN_PANDAS = "3.0.6"
# With fewer columns to skip, reading the original is cheap enough.
_MIN_UNUSED_COLUMNS = 4096
# An individual header or data record must fit. The current header takes about 4 MiB.
_MAX_LINE_BYTES = 8 * 1024**2
_BUFFER_BYTES = 1024**2
_PLAIN_HEADER = re.compile(rb"[ !#-~]+\n")  # Printable ASCII without quotes.
_LF, _SPACE, _COMMA, _MINUS, _ZERO, _TILDE = b"\n ,-0~"
# Floats hold every whole number below this limit exactly.
_EXACT_FLOAT_LIMIT = 2**53
# Among integers, pandas stores a blank as minus this number.
_BLANK_AS_INTEGER = b"9223372036854775808"
# Outdated library calls and unclosed files say nothing about the data.
_UNRELATED_WARNINGS = (DeprecationWarning, ResourceWarning)
# Old Figure 6A needs these besides the columns that columns_for names. Unlike Figure 6,
# it includes MDR-TB.
_OLD_FIGURE_6A_COLUMNS = frozenset({
    "infection_acquisition_people_count",
    "infection_acquisition_people_with_any_r_count",
    "infection_acquisition_people_with_serious_r_count",
    "mdr_mycobacterium_tuberculosis_infection_acquisition_events_with_any_r_hospital",
    "mdr_mycobacterium_tuberculosis_infection_acquisition_events_with_any_r_community",
})


class _Unsupported(Exception):
    """The original file has to be read. The message says why."""


class _Copy(NamedTuple):
    path: Path
    columns: frozenset[str]
    source: dict  # Fingerprint of the file that was copied.
    digest: bytes
    identity: dict  # Fingerprint of the temporary copy.
    copy_digest: bytes
    uncertain: frozenset[str]  # Columns with zeros that _copy_cells marked.


def _identity(path: Path) -> dict | None:
    try:
        return source_fingerprint(path)
    except OSError:
        return None


def _unchanged(path: Path, identity: dict, digest: bytes) -> bool:
    """Verify the file we created or read, including on coarse timestamp filesystems."""
    if _identity(path) != identity:
        return False
    try:
        with path.open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").digest()
    except OSError:
        return False
    return actual == digest and _identity(path) == identity


class SharedCsvColumns:
    """Narrow copies that last for one report. Leaving the context deletes them."""

    def __init__(self, columns_for: Callable[[Path], Collection[str]], report_dir: Path) -> None:
        self._columns_for = columns_for
        self._report_dir = report_dir
        self._folder: TemporaryDirectory | None = None
        # One entry for each resolved file. None means that the file itself must be read.
        self._copies: dict[str, _Copy | None] = {}
        # A fallback can retire a copy, but cannot withdraw data used by an earlier page.
        self._used: set[str] = set()
        self._remaining: int | None = None

    def __enter__(self) -> SharedCsvColumns:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self._copies.clear()
        self._used.clear()
        self._remaining = None
        if self._folder is not None:
            self._folder.cleanup()
            self._folder = None

    def verify_sources(self) -> None:
        """Check original bytes and every copy that supplied a result before publication."""
        for key, copy in self._copies.items():
            path = Path(key)
            if copy is None:
                if key in self._used:
                    raise ValueError(f"Source changed or its temporary copy changed while rendering {path.name}")
                continue
            if key in self._used and not _unchanged(copy.path, copy.identity, copy.copy_digest):
                raise ValueError(f"Temporary copy changed while rendering {path.name}")
            if not _unchanged(path, copy.source, copy.digest):
                raise ValueError(f"Source changed while rendering {path.name}")

    def read(
        self, csv_path: Path, columns: Collection[str], read: Callable[[Path], Result], *,
        mode: Literal["literal", "typed", "inferred"],
    ) -> Result | None:
        """Return what `read` makes of the copy, or None when it must read the original.

        The mode says how `read` settles the type of a cell:

        literal   Every cell stays text, so the rows beside it cannot matter.
        typed     `read` names each type and rejects any whole number it uses that a
                  float cannot hold. Larger groups of rows refuse every cell that
                  smaller ones do, so whatever the copy accepts the original does too.
        inferred  pandas chooses the types. The result must pass _same_in_any_group.
        """
        try:
            return self._read_copy(csv_path, columns, read, mode)
        except Exception as error:
            # The caller repeats the read on the original, which then gives its own error.
            logger.debug("Reading %s itself: %s", csv_path, error)
            return None

    def _read_copy(
        self, csv_path: Path, columns: Collection[str], read: Callable[[Path], Result], mode: str,
    ) -> Result:
        source = source_fingerprint(csv_path)
        copy = self._copy_of(csv_path, source)
        if not columns or not copy.columns.issuperset(columns):
            raise _Unsupported("a requested column was not copied")
        if mode != "literal" and not copy.uncertain.isdisjoint(columns):
            raise _Unsupported("a requested column has negative or padded zeros")
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            for unrelated in _UNRELATED_WARNINGS:
                warnings.simplefilter("ignore", unrelated)
            try:
                result = read(copy.path)
            finally:
                # Remember changes even if the reader failed. Preserve cancellation.
                valid = self._usable(copy, _identity(csv_path))
        if not valid:
            raise _Unsupported("the file or its copy changed during the read")
        if caught:
            raise _Unsupported("the read gave a warning")
        if mode not in ("literal", "typed") and not _same_in_any_group(result):
            raise _Unsupported("an inferred value could depend on the rows beside it")
        if result is not None:
            self._used.add(source["path"])
        return result

    def _usable(self, copy: _Copy, source: dict | None) -> bool:
        if source == copy.source and _identity(copy.path) == copy.identity:
            return True
        self._copies[copy.source["path"]] = None
        with suppress(OSError):
            copy.path.unlink()
        return False

    def _copy_of(self, csv_path: Path, source: dict) -> _Copy:
        """Copy each file at most once. After a change, only the file itself is read."""
        key = source["path"]
        if key not in self._copies:
            self._copies[key] = None
            self._copies[key] = self._create(csv_path, source)
        copy = self._copies[key]
        if copy is None:
            raise _Unsupported("the file has no usable copy")
        if not self._usable(copy, source):
            raise _Unsupported("the file or its copy changed after copying")
        return copy

    def _create(self, csv_path: Path, source: dict) -> _Copy:
        if csv_path.suffix.lower() != ".csv" or pd.__version__ != _KNOWN_PANDAS:
            raise _Unsupported("unknown file type or pandas release")
        wanted = _OLD_FIGURE_6A_COLUMNS.union(self._columns_for(csv_path))
        with csv_path.open("rb", buffering=_BUFFER_BYTES) as original:
            header = original.readline(_MAX_LINE_BYTES)
            if not _PLAIN_HEADER.fullmatch(header):
                raise _Unsupported("the header is not plain text")
            names = header[:-1].decode("ascii").split(",")
            if not all(names) or len(set(names)) < len(names):
                raise _Unsupported("the header has blank or repeated names")
            kept = np.array([index for index, name in enumerate(names) if name in wanted], dtype=int)
            # On its own, a blank cell would be a blank line, which pandas skips.
            if len(kept) < 2 or len(names) - len(kept) < _MIN_UNUSED_COLUMNS:
                raise _Unsupported("too few columns to keep or to leave out")

            path, limit = self._destination(source)
            try:
                with path.open("xb", buffering=_BUFFER_BYTES) as narrow:
                    projected = ",".join(names[index] for index in kept).encode("ascii") + b"\n"
                    narrow.write(projected)
                    copy_digest = hashlib.sha256(projected)
                    digest = hashlib.sha256(header)
                    uncertain = _copy_cells(original, narrow, kept, len(names), limit, digest, copy_digest)
                    written = narrow.tell()
                    if written > limit:
                        raise _Unsupported("the copy needs too much temporary space")
                identity = source_fingerprint(path)
                if source_fingerprint(csv_path) != source:
                    raise _Unsupported("the file changed while it was copied")
            except BaseException:
                with suppress(OSError):
                    path.unlink()
                raise
        assert self._remaining is not None
        self._remaining -= written
        return _Copy(
            path,
            frozenset(names[index] for index in kept),
            source,
            digest.digest(),
            identity,
            copy_digest.digest(),
            frozenset(names[index] for index in kept[uncertain]),
        )

    def _destination(self, source: dict) -> tuple[Path, int]:
        """Name a private file away from the source and the report, and limit its size."""
        area = Path(gettempdir()).resolve()
        if area == Path(source["path"]).parent or area.is_relative_to(self._report_dir.resolve()):
            raise _Unsupported("temporary files would lie beside the source or in the report")
        if self._folder is None:
            self._folder = TemporaryDirectory(
                prefix="report-columns-", dir=area, ignore_cleanup_errors=True,
            )
        path = Path(self._folder.name, f"{len(self._copies)}.csv")
        # Across all files, never spend more than half the space initially
        # available. Also respect later changes to the free space.
        free = shutil.disk_usage(self._folder.name).free
        if self._remaining is None:
            self._remaining = free // 2
        return path, min(self._remaining, free // 2, source["st_size"] // 2)


def _blocks(original: BinaryIO, width: int) -> Iterator[tuple[bytes, int]]:
    """Batch whole rows to scan and hash more bytes per Python call."""
    rows: list[bytes] = []
    size = 0
    while line := original.readline(_MAX_LINE_BYTES):
        if len(line) < width or not line.endswith(b"\n"):
            raise _Unsupported("a line is short or missing its line feed")
        rows.append(line)
        size += len(line)
        if size >= _BUFFER_BYTES:
            yield b"".join(rows), len(rows)
            rows, size = [], 0
    if rows:
        yield b"".join(rows), len(rows)


def _copy_cells(
    original: BinaryIO, narrow: BinaryIO, kept: np.ndarray, width: int, limit: int, digest, copy_digest,
) -> np.ndarray:
    """Copy the kept cells of every remaining line and mark the columns with uncertain zeros.

    pandas drops the sign of "-0" when it reads an integer, but not when it reads a
    float. As a float, a padded number can also lose digits. Neither spelling is safe
    when types are inferred. Anything other than `width` plain cells in a line, or an
    unusual kept cell, raises _Unsupported.
    """
    # Copy neighbouring columns as one slice, together with the commas between them.
    breaks = np.flatnonzero(np.diff(kept) > 1)
    first = kept[np.append(0, breaks + 1)]
    last = kept[np.append(breaks, len(kept) - 1)]
    uncertain = np.zeros(len(kept), dtype=bool)
    size = narrow.tell()
    for block, nrows in _blocks(original, width):
        digest.update(block)
        raw = np.frombuffer(block, dtype=np.uint8)
        # Each row already ends with LF. No other controls or quotes are allowed.
        if b'"' in block or np.count_nonzero(raw < _SPACE) != nrows or raw.max() > _TILDE:
            raise _Unsupported("a line is not plain text")
        ends = np.flatnonzero((raw == _COMMA) | (raw == _LF))
        # Check every row boundary. A short row and a long row could cancel in the total.
        if len(ends) != nrows * width or not (raw[ends[width - 1::width]] == _LF).all():
            raise _Unsupported("a line has missing or extra cells")
        ends = ends.reshape(nrows, width)
        starts = ends[:, first - 1] + 1
        if first[0] == 0:
            starts[0, 0] = 0
            starts[1:, 0] = ends[:-1, -1] + 1
        projected = b"".join(
            b",".join([block[a:b] for a, b in zip(left, right)]) + b"\n"
            for left, right in zip(starts.tolist(), ends[:, last].tolist())
        )
        size += len(projected)
        if size > limit:
            raise _Unsupported("the copy needs too much temporary space")
        narrow.write(projected)
        copy_digest.update(projected)

        # For the zero check only, treat row ends like any other cell boundary.
        text = np.frombuffer(b"," + projected.replace(b"\n", b",") + b",,", dtype=np.uint8)
        # Spaces, plus signs and other symbols that sort before the comma could hide a zero.
        if text.min() < _COMMA or _BLANK_AS_INTEGER in projected:
            raise _Unsupported("a needed cell has an unusual character or number")
        commas = np.flatnonzero(text == _COMMA)[:nrows * len(kept)]
        one, two, three = (text[commas + offset] for offset in (1, 2, 3))
        padded = (two == _ZERO) & (
            (one == _ZERO) | ((one == _MINUS) & ((three == _COMMA) | (three == _ZERO)))
        )
        uncertain |= padded.reshape(nrows, len(kept)).any(axis=0)
    return uncertain


def _same_in_any_group(frame: pd.DataFrame) -> bool:
    """Accept only columns that pandas infers alike however it groups the rows."""
    for _, column in frame.items():
        if column.dtype == np.int64:
            continue
        if column.dtype == np.float64:
            # Whole numbers may be read as integers first. Below the limit both agree.
            same = not column.abs().max() >= _EXACT_FLOAT_LIMIT
        elif isinstance(column.dtype, pd.StringDtype):
            # A cell with a semicolon is never a number, a truth value or missing.
            same = column.str.contains(";", regex=False, na=False).all()
        else:
            same = False
        if not same:
            return False
    return True
