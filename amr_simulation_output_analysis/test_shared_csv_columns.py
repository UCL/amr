"""A report copies the daily columns once, and every figure still receives the same data."""

from contextlib import nullcontext, redirect_stdout
import errno
import gzip
import hashlib
from io import BytesIO, StringIO
from itertools import islice, product
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import warnings

import numpy as np
import pandas as pd

from . import make_paper_tables as paper
from . import shared_csv_columns as sharing


READ_CSV = pd.read_csv
UNUSED = sharing._MIN_UNUSED_COLUMNS
BACTERIA = paper._F15_KNOWN_BACTERIA_SLUGS
FIRST_DAY, LAST_DAY = paper._SF4_DAYS[0], paper._SF4_DAYS[-1]
COMPLETE_HEADER = paper.REPO_ROOT / "inputs" / "full-output-header.csv"
COLUMNS = ["day", "value"]

# How each published figure reads its daily columns.
READERS = {
    "6": lambda path: paper._load_bacteria_trend_rows(path, (), paper._f6b_any_r_columns_for_slug, "any-R"),
    "6A_old": paper._load_resistance_series,
    "8": paper._figure_7_rows_from_simulation_csv,
    "9": lambda path: paper._figure_8_rows_from_simulation_csv(path, 2.0),
    "10": paper._figure_11_load_summary,
    "11": paper._figure_15_rows_from_simulation_csv_uncached,
    "12": paper._sf4_run_totals,
    "S1": paper._sf1_rows_from_simulation_csv,
    "S3": lambda path: paper._sf3_rows_from_csvs([path]),
    "S5": lambda path: paper._sf5_rows_from_csvs([path]),
    "S6": paper._sf6_rows_from_simulation_csv,
    "S8": paper._st1_rows_from_simulation_csv,
}
# A report with only these figures, under their usual names.
SECTIONS = {"Figures": {
    key: item for items in paper._REPORT_SECTIONS.values() for key, item in items.items() if key in READERS
}}


class Reads:
    """Replace pd.read_csv and list the files whose rows the C parser reads."""

    def __init__(self):
        self.paths = []

    def __call__(self, path, **options):
        if options.get("engine") == "pyarrow":
            raise ValueError("Arrow declines this file, as it declines a very wide header.")
        if options.get("nrows") != 0:
            self.paths.append(Path(path))
        return READ_CSV(path, **options)


def exact(value):
    """Spell out types, order, every digit, missing values and the sign of zero."""
    if isinstance(value, pd.DataFrame):
        return repr((list(map(str, value.dtypes)), value.index.tolist(), value.to_dict("list")))
    if isinstance(value, np.ndarray):
        return repr((value.dtype, value.tolist()))
    if isinstance(value, set):
        return repr(sorted(value))
    if isinstance(value, (list, tuple)):
        return f"[{', '.join(map(exact, value))}]"
    return repr(value)


def daily_values(step, year):
    """Small counts for one day that satisfy the checks of every figure."""
    def count(shift, size):
        return (step + shift) % size

    def vector(base):
        return ";".join(str(base + count(index, 5)) for index in range(len(BACTERIA)))

    row = {
        "run_id": 123456, paper._SF5_SCHEMA_COLUMN: 17, paper._SF5_COLLECTION_ENABLED_COLUMN: 1,
        "regional_resistance_collected": 1,
        paper._SF1_NUMERATOR_COLUMN: vector(3.5), paper._SF1_DENOMINATOR_COLUMN: vector(9),
        paper._F6_PEOPLE_COLUMN: 100 + count(0, 5),
        paper._F6_ANY_RESISTANCE_COLUMN: 40 + count(1, 7),
        paper._F6_SERIOUS_RESISTANCE_COLUMN: 10 + count(2, 3),
    }
    vectors = (
        paper._ST1_REQUIRED_VECTOR_COLUMNS + paper._ST1_OPTIONAL_VECTOR_COLUMNS
        + paper._SF3_REQUIRED_COLUMNS + paper._SF3_ANY_R_COLUMNS
    )
    for column, base in zip(vectors, (20, 50, 30, 25, 10, 5, 2, 1000, 2000, 5, 6, 1, 1), strict=True):
        row[column] = vector(base)

    for shift, cause in enumerate(paper._F7_CAUSES):
        deaths = {region: count(index + shift, 3) for index, region in enumerate(paper._REGION_LABELS)}
        row[f"{cause}_model_scope"] = sum(deaths.values())
        row.update({f"{region}_{cause}": value for region, value in deaths.items()})
    row.update({f"{region}_population": 1000 + step for region in paper._REGION_LABELS})

    for stage, size in zip(paper._SF5_STAGES, (9 + count(0, 5), 6, 4, 5, 3), strict=True):
        for _, suffix in paper._SF5_SETTINGS:
            row[stage["column"] + suffix] = size if suffix else 2 * size

    contexts = [column for _, column in paper._F8_OLD_CONTEXT_COLUMNS + paper._F8_DETAILED_CONTEXT_COLUMNS]
    for shift, column in enumerate(contexts + paper._F11_REQUIRED_COLUMNS + paper._F11_OPTIONAL_COLUMNS):
        # Blank before the reporting window, so these columns mix blanks and whole numbers.
        row.setdefault(column, "" if year < 0 else 10 + count(shift, 7))
    for column in ("time_step", "time_in_years", "policy_option"):
        del row[column]  # write_daily_csv adds these.

    for index, slug in enumerate(BACTERIA):
        row[f"{slug}_infection_acquisition_events_with_any_r_hospital"] = count(index, 3)
        row[f"{slug}_infection_acquisition_events_with_any_r_community"] = count(index, 4)
        row[f"{slug}_sepsis_onset_events"] = count(index, 2)
        # Whole numbers in the first years, then fractions in the last one.
        row[f"{slug}_applied_activity_sum"] = count(index, 5) + (0.25 if year == 3 else 0)
        row[f"{slug}_max_possible_applied_activity_sum"] = 8 + count(index, 5)
        for shift, region in enumerate(paper._F6_HOSPITAL_REGIONS):
            row[f"{slug}_infection_acquisition_events_hospital_{region}"] = count(index + shift, 2)
        for shift, mechanism in enumerate(paper._SF4_EXACT_MECHANISMS):
            row[paper._sf4_exact_column(slug, mechanism["slug"])] = count(index + shift, 4)
    return row


def spread(needed, unused):
    """Join one line with blocks of unused cells between the needed ones."""
    cells, rest = [], iter(unused)
    for index, cell in enumerate(needed):
        if index % 50 == 0:
            cells.extend(islice(rest, 100))
        cells.append(str(cell))
    return ",".join([*cells, *rest])


def write_daily_csv(path):
    """Write one run for 2022–2025, with some earlier days and some days of another policy."""
    unused = [("0", "0.5", "some text", "1;2", "")[index % 5] for index in range(UNUSED)]
    lines = {
        (year, step): spread(daily_values(step, year).values(), unused)
        for year in range(-1, 4) for step in range(12)
    }
    names = spread(daily_values(0, 0), [f"unused_{index}" for index in range(UNUSED)])
    baseline, other_policy = range(FIRST_DAY - 60, LAST_DAY + 1), range(FIRST_DAY, FIRST_DAY + 40)
    with path.open("w", encoding="ascii", newline="\n") as target:
        target.write(f"time_step,time_in_years,{names},policy_option\n")
        for policy, days in ((1, other_policy), (0, baseline)):
            for day in days:
                cells = lines[(day - FIRST_DAY) // 365, day % 12]
                target.write(f"{day},{day / 365:.3f},{cells},{policy}\n")


class SharingCase(unittest.TestCase):
    """Keep temporary files in one folder and watch which files are read."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name).resolve()
        self.temporary = self.root / "temporary"
        self.temporary.mkdir()
        self.report = self.root / "report"
        self.reads = Reads()
        self.override(tempfile, "tempdir", str(self.temporary))
        self.override(pd, "read_csv", self.reads)

    def override(self, target, name, value):
        change = patch.object(target, name, value)
        change.start()
        self.addCleanup(change.stop)

    def share(self):
        return paper._share_csv_columns(self.report)

    def copies(self):
        return list(self.temporary.rglob("*.csv"))

    def write_wide(self, columns, name="wide.csv", unused=UNUSED):
        """Write the first column among the unused ones and the others at the end of the line."""
        first, *others = columns
        names = [f"unused_{index}" for index in range(unused)]
        zeros = "0," * (unused - 5)
        lines = [",".join([*names[:5], first, *names[5:], *others])]
        for value, *values in zip(*columns.values(), strict=True):
            lines.append(f"0,0,0,0,0,{value},{zeros}{','.join(values)}")
        path = self.root / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(("\n".join(lines) + "\n").encode())
        return path

    def outcome(self, read, path):
        """Return all that a caller can notice: the values or the error, and any warnings."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            for unrelated in sharing._UNRELATED_WARNINGS:
                warnings.simplefilter("ignore", unrelated)
            try:
                result = exact(read(path))
            except Exception as error:
                result = f"{type(error).__name__}: {error}"
        return result, [(item.category, str(item.message)) for item in caught]

    def files_read(self, read, path):
        """Check a shared read against a direct one, then list the files that it opened."""
        direct = self.outcome(read, path)
        self.reads.paths.clear()
        with self.share():
            shared = self.outcome(read, path)
        self.assertTrue(shared == direct, f"{str(shared)[-300:]} instead of {str(direct)[-300:]}")
        self.assertIsNone(paper._shared_csv.get())
        self.assertEqual(list(self.temporary.iterdir()), [])
        return list(self.reads.paths)


class ActiveFigureTests(SharingCase):
    """Compare every active figure with and without a copy."""

    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.csv = Path(folder.name).resolve() / "simulation_summary_123456.csv"
        write_daily_csv(cls.csv)

    def test_each_figure_receives_the_same_data_from_one_copy(self):
        direct = {}
        for figure, read in READERS.items():
            result = read(self.csv)
            self.assertGreater(len(result[0] if isinstance(result, tuple) else result), 0, figure)
            direct[figure] = exact(result)
        self.assertEqual(self.reads.paths, [self.csv] * len(READERS))

        with self.share():
            for figure, read in READERS.items():
                with self.subTest(figure=figure):
                    self.reads.paths.clear()
                    self.assertTrue(exact(read(self.csv)) == direct[figure], "The data differ.")
                    self.assertEqual(self.reads.paths, self.copies())
            copy, = self.copies()
            self.assertLess(2 * copy.stat().st_size, self.csv.stat().st_size)
        self.assertEqual(list(self.temporary.iterdir()), [])
        self.assertEqual(list(self.csv.parent.iterdir()), [self.csv])

    def publish(self, name):
        """Run the command for the active figures and return its files by relative path."""
        snapshot = self.root / "calibration_summary_123456.txt"
        snapshot.write_text(
            f"Calibration Snapshot\nSimulation source CSV: {self.csv}\nTarget year: 2025\n"
            "Population scale factor relative to calibration targets: 2\n",
            encoding="utf-8",
        )
        report = self.root / name / "report"
        with (
            patch.object(paper, "_paper_sections", return_value=SECTIONS),
            patch.dict(paper._FIGURE_15_ROWS_CACHE, clear=True),
            redirect_stdout(StringIO()),
        ):
            paper.main(["--out-dir", str(report), str(snapshot)])
        return {
            path.relative_to(report).as_posix(): path.read_bytes()
            for path in report.rglob("*") if path.is_file()
        }

    def test_command_publishes_the_same_pages_and_charts(self):
        with patch.object(paper, "_share_csv_columns", lambda out: nullcontext()):
            direct = self.publish("direct")
        self.assertEqual(self.reads.paths, [self.csv] * len(READERS))
        self.reads.paths.clear()
        shared = self.publish("shared")
        self.assertEqual(len(self.reads.paths), len(READERS))
        self.assertNotIn(self.csv, self.reads.paths)
        self.assertEqual(list(self.temporary.iterdir()), [])

        self.assertEqual(sorted(shared), sorted(direct))
        self.assertEqual(sum(name.endswith(".png") for name in direct), len(READERS))
        for name in direct:
            if not name.endswith(".svg"):  # SVG files hold the date and random identifiers.
                self.assertTrue(shared[name] == direct[name], name)

    def test_figure_12_keeps_its_totals_and_errors(self):
        """Its counts are declared as integers, and a failed check appears on the page."""
        days = range(FIRST_DAY - 20, LAST_DAY + 1)
        ones = ["1"] * len(days)
        too_large = str(2**64 - 1)  # pandas reads this as an unsigned integer.
        cases = {
            "complete": ones,
            "large count before the reporting window": [too_large, *ones[1:]],
            "large count in the reporting window": [*ones[:-1], too_large],
            "whole number with a decimal point": [*ones[:-1], "1.0"],
            "fraction": [*ones[:-1], "0.5"],
            "blank": [*ones[:-1], ""],
            "truth values before numbers": ["True"] * 128 + ones[128:],
        }
        with patch.multiple(
            paper, _F15_KNOWN_BACTERIA_SLUGS=["a", "b"], _SF4_EXACT_MECHANISMS=[{"slug": "m"}],
        ):
            for name, counts in cases.items():
                with self.subTest(name):
                    path = self.write_wide({
                        "time_step": map(str, days),
                        "active_infection_days_by_bacteria": ["9;9"] * len(days),
                        "a_infected_with_m": counts, "b_infected_with_m": ones,
                    })
                    files = self.files_read(paper._sf4_run_totals, path)
                    if name == "complete":
                        self.assertNotIn(path, files)

    def test_incomplete_days_are_refused_for_the_same_reason(self):
        """Figures 9, 10 and 11 need one baseline row for each day of 2022–2025."""
        def read(path):
            columns = ["time_step", "policy_option", "run_id"]
            return paper._complete_baseline_window(paper._read_csv_selected(path, columns))

        days = range(FIRST_DAY, LAST_DAY + 1)
        for observed, reason in (
            (days[1:], "1,459 rows for 1,459 of 1,460 days"),
            ([*days, LAST_DAY], "1,461 rows for 1,460 of 1,460 days"),
        ):
            with self.subTest(reason):
                path = self.write_wide({
                    "time_step": map(str, observed),
                    "policy_option": ["0"] * len(observed), "run_id": ["123456"] * len(observed),
                })
                self.assertIn(reason, self.outcome(read, path)[0])
                self.assertNotIn(path, self.files_read(read, path))

    def test_copied_modules_and_catalog_work_without_the_helper(self):
        """The renderer and its catalog also work without the optional CSV helper."""
        folder = self.root / "isolated"
        folder.mkdir()
        for name in ("make_paper_tables", "calibration_target_ranges", "run_identity", "parse_calibration",
                     "episode_pathways", "pathway_figures", "diagnostic_testing", "sti_treatment",
                     "report_inputs", "antibiotic_use", "carriage", "figure2_references", "hospital_use", "target_references",
                     "reviewed_targets"):
            shutil.copy(Path(paper.__file__).with_name(f"{name}.py"), folder)
        shutil.copy(paper._CATALOG_PATH, folder)
        code = (
            "import pathlib, sys, make_paper_tables as paper\n"
            "path = pathlib.Path(sys.argv[1])\n"
            "print(paper._figure_7_rows_from_simulation_csv(path))\n"
            "print([part.tolist() for part in paper._sf4_run_totals(path)])\n"
            "print('shared_csv_columns' in sys.modules)\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", code, str(self.csv)], cwd=folder, capture_output=True, text=True,
            env={**os.environ, "PYTHONPATH": str(folder)},
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = paper._figure_7_rows_from_simulation_csv(self.csv)
        totals = [part.tolist() for part in paper._sf4_run_totals(self.csv)]
        self.assertTrue(result.stdout.splitlines() == [str(rows), str(totals), "False"], result.stdout[-300:])

    @unittest.skipUnless(COMPLETE_HEADER.is_file(), "The complete output header is not installed here.")
    def test_complete_output_header_supplies_every_figure(self):
        header = COMPLETE_HEADER.read_text(encoding="utf-8").strip()
        zeros = ",".join("0" * (header.count(",") + 1))
        path = self.root / "complete.csv"
        path.write_bytes(f"{header}\n{zeros}\n{zeros}\n".encode())
        with self.share():
            for figure, read in READERS.items():
                with self.subTest(figure=figure):
                    self.reads.paths.clear()
                    self.outcome(read, path)
                    # Figure 12 rejects this short period and then repeats its error on the original.
                    self.assertNotEqual(self.reads.paths[0], path)


def read_inferred(path):
    return paper._read_csv_selected(path, COLUMNS)


def read_text(path):
    return paper._read_csv_text(path, COLUMNS)


class CopyRuleTests(SharingCase):
    """Check when a copy is used, when it is refused and that nothing is left behind."""

    def setUp(self):
        super().setUp()
        self.override(paper, "_columns_for_figures", lambda path: set(COLUMNS))

    def write(self, *values, **options):
        return self.write_wide({"day": map(str, range(len(values))), "value": values}, **options)

    @patch.object(sharing, "_BUFFER_BYTES", 9000)
    def test_first_and_last_columns_survive_block_boundaries(self):
        # Each block holds one row and part of the next. Only a middle block
        # contains a signed zero, which must still prevent numeric inference.
        values = ["", "3", "4", "-0", "5", "6", "7"]
        path = self.root / "edges.csv"
        unused = ",".join(f"unused_{i}" for i in range(UNUSED))
        rows = [f"{day},{'0,' * UNUSED}{value}\n" for day, value in enumerate(values)]
        path.write_bytes((f"day,{unused},value\n" + "".join(rows)).encode())
        with self.share():
            frame = read_text(path)
            self.assertEqual(frame["day"].tolist(), list(map(str, range(len(values)))))
            self.assertEqual(frame["value"].tolist(), values)
            copy, = self.copies()
            read_inferred(path)
            self.assertEqual(self.reads.paths, [copy, path])
            paper._shared_csv.get().verify_sources()

    def test_native_header_uses_the_parser_and_checks_its_exact_order(self):
        path = self.root / "daily.csv"
        header = COMPLETE_HEADER.read_bytes()
        native = tuple(header[:-1].decode("ascii").split(","))
        path.write_bytes(header + b"0," * (len(native) - 1) + b"0\n")
        with paper._stable_report_sources([(path, None)]), patch.object(pd, "read_csv", wraps=READ_CSV) as parse:
            self.assertEqual(paper._simulation_csv_column_names(path), native)
            self.assertEqual(parse.call_count, 1)
            self.assertIn("usecols", parse.call_args.kwargs)

        def reordered(stream, **options):
            if keep := options.get("usecols"):
                keep(native[-1])
                return
            return SimpleNamespace(columns=native)

        with paper._stable_report_sources([(path, None)]), patch.object(pd, "read_csv", side_effect=reordered) as parse:
            self.assertEqual(paper._simulation_csv_column_names(path), native)
            self.assertEqual(parse.call_count, 2)

        for data, expected in ((header + b'1,2,"broken\n', None), (b'a,a\n1,2\n', ("a", "a.1")),
                               (b'"a,b",c\n1,2\n', ("a,b", "c"))):
            path.write_bytes(data)
            with paper._stable_report_sources([(path, None)]):
                self.assertEqual(paper._simulation_csv_column_names(path), expected)

    def test_single_cpu_quota_keeps_projection_inline(self):
        from . import cache_provenance

        (self.root / "cpu.max").write_text("100000 100000")
        with (
            patch.object(cache_provenance, "active_cgroups", return_value=[self.root]),
            patch.object(os, "process_cpu_count", return_value=48),
            patch.object(threading.Thread, "start", side_effect=AssertionError("unexpected thread")),
        ):
            self.assertEqual(list(sharing._in_order(int, [b"1", b"2"])), [1, 2])

    def test_dispersed_columns_use_small_serial_batches(self):
        from io import BytesIO

        kept = np.arange(2481) * 2
        width = len(kept) + UNUSED
        for cell in (b"0", b""):
            row = b",".join([cell] * width) + b"\n"
            out, pieces = BytesIO(), []
            with (
                self.subTest(cell=cell),
                patch.object(sharing, "_in_order", side_effect=AssertionError("unbounded concurrency")),
                patch.object(np, "unpackbits", side_effect=AssertionError("dense rank expansion")),
            ):
                sharing._copy_cells(BytesIO(row * 120), out, kept, width, 2**20, pieces, [])
                self.assertTrue(out.getvalue() == (b",".join([cell] * len(kept)) + b"\n") * 120)
                self.assertLessEqual(max(size for size, _ in pieces), sharing._BUFFER_BYTES // 64 + len(row))

    def test_block_sizes_and_threads_cannot_change_a_copy(self):
        """Compare the kept cells, uncertain columns and digests with plain splitting and hashing."""
        kept, width = np.array([0, 1, 2, 40, 90, 91, 130, 1022, 1023]), 1024
        cells = ["0", "7", "", "1.25", "a;b", "-1", "x" * 90]
        rows = [[cells[(row + 3 * column) % 7] for column in range(width)] for row in range(60)]
        rows[31][40], rows[7][91], rows[58][1023] = "-0", "007", "-00"
        source = "".join(",".join(row) + "\n" for row in rows).encode()
        expected = "".join(",".join(row[index] for index in kept) + "\n" for row in rows).encode()
        # Sparse cuts exercise the packed reader with both inline and concurrent copies.
        for size, cpus in product((700, 5000, 1024**2), (1, 16)):
            with (
                self.subTest(size=size, cpus=cpus), patch.object(sharing, "_BUFFER_BYTES", size),
                patch.object(sharing, "available_cpus", return_value=cpus),
            ):
                narrow, pieces, copy_pieces = BytesIO(), [], []
                uncertain = sharing._copy_cells(
                    BytesIO(source), narrow, kept, width, len(expected), pieces, copy_pieces,
                )
                self.assertEqual(narrow.getvalue(), expected)
                self.assertEqual(kept[uncertain].tolist(), [40, 91, 1023])
                for content, found in ((source, pieces), (expected, copy_pieces)):
                    stream = BytesIO(content)
                    digests = [hashlib.sha256(stream.read(length)).digest() for length, _ in found]
                    self.assertEqual([digest for _, digest in found], digests)
                    self.assertEqual(stream.read(), b"")

    def test_a_line_must_fit_with_its_line_feed_wherever_it_starts(self):
        limit, size = 64, 8  # In the same proportion as the real ones.
        wrong = []
        with patch.multiple(sharing, _MAX_LINE_BYTES=limit, _BUFFER_BYTES=size):
            for start, length in product(range(size), range(1, limit + 2 * size + 2)):
                content = b"\n" * start + b"x" * (length - 1) + b"\n1\n"
                try:
                    copied = b"".join(sharing._blocks(BytesIO(content))) == content
                except sharing._Unsupported:
                    copied = False
                if copied != (length <= limit):
                    wrong.append((start, length))
        self.assertEqual(wrong, [])

    def test_one_byte_decides_whether_the_longest_line_is_copied(self):
        header, first, second = self.write("4", "5").read_bytes().splitlines(keepends=True)
        for extra, copied in ((-1, True), (0, True), (1, False)):
            with self.subTest(extra=extra):
                # Only an unused cell grows, so the size of the copy cannot be what refuses it.
                longest = second.rjust(sharing._MAX_LINE_BYTES + extra, b"9")
                path = self.root / f"{extra}.csv"
                path.write_bytes(header + first + longest)
                self.assertEqual(self.files_read(read_text, path) != [path], copied)

    def test_verification_reads_every_block_behind_unchanged_metadata(self):
        path = self.write("3", "4", "5", "6")
        content = path.read_bytes()
        changes = {
            "first row": content.replace(b",3\n", b",7\n"),
            "last row": content.replace(b",6\n", b",7\n"),
            "missing end": content[:-1],
            "added row": content + b"0\n",
        }
        with patch.object(sharing, "_BUFFER_BYTES", 9000), self.share():
            read_text(path)
            verify = paper._shared_csv.get().verify_sources
            fingerprint = sharing.source_fingerprint
            before = fingerprint(path)
            self.override(sharing, "source_fingerprint", lambda p: before if p == path else fingerprint(p))
            verify()
            for name, changed in changes.items():
                with self.subTest(name):
                    path.write_bytes(changed)
                    with self.assertRaisesRegex(ValueError, "Source changed"):
                        verify()
            path.write_bytes(content)
            verify()

    def test_a_check_that_runs_out_of_threads_or_memory_is_repeated_in_full(self):
        """Then a file is accepted only if a second check in the calling thread finds no change."""
        path, caller = self.root / "checked.csv", threading.current_thread()
        blocks = [bytes([letter]) * 100 for letter in b"abcdefghijkl"]
        content, pieces = b"".join(blocks), [sharing._piece(block) for block in blocks]
        changes = {
            "unchanged": content, "first byte": b"-" + content[1:], "last byte": content[:-1] + b"-",
            "missing end": content[:-1], "added end": content + b"-", "touched during the repeat": content,
        }
        submit, piece = sharing.ThreadPoolExecutor.submit, sharing._piece
        for error, accepted, cpus in ((RuntimeError, 0, 4), (OSError, 1, 4), (MemoryError, 7, 16)):
            for name, changed in changes.items():
                futures, repeated = [], []

                def run_out(pool, *task):
                    futures.append(submit(pool, *task))  # Even a refused block is queued.
                    if len(futures) > accepted:
                        raise error
                    return futures[-1]

                def record(block):
                    found = piece(block)
                    if threading.current_thread() is caller:
                        repeated.append(found)
                        if name == "touched during the repeat":
                            os.utime(path, (1, 1))
                    return found

                path.write_bytes(changed)
                identity = sharing.source_fingerprint(path)
                with (
                    self.subTest(name, error=error.__name__, accepted=accepted, cpus=cpus),
                    patch.object(sharing, "available_cpus", return_value=cpus),
                    patch.object(sharing.ThreadPoolExecutor, "submit", run_out),
                    patch.object(sharing, "_piece", record),
                ):
                    self.assertEqual(sharing._unchanged(path, identity, pieces), name == "unchanged")
                    if name == "unchanged":
                        self.assertEqual(repeated, pieces)

        # Otherwise the threads decide. A needless repeat would only show in the time.
        path.write_bytes(content)
        with patch.object(sharing, "_in_this_thread") as repeat:
            self.assertTrue(sharing._unchanged(path, sharing.source_fingerprint(path), pieces))
        repeat.assert_not_called()

    def test_failed_second_start_preserves_errors_from_both_tasks(self):
        path = self.root / "input.csv"
        blocks = [b"first", b"queued"]
        path.write_bytes(b"".join(blocks))
        pieces = [sharing._piece(block) for block in blocks]
        identity, piece, start = sharing.source_fingerprint(path), sharing._piece, threading.Thread.start
        for target, error in ((b"first", KeyboardInterrupt), (b"queued", SystemExit), (b"queued", OSError)):
            running, release = threading.Event(), threading.Event()
            calls = []

            started = []

            def limited(thread):
                if not started:
                    started.append(thread)
                    start(thread)
                    return
                self.assertTrue(running.wait(5))
                release.set()
                raise RuntimeError("cannot start another worker")

            def check(block):
                calls.append(block)
                running.set()
                self.assertTrue(release.wait(5))
                if block == target:
                    raise error("worker failed")
                return piece(block)

            with (
                self.subTest(target=target, error=error),
                patch.object(sharing, "available_cpus", return_value=4),
                patch.object(threading.Thread, "start", limited),
                patch.object(sharing, "_piece", check),
            ):
                if error is OSError:
                    self.assertFalse(sharing._unchanged(path, identity, pieces))
                else:
                    with self.assertRaisesRegex(error, "worker failed"):
                        sharing._unchanged(path, identity, pieces)
                self.assertEqual(calls, blocks)

    def test_a_report_is_published_only_if_its_final_check_completes(self):
        """Even if no thread can start, the check must find a change. Its own errors stop the report."""
        path = self.write("3", "4", name="simulation_summary_123456.csv")
        snapshot = self.root / "calibration_summary_123456.txt"
        snapshot.write_text(
            f"Calibration Snapshot\nSimulation source CSV: {path}\nTarget year: 2025\n",
            encoding="ascii",
        )
        piece, verify = sharing._piece, sharing.SharedCsvColumns.verify_sources

        def render(paths, runs, agg, staged, csv_runs):
            values = read_inferred(path)["value"].tolist()
            self.assertEqual(self.reads.paths[-1:], self.copies())
            (staged / "index.html").write_text(str(values), encoding="ascii")
            return []

        def publish(start, work):
            def check(shared):
                with (
                    patch.object(sharing, "available_cpus", return_value=4),
                    patch.object(threading.Thread, "start", side_effect=start),
                    patch.object(sharing, "_piece", side_effect=work),
                ):
                    verify(shared)

            with (
                patch.object(paper, "_render_report", side_effect=render),
                patch.object(sharing.SharedCsvColumns, "verify_sources", check),
                redirect_stdout(StringIO()),
            ):
                paper.main(["--out-dir", str(self.report), str(snapshot)])

        def other_content(block):
            return len(block), b"another digest"

        refused = RuntimeError("can't start new thread")
        for start, work, expected in (
            (refused, other_content, ValueError),
            (refused, MemoryError, MemoryError),
            (refused, KeyboardInterrupt, KeyboardInterrupt),
            (KeyboardInterrupt, AssertionError, KeyboardInterrupt),  # Never repeat a cancelled check.
        ):
            with self.subTest(work=work.__name__):
                with self.assertRaises(expected):
                    publish(start, work)
                self.assertFalse(self.report.exists())
                self.assertEqual(list(self.temporary.iterdir()), [])

        publish(refused, piece)
        self.assertEqual((self.report / "index.html").read_text(encoding="ascii"), "[3, 4]")
        self.assertEqual(list(self.temporary.iterdir()), [])

    def test_the_last_verification_error_identifies_the_input_and_action(self):
        path = self.write("3", "4")
        with (
            patch.object(sharing, "_matches", side_effect=[sharing.ThreadStartError(), MemoryError()]) as verify,
            self.assertRaisesRegex(MemoryError, r"Not enough memory to verify wide.csv.*retry"),
        ):
            sharing._unchanged(path, sharing.source_fingerprint(path), [])
        self.assertEqual(verify.call_count, 2)

    def test_a_process_that_cannot_start_threads_reads_the_original(self):
        path = self.write("3", "4")
        failure = RuntimeError("can't start new thread")
        with (
            patch.object(sharing, "available_cpus", return_value=4),
            patch.object(threading.Thread, "start", side_effect=failure),
        ):
            self.assertEqual(self.files_read(read_inferred, path), [path])

    def test_balanced_row_width_errors_discard_the_copy(self):
        path = self.write("4", "5")
        plain = path.read_bytes()
        path.write_bytes(plain.replace(b",4\n", b",4,0\n").replace(b",5\n", b"\n"))
        self.assertEqual(path.read_bytes().count(b","), plain.count(b","))
        self.assertEqual(self.files_read(read_text, path), [path])

    def test_direct_calls_never_make_a_copy(self):
        path = self.write("3", "4")
        read_inferred(path)
        read_text(path)
        self.assertEqual(self.reads.paths, [path, path])
        self.assertEqual(list(self.temporary.iterdir()), [])

    def test_a_report_without_the_helper_reads_the_original(self):
        path = self.write("3", "4")
        message = StringIO()
        with patch.dict(sys.modules, {sharing.__name__: None}), redirect_stdout(message), self.share():
            self.assertEqual(read_inferred(path)["value"].tolist(), [3, 4])
        self.assertEqual(self.reads.paths, [path])
        self.assertIn(sharing.__name__, message.getvalue())

    def test_inferred_values_that_depend_on_nearby_rows_come_from_the_original(self):
        """pandas infers types for groups of rows, and the copy has larger groups."""
        cases = {
            "copy": [("7", "8"), ("7", "0.5"), ("-0.5", "-1"), ("7", ""), ("", ""), ("1;2", "3;4")],
            "original": [
                ("7", "word"), ("word", "word"), ("True", "1"), ("True", "False"), ("1;2", ""), ("1;2", "3"),
                ("7", "inf"), ("7", str(2**64 - 1)), (str(2**53 + 1), "0.5"), (str(-2**63), ""),
                ("-0", "0.5"), ("0" * 17 + "12", "0.5"),
            ],
        }
        for source, pairs in cases.items():
            for first, later in pairs:
                with self.subTest(first=first, later=later):
                    path = self.write(*[first] * 200, *[later] * 100)
                    used = self.files_read(read_inferred, path)[-1]
                    self.assertEqual("original" if used == path else "copy", source)

    def test_uncertain_zeros_affect_only_inferred_reads_of_their_column(self):
        path = self.write("-0", "0.5")
        with self.share():
            paper._read_csv_selected(path, ["day"])
            read_text(path)
            read_inferred(path)
        self.assertEqual([file == path for file in self.reads.paths], [False, False, True])

    def test_text_keeps_every_character(self):
        values = ["NA", "", "-0", "007", "1.50", "true", "1e5", "nan"]
        path = self.write(*values)
        self.assertEqual(read_text(path)["value"].tolist(), values)
        self.assertNotIn(path, self.files_read(read_text, path))

    def test_typed_rows_keep_their_chunks(self):
        def read(path):
            types = {"day": "int64", "value": str}
            with pd.read_csv(path, usecols=COLUMNS, dtype=types, chunksize=4000) as chunks:
                return list(chunks)

        path = self.write(*["1;2"] * 4499, "", unused=500)
        self.assertEqual([len(chunk) for chunk in read(path)], [4000, 500])
        with patch.object(sharing, "_MIN_UNUSED_COLUMNS", 500):
            files = self.files_read(lambda path: paper._read_shared(path, COLUMNS, read, mode="typed"), path)
        self.assertNotIn(path, files)

    def test_unusual_layouts_are_left_to_pandas(self):
        plain = self.write("4", "5").read_bytes()
        path = self.root / "text in unused cells.csv"
        path.write_bytes(plain.replace(b",0,", b",it's + 1 (#2),", 1))
        self.assertNotIn(path, self.files_read(read_inferred, path))

        # The needed value 4 ends the first row.
        cases = {
            "quoted value": plain.replace(b",4\n", b',"4"\n'),
            "quoted separator": plain.replace(b",4\n", b',"4,5"\n'),
            "space in a needed cell": plain.replace(b",4\n", b", 4\n"),
            "null byte": plain.replace(b",4\n", b",4\0\n"),
            "byte that is not text": plain.replace(b",4\n", b",\xe9\n"),
            "extra cell": plain.replace(b",4\n", b",4,5\n"),
            "missing cell": plain.replace(b",4\n", b"\n"),
            "blank line": plain.replace(b",4\n", b",4\n\n"),
            "repeated name": plain.replace(b"unused_7,", b"value,"),
            "blank name": plain.replace(b"unused_7,", b","),
            "byte order mark": b"\xef\xbb\xbf" + plain,
            "carriage returns": plain.replace(b"\n", b"\r\n"),
            "no final line feed": plain[:-1],
        }
        for name, content in cases.items():
            with self.subTest(name):
                self.assertNotEqual(content, plain)
                path = self.root / f"{name}.csv"
                path.write_bytes(content)
                self.assertEqual(self.files_read(read_inferred, path), [path])

    def test_other_files_columns_and_pandas_releases_are_read_directly(self):
        plain = self.write("4", "5")
        compressed = self.root / "compressed.csv.gz"
        compressed.write_bytes(gzip.compress(plain.read_bytes()))
        cases = {
            "compressed file": (compressed, read_inferred),
            "few unused columns": (self.write("4", "5", name="narrow.csv", unused=UNUSED - 1), read_inferred),
            "column outside the plan": (plain, lambda path: paper._read_csv_selected(path, ["day", "unused_9"])),
            "no available column": (plain, lambda path: paper._read_csv_selected(path, ["absent"])),
            "missing column": (plain, lambda path: paper._read_csv_text(path, ["day", "absent"])),
        }
        for name, (path, read) in cases.items():
            with self.subTest(name):
                self.assertEqual(self.files_read(read, path), [path])
        with patch.object(pd, "__version__", "99.0.0"):
            self.assertEqual(self.files_read(read_inferred, plain), [plain])

    def test_files_with_the_same_name_keep_their_own_data(self):
        first = self.write("3", "4", name="first/run.csv")
        second = self.write("5", "6", name="second/run.csv")
        with self.share():
            for path, expected in ((first, [3, 4]), (second, [5, 6]), (first, [3, 4])):
                self.assertEqual(read_inferred(path)["value"].tolist(), expected)
            self.assertEqual(set(self.reads.paths), set(self.copies()))
            self.assertEqual(len(self.copies()), 2)

    def test_a_replaced_file_is_never_served_from_its_old_copy(self):
        path = self.write("3", "4")
        with self.share():
            self.assertEqual(read_inferred(path)["value"].tolist(), [3, 4])
            before = path.stat()
            other = self.write("5", "6", name="other.csv")
            os.utime(other, ns=(before.st_atime_ns, before.st_mtime_ns))
            os.replace(other, path)
            after = path.stat()
            self.assertEqual((after.st_size, after.st_mtime_ns), (before.st_size, before.st_mtime_ns))
            self.reads.paths.clear()
            for _ in range(2):
                self.assertEqual(read_inferred(path)["value"].tolist(), [5, 6])
            self.assertEqual(self.reads.paths, [path, path])
            self.assertEqual(self.copies(), [])
            with self.assertRaisesRegex(ValueError, "Source changed"):
                paper._shared_csv.get().verify_sources()

    def test_a_parseable_edit_with_unchanged_metadata_blocks_publication(self):
        path = self.write("3", "4", name="simulation_summary_123456.csv")
        original = path.read_bytes()
        snapshot = self.root / "calibration_summary_123456.txt"
        snapshot.write_text(
            f"Calibration Snapshot\nSimulation source CSV: {path}\nTarget year: 2025\n",
            encoding="ascii",
        )

        def render(paths, runs, agg, staged, csv_runs):
            self.assertEqual(read_inferred(path)["value"].tolist(), [3, 4])
            copy, = self.copies()
            fingerprint = sharing.source_fingerprint
            before = fingerprint(copy)
            self.override(sharing, "source_fingerprint", lambda p: before if p == copy else fingerprint(p))
            copy.write_bytes(copy.read_bytes().replace(b"0,3\n", b"0,7\n"))
            values = read_inferred(path)["value"].tolist()
            self.assertEqual(values, [7, 4])
            (staged / "index.html").write_text(str(values), encoding="ascii")
            return []

        with patch.object(paper, "_render_report", side_effect=render), redirect_stdout(StringIO()):
            with self.assertRaisesRegex(ValueError, "copy changed"):
                paper.main(["--out-dir", str(self.report), str(snapshot)])
        self.assertFalse(self.report.exists())
        self.assertEqual(path.read_bytes(), original)
        self.assertEqual(list(self.temporary.iterdir()), [])

    def test_a_missing_copy_blocks_publication_after_fallback_only_if_used(self):
        path = self.write("3", "4")
        for used in (True, False):
            with self.subTest(used=used), self.share():
                if used:
                    self.assertEqual(read_inferred(path)["value"].tolist(), [3, 4])
                else:
                    paper._read_csv_selected(path, ["unused_9"])
                copy, = self.copies()
                copy.unlink()
                self.assertEqual(read_inferred(path)["value"].tolist(), [3, 4])
                self.assertEqual(self.reads.paths[-1], path)
                if used:
                    with self.assertRaisesRegex(ValueError, "copy changed"):
                        paper._shared_csv.get().verify_sources()
                else:
                    paper._shared_csv.get().verify_sources()
        self.assertEqual(list(self.temporary.iterdir()), [])

    def test_a_file_that_changes_during_use_is_read_directly(self):
        path = self.write("3", "4")
        copy_cells = sharing._copy_cells

        def change_while_copying(*args):
            uncertain = copy_cells(*args)
            os.utime(path, (1, 1))
            return uncertain

        def change_while_reading(source):
            frame = pd.read_csv(source, usecols=COLUMNS)
            if source != path:
                os.utime(path, (2, 2))
            return frame

        with patch.object(sharing, "_copy_cells", change_while_copying), self.share():
            read_inferred(path)
            self.assertEqual(self.reads.paths, [path])
            self.assertEqual(self.copies(), [])
        self.reads.paths.clear()
        with self.share():
            paper._read_shared(path, COLUMNS, change_while_reading, mode="inferred")
        self.assertEqual([file == path for file in self.reads.paths], [False, True])

    def test_copies_are_deleted_when_rendering_fails_or_is_cancelled(self):
        path = self.write("3", "4")
        for error in (ValueError, KeyboardInterrupt):
            with self.subTest(error=error.__name__):
                with self.assertRaises(error), self.share():
                    read_inferred(path)
                    self.assertEqual(len(self.copies()), 1)
                    raise error
                self.assertIsNone(paper._shared_csv.get())
                self.assertEqual(list(self.temporary.iterdir()), [])

    def test_cancellation_is_not_retried(self):
        path = self.write("3", "4")
        attempts = []

        def cancel_copying(original, narrow, *args):
            narrow.write(b"partial")
            raise KeyboardInterrupt

        def cancel_reading(source):
            attempts.append(source)
            raise KeyboardInterrupt

        with patch.object(sharing, "_copy_cells", cancel_copying), self.share():
            self.assertRaises(KeyboardInterrupt, read_inferred, path)
            self.assertEqual(self.copies(), [])
        self.assertEqual(self.reads.paths, [])
        with self.share(), self.assertRaises(KeyboardInterrupt):
            paper._read_shared(path, COLUMNS, cancel_reading, mode="literal")
        self.assertEqual(len(attempts), 1)
        self.assertEqual(list(self.temporary.iterdir()), [])

    def test_without_enough_temporary_space_the_original_is_read(self):
        path = self.write("3", "4")

        def fill_disk(original, narrow, *args):
            narrow.write(b"partial")
            raise OSError(errno.ENOSPC, os.strerror(errno.ENOSPC))

        for change in (
            patch.object(sharing, "_copy_cells", side_effect=fill_disk),
            patch.object(sharing.shutil, "disk_usage", return_value=SimpleNamespace(free=0)),
        ):
            with self.subTest(change=change.attribute), change as attempt, self.share():
                self.reads.paths.clear()
                for _ in range(2):
                    self.assertEqual(read_inferred(path)["value"].tolist(), [3, 4])
                self.assertEqual(self.reads.paths, [path, path])
                self.assertEqual(self.copies(), [])
                self.assertEqual(attempt.call_count, 1)

    def test_no_copy_lies_beside_the_source_or_in_the_report(self):
        path = self.write("3", "4", name="data/wide.csv")
        inner = self.report / "inner"
        inner.mkdir(parents=True)
        before = sorted(self.root.rglob("*"))
        for folder in (path.parent, self.report, inner):
            with self.subTest(folder=folder.name):
                self.reads.paths.clear()
                with patch.object(tempfile, "tempdir", str(folder)), self.share():
                    read_inferred(path)
                    self.assertEqual(sorted(self.root.rglob("*")), before)
                self.assertEqual(self.reads.paths, [path])


if __name__ == "__main__":
    unittest.main()
