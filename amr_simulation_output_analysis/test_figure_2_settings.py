"""Figures 2A and 2B use each run's own daily care-setting counts."""

from io import BytesIO
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import numpy as np
import pandas as pd

from . import make_paper_tables as paper

FIRST_DAY = (2022 - 1930) * 365
WINDOW = range(FIRST_DAY, FIRST_DAY + 4 * 365)
ECOLI = "Escherichia coli"
PENICILLINS = "Penicillins (J01C)"
QUINOLONES = "Quinolones (J01M)"
MAKERS = {
    "hospital": paper.make_figure_2a_hospital_resistance_fit,
    "community": paper.make_figure_2b_community_resistance_fit,
}
STEMS = {
    "hospital": "Figure_2A__hospital_resistance_fit_by_bacteria_drug_class",
    "community": "Figure_2B__community_resistance_fit_by_bacteria_drug_class",
}


def counts(setting, infected, bacterium="escherichia_coli", **positive):
    """Name one bacterium's daily counts as the simulation CSV does."""
    columns = {f"{bacterium}_currently_infected_{setting}_count": infected}
    for drug, value in positive.items():
        columns[f"{bacterium}_infected_with_any_r_positive_{setting}_{drug}"] = value
    return columns


def write_run(folder, run_id, daily, *, schema=17, days=WINDOW, ignored=()):
    """Write a summary stub beside its CSV. Every baseline day repeats the same counts."""
    identity = ["simulation_summary_schema_version", "run_id", "time_step", "policy_option"]
    values = ",".join(map(str, daily.values()))
    lines = [",".join([*identity, *daily])]
    lines += [f"{schema},{run_id},{day},0,{values}" for day in days]
    lines += [
        f"{schema},{run_id},{day},{policy}," + ",".join("7" * len(daily))
        for day, policy in ignored
    ]
    csv_path = folder / f"simulation_summary_{run_id}.csv"
    csv_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    summary = folder / f"calibration_summary_{run_id}.txt"
    summary.write_text(
        f"Calibration Snapshot\nSimulation source CSV: {csv_path.name}\n", encoding="utf-8",
    )
    return summary, csv_path


def summary_run(summary, *rows):
    return {"meta": {"source_file": str(summary)}, "resistance_benchmarks": pd.DataFrame(rows)}


def row(drug, cls, target, bacterium=ECOLI):
    # The all-setting value of 77 belongs to the summary. No setting figure may show it.
    return {
        "Bacteria": bacterium, "Class": cls, "Drug": drug, "Inf sim (%)": 77.0,
        "Inf target (%)": target, "Inf days": 1000, "Flags": "",
    }


class Figure2SettingTests(unittest.TestCase):
    def test_each_run_uses_its_own_csv_and_only_the_named_setting(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            first, first_csv = write_run(
                folder, 123456,
                counts("hospital", 10, amoxicillin=4, ciprofloxacin=1)
                | counts("community", 90, amoxicillin=9, ciprofloxacin=18),
                # A day before the window and another policy must not be counted.
                ignored=[(FIRST_DAY - 1, 0), (FIRST_DAY, 2)],
            )
            second, second_csv = write_run(
                folder, 654321,
                counts("hospital", 20, amoxicillin=12, ciprofloxacin=4)
                | counts("community", 80, amoxicillin=16, ciprofloxacin=8),
            )
            unmatched = folder / "calibration_summary_222222.txt"
            unmatched.write_text(
                "Calibration Snapshot\nSimulation source CSV: simulation_summary_222222.csv\n",
                encoding="utf-8",
            )
            runs = [
                summary_run(first, row("amoxicillin", PENICILLINS, 50)),
                summary_run(second, row("ciprofloxacin", QUINOLONES, 30)),
                summary_run(unmatched, row("amoxicillin", PENICILLINS, 50)),
            ]
            # The CSV order differs from the summary order. Small batches split the window.
            csvs = [second_csv, first_csv]
            expected = {"hospital": (40, 20), "community": (10, 10)}
            for setting, (penicillins, quinolones) in expected.items():
                with self.subTest(setting=setting):
                    with (
                        mock.patch.object(paper, "_F2_SETTING_BATCH_CELLS", 700),
                        mock.patch.object(paper, "_render_resistance_panel", create=True) as panel,
                    ):
                        MAKERS[setting](
                            {"n_runs": 3}, folder / "out", csvs, runs=runs, summary_mode="mean_ci",
                        )
                    (table, _), options = panel.call_args
                    values = table.set_index("Class")[["sim", "target", "n_runs"]]
                    self.assertEqual(values.loc[PENICILLINS].tolist(), [penicillins, 50, 1])
                    self.assertEqual(values.loc[QUINOLONES].tolist(), [quinolones, 30, 1])
                    self.assertEqual(options["stem"], STEMS[setting])
                    self.assertEqual(options["organisms"], [ECOLI])
                    self.assertIn("All-setting review-informed estimates", options["title"])
                    notes = " ".join(options["notes"])
                    self.assertIn("Contributing runs: 2 of 3.", notes)
                    self.assertIn(f"not {setting}-specific", notes)
                    self.assertIn("calibration_summary_222222.txt", notes)
            # The shared renderer owns every file of a measured figure.
            self.assertFalse((folder / "out").exists())

    def test_observed_zero_undefined_and_absent_values_stay_distinct(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            summary, csv_path = write_run(
                folder, 123456,
                counts("hospital", 5, amoxicillin=0)
                | counts("hospital", 0, "klebsiella_pneumoniae", amoxicillin=0)
                # The CSV names this bacterium differently from the summary.
                | counts("hospital", 4, "p_stuartii", amoxicillin=1),
            )
            source = summary_run(
                summary,
                row("amoxicillin", PENICILLINS, 30),
                row("amoxicillin", PENICILLINS, 40, "Klebsiella pneumoniae"),
                row("amoxicillin", PENICILLINS, 20, "Providencia stuartii"),
                row("meropenem", "Carbapenems (J01DH)", 5),
            )
            with mock.patch.object(paper, "_render_resistance_panel", create=True) as panel:
                paper.make_figure_2a_hospital_resistance_fit(
                    {}, folder / "out", [csv_path], runs=[source],
                )
        (table, _), options = panel.call_args
        # The observed zero is a value. No person-days and no column are not zeros.
        self.assertEqual(
            table[["Bacteria", "Class", "sim", "target"]].values.tolist(),
            [[ECOLI, PENICILLINS, 0, 30], ["Providencia stuartii", PENICILLINS, 25, 20]],
        )
        self.assertEqual(options["organisms"], [ECOLI, "Providencia stuartii"])
        notes = " ".join(options["notes"])
        self.assertIn("measured values: 2; observed zeros among them: 1; ", notes)
        self.assertIn("person-days: 1; pairs absent from the CSV: 1.", notes)

    def test_daily_counts_beyond_64_bit_totals_are_summed_exactly(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            # 1,460 days of 2**63 wrap to zero in 64-bit arithmetic.
            summary, csv_path = write_run(
                folder, 123456, counts("hospital", 2**63, amoxicillin=2**62),
            )
            source = summary_run(summary, row("amoxicillin", PENICILLINS, 30))
            with mock.patch.object(paper, "_render_resistance_panel", create=True) as panel:
                paper.make_figure_2a_hospital_resistance_fit(
                    {}, folder / "out", [csv_path], runs=[source],
                )
        self.assertEqual(panel.call_args.args[0]["sim"].tolist(), [50])

    def test_unmeasured_runs_are_explained_and_write_no_chart_or_comparison(self):
        valid = counts("hospital", 3, amoxicillin=1)
        cases = [
            ("schema 17 is required", valid, {"schema": 5}),
            ("each day of 2022–2025", valid, {"days": WINDOW[:-1]}),
            ("each day of 2022–2025", valid, {"ignored": [(FIRST_DAY, 0)]}),
            ("missing or invalid count", counts("hospital", "1.5", amoxicillin=1), {}),
            ("missing or invalid count", counts("hospital", "", amoxicillin=0), {}),
            ("missing or invalid count", counts("hospital", 3, amoxicillin=-1), {}),
            ("out-of-range count", counts("hospital", 2**64, amoxicillin=1), {}),
            ("amoxicillin exceeds", counts("hospital", 3, amoxicillin=4), {}),
            (
                "no hospital count columns",
                {
                    "escherichia_coli_currently_infected": 3,
                    "escherichia_coli_infected_with_any_r_positive_amoxicillin": 1,
                },
                {},
            ),
        ]
        for reason, daily, options in cases:
            with self.subTest(reason=reason, options=sorted(options)), TemporaryDirectory() as tmp:
                folder = Path(tmp)
                summary, csv_path = write_run(folder, 123456, daily, **options)
                source = summary_run(summary, row("amoxicillin", PENICILLINS, 50))
                with mock.patch.object(paper, "_render_resistance_panel", create=True) as panel:
                    paper.make_figure_2a_hospital_resistance_fit(
                        {}, folder / "out", [csv_path], runs=[source],
                    )
                panel.assert_not_called()
                figures = folder / "out" / paper.FIGURES_DIRNAME
                page = figures / f"{STEMS['hospital']}.html"
                self.assertEqual(list(figures.iterdir()), [page])
                html = page.read_text(encoding="utf-8")
                self.assertIn('name="amr-report-status" content="no-eligible-runs"', html)
                self.assertIn(reason, html)
                self.assertNotIn("<img", html)

    def test_each_figure_explains_missing_summaries_or_csvs(self):
        cases = [
            (None, "resistance benchmarks of each calibration summary"),
            ([summary_run("absent.txt")], "No simulation CSV was found"),
        ]
        for setting, make in MAKERS.items():
            for runs, reason in cases:
                with self.subTest(setting=setting, reason=reason), TemporaryDirectory() as tmp:
                    with mock.patch.object(paper, "_render_resistance_panel", create=True) as panel:
                        make({"n_runs": 2}, Path(tmp), [], runs=runs)
                    panel.assert_not_called()
                    figures = Path(tmp) / paper.FIGURES_DIRNAME
                    page = figures / f"{STEMS[setting]}.html"
                    self.assertEqual(list(figures.iterdir()), [page])
                    html = page.read_text(encoding="utf-8")
                    label = paper._F2_SETTING_FIGURES[setting]["label"]
                    self.assertIn('name="amr-report-status" content="unavailable"', html)
                    self.assertIn(f"{label} is unavailable. ", html)
                    self.assertIn(reason, html)


class SettingImageTests(unittest.TestCase):
    def test_equal_tables_keep_each_settings_own_raster_and_vector(self):
        """Settings can have identical observations and still need different captions."""
        data = pd.DataFrame([dict(
            Bacteria=ECOLI, Class=PENICILLINS, sim=0., lo=None, hi=None, target=32., n_runs=1,
            paired_drugs="Ampicillin", simulation_only=0., simulation_runs=1,
        )])
        reference = {}
        with TemporaryDirectory() as folder:
            for i, order in enumerate((("hospital", "community"), ("community", "hospital"))):
                root = Path(folder) / str(i)
                for setting in order:
                    figure = paper._F2_SETTING_FIGURES[setting]
                    paper._render_resistance_panel(
                        data, root, stem=figure["stem"], title=figure["title"],
                        description=figure["label"] + " " + setting, organisms=[ECOLI],
                    )
                files = root / "Figures"
                tables = [(files / f"{STEMS[name]}_comparisons.csv").read_bytes() for name in order]
                self.assertEqual(tables[0], tables[1])
                for setting in order:
                    stem = STEMS[setting]
                    png = (files / f"{stem}.png").read_bytes()
                    self.assertEqual(png, reference.setdefault(setting, png))
                    caption = paper._F2_SETTING_FIGURES[setting]["label"] + " " + setting
                    self.assertIn(caption, (files / f"{stem}.svg").read_text(encoding="utf-8"))
        self.assertNotEqual(reference["hospital"], reference["community"])


class SettingWindowTests(unittest.TestCase):
    keys = {("escherichia_coli", "amoxicillin")}

    def setUp(self):
        folder = Path(self.enterContext(TemporaryDirectory()))
        self.path = folder / "simulation_summary_123456.csv"
        self.values = (
            counts("hospital", 2**63, amoxicillin=2**62)
            | counts("community", 9, amoxicillin=1)
        )
        self.header = ",".join([
            "time_step", "simulation_summary_schema_version", "policy_option", "run_id", *self.values,
        ])
        cells = ",".join(map(str, self.values.values()))
        self.rows = [f"{day},17,0,123456,{cells}" for day in reversed(WINDOW)]

    def save(self, rows):
        self.path.write_bytes(("\n".join([self.header, *rows]) + "\n").encode("ascii"))

    def read(self, setting="hospital"):
        return paper._f2_setting_person_days(self.path, setting, self.keys)

    def test_typed_totals_validate_each_day_and_choose_the_matching_denominator(self):
        columns = ["identity", "a", "b", "b_drug_1", "a_drug_1", "b_drug_2"]
        days = pd.DataFrame([["x", 1, 6, 4, 1, 2], ["y", 4, 2, 2, 3, 2]], columns=columns)
        slots = np.array([1, 0, 1])
        self.assertEqual(paper._daily_count_totals(days, columns, 1, slots), [5, 8, 6, 4, 4])
        # A positive count exceeding one day's denominator can still fit the pooled total.
        days.loc[0, "a_drug_1"] = 2
        self.assertIsNone(paper._daily_count_totals(days, columns, 1, slots))

    def test_typed_tallies_use_python_integers_across_batches(self):
        # Each 64-row subtotal fits int64. The four-year total does not.
        positive = 10**17
        self.save([row.replace(str(2**63), str(positive)).replace(str(2**62), str(positive)) for row in self.rows])
        with (
            mock.patch.object(paper, "_F2_SETTING_BATCH_CELLS", 6 * 64),
            mock.patch.object(paper, "_f2_setting_exact_counts", side_effect=AssertionError("literal path")),
        ):
            infected, resistant = self.read()
        self.assertEqual(list(infected.values()), [positive * len(WINDOW)])
        self.assertEqual(list(resistant.values()), [positive * len(WINDOW)])

    def test_native_count_tokens_match_the_literal_reader_at_the_unsigned_boundary(self):
        for dtype in (object, str):
            with self.subTest(dtype=dtype):
                def counts_for(*items):
                    tokens = pd.Series(items, dtype=dtype, name="daily")
                    return paper._f2_setting_exact_counts(tokens)

                values = counts_for("0", "00000000000000000004", str(2**64 - 1))
                self.assertEqual(values, [0, 4, 2**64 - 1])
                self.assertTrue(all(type(value) is int for value in values))
                with self.assertRaisesRegex(ValueError, "out-of-range count in daily"):
                    counts_for(str(2**64))
                # Validate the entire column before reporting its first overflow.
                for invalid in ("", "⁴", "٤", "0" * 21, " 5", "5.0", "+5", "-0", None):
                    with self.assertRaisesRegex(ValueError, "missing or invalid count in daily"):
                        counts_for(str(2**64), invalid)

    def test_windows_path_and_handle_use_the_same_creation_timestamp(self):
        fields = dict(st_dev=1, st_ino=2, st_size=3, st_mtime_ns=4, st_birthtime_ns=5)
        path = mock.Mock(**fields, st_ctime_ns=5)
        handle = mock.Mock(**fields, st_ctime_ns=9)
        with mock.patch.object(paper.os, "name", "nt"):
            self.assertEqual(paper._f2_file_identity(path), paper._f2_file_identity(handle))
            handle.st_mtime_ns += 1
            self.assertNotEqual(paper._f2_file_identity(path), paper._f2_file_identity(handle))
        with mock.patch.object(paper.os, "name", "posix"):
            self.assertEqual(paper._f2_file_identity(handle)[-1], 9)

    def test_one_index_for_both_settings_keeps_exact_counts_and_reloads_changed_files(self):
        self.save(self.rows + ["0,17,0,123456,0,0,0,0", f"{FIRST_DAY},17,2,123456,0,0,0,0"])
        with (
            mock.patch.object(paper, "_f2_setting_window", wraps=paper._f2_setting_window) as scan,
            paper._stable_report_sources([(self.path, None)]),
            mock.patch.object(pd, "read_csv", side_effect=AssertionError("full scan")),
        ):
            self.assertEqual(self.read(), ({"escherichia_coli": len(WINDOW) * 2**63},
                                           {next(iter(self.keys)): len(WINDOW) * 2**62}))
            self.assertEqual(self.read("community"), ({"escherichia_coli": len(WINDOW) * 9},
                                                      {next(iter(self.keys)): len(WINDOW)}))
        scan.assert_called_once()
        self.save(self.rows[:-1])
        with self.assertRaisesRegex(ValueError, "each day"):
            self.read()

    def test_an_unchanged_stamp_cannot_reuse_the_previous_reports_window(self):
        with mock.patch.object(paper, "_f2_file_identity", return_value=(0,) * 5):
            self.save([*self.rows, self.rows[0].replace(",17,0,", ",17,1,")])
            with paper._stable_report_sources([(self.path, None)]):
                self.read()
            self.save([*self.rows, self.rows[0]])
            with paper._stable_report_sources([(self.path, None)]), self.assertRaisesRegex(ValueError, "each day"):
                self.read()
            self.assertIsNone(paper._daily_index.get())

    def test_first_duplicate_precedes_a_later_bad_row(self):
        self.save([self.rows[0], self.rows[0], "invalid,row"])
        with self.assertRaisesRegex(ValueError, "each day"):
            self.read()

    def test_daily_read_failure_or_interruption_is_never_retried(self):
        self.save(self.rows)
        for error in (OSError, RuntimeError, MemoryError, KeyboardInterrupt, SystemExit):
            with (
                self.subTest(error=error),
                self.path.open("rb") as source,
                mock.patch.object(Path, "open", return_value=source),
                mock.patch.object(source, "readline", side_effect=[(self.header + "\n").encode(), error("stopped")]),
                paper._stable_report_sources([(self.path, None)]),
                self.assertRaisesRegex(error, "stopped"),
            ):
                self.read()
            self.assertIsNone(paper._daily_index.get())

    def test_wide_quoted_rows_are_projected_before_batching(self):
        header = ("day", *(f"unused{i}" for i in range(4096)), "total")
        data = (",".join(header) + '\r\n"7",' + '"a,b",' * 4096 + '"001"\r\n8,2\r\n"open')
        rows = paper._f2_setting_records(BytesIO(data.encode()), header, [len(header) - 1, 0])
        self.assertEqual(next(rows), ("001", "7"))
        # The short record must fail before the unterminated quote after it.
        with self.assertRaisesRegex(ValueError, "row width"):
            next(rows)

    def test_invalid_rows_at_the_end_cannot_be_hidden_by_a_complete_window(self):
        first, last = self.rows[0], self.rows[-1]
        invalid = [
            ("each day", self.rows + [first]),
            ("one valid baseline run ID", [*self.rows[:-1], last.replace("123456", "999999")]),
            ("invalid model days", [*self.rows, "bad,17,0,123456,0,0,0,0"]),
            ("row width", [*self.rows, "0,17,0,123456,0,0,0"]),
            ("invalid policy", [*self.rows, "0,17,x,123456,0,0,0,0"]),
            ("exceeds", [*self.rows[:-1], f"{FIRST_DAY},17,0,123456,0,1,0,0"]),
            ("missing or invalid count", [*self.rows[:-1], f"{FIRST_DAY},17,0,123456,,1,0,0"]),
            ("schema 17", [*self.rows[:-1], f"{FIRST_DAY},5,0,123456,0,0,0,0"]),
        ]
        for reason, rows in invalid:
            with self.subTest(reason=reason):
                self.save(rows)
                with self.assertRaisesRegex(ValueError, reason):
                    self.read()

    def test_duplicate_columns_are_rejected_and_quoted_rows_use_the_original_reader(self):
        self.save([line.replace(",9,1", ',"9",1') for line in self.rows])
        self.assertEqual(self.read("community")[1], {next(iter(self.keys)): len(WINDOW)})
        self.header += "," + next(iter(self.values))
        self.save([line + ",0" for line in self.rows])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.read()

    def test_quoted_input_checks_the_whole_row_and_literal_count(self):
        quoted = [line.replace(",9,1", ',"9",1') for line in self.rows]
        for reason, last in (
            ("missing or invalid count", quoted[-1][:-1] + "1\x00x"),
            ("row width", quoted[-1] + ",0"),
            ("invalid policy", quoted[-1].replace(",17,0,", ",17,bad,")),
        ):
            with self.subTest(reason=reason):
                self.save([*quoted[:-1], last])
                with self.assertRaisesRegex(ValueError, reason):
                    self.read("community")

    def test_file_changed_after_the_index_is_rejected(self):
        self.save(self.rows)
        original = paper._f2_setting_batches

        def changed(*args):
            self.save(self.rows + [self.rows[-1]])
            yield from original(*args)

        with mock.patch.object(paper, "_f2_setting_batches", changed):
            with self.assertRaisesRegex(ValueError, "source changed"):
                self.read()

    def test_a_negative_integer_count_is_not_accepted_as_unsigned(self):
        with self.assertRaisesRegex(ValueError, "invalid count"):
            paper._f2_setting_exact_counts(pd.Series([2, -1], dtype="int64", name="daily"))

    def test_mixed_blocks_preserve_exact_totals_through_the_unsigned_limit(self):
        infected = [str(10**18 - 1), "000000000000000007", "120", "9"]
        positive = [str(10**18 - 2), "7", "0", "09"]
        cells = [
            [day, 17, 0, 123456, infected[day % 4], positive[day % 4], 9, 1] for day in WINDOW
        ]

        def check():
            self.save([",".join(map(str, row)) for row in cells])
            # The totals pass 64 bits, so add them as Python integers here too.
            totals = [sum(int(row[column]) for row in cells) for column in (4, 5)]
            self.assertEqual(self.read(), (
                {"escherichia_coli": totals[0]}, {next(iter(self.keys)): totals[1]},
            ))

        check()
        cells[700][4] = 2**64 - 1
        with mock.patch.object(paper, "_F2_SETTING_BATCH_CELLS", 600):
            check()
        cells[700][4] = 2**64
        with self.assertRaisesRegex(ValueError, "out-of-range"):
            check()

    def test_indexed_counts_never_retry_a_transient_bad_row(self):
        row = b"1,17,0,99,3,2\n"
        for bad, reason in ((row[:-1], "source changed"), (row[:-1] + b",", "source changed"),
                            (row.replace(b",3,", b",33"), "row width"), (row.replace(b",2", b",x"), "invalid count")):
            self.save(self.rows)
            stamp = paper._f2_file_identity(self.path.stat())
            header = ("day", "schema", "policy", "id", "x", "y")
            with self.subTest(reason=reason), self.path.open("rb") as source:
                with (
                    mock.patch.object(Path, "open", return_value=source),
                    mock.patch.object(source, "read", side_effect=[bad, row]) as read,
                    self.assertRaisesRegex(ValueError, reason),
                ):
                    chunk, = paper._f2_setting_batches(self.path, stamp, header, [(0, len(row))], header, 1, 4)
                    paper._f2_setting_exact_counts(chunk["y"])
                read.assert_called_once_with(len(row))

    def test_rows_edited_behind_the_same_metadata_are_read_again_and_checked(self):
        self.save(self.rows)
        content = self.path.read_bytes()
        edits = {
            b",9,x\n": "invalid count", b",,,1\n": "row width", b",991\n": "row width",
            b"\n9,1\n": "row width", b",9,1,": "source changed", b",8,\xe9\n": "ascii",
        }
        # Within one report the window is shared, but every selected cell
        # must still be read and checked again by each consumer.
        with (
            mock.patch.object(paper, "_f2_file_identity", return_value=(0,) * 5),
            paper._stable_report_sources([(self.path, None)]),
        ):
            self.assertEqual(self.read("community")[0], {"escherichia_coli": 9 * len(WINDOW)})
            self.path.write_bytes(content[:-5] + b",8,1\n")
            self.assertEqual(self.read("community")[0], {"escherichia_coli": 9 * len(WINDOW) - 1})
            for edit, reason in edits.items():
                with self.subTest(edit=edit), self.assertRaisesRegex(ValueError, reason):
                    self.path.write_bytes(content[:-5] + edit)
                    self.read("community")


if __name__ == "__main__":
    unittest.main()
