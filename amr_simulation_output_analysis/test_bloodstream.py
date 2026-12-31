"""Checks for the paired acquisition and bloodstream cohort in the main CSV."""
from io import StringIO
from pathlib import Path
import unittest

import pandas as pd

from . import bloodstream as blood
from .calibration_summary import _ordered_bacteria_slugs_from_columns, _calculate_syndrome_incidence_table
from .column_selector import get_required_columns


class BloodstreamTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        root = Path(__file__).resolve().parents[1]
        cls.header = (root / "inputs/full-output-header.csv").read_text().strip().split(",")
        cls.organisms = _ordered_bacteria_slugs_from_columns(pd.DataFrame(columns=cls.header))

    def frame(self):
        days = range(blood.FIRST_DAY, blood.LAST_DAY + 1)
        empty = ";".join(["0"] * 42)
        data = {"time_step": days, "total_population": 25000, blood.COLUMN: "0;0",
                blood.ORGANISM_EVENTS: empty, **dict.fromkeys(blood.EVENT_COLUMNS, 0)}
        frame = pd.DataFrame(data)
        # Four UTIs, two with spread, and one primary systemic infection.
        events = [0] * 42
        events[5] = 5
        frame.loc[0, blood.ORGANISM_EVENTS] = ";".join(map(str, events))
        frame.loc[0, blood.EVENT_COLUMNS[0]] = 4
        frame.loc[0, blood.EVENT_COLUMNS[3]] = 1
        cells = [0] * 840
        cells[100:102] = [4, 2]
        cells[106:108] = [1, 1]
        frame.loc[len(days) - 1, blood.COLUMN] = ";".join(map(str, cells))
        return frame

    def test_reporting_uses_episode_counts_and_both_denominators(self):
        cohort = [*blood.EVENT_COLUMNS, blood.COLUMN]
        start = self.header.index(blood.EVENT_COLUMNS[0])
        self.assertEqual(self.header[start:start + len(cohort)], cohort)
        self.assertTrue(set(cohort).issubset(get_required_columns(self.header)))
        frame = self.frame()
        frame["syndrome_1_infection_acquisition_people_count"] = 1
        table = _calculate_syndrome_incidence_table(frame, 4)
        self.assertEqual(table.iloc[0, 1], 4.0)
        self.assertEqual(table.iloc[-1, 1], 5.0)
        out = StringIO()
        blood.write_summary(out, frame, self.organisms)
        lines = [s.split() for s in out.getvalue().splitlines() if s.startswith("escherichia coli")]
        self.assertEqual(lines[0][2:], ["1", "2", "3", "1.000", "2.000", "3.000"])
        self.assertEqual(lines[1][2], "66.67%")
        self.assertEqual(lines[1][5], "33.33%")
        self.assertEqual(lines[2][2:], ["UTI", "2/4", "(50.00%)"])
        self.assertNotIn("helicobacter pylori", out.getvalue())
        self.assertIn("n/a", out.getvalue())

    def test_incomplete_window_does_not_report_zeros(self):
        out = StringIO()
        blood.write_summary(out, self.frame().iloc[1:], self.organisms)
        self.assertIn("requires the complete", out.getvalue())

    def test_bad_vectors_or_margins_are_rejected(self):
        for slot, value in [(101, "5"), (107, "0"), (101, "-1"), (101, "1.5")]:
            frame = self.frame()
            cells = frame.iloc[-1][blood.COLUMN].split(";")
            cells[slot] = value
            frame.loc[len(frame) - 1, blood.COLUMN] = ";".join(cells)
            with self.assertRaises(ValueError):
                blood.counts(frame, self.organisms)
        for col, value in [(blood.EVENT_COLUMNS[0], 3), (blood.ORGANISM_EVENTS, ";".join(["0"] * 42))]:
            frame = self.frame()
            frame.loc[0, col] = value
            with self.assertRaises(ValueError):
                blood.counts(frame, self.organisms)
