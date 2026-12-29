"""Tests for the 2022–25 bone/joint observation vector."""
from io import StringIO
from pathlib import Path
import unittest

import pandas as pd

from . import bone_joint as bj
from .column_selector import get_required_columns
from .calibration_summary import _ordered_bacteria_slugs_from_columns
from .wide_csv import vector_columns


class BoneJointReportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        header = (Path(__file__).resolve().parents[1] / "inputs/full-output-header.csv").read_text().strip().split(",")
        cls.names = _ordered_bacteria_slugs_from_columns(pd.DataFrame(columns=get_required_columns(header)))
        cls.header = header

    def test_binding(self):
        self.assertEqual(self.header[64858], bj.COLUMN)
        self.assertIn(bj.COLUMN, get_required_columns(self.header))
        self.assertEqual(len(self.names), 42)
        self.assertEqual(self.names.index("staphylococcus_aureus"),
                         self.header.index("staphylococcus_aureus_currently_infected") - 89)
        self.assertEqual(bj.WIDTH, 150)

    def test_incident_cohort_and_calendar_courses(self):
        counts = [0] * bj.WIDTH
        counts[:7] = [5, 2, 20, 4, 2, 1, 1]
        counts[11:15] = [32, 35, 7, 1]
        counts[16], counts[19], counts[21] = 1, 1, 1
        counts[22], counts[36], counts[41] = 3, 3, 1
        counts[46 + self.names.index("staphylococcus_aureus")] = 2
        counts[46 + self.names.index("escherichia_coli")] = 3
        counts[88 + bj.DRUGS.index("cefazolin")] = 35
        frame = pd.DataFrame({
            "time_step": range(bj.LAST_DAY - 1459, bj.LAST_DAY + 1),
            "total_population": 25000,
            bj.COLUMN: ";".join(["0"] * bj.WIDTH),
        })
        frame.loc[1459, bj.COLUMN] = ";".join(map(str, counts))
        self.assertEqual(list(vector_columns(frame)), [bj.COLUMN])
        out = StringIO()
        bj.write_summary(out, frame, self.names)
        self.assertIn("per 100,000 person-years 5.00", out.getvalue())
        self.assertIn("share of episodes 40.00%", out.getvalue())
        self.assertIn("acquisitions 10.00%", out.getvalue())
        self.assertIn("Still open 1", out.getvalue())
        self.assertRegex(out.getvalue(), r"cefazolin +35 drug-days")
        partial = StringIO()
        bj.write_summary(partial, frame.iloc[1:], self.names)
        self.assertIn("require the complete", partial.getvalue())

    def test_invalid_observations(self):
        with self.assertRaises(ValueError):
            bj._counts("0;1")
        with self.assertRaises(ValueError):
            bj._counts("1;" + ";".join(["0"] * (bj.WIDTH - 1)))
