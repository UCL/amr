"""Schema and interpretation checks on synthetic, bounded calibration frames."""
from io import StringIO
from pathlib import Path
import unittest

import pandas as pd

from . import sti_treatment as sti
from .column_selector import get_required_columns
from .wide_csv import vector_columns


class StiReportTests(unittest.TestCase):
    def test_binding(self):
        header = (Path(__file__).resolve().parents[1] / "inputs/full-output-header.csv").read_text().strip().split(",")
        self.assertEqual(tuple(header[64854:64858]), sti.COLUMNS)
        self.assertEqual(tuple(header[3212:3274]), tuple(f"{d}_currently_on_drug" for d in sti.DRUGS))
        self.assertEqual(len(sti.DRUGS), 62)
        self.assertTrue(set(sti.COLUMNS) <= set(get_required_columns(header)))

    def test_window_is_counted_once_and_by_drug(self):
        blank = ";".join(["0"] * sti.WIDTH)
        frame = pd.DataFrame({name: [blank] * 1460 for name in sti.COLUMNS})
        self.assertEqual(list(vector_columns(frame)), list(sti.COLUMNS))
        frame["time_step"] = range(sti.LAST_DAY - 1459, sti.LAST_DAY + 1)
        frame["ceftriaxone_currently_on_drug"] = 0
        frame.loc[0, "ceftriaxone_currently_on_drug"] = 4
        v = [0] * sti.WIDTH
        v[:5] = [4, 2, 1, 1, 0]
        v[22] = 1
        i = 33 + sti.DRUGS.index("ceftriaxone")
        v[i], v[i+62], v[i+124] = 1, 1, 3
        frame.loc[1459, sti.COLUMNS[1]] = ";".join(map(str, v))
        out = StringIO()
        sti.write_summary(out, frame)
        text = out.getvalue()
        self.assertIn("Treated among symptomatic 50.00%", text)
        self.assertIn("1/4   25.00%", text)
        self.assertIn("n/a", text)
        self.assertRegex(text, r"ceftriaxone\s+1\s+1\s+3\s+25.00%")
        self.assertEqual(text.count("ceftriaxone"), 1)

    def test_invalid_counts_rejected(self):
        with self.assertRaises(ValueError):
            sti._counts("0;1", "syphilis")
        v = [0] * sti.WIDTH
        v[4] = 1
        with self.assertRaises(ValueError):
            sti._counts(";".join(map(str, v)), "syphilis")
