"""Check CDI reporting, denominators, class order and complete-window gating."""
from io import StringIO
from pathlib import Path
import re
import unittest

import pandas as pd

from . import cdi
from .column_selector import get_required_columns
from .wide_csv import vector_columns


class CdiTests(unittest.TestCase):
    def test_binding(self):
        root = Path(__file__).resolve().parents[1]
        header = (root / "inputs/full-output-header.csv").read_text().strip().split(",")
        self.assertEqual(header[64859], cdi.COLUMN)
        self.assertIn(cdi.COLUMN, get_required_columns(header))
        self.assertEqual(cdi.WIDTH, 628)
        source = (root / "src/simulation/population.rs").read_text()
        table = source.split("impl DrugClass {")[1].split("pub fn drug_class_for_drug")[0]
        self.assertEqual(tuple(re.findall(r'DrugClass::\w+ => "([^"]+)"', table)), cdi.CLASSES)

    def test_incomplete_and_complete_window(self):
        f = pd.DataFrame({"time_step":range(cdi.LAST_DAY-1459,cdi.LAST_DAY+1),
                          "total_population":25000,"number_in_hospital":300,
                          cdi.COLUMN:"0;0", **{f"num_age_{a}":5000 for a in cdi.AGE}})
        a = [0]*cdi.WIDTH
        a[:8] = [10,8,2,1,0,4,6,8]
        a[8:12] = [1,1,3,1]
        a[12:16] = [1,0,1,1]
        a[16:20] = [2,2,2,1]
        a[20:22] = [1,1]
        a[48:50] = [7,2]
        a[56:58] = [3,1]
        a[77:82] = [0,0,4,5,1]
        a[82:84] = [1,1]
        a[90:96] = [5,1,2,1,6,2]
        for i in [96,96+2*cdi.N]:
            a[i]=8
            a[i+cdi.N]=3650000
        f.loc[1459,cdi.COLUMN] = ";".join(map(str,a))
        self.assertEqual(list(vector_columns(f)),[cdi.COLUMN])
        out = StringIO()
        cdi.write_summary(out, f)
        self.assertIn("Incidence 10.00",out.getvalue())
        self.assertIn("1/5 (20.00%)",out.getvalue())
        self.assertIn("2/6 (33.33%)",out.getvalue())
        self.assertRegex(out.getvalue(),r"Any antibiotic\s+8\s+3,650,000\s+80\.00")
        self.assertRegex(out.getvalue(),r"No antibiotic\s+2\s+32,850,000\s+2\.22")
        short=StringIO()
        cdi.write_summary(short, f.iloc[1:])
        self.assertIn("require a complete",short.getvalue())

    def test_bad_totals(self):
        with self.assertRaises(ValueError):
            cdi.counts("0;0")
        with self.assertRaises(ValueError):
            cdi.counts("1;" + ";".join(["0"]*(cdi.WIDTH-1)))
