"""Small in-memory checks, with no simulation or performance run."""
from io import StringIO
from pathlib import Path
import unittest
import pandas as pd

from . import external_treatment as ext
from .column_selector import get_required_columns
from .calibration_summary import CalibrationTargets

ROOT = Path(__file__).resolve().parents[1]


class ExternalReportingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.classes = CalibrationTargets.load(ROOT).drug_class_targets["classes"]
        cls.header = (ROOT / "inputs/full-output-header.csv").read_text().strip().split(",")

    def frame(self):
        # Patient A receives rifampicin alone. B receives amoxicillin for
        # two reasons plus eradication-only clarithromycin. C receives the
        # same levofloxacin under two external indications.
        row = dict.fromkeys(self.header[64804:64854], 0)
        for group in self.classes:
            row.update({d + "_currently_on_drug": 0 for d in group["drugs"]})
        for drug in ["amoxicillin", "rifampicin", "clarithromycin", "levofloxacin"]:
            row[drug + "_currently_on_drug"] = 1
            row["external_only_drug_days_" + drug] = int(drug != "amoxicillin")
        row.update(currently_taking_drug_count=3, ordinary_users=1,
                   external_only_users=2, ordinary_and_external_users=1,
                   users_excluding_rifampicin=2, users_excluding_rifampicin_and_h_pylori=2,
                   h_pylori_on_treatment=2, rr_tb_on_treatment=1, ds_tb_on_treatment=1,
                   h_pylori_drug_days_amoxicillin=1, h_pylori_drug_days_clarithromycin=1,
                   h_pylori_drug_days_levofloxacin=1, rr_tb_drug_days_levofloxacin=1,
                   ds_tb_drug_days_rifampicin=1)
        return pd.DataFrame([row])

    def test_header_and_projection(self):
        self.assertEqual(len(self.header), 64879)
        self.assertEqual(len(set(self.header[64804:64854])), 50)
        self.assertTrue(set(self.frame().columns) <= set(get_required_columns(self.header)))

    def test_shared_components_count_once_and_survive_source_filters(self):
        frame = self.frame()
        totals, shares = ext.exposure_tables(frame, self.classes)
        self.assertEqual(totals["People/day"].tolist(), [3, 1, 2, 2])
        self.assertEqual(totals["Drug-days/day"].tolist(), [4, 1, 3, 2])
        for value in shares.sum():
            self.assertAlmostEqual(value, 100)
        out = StringIO()
        ext.write_summary(out, frame, self.classes)
        self.assertIn("Drug-days", out.getvalue())
        self.assertIn("undefined", out.getvalue())

    def test_invalid_overlap_is_rejected(self):
        with self.assertRaises(ValueError):
            ext.exposure_tables(self.frame().assign(ordinary_users=2), self.classes)
