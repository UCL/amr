"""Stage 5A(iv) ratios and round trips. These tests do not run the simulator."""
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from . import antibiotic_use as ab
from . import calibration_summary as summary
from .column_selector import get_required_columns
from .parse_calibration import aggregate, parse_file

ROOT = Path(__file__).resolve().parents[1]


class AntibioticUseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets = summary.CalibrationTargets.load(ROOT)
        cls.classes = cls.targets.drug_class_targets["classes"]

    def frame(self):
        # A has two concurrent inpatient drugs, B takes rifampicin alone.
        values = dict.fromkeys(ab.BASE + ab.NEW, 0)
        values.update({d + "_currently_on_drug": 0 for d in ab.DRUGS})
        values.update(total_population=10, number_in_hospital=2, inpatient_antibiotic_users=1,
                      inpatient_antibiotic_drug_days=2, inpatient_multiple_antibiotic_users=1,
                      currently_taking_drug_count=2, taking_two_drugs_count=1,
                      users_excluding_rifampicin=1, amoxicillin_currently_on_drug=1,
                      ceftriaxone_currently_on_drug=1, rifampicin_currently_on_drug=1)
        frame = pd.DataFrame(dict(time_step=range(ab.FIRST, ab.END), **values))
        frame.loc[0, ["new_drug_initiations_count", "antibiotic_course_starts"]] = [2, 3]
        return frame

    def test_schema_and_matched_denominators(self):
        header = (ROOT / "inputs/full-output-header.csv").read_text().strip().split(",")
        self.assertEqual(tuple(header[64872:64876]), ab.NEW)
        self.assertTrue(set(ab.BASE + ab.NEW).issubset(get_required_columns(header)))
        counts = ab.observations(self.frame(), self.classes)
        self.assertEqual(counts["antibiotic_course_starts"], 3)
        metrics = ab.measures(counts)
        self.assertEqual(metrics["Drugs per treated person-day, all"], 1.5)
        self.assertEqual(metrics["Drugs per treated person-day, excluding rifampicin"], 2)
        self.assertEqual(metrics["Inpatient days on antibiotics (%)"], 50)
        self.assertEqual(metrics["Multiple drugs among treated inpatient-days (%)"], 100)
        self.assertEqual(ab.share(counts, ab.AWARE["Access"]), 50)
        self.assertEqual(ab.share(counts, ab.AWARE["Watch"]), 50)
        self.assertEqual(sum(ab.share(counts, d) for d in ab.AWARE.values()), 100)
        self.assertAlmostEqual(ab.class_table(counts, self.classes).iloc[:, 1].sum(), 100)

    def test_missing_or_impossible_counts(self):
        frame = self.frame()
        self.assertIsNone(ab.observations(frame.iloc[1:], self.classes))
        with self.assertRaises(ValueError):
            ab.observations(frame.drop(columns=[ab.NEW[-1]]), self.classes)
        for name, bad in (("number_in_hospital", 0), ("inpatient_multiple_antibiotic_users", 2),
                          ("antibiotic_course_starts", 1), ("taking_two_drugs_count", 1.1)):
            with self.subTest(name=name), self.assertRaises(ValueError):
                ab.observations(frame.assign(**{name: bad}), self.classes)

    def test_zero_and_mixed_reports(self):
        with TemporaryDirectory() as name:
            path = Path(name) / "summary.txt"
            counts = dict.fromkeys(ab.BASE + ab.NEW + ab.DRUGS, 0)
            counts["total_population"] = 14600
            out = StringIO()
            ab.write_summary(out, counts, 8.2e9)
            path.write_text("Calibration Snapshot\n" + out.getvalue(), encoding="utf8")
            parsed = parse_file(path)
            self.assertEqual(parsed["antibiotic_use"], counts)
            self.assertTrue(np.isnan(ab.share(counts, ab.AWARE["Watch"])))
            self.assertEqual(aggregate([parsed, parsed])["antibiotic_use"], [counts, counts])
            with self.assertRaises(ValueError):
                aggregate([parsed, {"meta": parsed["meta"]}])

    def test_no_user_gate_or_class_penalty(self):
        item = next(x for x in self.targets.headline_metrics if x["key"] == "people_on_antibiotics_millions")
        headline = pd.DataFrame([dict(Metric=item["label"], Simulation=340, Target=100)])
        table = ab.class_table(ab.observations(self.frame(), self.classes), self.classes)
        result = summary._calculate_calibration_score(
            self.targets, headline, table, pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), {})
        self.assertNotIn(item["label"], result["gate_rows"].get("Gate", []))
        self.assertNotIn(item["label"], result["top_contributors"]["Target"].tolist())
        self.assertNotIn(summary.CALIBRATION_SCORE_BLOCK_LABELS["drug_usage"],
                         result["block_rows"]["Block"].tolist())
