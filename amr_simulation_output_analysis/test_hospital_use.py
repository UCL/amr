"""Hospital reporting uses entries for totals and episodes for clinical checks."""
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import antibiotic_use, episode_pathways as ep, hospital_use as hospital
from . import make_paper_tables as paper
from .column_selector import get_required_columns
from .parse_calibration import aggregate, parse_file
from . import test_bloodstream as fixtures


def events():
    return {hospital.ORDINARY: 80, hospital.DRUG: 30, hospital.SEPSIS: 9}


def exposure():
    values = dict.fromkeys(antibiotic_use.BASE + antibiotic_use.NEW + antibiotic_use.DRUGS, 0)
    values.update(total_population=365000, number_in_hospital=660, inpatient_antibiotic_users=200,
                  inpatient_multiple_antibiotic_users=50, inpatient_antibiotic_drug_days=260,
                  currently_taking_drug_count=200, users_excluding_rifampicin=200,
                  taking_two_drugs_count=50, amoxicillin=200, ceftriaxone=50, gentamicin=10)
    return values


class HospitalReports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fixtures.BloodstreamTests.setUpClass()
        cls.organisms = fixtures.BloodstreamTests.organisms

    def cohort(self, symptomatic=5, admitted=2):
        cells = np.zeros((42, 10, len(ep.FIELDS)), dtype=np.int64)
        # One hospital acquisition and one asymptomatic case are not at
        # risk of first admission among symptomatic community episodes.
        row = cells[self.organisms.index("campylobacter_jejuni"), 6]
        row[0:3] = symptomatic+1, symptomatic, 2
        row[5:7] = 1, admitted
        row[15:17] = 1, admitted
        row[23:26] = admitted-1, 1, 1
        return ep.Cohort(tuple(self.organisms), cells, 365000, 8200000000)

    def test_schema_and_counters(self):
        header = fixtures.BloodstreamTests.header
        self.assertEqual(len(header), 64879)
        self.assertEqual(header[-3:-1], [hospital.ORDINARY, hospital.DRUG])
        self.assertTrue(set(hospital.COLUMNS) <= set(get_required_columns(header)))
        df = pd.DataFrame([events(), events()])
        self.assertEqual(hospital.totals(df), {k: 2*v for k, v in events().items()})
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            hospital.totals(df.drop(columns=[hospital.DRUG]))
        for value in (-1, 1.5, np.nan):
            with self.assertRaisesRegex(ValueError, "Invalid"):
                hospital.totals(df.assign(hospital_admissions_ordinary=value))

    def test_population_and_antibiotic_measures(self):
        rates = [value for _, value, _ in hospital.measures(events(), exposure(), 8200000000)]
        np.testing.assert_allclose(rates, [73.8, 900, 110, 80, 30, 3000/110, 902,
                                          660/3650, 660/365000*8200, 6, 20000/660, 1.3, 25])
        empty = {k: 0 for k in events()}
        data = dict.fromkeys(exposure(), 0)
        data["total_population"] = 365
        rates = [v for _, v, _ in hospital.measures(empty, data, 8200000000)]
        self.assertEqual(rates[2], 0)
        self.assertTrue(all(np.isnan(rates[k]) for k in (5, 9, 10, 11, 12)))

    def test_clinical_denominators_and_repeats(self):
        first = self.cohort()
        self.assertEqual(list(hospital.measurements(first)),
                         [(2, 5), (2, 4), (0, 0), (2, 4), (0, 0)])
        rows = hospital.comparisons([first, self.cohort(11, 1)])
        self.assertEqual(rows[1][3], 30)
        self.assertTrue(np.isnan(rows[2][3]))
        self.assertEqual(rows[3][1], [(2, 4), (1, 10)])

    def test_snapshot_round_trip_and_invalid_totals(self):
        buf = StringIO()
        hospital.write_summary(buf, events(), exposure(), self.cohort(), 8200000000)
        antibiotic_use.write_summary(buf, exposure(), 8200000000)
        with TemporaryDirectory() as folder:
            path = Path(folder) / "calibration_summary_123456.txt"
            path.write_text("Calibration Snapshot\n" + buf.getvalue(), encoding="utf8")
            snapshot = parse_file(path)
        self.assertEqual(snapshot["hospital_use"], events())
        self.assertIn("2 / 4", buf.getvalue())
        self.assertIn("Prior severe", buf.getvalue())
        self.assertEqual(aggregate([snapshot, snapshot])["hospital_use"], [events(), events()])
        with self.assertRaisesRegex(ValueError, "hospital utilisation"):
            aggregate([snapshot, {"meta": snapshot["meta"]}])
        with self.assertRaises(ValueError):
            hospital.parse([json.dumps(dict(events(), hospital_admissions_ordinary=-3))])
        with self.assertRaisesRegex(ValueError, "person-days"):
            hospital.write_summary(StringIO(), events(), dict(exposure(), total_population=1),
                                   self.cohort(), 8200000000)

    def test_sepsis_range_preserves_the_headline(self):
        frame = pd.DataFrame({"Metric": ["Incident cases of sepsis (millions)"],
                              "Simulation": [55.0], "Target": [70.0]})
        with patch.object(paper, "_save_figure") as save:
            paper.make_figure_1_calibration_headline_metrics({"headline_metrics": frame}, Path("."))
        fig = save.call_args.args[0]
        self.addCleanup(plt.close, fig)
        axis = fig.axes[0]
        self.assertEqual([bar.get_height() for bar in axis.patches], [55, 70])
        np.testing.assert_allclose(axis.collections[0].get_segments()[0][:, 1], [50, 100])
        self.assertIn("70 (50–100)", [label.get_text() for label in axis.texts])

    def test_figure_16_compares_cohorts_without_filling_missing_denominators(self):
        first = self.cohort()
        group = {"n_runs": 1, "episode_pathways": [first],
                 "hospital_use": [events()], "antibiotic_use": [exposure()]}
        with patch.object(paper, "_save_figure") as save:
            paper.make_figure_16_clinical_pathways(group, Path("."))
        fig = save.call_args.args[0]
        self.addCleanup(plt.close, fig)
        self.assertEqual(len(fig.axes), 2)
        self.assertEqual(
            fig.get_suptitle(),
            "Figure 16. Clinical course and outcomes of bacterial infections by bacterium, 2022–2025",
        )
        self.assertIn("n/a", [label.get_text() for label in fig.axes[1].texts])
        html = save.call_args.kwargs["extra_html"]
        for item in ("2 / 4", "Hospital utilisation", "50.00", "6.000", "1.300", "Urinary"):
            self.assertIn(item, html)
