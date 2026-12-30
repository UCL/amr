"""Stage 5A(vi) calibration reporting, independent of a model run."""
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import carriage
from . import calibration_summary as summary
from . import make_paper_tables as paper
from .calibration_target_ranges import load_reference_ranges
from .parse_calibration import aggregate, parse_file
from .report_inputs import load_report_inputs


class CarriageReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.register = load_reference_ranges(load_report_inputs())

    def frame(self):
        # Day 1 opens with seven carriers but ends with only one. Four are
        # marker-positive at opening. The next day's opening value is zero.
        marker = carriage.MARKERS[0]
        return pd.DataFrame({
            "time_step": [0, 1, 2], "total_population": [11, 9, 8],
            "escherichia_coli_presence_microbiome": [7, 1, 3],
            marker.column: [0, 4, 0],
            "staphylococcus_aureus_presence_microbiome": [0, 0, 0],
            carriage.MARKERS[1].column: [0, 0, 0],
        }, index=[24, 12, 50])

    def test_align_first_day_to_preceding_close_and_distinguish_denominators(self):
        full = self.frame()
        window = full.iloc[1:]
        opening = carriage.opening_stocks(full, window)
        pct, days = summary._compute_microbiome_stats(
            window, opening, "escherichia_coli_presence_microbiome", carriage.MARKERS[0].column)
        self.assertEqual((pct, days), (50, 8))
        m = carriage.markers(window, opening)
        self.assertEqual((m["days"], m["omitted"], m["person_days"]), (2, 0, 20))
        self.assertEqual(carriage.rates([m], carriage.MARKERS[0]), [20])
        self.assertEqual(carriage.rates([m], carriage.MARKERS[1]), [0])
        self.assertEqual(carriage.rates([m], carriage.MARKERS[2]), [])
        # No first opening. Remove day one from both sides.
        cropped = carriage.markers(window, carriage.opening_stocks(window, window))
        self.assertEqual((cropped["person_days"], cropped["omitted"]), (9, 1))
        self.assertEqual(carriage.rates([cropped], carriage.MARKERS[0]), [0])

    def test_reject_gaps_and_overcounts(self):
        full = self.frame()
        with self.assertRaisesRegex(ValueError, "consecutive"):
            carriage.opening_stocks(full, full.iloc[[0, 2]])
        full.loc[12, carriage.MARKERS[0].column] = 8
        with self.assertRaisesRegex(ValueError, "exceeds start-of-day carriage"):
            carriage.markers(full, carriage.opening_stocks(full, full))

    def test_unmatched_carriage_contributes_only_to_b(self):
        rb = pd.DataFrame({
            "Class": ["x", "x", "y", "x", "y"], "Micro sim (%)": [50, 10, 0, 80, 90],
            "Carrier days": [10, 30, 20, 100, 0], "Inf days": [10, 0, 0, 10, 10],
            "Inf sim (%)": [15, np.nan, np.nan, 100, 50],
            "Flags": ["", "", "", "negligible potency", ""],
        })
        b, c, problems = paper._sf2_class_rows_from_runs([{"resistance_benchmarks": rb}])
        self.assertFalse(problems)
        self.assertEqual([(r["drug_class"], r["microbiome_resistance_percent"]) for r in b],
                         [("x", 20), ("y", 0)])
        self.assertEqual(len(c), 1)
        self.assertEqual((c[0]["microbiome_resistance_percent"], c[0]["infection_resistance_percent"]),
                         (50, 15))
        rb = rb.drop(columns=["Inf days", "Inf sim (%)"])
        only_b, only_c, _ = paper._sf2_class_rows_from_runs([{"resistance_benchmarks": rb}])
        self.assertEqual(only_b, b)
        self.assertFalse(only_c)

    def test_registry_is_separate_from_frozen_points(self):
        old = self.register.copy(deep=True)
        ranges = carriage.snapshot(self.register, None)["ranges"]
        self.assertEqual(len(ranges), 35)
        self.assertFalse(set(ranges) & carriage.NO_TARGET)
        self.assertEqual(ranges["streptococcus pneumoniae"], [20, 8, 40])
        self.assertEqual(ranges["clostridioides difficile"], [5, 1, 15])
        self.assertEqual(ranges["salmonella enterica serovar typhi"], [0.01, 0.005, 0.06])
        self.assertTrue(carriage.BETTER_SUPPORTED <= set(ranges))
        self.assertTrue(all(0 <= lo <= val <= hi <= 100 for val, lo, hi in ranges.values()))
        pd.testing.assert_frame_equal(self.register, old)

    def test_snapshot_round_trip_missing_and_zero(self):
        full = self.frame()
        m = carriage.markers(full, carriage.opening_stocks(full, full))
        data = carriage.snapshot(self.register, m)
        handle = StringIO()
        carriage.write_summary(handle, data)
        with TemporaryDirectory() as folder:
            path = Path(folder) / "calibration_summary_123456.txt"
            path.write_text("Calibration Snapshot\n" + handle.getvalue(), encoding="utf8")
            run = parse_file(path)
        self.assertEqual(run["carriage_review"], data)
        self.assertEqual(aggregate([run, run])["carriage_ranges"], data["ranges"])
        with self.assertRaisesRegex(ValueError, "different carriage"):
            aggregate([run, {"meta": run["meta"]}])
        fig, ax = plt.subplots()
        self.addCleanup(plt.close, fig)
        table = paper._sf2_panel_d(ax, [m, None])
        self.assertEqual(table["Population prevalence"].tolist(), ["20%", "0%", "Unavailable"])

    def test_figure5_annotation_and_descriptive_row(self):
        df = pd.DataFrame({"Bacteria": ["Streptococcus pneumoniae *", "Legionella pneumophila"],
                           "_tgt_med": [20, np.nan]})
        ranges = carriage.snapshot(self.register, None)["ranges"]
        bound = paper._carriage_comparison(df.copy(), "Bacteria", ranges)
        self.assertEqual(bound.loc[0, "_tgt_lo"], 8)
        self.assertTrue(pd.isna(bound.loc[1, "_tgt_lo"]))
        df.loc[0, "_tgt_med"] = 35
        with self.assertRaisesRegex(ValueError, "differ"):
            paper._carriage_comparison(df, "Bacteria", ranges)

    def test_population_any_resistance_has_an_approximation_label(self):
        frame = pd.DataFrame({"total_population": [10], "a_presence_microbiome_resistant": [2],
                              "b_presence_microbiome_resistant": [5]})
        row = summary._calculate_microbiome_resistance_table(frame, {"unit": "percent"}).iloc[0]
        self.assertIn("independence approximation", row["Metric"])
        self.assertAlmostEqual(row.Simulation, 60)
