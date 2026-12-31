"""The same display estimates must reach the plot, tables and portable reports."""
import unittest
from pathlib import Path
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import make_paper_tables as paper, reviewed_targets as review
from . import pathway_figures, target_references


class ReconciliationTests(unittest.TestCase):
    def setUp(self):
        self.base = paper.load_reference_ranges(paper.load_report_inputs())
        self.agg = {"meta": {"summary_reference_set": "amr.v3.summary.v2"},
                    "calibration_target_ranges": self.base}

    def test_verified_inputs_and_units(self):
        frozen = self.base.copy()
        display = review.display_register(self.base)
        pd.testing.assert_frame_equal(self.base, frozen)
        self.assertFalse(display.duplicated(["target_family", "target_key"]).any())
        self.assertTrue((display.plausible_lower <= display.central_value).all())
        self.assertTrue((display.central_value <= display.plausible_upper).all())
        for rows in (review.INCIDENCE, review.DEATHS, review.HEADLINE, review.HOSPITAL):
            for ref in rows.values():
                self.assertTrue(set(ref.sources.split()) <= target_references.SOURCES.keys())
        estimates = pathway_figures.incidence_references(display)
        self.assertEqual(len(review.HOSPITAL), 40)
        self.assertTrue(all(0 <= r.low <= r.point <= r.high <= 100 for r in review.HOSPITAL.values()))
        self.assertTrue(set(review.HOSPITAL).issubset({k.replace("_", " ") for k in estimates}))
        np.testing.assert_allclose(estimates["escherichia_coli"][:3], [11, 4, 25])
        np.testing.assert_allclose(estimates["invasive_non-typhoidal_salmonella_spp."][:3], [.007, .003, .02])
        self.assertEqual(round(sum(estimates[key.replace(" ", "_")][0] for key in review.HOSPITAL)), 35)
        classes = display.loc[display.target_family == "drug_class_share"]
        self.assertAlmostEqual(classes.central_value.sum(), 100)
        self.assertEqual(classes.loc[classes.target_key.str.startswith("Rifamy"), "central_value"].item(), 3)

    def test_raw_point_is_checked_before_paper_substitution(self):
        frame = pd.DataFrame({"name": ["Acinetobacter baumannii"], "_tgt_med": [.452]})
        def render():
            return paper._display_ranges(frame, "name", self.agg, "infection_deaths")
        fields = ["_tgt_med", "_tgt_lo", "_tgt_hi"]
        np.testing.assert_allclose(render()[fields], [[.340, .298, .449]])
        self.agg["custom_target_ranges"] = True
        np.testing.assert_allclose(render()[fields], [[.452, .269, .693]])
        self.agg["custom_target_ranges"] = False
        frame.loc[0, "_tgt_med"] = 99
        with self.assertRaisesRegex(ValueError, "disagree"):
            render()

    def test_figures_include_sources_and_use_the_same_values_as_the_register(self):
        display = review.display_register(self.base)
        for panel, estimates in ((1, review.HEADLINE), (3, {"rifamycins": review.RIFAMYCINS}),
                                 (4, review.DEATHS), (13, review.INCIDENCE), (16, review.HOSPITAL)):
            notes = " ".join(target_references.source_notes(f"Figure_{panel}__test"))
            for estimate in estimates.values():
                for key in estimate.sources.split():
                    self.assertIn(target_references.SOURCES[key][1], notes)
        for family, estimates, scale in (("infection_incidence", review.INCIDENCE, 100),
                                         ("infection_deaths", review.DEATHS, 1),
                                         ("hospital_acquisition", review.HOSPITAL, 1)):
            table = display.loc[display.target_family.eq(family)].set_index("target_key")
            for key, estimate in estimates.items():
                row = table.loc[key]
                np.testing.assert_allclose(
                    np.array([row.central_value, row.plausible_lower, row.plausible_upper]) * scale,
                    estimate[:3],
                )

    def test_headline_has_revised_whiskers(self):
        self.agg["headline_metrics"] = pd.DataFrame({
            "Metric": ["Infection deaths", "Incidence of bacterial infection"],
            "Simulation": [6.75, 19], "Target": [7.7, 20],
        })
        with patch.object(paper, "_save_figure") as save:
            paper.make_figure_1_calibration_headline_metrics(self.agg, Path("."))
        chart = save.call_args.args[0]
        self.addCleanup(plt.close, chart)
        for ax, (point, lo, hi) in zip(chart.axes, [(7.7, 5.7, 10.2), (35, 15, 65)], strict=True):
            self.assertEqual(ax.patches[-1].get_height(), point)
            np.testing.assert_allclose(ax.collections[0].get_segments()[0][:, 1], [lo, hi])

    def test_hospital_rows_align_with_acquisitions(self):
        fig, ax = plt.subplots()
        self.addCleanup(plt.close, fig)
        pathway_figures._hospital_ranges(ax, [30.4, np.nan], [review.HOSPITAL["acinetobacter baumannii"], None])
        self.assertTrue(ax.yaxis_inverted())
        np.testing.assert_allclose(ax.collections[0].get_segments()[0][:, 0], [15, 85])
        self.assertEqual([line.get_xdata()[0] for line in ax.lines], [50, 30.4])
