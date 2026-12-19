"""Resistance scoring with the verified amr.v3.summary.wide.v1 references."""

from io import StringIO
import unittest

import pandas as pd

from . import calibration_summary as report


def score(observations):
    """Use 100 infected person-days per species and the selected wide-table cells."""
    targets = report.CalibrationTargets.load(report.REPO_ROOT)

    def cells(path, dot_reason=None):
        table = report._load_bacteria_drug_matrix(
            path, dot_reason=dot_reason, references=targets.references,
        )
        keys = zip(table.bacteria_slug, table.drug_slug)
        return table.loc[[key in observations for key in keys]]

    data = {}
    for (species, drug), (positive, total) in observations.items():
        data[f"{species}_currently_infected"] = [100]
        data[f"{drug}_currently_on_drug"] = [0]
        data[f"{species}_infected_with_any_r_positive_{drug}"] = [positive]
        data[f"{species}_sum_any_r_{drug}"] = [total]
    frame = pd.DataFrame(data)
    table = report._calculate_resistance_table(
        frame, frame, frame, cells(targets.resistance_target_path, "negligible potency"),
        average_targets=cells(targets.resistance_average_path),
    )
    metrics, counts = report._calculate_resistance_fit_metrics(table)
    empty = pd.DataFrame()
    result = report._calculate_calibration_score(
        targets, empty, empty, table, empty, empty, metrics,
    )
    block = result["block_rows"].set_index("Block").loc["Infection resistance"]
    return block, counts.set_index("Component"), result["gate_rows"].set_index("Gate")


class ResistanceReferenceScoreTests(unittest.TestCase):
    def test_paired_denominators_and_weights_for_score_and_gates(self):
        block, counts, gates = score({
            ("enterococcus_faecium", "tigecycline"): (100, 78),
            ("chlamydia_trachomatis", "azithromycin"): (0, 0),
            ("treponema_pallidum", "tetracycline"): (0, 0),
            ("staphylococcus_aureus", "vancomycin"): (10, 3),
            # The prevalence dot excludes both components despite a numeric average.
            ("acinetobacter_baumannii", "tetracycline"): (40, 16),
        })
        prevalence = counts.loc["Infection resistance"]
        conditional = counts.loc["Resistant level (among positives)"]
        self.assertEqual(prevalence["Combinations counted"], 4)
        self.assertEqual(prevalence["Target mean (%)"], (40 + 5 + 8 + 0) / 4)
        self.assertEqual(conditional["Combinations counted"], 2)
        self.assertEqual(conditional["Target mean (%)"], (78 + 60) / 2)

        # The score caps each distance at 4 and gives each prevalence pair weight 4.
        self.assertEqual(block["Targets"], 6)
        self.assertEqual(block["Weight"], 0.45)
        self.assertAlmostEqual(block["Score"], (4 * (4 + 0.5 + 0.8 + 1) + 0 + 3) / 18)
        # The absolute-gap gate weights component means 3 to 1. The tail is uncapped.
        self.assertAlmostEqual(gates.loc["Weighted resistance mean |Δ|", "Value"], 19.3125)
        self.assertAlmostEqual(gates.loc["Infection-resistance normalized distance p99", "Value"], 5.85)

    def test_wide_v1_unavailable_target_keeps_the_tail_gate_closed(self):
        # The pinned colistin cell contains text. It has no explicit dot exclusion.
        block, counts, gates = score({
            ("mycoplasma_genitalium", "colistin"): (0, 0),
            ("staphylococcus_aureus", "vancomycin"): (0, 0),
        })
        self.assertEqual(counts.loc["Infection resistance", "Combinations counted"], 1)
        self.assertEqual(block["Targets"], 1)
        self.assertEqual(block["Score"], 0)
        tail = gates.loc["Infection-resistance normalized distance p99"]
        self.assertEqual(tail["Passed"], "no")
        self.assertTrue(pd.isna(tail["Value"]))
        self.assertIn("lack finite numeric", tail["Reason"])
        self.assertIn("simulation 0, reference 1", tail["Reason"])
        self.assertIn("colistin", tail["Reason"].casefold())
        output = StringIO()
        report._write_calibration_score_summary(output, {"gate_rows": gates.reset_index()})
        self.assertIn("colistin", output.getvalue().casefold())
        self.assertIn("simulation 0, reference 1", output.getvalue())
