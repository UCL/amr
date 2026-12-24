"""Resistance scoring with the verified amr.v3.summary.v2 references."""

import unittest

import pandas as pd

from . import calibration_summary as report


def score(observations):
    """Use 100 infected person-days per species and the selected reviewed cells."""
    targets = report.CalibrationTargets.load(report.REPO_ROOT)

    prevalence, severity = report._load_resistance_targets(targets)

    def cells(table):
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
        frame, frame, frame, cells(prevalence),
        average_targets=cells(severity),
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
            # Both components excluded despite a numeric average.
            ("acinetobacter_baumannii", "tetracycline"): (40, 16),
        })
        prevalence = counts.loc["Infection resistance"]
        conditional = counts.loc["Resistant level (among positives)"]
        self.assertEqual(prevalence["Combinations counted"], 2)
        self.assertEqual(prevalence["Target mean (%)"], 0)
        self.assertEqual(conditional["Combinations counted"], 1)
        self.assertEqual(conditional["Target mean (%)"], 60)
        self.assertEqual(block["Targets"], 3)
        self.assertEqual(block["Weight"], 0.45)
        # Two prevalence distances (0 and 1) and one conditional distance (3).
        self.assertAlmostEqual(block["Score"], (4 * (0 + 1) + 3) / 9)
        self.assertAlmostEqual(gates.loc["Weighted resistance mean |\u0394|", "Value"], 11.25)
        self.assertAlmostEqual(gates.loc["Infection-resistance normalized distance p99", "Value"], 0.99)

    def test_unassigned_colistin_does_not_invalidate_tail(self):
        block, counts, gates = score({
            ("mycoplasma_genitalium", "colistin"): (0, 0),
            ("staphylococcus_aureus", "vancomycin"): (0, 0),
        })
        self.assertEqual(counts.loc["Infection resistance", "Combinations counted"], 1)
        self.assertEqual(block["Targets"], 1)
        self.assertEqual(block["Score"], 0)
        tail = gates.loc["Infection-resistance normalized distance p99"]
        self.assertEqual(tail["Passed"], "yes")
        self.assertEqual(tail["Value"], 0)

    def test_numeric_excluded_severity_does_not_enter_either_fit_or_score(self):
        # E. coli / cefiderocol has an eligible conditional target of 0.60.
        block, counts, _ = score({
            ("escherichia_coli", "cefiderocol"): (1, 0.60),
            ("escherichia_coli", "tigecycline"): (25, 25),
        })
        self.assertEqual(counts.loc["Infection resistance", "Combinations counted"], 2)
        self.assertEqual(counts.loc["Resistant level (among positives)", "Combinations counted"], 1)
        self.assertEqual(counts.loc["Resistant level (among positives)", "Target mean (%)"], 60)
        self.assertEqual(block["Targets"], 3)
