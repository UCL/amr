"""Cross-check V3 drug groups against the catalogue and the preserved V1 targets."""

from pathlib import Path
import re
import tomllib
import unittest

import pandas as pd

from . import calibration_summary as summary
from . import make_paper_tables as paper


ROOT = Path(__file__).resolve().parents[1]


class DrugClassTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets = summary.CalibrationTargets.load(ROOT)
        cls.config = cls.targets.drug_class_targets
        with (ROOT / "inputs/amr-config.toml").open("rb") as handle:
            cls.drugs = list(tomllib.load(handle)["introduction_days"])

    def test_v3_counts_every_drug_once_without_changing_reference_membership(self):
        groups = self.config["classes"]
        self.assertEqual(len(groups), 28)
        self.assertEqual(len(self.drugs), 62)
        self.assertCountEqual([drug for row in groups for drug in row["drugs"]], self.drugs)
        old = self.targets.references.targets["drug_class_targets"]["classes"]
        self.assertEqual([r["name"] for r in groups], [r["name"] for r in old])
        for original, current in zip(old, groups, strict=True):
            if original["name"] == summary.QUINOLONE_TARGET_KEY:
                self.assertNotIn("nalidixic_acid", original["drugs"])
                self.assertEqual(current["drugs"], original["drugs"] + ["nalidixic_acid"])
            else:
                self.assertEqual(original, current)
        self.assertEqual(summary._consumption_classes(groups), groups)

    def test_quinolone_numerator_and_denominator_and_old_target(self):
        # Two quinolone drug-days and two other drug-days per day.
        frame = pd.DataFrame({
            "time_step": range(95 * 365, 96 * 365),
            "run_id": 123456,
            "ciprofloxacin_currently_on_drug": 1,
            "nalidixic_acid_currently_on_drug": 1,
            "amoxicillin_currently_on_drug": 2,
        })
        table = summary._calculate_drug_class_history_table(
            frame, 1930 + frame["time_step"] / 365, self.config,
            references=self.targets.references,
        ).set_index("Class")
        row = table.loc[summary.QUINOLONE_LABEL]
        self.assertEqual(row["Share 2025 (%)"], 50.0)
        self.assertEqual(row["Target 2025 (%)"], 9.950249)
        self.assertEqual(table["Target 2025 (%)"].count(), 28)
        self.assertEqual(table["Share 2025 (%)"].sum(), 100.0)
        snapshot = summary._calculate_drug_class_table(
            frame, self.config, 1.0, references=self.targets.references,
        ).set_index("Class")
        self.assertEqual(snapshot.loc[summary.QUINOLONE_LABEL, "Share (%)"], 50.0)

    def test_resistance_labels_and_exposure_fallback_agree(self):
        lookup = summary._build_drug_class_lookup(self.config)
        actual = {drug: label for drug, (_, label) in lookup.items()}
        self.assertCountEqual(actual, self.drugs)
        self.assertEqual(actual, paper._exposure_fallback_drug_class_map())
        self.assertEqual(actual["nalidixic_acid"], summary.QUINOLONE_LABEL)
        self.assertEqual(set(actual.values()), set(paper._F2_CLASS_ORDER))
        self.assertEqual(set(actual.values()), set(paper._F2_CLASS_SHORT))

    def test_reserve_membership_matches_rust_prescribing_flag(self):
        rust = (ROOT / "src/engine_v3/treatment.rs").read_text(encoding="utf-8")
        clause = re.search(r"matches!\(\s*drug,\s*([^()]+)\)\)\s*\*\s*DRUG_RESERVE;", rust)
        self.assertIsNotNone(clause, "Check the reserve roster against the Rust flag definition")
        names = re.findall(r'"(\w+)"', clause[1])
        self.assertEqual(len(set(names)), 17)
        self.assertCountEqual(names, summary.RESERVE_DRUG_SLUGS)
        self.assertTrue(set(names).issubset(self.drugs))

    def test_reserve_share_uses_global_drug_days_even_for_concurrent_therapy(self):
        frame = pd.DataFrame({f"{drug}_currently_on_drug": [0, 0] for drug in self.drugs})
        frame["currently_taking_drug_count"] = [1, 1]
        frame["meropenem_currently_on_drug"] = [1, 0]
        frame["teicoplanin_currently_on_drug"] = [1, 0]
        frame["nalidixic_acid_currently_on_drug"] = [0, 1]
        frame["europe_meropenem_currently_on_drug"] = [1, 0]
        result = summary._calculate_reserve_drug_stats(frame, self.config)
        self.assertEqual(result["reserve_drug_days"], 2)
        self.assertEqual(result["total_drug_days"], 3)
        self.assertAlmostEqual(result["reserve_drug_share_percent"], 200 / 3)
        empty = summary._calculate_reserve_drug_stats(frame * 0, self.config)
        self.assertIsNone(empty["reserve_drug_share_percent"])
        missing = frame.drop(columns=["linezolid_currently_on_drug"])
        self.assertIsNone(summary._calculate_reserve_drug_stats(missing, self.config)["reserve_drug_share_percent"])
