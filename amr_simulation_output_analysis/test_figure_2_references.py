"""Current paper parts, including the frozen >=0.15 eligibility boundary."""
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib
import unittest

import pandas as pd

from . import calibration_summary as cs, figure2_references as refs, make_paper_tables as paper
from .test_figure_2_comparison import row, run

ROOT = Path(__file__).resolve().parents[1]


def snapshot(*observations):
    result = run(*observations)
    result["meta"]["summary_reference_set"] = "amr.v3.summary.v2"
    return result


class Figure2ReferencesTests(unittest.TestCase):
    def test_context_uses_individual_drugs_and_skips_unmeasured_pairs(self):
        runs = [snapshot(
            row("ceftriaxone", v, 18, "Cephalosporins 3G", bacterium="Escherichia coli"),
            row("ceftazidime", 90, 10, "Cephalosporins 3G", bacterium="Escherichia coli"),
            row("ciprofloxacin", 0, 40, "Quinolones (J01M)", days=0, bacterium="Shigella spp."),
        ) for v in (10, 20)]
        notes = paper._f2_class_comparisons(runs, "mean_ci").attrs["surveillance_notes"]
        self.assertEqual(list(notes), ["2ii"])
        self.assertIn("WHO 43.5%, model 15.00%", notes["2ii"])
        self.assertNotIn("Shigella", notes["2ii"])
        self.assertNotIn("<br>", notes["2ii"])

    def test_all_eligible_drugs_match_config_including_the_boundary(self):
        cfg = tomllib.loads((ROOT / "inputs/amr-config.toml").read_text(encoding="utf8"))
        targets = cs.CalibrationTargets.load(ROOT)
        classes = cs._build_drug_class_lookup(targets.drug_class_targets)
        observed = []
        expected = set()
        boundary = set()
        for _, _, bacteria in paper._F2_PAPER_PARTS.values():
            for b in bacteria:
                raw = b.lower().replace(" ", "_").replace("providencia_stuartii", "p_stuartii")
                for d, (_, group) in classes.items():
                    potency = cfg['parameters']['drug_' + d][f'drug_{d}_for_bacteria_{raw}_potency_when_no_r']
                    if potency >= .15:
                        expected.add((b, d))
                    if potency == .15:
                        boundary.add((b, d))
                    if d != "nalidixic_acid" or raw in refs.NALIDIXIC:
                        observed.append(row(d, 0, 10, group, bacterium=b))
        data = paper._f2_class_comparisons([snapshot(*observed)], "mean_ci")
        actual = {(r.Bacteria, d) for r in data.itertuples()
                  for d in r.simulated_drugs.split(", ")}
        self.assertEqual(actual, expected)
        self.assertTrue(boundary and boundary <= actual)
        self.assertEqual(len(actual), 1426)
        expected_classes = {(b, classes[d][1]) for b, d in expected}
        self.assertEqual(set(zip(data.Bacteria, data.Class)), expected_classes)
        self.assertTrue(data[data.Bacteria.eq("Treponema pallidum")].target.isna().all())
        self.assertFalse(data.duplicated(["Bacteria", "Class"]).any())

    def test_class_mean_includes_members_without_reference_estimates(self):
        def sample(percentage):
            return snapshot(
                row("ceftriaxone", percentage, 18, "Cephalosporins 3G", bacterium="Escherichia coli"),
                row("cefixime", 40, None, "Cephalosporins 3G", bacterium="Escherichia coli")
                | {"Flags": "infection target excluded"},
            )
        runs = [sample(10), sample(30)]
        for mode in ("mean_ci", "median_range"):
            data = paper._f2_class_comparisons(runs, mode)
            self.assertEqual(len(data), 1)
            r = data.iloc[0]
            self.assertEqual((r.sim, r.target), (30, 18))
            self.assertEqual(r.simulated_drugs, "cefixime, ceftriaxone")
            self.assertEqual(r.reference_drugs, "ceftriaxone")
            self.assertEqual((r.reference_basis, r.target_lo, r.target_hi), ("partial", 0, 48))
        self.assertEqual(runs[0]["resistance_benchmarks"].iloc[0]["Inf target (%)"], 18)
        setting = paper._f2_class_comparisons(runs, "mean_ci", setting=True)
        self.assertNotIn("target_lo", setting)
        self.assertEqual(setting.iloc[0].sim, 20)

    def test_missing_observations_keep_the_estimate_without_inventing_zero(self):
        data = paper._f2_class_comparisons([snapshot(
            row("doxycycline", 7, 0),
            row("ciprofloxacin", 0, 90, "Quinolones (J01M)", days=0, bacterium="Shigella spp."),
        )], "mean_ci").set_index("Bacteria")
        self.assertTrue(pd.isna(data.loc["Treponema pallidum", "target"]))
        self.assertEqual(data.loc["Treponema pallidum", "sim"], 7)
        missing = data.loc["Shigella spp."]
        self.assertTrue(pd.isna(missing.sim))
        self.assertEqual(missing.n_runs, 0)
        self.assertEqual((missing.target, missing.target_lo, missing.target_hi), (90, 70, 100))

    def test_repeats_use_drugs_once_and_zero_is_retained(self):
        runs = [snapshot(row("ciprofloxacin", v, 40, "Quinolones (J01M)", days=n,
                             bacterium="Staphylococcus aureus")) for v, n in [(0, 100), (None, 0)]]
        point = paper._f2_class_comparisons(runs, "mean_ci").iloc[0]
        self.assertEqual((point.sim, point.n_runs, point.target), (0, 1, 40))
        self.assertEqual(point.reference_basis, "complete")
        self.assertEqual((point.target_lo, point.target_hi), (20, 60))
        runs[1]["resistance_benchmarks"]["Inf target (%)"] = 20
        with self.assertRaisesRegex(ValueError, "conflicting"):
            paper._f2_class_comparisons(runs, "mean_ci")

    def test_one_pair_per_class_and_explicit_footnotes(self):
        current = snapshot(
            row("flucloxacillin", 5, 35, "Penicillins (J01C)", bacterium="Staphylococcus aureus"),
            row("penicillin_g", 85, 90, "Penicillins (J01C)", bacterium="Staphylococcus aureus"),
            row("ciprofloxacin", 10, 40, "Quinolones (J01M)", bacterium="Staphylococcus aureus"),
            row("ofloxacin", 20, None, "Quinolones (J01M)", bacterium="Staphylococcus aureus"),
        )
        with TemporaryDirectory() as tmp:
            paper.make_figure_2_paper_parts(current, Path(tmp), runs=[current], part="2i")
            folder = Path(tmp) / "Figures"
            table = pd.read_csv(next(folder.glob("*_comparisons.csv")))
            self.assertEqual(len(table), 2)
            p = table.loc[table.Class.eq("Penicillins (J01C)")].iloc[0]
            self.assertEqual((p.sim, p.target, p.target_lo, p.target_hi), (45, 62.5, 42.5, 82.5))
            page = next(folder.glob("*.html")).read_text(encoding="utf8")
            for phrase in ("9789240116337", "any_r", "0.15", "review-informed estimates", "breakpoints",
                           "±20", "±30", "deduplicated", "not statistical intervals"):
                self.assertIn(phrase, page)
            self.assertNotIn("Individual drug comparisons", page)
            svg = next(folder.glob("*.svg")).read_text().lower()
            self.assertIn("review-informed estimate", svg)
            self.assertNotIn("best guess", svg)
            for colour in refs.GREYS.values():
                self.assertIn(colour, svg)
