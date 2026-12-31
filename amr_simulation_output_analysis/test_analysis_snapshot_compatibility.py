"""Archived snapshots stay readable, and new ones do not overstate their targets."""

from __future__ import annotations

from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

import pandas as pd

from . import calibration_summary as calibration
from .config import PlotConfig
from .parse_calibration import aggregate, parse_file
from .test_calibration_window import daily_frame

ARCHIVE = Path(__file__).resolve().parents[1] / "archive"


class ArchivedSnapshotTests(unittest.TestCase):
    def test_archived_layouts_parse_and_aggregate(self):
        # 324991 has a calibration-window drug-class table and a regional section.
        # 140612 has neither, so its provenance table follows the overall fit.
        cases = {
            "324991": (18.56, 28, 6, ["yes", "yes", "yes", "no"]),
            "140612": (21.95, 0, 0, ["yes", "yes", "no", "no"]),
        }
        runs = []
        for run_id, (share, window_rows, regions, gates) in cases.items():
            with self.subTest(run_id=run_id):
                parsed = parse_file(ARCHIVE / f"calibration_summary_{run_id}.txt")
                self.assertEqual(len(parsed["largest_contributors"]), 8)
                self.assertEqual(len(parsed["overall_resistance_fit"]), 2)
                self.assertEqual(len(parsed["regional_resistance"]), regions)
                self.assertEqual(len(parsed["drug_class_share_window"]), window_rows)
                self.assertEqual(parsed["drug_class_share"].iloc[0]["Share 2025 (%)"], share)
                self.assertEqual(parsed["acceptance_gates"]["Passed"].tolist(), gates)
                runs.append(parsed)

        combined = aggregate(runs)["acceptance_gates"].set_index("Gate")
        self.assertEqual(combined.loc["Infection deaths (millions)", "Passed"], "yes")
        self.assertEqual(combined.loc["Weighted resistance mean |Δ|", "Passed"], "no")


class SnapshotTargetWordingTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        cache = Mock()
        cache.get_simulation_data.return_value = daily_frame()
        cache.get_simulation_csv_path.return_value = root / "simulation_summary_123456.csv"
        targets = calibration.CalibrationTargets(
            target_year=2025,
            headline_metrics=[],
            resistance_target_path=root / "unused.csv",
            world_population=1000,
            calibration_score_config={"enabled": False},
        )
        shared = {
            "Bacteria": ["escherichia coli"],
            "Total New Infections": [10.0],
            "Sim H:C ratio": [2.0],
            "Target H:C ratio": [1.8],
        }
        tables = dict.fromkeys(
            (
                "_build_headline_table",
                "_calculate_testing_summary_table",
                "_calculate_microbiome_resistance_table",
                "_calculate_drug_class_table",
                "_calculate_drug_class_history_table",
                "_calculate_resistance_table",
            ),
            pd.DataFrame(),
        )
        tables["_calculate_resistance_incidence_locus_table"] = pd.DataFrame(
            {**shared, "Hospital any-R (%)": [40.0], "Community any-R (%)": [20.0]}
        )
        tables["_calculate_serious_resistance_locus_table"] = pd.DataFrame(
            {
                **shared,
                "Overall Serious-R (%)": [30.0],
                "Hospital Serious-R (%)": [40.0],
                "Community Serious-R (%)": [20.0],
            }
        )
        replacements = {name: Mock(return_value=table) for name, table in tables.items()}
        with (
            patch.multiple(calibration, DataCache=Mock(return_value=cache), **replacements),
            patch.object(calibration.CalibrationTargets, "load", return_value=targets),
        ):
            path = calibration.generate_calibration_summary(PlotConfig(output_dir=root))
        self.report = path.read_text(encoding="utf-8")

    def block(self, heading: str) -> str:
        return self.report.split(f"\n{heading}", 1)[1].split("\n\n", 1)[0]

    def test_hospital_community_targets_are_labelled(self):
        self.assertIn(
            "provisional modelling assumptions", self.block("Resistance Locus Summary")
        )
        serious = self.block("Serious Resistance Locus Summary")
        self.assertIn("no marker-specific H:C estimate is available", serious)
        self.assertNotIn("H:C fit", serious)
        # The parser takes the first line with a double space as the table header.
        self.assertNotIn("  ", serious)
        # Figure 7 reads this column.
        table = self.block("Serious Resistance Locus (marker-drug")
        self.assertIn("Target H:C ratio", table.splitlines()[1])

    def test_resistance_footnote_does_not_overstate_its_sources(self):
        footnote = self.report.split("\n(10) ", 1)[1].split("\n(11) ", 1)[0]
        footnote = " ".join(footnote.split())
        for claim in ("sourced from WHO GLASS", "global median", "intrinsically resistant"):
            self.assertNotIn(claim, footnote)
        self.assertIn("Review-informed resistance estimates often rely on indirect evidence", footnote)
        self.assertIn("no value is assigned", footnote)
        self.assertIn("AMR report guide linked from the README", footnote)
        readme = (calibration.REPO_ROOT / "README.md").read_text(encoding="utf-8")
        guide = re.search(r"\[Report guide\]\((docs/[\w.-]+\.md)\)", readme)
        self.assertIsNotNone(guide, "The README must link to the report guide")
        contents = (calibration.REPO_ROOT / guide[1]).read_text(encoding="utf-8")
        self.assertEqual(contents.splitlines()[0], "# AMR report guide")


if __name__ == "__main__":
    unittest.main()
