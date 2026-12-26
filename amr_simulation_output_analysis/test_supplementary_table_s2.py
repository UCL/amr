"""Supplementary Table S2 identifies its inputs and labels incomplete pages."""

import hashlib
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from . import make_paper_tables as paper

MANIFEST = "a" * 64


def run(folder, artifact, csv, simulated):
    snapshot = folder / f"calibration_summary_{artifact}.txt"
    snapshot.write_text(f"Calibration Snapshot\nSimulation source CSV: {csv}\n", encoding="utf-8")
    row = {
        "Bacteria": "Escherichia coli", "Drug": "ampicillin", "Class": "Penicillins",
        "Inf sim (%)": simulated, "Inf target (%)": 40.0, "Avg sim (%)": None, "Avg target (%)": 70.0,
        "Micro sim (%)": None, "Inf days": 100.0, "Res days": None, "Carrier days": 2000.0, "Flags": "",
    }
    return {
        "meta": {"source_file": str(snapshot), "reference_manifest_sha256": MANIFEST},
        "resistance_benchmarks": pd.DataFrame([row]),
    }


class SupplementaryTableS2Tests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def render(self, runs):
        out = self.root / "paper"
        paper.make_supplementary_table_s2_resistance_benchmarks(runs, out)
        return (out / paper.TABLES_DIRNAME / f"{paper._ST2_STEM}.html").read_text(encoding="utf-8")

    def test_inputs_are_identified_without_local_directories(self):
        artifacts = ("123456", "123456_repeat_1")
        runs = [
            run(self.root, artifacts[0], rf"C:\private\simulation_summary_{artifacts[0]}.csv", 10.0),
            run(self.root, artifacts[1], f"/private/simulation_summary_{artifacts[1]}.csv", 0.0),
        ]
        page = self.render(runs)
        for artifact, source in zip(artifacts, runs):
            snapshot = Path(source["meta"]["source_file"])
            digest = hashlib.sha256(snapshot.read_bytes()).hexdigest()
            self.assertIn(
                f"<td>{snapshot.name}</td>\n<td>{digest}</td>\n<td>simulation_summary_{artifact}.csv</td>", page,
            )
        self.assertIn(f"<code>{MANIFEST}</code>", page)
        self.assertNotIn("private", page)
        self.assertNotIn(str(self.root), page)
        self.assertNotIn("amr-report-status", page)
        # The measured zero counts towards the median of 10 and 0.
        self.assertIn("<td>5.00</td>", page)

    def test_each_interval_uses_its_own_finite_observations(self):
        first = run(self.root, "123456", "a.csv", -0.0)
        second = run(self.root, "123457", "b.csv", None)
        first["resistance_benchmarks"]["Avg sim (%)"] = 20.0
        second["resistance_benchmarks"]["Avg sim (%)"] = 40.0
        raw, _, _ = paper._st2_rows_from_runs([first, second])
        summary = paper._st2_summarise_rows(raw).iloc[0]
        # A singleton negative zero can have different signs for the median and bounds.
        negative = np.array([-0.0])
        reference = [np.nanmedian(negative), np.nanpercentile(negative, 5), np.nanpercentile(negative, 95)]
        for metric, expected in [
            ("inf", reference), ("avg", [30, 21, 39]), ("micro", [np.nan] * 3),
        ]:
            values = [summary[f"{metric}_sim_{field}"] for field in ("median", "p5", "p95")]
            np.testing.assert_equal(values, expected)
            np.testing.assert_equal(np.signbit(values), np.signbit(expected))

    def test_a_summary_without_the_table_makes_the_page_partial(self):
        source = run(self.root, "123456", "simulation_summary_123456.csv", 10.0)
        page = self.render([source, {"meta": {}}])
        self.assertIn('name="amr-report-status" content="partial"', page)
        self.assertIn("run 2: missing Resistance Benchmarks table", page)
        self.assertIn(
            "<td>run 2</td>\n<td>not recorded</td>\n<td>not available</td>\n<td>not recorded</td>", page,
        )
        self.assertIn("do not identify one shared reference set", page)
        self.assertNotIn(MANIFEST, page)
