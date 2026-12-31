"""Exercise the standalone Figure 8 reader, chart and report index."""

import tempfile
import unittest
from pathlib import Path
from xml.etree import ElementTree

import pandas as pd

from . import make_paper_tables as paper


REGIONS = ("north_america", "south_america", "africa", "asia", "europe", "oceania")
STEM = "Figure_8__infection_death_rate_by_region"


def daily_summary():
    days = list(range(33580, 35040))
    data = {
        "time_step": days,
        "time_in_years": [f"{day / 365:.3f}" for day in days],
        "simulation_summary_schema_version": 17,
        "policy_option": 0,
        "regional_resistance_collected": 1,
        "run_id": 42,
        "deaths_sepsis_model_scope": 0,
        "deaths_infection_non_sepsis_model_scope": 0,
    }
    for region in REGIONS:
        data[region + "_population"] = 1000
        data[region + "_deaths_sepsis"] = 0
        data[region + "_deaths_infection_non_sepsis"] = 0
    frame = pd.DataFrame(data)
    frame.loc[0, ["africa_deaths_sepsis", "deaths_sepsis_model_scope"]] = 4
    frame.loc[1459, ["africa_deaths_infection_non_sepsis", "deaths_infection_non_sepsis_model_scope"]] = 6
    return frame


class RegionalDeathRateTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.serial = 0

    def save(self, frame):
        self.serial += 1
        path = self.root / f"simulation_summary_{self.serial:06d}.csv"
        frame.to_csv(path, index=False)
        return path

    def test_integer_days_and_only_baseline_determine_the_rate(self):
        baseline = daily_summary()
        other = baseline.copy()
        other["policy_option"] = 2
        other["regional_resistance_collected"] = 0
        other["africa_population"] = 5000
        past = baseline.iloc[:1].copy()
        past["time_step"] = 33579
        past["regional_resistance_collected"] = 0
        path = self.save(pd.concat([past, other, baseline]))
        rows = {r["region"]: r for r in paper._figure_7_rows_from_simulation_csv(path)}
        self.assertEqual(set(rows), set(REGIONS))
        self.assertEqual(rows["africa"]["infection_deaths"], 10)
        self.assertEqual(rows["africa"]["person_years"], 4000)
        self.assertEqual(rows["africa"]["rate"], 250)
        self.assertEqual(rows["asia"]["rate"], 0)

    def test_rejects_gaps_disabled_collection_missing_values_and_unreconciled_counts(self):
        for column, invalid in (
            ("time_step", "33582"), ("regional_resistance_collected", "0"),
            ("simulation_summary_schema_version", "5"), ("run_id", "43"),
            ("africa_population", ""), ("africa_deaths_sepsis", "-1"),
            ("africa_deaths_sepsis", "0.1"), ("africa_deaths_infection_non_sepsis", "NaN"),
            ("deaths_sepsis_model_scope", "1"),
        ):
            with self.subTest(column=column, invalid=invalid):
                frame = daily_summary()
                frame[column] = frame[column].astype(str)
                frame.loc[1, column] = invalid
                self.assertEqual(paper._figure_7_rows_from_simulation_csv(self.save(frame)), [])
        frame = daily_summary()
        self.assertEqual(paper._figure_7_rows_from_simulation_csv(self.save(frame.iloc[1:])), [])

    def test_partial_and_unavailable_are_marked_on_the_chart_page_and_index(self):
        frame = daily_summary()
        frame["asia_population"] = 0
        valid = self.save(frame)
        invalid = self.save(frame.iloc[1:])
        for paths, status, label in (([valid, invalid], "partial", "Partial results"),
                                     ([invalid], "unavailable", "Unavailable")):
            with self.subTest(status=status), paper.matplotlib.rc_context({"svg.fonttype": "none"}):
                agg = {"n_runs": len(paths)}
                output = self.root / status
                directory = output / paper.FIGURES_DIRNAME
                paper.make_figure_7_infection_death_rate_by_region(paths, output, agg)
                page = (directory / f"{STEM}.html").read_text(encoding="utf-8")
                self.assertIn(f'name="amr-report-status" content="{status}"', page)
                self.assertIn("one baseline observation", page)
                if status == "partial":
                    svg = "".join(ElementTree.parse(directory / f"{STEM}.svg").getroot().itertext())
                    self.assertIn("partial results", svg)
                    self.assertIn("Africa", svg)
                    self.assertNotIn("(n=", svg)
                    self.assertNotIn("number of contributing simulation runs", svg)
                    self.assertNotIn("Runs included", page)
                    self.assertIn("Asia has no person-time", page)
                else:
                    self.assertIn("No usable regional infection death rates", page)
                    self.assertNotIn("Download:", page)
                    self.assertFalse(list(directory.glob("*.svg")))
                    self.assertFalse(list(directory.glob("*.png")))
                paper.make_index(agg, output)
                index = (output / "index.html").read_text(encoding="utf-8")
                self.assertIn(f"<strong>{label}</strong> · <a href='Figures/{STEM}.html'>", index)
