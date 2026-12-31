"""Clinical episode counters, denominators, reference alignment and paper output."""
from io import StringIO
from pathlib import Path
import json
import tempfile
import unittest
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import bloodstream, episode_pathways as ep, pathway_figures as charts
from . import make_paper_tables as paper
from . import test_bloodstream as fixtures
from .column_selector import get_required_columns
from .parse_calibration import parse_file, aggregate


class EpisodePathwayTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fixtures.BloodstreamTests.setUpClass()
        cls.organisms = fixtures.BloodstreamTests.organisms
        cls.header = fixtures.BloodstreamTests.header

    def frame(self):
        frame = fixtures.BloodstreamTests().frame()
        values = np.zeros((42, 10, len(ep.FIELDS)), dtype=np.int64)
        # Five E. coli acquisitions. Three symptomatic UTIs (one acquired
        # in hospital), one silent UTI and one sepsis-only systemic episode.
        values[5, 0] = [4,3,2,3,2,1,1,1,0,0,1,0,1,3,2,1,1,1,0,0,1,0,1,1,0,1,2]
        values[5, 3, :10] = [1,0,0,1,1,0,0,1,1,0]
        frame[ep.COLUMN] = "0;0"
        frame.loc[len(frame)-1, ep.COLUMN] = ";".join(map(str, values.ravel()))
        return frame

    def test_window_validation_and_independent_denominators(self):
        self.assertEqual(self.header[64871], ep.COLUMN)
        self.assertIn(ep.COLUMN, get_required_columns(self.header))
        frame = self.frame()
        self.assertIsNone(ep.from_window(frame.iloc[:-1], self.organisms, 8200000000))
        c = ep.from_window(frame, self.organisms, 8200000000)
        self.assertEqual(c.years, 100000)
        all_cases = c.cells.sum(axis=(0,1))
        self.assertEqual(ep.count(all_cases, "acquired"),5)
        self.assertEqual(ep.count(all_cases, "clinical"),4)
        self.assertEqual(ep.count(all_cases, "deaths"),2)
        self.assertEqual(ep.count(all_cases, "symptomatic_deaths"),1)
        self.assertEqual(ep.count(all_cases, "symptomatic_community"),2)
        self.assertEqual(charts._ratios(all_cases, "symptomatic_admitted", "symptomatic_community"),50)
        self.assertTrue(np.isnan(charts._ratios(c.cells[5,3],"severe","symptomatic")))
        for where,value in [(0,1), (2,4), (16,3), (24,1), (26,3), (12,4)]:
            trial = c.cells.copy()
            trial[5,0,where]=value
            with self.subTest(where=where), self.assertRaises(ValueError):
                ep.Cohort(c.organisms, trial, c.person_days, c.world)
        bad = frame.copy()
        bad.loc[len(frame)-1,ep.COLUMN]="0;0"
        with self.assertRaises(ValueError):
            ep.from_window(bad,self.organisms,c.world)
        bad.loc[len(frame)-1,ep.COLUMN]=";".join(["0"]*ep.WIDTH)
        with self.assertRaisesRegex(ValueError,"disagree"):
            ep.from_window(bad,self.organisms,c.world)

    def test_snapshot_roundtrip_and_worker(self):
        buf = StringIO()
        ep.write_summary(buf, self.frame(), self.organisms, 8200000000)
        self.assertIn("50.00%",buf.getvalue())
        self.assertIn("escherichia coli / Urinary",buf.getvalue())
        ref=paper.validate_paper_reports()["reference"]
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)
            txt=out/"calibration_summary_123456.txt"
            txt.write_text("Calibration Snapshot\nTarget year: 2025\n"+buf.getvalue(), encoding="utf-8")
            runs=[parse_file(txt)]
            all_runs=aggregate(runs)
            parsed=runs[0]["episode_pathways"]
            self.assertTrue(np.array_equal(parsed.cells, ep.from_window(self.frame(),self.organisms,8200000000).cells))
            self.assertEqual(charts.cohorts(all_runs,None)[0].world,8200000000)
            with self.assertRaisesRegex(ValueError,"incomplete"):
                charts.cohorts({"n_runs":2},runs+[{}])
            self.assertIn("Episode counts for Figures 13 and 16", buf.getvalue())
            legacy = out / "calibration_summary_123457.txt"
            legacy.write_text(txt.read_text(encoding="utf-8").replace(ep.COUNTS, ep.LEGACY_COUNTS),
                              encoding="utf-8")
            np.testing.assert_array_equal(parse_file(legacy)["episode_pathways"].cells, parsed.cells)
            self.assertNotIn("S9", paper._REPORT_KEYS)
            self.assertEqual(paper._REPORT_KEYS["16"], "make_supplementary_figure_s9_clinical_pathways")
            self.assertEqual(paper._REPORTS[paper._REPORT_KEYS["16"]]["section"], "Figures")
            for key in ("13", "16"):
                name=paper._REPORT_KEYS[key]
                reason,_=paper.render_paper_report(name,all_runs,runs,out/"unused.csv",txt,out,
                                                    (ref["id"],ref["manifest_sha256"]))
                self.assertIsNone(reason)
                page=(out/paper._REPORTS[name]["stem"]).with_suffix(".html").read_text(encoding="utf-8")
                self.assertIn("Escherichia coli",page)
                self.assertIn("https://",page)
                self.assertIn("Annual counts" if key == "16" else "Clinical comparisons", page)
                if key == "13":
                    self.assertNotIn("<h2>Clinical comparisons</h2>", page)
                    self.assertNotIn("Panel B", page)
                    notes = page.split("<ol class='footnotes'>")[1]
                    self.assertIn("0.003 in the model compared with 5.67 (5.06–6.31)", notes)
                    self.assertIn("no joint uncertainty interval", notes)
                    self.assertEqual(notes.count("in the model compared with"), 6)
                if key == "16":
                    self.assertIn("Figure 16. Clinical course and outcomes of bacterial infections by bacterium", page)
                    self.assertIn("Severity and admission", page)
                    self.assertNotIn("Supplementary Figure S9", page)
            txt.write_text(buf.getvalue().rsplit("\n",2)[0],encoding="utf-8")
            with self.assertRaisesRegex(ValueError,"Incomplete"):
                parse_file(txt)

    def test_figure13_rates_and_whiskers_match_the_registered_organisms(self):
        cohort = ep.from_window(self.frame(), self.organisms, 8200000000)
        register = paper.load_reference_ranges(paper.load_report_inputs())
        before = register.copy(deep=True)
        estimates = charts.incidence_references(register)
        self.assertEqual(charts.incidence_references(None), {})
        self.assertFalse(estimates["shigella_spp."][-1])
        np.testing.assert_allclose(estimates["shigella_spp."][:3], [5.2, 2.85, 8.68])
        np.testing.assert_allclose(estimates["listeria_monocytogenes"][:3], [.0004, .0001, .0016])
        fig, table = charts.figure13([cohort], estimates)
        self.addCleanup(plt.close, fig)
        self.assertEqual(len(table), 40)
        self.assertEqual(len(fig.axes), 1)
        self.assertEqual(table["Basis"].eq("Provisional modelling assumption").sum(), 24)
        table = table.set_index("Bacterium")
        self.assertEqual(set(table.index[table["Review-informed estimate / 100"].eq("—")]),
                         {"Escherichia coli"})
        self.assertEqual(table.loc["Shigella spp.", "Plausible range / 100"], "2.85–8.68")
        self.assertEqual(table.loc["Providencia stuartii", "Review-informed estimate / 100"], "0.004")
        i = table.index.get_loc("Shigella spp.")
        segments = [s for c in fig.axes[0].collections if hasattr(c, "get_segments")
                    for s in c.get_segments()]
        self.assertEqual(len(segments), 39)
        self.assertEqual(estimates["mycoplasma_genitalium"], (.4, .04, 4., True))
        self.assertEqual(table.loc["Mycoplasma genitalium", "Plausible range / 100"], "0.04–4")
        self.assertEqual(table.loc["Mycoplasma genitalium", "Basis"], "Provisional modelling assumption")
        line = next(s for s in segments if abs(s[0, 1]-i) < .5)
        np.testing.assert_allclose(line[:, 0], [2.85, 8.68])
        pd.testing.assert_frame_equal(register, before)
        invalid = register.loc[register.target_family.eq("infection_incidence")].copy()
        invalid["unit"] = "percent"
        with self.assertRaisesRegex(ValueError, "unit"):
            charts.incidence_references(invalid)

    def test_reference_notes_follow_the_displayed_mortality_and_incidence_estimates(self):
        reference = paper.validate_paper_reports()["reference"]
        cohort = ep.from_window(self.frame(), self.organisms, 8200000000)
        ranges = paper.load_reference_ranges(paper.load_report_inputs())
        mortality = pd.DataFrame({
            "Bacteria": ["Acinetobacter baumannii", "Escherichia coli"],
            "Simulation deaths": [.1, .2], "Target deaths": [.452, np.nan],
        })
        agg = {"episode_pathways": cohort, "bacteria_mortality": mortality,
               "meta": {"summary_reference_set": reference["id"],
                        "reference_manifest_sha256": reference["manifest_sha256"]}}
        altered = ranges.copy()
        incidence_rows = altered.target_family.eq("infection_incidence")
        mg = incidence_rows & altered.target_key.eq("mycoplasma genitalium")
        altered.loc[mg, ["plausible_lower", "plausible_upper"]] = [.001, .006]
        ecoli = incidence_rows & altered.target_key.eq("escherichia coli")
        altered.loc[ecoli, ["central_value", "plausible_lower", "plausible_upper"]] = [.10, .06, .18]
        altered.loc[ecoli, "source_id"] = "alternative_all_site_estimate"
        for mode, register in (("default", ranges), ("historical", ranges),
                               ("altered", altered), ("unmatched", ranges.iloc[:0])):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as folder:
                out = Path(folder)
                agg["custom_target_ranges"] = mode != "default"
                agg["calibration_target_ranges"] = register
                with patch("matplotlib.figure.Figure.savefig"):
                    paper.make_figure_4_calibration_infection_deaths(agg, out)
                    paper.make_figure_13_active_infection_incidence(agg, out)
                paper.make_index(agg, out)
                deaths, incidence = (
                    next((out / "Figures").glob(f"Figure_{n}__*.html")).read_text(encoding="utf-8")
                    for n in (4, 13)
                )
                index = (out / "index.html").read_text(encoding="utf-8")
                self.assertEqual("supplied ranges" in index, mode != "default")
                self.assertIn("Clinical comparisons", incidence)
                self.assertEqual("Updated mortality comparisons" in deaths, mode == "default")
                self.assertEqual("all-site E. coli" in incidence, mode == "default")
                self.assertEqual("Incidence estimates and plausible ranges" in incidence, mode == "default")
                self.assertEqual("The comparisons use GBD 2023" in deaths, mode == "default")
                if mode == "unmatched":
                    self.assertNotIn("Grey diamonds", incidence)
                    self.assertIn("No ranges were supplied", deaths)
                    continue
                row = incidence.split("<td>Mycoplasma genitalium</td>")[1].split("</tr>")[0]
                self.assertIn("0.1–0.6" if mode == "altered" else "0.04–4", row)
                self.assertEqual("one tenth to ten times" in incidence, mode != "altered")
                self.assertEqual("excluded from scoring in the historical diagnostic" in incidence,
                                 mode != "altered")
                self.assertEqual("contributes to the Paper 1 incidence score" in incidence, mode == "default")
                ecoli_row = incidence.split("<td>Escherichia coli</td>")[1].split("</tr>")[0]
                if mode == "default":
                    self.assertIn("4–25", ecoli_row)
                else:
                    self.assertIn("No matched estimate", ecoli_row)
                    self.assertIn("regardless of scope", incidence)
                    self.assertIn("supplied ranges", deaths)

    def test_unchanged_mortality_reference_does_not_imply_a_user_override(self):
        reference = paper.validate_paper_reports()["reference"]
        agg = {"meta": {"summary_reference_set": reference["id"]},
               "bacteria_mortality": pd.DataFrame({
                   "Bacteria": ["Shigella spp."], "Target deaths": [.113], "Simulation deaths": [.1],
               })}
        with tempfile.TemporaryDirectory() as folder, patch("matplotlib.figure.Figure.savefig"):
            paper.make_figure_4_calibration_infection_deaths(agg, Path(folder))
            page = next((Path(folder) / "Figures").glob("Figure_4__*.html")).read_text(encoding="utf-8")
            self.assertIn("reference ranges", page)
            self.assertNotIn("supplied ranges", page)
            self.assertNotIn("Updated mortality comparisons", page)

    def test_figure16_hospital_acquisition_is_independent_of_symptoms_and_admission(self):
        cohort = ep.from_window(self.frame(), self.organisms, 8200000000)
        fig, organisms, sites, pairs = charts.clinical_pathways([cohort], title="Figure 16")
        self.addCleanup(plt.close, fig)
        key = "Hospital acquired (%)"
        organism = organisms.set_index("Group").loc["Escherichia coli"]
        self.assertEqual(organism[key], "20")  # 1 in 5 acquisitions
        self.assertEqual(organism["Admitted (%)"], "50")  # 1 in 2 symptomatic community cases
        self.assertEqual(sites.set_index("Group").loc["Urinary", key], "25")
        self.assertEqual(pairs.set_index("Group").loc["Escherichia coli · Urinary", key], "25")
        self.assertEqual(sites.set_index("Group").loc["CNS", key], "—")
        self.assertEqual(fig.axes[0].images[0].get_array()[0, 0], 20)
        # The same course can be silent and acquired in hospital.
        cells = cohort.cells.copy()
        cells[5, 0, ep.INDEX["hospital_acquired"]] += 1
        second = ep.Cohort(cohort.organisms, cells, cohort.person_days, cohort.world)
        fig, orgs, _, _ = charts.clinical_pathways([cohort, second], title="Figure 16")
        self.addCleanup(plt.close, fig)
        self.assertEqual(fig.axes[0].images[0].get_array()[0, 0], 30)
        self.assertEqual(orgs.iloc[0][key], "30 (21–39)")

    def test_comparisons_are_rate_matched_and_repeat_specific(self):
        register = json.loads((paper.REPO_ROOT/"docs/calibration/v3/stage_5a_ii.json").read_text(encoding="utf-8"))
        lookup = {r["key"]:r for r in register["comparisons"]}
        self.assertEqual(register["denominator"]["population_2021"],charts.POPULATION_2021)
        c=ep.from_window(self.frame(),self.organisms,8200000000)
        c2=ep.Cohort(c.organisms,c.cells,c.person_days*2,c.world)
        for key,label,values,target,bounds in charts.comparisons([c,c2]):
            self.assertAlmostEqual(lookup[key]["proposed_rate_per_100"],target)
            if bounds is None:
                self.assertIsNone(lookup[key]["bounds"])
            else:
                for v,w in zip(bounds,lookup[key]["rate_bounds"]):
                    self.assertAlmostEqual(v,w)
            if key=="uti":
                np.testing.assert_allclose(values,[.003,.0015])
            else:
                np.testing.assert_array_equal(values,[0,0])
        self.assertEqual(charts._span([np.nan, np.nan]),"—")
