"""The generated report keeps the published figure set and states what is missing."""

from contextlib import redirect_stdout
from html import unescape
from io import StringIO
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest

import matplotlib
import pandas as pd

from . import make_paper_tables as paper
from .report_inputs import DATA_DIR
from .test_calibration_window import daily_frame


GRAM_POSITIVE = "Figure_2i__calibration_resistance_gram_positive"
ENTERIC = "Figure_2ii__calibration_resistance_enteric_gram_negative"
OTHER = "Figure_2iii__calibration_resistance_other_bacteria"
HOSPITAL = "Figure_2A__hospital_resistance_fit_by_bacteria_drug_class"
COMMUNITY = "Figure_2B__community_resistance_fit_by_bacteria_drug_class"
INCIDENCE = "Figure_13__active_infection_incidence_by_bacterium"
SERIOUS_R_TRENDS = "Figure_6C_old__serious_r_trends_by_bacterium"
EXPOSURE = "Diagnostic__antibiotic_exposure_by_bacterium"
S6 = "Supplementary_Figure_S6__new_active_infection_denominators_by_bacterium"
S8 = "Supplementary_Figure_S8__infection_outcome_pathway_by_bacterium"
COMPARISON_SUFFIX = "_comparisons.csv"

TABLES = (
    "T1__model_summary",
    "Supplementary_Table_S2__detailed_bacterium_drug_resistance_benchmarks",
)
# Published figures in index order. True marks those with observations in the fixture.
FIGURES = {
    "Figure_1__calibration_headline_metrics": True,
    GRAM_POSITIVE: True,
    ENTERIC: True,
    OTHER: True,
    HOSPITAL: True,
    COMMUNITY: True,
    "Figure_3__calibration_drug_class_share": True,
    "Figure_4__calibration_infection_deaths_by_bacteria": True,
    "Figure_5__calibration_carriage_prevalence_by_bacteria": True,
    "Figure_6__resistance_trends_by_bacterium": True,
    "Figure_7__serious_r_by_hospital_community": False,
    "Figure_8__infection_death_rate_by_region": False,
    "Figure_9__antibiotic_use_by_treatment_context": False,
    "Figure_10__sepsis_context_effective_therapy": False,
    "Figure_11__activity_retained_by_bacterium": False,
    "Figure_12__modelled_resistance_mechanisms_by_bacterium": False,
    INCIDENCE: True,
    "Figure_14__infection_deaths_by_region_and_age": False,
    "Figure_15__30_day_case_fatality_by_resistance": False,
    "Supplementary_Figure_S1__potential_activity_retained": False,
    "Supplementary_Figure_S2__microbiome_resistance_reservoir": False,
    "Supplementary_Figure_S3__carrier_vs_non_carrier_infection_incidence": False,
    "Supplementary_Figure_S5__diagnostic_testing_targeted_treatment_cascade": False,
    S6: True,
    S8: True,
    "Supplementary_Figure_S9__clinical_pathways_by_bacterium": False,
    "Figure_6A_old__resistance_trends": True,
    SERIOUS_R_TRENDS: False,
}
NUMBERED = re.compile(r"(Supplementary_)?Figure_")

GRAM_POSITIVE_GENERA = {"Clostridioides", "Enterococcus", "Listeria", "Staphylococcus", "Streptococcus"}
ENTERIC_GENERA = {
    "Campylobacter", "Citrobacter", "Enterobacter", "Escherichia", "Helicobacter", "Klebsiella", "Morganella",
    "Proteus", "Providencia", "Salmonella", "Serratia", "Shigella", "Vibrio", "Yersinia",
}

# All counts below are synthetic. The repeat keeps the base run's numeric ID.
RUNS = ("123456", "123456_repeat_1")
DRUG, DRUG_CLASS, BENCHMARK = "ciprofloxacin", "Quinolones (J01M)", 40.0
# Daily (infected, resistant) people in hospital and in the community, for each run.
DAILY = {
    "Escherichia coli": [((2, 0), (4, 1)), ((6, 3), (0, 0))],
    "Staphylococcus aureus": [((5, 1), (5, 0)), ((5, 2), (5, 1))],
    "Pseudomonas aeruginosa": [((0, 0), (0, 0)), ((2, 1), (2, 1))],
}
# Mean of the run percentages, and how many runs measured one. A run without
# infected people in a setting has no percentage there. It is not a zero.
COMPARISONS = {
    GRAM_POSITIVE: {"Staphylococcus aureus": (20.0, 2)},
    ENTERIC: {"Escherichia coli": (33.3, 2)},
    OTHER: {"Pseudomonas aeruginosa": (50.0, 1)},
    HOSPITAL: {
        "Escherichia coli": (25.0, 2), "Pseudomonas aeruginosa": (50.0, 1), "Staphylococcus aureus": (30.0, 2),
    },
    COMMUNITY: {
        "Escherichia coli": (25.0, 1), "Pseudomonas aeruginosa": (50.0, 1), "Staphylococcus aureus": (10.0, 2),
    },
}
# Four acquisitions per bacterium on each of 1,460 baseline days. S6 has
# totals only. S8 has named sepsis counts but no optional drug-failure counts.
# Serious-R has a daily total but, as in the standard output, no count by bacterium.
OPTIONAL_COUNTS = {
    "infection_acquisition_people_count": 168,
    "infection_acquisition_people_with_any_r_count": 2,
    "infection_acquisition_people_with_serious_r_count": 1,
    "escherichia_coli_infection_acquisition_events_with_any_r_hospital": 1,
    "escherichia_coli_infection_acquisition_events_with_any_r_community": 1,
    **{f"{slug}_sepsis_onset_events": 1 for slug in paper._F15_KNOWN_BACTERIA_SLUGS},
    **{
        f"{name}_by_bacteria": ";".join([str(count)] * 42)
        for name, count in {
            "infection_acquisition_events": 4, "active_infection_days": 8,
            "antibiotic_exposed_infection_days": 4, "effective_antibiotic_exposed_infection_days": 2,
            "infection_resolution_count": 2, "infection_death_count": 1,
        }.items()
    },
}


def daily_stocks(bacterium, hospital, community):
    """Columns of the Full header for one bacterium, with totals matching both settings."""
    slug = bacterium.lower().replace(" ", "_")
    infected, resistant = map(sum, zip(hospital, community))
    return {
        f"{slug}_currently_infected": infected,
        f"{slug}_currently_infected_hospital_count": hospital[0],
        f"{slug}_currently_infected_community_count": community[0],
        f"{slug}_infected_with_any_r_positive_{DRUG}": resistant,
        f"{slug}_infected_with_any_r_positive_hospital_{DRUG}": hospital[1],
        f"{slug}_infected_with_any_r_positive_community_{DRUG}": community[1],
    }


def write_csv(path, counts):
    """Record the same counts on every baseline day of 2022–2025."""
    daily_frame().assign(simulation_summary_schema_version=15, **counts).to_csv(path, index=False)


def table(heading, columns, rows):
    """Lay out one snapshot section with aligned columns."""
    cells = [list(map(str, row)) for row in (columns, *rows)]
    widths = [max(map(len, column)) for column in zip(*cells)]
    lines = ("  ".join(map(str.ljust, row, widths)).rstrip() for row in cells)
    return "\n".join((heading, *lines, "", ""))


def write_run(folder, token, number, extra_counts):
    """Write a snapshot with its companion CSV and return the snapshot path."""
    source = folder / f"simulation_summary_{token}.csv"
    counts, benchmarks = OPTIONAL_COUNTS | extra_counts, []
    for bacterium, runs in DAILY.items():
        hospital, community = runs[number]
        counts |= daily_stocks(bacterium, hospital, community)
        infected, resistant = map(sum, zip(hospital, community))
        overall = f"{100 * resistant / infected:.2f}" if infected else "---"
        benchmarks.append((bacterium, DRUG, DRUG_CLASS, overall, BENCHMARK, 1460 * infected))
    write_csv(source, counts)

    snapshot = folder / f"calibration_summary_{token}.txt"
    snapshot.write_text(
        f"Calibration Snapshot\nSimulation source CSV: {source.name}\nTarget year: 2025\n\n"
        + table("Headline Metrics", ("Metric", "Simulation", "Target"), [("Infection deaths", 5.0, 6.4)])
        + table(
            "Bacteria Burden Benchmarks — Infections & Carriage",
            ("Bacteria", "Infection target (%)", "Infection simulation (%)",
             "Carriage target (%)", "Carriage simulation (%)"),
            [("Escherichia coli", 2.0, 3.0, 50.0, 45.0),
             ("Staphylococcus aureus", 1.0, 0.0, 30.0, 20.0),
             ("Pseudomonas aeruginosa", 0.5, "---", 5.0, 4.0)],
        )
        + table(
            "Bacteria Burden Benchmarks — Mortality",
            ("Bacteria", "Deaths target (millions)", "Deaths simulation (millions)"),
            [("Escherichia coli", 0.9, 1.0)],
        )
        + table(
            "Drug Class Share History", ("Class", "Share 2025 (%)", "Target 2025 (%)"),
            [(DRUG_CLASS, 100.0, 20.0)],
        )
        + table(
            "Resistance Benchmarks",
            ("Bacteria", "Drug", "Class", "Inf sim (%)", "Inf target (%)", "Inf days"), benchmarks,
        ),
        encoding="utf-8",
    )
    return snapshot


def benchmark_run(bacteria):
    """A parsed run with the same overall resistance estimate for each bacterium."""
    return {"n_runs": 1, "meta": {"run_id": RUNS[0]}, "resistance_benchmarks": pd.DataFrame({
        "Bacteria": bacteria, "Drug": DRUG, "Class": DRUG_CLASS,
        "Inf sim (%)": 50.0, "Inf target (%)": BENCHMARK, "Inf days": 100,
    })}


def links(page):
    """Local targets of the anchors and images in a page."""
    targets = re.findall(r"""\b(?:href|src)=["']([^"'#]+)""", page)
    return [target for target in targets if "://" not in target]


def visible_text(source):
    """Text a reader sees in a page, an index entry or a chart with text elements."""
    return unescape(re.sub(r"<style.*?</style>|<[^>]*>", " ", source, flags=re.S))


def bacterium_table(page):
    """Read the first data table by column name, keeping estimates separate from intervals."""
    table = page.split("<table>", 1)[1].split("</table>", 1)[0]
    headings = re.findall(r"<th>(.*?)</th>", table)
    rows = {}
    for row in re.findall(r"<tr.*?</tr>", table, re.S):
        cells = re.findall(r"<td>(.*?)</td>", row)
        if cells:
            record = dict(zip(headings, cells, strict=True))
            rows[record["Bacterium"]] = record
    return rows


class PublishedReportTests(unittest.TestCase):
    """One report from two complete runs, built through the command."""

    options, extra_counts, inventory = (), {}, FIGURES

    @classmethod
    def setUpClass(cls):
        temporary = TemporaryDirectory()
        cls.addClassCleanup(temporary.cleanup)
        root = Path(temporary.name)
        snapshots = [write_run(root, token, number, cls.extra_counts) for number, token in enumerate(RUNS)]
        cls.report = root / "report"
        # Text elements let the checks read the charts as well as the pages.
        with matplotlib.rc_context({"svg.fonttype": "none"}), redirect_stdout(StringIO()):
            paper.main([*cls.options, "--out-dir", str(cls.report), *map(str, snapshots)])

    def test_files_and_index_follow_the_published_inventory(self):
        files = {path.name for path in (self.report / "Figures").iterdir()}
        charted = {stem for stem, measured in self.inventory.items() if measured}
        expected = {f"{stem}.html" for stem in self.inventory}
        expected |= {stem + suffix for stem in charted for suffix in (".png", ".svg")}
        expected |= {stem + COMPARISON_SUFFIX for stem in COMPARISONS}
        self.assertEqual(files, expected)

        index = (self.report / "index.html").read_text(encoding="utf-8")
        entries = [
            ("".join(links(item)), visible_text(item))
            for item in re.findall(r"<li>(.*?)</li>", index, re.S)
        ]
        self.assertEqual(
            [target for target, _ in entries],
            [f"Tables/{stem}.html" for stem in TABLES] + [f"Figures/{stem}.html" for stem in self.inventory],
        )
        for (_, label), (stem, measured) in zip(entries[len(TABLES):], self.inventory.items()):
            with self.subTest(label=label):
                self.assertEqual("Unavailable" in label, not measured)
                if stem != EXPOSURE:
                    self.assertNotRegex(label, r"(?i)counterfactual|exposure")

    def test_serious_r_by_bacterium_is_charted_only_where_it_was_counted(self):
        header = (paper.REPO_ROOT / "inputs" / "full-output-header.csv").read_text(encoding="utf-8")
        recorded = pd.read_csv(self.report.parent / f"simulation_summary_{RUNS[0]}.csv", nrows=0)
        # An invented column could fill a page that stays empty for the standard output.
        self.assertEqual(set(recorded) - set(header.strip().split(",")), set(self.extra_counts))
        page = (self.report / "Figures" / f"{SERIOUS_R_TRENDS}.html").read_text(encoding="utf-8")
        unsplit_runs = page.count("missing per-bacterium serious-R acquisition columns")
        self.assertEqual(unsplit_runs, 0 if self.inventory[SERIOUS_R_TRENDS] else len(RUNS))

    def test_links_resolve_and_pages_carry_their_published_number(self):
        report = self.report.resolve()
        for path in sorted((*report.rglob("*.html"), *report.rglob("*.svg"))):
            source = path.read_text(encoding="utf-8")
            with self.subTest(path=path.name):
                # Retired numbers and internal labels must not reach a reader.
                self.assertNotRegex(visible_text(source), r"\bSX\b|\bFigure (S7|6B)\b|\bTable S1\b|\bV[0-9]\b")
                if path.suffix == ".svg":
                    continue
                targets = [(path.parent / target).resolve() for target in links(source)]
                broken = [str(target) for target in targets
                          if not (target.is_file() and target.is_relative_to(report))]
                self.assertEqual(broken, [])
                if path.name == "index.html":
                    continue
                self.assertIn(report / "index.html", targets)
                number = path.stem.partition("__")[0].replace("_", " ")
                if NUMBERED.match(path.name) and not number.endswith(" old"):
                    self.assertRegex(source, rf"<title>{number}\b")

    def test_zeros_repeats_and_gaps_stay_distinct(self):
        figures = self.report / "Figures"
        for stem, expected in COMPARISONS.items():
            with self.subTest(figure=stem):
                data = pd.read_csv(figures / (stem + COMPARISON_SUFFIX))
                observed = {row.Bacteria: (round(row.sim, 1), row.n_runs) for row in data.itertuples()}
                self.assertEqual(observed, expected)
                self.assertEqual(set(data["target"]), {BENCHMARK})
                page = (figures / f"{stem}.html").read_text(encoding="utf-8")
                self.assertIn(stem + COMPARISON_SUFFIX, links(page))

        page = (figures / f"{INCIDENCE}.html").read_text(encoding="utf-8")
        rows = bacterium_table(page)
        self.assertEqual(set(rows), {"Escherichia coli", "Staphylococcus aureus"})
        measure = "Median annual acquisitions per 100 population"
        self.assertEqual(float(rows["Escherichia coli"][measure]), 3.0)
        self.assertEqual(float(rows["Staphylococcus aureus"][measure]), 0.0)
        self.assertEqual(rows["Staphylococcus aureus"]["5th–95th percentile"], "0-0")
        self.assertEqual({row["Runs contributing"] for row in rows.values()}, {"2"})
        self.assertIn('name="amr-report-status" content="partial"', page)
        self.assertIn("no usable value was reported: Pseudomonas aeruginosa", visible_text(page))

    def test_supplementary_tables_keep_measured_totals_and_missing_splits(self):
        def read(stem):
            page = (self.report / "Figures" / f"{stem}.html").read_text(encoding="utf-8")
            self.assertIn('name="amr-report-status" content="partial"', page)
            rows = bacterium_table(page)
            self.assertEqual(len(rows), 42)
            return rows["Escherichia coli"]

        counts = read(S6)
        self.assertEqual(counts["Runs contributing"], "2")
        self.assertEqual(counts["Total n, median"], "5,840")
        self.assertEqual(counts["Hospital n, median"], "—")
        self.assertEqual(counts["Community n, median"], "—")
        outcomes = read(S8)
        self.assertEqual(outcomes["Infection acquisition events"], "5,840")
        self.assertEqual(outcomes["Active infection-days"], "11,680")
        self.assertEqual(outcomes["Treated infection-days"], "5,840")
        self.assertEqual(outcomes["Effective treated infection-days"], "2,920")
        self.assertEqual(outcomes["Sepsis onsets"], "1,460")
        self.assertEqual(float(outcomes["Sepsis onset rate per 1,000 acquisition events"]), 250.0)
        self.assertEqual(outcomes["Drug / treatment failure events"], "—")


class OptionalDiagnosticTests(PublishedReportTests):
    """The same report with 6C counts by bacterium and the exposure page requested."""

    options = ("--include-exposure-diagnostic",)
    # Synthetic. The reader accepts this column, but the standard Full header lacks it.
    extra_counts = {"escherichia_coli_newly_infected_serious_r": 1}
    inventory = FIGURES | {SERIOUS_R_TRENDS: True, EXPOSURE: False}

    def test_exposure_diagnostic_is_opt_in(self):
        index = (self.report / "index.html").read_text(encoding="utf-8")
        self.assertEqual(links(index).count(f"Figures/{EXPOSURE}.html"), 1)
        self.assertNotIn("counterfactual", visible_text(index).lower())
        page = (self.report / "Figures" / f"{EXPOSURE}.html").read_text(encoding="utf-8")
        self.assertNotRegex(visible_text(page), r"\bFigure 1[23]\b")


class PublishedFigureTests(unittest.TestCase):
    def test_other_diagnostics_do_not_take_a_published_number(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            with redirect_stdout(StringIO()):
                paper.make_exposure_diagnostic([], root)
            files = list((root / "Figures").iterdir())
            self.assertEqual([path.name for path in files], [f"{EXPOSURE}.html"])
            page = files[0].read_text(encoding="utf-8")
            self.assertIn('name="amr-report-status" content="unavailable"', page)
            self.assertNotRegex(visible_text(page), r"\bFigure 1[23]\b")

    def test_three_parts_divide_every_eligible_bacterium(self):
        reference = paper.REPO_ROOT / DATA_DIR / "resistance_targets_v2.csv"
        bacteria = pd.read_csv(reference)["bacteria"].unique().tolist()
        run = benchmark_run(bacteria)
        # Figure 2 measures resistance in the 40 explicit organisms.
        eligible = {name for name in bacteria if "tuberculosis" not in name and "pylori" not in name}
        expected = {
            "2i": {name for name in eligible if GRAM_POSITIVE_GENERA & set(name.split())},
            "2ii": {name for name in eligible if ENTERIC_GENERA & set(name.split())},
        }
        expected["2iii"] = eligible - expected["2i"] - expected["2ii"]
        self.assertEqual([len(group) for group in expected.values()], [9, 16, 15])
        for part, group in expected.items():
            with self.subTest(part=part), TemporaryDirectory() as temporary:
                with redirect_stdout(StringIO()):
                    paper.make_figure_2_paper_parts(run, Path(temporary), runs=[run], part=part)
                folder = Path(temporary) / "Figures"
                self.assertEqual({path.name.split("__")[0] for path in folder.iterdir()}, {f"Figure_{part}"})
                (source,) = folder.glob(f"*{COMPARISON_SUFFIX}")
                self.assertCountEqual(pd.read_csv(source)["Bacteria"], group)

    def setting_figures(self, counts):
        """Save 2A and 2B for a run with a 50% overall estimate and these daily counts."""
        root = Path(self.enterContext(TemporaryDirectory()))
        source = root / f"simulation_summary_{RUNS[0]}.csv"
        # Both figures read only the CSV named in the run's own snapshot.
        snapshot = root / f"calibration_summary_{RUNS[0]}.txt"
        snapshot.write_text(f"Simulation source CSV: {source.name}\n", encoding="utf-8")
        run = benchmark_run(["Escherichia coli"])
        run["meta"]["source_file"] = str(snapshot)
        sources = []
        if counts is not None:
            write_csv(source, counts)
            sources.append(source)
        with redirect_stdout(StringIO()):
            paper.make_figure_2a_hospital_resistance_fit(run, root / "report", sources, runs=[run])
            paper.make_figure_2b_community_resistance_fit(run, root / "report", sources, runs=[run])
        return root / "report" / "Figures"

    def test_unobserved_settings_do_not_borrow_the_overall_estimate(self):
        nobody = daily_stocks("Escherichia coli", (0, 0), (0, 0))
        overall = {name: 4 for name in nobody if "hospital" not in name and "community" not in name}
        cases = {
            "no infected people": (nobody, "no-values", "undefined for lack of {} active-infection person-days: 1"),
            "setting not recorded": (overall, "no-eligible-runs", "no {} count columns"),
            "no companion CSV": (None, "unavailable", "No simulation CSV was found"),
        }
        for case, (counts, status, reason) in cases.items():
            with self.subTest(case=case):
                figures = self.setting_figures(counts)
                # No chart, download or comparison file accompanies the explanation.
                self.assertEqual({path.name for path in figures.iterdir()}, {f"{HOSPITAL}.html", f"{COMMUNITY}.html"})
                for setting, stem in (("hospital", HOSPITAL), ("community", COMMUNITY)):
                    page = (figures / f"{stem}.html").read_text(encoding="utf-8")
                    self.assertIn(f'name="amr-report-status" content="{status}"', page)
                    self.assertIn(reason.format(setting), page)

    def test_zero_in_hospital_is_measured_while_the_community_stays_undefined(self):
        # Four infected inpatients a day, none resistant. Nobody is infected in the community.
        figures = self.setting_figures(daily_stocks("Escherichia coli", (4, 0), (0, 0)))
        measured = {HOSPITAL + suffix for suffix in (".html", ".png", ".svg", COMPARISON_SUFFIX)}
        self.assertEqual({path.name for path in figures.iterdir()}, measured | {f"{COMMUNITY}.html"})
        comparison = pd.read_csv(figures / (HOSPITAL + COMPARISON_SUFFIX))
        self.assertEqual(comparison[["sim", "target", "n_runs"]].values.tolist(), [[0, BENCHMARK, 1]])
        self.assertNotIn("amr-report-status", (figures / f"{HOSPITAL}.html").read_text(encoding="utf-8"))
        page = (figures / f"{COMMUNITY}.html").read_text(encoding="utf-8")
        self.assertIn('name="amr-report-status" content="no-values"', page)
