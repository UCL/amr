"""Small offline checks for the V3 infection journey reader and HTML generator."""
import base64
import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest

if __package__:
    from . import infection_journeys as viewer
else:
    import infection_journeys as viewer


class JourneyTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "sample.csv"
        self.row = {k: "0" for k in viewer.META + viewer.CASE + viewer.DAY_V31}
        self.row.update(
            schema="v3.1", run_id="81", workers="1", seed="18446744073709551615",
            filter_bacterium="all", maximum_days="60", sample_size="1", eligible="2",
            window_end="10", journey_id="1", person_id="5", syndrome="1",
            bacterium="escherichia_coli", state="active", level="1.1", sex="male",
            region="Asia", contact="first", observation_end="run_end", ast="ready",
            current_drugs="test_drug:0.20:Empiric:0", reported_positive_drugs="test_drug",
            identified="1", symptomatic="1", ever_contact="1"
        )

    def write(self, *rows):
        fields = viewer.DAY_FIELDS[rows[0]["schema"]] if rows else viewer.DAY_V31
        with self.path.open("w", encoding="utf-8", newline="") as output:
            writer = csv.DictWriter(output, viewer.META + viewer.CASE + fields)
            writer.writeheader()
            writer.writerows(rows)

    def test_standalone_page_escapes_input_and_keeps_seed_and_day_zero(self):
        self.write(dict(self.row, region="</script><p>Unexpected</p>"))
        page = viewer.render(self.path)
        self.assertNotIn("</script><p>Unexpected", page)
        data = json.loads(page.split('type="application/json">')[1].split("</script>")[0])
        self.assertEqual(data["meta"]["seed"], self.row["seed"])
        d = data["cases"][0]["days"][0]
        self.assertEqual(d["current_drugs"], [["test_drug", 0.2, "Empiric", 0]])
        self.assertEqual(d["reported_positive_drugs"], "test_drug")
        self.assertEqual(d["day"], 0)

    def test_clearance_follow_up_and_later_death(self):
        follow = dict(self.row, state="death_background", observation_end="death", day=1, step=1)
        follow.update({k: "" for k in viewer.DAY_V31[6:]})
        self.write(dict(self.row, state="cleared_drug", level=0, symptomatic=0, observation_end=""), follow)
        days = viewer.load_journeys(self.path)["cases"][0]["days"]
        self.assertEqual(days[0]["level"], 0)
        self.assertIsNone(days[1]["level"])
        self.assertEqual(days[1]["state"], "death_background")

    def test_attribution_and_late_results(self):
        first = dict(self.row, schema="v3.2", observation_end="", course_origins="test_drug:another",
                     identified="0", ast="none", reported_positive_drugs="")
        later = dict(first, day=1, step=1, observation_end="run_end", symptomatic_at_review=1,
                     severe_at_review=0, sepsis_at_review=0, hospital_at_review=0,
                     identified_at_review=1, ast_at_review="pending", identified=1, ast="ready",
                     reported_positive_drugs="test_drug", treatment_failure="none",
                     linked_drugs="test_drug", treatment_events="test_drug:link:routine:Targeted")
        self.write(first, later)
        days = viewer.load_journeys(self.path)["cases"][0]["days"]
        self.assertEqual(days[0]["linked_drugs"], [])
        self.assertEqual(days[1]["course_origins"], {"test_drug": ["another"]})
        self.assertEqual(days[1]["linked_drugs"], ["test_drug"])
        self.assertEqual(days[1]["treatment_events"][0][1], "link")
        self.assertIsNone(days[1]["reported_positive_at_review"])
        self.assertEqual(days[1]["reported_positive_drugs"], "test_drug")
        for change in [dict(reported_positive_at_review="test_drug"), dict(linked_drugs="unknown"),
                       dict(treatment_events="malformed"), dict(identified_at_review="0")]:
            self.write(first, dict(later, **change))
            with self.assertRaises(ValueError):
                viewer.load_journeys(self.path)
        self.write(dict(first, linked_drugs="test_drug"), later)
        with self.assertRaises(ValueError):
            viewer.load_journeys(self.path)

    def test_admission_and_access_are_distinct_from_treatment(self):
        first = dict(self.row, schema="v3.3", observation_end="", admission_reason="none")
        later = dict(first, day=1, step=1, observation_end="run_end", symptomatic_at_review=1,
                     severe_at_review=0, sepsis_at_review=0, hospital_at_review=0,
                     identified_at_review=1, ast_at_review="ready", treatment_failure="switched",
                     contact="review", failure_access="scheduled_review", admission_reason="opat",
                     admission_drug="ceftriaxone", hospital=1)
        self.write(first, later)
        day = viewer.load_journeys(self.path)["cases"][0]["days"][1]
        self.assertEqual(day["admission_drug"], "ceftriaxone")
        self.assertEqual(day["failure_access"], "scheduled_review")
        for change in [dict(admission_drug=""), dict(failure_access="deferred"), dict(contact="none")]:
            self.write(first, dict(later, **change))
            with self.assertRaises(ValueError):
                viewer.load_journeys(self.path)

    def test_late_ast_report_and_course_stop_preserve_empty_clinical_fields(self):
        first = dict(self.row, schema="v3.4", level=0, state="cleared_drug", symptomatic=0,
                     ast="pending", reported_positive_drugs="", observation_end="", admission_reason="none")
        report = {k: v for k, v in first.items() if k in viewer.META + viewer.CASE}
        report.update(step=1, day=1, state="follow_up", hospital=0, immunodeficient=0,
                      current_drugs=first["current_drugs"], ast="ready",
                      reported_positive_drugs="test_drug", admission_reason="none")
        stop = dict(report, step=2, day=2, ast="", reported_positive_drugs="", current_drugs="",
                    recovered_ast_stops="test_drug", observation_end="run_end")
        self.write(first, report, stop)
        days = viewer.load_journeys(self.path)["cases"][0]["days"]
        self.assertIsNone(days[1]["level"])
        self.assertEqual(days[1]["reported_positive_drugs"], "test_drug")
        self.assertIsNone(days[2]["ast_at_review"])
        self.assertEqual(days[2]["recovered_ast_stops"], "test_drug")
        self.assertIn("Stopped after recovery", viewer.render(self.path))

    def test_activity_and_mechanisms_separate_from_the_reported_panel(self):
        first = dict(self.row, schema="v3.5", observation_end="", admission_reason="none",
                     drug_properties="test_drug:0.5:0.8", drug_activity="test_drug:0.2:0.5:0.25:0:0:deferred",
                     mechanism_any="m_one|m_two", mechanism_majority="m_two", mechanism_majority_end="m_two",
                     mechanism_any_end="m_one|m_two", microbiome_present=1, mechanism_microbiome="m_one",
                     baseline_change=0.3, growth_applied=0.3, total_activity=0, response_multiplier=1.5,
                     level_before_immune=1.1, immune_event=0, control_change="unchanged")
        later = dict(first, day=1, step=1, current_drugs="", drug_properties="", observation_end="run_end",
                     drug_activity="test_drug:0.1:0.5:0.25:0.04:0.02:applied",
                     symptomatic_at_review=1, severe_at_review=0, sepsis_at_review=0, hospital_at_review=0,
                     identified_at_review=1, ast_at_review="ready", treatment_failure="none",
                     drug_reduction=0.03, total_activity=0.02, review_start_level=1.2, review_due_day=4)
        self.write(first, later)
        case = viewer.load_journeys(self.path)["cases"][0]
        self.assertEqual(case["drug_properties"], {"test_drug": [0.5, 0.8]})
        self.assertEqual(case["days"][1]["mechanism_majority"], ["m_two"])
        self.assertEqual(case["days"][1]["drug_activity"]["test_drug"][4], 0.02)
        self.assertEqual(case["days"][1]["review_due_day"], 4)
        markup = viewer.render(self.path)
        packed = markup.split('data-encoding="gzip+base64">')[1].split("</script>")[0]
        self.assertEqual(json.loads(gzip.decompress(base64.b64decode(packed)))["cases"][0], case)
        for change in (dict(mechanism_majority="unknown"), dict(microbiome_present=0),
                       dict(drug_activity="test_drug:0.1:0.5:0.25:0.04:0.02:deferred"),
                       dict(drug_activity="other:0.1:0.5:0.25:0.04:0.02:applied"),
                       dict(drug_activity="test_drug:0.1:0.5:0.25:0.04:0.04:applied")):
            self.write(first, dict(later, **change))
            with self.assertRaises(ValueError):
                viewer.load_journeys(self.path)

    def test_bad_or_incomplete_input(self):
        for change in (dict(shift=1), dict(step=1), dict(day=1), dict(observation_end=""),
                       dict(sample_size=2), dict(symptomatic=4), dict(level="nan")):
            if "shift" in change:
                self.path.write_text("time_step,total_population\n0,123\n")
            else:
                self.write(dict(self.row, **change))
            with self.subTest(change=change), self.assertRaises(ValueError):
                viewer.load_journeys(self.path)
        self.write()
        with self.assertRaisesRegex(ValueError, "no eligible"):
            viewer.load_journeys(self.path)

    def test_same_person_and_organism_can_begin_a_distinct_episode(self):
        self.write(dict(self.row, sample_size=2, state="cleared_immune", level=0, symptomatic=0),
                   dict(self.row, sample_size=2, journey_id=2, step=4, acquisition_day=4))
        self.assertEqual(len(viewer.load_journeys(self.path)["cases"]), 2)


if __name__ == "__main__":
    unittest.main()
