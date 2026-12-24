"""Header-only checks for resistance mechanism label extraction."""

import json
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

import pandas as pd

from amr_simulation_output_analysis import data_loader, plot_provenance, utils

SCHEMA_DIR = (
    Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "v1_ed0243b4_full_schema"
)


class ResistanceMechanismHeaderTests(unittest.TestCase):
    def mechanisms(self, headers):
        """Extract names from a zero-row frame through both package helpers."""
        frame = pd.DataFrame(columns=list(headers))
        with redirect_stdout(StringIO()):
            names = utils.extract_resistance_mechanisms_from_csv(frame)
        self.assertEqual(data_loader.extract_resistance_mechanisms_from_csv(frame), names)
        return names

    def test_tracked_counters_are_not_reported_as_mechanisms(self):
        names = self.mechanisms([
            "time_step",
            "newly_infected_count",
            "newly_infected_with_resistance_count",
            "newly_infected_with_serious_resistance_count",
            "escherichia_coli_currently_infected",
            "escherichia_coli_infected_and_on_any_drug",
            "escherichia_coli_infected_with_test_identified",
            "escherichia_coli_infected_with_test_for_resistance",
            "escherichia_coli_infected_with_any_r_positive_ceftriaxone",
            "escherichia_coli_infected_with_any_r_positive_amoxicillin_clavulanate",
            "escherichia_coli_infected_with_any_r_positive_hospital_ceftriaxone",
            "escherichia_coli_infected_with_any_r_positive_community_ceftriaxone",
            "escherichia_coli_infected_with_enzyme_esbl_ctx_m",
            "escherichia_coli_infected_with_mutation_gyra_primary",
            "citrobacter_spp._infected_with_test_identified",
            "citrobacter_spp._infected_with_enzyme_ampc_cmy",
            "invasive_non-typhoidal_salmonella_spp._infected_with_test_for_resistance",
            "invasive_non-typhoidal_salmonella_spp._infected_with_target_site_pbp2a_meca",
        ])
        self.assertEqual(names, [
            "enzyme_ampc_cmy",
            "enzyme_esbl_ctx_m",
            "mutation_gyra_primary",
            "target_site_pbp2a_meca",
        ])

    def test_prior_supported_mechanism_headers_are_preserved(self):
        names = self.mechanisms([
            "escherichia_coli_infected_with_esbl",
            "example_infected_with_fixture",
        ])
        self.assertEqual(names, ["esbl", "fixture"])

    def test_tracked_full_schema_yields_exactly_its_mechanism_family(self):
        current, _ = plot_provenance._full_schema()
        # The historical mechanism family precedes the regional suffix and
        # was recorded before the diagnostic flag at index 34 was inserted.
        headers = current[:34] + current[35:33203]
        families = json.loads((SCHEMA_DIR / "families.json").read_text(encoding="utf-8"))
        (family,) = [
            item for item in families["families"]
            if item.get("pattern") == "{bacteria}_infected_with_{mechanism}"
        ]
        start = family["start_column"]
        tracked = headers[start:start + family["cardinality"]]
        self.assertEqual(len(tracked), family["cardinality"])
        # The schema also carries non-mechanism counters with the same marker.
        self.assertGreater(sum("_infected_with_" in name for name in headers), len(tracked))
        expected = sorted({name.split("_infected_with_", 1)[1] for name in tracked})
        self.assertEqual(self.mechanisms(headers), expected)


if __name__ == "__main__":
    unittest.main()
