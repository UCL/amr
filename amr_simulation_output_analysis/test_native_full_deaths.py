"""Native Full counts, companion agreement and the standalone Figure 14 round trip."""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

from . import make_paper_tables as paper
from . import plot_provenance as provenance
from .cache_provenance import source_fingerprint
from .calibration_summary import _write_scoped_death_header, _write_scoped_death_reporting
from .column_selector import get_required_columns
from .parse_calibration import parse_file
from .scoped_deaths import (
    CAUSES, COUNT_COLUMNS, FULL_DEATH_SCHEMA, REGIONS,
    calculate_scoped_death_tables, load_scoped_death_observations,
)
from .test_scoped_deaths import add_death, full_frame, sidecar_frame


class NativeFullDeathTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()
        artifact = "000042_repeat_2"
        self.path = self.root / f"simulation_summary_{artifact}.csv"
        self.companion = self.root / f"scoped_deaths_{artifact}.csv"
        self.manifest = self.root / f"run_manifest_{artifact}.json"
        self.steps = range(33580, 35040)
        self.full = full_frame(self.steps)
        self.side = sidecar_frame(self.steps)
        self.side["artifact_id"] = artifact
        add_death(self.side, self.full, 0, "north_america", "0_5", "sepsis", 2)
        add_death(self.side, self.full, 1459, "africa", "80plus", "infection_non_sepsis", 4)
        self.full["simulation_summary_schema_version"] = 13
        self.full["regional_resistance_collected"] = 1
        for region, _, _ in REGIONS:
            for cause in CAUSES:
                self.full[f"{region}_deaths_{cause}"] = self.side[f"scoped_deaths_{region}_{cause}"]

        # Narrow the test CSV, retaining the real names and order, all death
        # dimensions and a complete four-year window. Digest checks stay live.
        names, unavailable = provenance._full_schema()
        columns = tuple(name for name in names if name in self.full)
        self.assertEqual(set(columns), set(self.full))
        self.full = self.full[list(columns)]
        self.enterContext(patch.object(provenance, "_SCHEMA_COLUMNS", len(columns)))
        self.enterContext(patch.object(provenance, "_full_schema", return_value=(columns, unavailable)))
        self.record = {
            "schema": "amr.v3-run-manifest.v1",
            "source_commit": "a" * 40, "binary_sha256": "b" * 64,
            "identity": {"artifact_id": artifact, "run_id": 42, "repeat_id": 2},
            "run": {"passes": 1}, "outcome": {"completed_passes": 1},
            "outputs": {},
        }

    def publish_fixture(self, with_companion=False):
        for key, path, frame in (("full", self.path, self.full),
                                 ("scoped_deaths", self.companion, self.side)):
            if key == "scoped_deaths" and not with_companion:
                continue
            frame.to_csv(path, index=False)
            raw = path.read_bytes()
            self.record["outputs"][key] = {
                "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
                "name": path.name, "rows": len(frame), "columns": len(frame.columns),
            }
        self.manifest.write_text(json.dumps(self.record), encoding="utf-8")

    def load(self, selected=None):
        return load_scoped_death_observations(
            self.path, self.full, self.steps if selected is None else selected,
            loaded_source=source_fingerprint(self.path),
        )

    def test_without_companion_uses_verified_full_and_round_trips_both_partitions(self):
        self.publish_fixture()
        selected = get_required_columns(
            list(self.full), include_grouped_plots=False,
            include_calibration=True, include_detail_plots=False,
        )
        self.assertEqual(set(selected), set(self.full))
        observations, reason = self.load()
        self.assertIsNone(reason)
        tables = calculate_scoped_death_tables(
            observations, self.full, window_years=4, scale_factor=100,
            observation_window="2022-2025; baseline policy 0",
        )
        self.assertEqual(tables.schema_version, FULL_DEATH_SCHEMA)
        self.assertEqual(tables.full_sha256, self.record["outputs"]["full"]["sha256"])
        self.assertIsNone(tables.sidecar_sha256)
        self.assertEqual(tables.age_table[COUNT_COLUMNS[0]].tolist(), [2, 0, 0, 0, 4, 6])
        self.assertEqual(tables.region_table[COUNT_COLUMNS[1]].tolist(), [50, 0, 100, 0, 0, 0, 150])
        rates = tables.age_region_rates.set_index("Age Group")
        self.assertAlmostEqual(rates.at["0-5yr", "N. America"], 250)
        self.assertAlmostEqual(rates.at["80+yr", "Africa"], 500)
        self.assertEqual(rates.at["0-5yr", "Africa"], 0)

        snapshot = self.root / "calibration_summary_000042_repeat_2.txt"
        with snapshot.open("w", encoding="utf-8") as output:
            output.write("Calibration Snapshot\nTarget year: 2025\n")
            output.write("Calibration window duration: 4.00 simulated years\n")
            output.write("Population scale factor relative to calibration targets: 100.0000\n")
            _write_scoped_death_header(output, tables)
            _write_scoped_death_reporting(output, tables)
        report = snapshot.read_text(encoding="utf-8")
        self.assertIn(f"Scoped infection-death schema: {FULL_DEATH_SCHEMA}", report.splitlines())
        self.assertEqual(report.count(FULL_DEATH_SCHEMA), 1)
        parsed = parse_file(snapshot)
        self.assertEqual(parsed["meta"]["scoped_death_schema"], FULL_DEATH_SCHEMA)
        self.assertNotIn("scoped_death_sidecar_sha256", parsed["meta"])
        self.assertEqual(parsed["meta"]["scoped_death_full_sha256"], tables.full_sha256)
        result = paper.make_figure_14_infection_deaths_by_region_age([parsed], self.root)
        self.assertEqual(result["n_runs"], 1)
        page = self.root / paper.FIGURES_DIRNAME / f"{paper._F14_STEM}.html"
        self.assertIn("Annual death counts", page.read_text(encoding="utf-8"))
        del parsed["meta"]["scoped_death_full_sha256"]
        counts, problems = paper._figure_14_run_counts([parsed])
        self.assertTrue(counts.empty)
        self.assertTrue(problems)

    def test_present_companion_must_agree_even_outside_selected_steps(self):
        self.publish_fixture(with_companion=True)
        values, reason = self.load()
        self.assertIsNone(reason)
        self.assertEqual(values.attrs["sidecar_sha256"], self.record["outputs"]["scoped_deaths"]["sha256"])
        # Keep both regional and global totals correct, but change one age.
        for prefix in ("scoped_deaths_north_america_age_", "scoped_deaths_age_"):
            self.side.loc[0, prefix + "0_5_sepsis"] = 1
            self.side.loc[0, prefix + "6_14_sepsis"] = 1
        self.publish_fixture(with_companion=True)
        with self.assertRaisesRegex(ValueError, "disagree with native S91"):
            self.load([35039])

    def test_s91_s90_and_s98_are_checked_per_day_per_cause(self):
        for column, reason in (("africa_prop_age_0_5_deaths_sepsis", "S91 and S90"),
                               ("africa_deaths_sepsis", "S91 and S90"),
                               ("deaths_sepsis_model_scope", "S90 and S98")):
            with self.subTest(column=column):
                self.full.loc[1, column] = 1
                self.publish_fixture()
                with self.assertRaisesRegex(ValueError, reason):
                    self.load()
                self.full.loc[1, column] = 0

    def test_unverified_changed_or_wrong_repeat_inputs_do_not_authorize_full_counts(self):
        self.full.to_csv(self.path, index=False)
        values, reason = self.load()
        self.assertIsNone(values)
        self.assertTrue(reason)
        self.publish_fixture()
        raw = self.path.read_bytes()
        altered = raw.replace(b",42,", b",43,", 1)
        self.assertNotEqual(raw, altered)
        self.path.write_bytes(altered)
        with self.assertRaisesRegex(ValueError, "does not match"):
            self.load()
        self.record["identity"]["repeat_id"] = 3
        self.publish_fixture()
        with self.assertRaisesRegex(ValueError, "does not match"):
            self.load()
