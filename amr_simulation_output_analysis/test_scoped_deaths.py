import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from .scoped_deaths import (
    AGE_GROUPS,
    CAUSES,
    REGIONS,
    SCOPED_DEATH_SCHEMA,
    _expected_columns,
    calculate_scoped_death_tables,
    load_scoped_death_sidecar,
)


def full_frame(steps=(100, 101), run_id=42):
    rows = len(steps)
    data = {
        "time_step": list(steps),
        "run_id": [run_id] * rows,
        "policy_option": [0] * rows,
        "deaths_sepsis_model_scope": [0] * rows,
        "deaths_infection_non_sepsis_model_scope": [0] * rows,
    }
    for region, _, _ in REGIONS:
        data[f"{region}_population"] = [1000] * rows
        for age, _, _ in AGE_GROUPS:
            data[f"{region}_prop_age_{age}"] = [0.2] * rows
            for cause in CAUSES:
                data[f"{region}_prop_age_{age}_deaths_{cause}"] = [0] * rows
    return pd.DataFrame(data)


def sidecar_frame(steps=(100, 101), run_id=42, repeat_id=2):
    rows = len(steps)
    data = {column: [0] * rows for column in _expected_columns()}
    data.update({
        "schema_version": [SCOPED_DEATH_SCHEMA] * rows,
        "source_commit": ["a" * 40] * rows,
        "binary_sha256": ["b" * 64] * rows,
        "artifact_id": ["123456_repeat_2"] * rows,
        "time_step": list(steps),
        "run_id": [run_id] * rows,
        "repeat_id": [repeat_id] * rows,
        "policy_option": [0] * rows,
        "scoped_deaths_collected": [1] * rows,
    })
    frame = pd.DataFrame(data)
    frame.attrs.update({
        "schema_version": SCOPED_DEATH_SCHEMA,
        "source_commit": "a" * 40,
        "binary_sha256": "b" * 64,
        "artifact_id": "123456_repeat_2",
        "numeric_run_id": run_id,
        "sidecar_sha256": "c" * 64,
    })
    return frame


def add_death(sidecar, full, row, region, age, cause, count):
    sidecar.loc[row, f"scoped_deaths_{region}_age_{age}_{cause}"] += count
    sidecar.loc[row, f"scoped_deaths_{region}_{cause}"] += count
    sidecar.loc[row, f"scoped_deaths_age_{age}_{cause}"] += count
    sidecar.loc[row, f"scoped_deaths_{cause}_total"] += count
    full.loc[row, f"deaths_{cause}_model_scope"] += count
    full.loc[row, f"{region}_prop_age_{age}_deaths_{cause}"] += count


class ScopedDeathLoaderTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.full_path = self.root / "simulation_summary_123456_repeat_2.csv"
        self.sidecar_path = self.root / "scoped_deaths_123456_repeat_2.csv"
        self.full = full_frame()
        self.sidecar = sidecar_frame()

    def tearDown(self):
        self.temp.cleanup()

    def write(self):
        self.sidecar.to_csv(self.sidecar_path, index=False)

    def load(self, selected=(100, 101), chunk_size=512):
        return load_scoped_death_sidecar(
            self.full_path,
            self.full,
            selected,
            chunk_size=chunk_size,
        )

    def test_nonzero_zero_and_disjoint_causes_reconcile_to_s98(self):
        add_death(self.sidecar, self.full, 0, "north_america", "0_5", "sepsis", 2)
        add_death(self.sidecar, self.full, 1, "africa", "80plus", "infection_non_sepsis", 3)
        self.write()
        loaded, unavailable = self.load()
        self.assertIsNone(unavailable)
        self.assertEqual(loaded.attrs["source_commit"], "a" * 40)
        self.assertEqual(loaded.attrs["binary_sha256"], "b" * 64)
        self.assertEqual(loaded.attrs["artifact_id"], "123456_repeat_2")
        self.assertEqual(loaded.attrs["numeric_run_id"], 42)
        self.assertRegex(loaded.attrs["sidecar_sha256"], r"^[0-9a-f]{64}$")
        self.assertEqual(int(loaded["scoped_deaths_sepsis_total"].sum()), 2)
        self.assertEqual(int(loaded["scoped_deaths_infection_non_sepsis_total"].sum()), 3)

    def test_chunked_loading_keeps_only_selected_window(self):
        self.full = full_frame(range(10))
        self.sidecar = sidecar_frame(range(10))
        self.write()
        with patch.object(pd, "read_csv", wraps=pd.read_csv) as reader:
            loaded, unavailable = self.load(selected=range(2, 8), chunk_size=3)
        self.assertIsNone(unavailable)
        self.assertEqual(loaded["time_step"].tolist(), list(range(2, 8)))
        self.assertEqual(loaded.attrs["peak_chunk_rows"], 3)
        self.assertTrue(any(call.kwargs.get("chunksize") == 3 for call in reader.call_args_list))

    def test_absent_sidecar_is_unavailable_and_broad_counts_are_not_fallback(self):
        self.full["north_america_prop_age_0_5_deaths_sepsis"] = [9, 9]
        loaded, unavailable = self.load()
        self.assertIsNone(loaded)
        self.assertIn("absent", unavailable)

    def test_rejects_global_region_age_and_broad_subset_mismatches(self):
        add_death(self.sidecar, self.full, 0, "north_america", "0_5", "sepsis", 1)
        cases = (
            ("scoped_deaths_sepsis_total", 2, "global sepsis marginal"),
            ("scoped_deaths_north_america_sepsis", 2, "regional sepsis marginals"),
            ("scoped_deaths_age_0_5_sepsis", 2, "age sepsis marginals"),
        )
        for column, value, message in cases:
            with self.subTest(column=column):
                original = self.sidecar.loc[0, column]
                self.sidecar.loc[0, column] = value
                self.write()
                with self.assertRaisesRegex(ValueError, message):
                    self.load()
                self.sidecar.loc[0, column] = original
        self.full.loc[0, "north_america_prop_age_0_5_deaths_sepsis"] = 0
        self.write()
        with self.assertRaisesRegex(ValueError, "broad S91"):
            self.load()

    def test_rejects_partial_axes_identity_collection_and_time(self):
        cases = (
            ("drop", "scoped_deaths_oceania_age_80plus_sepsis", "axes are incomplete"),
            ("set", ("repeat_id", 0), "repeat_id"),
            ("set", ("scoped_deaths_collected", 0), "collection marker"),
            ("set", ("policy_option", 1), "policy_option"),
            ("set", ("time_step", 999), "time_step rows"),
            ("set", ("source_commit", "not-a-commit"), "source commit"),
            ("set", ("binary_sha256", "not-a-build"), "executable SHA-256"),
            ("set", ("artifact_id", "654321_repeat_2"), "artifact_id"),
        )
        for action, payload, message in cases:
            with self.subTest(payload=payload):
                frame = sidecar_frame()
                if action == "drop":
                    frame = frame.drop(columns=[payload])
                else:
                    column, value = payload
                    frame.loc[0, column] = value
                frame.to_csv(self.sidecar_path, index=False)
                with self.assertRaisesRegex(ValueError, message):
                    self.load()


class ScopedDeathTableTests(unittest.TestCase):
    def test_counts_scale_once_and_rates_use_paired_person_days(self):
        full = full_frame()
        sidecar = sidecar_frame()
        full["north_america_prop_age_0_5"] = [0.5, 0.5]
        add_death(sidecar, full, 0, "north_america", "0_5", "sepsis", 2)
        sidecar.attrs.update({
            "schema_version": SCOPED_DEATH_SCHEMA,
            "source_commit": "a" * 40,
            "binary_sha256": "b" * 64,
            "artifact_id": "123456_repeat_2",
            "numeric_run_id": 42,
            "sidecar_sha256": "c" * 64,
        })
        tables = calculate_scoped_death_tables(
            sidecar,
            full,
            window_years=2 / 365,
            scale_factor=10,
            observation_window="2022-2025; baseline policy 0",
        )
        age = tables.age_table.set_index("Age Group")
        region = tables.region_table.set_index("Region")
        self.assertEqual(age.loc["0-5", "Simulated deaths (window)"], 2)
        self.assertEqual(age.loc["0-5", "Annual deaths (scaled)"], 3650)
        self.assertEqual(region.loc["North America", "Annual deaths (scaled)"], 3650)
        rate = tables.age_region_rates.set_index("Age Group").loc["0-5yr", "N. America"]
        self.assertAlmostEqual(rate, 73000.0)
        self.assertEqual(tables.age_region_rates.set_index("Age Group").loc["6-14yr", "N. America"], 0.0)

    def test_invalid_or_zero_exposure_is_unavailable_but_zero_deaths_positive_exposure_is_zero(self):
        full = full_frame()
        sidecar = sidecar_frame()
        full.loc[0, "africa_prop_age_0_5"] = np.nan
        full["oceania_population"] = 0
        tables = calculate_scoped_death_tables(
            sidecar,
            full,
            window_years=2 / 365,
            scale_factor=1,
            observation_window="2022-2025; baseline policy 0",
        )
        rates = tables.age_region_rates.set_index("Age Group")
        self.assertTrue(np.isnan(rates.loc["0-5yr", "Africa"]))
        self.assertTrue(np.isnan(rates.loc["0-5yr", "Oceania"]))
        self.assertEqual(rates.loc["0-5yr", "Europe"], 0.0)


if __name__ == "__main__":
    unittest.main()
