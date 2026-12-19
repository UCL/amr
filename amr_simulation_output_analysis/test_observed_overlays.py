"""No unverified row should reach an observed line, interval or legend."""

import unittest
from unittest.mock import patch

import pandas as pd

from .data_loader import DataCache
from .empirical import data_loader as overlays
from .empirical import enhanced_empirical_loader as integrated


def observation(**changes):
    return {
        "year": 2020,
        "mean": 0.25,
        "overlay_provenance_class": "observed_comparison",
        "generated": False,
        "generation_method": "not_generated",
        "source_id": "fixture",
        "source_url_or_doi": "https://example.test/fixture",
        "reference_year": "2020",
        "uncertainty": "fixture interval",
        "rationale": "Test fixture",
        "last_reviewed": "2026-12-16",
        **changes,
    }


class OverlayTests(unittest.TestCase):
    def test_loaders_ignore_legacy_files_and_unregistered_directories(self):
        with patch.object(pd, "read_csv") as read:
            for load in (
                overlays.load_empirical_calibration_data,
                integrated.load_integrated_empirical_data,
                integrated.load_empirical_calibration_data,
                integrated.IntegratedEmpiricalLoader("unregistered").load_integrated_empirical_data,
            ):
                result = load()
                self.assertEqual(len(result), 7)
                self.assertTrue(all(frame is None for frame in result.values()))
            read.assert_not_called()

    def test_missing_provenance_fields_or_source_labels_never_authorize_observations(self):
        for key in overlays.OBSERVATION_FIELDS:
            with self.subTest(field=key):
                row = observation(source_quality="high_quality_surveillance")
                row.pop(key)
                self.assertIsNone(overlays.observed_rows(pd.DataFrame([row])))
                row[key] = " "
                self.assertIsNone(overlays.observed_rows(pd.DataFrame([row])))
        raw = pd.DataFrame([{"mean": 0.75, "year": 2020, "source_quality": "WHO GLASS"}])
        self.assertEqual(overlays.get_empirical_data_for_plot(raw), (None,) * 4)

    def test_invalid_or_contradictory_metadata_is_filtered_before_averaging(self):
        unverified = "source_informed_best_guess_placeholder_provenance_unverified"
        rows = [
            observation(generated=True),
            observation(generated="true"),
            observation(generation_method="generated"),
            observation(overlay_provenance_class="generated_best_guess_placeholder"),
            observation(overlay_provenance_class=unverified),
            observation(reference_year="unknown"),
            observation(source_url_or_doi="uncited"),
            observation(source_id=None),
            observation(last_reviewed="invalid"),
        ]
        for row in rows:
            row["mean"] = 1.0
        frame = pd.DataFrame([observation(), *rows])
        years, means, _, _ = overlays.get_empirical_data_for_plot(frame)
        self.assertEqual(years.tolist(), [90])
        self.assertEqual(means.tolist(), [0.25])
        self.assertEqual(len(frame), 10)
        self.assertIsNone(overlays.observed_rows(frame.iloc[1:]))

    def test_cache_revalidates_preloaded_rows_and_returns_independent_frames(self):
        frames = {"deaths": pd.DataFrame([
            observation(source_url_or_doi="10.1234/fixture", eligible_as_observed_comparison=True),
            observation(eligible_as_observed_comparison=False),
        ])}
        with patch.object(DataCache, "_instance", None):
            cache = DataCache()
            with patch.object(overlays, "load_empirical_calibration_data", return_value=frames):
                result = cache.get_empirical_data(force_reload=True)
            self.assertEqual(len(result["deaths"]), 1)
            result["deaths"].loc[:, "mean"] = 1.0
            self.assertEqual(cache.get_empirical_data()["deaths"]["mean"].tolist(), [0.25])
            frames["deaths"]["generated"] = True
            self.assertIsNone(cache.get_empirical_data()["deaths"])


if __name__ == "__main__":
    unittest.main()
