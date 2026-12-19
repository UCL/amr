import unittest

import numpy as np
import pandas as pd

from amr_simulation_output_analysis.calibration_summary import (
    _calculate_age_region_death_rate_table,
)


class AgeGroupExposureTests(unittest.TestCase):
    def rates(
        self,
        populations,
        shares,
        *,
        sepsis_deaths=(1, 1),
        non_sepsis_deaths=(0, 0),
        index=(17, 4),
    ):
        frame = pd.DataFrame(
            {
                "africa_population": populations,
                "africa_prop_age_0_5": shares,
                "africa_prop_age_0_5_deaths_sepsis": sepsis_deaths,
                "africa_prop_age_0_5_deaths_infection_non_sepsis": non_sepsis_deaths,
                "europe_population": [100, 100],
                "europe_prop_age_0_5": [0.5, 0.5],
                "europe_prop_age_0_5_deaths_sepsis": [0, 0],
                "europe_prop_age_0_5_deaths_infection_non_sepsis": [0, 0],
            },
            index=index,
        )
        original = frame.copy(deep=True)
        rates = _calculate_age_region_death_rate_table(frame, 2 / 365).set_index(
            "Age Group"
        )
        pd.testing.assert_frame_equal(frame, original)
        return rates

    def test_daily_population_and_share_are_paired_before_aggregation(self):
        rates = self.rates([100, 200], [0.2, 0.5])
        self.assertAlmostEqual(
            rates.loc["0-5yr", "Africa"],
            2 / (120 / 365) * 100_000,
        )

        # The same marginal population and share series produce a different
        # exposure when their within-day pairing changes.
        changed_pairing = self.rates([100, 200], [0.5, 0.2])
        self.assertAlmostEqual(
            changed_pairing.loc["0-5yr", "Africa"],
            2 / (90 / 365) * 100_000,
        )
        self.assertNotEqual(
            rates.loc["0-5yr", "Africa"],
            changed_pairing.loc["0-5yr", "Africa"],
        )

    def test_reordering_complete_daily_observations_does_not_change_rate(self):
        rates = self.rates([100, 200], [0.2, 0.5], index=(17, 4))
        reordered = self.rates([200, 100], [0.5, 0.2], index=(4, 17))
        self.assertEqual(
            rates.loc["0-5yr", "Africa"],
            reordered.loc["0-5yr", "Africa"],
        )

    def test_constant_population_or_share_preserves_existing_result(self):
        for populations, shares, person_days in (
            ([100, 100], [0.2, 0.5], 70),
            ([100, 200], [0.2, 0.2], 60),
        ):
            with self.subTest(populations=populations, shares=shares):
                actual = self.rates(populations, shares).loc["0-5yr", "Africa"]
                self.assertAlmostEqual(actual, 2 / (person_days / 365) * 100_000)

    def test_numeric_text_denominators_are_coerced(self):
        actual = self.rates(["100", "200"], ["0.2", "0.5"]).loc[
            "0-5yr", "Africa"
        ]
        self.assertAlmostEqual(actual, 2 / (120 / 365) * 100_000)

    def test_missing_or_invalid_denominator_observation_is_unavailable(self):
        invalid_inputs = (
            ([100, np.nan], [0.2, 0.5]),
            ([100, 200], [0.2, None]),
            ([100, np.inf], [0.2, 0.5]),
            ([100, 200], [0.2, -np.inf]),
            ([100, -1], [0.2, 0.5]),
            ([100, 200], [0.2, -0.1]),
            ([100, 200], [0.2, 1.1]),
            ([100, 200], [0.2, "unknown"]),
        )
        for populations, shares in invalid_inputs:
            with self.subTest(populations=populations, shares=shares):
                rates = self.rates(populations, shares)
                self.assertTrue(pd.isna(rates.loc["0-5yr", "Africa"]))
                self.assertEqual(rates.loc["0-5yr", "Europe"], 0)

    def test_missing_denominator_column_is_unavailable(self):
        frame = pd.DataFrame(
            {
                "africa_population": [100, 200],
                "africa_prop_age_0_5_deaths_sepsis": [1, 1],
                "africa_prop_age_0_5_deaths_infection_non_sepsis": [0, 0],
            }
        )
        original = frame.copy(deep=True)
        rates = _calculate_age_region_death_rate_table(frame, 2 / 365).set_index(
            "Age Group"
        )
        self.assertTrue(pd.isna(rates.loc["0-5yr", "Africa"]))
        pd.testing.assert_frame_equal(frame, original)

    def test_zero_exposure_is_unavailable_but_zero_deaths_is_zero(self):
        self.assertTrue(
            pd.isna(self.rates([100, 200], [0, 0]).loc["0-5yr", "Africa"])
        )
        self.assertEqual(
            self.rates(
                [100, 200],
                [0.2, 0.5],
                sepsis_deaths=(0, 0),
                non_sepsis_deaths=(0, 0),
            ).loc["0-5yr", "Africa"],
            0,
        )
        self.assertAlmostEqual(
            self.rates(
                [0, 200],
                [0, 0.5],
                sepsis_deaths=(0, 1),
            ).loc["0-5yr", "Africa"],
            1 / (100 / 365) * 100_000,
        )


if __name__ == "__main__":
    unittest.main()
