"""Full CSV observations use the same daily bounds as the regional companion."""

import unittest

import numpy as np
import pandas as pd

from . import calibration_summary as report


INFECTED = "alpha_currently_infected"
POSITIVE = "alpha_infected_with_any_r_positive_drug_a"
SUM = "alpha_sum_any_r_drug_a"


def frame(infected=(1, 99), positive=(1, 9), sums=(0.2, 7.2)):
    return pd.DataFrame({
        INFECTED: infected, POSITIVE: positive, SUM: sums,
        "drug_a_currently_on_drug": 0,
    })


def table(data, expanded=None):
    targets = pd.DataFrame([{
        "Bacteria": "Alpha", "drug": "drug_a", "bacteria_slug": "alpha",
        "drug_slug": "drug_a", "target": 0.25, "reason": "",
    }])
    return report._calculate_resistance_table(
        data, data, data if expanded is None else expanded, targets, average_targets=targets,
    ).iloc[0]


class FullResistanceObservationTests(unittest.TestCase):
    def test_sums_over_days_and_explicit_target_are_unchanged(self):
        data = frame()
        before = data.copy(deep=True)
        row = table(data)
        self.assertEqual(row[report.RESISTANCE_SIM_COL], 10.0)
        self.assertEqual(row[report.RESISTANCE_TARGET_COL], 25.0)
        self.assertAlmostEqual(row["Average resistant simulation"], 74.0)
        self.assertEqual((row["Infected person-days"], row["Resistant person-days"]), (100, 10))
        pd.testing.assert_frame_equal(data, before)

    def test_no_exposure_and_recorded_zero_are_distinct(self):
        for infected, expected in ((0, np.nan), (3, 0.0)):
            row = table(frame([infected], [0], [0.0]))
            np.testing.assert_equal(row[report.RESISTANCE_SIM_COL], expected)
            self.assertTrue(pd.isna(row["Average resistant simulation"]))

    def test_invalid_day_fails_before_filtering_or_summing(self):
        for infected, positive, total in (
            (0, 1, 0.1), (1, 2, 0.5), (2, 0, 0.1), (2, 0, 1e-12), (2, 1, 1.000000002),
        ):
            data = frame([infected, 99], [positive, 9], [total, 7.2])
            with self.subTest(data=(infected, positive, total)), self.assertRaises(ValueError):
                table(data)

    def test_missing_and_invalid_fields_do_not_become_measurements(self):
        for column in (INFECTED, POSITIVE, SUM):
            invalid = [True, None, -1, np.inf, "bad"]
            if column != SUM:
                invalid.append(1.5)
            for value in invalid:
                data = frame()
                data[column] = [value, 1]
                with self.subTest(column=column, value=value), self.assertRaisesRegex(ValueError, column):
                    table(data)
        for column in (INFECTED, POSITIVE, SUM):
            with self.subTest(missing=column), self.assertRaisesRegex(ValueError, column):
                table(frame().drop(columns=column))

    def test_absent_axis_remains_unavailable_without_inventing_a_pair(self):
        row = table(frame().drop(columns=[INFECTED, POSITIVE, SUM]))
        self.assertIn("not modelled", row["Note"])
        self.assertTrue(pd.isna(row[report.RESISTANCE_SIM_COL]))

    def test_count_comparison_is_exact_before_float_conversion(self):
        for counts in ((2**53, 2**53 + 1, 0), (2**53, 2**53, 2**53 + 1), (float(2**53), 1, 1)):
            with self.subTest(counts=counts), self.assertRaises(ValueError):
                table(frame(*([value] for value in counts)))
        self.assertEqual(table(frame([2**53], [2**53], [2**53]))[report.RESISTANCE_SIM_COL], 100.0)
        self.assertEqual(table(frame([1], [1], [1.000000001]))["Average resistant simulation"], 100.0)

    def test_direct_conditional_checks_the_infection_stock_and_never_substitutes_a_sum(self):
        for data in (frame().drop(columns=POSITIVE), frame([1], [2], [1.0]), frame([5], [0], [0.1])):
            with self.assertRaises(ValueError):
                report._compute_average_resistant_stats(data, SUM, POSITIVE)
        rounded = frame([2**24 + 3], [2**24 + 3], np.array([2**24 + 3], dtype=np.float32))
        self.assertEqual(report._compute_average_resistant_stats(rounded, SUM, POSITIVE),
                         (100.0, float(2**24 + 3), False))

    def test_single_window_matches_independent_checks_with_different_daily_masks(self):
        for dtype in ("int8", "uint64", "Int64"):
            data = frame([0, 5, 10], [0, 0, 3], np.array([0, 0, 0.75], dtype=np.float32))
            data = data.astype({INFECTED: dtype, POSITIVE: dtype})
            with self.subTest(dtype=dtype):
                same = table(data)
                pd.testing.assert_series_equal(same, table(data, data.copy()), check_exact=True)
                self.assertEqual(same[report.RESISTANCE_SIM_COL], 20.0)
                self.assertEqual(same["Average resistant simulation"], 25.0)
                self.assertEqual((same["Infected person-days"], same["Resistant person-days"]), (15, 3))

    def test_duplicate_nullable_negative_and_large_integers_fail_at_the_first_bad_field(self):
        data = frame()
        invalid = [
            (pd.concat([data, data[[POSITIVE]]], axis=1), POSITIVE),
            (frame([1], pd.array([pd.NA], dtype="Int64"), [0]), POSITIVE),
            (frame(np.array([-1], dtype=np.int8), [-1], [-1]), INFECTED),
            (frame([2**63 + 1], [2**63 + 2], [0]), POSITIVE),
            (frame([2**63 + 1], [2**63], [2**63 + 1]), SUM),
        ]
        for observations, first in invalid:
            with self.subTest(first=first), self.assertRaisesRegex(ValueError, first):
                table(observations)

    def test_expanded_window_cannot_rescue_an_invalid_denominator(self):
        with self.assertRaisesRegex(ValueError, POSITIVE):
            table(frame(), expanded=frame([0], [1], [0.1]))
