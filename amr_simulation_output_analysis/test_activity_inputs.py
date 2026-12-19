"""Commit-bound inputs for the optional global activity plot."""

import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import compute_global_antibiotic_activity as activity


class ActivityInputTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "amr-config.toml"

    def test_signed_values_days_and_inactive_entries_match_the_native_identity(self):
        # A one-key example in each family pins the Rust identity encoding.
        encoded = (
            b"amr-matched-baseline-inputs-v1\0"
            b"N\x00\x00\x00\x00\x00\x00\x00\x01n\xc0\x00\x00\x00\x00\x00\x00\x00"
            b"S\x00\x00\x00\x00\x00\x00\x00\x01s\x00\x00\x00\x00\x00\x00\x00\x01a"
            b"D\x00\x00\x00\x00\x00\x00\x00\x01d\x00\x00\x00\x00\x00\x00\x00\x02"
        )
        self.assertEqual(
            activity._scientific_identity({"n": -2.0}, {"s": "a"}, {"d": 2}),
            hashlib.sha256(encoded).hexdigest(),
        )

    def test_table_order_is_explicit_and_raw_changes_invalidate_even_clamped_values(self):
        table = """[run]
population_size = 1024
time_steps = 35040
base_seed = 17
workers = 20
[parameters.a]
"drug_b_for_bacteria_example_spp._potency_when_no_r" = 1.5
[parameters.b]
"drug_a_for_bacteria_example_spp._potency_when_no_r" = 2.5e-1
[introduction_days]
"b" = 42
"a" = 0
[inactive.numeric]
"legacy" = 1.0
[inactive.conditional]
"fallback" = 0.0
[inactive.text]
"template" = "a"
"""
        expected = activity._scientific_identity(
            {
                "drug_a_for_bacteria_example_spp._potency_when_no_r": 0.25,
                "drug_b_for_bacteria_example_spp._potency_when_no_r": 1.5,
                "legacy": 1.0, "fallback": 0.0,
            },
            {"template": "a"}, {"a": 0, "b": 42},
        )
        with (
            patch.object(activity, "DRUG_NAMES", ("a", "b")),
            patch.object(activity, "BACTERIA_NAMES", ("example_spp.",)),
        ):
            for header in ("", "# Versioned settings\nformat_version\t=\t2 # format\n"):
                with self.subTest(header=header):
                    self.path.write_text(header + table)
                    matrix, days = activity.load_activity_tables(self.path, expected)
                    self.assertEqual(matrix["example_spp."].tolist(), [0.25, 1.0])
                    self.assertEqual(days, {"a": 0, "b": 42})

            for version in ("1", "3", "2.0", '"2"', "true"):
                with self.subTest(version=version):
                    self.path.write_text(f"format_version = {version}\n" + table)
                    with self.assertRaisesRegex(ValueError, "format_version"):
                        activity.load_activity_tables(self.path, expected)

            for before, after, message in (
                ("1.5", "2.0", "scientific inputs differ"),
                ('"b" = 42', '"b" = 43', "scientific inputs differ"),
                ('"b" = 42', '"b" = true', "Invalid introduction day"),
                ("2.5e-1", "nan", "Invalid numeric"),
                ('"fallback"', '"legacy"', "Duplicate parameter"),
            ):
                with self.subTest(change=after):
                    self.path.write_text(table.replace(before, after))
                    with self.assertRaisesRegex(ValueError, message):
                        activity.load_activity_tables(self.path, expected)
