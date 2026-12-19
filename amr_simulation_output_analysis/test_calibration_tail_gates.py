import unittest
from io import StringIO
from types import SimpleNamespace
from unittest.mock import patch

import pandas as pd
import numpy as np

from .calibration_summary import (
    RESISTANCE_SIM_COL,
    RESISTANCE_TARGET_COL,
    _calculate_calibration_score,
    _write_calibration_score_summary,
)
from .parse_calibration import aggregate, parse_file


def targets() -> SimpleNamespace:
    return SimpleNamespace(
        target_year=2025,
        headline_metrics=[],
        calibration_score_config={
            "cap": 4.0,
            "weights": {"resistance": 1.0},
            "thresholds": {},
            "gates": {
                "infection_resistance_distance_percentile": {
                    "percentile": 99.0,
                    "max": 4.0,
                }
            },
            "resistance": {
                "component_weights": {"infection": 4.0, "average": 1.0},
                "tolerances_pp": {"infection": 10.0, "average": 10.0},
            },
        },
    )


def rows(extreme: int) -> pd.DataFrame:
    return pd.DataFrame([
        {
            "Bacteria": f"Bacterium {i}", "Drug": "ampicillin", "Note": "",
            RESISTANCE_SIM_COL: 60.0 if i < extreme else 0.0,
            RESISTANCE_TARGET_COL: 0.0,
            "Average resistant simulation": 0.0,
            "Average resistant target": 0.0,
        }
        for i in range(100)
    ])


def score(extreme: int, frame=None) -> dict:
    return _calculate_calibration_score(
        targets(), pd.DataFrame(), pd.DataFrame(), rows(extreme) if frame is None else frame,
        pd.DataFrame(), pd.DataFrame(), {"weighted_overall_abs_delta": 60.0},
    )


class TailGateTests(unittest.TestCase):
    def test_p99_uses_uncapped_distance_while_score_remains_capped(self):
        result = score(2)
        block = result["block_rows"].set_index("Block").loc["Infection resistance"]
        gate = result["gate_rows"].set_index("Gate").loc[
            "Infection-resistance normalized distance p99"
        ]
        self.assertAlmostEqual(block["Score"], 0.064)
        self.assertEqual(gate["Value"], 6.0)
        self.assertEqual(gate["Threshold"], 4.0)
        self.assertEqual(gate["Operator"], "<=")
        self.assertEqual(gate["Passed"], "no")

    def test_linear_quantile_allows_one_extreme_but_reports_worst(self):
        gate = score(1)["gate_rows"].set_index("Gate").loc[
            "Infection-resistance normalized distance p99"
        ]
        self.assertAlmostEqual(gate["Value"], 0.06)
        self.assertEqual(gate["Passed"], "yes")
        self.assertIn("worst=6.00", gate["Detail"])

    def test_empty_distribution_is_explicit_failure(self):
        gate = score(0, pd.DataFrame())["gate_rows"].set_index("Gate").loc[
            "Infection-resistance normalized distance p99"
        ]
        self.assertEqual(gate["Passed"], "no")
        self.assertIn("unavailable", gate["Reason"])

    def test_single_pair_boundary_and_invalid_configuration(self):
        frame = rows(0).iloc[[0]].copy()
        frame[RESISTANCE_SIM_COL] = 40.0
        self.assertEqual(score(0, frame)["gate_rows"].iloc[-1]["Passed"], "yes")
        frame[RESISTANCE_SIM_COL] = 40.0001
        self.assertEqual(score(0, frame)["gate_rows"].iloc[-1]["Passed"], "no")
        for field, value in (("percentile", -1), ("percentile", 101), ("percentile", np.inf), ("max", -1), ("max", np.inf)):
            configured = targets()
            configured.calibration_score_config["gates"]["infection_resistance_distance_percentile"][field] = value
            with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                _calculate_calibration_score(configured, pd.DataFrame(), pd.DataFrame(), frame, pd.DataFrame(), pd.DataFrame(), {"weighted_overall_abs_delta": 0.0})

    def test_invalid_eligible_pair_is_unavailable_not_dropped(self):
        frame = rows(0).iloc[:2].copy()
        frame[RESISTANCE_SIM_COL] = frame[RESISTANCE_SIM_COL].astype(object)
        frame.loc[0, RESISTANCE_SIM_COL] = "bad"
        gate = score(0, frame)["gate_rows"].iloc[-1]
        self.assertEqual(gate["Passed"], "no")
        self.assertIn("lack finite numeric", gate["Reason"])

    def test_present_invalid_tolerance_rejected_but_missing_uses_default(self):
        configured = targets()
        configured.calibration_score_config["resistance"]["tolerances_pp"].pop("infection")
        result = _calculate_calibration_score(configured, pd.DataFrame(), pd.DataFrame(), rows(1), pd.DataFrame(), pd.DataFrame(), {"weighted_overall_abs_delta": 0.0})
        self.assertIn("p99", result["gate_rows"].iloc[-1]["Gate"])
        for value in (0, -1, np.nan, np.inf, "bad"):
            configured = targets()
            configured.calibration_score_config["resistance"]["tolerances_pp"]["infection"] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                _calculate_calibration_score(configured, pd.DataFrame(), pd.DataFrame(), rows(1), pd.DataFrame(), pd.DataFrame(), {"weighted_overall_abs_delta": 0.0})

    def test_zero_score_cannot_mask_a_missing_reference_in_the_snapshot(self):
        pairs = rows(0)
        pairs.loc[0, RESISTANCE_TARGET_COL] = np.nan
        result = score(0, pairs)
        stream = StringIO()
        _write_calibration_score_summary(stream, result)
        with patch("amr_simulation_output_analysis.parse_calibration._read",
                   return_value=stream.getvalue().splitlines()):
            parsed = parse_file("calibration_summary_123456.txt")
        summary = parsed["calibration_score"]
        self.assertEqual(float(summary["Overall score"]), 0.0)
        self.assertEqual(summary["Acceptance gates"], "incomplete")
        self.assertEqual(summary["Checks unavailable"], "1 of 1")
        self.assertEqual(parsed["acceptance_gates"].iloc[0]["Passed"], "no")

    def test_report_parser_and_keyed_aggregation_preserve_gate_truth(self):
        result = score(2)
        stream = StringIO()
        _write_calibration_score_summary(stream, result)
        stream.write("Headline Metrics\nMetric  Simulation\nExample  1\n")
        with patch("amr_simulation_output_analysis.parse_calibration._read", return_value=stream.getvalue().splitlines()):
            parsed = parse_file("calibration_summary_123456.txt")
        gate = parsed["acceptance_gates"].iloc[0]
        self.assertEqual(gate["Passed"], "no")
        self.assertIn("limit 4.00", gate["Detail"])
        self.assertEqual(len(parsed["headline_metrics"]), 1)
        passing = parsed.copy()
        passing["acceptance_gates"] = parsed["acceptance_gates"].copy()
        passing["acceptance_gates"].loc[:, "Passed"] = "yes"
        passing["meta"] = {"run_id": "1"}
        parsed["meta"] = {"run_id": "2"}
        aggregated = aggregate([passing, parsed])["acceptance_gates"]
        self.assertEqual(len(aggregated), len(parsed["acceptance_gates"]))
        self.assertEqual(aggregated.iloc[0]["Passed"], "no")
        missing = {"meta": {"run_id": "3"}, "acceptance_gates": pd.DataFrame()}
        absent = {"meta": {"run_id": "4"}}
        for incomplete in (missing, absent):
            combined = aggregate([passing, incomplete])["acceptance_gates"]
            self.assertEqual(combined.iloc[0]["Passed"], "no")
            self.assertIn("missing in 1/2 runs", combined.iloc[0]["Detail"])


if __name__ == "__main__":
    unittest.main()
