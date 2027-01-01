"""The optional column view is scoped to one native run and one report."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

from . import daily_report_inputs as daily
from . import make_paper_tables as reports


class ChartCoverageTests(unittest.TestCase):
    def test_complete_chart_roster_and_pixels_are_checked_before_handoff(self):
        from io import BytesIO
        from types import SimpleNamespace
        import json
        from PIL import Image
        from . import batch_reports
        from .config import PlotConfig
        from .plotting import grouped_plots

        image = BytesIO()
        Image.new("RGB", (10, 10), "navy").save(image, format="PNG")
        png = image.getvalue()
        with TemporaryDirectory() as directory:
            home = Path(directory).resolve()
            root = home / "plots"
            root.mkdir()
            config = PlotConfig()
            config.output_dir = root
            config.simulation_run_id = "000042"
            run = SimpleNamespace(staging=home, plots=root, threads=2)
            groups = grouped_plots.selected_grouped_paths(config, "000042")
            self.assertEqual(len(groups), 12)
            for path in groups:
                path.write_bytes(png)

            (home / "other-details").write_text("{}")
            (home / "charts").write_text("[]")
            flag = "incidence_of_infection"
            row = dict(status="unavailable", relative_paths=[], reason="No observations")
            record = home / "chart-details"
            record.write_text(json.dumps({flag: row}))
            self.assertEqual(batch_reports._checked_plots(run, config)[1][flag], row)

            chart = root / flag / "sample_incidence_by_region.png"
            chart.parent.mkdir()
            chart.write_bytes(png)
            (home / "charts").write_text(json.dumps([["incidence", "sample", {}, 1]]))
            row.update(status="rendered", relative_paths=[chart.relative_to(root).as_posix()], reason=None)
            record.write_text(json.dumps({flag: row}))
            self.assertEqual(batch_reports._checked_plots(run, config)[1][flag], row)
            for path in (chart, sorted(groups)[0]):
                for data in (None, b"", png[:-1], png[:32], b"bad" + png[-12:]):
                    with self.subTest(path=path, length=None if data is None else len(data)):
                        if data is None:
                            path.unlink()
                        else:
                            path.write_bytes(data)
                        with self.assertRaises((OSError, ValueError, SyntaxError)):
                            batch_reports._checked_plots(run, config)
                        path.write_bytes(png)

    def test_independent_families_keep_empty_reasons_and_partial_coverage(self):
        from .config import PlotConfig
        from . import node_analysis_protocol as node
        from .plotting import detail_plots as detail

        first = "incidence_of_infection"
        second = "microbiome_resistance_microbiome_vs_infection"
        config = PlotConfig()
        config.incidence_of_infection = config.microbiome_resistance_microbiome_vs_infection = True
        frame = pd.DataFrame({"time_in_years": [0.0, 1.0]})
        rows = detail.prepare_detail_charts(frame, config, self.fail)
        self.assertEqual(set(rows), {first, second})
        self.assertIn("regional new-infection", rows[first]["reason"])
        self.assertIn("microbiome resistance", rows[second]["reason"])
        self.assertTrue(all(r["status"] == "unavailable" for r in rows.values()))

        frame["sample_resistant_microbiome_share"] = [0.1, 0.2]
        frame["sample_resistant_infection_share"] = [0.3, 0.4]
        charts = []
        with detail.capture_detail_results() as captured:
            detail.record_detail_results(detail.prepare_detail_charts(frame, config, charts.append))
            with self.assertRaises(ValueError):
                detail.record_detail_results(captured)
        self.assertEqual(len(charts), 1)
        relative = detail.chart_path(charts[0], config).as_posix()
        self.assertEqual(captured[second]["relative_paths"], [relative])
        workflow = node._detail_workflow([first, second], captured, {relative: {}}, None)
        self.assertEqual(workflow["status"], "rendered")
        self.assertEqual(workflow["coverage"], "partial")
        self.assertEqual(node._detail_workflow([first, second], captured, {}, None)["status"], "failed")


class Input:
    def __init__(self, path):
        self.path = path
        self.days = 2
        self.names = ["time_step", "simulation_summary_schema_version", "policy_option", "run_id", "count"]
        self.columns = {name: i for i, name in enumerate(self.names)}
        self.header_size = len(",".join(self.names)) + 1
        self.lines = ["0,18,0,4,1", "1,18,0,4,3"]
        self.offsets = [0, len(self.lines[0]) + 1, sum(len(row) + 1 for row in self.lines)]
        self.checked = 0

    def check(self):
        self.checked += 1

    def check_prefixes(self, make):
        if not all(line.startswith(make(day)) for day, line in enumerate(self.lines)):
            raise ValueError("Different daily identity")

    def inferred_frame(self, columns):
        values = [[int(row.split(",")[self.columns[c]]) for c in columns] for row in self.lines]
        return pd.DataFrame(values, columns=columns)


class DailyInputTests(unittest.TestCase):
    def test_matching_input_keeps_order_and_literal_offsets(self):
        with TemporaryDirectory() as root:
            path = (Path(root) / "summary.csv").resolve()
            supplied = Input(path)
            path.write_text(",".join(supplied.names) + "\n" + "\n".join(supplied.lines) + "\n")
            with daily.use_table(supplied, 4):
                self.assertIsNone(daily.current(path.with_name("other.csv")))
                self.assertIs(daily.current(path), supplied)
                self.assertEqual(reports._read_csv_selected(path, ["count", "time_step"]).to_dict("list"),
                                 {"time_step": [0, 1], "count": [1, 3]})
                _, offsets = daily.window(supplied, 1, 2)
                self.assertEqual(offsets, ((supplied.header_size + supplied.offsets[1], len(supplied.lines[1]) + 1),))
            self.assertIsNone(daily.current(path))
            self.assertGreater(supplied.checked, 0)

    def test_inferred_decimals_keep_the_portable_reader(self):
        tokens = [
            "0.003", "0.5", "-0.5", "1.0000000000000002",
            "0.00000000000000001", "0.99999999999999999", "1.1250000000000001",
        ]
        with TemporaryDirectory() as folder:
            path = (Path(folder) / "daily.csv").resolve()
            path.write_text("value\n" + "\n".join(tokens) + "\n", encoding="ascii")
            expected = reports._read_csv_selected(path, ["value"])
            self.assertEqual(expected["value"].iat[4], 1e-17)
            supplied = Input(path)
            supplied.columns["value"] = 0
            seen = []

            def decline(names):
                seen.append(names)
                raise ValueError("Uncertain decimal")

            supplied.inferred_frame = decline
            with daily.use_table(supplied, 4):
                result = reports._read_csv_selected(path, ["value"])
            self.assertEqual(seen, [["value"]])
            pd.testing.assert_frame_equal(result, expected, check_exact=True)

    def test_rejects_wrong_run_and_clears_on_interrupt(self):
        supplied = Input(Path("unrelated.csv").resolve())
        with self.assertRaisesRegex(ValueError, "Different daily identity"):
            with daily.use_table(supplied, 7):
                self.fail("Different run admitted")
        with self.assertRaises(KeyboardInterrupt):
            with daily.use_table(supplied, 4, exporter=object()):
                raise KeyboardInterrupt()
        self.assertIsNone(daily.current(supplied.path))
        self.assertIsNone(daily.export.get())
