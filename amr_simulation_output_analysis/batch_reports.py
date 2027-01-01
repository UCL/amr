"""Cooperative Default report tasks. Run only inside a private analysis directory.

One invocation owns its input views and exchange directory. All producer
files become visible by rename. The supervisor joins all writers before
the usual node protocol inventories the files and publishes the status.

The optional worker calls render(run, index, count) for each assigned slot,
then finish(run) once after all writers have exited. The session supplies
the native manifest (native), selected actions (selection), project root
(source), private paths (staging, plots, snapshot, outputs, cache), ordered
Full and regional tables (full, regional), a read concurrency hint (threads)
and verify(path, fingerprint) for native custody. No job or machine settings
are read here.
"""
from contextlib import ExitStack
from pathlib import Path
import hashlib
import json
import shutil
import time

import numpy as np
import pandas as pd
import pyarrow as pa

from . import calibration_summary as calibration
from . import data_loader, node_analysis_protocol as node, plot_provenance, regional_csv
from .cache_provenance import source_fingerprint
from .config import PlotConfig
from .plotting import detail_plots as detail, grouped_plots, grouped_render
from .polars_loader import preprocess_with_polars


def _wait(path):
    while not path.exists():
        time.sleep(0.01)
    return path


def _write(path, data):
    pending = path.with_suffix(".pending")
    pending.write_text(json.dumps(data, allow_nan=False), encoding="utf-8")
    pending.rename(path)


def _send(path, frame):
    pending = path.with_suffix(".pending")
    data = pa.Table.from_pandas(frame, preserve_index=False, nthreads=1)
    with pa.ipc.new_file(str(pending), data.schema) as stream:
        stream.write_table(data)
    pending.rename(path)


def _receive(path, *, numeric=False):
    with pa.memory_map(str(_wait(path))) as data:
        table = pa.ipc.open_file(data).read_all()
    return table.to_pandas(types_mapper=pd.ArrowDtype if numeric else None,
                           use_threads=False, ignore_metadata=True)


class Inputs:
    """A raw snapshot and its regional companion share the same daily axis."""

    def __init__(self, run):
        self.run = run
        self.full = run.full
        self.side = run.regional
        self.root = run.staging
        self.run_id = run.native["identity"]["run_id"]
        self.full.check_prefixes(lambda day: f"{day},17,0,{self.run_id},")

    def summary_columns(self):
        return data_loader._requested_source_columns(
            self.full.names, True, False, None, omit_hospital_sums=True,
        )

    def get_simulation_data(self, *, csv_file, use_column_subset, include_detail_plots):
        if csv_file != self.full.path or not use_column_subset or include_detail_plots:
            raise ValueError("Unexpected snapshot request")
        return self.full.frame(self.summary_columns(), workers=self.run.threads, downcast=True)

    def get_simulation_csv_path(self):
        return self.full.path

    def get_simulation_source_fingerprint(self):
        return source_fingerprint(self.full.path)

    def publish_benchmark(self, frame):
        _send(self.root / "benchmark", frame)

    def benchmark(self, config):
        return {"data": _receive(self.root / "benchmark")}

    def regional_window(self, path, layout, selected, names, chunk_size, infected, positives, sums):
        if path != self.side.path or layout.run_id != self.run_id:
            raise ValueError("Different regional run")
        if not np.array_equal(layout.steps, np.arange(self.side.days)):
            raise ValueError("Regional days do not match the Full input")
        width = regional_csv._group_width(self.side.names, calibration.REGIONAL_RESISTANCE_REGIONS, layout)
        schema = calibration.REGIONAL_RESISTANCE_SCHEMA
        self.side.check_prefixes(lambda day: f"{schema},{day},{self.run_id},1,")
        self.side.check_pairs(4, width, 1e-9)
        first, stop = min(selected), max(selected) + 1
        if selected != set(range(first, stop)):
            raise ValueError("Expected a contiguous regional window")
        frame = self.side.frame([n for n in names if n != "schema_version"],
                                start=first, stop=stop, workers=self.run.threads)
        frame["schema_version"] = schema
        return [frame], min(chunk_size, self.side.days)

    def prepare_regions(self, config):
        targets = calibration.CalibrationTargets.load(self.run.source)
        prevalence, conditional = calibration._load_resistance_targets(targets)
        first = (targets.target_year - config.calibration_window_years_before - config.start_year) * 365
        stop = (targets.target_year + config.calibration_window_years_after + 1 - config.start_year) * 365
        layout = calibration._RegionalLayout(
            pd.Series(np.arange(self.full.days)), self.run_id,
            *calibration._regional_axes(self.summary_columns()),
        )
        side, unavailable = calibration._load_regional_resistance_sidecar(
            self.full.path, layout, range(first, stop), prevalence, conditional, window_reader=self.regional_window,
        )
        table, issue = calibration._calculate_regional_resistance_table(side, prevalence, conditional)
        if unavailable or issue:
            raise ValueError(unavailable or issue)
        _write(self.root / "window", [first, stop])
        _send(self.root / "regional", table)

    def regional_report(self, path, fingerprint, frame, steps, prevalence, conditional):
        result = _receive(self.root / "regional")
        first, stop = json.loads((self.root / "window").read_bytes())
        if path != self.full.path or not np.array_equal(steps, np.arange(first, stop)):
            raise ValueError("Different regional observation window")
        return result


def _config(run):
    flags = tuple(name for name, _, _ in detail.DETAIL_PLOT_REGISTRY)
    config = PlotConfig.for_node(run.full.path, run.plots, run.selection, flags)
    config.simulation_run_id = run.native["identity"]["artifact_id"]
    return config


def _plots(view, config, *, pairs):
    names = view.full.names
    header, excluded = plot_provenance._full_schema()
    if tuple(names) != header:
        raise ValueError("Unsupported native Full header")
    if pairs:
        selected = [c for c in names if "_infected_with_any_r_positive_" in c
                    and "_positive_hospital_" not in c and "_positive_community_" not in c]
    else:
        flags = detail.enabled_detail_plot_names(config)
        wanted = set(data_loader.get_required_columns(names, include_calibration=False, enabled_detail_plots=flags))
        selected = [c for c in names if "_infected_with_any_r_positive_" not in c
                    and (c in wanted or c.endswith(("_model_scope", "_currently_infected")))]
    data = view.full.frame([c for c in selected if c not in excluded],
                           workers=view.run.threads, downcast=True)
    if pairs:
        return pa.Table.from_pandas(data, preserve_index=False, nthreads=1).to_pandas(
            types_mapper=pd.ArrowDtype, use_threads=False,
        )
    import polars as pl
    return preprocess_with_polars(pl.from_pandas(data), False).to_pandas(use_pyarrow_extension_array=True)


def _prepare_plots(view, config):
    frame = _plots(view, config, pairs=False)
    _send(view.root / "basic", frame)
    jobs = []

    def enqueue(chart):
        path = view.root / f"series-{len(jobs)}"
        path.mkdir()
        for i, line in enumerate(chart.lines):
            np.save(path / str(i), np.asarray(line), allow_pickle=False)
        jobs.append((chart.kind, chart.name, chart.settings, len(chart.lines)))

    rows = detail.prepare_detail_charts(frame, config, enqueue)
    _write(view.root / "chart-details", rows)
    _write(view.root / "charts", jobs)


def _draw_details(view, config, start, stride):
    rows = json.loads(_wait(view.root / "charts").read_bytes())
    for i in range(start, len(rows), stride):
        kind, name, settings, count = rows[i]
        lines = tuple(np.load(view.root / f"series-{i}" / f"{j}.npy", allow_pickle=False) for j in range(count))
        chart = detail.detail_render.Chart(kind, name, settings, lines)
        path = config.output_dir / detail.chart_path(chart, config)
        path.parent.mkdir(exist_ok=True)
        detail._draw_chart(chart, path)


def _other_details(view, config):
    dest = view.root / "other"
    dest.mkdir()
    original = config.output_dir
    config.output_dir = dest
    config.incidence_of_infection = config.microbiome_resistance_microbiome_vs_infection = False
    with detail.capture_detail_results() as rows:
        detail.create_detail_plots(_receive(view.root / "basic", numeric=True), config)
    for path in dest.iterdir():
        path.rename(original / path.name)
    _write(view.root / "other-details", rows)


# Start the longer figures first. The same plan is checked at handoff.
_GROUPS = ((12,), (1,), (3,), (8, 4), (10, 11), (2, 6, 7), (5, 9))


def render(run, index, count):
    """Assign complete figures or independent inputs to each supplied process."""
    config = _config(run)
    view = Inputs(run)
    grouped_plots.plt.style.use("seaborn-v0_8")
    groups = _GROUPS
    if index == 0:
        config.output_dir = run.snapshot.parent
        with node.native_csv_verifier(run.verify):
            result = calibration.generate_calibration_summary(config, expected_run_id=view.run_id, inputs=view)
        if result != run.snapshot:
            raise ValueError("Snapshot was not produced")
        _write(view.root / "report-digest", hashlib.sha256(result.read_bytes()).hexdigest())
    elif index == 1:
        view.prepare_regions(config)
    elif index == 2:
        _prepare_plots(view, config)
    elif index == 3:
        _other_details(view, config)
    elif index < 4 + len(groups):
        numbers = groups[index - 4]
        extra = _plots(view, config, pairs=True) if 12 in numbers else None
        frame = _receive(view.root / "basic", numeric=True)
        if extra is not None:
            frame = pd.concat((frame, extra), axis=1)
        for number in numbers:
            grouped_plots._draw(
                frame, grouped_render._only(config, number), config.simulation_run_id, (16, 10),
                grouped_plots.plt.savefig, native_reductions=True,
                benchmark=view.benchmark,
            )
    else:
        _draw_details(view, config, index - 4 - len(groups), count - 4 - len(groups))


def _checked_plots(run, config):
    """Reconcile the whole drawing plan before moving the first file."""
    grouped = grouped_plots.selected_grouped_paths(config, config.simulation_run_id)
    assigned = [grouped_plots._grouped_figure_path(i, config, config.simulation_run_id)
                for numbers in _GROUPS for i in numbers]
    if len(assigned) != len(grouped) or set(assigned) != grouped:
        raise ValueError("Grouped drawing plan differs from the selection")

    charts = json.loads((run.staging / "charts").read_bytes())
    planned = [run.plots / detail.chart_path(detail.detail_render.Chart(kind, name, settings, ()), config)
               for kind, name, settings, _ in charts]
    families = json.loads((run.staging / "chart-details").read_bytes())
    declared = [run.plots / path for row in families.values() for path in row["relative_paths"]]
    if len(set(planned)) != len(planned) or sorted(planned) != sorted(declared):
        raise ValueError("Detail files differ from the drawing plan")

    other = json.loads((run.staging / "other-details").read_bytes())
    expected = grouped | set(planned)
    for rows in (families, other):
        for row in rows.values():
            images = {run.plots / p for p in row["relative_paths"] if p.endswith(".png")}
            if bool(images) != (row["status"] == "rendered"):
                raise ValueError("Detail availability differs from its images")
            expected.update(images)
    actual = set(run.plots.rglob("*.png"))
    if actual != expected or any(p.resolve(strict=True) != p for p in actual):
        raise ValueError("Standard charts differ from the selected files")
    # All writers have exited. Reuse their slots for bounded PNG decoding.
    with ExitStack() as stack:
        pool = detail.detail_render.png_pool(stack, min(run.threads, len(expected)))
        tasks = [pool.submit(detail.detail_render.check_chart, image) for image in expected]
        for task in tasks:
            task.result()
    return other, families


def finish(run):
    """Only the owning process publishes the ordinary analysis manifest."""
    config = _config(run)
    completed = _checked_plots(run, config)
    config.output_dir = run.outputs
    paths = node.NodePaths.from_cli(str(run.full.path), run.outputs, run.cache, run.source)

    def plots(_):
        # Report once after verification, even when two workers read plot columns.
        _, unavailable = plot_provenance._full_schema()
        plot_provenance.warn_unmeasured_plot_fields(unavailable)
        for rows in completed:
            detail.record_detail_results(rows)
        for path in run.plots.iterdir():
            path.rename(run.outputs / path.name)

    def snapshot(_):
        for path in run.snapshot.parent.iterdir():
            shutil.copyfile(path, run.outputs / path.name)
        return run.outputs / run.snapshot.name

    with node.native_csv_verifier(run.verify):
        return node.run_node_analysis(paths, run.source, config, plots, snapshot, selection=run.selection,
                                      unavailable_summary=calibration.CalibrationWindowNotReached)
