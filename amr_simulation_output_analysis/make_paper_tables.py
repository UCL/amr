"""
make_paper_tables.py

Generate the paper-facing HTML outputs from one or more calibration_summary_*.txt
files: Table 1, Supplementary Table S2, main Figures 1-15, Supplementary Figures
S1-S3, S5, S6 and S8, and two diagnostic companions to Figure 6.

Usage
-----
Single run:
    python amr_simulation_output_analysis/make_paper_tables.py output_graphs/calibration_summary_958282.txt

Multiple runs (pass explicit paths or a glob):
    python amr_simulation_output_analysis/make_paper_tables.py output_graphs/calibration_summary_*.txt

Package/module form:
    python -m amr_simulation_output_analysis.make_paper_tables output_graphs/calibration_summary_*.txt

Separate output directory (new or empty):
    python -m amr_simulation_output_analysis.make_paper_tables --out-dir reports/paper output_graphs/calibration_summary_*.txt

Summary mode for Figures 2i-2iii, 2A and 2B:
    Edit FIGURE2_SUMMARY_MODE below: "median_range" or "mean_ci".

Missing data and errors
-----------------------
Each item is rendered on its own. When the inputs lack its data, the index marks
it unavailable or partial and its page explains why. When a renderer fails, its
files are discarded, the item is marked as an error, the remaining items still
run and the command exits with status 1.

A snapshot can record the SHA-256 of its simulation CSV. Only that exact file, at
its recorded path or beside the snapshot, can then supply its daily data. If the
files found there differ, the command stops and leaves any earlier report unchanged.
It does the same if a simulation CSV changes before the report is complete.

Without --out-dir, the command updates the generated files in OUT_DIR. It removes
generated files that this run did not produce and keeps unrelated ones. A run
with errors leaves an earlier report there unchanged.

Output
------
Open index.html in the output directory. It lists the tables, figures and
supporting files for this run. The order and filenames are defined alongside
this module in paper_reports.json. A figure with a chart includes PNG and SVG
copies. The resistance comparison pages also save the plotted values as CSV.
"""

from __future__ import annotations

import argparse
from contextlib import closing, contextmanager, nullcontext
from contextvars import ContextVar
import csv
from decimal import Decimal
from functools import lru_cache
import glob
import hashlib
from html import escape
import inspect
import io
import itertools
import json
import math
from operator import itemgetter
import os
import re
import shutil
import sys
import textwrap
import traceback
import warnings
from pathlib import Path, PureWindowsPath
from statistics import median
from tempfile import TemporaryDirectory, mkdtemp
from typing import Callable, Union

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

try:
    from . import antibiotic_use, carriage, diagnostic_testing, figure2_references, hospital_use, pathway_figures
    from .target_references import source_notes, source_links
    from .report_inputs import TOPICAL_ONLY_DRUGS, load_report_inputs
    from .calibration_target_ranges import (
        DEATHS, HEADLINE, HOSPITAL, INCIDENCE, paper_estimates, paper_estimates_enabled,
        load_expected_points, load_reference_ranges, load_target_ranges, normalize_target_key,
    )
except ImportError:  # Allows direct script execution from this folder.
    import antibiotic_use, carriage, diagnostic_testing, figure2_references, hospital_use, pathway_figures
    from target_references import source_notes, source_links
    from report_inputs import TOPICAL_ONLY_DRUGS, load_report_inputs
    from calibration_target_ranges import (
        DEATHS, HEADLINE, HOSPITAL, INCIDENCE, paper_estimates, paper_estimates_enabled,
        load_expected_points, load_reference_ranges, load_target_ranges, normalize_target_key,
    )

try:
    from .run_identity import extract_run_artifact_id, validated_run_artifact_id
except ImportError:
    from run_identity import extract_run_artifact_id, validated_run_artifact_id

try:
    from .parse_calibration import RunSummary, _table_from_section, aggregate, parse_files
except ImportError:  # Allows direct script execution from this folder.
    from parse_calibration import RunSummary, _table_from_section, aggregate, parse_files

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
OUT_DIR = REPO_ROOT / "paper_reports"
SIMULATION_OUTPUTS_DIR = REPO_ROOT / "amr_simulation_output_analysis_outputs"

# Figure 2 toggle. Options:
#   "median_range" - simulation median with 5th-95th percentile range
#   "mean_ci"      - simulation mean with 95% confidence interval
FIGURE2_SUMMARY_MODE = "mean_ci"

TABLES_DIRNAME = "Tables"
FIGURES_DIRNAME = "Figures"
RANGE_PAGE = Path("supplementary/Calibration_target_plausible_ranges.html")

# One declaration supplies both the standalone report and the worker. The
# adapter verifies the checked-out bytes and reference data independently.
_EXPOSURE_STEM = "Diagnostic__antibiotic_exposure_by_bacterium"
_CATALOG_PATH = SCRIPT_DIR / "paper_reports.json"
_CATALOG_LIMIT = 64 * 1024
_TABLE_SECTIONS = {"Tables", "Supplementary Tables"}
_FIGURE_SECTIONS = {"Figures", "Supplementary Figures", "Supplementary / Diagnostic Figures"}


def _unique_fields(pairs: list[tuple[str, object]]) -> dict:
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate paper report field: {key}")
        result[key] = value
    return result


def _report_id(value: object) -> bool:
    return (isinstance(value, str) and value != "make_index"
            and re.fullmatch(r"make_[a-z0-9_]{1,90}", value) is not None)


def _report_text(value: object, limit: int) -> bool:
    return (isinstance(value, str) and 0 < len(value) <= limit and value.strip() == value
            and value.isprintable() and "<" not in value and ">" not in value)


def _read_paper_catalog() -> dict:
    """Validate page names before they can affect standalone output or cleanup."""
    if _CATALOG_PATH.is_symlink() or not _CATALOG_PATH.is_file():
        raise ValueError("Paper reports require a regular paper_reports.json file.")
    with _CATALOG_PATH.open("rb") as stream:
        raw = stream.read(_CATALOG_LIMIT + 1)
    if len(raw) > _CATALOG_LIMIT or b"\r" in raw:
        raise ValueError("The paper report inventory must fit in 64 KiB and use LF line endings.")
    try:
        catalog = json.loads(raw.decode("utf-8"), object_pairs_hook=_unique_fields)
    except RecursionError as error:
        raise ValueError("The paper report inventory is nested too deeply.") from error
    fields = {"schema", "reference", "reports"}
    if (not isinstance(catalog, dict) or set(catalog) not in (fields, fields | {"withdrawals"})
            or catalog["schema"] != "amr.paper-reports/v1"):
        raise ValueError("Unsupported paper report inventory.")
    reference = catalog["reference"]
    if (not isinstance(reference, dict) or reference.keys() != {"id", "manifest_sha256"}
            or not _report_text(reference["id"], 128)
            or not isinstance(reference["manifest_sha256"], str)
            or not re.fullmatch(r"[0-9a-f]{64}", reference["manifest_sha256"])):
        raise ValueError("Invalid paper report reference.")
    rows = catalog["reports"]
    if not isinstance(rows, list) or not rows:
        raise ValueError("The paper report inventory has no pages.")
    seen_sections, ids, keys, filenames = set(), set(), {"exposure"}, {"index", _EXPOSURE_STEM.casefold()}
    prior = None
    for row in rows:
        if not isinstance(row, dict) or row.keys() != {
            "id", "key", "label", "title", "section", "stem", "kind", "required", "group",
        }:
            raise ValueError("Invalid paper report fields.")
        key, section, stem = row["key"], row["section"], row["stem"]
        if (not _report_id(row["id"]) or not isinstance(key, str)
                or not re.fullmatch(r"(?:Table )?[A-Za-z0-9_]{1,32}", key)
                or not _report_text(row["label"], 80) or not _report_text(row["title"], 240)
                or not isinstance(section, str) or section not in _TABLE_SECTIONS | _FIGURE_SECTIONS
                or not isinstance(stem, str) or type(row["required"]) is not bool
                or row["group"] not in ("indexed", "projected")):
            raise ValueError("Invalid paper report declaration.")
        table = section in _TABLE_SECTIONS
        directory = TABLES_DIRNAME if table else FIGURES_DIRNAME
        kinds = ("table",) if table else ("figure", "comparison")
        if row["kind"] not in kinds or not re.fullmatch(directory + r"/[A-Za-z0-9_]{1,120}", stem):
            raise ValueError(f"Invalid file type or name for {key}.")
        name = stem.split("/")[1].casefold()
        if row["id"] in ids or key.casefold() in keys or name in filenames:
            raise ValueError(f"Duplicate or reserved paper report identity for {key}.")
        if prior != section and section in seen_sections:
            raise ValueError(f"Keep all pages of {section} together.")
        seen_sections.add(section)
        prior = section
        ids.add(row["id"])
        keys.add(key.casefold())
        filenames.add(name)

    if "withdrawals" in catalog:
        withdrawals = catalog["withdrawals"]
        required = {row["id"] for row in rows if row["required"]}
        if (not isinstance(withdrawals, dict) or not withdrawals
                or any(not _report_id(name) or name in required or not _report_text(reason, 240)
                       for name, reason in withdrawals.items())):
            raise ValueError("Each retired or demoted report needs a plain-language reason.")
    compact = json.dumps(catalog, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()
    if len(compact) > _CATALOG_LIMIT:
        raise ValueError("The paper report inventory must fit in 64 KiB.")
    return catalog


_PAPER_CATALOG = _read_paper_catalog()
_REPORTS = {row["id"]: row for row in _PAPER_CATALOG["reports"]}
_REPORT_KEYS = {row["key"]: row["id"] for row in _REPORTS.values()}
_REPORT_SECTIONS: dict[str, dict[str, tuple[str, str]]] = {}
for _page in _REPORTS.values():
    _REPORT_SECTIONS.setdefault(_page["section"], {})[_page["key"]] = (_page["stem"], _page["title"])


def _report_stem(name: str) -> str:
    return _REPORTS[name]["stem"].split("/")[1]


_TABLE_SUFFIXES = (".html",)
_FIGURE_SUFFIXES = (".html", ".png", ".svg")
_COMPARISON_SUFFIXES = (*_FIGURE_SUFFIXES, "_comparisons.csv")
_COMPARISON_PAGES = {row["stem"] for row in _REPORTS.values() if row["kind"] == "comparison"}

# When renaming or withdrawing a generated page, record its old stem and
# exact former suffixes here. A withdrawal ID cannot tell us either. Only
# retire reserved output names, never infer them from files in the destination.
_RETIRED_PAGES = {
    "Figures/Supplementary_Figure_S9__clinical_pathways_by_bacterium": _FIGURE_SUFFIXES,
    "Figures/Figure_2__calibration_resistance_fit_by_bacteria_drug_class": (
        *_FIGURE_SUFFIXES, "__class_comparison.csv",
    ),
    "Figures/Figure_6A__resistance_trends": _FIGURE_SUFFIXES,
    "Figures/Figure_6B__resistance_trends_by_bacterium": _FIGURE_SUFFIXES,
    "Figures/Figure_6C__serious_r_trends_by_bacterium": _FIGURE_SUFFIXES,
    "Figures/Figure_12__distribution_drug_use_by_bacteria": _FIGURE_SUFFIXES,
    "Figures/Figure_13__resistance_pathway_counterfactuals": _FIGURE_SUFFIXES,
    "Figures/Supplementary_Figure_S7__active_infection_incidence_by_bacterium": _FIGURE_SUFFIXES,
    "Figures/Supplementary_Figure_SX__modelled_resistance_mechanisms_by_bacterium": _FIGURE_SUFFIXES,
}

# ---------------------------------------------------------------------------
# Shared HTML / CSS
# ---------------------------------------------------------------------------

_CSS = """
body {
  font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
  line-height: 1.5; max-width: 1500px; margin: 0 auto;
  padding: 24px; color: #222; font-size: 13px;
}
h1  { font-size: 1.25em; border-bottom: 2px solid #2c3e50;
      padding-bottom: 8px; color: #2c3e50; margin-bottom: 4px; }
h2  { font-size: 1.05em; margin-top: 26px; color: #2c3e50;
      border-bottom: 1px solid #ddd; padding-bottom: 4px; }
.subtitle { color: #555; font-size: 0.9em; margin-bottom: 16px; }
table { border-collapse: collapse; width: 100%; margin: 10px 0 18px 0;
        font-size: 12px; box-shadow: 0 1px 3px rgba(0,0,0,0.08); }
th, td { border: 1px solid #ccc; padding: 5px 9px; text-align: right; white-space: nowrap; }
th:first-child, td:first-child { text-align: left; white-space: normal; min-width: 160px; }
th:nth-child(2), td:nth-child(2) { text-align: left; white-space: normal; }
th { background: #eef1f5; font-weight: 600; color: #2c3e50; }
tr:nth-child(even) td { background: #fafbfc; }
tr:hover td { background: #eef4fb; }
.total-row td { font-weight: 600; background: #e2e8f0 !important; }
.note  { font-style: italic; color: #666; font-size: 0.87em; margin: 4px 0; }
.meta-box {
  background: #f4f7fb; border-left: 4px solid #3498db;
  padding: 9px 14px; margin-bottom: 14px;
  border-radius: 0 4px 4px 0; font-size: 0.88em; color: #333;
}
ol.footnotes { font-size: 0.87em; color: #444; padding-left: 22px; margin-top: 20px; }
ol.footnotes li { margin-bottom: 7px; line-height: 1.5; }
.back-link { font-size: 0.83em; margin-bottom: 12px; }
a { color: #2980b9; }
"""


# The index and individual pages share the renderer's decision. Store it
# in the page so rebuilding the index never depends on captions or logs.
_PAGE_STATUS = {
    "unavailable": "Unavailable",
    "no-eligible-runs": "Unavailable — no eligible runs",
    "no-values": "Unavailable — no numeric values",
    "table-only": "Chart unavailable — table retained",
    "partial": "Partial results",
    "error": "Error — not generated",
}


def _status_tag(status: str) -> str:
    return f'<meta name="amr-report-status" content="{status}">'


def _html_head(title: str, *, status: str | None = None) -> str:
    tag = _status_tag(status) if status else ""
    notice = f"<p><strong>{_PAGE_STATUS[status]}</strong></p>" if status else ""
    return (
        f'<!DOCTYPE html>\n<html lang="en">\n<head>'
        f'<meta charset="UTF-8">{tag}<title>{title}</title>'
        f"<style>{_CSS}</style></head>\n<body>\n{notice}"
    )


def _html_table(df: pd.DataFrame, total_marker: str | None = None) -> str:
    """Render a DataFrame as an HTML <table>."""
    if df is None or df.empty:
        return "<p class='note'>No data available.</p>"
    lines = ["<table>", "<thead><tr>"]
    for col in df.columns:
        lines.append(f"<th>{col}</th>")
    lines.append("</tr></thead><tbody>")
    for _, row in df.iterrows():
        vals = list(row)
        first_str = str(vals[0]).lower() if vals else ""
        is_total = total_marker and total_marker.lower() in first_str
        cls = " class='total-row'" if is_total else ""
        lines.append(f"<tr{cls}>")
        for v in vals:
            cell = str(v) if v not in (None, np.nan) and str(v) not in ("nan", "None") else "—"
            lines.append(f"<td>{cell}</td>")
        lines.append("</tr>")
    lines.append("</tbody></table>")
    return "\n".join(lines)


def _html_footnotes(notes: list[str]) -> str:
    if not notes:
        return ""
    items = "".join(f"<li>{n}</li>" for n in notes)
    return f"<ol class='footnotes'>\n{items}\n</ol>"


def _run_details(agg: dict) -> list[tuple[str, str]]:
    """Aggregation keeps the first run's metadata, not a mean across runs."""
    meta = agg.get("meta", {})
    count = agg.get("n_runs", 1)
    details = [
        ("Runs included", str(count)),
        ("Target year", str(meta.get("target_year", "—"))),
    ]
    if count == 1:
        details.extend([
            ("Window", str(meta.get("window_duration", "—"))),
            ("Simulated population (mean)", str(meta.get("mean_pop", "—"))),
            ("Population scale factor", str(meta.get("scale_factor", "—"))),
        ])
    return details


def _meta_box(agg: dict) -> str:
    parts = [f"<strong>{key}:</strong> {escape(value)}" for key, value in _run_details(agg)]
    return "<div class='meta-box'>" + " &nbsp;|&nbsp; ".join(parts) + "</div>\n"


def _meta_footnote(agg: dict, *, include_runs: bool = True) -> str:
    return " · ".join(f"{key}: {escape(value)}" for key, value in _run_details(agg)
                      if include_runs or key != "Runs included")


def _back_link() -> str:
    return "<p class='back-link'><a href='../index.html'>← Back to index</a></p>\n"


def _save(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    print(f"  Saved: {path}")


def _resolve_project_path(path: Union[str, Path]) -> Path:
    """Resolve relative paths from cwd first, then from the repository root."""
    candidate = Path(path)
    if candidate.is_absolute():
        return candidate
    if candidate.exists():
        return candidate
    root_candidate = REPO_ROOT / candidate
    if root_candidate.exists():
        return root_candidate
    return candidate


def _prepare_output_dirs(out_dir: Path) -> None:
    """Lay out a fresh staging directory. Never clear a user's output tree."""
    (out_dir / TABLES_DIRNAME).mkdir()
    (out_dir / FIGURES_DIRNAME).mkdir()


def _check_destination(out_dir: Path, *, explicit: bool) -> None:
    if out_dir.is_symlink() or (out_dir.exists() and not out_dir.is_dir()):
        raise ValueError(f"Expected an output directory, not a file or link: {out_dir}")
    if explicit and out_dir.exists() and any(out_dir.iterdir()):
        raise ValueError(f"Choose a new or empty directory for --out-dir: {out_dir}")


def _paper_sections(include_exposure: bool) -> dict[str, dict[str, tuple[str, str]]]:
    if not include_exposure:
        return _REPORT_SECTIONS
    return {
        **_REPORT_SECTIONS,
        "Optional diagnostics": {"exposure": (f"Figures/{_EXPOSURE_STEM}", _EXPOSURE_TITLE)},
    }


def _output_suffixes(page: str) -> tuple[str, ...]:
    """Use the same page-specific filenames for rendering and cleanup."""
    if page.startswith(f"{TABLES_DIRNAME}/"):
        return _TABLE_SUFFIXES
    if page in _COMPARISON_PAGES:
        return _COMPARISON_SUFFIXES
    return _FIGURE_SUFFIXES


def _earlier_outputs(out_dir: Path) -> list[Path]:
    """Find generated files by exact name, including the names no longer used."""
    active = {
        page: _output_suffixes(page)
        for items in _paper_sections(True).values()
        for page, _label in items.values()
    }
    # A name reused by a new page belongs to the current layout.
    return sorted({
        Path(page + suffix)
        for page, suffixes in (_RETIRED_PAGES | active).items()
        for suffix in suffixes
        if (out_dir / (page + suffix)).is_file()
    })


def _publish_report(staged: Path, out_dir: Path, *, explicit: bool) -> None:
    """Publish a new folder or restore earlier files on a failed update.

    The default location may contain older reports and unrelated user files.
    Leave unrelated files alone. Retire generated files that this run did not
    produce, because an earlier chart would misrepresent the new report. The
    same applies to the optional range page.
    """
    if not any(staged.iterdir()):
        return
    _check_destination(out_dir, explicit=explicit)
    if not out_dir.exists():
        staged.rename(out_dir)
        return
    pages = [path.relative_to(staged) for path in staged.rglob("*") if path.is_file()]
    outdated = [name for name in _earlier_outputs(out_dir) if name not in pages]
    pages.extend(outdated)
    for relative in {*pages, RANGE_PAGE}:
        target = out_dir / relative
        if target.parent.is_symlink() or target.is_symlink():
            raise ValueError(f"Refusing to publish through a link: {target}")
        if target.parent.exists() and not target.parent.is_dir():
            raise ValueError(f"Expected an output directory: {target.parent}")
        if target.exists() and not target.is_file():
            raise ValueError(f"Expected a regular output file: {target}")

    prior_ranges = out_dir / RANGE_PAGE
    if RANGE_PAGE not in pages and prior_ranges.is_file():
        with prior_ranges.open("rb") as handle:
            prefix = handle.read(512)
            if any(f"<title>{title}</title>".encode() in prefix for title in
                   (_RANGE_TITLE, "Calibration target plausible ranges")):
                pages.append(RANGE_PAGE)

    # Keep backups outside the staging tree so even a failed restore leaves
    # the originals recoverable. Publish the index last on existing reports.
    backup = Path(mkdtemp(prefix=".paper-backup-", dir=out_dir.parent))
    changed: list[Path] = []
    try:
        for relative in sorted(pages, key=lambda name: name == Path("index.html")):
            target = out_dir / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists():
                saved = backup / relative
                saved.parent.mkdir(parents=True, exist_ok=True)
                target.replace(saved)
            changed.append(relative)
            # Generated files omitted on rerun are retired with the backup.
            if (staged / relative).is_file():
                (staged / relative).replace(target)
    except BaseException:
        try:
            for relative in reversed(changed):
                target = out_dir / relative
                saved = backup / relative
                if saved.exists():
                    saved.replace(target)
                else:
                    target.unlink(missing_ok=True)
        except OSError as error:
            raise RuntimeError(f"Report restore failed. Previous files remain in {backup}") from error
        shutil.rmtree(backup)
        raise
    shutil.rmtree(backup)
    for relative in outdated:
        print(f"  Removed outdated output: {out_dir / relative}")


_PNG_DPI = 150
_FIGURE_BBOX = "tight"


def _save_figure(
    fig: "plt.Figure | None",
    out_dir: Path,
    stem: str,
    title: str,
    note: str,
    footnotes: list[str],
    subfolder: str = "main",
    agg: dict | None = None,
    extra_html: str = "",
    *,
    status: str | None = None,
    revised_estimates: bool = False,
    headline_topics: set[str] | None = None,
    comparison_layout: tuple | None = None,
) -> None:
    """Keep explanations and tables for every status. Export only actual charts."""
    fig_dir = out_dir / FIGURES_DIRNAME
    fig_dir.mkdir(parents=True, exist_ok=True)
    body = _html_head(title, status=status) + _back_link()
    if status in (None, "partial"):
        if fig is None:
            raise ValueError(f"{stem} needs a chart for this status")
        png_path = fig_dir / f"{stem}.png"
        svg_path = fig_dir / f"{stem}.svg"
        try:
            if comparison_layout is not None:
                exporter, layout = comparison_layout
                exporter.save(fig, png_path, svg_path, layout)
            else:
                fig.savefig(png_path, dpi=_PNG_DPI, bbox_inches=_FIGURE_BBOX)
                fig.savefig(svg_path, bbox_inches=_FIGURE_BBOX)
        finally:
            plt.close(fig)
        print(f"  Saved: {png_path}")
        print(f"  Saved: {svg_path}")
        body += (
            f"<img src='{png_path.name}' alt='{stem}' "
            f"style='max-width:100%; border:1px solid #ddd; border-radius:4px;'>\n"
        )
        body += f"<p class='note'>Download: <a href='{png_path.name}'>PNG</a> | <a href='{svg_path.name}'>SVG</a></p>\n"
    else:
        if fig is not None:
            plt.close(fig)
        body += f"<h1>{escape(title)}</h1>\n"
        if note:
            body += f"<p class='note'>{note}</p>\n"
            note = ""
    if extra_html:
        body += extra_html
    notes = []
    if agg is not None:
        notes.append(_meta_footnote(agg, include_runs=not stem.startswith("Figure_8__")))
    if note:
        notes.append(note)
    notes.extend(footnotes)
    if fig is not None:
        # The Figure 2 panel renderer receives its notes from the caller
        # holding the reference identity. It has no aggregate of its own.
        if not stem.startswith("Figure_2"):
            reference = (agg or {}).get("meta", {}).get("summary_reference_set")
            if not stem.startswith("Figure_1__") or reference == "amr.v3.summary.v2":
                notes.extend(source_notes(stem, revised=revised_estimates, headline_topics=headline_topics))
    body += _html_footnotes(notes)
    body += "</body></html>"
    html_path = fig_dir / f"{stem}.html"
    _save(html_path, body)


def _clean_df(df: pd.DataFrame) -> pd.DataFrame:
    """Drop delta columns; rename 'Target' → 'Observed estimate' in column names."""
    if df is None or df.empty:
        return df
    df = df.copy()
    drop = [c for c in df.columns if re.search(r'\bDelta\b|\bΔ\b', c, re.IGNORECASE)]
    df = df.drop(columns=drop, errors='ignore')
    def _rename_col(c: str) -> str:
        def repl(m):
            return 'Observed estimate' if m.group(0)[0].isupper() else 'observed estimate'
        return re.sub(r'(?i)\btarget\b', repl, c)
    df.columns = [_rename_col(c) for c in df.columns]
    return df


_HEADLINE_TARGET_SOURCE_NOTES = {
    "Headline mortality": (
        "The published GBD 2019 estimate covers deaths associated with 33 bacterial pathogens "
        "(7.7 million, 95% uncertainty interval 5.7–10.2 million). Organism coverage "
        "differs from the model, which excludes deaths involving only H. pylori or MDR-TB."
    ),
    "Incidence scale": (
        "The provisional 35 acquisition days per 100 person-years (15–65) summarises the scale "
        "of the Figure 13 estimates. This headline carries no weight in the Paper 1 score."
    ),
}


_RESISTANCE_TARGET_SOURCE_NOTES = [
    "The grey bars use the review-informed resistance estimates supplied in the calibration "
    "summaries. Those summaries do not establish the observational source for each value.",
]

_DRUG_CLASS_TARGET_SOURCE_NOTES = [
    "Global drug-class share estimates are derived from the WHO AWaRe classification "
    "database, IQVIA MIDAS market data, and ECDC ESAC-Net surveillance, adjusted to "
    "represent the global population mix.",
    "Drug class codes follow the WHO ATC classification system (J01 antibacterials for "
    "systemic use). Classes without a standard J01 code are assigned their closest "
    "available ATC grouping.",
]

_CARRIAGE_TARGET_SOURCE_NOTES = [
    "The carriage references mix survey estimates, assumptions and design constraints. "
    "The model description and standalone reference register give their scope and limitations.",
    "Carriage values are percentages of the world population carrying the organism "
    "asymptomatically in the modelled microbiome/carriage compartment.",
]

_INFECTION_DEATH_EXCLUDED_BACTERIA_SLUGS = {
    "helicobacter_pylori",
    "mdr_mycobacterium_tuberculosis",
}


def _bacteria_slug_for_filter(value: object) -> str:
    clean_value = re.sub(r"\s+\*$", "", str(value or "").strip().lower())
    return clean_value.replace(" ", "_")


# ---------------------------------------------------------------------------
# Table T1 describes the base model. Actual settings belong to the run.
# ---------------------------------------------------------------------------

_T1_ROWS: list[tuple[str, str, str]] = [
    ("Model", "Design",
     "The AMR simulation follows individuals in six world regions in daily steps."),
    ("Model", "Scope",
     "The model represents 40 bacterial infection categories, 61 prescribable antibiotics and 46 resistance mechanisms. It includes additional exposure from treatment for H. pylori and TB."),
    ("Run", "Period",
     "A complete base run covers 1930–2025 in 35,040 daily steps. "
     "The full 2022–2025 summary window contains 1,460 steps."),
    ("Run", "Population and settings",
     "The population size is configurable. Check the effective configuration saved with "
     "each run for its population, duration, seed and worker count. "
     "The run manifest identifies the source revision."),
    ("Reports", "Interpretation",
     "A calibration snapshot compares simulated outcomes with review-informed reference estimates. "
     "Assess the pattern, size and direction of differences alongside agreement with the ranges."),
]


def make_t1(out_dir: Path) -> None:
    """Describe the base model without assuming which settings a run used."""
    body  = _html_head("Table 1 — Model Summary")
    body += _back_link()
    body += "<h1>Table 1. AMR base model</h1>\n"
    body += (
        "<p class='note'>For assumptions and limitations, follow the model description link "
        "in the README at the Git revision recorded for the run.</p>\n"
    )

    body += (
        "<div style='overflow-x:auto; max-height:78vh; border:1px solid #ddd; "
        "padding:0 4px; margin-bottom:14px;'>\n"
    )
    body += _html_table(pd.DataFrame(_T1_ROWS, columns=["Section", "Feature", "Detail"]))
    body += "\n</div>\n"
    body += "</body></html>"
    _save(out_dir / TABLES_DIRNAME / f"{_report_stem('make_t1')}.html", body)


# ---------------------------------------------------------------------------
# Figure 6 and the retained old resistance-trend diagnostics (1930–2025)
# ---------------------------------------------------------------------------

#: Calendar year corresponding to simulation time_in_years == 0.
_F1_SIM_EPOCH_YEAR: int = 1930

#: Colours for the overall trend diagnostic.
_F1_TREND_COLOUR_MEAN   = "#1565C0"   # dark blue — mean line
_F1_TREND_COLOUR_CLOUD  = "#90CAF9"   # light blue — 5th–95th percentile band

def _recorded_csv(path: Path) -> Path | None:
    """Read the snapshot header without confusing later section provenance."""
    source = None
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if line == "Headline Metrics":
                break
            if not line.startswith("Simulation source CSV:"):
                continue
            value = line.split(":", 1)[1].strip().strip('"')
            if not value or value.lower() in {"unknown", "none", "unavailable"}:
                continue
            if source is not None and source != Path(value):
                raise ValueError(f"Conflicting simulation sources in {path}")
            source = Path(value)
    return source


def _simulation_csv_candidates(path: Path, declared_source: Path | None) -> list[Path]:
    """Prefer recorded provenance and retain the full ID for relocated files."""
    if path.name.startswith("simulation_summary_") and path.suffix.lower() == ".csv":
        validated_run_artifact_id(path)
        return [path]

    candidates: list[Path] = []
    artifact_id = validated_run_artifact_id(declared_source or path)
    if declared_source is not None:
        # A generated snapshot name independently identifies the base or repeat.
        # Caller-chosen names can contain unrelated numbers, such as a date.
        report_id = extract_run_artifact_id(path)
        if (report_id and path.stem == f"calibration_summary_{report_id}"
                and artifact_id and artifact_id != report_id):
            raise ValueError(f"Run ID mismatch between {path.name} and {declared_source}")
        if declared_source.is_absolute():
            candidates.append(declared_source)
        else:
            candidates.extend((path.parent / declared_source, REPO_ROOT / declared_source,
                               Path.cwd() / declared_source))
    if artifact_id is not None:
        # An exported summary may refer to another machine. Only consider
        # a colocated copy with the complete recorded ID, including repeats.
        candidates.append(path.parent / f"simulation_summary_{artifact_id}.csv")
    if not declared_source and "_repeat_" not in path.stem:
        prefix = "calibration_summary_"
        if path.stem.startswith(prefix):
            token = path.stem[len(prefix):]
            candidates.append(SIMULATION_OUTPUTS_DIR / f"simulation_summary_{token}.csv")
    # A different job can reuse this ID. Search the legacy output folder
    # only for old snapshots that do not identify their source.
    if declared_source is None and artifact_id is not None:
        candidates.append(SIMULATION_OUTPUTS_DIR / f"simulation_summary_{artifact_id}.csv")
    return list(dict.fromkeys(candidates))


def _matched_simulation_csvs(
    input_paths: list[Union[str, Path]],
    digests: list[str | None] | None = None,
    *,
    supplied: set[Path] | None = None,
    identities: dict[Path, tuple[int, ...]] | None = None,
) -> list[tuple[Path, Path]]:
    """Reject duplicate runs even when the recorded CSV is on another machine.

    digests holds the CSV SHA-256 recorded by each snapshot, or None. A snapshot
    with a digest matches only that exact file. Hashing reads the whole CSV, so
    main does it once per report. Figures pass supplied, the resolved files they
    were given, and never hash. identities receives the identity that each matched
    file had before it was hashed, so main can notice any later change.
    """
    matches = []
    recorded: dict[Path, Path] = {}
    files: dict[tuple[int, int], Path] = {}

    @lru_cache(maxsize=None)
    def csv_sha256(file: Path) -> str:
        with file.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest()

    for input_path, digest in zip(input_paths, digests or [None] * len(input_paths), strict=True):
        path = _resolve_project_path(input_path)
        direct = path.name.startswith("simulation_summary_") and path.suffix.lower() == ".csv"
        source = path if direct else _recorded_csv(path)
        if source is not None:
            key = path.parent / source if not direct else path
            if key in recorded:
                raise ValueError(f"Same simulation source for {recorded[key]} and {path}")
            recorded[key] = path
        different: set[str] = set()
        for candidate in _simulation_csv_candidates(path, source):
            if supplied is not None and candidate.resolve() not in supplied:
                continue
            try:
                if not candidate.is_file():
                    continue
                # Some servers allow stat but deny access to the file itself.
                with candidate.open("rb") as stream:
                    info = os.fstat(stream.fileno())
                before = _f2_file_identity(candidate.stat())
                # A reused folder can hold another run under the same name.
                if digest and csv_sha256(candidate.resolve()) != digest:
                    different.add(str(candidate.resolve()))
                    continue
            except PermissionError:
                if candidate == path:
                    raise
                warnings.warn(
                    f"Cannot read the recorded CSV {candidate}. "
                    f"To include its figures, place the matching simulation CSV beside {path.name}.",
                    RuntimeWarning,
                )
                continue
            identity = (info.st_dev, info.st_ino)
            if identity in files:
                raise ValueError(f"Same simulation source for {files[identity]} and {path}")
            files[identity] = path
            matches.append((path, candidate))
            if identities is not None:
                identities[candidate] = before
            break
        else:
            if different:
                raise ValueError(
                    f"No available simulation CSV matches the SHA-256 recorded in {path.name}. "
                    f"Different contents: {', '.join(sorted(different))}. "
                    "Restore the original CSV beside the snapshot, or move the different file away. "
                    "Without a CSV, figures that need daily data are marked unavailable."
                )
    return matches


def _discover_f1_simulation_csvs(input_paths: list[Union[str, Path]]) -> list[Path]:
    """Find source CSVs without substituting a base run for a missing repeat."""
    return [csv for _, csv in _matched_simulation_csvs(input_paths)]


def _population_scale_factor_from_calibration(path: Union[str, Path]) -> float | None:
    try:
        text = _resolve_project_path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    match = re.search(
        r"Population scale factor relative to calibration targets:\s*([0-9,.\-+eE]+)",
        text,
    )
    if not match:
        return None
    try:
        value = float(match.group(1).replace(",", ""))
    except ValueError:
        return None
    return value if np.isfinite(value) and value > 0.0 else None


def _discover_simulation_csvs_with_scale(
    input_paths: list[Union[str, Path]],
    digests: list[str | None] | None = None,
    identities: dict[Path, tuple[int, ...]] | None = None,
) -> list[tuple[Path, float | None]]:
    """
    Return matching simulation_summary CSVs paired with their calibration scale factor.
    """
    rows: list[tuple[Path, float | None]] = []
    for path, csv in _matched_simulation_csvs(input_paths, digests, identities=identities):
        scale = None if path == csv else _population_scale_factor_from_calibration(path)
        rows.append((csv, scale))
    return rows


_CSV_HEADER_CACHE: dict[Path, tuple[str, ...] | None] = {}
_daily_index = ContextVar("daily_index", default=None)
# The fast header path is optional. A new native schema still uses pandas.
_NATIVE_HEADER_SHA256 = "851308f970219dd05e1c13027d83a5afb3a0b029bbd7125136a548fab9c977d9"


def _read_header(path: Path) -> tuple[str, ...]:
    """Keep pandas tokenization without building 64,880 empty Series."""
    if _daily_index.get() is not None and path.suffix.lower() == ".csv":
        with path.open("rb") as stream:
            header = stream.readline(8 * 1024**2)
            if hashlib.sha256(header).hexdigest() == _NATIVE_HEADER_SHA256:
                names: list[str] = []

                def record(name: str) -> bool:
                    names.append(name)
                    return False

                stream.seek(0)
                pd.read_csv(stream, nrows=0, usecols=record)
                # Callback order is not contractual. Only accept a complete,
                # exact match with the native header on this same handle.
                if names == header[:-1].decode("ascii").split(","):
                    return tuple(names)
    return tuple(pd.read_csv(path, nrows=0).columns)


def _simulation_csv_column_names(csv_path: Path) -> tuple[str, ...] | None:
    resolved = csv_path.resolve()
    if resolved not in _CSV_HEADER_CACHE:
        try:
            _CSV_HEADER_CACHE[resolved] = _read_header(csv_path)
        except (FileNotFoundError, pd.errors.EmptyDataError, OSError, ValueError):
            _CSV_HEADER_CACHE[resolved] = None
    return _CSV_HEADER_CACHE[resolved]


def _simulation_csv_columns(csv_path: Path) -> set[str] | None:
    names = _simulation_csv_column_names(csv_path)
    return set(names) if names is not None else None


def _filter_simulation_csvs_with_columns(
    csv_paths: list[Path],
    required_columns: list[str],
    label: str | None,
) -> list[Path]:
    filtered: list[Path] = []
    for csv_path in csv_paths:
        columns = _simulation_csv_columns(csv_path)
        if columns is not None and all(column in columns for column in required_columns):
            filtered.append(csv_path)
    if csv_paths and label is not None:
        print(
            f"  {label}: {len(filtered)} of {len(csv_paths)} matching simulation CSV(s) "
            "contain the required aggregate columns."
        )
    return filtered


# Set only while main renders a report. Every other caller reads the CSV itself.
_shared_csv = ContextVar("shared_csv", default=None)


def daily_report_window():
    """Advertise the minimum complete baseline for the optional execution API."""
    year = load_report_inputs().targets["target_year"]
    stems = {figure["stem"] for figure in _F2_SETTING_FIGURES.values()}
    exports = [name for name in _REPORTS if _report_stem(name) in stems]
    return {"min_days": (year + 1 - _F1_SIM_EPOCH_YEAR) * 365, "graphics": exports}


def _daily_table(path):
    # Single-file scripts and older installations keep the ordinary CSV path.
    try:
        if __package__:
            from . import daily_report_inputs
        else:
            import daily_report_inputs
    except ImportError:
        return None
    return daily_report_inputs.current(path)


def _read_shared(csv_path: Path, columns: list[str] | dict[str, object], read: Callable, *, mode: str):
    """Apply `read` to the report's narrow copy of the CSV, or to the CSV itself.

    The copy is used only when it is sure to give the same result. SharedCsvColumns.read
    explains the modes. `read` may run twice, so it must not change anything else.
    """
    table = _daily_table(csv_path)
    if table is not None and mode in ("literal", "typed"):
        if __package__:
            from .daily_report_inputs import read_columns
        else:
            from daily_report_inputs import read_columns
        if all(name in table.columns for name in columns):
            return read_columns(table, columns, read)
    shared = _shared_csv.get()
    result = None if shared is None else shared.read(csv_path, columns, read, mode=mode)
    return read(csv_path) if result is None else result


def _read_csv_selected(csv_path: Path, usecols: list[str] | set[str]) -> pd.DataFrame:
    selected = list(dict.fromkeys(usecols))
    available = _simulation_csv_columns(csv_path)
    if available is not None:
        selected = [column for column in selected if column in available]
    table = _daily_table(csv_path)
    inferred = getattr(table, "inferred_frame", None)
    if selected and callable(inferred):
        try:
            return inferred(selected)
        except ValueError:
            # Unusual numeric spellings still use the general parser below.
            pass
    try:
        return pd.read_csv(csv_path, usecols=selected, engine="pyarrow")
    except Exception:
        return _read_shared(
            csv_path, selected, lambda path: pd.read_csv(path, usecols=selected), mode="inferred",
        )


def _read_csv_text(csv_path: Path, columns: list[str]) -> pd.DataFrame:
    """Read every cell as the text in the file, including blanks."""
    return _read_shared(
        csv_path, columns,
        lambda path: pd.read_csv(path, usecols=columns, dtype=str, na_filter=False, engine="c"),
        mode="literal",
    )


_F6_PAPER_STEM = _report_stem("make_figure_6b_resistance_trend_by_bacterium")
_F6A_OLD_STEM = _report_stem("make_figure_6_resistance_trend")
_F6C_OLD_STEM = _report_stem("make_figure_6c_serious_r_trend_by_bacterium")
_F6_PEOPLE_COLUMN = "infection_acquisition_people_count"
_F6_ANY_RESISTANCE_COLUMN = "infection_acquisition_people_with_any_r_count"
_F6_SERIOUS_RESISTANCE_COLUMN = "infection_acquisition_people_with_serious_r_count"
_F6_MARKER_ELIGIBLE_COLUMN = "infection_acquisition_people_serious_r_marker_eligible_count"
_F6B_DENOMINATOR_COLUMN = "infection_acquisition_events_by_bacteria"
# Archived summaries store the same counts under these names.
_F6_ARCHIVED_COLUMN_NAMES = (
    (_F6_PEOPLE_COLUMN, "newly_infected_count"),
    (_F6_ANY_RESISTANCE_COLUMN, "newly_infected_with_resistance_count"),
    (_F6_SERIOUS_RESISTANCE_COLUMN, "newly_infected_with_serious_resistance_count"),
    (_F6_MARKER_ELIGIBLE_COLUMN, "newly_infected_serious_resistance_marker_eligible_count"),
    (_F6B_DENOMINATOR_COLUMN, "new_active_infections_by_bacteria"),
    ("_infection_acquisition_events_with_any_r_", "_newly_infected_any_r_"),
    ("_infection_acquisition_events_hospital_", "_newly_infected_hospital_"),
)
_F6_SERIOUS_R_MISSING_NOTE = (
    f"The serious-R line needs the simulation_summary column {_F6_SERIOUS_RESISTANCE_COLUMN}. "
    "At least one supplied file has no usable values for it."
)
_F6_TOP_SELECTION_YEAR = 2025
_F6B_TOP_N_BACTERIA = 15
# Rifampicin resistance defines MDR-TB, so its any-R percentage is not comparable.
_F6_EXCLUDED_BACTERIA_SLUGS = frozenset({"mdr_mycobacterium_tuberculosis", "helicobacter_pylori"})
_F6_HOSPITAL_REGIONS = [
    "north_america",
    "south_america",
    "africa",
    "asia",
    "europe",
    "oceania",
]
# The current Full header has no serious-R count by bacterium. The first name in
# each list follows its other columns. The rest were already accepted here.
_F6C_SERIOUS_R_VECTOR_COLUMNS = (
    "infection_acquisition_events_with_serious_r_by_bacteria",
    "newly_infected_serious_r_by_bacteria",
    "newly_infected_with_serious_resistance_by_bacteria",
    "newly_infected_with_serious_resistance_count_by_bacteria",
)
_F6C_SERIOUS_R_PER_BACTERIUM_SUFFIXES = (
    "_infection_acquisition_events_with_serious_r",
    "_newly_infected_serious_r",
    "_newly_infected_with_serious_resistance",
    "_newly_infected_serious_resistance",
    "_newly_infected_serious_resistance_count",
)


def _f6_column(name: str, available: set[str]) -> str | None:
    """Return this file's name for an acquisition count, if it has one."""
    if name in available:
        return name
    for current, archived in _F6_ARCHIVED_COLUMN_NAMES:
        if current in name and name.replace(current, archived) in available:
            return name.replace(current, archived)
    return None


def _f6_hospital_columns_for_slug(slug: str, available: set[str]) -> list[str]:
    columns = (
        _f6_column(f"{slug}_infection_acquisition_events_hospital_{region}", available)
        for region in _F6_HOSPITAL_REGIONS
    )
    return [column for column in columns if column is not None]


def _f6b_any_r_columns_for_slug(slug: str, available: set[str]) -> list[str]:
    """Hospital and community counts give the any-R total only when both are present."""
    columns = [
        _f6_column(f"{slug}_infection_acquisition_events_with_any_r_{setting}", available)
        for setting in ("hospital", "community")
    ]
    return [] if None in columns else columns


def _f6c_serious_r_columns_for_slug(slug: str, available: set[str]) -> list[str]:
    """The suffixes are alternative names for one count, so never add two of them."""
    columns = (f"{slug}{suffix}" for suffix in _F6C_SERIOUS_R_PER_BACTERIUM_SUFFIXES)
    return [column for column in columns if column in available][:1]


def _f6_setting_columns(available: set[str]) -> tuple[list[str], list[str], list[str]] | None:
    """Find hospital events and both any-R counts. One missing column would bias the totals."""
    hospital_events: list[str] = []
    hospital_any_r: list[str] = []
    community_any_r: list[str] = []
    for slug in _F15_KNOWN_BACTERIA_SLUGS:
        regions = _f6_hospital_columns_for_slug(slug, available)
        any_r = _f6b_any_r_columns_for_slug(slug, available)
        if len(regions) != len(_F6_HOSPITAL_REGIONS) or not any_r:
            return None
        hospital_events.extend(regions)
        hospital_any_r.append(any_r[0])
        community_any_r.append(any_r[1])
    return hospital_events, hospital_any_r, community_any_r


def _f6_read_baseline(csv_path: Path, columns: list[str]) -> tuple[pd.DataFrame, pd.Series]:
    """Read only the selected daily counts for the baseline policy, with their calendar years."""
    optional = ["policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step"]
    df = _read_csv_selected(csv_path, [*optional, *columns])
    if "policy_option" in df:
        baseline = pd.to_numeric(df["policy_option"], errors="coerce").eq(0)
        # Full files are large. Copy the selection only when rows must be dropped.
        if not baseline.all():
            df = df[baseline]
    years = _simulation_year_series(df)
    if df.empty or not np.isfinite(years).all():
        raise ValueError("expected baseline-policy rows with a valid simulation year")
    return df, years.astype(int)


def _f6_valid_counts(values: np.ndarray) -> np.ndarray:
    """Keep finite, non-negative counts. Anything else is missing, which is not zero."""
    return np.where(np.isfinite(values) & (values >= 0), values, np.nan)


def _f6_row_totals(df: pd.DataFrame, columns: list[str]) -> np.ndarray:
    """Add daily counts across columns. One missing count makes that day's total missing."""
    totals = np.zeros(len(df))
    for column in columns:
        values = pd.to_numeric(df[column], errors="coerce").to_numpy(dtype=float)
        totals += _f6_valid_counts(values)
    return totals


def _f6_event_counts(cells: pd.Series) -> pd.DataFrame:
    """Split a vector column by bacterium. Entries that a cell lacks stay missing."""
    counts = np.full((len(cells), len(_F15_KNOWN_BACTERIA_SLUGS)), np.nan)
    for row, cell in zip(counts, cells):
        values = _figure_15_parse_vector_cell(cell)[:len(row)]
        row[:len(values)] = values
    return pd.DataFrame(
        _f6_valid_counts(counts), index=cells.index, columns=_F15_KNOWN_BACTERIA_SLUGS,
    )


def _f6_percentages(resistant: np.ndarray, total: np.ndarray) -> np.ndarray:
    """Leave the percentage missing without events or where the counts are impossible."""
    usable = (total > 0) & (resistant <= total)
    return np.divide(resistant, total, out=np.full(len(total), np.nan), where=usable) * 100.0


def _f6_problem_notes(problems: list[str]) -> list[str]:
    """List the first few reasons and count the rest."""
    notes = [escape(problem) for problem in problems[:5]]
    if len(problems) > 5:
        notes.append(f"Further input problems not listed here: {len(problems) - 5}.")
    return notes


def _load_resistance_series(csv_path: Path) -> tuple[pd.DataFrame | None, str | None]:
    """
    Average one run's daily resistance percentages by calendar year.

    The result has one column for each line that the file can support. Serious-R
    and hospital/community counts are optional. The overall line is not.
    """
    available = _simulation_csv_columns(csv_path)
    if available is None:
        return None, f"{csv_path.name}: unable to read simulation summary header."
    people_column = _f6_column(_F6_PEOPLE_COLUMN, available)
    any_r_column = _f6_column(_F6_ANY_RESISTANCE_COLUMN, available)
    if people_column is None or any_r_column is None:
        return None, f"{csv_path.name}: missing {_F6_PEOPLE_COLUMN} or {_F6_ANY_RESISTANCE_COLUMN}."
    serious_column = _f6_column(_F6_SERIOUS_RESISTANCE_COLUMN, available)
    events_column = _f6_column(_F6B_DENOMINATOR_COLUMN, available)
    settings = _f6_setting_columns(available) if events_column else None

    columns = [people_column, any_r_column]
    if serious_column:
        columns.append(serious_column)
    if settings:
        columns.append(events_column)
        for setting_columns in settings:
            columns.extend(setting_columns)
    try:
        df, years = _f6_read_baseline(csv_path, columns)
    except (OSError, ValueError) as exc:
        return None, f"{csv_path.name}: unable to load resistance columns ({exc})."

    people = _f6_row_totals(df, [people_column])
    counts = {"pct_resistant": (_f6_row_totals(df, [any_r_column]), people)}
    if settings:
        hospital_events, hospital_any_r, community_any_r = (
            _f6_row_totals(df, setting_columns) for setting_columns in settings
        )
        events = _f6_event_counts(df[events_column]).sum(axis=1, skipna=False).to_numpy()
        counts["pct_any_resistant_hospital"] = (hospital_any_r, hospital_events)
        counts["pct_any_resistant_community"] = (community_any_r, events - hospital_events)
    if serious_column:
        counts["pct_serious_resistant"] = (_f6_row_totals(df, [serious_column]), people)

    daily = pd.DataFrame({name: _f6_percentages(*pair) for name, pair in counts.items()})
    unusable = np.zeros(len(daily), dtype=bool)
    for name, (resistant, total) in counts.items():
        # A day without events has no percentage either, but its counts are valid.
        unusable |= daily[name].isna().to_numpy() & ((total != 0) | (resistant != 0))
    annual = (
        daily.groupby(years.to_numpy()).mean()
        .dropna(subset=["pct_resistant"])
        .dropna(axis="columns", how="all")
    )
    if annual.empty:
        return None, f"{csv_path.name}: no usable resistance counts."
    problem = None
    if unusable.any():
        problem = (
            f"{csv_path.name}: days left out of the affected lines for missing or "
            f"impossible counts: {unusable.sum()}."
        )
    return annual, problem


def _combine_annual_resistance_series(
    series_list: list[pd.DataFrame],
    value_column: str,
) -> pd.DataFrame:
    """Give each run one column. Years that no run covers stay missing, so lines break there."""
    runs = [series[value_column].dropna() for series in series_list if value_column in series]
    if not runs:
        return pd.DataFrame()
    combined = pd.concat(runs, axis=1)
    return combined.reindex(range(combined.index.min(), combined.index.max() + 1))


def make_figure_6_resistance_trend(csv_paths: list[Path], out_dir: Path) -> None:
    """
    Old Figure 6A: overall time trend of resistance among new active bacterial infections.

    Each run in *csv_paths* contributes one time series.  The figure shows:
      - solid mean line across all runs
      - shaded 5th–95th percentile range across runs

    If *csv_paths* is empty, or the available data cover fewer than 2 calendar
    years, the HTML page explains why a chart is unavailable.
    """
    # ------------------------------------------------------------------ #
    # Load all run series                                                   #
    # ------------------------------------------------------------------ #
    series_list: list[pd.DataFrame] = []
    problems: list[str] = []
    for p in csv_paths:
        series, problem = _load_resistance_series(p)
        if series is not None:
            series_list.append(series)
        if problem:
            problems.append(problem)
    serious_series_list = [s for s in series_list if "pct_serious_resistant" in s]
    setting_series_list = [
        s for s in series_list
        if {"pct_any_resistant_hospital", "pct_any_resistant_community"}.issubset(s.columns)
    ]
    marker_eligible_column_available = any(
        _f6_column(_F6_MARKER_ELIGIBLE_COLUMN, _simulation_csv_columns(p) or set())
        for p in csv_paths
    )

    n_runs = len(series_list)
    n_serious_runs = len(serious_series_list)
    n_setting_runs = len(setting_series_list)
    serious_available = n_serious_runs > 0
    serious_column_missing = n_serious_runs < n_runs
    setting_available = n_setting_runs > 0
    setting_column_missing = n_setting_runs < n_runs
    data_available = n_runs > 0

    # Determine calendar year range covered by the data
    if data_available:
        year_min_data = min(s.index.min() for s in series_list)
        year_max_data = max(s.index.max() for s in series_list)
        data_span_years = year_max_data - year_min_data
        if data_span_years < 1.0:
            data_available = False   # too short to be meaningful

    # ------------------------------------------------------------------ #
    # Build the figure                                                      #
    # ------------------------------------------------------------------ #
    fig, ax = plt.subplots(figsize=(10, 5))

    if data_available:
        combined = _combine_annual_resistance_series(series_list, "pct_resistant")
        years = combined.index.values
        mean_vals = combined.mean(axis=1).values
        p5_vals = combined.quantile(0.05, axis=1).values
        p95_vals = combined.quantile(0.95, axis=1).values

        ax.fill_between(
            years,
            p5_vals,
            p95_vals,
            color=_F1_TREND_COLOUR_CLOUD,
            alpha=0.45,
        )
        ax.plot(
            years,
            mean_vals,
            color=_F1_TREND_COLOUR_MEAN,
            linewidth=1.8,
            label="Any resistance, all new infections",
        )

        if setting_available:
            for value_column, label, colour in [
                ("pct_any_resistant_hospital", "Any resistance, hospital-acquired", "#7B3294"),
                ("pct_any_resistant_community", "Any resistance, community-acquired", "#008837"),
            ]:
                setting_combined = _combine_annual_resistance_series(
                    setting_series_list,
                    value_column,
                )
                if setting_combined.empty:
                    continue
                setting_years = setting_combined.index.values
                setting_mean = setting_combined.mean(axis=1).values
                setting_p5 = setting_combined.quantile(0.05, axis=1).values
                setting_p95 = setting_combined.quantile(0.95, axis=1).values
                ax.fill_between(
                    setting_years,
                    setting_p5,
                    setting_p95,
                    color=colour,
                    alpha=0.12,
                )
                ax.plot(
                    setting_years,
                    setting_mean,
                    color=colour,
                    linewidth=1.55,
                    label=label,
                )

        if serious_available:
            serious_combined = _combine_annual_resistance_series(
                serious_series_list,
                "pct_serious_resistant",
            )
            if not serious_combined.empty:
                serious_years = serious_combined.index.values
                serious_mean = serious_combined.mean(axis=1).values
                serious_p5 = serious_combined.quantile(0.05, axis=1).values
                serious_p95 = serious_combined.quantile(0.95, axis=1).values
                ax.fill_between(
                    serious_years,
                    serious_p5,
                    serious_p95,
                    color="#F4A261",
                    alpha=0.28,
                )
                ax.plot(
                    serious_years,
                    serious_mean,
                    color="#C65D00",
                    linewidth=1.8,
                    label="Serious-R marker resistance",
                )

        # Annotate if data are sparse (calibration window only)
        if year_min_data > _F1_SIM_EPOCH_YEAR + 80:
            ax.text(
                0.02, 0.96,
                "Note: data currently cover calibration window only "
                f"({int(year_min_data)}\u2013{int(year_max_data)}).\n"
                "Full 1930\u20132025 trend will be available after a full-period simulation run.",
                transform=ax.transAxes, fontsize=8, va="top",
                color="#c0392b",
                bbox=dict(boxstyle="round,pad=0.3", fc="#fff3cd", ec="#f0c040", alpha=0.9),
            )

    if data_available:
        ax.set_xlim(_F1_SIM_EPOCH_YEAR, _F1_SIM_EPOCH_YEAR + 96)
        ax.set_ylim(0, 100)
        ax.set_xlabel("Year", fontsize=11)
        ax.set_ylabel("New infections with resistance (%)", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", linewidth=0.4, alpha=0.5)
        if serious_available and n_serious_runs != n_runs:
            n_label = f"Any n = {n_runs}; Serious-R n = {n_serious_runs}"
        elif setting_available and n_setting_runs != n_runs:
            n_label = f"Any n = {n_runs}; setting n = {n_setting_runs}"
        else:
            n_label = f"n = {n_runs} run{'s' if n_runs > 1 else ''}"
        ax.legend(fontsize=9, frameon=False, title=n_label, title_fontsize=8)

    fig.suptitle("Old Figure 6A. Overall resistance trends", fontsize=11, fontweight="bold")
    fig.tight_layout()

    if data_available:
        figure_note = (
            f"Resistance among new active bacterial infections, plotted annually "
            f"from {int(year_min_data)} to {int(year_max_data)}. "
        )
        figure_note += (
            f"Solid lines: means across {n_runs} simulation runs. "
            "Shaded bands: 5th-95th percentile (90% interval) across runs."
            if n_runs > 1 else
            "Solid lines: one simulation run, so there is no range across runs."
        )
        footnotes = [
            figure_note,
            "Any resistance is the percentage of new active bacterial infections whose "
            "infection-level any-R value is positive for at least one drug. Serious-R marker "
            "resistance is the percentage whose bacterium-specific serious-R marker drug has "
            "infection-level any-R above the infection threshold at infection establishment. "
            "Both metrics use the same denominator: all people who acquire an active bacterial "
            "infection that day. H. pylori and TB contribute treatment exposure only.",
            "Daily percentages are averaged within each calendar year. Days without a new "
            "infection do not contribute. A year without usable days in any run leaves a gap.",
            "Full 1930-2025 data require a simulation run spanning the complete historical period, "
            "not just the 2022-2025 calibration window.",
        ]
        if serious_column_missing:
            footnotes.insert(1, _F6_SERIOUS_R_MISSING_NOTE)
        if setting_available:
            footnotes.append(
                "Hospital-acquired and community-acquired any-R lines count infection events. "
                "A person who acquires two bacteria on one day counts once in the overall line "
                "and twice here. Hospital denominators are summed from per-bacterium "
                "infection_acquisition_events_hospital_&lt;region&gt; columns; community "
                f"denominators are {_F6B_DENOMINATOR_COLUMN} minus hospital-acquired events."
            )
        if setting_column_missing:
            footnotes.append(
                "Hospital/community any-R trend lines are shown only for simulation summary "
                "files with usable hospital/community any-R columns for every bacterium."
            )
        if marker_eligible_column_available:
            footnotes.append(
                f"The simulation summary also includes {_F6_MARKER_ELIGIBLE_COLUMN} as a QC field "
                "for people acquiring an infection whose bacterium has a serious-R marker; the "
                "plotted denominator remains all people acquiring active bacterial infections."
            )
    else:
        footnotes = ["The supplied summaries need usable resistance observations in at least two calendar years."]
    footnotes.extend(_f6_problem_notes(problems))
    if not data_available:
        status = "unavailable"
    elif problems or serious_column_missing or setting_column_missing:
        status = "partial"
    else:
        status = None
    _save_figure(
        fig, out_dir, _F6A_OLD_STEM, "Old Figure 6A. Overall Resistance Trends", "", footnotes,
        status=status,
    )


def _load_bacteria_trend_rows(
    csv_path: Path,
    vector_columns: tuple[str, ...],
    columns_for_slug: Callable[[str, set[str]], list[str]],
    metric: str,
) -> tuple[pd.DataFrame, list[str]]:
    """Return each run's annual events and resistant percentage by bacterium."""
    available = _simulation_csv_columns(csv_path)
    if available is None:
        return pd.DataFrame(), [f"{csv_path.name}: unable to read simulation summary header."]
    events_column = _f6_column(_F6B_DENOMINATOR_COLUMN, available)
    if events_column is None:
        return pd.DataFrame(), [f"{csv_path.name}: missing {_F6B_DENOMINATOR_COLUMN}."]

    slugs = [slug for slug in _F15_KNOWN_BACTERIA_SLUGS if slug not in _F6_EXCLUDED_BACTERIA_SLUGS]
    vector_column = next((column for column in vector_columns if column in available), None)
    if vector_column:
        numerators = {slug: [vector_column] for slug in slugs}
    else:
        candidates = {slug: columns_for_slug(slug, available) for slug in slugs}
        numerators = {slug: columns for slug, columns in candidates.items() if columns}
    if not numerators:
        return pd.DataFrame(), [f"{csv_path.name}: missing per-bacterium {metric} acquisition columns."]

    numerator_columns = [column for columns in numerators.values() for column in columns]
    try:
        df, years = _f6_read_baseline(csv_path, [events_column, *numerator_columns])
    except (OSError, ValueError) as exc:
        return pd.DataFrame(), [f"{csv_path.name}: unable to load {metric} trend columns ({exc})."]

    if vector_column:
        resistant = _f6_event_counts(df[vector_column])[slugs]
    else:
        resistant = pd.DataFrame(
            {slug: _f6_row_totals(df, columns) for slug, columns in numerators.items()},
            index=df.index,
        )
    events = _f6_event_counts(df[events_column])[list(resistant)]
    run_ids = (
        df["run_id"].astype(str)
        if "run_id" in df
        else pd.Series(csv_path.stem, index=df.index)
    )
    keys = [run_ids.rename("run_id"), years.rename("year")]
    # A missing or impossible daily count leaves that year unknown. It does not lower the total.
    complete = resistant.le(events).groupby(keys, dropna=False).all()
    annual_events = events.groupby(keys, dropna=False).sum()
    percent = resistant.groupby(keys, dropna=False).sum() / annual_events * 100.0
    percent = percent.where(complete & annual_events.gt(0))

    rows = percent.melt(var_name="bacterium_slug", value_name="percent", ignore_index=False)
    rows["events"] = annual_events.melt(ignore_index=False)["value"].to_numpy()
    rows = rows.dropna(subset=["percent"]).reset_index()

    problems = []
    without_columns = len(slugs) - len(numerators)
    if without_columns:
        problems.append(
            f"{csv_path.name}: bacteria without complete {metric} acquisition columns: "
            f"{without_columns}."
        )
    incomplete = int((~complete).to_numpy().sum())
    if incomplete:
        problems.append(
            f"{csv_path.name}: annual values left out for missing or impossible daily counts: "
            f"{incomplete}."
        )
    if rows.empty and not problems:
        problems.append(f"{csv_path.name}: no acquisition events for the reported bacteria.")
    return rows, problems


def _f6_bacterium_trends(rows: pd.DataFrame, *, ranked=False) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Only the archived serious-resistance chart selects by final-year rank."""
    top = pd.DataFrame()
    shown = rows
    if ranked:
        top = (
            rows[rows["year"] == _F6_TOP_SELECTION_YEAR]
            .groupby("bacterium_slug", as_index=False)
            .agg(percent=("percent", "mean"), events=("events", "sum"))
            .sort_values(["percent", "events"], ascending=[False, False])
            .head(_F6B_TOP_N_BACTERIA)
            .reset_index(drop=True)
        )
        shown = rows[rows["bacterium_slug"].isin(top["bacterium_slug"])]
    annual: list[dict[str, object]] = []
    for (slug, year), values in shown.groupby(["bacterium_slug", "year"])["percent"]:
        mean, ci_low, ci_high = _f2_ci95(values.tolist())
        if len(values) == 1:
            ci_low = ci_high = np.nan  # One run gives no interval.
        annual.append({
            "bacterium_slug": slug,
            "year": int(year),
            "mean": mean,
            "ci_low": ci_low,
            "ci_high": ci_high,
        })
    return top, pd.DataFrame(annual)


def _f6_bacterium_trend_chart(
    top: pd.DataFrame,
    annual: pd.DataFrame,
    *,
    metric: str,
    ylabel: str,
    chart_title: str | None,
) -> tuple["plt.Figure", str | None]:
    """Draw one line per bacterium. Return a note when the x-axis covers recent years only."""
    year_min_data = int(annual["year"].min())
    year_max_data = int(annual["year"].max())

    if chart_title:
        fig, ax = plt.subplots(figsize=(11.5, 6.2))
        panels = [(ax, "", list(top["bacterium_slug"]))]
    else:
        fig, axes = plt.subplots(3, 1, figsize=(13, 14.5), layout="constrained")
        panels = []
        raw = {_f2_slugify_bacteria_value(s): s for s in _F15_KNOWN_BACTERIA_SLUGS}
        for ax, (part, (_, group, names)) in zip(axes, _F2_PAPER_PARTS.items(), strict=True):
            slugs = [raw[_f2_slugify_bacteria_value(name)] for name in names]
            heading = f"{part[1:]}    {group[0].upper()}{group[1:]}"
            panels.append((ax, heading, slugs))

    axis_note = None
    recent = year_min_data > _F1_SIM_EPOCH_YEAR + 80
    if recent:
        axis_note = (
            f"The supplied simulation files contain annual data for {year_min_data}–{year_max_data}. "
            "The x-axis is restricted to that available period."
        )
    colours = ("#8C1D40", "#006BA4", "#008567", "#D16800", "#7056A1",
               "#9A7414", "#007E91", "#383D45", "#BC5090")
    for ax, heading, slugs in panels:
        if heading:
            ax.set_title(heading, loc="left", fontsize=12, fontweight="bold", pad=10)
        for idx, slug in enumerate(slugs):
            line = annual[annual["bacterium_slug"] == slug].set_index("year")
            label = _figure_15_bacterium_label(slug)
            if line.empty:
                ax.plot([], [], color="#aaaaaa", linestyle="none", label=f"{label} (no data)")
                continue
            # Keep annual gaps visible, including missing observations in 2025.
            line = line.reindex(range(year_min_data, year_max_data + 1))
            years = line.index.to_numpy(dtype=float)
            if chart_title:
                colour = plt.cm.tab20(idx / max(len(slugs) - 1, 1))
                label = f"{idx + 1}. {label}"
            else:
                colour = colours[idx % len(colours)]
            dashed = bool(heading) and idx >= len(colours)
            ax.plot(
                years, line["mean"].to_numpy(dtype=float), label=label, color=colour,
                linewidth=1.55, linestyle="--" if dashed else "-",
                marker="s" if dashed else "o", markersize=2.3,
            )
            if line["ci_low"].notna().any():
                ax.fill_between(
                    years, line["ci_low"].to_numpy(dtype=float), line["ci_high"].to_numpy(dtype=float),
                    color=colour, alpha=0.12, linewidth=0,
                )
        if recent:
            margin = max(0.2, 0.04 * max(year_max_data - year_min_data, 1))
            ax.set_xlim(year_min_data - margin, year_max_data + margin)
            ax.xaxis.set_major_locator(mticker.MaxNLocator(integer=True, nbins=8))
        else:
            ax.set_xlim(_F1_SIM_EPOCH_YEAR, _F1_SIM_EPOCH_YEAR + 96)
        ax.set_ylim(0, 100)
        if heading and not recent:
            ax.set_xticks([1930, 1940, 1960, 1980, 2000, 2025])
        ax.set_xlabel("Year", fontsize=10)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", linewidth=0.5, alpha=0.5)
        ax.legend(
            fontsize=8.6, frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5),
            handlelength=3.5, title_fontsize=8,
            title=f"Top {len(top)} by {_F6_TOP_SELECTION_YEAR} {metric}" if chart_title else None,
        )
    if chart_title:
        fig.suptitle(chart_title, fontsize=11, fontweight="bold")
        fig.tight_layout(rect=[0, 0, 0.80, 1])
    return fig, axis_note


def _f6_report_bacterium_trends(
    csv_paths: list[Path],
    out_dir: Path,
    stem: str,
    title: str,
    *,
    metric: str,
    ylabel: str,
    columns_for_slug: Callable[[str, set[str]], list[str]],
    vector_columns: tuple[str, ...] = (),
    definition: str,
    missing_notes: list[str],
    chart_title: str | None = None,
) -> None:
    """Chart run means by bacterium, or explain which counts the supplied runs lack.

    The retired diagnostic passes *chart_title* to keep its on-chart title and table.
    """
    frames: list[pd.DataFrame] = []
    problems: list[str] = []
    for source, csv_path in enumerate(csv_paths):
        rows, csv_problems = _load_bacteria_trend_rows(
            csv_path, vector_columns, columns_for_slug, metric,
        )
        problems.extend(csv_problems)
        if not rows.empty:
            # Runs in separate folders can share both a file name and a run ID.
            frames.append(rows.assign(source=source))
    problem_notes = _f6_problem_notes(problems)
    if not frames:
        _save_figure(
            None, out_dir, stem, title, missing_notes[0], [*missing_notes[1:], *problem_notes],
            status="unavailable",
        )
        return

    data = pd.concat(frames, ignore_index=True)
    top, annual = _f6_bacterium_trends(data, ranked=bool(chart_title))
    if chart_title and top.empty:
        _save_figure(
            None, out_dir, stem, title,
            f"No per-bacterium {metric} percentages are available for {_F6_TOP_SELECTION_YEAR}.",
            problem_notes, status="unavailable",
        )
        return

    fig, axis_note = _f6_bacterium_trend_chart(
        top, annual, metric=metric, ylabel=ylabel, chart_title=chart_title,
    )
    n_runs = len(data[["source", "run_id"]].drop_duplicates())
    selection = (
        f"the {len(top)} bacteria with the highest {'mean ' if n_runs > 1 else ''}percentage "
        f"of new active infections with {metric} in {_F6_TOP_SELECTION_YEAR}"
        if chart_title else "all 40 active bacteria, grouped in the same order as Figures 2i, 2ii and 2iii"
    )
    if n_runs > 1:
        trend_summary_note = (
            f"Lines show means across {n_runs} simulation runs, with equal weight per run, for "
            f"{selection}. Shaded bands show approximate two-sided 95% t confidence intervals, "
            "limited to 0\u2013100%, for years with at least two contributing runs."
        )
    else:
        trend_summary_note = (
            f"Lines show one simulation run for {selection}. One run has no confidence interval."
        )
    footnotes = [
        definition,
        "Each run's annual percentage divides its event totals for the days recorded in that "
        "calendar year. A run contributes only where it recorded at least one event for that "
        "bacterium and year, so run counts can vary. A year without a contributing run leaves a gap.",
        "H. pylori and TB are represented only through antibiotic exposure.",
    ]
    if axis_note:
        footnotes.append(axis_note)
    footnotes.extend(problem_notes)

    table_html = ""
    if chart_title:
        table_html = "<h2>Included bacteria</h2>\n" + _html_table(pd.DataFrame({
            "Rank": range(1, len(top) + 1),
            "Bacterium": top["bacterium_slug"].map(_figure_15_bacterium_label),
            f"{_F6_TOP_SELECTION_YEAR} {metric} (%)": top["percent"].map("{:.1f}".format),
            f"{_F6_TOP_SELECTION_YEAR} acquisition events": top["events"].map("{:,.0f}".format),
        }))
    _save_figure(
        fig, out_dir, stem, title, trend_summary_note, footnotes, extra_html=table_html,
        status="partial" if problems else None,
    )


def make_figure_6b_resistance_trend_by_bacterium(
    csv_paths: list[Path],
    out_dir: Path,
) -> None:
    """Figure 6 covers all active bacteria in the three Figure 2 groups."""
    _f6_report_bacterium_trends(
        csv_paths,
        out_dir,
        _F6_PAPER_STEM,
        "Figure 6. Resistance Trends by Bacterium",
        metric="any-R",
        ylabel="New infections with any resistance (%)",
        columns_for_slug=_f6b_any_r_columns_for_slug,
        definition=(
            "The numerator is new active infection-acquisition events with any-R in the hospital- "
            "or community-acquisition columns. The denominator is all new active infection-"
            "acquisition events for that bacterium."
        ),
        missing_notes=[
            "Per-bacterium resistance trend data are not available. Required columns are "
            f"{_F6B_DENOMINATOR_COLUMN} and per-bacterium "
            "infection_acquisition_events_with_any_r_hospital/community columns.",
        ],
    )


def make_figure_6c_serious_r_trend_by_bacterium(
    csv_paths: list[Path],
    out_dir: Path,
) -> None:
    """Old Figure 6C: serious-R trend for the highest serious-R bacteria in 2025."""
    _f6_report_bacterium_trends(
        csv_paths,
        out_dir,
        _F6C_OLD_STEM,
        "Old Figure 6C. Serious-R Trends by Bacterium",
        metric="serious-R",
        ylabel="New infections with serious-R marker resistance (%)",
        columns_for_slug=_f6c_serious_r_columns_for_slug,
        vector_columns=_F6C_SERIOUS_R_VECTOR_COLUMNS,
        definition=(
            "The numerator is acquisition events with bacterium-specific serious-R marker "
            f"resistance, not any-R. The denominator is {_F6B_DENOMINATOR_COLUMN}. "
            "The table adds the acquisition events of all runs."
        ),
        missing_notes=[
            "Per-bacterium serious-R trend data are not available in the supplied "
            "simulation_summary files.",
            "The current Full summary counts the people who acquire a serious-R infection each day in "
            f"{_F6_SERIOUS_RESISTANCE_COLUMN}. It does not split that count by bacterium.",
            f"This chart needs a vector column named {_F6C_SERIOUS_R_VECTOR_COLUMNS[0]} or "
            f"per-bacterium columns ending {_F6C_SERIOUS_R_PER_BACTERIUM_SUFFIXES[0]}.",
        ],
        chart_title="Old Figure 6C. Serious-R trends by bacterium",
    )


# ---------------------------------------------------------------------------
# Figures 2i, 2ii and 2iii — Resistance calibration fit by bacterium and drug class
# ---------------------------------------------------------------------------

# Preferred display order: IHME/WHO-ESKAPE priority organisms first, then the
# remainder alphabetically.  Any organism present in the data but not listed
# here will be appended alphabetically at the end.
_F2_ORGANISM_ORDER: list[str] = [
    "Escherichia coli",
    "Klebsiella pneumoniae",
    "Staphylococcus aureus",
    "Streptococcus pneumoniae",
    "Acinetobacter baumannii",
    "Pseudomonas aeruginosa",
    "Enterococcus faecium",
    "Enterococcus faecalis",
    "Haemophilus influenzae",
    "Enterobacter cloacae",
    "Shigella spp.",
    "Streptococcus pyogenes",
]

# Each part has a file stem, a group name and its bacteria in panel order. The
# grouping keeps the panels legible. It does not define model strata.
_F2_PAPER_PARTS: dict[str, tuple[str, str, tuple[str, ...]]] = {
    "2i": (
        _report_stem("make_figure_2i"),
        "Gram-positive bacteria",
        (
            "Staphylococcus aureus",
            "Streptococcus pneumoniae",
            "Enterococcus faecium",
            "Enterococcus faecalis",
            "Clostridioides difficile",
            "Listeria monocytogenes",
            "Staphylococcus epidermidis",
            "Streptococcus agalactiae",
            "Streptococcus pyogenes",
        ),
    ),
    "2ii": (
        _report_stem("make_figure_2ii"),
        "Enterobacterales and other enteric Gram-negative bacteria",
        (
            "Escherichia coli",
            "Klebsiella pneumoniae",
            "Enterobacter cloacae",
            "Shigella spp.",
            "Campylobacter jejuni",
            "Citrobacter spp.",
            "Enterobacter spp.",
            "Invasive non-typhoidal Salmonella spp.",
            "Morganella spp.",
            "Proteus spp.",
            "Providencia stuartii",
            "Salmonella enterica serovar paratyphi a",
            "Salmonella enterica serovar typhi",
            "Serratia spp.",
            "Vibrio cholerae",
            "Yersinia enterocolitica",
        ),
    ),
    "2iii": (
        _report_stem("make_figure_2iii"),
        "other Gram-negative, anaerobic and atypical bacteria",
        (
            "Acinetobacter baumannii",
            "Pseudomonas aeruginosa",
            "Haemophilus influenzae",
            "Bacteroides fragilis",
            "Bordetella pertussis",
            "Burkholderia cepacia complex",
            "Chlamydia trachomatis",
            "Legionella pneumophila",
            "Moraxella catarrhalis",
            "Mycoplasma genitalium",
            "Mycoplasma pneumoniae",
            "Neisseria gonorrhoeae",
            "Neisseria meningitidis",
            "Stenotrophomonas maltophilia",
            "Treponema pallidum",
        ),
    ),
}

# Canonical display order for drug classes on the x-axis.
_F2_CLASS_ORDER: list[str] = [
    "Penicillins (J01C)",
    "Beta-lactamase combinations (J01CR)",
    "Cephalosporins 1-2G",
    "Cephalosporins 3G",
    "Cephalosporins 3G/BLI",
    "Cephalosporins 4G",
    "Anti-MRSA Cephalosporins (5G)",
    "Siderophore Cephalosporins",
    "Monobactams",
    "Carbapenems (J01DH)",
    "Novel BL/BLI",
    "Quinolones (J01M)",
    "Aminoglycosides (J01G)",
    "Tetracyclines (J01A)",
    "Macrolides (J01F)",
    "Sulfonamides (J01E)",
    "Glycopeptides (J01XA)",
    "Lincosamides (J01FF)",
    "Oxazolidinones (J01XX)",
    "Rifamycins (J04AB)",
    "Chloramphenicol (J01BA)",
    "Nitroimidazoles",
    "Polymyxins (J01XB)",
    "Lipopeptides (J01XX09)",
    "Fosfomycin (J01XX01)",
    "Nitrofurans (J01XE)",
    "Fusidic acid (J01XC)",
    "Streptogramins (J01FG)",
    "Lipoglycopeptides",
    "Fidaxomicin",
]

# Short x-axis labels for each class.
_F2_CLASS_SHORT: dict[str, str] = {
    "Penicillins (J01C)":                "Penicillins",
    "Beta-lactamase combinations (J01CR)": "BLIs",
    "Cephalosporins 1-2G":               "Ceph 1-2G",
    "Cephalosporins 3G":                 "Ceph 3G",
    "Cephalosporins 3G/BLI":             "Ceph 3G/BLI",
    "Cephalosporins 4G":                 "Ceph 4G",
    "Anti-MRSA Cephalosporins (5G)":     "Ceph 5G",
    "Siderophore Cephalosporins":        "Sider. Ceph",
    "Monobactams":                       "Monobactams",
    "Carbapenems (J01DH)":               "Carbapenems",
    "Novel BL/BLI":                      "Novel BL/BLI",
    "Quinolones (J01M)":                 "Quinolones",
    "Aminoglycosides (J01G)":            "Aminoglycosides",
    "Tetracyclines (J01A)":              "Tetracyclines",
    "Macrolides (J01F)":                 "Macrolides",
    "Sulfonamides (J01E)":               "Sulfonamides",
    "Glycopeptides (J01XA)":             "Glycopeptides",
    "Lincosamides (J01FF)":              "Lincosamides",
    "Oxazolidinones (J01XX)":            "Oxazolidinones",
    "Rifamycins (J04AB)":                "Rifamycins",
    "Chloramphenicol (J01BA)":           "Chloramphenicol",
    "Nitroimidazoles":                   "Nitroimidazoles",
    "Polymyxins (J01XB)":                "Polymyxins",
    "Lipopeptides (J01XX09)":            "Lipopeptides",
    "Fosfomycin (J01XX01)":              "Fosfomycin",
    "Nitrofurans (J01XE)":               "Nitrofurans",
    "Fusidic acid (J01XC)":              "Fusidic acid",
    "Streptogramins (J01FG)":            "Streptogramins",
    "Lipoglycopeptides":                 "Lipoglycopeptides",
    "Fidaxomicin":                       "Fidaxomicin",
}

_F2_DISPLAY_NOTE = (
    "This version has no verified baseline potency matrix. "
    "No additional class-level potency threshold was applied."
)
_F2_EXCLUDED_CLASSES = {"Rifamycins (J04AB)"}
_F2_EXCLUDED_BACTERIA_SLUGS = {"mdr_mycobacterium_tuberculosis", "helicobacter_pylori"}
_F2_SUMMARY_MEDIAN_RANGE = "median_range"
_F2_SUMMARY_MEAN_CI = "mean_ci"
_F2_BACTERIA_SLUG_NORMALIZATION_OVERRIDES = {
    "p_stuartii": "providencia_stuartii",
}

# These explain any chart drawn from _f2_class_comparisons.
_F2_COMPARISON_NOTES = [
    "The paired bars use the same eligible drugs within each run. A drug needs both "
    "a simulated percentage of resistant infection-days and a review-informed estimate. "
    "We average the two columns separately over those drugs with equal weight per drug.",
    "N/A marks an unavailable comparison. Where no pair exists, a pale bar shows the "
    "simulation across all available drugs. Vertical labels give values below 1%. 0.00% marks "
    "a value that rounds to zero and may be slightly positive. In Figures 2A and 2B, 0% marks "
    "a simulated zero calculated from counts.",
    "Error bars describe variation between runs only. They do not cover uncertainty in "
    "parameters, reference estimates or model structure.",
    "In the CSV, n_runs counts paired runs and paired_drugs lists their union. "
    "The separate simulation_only column includes all simulated drugs, including those "
    "without estimates. The simulation_runs column counts those contributing runs.",
    "The comparison excludes rows flagged for negligible potency or exclusion from "
    "the prevalence score, as well as topical-only retapamulin, rifamycins and the two inactive organisms.",
    _F2_DISPLAY_NOTE,
    *_RESISTANCE_TARGET_SOURCE_NOTES,
]

# Colour scheme
_F2_COLOUR_SIM = "#8C1D40"        # burgundy — simulation
_F2_COLOUR_SIM_ERROR = "#5E102A"  # darker burgundy — simulation uncertainty
_F2_COLOUR_SIM_ONLY = "#C27D93"   # pale burgundy — simulation without a benchmark pair
_F2_COLOUR_TARGET = "#4D4D4D"     # dark grey — calibration benchmark


def _parse_interval_val(v: object) -> tuple[float, float, float] | None:
    """Parse an aggregated calibration value into (median, lo, hi)."""
    if v is None:
        return None
    if isinstance(v, float) and np.isnan(v):
        return None
    if isinstance(v, (int, float)):
        f = float(v)
        return (f, f, f)
    s = str(v).strip()
    if s in ("-", "", "N/A", "nan", "\u2014", "\u00e2\u20ac\u201d"):
        return None
    for dash in ("\u2013", "\u2014", "\u2212", "\u00e2\u20ac\u201c", "\u00e2\u20ac\u201d"):
        s = s.replace(dash, "-")
    # In strings such as "19.1 (16.2-20.5)", the hyphen between interval
    # bounds is a range separator, not a negative sign for the upper bound.
    nums = re.findall(r"(?<![\d.,])[-+]?(?:\d[\d,]*\.?\d*|\.\d+)", s)
    if len(nums) >= 3:
        parsed = [float(x.replace(",", "")) for x in nums[:3]]
        return (parsed[0], parsed[1], parsed[2])
    if len(nums) == 1:
        f = float(nums[0].replace(",", ""))
        return (f, f, f)
    try:
        f = float(s.replace(",", ""))
        return (f, f, f)
    except ValueError:
        return None


def _first_numeric_value(v: object) -> float | None:
    """Return the first numeric value from a possibly mixed text cell."""
    if v is None:
        return None
    if isinstance(v, float) and np.isnan(v):
        return None
    if isinstance(v, (int, float)):
        return float(v)
    s = str(v).strip()
    if s in ("-", "", "N/A", "nan", "\u2014", "\u00e2\u20ac\u201d"):
        return None
    nums = re.findall(r"(?<![\d.,])[-+]?(?:\d[\d,]*\.?\d*|\.\d+)", s)
    if not nums:
        return None
    return float(nums[0].replace(",", ""))


def _paper_table(agg: dict, section: str) -> pd.DataFrame:
    """Prefer unrounded summaries, with support for callers supplying display tables."""
    if section in agg.get("chart_tables", {}):
        return agg["chart_tables"][section].copy()
    return agg.get(section, pd.DataFrame()).copy()


def _paper_interval(value: object) -> tuple[float, float, float] | None:
    if isinstance(value, RunSummary):
        return value[:3] if value.n else None
    parsed = _parse_interval_val(value)
    return parsed if parsed and np.isfinite(parsed).all() else None


def _paper_comparison(df: pd.DataFrame, sim_col: str | None, tgt_col: str | None) -> pd.DataFrame:
    """Keep either side of a comparison, including a recorded zero."""
    df = df.copy()
    simulations = df[sim_col] if sim_col else pd.Series(np.nan, index=df.index)
    intervals = simulations.map(_paper_interval)
    for i, name in enumerate(("_sim_med", "_sim_lo", "_sim_hi")):
        df[name] = intervals.map(lambda value: value[i] if value else np.nan)
    counts = simulations.map(lambda v: v.n if isinstance(v, RunSummary) else np.nan)
    df["_sim_n"] = counts.where(df["_sim_med"].notna(), 0)
    if tgt_col:
        targets = df[tgt_col].map(_paper_interval)
        df["_tgt_med"] = targets.map(lambda value: value[0] if value else np.nan)
    else:
        df["_tgt_med"] = np.nan
    return df.dropna(subset=["_sim_med", "_tgt_med"], how="all")


def _asymmetric_errors(df: pd.DataFrame, prefix: str) -> tuple[np.ndarray, np.ndarray]:
    """Return non-negative asymmetric lower/upper errors for parsed interval columns."""
    med = df[f"{prefix}_med"].to_numpy(dtype=float)
    lo = df[f"{prefix}_lo"].to_numpy(dtype=float)
    hi = df[f"{prefix}_hi"].to_numpy(dtype=float)
    return np.clip(med - lo, 0, None), np.clip(hi - med, 0, None)


def _parse_resistance_val(v: object) -> tuple[float, float, float] | None:
    """
    Parse a resistance value from resistance_benchmarks into (median, lo, hi).

    Handles:
      - float/int (single run, no CI)
      - "12.3 (10.1–14.5)" or "12.3 (10.1-14.5)"  (aggregated multi-run)
      - "—", "", None, NaN → return None
    """
    return _parse_interval_val(v)


def _f2_normalize_summary_mode(value: object) -> str:
    raw = str(value or "").strip().lower().replace("-", "_").replace(" ", "_")
    aliases = {
        "": _F2_SUMMARY_MEDIAN_RANGE,
        "median": _F2_SUMMARY_MEDIAN_RANGE,
        "median_range": _F2_SUMMARY_MEDIAN_RANGE,
        "median_5_95": _F2_SUMMARY_MEDIAN_RANGE,
        "median_p5_p95": _F2_SUMMARY_MEDIAN_RANGE,
        "mean": _F2_SUMMARY_MEAN_CI,
        "mean_ci": _F2_SUMMARY_MEAN_CI,
        "mean_95ci": _F2_SUMMARY_MEAN_CI,
        "mean_95_ci": _F2_SUMMARY_MEAN_CI,
    }
    if raw not in aliases:
        valid = ", ".join(sorted({_F2_SUMMARY_MEDIAN_RANGE, _F2_SUMMARY_MEAN_CI}))
        raise ValueError(f"Unknown Figure 2 summary mode '{value}'. Use one of: {valid}.")
    return aliases[raw]


def _f2_default_summary_mode() -> str:
    return _f2_normalize_summary_mode(FIGURE2_SUMMARY_MODE)


def _f2_t_critical_975(n_values: int) -> float:
    """Two-sided 95% t critical value for n run-level values."""
    df = max(1, int(n_values) - 1)
    table = {
        1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571,
        6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228,
        11: 2.201, 12: 2.179, 13: 2.160, 14: 2.145, 15: 2.131,
        16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093, 20: 2.086,
        21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060,
        26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
    }
    return table.get(df, 1.960 if df > 120 else 2.000)


def _f2_ci95(values: list[float]) -> tuple[float | None, float | None, float | None]:
    arr = np.array([v for v in values if np.isfinite(v)], dtype=float)
    if len(arr) == 0:
        return None, None, None
    center = float(np.mean(arr))
    if len(arr) == 1:
        return center, center, center
    se = float(np.std(arr, ddof=1) / math.sqrt(len(arr)))
    half_width = _f2_t_critical_975(len(arr)) * se
    return center, max(0.0, center - half_width), min(100.0, center + half_width)


def _comparison_drugs(table):
    """Exclude dormant drug slots from comparisons, including imported summaries."""
    if isinstance(table, pd.DataFrame) and "Drug" in table:
        return table.loc[~table["Drug"].astype(str).str.strip().str.lower().isin(TOPICAL_ONLY_DRUGS)]
    return table


def _f2_class_comparisons(runs: list[dict], mode: str, *, setting=False) -> pd.DataFrame:
    """Use all eligible V3 infection-days for the main parts. Keep setting panels separate."""
    reviewed = not setting and bool(runs) and all(
        run.get("meta", {}).get("summary_reference_set") == "amr.v3.summary.v2" for run in runs
    )
    frames = []
    for idx, run in enumerate(runs):
        table = _comparison_drugs(run.get("resistance_benchmarks"))
        if table is None or table.empty or not {"Bacteria", "Class", "Drug"}.issubset(table):
            continue
        # Separate repeats may share a numeric run ID.
        frames.append(table.assign(_f2_run=idx))
    if not frames:
        return pd.DataFrame()
    rb = pd.concat(frames, ignore_index=True, sort=False)
    rb = rb.dropna(subset=["Bacteria", "Class", "Drug"])
    if "Flags" in rb:
        flags = rb["Flags"].astype(str)
        exclude = "negligible" if reviewed else "negligible|infection target excluded"
        rb = rb.loc[~flags.str.contains(exclude, case=False, na=False)].copy()
    for key in ("Bacteria", "Class", "Drug"):
        rb[key] = rb[key].map(_st2_text)
        rb = rb.loc[rb[key].map(_f2_is_valid_organism_label)].copy()
    rb = _f2_apply_display_filters(rb, include_rifamycins=reviewed)
    if rb.empty:
        return pd.DataFrame()
    if rb.duplicated(["_f2_run", "Bacteria", "Drug"]).any():
        raise ValueError("Figure 2 requires one row per bacterium and drug in each run.")

    for source, field in [("Inf sim (%)", "sim"), ("Inf target (%)", "target")]:
        if source not in rb:
            rb[field] = np.nan
            continue
        values = pd.to_numeric(rb[source].astype(str).str.strip().str.removesuffix("%"), errors="coerce")
        rb[field] = values.where(values.between(0, 100))
    if "Inf days" in rb:
        rb["sim"] = rb["sim"].where(rb["Inf days"].map(_st2_numeric).gt(0))

    if reviewed:
        register = pd.read_csv(load_report_inputs().csv("resistance_targets_v2.csv"))
        rb = figure2_references.prepare(rb, register)

    # Compute each set of run means in one pass over all panels. Grouping on
    # the cell and run together preserves drug order within every mean, and
    # sorting the keys keeps the original run order for interval calculations.
    cell = ["Bacteria", "Class"]
    run_keys = [*cell, "_f2_run"]
    paired = rb.dropna(subset=["sim", "target"])
    paired_means = paired.groupby(run_keys)[["sim", "target"]].mean()
    all_means = rb.groupby(run_keys)["sim"].mean().dropna()
    pairs = {key: group for key, group in paired_means.groupby(level=cell, sort=False)}
    simulated = {key: group for key, group in all_means.groupby(level=cell, sort=False)}
    drugs: dict[tuple[str, str], set[str]] = {}
    for bacterium, cls, drug in paired[[*cell, "Drug"]].itertuples(index=False, name=None):
        drugs.setdefault((bacterium, cls), set()).add(drug)

    rows = []
    summarize = np.mean if mode == _F2_SUMMARY_MEAN_CI else np.median
    # A target-only cell must still appear even though it has no paired mean.
    for key, targets in rb.groupby(cell, sort=True)["target"].count().items():
        bacterium, cls = key
        by_run = pairs.get(key)
        simulations = simulated.get(key)
        if simulations is None and not targets:
            continue
        center = lo = hi = target = None
        if reviewed:
            values = simulations
        else:
            values = by_run["sim"] if by_run is not None else None
            if by_run is not None:
                target = float(summarize(by_run["target"]))
        if values is not None:
            if mode == _F2_SUMMARY_MEAN_CI:
                center, lo, hi = _f2_ci95(values.tolist())
            else:
                center, lo, hi = np.percentile(values, [50, 5, 95])
        rows.append({
            "Bacteria": bacterium,
            "Class": cls,
            "sim": center,
            "lo": lo,
            "hi": hi,
            "target": target,
            "n_runs": len(by_run) if by_run is not None else 0,
            "paired_drugs": ", ".join(sorted(drugs.get(key, ()))),
            "simulation_only": float(summarize(simulations)) if simulations is not None else None,
            "simulation_runs": len(simulations) if simulations is not None else 0,
        })
    if reviewed:
        figure2_references.annotate(rows, rb)
    result = pd.DataFrame(rows)
    if reviewed:
        result.attrs["surveillance_notes"] = figure2_references.surveillance_notes(rb, summarize)
    return result


def _f2_slugify_value(name: object) -> str:
    return str(name or "").strip().lower().replace(" ", "_")


def _f2_slugify_bacteria_value(name: object) -> str:
    slug = _f2_slugify_value(name)
    return _F2_BACTERIA_SLUG_NORMALIZATION_OVERRIDES.get(slug, slug)


def _f2_apply_display_filters(rb: pd.DataFrame, *, include_rifamycins=False) -> pd.DataFrame:
    """Apply the existing class and organism exclusions without a matrix filter."""
    if rb.empty:
        return rb

    kept_indices: list[object] = []
    dropped_excluded = 0
    for (_, cls), rows in rb.groupby(["Bacteria", "Class"], dropna=False, sort=False):
        bacterium = rows["Bacteria"].iloc[0]
        bacterium_slug = _f2_slugify_bacteria_value(bacterium)
        cls_name = str(cls)

        if bacterium_slug in _F2_EXCLUDED_BACTERIA_SLUGS or (not include_rifamycins and cls_name in _F2_EXCLUDED_CLASSES):
            dropped_excluded += 1
            continue
        kept_indices.extend(rows.index.tolist())

    if dropped_excluded:
        print(f"  Figure 2: excluded {dropped_excluded} special-case organism/class cell(s).")

    if not kept_indices:
        return rb.iloc[0:0].copy()
    return rb.loc[kept_indices].copy()


def _f2_is_valid_organism_label(v: object) -> bool:
    """Return False for separator/header artifacts that are not organism names."""
    if v is None:
        return False
    if isinstance(v, float) and np.isnan(v):
        return False
    s = str(v).strip()
    if not s or s.lower() == "nan":
        return False
    dash_normalised = (
        s.replace("\u2013", "-")
        .replace("\u2014", "-")
        .replace("\u2212", "-")
        .replace("\u00e2\u20ac\u201c", "-")
        .replace("\u00e2\u20ac\u201d", "-")
    )
    compact = "".join(ch for ch in dash_normalised if not ch.isspace())
    return set(compact) != {"-"}


def _f2_part_organisms(labels: list[str]) -> tuple[dict[str, list[str]], list[str]]:
    """Give each bacterium one part. Also return the names that no part lists.

    Unlisted bacteria join the last part. A listed bacterium without data keeps
    its place so that its panel can say so.
    """
    by_slug: dict[str, list[str]] = {}
    for label in labels:
        by_slug.setdefault(_f2_slugify_bacteria_value(label), []).append(label)
    members: dict[str, list[str]] = {}
    for part, (_, _, listed) in _F2_PAPER_PARTS.items():
        members[part] = []
        for name in listed:
            members[part] += by_slug.pop(_f2_slugify_bacteria_value(name), [name])
    unlisted = sorted(label for group in by_slug.values() for label in group)
    members["2iii"] += unlisted
    return members, unlisted


_F2_REVIEW_NOTES = [
    "<strong>What the bars mean.</strong> Burgundy shows the percentage of active infection-days "
    "with positive stored any_r. Grey bars show review-informed estimates for that same quantity. "
    "No study directly measures this outcome. The historical files do not identify the original "
    "source of every drug-specific estimate.",
    "<strong>How uncertain are the estimates?</strong> Each grey bar averages the available "
    "historical estimates for drugs in its class. We chose review-informed plausible ranges of "
    f"±{figure2_references.HALF_WIDTH['complete']} percentage points when estimates cover all eligible "
    f"members and ±{figure2_references.HALF_WIDTH['partial']} points for partial coverage (lighter grey), "
    "limited to 0–100%. These are judgement-based ranges, not statistical intervals. "
    "Coverage describes which drugs contributed. Even complete coverage can leave substantial uncertainty.",
    "<strong>Who is counted?</strong> The model includes symptomatic, asymptomatic and residual infections, "
    "including people who never seek care or receive antibiotics. Each active day counts, so longer "
    "infections contribute more. Surveillance often counts a first or deduplicated clinical isolate. "
    "Access to care and testing, referral, severity, treatment failure and previous antibiotic use "
    "can all influence who is sampled.",
    "<strong>What counts as resistance?</strong> The simulation includes small positive resistance "
    "effects and mechanisms present in a minority of bacteria. Laboratory results depend on the "
    "organism recovered, specimen timing, test method, drug panel, clinical breakpoints and "
    "handling of intermediate results. This figure does not use simulated AST reports.",
    "<strong>Which populations and drugs?</strong> The model pools infection sites, ages, regions "
    "and care settings. Studies differ in year, country coverage, weighting, hospital and community "
    "mix, infection origin, specimen (e.g. blood, urine or stool), species grouping and inclusion of "
    "colonisation. Resistance to a marker drug or to any drug in a class can differ from a class mean.",
    "<strong>Class averages.</strong> Each measured drug with baseline potency ≥ 0.15 receives equal "
    "weight in the simulation. The grey average can cover fewer drugs. The CSV lists eligible, "
    "measured and reference drugs. No usable estimate means no grey bar. We omit withdrawn, "
    "unrepresentable and historical syphilis references. N/A indicates a missing simulation, never zero.",
]


def _f2_draw_bacterium(ax, organism: str, rows: pd.DataFrame, slots: int) -> None:
    """Draw one bacterium by drug class, labelling short, zero and missing bars.

    Where from_counts is true, counts gave the simulated percentage and its zero is
    exact. All other percentages come from the snapshot, which rounds them.
    """
    ax.set_title(organism, fontsize=11, fontstyle="italic", pad=4)
    if rows.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes, color="#888")
        ax.axis("off")
        return

    reviewed = "reference_basis" in rows
    classes = set(rows["Class"])
    ordered = [cls for cls in _F2_CLASS_ORDER if cls in classes]
    ordered += sorted(classes.difference(ordered))
    width = 0.38
    # On panels without error bars, one bar() call can create all the same
    # rectangles in order. Keep individual calls for asymmetric intervals.
    batch = not rows["simulation_runs" if reviewed else "n_runs"].gt(1).any()
    target_ranges = []
    bars: list[tuple[float, float, str]] = []

    def mark(x: float, text: str, top: float = 0) -> None:
        # Vertical labels fit side by side when a zero meets a missing benchmark.
        # The label starts above any error bar, which ends at top.
        ax.text(x, top + 1, text, ha="center", va="bottom", rotation=90, fontsize=6, color="#444")

    def draw(
        x: float, value: float, colour: str, exact: bool = False, top: float = 0, **options
    ) -> None:
        if batch:
            bars.append((x, value, colour))
        else:
            ax.bar(x, value, width, color=colour, alpha=0.85, **options)
        if value < 1:
            # A bar this short is hard to see. Without a label it would look like missing data.
            mark(x, "0%" if exact and value == 0 else f"{value:.2f}%", top)

    for i, row in enumerate(rows.set_index("Class").loc[ordered].itertuples()):
        left, right = i - width / 2, i + width / 2
        sim_runs = row.simulation_runs if reviewed else row.n_runs
        if sim_runs:
            errors, top = None, 0
            if sim_runs > 1:
                errors = [[max(0, row.sim - row.lo)], [max(0, row.hi - row.sim)]]
                top = row.hi
            draw(
                left, row.sim, _F2_COLOUR_SIM, row.from_counts, top, yerr=errors, capsize=2.5,
                error_kw={"elinewidth": 0.8, "capthick": 0.8, "ecolor": _F2_COLOUR_SIM_ERROR},
            )
            if not reviewed:
                draw(right, row.target, _F2_COLOUR_TARGET)
        elif reviewed:
            mark(left, "N/A")
        elif pd.notna(row.simulation_only):
            draw(left, row.simulation_only, _F2_COLOUR_SIM_ONLY, row.from_counts)
            mark(right, "N/A")
        else:
            # With no bar to stand beside, the label belongs to the whole class.
            mark(i, "N/A")

        if reviewed and pd.notna(row.target):
            draw(right, row.target, figure2_references.GREYS[row.reference_basis], top=row.target_hi)
            target_ranges.append((right, row.target, row.target_lo, row.target_hi))

    if target_ranges:
        positions, centres, lower, upper = np.asarray(target_ranges).T
        ax.errorbar(positions, centres, yerr=[centres - lower, upper - centres],
                    fmt="none", ecolor="#616161", elinewidth=.8, capsize=1.6,
                    capthick=.8, zorder=3)
    if bars:
        positions, heights, colours = zip(*bars)
        ax.bar(positions, heights, width, color=colours, alpha=0.85)
    ax.set_xticks(
        np.arange(len(ordered)), [_F2_CLASS_SHORT.get(cls, cls) for cls in ordered],
        rotation=45, ha="right", fontsize=7.5,
    )
    # Equal slots in every panel keep the bars one width across the figures.
    ax.set_xlim(-0.7, slots - 0.3)
    ax.set_ylim(0, 105)
    ax.set_ylabel("Resistance (%)", fontsize=9.5, labelpad=3)
    ax.tick_params(axis="y", labelsize=8)
    ax.axhline(100, color="#ccc", linewidth=0.4, linestyle="--")
    ax.grid(axis="y", linewidth=0.35, alpha=0.5)
    ax.spines[["top", "right"]].set_visible(False)


def _render_resistance_panel(
    class_summary: pd.DataFrame,
    out_dir: Path,
    *,
    stem: str,
    title: str,
    description: str,
    organisms: list[str],
    notes: list[str] | tuple[str, ...] = (),
) -> None:
    """Save one figure from _f2_class_comparisons, with a panel per listed bacterium.

    Pass the whole table when several figures share it. Its longest class list
    sets the bar width, so the bars stay comparable. The image has no title. It
    carries the plain-text description, which should name the statistic and the
    interval because the table does not. Figures 2A and 2B have many rows, so they
    repeat the description and the key at the top. Notes may contain HTML and
    appear on every page, including one without a chart.
    """
    shown = class_summary
    if not shown.empty:
        shown = shown.loc[shown["Bacteria"].isin(organisms)]
    reviewed = "reference_basis" in shown
    if shown.empty or (not reviewed and not shown["simulation_runs"].any()):
        if shown.empty:
            status = "unavailable"
            message = (
                "No per-run resistance comparison is available for these bacteria. "
                "Each run needs benchmarks with bacterium, class and drug labels."
            )
        else:
            status = "no-values"
            message = "The benchmarks for these bacteria have no usable simulated percentage."
        _save_figure(None, out_dir, stem, title, message, list(notes), status=status)
        return

    csv_path = out_dir / FIGURES_DIRNAME / f"{stem}_comparisons.csv"
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    shown.to_csv(csv_path, index=False)

    # Figures 2A and 2B calculate their simulated percentages from daily counts.
    from_counts = stem in {figure["stem"] for figure in _F2_SETTING_FIGURES.values()}
    shown = shown.assign(from_counts=from_counts)

    ncols = 3
    nrows = math.ceil(len(organisms) / ncols)
    height = 4.2 * nrows
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.8 * ncols, height), squeeze=False)
    panels = axes.ravel()
    slots = int(class_summary.groupby("Bacteria")["Class"].nunique().max())
    for ax, organism in zip(panels, organisms):
        _f2_draw_bacterium(ax, organism, shown.loc[shown["Bacteria"] == organism], slots)
    for ax in panels[len(organisms):]:
        ax.axis("off")

    key = {
        "handles": [
            mpatches.Patch(color=_F2_COLOUR_SIM, alpha=0.85, label="Paired simulation"),
            mpatches.Patch(color=_F2_COLOUR_TARGET, alpha=0.85, label="Review-informed estimate"),
            mpatches.Patch(color=_F2_COLOUR_SIM_ONLY, alpha=0.85, label="Simulation only (no pair)"),
        ],
        "loc": "lower center", "ncol": 3, "fontsize": 10, "frameon": False,
    }
    if reviewed:
        greys = figure2_references.GREYS
        key["handles"] = [
            mpatches.Patch(color=_F2_COLOUR_SIM, label="Simulation · infection-days"),
            mpatches.Patch(color=greys["complete"], alpha=.85, label="Review-informed estimate · all drugs in class"),
            mpatches.Patch(color=greys["partial"], alpha=.85, label="Review-informed estimate · some drugs in class"),
        ]
    fig.legend(**key, bbox_to_anchor=(0.5, 0))
    if from_counts:
        # This key stands above the panels, so they keep their size.
        fig.legend(**key, bbox_to_anchor=(0.5, 1), title=description, title_fontsize=12)
    exact_zero = "0% marks a simulated zero calculated from counts. " if from_counts else ""
    caption = (
        f"{description} Vertical labels give values below 1%. {exact_zero}0.00% marks a value that "
        "rounds to zero and may be slightly positive. N/A marks an unavailable comparison."
    )
    if reviewed:
        caption = (
            description + " Grey whiskers show review-informed plausible ranges. "
            "These ranges reflect judgement. N/A means no simulation estimate. "
            "Values below 1% are rounded."
        )
    fig.text(0.5, 0, textwrap.fill(caption, 170), ha="center", va="top", fontsize=8.5, color="#555")
    # Reserve the same strip for the legend whatever the number of rows.
    fig.tight_layout(rect=(0, 0.45 / height, 1, 1))

    present = set(shown["Bacteria"])
    missing = [name for name in organisms if name not in present]
    page_notes = list(notes)
    if missing:
        page_notes.append(f"No resistance data were available for {escape(', '.join(missing))}.")
    extra = f"<p><a href='{csv_path.name}'>Class comparisons and run counts (CSV)</a></p>"
    comparison_layout = None
    try:
        if __package__:
            from . import daily_report_inputs
        else:
            import daily_report_inputs
    except ImportError:
        pass
    else:
        exporter = daily_report_inputs.export.get()
        if exporter is not None:
            layout = dict(
                stem=stem, title=title, description=description, caption=caption,
                organisms=organisms, slots=slots, version=matplotlib.__version__,
                size=fig.get_size_inches().tolist(), dpi=_PNG_DPI, bbox=_FIGURE_BBOX,
                positions=[list(map(float, panel.get_position().bounds)) for panel in panels],
                table=hashlib.sha256(csv_path.read_bytes()).hexdigest(),
            )
            comparison_layout = exporter, layout
    _save_figure(
        fig, out_dir, stem, title, escape(description),
        [*page_notes, *(_F2_REVIEW_NOTES if reviewed else _F2_COMPARISON_NOTES)],
        extra_html=extra,
        status="partial" if missing or not shown["n_runs"].any() else None,
        comparison_layout=comparison_layout,
    )


def make_figure_2_paper_parts(
    agg: dict,
    out_dir: Path,
    *,
    runs: list[dict] | None = None,
    summary_mode: str | None = None,
    part: str | None = None,
) -> None:
    """Save Figures 2i, 2ii and 2iii, or only the named part, from one comparison."""
    if part is not None and part not in _F2_PAPER_PARTS:
        raise ValueError(f"Unknown Figure 2 part {part!r}. Use one of: {', '.join(_F2_PAPER_PARTS)}.")
    mode = _f2_normalize_summary_mode(summary_mode or _f2_default_summary_mode())
    if runs is None:
        # Aggregated intervals cannot recover which drugs were paired in each run.
        runs = [agg] if agg.get("n_runs", 1) == 1 else []
    print(f"  Figure 2: summary mode = {mode}.")
    class_summary = _f2_class_comparisons(runs, mode)
    labels = [] if class_summary.empty else class_summary["Bacteria"].unique().tolist()
    members, unlisted = _f2_part_organisms(labels)

    statistic, interval = "median", "5th–95th percentile range"
    if mode == _F2_SUMMARY_MEAN_CI:
        statistic, interval = "mean", "approximate 95% t confidence interval, limited to 0–100%,"
    description = (
        f"Bars show the {statistic} of the run-level values. Simulation error bars show the "
        f"{interval} for classes with at least two paired runs."
    )
    notes = [
        "The snapshot rounds percentages to two decimal places. A small positive percentage "
        "can therefore appear as 0.00%. Missing measurements are excluded.",
        "Each contributing run has equal weight. The paired drugs may vary across runs. "
        f"Run counts vary by class. Per-run summaries supplied: {len(runs)}.",
        "The bacteria are grouped for display. The groups do not define model strata. "
        "Figures 2i, 2ii and 2iii together include every eligible bacterium.",
    ]
    if "reference_basis" in class_summary:
        description = (
            f"Simulation bars show the {statistic} across runs. Burgundy whiskers show the "
            f"{interval.rstrip(',')} when at least two runs contribute."
        )
        notes[1] = f"Each run contributes equally. The number of runs with data may vary. Runs supplied: {len(runs)}."
    for key in [part] if part else list(_F2_PAPER_PARTS):
        stem, group, _ = _F2_PAPER_PARTS[key]
        part_notes = list(notes)
        comparison = class_summary.attrs.get("surveillance_notes", {}).get(key)
        if comparison:
            part_notes.insert(0, comparison)
        if agg.get("meta", {}).get("summary_reference_set") == "amr.v3.summary.v2":
            part_notes.extend(source_notes(stem))
        if key == "2iii" and unlisted:
            part_notes.append(
                f"This part also shows bacteria outside the listed groups: {escape(', '.join(unlisted))}."
            )
        _render_resistance_panel(
            class_summary, out_dir, stem=stem,
            title=f"Figure {key}. Resistance across active infection-days in {group}",
            description=description, organisms=members[key], notes=part_notes,
        )


def make_figure_2_calibration_resistance_fit(
    agg: dict,
    out_dir: Path,
    *,
    runs: list[dict] | None = None,
    summary_mode: str | None = None,
) -> None:
    """Save the three parts for callers of the single-figure name."""
    make_figure_2_paper_parts(agg, out_dir, runs=runs, summary_mode=summary_mode)


# ---------------------------------------------------------------------------
# Figures 2A and 2B — Resistance among active-infection person-days by care setting
# ---------------------------------------------------------------------------

# Schema 17 records two matching daily counts for each care setting: the active
# infection records of a bacterium, and those with a positive stored resistance
# value for a drug. Both are counted at the end of the day and use the person's
# hospital tag from the start of that day, so their sums over days are person-days.
_F2_SETTING_FIGURES: dict[str, dict[str, str]] = {
    "hospital": {
        "label": "Figure 2A",
        "stem": _report_stem("make_figure_2a_hospital_resistance_fit"),
        "title": (
            "Figure 2A. All-setting review-informed estimates compared with resistance among "
            "active-infection person-days while hospitalised, by bacterium and drug class"
        ),
        "tag": (
            "Hospital means that the person was tagged as in hospital at the start of that day. "
            "It does not mean that the infection was acquired in hospital."
        ),
    },
    "community": {
        "label": "Figure 2B",
        "stem": _report_stem("make_figure_2b_community_resistance_fit"),
        "title": (
            "Figure 2B. All-setting review-informed estimates compared with resistance among "
            "active-infection person-days while in the community, by bacterium and drug class"
        ),
        "tag": (
            "Community means that the person was not tagged as in hospital at the start of that "
            "day. It does not mean that the infection was acquired in the community. The output "
            "derives each daily community resistant count as the resistant records in all "
            "settings minus those tagged as in hospital. The community infection count is "
            "recorded directly."
        ),
    },
}

# A run can hold every day since 1930. Read literal tokens in bounded batches.
_F2_SETTING_BATCH_CELLS = 500_000


def _f2_setting_exact_counts(tokens: pd.Series) -> list[int]:
    """Parse unsigned daily counts as Python integers, which neither round nor wrap."""
    if tokens.dtype == np.int64:
        if (tokens < 0).any():
            raise ValueError(f"missing or invalid count in {tokens.name}")
        return tokens.tolist()
    if tokens.dtype == object:
        # Native rows already contain Python strings. Match the same ASCII digits,
        # including leading zeros, without building a regex mask for each drug.
        cells = tokens.to_numpy(copy=False)
        valid = all(
            isinstance(cell, str) and len(cell) <= 20 and cell.isascii() and cell.isdecimal()
            for cell in cells
        )
    else:
        cells = tokens
        valid = tokens.str.fullmatch(r"[0-9]{1,20}", na=False).all()
    if not valid:
        raise ValueError(f"missing or invalid count in {tokens.name}")
    values = list(map(int, cells))
    if max(values) >= 2**64:
        raise ValueError(f"out-of-range count in {tokens.name}")
    return values


def _f2_file_identity(info: os.stat_result) -> tuple[int, ...]:
    # Windows Python 3.13 can return creation time via stat().st_ctime_ns
    # but change time via fstat(). Compare the same timestamp on both paths.
    stamp = info.st_birthtime_ns if os.name == "nt" and hasattr(info, "st_birthtime_ns") else info.st_ctime_ns
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, stamp


def _f2_setting_window(path: Path, identity: tuple[int, ...], first: int, stop: int):
    """Scan in file order so the first invalid row or read failure is authoritative."""
    table = _daily_table(path)
    if table is not None:
        if __package__:
            from .daily_report_inputs import window
        else:
            from daily_report_inputs import window
        return window(table, first, stop)
    if path.suffix.lower() != ".csv":
        return None
    with path.open("rb", buffering=1024**2) as source:
        if _f2_file_identity(os.fstat(source.fileno())) != identity:
            raise ValueError("source changed before reading daily counts")
        line = source.readline(8 * 1024**2)
        if (not line.startswith(b"time_step,simulation_summary_schema_version,policy_option,run_id,")
                or not re.fullmatch(rb"[A-Za-z0-9_.,-]+\n", line)):
            return None
        header = tuple(line[:-1].decode("ascii").split(","))
        if len(set(header)) != len(header):
            raise ValueError("duplicate input columns")
        offsets = []
        seen = set()
        # Scan to EOF even after the window. A duplicate can occur anywhere.
        while line := source.readline(1024**2):
            if not line.endswith(b"\n"):
                return None
            raw = np.frombuffer(line, dtype=np.uint8, count=len(line) - 1)
            if not raw.size:
                raise ValueError("inconsistent daily CSV row width")
            if raw.min() < 43 or raw.max() > 126:
                return None  # Use the CSV dialect reader for quoting or whitespace.
            if np.count_nonzero(raw == 44) != len(header) - 1:
                raise ValueError("inconsistent daily CSV row width")
            prefix = line[:256].split(b",", 4)
            if len(prefix) != 5:
                return None
            if not re.fullmatch(rb"[0-9]+(?:\.[0-9]+)?", prefix[2]):
                raise ValueError("invalid policy in daily CSV")
            if not re.fullmatch(rb"0+(?:\.0+)?", prefix[2]):
                continue
            day = prefix[0]
            if not day.isdigit() or len(day) > 10:
                raise ValueError("invalid model days")
            step = int(day)
            if first <= step < stop:
                if step in seen:
                    raise ValueError("expected one baseline observation on each day of 2022–2025")
                seen.add(step)
                offsets.append((source.tell() - len(line), len(line)))
        if _f2_file_identity(os.fstat(source.fileno())) != identity:
            raise ValueError("source changed while reading daily counts")
    return header, tuple(offsets)


def _f2_setting_records(source, header, positions):
    """Validate the entire CSV record, then retain only the requested cells."""
    take = itemgetter(*positions)
    try:
        records = csv.reader((line.decode("utf-8") for line in source), strict=True)
        labels = next(records, [])
        if labels:
            labels[0] = labels[0].removeprefix("\ufeff")
        if tuple(labels) != header:
            raise ValueError("duplicate input columns or changed header")
        for fields in records:
            # Projecting earlier could hide malformed or extra unselected cells.
            if len(fields) != len(header):
                raise ValueError("inconsistent daily CSV row width")
            yield take(fields)
    except csv.Error as exc:
        raise ValueError("malformed daily CSV") from exc


def _f2_block_counts(raw, starts, stops):
    """Convert one block of ordinary 1–18 digit counts without overflow."""
    lengths = stops - starts
    if lengths.min() < 1 or lengths.max() > 18:
        return None
    values = np.zeros(lengths.shape, dtype=np.int64)
    for place in range(lengths.max()):
        inside = lengths > place
        digits = raw[starts + np.where(inside, place, 0)] - 48
        if digits.max() > 9:
            return None
        values = np.where(inside, 10 * values + digits, values)
    return values


def _f2_tokens(block, starts, stops):
    return [[block[a:b].decode("ascii") for a, b in zip(left, right)]
            for left, right in zip(starts.tolist(), stops.tolist())]


def _f2_setting_typed(source, offsets, selected: np.ndarray, texts: int, width: int):
    """Read each indexed row once. Preserve unusual tokens for exact validation."""
    strings, counts = [], []
    for part in itertools.batched(offsets, 8):
        rows = []
        for start, size in part:
            source.seek(start)
            line = source.read(size)
            if len(line) != size or not line.endswith(b"\n"):
                raise ValueError("source changed while reading daily counts")
            if not line.isascii():
                raise ValueError("expected ascii data in indexed daily counts")
            rows.append(line)

        block = b"".join(rows)
        raw = np.frombuffer(block, dtype=np.uint8)
        ends = np.flatnonzero((raw == 44) | (raw == 10))
        if (len(ends) != len(rows) * width or block.count(b"\n") != len(rows)
                or not (raw[ends[width - 1::width]] == 10).all()):
            raise ValueError("inconsistent daily CSV row width")
        cells = np.arange(len(rows))[:, None] * width + selected
        starts = np.where(cells > 0, ends[cells - 1] + 1, 0)
        stops = ends[cells]

        strings.extend(_f2_tokens(block, starts[:, :texts], stops[:, :texts]))
        starts, stops = starts[:, texts:], stops[:, texts:]
        values = _f2_block_counts(raw, starts, stops)
        if values is None:
            # The downstream validator owns error ordering and the unsigned
            # 64-bit boundary. It must see these exact bytes, never a reread.
            values = np.asarray(_f2_tokens(block, starts, stops), dtype=object)
        counts.append(values)
    if any(chunk.dtype == object for chunk in counts):
        # Mixed batches must still be all decimal strings or original tokens.
        counts = [chunk if chunk.dtype == object else chunk.astype(str).astype(object) for chunk in counts]
    return strings, np.concatenate(counts)


def _f2_setting_batches(
    path: Path, stamp: tuple[int, ...], header, offsets, wanted: list[str], batch: int, texts: int,
):
    """Keep literal tokens and file order while bounding the rows and columns in memory.

    The first `texts` columns are text. In native rows, ordinary counts in the others are int64.
    """
    positions = {name: i for i, name in enumerate(header)}
    selected = [positions[name] for name in wanted]
    with path.open("rb") as source:
        if _f2_file_identity(os.fstat(source.fileno())) != stamp:
            raise ValueError("source changed before reading daily counts")
        if offsets is None:
            for rows in itertools.batched(_f2_setting_records(source, header, selected), batch):
                yield pd.DataFrame(rows, columns=wanted, dtype=str)
            return

        indices = np.array(selected)
        for part in itertools.batched(offsets, batch):
            strings, counts = _f2_setting_typed(source, part, indices, texts, len(header))
            yield pd.concat([
                pd.DataFrame(strings, columns=wanted[:texts], dtype=object),
                pd.DataFrame(counts, columns=wanted[texts:]),
            ], axis=1)


def _daily_count_totals(
    window: pd.DataFrame, wanted: list[str], identity_width: int, denominators: np.ndarray,
) -> list[int] | None:
    """Reduce one typed batch, leaving exceptional values to the literal validator.

    The projection puts all infected counts first. Each remaining column has
    a designated infected column in the same row. The bound is per batch
    because Python integers accumulate the totals across batches.
    """
    if window.columns.tolist() != wanted or window.empty:
        return None
    counts = window.iloc[:, identity_width:].to_numpy(copy=False)
    if counts.dtype != np.int64 or counts.min() < 0 or counts.max() > np.iinfo(np.int64).max // len(counts):
        return None
    positives = counts[:, counts.shape[1] - len(denominators):]
    if np.any(positives > counts[:, denominators]):
        return None
    return counts.sum(axis=0, dtype=np.int64).tolist()


def _f2_setting_person_days(
    csv_path: Path, setting: str, pairs: set[tuple[str, str]],
) -> tuple[dict[str, int], dict[tuple[str, str], int]]:
    """Sum one run's daily setting counts over the baseline days of 2022–2025.

    Returns infected person-days by bacterium and resistant person-days by
    bacterium and drug. A ValueError explains why the run is unmeasured.
    """
    first = (2022 - _F1_SIM_EPOCH_YEAR) * 365
    stop = (2026 - _F1_SIM_EPOCH_YEAR) * 365
    path = csv_path.resolve()
    stamp = _f2_file_identity(path.stat())
    index = (_daily_index.get() or _f2_setting_window)(path, stamp, first, stop)
    header = index[0] if index is not None else _simulation_csv_column_names(csv_path)
    if header is None:
        raise ValueError("cannot read the CSV header")
    available = set(header)
    identity = ["simulation_summary_schema_version", "run_id", "time_step", "policy_option"]
    if not available.issuperset(identity):
        raise ValueError("missing the schema, run, day or policy column")

    infected_suffix = f"_currently_infected_{setting}_count"
    positive_marker = f"_infected_with_any_r_positive_{setting}_"
    infected_columns: dict[str, str] = {}
    positive_columns: dict[tuple[str, str], str] = {}
    for name in header:
        if name.endswith(infected_suffix):
            bacterium = _f2_slugify_bacteria_value(name[: -len(infected_suffix)])
            existing = infected_columns.setdefault(bacterium, name)
        elif positive_marker in name:
            raw, _, drug = name.partition(positive_marker)
            key = (_f2_slugify_bacteria_value(raw), _f2_slugify_value(drug))
            if key not in pairs:
                continue
            existing = positive_columns.setdefault(key, name)
        else:
            continue
        if existing != name:
            raise ValueError(f"{existing} and {name} describe the same {setting} count")
    if not positive_columns:
        raise ValueError(f"no {setting} count columns for the bacterium–drug pairs in its summary")
    for (bacterium, _), name in positive_columns.items():
        if bacterium not in infected_columns:
            raise ValueError(f"{name} has no matching {setting} infection count")
    infected_columns = {key[0]: infected_columns[key[0]] for key in positive_columns}
    wanted = [*identity, *infected_columns.values(), *positive_columns.values()]
    if any(f"{name}.1" in available for name in wanted):
        raise ValueError("duplicate input columns")

    days: list[int] = []
    run_ids: set[str] = set()
    infected_days = dict.fromkeys(infected_columns, 0)
    positive_days = dict.fromkeys(positive_columns, 0)
    slots = {name: i for i, name in enumerate(infected_columns)}
    denominators = np.array([slots[bacterium] for bacterium, _ in positive_columns], dtype=np.intp)
    table = _daily_table(path)
    if table is not None and 0 <= first < stop <= table.days:
        count_names = wanted[len(identity):]
        try:
            counts = table.frame(count_names, start=first, stop=stop)
        except ValueError:
            counts = None
        if counts is not None:
            totals = _daily_count_totals(counts, count_names, 0, denominators)
            if totals is not None:
                split = len(infected_columns)
                return (
                    dict(zip(infected_columns, totals[:split], strict=True)),
                    dict(zip(positive_columns, totals[split:], strict=True)),
                )
    batch = max(1, _F2_SETTING_BATCH_CELLS // len(wanted))
    if path.suffix.lower() == ".csv":
        offsets = index[1] if index is not None else None
        batches = closing(
            _f2_setting_batches(path, stamp, header, offsets, wanted, batch, len(identity))
        )
    else:
        batches = pd.read_csv(
            csv_path, usecols=wanted, dtype=str, na_filter=False, engine="python", chunksize=batch,
        )
    with batches as reader:
        for chunk in reader:
            policy = chunk["policy_option"].str.strip()
            if not policy.str.fullmatch(r"[0-9]+(?:\.[0-9]+)?", na=False).all():
                raise ValueError("invalid policy in daily CSV")
            baseline = chunk.loc[policy.str.fullmatch(r"0+(\.0+)?", na=False)]
            if not baseline["time_step"].str.fullmatch(r"[0-9]{1,10}", na=False).all():
                raise ValueError("invalid model days")
            step = baseline["time_step"].astype("int64")
            selected = step.ge(first) & step.lt(stop)
            window = baseline.loc[selected]
            if window.empty:
                continue
            if not window["simulation_summary_schema_version"].eq("18").all():
                raise ValueError("schema 18 is required on each selected day")
            days.extend(step[selected].tolist())
            run_ids.update(window["run_id"])
            totals = _daily_count_totals(window, wanted, len(identity), denominators)
            if totals is not None:
                split = len(infected_columns)
                for bacterium, total in zip(infected_columns, totals[:split], strict=True):
                    infected_days[bacterium] += total
                for key, total in zip(positive_columns, totals[split:], strict=True):
                    positive_days[key] += total
                continue
            infected = {
                bacterium: _f2_setting_exact_counts(window[name])
                for bacterium, name in infected_columns.items()
            }
            for bacterium, values in infected.items():
                infected_days[bacterium] += sum(values)
            for key, name in positive_columns.items():
                values = _f2_setting_exact_counts(window[name])
                # Check each day before pooling. A pooled total can hide an invalid day.
                if any(positive > total for positive, total in zip(values, infected[key[0]])):
                    raise ValueError(f"{name} exceeds {infected_columns[key[0]]}")
                positive_days[key] += sum(values)

    if _f2_file_identity(csv_path.stat()) != stamp:
        raise ValueError("source changed while reading daily counts")
    if sorted(days) != list(range(first, stop)):
        raise ValueError(
            "expected one baseline observation on each day of 2022–2025; "
            "no other period is substituted"
        )
    run_id = next(iter(run_ids)) if len(run_ids) == 1 else ""
    if not re.fullmatch(r"[0-9]{1,7}", run_id) or not 1 <= int(run_id) <= 1_000_000:
        raise ValueError("expected one valid baseline run ID")
    return infected_days, positive_days


def _f2_setting_run(run: dict, csv_path: Path, setting: str) -> tuple[dict, dict[str, int]]:
    """Give one summary's benchmark rows the setting values of its own simulation CSV."""
    table = _comparison_drugs(run.get("resistance_benchmarks"))
    labels = ["Bacteria", "Class", "Drug"]
    if not isinstance(table, pd.DataFrame) or table.empty or not set(labels).issubset(table):
        raise ValueError(
            "its summary has no resistance benchmarks with bacterium, class and drug labels"
        )
    table = table.reset_index(drop=True)
    # Follow the summary's own rows. A pair for which it reports neither an
    # all-setting simulation value nor a benchmark gains no setting value here.
    reported = pd.Series(False, index=table.index)
    for column in ("Inf sim (%)", "Inf target (%)"):
        if column in table:
            reported |= table[column].map(_st2_numeric).notna()
    kept = [*labels, *(name for name in ("Inf target (%)", "Flags") if name in table)]
    rows = table.loc[reported, kept].reset_index(drop=True)
    keys = [
        (_f2_slugify_bacteria_value(_st2_text(bacterium)), _f2_slugify_value(_st2_text(drug)))
        for bacterium, drug in zip(rows["Bacteria"], rows["Drug"])
    ]
    infected_days, positive_days = _f2_setting_person_days(csv_path, setting, set(keys))

    tally = dict.fromkeys(("measured", "zero", "undefined", "absent"), 0)
    percent: list[float] = []
    days: list[object] = []
    resistant: list[object] = []
    for key in keys:
        positive = positive_days.get(key)
        total = infected_days.get(key[0], 0)
        if positive is None:
            # No count column: the pair is not represented in this output.
            tally["absent"] += 1
            values = (np.nan, np.nan, np.nan)
        elif total == 0:
            # Counted, with no person-days at risk. A percentage does not exist.
            tally["undefined"] += 1
            values = (np.nan, 0, 0)
        else:
            tally["measured"] += 1
            tally["zero"] += positive == 0
            values = (100 * positive / total, total, positive)
        percent.append(values[0])
        days.append(values[1])
        resistant.append(values[2])
    rows["Inf sim (%)"] = percent
    # Keep exact integers. Person-days can exceed the 64-bit range of a daily count.
    rows["Inf days"] = pd.Series(days, index=rows.index, dtype=object)
    rows["Res days"] = pd.Series(resistant, index=rows.index, dtype=object)
    return {"meta": run.get("meta", {}), "resistance_benchmarks": rows}, tally


def _f2_setting_same_run_csvs(
    runs: list[dict], csv_paths: list[Path],
) -> tuple[list[tuple[dict, Path]], list[str]]:
    """Pair each summary with the simulation CSV that its own snapshot records."""
    supplied = {Path(path).resolve() for path in csv_paths}
    located: list[tuple[Path, dict]] = []
    problems: list[str] = []
    for number, run in enumerate(runs, start=1):
        source = (run.get("meta") or {}).get("source_file")
        path = _resolve_project_path(source) if source else None
        if path is None or not path.is_file():
            problems.append(
                f"Summary {number}: its file is not available, so the simulation CSV of the "
                "same run cannot be identified."
            )
            continue
        located.append((path, run))
    # The shared matcher also rejects two summaries that record one simulation.
    # The report checks recorded digests when it locates the supplied files.
    recorded = dict(_matched_simulation_csvs([path for path, _ in located], supplied=supplied))
    pairs: list[tuple[dict, Path]] = []
    for path, run in located:
        csv_path = recorded.get(path)
        if csv_path is None:
            problems.append(
                f"{path.name}: the simulation CSV recorded for this run was not found among "
                "the supplied files."
            )
        else:
            pairs.append((run, csv_path))
    return pairs, problems


def _make_figure_2_setting_resistance_fit(
    agg: dict,
    out_dir: Path,
    csv_paths: list[Path],
    setting: str,
    runs: list[dict] | None,
    summary_mode: str | None,
) -> None:
    """Render one care setting, or state exactly why it is unavailable."""
    figure = _F2_SETTING_FIGURES[setting]
    label, stem, title = figure["label"], figure["stem"], figure["title"]
    mode = _f2_normalize_summary_mode(summary_mode or _f2_default_summary_mode())
    if runs is None:
        # Aggregated rows cannot be matched to each run's own simulation CSV.
        runs = [agg] if agg.get("n_runs", 1) == 1 else []

    def unavailable(status: str, reason: str, details: list[str] | None = None) -> None:
        print(f"  {label}: {reason}")
        _save_figure(
            None, out_dir, stem, title,
            f"{label} is unavailable. {reason} No chart or comparison file is written.",
            [escape(detail) for detail in details or []],
            status=status,
        )

    if not runs:
        unavailable(
            "unavailable",
            "It needs the resistance benchmarks of each calibration summary, so that every "
            "simulation CSV is compared with the summary of the same run. An aggregate of "
            "several runs cannot supply them.",
        )
        return
    if not csv_paths:
        unavailable(
            "unavailable",
            "No simulation CSV was found for these calibration summaries. The summaries hold "
            f"all-setting values only, and {setting} person-days are not estimated from them "
            "or from any other output.",
        )
        return

    matched, problems = _f2_setting_same_run_csvs(runs, csv_paths)
    setting_runs: list[dict] = []
    tally = dict.fromkeys(("measured", "zero", "undefined", "absent"), 0)
    for run, csv_path in matched:
        try:
            setting_run, states = _f2_setting_run(run, csv_path, setting)
        except OSError:
            problems.append(f"{csv_path.name}: cannot read the required daily counts.")
            continue
        except ValueError as error:
            problems.append(f"{csv_path.name}: {error}.")
            continue
        setting_runs.append(setting_run)
        for state, count in states.items():
            tally[state] += count
    for problem in problems:
        print(f"  {label}: not measured. {problem}")
    if not setting_runs:
        unavailable(
            "no-eligible-runs",
            f"No run supplied measured {setting} active-infection person-days for 2022–2025. "
            "Each run needs the schema 18 simulation CSV recorded by its own calibration summary, "
            f"with valid daily {setting} counts on every baseline day. Nothing is substituted "
            "for a run that lacks them.",
            problems,
        )
        return

    accounting = (
        f"Contributing runs: {len(setting_runs)} of {len(runs)}. Before negligible rows, "
        "rifamycins and MDR Mycobacterium tuberculosis are excluded, their bacterium–drug rows "
        f"comprise measured values: {tally['measured']}; observed zeros among them: "
        f"{tally['zero']}; values undefined for lack of {setting} active-infection person-days: "
        f"{tally['undefined']}; pairs absent from the CSV: {tally['absent']}."
    )
    class_summary = _f2_class_comparisons(setting_runs, mode, setting=True)
    if not class_summary.empty:
        # A class with a benchmark and no setting value in any run is not shown.
        class_summary = class_summary.loc[class_summary["simulation_runs"].gt(0)]
    if class_summary.empty:
        unavailable(
            "no-values",
            f"No displayed bacterium and drug class has a defined {setting} percentage. "
            f"{accounting} An undefined or absent value is not a resistance of zero.",
            problems,
        )
        return

    present = set(class_summary["Bacteria"])
    organisms = [name for name in _F2_ORGANISM_ORDER if name in present]
    organisms += sorted(present.difference(organisms))
    statistic = "mean" if mode == _F2_SUMMARY_MEAN_CI else "median"
    interval = (
        "approximate 95% t confidence interval, limited to 0–100%"
        if mode == _F2_SUMMARY_MEAN_CI else "5th–95th percentile range"
    )
    notes = [
        f"Each simulated value is one run's resistant {setting} person-days divided by its "
        f"{setting} active-infection person-days for that bacterium. Both are sums of daily "
        "counts over the 1,460 baseline days of 2022–2025. A day's count holds one record for "
        "each person with an active infection with that bacterium, so repeated days of one "
        "infection count repeatedly. Carriage without active infection is not counted.",
        "The daily counts are end-of-day records of living people whose infection level is "
        f"above the model's activity threshold. {figure['tag']}",
        "A record counts as resistant to a drug when its stored resistance value for that drug "
        "is above zero. Values are stored in 65,535 steps, so a level that rounds to zero is "
        "not counted.",
        "The review-informed estimates in the calibration summary pool care settings. "
        f"They are not {setting}-specific. Differences may reflect patient selection or "
        "the mix of infections. Interpret these comparisons descriptively.",
        "The paired bars use the same drugs for the simulation and reference estimate within each "
        f"run, with equal weight per drug. Both bars show the {statistic} of the run-level "
        f"values, with equal weight per run. Simulation error bars show the {interval} for "
        "classes with at least two paired runs.",
        f"A value of 0% is an observed zero: the run recorded {setting} active-infection "
        "person-days and none was resistant. Where a run recorded no such person-days for a "
        "bacterium, its percentage is undefined and the run contributes no value. A "
        f"bacterium–drug pair without {setting} count columns in a run's CSV is absent from "
        "that run. Neither case is shown as zero, and classes without a measured value in any "
        "run are omitted.",
        accounting,
        "Rows excluded from the prevalence score, negligible potency rows, rifamycins "
        "and MDR Mycobacterium tuberculosis are excluded.",
        _F2_DISPLAY_NOTE,
        *(f"Not measured for this figure. {escape(problem)}" for problem in problems),
    ]
    print(
        f"  {label}: {len(setting_runs)} of {len(runs)} run(s) contribute; "
        f"summary mode = {mode}."
    )
    if agg.get("meta", {}).get("summary_reference_set") == "amr.v3.summary.v2":
        notes.extend(source_notes(stem))
    _render_resistance_panel(
        class_summary.reset_index(drop=True),
        out_dir,
        stem=stem,
        title=title,
        description=(
            f"Resistance among {setting} active-infection person-days in 2022–2025 beside the "
            "all-setting review-informed estimate, by bacterium and drug class."
        ),
        organisms=organisms,
        notes=tuple(notes),
    )


def make_figure_2a_hospital_resistance_fit(
    agg: dict,
    out_dir: Path,
    csv_paths: list[Path],
    *,
    runs: list[dict] | None = None,
    summary_mode: str | None = None,
) -> None:
    """Figure 2A: resistance among active-infection person-days tagged as in hospital."""
    _make_figure_2_setting_resistance_fit(agg, out_dir, csv_paths, "hospital", runs, summary_mode)


def make_figure_2b_community_resistance_fit(
    agg: dict,
    out_dir: Path,
    csv_paths: list[Path],
    *,
    runs: list[dict] | None = None,
    summary_mode: str | None = None,
) -> None:
    """Figure 2B: resistance among active-infection person-days not tagged as in hospital."""
    _make_figure_2_setting_resistance_fit(agg, out_dir, csv_paths, "community", runs, summary_mode)


# ---------------------------------------------------------------------------
# Published style for main Figures 1, 3-5, 7-11 and 14
# ---------------------------------------------------------------------------

_PAPER_SIM_COLOUR = "#8C1D40"
_PAPER_SIM_ERROR_COLOUR = "#5E102A"
_PAPER_TARGET_COLOUR = "#4D4D4D"
_PAPER_ERROR_STYLE = {
    "elinewidth": 0.9, "ecolor": _PAPER_SIM_ERROR_COLOUR, "capthick": 0.9, "capsize": 2.5,
}
_PAPER_POINT_TARGET_NOTE = (
    "These review-informed estimates come from the calibration snapshot. No ranges were supplied for the "
    "plotted points. Reference ranges do not affect the scores."
)


def _paper_label_colour(colour: str) -> str:
    """Return readable text for a segment colour."""
    red, green, blue = mcolors.to_rgb(colour)
    luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
    return "#222222" if luminance >= 0.58 else "#FFFFFF"


def _paper_caption(title: str) -> str:
    """Show the title below the chart. The published images have no embedded title."""
    return f"<h1>{escape(title)}</h1>\n"


def _paper_mark_partial(fig: "plt.Figure", title: str, problems: list[str]) -> None:
    """Keep the warning in the image itself when some inputs are missing."""
    if problems:
        fig.suptitle(f"{title} (partial results)", fontsize=10.5, fontweight="bold")


def _paper_unmatched_snapshots(agg: dict | None, n_csvs: int) -> list[str]:
    if agg and n_csvs < agg.get("n_runs", 0):
        return ["Some snapshots have no matching simulation CSV with the required columns."]
    return []


def _paper_bacterium(value: object) -> str:
    """Drop the trailing asterisk. It flags infection incidence, not these figures' values."""
    return re.sub(r"\s*\*$", "", str(value).strip())


def _paper_window(agg: dict) -> str:
    """Name the years only when the snapshot metadata establish them."""
    meta = agg.get("meta") or {}
    reported = [_first_numeric_value(meta.get(key)) for key in ("target_year", "window_duration")]
    return "2022–2025" if reported == [2025, 4] else "the calibration window reported in the snapshots"


def _paper_run_label(label: str, count: float, n_runs: int) -> str:
    if n_runs > 1 and count < n_runs:
        return f"{label} (n={int(count)})"
    return label


def _paper_run_note(n_runs: int, has_simulation: bool) -> str:
    if not has_simulation:
        return "Only review-informed estimates are available. No run supplied a simulation value (n=0)."
    if n_runs > 1:
        return (
            f"Simulation medians use available observations from up to {n_runs} runs. "
            "Where fewer runs contributed, n gives the number with a simulation value. "
            "Error bars show the 5th–95th percentile range across runs, not a confidence interval."
        )
    return "Simulation values come from one run, so no between-run range is shown."


# A bar shorter than this share of the axis is too short to see, so it carries its value.
_PAPER_SHORT_BAR_SHARE = 0.005
_PAPER_SHORT_BAR_NOTE = (
    "A bar too short to see carries its value, and 0 means zero at the reported precision. "
    "A missing value is marked 'not available' rather than 0."
)


def _paper_small_value(value: float) -> str:
    """Give two significant digits without an exponent, so only a value of zero reads as 0."""
    if value == 0:
        return "0"
    return np.format_float_positional(value, precision=2, fractional=False, trim="-")


def _paper_bacterium_label(value: object) -> str:
    """Write a snapshot name as the other figures do, keeping acronyms and proper names."""
    return _figure_15_bacterium_label(_paper_bacterium(value))


def _paper_paired_bars(
    frame: pd.DataFrame,
    labels: list[str],
    xlabel: str,
    n_runs: int,
    *,
    bar_height: float = 0.38,
    label_style: str = "italic",
    shade_labels: dict[str, str] | None = None,
    label_simulation: bool = False,
) -> "plt.Figure":
    """Draw simulation above target for each row and label the bars too short to see.

    A missing value is named and a zero or small positive value is given, so the three stay
    distinct. Each label starts beyond its bar and range.
    """
    fig, ax = plt.subplots(figsize=(10.5, max(5.0, 0.52 * len(frame))))
    y = np.arange(len(frame))
    series = [("_sim", 0.5, _PAPER_SIM_COLOUR, "Simulation median" if n_runs > 1 else "Simulation")]
    if frame["_tgt_med"].notna().any():
        series.append(("_tgt", -0.5, _PAPER_TARGET_COLOUR, "Review-informed estimate"))
    drawn = []
    reviewed = "_tgt_lo" in frame
    for prefix, side, colour, label in series:
        values = frame[f"{prefix}_med"].to_numpy(dtype=float)
        positions = y + side * bar_height
        if not np.isfinite(values).any():
            drawn.append((values, positions, values, colour, prefix))
            continue
        is_reference = reviewed and prefix == "_tgt"
        has_range = is_reference or (prefix == "_sim" and n_runs > 1)
        errors = None
        if has_range:
            ranges = np.vstack(_asymmetric_errors(frame, prefix))
            if not is_reference:
                ranges[:, frame["_sim_n"].to_numpy() < 2] = np.nan
            if np.isfinite(ranges).any():
                errors = ranges
        ax.barh(
            positions,
            np.where(np.isfinite(values), values, 0.0),
            bar_height,
            color=frame["_shade"].tolist() if is_reference else colour,
            alpha=0.85,
            label="_nolegend_" if is_reference else label,
            xerr=errors,
            error_kw=dict(_PAPER_ERROR_STYLE, ecolor="#595959") if is_reference else dict(_PAPER_ERROR_STYLE),
        )
        upper = frame[f"{prefix}_hi"].to_numpy(dtype=float) if has_range else values
        drawn.append((values, positions, np.fmax(values, upper), colour, prefix))
    shortest = _PAPER_SHORT_BAR_SHARE * np.ptp(ax.get_xlim())
    for values, positions, ends, colour, prefix in drawn:
        for position in positions[~np.isfinite(values)]:
            missing = " descriptive only" if reviewed and prefix == "_tgt" else " not available"
            ax.text(0, position, missing, va="center", fontsize=7, color="#666666")
        for value, position, end in zip(values, positions, ends):
            if 0 <= value < shortest or (label_simulation and prefix == "_sim" and np.isfinite(value)):
                display = _paper_small_value(value) if value < shortest else f"{value:.3g}"
                ax.text(
                    end, position, f" {display}",
                    va="center", fontsize=7, color=colour,
                )
    ax.set_yticks(y)
    ax.set_yticklabels(
        [_paper_run_label(label, count, n_runs) for label, count in zip(labels, frame["_sim_n"])],
        fontsize=9, fontstyle=label_style,
    )
    ax.tick_params(axis="x", labelsize=9)
    ax.set_xlabel(xlabel, fontsize=11)
    if reviewed:
        handles, _ = ax.get_legend_handles_labels()
        present = set(frame.loc[frame["_tgt_med"].notna(), "_shade"])
        handles.extend(mpatches.Patch(color=shade, label=label, alpha=.85)
                       for shade, label in (shade_labels or _CARRIAGE_SHADES).items()
                       if shade in present)
        ax.legend(handles=handles, fontsize=9, frameon=False, loc="lower right")
    else:
        ax.legend(fontsize=9, frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", linewidth=0.4, alpha=0.5)
    fig.tight_layout()
    return fig


def _has_simulation_column(frame: pd.DataFrame, column: str | None) -> bool:
    """The worker requires a simulation column. Standalone can also show targets alone."""
    return (not frame.empty and column is not None
            and not any(term in column.lower() for term in ("target", "observed estimate")))


# ---------------------------------------------------------------------------
# Figure 1 — Headline metrics
# ---------------------------------------------------------------------------

def _use_summary_html(observations):
    rows = pd.DataFrame([antibiotic_use.measures(c) for c in observations])
    table = pd.DataFrame({
        "Measure, 2022–2025": rows.columns,
        "Median" if len(rows) > 1 else "Simulation": [
            antibiotic_use.display(x) for x in rows.median()
        ],
        "Runs": rows.count().values,
    })
    return (
        "<h2>Antibiotic exposure</h2><p>Current prescriptions at day end. A person taking two "
        "antibiotics contributes one treated person-day and two drug-days. The period ratio includes "
        "courses crossing the window boundaries.</p>"
        "<p>Klein et al. estimated 17 DDD per 1,000 inhabitants per day in 2023. The illustrative "
        "comparison range is 12–21 drug-days per 1,000 person-days excluding rifampicin. "
        "Daily users and class shares contribute to the Paper 1 score only.</p>" + _html_table(table)
    )


_CLASS_SHADES = {"#c5c5c5": "Review-informed estimate"}
_DEATH_SHADES = {
    "#737373": "Published estimate",
    "#969696": "Derived estimate",
    "#c5c5c5": "Provisional modelling assumption",
}


def _reference_ranges(agg):
    """Use the supplied range register, or the verified V3 register on the worker."""
    register = agg.get("calibration_target_ranges")
    if register is None and agg.get("meta", {}).get("summary_reference_set") == "amr.v3.summary.v2":
        register = load_reference_ranges(load_report_inputs())
    return register


def _display_ranges(frame, name, agg, family):
    """Use the run's verified display register, respecting the snapshot precision."""
    register = _reference_ranges(agg)
    if register is None:
        return frame
    classes = family == "drug_class_share"
    selected = register.loc[register.target_family.eq(family)]
    if selected.empty:
        return frame
    keys = selected.target_key.map(normalize_target_key)
    if not keys.is_unique:
        raise ValueError(f"Duplicate display ranges for {family}")
    lookup = selected.set_index(keys)
    labels = frame[name].map(normalize_target_key)
    # The frozen target file predates the shorter display label for J01M.
    if classes:
        labels = labels.replace({"quinolones (j01m)": "quinolones/fluoroquinolones (j01m)"})
    matched = lookup.reindex(labels)
    matched.index = frame.index
    if matched.unit.dropna().ne("percent" if classes else "millions").any():
        raise ValueError(f"Unexpected units for {family}")
    centre = matched.central_value
    recorded = frame["_tgt_med"].notna() & centre.notna()
    if not np.allclose(frame.loc[recorded, "_tgt_med"], centre[recorded], rtol=0, atol=.000051):
        raise ValueError(f"Snapshot and display register disagree for {family}")
    # Check the recorded snapshot against its own frozen register before
    # substituting any newer paper estimates. Never change the score inputs.
    if paper_estimates_enabled(agg):
        reviewed = paper_estimates(register)
        rows = reviewed.loc[reviewed.target_family.eq(family)]
        matched = rows.set_index(rows.target_key.map(normalize_target_key)).reindex(labels)
        matched.index = frame.index
        centre = matched.central_value
    result = frame.copy()
    if classes:
        # Daily exposure snapshots deliberately omit the old scoring targets.
        result["_tgt_med"] = centre.combine_first(frame["_tgt_med"])
    else:
        result.loc[recorded, "_tgt_med"] = centre[recorded]
    for column, bound in (("_tgt_lo", matched.plausible_lower), ("_tgt_hi", matched.plausible_upper)):
        result[column] = bound.where(result["_tgt_med"].notna())
    dark, mid, light = _DEATH_SHADES
    result["_shade"] = light if classes else matched.provenance_class.map({
        "published_source_range": dark, "source_informed_transformed": mid,
    }).fillna(light)
    return result


def _consumption_notes(runs):
    """Retain the matched shares and their distinct denominators in the footnotes."""
    def share(drugs):
        values = [antibiotic_use.share(c, drugs) for c in runs]
        valid = [v for v in values if np.isfinite(v)]
        if not valid:
            return "unavailable"
        low, mid, high = np.percentile(valid, [5, 50, 95])
        value = f"{mid:.2f}%" if mid >= .01 or mid == 0 else "&lt;0.01%"
        return value if len(valid) == 1 else f"{value} ({low:.2f}–{high:.2f}%)"

    comparisons = [
        f"{escape(name)} — model {share(drugs)}, WHO {point:g}% ({low:g}–{high:g}%)."
        for name, (point, low, high, drugs) in antibiotic_use.WHO_CLASSES.items()
    ]
    aware = [f"{escape(name)} {share(drugs)}" for name, drugs in antibiotic_use.AWARE.items()]
    repeat_note = (" Model ranges in parentheses give the 5th–95th percentiles across runs."
                   if len(runs) > 1 else "")
    return [
        "<strong>Matched drug groups.</strong> Both comparisons below exclude rifampicin. "
        "Model shares use drug-days. WHO reports median shares of defined daily doses (DDDs) "
        "and interquartile ranges across 60 reporting countries and territories in 2022. "
        "Product coverage, doses and country weighting differ." + repeat_note
        + " " + " ".join(comparisons),
        "<strong>WHO AWaRe.</strong> The model shares are " + ", ".join(aware) + ". "
        f"WHO reported {antibiotic_use.ACCESS_REFERENCE}% Access in its 2026 update. "
        "The 70% Access goal is a policy objective. Oral fosfomycin counts as Watch. "
        "Minocycline depends on route and furazolidone is unmapped. Both remain in the denominator. "
        "The model's prescribing reserve rule is separate from AWaRe.",
    ]


def _hospital_comparisons_html(agg):
    events = agg.get("hospital_use")
    if not events:
        return ""
    courses = agg["antibiotic_use"]
    cohorts = agg["episode_pathways"]
    rows = []
    per_run = []
    for totals, exposure, cohort in zip(events, courses, cohorts, strict=True):
        if not cohort or cohort.person_days != exposure["total_population"]:
            raise ValueError("Hospital reporting requires matching population windows")
        per_run.append(hospital_use.measures(totals, exposure, cohort.world))
    for group in zip(*per_run, strict=True):
        label, _, reference = group[0]
        valid = [v for _, v, _ in group if np.isfinite(v)]
        rows.append({
            "Measure": label,
            "Median" if len(events) > 1 else "Simulation": (
                hospital_use.display(np.median(valid), 3) if valid else "n/a"
            ),
            "Review-informed estimate (plausible range)": reference.label() if reference else "—",
            "Runs": len(valid),
        })
    return (
        "<h2>Hospital utilisation and sepsis</h2>"
        "<p>Entries count once per admission, even with concurrent infections. Repeat stays count separately. "
        "Hospital days per admission approximate length of stay because some stays cross the observation boundaries. "
        "Hospital status uses the start of each day among survivors. Antibiotic use is current at day end. "
        "These measures are related. The review-informed plausible ranges reflect judgement.</p>"
        + _html_table(pd.DataFrame(rows))
    )


def _admission_checks_html(cohorts):
    rows = []
    for check, valid, _, mid, _ in hospital_use.comparisons(cohorts):
        n = len(valid)
        if len(cohorts) == 1:
            denominator = f"{valid[0][0]:,} / {valid[0][1]:,}" if n else "n/a"
        else:
            denominator = f"{n} / {len(cohorts)}"
        rows.append({
            "Outcome": check.label,
            "Episodes / eligible" if len(cohorts) == 1 else "Contributing runs": denominator,
            "Median (%)" if len(cohorts) > 1 else "Simulation (%)": hospital_use.display(mid),
            "Review-informed estimate, % (plausible range)": check.reference.label(),
        })
    return (
        "<h2>Severity and admission checks</h2>"
        "<p>GI means gastrointestinal. Severity uses symptomatic episodes, including those acquired in hospital. "
        "Admission uses symptomatic episodes acquired outside hospital. The plausible ranges reflect clinical judgement. "
        "Small denominators can produce unstable percentages.</p>" + _html_table(pd.DataFrame(rows))
    )


_REVIEW_STATUSES = ("Invalid", "Hold", "Review", "Pending", "Limited", "Clear", "Checked")

_REVIEW_STYLE = """
.p1review{font:15px/1.5 system-ui,sans-serif;color:#19394a;max-width:1140px;margin:1.5rem auto;text-align:left}
.p1review h2{font-size:1.4rem;margin:1.3rem 0 .35rem}
.p1review p{margin:.35rem 0 .75rem}.p1review .sheet{overflow:auto;margin-bottom:1rem}
.p1review table{width:100%;border-collapse:collapse;font-size:14px;font-variant-numeric:tabular-nums}
.p1review td,.p1review th{background:white;color:#19394a;padding:7px 10px;text-align:left;
  border:0;border-bottom:1px solid #d9e2e6;vertical-align:top;white-space:normal}
.p1review th{background:#e7eff2;font-weight:600}.p1review summary{cursor:pointer;font-weight:bold}
.p1review .hold td:first-child,.p1review .invalid td:first-child{color:#92264a;font-weight:700}
.p1review .review td:first-child{color:#885100;font-weight:600}
.p1review .clear td:first-child,.p1review .checked td:first-child{color:#006758;font-weight:600}
.p1review .method{font-size:13px;color:#465c69}
"""


def _review_html(sections, method, *, embedded=False, worker=False):
    # The downloadable index scrolls wide tables directly inside a section.
    # The standalone index links into a styled, collapsible review instead.
    pieces = []
    if not worker:
        pieces.append(f"<style>{_REVIEW_STYLE}</style><div class='p1review' id='paper-calibration'>")
    if embedded:
        heading = "Paper 1 calibration · " + " · ".join(escape(t.title) for t in sections[:2])
        pieces.append(f"<h2>{heading}</h2>" if worker else f"<details><summary>{heading}</summary>")
    for table in sections:
        title = escape(table.title)
        pieces.append(f"<details><summary>{title}</summary>" if table.fold else f"<h2>{title}</h2>")
        pieces.append(f"<p>{escape(table.note)}</p>")
        if table.rows:
            # Only the first two columns wrap in a downloaded page.
            columns = range(len(table.headers))
            if worker and tuple(table.headers) == ("Status", "Screen", "Finding"):
                columns = (1, 2, 0)
            sheet = "" if worker else "<div class='sheet'>"
            pieces.append(sheet + "<table><thead><tr>" +
                          "".join(f"<th>{escape(table.headers[i])}</th>" for i in columns) + "</tr></thead><tbody>")
            for row in table.rows:
                style = row[0].lower() if row[0] in _REVIEW_STATUSES else ""
                start = "<tr>" if worker else f"<tr class='{style}'>"
                pieces.append(start + "".join(f"<td>{escape(str(row[i]))}</td>" for i in columns) + "</tr>")
            pieces.append("</tbody></table>" if worker else "</tbody></table></div>")
        else:
            pieces.append("<p>None.</p>")
        if table.fold:
            pieces.append("</details>")
    method_tag = "<p>" if worker else "<p class='method'>"
    pieces.append(f"{method_tag}{escape(method)}</p>")
    if not worker:
        if embedded:
            pieces.append("</details>")
        pieces.append("</div>")
    return "\n".join(pieces)


def make_figure_1_calibration_headline_metrics(
    agg: dict, out_dir: Path, *, require_simulation: bool = False, runs=None, worker=False,
) -> str | None:
    """
    Figure 1: 4-panel grouped bar chart for headline calibration metrics
    """
    title = "Figure 1. Headline health and antibiotic-use estimates"
    stem = _report_stem("make_figure_1_calibration_headline_metrics")
    hm = _paper_table(agg, "headline_metrics")
    exposure = agg.get("antibiotic_use")
    n  = agg.get("n_runs", 1)
    sim_col    = next((c for c in hm.columns if "simulation" in c.lower()), None)
    if require_simulation and not _has_simulation_column(hm, sim_col):
        return "No usable headline metrics simulation rows in this report."
    tgt_col    = next((c for c in hm.columns
                       if "target" in c.lower() or "observed estimate" in c.lower()
                       or "observed data" in c.lower()), None)
    wanted = [
        "infection deaths",
        "people on antibiotics",
        "incidence of bacterial infection",
        "incident cases of sepsis",
    ]
    if sim_col is not None or tgt_col is not None:
        metric_col = hm.columns[0]
        hm["_metric_order"] = hm[metric_col].astype(str).str.lower().apply(
            lambda s: next((i for i, needle in enumerate(wanted) if needle in s), np.nan)
        )
        hm = hm.dropna(subset=["_metric_order"]).sort_values("_metric_order").drop(columns=["_metric_order"])
    if (sim_col is None and tgt_col is None) or hm.empty:
        _save_figure(
            None, out_dir, stem, title,
            "The calibration snapshots do not report simulated headline metrics.", [],
            status="unavailable",
        )
        return

    def _short(raw: str) -> str:
        lo = re.sub(r'\s*\(\d+\)\s*$', '', str(raw).strip()).lower()
        if 'infection deaths'    in lo: return 'Infection\ndeaths (M/yr)'
        if 'antibiotics'         in lo: return 'People on\nantibiotics (M)'
        if 'incidence'           in lo: return 'Acquisition days\nper 100 person-years'
        if 'sepsis'              in lo: return 'Sepsis\nepisodes (M/yr)'
        return re.sub(r'\s*\(\d+\)\s*$', '', str(raw).strip())

    hm[metric_col] = hm[metric_col].apply(_short)
    fig, axes = plt.subplots(1, len(hm), figsize=(3.8 * len(hm), 4.5), squeeze=False)

    has_values = False
    has_simulation = False
    topics = set()
    if exposure:
        topics.add("Antibiotic exposure")
    if agg.get("hospital_use"):
        topics.update(("Hospital utilisation", "Inpatient antimicrobial use"))
    acquisition_days = False
    historical_incidence = False
    daily_users = False
    show_sepsis_note = False
    for ax, (_, row) in zip(axes[0], hm.iterrows()):
        simulation = row.get(sim_col)
        sim_p = _paper_interval(simulation)
        count = simulation.n if isinstance(simulation, RunSummary) else np.nan
        ax.set_title(_paper_run_label(row[metric_col], count if sim_p else 0, n), fontsize=9.5, pad=5)
        tgt_p = _paper_interval(row.get(tgt_col)) if tgt_col else None
        if tgt_p is None and tgt_col:
            tgt_first = _first_numeric_value(row.get(tgt_col))
            if tgt_first is not None and np.isfinite(tgt_first):
                tgt_p = (tgt_first, tgt_first, tgt_first)

        reference = None
        # Supplying ranges disables the revised estimates but can leave
        # historical points in the snapshot visible on the chart.
        if "deaths" in row[metric_col] and tgt_p and tgt_p[0] == 7.7:
            topics.add("Headline mortality")
        if paper_estimates_enabled(agg) and tgt_p:
            if "deaths" in row[metric_col]:
                reference = hospital_use.Reference(7.7, 5.7, 10.2)
            if "Acquisition days" in row[metric_col]:
                topics.add("Incidence scale")
                estimate = HEADLINE["annual_infection_incidence_percent"]
                reference = hospital_use.Reference(estimate.point, estimate.low, estimate.high)
                tgt_p = reference
        if ("Sepsis" in row[metric_col] and tgt_p
                and tgt_p[0] == hospital_use.SEPSIS_MILLIONS.point):
            reference = hospital_use.SEPSIS_MILLIONS
            show_sepsis_note = True
            topics.update(("Clinical definitions", "Incidence and sepsis"))
        if "Acquisition days" in row[metric_col] and (sim_p or tgt_p):
            acquisition_days = True
            if tgt_p and tgt_p[0] == 20:
                historical_incidence = True
                topics.add("Incidence and sepsis")
        if "antibiotics" in row[metric_col]:
            if exposure:
                lo, hi = antibiotic_use.DAILY_MILLIONS
                reference = hospital_use.Reference((lo + hi) / 2, lo, hi)
                tgt_p = reference
            if exposure or (tgt_p and tgt_p[0] == 100):
                topics.add("Users and drug volume")
            if sim_p or tgt_p:
                daily_users = True
        vals, labels, colors = [], [], []
        if sim_p:
            has_simulation = True
            vals.append(sim_p[0]); colors.append(_PAPER_SIM_COLOUR)
            labels.append("Simulation\nmedian" if n > 1 else "Simulation")
        if tgt_p:
            vals.append(tgt_p[0])
            labels.append("Illustrative\nmidpoint" if exposure and "antibiotics" in row[metric_col]
                          else "Review-informed\nestimate")
            colors.append(_PAPER_TARGET_COLOUR)
        if not np.isfinite(vals).any():
            ax.text(0.5, 0.5, "Not available", ha="center", va="center",
                    transform=ax.transAxes, fontsize=9, color="#555")
            ax.set_axis_off()
            continue

        has_values = True
        x = np.arange(len(vals))
        ax.bar(x, vals, color=colors, width=0.55, edgecolor="none", alpha=0.85)
        if reference:
            point, lower, upper = reference
            ax.errorbar(x[-1], point, yerr=[[point - lower], [upper - point]],
                        fmt="none", color="#23282b", capsize=5, lw=1.5)
        if sim_p:
            err_lo, err_hi = max(0, sim_p[0] - sim_p[1]), max(0, sim_p[2] - sim_p[0])
            if err_lo + err_hi > 0:
                ax.errorbar([0], [sim_p[0]], yerr=[[err_lo], [err_hi]],
                            fmt="none", color=_PAPER_SIM_ERROR_COLOUR, capsize=5, linewidth=1.5)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=9)
        # Each value sits above its bar and range, inside the panel, and reads 0 only for zero.
        for i, v in enumerate(vals):
            top = max(v, sim_p[2]) if sim_p and i == 0 else v
            display = f"{v:.1f}" if abs(v) >= 0.05 else _paper_small_value(v)
            if reference and i == len(vals) - 1:
                top = reference.upper
                display = reference.label()
            ax.annotate(
                display, (i, top),
                xytext=(0, 3), textcoords="offset points", ha="center", va="bottom",
                fontsize=9, zorder=5, annotation_clip=False,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.75, "pad": 0.3},
            )
        ax.margins(y=0.1)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", linewidth=0.4, alpha=0.5)
        ax.set_ylabel("Value", fontsize=8)

    fig.tight_layout()
    assessment = ""
    if paper_estimates_enabled(agg) and runs and len(runs) == 1:
        saved = runs[0].get("paper_review")
        if saved:
            if any(tuple(table.headers) == ("Status", "Screen", "Finding") for table in saved[0]):
                topics.add("Clinical review thresholds")
            assessment = _review_html(*saved, embedded=True, worker=worker)
        else:
            anchor = "" if worker else " id='paper-calibration'"
            assessment = (f"<p class='note'{anchor}>This snapshot has no embedded "
                          "Paper 1 review tables. The standalone review can score earlier runs.</p>")
    notes = []
    if show_sepsis_note:
        notes.append(
            "The grey sepsis bar represents a provisional modelling assumption of 70 million "
            "bacterial sepsis episodes per year. The whisker shows the plausible range of 50–100 million. "
            "The GBD 2021 study that informed this assumption covers all causes of sepsis. "
            "Overlapping infections count once per person. A recurrence requires two consecutive "
            "clear days to count as a new episode."
        )
    if daily_users:
        notes.append("Antibiotic users are a daily average in millions of people.")
    if agg.get("meta", {}).get("summary_reference_set") == "amr.v3.summary.v2":
        if daily_users and exposure:
            notes.append(
                "Each person counts once per day across all indications. The grey bar at 135 million "
                "marks the midpoint of the illustrative 100–170 million range for dosing and concurrent use. "
                "This comparison is a provisional measure of exposure. "
                "Klein et al. (2024) estimated sales of 17 DDD per 1,000 inhabitants per day in 2023. "
                "This is a volume measure. See the exposure table for a comparison excluding rifampicin."
            )
        if historical_incidence:
            notes.append("The historical comparison of 20 acquisition days per 100 person-years "
                         "is derived from organism estimates.")
        if "Headline mortality" in topics and (acquisition_days or show_sepsis_note):
            topics.add("Review evidence")
        if acquisition_days:
            notes.append("Acquisition incidence counts a person once on each day with one or more new "
                         "infections. Figure 13 counts each episode by organism, including same-day acquisitions.")
        notes.extend(text for topic, text in _HEADLINE_TARGET_SOURCE_NOTES.items() if topic in topics)
    else:
        notes.append("The input snapshots do not identify a verified reference set.")
    _save_figure(
        fig, out_dir, stem, title,
        f"Values cover {_paper_window(agg)}. {_paper_run_note(n, has_simulation)}"
        if has_values else "The requested headline metrics contain no numeric observations.",
        notes, agg=agg, headline_topics=topics,
        extra_html=(_paper_caption(title) if has_values else "") + assessment + _hospital_comparisons_html(agg)
        + (_use_summary_html(exposure) if exposure else ""),
        status=None if has_simulation else ("partial" if has_values else "no-values"),
    )


# ---------------------------------------------------------------------------
# Figure 3 — Drug class share
# ---------------------------------------------------------------------------

def make_figure_3_calibration_drug_class_share(
    agg: dict, out_dir: Path, *, require_simulation: bool = False,
) -> str | None:
    """
    Figure 3: paired horizontal bars of drug-class share.
    """
    stem = _report_stem("make_figure_3_calibration_drug_class_share")
    dc = _clean_df(_paper_table(agg, "drug_class_share"))
    n  = agg.get("n_runs", 1)
    sim_col   = next((c for c in dc.columns
                      if "share" in c.lower() and "%" in c
                      and "observed estimate" not in c.lower()
                      and "target" not in c.lower()), None)
    if require_simulation and not _has_simulation_column(dc, sim_col):
        return "No usable drug class share simulation rows in this report."
    tgt_col   = next((c for c in dc.columns
                      if ("target" in c.lower() or "observed estimate" in c.lower()) and "%" in c), None)
    year = re.search(r"\b20\d{2}\b", sim_col or "")
    exposure = agg.get("antibiotic_use")
    title = "Figure 3. Antibiotic use by drug class" + (
        ", 2022–2025" if exposure else (f", {year.group()}" if year else "")
    )
    if dc.empty or (sim_col is None and tgt_col is None):
        _save_figure(
            None, out_dir, stem, title,
            "The calibration snapshots do not report simulated drug class shares.", [],
            status="unavailable",
        )
        return

    class_col = dc.columns[0]
    plot_df = _paper_comparison(dc, sim_col, tgt_col)
    if plot_df.empty:
        _save_figure(
            None, out_dir, stem, title,
            "No numeric drug class shares are available.", [], status="no-values",
        )
        return
    if exposure:
        plot_df = _display_ranges(plot_df, class_col, agg, "drug_class_share")
    sort_col = "_tgt_med" if tgt_col and not exposure else "_sim_med"
    plot_df = plot_df.sort_values(sort_col, ascending=True, na_position="first").reset_index(drop=True)
    # Drop ATC codes from the labels but keep qualifiers such as (5G).
    labels = [re.sub(r"\s*\(J[0-9A-Z]+\)\s*$", "", str(value)) for value in plot_df[class_col]]
    if exposure:
        has_ranges = "_tgt_lo" in plot_df and plot_df["_tgt_lo"].notna().any()
        revised = has_ranges and paper_estimates_enabled(agg)
        fig = _paper_paired_bars(
            plot_df, labels, "Share of all antibiotic drug-days (%)", n,
            bar_height=.36, label_style="normal", shade_labels=_CLASS_SHADES, label_simulation=True,
        )
        notes = [
            "The plot includes all indications, including H. pylori and TB. "
            + ("The revised rifamycin estimate allows for TB treatment. We rescale the remaining "
               "shares proportionally so the 28 estimates still sum to 100%."
               if revised else "Check the rifamycin reference for coverage of TB treatment."),
            ("The class shares contribute to the Paper 1 score. " if revised else
             "These comparisons are unscored. ") + _PAPER_SHORT_BAR_NOTE,
            *_consumption_notes(exposure),
        ]
        if has_ranges:
            notes.append("Grey whiskers show the supplied ranges for matching drug classes."
                         if agg.get("custom_target_ranges") else
                         "Grey bars show review-informed estimates. Grey whiskers show plausible ranges based on judgement.")
        _save_figure(
            fig, out_dir, stem, title,
            "The model counts one drug-day for each antibiotic taken on each day. "
            + _paper_run_note(n, True),
            notes, agg=agg, revised_estimates=revised,
            extra_html=_paper_caption(title) + _use_summary_html(exposure),
        )
        return
    fig = _paper_paired_bars(
        plot_df, labels, "Share of active antibiotic drug exposure (%)", n,
        bar_height=0.36, label_style="normal",
    )
    footnotes = [
        "The review-informed estimates for global class shares are highly uncertain.",
        "Labels omit the ATC codes used in the snapshots.",
    ]
    if year:
        footnotes.insert(
            0,
            f"Shares are the snapshot values for {year.group()}. The current reference set uses "
            "that year alone, unlike the four-year window in Figures 1, 4 and 5.",
        )
    if tgt_col:
        footnotes.append(_PAPER_POINT_TARGET_NOTE)
    has_simulation = plot_df["_sim_med"].notna().any()
    _save_figure(
        fig, out_dir, stem, title,
        "Each share divides a class's active drug-days by all modelled drug-days, including "
        "treatment for H. pylori and TB. The historical rifamycin estimate predates this change "
        "and is excluded from scoring pending review. "
        + f"{_paper_run_note(n, has_simulation)} {_PAPER_SHORT_BAR_NOTE}",
        footnotes + _DRUG_CLASS_TARGET_SOURCE_NOTES,
        agg=agg,
        status=None if has_simulation else "partial",
        extra_html=_paper_caption(title),
    )


# ---------------------------------------------------------------------------
# Figure 4 — Infection deaths per organism
# ---------------------------------------------------------------------------

def make_figure_4_calibration_infection_deaths(
    agg: dict, out_dir: Path, *, require_simulation: bool = False,
) -> str | None:
    """
    Figure 4: horizontal bar chart of infection deaths per bacterium,
    simulation vs. target/observed estimate.
    """
    title = "Figure 4. Deaths associated with active infections by bacterium"
    stem = _report_stem("make_figure_4_calibration_infection_deaths")
    bm = _paper_table(agg, "bacteria_mortality")
    n  = agg.get("n_runs", 1)
    tgt_col  = next((c for c in bm.columns
                     if "target" in c.lower() and "death" in c.lower()), None)
    sim_col  = next((c for c in bm.columns
                     if "simulation" in c.lower() and "death" in c.lower()), None)
    if require_simulation and not _has_simulation_column(bm, sim_col):
        return "No usable bacteria mortality simulation rows in this report."
    if not bm.empty:
        bact_col = bm.columns[0]
        bm = bm[
            ~bm[bact_col].apply(
                lambda value: _bacteria_slug_for_filter(value) in _INFECTION_DEATH_EXCLUDED_BACTERIA_SLUGS
            )
        ].copy()
    if bm.empty or (sim_col is None and tgt_col is None):
        _save_figure(
            None, out_dir, stem, title,
            "The calibration snapshots do not report simulated infection deaths for the included bacteria.",
            [], status="unavailable",
        )
        return
    bm = _paper_comparison(bm, sim_col, tgt_col)
    if bm.empty:
        _save_figure(
            None, out_dir, stem, title,
            "No numeric simulated deaths or reference estimates are available for the included bacteria.",
            [], status="unavailable",
        )
        return
    bm = _display_ranges(bm, bact_col, agg, "infection_deaths")
    sort_key = "_tgt_med" if bm["_tgt_med"].notna().any() else "_sim_med"
    bm = bm.sort_values(sort_key, ascending=True, na_position="first")
    fig = _paper_paired_bars(
        bm, [_paper_bacterium_label(value) for value in bm[bact_col]], "Deaths (millions per year)", n,
        shade_labels=_DEATH_SHADES,
    )
    has_simulation = bm["_sim_med"].notna().any()
    ranged = set()
    if "_tgt_lo" in bm:
        ranged = set(bm.loc[bm["_tgt_lo"].notna(), bact_col].map(normalize_target_key))
    revised = paper_estimates_enabled(agg) and bool(ranged.intersection(DEATHS))
    notes = [
        "Deaths are scaled to the global population using the run-specific population scale factor "
        "and annualised to yearly equivalents.",
        "H. pylori and MDR-TB are excluded. Other bacteria appear if either value is available. "
        "Rows are ordered by reference estimate where available, otherwise by simulation.",
        "The simulation counts deaths from sepsis, other infection or drug toxicity against each "
        "active bacterium. Rows overlap. An STI may be present when another infection causes death. "
        "The STI summary also includes background deaths and reports the cause separately.",
    ]
    if revised:
        notes.extend([
            "The comparisons use GBD 2023 where the organism and outcome can be aligned. Other rows retain "
            "earlier estimates or use proxies. The standalone reference register explains each revision.",
            "For published estimates (dark grey), whiskers show published uncertainty intervals. "
            "For derived estimates (medium grey) and provisional modelling assumptions (light grey), "
            "they show review-informed plausible ranges. Some source categories cover more organisms "
            "than the modelled group. The Paper 1 score uses these ranges for eligible comparisons.",
        ])
        if "invasive non-typhoidal salmonella spp." in ranged:
            notes.append("The invasive non-typhoidal Salmonella estimate uses deaths due to invasive "
                         "disease with a wider range for comparison with associated deaths.")
        if "streptococcus pyogenes" in ranged:
            notes.append("The group A streptococcal comparison aims to exclude chronic rheumatic consequences.")
    elif ranged:
        origin = "supplied ranges" if agg.get("custom_target_ranges") else "the model’s reference ranges"
        notes.append(f"Grey bars show estimates from the calibration snapshot. Whiskers show {origin} "
                     "for matching rows. The standalone register distinguishes published uncertainty "
                     "intervals from plausible ranges based on judgement.")
        if "invasive non-typhoidal salmonella spp." in ranged:
            notes.append("The historical non-typhoidal Salmonella mortality estimate includes non-invasive "
                         "disease. Check the scope of the comparison with invasive infections.")
    elif bm["_tgt_med"].notna().any():
        notes.append(_PAPER_POINT_TARGET_NOTE)
    _save_figure(
        fig, out_dir, stem, title,
        f"Values cover {_paper_window(agg)}. {_paper_run_note(n, has_simulation)} {_PAPER_SHORT_BAR_NOTE}",
        notes, agg=agg, revised_estimates=revised,
        status=None if has_simulation else "partial",
        extra_html=_paper_caption(title),
    )


# ---------------------------------------------------------------------------
# Figure 5 — Carriage prevalence per organism
# ---------------------------------------------------------------------------

_CARRIAGE_SHADES = {
    "#737373": "Review-informed estimate",
    "#c5c5c5": "Provisional modelling assumption",
}


def _carriage_comparison(bi, name, ranges):
    """Bind only a matching snapshot's all-age ranges to its central values."""
    values = bi[name].map(carriage.key)
    bounds = values.map(ranges)
    med = bounds.map(lambda r: r[0] if isinstance(r, list) else np.nan)
    if not np.allclose(bi["_tgt_med"].to_numpy(float), med.to_numpy(float),
                       rtol=0, atol=.000051, equal_nan=True):
        raise ValueError("Figure 5 targets differ from the carriage register")
    bi["_tgt_med"] = med
    bi["_tgt_lo"] = bounds.map(lambda r: r[1] if isinstance(r, list) else np.nan)
    bi["_tgt_hi"] = bounds.map(lambda r: r[2] if isinstance(r, list) else np.nan)
    dark, light = _CARRIAGE_SHADES
    bi["_shade"] = np.where(values.isin(carriage.BETTER_SUPPORTED), dark, light)
    return bi


def _carriage_table(bi, name):
    """Small carriage percentages can be hard to distinguish at the full scale."""
    def percent(value):
        return f"{value:.4f}".rstrip("0").rstrip(".") if np.isfinite(value) else "—"

    table = pd.DataFrame({
        "Bacterium": bi[name].map(_paper_bacterium_label).map(escape),
        "Simulation (%)": bi["_sim_med"].map(percent),
        "Review-informed estimate (%)": bi["_tgt_med"].map(percent),
        "Plausible range (%)": [
            f"{percent(lo)}–{percent(hi)}" if np.isfinite(lo) else "Descriptive only"
            for lo, hi in zip(bi["_tgt_lo"], bi["_tgt_hi"])
        ],
        "Runs": bi["_sim_n"].fillna(0).astype(int),
    })
    return "<h2>Population carriage by organism</h2>" + _html_table(table.iloc[::-1])


def make_figure_5_calibration_carriage_prevalence(
    agg: dict, out_dir: Path, *, require_simulation: bool = False,
) -> str | None:
    """
    Figure 5: horizontal bar chart of asymptomatic carriage prevalence by bacterium,
    simulation vs. target/observed estimate where available.
    """
    title = "Figure 5. Carriage prevalence by bacterium"
    stem = _report_stem("make_figure_5_calibration_carriage_prevalence")
    bi = _clean_df(_paper_table(agg, "bacteria_infections"))
    n = agg.get("n_runs", 1)
    sim_col = next(
        (c for c in bi.columns if "carriage" in c.lower() and "simulation" in c.lower() and "%" in c),
        None,
    )
    if require_simulation and not _has_simulation_column(bi, sim_col):
        return "No usable bacteria infections simulation rows in this report."
    tgt_col = next(
        (
            c for c in bi.columns
            if "carriage" in c.lower()
            and ("observed estimate" in c.lower() or "target" in c.lower())
            and "%" in c
        ),
        None,
    )
    if bi.empty or (sim_col is None and tgt_col is None):
        _save_figure(
            None, out_dir, stem, title,
            "The calibration snapshots do not report simulated carriage prevalence.", [],
            status="unavailable",
        )
        return

    bact_col = bi.columns[0]
    # Keep the standalone paper reader usable without the simulation package.
    established_stis = {"neisseria_gonorrhoeae", "mycoplasma_genitalium",
                        "treponema_pallidum", "chlamydia_trachomatis"}
    bi = bi.loc[~bi[bact_col].map(_bacteria_slug_for_filter).isin(established_stis)]
    bi = _paper_comparison(bi, sim_col, tgt_col)
    if bi.empty:
        _save_figure(
            None, out_dir, stem, title,
            "No numeric simulated or target carriage values are available.", [], status="no-values",
        )
        return

    sort_col = "_tgt_med" if bi["_tgt_med"].notna().any() else "_sim_med"
    bi = bi.sort_values(sort_col, ascending=True, na_position="first").reset_index(drop=True)
    ranges = agg.get("carriage_ranges")
    if ranges:
        bi = _carriage_comparison(bi, bact_col, ranges)
    fig = _paper_paired_bars(
        bi, [_paper_bacterium_label(value) for value in bi[bact_col]],
        "Carriage prevalence (% of world population)", n,
    )
    has_simulation = bi["_sim_med"].notna().any()
    notes = [
        "Burgundy bars show days of carriage divided by all living person-days. A person may "
        "carry several species and may have a concurrent infection. Do not sum the bars.",
        "Grey whiskers show review-informed plausible ranges for the global all-age population. "
        "These ranges reflect judgement. Lighter bars denote provisional assumptions with limited direct evidence. "
        "Legionella pneumophila is descriptive only.",
        "Published estimates differ by age, health, care setting, region, vaccination, time, "
        "body site, specimen collection, detection method and species definition. A single survey "
        "may measure transient carriage. Relative abundance and post-infection persistence do "
        "not directly measure population prevalence.",
    ] if ranges else [
        "A reference estimate of zero is labelled 0.",
        *([_PAPER_POINT_TARGET_NOTE] if tgt_col else []),
        *_CARRIAGE_TARGET_SOURCE_NOTES,
    ]
    _save_figure(
        fig, out_dir, stem, title,
        f"STI prevalence is reported separately in the calibration snapshot. Values cover {_paper_window(agg)}. {_paper_run_note(n, has_simulation)} {_PAPER_SHORT_BAR_NOTE}",
        notes, agg=agg,
        status=None if has_simulation else "partial",
        extra_html=_paper_caption(title) + (_carriage_table(bi, bact_col) if ranges else ""),
    )


_REGION_LABELS = {
    "africa": "Africa",
    "asia": "Asia",
    "europe": "Europe",
    "north_america": "North America",
    "oceania": "Oceania",
    "south_america": "South America",
}
_F7_CAUSES = ("deaths_sepsis", "deaths_infection_non_sepsis")
_F7_MEASURES = [f"{cause}_model_scope" for cause in _F7_CAUSES] + [
    f"{region}_{field}" for region in _REGION_LABELS for field in ("population", *_F7_CAUSES)
]
_F7_REQUIRED_COLUMNS = [
    "simulation_summary_schema_version", "run_id", "time_step", "policy_option",
    "regional_resistance_collected", *_F7_MEASURES,
]


def _figure_7_rows_from_simulation_csv(
    csv_path: Path, *, problems: list[str] | None = None,
) -> list[dict[str, object]]:
    """Figure 8 uses daily regional deaths and population in the same baseline window."""
    def report(reason: str) -> None:
        if problems is not None:
            problems.append(f"{csv_path.name}: {reason}.")

    header = _simulation_csv_columns(csv_path)
    if not header or not set(_F7_REQUIRED_COLUMNS).issubset(header):
        report("missing required schema-18 regional observations or run metadata")
        return []
    if any(f"{name}.1" in header for name in _F7_REQUIRED_COLUMNS):
        report("duplicate regional input columns")
        return []
    try:
        df = _read_csv_text(csv_path, _F7_REQUIRED_COLUMNS)
    except (OSError, ValueError):
        report("cannot read required regional observations")
        return []

    # Use the integer day. The displayed elapsed years round daily steps to
    # 0.002 or 0.003, so their median difference overstates person-years.
    baseline = df.loc[df["policy_option"].str.strip().str.fullmatch(r"0+(\.0+)?", na=False)]
    if baseline.empty or not baseline["time_step"].str.fullmatch(r"[0-9]{1,10}", na=False).all():
        report("missing baseline observations or invalid model days")
        return []
    first = (2022 - _F1_SIM_EPOCH_YEAR) * 365
    stop = (2026 - _F1_SIM_EPOCH_YEAR) * 365
    days = baseline["time_step"].astype("int64")
    selected = days.ge(first) & days.lt(stop)
    if sorted(days[selected]) != list(range(first, stop)):
        report("expected one baseline observation on each day of 2022–2025")
        return []
    window = baseline.loc[selected]
    ids = window["run_id"]
    if (ids.nunique() != 1 or not ids.str.fullmatch(r"[0-9]{1,7}", na=False).all()
            or not 1 <= int(ids.iloc[0]) <= 1_000_000):
        report("expected one valid baseline run ID")
        return []
    if not window["simulation_summary_schema_version"].eq("18").all():
        report("schema 18 is required throughout the baseline window")
        return []
    if not window["regional_resistance_collected"].eq("1").all():
        report("regional observations were not collected throughout the baseline window")
        return []

    counts: dict[str, list[int]] = {}
    for name in _F7_MEASURES:
        if not window[name].str.fullmatch(r"[0-9]{1,20}", na=False).all():
            report(f"missing or invalid count in {name}")
            return []
        counts[name] = [int(value) for value in window[name]]
        if max(counts[name]) >= 2**64:
            report(f"out-of-range count in {name}")
            return []
    for cause in _F7_CAUSES:
        regional = [counts[f"{region}_{cause}"] for region in _REGION_LABELS]
        if [sum(day) for day in zip(*regional)] != counts[f"{cause}_model_scope"]:
            report(f"regional {cause} do not reconcile with the daily headline counts")
            return []

    rows = []
    for region, label in _REGION_LABELS.items():
        person_days = sum(counts[f"{region}_population"])
        if not person_days:
            report(f"{label} has no person-time in the baseline window")
            continue
        deaths = sum(sum(counts[f"{region}_{cause}"]) for cause in _F7_CAUSES)
        rows.append({
            "source": csv_path.name,
            "run": ids.iloc[0],
            "region": region,
            "region_label": label,
            "rate": 100_000 * 365 * deaths / person_days,
            "infection_deaths": deaths,
            "person_years": person_days / 365,
        })
    return rows


def make_figure_7_infection_death_rate_by_region(csv_paths: list[Path], out_dir: Path, agg: dict | None = None) -> None:
    """
    Figure 8: all-age regional infection death rates from simulation_summary CSVs.
    """
    rows: list[dict[str, object]] = []
    problems: list[str] = []
    n_runs = 0
    for csv_path in csv_paths:
        run_rows = _figure_7_rows_from_simulation_csv(csv_path, problems=problems)
        if run_rows:
            rows.extend(run_rows)
            n_runs += 1
    if agg and len(csv_paths) < agg.get("n_runs", 0):
        problems.append("Some snapshots have no matching simulation CSV.")
    notes = [escape(problem) for problem in problems]

    title = "Figure 8. Infection death rate by region, 2022-2025"
    stem = _report_stem("make_figure_7_infection_death_rate_by_region")

    if not rows:
        fig, ax = plt.subplots(figsize=(9, 4.8))
        ax.text(
            0.5,
            0.5,
            "Figure 8. Infection death rate by region\n\n"
            "No usable regional rates.\n"
            "A complete baseline window, consistent regional infection deaths\n"
            "and positive person-time are required.",
            ha="center",
            va="center",
            transform=ax.transAxes,
            fontsize=10.5,
            color="#555",
            bbox=dict(boxstyle="round,pad=0.6", fc="#f5f5f5", ec="#bbb"),
        )
        ax.set_axis_off()
        fig.tight_layout()
        _save_figure(
            fig,
            out_dir,
            stem,
            title,
            "No usable regional infection death rates for 2022–2025.",
            notes,
            status="unavailable",
        )
        return

    rate_df = pd.DataFrame(rows)
    summary = (
        rate_df.groupby(["region", "region_label"], as_index=False)["rate"]
        .agg(
            median="median",
            p5=lambda s: float(np.percentile(s, 5)),
            p95=lambda s: float(np.percentile(s, 95)),
        )
    )
    summary = summary.sort_values("median", ascending=True).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(8.5, max(3.5, 0.55 * len(summary))))
    y = np.arange(len(summary))
    err_lo = np.clip(summary["median"].to_numpy(float) - summary["p5"].to_numpy(float), 0, None)
    err_hi = np.clip(summary["p95"].to_numpy(float) - summary["median"].to_numpy(float), 0, None)
    ax.barh(
        y,
        summary["median"].to_numpy(float),
        0.55,
        color=_PAPER_SIM_COLOUR,
        alpha=0.88,
        xerr=[err_lo, err_hi] if n_runs > 1 else None,
        error_kw={**_PAPER_ERROR_STYLE, "capsize": 3},
    )
    ax.set_yticks(y)
    ax.set_yticklabels(summary["region_label"], fontsize=9)
    ax.set_xlabel("Infection deaths per 100,000 person-years", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", linewidth=0.4, alpha=0.5)
    _paper_mark_partial(fig, title, problems)
    fig.tight_layout()

    _save_figure(
        fig,
        out_dir,
        stem,
        title,
        ("Bars show median all-age rates for baseline policy 0 in 2022–2025. "
         "Whiskers show the 5th–95th percentiles across runs." if n_runs > 1 else
         "Bars show all-age infection death rates for baseline policy 0 in 2022–2025."),
        [
            "Regional sepsis and non-sepsis infection deaths reconcile separately with the daily headline counts.",
            "Each rate uses 100,000 times regional infection deaths divided by person-years. "
            "Person-years equal the sum of daily regional living populations divided by 365.",
            *notes,
        ],
        agg=agg if not problems else None,
        extra_html=_paper_caption(title),
        status="partial" if problems else None,
    )


_F8_OLD_CONTEXT_COLUMNS: list[tuple[str, str]] = [
    ("Empiric", "currently_taking_drug_count_empiric"),
    ("Targeted", "currently_taking_drug_count_targeted"),
    ("Prophylaxis", "currently_taking_drug_count_prophylaxis"),
    ("Other", "currently_taking_drug_count_other"),
]

_F8_DETAILED_CONTEXT_COLUMNS: list[tuple[str, str]] = [
    ("Empiric", "currently_taking_drug_count_empiric"),
    ("Targeted", "currently_taking_drug_count_targeted"),
    ("Prophylaxis", "currently_taking_drug_count_prophylaxis"),
    (
        "Other: active asymptomatic infection",
        "currently_taking_drug_count_other_active_asymptomatic_modelled_bacterial_infection",
    ),
    (
        "Other: no active infection",
        "currently_taking_drug_count_other_no_active_modelled_infection",
    ),
    ("External treatment only", "external_only_users"),
    ("Unknown / legacy", "currently_taking_drug_count_other_unknown_or_legacy"),
]

_F8_CONTEXT_COLOURS: dict[str, str] = {
    "Empiric": "#F4E2E7",
    "Targeted": "#E5B7C4",
    "Prophylaxis": "#D2849A",
    "Other": "#76183B",
    "Other: active asymptomatic infection": "#B64D6E",
    "Other: no active infection": "#76183B",
    "External treatment only": "#406E82",
    "Unknown / legacy": "#300713",
}

_F8_TITLE = "Figure 9. Antibiotic use by treatment context, 2022–2025"
_F8_STEM = _report_stem("make_figure_8_antibiotic_use_by_context")


def _figure_8_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    _save_figure(None, out_dir, _F8_STEM, _F8_TITLE, message, [], agg=agg, status="unavailable")


def _simulation_year_series(df: pd.DataFrame) -> pd.Series:
    for col in ("simulation_year", "year"):
        if col in df.columns:
            return pd.to_numeric(df[col], errors="coerce")
    if "time_in_years" in df.columns:
        return _F1_SIM_EPOCH_YEAR + pd.to_numeric(df["time_in_years"], errors="coerce")
    if "time_step" in df.columns:
        return _F1_SIM_EPOCH_YEAR + pd.to_numeric(df["time_step"], errors="coerce") / 365.0
    return pd.Series(np.nan, index=df.index)


def _complete_baseline_window(df: pd.DataFrame) -> pd.DataFrame:
    """Select baseline rows for 2022–2025. Each run needs exactly one row for each model day.

    Otherwise a ValueError gives the reason. A gap is never filled from another run, policy
    or period.
    """
    if "policy_option" in df.columns:
        df = df[pd.to_numeric(df["policy_option"], errors="coerce") == 0]
    if "time_step" in df.columns:
        days = pd.to_numeric(df["time_step"], errors="coerce")
    else:
        # Without time_step, years printed to three decimals still identify each day.
        # Whole years do not, so they fail the check below.
        days = ((_simulation_year_series(df) - _F1_SIM_EPOCH_YEAR) * 365).round()
    if not (np.isfinite(days) & (days == np.floor(days))).all():
        raise ValueError("a baseline row has no valid model day")
    selected = days.between(_SF4_DAYS[0], _SF4_DAYS[-1])
    df, days = df[selected], days[selected]
    if df.empty:
        raise ValueError("no baseline rows in 2022–2025")

    if "run_id" not in df.columns:
        runs = [("without an ID", days)]
    elif df["run_id"].isna().any():
        raise ValueError("a baseline row in 2022–2025 has no run ID")
    else:
        runs = days.groupby(df["run_id"])
    for run_id, run_days in runs:
        if sorted(run_days) != list(_SF4_DAYS):
            raise ValueError(
                "expected one baseline observation on each day of 2022–2025; "
                f"run {run_id} has {len(run_days):,} rows for {run_days.nunique():,} "
                f"of {len(_SF4_DAYS):,} days"
            )
    return df


def _figure_8_rows_from_simulation_csv(
    csv_path: Path,
    scale_factor: float | None,
) -> tuple[list[dict[str, object]], str | None, str]:
    old_required = [column for _, column in _F8_OLD_CONTEXT_COLUMNS]
    detailed_required = [column for _, column in _F8_DETAILED_CONTEXT_COLUMNS]
    optional = ["policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step"]
    wanted = set(old_required + detailed_required + optional)
    try:
        df = _read_csv_selected(csv_path, wanted)
    except (FileNotFoundError, ValueError, OSError) as exc:
        return [], f"{csv_path.name}: could not read simulation CSV ({exc}).", "missing"

    has_detailed = all(column in df.columns for column in detailed_required)
    has_old = all(column in df.columns for column in old_required)
    if has_detailed:
        context_columns = _F8_DETAILED_CONTEXT_COLUMNS
        mode = "detailed"
    elif has_old:
        context_columns = _F8_OLD_CONTEXT_COLUMNS
        mode = "old"
    else:
        missing = [column for column in old_required if column not in df.columns]
        return [], f"{csv_path.name}: missing columns {', '.join(missing)}.", "missing"

    if scale_factor is None or not np.isfinite(scale_factor) or scale_factor <= 0.0:
        return [], f"{csv_path.name}: missing population scale factor from calibration summary.", mode

    try:
        df = _complete_baseline_window(df)
    except ValueError as exc:
        return [], f"{csv_path.name}: {exc}.", mode

    grouped = df.groupby("run_id", dropna=False) if "run_id" in df.columns else [(csv_path.stem, df)]
    rows: list[dict[str, object]] = []
    for run_key, run_df in grouped:
        means: dict[str, float] = {}
        unmeasured: list[str] = []
        for label, column in context_columns:
            try:
                means[label] = float(_st1_sum_count_columns(run_df, [column])[0]) / len(run_df)
            except ValueError:
                unmeasured.append(label)
        if unmeasured:
            # Counting a missing context as zero would understate the total and inflate other shares.
            return [], (
                f"{csv_path.name}: no usable values for {', '.join(unmeasured)}. "
                "Every day needs a whole count, with a total below 2^53."
            ), mode
        rows.append({
            "source": csv_path.name,
            "run": str(run_key),
            **{label: value * scale_factor / 1_000_000.0 for label, value in means.items()},
        })
    return rows, None, mode


def make_figure_8_antibiotic_use_by_context(
    csv_runs: list[tuple[Path, float | None]],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    missing_columns_message = (
        "Figure 9 requires simulation_summary CSV columns for antibiotic-use context. "
        "Re-run the Rust simulation after adding currently_taking_drug_count_empiric, "
        "currently_taking_drug_count_targeted, currently_taking_drug_count_prophylaxis, "
        "and currently_taking_drug_count_other."
    )

    if not csv_runs:
        _figure_8_placeholder(
            out_dir,
            agg,
            "Figure 9 requires matching simulation_summary_*.csv files with antibiotic-use context columns.",
        )
        return

    detailed_rows: list[dict[str, object]] = []
    old_rows: list[dict[str, object]] = []
    problems = _paper_unmatched_snapshots(agg, len(csv_runs))
    for csv_path, scale_factor in csv_runs:
        run_rows, problem, mode = _figure_8_rows_from_simulation_csv(csv_path, scale_factor)
        (detailed_rows if mode == "detailed" else old_rows).extend(run_rows)
        if problem:
            problems.append(problem)

    mode_note = ""
    rows, context_columns = detailed_rows, _F8_DETAILED_CONTEXT_COLUMNS
    if detailed_rows:
        problems.extend(
            f"{row['source']}: excluded because its Other category is not split." for row in old_rows
        )
    elif old_rows:
        rows, context_columns = old_rows, _F8_OLD_CONTEXT_COLUMNS
        mode_note = (
            "This run predates the detailed Other split; rerun the Rust simulation to split "
            "Other into no-active-infection, active-asymptomatic-infection, and unknown/legacy "
            "components."
        )

    if not rows:
        requirement = missing_columns_message + " " if any("missing columns" in p for p in problems) else ""
        _figure_8_placeholder(out_dir, agg, requirement + escape(" ".join(problems)))
        return

    df = pd.DataFrame(rows)
    n_runs = len(df)
    labels = [label for label, _ in context_columns]
    medians = df[labels].median()
    total = float(medians.sum())

    fig, ax = plt.subplots(figsize=(9.5, 3.8))
    left = 0.0
    for label, value in medians.items():
        if label == "Unknown / legacy" and value <= 0.0:
            continue
        colour = _F8_CONTEXT_COLOURS[label]
        share = value / total if total > 0.0 else 0.0
        # The key prints every share, including slices too small for text.
        key = f"{label} ({100.0 * share:.1f}%)" if total > 0.0 else label
        ax.barh([0], [value], left=left, height=0.46, color=colour, label=key)
        if share >= 0.08:
            # A name too long for its segment appears only in the legend.
            name = f"{label}\n" if len(label) <= 130.0 * share else ""
            ax.text(
                left + value / 2.0,
                0,
                f"{name}{value:.2f}M\n{100.0 * share:.0f}%",
                ha="center",
                va="center",
                fontsize=8,
                color=_paper_label_colour(colour),
                fontweight="bold",
            )
        left += value

    ax.set_yticks([])
    ax.set_xlabel("People on antibiotics on an average day, 2022–2025 (millions)", fontsize=10)
    ax.set_xlim(0, max(total * 1.08, 0.1))
    if total > 0.0:
        percentage_axis = ax.secondary_xaxis(
            "top",
            functions=(
                lambda value: 100.0 * value / total,
                lambda percentage: total * percentage / 100.0,
            ),
        )
        percentage_axis.set_xticks(np.arange(0, 101, 20))
        percentage_axis.set_xlabel("Percentage of people on antibiotics (%)", fontsize=10)
        percentage_axis.tick_params(axis="x", labelsize=9)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", linewidth=0.4, alpha=0.5)
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.025),
        ncol=3,
        frameon=False,
        fontsize=9,
    )
    _paper_mark_partial(fig, _F8_TITLE, problems)
    fig.subplots_adjust(left=0.03, right=0.99, top=0.82, bottom=0.34)

    low, high = df[labels].quantile(0.05), df[labels].quantile(0.95)
    table_rows = []
    for label, value in medians.items():
        table_row = {
            "Context": label,
            "People on antibiotics (millions)": f"{value:.3f}",
            "% of total": f"{100.0 * value / total:.1f}%" if total > 0.0 else "—",
        }
        if n_runs > 1:
            table_row["5th–95th percentile (millions)"] = f"{low[label]:.3f}–{high[label]:.3f}"
        table_rows.append(table_row)
    summary_table_html = "<h2>Figure 9 Summary</h2>\n" + _html_table(pd.DataFrame(table_rows))

    footnotes = [
        "Values are mean daily people on antibiotics in baseline-policy rows for 2022–2025, "
        "scaled to millions using the population scale factor from the matching "
        "calibration_summary file.",
        f"Segments are medians across {n_runs} runs, taken separately for each context. Their sum "
        "can differ from the median total. Percentages use the sum of the displayed medians."
        if n_runs > 1 else "Segments come from one simulation run.",
    ]
    if mode_note:
        footnotes.append(mode_note)
    footnotes.extend(map(escape, problems))

    _save_figure(
        fig,
        out_dir,
        _F8_STEM,
        _F8_TITLE,
        "Each person counts once. Ordinary prescribing takes priority over concurrent "
        "H. pylori or TB treatment. The external-only group includes people whose only "
        "current antibiotics are for these conditions. Ordinary contexts are prioritised "
        "in the order targeted, empiric, prophylaxis, other active asymptomatic infection, "
        "other without active infection and unknown.",
        footnotes,
        agg=agg if not problems else None,
        extra_html=_paper_caption(_F8_TITLE) + summary_table_html,
        status="partial" if problems else None,
    )


_F11_TITLE = "Figure 10. Underlying sepsis onset context and time to effective therapy, 2022\u20132025"
_F11_STEM = _report_stem("make_figure_11_sepsis_context_effective_therapy")
_F11_REQUIRED_MESSAGE = (
    "Figure 10 requires simulation_summary columns for sepsis-onset context counts and "
    "effective-therapy delay buckets. Re-run the Rust simulation after adding these aggregate "
    "columns to generate this figure."
)
_F11_CONTEXT_COLUMNS = [
    ("Targeted, effective", "sepsis_onset_targeted_effective_count"),
    ("Targeted, not effective", "sepsis_onset_targeted_not_effective_count"),
    ("Empiric, effective", "sepsis_onset_empiric_effective_count"),
    ("Empiric, not effective", "sepsis_onset_empiric_not_effective_count"),
    ("Other / prophylaxis only", "sepsis_onset_other_or_prophylaxis_only_count"),
    ("No antibiotic active", "sepsis_onset_no_antibiotic_count"),
    ("Unknown / legacy", "sepsis_onset_unknown_legacy_count"),
]
_F11_DELAY_EFFECTIVE_COLUMNS = [
    (
        "Effective on or before sepsis onset",
        "sepsis_effective_therapy_on_or_before_onset_count",
    ),
    (
        "Effective later in the same model day",
        "sepsis_effective_therapy_later_same_day_count",
    ),
    ("1 day after onset", "sepsis_effective_therapy_1_day_count"),
    ("2-3 days after onset", "sepsis_effective_therapy_2_3_days_count"),
    ("4+ days after onset", "sepsis_effective_therapy_4plus_days_count"),
]
_F11_NO_EFFECTIVE_COMBINED_COLUMN = (
    "No effective therapy before resolution, death, or censoring",
    "sepsis_no_effective_therapy_before_resolution_death_or_censoring_count",
)
_F11_NO_EFFECTIVE_SPLIT_COLUMNS = [
    (
        "No effective therapy before recovery",
        "sepsis_no_effective_therapy_before_recovery_count",
    ),
    (
        "No effective therapy before death",
        "sepsis_no_effective_therapy_before_death_count",
    ),
    (
        "No effective therapy before censoring/end of episode",
        "sepsis_no_effective_therapy_before_censoring_count",
    ),
]
_F11_NO_EFFECTIVE_UNKNOWN_COLUMN = (
    "No effective therapy outcome unknown",
    "sepsis_no_effective_therapy_unknown_count",
)
_F11_DELAY_UNKNOWN_COLUMN = (
    "Unknown / censored",
    "sepsis_effective_therapy_unknown_or_censored_count",
)
_F11_REQUIRED_DELAY_COLUMNS = (
    _F11_DELAY_EFFECTIVE_COLUMNS
    + [_F11_NO_EFFECTIVE_COMBINED_COLUMN, _F11_DELAY_UNKNOWN_COLUMN]
)
_F11_REQUIRED_COLUMNS = (
    ["time_in_years", "policy_option"]
    + [column for _, column in _F11_CONTEXT_COLUMNS]
    + [column for _, column in _F11_REQUIRED_DELAY_COLUMNS]
)
_F11_OPTIONAL_COLUMNS = (
    ["run_id", "time_step"]
    + [column for _, column in _F11_NO_EFFECTIVE_SPLIT_COLUMNS]
    + [_F11_NO_EFFECTIVE_UNKNOWN_COLUMN[1]]
)
_F11_CONTEXT_COLOURS = {
    "Targeted, effective": "#F4E2E7",
    "Targeted, not effective": "#E7BCC8",
    "Empiric, effective": "#D88FA3",
    "Empiric, not effective": "#C3607E",
    "Other / prophylaxis only": "#A73A60",
    "No antibiotic active": "#74183B",
    "Unknown / legacy": "#300713",
}
_F11_DELAY_COLOURS = {
    "Effective on or before sepsis onset": "#F4E2E7",
    "Effective later in the same model day": "#E9C5CF",
    "1 day after onset": "#DDA6B6",
    "2-3 days after onset": "#CF8299",
    "4+ days after onset": "#BD5B7A",
    "No effective therapy before resolution, death, or censoring": "#9D3158",
    "No effective therapy before recovery": "#9D3158",
    "No effective therapy before death": "#74183B",
    "No effective therapy before censoring/end of episode": "#56102C",
    "No effective therapy outcome unknown": "#41091E",
    "Unknown / censored": "#300713",
}


def _figure_11_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    fig, ax = plt.subplots(figsize=(9.5, 3.4))
    ax.text(
        0.5,
        0.5,
        f"{_F11_TITLE}\n\n{message}",
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize=10.5,
        color="#555",
        bbox=dict(boxstyle="round,pad=0.6", fc="#f5f5f5", ec="#bbb"),
    )
    ax.set_axis_off()
    fig.subplots_adjust(left=0.03, right=0.97, top=0.92, bottom=0.08)
    _save_figure(fig, out_dir, _F11_STEM, _F11_TITLE, message, [], agg=agg, status="unavailable")


def _figure_11_load_summary(csv_path: Path) -> tuple[pd.DataFrame | None, str | None]:
    available = _simulation_csv_columns(csv_path)
    if available is None:
        return None, f"{csv_path.name}: unable to read simulation summary CSV header."

    missing = [column for column in _F11_REQUIRED_COLUMNS if column not in available]
    if missing:
        return None, f"{csv_path.name}: missing columns {', '.join(missing)}."
    split_available = all(
        column in available
        for _, column in _F11_NO_EFFECTIVE_SPLIT_COLUMNS + [_F11_NO_EFFECTIVE_UNKNOWN_COLUMN]
    )

    usecols = [
        column
        for column in _F11_REQUIRED_COLUMNS + _F11_OPTIONAL_COLUMNS
        if column in available
    ]
    try:
        df = _read_csv_selected(csv_path, usecols)
    except (ValueError, OSError) as exc:
        return None, f"{csv_path.name}: unable to load summary rows ({exc})."

    df["source_file"] = csv_path.name
    df["figure11_no_effective_split_available"] = split_available
    return df, None


def _figure_11_counts_from_columns(
    df: pd.DataFrame,
    column_specs: list[tuple[str, str]],
) -> list[tuple[str, int]]:
    """Sum measured counts. A blank or damaged count raises ValueError and is never a zero."""
    totals = _st1_sum_count_columns(df, [column for _, column in column_specs])
    return [(label, int(total)) for (label, _), total in zip(column_specs, totals, strict=True)]


def _figure_11_delay_counts(df: pd.DataFrame) -> tuple[list[tuple[str, int]], bool, bool]:
    counts = _figure_11_counts_from_columns(df, _F11_DELAY_EFFECTIVE_COLUMNS)
    split_flag = df.get("figure11_no_effective_split_available")
    if split_flag is None:
        split_mask = pd.Series(False, index=df.index)
    else:
        split_mask = split_flag.fillna(False).astype(bool)

    split_rows = df[split_mask]
    legacy_rows = df[~split_mask]
    split_available = not split_rows.empty
    legacy_combined_present = not legacy_rows.empty

    if split_available:
        counts.extend(_figure_11_counts_from_columns(split_rows, _F11_NO_EFFECTIVE_SPLIT_COLUMNS))
        unknown_count = _figure_11_counts_from_columns(
            split_rows,
            [_F11_NO_EFFECTIVE_UNKNOWN_COLUMN],
        )[0][1]
        if unknown_count:
            counts.append((_F11_NO_EFFECTIVE_UNKNOWN_COLUMN[0], unknown_count))
        if legacy_combined_present:
            counts.extend(
                _figure_11_counts_from_columns(legacy_rows, [_F11_NO_EFFECTIVE_COMBINED_COLUMN])
            )
    else:
        counts.extend(_figure_11_counts_from_columns(df, [_F11_NO_EFFECTIVE_COMBINED_COLUMN]))

    unknown_count = _figure_11_counts_from_columns(df, [_F11_DELAY_UNKNOWN_COLUMN])[0][1]
    if unknown_count:
        counts.append((_F11_DELAY_UNKNOWN_COLUMN[0], unknown_count))

    return counts, split_available, legacy_combined_present


def _figure_11_stacked_bar(
    ax,
    counts: list[tuple[str, int]],
    total: int,
    colours: dict[str, str],
    title: str,
) -> None:
    left = 0.0
    handles = []
    for label, count in counts:
        pct = 100.0 * count / total if total else 0.0
        if pct <= 0.0:
            continue
        color = colours.get(label, "#777777")
        ax.barh([0], [pct], left=left, height=0.48, color=color, edgecolor="white", linewidth=0.8)
        if pct >= 7.0:
            ax.text(
                left + pct / 2.0,
                0,
                f"{pct:.0f}%",
                ha="center",
                va="center",
                fontsize=8,
                color=_paper_label_colour(color),
                fontweight="bold",
            )
        handles.append(mpatches.Patch(color=color, label=f"{label} ({pct:.1f}%)"))
        left += pct

    ax.set_xlim(0, 100)
    ax.set_yticks([])
    ax.set_xlabel("Incident sepsis episodes (%)", fontsize=9.5)
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", linewidth=0.35, alpha=0.45)
    if handles:
        ax.legend(
            handles=handles,
            loc="center left",
            bbox_to_anchor=(1.01, 0.5),
            frameon=False,
            fontsize=8,
        )


def make_figure_11_sepsis_context_effective_therapy(
    csv_paths: list[Path],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    if not csv_paths:
        _figure_11_placeholder(out_dir, agg, _F11_REQUIRED_MESSAGE)
        print("  Figure 10: placeholder (no simulation summary CSVs found).")
        return

    frames: list[pd.DataFrame] = []
    sources: list[str] = []
    problems = _paper_unmatched_snapshots(agg, len(csv_paths))
    for csv_path in csv_paths:
        frame, problem = _figure_11_load_summary(csv_path)
        if problem:
            problems.append(problem)
        elif frame.empty:
            problems.append(f"{csv_path.name}: no simulation rows.")
        else:
            # Repeats share a numeric run_id, so each input also keeps its own index.
            frames.append(frame.assign(input_index=len(frames)))
            sources.append(csv_path.name)

    if not frames:
        _figure_11_placeholder(
            out_dir, agg, " ".join([_F11_REQUIRED_MESSAGE, *map(escape, problems)]),
        )
        print("  Figure 10: placeholder; " + " ".join(problems[:3]))
        return

    windows: list[pd.DataFrame] = []
    for name, frame in zip(sources, frames, strict=True):
        try:
            window = _complete_baseline_window(frame)
        except ValueError as exc:
            problems.append(f"{name}: {exc}.")
            continue
        # A blank count is not a zero. Filling it would understate the total and inflate other shares.
        try:
            _figure_11_counts_from_columns(window, _F11_CONTEXT_COLUMNS)
            _figure_11_delay_counts(window)
        except ValueError as exc:
            problems.append(f"{name}: excluded for missing or invalid counts. {exc}.")
            continue
        windows.append(window)
    if not windows:
        _figure_11_placeholder(
            out_dir,
            agg,
            " ".join([
                "No usable baseline-policy sepsis counts with onset years 2022-2025 were found.",
                *map(escape, problems),
            ]),
        )
        print("  Figure 10: placeholder (no usable baseline 2022-2025 sepsis counts).")
        return

    df = pd.concat(windows, ignore_index=True)
    context_counts_all = _figure_11_counts_from_columns(df, _F11_CONTEXT_COLUMNS)
    delay_counts_all, no_effective_split_available, legacy_combined_present = (
        _figure_11_delay_counts(df)
    )
    context_total = sum(count for _, count in context_counts_all)
    delay_total = sum(count for _, count in delay_counts_all)

    if context_total == 0 or delay_total == 0:
        _figure_11_placeholder(
            out_dir,
            agg,
            " ".join([
                "No baseline-policy sepsis-onset aggregate counts were found for onset years 2022-2025.",
                *map(escape, problems),
            ]),
        )
        print("  Figure 10: placeholder (no baseline 2022-2025 aggregate sepsis counts).")
        return

    context_counts = [(label, count) for label, count in context_counts_all if count]
    delay_counts = [(label, count) for label, count in delay_counts_all if count]
    threshold_note = "Effective therapy threshold: activity_r >= 0.500."

    fig, axes = plt.subplots(2, 1, figsize=(11.0, 4.9), sharex=True)
    _figure_11_stacked_bar(
        axes[0],
        context_counts,
        context_total,
        _F11_CONTEXT_COLOURS,
        "A. Antibiotic context at underlying sepsis onset",
    )
    _figure_11_stacked_bar(
        axes[1],
        delay_counts,
        delay_total,
        _F11_DELAY_COLOURS,
        "B. Time from underlying sepsis onset to first effective therapy",
    )
    _paper_mark_partial(fig, _F11_TITLE, problems)
    fig.tight_layout(rect=[0, 0.02, 0.78, 0.96 if problems else 1.0])

    detail_rows: list[dict[str, object]] = []
    for panel, counts, denominator in [
        ("A. Antibiotic context at underlying sepsis onset", context_counts_all, context_total),
        ("B. Time from underlying sepsis onset to first effective therapy", delay_counts_all, delay_total),
    ]:
        for label, count in counts:
            pct = 100.0 * count / denominator if denominator else 0.0
            note = threshold_note if panel.startswith("B.") or "effective" in label.lower() else ""
            detail_rows.append({
                "Panel": panel,
                "Category": label,
                "Count": f"{count:,}",
                "Percent of panel denominator": f"{pct:.1f}%",
                "Notes": note,
            })

    details = pd.DataFrame(detail_rows)
    run_columns = ["input_index", "run_id"] if "run_id" in df.columns else ["input_index"]
    n_runs = len(df[run_columns].drop_duplicates())
    summary_html = (
        "<div class='meta-box'>"
        f"Panel A denominator: <strong>{context_total:,}</strong> incident sepsis onsets. "
        f"Panel B denominator: <strong>{delay_total:,}</strong> sepsis episodes with an assigned delay bucket. "
        f"Runs: <strong>{n_runs}</strong>. "
        f"{threshold_note}"
        " Counts are raw simulated sepsis-episode counts from the run(s); "
        "percentages are the primary quantities for interpretation. Counts are not population-scaled."
        "</div>\n"
        "<h2>Figure 10 Details</h2>\n"
        + _html_table(details)
        + "<p class='note'>Recovery/resolution, death, and censoring categories are assigned only "
        "for episodes that did not receive effective therapy before episode closure or end of observation.</p>\n"
    )

    footnotes = [
        "Figure 10 reads only aggregate columns in simulation_summary_run#.csv; no event-level "
        "sepsis CSV is required or produced.",
        "Sepsis onset is the modelled onset of underlying sepsis physiology, not the time of "
        "clinical recognition, healthcare presentation, or diagnosis. Some modelled sepsis "
        "episodes occur in people who never reach care or whose sepsis is not clinically "
        "recognised. \u2018No antibiotic active\u2019 means no active antibiotic in the model at "
        "underlying sepsis onset; it should not be interpreted as failure to administer "
        "antibiotics after recognised sepsis. Clinical recognition and attendance are modelled "
        "separately from underlying sepsis onset. Timing is measured in model days, so "
        "\u2018later in the same model day\u2019 is not a clinical hour-level delay.",
        "Panel A uses course-start context labels in priority order: targeted, empiric, "
        "other/prophylaxis, no active antibiotic, then unknown/legacy. Effective categories "
        "mean at least one currently active antibiotic met the activity threshold for that bacterium.",
        "Panel A classifies sepsis episodes by course-start treatment context at onset using priority "
        "order. Panel B classifies whether any active antibiotic was effective by the specified activity "
        "threshold, regardless of whether that antibiotic was empiric, targeted, prophylaxis, or "
        "other/background.",
        "Panel A counts are incremented on the timestep when a new sepsis episode begins. "
        "The denominator is incident sepsis onsets in baseline-policy rows with onset years 2022-2025.",
        "From Stage 4C(i), a return after one clear day in the same infection continues "
        "the original episode. A different organism has its own treatment history. "
        "Figure 1 counts episodes per person across all organisms.",
        "Panel B internally tracks each open sepsis episode until first effective therapy, resolution, "
        "death, or censoring, then assigns the aggregate delay bucket back to that episode's sepsis-onset "
        "timestep. The 2022-2025 filter is therefore also based on onset year.",
        "Activity uses the model's existing resistance-adjusted activity_r stored for each "
        "bacterium-drug pair. The Figure 10 threshold is output-only and does not change "
        "treatment selection or infection dynamics.",
        "Panel B separates antibiotics already effective at the pre-onset snapshot from therapy "
        "that first becomes effective later in the same model day.",
        "From Stage 4C(i), the model records effective treatment before clearing the infection, "
        "so treatment that succeeds on the onset day can appear in the same-day group.",
        "Because the model uses daily timesteps, 'later in the same model day' reflects event order "
        "within the daily rule update and should not be interpreted as a precise sub-day clinical timestamp.",
    ]
    if legacy_combined_present:
        footnotes.append(
            "This run predates the no-effective-therapy outcome split; no-effective episodes are "
            "shown as one combined recovery/death/censoring category for legacy rows."
        )
    elif no_effective_split_available:
        footnotes.append(
            "No-effective-therapy episodes are split by whether the episode closed by recovery, death, "
            "or censoring/end of observation."
        )
    if n_runs > 1:
        footnotes.append(
            "Percentages pool episode counts across runs, so a run with more episodes has more weight."
        )
    footnotes.extend(map(escape, problems))

    _save_figure(
        fig,
        out_dir,
        _F11_STEM,
        _F11_TITLE,
        "Baseline-policy sepsis-onset aggregate counts with onset years 2022-2025.",
        footnotes,
        agg=agg if not problems else None,
        extra_html=_paper_caption(_F11_TITLE) + summary_html,
        status="partial" if problems else None,
    )
    print(
        "  Figure 10: "
        f"{context_total:,} context count{'s' if context_total != 1 else ''} and "
        f"{delay_total:,} delay count{'s' if delay_total != 1 else ''} "
        f"from {len(windows)} simulation CSV{'s' if len(windows) != 1 else ''}."
    )


_F15_TITLE = "Figure 11. Resistance-adjusted antibiotic activity retained by bacterium, 2022–2025"
_F15_STEM = _report_stem("make_figure_15_mean_activity_by_bacteria")
_F15_REQUIRED_MESSAGE = (
    "Figure 11 requires per-bacterium simulation_summary CSV columns ending in "
    "_applied_activity_sum and _max_possible_applied_activity_sum."
)
_F15_APPLIED_DETECTION = "per-bacterium applied_activity_sum columns"

_F15_KNOWN_BACTERIA_SLUGS = [
    "acinetobacter_baumannii",
    "citrobacter_spp.",
    "enterobacter_spp.",
    "enterococcus_faecalis",
    "enterococcus_faecium",
    "escherichia_coli",
    "klebsiella_pneumoniae",
    "morganella_spp.",
    "proteus_spp.",
    "serratia_spp.",
    "p_stuartii",
    "pseudomonas_aeruginosa",
    "stenotrophomonas_maltophilia",
    "staphylococcus_aureus",
    "staphylococcus_epidermidis",
    "streptococcus_pneumoniae",
    "salmonella_enterica_serovar_typhi",
    "salmonella_enterica_serovar_paratyphi_a",
    "invasive_non-typhoidal_salmonella_spp.",
    "shigella_spp.",
    "neisseria_gonorrhoeae",
    "streptococcus_pyogenes",
    "streptococcus_agalactiae",
    "haemophilus_influenzae",
    "chlamydia_trachomatis",
    "mycoplasma_genitalium",
    "vibrio_cholerae",
    "neisseria_meningitidis",
    "listeria_monocytogenes",
    "clostridioides_difficile",
    "bacteroides_fragilis",
    "campylobacter_jejuni",
    "enterobacter_cloacae",
    "yersinia_enterocolitica",
    "moraxella_catarrhalis",
    "treponema_pallidum",
    "bordetella_pertussis",
    "helicobacter_pylori",
    "mdr_mycobacterium_tuberculosis",
    "mycoplasma_pneumoniae",
    "legionella_pneumophila",
    "burkholderia_cepacia_complex",
]


def _figure_15_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    fig, ax = plt.subplots(figsize=(9, 3.6))
    ax.text(
        0.5,
        0.5,
        f"{_F15_TITLE}\n\n{message}",
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize=10.5,
        color="#555",
        bbox=dict(boxstyle="round,pad=0.6", fc="#f5f5f5", ec="#bbb"),
    )
    ax.set_axis_off()
    fig.subplots_adjust(left=0.03, right=0.97, top=0.92, bottom=0.08)
    _save_figure(fig, out_dir, _F15_STEM, _F15_TITLE, message, [], agg=agg, status="unavailable")


def _figure_15_bacterium_label(slug: str) -> str:
    label = str(slug or "").strip().replace("_", " ")
    special = {
        "p stuartii": "P. stuartii",
        "mdr mycobacterium tuberculosis": "MDR Mycobacterium tuberculosis",
        "invasive non-typhoidal salmonella spp.": "Invasive non-typhoidal Salmonella spp.",
        "salmonella enterica serovar typhi": "Salmonella enterica serovar Typhi",
        "salmonella enterica serovar paratyphi a": "Salmonella enterica serovar Paratyphi A",
    }
    lowered = label.lower()
    if lowered in special:
        return special[lowered]
    words = lowered.split()
    if not words:
        return str(slug)
    formatted = [words[0].capitalize()]
    for word in words[1:]:
        formatted.append("spp." if word == "spp." else word)
    return " ".join(formatted)


def _figure_15_parse_vector_cell(value: object) -> list[float]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "null"}:
        return []
    text = text.strip("[]()")
    if not text:
        return []
    parts = [part.strip() for part in re.split(r"[;,]", text) if part.strip()]
    if len(parts) == 1 and " " in parts[0]:
        parts = [part.strip() for part in re.split(r"\s+", parts[0]) if part.strip()]
    values: list[float] = []
    for part in parts:
        try:
            values.append(float(part))
        except ValueError:
            values.append(float("nan"))
    return values


def _figure_15_extend_array(values: np.ndarray, target_len: int) -> np.ndarray:
    if len(values) >= target_len:
        return values
    extended = np.zeros(target_len, dtype=float)
    if len(values):
        extended[: len(values)] = values
    return extended


def _figure_15_detect_activity_columns(
    columns: list[str],
) -> tuple[dict[str, tuple[str, str]], tuple[str, str] | None, list[str], bool, str]:
    column_set = set(columns)
    wide_pairs: dict[str, tuple[str, str]] = {}
    missing_denominator: list[str] = []

    for col in columns:
        if (
            col.endswith("_activity_r_sum")
            and not col.endswith("_activity_r_pure_sum")
            and not col.endswith("_max_possible_activity_r_sum")
            and not col.startswith("max_possible_")
        ):
            slug = col[: -len("_activity_r_sum")]
            denom_col = f"{slug}_max_possible_activity_r_sum"
            if denom_col in column_set:
                wide_pairs[slug] = (col, denom_col)
            else:
                missing_denominator.append(slug)

    prefix_patterns = [
        ("activity_r_sum_by_bacteria__", "max_possible_activity_r_sum_by_bacteria__"),
        ("activity_r_sum_by_bacteria_", "max_possible_activity_r_sum_by_bacteria_"),
    ]
    for num_prefix, denom_prefix in prefix_patterns:
        for col in columns:
            if num_prefix.endswith("_") and not num_prefix.endswith("__") and col.startswith(
                "activity_r_sum_by_bacteria__"
            ):
                continue
            if not col.startswith(num_prefix):
                continue
            slug = col[len(num_prefix):]
            denom_col = f"{denom_prefix}{slug}"
            if denom_col in column_set:
                wide_pairs[slug] = (col, denom_col)
            else:
                missing_denominator.append(slug)

    vector_pair = None
    if (
        "activity_r_sum_by_bacteria" in column_set
        and "max_possible_activity_r_sum_by_bacteria" in column_set
    ):
        vector_pair = ("activity_r_sum_by_bacteria", "max_possible_activity_r_sum_by_bacteria")

    pure_present = any(
        col.endswith("_activity_r_pure_sum")
        or col.endswith("_max_possible_activity_r_pure_sum")
        or col in {
            "activity_r_pure_sum_by_bacteria",
            "max_possible_activity_r_pure_sum_by_bacteria",
        }
        for col in columns
    )
    detection = "wide per-bacterium suffix columns" if wide_pairs else "vector by-bacteria columns"
    return wide_pairs, vector_pair, missing_denominator, pure_present, detection


_FIGURE_15_ROWS_CACHE: dict[
    Path,
    tuple[list[dict[str, object]], str | None, set[str], bool, str | None],
] = {}


def _copy_figure_15_rows_result(
    result: tuple[list[dict[str, object]], str | None, set[str], bool, str | None],
) -> tuple[list[dict[str, object]], str | None, set[str], bool, str | None]:
    rows, problem, no_denominator, saw_pure, detection = result
    return [dict(row) for row in rows], problem, set(no_denominator), saw_pure, detection


def _figure_15_applied_pairs(columns: list[str]) -> tuple[dict[str, tuple[str, str]], list[str]]:
    """Match each applied_activity_sum column to its own maximum and list any without one."""
    suffix, maximum = "_applied_activity_sum", "_max_possible_applied_activity_sum"
    available = set(columns)
    slugs = [
        name.removesuffix(suffix)
        for name in columns
        if name.endswith(suffix) and not name.endswith(maximum)
    ]
    pairs = {slug: (slug + suffix, slug + maximum) for slug in slugs if slug + maximum in available}
    return pairs, [slug for slug in slugs if slug not in pairs]


def _figure_15_activity_totals(daily: np.ndarray, column: str) -> np.ndarray:
    """Sum activity over days. A blank, damaged or negative value raises and is never a zero."""
    totals = daily.sum(axis=0)
    if not np.isfinite(totals).all() or (daily < 0.0).any():
        raise ValueError(f"{column} requires finite, non-negative activity on every day")
    return totals


def _figure_15_vector_totals(cells: pd.Series) -> list[float]:
    """Total a vector column for each known bacterium."""
    # Position alone names an entry, so a cell of another length identifies no bacterium.
    size = len(_F15_KNOWN_BACTERIA_SLUGS)
    daily = [_figure_15_parse_vector_cell(cell) for cell in cells]
    if any(len(values) != size for values in daily):
        raise ValueError(f"{cells.name} requires {size} values on every day")
    return _figure_15_activity_totals(np.array(daily, dtype=float), cells.name).tolist()


def _figure_15_run_totals(
    run_df: pd.DataFrame,
    wide_pairs: dict[str, tuple[str, str]],
    vector_pair: tuple[str, str] | None,
) -> dict[str, tuple[float, float]]:
    """Give each bacterium's applied and maximum possible activity, summed over one run's days."""
    if not wide_pairs:
        applied_totals, maximum_totals = (
            _figure_15_vector_totals(run_df[column]) for column in vector_pair
        )
        return dict(zip(_F15_KNOWN_BACTERIA_SLUGS, zip(applied_totals, maximum_totals)))

    def total(column: str) -> float:
        daily = pd.to_numeric(run_df[column], errors="coerce").to_numpy(dtype=float)
        return float(_figure_15_activity_totals(daily, column))

    return {slug: (total(applied), total(maximum)) for slug, (applied, maximum) in wide_pairs.items()}


def _figure_15_rows_from_simulation_csv_uncached(
    csv_path: Path,
) -> tuple[list[dict[str, object]], str | None, set[str], bool, str | None]:
    columns = _simulation_csv_column_names(csv_path)
    if columns is None:
        return [], f"{csv_path.name}: could not read simulation CSV header.", set(), False, None

    wide_pairs, missing_denominator = _figure_15_applied_pairs(columns)
    if wide_pairs or missing_denominator:
        # Read one field family per file. activity_r_sum is used only when this one is absent.
        vector_pair, pure_present, detection = None, False, _F15_APPLIED_DETECTION
    else:
        wide_pairs, vector_pair, missing_denominator, pure_present, detection = (
            _figure_15_detect_activity_columns(columns)
        )
    if not wide_pairs and vector_pair is None:
        return [], f"{csv_path.name}: missing paired activity columns.", set(), pure_present, None

    optional = ["policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step"]
    wanted = set(optional)
    if wide_pairs:
        for num_col, denom_col in wide_pairs.values():
            wanted.add(num_col)
            wanted.add(denom_col)
    elif vector_pair is not None:
        wanted.update(vector_pair)

    try:
        df = _read_csv_selected(csv_path, wanted)
    except (FileNotFoundError, ValueError, OSError) as exc:
        return [], f"{csv_path.name}: could not load Figure 11 columns ({exc}).", set(), pure_present, detection

    try:
        df = _complete_baseline_window(df)
    except ValueError as exc:
        return [], f"{csv_path.name}: {exc}.", set(missing_denominator), pure_present, detection

    grouped = df.groupby("run_id", dropna=False) if "run_id" in df.columns else [(csv_path.stem, df)]
    rows: list[dict[str, object]] = []
    no_denominator = set(missing_denominator)
    for run_key, run_df in grouped:
        try:
            totals = _figure_15_run_totals(run_df, wide_pairs, vector_pair)
        except ValueError as exc:
            problem = f"{csv_path.name}: excluded for missing or invalid activity. {exc}."
            return [], problem, set(missing_denominator), pure_present, detection
        for slug, (numerator, denominator) in totals.items():
            if denominator <= 0.0:
                no_denominator.add(slug)
                continue
            rows.append({
                "source": csv_path.name,
                "run": str(run_key),
                "bacterium_slug": slug,
                "bacterium": _figure_15_bacterium_label(slug),
                "mean_activity_r_percent": 100.0 * numerator / denominator,
                "numerator_sum": numerator,
                "denominator_sum": denominator,
                "detection": detection,
            })

    return rows, None, no_denominator, pure_present, detection


def _figure_15_rows_from_simulation_csv(
    csv_path: Path,
) -> tuple[list[dict[str, object]], str | None, set[str], bool, str | None]:
    resolved = csv_path.resolve()
    if resolved not in _FIGURE_15_ROWS_CACHE:
        _FIGURE_15_ROWS_CACHE[resolved] = _figure_15_rows_from_simulation_csv_uncached(csv_path)
    return _copy_figure_15_rows_result(_FIGURE_15_ROWS_CACHE[resolved])


def make_figure_15_mean_activity_by_bacteria(
    csv_paths: list[Path],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    if not csv_paths:
        _figure_15_placeholder(out_dir, agg, _F15_REQUIRED_MESSAGE)
        return

    rows: list[dict[str, object]] = []
    problems = _paper_unmatched_snapshots(agg, len(csv_paths))
    denominatorless: set[str] = set()
    pure_present = False

    for index, csv_path in enumerate(csv_paths):
        run_rows, problem, no_denominator, saw_pure, _ = _figure_15_rows_from_simulation_csv(csv_path)
        rows.extend({**row, "input": index} for row in run_rows)
        denominatorless.update(no_denominator)
        pure_present = pure_present or saw_pure
        if problem:
            problems.append(problem)
        elif not run_rows:
            problems.append(f"{csv_path.name}: no treated-infection activity in 2022-2025.")

    if any(row["detection"] == _F15_APPLIED_DETECTION for row in rows):
        # Field families can differ in definition, so one median never combines them.
        problems.extend(sorted({
            f"{row['source']}: excluded because it has no applied_activity_sum columns."
            for row in rows
            if row["detection"] != _F15_APPLIED_DETECTION
        }))
        rows = [row for row in rows if row["detection"] == _F15_APPLIED_DETECTION]

    if not rows:
        _figure_15_placeholder(
            out_dir, agg, " ".join([_F15_REQUIRED_MESSAGE, *map(escape, problems)]),
        )
        return

    df = pd.DataFrame(rows)
    detections = set(df["detection"])
    included_slugs = set(df["bacterium_slug"].dropna().astype(str))
    excluded_denominatorless = sorted(denominatorless - included_slugs)
    summary = (
        df.groupby(["bacterium_slug", "bacterium"], as_index=False)
        .agg(
            activity_median=("mean_activity_r_percent", "median"),
            activity_p5=("mean_activity_r_percent", lambda s: float(np.nanpercentile(s, 5))),
            activity_p95=("mean_activity_r_percent", lambda s: float(np.nanpercentile(s, 95))),
            numerator_median=("numerator_sum", "median"),
            denominator_median=("denominator_sum", "median"),
            n=("mean_activity_r_percent", "count"),
        )
        .sort_values("activity_median", ascending=True)
        .reset_index(drop=True)
    )
    n_runs = int(df[["input", "run"]].drop_duplicates().shape[0])

    fig, ax = plt.subplots(figsize=(9, max(5.0, 0.34 * len(summary))))
    y = np.arange(len(summary))
    medians = summary["activity_median"].to_numpy(float)
    err_lo = np.clip(medians - summary["activity_p5"].to_numpy(float), 0, None)
    err_hi = np.clip(summary["activity_p95"].to_numpy(float) - medians, 0, None)
    ax.barh(
        y,
        medians,
        0.58,
        color=_PAPER_SIM_COLOUR,
        alpha=0.9,
        xerr=[err_lo, err_hi] if n_runs > 1 else None,
        error_kw=dict(_PAPER_ERROR_STYLE),
    )
    ax.set_yticks(y)
    ax.set_yticklabels(summary["bacterium"].values, fontsize=7.5, fontstyle="italic")
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Resistance-adjusted activity retained (% of no-resistance activity)", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", linewidth=0.4, alpha=0.5)
    _paper_mark_partial(fig, _F15_TITLE, problems)
    fig.tight_layout()

    denominator_total = float(summary["denominator_median"].sum())

    def _fmt_activity(value: object) -> str:
        return f"{float(value):.1f}" if pd.notna(value) and np.isfinite(float(value)) else "—"

    def _fmt_share(value: object) -> str:
        return f"{float(value):.2f}" if pd.notna(value) and np.isfinite(float(value)) else "—"

    def _fmt_compact(value: object) -> str:
        if value is None or pd.isna(value):
            return "—"
        value_f = float(value)
        if not np.isfinite(value_f):
            return "—"
        return f"{value_f:.3g}"

    denominator_table = summary.copy()
    denominator_table["denominator_share_percent"] = (
        100.0 * denominator_table["denominator_median"] / denominator_total
        if denominator_total > 0.0
        else np.nan
    )
    denominator_table["denominator_flag"] = np.where(
        denominator_table["denominator_share_percent"] < 0.1,
        "low denominator",
        "",
    )
    denominator_table = pd.DataFrame({
        "Bacterium": denominator_table["bacterium"],
        "Contributing runs": denominator_table["n"],
        "Activity retained (%)": denominator_table["activity_median"].map(_fmt_activity),
        "Activity numerator": denominator_table["numerator_median"].map(_fmt_compact),
        "No-resistance activity denominator": denominator_table["denominator_median"].map(_fmt_compact),
        "Denominator share (%)": denominator_table["denominator_share_percent"].map(_fmt_share),
        "Denominator flag": denominator_table["denominator_flag"],
    })
    lowest_names = summary.head(5)["bacterium"].tolist()
    lowest_context = "this run" if n_runs == 1 else "these runs"
    lowest_sentence = (
        f"<p class='note'>The lowest retained-activity bacteria in {lowest_context} were: "
        + ", ".join(lowest_names)
        + ".</p>\n"
        if lowest_names
        else ""
    )
    extra_html = (
        "<h2>Figure 11 Denominator Table</h2>\n"
        + _html_table(denominator_table)
        + lowest_sentence
    )

    footnotes = [
        "Activity retained is the sum of applied activity divided by the sum of maximum possible applied activity "
        "across baseline-policy rows in the 2022-2025 calibration window. The denominator "
        "represents expected activity under the same drug exposure if resistance were absent. "
        "The metric is weighted by actual antibiotic exposure and therefore can differ from "
        "simple resistance prevalence. Low values indicate that the drugs being used for that "
        "bacterium have little retained activity after resistance.",
        "This is not an absolute measure of treatment adequacy, and it is not the percentage "
        "of infections resistant. It measures resistance-related loss of activity conditional "
        "on the antibiotics used.",
        "Because this metric is weighted by drug exposure, organisms can have lower retained "
        "activity than their simple resistance prevalence would suggest if treated person-days "
        "are concentrated among resistant or poorly responding infections.",
        "Bacteria with no treated-infection activity denominator are excluded from the plot "
        "and denominator table.",
        "Source: matched simulation_summary_*.csv files. "
        + (
            f"Values are medians across {n_runs} simulation runs where all runs contributed. "
            "Each row uses only the runs with a denominator for that bacterium. "
            "The table gives the number of contributing runs. Error bars show 5th–95th percentile ranges."
            if n_runs > 1 else "A single run contributes each value. No error bars are shown."
        ),
    ]
    if detections:
        footnotes.append("Activity columns detected as: " + "; ".join(sorted(detections)) + ".")
    if pure_present:
        footnotes.append(
            "Pure activity columns were present, but this figure uses the drug-exposure-weighted "
            "activity metric rather than the pure potency-only metric."
        )
    if excluded_denominatorless:
        labels = [_figure_15_bacterium_label(slug) for slug in excluded_denominatorless]
        footnotes.append(
            "Excluded due to no treated-infection activity denominator: "
            + ", ".join(labels)
            + "."
        )
    footnotes.extend(map(escape, problems))

    _save_figure(
        fig,
        out_dir,
        _F15_STEM,
        _F15_TITLE,
        "Higher values mean better retained antibiotic activity; lower values mean resistance "
        "is reducing the activity of the drugs being used for that bacterium.",
        footnotes,
        agg=agg if not problems else None,
        extra_html=_paper_caption(_F15_TITLE) + extra_html,
        status="partial" if problems else None,
    )


_EXPOSURE_TITLE = "Diagnostic. Antibiotic exposure distribution by bacterium, 2022\u20132025"
_EXPOSURE_REQUIRED_MESSAGE = (
    "Exposure diagnostic requires simulation_summary CSV output for "
    "currently_on_drug_by_bacteria_drug. Re-run the Rust simulation with full "
    "per-bacterium/per-drug summary content enabled, or provide simulation_summary "
    "files containing this field."
)

_EXPOSURE_OTHER_UNMAPPED_CLASS = "Other / unmapped"
_EXPOSURE_OTHER_CLASSES = "Other classes"
_EXPOSURE_MAX_DISPLAY_CLASSES = 16

# Physical CSV order, including the reserved retapamulin slot at index 45.
_EXPOSURE_KNOWN_DRUG_SLUGS: list[str] = [
    "sulfanilamide",
    "penicillin_g",
    "ampicillin",
    "amoxicillin",
    "piperacillin",
    "ticarcillin",
    "cephalexin",
    "cefazolin",
    "cefuroxime",
    "ceftriaxone",
    "ceftazidime",
    "cefepime",
    "ceftaroline",
    "ceftolozane_tazobactam",
    "cefiderocol",
    "meropenem",
    "imipenem_c",
    "ertapenem",
    "aztreonam",
    "erythromycin",
    "azithromycin",
    "clarithromycin",
    "clindamycin",
    "gentamicin",
    "tobramycin",
    "amikacin",
    "ciprofloxacin",
    "levofloxacin",
    "moxifloxacin",
    "ofloxacin",
    "tetracycline",
    "doxycycline",
    "minocycline",
    "tigecycline",
    "vancomycin",
    "teicoplanin",
    "dalbavancin",
    "linezolid",
    "tedizolid",
    "daptomycin",
    "quinu_dalfo",
    "trim_sulf",
    "chloramphenicol",
    "nitrofurantoin",
    "fosfomycin",
    "retapamulin",
    "fusidic_a",
    "metronidazole",
    "fidaxomicin",
    "furazolidone",
    "rifampicin",
    "amoxicillin_clavulanate",
    "piperacillin_tazobactam",
    "ampicillin_sulbactam",
    "ticarcillin_clavulanate",
    "ceftazidime_avibactam",
    "meropenem_vaborbactam",
    "colistin",
    "flucloxacillin",
    "aztreonam_avibactam",
    "cefixime",
    "nalidixic_acid",
]


def _exposure_fallback_drug_class_map() -> dict[str, str]:
    groups = {
        "Sulfonamides (J01E)": ["sulfanilamide", "trim_sulf"],
        "Penicillins (J01C)": [
            "penicillin_g", "ampicillin", "amoxicillin", "piperacillin",
            "ticarcillin", "flucloxacillin",
        ],
        "Beta-lactamase combinations (J01CR)": [
            "amoxicillin_clavulanate", "piperacillin_tazobactam",
            "ampicillin_sulbactam", "ticarcillin_clavulanate",
        ],
        "Cephalosporins 1-2G": ["cephalexin", "cefazolin", "cefuroxime"],
        "Cephalosporins 3G": ["ceftriaxone", "ceftazidime", "cefixime"],
        "Cephalosporins 3G/BLI": ["ceftolozane_tazobactam"],
        "Cephalosporins 4G": ["cefepime"],
        "Anti-MRSA Cephalosporins (5G)": ["ceftaroline"],
        "Siderophore Cephalosporins": ["cefiderocol"],
        "Carbapenems (J01DH)": ["meropenem", "imipenem_c", "ertapenem"],
        "Novel BL/BLI": [
            "ceftazidime_avibactam", "meropenem_vaborbactam",
            "aztreonam_avibactam",
        ],
        "Monobactams": ["aztreonam"],
        "Macrolides (J01F)": ["erythromycin", "azithromycin", "clarithromycin"],
        "Lincosamides (J01FF)": ["clindamycin"],
        "Aminoglycosides (J01G)": ["gentamicin", "tobramycin", "amikacin"],
        "Quinolones (J01M)": [
            "ciprofloxacin", "levofloxacin", "moxifloxacin", "ofloxacin",
            "nalidixic_acid",
        ],
        "Tetracyclines (J01A)": ["tetracycline", "doxycycline", "minocycline", "tigecycline"],
        "Glycopeptides (J01XA)": ["vancomycin", "teicoplanin"],
        "Lipoglycopeptides": ["dalbavancin"],
        "Oxazolidinones (J01XX)": ["linezolid", "tedizolid"],
        "Lipopeptides (J01XX09)": ["daptomycin"],
        "Streptogramins (J01FG)": ["quinu_dalfo"],
        "Chloramphenicol (J01BA)": ["chloramphenicol"],
        "Nitrofurans (J01XE)": ["nitrofurantoin", "furazolidone"],
        "Fosfomycin (J01XX01)": ["fosfomycin"],
        "Fusidic acid (J01XC)": ["fusidic_a"],
        "Nitroimidazoles": ["metronidazole"],
        "Fidaxomicin": ["fidaxomicin"],
        "Rifamycins (J04AB)": ["rifampicin"],
        "Polymyxins (J01XB)": ["colistin"],
    }
    mapping: dict[str, str] = {}
    for drug_class, drugs in groups.items():
        for drug in drugs:
            mapping[drug] = drug_class
    return mapping


def _exposure_normalize_drug_name(value: object) -> str:
    text = str(value or "").strip().lower()
    text = re.sub(r"\s*/\s*", "_", text)
    text = re.sub(r"[^a-z0-9]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_")
    aliases = {
        "co_trimoxazole": "trim_sulf",
        "trimethoprim_sulfamethoxazole": "trim_sulf",
        "tmp_smx": "trim_sulf",
        "quinupristin_dalfopristin": "quinu_dalfo",
        "imipenem_cilastatin": "imipenem_c",
        "fusidic_acid": "fusidic_a",
    }
    return aliases.get(text, text)


def _exposure_drug_class_map(agg: dict | None) -> tuple[dict[str, str], str]:
    mapping = _exposure_fallback_drug_class_map()
    source = "fallback drug-class map"
    rb = _comparison_drugs(agg.get("resistance_benchmarks", pd.DataFrame())) if agg is not None else pd.DataFrame()
    if rb is not None and not rb.empty and {"Drug", "Class"}.issubset(rb.columns):
        rb_mapping: dict[str, str] = {}
        for _, row in rb[["Drug", "Class"]].dropna().iterrows():
            drug = _exposure_normalize_drug_name(row["Drug"])
            drug_class = str(row["Class"]).strip()
            if drug and drug_class and drug_class.lower() not in {"nan", "none", "---"}:
                rb_mapping[drug] = drug_class
        if rb_mapping:
            mapping.update(rb_mapping)
            source = "resistance_benchmarks Drug/Class columns plus fallback drug-class map"
    return mapping, source


def _exposure_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    fig, ax = plt.subplots(figsize=(10, 3.8))
    ax.text(
        0.5,
        0.5,
        f"{_EXPOSURE_TITLE}\n\n{message}",
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize=10.5,
        color="#555",
        bbox=dict(boxstyle="round,pad=0.6", fc="#f5f5f5", ec="#bbb"),
    )
    ax.set_axis_off()
    fig.subplots_adjust(left=0.03, right=0.97, top=0.92, bottom=0.08)
    _save_figure(
        fig,
        out_dir,
        _EXPOSURE_STEM,
        _EXPOSURE_TITLE,
        message,
        [
            "Cells show the percentage distribution of active antibiotic exposure among people "
            "infected with each bacterium during the 2022-2025 calibration window. The numerator "
            "is summed currently_on_drug_by_bacteria_drug for each bacterium-drug pair, aggregated "
            "to drug class. This is not necessarily the drug prescribed specifically for that "
            "bacterium; it includes empiric therapy, targeted therapy, combination therapy, and "
            "bystander exposure from antibiotics used for other concurrent infections.",
            "Rows are normalised within bacterium and sum to 100% across displayed classes plus "
            "'Other classes'.",
        ],
        agg=agg,
        status="unavailable",
    )


def _exposure_detect_exposure_columns(
    columns: list[str],
    known_drugs: list[str],
) -> tuple[dict[tuple[str, str], str], str | None, str | None]:
    column_set = set(columns)
    wide: dict[tuple[str, str], str] = {}
    double_prefix = "currently_on_drug_by_bacteria_drug__"
    single_prefix = "currently_on_drug_by_bacteria_drug_"

    for col in columns:
        if not col.startswith(double_prefix):
            continue
        remainder = col[len(double_prefix):]
        if "__" not in remainder:
            continue
        bacterium, drug = remainder.split("__", 1)
        if bacterium and drug:
            wide[(bacterium, _exposure_normalize_drug_name(drug))] = col

    sorted_drugs = sorted(set(known_drugs), key=len, reverse=True)
    for col in columns:
        if not col.startswith(single_prefix) or col.startswith(double_prefix):
            continue
        remainder = col[len(single_prefix):]
        for drug in sorted_drugs:
            suffix = f"_{drug}"
            if remainder.endswith(suffix) and len(remainder) > len(suffix):
                bacterium = remainder[: -len(suffix)]
                wide[(bacterium, drug)] = col
                break

    legacy_matches = 0
    for bacterium in _F15_KNOWN_BACTERIA_SLUGS:
        for drug in sorted_drugs:
            col = f"{bacterium}_currently_on_drug_{drug}"
            if col in column_set:
                wide[(bacterium, drug)] = col
                legacy_matches += 1

    vector_col = (
        "currently_on_drug_by_bacteria_drug"
        if "currently_on_drug_by_bacteria_drug" in column_set
        else None
    )
    if wide:
        if legacy_matches:
            return wide, None, "<bacterium>_currently_on_drug_<drug> columns"
        return wide, None, "wide per-bacterium/per-drug columns"
    if vector_col:
        return {}, vector_col, "flat vector column"
    return {}, None, None


def _exposure_rows_from_simulation_csv(
    csv_path: Path,
    drug_class_map: dict[str, str],
    *, input_index: int = 0,
) -> tuple[list[dict[str, object]], str | None, set[str], str | None]:
    columns = _simulation_csv_column_names(csv_path)
    if columns is None:
        return [], f"{csv_path.name}: could not read simulation CSV header.", set(), None

    known_drugs = list(dict.fromkeys(_EXPOSURE_KNOWN_DRUG_SLUGS + sorted(drug_class_map)))
    wide_cols, vector_col, detection = _exposure_detect_exposure_columns(columns, known_drugs)
    if not wide_cols and vector_col is None:
        return [], f"{csv_path.name}: missing currently_on_drug_by_bacteria_drug columns.", set(), None

    optional = ["policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step"]
    wanted = set(optional)
    if wide_cols:
        wanted.update(wide_cols.values())
    elif vector_col is not None:
        wanted.add(vector_col)

    try:
        df = _read_csv_selected(csv_path, wanted)
    except (FileNotFoundError, ValueError, OSError) as exc:
        return [], f"{csv_path.name}: could not load Exposure diagnostic columns ({type(exc).__name__}).", set(), detection

    if "policy_option" in df.columns:
        policy = pd.to_numeric(df["policy_option"], errors="coerce")
        df = df[policy == 0].copy()

    df["simulation_year_for_f19"] = _simulation_year_series(df)
    df = df[(df["simulation_year_for_f19"] >= 2022.0) & (df["simulation_year_for_f19"] < 2026.0)].copy()
    if df.empty:
        return [], f"{csv_path.name}: no baseline-policy rows in 2022-2025.", set(), detection

    grouped = df.groupby("run_id", dropna=False) if "run_id" in df.columns else [(csv_path.stem, df)]
    rows: list[dict[str, object]] = []
    unmapped: set[str] = set()

    def _record_count(run_key: object, bacterium_slug: str, drug_slug: str, count: float) -> None:
        if drug_slug in TOPICAL_ONLY_DRUGS or not np.isfinite(count) or count <= 0.0:
            return
        drug_class = drug_class_map.get(drug_slug)
        if drug_class is None:
            drug_class = _EXPOSURE_OTHER_UNMAPPED_CLASS
            unmapped.add(drug_slug)
        rows.append({
            "source": csv_path.name,
            "input_index": input_index,
            "run": str(run_key),
            "bacterium_slug": bacterium_slug,
            "bacterium": _figure_15_bacterium_label(bacterium_slug),
            "drug": drug_slug,
            "drug_class": drug_class,
            "exposure_count": float(count),
            "detection": detection,
        })

    if wide_cols:
        for col in wide_cols.values():
            df[col] = pd.to_numeric(df[col], errors="coerce")
        for run_key, run_df in grouped:
            for (bacterium_slug, drug_slug), col in wide_cols.items():
                _record_count(run_key, bacterium_slug, drug_slug, float(run_df[col].sum(skipna=True)))
    elif vector_col is not None:
        parsed_lengths = [
            len(values)
            for values in (_figure_15_parse_vector_cell(value) for value in df[vector_col])
            if values
        ]
        if not parsed_lengths:
            return [], f"{csv_path.name}: Exposure diagnostic vector column contained no numeric values.", unmapped, detection
        vector_len = max(parsed_lengths)
        n_bacteria = len(_F15_KNOWN_BACTERIA_SLUGS)
        if vector_len % n_bacteria != 0:
            return (
                [],
                f"{csv_path.name}: Exposure diagnostic vector length {vector_len} is not divisible "
                f"by known bacteria count {n_bacteria}.",
                unmapped,
                detection,
            )
        n_drugs = vector_len // n_bacteria
        drug_slugs = list(_EXPOSURE_KNOWN_DRUG_SLUGS[:n_drugs])
        if n_drugs > len(drug_slugs):
            drug_slugs.extend(f"drug_{idx + 1}" for idx in range(len(drug_slugs), n_drugs))

        for run_key, run_df in grouped:
            sums = np.zeros(vector_len, dtype=float)
            for value in run_df[vector_col]:
                values = np.array(_figure_15_parse_vector_cell(value), dtype=float)
                values = _figure_15_extend_array(values, vector_len)
                sums += np.nan_to_num(values, nan=0.0)
            for bacterium_idx, bacterium_slug in enumerate(_F15_KNOWN_BACTERIA_SLUGS):
                offset = bacterium_idx * n_drugs
                for drug_idx, drug_slug in enumerate(drug_slugs):
                    _record_count(run_key, bacterium_slug, drug_slug, float(sums[offset + drug_idx]))

    return rows, None, unmapped, detection


def _exposure_activity_sort_values(csv_paths: list[Path]) -> dict[str, float]:
    rows: list[dict[str, object]] = []
    for csv_path in csv_paths:
        run_rows, _, _, _, _ = _figure_15_rows_from_simulation_csv(csv_path)
        rows.extend(run_rows)
    if not rows:
        return {}
    df = pd.DataFrame(rows)
    return (
        df.groupby("bacterium_slug")["mean_activity_r_percent"]
        .median()
        .dropna()
        .to_dict()
    )


def _compact_count(value: object) -> str:
    if value is None or pd.isna(value):
        return "-"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "-"
    abs_value = abs(value_f)
    if abs_value >= 1_000_000_000:
        return f"{value_f / 1_000_000_000:.2f}B"
    if abs_value >= 1_000_000:
        return f"{value_f / 1_000_000:.2f}M"
    if abs_value >= 1_000:
        return f"{value_f / 1_000:.1f}K"
    return f"{value_f:.0f}"


def make_exposure_diagnostic(
    csv_paths: list[Path],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    if not csv_paths:
        _exposure_placeholder(out_dir, agg, _EXPOSURE_REQUIRED_MESSAGE)
        return

    drug_class_map, class_mapping_source = _exposure_drug_class_map(agg)
    rows: list[dict[str, object]] = []
    problems = _paper_unmatched_snapshots(agg, len(csv_paths))
    unmapped: set[str] = set()
    detections: set[str] = set()

    for input_index, csv_path in enumerate(csv_paths):
        run_rows, problem, run_unmapped, detection = _exposure_rows_from_simulation_csv(
            csv_path,
            drug_class_map,
            input_index=input_index,
        )
        rows.extend(run_rows)
        unmapped.update(run_unmapped)
        if detection:
            detections.add(detection)
        if problem:
            problems.append(problem)

    if not rows:
        detail = _EXPOSURE_REQUIRED_MESSAGE
        if problems and not any("missing currently_on_drug_by_bacteria_drug" in p for p in problems):
            detail = " ".join(problems)
        _exposure_placeholder(out_dir, agg, escape(detail))
        return

    count_df = pd.DataFrame(rows)
    class_counts = (
        count_df.groupby(["input_index", "run", "bacterium_slug", "bacterium", "drug_class"], as_index=False)
        ["exposure_count"]
        .sum()
    )
    class_totals = class_counts.groupby("drug_class")["exposure_count"].sum().sort_values(ascending=False)
    top_classes = [
        cls
        for cls in class_totals.index.tolist()
        if cls != _EXPOSURE_OTHER_CLASSES
    ][: _EXPOSURE_MAX_DISPLAY_CLASSES]
    if len(class_totals) > len(top_classes):
        display_classes = top_classes + [_EXPOSURE_OTHER_CLASSES]
    else:
        display_classes = top_classes

    class_counts["display_class"] = np.where(
        class_counts["drug_class"].isin(top_classes),
        class_counts["drug_class"],
        _EXPOSURE_OTHER_CLASSES,
    )
    display_counts = (
        class_counts.groupby(
            ["input_index", "run", "bacterium_slug", "bacterium", "display_class"],
            as_index=False,
        )["exposure_count"]
        .sum()
    )
    display_counts["denominator"] = display_counts.groupby(
        ["input_index", "run", "bacterium_slug"]
    )["exposure_count"].transform("sum")
    display_counts = display_counts[display_counts["denominator"] > 0.0].copy()
    display_counts["share_percent"] = (
        100.0 * display_counts["exposure_count"] / display_counts["denominator"]
    )

    summary = (
        display_counts.groupby(["bacterium_slug", "bacterium", "display_class"], as_index=False)
        .agg(share_percent=("share_percent", "median"))
    )
    row_totals = summary.groupby("bacterium_slug")["share_percent"].transform("sum")
    summary["share_percent"] = np.where(
        row_totals > 0.0,
        100.0 * summary["share_percent"] / row_totals,
        summary["share_percent"],
    )

    denominators = (
        display_counts[["input_index", "run", "bacterium_slug", "bacterium", "denominator"]]
        .drop_duplicates()
        .groupby(["bacterium_slug", "bacterium"], as_index=False)
        .agg(denominator_median=("denominator", "median"))
    )
    activity_sort = _exposure_activity_sort_values(csv_paths)
    if activity_sort:
        denominators["_sort_activity"] = denominators["bacterium_slug"].map(activity_sort)
        denominators = denominators.sort_values(
            ["_sort_activity", "denominator_median"],
            ascending=[True, False],
            na_position="last",
        )
    else:
        denominators = denominators.sort_values("denominator_median", ascending=False)
    bacteria_order = denominators["bacterium_slug"].tolist()

    pivot = (
        summary.pivot(index="bacterium_slug", columns="display_class", values="share_percent")
        .reindex(index=bacteria_order, columns=display_classes)
        .fillna(0.0)
    )
    labels = (
        denominators.set_index("bacterium_slug")
        .reindex(bacteria_order)["bacterium"]
        .fillna(pd.Series(bacteria_order, index=bacteria_order))
        .tolist()
    )
    class_labels = [_F2_CLASS_SHORT.get(cls, cls) for cls in display_classes]

    fig_width = max(10.5, 3.5 + 0.62 * len(display_classes))
    fig_height = max(6.0, 2.2 + 0.34 * len(bacteria_order))
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    matrix = pivot.to_numpy(dtype=float)
    observed_max = float(np.nanmax(matrix)) if matrix.size else 0.0
    vmax = min(100.0, max(10.0, math.ceil(observed_max / 5.0) * 5.0)) if observed_max > 0 else 100.0
    im = ax.imshow(matrix, aspect="auto", cmap="YlGnBu", vmin=0.0, vmax=vmax)
    cbar = fig.colorbar(im, ax=ax, fraction=0.028, pad=0.015)
    cbar.set_label("Share of antibiotic exposure while infected (%)", fontsize=9)
    ax.set_xticks(np.arange(len(display_classes)))
    ax.set_xticklabels(class_labels, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(np.arange(len(bacteria_order)))
    ax.set_yticklabels(labels, fontsize=7.5, fontstyle="italic")
    ax.set_xlabel("Drug class", fontsize=10)
    ax.set_ylabel("Bacterium", fontsize=10)
    ax.set_title(_EXPOSURE_TITLE, fontsize=10.5, fontweight="bold", pad=10)
    ax.set_xticks(np.arange(-0.5, len(display_classes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(bacteria_order), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.45)
    ax.tick_params(which="minor", bottom=False, left=False)
    fig.tight_layout()

    top_by_bacterium = (
        summary.sort_values("share_percent", ascending=False)
        .groupby(["bacterium_slug", "bacterium"], as_index=False)
        .first()[["bacterium_slug", "display_class", "share_percent"]]
        .rename(columns={"display_class": "top_class", "share_percent": "top_share"})
    )
    nonzero_counts = (
        summary[summary["share_percent"] > 0.0]
        .groupby("bacterium_slug")["display_class"]
        .nunique()
        .rename("nonzero_classes")
        .reset_index()
    )
    table_df = (
        denominators.merge(top_by_bacterium, on="bacterium_slug", how="left")
        .merge(nonzero_counts, on="bacterium_slug", how="left")
    )
    denom_table = pd.DataFrame({
        "Bacterium": table_df["bacterium"],
        "Total antibiotic-exposure denominator": table_df["denominator_median"].map(_compact_count),
        "Top drug class": table_df["top_class"].fillna("-"),
        "Top drug-class share (%)": table_df["top_share"].map(
            lambda v: f"{float(v):.1f}" if pd.notna(v) and np.isfinite(float(v)) else "-"
        ),
        "Number of displayed classes with nonzero exposure": table_df["nonzero_classes"].fillna(0).astype(int),
    })
    extra_html = "<h2>Exposure diagnostic Denominator Table</h2>\n" + _html_table(denom_table)

    n_runs = int(display_counts[["input_index", "run"]].drop_duplicates().shape[0])
    footnotes = [
        "Cells show the percentage distribution of active antibiotic exposure among people "
        "infected with each bacterium during the 2022-2025 calibration window. The numerator "
        "is summed currently_on_drug_by_bacteria_drug for each bacterium-drug pair, aggregated "
        "to drug class. This is not necessarily the drug prescribed specifically for that "
        "bacterium; it includes empiric therapy, targeted therapy, combination therapy, and "
        "bystander exposure from antibiotics used for other concurrent infections.",
        "Rows are normalised within bacterium and sum to 100% across displayed classes plus "
        "'Other classes'.",
        f"Values are median within-bacterium class shares across {n_runs} simulation run"
        f"{'s' if n_runs > 1 else ''}; exposure counts are summed first within each run, "
        "then converted to percentages.",
        "Drug-to-class mapping source: " + class_mapping_source + ".",
    ]
    if detections:
        footnotes.append("Exposure columns detected as: " + "; ".join(sorted(detections)) + ".")
    if activity_sort:
        footnotes.append("Rows are sorted by Figure 11 retained activity, lowest first.")
    else:
        footnotes.append("Rows are sorted by median antibiotic-exposure denominator, highest first.")
    if unmapped:
        footnotes.append("Unmapped drugs assigned to 'Other / unmapped': " + ", ".join(sorted(unmapped)) + ".")
    if len(class_totals) > len(top_classes):
        collapsed = [cls for cls in class_totals.index if cls not in top_classes]
        footnotes.append("Collapsed into 'Other classes': " + ", ".join(collapsed) + ".")

    if problems:
        footnotes.append("Parser notes: " + escape(" ".join(problems[:3])))

    _save_figure(
        fig,
        out_dir,
        _EXPOSURE_STEM,
        _EXPOSURE_TITLE,
        "Heatmap of antibiotic exposure distribution among infected people, normalised "
        "within each bacterium.",
        footnotes,
        agg=agg if not problems else None,
        status="partial" if problems else None,
        extra_html=extra_html,
    )


# ---------------------------------------------------------------------------
# Figure S8 and the accompanying infection outcomes table
# ---------------------------------------------------------------------------

_S8_TITLE = "Supplementary Figure S8. Infection outcome pathway by bacterium, 2022\u20132025"
_S8_STEM = _report_stem("make_supplementary_figure_s8_infection_outcome_pathway")
_ST1_REQUIRED_VECTOR_COLUMNS = [
    "infection_acquisition_events_by_bacteria",
    "active_infection_days_by_bacteria",
    "antibiotic_exposed_infection_days_by_bacteria",
    "effective_antibiotic_exposed_infection_days_by_bacteria",
    "infection_resolution_count_by_bacteria",
    "infection_death_count_by_bacteria",
]
_ST1_REQUIRED_SEPSIS_COLUMNS = [
    f"{slug}_sepsis_onset_events" for slug in _F15_KNOWN_BACTERIA_SLUGS
]
_ST1_OPTIONAL_VECTOR_COLUMNS = [
    "drug_failure_count_by_bacteria",
]
# Counts are summed as floats, which hold every whole number below this limit exactly.
_ST1_EXACT_COUNT_LIMIT = float(2**53)
_ST1_REQUIRED_MESSAGE = (
    "Supplementary Figure S8 requires aggregate per-bacterium vector columns in "
    "simulation_summary_*.csv: " + ", ".join(_ST1_REQUIRED_VECTOR_COLUMNS) + ", and one "
    "sepsis_onset_events column for each bacterium. "
    "The optional drug_failure_count_by_bacteria column is used for the treatment-failure panel "
    "when available."
)


def _st1_checked_counts(values: np.ndarray, label: str) -> np.ndarray:
    """Accept whole counts that floats hold exactly. A damaged value is never a zero."""
    if (
        not np.isfinite(values).all()
        or (values < 0.0).any()
        or (values != np.floor(values)).any()
        or (values >= _ST1_EXACT_COUNT_LIMIT).any()
    ):
        raise ValueError(
            f"{label} requires whole counts below 2^53, including their sum over the selected rows"
        )
    return values


def _st1_sum_vector_column(run_df: pd.DataFrame, column: str, target_len: int) -> np.ndarray:
    """Sum one per-bacterium count vector over the selected rows."""
    totals = np.zeros(target_len, dtype=float)
    for value in run_df[column]:
        values = np.array(_figure_15_parse_vector_cell(value), dtype=float)
        if len(values) != target_len:
            raise ValueError(f"{column} requires {target_len} values on every selected row")
        totals += _st1_checked_counts(values, column)
    return _st1_checked_counts(totals, column)


def _st1_sum_count_columns(run_df: pd.DataFrame, columns: list[str]) -> np.ndarray:
    """Sum one scalar count column per bacterium over the selected rows."""
    totals = np.zeros(len(columns), dtype=float)
    for index, column in enumerate(columns):
        values = pd.to_numeric(run_df[column], errors="coerce").to_numpy(dtype=float)
        totals[index] = _st1_checked_counts(values, column).sum()
        _st1_checked_counts(totals[index : index + 1], column)
    return totals


def _st1_rate_per_1000(numerator: float, denominator: float) -> float:
    if not np.isfinite(denominator) or denominator <= 0.0:
        return np.nan
    return 1000.0 * numerator / denominator


def _st1_percent(numerator: float, denominator: float) -> float:
    if not np.isfinite(denominator) or denominator <= 0.0:
        return np.nan
    return 100.0 * numerator / denominator


def _st1_reliability_flags(
    new_infections: float,
    treated_days: float,
    sepsis_onsets: float,
    deaths: float,
) -> str:
    flags: list[str] = []
    if not np.isfinite(new_infections) or new_infections < 100:
        flags.append("low infection denominator")
    if not np.isfinite(treated_days) or treated_days < 100:
        flags.append("low treated denominator")
    if not np.isfinite(sepsis_onsets) or sepsis_onsets < 20:
        flags.append("low sepsis count")
    if not np.isfinite(deaths) or deaths < 20:
        flags.append("low death count")
    if flags:
        flags.append("unstable rate")
    return "; ".join(flags)


def _st1_rows_from_simulation_csv(
    csv_path: Path, *, input_index: int = 0,
) -> tuple[list[dict[str, object]], str | None]:
    header = _simulation_csv_column_names(csv_path)
    if header is None:
        return [], f"{csv_path.name}: unable to read simulation summary CSV header."

    available = set(header)
    required = [*_ST1_REQUIRED_VECTOR_COLUMNS, *_ST1_REQUIRED_SEPSIS_COLUMNS]
    missing = [column for column in required if column not in available]
    if missing:
        more = f" and {len(missing) - 4} more" if len(missing) > 4 else ""
        return [], f"{csv_path.name}: missing columns {', '.join(missing[:4])}{more}."
    drug_failure_available = "drug_failure_count_by_bacteria" in available

    optional = ["policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step"]
    usecols = [
        column
        for column in required + _ST1_OPTIONAL_VECTOR_COLUMNS + optional
        if column in available
    ]
    try:
        df = _read_csv_selected(csv_path, usecols)
    except (ValueError, OSError) as exc:
        return [], f"{csv_path.name}: unable to load Supplementary Figure S8 columns ({exc})."

    if "policy_option" in df.columns:
        df = df[pd.to_numeric(df["policy_option"], errors="coerce") == 0].copy()
    df["st1_year"] = _simulation_year_series(df)
    df = df[(df["st1_year"] >= 2022.0) & (df["st1_year"] < 2026.0)].copy()
    if df.empty:
        return [], f"{csv_path.name}: no baseline-policy rows in 2022-2025."
    # Each repeat has its own CSV. Two run IDs in one file are mixed rows, not two runs.
    if "run_id" in df.columns and df["run_id"].nunique(dropna=False) != 1:
        return [], f"{csv_path.name}: expected one run ID across the baseline rows of 2022-2025."

    grouped = df.groupby("run_id", dropna=False) if "run_id" in df.columns else [(csv_path.stem, df)]
    target_len = len(_F15_KNOWN_BACTERIA_SLUGS)
    rows: list[dict[str, object]] = []

    for run_key, run_df in grouped:
        try:
            totals = {
                column: _st1_sum_vector_column(run_df, column, target_len)
                for column in _ST1_REQUIRED_VECTOR_COLUMNS
            }
            totals["sepsis_onset_events_by_bacteria"] = _st1_sum_count_columns(
                run_df,
                _ST1_REQUIRED_SEPSIS_COLUMNS,
            )
            if drug_failure_available:
                totals["drug_failure_count_by_bacteria"] = _st1_sum_vector_column(
                    run_df,
                    "drug_failure_count_by_bacteria",
                    target_len,
                )
            else:
                totals["drug_failure_count_by_bacteria"] = np.full(target_len, np.nan)
        except ValueError as exc:
            return [], f"{csv_path.name}: {exc}."

        for b_idx, slug in enumerate(_F15_KNOWN_BACTERIA_SLUGS):
            new_infections = float(totals["infection_acquisition_events_by_bacteria"][b_idx])
            active_days = float(totals["active_infection_days_by_bacteria"][b_idx])
            treated_days = float(totals["antibiotic_exposed_infection_days_by_bacteria"][b_idx])
            effective_days = float(
                totals["effective_antibiotic_exposed_infection_days_by_bacteria"][b_idx]
            )
            resolutions = float(totals["infection_resolution_count_by_bacteria"][b_idx])
            sepsis_onsets = float(totals["sepsis_onset_events_by_bacteria"][b_idx])
            deaths = float(totals["infection_death_count_by_bacteria"][b_idx])
            drug_failures = float(totals["drug_failure_count_by_bacteria"][b_idx])

            rows.append({
                "source": csv_path.name,
                "input_index": input_index,
                "run": str(run_key),
                "bacterium_slug": slug,
                "bacterium": _figure_15_bacterium_label(slug),
                "new_active_infections": new_infections,
                "active_infection_days": active_days,
                "treated_infection_days": treated_days,
                "treated_infection_percent": _st1_percent(treated_days, active_days),
                "effective_treated_infection_days": effective_days,
                "effective_treated_percent": _st1_percent(effective_days, treated_days),
                "infection_resolutions": resolutions,
                "resolution_rate_per_1000": _st1_rate_per_1000(resolutions, new_infections),
                "drug_failure_events": drug_failures,
                "drug_failure_available": drug_failure_available,
                "drug_failure_rate_per_1000_treated_days": _st1_rate_per_1000(
                    drug_failures,
                    treated_days,
                ),
                "sepsis_onsets": sepsis_onsets,
                "sepsis_rate_per_1000": _st1_rate_per_1000(sepsis_onsets, new_infections),
                "infection_deaths": deaths,
                "fatality_per_1000": _st1_rate_per_1000(deaths, new_infections),
            })

    if not rows:
        return [], f"{csv_path.name}: Supplementary Figure S8 columns contained no usable values."
    return rows, None


def _st1_format_count(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{int(np.rint(value_f)):,}"


def _st1_format_percent(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{value_f:.1f}"


def _st1_format_rate(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{value_f:.2f}" if abs(value_f) < 10 else f"{value_f:.1f}"


def _st1_build_summary(rows: list[dict[str, object]]) -> tuple[pd.DataFrame, int]:
    if not rows:
        return pd.DataFrame(), 0
    df = pd.DataFrame(rows)
    n_runs = int(df[["input_index", "run"]].drop_duplicates().shape[0])
    summary = (
        df.groupby(["bacterium_slug", "bacterium"], as_index=False)
        .agg(
            new_active_infections=("new_active_infections", "median"),
            active_infection_days=("active_infection_days", "median"),
            treated_infection_days=("treated_infection_days", "median"),
            treated_infection_percent=("treated_infection_percent", "median"),
            effective_treated_infection_days=("effective_treated_infection_days", "median"),
            effective_treated_percent=("effective_treated_percent", "median"),
            infection_resolutions=("infection_resolutions", "median"),
            resolution_rate_per_1000=("resolution_rate_per_1000", "median"),
            drug_failure_events=("drug_failure_events", "median"),
            drug_failure_available=("drug_failure_available", "any"),
            drug_failure_rate_per_1000_treated_days=(
                "drug_failure_rate_per_1000_treated_days",
                "median",
            ),
            sepsis_onsets=("sepsis_onsets", "median"),
            sepsis_rate_per_1000=("sepsis_rate_per_1000", "median"),
            infection_deaths=("infection_deaths", "median"),
            fatality_per_1000=("fatality_per_1000", "median"),
        )
    )
    summary["reliability_flag"] = summary.apply(
        lambda row: _st1_reliability_flags(
            float(row["new_active_infections"]),
            float(row["treated_infection_days"]),
            float(row["sepsis_onsets"]),
            float(row["infection_deaths"]),
        ),
        axis=1,
    )
    summary = summary.sort_values(
        ["infection_deaths", "new_active_infections"],
        ascending=[False, False],
    ).reset_index(drop=True)
    return summary, n_runs


def _st1_detail_table_from_summary(summary: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame({
        "Bacterium": summary["bacterium"],
        "Infection acquisition events": summary["new_active_infections"].map(_st1_format_count),
        "Active infection-days": summary["active_infection_days"].map(_st1_format_count),
        "Treated infection-days": summary["treated_infection_days"].map(_st1_format_count),
        "Treated infection-days (% of active)": summary["treated_infection_percent"].map(_st1_format_percent),
        "Effective treated infection-days": summary["effective_treated_infection_days"].map(_st1_format_count),
        "Effective treated infection-days (% of treated)": summary["effective_treated_percent"].map(_st1_format_percent),
        "Infection resolutions": summary["infection_resolutions"].map(_st1_format_count),
        "Resolution rate per 1,000 acquisition events": summary["resolution_rate_per_1000"].map(_st1_format_rate),
        "Drug / treatment failure events": summary["drug_failure_events"].map(_st1_format_count),
        "Failure rate per 1,000 treated infection-days": summary[
            "drug_failure_rate_per_1000_treated_days"
        ].map(_st1_format_rate),
        "Sepsis onsets": summary["sepsis_onsets"].map(_st1_format_count),
        "Sepsis onset rate per 1,000 acquisition events": summary["sepsis_rate_per_1000"].map(_st1_format_rate),
        "Infection deaths": summary["infection_deaths"].map(_st1_format_count),
        "Infection fatality per 1,000 acquisition events": summary["fatality_per_1000"].map(_st1_format_rate),
        "Reliability flag": summary["reliability_flag"],
    })


def _s8_reliability_legend_html() -> str:
    legend = pd.DataFrame({
        "Reliability flag": [
            "low infection denominator",
            "low treated denominator",
            "low sepsis count",
            "low death count",
            "unstable rate",
        ],
        "Meaning": [
            "Fewer than 100 acquisition events in the run-level median denominator.",
            "Fewer than 100 treated infection-days in the run-level median denominator.",
            "Fewer than 20 sepsis-onset events in the run-level median numerator.",
            "Fewer than 20 infection-death events in the run-level median numerator.",
            "At least one small-count flag applies; pathway rates should be interpreted cautiously.",
        ],
    })
    return "<h2>Reliability flag legend</h2>\n" + _html_table(legend)


def _s8_placeholder(
    out_dir: Path,
    agg: dict | None,
    message: str,
    problems: list[str] | None = None,
) -> dict[str, object]:
    fig, ax = plt.subplots(figsize=(10.5, 3.8))
    ax.text(
        0.5,
        0.5,
        f"{_S8_TITLE}\n\n{message}",
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize=10.2,
        color="#555",
        bbox=dict(boxstyle="round,pad=0.6", fc="#f5f5f5", ec="#bbb"),
        wrap=True,
    )
    ax.set_axis_off()
    fig.subplots_adjust(left=0.03, right=0.97, top=0.88, bottom=0.08)

    required = pd.DataFrame({
        "Required simulation_summary field": [
            *_ST1_REQUIRED_VECTOR_COLUMNS,
            "{bacterium}_sepsis_onset_events (one column for each bacterium)",
        ],
    })
    extra_html = (
        "<p class='note'>The pathway chart and detailed table require the following aggregate fields.</p>\n"
        "<h2>Required fields</h2>\n"
        + _html_table(required)
    )
    if problems:
        extra_html += "<h2>Parser notes</h2>\n<ul>\n"
        for problem in problems[:10]:
            extra_html += f"<li>{escape(problem)}</li>\n"
        extra_html += "</ul>\n"

    _save_figure(
        fig,
        out_dir,
        _S8_STEM,
        _S8_TITLE,
        message,
        [],
        agg=agg,
        extra_html=extra_html,
        status="unavailable",
    )
    return {"generated": "placeholder", "bacteria_included": 0, "n_runs": 0}


def _s8_apply_count_axis(ax: "plt.Axes", values: pd.Series | np.ndarray) -> None:
    finite = [
        float(value)
        for value in pd.Series(values).dropna().to_numpy(dtype=float)
        if np.isfinite(float(value)) and float(value) > 0.0
    ]
    if not finite:
        ax.set_xlim(0, 1)
        return
    max_value = max(finite)
    min_value = min(finite)
    if max_value / max(min_value, 1.0) >= 100.0:
        ax.set_xscale("symlog", linthresh=max(1.0, min_value))
    ax.set_xlim(0, max_value * 1.18)


def _s8_plot_rate_panel(
    ax: "plt.Axes",
    y: np.ndarray,
    values: pd.Series,
    title: str,
    color: str,
    xlabel: str,
) -> None:
    numeric = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    mask = np.isfinite(numeric)
    if mask.any():
        ax.scatter(
            numeric[mask],
            y[mask],
            s=20,
            color=color,
            edgecolors="white",
            linewidths=0.35,
            # Keep the whole marker visible when a rate is zero.
            clip_on=False,
            zorder=3,
        )
        ax.set_xlim(0, max(1.0, float(np.nanmax(numeric[mask])) * 1.15))
    else:
        ax.text(
            0.5,
            0.5,
            "No usable values",
            ha="center",
            va="center",
            transform=ax.transAxes,
            fontsize=8.2,
            color="#555",
        )
        ax.set_xlim(0, 1)
    ax.set_title(title, loc="left", fontsize=9.2, fontweight="bold")
    ax.set_xlabel(xlabel, fontsize=8.1)
    ax.grid(axis="x", linewidth=0.35, alpha=0.45)
    ax.spines[["top", "right"]].set_visible(False)


def make_supplementary_figure_s8_infection_outcome_pathway(
    csv_paths: list[Path],
    out_dir: Path,
    agg: dict | None = None,
) -> dict[str, object]:
    if not csv_paths:
        print("  Supplementary Figure S8: unavailable (no simulation summary CSV with the required columns).")
        return _s8_placeholder(
            out_dir,
            agg,
            _ST1_REQUIRED_MESSAGE,
            ["No matching simulation_summary_*.csv file with all required columns was found."],
        )

    rows: list[dict[str, object]] = []
    problems = _paper_unmatched_snapshots(agg, len(csv_paths))
    for input_index, csv_path in enumerate(csv_paths):
        run_rows, problem = _st1_rows_from_simulation_csv(csv_path, input_index=input_index)
        rows.extend(run_rows)
        if problem:
            problems.append(problem)

    if not rows:
        print("  Supplementary Figure S8: placeholder (no usable rows).")
        return _s8_placeholder(out_dir, agg, _ST1_REQUIRED_MESSAGE, problems)

    summary, n_runs = _st1_build_summary(rows)
    if summary.empty:
        print("  Supplementary Figure S8: placeholder (empty pathway summary).")
        return _s8_placeholder(out_dir, agg, _ST1_REQUIRED_MESSAGE, problems)

    table = _st1_detail_table_from_summary(summary)
    has_drug_failure = bool(summary["drug_failure_available"].any())
    plot = summary.reset_index(drop=True)
    y = np.arange(len(plot))
    fig_height = max(8.5, 2.2 + 0.25 * len(plot))
    fig, axes = plt.subplots(
        1,
        5,
        figsize=(18.2, fig_height),
        sharey=True,
        gridspec_kw={"width_ratios": [1.1, 1.35, 1.05, 1.0, 1.0], "wspace": 0.1},
    )

    axes[0].barh(y, plot["new_active_infections"].to_numpy(dtype=float), height=0.58, color="#4E79A7", alpha=0.85)
    axes[0].set_title("A. Infection acquisition events", loc="left", fontsize=9.2, fontweight="bold")
    axes[0].set_xlabel("Raw simulated n", fontsize=8.1)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(plot["bacterium"].values, fontsize=6.5, fontstyle="italic")
    axes[0].invert_yaxis()
    _s8_apply_count_axis(axes[0], plot["new_active_infections"])
    axes[0].grid(axis="x", linewidth=0.35, alpha=0.45)
    axes[0].spines[["top", "right"]].set_visible(False)

    treated_pct = plot["treated_infection_percent"].to_numpy(dtype=float)
    effective_pct = plot["effective_treated_percent"].to_numpy(dtype=float)
    for idx, (treated, effective) in enumerate(zip(treated_pct, effective_pct)):
        if np.isfinite(treated) and np.isfinite(effective):
            axes[1].plot([treated, effective], [idx, idx], color="#b0bec5", linewidth=0.75, zorder=1)
    treated_mask = np.isfinite(treated_pct)
    effective_mask = np.isfinite(effective_pct)
    axes[1].scatter(
        treated_pct[treated_mask],
        y[treated_mask] - 0.09,
        s=18,
        color="#59A14F",
        edgecolors="white",
        linewidths=0.3,
        label="Treated / active",
        clip_on=False,
        zorder=3,
    )
    axes[1].scatter(
        effective_pct[effective_mask],
        y[effective_mask] + 0.09,
        s=18,
        color="#F28E2B",
        edgecolors="white",
        linewidths=0.3,
        label="Effective / treated",
        clip_on=False,
        zorder=3,
    )
    max_pct = np.nanmax([np.nanmax(treated_pct) if treated_mask.any() else 0, np.nanmax(effective_pct) if effective_mask.any() else 0])
    axes[1].set_xlim(0, max(100.0, float(max_pct) * 1.08))
    axes[1].set_title("B. Treatment exposure and effectiveness", loc="left", fontsize=9.2, fontweight="bold")
    axes[1].set_xlabel("% of denominator days", fontsize=8.1)
    axes[1].grid(axis="x", linewidth=0.35, alpha=0.45)
    axes[1].legend(fontsize=6.8, frameon=False, loc="lower right")
    axes[1].spines[["top", "right"]].set_visible(False)

    if has_drug_failure:
        _s8_plot_rate_panel(
            axes[2],
            y,
            plot["drug_failure_rate_per_1000_treated_days"],
            "C. Treatment failure",
            "#E15759",
            "Events per 1,000 treated infection-days",
        )
    else:
        axes[2].text(
            0.5,
            0.5,
            "drug_failure_count_by_bacteria\nwas not available",
            ha="center",
            va="center",
            transform=axes[2].transAxes,
            fontsize=8.2,
            color="#555",
            bbox=dict(boxstyle="round,pad=0.4", fc="#f5f5f5", ec="#bbb"),
        )
        axes[2].set_title("C. Treatment failure", loc="left", fontsize=9.2, fontweight="bold")
        axes[2].set_xlabel("Unavailable", fontsize=8.1)
        axes[2].set_xlim(0, 1)
        axes[2].spines[["top", "right"]].set_visible(False)

    _s8_plot_rate_panel(
        axes[3],
        y,
        plot["sepsis_rate_per_1000"],
        "D. Sepsis onset",
        "#B07AA1",
        "Onsets per 1,000 acquisition events",
    )
    _s8_plot_rate_panel(
        axes[4],
        y,
        plot["fatality_per_1000"],
        "E. Infection fatality",
        "#7F3C8D",
        "Deaths per 1,000 acquisition events",
    )
    for ax in axes[1:]:
        ax.tick_params(axis="y", left=False, labelleft=False)
    fig.suptitle(_S8_TITLE, fontsize=11, fontweight="bold", y=0.995)
    fig.subplots_adjust(left=0.16, right=0.995, top=0.955, bottom=0.065, wspace=0.12)

    extra_html = (
        "<p class='note'>The table below the figure lists the counts and rates for each bacterium.</p>\n"
        "<p class='note'>Panel A provides denominator context for the pathway rates in this figure. "
        "Supplementary Figure S6 focuses specifically on serious-R denominators, and "
        "Figure 13 shows modelled annual infection incidence by bacterium.</p>\n"
        "<h2>Detailed infection outcome table</h2>\n"
        + _html_table(table)
        + _s8_reliability_legend_html()
    )
    note = (
        "Integrated pathway view of baseline-policy infection outcomes by bacterium; rows are sorted "
        "by median infection deaths, then median acquisition events."
    )
    footnotes = [
        "Values summarise baseline-policy infection outcomes by bacterium in the 2022-2025 window.",
        "Counts are raw simulated counts unless otherwise stated.",
        "Rates are calculated from summed run-level numerators and denominators over the window.",
        "Treatment exposure is counted while a person is infected with the bacterium and may include empiric therapy, targeted therapy, combination therapy, and bystander antibiotic exposure. It is recorded on any day with a positive residual antibiotic level, not only during a current course.",
        "Effective treated infection-days are treated infection-days on which the highest per-drug applied activity against the bacterium is at least 0.500.",
        "Treated infection-days are observed during the day and active infection-days at the end of the day, so the treated share of active infection-days is approximate.",
        "Resolutions include episodes that clear after fading to or below the active threshold. Deaths are excluded.",
        "Sepsis onsets are counted per organism. From Stage 4C(i), a return within the same "
        "infection after one clear day continues the earlier episode. Two consecutive clear "
        "days allow a new episode.",
        "Deaths are counted per pathogen involved; in polymicrobial cases, the same death can appear under more than one bacterium.",
        "Drug / treatment failure events use the existing model-defined failure-event semantics.",
        "Reliability flags mark small denominators and unstable rates.",
        f"Metrics are calculated within each run first and displayed as medians across {n_runs} simulation run{'s' if n_runs != 1 else ''}.",
        "Source: existing simulation_summary_*.csv aggregate columns only. No event-level or supplementary-output CSV file is required or produced.",
    ]
    if not has_drug_failure:
        footnotes.append("drug_failure_count_by_bacteria was unavailable, so Panel C and failure-rate table cells are placeholders.")
    if problems:
        footnotes.append(
            "Some simulation summary CSVs were skipped: " + escape(" ".join(problems[:3]))
        )

    # A skipped CSV makes the run count in the shared run details wrong for this page.
    _save_figure(
        fig,
        out_dir,
        _S8_STEM,
        _S8_TITLE,
        note,
        footnotes,
        agg=agg if not problems else None,
        extra_html=extra_html,
        status=None if has_drug_failure and not problems else "partial",
    )
    print(
        "  Supplementary Figure S8: real data; "
        f"{len(summary)} bacterium row{'s' if len(summary) != 1 else ''} from "
        f"{n_runs} run{'s' if n_runs != 1 else ''}; "
        f"drug-failure panel {'available' if has_drug_failure else 'placeholder'}."
    )
    return {
        "generated": "real data",
        "bacteria_included": int(len(summary)),
        "n_runs": n_runs,
        "drug_failure_available": has_drug_failure,
    }


# ---------------------------------------------------------------------------
# Supplementary Table S2. Detailed bacterium-drug resistance benchmarks
# ---------------------------------------------------------------------------

_ST2_TITLE = "Supplementary Table S2. Review-informed resistance estimates by bacterium and drug, 2022\u20132025"
_ST2_STEM = _report_stem("make_supplementary_table_s2_resistance_benchmarks")
_ST2_REQUIRED_COLUMNS = [
    "Bacteria",
    "Drug",
    "Class",
    "Inf sim (%)",
    "Inf target (%)",
    "Avg sim (%)",
    "Avg target (%)",
    "Micro sim (%)",
    "Inf days",
    "Res days",
    "Carrier days",
    "Flags",
]
_ST2_PLACEHOLDER_MESSAGE = (
    "Supplementary Table S2 requires the 'Resistance Benchmarks (percent resistant)' table "
    "in calibration_summary_*.txt, including Bacteria, Drug, Class, Inf sim (%), Inf target (%), "
    "Avg sim (%), Avg target (%), Micro sim (%), Inf days, Res days, Carrier days, and Flags."
)
_ST2_MISSING_SENTINELS = {"", "-", "---", "\u2014", "NaN", "nan", "N/A", "None", "none"}


def _st2_numeric(value: object) -> float:
    if value is None:
        return np.nan
    if isinstance(value, (int, float, np.integer, np.floating)):
        value_f = float(value)
        return value_f if np.isfinite(value_f) else np.nan
    text = str(value).strip()
    if text in _ST2_MISSING_SENTINELS:
        return np.nan
    text = text.replace(",", "").replace("%", "")
    try:
        value_f = float(text)
    except ValueError:
        return np.nan
    return value_f if np.isfinite(value_f) else np.nan


def _st2_text(value: object) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and np.isnan(value):
        return ""
    text = str(value).strip()
    if text in _ST2_MISSING_SENTINELS:
        return ""
    return text


def _st2_numeric_values(values: pd.Series) -> np.ndarray:
    arr = np.array([_st2_numeric(value) for value in values], dtype=float)
    return arr[np.isfinite(arr)]


def _st2_first_nonmissing(values: pd.Series) -> float:
    arr = _st2_numeric_values(values)
    if arr.size == 0:
        return np.nan
    return float(arr[0])


def _st2_target_inconsistent(values: pd.Series) -> bool:
    arr = _st2_numeric_values(values)
    if arr.size <= 1:
        return False
    return bool(np.nanmax(arr) - np.nanmin(arr) > 1e-9)


def _st2_median(values: pd.Series) -> float:
    arr = _st2_numeric_values(values)
    if arr.size == 0:
        return np.nan
    # With one observation, both the median and the bounds below are that
    # observation. Leave signed zeros to NumPy so formatting stays identical.
    if arr.size == 1 and not np.signbit(arr[0]):
        return float(arr[0])
    return float(np.nanmedian(arr))


def _st2_interval(values: pd.Series) -> tuple[float, float, float]:
    """Calculate the median and both bounds from the same finite observations."""
    arr = _st2_numeric_values(values)
    if arr.size == 0:
        return np.nan, np.nan, np.nan
    if arr.size == 1 and not np.signbit(arr[0]):
        return (float(arr[0]),) * 3
    return float(np.nanmedian(arr)), float(np.nanpercentile(arr, 5)), float(np.nanpercentile(arr, 95))


def _st2_delta(sim_value: float, target_value: float) -> float:
    if not np.isfinite(sim_value) or not np.isfinite(target_value):
        return np.nan
    return float(sim_value - target_value)


def _st2_format_number(value: object, decimals: int = 2) -> str:
    value_f = _st2_numeric(value)
    if not np.isfinite(value_f):
        return "\u2014"
    if abs(value_f) >= 10_000:
        return f"{value_f:,.0f}"
    return f"{value_f:.{decimals}f}"


def _st2_format_count(value: object) -> str:
    value_f = _st2_numeric(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{int(np.rint(value_f)):,}"


def _st2_format_interval(lo: object, hi: object) -> str:
    lo_f = _st2_numeric(lo)
    hi_f = _st2_numeric(hi)
    if not np.isfinite(lo_f) or not np.isfinite(hi_f):
        return "\u2014"
    return f"{lo_f:.2f}\u2013{hi_f:.2f}"


def _st2_split_flags(flags: object) -> list[str]:
    text = _st2_text(flags)
    if not text:
        return []
    parts = [part.strip() for part in re.split(r";|\|", text) if part.strip()]
    return parts if parts else [text]


def _st2_combine_flags(values: pd.Series) -> str:
    seen: set[str] = set()
    ordered: list[str] = []
    for value in values:
        for flag in _st2_split_flags(value):
            if flag not in seen:
                seen.add(flag)
                ordered.append(flag)
    return "; ".join(ordered)


def _st2_derived_flags(row: pd.Series) -> str:
    flags: list[str] = []
    original = str(row.get("original_flags", "")).lower()
    inf_days = _st2_numeric(row.get("inf_days_median"))
    res_days = _st2_numeric(row.get("res_days_median"))
    carrier_days = _st2_numeric(row.get("carrier_days_median"))

    if "negligible potency" in original:
        flags.append("negligible potency")
    if not np.isfinite(_st2_numeric(row.get("inf_target"))):
        flags.append("missing infection-resistance target")
    if not np.isfinite(_st2_numeric(row.get("inf_sim_median"))):
        flags.append("missing infection-resistance simulation")
    if not np.isfinite(_st2_numeric(row.get("avg_target"))):
        flags.append("missing average resistant-level target")
    if "no resistant infections" in original or (np.isfinite(res_days) and res_days <= 0):
        flags.append("no resistant infections for average metric")
    if "low resistant sample" in original:
        flags.append("low resistant sample")
    elif np.isfinite(res_days) and 0 < res_days < 50:
        flags.append("low resistant sample")
    if np.isfinite(inf_days) and inf_days < 100:
        flags.append("low infection-days")
    if not np.isfinite(carrier_days):
        flags.append("missing carrier-days")
        flags.append("missing microbiome denominator")
    elif carrier_days < 1000:
        flags.append("low carrier-days")
    if "expanded window" in original:
        flags.append("expanded window")
    if bool(row.get("target_inconsistent", False)):
        flags.append("target value varied across runs")

    seen: set[str] = set()
    unique = [flag for flag in flags if not (flag in seen or seen.add(flag))]
    return "; ".join(unique) if unique else "no caveat"


def _st2_rows_from_runs(runs: list[dict]) -> tuple[pd.DataFrame, list[str], list[str]]:
    rows: list[dict[str, object]] = []
    problems: list[str] = []
    missing_columns: list[str] = []

    for run_idx, run in enumerate(runs, start=1):
        rb = _comparison_drugs(run.get("resistance_benchmarks", pd.DataFrame()))
        if rb is None or rb.empty:
            problems.append(f"run {run_idx}: missing Resistance Benchmarks table.")
            continue
        rb = rb.copy()
        missing = [column for column in _ST2_REQUIRED_COLUMNS if column not in rb.columns]
        if missing:
            problems.append(f"run {run_idx}: missing columns {', '.join(missing)}.")
            for column in missing:
                if column not in missing_columns:
                    missing_columns.append(column)
                rb[column] = np.nan if column not in {"Bacteria", "Drug", "Class", "Flags"} else ""

        for _, source_row in rb.iterrows():
            rows.append({
                "run": f"run {run_idx}",
                "Bacteria": _st2_text(source_row.get("Bacteria")),
                "Drug": _st2_text(source_row.get("Drug")),
                "Class": _st2_text(source_row.get("Class")),
                "Inf sim (%)": _st2_numeric(source_row.get("Inf sim (%)")),
                "Inf target (%)": _st2_numeric(source_row.get("Inf target (%)")),
                "Avg sim (%)": _st2_numeric(source_row.get("Avg sim (%)")),
                "Avg target (%)": _st2_numeric(source_row.get("Avg target (%)")),
                "Micro sim (%)": _st2_numeric(source_row.get("Micro sim (%)")),
                "Inf days": _st2_numeric(source_row.get("Inf days")),
                "Res days": _st2_numeric(source_row.get("Res days")),
                "Carrier days": _st2_numeric(source_row.get("Carrier days")),
                "Flags": _st2_text(source_row.get("Flags")),
            })

    return pd.DataFrame(rows), problems, missing_columns


def _st2_summarise_rows(raw: pd.DataFrame) -> pd.DataFrame:
    if raw.empty:
        return pd.DataFrame()

    records: list[dict[str, object]] = []
    for (bacterium, drug, drug_class), group in raw.groupby(
        ["Bacteria", "Drug", "Class"],
        dropna=False,
        sort=False,
    ):
        inf_target = _st2_first_nonmissing(group["Inf target (%)"])
        avg_target = _st2_first_nonmissing(group["Avg target (%)"])
        inf, inf_lo, inf_hi = _st2_interval(group["Inf sim (%)"])
        avg, avg_lo, avg_hi = _st2_interval(group["Avg sim (%)"])
        micro, micro_lo, micro_hi = _st2_interval(group["Micro sim (%)"])
        record = {
            "bacterium": str(bacterium),
            "drug": str(drug),
            "drug_class": str(drug_class),
            "inf_sim_median": inf,
            "inf_sim_p5": inf_lo,
            "inf_sim_p95": inf_hi,
            "inf_target": inf_target,
            "avg_sim_median": avg,
            "avg_sim_p5": avg_lo,
            "avg_sim_p95": avg_hi,
            "avg_target": avg_target,
            "micro_sim_median": micro,
            "micro_sim_p5": micro_lo,
            "micro_sim_p95": micro_hi,
            "inf_days_median": _st2_median(group["Inf days"]),
            "res_days_median": _st2_median(group["Res days"]),
            "carrier_days_median": _st2_median(group["Carrier days"]),
            "original_flags": _st2_combine_flags(group["Flags"]),
            "runs_contributing": int(group["run"].nunique()),
            "target_inconsistent": (
                _st2_target_inconsistent(group["Inf target (%)"])
                or _st2_target_inconsistent(group["Avg target (%)"])
            ),
        }
        record["infection_resistance_delta_pp"] = _st2_delta(
            float(record["inf_sim_median"]),
            inf_target,
        )
        record["abs_infection_resistance_delta_pp"] = (
            abs(float(record["infection_resistance_delta_pp"]))
            if np.isfinite(float(record["infection_resistance_delta_pp"]))
            else np.nan
        )
        record["avg_resistant_level_delta_pp"] = _st2_delta(
            float(record["avg_sim_median"]),
            avg_target,
        )
        records.append(record)

    summary = pd.DataFrame(records)
    if summary.empty:
        return summary
    summary["derived_flags"] = summary.apply(_st2_derived_flags, axis=1)
    return summary.sort_values(["bacterium", "drug_class", "drug"]).reset_index(drop=True)


def _st2_display_table(summary: pd.DataFrame, multiple_runs: bool) -> pd.DataFrame:
    if multiple_runs:
        return pd.DataFrame({
            "Bacterium": summary["bacterium"],
            "Drug": summary["drug"],
            "Drug class": summary["drug_class"],
            "Infection resistance simulation median (%)": summary["inf_sim_median"].map(_st2_format_number),
            "Infection resistance simulation 5th-95th percentile (%)": summary.apply(
                lambda row: _st2_format_interval(row["inf_sim_p5"], row["inf_sim_p95"]),
                axis=1,
            ),
            "Infection resistance review-informed estimate (%)": summary["inf_target"].map(_st2_format_number),
            "Infection resistance difference, median simulation minus reference estimate (pp)": summary[
                "infection_resistance_delta_pp"
            ].map(_st2_format_number),
            "Absolute infection-resistance difference (pp)": summary[
                "abs_infection_resistance_delta_pp"
            ].map(_st2_format_number),
            "Average resistant level simulation median (%)": summary["avg_sim_median"].map(_st2_format_number),
            "Average resistant level simulation 5th-95th percentile (%)": summary.apply(
                lambda row: _st2_format_interval(row["avg_sim_p5"], row["avg_sim_p95"]),
                axis=1,
            ),
            "Average resistant level review-informed estimate (%)": summary["avg_target"].map(_st2_format_number),
            "Average resistant-level difference, median simulation minus reference estimate (pp)": summary[
                "avg_resistant_level_delta_pp"
            ].map(_st2_format_number),
            "Microbiome/carriage resistance simulation median (%)": summary["micro_sim_median"].map(_st2_format_number),
            "Microbiome/carriage resistance simulation 5th-95th percentile (%)": summary.apply(
                lambda row: _st2_format_interval(row["micro_sim_p5"], row["micro_sim_p95"]),
                axis=1,
            ),
            "Median infection-days": summary["inf_days_median"].map(_st2_format_count),
            "Median resistant infection-days": summary["res_days_median"].map(_st2_format_count),
            "Median carrier-days": summary["carrier_days_median"].map(_st2_format_count),
            "Number of runs contributing": summary["runs_contributing"],
            "Original calibration flags": summary["original_flags"],
            "Derived reliability / interpretation flag": summary["derived_flags"],
        })

    return pd.DataFrame({
        "Bacterium": summary["bacterium"],
        "Drug": summary["drug"],
        "Drug class": summary["drug_class"],
        "Infection resistance, simulation (%)": summary["inf_sim_median"].map(_st2_format_number),
        "Infection resistance, review-informed estimate (%)": summary["inf_target"].map(_st2_format_number),
        "Infection resistance difference, simulation minus reference estimate (pp)": summary[
            "infection_resistance_delta_pp"
        ].map(_st2_format_number),
        "Absolute infection-resistance difference (pp)": summary[
            "abs_infection_resistance_delta_pp"
        ].map(_st2_format_number),
        "Average resistant level, simulation (%)": summary["avg_sim_median"].map(_st2_format_number),
        "Average resistant level, review-informed estimate (%)": summary["avg_target"].map(_st2_format_number),
        "Average resistant-level difference, simulation minus reference estimate (pp)": summary[
            "avg_resistant_level_delta_pp"
        ].map(_st2_format_number),
        "Microbiome/carriage resistance, simulation (%)": summary["micro_sim_median"].map(_st2_format_number),
        "Infection-days": summary["inf_days_median"].map(_st2_format_count),
        "Resistant infection-days": summary["res_days_median"].map(_st2_format_count),
        "Carrier-days": summary["carrier_days_median"].map(_st2_format_count),
        "Original calibration flags": summary["original_flags"],
        "Derived reliability / interpretation flag": summary["derived_flags"],
    })


def _st2_largest_differences_table(summary: pd.DataFrame) -> pd.DataFrame:
    eligible = summary.dropna(
        subset=[
            "inf_sim_median",
            "inf_target",
            "infection_resistance_delta_pp",
            "abs_infection_resistance_delta_pp",
        ]
    ).copy()
    eligible = eligible.loc[~eligible["original_flags"].str.contains("infection target excluded", na=False)]
    if eligible.empty:
        return pd.DataFrame()
    eligible = eligible.sort_values(
        "abs_infection_resistance_delta_pp",
        ascending=False,
    ).head(20)
    return pd.DataFrame({
        "Rank": np.arange(1, len(eligible) + 1),
        "Bacterium": eligible["bacterium"],
        "Drug": eligible["drug"],
        "Drug class": eligible["drug_class"],
        "Infection resistance simulation (%)": eligible["inf_sim_median"].map(_st2_format_number),
        "Infection resistance review-informed estimate (%)": eligible["inf_target"].map(_st2_format_number),
        "Difference (pp)": eligible["infection_resistance_delta_pp"].map(_st2_format_number),
        "Absolute difference (pp)": eligible["abs_infection_resistance_delta_pp"].map(_st2_format_number),
        "Flags": eligible["original_flags"],
    })


def _st2_flag_legend_html() -> str:
    legend = pd.DataFrame([
        ("negligible potency", "Baseline potency was too low for the benchmark row to be meaningful."),
        ("missing infection-resistance target", "No resistance estimate was available for this row."),
        ("missing infection-resistance simulation", "The simulation infection-resistance metric was not defined or calculable."),
        ("missing average resistant-level target", "No reference estimate was supplied for this average."),
        ("no resistant infections for average metric", "Average resistant level is not meaningful because no resistant infection-days were observed."),
        ("low resistant sample", "Resistant infection-days were below 50 or the original summary flagged a low sample."),
        ("low infection-days", "Infection-days were below 100."),
        ("low carrier-days", "Carrier-days were below 1,000."),
        ("missing microbiome denominator", "Carrier-days were missing, so microbiome/carriage resistance is not interpretable."),
        ("missing carrier-days", "Carrier-day denominator was missing."),
        ("expanded window", "The original calibration summary flagged an expanded observation window."),
        ("target value varied across runs", "Estimates differed across the supplied summaries. The first available estimate is shown."),
        ("no caveat", "No derived caveat was added."),
    ], columns=["Derived flag", "Meaning"])
    return "<h2>Flag Legend</h2>\n" + _html_table(legend)


def _st2_notes_html(multiple_runs: bool, missing_columns: list[str], target_inconsistency_count: int) -> str:
    notes = [
        "Data source: Resistance Benchmarks table parsed from calibration_summary_*.txt. "
        "calibration_summary_*.txt is an internal diagnostic file and is not required to interpret this page.",
        "Values refer to the shared calibration window reported in the source calibration summaries.",
        "Infection resistance simulation (%) is the simulated percentage of infection-days for the bacterium-drug combination classified as resistant.",
        "Review-informed reference estimates are available for some bacterium–drug pairs. "
        "A percentage of clinical isolates does not measure the same quantity as a percentage of simulated infection-days.",
        "Average resistant level is the mean <code>any_r</code> among resistant infection-days, shown as a percentage of the model's 0\u20131 scale. "
        "The corresponding reference estimates apply to this model scale. They cannot be interpreted as MIC values. "
        "Rows with no resistant infections do not have a meaningful average resistant level.",
        "Microbiome resistance simulation (%) describes simulated resistance in the microbiome/carriage reservoir and is not clinical isolate resistance.",
        "Infection-days, resistant infection-days, and carrier-days are the denominators used for infection resistance, average resistant-level, and microbiome-resistance summaries respectively.",
        "The original flags identify separate exclusions from the infection prevalence "
        "and average resistant-level scores. Excluded benchmarks can still have numeric values.",
        "Rows flagged as negligible potency correspond to bacterium-drug combinations where baseline potency was too low for the benchmark to be meaningful.",
        "Missing values indicate that the metric was not defined, not targeted, or not calculable for that bacterium-drug combination. "
        "In the day-count columns a dash can also mean zero, because the source summaries write both the same way.",
        "This table is detailed calibration support. It should not be interpreted as an independent surveillance dataset.",
        "The historical register does not identify a primary study for every review-informed estimate.",
        "The full table retains rows with missing simulation values or reference estimates.",
    ]
    if multiple_runs:
        notes.append(
            "For multiple calibration summaries, simulation values are calculated within run first and displayed as medians; "
            "5th-95th percentile intervals are shown for simulated percentage columns. Denominators are reported as medians. "
            "Medians and intervals use only the values present, so day-count medians leave out runs with a zero count. "
            "The number of runs contributing includes every summary that lists the pair, even where a value is missing."
        )
    else:
        notes.append("Single calibration summary supplied: no cross-run interval is shown.")
    if missing_columns:
        notes.append("Missing expected source columns in at least one parsed table: " + ", ".join(missing_columns) + ".")
    if target_inconsistency_count:
        notes.append(
            f"{target_inconsistency_count} row{'s' if target_inconsistency_count != 1 else ''} had reference estimates that varied across runs. "
            "The first available estimate is shown and the row is flagged."
        )
    notes.extend(source_notes("", table=True))
    return _html_footnotes(notes)


def _st2_meta_box(agg: dict | None, stats: dict[str, object]) -> str:
    meta = agg.get("meta", {}) if agg is not None else {}
    target_year = meta.get("target_year", "\u2014")
    window = meta.get("window_duration", "2022\u20132025 calibration window")
    parts = [
        f"<strong>Target year:</strong> {target_year}",
        f"<strong>Window:</strong> {window}",
        f"<strong>Calibration summaries parsed:</strong> {stats['n_runs']}",
        f"<strong>Bacterium-drug rows:</strong> {stats['n_rows']:,}",
        f"<strong>Bacteria:</strong> {stats['n_bacteria']:,}",
        f"<strong>Drugs:</strong> {stats['n_drugs']:,}",
        f"<strong>Rows with simulation and reference estimate:</strong> {stats['n_complete_inf']:,}",
        f"<strong>Negligible potency rows:</strong> {stats['n_negligible']:,}",
        f"<strong>Low resistant-sample rows:</strong> {stats['n_low_resistant_sample']:,}",
    ]
    return "<div class='meta-box'>" + " &nbsp;|&nbsp; ".join(parts) + "</div>\n"


def _st2_inputs_html(runs: list[dict]) -> str:
    """Identify each summary by name and digest without publishing local directories."""
    rows = []
    for number, run in enumerate(runs, start=1):
        path = Path(str(run.get("meta", {}).get("source_file", "")))
        found = path.is_file()
        recorded = _recorded_csv(path) if found else None
        rows.append({
            "Run": f"run {number}",
            "Calibration summary": escape(path.name) or "not recorded",
            "Summary SHA-256": hashlib.sha256(path.read_bytes()).hexdigest() if found else "not available",
            # The snapshot may record a path from another operating system.
            "Simulation CSV": escape(PureWindowsPath(str(recorded)).name) if recorded else "not recorded",
        })
    manifests = {run.get("meta", {}).get("reference_manifest_sha256") for run in runs}
    manifest = manifests.pop() if len(manifests) == 1 else None
    reference = (
        f"These summaries record reference manifest SHA-256 <code>{escape(manifest)}</code>."
        if manifest else "These summaries do not identify one shared reference set."
    )
    return (
        "<h2>Input Summaries</h2>\n"
        f"<p class='note'>{reference}</p>\n"
        + _html_table(pd.DataFrame(rows)) + "\n"
    )


def _st2_placeholder(
    out_dir: Path,
    agg: dict | None,
    message: str,
    problems: list[str] | None = None,
) -> None:
    body = _html_head(_ST2_TITLE, status="unavailable")
    body += _back_link()
    body += f"<h1>{_ST2_TITLE}</h1>\n"
    if agg is not None:
        body += _meta_box(agg)
    body += f"<p class='note'>{message}</p>\n"
    body += "<h2>Required source columns</h2>\n<ul>\n"
    for column in _ST2_REQUIRED_COLUMNS:
        body += f"<li><code>{column}</code></li>\n"
    body += "</ul>\n"
    if problems:
        body += "<h2>Parser Notes</h2>\n<ul>\n"
        for problem in problems[:8]:
            body += f"<li>{problem}</li>\n"
        body += "</ul>\n"
    body += _st2_notes_html(False, [], 0)
    body += "</body></html>"
    _save(out_dir / TABLES_DIRNAME / f"{_ST2_STEM}.html", body)


def make_supplementary_table_s2_resistance_benchmarks(
    runs: list[dict],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    raw, problems, missing_columns = _st2_rows_from_runs(runs)
    summary = _st2_summarise_rows(raw)
    if summary.empty:
        _st2_placeholder(out_dir, agg, _ST2_PLACEHOLDER_MESSAGE, problems)
        if problems:
            print("  Supplementary Table S2: placeholder; " + " ".join(problems[:3]))
        else:
            print("  Supplementary Table S2: placeholder (Resistance Benchmarks table not found).")
        return

    n_runs = len(runs)
    multiple_runs = n_runs > 1
    full_table = _st2_display_table(summary, multiple_runs)
    largest_table = _st2_largest_differences_table(summary)
    target_inconsistency_count = int(summary["target_inconsistent"].sum())
    stats = {
        "n_runs": n_runs,
        "n_rows": len(summary),
        "n_bacteria": int(summary["bacterium"].nunique()),
        "n_drugs": int(summary["drug"].nunique()),
        "n_complete_inf": int(
            (summary["inf_sim_median"].notna() & summary["inf_target"].notna()).sum()
        ),
        "n_negligible": int(summary["derived_flags"].str.contains("negligible potency", na=False).sum()),
        "n_low_resistant_sample": int(summary["derived_flags"].str.contains("low resistant sample", na=False).sum()),
    }

    body = _html_head(_ST2_TITLE, status="partial" if problems else None)
    body += _back_link()
    body += f"<h1>{_ST2_TITLE}</h1>\n"
    body += (
        "<p class='subtitle'>Simulated resistance and review-informed estimates by bacterium and drug, drawn "
        "from the supplied calibration summaries.</p>\n"
    )
    body += _st2_meta_box(agg, stats)
    if missing_columns:
        body += (
            "<p class='note'>Some expected source columns were missing in at least one parsed "
            "Resistance Benchmarks table: "
            + ", ".join(missing_columns)
            + ". Available columns are still shown where possible.</p>\n"
        )

    body += "<h2>Largest Absolute Infection-Resistance Differences</h2>\n"
    body += (
        "<p class='note'>Rows in this compact summary require both non-missing simulation and "
        "reference estimates of infection resistance. The full table below retains every row.</p>\n"
    )
    body += _html_table(largest_table)

    body += "<h2>Resistance by bacterium and drug</h2>\n"
    body += (
        "<div style='overflow-x:auto; max-height:78vh; border:1px solid #ddd; "
        "padding:0 4px; margin-bottom:14px;'>\n"
    )
    body += _html_table(full_table)
    body += "\n</div>\n"
    body += _st2_flag_legend_html()
    body += _st2_inputs_html(runs)
    body += _st2_notes_html(multiple_runs, missing_columns, target_inconsistency_count)
    if problems:
        body += "<h2>Parser Notes</h2>\n<ul>\n"
        for problem in problems[:8]:
            body += f"<li>{problem}</li>\n"
        body += "</ul>\n"
    body += "</body></html>"
    _save(out_dir / TABLES_DIRNAME / f"{_ST2_STEM}.html", body)
    print(
        "  Supplementary Table S2: "
        f"{len(summary)} bacterium-drug row{'s' if len(summary) != 1 else ''}, "
        f"{stats['n_bacteria']} bacteria, {stats['n_drugs']} drugs, "
        f"{stats['n_complete_inf']} row{'s' if stats['n_complete_inf'] != 1 else ''} with infection simulation and target, "
        f"from {n_runs} calibration summar{'ies' if n_runs != 1 else 'y'}."
    )


_SF1_TITLE = "Supplementary Figure S1. Potential antibiotic activity retained across available drugs"
_SF1_STEM = _report_stem("make_supplementary_figure_s1_potential_activity_retained")
_SF1_NUMERATOR_COLUMN = "potential_activity_existing_drugs_sum_by_bacteria"
_SF1_DENOMINATOR_COLUMN = "max_possible_potential_activity_existing_drugs_sum_by_bacteria"
_SF1_REQUIRED_MESSAGE = (
    "Supplementary Figure S1 requires simulation_summary columns "
    "`potential_activity_existing_drugs_sum_by_bacteria` and "
    "`max_possible_potential_activity_existing_drugs_sum_by_bacteria` with one valid "
    "value for each bacterium on every baseline row."
)
_SF1_NEGLIGIBLE_POTENCY_THRESHOLD = 0.15
_SF1_SENTINEL_SLUGS = [
    "escherichia_coli",
    "klebsiella_pneumoniae",
    "staphylococcus_aureus",
    "pseudomonas_aeruginosa",
    "acinetobacter_baumannii",
    "neisseria_gonorrhoeae",
    "mycoplasma_genitalium",
    "streptococcus_pneumoniae",
]
# One line pattern per bacterium above, so overlapping series stay distinct without colour.
_SF1_SENTINEL_PATTERNS = [
    "-",
    "--",
    "-.",
    (0, (7, 1.5, 2.5, 1.5)),
    ":",
    (0, (10, 2)),
    (0, (5, 1.5, 1, 1.5, 1, 1.5)),
    (0, (2, 1)),
]


def _sf1_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    fig, ax = plt.subplots(figsize=(10, 3.8))
    ax.text(
        0.5,
        0.5,
        f"{_SF1_TITLE}\n\n{message}",
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize=10.5,
        color="#555",
        bbox=dict(boxstyle="round,pad=0.6", fc="#f5f5f5", ec="#bbb"),
    )
    ax.set_axis_off()
    fig.subplots_adjust(left=0.03, right=0.97, top=0.92, bottom=0.08)
    _save_figure(fig, out_dir, _SF1_STEM, _SF1_TITLE, escape(message), [], agg=agg, status="unavailable")


def _sf1_rows_from_simulation_csv(
    csv_path: Path, *, input_index: int = 0,
) -> tuple[list[dict[str, object]], str | None]:
    header = _simulation_csv_column_names(csv_path)
    if header is None:
        return [], f"{csv_path.name}: unable to read simulation summary CSV header."

    required = {_SF1_NUMERATOR_COLUMN, _SF1_DENOMINATOR_COLUMN}
    available = set(header)
    missing = sorted(required - available)
    if missing:
        return [], f"{csv_path.name}: missing columns {', '.join(missing)}."

    optional = ["policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step"]
    usecols = [column for column in list(required) + optional if column in available]
    try:
        df = _read_csv_selected(csv_path, usecols)
    except (ValueError, OSError) as exc:
        return [], f"{csv_path.name}: unable to load Supplementary Figure S1 columns ({exc})."

    if "policy_option" in df.columns:
        policy = pd.to_numeric(df["policy_option"], errors="coerce")
        df = df[policy == 0].copy()
    df["sf1_year"] = _simulation_year_series(df)
    df = df.dropna(subset=["sf1_year"]).copy()
    if df.empty:
        return [], f"{csv_path.name}: no baseline-policy rows with usable years."

    grouped = df.groupby("run_id", dropna=False) if "run_id" in df.columns else [(csv_path.stem, df)]
    n_known_bacteria = len(_F15_KNOWN_BACTERIA_SLUGS)
    rows: list[dict[str, object]] = []

    for run_key, run_df in grouped:
        totals: dict[tuple[int, int], list[float]] = {}
        for _, row in run_df.iterrows():
            year = int(math.floor(float(row["sf1_year"])))
            numerator_values = np.array(
                _figure_15_parse_vector_cell(row[_SF1_NUMERATOR_COLUMN]),
                dtype=float,
            )
            denominator_values = np.array(
                _figure_15_parse_vector_cell(row[_SF1_DENOMINATOR_COLUMN]),
                dtype=float,
            )
            for values in (numerator_values, denominator_values):
                # An incomplete or damaged vector is unavailable. It is not a zero.
                if (
                    len(values) != n_known_bacteria
                    or not np.isfinite(values).all()
                    or (values < 0.0).any()
                ):
                    return [], (
                        f"{csv_path.name}: Supplementary Figure S1 requires "
                        f"{n_known_bacteria} non-negative activity sums on every baseline row."
                    )
            for b_idx in range(n_known_bacteria):
                numerator = float(numerator_values[b_idx])
                denominator = float(denominator_values[b_idx])
                if denominator <= 0.0 and numerator <= 0.0:
                    continue
                bucket = totals.setdefault((year, b_idx), [0.0, 0.0])
                bucket[0] += numerator
                bucket[1] += denominator

        for (year, b_idx), (numerator, denominator) in totals.items():
            if not (np.isfinite(numerator) and np.isfinite(denominator)):
                return [], f"{csv_path.name}: Supplementary Figure S1 activity sums overflowed."
            slug = (
                _F15_KNOWN_BACTERIA_SLUGS[b_idx]
                if b_idx < n_known_bacteria
                else f"bacterium_{b_idx + 1}"
            )
            rows.append({
                "source": csv_path.name,
                "input_index": input_index,
                "run": str(run_key),
                "year": year,
                "bacterium_slug": slug,
                "bacterium": _figure_15_bacterium_label(slug),
                "numerator": numerator,
                "denominator": denominator,
            })

    if not rows:
        return [], f"{csv_path.name}: Supplementary Figure S1 columns contained no usable values."
    return rows, None


def _sf1_percent(numerator: object, denominator: object) -> float:
    denominator_f = float(denominator)
    if not np.isfinite(denominator_f) or denominator_f <= 0.0:
        return np.nan
    return 100.0 * float(numerator) / denominator_f


def make_supplementary_figure_s1_potential_activity_retained(
    csv_paths: list[Path],
    out_dir: Path,
    agg: dict | None = None,
    *,
    allow_placeholder: bool = True,
) -> str | None:
    """Read the daily values once. The worker needs a reason in place of a placeholder."""
    if not csv_paths:
        if not allow_placeholder:
            return "The required retained-activity fields are absent from Full."
        _sf1_placeholder(out_dir, agg, _SF1_REQUIRED_MESSAGE)
        print("  Supplementary Figure S1: placeholder (no simulation summary CSVs found).")
        return

    rows: list[dict[str, object]] = []
    problems = _paper_unmatched_snapshots(agg, len(csv_paths))
    for input_index, csv_path in enumerate(csv_paths):
        run_rows, problem = _sf1_rows_from_simulation_csv(csv_path, input_index=input_index)
        rows.extend(run_rows)
        if problem:
            problems.append(problem)

    if not allow_placeholder and not any(row["denominator"] > 0 for row in rows):
        reason = "No usable retained-activity rows in this run."
        return f"{reason} {problems[0]}" if problems else reason
    if not rows:
        message = _SF1_REQUIRED_MESSAGE
        if problems:
            message += " Parser notes: " + " ".join(problems[:3])
        _sf1_placeholder(out_dir, agg, message)
        if problems:
            print("  Supplementary Figure S1: placeholder; " + " ".join(problems[:3]))
        else:
            print("  Supplementary Figure S1: placeholder (no usable rows).")
        return

    _render_sf1_rows(rows, problems, out_dir, agg)


def _render_sf1_rows(
    rows: list[dict[str, object]],
    problems: list[str],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    """Render already collected activity rows from the selected runs."""
    df = pd.DataFrame(rows)
    per_run_overall = (
        df.groupby(["input_index", "run", "year"], as_index=False)[["numerator", "denominator"]]
        .sum()
    )
    per_run_overall["retained_percent"] = per_run_overall.apply(
        lambda row: _sf1_percent(row["numerator"], row["denominator"]),
        axis=1,
    )
    per_run_overall = per_run_overall.dropna(subset=["retained_percent"])
    if per_run_overall.empty:
        _sf1_placeholder(out_dir, agg, _SF1_REQUIRED_MESSAGE)
        print("  Supplementary Figure S1: placeholder (all denominator sums were zero).")
        return

    overall_summary = (
        per_run_overall.groupby("year", as_index=False)["retained_percent"]
        .agg(
            median="median",
            p5=lambda s: float(np.nanpercentile(s, 5)),
            p95=lambda s: float(np.nanpercentile(s, 95)),
            n="count",
        )
        .sort_values("year")
    )

    per_run_bacteria = df[df["denominator"] > 0.0].copy()
    per_run_bacteria["retained_percent"] = 100.0 * per_run_bacteria["numerator"] / per_run_bacteria["denominator"]
    sentinel_summary = (
        per_run_bacteria[per_run_bacteria["bacterium_slug"].isin(_SF1_SENTINEL_SLUGS)]
        .groupby(["bacterium_slug", "bacterium", "year"], as_index=False)["retained_percent"]
        .median()
    )

    n_runs = int(per_run_overall[["input_index", "run"]].drop_duplicates().shape[0])
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8))

    years = overall_summary["year"].to_numpy(dtype=float)
    axes[0].plot(years, overall_summary["median"].to_numpy(float), color="#2A9D8F", linewidth=2.0)
    if n_runs > 1:
        axes[0].fill_between(
            years,
            overall_summary["p5"].to_numpy(float),
            overall_summary["p95"].to_numpy(float),
            color="#2A9D8F",
            alpha=0.18,
        )
    axes[0].set_title("A. Overall active-infection weighted", loc="left", fontsize=10, fontweight="bold")
    axes[0].set_xlabel("Year", fontsize=9.5)
    axes[0].set_ylabel("Potential activity retained (%)", fontsize=9.5)
    axes[0].set_ylim(0, 100)
    axes[0].spines[["top", "right"]].set_visible(False)
    axes[0].grid(axis="y", linewidth=0.35, alpha=0.45)

    if sentinel_summary.empty:
        axes[1].text(
            0.5,
            0.5,
            "No sentinel bacterium rows had nonzero denominators.",
            ha="center",
            va="center",
            transform=axes[1].transAxes,
            color="#555",
        )
    else:
        for slug, pattern in zip(_SF1_SENTINEL_SLUGS, _SF1_SENTINEL_PATTERNS, strict=True):
            one = sentinel_summary[sentinel_summary["bacterium_slug"] == slug].sort_values("year")
            if one.empty:
                continue
            axes[1].plot(
                one["year"].to_numpy(dtype=float),
                one["retained_percent"].to_numpy(dtype=float),
                linestyle=pattern,
                linewidth=1.5,
                label=_figure_15_bacterium_label(slug),
            )
    axes[1].set_title("B. Sentinel bacteria", loc="left", fontsize=10, fontweight="bold")
    axes[1].set_xlabel("Year", fontsize=9.5)
    axes[1].set_ylabel("Potential activity retained (%)", fontsize=9.5)
    axes[1].set_ylim(0, 100)
    axes[1].spines[["top", "right"]].set_visible(False)
    axes[1].grid(axis="y", linewidth=0.35, alpha=0.45)
    axes[1].legend(
        fontsize=7.2,
        frameon=False,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        handlelength=5,  # Long enough to show a full repeat of every pattern.
    )
    fig.suptitle(_SF1_TITLE, fontsize=11, fontweight="bold")
    fig.tight_layout(rect=[0, 0.02, 0.86, 0.94])

    available_years = sorted(int(year) for year in per_run_bacteria["year"].dropna().unique())
    table_year = 2025 if 2025 in available_years else max(available_years)
    table_base = per_run_bacteria[per_run_bacteria["year"] == table_year].copy()
    run_totals = (
        table_base.groupby(["input_index", "run"], as_index=False)["denominator"]
        .sum()
        .rename(columns={"denominator": "run_total_denominator"})
    )
    table_base = table_base.merge(run_totals, on=["input_index", "run"], how="left")
    table_base["denominator_share_percent"] = np.where(
        table_base["run_total_denominator"] > 0.0,
        100.0 * table_base["denominator"] / table_base["run_total_denominator"],
        np.nan,
    )
    table_summary = (
        table_base.groupby(["bacterium_slug", "bacterium"], as_index=False)
        .agg(
            retained_percent=("retained_percent", "median"),
            denominator_share_percent=("denominator_share_percent", "median"),
            denominator=("denominator", "median"),
        )
        .sort_values("retained_percent", ascending=True)
    )

    table = pd.DataFrame({
        "Bacterium": table_summary["bacterium"],
        f"Potential activity retained in {table_year} (%)": table_summary["retained_percent"].map(
            lambda v: f"{float(v):.1f}" if pd.notna(v) and np.isfinite(float(v)) else "-",
        ),
        f"Denominator share in {table_year} (%)": table_summary["denominator_share_percent"].map(
            lambda v: f"{float(v):.2f}" if pd.notna(v) and np.isfinite(float(v)) else "-",
        ),
        "No-resistance activity denominator": table_summary["denominator"].map(_compact_count),
        "Denominator flag": np.where(
            table_summary["denominator_share_percent"] < 0.1,
            "low denominator",
            "",
        ),
    })
    extra_html = (
        f"<h2>Supplementary Figure S1 {table_year} Bacterium Table</h2>\n"
        + _html_table(table)
    )
    if table_year != 2025:
        extra_html += (
            f"<p class='note'>Calendar year 2025 was not available; table uses latest available "
            f"year {table_year}.</p>\n"
        )

    interval_note = (
        "Panel A shaded band shows 5th-95th percentile across runs. "
        if n_runs > 1
        else "Single run; no uncertainty interval is shown. "
    )
    footnotes = [
        "Supplementary Figure S1 estimates the potential treatment-option landscape, not realised "
        "prescribing. For each active infection, the numerator sums baseline potency x "
        "resistance-adjusted retained activity across drugs that existed at that time and had "
        "non-negligible baseline potency against the bacterium. The denominator sums the same "
        "baseline potencies without resistance. The metric therefore estimates the fraction of "
        "potential activity retained after resistance across available modelled drugs.",
        "This differs from the main activity-retained figure, which is weighted by antibiotics "
        "actually being used. Supplementary Figure S1 does not measure treatment adequacy and "
        "does not imply that all included drugs were clinically available, locally accessible, "
        "or prescribed.",
        "Drugs with baseline potency below the negligible-potency threshold are excluded from "
        f"the denominator. Negligible potency is defined as baseline potency < "
        f"{_SF1_NEGLIGIBLE_POTENCY_THRESHOLD:.2f}.",
        "Drug existence is based on the model's configured drug introduction day; regional access "
        "or person-level prescribing constraints are not applied to this first treatment-option "
        "landscape metric.",
        "Annual percentages are calculated by summing numerator and denominator first within each "
        "run-year, then dividing. " + interval_note + f"Runs: {n_runs}.",
    ]
    if problems:
        footnotes.append(
            "Some simulation summary CSVs were skipped: " + escape(" ".join(problems[:3]))
        )

    # A skipped CSV makes the run count in the shared run details wrong for this page.
    _save_figure(
        fig,
        out_dir,
        _SF1_STEM,
        _SF1_TITLE,
        "Baseline-policy active-infection weighted potential activity retained across modelled drugs "
        "that had been introduced and had non-negligible baseline potency.",
        footnotes,
        agg=agg if not problems else None,
        extra_html=extra_html,
        status="partial" if problems else None,
    )
    print(
        "  Supplementary Figure S1: "
        f"{len(overall_summary)} annual point{'s' if len(overall_summary) != 1 else ''} "
        f"from {n_runs} run{'s' if n_runs != 1 else ''}."
    )


_SF2_TITLE = "Supplementary Figure S2. Microbiome resistance reservoir, 2022\u20132025"
_SF2_STEM = _report_stem("make_supplementary_figure_s2_microbiome_resistance_reservoir")
_SF2_REQUIRED_MESSAGE = (
    "Supplementary Figure S2 requires microbiome-resistance fields from "
    "calibration_summary_*.txt, including Microbiome Resistance Prevalence (%) "
    "and Resistance Benchmarks columns such as Micro sim (%), Inf sim (%), "
    "Carrier days, Inf days, and Class."
)


def _sf2_numeric(value: object) -> float:
    parsed = _first_numeric_value(value)
    if parsed is None or not np.isfinite(parsed):
        return np.nan
    return float(parsed)


def _sf2_clean_bacterium_name(value: object) -> str:
    text = str(value or "").strip()
    text = re.sub(r"\s*\*$", "", text)
    slug = text.lower().replace(" ", "_")
    return _figure_15_bacterium_label(slug)


def _sf2_axis_placeholder(ax, title: str, message: str) -> None:
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold")
    ax.text(
        0.5,
        0.5,
        # wrap=True stops only at the figure edge. Break the text to fit one panel.
        textwrap.fill(message, 34),
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize=9.2,
        color="#555",
        wrap=True,
        bbox=dict(boxstyle="round,pad=0.45", fc="#f5f5f5", ec="#bbb"),
    )
    ax.set_axis_off()


def _sf2_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    fig, ax = plt.subplots(figsize=(10, 3.8))
    _sf2_axis_placeholder(ax, _SF2_TITLE, message)
    fig.subplots_adjust(left=0.03, right=0.97, top=0.88, bottom=0.08)
    _save_figure(fig, out_dir, _SF2_STEM, _SF2_TITLE, message, [], agg=agg, status="unavailable")


def _sf2_panel_a_rows_from_runs(
    runs: list[dict],
) -> tuple[list[dict[str, object]], list[str]]:
    rows: list[dict[str, object]] = []
    problems: list[str] = []
    required = ["Bacteria", "Microbiome Resistance Prevalence (%)"]
    for run in runs:
        run_id = run.get("meta", {}).get("run_id", "run")
        bi = run.get("bacteria_infections", pd.DataFrame())
        if bi is None or bi.empty:
            problems.append(f"{run_id}: missing Bacteria Burden Benchmarks table.")
            continue
        missing = [column for column in required if column not in bi.columns]
        if missing:
            problems.append(f"{run_id}: bacteria burden table missing {', '.join(missing)}.")
            continue
        for _, row in bi.iterrows():
            bacterium = _sf2_clean_bacterium_name(row.get("Bacteria"))
            micro_prev = _sf2_numeric(row.get("Microbiome Resistance Prevalence (%)"))
            carriage = _sf2_numeric(row.get("Carriage simulation (%)"))
            if not np.isfinite(micro_prev):
                continue
            rows.append({
                "run": str(run_id),
                "bacterium": bacterium,
                "microbiome_resistance_percent": micro_prev,
                "carriage_simulation_percent": carriage,
            })
    return rows, problems


def _sf2_class_rows_from_runs(
    runs: list[dict],
) -> tuple[list[dict], list[dict], list[str]]:
    """B uses every carrier observation. C additionally requires infection data."""
    carrier_rows, rows, problems = [], [], []
    required = ["Class", "Micro sim (%)", "Carrier days"]
    for run in runs:
        run_id = run.get("meta", {}).get("run_id", "run")
        rb = _comparison_drugs(run.get("resistance_benchmarks", pd.DataFrame()))
        if rb is None or rb.empty:
            problems.append(f"{run_id}: missing Resistance Benchmarks table.")
            continue
        missing = [column for column in required if column not in rb.columns]
        if missing:
            problems.append(f"{run_id}: resistance benchmarks missing {', '.join(missing)}.")
            continue
        if "Flags" not in rb.columns:
            problems.append(f"{run_id}: resistance benchmarks missing Flags; negligible-potency exclusion unavailable.")

        rb = rb.copy()
        rb["sf2_class"] = rb["Class"].astype(str).str.strip()
        rb = rb[rb["sf2_class"].ne("") & rb["sf2_class"].ne("nan")].copy()
        for drug_class, class_rows in rb.groupby("sf2_class", dropna=False):
            total_rows = int(len(class_rows))
            all_num = all_den = 0.0
            carrier_num = 0.0
            carrier_den = 0.0
            infection_num = 0.0
            infection_den = 0.0
            included_rows = 0
            excluded_rows = 0
            for _, row in class_rows.iterrows():
                flags = str(row.get("Flags", "")).lower()
                negligible = "negligible" in flags
                micro = _sf2_numeric(row.get("Micro sim (%)"))
                inf = _sf2_numeric(row.get("Inf sim (%)"))
                carrier_days = _sf2_numeric(row.get("Carrier days"))
                inf_days = _sf2_numeric(row.get("Inf days"))
                if negligible or not np.isfinite(micro) or not np.isfinite(carrier_days) or carrier_days <= 0:
                    excluded_rows += 1
                    continue
                all_num += micro * carrier_days
                all_den += carrier_days
                if np.isfinite(inf) and np.isfinite(inf_days) and inf_days > 0:
                    carrier_num += micro * carrier_days
                    carrier_den += carrier_days
                    infection_num += inf * inf_days
                    infection_den += inf_days
                    included_rows += 1
                else:
                    excluded_rows += 1

            if all_den:
                carrier_rows.append({"drug_class": str(drug_class),
                                     "microbiome_resistance_percent": all_num / all_den,
                                     "carrier_days": all_den})
            if included_rows == 0 or carrier_den <= 0.0 or infection_den <= 0.0:
                continue
            micro_percent = carrier_num / carrier_den
            infection_percent = infection_num / infection_den
            rows.append({
                "run": str(run_id),
                "drug_class": str(drug_class),
                "microbiome_resistance_percent": micro_percent,
                "infection_resistance_percent": infection_percent,
                "difference_pp": micro_percent - infection_percent,
                "carrier_days": carrier_den,
                "infection_days": infection_den,
                "included_rows": included_rows,
                "excluded_rows": excluded_rows,
                "total_rows": total_rows,
            })
    return carrier_rows, rows, problems


def _sf2_summarise_panel_a(rows: list[dict[str, object]]) -> pd.DataFrame:
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    return (
        df.groupby("bacterium", as_index=False)
        .agg(
            microbiome_resistance_percent=("microbiome_resistance_percent", "median"),
            microbiome_resistance_p5=("microbiome_resistance_percent", lambda s: float(np.nanpercentile(s, 5))),
            microbiome_resistance_p95=("microbiome_resistance_percent", lambda s: float(np.nanpercentile(s, 95))),
            carriage_simulation_percent=("carriage_simulation_percent", "median"),
            n=("microbiome_resistance_percent", "count"),
        )
        .sort_values("microbiome_resistance_percent", ascending=False)
        .reset_index(drop=True)
    )


def _sf2_summarise_classes(rows: list[dict[str, object]]) -> pd.DataFrame:
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    summary = (
        df.groupby("drug_class", as_index=False)
        .agg(
            microbiome_resistance_percent=("microbiome_resistance_percent", "median"),
            infection_resistance_percent=("infection_resistance_percent", "median"),
            difference_pp=("difference_pp", "median"),
            carrier_days=("carrier_days", "median"),
            infection_days=("infection_days", "median"),
            included_rows=("included_rows", "median"),
            excluded_rows=("excluded_rows", "median"),
            total_rows=("total_rows", "median"),
            n=("microbiome_resistance_percent", "count"),
        )
    )
    total_carrier = float(summary["carrier_days"].sum())
    total_infection = float(summary["infection_days"].sum())

    def reliability(row: pd.Series) -> str:
        flags: list[str] = []
        carrier_share = (
            float(row["carrier_days"]) / total_carrier
            if total_carrier > 0.0 and np.isfinite(float(row["carrier_days"]))
            else np.nan
        )
        infection_share = (
            float(row["infection_days"]) / total_infection
            if total_infection > 0.0 and np.isfinite(float(row["infection_days"]))
            else np.nan
        )
        total_rows_f = float(row["total_rows"])
        excluded_rows_f = float(row["excluded_rows"])
        if not np.isfinite(carrier_share) or carrier_share < 0.001:
            flags.append("low carrier denominator")
        if not np.isfinite(infection_share) or infection_share < 0.001:
            flags.append("low infection denominator")
        if total_rows_f > 0 and excluded_rows_f / total_rows_f >= 0.25 and excluded_rows_f >= 2:
            flags.append("many excluded rows")
        return "; ".join(flags)

    summary["reliability_flag"] = summary.apply(reliability, axis=1)
    return summary.sort_values("microbiome_resistance_percent", ascending=False).reset_index(drop=True)


def _sf2_format_percent(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{value_f:.1f}"


def _sf2_format_days(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{int(np.rint(value_f)):,}"


def _sf2_format_int(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{int(np.rint(value_f)):,}"


def _sf2_panel_d(axis, markers):
    """Population prevalence from exact person-days per run, then medians."""
    table = []
    for i, marker in enumerate(carriage.MARKERS):
        y = len(carriage.MARKERS) - i - 1
        values = carriage.rates(markers, marker)
        low, mid, high = np.percentile(values, [5, 50, 95]) if values else (np.nan,) * 3
        if values:
            axis.barh(y + .19, mid, .33, color=_PAPER_SIM_COLOUR, alpha=.85)
            if len(values) > 1:
                axis.errorbar(mid, y + .19, xerr=[[mid - low], [high - mid]], fmt="none",
                              ecolor=_PAPER_SIM_ERROR_COLOUR, capsize=3, lw=1)
            label = f"{mid:.3g}%"
        else:
            label = "Unavailable"
        axis.annotate(label, (high if values else 0, y + .19), xytext=(6, 0),
                      textcoords="offset points", va="center", fontsize=8, color=_PAPER_SIM_ERROR_COLOUR)
        axis.barh(y - .19, marker.point, .33, color="#999999", alpha=.85,
                  xerr=[[marker.point - marker.low], [marker.high - marker.point]],
                  error_kw={"ecolor": "#555555", "capsize": 3, "lw": 1})
        limits = f"{marker.point:g}% ({marker.low:g}–{marker.high:g}%)"
        axis.annotate(limits, (marker.high, y - .19), xytext=(6, 0), textcoords="offset points",
                      va="center", fontsize=8, color="#444444")
        table.append({"Marker": marker.label, "Population prevalence": label,
                      "Review-informed estimate (plausible range)": limits, "Runs": len(values)})
    axis.set_yticks(range(len(carriage.MARKERS)), [m.label for m in reversed(carriage.MARKERS)], fontsize=9)
    axis.set_xlim(0, axis.dataLim.xmax * 1.22)
    axis.set_xlabel("Percentage of all living people carrying the organism with the indicated resistance effect")
    axis.set_title("D. Selected resistant carriage markers in the whole population",
                   loc="left", fontsize=10, fontweight="bold")
    axis.legend(handles=[mpatches.Patch(color=_PAPER_SIM_COLOUR, label="Simulation"),
                         mpatches.Patch(color="#999999", label="Review-informed estimate")],
                fontsize=8, loc="lower right", frameon=False)
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="x", linewidth=.35, alpha=.45)
    return pd.DataFrame(table)


def make_supplementary_figure_s2_microbiome_resistance_reservoir(
    runs: list[dict],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    panel_a_rows, panel_a_problems = _sf2_panel_a_rows_from_runs(runs)
    carriers, class_rows, class_problems = _sf2_class_rows_from_runs(runs)
    panel_b = pd.DataFrame(carriers)
    if carriers:
        panel_b = panel_b.groupby("drug_class", as_index=False).agg(
            microbiome_resistance_percent=("microbiome_resistance_percent", "median"),
            carrier_days=("carrier_days", "median"), n=("carrier_days", "size"))
    markers = [r["carriage_review"]["markers"] for r in runs if "carriage_review" in r]
    show_d = bool(markers)
    panel_a = _sf2_summarise_panel_a(panel_a_rows)
    class_summary = _sf2_summarise_classes(class_rows)
    n_runs = len(runs)

    incomplete_d = show_d and any(len(carriage.rates(markers, m)) < n_runs for m in carriage.MARKERS)
    if panel_a.empty and panel_b.empty and not show_d:
        _sf2_placeholder(out_dir, agg, _SF2_REQUIRED_MESSAGE)
        print("  Supplementary Figure S2: placeholder (required microbiome resistance tables missing).")
        return

    panel_a_count = int(len(panel_a))
    class_count = len(panel_b)
    fig_height = max(8.2, 2.2 + 0.25 * max(panel_a_count, class_count, 16))
    fig = plt.figure(figsize=(17.5, fig_height + (3.2 if show_d else 0)), constrained_layout=True)
    grid = fig.add_gridspec(2 if show_d else 1, 3, width_ratios=[1.35, 1.05, 2.1],
                            height_ratios=[fig_height, 3.2] if show_d else [1], wspace=.05)
    axes = [fig.add_subplot(grid[0, i]) for i in range(3)]

    if panel_a.empty:
        _sf2_axis_placeholder(
            axes[0],
            "A. Resistance among carriers",
            "Bacteria burden table or Microbiome Resistance Prevalence (%) column missing.",
        )
    else:
        plot_a = panel_a.sort_values("microbiome_resistance_percent", ascending=True)
        y = np.arange(len(plot_a))
        axes[0].barh(y, plot_a["microbiome_resistance_percent"].to_numpy(float), color="#3F7F93")
        axes[0].set_yticks(y)
        axes[0].set_yticklabels(plot_a["bacterium"].values, fontsize=7.0, fontstyle="italic")
        axes[0].set_xlabel("Carriers with any resistance (%)", fontsize=9)
        axes[0].set_title(
            "A. Resistance among carriers",
            loc="left",
            fontsize=10,
            fontweight="bold",
        )
        axes[0].set_xlim(0, max(100.0, float(plot_a["microbiome_resistance_percent"].max()) * 1.05))
        axes[0].spines[["top", "right"]].set_visible(False)
        axes[0].grid(axis="x", linewidth=0.35, alpha=0.45)

    if panel_b.empty:
        _sf2_axis_placeholder(
            axes[1],
            "B. Carriage resistance by drug class",
            "No usable observations with carrier-days and class labels.",
        )
    else:
        plot_b = panel_b.sort_values("microbiome_resistance_percent", ascending=True)
        y = np.arange(len(plot_b))
        axes[1].barh(y, plot_b["microbiome_resistance_percent"].to_numpy(float), color="#2A9D8F")
        axes[1].set_yticks(y)
        axes[1].set_yticklabels(plot_b["drug_class"].values, fontsize=7.0)
        axes[1].set_xlabel("Carrier-day-weighted microbiome resistance (%)", fontsize=9)
        axes[1].set_title(
            "B. Carriage resistance by drug class",
            loc="left",
            fontsize=10,
            fontweight="bold",
        )
        axes[1].set_xlim(0, max(100.0, float(plot_b["microbiome_resistance_percent"].max()) * 1.05))
        axes[1].spines[["top", "right"]].set_visible(False)
        axes[1].grid(axis="x", linewidth=0.35, alpha=0.45)

    if class_summary.empty:
        _sf2_axis_placeholder(axes[2], "C. Carriage versus active infection",
                              "No pairs have both carrier-days and infection-days.")
    else:
        x = class_summary["microbiome_resistance_percent"].to_numpy(float)
        y_vals = class_summary["infection_resistance_percent"].to_numpy(float)
        sizes = np.clip(
            24.0 + 12.0 * np.log10(class_summary["carrier_days"].to_numpy(float) + 1.0),
            28.0,
            120.0,
        )
        axes[2].scatter(
            x, y_vals, s=sizes, color="#D1495B", alpha=0.78, edgecolor="white", linewidth=0.6, zorder=3,
        )
        lim = max(100.0, float(np.nanmax([np.nanmax(x), np.nanmax(y_vals)])) * 1.05)
        axes[2].plot([0, lim], [0, lim], color="#555", linestyle="--", linewidth=0.9)
        # Start below zero so that a marker at the origin is drawn whole.
        axes[2].set_xlim(-0.03 * lim, lim)
        axes[2].set_ylim(-0.03 * lim, lim)
        axes[2].set_xlabel("Microbiome resistance, carrier-day weighted (%)", fontsize=9)
        axes[2].set_ylabel("Active-infection resistance, infection-day weighted (%)", fontsize=9)
        axes[2].set_title(
            "C. Matched carriage and infection resistance",
            loc="left",
            fontsize=10,
            fontweight="bold",
        )
        axes[2].spines[["top", "right"]].set_visible(False)
        axes[2].grid(linewidth=0.35, alpha=0.45)
        outliers = class_summary.reindex(
            class_summary["difference_pp"].abs().sort_values(ascending=False).index
        ).head(5).sort_values("infection_resistance_percent")
        # Labels beside nearly equal values would overlap. List them in one column to the
        # right of every point, at least a line apart, each with a line to its own marker.
        label_x = float(np.nanmax(x)) + 0.04 * lim
        steps = 0.025 * lim * np.arange(len(outliers))
        label_y = outliers["infection_resistance_percent"].to_numpy(float)
        label_y = np.maximum.accumulate(label_y - steps) + steps
        label_y = np.minimum(label_y, 0.98 * lim - steps[::-1])
        for (_, row), text_y in zip(outliers.iterrows(), label_y):
            axes[2].annotate(
                str(row["drug_class"]),  # The name used in panel B and in the table.
                (float(row["microbiome_resistance_percent"]), float(row["infection_resistance_percent"])),
                xytext=(label_x, text_y),
                va="center",
                fontsize=8.0,
                bbox={"boxstyle": "square,pad=0.1", "facecolor": "white", "edgecolor": "none"},
                arrowprops={
                    "arrowstyle": "-", "color": "#555", "linewidth": 0.6,
                    "relpos": (0, 0.5), "shrinkA": 0, "shrinkB": 0,
                },
            )

    fig.suptitle(_SF2_TITLE, fontsize=11, fontweight="bold")

    extra_html = ""
    if show_d:
        marker_table = _sf2_panel_d(fig.add_subplot(grid[1, :]), markers)
        extra_html += "<h2>D. Population carriage of selected markers</h2>" + _html_table(marker_table)
    if not panel_b.empty:
        table_b = pd.DataFrame({
            "Drug class": panel_b.drug_class,
            "Resistance among carriers (%)": panel_b.microbiome_resistance_percent.map(_sf2_format_percent),
            "Carrier-days across drug pairs": panel_b.carrier_days.map(_sf2_format_days),
            "Runs": panel_b.n,
        })
        extra_html += "<h2>B. Carriage observations by class</h2>" + _html_table(table_b)
    if not class_summary.empty:
        class_table_base = class_summary.copy()
        class_table_base["abs_difference"] = class_table_base["difference_pp"].abs()
        class_table_base = class_table_base.sort_values("abs_difference", ascending=False)
        class_table = pd.DataFrame({
            "Drug class": class_table_base["drug_class"],
            "Microbiome resistance (%)": class_table_base["microbiome_resistance_percent"].map(_sf2_format_percent),
            "Infection resistance (%)": class_table_base["infection_resistance_percent"].map(_sf2_format_percent),
            "Difference: microbiome minus infection (pp)": class_table_base["difference_pp"].map(_sf2_format_percent),
            "Carrier days": class_table_base["carrier_days"].map(_sf2_format_days),
            "Infection days": class_table_base["infection_days"].map(_sf2_format_days),
            "Number of bacterium-drug rows included": class_table_base["included_rows"].map(_sf2_format_int),
            "Reliability flag": class_table_base["reliability_flag"],
        })
        extra_html += "<h2>C. Drug classes with matched carriage and infection data</h2>\n"
        extra_html += _html_table(class_table)
    if not panel_a.empty:
        bacterium_table = pd.DataFrame({
            "Bacterium": panel_a["bacterium"],
            "Carriers with any resistance (%)": panel_a["microbiome_resistance_percent"].map(_sf2_format_percent),
            "Carriage simulation (%)": panel_a["carriage_simulation_percent"].map(_sf2_format_percent),
            "Reliability flag": np.where(
                pd.to_numeric(panel_a["carriage_simulation_percent"], errors="coerce") < 0.1,
                "low carriage prevalence",
                "",
            ),
        })
        extra_html += "<h2>Bacterium-Level Microbiome Reservoir Table</h2>\n"
        extra_html += _html_table(bacterium_table)

    footnotes = [
        "Microbiome resistance describes resistance in the simulated microbiome / carriage reservoir. "
        "It is not restricted to active infections and should not be interpreted as clinical isolate resistance.",
        "A divides carrier-days with a positive resistance effect for any model drug by all carrier-days "
        "of that bacterium. A person can carry several organisms.",
        "B uses all eligible drug–organism pairs with carrier-days, even when there were no infections. "
        "C uses only pairs observed in both settings and labels up to five largest differences. "
        "Carriage and infection percentages are weighted by their respective days for each pair. "
        "The same day may contribute to multiple drugs. Negligible-potency pairs are excluded from B and C.",
        "Because this figure uses resistance benchmarks from the calibration summary, the values reflect the 2022-2025 "
        "calibration window unless otherwise stated.",
        "Class estimates are descriptive. The plausible marker ranges are unscored.",
        f"Values are medians across {n_runs} calibration summary run{'s' if n_runs != 1 else ''}; "
        "run-level weighted numerators and denominators are calculated before cross-run summarisation.",
    ]
    if show_d:
        footnotes.extend([
            "D counts marker-positive carrier-days per 100 living person-days, including non-carriers "
            "in the denominator. B, C and D use start-of-day carriage and the preceding closing counts. "
            "A uses end-of-day counts.",
            "Ceftriaxone, flucloxacillin and vancomycin resistance effects approximate ESBL-producing "
            "E. coli, MRSA and vancomycin-resistant E. faecium respectively. Positive model effects can "
            "differ from laboratory phenotypes. VRE studies can include other enterococci.",
            "Grey whiskers show review-informed plausible ranges. Burgundy whiskers show 5th–95th percentiles across "
            "repeated runs. Source populations differ in age, sampling, body site and healthcare contact.",
        ])
        if any(m and m["omitted"] for m in markers):
            footnotes.append("A missing previous close excludes the first observation day for that run.")
    problems = panel_a_problems + class_problems
    if problems:
        footnotes.append("Parser notes: " + " ".join(problems[:4]))
    if n_runs > 1:
        footnotes.append("Panels A–C omit run intervals for readability.")

    _save_figure(
        fig,
        out_dir,
        _SF2_STEM,
        _SF2_TITLE,
        "Microbiome resistance reservoir summaries from calibration_summary_*.txt.",
        footnotes,
        agg=agg,
        extra_html=extra_html,
        status="partial" if panel_a.empty or class_summary.empty or incomplete_d else None,
    )
    status = "real data"
    if panel_a.empty or class_summary.empty:
        status = "partial data"
    print(
        "  Supplementary Figure S2: "
        f"{status}; {panel_a_count} bacterium row{'s' if panel_a_count != 1 else ''} "
        f"and {class_count} drug class{'es' if class_count != 1 else ''}."
    )


_SF3_TITLE = "Supplementary Figure S3. Carrier versus non-carrier infection incidence, 2022\u20132025"
_SF3_STEM = _report_stem("make_supplementary_figure_s3_carrier_vs_non_carrier_incidence")
_SF3_REQUIRED_MESSAGE = (
    "Supplementary Figure S3 requires simulation_summary columns for carrier/non-carrier "
    "at-risk person-days and new infections by bacterium."
)
_SF3_REQUIRED_COLUMNS = [
    "carrier_at_risk_person_days_by_bacteria",
    "non_carrier_at_risk_person_days_by_bacteria",
    "infection_acquisition_events_in_preexisting_carriers_by_bacteria",
    "infection_acquisition_events_in_preexisting_non_carriers_by_bacteria",
]
_SF3_ANY_R_COLUMNS = [
    "infection_acquisition_events_with_any_r_in_preexisting_carriers_by_bacteria",
    "infection_acquisition_events_with_any_r_in_preexisting_non_carriers_by_bacteria",
]


def _sf3_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    fig, ax = plt.subplots(figsize=(10, 3.8))
    _sf2_axis_placeholder(ax, _SF3_TITLE, message)
    fig.subplots_adjust(left=0.03, right=0.97, top=0.88, bottom=0.08)
    _save_figure(fig, out_dir, _SF3_STEM, _SF3_TITLE, escape(message), [], agg=agg, status="unavailable")


def _sf3_vector_cell_to_array(value: object, target_len: int) -> np.ndarray:
    arr = np.zeros(target_len, dtype=float)
    values = _figure_15_parse_vector_cell(value)
    limit = min(len(values), target_len)
    if limit:
        arr[:limit] = np.asarray(values[:limit], dtype=float)
    return arr


def _sf3_sum_vector_column(df: pd.DataFrame, column: str, target_len: int) -> np.ndarray:
    """Sum a count vector. An incomplete or damaged cell raises instead of counting as zero."""
    return _st1_sum_vector_column(df, column, target_len)


def _sf3_rate_per_100k(events: float, person_days: float) -> float:
    if not np.isfinite(events) or not np.isfinite(person_days) or person_days <= 0.0:
        return np.nan
    return 100000.0 * float(events) / (float(person_days) / 365.0)


def _sf3_ratio(numerator_rate: float, denominator_rate: float) -> float:
    if not np.isfinite(numerator_rate) or not np.isfinite(denominator_rate):
        return np.nan
    if denominator_rate == 0.0:
        if numerator_rate > 0.0:
            return np.inf
        return np.nan
    return numerator_rate / denominator_rate


def _sf3_median_with_inf(values: pd.Series) -> float:
    numeric = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    finite = numeric[np.isfinite(numeric)]
    if finite.size:
        return float(np.nanmedian(finite))
    if np.isposinf(numeric).any():
        return np.inf
    return np.nan


def _sf3_rows_from_csvs(csv_paths: list[Path]) -> tuple[list[dict[str, object]], list[str], bool]:
    rows: list[dict[str, object]] = []
    problems: list[str] = []
    any_r_seen = False
    target_len = len(_F15_KNOWN_BACTERIA_SLUGS)
    optional = ["policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step"]

    for csv_path in csv_paths:
        header = _simulation_csv_column_names(csv_path)
        if header is None:
            problems.append(f"{csv_path.name}: could not read simulation CSV header.")
            continue

        missing = [column for column in _SF3_REQUIRED_COLUMNS if column not in header]
        if missing:
            problems.append(f"{csv_path.name}: missing {', '.join(missing)}.")
            continue

        has_any_r = all(column in header for column in _SF3_ANY_R_COLUMNS)
        any_r_seen = any_r_seen or has_any_r
        wanted = set(_SF3_REQUIRED_COLUMNS + optional)
        if has_any_r:
            wanted.update(_SF3_ANY_R_COLUMNS)

        try:
            df = _read_csv_selected(csv_path, wanted)
        except (FileNotFoundError, ValueError, OSError) as exc:
            problems.append(f"{csv_path.name}: could not read required columns ({exc}).")
            continue
        if df.empty:
            problems.append(f"{csv_path.name}: simulation CSV has no rows.")
            continue

        if "policy_option" in df.columns:
            policy = pd.to_numeric(df["policy_option"], errors="coerce")
            df = df[policy.eq(0)].copy()
        years = _simulation_year_series(df)
        df = df[(years >= 2022.0) & (years < 2026.0)].copy()
        if df.empty:
            problems.append(f"{csv_path.name}: no baseline-policy rows in 2022-2025.")
            continue

        if "run_id" not in df.columns:
            df["run_id"] = csv_path.stem
        for run_id, group in df.groupby("run_id", dropna=False):
            try:
                carrier_days, non_carrier_days, carrier_events, non_carrier_events = (
                    _sf3_sum_vector_column(group, column, target_len)
                    for column in _SF3_REQUIRED_COLUMNS
                )
                if has_any_r:
                    carrier_any_r_events, non_carrier_any_r_events = (
                        _sf3_sum_vector_column(group, column, target_len)
                        for column in _SF3_ANY_R_COLUMNS
                    )
                else:
                    carrier_any_r_events = np.full(target_len, np.nan)
                    non_carrier_any_r_events = np.full(target_len, np.nan)
            except ValueError as exc:
                problems.append(f"{csv_path.name}: {exc}.")
                continue

            for b_idx, slug in enumerate(_F15_KNOWN_BACTERIA_SLUGS):
                carrier_rate = _sf3_rate_per_100k(carrier_events[b_idx], carrier_days[b_idx])
                non_carrier_rate = _sf3_rate_per_100k(
                    non_carrier_events[b_idx], non_carrier_days[b_idx]
                )
                any_r_carrier_rate = _sf3_rate_per_100k(
                    carrier_any_r_events[b_idx], carrier_days[b_idx]
                )
                any_r_non_carrier_rate = _sf3_rate_per_100k(
                    non_carrier_any_r_events[b_idx], non_carrier_days[b_idx]
                )
                rows.append({
                    "source": csv_path.name,
                    "run": str(run_id),
                    "bacterium_idx": b_idx,
                    "bacterium": _figure_15_bacterium_label(slug),
                    "carrier_py": carrier_days[b_idx] / 365.0,
                    "non_carrier_py": non_carrier_days[b_idx] / 365.0,
                    "carrier_events": carrier_events[b_idx],
                    "non_carrier_events": non_carrier_events[b_idx],
                    "carrier_rate": carrier_rate,
                    "non_carrier_rate": non_carrier_rate,
                    "rate_ratio": _sf3_ratio(carrier_rate, non_carrier_rate),
                    "carrier_any_r_events": carrier_any_r_events[b_idx],
                    "non_carrier_any_r_events": non_carrier_any_r_events[b_idx],
                    "carrier_any_r_rate": any_r_carrier_rate,
                    "non_carrier_any_r_rate": any_r_non_carrier_rate,
                    "any_r_rate_ratio": _sf3_ratio(any_r_carrier_rate, any_r_non_carrier_rate),
                    "any_r_available": has_any_r,
                })
    return rows, problems, any_r_seen


def _sf3_reliability_flag(row: pd.Series) -> str:
    flags: list[str] = []
    carrier_py = float(row.get("carrier_py", np.nan))
    non_carrier_py = float(row.get("non_carrier_py", np.nan))
    carrier_events = float(row.get("carrier_events", np.nan))
    non_carrier_events = float(row.get("non_carrier_events", np.nan))
    carrier_rate = float(row.get("carrier_rate", np.nan))
    non_carrier_rate = float(row.get("non_carrier_rate", np.nan))

    if not np.isfinite(carrier_py) or carrier_py <= 0.0 or not np.isfinite(non_carrier_py) or non_carrier_py <= 0.0:
        flags.append("zero denominator")
    if np.isfinite(carrier_py) and 0.0 < carrier_py < 100.0:
        flags.append("low carrier denominator")
    if np.isfinite(non_carrier_py) and 0.0 < non_carrier_py < 100.0:
        flags.append("low non-carrier denominator")
    if np.isfinite(carrier_events) and carrier_events < 20.0:
        flags.append("low carrier events")
    if np.isfinite(non_carrier_events) and non_carrier_events < 20.0:
        flags.append("low non-carrier events")
    if np.isfinite(non_carrier_rate) and non_carrier_rate == 0.0:
        if np.isfinite(carrier_rate) and carrier_rate > 0.0:
            flags.append("zero comparison rate")
        elif np.isfinite(carrier_rate) and carrier_rate == 0.0:
            flags.append("zero comparison rate")
    return "; ".join(dict.fromkeys(flags))


def _sf3_summarise(rows: list[dict[str, object]]) -> pd.DataFrame:
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    summary = (
        df.groupby(["bacterium_idx", "bacterium"], as_index=False)
        .agg(
            carrier_py=("carrier_py", "median"),
            non_carrier_py=("non_carrier_py", "median"),
            carrier_events=("carrier_events", "median"),
            non_carrier_events=("non_carrier_events", "median"),
            carrier_rate=("carrier_rate", "median"),
            non_carrier_rate=("non_carrier_rate", "median"),
            rate_ratio=("rate_ratio", _sf3_median_with_inf),
            carrier_any_r_events=("carrier_any_r_events", "median"),
            non_carrier_any_r_events=("non_carrier_any_r_events", "median"),
            carrier_any_r_rate=("carrier_any_r_rate", "median"),
            non_carrier_any_r_rate=("non_carrier_any_r_rate", "median"),
            any_r_rate_ratio=("any_r_rate_ratio", _sf3_median_with_inf),
            # Each CSV emits one row per run and bacterium, including repeats.
            n_runs=("run", "size"),
        )
        .reset_index(drop=True)
    )
    summary["reliability_flag"] = summary.apply(_sf3_reliability_flag, axis=1)
    finite_ratio = pd.to_numeric(summary["rate_ratio"], errors="coerce").replace([np.inf, -np.inf], np.nan)
    max_finite = float(finite_ratio.max()) if finite_ratio.notna().any() else 1.0
    summary["ratio_sort"] = np.where(
        np.isposinf(summary["rate_ratio"]),
        max(max_finite * 1.5, 10.0),
        pd.to_numeric(summary["rate_ratio"], errors="coerce").fillna(-1.0),
    )
    summary = summary.sort_values(
        ["ratio_sort", "carrier_rate", "non_carrier_rate"],
        ascending=[False, False, False],
    ).reset_index(drop=True)
    return summary


def _sf3_format_number(value: object, digits: int = 1) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if np.isposinf(value_f):
        return "\u221e"
    if not np.isfinite(value_f):
        return "\u2014"
    if abs(value_f) >= 1000.0:
        return f"{value_f:,.0f}"
    return f"{value_f:,.{digits}f}"


def _sf3_format_count(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{int(np.rint(value_f)):,}"


def _sf3_plot_rate_panel(ax, plot_df: pd.DataFrame) -> None:
    y = np.arange(len(plot_df))
    carrier = pd.to_numeric(plot_df["carrier_rate"], errors="coerce").to_numpy(dtype=float)
    non_carrier = pd.to_numeric(plot_df["non_carrier_rate"], errors="coerce").to_numpy(dtype=float)
    for idx, (x_carrier, x_non_carrier) in enumerate(zip(carrier, non_carrier)):
        if np.isfinite(x_carrier) and np.isfinite(x_non_carrier):
            ax.plot([x_non_carrier, x_carrier], [idx, idx], color="#B8B8B8", linewidth=0.8, zorder=1)
            continue
        # Name the missing rate beside the other group's marker, or at zero if both are missing.
        if np.isfinite(x_carrier):
            text, x_text = "Non-carrier N/A", x_carrier
        elif np.isfinite(x_non_carrier):
            text, x_text = "Carrier N/A", x_non_carrier
        else:
            text, x_text = "N/A", 0.0
        ax.annotate(
            text, (x_text, idx), xytext=(6, 0), textcoords="offset points",
            va="center", fontsize=7, color="#666666", annotation_clip=False,
        )
    # A zero rate lies on the axis. Without clipping, its whole marker stays visible.
    ax.scatter(non_carrier, y, color="#4E79A7", s=26, label="Non-carrier", clip_on=False, zorder=3)
    ax.scatter(carrier, y, color="#D1495B", s=26, label="Carrier", clip_on=False, zorder=3)
    ax.set_xlabel("New active infection incidence per 100,000 at-risk person-years", fontsize=8.7)
    ax.set_title("A. Incidence among carriers and non-carriers", loc="left", fontsize=10, fontweight="bold")
    all_rates = np.concatenate([carrier[np.isfinite(carrier)], non_carrier[np.isfinite(non_carrier)]])
    positive = all_rates[all_rates > 0.0]
    if positive.size and float(np.nanmax(positive) / max(np.nanmin(positive), 1e-12)) > 100.0:
        ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(0.0, float(positive.max()) * 1.25 if positive.size else 1.0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", linewidth=0.35, alpha=0.45)
    ax.legend(loc="lower right", fontsize=8, frameon=False)


def _sf3_plot_ratio_panel(ax, plot_df: pd.DataFrame) -> None:
    y = np.arange(len(plot_df))
    ratios = pd.to_numeric(plot_df["rate_ratio"], errors="coerce").to_numpy(dtype=float)
    finite_positive = ratios[np.isfinite(ratios) & (ratios > 0.0)]
    # A log axis has no place for zero or infinity. Mark both beyond the other ratios.
    floor = min(float(np.nanmin(finite_positive)) / 1.5, 0.1) if finite_positive.size else 0.1
    cap = max(float(np.nanmax(finite_positive)) * 1.5, 10.0) if finite_positive.size else 10.0
    plot_x = np.full(len(plot_df), np.nan)
    marker = np.full(len(plot_df), "o", dtype=object)
    for idx, ratio in enumerate(ratios):
        if np.isposinf(ratio):
            plot_x[idx] = cap
            marker[idx] = ">"
        elif ratio == 0.0:
            plot_x[idx] = floor
            marker[idx] = "<"
        elif np.isfinite(ratio) and ratio > 0.0:
            plot_x[idx] = ratio
        else:
            ax.text(
                0.012, idx, "N/A", transform=ax.get_yaxis_transform(),
                va="center", fontsize=7, color="#666666",
            )
    ax.axvline(1.0, color="#555", linestyle="--", linewidth=0.9)
    for symbol, colour, label in [
        ("o", "#6A4C93", "Finite ratio"),
        (">", "#D1495B", "Infinite, capped for display"),
        ("<", "#6A4C93", "Zero, placed at the left edge"),
    ]:
        mask = (marker == symbol) & np.isfinite(plot_x)
        if mask.any():
            ax.scatter(plot_x[mask], y[mask], marker=symbol, s=28, color=colour, label=label, zorder=3)
    ax.set_xscale("log")
    shown = plot_x[np.isfinite(plot_x)]
    lower = min(float(shown.min()) / 1.5, 1.0 / 3.0) if shown.size else 1.0 / 3.0
    upper = max(float(shown.max()) * 1.5, 3.0) if shown.size else 3.0
    ax.set_xlim(lower, upper)
    ax.set_xlabel("Carrier / non-carrier incidence rate ratio", fontsize=8.7)
    ax.set_title("B. Incidence rate ratio", loc="left", fontsize=10, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", linewidth=0.35, alpha=0.45)
    if (marker != "o").any():
        ax.legend(loc="lower right", fontsize=8, frameon=False)


def make_supplementary_figure_s3_carrier_vs_non_carrier_incidence(
    csv_paths: list[Path],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    rows, problems, any_r_available = _sf3_rows_from_csvs(csv_paths)
    problems.extend(_paper_unmatched_snapshots(agg, len(csv_paths)))
    summary = _sf3_summarise(rows)
    if summary.empty:
        message = _SF3_REQUIRED_MESSAGE
        if problems:
            message += " Parser notes: " + " ".join(problems[:3])
        _sf3_placeholder(out_dir, agg, message)
        print("  Supplementary Figure S3: placeholder (required simulation summary fields missing).")
        return

    fig_height = max(8.0, 2.0 + 0.24 * len(summary))
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(15.5, fig_height),
        constrained_layout=True,
        gridspec_kw={"width_ratios": [1.25, 0.9], "wspace": 0.12},
    )
    plot_df = summary.copy()
    _sf3_plot_rate_panel(axes[0], plot_df)
    _sf3_plot_ratio_panel(axes[1], plot_df)
    # Autoscaling skips undefined values, which shifted the ratios against the row labels.
    # Fix the same rows in both panels. The space below the last row holds the legends.
    for ax, labels in zip(axes, (plot_df["bacterium"].tolist(), [])):
        ax.set_yticks(np.arange(len(plot_df)))
        ax.set_yticklabels(labels, fontsize=6.7, fontstyle="italic")
        ax.set_ylim(len(plot_df) + 1, -1)
    fig.suptitle(_SF3_TITLE, fontsize=11, fontweight="bold")

    table_data = {
        "Bacterium": summary["bacterium"],
        "Carrier person-years at risk": summary["carrier_py"].map(lambda v: _sf3_format_number(v, 1)),
        "Non-carrier person-years at risk": summary["non_carrier_py"].map(lambda v: _sf3_format_number(v, 1)),
        "New infections among carriers": summary["carrier_events"].map(_sf3_format_count),
        "New infections among non-carriers": summary["non_carrier_events"].map(_sf3_format_count),
        "Carrier incidence per 100,000 person-years": summary["carrier_rate"].map(lambda v: _sf3_format_number(v, 1)),
        "Non-carrier incidence per 100,000 person-years": summary["non_carrier_rate"].map(lambda v: _sf3_format_number(v, 1)),
        "Carrier/non-carrier rate ratio": summary["rate_ratio"].map(lambda v: _sf3_format_number(v, 2)),
        "Reliability flag": summary["reliability_flag"],
    }
    if any_r_available:
        table_data.update({
            "New any-R infections among carriers": summary["carrier_any_r_events"].map(_sf3_format_count),
            "New any-R infections among non-carriers": summary["non_carrier_any_r_events"].map(_sf3_format_count),
            "Carrier any-R incidence per 100,000 person-years": summary["carrier_any_r_rate"].map(lambda v: _sf3_format_number(v, 1)),
            "Non-carrier any-R incidence per 100,000 person-years": summary["non_carrier_any_r_rate"].map(lambda v: _sf3_format_number(v, 1)),
            "Any-R carrier/non-carrier rate ratio": summary["any_r_rate_ratio"].map(lambda v: _sf3_format_number(v, 2)),
        })
    extra_html = "<h2>Bacterium-Level Carrier vs Non-Carrier Incidence</h2>\n"
    extra_html += _html_table(pd.DataFrame(table_data))

    n_runs = int(max(summary["n_runs"].max(), 1))
    footnotes = [
        "Carrier status is assessed before infection acquisition in each daily timestep. "
        "Carriers are people with microbiome/carriage presence for the bacterium and no active "
        "infection with that bacterium at the start of the timestep. Non-carriers have no "
        "microbiome/carriage presence and no active infection with that bacterium. Incident "
        "events are successful infection acquisitions occurring later in that timestep.",
        "Rates use at-risk person-years as the denominator. People already actively infected "
        "with the bacterium are excluded from both carrier and non-carrier denominators for that "
        "bacterium, as are people whose earlier infection with it is still fading.",
        "This figure is a structural diagnostic of the carriage-to-infection pathway. It should "
        "not be interpreted as an external epidemiological estimate unless separately calibrated.",
        "Rates and rate ratios are calculated within each run from summed 2022-2025 baseline-policy "
        "numerators and denominators, then summarised as medians across runs. N/A in the chart and "
        "\u2014 in the table mark a value that cannot be calculated, because a group had no person-years "
        "at risk or, for a ratio, neither group had an infection.",
        f"Values are raw simulated counts and rates from {n_runs} simulation run{'s' if n_runs != 1 else ''}; "
        "5th-95th intervals are omitted to keep the paired-bacterium figure readable.",
    ]
    if any_r_available:
        footnotes.append(
            "Any-R incident infections are classified using the same infection-level any-R threshold "
            "used elsewhere in the simulation summaries."
        )
    else:
        footnotes.append("Any-R carrier/non-carrier rates were not available for this run.")
    if problems:
        footnotes.append("Parser notes: " + escape(" ".join(problems[:4])))

    has_rates = np.isfinite(summary[["carrier_rate", "non_carrier_rate"]].to_numpy(float)).any()
    if not (has_rates or summary["rate_ratio"].gt(0).any()):
        status = "table-only"
    else:
        status = "partial" if problems else None
    # A skipped CSV makes the run count in the shared run details wrong for this page.
    _save_figure(
        fig,
        out_dir,
        _SF3_STEM,
        _SF3_TITLE,
        "Baseline-policy carrier versus non-carrier infection incidence using simulation_summary_*.csv aggregate fields.",
        footnotes,
        agg=agg if not problems else None,
        extra_html=extra_html,
        status=status,
    )
    print(
        "  Supplementary Figure S3: real data; "
        f"{len(summary)} bacterium row{'s' if len(summary) != 1 else ''}; "
        f"any-R {'included' if any_r_available else 'not available'}."
    )


_SF4_TITLE = "Figure 12. Modelled resistance mechanisms by bacterium, 2022\u20132025"
_SF4_STEM = _report_stem("make_figure_12_resistance_mechanisms_by_bacterium")
_SF4_REQUIRED_MESSAGE = (
    "Figure 12 requires daily simulation_summary observations for all of 2022\u20132025: active "
    "infection-days by bacterium and the active infections carrying each resistance mechanism, "
    "named <bacterium>_infected_with_<mechanism>."
)
_SF4_HEATMAP_COLOURS = (
    "#FFF7F9",
    "#F4E2E7",
    "#D88FA3",
    "#C3607E",
    "#A73A60",
    "#74183B",
    "#300713",
)
# Undefined percentages. The palest colour above means 0%, so this grey must look different.
_SF4_UNDEFINED_COLOUR = "#E0E0E0"
# The model year has 365 days. Larger daily counts could not be totalled exactly.
_SF4_DAYS = range((2022 - _F1_SIM_EPOCH_YEAR) * 365, (2026 - _F1_SIM_EPOCH_YEAR) * 365)
_SF4_MAX_DAILY_COUNT = 2**53 // len(_SF4_DAYS)
_SF4_ACQUISITION_COLUMNS = (
    "infection_acquisition_events_by_bacteria",
    "new_active_infections_by_bacteria",
)

# Broad groups for the definitions table only. The AMR model does not collect the
# grouped mechanism-family columns or a count of infections with any mechanism.
_SF4_MECHANISM_FAMILIES: list[dict[str, object]] = [
    {
        "slug": "beta_lactamase_esbl_or_broad",
        "label": "ESBL / broad beta-lactam",
        "short_label": "ESBL /\nbroad BL",
        "variants": [
            "ResistanceMechanism::EnzymeEsblCtxM",
            "ResistanceMechanism::EnzymeEsblTem",
            "ResistanceMechanism::EnzymeEsblShv",
            "ResistanceMechanism::TargetSitePbp2aMecA",
            "ResistanceMechanism::EnzymeBlaZ",
            "ResistanceMechanism::EnzymeNarrowSpectrumGramNegativePenicillinase",
            "ResistanceMechanism::MutationPbpMosaic",
        ],
        "notes": "Includes ESBL enzymes and broad beta-lactam target/penicillinase mechanisms.",
    },
    {
        "slug": "ampc",
        "label": "AmpC",
        "short_label": "AmpC",
        "variants": [
            "ResistanceMechanism::EnzymeAmpcCmy",
            "ResistanceMechanism::EnzymeAmpcDha",
            "ResistanceMechanism::MutationAmpCDerepression",
        ],
        "notes": "Plasmid AmpC enzymes and chromosomal AmpC derepression.",
    },
    {
        "slug": "carbapenemase",
        "label": "Carbapenemase",
        "short_label": "Carbapen-\nemase",
        "variants": [
            "ResistanceMechanism::EnzymeKpc",
            "ResistanceMechanism::EnzymeNdmVim",
            "ResistanceMechanism::EnzymeOxa48",
            "ResistanceMechanism::EnzymeOxaAcinetobacter",
        ],
        "notes": "KPC, metallo-beta-lactamase, OXA-48, and Acinetobacter OXA carbapenemases.",
    },
    {
        "slug": "porin_loss",
        "label": "Porin / siderophore uptake",
        "short_label": "Porin /\nuptake",
        "variants": [
            "ResistanceMechanism::PorinLossOmpk35_36",
            "ResistanceMechanism::PorinLossOprd",
            "ResistanceMechanism::MutationSiderophoreUptake",
        ],
        "notes": "Specific porin-loss mechanisms and reduced cefiderocol siderophore uptake.",
    },
    {
        "slug": "efflux",
        "label": "Efflux",
        "short_label": "Efflux",
        "variants": [
            "ResistanceMechanism::EffluxAcrabTolc",
            "ResistanceMechanism::EffluxMexxyOprm",
            "ResistanceMechanism::GlobalEffluxPump",
            "ResistanceMechanism::EffluxMtrCde",
        ],
        "notes": "Specific and global efflux mechanisms.",
    },
    {
        "slug": "fluoroquinolone_target_or_qnr",
        "label": "Fluoroquinolone target / qnr",
        "short_label": "FQ target\n/ qnr",
        "variants": [
            "ResistanceMechanism::MutationGyrAPrimary",
            "ResistanceMechanism::MutationGyrAParCSecondary",
            "ResistanceMechanism::ProtectionQnr",
        ],
        "notes": "Chromosomal quinolone target mutations and qnr protection.",
    },
    {
        "slug": "macrolide_lincosamide_ribosomal",
        "label": "Macrolide / lincosamide / ribosomal",
        "short_label": "MLS /\nribosomal",
        "variants": [
            "ResistanceMechanism::TargetSiteErmB",
            "ResistanceMechanism::EnzymeMphA",
            "ResistanceMechanism::Mutation23sRrna",
        ],
        "notes": "Ribosomal methylation, macrolide phosphotransferase, and 23S rRNA macrolide mechanisms.",
    },
    {
        "slug": "aminoglycoside_ribosomal_or_enzyme",
        "label": "Aminoglycoside",
        "short_label": "Amino-\nglycoside",
        "variants": [
            "ResistanceMechanism::Enzyme16sRrmt",
            "ResistanceMechanism::EnzymeAacAph",
        ],
        "notes": "16S rRNA methyltransferase and aminoglycoside-modifying enzymes.",
    },
    {
        "slug": "phenicol_oxazolidinone",
        "label": "Phenicol / oxazolidinone",
        "short_label": "Phenicol /\noxazolid.",
        "variants": [
            "ResistanceMechanism::TargetSiteCfr",
            "ResistanceMechanism::EnzymeCat",
            "ResistanceMechanism::Mutation23sRrnaOxazolidinone",
        ],
        "notes": "Phenicol acetyltransferase, cfr, and oxazolidinone 23S rRNA mechanisms.",
    },
    {
        "slug": "tetracycline",
        "label": "Tetracycline",
        "short_label": "Tetra-\ncycline",
        "variants": [
            "ResistanceMechanism::ProtectionTetM",
            "ResistanceMechanism::EffluxTetAbc",
            "ResistanceMechanism::Mutation16sRrnaTetracycline",
        ],
        "notes": "Ribosomal protection, tetracycline efflux, and 16S rRNA target mutation.",
    },
    {
        "slug": "folate_pathway",
        "label": "Folate pathway",
        "short_label": "Folate\npathway",
        "variants": ["ResistanceMechanism::MutationFolatePathway"],
        "notes": "Sulfonamide/trimethoprim pathway marker.",
    },
    {
        "slug": "colistin",
        "label": "Colistin",
        "short_label": "Colistin",
        "variants": [
            "ResistanceMechanism::ModificationMcr1",
            "ResistanceMechanism::MutationPolymyxinRegulatory",
        ],
        "notes": "mcr-1 and polymyxin regulatory/lipid-A pathways.",
    },
    {
        "slug": "rifampicin",
        "label": "Rifampicin",
        "short_label": "Rifampicin",
        "variants": ["ResistanceMechanism::MutationRpoB"],
        "notes": "rpoB target mutation family.",
    },
    {
        "slug": "fosfomycin_nitrofuran",
        "label": "Fosfomycin / nitrofuran",
        "short_label": "Fosfo. /\nnitrofuran",
        "variants": [
            "ResistanceMechanism::MutationNitroreductase",
            "ResistanceMechanism::EnzymeFos",
        ],
        "notes": "Nitroreductase and fosfomycin enzyme mechanisms.",
    },
    {
        "slug": "daptomycin_fusidic",
        "label": "Daptomycin / fusidic",
        "short_label": "Dapto. /\nfusidic",
        "variants": [
            "ResistanceMechanism::MutationMprF",
            "ResistanceMechanism::MutationLiafsrCls",
            "ResistanceMechanism::ProtectionFusB",
        ],
        "notes": "Membrane/cell-envelope daptomycin mechanisms and fusidic-acid protection.",
    },
    {
        "slug": "glycopeptide",
        "label": "Glycopeptide target",
        "short_label": "Glyco-\npeptide",
        "variants": [
            "ResistanceMechanism::TargetSiteVanA",
            "ResistanceMechanism::TargetSiteVanB",
        ],
        "notes": "vanA and vanB glycopeptide target mechanisms.",
    },
]


_SF4_EXACT_MECHANISMS: list[dict[str, str]] = [
    {"variant": "ResistanceMechanism::EnzymeEsblCtxM", "slug": "enzyme_esbl_ctx_m", "label": "ESBL CTX-M"},
    {"variant": "ResistanceMechanism::EnzymeEsblTem", "slug": "enzyme_esbl_tem", "label": "ESBL TEM"},
    {"variant": "ResistanceMechanism::EnzymeEsblShv", "slug": "enzyme_esbl_shv", "label": "ESBL SHV"},
    {"variant": "ResistanceMechanism::EnzymeKpc", "slug": "enzyme_kpc", "label": "KPC"},
    {"variant": "ResistanceMechanism::EnzymeNdmVim", "slug": "enzyme_ndm_vim", "label": "NDM/VIM"},
    {"variant": "ResistanceMechanism::EnzymeOxa48", "slug": "enzyme_oxa_48", "label": "OXA-48"},
    {"variant": "ResistanceMechanism::EnzymeAmpcCmy", "slug": "enzyme_ampc_cmy", "label": "AmpC CMY"},
    {"variant": "ResistanceMechanism::EnzymeAmpcDha", "slug": "enzyme_ampc_dha", "label": "AmpC DHA"},
    {"variant": "ResistanceMechanism::MutationAmpCDerepression", "slug": "mutation_ampc_derepression", "label": "AmpC derepression"},
    {"variant": "ResistanceMechanism::TargetSitePbp2aMecA", "slug": "target_site_pbp2a_meca", "label": "PBP2a mecA"},
    {"variant": "ResistanceMechanism::TargetSiteVanA", "slug": "target_site_van_a", "label": "vanA"},
    {"variant": "ResistanceMechanism::TargetSiteVanB", "slug": "target_site_van_b", "label": "vanB"},
    {"variant": "ResistanceMechanism::MutationGyrAPrimary", "slug": "mutation_gyra_primary", "label": "gyrA primary"},
    {"variant": "ResistanceMechanism::MutationGyrAParCSecondary", "slug": "mutation_gyra_parc_secondary", "label": "gyrA/parC secondary"},
    {"variant": "ResistanceMechanism::ProtectionQnr", "slug": "protection_qnr", "label": "qnr protection"},
    {"variant": "ResistanceMechanism::Enzyme16sRrmt", "slug": "enzyme_16s_rrmt", "label": "16S rRNA methyltransferase"},
    {"variant": "ResistanceMechanism::TargetSiteErmB", "slug": "target_site_erm_b", "label": "ermB"},
    {"variant": "ResistanceMechanism::TargetSiteCfr", "slug": "target_site_cfr", "label": "cfr"},
    {"variant": "ResistanceMechanism::EnzymeCat", "slug": "enzyme_cat", "label": "CAT"},
    {"variant": "ResistanceMechanism::EffluxAcrabTolc", "slug": "efflux_acrab_tolc", "label": "AcrAB-TolC"},
    {"variant": "ResistanceMechanism::EffluxMexxyOprm", "slug": "efflux_mexxy_oprm", "label": "MexXY-OprM"},
    {"variant": "ResistanceMechanism::PorinLossOmpk35_36", "slug": "porin_loss_ompk35_36", "label": "OmpK35/36 loss"},
    {"variant": "ResistanceMechanism::PorinLossOprd", "slug": "porin_loss_oprd", "label": "OprD loss"},
    {"variant": "ResistanceMechanism::ModificationMcr1", "slug": "modification_mcr_1", "label": "mcr-1"},
    {"variant": "ResistanceMechanism::MutationPolymyxinRegulatory", "slug": "mutation_polymyxin_regulatory", "label": "polymyxin regulatory"},
    {"variant": "ResistanceMechanism::GlobalEffluxPump", "slug": "global_efflux_pump", "label": "global efflux pump"},
    {"variant": "ResistanceMechanism::MutationSiderophoreUptake", "slug": "mutation_siderophore_uptake", "label": "siderophore uptake"},
    {"variant": "ResistanceMechanism::MutationFolatePathway", "slug": "mutation_folate_pathway", "label": "folate pathway"},
    {"variant": "ResistanceMechanism::MutationNitroreductase", "slug": "mutation_nitroreductase", "label": "nitroreductase"},
    {"variant": "ResistanceMechanism::EnzymeFos", "slug": "enzyme_fos", "label": "Fos enzyme"},
    {"variant": "ResistanceMechanism::MutationMprF", "slug": "mutation_mpr_f", "label": "mprF"},
    {"variant": "ResistanceMechanism::MutationLiafsrCls", "slug": "mutation_liafsr_cls", "label": "liaFSR/cls"},
    {"variant": "ResistanceMechanism::MutationRpoB", "slug": "mutation_rpo_b", "label": "rpoB"},
    {"variant": "ResistanceMechanism::ProtectionFusB", "slug": "protection_fus_b", "label": "fusB protection"},
    {"variant": "ResistanceMechanism::ProtectionTetM", "slug": "protection_tet_m", "label": "tetM protection"},
    {"variant": "ResistanceMechanism::EnzymeAacAph", "slug": "enzyme_aac_aph", "label": "AAC/APH"},
    {"variant": "ResistanceMechanism::EnzymeBlaZ", "slug": "enzyme_bla_z", "label": "blaZ"},
    {"variant": "ResistanceMechanism::EnzymeNarrowSpectrumGramNegativePenicillinase", "slug": "enzyme_narrow_spectrum_gram_negative_penicillinase", "label": "narrow-spectrum Gram-negative penicillinase"},
    {"variant": "ResistanceMechanism::EnzymeMphA", "slug": "enzyme_mph_a", "label": "mphA"},
    {"variant": "ResistanceMechanism::EnzymeOxaAcinetobacter", "slug": "enzyme_oxa_acinetobacter", "label": "Acinetobacter OXA"},
    {"variant": "ResistanceMechanism::Mutation23sRrna", "slug": "mutation_23s_rrna", "label": "23S rRNA macrolide"},
    {"variant": "ResistanceMechanism::Mutation23sRrnaOxazolidinone", "slug": "mutation_23s_rrna_oxazolidinone", "label": "23S rRNA oxazolidinone"},
    {"variant": "ResistanceMechanism::EffluxTetAbc", "slug": "efflux_tet_abc", "label": "TetABC efflux"},
    {"variant": "ResistanceMechanism::MutationPbpMosaic", "slug": "mutation_pbp_mosaic", "label": "PBP mosaic"},
    {"variant": "ResistanceMechanism::EffluxMtrCde", "slug": "efflux_mtr_cde", "label": "MtrCDE efflux"},
    {"variant": "ResistanceMechanism::Mutation16sRrnaTetracycline", "slug": "mutation_16s_rrna_tetracycline", "label": "16S rRNA tetracycline"},
]


def _sf4_family_lookup() -> dict[str, dict[str, str]]:
    lookup: dict[str, dict[str, str]] = {}
    for family in _SF4_MECHANISM_FAMILIES:
        for variant in family["variants"]:
            lookup[str(variant)] = {
                "family": str(family["label"]),
                "notes": str(family["notes"]),
            }
    return lookup


def _sf4_mechanism_definitions_table_html() -> str:
    family_lookup = _sf4_family_lookup()
    rows: list[dict[str, str]] = []
    for mechanism in _SF4_EXACT_MECHANISMS:
        info = family_lookup.get(str(mechanism["variant"]), {})
        rows.append({
            "Model variant": str(mechanism["variant"]),
            "Short display label": str(mechanism["label"]),
            "Broad interpretive family": info.get("family", "\u2014"),
            "Notes": info.get("notes", "\u2014"),
        })
    return "<h2>Resistance mechanism definitions</h2>\n" + _html_table(pd.DataFrame(rows))


def _sf4_placeholder(out_dir: Path, agg: dict | None, problems: list[str]) -> dict[str, object]:
    _save_figure(
        None,
        out_dir,
        _SF4_STEM,
        _SF4_TITLE,
        escape(_SF4_REQUIRED_MESSAGE),
        [
            "Grouped mechanism-family columns are not substituted for these counts.",
            *map(escape, problems),
        ],
        agg=agg,
        extra_html=_sf4_mechanism_definitions_table_html(),
        status="unavailable",
    )
    return {"generated": "placeholder", "bacteria_included": 0, "mechanisms_included": 0}


def _sf4_exact_column(bacterium_slug: str, mechanism_slug: str) -> str:
    return f"{bacterium_slug}_infected_with_{mechanism_slug}"


def _sf4_exact_required_columns() -> list[str]:
    return [
        _sf4_exact_column(bacterium_slug, str(mechanism["slug"]))
        for bacterium_slug in _F15_KNOWN_BACTERIA_SLUGS
        for mechanism in _SF4_EXACT_MECHANISMS
    ]


def _sf4_counts(days: pd.DataFrame, column: str) -> np.ndarray:
    """Read one count per bacterium and day. A blank is missing, not zero."""
    size = len(_F15_KNOWN_BACTERIA_SLUGS)
    cells = days[column]
    if not cells.str.fullmatch(rf"[0-9]{{1,15}}(;[0-9]{{1,15}}){{{size - 1}}}", na=False).all():
        raise ValueError(f"{column} needs {size} counts on every day")
    return np.array([cell.split(";") for cell in cells], dtype="int64")


def _sf4_run_totals(csv_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Total active, mechanism and acquisition counts for one baseline run.

    Raises ValueError when any day of 2022–2025 is missing, repeated or invalid.
    Acquisitions are None when the file does not report them.
    """
    header = _simulation_csv_columns(csv_path)
    if header is None:
        raise ValueError("cannot read the CSV header")
    active_column = "active_infection_days_by_bacteria"
    exact_columns = _sf4_exact_required_columns()
    missing = [name for name in ("time_step", active_column, *exact_columns) if name not in header]
    if missing:
        raise ValueError(f"missing {len(missing):,} required columns, first {', '.join(missing[:3])}")
    acquisition_column = next((name for name in _SF4_ACQUISITION_COLUMNS if name in header), None)
    vectors = [active_column] + ([acquisition_column] if acquisition_column else [])
    # Integer columns reject blanks and fractions instead of reading them as zero.
    dtypes: dict[str, object] = dict.fromkeys(("time_step", *exact_columns), "int64")
    dtypes.update({name: str for name in ("policy_option", "run_id", *vectors) if name in header})
    if any(f"{name}.1" in header for name in dtypes):
        raise ValueError("duplicate input columns")
    table = _daily_table(csv_path)
    if table is not None and _SF4_DAYS[-1] < table.days:
        first, stop = _SF4_DAYS[0], _SF4_DAYS[-1] + 1
        try:
            values = table.frame(exact_columns, workers=3)
            selected = table.frame(vectors, start=first, stop=stop)
        except ValueError:
            pass
        else:
            if all(t == np.int64 for t in values.dtypes):
                counts = [_sf4_counts(selected, name) for name in vectors]
                mechanisms = values.iloc[first:stop].to_numpy()
                if mechanisms.min() < 0 or max(v.max() for v in [mechanisms, *counts]) > _SF4_MAX_DAILY_COUNT:
                    raise ValueError("a daily count is negative or too large to total exactly")
                active = counts[0].sum(axis=0)
                totals = mechanisms.sum(axis=0).reshape(len(active), -1)
                if (totals > active[:, None]).any():
                    raise ValueError("a mechanism has more infection-days than its bacterium")
                return active, totals, counts[1].sum(axis=0) if len(vectors) == 2 else None
    return _read_shared(
        csv_path, dtypes, lambda path: _sf4_total_days(path, dtypes, vectors, exact_columns), mode="typed",
    )


def _sf4_total_days(
    csv_path: Path, dtypes: dict[str, object], vectors: list[str], exact_columns: list[str],
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Check and add the baseline days. `vectors` names active infections, then any acquisitions."""
    totals = {name: np.zeros(len(_F15_KNOWN_BACTERIA_SLUGS), dtype="int64") for name in vectors}
    mechanism_days = np.zeros(len(exact_columns), dtype="int64")
    observed_days: list[int] = []
    run_ids: set[str] = set()
    with pd.read_csv(csv_path, usecols=list(dtypes), dtype=dtypes, chunksize=4000) as reader:
        for chunk in reader:
            if "policy_option" in chunk:
                policy = chunk["policy_option"].str.strip()
                chunk = chunk[policy.str.fullmatch(r"0+(\.0+)?", na=False)]
            chunk = chunk[chunk["time_step"].between(_SF4_DAYS[0], _SF4_DAYS[-1])]
            if chunk.empty:
                continue
            counts = {name: _sf4_counts(chunk, name) for name in vectors}
            mechanisms = chunk[exact_columns].to_numpy(dtype="int64")
            largest = max(values.max() for values in (mechanisms, *counts.values()))
            if mechanisms.min() < 0 or largest > _SF4_MAX_DAILY_COUNT:
                raise ValueError("a daily count is negative or too large to total exactly")
            for name, values in counts.items():
                totals[name] += values.sum(axis=0)
            mechanism_days += mechanisms.sum(axis=0)
            observed_days.extend(chunk["time_step"])
            if "run_id" in chunk:
                run_ids.update(map(str, chunk["run_id"]))

    if sorted(observed_days) != list(_SF4_DAYS):
        raise ValueError("expected one baseline observation on each day of 2022\u20132025")
    if "run_id" in dtypes:
        run_id = run_ids.pop()
        if run_ids or not re.fullmatch(r"[0-9]{1,7}", run_id) or not 1 <= int(run_id) <= 1_000_000:
            raise ValueError("expected one valid run ID")
    active_days = totals[vectors[0]]
    mechanism_days = mechanism_days.reshape(len(active_days), -1)
    # Each active infection counts at most once for each mechanism.
    if (mechanism_days > active_days[:, None]).any():
        raise ValueError("a mechanism has more infection-days than its bacterium")
    acquisitions = totals[vectors[1]] if len(vectors) > 1 else None
    return active_days, mechanism_days, acquisitions


def _sf4_reliability_flag(active_days: float, acquisitions: float, largest_count: float) -> str:
    flags: list[str] = []
    if active_days <= 0.0:
        flags.append("no active infection-days")
    elif active_days < 1000.0:
        flags.append("low active infection-days")

    if np.isnan(acquisitions):
        flags.append("infection acquisitions unavailable")
    elif acquisitions < 100.0:
        flags.append("low infection acquisitions")
    elif acquisitions < 500.0:
        flags.append("moderate infection acquisitions")

    if 0.0 < largest_count < 20.0:
        flags.append("sparse mechanism counts")

    return "; ".join(flags) if flags else "\u2014"


def _sf4_summarise(
    runs: list[tuple[np.ndarray, np.ndarray, np.ndarray | None]],
) -> pd.DataFrame:
    """Calculate percentages within each run, then take medians across runs.

    A run with no active infection-days for a bacterium has no percentage for it.
    """
    active = np.array([run[0] for run in runs], dtype=float)
    mechanism = np.array([run[1] for run in runs], dtype=float)
    unreported = np.full(active.shape[1], np.nan)
    acquisitions = pd.DataFrame([unreported if run[2] is None else run[2] for run in runs]).median()
    share = np.full_like(mechanism, np.nan)
    np.divide(mechanism, active[..., None], out=share, where=active[..., None] > 0)
    # Pandas skips undefined percentages and keeps a bacterium undefined in every run as NaN.
    percent = pd.DataFrame(100.0 * share.reshape(len(runs), -1)).median().to_numpy()

    summary = pd.DataFrame({
        "bacterium": [_figure_15_bacterium_label(slug) for slug in _F15_KNOWN_BACTERIA_SLUGS],
        "active_infection_days": np.median(active, axis=0),
        "acquisitions": acquisitions.to_numpy(dtype=float),
        "n_runs": (active > 0).sum(axis=0),
    })
    summary["reliability_flag"] = [
        _sf4_reliability_flag(*values)
        for values in zip(
            summary["active_infection_days"],
            summary["acquisitions"],
            np.median(mechanism, axis=0).max(axis=1),
        )
    ]
    percentages = pd.DataFrame(
        percent.reshape(active.shape[1], -1),
        columns=[f"{item['slug']}_percent" for item in _SF4_EXACT_MECHANISMS],
    )
    return (
        pd.concat([summary, percentages], axis=1)
        .sort_values("active_infection_days", ascending=False, kind="stable")
        .reset_index(drop=True)
    )


def _sf4_format_percent(value: float) -> str:
    if np.isnan(value):
        return "\u2014"
    if 0.0 < value < 0.001:
        return "&lt;0.001"
    return f"{value:.3f}" if 0.0 < value < 0.1 else f"{value:.1f}"


def _sf4_format_count(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{int(np.rint(value_f)):,}"


def _sf4_axis_short_label(label: str) -> str:
    replacements = {
        "16S rRNA methyltransferase": "16S rRNA\nmethyl.",
        "23S rRNA oxazolidinone": "23S rRNA\noxazol.",
        "23S rRNA macrolide": "23S rRNA\nmacrol.",
        "polymyxin regulatory": "polymyxin\nreg.",
        "global efflux pump": "global\nefflux",
        "gyrA/parC secondary": "gyrA/parC\nsecondary",
        "AmpC derepression": "AmpC\nderepr.",
        "Acinetobacter OXA": "Acinet.\nOXA",
    }
    return replacements.get(label, label.replace(" ", "\n", 1))


def make_figure_12_resistance_mechanisms_by_bacterium(
    csv_paths: list[Path],
    out_dir: Path,
    agg: dict | None = None,
) -> dict[str, object]:
    runs = []
    problems: list[str] = []
    for csv_path in csv_paths:
        try:
            runs.append(_sf4_run_totals(csv_path))
        except (OSError, ValueError, OverflowError) as error:
            problems.append(f"{csv_path.name}: {error}.")
    if agg and len(csv_paths) < agg.get("n_runs", 0):
        problems.append("Some snapshots have no matching simulation CSV.")
    if not runs:
        print("  Figure 12: unavailable (no usable mechanism observations).")
        return _sf4_placeholder(out_dir, agg, problems)

    summary = _sf4_summarise(runs)
    mechanism_slugs = [str(mechanism["slug"]) for mechanism in _SF4_EXACT_MECHANISMS]
    mechanism_labels = [str(mechanism["label"]) for mechanism in _SF4_EXACT_MECHANISMS]
    heatmap = summary[[f"{slug}_percent" for slug in mechanism_slugs]].to_numpy(dtype=float)
    finite_values = heatmap[np.isfinite(heatmap)]
    positive_values = finite_values[finite_values > 0.0]
    if positive_values.size:
        vmax = max(1.0, min(100.0, float(np.nanpercentile(positive_values, 95))))
    else:
        vmax = 1.0
    capped = bool((positive_values > vmax).any())
    undefined_rows = bool(summary["n_runs"].eq(0).any())

    fig_height = max(9.0, 2.0 + 0.24 * len(summary))
    fig_width = max(18.0, 0.42 * len(mechanism_slugs))
    fig, ax = plt.subplots(figsize=(fig_width, fig_height), constrained_layout=True)
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "amr_burgundy", _SF4_HEATMAP_COLOURS,
    ).with_extremes(bad=_SF4_UNDEFINED_COLOUR)
    image = ax.imshow(heatmap, aspect="auto", cmap=cmap, vmin=0.0, vmax=vmax)
    ax.set_xticks(np.arange(len(mechanism_labels)))
    ax.set_xticklabels(
        [_sf4_axis_short_label(label) for label in mechanism_labels],
        rotation=70,
        ha="right",
        fontsize=8.0,
    )
    ax.set_yticks(np.arange(len(summary)))
    ax.set_yticklabels(
        [
            name if contributing else f"{name} (no active infections)"
            for name, contributing in zip(summary["bacterium"], summary["n_runs"])
        ],
        fontsize=8.5,
        fontstyle="italic",
    )
    ax.set_xlabel("Resistance mechanism", fontsize=11)
    cbar = fig.colorbar(image, ax=ax, shrink=0.72)
    cbar.set_label("% of active infection-days", fontsize=10.5)
    if capped:
        # Leave out default ticks close to the top, where they would overlap the cap's label.
        ticks = [tick for tick in cbar.get_ticks() if tick < 0.95 * vmax]
        cbar.set_ticks(
            [*ticks, vmax],
            labels=[*(f"{tick:g}" for tick in ticks), f"\u2265{vmax:.1f}%"],
        )
    cbar.ax.tick_params(labelsize=9)
    if undefined_rows:
        fig.legend(
            handles=[mpatches.Patch(
                color=_SF4_UNDEFINED_COLOUR, label="No active infection-days (undefined, not zero)",
            )],
            loc="outside upper right", fontsize=9, frameon=False,
        )

    acquisitions_available = bool(summary["acquisitions"].notna().any())
    table_data: dict[str, object] = {
        "Bacterium": summary["bacterium"],
    }
    if acquisitions_available:
        table_data["Infection acquisitions"] = summary["acquisitions"].map(_sf4_format_count)
    table_data["Active infection-days"] = summary["active_infection_days"].map(_sf4_format_count)
    for mechanism in _SF4_EXACT_MECHANISMS:
        slug = str(mechanism["slug"])
        label = str(mechanism["label"])
        table_data[f"{label} (%)"] = summary[f"{slug}_percent"].map(_sf4_format_percent)
    table_data["Reliability flag"] = summary["reliability_flag"]
    table_data["Runs contributing"] = summary["n_runs"].astype(int).astype(str)

    extra_html = "<h2>Exact mechanism prevalence by bacterium</h2>\n"
    extra_html += _html_table(pd.DataFrame(table_data))
    extra_html += _sf4_mechanism_definitions_table_html()

    n_runs = len(runs)
    measure = f"the median across {n_runs} simulation runs of the percentage" if n_runs > 1 else "the percentage"
    footnotes = [
        f"Cells show {measure} of baseline-policy active infection-days in 2022\u20132025 carrying "
        "each exact modelled resistance-mechanism variant. Columns are non-exclusive.",
        "Active infection-days are repeated observations within infection episodes, not "
        "independent clinical isolates; this is internal model state, not genomic-surveillance data.",
        "Rows are ordered by active infection-days. The AMR model does not collect the share of "
        "infection-days with any mechanism, and the overlapping columns cannot be added to estimate it.",
    ]
    if n_runs > 1:
        footnotes.append(
            "Percentages are calculated within each run first. Variation between runs is not shown."
        )
    if capped:
        footnotes.append(
            f"The colour scale is capped at {vmax:.1f}% to preserve contrast, so all cells at or "
            "above this value share the darkest colour. The cap is the 95th percentile of "
            "positive cells, or 1% if that is higher."
        )
    if undefined_rows:
        footnotes.append("Grey rows had no active infection-days, so their percentages are undefined, not zero.")
    footnotes.append(
        "Reliability flags mark fewer than 1,000 active infection-days, fewer than 100 (low) or "
        "500 (moderate) infection acquisitions, and fewer than 20 infection-days for a bacterium's "
        "most common mechanism."
    )
    footnotes.extend(map(escape, problems))

    _save_figure(
        fig,
        out_dir,
        _SF4_STEM,
        _SF4_TITLE,
        "",
        footnotes,
        agg=None if problems else agg,
        extra_html=extra_html,
        status=("partial" if problems else None) if finite_values.size else "table-only",
    )
    print(
        f"  Figure 12: {n_runs} of {len(csv_paths)} simulation CSV(s) used; "
        f"{len(summary)} bacteria and {len(_SF4_EXACT_MECHANISMS)} mechanisms."
    )
    return {
        "generated": "real data",
        "bacteria_included": int(len(summary)),
        "mechanisms_included": int(len(_SF4_EXACT_MECHANISMS)),
        "new_active_infections_available": acquisitions_available,
        "n_runs": n_runs,
    }


_SF5_TITLE = "Supplementary Figure S5. Diagnostic testing and targeted-treatment cascade, 2022\u20132025"
_SF5_STEM = _report_stem("make_supplementary_figure_s5_diagnostic_testing_targeted_treatment_cascade")
_SF5_COLLECTION_ENABLED_COLUMN = "diagnostic_cascade_collection_enabled"
_SF5_SCHEMA_COLUMN = "simulation_summary_schema_version"
_SF5_REQUIRED_MESSAGE = "S5 requires a schema-18 simulation summary with diagnostic-cascade collection enabled."
_SF5_STAGES: list[dict[str, str | None]] = [
    {
        "key": "eligible",
        "parent": None,
        "label": "Eligible symptomatic infection",
        "column": "diagnostic_cascade_eligible_symptomatic_infections",
        "definition": "An active symptomatic infection qualifies for available testing after the acquisition-based delay. Entry does not require attendance.",
    },
    {
        "key": "id",
        "parent": "eligible",
        "label": "Bacterial identification done",
        "column": "diagnostic_cascade_bacterial_identification_done",
        "definition": "The model's bacterium-specific identification flag has become true for the infection episode.",
    },
    {
        "key": "ast",
        "parent": "id",
        "label": "AST result before clearance",
        "column": "diagnostic_cascade_resistance_testing_done",
        "definition": "An antimicrobial susceptibility testing (AST) result was observed during the active episode. The contact tables also capture results on or after clearance.",
    },
    {
        "key": "targeted",
        "parent": "id",
        "label": "Targeted antibiotic treatment started",
        "column": "diagnostic_cascade_targeted_treatment_started",
        "definition": "The bacterium was active and identified when a genuinely new targeted course was selected.",
    },
    {
        "key": "effective",
        "parent": "targeted",
        "label": "Effective activity after targeted start",
        "column": "diagnostic_cascade_effective_targeted_treatment_started",
        "definition": "After a targeted start, a current targeted drug reaches applied activity of at least 0.500 for this bacterium.",
    },
]
_SF5_BY_KEY = {stage["key"]: stage for stage in _SF5_STAGES}
_SF5_SETTINGS = [
    ("Overall", ""),
    ("Community at entry", "_community"),
    ("Hospital at entry", "_hospital"),
]


def _sf5_stage_columns_for_suffix(suffix: str) -> list[str]:
    return [f"{stage['column']}{suffix}" for stage in _SF5_STAGES]


def _sf5_definitions_table_html() -> str:
    definitions = pd.DataFrame({
        "Item": [
            "Denominator",
            "Time window",
            "Data source",
            "Community/hospital split",
            "Stage prerequisites",
            "Resistance testing stage",
            "Effective targeted therapy",
            "Timing semantics",
            "Organism exclusions",
            "Exclusions and caveats",
        ],
        "Definition": [
            "Eligible symptomatic infection episodes entering the diagnostic cascade.",
            "Baseline-policy cascade-entry years 2022-2025, using rows from simulation_summary_run#.csv.",
            "Aggregate simulation_summary_run#.csv columns only; calibration_summary_*.txt is not reader-facing for this figure.",
            "Hospital status is captured at cascade entry. Community means not hospitalized; hospital means hospitalized.",
            "Identification requires eligibility. Both AST results and targeted starts require identification. Effective targeted therapy requires a targeted start.",
            "The bars require an observed result before physical clearance. An order alone does not qualify.",
            "A genuinely new course is attributed to the active identified bacteria considered at selection. Any current targeted drug can meet the activity threshold, including on the day of clearance. This measure does not establish clinical cure.",
            "All downstream stages are assigned back to the episode's cascade-entry timestep/year. The model uses daily timesteps, so same-day order is not a precise sub-day clinical timestamp.",
            "The diagnostic cascade excludes H. pylori and TB. T. pallidum remains included.",
            "Counts are raw simulated counts. Episodes that resolve, die, or are censored before a later stage remain in the earlier-stage denominator and are not imputed into later stages.",
        ],
    })
    return "<h2>Definitions, Denominators, and Exclusions</h2>\n" + _html_table(definitions)


def _sf5_stage_definition_table_html() -> str:
    stages = pd.DataFrame({
        "Cascade stage": [str(stage["label"]) for stage in _SF5_STAGES],
        "simulation_summary column": [str(stage["column"]) for stage in _SF5_STAGES],
        "Definition": [str(stage["definition"]) for stage in _SF5_STAGES],
    })
    return "<h2>Stage Definitions</h2>\n" + _html_table(stages)


def _sf5_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    fig, ax = plt.subplots(figsize=(10.5, 3.8))
    _sf2_axis_placeholder(ax, _SF5_TITLE, message)
    fig.subplots_adjust(left=0.03, right=0.97, top=0.88, bottom=0.08)
    footnotes = [
        "Supplementary Figure S5 is generated from aggregate simulation_summary_run#.csv columns only.",
        "Missing, disabled or inconsistent observations cannot establish a cascade.",
    ]
    _save_figure(
        fig,
        out_dir,
        _SF5_STEM,
        _SF5_TITLE,
        escape(message),
        footnotes,
        agg=agg,
        extra_html=_sf5_stage_definition_table_html() + _sf5_definitions_table_html(),
        status="unavailable",
    )


def _sf5_percent(numerator: int, denominator: int) -> float:
    return 100 * numerator / denominator if denominator else np.nan


def _sf5_format_count(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    return f"{value:,}"


def _sf5_format_percent(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{value_f:.1f}"


def _sf5_reliability_flag(eligible: int, prerequisite: int | None) -> str:
    flags: list[str] = []
    if eligible == 0:
        flags.append("zero eligible denominator")
    elif eligible < 100.0:
        flags.append("low eligible denominator")
    if prerequisite == 0:
        flags.append("zero prerequisite denominator")
    return "; ".join(flags)


def _sf5_totals(group: pd.DataFrame, columns: list[str]) -> dict[str, int]:
    """Validate each unsigned count and entry day before summing with Python integers."""
    counts = pd.DataFrame(index=group.index)
    for column in columns:
        tokens = group[column]
        if not tokens.str.fullmatch(r"[0-9]{1,20}", na=False).all():
            raise ValueError(f"{column} requires an unsigned decimal integer on every row")
        values = [int(token) for token in tokens]
        if max(values) >= 2**64:
            raise ValueError(f"{column} exceeds the unsigned count range")
        counts[column] = pd.Series(values, index=group.index, dtype=object)

    for stage in _SF5_STAGES:
        column = stage["column"]
        if (counts[column] != counts[f"{column}_community"] + counts[f"{column}_hospital"]).any():
            raise ValueError(f"{stage['label']} does not equal community + hospital")
        if stage["parent"] is None:
            continue
        parent = _SF5_BY_KEY[stage["parent"]]
        for setting, suffix in _SF5_SETTINGS:
            if (counts[f"{column}{suffix}"] > counts[f"{parent['column']}{suffix}"]).any():
                raise ValueError(f"{setting} {stage['label']} exceeds prerequisite {parent['label']}")
    return {column: sum(values) for column, values in counts.items()}


def _sf5_rows_from_csvs(
    csv_paths: list[Path], contacts: list[pd.DataFrame] | None = None,
) -> tuple[list[dict[str, object]], list[str]]:
    rows: list[dict[str, object]] = []
    problems: list[str] = []
    stage_columns = [
        column
        for _, suffix in _SF5_SETTINGS
        for column in _sf5_stage_columns_for_suffix(suffix)
    ]
    required = ["time_in_years", "policy_option", _SF5_SCHEMA_COLUMN, _SF5_COLLECTION_ENABLED_COLUMN, *stage_columns]

    for csv_path in csv_paths:
        header = _simulation_csv_column_names(csv_path)
        if header is None:
            problems.append(f"{csv_path.name}: could not read simulation CSV header.")
            continue
        missing = [column for column in required if column not in header]
        if missing:
            problems.append(f"{csv_path.name}: missing {', '.join(missing[:4])}.")
            continue

        wanted = required + (["run_id"] if "run_id" in header else [])
        if contacts is not None:
            wanted.extend(c for c in ("time_step", diagnostic_testing.COLUMN) if c in header)
        if any(f"{name}.1" in header for name in wanted):
            problems.append(f"{csv_path.name}: duplicate S5 input columns.")
            continue
        try:
            # Read literal tokens. Inferred floats can erase fractions or change large integers.
            df = _read_csv_text(csv_path, wanted)
        except (FileNotFoundError, ValueError, OSError) as exc:
            problems.append(f"{csv_path.name}: could not read required S5 columns ({exc}).")
            continue
        if df.empty:
            problems.append(f"{csv_path.name}: simulation CSV has no rows.")
            continue

        if not df[_SF5_SCHEMA_COLUMN].eq("18").all():
            problems.append(f"{csv_path.name}: unsupported simulation-summary schema. S5 requires version 18.")
            continue
        run_id = csv_path.stem
        if "run_id" in df.columns:
            ids = df["run_id"].str.lstrip("0")
            valid_ids = ids.str.fullmatch(r"([1-9][0-9]{0,5}|1000000)", na=False)
            if not valid_ids.all() or ids.nunique() != 1:
                problems.append(f"{csv_path.name}: expected one run_id from 1 to 1000000 on all rows.")
                continue
            run_id = ids.iloc[0]

        policy = df["policy_option"]
        years = _simulation_year_series(df)
        valid_policy = policy.str.fullmatch(r"[0-9]+", na=False)
        if not valid_policy.all() or years.isna().any() or not np.isfinite(years).all():
            problems.append(f"{csv_path.name}: invalid policy or entry year.")
            continue
        df = df[policy.str.fullmatch(r"0+") & (years >= 2022.0) & (years < 2026.0)]
        if df.empty:
            problems.append(f"{csv_path.name}: no baseline-policy cascade-entry rows in 2022-2025.")
            continue

        context = f"{csv_path.name} run {run_id}"
        enabled = df[_SF5_COLLECTION_ENABLED_COLUMN].str.strip().str.lower()
        if not enabled.isin(["1", "true"]).all():
            problems.append(
                f"{context}: diagnostic-cascade collection is unavailable "
                f"({_SF5_COLLECTION_ENABLED_COLUMN} must be enabled on every selected row)."
            )
            continue
        try:
            totals = _sf5_totals(df, stage_columns)
        except ValueError as exc:
            problems.append(f"{context}: {exc}.")
            continue
        if contacts is not None:
            try:
                contacts.append(diagnostic_testing.decode(df))
            except ValueError as exc:
                # Keep valid daily cascade data even for a partial window.
                problems.append(f"{context}: {exc}.")

        for setting_label, suffix in _SF5_SETTINGS:
            counts = {stage["key"]: totals[f"{stage['column']}{suffix}"] for stage in _SF5_STAGES}
            eligible = counts["eligible"]
            for stage_idx, stage in enumerate(_SF5_STAGES):
                count = counts[stage["key"]]
                parent = stage["parent"]
                denominator = counts.get(parent)
                rows.append({
                    "source": csv_path.name,
                    "run": str(run_id),
                    "setting": setting_label,
                    "stage_idx": stage_idx,
                    "stage": str(stage["label"]),
                    "definition": str(stage["definition"]),
                    "count": count,
                    "eligible_denominator": eligible,
                    "parent_key": parent,
                    "prerequisite_stage": _SF5_BY_KEY[parent]["label"] if parent else "—",
                    "prerequisite_denominator": np.nan if denominator is None else denominator,
                    "pct_of_eligible": _sf5_percent(count, eligible),
                    "pct_of_prerequisite_stage": (
                        np.nan if denominator is None else _sf5_percent(count, denominator)
                    ),
                    "reliability_flag": _sf5_reliability_flag(eligible, denominator),
                })
    return rows, problems


def _sf5_summarise(rows: list[dict[str, object]]) -> pd.DataFrame:
    if not rows:
        return pd.DataFrame()
    # Preserve exact counts beside missing prerequisites, including medians ending in .5.
    df = pd.DataFrame(rows, dtype=object)
    records: list[dict[str, object]] = []
    for (setting, stage_idx, stage), group in df.groupby(
        ["setting", "stage_idx", "stage"], dropna=False
    ):
        record = {
            "setting": str(setting),
            "stage_idx": int(stage_idx),
            "stage": str(stage),
            "definition": str(group["definition"].iloc[0]),
            "prerequisite_stage": group["prerequisite_stage"].iloc[0],
            "n_runs": len(group),  # Repeat files can share a numeric run ID.
        }
        for field in ("count", "eligible_denominator", "prerequisite_denominator"):
            values = group[field].dropna()
            record[field] = np.nan if values.empty else median(Decimal(int(v)) for v in values)
        for field in ("pct_of_eligible", "pct_of_prerequisite_stage"):
            values = group[field].dropna()
            record[field] = np.nan if values.empty else median(values)
        flags = sorted(
            {
                str(flag)
                for flag in group["reliability_flag"].dropna()
                if str(flag).strip()
            }
        )
        record["reliability_flag"] = "; ".join(flags)
        records.append(record)
    return pd.DataFrame(records).sort_values(["setting", "stage_idx"]).reset_index(drop=True)


def make_supplementary_figure_s5_diagnostic_testing_targeted_treatment_cascade(
    csv_paths: list[Path],
    out_dir: Path,
    agg: dict | None = None,
) -> None:
    contacts = []
    rows, problems = _sf5_rows_from_csvs(csv_paths, contacts)
    if agg and len(csv_paths) < agg.get("n_runs", 0):
        problems.append("Some snapshots have no matching simulation CSV.")
    summary = _sf5_summarise(rows)
    if summary.empty:
        message = _SF5_REQUIRED_MESSAGE
        if problems:
            message += " " + " ".join(problems[:3])
        _sf5_placeholder(out_dir, agg, message)
        print(f"  Supplementary Figure S5 unavailable. {message}")
        return

    overall = summary[summary["setting"] == "Overall"].sort_values("stage_idx")
    by_setting = summary[summary["setting"] != "Overall"].sort_values(["setting", "stage_idx"])
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.4), constrained_layout=True)

    y = np.arange(len(overall))
    axes[0].barh(y, overall["pct_of_eligible"].to_numpy(float), color="#2A9D8F")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(overall["stage"].values, fontsize=8.5)
    axes[0].invert_yaxis()
    axes[0].set_xlim(0, 100)
    axes[0].set_xlabel("% of eligible symptomatic infection episodes", fontsize=9)
    axes[0].set_title("A. Overall cascade", loc="left", fontsize=10, fontweight="bold")
    axes[0].spines[["top", "right"]].set_visible(False)
    axes[0].grid(axis="x", linewidth=0.35, alpha=0.45)
    for idx, value in enumerate(overall["pct_of_eligible"].to_numpy(float)):
        if np.isfinite(value):
            # Every label starts past its bar. The layout leaves room for one at 100%.
            axes[0].text(value + 1.0, idx, f"{value:.1f}%", va="center", fontsize=7.5)

    stage_labels = [str(stage["label"]) for stage in _SF5_STAGES]
    x = np.arange(len(stage_labels))
    width = 0.36
    colours = ("#4C78A8", "#F28E2B")
    for offset_idx, (setting_label, _) in enumerate(_SF5_SETTINGS[1:]):
        setting_rows = by_setting[by_setting["setting"] == setting_label].sort_values("stage_idx")
        values = setting_rows["pct_of_eligible"].to_numpy(float)
        axes[1].bar(
            x + (offset_idx - 0.5) * width,
            values,
            width=width,
            label=setting_label,
            color=colours[offset_idx],
        )
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(stage_labels, rotation=35, ha="right", fontsize=8)
    axes[1].set_ylim(0, 100)
    axes[1].set_ylabel("% of setting-specific eligible episodes", fontsize=9)
    axes[1].set_title("B. Cascade by entry setting", loc="left", fontsize=10, fontweight="bold")
    axes[1].spines[["top", "right"]].set_visible(False)
    axes[1].grid(axis="y", linewidth=0.35, alpha=0.45)
    axes[1].legend(frameon=False, fontsize=8)
    title = _SF5_TITLE + (" (partial results)" if problems else "")
    fig.suptitle(title, fontsize=11, fontweight="bold")

    overall_table = pd.DataFrame({
        "Stage": overall["stage"],
        "Definition": overall["definition"],
        "Raw simulated count": overall["count"].map(_sf5_format_count),
        "% of eligible episodes": overall["pct_of_eligible"].map(_sf5_format_percent),
        "Eligible denominator": overall["eligible_denominator"].map(_sf5_format_count),
        "Prerequisite stage": overall["prerequisite_stage"],
        "Prerequisite denominator": overall["prerequisite_denominator"].map(_sf5_format_count),
        "% of prerequisite stage": overall["pct_of_prerequisite_stage"].map(_sf5_format_percent),
        "Reliability flag": overall["reliability_flag"],
    })
    setting_table = pd.DataFrame({
        "Setting at cascade entry": by_setting["setting"],
        "Stage": by_setting["stage"],
        "Raw simulated count": by_setting["count"].map(_sf5_format_count),
        "% of setting-specific eligible episodes": by_setting["pct_of_eligible"].map(_sf5_format_percent),
        "Eligible denominator": by_setting["eligible_denominator"].map(_sf5_format_count),
        "Prerequisite stage": by_setting["prerequisite_stage"],
        "Prerequisite denominator": by_setting["prerequisite_denominator"].map(_sf5_format_count),
        "% of prerequisite stage": by_setting["pct_of_prerequisite_stage"].map(_sf5_format_percent),
        "Reliability flag": by_setting["reliability_flag"],
    })
    extra_html = "<h2>Overall Cascade</h2>\n" + _html_table(overall_table)
    extra_html += "<h2>Cascade by Hospital/Community Status</h2>\n" + _html_table(setting_table)
    extra_html += "<h2>Infections reaching clinical attention</h2>"
    if contacts:
        coverage, timing, starts = diagnostic_testing.tables(contacts)
        extra_html += (
            f"<p>Based on {len(contacts)} complete run(s). Each infection acquired in 2022–2025 "
            "with a clinical consultation counts once under its primary site, including brief "
            "infections and sepsis without ordinary symptoms. Follow-up ends in 2025. "
            "This group can include infections that never qualified for the bars above.</p>"
            + _html_table(coverage)
            + "<p>Orders without an observed result include deaths and incomplete follow-up.</p>"
            "<h2>When the first AST result arrived</h2>"
            "<p>Percentages use reported results for each site. Clearance here means the end "
            "of active infection, including a fall below the reporting threshold.</p>"
            + _html_table(timing)
            + "<h2>Information available at the first targeted start</h2>"
            "<p>ID only includes pending and unrequested panels. A result later that day was "
            "unavailable at the decision. Availability alone does not establish that a result "
            "changed the prescription.</p>"
            + _html_table(starts)
        )
    else:
        extra_html += "<p>Contact comparisons unavailable without complete 2022–2025 observations.</p>"
    extra_html += _sf5_stage_definition_table_html()
    extra_html += _sf5_definitions_table_html()

    n_runs = int(max(summary["n_runs"].max(), 1))
    footnotes = [
        "Bars show percentages of eligible episodes. Tables also show percentages relative to the named prerequisite.",
        "Counts and percentages are medians of per-run values. A dash marks an inapplicable or undefined value. Percentages omit runs with a zero denominator.",
        "All stages after eligibility are assigned back to the episode's cascade-entry timestep/year, so the 2022-2025 filter is based on cascade-entry year.",
        "Community and hospital groups use hospital status at cascade entry; community means not hospitalized and hospital means hospitalized.",
        "AST results and targeted starts are separate branches after bacterial identification. "
        "The bars omit reports on and after physical clearance. The attendance tables include these reports.",
        "Identification requires an eligible assessment. The usual three-day minimum runs from acquisition. "
        "The usual two-day AST delay runs from ordering. Neither interval measures time from specimen collection.",
        "The contact tables use acquisition year and the original syndrome. Each panel counts once. "
        "A patient can contribute multiple infections. Results arriving after clearance can still inform a continuing course.",
        "The model uses daily timesteps, so same-model-day ordering is not a precise sub-day clinical timestamp.",
        "Data source: aggregate simulation_summary_run#.csv fields only. calibration_summary_*.txt is not used as a reader-facing substitute for this figure.",
        f"S5 includes {n_runs} simulation run{'s' if n_runs != 1 else ''}.",
    ]
    if problems:
        footnotes.append(" ".join(escape(problem) for problem in problems))

    has_percentages = summary["pct_of_eligible"].notna().any()
    _save_figure(
        fig,
        out_dir,
        _SF5_STEM,
        _SF5_TITLE,
        "Diagnostic testing and targeted-treatment cascade from aggregate simulation summary columns."
        if has_percentages else "No eligible episodes. Counts are shown below, but percentages are undefined.",
        footnotes,
        agg=agg if not problems else None,
        extra_html=extra_html,
        status=("partial" if problems else None) if has_percentages else "table-only",
    )
    print(
        "  Supplementary Figure S5: "
        f"{len(overall)} overall stage row{'s' if len(overall) != 1 else ''} "
        f"from {n_runs} run{'s' if n_runs != 1 else ''}."
    )


# ---------------------------------------------------------------------------
# Supplementary Figure S6. New active infection denominators by bacterium
# ---------------------------------------------------------------------------

_SF6_TITLE = "Supplementary Figure S6. New active infection denominators by bacterium, 2022\u20132025"
_SF6_STEM = _report_stem("make_supplementary_figure_s6_new_active_infection_denominators")
_SF6_TOTAL_COLUMN = "infection_acquisition_events_by_bacteria"
_SF6_REQUIRED_MESSAGE = (
    "Supplementary Figure S6 requires total, hospital, and community new active "
    "infection denominators by bacterium for the 2022-2025 serious-R window. "
    "The total denominator column is infection_acquisition_events_by_bacteria; "
    "hospital/community denominators are derived from existing per-region "
    "infection_acquisition_events_hospital columns."
)
_SF6_SPECIAL_ORGANISM_NOTES = {
    "mdr_mycobacterium_tuberculosis": (
        "External treatment only"
    ),
}


def _sf6_placeholder(
    out_dir: Path,
    agg: dict | None,
    message: str,
    problems: list[str] | None = None,
) -> None:
    fig, ax = plt.subplots(figsize=(10, 3.8))
    ax.text(
        0.5,
        0.5,
        f"{_SF6_TITLE}\n\n{message}",
        ha="center",
        va="center",
        transform=ax.transAxes,
        fontsize=10.2,
        color="#555",
        bbox=dict(boxstyle="round,pad=0.6", fc="#f5f5f5", ec="#bbb"),
    )
    ax.set_axis_off()
    fig.subplots_adjust(left=0.03, right=0.97, top=0.92, bottom=0.08)
    extra_html = ""
    if problems:
        extra_html += "<h2>Parser notes</h2>\n<ul>\n"
        for problem in problems[:10]:
            extra_html += f"<li>{escape(problem)}</li>\n"
        extra_html += "</ul>\n"
    _save_figure(
        fig,
        out_dir,
        _SF6_STEM,
        _SF6_TITLE,
        message,
        [
            "Supplementary Figure S6 requires total, hospital, and community new active "
            "infection denominators by bacterium for the 2022-2025 serious-R window.",
            "calibration_summary_*.txt is an internal diagnostic file and is not required "
            "to interpret this reader-facing page.",
        ],
        agg=agg,
        extra_html=extra_html,
        status="unavailable",
    )


def _sf6_hospital_columns_for_slug(slug: str, available: set[str]) -> list[str]:
    """Return every regional hospital-acquisition column, or none when a region is absent."""
    columns = [
        f"{slug}_infection_acquisition_events_hospital_{region}"
        for region in _F6_HOSPITAL_REGIONS
    ]
    return columns if all(column in available for column in columns) else []


def _sf6_sum_series(df: pd.DataFrame, columns: list[str]) -> float:
    """Sum hospital-acquired events. Absent or damaged observations are unavailable."""
    if not columns or any(column not in df.columns for column in columns):
        return np.nan
    try:
        return float(_st1_sum_count_columns(df, columns).sum())
    except ValueError:
        return np.nan


def _sf6_rows_from_simulation_csv(
    csv_path: Path, *, input_index: int = 0,
) -> tuple[list[dict[str, object]], str | None]:
    columns = _simulation_csv_columns(csv_path)
    if columns is None:
        return [], f"{csv_path.name}: unable to read simulation summary header."
    if _SF6_TOTAL_COLUMN not in columns:
        return [], f"{csv_path.name}: missing {_SF6_TOTAL_COLUMN}."

    optional = ["policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step"]
    hospital_columns: list[str] = []
    for slug in _F15_KNOWN_BACTERIA_SLUGS:
        hospital_columns.extend(_sf6_hospital_columns_for_slug(slug, columns))

    usecols = [_SF6_TOTAL_COLUMN, *optional, *hospital_columns]
    try:
        df = _read_csv_selected(csv_path, usecols)
    except (FileNotFoundError, ValueError, OSError) as exc:
        return [], f"{csv_path.name}: unable to load S6 denominator columns ({exc})."

    if "policy_option" in df.columns:
        df = df[pd.to_numeric(df["policy_option"], errors="coerce") == 0].copy()
    df["sf6_year"] = _simulation_year_series(df)
    df = df[(df["sf6_year"] >= 2022.0) & (df["sf6_year"] < 2026.0)].copy()
    if df.empty:
        return [], f"{csv_path.name}: no baseline-policy rows in 2022-2025."

    grouped = df.groupby("run_id", dropna=False) if "run_id" in df.columns else [(csv_path.stem, df)]
    target_len = len(_F15_KNOWN_BACTERIA_SLUGS)
    rows: list[dict[str, object]] = []

    for run_key, run_df in grouped:
        try:
            total_values = _st1_sum_vector_column(run_df, _SF6_TOTAL_COLUMN, target_len)
        except ValueError as exc:
            return [], f"{csv_path.name}: {exc}."

        for b_idx, slug in enumerate(_F15_KNOWN_BACTERIA_SLUGS):
            total = float(total_values[b_idx])
            hospital_columns_for_bacterium = _sf6_hospital_columns_for_slug(slug, set(run_df.columns))
            hospital = _sf6_sum_series(run_df, hospital_columns_for_bacterium)
            # Hospital-acquired events are a subset of all acquisition events.
            mismatch = bool(np.isfinite(hospital) and hospital > total)
            community = total - hospital if np.isfinite(hospital) and not mismatch else np.nan

            rows.append({
                "source": csv_path.name,
                "input_index": input_index,
                "run": str(run_key),
                "bacterium_slug": slug,
                "bacterium": _figure_15_bacterium_label(slug),
                "total_new_active_infections": total,
                "hospital_new_active_infections": hospital,
                "community_new_active_infections": community,
                "hospital_source_available": bool(np.isfinite(hospital)),
                "sum_mismatch": mismatch,
            })

    if not rows:
        return [], f"{csv_path.name}: S6 denominator columns contained no usable values."
    return rows, None


def _sf6_bacterium_key(label: object) -> str:
    return str(label or "").strip().lower()


def _sf6_serious_r_context(calibration_paths: list[Union[str, Path]]) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []
    for index, path in enumerate(calibration_paths):
        frame, _summary_values = _figure_20_parse_calibration_summary(path)
        if not frame.empty:
            frames.append(frame.assign(input_index=index))
    if not frames:
        return pd.DataFrame()
    all_rows = pd.concat(frames, ignore_index=True)
    summary, _notes = _figure_20_summarise_rows(all_rows)
    if summary.empty:
        return pd.DataFrame()

    def displayed(stratum: str) -> pd.Series:
        # Repeat the run-level summary that Figure 7 displays for this stratum.
        for statistic in ("mean", "median"):
            if f"{stratum}_{statistic}" in summary.columns:
                return summary[f"{stratum}_{statistic}"]
        return pd.Series(np.nan, index=summary.index)

    return pd.DataFrame({
        "bacterium_key": summary["bacterium"].map(_sf6_bacterium_key),
        "Marker drug(s)": summary["marker_drugs"],
        "Overall serious-R (%)": displayed("overall"),
        "Hospital serious-R (%)": displayed("hospital"),
        "Community serious-R (%)": displayed("community"),
    })


def _sf6_adequacy_label(value: object) -> str:
    if value is None or pd.isna(value):
        return "not available"
    n = float(value)
    if not np.isfinite(n):
        return "not available"
    if n <= 0:
        return "no denominator"
    if n < 20:
        return "very sparse"
    if n < 100:
        return "sparse"
    if n < 500:
        return "moderate"
    return "larger denominator"


def _sf6_adequacy_code(value: object) -> int:
    label = _sf6_adequacy_label(value)
    return {
        "not available": 0,
        "no denominator": 1,
        "very sparse": 2,
        "sparse": 3,
        "moderate": 4,
        "larger denominator": 5,
    }[label]


def _sf6_format_count(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{value_f:,.0f}"


def _sf6_format_interval(p5: object, p95: object) -> str:
    if p5 is None or p95 is None or pd.isna(p5) or pd.isna(p95):
        return "\u2014"
    p5_f = float(p5)
    p95_f = float(p95)
    if not np.isfinite(p5_f) or not np.isfinite(p95_f):
        return "\u2014"
    return f"{p5_f:,.0f}-{p95_f:,.0f}"


def _sf6_format_percent(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{value_f:.1f}"


def _sf6_run_notes(row: pd.Series) -> str:
    notes: list[str] = []
    slug = str(row.get("bacterium_slug", ""))
    if slug in _SF6_SPECIAL_ORGANISM_NOTES:
        notes.append(_SF6_SPECIAL_ORGANISM_NOTES[slug])
    if bool(row.get("sum_mismatch", False)):
        notes.append("hospital/community sum mismatch")
    if not bool(row.get("hospital_source_available_any", False)):
        notes.append("hospital/community new-infection denominators not available")
    for stratum, pct_col, n_col in [
        ("hospital", "Hospital serious-R (%)", "hospital_new_active_infections_median"),
        ("community", "Community serious-R (%)", "community_new_active_infections_median"),
    ]:
        pct = row.get(pct_col)
        n = row.get(n_col)
        if (
            pct is not None
            and pd.notna(pct)
            and np.isfinite(float(pct))
            and (float(pct) <= 0.0 or float(pct) >= 100.0)
            and _sf6_adequacy_label(n) in {"no denominator", "very sparse", "sparse"}
        ):
            notes.append(f"apparent {stratum} {float(pct):.0f}% serious-R with sparse denominator")
    return "; ".join(dict.fromkeys(notes)) or "\u2014"


def _sf6_summarise_rows(rows: list[dict[str, object]], calibration_paths: list[Union[str, Path]]) -> pd.DataFrame:
    raw = pd.DataFrame(rows)
    if raw.empty:
        return pd.DataFrame()

    summary_rows: list[dict[str, object]] = []
    for (slug, bacterium), group in raw.groupby(["bacterium_slug", "bacterium"], sort=False):
        row: dict[str, object] = {
            "bacterium_slug": slug,
            "bacterium": bacterium,
            "bacterium_key": _sf6_bacterium_key(bacterium),
            "runs_contributing": int(group[["input_index", "run"]].drop_duplicates().shape[0]),
            "hospital_source_available_any": bool(group["hospital_source_available"].any()),
            "sum_mismatch": bool(group["sum_mismatch"].any()),
        }
        for col in [
            "total_new_active_infections",
            "hospital_new_active_infections",
            "community_new_active_infections",
        ]:
            values = pd.to_numeric(group[col], errors="coerce").dropna().astype(float).to_numpy()
            if len(values) == 0:
                row[f"{col}_median"] = np.nan
                row[f"{col}_p5"] = np.nan
                row[f"{col}_p95"] = np.nan
            else:
                row[f"{col}_median"] = float(np.nanmedian(values))
                row[f"{col}_p5"] = float(np.nanpercentile(values, 5))
                row[f"{col}_p95"] = float(np.nanpercentile(values, 95))
        total = row["total_new_active_infections_median"]
        hospital = row["hospital_new_active_infections_median"]
        if pd.notna(total) and np.isfinite(float(total)) and float(total) > 0 and pd.notna(hospital):
            row["percent_hospital_median"] = 100.0 * float(hospital) / float(total)
        else:
            row["percent_hospital_median"] = np.nan
        summary_rows.append(row)

    summary = pd.DataFrame(summary_rows)
    context = _sf6_serious_r_context(calibration_paths)
    if not context.empty:
        summary = summary.merge(context, on="bacterium_key", how="left")
    else:
        summary["Marker drug(s)"] = "\u2014"
        summary["Overall serious-R (%)"] = np.nan
        summary["Hospital serious-R (%)"] = np.nan
        summary["Community serious-R (%)"] = np.nan

    summary["Marker drug(s)"] = summary["Marker drug(s)"].fillna("\u2014")
    summary["Notes"] = summary.apply(_sf6_run_notes, axis=1)
    summary = summary.sort_values(
        ["total_new_active_infections_median", "bacterium"],
        ascending=[False, True],
        na_position="last",
    ).reset_index(drop=True)
    return summary


def _sf6_add_errorbar(
    ax: "plt.Axes",
    summary: pd.DataFrame,
    y: np.ndarray,
    prefix: str,
    label: str,
    color: str,
    marker: str,
    n_runs: int,
) -> None:
    values = summary[f"{prefix}_median"].astype(float).to_numpy()
    mask = np.isfinite(values)
    if not mask.any():
        return
    xerr = None
    if n_runs > 1:
        p5 = summary[f"{prefix}_p5"].astype(float).to_numpy()
        p95 = summary[f"{prefix}_p95"].astype(float).to_numpy()
        err_low = np.where(np.isfinite(p5), np.clip(values - p5, 0.0, None), 0.0)
        err_high = np.where(np.isfinite(p95), np.clip(p95 - values, 0.0, None), 0.0)
        xerr = np.vstack([err_low[mask], err_high[mask]])
    points, _caps, _intervals = ax.errorbar(
        values[mask],
        y[mask],
        xerr=xerr,
        fmt=marker,
        markersize=4.6,
        color=color,
        ecolor=color,
        elinewidth=0.75,
        capsize=2.2 if n_runs > 1 else 0,
        linestyle="none",
        label=label,
        zorder=3,
    )
    # Keep the whole marker visible at zero. The axis fits the medians, so intervals stay clipped.
    points.set_clip_on(False)


def _sf6_apply_count_axis(ax: "plt.Axes", values: list[float]) -> None:
    finite = [float(value) for value in values if np.isfinite(float(value)) and float(value) > 0]
    if not finite:
        ax.set_xlim(0, 1)
        return
    max_value = max(finite)
    min_value = min(finite)
    if max_value / max(min_value, 1.0) >= 100.0:
        ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(0, max_value * 1.18)
    ax.grid(axis="x", linewidth=0.4, alpha=0.45)


def make_supplementary_figure_s6_new_active_infection_denominators(
    csv_paths: list[Path],
    calibration_paths: list[Union[str, Path]],
    out_dir: Path,
    agg: dict | None = None,
) -> dict[str, object]:
    if not csv_paths:
        _sf6_placeholder(
            out_dir,
            agg,
            _SF6_REQUIRED_MESSAGE,
            [f"No matching simulation_summary_*.csv files with {_SF6_TOTAL_COLUMN} were found."],
        )
        print("  Supplementary Figure S6: placeholder (no matching denominator CSVs).")
        return {"generated": "placeholder", "bacteria_included": 0, "n_runs": 0}

    rows: list[dict[str, object]] = []
    problems = _paper_unmatched_snapshots(agg, len(csv_paths))
    for input_index, csv_path in enumerate(csv_paths):
        run_rows, problem = _sf6_rows_from_simulation_csv(csv_path, input_index=input_index)
        rows.extend(run_rows)
        if problem:
            problems.append(problem)

    if not rows:
        _sf6_placeholder(out_dir, agg, _SF6_REQUIRED_MESSAGE, problems)
        print("  Supplementary Figure S6: placeholder (no usable denominator rows).")
        return {"generated": "placeholder", "bacteria_included": 0, "n_runs": 0}

    summary = _sf6_summarise_rows(rows, calibration_paths)
    if summary.empty:
        _sf6_placeholder(out_dir, agg, _SF6_REQUIRED_MESSAGE, problems)
        print("  Supplementary Figure S6: placeholder (empty denominator summary).")
        return {"generated": "placeholder", "bacteria_included": 0, "n_runs": 0}

    n_runs = int(pd.DataFrame(rows)[["input_index", "run"]].drop_duplicates().shape[0])
    has_hospital = bool(summary["hospital_source_available_any"].any())
    # A chart can show some splits and still lack one setting in a particular run.
    complete_splits = all(row["hospital_source_available"] for row in rows)
    complete = complete_splits and not problems
    plot_summary = summary.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot_summary))

    fig_height = max(8.0, 2.2 + 0.28 * len(plot_summary))
    fig_width = 15.5 if has_hospital else 11.5
    ncols = 3 if has_hospital else 2
    width_ratios = [1.15, 1.35, 0.62] if has_hospital else [1.25, 0.9]
    fig, axes = plt.subplots(
        1,
        ncols,
        figsize=(fig_width, fig_height),
        sharey=True,
        gridspec_kw={"width_ratios": width_ratios, "wspace": 0.08},
    )
    if ncols == 2:
        ax_total, ax_placeholder = axes
        ax_split = None
        ax_heat = ax_placeholder
    else:
        ax_total, ax_split, ax_heat = axes

    _sf6_add_errorbar(
        ax_total,
        plot_summary,
        y,
        "total_new_active_infections",
        "Total",
        "#1565C0",
        "o",
        n_runs,
    )
    _sf6_apply_count_axis(
        ax_total,
        plot_summary["total_new_active_infections_median"].fillna(0).astype(float).tolist(),
    )
    ax_total.set_title("A. Total infection acquisition events", fontsize=9.5, fontweight="bold")
    ax_total.set_xlabel("Raw simulated n, 2022-2025", fontsize=8.8)
    ax_total.set_yticks(y)
    ax_total.set_yticklabels(plot_summary["bacterium"].values, fontsize=7.1, fontstyle="italic")
    ax_total.spines[["top", "right"]].set_visible(False)

    if has_hospital and ax_split is not None:
        for idx, row in plot_summary.iterrows():
            h = row["hospital_new_active_infections_median"]
            c = row["community_new_active_infections_median"]
            if pd.notna(h) and pd.notna(c) and np.isfinite(float(h)) and np.isfinite(float(c)):
                ax_split.plot([float(h), float(c)], [idx, idx], color="#b0bec5", linewidth=0.75, alpha=0.6)
        _sf6_add_errorbar(
            ax_split,
            plot_summary,
            y,
            "hospital_new_active_infections",
            "Hospital-acquired",
            "#C65D00",
            "D",
            n_runs,
        )
        _sf6_add_errorbar(
            ax_split,
            plot_summary,
            y,
            "community_new_active_infections",
            "Community-acquired",
            "#2A9D8F",
            "o",
            n_runs,
        )
        _sf6_apply_count_axis(
            ax_split,
            pd.concat(
                [
                    plot_summary["hospital_new_active_infections_median"],
                    plot_summary["community_new_active_infections_median"],
                ],
                ignore_index=True,
            )
            .fillna(0)
            .astype(float)
            .tolist(),
        )
        ax_split.set_title("B. Hospital and community denominators", fontsize=9.5, fontweight="bold")
        ax_split.set_xlabel("Raw simulated n, 2022-2025", fontsize=8.8)
        ax_split.spines[["top", "right"]].set_visible(False)
        ax_split.tick_params(axis="y", left=False, labelleft=False)
        # Below the axis label, clear of every row.
        ax_split.legend(
            fontsize=7.6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.045), ncol=2,
        )
    else:
        ax_placeholder.text(
            0.5,
            0.5,
            "Hospital/community denominator\ncolumns were not available.\nPanel A uses total n only.",
            ha="center",
            va="center",
            transform=ax_placeholder.transAxes,
            fontsize=9.2,
            color="#555",
            bbox=dict(boxstyle="round,pad=0.5", fc="#f5f5f5", ec="#bbb"),
        )
        ax_placeholder.set_axis_off()

    if has_hospital:
        heat_values = np.column_stack([
            plot_summary["hospital_new_active_infections_median"].map(_sf6_adequacy_code).to_numpy(),
            plot_summary["community_new_active_infections_median"].map(_sf6_adequacy_code).to_numpy(),
        ])
        cmap = mcolors.ListedColormap([
            "#e0e0e0",
            "#f7f7f7",
            "#d73027",
            "#fc8d59",
            "#fee08b",
            "#1a9850",
        ])
        # The panels share one y axis. The default origin would flip all rows against the table.
        ax_heat.imshow(
            heat_values, origin="lower", aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=5,
        )
        ax_heat.set_title("C. Denominator adequacy", fontsize=9.5, fontweight="bold")
        ax_heat.set_xticks([0, 1])
        ax_heat.set_xticklabels(["Hospital", "Community"], rotation=45, ha="right", fontsize=7.5)
        # Hide the names here only. Clearing the shared labels would also clear panel A.
        ax_heat.tick_params(axis="y", left=False, labelleft=False)
        ax_heat.set_yticks(y)
        for spine in ax_heat.spines.values():
            spine.set_visible(False)
        # The outline keeps the pale "n = 0" swatch visible on white.
        legend_items = [
            mpatches.Patch(facecolor=color, edgecolor="#888", linewidth=0.5, label=label)
            for color, label in zip(
                cmap.colors,
                ["not available", "n = 0", "1-19", "20-99", "100-499", ">=500"],
                strict=True,
            )
        ]
        ax_heat.legend(
            handles=legend_items,
            title="Raw n",
            fontsize=6.6,
            title_fontsize=7.2,
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.02, 1.0),
        )

    fig.suptitle(_SF6_TITLE, fontsize=10.8, fontweight="bold", y=0.995)
    # tight_layout skips a grid with its own wspace. Leave room for the names and both legends.
    fig.subplots_adjust(left=2.4 / fig_width, right=0.93, top=0.955, bottom=0.07)

    if n_runs > 1:
        table_df = pd.DataFrame({
            "Bacterium": summary["bacterium"],
            "Serious-R marker drug(s)": summary["Marker drug(s)"],
            "Total n, median": summary["total_new_active_infections_median"].map(_sf6_format_count),
            "Total n, 5th-95th": [
                _sf6_format_interval(p5, p95)
                for p5, p95 in zip(
                    summary["total_new_active_infections_p5"],
                    summary["total_new_active_infections_p95"],
                )
            ],
            "Hospital n, median": summary["hospital_new_active_infections_median"].map(_sf6_format_count),
            "Hospital n, 5th-95th": [
                _sf6_format_interval(p5, p95)
                for p5, p95 in zip(
                    summary["hospital_new_active_infections_p5"],
                    summary["hospital_new_active_infections_p95"],
                )
            ],
            "Community n, median": summary["community_new_active_infections_median"].map(_sf6_format_count),
            "Community n, 5th-95th": [
                _sf6_format_interval(p5, p95)
                for p5, p95 in zip(
                    summary["community_new_active_infections_p5"],
                    summary["community_new_active_infections_p95"],
                )
            ],
        })
    else:
        table_df = pd.DataFrame({
            "Bacterium": summary["bacterium"],
            "Serious-R marker drug(s)": summary["Marker drug(s)"],
            "Total new active infections, raw simulated n": summary[
                "total_new_active_infections_median"
            ].map(_sf6_format_count),
            "Hospital new active infections, raw simulated n": summary[
                "hospital_new_active_infections_median"
            ].map(_sf6_format_count),
            "Community new active infections, raw simulated n": summary[
                "community_new_active_infections_median"
            ].map(_sf6_format_count),
        })

    table_df["Percent hospital"] = summary["percent_hospital_median"].map(_sf6_format_percent)
    table_df["Denominator adequacy flag, hospital"] = summary[
        "hospital_new_active_infections_median"
    ].map(_sf6_adequacy_label)
    table_df["Denominator adequacy flag, community"] = summary[
        "community_new_active_infections_median"
    ].map(_sf6_adequacy_label)
    table_df["Overall serious-R (%)"] = summary["Overall serious-R (%)"].map(_sf6_format_percent)
    table_df["Hospital serious-R (%)"] = summary["Hospital serious-R (%)"].map(_sf6_format_percent)
    table_df["Community serious-R (%)"] = summary["Community serious-R (%)"].map(_sf6_format_percent)
    table_df["Runs contributing"] = summary["runs_contributing"].astype(int).astype(str)
    table_df["Notes"] = summary["Notes"]

    extra_html = (
        "<h2>Detailed new active infection denominators for serious-R interpretation</h2>\n"
        + _html_table(table_df)
    )
    if problems:
        extra_html += "<h2>Parser notes</h2>\n<ul>\n"
        for problem in problems[:10]:
            extra_html += f"<li>{escape(problem)}</li>\n"
        extra_html += "</ul>\n"

    run_note = (
        f"Counts are summarised across {n_runs} runs; displayed values are "
        "run-level medians and intervals are 5th-95th percentiles."
        if n_runs > 1
        else "Counts are from the supplied run."
    )
    footnotes = [
        "Counts are summarised over baseline-policy infection-acquisition events in the 2022-2025 calibration window.",
        "Data source: aggregate model outputs parsed into the paper tables. calibration_summary_*.txt is not required to interpret this page.",
        "Counts are raw simulated bacterium-specific new active infection events and are provided to interpret bacterium-specific serious-R percentages.",
        "Hospital and community strata use the acquisition event's care-setting snapshot: hospital-acquired events are hospital, and all other acquisition events are community. Figure 7 serious-R stock percentages use current hospital/community infected-stock denominators; this page shows acquisition-event denominators and labels that distinction directly.",
        "Serious-R percentages in the table repeat the run-level summaries shown in Figure 7. A hospital or community count is shown as unavailable when any regional hospital-acquisition column is absent or invalid.",
        "Counts are raw simulated n values, not population-scaled incidence estimates.",
        "Small denominators can make serious-R percentages unstable; apparent 0% or 100% serious-R values should be interpreted cautiously when denominators are sparse.",
        "Serious-R is a model-defined marker-drug resistance endpoint and is not a directly observed surveillance category.",
        "If multiple bacteria can be involved in one infection episode, bacterium-specific infection events may count separately by bacterium.",
        run_note,
        "Denominator adequacy categories are interpretation aids only: no denominator = n = 0; very sparse = 1-19; sparse = 20-99; moderate = 100-499; larger denominator = >=500.",
    ]

    _save_figure(
        fig,
        out_dir,
        _SF6_STEM,
        _SF6_TITLE,
        ("Total and hospital/community raw simulated new active infection denominators by bacterium."
         if complete else "Only observed counts are shown. One or more runs or setting splits were unavailable."),
        footnotes,
        # A skipped CSV makes the run count in the shared run details wrong for this page.
        agg=agg if not problems else None,
        extra_html=extra_html,
        status=None if complete else "partial",
    )
    generated_status = "real data" if complete else "partial data"
    print(
        "  Supplementary Figure S6: "
        f"{generated_status}; {len(summary)} bacteria included from {n_runs} run"
        f"{'s' if n_runs != 1 else ''}."
    )
    return {
        "generated": generated_status,
        "bacteria_included": len(summary),
        "n_runs": n_runs,
        "hospital_community_available": has_hospital,
    }


# ---------------------------------------------------------------------------
# Figure 13. Modelled annual infection incidence by bacterium
# ---------------------------------------------------------------------------

_SF7_TITLE = "Figure 13. Modelled annual infection incidence by bacterium, 2022\u20132025"
_SF7_STEM = _report_stem("make_figure_13_active_infection_incidence")
_SF7_REQUIRED_MESSAGE = (
    "Figure 13 requires a 2022\u20132025 calibration summary whose Bacteria Burden Benchmarks "
    "infection table includes Bacteria and Infection simulation (%)."
)


def _sf7_placeholder(
    out_dir: Path, agg: dict | None, message: str, notes: list[str], *, status: str = "unavailable",
) -> dict[str, object]:
    _save_figure(
        None,
        out_dir,
        _SF7_STEM,
        _SF7_TITLE,
        message,
        notes,
        agg=agg,
        status=status,
    )
    return {"generated": "placeholder", "bacteria_included": 0}


def _sf7_find_column(columns: pd.Index, exact: str, include: list[str], exclude: list[str] | None = None) -> str | None:
    lower_exact = exact.lower()
    for column in columns:
        if str(column).strip().lower() == lower_exact:
            return str(column)
    exclude_terms = [term.lower() for term in (exclude or [])]
    for column in columns:
        text = str(column).strip().lower()
        if all(term.lower() in text for term in include) and not any(term in text for term in exclude_terms):
            return str(column)
    return None


def _sf7_format_percent(value: object) -> str:
    parsed = _first_numeric_value(value)
    if parsed is None or not np.isfinite(parsed):
        return "\u2014"
    value_f = float(parsed)
    if value_f == 0:
        return "0"
    if 0 < value_f < 0.0001:
        return "&lt;0.0001"
    if abs(value_f) < 0.01:
        return f"{value_f:.4f}"
    if abs(value_f) < 1:
        return f"{value_f:.3f}"
    return f"{value_f:.2f}"


def _sf7_format_interval(lo: object, hi: object) -> str:
    lo_text = _sf7_format_percent(lo)
    hi_text = _sf7_format_percent(hi)
    if lo_text == "\u2014" or hi_text == "\u2014":
        return "\u2014"
    return f"{lo_text}-{hi_text}"


def _sf7_incidence(table: pd.DataFrame | None) -> dict[str, tuple[float, float, float] | None]:
    """Map each bacterium to its (median, low, high). None marks a missing or invalid value."""
    column = None
    if table is not None and "Bacteria" in table:
        column = _sf7_find_column(
            table.columns,
            "Infection simulation (%)",
            ["infection", "simulation", "%"],
            ["hospital", "carriage", "<5", "65+"],
        )
    if column is None:
        return {}
    incidence: dict[str, tuple[float, float, float] | None] = {}
    for label, cell in zip(table["Bacteria"], table[column]):
        parsed = _parse_interval_val(cell)
        usable = parsed is not None and np.isfinite(parsed).all() and min(parsed) >= 0.0
        # A trailing asterisk flags a target comparison, which this figure does not show.
        incidence[re.sub(r"\s*\*$", "", str(label).strip())] = parsed if usable else None
    return incidence


def _episode_run_note(cohorts):
    aggregation = ("One simulation." if len(cohorts) == 1 else
                   f"{len(cohorts)} simulations. Each rate or percentage is calculated within run. "
                   "Points and table values show medians. Table intervals and simulation whiskers "
                   "where drawn show 5th–95th percentiles across runs with a denominator.")
    return (aggregation + " Acquisitions in 2022–25 are followed to clearance, death or the end of 2025. "
            "Later acquisitions have less follow-up. Open episodes count events observed so far. "
            "A dash denotes no denominator or no supplied reference interval.")


# Keep the original Job Runner ID when changing a report's printed number.
_F16_ID = "make_supplementary_figure_s9_clinical_pathways"
_F16_MESSAGE = "Figure 16 requires complete 2022–2025 episode pathway counts in the calibration snapshot."


def make_figure_16_clinical_pathways(agg: dict, out_dir: Path, *, runs=None):
    stem = _report_stem(_F16_ID)
    title = _REPORTS[_F16_ID]["title"]
    cohorts = pathway_figures.cohorts(agg, runs)
    if not cohorts:
        _save_figure(None, out_dir, stem, title, _F16_MESSAGE, [], status="unavailable")
        return
    fig, organisms, sites, pairs = pathway_figures.clinical_pathways(
        cohorts, title=title,
        hospital_estimates=HOSPITAL if paper_estimates_enabled(agg) else None,
    )
    _save_figure(
        fig, out_dir, stem, title,
        "Outcomes by primary site and organism. Percentages use the eligible episodes in each column.",
        [
            "Hospital acquired is the percentage of all new infection episodes acquired while the person "
            "was in hospital, including episodes without symptoms. Hospital status is recorded at acquisition. "
            "A later admission cannot change that classification. Healthcare-associated infections may begin "
            "outside hospital. Surveillance often assigns onset from the specimen date after a minimum stay."
            + (" Grey whiskers in the right panel show broad judgement ranges."
               if paper_estimates_enabled(agg) else ""),
            "Symptoms also use all acquisitions. Admitted uses symptomatic episodes acquired outside "
            "hospital. The remaining columns use all symptomatic episodes.",
            "Care is a clinical consultation including inpatient assessment. Treatment is an antibiotic "
            "linked to this episode, including a course already used for another reason. "
            "Events overlap and may occur in different orders.",
            "Deaths during the infection include all causes. Admission or death can relate to another "
            "illness and can appear for more than one organism. The calibration summary also counts "
            "sepsis without symptoms and separates death causes.",
            _episode_run_note(cohorts),
            "The lower panel shows review-informed estimates and plausible ranges based on clinical judgement. "
            "The model's severe flag uses an episode-specific bacterial level threshold during symptoms. "
            "Published studies use different clinical scores, age groups, settings and follow-up times. "
            "The urinary group includes upper and lower infections. Enteric studies may cover only foodborne illness.",
            "Admission during an infection can be an ordinary entry or follow a drug placement decision. "
            "These counts describe infection episodes, not the number of unique hospital entries.",
        ], agg=agg, revised_estimates=paper_estimates_enabled(agg),
        extra_html=_admission_checks_html(cohorts) + _hospital_comparisons_html(agg)
        + "<h2>Clinical percentages by syndrome</h2>" + _html_table(sites)
        + "<h2>Clinical percentages by organism</h2>" + _html_table(organisms)
        + "<details><summary>Organism and site combinations with acquisitions</summary>"
        + _html_table(pairs) + "</details>"
        + f"<details><summary>Annual counts in millions at {cohorts[0].world:,} people, including causes of death</summary>"
        + "<p>All acquisitions, including sepsis without ordinary symptoms. The first row is a total across "
          "episodes. Site and organism rows are two breakdowns of the same total.</p>"
        + _html_table(pathway_figures.absolute_outcomes(cohorts)) + "</details>",
    )


def make_figure_13_active_infection_incidence(
    agg: dict,
    out_dir: Path,
    *,
    runs: list[dict] | None = None,
) -> dict[str, object]:
    """Show modelled annual infection acquisitions per 100 population.

    Pass the parsed runs when they are available. The combined table in agg is
    already rounded, which can turn a small positive incidence into zero.
    """
    cohorts = pathway_figures.cohorts(agg, runs)
    if cohorts:
        register = _reference_ranges(agg)
        if register is not None and paper_estimates_enabled(agg):
            register = paper_estimates(register)
        references = pathway_figures.incidence_references(register)
        fig, table = pathway_figures.figure13(cohorts, references)
        plotted = references.keys() & {cohorts[0].organisms[i] for i in cohorts[0].active}
        revised = paper_estimates_enabled(agg) and any(
            slug.replace("_", " ") in INCIDENCE for slug in plotted
        )
        notes = [
            "Each acquisition counts once. Squares show the subset of episodes with symptoms "
            "at any time during follow-up. The scale is linear through 0.01 and logarithmic above it. "
            "Zero is a measured count.",
        ]
        if plotted:
            notes.append(
                "Grey diamonds show reference estimates per 100 person-years. Whiskers show the bounds "
                "for each comparison. Pale diamonds indicate provisional modelling assumptions. Some "
                "sources cover symptomatic illness, invasive disease or specific ages, whereas the "
                "model counts acquisitions including asymptomatic infections."
            )
            if revised:
                notes.append("The default estimates for some less common organisms use mortality and an "
                             "uncertain case fatality assumption. These comparisons share evidence with Figure 4. "
                             "The standalone reference register explains individual assumptions.")
                if "escherichia_coli" in plotted:
                    notes.append("The all-site E. coli assumption allows for diarrhoea, urinary illness and other sites.")
            elif agg.get("custom_target_ranges"):
                notes.append("The standalone register gives the type and bounds of each displayed range. "
                             "Organisms without a matching estimate have no diamond.")
        if register is not None and "escherichia_coli" not in plotted:
            incidence = register.loc[register.target_family.eq("infection_incidence"), "target_key"]
            if incidence.map(normalize_target_key).eq("escherichia coli").any():
                notes.append("Figure 13 omits E. coli estimates from supplied files, regardless of scope. "
                             "The historical estimate covered enterotoxigenic diarrhoea alone. "
                             "The default estimate covers all infection sites.")
        if "mycoplasma_genitalium" in plotted and (
            revised or pathway_figures.historical_genitalium_rows(register).any()
        ):
            point, low, high, _ = references["mycoplasma_genitalium"]
            notes.append(
                f"<strong>M. genitalium.</strong> The historical assumption of {point:g} acquisitions per "
                f"100 person-years has no verified global source. To reflect this uncertainty, the figure "
                f"and standalone register show one tenth to ten times that value ({low:g}–{high:g}). "
                "This comparison is excluded from scoring in the historical diagnostic."
                + (" It contributes to the Paper 1 incidence score." if revised else "")
            )
            if not revised:
                notes.append("The available studies cover selected populations. " + source_links("mgEvidence mgIncidence"))
        notes.extend([
            _episode_run_note(cohorts),
            "<strong>Clinical comparisons.</strong> The rates below compare modelled illness in "
            "2022–2025 per 100 person-years with review-informed estimates for 2021 per 100 people "
            f"using a population of {pathway_figures.POPULATION_2021:,}. Parentheses after an estimate "
            "give the 95% source interval where available."
            + (" Some draw on the same evidence as the plotted estimates. The Paper 1 score uses these "
               "clinical comparisons and excludes the corresponding Shigella, Campylobacter, typhoid "
               "and invasive Salmonella acquisition points." if revised else
               " These comparisons do not change the historical diagnostic score."),
            *pathway_figures.clinical_notes(cohorts),
            source_links("world ferg uti typhoid invasive"),
        ])
        _save_figure(fig, out_dir, _SF7_STEM, _SF7_TITLE,
                     "Incidence per 100 person-years, by acquisition cohort and clinical presentation.",
                     notes, agg=agg, revised_estimates=revised,
                     extra_html="<h2>All active organisms</h2>" + _html_table(table))
        return {"generated": "real data", "bacteria_included": len(table), "n_runs": len(cohorts)}
    notes: list[str] = []
    tables: list[dict[str, tuple[float, float, float] | None]] = []
    for run in [agg] if runs is None else runs:
        meta = run.get("meta", {})
        source = "Combined table" if runs is None else Path(str(meta.get("source_file", "snapshot"))).name
        year = _first_numeric_value(meta.get("target_year"))
        duration = _first_numeric_value(meta.get("window_duration"))
        incidence = _sf7_incidence(run.get("bacteria_infections"))
        if year not in (None, 2025) or duration not in (None, 4):
            notes.append(escape(f"{source}: the summary does not cover 2022\u20132025."))
        elif not incidence:
            notes.append(escape(f"{source}: no infection incidence table."))
        else:
            tables.append(incidence)
    if not tables:
        print("  Figure 13: unavailable (no infection incidence table for 2022-2025).")
        return _sf7_placeholder(out_dir, agg, _SF7_REQUIRED_MESSAGE, notes)

    all_runs_used = not notes
    n_runs = int(agg.get("n_runs", 1) or 1) if runs is None else len(tables)
    records: list[tuple[str, float, float, float, int]] = []
    unreported: list[str] = []
    for label in dict.fromkeys(label for table in tables for label in table):
        values = [table[label] for table in tables if table.get(label) is not None]
        if not values:
            unreported.append(label)
        elif runs is None:
            records.append((label, *values[0], 1))
        else:
            low, middle, high = np.percentile([value[0] for value in values], [5, 50, 95])
            records.append((label, middle, low, high, len(values)))
    if unreported:
        notes.append(escape(f"Not plotted, because no usable value was reported: {', '.join(unreported)}."))
    if not records:
        print("  Figure 13: unavailable (no numeric infection incidence).")
        return _sf7_placeholder(
            out_dir, agg, "No numeric infection incidence was found.", notes, status="no-values",
        )

    work = pd.DataFrame(
        records, columns=["_label", "_incidence_med", "_incidence_lo", "_incidence_hi", "_runs"],
    ).sort_values(["_incidence_med", "_label"], ascending=[False, True]).reset_index(drop=True)
    uneven = bool(work["_runs"].lt(len(tables)).any())
    if uneven:
        notes.append("Some bacteria have usable values in fewer runs. The table gives each count.")
    every_run_reported = not unreported and not uneven

    y = np.arange(len(work))[::-1]
    fig_height = max(6.5, 2.2 + 0.28 * len(work))
    fig, ax = plt.subplots(figsize=(10.4, fig_height))
    ax.errorbar(
        work["_incidence_med"],
        y,
        xerr=np.vstack(_asymmetric_errors(work, "_incidence")) if n_runs > 1 else None,
        fmt="o",
        markersize=5.3,
        color=_F2_COLOUR_SIM,
        elinewidth=0.75,
        capsize=2.2,
        # Keep the whole marker visible when a measured value is zero.
        clip_on=False,
        zorder=3,
    )

    upper = float(work["_incidence_hi"].max())
    ax.set_xlim(0.0, upper * 1.25 if upper > 0.0 else 1.0)
    positive = work.loc[work["_incidence_med"] > 0.0, "_incidence_med"]
    x_label = "Annual infection acquisitions per 100 population"
    axis_note = ""
    if not positive.empty and upper / positive.min() >= 100.0:
        linear_to = max(float(positive.min()), upper / 10_000.0)
        ax.set_xscale("symlog", linthresh=linear_to, linscale=0.8)
        # The lowest default tick can fall just right of 0 and overprint its label. The
        # default minor ticks repeat those positions, so they would still mark it.
        ax.set_xticks([tick for tick in ax.get_xticks() if tick == 0.0 or tick >= linear_to / 2.0])
        ax.minorticks_off()
        scale_text = f"linear from 0 to {linear_to:.2g} and logarithmic above"
        x_label += f"\n({scale_text})"
        axis_note = (
            f" The x-axis is {scale_text} because modelled incidence spans several "
            "orders of magnitude across bacteria."
        )

    ax.xaxis.set_major_formatter(mticker.StrMethodFormatter("{x:g}"))
    ax.set_yticks(y)
    ax.set_yticklabels(work["_label"].values, fontsize=7.1, fontstyle="italic")
    ax.set_xlabel(x_label, fontsize=9.5)
    ax.grid(axis="x", linewidth=0.4, alpha=0.45)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()

    measure = "Median annual acquisitions" if n_runs > 1 else "Annual acquisitions"
    table_cols: dict[str, object] = {
        "Bacterium": work["_label"].map(escape),
        f"{measure} per 100 population": work["_incidence_med"].map(_sf7_format_percent),
    }
    if n_runs > 1:
        table_cols["5th\u201395th percentile"] = [
            _sf7_format_interval(lo, hi)
            for lo, hi in zip(work["_incidence_lo"], work["_incidence_hi"])
        ]
    if runs is not None:
        table_cols["Runs contributing"] = work["_runs"]
    extra_html = "<h2>Annual infection incidence by bacterium</h2>\n" + _html_table(pd.DataFrame(table_cols))

    footnotes = [
        "For each bacterium, incidence is the number of modelled infection-acquisition "
        "events during 2022\u20132025, annualised and divided by the mean simulated population; "
        "values are shown per 100 population.",
        (
            f"Points show medians across {n_runs} simulation runs, and whiskers show "
            "5th\u201395th percentiles."
            if n_runs > 1
            else "Points show one simulation run."
        ) + axis_note,
        "Values come from Infection simulation (%) in each calibration summary. "
        "No reference estimates are shown.",
    ]
    if runs is None:
        footnotes.append(
            "This page uses the combined run table, which keeps two decimals for values below one. "
            "A point at zero can be a small positive incidence."
        )
    elif work["_incidence_med"].eq(0.0).any():
        footnotes.append(
            "Calibration summaries print four decimals. A point at zero means less than 0.00005 per "
            "100 population and does not establish that no infections occurred."
        )
    footnotes.extend(notes)

    _save_figure(
        fig,
        out_dir,
        _SF7_STEM,
        _SF7_TITLE,
        "",
        footnotes,
        agg=agg if all_runs_used else None,
        extra_html=extra_html,
        status=None if all_runs_used and every_run_reported else "partial",
    )
    print(f"  Figure 13: {len(work)} bacteria from {n_runs} simulation run{'s' if n_runs != 1 else ''}.")
    return {"generated": "real data", "bacteria_included": len(work), "n_runs": n_runs}


_F20_TITLE = (
    "Figure 7. Serious resistance among active-infection person-days while hospitalised "
    "and in the community, 2022\u20132025"
)
_F20_STEM = _report_stem("make_figure_20_serious_r_by_hospital_community")
_F20_REQUIRED_MESSAGE = (
    "Figure 7 requires the Serious Resistance Locus table in calibration_summary_*.txt, "
    "including hospital and community serious-R percentages."
)
_F20_DENOMINATOR_NOTE = (
    "Each percentage divides active-infection person-days with resistance to the bacterium's "
    "marker drug by all active-infection person-days in the same location. An infection counts "
    "again on every day it stays active. Hospital means hospitalised on that day, not "
    "hospital-acquired."
)
_F20_MARKER_NOTE = (
    "Serious-R uses the marker drug that the calibration summary lists for each bacterium. It is "
    "not any-R or resistance to every drug."
)
_F20_VALUE_COLUMNS = [
    "Overall Serious-R (%)",
    "Hospital Serious-R (%)",
    "Community Serious-R (%)",
    "Sim H:C ratio",
    "Target H:C ratio",
    "Total New Infections",
]
_F20_CONNECTOR_COLOUR = "#D8CDD1"
# The first series is the upper mark where a pair is stacked.
_F20_SERIES = (
    ("community", "Community", "#D8A0B2", "#B5657C", "o"),
    ("hospital", "Hospital", _PAPER_SIM_COLOUR, "#B66A82", "D"),
)
# A mark is about this many percentage points wide in the published image. This sets the
# room kept beyond 0% and 100% and the gap below which a pair is stacked.
_F20_MARK_WIDTH = 2.0
# Distance of a stacked mark from its row line, as a share of the row spacing. At the
# published row spacing the two marks then sit just clear of each other.
_F20_STACK_SHIFT = 0.22
# Published display groups and order, shared with Figure 2. They do not define model strata.
# The three groups and their order are shared with the main resistance panels.
_F20_GROUPS = tuple(
    (group[:1].upper() + group[1:], names) for _, group, names in _F2_PAPER_PARTS.values()
)


def _figure_20_parse_number(value: object) -> float:
    if value is None:
        return np.nan
    text = str(value).strip()
    if text.lower() in {"", "nan", "none", "null", "---", "-", "\u2014"}:
        return np.nan
    try:
        return float(text.replace(",", ""))
    except ValueError:
        return np.nan


def _figure_20_bacterium_label(value: object) -> str:
    text = str(value or "").strip()
    if not text:
        return ""
    slug = re.sub(r"\s+", "_", text.lower().replace("_", " "))
    return _figure_15_bacterium_label(slug)


def _figure_20_parse_calibration_summary(path: Union[str, Path]) -> tuple[pd.DataFrame, dict[str, float]]:
    try:
        lines = _resolve_project_path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return pd.DataFrame(), {}

    summary: dict[str, float] = {}
    in_summary = False
    table_title_idx: int | None = None

    for idx, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("Serious Resistance Locus Summary"):
            in_summary = True
            continue
        if stripped.startswith("Serious Resistance Locus (marker-drug hospital vs community resistance gap)"):
            table_title_idx = idx
            in_summary = False
            break
        if not in_summary:
            continue
        patterns = [
            ("mean_overall_serious_r", r"Mean overall serious-R:\s*([0-9.+\-eE]+)%"),
            ("mean_hospital_serious_r", r"Mean hospital serious-R:\s*([0-9.+\-eE]+)%"),
            ("mean_community_serious_r", r"Mean community serious-R:\s*([0-9.+\-eE]+)%"),
            (
                # Older summaries called the same comparison a fit. The shared
                # benchmark measures any resistance, not marker-specific targets.
                "hc_distance_weighted",
                r"(?:H:C fit \|ln\(sim/target\)\||"
                r"Distance from the shared any-R H:C benchmark \|ln\(sim/benchmark\)\|)"
                r", infection-weighted:\s*([0-9.+\-eE]+)",
            ),
        ]
        for key, pattern in patterns:
            match = re.search(pattern, stripped)
            if match:
                summary[key] = _figure_20_parse_number(match.group(1))

    if table_title_idx is None:
        return pd.DataFrame(), summary

    # A marker can fill its entire pandas column, leaving just one space
    # between labels. Use the same verified boundaries as the other tables.
    table_lines: list[str] = []
    for line in lines[table_title_idx:]:
        if not line.strip():
            break
        table_lines.append(line)
    df = _table_from_section(table_lines, require_complete_rows=True)
    if df.empty:
        return df, summary
    if "Infection Acquisition Events" in df and "Total New Infections" not in df:
        df.rename(columns={"Infection Acquisition Events": "Total New Infections"}, inplace=True)
    required_columns = {
        "Bacteria",
        "Marker drug(s)",
        "Total New Infections",
        "Hospital Serious-R (%)",
        "Community Serious-R (%)",
        "Sim H:C ratio",
        "Target H:C ratio",
    }
    if not required_columns.issubset(df.columns):
        return pd.DataFrame(), summary
    for col in _F20_VALUE_COLUMNS:
        if col in df.columns:
            df[col] = df[col].map(_figure_20_parse_number)
    if "Overall Serious-R (%)" not in df.columns:
        df["Overall Serious-R (%)"] = np.nan
    if "Marker drug(s)" not in df.columns:
        df["Marker drug(s)"] = ""
    if "Total New Infections" in df.columns:
        df = df[df["Total New Infections"] > 0].copy()
    else:
        df = pd.DataFrame()
    if df.empty:
        return df, summary

    df["source_file"] = _resolve_project_path(path).name
    # A single snapshot can be summarised directly. Collectors assign distinct indices.
    df["input_index"] = 0
    df["bacterium_key"] = df["Bacteria"].astype(str).str.strip().str.lower()
    df["Bacterium display"] = df["Bacteria"].map(_figure_20_bacterium_label)
    return df, summary


def _figure_20_summarise_rows(rows: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    notes: list[str] = []
    if rows.empty:
        return pd.DataFrame(), notes

    summary_rows: list[dict[str, object]] = []
    for key, group in rows.groupby("bacterium_key", sort=False):
        marker_values = [
            str(value).strip()
            for value in group["Marker drug(s)"].dropna().tolist()
            if str(value).strip()
        ]
        target_values = group["Target H:C ratio"].dropna().astype(float).tolist()
        target_first = target_values[0] if target_values else np.nan
        if len({round(v, 8) for v in target_values if np.isfinite(v)}) > 1:
            notes.append(
                f"The reference H:C ratio varied across runs for {group['Bacterium display'].iloc[0]}. "
                "The first available estimate is shown."
            )

        row: dict[str, object] = {
            "bacterium_key": key,
            "bacterium": group["Bacterium display"].iloc[0],
            "marker_drugs": marker_values[0] if marker_values else "\u2014",
            "n_runs": int(group["input_index"].nunique()),
            "target_hc_ratio": target_first,
            "missing_hospital_any_run": bool(group["Hospital Serious-R (%)"].isna().any()),
            "missing_community_any_run": bool(group["Community Serious-R (%)"].isna().any()),
        }

        for source_col, prefix in [
            ("Overall Serious-R (%)", "overall"),
            ("Hospital Serious-R (%)", "hospital"),
            ("Community Serious-R (%)", "community"),
            ("Sim H:C ratio", "sim_hc_ratio"),
            ("Total New Infections", "total_new_infections"),
        ]:
            values = group[source_col].dropna().astype(float).to_numpy()
            if len(values) == 0:
                row[f"{prefix}_median"] = np.nan
                row[f"{prefix}_p5"] = np.nan
                row[f"{prefix}_p95"] = np.nan
            else:
                row[f"{prefix}_median"] = float(np.nanmedian(values))
                row[f"{prefix}_p5"] = float(np.nanpercentile(values, 5))
                row[f"{prefix}_p95"] = float(np.nanpercentile(values, 95))
        summary_rows.append(row)

    summary = pd.DataFrame(summary_rows)
    summary["_overall_sort"] = summary["overall_median"].fillna(-1.0)
    summary = (
        summary.sort_values(
            ["_overall_sort", "total_new_infections_median"],
            ascending=[False, False],
        )
        .drop(columns=["_overall_sort"])
        .reset_index(drop=True)
    )
    return summary, notes


def _figure_20_format_percent(value: object) -> str:
    return f"{float(value):.1f}" if pd.notna(value) and np.isfinite(float(value)) else "\u2014"


def _figure_20_format_ratio(value: object) -> str:
    return f"{float(value):.2f}" if pd.notna(value) and np.isfinite(float(value)) else "\u2014"


def _figure_20_format_count(value: object) -> str:
    if value is None or pd.isna(value):
        return "\u2014"
    value_f = float(value)
    if not np.isfinite(value_f):
        return "\u2014"
    return f"{value_f:,.0f}"


def _figure_20_summary_box(summary_values: list[dict[str, float]], n_runs: int) -> str:
    if not summary_values:
        return ""
    parts: list[str] = []
    labels = [
        ("mean_overall_serious_r", "overall", ".1f", "%"),
        ("mean_hospital_serious_r", "hospital", ".1f", "%"),
        ("mean_community_serious_r", "community", ".1f", "%"),
        ("hc_distance_weighted", "infection-weighted distance to the shared any-R H:C benchmark "
         "|ln(sim/benchmark)|", ".2f", ""),
    ]
    for key, label, fmt, suffix in labels:
        values = [
            float(item[key])
            for item in summary_values
            if key in item and np.isfinite(float(item[key]))
        ]
        if not values:
            continue
        value = float(np.nanmedian(values))
        parts.append(f"{label} {value:{fmt}}{suffix}")
    if not parts:
        return ""
    scope = "this run" if n_runs == 1 else f"{n_runs} runs (median summary values)"
    return (
        "<div class='meta-box'><strong>Mean serious-R in "
        + scope
        + ":</strong> "
        + ", ".join(parts)
        + ".</div>\n"
    )


def _figure_20_placeholder(out_dir: Path, agg: dict | None, message: str) -> None:
    _save_figure(
        None,
        out_dir,
        _F20_STEM,
        _F20_TITLE,
        message,
        [_F20_DENOMINATOR_NOTE, _F20_MARKER_NOTE],
        agg=agg,
        status="unavailable",
    )


def _figure_20_group_rows(summary: pd.DataFrame) -> pd.DataFrame:
    """Apply the published groups and order. Unlisted bacteria stay visible in a final group."""
    placement: dict[str, tuple[int, str]] = {}
    for group, names in _F20_GROUPS:
        for name in names:
            placement[name.lower()] = (len(placement), group)
    unlisted = (len(placement), "Other bacteria")
    located = [placement.get(_paper_bacterium(name).lower(), unlisted) for name in summary["bacterium"]]
    return (
        summary.assign(_position=[item[0] for item in located], _group=[item[1] for item in located])
        .sort_values(["_position", "bacterium"])
        .drop(columns="_position")
        .reset_index(drop=True)
    )


def make_figure_20_serious_r_by_hospital_community(
    calibration_paths: list[Union[str, Path]],
    out_dir: Path,
    agg: dict | None = None,
) -> dict[str, object]:
    parsed_frames: list[pd.DataFrame] = []
    parsed_summaries: list[dict[str, float]] = []
    problems: list[str] = []
    for index, path in enumerate(calibration_paths):
        frame, summary_values = _figure_20_parse_calibration_summary(path)
        if frame.empty:
            problems.append(f"{Path(path).name}: no usable Serious Resistance Locus table.")
        else:
            # Files in different folders can share a name, so runs are counted by input.
            parsed_frames.append(frame.assign(input_index=index))
        if summary_values:
            parsed_summaries.append(summary_values)
    unavailable_message = " ".join([_F20_REQUIRED_MESSAGE, *map(escape, problems)])

    if not parsed_frames:
        _figure_20_placeholder(out_dir, agg, unavailable_message)
        return {
            "generated": "placeholder",
            "bacteria_included": 0,
            "n_runs": 0,
            "missing_hospital_or_community_rows": 0,
            "summary_block_parsed": bool(parsed_summaries),
        }

    all_rows = pd.concat(parsed_frames, ignore_index=True)
    n_runs = int(all_rows["input_index"].nunique())
    summary, target_notes = _figure_20_summarise_rows(all_rows)
    if summary.empty:
        _figure_20_placeholder(out_dir, agg, unavailable_message)
        return {
            "generated": "placeholder",
            "bacteria_included": 0,
            "n_runs": n_runs,
            "missing_hospital_or_community_rows": 0,
            "summary_block_parsed": bool(parsed_summaries),
        }

    missing_rows = int(
        (
            summary["missing_hospital_any_run"]
            | summary["missing_community_any_run"]
            | summary["hospital_median"].isna()
            | summary["community_median"].isna()
        ).sum()
    )

    plot_summary = _figure_20_group_rows(summary)
    y = np.zeros(len(plot_summary))
    group_titles: list[tuple[float, str]] = []
    separators: list[float] = []
    cursor = 0.0
    for index, group in enumerate(plot_summary["_group"]):
        if not group_titles or group != group_titles[-1][1]:
            if group_titles:
                separators.append(cursor - 0.35)
                cursor += 0.75
            group_titles.append((cursor, group))
            cursor += 0.85
        y[index] = cursor
        cursor += 1.0

    fig_height = max(10.0, 2.0 + 0.27 * len(plot_summary) + 0.55 * len(group_titles))
    fig, ax = plt.subplots(figsize=(11.2, fig_height))

    community = plot_summary["community_median"].astype(float).to_numpy()
    hospital = plot_summary["hospital_median"].astype(float).to_numpy()
    paired = np.isfinite(community) & np.isfinite(hospital)
    # Marks this close would cover each other, most visibly at a shared zero. Such a pair
    # is stacked within its row. Each mark keeps its exact horizontal position.
    stacked = paired.copy()
    stacked[paired] = np.abs(hospital[paired] - community[paired]) < _F20_MARK_WIDTH
    apart = paired & ~stacked

    for position, low, high in zip(y[apart], community[apart], hospital[apart]):
        ax.plot(
            [low, high],
            [position, position],
            color=_F20_CONNECTOR_COLOUR,
            linewidth=1.6,
            alpha=0.95,
            zorder=1,
        )

    # The y-axis runs downwards, so a negative lift raises a stacked mark.
    for lift, (prefix, label, colour, error_colour, marker) in zip((-1.0, 1.0), _F20_SERIES):
        values = plot_summary[f"{prefix}_median"].astype(float).to_numpy()
        mask = np.isfinite(values)
        if not mask.any():
            continue
        xerr = None
        if n_runs > 1:
            p5 = plot_summary[f"{prefix}_p5"].astype(float).to_numpy()
            p95 = plot_summary[f"{prefix}_p95"].astype(float).to_numpy()
            xerr = np.clip(np.vstack([values - p5, p95 - values])[:, mask], 0.0, None)
        ax.errorbar(
            values[mask],
            (y + lift * _F20_STACK_SHIFT * stacked)[mask],
            xerr=xerr,
            fmt=marker,
            markersize=6.5,
            color=colour,
            ecolor=error_colour,
            elinewidth=1.25,
            capsize=3.0 if n_runs > 1 else 0,
            linestyle="none",
            label=label,
            zorder=3,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(plot_summary["bacterium"].values, fontsize=9, fontstyle="italic")
    for title_y, group in group_titles:
        ax.text(
            0.0,
            title_y,
            group,
            transform=ax.get_yaxis_transform(),
            ha="left",
            va="center",
            fontsize=10,
            fontweight="bold",
            color="#333333",
        )
    for separator in separators:
        ax.axhline(separator, color="#D8D8D8", linewidth=0.8, zorder=0)
    # A lone mark means that the other value is missing, not hidden behind it. Name it at
    # the end of the row away from that mark, as Figures 3-5 name a missing bar.
    for position, in_community, in_hospital in zip(y[~paired], community[~paired], hospital[~paired]):
        absent = [
            name
            for name, value in (("community", in_community), ("hospital", in_hospital))
            if not np.isfinite(value)
        ]
        lone = [value for value in (in_community, in_hospital) if np.isfinite(value)]
        at_right = bool(lone) and bool(lone[0] <= 50.0)
        ax.text(
            float(at_right),
            position,
            f" {' and '.join(absent)} not available ",
            transform=ax.get_yaxis_transform(),
            ha="right" if at_right else "left",
            va="center",
            fontsize=7,
            color="#666666",
        )
    ax.tick_params(axis="x", labelsize=9)
    # Whole marks fit at 0% and 100%. The ticks still cover only possible percentages.
    ax.set_xlim(-_F20_MARK_WIDTH, 100 + _F20_MARK_WIDTH)
    ax.set_xticks(np.arange(0, 101, 20))
    ax.set_ylim(max(cursor - 0.2, 1.0), -0.55)
    ax.set_xlabel("Active-infection person-days with serious-R (%)", fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", linewidth=0.4, alpha=0.5)
    ax.legend(fontsize=9.5, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2)
    _paper_mark_partial(fig, _F20_TITLE, problems)
    fig.tight_layout()

    runs_by_bacterium = all_rows.groupby("bacterium_key")["input_index"].nunique()
    details = pd.DataFrame({
        "Group": plot_summary["_group"],
        "Bacterium": plot_summary["bacterium"],
        "Marker drug(s)": plot_summary["marker_drugs"],
        "Runs": plot_summary["bacterium_key"].map(runs_by_bacterium),
        "Total new infections": plot_summary["total_new_infections_median"].map(_figure_20_format_count),
        "Overall serious-R (%)": plot_summary["overall_median"].map(_figure_20_format_percent),
        "Hospital serious-R (%)": plot_summary["hospital_median"].map(_figure_20_format_percent),
        "Community serious-R (%)": plot_summary["community_median"].map(_figure_20_format_percent),
        "Sim H:C ratio": plot_summary["sim_hc_ratio_median"].map(_figure_20_format_ratio),
        "Review-informed H:C ratio": plot_summary["target_hc_ratio"].map(_figure_20_format_ratio),
    })

    summary_box = _figure_20_summary_box(parsed_summaries, n_runs)
    s6_link = (
        "<p class='note'>Total new infections gives context. It is not the denominator of these "
        "percentages. The counts are also shown in "
        f"<a href='{_SF6_STEM}.html'>"
        "Supplementary Figure S6</a>.</p>\n"
    )
    has_points = np.isfinite(summary[["hospital_median", "community_median"]].to_numpy(float)).any()
    extra_html = (
        (_paper_caption(_F20_TITLE) if has_points else "")
        + summary_box + s6_link + "<h2>Figure 7 Details</h2>\n" + _html_table(details)
    )

    run_note = (
        f"Values are medians across {n_runs} calibration summary files; horizontal intervals show "
        "5th-95th percentile ranges. Total new infections in the table is the median across runs."
        if n_runs > 1
        else "Values are taken directly from the supplied calibration summary file."
    )
    stacked_note = [
        f"Where the hospital and community values differ by less than {_F20_MARK_WIDTH:g} "
        "percentage points, their marks would cover each other. The community circle is then "
        "drawn above the hospital diamond. Both keep their exact horizontal position."
    ] if stacked.any() else []
    footnotes = [
        _F20_MARKER_NOTE,
        "The review-informed hospital-to-community ratio applies to any resistance. "
        "The marker-specific percentages have no separate reference estimates.",
        "A missing hospital or community point means that the corresponding denominator was "
        "unavailable or zero in the summary.",
        *stacked_note,
        "Groups and order follow Figure 2. They do not define model strata.",
        run_note,
        *target_notes,
        *map(escape, problems),
    ]

    _save_figure(
        fig,
        out_dir,
        _F20_STEM,
        _F20_TITLE,
        _F20_DENOMINATOR_NOTE
        if has_points else "No hospital or community percentages are available. See the table below.",
        footnotes,
        agg=agg if not problems else None,
        extra_html=extra_html,
        status="table-only" if not has_points else "partial" if problems else None,
    )

    print(
        "  Figure 7: "
        f"{len(summary)} bacteria included from {n_runs} calibration summary file"
        f"{'s' if n_runs > 1 else ''}; "
        f"{missing_rows} row{'s' if missing_rows != 1 else ''} had missing hospital or community values; "
        f"summary block {'parsed' if parsed_summaries else 'not found'}."
    )
    return {
        "generated": "real data",
        "bacteria_included": len(summary),
        "n_runs": n_runs,
        "missing_hospital_or_community_rows": missing_rows,
        "summary_block_parsed": bool(parsed_summaries),
    }


# ---------------------------------------------------------------------------
# Figure 14. Infection deaths by region and age group
# ---------------------------------------------------------------------------

_F14_TITLE = "Figure 14. Annual infection deaths by region and age group, 2022–2025"
_F14_STEM = _report_stem("make_figure_14_infection_deaths_by_region_age")
_F14_PANELS = (
    (
        "Region",
        "infection_deaths_by_region",
        ("North America", "South America", "Africa", "Asia", "Europe", "Oceania"),
    ),
    (
        "Age Group",
        "infection_deaths_by_age",
        ("0-5", "6-14", "15-49", "50-79", "80+"),
    ),
)


def _figure_14_run_counts(runs: list[dict]) -> tuple[pd.DataFrame, list[str]]:
    """Admit complete versioned partitions from one source/build lineage."""

    if __package__:
        from .parse_calibration import validate_scoped_death_identity
    else:
        from parse_calibration import validate_scoped_death_identity

    records: list[dict[str, object]] = []
    problems: list[str] = []
    lineages: set[tuple[str, str]] = set()
    raw_column = "Simulated deaths (window)"
    annual_column = "Annual deaths (scaled)"
    for run_index, run in enumerate(runs):
        meta = run.get("meta", {})
        source = PureWindowsPath(str(
            meta.get("source_file", meta.get("run_id", f"Run {run_index + 1}"))
        )).name
        try:
            validate_scoped_death_identity(meta)
            source_commit = meta["scoped_death_source_commit"]
            binary_sha256 = meta["scoped_death_binary_sha256"]
            window = str(meta.get("scoped_death_observation_window", "")).rstrip(".")
            if window != "2022-2025; baseline policy 0":
                raise ValueError("the shared 2022-2025 baseline window is required")
            target_year = _first_numeric_value(meta.get("target_year"))
            duration = _first_numeric_value(meta.get("window_duration"))
            scale = _first_numeric_value(meta.get("scale_factor"))
            if target_year != 2025 or duration != 4.0:
                raise ValueError("a reported four-year 2022-2025 calibration window is required")
            if scale is None or not np.isfinite(scale) or scale <= 0:
                raise ValueError("a positive finite population scale factor is required")

            run_records: list[dict[str, object]] = []
            totals: list[tuple[float, float]] = []
            for dimension, section, labels in _F14_PANELS:
                table = run.get(section, pd.DataFrame())
                required = [dimension, raw_column, annual_column]
                if table is None or table.empty or list(table.columns) != required:
                    raise ValueError(f"{dimension} scoped-death table is unavailable or incomplete")
                work = table.set_index(dimension)
                if work.index.duplicated().any() or list(work.index) != [*labels, "Total"]:
                    raise ValueError(f"{dimension} scoped-death axes are incomplete or reordered")
                for column in (raw_column, annual_column):
                    work[column] = pd.to_numeric(work[column], errors="coerce")
                    if not (np.isfinite(work[column]) & work[column].ge(0)).all():
                        raise ValueError(f"{dimension} death counts must be finite and non-negative")
                if not work[raw_column].eq(np.floor(work[raw_column])).all():
                    raise ValueError(f"{dimension} simulated death counts must be integers")
                minimum = work[raw_column] * max(0.0, scale - 0.00005) / (duration + 0.005)
                maximum = work[raw_column] * (scale + 0.00005) / (duration - 0.005)
                if ((work[annual_column] < minimum - 0.5) | (work[annual_column] > maximum + 0.5)).any():
                    raise ValueError(f"{dimension} annual counts do not match reported scaling")
                groups = work.loc[list(labels)]
                raw_total = float(work.at["Total", raw_column])
                annual_total = float(work.at["Total", annual_column])
                if float(groups[raw_column].sum()) != raw_total:
                    raise ValueError(f"{dimension} raw counts do not sum to Total")
                if abs(float(groups[annual_column].sum()) - annual_total) > (len(labels) + 1) * 0.5:
                    raise ValueError(f"{dimension} annual counts do not sum to Total")
                totals.append((raw_total, annual_total))
                run_records.extend(
                    {
                        "run": run_index,
                        "panel": dimension,
                        "group": label,
                        "annual_deaths": float(groups.at[label, annual_column]),
                    }
                    for label in labels
                )
            if totals[0][0] != totals[1][0] or abs(totals[0][1] - totals[1][1]) > 1.0:
                raise ValueError("regional and age-group totals do not reconcile")
            headline = run.get("headline_metrics", pd.DataFrame())
            if not headline.empty and {"Metric", "Simulation"}.issubset(headline.columns):
                values = headline.loc[
                    headline["Metric"].astype(str).str.contains("infection deaths", case=False),
                    "Simulation",
                ]
                if len(values) == 1:
                    millions = _first_numeric_value(values.iloc[0])
                    if millions is None or abs(totals[0][1] - millions * 1e6) > 5000.5:
                        raise ValueError("scoped-death total does not match the rounded S98 headline")
            lineages.add((source_commit, binary_sha256))
            records.extend(run_records)
        except ValueError as error:
            problems.append(f"{source}: {error}.")

    if len(lineages) > 1:
        problems.append("Supplied scoped-death summaries use mixed source/executable lineages.")
        records = []
    return pd.DataFrame(records, columns=["run", "panel", "group", "annual_deaths"]), problems


def make_figure_14_infection_deaths_by_region_age(
    runs: list[dict], out_dir: Path, agg: dict | None = None,
) -> dict[str, object]:
    counts, problems = _figure_14_run_counts(runs)
    n_runs = int(counts["run"].nunique()) if not counts.empty else 0
    summaries: list[dict[str, object]] = []
    for (panel, group), values in counts.groupby(["panel", "group"], sort=False):
        observed = values["annual_deaths"].to_numpy(dtype=float)
        mean = float(np.mean(observed))
        if len(observed) > 1:
            half = _f2_t_critical_975(len(observed)) * float(np.std(observed, ddof=1)) / math.sqrt(len(observed))
            lower, upper = max(0.0, mean - half), mean + half
        else:
            lower = upper = mean
        summaries.append({
            "Panel": panel,
            "Group": group,
            "Mean annual deaths": mean,
            "95% CI (lower)": lower,
            "95% CI (upper)": upper,
            "Runs": n_runs,
        })
    summary = pd.DataFrame(summaries)

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
    fig.suptitle(_F14_TITLE, fontsize=12, fontweight="bold", y=0.98)
    for axis, (dimension, _, labels), panel_title in zip(
        axes, _F14_PANELS, ("(i) By region", "(ii) By age group"),
    ):
        axis.set_title(panel_title, loc="left", fontsize=11, fontweight="bold", pad=14)
        if counts.empty:
            axis.text(
                0.5,
                0.5,
                "Exact scoped infection-death counts unavailable.\n\n"
                "Requires both complete versioned partitions\n"
                "for the 2022–2025 baseline window.",
                ha="center",
                va="center",
                transform=axis.transAxes,
                fontsize=10,
                color="#555",
                linespacing=1.6,
            )
            axis.set_axis_off()
            continue
        work = summary.loc[summary["Panel"].eq(dimension)].set_index("Group").loc[list(labels)]
        mean = work["Mean annual deaths"].to_numpy(dtype=float) / 1e6
        lower = work["95% CI (lower)"].to_numpy(dtype=float) / 1e6
        upper = work["95% CI (upper)"].to_numpy(dtype=float) / 1e6
        positions = np.arange(len(labels))
        axis.barh(
            positions,
            mean,
            height=0.6,
            color=_PAPER_SIM_COLOUR,
            zorder=3,
            xerr=[mean - lower, upper - mean] if n_runs > 1 else None,
            error_kw={"ecolor": _PAPER_SIM_ERROR_COLOUR, "elinewidth": 1, "capsize": 3},
        )
        for position, value, high in zip(positions, mean, upper):
            axis.annotate(
                f"{value:.3f}",
                (high, position),
                xytext=(5, 0),
                textcoords="offset points",
                va="center",
                fontsize=8,
            )
        axis.set_yticks(positions, labels, fontsize=9)
        axis.invert_yaxis()
        maximum = float(summary["95% CI (upper)"].max()) / 1e6
        axis.set_xlim(0, maximum * 1.23 if maximum > 0 else 1)
        axis.xaxis.set_major_formatter(mticker.StrMethodFormatter("{x:g}"))
        axis.set_xlabel("Annual infection deaths (millions)", fontsize=9)
        axis.grid(axis="x", linewidth=0.4, alpha=0.45, zorder=0)
        axis.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(rect=(0, 0.03, 1, 0.93), w_pad=3)

    note = (
        f"Both panels use the same {n_runs} of {len(runs)} supplied runs. "
        + (
            "Bars show arithmetic means and approximate two-sided Student-t 95% confidence intervals. Lower "
            "bounds are limited to zero. The intervals describe variation between runs, not "
            "uncertainty in model assumptions or parameters."
            if n_runs > 1
            else "A single admitted run has no between-run confidence interval."
            if n_runs == 1
            else "No supplied run has both complete exact partitions."
        )
    )
    footnotes = [
        "Counts use the verified native Full partition or an admitted scoped-death companion for the 2022–2025 baseline window. Raw counts are annualised once using the headline population scale.",
        "Each person counts once in one effective current region and one death-day age group. Background, toxicity, excluded-only H. pylori and excluded-only MDR-TB deaths are outside this numerator.",
        "Both panels partition the same headline infection deaths. Adding them would count each person twice. Overlapping bacterium-associated death counts are separate.",
    ]
    if n_runs:
        included = [
            PureWindowsPath(str(runs[index].get("meta", {}).get("source_file", f"Run {index + 1}"))).name
            for index in counts["run"].unique()
        ]
        footnotes.append("Included summaries: " + "; ".join(map(escape, included)) + ".")
    extra_html = ""
    if not summary.empty:
        display = summary.copy()
        for column in ("Mean annual deaths", "95% CI (lower)", "95% CI (upper)"):
            display[column] = display[column].map(lambda value: f"{value:,.0f}")
        if n_runs == 1:
            display[["95% CI (lower)", "95% CI (upper)"]] = "—"
        display = display.rename(columns={
            "95% CI (lower)": "Approximate 95% CI (lower)",
            "95% CI (upper)": "Approximate 95% CI (upper)",
        })
        extra_html = "<h2>Annual death counts</h2>\n" + _html_table(display)
    if problems:
        extra_html += "<h2>Excluded inputs</h2>\n<ul>" + "".join(
            f"<li>{escape(problem)}</li>" for problem in problems
        ) + "</ul>\n"
    _save_figure(
        fig,
        out_dir,
        _F14_STEM,
        _F14_TITLE,
        note,
        footnotes,
        agg=agg if not problems else None,
        extra_html=extra_html,
        status=("partial" if problems else None) if n_runs else "no-eligible-runs",
    )
    return {"generated": "real data" if n_runs else "placeholder", "n_runs": n_runs, "excluded_runs": len(problems)}


# Figure 15. WHO BPPL 2024, Annex 2, Table A2.1. Rows retain the published
# bands, including the open upper band. The marker is a model proxy only.
_CFR_STEM = _report_stem("make_figure_15_case_fatality")
_CFR_TITLE = "Figure 15. 30-day case fatality after the first AST order, 2022–2025"
_CFR_BANDS = ((0, 5, "<5%"), (5, 10, "5–10%"), (11, 20, "11–20%"), (21, 30, "21–30%"), (30, 100, ">30%"))
# Bacterium slug, marker drug, display name, WHO resistance class, band index.
_CFR_GROUPS = (
    ("invasive_non_typhoidal_salmonella_spp", "ciprofloxacin", "Invasive non-typhoidal Salmonella", "Fluoroquinolones", 0),
    ("neisseria_gonorrhoeae", "ciprofloxacin", "N. gonorrhoeae", "Fluoroquinolones", 0),
    ("neisseria_gonorrhoeae", "ceftriaxone", "N. gonorrhoeae", "3GC", 0),
    ("streptococcus_pyogenes", "erythromycin", "S. pyogenes (group A)", "Macrolides", 0),
    ("shigella_spp", "ciprofloxacin", "Shigella spp.", "Fluoroquinolones", 1),
    ("morganella_spp", "ceftriaxone", "Morganella spp.", "3GC", 1),
    ("streptococcus_agalactiae", "penicillin_g", "S. agalactiae (group B)", "Penicillin", 1),
    ("escherichia_coli", "ceftriaxone", "E. coli", "3GC", 2),
    ("salmonella_enterica_serovar_typhi", "ciprofloxacin", "Salmonella Typhi", "Fluoroquinolones", 2),
    ("enterobacter_spp", "ceftriaxone", "Enterobacter spp.", "3GC", 2),
    ("citrobacter_spp", "ceftriaxone", "Citrobacter spp.", "3GC", 2),
    ("proteus_spp", "ceftriaxone", "Proteus spp.", "3GC", 2),
    ("serratia_spp", "ceftriaxone", "Serratia spp.", "3GC", 2),
    ("streptococcus_pneumoniae", "erythromycin", "S. pneumoniae", "Macrolides", 2),
    ("haemophilus_influenzae", "ampicillin", "H. influenzae", "Ampicillin", 2),
    ("escherichia_coli", "meropenem", "E. coli", "Carbapenems", 3),
    ("klebsiella_pneumoniae", "ceftriaxone", "K. pneumoniae", "3GC", 3),
    ("enterococcus_faecium", "vancomycin", "E. faecium", "Vancomycin", 3),
    ("staphylococcus_aureus", "flucloxacillin", "S. aureus", "Methicillin", 3),
    ("klebsiella_pneumoniae", "meropenem", "K. pneumoniae", "Carbapenems", 4),
    ("acinetobacter_baumannii", "meropenem", "A. baumannii", "Carbapenems", 4),
    ("pseudomonas_aeruginosa", "meropenem", "P. aeruginosa", "Carbapenems", 4),
    ("enterobacter_spp", "meropenem", "Enterobacter spp.", "Carbapenems", 4),
)
_CFR_COLUMNS = [
    f"cfr30_{slug}_{drug}_{status}_{metric}"
    for slug, drug, *_ in _CFR_GROUPS
    for status in ("resistant", "susceptible")
    for metric in ("cases", "deaths")
]
_CFR_FOLLOW_UP = 30
_CFR_AST = "ast_order_cfr30_window"


def _cfr_order_counts(vector: str) -> list[list[int]]:
    """Validate the complete order window independently of acquisition dates."""
    tokens = vector.split(";")
    if len(tokens) != 5 * len(_CFR_GROUPS) or not all(
        re.fullmatch(r"[0-9]{1,20}", x) and int(x) < 2**64 for x in tokens
    ):
        raise ValueError("invalid or incomplete AST-order follow-up vector")
    totals = []
    by_organism = {}
    for j, (slug, drug, *_) in enumerate(_CFR_GROUPS):
        n, r, rd, s, sd = map(int, tokens[5*j:5*j+5])
        if r + s != n or rd > r or sd > s:
            raise ValueError(f"inconsistent AST follow-up for {slug} / {drug}")
        # Two marker drugs for one organism share the patients and death dates.
        if by_organism.setdefault(slug, (n, rd + sd)) != (n, rd + sd):
            raise ValueError(f"AST marker cohorts disagree for {slug}")
        totals.append([r, rd, s, sd])
    return totals


def _cfr_run_counts(csv_path: Path) -> tuple[list[list[int]], list[list[int]]]:
    """Read the first-order and all-acquisition cohorts in a single pass."""
    first = (2022 - _F1_SIM_EPOCH_YEAR) * 365
    stop = (2026 - _F1_SIM_EPOCH_YEAR) * 365
    path = csv_path.resolve()
    stamp = _f2_file_identity(path.stat())
    index = (_daily_index.get() or _f2_setting_window)(path, stamp, first, stop)
    header, offsets = index if index is not None else (_simulation_csv_column_names(path), None)
    acquisitions = "infection_acquisition_events_by_bacteria"
    fields = ["simulation_summary_schema_version", "run_id", "time_step", "policy_option",
              acquisitions, _CFR_AST, *_CFR_COLUMNS]
    if not header or not set(fields).issubset(header):
        raise ValueError("missing AST-order or acquisition follow-up counts in the main CSV (schema 18 required)")
    if len(header) != len(set(header)) or any(f"{name}.1" in header for name in fields):
        raise ValueError("duplicate input columns")

    # Share Figure 2's index of daily rows, including its row-width and source checks.
    rows = {}
    orders = None
    run_ids = set()
    texts = len(fields) - len(_CFR_COLUMNS)
    with closing(_f2_setting_batches(path, stamp, header, offsets, fields, 1460, texts)) as batches:
        for batch in batches:
            policy = batch["policy_option"]
            if not policy.str.fullmatch(r"[0-9]+(?:\.[0-9]+)?", na=False).all():
                raise ValueError("invalid policy")
            baseline = batch[policy.str.fullmatch(r"0+(?:\.0+)?", na=False)]
            if not baseline["time_step"].str.fullmatch(r"[0-9]{1,10}", na=False).all():
                raise ValueError("invalid model day")
            days = baseline["time_step"].astype("int64")
            window = baseline.loc[days.ge(first) & days.lt(stop)]
            if window.empty:
                continue
            if not window["simulation_summary_schema_version"].eq("18").all():
                raise ValueError("schema 18 required")
            run_ids.update(window["run_id"])
            counts = [_f2_setting_exact_counts(window[name]) for name in _CFR_COLUMNS]
            for day, vector, ordered, values in zip(
                window["time_step"], window[acquisitions], window[_CFR_AST], zip(*counts), strict=True
            ):
                step = int(day)
                if step in rows:
                    raise ValueError("duplicate baseline day")
                if step == stop - 1:
                    orders = _cfr_order_counts(ordered)
                elif ordered != "0;0":
                    raise ValueError("unexpected AST-order counts before the end of the window")
                if step < first + _CFR_FOLLOW_UP and any(values):
                    raise ValueError("30-day counts before the first complete follow-up")
                parts = vector.split(";")
                if len(parts) != len(_F15_KNOWN_BACTERIA_SLUGS) or not all(
                    re.fullmatch(r"[0-9]{1,20}", token) for token in parts
                ):
                    raise ValueError("invalid acquisition counts")
                rows[step] = (tuple(map(int, parts)), values)
    if _f2_file_identity(path.stat()) != stamp:
        raise ValueError("source changed while reading case fatality counts")
    if orders is None or sorted(rows) != list(range(first, stop)):
        raise ValueError("one baseline row per day of 2022–2025 is required")
    run_id = next(iter(run_ids)) if len(run_ids) == 1 else ""
    artifact = validated_run_artifact_id(csv_path)
    if (not re.fullmatch(r"[0-9]{1,7}", run_id) or not 1 <= int(run_id) <= 1_000_000
            or (artifact and int(artifact.split("_")[0]) != int(run_id))):
        raise ValueError("expected one matching run ID")

    # Cross-check each day's denominator against independent acquisition counts.
    positions = {slug.rstrip(".").replace("-", "_"): i
                 for i, slug in enumerate(_F15_KNOWN_BACTERIA_SLUGS)}
    totals = []
    for j, (slug, drug, *_) in enumerate(_CFR_GROUPS):
        total = [0, 0, 0, 0]
        for day in range(first, stop - _CFR_FOLLOW_UP):
            events = rows[day][0]
            expected = events[positions[slug]]
            if slug == "enterobacter_spp":
                expected += events[positions["enterobacter_cloacae"]]
            values = rows[day + _CFR_FOLLOW_UP][1][4*j:4*j + 4]
            r, rd, s, sd = values
            if rd > r or sd > s or r + s != expected:
                raise ValueError(f"inconsistent follow-up for {slug} / {drug} on acquisition day {day}")
            for k, value in enumerate(values):
                total[k] += value
        totals.append(total)
    return orders, totals


def _cfr_percent(deaths: int, cases: int) -> str:
    if not cases:
        return "—"
    if deaths and 100 * deaths / cases < 0.01:
        return "<0.01%"
    return f"{100 * deaths / cases:.2f}%"


def _cfr_table(counts: list[list[int]]) -> pd.DataFrame:
    rows = []
    for (_, drug, name, group, band), (r, rd, s, sd) in zip(_CFR_GROUPS, counts):
        ratio = rd * s / (r * sd) if r and sd else None
        rows.append({
            "Bacterium": name, "Resistance to": group, "Model marker": drug.replace("_", " "),
            "WHO band": escape(_CFR_BANDS[band][2]),
            "R cases": f"{r:,}", "R deaths": f"{rd:,}", "R fatality": escape(_cfr_percent(rd, r)),
            "S cases": f"{s:,}", "S deaths": f"{sd:,}", "S fatality": escape(_cfr_percent(sd, s)),
            "Risk ratio (R/S)": "—" if ratio is None else "&lt;0.01" if 0 < ratio < 0.01 else f"{ratio:.2f}",
        })
    return pd.DataFrame(rows)


def _cfr_plot(counts: list[list[int]]) -> plt.Figure:
    """Separate the two point rows so identical percentages remain visible."""
    colours = ("#ba303b", "#145a9b")
    ink, muted, shade = "#17334a", "#465e71", "#f4d69a"
    peak = max((100 * d / n for row in counts for n, d in (row[:2], row[2:]) if n), default=0)
    limit = min(100, max(40, 10 * int(np.ceil((peak + 2) / 10))))
    fig, ax = plt.subplots(figsize=(14.5, 11.6))
    fig.subplots_adjust(left=.385, right=.80, top=.865, bottom=.082)
    fig.suptitle("30-day case fatality after the first AST order", x=.025, y=.98,
                 ha="left", fontsize=19, fontweight="bold", color=ink)
    fig.text(.025, .934, "Figure 15   /   Identified infections with AST ordered in 2022–2025   /   All-cause deaths per 100 episodes",
             fontsize=11, color=muted)
    for x, label, colour in ((.025, "Resistant", colours[0]), (.148, "Susceptible", colours[1])):
        fig.text(x, .903, "●", color=colour, size=13, va="center")
        fig.text(x + .017, .903, label, fontsize=11, va="center", color=ink)
    fig.add_artist(mpatches.Rectangle((.29, .896), .022, .013, transform=fig.transFigure,
                                      facecolor=shade, edgecolor="none"))
    fig.text(.32, .903, "WHO mortality band for resistant infections only", va="center",
             fontsize=11, color=ink)

    ax.set_xlim(0, limit)
    ax.set_ylim(len(counts) - .5, -.5)
    ax.set_yticks([])
    ax.xaxis.set_major_locator(mticker.MultipleLocator(5 if limit <= 50 else 10))
    ax.xaxis.set_major_formatter(mticker.PercentFormatter(100, decimals=0))
    ax.tick_params(axis="x", length=0, labelsize=10, pad=7, colors=muted)
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", color="#d6e0e6", linewidth=.6)
    for x, label, colour, align in (
        (.025, "Bacterium", ink, "left"), (.232, "Resistance to", ink, "left"),
        (.847, "Resistant", colours[0], "center"), (.912, "Susceptible", colours[1], "center"),
        (.971, "WHO", ink, "center"),
    ):
        fig.text(x, .873, label, ha=align, color=colour, fontweight="bold", fontsize=10)

    for i, ((_, _, label, group, tier), values) in enumerate(zip(_CFR_GROUPS, counts)):
        low, high, band = _CFR_BANDS[tier]
        if i and tier != _CFR_GROUPS[i - 1][-1]:
            ax.axhline(i - .5, xmin=-.87, xmax=1.47, clip_on=False, lw=.8, color="#b6c7d1")
        ax.barh(i, min(limit, high) - low, left=low, height=.74, color=shade, zorder=1)
        if high > limit:
            ax.plot(limit, i, marker=">", color="#be862d", ms=5, clip_on=False)
        y = .865 - (i + .5) * (.865 - .082) / len(counts)
        fig.text(.025, y, label, va="center", fontsize=10.2, color=ink)
        fig.text(.232, y, group, va="center", fontsize=10, color=muted)
        fig.text(.971, y, band, va="center", ha="center", fontsize=10, color=ink)
        for j, (cases, deaths) in enumerate((values[:2], values[2:])):
            if cases:
                ax.scatter(100 * deaths / cases, i + (-.14 if j == 0 else .14),
                           s=43, color=colours[j], edgecolor="white", linewidth=.65,
                           clip_on=False, zorder=4)
            fig.text((.847, .912)[j], y, _cfr_percent(deaths, cases), ha="center",
                     va="center", fontsize=10, color=colours[j], fontweight="bold")
    fig.text(.025, .027, "3GC = third-generation cephalosporins. A dash indicates no cases. "
             "WHO BPPL 2024, Table A2.1 combines 30-day and in-hospital mortality evidence.",
             fontsize=10, color=muted)
    return fig


def make_figure_15_case_fatality(csv_paths: list[Path], out_dir: Path, agg: dict | None = None) -> None:
    totals = [[0] * 4 for _ in _CFR_GROUPS]
    acquisitions = [[0] * 4 for _ in _CFR_GROUPS]
    included, excluded = [], []
    for path in csv_paths:
        try:
            orders, all_cases = _cfr_run_counts(path)
        except (OSError, ValueError) as error:
            excluded.append(f"{escape(path.name)} ({escape(str(error))})")
            continue
        included.append(escape(path.name))
        for destination, counts in ((totals, orders), (acquisitions, all_cases)):
            for total, row in zip(destination, counts, strict=True):
                for i, value in enumerate(row):
                    total[i] += value

    if not included:
        _save_figure(None, out_dir, _CFR_STEM, _CFR_TITLE,
                     "Figure 15 requires a complete 2022–2025 baseline window with schema 18 follow-up counts.",
                     excluded, status="no-eligible-runs")
        return

    note = ("AST means antimicrobial susceptibility testing. Each percentage divides all-cause deaths "
            "on days 1–30 after the first AST order by eligible episodes in that group, "
            f"pooled across {len(included)} included run(s).")
    notes = [
        "The shading shows WHO mortality categories for resistant infections. These categories do not express statistical uncertainty. WHO includes 30-day "
        "and in-hospital mortality. Differences in patient mix and follow-up limit direct comparison.",
        "Entry requires bacterial identification and a first AST order during the window, even if acquisition "
        "was earlier. The order day approximates specimen collection. Both groups require 30 subsequent "
        "days of observable follow-up, so orders in the final 30 days of 2025 are excluded.",
        "The model freezes the specimen at ordering. A positive simulated AST result for the marker drug "
        "defines R and a negative result defines S. The calculation includes the model's reporting errors "
        "on the scheduled result day, even when the patient dies before receiving a report.",
        "Deaths before the result and after clearance count. A reported result is not required. "
        "Who gets tested depends on clinical circumstances and access. Use caution when comparing policies "
        "that change testing. Each episode counts separately. One death can follow several episodes and an episode can "
        "qualify for two markers. Do not sum rows. The unadjusted risk ratio divides R fatality by S "
        "fatality. A dash indicates no cases or an undefined ratio. Small counts can give unstable estimates.",
        "The Enterobacter rows include E. cloacae and the separate Enterobacter spp. category. "
        "The model covers only invasive non-typhoidal Salmonella within WHO’s broader category.",
        "Included runs — " + ", ".join(included),
    ]
    if excluded:
        notes.append("Excluded inputs — " + ", ".join(excluded))
    # Keep WHO categories separate from the model's scoring intervals.
    observed = inside = 0
    for (*_, tier), (cases, deaths, _, _) in zip(_CFR_GROUPS, totals):
        if cases:
            observed += 1
            lo, hi, _label = _CFR_BANDS[tier]
            value = 100 * deaths / cases
            inside += int(value < hi if tier == 0 else value > lo if tier == 4 else lo <= value <= hi)
    notes.append(f"{inside} of {observed} observed resistant groups fall within their WHO bands. "
                 "This comparison is descriptive and has zero weight in the Paper 1 score.")
    extra = (
        "<h2>First AST orders, deaths and unadjusted risk ratios</h2>" + _html_table(_cfr_table(totals))
        + "<details><summary>All acquisitions, including untested infections</summary>"
        "<p>This separate comparison starts at acquisition. It includes deaths on days 1–30 after acquisition "
        "and classifies resistance from the stored marker value above 0.001 at acquisition. All other values "
        "are in S. The final 30 acquisition days are excluded. The WHO bands apply to resistant infections only.</p>"
        + _html_table(_cfr_table(acquisitions)) + "</details>"
    )
    _save_figure(_cfr_plot(totals), out_dir, _CFR_STEM, _CFR_TITLE, note, notes,
                 agg=agg if not excluded else None, extra_html=extra,
                 status="partial" if excluded else None)


def _index_existing_link_items(out_dir: Path, items: list[tuple[str, str]]) -> str:
    """List every item with its status. Link only the pages that exist."""
    body = ""
    for fname, label in items:
        label = escape(label, quote=False)
        page = out_dir / fname
        entry = f"<a href='{fname}'><strong>{label}</strong></a>"
        status = reason = None
        if page.is_file():
            # The status tag precedes the title, even for large tables.
            with page.open("rb") as source:
                header = source.read(512).partition(b"<title>")[0]
            status = next((key for key in _PAGE_STATUS if _status_tag(key).encode() in header), None)
            if status not in (None, "partial", "table-only"):
                # A page without results gives its reason in the first note.
                note = re.search(
                    r"</h1>.*?<p class='note'>(.*?)</p>", page.read_text(encoding="utf-8"), re.DOTALL,
                )
                reason = re.sub(r"<[^>]+>", "", note[1]) if note else None
        else:
            print(f"  Index: missing output {fname}")
            entry, status = label, "unavailable"
            reason = "The supplied inputs have no usable data for this item."
        badge = f"<strong>{_PAGE_STATUS[status]}</strong> · " if status else ""
        detail = f"<br><span class='note'>{reason}</span>" if reason else ""
        body += f"<li>{badge}{entry}{detail}</li>\n"
    return body


def make_index(agg: dict, out_dir: Path) -> None:
    n = agg.get("n_runs", 1)

    sections = ""
    for heading, items in _paper_sections((out_dir / FIGURES_DIRNAME / f"{_EXPOSURE_STEM}.html").is_file()).items():
        links = _index_existing_link_items(
            out_dir, [(f"{page}.html", label) for page, label in items.values()],
        )
        sections += f"<h2>{heading}</h2>\n<ul>\n{links}</ul>\n"

    body  = _html_head("Paper Outputs — AMR Simulation")
    body += "<h1>AMR simulation results</h1>\n"
    body += (
        "<p>We compare simulated outcomes with <strong>review-informed reference estimates</strong> "
        "from published studies, surveillance, disease burden estimates and clinical judgement. "
        "Some comparisons are highly uncertain. Figure notes distinguish published intervals, "
        "review-informed plausible ranges, WHO mortality bands and variation between runs.</p>"
        "<p>Examine the pattern, size and direction of discrepancies as well as the proportion within range. "
        "These comparisons do not fit parameters or establish predictive accuracy.</p>\n"
    )
    body += f"<p class='note'>Runs included: {n}</p>\n"
    meta = agg.get("meta", {})
    if meta.get("summary_reference_set"):
        body += "<p>The AMR model has not been scientifically calibrated.</p>\n"
        body += (
            "<p>AMR reference manifest (SHA-256)<br>"
            f"<code>{escape(meta['reference_manifest_sha256'])}</code></p>\n"
        )
    else:
        body += "<p>These snapshots do not identify a reference set. Check the original run records before comparing results.</p>\n"
    if agg.get("custom_target_ranges"):
        body += ("<p>The figures use supplied ranges for matching estimates. "
                 "These ranges do not change the calibration scores in the snapshots.</p>\n")
    if paper_estimates_enabled(agg) and n == 1:
        page = _report_stem("make_figure_1_calibration_headline_metrics") + ".html"
        headline = out_dir / FIGURES_DIRNAME / page
        if headline.is_file() and "id='paper-calibration'" in headline.read_text(encoding="utf-8"):
            body += f"<p><a href='{FIGURES_DIRNAME}/{page}#paper-calibration'>Paper 1 calibration review in Figure 1</a></p>"
    if (out_dir / RANGE_PAGE).is_file():
        body += (
            f"<p><a href='{RANGE_PAGE.as_posix()}'>Reference estimates and ranges in the register</a> "
            "include both scored and contextual comparisons.</p>\n"
        )
    failed = sections.count(f"<strong>{_PAGE_STATUS['error']}</strong>")
    if failed:
        body += (
            f"<p><strong>This report is incomplete.</strong> {failed} item(s) failed and are marked "
            f"“{_PAGE_STATUS['error']}”. An error does not mean that the data are missing.</p>\n"
        )
    body += sections
    body += "</body></html>"
    _save(out_dir / "index.html", body)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

_RANGE_TITLE = "Review-informed reference estimates and ranges"


def _display_register(ranges: pd.DataFrame) -> pd.DataFrame:
    """Provide plain-language labels while preserving the versioned data."""
    display = pathway_figures.incidence_display_register(ranges).copy()
    display["provenance_class"] = display["provenance_class"].replace({
        "published_source_range": "Published estimate",
        "source_informed_transformed": "Derived estimate",
        "expert_best_guess_placeholder": "Provisional modelling assumption",
        "structural_design": "Model design constraint",
    })
    display["interval_kind"] = display["interval_kind"].replace({
        "published_uncertainty_range": "Published uncertainty interval",
        "derived_plausible_range": "Derived plausible range",
        "expert_plausible_range": "Review-informed plausible range",
        "design_constraint": "Model design constraint",
    })
    return display.rename(columns={
        "target_set_version": "Version", "target_family": "Measure group",
        "target_key": "Key", "target_label": "Measure", "target_year": "Model comparison year",
        "central_value": "Reference estimate", "plausible_lower": "Lower",
        "plausible_upper": "Upper", "unit": "Unit", "interval_kind": "Type of range",
        "provenance_class": "Basis of estimate", "source_id": "Source ID",
        "source_url_or_doi": "Source", "range_method": "Range method",
        "rationale": "Rationale", "last_reviewed": "Last reviewed",
    }).map(lambda value: escape(str(value)) if isinstance(value, str) else value)


def make_calibration_target_range_registry(agg: dict, out_dir: Path) -> None:
    ranges = agg.get("calibration_target_ranges", pd.DataFrame())
    if not isinstance(ranges, pd.DataFrame) or ranges.empty:
        return
    body = _html_head(_RANGE_TITLE)
    body += _back_link()
    body += f"<h1>{_RANGE_TITLE}</h1>\n"
    body += (
        "<p>Published estimates retain the source's uncertainty interval where available. "
        "Derived estimates use a conversion or extrapolation. Review-informed estimates may combine "
        "several sources with judgement. A provisional modelling assumption indicates limited direct evidence. "
        "A plausible range has no specified statistical coverage.</p>"
        "<p class='note'>These bounds do not enter calibration scores in the historical diagnostic or its "
        "acceptance gates. The Paper 1 score uses the selected ranges described in the model description. "
        "Estimates not listed remain point-only in this register. The historical entries can differ from the reference values "
        "used in the figures. Figure 2 uses separate class-level ranges. The figure notes give the applicable definitions. "
        "Variation across simulation runs is reported separately.</p>\n"
    )
    if paper_estimates_enabled(agg):
        ranges = paper_estimates(ranges)
        body += ("<p>Stage 5B paper estimates. Incidence is stored as episodes per person-year. "
                 "Multiply by 100 for Figure 13. Hospital acquisition is a percentage of all new episodes. "
                 "Source links and clinical definitions accompany each figure.</p>")
    body += _html_table(_display_register(ranges))
    body += "</body></html>"
    _save(out_dir / RANGE_PAGE, body)


def _parse_arguments(input_args: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate paper tables and figures from calibration snapshots.",
        allow_abbrev=False,
    )
    parser.add_argument("paths", nargs="+", help="Calibration snapshot file or glob")
    parser.add_argument(
        "--include-exposure-diagnostic", action="store_true",
        help="Add an unnumbered antibiotic exposure diagnostic to this standalone report.",
    )
    parser.add_argument(
        "--out-dir", action="append", metavar="DIR",
        help=(
            f"New or empty directory. By default, update {OUT_DIR.name}/: replace or remove "
            "generated files and keep unrelated ones."
        ),
    )
    parser.add_argument(
        "--target-ranges", action="append", metavar="FILE",
        help="Display a target range registry. Requires --point-targets.",
    )
    parser.add_argument(
        "--point-targets", action="append", metavar="FILE",
        help="Point targets corresponding to --target-ranges.",
    )
    if not input_args:
        print("Usage: python -m amr_simulation_output_analysis.make_paper_tables "
              "<calibration_summary_*.txt> [...]")
        sys.exit(1)

    for arg in input_args:
        option = arg.partition("=")[0]
        if option in {"--legacy-without-sf5", "--resistance-target-set", "--resistance-only"}:
            parser.error(f"{option} is not supported by this version of the paper generator")
    args = parser.parse_intermixed_args(input_args)
    for option in ("out_dir", "target_ranges", "point_targets"):
        values = getattr(args, option)
        if values is not None:
            if len(values) != 1 or not values[0].strip():
                parser.error(f"--{option.replace('_', '-')} requires exactly one nonempty path")
            setattr(args, option, Path(values[0]))
    if (args.target_ranges is None) != (args.point_targets is None):
        raise ValueError("--target-ranges and --point-targets must be supplied together")
    return args


def _resolve_snapshots(patterns: list[str]) -> list[Path]:
    """Fail the whole request when any pattern or file is invalid."""
    paths: list[Path] = []
    seen_paths: set[Path] = set()
    for pattern in patterns:
        literal = _resolve_project_path(pattern)
        candidates = [literal] if literal.exists() else sorted(map(Path, glob.glob(pattern)))
        if not candidates and not Path(pattern).is_absolute():
            candidates = sorted(map(Path, glob.glob(str(REPO_ROOT / pattern))))
        if not candidates:
            raise ValueError(f"No input file matches {pattern!r}")
        for candidate in candidates:
            if not candidate.is_file():
                raise ValueError(f"Expected a calibration snapshot file: {candidate}")
            resolved = candidate.resolve()
            if resolved not in seen_paths:
                paths.append(candidate)
                seen_paths.add(resolved)
    return paths


def _check_snapshot_set(paths: list[Path], runs: list[dict]):
    """Validate standalone inputs before aggregating or publishing any files.

    Earlier snapshots lack provenance. Keep those separate from versioned
    inputs. The isolated Job Runner renderers only receive a single run and
    do not import the standalone reference reader.
    """
    if __package__:
        from . import report_inputs
    else:
        import report_inputs

    keys = set()
    for path, run in zip(paths, runs, strict=True):
        meta = run["meta"]
        year = meta.get("target_year", "")
        # The figures and captions use the 2022–2025 reporting window.
        if year != "2025":
            raise ValueError(f"These figures require a 2025 calibration snapshot: {path}")
        keys.add((meta.get("summary_reference_set"), meta.get("reference_manifest_sha256")))
    if len(keys) != 1:
        raise ValueError("Use snapshots with the same target year and reference set in each report.")
    definition, digest = keys.pop()
    if definition is None and digest is None:
        report_inputs.reject_unversioned_matrix(REPO_ROOT)
        return
    references = report_inputs.load_report_inputs(REPO_ROOT)
    if (definition, digest) != (references.definition, report_inputs.MANIFEST_SHA256):
        raise ValueError("The snapshot reference set is incomplete or differs from this model revision.")
    return references


def _columns_for_figures(csv_path: Path) -> set[str]:
    """Name this file's daily columns for the figures that share one copy.

    A renderer that needs any other column reads the CSV itself, so a column missing
    here costs time but cannot change a figure. Figures 2A, 2B and 15 instead share
    their own index of the complete rows.
    """
    header = _simulation_csv_column_names(csv_path) or ()
    available = set(header)
    wanted = {
        "policy_option", "run_id", "simulation_year", "year", "time_in_years", "time_step",
        *_SF4_ACQUISITION_COLUMNS,  # Figures 6 and 12
        *_F7_REQUIRED_COLUMNS,  # Figure 8
        *(column for _, column in _F8_OLD_CONTEXT_COLUMNS + _F8_DETAILED_CONTEXT_COLUMNS),  # Figure 9
        *_F11_REQUIRED_COLUMNS, *_F11_OPTIONAL_COLUMNS,  # Figure 10
        *_sf4_exact_required_columns(),  # Figure 12
        _SF1_NUMERATOR_COLUMN, _SF1_DENOMINATOR_COLUMN,
        *_SF3_REQUIRED_COLUMNS, *_SF3_ANY_R_COLUMNS,
        _SF5_SCHEMA_COLUMN, _SF5_COLLECTION_ENABLED_COLUMN, diagnostic_testing.COLUMN,
        _SF6_TOTAL_COLUMN,
        # Figure 12 also reads the active infection-days of Supplementary Figure S8.
        *_ST1_REQUIRED_VECTOR_COLUMNS, *_ST1_REQUIRED_SEPSIS_COLUMNS, *_ST1_OPTIONAL_VECTOR_COLUMNS,
    }
    # The overall resistance series also reads the acquisition totals and
    # the two reserved organism rows when decoding complete setting counts.
    for name in (_F6_PEOPLE_COLUMN, _F6_ANY_RESISTANCE_COLUMN,
                 _F6_SERIOUS_RESISTANCE_COLUMN, _F6B_DENOMINATOR_COLUMN):
        if (column := _f6_column(name, available)) is not None:
            wanted.add(column)
    for _, suffix in _SF5_SETTINGS:
        wanted.update(_sf5_stage_columns_for_suffix(suffix))
    for slug in _F15_KNOWN_BACTERIA_SLUGS:
        wanted.update(_sf6_hospital_columns_for_slug(slug, available))
        wanted.update(_f6b_any_r_columns_for_slug(slug, available))
    for pair in _figure_15_applied_pairs(header)[0].values():  # Figure 11
        wanted.update(pair)
    return wanted & available


@contextmanager
def _stable_report_sources(
    csv_runs: list[tuple[Path, float | None]],
    identities: dict[Path, tuple[int, ...]] | None = None,
):
    """Reject an inconsistent report if a matched CSV changes before rendering ends.

    main passes the identities from before it checked the recorded digests. Otherwise a
    file replaced after its check would count as the original.
    """
    identities = identities or {path: _f2_file_identity(path.stat()) for path, _ in csv_runs}
    for path in identities:
        # A new invocation can reuse a pathname for a different file.
        resolved = path.resolve()
        _CSV_HEADER_CACHE.pop(resolved, None)
        _FIGURE_15_ROWS_CACHE.pop(resolved, None)
    # Equal size and timestamps are not proof of identical content across
    # reports. Keep the four recent indexes local to this invocation.
    index = lru_cache(maxsize=4)(_f2_setting_window)
    token = _daily_index.set(index)
    try:
        yield
        for path, original in identities.items():
            if _f2_file_identity(path.stat()) != original:
                raise ValueError(f"Source changed while rendering {path.name}")
    finally:
        _daily_index.reset(token)
        index.cache_clear()


@contextmanager
def _share_csv_columns(out: Path):
    """Let the figures share one pass over each very wide CSV while a report is rendered.

    This only saves time. Without the helper, every figure reads the CSV itself.
    """
    try:
        if __package__:
            from .shared_csv_columns import SharedCsvColumns
        else:
            from shared_csv_columns import SharedCsvColumns
    except ImportError as error:
        print(f"  Every figure reads its simulation CSVs directly, which takes longer: {error}")
        sharing = nullcontext()
    else:
        sharing = SharedCsvColumns(_columns_for_figures, out)

    with sharing as shared:
        token = _shared_csv.set(shared)
        try:
            yield
        finally:
            _shared_csv.reset(token)


def main(input_args: list[str]) -> None:
    args = _parse_arguments(input_args)
    validate_paper_reports()
    out = args.out_dir if args.out_dir is not None else OUT_DIR
    explicit = args.out_dir is not None
    _check_destination(out, explicit=explicit)
    paths = _resolve_snapshots(args.paths)
    print(f"Parsing {len(paths)} calibration file(s)...")
    runs = parse_files(paths)
    references = _check_snapshot_set(paths, runs)
    # Check each recorded CSV digest once, before anything is aggregated or published.
    identities: dict[Path, tuple[int, ...]] = {}
    csv_runs_with_scale = _discover_simulation_csvs_with_scale(
        paths, [run["meta"].get("scoped_death_full_sha256") for run in runs], identities,
    )
    agg = aggregate(runs)
    if args.target_ranges is not None:
        agg["custom_target_ranges"] = True
        target_year = int(float(agg["meta"]["target_year"]))
        expected_points = load_expected_points(_resolve_project_path(args.point_targets))
        agg["calibration_target_ranges"] = load_target_ranges(
            _resolve_project_path(args.target_ranges), expected_year=target_year,
            expected_points=expected_points,
        )
    elif references is not None:
        register = load_reference_ranges(references)
        agg["calibration_target_ranges"] = (
            carriage.reviewed_registry(register) if agg.get("carriage_ranges") else register
        )
    print(f"  -> {len(runs)} run(s) parsed and aggregated.")

    # A renderer may discover invalid data late. Keep the last usable report
    # intact until every requested renderer has finished without an error.
    out.parent.mkdir(parents=True, exist_ok=True)
    print(f"\nGenerating paper outputs in {out.absolute()} ...")
    with TemporaryDirectory(dir=out.parent, prefix=".paper-") as temporary:
        staged = Path(temporary)
        options = {"include_exposure": True} if args.include_exposure_diagnostic else {}
        with _stable_report_sources(csv_runs_with_scale, identities), _share_csv_columns(out):
            errors = _render_report(paths, runs, agg, staged, csv_runs_with_scale, **options)
            shared = _shared_csv.get()
            if shared is not None:
                shared.verify_sources()
        if errors and (out / "index.html").exists():
            raise ValueError("\n  ".join([
                f"The earlier report in {out} was not changed because some items failed. "
                "To keep the other items, choose a new directory with --out-dir.",
                *errors,
            ]))
        _publish_report(staged, out, explicit=explicit)
    if errors:
        raise ValueError("\n  ".join([f"{out / 'index.html'} is incomplete. Some items failed.", *errors]))
    print(f"\nDone. Open {out / 'index.html'} to browse paper outputs.")


class _PaperCall:
    """One bound renderer. Delay CSV filtering until this page actually runs."""

    def __init__(self, action: Callable, *args, kind="figure", columns=None, **kwargs):
        self.action = action
        self.args = args
        self.kwargs = kwargs
        self.kind = kind
        self.columns = columns

    def draw(self, *, standalone_label: str | None = None) -> str | None:
        """Apply the same input filter in both modes and pass back any unavailable reason."""
        args = self.args
        if self.columns is not None:
            selected = _filter_simulation_csvs_with_columns(args[0], self.columns, standalone_label)
            args = (selected, *args[1:])
        result = self.action(*args, **self.kwargs)
        # Some older renderers return diagnostic dictionaries for direct callers.
        return result if isinstance(result, str) else None


def _paper_calls(
    paths: list[Path], runs: list[dict], agg: dict, out: Path,
    csv_runs_with_scale: list[tuple[Path, float | None]],
    *, worker: bool = False,
) -> dict[str, _PaperCall]:
    """Bind stable report IDs to explicit Python calls for both entry points."""
    csv_paths = [csv for csv, _scale in csv_runs_with_scale]
    resistance = {"kind": "comparison", "runs": runs, "summary_mode": FIGURE2_SUMMARY_MODE}
    calibration = {"require_simulation": True} if worker else {}
    return {
        "make_t1": _PaperCall(make_t1, out, kind="table"),
        "make_supplementary_table_s2_resistance_benchmarks": _PaperCall(
            make_supplementary_table_s2_resistance_benchmarks, runs, out, agg=agg, kind="table",
        ),
        "make_figure_1_calibration_headline_metrics": _PaperCall(
            make_figure_1_calibration_headline_metrics, agg, out, runs=runs, worker=worker, **calibration,
        ),
        "make_figure_2i": _PaperCall(make_figure_2_paper_parts, agg, out, part="2i", **resistance),
        "make_figure_2ii": _PaperCall(make_figure_2_paper_parts, agg, out, part="2ii", **resistance),
        "make_figure_2iii": _PaperCall(make_figure_2_paper_parts, agg, out, part="2iii", **resistance),
        "make_figure_2a_hospital_resistance_fit": _PaperCall(
            make_figure_2a_hospital_resistance_fit, agg, out, csv_paths, **resistance,
        ),
        "make_figure_2b_community_resistance_fit": _PaperCall(
            make_figure_2b_community_resistance_fit, agg, out, csv_paths, **resistance,
        ),
        "make_figure_3_calibration_drug_class_share": _PaperCall(
            make_figure_3_calibration_drug_class_share, agg, out, **calibration,
        ),
        "make_figure_4_calibration_infection_deaths": _PaperCall(
            make_figure_4_calibration_infection_deaths, agg, out, **calibration,
        ),
        "make_figure_5_calibration_carriage_prevalence": _PaperCall(
            make_figure_5_calibration_carriage_prevalence, agg, out, **calibration,
        ),
        "make_figure_6b_resistance_trend_by_bacterium": _PaperCall(
            make_figure_6b_resistance_trend_by_bacterium, csv_paths, out,
        ),
        "make_figure_20_serious_r_by_hospital_community": _PaperCall(
            make_figure_20_serious_r_by_hospital_community, paths, out, agg=agg,
        ),
        "make_figure_7_infection_death_rate_by_region": _PaperCall(
            make_figure_7_infection_death_rate_by_region, csv_paths, out, agg=agg,
        ),
        "make_figure_8_antibiotic_use_by_context": _PaperCall(
            make_figure_8_antibiotic_use_by_context, csv_runs_with_scale, out, agg=agg,
        ),
        "make_figure_11_sepsis_context_effective_therapy": _PaperCall(
            make_figure_11_sepsis_context_effective_therapy, csv_paths, out, agg=agg,
        ),
        "make_figure_15_mean_activity_by_bacteria": _PaperCall(
            make_figure_15_mean_activity_by_bacteria, csv_paths, out, agg=agg,
        ),
        "make_figure_12_resistance_mechanisms_by_bacterium": _PaperCall(
            make_figure_12_resistance_mechanisms_by_bacterium, csv_paths, out, agg=agg,
        ),
        "make_figure_13_active_infection_incidence": _PaperCall(
            make_figure_13_active_infection_incidence, agg, out, runs=runs,
        ),
        "make_figure_14_infection_deaths_by_region_age": _PaperCall(
            make_figure_14_infection_deaths_by_region_age, runs, out, agg=agg,
        ),
        "make_figure_15_case_fatality": _PaperCall(make_figure_15_case_fatality, csv_paths, out, agg=agg),
        _F16_ID: _PaperCall(make_figure_16_clinical_pathways, agg, out, runs=runs),
        "make_supplementary_figure_s1_potential_activity_retained": _PaperCall(
            make_supplementary_figure_s1_potential_activity_retained, csv_paths, out, agg=agg,
            columns=[_SF1_NUMERATOR_COLUMN, _SF1_DENOMINATOR_COLUMN], allow_placeholder=not worker,
        ),
        "make_supplementary_figure_s2_microbiome_resistance_reservoir": _PaperCall(
            make_supplementary_figure_s2_microbiome_resistance_reservoir, runs, out, agg=agg,
        ),
        "make_supplementary_figure_s3_carrier_vs_non_carrier_incidence": _PaperCall(
            make_supplementary_figure_s3_carrier_vs_non_carrier_incidence, csv_paths, out, agg=agg,
            columns=_SF3_REQUIRED_COLUMNS,
        ),
        "make_supplementary_figure_s5_diagnostic_testing_targeted_treatment_cascade": _PaperCall(
            make_supplementary_figure_s5_diagnostic_testing_targeted_treatment_cascade, csv_paths, out, agg=agg,
        ),
        "make_supplementary_figure_s6_new_active_infection_denominators": _PaperCall(
            make_supplementary_figure_s6_new_active_infection_denominators, csv_paths, paths, out, agg=agg,
            columns=[_SF6_TOTAL_COLUMN],
        ),
        "make_supplementary_figure_s8_infection_outcome_pathway": _PaperCall(
            make_supplementary_figure_s8_infection_outcome_pathway, csv_paths, out, agg=agg,
            columns=_ST1_REQUIRED_VECTOR_COLUMNS,
        ),
        "make_figure_6_resistance_trend": _PaperCall(make_figure_6_resistance_trend, csv_paths, out),
        "make_figure_6c_serious_r_trend_by_bacterium": _PaperCall(
            make_figure_6c_serious_r_trend_by_bacterium, csv_paths, out,
        ),
    }


def validate_paper_reports() -> dict:
    """Check the installed call signatures and inventory without drawing or reading run data."""
    current = _read_paper_catalog()
    if current != _PAPER_CATALOG:
        raise ValueError("The paper report inventory changed after import.")
    calls = _paper_calls([], [], {}, OUT_DIR, [], worker=True)
    if calls.keys() != _REPORTS.keys():
        raise ValueError("Paper renderer and inventory IDs differ.")
    for name, call in calls.items():
        if call.kind != _REPORTS[name]["kind"]:
            raise ValueError(f"Paper output kind differs for {name}.")
        try:
            inspect.signature(call.action).bind(*call.args, **call.kwargs)
        except (ValueError, TypeError) as error:
            raise ValueError(f"Incompatible paper renderer for {name}.") from error
    return current


# The ordinary worker publishes one verified run. The standalone command
# also accepts multiple snapshots and keeps explanatory pages for missing data.
_NO_F2_PAIR = "No numeric simulation and benchmark pair for the same eligible bacterium and drug."


def _paper_number(value: object) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        number = float(value)
    except (OverflowError, TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _paper_comparisons(text: str) -> list[dict]:
    lines = list(csv.reader(io.StringIO(text, newline=""), strict=True))
    header = lines[0] if lines else []
    if (not {"Bacteria", "Class", "sim", "target"} <= set(header) or len(set(header)) != len(header)
            or any(len(line) != len(header) for line in lines)):
        raise ValueError("Unexpected Figure 2 comparison columns")
    return [dict(zip(header, line)) for line in lines[1:]]


def _pair_values(row: dict) -> tuple:
    return row["Bacteria"], row["Class"], _paper_number(row["sim"]), _paper_number(row["target"])


def _single_resistance_page(
    call: _PaperCall, row: dict, parsed: list[dict], output: Path, reference: tuple[str, str],
) -> tuple[str | None, list[str]]:
    """Retain the same-run comparisons and numeric pair requirements of each panel."""
    meta = parsed[0]["meta"]
    named = (meta.get("summary_reference_set"), meta.get("reference_manifest_sha256"))
    if meta.get("target_year") != "2025" or named != reference:
        return "Figure 2 requires a 2025 snapshot with the verified resistance reference.", []
    same_run = None
    if call.action is make_figure_2_paper_parts:
        table = parsed[0].get("resistance_benchmarks")
        required = {"Bacteria", "Class", "Drug", "Inf sim (%)", "Inf target (%)", "Inf days", "Flags"}
        if table is None or table.empty or not required.issubset(table.columns):
            return "The snapshot lacks the resistance benchmark rows or fields needed for Figure 2.", []
        summary = _f2_class_comparisons(parsed, _f2_default_summary_mode())
        if summary.empty:
            return _NO_F2_PAIR, []
        same_run = {_pair_values(item) for item in _paper_comparisons(summary.to_csv(index=False))}
    call.draw()
    base = output / row["stem"]
    if not any(base.with_suffix(suffix).is_file() for suffix in (".png", ".svg")):
        return None, []
    path = base.with_name(base.name + "_comparisons.csv")
    if not path.is_file() or path.resolve() != path.absolute():
        raise ValueError("A Figure 2 chart has no regular comparison CSV")
    rows = _paper_comparisons(path.read_text(encoding="utf-8-sig"))
    if same_run is not None:
        values = (_pair_values(item) for item in rows)
        if any(value not in same_run for value in values if value[2:] != (None, None)):
            raise ValueError("Figure 2 comparison CSV differs from the same-run calculation")
    paired = sum(None not in _pair_values(item) and _paper_number(item.get("n_runs", 1)) == 1 for item in rows)
    if not paired:
        # A reviewed part may contain only valid simulation bars.
        if same_run is not None and any("reference_basis" in item and _paper_number(item["sim"]) is not None
                                        for item in rows):
            return None, [f"Simulation only ({len(rows)})"]
        if same_run is not None and any("reference_basis" in item and _paper_number(item["target"]) is not None
                                        for item in rows):
            return None, [f"Reference estimates only ({len(rows)})"]
        return _NO_F2_PAIR, []
    return None, [f"Matched classes ({paired})", f"Classes without a numeric pair ({len(rows) - paired})"]


def _single_page_eligibility(
    name: str, parsed: list[dict], agg: dict, report: Path,
) -> tuple[str | None, list[str]]:
    if name == "make_supplementary_table_s2_resistance_benchmarks":
        rows, _problems, missing = _st2_rows_from_runs(parsed)
        if missing or _st2_summarise_rows(rows).empty:
            return "No usable resistance benchmark report rows.", []
    elif name == "make_supplementary_figure_s2_microbiome_resistance_reservoir":
        panel, _problems = _sf2_panel_a_rows_from_runs(parsed)
        carriers, classes, _problems = _sf2_class_rows_from_runs(parsed)
        panels = []
        if panel:
            panels.append("microbiome by bacterium")
        if carriers:
            panels.append("microbiome by drug class")
        if classes:
            panels.append("microbiome compared with active infection")
        observations = [r.get("carriage_review", {}).get("markers") for r in parsed]
        if any(carriage.rates(observations, marker) for marker in carriage.MARKERS):
            panels.append("resistant carriage in the population")
        return (None, panels) if panels else (_SF2_REQUIRED_MESSAGE, [])
    elif name == _F16_ID:
        if not pathway_figures.cohorts(agg, parsed):
            return _F16_MESSAGE, []
    elif name == "make_figure_13_active_infection_incidence":
        if pathway_figures.cohorts(agg, parsed):
            return None, []
        frame = agg.get("bacteria_infections")
        if frame is None or frame.empty:
            return "The infection comparison section is absent.", []
    elif name == "make_figure_20_serious_r_by_hospital_community":
        frame, _values = _figure_20_parse_calibration_summary(report)
        if frame.empty:
            return "No hospital or community comparison rows in this report.", []
        summary, _notes = _figure_20_summarise_rows(frame)
        if summary.empty:
            return "No usable hospital or community comparison data in this report.", []
        panels = [context for context in ("hospital", "community") if summary[f"{context}_median"].notna().any()]
        return (None, panels) if panels else ("Neither context has a usable comparison.", [])
    elif name == "make_figure_14_infection_deaths_by_region_age":
        # The adapter checks native, CSV and companion identities before this call.
        if "scoped_death_schema" not in parsed[0].get("meta", {}):
            return "This report has no verified regional and age death partitions.", []
        counts, _problems = _figure_14_run_counts(parsed)
        panels = [panel for panel, _section, _labels in _F14_PANELS]
        if counts.empty or set(counts["panel"]) != set(panels):
            return "The report lacks both complete scoped-death partitions required by the renderer.", []
        return None, panels
    return None, []


def render_paper_report(
    name: str, aggregate: dict, parsed: list[dict], full: Path, report: Path, output: Path,
    reference: tuple[str, str],
) -> tuple[str | None, list[str]]:
    """Draw one declared page in worker scratch. Return an unavailable reason and panel labels."""
    expected = _PAPER_CATALOG["reference"]
    if reference != (expected["id"], expected["manifest_sha256"]):
        raise ValueError("The verified reference differs from the selected paper reports.")
    if name not in _REPORTS or len(parsed) != 1:
        raise ValueError("Choose one declared paper report and one verified run.")
    scale = None
    if name == "make_figure_8_antibiotic_use_by_context":
        declared = parsed[0].get("meta", {}).get("scale_factor")
        if isinstance(declared, str) and re.fullmatch(r"[0-9]{1,3}(?:,[0-9]{3})+(?:\.[0-9]+)?", declared):
            declared = declared.replace(",", "")
        scale = _paper_number(declared)
        if scale is None or scale <= 0:
            return "The report does not state a usable population scale for this chart.", []

    call = _paper_calls([report], parsed, aggregate, output, [(full, scale)], worker=True)[name]
    if call.action in (make_figure_2_paper_parts, make_figure_2a_hospital_resistance_fit,
                       make_figure_2b_community_resistance_fit):
        return _single_resistance_page(call, _REPORTS[name], parsed, output, reference)

    reason, panels = _single_page_eligibility(name, parsed, aggregate, report)
    if not reason:
        reason = call.draw()
    return reason, panels


def _render_report(
    paths: list[Path], runs: list[dict], agg: dict, out: Path,
    csv_runs_with_scale: list[tuple[Path, float | None]],
    *, include_exposure: bool = False,
) -> list[str]:
    """Render each listed item on its own, then the index. Return the errors.

    A renderer explains missing data on its own page. An exception is an error
    instead. Discard that item's files, record the error and try the others.
    """
    csv_paths = [csv for csv, _scale in csv_runs_with_scale]
    print(
        f"  Found {len(csv_paths)} matching simulation CSV(s) for {len(paths)} snapshot(s). "
        "Figures that need daily observations are limited to those runs."
    )

    renderers = _paper_calls(paths, runs, agg, out, csv_runs_with_scale)
    if include_exposure:
        renderers["exposure"] = _PaperCall(make_exposure_diagnostic, csv_paths, out, agg=agg)

    def saved_files() -> set[Path]:
        return {path for path in out.rglob("*") if path.is_file()}

    _prepare_output_dirs(out)
    make_calibration_target_range_registry(agg, out)
    errors: list[str] = []
    for items in _paper_sections(include_exposure).values():
        for key, (page, label) in items.items():
            earlier = saved_files()
            allowed = {out / f"{page}{suffix}" for suffix in _output_suffixes(page)}
            try:
                if key == "exposure":
                    renderers["exposure"].draw()
                else:
                    name = _REPORT_KEYS[key]
                    renderers[name].draw(standalone_label=_REPORTS[name]["label"])
                unexpected = saved_files() - earlier - allowed
                if unexpected:
                    names = ", ".join(sorted(path.name for path in unexpected))
                    raise ValueError(f"Unexpected output file: {names}")
            except Exception as error:
                if not isinstance(error, (OSError, ValueError)):
                    traceback.print_exc()
                plt.close("all")
                for path in saved_files() - earlier:
                    path.unlink()
                if isinstance(error, MemoryError):
                    message = "Not enough memory to render this page. Free memory and retry the report."
                else:
                    message = f"{type(error).__name__}: {error}"
                errors.append(f"{label}: {message}")
                body = _html_head(label, status="error") + _back_link()
                body += f"<h1>{label}</h1>\n<p class='note'>{escape(message)}</p>\n</body></html>"
                _save(out / f"{page}.html", body)
    make_index(agg, out)
    return errors


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (OSError, ValueError) as error:
        sys.exit(f"Paper tables: {error}")
