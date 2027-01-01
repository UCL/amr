"""
parse_calibration.py

Parse one or more calibration_summary_*.txt files from the Rust AMR simulation
and return structured pandas DataFrames for each section.

Also provides an aggregation function for combining multiple accepted
calibration runs into median (5th–95th percentile) estimates.

Usage
-----
Single run:
    from amr_simulation_output_analysis.parse_calibration import parse_file
    data = parse_file("output_graphs/calibration_summary_958282.txt")

Multiple runs:
    from amr_simulation_output_analysis.parse_calibration import parse_files, aggregate
    runs = parse_files(["output_graphs/calibration_summary_958282.txt", ...])
    agg  = aggregate(runs)   # numeric cells become "median (p5–p95)" strings
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import NamedTuple, Union

import numpy as np
import pandas as pd

if __package__:
    from . import antibiotic_use, carriage, episode_pathways, hospital_use
else:
    import antibiotic_use, carriage, episode_pathways, hospital_use

# ---------------------------------------------------------------------------
# Encoding correction
# ---------------------------------------------------------------------------

# These substitutions handle any residual encoding artefacts.
# Most characters are read correctly by decode('utf-8'); the entries below
# cover double-encoding edge cases (Windows-1252 bytes written into a UTF-8
# stream) and ASCII control characters.
_ENC_MAP: list[tuple[bytes, str]] = [
    # Pattern                  Replacement   Origin
    (b"\xe2\x80\x94",          "\u2014"),   # â€" → em-dash
    (b"\xe2\x80\x99",          "\u2019"),   # â€™ → right single quote
    (b"\xe2\x80\x98",          "\u2018"),   # â€˜ → left single quote
    (b"\xe2\x80\xa2",          "\u2022"),   # â€¢ → bullet
    (b"\xc3\x97",              "\u00d7"),   # Ã× → ×
    (b"\xc2\xb1",              "\u00b1"),   # Â± → ±
    (b"\x08",                  ""),         # backspace control character
]


def _fix(raw: bytes) -> str:
    """Decode bytes as UTF-8 (falling back to latin-1) and fix known artefacts."""
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        text = raw.decode("latin-1")
    # Apply byte-pattern substitutions on the raw bytes first where possible,
    # then do any string-level fixes.
    for pattern, replacement in _ENC_MAP:
        if isinstance(pattern, bytes):
            raw = raw.replace(pattern, replacement.encode("utf-8"))
        else:
            text = text.replace(pattern, replacement)
    # Re-decode after byte-level fixes
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        text = raw.decode("latin-1")
    return text


def _read(path: Union[str, Path]) -> list[str]:
    raw = Path(path).read_bytes()
    return _fix(raw).splitlines()


# The summary producer supplies the actual review. Paper pages only format
# these data and never import the scorer or read its comparison run.
PAPER_REVIEW_HEADER = "Paper 1 calibration review (5B-v2)"
PAPER_TABLES_PREFIX = "Paper 1 review tables (5B-v2): "
_OLD_PAPER_TABLES_PREFIX = "Paper 1 review tables (5B-v1): "


# Failure text travels in the readable summary and in the saved Figure 1 tables.
# Keep the permitted reasons here so older snapshots can be read without
# copying arbitrary exception messages into a new report.
COMPARISON_ERRORS = {
    "missing": "Comparison unavailable. Restore the missing paper_calibration_reference.json from this revision.",
    "unreadable": "Comparison unavailable. Check read access to paper_calibration_reference.json.",
    "invalid": "Comparison unavailable. Check the comparison data and score definition.",
}
REVIEW_ERRORS = {
    "missing": "A file required for the review is missing.",
    "unreadable": "A file required for the review could not be read.",
    "invalid": "The snapshot or its reference data are incomplete or invalid.",
}
INVALID_CONTACTS = "Check the diagnostic counts before using this run."


class ReviewTable(NamedTuple):
    title: str
    headers: tuple
    rows: list
    note: str = ""
    fold: bool = False


def review_record(meta, tables, method):
    """Keep structured values in the snapshot alongside the readable text."""
    data = {
        "run": meta["run_id"],
        "source": meta.get("scoped_death_full_sha256"),
        "method": method,
        "tables": [t._asdict() for t in tables],
    }
    return PAPER_TABLES_PREFIX + json.dumps(data, allow_nan=False, separators=(",", ":"))


def _read_review(meta, lines):
    # A saved review carries its own method. Only fresh calculations use 70/30.
    records = [s[len(prefix):] for s in lines for prefix in (PAPER_TABLES_PREFIX, _OLD_PAPER_TABLES_PREFIX)
               if s.startswith(prefix)]
    if not records:
        return None
    if len(records) != 1:
        raise ValueError("Duplicate Paper 1 review tables")
    data = json.loads(records[0])
    if (not isinstance(data, dict) or data.get("run") != meta["run_id"]
            or data.get("source") != meta.get("scoped_death_full_sha256")
            or not isinstance(data.get("method"), str)
            or not isinstance(data.get("tables"), list) or not data["tables"]):
        raise ValueError("Invalid or mismatched Paper 1 review")
    tables = []
    for group in data["tables"]:
        if not isinstance(group, dict) or set(group) != set(ReviewTable._fields):
            raise ValueError("Invalid Paper 1 review table")
        table = ReviewTable(**group)
        if (not isinstance(table.title, str) or not isinstance(table.note, str)
                or not isinstance(table.fold, bool) or not isinstance(table.headers, list)
                or not table.headers or not all(isinstance(x, str) for x in table.headers)
                or not isinstance(table.rows, list)
                or any(not isinstance(row, list) or len(row) != len(table.headers)
                       or not all(isinstance(x, (str, int, float)) for x in row)
                       for row in table.rows)):
            raise ValueError("Invalid Paper 1 review table values")
        if table.note.startswith("Comparison unavailable.") and table.note not in COMPARISON_ERRORS.values():
            table = table._replace(note="Comparison unavailable. Check the original run diagnostics.")
        if table.title == "Incomplete Paper 1 review" and table.headers == ["Reason"]:
            for row in table.rows:
                if row[0] not in REVIEW_ERRORS.values():
                    row[0] = "The saved review could not be completed."
        if table.headers == ["Status", "Screen", "Finding"]:
            for row in table.rows:
                if row[:2] == ["Invalid", "Diagnostic contacts"]:
                    row[2] = INVALID_CONTACTS
        tables.append(table)
    return tables, data["method"]


# ---------------------------------------------------------------------------
# Section splitting
# ---------------------------------------------------------------------------

# Ordered longest-first to prevent shorter prefixes shadowing longer ones.
_SECTION_PATTERNS: list[tuple[str, str]] = [
    (PAPER_REVIEW_HEADER, "paper_review"),
    ("Paper 1 calibration review (5B-v1)", "paper_review"),
    ("Deaths among people actively infected, by bacterium and home region", "deaths_among_infected_by_bacterium_region"),
    ("Bacteria Burden Benchmarks — Infections",   "bacteria_infections"),
    ("Bacteria Burden Benchmarks — Mortality",    "bacteria_mortality"),
    ("Serious Resistance Locus",                 "serious_resistance_locus"),
    ("Resistance Incidence Locus",                "resistance_incidence_locus"),
    # Bullet lists after the mortality and incidence tables, not table rows.
    ("Resistance Locus",                          "resistance_locus_summary"),
    ("Overall Resistance Fit",                    "overall_resistance_fit"),
    ("Regional Resistance Summary",               "regional_resistance"),
    ("Overall Infection Incidence by Region",      "infection_incidence_by_region"),
    ("Per-Bacteria Mean",                         "resistance_per_bacteria"),
    ("Per-Drug Mean",                             "resistance_per_drug"),
    ("Resistance Benchmark Provenance",           "resistance_provenance"),  # archived snapshots
    ("Resistance Benchmarks",                     "resistance_benchmarks"),
    ("Headline Metrics",                          "headline_metrics"),
    ("Testing Summary",                           "testing_summary"),
    ("Syndrome Incidence Breakdown",              "syndrome_incidence"),
    ("Infection Death Counts by Age Group",       "infection_deaths_by_age"),
    ("Infection Death Counts by Region",          "infection_deaths_by_region"),
    ("Infection Death Rates by Age Group and Region", "age_region_death_rates"),
    ("Infection Incidence Fit Summary",           "fit_infection_incidence"),
    ("Microbiome Carriage Fit Summary",           "fit_carriage"),
    ("Infection Deaths Fit Summary",              "fit_infection_deaths"),
    ("Calibration Score",                         "calibration_score"),
    ("Acceptance Gates",                          "acceptance_gates"),
    ("Block Scores",                              "block_scores"),
    ("Largest Contributors",                      "largest_contributors"),
    ("Drug Class Share (",                        "drug_class_share_window"),  # archived snapshots
    ("Drug Class Shares 2022-2025",             "drug_class_share"),
    (hospital_use.TITLE,                        "hospital_use"),
    (carriage.TITLE,                            "carriage_review"),
    (antibiotic_use.TITLE,                        "antibiotic_use"),
    ("Drug Class Share History",                  "drug_class_share"),
    ("Overall Infection Resistance",              "overall_resistance_header"),
    ("Microbiome Resistance",                     "microbiome_resistance"),
    (episode_pathways.TITLE,                      "pathway_overview"),
    (episode_pathways.COUNTS,                     "pathway_counts"),
    (episode_pathways.LEGACY_COUNTS,              "pathway_counts"),
    ("Footnotes",                                 "footnotes"),
]


def _split_sections(lines: list[str]) -> dict[str, list[str]]:
    result: dict[str, list[str]] = {"_header": []}
    current = "_header"
    for line in lines:
        s = line.strip()
        matched = None
        for prefix, key in _SECTION_PATTERNS:
            if s.startswith(prefix):
                matched = key
                break
        if matched:
            result.setdefault(matched, [])
            current = matched
        result.setdefault(current, []).append(line)
    return result


# ---------------------------------------------------------------------------
# Generic table parser
# ---------------------------------------------------------------------------

def _split_row(line: str) -> list[str]:
    """Split a compact row whose nonempty cells have whitespace delimiters."""
    return re.split(r"\s{2,}", line.strip())


def _right_aligned_boundaries(header: str, rows: list[str]) -> list[int] | None:
    """Find columns whose cells all end directly below the end of their label.

    pandas writes these tables with one space between columns. A cell that fills
    its column therefore has no two-space gap beside it.
    """
    lines = [header, *rows]
    if any(len(row.rstrip()) > len(header.rstrip()) for row in rows):
        return None

    edges: list[int] = []
    for word in re.finditer(r"\S+", header):
        end = word.end()
        # Every line is blank just after a column. A wider gap on at least one
        # line distinguishes a column end from a space inside a label.
        if not all(not line[end:end + 1].strip() for line in lines):
            continue
        # In a single-row locus table both the header and the longest marker
        # can fill their columns. The two known labels settle that exact gap.
        locus_gap = header[:end].strip() == "Bacteria" and header[end:].startswith(" Marker drug(s)")
        if locus_gap or any(
            line[end - 1:end].strip() and not line[end:end + 2].strip()
            for line in lines
        ):
            edges.append(end)

    starts = [0, *edges[:-1]]
    for line in lines:
        for start, end in zip(starts, edges):
            cell = line[start:end]
            if cell.strip() and (
                not line[end - 1:end].strip() or len(_split_row(cell)) != 1
            ):
                return None
    return starts


def _fixed_width_boundaries(header: str, rows: list[str]) -> list[int] | None:
    """Find unambiguous fixed-width separators without dropping blank cells."""
    labels = list(re.finditer(r"\S.*?(?=\s{2,}|$)", header))
    if len(labels) < 2 or not rows:
        return None

    right_aligned_starts = _right_aligned_boundaries(header, rows)
    if right_aligned_starts is not None:
        return right_aligned_starts

    occupied = bytearray(len(header))
    for row in rows:
        for value in re.finditer(r"\S+", row):
            start, end = value.span()
            end = min(end, len(header))
            if start < end:
                occupied[start:end] = b"\x01" * (end - start)

    boundaries = [0]
    for left, right in zip(labels, labels[1:]):
        gap = occupied[left.end():right.start()]
        separators = list(re.finditer(b"\x00{2,}", gap))
        if len(separators) != 1:
            return None
        boundaries.append(left.end() + separators[0].start())

    if any(
        len(_split_row(row)) == len(labels) and len(row) < boundaries[-1]
        for row in rows
    ):
        return None

    ends = [*boundaries[1:], None]
    for label, start, end in zip(labels, boundaries, ends):
        left_aligned = right_aligned = True
        header_end = label.start() + len(label.group().rstrip())
        for row in rows:
            cell = row[start:end]
            if not cell.strip():
                continue
            left_aligned &= start + len(cell) - len(cell.lstrip()) == label.start()
            right_aligned &= start + len(cell.rstrip()) == header_end
            if not left_aligned and not right_aligned:
                return None
    return boundaries


def _table_from_section(
    section_lines: list[str], *, require_complete_rows: bool = False,
) -> pd.DataFrame:
    """
    Find the column-header row (first non-empty line after the section title
    that contains at least one 2+-space gap), then parse all following data rows.
    """
    header_idx = None
    for idx, line in enumerate(section_lines[1:], start=1):
        s = line.strip()
        if not s:
            continue
        # Must contain a 2+-space gap AND produce multiple columns when split;
        # this skips multi-line section-title continuation lines that happen to
        # start with indentation (e.g. the "Overall Resistance Fit" preamble).
        if "  " in line and len(_split_row(line)) > 1:
            header_idx = idx
            break
    if header_idx is None:
        return pd.DataFrame()

    header = section_lines[header_idx]
    headers = _split_row(header)
    data_lines: list[str] = []
    for line in section_lines[header_idx + 1:]:
        s = line.strip()
        if not s:
            continue
        if s.startswith("Note:") or s.startswith("Observation") or s.startswith("*"):
            continue
        if re.fullmatch(r"[-=]{3,}", s):
            continue
        data_lines.append(line)

    boundaries = _fixed_width_boundaries(header, data_lines)
    if boundaries is not None:
        # Cut the header at the same positions as the rows. A label that fills
        # its column also has only one space before it.
        ends = [*boundaries[1:], None]
        cells = [
            [line[start:end].strip() for start, end in zip(boundaries, ends)]
            for line in [header, *data_lines]
        ]
        return pd.DataFrame(cells[1:], columns=cells[0])

    rows: list[list[str]] = []
    for line in data_lines:
        parts = _split_row(line)
        if not any(parts):
            continue
        if require_complete_rows and len(parts) != len(headers):
            raise ValueError(
                "Cannot determine calibration table column boundaries: "
                f"expected {len(headers)} cells, found {len(parts)} in {line.strip()!r}"
            )
        while len(parts) < len(headers):
            parts.append("")
        rows.append(parts[:len(headers)])

    return pd.DataFrame(rows, columns=headers) if rows else pd.DataFrame(columns=headers)


def _coerce_numeric(df: pd.DataFrame, skip: list[str]) -> pd.DataFrame:
    """
    Attempt to convert each non-skip column to float.
    Null sentinels ("---", "-", "—", "") become NaN.
    Non-numeric strings are kept as strings (not silently dropped).
    """
    skip_set = set(skip)
    df = df.copy()
    for col in df.columns:
        if col in skip_set:
            continue

        def _convert(v: object) -> object:
            if isinstance(v, float):
                return v
            s = str(v).strip()
            if s in ("---", "-", "", "—", "N/A"):
                return np.nan
            try:
                return float(s.replace(",", ""))
            except ValueError:
                return v  # keep as string

        df[col] = df[col].apply(_convert)
    return df


# ---------------------------------------------------------------------------
# Resistance benchmarks — wide table with 17 columns
# ---------------------------------------------------------------------------

_BENCH_COLS = [
    "Bacteria", "Drug", "Class",
    "Inf sim (%)", "Inf target (%)",
    "Avg sim (%)", "Avg target (%)",
    "Micro sim (%)",
    "Comm (%)", "HGT (%)", "Micro (%)", "De novo (%)",
    "Asympt HGT", "Inf days", "Res days", "Carrier days", "Flags",
]


def _parse_resistance_benchmarks(section_lines: list[str]) -> pd.DataFrame:
    dynamic = _table_from_section(section_lines, require_complete_rows=True)
    if not dynamic.empty:
        return dynamic

    rows: list[list[str]] = []
    for line in section_lines[1:]:
        s = line.strip()
        if not s:
            continue
        if s.startswith("Bacteria") or s.startswith("Note:") or s.startswith("Observation"):
            continue
        parts = _split_row(s)
        if len(parts) < 3:
            continue
        while len(parts) < len(_BENCH_COLS):
            parts.append("")
        rows.append(parts[:len(_BENCH_COLS)])
    if not rows:
        return pd.DataFrame(columns=_BENCH_COLS)
    return pd.DataFrame(rows, columns=_BENCH_COLS)


# ---------------------------------------------------------------------------
# Bullet-list parsers (fit summaries, calibration score)
# ---------------------------------------------------------------------------

def _parse_bullets(section_lines: list[str]) -> list[str]:
    return [
        line.strip()[2:]
        for line in section_lines[1:]
        if line.strip().startswith("- ")
    ]


def _parse_cal_score(section_lines: list[str]) -> dict[str, str]:
    result: dict[str, str] = {}
    in_failed = False
    failed_gates: list[str] = []
    for line in section_lines[1:]:
        s = line.strip()
        if s.startswith("- Failed gates:"):
            in_failed = True
            continue
        if in_failed:
            if s.startswith("-"):
                failed_gates.append(s[1:].strip())
            elif s.startswith("  "):
                failed_gates.append(s.strip())
            else:
                in_failed = False
        if s.startswith("- ") and ":" in s and not in_failed:
            kv = s[2:].split(":", 1)
            result[kv[0].strip()] = kv[1].strip()
    if failed_gates:
        result["Failed gates"] = "; ".join(failed_gates)
    return result


_ARCHIVED_GATE_ROW = re.compile(r"(\S.*?)\s+(yes|no)(?:\s+(.*))?")


def _parse_archived_gates(section_lines: list[str]) -> pd.DataFrame:
    """Read gate tables whose Gate and Passed headings are one space apart."""
    rows: list[list[str]] = []
    for line in section_lines[1:]:
        s = line.strip()
        if not s or s.split() == ["Gate", "Passed", "Detail"]:
            continue
        match = _ARCHIVED_GATE_ROW.fullmatch(s)
        if match is None:
            raise ValueError(f"Cannot read acceptance gate row: {s!r}")
        rows.append([match[1], match[2], match[3] or ""])
    return pd.DataFrame(rows, columns=["Gate", "Passed", "Detail"])


# ---------------------------------------------------------------------------
# Main parse_file
# ---------------------------------------------------------------------------

def parse_file(path: Union[str, Path]) -> dict:
    """
    Parse a calibration_summary_*.txt file into structured DataFrames.

    Returns a dict with keys:
        meta, headline_metrics, testing_summary,
        bacteria_infections, bacteria_mortality, resistance_incidence_locus,
        syndrome_incidence, age_region_death_rates, fit_stats,
        calibration_score, block_scores,
        largest_contributors, drug_class_share, drug_class_share_window,
        overall_resistance_fit,
        resistance_per_bacteria, resistance_per_drug,
        microbiome_resistance (float), resistance_benchmarks
    """
    run_id = re.sub(r"^calibration_summary_", "", Path(path).stem)
    lines = _read(path)
    sec = _split_sections(lines)

    # --- meta ----------------------------------------------------------------
    meta: dict[str, str] = {"run_id": run_id, "source_file": str(path)}
    for line in sec.get("_header", []):
        s = line.strip()
        for raw_key, label in [
            ("Summary reference set:",     "summary_reference_set"),
            ("V3 summary reference set:",  "summary_reference_set"),
            ("Reference manifest SHA-256:", "reference_manifest_sha256"),
            ("Target year:",                "target_year"),
            ("Calibration window duration:", "window_duration"),
            ("Mean simulated population",   "mean_pop"),
            ("Final simulated population",  "final_pop"),
            ("Population scale factor",     "scale_factor"),
            ("Scoped infection-death schema:", "scoped_death_schema"),
            ("Scoped infection-death source commit:", "scoped_death_source_commit"),
            ("Scoped infection-death executable SHA-256:", "scoped_death_binary_sha256"),
            ("Scoped infection-death Full CSV SHA-256:", "scoped_death_full_sha256"),
            ("Scoped infection-death sidecar SHA-256:", "scoped_death_sidecar_sha256"),
            ("Scoped infection-death artifact identity:", "scoped_death_artifact_id"),
            ("Scoped infection-death numeric run ID:", "scoped_death_numeric_run_id"),
            ("Scoped infection-death observation window:", "scoped_death_observation_window"),
        ]:
            if s.startswith(raw_key):
                if label in meta and (
                    label in {"target_year", "summary_reference_set", "reference_manifest_sha256"}
                    or label.startswith("scoped_death_")
                ):
                    name = "summary reference set" if label == "summary_reference_set" else raw_key
                    raise ValueError(f"Duplicate {name} header in {path}")
                meta[label] = s.split(":", 1)[1].strip()

    # --- generic table sections ----------------------------------------------
    _id_cols: dict[str, list[str]] = {
        "deaths_among_infected_by_bacterium_region": ["Bacterium"],
        "headline_metrics":           ["Metric"],
        "testing_summary":            ["Metric", "Window"],
        "bacteria_infections":        ["Bacteria"],
        "bacteria_mortality":         ["Bacteria"],
        "resistance_incidence_locus": ["Bacteria"],
        "serious_resistance_locus":   ["Bacteria"],
        "syndrome_incidence":         ["Syndrome"],
        "infection_deaths_by_age":    ["Age Group"],
        "infection_deaths_by_region": ["Region"],
        "age_region_death_rates":      ["Age Group"],
        "block_scores":               ["Block"],
        "largest_contributors":       ["Block"],
        "drug_class_share":           ["Class"],
        "overall_resistance_fit":     ["Component"],
        "acceptance_gates":           ["Gate"],
        "regional_resistance":        ["Region"],
        "infection_incidence_by_region": ["Region"],
        "resistance_per_bacteria":    ["Bacteria"],
        "resistance_per_drug":        ["Drug"],
        # Archived snapshots also tabulate the whole calibration window.
        # Current snapshots use the full 2022–2025 window.
        "drug_class_share_window":    ["Class"],
    }

    parsed: dict = {"meta": meta}
    review = _read_review(meta, sec.get("paper_review", []))
    if review is not None:
        parsed["paper_review"] = review
    for line in lines:
        if line.startswith("Person-days with acquisition:"):
            amount = line.partition(":")[2].strip().replace(",", "")
            if amount.isdecimal():
                parsed["acquisition_days"] = int(amount)
        if line.startswith("Stage 5B diagnostic check: "):
            diagnostic = line.partition(": ")[2].strip()
            parsed["diagnostic_check"] = ("Invalid | " + INVALID_CONTACTS
                                          if diagnostic.startswith("Invalid | ") else diagnostic)
    if "hospital_use" in sec:
        parsed["hospital_use"] = hospital_use.parse(sec["hospital_use"][1:])
    if "carriage_review" in sec:
        parsed["carriage_review"] = carriage.parse(sec["carriage_review"][1:])
    if "antibiotic_use" in sec:
        parsed["antibiotic_use"] = antibiotic_use.parse_counts(sec["antibiotic_use"][1:])
    if "pathway_counts" in sec:
        parsed["episode_pathways"] = episode_pathways.parse_counts(sec["pathway_counts"])
    for section_key, id_cols in _id_cols.items():
        df = _table_from_section(sec.get(section_key, []))
        if not df.empty:
            df = _coerce_numeric(df, skip=id_cols)
        parsed[section_key] = df
    if "Gate Passed" in parsed["acceptance_gates"].columns:
        parsed["acceptance_gates"] = _parse_archived_gates(sec["acceptance_gates"])

    # --- resistance benchmarks (wide table) ----------------------------------
    bench = _parse_resistance_benchmarks(sec.get("resistance_benchmarks", []))
    bench = _coerce_numeric(bench, skip=["Bacteria", "Drug", "Class", "Flags"])
    parsed["resistance_benchmarks"] = bench

    # --- fit stats (bullet lists) --------------------------------------------
    parsed["fit_stats"] = {
        "infection_incidence": _parse_bullets(sec.get("fit_infection_incidence", [])),
        "carriage":            _parse_bullets(sec.get("fit_carriage", [])),
        "infection_deaths":    _parse_bullets(sec.get("fit_infection_deaths", [])),
    }

    # --- calibration score ---------------------------------------------------
    parsed["calibration_score"] = _parse_cal_score(sec.get("calibration_score", []))

    # --- microbiome resistance (scalar) --------------------------------------
    micro_val: float = np.nan
    for line in sec.get("microbiome_resistance", []):
        m = re.search(r"(\d+\.\d+)", line)
        if m:
            micro_val = float(m.group(1))
            break
    parsed["microbiome_resistance"] = micro_val

    _validate_scoped_death_sections(parsed)

    return parsed


def validate_scoped_death_identity(meta: dict) -> None:
    """Check the evidence named in either supported death report format."""
    schema = meta.get("scoped_death_schema")
    native = schema in {"V3 Full schema 17", "V3 Full schema 18"}
    if not native and schema != "amr.v3-scoped-infection-deaths.v1":
        raise ValueError(f"Unsupported scoped infection-death schema: {schema}")
    bindings = {
        "scoped_death_source_commit": r"[0-9a-f]{40}",
        "scoped_death_binary_sha256": r"[0-9a-f]{64}",
    }
    if native:
        bindings["scoped_death_full_sha256"] = r"[0-9a-f]{64}"
    if not native or "scoped_death_sidecar_sha256" in meta:
        bindings["scoped_death_sidecar_sha256"] = r"[0-9a-f]{64}"
    for key, pattern in bindings.items():
        if re.fullmatch(pattern, str(meta.get(key, ""))) is None:
            raise ValueError(f"Scoped infection-death metadata field {key} is invalid")
    if meta.get("scoped_death_artifact_id") != meta.get("run_id"):
        raise ValueError("Scoped infection-death artifact identity does not match report identity")
    numeric_run_id = str(meta.get("scoped_death_numeric_run_id", ""))
    if re.fullmatch(r"[1-9][0-9]{0,6}", numeric_run_id) is None or int(numeric_run_id) > 1_000_000:
        raise ValueError("Scoped infection-death numeric run ID is invalid")
    if native:
        artifact = str(meta.get("scoped_death_artifact_id", ""))
        expected = f"{int(numeric_run_id):06d}"
        match = re.fullmatch(expected + r"(?:_repeat_([1-9][0-9]{0,9}))?", artifact)
        if not match or int(match[1] or 0) > 0xFFFF_FFFF:
            raise ValueError("Scoped Full run and artifact identities differ")
    window = str(meta.get("scoped_death_observation_window", "")).rstrip(".")
    if re.fullmatch(r"[0-9]{4}-[0-9]{4}; baseline policy 0", window) is None:
        raise ValueError("Scoped infection-death observation window is invalid")


def _validate_scoped_death_sections(parsed: dict) -> None:
    """Fail closed when a report claims the versioned scoped-death feature."""
    meta = parsed["meta"]
    if "scoped_death_schema" not in meta:
        return
    validate_scoped_death_identity(meta)

    count_column = "Simulated deaths (window)"
    annual_column = "Annual deaths (scaled)"
    expected = (
        ("infection_deaths_by_age", "Age Group", ["0-5", "6-14", "15-49", "50-79", "80+", "Total"]),
        ("infection_deaths_by_region", "Region", ["North America", "South America", "Africa", "Asia", "Europe", "Oceania", "Total"]),
    )
    totals = []
    for section, key, labels in expected:
        table = parsed.get(section, pd.DataFrame())
        if table.empty or list(table.columns) != [key, count_column, annual_column]:
            raise ValueError(f"Scoped infection-death section {section} is incomplete")
        if table[key].tolist() != labels:
            raise ValueError(f"Scoped infection-death section {section} has incomplete axes")
        if table[[count_column, annual_column]].isna().any().any():
            raise ValueError(f"Scoped infection-death section {section} contains missing counts")
        if (table[[count_column, annual_column]] < 0).any().any():
            raise ValueError(f"Scoped infection-death section {section} contains negative counts")
        if not table[count_column].eq(np.floor(table[count_column])).all():
            raise ValueError(f"Scoped infection-death section {section} raw counts are not integers")
        groups = table.iloc[:-1]
        total = table.iloc[-1]
        if groups[count_column].sum() != total[count_column]:
            raise ValueError(f"Scoped infection-death section {section} raw counts do not sum")
        if abs(groups[annual_column].sum() - total[annual_column]) > (len(groups) + 1) * 0.5:
            raise ValueError(f"Scoped infection-death section {section} annual counts do not sum")
        totals.append((total[count_column], total[annual_column]))
    if totals[0][0] != totals[1][0] or abs(totals[0][1] - totals[1][1]) > 1.0:
        raise ValueError("Scoped regional and age infection-death totals do not reconcile")

    rates = parsed.get("age_region_death_rates", pd.DataFrame())
    rate_columns = ["Age Group", "N. America", "S. America", "Africa", "Asia", "Europe", "Oceania"]
    if rates.empty or list(rates.columns) != rate_columns:
        raise ValueError("Scoped infection-death age-region rate table is incomplete")
    if rates["Age Group"].tolist() != ["0-5yr", "6-14yr", "15-49yr", "50-79yr", "80+yr"]:
        raise ValueError("Scoped infection-death age-region rate axes are incomplete")


def parse_files(paths: list[Union[str, Path]]) -> list[dict]:
    return [parse_file(p) for p in paths]


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------

def _is_numeric(v: object) -> bool:
    return isinstance(v, (int, float)) and not (isinstance(v, float) and np.isnan(v))


def _fmt_val(v: float, mag: float) -> str:
    """Format a single float value with magnitude-appropriate precision."""
    if mag >= 10_000:
        return f"{v:,.0f}"
    if mag >= 1:
        return f"{v:.1f}"
    return f"{v:.2f}"


class RunSummary(NamedTuple):
    """Finite observations of one metric, before display rounding."""

    median: float
    p5: float
    p95: float
    n: int


def _run_summary(values: list) -> RunSummary:
    observed = [float(v) for v in values if _is_numeric(v) and np.isfinite(v)]
    if not observed:
        return RunSummary(np.nan, np.nan, np.nan, 0)
    if len(observed) == 1:
        value = observed[0]
        return RunSummary(value, value, value, 1)
    p5, p95 = np.percentile(observed, [5, 95])
    return RunSummary(float(np.median(observed)), float(p5), float(p95), len(observed))


def _fmt_agg(summary: RunSummary) -> str:
    """Round only the human-readable table cell."""
    if not summary.n:
        return "—"
    mag = abs(summary.median) or 1.0
    median = _fmt_val(summary.median, mag)
    if summary.n == 1:
        return median
    return f"{median} ({_fmt_val(summary.p5, mag)}–{_fmt_val(summary.p95, mag)})"


def _agg_dataframes(
    dfs: list[pd.DataFrame],
    key_cols: list[str],
    passthrough_cols: list[str] | None = None,
    *,
    chart_rows: list[dict] | None = None,
) -> pd.DataFrame:
    """
    Aggregate matching semantic keys across runs in stable first-seen order.

    Rows and columns present in only some runs are retained. Missing observations
    do not contribute numeric values. Keys must be present, nonblank and unique
    within each run. A trailing " *" on Bacteria labels is display annotation,
    not part of the identity; the first display label is retained.

    Numeric columns → "median (p5–p95)" strings.
    Non-numeric columns → first run containing that key and column.
    passthrough_cols: copy that first cell verbatim, including missingness.
    chart_rows: optionally collect the same keyed rows with unrounded run summaries.
    """
    if not key_cols or len(set(key_cols)) != len(key_cols):
        raise ValueError("Aggregation requires nonempty, distinct key columns")

    key_set = set(key_cols)
    passthrough_set = set(passthrough_cols or [])
    value_columns: dict[str, None] = {}
    rows_by_key: dict[tuple, list[dict]] = {}
    for run_number, df in enumerate(dfs, start=1):
        if df is None or df.empty:
            continue
        if not df.columns.is_unique:
            raise ValueError(f"Run {run_number} contains duplicate column names")
        missing_keys = [column for column in key_cols if column not in df.columns]
        if missing_keys:
            raise ValueError(f"Run {run_number} is missing key columns: {missing_keys}")
        if df[key_cols].isna().any().any():
            raise ValueError(f"Run {run_number} contains null key values in {key_cols}")

        for column in df.columns:
            if column not in key_set:
                value_columns.setdefault(column, None)

        seen: set[tuple] = set()
        for row in df.to_dict(orient="records"):
            key_values = []
            for column in key_cols:
                value = row[column]
                if isinstance(value, str):
                    value = value.strip()
                    if column == "Bacteria":
                        value = value.removesuffix(" *").strip()
                    if not value:
                        raise ValueError(
                            f"Run {run_number} contains a blank key in {column!r}"
                        )
                key_values.append(value)
            key = tuple(key_values)
            try:
                duplicate = key in seen
                seen.add(key)
            except TypeError as error:
                raise ValueError(
                    f"Run {run_number} contains an unhashable key: {key!r}"
                ) from error
            if duplicate:
                raise ValueError(
                    f"Run {run_number} contains duplicate keys for {key_cols}: {key!r}"
                )
            rows_by_key.setdefault(key, []).append(row)

    if not rows_by_key:
        return pd.DataFrame()

    records = []
    for matching_rows in rows_by_key.values():
        record = {column: matching_rows[0][column] for column in key_cols}
        chart_cells = {}
        for column in value_columns:
            values = [row[column] for row in matching_rows if column in row]
            first_value = values[0] if values else np.nan
            if column in passthrough_set:
                record[column] = first_value
                continue
            summary = _run_summary(values)
            if chart_rows is not None:
                # Older snapshots use other names for the same fixed point targets.
                is_target = any(term in column.lower() for term in ("target", "observed estimate", "observed data"))
                chart_cells[column] = first_value if is_target else summary
            if summary.n or _is_numeric(first_value):
                record[column] = _fmt_agg(summary)
            else:
                record[column] = "—" if pd.isna(first_value) else str(first_value)
        records.append(record)
        if chart_rows is not None:
            chart_rows.append({**record, **chart_cells})

    return pd.DataFrame(records, columns=[*key_cols, *value_columns])


def aggregate(parsed_list: list[dict]) -> dict:
    """
    Aggregate N parsed run dicts into a single dict.
    Tables match rows by validated identifying columns, independently of order.
    chart_tables retains numeric summaries for the calibration comparison figures.
    """
    if not parsed_list:
        return {}

    _df_key_cols: dict[str, list[str]] = {
        "deaths_among_infected_by_bacterium_region": ["Bacterium"],
        "headline_metrics":           ["Metric"],
        "testing_summary":            ["Metric"],
        "bacteria_infections":        ["Bacteria"],
        "bacteria_mortality":         ["Bacteria"],
        "resistance_incidence_locus": ["Bacteria"],
        "serious_resistance_locus":   ["Bacteria"],
        "syndrome_incidence":         ["Syndrome"],
        "infection_deaths_by_age":    ["Age Group"],
        "infection_deaths_by_region": ["Region"],
        "age_region_death_rates":      ["Age Group"],
        "block_scores":               ["Block"],
        "largest_contributors":       ["Block", "Target"],
        "drug_class_share":           ["Class"],
        "overall_resistance_fit":     ["Component"],
        "acceptance_gates":           ["Gate"],
        "infection_incidence_by_region": ["Region"],
        "resistance_per_bacteria":    ["Bacteria"],
        "resistance_per_drug":        ["Drug"],
        "resistance_benchmarks":      ["Bacteria", "Drug"],
    }

    # Columns that are fixed calibration targets (not simulation outputs);
    # copy verbatim from the first run rather than aggregating.
    _passthrough_cols: dict[str, list[str]] = {
        "headline_metrics":    ["Target", "Unit"],
        "bacteria_infections": ["Infection target (%)", "Carriage target (%)"],
        "bacteria_mortality":  ["Deaths target (millions)"],
        "drug_class_share":    ["Target 2025 (%)", "Target 2000 (%)", "Target 1975 (%)", "Target 1950 (%)"],
        "acceptance_gates":     [],
    }

    agg: dict = {
        "meta":   parsed_list[0]["meta"],
        "n_runs": len(parsed_list),
        "chart_tables": {},
    }

    # Keep exact counts and denominators per run. Percentages cannot be
    # recovered from the already rounded organism comparison table.
    if any("hospital_use" in item for item in parsed_list):
        if not all("hospital_use" in item and "antibiotic_use" in item for item in parsed_list):
            raise ValueError("Cannot combine incomplete and complete hospital utilisation snapshots")
        agg["hospital_use"] = [item["hospital_use"] for item in parsed_list]
    if any("carriage_review" in item for item in parsed_list):
        if not all("carriage_review" in item for item in parsed_list):
            raise ValueError("Cannot combine snapshots with different carriage definitions")
        registers = [item["carriage_review"]["ranges"] for item in parsed_list]
        if any(r != registers[0] for r in registers[1:]):
            raise ValueError("Cannot combine different carriage ranges")
        agg["carriage_ranges"] = registers[0]
    if any("antibiotic_use" in item for item in parsed_list):
        if not all("antibiotic_use" in item for item in parsed_list):
            raise ValueError("Cannot mix annual and 2022–2025 antibiotic reports")
        agg["antibiotic_use"] = [item["antibiotic_use"] for item in parsed_list]
    if any("episode_pathways" in item for item in parsed_list):
        agg["episode_pathways"] = [item.get("episode_pathways") for item in parsed_list]
    for section, key_cols in _df_key_cols.items():
        dfs = [p.get(section, pd.DataFrame()) for p in parsed_list]
        pt = _passthrough_cols.get(section, [])
        chart_rows = [] if section in {
            "headline_metrics", "drug_class_share", "bacteria_mortality", "bacteria_infections",
        } else None
        try:
            agg[section] = _agg_dataframes(dfs, key_cols, pt, chart_rows=chart_rows)
            if chart_rows is not None:
                agg["chart_tables"][section] = pd.DataFrame(chart_rows)
            if section == "acceptance_gates" and not agg[section].empty:
                for index, row in agg[section].iterrows():
                    gate = row["Gate"]
                    matches = [
                        frame.loc[frame["Gate"] == gate]
                        for frame in dfs
                        if isinstance(frame, pd.DataFrame)
                        and not frame.empty
                        and "Gate" in frame
                    ]
                    statuses = [
                        str(match.iloc[0].get("Passed", "")).lower()
                        for match in matches if not match.empty
                    ]
                    missing_runs = len(parsed_list) - len(statuses)
                    agg[section].at[index, "Passed"] = (
                        "yes" if missing_runs == 0 and all(status == "yes" for status in statuses) else "no"
                    )
                    details = [
                        str(match.iloc[0].get("Detail", ""))
                        for match in matches if not match.empty
                    ]
                    if details:
                        agg[section].at[index, "Detail"] = " | ".join(dict.fromkeys(details))
                    if missing_runs:
                        suffix = f"missing in {missing_runs}/{len(parsed_list)} runs"
                        existing = str(agg[section].at[index, "Detail"] or "")
                        agg[section].at[index, "Detail"] = f"{existing} | {suffix}".strip(" |")
        except ValueError as error:
            raise ValueError(f"Cannot aggregate {section}: {error}") from error

    # Microbiome resistance scalar
    vals = [p.get("microbiome_resistance", np.nan) for p in parsed_list]
    agg["microbiome_resistance"] = _fmt_agg(_run_summary(vals))

    # Pass-through fields (use first run)
    agg["fit_stats"]            = parsed_list[0].get("fit_stats", {})
    agg["calibration_score"]    = parsed_list[0].get("calibration_score", {})
    agg["calibration_scores_all"] = [p.get("calibration_score", {}) for p in parsed_list]
    agg["acceptance_gates_all"] = [p.get("acceptance_gates", pd.DataFrame()) for p in parsed_list]

    return agg
