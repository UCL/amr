"""Render a sampled AMR V3 infection journey CSV as a self-contained HTML file.

Run with Python 3.10 or later. No pandas, server or network access is needed.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

META = "schema run_id seed workers simulation_start maximum_days filter_bacterium filter_syndrome window_start window_end eligible sample_size".split()
CASE = ("journey_id person_id bacterium syndrome acquisition_day age_days sex region "
        "hospital_acquired onset_threshold severe_threshold early_propensity").split()
DAY = ("day step state observation_end hospital immunodeficient current_drugs "
       "opening_level level immune_probability drug_reduction symptomatic severe "
       "sepsis blood blood_known controlled residual contact ever_contact identified ast reported_positive_drugs").split()
DECIMAL = {"onset_threshold", "severe_threshold", "opening_level", "level",
           "immune_probability", "drug_reduction"}
FLAGS = {"hospital_acquired", "early_propensity", "hospital", "immunodeficient",
         "symptomatic", "severe", "sepsis", "blood", "blood_known", "controlled",
         "residual", "ever_contact", "identified"}
TEXT = {"filter_bacterium", "reported_positive_drugs", "schema", "seed", "bacterium", "sex", "region", "state", "observation_end", "contact", "ast"}
STATES = {"active", "fading", "cleared_drug", "cleared_immune", "cleared_zero", "follow_up",
          "death_background", "death_toxicity", "death_infection", "death_sepsis"}


def _value(key: str, raw: str):
    if not raw:
        if key in set(META + CASE + DAY[:3]) - {"early_propensity"} or key in {"hospital", "immunodeficient"}:
            raise ValueError(f"missing {key}")
        return [] if key == "current_drugs" else None
    if key == "current_drugs":
        drugs = []
        for item in raw.split("|"):
            name, level, context, start = item.split(":")
            if not name or not math.isfinite(float(level)) or float(level) < 0:
                raise ValueError("invalid drug exposure")
            drugs.append([name, float(level), context, int(start)])
        return drugs
    if key in TEXT:
        return raw  # The 64-bit seed must remain lossless in the browser.
    if key in FLAGS:
        if raw not in {"0", "1"}:
            raise ValueError(f"invalid {key}")
        return raw == "1"
    if key in DECIMAL:
        num = float(raw)
        if not math.isfinite(num) or num < 0 or (key == "immune_probability" and num > 1):
            raise ValueError(f"invalid {key}")
        return num
    return int(raw)


def load_journeys(source: Path) -> dict:
    cases = {}
    meta = None
    with source.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != META + CASE + DAY:
            raise ValueError("expected an optional V3 journey CSV, not the aggregate summary or V1 log")
        for line, raw in enumerate(reader, 2):
            try:
                if None in raw or None in raw.values() or raw["schema"] != "v3.1":
                    raise ValueError("incorrect row width or schema")
                row = {k: _value(k, v) for k, v in raw.items()}
                run = {k: row[k] for k in META}
                info = {k: row[k] for k in CASE}
                if meta is None:
                    meta = run
                if run != meta or not 1 <= info["syndrome"] <= 10:
                    raise ValueError("mixed runs or invalid syndrome")
                key = info["journey_id"]
                case = cases.setdefault(key, dict(info, days=[]))
                days = case["days"]
                if any(info[k] != case[k] for k in CASE):
                    raise ValueError("episode identity changed")
                if row["day"] != len(days) or row["step"] != info["acquisition_day"] + len(days):
                    raise ValueError("duplicate or missing episode day")
                if not meta["window_start"] <= row["step"] <= meta["window_end"]:
                    raise ValueError("day outside sample window")
                if days and days[-1]["observation_end"]:
                    raise ValueError("day after end of observation")
                if row["state"] not in STATES or row["observation_end"] not in {
                    None, "death", "day_limit", "run_end", "follow_up_complete"
                }:
                    raise ValueError("unknown state or closing reason")
                follow = bool(days and (days[-1]["state"].startswith("cleared") or days[-1]["state"] == "follow_up"))
                if follow != (row["level"] is None):
                    raise ValueError("unexpected missing or post-clearance bacterial level")
                if row["state"] == "follow_up" and not follow:
                    raise ValueError("follow-up without clearance")
                if row["state"].startswith("cleared") and row["level"] != 0:
                    raise ValueError("clearance must have a zero closing level")
                days.append({k: row[k] for k in DAY})
            except (ValueError, TypeError) as exc:
                raise ValueError(f"line {line}: {exc}") from exc
    if not cases:
        raise ValueError("no eligible acquisitions were sampled. Widen the time window or filters")
    if len(cases) != meta["sample_size"] or any(not c["days"][-1]["observation_end"] for c in cases.values()):
        raise ValueError("incomplete journey sample")
    return {"meta": meta, "cases": list(cases.values())}


def render(source: Path) -> str:
    payload = json.dumps(load_journeys(source), ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    payload = payload.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    template = Path(__file__).with_name("infection_journey_viewer.html").read_text(encoding="utf-8")
    return template.replace("__JOURNEY_DATA__", payload)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("-o", "--output", type=Path, help="default: alongside the CSV")
    parser.add_argument("--force", action="store_true", help="replace an existing HTML page")
    args = parser.parse_args()
    output = args.output or args.csv.with_suffix(".html")
    if output.suffix.lower() != ".html" or output.resolve() in {
        args.csv.resolve(), Path(__file__).with_name("infection_journey_viewer.html").resolve()
    }:
        parser.error("choose a separate .html output file")
    try:
        page = render(args.csv)
        with output.open("w" if args.force else "x", encoding="utf-8", newline="\n") as dest:
            dest.write(page)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
    print(output)


if __name__ == "__main__":
    main()
