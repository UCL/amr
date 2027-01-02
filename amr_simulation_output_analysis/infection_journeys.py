"""Render a sampled AMR infection journey CSV as a self-contained HTML file.

Run with Python 3.10 or later. No pandas, server or network access is needed.
"""
from __future__ import annotations

import argparse
import base64
import gzip
import csv
import json
import math
from pathlib import Path

META = "schema run_id seed workers simulation_start maximum_days filter_bacterium filter_syndrome window_start window_end eligible sample_size".split()
CASE = ("journey_id person_id bacterium syndrome acquisition_day age_days sex region "
        "hospital_acquired onset_threshold severe_threshold early_propensity").split()
DAY_V31 = ("day step state observation_end hospital immunodeficient current_drugs "
       "opening_level level immune_probability drug_reduction symptomatic severe "
       "sepsis blood blood_known controlled residual contact ever_contact identified ast reported_positive_drugs").split()
REVIEW = ("symptomatic_at_review severe_at_review sepsis_at_review hospital_at_review "
          "identified_at_review ast_at_review reported_positive_at_review linked_at_review "
          "treatment_events treatment_failure").split()
DAY_V32 = DAY_V31 + ["course_origins", "linked_drugs"] + REVIEW
DECISIONS = ["admission_reason", "admission_drug", "failure_access"]
DAY_V33 = DAY_V32 + DECISIONS
DAY_V34 = DAY_V33 + ["recovered_ast_stops"]
MECHANISMS = {"mechanism_any", "mechanism_majority", "mechanism_microbiome",
              "mechanism_any_end", "mechanism_majority_end"}
BIOLOGY = ("drug_properties drug_activity mechanism_any mechanism_majority microbiome_present "
           "mechanism_microbiome mechanism_any_end mechanism_majority_end baseline_change growth_applied "
           "response_multiplier total_activity level_before_immune immune_event control_change "
           "level_at_treatment_start failure_due_day review_start_level review_due_day").split()
DAY = DAY_V34 + BIOLOGY
DAY_FIELDS = {"v3.1": DAY_V31, "v3.2": DAY_V32, "v3.3": DAY_V33, "v3.4": DAY_V34, "v3.5": DAY}
DECIMAL = {"onset_threshold", "severe_threshold", "opening_level", "level",
           "immune_probability", "drug_reduction", "baseline_change", "growth_applied",
           "response_multiplier", "total_activity", "level_before_immune",
           "level_at_treatment_start", "review_start_level"}
FLAGS = {"hospital_acquired", "early_propensity", "hospital", "immunodeficient",
         "symptomatic", "severe", "sepsis", "blood", "blood_known", "controlled",
         "residual", "ever_contact", "identified", "microbiome_present", "immune_event", *REVIEW[:5]}
TEXT = {"filter_bacterium", "reported_positive_drugs", "schema", "seed", "bacterium", "sex", "region", "state", "observation_end", "contact", "ast",
        "ast_at_review", "reported_positive_at_review", "treatment_failure", *DECISIONS, "recovered_ast_stops", "control_change"}
STATES = {"active", "fading", "cleared_drug", "cleared_immune", "cleared_zero", "follow_up",
          "death_background", "death_toxicity", "death_infection", "death_sepsis"}


def _value(key: str, raw: str):
    if key in MECHANISMS or key in {"linked_drugs", "linked_at_review"}:
        return raw.split("|") if raw else []
    if key in {"drug_properties", "drug_activity"}:
        values = {}
        for item in raw.split("|") if raw else []:
            name, *parts = item.split(":")
            if not name or name in values:
                raise ValueError(f"duplicate or empty drug in {key}")
            status = None
            if key == "drug_activity":
                if len(parts) != 6 or parts[-1] not in {"applied", "deferred", "excluded"}:
                    raise ValueError("invalid activity entry")
                status = parts.pop()
            elif len(parts) != 2:
                raise ValueError("invalid fixed drug properties")
            nums = [float(v) for v in parts]
            if not all(math.isfinite(v) and v >= 0 for v in nums):
                raise ValueError(f"invalid value in {key}")
            if status in {"deferred", "excluded"} and any(nums[-2:]):
                raise ValueError("inactive exposure has non-zero activity")
            values[name] = nums if status is None else [*nums, status]
        return values
    if key == "course_origins":
        result = {}
        for item in raw.split("|") if raw else []:
            name, sources = item.split(":")
            if not name or name in result or not all(sources.split("+")):
                raise ValueError("invalid course origin")
            result[name] = sources.split("+")
        return result
    if key == "treatment_events":
        events = []
        for item in raw.split("|") if raw else []:
            name, action, reason, context = item.split(":")
            if not name or action not in {"start", "link", "continue", "unlink"} or not reason:
                raise ValueError("invalid treatment action")
            events.append([name, action, reason, context])
        return events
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
        if not math.isfinite(num) or (num < 0 and key not in {"baseline_change", "growth_applied"}) or (key == "immune_probability" and num > 1):
            raise ValueError(f"invalid {key}")
        return num
    return int(raw)


def _check_review(row, follow):
    current = {drug[0] for drug in row["current_drugs"]}
    if not current.issuperset(row["linked_drugs"]) or not current.issuperset(row["course_origins"]):
        raise ValueError("link or origin for absent drug")
    if follow or row["day"] == 0:
        if row["linked_drugs"] or any(row[k] not in (None, []) for k in REVIEW):
            raise ValueError("unexpected episode review before acquisition or after clearance")
        return
    if any(row[k] is None for k in REVIEW[:5]) or row["ast_at_review"] not in {"none", "pending", "ready"}:
        raise ValueError("missing observations before prescribing")
    if row["ast_at_review"] != "ready" and row["reported_positive_at_review"]:
        raise ValueError("reported resistance before result")
    if row["ast_at_review"] != "none" and not row["identified_at_review"]:
        raise ValueError("AST without prior identification")
    if row["treatment_failure"] not in {"none", "switched", "withdrawn", "no_change"}:
        raise ValueError("invalid treatment failure outcome")


def _check_decisions(row, follow):
    admission = row["admission_reason"]
    if admission not in {"none", "ordinary", "hospital_drug", "opat"}:
        raise ValueError("invalid admission reason")
    if (admission in {"hospital_drug", "opat"}) != bool(row["admission_drug"]):
        raise ValueError("inconsistent admission drug")
    access = row["failure_access"]
    if access not in {None, "inpatient", "contact", "scheduled_review", "without_contact", "deferred"}:
        raise ValueError("invalid assessment access")
    if (follow or row["day"] == 0) and access:
        raise ValueError("assessment outside the episode")
    if row["treatment_failure"] not in {None, "none"} and access in {None, "deferred"}:
        raise ValueError("failure recorded without assessment")
    if access == "scheduled_review" and row["contact"] != "review":
        raise ValueError("missing scheduled review")


def _check_biology(row, case, follow):
    if row["day"] == 0:
        case["drug_properties"] = row["drug_properties"]
    elif row["drug_properties"]:
        raise ValueError("fixed properties belong on acquisition day")
    if follow or row["state"].startswith("death"):
        if any(row[k] not in (None, [], {}) for k in BIOLOGY[1:-2]):
            raise ValueError("unexpected activity without a level update")
        return
    if row["control_change"] not in {"gained", "lost", "unchanged", "cleared"}:
        raise ValueError("missing or invalid immune transition")
    if any(row[k] is None for k in ("microbiome_present", "baseline_change", "growth_applied",
                                    "response_multiplier", "total_activity", "level_before_immune",
                                    "immune_event", "opening_level", "drug_reduction")):
        raise ValueError("incomplete level update")
    if not row["microbiome_present"] and row["mechanism_microbiome"]:
        raise ValueError("microbiome mechanisms without carriage")
    for suffix in ("", "_end"):
        if not set(row["mechanism_majority" + suffix]) <= set(row["mechanism_any" + suffix]):
            raise ValueError("majority mechanism absent from the full set")
    for drug, (level, _, retained, potential, actual, status) in row["drug_activity"].items():
        if drug not in case["drug_properties"]:
            raise ValueError("missing fixed drug properties")
        potency, penetration = case["drug_properties"][drug]
        if status == "applied" and not (
            math.isclose(actual, retained * level * penetration, abs_tol=1e-12)
            and math.isclose(potential, potency * level * penetration, abs_tol=1e-12)
        ):
            raise ValueError("drug activity does not match exposure")


def load_journeys(source: Path) -> dict:
    cases = {}
    meta = None
    with source.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        schema = next((name for name, fields in DAY_FIELDS.items()
                       if reader.fieldnames == META + CASE + fields), None)
        if schema is None:
            raise ValueError(
                "Expected an infection journey CSV. Aggregate summaries and logs "
                "from the earlier engine are unsupported."
            )
        for line, raw in enumerate(reader, 2):
            try:
                if None in raw or None in raw.values() or raw["schema"] != schema:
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
                if schema != "v3.1":
                    _check_review(row, follow)
                if schema in {"v3.3", "v3.4", "v3.5"}:
                    _check_decisions(row, follow)
                if schema == "v3.5":
                    _check_biology(row, case, follow)
                days.append({k: row[k] for k in DAY_FIELDS[schema] if k != "drug_properties"})
            except (ValueError, TypeError) as exc:
                raise ValueError(f"line {line}: {exc}") from exc
    if not cases:
        raise ValueError("no eligible acquisitions were sampled. Widen the time window or filters")
    if len(cases) != meta["sample_size"] or any(not c["days"][-1]["observation_end"] for c in cases.values()):
        raise ValueError("incomplete journey sample")
    return {"meta": meta, "cases": list(cases.values())}


def render(source: Path) -> str:
    data = load_journeys(source)
    payload = json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    payload = payload.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    template = Path(__file__).with_name("infection_journey_viewer.html").read_text(encoding="utf-8")
    # Preserve the plain JSON contract for older logs. Extended activity
    # tables repeat many names and keys even in a small local pilot.
    if data["meta"]["schema"] == "v3.5":
        packed = gzip.compress(payload.encode("ascii"), compresslevel=6, mtime=0)
        payload = base64.b64encode(packed).decode("ascii")
        template = template.replace('id="data" type="application/json"',
                                    'id="data" type="application/octet-stream" data-encoding="gzip+base64"')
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
