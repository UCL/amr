"""Stage 5A(vi) reporting layer for carriage and resistant carriage.

The historical v2 inputs remain immutable. The review changes the comparison
points in the current summary. Ranges and S2 proxies never enter the score.
"""
import json
from typing import NamedTuple

import numpy as np
import pandas as pd

TITLE = "Carriage review (5Avi-v1)"
NO_TARGET = {
    "neisseria gonorrhoeae", "chlamydia trachomatis", "treponema pallidum",
    "mycoplasma genitalium", "helicobacter pylori", "mdr mycobacterium tuberculosis",
    "legionella pneumophila",
}
# Percent of the population. Point, lower and upper are working judgements.
# The remaining 15 active references inherit their original plausible ranges.
REVIEW = {
    "escherichia coli": (95, 85, 100),
    "klebsiella pneumoniae": (20, 5, 40),
    "enterococcus faecalis": (70, 40, 95),
    "enterococcus faecium": (30, 10, 60),
    "bacteroides fragilis": (70, 35, 95),
    "enterobacter spp.": (8, 2, 30),
    "enterobacter cloacae": (6, 1, 25),
    "citrobacter spp.": (5, 1, 20),
    "proteus spp.": (5, 1, 15),
    "morganella spp.": (2, 0.5, 10),
    "serratia spp.": (2, 0.5, 10),
    "staphylococcus aureus": (30, 15, 40),
    "staphylococcus epidermidis": (95, 80, 100),
    "streptococcus pneumoniae": (20, 8, 40),
    "streptococcus pyogenes": (7, 2, 15),
    "streptococcus agalactiae": (15, 5, 30),
    "haemophilus influenzae": (25, 10, 50),
    "moraxella catarrhalis": (15, 3, 35),
    "neisseria meningitidis": (10, 3, 20),
    "clostridioides difficile": (5, 1, 15),
}
# Relative evidence for the population comparison, not a statistical grade.
BETTER_SUPPORTED = {
    "escherichia coli", "klebsiella pneumoniae", "staphylococcus aureus",
    "streptococcus pneumoniae", "streptococcus pyogenes", "streptococcus agalactiae",
    "haemophilus influenzae", "moraxella catarrhalis", "neisseria meningitidis",
    "clostridioides difficile",
}


class Marker(NamedTuple):
    organism: str
    drug: str
    label: str
    point: float
    low: float
    high: float

    @property
    def column(self):
        return f"{self.organism}_microbiome_r_positive_{self.drug}"


MARKERS = (
    Marker("escherichia_coli", "ceftriaxone", "E. coli · ceftriaxone (ESBL proxy)", 23, 10, 40),
    Marker("staphylococcus_aureus", "flucloxacillin", "S. aureus · flucloxacillin (MRSA proxy)", 2, .5, 5),
    Marker("enterococcus_faecium", "vancomycin", "E. faecium · vancomycin (VRE proxy)", 2, .1, 8),
)


def key(name):
    value = str(name).strip().rstrip("*").strip().lower().replace("_", " ")
    return "providencia stuartii" if value == "p stuartii" else value


def reviewed_registry(frame):
    """Use proportions in the validated registry, percentages on the page."""
    table = frame.copy()
    mask = table.target_family.eq("carriage")
    names = table.target_key.map(key)
    if not set(REVIEW) <= set(names[mask]):
        raise ValueError("Missing reviewed carriage references")
    for organism, points in REVIEW.items():
        selected = mask & names.eq(organism)
        table.loc[selected, ["central_value", "plausible_lower", "plausible_upper"]] = np.array(points) / 100
        table.loc[selected, "range_method"] = "Stage 5A(vi) all-age judgement range"
        table.loc[selected, "rationale"] = "See the AMR model description section 12.1 and Figure 5."
        table.loc[selected, "source_id"] = "carriage_review_5avi_v1"
        table.loc[selected, "last_reviewed"] = "2026-12-30"
        table.loc[selected, "target_set_version"] = "5Avi-v1"
        table.loc[selected, "provenance_class"] = (
            "source_informed_transformed" if organism in BETTER_SUPPORTED else "expert_best_guess_placeholder"
        )
        table.loc[selected, "interval_kind"] = (
            "derived_plausible_range" if organism in BETTER_SUPPORTED else "expert_plausible_range"
        )
    return table.loc[~(mask & names.isin(NO_TARGET))].copy()


def opening_stocks(full, window):
    """S61 is measured before the day's rules. Match each date to the
    preceding close by day number, not by row position or DataFrame index.
    A window-only extract can lack the first opening. Omit that entire day.
    """
    if window.empty or "time_step" not in window or "time_step" not in full:
        return None
    days = window.time_step.to_numpy(dtype=np.int64)
    if not np.all(np.diff(days) == 1):
        raise ValueError("Carriage reporting needs consecutive days")
    prior = pd.Index(full.time_step).get_indexer(days - 1)
    if (prior[1:] < 0).any():
        raise ValueError("Missing preceding day for carriage reporting")
    keep = prior >= 0
    columns = [c for c in full if c.endswith("_presence_microbiome") or c == "total_population"]
    # Select the few stock columns before taking rows from the very wide CSV.
    result = full[columns].iloc[prior[keep]].copy()
    result.index = window.index[keep]
    return result


def checked_counts(values, name):
    counts = np.asarray(values)
    if (not np.isfinite(counts).all() or (counts < 0).any() or (counts % 1).any()
            or (counts > 2**53 // max(1, len(counts))).any()):
        raise ValueError(f"Invalid carriage counts in {name}")
    return counts.astype("int64", copy=False)


def positive_counts(window, opening, presence, positive):
    # Only a missing first opening can shorten the window. Positional
    # slicing also works when independently loaded chunks reuse row labels.
    counts = checked_counts(window[positive].iloc[len(window) - len(opening):], positive)
    carriers = checked_counts(opening[presence], presence)
    if (counts > carriers).any():
        raise ValueError(f"{positive} exceeds start-of-day carriage")
    return counts, carriers


def markers(window, opening):
    """Count positive person-days once per marker, including non-carriers in the denominator."""
    if opening is None or opening.empty or "total_population" not in opening:
        return None
    pop = checked_counts(opening.total_population, "total_population")
    if not pop.sum():
        return None
    counts = {}
    for marker in MARKERS:
        presence = marker.organism + "_presence_microbiome"
        if presence not in opening or marker.column not in window:
            counts[marker.column] = None
            continue
        positive, carriers = positive_counts(window, opening, presence, marker.column)
        if (carriers > pop).any():
            raise ValueError(f"{presence} exceeds start-of-day population")
        counts[marker.column] = int(positive.sum())
    return dict(days=len(pop), omitted=len(window) - len(pop), person_days=int(pop.sum()), counts=counts)


def snapshot(registry, measurements):
    reviewed = reviewed_registry(registry)
    ranges = {
        key(row.target_key): [round(100 * float(x), 8) for x in
                              (row.central_value, row.plausible_lower, row.plausible_upper)]
        for row in reviewed[reviewed.target_family.eq("carriage")].itertuples()
    }
    return {"ranges": ranges, "markers": measurements}


def parse(lines):
    data = json.loads(next((line for line in lines if line.strip()), "null"))
    if not isinstance(data, dict) or set(data) != {"ranges", "markers"}:
        raise ValueError("Invalid carriage snapshot")
    bounds = data["ranges"]
    if not isinstance(bounds, dict) or len(bounds) != 35 or NO_TARGET.intersection(bounds):
        raise ValueError("Invalid carriage reference roster")
    for name, points in bounds.items():
        if (not isinstance(points, list) or len(points) != 3
                or any(type(x) not in (float, int) for x in points)
                or not 0 <= points[1] <= points[0] <= points[2] <= 100
                or (name in REVIEW and tuple(points) != REVIEW[name])):
            raise ValueError(f"Invalid carriage range for {name}")
    m = data["markers"]
    if m is not None:
        if (not isinstance(m, dict) or set(m) != {"days", "omitted", "person_days", "counts"}
                or type(m["person_days"]) is not int or m["person_days"] <= 0
                or type(m["days"]) is not int or m["days"] <= 0
                or type(m["omitted"]) is not int or m["omitted"] not in (0, 1)
                or not isinstance(m["counts"], dict) or set(m["counts"]) != {x.column for x in MARKERS}
                or any(v is not None and (type(v) is not int or not 0 <= v <= m["person_days"])
                       for v in m["counts"].values())):
            raise ValueError("Invalid resistant carriage totals")
    return data


def rates(observations, marker):
    return [100 * m["counts"][marker.column] / m["person_days"]
            for m in observations if m and m["counts"][marker.column] is not None]


def write_summary(handle, data):
    handle.write(f"\n{TITLE}\n{json.dumps(data, separators=(',', ':'))}\n")
    handle.write("\nSelected resistant carriage markers (% of all living people)\n")
    m = data["markers"]
    if m is None:
        handle.write("Unavailable without matching start-of-day observations.\n")
        return
    handle.write(f"Matched days {m['days']:,}   Living person-days {m['person_days']:,}\n")
    if m["omitted"]:
        handle.write("First day omitted because the preceding closing counts were unavailable.\n")
    for marker in MARKERS:
        values = rates([m], marker)
        shown = f"{values[0]:.3f}%" if values else "unavailable"
        handle.write(f"{marker.label:<42}  {shown:>12}    comparison {marker.point:g}% "
                     f"({marker.low:g}–{marker.high:g}%)\n")
    handle.write("These unscored ranges are judgements. A positive stored effect is an "
                 "approximation to a clinical resistance phenotype.\n")
