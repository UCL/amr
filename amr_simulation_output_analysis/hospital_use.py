"""Stage 5A(vii) hospital utilisation and episode-level plausibility checks.

All reference ranges are judgements for reporting only. Person admissions
count entries. Several overlapping infections can share one entry in Figure 16.
"""
import json
from typing import NamedTuple

import numpy as np
import pandas as pd

if __package__:
    from .episode_pathways import SITES, count
else:
    from episode_pathways import SITES, count

TITLE = "Hospital utilisation and clinical severity (5Avii-v1)"
ORDINARY = "hospital_admissions_ordinary"
DRUG = "hospital_admissions_drug_triggered"
SEPSIS = "sepsis_episode_onset_people_count"
COLUMNS = (ORDINARY, DRUG, SEPSIS)


class Reference(NamedTuple):
    point: float
    lower: float
    upper: float

    def label(self, unit=""):
        return f"{self.point:g}{unit} ({self.lower:g}–{self.upper:g}{unit})"


SEPSIS_MILLIONS = Reference(70, 50, 100)
ADMISSIONS = Reference(110, 80, 150)
OCCUPANCY = Reference(.18, .10, .30)
STAY = Reference(6, 4, 8)
TREATED = Reference(35, 25, 50)
CONCURRENCY = Reference(1.3, 1.1, 1.6)
MULTIPLE = Reference(25, 10, 40)


class Check(NamedTuple):
    label: str
    site: str
    organism: str | None
    reference: Reference
    outcome: str = "symptomatic_admitted"
    denominator: str = "symptomatic_community"


# Site percentages use the recorded primary site. For the two organisms
# use the entire category, as in the per-organism clinical pathway table.
CHECKS = (
    Check("GI · ever severe", "Gastrointestinal", None, Reference(15, 5, 30), "severe", "symptomatic"),
    Check("GI · admission", "Gastrointestinal", None, Reference(2, .5, 10)),
    Check("Urinary · admission", "Urinary", None, Reference(5, 1, 15)),
    Check("Campylobacter jejuni · admission", "", "campylobacter_jejuni", Reference(1, .3, 5)),
    Check("Shigella spp. · admission", "", "shigella_spp.", Reference(2, .5, 10)),
)


def parse(lines):
    values = json.loads(next((line for line in lines if line.strip()), "null"))
    if (not isinstance(values, dict) or set(values) != set(COLUMNS)
            or any(type(x) is not int or not 0 <= x <= 2**53 for x in values.values())):
        raise ValueError("Invalid admission or sepsis totals")
    return values


def totals(frame):
    """The caller has already selected and checked a single baseline window."""
    if not any(k in frame for k in (ORDINARY, DRUG)) and "simulation_summary_schema_version" not in frame:
        return None
    missing = set(COLUMNS).difference(frame)
    if missing:
        raise ValueError(f"Incomplete hospital reporting columns: {sorted(missing)}")
    data = frame[list(COLUMNS)].apply(pd.to_numeric, errors="raise").to_numpy()
    if (not np.isfinite(data).all() or (data < 0).any() or (data % 1).any()
            or (data > 2**53 // max(1, len(data))).any()):
        raise ValueError("Invalid admission or sepsis count")
    return {k: int(v) for k, v in zip(COLUMNS, data.astype("int64").sum(axis=0))}


def ratio(n, d, scale=1):
    return n * scale / d if d else np.nan


def measures(events, exposure, world):
    """Use the exact population and treatment totals already retained by Stage 5A(iv)."""
    days = exposure["total_population"]
    bed_days = exposure["number_in_hospital"]
    admissions = events[ORDINARY] + events[DRUG]
    treated = exposure["inpatient_antibiotic_users"]
    starts = events[SEPSIS]
    annual = world * 365 / 1e6
    return (
        ("Sepsis episodes per year (millions)", ratio(starts, days, annual), SEPSIS_MILLIONS),
        ("Sepsis episodes per 100,000 person-years", ratio(starts, days, 365 * 100000), None),
        ("Admissions per 1,000 person-years", ratio(admissions, days, 365000), ADMISSIONS),
        ("Ordinary admissions per 1,000 person-years", ratio(events[ORDINARY], days, 365000), None),
        ("Drug-triggered admissions per 1,000 person-years", ratio(events[DRUG], days, 365000), None),
        ("Drug-triggered share of admissions (%)", ratio(events[DRUG], admissions, 100), None),
        ("Admissions per year (millions)", ratio(admissions, days, annual),
         Reference(*(v * world / 1e9 for v in ADMISSIONS))),
        ("Population in hospital on an average day (%)", ratio(bed_days, days, 100), OCCUPANCY),
        ("People in hospital on an average day (millions)", ratio(bed_days, days, world / 1e6),
         Reference(*(v * world / 1e8 for v in OCCUPANCY))),
        ("Hospital person-days per admission", ratio(bed_days, admissions), STAY),
        ("Inpatient days on antibiotics (%)", ratio(treated, bed_days, 100), TREATED),
        ("Drugs per treated inpatient-day", ratio(exposure["inpatient_antibiotic_drug_days"], treated), CONCURRENCY),
        ("Treated inpatient-days with multiple drugs (%)",
         ratio(exposure["inpatient_multiple_antibiotic_users"], treated, 100), MULTIPLE),
    )


def measurements(cohort):
    """Numerators and denominators for the five comparisons, in CHECKS order."""
    for check in CHECKS:
        if check.organism:
            if check.organism not in cohort.organisms:
                yield 0, 0
                continue
            row = cohort.cells[cohort.organisms.index(check.organism)].sum(axis=0)
        else:
            row = cohort.cells[:, SITES.index(check.site)].sum(axis=0)
        yield int(count(row, check.outcome)), int(count(row, check.denominator))


def comparisons(cohorts):
    """Summarise ratios across runs, never the ratio of separate medians."""
    results = []
    runs = [list(measurements(c)) for c in cohorts]
    for i, check in enumerate(CHECKS):
        valid = [(run[i][0], run[i][1]) for run in runs if run[i][1]]
        values = [ratio(n, d, 100) for n, d in valid]
        lo, mid, hi = np.percentile(values, [5, 50, 95]) if values else (np.nan,) * 3
        results.append((check, valid, lo, mid, hi))
    return results


def display(value, digits=2):
    return f"{value:,.{digits}f}" if np.isfinite(value) else "n/a"


def write_summary(handle, events, exposure, cohort, world):
    if cohort is not None and cohort.person_days != exposure["total_population"]:
        raise ValueError("Hospital and infection reports cover different person-days")
    handle.write(f"\n{TITLE}\n{json.dumps(events, separators=(',', ':'))}\n")
    handle.write(
        f"\nHospital utilisation · 2022–2025 · scaled to {world:,.0f} people\n"
        f"Observed living person-days {exposure['total_population']:,}, "
        f"hospital person-days {exposure['number_in_hospital']:,}, "
        f"ordinary admissions {events[ORDINARY]:,}, drug-triggered admissions {events[DRUG]:,}, "
        f"sepsis episode onsets {events[SEPSIS]:,}.\n"
        f"{'Measure':<57}{'Simulation':>13}    Review-informed estimate (plausible range)\n"
    )
    for name, value, ref in measures(events, exposure, world):
        handle.write(f"{name:<57}{display(value, 3):>13}    {ref.label() if ref else '—'}\n")
    handle.write(
        "Person admissions count actual entries, including repeat stays and admissions without infection.\n"
        "Drug-triggered entries include placement for a hospital drug or an OPAT decision resulting in admission.\n"
        "Hospital status is measured at the start of the day among survivors. Antibiotics are current at day end.\n"
        "Hospital days per admission approximate mean stay. Stays crossing the window and same-day deaths affect this ratio.\n"
        "Population equivalents and occupancy are related measures. The review-informed plausible ranges reflect clinical judgement.\n"
        "Person-level sepsis onsets use a two-clear-day gap. The 70 million reference is a bacterial subset assumption.\n"
    )
    if cohort is None:
        handle.write("Clinical comparisons unavailable without the complete acquisition cohort.\n")
        return
    handle.write(
        "\nClinical severity and first admission · unscaled episodes\n"
        "Severe uses all symptomatic episodes. Admissions use symptomatic episodes acquired outside hospital.\n"
        f"{'Comparison':<40}{'Episodes':>22}{'Observed %':>15}    Review-informed estimate, % (plausible range)\n"
    )
    for check, (n, d) in zip(CHECKS, measurements(cohort)):
        counts = f"{n:,} / {d:,}"
        handle.write(f"{check.label:<40}{counts:>22}{display(ratio(n, d, 100)):>15}    {check.reference.label()}\n")
    handle.write(
        "\nFirst admission during symptomatic community infections, by primary site and selected organism\n"
        f"{'Group':<36}{'Eligible':>12}{'Admitted':>12}{'Ordinary':>12}{'Drug':>12}{'Prior severe':>15}{'Prior %':>10}\n"
    )
    for group, row in cohort.groups():
        if not (group.startswith("Site ") or group in (
                "All organisms", "campylobacter jejuni", "shigella spp.", "escherichia coli")):
            continue
        d = count(row, "symptomatic_community")
        n = count(row, "symptomatic_admitted")
        ordinary = count(row, "admitted_ordinary")
        drug = count(row, "admitted_drug")
        prior = count(row, "admitted_after_severe")
        handle.write(f"{group:<36}{d:>12,}{n:>12,}{ordinary:>12,}{drug:>12,}{prior:>15,}"
                     f"{display(ratio(prior, n, 100)):>10}\n")
    handle.write(
        "Prior % is the share of admissions preceded by a severe day. It does not estimate admission risk among severe cases.\n"
        "Concurrent infections may share an admission. Association during an episode does not establish the cause of admission.\n"
        "The Paper 1 score uses selected ranges. Clinical holds require separate review. See Figures 1 and 16 for sources.\n"
    )
