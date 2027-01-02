"""Stage 5A(iv). Current prescriptions, counted once per person and drug.

These report-only reference values are separate from the historical v2
target files. No prescribing decisions, doses or resistance rules use them.
"""
import json

import numpy as np
import pandas as pd

TITLE = "Antibiotic use observations (5Aiv-v1)"
FIRST = (2022 - 1930) * 365
END = (2026 - 1930) * 365
DDD_RATE = 17.0  # Klein et al. 2024, estimated worldwide sales in 2023
DAILY_MILLIONS = (100, 170)
DRUG_DAY_RANGE = (12, 21)
ACCESS_REFERENCE = 57  # WHO GLASS update, November 2026. DDD share, not a policy goal.

# 2022 GLASS report, Fig. 9, median and interquartile range across 60
# reporting countries/territories. The five groups do not form a partition.
WHO_CLASSES = {
    "Extended-spectrum penicillins (J01CA)": (
        17.9, 9.3, 23.6, ("ampicillin", "amoxicillin", "piperacillin", "ticarcillin")),
    "Penicillin combinations (J01CR)": (
        13.4, 7.8, 28.0, ("amoxicillin_clavulanate", "ampicillin_sulbactam",
                         "piperacillin_tazobactam", "ticarcillin_clavulanate")),
    "Macrolides (J01FA)": (
        14.7, 10.2, 19.3, ("azithromycin", "clarithromycin", "erythromycin")),
    "Fluoroquinolones (J01MA)": (
        8.5, 4.7, 12.1, ("ciprofloxacin", "levofloxacin", "moxifloxacin", "ofloxacin")),
    "Tetracyclines (J01AA)": (
        7.7, 4.8, 12.5, ("tetracycline", "doxycycline", "minocycline", "tigecycline")),
}

# WHO AWaRe 2025 / WHO Antibiotics Portal. Fosfomycin has an oral UTI role.
# The model does not give a route for minocycline. Show its contribution separately.
AWARE = {
    "Access": """
        sulfanilamide penicillin_g ampicillin amoxicillin flucloxacillin
        amoxicillin_clavulanate ampicillin_sulbactam cephalexin cefazolin
        chloramphenicol clindamycin doxycycline tetracycline amikacin gentamicin
        metronidazole nitrofurantoin trim_sulf
    """.split(),
    "Watch": """
        piperacillin ticarcillin piperacillin_tazobactam ticarcillin_clavulanate
        cefuroxime ceftriaxone ceftazidime cefixime cefepime azithromycin
        clarithromycin erythromycin ciprofloxacin levofloxacin moxifloxacin
        ofloxacin nalidixic_acid meropenem imipenem_c ertapenem tobramycin
        fosfomycin vancomycin teicoplanin fidaxomicin fusidic_a
    """.split(),
    "Reserve": """
        aztreonam ceftaroline cefiderocol ceftolozane_tazobactam
        ceftazidime_avibactam meropenem_vaborbactam aztreonam_avibactam
        dalbavancin daptomycin linezolid tedizolid colistin quinu_dalfo tigecycline
    """.split(),
    "Watch or Reserve (route unavailable)": ["minocycline"],
    "Unmapped": ["furazolidone"],
}
DRUGS = tuple(d for group in AWARE.values() for d in group) + ("rifampicin",)
NEW = ("inpatient_antibiotic_users", "inpatient_antibiotic_drug_days",
       "inpatient_multiple_antibiotic_users", "antibiotic_course_starts")
BASE = ("total_population", "number_in_hospital", "currently_taking_drug_count",
        "taking_two_drugs_count", "users_excluding_rifampicin", "new_drug_initiations_count")


def _validate(c):
    """Check the same inequalities on daily columns and parsed snapshot totals."""
    population, hospital, users, multi, eligible, starters = (c[k] for k in BASE)
    treated, inpatient_days, inpatient_multi, starts = (c[k] for k in NEW)
    days = sum(c[d] for d in DRUGS)
    rif = c["rifampicin"]
    for small, large in (
        (hospital, population), (users, population), (multi, users),
        (users + multi, days), (starters, users), (starters, starts), (starts, days),
        (treated, hospital), (treated, users), (inpatient_multi, multi),
        (inpatient_multi, treated), (treated + inpatient_multi, inpatient_days),
        (users - treated + multi - inpatient_multi, days - inpatient_days),
        (users - treated, population - hospital), (eligible, users),
        (users - eligible, rif), (rif - (users - eligible), multi), (eligible, days - rif),
    ):
        if np.any(small > large):
            raise ValueError("Antibiotic user, hospital, start or exposure counts disagree")
    for d in DRUGS:
        if np.any(c[d] > (users if d == "rifampicin" else eligible)):
            raise ValueError(f"Antibiotic-days exceed eligible users for {d}")


def observations(frame, classes):
    """Sum the analysis window before taking ratios. No extrapolation of short runs."""
    if not any(k in frame for k in NEW) and not (
        "simulation_summary_schema_version" in frame
        and frame["simulation_summary_schema_version"].astype(str).eq("18").any()
    ):
        return None  # earlier snapshot or partial analysis
    if "time_step" not in frame or frame.time_step.tolist() != list(range(FIRST, END)):
        return None
    roster = [d for item in classes for d in item["drugs"]]
    if sorted(roster) != sorted(DRUGS) or len(set(DRUGS)) != len(DRUGS):
        raise ValueError("Check the antibiotic consumption and AWaRe rosters")
    if "simulation_summary_schema_version" in frame:
        schema = pd.to_numeric(frame["simulation_summary_schema_version"], errors="raise")
        if not schema.eq(18).all():
            raise ValueError("The new antibiotic counts require schema 18")
    sources = {k: k for k in BASE + NEW}
    sources.update({d: d + "_currently_on_drug" for d in DRUGS})
    missing = set(sources.values()).difference(frame.columns)
    if missing:
        raise ValueError(f"Incomplete antibiotic reporting columns: {sorted(missing)}")
    values = frame[list(sources.values())].apply(pd.to_numeric, errors="raise").to_numpy()
    if (not np.isfinite(values).all() or (values < 0).any() or (values % 1).any()
            or (values > 2**53 // len(frame)).any()):
        raise ValueError("Invalid daily antibiotic count")
    counts = dict(zip(sources, values.astype("int64").T))
    _validate(counts)
    return {k: int(v.sum()) for k, v in counts.items()}


def parse_counts(lines):
    counts = json.loads(next((line for line in lines if line.strip()), "null"))
    if (not isinstance(counts, dict) or set(counts) != set(BASE + NEW + DRUGS)
            or any(type(x) is not int or not 0 <= x <= 2**53 for x in counts.values())):
        raise ValueError("Invalid antibiotic use snapshot")
    _validate(counts)
    return counts


def ratio(n, d, factor=1):
    return factor * n / d if d else np.nan


def measures(c):
    pop, hospital, users, multi, eligible, starters = (c[k] for k in BASE)
    treated, inpatient_days, inpatient_multi, starts = (c[k] for k in NEW)
    days = sum(c[d] for d in DRUGS)
    matched = days - c["rifampicin"]
    return {
        "Drug-days per 1,000 person-days, all": ratio(days, pop, 1000),
        "Drug-days per 1,000 person-days, excluding rifampicin": ratio(matched, pop, 1000),
        "Users per 1,000 person-days, all": ratio(users, pop, 1000),
        "Users per 1,000 person-days, excluding rifampicin": ratio(eligible, pop, 1000),
        "Drugs per treated person-day, all": ratio(days, users),
        "Drugs per treated person-day, excluding rifampicin": ratio(matched, eligible),
        "Multiple antibiotics among treated person-days (%)": ratio(multi, users, 100),
        "Inpatient days on antibiotics (%)": ratio(treated, hospital, 100),
        "Drugs per treated inpatient-day": ratio(inpatient_days, treated),
        "Multiple drugs among treated inpatient-days (%)": ratio(inpatient_multi, treated, 100),
        "Inpatient share of all drug-days (%)": ratio(inpatient_days, days, 100),
        "Drugs per treated day outside hospital": ratio(days - inpatient_days, users - treated),
        "Days with a start per 1,000 person-years": ratio(starters, pop, 365000),
        "Physical course starts per 1,000 person-years": ratio(starts, pop, 365000),
        "Drug-days per start (period ratio)": ratio(days, starts),
        "DDD per drug-day required to match the sales reference": ratio(DDD_RATE * pop, matched, .001),
        "Cephalosporin share of all drug-days (%)": ratio(
            sum(c[d] for d in DRUGS if d.startswith(("cef", "ceph"))), days, 100
        ),
    }


def share(c, drugs):
    return ratio(sum(c[d] for d in drugs), sum(c[d] for d in DRUGS if d != "rifampicin"), 100)


def class_table(c, classes):
    denominator = sum(c[d] for d in DRUGS)
    return pd.DataFrame([{
        "Class": group.get("label") or group["name"],
        "Share 2022-2025 (%)": ratio(sum(c[d] for d in group["drugs"]), denominator, 100),
    } for group in classes])


def display(value):
    return f"{value:.3f}" if np.isfinite(value) else "unavailable"


def write_summary(handle, c, world):
    """Retain exact input totals for aggregation and publish human-readable measures."""
    handle.write(f"\n{TITLE}\n{json.dumps(c, separators=(',', ':'))}\n\n")
    handle.write("Antibiotic use and course starts, 2022–2025\n")
    for label, value in measures(c).items():
        handle.write(f"{label:<63}  {display(value)}\n")
    handle.write(
        "Prescriptions are current at day end. Inpatient status uses the start of day among survivors.\n"
        "The period ratio includes courses crossing the observation boundaries. It is not a completed-course mean.\n"
        "Rifampicin is excluded from the principal volume, WHO subgroup and AWaRe comparisons.\n"
        f"Klein et al. (2024) estimated {DDD_RATE:.1f} DDD per 1,000 inhabitants/day in 2023.\n"
        "DDDs measure sales volume. A model drug-day has no known fixed DDD value.\n"
        f"Sensitivity ranges only: {DRUG_DAY_RANGE[0]}–{DRUG_DAY_RANGE[1]} drug-days per 1,000 person-days "
        f"and {DAILY_MILLIONS[0]}–{DAILY_MILLIONS[1]} million daily users.\n"
        "Neither range is scored. The previous 100 million point estimate is historical.\n"
    )
    days = sum(c[d] for d in DRUGS if d != "rifampicin")
    overlap = ratio(days, c["users_excluding_rifampicin"])
    if world and np.isfinite(overlap):
        handle.write("Daily users implied by sales (millions), assuming matching coverage and no wastage\n")
        for dose in (0.8, 1.0, 1.2, 1.4):
            implied = world * DDD_RATE / 1e9 / (dose * overlap)
            handle.write(f"{dose:.1f} DDD per drug-day   {implied:.1f}\n")
    handle.write("\nWHO GLASS 2022 subgroup checks, simulated drug-day % and country median DDD % [IQR]\n")
    for label, (median, low, high, drugs) in WHO_CLASSES.items():
        handle.write(f"{label:<42} {display(share(c, drugs)):>12}    {median:.1f} [{low:.1f}–{high:.1f}]\n")
    handle.write("\nWHO AWaRe 2025, share of non-rifampicin drug-days (%)\n")
    for label, drugs in AWARE.items():
        handle.write(f"{label:<42} {display(share(c, drugs)):>12}\n")
    handle.write(
        f"WHO GLASS reported {ACCESS_REFERENCE}% Access use (2026 update). The 70% policy objective is not a baseline target.\n"
        "Fosfomycin is treated as oral. Minocycline lacks route information. Furazolidone is unmapped.\n"
        "WHO groups are independent of the prescribing reserve flag. These comparisons are descriptive.\n"
        "Sources: https://doi.org/10.1073/pnas.2411919121   https://www.who.int/publications/i/item/9789240108127\n"
        "https://www.who.int/publications/i/item/B09489   https://aware.essentialmeds.org/list\n"
        "https://www.who.int/news/item/30-11-2026-who-updates-the-global-dashboard-on-antimicrobial-resistance-and-use\n"
    )
