"""Stage 4A. Keep physical drug-days distinct from indication memberships."""
from __future__ import annotations

from typing import TextIO

import numpy as np
import pandas as pd

HP = ("amoxicillin", "clarithromycin", "metronidazole", "tetracycline", "furazolidone", "levofloxacin")
RR = ("levofloxacin", "amikacin", "ciprofloxacin", "ofloxacin", "linezolid", "moxifloxacin")
INDICATIONS = {"h_pylori": HP, "ds_tb": ("rifampicin",), "rr_tb": RR}
DRUGS = set().union(*INDICATIONS.values())
SCOPES = {
    "All exposures": "currently_taking_drug_count",
    "Ordinary indications": "ordinary_users",
    "Excluding rifampicin": "users_excluding_rifampicin",
    "Also excluding eradication-only components": "users_excluding_rifampicin_and_h_pylori",
}


def exposure_tables(frame: pd.DataFrame, classes: list[dict]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Unique people per day and physical drug-days per day for each coverage assumption.

    Dropping an indication leaves concurrent prescriptions in scope. The last
    two scenarios bound uncertain package coverage, without converting to DDD.
    """
    drugs = {drug for group in classes for drug in group["drugs"]}
    if not DRUGS <= drugs:
        raise ValueError("The reporting roster omits an external component")
    names = set(SCOPES.values()) | {"external_only_users", "ordinary_and_external_users",
                                   "h_pylori_only_drug_days_levofloxacin"}
    names.update(f"{drug}_currently_on_drug" for drug in drugs)
    names.update(f"external_only_drug_days_{drug}" for drug in DRUGS)
    values = frame[sorted(names)].apply(pd.to_numeric, errors="raise")
    if (values.empty or not np.isfinite(values.to_numpy()).all()
            or (values < 0).any().any() or (values % 1 != 0).any().any()):
        raise ValueError("Invalid daily exposure counts")
    values = values.astype("int64")
    if not (values.ordinary_users + values.external_only_users).eq(values.currently_taking_drug_count).all():
        raise ValueError("External and ordinary users do not reconcile")
    if (values.ordinary_and_external_users > values.ordinary_users).any():
        raise ValueError("Concurrent users exceed ordinary users")
    physical = pd.DataFrame({d: values[f"{d}_currently_on_drug"] for d in sorted(drugs)})
    ordinary = physical.copy()
    for d in DRUGS:
        ordinary[d] -= values[f"external_only_drug_days_{d}"]
    without_rif = physical.copy()
    without_rif["rifampicin"] = 0
    without_packs = without_rif.copy()
    for d in HP:
        if d == "levofloxacin":
            without_packs[d] -= values.h_pylori_only_drug_days_levofloxacin
        else:
            without_packs[d] = ordinary[d]
    totals, shares = [], []
    for (label, column), counts in zip(SCOPES.items(), (physical, ordinary, without_rif, without_packs)):
        users = values[column]
        if ((counts < 0).any().any() or (counts.sum(axis=1) < users).any()
                or (counts.max(axis=1) > users).any()):
            raise ValueError(f"Inconsistent treatment counts for {label}")
        daily = counts.mean()
        total = daily.sum()
        totals.append((label, users.mean(), total))
        for group in classes:
            days = daily[list(group["drugs"])].sum()
            shares.append((group.get("label") or group["name"], label,
                           100 * days / total if total else np.nan))
    return (pd.DataFrame(totals, columns=["Coverage", "People/day", "Drug-days/day"]),
            pd.DataFrame(shares, columns=["Class", "Coverage", "Share (%)"])
            .pivot(index="Class", columns="Coverage", values="Share (%)")[list(SCOPES)])


def write_summary(handle: TextIO, frame: pd.DataFrame, classes: list[dict]) -> None:
    """Append the calibration-window counts to the existing report."""
    if "external_only_users" not in frame:
        return
    totals, shares = exposure_tables(frame, classes)
    handle.write("\nExternal treatment and antibiotic exposure (Stage 4A)\n")
    handle.write("Simulation counts in the calibration window, before world population scaling. "
                 "The coverage scenarios use drug-days. They do not estimate defined daily doses.\n")
    handle.write(totals.to_string(index=False, float_format=lambda x: f"{x:,.3f}") + "\n")
    handle.write("Ordinary includes shared courses. The final scenario excludes rifampicin and "
                 "antibiotics used solely for H. pylori eradication. Drug class shares (%) follow.\n")
    handle.write(shares.to_string(float_format=lambda x: f"{x:.4f}") + "\n")
    handle.write(f"Ordinary and external treatment together, mean users per day {frame.ordinary_and_external_users.mean():,.2f}\n")
    handle.write("Indication counts overlap. Toxicity deaths are concurrent with treatment, "
                 "without assignment to a particular drug.\n")
    for k, components in INDICATIONS.items():
        handle.write(f"{k}   starts {frame[k+'_treatment_starts'].sum():,}   "
                     f"mean users/day {frame[k+'_on_treatment'].mean():,.2f}   "
                     f"toxicity stops {frame[k+'_toxicity_stops'].sum():,}   "
                     f"toxicity deaths {frame[k+'_deaths_toxicity_during_treatment'].sum():,}\n")
        handle.write("  Drug-days   " + "   ".join(
            f"{d} {frame[k+'_drug_days_'+d].sum():,}" for d in components) + "\n")
    for group in ("symptomatic", "nonsevere"):
        key = group + "_recovered"
        n = frame[key].sum()
        for suffix in ("without_prescription", "without_exposure"):
            part = frame[f"{key}_{suffix}"].sum()
            display = f"{100*part/n:.2f}%" if n else "undefined"
            handle.write(f"{group} recoveries {suffix.replace('_', ' ')}   {part:,} / {n:,} ({display})\n")
    handle.write(f"Background deaths from the extra serious-illness check   "
                 f"{frame.deaths_background_excess_serious_illness.sum():,}\n")
