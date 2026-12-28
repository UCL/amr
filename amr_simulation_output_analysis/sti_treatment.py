"""Stage 4B(i) totals for the 2022-25 observation window, schema 10."""
from __future__ import annotations

import re
from typing import TextIO

import pandas as pd

ORGANISMS = ("chlamydia_trachomatis", "neisseria_gonorrhoeae",
             "mycoplasma_genitalium", "treponema_pallidum")
COLUMNS = tuple("sti_window_" + name for name in ORGANISMS)
LAST_DAY = (2026 - 1930) * 365 - 1
# S58 order is part of the CSV contract, independent of pandas column order.
DRUGS = (
    "sulfanilamide", "penicillin_g", "ampicillin", "amoxicillin", "piperacillin",
    "ticarcillin", "cephalexin", "cefazolin", "cefuroxime", "ceftriaxone",
    "ceftazidime", "cefepime", "ceftaroline", "ceftolozane_tazobactam", "cefiderocol",
    "meropenem", "imipenem_c", "ertapenem", "aztreonam", "erythromycin",
    "azithromycin", "clarithromycin", "clindamycin", "gentamicin", "tobramycin",
    "amikacin", "ciprofloxacin", "levofloxacin", "moxifloxacin", "ofloxacin",
    "tetracycline", "doxycycline", "minocycline", "tigecycline", "vancomycin",
    "teicoplanin", "dalbavancin", "linezolid", "tedizolid", "daptomycin",
    "quinu_dalfo", "trim_sulf", "chloramphenicol", "nitrofurantoin", "fosfomycin",
    "retapamulin", "fusidic_a", "metronidazole", "fidaxomicin", "furazolidone",
    "rifampicin", "amoxicillin_clavulanate", "piperacillin_tazobactam", "ampicillin_sulbactam", "ticarcillin_clavulanate",
    "ceftazidime_avibactam", "meropenem_vaborbactam", "colistin", "flucloxacillin", "aztreonam_avibactam",
    "cefixime", "nalidixic_acid",
)
WIDTH = 33 + 3 * len(DRUGS)


def _percent(n, d) -> str:
    return f"{100*n/d:.2f}%" if d else "n/a"


def _counts(cell, name):
    parts = str(cell).split(";")
    if len(parts) != WIDTH or any(not re.fullmatch("[0-9]+", p) for p in parts):
        raise ValueError(f"Invalid 2022-25 STI observation vector for {name}")
    v = [int(p) for p in parts]
    if (v[9] or v[10] + v[11] > v[0] or v[2] > v[1] or v[4] > v[3]
            or max(v[1:7]+[v[20]]) > v[0] or sum(v[16:20]) != v[7]
            or max(v[8], v[30], v[31]) > v[7] or v[12] > v[14] or v[13] > v[15]
            or sum(v[22:29]) > sum(v[33:33+len(DRUGS)])):
        raise ValueError(f"Inconsistent 2022-25 STI counts for {name}")
    return v


def write_summary(handle: TextIO, frame: pd.DataFrame) -> None:
    if not any(name in frame for name in COLUMNS):
        return
    if not all(name in frame for name in COLUMNS):
        raise ValueError("Incomplete STI summary columns")
    window = frame.loc[frame["time_step"].between(LAST_DAY-1459, LAST_DAY)]
    if window["time_step"].tolist() != list(range(LAST_DAY-1459, LAST_DAY+1)):
        handle.write("\nSTI outcomes require the full 2022-25 window.\n")
        return
    handle.write("\nSTI outcomes and prescribing, 2022-2025 (Stage 4B)\n")
    handle.write("Incident episodes are followed through 2025. Open episodes are censored. "
                 "Counts are unscaled. Prevalence pools four year-end snapshots at ages 15-49.\n"
                 "Starts count new treatment links, including use of an existing drug for this episode. "
                 "Drug-days include treatment continuing after clearance. Incidental days cover only "
                 "the infection period. Shared indications overlap across organisms. "
                 "Deaths during infection can have another cause.\n")
    for organism, column in zip(ORGANISMS, COLUMNS):
        v = _counts(window[column].iloc[-1], organism)
        n = v[0]
        handle.write(f"\n{organism.replace('_', ' ').capitalize()}\n")
        handle.write(f"  Acquisitions {n:,}   under 15 {v[9]:,}   15-49 {v[11]:,}   "
                     f"50-64 {n - sum(v[9:12]):,}   65+ {v[10]:,}\n")
        handle.write(f"  Prevalence at 15-49   women {_percent(v[12],v[14])}   men {_percent(v[13],v[15])}\n")
        for i, label in [(1, "Symptomatic"), (2, "Prescribed for this episode"),
                         (3, "Identified"), (4, "Susceptibility result available"),
                         (5, "Ever in hospital during episode"), (6, "Sepsis"), (20, "Cleared")]:
            handle.write(f"  {label}   {v[i]:,}/{n:,}   {_percent(v[i],n)}\n")
        handle.write(f"  Treated among symptomatic {_percent(v[2],v[1])}   "
                     f"Susceptibility result among identified {_percent(v[4],v[3])}\n")
        handle.write(f"  Active episode-days including clearance day {v[21]:,}   "
                     f"Single administrations planned {v[29]:,}   Drug-triggered admissions {v[32]:,}\n")
        handle.write(f"  Deaths during active infection {v[7]:,}   concurrent infections {v[8]:,}   "
                     f"under 15 {v[30]:,}   septic with this organism {v[31]:,}\n"
                     f"  Causes   background {v[16]:,}   sepsis {v[17]:,}   other infection {v[18]:,}   toxicity {v[19]:,}\n")
        handle.write("  Course durations in days for links starting in the window   " +
                     "   ".join(f"{b} {v[i]:,}" for i,b in enumerate(
                         ("1", "2-3", "4-7", "8-14", "15-28", "29+", "censored"), 22)) + "\n")
        handle.write("  Drug                           Starts   Linked days   Incidental days   Linked share of all days for drug\n")
        for i, drug in enumerate(DRUGS):
            starts, days, incidental = (v[33+i+len(DRUGS)*j] for j in range(3))
            if starts or days or incidental:
                total = window[f"{drug}_currently_on_drug"].sum()
                if days > total:
                    raise ValueError(f"Linked days exceed all {drug} use")
                handle.write(f"  {drug:<30} {starts:>6,} {days:>13,} {incidental:>17,}   {_percent(days,total)}\n")
