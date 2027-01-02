"""Incident bone/joint episodes and attributed prescribing in the Full output window."""

from typing import TextIO

import pandas as pd

from .sti_treatment import DRUGS, LAST_DAY

COLUMN = "bone_joint_window"
BACTERIA = 42
WIDTH = 46 + BACTERIA + len(DRUGS)
BANDS = ("1-7", "8-14", "15-28", "29-42", "43-84", "85+")


def _counts(value):
    cells = str(value).split(";")
    if len(cells) != WIDTH or not all(n.isascii() and n.isdecimal() for n in cells):
        raise ValueError("Invalid bone and joint observation vector")
    v = [int(n) for n in cells]
    if (sum(v[46:88]) != v[0] or v[1] > min(v[0], v[2])
            or max(v[3:7]) > v[0] or sum(v[15:19]) != v[14]
            or sum(v[22:28]) > v[3] or sum(v[28:34]) > v[0]
            or sum(v[34:40]) + v[6] > v[0] or v[13] > v[11]
            or v[11] > v[12] or sum(v[88:]) != v[12]
            or sum(v[40:46]) + v[19] > v[14] + v[21]):
        raise ValueError("Inconsistent bone and joint observation counts")
    return v


def write_summary(handle: TextIO, frame: pd.DataFrame, organisms: list[str]) -> None:
    if COLUMN not in frame:
        return
    window = frame.loc[frame["time_step"].between(LAST_DAY - 1459, LAST_DAY),
                       ["time_step", "total_population", COLUMN]]
    if window.time_step.tolist() != list(range(LAST_DAY - 1459, LAST_DAY + 1)):
        handle.write("\nBone and joint outcomes require the complete 2022-25 window.\n")
        return
    v = _counts(window[COLUMN].iloc[-1])
    if len(organisms) != BACTERIA or v[46 + organisms.index("staphylococcus_aureus")] != v[1]:
        raise ValueError("Unexpected organism order for bone and joint observations")
    person_years = float(window.total_population.sum()) / 365

    def ratio(n, d, scale=100):
        return f"{n * scale / d:.2f}" + ("%" if scale == 100 else "") if d else "n/a"

    def distribution(label, offset):
        counts = v[offset:offset + len(BANDS)]
        detail = "   ".join(f"{band} {n:,}" for band, n in zip(BANDS, counts))
        handle.write(f"  {label} ({sum(counts):,})   {detail}\n")

    handle.write("\nBone and joint infections, 2022-2025 (Stage 4B(ii))\n")
    handle.write(f"  New episodes {v[0]:,}   per 100,000 person-years {ratio(v[0], person_years, 100000)}\n")
    handle.write(f"  S. aureus share of episodes {ratio(v[1], v[0])}   "
                 f"Bone/joint share of all S. aureus acquisitions {ratio(v[1], v[2])}\n")
    for name, count in zip(organisms, v[46:88]):
        if count:
            handle.write(f"    {name.replace('_', ' ').capitalize():<44} {count:>8,}\n")
    handle.write("  Follow-up ends at clearance, death or the end of 2025. "
                 "Hospital stays and deaths may have other causes.\n")
    handle.write(f"  Ever symptomatic {v[3]:,}   In hospital {v[4]:,}   Sepsis {v[5]:,}   "
                 f"Deaths {v[6]:,}   Still open {v[0]-v[6]-sum(v[34:40]):,}\n")
    handle.write("  First events by day since acquisition (day 1 includes acquisition). "
                 "Only observed events enter each distribution.\n")
    distribution("Symptom resolution", 22)
    distribution("Immune control", 28)
    distribution("Definitive clearance", 34)
    handle.write(f"  Losses of immune control {v[7]:,}   Symptom recurrences on linked treatment {v[8]:,}   "
                 f"Off treatment after exposure {v[9]:,}   Before linked treatment {v[10]:,}\n")
    handle.write("  Prescribing covers the whole window, including earlier infections. "
                 "Switches share one deadline. Courses for concurrent infections can overlap.\n")
    handle.write(f"  Planned courses {v[14]:,}   14 days {v[15]:,}   28 days {v[16]:,}   "
                 f"42 days {v[17]:,}   84 days {v[18]:,}   Ordinary stops used {v[21]:,}\n")
    handle.write(f"  Early plan interruptions {v[20]:,}   Courses still open at window end {v[19]:,}\n")
    distribution("Actual days on treatment for completed courses started in window", 40)
    handle.write(f"  Treated episode-days {v[11]:,}   Of which after clearance {v[13]:,}   "
                 f"Linked drug-days {v[12]:,}\n")
    for drug, n in zip(DRUGS, v[88:]):
        if n:
            handle.write(f"    {drug:<36} {n:>9,} drug-days\n")
