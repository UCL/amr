"""Validated 2022–25 acquisition cohort for the summary and Figures 13 and 16."""
from __future__ import annotations

from dataclasses import dataclass
import re
from typing import TextIO

import numpy as np
import pandas as pd

COLUMN = "episode_pathway_window"
TITLE = "Clinical pathways by organism and primary syndrome"
COUNTS = "Episode counts for Figures 13 and 16"
# The underlying counts were unchanged when the clinical figure was promoted.
LEGACY_COUNTS = "Episode counts for Figures 13 and S9"
SITES = ("Urinary", "Skin / soft tissue", "Respiratory", "Bloodstream / systemic",
         "Intra-abdominal", "CNS", "Gastrointestinal", "Genital / pelvic", "Bone / joint", "Other")
RESERVED = {"helicobacter_pylori", "mdr_mycobacterium_tuberculosis"}
# Matches genotype_epoch/pathways.rs. All totals are episode counts.
FIELDS = (
    "acquired",  # 0
    "symptomatic",  # 1
    "severe",  # 2
    "attended",  # 3
    "prescribed",  # 4
    "hospital_acquired",  # 5
    "admitted",  # 6
    "sepsis",  # 7
    "death_sepsis",  # 8
    "death_infection",  # 9
    "death_background",  # 10
    "death_toxicity",  # 11
    "open",  # 12
    "symptomatic_attended",  # 13
    "symptomatic_prescribed",  # 14
    "symptomatic_hospital_acquired",  # 15
    "symptomatic_admitted",  # 16
    "symptomatic_sepsis",  # 17
    "symptomatic_death_sepsis",  # 18
    "symptomatic_death_infection",  # 19
    "symptomatic_death_background",  # 20
    "symptomatic_death_toxicity",  # 21
    "symptomatic_open",  # 22
    "admitted_ordinary",  # 23
    "admitted_drug",  # 24
    "admitted_after_severe",  # 25
    "symptomatic_attended_prescribed",  # 26
)
WIDTH = 42 * len(SITES) * len(FIELDS)
INDEX = {key: i for i, key in enumerate(FIELDS)}
# Each column uses a separately named subset. The events need not be sequential.
SHARES = (
    ("Symptoms", "symptomatic", "acquired"),
    ("Severe", "severe", "symptomatic"),
    ("Care", "symptomatic_attended", "symptomatic"),
    ("Treated", "symptomatic_prescribed", "symptomatic"),
    ("Admitted", "symptomatic_admitted", "symptomatic_community"),
    ("Sepsis", "symptomatic_sepsis", "symptomatic"),
    ("Died", "symptomatic_deaths", "symptomatic"),
)
ANNUAL = ("acquired", "symptomatic", "severe", "attended", "prescribed",
          "hospital_acquired", "admitted", "sepsis", "deaths", "death_sepsis",
          "death_infection", "death_background", "death_toxicity", "open")


def count(row, key):
    if key == "symptomatic_community":
        return count(row, "symptomatic") - count(row, "symptomatic_hospital_acquired")
    if key in ("deaths", "symptomatic_deaths"):
        start = 8 if key == "deaths" else 18
        return row[..., start:start + 4].sum(axis=-1)
    if key == "clinical":
        return count(row, "symptomatic") + count(row, "sepsis") - count(row, "symptomatic_sepsis")
    return row[..., INDEX[key]]


def _validate(cells):
    if cells.shape != (42, 10, len(FIELDS)) or (cells < 0).any():
        raise ValueError("Invalid episode pathway counts")
    def c(key):
        return count(cells, key)

    n, sym, hosp = c("acquired"), c("symptomatic"), c("hospital_acquired")
    if (cells > n[..., None]).any() or any((
        (c("severe") > sym).any(),
        (c("admitted") + hosp > n).any(),
        (c("deaths") + c("open") > n).any(),
        (c("symptomatic_deaths") + c("symptomatic_open") > sym).any(),
        (c("deaths") - c("symptomatic_deaths") + c("open") - c("symptomatic_open") > n - sym).any(),
        (c("symptomatic_admitted") > c("symptomatic_community")).any(),
        (c("admitted") - c("symptomatic_admitted") > n - hosp - c("symptomatic_community")).any(),
        (c("admitted_ordinary") + c("admitted_drug") != c("symptomatic_admitted")).any(),
        (c("admitted_after_severe") > np.minimum(c("severe"), c("symptomatic_admitted"))).any(),
        (c("symptomatic_attended_prescribed") > np.minimum(c("symptomatic_attended"), c("symptomatic_prescribed"))).any(),
        (c("symptomatic_attended") + c("symptomatic_prescribed") - c("symptomatic_attended_prescribed") > sym).any(),
    )):
        raise ValueError("Inconsistent episode pathway denominators")
    for key in ("attended", "prescribed", "hospital_acquired", "admitted", "sepsis",
                "death_sepsis", "death_infection", "death_background", "death_toxicity", "open"):
        both = c("symptomatic_" + key)
        if (both > np.minimum(sym, c(key))).any() or (c(key) - both > n - sym).any():
            raise ValueError(f"Inconsistent episode pathway subset for {key}")


@dataclass
class Cohort:
    organisms: tuple[str, ...]
    cells: np.ndarray
    person_days: int
    world: int

    @property
    def years(self):
        return self.person_days / 365

    @property
    def active(self):
        return [i for i, name in enumerate(self.organisms) if name not in RESERVED]

    def __post_init__(self):
        if (len(set(self.organisms)) != 42 or len(self.organisms) != 42
                or not RESERVED.issubset(self.organisms) or self.person_days <= 0 or self.world <= 0
                or not all(re.fullmatch(r"[a-z][a-z0-9_.-]*", org) for org in self.organisms)):
            raise ValueError("Invalid organism or population in episode pathways")
        _validate(self.cells)
        if any(self.cells[self.organisms.index(k)].any() for k in RESERVED):
            raise ValueError("Reserved organisms have episode pathway events")

    def groups(self):
        yield "All organisms", self.cells.sum(axis=(0, 1))
        for i in self.active:
            yield self.organisms[i].replace("_", " "), self.cells[i].sum(axis=0)
        for i, site in enumerate(SITES):
            yield f"Site {i+1} {site}", self.cells[:, i].sum(axis=0)


def from_window(frame, organisms, world):
    from . import bloodstream as blood
    fields = ["time_step", "total_population", COLUMN, blood.COLUMN, blood.ORGANISM_EVENTS, *blood.EVENT_COLUMNS]
    window = frame.loc[frame.time_step.between(blood.FIRST_DAY, blood.LAST_DAY), fields]
    if window.time_step.tolist() != list(range(blood.FIRST_DAY, blood.LAST_DAY + 1)):
        return None
    if not window[COLUMN].iloc[:-1].eq("0;0").all():
        raise ValueError("Unexpected episode pathway values before the reporting day")
    population = window.total_population.to_numpy(dtype=float)
    if not np.isfinite(population).all() or (population < 0).any() or (population % 1 != 0).any():
        raise ValueError("Invalid episode pathway population")
    acquisitions, _ = blood.counts(window, organisms)
    vector = str(window[COLUMN].iloc[-1]).split(";")
    if len(vector) != WIDTH or not all(v.isascii() and v.isdecimal() and len(v) <= 16 for v in vector):
        raise ValueError("Invalid episode pathway vector")
    cells = np.asarray(vector, dtype=np.int64).reshape(42, 10, len(FIELDS))
    if not np.array_equal(cells[:, :, 0], acquisitions):
        raise ValueError("Episode pathway entries disagree with bloodstream cohort")
    return Cohort(tuple(organisms), cells, int(population.sum()), int(world))


def _percent(n, d):
    return f"{100*n/d:.2f}%" if d else "n/a"


def write_summary(handle: TextIO, frame: pd.DataFrame, organisms: list[str], world: int):
    if COLUMN not in frame:
        return
    cohort = from_window(frame, organisms, world)
    handle.write(f"\n{TITLE}\n")
    if cohort is None:
        handle.write("Unavailable without the complete 2022–2025 window.\n")
        return
    handle.write(
        "Incident episodes acquired during 2022–2025. Follow until clearance, death or window end.\n"
        "Ordinary symptoms and sepsis can occur separately. Care means at least one clinical contact.\n"
        "Treatment includes a new prescription or an existing drug linked to this episode.\n"
        "Admissions are first admissions after community acquisition. HA means acquired in hospital.\n"
        "Death is the person's cause during an episode. Concurrent infections can share an admission or death.\n"
        "Open episodes remain under observation at the cutoff. Events overlap. Do not add sites to organisms.\n"
        f"\nAnnual episodes in millions, scaled to {world:,} people. Open is an unscaled count.\n"
        "Death columns separate sepsis, other infection, background and drug toxicity.\n"
    )
    handle.write(f"{'Group':<46}" + "".join(f"{x:>12}" for x in
                 "Acquired Symptom Severe Care Treated HA Admitted Sepsis Deaths D-sepsis D-infect D-backgr D-toxicity Open".split()) + "\n")
    for label, row in cohort.groups():
        numbers = [count(row, k) * world / cohort.years / 1e6 for k in ANNUAL[:-1]]
        handle.write(f"{label:<46}" + "".join(f"{n:12.6g}" for n in numbers) + f"{count(row,'open'):12d}\n")
    handle.write(
        "\nRates per 100 person-years and clinical percentages\n"
        "Symptoms per acquisition. Severe, care, treated, sepsis and death per symptomatic episode.\n"
        "Admitted per symptomatic community acquisition. n/a means no denominator.\n"
    )
    handle.write(f"{'Group':<46}{'Acq/100':>12}{'Sym/100':>12}" +
                 "".join(f"{title:>12}" for title, _, _ in SHARES) + "\n")
    for label, row in cohort.groups():
        rates = [100 * count(row, k) / cohort.years for k in ("acquired", "symptomatic")]
        handle.write(f"{label:<46}" + "".join(f"{v:12.6g}" for v in rates)
                     + "".join(f"{_percent(count(row,n),count(row,d)):>12}" for _,n,d in SHARES) + "\n")
    # The joint table uses the same definitions as the two margins.
    handle.write("\nObserved organism and site pairs with acquisitions · annual millions and clinical percentages\n")
    handle.write(f"{'Organism and site':<60}" + "".join(f"{x:>12}" for x in
                 "Acquired Symptom Severe Care Treated HA Admitted Sepsis Deaths D-sepsis D-infect D-backgr D-toxicity".split())
                 + "".join(f"{title+'%':>12}" for title, _, _ in SHARES) + "\n")
    for b in cohort.active:
        for j, label in enumerate(SITES):
            row = cohort.cells[b,j]
            if not count(row, "acquired"):
                continue
            name = organisms[b].replace("_", " ") + " / " + label
            handle.write(f"{name:<60}" + "".join(
                f"{count(row, k) * world / cohort.years / 1e6:12.6g}" for k in ANNUAL[:-1])
                + "".join(f"{_percent(count(row,n),count(row,d)):>12}" for _,n,d in SHARES) + "\n")
    # A lossless cross-tab inside the same snapshot allows the paper renderer
    # to aggregate repeats without another pass over a multi-GB CSV.
    handle.write(f"\n{COUNTS}\n")
    handle.write(f"2022-2025 {cohort.person_days} {cohort.world}\n")
    handle.write("organism site " + " ".join(FIELDS) + "\n")
    for b, name in enumerate(organisms):
        for s, row in enumerate(cohort.cells[b], 1):
            handle.write(f"{name} {s} " + " ".join(map(str, row)) + "\n")
    return cohort


def parse_counts(lines):
    if not lines:
        return None
    lines = [l.strip() for l in lines if l.strip()]
    if (len(lines) != 423 or lines[0] not in (COUNTS, LEGACY_COUNTS) or
            not re.fullmatch(r"2022-2025 [0-9]{1,18} [0-9]{1,15}", lines[1]) or
            lines[2].split() != ["organism", "site", *FIELDS]):
        raise ValueError("Incomplete episode pathway section")
    _, days, world = lines[1].split()
    organisms = []
    rows = []
    for index, line in enumerate(lines[3:]):
        cells = line.split()
        if len(cells) != len(FIELDS)+2 or cells[1] != str(1+index%10):
            raise ValueError("Malformed episode pathway row")
        if index % 10 == 0:
            organisms.append(cells[0])
        if cells[0] != organisms[-1] or not all(re.fullmatch("[0-9]{1,16}", v) for v in cells[2:]):
            raise ValueError("Invalid episode pathway row")
        rows.append(cells[2:])
    return Cohort(tuple(organisms), np.array(rows, dtype=np.int64).reshape(42, 10, -1), int(days), int(world))
