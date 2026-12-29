"""Stage 4C(ii). Bloodstream involvement among incident infections in 2022–25."""
from typing import TextIO

import numpy as np
import pandas as pd

from .sti_treatment import LAST_DAY

FIRST_DAY = LAST_DAY - 1459
COLUMN = "bloodstream_window"
ORGANISM_EVENTS = "infection_acquisition_events_by_bacteria"
SITES = ("UTI", "Skin", "Resp", "Primary", "Abd", "CNS", "GI", "Genital", "Bone", "Other")
EVENT_COLUMNS = tuple(f"syndrome_{site}_infection_acquisition_events" for site in range(1, 11))
PRIMARY = 3  # zero-based site 4
BACTERIA = 42
RESERVED = {"helicobacter_pylori", "mdr_mycobacterium_tuberculosis"}
SALMONELLA = {
    "salmonella_enterica_serovar_typhi",
    "salmonella_enterica_serovar_paratyphi_a",
    "invasive_non-typhoidal_salmonella_spp.",
}


def _vector(value, length):
    cells = str(value).split(";")
    if len(cells) != length or not all(c.isascii() and c.isdecimal() for c in cells):
        raise ValueError("Invalid bloodstream or infection acquisition vector")
    return np.array(cells, dtype=np.int64)


def counts(window: pd.DataFrame, organisms: list[str]):
    """Validate both margins against independently accumulated daily events."""
    if (len(set(organisms)) != BACTERIA or len(organisms) != BACTERIA
            or not RESERVED.issubset(organisms) or not SALMONELLA.issubset(organisms)
            or organisms[5] != "escherichia_coli" or organisms[13] != "staphylococcus_aureus"):
        raise ValueError("Unexpected organism order for bloodstream observations")
    cells = _vector(window[COLUMN].iloc[-1], BACTERIA * len(SITES) * 2)
    pairs = cells.reshape(BACTERIA, len(SITES), 2)
    episodes, involved = pairs[:, :, 0], pairs[:, :, 1]
    if (np.any(involved > episodes)
            or np.any(episodes[:, PRIMARY] != involved[:, PRIMARY])
            or any(episodes[organisms.index(k)].any() for k in RESERVED)):
        raise ValueError("Inconsistent primary or secondary bloodstream counts")
    daily = window[list(EVENT_COLUMNS)].to_numpy(dtype=float)
    if (not np.isfinite(daily).all() or (daily < 0).any() or (daily % 1 != 0).any()
            or not np.array_equal(episodes.sum(axis=0), daily.sum(axis=0))):
        raise ValueError("Bloodstream cohort differs from syndrome acquisitions")
    by_organism = np.stack([_vector(x, BACTERIA) for x in window[ORGANISM_EVENTS]])
    if (not np.array_equal(episodes.sum(axis=1), by_organism.sum(axis=0))
            or not np.array_equal(daily.sum(axis=1), by_organism.sum(axis=1))):
        raise ValueError("Bloodstream cohort differs from organism acquisitions")
    return episodes, involved


def _share(n, d):
    return f"{100 * n / d:.2f}%" if d else "n/a"


def write_summary(handle: TextIO, frame: pd.DataFrame, organisms: list[str]) -> None:
    if COLUMN not in frame:
        return
    fields = ["time_step", "total_population", COLUMN, ORGANISM_EVENTS, *EVENT_COLUMNS]
    window = frame.loc[frame.time_step.between(FIRST_DAY, LAST_DAY), fields]
    if window.time_step.tolist() != list(range(FIRST_DAY, LAST_DAY + 1)):
        handle.write("\nBloodstream involvement requires the complete 2022–2025 window.\n")
        return
    episodes, involved = counts(window, organisms)
    population = window.total_population.to_numpy(dtype=float)
    if not np.isfinite(population).all() or (population < 0).any() or population.sum() <= 0:
        raise ValueError("Invalid population denominator for bloodstream observations")
    years = population.sum() / 365
    active = [i for i, name in enumerate(organisms) if name not in RESERVED]
    active.sort(key=lambda i: -int(involved[i].sum()))
    salmonella = [i for i in active if organisms[i] in SALMONELLA]
    groups = [
        ("ALL", episodes.sum(axis=0), involved.sum(axis=0)),
        ("Salmonella (three groups)", episodes[salmonella].sum(axis=0), involved[salmonella].sum(axis=0)),
    ]
    groups.extend((organisms[i].replace("_", " "), episodes[i], involved[i]) for i in active)

    def line(text):
        handle.write(text + "\n")

    line("\nBloodstream involvement among infections acquired in 2022–2025")
    line(f"Observed through the end of 2025 across {years:,.2f} person-years. "
         "Later acquisitions have shorter follow-up.")
    line("Each episode contributes once, whether or not recognised clinically. "
         "Return of blood involvement in the same infection adds no new case.")
    line("Primary includes systemic proxies for enteric fever and invasive non-typhoidal Salmonella. "
         "The Salmonella subtotal is included in ALL.")
    line("Counts are simulated infections. Rates are per 100,000 person-years.")
    line(f"{'Organism':<42}{'Primary':>11}{'Secondary':>11}{'Total':>11}"
         f"{'Primary rate':>15}{'Secondary rate':>17}{'Total rate':>14}")
    for name, _, blood in groups:
        primary, total = int(blood[PRIMARY]), int(blood.sum())
        secondary = total - primary
        line(f"{name:<42}{primary:>11,}{secondary:>11,}{total:>11,}"
             f"{primary * 1e5 / years:>15,.3f}{secondary * 1e5 / years:>17,.3f}"
             f"{total * 1e5 / years:>14,.3f}")

    line("\nPrimary site as a percentage of all infections with bloodstream involvement in each row")
    line("Primary is site 4. The remaining sites are the original foci of secondary spread.")
    line(f"{'Organism':<42}" + "".join(f"{name:>9}" for name in SITES))
    for name, _, blood in groups:
        total = int(blood.sum())
        line(f"{name:<42}" + "".join(f"{_share(n, total):>9}" for n in blood))

    line("\nSecondary spread among infections starting at each site")
    line("Each denominator here is all acquisitions at that site, including asymptomatic infections.")
    for name, acquired, blood in groups:
        parts = [f"{site} {n:,}/{d:,} ({_share(n, d)})"
                 for j, (site, n, d) in enumerate(zip(SITES, blood, acquired))
                 if j != PRIMARY and d]
        if parts:
            line(f"{name:<42}" + "   ".join(parts))
    line("")
