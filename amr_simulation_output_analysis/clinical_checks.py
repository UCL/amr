"""Clinical review prompts. None of the percentage thresholds proves impossibility."""
from __future__ import annotations

import csv
import logging
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

if __package__:
    from . import diagnostic_testing, episode_pathways as ep, hospital_use, parse_calibration
else:
    import diagnostic_testing
    import episode_pathways as ep
    import hospital_use
    import parse_calibration

MIN_EPISODES = 1000
FOCAL = ("Urinary", "Skin / soft tissue", "Respiratory")
ADMISSION_LIMITS = (60, 20, 30, 15, 20)  # in hospital_use.CHECKS order


@dataclass(frozen=True)
class Check:
    area: str
    status: str
    detail: str


def diagnostic_check(window):
    """Use the same contact counts and consistency tests as S5. No inference from timing alone."""
    if diagnostic_testing.COLUMN not in window:
        return "Pending | No contact counts. Review S5 and individual decisions."
    try:
        a = diagnostic_testing.decode(window).loc["All sites"]
    except ValueError:
        logging.getLogger(__name__).debug("Invalid diagnostic contact counts", exc_info=True)
        return "Invalid | " + parse_calibration.INVALID_CONTACTS
    starts = int(a.id_only + a.ast_known)
    reports = int(a.before + a.on + a.after)
    if not starts or not reports:
        return "Review | No targeted starts or no reported panels. Check coverage."
    return (f"Checked | AST available at {a.ast_known:,}/{starts:,} first targeted starts "
            f"({100*a.ast_known/starts:.1f}%). {100*a.after/reports:.1f}% of results arrived after clearance. "
            "Counts reconcile. Identification alone can support a targeted start.")


def first_day_counts(path: Path, run_id: str):
    """Optional infection journey sample. Measure the first review after acquisition.

    The review is after the sepsis draw but before prescribing, recovery or
    death that day. End-of-day flags would miss some of these events.
    """
    eligible, septic = Counter(), Counter()
    seen = set()
    required = {"schema", "run_id", "journey_id", "bacterium", "syndrome", "acquisition_day",
                "step", "day", "sepsis_at_review"}
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if not required <= set(reader.fieldnames or []):
            raise ValueError("Expected infection journey columns including sepsis_at_review.")
        for row in reader:
            if (row["schema"] != "v3.5" or not row["run_id"].isdigit()
                    or not run_id.isdigit() or int(row["run_id"]) != int(run_id)):
                raise ValueError("Journey schema or run ID differs from the selected snapshot.")
            day = int(row["acquisition_day"])
            if not diagnostic_testing.FIRST_DAY <= day < diagnostic_testing.LAST_DAY or int(row["day"]) != 1:
                continue
            if int(row["step"]) != day + 1 or row["journey_id"] in seen:
                raise ValueError("Duplicate or inconsistent first review in journey sample.")
            seen.add(row["journey_id"])
            if row["syndrome"] not in {"1", "2", "3"} or not row["sepsis_at_review"]:
                continue
            if row["sepsis_at_review"] not in {"0", "1"}:
                raise ValueError("Invalid sepsis_at_review flag.")
            key = row["bacterium"].lower().replace("_", " ")
            eligible[key] += 1
            septic[key] += int(row["sepsis_at_review"])
    return eligible, septic


def _screen(label, n, d, warning, hold, *, minimum=MIN_EPISODES):
    if not d or d < minimum:
        return Check(label, "Limited", f"{n:,}/{d:,} eligible. Too few for a percentage decision.")
    pct = 100 * n / d
    status = "Hold" if pct > hold else "Review" if pct > warning else "Clear"
    return Check(label, status, f"{n:,}/{d:,} ({pct:.2f}%). Review above {warning:g}%, hold above {hold:g}%.")


def _sepsis(cohort, sample):
    # Keep the primary site even after later bloodstream involvement.
    cells = cohort.cells[:, [ep.SITES.index(site) for site in FOCAL]].sum(axis=1)
    tested, small = 0, 0
    for i in cohort.active:
        name = cohort.organisms[i].replace("_", " ")
        n = int(ep.count(cells[i], "acquired"))
        sepsis = int(ep.count(cells[i], "sepsis"))
        if n >= MIN_EPISODES:
            tested += 1
            check = _screen("Ever septic · " + name, sepsis, n, 70, 90)
            if check.status != "Clear":
                yield check
        elif n:
            small += 1
        total = cohort.cells[i].sum(axis=0)
        cases = int(ep.count(total, "acquired"))
        if cases >= 100_000 and not ep.count(total, "sepsis"):
            yield Check("Zero sepsis · " + name, "Review",
                        f"None in {cases:,} acquisitions across all sites. Check the intended disease spectrum. "
                        "A person's death with sepsis can also involve a concurrent infection.")
    yield Check("Sepsis coverage", "Checked" if tested else "Limited",
                f"{tested} organisms with at least {MIN_EPISODES:,} primary urinary, skin or respiratory "
                f"acquisitions combined. {small} smaller nonempty groups set aside.")
    if sample is None or not sample[0]:
        yield Check("First opportunity", "Pending",
                    "Needs day 1 at review in a matched journey sample. Sepsis can first occur the day "
                    "after acquisition. The snapshot only records whether an episode was ever septic.")
    else:
        eligible, septic = sample
        for name in sorted(eligible):
            yield _screen("First review · " + name, septic[name], eligible[name], 25, 50)


def _clinical(cohort, measures):
    checks = dict(zip((c.label for c in hospital_use.CHECKS), hospital_use.measurements(cohort)))
    for check, limit in zip(hospital_use.CHECKS, ADMISSION_LIMITS, strict=True):
        n, d = checks[check.label]
        yield _screen(check.label, n, d, check.reference.upper, limit)

    clinical = {m.name: m for m in measures if m.panel == "13 clinical"}
    for illness, admission in (("Urinary · all organisms", "Urinary · admission"),
                               ("Shigella · GI", "Shigella spp. · admission"),
                               ("Campylobacter · GI", "Campylobacter jejuni · admission")):
        m = clinical[illness]
        upper = next(c.reference.upper for c in hospital_use.CHECKS if c.label == admission)
        n, d = checks[admission]
        if d < MIN_EPISODES or m.value is None:
            yield Check("Mild disease · " + illness, "Limited", "Insufficient data for the joint check.")
            continue
        if m.value < m.low / 2 and 100*n/d > 2*upper:
            yield Check("Mild disease · " + illness, "Hold",
                        f"{m.value:.3g} symptomatic episodes per 100 person-years, below half of {m.low:.3g}. "
                        f"Admission {100*n/d:.1f}% exceeds twice {upper:g}%. Review the mix of mild and severe illness.")
    gas = cohort.cells[cohort.organisms.index("streptococcus_pyogenes"), ep.SITES.index("Respiratory")]
    symptomatic = int(ep.count(gas, "symptomatic"))
    rate = symptomatic * cohort.world / cohort.years / 1e6
    septic = int(ep.count(gas, "symptomatic_sepsis"))
    yield Check("Group A streptococci", "Review" if (not symptomatic or septic * 2 > symptomatic) else "Pending",
                f"{rate:.2f} million symptomatic respiratory episodes per year across all ages. "
                f"Sepsis in {septic:,}/{symptomatic:,}. Compare the scope of pharyngitis, case mix and deaths.")


def site_groups(cohort):
    """Every observed organism/site combination, in descending symptomatic volume within site."""
    for site, label in enumerate(ep.SITES):
        rows = [(cohort.organisms[b].replace("_", " "), cohort.cells[b, site]) for b in cohort.active
                if ep.count(cohort.cells[b, site], "acquired")]
        for name, row in sorted(rows, key=lambda item: -int(ep.count(item[1], "symptomatic"))):
            yield label, name, row


def site_flags(site, row):
    """Highlight majority outcomes for review only. Use the appropriate denominator for each."""
    if site not in FOCAL and site != "Gastrointestinal":
        return []
    flags = []
    for label, numerator, denominator in (
        ("severe", "severe", "symptomatic"),
        ("sepsis", "symptomatic_sepsis", "symptomatic"),
        ("admission", "symptomatic_admitted", "symptomatic_community"),
    ):
        eligible = int(ep.count(row, denominator))
        if eligible >= MIN_EPISODES and 2 * int(ep.count(row, numerator)) >= eligible:
            flags.append(label)
    return flags


def checks(run, score, sample=None):
    cohort = run["episode_pathways"]
    yield from _sepsis(cohort, sample)
    yield from _clinical(cohort, score.measures)
    flagged = sum(bool(site_flags(site, row)) for site, _, row in site_groups(cohort))
    yield Check("Symptomatic illness by site", "Review" if flagged else "Checked",
                f"{flagged} organism and site combinations reached 50% for severe symptoms, sepsis "
                "or admission in the four screening sites. See the site tables. This is a review prompt only.")
    text = run.get("diagnostic_check", "Pending | No decision counts in this snapshot. Check S5.")
    status, _, detail = text.partition(" | ")
    if status not in {"Checked", "Pending", "Review", "Invalid"}:
        status, detail = "Invalid", "Malformed diagnostic summary."
    yield Check("Diagnostic contacts", status, detail)
    yield Check("Treatment decisions", "Pending",
                "Audit new starts, reserve eligibility, result timing, exceptions, repeat courses and "
                "treatment response from journeys and controlled comparisons. An order, delayed result "
                "or continuing course alone does not establish an error.")
    for axis, name in enumerate(("Between classes within bacteria", "Between bacteria within classes")):
        pairs = [p for p in score.patterns if p.axis == axis]
        known = [p for p in pairs if p.high.value is not None and p.low.value is not None]
        positive = sum(p.high.value > p.low.value for p in known)
        state = ("Limited" if len(known) < len(pairs) else
                 "Hold" if 2*positive <= len(pairs) else "Clear")
        yield Check(name, state, f"{positive}/{len(known)} observed contrasts ordered as expected. "
                    f"{len(pairs)-len(known)} missing. Review a flat or predominantly reversed pattern.")
    extreme = [m for m in score.measures if m.pair and m.value is not None
               and max(m.low - m.value, m.value - m.high) > 20]
    yield Check("Resistance outliers", "Review" if extreme else "Clear",
                f"{len(extreme)} comparisons over 20 percentage points outside the range. "
                "Review exposure, reference quality and the difference between stored resistance and laboratory results.")
    for m in sorted(extreme, key=lambda x: max(x.low-x.value, x.value-x.high), reverse=True):
        yield Check("Outlier · " + m.name, "Review", f"{m.value:.2f}% vs {m.low:g}–{m.high:g}%.")
