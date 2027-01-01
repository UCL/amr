"""Fixed Stage 5B Paper 1 comparisons, evaluated separately for each V3 run.

The scoring inputs are small parsed snapshots. No fitting, sampling or
simulation is performed. A missing endpoint never changes another weight.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, replace
import hashlib
from itertools import combinations
import json
from math import fsum, isfinite, sqrt
from pathlib import Path

import pandas as pd

if __package__:
    from . import carriage, episode_pathways as ep, hospital_use, pathway_figures, reviewed_targets
    from .calibration_target_ranges import load_reference_ranges, normalize_target_key
    from .report_inputs import MANIFEST_SHA256, load_report_inputs
else:
    import carriage, episode_pathways as ep, hospital_use, pathway_figures, reviewed_targets
    from calibration_target_ranges import load_reference_ranges, normalize_target_key
    from report_inputs import MANIFEST_SHA256, load_report_inputs

VERSION = "paper-5B-v2"
REFERENCE = Path(__file__).resolve().parents[1] / "data/v3/paper_calibration_reference.json"
# Commit the measurement layout alongside a revised scoring definition.
# A new run or new estimates with the same definition keep this digest.
REFERENCE_LAYOUT_SHA256 = "5764fb0a73aea10230eec51519c5af3ace0f39fd24a6edf43a900773594f7d95"


def reference_layout(data):
    """Fingerprint a complete reference's score definition and measurement names."""
    fields = [data["version"], data["signature"], sorted(data["values"])]
    return hashlib.sha256(json.dumps(fields).encode()).hexdigest()


RES, USE, MORT, INC, CLIN, CARR = (
    "Resistance", "Antibiotic use", "Infection mortality", "Infection incidence",
    "Severity and hospitalisation", "Carriage",
)
WEIGHTS = {RES: 20, USE: 20, MORT: 20, INC: 15, CLIN: 20, CARR: 5}
# Avoid scoring mortality-derived volumes and the four organisms judged
# through their corresponding clinical comparison. The all-site E. coli
# estimate also includes non-urinary and non-diarrhoeal disease.
INDIRECT = frozenset({
    "acinetobacter baumannii", "citrobacter spp.", "enterobacter cloacae",
    "enterobacter spp.", "enterococcus faecium", "morganella spp.",
    "pseudomonas aeruginosa", "serratia spp.",
})
CLINICAL_ONLY = frozenset({
    "shigella spp.", "campylobacter jejuni", "salmonella enterica serovar typhi",
    "invasive non-typhoidal salmonella spp.",
})


class Incomplete(ValueError):
    """The frozen set of comparisons cannot be reconstructed."""


@dataclass(frozen=True)
class Measure:
    domain: str
    panel: str
    name: str
    value: float | None
    centre: float
    low: float
    high: float
    weight: float
    # Only Figure 2 has two axes over which to compare ordering.
    pair: tuple[str, str] | None = None
    # Original Figure 2 half-width before clipping to 0–100%.
    half_width_pp: float | None = None

    def __post_init__(self):
        if not 0 <= self.low <= self.centre <= self.high or not isfinite(self.high):
            raise Incomplete(f"Invalid estimate or range for {self.key}")
        if self.pair is not None:
            if self.half_width_pp is None or not isfinite(self.half_width_pp) or self.half_width_pp <= 0:
                raise Incomplete(f"Invalid Figure 2 half-width for {self.key}")

    @property
    def key(self):
        return self.panel + " | " + self.name

    def points(self):
        """Give 70% of the weight to range agreement and 30% to proximity."""
        x = self.value
        if x is None:
            return None
        if not isfinite(x) or x < 0 or (self.pair and x > 100):
            raise Incomplete(f"Invalid measurement for {self.key}")
        if x == self.centre:
            return self.weight
        if self.low <= x <= self.high:
            agreement = 1.
            # Use the distance to the bound on the observed side. An estimate
            # equal to a bound (e.g. zero) is handled by the exact match above.
            width = self.half_width_pp if self.pair else (
                self.centre - self.low if x < self.centre else self.high - self.centre
            )
            proximity = max(0., 1. - abs(x - self.centre) / width)
        else:
            proximity = 0.
            if self.pair:
                agreement = 1 / (1 + max(self.low - x, x - self.high) / 10)
            else:
                agreement = x / self.low if x < self.low else self.high / x
        return self.weight * (0.70 * agreement + 0.30 * proximity)


@dataclass(frozen=True)
class Contrast:
    low: Measure
    high: Measure
    axis: int
    weight: float

    @property
    def key(self):
        return self.low.key + " < " + self.high.key

    @property
    def domain(self):
        return RES

    def points(self):
        if self.high.value is None or self.low.value is None:
            return None
        gap = self.high.low - self.low.high
        return self.weight * min(1., max(0., (self.high.value - self.low.value) / gap))


def contrasts(measures):
    """Two points per axis, shared equally by groups and then by pairs."""
    for axis in (0, 1):
        groups = defaultdict(list)
        for m in measures:
            if m.pair:
                groups[m.pair[axis]].append(m)
        eligible = defaultdict(list)
        for key, group in groups.items():
            for a, b in combinations(sorted(group, key=lambda t: t.low), 2):
                # Repeating-decimal class means can differ in their final bit.
                if b.low - a.high > 1e-9:
                    eligible[key].append((a, b))
        for pairs in eligible.values():
            for a, b in pairs:
                yield Contrast(a, b, axis, 2 / len(eligible) / len(pairs))


def _observations(frame, name, column):
    if name not in frame or column not in frame:
        return {}
    keys = frame[name].map(normalize_target_key)
    if not keys.is_unique:
        raise Incomplete(f"Duplicate rows for {column}")
    return dict(zip(keys, frame[column]))


def _number(value):
    return None if pd.isna(value) else float(value)


def _ratio(n, d):
    return 100 * n / d if d else None


def measurements(run):
    """Use the same class means, denominators, and ranges as the paper figures."""
    if __package__:
        from . import make_paper_tables as paper
    else:
        import make_paper_tables as paper
    meta = run["meta"]
    if (not reviewed_targets.enabled(run) or meta.get("reference_manifest_sha256") != MANIFEST_SHA256
            or str(meta.get("target_year")) != "2025"):
        raise Incomplete("Requires the verified V3 2022–2025 baseline snapshot.")
    for field in ("episode_pathways", "antibiotic_use", "hospital_use", "carriage_review"):
        if not run.get(field):
            raise Incomplete("Missing snapshot section " + field)
    cohort = run["episode_pathways"]
    exposure = run["antibiotic_use"]
    if cohort.person_days != exposure["total_population"] or cohort.world != 8_200_000_000:
        raise Incomplete("The calibration population denominators disagree.")
    if meta.get("scoped_death_observation_window", "2022-2025; baseline policy 0.") != "2022-2025; baseline policy 0.":
        raise Incomplete("Unexpected observation window.")
    ranges = reviewed_targets.display_register(carriage.reviewed_registry(load_reference_ranges(load_report_inputs())))
    register = {(r.target_family, normalize_target_key(r.target_key)): r for r in ranges.itertuples()}
    entries = []

    def add(domain, panel, name, value, centre, low, high, weight, pair=None, half_width_pp=None):
        entries.append(Measure(domain, panel, name, _number(value), float(centre),
                               float(low), float(high), weight, pair, half_width_pp))

    def registered(domain, panel, family, observations, budget, *, root=False, scale=1., exclude=(), context=()):
        refs = [(k, r) for (f, k), r in register.items() if f == family and k not in exclude]
        weights = [0. if k in context else sqrt(r.central_value) if root else 1. for k, r in refs]
        total = fsum(weights)
        for (key, r), weight in zip(refs, weights):
            add(domain, panel, r.target_key, observations.get(key), scale*r.central_value,
                scale*r.plausible_lower, scale*r.plausible_upper, budget * weight / total)

    def headline(domain, key, name, value, weight):
        r = register["headline", key]
        add(domain, "1", name, value, r.central_value, r.plausible_lower, r.plausible_upper, weight)

    deaths = _observations(run["infection_deaths_by_region"], "Region", "Simulated deaths (window)")
    annual = cohort.world / cohort.years / 1e6
    headline(MORT, "infection_deaths_millions", "Deaths (million/year)",
             None if "total" not in deaths else deaths["total"] * annual, 8)
    headline(USE, "people_on_antibiotics_millions", "Daily users (million)",
             exposure["currently_taking_drug_count"] * cohort.world / cohort.person_days / 1e6, 8)
    days = run.get("acquisition_days")
    headline(INC, "annual_infection_incidence_percent", "Acquisition days per 100 person-years",
             None if days is None else 100 * days / cohort.years, 0)
    metrics = hospital_use.measures(run["hospital_use"], exposure, cohort.world)
    for name, value, ref in metrics:
        if ref is hospital_use.SEPSIS_MILLIONS:
            add(CLIN, "1", name, value, ref.point, ref.lower, ref.upper, 5)
        elif ref is hospital_use.ADMISSIONS or ref is hospital_use.OCCUPANCY:
            add(CLIN, "16", name, value, ref.point, ref.lower, ref.upper, 2)
        elif ref is hospital_use.TREATED or ref is hospital_use.MULTIPLE:
            add(USE, "16", name, value, ref.point, ref.lower, ref.upper, 2)
    # The comparisons use modelled 2022–25 drug-days across all indications.
    classes = _observations(run["drug_class_share"], "Class", "Share 2022-2025 (%)")
    if "quinolones (j01m)" in classes:
        classes["quinolones/fluoroquinolones (j01m)"] = classes.pop("quinolones (j01m)")
    registered(USE, "3", "drug_class_share", classes, 8, root=True)
    reserved = {k.replace("_", " ") for k in ep.RESERVED}
    registered(MORT, "4", "infection_deaths",
               _observations(run["bacteria_mortality"], "Bacteria", "Deaths simulation (millions)"),
               12, root=True, exclude=reserved)
    registered(CARR, "5", "carriage",
               _observations(run["bacteria_infections"], "Bacteria", "Carriage simulation (%)"),
               5, scale=100)
    acquired, hospital = {}, {}
    for i in cohort.active:
        name = cohort.organisms[i].replace("_", " ")
        row = cohort.cells[i].sum(axis=0)
        n = int(ep.count(row, "acquired"))
        acquired[name] = 100 * n / cohort.years
        hospital[name] = _ratio(int(ep.count(row, "hospital_acquired")), n)
    registered(INC, "13", "infection_incidence", acquired, 5, root=True, scale=100,
               exclude=reserved, context=INDIRECT | CLINICAL_ONLY)
    registered(CLIN, "16 hospital", "hospital_acquisition", hospital, 2)
    for key, label, values, centre, bounds in pathway_figures.comparisons([cohort]):
        weight = {"sgi": 4/3, "cgi": 4/3, "egi": 4/3, "uti": 4, "typhi": 1, "invasive": 1}[key]
        if key == "egi":
            bounds = pathway_figures.ECOLI_GI_RANGE
        add(INC, "13 clinical", label, values[0], centre, *bounds, weight)
    for check, (n, d) in zip(hospital_use.CHECKS, hospital_use.measurements(cohort)):
        weight = 0 if check.organism else 3  # two extra clinical screens, no double counting
        ref = check.reference
        add(CLIN, "16 clinical", check.label, _ratio(n, d), ref.point, ref.lower, ref.upper, weight)

    cells = paper._f2_class_comparisons([run], paper.FIGURE2_SUMMARY_MODE)
    if cells.empty or "target" not in cells:
        raise Incomplete("Missing Figure 2 comparisons.")
    parts, _ = paper._f2_part_organisms(cells.Bacteria.unique().tolist())
    panel = {name: part for part, names in parts.items() for name in names}
    target = cells.dropna(subset=["target"])
    n_bacteria = target.Bacteria.nunique()
    for organism, group in target.groupby("Bacteria"):
        for r in group.itertuples():
            pair = (organism, r.Class)
            # A partial set of measured drugs would change the meaning of this
            # class average. Partial *reference* coverage is allowed by Figure 2.
            value = r.sim if r.simulated_drugs == r.eligible_drugs else None
            add(RES, panel[organism], " · ".join(pair), value, r.target, r.target_lo, r.target_hi,
                16 / n_bacteria / len(group), pair, float(r.half_width_pp))
    return entries


@dataclass
class Score:
    run_id: str
    measures: list[Measure]
    patterns: list[Contrast]

    @property
    def terms(self):
        return [m for m in self.measures if m.weight] + self.patterns

    def total(self, domain=None):
        values = [m.points() for m in self.terms if domain is None or domain == m.domain]
        return None if None in values else fsum(values)

    @property
    def signature(self):
        # Compare only like-for-like reference definitions. Ignore round-off
        # from computing class means on different analysis platforms.
        spec = sorted((m.key, m.domain, round(m.centre, 9), round(m.low, 9), round(m.high, 9),
                       m.half_width_pp, round(m.weight, 10))
                      for m in self.measures if m.weight)
        return hashlib.sha256(json.dumps(spec, ensure_ascii=True).encode()).hexdigest()

    def as_reference(self):
        if self.total() is None:
            raise Incomplete("An incomplete run cannot become the reference.")
        return dict(version=VERSION, run_id=self.run_id, signature=self.signature,
                    values={m.key: m.value for m in self.measures if m.weight})

    def with_reference(self, data):
        if data["version"] != VERSION or data["signature"] != self.signature:
            raise Incomplete("Reference estimates, coverage or weights differ.")
        values = data["values"]
        if set(values) != {m.key for m in self.measures if m.weight}:
            raise Incomplete("The reference has different measurements.")
        baseline = [replace(m, value=float(values[m.key]) if m.weight else None)
                    for m in self.measures]
        return build(str(data["run_id"]), baseline)


def build(run_id, entries):
    scored = [m for m in entries if m.weight]
    patterns = list(contrasts(scored))
    result = Score(run_id, entries, patterns)
    if len({m.key for m in scored}) != 675 or len(scored) != 675 or len(patterns) != 589:
        raise Incomplete("Expected 675 unique measurements and 589 resistance contrasts. "
                         f"Found {len(scored)} measurements and {len(patterns)} contrasts.")
    for m in entries:
        m.points()
    for domain, weight in WEIGHTS.items():
        if abs(fsum(t.weight for t in result.terms if t.domain == domain) - weight) > 1e-8:
            raise Incomplete(f"Unexpected weight for {domain}")
    return result


def calculate(run):
    meta = run["meta"]
    return build(meta.get("scoped_death_artifact_id", meta["run_id"]), measurements(run))


def discrepancies(score, baseline=None):
    """Lost points or signed gains for every term, including pairwise contrasts."""
    previous = {} if baseline is None else {m.key: m for m in baseline.terms}
    if baseline is not None and (baseline.signature != score.signature or
                                 previous.keys() != {m.key for m in score.terms}):
        raise Incomplete("The runs do not have the same score definition.")
    output = []
    for m in score.terms:
        pts = m.points()
        prior = previous[m.key].points() if previous else m.weight
        if pts is None or prior is None:
            continue
        delta = prior - pts if baseline is None else pts - prior
        if abs(delta) > 1e-12:
            output.append((delta, m, previous.get(m.key)))
    return sorted(output, key=lambda item: (-item[0], item[1].key))
