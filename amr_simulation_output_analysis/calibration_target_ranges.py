"""Versioned historical calibration ranges and reviewed Paper 1 estimates."""

from __future__ import annotations

import argparse
import math
from datetime import date
from pathlib import Path
from typing import BinaryIO, Mapping, NamedTuple

import pandas as pd

if __package__:
    from .target_references import SOURCES
else:
    from target_references import SOURCES


VERSION = "calibration-target-ranges-v1"
TARGET_YEAR = 2025
FIELDNAMES = [
    "target_set_version", "target_family", "target_key", "target_label",
    "target_year", "central_value", "plausible_lower", "plausible_upper",
    "unit", "interval_kind", "provenance_class", "source_id",
    "source_url_or_doi", "range_method", "rationale", "last_reviewed",
]
FAMILIES = {"headline", "drug_class_share", "infection_incidence", "carriage", "infection_deaths"}
UNITS = {"millions", "percent", "proportion"}
INTERVAL_KINDS = {"published_uncertainty_range", "derived_plausible_range", "expert_plausible_range", "design_constraint"}
PROVENANCE_CLASSES = {"published_source_range", "source_informed_transformed", "expert_best_guess_placeholder", "structural_design"}


def normalize_target_key(value: object) -> str:
    key = " ".join(str(value).strip().casefold().split())
    return key[:-2].rstrip() if key.endswith(" *") else key


def load_reference_ranges(references) -> pd.DataFrame:
    """Bind all display ranges to the points in the same verified report inputs."""
    targets = references.targets
    year = targets["target_year"]
    expected = {
        ("headline", metric["key"], year): (metric["target"], metric["unit"])
        for metric in targets["headline_metrics"]
    }
    burden = targets["bacteria_burden_targets"]
    for family, reference, key, value, unit in (
        ("infection_incidence", burden["infection_incidence_path"], "Bacteria", "annual_infection_proportion", "proportion"),
        ("infection_deaths", burden["deaths_by_bacteria_path"], "Bacteria", "annual_deaths_millions", "millions"),
        ("carriage", burden["microbiome_carriage_path"], "Bacteria", "carriage_proportion", "proportion"),
        ("drug_class_share", targets["drug_class_targets"]["history"]["share_path"], "Class", f"Share_{year} (%)", "percent"),
    ):
        frame = pd.read_csv(references.csv(references.path(reference).name))
        for name, point in zip(frame[key], frame[value]):
            expected[family, name, year] = (float(point), unit)
    ranges = references.path(targets["target_uncertainty"]["path"])
    return load_target_ranges(references.csv(ranges.name), expected_year=year, expected_points=expected)


def load_target_ranges(
    path: Path | BinaryIO,
    *,
    expected_year: int,
    expected_points: Mapping[tuple[str, str, int], tuple[float, str]] | None = None,
) -> pd.DataFrame:
    """Load and fail-closed validate a v1 display-only registry."""
    if expected_year != TARGET_YEAR:
        raise ValueError(f"{VERSION} supports target_year={TARGET_YEAR} only")
    frame = pd.read_csv(path, keep_default_na=False)
    if list(frame.columns) != FIELDNAMES:
        raise ValueError("Target-range registry columns do not match v1 schema")
    if frame.empty:
        raise ValueError("Target-range registry is empty")
    if set(frame["target_set_version"].astype(str)) != {VERSION}:
        raise ValueError(f"Target-range registry requires version {VERSION}")
    if not set(frame["target_family"].astype(str)).issubset(FAMILIES):
        raise ValueError("Target-range registry has unknown target_family")
    if not set(frame["unit"].astype(str)).issubset(UNITS):
        raise ValueError("Target-range registry has unknown unit")
    if not set(frame["interval_kind"].astype(str)).issubset(INTERVAL_KINDS):
        raise ValueError("Target-range registry has unknown interval_kind")
    if not set(frame["provenance_class"].astype(str)).issubset(PROVENANCE_CLASSES):
        raise ValueError("Target-range registry has unknown provenance_class")
    years = pd.to_numeric(frame["target_year"], errors="raise")
    if not years.eq(expected_year).all() or not years.eq(years.astype(int)).all():
        raise ValueError("Target-range registry target_year mismatch")
    for column in ("central_value", "plausible_lower", "plausible_upper"):
        values = pd.to_numeric(frame[column], errors="raise")
        if not values.map(math.isfinite).all() or values.lt(0).any():
            raise ValueError(f"Target-range registry {column} must be finite and non-negative")
        frame[column] = values.astype(float)
    if not (frame["plausible_lower"] <= frame["central_value"]).all() or not (
        frame["central_value"] <= frame["plausible_upper"]
    ).all():
        raise ValueError("Target-range bounds must contain the central value")
    if frame.loc[frame["unit"].eq("proportion"), "plausible_upper"].gt(1).any():
        raise ValueError("Proportion target ranges cannot exceed 1")
    if frame.loc[frame["unit"].eq("percent"), "plausible_upper"].gt(100).any():
        raise ValueError("Percent target ranges cannot exceed 100")
    required_text = ["target_key", "target_label", "source_id", "range_method", "rationale", "last_reviewed"]
    for column in required_text:
        if frame[column].isna().any() or frame[column].astype(str).str.strip().eq("").any():
            raise ValueError(f"Target-range registry requires nonblank {column}")
    for value in frame["last_reviewed"].astype(str):
        try:
            date.fromisoformat(value)
        except ValueError as error:
            raise ValueError("Target-range registry last_reviewed must be ISO dates") from error
    if frame["source_url_or_doi"].map(lambda value: not isinstance(value, str)).any():
        raise ValueError("Target-range source_url_or_doi must be a string")
    published = frame["interval_kind"].eq("published_uncertainty_range")
    if frame.loc[published, "source_url_or_doi"].str.strip().eq("").any():
        raise ValueError("Published uncertainty ranges require a source URL or DOI")
    semantic_keys = [
        (str(row.target_set_version), str(row.target_family), normalize_target_key(row.target_key), int(row.target_year))
        for row in frame.itertuples()
    ]
    if len(semantic_keys) != len(set(semantic_keys)):
        raise ValueError("Target-range registry has duplicate semantic keys")
    if expected_points is not None:
        normalized_expected = {
            (family, normalize_target_key(key), year): value
            for (family, key, year), value in expected_points.items()
        }
        actual_keys = {
            (str(row.target_family), normalize_target_key(row.target_key), int(row.target_year))
            for row in frame.itertuples()
        }
        if actual_keys != set(normalized_expected):
            missing = set(normalized_expected) - actual_keys
            unknown = actual_keys - set(normalized_expected)
            raise ValueError(f"Target-range semantic keys differ from point targets: missing={len(missing)}, unknown={len(unknown)}")
        for row in frame.itertuples():
            key = (str(row.target_family), normalize_target_key(row.target_key), int(row.target_year))
            expected_value, expected_unit = normalized_expected[key]
            if not math.isclose(float(row.central_value), expected_value, rel_tol=0, abs_tol=1e-12):
                raise ValueError(f"Target-range central value differs from point target: {key}")
            if str(row.unit) != expected_unit:
                raise ValueError(f"Target-range unit differs from point target: {key}")
    return frame


def load_expected_points(path: Path) -> dict[tuple[str, str, int], tuple[float, str]]:
    frame = pd.read_csv(path)
    required = ["target_family", "target_key", "target_year", "central_value", "unit"]
    if list(frame.columns) != required or frame.empty:
        raise ValueError("Point-target binding file has invalid columns or is empty")
    result = {}
    for row in frame.itertuples():
        key = (str(row.target_family), str(row.target_key), int(row.target_year))
        if key in result:
            raise ValueError("Point-target binding file has duplicate semantic keys")
        value = float(row.central_value)
        if not math.isfinite(value):
            raise ValueError("Point-target central values must be finite")
        result[key] = (value, str(row.unit))
    return result


def build_registry(source: Path, output: Path, *, expected_year: int, expected_points=None) -> None:
    """Validate an explicitly supplied registry and publish normalized CSV bytes."""
    frame = load_target_ranges(source, expected_year=expected_year, expected_points=expected_points)
    output.parent.mkdir(parents=True, exist_ok=True)
    ordered = frame.assign(_normalized_key=frame["target_key"].map(normalize_target_key)).sort_values(
        ["target_family", "_normalized_key", "target_year"], kind="stable"
    ).drop(columns="_normalized_key")
    temporary = output.with_name(output.name + ".tmp")
    if temporary.exists():
        raise FileExistsError(f"Temporary output already exists: {temporary}")
    ordered.to_csv(temporary, index=False, columns=FIELDNAMES, lineterminator="\n")
    temporary.replace(output)


# Stage 5B paper comparisons. The historical register and its validation
# stay fixed. The checked data use fractions for incidence.
class Estimate(NamedTuple):
    point: float
    low: float
    high: float
    sources: str
    reason: str
    basis: str = "expert_best_guess_placeholder"


# Millions of associated deaths per year. Preserve the published interval
# only when both endpoints and the matching pathogen can be identified.
def _published(point, low, high):
    return Estimate(point, low, high, "pathogens23", "GBD 2023, Figure 2, global all ages.",
                    "published_source_range")


def _derived(point, low, high, reason="GBD 2023 Figure 3 point with a judgement range for comparability."):
    return Estimate(point, low, high, "pathogens23 gbd19", reason, "source_informed_transformed")


_SPLIT = "GBD 2023 Enterobacter spp. 173,000 split in the historical 7 to 4 ratio. Uncertain species mix."
DEATHS = {
    "bordetella pertussis": Estimate(.169, .06, .32, "pathogens23 pert",
        "GBD 2023 associated deaths exceed the 115,000 attributed to pertussis in the disease-specific study.",
        "source_informed_transformed"),
    "acinetobacter baumannii": _published(.340, .298, .449),
    "escherichia coli": _published(1.03, .952, 1.23),
    "staphylococcus aureus": _published(1.57, 1.41, 1.91),
    "streptococcus pneumoniae": _published(.941, .696, 1.16),
    "pseudomonas aeruginosa": _published(.781, .716, .996),
    "klebsiella pneumoniae": _published(.894, .820, 1.08),
    "enterococcus faecalis": _published(.224, .198, .269),
    "citrobacter spp.": _derived(.0913, .025, .18),
    "clostridioides difficile": _derived(.0209, .008, .06),
    "enterobacter spp.": _derived(.173 * 7 / 11, .03, .30, _SPLIT),
    "enterobacter cloacae": _derived(.173 * 4 / 11, .015, .18, _SPLIT),
    "enterococcus faecium": _derived(.165, .075, .35),
    "mycoplasma pneumoniae": _derived(.149, .05, .30),
    "proteus spp.": _derived(.139, .045, .29),
    "serratia spp.": _derived(.160, .05, .32),
    "morganella spp.": Estimate(.03, .003, .15, "pathogens23 gbd19",
        "GBD vintages disagree markedly (5,510 and 89,500). Use a provisional intermediate scale and retain both within the range."),
    "moraxella catarrhalis": _derived(.006, .001, .04, "Moraxella spp. (5,950) is a genus proxy."),
    "legionella pneumophila": _derived(.065, .015, .12, "Species proxy between the older estimate and 80,200 for Legionella spp."),
    "streptococcus agalactiae": _derived(.205, .1, .45, "Group B streptococcal mortality. Neonatal case ascertainment differs."),
    "haemophilus influenzae": _derived(.177, .05, .35),
    "invasive non-typhoidal salmonella spp.": Estimate(
        .0767, .03, .16, "gbdints invasive ints",
        "GBD 2023 Table 1 gives 76,700 deaths due to invasive disease (60,100–100,000). "
        "Allow for the wider model definition of associated deaths.", "source_informed_transformed"),
    "streptococcus pyogenes": Estimate(
        .20, .06, .45, "gbd19 pathogens23",
        "Retain the earlier acute proxy rounded. Group A deaths including chronic rheumatic disease exceed model coverage."),
    "salmonella enterica serovar typhi": Estimate(
        .10, .025, .28, "gbdints gbd19",
        "Judgement between the 2019 associated estimate and the lower 2023 cause-specific total for both enteric fevers."),
    "salmonella enterica serovar paratyphi a": Estimate(
        .015, .002, .05, "gbdints gbd19",
        "Small, uncertain share of enteric fever deaths. Includes only serovar A."),
}

# Episodes acquired per 100 person-years. These approximate all sites and
# include infections without ordinary symptoms. No estimates for carriage.
INCIDENCE = {
    "bordetella pertussis": Estimate(.3, .1, .9, "pert",
        "18.9 million clinical cases in 2023, about 0.23 per 100. Allow for silent infections."),
    "escherichia coli": Estimate(11, 4, 25, "ferg uti utip",
        "Four diarrhoeal groups give 5.28. About 70% of 5.67 urinary illnesses adds 4.0. Allow for overlap, other sites and silent episodes."),
    "shigella spp.": Estimate(6.5, 2.8, 14, "ferg world",
        "5.38 symptomatic episodes with a modest allowance for infections without symptoms."),
    "campylobacter jejuni": Estimate(4, 1.4, 10, "ferg world",
        "3.68 symptomatic Campylobacter illnesses. Species restriction and silent episodes act in opposite directions."),
    "streptococcus pyogenes": Estimate(4.5, 1, 12, "gas gaswho",
        "288.6 million group A sore throats in children aged 5–14 alone. Allow for other ages, skin disease and diagnostic uncertainty."),
    "invasive non-typhoidal salmonella spp.": Estimate(.007, .003, .02, "invasive ints",
        "GBD 2021 and WHO 2019 imply about 6–8 per 100,000. Include only invasive disease.", "source_informed_transformed"),
    "vibrio cholerae": Estimate(.10, .015, 3, "chol ferg",
        "Favour clinically recognised cholera. WHO estimates 1.3–4 million clinical cases. FERG attributes 99.8 million diarrhoeal episodes to V. cholerae."),
    "clostridioides difficile": Estimate(.05, .005, .25, "cdi24 guh",
        "Allow for differences in testing, recurrent disease and much lower incidence outside intensively observed settings."),
    "listeria monocytogenes": Estimate(.0004, .00008, .002, "lister",
        "Global listeriosis estimate of 23,150 illnesses in 2010. Uncertain detection and inclusion of mild disease."),
    "mycoplasma genitalium": Estimate(.4, .04, 4, "mgEvidence mgIncidence",
        "Selected cohorts and uncertain duration. Preserve the tenfold all-age assumption."),
    "klebsiella pneumoniae": Estimate(.6, .12, 2, "uti utip pathogens23",
        "Urinary disease alone could contribute several tenths per 100 person-years. Allow for pneumonia and other sites."),
    "proteus spp.": Estimate(.15, .02, .6, "uti utip pathogens23",
        "Small urinary share with additional complicated infections."),
    "enterococcus faecalis": Estimate(.15, .02, .7, "uti utip ausBSI",
        "Includes urinary disease outside hospital and other sites."),
    "haemophilus influenzae": Estimate(.5, .05, 3, "lri pathogens23",
        "Uncertain contribution of non-invasive respiratory illness and otitis."),
}

# For poorly observed opportunists a deliberately weak consistency check
# translates the order of magnitude of mortality to a plausible burden.
# These rows cannot independently validate the mortality comparisons.
for _name, _point, _low, _high in (
    ("acinetobacter baumannii", .04, .008, .20),
    ("pseudomonas aeruginosa", .20, .04, .9),
    ("enterococcus faecium", .04, .008, .20),
    ("enterobacter cloacae", .02, .003, .12),
    ("enterobacter spp.", .03, .004, .18),
    ("citrobacter spp.", .025, .004, .15),
    ("serratia spp.", .04, .005, .20),
    ("morganella spp.", .01, .001, .1),
):
    INCIDENCE[_name] = Estimate(_point, _low, _high, "pathogens23 gbd19",
        "Order-of-magnitude assumption using associated deaths and about 5% deaths per acquisition "
        "(10% for A. baumannii). Highly case-mix dependent. Shares evidence with Figure 4.")


# Percentage acquired while already admitted. The source settings below
# inform relative ordering. No study measures this exact global denominator.
_HOSPITAL = {
    "acinetobacter baumannii": (50, 15, 85, "acCDC acIsrael"),
    "bacteroides fragilis": (20, 2, 65, "haiReview"),
    "bordetella pertussis": (.5, 0, 5, "pert"),
    "burkholderia cepacia complex": (35, 5, 85, "haiReview"),
    "campylobacter jejuni": (.2, 0, 3, "ferg"),
    "chlamydia trachomatis": (0, 0, .1, "whosti"),
    "citrobacter spp.": (30, 4, 80, "haiReview"),
    "clostridioides difficile": (35, 10, 70, "cdi24 UKbsi"),
    "enterobacter cloacae": (40, 10, 85, "haiReview"),
    "enterobacter spp.": (35, 5, 80, "haiReview"),
    "enterococcus faecalis": (20, 3, 60, "ausBSI"),
    "enterococcus faecium": (50, 15, 85, "ausBSI"),
    "escherichia coli": (5, .5, 20, "UKbsi uti utip"),
    "haemophilus influenzae": (2, 0, 15, "lri"),
    "invasive non-typhoidal salmonella spp.": (3, 0, 20, "ints"),
    "klebsiella pneumoniae": (25, 5, 65, "UKbsi haiReview"),
    "legionella pneumophila": (10, 1, 40, "haiReview"),
    "listeria monocytogenes": (5, 0, 30, "lister"),
    "moraxella catarrhalis": (2, 0, 15, "lri"),
    "morganella spp.": (25, 3, 70, "haiReview"),
    "mycoplasma genitalium": (0, 0, .1, "mgEvidence"),
    "mycoplasma pneumoniae": (1, 0, 10, "lri"),
    "neisseria gonorrhoeae": (0, 0, .1, "whosti"),
    "neisseria meningitidis": (1, 0, 10, "haiReview"),
    "proteus spp.": (15, 1, 55, "utip"),
    "providencia stuartii": (35, 5, 85, "haiReview"),
    "pseudomonas aeruginosa": (35, 8, 75, "UKbsi haiReview"),
    "salmonella enterica serovar paratyphi a": (1, 0, 10, "gbdints"),
    "salmonella enterica serovar typhi": (1, 0, 10, "gbdints"),
    "serratia spp.": (40, 5, 85, "haiReview"),
    "shigella spp.": (.2, 0, 3, "ferg"),
    "staphylococcus aureus": (10, 1, 35, "UKbsi haiReview"),
    "staphylococcus epidermidis": (55, 10, 95, "haiReview"),
    "stenotrophomonas maltophilia": (55, 10, 95, "haiReview"),
    "streptococcus agalactiae": (10, 1, 45, "haiReview"),
    "streptococcus pneumoniae": (3, .1, 15, "lri"),
    "streptococcus pyogenes": (1, 0, 10, "gas"),
    "treponema pallidum": (0, 0, .1, "whosti"),
    "vibrio cholerae": (.2, 0, 3, "chol"),
    "yersinia enterocolitica": (1, 0, 10, "ferg"),
}
HOSPITAL = {
    name: Estimate(point, low, high, sources,
                   "All acquisitions while already in hospital. Sources give context only. "
                   "Clinical samples, healthcare exposure and hospital onset have different denominators.")
    for name, (point, low, high, sources) in _HOSPITAL.items()
}

HEADLINE = {
    "annual_infection_incidence_percent": Estimate(35, 15, 65, "ferg gas uti",
        "Rounded scale from the organism estimates. Multiple same-day acquisitions contribute one day."),
    "people_on_antibiotics_millions": Estimate(135, 100, 170, "klein ddd",
        "Illustrative midpoint for exposure, dosing and concurrent antibiotics."),
}
RIFAMYCINS = Estimate(3, 1, 7, "tbNotify tbDuration klein",
    "8.2 million TB notifications × 180 days is about 4 million daily users. "
    "Allow for regimen, coverage, non-TB indications, combination and dose uncertainty.")


def paper_estimates_enabled(agg):
    """Keep user-supplied range files and unverified historical replays separate."""
    return (agg.get("meta", {}).get("summary_reference_set") == "amr.v3.summary.v2"
            and not agg.get("custom_target_ranges"))


def _fields(estimate, scale=1):
    kind = {"published_source_range": "published_uncertainty_range",
            "source_informed_transformed": "derived_plausible_range",
            "expert_best_guess_placeholder": "expert_plausible_range"}[estimate.basis]
    return dict(central_value=estimate.point * scale, plausible_lower=estimate.low * scale,
                plausible_upper=estimate.high * scale, interval_kind=kind,
                provenance_class=estimate.basis, source_id=estimate.sources,
                source_url_or_doi=SOURCES[estimate.sources.split()[0]][1],
                range_method=("Published 95% uncertainty interval" if kind == "published_uncertainty_range"
                              else "Stage 5B judgement without specified statistical coverage"),
                rationale=estimate.reason, last_reviewed="2026-12-31")


def paper_estimates(verified):
    """Return a new paper register. Never modify the checked score inputs."""
    result = verified.copy()
    tables = {"headline": HEADLINE, "infection_incidence": INCIDENCE, "infection_deaths": DEATHS}
    classes = result.target_family.eq("drug_class_share")
    rif = classes & result.target_key.eq("Rifamycins (J04AB)")
    if rif.any() and classes.sum() > 1:
        # Preserve all other relative shares and the 100% total.
        other = classes & ~rif
        factor = (100 - RIFAMYCINS.point) / result.loc[other, "central_value"].sum()
        for key in ("central_value", "plausible_lower", "plausible_upper"):
            result.loc[other, key] *= factor
        result.loc[other, "range_method"] += " Rescaled proportionally for TB treatment."
        result.loc[other, "last_reviewed"] = "2026-12-31"
        tables["drug_class_share"] = {"rifamycins (j04ab)": RIFAMYCINS}
    for i, row in result.iterrows():
        value = tables.get(row.target_family, {}).get(row.target_key.lower())
        if value:
            fields = _fields(value, .01 if row.target_family == "infection_incidence" else 1)
            for key, item in fields.items():
                result.at[i, key] = item
    rows = [dict(target_family="hospital_acquisition", target_key=k, target_label=k,
                 target_year=2025, unit="percent", **_fields(v)) for k, v in HOSPITAL.items()]
    result = pd.concat([result, pd.DataFrame(rows)], ignore_index=True)
    result["target_set_version"] = "paper-5B"
    # Remove dormant historical mortality points for established STIs.
    # Their active-episode death counts have no corresponding comparator.
    descriptive = result.target_family.eq("infection_deaths") & result.target_key.isin({
        "neisseria gonorrhoeae", "mycoplasma genitalium", "chlamydia trachomatis", "treponema pallidum",
    })
    return result.loc[~descriptive]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--target-year", type=int, choices=[TARGET_YEAR], default=TARGET_YEAR)
    parser.add_argument("--point-targets", type=Path, required=True)
    args = parser.parse_args()
    expected = load_expected_points(args.point_targets)
    build_registry(args.source, args.output, expected_year=args.target_year, expected_points=expected)


if __name__ == "__main__":
    main()
