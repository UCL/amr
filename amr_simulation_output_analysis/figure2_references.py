"""Display-only review-informed class estimates for Figures 2i, 2ii and 2iii.

The inputs are historical model estimates. No surveillance series directly
measures resistance on the model's active infection-days. These judgement
ranges are deliberately broad and have no role in scoring or prescribing.
"""
import numpy as np
import pandas as pd

# Half-width in percentage points, not a relative error or a statistical CI.
HALF_WIDTH = {"complete": 20, "partial": 30}
GREYS = {"complete": "#969696", "partial": "#cecece"}

# The v2 register supplies the <0.15 flags for the original drugs. Its
# frozen axes predate nalidixic acid. These are its qualifying V3 organisms,
# checked against the complete TOML matrix in test_figure_2_references.py.
NALIDIXIC = frozenset("""
    campylobacter_jejuni citrobacter_spp. enterobacter_cloacae enterobacter_spp.
    escherichia_coli haemophilus_influenzae invasive_non-typhoidal_salmonella_spp.
    klebsiella_pneumoniae morganella_spp. neisseria_gonorrhoeae neisseria_meningitidis
    p_stuartii proteus_spp. salmonella_enterica_serovar_paratyphi_a
    salmonella_enterica_serovar_typhi serratia_spp. shigella_spp.
    vibrio_cholerae yersinia_enterocolitica
""".split())


# WHO Global antibiotic resistance surveillance report 2025, chapter 3.
# Global estimates for 2023. These comparators are independent of the
# placeholders. Model values must come from the individual drug rows.
SURVEILLANCE = {
    "2i": (
        ("Streptococcus pneumoniae", "ceftriaxone", "Pneumococcal bloodstream infections, ceftriaxone", 0.7),
        ("Streptococcus pneumoniae", "trim_sulf", "Pneumococcal bloodstream infections, co-trimoxazole", 35.1),
        ("Staphylococcus aureus", "flucloxacillin", "S. aureus bloodstream infections, methicillin resistance (model proxy, flucloxacillin)", 27.1),
    ),
    "2ii": (
        ("Escherichia coli", "ceftriaxone", "E. coli bloodstream infections, ceftriaxone", 43.5),
        ("Klebsiella pneumoniae", "ceftriaxone", "K. pneumoniae bloodstream infections, ceftriaxone", 60.4),
        ("Shigella spp.", "ciprofloxacin", "Shigella gastrointestinal infections, ciprofloxacin", 29.7),
    ),
    "2iii": (
        ("Neisseria gonorrhoeae", "ceftriaxone", "Urogenital gonorrhoea, ceftriaxone", 0.3),
        ("Neisseria gonorrhoeae", "azithromycin", "Urogenital gonorrhoea, azithromycin", 12.6),
        ("Neisseria gonorrhoeae", "ciprofloxacin", "Urogenital gonorrhoea, ciprofloxacin", 75.0),
    ),
}


def surveillance_notes(observations, summarize):
    """Summarise eligible, measured drug rows with the same run weights as the plot."""
    measured = observations.dropna(subset=["sim"])
    by_drug = measured.groupby(["Bacteria", "Drug"])["sim"]
    notes = {}
    for part, pairs in SURVEILLANCE.items():
        examples = []
        for bacterium, drug, label, reference in pairs:
            if (bacterium, drug) not in by_drug.groups:
                continue
            value = summarize(by_drug.get_group((bacterium, drug)).to_numpy())
            examples.append(f"{label} — WHO {reference:.1f}%, model {value:.2f}%.")
        if examples:
            notes[part] = (
                "<strong>Selected drug comparisons.</strong> WHO GLASS estimates refer to tested "
                "infections in 2023. The model percentages use positive any_r for each named "
                "drug across all active infection-days in 2022–2025, pooling sites and settings. "
                "They can differ from both the class bars and clinical AST results. "
                + " ".join(examples)
            )
    return notes


def prepare(frame, register):
    """A missing reference never removes an otherwise eligible simulated drug."""
    prevalence = register.loc[register.component.eq("resistance_prevalence_any_r_positive")]
    keys = pd.MultiIndex.from_arrays([frame.Bacteria.str.lower(), frame.Drug])
    registered = pd.MultiIndex.from_arrays([prevalence.bacteria.str.lower(), prevalence.drug])
    low = prevalence.score_exclusion_reason.str.contains("model_baseline_potency_below", na=False)
    eligible = prevalence.include_in_score & ~prevalence.cell_status.eq("active_target_model_unrepresentable")
    eligible &= ~prevalence.bacteria.str.lower().eq("treponema pallidum")
    frame = frame.copy()
    frame.loc[~keys.isin(registered[eligible]), "target"] = np.nan
    frame = frame.loc[~keys.isin(registered[low])].copy()
    if "Flags" in frame:
        excluded = frame.Flags.astype(str).str.contains("infection target excluded", case=False, na=False)
        frame.loc[excluded, "target"] = np.nan
    return frame


def _names(values):
    return ", ".join(sorted(set(values)))


def annotate(rows, observations):
    """Each drug contributes once to its review-informed estimate, even with missing runs.

    Simulation uses all measured eligible members. Reference coverage is
    assessed over eligible members, independently of simulated infections.
    """
    cell = ["Bacteria", "Class"]
    members = observations.groupby(cell).Drug.agg(_names)
    measured = observations.dropna(subset=["sim"]).groupby(cell).Drug.agg(_names)
    targets = observations.dropna(subset=["target"]).drop_duplicates(cell + ["Drug", "target"])
    if targets.duplicated(cell + ["Drug"]).any():
        raise ValueError("Figure 2 cannot combine conflicting drug references across runs")
    estimates = targets.groupby(cell).agg(centre=("target", "mean"), drugs=("Drug", _names))
    for row in rows:
        key = row["Bacteria"], row["Class"]
        row.update(simulated_drugs=measured.get(key, ""), eligible_drugs=members[key],
                   reference_drugs="", reference_basis="", target=None, target_lo=None,
                   target_hi=None, half_width_pp=None)
        if key not in estimates.index:
            continue
        estimate = estimates.loc[key]
        basis = "complete" if estimate.drugs == members[key] else "partial"
        width = HALF_WIDTH[basis]
        row.update(reference_drugs=estimate.drugs, reference_basis=basis, target=estimate.centre,
                   target_lo=max(0, estimate.centre - width), target_hi=min(100, estimate.centre + width),
                   half_width_pp=width)
