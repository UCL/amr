"""Descriptions of simulation quantities in the AMR configuration inventory.

Use the short family tables only inside their own TOML sections. Unknown
settings stop regeneration so they can be reviewed before publication.
"""
from __future__ import annotations

import re

# See config/committed.rs, lifecycle.rs, care.rs, mortality.rs and clinical.rs.
SETTINGS = {
    "external_treatment_enabled": "Enable external H. pylori and TB treatment. Zero switches off the exposures while keeping both disease models inactive.",
    "external_h_pylori_days": "Duration of modern eradication treatment in days from 2013.",
    "external_ds_tb_days": "Duration of rifampicin exposure for drug-sensitive TB in days.",
    "external_rr_tb_injectable_days": "Maximum days of the injectable component when included in a resistant TB course.",
    "format_version": "Version of the input file format that AMR and Job Runner read.",
    "population_size": "Number of people represented over the run, including future births.",
    "time_steps": "Number of simulated days from the start of 1930. Each year has 365 days.",
    "base_seed": "Starting number for the sequence of random numbers. The random option selects a fresh starting number for each run.",
    "workers": "Computing setting selected automatically for a standard run.",
    "immunosuppression_startup_seed_fraction": "Fraction used to assign immune suppression at initialisation, before choosing temporary or chronic status.",
    "temporary_immunosuppression_onset_rate_per_day": "Temporary component of the daily onset probability. The two onset rates are added before the age-dependent choice between temporary and chronic immunodeficiency.",
    "chronic_immunosuppression_onset_rate_per_day": "Chronic component of the daily onset probability. Age determines the chance that a new episode is chronic.",
    "temporary_immunosuppression_recovery_rate_per_day": "Daily probability of leaving temporary immune suppression.",
    "chronic_immunosuppression_recovery_rate_per_day": "Daily probability of leaving chronic immune suppression.",
    "hospitalization_base_log_odds": "Intercept for the daily chance of ordinary hospital admission.",
    "hospitalization_log_odds_per_age_year": "Change in admission log-odds for each year of age.",
    "hospitalization_log_odds_sepsis": "Admission log-odds added when the person has sepsis.",
    "hospitalization_log_odds_serious_resistance_test_positive": "Admission log-odds added for a reported positive result on the organism’s serious-resistance marker.",
    "hospitalization_log_odds_symptomatic_infection": "Admission log-odds added when a symptomatic infection meets the severity criterion.",
    "hospitalization_symptomatic_infection_level_threshold": "Centre of the severe-symptom threshold distribution for general episodes. Fixed threshold for H. pylori and MDR-TB.",
    "hospitalization_max_days": "Stay length in days that triggers discharge once discharge is allowed. A clinical restriction can extend the stay.",
    "hospitalization_prevent_discharge_with_sepsis": "Switch controlling whether sepsis blocks discharge.",
    "hospitalization_recovery_rate_per_day": "Daily chance of discharge while eligible to leave hospital.",
    "serious_illness_baseline_admission_probability": "Probability of serious underlying illness for the age and region component of ordinary admissions.",
    "serious_illness_infection_admission_probability": "Probability of concurrent serious underlying illness for the excess admissions associated with infection.",
    "serious_illness_duration_days": "Duration of elevated background mortality in whole days starting on admission. Discharge leaves the expiry day unchanged.",
    "serious_illness_excess_death_probability_per_day": "Additional daily probability of background death during serious underlying illness, conditional on surviving the other mortality checks.",
    "opat_admission_probability": "Chance of admission on a new course of a drug eligible for outpatient intravenous therapy.",
    "travel_probability_per_day": "Baseline daily probability of travel before the regional adjustment.",
    "background_mortality_baseline_log_odds": "Intercept for daily death from background causes.",
    "log_odds_mortality_hospitalized": "Background death log-odds added in hospital.",
    "log_odds_mortality_immunosuppressed": "Background death log-odds added during immune suppression.",
    "log_odds_mortality_per_year_of_age": "Linear coefficient on age in years in the background death calculation.",
    "log_odds_mortality_per_year_of_age_squared": "Coefficient on the square of years above age 80 in the background death calculation.",
    "mortality_baseline_1930_multiplier": "Background mortality odds multiplier at the start of the calendar trend.",
    "mortality_baseline_2035_multiplier": "Background mortality odds multiplier at the 2035 endpoint used to define the trend.",
    "mortality_improvement_half_life_years": "Time scale in years shaping the curved change in background mortality odds between the two endpoints.",
    "infection_non_sepsis_base_log_odds": "Intercept for daily death associated with infection without sepsis.",
    "infection_non_sepsis_log_odds_immunosuppressed": "Log-odds adjustment for immune suppression in death from infection without sepsis.",
    "infection_non_sepsis_log_odds_in_hospital": "Log-odds adjustment for hospital care in death from infection without sepsis.",
    "infection_non_sepsis_log_odds_per_level": "Change in log-odds of non-sepsis infection death per unit of infection level.",
    "infection_non_sepsis_minimum_bacteria_level": "An infection must exceed this level to contribute to non-sepsis infection mortality.",
    "sepsis_baseline_log_odds": "Daily sepsis onset intercept for organisms without a specific intercept.",
    "log_odds_sepsis_infection_duration": "Default change in sepsis onset log-odds per day of infection.",
    "log_odds_sepsis_infection_level": "Default change in sepsis onset log-odds per unit of infection level.",
    "log_odds_sepsis_onset_hospitalized": "Sepsis onset log-odds added in hospital.",
    "log_odds_sepsis_onset_immunosuppressed": "Sepsis onset log-odds added during immune suppression.",
    "log_odds_sepsis_onset_not_under_care": "Extra log-odds for sepsis onset without current care for this episode, as defined in §4.3.",
    "sepsis_age_log_odds_baseline": "Common starting term added to the age-group and organism-specific age effects on sepsis onset.",
    "sepsis_death_base_log_odds": "Intercept for daily mortality among people with sepsis.",
    "sepsis_death_early_phase_days": "Duration in days over which the early mortality adjustment falls to zero.",
    "sepsis_death_log_odds_bacteria_level": "Sepsis death log-odds per unit of the highest current septic infection level.",
    "sepsis_death_log_odds_duration": "Sepsis death log-odds per additional day beyond the early phase.",
    "sepsis_death_log_odds_early_phase": "Extra death log-odds at sepsis onset. The effect tapers linearly during the early phase.",
    "sepsis_death_log_odds_immunosuppressed": "Sepsis death log-odds added during immune suppression.",
    "sepsis_death_log_odds_not_under_care": "Extra log-odds for sepsis death without a current care signal across the person’s septic episodes (§10.2).",
    "sepsis_minimum_duration_days": "Minimum days with sepsis before recovery from sepsis is possible while the infection remains active.",
    "sepsis_recovery_base_log_odds_per_day": "Intercept for the daily chance that sepsis resolves in a surviving infection episode.",
    "sepsis_recovery_log_odds_bacteria_level": "Change in recovery log-odds per unit of the septic infection’s current level.",
    "sepsis_recovery_log_odds_immunosuppressed": "Sepsis recovery log-odds added during immune suppression.",
    "sepsis_recovery_log_odds_in_hospital": "Sepsis recovery log-odds added in hospital.",
    "log_odds_vaccinated": "Default acquisition log-odds adjustment when vaccination applies and no organism-specific value is supplied.",

    # testing.rs and treatment.rs
    "test_delay_days": "Minimum days since infection acquisition before the bacterium can be identified.",
    "test_r_error_probability": "Chance of a reporting error for each drug when the susceptibility panel becomes available.",
    "test_r_error_value": "Reported resistance value for a false positive. A false negative is reported as zero.",
    "testing_immunosuppressed_multiplier": "Multiplier on the daily testing probability during immune suppression.",
    "testing_sepsis_multiplier": "Multiplier on the daily testing probability during sepsis.",
    "resistance_test_result_delay_days": "Days from ordering a susceptibility test to the panel becoming available.",
    "antibiotic_initiation_base_log_odds": "Intercept for the daily chance of entering routine drug selection, before the prescribing opportunity check.",
    "antibiotic_initiation_log_odds_already_on_drug": "Adjustment to initiation log-odds when a course is already active.",
    "antibiotic_initiation_log_odds_hospitalized": "Adjustment to initiation log-odds in hospital.",
    "antibiotic_initiation_log_odds_immunodeficiency": "Adjustment to initiation log-odds during immune deficiency.",
    "antibiotic_initiation_log_odds_no_indication": "Adjustment if ordinary symptoms, sepsis and immunodeficiency are all absent.",
    "antibiotic_initiation_log_odds_sepsis": "Sepsis term replacing the ordinary symptom and site terms for treatment initiation.",
    "antibiotic_initiation_multiplier_nonsevere_community": "Odds multiplier for ordinary non-severe community presentations (§6.1).",
    "drug_selection_multiplier_local_uti_severe_community": "Empirical score multiplier for nitrofurantoin and oral fosfomycin in severe community urinary presentations (§6.2).",
    "drug_selection_multiplier_local_uti_severe_inpatient": "Empirical score multiplier for the same two drugs in severe urinary presentations in hospital (§6.2).",
    "recovered_ast_stop_probability": "Probability of stopping an otherwise unneeded continuing course when a newly available AST report flags the drug after clinical recovery (§5.2).",
    "drug_selection_multiplier_parenteral_nonsevere_community": "Pre-temperature score multiplier for hospital-managed or parenteral drugs in ordinary community presentations (§6.2).",
    "antibiotic_initiation_log_odds_symptomatic_infection": "Initiation log-odds contribution for symptoms in the absence of sepsis.",
    "antibiotic_initiation_log_odds_test_identified": "Adjustment for identification relevant to the current treatment decision (§6.2).",
    "drug_selection_temperature": "Controls how strongly a higher score favours a drug in the weighted choice. Lower values concentrate choices on the highest scores.",
    "effective_potency_threshold_for_targeted_therapy": "Potency a candidate must exceed for at least one identified organism to receive the targeted spectrum adjustment.",
    "minimal_potency_threshold_for_drug_selection": "Minimum baseline activity used by the drug eligibility check and default resistance applicability rules.",
    "multi_drug_penalty_threshold_num_drugs": "Number of qualifying concurrent drugs needed for the combination adjustment in the resistance calculation (Section 7).",
    "empiric_therapy_broad_spectrum_bonus": "Score multiplier for broad empirical cover when the syndrome scores support that candidate.",
    "empiric_therapy_ineffective_drug_penalty": "Multiplier when all applicable clinical syndrome scores are at most 0.01. Background prescribing retains its own threshold (§6.2).",
    "reserve_drug_score_penalty": "Score multiplier for an eligible reserve antibiotic.",
    "targeted_therapy_broad_spectrum_penalty": "Score multiplier for a broad agent with adequate potency in targeted therapy.",
    "targeted_therapy_ineffective_drug_penalty": "Score multiplier when targeted potency does not exceed the specified threshold.",
    "targeted_therapy_narrow_spectrum_bonus": "Score multiplier for a narrow agent with adequate potency in targeted therapy.",
    "double_dose_probability_if_identified_infection": "Chance of applying the drug’s initial dose multiplier when the organism has been identified.",
    "drug_evaluation_days_post_infection": "Days from acquisition to the check for antibiotic use since that infection began.",
    "drug_failure_memory_days": "Days for which a recorded failure can affect further treatment decisions for the same organism.",
    "enable_restart_window": "Switch for monitoring after the last drug linked to an infection stops through ordinary cessation or toxicity.",
    "enable_treatment_failure_assessment": "Switch for assessing the change in infection level during treatment.",
    "random_drug_cessation_probability": "Daily stopping probability for an unidentified continuing clinical indication, before regional and syndrome adjustments.",
    "random_drug_cessation_probability_if_no_active_infection": "Daily stopping probability without a continuing linked clinical indication, including after clinical recovery.",
    "restart_bacteria_level_threshold": "Ratio of current infection level to level at cessation that meets the relative restart criterion.",
    "restart_window_days": "Days after the last linked drug stops in which the first qualifying deterioration or recurrence can prompt a return draw.",
    "restart_window_probability": "Single chance of returning for treatment on the first qualifying day within the window.",
    "treatment_failure_assessment_day": "Default treatment day for the response check. The syndrome or organism can change the timing.",
    "treatment_failure_threshold": "Fraction of the reference level that indicates failure at assessment if symptoms or sepsis persist during linked treatment.",
    "default_drug_toxicity_death_hazard_per_unit_level": "Default contribution to the toxicity hazard per unit of drug level each day.",
    "default_toxicity_reservoir_half_life_days": "Default time in days for accumulated toxicity to halve without further exposure.",
    "toxicity_discontinuation_avoidance_days": "Days for which all selection routes exclude a drug stopped for toxicity.",
    "toxicity_discontinuation_threshold": "Daily toxicity death risk above which the model stops the drug contributing most risk.",
    "toxicity_hospital_multiplier": "Multiplier on the combined toxicity hazard in hospital.",
    "toxicity_immunosuppressed_multiplier": "Multiplier on the combined toxicity hazard during immune suppression.",

    # Infection, carriage, profile sampling and resistance in the simulated population.
    "antibiotic_clearance_log_odds_per_unit_activity": "Change in the log-odds of clearing carriage per unit of antibiotic activity.",
    "antibiotic_infection_prevention_efficacy": "Probability that one qualifying active course prevents an incoming infection from becoming established.",
    "bacteria_growth_immunodeficiency_multiplier": "Factor on the daily change in infection level in people with immune deficiency.",
    "clearance_immunodeficient_log_odds": "Adjustment for immunodeficiency in the chance of an immune response before control is established.",
    "clearance_level_log_odds_per_unit": "Change in log-odds per level unit for the chance of an immune response before control is established.",
    "default_clearance_base_log_odds": "Baseline log-odds of an immune response before control is established. An event can lead to control or complete clearance.",
    "drug_activity_slow_clearance_multiplier": "Factor on the treatment response for an episode assigned a slow response.",
    "drug_activity_slow_clearance_probability": "Probability of a slow response when the model assigns a treatment response.",
    "drug_activity_to_bacteria_level_multiplier": "Converts combined antibiotic activity to a reduction in infection level before episode adjustments.",
    "antibiotic_disruption_decay_half_life_days": "Days for accumulated microbiome disruption to halve without further antibiotic input.",
    "carriage_duration_log_odds_coefficient": "Change in carriage clearance log-odds per day of carriage, subject to the duration limit.",
    "carriage_duration_max_log_odds_effect": "Limit on the total log-odds adjustment for time already spent carrying the bacterium.",
    "cdiff_carrier_progression_log_odds_per_disruption": "Additional C. difficile infection log-odds per unit of microbiome disruption in carriers.",
    "cdiff_carrier_progression_max_log_odds": "Cap on the extra infection log-odds attributed to disruption in C. difficile carriers.",
    "default_microbiome_clearance_probability_per_day": "Default daily chance of losing carriage before duration and drug adjustments.",
    "default_microbiome_disruption_log_odds": "Base daily disruption input before applying drug and route weights (§6.3).",
    "infection_from_microbiome_dampening": "Chance that each eligible mechanism from carriage is also recorded in the infection after the inheritance check.",
    "log_odds_microbiome_present": "Adjustment to infection log-odds when the person already carries the same bacterium.",
    "microbiome_clearance_probability_on_drug_treatment": "Probability of also clearing same-organism carriage when treatment helps resolve the infection.",
    "microbiome_majority_threshold": "Cut-off on the model resistance scale for classifying majority resistance in carriage.",
    "microbiome_resistance_transfer_probability_per_day": "Daily probability of exchange between an existing infection and carriage of the same organism.",
    "community_mechanism_reversion_multiplier": "Default factor on modelled resistance loss in the community.",
    "community_profile_cache_retention": "Fraction of the community sample of resistance profiles retained at each update.",
    "hospital_profile_cache_retention": "Fraction of the hospital sample of resistance profiles retained at each update.",
    "hospital_resistance_prune_susceptible_percent": "Percentage reduction in the weight given to hospital strains without a recorded resistance mechanism when strains with a mechanism are available.",
    "run_pathway_hgt_multiplier": "Run-wide scaling factor for simulated horizontal gene transfer events.",
    "run_pathway_infection_de_novo_multiplier": "Run-wide factor on the emergence term in infection records.",
    "run_pathway_microbiome_acquisition_multiplier": "Run-wide factor used when assigning a resistance profile to newly acquired carriage.",
    "run_pathway_ratchet_enabled": "Switch for using recorded regional prevalence peaks in the non-human acquisition calculation.",
    "run_pathway_reversion_rate_multiplier": "Run-wide scaling factor for simulated resistance loss.",
    "carrier_resistance_inheritance_probability": "Probability of checking a new infection for resistance inherited from same-organism carriage.",
    "local_mechanism_persistence_enabled": "Whether to allow selection from the archive of local resistance profiles.",
    "local_mechanism_persistence_max_sampling_probability": "Maximum probability of selecting a resistance profile from the local archive.",
    "local_mechanism_persistence_virtual_profile_mass": "Weight given to the local archive, expressed as an equivalent number of observations of resistance profiles.",
    "majority_r_evolution_rate_per_day_when_drug_present": "Daily probability term for a recorded minority mechanism to become a majority during exposure.",
    "max_resistance_level": "Reference maximum used to normalise model resistance when calculating drug activity.",
    "mdr_tb_early_antibiotic_era_multiplier": "Factor on modelled MDR-TB acquisition probability from 1944 through 1965.",
    "mdr_tb_modern_era_multiplier": "Factor on modelled MDR-TB acquisition probability from 1966 onwards.",
    "mdr_tb_pre_antibiotic_era_multiplier": "Factor on modelled MDR-TB acquisition probability before 1944.",
    "resistance_combination_minimum_site_effective_activity": "Minimum site activity for a positive drug contribution to count toward combination effects.",
    "resistance_development_inhibition_partial_cross": "Combination factor for a modelled effect covering several but fewer than all qualifying drugs.",
    "resistance_development_inhibition_single_drug": "Combination factor for a modelled effect covering at most one of several qualifying drugs.",
    "resistance_emergence_bacteria_level_multiplier": "Coefficient of the simulated infection-level term in the emergence calculation.",
    "resistance_emergence_low_exposure_half_saturation": "Half-saturation parameter of the low-exposure term in the simulated emergence calculation.",
    "resistance_local_selection_minimum_site_activity": "Site activity cut-off used in the model’s local selection calculation.",
    "hgt_antibiotic_pressure_multiplier": "Factor for antibiotic exposure in the simulated transfer calculation.",
    "hgt_coinfection_multiplier": "Factor for co-infection in the simulated transfer calculation.",
    "hgt_gut_compartment_multiplier": "Factor for the model’s gut compartment in the simulated transfer calculation.",
    "hgt_hospital_multiplier": "Factor for hospital residence in the simulated transfer calculation.",
    "hgt_microbiome_only_penalty": "Adjustment for a carriage-only context in the simulated transfer calculation.",
    "hgt_minority_donor_multiplier": "Adjustment for minority status in the simulated donor record.",
}

# Keys with a shared scientific meaning and a finite set of contexts.
AGE_GROUPS = ("infant", "preschool", "school", "young_adult", "middle_age", "elderly")
REGIONS = ("africa", "asia", "europe", "north_america", "oceania", "south_america")
ONSET_AGES = {
    "neonatal": "through day 28",
    "pediatric": "after day 28 through age 18",
    "young_adult": "after age 18 through age 65",
    "elderly": "after age 65",
}


def label(name: str) -> str:
    return name.replace("_", " ")


def organism_label(name: str) -> str:
    special = {
        "mdr_mycobacterium_tuberculosis": "MDR Mycobacterium tuberculosis",
        "invasive_non-typhoidal_salmonella_spp.": "invasive non-typhoidal Salmonella",
        "salmonella_enterica_serovar_typhi": "Salmonella Typhi",
        "salmonella_enterica_serovar_paratyphi_a": "Salmonella Paratyphi A",
        "p_stuartii": "Providencia stuartii",
    }
    return special.get(name, label(name).capitalize().removesuffix("."))


for age in AGE_GROUPS:
    SETTINGS[f"default_log_odds_{age}"] = (
        f"Default acquisition log-odds adjustment for the {label(age)} group unless the organism has its own age term."
    )
for age, interval in ONSET_AGES.items():
    SETTINGS[f"sepsis_age_log_odds_{age}"] = f"Age adjustment to sepsis onset log-odds {interval}."
for age, interval in (("0_1", "through age 1"), ("1_18", "after age 1 through 18"),
                      ("18_65", "after age 18 through 65"), ("65_plus", "after age 65")):
    SETTINGS[f"chronic_immunodeficiency_probability_age_{age}"] = (
        f"Chance that immune suppression is chronic when its type is assigned {interval}."
    )
for age in ("infant", "child", "adult", "elderly"):
    for prefix, event in (
        ("infection_non_sepsis", "death from infection without sepsis"),
        ("sepsis_death", "death with sepsis"),
        ("sepsis_recovery", "recovery from sepsis"),
    ):
        SETTINGS[f"{prefix}_log_odds_age_{age}"] = f"Log-odds adjustment for {event} in the {age} group."
    SETTINGS[f"toxicity_age_multiplier_{age}"] = f"Factor on the combined toxicity hazard in the {age} group."
    SETTINGS[f"bacteria_growth_age_multiplier_{age}"] = f"Factor on the daily change in infection level in the {age} group."
for sex in ("female", "male"):
    SETTINGS[f"log_odds_mortality_sex_{sex}"] = f"Background death log-odds adjustment for the {sex} group."
for region in REGIONS:
    place = label(region).title()
    SETTINGS[f"log_odds_mortality_region_{region}"] = f"Background death log-odds adjustment for {place}."
    SETTINGS[f"log_odds_sepsis_onset_region_{region}"] = f"Sepsis onset log-odds adjustment for residents of {place}."
    SETTINGS[f"sepsis_recovery_log_odds_region_{region}"] = f"Sepsis recovery log-odds adjustment for residents of {place}."
SETTINGS["sepsis_recovery_log_odds_region_home"] = "Recovery log-odds for the separate Home lookup. The standard run uses the region of residence."
for number, site in enumerate(("urinary tract", "skin or soft tissue", "respiratory tract", "bloodstream",
                               "intra-abdominal", "central nervous system", "gastrointestinal", "genital or STI",
                               "bone or joint"), 1):
    SETTINGS[f"log_odds_syndrome_{number}_sepsis"] = f"Sepsis onset log-odds adjustment for the {site} syndrome."
for vaccine in ("hib", "meningococcal", "pneumococcal", "pertussis"):
    name = "Hib" if vaccine == "hib" else vaccine
    SETTINGS[f"vaccine_{vaccine}_availability_year"] = f"Calendar year in which the model begins {name} vaccine rollout."
    SETTINGS[f"vaccine_{vaccine}_birth_coverage_target"] = f"Target fraction of births covered by {name} vaccination after rollout."
    SETTINGS[f"vaccine_{vaccine}_rollout_years"] = f"Time in years over which {name} vaccination approaches its target birth coverage."
for test, action in (("bacterial", "bacterial identification"), ("resistance", "susceptibility testing")):
    for suffix, explanation in {
        "available_from_day": "First model day on which {} can be available.",
        "base_rate_per_day": "Baseline daily probability of {} before adoption and patient adjustments.",
        "hospital_multiplier": "Multiplier on the daily probability of {} for patients in hospital.",
        "initial_adoption_rate": "Starting scale of the calendar adoption curve for {}.",
        "max_temporal_multiplier": "Upper scale of the calendar adoption curve for {}.",
    }.items():
        SETTINGS[f"{test}_testing_{suffix}"] = explanation.format(action)
for tier in ("moderate", "high", "very_high"):
    SETTINGS[f"regional_resistance_threshold_{tier}"] = (
        f"Regional resistance fraction at which the {label(tier)} prescribing penalty begins."
    )
    SETTINGS[f"regional_resistance_penalty_{tier}"] = (
        f"Factor on the drug choice score in the {label(tier)} regional resistance band."
    )

# Names in section headings are normalised. The keys themselves can contain
# punctuation, for example "shigella_spp._acquisition_log_odds_baseline".
ORGANISM = {
    "acquisition_log_odds_baseline": "Starting daily acquisition log-odds for this organism. The carriage calculation also starts from this value.",
    "base_bacteria_level_change": "Daily change in infection level before host, syndrome and treatment adjustments.",
    "community_human_reservoir_profile_probability": "Probability that a community infection follows the route that samples resistance profiles from human infections.",
    "initial_infection_level": "Infection level assigned when a new episode begins.",
    "log_odds_hospital_acquired": "Adjustment to infection and carriage acquisition log-odds while in hospital.",
    "log_odds_microbiome_vs_infection": "Carriage-specific offset to the shared acquisition log-odds where a carriage compartment exists.",
    "max_level": "Upper bound on this organism’s simulated infection level.",
    "microbiome_clearance_probability_per_day": "Daily baseline probability that carriage of this organism ends.",
    "drug_cessation_probability": "Daily stopping probability for an identified, continuing clinical indication before regional and syndrome factors.",
    "hospital_resistance_prune_susceptible_percent": "Reduction (%) in the weight given to hospital strains of this organism without a recorded resistance mechanism when sampling resistance profiles.",
    "symptom_onset_base_log_odds": "Daily log-odds of symptom onset at the threshold level once the delay has elapsed.",
    "symptom_onset_threshold_level": "Minimum level for symptom onset. Half this value sets the resolution threshold for general episodes.",
    "sepsis_baseline_log_odds": "Organism-specific daily sepsis onset intercept, replacing the general intercept.",
    "log_odds_sepsis_infection_duration": "Organism-specific change in sepsis onset log-odds per day of infection.",
    "log_odds_sepsis_infection_level": "Organism-specific change in sepsis onset log-odds per unit of infection level.",
    "sepsis_death_log_odds_override": "Adjustment to sepsis death log-odds. The largest applicable organism adjustment is added once per person.",
    "non_sepsis_infection_death_log_odds": "Organism adjustment added to the log-odds of infection death without sepsis.",
    "community_mechanism_reversion_multiplier": "Organism-specific factor on modelled resistance loss in the community.",
    "log_odds_vaccinated": "Organism-specific acquisition log-odds adjustment when the relevant vaccine applies.",
    "treatment_failure_no_second_line_probability": "Chance of stopping after failure without an immediate replacement course for this organism.",
    "background_drug_effectiveness": "Background activity term in the MDR-TB combination rule, scaled by calendar era.",
    "guaranteed_rifampicin_resistance": "A positive value enables the model’s defining rifampicin resistance rule for MDR-TB from 1966.",
    "multi_drug_synergy_multiplier": "Factor on combined activity when the MDR-TB combination criterion is met.",
    "multi_drug_synergy_threshold": "Minimum count of qualifying drugs for the MDR-TB combination rule.",
    "pre_1980_acquisition_multiplier": "Acquisition probability multiplier for years before 1980.",
    "pre_2000_acquisition_multiplier": "Acquisition probability multiplier for 1980–1999.",
    "modern_acquisition_multiplier": "Acquisition probability multiplier from 2000 onwards.",
}
for age, interval in ONSET_AGES.items():
    ORGANISM[f"{age}_sepsis_log_odds"] = f"Extra sepsis onset log-odds for this organism {interval}, added to the general age term."
for age in AGE_GROUPS:
    ORGANISM[f"log_odds_{age}"] = f"Replaces the default acquisition age term for the {label(age)} group."
    for region in REGIONS:
        ORGANISM[f"{region}_log_odds_{age}"] = (
            f"Replaces the {label(region).title()} acquisition age term for the {label(age)} group for this organism."
        )

REGIONAL = {
    "acquisition_log_odds_default": "Regional acquisition adjustment in log-odds for organisms without a specific regional value.",
    "antibiotic_initiation_log_odds": "Regional adjustment to log-odds of starting an antibiotic.",
    "cessation_multiplier": "Regional factor on the daily chance of stopping treatment with a relevant infection.",
    "hospitalization_log_odds": "Home region adjustment to ordinary hospital admission log-odds.",
    "sepsis_mortality_multiplier": "Regional multiplier on daily odds of death with sepsis.",
    "testing_multiplier": "Regional multiplier on daily identification and susceptibility testing probabilities.",
    "travel_multiplier": "Regional factor on the baseline probability of travel.",
}
for age in AGE_GROUPS:
    REGIONAL[f"log_odds_{age}"] = (
        f"Regional acquisition adjustment in log-odds for the {label(age)} group unless the organism has a regional age term."
    )

DRUG = {
    "double_dose_multiplier": "Multiplier on the initial level if the higher starting dose is selected.",
    "initial_level": "Drug level used at initiation and for daily replenishment during treatment.",
    "spectrum_breadth": "Breadth score used to adjust empirical and targeted drug choice.",
    "half_life_days": "Days for residual drug level to halve after treatment stops.",
    "toxicity_death_hazard_per_unit_level": "Daily input to the toxicity hazard per unit of this drug’s level.",
}


def period(year: str | None) -> str:
    return f" before {year}" if year else " unless an earlier period applies"


def inactive_description(section: str, key: str) -> str:
    if section == "inactive.text":
        return "Unused template for risk by age. The model uses numerical values for age effects."
    if section == "inactive.numeric":
        if key.endswith("_age_effect_scaling"):
            return "Unused age-scaling factor. See the current age-group terms."
        if key.endswith(("_daily_symptom_onset_probability", "_symptom_onset_level_multiplier")):
            return "Unused symptom setting. The model uses a delay, a level threshold and a log-odds rule."
        if key.startswith("toxicity_death_"):
            return "Unused mortality term. The model calculates cumulative toxicity from drug levels."
        if key.startswith("drug_level_multiplier_"):
            return "Inactive adjustment to the drug level when two drugs are prescribed together."
        if key.endswith("_testing_adoption_rate_per_year"):
            return "Unused annual testing uptake term. The model uses a curve to describe how testing spreads over time."
        if key.startswith("majority_r_"):
            return "Inactive setting for a moving summary of resistance."
        if key.endswith("_adherence_modifier"):
            return "Unused regional adjustment for adherence to MDR-TB treatment."
        if key.startswith("mdr_tb_") and key.endswith("_mortality_multiplier"):
            return "Unused MDR-TB mortality adjustment."
        if key.startswith("log_odds_sepsis_region_"):
            return "Unused regional sepsis term. The model uses named geographical regions."
        if key.endswith("_drug_cessation_probability"):
            return "Inactive alternative organism name for a treatment stopping probability."
        if key in {"prob_test_r_done", "test_rate_per_day"}:
            return "Unused test probability. See the active identification and susceptibility testing settings."
        if key == "drug_decay_per_day":
            return "Unused daily decay setting. The model calculates drug decay from each drug’s half-life."
        if key == "drug_cefotaxime_for_bacteria_neisseria_meningitidis_initiation_multiplier":
            return "Unused prescribing weight. Cefotaxime has no separate entry in the model drug list."
    if section == "inactive.conditional":
        if key.endswith("mechanismless_resistance_reversion_rate"):
            return "Unused clearance setting for a resistance state that the model does not store."
        if key.endswith("_enhancement_other"):
            return "No configured drug belongs to the Other class."
        if key.startswith("debug_"):
            return "Diagnostic switch that has no effect in a standard run."
        if key == "mechanism_assignment_probability_on_any_r_gain":
            return "Inactive probability of assigning a mechanism when resistance is detected. The model derives resistance from the mechanisms present."
        if key in ORGANISM:
            return "Fallback only. All 42 organisms supply their own value."
    raise ValueError(f"Unrecognised historical setting {section}.{key}")


def describe(section: str, key: str, value: int | float | str) -> str:
    """Resolve the meaning by section and role. Fail on an unreviewed family."""
    if section == "parameters.external_treatment" and "_rate_" in key:
        name, region = key.removeprefix("external_").split("_rate_")
        condition = {"h_pylori": "H. pylori eradication", "ds_tb": "drug-sensitive TB", "rr_tb": "MDR/RR-TB"}[name]
        return f"Provisional {condition} starts per 100,000 per year at ages 15-59 in {region.replace('_', ' ').title()} at full uptake."
    if section.startswith("inactive."):
        return inactive_description(section, key)
    if (key == "retapamulin" or key.endswith("_drug_retapamulin_availability")
            or key == "syndrome_0_empiric_drug_retapamulin_score"):
        return "Inactive topical-only catalogue position. This value cannot enable prescribing (§6.2)."
    if section == "introduction_days":
        return f"Earliest eligible model day for {label(key)}. Regional access and rollout can delay use."
    group = section.removeprefix("parameters.")
    if group.startswith("demography_"):
        match = re.fullmatch(r"demo_(\w+)_age_(neg\d+|\d+)_(neg\d+|\d+)", key)
        if match:
            region, start, stop = match.groups()
            lo, hi = (int(v.replace("neg", "-")) for v in (start, stop))
            return f"Relative sampling weight for {label(region).title()} at initial ages {lo:,} to {hi - 1:,} days."
    elif group.startswith("region_"):
        local = key.removeprefix(group.removeprefix("region_") + "_")
        if local in REGIONAL:
            return REGIONAL[local]
        if local.startswith("drug_") and local.endswith("_availability"):
            drug = label(local.removeprefix("drug_").removesuffix("_availability"))
            return f"Availability weight for {drug} in eligibility checks and prescribing scores."
        if local.endswith("_acquisition_log_odds"):
            name = organism_label(local.removesuffix("_acquisition_log_odds"))
            return f"Regional adjustment to acquisition log-odds for {name}."
    elif group.startswith("syndrome_"):
        local = key.removeprefix(f"syndrome_{int(group.split('_')[1])}_")
        if local == "bacteria_growth_multiplier":
            return "Factor on baseline growth at the primary site before immune control."
        if local == "initiation_multiplier":
            return "Multiplier on routine candidate odds for the dominant visible syndrome."
        match = re.fullmatch(r"empiric_drug_(.+)_score(?:_before_(\d{4}))?", local)
        if match:
            drug, year = match.groups()
            context = "background prescribing" if group.startswith("syndrome_00_") else "empirical treatment"
            return f"Relative score for {label(drug)} in {context}{period(year)}."
    elif group.startswith("organism_"):
        slug = group.removeprefix("organism_")
        local = key.replace("-", "_").replace(".", "").removeprefix(slug + "_")
        if local == "symptom_onset_delay_days":
            days = int(value)
            unit = "day" if days == 1 else "days"
            return f"Minimum infection duration before symptoms can start. The model counts {days} whole {unit}."
        if local in ORGANISM:
            return ORGANISM[local]
    elif group.startswith("drug_"):
        local = key.removeprefix(group + "_")
        if local in DRUG:
            return DRUG[local]
        match = re.fullmatch(r"for_bacteria_(.+)_potency_when_no_r", local)
        if match:
            return f"Baseline activity against {organism_label(match[1])} without acquired resistance, on the model’s 0–1 scale."
        match = re.fullmatch(r"for_bacteria_(.+)_initiation_multiplier(?:_before_(\d{4}))?", local)
        if match:
            return f"Multiplier on this drug’s selection score for identified {organism_label(match[1])}{period(match[2])}."
    elif group == "mechanism_enhancement":
        if key.endswith("_enhancement_multiplier"):
            return "Default contribution of this mechanism to the simulated resistance score where it applies."
        if "_enhancement_" in key:
            return "Class-specific value used in place of the default contribution of this mechanism to resistance (Appendix A.3)."
    elif group == "mechanism_reversion" and key.endswith("_reversion_rate"):
        return "Baseline daily loss term for the named mechanism in the model, before context adjustments."
    elif group.startswith("mechanisms_"):
        if key.endswith("_emergence_rate"):
            return "Baseline coefficient in the model’s emergence calculation for this pair. The final event probability depends on context."
        match = re.search(r"_environmental_floor(?:_before_(\d{4}))?$", key)
        if match:
            return f"Minimum probability of assigning this mechanism from an external source when selecting a resistance profile{period(match[1])}."
    elif group.startswith("hgt_from_") and key.startswith("hgt_prob_") and "_to_" in key:
        return "Base probability for this ordered pair in the model’s within-person transfer calculation (Section 9)."
    elif key in SETTINGS:
        return SETTINGS[key]
    raise ValueError(f"Add a reviewed description for [{section}] {key}")
