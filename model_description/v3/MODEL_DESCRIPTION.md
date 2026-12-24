# AMR Simulation — V3 Technical Model Description

For a new run, see the [run guide](../../README.md). For results from the earlier model, see the [V1 description](../MODEL_DESCRIPTION.md).

## Contents

1. [Overview](#1-overview)
2. [Population and Demographics](#2-population-and-demographics)
3. [Infection Acquisition](#3-infection-acquisition)
4. [Clinical Progression](#4-clinical-progression)
5. [Diagnostic Testing](#5-diagnostic-testing)
6. [Antibiotic Treatment](#6-antibiotic-treatment)
7. [Resistance Dynamics](#7-resistance-dynamics)
8. [Microbiome and Carriage](#8-microbiome-and-carriage)
9. [Horizontal Gene Transfer](#9-horizontal-gene-transfer-hgt)
10. [Mortality](#10-mortality)
11. [Potential future model uses](#11-potential-future-model-uses)
12. [Limitations](#12-limitations)

- [Appendix A — Bacteria, Drugs, Mechanisms and Enums](#appendix-a-bacteria-drugs-mechanisms-and-enums)
- [Appendix B — Parameter Reference](#appendix-b-parameter-reference)
    - [B.1 Global Scalar Parameters](#b1-global-scalar-parameters)
    - [B.2 Drug Properties](#b2-drug-properties)
    - [B.3 Bacteria Properties](#b3-bacteria-properties)
    - [B.4 Drug–Bacteria Potency Matrix](#b4-drugbacteria-potency-matrix)
    - [B.5 Regional Parameters](#b5-regional-parameters)
    - [B.6 Age-Dependent Parameters](#b6-age-dependent-parameters)
    - [B.7 Syndrome Parameters](#b7-syndrome-parameters)
    - [B.8 Clearance Parameters](#b8-clearance-parameters)
    - [B.9 Immunodeficiency, Sex, and Vaccination Parameters](#b9-immunodeficiency-sex-and-vaccination-parameters)
    - [B.10 Resistance Mechanisms](#b10-resistance-mechanisms)
    - [B.11 Horizontal Gene Transfer Matrix](#b11-horizontal-gene-transfer-matrix)
- [Appendix C — Output Specification](#appendix-c-output-specification)
- [Appendix D — Individual-level variable dictionary](#appendix-d-individual-level-variable-dictionary)
    - [D.1 Reading the dictionary](#d1-reading-the-dictionary)
    - [D.2 State and observations](#d2-state-and-observations)
    - [D.3 Daily update rules](#d3-daily-update-rules)
    - [D.4 Finding a V1 variable in V3](#d4-finding-a-v1-variable-in-v3)
- [References](#references)

---



## 1. Overview

**Implementation scope.** This manual describes the V3 base model (`v3_full_horizon`). The ordinary run uses policy 0. V1 options for policy branches, checkpoints and individual journey logs are outside this workflow. In this checkout, `executable_amr` prints guidance and exits. To replay a V1 run, check out its original Git revision.

**What changed from final V1.** The comparison here is with the [final V1 manual](../MODEL_DESCRIPTION.md) at `c437b67`. Earlier revision identifiers in the text identify specific rules checked during development.

| Area | How to interpret V3 |
|---|---|
| Prescribing (§6.1) | V3 drops the extra initiation incentive when only one to four drugs are available. An empty formulary still prevents a start. |
| Profile sampling (§3.4) | Both versions distinguish current circulation from a local archive. V3 uses random priorities for the daily sample and a direct probability calculation for hospital enrichment. Draws and individual trajectories can differ even when the intended probabilities agree. |
| State and timing (§4 and Appendix D) | Workers store a person's infections, carriage and drug exposures separately. A fading infection can still own the episode after leaving active clinical counts. |
| Reporting (Appendix C) | Full output retains the whole requested time series and measures 210 columns that final V1 left at zero. The current comparison set uses the final V1 targets (§12.1). |

### 1.1 Framework structure

This document describes an **individual-based modelling framework** for research on historical infection incidence, antibacterial use, resistance emergence, sepsis and death. Its current application is reconstruction of global resistance emergence. Policy comparison is a potential future use (§11), not an application validated by this description. The document is written for research readers, output analysts and developers who need to understand the implemented assumptions and interpret the reported outputs.

A standard run covers 1930–2025 inclusive, or 96 years of 365 days (35,040 steps). The [committed settings](../../inputs/amr-config.toml) specify 50 million people including future births, `base_seed = "random"` and `workers = "auto"`. Job Runner allocates workers. Standalone execution uses available CPUs. Both limit workers to the cohort size. Record the effective seed and worker count from the run manifest.

Job Runner uses the reviewed Git revision. Rebuild a standalone binary after changing the inputs. An explicit nonzero starting epoch in the advanced interface creates a fresh population at the later date. It does not resume a previous trajectory.

As currently structured, the framework tracks 42 bacterial species, 62 antibiotics (grouped into 39 internal drug classes), and 46 resistance mechanisms. The population is distributed across 6 world regions (North America, Europe, Asia, Oceania, South America, Africa), each with distinct epidemiological, travel, hospitalisation, and healthcare profiles.

The framework aims to capture how bacterial resistance in one individual can affect risk in others in the same region (and accounts for movement between regions). It does not model infection spread dynamically. The model generates infection incidence from configured organism, region, age, carriage, vaccination, care-setting, sanitation-era and selected organism-era terms. Immunodeficiency changes several downstream clinical risks, but the current acquisition formula has no direct immunodeficiency term (Section 3.1).

The simulation advances in discrete daily steps. Each simulated day, every living person in the population is processed through a sequence of mechanistic rules. These rules govern the events that can happen to a person on any given day and include:

- Demographic processes (ageing, births, background mortality)
- Infection acquisition from community, hospital, or endogenous sources
- Infection progression, including potential development of sepsis
- Diagnostic testing — bacterial identification followed by antimicrobial susceptibility testing
- Antibiotic initiation, continuation, and cessation
- Resistance emergence via de novo mutation or horizontal gene transfer
- Mortality from infection, sepsis, or drug toxicity

**One simulated day.** The order below describes when a change can first affect another decision. [Appendix D](#d3-daily-update-rules) connects each stage to its state and implementation.

1. Capture the opening observations, including the profiles to be considered at the next library refresh. Apply vaccination to the entering birth cohort and update age and immune status.
2. Evaluate hospital care and travel. Clear carried sepsis flags that are due to expire, then assess new sepsis.
3. Check ordinary antibiotic stopping and update drug levels. Observe all due response and restart decisions. Failure replacement or abandonment takes precedence over a successful restart, then routine initiation or refresh. Each person has at most one such action. An unsuccessful restart can leave routine initiation available.
4. Process toxicity, mortality and sepsis recovery. Rebuild the drug exposure snapshot for survivors.
5. Evaluate candidate infections and carriage updates. Apply activity to eligible infections (D16). For each organism, assess testing and immune clearance (D17), then update the infection level, symptoms and episode status (D18). A new infection can progress on its acquisition day. Ordinary D16 activity begins on the next eligible day (§4.2).
6. Reconcile clinical episode observations after D18, then process horizontal gene transfer, due follow-up observations and births. Refresh the circulating library from the opening records. Different output families observe different stages (§C.2).

**Stochastic processes.** The model samples events such as infection, testing, treatment and death. A different seed or worker count can change the trajectory. For a replay, retain the exact Git revision, effective seed, actual worker count, model inputs, configuration and run manifest. A single trajectory cannot quantify variability between runs or uncertainty in the parameters, evidence and model structure.

**Calibration and validation status.** V3 has never undergone scientific calibration. The configuration specifies one value for each of thousands of parameters. If V3 inherits a default from an earlier version, that tells us where the value came from. It does not establish how well V3 reproduces observations.

**Evidence and uncertainty.** Selected values and target families were informed by antibiotic-consumption evidence, resistance surveillance, burden estimates and derived calibration anchors, including WHO GLASS, ECDC EARS-Net, CDC AR Threats and GRAM/GBD. Section 12.1 distinguishes reported observations, published estimates, derived anchors and placeholders and records their main interpretation limits. This description does not establish independent validation or suitability for a policy application. Parameter uncertainty is often substantial. A single configuration cannot quantify it. Future policy work would need to explain how it assesses uncertainty in the parameters, random variation, evidence and model structure.


### 1.2 Document structure

The document is organised to follow the progression of an individual through the simulation:

| Section | Content |
|---------|---------------|
| **2. Population** | Who the simulated people are — age, sex, region, and the modelled immunodeficiency state |
| **3. Infection Acquisition** | How people catch bacteria (epidemiology — incidence, risk factors, hospital vs community) |
| **4. Clinical Progression** | What happens once infected — symptoms, syndromes, sepsis |
| **5. Diagnostic Testing** | When and how bacteria and resistance are identified |
| **6. Antibiotic Treatment** | How drugs are started, chosen, dosed, and stopped (empiric and targeted prescribing) |
| **7. Resistance Dynamics** | How bacteria become resistant and how resistance spreads (biology of AMR — mechanisms, selection pressure) |
| **8. Microbiome & Carriage** | Asymptomatic bacterial colonisation |
| **9. Horizontal Gene Transfer** | Bacteria sharing resistance genes (plasmid transfer between species) |
| **10. Mortality** | Case fatality rates, sepsis mortality |
| **11. Potential future model uses** | Prospective research applications and their current status |
| **12. Limitations** | What the framework does not capture / caveats for interpretation |
| **Appendices** | Organism and drug catalogues, selected parameter defaults, output definitions and an individual-level variable dictionary |


Each section describes the modelling choices, their rationale, and the specific rules and parameter values.

---


## 2. Population and Demographics

This section describes the virtual people in the model — who they are, where they live, and the health states they can be in. These characteristics determine each individual's risk of infection, treatment probability, and mortality. Since AMR outcomes differ substantially by age, geography, immune status, and care setting, these host attributes are required for realistic policy evaluation. The host layer is deliberately parsimonious: it represents the host differences most likely to matter for policy questions, rather than a full comorbidity-level clinical phenotyping framework.  Future users may wish to add further details (variables) for each individual.

### 2.1 Initialisation

The population is created at day 0 (representing the calendar year 1930). Each individual is assigned:

- **Age.** A joint region and age-band draw is followed by a draw of an integer age in days within the band. Negative ages represent future births. A person reaching zero enters the population at the close of that step and first participates in ordinary disease rules on the next step. Some future births fall beyond the run horizon.
- **Birth sex**: Male or female, assigned with equal probability.
- **Region**: Sampled from demographic weights reflecting the global population distribution.

Region and age are sampled jointly from 108 configured weights (6 regions × 18 age bands, `demo_{region}_age_{band}`), rather than from an independent region-share parameter. Summing and normalising the current weights gives the following regional shares. The whole-cohort column includes people assigned a negative initial age who will be born later; the initially living column is restricted to people whose initial age is zero or greater.

Where a table in this document includes a **Citation / source** column, that citation should usually be read as support for the presence, direction, or broad ordering of the modeled effect rather than as a claim that the exact configured value is taken directly from a single empirical estimate.

| Region | Share of whole configured cohort | Share among people initially living |
|--------|---------------------------------:|------------------------------------:|
| Asia | 58.8% | 51.3% |
| Africa | 18.7% | 17.1% |
| Europe | 9.4% | 14.9% |
| North America | 7.2% | 9.5% |
| South America | 5.3% | 5.8% |
| Oceania | 0.6% | 1.3% |

*UN DESA Population Division (2024) provides the demographic context. The percentages use the configured sampling weights. References to `775ab76` identify an earlier V1 comparison snapshot. Use the Git revision recorded for each run to identify its actual inputs.*

These are model sampling weights, not a literal census reconstruction of any single year. The difference between the two columns arises because the configured negative-age weights also shape future births over the simulation horizon. Their broad regional ordering is informed by the United Nations World Population Prospects 2024 (UN DESA Population Division, 2024). The table describes initial sampling probabilities, not achieved regional population shares or age profiles among survivors in later years.

The regions differ in antibiotic availability, hospital capacity, testing rates, and the prevalence of specific pathogens. A person's region shapes nearly every aspect of their simulated clinical journey.

### 2.2 Ageing and age categories

Each day, every individual's age increments by one day. The model groups people into age categories that determine their risk profiles, reflecting the reality that risk of infection, presentation, and outcome differ substantially across the age spectrum.

**General age categories** (used for most risk calculations):

| Age Category | Age Range | Clinical relevance |
|--------------|-----------|-------------------|
| Infant | 0–1 year | Immature immune system, high infection susceptibility |
| Preschool | 1–5 years | Frequent respiratory and enteric infections |
| School Age | 5–18 years | Generally lowest infection risk |
| Young Adult | 18–50 years | Reference group for most risk calculations |
| Middle Age | 50–70 years | Increasing comorbidities |
| Elderly | 70+ years | Immunosenescence, highest mortality risk |



The onset calculation distinguishes ages 0 through 28 days inclusive. Sepsis recovery and infection mortality use the whole first year as their youngest band. See the exact boundaries below.

Likewise, the broad 70+ category compresses clinically important heterogeneity within later life: the risk of poor infection outcomes rises further with increasing age, especially above age 80. We retain a single elderly category, while continuous age effects and the separate sepsis/mortality classification capture part of that additional late-life risk.


**Age boundaries in the clinical rules**

Each year here is exactly 365 days. The comparisons use the person's age in days at the rule, before rounding to a displayed age.

| Band | Sepsis onset | Sepsis recovery and infection mortality |
|---|---|---|
| 1 | Birth through day 28 inclusive | Birth to under 1 year |
| 2 | Day 29 through the exact 18-year day | 1 to under 18 years |
| 3 | After the 18-year day through the exact 65-year day | 18 to under 65 years |
| 4 | After the 65-year day | 65 years and older |

For example, someone on their 65th birthday belongs to band 3 for onset and band 4 for recovery and mortality. The [clinical rules](../../src/engine_v3/clinical.rs) and [mortality rules](../../src/engine_v3/mortality.rs) implement these boundaries independently.



### 2.3 Immunodeficiency

Since immunocompromised hosts — from HIV, chemotherapy, transplantation, advanced frailty — face substantially greater clinical vulnerability (Fishman JA, 2007; Taplitz RA et al., 2018), the model captures selected consequences through two types of immunosuppression. The current acquisition equation does not include a direct immunodeficiency term; the state instead affects testing, treatment initiation, infection growth and clearance, sepsis, and mortality.

**Temporary immunosuppression** represents a reversible period of increased vulnerability. The daily recovery probability is `0.01`, equivalent to a mean duration of 100 days if this process acts alone.

Pregnancy is not currently represented as a separate maternal immunologic state within this immunosuppression framework, but future users of the framework may wish to incorporate this.

**Chronic immunosuppression** represents longer periods of vulnerability. Its daily recovery probability is `0.0012`. The model can therefore record recovery from either type.

At initialisation each cohort member has a 5% probability of an immunodeficiency state, controlled by `immunosuppression_startup_seed_fraction`. This includes people assigned a future birth date.

For someone without immunodeficiency the two onset inputs, 0.00005 and 0.00006, sum to a daily onset probability of 0.00011. The engine then assigns the type according to age. The probability of a chronic episode is 0.30 through the first birthday, 0.20 thereafter through age 18, 0.40 after 18 through age 65 and 0.60 above 65. These boundaries include the exact birthday in the younger band. See [Appendix B.9](#b9-immunodeficiency-sex-and-vaccination-parameters) and the [life event rules](../../src/engine_v3/lifecycle.rs).

These immunodeficiency probabilities should be read as part of a **composite infection-vulnerability state**, not as literal prevalence estimates of formal immunodeficiency diagnoses. The model therefore aggregates classic immunodeficiency, transplant medicine, chemotherapy-related neutropenia, advanced HIV, frailty, and other clinically important causes of impaired host defence into one tractable state variable (Fishman JA, 2007; Taplitz RA et al., 2018).

**How immunodeficiency affects the clinical risks:**

The table below summarises all the ways immunosuppression changes a person's trajectory through the model. Each effect has a real-world clinical rationale:

| Effect | Parameter | Value | Clinical effect |
|--------|-----------|-------|-----------------------------|
| Antibiotic initiation | `antibiotic_initiation_log_odds_immunodeficiency` | +0.2 | Also removes the no-indication penalty and allows the prophylaxis route in the absence of symptoms (§6.2). |
| More diagnostic testing | `testing_immunosuppressed_multiplier` | ×2.5 | Clinicians investigate more aggressively in immunocompromised hosts |
| Higher sepsis risk | `log_odds_sepsis_onset_immunosuppressed` | +0.7 | Approximately twice the daily odds of developing sepsis for a given bacteria level |
| Harder to recover from sepsis | `sepsis_recovery_log_odds_immunosuppressed` | −1.0 | ~2.7× lower odds of daily recovery, reflecting poor immune clearance |
| Higher mortality from sepsis | sepsis death log-odds | +1.5 | Approximately 4.5 times the daily odds of sepsis death |
| Higher mortality from drug toxicity | `toxicity_immunosuppressed_multiplier` | ×2.5 | Higher risk reflecting drug interactions and organ dysfunction |
| Higher background mortality | `log_odds_mortality_immunosuppressed` | +0.916 | Approximately 2.5 times the daily odds of background death |


Clinically, severely immunocompromised patients often also receive broader empiric antibiotic cover, sometimes extending to agents such as carbapenems or aminoglycosides because of opportunistic pathogens, resistant organisms, repeated prior antibiotic exposure, and heavier healthcare contact. The current model does not encode a separate immunodeficiency-specific bonus for broad-spectrum drug selection. Instead, that real-world tendency is captured indirectly through the model's general empiric preference for broader-spectrum therapy, increased testing, higher sepsis risk, higher hospitalization exposure, and a small constrained prophylaxis pool for some immunocompromised hosts.

**Log-odds.** Many sections describe probabilities on the log-odds (logit) scale. In parameter names, `log_odds` can also denote the effect of a covariate. An additive change in log-odds is a log odds ratio.

- A probability of 50% corresponds to log-odds of 0.
- Negative log-odds mean the event is unlikely (log-odds of −2 ≈ 12% probability; −4 ≈ 2%).
- Positive log-odds mean the event is likely (log-odds of +2 ≈ 88%; +4 ≈ 98%).
- The model adds together multiple log-odds terms (e.g., a baseline term, an age term, a severity term) and then converts the total into a probability using the standard logistic function.

For example, the selected initiation terms for a symptomatic, hospitalised, septic person with immunodeficiency sum to −5.5 + 6.2 + 6.5 + 0.7 + 0.2 = 8.1. This is a subtotal. The syndrome, region, current treatment, identification status and eligibility checks in §6.1 also matter.

### 2.4 Hospitalisation

Given the concentration of resistant organisms, broad-spectrum antibiotic use, and vulnerable patients in hospital settings (Magill SS et al., 2018), the model simulates daily admission decisions, length of stay, and the elevated risks of nosocomial infection.

**Admission criteria.** Each day, the model calculates a probability of hospital admission for every individual using a logistic model. The key factors are:

| Factor | Log-odds contribution | Interpretation |
|--------|----------------------|---------------|
| Baseline (healthy person) | −10.4 | Very low daily risk (~0.003%) |
| Age | +0.02 per year | Older patients are progressively more likely to be admitted |
| Symptomatic infection (severity > 3.0) | +9.5 | Severe symptomatic infection materially increases admission probability even without sepsis |
| Sepsis | +13.0 | Sepsis is a strong driver of admission, producing near-immediate inpatient escalation in most cases |
| Reported resistance to the organism's marker drug | +2.0 | A positive reported marker result contributes to the admission calculation (§5.4). |
| Regional healthcare access | Varies | Uses the region of residence. |


A successful treatment start or refresh can also lead to admission. The rule distinguishes drugs requiring inpatient management from drugs eligible for outpatient parenteral antimicrobial therapy (OPAT). The latter have a probabilistic admission rule and do not themselves prevent discharge (§6.2).


**Length of stay.** Discharge requires no infection above `INFECTION_EPS` and no current discharge-blocking drug. With the default sepsis safeguard, any remaining sepsis flag also blocks discharge. An eligible patient has a 0.28 daily discharge probability. The 30-day fallback applies only when eligible. For example, a patient still ineligible on day 30 can stay longer and will be discharged on the first subsequent eligible assessment. The approximate mean of 3.6 days applies only to the daily probability acting alone. Some drugs can trigger admission without blocking discharge (§6.2).

**Regional healthcare access:**

Hospital access varies substantially across regions. The model uses regional modifiers that adjust the admission threshold:

| Region | Modifier | Interpretation | Citation / source |
|--------|----------|---------------|-------------------|
| Europe | +0.6 | Highest access (universal healthcare systems) | WHO UHC fact sheet, 2025; World Bank, `SH.MED.BEDS.ZS` |
| North America | +0.5 | Good access | WHO UHC fact sheet, 2025; World Bank, `SH.MED.BEDS.ZS` |
| Oceania | +0.4 | Good access in developed areas | WHO UHC fact sheet, 2025; World Bank, `SH.MED.BEDS.ZS` |
| Asia | 0.0 | Reference baseline (mixed access) | WHO UHC fact sheet, 2025; World Bank, `SH.MED.BEDS.ZS` |
| South America | −0.2 | Variable access | WHO UHC fact sheet, 2025; World Bank, `SH.MED.BEDS.ZS` |
| Africa | −0.5 | Most limited hospital capacity | WHO UHC fact sheet, 2025; World Bank, `SH.MED.BEDS.ZS` |



These modifiers should be read as a qualitative ordering of effective hospital access rather than literal estimates of admission probabilities. The ranking is consistent with broad cross-country differences in service coverage and infrastructure documented by WHO's universal health coverage monitoring framework and the World Bank's hospital-bed indicator, which show persistent between-country variation in effective access to care and inpatient capacity even as global service coverage has improved over time (World Health Organization UHC fact sheet, 2025; World Bank, `SH.MED.BEDS.ZS`).

Negative values mean patients are *less* likely to be admitted — not because they are less sick, but because hospital bed capacity is limited. This matters for AMR because patients who cannot access hospital care may not receive appropriate antibiotics or diagnostics, whereas international sepsis-care programmes have associated better structured in-hospital and ICU bundle delivery with lower hospital mortality (Evans L et al., 2021; Levy MM et al., 2010).




**Nosocomial (hospital-acquired) risks:**

The effect of hospitalisation on acquisition varies by organism. Section 08 of the [configuration](../../inputs/amr-config.toml) lists the organism-specific terms.

| Organism group | Sign of hospital term | Interpretation |
|----------|-----------------------------------------|-----------------|
| Organisms with a positive hospital term | Positive | Hospitalisation raises the daily acquisition odds, with a separate value for each organism. |
| Organisms with no hospital effect | Zero | The hospital term leaves the underlying log-odds unchanged. |
| Organisms with a negative hospital term | Negative | Hospitalisation reduces the odds. A low probability remains distinct from a categorical exclusion. |



Hospital status enters three distinct logistic calculations. It adds 0.262 to background mortality log-odds, 0.5 to sepsis onset log-odds and 0.8 to sepsis recovery log-odds. Each effect multiplies the odds within its own calculation. The model does not separately simulate admission to intensive care.


### 2.5 Travel

Since international travel is a well-established vector for AMR importation — as illustrated by ESBL-producing *E. coli* acquired by European travellers in South and South-East Asia (Arcilla MS et al., 2017) — the framework needs a cross-region mixing mechanism.

The framework simulates this by giving each person a daily probability of travelling to another region (`0.0002` per day).  Travel frequency varies by region of origin, reflecting real-world patterns:

| Region | Travel multiplier | Rationale |
|--------|------------------|-----------|
| Europe | ×3.5 | High international travel rates |
| North America | ×3.0 | High travel, large business travel |
| Oceania | ×2.5 | Geographic distance drives air travel |
| Asia | ×1.5 | Rapidly growing travel volumes |
| South America | ×0.8 | Moderate travel rates |
| Africa | ×0.3 | Lowest international travel rates |

Source:  UN Tourism, 2025; World Bank, `ST.INT.DPRT`; World Bank, `IS.AIR.PSGR`


These multipliers are intended as a semi-quantitative ranking of cross-region mixing intensity, not as literal estimates of per-capita trip counts. The ordering is supported by broad regional patterns in UN Tourism's global and regional tourism dashboard and World Bank indicators for international tourism departures and air passenger volumes, which collectively show very high international mobility in Europe and North America, strong air-travel dependence in Oceania, rapid growth but substantial heterogeneity across Asia, intermediate volumes in South America, and lower outbound tourism and aviation intensity across much of Africa (UN Tourism, 2025; World Bank, `ST.INT.DPRT`; World Bank, `IS.AIR.PSGR`).

Travel can begin only at home and outside hospital. The model samples a destination other than the person's home region from an origin-specific distribution. The scheduled visit lasts 30 days, counting the departure day as day one. The destination affects acquisition and drug availability while the person is away.

**Age and location during travel.** The acquisition rule uses the effective region on the day of exposure. It applies that region's organism and age adjustments. A visitor and a resident with the same modelled acquisition context therefore use the same acquisition calculation. The engine does not assign a separate traveller-specific hazard on the basis of their origin. Residence continues to determine several other quantities, including the regional terms for sepsis onset and recovery.

---



## 3. Infection Acquisition

This section describes how people in the model acquire bacterial infections. A person can acquire bacteria from three main sources: the community (e.g., food, water, close contacts), the hospital environment (e.g., ventilators, catheters, other patients), or their own body (bacteria they are already carrying asymptomatically can flare into active infection). The model captures all three pathways, but it does so through a deliberately compressed acquisition architecture that preserves the main epidemiological distinctions needed for long-run AMR policy analysis rather than every route-specific exposure mechanism.

The production `CurrentDemography` initialisation starts with no active infections, no carriage and an empty circulating-profile library; infections and carriage are introduced by the daily acquisition rules. `SyntheticStress`, which is used for internal stress tests and benchmarks rather than the production scientific trajectory, deliberately pre-seeds infection and carriage records. This distinction matters when interpreting early-run resistance: an empty profile library contributes no sampled profile, although separately configured exogenous floors and the MDR-TB acquisition rule can still introduce mechanisms.


### 3.1 Community acquisition

A person can have concurrent infections with different bacteria. For a given bacterium, any positive infection level blocks a new episode, even while the level is at or below the clinical threshold (§4.2). Only after the old record retires can the same person acquire that organism again. For an eligible pair the following factors enter the daily acquisition calculation.

- **Baseline acquisition rate** for the specific bacterium — some bacteria (e.g., *E. coli*) cause infections far more frequently than others (e.g., *L. monocytogenes*)
- **Region** — infection rates vary by geography due to climate, sanitation, and population density
- **Age** — infants and the elderly are more susceptible to most infections; sexually transmitted infections peak in young adults
- **Current carriage of the same bacterium** — a bacterium-specific log-odds term can raise the chance that carriage progresses to active infection
- **Disruption in an existing C. difficile carrier** — the current antibiotic-associated disruption reservoir adds a bounded active-infection log-odds term
- **Vaccination** — a bacterium-specific log-odds term reduces acquisition for vaccinated birth cohorts
- **Care setting and sanitation era** — hospital status adds a bacterium-specific term and selects a separate historical sanitation trajectory
- **Selected organism-era multipliers** — MDR tuberculosis and *N. gonorrhoeae* use explicit piecewise calendar multipliers after the logistic probability is calculated

Immunodeficiency is not a direct covariate in the current acquisition equation: the equation has no immune-status input or coefficient. The state instead changes testing, treatment initiation, bacterial growth and clearance, sepsis, and mortality. Those downstream mechanisms can affect future acquisition only indirectly when they change a modeled acquisition input or whether a person-bacterium pair is eligible for a new episode; they do not constitute a hidden immune-status acquisition multiplier.


| Variable pattern | Function |
|------------------|-----------------|
| `{bacterium}_acquisition_log_odds_baseline` | Baseline log-odds for this organism |
| `{region}_{bacterium}_acquisition_log_odds` | Regional adjustment, with a regional default if supplied |
| `{bacterium}_log_odds_{age_category}` | Organism-specific age effect, falling back to the default for that age |
| `{bacterium}_{region}_log_odds_{age_category}` | Organism-specific regional age effect, falling back to `{region}_log_odds_{age_category}` |

For bacterium $b$, the daily probability is the logistic transform of the additive baseline, region, age, region-by-age, historical sanitation, vaccination, same-bacterium carriage and (when hospitalised) hospital-acquisition log-odds. For an existing *C. difficile* carrier, the bounded disruption term defined in Section 3.3 is added on the same log-odds scale. The applicable MDR-TB or gonococcal calendar multiplier is then applied and the result is bounded to $[0,1]$. The carriage state used here is the state at the start of the bacterium's update; same-day carriage changes occur later. The model computes these hazards without simulating direct contacts between people.

#### Vaccination

V3 stores a vaccination flag for each person and organism. On the first active day of an entering cohort, the model uses that year's rollout probability for each available vaccine before acquisition. Protection applies to infection and carriage. The model does not simulate waning, boosters or catch-up campaigns.

The vaccine layer currently supports four bacterial vaccines:

| Vaccine | Target bacterium | Availability year | Target birth-cohort coverage | Rollout (years) | Acquisition log-odds effect | Reduction in acquisition odds |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Pneumococcal | *Streptococcus pneumoniae* | 2000 | 75% | 20 | -1.4 | 75.3% |
| Meningococcal | *Neisseria meningitidis* | 1981 | 55% | 20 | -2.0 | 86.5% |
| Hib | *Haemophilus influenzae* | 1985 | 85% | 15 | -1.8 | 83.5% |
| Pertussis | *Bordetella pertussis* | 1948 | 82% | 20 | -1.4 | 75.3% |

Vaccination affects acquisition in two places:

- **Infection acquisition**: if an individual is vaccinated against bacterium *b*, the model adds `log_odds_vaccinated` for that bacterium to the infection-acquisition log-odds.
- **Microbiome / carriage acquisition**: the same log-odds adjustment is applied when modelling asymptomatic carriage acquisition.

Each target bacterium has its own `{bacterium}_log_odds_vaccinated` value (table above); the global fallback `log_odds_vaccinated = -2.0` applies only to a bacterium without its own value. The organism-specific effects in the table are model-scale parameters, not direct estimates of clinical vaccine efficacy for a single product, serotype, endpoint, or dosing schedule. This distinction is particularly important because the model represents all *H. influenzae*, rather than Hib alone, and applies the pertussis effect to acquisition even though acellular pertussis vaccination can protect against disease more strongly than against colonisation. Vaccination does **not** directly modify bacterial growth after infection has started, symptom onset, sepsis progression, mortality, treatment choice, or transmission. It is therefore best interpreted as a static reduction in susceptibility rather than a full immune-history or herd-immunity model.

Under the current default parameter map, vaccination is active rather than dormant: each vaccine has a non-zero target birth-cohort coverage and a rollout duration.



#### Age and region interactions

The six age bands in §2.2 enter the [acquisition calculation](../../src/engine_v3/acquisition.rs) through **additive log-odds**. V3 adds an organism-age term and a regional age term to the organism and region baselines. Where an organism-specific regional age value exists, it replaces the regional age term. There is no extra syndrome multiplier in this calculation. The syndrome is sampled only after a candidate passes prevention.

The baseline is shared by infection and carriage acquisition. Separate terms distinguish the two outcomes (§3.1 and §4.4). For that reason the acquisition intercept in Appendix B.3 cannot, on its own, be read as the observed annual infection incidence. See [Appendix B.6](#b6-age-dependent-parameters) for the resolved age terms.

### 3.2 Hospital acquisition

Since hospitals concentrate nosocomial pathogens — *Acinetobacter* and *Pseudomonas* on ventilators, *Staphylococcus* (including coagulase-negative staphylococci) and *Enterococcus* on central lines, *C. difficile* in antibiotic-exposed patients — the model uses separate hospital-specific acquisition parameters (`{bacteria}_log_odds_hospital_acquired`) for each species.

These hospital-acquisition terms are best interpreted as semi-quantitative rankings of nosocomial exposure pressure rather than directly sourced empirical estimates. That is consistent with the way global AMR surveillance systems aggregate routine clinical microbiology data: they show that healthcare-associated pathogen mixes differ systematically from community mixes, but with large between-country differences in sampling intensity, bed capacity, case mix, and laboratory coverage (World Health Organization GLASS dashboard, accessed 2026; World Health Organization Global antibiotic resistance surveillance report, 2025).

EUROBACT-2 illustrates the importance of the denominator. The investigators enrolled adults with hospital-acquired bloodstream infection treated in intensive care ([Tabah A et al., 2023](https://doi.org/10.1007/s00134-022-06944-2)). The distribution of organisms in this cohort describes the mix among severe cases. Estimating the probability of acquisition would also require the total time at risk across all eligible patients, including those who remained uninfected.

For pathogens whose transmission is overwhelmingly sexual or foodborne, the current configuration makes hospital acquisition extremely unlikely through large negative hospital log-odds. It does not apply a categorical route override: if one of these rare acquisition draws is accepted while the person is hospitalised, the model records the episode as hospital-acquired and uses the hospital resistance-profile stratum. A diagnosis in hospital is not itself reclassified; the acquisition-setting flag records the person's care setting at the accepted acquisition transition.


### 3.3 Carrier-derived infection

Asymptomatic carriage (see Section 8) can give rise to endogenous infection when commensal organisms transition to an active infection site. This pathway is important for AMR because:

- The carried bacteria may already be resistant (having been selected by previous antibiotic courses)
- A person who already carries the organism can contribute to the incoming infection profile. This is a separate draw from sampling a circulating profile.

#### Disruption-associated C. difficile progression

For a person who is eligible for a new infection episode and already carries
`clostridioides_difficile`, the current person-level microbiome-disruption
reservoir adds this term to active-infection acquisition log odds:

$$
\Delta \ell_{\mathrm{CDI}} = \min(\max(D, 0)\alpha, \ell_{\max}).
$$

`D` is the dimensionless disruption reservoir after that day's active-drug
input and decay update. `alpha` is
`cdiff_carrier_progression_log_odds_per_disruption` (default 0.25 log-odds per
disruption unit), and `l_max` is
`cdiff_carrier_progression_max_log_odds` (default 1.0 log-odds). Both parameters
are constrained nonnegative when loaded. Zero disruption, coefficient, or cap
therefore disables the additional contribution. The defaults are exploratory
model coefficients; their empirical adequacy has not been established.

The term is evaluated only for the exact *C. difficile* carrier state used by
the existing infection-acquisition law. It is added after the ordinary
same-organism carriage term and before the logistic conversion, using the same
keyed infection-acquisition draw. The updated disruption reservoir is visible,
but carriage acquired later in the same daily update is not. This contribution
does not change carriage acquisition or clearance, other organisms, resistance
inheritance, treatment, existing-therapy prevention, state shape, or draw
multiplicity.

#### Inheritance from existing carriage

Two probabilities govern the carriage contribution to a candidate infection. They do not govern the disruption term above.

| Parameter | Value | Interpretation |
|-----------|-------|---------------|
| `carrier_resistance_inheritance_probability` | 0.50 | 50% chance that the carrier-inheritance pathway fires at all — when it does, individual mechanisms are copied from the microbiome to the infection compartment |
| `infection_from_microbiome_dampening` | 0.70 | Per-mechanism transfer probability: each mechanism in the microbiome has a 70% chance of being copied to the infection site, reflecting that not all colonising lineages successfully transition to the infection site |

The first draw applies to the whole candidate. If it succeeds, a separate draw is made for each eligible carried mechanism absent from the candidate. A copied mechanism enters the infection's full set without automatically entering the majority set. The model checks the completed candidate against existing therapy **before** accepting an infection (§6.8).



### 3.4 Resistance at acquisition

A draw under §3.1 creates a **candidate**. The model assembles the incoming profile before it knows whether existing therapy will prevent that infection. The source routes below describe simulation categories. They do not trace contacts between named people.

![Assembly of a candidate infection profile](../resistance_profile_at_acquisition.svg)

*Figure 3a. Profile assembly.* The diagram ends before prevention. A candidate that fails the prevention check contributes no accepted infection, even if a profile was sampled. The hospital path also checks its local archive as described below.

**Step 1 — Stored library of circulating resistance profiles and prevalence tracking**

The [profile reservoir](../../src/engine_v3/profile_reservoir.rs) has a separate library for each effective region, current care setting and organism. V3 records the opening state of active infections above `INFECTION_EPS` before the day's clinical updates. Each contributes its majority profile, including an empty profile where appropriate. A continuing infection can contribute on successive days. The sample therefore represents infection-days. A new infection can contribute only at a later opening snapshot.

Final V1 merged worker samples using hypergeometric draws. V3 gives each fresh observation a keyed random priority and retains the highest priorities across workers, up to 1,000 per stratum. This samples observations across the whole stratum without giving each worker an equal quota. The two implementations need not select identical records.

At refresh, V3 stochastically rounds the number of old entries to retain, selects survivors uniformly and fills vacancies from the merged fresh sample. Both retention settings are 0.999. That gives an existing entry a marginal half-life of about 693 refreshes. This describes memory in the library, separate from the duration of carriage in a person.

![Daily refresh of the circulating profile library and its separate archive](../resistance_profile_library_lifecycle.svg)

*Figure 3b. Library refresh.* Reading from left to right, the day's collection uses opening observations. The archive sees the merged fresh sample before retention can discard any of those entries. Only the current library supplies the prevalence used in prescribing.

**Local persistence.** For each region, organism and setting, V3 remembers the first complete profile in the merged fresh sample to represent each previously unrecorded mechanism. It stores distinct profiles once. When several first observations coincide, their priority order decides which one is recorded. This also works when the current library is full. The archive can supply a later draw even after all current profiles have disappeared.

At a profile request, V3 consults the archive of the **requested** setting first. For a non-empty archive and enabled sampling, its probability is `min(v / (n + v), cap)`, where `n` counts the active candidates selected under Step 3 before weighting. The defaults are `v = 10` and `cap = 0.10`. A successful draw returns one uniformly chosen distinct archived profile. Otherwise the model tries the current library. The archive itself contributes no entries to current prevalence estimates.

Because the stored profile library includes both resistant and susceptible profiles, the **prevalence** of resistance to any given drug can be estimated directly from it: for each stored profile, the model checks whether at least one recorded mechanism would affect that drug, and the resistant fraction across all stored profiles gives the current prevalence estimate. The same stored profile library therefore supplies both the profiles sampled at acquisition and the prevalence estimates used later by prescribing logic (Section 6).

**Hospital sampling.** Hospital enrichment changes the weights of existing profiles in the active candidate pool. Let `R` and `S` denote counts with and without a represented mechanism, and let `p` be `hospital_resistance_prune_susceptible_percent` divided by 100. When `R > 0`, the probability of selecting a profile with a mechanism is `R / (R + (1 − p)S)`. For 10 such profiles, 90 empty profiles and `p = 0.5`, this is 10/55. V3 samples the category directly, then a profile within that category. Final V1 obtained the same weighting by repeated proposals and rejection. If all profiles are empty the draw is uniform, including at 100% pruning.

**Step 2 — Community dilution**

Clinical samples tend to over-represent resistant strains because susceptible infections are more likely to resolve quickly, generate less urgent microbiology, and be under-sampled in surveillance systems. To account for the fact that many community acquisitions are not drawn from the same resistant pool seen in clinical sampling, the model applies a per-bacterium **community resistance dilution factor** (`community_human_reservoir_profile_probability`). The term "dilution" is therefore a source-mixture shorthand, not a direct multiplier applied to resistance after a strain has been sampled.

Operationally, the factor is the probability that a community-acquired infection is treated as coming from the local human circulating profile library. If the random check fails, sampling from that library is skipped and the acquisition enters the exogenous/no-profile path. Static environmental and dynamic ratchet probabilities may add mechanisms on that path; later pathways such as same-person carriage inheritance can also add mechanisms independently. The former universal acquisition guard has been removed. The factor therefore limits how much local human AMR is inherited directly from the profile library. It is not intended to force every non-human source to be susceptible: organisms whose food-chain, wastewater, or human-faecal source already carries substantial resistance are assigned higher human-reservoir values, supported by explicit exogenous probabilities, or both. This dilution step is only applied to community-acquired infections; hospital-acquired infections are always treated as drawing from a human-associated circulating pool.

The factor is assigned by broad ecological category, reflecting the strength of each organism's link to the circulating human reservoir and to resistant exogenous reservoirs. The categories can overlap. The numerical ranges in the table describe model assumptions. They do not provide direct empirical estimates of the fraction of infections attributable to each source.

| Category | Human-reservoir profile probability | Example bacteria | Interpretation |
|----------|---------------:|------------------|-----------|
| Environmental or waterborne | 0.30 | *A. baumannii*, *Pseudomonas*, *Stenotrophomonas*, *Burkholderia*, *Legionella*, *V. cholerae* | Community acquisition has a substantial exogenous component |
| Food-, water-, or mixed exogenous acquisition | 0.30–0.95 | *Campylobacter*, iNTS, *Yersinia*, *Listeria*, *S. Typhi*, *S. Paratyphi*, *Shigella* | Food, water, animal, or other acquisition sources outside the current local human-infection profile library remain important, to differing degrees |
| Healthcare-associated | 0.30–0.80 | *C. difficile*, *Enterobacter*, *Citrobacter*, *Serratia*, *Morganella*, *Proteus*, *P. stuartii*, *S. epidermidis*, *K. pneumoniae*, *E. faecium*, *E. faecalis* | Community acquisitions retain a material exogenous component while resistance is amplified in hospitals; the two enterococci use 0.80 in the current configuration |
| Endogenous flora or human-associated | 0.60–1.00 | *E. coli*, *S. aureus*, *S. pneumoniae*, *B. fragilis*, *H. influenzae*, *H. pylori* | Community strains substantially reflect recent human ecology |
| Obligate human pathogen or STI | 1.00 | *N. gonorrhoeae*, *Chlamydia*, *Mycoplasma*, *Treponema*, MDR-TB, *Bordetella* | The community source is treated as the human circulating reservoir |

The global fallback for `community_human_reservoir_profile_probability` is 0.30. Appendix B.3 lists the bacterium-specific values.

**Step 3 — Select one complete profile on the human-reservoir route**

Profiles preserve the co-occurrence of mechanisms within a sampled record. The active pool depends on the requested care setting. Its size enters the archive calculation in Step 1.

**Community infection.** Use the local community pool when it has entries. Otherwise use the local hospital pool. After an unsuccessful archive draw, sample the selected pool uniformly.

**Hospital infection.** With enrichment enabled, use the hospital pool alone if it contains a profile with a mechanism. Otherwise combine the hospital and community pools, using whichever is available if one is empty. This check depends on current contents and can recur later in a run. Apply the weighting in Step 1 only after an unsuccessful hospital archive draw. With pruning set to zero the ordinary setting-first sampler applies.

**Carriage.** Carriage has a separate inheritance gate (§8.2). A hospital carriage request uses ordinary setting-first sampling without hospital enrichment. A sampled profile updates carriage only. A later infection can inherit from that carriage through §3.3.

If neither active pool has an entry and the archive supplies none, this route contributes an empty profile. Subsequent candidate assembly can still use the person's existing carriage.

**Policy scope.** V3 runs the baseline with `counterfactual_resistance_multiplier` fixed at 1.0 and makes no extra sampling draw for this gate. Descriptions of alternative multiplier values and policy branches refer to the earlier V1 framework. They are outside the V3 run settings.


**Step 4 — Alternative community source**

For a community candidate assigned to the exogenous route, the model uses the larger of the two configured contributions for each eligible mechanism (§7.7–7.8). This route is an alternative to sampling a human profile.

$$\text{effective floor} = \max(\text{environmental floor}, \text{ratchet floor})$$

The **environmental floor** is configured only for selected bacteria-mechanism pairs and represents resistance maintained outside the local human circulating pool, for example in agricultural, food-chain, wastewater, or other exogenous reservoirs (see Section 7.7). The **ratchet floor** is dynamic and is derived from stepped historical peak values in the acquiring region's stored community profile library (see Section 7.8). Despite the word “floor,” both values are Bernoulli mechanism-assignment probabilities on each exogenous acquisition. They provide reseeding pressure but do not mathematically guarantee that resistance prevalence across all infections remains above the same percentage.

V3 has no universal reseeding guard or automatic *S. aureus* lineage-completion step. The historical controls for those rules are absent from the committed inputs.

**Step 5 — Complete the candidate**

For the model's MDR/RR-TB stratum from 1966, the configured rifampicin rule applies to the prospective profile. A positive setting enables the rule. The value 0.90 is an enable condition in the implementation, not a separate 90% draw. See §5.4 for the scope of this stratum.

V3 then evaluates the same-person carriage contribution in §3.3. For a drug, the combined model effect of the applicable mechanisms in the full profile is

$$\text{any\_r} = 1 - \prod_{m : \text{mechanism\_any}_m = \text{true}} (1 - e_m)$$

where each term is the applicable enhancement for that drug (§7.2). The symbols in this equation describe logical membership. V3 represents the set with a mask and shares derived drug values through a profile identifier ([Appendix D](#d2-state-and-observations)).

**Step 6 — Prevention and establishment**

Existing treatment is assessed against the completed incoming profile (§6.8). If prevention succeeds, the candidate is discarded. Otherwise the model samples the syndrome, creates the episode and records the accepted acquisition. A profile-sampling event and an accepted acquisition are distinct observations.

#### Resistance appearance and expression summary

The full infection set (`mechanism_any`), majority subset (`mechanism_majority`) and carriage set (`mechanism_microbiome`) are the conceptual labels used in this table. The full infection set determines `any_r`, while the majority subset supplies a profile to the daily sample. [Appendix D](#d4-finding-a-v1-variable-in-v3) maps these V1 labels to the V3 stores.

| Pathway | When it runs | What changes in the model | Interpretation |
|---------|--------------|---------------|----------------|
| Human-reservoir profile sampling | New infection passes the human-reservoir draw | Records the sampled mechanism profile in `mechanism_any` and `mechanism_majority` | Acquisition of an already-circulating strain genotype |
| Hospital-enriched profile sampling | Hospital-acquired active infection with hospital enrichment configured | Records a hospital-weighted sampled profile in `mechanism_any` and `mechanism_majority` | Makes already-observed resistant ward profiles more likely to be selected without creating new combinations |
| Community dilution | Community-acquired infection before profile sampling | Determines whether the acquisition draws from the human circulating profile library at all | A failed draw does not itself add resistance; it sends the acquisition to the exogenous/no-profile path |
| Static environmental floors | Community acquisition not sampled from the human reservoir | Records one or more mechanisms as present in `mechanism_any` and `mechanism_majority` | Explicit exogenous reseeding for configured bacteria-mechanism pairs |
| Dynamic ratchet floors | Same exogenous path, for mechanisms below the configured reversion-rate threshold | Records one or more mechanisms as present in `mechanism_any` and `mechanism_majority` | Uses stepped historical regional cache peaks as exogenous reseeding probabilities; does not impose a hard prevalence bound |
| MDR-TB rifampicin rule | MDR-TB acquisition from 1966 onward when the gate is enabled | Sets rifampicin-applicable mechanisms in `mechanism_any` and `mechanism_majority` | Enforces the rifampicin resistance shared by MDR-TB and RR-TB in the model's MDR/RR-TB stratum |
| Same-person microbiome inheritance | Candidate infection before prevention when the person already carries the same organism | Copies eligible mechanisms from `mechanism_microbiome` into `mechanism_any` only | Carrier-to-infection bridge; copied mechanisms start as active-infection minority mechanisms |
| De novo infection emergence | Existing active infection under drug pressure | Adds newly emerged mechanisms to `mechanism_any` | Within-host emergence under selection; majority status can follow later under drug pressure |
| De novo microbiome emergence | Existing carriage with at least one positive-level active drug applicable to an absent mechanism | Gives each eligible mechanism one daily emergence roll and records successful transitions in `mechanism_microbiome` | Carriage-compartment emergence under binary drug pressure without multiplying the daily rate by the number of selecting drugs |
| Microbiome mechanism reversion | Existing carriage, evaluated independently for each present mechanism when no positive-level active drug is clinically applicable to that bacterium-mechanism pair | Removes successful transitions from `mechanism_microbiome` and recalculates `microbiome_r` | Effective loss of an unselected carriage mechanism; pressure selecting another mechanism does not block the transition |
| Majority-strain evolution | Existing active infection with at least one active drug applicable to a minority mechanism | Gives each eligible mechanism one daily promotion roll and records successful transitions in `mechanism_majority` | Converts a minority resistant subpopulation into the dominant/circulating strain without multiplying the daily rate by the number of selecting drugs |
| Infection-microbiome transfer | Existing positive episode and carriage with different profiles, from the first eligible activity day | Copies mechanisms so `mechanism_any` and `mechanism_microbiome` contain the combined profile | Within-host spillover between active infection and carriage |
| HGT | After the per-bacterium loop, between co-present bacteria | Adds transferable donor mechanisms to each recipient compartment where that organism is present: `mechanism_any` for active infection and `mechanism_microbiome` for carriage | Inter-species mechanism transfer, scaled by context and donor majority/minority status |
| Mechanism-to-drug propagation | After mechanism changes | Recalculates `any_r` and/or `microbiome_r` from the mechanisms recorded as present | Drug-level resistance is recalculated according to which mechanisms affect which drugs |

---



## 4. Clinical Progression

Once a person has acquired a bacterial infection, the model simulates the clinical course: which body site is affected, how the infection grows, whether it progresses to sepsis, and whether the body can clear it without treatment. The level of syndromic and host detail is chosen to support policy comparisons around antibiotic resistance rather than attempting to model the clinical course of each infection in high level detail.


### 4.1 Syndrome assignment

When a person develops an active infection, the model assigns an **anatomical syndrome**. This assignment is consequential because syndrome determines:

- **Empiric drug choice** (prescribing guidelines differ by site — see Section 6.2)
- **Drug penetration** (varies by tissue — see Section 6.4)
- **Replication rate** (e.g. bloodstream supports rapid growth; bone does not)
- **Sepsis and mortality risk** (bloodstream infections are far more dangerous than skin infections)

The 10 syndromes correspond to the major infectious disease presentations encountered in clinical microbiology:

| Syndrome | Index | Examples in clinical practice |
|----------|-------|------------------------------|
| UTI | 1 | Simple UTI, pyelonephritis — the most common bacterial infection |
| Skin/soft tissue | 2 | Cellulitis, wound infections, abscesses |
| Respiratory | 3 | Community-acquired and hospital-acquired pneumonia |
| Bloodstream | 4 | Bacteraemia, line-related infections |
| Intra-abdominal | 5 | Peritonitis, appendicitis, diverticulitis, cholangitis |
| CNS | 6 | Meningitis, brain abscess — drugs must cross the blood-brain barrier |
| Gastrointestinal | 7 | Gastroenteritis, food poisoning |
| Genital/pelvic | 8 | Sexually transmitted infections, pelvic inflammatory disease |
| Bone/joint | 9 | Osteomyelitis, septic arthritis — slow to resolve, needs prolonged treatment |
| Other | 10 | Device-related infections, undifferentiated febrile illness |

One syndrome is sampled once when a new infection episode is accepted. The integer values below are both the configured raw weights and percentages: every organism row sums to 100, so no further normalisation changes them. They are $P(\text{syndrome}\mid\text{organism})$, not weights for inferring an organism from a syndrome. Within each row, the displayed order is the configured order. The sampler maps its uniform 64-bit draw to an integer roll from 0 through 99 and selects the first cumulative weight strictly greater than that roll. Omitted syndrome cells therefore have probability zero. The selected syndrome remains attached to the episode until it clears.

All 42 organisms in the live catalogue have an explicit row below. A name outside that catalogue would use the implementation's defensive fallback, syndromes 1 through 10 in index order at 10% each; the fallback is not used for any current catalogue organism. Syndrome index 0 is reserved for no active syndrome and is not a possible result of these presentation rows. The [syndrome table verification](../../docs/syndrome_table_verification.md) gives the exact catalogue identifiers, source blobs, comparison scope, and complete-surface verification.

| Organism | Syndrome probabilities (%) |
|----------|----------------------------|
| *S. aureus* | skin 35; bloodstream 25; bone/joint 15; respiratory 10; intra-abdominal 8; UTI 5; CNS 2 |
| *S. pneumoniae* | respiratory 74; CNS 16; bloodstream 8; other 2 |
| *S. pyogenes* | skin 50; respiratory 25; bloodstream 15; bone/joint 5; intra-abdominal 3; UTI 2 |
| *S. agalactiae* | bloodstream 40; CNS 25; UTI 15; skin 10; respiratory 5; intra-abdominal 5 |
| *E. faecalis* | UTI 50; bloodstream 25; intra-abdominal 15; skin 5; respiratory 3; bone/joint 2 |
| *E. faecium* | UTI 45; bloodstream 30; intra-abdominal 15; skin 5; respiratory 3; bone/joint 2 |
| *E. coli* | UTI 55; bloodstream 20; intra-abdominal 12; gastrointestinal 8; skin 3; respiratory 2 |
| *K. pneumoniae* | respiratory 40; UTI 25; bloodstream 20; intra-abdominal 10; skin 3; gastrointestinal 2 |
| *Enterobacter* spp. | UTI 35; respiratory 25; bloodstream 20; intra-abdominal 10; gastrointestinal 5; skin 5 |
| *E. cloacae* | bloodstream 30; respiratory 25; UTI 25; intra-abdominal 12; gastrointestinal 5; skin 3 |
| *Citrobacter* spp. | UTI 30; respiratory 25; bloodstream 20; intra-abdominal 15; gastrointestinal 5; skin 5 |
| *Serratia* spp. | respiratory 35; UTI 25; bloodstream 20; intra-abdominal 10; skin 5; gastrointestinal 5 |
| *Proteus* spp. | UTI 60; bloodstream 15; respiratory 10; intra-abdominal 8; skin 4; gastrointestinal 3 |
| *Morganella* spp. | UTI 50; bloodstream 20; respiratory 15; intra-abdominal 8; skin 4; gastrointestinal 3 |
| *Providencia stuartii* | UTI 70; bloodstream 18; skin 7; intra-abdominal 3; respiratory 2 |
| *P. aeruginosa* | respiratory 45; bloodstream 25; UTI 15; skin 8; intra-abdominal 5; bone/joint 2 |
| *A. baumannii* | respiratory 40; bloodstream 25; UTI 15; intra-abdominal 10; skin 5; gastrointestinal 5 |
| *S. maltophilia* | respiratory 50; bloodstream 32; skin 10; UTI 5; intra-abdominal 3 |
| *S. epidermidis* | bloodstream 55; bone/joint 20; skin 15; UTI 5; CNS 3; other 2 |
| *S. Typhi* | bloodstream 45; gastrointestinal 40; intra-abdominal 8; respiratory 4; CNS 2; other 1 |
| *S. Paratyphi A* | bloodstream 40; gastrointestinal 45; intra-abdominal 8; respiratory 4; CNS 2; other 1 |
| invasive non-typhoidal *Salmonella* spp. | bloodstream 50; gastrointestinal 30; intra-abdominal 10; bone/joint 5; respiratory 3; CNS 2 |
| *Shigella* spp. | gastrointestinal 95; bloodstream 3; intra-abdominal 1; other 1 |
| *V. cholerae* | gastrointestinal 98; intra-abdominal 1; other 1 |
| *C. jejuni* | gastrointestinal 80; bloodstream 8; intra-abdominal 7; respiratory 3; other 2 |
| *Y. enterocolitica* | gastrointestinal 80; intra-abdominal 12; bloodstream 4; respiratory 2; other 2 |
| *C. difficile* | gastrointestinal 92; intra-abdominal 7; other 1 |
| *N. gonorrhoeae* | genital/pelvic 85; intra-abdominal 8; bloodstream 3; other 4 |
| *C. trachomatis* | genital/pelvic 80; intra-abdominal 10; bloodstream 5; other 5 |
| *M. genitalium* | genital/pelvic 85; UTI 10; intra-abdominal 3; other 2 |
| *T. pallidum* | genital/pelvic 55; bloodstream 15; CNS 15; intra-abdominal 5; other 10 |
| *H. influenzae* | respiratory 75; CNS 15; bloodstream 7; other 3 |
| *M. catarrhalis* | respiratory 90; bloodstream 7; other 3 |
| *N. meningitidis* | CNS 65; bloodstream 25; respiratory 8; other 2 |
| *B. pertussis* | respiratory 95; CNS 3; bloodstream 1; other 1 |
| *H. pylori* | gastrointestinal 85; intra-abdominal 10; bloodstream 3; other 2 |
| *B. fragilis* | intra-abdominal 65; bloodstream 20; skin 10; genital/pelvic 3; other 2 |
| MDR *M. tuberculosis* | respiratory 82; CNS 5; other 5; bloodstream 3; intra-abdominal 3; bone/joint 2 |
| *L. monocytogenes* | CNS 50; bloodstream 30; gastrointestinal 10; intra-abdominal 5; respiratory 3; UTI 2 |
| *M. pneumoniae* | respiratory 95; other 3; CNS 2 |
| *L. pneumophila* | respiratory 98; other 2 |
| *B. cepacia* complex | respiratory 85; bloodstream 10; other 5 |



#### How syndromes affect disease behaviour

Each syndrome modifies two key aspects of the infection:

- **Syndrome antibiotic-initiation odds ratio** — how strongly symptoms at that site increase the odds of antibiotic initiation once the infection has become symptomatic. A patient with bacteraemia (×16) or meningitis (×14) is much more likely to start antibiotics than a patient with a simple UTI (×6).
- **Bacterial growth rate multiplier** — how fast the bacteria replicate at that body site. Bacteria in the bloodstream (×1.4) multiply faster than bacteria embedded in bone (×0.85).

| Syndrome | Antibiotic-initiation odds ratio | Growth multiplier | Clinical rationale |
|----------|-----------------------------|--------------------|-------------------|
| UTI | ×6.0 | ×1.0 | Common symptomatic outpatient presentation; dysuria and fever usually prompt treatment once symptoms emerge |
| Skin | ×6.0 | ×1.1 | Painful cellulitis, wound infection, and abscesses are commonly brought for treatment |
| Respiratory | ×10.0 | ×1.2 | Dyspnoea and fever drive rapid presentation |
| Bloodstream | ×16.0 | ×1.4 | Systemic toxicity and rapid incapacitation create a near-immediate treatment imperative |
| Intra-abdominal | ×10.0 | ×1.15 | Severe pain and systemic upset usually drive prompt review even if progression is not as explosive as bacteraemia |
| CNS | ×14.0 | ×1.3 | Severe headache, altered mental status, meningism, and neurological compromise should trigger urgent assessment |
| GI | ×8.0 | ×1.1 | Diarrhoea, vomiting, abdominal pain, and dehydration drive presentation |
| Genital | ×12.0 | ×0.9 | Symptomatic urethritis, cervicitis, PID, and genital ulcer disease often prompt treatment, but asymptomatic infections must still first cross the symptom threshold |
| Bone/joint | ×4.0 | ×0.85 | Important to treat once recognized, but many bone and joint infections are slower and less immediately explosive |
| Other | ×4.0 | ×1.0 | Catch-all for clinically recognized infections that usually merit treatment but lack a more urgent syndrome-specific cue |



### 4.2 Infection dynamics

To reflect the continuum from initial infection to sepsis, the model tracks a numerical **infection level** — an abstract measure of bacterial burden — that rises and falls over time, rather than using only a binary infected/uninfected state. Physical episode ownership and active clinical infection are distinct: a person/bacterium episode continues to own its pair while its record exists, whereas active clinical membership requires a level strictly greater than `INFECTION_EPS` (0.001). A still-positive record at or below that threshold is a retained low-level episode; it blocks reacquisition but is excluded from active clinical, symptom and diagnostic memberships. A sepsis flag present at a positive down-crossing is retained until the next early sepsis-onset stage, as described in Section 4.3.

- **Starting level**: When a person first acquires an infection, the bacterial load is low (`initial_infection_level` = 0.01).
- **Daily level update**: The configured per-bacterium baseline level change is multiplied by the syndrome, age and current immunodeficiency growth multipliers. The aggregated current antibiotic activity is multiplied by the episode's response multiplier and by `min(old_level, 1)`. The model then applies `new_level = clamp(old_level + adjusted_baseline_change - adjusted_antibiotic_effect, 0, bacterium_max_level)`. This is an abstract additive level update, not a claim of exponential within-host population growth.
- **MDR-TB multidrug bonus**: for MDR *M. tuberculosis* only, the daily antibiotic term is increased when enough concurrently used drugs each qualify on their own.
  - *Qualifying drug.* A drug with a positive current level qualifies when its baseline potency (`potency_when_no_r`), current level, initial level, syndrome penetration and the infection's current `any_r` for that drug are finite. Potency, levels, penetration and `max_resistance_level` must also be positive. Finally its site-effective activity, `potency × min(level × penetration / initial_level, 10) × (1 − clamp(any_r / max_resistance_level, 0, 1))`, must be above 0 and at least `resistance_combination_minimum_site_effective_activity` (0.15). That is the same threshold the protective-combination rule uses (Section 7.3).
  - *Bonus.* If at least `mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold` (2) drugs qualify, the bonus is the summed drug activity × (`mdr_mycobacterium_tuberculosis_multi_drug_synergy_multiplier` − 1), with multiplier 2.5, plus `mdr_mycobacterium_tuberculosis_background_drug_effectiveness` (0.8) × an era factor. The era factor is 0.01 before simulation year 1944, 0.3 from 1944 to before 1966, and 1.0 from 1966. Simulation year is 1930 + day/365.
  - *How it is applied.* The bonus is added to the summed drug activity before the response multiplier and the `min(old_level, 1)` scaling, so the level update uses (summed activity + bonus) × response multiplier × `min(old_level, 1)`. The summed activity covers every drug with a positive level. Once the qualifying count is met, the multiplier therefore scales the summed activity of all those drugs, including drugs that do not qualify on their own; the qualifying test only decides whether the bonus applies. The background term represents treatment activity not captured by the explicitly modelled drugs.
  - *Acquisition day.* The bonus also applies on the day an infection is acquired, because the level update runs on that day too. A new infection's stored drug activity is still zero on that day (its explicit activity is first computed on the next day), while the qualifying test reads current drug levels and resistance. A qualifying new MDR-TB infection therefore receives only the era-scaled background term on its acquisition day.
  - *Where it does not apply.* The bonus is not added to per-drug or per-bacterium activity outputs, to carriage clearance, or to resistance-emergence or selection calculations. It does count towards the drug-assisted resolution test in Section 4.4.

  V3 follows the qualifying rule recorded in V1 revision `775ab76`. Earlier V3 revisions omitted this bonus.
- **Symptom onset**: Symptoms are stochastic and organism-specific. An active episode is ineligible until its configured minimum duration and burden threshold are reached (defaults: 1 day and level 0.5). On each eligible day until symptoms latch, the model draws from a logistic probability with default base log-odds −1.73 and adds 0.5 log-odds for each burden unit above the threshold; organism overrides replace these defaults. The value 3.0 is instead the separate hospital-admission severity threshold and does not deterministically trigger symptoms.

The current *H. pylori* symptom-onset base log-odds override is −2.0. This setting is a model input. It does not provide a direct empirical estimate of the daily probability of symptomatic disease. Its per-cell scientific provenance and adequacy have not been independently established; this uncertainty does not by itself show that the implemented stochastic symptom-onset mechanism is wrong.

This mechanism matters for AMR because there is a window between acquiring an infection and becoming symptomatic during which bacteria can replicate before treatment is initiated.

Within the late infection stage, D17 testing and the infection-clearance draw use the resident pre-update episode. D18 majority-mechanism reversion then runs before the level update for every resident episode, including a newly acquired episode whose D16 activity is deferred until the next day. Reversion changes majority state without deleting the retained mechanism-presence state. Level progression, symptom onset, threshold-transition cleanup and physical retirement follow; HGT occurs later.


### 4.3 Sepsis

Sepsis — the dysregulated host response to infection carrying high mortality (Singer M et al., 2016; Evans L et al., 2021) — is modelled as a distinct state that substantially increases both treatment urgency and death risk.

Each day, for each active infection that is not already septic, the model calculates the probability of progression to sepsis using a logistic model. The daily log-odds of sepsis onset combine organism virulence, bacterial burden, infection duration, infection site/syndrome, host vulnerability, region, and medical-care status. These terms are additive on the log-odds scale.

| Component | Parameter(s) | Current value / pattern | Interpretation |
|-----------|--------------|-------------------------|----------------|
| Per-bacterium baseline | `<bacterium>_sepsis_baseline_log_odds` | 38 explicit intercepts. Four organisms use the −10.5 global fallback. | See [Appendix B.3](#b3-bacteria-properties) for values. They describe onset at the reference conditions. |
| Bacterial burden | `<bacterium>_log_odds_sepsis_infection_level`; fallback `log_odds_sepsis_infection_level` | Default +0.93 per unit of infection level. Current organism-specific overrides include smaller level effects for *S. epidermidis* (+0.04) and *S. maltophilia* (+0.08). | Higher simulated bacterial burden increases daily sepsis-onset risk. |
| Duration of infection | `<bacterium>_log_odds_sepsis_infection_duration`; fallback `log_odds_sepsis_infection_duration` | Default +0.005 per day since acquisition. Current organism-specific overrides include *S. epidermidis* (+0.005) and *S. maltophilia* (+0.012). | Longer-standing infections gradually become more dangerous, especially if not brought under control. |
| Age and bacterium-age interaction | `sepsis_age_log_odds_baseline`, `sepsis_age_log_odds_neonatal`, `sepsis_age_log_odds_pediatric`, `sepsis_age_log_odds_young_adult`, `sepsis_age_log_odds_elderly`, plus `<bacterium>_<age_category>_sepsis_log_odds` | General age terms: baseline 0.0; neonatal (≤28 days) +1.10; pediatric (>28 days to 18 years) +0.18; young adult (>18 to 65 years) 0.0; elderly (>65 years) +0.69. Selected organisms add extra age-specific deltas, e.g. neonatal GBS, neonatal *E. coli*, pediatric pneumococcus/*H. influenzae*/*N. meningitidis*, elderly pneumococcus/*E. coli*/*Klebsiella*/*Pseudomonas*/*Acinetobacter*/VRE/*S. aureus*, and young-adult meningococcus/*S. aureus*. | Captures both general host vulnerability and pathogen-specific age patterns. The model specifies the detailed organism-age terms as assumptions. They do not measure case fatality. |
| Syndrome / infection site | `log_odds_syndrome_<id>_sepsis` | No-syndrome/unspecified (0): 0.0 by code path. UTI (1): −2.0; skin/soft tissue (2): −1.0; respiratory (3): 0.0; bloodstream (4): +1.5; intra-abdominal (5): +0.8; CNS (6): +1.2; gastrointestinal (7): −0.5; genital (8): −1.5; bone/joint (9): +0.5; other (10): defaults to 0.0 because no explicit sepsis value is configured. | Allows the same bacterium to carry different sepsis risk depending on the clinical syndrome: for example, *E. coli* bacteraemia is very different from uncomplicated lower UTI. |
| Region | `log_odds_sepsis_onset_region_<region>`; `Region::Home` hard-coded neutral | North America −0.3; Europe −0.3; Oceania −0.3; Asia −0.1; South America −0.1; Africa +0.1; Home 0.0. | Represents broad differences in early recognition, healthcare access, sanitation, treatment delay, and resource availability. The regional modifiers describe model assumptions. They do not measure regional sepsis rates. |
| Immunodeficiency | `log_odds_sepsis_onset_immunosuppressed` | +0.7 if the person currently has an immunodeficiency state; otherwise 0.0. | Immunocompromised people have higher daily risk of progressing from infection to sepsis. |
| Hospitalisation | `log_odds_sepsis_onset_hospitalized` | +0.5 if the person is currently hospitalised; otherwise 0.0. | Hospitalised people are a higher-risk case mix and often have more severe or device-associated infections. |
| Not currently under medical care | `log_odds_sepsis_onset_not_under_care` | +1.0 unless the person is taking any antibiotic, is hospitalised, or has a bacterium identified for a still-active infection; otherwise 0.0. This is a person-level supportive-care proxy and does not require the antibiotic or test to concern the particular bacterium whose sepsis risk is being evaluated. | Represents the nonspecific benefits of clinical attention, monitoring, oxygen, fluids, and other supportive care in addition to antimicrobial treatment. |
| Special *H. pylori* handling | Hard-coded onset override in `ClinicalProgressionProgram::sepsis_onset_probability` plus `helicobacter_pylori_sepsis_baseline_log_odds` | If *H. pylori* is the only active infection, its daily sepsis-onset probability is forced to 0.0. Its baseline is also set to −500.0, so it has effectively no intrinsic sepsis propensity in normal model use. | Keeps *H. pylori* as a localized chronic disease/gastric-cancer organism rather than a classic invasive sepsis pathogen. Other active organisms in polymicrobial infection can still cause sepsis through their own calculations. |

The logistic transform gives the daily probability for an eligible infection. See §10.2 for the separate mortality calculation. The configured intercepts are model assumptions.

**Sepsis recovery.** After mortality, each surviving septic infection is considered separately. If its level is at or below `INFECTION_EPS`, sepsis clears without a recovery draw. Otherwise, once sepsis has lasted at least one day, that infection receives the daily logistic recovery draw. Recovery log-odds are the sum of a 0.0 baseline, infection level × −0.3, +0.8 in hospital, an age term (infant −0.5, child +0.4, adult 0.0, older adult −0.7), −1.0 for immunodeficiency, and a home-region term: North America +0.4, Europe +0.4, Oceania +0.3, Asia +0.1, South America +0.1, Africa −0.7, or Home 0.0. The regional term uses the person's home region, including while travel changes the current region. The regional table in Appendix B.5 now labels this input explicitly. The table records the coefficients used in the calculation. It does not establish independent validation of each coefficient.

**Sepsis at the active-to-lingering boundary.** When a septic infection falls from strictly above `INFECTION_EPS` to a positive level at or below it during the later level update, its physical episode remains owned. Symptom, diagnostic and other active clinical memberships are stripped, but the sepsis flag and its counters remain through the end-of-step stocks and the next hospital evaluation. A sparse pending-clear list then clears the lingering flag at the start of the next sepsis-onset stage, before new onset draws, treatment and mortality. Physical zero, immune clearance and death still remove the state immediately through canonical retirement. An ordinary rebound occurs after that early clear and must earn sepsis again through the onset rule. The post-mortality low-level clear remains a defensive guard for stale or seeded inconsistent state.

Testing reads each organism before its own later level update. The carried sepsis flag preserves the person's testing context when a level fades. The clinical observer reconciles surviving episodes after the level update. An owned low-level infection can still receive a recalculated treatment effect even when it contributes no active-infection activity observation. This is why an output of zero need not mean the progression rule ignored the episode.

**How to count sepsis.** The headline measure (`sepsis_episode_onset_people_count`) counts a person when their number of septic infections rises from zero to one. A second organism becoming septic during an existing episode adds an organism onset but no additional person onset. If sepsis resolves while an infection persists, another onset can count on a later day. Consequently a person can contribute more than once during the four-year comparison window.

| Question | Observation |
|---|---|
| How many people entered a sepsis episode today? | Person-level onsets (B07), used for the annualised headline in paper Figure 1. |
| Which organisms had new onsets? | Organism-level onset events, used in Supplementary Figure S8. Recurrence means the count can exceed new acquisitions. |
| How many people have sepsis at the end of the day? | End-of-step flags (B06), including the temporary carry described above. |
| What treatment was present at onset? | The organism episode observer (B21–B22) uses the onset day for context and subsequent delay or outcome. |

**Comparison with hospital surveillance.** In US hospitals, sepsis incidence rose over time when investigators used diagnosis codes but showed no significant trend when they used clinical evidence of presumed infection with acute organ dysfunction ([Rhee C et al., 2017](https://doi.org/10.1001/jama.2017.13836)). A comparison with Figure 1 therefore needs both a case definition and a counting rule. A hospital admission with two separate onsets can contribute twice to the model count and only once to a count of admissions with sepsis.


### 4.4 Natural clearance and microbiome dynamics

This part of the model contains two related but distinct processes:

**When carriage is updated.** Ordinary carriage acquisition, clearance, mechanism emergence and mechanism reversion for a bacterium are evaluated only on days when the person has no infection episode of that bacterium. An episode means an infection record with a positive level, including a fading level at or below `INFECTION_EPS`. While an episode exists, this carriage work and its scheduling are suspended. The carriage acquisition date is unchanged, so elapsed carriage duration still includes the suspended days. When the episode retires (level exactly zero, or an immune-clearance event), surviving carriage resumes ordinary updates from the following day; there is no ordinary carriage draw on the retirement day itself. Two processes can still change carriage mechanisms during an episode: the infection–carriage exchange (Section 8.2) and HGT (Section 9). Drug-assisted infection resolution has its own carriage-clearance draw, described below. On a day without an episode, carriage acquisition is evaluated before ordinary clearance, so a new carriage episode can clear on the day it is acquired. In v3 this is implemented by `infection_episode_blocks_carriage` and `resume_carriage_after_infection_episode` (`src/engine_v3/genotype_epoch.rs`). This rule matches the V1 comparison at `775ab76`.

- **Microbiome or carriage clearance**: `default_microbiome_clearance_probability_per_day` = 0.01 is the default daily chance of losing asymptomatic carriage from the microbiome reservoir, with bacteria-specific overrides for organisms that are known to persist much longer or clear more quickly. This baseline 1% per-day clearance corresponds to an average carriage duration of ~100 days before spontaneous clearance, though many pathogens are configured with longer duration times.
- **Duration penalty on carriage clearance**: `carriage_duration_log_odds_coefficient` = −0.01 per day, capped by `carriage_duration_max_log_odds_effect` = −2.0, applies to microbiome carriage. The rationale is that long-established colonization becomes harder to dislodge because organisms have had time to occupy a stable niche, form biofilms, and adapt to the host environment (Trampuz A et al., 2005), reflecting that a bacterium that has been carried for 200 days is substantially harder to clear spontaneously than one only acquired 1 day ago.
- **Antibiotic effect on ordinary carriage clearance**: on an eligible carriage-update day, each drug whose current level exceeds 0.1 has an effective activity of potency × level × (1 − carriage resistance `microbiome_r` / `max_resistance_level`). Each such activity above 0.1 adds `antibiotic_clearance_log_odds_per_unit_activity` = 0.5 log-odds per unit to the daily carriage-clearance log-odds. Syndrome penetration and infection-compartment resistance are not used.
- **Drug-assisted carriage clearance**: when an infection episode retires through drug action and the person also carries the same bacterium, `microbiome_clearance_probability_on_drug_treatment` = 0.80 is the probability of also clearing that carriage in one separate draw. A resolution counts as drug-assisted only when all of the following hold:
  - there was no immune-clearance event;
  - the previous infection level was above 0 and the new level is 0 or below;
  - the adjusted antibiotic effect exceeds 1e-6. That effect is the summed drug activity plus any MDR-TB multidrug bonus (Section 4.2), multiplied by the episode's response multiplier and by min(previous level, 1).

  A successful draw clears carriage presence, the carriage acquisition date, the carriage mechanisms and `microbiome_r`, and counts as a carriage clearance on that day. Otherwise carriage resumes ordinary updates from the next day. The 0.80 is therefore a conditional probability per drug-assisted resolution in a carrier of the same bacterium. It does not mean that 80% of all treated infections clear carriage. Immune-clearance resolutions, and resolutions whose final drug effect is 1e-6 or less, get no extra carriage draw. The draw follows the V1 comparison at `775ab76`. Earlier V3 revisions resumed carriage without it.
- **Carriage reporting.** The reporting split for new carriage uses the exposure snapshot above 0.1. The clearance split uses current treatment membership. These two counts can classify residual drug exposure differently. See [the reporting reference](../../docs/v3_full_output_reporting_reference.md#zeros-missingness-and-deliberate-differences).

**Infection resolution.** Infection level changes each day according to the additive update in §4.2. Before that update, the model samples an immune-clearance event from a logistic hazard whose log-odds combine the configured base, bacterium, age, immunodeficiency and level terms with `0.25 × stored episode-duration days`. This duration is the infection episode's progression counter, not time on treatment. The current level term is `clearance_level_log_odds_per_unit × max(level, 0)` (default coefficient −0.3).

Physical resolution occurs only when the updated level reaches exact zero or the immune-clearance event succeeds. A positive level at or below `INFECTION_EPS` is instead a retained low-level episode: the physical owner and progression state remain, ordinary same-pair reacquisition stays blocked, and the episode may later grow above the active threshold again. On the down-crossing, active clinical, symptom and diagnostic state is removed; sepsis follows the next-onset-stage clear in Section 4.3. A rebound must earn those states again through the ordinary rules. This infection process is not controlled by `default_microbiome_clearance_probability_per_day`.

Clinical studies can observe a different sequence of events. In a trial of treatment for *C. difficile* infection, initial clinical cure rates were similar between groups, yet recurrence was less frequent after fidaxomicin than after vancomycin ([Louie TJ et al., 2011](https://doi.org/10.1056/NEJMoa0910812)). Symptoms alone cannot distinguish a retained episode that becomes active again from a new acquisition after clearance.

This distinction matters for AMR because there can be a delay between infection acquisition and symptom-driven treatment. During that untreated interval, bacteria continue replicating, and resistant subclones can emerge or expand within the infecting population before antibiotics are started. Before treatment begins, the dominant process is therefore untreated growth and diversification rather than antibiotic selection.

---



## 5. Diagnostic Testing

The model separates bacterial identification from antimicrobial susceptibility testing (AST). It represents the delay before identification, an opportunity to request AST, and the time until the panel is ready. These are daily model events. They do not capture the full range of laboratory turnaround times.

We do not attempt to reproduce the full heterogeneity of specimen quality, breakpoint revision, platform-specific AST performance, MIC levels, or local reporting conventions; instead we include the parts of the laboratory pathway most likely to alter prescribing and therefore policy-relevant resistance dynamics.

The FAST randomised trial in Gram-negative bacteraemia illustrates why the time to a treatment change and the time to effective therapy are separate outcomes. Rapid testing shortened the median time to escalation or de-escalation by 14 hours. Across the trial population, investigators found no difference in median time to effective therapy or improvement in the primary 30-day outcome ([Banerjee R et al., 2026](https://doi.org/10.1001/jama.2026.5487)). Changes within a day can be difficult to detect at the model's daily resolution.


### 5.1 Historical introduction

Two dates govern access to laboratory information in the simulation. They are historical modelling conventions.

| Technology | Available from | ~ Calendar year | Clinical context |
|------------|---------------|-----------------|-----------------|
| **Bacterial culture** | Day 5,478 | ~1945 | Basic culture techniques became routine in the mid-20th century |
| **Antimicrobial susceptibility testing (AST)** | Day 9,131 | ~1955 | Standardised AST methods (e.g., disc diffusion) followed about a decade later (Bauer AW et al., 1966) |



Before the first date the model cannot identify an organism through testing. Between the two dates it can identify the organism and use targeted prescribing without a susceptibility result. After the second date, an identified organism can also have an AST panel ordered. Access does not guarantee either observation.

After each technology becomes available, its base testing rate is multiplied by a logistic adoption curve. Culture uses a 40-year curve with lower asymptote 10%, midpoint 20 years after availability, and maximum multiplier 100%; AST uses a 50-year curve with lower asymptote 5%, midpoint 25 years after availability, and the same maximum. Because the logistic component is already positive at the availability date, the actual multipliers on that date are about 14.3% and 9.5%, respectively. An optional per-organism `{bacterium}_test_availability_year` can delay identification further; no such overrides are present in the live defaults, so the hook is inert unless a declared configuration supplies one.


### 5.2 The testing process

A successful identification draw records the organism immediately. There is no separate pending culture order. AST, by contrast, has an order date and a result date.

| Step | Parameter | Value | Interpretation |
|------|-----------|-------|-------------|
| **Bacterial identification delay** | `test_delay_days` | 3 days | Bacterial identification cannot be recorded until 3 days after infection acquisition. This is a simplified aggregate representation of specimen collection, culture, and identification. |
| **AST result delay** | `resistance_test_result_delay_days` | 2 days | Once AST is ordered following bacterial identification, its result panel remains pending for 2 days. Treatment selection cannot use that panel during the pending interval. |
| **Reporting error** | `test_r_error_probability` | 2% per drug result | At panel completion an error replaces a value below `INFECTION_EPS` with 0.25 and any other value with zero. Without an error the panel retains the model value at that time. |



For each identified infection the AST state is unrequested, pending or ready. An all-zero panel can be ready. The model retains the result and its reporting errors until the diagnostic record is cleared, including on a fall below the active threshold. Selection uses only reported results already available when the decision is made. Today's testing follows today's treatment decisions.

For example, the reliability of susceptibility results for *Stenotrophomonas maltophilia* varies with the drug and testing method ([Rhoads DD, 2021](https://doi.org/10.1128/JCM.01094-21)). The common 2% error probability simplifies this variation. It should not be interpreted as a measured error rate for each organism–drug pair.

The schema-7 daily identified and resistance-tested output stocks (S50-S51) observe living, born persons' active infection records after the day's rules. An identification or AST result produced during step `t` is included in row `t` if the infection remains active at that observation. S51 counts result-ready panels, not panels merely ordered. These are output observations: model rules continue to read the live diagnostic state and the model-driving resistance-profile journal remains pre-rule. Diagnostic-cascade event counts are separate episode flows: a completed AST panel on a fading day can be recorded before the episode closes, and a targeted start uses a genuinely new course and the identified-active bacterium set at selection. See the reporting reference for those boundaries.


### 5.3 Testing criteria and rates

**Eligibility.** A new identification requires a symptomatic, active infection with no previous identification, sufficient elapsed time since acquisition and an available test. The model can first attempt to order AST on the same day that identification succeeds. A pending panel is checked for completion without another order draw. There is no routine asymptomatic screening pathway.

For each eligible draw, the model multiplies the era-adjusted base probability by the applicable hospital, region, immunodeficiency and sepsis factors, with a ceiling of one. The base rates below are therefore conditional inputs.

| Factor | Parameter | Value | Clinical meaning |
|--------|-----------|-------|-----------------|
| **Bacterial identification** | `bacterial_testing_base_rate_per_day` | 15% per eligible day | Base probability of recording identification before the time and context adjustments. |
| **AST request** | `resistance_testing_base_rate_per_day` | 95% per eligible day | Base probability of starting a panel once the bacterium is identified and AST is available. |
| **Sepsis** | `testing_sepsis_multiplier` | ×4.0 | Sepsis makes clinicians much more likely to send cultures, although recommended blood cultures are still not obtained in every real-world case; this changes testing probability, not laboratory turnaround time |
| **Immunosuppressed** | `testing_immunosuppressed_multiplier` | ×2.5 | Clinicians investigate more aggressively |
| **Hospitalised (culture)** | `bacterial_testing_hospital_multiplier` | ×8.0 | Hospital patients have far greater access to microbiology labs |
| **Hospitalised (AST)** | `resistance_testing_hospital_multiplier` | ×5.0 | Hospital settings are modelled as more likely to complete AST when resources are constrained, especially in earlier eras and lower-capacity settings; in modern high-income systems this difference may be small because cultured clinically relevant isolates often get AST regardless of referral source |



**Regional differences:** Laboratory capacity varies dramatically around the world. Many hospitals in sub-Saharan Africa lack the microbiological infrastructure that is routine in European hospitals (Jacobs J et al., 2019). The model captures this with regional testing multipliers:

| Region | Testing multiplier | Context | Citation / source |
|--------|-------------------|---------|-------------------|
| Europe | ×1.2 | Highest testing density | Jacobs J et al., 2019; World Health Organization GLASS dashboard, accessed 2026 |
| North America | ×1.1 | High infrastructure | Jacobs J et al., 2019; World Health Organization GLASS dashboard, accessed 2026 |
| Oceania | ×0.8 | Geographically dispersed | Jacobs J et al., 2019; World Health Organization GLASS dashboard, accessed 2026 |
| Asia | ×0.7 | Highly variable by country | Jacobs J et al., 2019; World Health Organization GLASS dashboard, accessed 2026 |
| South America | ×0.6 | Variable access | Jacobs J et al., 2019; World Health Organization GLASS dashboard, accessed 2026 |
| Africa | ×0.3 | Very limited lab infrastructure in many settings | Jacobs J et al., 2019; World Health Organization GLASS dashboard, accessed 2026 |



These regional differences have direct consequences for AMR: in settings where testing is rare, patients are more likely to continue on ineffective empiric therapy, creating selection pressure for resistance without the feedback loop of culture results to guide narrower prescribing.

As with the admission and travel modifiers above, these testing multipliers should be read as qualitative effective-capacity terms rather than literal claims about national culture rates. They combine laboratory availability, specimen transport, clinician ordering behaviour, turnaround reliability, and AST reporting infrastructure, which is the same bundle of constraints emphasized by WHO's GLASS laboratory-strengthening programme and reviews of district-level bacteriology capacity in resource-limited settings (Jacobs J et al., 2019; World Health Organization GLASS dashboard, accessed 2026).


### 5.4 Serious resistance marker drugs

V3 uses an organism-specific marker drug to classify serious resistance. The [Rust marker lookup](../../src/engine_v3/testing.rs) assigns at most one marker to each organism. Organisms absent from the table have no marker. Two observations use this mapping.

1. **Acquisition burden outputs.** The daily acquisition outputs `infection_acquisition_people_serious_r_marker_eligible_count` and `infection_acquisition_people_with_serious_r_count` (B17) classify each accepted infection acquisition from the stored modelled resistance value for the marker drug at acquisition. Diagnostic testing is not involved.
2. **Care input.** When a completed AST panel reports the marker drug as resistant (after the reporting-error model of Section 5.2), the infection carries a serious-resistance flag. While the flag is present, `hospitalization_log_odds_serious_resistance_test_positive` (+2.0) is added to the daily hospital-admission log-odds (Section 2.4).

The marker is not a clinical breakpoint system and not a complete MDR/XDR or priority-pathogen taxonomy.

| Organism group or species | Marker drug |
|---------------------------|-------------|
| Enterobacterales and selected Gram-negative nosocomial pathogens: *E. coli*, *K. pneumoniae*, *Enterobacter*, *Citrobacter*, *Serratia*, *Morganella*, *Proteus*, *P. stuartii*, *A. baumannii*, *P. aeruginosa*, *B. cepacia* complex, *B. fragilis* | `meropenem` |
| *S. maltophilia* | `trim_sulf` |
| Staphylococci | `flucloxacillin` |
| Enterococci and *C. difficile* | `vancomycin` |
| *S. pneumoniae*, *S. agalactiae*, *T. pallidum* | `penicillin_g` |
| *S. pyogenes* | `erythromycin` |
| *H. influenzae* | `amoxicillin_clavulanate` |
| Macrolide-treated respiratory, atypical, STI, and cholera organisms: *M. catarrhalis*, *M. pneumoniae*, *L. pneumophila*, *B. pertussis*, *V. cholerae*, *C. trachomatis*, *M. genitalium* | `azithromycin` |
| Fluoroquinolone-treated enteric organisms: *C. jejuni*, *S. Typhi*, *S. Paratyphi A*, *Shigella* spp., *Y. enterocolitica* | `ciprofloxacin` |
| iNTS, *N. gonorrhoeae*, *N. meningitidis* | `ceftriaxone` |
| *L. monocytogenes* | `ampicillin` |
| *H. pylori* | `clarithromycin` |

**MDR-TB exclusion.** The baseline rule in §3.4, Step 5 makes rifampicin resistance part of this model stratum from 1966 onward. MDR-TB therefore has no serious-resistance marker in the B17 counts or the test-positive care flag. This exclusion leaves the underlying profile, any reported AST result and the any-resistance counts intact.
The V3 classification follows the V1 exclusion recorded at `95c9a51`.


**Python analysis.** The [calibration summary](../../amr_simulation_output_analysis/calibration_summary.py) also excludes MDR-TB from the hospital and community marker comparison. The displayed hospital-to-community reference ratio concerns any resistance and provides context only. There is no independent marker-specific target for that table.

**MDR-TB terminology.** Clinically, MDR-TB means resistance to at least rifampicin and isoniazid. Rifampicin-resistant TB (RR-TB) is defined by rifampicin resistance, and WHO groups the two as MDR/RR-TB for treatment (World Health Organization drug-resistant TB treatment guidelines, 2020). The model's code slug `mdr_mycobacterium_tuberculosis` should be read as a model (legacy-named) MDR/RR-TB stratum. From 1966 every acquisition in this stratum receives the rifampicin-applicable mechanisms (Section 3.4, Step 5), and isoniazid is not among the modelled drugs. This note clarifies naming only; it neither changes nor approves the modelled phenotype or acquisition rule.

---



## 6. Antibiotic Treatment

This section covers the entire antibiotic prescribing process as the model simulates it — from the decision to start an antibiotic, through drug selection and dosing, to stopping the course. Antibiotic use drives the selection pressure that causes resistance to emerge and spread.

The model aims to reproduce how antibiotics are prescribed in clinical practice — including imperfect decisions, regional variation in drug access, and the distinction between empiric therapy (before microbiology results are available) and targeted therapy (guided by culture and susceptibility results). Here especially, the intention is not to encode every clinical nuance of antimicrobial decision-making, but to represent the prescribing features most likely to change AMR trajectories under different policy environments.


<a name="61-treatment-initiation-deciding-to-start-antibiotics"></a>

### 6.1 Treatment initiation — deciding to start antibiotics

The model makes a daily decision about starting or refreshing treatment separately from the choice of drug. The following terms contribute to the routine initiation log-odds (§2.3).

| Factor | Log-odds | Approximate effect | Clinical rationale |
|--------|----------|-------------------|-------------------|
| Intercept | −5.5 | About 0.4% before other terms | The no-indication penalty can also apply to an asymptomatic person. |
| Symptomatic infection | +6.2 | Jumps to ~67% before other modifiers | Once a patient has obvious symptoms (fever, pain, etc.), prescribing becomes likely |
| Sepsis | +6.5 | Strong additional boost | Sepsis is a medical emergency requiring immediate antibiotics |
| Hospitalised | +0.7 | About 2-fold higher odds | Inpatients have faster access to empiric treatment once infection is suspected |
| Immunodeficiency | +0.2 | weak positive effect in isolation | Immunodeficiency alone is not usually a stand-alone treatment indication; symptoms, sepsis, test confirmation, and the constrained prophylaxis pool drive most starts |
| No indication | −1.1 | Odds multiplier about 0.33 | Applies when both symptomatic infection and immunodeficiency are absent. This can include a person with an asymptomatic active infection. |
| Lab-confirmed infection | +0.92 | ~2.5× more likely | Positive culture results prompt targeted therapy |
| Already on an antibiotic | +0.18 | ~1.2× more likely | People taking an antibiotic may be started on an additional agent (combination therapy) |


**Syndrome antibiotic-initiation odds ratios.** For the observed symptomatic syndromes, V3 takes the largest applicable `syndrome_<id>_initiation_multiplier` and adds its natural logarithm to the initiation log-odds. It uses this increment once even when several infections share a syndrome. An asymptomatic infection does not by itself supply a visible syndrome. These multipliers affect the decision to initiate treatment.

| Syndrome parameter | Live value | Log-odds contribution | Interpretation |
|--------------------|------------|----------------------|----------------|
| `syndrome_1_initiation_multiplier` (UTI) | 6.0 | +1.79 | Common symptomatic outpatient presentation |
| `syndrome_2_initiation_multiplier` (skin/soft tissue) | 6.0 | +1.79 | Cellulitis, wounds, and abscesses commonly prompt treatment |
| `syndrome_3_initiation_multiplier` (respiratory) | 10.0 | +2.30 | Pneumonia-like presentations often prompt antibiotics |
| `syndrome_4_initiation_multiplier` (bloodstream) | 16.0 | +2.77 | Bacteraemia creates a strong treatment imperative |
| `syndrome_5_initiation_multiplier` (intra-abdominal) | 10.0 | +2.30 | Severe abdominal infection usually requires prompt systemic treatment |
| `syndrome_6_initiation_multiplier` (CNS) | 14.0 | +2.64 | Meningitis or brain abscess should trigger urgent antibiotics |
| `syndrome_7_initiation_multiplier` (GI) | 8.0 | +2.08 | Severe diarrhoeal illness and dehydration drive presentation |
| `syndrome_8_initiation_multiplier` (genital/pelvic) | 12.0 | +2.48 | STI/PID syndromes often have guideline-driven treatment |
| `syndrome_9_initiation_multiplier` (bone/joint) | 4.0 | +1.39 | Important but often less immediately explosive |
| `syndrome_10_initiation_multiplier` (other) | 4.0 | +1.39 | Modest boost for recognised infectious presentations |

These syndrome-level initiation multipliers are separate from the drug-bacterium `initiation_multiplier` values described in Section 6.2. The former answers "how likely is any antibiotic to be started today?"; the latter answers "if a drug is being selected for an identified organism, how much does prescribing practice favour this drug-organism pairing?"


For a 65-year-old immunosuppressed inpatient with a symptomatic *E. coli* UTI and no lab results yet, the daily initiation log-odds would be roughly: -5.5 (baseline) + 6.2 (symptomatic) + 0.7 (hospitalised) + 0.2 (immunodeficiency) + ln(6.0) for the UTI syndrome antibiotic-initiation odds ratio = about +3.4 before regional access modifiers, which is a high probability of starting antibiotics that day. If the same patient also has sepsis, a further +6.5 is added.

No person can start another course through this daily initiation decision while already taking three current drugs, and no start is possible when the current region-and-era formulary is empty. For any nonempty formulary, the probability of the start-any-antibiotic decision is independent of the raw number of available drugs. Availability and patient-specific eligibility still determine whether selection can produce a viable drug after a start draw is accepted. Forced failure-replacement and restart actions remain separate from this routine initiation draw.

The V1 comparison snapshot `775ab76` added `ln(5 / available_drug_count)` to routine initiation log-odds for raw counts one through four. V3 omits that adjustment. The empty-formulary and capacity guards, other initiation inputs, downstream selection rules and forced routes still apply. This modelling choice does not establish clinical validity.

**Regional variation in antibiotic access:**

Not everyone who needs antibiotics can get them. The model captures the large global gradients in antibiotic access documented by consumption surveys (Klein EY et al., 2018):

| Region | Log-odds modifier | Effect on prescribing | Rationale |
|--------|------------------|----------------------|-----------|
| North America, Europe, Oceania | 0.0 | Reference | Good pharmaceutical access |
| Asia | −0.6 | ~45% reduction in odds | Variable access across countries |
| South America | −0.6 | ~45% reduction in odds | Limited access in some settings |
| Africa | −0.9 | ~59% reduction in odds | Major access barriers in many countries |



These access barriers produce a well-recognised tension: in settings where antibiotics are hard to obtain, selection pressure for resistance is lower, but people die of treatable infections. The model captures both sides. The regional prescribing modifiers should therefore be read as **effective access-and-behaviour terms** combining healthcare access, affordability, dispensing practice, and care-seeking, rather than as pure pharmacy-supply measurements (Klein EY et al., 2018).

A prescription and a course taken are distinct events. In primary care, many patients given a delayed prescription for a respiratory infection never took an antibiotic ([Little P et al., 2014](https://doi.org/10.1136/bmj.g1606)). A separate placebo-controlled trial found little benefit from amoxicillin in adults with acute lower respiratory tract infection when clinicians did not suspect pneumonia ([Little P et al., 2013](https://doi.org/10.1016/S1473-3099%2812%2970300-6)). The model counts a course start as exposure. Prescribing records alone cannot establish how often exposure occurred or whether treatment was beneficial.


<a name="62-drug-selection-choosing-which-antibiotic-to-use"></a>

### 6.2 Drug selection — choosing which antibiotic to use

The information available to the prescriber changes as results arrive. A course can be recorded as targeted before susceptibility testing is complete.

| Information at the decision | How the model chooses | Recorded context for symptomatic infection |
|---|---|---|
| Organism unidentified | Use observed syndrome templates and regional information. The hidden organism does not enter empiric scoring. | `Empiric` |
| Organism identified, AST unavailable or pending | Use baseline potency, organism-specific preferences and applicable surveillance information. There is no reported susceptibility result for that infection yet. | `Targeted` |
| AST result ready | Also use the reported panel. A drug with reported resistance is excluded. Reporting errors can make the panel differ from the underlying simulated state. | `Targeted` |

When several organisms are identified, a ready panel can exclude a drug while another panel is pending. The regional adjustment still applies until all identified panels are ready. This distinction matters when interpreting the diagnostic cascade and the time to effective therapy. The targeted scoring preferences reflect the model's interpretation of stewardship and de-escalation (Barlam TF et al., 2016, Schuts EC et al., 2016, Lee CF et al., 2018).

**Targeted treatment and de-escalation.** De-escalation requires a change in the regimen. The observational DIANA study recorded early narrowing or withdrawal of components of empirical therapy in intensive care ([De Bus L et al., 2020](https://doi.org/10.1007/s00134-020-06111-5)). The SIMPLIFY trial tested a structured switch to a narrower agent in eligible patients with Enterobacterales bacteraemia and found it non-inferior for clinical cure ([López-Cortés LE et al., 2024](https://doi.org/10.1016/S1473-3099%2823%2900686-2)). To compare simulated practice with these studies, examine the drugs used before and after identification. A `Targeted` label alone cannot show that treatment narrowed.

**Drug scoring algorithm:**

For each candidate drug, the model calculates a score based on several factors. The final candidate scores are converted into weighted probabilities rather than choosing the single highest-scoring drug every time. The config parameter `drug_selection_temperature` is best read as a **prescribing-variability setting**. With the baseline value of **0.55**, the model usually selects one of the highest-scoring drugs, but it can still choose another clinically plausible option. Smaller values reduce this variability; larger values make prescribing more dispersed across available options.

The live implementation also records the **context** in which a course starts. This is important for interpreting drug-use outputs:

- A symptomatic infection without organism identification is recorded as `Empiric` and uses the active syndrome templates.
- A symptomatic, identified infection leads to `Targeted` prescribing in both identified states above. A result arriving later does not relabel an earlier course start.
- An immunodeficient person without symptomatic infection enters a small `Prophylaxis` pool rather than the general empiric pool.
- A person with an active modelled bacterial infection that has not caused symptoms can still start treatment through the background syndrome-0 scoring path, but the course is recorded as `OtherActiveAsymptomaticModelledBacterialInfection`. The unobserved infection syndrome is not supplied to drug selection.
- A start with **no active modelled bacterial infection** and no prophylaxis indication is recorded as `OtherNoActiveModelledInfection` and uses syndrome 0 as a background prescribing template.

Syndrome 0 is therefore not an eleventh clinical infection syndrome. It is a background / off-model prescribing distribution for situations such as diagnostic uncertainty, viral-like illness, non-modelled infections, dental or procedural use, self-medication, and pharmacy supply without prescription. Its per-drug scores are relative weights, not probabilities. They shape drug choice only after the model has already sampled a start-any-antibiotic event, and they still pass through the usual era, regional availability, allergy, age contraindication, reserve-drug, and compartment/niche-drug restrictions. The current syndrome 0 template strongly favours common community oral agents and assigns trace scores to hospital-only, reserve, and novel agents so these do not compete meaningfully in no-active-infection starts.

**Historical empiric syndrome-era scores.** Empiric prescribing templates can also have time-varying syndrome-drug overrides of the form `syndrome_<id>_empiric_drug_<drug>_score_before_<YYYY>`. These are used only in the empiric branch, before organism identification. They allow the model to represent historical syndromic prescribing practice without giving the clinician hidden knowledge of the true organism. For example, genital/STI syndrome prescribing can favour sulfonamides, penicillin, tetracyclines, fluoroquinolones, cephalosporins, or azithromycin in the eras when those drugs were used empirically for urethritis/cervicitis/PID or suspected gonorrhoea. The same syntax can be used for other syndromes in future if their empiric guideline history needs to vary by era.

These syndrome-era scores are separate from drug-bacterium `initiation_multiplier_before_<YYYY>` values. Syndrome-era scores answer "what was commonly chosen empirically for this clinical syndrome before microbiology results?"; drug-bacterium multipliers answer "once a bacterium is identified, how strongly does prescribing favour this drug-organism pair?". Drug introduction dates and regional availability gates still apply to both pathways, so an era score cannot make a drug available before it exists in the simulation.

| Scoring factor | Empiric phase | Targeted phase | What it captures |
|---------------|---------------|----------------|-----------------|
| Syndrome-specific template score | Primary driver; may be static or era-specific; scores >1.0 count as positive empiric signals | Not used directly | How well this drug matches usual empiric prescribing for the infection site and calendar era |
| Spectrum width | With a positive syndrome signal, ×1.15 for breadth ≥3.5 and ×1.2 for breadth ≤2.0 | With adequate potency, ×0.45 for breadth ≥4.0 | Drug selection uses different thresholds in the two contexts. |
| No usual empiric role for syndrome | Strong penalty (×0.001) when no positive syndrome-template signal is present | — | Prevents drugs from competing empirically on generic breadth or availability alone; this is not a claim about intrinsic activity against the hidden true organism |
| Insufficient intrinsic bacterium-drug activity | — | Near-zero score (×0.001) or exclusion when potency is below the targeted threshold | Once the organism is identified, potency and susceptibility guide whether the drug can work |
| Drug-bacterium initiation multiplier | — | Score multiplier, default 1.0 | Organism-specific prescribing preference for identified infections; distinct from potency and susceptibility |
| Narrow-spectrum bonus | — | ×5.0 | Reward de-escalation to targeted therapy |



**Restricted niche agents:** Some drugs are hard-blocked outside their clinically plausible niche, reflecting that such drugs are not used broadly despite their activity in vitro.

- **Retapamulin** is restricted to **skin/soft-tissue prescribing contexts only**. It is excluded from undifferentiated prophylaxis, no-syndrome empiric starts, sepsis, bloodstream infections, and all non-skin systemic syndromes. In targeted (organism-identified) therapy, it is only allowed when the pathogen is *Staphylococcus aureus* or *Streptococcus pyogenes* and the syndrome is skin/soft-tissue. This reflects retapamulin's approval and clinical use as a topical agent for impetigo and other superficial skin infections (Stevens DL et al., 2014).

- **Fusidic acid** is excluded from sepsis, bloodstream infection, and undifferentiated/no-syndrome starts, but in targeted therapy it is allowed for anti-staphylococcal **skin/soft-tissue infections** and also for **bone/joint infections** (reflecting its use in osteomyelitis when combined with other agents). This gives fusidic acid a somewhat broader niche than retapamulin while still preventing it from competing as a generic systemic therapy (Koning S et al., 2012).

- **Nitrofurantoin.** Under the adopted 27 September 2026 modeling decision, this lower-UTI (urinary tract infection) niche drug is eligible only when the person's unique set of observed, strictly above-threshold symptomatic production syndromes is exactly `{UTI}` and the person has no sepsis. Multiple visible infection records are allowed when their unique syndrome set is still UTI only. A visible symptomatic non-UTI syndrome blocks eligibility; an asymptomatic, at-or-below-threshold, syndrome-zero, or otherwise unobserved infection does not enter the set. The same gate applies in empiric and targeted selection and under routine, failure-replacement, and restart triggers. This person-level interpretation resolves previously uncertain intent with moderate confidence; it does not settle whether a future indication-specific multi-drug design should allow separate local UTI therapy alongside guaranteed treatment of another simultaneous infection. Syndrome 1 also cannot distinguish every lower, upper, or complicated UTI presentation. The lower-UTI rationale reflects nitrofurantoin's renal concentration and low systemic bioavailability (Brunton LL et al., 2018).

- **Fosfomycin** follows the same adopted UTI-only visible-syndrome predicate. Its modeled oral lower-UTI role includes situations where prior cultures or resistance history would make ESBL-active oral cover attractive (e.g., ESBL-producing *E. coli* UTI where oral options are limited). Passing the niche gate does not bypass availability, age, allergy, reported resistance, potency, surveillance, toxicity, trigger exclusions, scoring, or the weighted draw. Both drugs remain excluded from sepsis and undifferentiated/no-syndrome starts (Gupta K et al., 2011).

- **Furazolidone** is modeled as a **GI-local agent** rather than a urinary agent. It is only eligible in gastrointestinal syndromes and is excluded from sepsis, bloodstream infection, and all non-GI prescribing contexts. This keeps compartment-limited agents from competing as generic systemic therapy when their clinical role is anatomically narrow.

These restrictions substantially reduce empiric broad-spectrum therapy by preventing niche agents from out-competing more appropriate choices in syndromes where they are never used clinically.

The randomised trial comparing nitrofurantoin and fosfomycin in women with uncomplicated lower UTI assessed clinical and microbiological resolution separately ([Huttner A et al., 2018](https://doi.org/10.1001/jama.2018.3627)). Its population is relevant to the lower-UTI role of these agents. It provides no direct comparison in patients with upper-tract infection or sepsis.

**Immunodeficiency prophylaxis.** A separate constrained prophylaxis path is evaluated when a person has immunodeficiency but no symptomatic infection. It is not a general empiric-treatment pool and it does not use syndrome 0. The adopted candidate drugs and base scores are `trim_sulf` (0.45), `azithromycin` (1.0), `ciprofloxacin` (1.2), `levofloxacin` (0.9), and `amoxicillin` (0.1). Amoxicillin is a low-weight aggregate oral penicillin/beta-lactam proxy because penicillin V is not separately represented in the model. These values are relative selection-score inputs, not prescribing probabilities or literal clinical-regimen recommendations. Reserve drugs are excluded, broad-spectrum drugs are penalised, lower-spectrum drugs receive a modest bonus, and fluoroquinolone prophylaxis is blocked for people younger than 18 years. Introduction time, regional availability, allergy, resistance, trigger, capacity, course-context, and weighted-selection rules continue to apply.

**Regional resistance surveillance:** If population-level resistance data shows that a drug class is failing frequently in the region, the model penalises empiric use of that drug — mimicking real-world guideline updates when local resistance rates exceed thresholds. For symptomatic empiric treatment, surveillance is restricted to bacteria in the model's clinical-presentation table that can plausibly cause at least one of the person's observed syndromes; it never uses the person's hidden infecting organism. With multiple observed syndromes, the plausible-organism sets are combined. The strongest applicable penalty is retained. Prophylaxis, asymptomatic active infection, and background/no-active-infection starts have no observed syndrome and therefore do not receive this syndrome-based resistance adjustment. Once a bacterium is identified but AST is still pending, surveillance instead uses the identified active organism or organisms. The same information boundary is used when regional resistance is considered as justification for empiric reserve-drug escalation.

| Local resistance rate | Empiric score penalty | Clinical parallel |
|----------------------|----------------------|------------------|
| ≥60% resistant | ×0.3 | Drug dropped from guidelines (e.g., ciprofloxacin for *E. coli* UTI in South-East Asia) |
| ≥45% resistant | ×0.5 | Drug used cautiously, alternatives preferred |
| ≥10% resistant | ×0.8 | Drug still used but with awareness of resistance risk |



The syndrome scoring tables below are therefore stylised prescribing-preference weights, not literal market-share estimates for each antibiotic. They are designed to preserve broad world-recognisable clinical tendencies such as narrower outpatient UTI therapy, broader empiric treatment for sepsis and intra-abdominal infection, and de-escalation after microbiology results, while allowing the realised prescribing mix to emerge from access constraints, testing availability, and resistance feedback.


#### Treatment cessation — daily stopping decisions

Each current drug has an ordinary stopping decision. The model skips the day immediately after its recorded start or refresh. It selects the highest-level positive infection record with a recognised organism and positive baseline potency for that drug. A positive fading record can still qualify even when it is absent from active clinical counts.

| Situation | Daily probability on an eligible day |
|---|---|
| Relevant infection present | Organism base probability × current-region multiplier × syndrome multiplier, capped at 0.99 |
| No relevant infection | `random_drug_cessation_probability_if_no_active_infection`, currently 0.15, capped at 0.99 without region or syndrome adjustment |

The default base probability is 0.0045. [Appendix B.3](#b3-bacteria-properties) gives each organism's value. The regional factors are 0.85 in Europe, North America and Oceania and 1.10 in Africa, Asia and South America. The syndrome factors are 0.5 for bloodstream, 0.8 for intra-abdominal, 0.3 for CNS, 0.5 for genital/STI, 0.15 for bone/joint and 1 otherwise.

For example, with an unchanged probability of 0.0045 and no other reason to stop, the chance of continuing through 14 eligible decisions is `(1 − 0.0045)^14 ≈ 93.9%`. This gives survival through a specified number of decisions. It does not prescribe a 14-day course or estimate the average duration of all courses. Infection resolution, replacement, adverse effects and death can change the outcome.

**Comparing course lengths with trials.** Trials assign treatment strategies to defined groups of patients. Interpreting a simulated duration requires matching the clinical setting, the point at which the comparison begins and the outcome measured.

| Trial | Patients and duration comparison | Outcome to compare |
|---|---|---|
| [BALANCE Investigators, 2025](https://doi.org/10.1056/NEJMoa2404991) | Hospitalised patients with bloodstream infection, 7 versus 14 days. Exclusions included *S. aureus* bacteraemia and infections requiring prolonged treatment. | All-cause mortality at 90 days |
| STOP-IT ([Sawyer RG et al., 2015](https://doi.org/10.1056/NEJMoa1411162)) | Complicated intra-abdominal infection after adequate source control, about 4 days versus a course guided by resolution of physiological abnormalities | Surgical-site infection, recurrent intra-abdominal infection or death within 30 days of source control |
| CAP-IT ([Bielicki JA et al., 2021](https://doi.org/10.1001/jama.2021.17843)) | Children discharged with community-acquired pneumonia, 3 versus 7 days of oral amoxicillin | Antibiotic re-treatment for respiratory infection within 28 days |

None of these comparisons directly estimates the daily probability of stopping a course while infection persists.

#### Response, failure and restart

**Treatment-response reference.** The current implementation measures response from the most recent treatment start or refresh that was recorded for the infection, rather than from infection onset. A successful ordinary start or same-drug refresh, failure-driven replacement, or restart records each infection then present in that person at its own current bacterial level, resets its treatment-day clock and one-assessment flag, and uses that recorded level as the reference for the later failure check. The treatment courses themselves are person-wide and are not attributed to individual infections; consequently, a new start, refresh, or replacement re-anchors all of that person's existing infection records, including co-infections, even when more than one drug is current. The response reference is therefore per infection record but belongs to the person's latest recorded regimen event, not to a bacterium-specific drug assignment.

For example, suppose an infection begins at level 10, falls to 4 before the latest regimen starts, and is at 3 when response is assessed. The implemented comparison is 3 against the latest-start reference of 4, a 25% reduction. A cumulative-since-onset comparison would instead use 10 and report a 70% reduction. With the current default failure threshold of 50% of the reference level, the illustrative current-course check compares 3 with 2 and classifies failure, whereas the onset-based alternative would compare 3 with 5 and would not. This example explains the existing arithmetic; it does not adopt the cumulative alternative or change the threshold or assessment day.

Tracking is cleared when the infection level reaches zero, when a tracked drug is stopped (including toxicity or abandonment without replacement), or when the infection record is removed. Because the regimen is person-wide and has no infection-to-drug attribution, stopping any component clears the linked response trackers even if another drug remains current. A positive level below the model's active-infection epsilon still retains and advances its tracker; zero does not. An infection acquired after a regimen start has no reference to that earlier start and is not assessed against it unless a later start, replacement, or restart records a new reference. Each recorded reference is assessed at most once. These are descriptions of current bookkeeping, not evidence that the response rule or its biological kinetics are scientifically valid.

The assessment-day value counts completed daily infection-response updates since the latest reference reset. The reset day records clock zero; infection progression later that day supplies the first completed update. An assessment value `N` is first observed at the opening treatment stage on reset day plus `N`, before that day's routine selection, toxicity, mortality, or infection progression. Ordinary starts, same-drug refreshes, routine replacements, failure replacements, and restarts use this same clock origin. Ordinary stochastic cessation remains earlier than the observation and therefore censors a due assessment; toxicity remains later and cannot erase an observation already recorded that day. These timing rules define simulation order and do not establish that the configured assessment-day values are clinically optimal.

**Assessment and response.** With the current settings the usual check is on day 4. Respiratory, bloodstream, intra-abdominal and CNS syndromes use day 3. The minimum is six days for *H. pylori* or bone/joint infection and ten for MDR-TB. A level at least 50% of the reference level constitutes failure. The model records the failure against that person and organism. The 14-day memory can survive clearance and become relevant again if the same organism is active.

A failure can stop the current regimen without immediate replacement. Otherwise the selector attempts a switch using the information then available, excluding the failing regimen and recently used drugs. This decision bypasses the routine initiation draw. The outcome can depend on identification even if AST is still pending.

**Restart.** An ordinary stop with a tracked level above 0.1 records that level, the drug and the day. The model makes one assessment on the first eligible subsequent day within the five-day window. The level must still exceed 0.1 and either reach 1.5 times the cessation level or exceed 2.0. The return probability is 0.30. Restart requires no current course and uses the ordinary selection rules, with preference for the stopped drug only if eligible. The five-day window does not imply five independent return draws.

The early failure check is a trigger for a treatment decision. For comparison, the retrospective CACTUS study of multidrug-resistant *P. aeruginosa* pneumonia or bacteraemia defined clinical success at day 30 using survival, resolution of signs and symptoms and absence of recurrence ([Shields RK et al., 2025](https://doi.org/10.1016/S1473-3099%2824%2900648-0)). Counting simulated switches after the early check would miss later deaths and recurrences.



#### Syndrome-specific empiric scoring templates

Section 07 of [the configuration](../../inputs/amr-config.toml) lists empiric scores by syndrome and drug. The following table shows the urinary tract infection template.

| Drug | Current UTI empiric score |
|------|--------------------------:|
| meropenem | 25.0 |
| imipenem_c | 25.0 |
| ertapenem | 25.0 |
| meropenem_vaborbactam | 15.0 |
| amoxicillin_clavulanate | 7.7 |
| piperacillin_tazobactam | 6.6 |
| ceftazidime_avibactam | 10.0 |
| nitrofurantoin | 156.8 |
| fosfomycin | 120.0 |
| cephalexin | 4.0 |
| cefazolin | 3.8 |
| cefuroxime | 4.6 |
| cefixime | 5.084 |
| ciprofloxacin | 0.81 |
| levofloxacin | 0.72 |
| cefepime | 4.0 |
| ceftazidime | 2.87 |
| ceftriaxone | 1.804 |
| amoxicillin | 1.232 |
| ampicillin | 0.616 |
| trim_sulf | 0.69 |
| aztreonam_avibactam | 1.0 |
| gentamicin | 4.92 |
| tobramycin | 4.1 |
| amikacin | 4.92 |
| colistin | 0.4 |
| vancomycin | 0.3 |
| linezolid | 0.3 |

These are scores before availability, age, syndrome restrictions, regional access, resistance surveillance, targeted-therapy modifiers, reserve-drug gates, toxicity avoidance, and the final weighted probabilistic draw are applied.

#### Species-specific and time-varying prescribing multipliers

The syndrome-level empiric tables above describe population-wide prescribing tendencies; they are agnostic to which organism is causing the infection because this is unknown to the treating clinician at the time. Once an organism is identified, targeted therapy uses a second parameter family named `drug_<drug>_for_bacteria_<bacterium>_initiation_multiplier`. These are **drug-choice score multipliers** for identified infections. They do not decide whether any antibiotic is started, and they are not measures of intrinsic drug activity.

Conceptually, bacterium-drug potency answers "can this drug work against this organism if there is no acquired resistance?", while the drug-bacterium initiation multiplier answers "given that this organism has been identified, how strongly would prescribing practice favour this drug?" This lets the model represent first-line guideline choices, fallback drugs, combination-regimen components, historical prescribing practice, and stewardship suppression separately from MIC-derived potency and simulated susceptibility results.

In the targeted-selection code, each candidate drug receives the largest applicable drug-bacterium initiation multiplier across the currently identified active infections. That maximum is multiplied into the candidate drug score after potency checks and organism-specific guideline heuristics. The maximum is used rather than multiplying all identified organisms together, so polymicrobial infections do not automatically create very large score inflation. The default for any drug-organism pair with no explicit entry is 1.0, meaning no modification.

Multipliers greater than 1 boost a drug's score for that organism; values less than 1 suppress it. Very small values such as 0.01 make a drug very unlikely to be chosen unless other logic has already hard-blocked it. A high initiation multiplier cannot by itself make an unavailable drug available, rescue a drug with insufficient intrinsic potency, override a known resistant susceptibility result, or bypass hard-coded niche/reserve-drug restrictions. It is a prescribing-preference term, not a biological efficacy term.

**Time-varying era overrides.** For many organisms the preferred drug changed substantially during the simulation period — not because of drug licensing (that is handled separately by `DRUG_INTRODUCTION_DATES`) but because of guideline shifts driven by accumulating clinical evidence or emerging resistance. The model encodes this using `_before_YYYY` suffix keys, such as `drug_ciprofloxacin_for_bacteria_neisseria_gonorrhoeae_initiation_multiplier_before_2007`. For a given drug-organism pair, the code uses the smallest cutoff year that is still later than the current simulation year; if no cutoff applies, the base multiplier is used. This allows a single config to describe a continuous temporal arc without adding time-step logic to the core prescribing loop.

Selected era changes currently encoded are shown below. The changes specify relative prescribing weights. They do not estimate probabilities or treatment effects. The numerical weights and cut-off years are deliberately coarse global model inputs. Drug-introduction gates still apply, so an earlier-era multiplier cannot make a drug available before its configured introduction day.

| Organism | Drug | Earlier-era multiplier(s) | Encoded era or cut-off | Current base multiplier | Historical rationale |
|---|---|---:|---|---:|---|
| *N. gonorrhoeae* | penicillin G | 35.0 | before 1987 | 2.0 | Penicillins were dominant historical treatments; rising plasmid-mediated and chromosomal resistance ended routine empiric use |
| *N. gonorrhoeae* | doxycycline | 80.0 | before 1987 | 0.25 | Tetracycline-class therapy was an important historical alternative; the large weight compresses historical tetracycline selection pressure |
| *N. gonorrhoeae* | TMP–SMX | 150.0 | before 1990 | 0.04 | Proxy for older sulfonamide and later TMP–SMX selection pressure, rather than a claim that one regimen dominated throughout this whole era |
| *N. gonorrhoeae* | ciprofloxacin | 0.5 / 120.0 | before 1987 / 1987–2006 | 3.0 | Minimal pre-introduction use, followed by a high fluoroquinolone-use era; ciprofloxacin was one of several recommended regimens, not the sole first-line treatment |
| *N. gonorrhoeae* | ofloxacin | 70.0 | before 2007, after introduction | 2.0 | Additional recommended fluoroquinolone option during the high-use era |
| *N. gonorrhoeae* | ceftriaxone | 2.0 | before 2007 | 6.0 | Already a recommended option during the fluoroquinolone era and increasingly the treatment backbone after fluoroquinolones were withdrawn |
| *S.* Typhi / *S.* Paratyphi A | chloramphenicol | 20.0 / 14.0 / 2.0 | before 1975 / 1975–1989 / 1990–2009 | 2.0 | Dominant early therapy, with use falling after multidrug resistance emerged |
| *S.* Typhi / *S.* Paratyphi A | ciprofloxacin | 14.0 | before 2010, after introduction | 4.0 / 2.0 | Fluoroquinolones became widely used after resistance to older first-line drugs; use then declined as fluoroquinolone non-susceptibility spread |
| *S.* Typhi / *S.* Paratyphi A | ceftriaxone | 1.0 / 3.0 | before 1990 / 1990–2009 | 4.0 | Increasingly used where fluoroquinolone treatment became unreliable |
| *S.* Typhi / *S.* Paratyphi A | azithromycin | 2.0 | before 2010, after introduction | 8.0 | Increasingly used as an oral option where fluoroquinolone non-susceptibility is common; 2010 is a coarse transition, not the onset of XDR typhoid |
| *S.* Typhi / *S.* Paratyphi A | ampicillin | 6.0 | before 2000 | 1.0 | Historical alternative to chloramphenicol, later restricted by multidrug resistance |
| *S.* Typhi / *S.* Paratyphi A | TMP–SMX | 7.0 | before 2000 | 0.04 | Historical alternative to chloramphenicol, later restricted by multidrug resistance |
| *Shigella* spp. | ampicillin / TMP–SMX | 7.0 / 7.0 | before 2000 | 1.0 / 0.04 | Important older treatments whose empiric usefulness fell as resistance became widespread |
| *Shigella* spp. | ciprofloxacin | 14.0 | before 2010, after introduction | 4.0 | Replaced older resistant regimens as a widely recommended first-line treatment; subsequent resistance reduced its reliability |
| *Shigella* spp. | azithromycin | 6.0 | before 2010, after introduction | 10.0 | Alternative for resistant infection; the post-2010 increase is a modelled shift rather than a universal guideline date |
| *Campylobacter jejuni* | ciprofloxacin | 10.0 | before 2010, after introduction | 4.0 | Fluoroquinolones were used for severe or empirically treated bacterial diarrhoea, but resistance increasingly limited empiric use; macrolides remain preferred when treatment is indicated |
| *E. faecalis* / *E. faecium* | vancomycin | 0.3 | before 1985 | 4.0 / 5.0 | Low early weight followed by increased hospital glycopeptide use as MRSA became more prevalent; the resulting selection context contributed to VRE emergence |
| *C. difficile* | metronidazole | 12.0 | before 2017, after drug introduction | 5.0 | Historically a principal treatment after *C. difficile* was implicated in antibiotic-associated colitis in the late 1970s; the 2017 IDSA/SHEA update moved routine initial treatment toward oral vancomycin or fidaxomicin |
| *C. difficile* | vancomycin (oral) | 4.0 | before 2017, after drug introduction | 10.0 | Previously weighted more strongly for severe or refractory disease, then promoted for initial episodes in the 2017 update |
| *S. aureus* | ciprofloxacin | 10.0 | before 2000, after introduction | 2.0 | Early enthusiasm included possible MRSA treatment, but resistance emerged rapidly; the high historical weight is not a claim of universal guideline endorsement |
| *M. genitalium* | doxycycline | 8.0 | before 1991 | 1.5 | Represents empirical treatment of non-gonococcal urethritis before organism-specific PCR detection; doxycycline monotherapy has limited microbiological cure but remains useful for reducing organism load before another agent |
| *T. pallidum* | erythromycin / azithromycin / clarithromycin | 3.0 / 3.5 / 1.5 | before 2010 | 0.75 / 0.5 / 0.25 | Historical oral alternatives when penicillin was avoided or unavailable; use fell after macrolide treatment failures and 23S-rRNA resistance mutations were documented |
| *E. coli* | `nalidixic_acid` | 7.0 | before 1990, after introduction | 0.0 | Represents documented historical urinary-tract use and associated early quinolone selection pressure |
| *Shigella* spp. | `nalidixic_acid` | 12.0 | before 1990, after introduction | 0.0 | Represents historical dysentery use; the 1990 cut-off is an earlier coarse model transition than WHO's eventual withdrawal of nalidixic acid |
| *Campylobacter jejuni* | `nalidixic_acid` | 8.0 | before 1990, after introduction | 0.0 | Coarse early quinolone-class selection proxy, not a claim that nalidixic acid was standard organism-specific therapy |
| *S.* Typhi / *S.* Paratyphi A / iNTS | `nalidixic_acid` | 8.0 | before 1990, after introduction | 0.0 | Coarse early quinolone-class reservoir proxy, not a claim that nalidixic acid was the routine first-line treatment for enteric fever |

No organism-recognition year (`{bacterium}_treatment_recognition_year`) is currently configured. The pre-2017 *C. difficile* multipliers therefore become eligible when each drug is introduced, not specifically in 1977, the year a toxin-producing *Clostridium* was implicated in antibiotic-associated colitis.

For *M. genitalium*, the current model treats macrolide resistance as primarily a 23S-rRNA mutation problem, with `erm_b` retained only as a low-probability MLS co-resistance fallback rather than a dominant pathway. This avoids forcing an implausibly strong mobile-element-style mechanism in an organism whose macrolide resistance is usually explained by chromosomal 23S substitutions.
The tetracycline side is handled similarly: `tet_m` is retained only as a small historical non-gonococcal-urethritis / doxycycline-era signal, not as a dominant modern resistance mechanism.

**Additional live prescribing heuristics.** Targeted therapy uses organism-specific first/second-line allow-lists for common pathogens such as *P. aeruginosa*, *S. aureus*, *S. maltophilia*, pneumococcus, *E. coli*, *K. pneumoniae*, Enterococcus spp., *A. baumannii*, AmpC-risk Enterobacterales, gonorrhoea, Shigella, MDR-TB, and others. Drugs outside those lists are heavily penalised once an organism is identified. High-potency drugs receive graded boosts, organism-drug initiation multipliers add disease-specific preferences, and regional resistance surveillance penalises choices with high local failure signals unless a susceptibility result supports them.

Reserve agents are gated separately. In targeted therapy, reserve drugs are strongly discouraged unless there is recent treatment failure or a severe hospitalised Gram-negative context. In empiric therapy, reserve use is stricter: recent failure or severe hospitalised Gram-negative disease must be present, and population resistance pressure can still block escalation. After this gate, the global reserve penalty is applied (`reserve_drug_score_penalty = 0.35`).

Drug choice also remembers recent drug toxicities. If toxicity stops a drug (toxicity as modelled is non-specific), that drug receives an approximately 1000-fold avoidance penalty for the configured avoidance window. When targeted therapy starts, ineffective existing drugs are stopped if they have been found to have no activity against any identified active infection. In non-severe empiric starts, a new empiric drug generally replaces existing empiric therapy rather than stacking indefinitely; people with sepsis can still retain combination therapy.

After any successful treatment course action, starting hospital-managed therapy can itself trigger admission. This applies to routine first initiation, same-drug refresh, routine replacement, failure replacement, and successful restart. The selected drug and course context are fixed from the pre-admission state; only a successful `Started` or `Refreshed` course then applies the placement rule. Abandonment, no candidate, a failed restart return, and a rejected at-capacity start do not cause treatment-triggered admission. A person already in hospital is not readmitted and receives no additional OPAT draw or admission-day reset.

Always-inpatient drugs and hospital-restricted reserve drugs force admission and block discharge while active. OPAT-eligible drugs such as selected cephalosporins, ertapenem, dalbavancin, and vancomycin trigger admission probabilistically (`opat_admission_probability = 0.70`) but do not block discharge once the patient is otherwise eligible. Applying the probability again on a successful same-drug refresh preserves the model's existing course-event abstraction; it does not assert that real OPAT care is independently reassessed with probability 0.70 at every clinical prescription review.

**Route and place of care.** The OVIVA trial compared oral and intravenous therapy during the first six weeks of treatment for bone and joint infection, assessing definitive treatment failure within one year ([Li HK et al., 2019](https://doi.org/10.1056/NEJMoa1710926)). An observational study of clinically stable patients with uncomplicated Gram-negative bacteraemia examined early oral switching and 90-day mortality ([Tingsgård S et al., 2024](https://doi.org/10.1001/jamanetworkopen.2023.52314)). Both comparisons concern route of administration. Estimating the admission probability above would require data on where patients received intravenous therapy.

### 6.3 Drug pharmacokinetics

Each drug has a **half-life** and an **initial level**. A successful start or refresh sets the level. With identification the model allows an initial double dose with probability 0.25. On later daily level updates a current course refills to the configured initial level. After cessation its remaining level decays with the drug half-life until it falls below `INFECTION_EPS`. Exposure can therefore persist beyond the period counted as current treatment.

The daily level cannot distinguish continuous from intermittent infusion within a day. In critically ill adults with sepsis, BLING III found no statistically significant difference in 90-day all-cause mortality between these strategies. Clinical cure, a secondary outcome, was more frequent with continuous β-lactam infusion ([Dulhunty JM et al., 2024](https://doi.org/10.1001/jama.2024.9779)).

| Parameter | Default | What it represents |
|-----------|---------|-------------------|
| `drug_{name}_half_life_days` | Drug-specific | How quickly the drug is cleared from the body |
| `drug_{name}_initial_level` | 10.0 | Drug level immediately after dosing |
| `drug_{name}_double_dose_multiplier` | 2.0 | Factor applied to the initial level on a double-dose draw |
| `drug_{name}_spectrum_breadth` | 3.0 | Ordinal breadth used in drug selection. A separate property controls the disruption input (§6.3 below). |



#### Selected drug half-lives

Half-lives vary enormously — from penicillin G (cleared within about an hour, needing frequent dosing) to dalbavancin (represented by an approximately 10-day half-life, enabling single-dose therapy):

| Drug | Half-life (days) | Clinical note | Citation / source |
|------|-----------------|---------------|-------------------|
| colistin | 0.08 (~2 hours) | Very short — rapidly cleared by kidneys; poor CNS penetration (0.05) except in meningitis; reserved for pan-resistant Gram-negatives; toxicity includes nephrotoxicity and neurotoxicity (rare dosing-related; rare pre-existing) | Li J et al., 2006 |
| penicillin_g | 0.04 (~1 hour) | Very short — needs IV infusion or frequent dosing | Brunton LL et al., 2018 |
| ampicillin | 0.04 (~1 hour) | Short-acting penicillin | Brunton LL et al., 2018 |
| meropenem | 0.04 (~1 hour) | Short — given as IV infusion TDS | Brunton LL et al., 2018 |
| cefiderocol | 0.10 (~2.4 hours) | Short-acting novel siderophore cephalosporin | Wunderink RG et al., 2021 |
| ciprofloxacin | 0.17 (~4 hours) | Moderate — allows twice-daily oral dosing | Brunton LL et al., 2018 |
| nalidixic_acid | 0.08 (~2 hours) | Short — first-generation quinolone; rapid renal elimination; only renally/GI concentrated | Brunton LL et al., 2018 |
| linezolid | 0.21 (~5 hours) | Moderate | Brunton LL et al., 2018 |
| vancomycin | 0.25 (~6 hours) | Requires therapeutic drug monitoring | Rybak MJ et al., 2020 |
| sulfanilamide | 0.45 (~11 hours) | Historical agent | Brunton LL et al., 2018 |
| ceftriaxone | 0.33 (~8 hours) | Long enough for once-daily dosing | Brunton LL et al., 2018 |
| doxycycline | 0.75 (~18 hours) | Long — convenient once or twice-daily oral | Brunton LL et al., 2018 |
| azithromycin | 2.8 (~67 hours) | Very long tissue half-life — enables 3–5 day courses | Brunton LL et al., 2018 |
| dalbavancin | 10.0 (~10 days) | Ultra-long — allows single-dose outpatient treatment | Dunne MW et al., 2016 |



#### Spectrum breadth and ecological disruption

Two drug properties enter different calculations.

1. **Spectrum breadth** affects prescribing. Under empiric treatment the score can favour broad agents. Under targeted treatment, a candidate with adequate potency receives the narrow bonus for breadth at most 2.5 or the broad penalty for breadth at least 4.0.
2. **Microbiome disruption** accumulates separately. Each drug with a level above 0.1 contributes its disruption input (currently 0.3 for each of the 62 drugs) to the person-level reservoir. The default decay half-life is 30 days. This reservoir can affect carriage acquisition after treatment ends and contributes to the carrier-specific term in §3.3.

The two properties are independently configurable. In this revision drugs with different breadth scores have the same disruption input per qualifying day.

**Recovery after exposure.** In 12 healthy men, gut microbial composition approached its pre-treatment state about six weeks after antibiotic exposure, although some previously common species remained undetectable in most participants at six months ([Palleja A et al., 2018](https://doi.org/10.1038/s41564-018-0257-9)). This illustrates why disruption can persist after a course ends and why a single 30-day half-life can only approximate recovery across species.

Illustrative `spectrum_breadth` values:

| Drug | Breadth | Category in targeted scoring when potency is adequate |
|---|---:|---|
| Nitrofurantoin | 1.0 | Narrow |
| Penicillin G, linezolid | 2.0 | Narrow |
| Vancomycin | 2.5 | Narrow |
| Trimethoprim–sulfamethoxazole | 3.5 | Intermediate |
| Azithromycin, ceftriaxone | 4.0 | Broad |
| Ciprofloxacin | 4.5 | Broad |
| Meropenem | 5.0 | Broad |



### 6.4 Drug penetration by syndrome

Since tissue penetration determines whether an antibiotic achieves adequate site concentrations, the model assigns penetration coefficients for each drug–syndrome pair. The pharmacokinetic distinctions most relevant to AMR involve:

- **CNS (meningitis):** The blood-brain barrier normally blocks most antibiotics, but bacterial meningitis causes substantial BBB inflammation that increases drug permeability. The penetration coefficients for CNS syndrome therefore reflect the *inflamed* BBB state rather than healthy-CNS values. Even so, drugs with very poor lipid solubility, large molecular weight, or active efflux transport (particularly aminoglycosides, polymyxins, and lipopeptides) remain inadequate at the site, while agents such as ceftriaxone, metronidazole, chloramphenicol, and linezolid achieve therapeutic CSF levels under these conditions.
- **Bone/joint:** Drugs must penetrate dense, poorly vascularised tissue. `rifamycins` and `fq` agents penetrate well; `ag_group1` and `ag_group2` do not.
- **Bloodstream:** By definition, any IV drug achieves full levels here (penetration = 1.0 for all drugs).

Penetration values range from 0.0 (no drug reaches the site) to 1.0 (full systemic concentration available). The table uses the model's internal drug-class keys; the full mapping is in Appendix A.3, but the keys used here are:

| Key | Meaning | Examples |
|-----|---------|----------|
| `fq` | Fluoroquinolones | ciprofloxacin, levofloxacin, moxifloxacin, ofloxacin |
| `sulf` | Sulfonamides | sulfanilamide, trim_sulf |
| `nitrofurans` | Nitrofurans | nitrofurantoin, furazolidone |
| `phosphonic_acids` | Phosphonic acids | fosfomycin |
| `mls` | Macrolides | erythromycin, azithromycin, clarithromycin |
| `lincosamides` | Lincosamides | clindamycin |
| `lipopeptides` | Lipopeptides | daptomycin |
| `oxa` | Oxazolidinones, not oxacillin | linezolid, tedizolid |
| `ag_group1` / `ag_group2` | Aminoglycosides | gentamicin/tobramycin; amikacin |
| `nitroimidazoles` | Nitroimidazoles | metronidazole |
| `carb_group1` / `carb_group2` | Carbapenems | ertapenem; meropenem/imipenem_c |
| `chl` | Chloramphenicol class | chloramphenicol |
| `poly` | Polymyxins | colistin |
| `macrocycles` | Macrocycles | fidaxomicin |
| `glyc` / `lipoglycopeptides` | Glycopeptides and lipoglycopeptides | vancomycin; teicoplanin/dalbavancin |
| `rifamycins` | Rifamycins | rifampicin |

| Syndrome | Best penetration | Poorest penetration |
|----------|-----------------|---------------------|
| UTI (1) | `fq`, `sulf`, `nitrofurans`, `phosphonic_acids` (up to 1.0) | `mls` (0.4), `lincosamides` (0.3), `lipopeptides` (0.1) |
| Skin (2) | `lipopeptides` (0.95), `fq` (0.9), `oxa` (0.9) | `nitrofurans` (0.2) |
| Respiratory (3) | `mls` (0.95), `fq` (0.95), `oxa` (0.9) | `lipopeptides` (0.0), `ag_group1`/`ag_group2` (0.4) |
| Bloodstream (4) | All 1.0 (reference compartment) | — |
| Intra-abdominal (5) | `nitroimidazoles` (0.9), `fq` (0.75), `carb_group1`/`carb_group2` (0.75) | `ag_group1`/`ag_group2` (0.3) |
| CNS (6) | `nitroimidazoles` (0.80), `oxa` (0.70), `chl` (0.70) | `ag_group1`/`ag_group2` (0.05), `poly` (0.05), `lipopeptides` (0.05) |
| GI (7) | `macrocycles` (1.0), `nitroimidazoles` (0.95), oral `glyc` (0.90) | IV `glyc`/`lipoglycopeptides` (0.35) |
| Genital (8) | `fq` (0.9), `nitroimidazoles` (0.8), `sulf` (0.8) | `ag_group1`/`ag_group2` (0.35) |
| Bone/joint (9) | `rifamycins` (0.80), `oxa` (0.75), `fq` (0.70) | `ag_group1`/`ag_group2` (0.25), `poly` (0.2) |



These penetration values directly affect treatment outcomes in the model: a drug with 0.05 penetration to the CNS will be nearly ineffective for meningitis even if the bacterium is fully susceptible.


### 6.5 Drug potency matrix

Since intrinsic susceptibility differs by organism, the model encodes a **potency matrix** — a 42×62 table (42 bacteria × 62 named drugs) where each cell represents the baseline activity of that drug against that bacterium when no acquired resistance is present. Resistance mechanisms are then applied on top of that baseline through the separate 39-class enhancement system described in Section 7.2.

Potency is a dimensionless model input between 0 and 1. It summarises baseline activity separately from a person's drug exposure, site penetration and acquired resistance. MIC data, breakpoints and clinical use informed the modelling choices. These numbers are neither laboratory MICs nor breakpoint classifications.

**Evidence for baseline activity.** Natural susceptibility studies provide a useful check on differences between organisms. Examples include *E. coli* and *Shigella* ([Stock I and Wiedemann B, 1999](https://doi.org/10.1016/S0732-8893%2898%2900146-1)), *Klebsiella* species ([Stock I and Wiedemann B, 2001](https://doi.org/10.1099/0022-1317-50-5-396)), the *Enterobacter cloacae* complex ([Stock I et al., 2001](https://doi.org/10.1016/S0924-8579%2801%2900463-0)) and *Proteus* species ([Stock I, 2003](https://doi.org/10.1179/joc.2003.15.1.12)). They describe susceptibility distributions in collections of isolates. The percentage susceptible in routine surveillance also reflects acquired resistance, so using it directly as `potency_when_no_r` could count the effect of acquired resistance twice.

The [applicability lookup](../../src/rules/mod.rs) first checks the host group. For an eligible host it uses an explicit organism-specific or general override where configured. Otherwise the default rule excludes an acquired effect for a pair below the 0.15 potency threshold. Applicability of a drug effect and storage of a mechanism for the organism are separate questions.

Prescribing preference signals are represented through the `initiation_multiplier` parameter (e.g., fidaxomicin for *C. difficile* receives `initiation_multiplier = 1.05`).

A key modelling principle is that intrinsic or baseline non-susceptibility is represented exclusively through low or zero potency, rather than through the acquired-resistance variables. The table gives representative **zero and near-zero** rules from the current matrix; Appendix B.4 gives every organism–drug value. The configuration specifies the exact dimensionless values.

| Drug or class | Organisms | Current model setting | Biological or modelling basis |
|---|---|---:|---|
| Vancomycin | Modelled Gram-negative bacteria | 0.0–0.10 | The Gram-negative outer membrane excludes conventional vancomycin, producing intrinsic lack of activity |
| Metronidazole | Most modelled aerobic and facultative organisms | Usually 0.0–0.10 | Productive reductive activation is favoured at low redox potential; oxygen can reoxidise and quench the nitro radical. Explicit exceptions are configured separately, including *H. pylori* and the *M. genitalium* model value of 0.60 |
| Aztreonam | Modelled Gram-positive organisms | 0.0 | Aztreonam's narrow Gram-negative spectrum is represented through poor baseline activity against essential Gram-positive PBPs, not through absence of an outer-membrane entry route |
| Aminoglycosides | *C. difficile*, *B. fragilis* | 0.0 | Energy-dependent aminoglycoside uptake relies on membrane potential and electron transport and is greatly impaired under anaerobic conditions |
| Sulfanilamide | *B. fragilis* | 0.05 | Low activity of the early single-sulfonamide proxy. The current TMP–SMX value is 0.30 and is **not** zeroed |
| Nitrofurantoin | *S. maltophilia* | 0.0 | A model-scope exclusion reflecting the absence of an established clinical treatment role; it should not be read as a claim that one universal molecular mechanism has been demonstrated |
| Unprotected penicillins, first-/second-generation cephalosporins, carbapenems, macrolides, clindamycin, and aztreonam | *S. maltophilia* | 0.0–0.05 | Multiple intrinsic determinants—including L1/L2 β-lactamases and class-dependent efflux and permeability effects—support broadly low activity; the contribution of each determinant differs by drug class |

An exact value of 0.0 means that the pair has no baseline activity in the model. Near-zero values below `minimal_potency_threshold_for_drug_selection` (0.15) have a similar operational consequence for default drug selection and acquired-mechanism applicability, while preserving small differences among organism–drug pairs.

Key examples:
- Meropenem vs *E. coli*: 0.95 (very high potency — carbapenem against susceptible Gram-negative)
- Vancomycin vs *S. aureus*: 0.95 (first-line MRSA therapy)
- Vancomycin vs *E. coli*: 0.0 (outer membrane blocks access — intrinsic, not acquired)
- Metronidazole vs *C. difficile*: 0.90 (obligate anaerobe — activated drug reaches target)
- Metronidazole vs *S. aureus*: 0.0 (no baseline activity in the modelled facultative/aerobic context)
- Ceftriaxone vs *S. pneumoniae*: 0.95 (standard treatment for pneumococcal meningitis)
- Aztreonam vs *P. aeruginosa*: 0.80 (monobactam active against Gram-negatives including Pseudomonas)
- Aztreonam vs *S. aureus*: 0.0 (poor activity against essential Gram-positive PBPs — intrinsic spectrum exclusion)

**Using treatment studies to interpret the matrix.** A review of invasive non-typhoidal *Salmonella* in sub-Saharan Africa found far more evidence on resistance patterns than on treatment efficacy ([Tack B et al., 2020](https://doi.org/10.1186/s12916-020-01652-4)). Even where trials exist, the population and endpoint determine what can be inferred.

- MERINO compared piperacillin–tazobactam with meropenem in patients with ceftriaxone-resistant *E. coli* or *K. pneumoniae* bloodstream infection. It did not establish non-inferiority for 30-day mortality ([Harris PNA et al., 2018](https://doi.org/10.1001/jama.2018.12163)). This result concerns treatment of resistant infections and cannot determine the baseline meropenem value for *E. coli* above.
- The cefiderocol trials illustrate two ways to select patients. APEKS-NP enrolled patients with Gram-negative nosocomial pneumonia (Wunderink RG et al., 2021). CREDIBLE-CR enrolled patients with several infection sites on the basis of carbapenem resistance and was designed as a descriptive trial ([Bassetti M et al., 2021](https://doi.org/10.1016/S1473-3099%2820%2930796-9)). A comparison with either study needs to match the infection site and resistance profile.



### 6.6 Drug availability by region and era

The model makes antibiotics available from their configured introduction days. Sulfanilamide is the first available agent (1937), nalidixic acid (1963) provides an early quinolone-era exposure before the later fluoroquinolones such as ciprofloxacin (1987), and newer reserve agents enter only near the end of the historical horizon. This sequencing is essential for reproducing the emergence of resistance over the 20th and early 21st centuries; the exact model day for each introduction is generated in Appendix B.2.

**Regional availability:** Even after a drug is introduced globally, not all regions have equal access. Newer, more expensive drugs may be unavailable or rarely used in lower-income settings:

| Region | Access pattern |
|--------|---------------|
| North America | Full access to all drugs |
| Europe | Full access to all drugs |
| Asia | Most drugs available; limited access to tedizolid, ceftaroline (30%) |
| Oceania | Good access; limited novel agents (50%) |
| South America | Limited newer drugs (tedizolid and ceftaroline 10%, teicoplanin 30%, linezolid 50%, cefepime 80%); listed carbapenems currently have full configured availability |
| Africa | Basic antibiotics mostly 80–100%; ceftriaxone and cefepime 60%; vancomycin 30%; meropenem and imipenem 60%, ertapenem 50%; many newer drugs 0–10% |



These gradients affect both treatment and selection pressure. The configured African carbapenem multipliers are lower than full access but are not near-zero; several newer reserve agents remain at 0–10%. The model can therefore represent reduced access and fewer fallback options without treating all carbapenems as absent.

These availability tiers should be interpreted as qualitative access strata rather than audited procurement shares. They summarize broad world patterns in which older essential antibiotics are much more widely available than newer reserve agents, and in which stewardship, financing, regulatory approval, supply-chain reliability, and laboratory support jointly determine whether a drug is realistically usable in practice (World Health Organization GLASS-AMU report, 2025; World Health Organization UHC fact sheet, 2025). The person's current travel region selects the formulary, with the living region used while at home. A multiplier below 0.01 excludes the drug; an eligible multiplier also weights its selection score, so partial availability affects both membership and probability.



#### Drug introduction dates

Each drug has an earliest eligible day in `[introduction_days]` in [the configuration](../../inputs/amr-config.toml). Day zero is the start of 1930. A drug cannot be selected before that day. Regional access, rollout rules and prescribing restrictions can delay actual use. Appendix B.2 lists the configured day for all 62 drugs in the “Intro (days)” column.

**Historical special case — colistin withdrawal and reintroduction.** Colistin was introduced in 1952 but experienced a clinical eclipse between approximately 1970 and 1995 due to severe nephrotoxicity and the availability of better-tolerated agents. The framework reflects this by reducing colistin availability to **5% of normal** during the withdrawal window (1970–1995 in calendar terms), modelling the situation where colistin was rarely prescribed outside select research and compassionate-use contexts. From 1995 onward, colistin availability returns to its regional baseline, reflecting its reintroduction as a last-resort agent for multi-drug-resistant Gram-negative bacteria (Li J et al., 2006).

Sulfanilamide and penicillin G use a gradual post-introduction access ramp rather than becoming fully available everywhere on the introduction day. The ramp starts in 1937 for sulfanilamide and in 1942 for penicillin G, so penicillin G has no availability before 1942 even though its configured introduction day (3,555, late 1939) is earlier. The ramp lasts six years in North America and Europe, eighteen years in Africa, and ten years in the other configured regions. Their regional availability becomes eligible once the resulting multiplier reaches the usual 0.01 threshold.

The 1937 report of sulfanilamide treatment for meningococcal meningitis documents clinical use by that year (reprinted in [Schwentker FF et al., 1984](https://doi.org/10.1001/jama.251.6.788)). The regional rates of uptake remain modelling assumptions.


### 6.7 Drug toxicity

Some drugs — particularly `ag_group1`/`ag_group2` agents (nephrotoxicity, ototoxicity) and `poly` (`colistin`, nephrotoxicity) — carry significant toxicity risks. The model simulates drug toxicity as a **reservoir** that accumulates with continued use and decays when the drug is stopped.

Toxicity can cause two outcomes:

**1. Drug discontinuation (sub-lethal toxicity):** When toxicity accumulates, the treating clinician may stop the drug. This is the more common outcome; for example, rising creatinine during gentamicin exposure may prompt a switch to a less nephrotoxic alternative. The model implements this as a **threshold check**: each day, the combined daily toxicity death risk (see below) is computed; if it exceeds a sub-lethal threshold, the drug with the highest toxicity reservoir is discontinued.

| Factor | Parameter | Value | Effect |
|--------|-----------|-------|--------|
| Sub-lethal threshold | `toxicity_discontinuation_threshold` | 0.00001 | When the daily toxicity death risk exceeds this level, the (most-toxic) drug is stopped |
| Recent toxicity avoidance | Avoidance penalty | ×0.001 (1000× penalty) | After stopping a drug for toxicity, it receives a strong prescribing penalty during the avoidance window |
| Avoidance window | `toxicity_discontinuation_avoidance_days` | 30 days | How long the prescriber avoids re-prescribing the toxicity-stopped drug |


**2. Drug-related death.** The model decays each drug's toxicity reservoir and adds the day's positive drug level multiplied by its hazard per unit. The person-level hazard therefore includes residual toxicity from previous days. The model applies age, immune and hospital multipliers to that hazard and bounds the resulting daily probability between zero and one.

| Factor | Parameter | Value | Effect |
|--------|-----------|-------|--------|
| Drug-specific hazard | Per-drug hazard rate | 0 to 2.5×10⁻⁸ | Colistin has the highest configured per-unit hazard, followed by the aminoglycosides |
| Infant vulnerability | `toxicity_age_multiplier_infant` | ×1.8 | Neonates more vulnerable to drug toxicity |
| Child vulnerability | `toxicity_age_multiplier_child` | ×1.2 | Moderate additional risk |
| Adult (reference) | `toxicity_age_multiplier_adult` | ×1.0 | Reference group |
| Elderly vulnerability | `toxicity_age_multiplier_elderly` | ×2.2 | Highest toxicity vulnerability — reduced renal clearance, polypharmacy |
| Immunosuppressed | `toxicity_immunosuppressed_multiplier` | ×2.5 | Immune compromise increases toxicity risk |
| Hospitalised | `toxicity_hospital_multiplier` | ×1.3 | Hospitalised patients are often sicker but also monitored |

**Interpreting toxicity outcomes.** In ATTACK, nephrotoxicity was less frequent with sulbactam–durlobactam than with colistin in patients with serious *Acinetobacter baumannii–calcoaceticus* complex infections. Both groups also received imipenem–cilastatin ([Kaye KS et al., 2023b](https://doi.org/10.1016/S1473-3099%2823%2900184-6)). In ACORN, the groups receiving cefepime or piperacillin–tazobactam had similar results for the primary outcome of acute kidney injury or death, but patients allocated to cefepime had fewer days alive and free of delirium or coma ([Qian ET et al., 2023](https://doi.org/10.1001/jama.2023.20583)). The single toxicity reservoir cannot distinguish renal from neurological harm. These trial outcomes do not directly measure the daily probability of death attributed to a drug.


### 6.8 Antibiotic infection prevention

**Intended requirement.** Patients who are already receiving an effective antibiotic are partially protected against acquiring new infections (Bratzler DW et al., 2013). Each current antibiotic that is effective against the incoming organism independently has probability `antibiotic_infection_prevention_efficacy = 0.7` of preventing establishment. Current therapy does not protect an incoming organism that is resistant to it.

**Implemented event law.** The code first lets a prospective acquisition pass the incidence draw and assembles its complete incoming resistance-mechanism profile. For each positive-level current drug course it calculates effective activity as baseline bacterium-drug potency × current drug level × $(1-r)$, where $r$ is the incoming profile's resistance level normalised to the configured maximum. If no current drug has activity strictly greater than 0.5, prevention probability is zero and no prevention draw is evaluated. Each qualifying current drug receives an independent, canonically drug-keyed draw with probability 0.7. For $k$ qualifying drugs the probability that at least one draw prevents the prospective infection is $1-(1-0.7)^k$: 0, 0.7, 0.91 and 0.973 for $k=0,1,2,3$. Stopped courses with residual level do not qualify, and partial resistance can move a drug across the strict activity threshold. Syndrome penetration is absent because this gate precedes syndrome assignment.

Prevention is evaluated before syndrome assignment and episode incorporation, so at most one prevented outcome is recorded and a prevented candidate creates no infection episode or accepted acquisition-incidence event. The global 0.7 coefficient remains a model assumption and this correction does not establish its empirical validity.


---


## 7. Resistance Dynamics

This section describes how the model represents the biology of resistance emergence and spread. The model tracks resistance at the level of individual **mechanisms**. This matters because the same phenotype (e.g., "carbapenem-resistant *K. pneumoniae*") can arise from very different mechanisms (KPC, NDM, OXA-48), each with different implications for treatment, spread, and even which novel drugs might still work.

**Mechanism-centred architecture.** V3 stores an infection's full mechanism set, its majority subset and the separate carriage profile. Drug effects are derived from these sets. Section 3.4 describes how the [circulating profile library](../../src/engine_v3/profile_reservoir.rs) separates current prevalence from historical observations. [Appendix D](#d2-state-and-observations) describes the corresponding records.

The architecture is primarily mechanism-by-mechanism for **de novo** emergence under active drug pressure.


### 7.1 Resistance mechanisms

The model explicitly tracks **46** distinct resistance mechanisms. Each mechanism represents a specific biological pathway: an enzyme that destroys the drug, a mutation that changes the drug's target, a pump that ejects the drug from the cell, or a barrier that prevents the drug entering.

The table below lists every mechanism, the drugs it affects, and which bacteria can acquire it. It is intended as a reference table. The last two columns distinguish the broad bacterial-group masks from the **final** acquisition eligibility after the exact per-host rules are applied (for example, OmpK35/36 loss is modelled only in *Klebsiella pneumoniae*, OprD loss only in *Pseudomonas aeruginosa*, and ErmB/Cfr/TetM are excluded for *Helicobacter pylori*). The key point is that each mechanism has a defined scope: ESBL enzymes (rows 1–3) relate to `pen`, `c1_2g`, `c3g`, `c4g`, and related monobactam-active entries but not `carb_group1`/`carb_group2`, while KPC and NDM/VIM (rows 6–7) compromise the carbapenem classes as well, for example.


  | Mechanism | Variable name | Description | Explicit Drugs Affected | Bacterial groups (pre-override) | Final acquisition hosts |
  |-----------|--------------|-------------|-------------------------|-------------------------------|-------------------------|
   | ESBL CTX-M | `enzyme_esbl_ctx_m` | Extended-spectrum β-lactamase | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `aztreonam`, `flucloxacillin`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | ESBL TEM | `enzyme_esbl_tem` | Extended-spectrum β-lactamase | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `aztreonam`, `flucloxacillin`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | ESBL SHV | `enzyme_esbl_shv` | Extended-spectrum β-lactamase | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `aztreonam`, `flucloxacillin`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | KPC | `enzyme_kpc` | *K. pneumoniae* carbapenemase | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `ceftolozane_tazobactam`, `meropenem`, `imipenem_c`, `ertapenem`, `aztreonam`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `ceftazidime_avibactam`, `meropenem_vaborbactam`, `flucloxacillin`, `aztreonam_avibactam`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | NDM/VIM | `enzyme_ndm_vim` | Metallo-β-lactamases | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `ceftolozane_tazobactam`, `meropenem`, `imipenem_c`, `ertapenem`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `ceftazidime_avibactam`, `meropenem_vaborbactam`, `flucloxacillin`, `aztreonam_avibactam`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | OXA-48 | `enzyme_oxa_48` | Oxacillinase-type carbapenemase | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `meropenem`, `imipenem_c`, `ertapenem`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `ceftazidime_avibactam`, `meropenem_vaborbactam`, `flucloxacillin`, `aztreonam_avibactam`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | AmpC CMY | `enzyme_ampc_cmy` | Plasmid-mediated AmpC β-lactamase | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `ceftolozane_tazobactam`, `aztreonam`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `flucloxacillin`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | AmpC DHA | `enzyme_ampc_dha` | Plasmid-mediated AmpC β-lactamase | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `ceftolozane_tazobactam`, `aztreonam`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `flucloxacillin`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | AmpC derepression | `mutation_ampc_derepression` | Chromosomal AmpC derepression (*ampC* regulatory mutations in SPACE organisms) — chromosomal, non-transferable | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `ceftolozane_tazobactam`, `aztreonam`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `flucloxacillin`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | PBP2a/MecA | `target_site_pbp2a_meca` | PBP alteration (MRSA) | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftolozane_tazobactam`, `meropenem`, `imipenem_c`, `ertapenem`, `aztreonam`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `ceftazidime_avibactam`, `meropenem_vaborbactam`, `flucloxacillin`, `aztreonam_avibactam`, `cefixime` | Staphylococci | as groups |
   | VanA | `target_site_van_a` | High-level vancomycin resistance | `vancomycin`, `teicoplanin`, `dalbavancin` | Staphylococci, Streptococci | as groups |
   | VanB | `target_site_van_b` | Variable-level vancomycin resistance | `vancomycin` | Staphylococci, Streptococci | as groups |
   | GyrA (pri.) | `mutation_gyra_primary` | DNA gyrase mutation (step 1) | `ciprofloxacin`, `ofloxacin`, `nalidixic_acid` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes, Spirochetes, Helicobacter, Mycobacteria, Streptococci | as groups |
   | GyrA + ParC | `mutation_gyra_parc_secondary` | Additional topoisomerase mutation | `ciprofloxacin`, `levofloxacin`, `moxifloxacin`, `ofloxacin` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes, Spirochetes, Helicobacter, Mycobacteria, Streptococci | as groups |
   | Qnr | `protection_qnr` | Quinolone resistance protein | `ciprofloxacin`, `levofloxacin`, `moxifloxacin`, `ofloxacin` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | 16S rRMT | `enzyme_16s_rrmt` | 16S rRNA methyltransferase | `gentamicin`, `tobramycin`, `amikacin` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | ErmB | `target_site_erm_b` | Erythromycin ribosome methylase | `erythromycin`, `azithromycin`, `clarithromycin`, `clindamycin`, `quinu_dalfo` | Staphylococci, Fastidious, Anaerobes, Helicobacter, Streptococci | all group hosts except `helicobacter_pylori` |
   | Cfr | `target_site_cfr` | 23S rRNA methyltransferase | `clindamycin`, `linezolid`, `tedizolid`, `chloramphenicol`, `retapamulin` | Staphylococci, Fastidious, Anaerobes, Helicobacter, Streptococci | all group hosts except `helicobacter_pylori` |
   | CAT | `enzyme_cat` | Chloramphenicol acetyltransferase | `chloramphenicol` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes, Spirochetes, Helicobacter, Mycobacteria, Streptococci | as groups |
   | AcrAB-TolC | `efflux_acrab_tolc` | Gram-negative efflux pump | `ciprofloxacin`, `tetracycline`, `doxycycline`, `minocycline`, `tigecycline`, `chloramphenicol` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | MexXY-OprM | `efflux_mexxy_oprm` | Pseudomonas-specific efflux pump | `gentamicin`, `tobramycin`, `amikacin`, `ciprofloxacin`, `tetracycline`, `doxycycline`, `minocycline`, `chloramphenicol` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | OmpK35/36 | `porin_loss_ompk35_36` | Outer membrane porin loss (Klebsiella only) | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `meropenem`, `imipenem_c`, `ertapenem`, `aztreonam`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `ceftazidime_avibactam`, `meropenem_vaborbactam`, `aztreonam_avibactam`, `cefixime` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | only `klebsiella_pneumoniae` |
   | OprD | `porin_loss_oprd` | Carbapenem channel loss (Pseudomonas only) | `meropenem`, `imipenem_c`, `meropenem_vaborbactam` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | only `pseudomonas_aeruginosa` |
   | MCR-1 | `modification_mcr_1` | Mobilised colistin resistance | `colistin` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | Polymyxin regulatory | `mutation_polymyxin_regulatory` | Chromosomal polymyxin resistance (*mgrB*, *pmrAB*, *phoPQ*, *lpx*) — chromosomal, non-transferable | `colistin` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes | as groups |
   | Global eff. | `global_efflux_pump` | Non-specific efflux upregulation | `ciprofloxacin`, `tetracycline`, `doxycycline`, `minocycline`, `tigecycline`, `chloramphenicol` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes, Spirochetes, Helicobacter, Mycobacteria, Streptococci | as groups |
   | Folate path | `mutation_folate_pathway` | Altered dihydrofolate reductase | `sulfanilamide`, `trim_sulf` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes, Spirochetes, Helicobacter, Mycobacteria, Streptococci | as groups |
   | Nitroreduct | `mutation_nitroreductase` | Nitroreductase loss | `nitrofurantoin`, `metronidazole`, `furazolidone` | Staphylococci, Enterobacterales, Enteric Pathogens, Fastidious, Anaerobes, Helicobacter, Streptococci | as groups |
   | FosA/FosB | `enzyme_fos` | Fosfomycin-modifying enzyme | `fosfomycin` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Streptococci | as groups |
   | MprF | `mutation_mpr_f` | Membrane charge modification | `daptomycin` | Staphylococci | as groups |
   | LiaFSR/Cls | `mutation_liafsr_cls` | Enterococcal daptomycin resistance — chromosomal, non-transferable | `daptomycin` | Streptococci | only `enterococcus_faecalis`, `enterococcus_faecium` |
   | RpoB | `mutation_rpo_b` | RNA polymerase mutation | `fidaxomicin`, `rifampicin` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes, Spirochetes, Helicobacter, Mycobacteria, Streptococci | as groups |
   | FusB | `protection_fus_b` | Fusidic acid resistance determinant | `fusidic_a` | Staphylococci | as groups |
   | TetM/TetO | `protection_tet_m` | Ribosomal protection | `tetracycline`, `doxycycline`, `minocycline` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes, Spirochetes, Helicobacter, Mycobacteria, Streptococci | all group hosts except `helicobacter_pylori` |
   | AAC/APH/ANT | `enzyme_aac_aph` | Aminoglycoside-modifying enzymes | `gentamicin`, `tobramycin`, `amikacin` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Streptococci | as groups |
   | blaZ | `enzyme_bla_z` | Inhibitor-susceptible staphylococcal penicillinase | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin` | Staphylococci | only `staphylococcus_aureus`, `staphylococcus_epidermidis` |
   | Narrow-spec. GN penicillinase | `enzyme_narrow_spectrum_gram_negative_penicillinase` | Inhibitor-susceptible narrow-spectrum Gram-negative penicillinase (TEM-1/ROB/BRO proxy) | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin` | Enterobacterales, Enteric Pathogens, Fastidious | only `citrobacter_spp.`, `enterobacter_spp.`, `escherichia_coli`, `klebsiella_pneumoniae`, `morganella_spp.`, `proteus_spp.`, `serratia_spp.`, `p_stuartii`, `salmonella_enterica_serovar_typhi`, `salmonella_enterica_serovar_paratyphi_a`, `invasive_non-typhoidal_salmonella_spp.`, `shigella_spp.`, `neisseria_gonorrhoeae`, `haemophilus_influenzae`, `vibrio_cholerae`, `enterobacter_cloacae`, `yersinia_enterocolitica`, `moraxella_catarrhalis` |
   | MphA | `enzyme_mph_a` | Macrolide phosphotransferase | `erythromycin`, `azithromycin`, `clarithromycin` | Enterobacterales, Enteric Pathogens | as groups |
   | OXA-Acinetob. | `enzyme_oxa_acinetobacter` | OXA-23/40/58 carbapenemases (A. baumannii) | `ceftazidime`, `cefepime`, `meropenem`, `imipenem_c`, `ertapenem`, `ceftazidime_avibactam` | Nonfermenters | as groups |
   | 23S rRNA | `mutation_23s_rrna` | 23S rRNA point mutation | `erythromycin`, `azithromycin`, `clarithromycin` | Enteric Pathogens, Fastidious, Helicobacter, Streptococci | as groups |
   | 23S rRNA (oxa) | `mutation_23s_rrna_oxazolidinone` | 23S rRNA domain V mutation conferring linezolid/tedizolid resistance — chromosomal, non-transferable | `linezolid`, `tedizolid` | Staphylococci, Streptococci | as groups |
   | TetA/B/C | `efflux_tet_abc` | Gram-negative tetracycline efflux | `tetracycline`, `doxycycline` | Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious | as groups |
   | PBP mosaic | `mutation_pbp_mosaic` | Penicillin-binding protein mosaic mutations — reduced β-lactam affinity | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `cephalexin`, `cefazolin`, `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefepime`, `ceftaroline`, `ceftolozane_tazobactam`, `aztreonam`, `amoxicillin_clavulanate`, `piperacillin_tazobactam`, `ampicillin_sulbactam`, `ticarcillin_clavulanate`, `ceftazidime_avibactam`, `flucloxacillin`, `aztreonam_avibactam`, `cefixime` | Staphylococci, Enterobacterales, Nonfermenters, Enteric Pathogens, Fastidious, Anaerobes, Spirochetes, Helicobacter, Mycobacteria, Streptococci | as groups |
   | mtrCDE efflux | `efflux_mtr_cde` | mtrCDE-type broad efflux pump | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `erythromycin`, `azithromycin`, `clarithromycin`, `tetracycline`, `doxycycline`, `minocycline`, `chloramphenicol` | Enteric Pathogens, Fastidious | as groups |
   | 16S rRNA tet | `mutation_16s_rrna_tetracycline` | H. pylori 16S rRNA tetracycline target mutation — chromosomal, non-transferable | `tetracycline`, `doxycycline`, `minocycline` | Helicobacter | only `helicobacter_pylori` |
   | Siderophore uptake | `mutation_siderophore_uptake` | Chromosomal loss/alteration of ferric-siderophore uptake used by cefiderocol — chromosomal, non-transferable | `cefiderocol` | Enterobacterales, Nonfermenters | as groups |



### 7.2 Mechanism–drug-class enhancement multipliers

Each mechanism a bacteria has **reduces** drug efficacy by a specific amount. The "enhancement multiplier" (0.0–1.0) represents by **how much** a drug's effectiveness is reduced:

- **0.0** = the mechanism has no effect on this drug (e.g., a tetracycline efflux pump does nothing against meropenem)
- **0.95** = the mechanism eliminates 95% of the drug's activity (e.g., NDM metallo-β-lactamase virtually destroys carbapenem efficacy)
- **1.0** = complete resistance - the mechanism being present means the drug has no effect (the same as if it had potency 0 (ie. maximal "intrinsic resistance"))

There are 46 mechanisms × 39 drug classes = 1,794 individual values. The table below shows the **global default** multiplier for the major mechanisms discussed most often in the text (used when a specific per-class value has not been directly specified):

These enhancement multipliers should be interpreted as qualitative within-model effect sizes rather than literal MIC shifts or breakpoint translations. Their role is to preserve the clinically familiar ordering in which carbapenemases, van genes, and key target-site alterations have very large effects, whereas efflux and permeability mechanisms are usually weaker on their own, while final residual drug activity still depends on baseline potency, site penetration, and combination with other mechanisms.

| Mechanism | Multiplier | Clinical interpretation |
|-----------|-----------|----------------------|
| NDM/VIM | 0.95 | Near-complete resistance — these metallo-β-lactamases destroy almost all β-lactams |
| VanA | 0.99 | Near-complete vancomycin resistance |
| KPC | 0.95 | Very high — KPC carbapenemases severely compromise carbapenems |
| PBP2a/MecA | 0.99 | Very high — defines MRSA; eliminates nearly all β-lactam activity |
| ESBL CTX-M | 0.80 | High — but β-lactamase inhibitor combinations retain partial activity |
| VanB | 0.99 | Very high vancomycin resistance |
| GyrA + ParC | 0.95 | High-level fluoroquinolone resistance (double mutation) |
| 16S rRMT | 0.95 | High-level aminoglycoside resistance |
| ESBL TEM | 0.60 | Moderate-high |
| OXA-48 | 0.60 | Moderate-high — but with variable carbapenem MICs |
| ErmB | 0.90 | MLS-B resistance (macrolides, lincosamides) |
| RpoB | 0.95 | Rifampicin resistance |
| ESBL SHV | 0.60 | Moderate-high |
| Cfr | 0.95 | Cross-resistance to oxazolidinones and phenicols |
| AmpC CMY/DHA | 0.70 | Moderate-high — overcomes β-lactamase inhibitors too |
| CAT | 0.90 | Chloramphenicol resistance |
| GyrA primary | 0.40 | First-step fluoroquinolone resistance (partial) |
| Folate pathway | 0.85 | Trimethoprim-sulfamethoxazole resistance |
| FusB | 0.70 | Fusidic acid resistance |
| FosA | 0.80 | Fosfomycin resistance |
| MCR-1 | 0.85 | Colistin resistance — critically important as colistin is the last resort |
| Nitroreductase | 0.70 | Nitrofurantoin resistance |
| OprD | 0.80 | Porin loss — carbapenem resistance (mainly in *Pseudomonas*) |
| MprF | 0.60 | Daptomycin resistance |
| OmpK35/36 | 0.25–0.40 by β-lactam class | Porin loss — reduced β-lactam influx in *K. pneumoniae*; larger phenotypes commonly arise when porin loss combines with β-lactamases |
| Qnr | 0.20 | Low-level quinolone resistance (facilitates further mutation) |
| MexXY-OprM | 0.30 | Efflux pump — aminoglycoside/FQ resistance in *Pseudomonas* |
| AcrAB-TolC | 0.30 | Gram-negative efflux — modest broad-spectrum resistance |
| Global efflux | 0.20 | Non-specific efflux — weakest single mechanism |
| AmpC derepression | 0.75 | Derepressed chromosomal AmpC — β-lactamase inhibitor combinations show reduced activity compared to plasmid AmpC |
| Polymyxin regulatory | 0.90 | Chromosomal colistin resistance (*mgrB*, *pmrAB*, *phoPQ*, *lpx*) — high-level, comparable to MCR-1 |
| LiaFSR/Cls | 0.75 | Enterococcal daptomycin resistance via *liaFSR/cls* cell-envelope remodeling |
| 23S rRNA (oxa) | 0.85 | Domain V 23S rRNA mutation conferring linezolid/tedizolid resistance in staphylococci and enterococci |
| MphA | 0.85 | Macrolide phosphotransferase (MphA) — confers high-level resistance (8–32× MIC increase) to azithromycin, erythromycin, and clarithromycin in *Shigella* and other Enterobacterales|



### 7.3 Resistance emergence

This subsection concerns **de novo resistance emergence during treatment**. In the current model, this pathway is only evaluated when a patient is actively exposed to antibiotics.

**Sub-therapeutic exposure and resistance emergence:**

Given the familiar mutant selection window framework (Drlica K et al., 2007), the model parameterises emergence probability as a function of drug concentration that peaks at intermediate exposure:

- **Very low drug levels:** Minimal selective pressure; resistant and susceptible subpopulations have little differential advantage.
- **Sub-therapeutic levels:** Susceptible bacteria are differentially suppressed while resistant mutants retain a survival advantage — the peak of the emergence curve.
- **Full therapeutic levels:** Both susceptible and resistant bacteria are strongly suppressed.

Within this framework, incomplete courses, poor adherence, and underdosing matter because they extend the time spent in the sub-therapeutic selection window.

**The emergence formula:**

For de novo emergence in an active infection under antibiotic exposure, the model calculates:

```
emergence_rate = mechanism_rate
               × run_pathway_infection_de_novo_multiplier
               × counterfactual_resistance_multiplier
               × (1 + bacteria_level_factor)
               × max_emergence_drug_factor
               × multi_drug_penalty_factor
```

| Factor | What it represents |
|---|---|
| `mechanism_rate` | How biologically likely this bacterium is to acquire this specific mechanism |
| `run_pathway_infection_de_novo_multiplier` / `counterfactual_resistance_multiplier` | Run-level and scenario-level scaling applied on top of the organism-specific baseline |
| `bacteria_level_factor` | Logarithmic scaling by bacterial load |
| `max_emergence_drug_factor` | Drug-exposure term: the highest revised selection-window factor across the infection-site exposures of applicable active drugs (site-level exposure rule below) |
| `multi_drug_penalty_factor` | Suppression when multiple relevant drugs are used together |



#### Organism-specific emergence parameters

De novo resistance emergence is parameterised directly at the **bacterium-mechanism** level. Each organism therefore has its own baseline emergence profile across the various mechanisms, with zeros retained for biologically implausible combinations (for example, *S. pyogenes* acquiring NDM-type carbapenemase remains disallowed).

For active infection, the daily hazard for a given mechanism is:

```
mechanism_emergence_rate = mechanism_rate
                          × run_pathway_infection_de_novo_multiplier
                          × counterfactual_resistance_multiplier
                          × (1 + bacteria_level_factor)
                          × max_emergence_drug_factor
                          × multi_drug_penalty_factor
```

The additional terms do distinct jobs:

| Term | Role in the model |
|------|---------------------------|
| `mechanism_rate` | Organism-specific baseline for that exact mechanism |
| `bacteria_level_factor` | Log-scaled increase with within-host bacterial burden, bounded by the configured organism maximum |
| `max_emergence_drug_factor` | Drug-exposure effect, highest at intermediate site concentrations, declining continuously to exactly zero at zero effective site exposure, and low at fully suppressive exposure |
| `multi_drug_penalty_factor` | Suppression of emergence when two or more relevant drugs are active and the candidate mechanism covers only part of the regimen |
| `run_pathway_infection_de_novo_multiplier` / `counterfactual_resistance_multiplier` | Run-level or scenario-level scaling applied without changing the organism-specific baseline table |

**Site-level exposure rule (revised).** The drug-exposure terms above are evaluated at the standardized site level `x = level x penetration / initial_level` (clamped to [0, 10]; `x = 0` whenever the level, the normalization level, or the syndrome penetration is non-positive), so a drug that does not reach the infection site exerts no selection. The selection-window factor is `F(x) = 0` for `x <= 0`, and otherwise the Gaussian window multiplied by the continuous low-exposure gate `x/(x + 0.05)` normalised by its value at the peak and clamped to [0, 1]. Consequently the factor declines continuously toward zero as `x -> 0+` (there is no discontinuous distant-exposure floor at small positive exposure), peaks at exactly 1.0 at `x = 0.5`, and is identical to the unmodified Gaussian window on the whole region `x >= 0.5` (the clamped gate saturates there); the revised and prior rules differ only for `0 < x < 0.5`.

Three further boundaries of the same rule apply. A drug counts as a protective combination component for the multi-drug penalty only when its remaining site activity after pre-existing resistance, `potency x x x (1 - normalized resistance)`, reaches 0.15 (inclusive), so a fully resisted drug no longer counts. Minority-to-majority promotion and infection-side reversion blocking are gated by infection-site pressure `potency x x >= 0.05` (inclusive): a drug with zero effective site exposure neither promotes nor blocks reversion. The adopted rule also places this gate on cleanup of residual resistance fields when no mechanism remains, but the audited v3 route has no independent mechanismless resistance field or cleanup transition: its per-drug resistance values are derived from genotype profiles. The cleanup gate therefore has no v3 state on which to act; it remains an obligation if such independent residual state is introduced later. The values 0.05 (half-saturation, `resistance_emergence_low_exposure_half_saturation`), 0.15 (counting, `resistance_combination_minimum_site_effective_activity`), and 0.05 (selection, `resistance_local_selection_minimum_site_activity`) are rule-structure values with author-specified defaults - part of the rule's semantics, not calibration targets. V3 reads these parameters from the shared configuration. Earlier V3 revisions used constants with the same values.



**Minority-to-majority evolution.** A mechanism newly present in `mechanism_any` but not yet in `mechanism_majority` receives one daily promotion attempt with probability `majority_r_evolution_rate_per_day_when_drug_present` (default 0.18) whenever at least one applicable drug reaches the site-pressure selection gate of the revised rule (`potency x x >= 0.05`; a drug with zero effective site exposure neither promotes nor blocks). Concurrent applicable drugs do not create additional attempts. A successful transition affects the dominant profile contributed to the circulating-strain cache and the mechanism's HGT donor strength; it does not change the already mechanism-derived `any_r` value.

Population realism is distributed across three parts of the model: organism-specific infection acquisition parameters determine how often each pathogen appears, organism-specific mechanism baselines determine which resistance pathways are plausible and how readily they arise, and within-host modifiers determine whether the ecological conditions for emergence are present on a given day.

**Microbiome pathway.** While a bacterium is carried, each absent applicable mechanism receives one daily emergence attempt whenever at least one active drug has a positive current level and is applicable to that bacterium-mechanism pair. Concurrent applicable drugs do not create additional attempts. The probability uses the same organism-mechanism baseline table with counterfactual scaling, but it does not use the infection-burden, concentration-window, or multidrug-penalty terms described above. The former `run_pathway_microbiome_de_novo_multiplier` and `microbiome_de_novo_multiplier` compatibility multipliers have been removed as redundant neutral controls. Current drug pressure is therefore a binary trigger in this pathway.

These parameters should therefore be read as **effective emergence hazards** rather than literal mutation-rate measurements. The organism-mechanism parameters reflect assumptions about biology and treatment ecology as well as the intended targets. There is no separate incidence-band layer.

**Run-level pathway multipliers.** The baseline run uses a small set of `run_pathway_*` multipliers as neutral sensitivity-analysis controls (defaults all 1.0) without rewriting organism-specific baselines. Five are retained: `run_pathway_infection_de_novo_multiplier` scales de novo emergence during active infection; `run_pathway_hgt_multiplier` scales horizontal gene transfer; `run_pathway_reversion_rate_multiplier` scales mechanism loss in infection and carriage; `run_pathway_microbiome_acquisition_multiplier` gates resistance-profile inheritance when new carriage is acquired; and `run_pathway_ratchet_enabled` toggles the dynamic ratchet. The former microbiome de-novo, carrier-inheritance, community-dilution, and microbiome-disruption pathway multipliers, and the plain global `infection_de_novo_multiplier`, `microbiome_de_novo_multiplier`, and `hgt_multiplier`, have been removed as redundant neutral controls. [The configuration](../../inputs/amr-config.toml) sets each of the five controls to `1.0` by default. V3 requires all five entries. The removed names have no remaining effect. The V1 counterfactual branch is outside the V3 base run (§3.4).




### 7.4 Resistance reversion and fitness costs

Since fitness costs mean resistant bacteria often replicate more slowly than susceptible competitors in the absence of antibiotic pressure (Andersson DI & Hughes D, 2010), resistance can gradually decline when drug use is reduced. The model assigns each mechanism a daily **reversion rate**, used as an effective probability of removing the mechanism from carriage or demoting it from the dominant active-infection strain when no selecting antibiotic is present. Higher rates represent faster effective turnover; lower rates represent greater persistence. This is a compressed population/within-host approximation rather than a literal genetic back-mutation rate. In the rules engine, per-mechanism reversion rates are scaled by `run_pathway_reversion_rate_multiplier` (default 1.0) and, outside hospital, by a community reversion multiplier (global value 0.1, with bacterium-specific values for four bacteria; Section 7.4.1).

Reversion operates in **both** compartments, but not in exactly the same way. In the active infection, fitness-cost loss removes a mechanism from `mechanism_majority`, so it no longer contributes to majority-strain surveillance or seeding of newly acquired infections; `mechanism_any` is retained for the currently infected individual. In the microbiome compartment, reversion removes the mechanism from `mechanism_microbiome`, after which `microbiome_r` is re-derived from the updated carriage flags. In each compartment, a mechanism can only revert on a given day if no antibiotic with selective pressure for that mechanism is currently present. Carriage mechanisms are evaluated independently, so a drug selecting one mechanism does not preserve unrelated mechanisms. Both compartments use the same cached bacterium-drug-mechanism applicability predicate, but their drug triggers differ under the revised site-level rule of Section 7.3: the active infection shields a majority mechanism only while an applicable drug keeps infection-site pressure `potency x x >= 0.05`, while carriage keeps the plain positive-level binary trigger. The cached predicate starts from the molecular mechanism-to-drug map, applies any explicit overrides, and excludes pairs whose susceptible-organism potency is below the model's non-negligible threshold unless explicitly retained. A class-mapped but intrinsically inactive drug therefore does not preserve a mechanism that provides no additional modelled advantage.

Key patterns:
- **Most stable:** Single point mutations (e.g., *gyrA* fluoroquinolone resistance, reversion 0.0001/day) — the mutation barely affects the bacterium's fitness, so it persists for years even without ciprofloxacin pressure
- **Least stable:** Complex multi-gene cassettes (e.g., VanA/VanB vancomycin resistance, reversion 0.002/day; *rpoB* rifampicin resistance, 0.002/day) — these impose significant metabolic costs and are lost relatively quickly without glycopeptide or rifampicin exposure
- **Default** for non-mechanism-specific resistance: 0.0004/day

The full reversion rates by mechanism category:

### Enzymatic Inactivation
| Mechanism | Reversion Rate (per day) | Clinical Notes |
| :--- | :--- | :--- |
| **KPC** (*bla*KPC) | `0.001` | Plasmid-mediated carbapenemase; moderate maintenance cost. |
| **NDM / VIM** | `0.0015` | Metallo-β-lactamases, frequently on large, high-burden mobile genetic elements. |
| **OXA-48** | `0.0005` | Class D carbapenemase; comparatively lower fitness burden. |
| **ESBL CTX-M / TEM / SHV** | `0.0006` | Standard extended-spectrum β-lactamases. |
| **AmpC DHA** | `0.0006` | Plasmid-mediated AmpC; typical cost profile. |
| **AmpC CMY** | `0.0001` | Often native gene upregulation; minimal fitness loss to maintain. |
| **AmpC derepression** | `0.0002` | Chromosomal *ampC* regulatory mutation (SPACE organisms); low-moderate maintenance cost. |
| **FosA** | `0.0005` | Plasmid-mediated fosfomycin resistance; moderate cost. |
| **CAT** | `0.0005` | Chloramphenicol acetyltransferase. |
| **16S rRMTase** | `0.0005` | Ribosomal RNA methyltransferases conferring high-level aminoglycoside resistance. |



### Target Site Alterations
| Mechanism | Reversion Rate (per day) | Clinical Notes |
| :--- | :--- | :--- |
| **PBP2a / *mecA*** | `0.0009` | High energetic cost associated with maintaining the staphylococcal cassette chromosome *mec* (SCC*mec*). |
| ***erm(B)*** | `0.002` | High reversion rate; target methylation for macrolide-lincosamide-streptogramin B (MLS-B) resistance. |
| **VanA / VanB** | `0.002` | Highly complex target reprograming (D-Ala-D-Ala to D-Ala-D-Lac); significant energetic drain in the absence of glycopeptide exposure. |
| **CFR** | `0.0005` | RNA methyltransferase (oxazolidinone/phenicol cross-resistance). |
| **LiaFSR/Cls** | `0.0015` | Enterococcal *liaFSR/cls* cell-envelope remodeling for daptomycin resistance; significant metabolic burden without daptomycin pressure. |
| **23S rRNA (oxazolidinone)** | `0.001` | Domain V target-site mutation conferring linezolid/tedizolid resistance; measurable fitness cost. |



### Structural Mutations
| Mechanism | Reversion Rate (per day) | Clinical Notes |
| :--- | :--- | :--- |
| ***gyrA* (Primary)** | `0.0001` | Single-step topoisomerase mutation; essentially stable with negligible fitness penalty. |
| ***parC* (Secondary)** | `0.0002` | Secondary topoisomerase IV mutations; compounding structural cost. |
| **Folate Pathway** | `0.0001` | Low cost; largely integron-associated (e.g., *sul* or *dfrA* elements). |
| **Nitroreductase** | `0.0003` | Loss-of-function mutations affecting nitrofurantoin activation; moderate cost. |
| ***mprF*** | `0.001` | Membrane lipid modification (daptomycin resistance); structural cell wall alterations bear a distinctive fitness cost. |
| ***rpoB*** | `0.002` | High fitness cost due to structurally significant alterations in RNA polymerase (rifampicin resistance). |



### Target Protection & Target Modification
| Mechanism | Reversion Rate (per day) | Clinical Notes |
| :--- | :--- | :--- |
| ***mcr-1*** | `0.0015` | Plasmid-mediated phosphoethanolamine transferase (colistin resistance); substantial lipid A modification burden. |
| **Polymyxin regulatory** | `0.0015` | *mgrB/pmrAB/phoPQ/lpx* mutations; chromosomal cell-envelope modification imposes fitness cost similar to MCR-1 plasmid burden. |
| **Tet(M)** | `0.0005` | Ribosomal protection protein; moderate cost to maintain on transposons (e.g., Tn*916*). |
| **Qnr** | `0.0001` | Plasmid-mediated quinolone resistance protein; relatively stable. |
| **FusB** | `0.0005` | Target protection mechanism for fusidic acid resistance. |



### Porin Loss & Efflux Pumps
| Mechanism | Reversion Rate (per day) | Clinical Notes |
| :--- | :--- | :--- |
| **OprD Loss** | `0.0005` | Loss of outer membrane channel (carbapenem resistance); hinders nutrient acquisition. |
| **OmpK35 / OmpK36 Loss** | `0.0005` | Analogous mechanism in Enterobacterales. |
| **AcrAB-TolC** | `0.0005` | Overexpression of major RND-family efflux pump complex. |
| **MexXY-OprM** | `0.0005` | Endogenous efflux system upregulation (common in *Pseudomonas aeruginosa*). |
| **Global / Generic Efflux** | `0.0005` | Broad, non-specific transport energy costs. |

#### 7.4.1 Community-setting accelerated reversion for hospital-adapted organisms

The baseline reversion rates above are model-wide effective values, used unchanged for hospitalised people. Outside hospital they are multiplied by a community reversion multiplier. Its global value is 0.1, so most bacteria lose an unselected mechanism at one tenth of the base rate while the person is in the community. For three predominantly nosocomial organisms the bacterium-specific value is above 1, giving faster effective turnover outside hospital to represent loss of hospital-adapted resistant populations when acute-care selection and transmission are absent. This parameter should not be read as asserting literal genetic reversion of each mechanism. Three considerations motivate the approximation:

1. **Fitness cost without compensatory selection.** The high-level resistance cassettes that define MDR nosocomial clones — carbapenemases (OXA-type, KPC, NDM), VanA/VanB glycopeptide resistance operons, and acquired efflux overexpression — impose a significant metabolic burden. In the hospital, that cost is offset by continuous antibiotic pressure and clonal amplification under selection.  In community carriers who are no longer receiving antibiotics, susceptible wild-type competitors may displace the resistant clone, although clearance timing varies substantially by organism, host, and re-exposure risk. The model therefore treats this as an effective reversion term rather than a literal decolonisation half-life (Andersson DI & Hughes D, 2010; San Millán A & MacLean RC, 2017; Arcilla MS et al., 2017).

2. **Absence of the hospital ecological niche.** MDR hospital-adapted clones (e.g., OXA-23/40/58 *A. baumannii* international clones, VRE *E. faecium* clonal complex 17, MDR *Stenotrophomonas* lineages) are ecologically distinct from their community congeners. They are disproportionately maintained by healthcare exposure, devices, high antibiotic pressure, and repeated admissions rather than by stable community transmission for most people. Community-dwelling individuals who are not recent hospital discharges are therefore less likely to provide the conditions that maintain these clones (Magill SS et al., 2018; Bassetti M et al., 2018; Brooke JS, 2012; Werner G et al., 2008).

3. **Consequence for resistance pool dynamics.** If the same effective turnover is applied in hospital and community settings, discharged patients can repeatedly seed resistant majority/carriage profiles into the community cache and reduce the intended hospital-community contrast. The multiplier represents that change of setting. Its value is an assumption about turnover and does not measure the rate of genetic reversion.

To address this, the model assigns a per-bacterium `{bacterium}_community_mechanism_reversion_multiplier`, falling back to the global `community_mechanism_reversion_multiplier` (0.1) for bacteria without their own value. It multiplies the reversion probability for **every mechanism** of that bacterium when the individual is not currently hospitalised and no active drug selects for that mechanism. On the active-infection side a successful event removes the mechanism from `mechanism_majority` but leaves minority persistence in `mechanism_any`; in carriage it removes the mechanism from `mechanism_microbiome`. The parameter therefore represents effective setting-specific loss from transmissible/dominant or carriage states, not necessarily loss of every resistant cell or literal reversal of the underlying determinant.

The following organisms are assigned community multipliers above 1:

| Organism | Community multiplier | Effect relative to the same mechanism's base/hospital rate | Rationale |
|---|---:|---:|---|
| *Acinetobacter baumannii* | 3.0 | 3× faster | Strongly healthcare-associated MDR ecology; the multiplier gives faster effective community turnover of predominantly healthcare-associated resistance-mechanism profiles |
| *Stenotrophomonas maltophilia* | 3.0 | 3× faster | Predominantly healthcare/device-associated infection ecology; the multiplier limits persistent community seeding by hospital-adapted profiles |
| *Enterococcus faecium* | 1.5 | 1.5× faster | VRE is strongly hospital/LTCF concentrated; the multiplier maintains a hospital-community contrast for hospital-adapted lineages |

Relative to the ordinary 0.1 community multiplier these values are 30 and 15 times larger; relative to the same mechanism's hospital/base rate they are three and 1.5 times larger. For example, KPC (base rate 0.001/day) reverts at 0.003/day in community *A. baumannii* when no selecting drug is present, against 0.0001/day for the same mechanism in a bacterium that uses the global multiplier. The values apply to all mechanisms for the listed bacterium, not only carbapenemases or VanA/VanB. They should therefore be interpreted as model approximations for loss of hospital-adapted resistant populations from community-transmissible states, not as direct estimates of genetic determinant loss.

A bacterium-specific multiplier can also be set **below the global value** to slow effective community turnover further for organisms whose resistant lineages remain stable after the original drug pressure falls. *N. gonorrhoeae* fluoroquinolone resistance is the configured example: surveillance data from multiple countries show no meaningful rebound in ciprofloxacin susceptibility after fluoroquinolones were withdrawn from gonorrhoea treatment guidelines in 2007 (Unemo M & Shafer WM, 2014; Unemo M et al., 2021; World Health Organization STI fact sheet, 2025). The responsible *gyrA*/*parC* mutations and associated resistant lineages can persist with comparatively low effective cost. The current multiplier is 0.01 (100× slower than the unmodified mechanism rate, and 10× slower than the global community multiplier). As with the other bacterium-specific values, this bacterium-level multiplier applies to every eligible mechanism, although gyrA is the illustrative calibration target.

| Organism | Multiplier | Effective gyrA reversion | Rationale |
|---|---|---|---|
| *N. gonorrhoeae* | 0.01 | ~0.000001/day for primary gyrA (nominal half-life ~1,900 years when other multipliers are 1) | Strong effective persistence of gonococcal FQ-resistant lineages; surveillance shows no susceptibility rebound after FQ withdrawal |


### 7.5 Resistance floors

At finite simulated population sizes, uncommon infections and mechanisms can be represented by very few active infection-days and retained profiles. The model previously offered an optional **universal acquisition reseeding guard** (the `resistance_floor_*` parameter family) that reseeded mechanisms from the retained profile cache with a per-drug probability. That guard has been **removed** — it is not merely disabled: its routes were unreachable under every supported configuration, and the `resistance_floor_feature_enabled`, `resistance_floor_all_bacteria_enabled`, and `resistance_floor_default_level` parameters no longer exist. Mechanism persistence is maintained exclusively by the explicit pathways: emergence, carriage, HGT, profile transmission, the bounded local mechanism-persistence archive, the environmental/exogenous floors of Section 7.7, and the dynamic ratchet floor of Section 7.8.

**Details for specific example bacteria**

Stenotrophomonas maltophilia. Intrinsic non-susceptibility to carbapenems, unprotected penicillins, 1st/2nd-generation cephalosporins, macrolides, and most aminoglycosides is encoded directly as near-zero potency values (`potency_when_no_r` ≤ 0.05). Acquired resistance to TMP-SMX, fluoroquinolones, and tetracyclines is generated and maintained through the standard emergence, carriage, HGT, profile-transmission, ratchet, and explicit exogenous pathways where applicable.

**Helicobacter pylori.** The value 0.80 for `helicobacter_pylori_treatment_failure_no_second_line_probability` applies at an eligible failure decision. A successful draw stops the current drugs and bypasses immediate replacement. The model does not encode a fixed sequence of named triple and quadruple regimens, a permanent refusal of treatment, or an automatic transition to chronic infection. An episode can still clear through the ordinary rules (§4.4) and later treatment can be considered. The organism has no separate carriage record.

Enterococcus faecium. VRE clonal lineages (CC17) are globally disseminated hospital-adapted strains. Glycopeptide resistance is maintained through the standard selection, carriage, HGT, profile-transmission, and other explicit persistence pathways.


### 7.6 Mechanism-derived cross-drug effects

The mechanism-to-drug map described in Section 7.1 is the sole source of cross-drug resistance effects. Whenever `mechanism_any` or `mechanism_microbiome` changes through acquisition, inheritance, transfer, de novo emergence, or carriage-side reversion, the model updates `any_r` and/or `microbiome_r` for every drug to which the changed mechanism profile is applicable. Infection-side promotion and fitness-cost reversion change only `mechanism_majority`; they affect predominant-profile surveillance, inheritance and donor strength without changing `mechanism_any`, so they do not change `any_r`. Multiple applicable mechanisms combine on the susceptible fraction, with mechanism- and drug-class-specific enhancement values determining the resulting resistance magnitude.

The model does not subsequently equalise resistance within broad or manually configured drug groups. This preserves clinically important distinctions within a class. Examples include VanB affecting vancomycin but not teicoplanin or dalbavancin; a primary GyrA mutation affecting ciprofloxacin and ofloxacin without automatically conferring the secondary-mutation phenotype for levofloxacin or moxifloxacin; TetA/B/C efflux affecting tetracycline and doxycycline but not automatically minocycline; and ESBL effects differing between third- and fourth-generation cephalosporins. Class-wide effects remain possible where they are explicitly encoded for the responsible mechanism.

Drug-level resistance therefore always has a recorded mechanism basis. Potency still controls baseline therapeutic activity, while the filtered applicability map controls whether an acquired mechanism can modify resistance for a bacterium-drug pair.



---

### 7.7 Environmental and Exogenous Mechanism Floors

The model includes a dedicated family of **environmental / exogenous mechanism floors** that apply only to the non-human fraction of community acquisition. These remain active and are distinct from the universal acquisition reseeding guard whose removal is recorded in Section 7.5.

**What they represent.** The environmental floors are used when resistance can be maintained outside the local human circulating pool. In the classic case, this means agricultural, food-chain, wastewater, or other exogenous reservoirs that keep resistance present even when direct human treatment of that bacterium is weak. In the current configuration they also cover a small number of explicitly modelled non-agricultural exogenous pathways, most notably the rifampicin `rpoB` floors discussed below.

**Where they act.** Each community active-infection acquisition is split by `community_human_reservoir_profile_probability` into a human-circulating fraction and an exogenous fraction. If the infection is drawn from the exogenous fraction, the model rolls each mechanism independently against the configured floor probability for that bacteria-mechanism pair. In the current implementation this environmental/ratchet floor loop is applied at active-infection acquisition; carriage acquisition uses its own profile-cache gate and does not directly run this exogenous floor loop.

Despite the parameter name, a configured value is therefore a Bernoulli mechanism-assignment probability on an exogenous active-infection acquisition, not a guaranteed lower bound on prevalence in infections, carriage, or the population. The resulting prevalence also depends on how often acquisition follows the exogenous path, the competing human-cache pathway, subsequent transmission and selection, and mechanism loss.

**How they are configured.** These floors use the keys:

```
bacteria_{slug}_mechanism_{mechanism_key}_environmental_floor
bacteria_{slug}_mechanism_{mechanism_key}_environmental_floor_before_{YYYY}
```

Era-specific `_before_{YYYY}` overrides allow the exogenous reservoir to change through time. The former `_coselection_floor` and `_coselection_floor_before_{YYYY}` parser suffixes for potential cross-organism gut co-selection have been retired; no such keys or parser syntax remain.

**Which organisms currently use them.** The live configuration now contains explicit environmental-floor entries for:

1. Agricultural or food-chain dominated organisms: *Escherichia coli*, *Campylobacter jejuni*, and invasive non-typhoidal *Salmonella* spp.
2. Globally circulating MDR-plasmid support in *Shigella* spp., where the exogenous fraction helps preserve historically established resistant clone backbones.
3. A broader `rpoB` block representing rifampicin-associated bystander or exogenous maintenance pathways for a wider set of organisms, including several Enterobacterales and selected respiratory or enteric pathogens.

So while the original motivation was agricultural resistance ecology, the live implementation is broader: it now represents any explicitly parameterised exogenous pathway that should continue to reseed resistance even when the local human profile cache alone would be insufficient.

---

### 7.8 Dynamic ratchet floor

**Motivation.** Even with long retention of previously observed profiles, a finite stored profile library can under-represent historically established resistance after current selection pressure falls. The ratchet preserves a coarse memory of high previously sampled cache prevalence and uses that memory to support later exogenous acquisition of mechanisms with sufficiently low configured reversion rates.

**Design principle.** The dynamic ratchet uses *the simulation's own sampled history*. Within each region, it records the highest annually sampled community prevalence of each mechanism in the retained profile cache, rounds that peak down to a 10-percentage-point step, and uses the result as a mechanism-assignment probability on subsequent exogenous acquisitions in the same region. It does not prevent active-infection, carriage, or population prevalence from falling below the recorded percentage. The biological motivation is that low-effective-cost mechanisms can remain available for reseeding through persistent lineages, co-selection, HGT, and reservoirs after use of the originally selecting drug declines. Integron-borne *sul1* and gonococcal *gyrA* mutations are motivating examples, but the implemented ratchet is a deliberately simplified population-level approximation of those processes.

**Implementation.** Once per simulated year, after that day's profile-cache update, the model computes the marginal cache prevalence of each (bacteria, mechanism) pair separately in every region's retained community-profile stratum. Hospital profiles are excluded because the ratchet acts only on exogenous community acquisitions. A region × bacterium stratum must hold at least 100 retained community profiles before that annual observation can increase its permanent peak. Evidence from different regions is never pooled to meet this threshold, and below it the existing peak is left unchanged. Every retained entry in a qualifying regional stratum contributes equally to this statistic. The `peak_mechanism_prevalence[region][bacteria][mechanism]` table is updated upward-only from qualifying annual snapshots: once a regional sampled peak has been recorded, it is not allowed to fall. Exogenous acquisition reads only the peak of the region where the acquisition occurs, so another region's history never contributes. Genuinely global importation must be represented by an explicit static exogenous probability (Section 7.7), not inferred from another region's history. In the v3 code the table is `ProfileReservoirExchange::peak_mechanism_prevalence`, updated by `update_peak_marginal_prevalences` (`src/engine_v3/profile_reservoir.rs`). This matches the V1 comparison at `775ab76`.

In the exogenous acquisition path (`!from_human_reservoir`), the effective floor for each mechanism is:

$$\text{effective\_floor} = \max(\text{static\_floor}, \text{ratchet\_floor})$$

where:

$$\text{ratchet\_floor} = \begin{cases} 0 & \text{if reversion\_rate} > 0.001 \text{ /day and mechanism is not RpoB} \\ \lfloor \text{peak\_prev} / 0.10 \rfloor \times 0.10 & \text{otherwise} \end{cases}$$

capped at 0.50. Here `ratchet_floor` is a probability in the exogenous assignment loop. For example, a recorded regional peak of 12% yields a 10% assignment probability and a peak of 23% yields a 20% probability in that region. The per-region 100-profile evidence threshold prevents a handful of retained profiles from establishing permanent memory. Annual sampling and 10-point steps further reduce sensitivity to small fluctuations, but they do not eliminate sampling noise; because the peak is upward-only, a qualifying sampled threshold crossing has a lasting effect.

**Eligibility gate — base reversion rate ≤ 0.001/day, plus RpoB.** The ratchet applies to mechanisms whose configured base reversion rate is at most 0.001/day. `MutationRpoB` is retained as an explicit historical-persistence exception at 0.002/day. This is an acquisition-path eligibility rule; it deliberately uses the mechanism's base rate rather than the bacterium- and run-specific effective rate used by the separate reversion pathway. Seven active mechanisms above the threshold are excluded: NDM/VIM, MCR-1, polymyxin regulatory mutation, LiaFSR/Cls, ErmB, VanA, and VanB.

| Mechanism | Reversion rate | Ratchet-eligible y/n |
|-----------|---------------|-----------------------------------|
| GyrA primary (*gyrA*) | 0.0001/day | ✓ |
| GyrA+ParC secondary | 0.0002/day | ✓ |
| Qnr | 0.0001/day | ✓ |
| AcrAB-TolC | 0.0005/day | ✓ |
| Global efflux | 0.0005/day | ✓ |
| CAT | 0.0005/day | ✓ |
| 16S rRMT | 0.0005/day | ✓ |
| TetM/TetO | 0.0005/day | ✓ |
| TetA/B/C efflux | ~0.0001/day | ✓ |
| Folate pathway (sul/dfrA) | 0.0001/day | ✓ |
| AAC/APH | ~0.0001/day | ✓ |
| MphA | ~0.0001/day | ✓ |
| NDM/VIM | 0.0015/day | no |
| MCR-1 | 0.0015/day | no |
| Polymyxin regulatory | 0.0015/day | no |
| LiaFSR/Cls | 0.0015/day | no |
| ErmB | 0.002/day | no |
| VanA/VanB | 0.002/day | no |
| RpoB | 0.002/day | yes — explicit exception |

In conceptual terms, a static environmental floor is a configured exogenous reseeding probability, whereas the ratchet is a history-derived exogenous reseeding probability based on prior cache prevalence.

**Relationship to static floors.** Era-specific static environmental probabilities can provide exogenous seeding during configured historical periods, including periods when the finite profile cache might otherwise build a resistant reservoir slowly. The ratchet has no universal takeover date. At each eligible exogenous acquisition, the model uses the larger of the static and ratchet probabilities. For example, if a *Shigella* mechanism has a current static probability of 0.45 and a recorded cache peak that produces a ratchet probability of 0.40, the effective assignment probability remains 0.45. Neither value implies 45% or 40% total resistance prevalence.

**Diagnostic switch.** `run_pathway_ratchet_enabled` is 1.0 by default and preserves the ratchet behavior described above. Setting it to 0.0 disables only the dynamic ratchet contribution for component-ablation runs; static environmental floors remain active. The former universal acquisition guard no longer exists and has no configurable state.

**Reviewing resistance shortfalls.** When the model under-shoots an observed resistance prevalence, the preferred response is *not* to keep inflating mechanism emergence rates above biologically plausible values. For stewardship-policy purposes, the model instead treats most persistent shortfalls as belonging to one of four interpretable categories:

1. **Ratchet reseeding:** use when a mechanism plausibly built up historically under human selection, meets the configured reversion-rate gate, and should retain an acquisition-side historical memory after selection falls.
2. **Environmental / exogenous floor:** use when resistance is continually re-seeded from outside the local human transmission pool, for example through agriculture, food-chain exposure, wastewater, travel-associated importation, or other exogenous reservoirs.
3. **Additional off-model drug exposure:** use when the real selecting drug pressure exists but is not explicitly represented in the treatment pathways already simulated. A canonical example is rifampicin exposure arising from drug-sensitive tuberculosis treatment or other non-modelled indications, which can impose bystander selection on carriage organisms even if those organisms are not themselves the treatment target in the simulation.
4. **Co-selection / linked-package enrichment:** use when the missing feature is not the amount of resistance generated, but the fact that mechanisms tend to arrive together on lineages, integrons, cassettes, or plasmids. The *S. aureus* acquisition-side package completion logic that formerly served as this template has been removed as a synthetic shortcut; correlated packages are currently represented only through the sampled genotype profile itself, HGT, floors, and de novo selection. (The removed step sat on the **acquisition** side of the model, after a profile had been drawn from the human circulating reservoir and after `mecA` had been observed in that sampled profile — a placement that separated (1) a mechanism first emerging within a host under selection pressure from (2) acquiring a strain belonging to a wider successful MRSA lineage. Any future reintroduction of correlation structure should preserve that separation.)

**Which lever to prefer.** The intended order of thought is: first ask whether the mechanism needs a history-derived exogenous reseeding probability (ratchet); if not, ask whether it is repeatedly imported from outside the modelled human pool (static environmental probability); if not, ask whether the model is missing a real source of selection pressure (additional off-model drug use); and only then ask whether the main problem is missing correlation structure between mechanisms (co-selection or lineage/package completion). This keeps the model aligned with its purpose as a policy model rather than pushing it towards unnecessary (and costly) molecular detail.

**Implication for future calibration work.** As a working rule, mechanism emergence rates above 1.0 should be treated as a signal to review whether one or more of these four levers is the more appropriate explanation for the observed prevalence. High emergence can still be used where justified, but it should not be the default catch-all for persistence, reseeding, missing selection pressure, or linked resistance ecology.

---

## 8. Microbiome and Carriage

Since the commensal microbiome is the principal reservoir in which resistance is stored, selected by bystander antibiotic exposure, and exchanged between species (Werner G et al., 2008; van Schaik W, 2015; McInnes RS et al., 2020), the model tracks microbiome carriage as a distinct compartment from active infection. A patient treated with ciprofloxacin weeks earlier may still carry fluoroquinolone-resistant *E. coli* in the gut; if that strain subsequently causes a UTI, empiric therapy may fail.

As throughout the model, the microbiome layer is intentionally simplified. We represent the main ecological reservoirs and the policy-relevant consequences of bystander selection, endogenous infection, and within-host persistence, but not the full organism-by-organism spatial ecology that would be required for a dedicated colonisation model.


### 8.1 Carriage compartments

The ecological labels below group organisms for the model. A label in the catalogue does not by itself establish that the organism has a separate carriage record. V3 excludes *H. pylori* from that record, even though its anatomical label is gut.

| Compartment | Example bacteria | Clinical relevance |
|-------------|-----------------|-------------------|
| Gut | *E. coli*, *K. pneumoniae*, *Enterococcus spp.*, *Shigella*, *Salmonella*, *C. difficile* | Largest reservoir; disrupted by broad-spectrum antibiotics |
| Respiratory | *S. pneumoniae*, *H. influenzae*, *P. aeruginosa*, *A. baumannii*, *M. catarrhalis* | Carriage often precedes pneumonia |
| Respiratory (latent proxy) | MDR *M. tuberculosis* | Uses the general respiratory carriage compartment as a compressed latent-reservoir proxy; the current model does not include a separate LTBI reactivation hazard or detailed tuberculosis natural-history model |
| Skin/Soft tissue | *S. aureus*, *S. epidermidis* | Nasal/skin MRSA carriage drives surgical wound infections |
| Genitourinary | *N. gonorrhoeae*, *C. trachomatis*, *M. genitalium*, *T. pallidum*, *S. agalactiae* | Carriage is a simplified representation of asymptomatic presence. The model has no direct contact network. |



These compartment assignments are simplified ecological defaults rather than a full atlas of colonisation niches. They mainly provide the model with the right qualitative reservoirs for bystander selection, endogenous infection, and HGT opportunity.


### 8.2 Resistance in the microbiome

Carriage stores a separate profile for each occupied person–organism pair. Its derived drug values are called `microbiome_r` here. Clearing the record removes its contribution without clearing the person's infection profile. The full infection set, majority subset and carriage profile can differ (§3.4).

SCOUT-CAP provides an example of a different measure of resistance. Among children with pneumonia who had responded to initial therapy, the shorter-course group had fewer resistance genes per prokaryotic cell in the subset with oropharyngeal samples ([Williams DJ et al., 2022](https://doi.org/10.1001/jamapediatrics.2021.5547)). This community-wide measure can change when the mix of species changes. It cannot be read directly as the probability that a particular carried species is resistant.

Ordinary carriage updates pause during a positive infection episode of the same organism, including a fading episode (§4.4). The following table distinguishes the ordinary updates from exchange between existing records.

| Process | Parameter | Value | Effect |
|---------|-----------|-------|---------------|
| Resistance seeding on acquisition | `run_pathway_microbiome_acquisition_multiplier` | 1.0 (neutral) | When a person acquires a new carriage episode, the colonising strain inherits the circulating resistance profile (sampled from the stored profile library, just as for infection acquisition — see Section 3.4), gated by this neutral run-level control times `counterfactual_resistance_multiplier`, with the per-bacterium community dilution factor applied to non-hospital acquisitions. The former `microbiome_resistance_multiplier_on_acquisition` (0.50) colonisation-bottleneck discount has been removed; the colonisation-efficiency evidence cited in earlier revisions (Arcilla MS et al., 2017; Buelow E et al., 2017) is now carried only by the configured dilution factors. |
| Established colonies harder to clear | `carriage_duration_log_odds_coefficient` | −0.01/day (caps at −2.0) | The longer a resistant strain has been carried, the harder it is to eradicate — mature colonies are ~7× harder to clear than newly acquired ones |
| Mechanism-level reversion | `run_pathway_reversion_rate_multiplier` | 1.0 | Per-mechanism reversion operates in the microbiome compartment using the same rates, pathway multiplier, and potency-filtered applicability predicate as in the infection compartment (Section 7.4). Each mechanism can only revert when no positive-level active drug is clinically applicable to that bacterium-mechanism pair; selection for another mechanism does not block reversion. |
| De-novo emergence under treatment | (baseline table only) | — | When at least one positive-level active drug applies to an absent carriage mechanism, that mechanism receives one daily emergence attempt via the microbiome pathway (Section 7.3), scaled only by the counterfactual branch multiplier. Concurrent applicable drugs do not add attempts. Emergence writes directly to `mechanism_microbiome`; transfer into infection occurs through the separate bridge pathways below. The former `run_pathway_microbiome_de_novo_multiplier` and `microbiome_de_novo_multiplier` controls have been removed. |
| Carrier contribution to a candidate | `carrier_resistance_inheritance_probability` | 0.50 | One whole-profile gate precedes the individual inheritance draws (§3.3). This happens before prevention and acceptance. |
| Infection and carriage exchange | `microbiome_resistance_transfer_probability_per_day` | 0.0001 | The existing episode and carriage record can exchange information when their sets differ. This includes retained positive episodes. A newly accepted infection first reaches this step on a later day. |
| HGT into the microbiome | (see Section 9) | — | When a horizontal gene transfer event fires, the mechanism is written only to recipient compartments where that bacterium is present: `mechanism_microbiome` for carriage and `mechanism_any` for active infection |



## 9. Horizontal Gene Transfer (HGT)

Horizontal gene transfer (HGT) — the interspecies sharing of resistance determinants, as seen when the same ESBL plasmids appear across *E. coli*, *Klebsiella*, and *Proteus*  — is a major driver of resistance spread and is modelled explicitly.

The HGT layer is necessarily schematic. We preserve the major ecological compatibilities and the main amplifiers of transfer risk, but we do not attempt plasmid-by-plasmid reconstruction, incompatibility typing, or ward-level contact-network modelling. At the scale of the present model, that additional detail would be difficult to support empirically and would add substantial runtime and calibration burden without clearly improving the policy comparisons of interest.


### 9.1 Transfer compatibility

Not all bacteria can exchange genes equally. Transfer compatibility is not represented as a single species-to-species lookup table. Instead, each bacterium group is assigned to a **plasmid pool**, and the baseline pairwise HGT hazard is generated from that pool structure before the Section 9.2 multipliers are applied.

The pool mapping is:

- **GramPositive pool**: Staphylococci and Streptococci — both gram-positive groups share this pool; cross-group (Staph↔Strep) HGT operates at the lower cross-group rate (10× below within-group), and `TargetSitePbp2aMecA`/`EnzymeBlaZ` are restricted to Staphylococci so mecA cannot transfer into Streptococci regardless of HGT rate
- **EntericGramNegative pool**: Enterobacterales, non-fermenters, and enteric pathogens
- **RespiratoryGramNegative pool**: fastidious respiratory/genitourinary organisms
- **Anaerobe pool**: anaerobes
- **No-transfer structural exclusion**: spirochetes, helicobacters, and mycobacteria are assigned to `None` and therefore have baseline HGT probability `0.0`. This reflects well-established biological constraints: *Treponema pallidum* and other spirochetes lack classical conjugation machinery and have not been shown to exchange resistance plasmids under clinical conditions; *Helicobacter* and *Campylobacter* acquire resistance primarily through chromosomal mutation rather than plasmid-borne transfer; and *Mycobacterium tuberculosis* has a cell wall that is largely impermeable to conjugative pili and lacks the surface-exposed mating-pair formation proteins required for classical plasmid transfer (Carattoli A, 2009; Borger AL et al., 2023). Excluding these lineages from the HGT pool does not mean they never acquire new resistance — their emergence rates (Section 7.3) handle de novo mutation — but they do not participate in the plasmid-sharing network that connects Gram-negatives and Gram-positives in the model

The baseline compatibility assignments are:

| Donor-recipient relationship | Baseline pairwise HGT probability |
|-----------------------------|-----------------------------------|
| Same plasmid pool, same bacteria group | `1e-3` |
| Same plasmid pool, different bacteria group | `1e-4` |
| Enteric Gram-negative <-> respiratory Gram-negative | `3e-6` |
| Enteric Gram-negative <-> anaerobe | `3e-5` |
| Anaerobe <-> anaerobe | `1e-3` |
| All other cross-pool combinations | `0.0` |

Section 12 of [the configuration](../../inputs/amr-config.toml) lists the resolved values by donor and recipient. One explicit exclusion sets the *N. gonorrhoeae*–*N. meningitidis* pair to `0.0` in both directions. These values are effective within-model hazards and their purpose is to preserve the current ordering in the code: transfer is easiest within the same ecological/plasmid pool, much weaker across the small set of allowed cross-pool bridges, and structurally absent for excluded groups.


### 9.2 The HGT process

Each day, after the per-bacterium updates, the model evaluates potential gene transfer events among bacteria present in the same person, whether as active infection, asymptomatic carriage, or both. The model evaluates HGT separately for each resistance mechanism, allowing different plasmids or chromosomal determinants (for example KPC and *mcr-1*) to transfer independently rather than as a single all-or-nothing package. Donor eligibility is determined from the compartments in which the organism is actually present: `mechanism_any` supplies active-infection mechanisms and `mechanism_microbiome` supplies carriage mechanisms. Bacteria do not restrict donation only to the dominant active-infection strain; minority active-infection mechanisms and carriage mechanisms can also donate, but they receive the configured minority-donor multiplier because carriage has no separate majority-mechanism flag.

When an HGT event occurs, the transferred mechanism is recorded in each compartment where the recipient organism is present: `mechanism_any` for an active infection and `mechanism_microbiome` for asymptomatic carriage. If the recipient is present in both, both records are updated. A carriage-only transfer does not create phantom active-infection mechanism state. All HGT rates are scaled by the run-level `run_pathway_hgt_multiplier` (default 1.0) and by `counterfactual_resistance_multiplier`.

| Step | Parameter | Value | Clinical parallel |
|------|-----------|-------|-------------------|
| Run-level HGT scaling | `run_pathway_hgt_multiplier` | 1.0 | Scales all HGT rates up or down uniformly |
| Base pairwise transfer rate | `hgt_prob_{donor}_to_{recipient}` matrix (defaults from Section 9.1) | `0.0` to `1e-3` | Baseline compatibility hazard determined by plasmid-pool ecology and donor-recipient pairing before context multipliers are applied |
| Amplification during antibiotic therapy | hgt_antibiotic_pressure_multiplier | 1.50 (×1.5) | Antibiotic use leads to activation of mobile genetic elements and increased conjugation rates by 50% (Beaber JW et al., 2004) — one of the reasons antibiotic use drives resistance even beyond the target pathogen |
| Hospitalization boost | hgt_hospital_multiplier | 4.0 (×4.0) | Captures increased transmission risks in clinical environments where close physical proximity and shared infrastructure elevate exchange. |
| Co-infection baseline | hgt_coinfection_multiplier | 1.25 (×1.25) | Active multi-pathogen infections slightly increase the probability of genetic collision. |
| Microbiome-only penalty | hgt_microbiome_only_penalty | 0.65 (×0.65) | Asymptomatic carriage interactions are less frequent than active infection environments. |
| Gut compartment boost | hgt_gut_compartment_multiplier | 2.0 (×2.0) | The gut has higher bacterial density and provides more conjugation opportunities compared to skin or respiratory tracts. |
| Minority donor penalty | hgt_minority_donor_multiplier | 0.20 (×0.20) | If an active-infection donor carries the mechanism outside its dominant strain, or if the mechanism is supplied only by carriage where no majority flag exists, its probability of successful conjugation is penalized by 80%. |

`microbiome_resistance_transfer_probability_per_day` is a separate parameter used for within-host infection↔microbiome mechanism exchange (Section 8.2), not for inter-species HGT.

The absolute HGT probabilities are intentionally low and should be interpreted as effective daily hazards at the model scale. Their main purpose is to preserve plausible relative ordering between low-contact community settings, antibiotic-stressed microbiomes, and high-contact hospital environments.

## 10. Mortality

The model assigns each death to one of four mutually exclusive person-level causes: background (non-infection) causes, **bacterial infection induced sepsis**, **non-sepsis (bacterial) infection death** (direct tissue damage, toxin production, or chronic complications that do not involve the sepsis cascade), or drug toxicity. The two infection-death pathways reflect the fact that different pathogens kill through different mechanisms (Rudd KE et al., 2020).

The cause totals and region-by-cause outputs are daily distinct-person flows: a person receives at most one cause because the death checks are ordered and later checks do not re-count someone already marked dead. Contextual organism and syndrome planes answer a different attribution question. One qualifying death can be attributed to more than one active infection record, so those organism- or syndrome-specific cells must not be summed as if they were mutually exclusive people. Rolling `*_past_year` mortality fields sum the current retained row and at most 364 earlier retained rows; they are not lifetime cumulative totals. The exact field-specific unit and observation point remain authoritative in the Full-output reporting reference.

### 10.1 Background mortality

Every individual faces a baseline daily death risk shaped by age, sex, region, immune status, and the simulated calendar year. The probability is computed via a logistic model whose total log-odds sum the following components:

| Factor | Parameter | Default value | Effect |
|--------|-----------|--------------|-------|
| Baseline intercept | `background_mortality_baseline_log_odds` | -14.3 | Global anchor for the daily risk |
| Historical improvement | `mortality_baseline_1930_multiplier` / `mortality_baseline_2035_multiplier` / `mortality_improvement_half_life_years` | ×3 / ×1 / 35 yrs | Normalized exponential decline from a 3× higher 1930 rate to the configured 2035 reference rate exactly; half-life controls how front-loaded that improvement is |
| Linear age effect | `log_odds_mortality_per_year_of_age` | 0.055 | Each year of age adds a constant increment to log-odds (≈ ×1.06/year on the odds scale) |
| Elderly frailty acceleration | `log_odds_mortality_per_year_of_age_squared` | 0.008 | Quadratic term applied **only above age 80** — steepens mortality in the very elderly without making age-90 mortality implausibly extreme |
| Region | `log_odds_mortality_region_{name}` | N. America 0; S. America +0.3; Africa +0.65; Asia +0.15; Europe −0.1; Oceania +0.1 | Reflects broad differences in background mortality environment, healthcare access, and non-communicable disease burden |
| Sex | `log_odds_mortality_sex_male` / `_female` | +0.095 / −0.105 | Male ≈ ×1.1, female ≈ ×0.9 all-cause mortality differential |
| Immunosuppression | `log_odds_mortality_immunosuppressed` | +0.916 | ≈ ×2.5 higher risk when `immunodeficiency_type` is set |
| Hospital status | `log_odds_mortality_hospitalized` | +0.262 | ≈ ×1.3 higher risk while in hospital (captures inpatient case-mix and residual non-infectious acuity rather than HCAI, which is modelled separately) |

An additive change of one unit in log-odds multiplies the odds by the base of the natural logarithm. The ratio of probabilities depends on the starting probability. For example, doubling odds takes a probability of 0.5 to about 0.667.

They should be read as effective demographic mortality-shape terms rather than direct life-table fits for any single country or year. Their role is to preserve the globally familiar pattern of sharply rising all-cause mortality with age and frailty while allowing the simulation's infection-specific pathways to add the AMR-relevant excess risk on top.

In the current implementation, the sex term is a lifelong multiplicative shift rather than an age-specific late-life modifier. That is a simplification: real male-female mortality gaps vary by age, cause, and setting.

Background mortality is treated as a competing risk alongside infection-specific death pathways rather than being added on top of them. Each day, the model checks for death in the following order: sepsis, drug toxicity, non-sepsis infection death, then background mortality. This means acute infectious deaths displace some deaths that would otherwise have been labelled as background mortality, ensuring each person receives at most one cause of death per time step.


### 10.2 Sepsis mortality

The [mortality calculation](../../src/engine_v3/mortality.rs) makes **one sepsis death decision per person per day** for a person with at least one active septic infection. It first sums the terms below on the log-odds scale, then applies the logistic transform.

| Term | Current contribution |
|---|---|
| Intercept | −6.2 |
| Age | Under 1 year +1.1, 1 to under 18 −0.7, 18 to under 65 zero, 65 and over +0.9 |
| Residence | Natural logarithm of the regional mortality multiplier. North America and Europe 0.7, Oceania 0.8, Asia and South America 1.0, Africa 1.1, technical Home 1.0. |
| Immunodeficiency | +1.5 if present |
| Infection level | +0.35 times the highest level among active septic infections |
| Sepsis duration | For the longest current duration `d`, add `0.8 × (1 − d/3)` on days 0–3 and `0.04 × (d − 3)` thereafter. |
| No current care signal | +1.4 if the person is outside hospital, has no current antibiotic and has no identified active infection |
| Organism | Largest current organism-specific adjustment among active septic infections (§10.2.1) |

The maxima for level, duration and organism adjustment are taken separately. They can come from different infections. The onset day counts as day zero. Onset uses care status before the day's treatment decisions. Mortality checks it again afterwards, so starting an antibiotic or entering hospital that day can change this term. A current antibiotic counts as a care signal regardless of its effectiveness against the organism.

**Receiving treatment and receiving active treatment.** In a retrospective cohort from 131 US hospitals, patients with bloodstream infection whose initial antibiotics did not cover the isolate on susceptibility testing had higher adjusted odds of in-hospital death ([Kadri SS et al., 2021](https://doi.org/10.1016/S1473-3099%2820%2930477-1)). Both groups received antibiotics, so the model's care signal alone cannot distinguish them. Drug activity can still affect mortality indirectly through the subsequent infection level (§4.2). The observational association does not estimate the +1.4 adjustment above.

Recovery is assessed separately for each surviving septic infection (§4.3). The calibration headline for infection deaths combines in-scope sepsis and non-sepsis deaths. Dividing that total by the sepsis onset count does not estimate sepsis case fatality.

#### Organism-specific sepsis onset values

The table below gives the intercepts for the **onset** rule in §4.3. They affect entry into the septic state. The separate mortality adjustments in §10.2.1 apply after entry. [Appendix B.3](#b3-bacteria-properties) reports the same onset values alongside the acquisition settings.

| Bacterium | Sepsis-onset baseline log-odds | Configuration status |
|-----------|-------------------------------:|----------------------|
| *Acinetobacter baumannii* | -1.2 | Explicit override |
| *Citrobacter* spp. | -4.8 | Explicit override |
| *Enterobacter* spp. | -1.3 | Explicit override |
| *Enterococcus faecalis* | -0.8 | Explicit override |
| *Enterococcus faecium* | -0.8 | Explicit override |
| *Escherichia coli* | -9.0 | Explicit override |
| *Klebsiella pneumoniae* | -5.5 | Explicit override |
| *Morganella* spp. | -5.9 | Explicit override |
| *Proteus* spp. | -5.0 | Explicit override |
| *Serratia* spp. | -1.5 | Explicit override |
| *Providencia stuartii* | -10.5 | Global fallback; no organism override |
| *Pseudomonas aeruginosa* | -1.3 | Explicit override |
| *Stenotrophomonas maltophilia* | -6.1 | Explicit override |
| *Staphylococcus aureus* | -7.4 | Explicit override |
| *Staphylococcus epidermidis* | -6.1 | Explicit override |
| *Streptococcus pneumoniae* | -8.0 | Explicit override |
| *Salmonella enterica* serovar Typhi | -5.5 | Explicit override |
| *Salmonella enterica* serovar Paratyphi A | -7.9 | Explicit override |
| Invasive non-typhoidal *Salmonella* spp. | -6.5 | Explicit override |
| *Shigella* spp. | -24.0 | Explicit override |
| *Neisseria gonorrhoeae* | -50.0 | Explicit override (effectively non-septic) |
| *Streptococcus pyogenes* | -4.5 | Explicit override |
| *Streptococcus agalactiae* | -2.1 | Explicit override |
| *Haemophilus influenzae* | -10.0 | Explicit override |
| *Chlamydia trachomatis* | -17.1 | Explicit override |
| *Mycoplasma genitalium* | -10.5 | Global fallback; no organism override |
| *Vibrio cholerae* | -5.0 | Explicit override |
| *Neisseria meningitidis* | -3.2 | Explicit override |
| *Listeria monocytogenes* | -5.4 | Explicit override |
| *Clostridioides difficile* | -8.6 | Explicit override |
| *Bacteroides fragilis* | -10.5 | Global fallback; no organism override |
| *Campylobacter jejuni* | -19.0 | Explicit override |
| *Enterobacter cloacae* | -2.2 | Explicit override |
| *Yersinia enterocolitica* | -7.6 | Explicit override |
| *Moraxella catarrhalis* | -12.5 | Explicit override |
| *Treponema pallidum* | -9.1 | Explicit override |
| *Bordetella pertussis* | -6.5 | Explicit override |
| *Helicobacter pylori* | -500.0 | Explicit effective non-sepsis sentinel; the sole-active-infection rule also forces onset probability to zero |
| MDR *Mycobacterium tuberculosis* | -37.0 | Explicit low-onset sentinel |
| *Mycoplasma pneumoniae* | -16.0 | Explicit override |
| *Legionella pneumophila* | -7.0 | Explicit override |
| *Burkholderia cepacia* complex | -10.5 | Global fallback; no organism override |

Section 08 of [the configuration](../../inputs/amr-config.toml) lists the organism-specific sepsis settings. Rows marked as using the global fallback inherit `sepsis_baseline_log_odds = -10.5` because no organism-specific override is configured. These settings are best-guess placeholders. They cannot be interpreted as direct empirical onset probabilities, portable organism virulence rankings or case-fatality estimates. The mechanism audit did not establish how each value was chosen or how well it represents observations.


### 10.2.1 Per-organism sepsis case-fatality adjustment

The onset baselines above do not enter the mortality equation. For death after sepsis is already present, the model supports a separate **additive per-organism log-odds adjustment to the daily death probability** (parameter name: `{organism}_sepsis_death_log_odds_override`). This term is added on top of the other factors in the sepsis death calculation — age, region, bacterial burden, medical-care status, and immunosuppression. Where multiple bacteria are simultaneously septic, the largest override across all septic organisms takes effect.

Seven organisms currently receive non-zero adjustments:

| Bacterium | Daily death log-odds adjustment | Daily death odds multiplier | Interpretation |
|-----------|-------------------------------:|----------------------------:|----------------|
| *N. meningitidis* | +1.0 | ≈×2.72 | Additional modelled severity of meningococcal sepsis, motivated by purpura fulminans and DIC (Tunkel AR et al., 2004; van de Beek D et al., 2012) |
| *A. baumannii* | +0.7 | ≈×2.01 | Additional modelled severity of healthcare-associated sepsis (Bassetti M et al., 2018) |
| *Enterobacter* spp. | +0.7 | ≈×2.01 | Configured organism-specific adjustment |
| *E. faecalis* | +0.7 | ≈×2.01 | Configured organism-specific adjustment |
| *E. faecium* | +0.7 | ≈×2.01 | Configured organism-specific adjustment |
| *S. agalactiae* | +0.7 | ≈×2.01 | Configured organism-specific adjustment |
| *P. aeruginosa* | +0.7 | ≈×2.01 | Configured organism-specific adjustment |

All other organisms, including *S. aureus*, default to 0.0 (no adjustment). These multipliers act on the conditional daily odds of death, not directly on daily death probability or on the case-fatality proportion over an entire sepsis episode.


### 10.3 Non-sepsis infection death

This pathway approximates deaths associated with non-septic infections. Some organism-specific terms represent effects of tissue damage, fluid loss or chronic sequelae. The model applies the risk during an eligible active episode. It does not explicitly simulate, for example, latency to gastric cancer after an earlier *H. pylori* infection (Plummer M et al., 2015).

An infection contributes only when it is non-septic and its level is **strictly above** `infection_non_sepsis_minimum_bacteria_level` (0.5). For each eligible infection the model calculates a probability with the logistic transform. It combines these probabilities into a single person-level probability by subtracting the product of their survival probabilities from one. This cause is checked only if earlier mortality checks have not assigned a death.

$$p_b = \frac{1}{1 + \exp(-L_b)}, \qquad P(\text{non-sepsis infection death}) = 1 - \prod_b (1-p_b)$$

The product includes only eligible infections. With none, the probability is zero. The log-odds $L_b$ for each contributing infection use the following inputs.

| Component | Default | What it captures |
|-----------|---------|-----------------|
| Base (`infection_non_sepsis_base_log_odds`) | −9.0 | Global intercept — very low daily risk |
| Per-bacterium adjustment | 0.0 (default) | How lethal this organism is via non-sepsis mechanisms |
| Per-syndrome adjustment | 0.0 (default) | How dangerous this body site is |
| Bacterial level × coefficient | level × 0.0 | No continuous burden effect is active; the minimum-level eligibility threshold still applies |
| Age adjustment | 0.0 in every age group | No direct age adjustment is active in the current non-sepsis death calculation |
| Hospital adjustment | 0.0 | No direct hospital adjustment is active in this pathway |
| Immunosuppression | 0.0 | No direct immunosuppression adjustment is active in this pathway |
| Minimum bacterial level (`infection_non_sepsis_minimum_bacteria_level`) | 0.5 | The non-sepsis death pathway is evaluated only above this infection-level threshold |



The configuration specifies adjustments for individual bacteria. **Negative values** reduce non-sepsis death (used for organisms whose deaths are over-represented at the base rate), while **positive values** increase it (used for organisms whose real-world deaths come from non-sepsis mechanisms that would otherwise be invisible to the model):

| Bacterium | Adjustment | Rationale |
|-----------|-----------|-----------|
| *C. trachomatis* | −5.0 | STI with near-zero real-world mortality; base rate produced 128× over-death |
| *M. genitalium* | −4.5 | STI with essentially no deaths; base rate produced 66× over-death |
| *N. gonorrhoeae* | −2.5 | Gonorrhoea is rarely fatal; base rate produced 11.6× over-death |
| *M. pneumoniae* | −0.7 | Low-mortality respiratory pathogen |
| *C. jejuni* | −0.5 | Self-limiting gastroenteritis in most cases |
| *S. epidermidis* | −6.0 | Predominantly indolent, device-associated infection; acute sepsis is uncommon. Untreated prosthetic valve endocarditis carries ~20–30% mortality, but this is a subacute process partially captured by non-sepsis death parameters rather than the acute sepsis baseline |
| *S. maltophilia* | −4.0 | Some mortality via pneumonia progression, but limited |
| *B. pertussis* | +1.0 | Deaths from respiratory failure in infants, not sepsis (Yeung KHT et al., 2017) |
| *T. pallidum* | +3.5 | Tertiary/congenital syphilis deaths (Korenromp EL et al., 2019) |
| *V. cholerae* | +2.5 | Death from dehydration, not bacteraemia (Ali M et al., 2015) |
| *C. difficile* | +2.0 | Colitis and toxic megacolon deaths (Guh AY et al., 2020) |
| *S. pyogenes* | +1.0 | STSS and superantigen-mediated disease, together with post-streptococcal complications, motivate an additional non-sepsis pathway (Carapetis JR et al., 2005; Watkins DA et al., 2017) |
| *B. fragilis* | +1.5 | Intra-abdominal abscess mortality |
| *H. pylori* | +0.2 | Effective non-sepsis mortality proxy applied only while an active gastric-infection episode exists; the model does not explicitly simulate gastric-cancer latency or progression, and *H. pylori* deaths are excluded from the main reportable infection-death calibration output (Plummer M et al., 2015) |
| *Shigella* spp. | −0.5 | Dysentery is represented mainly outside the sepsis pathway, but the configured organism adjustment is below the global non-sepsis intercept (Troeger C et al., 2018) |



The two infection-related causes are mutually exclusive at the person level. If several non-septic infections qualify, their contributions enter one probability. The resulting death can appear in several organism rows, but contributes at most once to the person-level headline.

The non-sepsis adjustments are therefore best viewed as compensating structural terms for important death pathways that a pure sepsis model would miss, rather than as direct organism-specific fatality estimates. That is especially important for globally important syndromes such as cholera, pertussis, diarrhoeal disease, and chronic sequelae-associated infections, where the pathway to death is real but not well represented by bloodstream invasion alone.


### 10.4 Infection mortality — syndrome multipliers

The model does **not** multiply either daily death probability by syndrome multipliers; the multipliers previously shown here (0.05 for genital to 4.0 for bloodstream infection) do not exist in the current configuration or in either engine. Syndrome affects mortality mainly by altering the probability that an infection enters the sepsis pathway. The syndrome-specific sepsis-onset log-odds values are the same terms described in Section 4.3. The non-sepsis death model also supports a separate syndrome-specific log-odds adjustment (`syndrome_<id>_non_sepsis_infection_death_log_odds`), but every one of those adjustments is currently 0.0.

| Syndrome | Sepsis-onset log-odds | Non-sepsis death log-odds | Interpretation |
|----------|----------------------:|--------------------------:|----------------|
| None / unspecified | 0.0 | 0.0 | Neutral technical state |
| UTI | −2.0 | 0.0 | Lower direct progression to sepsis than the respiratory reference |
| Skin / soft tissue | −1.0 | 0.0 | Usually localised, while invasive progression remains possible |
| Respiratory | 0.0 | 0.0 | Reference syndrome |
| Bloodstream | +1.5 | 0.0 | Strongest configured increase in sepsis onset |
| Intra-abdominal | +0.8 | 0.0 | Increased sepsis-onset risk |
| CNS / meningitis | +1.2 | 0.0 | High sepsis-onset risk (Tunkel AR et al., 2004) |
| Gastrointestinal | −0.5 | 0.0 | Lower sepsis-onset risk for predominantly local enteric disease |
| Genital / STI | −1.5 | 0.0 | Lower sepsis-onset risk than the respiratory reference |
| Bone / joint | +0.5 | 0.0 | Moderate increase in sepsis-onset risk |
| Other | 0.0 | 0.0 | No explicit sepsis-onset value; uses the default |

Once a person is septic, the sepsis-death calculation uses age, region, bacterial level, sepsis duration, early phase, immunodeficiency, care status, and the organism-specific adjustment described in Section 10.2.1; syndrome is not a separate term in that calculation. The syndrome effects above can nevertheless change infection mortality indirectly by changing how often infections progress to sepsis.

---

## 11. Potential future model uses

The current application focuses on reconstruction of global resistance emergence. The architecture is intended to support future **policy comparison**, but this description does not establish that a policy scenario has been implemented, calibrated or validated for decision use. Potential applications include comparing antibiotic stewardship packages (for example, narrower empiric prescribing, expanded susceptibility testing or shorter courses), examining trade-offs around reserve-drug restriction, and studying how point-of-care diagnostics could affect resistance trajectories and mortality over multi-decade horizons. Any such result would need a dated record of its source, inputs, scenario definition, uncertainty treatment and application-specific evaluation.

For example, a comparison of combination therapy with monotherapy would need to track clinical benefit and harm separately. In CAMERA2, adding an antistaphylococcal β-lactam for MRSA bacteraemia reduced persistent bacteraemia at day 5 but increased acute kidney injury, with no significant improvement in the primary composite outcome ([Tong SYC et al., 2020](https://doi.org/10.1001/jama.2020.0103)). In OVERCOME, adding meropenem to colistin for resistant Gram-negative pneumonia or bloodstream infection did not significantly reduce 28-day mortality ([Kaye KS et al., 2023a](https://doi.org/10.1056/EVIDoa2200131)). Faster clearance and improved survival are distinct outcomes.

---



## 12. Limitations

The central design judgement has been to retain the features most likely to matter for stewardship, diagnostics, access, and mortality questions, while omitting layers of nuance that would make a model of this scope difficult to calibrate, computationally too burdensome, or unnecessarily difficult to interpret. The main limitations are therefore not incidental omissions but deliberate trade-offs made in order to keep the model usable for the policy questions it is intended to address:

Several of the appendices that follow list exact configuration values and enum definitions. Those tables are included for transparency and reproducibility, but they should still be read in the context established above: many entries are implementation defaults, calibration targets, or structural coding choices rather than direct empirical measurements. Where this document presents an exact value, that should not automatically be interpreted as implying an equivalent degree of empirical certainty.

### 12.1 Calibration target provenance and interpretation

The *calibration summary* compares a completed run with a small number of headline targets and larger sets of targets for individual organisms and drugs. These references describe the intended scale and relative patterns in the model. Scores and threshold checks summarise the differences. The report does not fit parameters or establish scientific validity.

The table labels each target family by its evidential role: reported observation or surveillance quantity, published/modelled estimate, author-derived calibration anchor, structural design value, or a mixture of those categories. Derived anchors can combine multiple evidence streams and must not be read as single observed global statistics; numerical precision does not imply equivalent empirical certainty.

| Target block | Target value or target family | Main source(s) | Direct estimate vs derived calibration anchor | Important caveat |
|--------------|-------------------------------|----------------|----------------------------------------------|------------------|
| Infection deaths | 7.7 million per year (95% uncertainty interval 5.7–10.2 million) | Ikuta KS et al., 2022 | GBD 2019 estimate for 33 pathogens | The model covers a different set of organisms. Deaths involving only H. pylori or MDR-TB are excluded from the headline. |
| People on antibiotics on an average day | 100 million people (plausible range 70–150 million) | WHO Collaborating Centre for Drug Statistics Methodology, accessed 2026; Browne AJ et al., 2021; Klein EY et al., 2018; ECDC ESAC-Net, 2024; World Health Organization GLASS-AMU report, 2025 | Derived person-day calibration anchor | Derived from DDD-based consumption evidence and class-use patterns, but DDDs are not identical to unique people treated because dose, duration, combination therapy, stock buffering, wastage, and non-human channels differ by setting. |
| Annual bacterial infection incidence | 20% of world population per year (15–30%) | WHO FERG estimates, Majowicz et al., 2026 (PMID 42296981) | Derived benchmark | The person-level headline counts a person once per day with one or more acquisitions. Individual organism targets can overlap. |
| Incident bacterial sepsis | 70 million episodes per year (50–100 million) | GBD 2021 Global Sepsis Collaborators, 2025 (PMID 41135560) | Derived bacterial subset | The published estimate covers all causes. The bacterial subset and its range are assumptions for this model. |
| Per-bacteria infection incidence | Per-organism annual infection targets in the calibration summary | Ikuta KS et al., 2022; Murray CJL et al., 2022; Rowley J et al., 2019; WHO STI fact sheet, 2025; Havelaar AH et al., 2015 and Majowicz SE et al., 2026; WHO Global Tuberculosis Report 2025 | Mix of direct disease estimates and derived calibration anchors | Common pathogens and named diseases are better anchored; smaller healthcare-associated organisms use placeholder estimates with high uncertainty. |
| Per-bacteria mortality | Per-organism death targets in the calibration summary | Ikuta KS et al., 2022; Murray CJL et al., 2022; WHO Global Tuberculosis Report 2025; Plummer M et al., 2015; Troeger C et al., 2018; Guh AY et al., 2020 | Mix of direct estimates, modelled burden estimates, and derived anchors | Pathogen attribution differs between sources, and polymicrobial attribution can make summed organism deaths exceed headline infection deaths. |
| Carriage prevalence | Per-organism carriage target percentages | Human Microbiome Project Consortium, 2012; Wertheim HFL et al., 2005; Bogaert D et al., 2004; Gorrie CL et al., 2017; Verani JR et al., 2010; Forslund K et al., 2013 | Mix of colonisation estimates and model-design anchors | Some entries are model-design zeros or structural reservoirs rather than direct carriage prevalence estimates; microbiome resistance prevalence is a simulated state, not a direct target for every species. |
| Drug-class shares | Drug-use and class-share targets | Browne AJ et al., 2021; Klein EY et al., 2018; van Boeckel TP et al., 2014; ECDC ESAC-Net, 2024; World Health Organization GLASS-AMU report, 2025 | Derived consumption anchor | Sales and DDD/1000/day data inform relative exposure but do not map one-to-one to active simulated users or syndrome-specific prescribing decisions. |
| Bacteria/drug resistance targets | Infection prevalence and mean resistance level among positives | Reviewed resistance_targets_v2 and its source register | Mixed references and model assumptions | The two components have separate eligibility flags. An unassigned target is distinct from a zero prior. |

The current reference definition `amr.v3.summary.v2` restores the final V1 comparisons. It includes reviewed targets for 1,161 prevalence pairs and 1,043 conditional resistance pairs before checks for available observations. A component can be excluded even when its reference is numeric. The [review](../../data/RESISTANCE_TARGETS_V2_REVIEW.md) records 15 withdrawn prevalence targets and three explicit zero priors. A withdrawal leaves a missing reference. A zero prior participates in an eligible comparison.

The [manifest](../../data/v3/v3_summary_references_v2.json) binds the reference files. The [158 ranges](../../data/v3/calibration_target_ranges_v1.csv) describe reference uncertainty for display only. They do not enter the score or measure variation between simulated runs. Compare snapshots within the same reference definition. See the [report guide](../../docs/V3_REPORTS.md#reference-sets-and-reporting-windows) for revision and replay instructions.

### 12.2 Structural and interpretation limitations

1. **Abstract drug levels**: Antibiotic concentrations are modelled as dimensionless units rather than true pharmacokinetic concentrations (mg/L). This allows the model to capture the *relative* dynamics of drug accumulation and clearance, but it means model values cannot be compared directly with MIC breakpoints, therapeutic drug monitoring results, or compartment-specific pharmacokinetic measurements from clinical microbiology or pharmacology practice. In particular, the model does not implement pharmacokinetic/pharmacodynamic (PK/PD) target-attainment analysis — it does not compute AUC/MIC or T>MIC indices, nor does it model the Cmax and distribution volume differences between patient subgroups (e.g., critically ill patients with altered volumes of distribution, or renal impairment affecting aminoglycoside and vancomycin clearance). Full mechanistic PK/PD frameworks can generate organism-specific probability-of-target-attainment curves and inform optimal dosing regimens (Nielsen EI & Friberg LE, 2013), which is beyond the scope of this policy-comparison model. The practical consequence is that the model's drug-level dynamics can reproduce the broad direction of resistance selection associated with sub-therapeutic exposure, but cannot support dosing-optimisation analyses or precisely model regimens where PK/PD target attainment drives clinical outcome.

2. **No explicit strain competition**: Within the microbiome, resistant and susceptible strains do not explicitly compete for ecological resources. The model therefore cannot represent scenarios in which clonal replacement, compensatory evolution, or near-cost-free resistance leads to durable dominance of resistant strains in the absence of ongoing antibiotic selection. That said, the model does capture several distinct mechanisms by which antibiotic use promotes resistance in the microbiome: (i) a *microbiome disruption reservoir* that accumulates while drugs are active and decays with a configurable half-life (`antibiotic_disruption_decay_half_life_days`), raising future colonisation risk; (ii) *de novo resistance emergence* in the microbiome, where each absent applicable mechanism receives one daily attempt under binary positive-level drug pressure, scaled only by the counterfactual branch multiplier; (iii) *selective maintenance* of existing resistance — mechanisms only revert when no selecting drug is active, so ongoing treatment blocks loss of resistance; (iv) daily bidirectional *infection–microbiome resistance spillover* governed by `microbiome_resistance_transfer_probability_per_day`; and (v) *horizontal gene transfer amplified by antibiotic pressure* through `hgt_antibiotic_pressure_multiplier`. Together these five pathways mean that antibiotic exposure promotes and sustains microbiome resistance through multiple complementary routes, even though the model does not track explicit clonal competition between resistant and susceptible lineages.

3. **No within-host spatial structure**: Infections are treated as homogeneous within a body compartment. Biofilm formation, abscess walling-off, source control, and planktonic-versus-sessile distinctions are not modelled. The model therefore cannot reproduce the full treatment implications of deep-seated infection architecture, even though such structure is often decisive in real clinical microbiology and infectious diseases practice.

4. **Static vaccine model.** Vaccine protection is a fixed shift in acquisition log-odds. The relative reduction in probability depends on baseline risk. The model omits waning, boosters, catch-up, serotype replacement and indirect protection through herd effects.

5. **Broad regional groupings**: The model uses continental-level regions (e.g., "Europe", "Africa") rather than country-level or hospital-level variation. Antibiotic consumption patterns, testing capacity, pathogen mix, and resistance rates can vary dramatically between countries and institutions within the same region. The regional layer should therefore be read as a coarse structuring device for global comparisons, not as a substitute for country-specific or centre-specific epidemiology.

6. **No person-to-person transmission network.** The acquisition equation uses organism, host and setting inputs. It has no direct contact term or hospital-census multiplier. More patients in hospital can contribute more inpatient person-days at risk even when individual daily probabilities stay constant. The shared profile libraries can change the resistance composition of incoming infections. The model cannot attribute episodes to specific contacts or directly measure interruption of transmission chains.

7. **Simplified acquisition history.** Most organisms have constant baseline log-odds. The common sanitation adjustment declines from +0.2 in 1930 to zero in 1950. Selected organisms have additional calendar multipliers (§3.1). Age, location, vaccination and carriage can still change an individual's probability over time. The model does not reconstruct detailed birth-cohort trends in *H. pylori* or a separate long-term natural history for it. Its episodes can clear through the same general rules as other infections.

8. **Simplified historical gonorrhoea incidence decline**: Gonorrhoea incidence in high-income countries was approximately 3-fold higher in the 1960s–1970s than in the present day, before sexual health programmes, contact tracing, and partner notification services substantially reduced transmission. The model now applies coarse historical acquisition multipliers for *N. gonorrhoeae* so that the pre-1980 and transitional pre-2000 eras generate a larger organism pool than the modern era, which better aligns the volume of penicillin, tetracycline, sulfonamide, and early fluoroquinolone treatment with the historical period that seeded the major resistance layers. This is still a compressed approximation rather than a full epidemiological reconstruction: the era multipliers are global and intentionally simple, so resistance trajectories for *N. gonorrhoeae* should still be interpreted as reflecting the broad timing and scale of historical selection rather than an exact quantitative reconstruction of country-specific gonorrhoea incidence.

9. **Exogenous resistance reservoirs are approximated rather than explicitly modelled**: The environmental/exogenous floor system (§7.7) applies background mechanism probabilities to the non-human fraction of community acquisition instead of explicitly simulating livestock populations, wastewater ecology, food-chain contamination, or other external reservoirs. In the current configuration this includes both classic agricultural pathways and a few explicitly parameterised non-agricultural exogenous pathways such as the rifampicin `rpoB` block. The floor values serve as proxies. They do not measure prevalence in the source reservoirs directly. They can encode historically realistic persistence, but they do not respond endogenously to interventions targeted at those outside-human reservoirs unless the corresponding parameters are changed.

10. **No explicit background rifampicin exposure pathway for non-target organisms**: Outside directly modelled treatment-linked uses such as staphylococcal combination therapy and selected ICU combination regimens, the simulation does not currently place people on rifampicin simply because they are receiving TB treatment or another non-modelled indication. As a result, bystander selection of `rpoB` resistance in coincident gut or enteric carriage is only represented indirectly through the existing floor and persistence machinery, not through an explicit infection-independent rifampicin-use process. This can lead the model to understate rifampicin resistance prevalence for some non-target organisms, but that limitation is currently accepted because it is unlikely to materially alter the main stewardship-policy comparisons the model is being used for.

11. **Interpretation of model coefficients.** Some emergence coefficients exceed one. These are inputs to the probability calculations in §7.3. Reading them as observed daily probabilities would be incorrect. Their values can reflect the model's simplified representation of exposure, circulation and historical conditions.

12. **No systematic screening of asymptomatic infections.** Identification requires the modelled symptom flag and the timing and availability conditions in §5.3. Detection through routine screening of people without symptoms is outside this pathway. Simulated identification and susceptibility-testing fractions therefore depend on the symptom model.

13. **Resistance effects and clinical observations.** A positive `any_r` is a modelled acquired effect. Low intrinsic activity is recorded separately in the potency matrix. A positive effect on an infection-day does not establish laboratory resistance in a sampled isolate. For schema 7, positive counts and resistance sums use the same surviving active records and reporting precision. Comparisons with surveillance should account for the different units, case mix and selection for testing. See [resistance and MIC reporting](../../docs/v3_full_output_reporting_reference.md#resistance-and-mic-reporting).

---



<a name="appendix-a-bacteria-drugs-mechanisms-and-enums"></a>

## Appendix A — Bacteria, Drugs, Mechanisms and Enums

This appendix indexes the model's organisms, drugs and mechanisms. [Appendix D](#appendix-d-individual-level-variable-dictionary) describes how the engine stores and updates individual observations.

The appendix is implementation-facing. Names, groupings, and enum labels are the simulation's internal vocabulary for representing major clinical categories; they are not meant to imply that every organism, drug, or ecological niche is exhaustively or uniquely represented by a single real-world classification scheme. They are included so that readers can see exactly how clinically familiar categories were operationalised inside a policy-scale simulation.



### A.1 Bacteria (42 species)

| Index | Species | Group | Carriage compartment |
|-------|---------|-------|---------------------|
| 0 | Acinetobacter baumannii | NonFermenter | Respiratory |
| 1 | Citrobacter spp. | Enterobacterales | Gut |
| 2 | Enterobacter spp. | Enterobacterales | Gut |
| 3 | Enterococcus faecalis | Streptococci | Gut |
| 4 | Enterococcus faecium | Streptococci | Gut |
| 5 | Escherichia coli | Enterobacterales | Gut |
| 6 | Klebsiella pneumoniae | Enterobacterales | Gut |
| 7 | Morganella spp. | Enterobacterales | Gut |
| 8 | Proteus spp. | Enterobacterales | Gut |
| 9 | Serratia spp. | Enterobacterales | Gut |
| 10 | Providencia stuartii | Enterobacterales | Genitourinary |
| 11 | Pseudomonas aeruginosa | NonFermenter | Respiratory |
| 12 | Stenotrophomonas maltophilia | NonFermenter | Respiratory |
| 13 | Staphylococcus aureus | Staphylococci | Skin/Soft Tissue |
| 14 | Staphylococcus epidermidis | Staphylococci | Skin/Soft Tissue |
| 15 | Streptococcus pneumoniae | Streptococci | Respiratory |
| 16 | Salmonella enterica serovar Typhi | Enterobacterales | Gut |
| 17 | Salmonella enterica serovar Paratyphi A | Enterobacterales | Gut |
| 18 | Invasive non-typhoidal Salmonella spp. | Enterobacterales | Gut |
| 19 | Shigella spp. | Enterobacterales | Gut |
| 20 | Neisseria gonorrhoeae | Fastidious | Genitourinary |
| 21 | Streptococcus pyogenes | Streptococci | Respiratory |
| 22 | Streptococcus agalactiae | Streptococci | Genitourinary |
| 23 | Haemophilus influenzae | Fastidious | Respiratory |
| 24 | Chlamydia trachomatis | Fastidious | Genitourinary |
| 25 | Mycoplasma genitalium | Fastidious | Genitourinary |
| 26 | Vibrio cholerae | EntericPathogen | Gut |
| 27 | Neisseria meningitidis | Fastidious | Respiratory |
| 28 | Listeria monocytogenes | Streptococci | Gut |
| 29 | Clostridioides difficile | Anaerobe | Gut |
| 30 | Bacteroides fragilis | Anaerobe | Gut |
| 31 | Campylobacter jejuni | Helicobacter | Gut |
| 32 | Enterobacter cloacae | Enterobacterales | Gut |
| 33 | Yersinia enterocolitica | Enterobacterales | Gut |
| 34 | Moraxella catarrhalis | Fastidious | Respiratory |
| 35 | Treponema pallidum | Spirochete | Genitourinary |
| 36 | Bordetella pertussis | Fastidious | Respiratory |
| 37 | Helicobacter pylori | Helicobacter | Gut |
| 38 | MDR Mycobacterium tuberculosis | Mycobacteria | Respiratory |
| 39 | Mycoplasma pneumoniae | Fastidious | Respiratory |
| 40 | Legionella pneumophila | Fastidious | Respiratory |
| 41 | Burkholderia cepacia complex | NonFermenter | Respiratory |

The compartment column is an anatomical classification. The [population catalogue](../../src/simulation/population.rs) separately excludes *H. pylori* from carriage. Its gut label does not create a second record.



### A.2 Antibiotics (62 drugs)

The class labels in this table mirror the model's current internal `DrugClass` mapping rather than broader textbook umbrella categories.

| Drug | Class |
|------|-------|
| sulfanilamide | Sulfonamides |
| penicillin_g | Penicillins |
| ampicillin | Penicillins |
| amoxicillin | Penicillins |
| piperacillin | Penicillins |
| ticarcillin | Penicillins |
| flucloxacillin | Penicillins |
| cephalexin | Cephalosporins 1–2G |
| cefazolin | Cephalosporins 1–2G |
| cefuroxime | Cephalosporins 1–2G |
| ceftriaxone | Cephalosporins 3G |
| cefixime | Cephalosporins 3G |
| ceftazidime | Cephalosporins 3G |
| cefepime | Cephalosporins 4G |
| ceftaroline | Anti-MRSA Cephalosporins (5G) |
| ceftolozane_tazobactam | Cephalosporins 3G/BLI |
| cefiderocol | Siderophore Cephalosporins |
| meropenem | Carbapenems Group 2 |
| imipenem_c | Carbapenems Group 2 |
| ertapenem | Carbapenems Group 1 |
| aztreonam | Monobactams |
| erythromycin | Macrolides |
| azithromycin | Macrolides |
| clarithromycin | Macrolides |
| clindamycin | Lincosamides |
| gentamicin | Aminoglycosides Group 1 |
| tobramycin | Aminoglycosides Group 1 |
| amikacin | Aminoglycosides Group 2 |
| ciprofloxacin | Fluoroquinolones |
| levofloxacin | Fluoroquinolones |
| moxifloxacin | Fluoroquinolones |
| ofloxacin | Fluoroquinolones |
| tetracycline | Tetracyclines |
| doxycycline | Tetracyclines |
| minocycline | Tetracyclines |
| tigecycline | Glycylcyclines |
| vancomycin | Glycopeptides |
| teicoplanin | Lipoglycopeptides |
| dalbavancin | Lipoglycopeptides |
| linezolid | Oxazolidinones |
| tedizolid | Oxazolidinones |
| daptomycin | Lipopeptides |
| quinu_dalfo | Streptogramins |
| trim_sulf | Sulfonamides |
| chloramphenicol | Chloramphenicol |
| nitrofurantoin | Nitrofurans |
| fosfomycin | Phosphonic Acids |
| retapamulin | Pleuromutilins |
| fusidic_a | Steroid Antibacterials |
| metronidazole | Nitroimidazoles |
| fidaxomicin | Macrocycles |
| furazolidone | Nitrofurans |
| rifampicin | Rifamycins |
| amoxicillin_clavulanate | BLI Combinations |
| piperacillin_tazobactam | BLI Anti-Pseudomonal |
| ampicillin_sulbactam | BLI Sulbactam |
| ticarcillin_clavulanate | BLI Combinations |
| ceftazidime_avibactam | Ceftazidime-Avibactam |
| meropenem_vaborbactam | Meropenem-Vaborbactam |
| aztreonam_avibactam | Aztreonam-Avibactam |
| colistin | Polymyxins |



### A.3 Drug Classes (39 internal classes, mirroring the live `DrugClass` enum)

| Code | Enum variant | Meaning | Canonical drugs |
|------|--------------|---------|-----------------|
| `pen` | `Penicillins` | Penicillins | `penicillin_g`, `ampicillin`, `amoxicillin`, `piperacillin`, `ticarcillin`, `flucloxacillin` |
| `bli` | `BliCombinations` | Beta-lactam/beta-lactamase inhibitor combinations | `amoxicillin_clavulanate`, `ticarcillin_clavulanate` |
| `bli_anti_pseudomonal` | `BliAntiPseudomonal` | Anti-pseudomonal beta-lactam/BLI combinations | `piperacillin_tazobactam` |
| `bli_sulbactam` | `BliSulbactam` | Sulbactam-containing beta-lactam/BLI combinations | `ampicillin_sulbactam` |
| `c1_2g` | `Cephalosporins1_2` | First- and second-generation cephalosporins | `cephalexin`, `cefazolin`, `cefuroxime` |
| `c3g` | `Cephalosporins3` | Third-generation cephalosporins | `ceftriaxone`, `ceftazidime`, `cefixime` |
| `c3g_bli` | `Cephalosporins3Bli` | Third-generation cephalosporin/BLI combinations | `ceftolozane_tazobactam` |
| `c4g` | `Cephalosporins4` | Fourth-generation cephalosporins | `cefepime` |
| `anti_mrsa_ceph` | `AntiMrsaCephalosporins` | Anti-MRSA cephalosporins | `ceftaroline` |
| `siderophore_ceph` | `SiderophoreCephalosporins` | Siderophore cephalosporins | `cefiderocol` |
| `cft_avi` | `CeftazidimeAvibactam` | Ceftazidime-avibactam class | `ceftazidime_avibactam` |
| `mer_vab` | `MeropenemVaborbactam` | Meropenem-vaborbactam class | `meropenem_vaborbactam` |
| `azt_avi` | `AztreonamAvibactam` | Aztreonam-avibactam class | `aztreonam_avibactam` |
| `carb_group1` | `CarbapenemsGroup1` | Carbapenems lacking non-fermenter coverage | `ertapenem` |
| `carb_group2` | `CarbapenemsGroup2` | Broad carbapenems with non-fermenter coverage | `meropenem`, `imipenem_c` |
| `mono` | `Monobactams` | Monobactams | `aztreonam` |
| `fq` | `Fluoroquinolones` | Fluoroquinolones | `ciprofloxacin`, `levofloxacin`, `moxifloxacin`, `ofloxacin` |
| `ag_group1` | `AminoglycosidesGroup1` | Aminoglycosides group 1 | `gentamicin`, `tobramycin` |
| `ag_group2` | `AminoglycosidesGroup2` | Aminoglycosides group 2 | `amikacin` |
| `mls` | `Macrolides` | Macrolides | `erythromycin`, `azithromycin`, `clarithromycin` |
| `lincosamides` | `Lincosamides` | Lincosamides | `clindamycin` |
| `glyc` | `Glycopeptides` | Glycopeptides | `vancomycin` |
| `lipoglycopeptides` | `Lipoglycopeptides` | Lipoglycopeptides | `teicoplanin`, `dalbavancin` |
| `tet` | `Tetracyclines` | Tetracyclines | `tetracycline`, `doxycycline`, `minocycline` |
| `glycylcyclines` | `Glycylcyclines` | Glycylcyclines | `tigecycline` |
| `poly` | `Polymyxins` | Polymyxins | `colistin` |
| `oxa` | `Oxazolidinones` | Oxazolidinones | `linezolid`, `tedizolid` |
| `chl` | `Chloramphenicol` | Chloramphenicol class | `chloramphenicol` |
| `sulf` | `Sulfonamides` | Sulfonamides | `sulfanilamide`, `trim_sulf` |
| `lipopeptides` | `Lipopeptides` | Lipopeptides | `daptomycin` |
| `streptogramins` | `Streptogramins` | Streptogramins | `quinu_dalfo` |
| `nitrofurans` | `Nitrofurans` | Nitrofurans | `nitrofurantoin`, `furazolidone` |
| `phosphonic_acids` | `PhosphonicAcids` | Phosphonic acids | `fosfomycin` |
| `nitroimidazoles` | `Nitroimidazoles` | Nitroimidazoles | `metronidazole` |
| `rifamycins` | `Rifamycins` | Rifamycins | `rifampicin` |
| `macrocycles` | `Macrocycles` | Macrocycles | `fidaxomicin` |
| `steroid_antibacterials` | `SteroidAntibacterials` | Steroid antibacterials | `fusidic_a` |
| `pleuromutilins` | `Pleuromutilins` | Pleuromutilins | `retapamulin` |
| `other` | `Other` | Fallback catch-all class | none currently in `DRUG_SHORT_NAMES`; used only if a future drug lacks an explicit mapping |



### A.4 Resistance Mechanisms (46)

See [Section 7.1](#71-resistance-mechanisms) for the full table.



### A.5 Enumerations



#### BacteriaGroup (10 groups)

| Group | Description |
|-------|-------------|
| `Enterobacterales` | Gram-negative enteric rods |
| `NonFermenter` | Non-fermenting Gram-negatives |
| `Staphylococci` | Staphylococcal species |
| `Streptococci` | Streptococci, enterococci and *Listeria* in the model grouping |
| `Fastidious` | Fastidious Gram-negatives and atypicals |
| `EntericPathogen` | Specific enteric pathogens (V. cholerae) |
| `Anaerobe` | Obligate anaerobes |
| `Spirochete` | Spirochetes (T. pallidum) |
| `Helicobacter` | Helicobacter/Campylobacter |
| `Mycobacteria` | Mycobacteria (M. tuberculosis) |



#### CarriageCompartment (5)

`Gut`, `Respiratory`, `SkinSoftTissue`, `Genitourinary`, `Systemic`



#### Person and episode categories

The [population module](../../src/simulation/population.rs) defines the following Rust enums. Use the explicit order in the [field mapping](../../docs/v1_current_v3_full_field_mapping.tsv) when interpreting output vectors.

| Type | Variants |
|---|---|
| `AgeCategory` | `Prenatal`, `Age0To1`, `Age1To5`, `Age5To18`, `Age18To50`, `Age50To70`, `Age70Plus` |
| `Region` | `NorthAmerica`, `SouthAmerica`, `Africa`, `Asia`, `Europe`, `Oceania`, `Home`. The last value refers to residence. |

Other categories are stored as flags, integer codes or observation records. The following names describe the V3 representation.

| Concept | Representation |
|---|---|
| Immune status | `IMMUNODEFICIENCY_NONE` (0), `IMMUNODEFICIENCY_TEMPORARY` (1), `IMMUNODEFICIENCY_CHRONIC` (2) |
| Care setting | Hospital membership in `CarePopulation`. Acquisition setting is a separate infection flag. |
| Death cause | No cause (0), background (1), sepsis (2), non-sepsis infection (3), drug toxicity (4). These numbers encode the outcome. See §10.1 for the decision order. |
| Treatment context | `TreatmentUseContext` records `None`, `Empiric`, `Targeted`, `Prophylaxis`, `OtherNoActiveModelledInfection` or `OtherActiveAsymptomaticModelledInfection`. Optional prophylaxis telemetry also reserves `Other`. |
| Course action | `TreatmentStartOutcome` distinguishes `Started`, `Refreshed` and `AtCapacity`. Only a genuine new course can count as a targeted start in the diagnostic cascade. |
| Resistance source and resolution | Acquisition, prevention, clearance and death have separate events or counters. V3 has no general per-drug `ResistanceAcquisitionType` history or persistent `InfectionResolutionType` per infection. |
| Carriage resistance | An occupied carriage record references a profile. The model derives a value for each drug. Legacy categorical reporting fields do not imply a stored `MicrobiomeResistanceLevel` enum. |

---



<a name="appendix-b-parameter-reference"></a>

## Appendix B — Parameter Reference

These tables show selected defaults resolved by Rust from [the committed configuration](../../inputs/amr-config.toml) when this appendix was generated. For an individual run use its saved inputs and effective configuration. The [refresh instructions](README.md#refresh-appendix-b) describe how to update these tables.

### B.1 Global Scalar Parameters

Scalar parameters that govern cross-cutting model behaviour. Grouped thematically; each row gives the parameter name and its default value.

See: [§6.1 Treatment initiation](#61-treatment-initiation-deciding-to-start-antibiotics), [§6.2 Drug selection](#62-drug-selection-choosing-which-antibiotic-to-use), [§6.3 Drug pharmacokinetics](#63-drug-pharmacokinetics), [§6.7 Drug toxicity](#67-drug-toxicity), [§2.4 Hospitalisation](#24-hospitalisation), [§2.5 Travel](#25-travel), [§4.3 Sepsis](#43-sepsis), [§7.3 Resistance emergence](#73-resistance-emergence), [§7.4 Resistance reversion](#74-resistance-reversion-and-fitness-costs), [§8 Microbiome and Carriage](#8-microbiome-and-carriage), [§9 Horizontal Gene Transfer](#9-horizontal-gene-transfer-hgt), [§10 Mortality](#10-mortality).

#### Treatment Initiation (logistic model)

| Parameter | Value |
| --- | ---: |
| antibiotic_initiation_base_log_odds | -5.5 |
| antibiotic_initiation_log_odds_symptomatic_infection | 6.2 |
| antibiotic_initiation_log_odds_test_identified | 0.92 |
| antibiotic_initiation_log_odds_already_on_drug | 0.18 |
| antibiotic_initiation_log_odds_immunodeficiency | 0.2 |
| antibiotic_initiation_log_odds_sepsis | 6.5 |
| antibiotic_initiation_log_odds_hospitalized | 0.7 |
| antibiotic_initiation_log_odds_no_indication | -1.1 |

#### Drug Activity and Cessation

| Parameter | Value |
| --- | ---: |
| drug_activity_to_bacteria_level_multiplier | 0.75 |
| drug_activity_slow_clearance_probability | 0.25 |
| drug_activity_slow_clearance_multiplier | 0.2 |
| double_dose_probability_if_identified_infection | 0.25 |
| random_drug_cessation_probability | 0.0045 |
| random_drug_cessation_probability_if_no_active_infection | 0.15 |
| antibiotic_infection_prevention_efficacy | 0.7 |

#### Drug Selection

| Parameter | Value |
| --- | ---: |
| minimal_potency_threshold_for_drug_selection | 0.15 |
| drug_selection_temperature | 0.55 |
| reserve_drug_score_penalty | 0.35 |

#### Treatment Failure and Restart

| Parameter | Value |
| --- | ---: |
| treatment_failure_assessment_day | 4 |
| treatment_failure_threshold | 0.5 |
| drug_failure_memory_days | 14 |
| restart_window_days | 5 |
| restart_bacteria_level_threshold | 1.5 |
| restart_window_probability | 0.3 |

#### Hospitalization

| Parameter | Value |
| --- | ---: |
| hospitalization_base_log_odds | -10.4 |
| hospitalization_log_odds_per_age_year | 0.02 |
| hospitalization_log_odds_sepsis | 13 |
| hospitalization_log_odds_symptomatic_infection | 9.5 |
| hospitalization_log_odds_serious_resistance_test_positive | 2 |
| hospitalization_symptomatic_infection_level_threshold | 3 |
| hospital_recovery_rate_per_day | 0.28 |
| hospital_max_days | 30 |
| hospital_prevent_discharge_with_sepsis | 1 |

#### Resistance Emergence and Decay

| Parameter | Value |
| --- | ---: |
| max_resistance_level | 1 |
| resistance_emergence_bacteria_level_multiplier | 9 |
| multi_drug_penalty_threshold_num_drugs | 2 |
| resistance_development_inhibition_single_drug | 0.05 |
| resistance_development_inhibition_partial_cross | 0.3 |
| mechanism_assignment_probability_on_any_r_gain | 0.8 |
| community_profile_cache_retention | 0.999 |
| local_mechanism_persistence_enabled | 1 |
| local_mechanism_persistence_virtual_profile_mass | 10 |
| local_mechanism_persistence_max_sampling_probability | 0.1 |

#### Microbiome Dynamics

| Parameter | Value |
| --- | ---: |
| microbiome_resistance_transfer_probability_per_day | 1e-4 |
| antibiotic_disruption_decay_half_life_days | 30 |
| cdiff_carrier_progression_log_odds_per_disruption | 0.25 |
| cdiff_carrier_progression_max_log_odds | 1 |
| infection_from_microbiome_dampening | 0.7 |
| carriage_duration_log_odds_coefficient | -0.01 |
| carriage_duration_max_log_odds_effect | -2 |
| antibiotic_clearance_log_odds_per_unit_activity | 0.5 |
| carrier_resistance_inheritance_probability | 0.5 |
| community_human_reservoir_profile_probability | 0.3 |

#### Horizontal Gene Transfer Modifiers

| Parameter | Value |
| --- | ---: |
| hgt_hospital_multiplier | 4 |
| hgt_antibiotic_pressure_multiplier | 1.5 |
| hgt_coinfection_multiplier | 1.25 |
| hgt_microbiome_only_penalty | 0.65 |
| hgt_gut_compartment_multiplier | 2 |
| hgt_minority_donor_multiplier | 0.2 |

#### Travel

| Parameter | Value |
| --- | ---: |
| travel_probability_per_day | 2e-4 |

#### Bacteria Growth Age Multipliers

| Parameter | Value |
| --- | ---: |
| bacteria_growth_age_multiplier_infant | 1.3 |
| bacteria_growth_age_multiplier_child | 1 |
| bacteria_growth_age_multiplier_adult | 1 |
| bacteria_growth_age_multiplier_elderly | 1.2 |
| bacteria_growth_immunodeficiency_multiplier | 1.5 |

#### Sepsis Onset

| Parameter | Value |
| --- | ---: |
| sepsis_minimum_duration_days | 1 |
| log_odds_sepsis_onset_immunosuppressed | 0.7 |
| log_odds_sepsis_onset_hospitalized | 0.5 |
| log_odds_sepsis_onset_not_under_care | 1 |
| log_odds_sepsis_onset_region_north_america | -0.3 |
| log_odds_sepsis_onset_region_europe | -0.3 |
| log_odds_sepsis_onset_region_oceania | -0.3 |
| log_odds_sepsis_onset_region_asia | -0.1 |
| log_odds_sepsis_onset_region_south_america | -0.1 |
| log_odds_sepsis_onset_region_africa | 0.1 |

#### Sepsis Recovery

| Parameter | Value |
| --- | ---: |
| sepsis_recovery_base_log_odds_per_day | 0 |
| sepsis_recovery_log_odds_bacteria_level | -0.3 |
| sepsis_recovery_log_odds_in_hospital | 0.8 |
| sepsis_recovery_log_odds_age_infant | -0.5 |
| sepsis_recovery_log_odds_age_child | 0.4 |
| sepsis_recovery_log_odds_age_adult | 0 |
| sepsis_recovery_log_odds_age_elderly | -0.7 |
| sepsis_recovery_log_odds_immunosuppressed | -1 |

#### Sepsis Death

| Parameter | Value |
| --- | ---: |
| sepsis_death_base_log_odds | -6.2 |
| sepsis_death_log_odds_age_infant | 1.1 |
| sepsis_death_log_odds_age_child | -0.7 |
| sepsis_death_log_odds_age_adult | 0 |
| sepsis_death_log_odds_age_elderly | 0.9 |
| sepsis_death_log_odds_immunosuppressed | 1.5 |
| sepsis_death_log_odds_bacteria_level | 0.35 |
| sepsis_death_log_odds_duration | 0.04 |
| sepsis_death_log_odds_early_phase | 0.8 |
| sepsis_death_early_phase_days | 3 |
| sepsis_death_log_odds_not_under_care | 1.4 |

#### Non-Sepsis Infection Mortality

| Parameter | Value |
| --- | ---: |
| infection_non_sepsis_base_log_odds | -9 |
| infection_non_sepsis_log_odds_per_level | 0 |
| infection_non_sepsis_log_odds_age_infant | 0 |
| infection_non_sepsis_log_odds_age_child | 0 |
| infection_non_sepsis_log_odds_age_adult | 0 |
| infection_non_sepsis_log_odds_age_elderly | 0 |
| infection_non_sepsis_log_odds_immunosuppressed | 0 |
| infection_non_sepsis_log_odds_in_hospital | 0 |
| infection_non_sepsis_minimum_bacteria_level | 0.5 |

#### Background Mortality

| Parameter | Value |
| --- | ---: |
| background_mortality_baseline_log_odds | -14.3 |
| mortality_baseline_1930_multiplier | 3 |
| mortality_baseline_2035_multiplier | 1 |
| mortality_improvement_half_life_years | 35 |
| log_odds_mortality_per_year_of_age | 0.055 |
| log_odds_mortality_per_year_of_age_squared | 0.008 |
| log_odds_mortality_immunosuppressed | 0.916 |
| log_odds_mortality_hospitalized | 0.262 |

#### Drug Toxicity

| Parameter | Value |
| --- | ---: |
| default_toxicity_reservoir_half_life_days | 1.5 |
| toxicity_age_multiplier_infant | 1.8 |
| toxicity_age_multiplier_child | 1.2 |
| toxicity_age_multiplier_adult | 1 |
| toxicity_age_multiplier_elderly | 2.2 |
| toxicity_immunosuppressed_multiplier | 2.5 |
| toxicity_hospital_multiplier | 1.3 |
| toxicity_discontinuation_threshold | 1e-5 |
| toxicity_discontinuation_avoidance_days | 30 |

#### Regional Resistance Scoring

| Parameter | Value |
| --- | ---: |
| regional_resistance_threshold_very_high | 0.6 |
| regional_resistance_threshold_high | 0.45 |
| regional_resistance_threshold_moderate | 0.1 |
| regional_resistance_penalty_very_high | 0.3 |
| regional_resistance_penalty_high | 0.5 |
| regional_resistance_penalty_moderate | 0.8 |

#### Therapy Scoring

| Parameter | Value |
| --- | ---: |
| targeted_therapy_narrow_spectrum_bonus | 5 |
| targeted_therapy_broad_spectrum_penalty | 0.45 |
| targeted_therapy_ineffective_drug_penalty | 0.001 |
| effective_potency_threshold_for_targeted_therapy | 0.1 |
| empiric_therapy_broad_spectrum_bonus | 1.15 |
| empiric_therapy_ineffective_penalty | 0.001 |

#### MDR-TB Era Multipliers

| Parameter | Value |
| --- | ---: |
| mdr_tb_pre_antibiotic_era_multiplier | 0 |
| mdr_tb_early_antibiotic_era_multiplier | 0 |
| mdr_tb_modern_era_multiplier | 1 |

#### Run-Pathway Sensitivity Controls (neutral defaults)

| Parameter | Value |
| --- | ---: |
| run_pathway_infection_de_novo_multiplier | 1 |
| run_pathway_reversion_rate_multiplier | 1 |
| run_pathway_hgt_multiplier | 1 |
| run_pathway_microbiome_acquisition_multiplier | 1 |
| run_pathway_ratchet_enabled | 1 |

### B.2 Drug Properties

Pharmacokinetic and clinical properties for each of the 62 modelled antimicrobial agents. The introduction time step is measured in days from 1 January 1930.

See: [§6.3 Drug pharmacokinetics](#63-drug-pharmacokinetics), [§6.5 Drug potency matrix](#65-drug-potency-matrix), [§6.6 Drug availability](#66-drug-availability-by-region-and-era), [§6.7 Drug toxicity](#67-drug-toxicity), [§6.8 Antibiotic infection prevention](#68-antibiotic-infection-prevention).

| Drug | Class | Intro (days) | Init level | t½ (days) | 2× dose mult | Spectrum | Tox hazard | Tox t½ (days) | Microbiome disrupt |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| sulfanilamide | folate_antagonists | 2555 | 10 | 0.45 | 2 | 3 | 0 | 1.5 | 0.3 |
| penicillin_g | penicillins | 3555 | 10 | 0.04 | 2 | 2 | 5e-10 | 1.5 | 0.3 |
| ampicillin | penicillins | 11315 | 10 | 0.04 | 2 | 3 | 5e-10 | 1.5 | 0.3 |
| amoxicillin | penicillins | 13780 | 10 | 0.04 | 2 | 3 | 4e-10 | 1.5 | 0.3 |
| piperacillin | penicillins | 16065 | 10 | 0.04 | 2 | 3 | 5e-10 | 1.5 | 0.3 |
| ticarcillin | penicillins | 14600 | 10 | 0.046 | 2 | 3 | 0 | 1.5 | 0.3 |
| cephalexin | cephalosporins_1_2 | 14605 | 10 | 0.04 | 2 | 3 | 4e-10 | 1.5 | 0.3 |
| cefazolin | cephalosporins_1_2 | 15700 | 10 | 0.08 | 2 | 3 | 4e-10 | 1.5 | 0.3 |
| cefuroxime | cephalosporins_1_2 | 17525 | 10 | 0.05 | 2 | 3 | 4e-10 | 1.5 | 0.3 |
| ceftriaxone | cephalosporins_3_4 | 19715 | 10 | 0.33 | 2 | 4 | 5e-10 | 1.5 | 0.3 |
| ceftazidime | cephalosporins_3_4 | 20080 | 10 | 0.08 | 2 | 3 | 4e-10 | 1.5 | 0.3 |
| cefepime | cephalosporins_3_4 | 24195 | 10 | 0.08 | 2 | 4 | 1e-9 | 1.5 | 0.3 |
| ceftaroline | cephalosporins_3_4 | 29305 | 10 | 0.11 | 2 | 3 | 5e-10 | 1.5 | 0.3 |
| ceftolozane_tazobactam | cephalosporins_3_4 | 30295 | 10 | 0.125 | 2 | 3 | 0 | 1.5 | 0.3 |
| cefiderocol | cephalosporins_3_4 | 33510 | 10 | 0.1 | 2 | 3 | 0 | 1.5 | 0.3 |
| meropenem | carbapenems | 24195 | 10 | 0.04 | 2 | 5 | 6e-10 | 1.5 | 0.3 |
| imipenem_c | carbapenems | 20080 | 10 | 0.04 | 2 | 3 | 1e-9 | 1.5 | 0.3 |
| ertapenem | carbapenems | 25920 | 10 | 0.17 | 2 | 3 | 6e-10 | 1.5 | 0.3 |
| aztreonam | cephalosporins_3_4 | 20445 | 10 | 0.08 | 2 | 3 | 0 | 1.5 | 0.3 |
| erythromycin | macrolides | 8025 | 10 | 0.08 | 2 | 3 | 2e-9 | 1.5 | 0.3 |
| azithromycin | macrolides | 22260 | 10 | 2.8 | 2 | 4 | 1.5e-9 | 1.5 | 0.3 |
| clarithromycin | macrolides | 21895 | 10 | 0.25 | 2 | 3 | 1.5e-9 | 1.5 | 0.3 |
| clindamycin | macrolides | 13870 | 10 | 0.125 | 2 | 3 | 1e-9 | 1.5 | 0.3 |
| gentamicin | aminoglycosides | 12045 | 10 | 0.08 | 2 | 3 | 1.5e-8 | 1.5 | 0.3 |
| tobramycin | aminoglycosides | 16325 | 10 | 0.08 | 2 | 3 | 1.3e-8 | 1.5 | 0.3 |
| amikacin | aminoglycosides | 16690 | 10 | 0.08 | 2 | 3 | 1.7e-8 | 1.5 | 0.3 |
| ciprofloxacin | fluoroquinolones | 20805 | 10 | 0.17 | 2 | 4.5 | 3e-9 | 1.5 | 0.3 |
| levofloxacin | fluoroquinolones | 24195 | 10 | 0.33 | 2 | 3 | 3e-9 | 1.5 | 0.3 |
| moxifloxacin | fluoroquinolones | 25290 | 10 | 0.5 | 2 | 3 | 5e-9 | 1.5 | 0.3 |
| ofloxacin | fluoroquinolones | 21895 | 10 | 0.25 | 2 | 3 | 3e-9 | 1.5 | 0.3 |
| tetracycline | tetracyclines | 6575 | 10 | 0.33 | 2 | 3 | 1e-9 | 1.5 | 0.3 |
| doxycycline | tetracyclines | 13505 | 10 | 0.75 | 2 | 3 | 1e-9 | 1.5 | 0.3 |
| minocycline | tetracyclines | 14965 | 10 | 0.67 | 2 | 3 | 1.5e-9 | 1.5 | 0.3 |
| tigecycline | tetracyclines | 28040 | 10 | 1.75 | 2 | 3 | 0 | 1.5 | 0.3 |
| vancomycin | glycopeptides | 10215 | 10 | 0.25 | 2 | 2.5 | 6e-9 | 1.5 | 0.3 |
| teicoplanin | lipoglycopeptides | 21170 | 10 | 3.5 | 2 | 3 | 0 | 1.5 | 0.3 |
| dalbavancin | lipoglycopeptides | 30660 | 10 | 10 | 2 | 3 | 0 | 1.5 | 0.3 |
| linezolid | oxazolidinones | 25550 | 10 | 0.21 | 2 | 2 | 8e-9 | 1.5 | 0.3 |
| tedizolid | oxazolidinones | 30660 | 10 | 0.5 | 2 | 3 | 4e-9 | 1.5 | 0.3 |
| daptomycin | unknown | 27375 | 10 | 0.33 | 2 | 3 | 0 | 1.5 | 0.3 |
| quinu_dalfo | unknown | 25290 | 10 | 0.5 | 2 | 3 | 0 | 1.5 | 0.3 |
| trim_sulf | folate_antagonists | 13870 | 10 | 0.5 | 2 | 3.5 | 2e-9 | 1.5 | 0.3 |
| chloramphenicol | unknown | 6935 | 10 | 0.125 | 2 | 3 | 1e-8 | 1.5 | 0.3 |
| nitrofurantoin | unknown | 8395 | 10 | 0.017 | 2 | 1 | 3e-9 | 1.5 | 0.3 |
| fosfomycin | unknown | 10590 | 10 | 0.15 | 2 | 3 | 0 | 1.5 | 0.3 |
| retapamulin | unknown | 28405 | 10 | 0.25 | 2 | 3 | 0 | 1.5 | 0.3 |
| fusidic_a | unknown | 11680 | 10 | 0.375 | 2 | 3 | 0 | 1.5 | 0.3 |
| metronidazole | nitroimidazoles | 10965 | 10 | 0.33 | 2 | 3 | 2e-9 | 1.5 | 0.3 |
| fidaxomicin | unknown | 29565 | 10 | 0.5 | 2 | 3 | 0 | 1.5 | 0.3 |
| furazolidone | unknown | 9125 | 10 | 0.25 | 2 | 3 | 0 | 1.5 | 0.3 |
| rifampicin | unknown | 13140 | 10 | 0.25 | 2 | 3 | 4e-9 | 1.5 | 0.3 |
| amoxicillin_clavulanate | penicillins | 16425 | 10 | 0.04 | 2 | 3 | 6e-10 | 1.5 | 0.3 |
| piperacillin_tazobactam | penicillins | 19715 | 10 | 0.04 | 2 | 3 | 6e-10 | 1.5 | 0.3 |
| ampicillin_sulbactam | penicillins | 18250 | 10 | 0.04 | 2 | 3 | 0 | 1.5 | 0.3 |
| ticarcillin_clavulanate | penicillins | 18250 | 10 | 0.046 | 2 | 3 | 0 | 1.5 | 0.3 |
| ceftazidime_avibactam | cephalosporins_3_4 | 27740 | 10 | 0.08 | 2 | 3 | 0 | 1.5 | 0.3 |
| meropenem_vaborbactam | carbapenems | 32045 | 10 | 0.04 | 2 | 3 | 0 | 1.5 | 0.3 |
| colistin | polymyxins | 8020 | 10 | 0.08 | 2 | 4 | 2.5e-8 | 1.5 | 0.3 |
| flucloxacillin | penicillins | 14600 | 10 | 0.04 | 2 | 1.6 | 1e-8 | 1.5 | 0.3 |
| aztreonam_avibactam | cephalosporins_3_4 | 34675 | 10 | 0.08 | 2 | 3 | 0 | 1.5 | 0.3 |
| cefixime | cephalosporins_3_4 | 21535 | 10 | 0.125 | 2 | 2.8 | 5e-10 | 1.5 | 0.3 |
| nalidixic_acid | fluoroquinolones | 12045 | 10 | 0.08 | 2 | 2 | 4e-9 | 1.5 | 0.3 |

### B.3 Bacteria Properties

Per-bacteria parameters governing acquisition, growth, symptom onset, and clinical outcomes for each of the 42 bacterial species.

See: [§3.1 Community acquisition](#31-community-acquisition), [§4.2 Infection dynamics](#42-infection-dynamics), [§4.3 Sepsis](#43-sepsis), [§4.4 Natural clearance](#44-natural-clearance-and-microbiome-dynamics), [§8.1 Carriage compartments](#81-carriage-compartments).

| Bacteria | Acq log-odds | Init level | Δ level/day | Max level | Microb clr/day | Microb vs inf | Drug cess prob | Sx threshold | Sx delay (d) | Sepsis onset log-odds | Mech-less rev rate | Community human-profile probability | Hosp prune % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| acinetobacter_baumannii | -18.4 | 0.01 | 0.55 | 5 | 0.1 | 8 | 0.0075 | 0.5 | 1 | -1.2 | 4e-4 | 0.3 | 75 |
| citrobacter_spp. | -16.3 | 0.01 | 0.5 | 5 | 0.08 | 9.8 | 0.0045 | 0.5 | 1 | -4.8 | 4e-4 | 0.35 | 65 |
| enterobacter_spp. | -16.3 | 0.01 | 0.5 | 5 | 0.07 | 10.6 | 0.0045 | 0.5 | 1 | -1.3 | 4e-4 | 0.3 | 75 |
| enterococcus_faecalis | -17.4 | 0.01 | 0.48 | 5 | 0.003 | 11 | 0.0075 | 0.5 | 1 | -0.8 | 4e-4 | 0.8 | 75 |
| enterococcus_faecium | -17.7 | 0.01 | 0.48 | 5 | 0.008 | 8.5 | 0.0075 | 0.5 | 1 | -0.8 | 4e-4 | 0.8 | 75 |
| escherichia_coli | -11.8 | 0.01 | 0.5 | 5 | 0.005 | 6.3 | 0.025 | 0.5 | 1 | -9 | 4e-4 | 0.75 | 50 |
| klebsiella_pneumoniae | -14.9 | 0.01 | 0.52 | 5 | 0.03 | 7.4 | 0.0075 | 0.5 | 1 | -5.5 | 4e-4 | 0.45 | 75 |
| morganella_spp. | -17.2 | 0.01 | 0.48 | 5 | 0.1 | 10 | 0.0045 | 0.5 | 1 | -5.9 | 4e-4 | 0.35 | 65 |
| proteus_spp. | -16.1 | 0.01 | 0.5 | 5 | 0.08 | 8.5 | 0.0045 | 0.5 | 1 | -5 | 4e-4 | 0.35 | 65 |
| serratia_spp. | -17.3 | 0.01 | 0.48 | 5 | 0.1 | 10 | 0.0045 | 0.5 | 1 | -1.5 | 4e-4 | 0.3 | 65 |
| p_stuartii | -17.5 | 0.01 | 0.5 | 5 | 0.09 | 8.7 | 0.0045 | 0.75 | 1 | -10.5 | 4e-4 | 0.35 | 65 |
| pseudomonas_aeruginosa | -16 | 0.01 | 0.55 | 5 | 0.12 | 7.7 | 0.0075 | 0.8 | 1 | -1.3 | 4e-4 | 0.3 | 75 |
| stenotrophomonas_maltophilia | -18 | 0.01 | 0.45 | 5 | 0.2 | 7 | 0.0045 | 0.9 | 2.5 | -6.1 | 4e-4 | 0.3 | 75 |
| staphylococcus_aureus | -12.9 | 0.01 | 0.6 | 5 | 0.05 | 7.1 | 0.015 | 0.5 | 1 | -7.4 | 4e-4 | 0.8 | 65 |
| staphylococcus_epidermidis | -16.7 | 0.01 | 0.35 | 4 | 0.002 | 13.5 | 0.0045 | 1 | 3 | -6.1 | 4e-4 | 0.5 | 65 |
| streptococcus_pneumoniae | -12.5 | 0.01 | 0.6 | 5 | 0.05 | 7 | 0.015 | 0.5 | 1 | -8 | 4e-4 | 0.95 | 50 |
| salmonella_enterica_serovar_typhi | -17.3 | 0.01 | 0.45 | 5 | 0.003 | -8 | 0.0045 | 0.5 | 1 | -5.5 | 4e-4 | 0.95 | 20 |
| salmonella_enterica_serovar_paratyphi_a | -16.8 | 0.01 | 0.45 | 5 | 0.15 | -1 | 0.0045 | 0.5 | 1 | -7.9 | 4e-4 | 0.75 | 20 |
| invasive_non-typhoidal_salmonella_spp. | -17.1 | 0.01 | 0.5 | 5 | 0.12 | 3.2 | 0.0045 | 0.5 | 1 | -6.5 | 4e-4 | 0.3 | 65 |
| shigella_spp. | -14.9 | 0.01 | 0.55 | 5 | 0.15 | -1.573 | 0.0045 | 0.5 | 1 | -24 | 4e-4 | 0.72 | 25 |
| neisseria_gonorrhoeae | -13.8 | 0.01 | 0.55 | 5 | 0.2 | 3 | 0.0045 | 0.5 | 1 | -50 | 4e-4 | 1 | 50 |
| streptococcus_pyogenes | -14.4 | 0.01 | 0.7 | 5 | 0.08 | 8 | 0.015 | 0.5 | 1 | -4.5 | 4e-4 | 0.75 | 50 |
| streptococcus_agalactiae | -15.9 | 0.01 | 0.52 | 5 | 0.06 | 10.2 | 0.015 | 0.5 | 1 | -2.1 | 4e-4 | 0.6 | 50 |
| haemophilus_influenzae | -16.5 | 0.01 | 0.55 | 5 | 0.1 | 14 | 0.015 | 0.5 | 1 | -10 | 4e-4 | 0.65 | 50 |
| chlamydia_trachomatis | -13 | 0.01 | 0.25 | 5 | 0.2 | 4.2 | 0.007 | 0.8 | 1 | -17.1 | 4e-4 | 1 | 50 |
| mycoplasma_genitalium | -12.1 | 0.01 | 0.28 | 5 | 0.18 | 4.7 | 0.0045 | 0.9 | 5 | -10.5 | 4e-4 | 1 | 50 |
| vibrio_cholerae | -18.7 | 0.01 | 0.7 | 5 | 0.15 | 0.3 | 0.025 | 0.5 | 1 | -5 | 4e-4 | 0.3 | 50 |
| neisseria_meningitidis | -17.9 | 0.01 | 0.65 | 5 | 0.05 | 10.9 | 0.01 | 3 | 1 | -3.2 | 4e-4 | 1 | 50 |
| listeria_monocytogenes | -19.7 | 0.01 | 0.25 | 5 | 0.1 | 12.5 | 0.0045 | 0.5 | 1 | -5.4 | 4e-4 | 0.3 | 50 |
| clostridioides_difficile | -15.9 | 0.01 | 0.55 | 5 | 0.02 | 6 | 0.005 | 0.5 | 1 | -8.6 | 4e-4 | 0.3 | 55 |
| bacteroides_fragilis | -15.1 | 0.01 | 0.42 | 5 | 0.004 | 9.9 | 0.0045 | 1.2 | 2 | -10.5 | 4e-4 | 0.65 | 50 |
| campylobacter_jejuni | -13.2 | 0.01 | 0.52 | 5 | 0.12 | 1.415 | 0.015 | 0.5 | 1 | -19 | 4e-4 | 0.9 | 25 |
| enterobacter_cloacae | -17.3 | 0.01 | 0.5 | 5 | 0.04 | 10.5 | 0.0045 | 0.5 | 1 | -2.2 | 4e-4 | 0.3 | 75 |
| yersinia_enterocolitica | -16.6 | 0.01 | 0.45 | 5 | 0.25 | 5.5 | 0.0045 | 0.5 | 1 | -7.6 | 4e-4 | 0.3 | 50 |
| moraxella_catarrhalis | -14.6 | 0.01 | 0.55 | 5 | 0.05 | 10.4 | 0.0045 | 2 | 1 | -12.5 | 4e-4 | 0.6 | 50 |
| treponema_pallidum | -12.7 | 0.01 | 0.18 | 5 | 0.35 | 5.5 | 0.0045 | 0.6 | 1 | -9.1 | 4e-4 | 1 | 50 |
| bordetella_pertussis | -12.1 | 0.01 | 0.42 | 5 | 0.2 | 2.5 | 0.0075 | 0.5 | 1 | -6.5 | 4e-4 | 1 | 50 |
| helicobacter_pylori | -13.2 | 0.01 | 0.2 | 5 | 0.001 | 6.65 | 0.005 | 1.5 | 30 | -500 | 4e-4 | 1 | 50 |
| mdr_mycobacterium_tuberculosis | -16.5 | 0.01 | 0.15 | 5 | 0.0015 | -2 | 6e-4 | 2 | 1 | -37 | 4e-4 | 1 | 50 |
| mycoplasma_pneumoniae | -11.8 | 0.01 | 0.35 | 5 | 0.01 | 0.1 | 0.015 | 0.5 | 1 | -16 | 4e-4 | 1 | 50 |
| legionella_pneumophila | -15.5 | 0.01 | 0.55 | 5 | 0.01 | -3 | 0.0085 | 0.5 | 1 | -7 | 4e-4 | 0.3 | 50 |
| burkholderia_cepacia_complex | -17.7 | 0.01 | 0.45 | 5 | 0.01 | 0.5 | 0.0075 | 0.5 | 1 | -10.5 | 4e-4 | 0.3 | 75 |

### B.4 Drug–Bacteria Potency Matrix

The matrix gives dimensionless baseline activity and the prescribing preference multiplier for 42 bacteria × 62 drugs = 2604 pairs. It lists only non-default pairs. Omitted pairs have potency within 1e-12 of 0 and initiation multiplier within 1e-12 of 1.

See: [§6.5 Drug potency matrix](#65-drug-potency-matrix), [§6.2 Drug selection](#62-drug-selection-choosing-which-antibiotic-to-use).

| Bacteria | Drug | Potency (no R) | Init multiplier |
| --- | ---: | ---: | ---: |
| acinetobacter_baumannii | sulfanilamide | 0.1 | 0.02 |
| acinetobacter_baumannii | penicillin_g | 0.05 | 0.01 |
| acinetobacter_baumannii | ampicillin | 0.05 | 0.01 |
| acinetobacter_baumannii | amoxicillin | 0.05 | 0.01 |
| acinetobacter_baumannii | piperacillin | 0.6 | 1 |
| acinetobacter_baumannii | ticarcillin | 0.5 | 1 |
| acinetobacter_baumannii | cephalexin | 0.05 | 0.3 |
| acinetobacter_baumannii | cefazolin | 0.05 | 0.3 |
| acinetobacter_baumannii | cefuroxime | 0.1 | 0.3 |
| acinetobacter_baumannii | ceftriaxone | 0.1 | 0.2 |
| acinetobacter_baumannii | ceftazidime | 0.6 | 2 |
| acinetobacter_baumannii | cefepime | 0.7 | 2 |
| acinetobacter_baumannii | ceftaroline | 0.1 | 0.002 |
| acinetobacter_baumannii | ceftolozane_tazobactam | 0.1 | 1 |
| acinetobacter_baumannii | cefiderocol | 0.9 | 1 |
| acinetobacter_baumannii | meropenem | 0.85 | 60 |
| acinetobacter_baumannii | imipenem_c | 0.8 | 40 |
| acinetobacter_baumannii | ertapenem | 0.1 | 0.5 |
| acinetobacter_baumannii | aztreonam | 0.1 | 0.003 |
| acinetobacter_baumannii | gentamicin | 0.75 | 10 |
| acinetobacter_baumannii | tobramycin | 0.7 | 10 |
| acinetobacter_baumannii | amikacin | 0.8 | 15 |
| acinetobacter_baumannii | ciprofloxacin | 0.7 | 1 |
| acinetobacter_baumannii | levofloxacin | 0.7 | 1 |
| acinetobacter_baumannii | moxifloxacin | 0.6 | 1 |
| acinetobacter_baumannii | ofloxacin | 0.6 | 1 |
| acinetobacter_baumannii | tetracycline | 0.1 | 0.25 |
| acinetobacter_baumannii | doxycycline | 0.1 | 0.25 |
| acinetobacter_baumannii | minocycline | 0.9 | 0.25 |
| acinetobacter_baumannii | tigecycline | 0.85 | 1 |
| acinetobacter_baumannii | dalbavancin | 0 | 0.5 |
| acinetobacter_baumannii | linezolid | 0 | 0.5 |
| acinetobacter_baumannii | tedizolid | 0 | 0.5 |
| acinetobacter_baumannii | quinu_dalfo | 0 | 0.5 |
| acinetobacter_baumannii | trim_sulf | 0.15 | 0.04 |
| acinetobacter_baumannii | chloramphenicol | 0.15 | 1 |
| acinetobacter_baumannii | nitrofurantoin | 0.1 | 1 |
| acinetobacter_baumannii | furazolidone | 0.1 | 1 |
| acinetobacter_baumannii | rifampicin | 0.1 | 4 |
| acinetobacter_baumannii | amoxicillin_clavulanate | 0.05 | 1 |
| acinetobacter_baumannii | piperacillin_tazobactam | 0.7 | 11 |
| acinetobacter_baumannii | ampicillin_sulbactam | 0.9 | 1 |
| acinetobacter_baumannii | ticarcillin_clavulanate | 0.6 | 3 |
| acinetobacter_baumannii | ceftazidime_avibactam | 0.7 | 0.5 |
| acinetobacter_baumannii | meropenem_vaborbactam | 0.8 | 0.5 |
| acinetobacter_baumannii | colistin | 0.9 | 0.5 |
| acinetobacter_baumannii | aztreonam_avibactam | 0.1 | 0.04 |
| acinetobacter_baumannii | cefixime | 0.1 | 0.2 |
| acinetobacter_baumannii | nalidixic_acid | 0 | 0 |
| citrobacter_spp. | sulfanilamide | 0.5 | 0.02 |
| citrobacter_spp. | penicillin_g | 0.1 | 1 |
| citrobacter_spp. | ampicillin | 0.1 | 1 |
| citrobacter_spp. | amoxicillin | 0.1 | 1 |
| citrobacter_spp. | piperacillin | 0.8 | 1 |
| citrobacter_spp. | ticarcillin | 0.75 | 1 |
| citrobacter_spp. | cephalexin | 0.1 | 0.3 |
| citrobacter_spp. | cefazolin | 0.1 | 0.3 |
| citrobacter_spp. | cefuroxime | 0.8 | 0.3 |
| citrobacter_spp. | ceftriaxone | 0.85 | 0.2 |
| citrobacter_spp. | ceftazidime | 0.8 | 0.2 |
| citrobacter_spp. | cefepime | 0.9 | 0.35 |
| citrobacter_spp. | ceftaroline | 0.8 | 0.002 |
| citrobacter_spp. | ceftolozane_tazobactam | 0.8 | 1 |
| citrobacter_spp. | cefiderocol | 0.8 | 1 |
| citrobacter_spp. | meropenem | 0.95 | 40 |
| citrobacter_spp. | imipenem_c | 0.95 | 0.5 |
| citrobacter_spp. | ertapenem | 0.9 | 30 |
| citrobacter_spp. | aztreonam | 0.85 | 0.003 |
| citrobacter_spp. | gentamicin | 0.85 | 10 |
| citrobacter_spp. | tobramycin | 0.8 | 1 |
| citrobacter_spp. | amikacin | 0.9 | 1 |
| citrobacter_spp. | ciprofloxacin | 0.9 | 1 |
| citrobacter_spp. | levofloxacin | 0.85 | 1 |
| citrobacter_spp. | moxifloxacin | 0.7 | 1 |
| citrobacter_spp. | ofloxacin | 0.8 | 1 |
| citrobacter_spp. | tetracycline | 0.8 | 0.25 |
| citrobacter_spp. | doxycycline | 0.85 | 0.25 |
| citrobacter_spp. | minocycline | 0.85 | 0.25 |
| citrobacter_spp. | tigecycline | 0.85 | 1 |
| citrobacter_spp. | dalbavancin | 0 | 0.5 |
| citrobacter_spp. | linezolid | 0 | 0.5 |
| citrobacter_spp. | tedizolid | 0 | 0.5 |
| citrobacter_spp. | quinu_dalfo | 0 | 0.5 |
| citrobacter_spp. | trim_sulf | 0.9 | 0.04 |
| citrobacter_spp. | chloramphenicol | 0.85 | 1 |
| citrobacter_spp. | nitrofurantoin | 0.8 | 1 |
| citrobacter_spp. | fosfomycin | 0.85 | 1 |
| citrobacter_spp. | furazolidone | 0.1 | 1 |
| citrobacter_spp. | rifampicin | 0.1 | 1 |
| citrobacter_spp. | amoxicillin_clavulanate | 0.1 | 6 |
| citrobacter_spp. | piperacillin_tazobactam | 0.9 | 10 |
| citrobacter_spp. | ampicillin_sulbactam | 0.1 | 1 |
| citrobacter_spp. | ticarcillin_clavulanate | 0.8 | 1 |
| citrobacter_spp. | ceftazidime_avibactam | 0.9 | 0.5 |
| citrobacter_spp. | meropenem_vaborbactam | 0.95 | 0.5 |
| citrobacter_spp. | colistin | 0.7 | 0.5 |
| citrobacter_spp. | aztreonam_avibactam | 1 | 0.003 |
| citrobacter_spp. | cefixime | 0.8 | 0.2 |
| citrobacter_spp. | nalidixic_acid | 0.55 | 0 |
| enterobacter_spp. | sulfanilamide | 0.5 | 0.02 |
| enterobacter_spp. | penicillin_g | 0.1 | 1 |
| enterobacter_spp. | ampicillin | 0.1 | 1 |
| enterobacter_spp. | amoxicillin | 0.1 | 1 |
| enterobacter_spp. | piperacillin | 0.75 | 1 |
| enterobacter_spp. | ticarcillin | 0.7 | 1 |
| enterobacter_spp. | cephalexin | 0.1 | 0.3 |
| enterobacter_spp. | cefazolin | 0.1 | 0.3 |
| enterobacter_spp. | cefuroxime | 0.6 | 0.3 |
| enterobacter_spp. | ceftriaxone | 0.8 | 0.2 |
| enterobacter_spp. | ceftazidime | 0.8 | 0.2 |
| enterobacter_spp. | cefepime | 0.85 | 2.5 |
| enterobacter_spp. | ceftaroline | 0.65 | 0.002 |
| enterobacter_spp. | ceftolozane_tazobactam | 0.8 | 1 |
| enterobacter_spp. | cefiderocol | 0.8 | 1 |
| enterobacter_spp. | meropenem | 0.95 | 50 |
| enterobacter_spp. | imipenem_c | 0.95 | 30 |
| enterobacter_spp. | ertapenem | 0.9 | 30 |
| enterobacter_spp. | aztreonam | 0.8 | 0.003 |
| enterobacter_spp. | gentamicin | 0.85 | 10 |
| enterobacter_spp. | tobramycin | 0.8 | 1 |
| enterobacter_spp. | amikacin | 0.9 | 8 |
| enterobacter_spp. | ciprofloxacin | 0.9 | 1 |
| enterobacter_spp. | levofloxacin | 0.85 | 1 |
| enterobacter_spp. | moxifloxacin | 0.7 | 1 |
| enterobacter_spp. | ofloxacin | 0.8 | 1 |
| enterobacter_spp. | tetracycline | 0.8 | 0.25 |
| enterobacter_spp. | doxycycline | 0.85 | 0.25 |
| enterobacter_spp. | minocycline | 0.85 | 0.25 |
| enterobacter_spp. | tigecycline | 0.8 | 1 |
| enterobacter_spp. | dalbavancin | 0 | 0.5 |
| enterobacter_spp. | linezolid | 0 | 0.5 |
| enterobacter_spp. | tedizolid | 0 | 0.5 |
| enterobacter_spp. | quinu_dalfo | 0 | 0.5 |
| enterobacter_spp. | trim_sulf | 0.85 | 0.04 |
| enterobacter_spp. | chloramphenicol | 0.8 | 1 |
| enterobacter_spp. | nitrofurantoin | 0.7 | 1 |
| enterobacter_spp. | fosfomycin | 0.5 | 1 |
| enterobacter_spp. | furazolidone | 0.1 | 1 |
| enterobacter_spp. | rifampicin | 0.1 | 1 |
| enterobacter_spp. | amoxicillin_clavulanate | 0.7 | 6 |
| enterobacter_spp. | piperacillin_tazobactam | 0.85 | 10 |
| enterobacter_spp. | ampicillin_sulbactam | 0.7 | 1 |
| enterobacter_spp. | ticarcillin_clavulanate | 0.8 | 1 |
| enterobacter_spp. | ceftazidime_avibactam | 0.9 | 0.5 |
| enterobacter_spp. | meropenem_vaborbactam | 0.95 | 0.5 |
| enterobacter_spp. | colistin | 0.7 | 0.5 |
| enterobacter_spp. | aztreonam_avibactam | 1 | 0.003 |
| enterobacter_spp. | cefixime | 0.8 | 0.2 |
| enterobacter_spp. | nalidixic_acid | 0.5 | 0 |
| enterococcus_faecalis | sulfanilamide | 0 | 0.02 |
| enterococcus_faecalis | penicillin_g | 0.8 | 1 |
| enterococcus_faecalis | ampicillin | 0.9 | 6 |
| enterococcus_faecalis | amoxicillin | 0.9 | 1 |
| enterococcus_faecalis | piperacillin | 0.75 | 1 |
| enterococcus_faecalis | ticarcillin | 0.7 | 1 |
| enterococcus_faecalis | cephalexin | 0 | 0.3 |
| enterococcus_faecalis | cefazolin | 0 | 0.3 |
| enterococcus_faecalis | cefuroxime | 0 | 0.3 |
| enterococcus_faecalis | ceftriaxone | 0 | 0.2 |
| enterococcus_faecalis | ceftazidime | 0 | 0.2 |
| enterococcus_faecalis | cefepime | 0 | 0.35 |
| enterococcus_faecalis | ceftaroline | 0.6 | 0.002 |
| enterococcus_faecalis | meropenem | 0.7 | 0.5 |
| enterococcus_faecalis | imipenem_c | 0.85 | 0.5 |
| enterococcus_faecalis | ertapenem | 0 | 0.5 |
| enterococcus_faecalis | aztreonam | 0 | 0.003 |
| enterococcus_faecalis | erythromycin | 0.7 | 1 |
| enterococcus_faecalis | azithromycin | 0.7 | 1 |
| enterococcus_faecalis | clarithromycin | 0.7 | 1 |
| enterococcus_faecalis | gentamicin | 0.1 | 20 |
| enterococcus_faecalis | tobramycin | 0.1 | 1 |
| enterococcus_faecalis | amikacin | 0.1 | 1 |
| enterococcus_faecalis | ciprofloxacin | 0.7 | 1 |
| enterococcus_faecalis | levofloxacin | 0.7 | 1 |
| enterococcus_faecalis | moxifloxacin | 0.7 | 1 |
| enterococcus_faecalis | ofloxacin | 0.7 | 1 |
| enterococcus_faecalis | tetracycline | 0.8 | 0.25 |
| enterococcus_faecalis | doxycycline | 0.8 | 0.25 |
| enterococcus_faecalis | minocycline | 0.85 | 0.25 |
| enterococcus_faecalis | tigecycline | 0.85 | 1 |
| enterococcus_faecalis | vancomycin | 0.95 | 4 |
| enterococcus_faecalis | teicoplanin | 0.9 | 5 |
| enterococcus_faecalis | dalbavancin | 0.9 | 0.5 |
| enterococcus_faecalis | linezolid | 0.9 | 4 |
| enterococcus_faecalis | tedizolid | 0.9 | 0.5 |
| enterococcus_faecalis | daptomycin | 0.8 | 3 |
| enterococcus_faecalis | quinu_dalfo | 0 | 0.5 |
| enterococcus_faecalis | trim_sulf | 0 | 0.04 |
| enterococcus_faecalis | chloramphenicol | 0.8 | 1 |
| enterococcus_faecalis | nitrofurantoin | 0.9 | 20 |
| enterococcus_faecalis | fosfomycin | 0.8 | 15 |
| enterococcus_faecalis | retapamulin | 0.1 | 1 |
| enterococcus_faecalis | fidaxomicin | 0.1 | 1 |
| enterococcus_faecalis | furazolidone | 0.1 | 1 |
| enterococcus_faecalis | rifampicin | 0.2 | 1 |
| enterococcus_faecalis | amoxicillin_clavulanate | 0.9 | 14 |
| enterococcus_faecalis | piperacillin_tazobactam | 0.75 | 1 |
| enterococcus_faecalis | ampicillin_sulbactam | 0.9 | 1 |
| enterococcus_faecalis | ticarcillin_clavulanate | 0.7 | 1 |
| enterococcus_faecalis | ceftazidime_avibactam | 0 | 0.5 |
| enterococcus_faecalis | meropenem_vaborbactam | 0.7 | 0.5 |
| enterococcus_faecalis | colistin | 0 | 0.5 |
| enterococcus_faecalis | aztreonam_avibactam | 0 | 0.003 |
| enterococcus_faecalis | cefixime | 0 | 0.2 |
| enterococcus_faecalis | nalidixic_acid | 0 | 0 |
| enterococcus_faecium | sulfanilamide | 0 | 0.02 |
| enterococcus_faecium | penicillin_g | 0.1 | 1 |
| enterococcus_faecium | ampicillin | 0.85 | 1 |
| enterococcus_faecium | amoxicillin | 0.85 | 1 |
| enterococcus_faecium | piperacillin | 0.1 | 1 |
| enterococcus_faecium | ticarcillin | 0.1 | 1 |
| enterococcus_faecium | cephalexin | 0 | 0.3 |
| enterococcus_faecium | cefazolin | 0 | 0.3 |
| enterococcus_faecium | cefuroxime | 0 | 0.3 |
| enterococcus_faecium | ceftriaxone | 0 | 0.2 |
| enterococcus_faecium | ceftazidime | 0 | 0.2 |
| enterococcus_faecium | cefepime | 0 | 0.35 |
| enterococcus_faecium | ceftaroline | 0.6 | 0.002 |
| enterococcus_faecium | meropenem | 0.1 | 0.5 |
| enterococcus_faecium | imipenem_c | 0.1 | 0.5 |
| enterococcus_faecium | ertapenem | 0 | 0.5 |
| enterococcus_faecium | aztreonam | 0 | 0.003 |
| enterococcus_faecium | erythromycin | 0.7 | 1 |
| enterococcus_faecium | azithromycin | 0.7 | 1 |
| enterococcus_faecium | clarithromycin | 0.7 | 1 |
| enterococcus_faecium | clindamycin | 0.7 | 1 |
| enterococcus_faecium | gentamicin | 0.1 | 1 |
| enterococcus_faecium | tobramycin | 0.1 | 1 |
| enterococcus_faecium | amikacin | 0.1 | 1 |
| enterococcus_faecium | ciprofloxacin | 0.7 | 1 |
| enterococcus_faecium | levofloxacin | 0.7 | 1 |
| enterococcus_faecium | moxifloxacin | 0.7 | 1 |
| enterococcus_faecium | ofloxacin | 0.7 | 1 |
| enterococcus_faecium | tetracycline | 0.8 | 0.25 |
| enterococcus_faecium | doxycycline | 0.8 | 0.25 |
| enterococcus_faecium | minocycline | 0.85 | 0.25 |
| enterococcus_faecium | tigecycline | 0.85 | 1 |
| enterococcus_faecium | vancomycin | 0.9 | 5 |
| enterococcus_faecium | teicoplanin | 0.85 | 5 |
| enterococcus_faecium | dalbavancin | 0.85 | 0.5 |
| enterococcus_faecium | linezolid | 0.9 | 5 |
| enterococcus_faecium | tedizolid | 0.9 | 0.5 |
| enterococcus_faecium | daptomycin | 0.8 | 4 |
| enterococcus_faecium | quinu_dalfo | 0.7 | 0.5 |
| enterococcus_faecium | trim_sulf | 0 | 0.04 |
| enterococcus_faecium | chloramphenicol | 0.7 | 1 |
| enterococcus_faecium | nitrofurantoin | 0.75 | 15 |
| enterococcus_faecium | fosfomycin | 0.7 | 1 |
| enterococcus_faecium | retapamulin | 0.1 | 1 |
| enterococcus_faecium | fidaxomicin | 0.6 | 1 |
| enterococcus_faecium | furazolidone | 0.1 | 1 |
| enterococcus_faecium | rifampicin | 0.2 | 1 |
| enterococcus_faecium | amoxicillin_clavulanate | 0.85 | 1 |
| enterococcus_faecium | piperacillin_tazobactam | 0.1 | 1 |
| enterococcus_faecium | ampicillin_sulbactam | 0.85 | 1 |
| enterococcus_faecium | ticarcillin_clavulanate | 0.1 | 1 |
| enterococcus_faecium | ceftazidime_avibactam | 0 | 0.5 |
| enterococcus_faecium | meropenem_vaborbactam | 0.1 | 0.5 |
| enterococcus_faecium | colistin | 0 | 0.5 |
| enterococcus_faecium | aztreonam_avibactam | 0 | 0.003 |
| enterococcus_faecium | cefixime | 0 | 0.2 |
| enterococcus_faecium | nalidixic_acid | 0 | 0 |
| escherichia_coli | sulfanilamide | 0.5 | 0.02 |
| escherichia_coli | penicillin_g | 0.1 | 1 |
| escherichia_coli | ampicillin | 0.8 | 1 |
| escherichia_coli | amoxicillin | 0.8 | 6 |
| escherichia_coli | piperacillin | 0.85 | 1 |
| escherichia_coli | ticarcillin | 0.8 | 1 |
| escherichia_coli | cephalexin | 0.7 | 0.3 |
| escherichia_coli | cefazolin | 0.75 | 1.5 |
| escherichia_coli | cefuroxime | 0.8 | 0.3 |
| escherichia_coli | ceftriaxone | 0.9 | 1.5 |
| escherichia_coli | ceftazidime | 0.9 | 0.2 |
| escherichia_coli | cefepime | 0.9 | 2 |
| escherichia_coli | ceftaroline | 0.65 | 0.002 |
| escherichia_coli | ceftolozane_tazobactam | 0.8 | 1 |
| escherichia_coli | cefiderocol | 0.8 | 1 |
| escherichia_coli | meropenem | 0.95 | 80 |
| escherichia_coli | imipenem_c | 0.95 | 40 |
| escherichia_coli | ertapenem | 0.95 | 50 |
| escherichia_coli | aztreonam | 0.9 | 0.003 |
| escherichia_coli | gentamicin | 0.9 | 20 |
| escherichia_coli | tobramycin | 0.85 | 8 |
| escherichia_coli | amikacin | 0.9 | 12 |
| escherichia_coli | ciprofloxacin | 0.95 | 5 |
| escherichia_coli | levofloxacin | 0.9 | 2.5 |
| escherichia_coli | moxifloxacin | 0.8 | 1 |
| escherichia_coli | ofloxacin | 0.9 | 3 |
| escherichia_coli | tetracycline | 0.8 | 0.25 |
| escherichia_coli | doxycycline | 0.8 | 2.5 |
| escherichia_coli | minocycline | 0.85 | 0.25 |
| escherichia_coli | tigecycline | 0.9 | 1 |
| escherichia_coli | dalbavancin | 0 | 0.5 |
| escherichia_coli | linezolid | 0 | 0.5 |
| escherichia_coli | tedizolid | 0 | 0.5 |
| escherichia_coli | quinu_dalfo | 0 | 0.5 |
| escherichia_coli | trim_sulf | 0.9 | 0.06 |
| escherichia_coli | chloramphenicol | 0.85 | 1 |
| escherichia_coli | nitrofurantoin | 0.95 | 40 |
| escherichia_coli | fosfomycin | 0.9 | 20 |
| escherichia_coli | furazolidone | 0.7 | 1 |
| escherichia_coli | rifampicin | 0.1 | 1 |
| escherichia_coli | amoxicillin_clavulanate | 0.9 | 14 |
| escherichia_coli | piperacillin_tazobactam | 0.97 | 12 |
| escherichia_coli | ampicillin_sulbactam | 0.9 | 1 |
| escherichia_coli | ticarcillin_clavulanate | 0.9 | 3 |
| escherichia_coli | ceftazidime_avibactam | 0.95 | 0.5 |
| escherichia_coli | meropenem_vaborbactam | 0.95 | 0.5 |
| escherichia_coli | colistin | 0.7 | 0.5 |
| escherichia_coli | aztreonam_avibactam | 1 | 0.003 |
| escherichia_coli | cefixime | 0.8 | 0.2 |
| escherichia_coli | nalidixic_acid | 0.65 | 0 |
| klebsiella_pneumoniae | sulfanilamide | 0.5 | 0.02 |
| klebsiella_pneumoniae | penicillin_g | 0.1 | 1 |
| klebsiella_pneumoniae | ampicillin | 0.1 | 1 |
| klebsiella_pneumoniae | amoxicillin | 0.1 | 1 |
| klebsiella_pneumoniae | piperacillin | 0.8 | 1 |
| klebsiella_pneumoniae | ticarcillin | 0.1 | 1 |
| klebsiella_pneumoniae | cephalexin | 0.5 | 0.3 |
| klebsiella_pneumoniae | cefazolin | 0.5 | 1.5 |
| klebsiella_pneumoniae | cefuroxime | 0.7 | 0.3 |
| klebsiella_pneumoniae | ceftriaxone | 0.9 | 1.5 |
| klebsiella_pneumoniae | ceftazidime | 0.85 | 0.2 |
| klebsiella_pneumoniae | cefepime | 0.92 | 2 |
| klebsiella_pneumoniae | ceftaroline | 0.55 | 0.002 |
| klebsiella_pneumoniae | ceftolozane_tazobactam | 0.8 | 1 |
| klebsiella_pneumoniae | cefiderocol | 0.8 | 1 |
| klebsiella_pneumoniae | meropenem | 0.94 | 80 |
| klebsiella_pneumoniae | imipenem_c | 0.95 | 40 |
| klebsiella_pneumoniae | ertapenem | 0.94 | 50 |
| klebsiella_pneumoniae | aztreonam | 0.85 | 0.005 |
| klebsiella_pneumoniae | gentamicin | 0.9 | 15 |
| klebsiella_pneumoniae | tobramycin | 0.85 | 8 |
| klebsiella_pneumoniae | amikacin | 0.9 | 12 |
| klebsiella_pneumoniae | ciprofloxacin | 0.9 | 4 |
| klebsiella_pneumoniae | levofloxacin | 0.85 | 1 |
| klebsiella_pneumoniae | moxifloxacin | 0.7 | 1 |
| klebsiella_pneumoniae | ofloxacin | 0.8 | 1 |
| klebsiella_pneumoniae | tetracycline | 0.8 | 0.25 |
| klebsiella_pneumoniae | doxycycline | 0.8 | 0.25 |
| klebsiella_pneumoniae | minocycline | 0.85 | 0.25 |
| klebsiella_pneumoniae | tigecycline | 0.85 | 1 |
| klebsiella_pneumoniae | dalbavancin | 0 | 0.5 |
| klebsiella_pneumoniae | linezolid | 0 | 0.5 |
| klebsiella_pneumoniae | tedizolid | 0 | 0.5 |
| klebsiella_pneumoniae | quinu_dalfo | 0 | 0.5 |
| klebsiella_pneumoniae | trim_sulf | 0.9 | 0.04 |
| klebsiella_pneumoniae | chloramphenicol | 0.85 | 1 |
| klebsiella_pneumoniae | nitrofurantoin | 0.5 | 25 |
| klebsiella_pneumoniae | fosfomycin | 0.55 | 10 |
| klebsiella_pneumoniae | furazolidone | 0.1 | 1 |
| klebsiella_pneumoniae | rifampicin | 0.1 | 1 |
| klebsiella_pneumoniae | amoxicillin_clavulanate | 0.85 | 14 |
| klebsiella_pneumoniae | piperacillin_tazobactam | 0.92 | 12 |
| klebsiella_pneumoniae | ampicillin_sulbactam | 0.75 | 4.5 |
| klebsiella_pneumoniae | ticarcillin_clavulanate | 0.75 | 3 |
| klebsiella_pneumoniae | ceftazidime_avibactam | 0.95 | 0.5 |
| klebsiella_pneumoniae | meropenem_vaborbactam | 0.95 | 0.5 |
| klebsiella_pneumoniae | colistin | 0.7 | 0.5 |
| klebsiella_pneumoniae | aztreonam_avibactam | 1 | 0.005 |
| klebsiella_pneumoniae | cefixime | 0.8 | 0.2 |
| klebsiella_pneumoniae | nalidixic_acid | 0.55 | 0 |
| morganella_spp. | sulfanilamide | 0.1 | 0.02 |
| morganella_spp. | piperacillin | 0.75 | 1 |
| morganella_spp. | ticarcillin | 0.7 | 1 |
| morganella_spp. | cephalexin | 0 | 0.3 |
| morganella_spp. | cefazolin | 0 | 0.3 |
| morganella_spp. | cefuroxime | 0 | 0.3 |
| morganella_spp. | ceftriaxone | 0.8 | 0.2 |
| morganella_spp. | ceftazidime | 0.8 | 0.2 |
| morganella_spp. | cefepime | 0.85 | 0.35 |
| morganella_spp. | ceftaroline | 0.75 | 0.002 |
| morganella_spp. | ceftolozane_tazobactam | 0.8 | 1 |
| morganella_spp. | cefiderocol | 0.8 | 1 |
| morganella_spp. | meropenem | 0.95 | 40 |
| morganella_spp. | imipenem_c | 0.5 | 0.5 |
| morganella_spp. | ertapenem | 0.9 | 0.5 |
| morganella_spp. | aztreonam | 0.8 | 0.003 |
| morganella_spp. | gentamicin | 0.85 | 10 |
| morganella_spp. | tobramycin | 0.8 | 1 |
| morganella_spp. | amikacin | 0.9 | 1 |
| morganella_spp. | ciprofloxacin | 0.9 | 1 |
| morganella_spp. | levofloxacin | 0.85 | 1 |
| morganella_spp. | moxifloxacin | 0.7 | 1 |
| morganella_spp. | ofloxacin | 0.8 | 1 |
| morganella_spp. | tetracycline | 0.1 | 0.25 |
| morganella_spp. | doxycycline | 0.1 | 0.25 |
| morganella_spp. | minocycline | 0.1 | 0.25 |
| morganella_spp. | tigecycline | 0.1 | 1 |
| morganella_spp. | dalbavancin | 0 | 0.5 |
| morganella_spp. | linezolid | 0 | 0.5 |
| morganella_spp. | tedizolid | 0 | 0.5 |
| morganella_spp. | quinu_dalfo | 0 | 0.5 |
| morganella_spp. | trim_sulf | 0.8 | 0.04 |
| morganella_spp. | chloramphenicol | 0.85 | 1 |
| morganella_spp. | furazolidone | 0.1 | 1 |
| morganella_spp. | amoxicillin_clavulanate | 0 | 6 |
| morganella_spp. | piperacillin_tazobactam | 0.85 | 10 |
| morganella_spp. | ticarcillin_clavulanate | 0.8 | 1 |
| morganella_spp. | ceftazidime_avibactam | 0.9 | 0.5 |
| morganella_spp. | meropenem_vaborbactam | 0.95 | 0.5 |
| morganella_spp. | colistin | 0 | 0.5 |
| morganella_spp. | aztreonam_avibactam | 1 | 0.003 |
| morganella_spp. | cefixime | 0.8 | 0.2 |
| morganella_spp. | nalidixic_acid | 0.55 | 0 |
| proteus_spp. | sulfanilamide | 0.5 | 0.02 |
| proteus_spp. | ampicillin | 0.8 | 1 |
| proteus_spp. | amoxicillin | 0.8 | 1 |
| proteus_spp. | piperacillin | 0.85 | 1 |
| proteus_spp. | ticarcillin | 0.8 | 1 |
| proteus_spp. | cephalexin | 0.7 | 0.3 |
| proteus_spp. | cefazolin | 0.75 | 0.3 |
| proteus_spp. | cefuroxime | 0.8 | 0.3 |
| proteus_spp. | ceftriaxone | 0.95 | 0.2 |
| proteus_spp. | ceftazidime | 0.9 | 0.2 |
| proteus_spp. | cefepime | 0.9 | 0.35 |
| proteus_spp. | ceftaroline | 0.5 | 0.002 |
| proteus_spp. | ceftolozane_tazobactam | 0.8 | 1 |
| proteus_spp. | cefiderocol | 0.8 | 1 |
| proteus_spp. | meropenem | 0.95 | 40 |
| proteus_spp. | imipenem_c | 0.95 | 0.5 |
| proteus_spp. | ertapenem | 0.95 | 30 |
| proteus_spp. | aztreonam | 0.9 | 0.003 |
| proteus_spp. | gentamicin | 0.8 | 10 |
| proteus_spp. | tobramycin | 0.75 | 1 |
| proteus_spp. | amikacin | 0.85 | 1 |
| proteus_spp. | ciprofloxacin | 0.9 | 4 |
| proteus_spp. | levofloxacin | 0.85 | 1 |
| proteus_spp. | moxifloxacin | 0.7 | 1 |
| proteus_spp. | ofloxacin | 0.8 | 1 |
| proteus_spp. | tetracycline | 0.1 | 0.25 |
| proteus_spp. | doxycycline | 0.1 | 0.25 |
| proteus_spp. | minocycline | 0.1 | 0.25 |
| proteus_spp. | dalbavancin | 0 | 0.5 |
| proteus_spp. | linezolid | 0 | 0.5 |
| proteus_spp. | tedizolid | 0 | 0.5 |
| proteus_spp. | quinu_dalfo | 0 | 0.5 |
| proteus_spp. | trim_sulf | 0.9 | 0.04 |
| proteus_spp. | chloramphenicol | 0.85 | 1 |
| proteus_spp. | nitrofurantoin | 0 | 0.05 |
| proteus_spp. | fosfomycin | 0.6 | 1 |
| proteus_spp. | furazolidone | 0.1 | 1 |
| proteus_spp. | amoxicillin_clavulanate | 0.9 | 14 |
| proteus_spp. | piperacillin_tazobactam | 0.95 | 10 |
| proteus_spp. | ampicillin_sulbactam | 0.9 | 1 |
| proteus_spp. | ticarcillin_clavulanate | 0.9 | 3 |
| proteus_spp. | ceftazidime_avibactam | 0.95 | 0.5 |
| proteus_spp. | meropenem_vaborbactam | 0.95 | 0.5 |
| proteus_spp. | colistin | 0 | 0.5 |
| proteus_spp. | aztreonam_avibactam | 1 | 0.003 |
| proteus_spp. | cefixime | 0.8 | 0.2 |
| proteus_spp. | nalidixic_acid | 0.6 | 0 |
| serratia_spp. | sulfanilamide | 0.5 | 0.02 |
| serratia_spp. | penicillin_g | 0.1 | 1 |
| serratia_spp. | ampicillin | 0.1 | 1 |
| serratia_spp. | amoxicillin | 0.1 | 1 |
| serratia_spp. | piperacillin | 0.75 | 1 |
| serratia_spp. | ticarcillin | 0.7 | 1 |
| serratia_spp. | cephalexin | 0.1 | 0.3 |
| serratia_spp. | cefazolin | 0.1 | 0.3 |
| serratia_spp. | cefuroxime | 0.1 | 0.3 |
| serratia_spp. | ceftriaxone | 0.8 | 0.2 |
| serratia_spp. | ceftazidime | 0.85 | 0.2 |
| serratia_spp. | cefepime | 0.85 | 0.35 |
| serratia_spp. | ceftaroline | 0.1 | 0.002 |
| serratia_spp. | ceftolozane_tazobactam | 0.8 | 1 |
| serratia_spp. | cefiderocol | 0.8 | 1 |
| serratia_spp. | meropenem | 0.95 | 40 |
| serratia_spp. | imipenem_c | 0.95 | 0.5 |
| serratia_spp. | ertapenem | 0.9 | 30 |
| serratia_spp. | aztreonam | 0.85 | 0.003 |
| serratia_spp. | gentamicin | 0.85 | 10 |
| serratia_spp. | tobramycin | 0.8 | 1 |
| serratia_spp. | amikacin | 0.9 | 8 |
| serratia_spp. | ciprofloxacin | 0.85 | 1 |
| serratia_spp. | levofloxacin | 0.8 | 1 |
| serratia_spp. | moxifloxacin | 0.7 | 1 |
| serratia_spp. | ofloxacin | 0.75 | 1 |
| serratia_spp. | tetracycline | 0.1 | 0.25 |
| serratia_spp. | doxycycline | 0.1 | 0.25 |
| serratia_spp. | minocycline | 0.85 | 0.25 |
| serratia_spp. | tigecycline | 0.7 | 1 |
| serratia_spp. | dalbavancin | 0 | 0.5 |
| serratia_spp. | linezolid | 0 | 0.5 |
| serratia_spp. | tedizolid | 0 | 0.5 |
| serratia_spp. | quinu_dalfo | 0 | 0.5 |
| serratia_spp. | trim_sulf | 0.85 | 0.04 |
| serratia_spp. | chloramphenicol | 0.8 | 1 |
| serratia_spp. | fosfomycin | 0.4 | 1 |
| serratia_spp. | furazolidone | 0.1 | 1 |
| serratia_spp. | rifampicin | 0.1 | 1 |
| serratia_spp. | amoxicillin_clavulanate | 0.1 | 6 |
| serratia_spp. | piperacillin_tazobactam | 0.85 | 10 |
| serratia_spp. | ampicillin_sulbactam | 0.1 | 1 |
| serratia_spp. | ticarcillin_clavulanate | 0.75 | 1 |
| serratia_spp. | ceftazidime_avibactam | 0.9 | 0.5 |
| serratia_spp. | meropenem_vaborbactam | 0.95 | 0.5 |
| serratia_spp. | colistin | 0 | 0.5 |
| serratia_spp. | aztreonam_avibactam | 1 | 0.003 |
| serratia_spp. | cefixime | 0.8 | 0.2 |
| serratia_spp. | nalidixic_acid | 0.5 | 0 |
| p_stuartii | sulfanilamide | 0.1 | 0.02 |
| p_stuartii | penicillin_g | 0.05 | 1 |
| p_stuartii | ampicillin | 0.05 | 1 |
| p_stuartii | amoxicillin | 0.05 | 1 |
| p_stuartii | piperacillin | 0.75 | 1 |
| p_stuartii | ticarcillin | 0.65 | 1 |
| p_stuartii | cephalexin | 0.1 | 0.3 |
| p_stuartii | cefazolin | 0.1 | 0.3 |
| p_stuartii | cefuroxime | 0.75 | 0.3 |
| p_stuartii | ceftriaxone | 0.85 | 0.2 |
| p_stuartii | ceftazidime | 0.75 | 0.2 |
| p_stuartii | cefepime | 0.85 | 0.35 |
| p_stuartii | ceftaroline | 0.1 | 0.002 |
| p_stuartii | ceftolozane_tazobactam | 0.8 | 1 |
| p_stuartii | cefiderocol | 0.8 | 1 |
| p_stuartii | meropenem | 0.9 | 0.5 |
| p_stuartii | imipenem_c | 0.9 | 0.5 |
| p_stuartii | ertapenem | 0.85 | 0.5 |
| p_stuartii | aztreonam | 0.85 | 0.003 |
| p_stuartii | gentamicin | 0.1 | 1 |
| p_stuartii | tobramycin | 0.1 | 1 |
| p_stuartii | amikacin | 0.9 | 1 |
| p_stuartii | ciprofloxacin | 0.55 | 1 |
| p_stuartii | levofloxacin | 0.6 | 1 |
| p_stuartii | moxifloxacin | 0.6 | 1 |
| p_stuartii | ofloxacin | 0.55 | 1 |
| p_stuartii | tetracycline | 0.1 | 0.25 |
| p_stuartii | doxycycline | 0.1 | 0.25 |
| p_stuartii | minocycline | 0.1 | 0.25 |
| p_stuartii | tigecycline | 0.1 | 1 |
| p_stuartii | dalbavancin | 0 | 0.5 |
| p_stuartii | linezolid | 0 | 0.5 |
| p_stuartii | tedizolid | 0 | 0.5 |
| p_stuartii | quinu_dalfo | 0 | 0.5 |
| p_stuartii | trim_sulf | 0.3 | 0.04 |
| p_stuartii | chloramphenicol | 0.25 | 1 |
| p_stuartii | fosfomycin | 0.1 | 1 |
| p_stuartii | furazolidone | 0.05 | 1 |
| p_stuartii | rifampicin | 0.1 | 1 |
| p_stuartii | amoxicillin_clavulanate | 0.1 | 1 |
| p_stuartii | piperacillin_tazobactam | 0.75 | 1 |
| p_stuartii | ampicillin_sulbactam | 0.1 | 1 |
| p_stuartii | ticarcillin_clavulanate | 0.65 | 1 |
| p_stuartii | ceftazidime_avibactam | 0.9 | 0.5 |
| p_stuartii | meropenem_vaborbactam | 0.95 | 0.5 |
| p_stuartii | colistin | 0 | 0.5 |
| p_stuartii | aztreonam_avibactam | 1 | 0.003 |
| p_stuartii | cefixime | 0.8 | 0.2 |
| p_stuartii | nalidixic_acid | 0.45 | 0 |
| pseudomonas_aeruginosa | sulfanilamide | 0.1 | 0.02 |
| pseudomonas_aeruginosa | penicillin_g | 0.05 | 0.01 |
| pseudomonas_aeruginosa | ampicillin | 0.05 | 0.01 |
| pseudomonas_aeruginosa | amoxicillin | 0.05 | 0.01 |
| pseudomonas_aeruginosa | piperacillin | 0.8 | 1 |
| pseudomonas_aeruginosa | ticarcillin | 0.7 | 1 |
| pseudomonas_aeruginosa | cephalexin | 0.05 | 0.3 |
| pseudomonas_aeruginosa | cefazolin | 0.05 | 0.3 |
| pseudomonas_aeruginosa | cefuroxime | 0.1 | 0.3 |
| pseudomonas_aeruginosa | ceftriaxone | 0.1 | 0.2 |
| pseudomonas_aeruginosa | ceftazidime | 0.85 | 3 |
| pseudomonas_aeruginosa | cefepime | 0.9 | 3 |
| pseudomonas_aeruginosa | ceftaroline | 0.1 | 0.002 |
| pseudomonas_aeruginosa | ceftolozane_tazobactam | 0.95 | 1 |
| pseudomonas_aeruginosa | cefiderocol | 0.9 | 1 |
| pseudomonas_aeruginosa | meropenem | 0.9 | 50 |
| pseudomonas_aeruginosa | imipenem_c | 0.85 | 30 |
| pseudomonas_aeruginosa | ertapenem | 0.1 | 0.5 |
| pseudomonas_aeruginosa | aztreonam | 0.8 | 0.05 |
| pseudomonas_aeruginosa | gentamicin | 0.85 | 12 |
| pseudomonas_aeruginosa | tobramycin | 0.9 | 15 |
| pseudomonas_aeruginosa | amikacin | 0.9 | 15 |
| pseudomonas_aeruginosa | ciprofloxacin | 0.9 | 5 |
| pseudomonas_aeruginosa | levofloxacin | 0.8 | 1 |
| pseudomonas_aeruginosa | moxifloxacin | 0.5 | 1 |
| pseudomonas_aeruginosa | ofloxacin | 0.7 | 1 |
| pseudomonas_aeruginosa | tetracycline | 0.1 | 0.25 |
| pseudomonas_aeruginosa | doxycycline | 0.1 | 0.25 |
| pseudomonas_aeruginosa | minocycline | 0.1 | 0.25 |
| pseudomonas_aeruginosa | tigecycline | 0.1 | 1 |
| pseudomonas_aeruginosa | dalbavancin | 0 | 0.5 |
| pseudomonas_aeruginosa | linezolid | 0 | 0.5 |
| pseudomonas_aeruginosa | tedizolid | 0 | 0.5 |
| pseudomonas_aeruginosa | quinu_dalfo | 0 | 0.5 |
| pseudomonas_aeruginosa | trim_sulf | 0.1 | 0.04 |
| pseudomonas_aeruginosa | chloramphenicol | 0.1 | 1 |
| pseudomonas_aeruginosa | nitrofurantoin | 0 | 0.01 |
| pseudomonas_aeruginosa | fosfomycin | 0.6 | 0.05 |
| pseudomonas_aeruginosa | furazolidone | 0.05 | 1 |
| pseudomonas_aeruginosa | rifampicin | 0.1 | 1 |
| pseudomonas_aeruginosa | amoxicillin_clavulanate | 0.05 | 1 |
| pseudomonas_aeruginosa | piperacillin_tazobactam | 0.9 | 12 |
| pseudomonas_aeruginosa | ampicillin_sulbactam | 0.05 | 1 |
| pseudomonas_aeruginosa | ticarcillin_clavulanate | 0.8 | 3 |
| pseudomonas_aeruginosa | ceftazidime_avibactam | 0.95 | 0.5 |
| pseudomonas_aeruginosa | meropenem_vaborbactam | 0.9 | 0.5 |
| pseudomonas_aeruginosa | colistin | 0.85 | 0.02 |
| pseudomonas_aeruginosa | aztreonam_avibactam | 0.9 | 0.04 |
| pseudomonas_aeruginosa | cefixime | 0.1 | 0.2 |
| pseudomonas_aeruginosa | nalidixic_acid | 0 | 0 |
| stenotrophomonas_maltophilia | sulfanilamide | 0.6 | 0.02 |
| stenotrophomonas_maltophilia | penicillin_g | 0.02 | 0.05 |
| stenotrophomonas_maltophilia | ampicillin | 0.02 | 0.05 |
| stenotrophomonas_maltophilia | amoxicillin | 0.02 | 0.05 |
| stenotrophomonas_maltophilia | piperacillin | 0.02 | 1 |
| stenotrophomonas_maltophilia | ticarcillin | 0.02 | 1 |
| stenotrophomonas_maltophilia | cephalexin | 0.02 | 0.3 |
| stenotrophomonas_maltophilia | cefazolin | 0.02 | 0.3 |
| stenotrophomonas_maltophilia | cefuroxime | 0.02 | 0.3 |
| stenotrophomonas_maltophilia | ceftriaxone | 0.05 | 0.2 |
| stenotrophomonas_maltophilia | ceftazidime | 0.15 | 0.2 |
| stenotrophomonas_maltophilia | cefepime | 0.05 | 0.35 |
| stenotrophomonas_maltophilia | ceftaroline | 0.02 | 0.002 |
| stenotrophomonas_maltophilia | ceftolozane_tazobactam | 0.05 | 1 |
| stenotrophomonas_maltophilia | cefiderocol | 0.95 | 1 |
| stenotrophomonas_maltophilia | meropenem | 0.01 | 0.01 |
| stenotrophomonas_maltophilia | imipenem_c | 0.05 | 0.01 |
| stenotrophomonas_maltophilia | ertapenem | 0.01 | 1 |
| stenotrophomonas_maltophilia | aztreonam | 0.05 | 0.003 |
| stenotrophomonas_maltophilia | erythromycin | 0 | 0.05 |
| stenotrophomonas_maltophilia | azithromycin | 0 | 0.05 |
| stenotrophomonas_maltophilia | clarithromycin | 0 | 0.05 |
| stenotrophomonas_maltophilia | gentamicin | 0.05 | 1 |
| stenotrophomonas_maltophilia | tobramycin | 0.05 | 1 |
| stenotrophomonas_maltophilia | amikacin | 0.05 | 1 |
| stenotrophomonas_maltophilia | ciprofloxacin | 0.65 | 1 |
| stenotrophomonas_maltophilia | levofloxacin | 0.85 | 3.5 |
| stenotrophomonas_maltophilia | moxifloxacin | 0.8 | 1 |
| stenotrophomonas_maltophilia | ofloxacin | 0.65 | 1 |
| stenotrophomonas_maltophilia | tetracycline | 0.35 | 0.25 |
| stenotrophomonas_maltophilia | doxycycline | 0.85 | 4.5 |
| stenotrophomonas_maltophilia | minocycline | 0.95 | 6 |
| stenotrophomonas_maltophilia | tigecycline | 0.85 | 1 |
| stenotrophomonas_maltophilia | dalbavancin | 0 | 0.5 |
| stenotrophomonas_maltophilia | linezolid | 0 | 0.5 |
| stenotrophomonas_maltophilia | tedizolid | 0 | 0.5 |
| stenotrophomonas_maltophilia | quinu_dalfo | 0 | 0.5 |
| stenotrophomonas_maltophilia | trim_sulf | 1 | 5 |
| stenotrophomonas_maltophilia | chloramphenicol | 0.4 | 1 |
| stenotrophomonas_maltophilia | fosfomycin | 0.2 | 1 |
| stenotrophomonas_maltophilia | rifampicin | 0.2 | 1 |
| stenotrophomonas_maltophilia | amoxicillin_clavulanate | 0.02 | 0.05 |
| stenotrophomonas_maltophilia | piperacillin_tazobactam | 0.05 | 0.05 |
| stenotrophomonas_maltophilia | ampicillin_sulbactam | 0.02 | 1 |
| stenotrophomonas_maltophilia | ticarcillin_clavulanate | 0.65 | 1 |
| stenotrophomonas_maltophilia | ceftazidime_avibactam | 0.05 | 0.5 |
| stenotrophomonas_maltophilia | meropenem_vaborbactam | 0.05 | 0.5 |
| stenotrophomonas_maltophilia | colistin | 0 | 0.5 |
| stenotrophomonas_maltophilia | aztreonam_avibactam | 0.95 | 0.003 |
| stenotrophomonas_maltophilia | cefixime | 0.02 | 0.2 |
| stenotrophomonas_maltophilia | nalidixic_acid | 0 | 0 |
| staphylococcus_aureus | sulfanilamide | 0.1 | 0.02 |
| staphylococcus_aureus | penicillin_g | 0.95 | 1 |
| staphylococcus_aureus | ampicillin | 0.9 | 1 |
| staphylococcus_aureus | amoxicillin | 0.9 | 6 |
| staphylococcus_aureus | piperacillin | 0.7 | 1 |
| staphylococcus_aureus | ticarcillin | 0.6 | 1 |
| staphylococcus_aureus | cephalexin | 0.8 | 5 |
| staphylococcus_aureus | cefazolin | 0.95 | 5 |
| staphylococcus_aureus | cefuroxime | 0.7 | 3 |
| staphylococcus_aureus | ceftriaxone | 0.7 | 0.2 |
| staphylococcus_aureus | ceftazidime | 0.5 | 0.2 |
| staphylococcus_aureus | cefepime | 0.6 | 0.35 |
| staphylococcus_aureus | ceftaroline | 0.95 | 0.005 |
| staphylococcus_aureus | ceftolozane_tazobactam | 0.1 | 1 |
| staphylococcus_aureus | meropenem | 0.7 | 0.5 |
| staphylococcus_aureus | imipenem_c | 0.7 | 0.5 |
| staphylococcus_aureus | ertapenem | 0.7 | 0.5 |
| staphylococcus_aureus | aztreonam | 0 | 0.003 |
| staphylococcus_aureus | erythromycin | 0.8 | 1 |
| staphylococcus_aureus | azithromycin | 0.8 | 1 |
| staphylococcus_aureus | clarithromycin | 0.8 | 1 |
| staphylococcus_aureus | clindamycin | 0.8 | 1 |
| staphylococcus_aureus | gentamicin | 0.7 | 15 |
| staphylococcus_aureus | tobramycin | 0.7 | 1 |
| staphylococcus_aureus | amikacin | 0.7 | 1 |
| staphylococcus_aureus | ciprofloxacin | 0.7 | 2 |
| staphylococcus_aureus | levofloxacin | 0.7 | 1 |
| staphylococcus_aureus | moxifloxacin | 0.8 | 1 |
| staphylococcus_aureus | ofloxacin | 0.7 | 1 |
| staphylococcus_aureus | tetracycline | 0.8 | 0.25 |
| staphylococcus_aureus | doxycycline | 0.85 | 0.25 |
| staphylococcus_aureus | minocycline | 0.85 | 0.25 |
| staphylococcus_aureus | tigecycline | 0.85 | 1 |
| staphylococcus_aureus | vancomycin | 0.95 | 5 |
| staphylococcus_aureus | teicoplanin | 0.9 | 4 |
| staphylococcus_aureus | dalbavancin | 0.9 | 0.5 |
| staphylococcus_aureus | linezolid | 0.9 | 7 |
| staphylococcus_aureus | tedizolid | 0.9 | 0.5 |
| staphylococcus_aureus | daptomycin | 0.95 | 4 |
| staphylococcus_aureus | quinu_dalfo | 0.85 | 0.5 |
| staphylococcus_aureus | trim_sulf | 0.7 | 0.04 |
| staphylococcus_aureus | chloramphenicol | 0.8 | 1 |
| staphylococcus_aureus | nitrofurantoin | 0.8 | 8 |
| staphylococcus_aureus | fosfomycin | 0.65 | 6 |
| staphylococcus_aureus | retapamulin | 0.9 | 1 |
| staphylococcus_aureus | fusidic_a | 0.85 | 1 |
| staphylococcus_aureus | fidaxomicin | 0.1 | 1 |
| staphylococcus_aureus | furazolidone | 0.1 | 1 |
| staphylococcus_aureus | rifampicin | 0.85 | 3.5 |
| staphylococcus_aureus | amoxicillin_clavulanate | 0.9 | 14 |
| staphylococcus_aureus | piperacillin_tazobactam | 0.7 | 1 |
| staphylococcus_aureus | ampicillin_sulbactam | 0.9 | 1 |
| staphylococcus_aureus | ticarcillin_clavulanate | 0.6 | 1 |
| staphylococcus_aureus | ceftazidime_avibactam | 0.5 | 0.5 |
| staphylococcus_aureus | meropenem_vaborbactam | 0.7 | 0.5 |
| staphylococcus_aureus | colistin | 0 | 0.5 |
| staphylococcus_aureus | flucloxacillin | 0.95 | 4 |
| staphylococcus_aureus | aztreonam_avibactam | 0 | 0.003 |
| staphylococcus_aureus | cefixime | 0 | 0.2 |
| staphylococcus_aureus | nalidixic_acid | 0 | 0 |
| staphylococcus_epidermidis | sulfanilamide | 0.1 | 0.02 |
| staphylococcus_epidermidis | penicillin_g | 0.95 | 1 |
| staphylococcus_epidermidis | ampicillin | 0.9 | 1 |
| staphylococcus_epidermidis | amoxicillin | 0.9 | 6 |
| staphylococcus_epidermidis | piperacillin | 0.7 | 1 |
| staphylococcus_epidermidis | ticarcillin | 0.6 | 1 |
| staphylococcus_epidermidis | cephalexin | 0.8 | 0.3 |
| staphylococcus_epidermidis | cefazolin | 0.95 | 0.3 |
| staphylococcus_epidermidis | cefuroxime | 0.7 | 0.3 |
| staphylococcus_epidermidis | ceftriaxone | 0.7 | 0.2 |
| staphylococcus_epidermidis | ceftazidime | 0.5 | 0.2 |
| staphylococcus_epidermidis | cefepime | 0.6 | 0.35 |
| staphylococcus_epidermidis | ceftaroline | 0.9 | 0.005 |
| staphylococcus_epidermidis | ceftolozane_tazobactam | 0.1 | 1 |
| staphylococcus_epidermidis | meropenem | 0.7 | 0.5 |
| staphylococcus_epidermidis | imipenem_c | 0.7 | 0.5 |
| staphylococcus_epidermidis | ertapenem | 0.7 | 0.5 |
| staphylococcus_epidermidis | aztreonam | 0 | 0.003 |
| staphylococcus_epidermidis | erythromycin | 0.8 | 1 |
| staphylococcus_epidermidis | azithromycin | 0.8 | 1 |
| staphylococcus_epidermidis | clarithromycin | 0.8 | 1 |
| staphylococcus_epidermidis | clindamycin | 0.8 | 1 |
| staphylococcus_epidermidis | gentamicin | 0.7 | 1 |
| staphylococcus_epidermidis | tobramycin | 0.65 | 1 |
| staphylococcus_epidermidis | amikacin | 0.7 | 1 |
| staphylococcus_epidermidis | ciprofloxacin | 0.7 | 1 |
| staphylococcus_epidermidis | levofloxacin | 0.7 | 1 |
| staphylococcus_epidermidis | moxifloxacin | 0.8 | 1 |
| staphylococcus_epidermidis | ofloxacin | 0.7 | 1 |
| staphylococcus_epidermidis | tetracycline | 0.8 | 0.25 |
| staphylococcus_epidermidis | doxycycline | 0.85 | 0.25 |
| staphylococcus_epidermidis | minocycline | 0.85 | 0.25 |
| staphylococcus_epidermidis | tigecycline | 0.85 | 1 |
| staphylococcus_epidermidis | vancomycin | 1 | 4 |
| staphylococcus_epidermidis | teicoplanin | 0.95 | 4 |
| staphylococcus_epidermidis | dalbavancin | 0.95 | 0.5 |
| staphylococcus_epidermidis | linezolid | 0.95 | 5 |
| staphylococcus_epidermidis | tedizolid | 0.95 | 0.5 |
| staphylococcus_epidermidis | daptomycin | 0.9 | 3 |
| staphylococcus_epidermidis | quinu_dalfo | 0.9 | 4 |
| staphylococcus_epidermidis | trim_sulf | 0.75 | 1.2 |
| staphylococcus_epidermidis | chloramphenicol | 0.6 | 1 |
| staphylococcus_epidermidis | nitrofurantoin | 0.75 | 8 |
| staphylococcus_epidermidis | fosfomycin | 0.55 | 6 |
| staphylococcus_epidermidis | retapamulin | 0.8 | 1 |
| staphylococcus_epidermidis | fusidic_a | 0.85 | 1 |
| staphylococcus_epidermidis | fidaxomicin | 0.1 | 1 |
| staphylococcus_epidermidis | furazolidone | 0.05 | 1 |
| staphylococcus_epidermidis | rifampicin | 0.9 | 1 |
| staphylococcus_epidermidis | amoxicillin_clavulanate | 0.9 | 14 |
| staphylococcus_epidermidis | piperacillin_tazobactam | 0.7 | 1 |
| staphylococcus_epidermidis | ampicillin_sulbactam | 0.9 | 1 |
| staphylococcus_epidermidis | ticarcillin_clavulanate | 0.6 | 1 |
| staphylococcus_epidermidis | ceftazidime_avibactam | 0.5 | 0.5 |
| staphylococcus_epidermidis | meropenem_vaborbactam | 0.7 | 0.5 |
| staphylococcus_epidermidis | colistin | 0 | 0.5 |
| staphylococcus_epidermidis | flucloxacillin | 0.95 | 3 |
| staphylococcus_epidermidis | aztreonam_avibactam | 0 | 0.003 |
| staphylococcus_epidermidis | cefixime | 0 | 0.2 |
| staphylococcus_epidermidis | nalidixic_acid | 0 | 0 |
| streptococcus_pneumoniae | sulfanilamide | 0.7 | 0.1 |
| streptococcus_pneumoniae | penicillin_g | 0.95 | 6 |
| streptococcus_pneumoniae | ampicillin | 0.95 | 6 |
| streptococcus_pneumoniae | amoxicillin | 0.95 | 6 |
| streptococcus_pneumoniae | piperacillin | 0.9 | 1 |
| streptococcus_pneumoniae | ticarcillin | 0.9 | 1 |
| streptococcus_pneumoniae | cephalexin | 0.85 | 0.3 |
| streptococcus_pneumoniae | cefazolin | 0.9 | 0.3 |
| streptococcus_pneumoniae | cefuroxime | 0.9 | 3 |
| streptococcus_pneumoniae | ceftriaxone | 0.95 | 3 |
| streptococcus_pneumoniae | ceftazidime | 0.6 | 0.2 |
| streptococcus_pneumoniae | cefepime | 0.8 | 0.35 |
| streptococcus_pneumoniae | ceftaroline | 0.95 | 0.015 |
| streptococcus_pneumoniae | ceftolozane_tazobactam | 0.75 | 1 |
| streptococcus_pneumoniae | meropenem | 0.95 | 0.5 |
| streptococcus_pneumoniae | imipenem_c | 0.95 | 0.5 |
| streptococcus_pneumoniae | ertapenem | 0.95 | 0.5 |
| streptococcus_pneumoniae | aztreonam | 0 | 0.003 |
| streptococcus_pneumoniae | erythromycin | 0.8 | 5 |
| streptococcus_pneumoniae | azithromycin | 0.85 | 7 |
| streptococcus_pneumoniae | clarithromycin | 0.85 | 7 |
| streptococcus_pneumoniae | clindamycin | 0.8 | 1 |
| streptococcus_pneumoniae | gentamicin | 0.1 | 1 |
| streptococcus_pneumoniae | tobramycin | 0.1 | 1 |
| streptococcus_pneumoniae | amikacin | 0.1 | 1 |
| streptococcus_pneumoniae | ciprofloxacin | 0.7 | 1 |
| streptococcus_pneumoniae | levofloxacin | 0.95 | 5 |
| streptococcus_pneumoniae | moxifloxacin | 0.95 | 5 |
| streptococcus_pneumoniae | ofloxacin | 0.7 | 1 |
| streptococcus_pneumoniae | tetracycline | 0.8 | 0.25 |
| streptococcus_pneumoniae | doxycycline | 0.85 | 0.25 |
| streptococcus_pneumoniae | minocycline | 0.85 | 0.25 |
| streptococcus_pneumoniae | tigecycline | 0.85 | 1 |
| streptococcus_pneumoniae | vancomycin | 0.95 | 3 |
| streptococcus_pneumoniae | teicoplanin | 0.9 | 1 |
| streptococcus_pneumoniae | dalbavancin | 0.9 | 0.5 |
| streptococcus_pneumoniae | linezolid | 0.9 | 0.5 |
| streptococcus_pneumoniae | tedizolid | 0.9 | 0.5 |
| streptococcus_pneumoniae | daptomycin | 0.85 | 1 |
| streptococcus_pneumoniae | quinu_dalfo | 0.85 | 0.5 |
| streptococcus_pneumoniae | trim_sulf | 0.7 | 3 |
| streptococcus_pneumoniae | chloramphenicol | 0.8 | 1 |
| streptococcus_pneumoniae | nitrofurantoin | 0.1 | 1 |
| streptococcus_pneumoniae | fosfomycin | 0.3 | 1 |
| streptococcus_pneumoniae | retapamulin | 0.1 | 1 |
| streptococcus_pneumoniae | fidaxomicin | 0.1 | 1 |
| streptococcus_pneumoniae | furazolidone | 0.1 | 1 |
| streptococcus_pneumoniae | rifampicin | 0.8 | 1 |
| streptococcus_pneumoniae | amoxicillin_clavulanate | 0.95 | 14 |
| streptococcus_pneumoniae | piperacillin_tazobactam | 0.9 | 1 |
| streptococcus_pneumoniae | ampicillin_sulbactam | 0.95 | 1 |
| streptococcus_pneumoniae | ticarcillin_clavulanate | 0.9 | 1 |
| streptococcus_pneumoniae | ceftazidime_avibactam | 0.6 | 0.5 |
| streptococcus_pneumoniae | meropenem_vaborbactam | 0.95 | 0.5 |
| streptococcus_pneumoniae | colistin | 0 | 0.5 |
| streptococcus_pneumoniae | flucloxacillin | 0.8 | 1 |
| streptococcus_pneumoniae | aztreonam_avibactam | 0 | 0.003 |
| streptococcus_pneumoniae | cefixime | 0.75 | 0.2 |
| streptococcus_pneumoniae | nalidixic_acid | 0 | 0 |
| salmonella_enterica_serovar_typhi | sulfanilamide | 0.1 | 0.02 |
| salmonella_enterica_serovar_typhi | penicillin_g | 0.1 | 1 |
| salmonella_enterica_serovar_typhi | ampicillin | 0.8 | 1 |
| salmonella_enterica_serovar_typhi | amoxicillin | 0.8 | 1 |
| salmonella_enterica_serovar_typhi | piperacillin | 0.85 | 1 |
| salmonella_enterica_serovar_typhi | ticarcillin | 0.8 | 1 |
| salmonella_enterica_serovar_typhi | cephalexin | 0.7 | 0.3 |
| salmonella_enterica_serovar_typhi | cefazolin | 0.75 | 0.3 |
| salmonella_enterica_serovar_typhi | cefuroxime | 0.8 | 0.3 |
| salmonella_enterica_serovar_typhi | ceftriaxone | 0.95 | 4 |
| salmonella_enterica_serovar_typhi | ceftazidime | 0.9 | 0.2 |
| salmonella_enterica_serovar_typhi | cefepime | 0.9 | 0.35 |
| salmonella_enterica_serovar_typhi | ceftaroline | 0.1 | 0.002 |
| salmonella_enterica_serovar_typhi | ceftolozane_tazobactam | 0.75 | 1 |
| salmonella_enterica_serovar_typhi | cefiderocol | 0.75 | 1 |
| salmonella_enterica_serovar_typhi | meropenem | 0.95 | 0.5 |
| salmonella_enterica_serovar_typhi | imipenem_c | 0.95 | 0.5 |
| salmonella_enterica_serovar_typhi | ertapenem | 0.95 | 0.5 |
| salmonella_enterica_serovar_typhi | aztreonam | 0.9 | 0.003 |
| salmonella_enterica_serovar_typhi | erythromycin | 0.1 | 1 |
| salmonella_enterica_serovar_typhi | azithromycin | 0.8 | 8 |
| salmonella_enterica_serovar_typhi | clarithromycin | 0.1 | 1 |
| salmonella_enterica_serovar_typhi | gentamicin | 0.85 | 1 |
| salmonella_enterica_serovar_typhi | tobramycin | 0.8 | 1 |
| salmonella_enterica_serovar_typhi | amikacin | 0.9 | 1 |
| salmonella_enterica_serovar_typhi | ciprofloxacin | 0.8 | 4 |
| salmonella_enterica_serovar_typhi | levofloxacin | 0.8 | 2 |
| salmonella_enterica_serovar_typhi | moxifloxacin | 0.7 | 1 |
| salmonella_enterica_serovar_typhi | ofloxacin | 0.8 | 2 |
| salmonella_enterica_serovar_typhi | tetracycline | 0.8 | 0.25 |
| salmonella_enterica_serovar_typhi | doxycycline | 0.85 | 0.25 |
| salmonella_enterica_serovar_typhi | minocycline | 0.85 | 0.25 |
| salmonella_enterica_serovar_typhi | tigecycline | 0.7 | 1 |
| salmonella_enterica_serovar_typhi | dalbavancin | 0 | 0.5 |
| salmonella_enterica_serovar_typhi | linezolid | 0 | 0.5 |
| salmonella_enterica_serovar_typhi | tedizolid | 0 | 0.5 |
| salmonella_enterica_serovar_typhi | quinu_dalfo | 0 | 0.5 |
| salmonella_enterica_serovar_typhi | trim_sulf | 0.9 | 0.04 |
| salmonella_enterica_serovar_typhi | chloramphenicol | 0.85 | 2 |
| salmonella_enterica_serovar_typhi | nitrofurantoin | 0.1 | 1 |
| salmonella_enterica_serovar_typhi | fosfomycin | 0.1 | 1 |
| salmonella_enterica_serovar_typhi | furazolidone | 0.7 | 1 |
| salmonella_enterica_serovar_typhi | rifampicin | 0.7 | 1 |
| salmonella_enterica_serovar_typhi | amoxicillin_clavulanate | 0.9 | 1 |
| salmonella_enterica_serovar_typhi | piperacillin_tazobactam | 0.95 | 1 |
| salmonella_enterica_serovar_typhi | ampicillin_sulbactam | 0.9 | 1 |
| salmonella_enterica_serovar_typhi | ticarcillin_clavulanate | 0.9 | 1 |
| salmonella_enterica_serovar_typhi | ceftazidime_avibactam | 0.95 | 0.5 |
| salmonella_enterica_serovar_typhi | meropenem_vaborbactam | 0.95 | 0.5 |
| salmonella_enterica_serovar_typhi | colistin | 0.7 | 0.5 |
| salmonella_enterica_serovar_typhi | flucloxacillin | 0.01 | 1 |
| salmonella_enterica_serovar_typhi | aztreonam_avibactam | 0.9 | 0.003 |
| salmonella_enterica_serovar_typhi | cefixime | 0.75 | 3 |
| salmonella_enterica_serovar_typhi | nalidixic_acid | 0.65 | 0 |
| salmonella_enterica_serovar_paratyphi_a | sulfanilamide | 0.1 | 0.02 |
| salmonella_enterica_serovar_paratyphi_a | penicillin_g | 0.1 | 1 |
| salmonella_enterica_serovar_paratyphi_a | ampicillin | 0.8 | 1 |
| salmonella_enterica_serovar_paratyphi_a | amoxicillin | 0.8 | 1 |
| salmonella_enterica_serovar_paratyphi_a | piperacillin | 0.85 | 1 |
| salmonella_enterica_serovar_paratyphi_a | ticarcillin | 0.8 | 1 |
| salmonella_enterica_serovar_paratyphi_a | cephalexin | 0.7 | 0.3 |
| salmonella_enterica_serovar_paratyphi_a | cefazolin | 0.75 | 0.3 |
| salmonella_enterica_serovar_paratyphi_a | cefuroxime | 0.8 | 0.3 |
| salmonella_enterica_serovar_paratyphi_a | ceftriaxone | 0.95 | 4 |
| salmonella_enterica_serovar_paratyphi_a | ceftazidime | 0.9 | 0.2 |
| salmonella_enterica_serovar_paratyphi_a | cefepime | 0.9 | 0.35 |
| salmonella_enterica_serovar_paratyphi_a | ceftaroline | 0.1 | 0.002 |
| salmonella_enterica_serovar_paratyphi_a | ceftolozane_tazobactam | 0.75 | 1 |
| salmonella_enterica_serovar_paratyphi_a | cefiderocol | 0.75 | 1 |
| salmonella_enterica_serovar_paratyphi_a | meropenem | 0.95 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | imipenem_c | 0.95 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | ertapenem | 0.95 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | aztreonam | 0.9 | 0.003 |
| salmonella_enterica_serovar_paratyphi_a | erythromycin | 0.1 | 1 |
| salmonella_enterica_serovar_paratyphi_a | azithromycin | 0.8 | 8 |
| salmonella_enterica_serovar_paratyphi_a | clarithromycin | 0.1 | 1 |
| salmonella_enterica_serovar_paratyphi_a | gentamicin | 0.85 | 1 |
| salmonella_enterica_serovar_paratyphi_a | tobramycin | 0.8 | 1 |
| salmonella_enterica_serovar_paratyphi_a | amikacin | 0.9 | 1 |
| salmonella_enterica_serovar_paratyphi_a | ciprofloxacin | 0.9 | 2 |
| salmonella_enterica_serovar_paratyphi_a | levofloxacin | 0.85 | 2 |
| salmonella_enterica_serovar_paratyphi_a | moxifloxacin | 0.7 | 1 |
| salmonella_enterica_serovar_paratyphi_a | ofloxacin | 0.8 | 2 |
| salmonella_enterica_serovar_paratyphi_a | tetracycline | 0.8 | 0.25 |
| salmonella_enterica_serovar_paratyphi_a | doxycycline | 0.85 | 0.25 |
| salmonella_enterica_serovar_paratyphi_a | minocycline | 0.85 | 0.25 |
| salmonella_enterica_serovar_paratyphi_a | tigecycline | 0.7 | 1 |
| salmonella_enterica_serovar_paratyphi_a | dalbavancin | 0 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | linezolid | 0 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | tedizolid | 0 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | quinu_dalfo | 0 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | trim_sulf | 0.9 | 0.04 |
| salmonella_enterica_serovar_paratyphi_a | chloramphenicol | 0.85 | 2 |
| salmonella_enterica_serovar_paratyphi_a | nitrofurantoin | 0.1 | 1 |
| salmonella_enterica_serovar_paratyphi_a | fosfomycin | 0.1 | 1 |
| salmonella_enterica_serovar_paratyphi_a | furazolidone | 0.7 | 1 |
| salmonella_enterica_serovar_paratyphi_a | rifampicin | 0.7 | 1 |
| salmonella_enterica_serovar_paratyphi_a | amoxicillin_clavulanate | 0.9 | 1 |
| salmonella_enterica_serovar_paratyphi_a | piperacillin_tazobactam | 0.95 | 1 |
| salmonella_enterica_serovar_paratyphi_a | ampicillin_sulbactam | 0.9 | 1 |
| salmonella_enterica_serovar_paratyphi_a | ticarcillin_clavulanate | 0.9 | 1 |
| salmonella_enterica_serovar_paratyphi_a | ceftazidime_avibactam | 0.95 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | meropenem_vaborbactam | 0.95 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | colistin | 0.7 | 0.5 |
| salmonella_enterica_serovar_paratyphi_a | flucloxacillin | 0.01 | 1 |
| salmonella_enterica_serovar_paratyphi_a | aztreonam_avibactam | 0.9 | 0.003 |
| salmonella_enterica_serovar_paratyphi_a | cefixime | 0.75 | 0.2 |
| salmonella_enterica_serovar_paratyphi_a | nalidixic_acid | 0.65 | 0 |
| invasive_non-typhoidal_salmonella_spp. | sulfanilamide | 0.1 | 0.02 |
| invasive_non-typhoidal_salmonella_spp. | penicillin_g | 0.1 | 1 |
| invasive_non-typhoidal_salmonella_spp. | ampicillin | 0.8 | 1 |
| invasive_non-typhoidal_salmonella_spp. | amoxicillin | 0.8 | 1 |
| invasive_non-typhoidal_salmonella_spp. | piperacillin | 0.85 | 1 |
| invasive_non-typhoidal_salmonella_spp. | ticarcillin | 0.8 | 1 |
| invasive_non-typhoidal_salmonella_spp. | cephalexin | 0.7 | 0.3 |
| invasive_non-typhoidal_salmonella_spp. | cefazolin | 0.75 | 0.3 |
| invasive_non-typhoidal_salmonella_spp. | cefuroxime | 0.8 | 0.3 |
| invasive_non-typhoidal_salmonella_spp. | ceftriaxone | 0.95 | 3 |
| invasive_non-typhoidal_salmonella_spp. | ceftazidime | 0.9 | 0.2 |
| invasive_non-typhoidal_salmonella_spp. | cefepime | 0.9 | 0.35 |
| invasive_non-typhoidal_salmonella_spp. | ceftaroline | 0.1 | 0.002 |
| invasive_non-typhoidal_salmonella_spp. | ceftolozane_tazobactam | 0.75 | 1 |
| invasive_non-typhoidal_salmonella_spp. | cefiderocol | 0.75 | 1 |
| invasive_non-typhoidal_salmonella_spp. | meropenem | 0.95 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | imipenem_c | 0.95 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | ertapenem | 0.95 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | aztreonam | 0.9 | 0.003 |
| invasive_non-typhoidal_salmonella_spp. | erythromycin | 0.1 | 1 |
| invasive_non-typhoidal_salmonella_spp. | azithromycin | 0.7 | 1 |
| invasive_non-typhoidal_salmonella_spp. | clarithromycin | 0.1 | 1 |
| invasive_non-typhoidal_salmonella_spp. | gentamicin | 0.85 | 1 |
| invasive_non-typhoidal_salmonella_spp. | tobramycin | 0.8 | 1 |
| invasive_non-typhoidal_salmonella_spp. | amikacin | 0.9 | 1 |
| invasive_non-typhoidal_salmonella_spp. | ciprofloxacin | 0.9 | 1 |
| invasive_non-typhoidal_salmonella_spp. | levofloxacin | 0.85 | 1 |
| invasive_non-typhoidal_salmonella_spp. | moxifloxacin | 0.7 | 1 |
| invasive_non-typhoidal_salmonella_spp. | ofloxacin | 0.8 | 1 |
| invasive_non-typhoidal_salmonella_spp. | tetracycline | 0.8 | 0.25 |
| invasive_non-typhoidal_salmonella_spp. | doxycycline | 0.85 | 0.25 |
| invasive_non-typhoidal_salmonella_spp. | minocycline | 0.85 | 0.25 |
| invasive_non-typhoidal_salmonella_spp. | tigecycline | 0.7 | 1 |
| invasive_non-typhoidal_salmonella_spp. | dalbavancin | 0 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | linezolid | 0 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | tedizolid | 0 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | quinu_dalfo | 0 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | trim_sulf | 0.9 | 0.04 |
| invasive_non-typhoidal_salmonella_spp. | chloramphenicol | 0.85 | 1 |
| invasive_non-typhoidal_salmonella_spp. | nitrofurantoin | 0.1 | 1 |
| invasive_non-typhoidal_salmonella_spp. | fosfomycin | 0.1 | 1 |
| invasive_non-typhoidal_salmonella_spp. | furazolidone | 0.7 | 1 |
| invasive_non-typhoidal_salmonella_spp. | rifampicin | 0.7 | 1 |
| invasive_non-typhoidal_salmonella_spp. | amoxicillin_clavulanate | 0.9 | 1 |
| invasive_non-typhoidal_salmonella_spp. | piperacillin_tazobactam | 0.95 | 1 |
| invasive_non-typhoidal_salmonella_spp. | ampicillin_sulbactam | 0.9 | 1 |
| invasive_non-typhoidal_salmonella_spp. | ticarcillin_clavulanate | 0.9 | 1 |
| invasive_non-typhoidal_salmonella_spp. | ceftazidime_avibactam | 0.95 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | meropenem_vaborbactam | 0.95 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | colistin | 0.7 | 0.5 |
| invasive_non-typhoidal_salmonella_spp. | aztreonam_avibactam | 0.9 | 0.003 |
| invasive_non-typhoidal_salmonella_spp. | cefixime | 0.75 | 0.2 |
| invasive_non-typhoidal_salmonella_spp. | nalidixic_acid | 0.6 | 0 |
| shigella_spp. | sulfanilamide | 0.5 | 0.02 |
| shigella_spp. | penicillin_g | 0.1 | 1 |
| shigella_spp. | ampicillin | 0.7 | 1 |
| shigella_spp. | amoxicillin | 0.7 | 1 |
| shigella_spp. | piperacillin | 0.75 | 1 |
| shigella_spp. | ticarcillin | 0.7 | 1 |
| shigella_spp. | cephalexin | 0.6 | 0.3 |
| shigella_spp. | cefazolin | 0.65 | 0.3 |
| shigella_spp. | cefuroxime | 0.7 | 0.3 |
| shigella_spp. | ceftriaxone | 0.9 | 0.2 |
| shigella_spp. | ceftazidime | 0.85 | 0.2 |
| shigella_spp. | cefepime | 0.85 | 0.35 |
| shigella_spp. | ceftaroline | 0.65 | 0.002 |
| shigella_spp. | ceftolozane_tazobactam | 0.75 | 1 |
| shigella_spp. | cefiderocol | 0.75 | 1 |
| shigella_spp. | meropenem | 0.9 | 0.5 |
| shigella_spp. | imipenem_c | 0.9 | 0.5 |
| shigella_spp. | ertapenem | 0.9 | 0.5 |
| shigella_spp. | aztreonam | 0.8 | 0.003 |
| shigella_spp. | erythromycin | 0.1 | 1 |
| shigella_spp. | azithromycin | 0.85 | 10 |
| shigella_spp. | clarithromycin | 0.1 | 1 |
| shigella_spp. | gentamicin | 0.8 | 1 |
| shigella_spp. | tobramycin | 0.75 | 1 |
| shigella_spp. | amikacin | 0.85 | 1 |
| shigella_spp. | ciprofloxacin | 0.9 | 4 |
| shigella_spp. | levofloxacin | 0.85 | 2 |
| shigella_spp. | moxifloxacin | 0.8 | 1 |
| shigella_spp. | ofloxacin | 0.9 | 3 |
| shigella_spp. | tetracycline | 0.8 | 0.25 |
| shigella_spp. | doxycycline | 0.85 | 0.25 |
| shigella_spp. | minocycline | 0.85 | 0.25 |
| shigella_spp. | tigecycline | 0.7 | 1 |
| shigella_spp. | dalbavancin | 0 | 0.5 |
| shigella_spp. | linezolid | 0 | 0.5 |
| shigella_spp. | tedizolid | 0 | 0.5 |
| shigella_spp. | quinu_dalfo | 0 | 0.5 |
| shigella_spp. | trim_sulf | 0.9 | 0.04 |
| shigella_spp. | chloramphenicol | 0.85 | 1 |
| shigella_spp. | nitrofurantoin | 0.6 | 1 |
| shigella_spp. | fosfomycin | 0.7 | 1 |
| shigella_spp. | furazolidone | 0.5 | 1 |
| shigella_spp. | rifampicin | 0.1 | 1 |
| shigella_spp. | amoxicillin_clavulanate | 0.8 | 1 |
| shigella_spp. | piperacillin_tazobactam | 0.85 | 1 |
| shigella_spp. | ampicillin_sulbactam | 0.8 | 1 |
| shigella_spp. | ticarcillin_clavulanate | 0.85 | 1 |
| shigella_spp. | ceftazidime_avibactam | 0.9 | 0.5 |
| shigella_spp. | meropenem_vaborbactam | 0.9 | 0.5 |
| shigella_spp. | colistin | 0.7 | 0.5 |
| shigella_spp. | aztreonam_avibactam | 0.9 | 0.003 |
| shigella_spp. | cefixime | 0.75 | 0.2 |
| shigella_spp. | nalidixic_acid | 0.7 | 0 |
| neisseria_gonorrhoeae | sulfanilamide | 0.7 | 0.02 |
| neisseria_gonorrhoeae | penicillin_g | 0.9 | 2 |
| neisseria_gonorrhoeae | ampicillin | 0.85 | 1 |
| neisseria_gonorrhoeae | amoxicillin | 0.85 | 2.5 |
| neisseria_gonorrhoeae | piperacillin | 0.8 | 1 |
| neisseria_gonorrhoeae | ticarcillin | 0.8 | 1 |
| neisseria_gonorrhoeae | cephalexin | 0.7 | 0.3 |
| neisseria_gonorrhoeae | cefazolin | 0.75 | 0.3 |
| neisseria_gonorrhoeae | cefuroxime | 0.85 | 0.3 |
| neisseria_gonorrhoeae | ceftriaxone | 0.95 | 6 |
| neisseria_gonorrhoeae | ceftazidime | 0.9 | 0.2 |
| neisseria_gonorrhoeae | cefepime | 0.9 | 0.35 |
| neisseria_gonorrhoeae | ceftaroline | 0.85 | 0.002 |
| neisseria_gonorrhoeae | ceftolozane_tazobactam | 0.8 | 1 |
| neisseria_gonorrhoeae | cefiderocol | 0.8 | 1 |
| neisseria_gonorrhoeae | meropenem | 0.9 | 0.5 |
| neisseria_gonorrhoeae | imipenem_c | 0.9 | 0.5 |
| neisseria_gonorrhoeae | ertapenem | 0.9 | 0.5 |
| neisseria_gonorrhoeae | aztreonam | 0.9 | 0.003 |
| neisseria_gonorrhoeae | erythromycin | 0.7 | 1 |
| neisseria_gonorrhoeae | azithromycin | 0.9 | 12 |
| neisseria_gonorrhoeae | clarithromycin | 0.7 | 1 |
| neisseria_gonorrhoeae | gentamicin | 0.7 | 2 |
| neisseria_gonorrhoeae | tobramycin | 0.7 | 1 |
| neisseria_gonorrhoeae | amikacin | 0.7 | 1 |
| neisseria_gonorrhoeae | ciprofloxacin | 0.9 | 3 |
| neisseria_gonorrhoeae | levofloxacin | 0.85 | 1 |
| neisseria_gonorrhoeae | moxifloxacin | 0.8 | 1 |
| neisseria_gonorrhoeae | ofloxacin | 0.85 | 2 |
| neisseria_gonorrhoeae | tetracycline | 0.8 | 0.25 |
| neisseria_gonorrhoeae | doxycycline | 0.9 | 0.25 |
| neisseria_gonorrhoeae | minocycline | 0.85 | 0.25 |
| neisseria_gonorrhoeae | tigecycline | 0.8 | 1 |
| neisseria_gonorrhoeae | dalbavancin | 0 | 0.5 |
| neisseria_gonorrhoeae | linezolid | 0 | 0.5 |
| neisseria_gonorrhoeae | tedizolid | 0 | 0.5 |
| neisseria_gonorrhoeae | quinu_dalfo | 0 | 0.5 |
| neisseria_gonorrhoeae | trim_sulf | 0.75 | 0.04 |
| neisseria_gonorrhoeae | chloramphenicol | 0.8 | 1 |
| neisseria_gonorrhoeae | nitrofurantoin | 0.1 | 1 |
| neisseria_gonorrhoeae | fosfomycin | 0.1 | 1 |
| neisseria_gonorrhoeae | fidaxomicin | 0.1 | 1 |
| neisseria_gonorrhoeae | furazolidone | 0.1 | 1 |
| neisseria_gonorrhoeae | rifampicin | 0.7 | 1 |
| neisseria_gonorrhoeae | amoxicillin_clavulanate | 0.85 | 1 |
| neisseria_gonorrhoeae | piperacillin_tazobactam | 0.8 | 1 |
| neisseria_gonorrhoeae | ampicillin_sulbactam | 0.85 | 1 |
| neisseria_gonorrhoeae | ticarcillin_clavulanate | 0.8 | 1 |
| neisseria_gonorrhoeae | ceftazidime_avibactam | 0.9 | 0.5 |
| neisseria_gonorrhoeae | meropenem_vaborbactam | 0.9 | 0.5 |
| neisseria_gonorrhoeae | colistin | 0 | 0.5 |
| neisseria_gonorrhoeae | flucloxacillin | 0.7 | 1 |
| neisseria_gonorrhoeae | aztreonam_avibactam | 0.9 | 0.003 |
| neisseria_gonorrhoeae | cefixime | 0.9 | 5 |
| neisseria_gonorrhoeae | nalidixic_acid | 0.5 | 0 |
| streptococcus_pyogenes | sulfanilamide | 0.7 | 0.02 |
| streptococcus_pyogenes | penicillin_g | 0.95 | 6 |
| streptococcus_pyogenes | ampicillin | 0.95 | 6 |
| streptococcus_pyogenes | amoxicillin | 0.95 | 6 |
| streptococcus_pyogenes | piperacillin | 0.9 | 1 |
| streptococcus_pyogenes | ticarcillin | 0.9 | 1 |
| streptococcus_pyogenes | cephalexin | 0.9 | 4 |
| streptococcus_pyogenes | cefazolin | 0.9 | 0.3 |
| streptococcus_pyogenes | cefuroxime | 0.95 | 0.3 |
| streptococcus_pyogenes | ceftriaxone | 0.95 | 0.2 |
| streptococcus_pyogenes | ceftazidime | 0.6 | 0.2 |
| streptococcus_pyogenes | cefepime | 0.8 | 0.35 |
| streptococcus_pyogenes | ceftaroline | 0.95 | 0.002 |
| streptococcus_pyogenes | ceftolozane_tazobactam | 0.75 | 1 |
| streptococcus_pyogenes | meropenem | 0.95 | 0.5 |
| streptococcus_pyogenes | imipenem_c | 0.95 | 0.5 |
| streptococcus_pyogenes | ertapenem | 0.95 | 0.5 |
| streptococcus_pyogenes | aztreonam | 0 | 0.003 |
| streptococcus_pyogenes | erythromycin | 0.9 | 1 |
| streptococcus_pyogenes | azithromycin | 0.9 | 5 |
| streptococcus_pyogenes | clarithromycin | 0.9 | 4.5 |
| streptococcus_pyogenes | clindamycin | 0.85 | 1 |
| streptococcus_pyogenes | gentamicin | 0.1 | 1 |
| streptococcus_pyogenes | tobramycin | 0.1 | 1 |
| streptococcus_pyogenes | amikacin | 0.1 | 1 |
| streptococcus_pyogenes | ciprofloxacin | 0.8 | 1 |
| streptococcus_pyogenes | levofloxacin | 0.9 | 1 |
| streptococcus_pyogenes | moxifloxacin | 0.9 | 1 |
| streptococcus_pyogenes | ofloxacin | 0.85 | 1 |
| streptococcus_pyogenes | tetracycline | 0.8 | 0.25 |
| streptococcus_pyogenes | doxycycline | 0.85 | 0.25 |
| streptococcus_pyogenes | minocycline | 0.85 | 0.25 |
| streptococcus_pyogenes | tigecycline | 0.85 | 1 |
| streptococcus_pyogenes | vancomycin | 0.95 | 2 |
| streptococcus_pyogenes | teicoplanin | 0.9 | 1 |
| streptococcus_pyogenes | dalbavancin | 0.9 | 0.5 |
| streptococcus_pyogenes | linezolid | 0.9 | 0.5 |
| streptococcus_pyogenes | tedizolid | 0.9 | 0.5 |
| streptococcus_pyogenes | daptomycin | 0.85 | 1 |
| streptococcus_pyogenes | quinu_dalfo | 0.85 | 0.5 |
| streptococcus_pyogenes | trim_sulf | 0.7 | 0.04 |
| streptococcus_pyogenes | chloramphenicol | 0.8 | 1 |
| streptococcus_pyogenes | nitrofurantoin | 0.1 | 1 |
| streptococcus_pyogenes | fosfomycin | 0.3 | 1 |
| streptococcus_pyogenes | retapamulin | 0.9 | 1 |
| streptococcus_pyogenes | fusidic_a | 0.1 | 1 |
| streptococcus_pyogenes | fidaxomicin | 0.1 | 1 |
| streptococcus_pyogenes | furazolidone | 0.1 | 1 |
| streptococcus_pyogenes | rifampicin | 0.8 | 1 |
| streptococcus_pyogenes | amoxicillin_clavulanate | 0.95 | 14 |
| streptococcus_pyogenes | piperacillin_tazobactam | 0.9 | 1 |
| streptococcus_pyogenes | ampicillin_sulbactam | 0.95 | 1 |
| streptococcus_pyogenes | ticarcillin_clavulanate | 0.9 | 1 |
| streptococcus_pyogenes | ceftazidime_avibactam | 0.6 | 0.5 |
| streptococcus_pyogenes | meropenem_vaborbactam | 0.95 | 0.5 |
| streptococcus_pyogenes | colistin | 0 | 0.5 |
| streptococcus_pyogenes | flucloxacillin | 0.8 | 1 |
| streptococcus_pyogenes | aztreonam_avibactam | 0 | 0.003 |
| streptococcus_pyogenes | cefixime | 0.75 | 0.2 |
| streptococcus_pyogenes | nalidixic_acid | 0 | 0 |
| streptococcus_agalactiae | sulfanilamide | 0.1 | 0.02 |
| streptococcus_agalactiae | penicillin_g | 0.95 | 6 |
| streptococcus_agalactiae | ampicillin | 0.95 | 6 |
| streptococcus_agalactiae | amoxicillin | 0.95 | 6 |
| streptococcus_agalactiae | piperacillin | 0.9 | 1 |
| streptococcus_agalactiae | ticarcillin | 0.9 | 1 |
| streptococcus_agalactiae | cephalexin | 0.9 | 4 |
| streptococcus_agalactiae | cefazolin | 0.9 | 0.3 |
| streptococcus_agalactiae | cefuroxime | 0.95 | 0.3 |
| streptococcus_agalactiae | ceftriaxone | 0.95 | 0.2 |
| streptococcus_agalactiae | ceftazidime | 0.6 | 0.2 |
| streptococcus_agalactiae | cefepime | 0.8 | 0.35 |
| streptococcus_agalactiae | ceftaroline | 0.95 | 0.002 |
| streptococcus_agalactiae | ceftolozane_tazobactam | 0.75 | 1 |
| streptococcus_agalactiae | meropenem | 0.95 | 0.5 |
| streptococcus_agalactiae | imipenem_c | 0.95 | 0.5 |
| streptococcus_agalactiae | ertapenem | 0.95 | 0.5 |
| streptococcus_agalactiae | aztreonam | 0 | 0.003 |
| streptococcus_agalactiae | erythromycin | 0.8 | 1 |
| streptococcus_agalactiae | azithromycin | 0.85 | 1 |
| streptococcus_agalactiae | clarithromycin | 0.85 | 1 |
| streptococcus_agalactiae | clindamycin | 0.8 | 1 |
| streptococcus_agalactiae | gentamicin | 0.1 | 1 |
| streptococcus_agalactiae | tobramycin | 0.1 | 1 |
| streptococcus_agalactiae | amikacin | 0.1 | 1 |
| streptococcus_agalactiae | ciprofloxacin | 0.8 | 1 |
| streptococcus_agalactiae | levofloxacin | 0.9 | 1 |
| streptococcus_agalactiae | moxifloxacin | 0.9 | 1 |
| streptococcus_agalactiae | ofloxacin | 0.85 | 1 |
| streptococcus_agalactiae | tetracycline | 0.8 | 0.25 |
| streptococcus_agalactiae | doxycycline | 0.85 | 0.25 |
| streptococcus_agalactiae | minocycline | 0.85 | 0.25 |
| streptococcus_agalactiae | tigecycline | 0.85 | 1 |
| streptococcus_agalactiae | vancomycin | 0.95 | 2 |
| streptococcus_agalactiae | teicoplanin | 0.9 | 1 |
| streptococcus_agalactiae | dalbavancin | 0.9 | 0.5 |
| streptococcus_agalactiae | linezolid | 0.9 | 0.5 |
| streptococcus_agalactiae | tedizolid | 0.9 | 0.5 |
| streptococcus_agalactiae | daptomycin | 0.85 | 1 |
| streptococcus_agalactiae | quinu_dalfo | 0.85 | 0.5 |
| streptococcus_agalactiae | trim_sulf | 0.7 | 0.04 |
| streptococcus_agalactiae | chloramphenicol | 0.8 | 1 |
| streptococcus_agalactiae | nitrofurantoin | 0.85 | 1 |
| streptococcus_agalactiae | fosfomycin | 0.3 | 1 |
| streptococcus_agalactiae | retapamulin | 0.8 | 1 |
| streptococcus_agalactiae | fusidic_a | 0.1 | 1 |
| streptococcus_agalactiae | fidaxomicin | 0.1 | 1 |
| streptococcus_agalactiae | furazolidone | 0.1 | 1 |
| streptococcus_agalactiae | rifampicin | 0.8 | 1 |
| streptococcus_agalactiae | amoxicillin_clavulanate | 0.95 | 14 |
| streptococcus_agalactiae | piperacillin_tazobactam | 0.9 | 1 |
| streptococcus_agalactiae | ampicillin_sulbactam | 0.95 | 1 |
| streptococcus_agalactiae | ticarcillin_clavulanate | 0.9 | 1 |
| streptococcus_agalactiae | ceftazidime_avibactam | 0.6 | 0.5 |
| streptococcus_agalactiae | meropenem_vaborbactam | 0.95 | 0.5 |
| streptococcus_agalactiae | colistin | 0 | 0.5 |
| streptococcus_agalactiae | flucloxacillin | 0.8 | 1 |
| streptococcus_agalactiae | aztreonam_avibactam | 0 | 0.003 |
| streptococcus_agalactiae | cefixime | 0.75 | 0.2 |
| streptococcus_agalactiae | nalidixic_acid | 0 | 0 |
| haemophilus_influenzae | sulfanilamide | 0.1 | 0.02 |
| haemophilus_influenzae | penicillin_g | 0.4 | 1 |
| haemophilus_influenzae | ampicillin | 0.9 | 6 |
| haemophilus_influenzae | amoxicillin | 0.9 | 6 |
| haemophilus_influenzae | piperacillin | 0.85 | 1 |
| haemophilus_influenzae | ticarcillin | 0.8 | 1 |
| haemophilus_influenzae | cephalexin | 0.7 | 0.3 |
| haemophilus_influenzae | cefazolin | 0.75 | 0.3 |
| haemophilus_influenzae | cefuroxime | 0.85 | 3 |
| haemophilus_influenzae | ceftriaxone | 0.95 | 3 |
| haemophilus_influenzae | ceftazidime | 0.9 | 0.2 |
| haemophilus_influenzae | cefepime | 0.9 | 0.35 |
| haemophilus_influenzae | ceftaroline | 0.9 | 0.002 |
| haemophilus_influenzae | ceftolozane_tazobactam | 0.8 | 1 |
| haemophilus_influenzae | cefiderocol | 0.8 | 1 |
| haemophilus_influenzae | meropenem | 0.95 | 0.5 |
| haemophilus_influenzae | imipenem_c | 0.95 | 0.5 |
| haemophilus_influenzae | ertapenem | 0.95 | 0.5 |
| haemophilus_influenzae | aztreonam | 0.9 | 0.003 |
| haemophilus_influenzae | erythromycin | 0.7 | 6 |
| haemophilus_influenzae | azithromycin | 0.9 | 7 |
| haemophilus_influenzae | clarithromycin | 0.85 | 7 |
| haemophilus_influenzae | gentamicin | 0.7 | 1 |
| haemophilus_influenzae | tobramycin | 0.7 | 1 |
| haemophilus_influenzae | amikacin | 0.7 | 1 |
| haemophilus_influenzae | ciprofloxacin | 0.9 | 1 |
| haemophilus_influenzae | levofloxacin | 0.85 | 4 |
| haemophilus_influenzae | moxifloxacin | 0.8 | 4 |
| haemophilus_influenzae | ofloxacin | 0.85 | 1 |
| haemophilus_influenzae | tetracycline | 0.85 | 0.25 |
| haemophilus_influenzae | doxycycline | 0.85 | 0.25 |
| haemophilus_influenzae | minocycline | 0.85 | 0.25 |
| haemophilus_influenzae | tigecycline | 0.85 | 1 |
| haemophilus_influenzae | dalbavancin | 0 | 0.5 |
| haemophilus_influenzae | linezolid | 0 | 0.5 |
| haemophilus_influenzae | tedizolid | 0 | 0.5 |
| haemophilus_influenzae | quinu_dalfo | 0 | 0.5 |
| haemophilus_influenzae | trim_sulf | 0.85 | 0.04 |
| haemophilus_influenzae | chloramphenicol | 0.8 | 1 |
| haemophilus_influenzae | nitrofurantoin | 0.1 | 1 |
| haemophilus_influenzae | fosfomycin | 0.1 | 1 |
| haemophilus_influenzae | fidaxomicin | 0.1 | 1 |
| haemophilus_influenzae | furazolidone | 0.1 | 1 |
| haemophilus_influenzae | rifampicin | 0.7 | 1 |
| haemophilus_influenzae | amoxicillin_clavulanate | 0.9 | 16 |
| haemophilus_influenzae | piperacillin_tazobactam | 0.85 | 10 |
| haemophilus_influenzae | ampicillin_sulbactam | 0.9 | 2.5 |
| haemophilus_influenzae | ticarcillin_clavulanate | 0.8 | 1 |
| haemophilus_influenzae | ceftazidime_avibactam | 0.9 | 0.5 |
| haemophilus_influenzae | meropenem_vaborbactam | 0.95 | 0.5 |
| haemophilus_influenzae | colistin | 0.05 | 0.5 |
| haemophilus_influenzae | aztreonam_avibactam | 0.9 | 0.003 |
| haemophilus_influenzae | cefixime | 0.8 | 0.2 |
| haemophilus_influenzae | nalidixic_acid | 0.3 | 0 |
| chlamydia_trachomatis | sulfanilamide | 0.1 | 0.02 |
| chlamydia_trachomatis | ampicillin | 0.8 | 1 |
| chlamydia_trachomatis | amoxicillin | 0.8 | 1 |
| chlamydia_trachomatis | cephalexin | 0 | 0.3 |
| chlamydia_trachomatis | cefazolin | 0 | 0.3 |
| chlamydia_trachomatis | cefuroxime | 0 | 0.3 |
| chlamydia_trachomatis | ceftriaxone | 0 | 0.2 |
| chlamydia_trachomatis | ceftazidime | 0 | 0.2 |
| chlamydia_trachomatis | cefepime | 0 | 0.35 |
| chlamydia_trachomatis | ceftaroline | 0 | 0.002 |
| chlamydia_trachomatis | ceftolozane_tazobactam | 0.01 | 1 |
| chlamydia_trachomatis | cefiderocol | 0.01 | 1 |
| chlamydia_trachomatis | meropenem | 0 | 0.5 |
| chlamydia_trachomatis | imipenem_c | 0 | 0.5 |
| chlamydia_trachomatis | ertapenem | 0 | 0.5 |
| chlamydia_trachomatis | aztreonam | 0 | 0.003 |
| chlamydia_trachomatis | erythromycin | 0.8 | 1 |
| chlamydia_trachomatis | azithromycin | 0.95 | 5 |
| chlamydia_trachomatis | clarithromycin | 0.9 | 1 |
| chlamydia_trachomatis | clindamycin | 0.8 | 1 |
| chlamydia_trachomatis | gentamicin | 0.1 | 1 |
| chlamydia_trachomatis | tobramycin | 0.1 | 1 |
| chlamydia_trachomatis | amikacin | 0.1 | 1 |
| chlamydia_trachomatis | ciprofloxacin | 0.65 | 1 |
| chlamydia_trachomatis | levofloxacin | 0.85 | 1 |
| chlamydia_trachomatis | moxifloxacin | 0.85 | 1 |
| chlamydia_trachomatis | ofloxacin | 0.8 | 3 |
| chlamydia_trachomatis | tetracycline | 0.95 | 2 |
| chlamydia_trachomatis | doxycycline | 0.95 | 1.5 |
| chlamydia_trachomatis | minocycline | 0.9 | 0.25 |
| chlamydia_trachomatis | tigecycline | 0.85 | 1 |
| chlamydia_trachomatis | vancomycin | 0.1 | 1 |
| chlamydia_trachomatis | teicoplanin | 0.1 | 1 |
| chlamydia_trachomatis | dalbavancin | 0.1 | 0.5 |
| chlamydia_trachomatis | linezolid | 0.1 | 0.5 |
| chlamydia_trachomatis | tedizolid | 0.1 | 0.5 |
| chlamydia_trachomatis | daptomycin | 0.1 | 1 |
| chlamydia_trachomatis | quinu_dalfo | 0.1 | 0.5 |
| chlamydia_trachomatis | trim_sulf | 0.65 | 0.04 |
| chlamydia_trachomatis | chloramphenicol | 0.8 | 1 |
| chlamydia_trachomatis | nitrofurantoin | 0.1 | 1 |
| chlamydia_trachomatis | retapamulin | 0.1 | 1 |
| chlamydia_trachomatis | fusidic_a | 0.1 | 1 |
| chlamydia_trachomatis | metronidazole | 0.1 | 1 |
| chlamydia_trachomatis | fidaxomicin | 0.1 | 1 |
| chlamydia_trachomatis | furazolidone | 0.1 | 1 |
| chlamydia_trachomatis | rifampicin | 0.9 | 1 |
| chlamydia_trachomatis | amoxicillin_clavulanate | 0.8 | 1 |
| chlamydia_trachomatis | ampicillin_sulbactam | 0.8 | 1 |
| chlamydia_trachomatis | ceftazidime_avibactam | 0 | 0.5 |
| chlamydia_trachomatis | meropenem_vaborbactam | 0 | 0.5 |
| chlamydia_trachomatis | colistin | 0.1 | 0.5 |
| chlamydia_trachomatis | flucloxacillin | 0.01 | 1 |
| chlamydia_trachomatis | aztreonam_avibactam | 0 | 0.003 |
| chlamydia_trachomatis | cefixime | 0.01 | 0.2 |
| chlamydia_trachomatis | nalidixic_acid | 0 | 0 |
| mycoplasma_genitalium | sulfanilamide | 0 | 0.02 |
| mycoplasma_genitalium | cephalexin | 0 | 0.3 |
| mycoplasma_genitalium | cefazolin | 0 | 0.3 |
| mycoplasma_genitalium | cefuroxime | 0 | 0.3 |
| mycoplasma_genitalium | ceftriaxone | 0 | 0.2 |
| mycoplasma_genitalium | ceftazidime | 0 | 0.2 |
| mycoplasma_genitalium | cefepime | 0 | 0.35 |
| mycoplasma_genitalium | ceftaroline | 0 | 0.002 |
| mycoplasma_genitalium | meropenem | 0 | 0.5 |
| mycoplasma_genitalium | imipenem_c | 0 | 0.5 |
| mycoplasma_genitalium | ertapenem | 0 | 0.5 |
| mycoplasma_genitalium | aztreonam | 0 | 0.003 |
| mycoplasma_genitalium | erythromycin | 0.8 | 1 |
| mycoplasma_genitalium | azithromycin | 0.9 | 3 |
| mycoplasma_genitalium | clarithromycin | 0.9 | 1 |
| mycoplasma_genitalium | clindamycin | 0.2 | 1 |
| mycoplasma_genitalium | gentamicin | 0.05 | 1 |
| mycoplasma_genitalium | tobramycin | 0.05 | 1 |
| mycoplasma_genitalium | amikacin | 0.05 | 1 |
| mycoplasma_genitalium | ciprofloxacin | 0.35 | 1 |
| mycoplasma_genitalium | levofloxacin | 0.35 | 2.5 |
| mycoplasma_genitalium | moxifloxacin | 0.85 | 10 |
| mycoplasma_genitalium | ofloxacin | 0.45 | 1 |
| mycoplasma_genitalium | tetracycline | 0.4 | 0.25 |
| mycoplasma_genitalium | doxycycline | 0.6 | 1.5 |
| mycoplasma_genitalium | minocycline | 0.7 | 0.25 |
| mycoplasma_genitalium | tigecycline | 0.85 | 1 |
| mycoplasma_genitalium | dalbavancin | 0 | 0.5 |
| mycoplasma_genitalium | linezolid | 0.05 | 0.5 |
| mycoplasma_genitalium | tedizolid | 0.05 | 0.5 |
| mycoplasma_genitalium | daptomycin | 0.1 | 1 |
| mycoplasma_genitalium | quinu_dalfo | 0.05 | 0.5 |
| mycoplasma_genitalium | trim_sulf | 0 | 0.04 |
| mycoplasma_genitalium | chloramphenicol | 0.6 | 1 |
| mycoplasma_genitalium | nitrofurantoin | 0.05 | 1 |
| mycoplasma_genitalium | retapamulin | 0.05 | 1 |
| mycoplasma_genitalium | fusidic_a | 0.6 | 1 |
| mycoplasma_genitalium | metronidazole | 0.6 | 1 |
| mycoplasma_genitalium | fidaxomicin | 0.1 | 1 |
| mycoplasma_genitalium | furazolidone | 0.05 | 1 |
| mycoplasma_genitalium | ceftazidime_avibactam | 0 | 0.5 |
| mycoplasma_genitalium | meropenem_vaborbactam | 0 | 0.5 |
| mycoplasma_genitalium | colistin | 0 | 0.5 |
| mycoplasma_genitalium | aztreonam_avibactam | 0 | 0.003 |
| mycoplasma_genitalium | cefixime | 0 | 0.2 |
| mycoplasma_genitalium | nalidixic_acid | 0 | 0 |
| vibrio_cholerae | sulfanilamide | 0.5 | 0.02 |
| vibrio_cholerae | penicillin_g | 0.3 | 1 |
| vibrio_cholerae | ampicillin | 0.8 | 1 |
| vibrio_cholerae | amoxicillin | 0.8 | 1 |
| vibrio_cholerae | piperacillin | 0.85 | 1 |
| vibrio_cholerae | ticarcillin | 0.8 | 1 |
| vibrio_cholerae | cephalexin | 0.7 | 0.3 |
| vibrio_cholerae | cefazolin | 0.75 | 0.3 |
| vibrio_cholerae | cefuroxime | 0.8 | 0.3 |
| vibrio_cholerae | ceftriaxone | 0.9 | 0.2 |
| vibrio_cholerae | ceftazidime | 0.85 | 0.2 |
| vibrio_cholerae | cefepime | 0.85 | 0.35 |
| vibrio_cholerae | ceftaroline | 0.1 | 0.002 |
| vibrio_cholerae | ceftolozane_tazobactam | 0.75 | 1 |
| vibrio_cholerae | cefiderocol | 0.75 | 1 |
| vibrio_cholerae | meropenem | 0.9 | 0.5 |
| vibrio_cholerae | imipenem_c | 0.9 | 0.5 |
| vibrio_cholerae | ertapenem | 0.9 | 0.5 |
| vibrio_cholerae | aztreonam | 0.8 | 0.003 |
| vibrio_cholerae | erythromycin | 0.7 | 1 |
| vibrio_cholerae | azithromycin | 0.8 | 1 |
| vibrio_cholerae | clarithromycin | 0.75 | 1 |
| vibrio_cholerae | gentamicin | 0.85 | 1 |
| vibrio_cholerae | tobramycin | 0.8 | 1 |
| vibrio_cholerae | amikacin | 0.85 | 1 |
| vibrio_cholerae | ciprofloxacin | 0.9 | 1 |
| vibrio_cholerae | levofloxacin | 0.85 | 1 |
| vibrio_cholerae | moxifloxacin | 0.75 | 1 |
| vibrio_cholerae | ofloxacin | 0.85 | 1 |
| vibrio_cholerae | tetracycline | 0.95 | 0.25 |
| vibrio_cholerae | doxycycline | 0.95 | 0.25 |
| vibrio_cholerae | minocycline | 0.9 | 0.25 |
| vibrio_cholerae | tigecycline | 0.7 | 1 |
| vibrio_cholerae | dalbavancin | 0 | 0.5 |
| vibrio_cholerae | linezolid | 0 | 0.5 |
| vibrio_cholerae | tedizolid | 0 | 0.5 |
| vibrio_cholerae | quinu_dalfo | 0 | 0.5 |
| vibrio_cholerae | trim_sulf | 0.8 | 0.04 |
| vibrio_cholerae | chloramphenicol | 0.8 | 1 |
| vibrio_cholerae | nitrofurantoin | 0.1 | 1 |
| vibrio_cholerae | fosfomycin | 0.1 | 1 |
| vibrio_cholerae | furazolidone | 0.7 | 1 |
| vibrio_cholerae | rifampicin | 0.7 | 1 |
| vibrio_cholerae | amoxicillin_clavulanate | 0.85 | 1 |
| vibrio_cholerae | piperacillin_tazobactam | 0.9 | 1 |
| vibrio_cholerae | ampicillin_sulbactam | 0.85 | 1 |
| vibrio_cholerae | ticarcillin_clavulanate | 0.85 | 1 |
| vibrio_cholerae | ceftazidime_avibactam | 0.9 | 0.5 |
| vibrio_cholerae | meropenem_vaborbactam | 0.9 | 0.5 |
| vibrio_cholerae | colistin | 0.3 | 0.5 |
| vibrio_cholerae | aztreonam_avibactam | 0.9 | 0.003 |
| vibrio_cholerae | cefixime | 0.75 | 0.2 |
| vibrio_cholerae | nalidixic_acid | 0.55 | 0 |
| neisseria_meningitidis | sulfanilamide | 0.8 | 0.02 |
| neisseria_meningitidis | penicillin_g | 0.95 | 6 |
| neisseria_meningitidis | ampicillin | 0.9 | 6 |
| neisseria_meningitidis | amoxicillin | 0.9 | 1 |
| neisseria_meningitidis | piperacillin | 0.85 | 1 |
| neisseria_meningitidis | ticarcillin | 0.8 | 1 |
| neisseria_meningitidis | cephalexin | 0.8 | 0.3 |
| neisseria_meningitidis | cefazolin | 0.85 | 0.3 |
| neisseria_meningitidis | cefuroxime | 0.9 | 0.3 |
| neisseria_meningitidis | ceftriaxone | 0.95 | 5 |
| neisseria_meningitidis | ceftazidime | 0.9 | 0.2 |
| neisseria_meningitidis | cefepime | 0.9 | 0.35 |
| neisseria_meningitidis | ceftaroline | 0.85 | 0.002 |
| neisseria_meningitidis | ceftolozane_tazobactam | 0.8 | 1 |
| neisseria_meningitidis | cefiderocol | 0.8 | 1 |
| neisseria_meningitidis | meropenem | 0.95 | 0.5 |
| neisseria_meningitidis | imipenem_c | 0.95 | 0.5 |
| neisseria_meningitidis | ertapenem | 0.95 | 0.5 |
| neisseria_meningitidis | aztreonam | 0.9 | 0.003 |
| neisseria_meningitidis | erythromycin | 0.7 | 1 |
| neisseria_meningitidis | azithromycin | 0.8 | 1 |
| neisseria_meningitidis | clarithromycin | 0.75 | 1 |
| neisseria_meningitidis | clindamycin | 0.1 | 1 |
| neisseria_meningitidis | gentamicin | 0.7 | 1 |
| neisseria_meningitidis | tobramycin | 0.7 | 1 |
| neisseria_meningitidis | amikacin | 0.7 | 1 |
| neisseria_meningitidis | ciprofloxacin | 0.9 | 15 |
| neisseria_meningitidis | levofloxacin | 0.85 | 1 |
| neisseria_meningitidis | moxifloxacin | 0.8 | 1 |
| neisseria_meningitidis | ofloxacin | 0.85 | 1 |
| neisseria_meningitidis | tetracycline | 0.8 | 0.25 |
| neisseria_meningitidis | doxycycline | 0.8 | 0.25 |
| neisseria_meningitidis | minocycline | 0.85 | 0.25 |
| neisseria_meningitidis | tigecycline | 0.8 | 1 |
| neisseria_meningitidis | dalbavancin | 0 | 0.5 |
| neisseria_meningitidis | linezolid | 0.1 | 0.5 |
| neisseria_meningitidis | tedizolid | 0.1 | 0.5 |
| neisseria_meningitidis | quinu_dalfo | 0.1 | 0.5 |
| neisseria_meningitidis | trim_sulf | 0.7 | 0.04 |
| neisseria_meningitidis | chloramphenicol | 0.85 | 18 |
| neisseria_meningitidis | nitrofurantoin | 0.65 | 1 |
| neisseria_meningitidis | fosfomycin | 0.75 | 1 |
| neisseria_meningitidis | retapamulin | 0.05 | 1 |
| neisseria_meningitidis | fusidic_a | 0.05 | 1 |
| neisseria_meningitidis | fidaxomicin | 0.1 | 1 |
| neisseria_meningitidis | furazolidone | 0.1 | 1 |
| neisseria_meningitidis | rifampicin | 0.85 | 12 |
| neisseria_meningitidis | amoxicillin_clavulanate | 0.9 | 1 |
| neisseria_meningitidis | piperacillin_tazobactam | 0.85 | 1 |
| neisseria_meningitidis | ampicillin_sulbactam | 0.9 | 1 |
| neisseria_meningitidis | ticarcillin_clavulanate | 0.8 | 1 |
| neisseria_meningitidis | ceftazidime_avibactam | 0.9 | 0.5 |
| neisseria_meningitidis | meropenem_vaborbactam | 0.95 | 0.5 |
| neisseria_meningitidis | colistin | 0 | 0.5 |
| neisseria_meningitidis | flucloxacillin | 0.7 | 1 |
| neisseria_meningitidis | aztreonam_avibactam | 0.9 | 0.003 |
| neisseria_meningitidis | cefixime | 0.8 | 0.2 |
| neisseria_meningitidis | nalidixic_acid | 0.5 | 0 |
| listeria_monocytogenes | sulfanilamide | 0.1 | 0.02 |
| listeria_monocytogenes | penicillin_g | 0.9 | 1 |
| listeria_monocytogenes | ampicillin | 0.95 | 6 |
| listeria_monocytogenes | amoxicillin | 0.95 | 1 |
| listeria_monocytogenes | piperacillin | 0.7 | 1 |
| listeria_monocytogenes | ticarcillin | 0.6 | 1 |
| listeria_monocytogenes | cephalexin | 0 | 0.3 |
| listeria_monocytogenes | cefazolin | 0 | 0.3 |
| listeria_monocytogenes | cefuroxime | 0 | 0.3 |
| listeria_monocytogenes | ceftriaxone | 0 | 0.2 |
| listeria_monocytogenes | ceftazidime | 0 | 0.2 |
| listeria_monocytogenes | cefepime | 0 | 0.35 |
| listeria_monocytogenes | ceftaroline | 0.1 | 0.002 |
| listeria_monocytogenes | meropenem | 0.7 | 0.5 |
| listeria_monocytogenes | imipenem_c | 0.7 | 0.5 |
| listeria_monocytogenes | ertapenem | 0.7 | 0.5 |
| listeria_monocytogenes | aztreonam | 0 | 0.003 |
| listeria_monocytogenes | erythromycin | 0.8 | 1 |
| listeria_monocytogenes | azithromycin | 0.85 | 1 |
| listeria_monocytogenes | clarithromycin | 0.8 | 1 |
| listeria_monocytogenes | clindamycin | 0.6 | 1 |
| listeria_monocytogenes | gentamicin | 0.7 | 1 |
| listeria_monocytogenes | tobramycin | 0.7 | 1 |
| listeria_monocytogenes | amikacin | 0.7 | 1 |
| listeria_monocytogenes | ciprofloxacin | 0.8 | 1 |
| listeria_monocytogenes | levofloxacin | 0.85 | 1 |
| listeria_monocytogenes | moxifloxacin | 0.8 | 1 |
| listeria_monocytogenes | ofloxacin | 0.8 | 1 |
| listeria_monocytogenes | tetracycline | 0.8 | 0.25 |
| listeria_monocytogenes | doxycycline | 0.85 | 0.25 |
| listeria_monocytogenes | minocycline | 0.85 | 0.25 |
| listeria_monocytogenes | tigecycline | 0.8 | 1 |
| listeria_monocytogenes | vancomycin | 0.8 | 1 |
| listeria_monocytogenes | teicoplanin | 0.8 | 1 |
| listeria_monocytogenes | dalbavancin | 0.8 | 0.5 |
| listeria_monocytogenes | linezolid | 0.8 | 0.5 |
| listeria_monocytogenes | tedizolid | 0.1 | 0.5 |
| listeria_monocytogenes | daptomycin | 0.1 | 1 |
| listeria_monocytogenes | quinu_dalfo | 0.6 | 0.5 |
| listeria_monocytogenes | trim_sulf | 0.9 | 1.5 |
| listeria_monocytogenes | chloramphenicol | 0.85 | 1 |
| listeria_monocytogenes | nitrofurantoin | 0.1 | 1 |
| listeria_monocytogenes | fosfomycin | 0.7 | 1 |
| listeria_monocytogenes | retapamulin | 0.1 | 1 |
| listeria_monocytogenes | fusidic_a | 0.1 | 1 |
| listeria_monocytogenes | fidaxomicin | 0.1 | 1 |
| listeria_monocytogenes | furazolidone | 0.1 | 1 |
| listeria_monocytogenes | rifampicin | 0.8 | 1 |
| listeria_monocytogenes | amoxicillin_clavulanate | 0.95 | 6 |
| listeria_monocytogenes | piperacillin_tazobactam | 0.7 | 1 |
| listeria_monocytogenes | ampicillin_sulbactam | 0.95 | 1 |
| listeria_monocytogenes | ticarcillin_clavulanate | 0.6 | 1 |
| listeria_monocytogenes | ceftazidime_avibactam | 0 | 0.5 |
| listeria_monocytogenes | meropenem_vaborbactam | 0.7 | 0.5 |
| listeria_monocytogenes | colistin | 0 | 0.5 |
| listeria_monocytogenes | flucloxacillin | 0.05 | 1 |
| listeria_monocytogenes | aztreonam_avibactam | 0 | 0.003 |
| listeria_monocytogenes | cefixime | 0 | 0.2 |
| listeria_monocytogenes | nalidixic_acid | 0 | 0 |
| clostridioides_difficile | sulfanilamide | 0 | 0.02 |
| clostridioides_difficile | penicillin_g | 0.8 | 1 |
| clostridioides_difficile | ampicillin | 0.8 | 1 |
| clostridioides_difficile | amoxicillin | 0.8 | 1 |
| clostridioides_difficile | piperacillin | 0.8 | 1 |
| clostridioides_difficile | ticarcillin | 0.6 | 1 |
| clostridioides_difficile | cephalexin | 0.1 | 0.3 |
| clostridioides_difficile | cefazolin | 0.1 | 0.3 |
| clostridioides_difficile | cefuroxime | 0 | 0.3 |
| clostridioides_difficile | ceftriaxone | 0 | 0.2 |
| clostridioides_difficile | ceftazidime | 0 | 0.2 |
| clostridioides_difficile | cefepime | 0 | 0.35 |
| clostridioides_difficile | ceftaroline | 0.6 | 0.002 |
| clostridioides_difficile | ceftolozane_tazobactam | 0.05 | 1 |
| clostridioides_difficile | meropenem | 0.8 | 0.5 |
| clostridioides_difficile | imipenem_c | 0.8 | 0.5 |
| clostridioides_difficile | ertapenem | 0.8 | 0.5 |
| clostridioides_difficile | aztreonam | 0 | 0.003 |
| clostridioides_difficile | erythromycin | 0.7 | 1 |
| clostridioides_difficile | azithromycin | 0.7 | 1 |
| clostridioides_difficile | clarithromycin | 0.7 | 1 |
| clostridioides_difficile | clindamycin | 0.7 | 1 |
| clostridioides_difficile | ciprofloxacin | 0.1 | 1 |
| clostridioides_difficile | levofloxacin | 0.1 | 1 |
| clostridioides_difficile | moxifloxacin | 0.7 | 1 |
| clostridioides_difficile | ofloxacin | 0.1 | 1 |
| clostridioides_difficile | tetracycline | 0.75 | 0.25 |
| clostridioides_difficile | doxycycline | 0.8 | 0.25 |
| clostridioides_difficile | minocycline | 0.8 | 0.25 |
| clostridioides_difficile | tigecycline | 0.85 | 1 |
| clostridioides_difficile | vancomycin | 0.95 | 10 |
| clostridioides_difficile | teicoplanin | 0.95 | 1 |
| clostridioides_difficile | dalbavancin | 0.85 | 0.5 |
| clostridioides_difficile | linezolid | 0.75 | 0.5 |
| clostridioides_difficile | tedizolid | 0.75 | 0.5 |
| clostridioides_difficile | daptomycin | 0.75 | 1 |
| clostridioides_difficile | quinu_dalfo | 0.65 | 0.5 |
| clostridioides_difficile | trim_sulf | 0 | 0.04 |
| clostridioides_difficile | chloramphenicol | 0.75 | 1 |
| clostridioides_difficile | nitrofurantoin | 0.1 | 1 |
| clostridioides_difficile | fosfomycin | 0.1 | 1 |
| clostridioides_difficile | retapamulin | 0.1 | 1 |
| clostridioides_difficile | fusidic_a | 0.85 | 1 |
| clostridioides_difficile | metronidazole | 0.9 | 5 |
| clostridioides_difficile | fidaxomicin | 1 | 1.05 |
| clostridioides_difficile | furazolidone | 0.1 | 1 |
| clostridioides_difficile | rifampicin | 0.9 | 1 |
| clostridioides_difficile | amoxicillin_clavulanate | 0.8 | 1 |
| clostridioides_difficile | piperacillin_tazobactam | 0.8 | 1 |
| clostridioides_difficile | ampicillin_sulbactam | 0.8 | 1 |
| clostridioides_difficile | ticarcillin_clavulanate | 0.6 | 1 |
| clostridioides_difficile | ceftazidime_avibactam | 0 | 0.5 |
| clostridioides_difficile | meropenem_vaborbactam | 0.8 | 0.5 |
| clostridioides_difficile | colistin | 0 | 0.5 |
| clostridioides_difficile | flucloxacillin | 0.01 | 1 |
| clostridioides_difficile | aztreonam_avibactam | 0 | 0.003 |
| clostridioides_difficile | cefixime | 0.05 | 0.2 |
| clostridioides_difficile | nalidixic_acid | 0 | 0 |
| bacteroides_fragilis | sulfanilamide | 0.05 | 0.02 |
| bacteroides_fragilis | penicillin_g | 0.1 | 1 |
| bacteroides_fragilis | ampicillin | 0.2 | 1 |
| bacteroides_fragilis | amoxicillin | 0.2 | 1 |
| bacteroides_fragilis | piperacillin | 0.7 | 1 |
| bacteroides_fragilis | ticarcillin | 0.6 | 1 |
| bacteroides_fragilis | cephalexin | 0.05 | 0.3 |
| bacteroides_fragilis | cefazolin | 0.05 | 0.3 |
| bacteroides_fragilis | cefuroxime | 0.2 | 0.3 |
| bacteroides_fragilis | ceftriaxone | 0.2 | 0.2 |
| bacteroides_fragilis | ceftazidime | 0.25 | 0.2 |
| bacteroides_fragilis | cefepime | 0.25 | 0.35 |
| bacteroides_fragilis | ceftaroline | 0.2 | 0.002 |
| bacteroides_fragilis | ceftolozane_tazobactam | 0.45 | 1 |
| bacteroides_fragilis | meropenem | 0.85 | 0.5 |
| bacteroides_fragilis | imipenem_c | 0.85 | 0.5 |
| bacteroides_fragilis | ertapenem | 0.8 | 0.5 |
| bacteroides_fragilis | aztreonam | 0 | 0.003 |
| bacteroides_fragilis | erythromycin | 0.6 | 1 |
| bacteroides_fragilis | azithromycin | 0.6 | 1 |
| bacteroides_fragilis | clarithromycin | 0.6 | 1 |
| bacteroides_fragilis | clindamycin | 0.85 | 1 |
| bacteroides_fragilis | ciprofloxacin | 0.25 | 1 |
| bacteroides_fragilis | levofloxacin | 0.35 | 1 |
| bacteroides_fragilis | moxifloxacin | 0.8 | 1 |
| bacteroides_fragilis | ofloxacin | 0.25 | 1 |
| bacteroides_fragilis | tetracycline | 0.75 | 0.25 |
| bacteroides_fragilis | doxycycline | 0.8 | 0.25 |
| bacteroides_fragilis | minocycline | 0.8 | 0.25 |
| bacteroides_fragilis | tigecycline | 0.85 | 1 |
| bacteroides_fragilis | vancomycin | 0.05 | 1 |
| bacteroides_fragilis | teicoplanin | 0.05 | 1 |
| bacteroides_fragilis | dalbavancin | 0.05 | 0.5 |
| bacteroides_fragilis | linezolid | 0.65 | 0.5 |
| bacteroides_fragilis | tedizolid | 0.65 | 0.5 |
| bacteroides_fragilis | quinu_dalfo | 0.6 | 0.5 |
| bacteroides_fragilis | trim_sulf | 0.3 | 0.04 |
| bacteroides_fragilis | chloramphenicol | 0.7 | 1 |
| bacteroides_fragilis | nitrofurantoin | 0.05 | 1 |
| bacteroides_fragilis | fosfomycin | 0.1 | 1 |
| bacteroides_fragilis | retapamulin | 0.05 | 1 |
| bacteroides_fragilis | fusidic_a | 0.05 | 1 |
| bacteroides_fragilis | metronidazole | 0.95 | 15 |
| bacteroides_fragilis | fidaxomicin | 0.1 | 1 |
| bacteroides_fragilis | furazolidone | 0.05 | 1 |
| bacteroides_fragilis | rifampicin | 0.8 | 1 |
| bacteroides_fragilis | amoxicillin_clavulanate | 0.75 | 6 |
| bacteroides_fragilis | piperacillin_tazobactam | 0.85 | 10 |
| bacteroides_fragilis | ampicillin_sulbactam | 0.75 | 1 |
| bacteroides_fragilis | ticarcillin_clavulanate | 0.8 | 1 |
| bacteroides_fragilis | ceftazidime_avibactam | 0.5 | 0.5 |
| bacteroides_fragilis | meropenem_vaborbactam | 0.85 | 0.5 |
| bacteroides_fragilis | colistin | 0 | 0.5 |
| bacteroides_fragilis | flucloxacillin | 0.01 | 1 |
| bacteroides_fragilis | aztreonam_avibactam | 0 | 0.003 |
| bacteroides_fragilis | cefixime | 0 | 0.2 |
| bacteroides_fragilis | nalidixic_acid | 0 | 0 |
| campylobacter_jejuni | sulfanilamide | 0.1 | 0.02 |
| campylobacter_jejuni | penicillin_g | 0.1 | 1 |
| campylobacter_jejuni | ampicillin | 0.55 | 1 |
| campylobacter_jejuni | amoxicillin | 0.7 | 1 |
| campylobacter_jejuni | piperacillin | 0.1 | 1 |
| campylobacter_jejuni | ticarcillin | 0.35 | 1 |
| campylobacter_jejuni | cephalexin | 0.1 | 0.3 |
| campylobacter_jejuni | cefazolin | 0.1 | 0.3 |
| campylobacter_jejuni | cefuroxime | 0.1 | 0.3 |
| campylobacter_jejuni | ceftriaxone | 0.45 | 0.2 |
| campylobacter_jejuni | ceftazidime | 0.5 | 0.2 |
| campylobacter_jejuni | cefepime | 0.75 | 0.35 |
| campylobacter_jejuni | ceftaroline | 0.1 | 0.002 |
| campylobacter_jejuni | ceftolozane_tazobactam | 0.1 | 1 |
| campylobacter_jejuni | cefiderocol | 0.1 | 1 |
| campylobacter_jejuni | meropenem | 0.95 | 0.5 |
| campylobacter_jejuni | imipenem_c | 0.95 | 0.5 |
| campylobacter_jejuni | ertapenem | 0.9 | 0.5 |
| campylobacter_jejuni | aztreonam | 0.1 | 0.003 |
| campylobacter_jejuni | erythromycin | 0.85 | 5 |
| campylobacter_jejuni | azithromycin | 0.9 | 3 |
| campylobacter_jejuni | clarithromycin | 0.85 | 1 |
| campylobacter_jejuni | clindamycin | 0.7 | 1 |
| campylobacter_jejuni | gentamicin | 0.85 | 1 |
| campylobacter_jejuni | tobramycin | 0.8 | 1 |
| campylobacter_jejuni | amikacin | 0.85 | 1 |
| campylobacter_jejuni | ciprofloxacin | 0.9 | 4 |
| campylobacter_jejuni | levofloxacin | 0.85 | 1 |
| campylobacter_jejuni | moxifloxacin | 0.8 | 1 |
| campylobacter_jejuni | ofloxacin | 0.85 | 1 |
| campylobacter_jejuni | tetracycline | 0.85 | 0.25 |
| campylobacter_jejuni | doxycycline | 0.9 | 0.25 |
| campylobacter_jejuni | minocycline | 0.85 | 0.25 |
| campylobacter_jejuni | tigecycline | 0.9 | 1 |
| campylobacter_jejuni | dalbavancin | 0 | 0.5 |
| campylobacter_jejuni | linezolid | 0 | 0.5 |
| campylobacter_jejuni | tedizolid | 0 | 0.5 |
| campylobacter_jejuni | quinu_dalfo | 0 | 0.5 |
| campylobacter_jejuni | trim_sulf | 0.1 | 0.04 |
| campylobacter_jejuni | chloramphenicol | 0.8 | 1 |
| campylobacter_jejuni | nitrofurantoin | 0.8 | 1 |
| campylobacter_jejuni | fosfomycin | 0.4 | 1 |
| campylobacter_jejuni | metronidazole | 0.05 | 1 |
| campylobacter_jejuni | furazolidone | 0.8 | 1 |
| campylobacter_jejuni | rifampicin | 0.1 | 1 |
| campylobacter_jejuni | amoxicillin_clavulanate | 0.9 | 1 |
| campylobacter_jejuni | piperacillin_tazobactam | 0.1 | 1 |
| campylobacter_jejuni | ampicillin_sulbactam | 0.4 | 1 |
| campylobacter_jejuni | ticarcillin_clavulanate | 0.35 | 1 |
| campylobacter_jejuni | ceftazidime_avibactam | 0.5 | 0.5 |
| campylobacter_jejuni | meropenem_vaborbactam | 0.95 | 0.5 |
| campylobacter_jejuni | colistin | 0.05 | 0.5 |
| campylobacter_jejuni | aztreonam_avibactam | 0.1 | 0.003 |
| campylobacter_jejuni | cefixime | 0.1 | 0.2 |
| campylobacter_jejuni | nalidixic_acid | 0.6 | 0 |
| enterobacter_cloacae | sulfanilamide | 0.5 | 0.02 |
| enterobacter_cloacae | penicillin_g | 0.1 | 1 |
| enterobacter_cloacae | ampicillin | 0.1 | 1 |
| enterobacter_cloacae | amoxicillin | 0.1 | 1 |
| enterobacter_cloacae | piperacillin | 0.75 | 1 |
| enterobacter_cloacae | ticarcillin | 0.7 | 1 |
| enterobacter_cloacae | cephalexin | 0.1 | 0.3 |
| enterobacter_cloacae | cefazolin | 0.1 | 0.3 |
| enterobacter_cloacae | cefuroxime | 0.6 | 0.3 |
| enterobacter_cloacae | ceftriaxone | 0.8 | 0.2 |
| enterobacter_cloacae | ceftazidime | 0.8 | 0.2 |
| enterobacter_cloacae | cefepime | 0.85 | 2.5 |
| enterobacter_cloacae | ceftaroline | 0.1 | 0.002 |
| enterobacter_cloacae | ceftolozane_tazobactam | 0.8 | 1 |
| enterobacter_cloacae | cefiderocol | 0.8 | 1 |
| enterobacter_cloacae | meropenem | 0.95 | 50 |
| enterobacter_cloacae | imipenem_c | 0.95 | 30 |
| enterobacter_cloacae | ertapenem | 0.9 | 30 |
| enterobacter_cloacae | aztreonam | 0.8 | 0.003 |
| enterobacter_cloacae | gentamicin | 0.85 | 10 |
| enterobacter_cloacae | tobramycin | 0.8 | 1 |
| enterobacter_cloacae | amikacin | 0.9 | 1 |
| enterobacter_cloacae | ciprofloxacin | 0.9 | 1 |
| enterobacter_cloacae | levofloxacin | 0.85 | 1 |
| enterobacter_cloacae | moxifloxacin | 0.7 | 1 |
| enterobacter_cloacae | ofloxacin | 0.8 | 1 |
| enterobacter_cloacae | tetracycline | 0.8 | 0.25 |
| enterobacter_cloacae | doxycycline | 0.85 | 0.25 |
| enterobacter_cloacae | minocycline | 0.85 | 0.25 |
| enterobacter_cloacae | tigecycline | 0.8 | 1 |
| enterobacter_cloacae | dalbavancin | 0 | 0.5 |
| enterobacter_cloacae | linezolid | 0 | 0.5 |
| enterobacter_cloacae | tedizolid | 0 | 0.5 |
| enterobacter_cloacae | quinu_dalfo | 0 | 0.5 |
| enterobacter_cloacae | trim_sulf | 0.85 | 0.04 |
| enterobacter_cloacae | chloramphenicol | 0.8 | 1 |
| enterobacter_cloacae | nitrofurantoin | 0.7 | 1 |
| enterobacter_cloacae | fosfomycin | 0.5 | 1 |
| enterobacter_cloacae | furazolidone | 0.1 | 1 |
| enterobacter_cloacae | rifampicin | 0.1 | 1 |
| enterobacter_cloacae | amoxicillin_clavulanate | 0.1 | 6 |
| enterobacter_cloacae | piperacillin_tazobactam | 0.85 | 10 |
| enterobacter_cloacae | ampicillin_sulbactam | 0.1 | 1 |
| enterobacter_cloacae | ticarcillin_clavulanate | 0.8 | 1 |
| enterobacter_cloacae | ceftazidime_avibactam | 0.9 | 0.5 |
| enterobacter_cloacae | meropenem_vaborbactam | 0.95 | 0.5 |
| enterobacter_cloacae | colistin | 0.7 | 0.5 |
| enterobacter_cloacae | aztreonam_avibactam | 1 | 0.003 |
| enterobacter_cloacae | cefixime | 0.1 | 0.2 |
| enterobacter_cloacae | nalidixic_acid | 0.5 | 0 |
| yersinia_enterocolitica | sulfanilamide | 0.5 | 0.02 |
| yersinia_enterocolitica | penicillin_g | 0.02 | 1 |
| yersinia_enterocolitica | ampicillin | 0.02 | 1 |
| yersinia_enterocolitica | amoxicillin | 0.02 | 1 |
| yersinia_enterocolitica | piperacillin | 0.75 | 1 |
| yersinia_enterocolitica | ticarcillin | 0.1 | 1 |
| yersinia_enterocolitica | cephalexin | 0.1 | 0.3 |
| yersinia_enterocolitica | cefazolin | 0.1 | 0.3 |
| yersinia_enterocolitica | cefuroxime | 0.7 | 0.3 |
| yersinia_enterocolitica | ceftriaxone | 0.9 | 0.2 |
| yersinia_enterocolitica | ceftazidime | 0.85 | 0.2 |
| yersinia_enterocolitica | cefepime | 0.85 | 0.35 |
| yersinia_enterocolitica | ceftaroline | 0.1 | 0.002 |
| yersinia_enterocolitica | ceftolozane_tazobactam | 0.75 | 1 |
| yersinia_enterocolitica | cefiderocol | 0.75 | 1 |
| yersinia_enterocolitica | meropenem | 0.95 | 0.5 |
| yersinia_enterocolitica | imipenem_c | 0.95 | 0.5 |
| yersinia_enterocolitica | ertapenem | 0.95 | 0.5 |
| yersinia_enterocolitica | aztreonam | 0.85 | 0.003 |
| yersinia_enterocolitica | erythromycin | 0.1 | 1 |
| yersinia_enterocolitica | azithromycin | 0.7 | 1 |
| yersinia_enterocolitica | clarithromycin | 0.1 | 1 |
| yersinia_enterocolitica | gentamicin | 0.85 | 1 |
| yersinia_enterocolitica | tobramycin | 0.8 | 1 |
| yersinia_enterocolitica | amikacin | 0.9 | 1 |
| yersinia_enterocolitica | ciprofloxacin | 0.9 | 1 |
| yersinia_enterocolitica | levofloxacin | 0.85 | 1 |
| yersinia_enterocolitica | moxifloxacin | 0.7 | 1 |
| yersinia_enterocolitica | ofloxacin | 0.8 | 1 |
| yersinia_enterocolitica | tetracycline | 0.8 | 0.25 |
| yersinia_enterocolitica | doxycycline | 0.85 | 2 |
| yersinia_enterocolitica | minocycline | 0.85 | 0.25 |
| yersinia_enterocolitica | tigecycline | 0.7 | 1 |
| yersinia_enterocolitica | dalbavancin | 0 | 0.5 |
| yersinia_enterocolitica | linezolid | 0 | 0.5 |
| yersinia_enterocolitica | tedizolid | 0 | 0.5 |
| yersinia_enterocolitica | quinu_dalfo | 0 | 0.5 |
| yersinia_enterocolitica | trim_sulf | 0.9 | 0.04 |
| yersinia_enterocolitica | chloramphenicol | 0.85 | 1 |
| yersinia_enterocolitica | nitrofurantoin | 0.7 | 1 |
| yersinia_enterocolitica | fosfomycin | 0.5 | 1 |
| yersinia_enterocolitica | furazolidone | 0.1 | 1 |
| yersinia_enterocolitica | rifampicin | 0.1 | 1 |
| yersinia_enterocolitica | amoxicillin_clavulanate | 0.1 | 1 |
| yersinia_enterocolitica | piperacillin_tazobactam | 0.85 | 1 |
| yersinia_enterocolitica | ampicillin_sulbactam | 0.1 | 1 |
| yersinia_enterocolitica | ticarcillin_clavulanate | 0.8 | 1 |
| yersinia_enterocolitica | ceftazidime_avibactam | 0.95 | 0.5 |
| yersinia_enterocolitica | meropenem_vaborbactam | 0.95 | 0.5 |
| yersinia_enterocolitica | colistin | 0.7 | 0.5 |
| yersinia_enterocolitica | aztreonam_avibactam | 0.9 | 0.003 |
| yersinia_enterocolitica | cefixime | 0.75 | 0.2 |
| yersinia_enterocolitica | nalidixic_acid | 0.6 | 0 |
| moraxella_catarrhalis | sulfanilamide | 0.1 | 0.02 |
| moraxella_catarrhalis | penicillin_g | 0.9 | 1 |
| moraxella_catarrhalis | ampicillin | 0.9 | 1 |
| moraxella_catarrhalis | amoxicillin | 0.9 | 6 |
| moraxella_catarrhalis | piperacillin | 0.8 | 1 |
| moraxella_catarrhalis | ticarcillin | 0.8 | 1 |
| moraxella_catarrhalis | cephalexin | 0.8 | 0.3 |
| moraxella_catarrhalis | cefazolin | 0.85 | 0.3 |
| moraxella_catarrhalis | cefuroxime | 0.9 | 0.3 |
| moraxella_catarrhalis | ceftriaxone | 0.95 | 0.2 |
| moraxella_catarrhalis | ceftazidime | 0.9 | 0.2 |
| moraxella_catarrhalis | cefepime | 0.9 | 0.35 |
| moraxella_catarrhalis | ceftaroline | 0.85 | 0.002 |
| moraxella_catarrhalis | ceftolozane_tazobactam | 0.8 | 1 |
| moraxella_catarrhalis | cefiderocol | 0.8 | 1 |
| moraxella_catarrhalis | meropenem | 0.95 | 0.5 |
| moraxella_catarrhalis | imipenem_c | 0.95 | 0.5 |
| moraxella_catarrhalis | ertapenem | 0.95 | 0.5 |
| moraxella_catarrhalis | aztreonam | 0.9 | 0.003 |
| moraxella_catarrhalis | erythromycin | 0.8 | 1 |
| moraxella_catarrhalis | azithromycin | 0.85 | 5 |
| moraxella_catarrhalis | clarithromycin | 0.8 | 5 |
| moraxella_catarrhalis | gentamicin | 0.7 | 1 |
| moraxella_catarrhalis | tobramycin | 0.7 | 1 |
| moraxella_catarrhalis | amikacin | 0.7 | 1 |
| moraxella_catarrhalis | ciprofloxacin | 0.9 | 1 |
| moraxella_catarrhalis | levofloxacin | 0.85 | 4 |
| moraxella_catarrhalis | moxifloxacin | 0.8 | 1 |
| moraxella_catarrhalis | ofloxacin | 0.85 | 1 |
| moraxella_catarrhalis | tetracycline | 0.8 | 0.25 |
| moraxella_catarrhalis | doxycycline | 0.8 | 0.25 |
| moraxella_catarrhalis | minocycline | 0.85 | 0.25 |
| moraxella_catarrhalis | tigecycline | 0.85 | 1 |
| moraxella_catarrhalis | dalbavancin | 0 | 0.5 |
| moraxella_catarrhalis | linezolid | 0 | 0.5 |
| moraxella_catarrhalis | tedizolid | 0 | 0.5 |
| moraxella_catarrhalis | quinu_dalfo | 0.1 | 0.5 |
| moraxella_catarrhalis | trim_sulf | 0.95 | 0.04 |
| moraxella_catarrhalis | chloramphenicol | 0.85 | 1 |
| moraxella_catarrhalis | nitrofurantoin | 0.1 | 1 |
| moraxella_catarrhalis | fosfomycin | 0.1 | 1 |
| moraxella_catarrhalis | retapamulin | 0.8 | 1 |
| moraxella_catarrhalis | fusidic_a | 0.6 | 1 |
| moraxella_catarrhalis | fidaxomicin | 0.1 | 1 |
| moraxella_catarrhalis | furazolidone | 0.1 | 1 |
| moraxella_catarrhalis | rifampicin | 0.7 | 1 |
| moraxella_catarrhalis | amoxicillin_clavulanate | 0.9 | 16 |
| moraxella_catarrhalis | piperacillin_tazobactam | 0.8 | 1 |
| moraxella_catarrhalis | ampicillin_sulbactam | 0.9 | 1 |
| moraxella_catarrhalis | ticarcillin_clavulanate | 0.8 | 1 |
| moraxella_catarrhalis | ceftazidime_avibactam | 0.9 | 0.5 |
| moraxella_catarrhalis | meropenem_vaborbactam | 0.95 | 0.5 |
| moraxella_catarrhalis | colistin | 0 | 0.5 |
| moraxella_catarrhalis | flucloxacillin | 0.01 | 1 |
| moraxella_catarrhalis | aztreonam_avibactam | 0.9 | 0.003 |
| moraxella_catarrhalis | cefixime | 0.8 | 0.2 |
| moraxella_catarrhalis | nalidixic_acid | 0 | 0 |
| treponema_pallidum | sulfanilamide | 0.1 | 0.02 |
| treponema_pallidum | penicillin_g | 1 | 6 |
| treponema_pallidum | ampicillin | 0.95 | 1 |
| treponema_pallidum | amoxicillin | 0.95 | 1 |
| treponema_pallidum | piperacillin | 0.9 | 1 |
| treponema_pallidum | ticarcillin | 0.9 | 1 |
| treponema_pallidum | cephalexin | 0.9 | 0.3 |
| treponema_pallidum | cefazolin | 0.9 | 0.3 |
| treponema_pallidum | cefuroxime | 0.95 | 0.3 |
| treponema_pallidum | ceftriaxone | 0.95 | 0.2 |
| treponema_pallidum | ceftazidime | 0.9 | 0.2 |
| treponema_pallidum | cefepime | 0.9 | 0.35 |
| treponema_pallidum | ceftaroline | 0.9 | 0.002 |
| treponema_pallidum | ceftolozane_tazobactam | 0.1 | 1 |
| treponema_pallidum | cefiderocol | 0.1 | 1 |
| treponema_pallidum | meropenem | 0.95 | 0.5 |
| treponema_pallidum | imipenem_c | 0.95 | 0.5 |
| treponema_pallidum | ertapenem | 0.95 | 0.5 |
| treponema_pallidum | aztreonam | 0.9 | 0.003 |
| treponema_pallidum | erythromycin | 0.8 | 0.75 |
| treponema_pallidum | azithromycin | 0.85 | 0.5 |
| treponema_pallidum | clarithromycin | 0.8 | 0.25 |
| treponema_pallidum | clindamycin | 0.1 | 1 |
| treponema_pallidum | gentamicin | 0.1 | 1 |
| treponema_pallidum | tobramycin | 0.1 | 1 |
| treponema_pallidum | amikacin | 0.1 | 1 |
| treponema_pallidum | tetracycline | 0.8 | 0.25 |
| treponema_pallidum | doxycycline | 0.8 | 2 |
| treponema_pallidum | minocycline | 0.85 | 0.25 |
| treponema_pallidum | tigecycline | 0.1 | 1 |
| treponema_pallidum | vancomycin | 0.1 | 1 |
| treponema_pallidum | teicoplanin | 0.1 | 1 |
| treponema_pallidum | dalbavancin | 0.8 | 0.5 |
| treponema_pallidum | linezolid | 0.8 | 0.5 |
| treponema_pallidum | tedizolid | 0.8 | 0.5 |
| treponema_pallidum | daptomycin | 0.1 | 1 |
| treponema_pallidum | quinu_dalfo | 0.1 | 0.5 |
| treponema_pallidum | trim_sulf | 0.1 | 0.04 |
| treponema_pallidum | chloramphenicol | 0.8 | 1 |
| treponema_pallidum | nitrofurantoin | 0.1 | 1 |
| treponema_pallidum | fosfomycin | 0.1 | 1 |
| treponema_pallidum | retapamulin | 0.05 | 1 |
| treponema_pallidum | fusidic_a | 0.05 | 1 |
| treponema_pallidum | fidaxomicin | 0.1 | 1 |
| treponema_pallidum | furazolidone | 0.1 | 1 |
| treponema_pallidum | amoxicillin_clavulanate | 0.95 | 1 |
| treponema_pallidum | piperacillin_tazobactam | 0.9 | 1 |
| treponema_pallidum | ampicillin_sulbactam | 0.95 | 1 |
| treponema_pallidum | ticarcillin_clavulanate | 0.9 | 1 |
| treponema_pallidum | ceftazidime_avibactam | 0.9 | 0.5 |
| treponema_pallidum | meropenem_vaborbactam | 0.95 | 0.5 |
| treponema_pallidum | colistin | 0.05 | 0.5 |
| treponema_pallidum | flucloxacillin | 0.01 | 1 |
| treponema_pallidum | aztreonam_avibactam | 0.9 | 0.003 |
| treponema_pallidum | cefixime | 0.9 | 0.2 |
| treponema_pallidum | nalidixic_acid | 0 | 0 |
| bordetella_pertussis | sulfanilamide | 0.1 | 0.02 |
| bordetella_pertussis | penicillin_g | 0.1 | 1 |
| bordetella_pertussis | ampicillin | 0.75 | 1 |
| bordetella_pertussis | amoxicillin | 0.75 | 1 |
| bordetella_pertussis | piperacillin | 0.85 | 1 |
| bordetella_pertussis | ticarcillin | 0.1 | 1 |
| bordetella_pertussis | cephalexin | 0.1 | 0.3 |
| bordetella_pertussis | cefazolin | 0.1 | 0.3 |
| bordetella_pertussis | cefuroxime | 0.1 | 0.3 |
| bordetella_pertussis | ceftriaxone | 0.85 | 0.2 |
| bordetella_pertussis | ceftazidime | 0.8 | 0.2 |
| bordetella_pertussis | cefepime | 0.1 | 0.35 |
| bordetella_pertussis | ceftaroline | 0.1 | 0.002 |
| bordetella_pertussis | ceftolozane_tazobactam | 0.8 | 1 |
| bordetella_pertussis | cefiderocol | 0.8 | 1 |
| bordetella_pertussis | meropenem | 0.8 | 0.5 |
| bordetella_pertussis | imipenem_c | 0.8 | 0.5 |
| bordetella_pertussis | ertapenem | 0.1 | 0.5 |
| bordetella_pertussis | aztreonam | 0.1 | 0.003 |
| bordetella_pertussis | erythromycin | 0.9 | 7 |
| bordetella_pertussis | azithromycin | 0.95 | 8 |
| bordetella_pertussis | clarithromycin | 0.9 | 7 |
| bordetella_pertussis | clindamycin | 0.65 | 1 |
| bordetella_pertussis | gentamicin | 0.7 | 1 |
| bordetella_pertussis | tobramycin | 0.7 | 1 |
| bordetella_pertussis | amikacin | 0.7 | 1 |
| bordetella_pertussis | ciprofloxacin | 0.7 | 1 |
| bordetella_pertussis | levofloxacin | 0.75 | 1 |
| bordetella_pertussis | moxifloxacin | 0.75 | 1 |
| bordetella_pertussis | ofloxacin | 0.7 | 1 |
| bordetella_pertussis | tetracycline | 0.7 | 0.25 |
| bordetella_pertussis | doxycycline | 0.75 | 1.5 |
| bordetella_pertussis | minocycline | 0.75 | 0.25 |
| bordetella_pertussis | tigecycline | 0.1 | 1 |
| bordetella_pertussis | dalbavancin | 0 | 0.5 |
| bordetella_pertussis | linezolid | 0.1 | 0.5 |
| bordetella_pertussis | tedizolid | 0.1 | 0.5 |
| bordetella_pertussis | quinu_dalfo | 0.1 | 0.5 |
| bordetella_pertussis | trim_sulf | 0.9 | 0.03 |
| bordetella_pertussis | chloramphenicol | 0.8 | 1 |
| bordetella_pertussis | nitrofurantoin | 0.1 | 1 |
| bordetella_pertussis | fosfomycin | 0.1 | 1 |
| bordetella_pertussis | retapamulin | 0.05 | 1 |
| bordetella_pertussis | fusidic_a | 0.05 | 1 |
| bordetella_pertussis | fidaxomicin | 0.1 | 1 |
| bordetella_pertussis | furazolidone | 0.1 | 1 |
| bordetella_pertussis | rifampicin | 0.7 | 1 |
| bordetella_pertussis | amoxicillin_clavulanate | 0.75 | 1 |
| bordetella_pertussis | piperacillin_tazobactam | 0.85 | 1 |
| bordetella_pertussis | ampicillin_sulbactam | 0.75 | 1 |
| bordetella_pertussis | ticarcillin_clavulanate | 0.1 | 1 |
| bordetella_pertussis | ceftazidime_avibactam | 0.8 | 0.5 |
| bordetella_pertussis | meropenem_vaborbactam | 0.8 | 0.5 |
| bordetella_pertussis | colistin | 0.05 | 0.5 |
| bordetella_pertussis | flucloxacillin | 0.01 | 1 |
| bordetella_pertussis | aztreonam_avibactam | 0.1 | 0.003 |
| bordetella_pertussis | cefixime | 0.8 | 0.2 |
| bordetella_pertussis | nalidixic_acid | 0 | 0 |
| helicobacter_pylori | sulfanilamide | 0.1 | 0.02 |
| helicobacter_pylori | penicillin_g | 0.75 | 1 |
| helicobacter_pylori | ampicillin | 0.7 | 1 |
| helicobacter_pylori | amoxicillin | 0.85 | 12 |
| helicobacter_pylori | piperacillin | 0.7 | 1 |
| helicobacter_pylori | ticarcillin | 0.65 | 1 |
| helicobacter_pylori | cephalexin | 0.05 | 0.3 |
| helicobacter_pylori | cefazolin | 0.1 | 0.3 |
| helicobacter_pylori | cefuroxime | 0.8 | 0.3 |
| helicobacter_pylori | ceftriaxone | 0.7 | 0.2 |
| helicobacter_pylori | ceftazidime | 0.6 | 0.2 |
| helicobacter_pylori | cefepime | 0.1 | 0.35 |
| helicobacter_pylori | ceftaroline | 0.1 | 0.002 |
| helicobacter_pylori | ceftolozane_tazobactam | 0.05 | 1 |
| helicobacter_pylori | cefiderocol | 0.05 | 1 |
| helicobacter_pylori | meropenem | 0.8 | 0.5 |
| helicobacter_pylori | imipenem_c | 0.8 | 0.5 |
| helicobacter_pylori | ertapenem | 0.1 | 0.5 |
| helicobacter_pylori | aztreonam | 0.1 | 0.003 |
| helicobacter_pylori | erythromycin | 0.8 | 1 |
| helicobacter_pylori | azithromycin | 0.85 | 1 |
| helicobacter_pylori | clarithromycin | 0.8 | 3 |
| helicobacter_pylori | clindamycin | 0.1 | 1 |
| helicobacter_pylori | gentamicin | 0.7 | 1 |
| helicobacter_pylori | tobramycin | 0.1 | 1 |
| helicobacter_pylori | amikacin | 0.1 | 1 |
| helicobacter_pylori | ciprofloxacin | 0.7 | 1 |
| helicobacter_pylori | levofloxacin | 0.7 | 5 |
| helicobacter_pylori | moxifloxacin | 0.75 | 1 |
| helicobacter_pylori | ofloxacin | 0.7 | 1 |
| helicobacter_pylori | tetracycline | 0.8 | 2 |
| helicobacter_pylori | doxycycline | 0.8 | 0.25 |
| helicobacter_pylori | minocycline | 0.85 | 0.25 |
| helicobacter_pylori | tigecycline | 0.8 | 1 |
| helicobacter_pylori | dalbavancin | 0 | 0.5 |
| helicobacter_pylori | linezolid | 0.6 | 0.5 |
| helicobacter_pylori | tedizolid | 0.1 | 0.5 |
| helicobacter_pylori | quinu_dalfo | 0.1 | 0.5 |
| helicobacter_pylori | trim_sulf | 0.1 | 0.04 |
| helicobacter_pylori | chloramphenicol | 0.7 | 1 |
| helicobacter_pylori | nitrofurantoin | 0.1 | 1 |
| helicobacter_pylori | fosfomycin | 0.6 | 1 |
| helicobacter_pylori | retapamulin | 0.05 | 1 |
| helicobacter_pylori | fusidic_a | 0.05 | 1 |
| helicobacter_pylori | metronidazole | 0.8 | 10 |
| helicobacter_pylori | fidaxomicin | 0.1 | 1 |
| helicobacter_pylori | furazolidone | 0.85 | 6 |
| helicobacter_pylori | rifampicin | 0.75 | 1 |
| helicobacter_pylori | amoxicillin_clavulanate | 0.85 | 1 |
| helicobacter_pylori | piperacillin_tazobactam | 0.7 | 1 |
| helicobacter_pylori | ampicillin_sulbactam | 0.7 | 1 |
| helicobacter_pylori | ticarcillin_clavulanate | 0.65 | 1 |
| helicobacter_pylori | ceftazidime_avibactam | 0.6 | 0.5 |
| helicobacter_pylori | meropenem_vaborbactam | 0.8 | 0.5 |
| helicobacter_pylori | colistin | 0 | 0.5 |
| helicobacter_pylori | flucloxacillin | 0.01 | 1 |
| helicobacter_pylori | aztreonam_avibactam | 0.1 | 0.003 |
| helicobacter_pylori | cefixime | 0.6 | 0.2 |
| helicobacter_pylori | nalidixic_acid | 0 | 0 |
| mdr_mycobacterium_tuberculosis | sulfanilamide | 0.1 | 0.02 |
| mdr_mycobacterium_tuberculosis | penicillin_g | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | ampicillin | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | amoxicillin | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | piperacillin | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | ticarcillin | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | cephalexin | 0.05 | 0.3 |
| mdr_mycobacterium_tuberculosis | cefazolin | 0.05 | 0.3 |
| mdr_mycobacterium_tuberculosis | cefuroxime | 0.05 | 0.3 |
| mdr_mycobacterium_tuberculosis | ceftriaxone | 0.05 | 0.2 |
| mdr_mycobacterium_tuberculosis | ceftazidime | 0.05 | 0.2 |
| mdr_mycobacterium_tuberculosis | cefepime | 0.05 | 0.35 |
| mdr_mycobacterium_tuberculosis | ceftaroline | 0.05 | 0.002 |
| mdr_mycobacterium_tuberculosis | ceftolozane_tazobactam | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | cefiderocol | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | meropenem | 0.05 | 0.5 |
| mdr_mycobacterium_tuberculosis | imipenem_c | 0.2 | 0.5 |
| mdr_mycobacterium_tuberculosis | ertapenem | 0.2 | 0.5 |
| mdr_mycobacterium_tuberculosis | aztreonam | 0.2 | 0.003 |
| mdr_mycobacterium_tuberculosis | gentamicin | 0.15 | 1 |
| mdr_mycobacterium_tuberculosis | tobramycin | 0.15 | 1 |
| mdr_mycobacterium_tuberculosis | amikacin | 0.75 | 1 |
| mdr_mycobacterium_tuberculosis | ciprofloxacin | 0.7 | 1 |
| mdr_mycobacterium_tuberculosis | levofloxacin | 0.85 | 1 |
| mdr_mycobacterium_tuberculosis | moxifloxacin | 0.85 | 1 |
| mdr_mycobacterium_tuberculosis | ofloxacin | 0.7 | 1 |
| mdr_mycobacterium_tuberculosis | tetracycline | 0 | 0.25 |
| mdr_mycobacterium_tuberculosis | doxycycline | 0 | 0.25 |
| mdr_mycobacterium_tuberculosis | minocycline | 0.6 | 0.25 |
| mdr_mycobacterium_tuberculosis | tigecycline | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | vancomycin | 0.08 | 1 |
| mdr_mycobacterium_tuberculosis | teicoplanin | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | dalbavancin | 0.1 | 0.5 |
| mdr_mycobacterium_tuberculosis | linezolid | 0.85 | 0.5 |
| mdr_mycobacterium_tuberculosis | tedizolid | 0.8 | 0.5 |
| mdr_mycobacterium_tuberculosis | daptomycin | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | quinu_dalfo | 0.1 | 0.5 |
| mdr_mycobacterium_tuberculosis | trim_sulf | 0.5 | 0.04 |
| mdr_mycobacterium_tuberculosis | nitrofurantoin | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | retapamulin | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | fusidic_a | 0.5 | 1 |
| mdr_mycobacterium_tuberculosis | metronidazole | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | fidaxomicin | 0.6 | 1 |
| mdr_mycobacterium_tuberculosis | furazolidone | 0.1 | 1 |
| mdr_mycobacterium_tuberculosis | rifampicin | 0.9 | 1 |
| mdr_mycobacterium_tuberculosis | amoxicillin_clavulanate | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | piperacillin_tazobactam | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | ampicillin_sulbactam | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | ticarcillin_clavulanate | 0.05 | 1 |
| mdr_mycobacterium_tuberculosis | ceftazidime_avibactam | 0.05 | 0.5 |
| mdr_mycobacterium_tuberculosis | meropenem_vaborbactam | 0.2 | 0.5 |
| mdr_mycobacterium_tuberculosis | colistin | 0.05 | 0.5 |
| mdr_mycobacterium_tuberculosis | flucloxacillin | 0.01 | 1 |
| mdr_mycobacterium_tuberculosis | aztreonam_avibactam | 0.05 | 0.003 |
| mdr_mycobacterium_tuberculosis | cefixime | 0.1 | 0.2 |
| mdr_mycobacterium_tuberculosis | nalidixic_acid | 0 | 0 |
| mycoplasma_pneumoniae | sulfanilamide | 0 | 0.02 |
| mycoplasma_pneumoniae | penicillin_g | 0 | 0.001 |
| mycoplasma_pneumoniae | ampicillin | 0 | 0.001 |
| mycoplasma_pneumoniae | amoxicillin | 0 | 0.001 |
| mycoplasma_pneumoniae | cephalexin | 0 | 0.3 |
| mycoplasma_pneumoniae | cefazolin | 0 | 0.3 |
| mycoplasma_pneumoniae | cefuroxime | 0 | 0.3 |
| mycoplasma_pneumoniae | ceftriaxone | 0 | 0.2 |
| mycoplasma_pneumoniae | ceftazidime | 0 | 0.2 |
| mycoplasma_pneumoniae | cefepime | 0 | 0.35 |
| mycoplasma_pneumoniae | ceftaroline | 0 | 0.002 |
| mycoplasma_pneumoniae | meropenem | 0 | 0.001 |
| mycoplasma_pneumoniae | imipenem_c | 0 | 0.5 |
| mycoplasma_pneumoniae | ertapenem | 0 | 0.001 |
| mycoplasma_pneumoniae | aztreonam | 0 | 0.003 |
| mycoplasma_pneumoniae | erythromycin | 0.8 | 1 |
| mycoplasma_pneumoniae | azithromycin | 0.85 | 8 |
| mycoplasma_pneumoniae | clarithromycin | 0.8 | 7 |
| mycoplasma_pneumoniae | clindamycin | 0.05 | 1 |
| mycoplasma_pneumoniae | gentamicin | 0.05 | 1 |
| mycoplasma_pneumoniae | tobramycin | 0.05 | 1 |
| mycoplasma_pneumoniae | amikacin | 0.05 | 1 |
| mycoplasma_pneumoniae | ciprofloxacin | 0.7 | 1 |
| mycoplasma_pneumoniae | levofloxacin | 0.75 | 4 |
| mycoplasma_pneumoniae | moxifloxacin | 0.8 | 4 |
| mycoplasma_pneumoniae | ofloxacin | 0.6 | 1 |
| mycoplasma_pneumoniae | tetracycline | 0.7 | 0.25 |
| mycoplasma_pneumoniae | doxycycline | 0.75 | 1.5 |
| mycoplasma_pneumoniae | minocycline | 0.8 | 0.25 |
| mycoplasma_pneumoniae | tigecycline | 0.85 | 1 |
| mycoplasma_pneumoniae | dalbavancin | 0 | 0.5 |
| mycoplasma_pneumoniae | linezolid | 0 | 0.5 |
| mycoplasma_pneumoniae | tedizolid | 0.05 | 0.5 |
| mycoplasma_pneumoniae | daptomycin | 0.1 | 1 |
| mycoplasma_pneumoniae | quinu_dalfo | 0.65 | 0.5 |
| mycoplasma_pneumoniae | trim_sulf | 0 | 0.04 |
| mycoplasma_pneumoniae | chloramphenicol | 0.6 | 1 |
| mycoplasma_pneumoniae | nitrofurantoin | 0.05 | 1 |
| mycoplasma_pneumoniae | retapamulin | 0.05 | 1 |
| mycoplasma_pneumoniae | fusidic_a | 0.05 | 1 |
| mycoplasma_pneumoniae | metronidazole | 0.05 | 1 |
| mycoplasma_pneumoniae | fidaxomicin | 0.1 | 1 |
| mycoplasma_pneumoniae | furazolidone | 0.05 | 1 |
| mycoplasma_pneumoniae | ceftazidime_avibactam | 0 | 0.5 |
| mycoplasma_pneumoniae | meropenem_vaborbactam | 0 | 0.5 |
| mycoplasma_pneumoniae | colistin | 0 | 0.5 |
| mycoplasma_pneumoniae | aztreonam_avibactam | 0 | 0.003 |
| mycoplasma_pneumoniae | cefixime | 0 | 0.2 |
| mycoplasma_pneumoniae | nalidixic_acid | 0 | 0 |
| legionella_pneumophila | sulfanilamide | 0.05 | 0.02 |
| legionella_pneumophila | penicillin_g | 0.05 | 0.001 |
| legionella_pneumophila | ampicillin | 0.05 | 0.001 |
| legionella_pneumophila | amoxicillin | 0.05 | 0.001 |
| legionella_pneumophila | piperacillin | 0.05 | 1 |
| legionella_pneumophila | ticarcillin | 0.05 | 1 |
| legionella_pneumophila | cephalexin | 0.05 | 0.3 |
| legionella_pneumophila | cefazolin | 0.05 | 0.3 |
| legionella_pneumophila | cefuroxime | 0.05 | 0.3 |
| legionella_pneumophila | ceftriaxone | 0.65 | 0.2 |
| legionella_pneumophila | ceftazidime | 0.05 | 0.2 |
| legionella_pneumophila | cefepime | 0.05 | 0.35 |
| legionella_pneumophila | ceftaroline | 0.05 | 0.002 |
| legionella_pneumophila | ceftolozane_tazobactam | 0.05 | 1 |
| legionella_pneumophila | cefiderocol | 0.05 | 1 |
| legionella_pneumophila | meropenem | 0.75 | 0.001 |
| legionella_pneumophila | imipenem_c | 0.9 | 0.5 |
| legionella_pneumophila | ertapenem | 0.05 | 0.001 |
| legionella_pneumophila | aztreonam | 0.05 | 0.003 |
| legionella_pneumophila | erythromycin | 0.8 | 1 |
| legionella_pneumophila | azithromycin | 0.9 | 1 |
| legionella_pneumophila | clarithromycin | 0.9 | 1 |
| legionella_pneumophila | clindamycin | 0.05 | 1 |
| legionella_pneumophila | gentamicin | 0.4 | 1 |
| legionella_pneumophila | tobramycin | 0.35 | 1 |
| legionella_pneumophila | amikacin | 0.5 | 1 |
| legionella_pneumophila | ciprofloxacin | 0.9 | 1 |
| legionella_pneumophila | levofloxacin | 0.95 | 6 |
| legionella_pneumophila | moxifloxacin | 0.9 | 1 |
| legionella_pneumophila | ofloxacin | 0.85 | 1 |
| legionella_pneumophila | tetracycline | 0.2 | 0.25 |
| legionella_pneumophila | doxycycline | 0.85 | 2 |
| legionella_pneumophila | minocycline | 0.9 | 0.25 |
| legionella_pneumophila | tigecycline | 0.4 | 1 |
| legionella_pneumophila | vancomycin | 0.05 | 1 |
| legionella_pneumophila | teicoplanin | 0.05 | 1 |
| legionella_pneumophila | dalbavancin | 0.05 | 0.5 |
| legionella_pneumophila | linezolid | 0.05 | 0.5 |
| legionella_pneumophila | tedizolid | 0.05 | 0.5 |
| legionella_pneumophila | quinu_dalfo | 0.05 | 0.5 |
| legionella_pneumophila | trim_sulf | 0.85 | 0.04 |
| legionella_pneumophila | chloramphenicol | 0.7 | 1 |
| legionella_pneumophila | nitrofurantoin | 0.05 | 1 |
| legionella_pneumophila | fosfomycin | 0.1 | 1 |
| legionella_pneumophila | retapamulin | 0.05 | 1 |
| legionella_pneumophila | fusidic_a | 0.8 | 1 |
| legionella_pneumophila | furazolidone | 0.05 | 1 |
| legionella_pneumophila | rifampicin | 0.95 | 1 |
| legionella_pneumophila | amoxicillin_clavulanate | 0.05 | 1 |
| legionella_pneumophila | piperacillin_tazobactam | 0.05 | 1 |
| legionella_pneumophila | ampicillin_sulbactam | 0.05 | 1 |
| legionella_pneumophila | ticarcillin_clavulanate | 0.05 | 1 |
| legionella_pneumophila | ceftazidime_avibactam | 0.05 | 0.5 |
| legionella_pneumophila | meropenem_vaborbactam | 0.75 | 0.5 |
| legionella_pneumophila | colistin | 0 | 0.5 |
| legionella_pneumophila | aztreonam_avibactam | 0.05 | 0.003 |
| legionella_pneumophila | cefixime | 0.1 | 0.2 |
| legionella_pneumophila | nalidixic_acid | 0 | 0 |
| burkholderia_cepacia_complex | sulfanilamide | 0.1 | 0.02 |
| burkholderia_cepacia_complex | penicillin_g | 0.05 | 1 |
| burkholderia_cepacia_complex | ampicillin | 0.05 | 1 |
| burkholderia_cepacia_complex | amoxicillin | 0.05 | 1 |
| burkholderia_cepacia_complex | piperacillin | 0.6 | 1 |
| burkholderia_cepacia_complex | ticarcillin | 0.5 | 1 |
| burkholderia_cepacia_complex | cephalexin | 0.05 | 0.3 |
| burkholderia_cepacia_complex | cefazolin | 0.05 | 0.3 |
| burkholderia_cepacia_complex | cefuroxime | 0.1 | 0.3 |
| burkholderia_cepacia_complex | ceftriaxone | 0.1 | 0.2 |
| burkholderia_cepacia_complex | ceftazidime | 0.7 | 0.2 |
| burkholderia_cepacia_complex | cefepime | 0.75 | 0.35 |
| burkholderia_cepacia_complex | ceftaroline | 0.1 | 0.002 |
| burkholderia_cepacia_complex | ceftolozane_tazobactam | 0.8 | 1 |
| burkholderia_cepacia_complex | cefiderocol | 0.95 | 1 |
| burkholderia_cepacia_complex | meropenem | 0.8 | 0.5 |
| burkholderia_cepacia_complex | imipenem_c | 0.8 | 0.5 |
| burkholderia_cepacia_complex | ertapenem | 0.1 | 0.5 |
| burkholderia_cepacia_complex | aztreonam | 0.1 | 0.003 |
| burkholderia_cepacia_complex | gentamicin | 0.05 | 1 |
| burkholderia_cepacia_complex | tobramycin | 0.05 | 1 |
| burkholderia_cepacia_complex | amikacin | 0.1 | 1 |
| burkholderia_cepacia_complex | ciprofloxacin | 0.6 | 1 |
| burkholderia_cepacia_complex | levofloxacin | 0.65 | 1 |
| burkholderia_cepacia_complex | moxifloxacin | 0.6 | 1 |
| burkholderia_cepacia_complex | ofloxacin | 0.6 | 1 |
| burkholderia_cepacia_complex | tetracycline | 0.6 | 0.25 |
| burkholderia_cepacia_complex | doxycycline | 0.65 | 0.25 |
| burkholderia_cepacia_complex | minocycline | 0.7 | 0.25 |
| burkholderia_cepacia_complex | tigecycline | 0.1 | 1 |
| burkholderia_cepacia_complex | dalbavancin | 0 | 0.5 |
| burkholderia_cepacia_complex | linezolid | 0 | 0.5 |
| burkholderia_cepacia_complex | tedizolid | 0 | 0.5 |
| burkholderia_cepacia_complex | quinu_dalfo | 0 | 0.5 |
| burkholderia_cepacia_complex | trim_sulf | 0.9 | 0.04 |
| burkholderia_cepacia_complex | chloramphenicol | 0.7 | 1 |
| burkholderia_cepacia_complex | nitrofurantoin | 0.1 | 1 |
| burkholderia_cepacia_complex | fosfomycin | 0.2 | 1 |
| burkholderia_cepacia_complex | furazolidone | 0.1 | 1 |
| burkholderia_cepacia_complex | rifampicin | 0.5 | 1 |
| burkholderia_cepacia_complex | amoxicillin_clavulanate | 0.05 | 1 |
| burkholderia_cepacia_complex | piperacillin_tazobactam | 0.65 | 1 |
| burkholderia_cepacia_complex | ampicillin_sulbactam | 0.1 | 1 |
| burkholderia_cepacia_complex | ticarcillin_clavulanate | 0.6 | 1 |
| burkholderia_cepacia_complex | ceftazidime_avibactam | 0.9 | 0.5 |
| burkholderia_cepacia_complex | meropenem_vaborbactam | 0.95 | 0.5 |
| burkholderia_cepacia_complex | colistin | 0 | 0.5 |
| burkholderia_cepacia_complex | aztreonam_avibactam | 0.8 | 0.003 |
| burkholderia_cepacia_complex | cefixime | 0.1 | 0.2 |
| burkholderia_cepacia_complex | nalidixic_acid | 0 | 0 |

### B.5 Regional Parameters

Region-level scalars (applicable to all bacteria) and the per-region per-bacteria acquisition log-odds adjustments.

See: [§2.5 Travel](#25-travel), [§3.1 Community acquisition](#31-community-acquisition).

#### Region Scalars

| Region | Travel mult | Cessation mult | Mortality log-odds | Sepsis recovery log-odds | Sepsis mort mult | Testing mult | Abx init log-odds | Hosp log-odds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| north_america | 3 | 0.85 | 0 | 0.4 | 0.7 | 1.1 | 0 | 0.5 |
| south_america | 0.8 | 1.1 | 0.3 | 0.1 | 1 | 0.6 | -0.6 | -0.2 |
| africa | 0.3 | 1.1 | 0.65 | -0.7 | 1.1 | 0.3 | -0.9 | -0.5 |
| asia | 1.5 | 1.1 | 0.15 | 0.1 | 1 | 0.7 | -0.6 | 0 |
| europe | 3.5 | 0.85 | -0.1 | 0.4 | 0.7 | 1.2 | 0 | 0.6 |
| oceania | 2.5 | 0.85 | 0.1 | 0.3 | 0.8 | 0.8 | 0 | 0.4 |
| home | 1 | 1 | 0 | 0 | 1 | 1 | 0 | 0 |

#### Region–Bacteria Acquisition Log-Odds

Only non-zero adjustments are shown; omitted pairs have an effective adjustment of 0.

| Region | Bacteria | Acquisition log-odds |
| --- | ---: | ---: |
| north_america | acinetobacter_baumannii | 1.2 |
| north_america | citrobacter_spp. | 1.2 |
| north_america | enterobacter_spp. | 1.2 |
| north_america | enterococcus_faecalis | 1.2 |
| north_america | enterococcus_faecium | 1.2 |
| north_america | escherichia_coli | 1.2 |
| north_america | klebsiella_pneumoniae | 1.2 |
| north_america | morganella_spp. | 1.2 |
| north_america | proteus_spp. | 1.2 |
| north_america | serratia_spp. | 1.2 |
| north_america | p_stuartii | 1.2 |
| north_america | pseudomonas_aeruginosa | 1.2 |
| north_america | stenotrophomonas_maltophilia | 1.2 |
| north_america | staphylococcus_aureus | 1.2 |
| north_america | staphylococcus_epidermidis | 1.2 |
| north_america | streptococcus_pneumoniae | 1.2 |
| north_america | salmonella_enterica_serovar_typhi | 1.2 |
| north_america | salmonella_enterica_serovar_paratyphi_a | 1.2 |
| north_america | invasive_non-typhoidal_salmonella_spp. | 1.2 |
| north_america | shigella_spp. | 1.2 |
| north_america | neisseria_gonorrhoeae | 1.2 |
| north_america | streptococcus_pyogenes | 1.2 |
| north_america | streptococcus_agalactiae | 1.2 |
| north_america | haemophilus_influenzae | 1.2 |
| north_america | chlamydia_trachomatis | 1.2 |
| north_america | mycoplasma_genitalium | 1.2 |
| north_america | vibrio_cholerae | 1.2 |
| north_america | neisseria_meningitidis | 1.2 |
| north_america | listeria_monocytogenes | 1.2 |
| north_america | clostridioides_difficile | 1.2 |
| north_america | bacteroides_fragilis | 1.2 |
| north_america | campylobacter_jejuni | 1.2 |
| north_america | enterobacter_cloacae | 1.2 |
| north_america | yersinia_enterocolitica | 1.2 |
| north_america | moraxella_catarrhalis | 1.2 |
| north_america | treponema_pallidum | 1.2 |
| north_america | bordetella_pertussis | 1.2 |
| north_america | helicobacter_pylori | 1.2 |
| north_america | mdr_mycobacterium_tuberculosis | 1.2 |
| north_america | mycoplasma_pneumoniae | 1.2 |
| north_america | legionella_pneumophila | 1.2 |
| north_america | burkholderia_cepacia_complex | 1.2 |
| south_america | acinetobacter_baumannii | 2.6 |
| south_america | citrobacter_spp. | 0.6 |
| south_america | enterobacter_spp. | 0.7 |
| south_america | enterococcus_faecalis | 2 |
| south_america | enterococcus_faecium | 1.8 |
| south_america | escherichia_coli | 1.6 |
| south_america | klebsiella_pneumoniae | 1.7 |
| south_america | morganella_spp. | 1.4 |
| south_america | proteus_spp. | 1.4 |
| south_america | serratia_spp. | 1.3 |
| south_america | pseudomonas_aeruginosa | 1.9 |
| south_america | staphylococcus_aureus | 1.7 |
| south_america | streptococcus_pneumoniae | 2.2 |
| south_america | salmonella_enterica_serovar_typhi | 2.5 |
| south_america | salmonella_enterica_serovar_paratyphi_a | 2.3 |
| south_america | invasive_non-typhoidal_salmonella_spp. | 2.7 |
| south_america | shigella_spp. | 1.7 |
| south_america | neisseria_gonorrhoeae | 2.1 |
| south_america | streptococcus_pyogenes | 1.9 |
| south_america | streptococcus_agalactiae | 1.6 |
| south_america | haemophilus_influenzae | 1.9 |
| south_america | chlamydia_trachomatis | 2 |
| south_america | vibrio_cholerae | 2.4 |
| south_america | neisseria_meningitidis | 0.7 |
| south_america | listeria_monocytogenes | 1 |
| south_america | clostridioides_difficile | 0.9 |
| south_america | campylobacter_jejuni | 2.4 |
| south_america | enterobacter_cloacae | 0.7 |
| south_america | yersinia_enterocolitica | 0.9 |
| south_america | moraxella_catarrhalis | 1.1 |
| south_america | treponema_pallidum | 0.1 |
| south_america | helicobacter_pylori | 2.8 |
| africa | acinetobacter_baumannii | 1.9 |
| africa | citrobacter_spp. | 0.6 |
| africa | enterobacter_spp. | -0.2 |
| africa | enterococcus_faecalis | 1.2 |
| africa | enterococcus_faecium | 1 |
| africa | escherichia_coli | 0.8 |
| africa | klebsiella_pneumoniae | 1.2 |
| africa | morganella_spp. | -0.7 |
| africa | proteus_spp. | 0.7 |
| africa | serratia_spp. | 0.4 |
| africa | pseudomonas_aeruginosa | 1.2 |
| africa | staphylococcus_aureus | 1.1 |
| africa | streptococcus_pneumoniae | 1.8 |
| africa | salmonella_enterica_serovar_typhi | 2.5 |
| africa | salmonella_enterica_serovar_paratyphi_a | 2.5 |
| africa | invasive_non-typhoidal_salmonella_spp. | 3.8 |
| africa | shigella_spp. | 2 |
| africa | neisseria_gonorrhoeae | 1.7 |
| africa | streptococcus_pyogenes | 1.4 |
| africa | streptococcus_agalactiae | 1 |
| africa | haemophilus_influenzae | 1.6 |
| africa | chlamydia_trachomatis | 1.7 |
| africa | vibrio_cholerae | 3 |
| africa | neisseria_meningitidis | 1.1 |
| africa | clostridioides_difficile | -0.2 |
| africa | campylobacter_jejuni | 2 |
| africa | enterobacter_cloacae | -0.2 |
| africa | yersinia_enterocolitica | -0.2 |
| africa | moraxella_catarrhalis | 0.5 |
| africa | treponema_pallidum | 0.3 |
| africa | helicobacter_pylori | 2.8 |
| asia | acinetobacter_baumannii | 2.6 |
| asia | citrobacter_spp. | 0.7 |
| asia | enterobacter_spp. | 0.9 |
| asia | enterococcus_faecalis | 2 |
| asia | enterococcus_faecium | 1.8 |
| asia | escherichia_coli | 1.7 |
| asia | klebsiella_pneumoniae | 1.8 |
| asia | morganella_spp. | 1.3 |
| asia | proteus_spp. | 1.7 |
| asia | serratia_spp. | 1.5 |
| asia | pseudomonas_aeruginosa | 2 |
| asia | staphylococcus_aureus | 1.9 |
| asia | streptococcus_pneumoniae | 2.2 |
| asia | salmonella_enterica_serovar_typhi | 2.5 |
| asia | salmonella_enterica_serovar_paratyphi_a | 2.5 |
| asia | invasive_non-typhoidal_salmonella_spp. | 2.9 |
| asia | shigella_spp. | 2.5 |
| asia | neisseria_gonorrhoeae | 2.1 |
| asia | streptococcus_pyogenes | 1.9 |
| asia | streptococcus_agalactiae | 1.6 |
| asia | haemophilus_influenzae | 1.9 |
| asia | chlamydia_trachomatis | 2 |
| asia | vibrio_cholerae | 2.7 |
| asia | neisseria_meningitidis | 0.7 |
| asia | listeria_monocytogenes | 1 |
| asia | clostridioides_difficile | 1 |
| asia | campylobacter_jejuni | 2.4 |
| asia | enterobacter_cloacae | 0.9 |
| asia | yersinia_enterocolitica | 0.9 |
| asia | moraxella_catarrhalis | 1.4 |
| asia | helicobacter_pylori | 2.8 |
| europe | acinetobacter_baumannii | 0.8 |
| europe | citrobacter_spp. | 0.4 |
| europe | enterobacter_spp. | 0.4 |
| europe | enterococcus_faecalis | 1.3 |
| europe | enterococcus_faecium | 1.2 |
| europe | escherichia_coli | 0.7 |
| europe | klebsiella_pneumoniae | 0.9 |
| europe | morganella_spp. | 1.6 |
| europe | proteus_spp. | 1 |
| europe | serratia_spp. | 0.8 |
| europe | pseudomonas_aeruginosa | 1.2 |
| europe | staphylococcus_aureus | 0.9 |
| europe | streptococcus_pneumoniae | 1 |
| europe | salmonella_enterica_serovar_typhi | -0.5 |
| europe | salmonella_enterica_serovar_paratyphi_a | -0.8 |
| europe | invasive_non-typhoidal_salmonella_spp. | 0.3 |
| europe | shigella_spp. | 1.7 |
| europe | neisseria_gonorrhoeae | 1.3 |
| europe | streptococcus_pyogenes | 0.9 |
| europe | streptococcus_agalactiae | 0.9 |
| europe | haemophilus_influenzae | 0.8 |
| europe | chlamydia_trachomatis | 1.1 |
| europe | vibrio_cholerae | -2.1 |
| europe | neisseria_meningitidis | 0.3 |
| europe | listeria_monocytogenes | 0.7 |
| europe | clostridioides_difficile | 0.8 |
| europe | campylobacter_jejuni | 1.9 |
| europe | enterobacter_cloacae | 0.4 |
| europe | yersinia_enterocolitica | 0.9 |
| europe | moraxella_catarrhalis | 0.6 |
| europe | treponema_pallidum | -0.2 |
| europe | helicobacter_pylori | 0.7 |
| oceania | acinetobacter_baumannii | 0.9 |
| oceania | citrobacter_spp. | 0.5 |
| oceania | enterobacter_spp. | 0.6 |
| oceania | enterococcus_faecalis | 1.2 |
| oceania | enterococcus_faecium | 1.1 |
| oceania | escherichia_coli | 1 |
| oceania | klebsiella_pneumoniae | 0.9 |
| oceania | morganella_spp. | 1.5 |
| oceania | proteus_spp. | 0.9 |
| oceania | serratia_spp. | 0.9 |
| oceania | pseudomonas_aeruginosa | 1.3 |
| oceania | staphylococcus_aureus | 0.9 |
| oceania | streptococcus_pneumoniae | 1.3 |
| oceania | salmonella_enterica_serovar_typhi | -0.2 |
| oceania | salmonella_enterica_serovar_paratyphi_a | -0.4 |
| oceania | invasive_non-typhoidal_salmonella_spp. | 0.6 |
| oceania | shigella_spp. | 1.7 |
| oceania | neisseria_gonorrhoeae | 1.4 |
| oceania | streptococcus_pyogenes | 1.1 |
| oceania | streptococcus_agalactiae | 1 |
| oceania | haemophilus_influenzae | 0.8 |
| oceania | chlamydia_trachomatis | 1.5 |
| oceania | vibrio_cholerae | -1.3 |
| oceania | neisseria_meningitidis | 0.3 |
| oceania | listeria_monocytogenes | 0.6 |
| oceania | clostridioides_difficile | 0.7 |
| oceania | campylobacter_jejuni | 1.9 |
| oceania | enterobacter_cloacae | 1.2 |
| oceania | yersinia_enterocolitica | 0.8 |
| oceania | moraxella_catarrhalis | 0.7 |
| oceania | treponema_pallidum | -0.1 |
| oceania | helicobacter_pylori | 1.3 |

### B.6 Age-Dependent Parameters

Log-odds adjustments by age category for bacteria acquisition and regional effects. Age categories: infant, preschool, school, young_adult, middle_age, elderly.

See: [§2.2 Ageing and age categories](#22-ageing-and-age-categories), [§3.1 Community acquisition](#31-community-acquisition).

#### Default Age Log-Odds

| Age category | Default log-odds |
| --- | ---: |
| infant | 1.5 |
| preschool | 0.8 |
| school | 0.3 |
| young_adult | 0 |
| middle_age | 0.2 |
| elderly | 0.9 |

#### Bacteria–Age Log-Odds

Only non-zero adjustments are shown; omitted pairs have an effective adjustment of 0.

| Bacteria | Age category | Log-odds |
| --- | ---: | ---: |
| acinetobacter_baumannii | infant | 0.5 |
| acinetobacter_baumannii | preschool | -0.5 |
| acinetobacter_baumannii | school | -0.8 |
| acinetobacter_baumannii | young_adult | 0.2 |
| acinetobacter_baumannii | middle_age | 0.8 |
| acinetobacter_baumannii | elderly | 1.5 |
| citrobacter_spp. | infant | 1.5 |
| citrobacter_spp. | preschool | 0.8 |
| citrobacter_spp. | school | 0.3 |
| citrobacter_spp. | middle_age | 0.2 |
| citrobacter_spp. | elderly | 0.9 |
| enterobacter_spp. | infant | 1.5 |
| enterobacter_spp. | preschool | 0.8 |
| enterobacter_spp. | school | 0.3 |
| enterobacter_spp. | middle_age | 0.2 |
| enterobacter_spp. | elderly | 0.9 |
| enterococcus_faecalis | infant | 1.5 |
| enterococcus_faecalis | preschool | 0.8 |
| enterococcus_faecalis | school | 0.3 |
| enterococcus_faecalis | middle_age | 0.2 |
| enterococcus_faecalis | elderly | 0.9 |
| enterococcus_faecium | infant | 1.5 |
| enterococcus_faecium | preschool | 0.8 |
| enterococcus_faecium | school | 0.3 |
| enterococcus_faecium | middle_age | 0.2 |
| enterococcus_faecium | elderly | 0.9 |
| escherichia_coli | infant | 0.6 |
| escherichia_coli | preschool | -0.1 |
| escherichia_coli | school | -0.2 |
| escherichia_coli | young_adult | 0.3 |
| escherichia_coli | middle_age | 0.2 |
| escherichia_coli | elderly | 0.9 |
| klebsiella_pneumoniae | infant | 1.5 |
| klebsiella_pneumoniae | preschool | 0.8 |
| klebsiella_pneumoniae | school | 0.3 |
| klebsiella_pneumoniae | middle_age | 0.2 |
| klebsiella_pneumoniae | elderly | 0.9 |
| morganella_spp. | infant | 1.5 |
| morganella_spp. | preschool | 0.8 |
| morganella_spp. | school | 0.3 |
| morganella_spp. | middle_age | 0.2 |
| morganella_spp. | elderly | 0.9 |
| proteus_spp. | infant | 1.5 |
| proteus_spp. | preschool | 0.8 |
| proteus_spp. | school | 0.3 |
| proteus_spp. | middle_age | 0.2 |
| proteus_spp. | elderly | 0.9 |
| serratia_spp. | infant | 1.5 |
| serratia_spp. | preschool | 0.8 |
| serratia_spp. | school | 0.3 |
| serratia_spp. | middle_age | 0.2 |
| serratia_spp. | elderly | 0.9 |
| p_stuartii | infant | 1.5 |
| p_stuartii | preschool | 0.8 |
| p_stuartii | school | 0.3 |
| p_stuartii | middle_age | 0.2 |
| p_stuartii | elderly | 0.9 |
| pseudomonas_aeruginosa | infant | 1.5 |
| pseudomonas_aeruginosa | preschool | 0.8 |
| pseudomonas_aeruginosa | school | 0.3 |
| pseudomonas_aeruginosa | middle_age | 0.2 |
| pseudomonas_aeruginosa | elderly | 0.9 |
| stenotrophomonas_maltophilia | infant | 1.5 |
| stenotrophomonas_maltophilia | preschool | 0.8 |
| stenotrophomonas_maltophilia | school | 0.3 |
| stenotrophomonas_maltophilia | middle_age | 0.2 |
| stenotrophomonas_maltophilia | elderly | 0.9 |
| staphylococcus_aureus | infant | 1.5 |
| staphylococcus_aureus | preschool | 0.8 |
| staphylococcus_aureus | school | 0.3 |
| staphylococcus_aureus | middle_age | 0.2 |
| staphylococcus_aureus | elderly | 0.9 |
| staphylococcus_epidermidis | infant | 1.5 |
| staphylococcus_epidermidis | preschool | 0.8 |
| staphylococcus_epidermidis | school | 0.3 |
| staphylococcus_epidermidis | middle_age | 0.2 |
| staphylococcus_epidermidis | elderly | 0.9 |
| streptococcus_pneumoniae | infant | 1.7 |
| streptococcus_pneumoniae | preschool | 0.9 |
| streptococcus_pneumoniae | school | 0.2 |
| streptococcus_pneumoniae | young_adult | -0.4 |
| streptococcus_pneumoniae | middle_age | -0.1 |
| streptococcus_pneumoniae | elderly | 1.2 |
| salmonella_enterica_serovar_typhi | infant | 1 |
| salmonella_enterica_serovar_typhi | preschool | 0.8 |
| salmonella_enterica_serovar_typhi | school | 0.5 |
| salmonella_enterica_serovar_typhi | middle_age | 0.2 |
| salmonella_enterica_serovar_typhi | elderly | 0.8 |
| salmonella_enterica_serovar_paratyphi_a | infant | 1.5 |
| salmonella_enterica_serovar_paratyphi_a | preschool | 0.8 |
| salmonella_enterica_serovar_paratyphi_a | school | 0.3 |
| salmonella_enterica_serovar_paratyphi_a | middle_age | 0.2 |
| salmonella_enterica_serovar_paratyphi_a | elderly | 0.9 |
| invasive_non-typhoidal_salmonella_spp. | infant | 1.5 |
| invasive_non-typhoidal_salmonella_spp. | preschool | 0.8 |
| invasive_non-typhoidal_salmonella_spp. | school | 0.3 |
| invasive_non-typhoidal_salmonella_spp. | middle_age | 0.2 |
| invasive_non-typhoidal_salmonella_spp. | elderly | 0.9 |
| shigella_spp. | infant | 1.5 |
| shigella_spp. | preschool | 2 |
| shigella_spp. | school | 1.2 |
| shigella_spp. | young_adult | 0.3 |
| shigella_spp. | elderly | 0.5 |
| neisseria_gonorrhoeae | infant | -2.5 |
| neisseria_gonorrhoeae | preschool | -3.5 |
| neisseria_gonorrhoeae | school | -0.8 |
| neisseria_gonorrhoeae | young_adult | 2 |
| neisseria_gonorrhoeae | middle_age | 0.9 |
| neisseria_gonorrhoeae | elderly | -0.8 |
| streptococcus_pyogenes | infant | 1.5 |
| streptococcus_pyogenes | preschool | 0.8 |
| streptococcus_pyogenes | school | 0.3 |
| streptococcus_pyogenes | middle_age | 0.2 |
| streptococcus_pyogenes | elderly | 0.9 |
| streptococcus_agalactiae | infant | 1.5 |
| streptococcus_agalactiae | preschool | 0.8 |
| streptococcus_agalactiae | school | 0.3 |
| streptococcus_agalactiae | middle_age | 0.2 |
| streptococcus_agalactiae | elderly | 0.9 |
| haemophilus_influenzae | infant | 2.5 |
| haemophilus_influenzae | preschool | 1.5 |
| haemophilus_influenzae | school | 0.8 |
| haemophilus_influenzae | young_adult | -0.5 |
| haemophilus_influenzae | middle_age | -0.2 |
| haemophilus_influenzae | elderly | 1 |
| chlamydia_trachomatis | infant | -3 |
| chlamydia_trachomatis | preschool | -3.5 |
| chlamydia_trachomatis | school | -1 |
| chlamydia_trachomatis | young_adult | 1.7 |
| chlamydia_trachomatis | middle_age | 0.8 |
| chlamydia_trachomatis | elderly | -1 |
| mycoplasma_genitalium | infant | 1.5 |
| mycoplasma_genitalium | preschool | 0.8 |
| mycoplasma_genitalium | school | 0.3 |
| mycoplasma_genitalium | middle_age | 0.2 |
| mycoplasma_genitalium | elderly | 0.9 |
| vibrio_cholerae | infant | 1.5 |
| vibrio_cholerae | preschool | 0.8 |
| vibrio_cholerae | school | 0.3 |
| vibrio_cholerae | middle_age | 0.2 |
| vibrio_cholerae | elderly | 0.9 |
| neisseria_meningitidis | infant | 1.8 |
| neisseria_meningitidis | preschool | 0.4 |
| neisseria_meningitidis | school | 1 |
| neisseria_meningitidis | young_adult | 1.3 |
| neisseria_meningitidis | middle_age | -0.2 |
| neisseria_meningitidis | elderly | 0.2 |
| listeria_monocytogenes | infant | 1.8 |
| listeria_monocytogenes | preschool | -0.5 |
| listeria_monocytogenes | school | -1 |
| listeria_monocytogenes | young_adult | 0.5 |
| listeria_monocytogenes | elderly | 1.5 |
| clostridioides_difficile | infant | -1 |
| clostridioides_difficile | preschool | -1.5 |
| clostridioides_difficile | school | -2 |
| clostridioides_difficile | young_adult | -0.5 |
| clostridioides_difficile | middle_age | 0.5 |
| clostridioides_difficile | elderly | 2 |
| bacteroides_fragilis | infant | 1.5 |
| bacteroides_fragilis | preschool | 0.8 |
| bacteroides_fragilis | school | 0.3 |
| bacteroides_fragilis | middle_age | 0.2 |
| bacteroides_fragilis | elderly | 0.9 |
| campylobacter_jejuni | infant | 1.6 |
| campylobacter_jejuni | preschool | 1.2 |
| campylobacter_jejuni | school | 0.4 |
| campylobacter_jejuni | young_adult | 0.2 |
| campylobacter_jejuni | elderly | 0.5 |
| enterobacter_cloacae | infant | 1.5 |
| enterobacter_cloacae | preschool | 0.8 |
| enterobacter_cloacae | school | 0.3 |
| enterobacter_cloacae | middle_age | 0.2 |
| enterobacter_cloacae | elderly | 0.9 |
| yersinia_enterocolitica | infant | 1.5 |
| yersinia_enterocolitica | preschool | 0.8 |
| yersinia_enterocolitica | school | 0.3 |
| yersinia_enterocolitica | middle_age | 0.2 |
| yersinia_enterocolitica | elderly | 0.9 |
| moraxella_catarrhalis | infant | 1.8 |
| moraxella_catarrhalis | preschool | 1 |
| moraxella_catarrhalis | school | 0.3 |
| moraxella_catarrhalis | young_adult | -0.8 |
| moraxella_catarrhalis | middle_age | -0.3 |
| moraxella_catarrhalis | elderly | 1.2 |
| treponema_pallidum | infant | -2.2 |
| treponema_pallidum | preschool | -4.3 |
| treponema_pallidum | school | -2.4 |
| treponema_pallidum | young_adult | 0.4 |
| treponema_pallidum | middle_age | -0.6 |
| treponema_pallidum | elderly | -2.2 |
| bordetella_pertussis | infant | 1.5 |
| bordetella_pertussis | preschool | 0.8 |
| bordetella_pertussis | school | 0.3 |
| bordetella_pertussis | middle_age | 0.2 |
| bordetella_pertussis | elderly | 0.9 |
| helicobacter_pylori | infant | -2.5 |
| helicobacter_pylori | preschool | -1.5 |
| helicobacter_pylori | school | -0.5 |
| helicobacter_pylori | young_adult | 0.8 |
| helicobacter_pylori | middle_age | 1.4 |
| helicobacter_pylori | elderly | 1.8 |
| mdr_mycobacterium_tuberculosis | infant | 1.5 |
| mdr_mycobacterium_tuberculosis | preschool | 0.8 |
| mdr_mycobacterium_tuberculosis | school | 0.3 |
| mdr_mycobacterium_tuberculosis | middle_age | 0.2 |
| mdr_mycobacterium_tuberculosis | elderly | 0.9 |
| mycoplasma_pneumoniae | infant | 1.5 |
| mycoplasma_pneumoniae | preschool | 0.8 |
| mycoplasma_pneumoniae | school | 0.3 |
| mycoplasma_pneumoniae | middle_age | 0.2 |
| mycoplasma_pneumoniae | elderly | 0.9 |
| legionella_pneumophila | infant | 1.5 |
| legionella_pneumophila | preschool | 0.8 |
| legionella_pneumophila | school | 0.3 |
| legionella_pneumophila | middle_age | 0.2 |
| legionella_pneumophila | elderly | 0.9 |
| burkholderia_cepacia_complex | infant | 1.5 |
| burkholderia_cepacia_complex | preschool | 0.8 |
| burkholderia_cepacia_complex | school | 0.3 |
| burkholderia_cepacia_complex | middle_age | 0.2 |
| burkholderia_cepacia_complex | elderly | 0.9 |

#### Region–Age Log-Odds

Only non-zero adjustments are shown; omitted pairs have an effective adjustment of 0.

| Region | Age category | Log-odds |
| --- | ---: | ---: |
| south_america | infant | 0.1 |
| south_america | preschool | 0.1 |
| south_america | school | 0.1 |
| south_america | young_adult | 0.1 |
| south_america | middle_age | 0.1 |
| south_america | elderly | 0.4 |
| africa | infant | 1.6 |
| africa | preschool | 0.8 |
| africa | school | 0.3 |
| africa | young_adult | 0.2 |
| africa | middle_age | 0.2 |
| africa | elderly | 0.9 |
| asia | school | 0.03 |
| asia | young_adult | 0.03 |
| asia | middle_age | 0.03 |
| asia | elderly | 0.2 |
| europe | infant | -0.2 |
| europe | preschool | -0.1 |
| europe | elderly | 0.2 |
| oceania | infant | 0.2 |
| oceania | preschool | 0.1 |
| oceania | school | 0.1 |
| oceania | young_adult | 0.1 |
| oceania | middle_age | 0.1 |
| oceania | elderly | 0.2 |

### B.7 Syndrome Parameters

Infection-site (syndrome) specific parameters. Syndromes are: 1 = UTI, 2 = skin/soft tissue, 3 = respiratory, 4 = bloodstream, 5 = intra-abdominal, 6 = CNS/meningitis, 7 = gastrointestinal, 8 = genital/STI, 9 = bone/joint, 10 = other.

See: [§4.1 Syndrome assignment](#41-syndrome-assignment), [§6.2 Drug selection](#62-drug-selection-choosing-which-antibiotic-to-use), [§6.4 Drug penetration by syndrome](#64-drug-penetration-by-syndrome).

#### Syndrome Empiric Drug Scores

Only scores differing from the effective default 0.01 by more than 1e-6 are shown.

| Syndrome | Drug | Empiric score |
| --- | ---: | ---: |
| uti | ampicillin | 0.616 |
| uti | amoxicillin | 1.232 |
| uti | cephalexin | 4 |
| uti | cefazolin | 3.8 |
| uti | cefuroxime | 4.6 |
| uti | ceftriaxone | 1.804 |
| uti | ceftazidime | 2.87 |
| uti | cefepime | 4 |
| uti | meropenem | 25 |
| uti | imipenem_c | 25 |
| uti | ertapenem | 25 |
| uti | gentamicin | 4.92 |
| uti | tobramycin | 4.1 |
| uti | amikacin | 4.92 |
| uti | ciprofloxacin | 0.81 |
| uti | levofloxacin | 0.72 |
| uti | vancomycin | 0.3 |
| uti | linezolid | 0.3 |
| uti | trim_sulf | 0.69 |
| uti | nitrofurantoin | 156.8 |
| uti | fosfomycin | 120 |
| uti | amoxicillin_clavulanate | 7.7 |
| uti | piperacillin_tazobactam | 6.6 |
| uti | ceftazidime_avibactam | 10 |
| uti | meropenem_vaborbactam | 15 |
| uti | colistin | 0.4 |
| uti | aztreonam_avibactam | 1 |
| uti | cefixime | 5.084 |
| skin_soft_tissue | penicillin_g | 2.992 |
| skin_soft_tissue | ampicillin | 2.464 |
| skin_soft_tissue | amoxicillin | 2.992 |
| skin_soft_tissue | cephalexin | 5 |
| skin_soft_tissue | cefazolin | 6.7 |
| skin_soft_tissue | ceftaroline | 20 |
| skin_soft_tissue | clindamycin | 4.725 |
| skin_soft_tissue | ciprofloxacin | 1.26 |
| skin_soft_tissue | doxycycline | 2 |
| skin_soft_tissue | minocycline | 1.5 |
| skin_soft_tissue | vancomycin | 90 |
| skin_soft_tissue | dalbavancin | 75 |
| skin_soft_tissue | linezolid | 100 |
| skin_soft_tissue | tedizolid | 85 |
| skin_soft_tissue | daptomycin | 80 |
| skin_soft_tissue | quinu_dalfo | 8 |
| skin_soft_tissue | trim_sulf | 0.575 |
| skin_soft_tissue | rifampicin | 0.5 |
| skin_soft_tissue | amoxicillin_clavulanate | 4.62 |
| skin_soft_tissue | piperacillin_tazobactam | 4.95 |
| skin_soft_tissue | flucloxacillin | 12.32 |
| respiratory | penicillin_g | 3.96 |
| respiratory | ampicillin | 2.024 |
| respiratory | amoxicillin | 3.96 |
| respiratory | cephalexin | 1.2 |
| respiratory | cefuroxime | 3 |
| respiratory | ceftriaxone | 5.084 |
| respiratory | cefepime | 12 |
| respiratory | meropenem | 32 |
| respiratory | imipenem_c | 32 |
| respiratory | erythromycin | 0.8 |
| respiratory | azithromycin | 0.9 |
| respiratory | clarithromycin | 0.99 |
| respiratory | levofloxacin | 0.99 |
| respiratory | moxifloxacin | 0.99 |
| respiratory | ofloxacin | 0.99 |
| respiratory | doxycycline | 3 |
| respiratory | minocycline | 1.5 |
| respiratory | vancomycin | 8 |
| respiratory | linezolid | 9 |
| respiratory | amoxicillin_clavulanate | 8.8 |
| respiratory | piperacillin_tazobactam | 8.8 |
| respiratory | cefixime | 4.674 |
| bloodstream | penicillin_g | 3.96 |
| bloodstream | ampicillin | 3.96 |
| bloodstream | amoxicillin | 3.96 |
| bloodstream | cephalexin | 2 |
| bloodstream | cefazolin | 5.9 |
| bloodstream | ceftriaxone | 5.74 |
| bloodstream | ceftazidime | 9.02 |
| bloodstream | cefepime | 40 |
| bloodstream | ceftaroline | 25 |
| bloodstream | ceftolozane_tazobactam | 28 |
| bloodstream | meropenem | 1600 |
| bloodstream | imipenem_c | 1200 |
| bloodstream | aztreonam | 30 |
| bloodstream | gentamicin | 73.8 |
| bloodstream | tobramycin | 65.6 |
| bloodstream | amikacin | 73.8 |
| bloodstream | ciprofloxacin | 1.62 |
| bloodstream | levofloxacin | 1.62 |
| bloodstream | vancomycin | 150 |
| bloodstream | dalbavancin | 110 |
| bloodstream | linezolid | 150 |
| bloodstream | tedizolid | 120 |
| bloodstream | daptomycin | 140 |
| bloodstream | quinu_dalfo | 8.5 |
| bloodstream | rifampicin | 0.5 |
| bloodstream | amoxicillin_clavulanate | 3.85 |
| bloodstream | piperacillin_tazobactam | 25.3 |
| bloodstream | ampicillin_sulbactam | 8.8 |
| bloodstream | ceftazidime_avibactam | 22 |
| bloodstream | meropenem_vaborbactam | 600 |
| bloodstream | colistin | 0.3 |
| bloodstream | flucloxacillin | 7.92 |
| bloodstream | aztreonam_avibactam | 2 |
| intra_abdominal | ampicillin | 4.928 |
| intra_abdominal | amoxicillin | 4.928 |
| intra_abdominal | ceftriaxone | 5.084 |
| intra_abdominal | ceftazidime | 6.478 |
| intra_abdominal | cefepime | 22 |
| intra_abdominal | ceftolozane_tazobactam | 23 |
| intra_abdominal | meropenem | 1300 |
| intra_abdominal | imipenem_c | 970 |
| intra_abdominal | ertapenem | 800 |
| intra_abdominal | aztreonam | 25 |
| intra_abdominal | gentamicin | 57.4 |
| intra_abdominal | amikacin | 57.4 |
| intra_abdominal | ciprofloxacin | 1.26 |
| intra_abdominal | levofloxacin | 1.26 |
| intra_abdominal | trim_sulf | 0.115 |
| intra_abdominal | metronidazole | 8 |
| intra_abdominal | amoxicillin_clavulanate | 9.9 |
| intra_abdominal | piperacillin_tazobactam | 24.2 |
| intra_abdominal | ampicillin_sulbactam | 11 |
| intra_abdominal | ceftazidime_avibactam | 17 |
| intra_abdominal | meropenem_vaborbactam | 500 |
| intra_abdominal | colistin | 0.5 |
| intra_abdominal | aztreonam_avibactam | 2 |
| cns_meningitis | penicillin_g | 10.56 |
| cns_meningitis | ampicillin | 9.68 |
| cns_meningitis | ceftriaxone | 9.02 |
| cns_meningitis | ceftazidime | 9.02 |
| cns_meningitis | cefepime | 18 |
| cns_meningitis | meropenem | 270 |
| cns_meningitis | imipenem_c | 210 |
| cns_meningitis | vancomycin | 90 |
| cns_meningitis | linezolid | 90 |
| cns_meningitis | chloramphenicol | 2 |
| cns_meningitis | rifampicin | 1 |
| cns_meningitis | piperacillin_tazobactam | 1.1 |
| cns_meningitis | cefixime | 0.7216 |
| gastrointestinal | penicillin_g | 2.024 |
| gastrointestinal | ampicillin | 2.024 |
| gastrointestinal | amoxicillin | 2.024 |
| gastrointestinal | cephalexin | 3 |
| gastrointestinal | cefuroxime | 3 |
| gastrointestinal | azithromycin | 0.7 |
| gastrointestinal | ciprofloxacin | 0.72 |
| gastrointestinal | levofloxacin | 0.747 |
| gastrointestinal | doxycycline | 1.2 |
| gastrointestinal | minocycline | 1 |
| gastrointestinal | trim_sulf | 0.23 |
| gastrointestinal | metronidazole | 2 |
| gastrointestinal | furazolidone | 0.2576 |
| gastrointestinal | rifampicin | 0.5 |
| gastrointestinal | amoxicillin_clavulanate | 2.42 |
| gastrointestinal | ampicillin_sulbactam | 1.98 |
| gastrointestinal | cefixime | 2.87 |
| genital_sti | penicillin_g | 3.96 |
| genital_sti | ampicillin | 2.992 |
| genital_sti | amoxicillin | 2.024 |
| genital_sti | cephalexin | 4 |
| genital_sti | cefuroxime | 6 |
| genital_sti | ceftriaxone | 9.02 |
| genital_sti | azithromycin | 1 |
| genital_sti | clindamycin | 5.4 |
| genital_sti | ciprofloxacin | 0.45 |
| genital_sti | levofloxacin | 0.63 |
| genital_sti | doxycycline | 4.5 |
| genital_sti | trim_sulf | 0.115 |
| genital_sti | metronidazole | 4 |
| genital_sti | rifampicin | 0.5 |
| genital_sti | amoxicillin_clavulanate | 3.3 |
| genital_sti | ampicillin_sulbactam | 2.75 |
| genital_sti | cefixime | 7.544 |
| bone_joint | penicillin_g | 5.984 |
| bone_joint | ampicillin | 7.92 |
| bone_joint | cephalexin | 3.5 |
| bone_joint | cefazolin | 7.6 |
| bone_joint | ceftriaxone | 7.954 |
| bone_joint | ceftaroline | 25 |
| bone_joint | meropenem | 690 |
| bone_joint | clindamycin | 4.05 |
| bone_joint | ciprofloxacin | 2.07 |
| bone_joint | levofloxacin | 2.07 |
| bone_joint | vancomycin | 150 |
| bone_joint | dalbavancin | 110 |
| bone_joint | linezolid | 150 |
| bone_joint | tedizolid | 130 |
| bone_joint | daptomycin | 140 |
| bone_joint | trim_sulf | 0.575 |
| bone_joint | rifampicin | 6 |
| bone_joint | piperacillin_tazobactam | 6.6 |
| bone_joint | flucloxacillin | 12.32 |
| other | ceftriaxone | 2.87 |
| other | cefepime | 40 |
| other | ceftaroline | 25 |
| other | ceftolozane_tazobactam | 30 |
| other | meropenem | 1500 |
| other | imipenem_c | 1100 |
| other | aztreonam | 30 |
| other | azithromycin | 0.5 |
| other | ciprofloxacin | 2.07 |
| other | vancomycin | 150 |
| other | linezolid | 150 |
| other | daptomycin | 140 |
| other | piperacillin_tazobactam | 13.2 |
| other | aztreonam_avibactam | 2 |

#### Syndrome Drug Penetration

Only factors differing from the effective default 1 by more than 1e-6 are shown.

| Syndrome | Drug | Penetration factor |
| --- | ---: | ---: |
| uti | penicillin_g | 0.8 |
| uti | ampicillin | 0.8 |
| uti | amoxicillin | 0.8 |
| uti | piperacillin | 0.8 |
| uti | ticarcillin | 0.8 |
| uti | cephalexin | 0.85 |
| uti | cefazolin | 0.85 |
| uti | cefuroxime | 0.85 |
| uti | ceftriaxone | 0.85 |
| uti | ceftazidime | 0.85 |
| uti | cefepime | 0.85 |
| uti | ceftaroline | 0.85 |
| uti | ceftolozane_tazobactam | 0.85 |
| uti | cefiderocol | 0.85 |
| uti | meropenem | 0.85 |
| uti | imipenem_c | 0.85 |
| uti | ertapenem | 0.85 |
| uti | aztreonam | 0.8 |
| uti | erythromycin | 0.4 |
| uti | azithromycin | 0.4 |
| uti | clarithromycin | 0.4 |
| uti | clindamycin | 0.3 |
| uti | gentamicin | 0.75 |
| uti | tobramycin | 0.75 |
| uti | amikacin | 0.75 |
| uti | tetracycline | 0.5 |
| uti | doxycycline | 0.5 |
| uti | minocycline | 0.5 |
| uti | tigecycline | 0.5 |
| uti | vancomycin | 0.6 |
| uti | teicoplanin | 0.6 |
| uti | dalbavancin | 0.6 |
| uti | linezolid | 0.7 |
| uti | tedizolid | 0.7 |
| uti | daptomycin | 0.1 |
| uti | chloramphenicol | 0.4 |
| uti | metronidazole | 0.5 |
| uti | fidaxomicin | 0 |
| uti | rifampicin | 0.4 |
| uti | amoxicillin_clavulanate | 0.8 |
| uti | piperacillin_tazobactam | 0.8 |
| uti | ampicillin_sulbactam | 0.8 |
| uti | ticarcillin_clavulanate | 0.8 |
| uti | ceftazidime_avibactam | 0.8 |
| uti | meropenem_vaborbactam | 0.85 |
| uti | colistin | 0.7 |
| uti | flucloxacillin | 0.8 |
| uti | aztreonam_avibactam | 0.8 |
| uti | cefixime | 0.9 |
| skin_soft_tissue | penicillin_g | 0.85 |
| skin_soft_tissue | ampicillin | 0.85 |
| skin_soft_tissue | amoxicillin | 0.85 |
| skin_soft_tissue | piperacillin | 0.85 |
| skin_soft_tissue | ticarcillin | 0.85 |
| skin_soft_tissue | cephalexin | 0.8 |
| skin_soft_tissue | cefazolin | 0.85 |
| skin_soft_tissue | cefuroxime | 0.85 |
| skin_soft_tissue | ceftriaxone | 0.85 |
| skin_soft_tissue | ceftazidime | 0.85 |
| skin_soft_tissue | cefepime | 0.85 |
| skin_soft_tissue | ceftaroline | 0.85 |
| skin_soft_tissue | ceftolozane_tazobactam | 0.85 |
| skin_soft_tissue | cefiderocol | 0.85 |
| skin_soft_tissue | meropenem | 0.85 |
| skin_soft_tissue | imipenem_c | 0.85 |
| skin_soft_tissue | ertapenem | 0.85 |
| skin_soft_tissue | aztreonam | 0.75 |
| skin_soft_tissue | erythromycin | 0.8 |
| skin_soft_tissue | azithromycin | 0.8 |
| skin_soft_tissue | clarithromycin | 0.8 |
| skin_soft_tissue | clindamycin | 0.85 |
| skin_soft_tissue | gentamicin | 0.6 |
| skin_soft_tissue | tobramycin | 0.6 |
| skin_soft_tissue | amikacin | 0.6 |
| skin_soft_tissue | ciprofloxacin | 0.9 |
| skin_soft_tissue | levofloxacin | 0.9 |
| skin_soft_tissue | moxifloxacin | 0.9 |
| skin_soft_tissue | ofloxacin | 0.9 |
| skin_soft_tissue | tetracycline | 0.8 |
| skin_soft_tissue | doxycycline | 0.8 |
| skin_soft_tissue | minocycline | 0.8 |
| skin_soft_tissue | tigecycline | 0.8 |
| skin_soft_tissue | vancomycin | 0.75 |
| skin_soft_tissue | teicoplanin | 0.75 |
| skin_soft_tissue | dalbavancin | 0.75 |
| skin_soft_tissue | linezolid | 0.9 |
| skin_soft_tissue | tedizolid | 0.9 |
| skin_soft_tissue | daptomycin | 0.95 |
| skin_soft_tissue | trim_sulf | 0.8 |
| skin_soft_tissue | chloramphenicol | 0.7 |
| skin_soft_tissue | nitrofurantoin | 0.2 |
| skin_soft_tissue | fosfomycin | 0.5 |
| skin_soft_tissue | metronidazole | 0.75 |
| skin_soft_tissue | fidaxomicin | 0 |
| skin_soft_tissue | rifampicin | 0.8 |
| skin_soft_tissue | amoxicillin_clavulanate | 0.85 |
| skin_soft_tissue | piperacillin_tazobactam | 0.85 |
| skin_soft_tissue | ampicillin_sulbactam | 0.85 |
| skin_soft_tissue | ticarcillin_clavulanate | 0.85 |
| skin_soft_tissue | ceftazidime_avibactam | 0.85 |
| skin_soft_tissue | meropenem_vaborbactam | 0.85 |
| skin_soft_tissue | colistin | 0.5 |
| skin_soft_tissue | flucloxacillin | 0.85 |
| skin_soft_tissue | aztreonam_avibactam | 0.75 |
| skin_soft_tissue | cefixime | 0.75 |
| skin_soft_tissue | nalidixic_acid | 0.9 |
| respiratory | penicillin_g | 0.65 |
| respiratory | ampicillin | 0.65 |
| respiratory | amoxicillin | 0.65 |
| respiratory | piperacillin | 0.65 |
| respiratory | ticarcillin | 0.65 |
| respiratory | cephalexin | 0.55 |
| respiratory | cefazolin | 0.7 |
| respiratory | cefuroxime | 0.7 |
| respiratory | ceftriaxone | 0.7 |
| respiratory | ceftazidime | 0.7 |
| respiratory | cefepime | 0.7 |
| respiratory | ceftaroline | 0.7 |
| respiratory | ceftolozane_tazobactam | 0.7 |
| respiratory | cefiderocol | 0.7 |
| respiratory | meropenem | 0.75 |
| respiratory | imipenem_c | 0.75 |
| respiratory | ertapenem | 0.75 |
| respiratory | aztreonam | 0.6 |
| respiratory | erythromycin | 0.95 |
| respiratory | azithromycin | 0.95 |
| respiratory | clarithromycin | 0.95 |
| respiratory | clindamycin | 0.75 |
| respiratory | gentamicin | 0.4 |
| respiratory | tobramycin | 0.4 |
| respiratory | amikacin | 0.4 |
| respiratory | ciprofloxacin | 0.95 |
| respiratory | levofloxacin | 0.95 |
| respiratory | moxifloxacin | 0.95 |
| respiratory | ofloxacin | 0.95 |
| respiratory | tetracycline | 0.7 |
| respiratory | doxycycline | 0.7 |
| respiratory | minocycline | 0.7 |
| respiratory | tigecycline | 0.7 |
| respiratory | vancomycin | 0.5 |
| respiratory | teicoplanin | 0.5 |
| respiratory | dalbavancin | 0.5 |
| respiratory | linezolid | 0.9 |
| respiratory | tedizolid | 0.9 |
| respiratory | daptomycin | 0 |
| respiratory | trim_sulf | 0.8 |
| respiratory | chloramphenicol | 0.7 |
| respiratory | nitrofurantoin | 0.15 |
| respiratory | fosfomycin | 0.4 |
| respiratory | metronidazole | 0.6 |
| respiratory | fidaxomicin | 0 |
| respiratory | rifampicin | 0.85 |
| respiratory | amoxicillin_clavulanate | 0.65 |
| respiratory | piperacillin_tazobactam | 0.65 |
| respiratory | ampicillin_sulbactam | 0.65 |
| respiratory | ticarcillin_clavulanate | 0.65 |
| respiratory | ceftazidime_avibactam | 0.65 |
| respiratory | meropenem_vaborbactam | 0.75 |
| respiratory | colistin | 0.3 |
| respiratory | flucloxacillin | 0.65 |
| respiratory | aztreonam_avibactam | 0.6 |
| respiratory | cefixime | 0.6 |
| respiratory | nalidixic_acid | 0.2 |
| intra_abdominal | penicillin_g | 0.6 |
| intra_abdominal | ampicillin | 0.6 |
| intra_abdominal | amoxicillin | 0.6 |
| intra_abdominal | piperacillin | 0.6 |
| intra_abdominal | ticarcillin | 0.6 |
| intra_abdominal | cephalexin | 0.45 |
| intra_abdominal | cefazolin | 0.65 |
| intra_abdominal | cefuroxime | 0.65 |
| intra_abdominal | ceftriaxone | 0.65 |
| intra_abdominal | ceftazidime | 0.65 |
| intra_abdominal | cefepime | 0.65 |
| intra_abdominal | ceftaroline | 0.65 |
| intra_abdominal | ceftolozane_tazobactam | 0.65 |
| intra_abdominal | cefiderocol | 0.65 |
| intra_abdominal | meropenem | 0.75 |
| intra_abdominal | imipenem_c | 0.75 |
| intra_abdominal | ertapenem | 0.75 |
| intra_abdominal | aztreonam | 0.55 |
| intra_abdominal | erythromycin | 0.5 |
| intra_abdominal | azithromycin | 0.5 |
| intra_abdominal | clarithromycin | 0.5 |
| intra_abdominal | clindamycin | 0.65 |
| intra_abdominal | gentamicin | 0.3 |
| intra_abdominal | tobramycin | 0.3 |
| intra_abdominal | amikacin | 0.3 |
| intra_abdominal | ciprofloxacin | 0.75 |
| intra_abdominal | levofloxacin | 0.75 |
| intra_abdominal | moxifloxacin | 0.75 |
| intra_abdominal | ofloxacin | 0.75 |
| intra_abdominal | tetracycline | 0.55 |
| intra_abdominal | doxycycline | 0.55 |
| intra_abdominal | minocycline | 0.55 |
| intra_abdominal | tigecycline | 0.55 |
| intra_abdominal | vancomycin | 0.45 |
| intra_abdominal | teicoplanin | 0.45 |
| intra_abdominal | dalbavancin | 0.45 |
| intra_abdominal | linezolid | 0.7 |
| intra_abdominal | tedizolid | 0.7 |
| intra_abdominal | daptomycin | 0.6 |
| intra_abdominal | trim_sulf | 0.6 |
| intra_abdominal | chloramphenicol | 0.6 |
| intra_abdominal | nitrofurantoin | 0.15 |
| intra_abdominal | fosfomycin | 0.5 |
| intra_abdominal | metronidazole | 0.9 |
| intra_abdominal | fidaxomicin | 0.05 |
| intra_abdominal | rifampicin | 0.65 |
| intra_abdominal | amoxicillin_clavulanate | 0.65 |
| intra_abdominal | piperacillin_tazobactam | 0.65 |
| intra_abdominal | ampicillin_sulbactam | 0.65 |
| intra_abdominal | ticarcillin_clavulanate | 0.65 |
| intra_abdominal | ceftazidime_avibactam | 0.65 |
| intra_abdominal | meropenem_vaborbactam | 0.75 |
| intra_abdominal | colistin | 0.35 |
| intra_abdominal | flucloxacillin | 0.6 |
| intra_abdominal | aztreonam_avibactam | 0.55 |
| intra_abdominal | cefixime | 0.55 |
| intra_abdominal | nalidixic_acid | 0.75 |
| cns_meningitis | penicillin_g | 0.15 |
| cns_meningitis | ampicillin | 0.15 |
| cns_meningitis | amoxicillin | 0.15 |
| cns_meningitis | piperacillin | 0.15 |
| cns_meningitis | ticarcillin | 0.15 |
| cns_meningitis | cephalexin | 0.05 |
| cns_meningitis | cefazolin | 0.2 |
| cns_meningitis | cefuroxime | 0.2 |
| cns_meningitis | ceftriaxone | 0.35 |
| cns_meningitis | ceftazidime | 0.2 |
| cns_meningitis | cefepime | 0.2 |
| cns_meningitis | ceftaroline | 0.2 |
| cns_meningitis | ceftolozane_tazobactam | 0.2 |
| cns_meningitis | cefiderocol | 0.2 |
| cns_meningitis | meropenem | 0.35 |
| cns_meningitis | imipenem_c | 0.25 |
| cns_meningitis | ertapenem | 0.25 |
| cns_meningitis | aztreonam | 0.1 |
| cns_meningitis | erythromycin | 0.15 |
| cns_meningitis | azithromycin | 0.15 |
| cns_meningitis | clarithromycin | 0.15 |
| cns_meningitis | clindamycin | 0.15 |
| cns_meningitis | gentamicin | 0.05 |
| cns_meningitis | tobramycin | 0.05 |
| cns_meningitis | amikacin | 0.05 |
| cns_meningitis | ciprofloxacin | 0.5 |
| cns_meningitis | levofloxacin | 0.5 |
| cns_meningitis | moxifloxacin | 0.6 |
| cns_meningitis | ofloxacin | 0.5 |
| cns_meningitis | tetracycline | 0.25 |
| cns_meningitis | doxycycline | 0.25 |
| cns_meningitis | minocycline | 0.4 |
| cns_meningitis | tigecycline | 0.25 |
| cns_meningitis | vancomycin | 0.15 |
| cns_meningitis | teicoplanin | 0.15 |
| cns_meningitis | dalbavancin | 0.15 |
| cns_meningitis | linezolid | 0.7 |
| cns_meningitis | tedizolid | 0.7 |
| cns_meningitis | daptomycin | 0.05 |
| cns_meningitis | trim_sulf | 0.5 |
| cns_meningitis | chloramphenicol | 0.7 |
| cns_meningitis | nitrofurantoin | 0.05 |
| cns_meningitis | fosfomycin | 0.3 |
| cns_meningitis | metronidazole | 0.8 |
| cns_meningitis | fidaxomicin | 0 |
| cns_meningitis | rifampicin | 0.5 |
| cns_meningitis | amoxicillin_clavulanate | 0.15 |
| cns_meningitis | piperacillin_tazobactam | 0.15 |
| cns_meningitis | ampicillin_sulbactam | 0.15 |
| cns_meningitis | ticarcillin_clavulanate | 0.15 |
| cns_meningitis | ceftazidime_avibactam | 0.15 |
| cns_meningitis | meropenem_vaborbactam | 0.35 |
| cns_meningitis | colistin | 0.05 |
| cns_meningitis | flucloxacillin | 0.15 |
| cns_meningitis | aztreonam_avibactam | 0.1 |
| cns_meningitis | cefixime | 0.1 |
| cns_meningitis | nalidixic_acid | 0.05 |
| gastrointestinal | penicillin_g | 0.55 |
| gastrointestinal | ampicillin | 0.55 |
| gastrointestinal | amoxicillin | 0.55 |
| gastrointestinal | piperacillin | 0.55 |
| gastrointestinal | ticarcillin | 0.55 |
| gastrointestinal | cephalexin | 0.5 |
| gastrointestinal | cefazolin | 0.6 |
| gastrointestinal | cefuroxime | 0.6 |
| gastrointestinal | ceftriaxone | 0.6 |
| gastrointestinal | ceftazidime | 0.6 |
| gastrointestinal | cefepime | 0.6 |
| gastrointestinal | ceftaroline | 0.6 |
| gastrointestinal | ceftolozane_tazobactam | 0.6 |
| gastrointestinal | cefiderocol | 0.6 |
| gastrointestinal | meropenem | 0.65 |
| gastrointestinal | imipenem_c | 0.65 |
| gastrointestinal | ertapenem | 0.65 |
| gastrointestinal | aztreonam | 0.5 |
| gastrointestinal | erythromycin | 0.7 |
| gastrointestinal | azithromycin | 0.7 |
| gastrointestinal | clarithromycin | 0.7 |
| gastrointestinal | clindamycin | 0.65 |
| gastrointestinal | gentamicin | 0.4 |
| gastrointestinal | tobramycin | 0.4 |
| gastrointestinal | amikacin | 0.4 |
| gastrointestinal | ciprofloxacin | 0.85 |
| gastrointestinal | levofloxacin | 0.85 |
| gastrointestinal | moxifloxacin | 0.85 |
| gastrointestinal | ofloxacin | 0.85 |
| gastrointestinal | tetracycline | 0.6 |
| gastrointestinal | doxycycline | 0.6 |
| gastrointestinal | minocycline | 0.6 |
| gastrointestinal | tigecycline | 0.6 |
| gastrointestinal | vancomycin | 0.9 |
| gastrointestinal | teicoplanin | 0.35 |
| gastrointestinal | dalbavancin | 0.35 |
| gastrointestinal | linezolid | 0.75 |
| gastrointestinal | tedizolid | 0.75 |
| gastrointestinal | daptomycin | 0.3 |
| gastrointestinal | trim_sulf | 0.7 |
| gastrointestinal | chloramphenicol | 0.65 |
| gastrointestinal | nitrofurantoin | 0.25 |
| gastrointestinal | fosfomycin | 0.4 |
| gastrointestinal | metronidazole | 0.95 |
| gastrointestinal | furazolidone | 0.9 |
| gastrointestinal | rifampicin | 0.6 |
| gastrointestinal | amoxicillin_clavulanate | 0.55 |
| gastrointestinal | piperacillin_tazobactam | 0.55 |
| gastrointestinal | ampicillin_sulbactam | 0.55 |
| gastrointestinal | ticarcillin_clavulanate | 0.55 |
| gastrointestinal | ceftazidime_avibactam | 0.55 |
| gastrointestinal | meropenem_vaborbactam | 0.65 |
| gastrointestinal | colistin | 0.4 |
| gastrointestinal | flucloxacillin | 0.55 |
| gastrointestinal | aztreonam_avibactam | 0.5 |
| gastrointestinal | cefixime | 0.55 |
| gastrointestinal | nalidixic_acid | 0.85 |
| genital_sti | penicillin_g | 0.55 |
| genital_sti | ampicillin | 0.55 |
| genital_sti | amoxicillin | 0.55 |
| genital_sti | piperacillin | 0.55 |
| genital_sti | ticarcillin | 0.55 |
| genital_sti | cephalexin | 0.45 |
| genital_sti | cefazolin | 0.55 |
| genital_sti | cefuroxime | 0.55 |
| genital_sti | ceftriaxone | 0.55 |
| genital_sti | ceftazidime | 0.55 |
| genital_sti | cefepime | 0.55 |
| genital_sti | ceftaroline | 0.55 |
| genital_sti | ceftolozane_tazobactam | 0.55 |
| genital_sti | cefiderocol | 0.55 |
| genital_sti | meropenem | 0.6 |
| genital_sti | imipenem_c | 0.6 |
| genital_sti | ertapenem | 0.6 |
| genital_sti | aztreonam | 0.45 |
| genital_sti | erythromycin | 0.75 |
| genital_sti | azithromycin | 0.75 |
| genital_sti | clarithromycin | 0.75 |
| genital_sti | clindamycin | 0.6 |
| genital_sti | gentamicin | 0.35 |
| genital_sti | tobramycin | 0.35 |
| genital_sti | amikacin | 0.35 |
| genital_sti | ciprofloxacin | 0.9 |
| genital_sti | levofloxacin | 0.9 |
| genital_sti | moxifloxacin | 0.9 |
| genital_sti | ofloxacin | 0.9 |
| genital_sti | tetracycline | 0.75 |
| genital_sti | doxycycline | 0.75 |
| genital_sti | minocycline | 0.75 |
| genital_sti | tigecycline | 0.75 |
| genital_sti | vancomycin | 0.4 |
| genital_sti | teicoplanin | 0.4 |
| genital_sti | dalbavancin | 0.4 |
| genital_sti | linezolid | 0.7 |
| genital_sti | tedizolid | 0.7 |
| genital_sti | daptomycin | 0.4 |
| genital_sti | trim_sulf | 0.8 |
| genital_sti | chloramphenicol | 0.55 |
| genital_sti | nitrofurantoin | 0.3 |
| genital_sti | fosfomycin | 0.5 |
| genital_sti | metronidazole | 0.8 |
| genital_sti | fidaxomicin | 0 |
| genital_sti | rifampicin | 0.6 |
| genital_sti | amoxicillin_clavulanate | 0.55 |
| genital_sti | piperacillin_tazobactam | 0.55 |
| genital_sti | ampicillin_sulbactam | 0.55 |
| genital_sti | ticarcillin_clavulanate | 0.55 |
| genital_sti | ceftazidime_avibactam | 0.55 |
| genital_sti | meropenem_vaborbactam | 0.6 |
| genital_sti | colistin | 0.3 |
| genital_sti | flucloxacillin | 0.55 |
| genital_sti | aztreonam_avibactam | 0.45 |
| genital_sti | cefixime | 0.5 |
| genital_sti | nalidixic_acid | 0.5 |
| bone_joint | penicillin_g | 0.4 |
| bone_joint | ampicillin | 0.4 |
| bone_joint | amoxicillin | 0.4 |
| bone_joint | piperacillin | 0.4 |
| bone_joint | ticarcillin | 0.4 |
| bone_joint | cephalexin | 0.3 |
| bone_joint | cefazolin | 0.45 |
| bone_joint | cefuroxime | 0.45 |
| bone_joint | ceftriaxone | 0.45 |
| bone_joint | ceftazidime | 0.45 |
| bone_joint | cefepime | 0.45 |
| bone_joint | ceftaroline | 0.45 |
| bone_joint | ceftolozane_tazobactam | 0.45 |
| bone_joint | cefiderocol | 0.45 |
| bone_joint | meropenem | 0.5 |
| bone_joint | imipenem_c | 0.5 |
| bone_joint | ertapenem | 0.5 |
| bone_joint | aztreonam | 0.35 |
| bone_joint | erythromycin | 0.4 |
| bone_joint | azithromycin | 0.4 |
| bone_joint | clarithromycin | 0.4 |
| bone_joint | clindamycin | 0.6 |
| bone_joint | gentamicin | 0.25 |
| bone_joint | tobramycin | 0.25 |
| bone_joint | amikacin | 0.25 |
| bone_joint | ciprofloxacin | 0.7 |
| bone_joint | levofloxacin | 0.7 |
| bone_joint | moxifloxacin | 0.7 |
| bone_joint | ofloxacin | 0.7 |
| bone_joint | tetracycline | 0.5 |
| bone_joint | doxycycline | 0.5 |
| bone_joint | minocycline | 0.5 |
| bone_joint | tigecycline | 0.5 |
| bone_joint | vancomycin | 0.35 |
| bone_joint | teicoplanin | 0.35 |
| bone_joint | dalbavancin | 0.35 |
| bone_joint | linezolid | 0.75 |
| bone_joint | tedizolid | 0.75 |
| bone_joint | daptomycin | 0.5 |
| bone_joint | trim_sulf | 0.55 |
| bone_joint | chloramphenicol | 0.5 |
| bone_joint | nitrofurantoin | 0.1 |
| bone_joint | fosfomycin | 0.6 |
| bone_joint | metronidazole | 0.55 |
| bone_joint | fidaxomicin | 0 |
| bone_joint | rifampicin | 0.8 |
| bone_joint | amoxicillin_clavulanate | 0.4 |
| bone_joint | piperacillin_tazobactam | 0.4 |
| bone_joint | ampicillin_sulbactam | 0.4 |
| bone_joint | ticarcillin_clavulanate | 0.4 |
| bone_joint | ceftazidime_avibactam | 0.4 |
| bone_joint | meropenem_vaborbactam | 0.5 |
| bone_joint | colistin | 0.2 |
| bone_joint | flucloxacillin | 0.4 |
| bone_joint | aztreonam_avibactam | 0.35 |
| bone_joint | cefixime | 0.4 |
| bone_joint | nalidixic_acid | 0.15 |
| other | gentamicin | 0.7 |
| other | tobramycin | 0.7 |
| other | amikacin | 0.7 |
| other | nitrofurantoin | 0.3 |

### B.8 Clearance Parameters

Infection clearance model parameters. The clearance hazard is a logistic function of base log-odds, per-bacteria adjustments, age effects, immunodeficiency, bacteria level, and stored infection-episode duration.

See: [§4.4 Natural clearance](#44-natural-clearance-and-microbiome-dynamics).

| Parameter | Value |
| --- | ---: |
| base_clearance_log_odds | -4.2 |
| immunodeficient_log_odds_adjustment | -0.69 |

#### Per-Bacteria Clearance Adjustments

Only non-zero adjustments are shown; omitted bacteria have an effective adjustment of 0.

| Bacteria | Log-odds adjustment |
| --- | ---: |

### B.9 Immunodeficiency, Sex, and Vaccination Parameters

See: [§2.3 Immunodeficiency](#23-immunodeficiency), [§10 Mortality](#10-mortality).

#### Immunodeficiency

| Parameter | Value |
| --- | ---: |
| startup_seed_fraction | 0.05 |
| temporary_onset_rate_per_day | 5e-5 |
| temporary_recovery_rate_per_day | 0.01 |
| chronic_onset_rate_per_day | 6e-5 |
| chronic_recovery_rate_per_day | 0.0012 |
| chronic_probability_age_0_1 | 0.3 |
| chronic_probability_age_1_18 | 0.2 |
| chronic_probability_age_18_65 | 0.4 |
| chronic_probability_age_65_plus | 0.6 |

#### Sex

| Sex | Mortality log-odds |
| --- | ---: |
| male | 0.095 |
| female | -0.105 |

#### Vaccination

| Vaccine | Availability year | Target birth-cohort coverage | Rollout years |
| --- | ---: | ---: | ---: |
| pneumococcal | 2000 | 0.75 | 20 |
| meningococcal | 1981 | 0.55 | 20 |
| hib | 1985 | 0.85 | 15 |
| pertussis | 1948 | 0.82 | 20 |

### B.10 Resistance Mechanisms

Parameters for the 46 resistance mechanisms modelled. Each mechanism has a per-day reversion rate, per-drug-class enhancement multipliers, and per-bacteria emergence rates.

See: [§7.1 Resistance mechanisms](#71-resistance-mechanisms), [§7.2 Mechanism–drug-class enhancement](#72-mechanismdrug-class-enhancement-multipliers), [§7.3 Resistance emergence](#73-resistance-emergence), [§7.4 Resistance reversion](#74-resistance-reversion-and-fitness-costs).

#### Mechanism Reversion Rates

| Mechanism | Reversion rate/day |
| --- | ---: |
| enzyme_esbl_ctx_m | 6e-4 |
| enzyme_esbl_tem | 6e-4 |
| enzyme_esbl_shv | 6e-4 |
| enzyme_kpc | 0.001 |
| enzyme_ndm_vim | 0.0015 |
| enzyme_oxa_48 | 5e-4 |
| enzyme_ampc_cmy | 1e-4 |
| enzyme_ampc_dha | 6e-4 |
| mutation_ampc_derepression | 2e-4 |
| target_site_pbp2a_meca | 9e-4 |
| target_site_van_a | 0.002 |
| target_site_van_b | 0.002 |
| mutation_gyra_primary | 1e-4 |
| mutation_gyra_parc_secondary | 2e-4 |
| protection_qnr | 1e-4 |
| enzyme_16s_rrmt | 5e-4 |
| target_site_erm_b | 0.002 |
| target_site_cfr | 5e-4 |
| enzyme_cat | 5e-4 |
| efflux_acrab_tolc | 5e-4 |
| efflux_mexxy_oprm | 5e-4 |
| porin_loss_ompk35_36 | 5e-4 |
| porin_loss_oprd | 5e-4 |
| modification_mcr_1 | 0.0015 |
| mutation_polymyxin_regulatory | 0.0015 |
| global_efflux_pump | 5e-4 |
| mutation_folate_pathway | 1e-4 |
| mutation_nitroreductase | 3e-4 |
| enzyme_fos | 5e-4 |
| mutation_mpr_f | 0.001 |
| mutation_liafsr_cls | 0.0015 |
| mutation_rpo_b | 0.002 |
| protection_fus_b | 5e-4 |
| protection_tet_m | 5e-4 |
| enzyme_aac_aph | 1e-4 |
| enzyme_bla_z | 1e-4 |
| enzyme_narrow_spectrum_gram_negative_penicillinase | 1e-4 |
| enzyme_mph_a | 1e-4 |
| enzyme_oxa_acinetobacter | 1e-4 |
| mutation_23s_rrna | 1e-4 |
| mutation_23s_rrna_oxazolidinone | 0.001 |
| efflux_tet_abc | 1e-4 |
| mutation_pbp_mosaic | 0.001 |
| efflux_mtr_cde | 0.001 |
| mutation_16s_rrna_tetracycline | 5e-4 |
| mutation_siderophore_uptake | 0.001 |

#### Mechanism Enhancement Multipliers by Drug Class

How much resistance each mechanism confers against each drug class. Only non-zero entries shown.

| Mechanism | Drug class | Enhancement multiplier |
| --- | ---: | ---: |
| enzyme_esbl_ctx_m | pen | 0.9 |
| enzyme_esbl_ctx_m | bli | 0.25 |
| enzyme_esbl_ctx_m | bli_anti_pseudomonal | 0.25 |
| enzyme_esbl_ctx_m | bli_sulbactam | 0.25 |
| enzyme_esbl_ctx_m | c1_2g | 0.9 |
| enzyme_esbl_ctx_m | c3g | 0.85 |
| enzyme_esbl_ctx_m | c3g_bli | 0.85 |
| enzyme_esbl_ctx_m | c4g | 0.35 |
| enzyme_esbl_ctx_m | anti_mrsa_ceph | 0.35 |
| enzyme_esbl_ctx_m | siderophore_ceph | 0.35 |
| enzyme_esbl_ctx_m | cft_avi | 0.1 |
| enzyme_esbl_ctx_m | mer_vab | 0.1 |
| enzyme_esbl_ctx_m | azt_avi | 0.1 |
| enzyme_esbl_ctx_m | mono | 0.8 |
| enzyme_esbl_ctx_m | fq | 0.8 |
| enzyme_esbl_ctx_m | ag_group1 | 0.8 |
| enzyme_esbl_ctx_m | ag_group2 | 0.8 |
| enzyme_esbl_ctx_m | mls | 0.8 |
| enzyme_esbl_ctx_m | lincosamides | 0.8 |
| enzyme_esbl_ctx_m | glyc | 0.8 |
| enzyme_esbl_ctx_m | lipoglycopeptides | 0.8 |
| enzyme_esbl_ctx_m | tet | 0.8 |
| enzyme_esbl_ctx_m | glycylcyclines | 0.8 |
| enzyme_esbl_ctx_m | poly | 0.8 |
| enzyme_esbl_ctx_m | oxa | 0.8 |
| enzyme_esbl_ctx_m | chl | 0.8 |
| enzyme_esbl_ctx_m | sulf | 0.8 |
| enzyme_esbl_ctx_m | lipopeptides | 0.8 |
| enzyme_esbl_ctx_m | streptogramins | 0.8 |
| enzyme_esbl_ctx_m | nitrofurans | 0.8 |
| enzyme_esbl_ctx_m | phosphonic_acids | 0.8 |
| enzyme_esbl_ctx_m | nitroimidazoles | 0.8 |
| enzyme_esbl_ctx_m | rifamycins | 0.8 |
| enzyme_esbl_ctx_m | macrocycles | 0.8 |
| enzyme_esbl_ctx_m | steroid_antibacterials | 0.8 |
| enzyme_esbl_ctx_m | pleuromutilins | 0.8 |
| enzyme_esbl_ctx_m | other | 0.8 |
| enzyme_esbl_tem | pen | 0.85 |
| enzyme_esbl_tem | bli | 0.2 |
| enzyme_esbl_tem | bli_anti_pseudomonal | 0.2 |
| enzyme_esbl_tem | bli_sulbactam | 0.2 |
| enzyme_esbl_tem | c1_2g | 0.85 |
| enzyme_esbl_tem | c3g | 0.65 |
| enzyme_esbl_tem | c3g_bli | 0.65 |
| enzyme_esbl_tem | c4g | 0.25 |
| enzyme_esbl_tem | anti_mrsa_ceph | 0.25 |
| enzyme_esbl_tem | siderophore_ceph | 0.25 |
| enzyme_esbl_tem | cft_avi | 0.1 |
| enzyme_esbl_tem | mer_vab | 0.1 |
| enzyme_esbl_tem | azt_avi | 0.1 |
| enzyme_esbl_tem | mono | 0.6 |
| enzyme_esbl_tem | fq | 0.6 |
| enzyme_esbl_tem | ag_group1 | 0.6 |
| enzyme_esbl_tem | ag_group2 | 0.6 |
| enzyme_esbl_tem | mls | 0.6 |
| enzyme_esbl_tem | lincosamides | 0.6 |
| enzyme_esbl_tem | glyc | 0.6 |
| enzyme_esbl_tem | lipoglycopeptides | 0.6 |
| enzyme_esbl_tem | tet | 0.6 |
| enzyme_esbl_tem | glycylcyclines | 0.6 |
| enzyme_esbl_tem | poly | 0.6 |
| enzyme_esbl_tem | oxa | 0.6 |
| enzyme_esbl_tem | chl | 0.6 |
| enzyme_esbl_tem | sulf | 0.6 |
| enzyme_esbl_tem | lipopeptides | 0.6 |
| enzyme_esbl_tem | streptogramins | 0.6 |
| enzyme_esbl_tem | nitrofurans | 0.6 |
| enzyme_esbl_tem | phosphonic_acids | 0.6 |
| enzyme_esbl_tem | nitroimidazoles | 0.6 |
| enzyme_esbl_tem | rifamycins | 0.6 |
| enzyme_esbl_tem | macrocycles | 0.6 |
| enzyme_esbl_tem | steroid_antibacterials | 0.6 |
| enzyme_esbl_tem | pleuromutilins | 0.6 |
| enzyme_esbl_tem | other | 0.6 |
| enzyme_esbl_shv | pen | 0.8 |
| enzyme_esbl_shv | bli | 0.2 |
| enzyme_esbl_shv | bli_anti_pseudomonal | 0.2 |
| enzyme_esbl_shv | bli_sulbactam | 0.2 |
| enzyme_esbl_shv | c1_2g | 0.85 |
| enzyme_esbl_shv | c3g | 0.65 |
| enzyme_esbl_shv | c3g_bli | 0.65 |
| enzyme_esbl_shv | c4g | 0.3 |
| enzyme_esbl_shv | anti_mrsa_ceph | 0.3 |
| enzyme_esbl_shv | siderophore_ceph | 0.3 |
| enzyme_esbl_shv | cft_avi | 0.1 |
| enzyme_esbl_shv | mer_vab | 0.1 |
| enzyme_esbl_shv | azt_avi | 0.1 |
| enzyme_esbl_shv | mono | 0.55 |
| enzyme_esbl_shv | fq | 0.6 |
| enzyme_esbl_shv | ag_group1 | 0.6 |
| enzyme_esbl_shv | ag_group2 | 0.6 |
| enzyme_esbl_shv | mls | 0.6 |
| enzyme_esbl_shv | lincosamides | 0.6 |
| enzyme_esbl_shv | glyc | 0.6 |
| enzyme_esbl_shv | lipoglycopeptides | 0.6 |
| enzyme_esbl_shv | tet | 0.6 |
| enzyme_esbl_shv | glycylcyclines | 0.6 |
| enzyme_esbl_shv | poly | 0.6 |
| enzyme_esbl_shv | oxa | 0.6 |
| enzyme_esbl_shv | chl | 0.6 |
| enzyme_esbl_shv | sulf | 0.6 |
| enzyme_esbl_shv | lipopeptides | 0.6 |
| enzyme_esbl_shv | streptogramins | 0.6 |
| enzyme_esbl_shv | nitrofurans | 0.6 |
| enzyme_esbl_shv | phosphonic_acids | 0.6 |
| enzyme_esbl_shv | nitroimidazoles | 0.6 |
| enzyme_esbl_shv | rifamycins | 0.6 |
| enzyme_esbl_shv | macrocycles | 0.6 |
| enzyme_esbl_shv | steroid_antibacterials | 0.6 |
| enzyme_esbl_shv | pleuromutilins | 0.6 |
| enzyme_esbl_shv | other | 0.6 |
| enzyme_kpc | pen | 0.95 |
| enzyme_kpc | bli | 0.85 |
| enzyme_kpc | bli_anti_pseudomonal | 0.85 |
| enzyme_kpc | bli_sulbactam | 0.85 |
| enzyme_kpc | c1_2g | 0.95 |
| enzyme_kpc | c3g | 0.95 |
| enzyme_kpc | c3g_bli | 0.95 |
| enzyme_kpc | c4g | 0.85 |
| enzyme_kpc | anti_mrsa_ceph | 0.85 |
| enzyme_kpc | siderophore_ceph | 0.85 |
| enzyme_kpc | cft_avi | 0.3 |
| enzyme_kpc | mer_vab | 0.3 |
| enzyme_kpc | azt_avi | 0.3 |
| enzyme_kpc | carb_group1 | 0.9 |
| enzyme_kpc | carb_group2 | 0.9 |
| enzyme_kpc | mono | 0.9 |
| enzyme_kpc | fq | 0.95 |
| enzyme_kpc | ag_group1 | 0.95 |
| enzyme_kpc | ag_group2 | 0.95 |
| enzyme_kpc | mls | 0.95 |
| enzyme_kpc | lincosamides | 0.95 |
| enzyme_kpc | glyc | 0.95 |
| enzyme_kpc | lipoglycopeptides | 0.95 |
| enzyme_kpc | tet | 0.95 |
| enzyme_kpc | glycylcyclines | 0.95 |
| enzyme_kpc | poly | 0.95 |
| enzyme_kpc | oxa | 0.95 |
| enzyme_kpc | chl | 0.95 |
| enzyme_kpc | sulf | 0.95 |
| enzyme_kpc | lipopeptides | 0.95 |
| enzyme_kpc | streptogramins | 0.95 |
| enzyme_kpc | nitrofurans | 0.95 |
| enzyme_kpc | phosphonic_acids | 0.95 |
| enzyme_kpc | nitroimidazoles | 0.95 |
| enzyme_kpc | rifamycins | 0.95 |
| enzyme_kpc | macrocycles | 0.95 |
| enzyme_kpc | steroid_antibacterials | 0.95 |
| enzyme_kpc | pleuromutilins | 0.95 |
| enzyme_kpc | other | 0.95 |
| enzyme_ndm_vim | pen | 0.95 |
| enzyme_ndm_vim | bli | 0.95 |
| enzyme_ndm_vim | bli_anti_pseudomonal | 0.95 |
| enzyme_ndm_vim | bli_sulbactam | 0.95 |
| enzyme_ndm_vim | c1_2g | 0.95 |
| enzyme_ndm_vim | c3g | 0.95 |
| enzyme_ndm_vim | c3g_bli | 0.95 |
| enzyme_ndm_vim | c4g | 0.9 |
| enzyme_ndm_vim | anti_mrsa_ceph | 0.9 |
| enzyme_ndm_vim | siderophore_ceph | 0.9 |
| enzyme_ndm_vim | cft_avi | 0.95 |
| enzyme_ndm_vim | mer_vab | 0.95 |
| enzyme_ndm_vim | carb_group1 | 0.95 |
| enzyme_ndm_vim | carb_group2 | 0.95 |
| enzyme_ndm_vim | fq | 0.95 |
| enzyme_ndm_vim | ag_group1 | 0.95 |
| enzyme_ndm_vim | ag_group2 | 0.95 |
| enzyme_ndm_vim | mls | 0.95 |
| enzyme_ndm_vim | lincosamides | 0.95 |
| enzyme_ndm_vim | glyc | 0.95 |
| enzyme_ndm_vim | lipoglycopeptides | 0.95 |
| enzyme_ndm_vim | tet | 0.95 |
| enzyme_ndm_vim | glycylcyclines | 0.95 |
| enzyme_ndm_vim | poly | 0.95 |
| enzyme_ndm_vim | oxa | 0.95 |
| enzyme_ndm_vim | chl | 0.95 |
| enzyme_ndm_vim | sulf | 0.95 |
| enzyme_ndm_vim | lipopeptides | 0.95 |
| enzyme_ndm_vim | streptogramins | 0.95 |
| enzyme_ndm_vim | nitrofurans | 0.95 |
| enzyme_ndm_vim | phosphonic_acids | 0.95 |
| enzyme_ndm_vim | nitroimidazoles | 0.95 |
| enzyme_ndm_vim | rifamycins | 0.95 |
| enzyme_ndm_vim | macrocycles | 0.95 |
| enzyme_ndm_vim | steroid_antibacterials | 0.95 |
| enzyme_ndm_vim | pleuromutilins | 0.95 |
| enzyme_ndm_vim | other | 0.95 |
| enzyme_oxa_48 | pen | 0.8 |
| enzyme_oxa_48 | bli | 0.5 |
| enzyme_oxa_48 | bli_anti_pseudomonal | 0.5 |
| enzyme_oxa_48 | bli_sulbactam | 0.5 |
| enzyme_oxa_48 | c1_2g | 0.4 |
| enzyme_oxa_48 | c3g | 0.15 |
| enzyme_oxa_48 | c3g_bli | 0.15 |
| enzyme_oxa_48 | c4g | 0.1 |
| enzyme_oxa_48 | anti_mrsa_ceph | 0.1 |
| enzyme_oxa_48 | siderophore_ceph | 0.1 |
| enzyme_oxa_48 | cft_avi | 0.15 |
| enzyme_oxa_48 | mer_vab | 0.7 |
| enzyme_oxa_48 | carb_group1 | 0.7 |
| enzyme_oxa_48 | carb_group2 | 0.7 |
| enzyme_oxa_48 | fq | 0.6 |
| enzyme_oxa_48 | ag_group1 | 0.6 |
| enzyme_oxa_48 | ag_group2 | 0.6 |
| enzyme_oxa_48 | mls | 0.6 |
| enzyme_oxa_48 | lincosamides | 0.6 |
| enzyme_oxa_48 | glyc | 0.6 |
| enzyme_oxa_48 | lipoglycopeptides | 0.6 |
| enzyme_oxa_48 | tet | 0.6 |
| enzyme_oxa_48 | glycylcyclines | 0.6 |
| enzyme_oxa_48 | poly | 0.6 |
| enzyme_oxa_48 | oxa | 0.6 |
| enzyme_oxa_48 | chl | 0.6 |
| enzyme_oxa_48 | sulf | 0.6 |
| enzyme_oxa_48 | lipopeptides | 0.6 |
| enzyme_oxa_48 | streptogramins | 0.6 |
| enzyme_oxa_48 | nitrofurans | 0.6 |
| enzyme_oxa_48 | phosphonic_acids | 0.6 |
| enzyme_oxa_48 | nitroimidazoles | 0.6 |
| enzyme_oxa_48 | rifamycins | 0.6 |
| enzyme_oxa_48 | macrocycles | 0.6 |
| enzyme_oxa_48 | steroid_antibacterials | 0.6 |
| enzyme_oxa_48 | pleuromutilins | 0.6 |
| enzyme_oxa_48 | other | 0.6 |
| enzyme_ampc_cmy | pen | 0.7 |
| enzyme_ampc_cmy | bli | 0.6 |
| enzyme_ampc_cmy | bli_anti_pseudomonal | 0.6 |
| enzyme_ampc_cmy | bli_sulbactam | 0.6 |
| enzyme_ampc_cmy | c1_2g | 0.8 |
| enzyme_ampc_cmy | c3g | 0.8 |
| enzyme_ampc_cmy | c3g_bli | 0.8 |
| enzyme_ampc_cmy | c4g | 0.15 |
| enzyme_ampc_cmy | anti_mrsa_ceph | 0.15 |
| enzyme_ampc_cmy | siderophore_ceph | 0.15 |
| enzyme_ampc_cmy | cft_avi | 0.1 |
| enzyme_ampc_cmy | mer_vab | 0.1 |
| enzyme_ampc_cmy | azt_avi | 0.1 |
| enzyme_ampc_cmy | mono | 0.8 |
| enzyme_ampc_cmy | fq | 0.7 |
| enzyme_ampc_cmy | ag_group1 | 0.7 |
| enzyme_ampc_cmy | ag_group2 | 0.7 |
| enzyme_ampc_cmy | mls | 0.7 |
| enzyme_ampc_cmy | lincosamides | 0.7 |
| enzyme_ampc_cmy | glyc | 0.7 |
| enzyme_ampc_cmy | lipoglycopeptides | 0.7 |
| enzyme_ampc_cmy | tet | 0.7 |
| enzyme_ampc_cmy | glycylcyclines | 0.7 |
| enzyme_ampc_cmy | poly | 0.7 |
| enzyme_ampc_cmy | oxa | 0.7 |
| enzyme_ampc_cmy | chl | 0.7 |
| enzyme_ampc_cmy | sulf | 0.7 |
| enzyme_ampc_cmy | lipopeptides | 0.7 |
| enzyme_ampc_cmy | streptogramins | 0.7 |
| enzyme_ampc_cmy | nitrofurans | 0.7 |
| enzyme_ampc_cmy | phosphonic_acids | 0.7 |
| enzyme_ampc_cmy | nitroimidazoles | 0.7 |
| enzyme_ampc_cmy | rifamycins | 0.7 |
| enzyme_ampc_cmy | macrocycles | 0.7 |
| enzyme_ampc_cmy | steroid_antibacterials | 0.7 |
| enzyme_ampc_cmy | pleuromutilins | 0.7 |
| enzyme_ampc_cmy | other | 0.7 |
| enzyme_ampc_dha | pen | 0.7 |
| enzyme_ampc_dha | bli | 0.55 |
| enzyme_ampc_dha | bli_anti_pseudomonal | 0.55 |
| enzyme_ampc_dha | bli_sulbactam | 0.55 |
| enzyme_ampc_dha | c1_2g | 0.75 |
| enzyme_ampc_dha | c3g | 0.75 |
| enzyme_ampc_dha | c3g_bli | 0.75 |
| enzyme_ampc_dha | c4g | 0.15 |
| enzyme_ampc_dha | anti_mrsa_ceph | 0.15 |
| enzyme_ampc_dha | siderophore_ceph | 0.15 |
| enzyme_ampc_dha | cft_avi | 0.1 |
| enzyme_ampc_dha | mer_vab | 0.1 |
| enzyme_ampc_dha | azt_avi | 0.1 |
| enzyme_ampc_dha | mono | 0.75 |
| enzyme_ampc_dha | fq | 0.7 |
| enzyme_ampc_dha | ag_group1 | 0.7 |
| enzyme_ampc_dha | ag_group2 | 0.7 |
| enzyme_ampc_dha | mls | 0.7 |
| enzyme_ampc_dha | lincosamides | 0.7 |
| enzyme_ampc_dha | glyc | 0.7 |
| enzyme_ampc_dha | lipoglycopeptides | 0.7 |
| enzyme_ampc_dha | tet | 0.7 |
| enzyme_ampc_dha | glycylcyclines | 0.7 |
| enzyme_ampc_dha | poly | 0.7 |
| enzyme_ampc_dha | oxa | 0.7 |
| enzyme_ampc_dha | chl | 0.7 |
| enzyme_ampc_dha | sulf | 0.7 |
| enzyme_ampc_dha | lipopeptides | 0.7 |
| enzyme_ampc_dha | streptogramins | 0.7 |
| enzyme_ampc_dha | nitrofurans | 0.7 |
| enzyme_ampc_dha | phosphonic_acids | 0.7 |
| enzyme_ampc_dha | nitroimidazoles | 0.7 |
| enzyme_ampc_dha | rifamycins | 0.7 |
| enzyme_ampc_dha | macrocycles | 0.7 |
| enzyme_ampc_dha | steroid_antibacterials | 0.7 |
| enzyme_ampc_dha | pleuromutilins | 0.7 |
| enzyme_ampc_dha | other | 0.7 |
| mutation_ampc_derepression | pen | 0.7 |
| mutation_ampc_derepression | bli | 0.6 |
| mutation_ampc_derepression | bli_anti_pseudomonal | 0.6 |
| mutation_ampc_derepression | bli_sulbactam | 0.6 |
| mutation_ampc_derepression | c1_2g | 0.8 |
| mutation_ampc_derepression | c3g | 0.8 |
| mutation_ampc_derepression | c3g_bli | 0.8 |
| mutation_ampc_derepression | c4g | 0.2 |
| mutation_ampc_derepression | anti_mrsa_ceph | 0.2 |
| mutation_ampc_derepression | siderophore_ceph | 0.2 |
| mutation_ampc_derepression | cft_avi | 0.1 |
| mutation_ampc_derepression | mer_vab | 0.1 |
| mutation_ampc_derepression | azt_avi | 0.1 |
| mutation_ampc_derepression | mono | 0.8 |
| mutation_ampc_derepression | fq | 0.75 |
| mutation_ampc_derepression | ag_group1 | 0.75 |
| mutation_ampc_derepression | ag_group2 | 0.75 |
| mutation_ampc_derepression | mls | 0.75 |
| mutation_ampc_derepression | lincosamides | 0.75 |
| mutation_ampc_derepression | glyc | 0.75 |
| mutation_ampc_derepression | lipoglycopeptides | 0.75 |
| mutation_ampc_derepression | tet | 0.75 |
| mutation_ampc_derepression | glycylcyclines | 0.75 |
| mutation_ampc_derepression | poly | 0.75 |
| mutation_ampc_derepression | oxa | 0.75 |
| mutation_ampc_derepression | chl | 0.75 |
| mutation_ampc_derepression | sulf | 0.75 |
| mutation_ampc_derepression | lipopeptides | 0.75 |
| mutation_ampc_derepression | streptogramins | 0.75 |
| mutation_ampc_derepression | nitrofurans | 0.75 |
| mutation_ampc_derepression | phosphonic_acids | 0.75 |
| mutation_ampc_derepression | nitroimidazoles | 0.75 |
| mutation_ampc_derepression | rifamycins | 0.75 |
| mutation_ampc_derepression | macrocycles | 0.75 |
| mutation_ampc_derepression | steroid_antibacterials | 0.75 |
| mutation_ampc_derepression | pleuromutilins | 0.75 |
| mutation_ampc_derepression | other | 0.75 |
| target_site_pbp2a_meca | pen | 0.99 |
| target_site_pbp2a_meca | bli | 0.99 |
| target_site_pbp2a_meca | bli_anti_pseudomonal | 0.99 |
| target_site_pbp2a_meca | bli_sulbactam | 0.99 |
| target_site_pbp2a_meca | c1_2g | 0.99 |
| target_site_pbp2a_meca | c3g | 0.99 |
| target_site_pbp2a_meca | c3g_bli | 0.99 |
| target_site_pbp2a_meca | c4g | 0.7 |
| target_site_pbp2a_meca | anti_mrsa_ceph | 0.7 |
| target_site_pbp2a_meca | siderophore_ceph | 0.7 |
| target_site_pbp2a_meca | cft_avi | 0.99 |
| target_site_pbp2a_meca | mer_vab | 0.99 |
| target_site_pbp2a_meca | azt_avi | 0.99 |
| target_site_pbp2a_meca | carb_group1 | 0.85 |
| target_site_pbp2a_meca | carb_group2 | 0.85 |
| target_site_pbp2a_meca | mono | 0.99 |
| target_site_pbp2a_meca | fq | 0.99 |
| target_site_pbp2a_meca | ag_group1 | 0.99 |
| target_site_pbp2a_meca | ag_group2 | 0.99 |
| target_site_pbp2a_meca | mls | 0.99 |
| target_site_pbp2a_meca | lincosamides | 0.99 |
| target_site_pbp2a_meca | glyc | 0.99 |
| target_site_pbp2a_meca | lipoglycopeptides | 0.99 |
| target_site_pbp2a_meca | tet | 0.99 |
| target_site_pbp2a_meca | glycylcyclines | 0.99 |
| target_site_pbp2a_meca | poly | 0.99 |
| target_site_pbp2a_meca | oxa | 0.99 |
| target_site_pbp2a_meca | chl | 0.99 |
| target_site_pbp2a_meca | sulf | 0.99 |
| target_site_pbp2a_meca | lipopeptides | 0.99 |
| target_site_pbp2a_meca | streptogramins | 0.99 |
| target_site_pbp2a_meca | nitrofurans | 0.99 |
| target_site_pbp2a_meca | phosphonic_acids | 0.99 |
| target_site_pbp2a_meca | nitroimidazoles | 0.99 |
| target_site_pbp2a_meca | rifamycins | 0.99 |
| target_site_pbp2a_meca | macrocycles | 0.99 |
| target_site_pbp2a_meca | steroid_antibacterials | 0.99 |
| target_site_pbp2a_meca | pleuromutilins | 0.99 |
| target_site_pbp2a_meca | other | 0.99 |
| target_site_van_a | pen | 0.99 |
| target_site_van_a | bli | 0.99 |
| target_site_van_a | bli_anti_pseudomonal | 0.99 |
| target_site_van_a | bli_sulbactam | 0.99 |
| target_site_van_a | c1_2g | 0.99 |
| target_site_van_a | c3g | 0.99 |
| target_site_van_a | c3g_bli | 0.99 |
| target_site_van_a | c4g | 0.99 |
| target_site_van_a | anti_mrsa_ceph | 0.99 |
| target_site_van_a | siderophore_ceph | 0.99 |
| target_site_van_a | cft_avi | 0.99 |
| target_site_van_a | mer_vab | 0.99 |
| target_site_van_a | azt_avi | 0.99 |
| target_site_van_a | carb_group1 | 0.99 |
| target_site_van_a | carb_group2 | 0.99 |
| target_site_van_a | mono | 0.99 |
| target_site_van_a | fq | 0.99 |
| target_site_van_a | ag_group1 | 0.99 |
| target_site_van_a | ag_group2 | 0.99 |
| target_site_van_a | mls | 0.99 |
| target_site_van_a | lincosamides | 0.99 |
| target_site_van_a | glyc | 0.99 |
| target_site_van_a | lipoglycopeptides | 0.99 |
| target_site_van_a | tet | 0.99 |
| target_site_van_a | glycylcyclines | 0.99 |
| target_site_van_a | poly | 0.99 |
| target_site_van_a | oxa | 0.99 |
| target_site_van_a | chl | 0.99 |
| target_site_van_a | sulf | 0.99 |
| target_site_van_a | lipopeptides | 0.99 |
| target_site_van_a | streptogramins | 0.99 |
| target_site_van_a | nitrofurans | 0.99 |
| target_site_van_a | phosphonic_acids | 0.99 |
| target_site_van_a | nitroimidazoles | 0.99 |
| target_site_van_a | rifamycins | 0.99 |
| target_site_van_a | macrocycles | 0.99 |
| target_site_van_a | steroid_antibacterials | 0.99 |
| target_site_van_a | pleuromutilins | 0.99 |
| target_site_van_a | other | 0.99 |
| target_site_van_b | pen | 0.99 |
| target_site_van_b | bli | 0.99 |
| target_site_van_b | bli_anti_pseudomonal | 0.99 |
| target_site_van_b | bli_sulbactam | 0.99 |
| target_site_van_b | c1_2g | 0.99 |
| target_site_van_b | c3g | 0.99 |
| target_site_van_b | c3g_bli | 0.99 |
| target_site_van_b | c4g | 0.99 |
| target_site_van_b | anti_mrsa_ceph | 0.99 |
| target_site_van_b | siderophore_ceph | 0.99 |
| target_site_van_b | cft_avi | 0.99 |
| target_site_van_b | mer_vab | 0.99 |
| target_site_van_b | azt_avi | 0.99 |
| target_site_van_b | carb_group1 | 0.99 |
| target_site_van_b | carb_group2 | 0.99 |
| target_site_van_b | mono | 0.99 |
| target_site_van_b | fq | 0.99 |
| target_site_van_b | ag_group1 | 0.99 |
| target_site_van_b | ag_group2 | 0.99 |
| target_site_van_b | mls | 0.99 |
| target_site_van_b | lincosamides | 0.99 |
| target_site_van_b | glyc | 0.7 |
| target_site_van_b | lipoglycopeptides | 0.7 |
| target_site_van_b | tet | 0.99 |
| target_site_van_b | glycylcyclines | 0.99 |
| target_site_van_b | poly | 0.99 |
| target_site_van_b | oxa | 0.99 |
| target_site_van_b | chl | 0.99 |
| target_site_van_b | sulf | 0.99 |
| target_site_van_b | lipopeptides | 0.99 |
| target_site_van_b | streptogramins | 0.99 |
| target_site_van_b | nitrofurans | 0.99 |
| target_site_van_b | phosphonic_acids | 0.99 |
| target_site_van_b | nitroimidazoles | 0.99 |
| target_site_van_b | rifamycins | 0.99 |
| target_site_van_b | macrocycles | 0.99 |
| target_site_van_b | steroid_antibacterials | 0.99 |
| target_site_van_b | pleuromutilins | 0.99 |
| target_site_van_b | other | 0.99 |
| mutation_gyra_primary | fq | 0.4 |
| mutation_gyra_parc_secondary | fq | 0.95 |
| protection_qnr | fq | 0.2 |
| enzyme_16s_rrmt | pen | 0.95 |
| enzyme_16s_rrmt | bli | 0.95 |
| enzyme_16s_rrmt | bli_anti_pseudomonal | 0.95 |
| enzyme_16s_rrmt | bli_sulbactam | 0.95 |
| enzyme_16s_rrmt | c1_2g | 0.95 |
| enzyme_16s_rrmt | c3g | 0.95 |
| enzyme_16s_rrmt | c3g_bli | 0.95 |
| enzyme_16s_rrmt | c4g | 0.95 |
| enzyme_16s_rrmt | anti_mrsa_ceph | 0.95 |
| enzyme_16s_rrmt | siderophore_ceph | 0.95 |
| enzyme_16s_rrmt | cft_avi | 0.95 |
| enzyme_16s_rrmt | mer_vab | 0.95 |
| enzyme_16s_rrmt | azt_avi | 0.95 |
| enzyme_16s_rrmt | carb_group1 | 0.95 |
| enzyme_16s_rrmt | carb_group2 | 0.95 |
| enzyme_16s_rrmt | mono | 0.95 |
| enzyme_16s_rrmt | fq | 0.95 |
| enzyme_16s_rrmt | ag_group1 | 0.95 |
| enzyme_16s_rrmt | ag_group2 | 0.95 |
| enzyme_16s_rrmt | mls | 0.95 |
| enzyme_16s_rrmt | lincosamides | 0.95 |
| enzyme_16s_rrmt | glyc | 0.95 |
| enzyme_16s_rrmt | lipoglycopeptides | 0.95 |
| enzyme_16s_rrmt | tet | 0.95 |
| enzyme_16s_rrmt | glycylcyclines | 0.95 |
| enzyme_16s_rrmt | poly | 0.95 |
| enzyme_16s_rrmt | oxa | 0.95 |
| enzyme_16s_rrmt | chl | 0.95 |
| enzyme_16s_rrmt | sulf | 0.95 |
| enzyme_16s_rrmt | lipopeptides | 0.95 |
| enzyme_16s_rrmt | streptogramins | 0.95 |
| enzyme_16s_rrmt | nitrofurans | 0.95 |
| enzyme_16s_rrmt | phosphonic_acids | 0.95 |
| enzyme_16s_rrmt | nitroimidazoles | 0.95 |
| enzyme_16s_rrmt | rifamycins | 0.95 |
| enzyme_16s_rrmt | macrocycles | 0.95 |
| enzyme_16s_rrmt | steroid_antibacterials | 0.95 |
| enzyme_16s_rrmt | pleuromutilins | 0.95 |
| enzyme_16s_rrmt | other | 0.95 |
| target_site_erm_b | pen | 0.9 |
| target_site_erm_b | bli | 0.9 |
| target_site_erm_b | bli_anti_pseudomonal | 0.9 |
| target_site_erm_b | bli_sulbactam | 0.9 |
| target_site_erm_b | c1_2g | 0.9 |
| target_site_erm_b | c3g | 0.9 |
| target_site_erm_b | c3g_bli | 0.9 |
| target_site_erm_b | c4g | 0.9 |
| target_site_erm_b | anti_mrsa_ceph | 0.9 |
| target_site_erm_b | siderophore_ceph | 0.9 |
| target_site_erm_b | cft_avi | 0.9 |
| target_site_erm_b | mer_vab | 0.9 |
| target_site_erm_b | azt_avi | 0.9 |
| target_site_erm_b | carb_group1 | 0.9 |
| target_site_erm_b | carb_group2 | 0.9 |
| target_site_erm_b | mono | 0.9 |
| target_site_erm_b | fq | 0.9 |
| target_site_erm_b | ag_group1 | 0.9 |
| target_site_erm_b | ag_group2 | 0.9 |
| target_site_erm_b | mls | 0.9 |
| target_site_erm_b | lincosamides | 0.9 |
| target_site_erm_b | glyc | 0.9 |
| target_site_erm_b | lipoglycopeptides | 0.9 |
| target_site_erm_b | tet | 0.9 |
| target_site_erm_b | glycylcyclines | 0.9 |
| target_site_erm_b | poly | 0.9 |
| target_site_erm_b | oxa | 0.9 |
| target_site_erm_b | chl | 0.9 |
| target_site_erm_b | sulf | 0.9 |
| target_site_erm_b | lipopeptides | 0.9 |
| target_site_erm_b | nitrofurans | 0.9 |
| target_site_erm_b | phosphonic_acids | 0.9 |
| target_site_erm_b | nitroimidazoles | 0.9 |
| target_site_erm_b | rifamycins | 0.9 |
| target_site_erm_b | macrocycles | 0.9 |
| target_site_erm_b | steroid_antibacterials | 0.9 |
| target_site_erm_b | pleuromutilins | 0.9 |
| target_site_erm_b | other | 0.9 |
| target_site_cfr | pen | 0.95 |
| target_site_cfr | bli | 0.95 |
| target_site_cfr | bli_anti_pseudomonal | 0.95 |
| target_site_cfr | bli_sulbactam | 0.95 |
| target_site_cfr | c1_2g | 0.95 |
| target_site_cfr | c3g | 0.95 |
| target_site_cfr | c3g_bli | 0.95 |
| target_site_cfr | c4g | 0.95 |
| target_site_cfr | anti_mrsa_ceph | 0.95 |
| target_site_cfr | siderophore_ceph | 0.95 |
| target_site_cfr | cft_avi | 0.95 |
| target_site_cfr | mer_vab | 0.95 |
| target_site_cfr | azt_avi | 0.95 |
| target_site_cfr | carb_group1 | 0.95 |
| target_site_cfr | carb_group2 | 0.95 |
| target_site_cfr | mono | 0.95 |
| target_site_cfr | fq | 0.95 |
| target_site_cfr | ag_group1 | 0.95 |
| target_site_cfr | ag_group2 | 0.95 |
| target_site_cfr | mls | 0.7 |
| target_site_cfr | lincosamides | 0.7 |
| target_site_cfr | glyc | 0.95 |
| target_site_cfr | lipoglycopeptides | 0.95 |
| target_site_cfr | tet | 0.95 |
| target_site_cfr | glycylcyclines | 0.95 |
| target_site_cfr | poly | 0.95 |
| target_site_cfr | oxa | 0.9 |
| target_site_cfr | chl | 0.7 |
| target_site_cfr | sulf | 0.95 |
| target_site_cfr | lipopeptides | 0.95 |
| target_site_cfr | streptogramins | 0.95 |
| target_site_cfr | nitrofurans | 0.95 |
| target_site_cfr | phosphonic_acids | 0.95 |
| target_site_cfr | nitroimidazoles | 0.95 |
| target_site_cfr | rifamycins | 0.95 |
| target_site_cfr | macrocycles | 0.95 |
| target_site_cfr | steroid_antibacterials | 0.95 |
| target_site_cfr | pleuromutilins | 0.95 |
| target_site_cfr | other | 0.95 |
| enzyme_cat | pen | 0.9 |
| enzyme_cat | bli | 0.9 |
| enzyme_cat | bli_anti_pseudomonal | 0.9 |
| enzyme_cat | bli_sulbactam | 0.9 |
| enzyme_cat | c1_2g | 0.9 |
| enzyme_cat | c3g | 0.9 |
| enzyme_cat | c3g_bli | 0.9 |
| enzyme_cat | c4g | 0.9 |
| enzyme_cat | anti_mrsa_ceph | 0.9 |
| enzyme_cat | siderophore_ceph | 0.9 |
| enzyme_cat | cft_avi | 0.9 |
| enzyme_cat | mer_vab | 0.9 |
| enzyme_cat | azt_avi | 0.9 |
| enzyme_cat | carb_group1 | 0.9 |
| enzyme_cat | carb_group2 | 0.9 |
| enzyme_cat | mono | 0.9 |
| enzyme_cat | fq | 0.9 |
| enzyme_cat | ag_group1 | 0.9 |
| enzyme_cat | ag_group2 | 0.9 |
| enzyme_cat | mls | 0.9 |
| enzyme_cat | lincosamides | 0.9 |
| enzyme_cat | glyc | 0.9 |
| enzyme_cat | lipoglycopeptides | 0.9 |
| enzyme_cat | tet | 0.9 |
| enzyme_cat | glycylcyclines | 0.9 |
| enzyme_cat | poly | 0.9 |
| enzyme_cat | oxa | 0.9 |
| enzyme_cat | chl | 0.9 |
| enzyme_cat | sulf | 0.9 |
| enzyme_cat | lipopeptides | 0.9 |
| enzyme_cat | streptogramins | 0.9 |
| enzyme_cat | nitrofurans | 0.9 |
| enzyme_cat | phosphonic_acids | 0.9 |
| enzyme_cat | nitroimidazoles | 0.9 |
| enzyme_cat | rifamycins | 0.9 |
| enzyme_cat | macrocycles | 0.9 |
| enzyme_cat | steroid_antibacterials | 0.9 |
| enzyme_cat | pleuromutilins | 0.9 |
| enzyme_cat | other | 0.9 |
| efflux_acrab_tolc | c1_2g | 0.3 |
| efflux_acrab_tolc | cft_avi | 0.3 |
| efflux_acrab_tolc | mer_vab | 0.3 |
| efflux_acrab_tolc | azt_avi | 0.3 |
| efflux_acrab_tolc | carb_group1 | 0.3 |
| efflux_acrab_tolc | carb_group2 | 0.3 |
| efflux_acrab_tolc | mono | 0.3 |
| efflux_acrab_tolc | fq | 0.25 |
| efflux_acrab_tolc | glyc | 0.3 |
| efflux_acrab_tolc | lipoglycopeptides | 0.3 |
| efflux_acrab_tolc | tet | 0.25 |
| efflux_acrab_tolc | glycylcyclines | 0.25 |
| efflux_acrab_tolc | poly | 0.3 |
| efflux_acrab_tolc | oxa | 0.3 |
| efflux_acrab_tolc | chl | 0.2 |
| efflux_acrab_tolc | sulf | 0.3 |
| efflux_acrab_tolc | lipopeptides | 0.3 |
| efflux_acrab_tolc | streptogramins | 0.3 |
| efflux_acrab_tolc | nitrofurans | 0.3 |
| efflux_acrab_tolc | phosphonic_acids | 0.3 |
| efflux_acrab_tolc | nitroimidazoles | 0.3 |
| efflux_acrab_tolc | rifamycins | 0.3 |
| efflux_acrab_tolc | macrocycles | 0.3 |
| efflux_acrab_tolc | steroid_antibacterials | 0.3 |
| efflux_acrab_tolc | pleuromutilins | 0.3 |
| efflux_acrab_tolc | other | 0.3 |
| efflux_mexxy_oprm | pen | 0.3 |
| efflux_mexxy_oprm | bli | 0.3 |
| efflux_mexxy_oprm | bli_anti_pseudomonal | 0.3 |
| efflux_mexxy_oprm | bli_sulbactam | 0.3 |
| efflux_mexxy_oprm | c1_2g | 0.3 |
| efflux_mexxy_oprm | c3g | 0.3 |
| efflux_mexxy_oprm | c3g_bli | 0.3 |
| efflux_mexxy_oprm | c4g | 0.2 |
| efflux_mexxy_oprm | anti_mrsa_ceph | 0.2 |
| efflux_mexxy_oprm | siderophore_ceph | 0.2 |
| efflux_mexxy_oprm | cft_avi | 0.3 |
| efflux_mexxy_oprm | mer_vab | 0.3 |
| efflux_mexxy_oprm | azt_avi | 0.3 |
| efflux_mexxy_oprm | carb_group1 | 0.05 |
| efflux_mexxy_oprm | carb_group2 | 0.05 |
| efflux_mexxy_oprm | mono | 0.3 |
| efflux_mexxy_oprm | fq | 0.2 |
| efflux_mexxy_oprm | ag_group1 | 0.3 |
| efflux_mexxy_oprm | ag_group2 | 0.3 |
| efflux_mexxy_oprm | mls | 0.3 |
| efflux_mexxy_oprm | lincosamides | 0.3 |
| efflux_mexxy_oprm | glyc | 0.3 |
| efflux_mexxy_oprm | lipoglycopeptides | 0.3 |
| efflux_mexxy_oprm | tet | 0.3 |
| efflux_mexxy_oprm | glycylcyclines | 0.3 |
| efflux_mexxy_oprm | poly | 0.3 |
| efflux_mexxy_oprm | oxa | 0.3 |
| efflux_mexxy_oprm | chl | 0.3 |
| efflux_mexxy_oprm | sulf | 0.3 |
| efflux_mexxy_oprm | lipopeptides | 0.3 |
| efflux_mexxy_oprm | streptogramins | 0.3 |
| efflux_mexxy_oprm | nitrofurans | 0.3 |
| efflux_mexxy_oprm | phosphonic_acids | 0.3 |
| efflux_mexxy_oprm | nitroimidazoles | 0.3 |
| efflux_mexxy_oprm | rifamycins | 0.3 |
| efflux_mexxy_oprm | macrocycles | 0.3 |
| efflux_mexxy_oprm | steroid_antibacterials | 0.3 |
| efflux_mexxy_oprm | pleuromutilins | 0.3 |
| efflux_mexxy_oprm | other | 0.3 |
| porin_loss_ompk35_36 | pen | 0.3 |
| porin_loss_ompk35_36 | bli | 0.4 |
| porin_loss_ompk35_36 | bli_anti_pseudomonal | 0.4 |
| porin_loss_ompk35_36 | bli_sulbactam | 0.4 |
| porin_loss_ompk35_36 | c3g | 0.4 |
| porin_loss_ompk35_36 | c3g_bli | 0.4 |
| porin_loss_ompk35_36 | c4g | 0.3 |
| porin_loss_ompk35_36 | anti_mrsa_ceph | 0.3 |
| porin_loss_ompk35_36 | siderophore_ceph | 0.3 |
| porin_loss_ompk35_36 | cft_avi | 0.25 |
| porin_loss_ompk35_36 | mer_vab | 0.25 |
| porin_loss_ompk35_36 | azt_avi | 0.25 |
| porin_loss_ompk35_36 | carb_group1 | 0.4 |
| porin_loss_ompk35_36 | carb_group2 | 0.4 |
| porin_loss_ompk35_36 | mono | 0.4 |
| porin_loss_oprd | mer_vab | 0.8 |
| porin_loss_oprd | carb_group2 | 0.8 |
| modification_mcr_1 | pen | 0.85 |
| modification_mcr_1 | bli | 0.85 |
| modification_mcr_1 | bli_anti_pseudomonal | 0.85 |
| modification_mcr_1 | bli_sulbactam | 0.85 |
| modification_mcr_1 | c1_2g | 0.85 |
| modification_mcr_1 | c3g | 0.85 |
| modification_mcr_1 | c3g_bli | 0.85 |
| modification_mcr_1 | c4g | 0.85 |
| modification_mcr_1 | anti_mrsa_ceph | 0.85 |
| modification_mcr_1 | siderophore_ceph | 0.85 |
| modification_mcr_1 | cft_avi | 0.85 |
| modification_mcr_1 | mer_vab | 0.85 |
| modification_mcr_1 | azt_avi | 0.85 |
| modification_mcr_1 | carb_group1 | 0.85 |
| modification_mcr_1 | carb_group2 | 0.85 |
| modification_mcr_1 | mono | 0.85 |
| modification_mcr_1 | fq | 0.85 |
| modification_mcr_1 | ag_group1 | 0.85 |
| modification_mcr_1 | ag_group2 | 0.85 |
| modification_mcr_1 | mls | 0.85 |
| modification_mcr_1 | lincosamides | 0.85 |
| modification_mcr_1 | glyc | 0.85 |
| modification_mcr_1 | lipoglycopeptides | 0.85 |
| modification_mcr_1 | tet | 0.85 |
| modification_mcr_1 | glycylcyclines | 0.85 |
| modification_mcr_1 | poly | 0.85 |
| modification_mcr_1 | oxa | 0.85 |
| modification_mcr_1 | chl | 0.85 |
| modification_mcr_1 | sulf | 0.85 |
| modification_mcr_1 | lipopeptides | 0.85 |
| modification_mcr_1 | streptogramins | 0.85 |
| modification_mcr_1 | nitrofurans | 0.85 |
| modification_mcr_1 | phosphonic_acids | 0.85 |
| modification_mcr_1 | nitroimidazoles | 0.85 |
| modification_mcr_1 | rifamycins | 0.85 |
| modification_mcr_1 | macrocycles | 0.85 |
| modification_mcr_1 | steroid_antibacterials | 0.85 |
| modification_mcr_1 | pleuromutilins | 0.85 |
| modification_mcr_1 | other | 0.85 |
| mutation_polymyxin_regulatory | pen | 0.9 |
| mutation_polymyxin_regulatory | bli | 0.9 |
| mutation_polymyxin_regulatory | bli_anti_pseudomonal | 0.9 |
| mutation_polymyxin_regulatory | bli_sulbactam | 0.9 |
| mutation_polymyxin_regulatory | c1_2g | 0.9 |
| mutation_polymyxin_regulatory | c3g | 0.9 |
| mutation_polymyxin_regulatory | c3g_bli | 0.9 |
| mutation_polymyxin_regulatory | c4g | 0.9 |
| mutation_polymyxin_regulatory | anti_mrsa_ceph | 0.9 |
| mutation_polymyxin_regulatory | siderophore_ceph | 0.9 |
| mutation_polymyxin_regulatory | cft_avi | 0.9 |
| mutation_polymyxin_regulatory | mer_vab | 0.9 |
| mutation_polymyxin_regulatory | azt_avi | 0.9 |
| mutation_polymyxin_regulatory | carb_group1 | 0.9 |
| mutation_polymyxin_regulatory | carb_group2 | 0.9 |
| mutation_polymyxin_regulatory | mono | 0.9 |
| mutation_polymyxin_regulatory | fq | 0.9 |
| mutation_polymyxin_regulatory | ag_group1 | 0.9 |
| mutation_polymyxin_regulatory | ag_group2 | 0.9 |
| mutation_polymyxin_regulatory | mls | 0.9 |
| mutation_polymyxin_regulatory | lincosamides | 0.9 |
| mutation_polymyxin_regulatory | glyc | 0.9 |
| mutation_polymyxin_regulatory | lipoglycopeptides | 0.9 |
| mutation_polymyxin_regulatory | tet | 0.9 |
| mutation_polymyxin_regulatory | glycylcyclines | 0.9 |
| mutation_polymyxin_regulatory | poly | 0.9 |
| mutation_polymyxin_regulatory | oxa | 0.9 |
| mutation_polymyxin_regulatory | chl | 0.9 |
| mutation_polymyxin_regulatory | sulf | 0.9 |
| mutation_polymyxin_regulatory | lipopeptides | 0.9 |
| mutation_polymyxin_regulatory | streptogramins | 0.9 |
| mutation_polymyxin_regulatory | nitrofurans | 0.9 |
| mutation_polymyxin_regulatory | phosphonic_acids | 0.9 |
| mutation_polymyxin_regulatory | nitroimidazoles | 0.9 |
| mutation_polymyxin_regulatory | rifamycins | 0.9 |
| mutation_polymyxin_regulatory | macrocycles | 0.9 |
| mutation_polymyxin_regulatory | steroid_antibacterials | 0.9 |
| mutation_polymyxin_regulatory | pleuromutilins | 0.9 |
| mutation_polymyxin_regulatory | other | 0.9 |
| global_efflux_pump | c1_2g | 0.2 |
| global_efflux_pump | cft_avi | 0.2 |
| global_efflux_pump | mer_vab | 0.2 |
| global_efflux_pump | azt_avi | 0.2 |
| global_efflux_pump | carb_group1 | 0.2 |
| global_efflux_pump | carb_group2 | 0.2 |
| global_efflux_pump | mono | 0.2 |
| global_efflux_pump | fq | 0.15 |
| global_efflux_pump | mls | 0.1 |
| global_efflux_pump | lincosamides | 0.1 |
| global_efflux_pump | glyc | 0.2 |
| global_efflux_pump | lipoglycopeptides | 0.2 |
| global_efflux_pump | tet | 0.15 |
| global_efflux_pump | glycylcyclines | 0.15 |
| global_efflux_pump | poly | 0.2 |
| global_efflux_pump | oxa | 0.2 |
| global_efflux_pump | chl | 0.15 |
| global_efflux_pump | sulf | 0.2 |
| global_efflux_pump | lipopeptides | 0.2 |
| global_efflux_pump | streptogramins | 0.2 |
| global_efflux_pump | nitrofurans | 0.2 |
| global_efflux_pump | phosphonic_acids | 0.2 |
| global_efflux_pump | nitroimidazoles | 0.2 |
| global_efflux_pump | rifamycins | 0.2 |
| global_efflux_pump | macrocycles | 0.2 |
| global_efflux_pump | steroid_antibacterials | 0.2 |
| global_efflux_pump | pleuromutilins | 0.2 |
| global_efflux_pump | other | 0.2 |
| mutation_folate_pathway | pen | 0.85 |
| mutation_folate_pathway | bli | 0.85 |
| mutation_folate_pathway | bli_anti_pseudomonal | 0.85 |
| mutation_folate_pathway | bli_sulbactam | 0.85 |
| mutation_folate_pathway | c1_2g | 0.85 |
| mutation_folate_pathway | c3g | 0.85 |
| mutation_folate_pathway | c3g_bli | 0.85 |
| mutation_folate_pathway | c4g | 0.85 |
| mutation_folate_pathway | anti_mrsa_ceph | 0.85 |
| mutation_folate_pathway | siderophore_ceph | 0.85 |
| mutation_folate_pathway | cft_avi | 0.85 |
| mutation_folate_pathway | mer_vab | 0.85 |
| mutation_folate_pathway | azt_avi | 0.85 |
| mutation_folate_pathway | carb_group1 | 0.85 |
| mutation_folate_pathway | carb_group2 | 0.85 |
| mutation_folate_pathway | mono | 0.85 |
| mutation_folate_pathway | fq | 0.85 |
| mutation_folate_pathway | ag_group1 | 0.85 |
| mutation_folate_pathway | ag_group2 | 0.85 |
| mutation_folate_pathway | mls | 0.85 |
| mutation_folate_pathway | lincosamides | 0.85 |
| mutation_folate_pathway | glyc | 0.85 |
| mutation_folate_pathway | lipoglycopeptides | 0.85 |
| mutation_folate_pathway | tet | 0.85 |
| mutation_folate_pathway | glycylcyclines | 0.85 |
| mutation_folate_pathway | poly | 0.85 |
| mutation_folate_pathway | oxa | 0.85 |
| mutation_folate_pathway | chl | 0.85 |
| mutation_folate_pathway | sulf | 0.85 |
| mutation_folate_pathway | lipopeptides | 0.85 |
| mutation_folate_pathway | streptogramins | 0.85 |
| mutation_folate_pathway | nitrofurans | 0.85 |
| mutation_folate_pathway | phosphonic_acids | 0.85 |
| mutation_folate_pathway | nitroimidazoles | 0.85 |
| mutation_folate_pathway | rifamycins | 0.85 |
| mutation_folate_pathway | macrocycles | 0.85 |
| mutation_folate_pathway | steroid_antibacterials | 0.85 |
| mutation_folate_pathway | pleuromutilins | 0.85 |
| mutation_folate_pathway | other | 0.85 |
| mutation_nitroreductase | pen | 0.7 |
| mutation_nitroreductase | bli | 0.7 |
| mutation_nitroreductase | bli_anti_pseudomonal | 0.7 |
| mutation_nitroreductase | bli_sulbactam | 0.7 |
| mutation_nitroreductase | c1_2g | 0.7 |
| mutation_nitroreductase | c3g | 0.7 |
| mutation_nitroreductase | c3g_bli | 0.7 |
| mutation_nitroreductase | c4g | 0.7 |
| mutation_nitroreductase | anti_mrsa_ceph | 0.7 |
| mutation_nitroreductase | siderophore_ceph | 0.7 |
| mutation_nitroreductase | cft_avi | 0.7 |
| mutation_nitroreductase | mer_vab | 0.7 |
| mutation_nitroreductase | azt_avi | 0.7 |
| mutation_nitroreductase | carb_group1 | 0.7 |
| mutation_nitroreductase | carb_group2 | 0.7 |
| mutation_nitroreductase | mono | 0.7 |
| mutation_nitroreductase | fq | 0.7 |
| mutation_nitroreductase | ag_group1 | 0.7 |
| mutation_nitroreductase | ag_group2 | 0.7 |
| mutation_nitroreductase | mls | 0.7 |
| mutation_nitroreductase | lincosamides | 0.7 |
| mutation_nitroreductase | glyc | 0.7 |
| mutation_nitroreductase | lipoglycopeptides | 0.7 |
| mutation_nitroreductase | tet | 0.7 |
| mutation_nitroreductase | glycylcyclines | 0.7 |
| mutation_nitroreductase | poly | 0.7 |
| mutation_nitroreductase | oxa | 0.7 |
| mutation_nitroreductase | chl | 0.7 |
| mutation_nitroreductase | sulf | 0.7 |
| mutation_nitroreductase | lipopeptides | 0.7 |
| mutation_nitroreductase | streptogramins | 0.7 |
| mutation_nitroreductase | nitrofurans | 0.7 |
| mutation_nitroreductase | phosphonic_acids | 0.7 |
| mutation_nitroreductase | nitroimidazoles | 0.7 |
| mutation_nitroreductase | rifamycins | 0.7 |
| mutation_nitroreductase | macrocycles | 0.7 |
| mutation_nitroreductase | steroid_antibacterials | 0.7 |
| mutation_nitroreductase | pleuromutilins | 0.7 |
| mutation_nitroreductase | other | 0.7 |
| enzyme_fos | pen | 0.8 |
| enzyme_fos | bli | 0.8 |
| enzyme_fos | bli_anti_pseudomonal | 0.8 |
| enzyme_fos | bli_sulbactam | 0.8 |
| enzyme_fos | c1_2g | 0.8 |
| enzyme_fos | c3g | 0.8 |
| enzyme_fos | c3g_bli | 0.8 |
| enzyme_fos | c4g | 0.8 |
| enzyme_fos | anti_mrsa_ceph | 0.8 |
| enzyme_fos | siderophore_ceph | 0.8 |
| enzyme_fos | cft_avi | 0.8 |
| enzyme_fos | mer_vab | 0.8 |
| enzyme_fos | azt_avi | 0.8 |
| enzyme_fos | carb_group1 | 0.8 |
| enzyme_fos | carb_group2 | 0.8 |
| enzyme_fos | mono | 0.8 |
| enzyme_fos | fq | 0.8 |
| enzyme_fos | ag_group1 | 0.8 |
| enzyme_fos | ag_group2 | 0.8 |
| enzyme_fos | mls | 0.8 |
| enzyme_fos | lincosamides | 0.8 |
| enzyme_fos | glyc | 0.8 |
| enzyme_fos | lipoglycopeptides | 0.8 |
| enzyme_fos | tet | 0.8 |
| enzyme_fos | glycylcyclines | 0.8 |
| enzyme_fos | poly | 0.8 |
| enzyme_fos | oxa | 0.8 |
| enzyme_fos | chl | 0.8 |
| enzyme_fos | sulf | 0.8 |
| enzyme_fos | lipopeptides | 0.8 |
| enzyme_fos | streptogramins | 0.8 |
| enzyme_fos | nitrofurans | 0.8 |
| enzyme_fos | phosphonic_acids | 0.8 |
| enzyme_fos | nitroimidazoles | 0.8 |
| enzyme_fos | rifamycins | 0.8 |
| enzyme_fos | macrocycles | 0.8 |
| enzyme_fos | steroid_antibacterials | 0.8 |
| enzyme_fos | pleuromutilins | 0.8 |
| enzyme_fos | other | 0.8 |
| mutation_mpr_f | pen | 0.6 |
| mutation_mpr_f | bli | 0.6 |
| mutation_mpr_f | bli_anti_pseudomonal | 0.6 |
| mutation_mpr_f | bli_sulbactam | 0.6 |
| mutation_mpr_f | c1_2g | 0.6 |
| mutation_mpr_f | c3g | 0.6 |
| mutation_mpr_f | c3g_bli | 0.6 |
| mutation_mpr_f | c4g | 0.6 |
| mutation_mpr_f | anti_mrsa_ceph | 0.6 |
| mutation_mpr_f | siderophore_ceph | 0.6 |
| mutation_mpr_f | cft_avi | 0.6 |
| mutation_mpr_f | mer_vab | 0.6 |
| mutation_mpr_f | azt_avi | 0.6 |
| mutation_mpr_f | carb_group1 | 0.6 |
| mutation_mpr_f | carb_group2 | 0.6 |
| mutation_mpr_f | mono | 0.6 |
| mutation_mpr_f | fq | 0.6 |
| mutation_mpr_f | ag_group1 | 0.6 |
| mutation_mpr_f | ag_group2 | 0.6 |
| mutation_mpr_f | mls | 0.6 |
| mutation_mpr_f | lincosamides | 0.6 |
| mutation_mpr_f | glyc | 0.6 |
| mutation_mpr_f | lipoglycopeptides | 0.6 |
| mutation_mpr_f | tet | 0.6 |
| mutation_mpr_f | glycylcyclines | 0.6 |
| mutation_mpr_f | poly | 0.6 |
| mutation_mpr_f | oxa | 0.6 |
| mutation_mpr_f | chl | 0.6 |
| mutation_mpr_f | sulf | 0.6 |
| mutation_mpr_f | lipopeptides | 0.6 |
| mutation_mpr_f | streptogramins | 0.6 |
| mutation_mpr_f | nitrofurans | 0.6 |
| mutation_mpr_f | phosphonic_acids | 0.6 |
| mutation_mpr_f | nitroimidazoles | 0.6 |
| mutation_mpr_f | rifamycins | 0.6 |
| mutation_mpr_f | macrocycles | 0.6 |
| mutation_mpr_f | steroid_antibacterials | 0.6 |
| mutation_mpr_f | pleuromutilins | 0.6 |
| mutation_mpr_f | other | 0.6 |
| mutation_liafsr_cls | pen | 0.75 |
| mutation_liafsr_cls | bli | 0.75 |
| mutation_liafsr_cls | bli_anti_pseudomonal | 0.75 |
| mutation_liafsr_cls | bli_sulbactam | 0.75 |
| mutation_liafsr_cls | c1_2g | 0.75 |
| mutation_liafsr_cls | c3g | 0.75 |
| mutation_liafsr_cls | c3g_bli | 0.75 |
| mutation_liafsr_cls | c4g | 0.75 |
| mutation_liafsr_cls | anti_mrsa_ceph | 0.75 |
| mutation_liafsr_cls | siderophore_ceph | 0.75 |
| mutation_liafsr_cls | cft_avi | 0.75 |
| mutation_liafsr_cls | mer_vab | 0.75 |
| mutation_liafsr_cls | azt_avi | 0.75 |
| mutation_liafsr_cls | carb_group1 | 0.75 |
| mutation_liafsr_cls | carb_group2 | 0.75 |
| mutation_liafsr_cls | mono | 0.75 |
| mutation_liafsr_cls | fq | 0.75 |
| mutation_liafsr_cls | ag_group1 | 0.75 |
| mutation_liafsr_cls | ag_group2 | 0.75 |
| mutation_liafsr_cls | mls | 0.75 |
| mutation_liafsr_cls | lincosamides | 0.75 |
| mutation_liafsr_cls | glyc | 0.75 |
| mutation_liafsr_cls | lipoglycopeptides | 0.75 |
| mutation_liafsr_cls | tet | 0.75 |
| mutation_liafsr_cls | glycylcyclines | 0.75 |
| mutation_liafsr_cls | poly | 0.75 |
| mutation_liafsr_cls | oxa | 0.75 |
| mutation_liafsr_cls | chl | 0.75 |
| mutation_liafsr_cls | sulf | 0.75 |
| mutation_liafsr_cls | lipopeptides | 0.75 |
| mutation_liafsr_cls | streptogramins | 0.75 |
| mutation_liafsr_cls | nitrofurans | 0.75 |
| mutation_liafsr_cls | phosphonic_acids | 0.75 |
| mutation_liafsr_cls | nitroimidazoles | 0.75 |
| mutation_liafsr_cls | rifamycins | 0.75 |
| mutation_liafsr_cls | macrocycles | 0.75 |
| mutation_liafsr_cls | steroid_antibacterials | 0.75 |
| mutation_liafsr_cls | pleuromutilins | 0.75 |
| mutation_liafsr_cls | other | 0.75 |
| mutation_rpo_b | pen | 0.95 |
| mutation_rpo_b | bli | 0.95 |
| mutation_rpo_b | bli_anti_pseudomonal | 0.95 |
| mutation_rpo_b | bli_sulbactam | 0.95 |
| mutation_rpo_b | c1_2g | 0.95 |
| mutation_rpo_b | c3g | 0.95 |
| mutation_rpo_b | c3g_bli | 0.95 |
| mutation_rpo_b | c4g | 0.95 |
| mutation_rpo_b | anti_mrsa_ceph | 0.95 |
| mutation_rpo_b | siderophore_ceph | 0.95 |
| mutation_rpo_b | cft_avi | 0.95 |
| mutation_rpo_b | mer_vab | 0.95 |
| mutation_rpo_b | azt_avi | 0.95 |
| mutation_rpo_b | carb_group1 | 0.95 |
| mutation_rpo_b | carb_group2 | 0.95 |
| mutation_rpo_b | mono | 0.95 |
| mutation_rpo_b | fq | 0.95 |
| mutation_rpo_b | ag_group1 | 0.95 |
| mutation_rpo_b | ag_group2 | 0.95 |
| mutation_rpo_b | mls | 0.95 |
| mutation_rpo_b | lincosamides | 0.95 |
| mutation_rpo_b | glyc | 0.95 |
| mutation_rpo_b | lipoglycopeptides | 0.95 |
| mutation_rpo_b | tet | 0.95 |
| mutation_rpo_b | glycylcyclines | 0.95 |
| mutation_rpo_b | poly | 0.95 |
| mutation_rpo_b | oxa | 0.95 |
| mutation_rpo_b | chl | 0.95 |
| mutation_rpo_b | sulf | 0.95 |
| mutation_rpo_b | lipopeptides | 0.95 |
| mutation_rpo_b | streptogramins | 0.95 |
| mutation_rpo_b | nitrofurans | 0.95 |
| mutation_rpo_b | phosphonic_acids | 0.95 |
| mutation_rpo_b | nitroimidazoles | 0.95 |
| mutation_rpo_b | rifamycins | 0.95 |
| mutation_rpo_b | macrocycles | 0.95 |
| mutation_rpo_b | steroid_antibacterials | 0.95 |
| mutation_rpo_b | pleuromutilins | 0.95 |
| mutation_rpo_b | other | 0.95 |
| protection_fus_b | pen | 0.7 |
| protection_fus_b | bli | 0.7 |
| protection_fus_b | bli_anti_pseudomonal | 0.7 |
| protection_fus_b | bli_sulbactam | 0.7 |
| protection_fus_b | c1_2g | 0.7 |
| protection_fus_b | c3g | 0.7 |
| protection_fus_b | c3g_bli | 0.7 |
| protection_fus_b | c4g | 0.7 |
| protection_fus_b | anti_mrsa_ceph | 0.7 |
| protection_fus_b | siderophore_ceph | 0.7 |
| protection_fus_b | cft_avi | 0.7 |
| protection_fus_b | mer_vab | 0.7 |
| protection_fus_b | azt_avi | 0.7 |
| protection_fus_b | carb_group1 | 0.7 |
| protection_fus_b | carb_group2 | 0.7 |
| protection_fus_b | mono | 0.7 |
| protection_fus_b | fq | 0.7 |
| protection_fus_b | ag_group1 | 0.7 |
| protection_fus_b | ag_group2 | 0.7 |
| protection_fus_b | mls | 0.7 |
| protection_fus_b | lincosamides | 0.7 |
| protection_fus_b | glyc | 0.7 |
| protection_fus_b | lipoglycopeptides | 0.7 |
| protection_fus_b | tet | 0.7 |
| protection_fus_b | glycylcyclines | 0.7 |
| protection_fus_b | poly | 0.7 |
| protection_fus_b | oxa | 0.7 |
| protection_fus_b | chl | 0.7 |
| protection_fus_b | sulf | 0.7 |
| protection_fus_b | lipopeptides | 0.7 |
| protection_fus_b | streptogramins | 0.7 |
| protection_fus_b | nitrofurans | 0.7 |
| protection_fus_b | phosphonic_acids | 0.7 |
| protection_fus_b | nitroimidazoles | 0.7 |
| protection_fus_b | rifamycins | 0.7 |
| protection_fus_b | macrocycles | 0.7 |
| protection_fus_b | steroid_antibacterials | 0.7 |
| protection_fus_b | pleuromutilins | 0.7 |
| protection_fus_b | other | 0.7 |
| protection_tet_m | pen | 0.9 |
| protection_tet_m | bli | 0.9 |
| protection_tet_m | bli_anti_pseudomonal | 0.9 |
| protection_tet_m | bli_sulbactam | 0.9 |
| protection_tet_m | c1_2g | 0.9 |
| protection_tet_m | c3g | 0.9 |
| protection_tet_m | c3g_bli | 0.9 |
| protection_tet_m | c4g | 0.9 |
| protection_tet_m | anti_mrsa_ceph | 0.9 |
| protection_tet_m | siderophore_ceph | 0.9 |
| protection_tet_m | cft_avi | 0.9 |
| protection_tet_m | mer_vab | 0.9 |
| protection_tet_m | azt_avi | 0.9 |
| protection_tet_m | carb_group1 | 0.9 |
| protection_tet_m | carb_group2 | 0.9 |
| protection_tet_m | mono | 0.9 |
| protection_tet_m | fq | 0.9 |
| protection_tet_m | ag_group1 | 0.9 |
| protection_tet_m | ag_group2 | 0.9 |
| protection_tet_m | mls | 0.9 |
| protection_tet_m | lincosamides | 0.9 |
| protection_tet_m | glyc | 0.9 |
| protection_tet_m | lipoglycopeptides | 0.9 |
| protection_tet_m | tet | 0.9 |
| protection_tet_m | glycylcyclines | 0.9 |
| protection_tet_m | poly | 0.9 |
| protection_tet_m | oxa | 0.9 |
| protection_tet_m | chl | 0.9 |
| protection_tet_m | sulf | 0.9 |
| protection_tet_m | lipopeptides | 0.9 |
| protection_tet_m | streptogramins | 0.9 |
| protection_tet_m | nitrofurans | 0.9 |
| protection_tet_m | phosphonic_acids | 0.9 |
| protection_tet_m | nitroimidazoles | 0.9 |
| protection_tet_m | rifamycins | 0.9 |
| protection_tet_m | macrocycles | 0.9 |
| protection_tet_m | steroid_antibacterials | 0.9 |
| protection_tet_m | pleuromutilins | 0.9 |
| protection_tet_m | other | 0.9 |
| enzyme_aac_aph | pen | 0.85 |
| enzyme_aac_aph | bli | 0.85 |
| enzyme_aac_aph | bli_anti_pseudomonal | 0.85 |
| enzyme_aac_aph | bli_sulbactam | 0.85 |
| enzyme_aac_aph | c1_2g | 0.85 |
| enzyme_aac_aph | c3g | 0.85 |
| enzyme_aac_aph | c3g_bli | 0.85 |
| enzyme_aac_aph | c4g | 0.85 |
| enzyme_aac_aph | anti_mrsa_ceph | 0.85 |
| enzyme_aac_aph | siderophore_ceph | 0.85 |
| enzyme_aac_aph | cft_avi | 0.85 |
| enzyme_aac_aph | mer_vab | 0.85 |
| enzyme_aac_aph | azt_avi | 0.85 |
| enzyme_aac_aph | carb_group1 | 0.85 |
| enzyme_aac_aph | carb_group2 | 0.85 |
| enzyme_aac_aph | mono | 0.85 |
| enzyme_aac_aph | fq | 0.85 |
| enzyme_aac_aph | ag_group1 | 0.85 |
| enzyme_aac_aph | ag_group2 | 0.85 |
| enzyme_aac_aph | mls | 0.85 |
| enzyme_aac_aph | lincosamides | 0.85 |
| enzyme_aac_aph | glyc | 0.85 |
| enzyme_aac_aph | lipoglycopeptides | 0.85 |
| enzyme_aac_aph | tet | 0.85 |
| enzyme_aac_aph | glycylcyclines | 0.85 |
| enzyme_aac_aph | poly | 0.85 |
| enzyme_aac_aph | oxa | 0.85 |
| enzyme_aac_aph | chl | 0.85 |
| enzyme_aac_aph | sulf | 0.85 |
| enzyme_aac_aph | lipopeptides | 0.85 |
| enzyme_aac_aph | streptogramins | 0.85 |
| enzyme_aac_aph | nitrofurans | 0.85 |
| enzyme_aac_aph | phosphonic_acids | 0.85 |
| enzyme_aac_aph | nitroimidazoles | 0.85 |
| enzyme_aac_aph | rifamycins | 0.85 |
| enzyme_aac_aph | macrocycles | 0.85 |
| enzyme_aac_aph | steroid_antibacterials | 0.85 |
| enzyme_aac_aph | pleuromutilins | 0.85 |
| enzyme_aac_aph | other | 0.85 |
| enzyme_bla_z | pen | 0.9 |
| enzyme_narrow_spectrum_gram_negative_penicillinase | pen | 0.9 |
| enzyme_mph_a | pen | 0.85 |
| enzyme_mph_a | bli | 0.85 |
| enzyme_mph_a | bli_anti_pseudomonal | 0.85 |
| enzyme_mph_a | bli_sulbactam | 0.85 |
| enzyme_mph_a | c1_2g | 0.85 |
| enzyme_mph_a | c3g | 0.85 |
| enzyme_mph_a | c3g_bli | 0.85 |
| enzyme_mph_a | c4g | 0.85 |
| enzyme_mph_a | anti_mrsa_ceph | 0.85 |
| enzyme_mph_a | siderophore_ceph | 0.85 |
| enzyme_mph_a | cft_avi | 0.85 |
| enzyme_mph_a | mer_vab | 0.85 |
| enzyme_mph_a | azt_avi | 0.85 |
| enzyme_mph_a | carb_group1 | 0.85 |
| enzyme_mph_a | carb_group2 | 0.85 |
| enzyme_mph_a | mono | 0.85 |
| enzyme_mph_a | fq | 0.85 |
| enzyme_mph_a | ag_group1 | 0.85 |
| enzyme_mph_a | ag_group2 | 0.85 |
| enzyme_mph_a | mls | 0.85 |
| enzyme_mph_a | lincosamides | 0.85 |
| enzyme_mph_a | glyc | 0.85 |
| enzyme_mph_a | lipoglycopeptides | 0.85 |
| enzyme_mph_a | tet | 0.85 |
| enzyme_mph_a | glycylcyclines | 0.85 |
| enzyme_mph_a | poly | 0.85 |
| enzyme_mph_a | oxa | 0.85 |
| enzyme_mph_a | chl | 0.85 |
| enzyme_mph_a | sulf | 0.85 |
| enzyme_mph_a | lipopeptides | 0.85 |
| enzyme_mph_a | streptogramins | 0.85 |
| enzyme_mph_a | nitrofurans | 0.85 |
| enzyme_mph_a | phosphonic_acids | 0.85 |
| enzyme_mph_a | nitroimidazoles | 0.85 |
| enzyme_mph_a | rifamycins | 0.85 |
| enzyme_mph_a | macrocycles | 0.85 |
| enzyme_mph_a | steroid_antibacterials | 0.85 |
| enzyme_mph_a | pleuromutilins | 0.85 |
| enzyme_mph_a | other | 0.85 |
| enzyme_oxa_acinetobacter | pen | 0.8 |
| enzyme_oxa_acinetobacter | bli | 0.8 |
| enzyme_oxa_acinetobacter | bli_anti_pseudomonal | 0.8 |
| enzyme_oxa_acinetobacter | bli_sulbactam | 0.8 |
| enzyme_oxa_acinetobacter | c1_2g | 0.8 |
| enzyme_oxa_acinetobacter | c3g | 0.8 |
| enzyme_oxa_acinetobacter | c3g_bli | 0.8 |
| enzyme_oxa_acinetobacter | c4g | 0.8 |
| enzyme_oxa_acinetobacter | anti_mrsa_ceph | 0.8 |
| enzyme_oxa_acinetobacter | siderophore_ceph | 0.8 |
| enzyme_oxa_acinetobacter | cft_avi | 0.8 |
| enzyme_oxa_acinetobacter | mer_vab | 0.8 |
| enzyme_oxa_acinetobacter | azt_avi | 0.8 |
| enzyme_oxa_acinetobacter | carb_group1 | 0.8 |
| enzyme_oxa_acinetobacter | carb_group2 | 0.8 |
| enzyme_oxa_acinetobacter | mono | 0.8 |
| enzyme_oxa_acinetobacter | fq | 0.8 |
| enzyme_oxa_acinetobacter | ag_group1 | 0.8 |
| enzyme_oxa_acinetobacter | ag_group2 | 0.8 |
| enzyme_oxa_acinetobacter | mls | 0.8 |
| enzyme_oxa_acinetobacter | lincosamides | 0.8 |
| enzyme_oxa_acinetobacter | glyc | 0.8 |
| enzyme_oxa_acinetobacter | lipoglycopeptides | 0.8 |
| enzyme_oxa_acinetobacter | tet | 0.8 |
| enzyme_oxa_acinetobacter | glycylcyclines | 0.8 |
| enzyme_oxa_acinetobacter | poly | 0.8 |
| enzyme_oxa_acinetobacter | oxa | 0.8 |
| enzyme_oxa_acinetobacter | chl | 0.8 |
| enzyme_oxa_acinetobacter | sulf | 0.8 |
| enzyme_oxa_acinetobacter | lipopeptides | 0.8 |
| enzyme_oxa_acinetobacter | streptogramins | 0.8 |
| enzyme_oxa_acinetobacter | nitrofurans | 0.8 |
| enzyme_oxa_acinetobacter | phosphonic_acids | 0.8 |
| enzyme_oxa_acinetobacter | nitroimidazoles | 0.8 |
| enzyme_oxa_acinetobacter | rifamycins | 0.8 |
| enzyme_oxa_acinetobacter | macrocycles | 0.8 |
| enzyme_oxa_acinetobacter | steroid_antibacterials | 0.8 |
| enzyme_oxa_acinetobacter | pleuromutilins | 0.8 |
| enzyme_oxa_acinetobacter | other | 0.8 |
| mutation_23s_rrna | pen | 0.8 |
| mutation_23s_rrna | bli | 0.8 |
| mutation_23s_rrna | bli_anti_pseudomonal | 0.8 |
| mutation_23s_rrna | bli_sulbactam | 0.8 |
| mutation_23s_rrna | c1_2g | 0.8 |
| mutation_23s_rrna | c3g | 0.8 |
| mutation_23s_rrna | c3g_bli | 0.8 |
| mutation_23s_rrna | c4g | 0.8 |
| mutation_23s_rrna | anti_mrsa_ceph | 0.8 |
| mutation_23s_rrna | siderophore_ceph | 0.8 |
| mutation_23s_rrna | cft_avi | 0.8 |
| mutation_23s_rrna | mer_vab | 0.8 |
| mutation_23s_rrna | azt_avi | 0.8 |
| mutation_23s_rrna | carb_group1 | 0.8 |
| mutation_23s_rrna | carb_group2 | 0.8 |
| mutation_23s_rrna | mono | 0.8 |
| mutation_23s_rrna | fq | 0.8 |
| mutation_23s_rrna | ag_group1 | 0.8 |
| mutation_23s_rrna | ag_group2 | 0.8 |
| mutation_23s_rrna | mls | 0.8 |
| mutation_23s_rrna | lincosamides | 0.8 |
| mutation_23s_rrna | glyc | 0.8 |
| mutation_23s_rrna | lipoglycopeptides | 0.8 |
| mutation_23s_rrna | tet | 0.8 |
| mutation_23s_rrna | glycylcyclines | 0.8 |
| mutation_23s_rrna | poly | 0.8 |
| mutation_23s_rrna | oxa | 0.8 |
| mutation_23s_rrna | chl | 0.8 |
| mutation_23s_rrna | sulf | 0.8 |
| mutation_23s_rrna | lipopeptides | 0.8 |
| mutation_23s_rrna | streptogramins | 0.8 |
| mutation_23s_rrna | nitrofurans | 0.8 |
| mutation_23s_rrna | phosphonic_acids | 0.8 |
| mutation_23s_rrna | nitroimidazoles | 0.8 |
| mutation_23s_rrna | rifamycins | 0.8 |
| mutation_23s_rrna | macrocycles | 0.8 |
| mutation_23s_rrna | steroid_antibacterials | 0.8 |
| mutation_23s_rrna | pleuromutilins | 0.8 |
| mutation_23s_rrna | other | 0.8 |
| mutation_23s_rrna_oxazolidinone | pen | 0.85 |
| mutation_23s_rrna_oxazolidinone | bli | 0.85 |
| mutation_23s_rrna_oxazolidinone | bli_anti_pseudomonal | 0.85 |
| mutation_23s_rrna_oxazolidinone | bli_sulbactam | 0.85 |
| mutation_23s_rrna_oxazolidinone | c1_2g | 0.85 |
| mutation_23s_rrna_oxazolidinone | c3g | 0.85 |
| mutation_23s_rrna_oxazolidinone | c3g_bli | 0.85 |
| mutation_23s_rrna_oxazolidinone | c4g | 0.85 |
| mutation_23s_rrna_oxazolidinone | anti_mrsa_ceph | 0.85 |
| mutation_23s_rrna_oxazolidinone | siderophore_ceph | 0.85 |
| mutation_23s_rrna_oxazolidinone | cft_avi | 0.85 |
| mutation_23s_rrna_oxazolidinone | mer_vab | 0.85 |
| mutation_23s_rrna_oxazolidinone | azt_avi | 0.85 |
| mutation_23s_rrna_oxazolidinone | carb_group1 | 0.85 |
| mutation_23s_rrna_oxazolidinone | carb_group2 | 0.85 |
| mutation_23s_rrna_oxazolidinone | mono | 0.85 |
| mutation_23s_rrna_oxazolidinone | fq | 0.85 |
| mutation_23s_rrna_oxazolidinone | ag_group1 | 0.85 |
| mutation_23s_rrna_oxazolidinone | ag_group2 | 0.85 |
| mutation_23s_rrna_oxazolidinone | mls | 0.85 |
| mutation_23s_rrna_oxazolidinone | lincosamides | 0.85 |
| mutation_23s_rrna_oxazolidinone | glyc | 0.85 |
| mutation_23s_rrna_oxazolidinone | lipoglycopeptides | 0.85 |
| mutation_23s_rrna_oxazolidinone | tet | 0.85 |
| mutation_23s_rrna_oxazolidinone | glycylcyclines | 0.85 |
| mutation_23s_rrna_oxazolidinone | poly | 0.85 |
| mutation_23s_rrna_oxazolidinone | oxa | 0.85 |
| mutation_23s_rrna_oxazolidinone | chl | 0.85 |
| mutation_23s_rrna_oxazolidinone | sulf | 0.85 |
| mutation_23s_rrna_oxazolidinone | lipopeptides | 0.85 |
| mutation_23s_rrna_oxazolidinone | streptogramins | 0.85 |
| mutation_23s_rrna_oxazolidinone | nitrofurans | 0.85 |
| mutation_23s_rrna_oxazolidinone | phosphonic_acids | 0.85 |
| mutation_23s_rrna_oxazolidinone | nitroimidazoles | 0.85 |
| mutation_23s_rrna_oxazolidinone | rifamycins | 0.85 |
| mutation_23s_rrna_oxazolidinone | macrocycles | 0.85 |
| mutation_23s_rrna_oxazolidinone | steroid_antibacterials | 0.85 |
| mutation_23s_rrna_oxazolidinone | pleuromutilins | 0.85 |
| mutation_23s_rrna_oxazolidinone | other | 0.85 |
| efflux_tet_abc | pen | 0.7 |
| efflux_tet_abc | bli | 0.7 |
| efflux_tet_abc | bli_anti_pseudomonal | 0.7 |
| efflux_tet_abc | bli_sulbactam | 0.7 |
| efflux_tet_abc | c1_2g | 0.7 |
| efflux_tet_abc | c3g | 0.7 |
| efflux_tet_abc | c3g_bli | 0.7 |
| efflux_tet_abc | c4g | 0.7 |
| efflux_tet_abc | anti_mrsa_ceph | 0.7 |
| efflux_tet_abc | siderophore_ceph | 0.7 |
| efflux_tet_abc | cft_avi | 0.7 |
| efflux_tet_abc | mer_vab | 0.7 |
| efflux_tet_abc | azt_avi | 0.7 |
| efflux_tet_abc | carb_group1 | 0.7 |
| efflux_tet_abc | carb_group2 | 0.7 |
| efflux_tet_abc | mono | 0.7 |
| efflux_tet_abc | fq | 0.7 |
| efflux_tet_abc | ag_group1 | 0.7 |
| efflux_tet_abc | ag_group2 | 0.7 |
| efflux_tet_abc | mls | 0.7 |
| efflux_tet_abc | lincosamides | 0.7 |
| efflux_tet_abc | glyc | 0.7 |
| efflux_tet_abc | lipoglycopeptides | 0.7 |
| efflux_tet_abc | tet | 0.7 |
| efflux_tet_abc | glycylcyclines | 0.7 |
| efflux_tet_abc | poly | 0.7 |
| efflux_tet_abc | oxa | 0.7 |
| efflux_tet_abc | chl | 0.7 |
| efflux_tet_abc | sulf | 0.7 |
| efflux_tet_abc | lipopeptides | 0.7 |
| efflux_tet_abc | streptogramins | 0.7 |
| efflux_tet_abc | nitrofurans | 0.7 |
| efflux_tet_abc | phosphonic_acids | 0.7 |
| efflux_tet_abc | nitroimidazoles | 0.7 |
| efflux_tet_abc | rifamycins | 0.7 |
| efflux_tet_abc | macrocycles | 0.7 |
| efflux_tet_abc | steroid_antibacterials | 0.7 |
| efflux_tet_abc | pleuromutilins | 0.7 |
| efflux_tet_abc | other | 0.7 |
| mutation_pbp_mosaic | pen | 0.8 |
| mutation_pbp_mosaic | bli | 0.7 |
| mutation_pbp_mosaic | bli_anti_pseudomonal | 0.7 |
| mutation_pbp_mosaic | bli_sulbactam | 0.7 |
| mutation_pbp_mosaic | c1_2g | 0.6 |
| mutation_pbp_mosaic | c3g | 0.3 |
| mutation_pbp_mosaic | c3g_bli | 0.3 |
| mutation_pbp_mosaic | c4g | 0.15 |
| mutation_pbp_mosaic | anti_mrsa_ceph | 0.15 |
| mutation_pbp_mosaic | siderophore_ceph | 0.15 |
| mutation_pbp_mosaic | cft_avi | 0.1 |
| mutation_pbp_mosaic | azt_avi | 0.5 |
| mutation_pbp_mosaic | mono | 0.5 |
| mutation_pbp_mosaic | lipopeptides | 0.5 |
| mutation_pbp_mosaic | streptogramins | 0.5 |
| mutation_pbp_mosaic | nitrofurans | 0.5 |
| mutation_pbp_mosaic | phosphonic_acids | 0.5 |
| mutation_pbp_mosaic | nitroimidazoles | 0.5 |
| mutation_pbp_mosaic | rifamycins | 0.5 |
| mutation_pbp_mosaic | macrocycles | 0.5 |
| mutation_pbp_mosaic | steroid_antibacterials | 0.5 |
| mutation_pbp_mosaic | pleuromutilins | 0.5 |
| efflux_mtr_cde | pen | 0.3 |
| efflux_mtr_cde | mls | 0.5 |
| efflux_mtr_cde | tet | 0.4 |
| efflux_mtr_cde | chl | 0.4 |
| efflux_mtr_cde | lipopeptides | 0.4 |
| efflux_mtr_cde | streptogramins | 0.4 |
| efflux_mtr_cde | nitrofurans | 0.4 |
| efflux_mtr_cde | phosphonic_acids | 0.4 |
| efflux_mtr_cde | nitroimidazoles | 0.4 |
| efflux_mtr_cde | rifamycins | 0.4 |
| efflux_mtr_cde | macrocycles | 0.4 |
| efflux_mtr_cde | steroid_antibacterials | 0.4 |
| efflux_mtr_cde | pleuromutilins | 0.4 |
| mutation_16s_rrna_tetracycline | tet | 0.9 |
| mutation_siderophore_uptake | siderophore_ceph | 0.6 |

#### Bacteria–Mechanism Emergence Rates

These are the non-zero input coefficients for each bacterium and mechanism. The model converts them to daily event probabilities as described in §7.3.

| Bacteria | Mechanism | Emergence coefficient |
| --- | ---: | ---: |
| acinetobacter_baumannii | enzyme_esbl_ctx_m | 0.0015 |
| acinetobacter_baumannii | enzyme_esbl_tem | 0.0015 |
| acinetobacter_baumannii | enzyme_esbl_shv | 0.0015 |
| acinetobacter_baumannii | enzyme_kpc | 3e-4 |
| acinetobacter_baumannii | enzyme_ndm_vim | 3e-4 |
| acinetobacter_baumannii | enzyme_oxa_48 | 3e-4 |
| acinetobacter_baumannii | enzyme_ampc_cmy | 5e-4 |
| acinetobacter_baumannii | enzyme_ampc_dha | 5e-4 |
| acinetobacter_baumannii | mutation_ampc_derepression | 3e-4 |
| acinetobacter_baumannii | mutation_gyra_primary | 5 |
| acinetobacter_baumannii | mutation_gyra_parc_secondary | 5 |
| acinetobacter_baumannii | protection_qnr | 5 |
| acinetobacter_baumannii | enzyme_16s_rrmt | 0.005 |
| acinetobacter_baumannii | enzyme_cat | 0.006 |
| acinetobacter_baumannii | modification_mcr_1 | 0.03 |
| acinetobacter_baumannii | mutation_polymyxin_regulatory | 0.02 |
| acinetobacter_baumannii | global_efflux_pump | 0.2 |
| acinetobacter_baumannii | mutation_folate_pathway | 30 |
| acinetobacter_baumannii | enzyme_fos | 3e-4 |
| acinetobacter_baumannii | mutation_rpo_b | 30 |
| acinetobacter_baumannii | protection_tet_m | 7e-4 |
| acinetobacter_baumannii | enzyme_aac_aph | 0.005 |
| acinetobacter_baumannii | enzyme_oxa_acinetobacter | 1e-4 |
| acinetobacter_baumannii | efflux_tet_abc | 3e-4 |
| acinetobacter_baumannii | mutation_pbp_mosaic | 2e-4 |
| acinetobacter_baumannii | mutation_siderophore_uptake | 2e-4 |
| citrobacter_spp. | enzyme_esbl_ctx_m | 0.03 |
| citrobacter_spp. | enzyme_esbl_tem | 0.03 |
| citrobacter_spp. | enzyme_esbl_shv | 0.03 |
| citrobacter_spp. | enzyme_kpc | 3e-5 |
| citrobacter_spp. | enzyme_ndm_vim | 3e-5 |
| citrobacter_spp. | enzyme_oxa_48 | 3e-5 |
| citrobacter_spp. | mutation_ampc_derepression | 0.03 |
| citrobacter_spp. | mutation_gyra_primary | 30 |
| citrobacter_spp. | mutation_gyra_parc_secondary | 30 |
| citrobacter_spp. | protection_qnr | 30 |
| citrobacter_spp. | enzyme_16s_rrmt | 0.3 |
| citrobacter_spp. | enzyme_cat | 1 |
| citrobacter_spp. | efflux_acrab_tolc | 30 |
| citrobacter_spp. | modification_mcr_1 | 30 |
| citrobacter_spp. | global_efflux_pump | 30 |
| citrobacter_spp. | mutation_folate_pathway | 0.3 |
| citrobacter_spp. | mutation_nitroreductase | 0.5 |
| citrobacter_spp. | enzyme_fos | 30 |
| citrobacter_spp. | mutation_rpo_b | 0.003 |
| citrobacter_spp. | protection_tet_m | 0.3 |
| citrobacter_spp. | enzyme_aac_aph | 0.3 |
| citrobacter_spp. | efflux_tet_abc | 0.3 |
| citrobacter_spp. | mutation_pbp_mosaic | 0.1 |
| citrobacter_spp. | mutation_siderophore_uptake | 3e-4 |
| enterobacter_spp. | enzyme_esbl_ctx_m | 0.005 |
| enterobacter_spp. | enzyme_esbl_tem | 0.005 |
| enterobacter_spp. | enzyme_esbl_shv | 0.005 |
| enterobacter_spp. | enzyme_kpc | 1e-6 |
| enterobacter_spp. | enzyme_ndm_vim | 1e-6 |
| enterobacter_spp. | enzyme_oxa_48 | 1e-6 |
| enterobacter_spp. | mutation_ampc_derepression | 1e-4 |
| enterobacter_spp. | mutation_gyra_primary | 0.3 |
| enterobacter_spp. | mutation_gyra_parc_secondary | 0.3 |
| enterobacter_spp. | protection_qnr | 0.3 |
| enterobacter_spp. | enzyme_16s_rrmt | 0.03 |
| enterobacter_spp. | enzyme_cat | 0.5 |
| enterobacter_spp. | efflux_acrab_tolc | 0.1 |
| enterobacter_spp. | modification_mcr_1 | 5 |
| enterobacter_spp. | mutation_polymyxin_regulatory | 5 |
| enterobacter_spp. | global_efflux_pump | 0.1 |
| enterobacter_spp. | mutation_folate_pathway | 0.05 |
| enterobacter_spp. | mutation_nitroreductase | 1 |
| enterobacter_spp. | enzyme_fos | 30 |
| enterobacter_spp. | mutation_rpo_b | 3e-4 |
| enterobacter_spp. | protection_tet_m | 0.001 |
| enterobacter_spp. | enzyme_aac_aph | 0.03 |
| enterobacter_spp. | efflux_tet_abc | 0.001 |
| enterobacter_spp. | mutation_pbp_mosaic | 0.005 |
| enterobacter_spp. | mutation_siderophore_uptake | 3e-4 |
| enterococcus_faecalis | target_site_pbp2a_meca | 1e-6 |
| enterococcus_faecalis | target_site_van_a | 2e-4 |
| enterococcus_faecalis | target_site_van_b | 2e-4 |
| enterococcus_faecalis | mutation_gyra_primary | 10 |
| enterococcus_faecalis | mutation_gyra_parc_secondary | 10 |
| enterococcus_faecalis | target_site_erm_b | 30 |
| enterococcus_faecalis | target_site_cfr | 2 |
| enterococcus_faecalis | enzyme_cat | 5 |
| enterococcus_faecalis | global_efflux_pump | 0.5 |
| enterococcus_faecalis | mutation_folate_pathway | 0.01 |
| enterococcus_faecalis | mutation_nitroreductase | 0.3 |
| enterococcus_faecalis | mutation_liafsr_cls | 2 |
| enterococcus_faecalis | mutation_rpo_b | 0.001 |
| enterococcus_faecalis | protection_fus_b | 1e-4 |
| enterococcus_faecalis | protection_tet_m | 0.1 |
| enterococcus_faecalis | enzyme_aac_aph | 5e-5 |
| enterococcus_faecalis | mutation_23s_rrna | 3 |
| enterococcus_faecalis | mutation_23s_rrna_oxazolidinone | 0.01 |
| enterococcus_faecalis | mutation_pbp_mosaic | 3e-5 |
| enterococcus_faecium | target_site_pbp2a_meca | 0.001 |
| enterococcus_faecium | target_site_van_a | 3 |
| enterococcus_faecium | target_site_van_b | 3 |
| enterococcus_faecium | mutation_gyra_primary | 30 |
| enterococcus_faecium | mutation_gyra_parc_secondary | 30 |
| enterococcus_faecium | target_site_erm_b | 30 |
| enterococcus_faecium | target_site_cfr | 10 |
| enterococcus_faecium | enzyme_cat | 30 |
| enterococcus_faecium | global_efflux_pump | 30 |
| enterococcus_faecium | mutation_folate_pathway | 0.02 |
| enterococcus_faecium | mutation_nitroreductase | 3 |
| enterococcus_faecium | enzyme_fos | 30 |
| enterococcus_faecium | mutation_liafsr_cls | 30 |
| enterococcus_faecium | mutation_rpo_b | 0.03 |
| enterococcus_faecium | protection_fus_b | 0.02 |
| enterococcus_faecium | protection_tet_m | 30 |
| enterococcus_faecium | enzyme_aac_aph | 0.02 |
| enterococcus_faecium | mutation_23s_rrna | 30 |
| enterococcus_faecium | mutation_23s_rrna_oxazolidinone | 0.01 |
| enterococcus_faecium | mutation_pbp_mosaic | 3e-4 |
| enterococcus_faecium | efflux_mtr_cde | 3e-4 |
| escherichia_coli | enzyme_esbl_ctx_m | 0.002 |
| escherichia_coli | enzyme_esbl_tem | 0.002 |
| escherichia_coli | enzyme_esbl_shv | 0.002 |
| escherichia_coli | enzyme_kpc | 3e-8 |
| escherichia_coli | enzyme_ndm_vim | 3e-8 |
| escherichia_coli | enzyme_oxa_48 | 3e-8 |
| escherichia_coli | enzyme_ampc_cmy | 1e-6 |
| escherichia_coli | enzyme_ampc_dha | 1e-6 |
| escherichia_coli | mutation_ampc_derepression | 1e-6 |
| escherichia_coli | mutation_gyra_primary | 1 |
| escherichia_coli | mutation_gyra_parc_secondary | 1 |
| escherichia_coli | protection_qnr | 1 |
| escherichia_coli | enzyme_16s_rrmt | 0.0015 |
| escherichia_coli | enzyme_cat | 1e-8 |
| escherichia_coli | efflux_acrab_tolc | 0.3 |
| escherichia_coli | modification_mcr_1 | 1e-4 |
| escherichia_coli | global_efflux_pump | 0.3 |
| escherichia_coli | mutation_folate_pathway | 0.07 |
| escherichia_coli | mutation_nitroreductase | 0.3 |
| escherichia_coli | enzyme_fos | 2 |
| escherichia_coli | mutation_rpo_b | 30 |
| escherichia_coli | protection_tet_m | 0.0025 |
| escherichia_coli | enzyme_aac_aph | 0.0015 |
| escherichia_coli | enzyme_narrow_spectrum_gram_negative_penicillinase | 1e-6 |
| escherichia_coli | mutation_23s_rrna | 0.01 |
| escherichia_coli | efflux_tet_abc | 0.0025 |
| escherichia_coli | mutation_pbp_mosaic | 1e-6 |
| escherichia_coli | mutation_siderophore_uptake | 1e-4 |
| klebsiella_pneumoniae | enzyme_esbl_ctx_m | 4e-5 |
| klebsiella_pneumoniae | enzyme_esbl_tem | 4e-5 |
| klebsiella_pneumoniae | enzyme_esbl_shv | 4e-5 |
| klebsiella_pneumoniae | enzyme_kpc | 1e-9 |
| klebsiella_pneumoniae | enzyme_ndm_vim | 1e-9 |
| klebsiella_pneumoniae | enzyme_oxa_48 | 1e-9 |
| klebsiella_pneumoniae | enzyme_ampc_cmy | 2e-6 |
| klebsiella_pneumoniae | enzyme_ampc_dha | 2e-6 |
| klebsiella_pneumoniae | mutation_gyra_primary | 0.2 |
| klebsiella_pneumoniae | mutation_gyra_parc_secondary | 0.2 |
| klebsiella_pneumoniae | protection_qnr | 0.2 |
| klebsiella_pneumoniae | enzyme_16s_rrmt | 1e-4 |
| klebsiella_pneumoniae | enzyme_cat | 5e-7 |
| klebsiella_pneumoniae | efflux_acrab_tolc | 0.2 |
| klebsiella_pneumoniae | porin_loss_ompk35_36 | 1e-9 |
| klebsiella_pneumoniae | modification_mcr_1 | 1 |
| klebsiella_pneumoniae | mutation_polymyxin_regulatory | 1 |
| klebsiella_pneumoniae | global_efflux_pump | 0.2 |
| klebsiella_pneumoniae | mutation_folate_pathway | 0.5 |
| klebsiella_pneumoniae | mutation_nitroreductase | 1 |
| klebsiella_pneumoniae | enzyme_fos | 30 |
| klebsiella_pneumoniae | mutation_rpo_b | 30 |
| klebsiella_pneumoniae | protection_tet_m | 0.05 |
| klebsiella_pneumoniae | enzyme_aac_aph | 1e-4 |
| klebsiella_pneumoniae | efflux_tet_abc | 0.05 |
| klebsiella_pneumoniae | mutation_siderophore_uptake | 1e-4 |
| morganella_spp. | enzyme_esbl_ctx_m | 0.003 |
| morganella_spp. | enzyme_esbl_tem | 0.003 |
| morganella_spp. | enzyme_esbl_shv | 0.003 |
| morganella_spp. | enzyme_kpc | 1e-4 |
| morganella_spp. | enzyme_ndm_vim | 1e-4 |
| morganella_spp. | enzyme_oxa_48 | 1e-4 |
| morganella_spp. | mutation_ampc_derepression | 1e-4 |
| morganella_spp. | mutation_gyra_primary | 0.5 |
| morganella_spp. | mutation_gyra_parc_secondary | 0.5 |
| morganella_spp. | protection_qnr | 0.5 |
| morganella_spp. | enzyme_16s_rrmt | 0.06 |
| morganella_spp. | enzyme_cat | 2 |
| morganella_spp. | efflux_acrab_tolc | 0.5 |
| morganella_spp. | modification_mcr_1 | 30 |
| morganella_spp. | mutation_polymyxin_regulatory | 30 |
| morganella_spp. | global_efflux_pump | 0.5 |
| morganella_spp. | mutation_folate_pathway | 0.2 |
| morganella_spp. | mutation_nitroreductase | 0.3 |
| morganella_spp. | enzyme_fos | 0.5 |
| morganella_spp. | mutation_rpo_b | 0.1 |
| morganella_spp. | protection_tet_m | 0.01 |
| morganella_spp. | enzyme_aac_aph | 0.06 |
| morganella_spp. | efflux_tet_abc | 0.01 |
| morganella_spp. | mutation_pbp_mosaic | 0.001 |
| morganella_spp. | mutation_siderophore_uptake | 1e-4 |
| proteus_spp. | enzyme_esbl_ctx_m | 3e-4 |
| proteus_spp. | enzyme_esbl_tem | 3e-4 |
| proteus_spp. | enzyme_esbl_shv | 3e-4 |
| proteus_spp. | enzyme_kpc | 3e-6 |
| proteus_spp. | enzyme_ndm_vim | 3e-6 |
| proteus_spp. | enzyme_oxa_48 | 3e-6 |
| proteus_spp. | enzyme_ampc_cmy | 3e-4 |
| proteus_spp. | enzyme_ampc_dha | 3e-4 |
| proteus_spp. | mutation_gyra_primary | 3 |
| proteus_spp. | mutation_gyra_parc_secondary | 3 |
| proteus_spp. | protection_qnr | 3 |
| proteus_spp. | enzyme_16s_rrmt | 1 |
| proteus_spp. | enzyme_cat | 1.5 |
| proteus_spp. | efflux_acrab_tolc | 3 |
| proteus_spp. | modification_mcr_1 | 0.01 |
| proteus_spp. | global_efflux_pump | 3 |
| proteus_spp. | mutation_folate_pathway | 0.15 |
| proteus_spp. | mutation_nitroreductase | 0.1 |
| proteus_spp. | enzyme_fos | 0.15 |
| proteus_spp. | mutation_rpo_b | 0.001 |
| proteus_spp. | protection_tet_m | 0.02 |
| proteus_spp. | enzyme_aac_aph | 1 |
| proteus_spp. | enzyme_narrow_spectrum_gram_negative_penicillinase | 0.01 |
| proteus_spp. | efflux_tet_abc | 0.02 |
| proteus_spp. | mutation_siderophore_uptake | 3e-4 |
| serratia_spp. | enzyme_esbl_ctx_m | 0.008 |
| serratia_spp. | enzyme_esbl_tem | 0.008 |
| serratia_spp. | enzyme_esbl_shv | 0.008 |
| serratia_spp. | enzyme_kpc | 2e-5 |
| serratia_spp. | enzyme_ndm_vim | 2e-5 |
| serratia_spp. | enzyme_oxa_48 | 2e-5 |
| serratia_spp. | mutation_ampc_derepression | 0.008 |
| serratia_spp. | mutation_gyra_primary | 0.6 |
| serratia_spp. | mutation_gyra_parc_secondary | 0.5 |
| serratia_spp. | protection_qnr | 0.6 |
| serratia_spp. | enzyme_16s_rrmt | 0.06 |
| serratia_spp. | enzyme_cat | 1 |
| serratia_spp. | efflux_acrab_tolc | 0.6 |
| serratia_spp. | modification_mcr_1 | 0.04 |
| serratia_spp. | global_efflux_pump | 1 |
| serratia_spp. | mutation_folate_pathway | 0.5 |
| serratia_spp. | mutation_nitroreductase | 0.04 |
| serratia_spp. | enzyme_fos | 30 |
| serratia_spp. | mutation_rpo_b | 0.004 |
| serratia_spp. | protection_tet_m | 0.2 |
| serratia_spp. | enzyme_aac_aph | 0.06 |
| serratia_spp. | efflux_tet_abc | 0.2 |
| serratia_spp. | mutation_pbp_mosaic | 0.02 |
| serratia_spp. | mutation_siderophore_uptake | 0.001 |
| p_stuartii | enzyme_esbl_ctx_m | 0.02 |
| p_stuartii | enzyme_esbl_tem | 0.02 |
| p_stuartii | enzyme_esbl_shv | 0.02 |
| p_stuartii | enzyme_kpc | 8e-5 |
| p_stuartii | enzyme_ndm_vim | 8e-5 |
| p_stuartii | enzyme_oxa_48 | 8e-5 |
| p_stuartii | mutation_ampc_derepression | 0.02 |
| p_stuartii | mutation_gyra_primary | 0.05 |
| p_stuartii | mutation_gyra_parc_secondary | 0.05 |
| p_stuartii | protection_qnr | 0.05 |
| p_stuartii | enzyme_16s_rrmt | 0.1 |
| p_stuartii | enzyme_cat | 8e-5 |
| p_stuartii | efflux_acrab_tolc | 0.001 |
| p_stuartii | modification_mcr_1 | 5e-6 |
| p_stuartii | mutation_polymyxin_regulatory | 0.001 |
| p_stuartii | global_efflux_pump | 0.001 |
| p_stuartii | mutation_folate_pathway | 30 |
| p_stuartii | mutation_nitroreductase | 0.003 |
| p_stuartii | enzyme_fos | 0.1 |
| p_stuartii | mutation_rpo_b | 30 |
| p_stuartii | protection_tet_m | 1e-6 |
| p_stuartii | enzyme_aac_aph | 0.1 |
| p_stuartii | efflux_tet_abc | 5e-6 |
| p_stuartii | mutation_siderophore_uptake | 3e-4 |
| pseudomonas_aeruginosa | enzyme_esbl_ctx_m | 6e-4 |
| pseudomonas_aeruginosa | enzyme_esbl_tem | 6e-4 |
| pseudomonas_aeruginosa | enzyme_esbl_shv | 6e-4 |
| pseudomonas_aeruginosa | enzyme_kpc | 0.001 |
| pseudomonas_aeruginosa | enzyme_ndm_vim | 0.001 |
| pseudomonas_aeruginosa | enzyme_oxa_48 | 0.001 |
| pseudomonas_aeruginosa | enzyme_ampc_cmy | 0.001 |
| pseudomonas_aeruginosa | enzyme_ampc_dha | 0.001 |
| pseudomonas_aeruginosa | mutation_ampc_derepression | 0.001 |
| pseudomonas_aeruginosa | mutation_gyra_primary | 0.3 |
| pseudomonas_aeruginosa | mutation_gyra_parc_secondary | 0.3 |
| pseudomonas_aeruginosa | protection_qnr | 0.3 |
| pseudomonas_aeruginosa | enzyme_16s_rrmt | 3e-7 |
| pseudomonas_aeruginosa | enzyme_cat | 3e-4 |
| pseudomonas_aeruginosa | efflux_mexxy_oprm | 0.3 |
| pseudomonas_aeruginosa | porin_loss_oprd | 0.001 |
| pseudomonas_aeruginosa | modification_mcr_1 | 1e-4 |
| pseudomonas_aeruginosa | mutation_polymyxin_regulatory | 1e-4 |
| pseudomonas_aeruginosa | global_efflux_pump | 0.2 |
| pseudomonas_aeruginosa | mutation_folate_pathway | 0.03 |
| pseudomonas_aeruginosa | mutation_nitroreductase | 2e-4 |
| pseudomonas_aeruginosa | enzyme_fos | 0.02 |
| pseudomonas_aeruginosa | mutation_rpo_b | 0.003 |
| pseudomonas_aeruginosa | protection_tet_m | 0.005 |
| pseudomonas_aeruginosa | enzyme_aac_aph | 3e-7 |
| pseudomonas_aeruginosa | efflux_tet_abc | 1e-4 |
| pseudomonas_aeruginosa | mutation_pbp_mosaic | 6e-4 |
| pseudomonas_aeruginosa | mutation_siderophore_uptake | 5e-4 |
| stenotrophomonas_maltophilia | enzyme_esbl_ctx_m | 1 |
| stenotrophomonas_maltophilia | enzyme_esbl_tem | 1 |
| stenotrophomonas_maltophilia | enzyme_esbl_shv | 1 |
| stenotrophomonas_maltophilia | enzyme_kpc | 3 |
| stenotrophomonas_maltophilia | enzyme_ndm_vim | 3 |
| stenotrophomonas_maltophilia | enzyme_oxa_48 | 3 |
| stenotrophomonas_maltophilia | enzyme_ampc_cmy | 3 |
| stenotrophomonas_maltophilia | enzyme_ampc_dha | 3 |
| stenotrophomonas_maltophilia | mutation_gyra_primary | 0.1 |
| stenotrophomonas_maltophilia | mutation_gyra_parc_secondary | 0.1 |
| stenotrophomonas_maltophilia | protection_qnr | 0.1 |
| stenotrophomonas_maltophilia | enzyme_16s_rrmt | 0.05 |
| stenotrophomonas_maltophilia | enzyme_cat | 0.3 |
| stenotrophomonas_maltophilia | modification_mcr_1 | 0.05 |
| stenotrophomonas_maltophilia | global_efflux_pump | 0.01 |
| stenotrophomonas_maltophilia | mutation_folate_pathway | 5e-5 |
| stenotrophomonas_maltophilia | mutation_nitroreductase | 0.05 |
| stenotrophomonas_maltophilia | enzyme_fos | 30 |
| stenotrophomonas_maltophilia | mutation_rpo_b | 1e-4 |
| stenotrophomonas_maltophilia | protection_tet_m | 0.01 |
| stenotrophomonas_maltophilia | enzyme_aac_aph | 0.05 |
| stenotrophomonas_maltophilia | efflux_tet_abc | 0.02 |
| stenotrophomonas_maltophilia | mutation_siderophore_uptake | 5e-4 |
| staphylococcus_aureus | target_site_pbp2a_meca | 5e-5 |
| staphylococcus_aureus | target_site_van_a | 3e-9 |
| staphylococcus_aureus | target_site_van_b | 3e-9 |
| staphylococcus_aureus | mutation_gyra_primary | 30 |
| staphylococcus_aureus | mutation_gyra_parc_secondary | 30 |
| staphylococcus_aureus | target_site_erm_b | 30 |
| staphylococcus_aureus | target_site_cfr | 1 |
| staphylococcus_aureus | enzyme_cat | 0.045 |
| staphylococcus_aureus | global_efflux_pump | 5 |
| staphylococcus_aureus | mutation_folate_pathway | 30 |
| staphylococcus_aureus | mutation_nitroreductase | 0.003 |
| staphylococcus_aureus | enzyme_fos | 0.003 |
| staphylococcus_aureus | mutation_mpr_f | 0.001 |
| staphylococcus_aureus | mutation_rpo_b | 30 |
| staphylococcus_aureus | protection_fus_b | 30 |
| staphylococcus_aureus | protection_tet_m | 3 |
| staphylococcus_aureus | enzyme_aac_aph | 0.3 |
| staphylococcus_aureus | enzyme_bla_z | 1.5e-4 |
| staphylococcus_aureus | mutation_23s_rrna | 30 |
| staphylococcus_aureus | mutation_23s_rrna_oxazolidinone | 3e-4 |
| staphylococcus_epidermidis | target_site_pbp2a_meca | 3e-4 |
| staphylococcus_epidermidis | target_site_van_a | 5e-9 |
| staphylococcus_epidermidis | target_site_van_b | 5e-9 |
| staphylococcus_epidermidis | mutation_gyra_primary | 0.1 |
| staphylococcus_epidermidis | mutation_gyra_parc_secondary | 0.1 |
| staphylococcus_epidermidis | target_site_erm_b | 0.001 |
| staphylococcus_epidermidis | target_site_cfr | 3e-7 |
| staphylococcus_epidermidis | enzyme_cat | 2e-4 |
| staphylococcus_epidermidis | global_efflux_pump | 0.001 |
| staphylococcus_epidermidis | mutation_folate_pathway | 0.3 |
| staphylococcus_epidermidis | mutation_mpr_f | 1e-7 |
| staphylococcus_epidermidis | mutation_rpo_b | 0.01 |
| staphylococcus_epidermidis | protection_fus_b | 10 |
| staphylococcus_epidermidis | protection_tet_m | 6e-6 |
| staphylococcus_epidermidis | enzyme_aac_aph | 0.01 |
| staphylococcus_epidermidis | enzyme_bla_z | 0.002 |
| staphylococcus_epidermidis | mutation_23s_rrna | 1e-8 |
| staphylococcus_epidermidis | mutation_23s_rrna_oxazolidinone | 5e-5 |
| streptococcus_pneumoniae | mutation_gyra_primary | 5 |
| streptococcus_pneumoniae | mutation_gyra_parc_secondary | 5 |
| streptococcus_pneumoniae | target_site_erm_b | 30 |
| streptococcus_pneumoniae | enzyme_cat | 3 |
| streptococcus_pneumoniae | global_efflux_pump | 0.5 |
| streptococcus_pneumoniae | mutation_folate_pathway | 0.001 |
| streptococcus_pneumoniae | mutation_rpo_b | 30 |
| streptococcus_pneumoniae | protection_tet_m | 0.01 |
| streptococcus_pneumoniae | mutation_23s_rrna | 30 |
| streptococcus_pneumoniae | mutation_pbp_mosaic | 1e-8 |
| salmonella_enterica_serovar_typhi | enzyme_esbl_ctx_m | 5e-6 |
| salmonella_enterica_serovar_typhi | enzyme_esbl_tem | 5e-6 |
| salmonella_enterica_serovar_typhi | enzyme_esbl_shv | 5e-6 |
| salmonella_enterica_serovar_typhi | enzyme_kpc | 1e-6 |
| salmonella_enterica_serovar_typhi | enzyme_ndm_vim | 1e-6 |
| salmonella_enterica_serovar_typhi | enzyme_oxa_48 | 1e-6 |
| salmonella_enterica_serovar_typhi | enzyme_ampc_cmy | 5e-6 |
| salmonella_enterica_serovar_typhi | enzyme_ampc_dha | 5e-6 |
| salmonella_enterica_serovar_typhi | mutation_gyra_primary | 5 |
| salmonella_enterica_serovar_typhi | mutation_gyra_parc_secondary | 5 |
| salmonella_enterica_serovar_typhi | protection_qnr | 5 |
| salmonella_enterica_serovar_typhi | enzyme_16s_rrmt | 0.02 |
| salmonella_enterica_serovar_typhi | enzyme_cat | 1 |
| salmonella_enterica_serovar_typhi | efflux_acrab_tolc | 5 |
| salmonella_enterica_serovar_typhi | modification_mcr_1 | 30 |
| salmonella_enterica_serovar_typhi | mutation_polymyxin_regulatory | 30 |
| salmonella_enterica_serovar_typhi | global_efflux_pump | 5 |
| salmonella_enterica_serovar_typhi | mutation_folate_pathway | 0.005 |
| salmonella_enterica_serovar_typhi | mutation_nitroreductase | 2e-5 |
| salmonella_enterica_serovar_typhi | enzyme_fos | 5e-5 |
| salmonella_enterica_serovar_typhi | mutation_rpo_b | 30 |
| salmonella_enterica_serovar_typhi | protection_tet_m | 0.2 |
| salmonella_enterica_serovar_typhi | enzyme_aac_aph | 0.02 |
| salmonella_enterica_serovar_typhi | efflux_tet_abc | 0.2 |
| salmonella_enterica_serovar_typhi | mutation_siderophore_uptake | 2e-4 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_esbl_ctx_m | 0.0035 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_esbl_tem | 0.0035 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_esbl_shv | 0.0035 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_kpc | 3e-4 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_ndm_vim | 3e-4 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_oxa_48 | 3e-4 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_ampc_cmy | 0.002 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_ampc_dha | 0.002 |
| salmonella_enterica_serovar_paratyphi_a | mutation_gyra_primary | 20 |
| salmonella_enterica_serovar_paratyphi_a | mutation_gyra_parc_secondary | 10 |
| salmonella_enterica_serovar_paratyphi_a | protection_qnr | 10 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_16s_rrmt | 0.2 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_cat | 30 |
| salmonella_enterica_serovar_paratyphi_a | efflux_acrab_tolc | 10 |
| salmonella_enterica_serovar_paratyphi_a | modification_mcr_1 | 30 |
| salmonella_enterica_serovar_paratyphi_a | mutation_polymyxin_regulatory | 30 |
| salmonella_enterica_serovar_paratyphi_a | global_efflux_pump | 10 |
| salmonella_enterica_serovar_paratyphi_a | mutation_folate_pathway | 0.05 |
| salmonella_enterica_serovar_paratyphi_a | mutation_nitroreductase | 3e-5 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_fos | 1e-4 |
| salmonella_enterica_serovar_paratyphi_a | mutation_rpo_b | 30 |
| salmonella_enterica_serovar_paratyphi_a | protection_tet_m | 3 |
| salmonella_enterica_serovar_paratyphi_a | enzyme_aac_aph | 0.2 |
| salmonella_enterica_serovar_paratyphi_a | efflux_tet_abc | 3 |
| salmonella_enterica_serovar_paratyphi_a | mutation_pbp_mosaic | 6e-5 |
| salmonella_enterica_serovar_paratyphi_a | mutation_siderophore_uptake | 1e-4 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_esbl_ctx_m | 0.035 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_esbl_tem | 0.035 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_esbl_shv | 0.035 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_kpc | 1e-5 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_ndm_vim | 1e-5 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_oxa_48 | 1e-5 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_ampc_cmy | 0.002 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_ampc_dha | 0.002 |
| invasive_non-typhoidal_salmonella_spp. | mutation_gyra_primary | 30 |
| invasive_non-typhoidal_salmonella_spp. | mutation_gyra_parc_secondary | 30 |
| invasive_non-typhoidal_salmonella_spp. | protection_qnr | 30 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_16s_rrmt | 5e-4 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_cat | 30 |
| invasive_non-typhoidal_salmonella_spp. | efflux_acrab_tolc | 0.2 |
| invasive_non-typhoidal_salmonella_spp. | modification_mcr_1 | 30 |
| invasive_non-typhoidal_salmonella_spp. | mutation_polymyxin_regulatory | 30 |
| invasive_non-typhoidal_salmonella_spp. | global_efflux_pump | 0.2 |
| invasive_non-typhoidal_salmonella_spp. | mutation_folate_pathway | 1e-9 |
| invasive_non-typhoidal_salmonella_spp. | mutation_nitroreductase | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_fos | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | mutation_rpo_b | 30 |
| invasive_non-typhoidal_salmonella_spp. | protection_tet_m | 0.003 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_aac_aph | 3e-4 |
| invasive_non-typhoidal_salmonella_spp. | enzyme_narrow_spectrum_gram_negative_penicillinase | 0.01 |
| invasive_non-typhoidal_salmonella_spp. | efflux_tet_abc | 0.005 |
| invasive_non-typhoidal_salmonella_spp. | mutation_siderophore_uptake | 3e-4 |
| shigella_spp. | enzyme_esbl_ctx_m | 1e-4 |
| shigella_spp. | enzyme_esbl_tem | 1e-4 |
| shigella_spp. | enzyme_esbl_shv | 1e-4 |
| shigella_spp. | enzyme_kpc | 3e-5 |
| shigella_spp. | enzyme_ndm_vim | 3e-5 |
| shigella_spp. | enzyme_oxa_48 | 3e-5 |
| shigella_spp. | enzyme_ampc_cmy | 1e-4 |
| shigella_spp. | enzyme_ampc_dha | 1e-4 |
| shigella_spp. | mutation_gyra_primary | 30 |
| shigella_spp. | mutation_gyra_parc_secondary | 30 |
| shigella_spp. | protection_qnr | 30 |
| shigella_spp. | enzyme_16s_rrmt | 30 |
| shigella_spp. | target_site_erm_b | 30 |
| shigella_spp. | enzyme_cat | 30 |
| shigella_spp. | efflux_acrab_tolc | 30 |
| shigella_spp. | modification_mcr_1 | 30 |
| shigella_spp. | mutation_polymyxin_regulatory | 30 |
| shigella_spp. | global_efflux_pump | 30 |
| shigella_spp. | mutation_folate_pathway | 0.1 |
| shigella_spp. | mutation_nitroreductase | 0.3 |
| shigella_spp. | mutation_rpo_b | 30 |
| shigella_spp. | protection_tet_m | 1 |
| shigella_spp. | enzyme_aac_aph | 30 |
| shigella_spp. | enzyme_narrow_spectrum_gram_negative_penicillinase | 0.15 |
| shigella_spp. | enzyme_mph_a | 3 |
| shigella_spp. | mutation_23s_rrna | 30 |
| shigella_spp. | efflux_tet_abc | 1 |
| shigella_spp. | mutation_siderophore_uptake | 1e-4 |
| neisseria_gonorrhoeae | mutation_gyra_primary | 3 |
| neisseria_gonorrhoeae | mutation_gyra_parc_secondary | 3 |
| neisseria_gonorrhoeae | protection_qnr | 3 |
| neisseria_gonorrhoeae | enzyme_16s_rrmt | 0.003 |
| neisseria_gonorrhoeae | target_site_erm_b | 0.004 |
| neisseria_gonorrhoeae | target_site_cfr | 1e-4 |
| neisseria_gonorrhoeae | enzyme_cat | 1e-7 |
| neisseria_gonorrhoeae | efflux_acrab_tolc | 0.3 |
| neisseria_gonorrhoeae | modification_mcr_1 | 0.005 |
| neisseria_gonorrhoeae | global_efflux_pump | 0.3 |
| neisseria_gonorrhoeae | mutation_folate_pathway | 1e-6 |
| neisseria_gonorrhoeae | mutation_nitroreductase | 0.03 |
| neisseria_gonorrhoeae | enzyme_fos | 3e-4 |
| neisseria_gonorrhoeae | mutation_rpo_b | 30 |
| neisseria_gonorrhoeae | protection_tet_m | 1e-6 |
| neisseria_gonorrhoeae | enzyme_aac_aph | 0.003 |
| neisseria_gonorrhoeae | enzyme_narrow_spectrum_gram_negative_penicillinase | 2e-4 |
| neisseria_gonorrhoeae | mutation_23s_rrna | 0.004 |
| neisseria_gonorrhoeae | efflux_tet_abc | 3e-6 |
| neisseria_gonorrhoeae | mutation_pbp_mosaic | 0.0015 |
| neisseria_gonorrhoeae | efflux_mtr_cde | 1.5e-4 |
| streptococcus_pyogenes | mutation_gyra_primary | 1 |
| streptococcus_pyogenes | mutation_gyra_parc_secondary | 1 |
| streptococcus_pyogenes | target_site_erm_b | 3 |
| streptococcus_pyogenes | target_site_cfr | 30 |
| streptococcus_pyogenes | enzyme_cat | 0.05 |
| streptococcus_pyogenes | global_efflux_pump | 2 |
| streptococcus_pyogenes | mutation_folate_pathway | 0.1 |
| streptococcus_pyogenes | mutation_mpr_f | 0.1 |
| streptococcus_pyogenes | mutation_rpo_b | 0.3 |
| streptococcus_pyogenes | protection_fus_b | 1 |
| streptococcus_pyogenes | protection_tet_m | 1 |
| streptococcus_pyogenes | mutation_23s_rrna | 10 |
| streptococcus_agalactiae | target_site_pbp2a_meca | 3e-4 |
| streptococcus_agalactiae | target_site_van_a | 0.03 |
| streptococcus_agalactiae | target_site_van_b | 0.03 |
| streptococcus_agalactiae | mutation_gyra_primary | 0.3 |
| streptococcus_agalactiae | mutation_gyra_parc_secondary | 0.3 |
| streptococcus_agalactiae | target_site_erm_b | 30 |
| streptococcus_agalactiae | target_site_cfr | 30 |
| streptococcus_agalactiae | enzyme_cat | 1 |
| streptococcus_agalactiae | global_efflux_pump | 3 |
| streptococcus_agalactiae | mutation_folate_pathway | 30 |
| streptococcus_agalactiae | mutation_mpr_f | 1 |
| streptococcus_agalactiae | mutation_rpo_b | 0.1 |
| streptococcus_agalactiae | protection_fus_b | 1 |
| streptococcus_agalactiae | protection_tet_m | 30 |
| streptococcus_agalactiae | mutation_23s_rrna | 30 |
| streptococcus_agalactiae | mutation_pbp_mosaic | 1e-4 |
| haemophilus_influenzae | enzyme_esbl_ctx_m | 2e-4 |
| haemophilus_influenzae | enzyme_esbl_shv | 2e-4 |
| haemophilus_influenzae | enzyme_kpc | 3e-6 |
| haemophilus_influenzae | enzyme_ndm_vim | 3e-6 |
| haemophilus_influenzae | enzyme_oxa_48 | 3e-6 |
| haemophilus_influenzae | enzyme_ampc_cmy | 2e-4 |
| haemophilus_influenzae | enzyme_ampc_dha | 2e-4 |
| haemophilus_influenzae | mutation_gyra_primary | 2 |
| haemophilus_influenzae | mutation_gyra_parc_secondary | 2 |
| haemophilus_influenzae | protection_qnr | 2 |
| haemophilus_influenzae | enzyme_16s_rrmt | 30 |
| haemophilus_influenzae | target_site_erm_b | 30 |
| haemophilus_influenzae | target_site_cfr | 0.3 |
| haemophilus_influenzae | enzyme_cat | 30 |
| haemophilus_influenzae | efflux_acrab_tolc | 1 |
| haemophilus_influenzae | modification_mcr_1 | 2e-4 |
| haemophilus_influenzae | global_efflux_pump | 1 |
| haemophilus_influenzae | mutation_folate_pathway | 30 |
| haemophilus_influenzae | mutation_nitroreductase | 0.002 |
| haemophilus_influenzae | mutation_rpo_b | 30 |
| haemophilus_influenzae | protection_tet_m | 30 |
| haemophilus_influenzae | enzyme_aac_aph | 30 |
| haemophilus_influenzae | enzyme_narrow_spectrum_gram_negative_penicillinase | 0.01 |
| haemophilus_influenzae | mutation_23s_rrna | 30 |
| haemophilus_influenzae | mutation_pbp_mosaic | 0.002 |
| haemophilus_influenzae | efflux_mtr_cde | 5e-5 |
| chlamydia_trachomatis | mutation_gyra_primary | 0.02 |
| chlamydia_trachomatis | mutation_gyra_parc_secondary | 0.02 |
| chlamydia_trachomatis | target_site_erm_b | 0.02 |
| chlamydia_trachomatis | target_site_cfr | 2 |
| chlamydia_trachomatis | enzyme_cat | 0.002 |
| chlamydia_trachomatis | global_efflux_pump | 0.02 |
| chlamydia_trachomatis | mutation_folate_pathway | 0.02 |
| chlamydia_trachomatis | mutation_nitroreductase | 0.02 |
| chlamydia_trachomatis | mutation_rpo_b | 0.02 |
| chlamydia_trachomatis | protection_tet_m | 0.02 |
| chlamydia_trachomatis | mutation_23s_rrna | 0.02 |
| mycoplasma_genitalium | mutation_gyra_primary | 0.1 |
| mycoplasma_genitalium | mutation_gyra_parc_secondary | 0.1 |
| mycoplasma_genitalium | target_site_erm_b | 3 |
| mycoplasma_genitalium | global_efflux_pump | 0.1 |
| mycoplasma_genitalium | mutation_nitroreductase | 0.05 |
| mycoplasma_genitalium | protection_tet_m | 0.02 |
| mycoplasma_genitalium | mutation_23s_rrna | 10 |
| vibrio_cholerae | enzyme_esbl_ctx_m | 3e-4 |
| vibrio_cholerae | enzyme_esbl_tem | 3e-4 |
| vibrio_cholerae | enzyme_esbl_shv | 3e-4 |
| vibrio_cholerae | enzyme_kpc | 3e-4 |
| vibrio_cholerae | enzyme_ndm_vim | 3e-4 |
| vibrio_cholerae | enzyme_oxa_48 | 3e-4 |
| vibrio_cholerae | enzyme_ampc_cmy | 3e-4 |
| vibrio_cholerae | enzyme_ampc_dha | 3e-4 |
| vibrio_cholerae | mutation_ampc_derepression | 3e-4 |
| vibrio_cholerae | mutation_gyra_primary | 10 |
| vibrio_cholerae | mutation_gyra_parc_secondary | 10 |
| vibrio_cholerae | protection_qnr | 10 |
| vibrio_cholerae | enzyme_16s_rrmt | 0.3 |
| vibrio_cholerae | enzyme_cat | 0.15 |
| vibrio_cholerae | efflux_acrab_tolc | 10 |
| vibrio_cholerae | efflux_mexxy_oprm | 10 |
| vibrio_cholerae | modification_mcr_1 | 1 |
| vibrio_cholerae | mutation_polymyxin_regulatory | 1 |
| vibrio_cholerae | global_efflux_pump | 10 |
| vibrio_cholerae | mutation_folate_pathway | 1 |
| vibrio_cholerae | mutation_nitroreductase | 0.1 |
| vibrio_cholerae | enzyme_fos | 0.1 |
| vibrio_cholerae | mutation_rpo_b | 0.1 |
| vibrio_cholerae | protection_tet_m | 0.1 |
| vibrio_cholerae | enzyme_aac_aph | 1 |
| vibrio_cholerae | mutation_23s_rrna | 30 |
| vibrio_cholerae | efflux_tet_abc | 0.1 |
| vibrio_cholerae | efflux_mtr_cde | 3e-5 |
| neisseria_meningitidis | mutation_gyra_primary | 0.003 |
| neisseria_meningitidis | mutation_gyra_parc_secondary | 0.003 |
| neisseria_meningitidis | protection_qnr | 0.003 |
| neisseria_meningitidis | enzyme_16s_rrmt | 1e-4 |
| neisseria_meningitidis | target_site_erm_b | 3e-4 |
| neisseria_meningitidis | target_site_cfr | 1e-4 |
| neisseria_meningitidis | enzyme_cat | 0.001 |
| neisseria_meningitidis | efflux_acrab_tolc | 3e-6 |
| neisseria_meningitidis | modification_mcr_1 | 3e-5 |
| neisseria_meningitidis | global_efflux_pump | 3e-6 |
| neisseria_meningitidis | mutation_folate_pathway | 0.01 |
| neisseria_meningitidis | mutation_nitroreductase | 3e-5 |
| neisseria_meningitidis | mutation_rpo_b | 0.5 |
| neisseria_meningitidis | protection_tet_m | 3e-5 |
| neisseria_meningitidis | mutation_23s_rrna | 3e-4 |
| neisseria_meningitidis | efflux_tet_abc | 3e-5 |
| neisseria_meningitidis | mutation_pbp_mosaic | 1e-4 |
| listeria_monocytogenes | target_site_van_a | 3 |
| listeria_monocytogenes | target_site_van_b | 3 |
| listeria_monocytogenes | mutation_gyra_primary | 1.5 |
| listeria_monocytogenes | mutation_gyra_parc_secondary | 1.5 |
| listeria_monocytogenes | target_site_erm_b | 3 |
| listeria_monocytogenes | target_site_cfr | 3 |
| listeria_monocytogenes | enzyme_cat | 0.1 |
| listeria_monocytogenes | global_efflux_pump | 1.5 |
| listeria_monocytogenes | mutation_folate_pathway | 1.5 |
| listeria_monocytogenes | mutation_mpr_f | 2 |
| listeria_monocytogenes | mutation_rpo_b | 0.05 |
| listeria_monocytogenes | protection_fus_b | 2 |
| listeria_monocytogenes | protection_tet_m | 0.2 |
| listeria_monocytogenes | mutation_23s_rrna | 0.1 |
| clostridioides_difficile | mutation_gyra_primary | 0.1 |
| clostridioides_difficile | mutation_gyra_parc_secondary | 0.1 |
| clostridioides_difficile | enzyme_16s_rrmt | 0.05 |
| clostridioides_difficile | target_site_erm_b | 0.002 |
| clostridioides_difficile | target_site_cfr | 0.02 |
| clostridioides_difficile | enzyme_cat | 0.05 |
| clostridioides_difficile | global_efflux_pump | 2e-5 |
| clostridioides_difficile | mutation_folate_pathway | 0.5 |
| clostridioides_difficile | mutation_nitroreductase | 0.001 |
| clostridioides_difficile | mutation_rpo_b | 1 |
| clostridioides_difficile | protection_tet_m | 6e-6 |
| clostridioides_difficile | mutation_23s_rrna | 0.003 |
| bacteroides_fragilis | enzyme_esbl_ctx_m | 30 |
| bacteroides_fragilis | enzyme_esbl_tem | 30 |
| bacteroides_fragilis | enzyme_esbl_shv | 30 |
| bacteroides_fragilis | enzyme_kpc | 3e-5 |
| bacteroides_fragilis | enzyme_ndm_vim | 3e-5 |
| bacteroides_fragilis | enzyme_oxa_48 | 3e-5 |
| bacteroides_fragilis | enzyme_ampc_cmy | 0.1 |
| bacteroides_fragilis | enzyme_ampc_dha | 0.1 |
| bacteroides_fragilis | mutation_gyra_primary | 2 |
| bacteroides_fragilis | mutation_gyra_parc_secondary | 5 |
| bacteroides_fragilis | protection_qnr | 3 |
| bacteroides_fragilis | enzyme_16s_rrmt | 0.3 |
| bacteroides_fragilis | target_site_erm_b | 30 |
| bacteroides_fragilis | target_site_cfr | 10 |
| bacteroides_fragilis | enzyme_cat | 1e-9 |
| bacteroides_fragilis | efflux_acrab_tolc | 0.1 |
| bacteroides_fragilis | modification_mcr_1 | 2e-4 |
| bacteroides_fragilis | global_efflux_pump | 0.1 |
| bacteroides_fragilis | mutation_folate_pathway | 30 |
| bacteroides_fragilis | mutation_nitroreductase | 5e-4 |
| bacteroides_fragilis | mutation_rpo_b | 3e-4 |
| bacteroides_fragilis | protection_tet_m | 1e-4 |
| bacteroides_fragilis | mutation_pbp_mosaic | 0.1 |
| campylobacter_jejuni | mutation_gyra_primary | 30 |
| campylobacter_jejuni | mutation_gyra_parc_secondary | 30 |
| campylobacter_jejuni | target_site_erm_b | 0.003 |
| campylobacter_jejuni | target_site_cfr | 0.003 |
| campylobacter_jejuni | enzyme_cat | 1e-6 |
| campylobacter_jejuni | global_efflux_pump | 3 |
| campylobacter_jejuni | mutation_folate_pathway | 0.3 |
| campylobacter_jejuni | mutation_rpo_b | 0.3 |
| campylobacter_jejuni | protection_tet_m | 0.8 |
| campylobacter_jejuni | mutation_23s_rrna | 0.003 |
| campylobacter_jejuni | efflux_tet_abc | 0.5 |
| enterobacter_cloacae | enzyme_esbl_ctx_m | 3e-5 |
| enterobacter_cloacae | enzyme_esbl_tem | 3e-5 |
| enterobacter_cloacae | enzyme_esbl_shv | 3e-5 |
| enterobacter_cloacae | enzyme_kpc | 1e-10 |
| enterobacter_cloacae | enzyme_ndm_vim | 1e-10 |
| enterobacter_cloacae | enzyme_oxa_48 | 1e-10 |
| enterobacter_cloacae | mutation_ampc_derepression | 3e-6 |
| enterobacter_cloacae | mutation_gyra_primary | 0.02 |
| enterobacter_cloacae | mutation_gyra_parc_secondary | 0.01 |
| enterobacter_cloacae | protection_qnr | 0.02 |
| enterobacter_cloacae | enzyme_16s_rrmt | 3e-4 |
| enterobacter_cloacae | enzyme_cat | 0.05 |
| enterobacter_cloacae | efflux_acrab_tolc | 0.003 |
| enterobacter_cloacae | modification_mcr_1 | 0.4 |
| enterobacter_cloacae | mutation_polymyxin_regulatory | 0.2 |
| enterobacter_cloacae | global_efflux_pump | 0.005 |
| enterobacter_cloacae | mutation_folate_pathway | 5e-5 |
| enterobacter_cloacae | mutation_nitroreductase | 0.5 |
| enterobacter_cloacae | enzyme_fos | 30 |
| enterobacter_cloacae | mutation_rpo_b | 3e-4 |
| enterobacter_cloacae | protection_tet_m | 3e-4 |
| enterobacter_cloacae | enzyme_aac_aph | 5e-4 |
| enterobacter_cloacae | enzyme_narrow_spectrum_gram_negative_penicillinase | 3e-6 |
| enterobacter_cloacae | enzyme_mph_a | 3e-7 |
| enterobacter_cloacae | efflux_tet_abc | 0.002 |
| enterobacter_cloacae | mutation_pbp_mosaic | 3e-5 |
| enterobacter_cloacae | mutation_siderophore_uptake | 3e-5 |
| yersinia_enterocolitica | enzyme_esbl_ctx_m | 0.05 |
| yersinia_enterocolitica | enzyme_esbl_tem | 0.05 |
| yersinia_enterocolitica | enzyme_esbl_shv | 0.05 |
| yersinia_enterocolitica | enzyme_kpc | 3e-4 |
| yersinia_enterocolitica | enzyme_ndm_vim | 3e-4 |
| yersinia_enterocolitica | enzyme_oxa_48 | 3e-4 |
| yersinia_enterocolitica | enzyme_ampc_cmy | 0.05 |
| yersinia_enterocolitica | enzyme_ampc_dha | 0.05 |
| yersinia_enterocolitica | mutation_gyra_primary | 0.2 |
| yersinia_enterocolitica | mutation_gyra_parc_secondary | 0.2 |
| yersinia_enterocolitica | protection_qnr | 0.2 |
| yersinia_enterocolitica | enzyme_16s_rrmt | 0.2 |
| yersinia_enterocolitica | enzyme_cat | 0.1 |
| yersinia_enterocolitica | efflux_acrab_tolc | 0.2 |
| yersinia_enterocolitica | modification_mcr_1 | 1 |
| yersinia_enterocolitica | global_efflux_pump | 0.2 |
| yersinia_enterocolitica | mutation_folate_pathway | 0.3 |
| yersinia_enterocolitica | mutation_nitroreductase | 0.01 |
| yersinia_enterocolitica | enzyme_fos | 0.05 |
| yersinia_enterocolitica | mutation_rpo_b | 0.01 |
| yersinia_enterocolitica | protection_tet_m | 0.1 |
| yersinia_enterocolitica | enzyme_aac_aph | 0.2 |
| yersinia_enterocolitica | efflux_tet_abc | 0.1 |
| yersinia_enterocolitica | mutation_siderophore_uptake | 3e-4 |
| moraxella_catarrhalis | enzyme_esbl_ctx_m | 3e-6 |
| moraxella_catarrhalis | enzyme_esbl_tem | 3e-6 |
| moraxella_catarrhalis | enzyme_esbl_shv | 3e-6 |
| moraxella_catarrhalis | enzyme_ampc_cmy | 1e-9 |
| moraxella_catarrhalis | enzyme_ampc_dha | 1e-9 |
| moraxella_catarrhalis | mutation_gyra_primary | 0.02 |
| moraxella_catarrhalis | mutation_gyra_parc_secondary | 0.02 |
| moraxella_catarrhalis | protection_qnr | 0.02 |
| moraxella_catarrhalis | enzyme_16s_rrmt | 1e-4 |
| moraxella_catarrhalis | target_site_erm_b | 0.5 |
| moraxella_catarrhalis | target_site_cfr | 0.002 |
| moraxella_catarrhalis | enzyme_cat | 0.001 |
| moraxella_catarrhalis | efflux_acrab_tolc | 0.02 |
| moraxella_catarrhalis | modification_mcr_1 | 1e-4 |
| moraxella_catarrhalis | global_efflux_pump | 0.02 |
| moraxella_catarrhalis | mutation_folate_pathway | 10 |
| moraxella_catarrhalis | mutation_nitroreductase | 1e-4 |
| moraxella_catarrhalis | mutation_rpo_b | 2e-4 |
| moraxella_catarrhalis | protection_tet_m | 10 |
| moraxella_catarrhalis | enzyme_narrow_spectrum_gram_negative_penicillinase | 3 |
| moraxella_catarrhalis | mutation_pbp_mosaic | 5e-11 |
| moraxella_catarrhalis | efflux_mtr_cde | 1e-9 |
| treponema_pallidum | mutation_gyra_primary | 0.001 |
| treponema_pallidum | mutation_gyra_parc_secondary | 0.001 |
| treponema_pallidum | enzyme_cat | 0.005 |
| treponema_pallidum | global_efflux_pump | 0.001 |
| treponema_pallidum | mutation_folate_pathway | 0.001 |
| treponema_pallidum | mutation_rpo_b | 0.001 |
| treponema_pallidum | protection_tet_m | 2e-4 |
| treponema_pallidum | mutation_23s_rrna | 30 |
| bordetella_pertussis | enzyme_esbl_ctx_m | 3e-4 |
| bordetella_pertussis | enzyme_esbl_tem | 3e-4 |
| bordetella_pertussis | enzyme_esbl_shv | 3e-4 |
| bordetella_pertussis | enzyme_ampc_cmy | 3e-4 |
| bordetella_pertussis | enzyme_ampc_dha | 3e-4 |
| bordetella_pertussis | mutation_gyra_primary | 0.07 |
| bordetella_pertussis | mutation_gyra_parc_secondary | 0.05 |
| bordetella_pertussis | enzyme_16s_rrmt | 30 |
| bordetella_pertussis | target_site_cfr | 0.003 |
| bordetella_pertussis | enzyme_cat | 1e-5 |
| bordetella_pertussis | efflux_acrab_tolc | 0.01 |
| bordetella_pertussis | global_efflux_pump | 0.01 |
| bordetella_pertussis | mutation_folate_pathway | 30 |
| bordetella_pertussis | mutation_nitroreductase | 2e-4 |
| bordetella_pertussis | mutation_rpo_b | 0.007 |
| bordetella_pertussis | protection_tet_m | 2e-6 |
| bordetella_pertussis | mutation_23s_rrna | 0.001 |
| bordetella_pertussis | efflux_mtr_cde | 0.001 |
| helicobacter_pylori | mutation_gyra_primary | 30 |
| helicobacter_pylori | mutation_gyra_parc_secondary | 30 |
| helicobacter_pylori | enzyme_cat | 30 |
| helicobacter_pylori | global_efflux_pump | 30 |
| helicobacter_pylori | mutation_folate_pathway | 0.005 |
| helicobacter_pylori | mutation_nitroreductase | 30 |
| helicobacter_pylori | mutation_rpo_b | 0.05 |
| helicobacter_pylori | mutation_23s_rrna | 30 |
| helicobacter_pylori | mutation_pbp_mosaic | 0.3 |
| helicobacter_pylori | mutation_16s_rrna_tetracycline | 30 |
| mycoplasma_pneumoniae | mutation_gyra_primary | 3e-8 |
| mycoplasma_pneumoniae | mutation_gyra_parc_secondary | 1.5e-8 |
| mycoplasma_pneumoniae | target_site_erm_b | 3e-4 |
| mycoplasma_pneumoniae | target_site_cfr | 3e-10 |
| mycoplasma_pneumoniae | enzyme_cat | 3e-10 |
| mycoplasma_pneumoniae | global_efflux_pump | 1.5e-8 |
| mycoplasma_pneumoniae | mutation_folate_pathway | 3e-10 |
| mycoplasma_pneumoniae | mutation_nitroreductase | 3e-10 |
| mycoplasma_pneumoniae | mutation_rpo_b | 3e-9 |
| mycoplasma_pneumoniae | protection_tet_m | 3e-8 |
| mycoplasma_pneumoniae | mutation_23s_rrna | 3e-4 |
| mycoplasma_pneumoniae | mutation_pbp_mosaic | 1e-4 |
| legionella_pneumophila | enzyme_esbl_ctx_m | 3e-8 |
| legionella_pneumophila | enzyme_esbl_tem | 3e-8 |
| legionella_pneumophila | enzyme_esbl_shv | 3e-8 |
| legionella_pneumophila | enzyme_ampc_cmy | 3e-8 |
| legionella_pneumophila | enzyme_ampc_dha | 3e-8 |
| legionella_pneumophila | mutation_gyra_primary | 3e-6 |
| legionella_pneumophila | mutation_gyra_parc_secondary | 3e-6 |
| legionella_pneumophila | protection_qnr | 1e-8 |
| legionella_pneumophila | enzyme_16s_rrmt | 3e-8 |
| legionella_pneumophila | target_site_erm_b | 3e-6 |
| legionella_pneumophila | target_site_cfr | 3e-8 |
| legionella_pneumophila | enzyme_cat | 3e-7 |
| legionella_pneumophila | efflux_acrab_tolc | 3e-8 |
| legionella_pneumophila | modification_mcr_1 | 3e-8 |
| legionella_pneumophila | global_efflux_pump | 3e-6 |
| legionella_pneumophila | mutation_folate_pathway | 3e-7 |
| legionella_pneumophila | mutation_nitroreductase | 3e-8 |
| legionella_pneumophila | mutation_rpo_b | 3e-7 |
| legionella_pneumophila | protection_tet_m | 3e-6 |
| legionella_pneumophila | mutation_23s_rrna | 5e-12 |
| burkholderia_cepacia_complex | enzyme_esbl_ctx_m | 1e-5 |
| burkholderia_cepacia_complex | enzyme_esbl_tem | 1e-5 |
| burkholderia_cepacia_complex | enzyme_esbl_shv | 1e-5 |
| burkholderia_cepacia_complex | enzyme_kpc | 5e-6 |
| burkholderia_cepacia_complex | enzyme_ndm_vim | 5e-6 |
| burkholderia_cepacia_complex | enzyme_oxa_48 | 5e-6 |
| burkholderia_cepacia_complex | enzyme_ampc_cmy | 1e-5 |
| burkholderia_cepacia_complex | enzyme_ampc_dha | 1e-5 |
| burkholderia_cepacia_complex | mutation_gyra_primary | 0.01 |
| burkholderia_cepacia_complex | mutation_gyra_parc_secondary | 0.01 |
| burkholderia_cepacia_complex | protection_qnr | 0.01 |
| burkholderia_cepacia_complex | enzyme_cat | 1e-5 |
| burkholderia_cepacia_complex | modification_mcr_1 | 0.005 |
| burkholderia_cepacia_complex | global_efflux_pump | 5e-4 |
| burkholderia_cepacia_complex | mutation_folate_pathway | 0.002 |
| burkholderia_cepacia_complex | enzyme_fos | 0.005 |
| burkholderia_cepacia_complex | mutation_rpo_b | 0.001 |
| burkholderia_cepacia_complex | protection_tet_m | 2e-8 |
| burkholderia_cepacia_complex | efflux_tet_abc | 2e-8 |
| burkholderia_cepacia_complex | mutation_siderophore_uptake | 5e-6 |

### B.11 Horizontal Gene Transfer Matrix

Per-day probability of horizontal gene transfer of resistance between co-colonising bacterial species. Only non-zero entries shown.

See: [§9.1 Transfer compatibility](#91-transfer-compatibility), [§9.2 The HGT process](#92-the-hgt-process).

| Donor | Recipient | Probability/day |
| --- | ---: | ---: |
| acinetobacter_baumannii | citrobacter_spp. | 1e-4 |
| acinetobacter_baumannii | enterobacter_spp. | 1e-4 |
| acinetobacter_baumannii | escherichia_coli | 1e-4 |
| acinetobacter_baumannii | klebsiella_pneumoniae | 1e-4 |
| acinetobacter_baumannii | morganella_spp. | 1e-4 |
| acinetobacter_baumannii | proteus_spp. | 1e-4 |
| acinetobacter_baumannii | serratia_spp. | 1e-4 |
| acinetobacter_baumannii | p_stuartii | 1e-4 |
| acinetobacter_baumannii | pseudomonas_aeruginosa | 0.001 |
| acinetobacter_baumannii | stenotrophomonas_maltophilia | 0.001 |
| acinetobacter_baumannii | salmonella_enterica_serovar_typhi | 1e-4 |
| acinetobacter_baumannii | salmonella_enterica_serovar_paratyphi_a | 1e-4 |
| acinetobacter_baumannii | invasive_non-typhoidal_salmonella_spp. | 1e-4 |
| acinetobacter_baumannii | shigella_spp. | 1e-4 |
| acinetobacter_baumannii | neisseria_gonorrhoeae | 3e-6 |
| acinetobacter_baumannii | haemophilus_influenzae | 3e-6 |
| acinetobacter_baumannii | chlamydia_trachomatis | 3e-6 |
| acinetobacter_baumannii | mycoplasma_genitalium | 3e-6 |
| acinetobacter_baumannii | vibrio_cholerae | 1e-4 |
| acinetobacter_baumannii | neisseria_meningitidis | 3e-6 |
| acinetobacter_baumannii | clostridioides_difficile | 3e-5 |
| acinetobacter_baumannii | bacteroides_fragilis | 3e-5 |
| acinetobacter_baumannii | enterobacter_cloacae | 1e-4 |
| acinetobacter_baumannii | yersinia_enterocolitica | 1e-4 |
| acinetobacter_baumannii | moraxella_catarrhalis | 3e-6 |
| acinetobacter_baumannii | bordetella_pertussis | 3e-6 |
| acinetobacter_baumannii | mycoplasma_pneumoniae | 3e-6 |
| acinetobacter_baumannii | legionella_pneumophila | 3e-6 |
| acinetobacter_baumannii | burkholderia_cepacia_complex | 0.001 |
| citrobacter_spp. | acinetobacter_baumannii | 1e-4 |
| citrobacter_spp. | enterobacter_spp. | 0.001 |
| citrobacter_spp. | escherichia_coli | 0.001 |
| citrobacter_spp. | klebsiella_pneumoniae | 0.001 |
| citrobacter_spp. | morganella_spp. | 0.001 |
| citrobacter_spp. | proteus_spp. | 0.001 |
| citrobacter_spp. | serratia_spp. | 0.001 |
| citrobacter_spp. | p_stuartii | 0.001 |
| citrobacter_spp. | pseudomonas_aeruginosa | 1e-4 |
| citrobacter_spp. | stenotrophomonas_maltophilia | 1e-4 |
| citrobacter_spp. | salmonella_enterica_serovar_typhi | 0.001 |
| citrobacter_spp. | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| citrobacter_spp. | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| citrobacter_spp. | shigella_spp. | 0.001 |
| citrobacter_spp. | neisseria_gonorrhoeae | 3e-6 |
| citrobacter_spp. | haemophilus_influenzae | 3e-6 |
| citrobacter_spp. | chlamydia_trachomatis | 3e-6 |
| citrobacter_spp. | mycoplasma_genitalium | 3e-6 |
| citrobacter_spp. | vibrio_cholerae | 1e-4 |
| citrobacter_spp. | neisseria_meningitidis | 3e-6 |
| citrobacter_spp. | clostridioides_difficile | 3e-5 |
| citrobacter_spp. | bacteroides_fragilis | 3e-5 |
| citrobacter_spp. | enterobacter_cloacae | 0.001 |
| citrobacter_spp. | yersinia_enterocolitica | 0.001 |
| citrobacter_spp. | moraxella_catarrhalis | 3e-6 |
| citrobacter_spp. | bordetella_pertussis | 3e-6 |
| citrobacter_spp. | mycoplasma_pneumoniae | 3e-6 |
| citrobacter_spp. | legionella_pneumophila | 3e-6 |
| citrobacter_spp. | burkholderia_cepacia_complex | 1e-4 |
| enterobacter_spp. | acinetobacter_baumannii | 1e-4 |
| enterobacter_spp. | citrobacter_spp. | 0.001 |
| enterobacter_spp. | escherichia_coli | 0.001 |
| enterobacter_spp. | klebsiella_pneumoniae | 0.001 |
| enterobacter_spp. | morganella_spp. | 0.001 |
| enterobacter_spp. | proteus_spp. | 0.001 |
| enterobacter_spp. | serratia_spp. | 0.001 |
| enterobacter_spp. | p_stuartii | 0.001 |
| enterobacter_spp. | pseudomonas_aeruginosa | 1e-4 |
| enterobacter_spp. | stenotrophomonas_maltophilia | 1e-4 |
| enterobacter_spp. | salmonella_enterica_serovar_typhi | 0.001 |
| enterobacter_spp. | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| enterobacter_spp. | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| enterobacter_spp. | shigella_spp. | 0.001 |
| enterobacter_spp. | neisseria_gonorrhoeae | 3e-6 |
| enterobacter_spp. | haemophilus_influenzae | 3e-6 |
| enterobacter_spp. | chlamydia_trachomatis | 3e-6 |
| enterobacter_spp. | mycoplasma_genitalium | 3e-6 |
| enterobacter_spp. | vibrio_cholerae | 1e-4 |
| enterobacter_spp. | neisseria_meningitidis | 3e-6 |
| enterobacter_spp. | clostridioides_difficile | 3e-5 |
| enterobacter_spp. | bacteroides_fragilis | 3e-5 |
| enterobacter_spp. | enterobacter_cloacae | 0.001 |
| enterobacter_spp. | yersinia_enterocolitica | 0.001 |
| enterobacter_spp. | moraxella_catarrhalis | 3e-6 |
| enterobacter_spp. | bordetella_pertussis | 3e-6 |
| enterobacter_spp. | mycoplasma_pneumoniae | 3e-6 |
| enterobacter_spp. | legionella_pneumophila | 3e-6 |
| enterobacter_spp. | burkholderia_cepacia_complex | 1e-4 |
| enterococcus_faecalis | enterococcus_faecium | 0.001 |
| enterococcus_faecalis | staphylococcus_aureus | 1e-4 |
| enterococcus_faecalis | staphylococcus_epidermidis | 1e-4 |
| enterococcus_faecalis | streptococcus_pneumoniae | 0.001 |
| enterococcus_faecalis | streptococcus_pyogenes | 0.001 |
| enterococcus_faecalis | streptococcus_agalactiae | 0.001 |
| enterococcus_faecalis | listeria_monocytogenes | 0.001 |
| enterococcus_faecium | enterococcus_faecalis | 0.001 |
| enterococcus_faecium | staphylococcus_aureus | 1e-4 |
| enterococcus_faecium | staphylococcus_epidermidis | 1e-4 |
| enterococcus_faecium | streptococcus_pneumoniae | 0.001 |
| enterococcus_faecium | streptococcus_pyogenes | 0.001 |
| enterococcus_faecium | streptococcus_agalactiae | 0.001 |
| enterococcus_faecium | listeria_monocytogenes | 0.001 |
| escherichia_coli | acinetobacter_baumannii | 1e-4 |
| escherichia_coli | citrobacter_spp. | 0.001 |
| escherichia_coli | enterobacter_spp. | 0.001 |
| escherichia_coli | klebsiella_pneumoniae | 0.001 |
| escherichia_coli | morganella_spp. | 0.001 |
| escherichia_coli | proteus_spp. | 0.001 |
| escherichia_coli | serratia_spp. | 0.001 |
| escherichia_coli | p_stuartii | 0.001 |
| escherichia_coli | pseudomonas_aeruginosa | 1e-4 |
| escherichia_coli | stenotrophomonas_maltophilia | 1e-4 |
| escherichia_coli | salmonella_enterica_serovar_typhi | 0.001 |
| escherichia_coli | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| escherichia_coli | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| escherichia_coli | shigella_spp. | 0.001 |
| escherichia_coli | neisseria_gonorrhoeae | 3e-6 |
| escherichia_coli | haemophilus_influenzae | 3e-6 |
| escherichia_coli | chlamydia_trachomatis | 3e-6 |
| escherichia_coli | mycoplasma_genitalium | 3e-6 |
| escherichia_coli | vibrio_cholerae | 1e-4 |
| escherichia_coli | neisseria_meningitidis | 3e-6 |
| escherichia_coli | clostridioides_difficile | 3e-5 |
| escherichia_coli | bacteroides_fragilis | 3e-5 |
| escherichia_coli | enterobacter_cloacae | 0.001 |
| escherichia_coli | yersinia_enterocolitica | 0.001 |
| escherichia_coli | moraxella_catarrhalis | 3e-6 |
| escherichia_coli | bordetella_pertussis | 3e-6 |
| escherichia_coli | mycoplasma_pneumoniae | 3e-6 |
| escherichia_coli | legionella_pneumophila | 3e-6 |
| escherichia_coli | burkholderia_cepacia_complex | 1e-4 |
| klebsiella_pneumoniae | acinetobacter_baumannii | 1e-4 |
| klebsiella_pneumoniae | citrobacter_spp. | 0.001 |
| klebsiella_pneumoniae | enterobacter_spp. | 0.001 |
| klebsiella_pneumoniae | escherichia_coli | 0.001 |
| klebsiella_pneumoniae | morganella_spp. | 0.001 |
| klebsiella_pneumoniae | proteus_spp. | 0.001 |
| klebsiella_pneumoniae | serratia_spp. | 0.001 |
| klebsiella_pneumoniae | p_stuartii | 0.001 |
| klebsiella_pneumoniae | pseudomonas_aeruginosa | 1e-4 |
| klebsiella_pneumoniae | stenotrophomonas_maltophilia | 1e-4 |
| klebsiella_pneumoniae | salmonella_enterica_serovar_typhi | 0.001 |
| klebsiella_pneumoniae | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| klebsiella_pneumoniae | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| klebsiella_pneumoniae | shigella_spp. | 0.001 |
| klebsiella_pneumoniae | neisseria_gonorrhoeae | 3e-6 |
| klebsiella_pneumoniae | haemophilus_influenzae | 3e-6 |
| klebsiella_pneumoniae | chlamydia_trachomatis | 3e-6 |
| klebsiella_pneumoniae | mycoplasma_genitalium | 3e-6 |
| klebsiella_pneumoniae | vibrio_cholerae | 1e-4 |
| klebsiella_pneumoniae | neisseria_meningitidis | 3e-6 |
| klebsiella_pneumoniae | clostridioides_difficile | 3e-5 |
| klebsiella_pneumoniae | bacteroides_fragilis | 3e-5 |
| klebsiella_pneumoniae | enterobacter_cloacae | 0.001 |
| klebsiella_pneumoniae | yersinia_enterocolitica | 0.001 |
| klebsiella_pneumoniae | moraxella_catarrhalis | 3e-6 |
| klebsiella_pneumoniae | bordetella_pertussis | 3e-6 |
| klebsiella_pneumoniae | mycoplasma_pneumoniae | 3e-6 |
| klebsiella_pneumoniae | legionella_pneumophila | 3e-6 |
| klebsiella_pneumoniae | burkholderia_cepacia_complex | 1e-4 |
| morganella_spp. | acinetobacter_baumannii | 1e-4 |
| morganella_spp. | citrobacter_spp. | 0.001 |
| morganella_spp. | enterobacter_spp. | 0.001 |
| morganella_spp. | escherichia_coli | 0.001 |
| morganella_spp. | klebsiella_pneumoniae | 0.001 |
| morganella_spp. | proteus_spp. | 0.001 |
| morganella_spp. | serratia_spp. | 0.001 |
| morganella_spp. | p_stuartii | 0.001 |
| morganella_spp. | pseudomonas_aeruginosa | 1e-4 |
| morganella_spp. | stenotrophomonas_maltophilia | 1e-4 |
| morganella_spp. | salmonella_enterica_serovar_typhi | 0.001 |
| morganella_spp. | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| morganella_spp. | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| morganella_spp. | shigella_spp. | 0.001 |
| morganella_spp. | neisseria_gonorrhoeae | 3e-6 |
| morganella_spp. | haemophilus_influenzae | 3e-6 |
| morganella_spp. | chlamydia_trachomatis | 3e-6 |
| morganella_spp. | mycoplasma_genitalium | 3e-6 |
| morganella_spp. | vibrio_cholerae | 1e-4 |
| morganella_spp. | neisseria_meningitidis | 3e-6 |
| morganella_spp. | clostridioides_difficile | 3e-5 |
| morganella_spp. | bacteroides_fragilis | 3e-5 |
| morganella_spp. | enterobacter_cloacae | 0.001 |
| morganella_spp. | yersinia_enterocolitica | 0.001 |
| morganella_spp. | moraxella_catarrhalis | 3e-6 |
| morganella_spp. | bordetella_pertussis | 3e-6 |
| morganella_spp. | mycoplasma_pneumoniae | 3e-6 |
| morganella_spp. | legionella_pneumophila | 3e-6 |
| morganella_spp. | burkholderia_cepacia_complex | 1e-4 |
| proteus_spp. | acinetobacter_baumannii | 1e-4 |
| proteus_spp. | citrobacter_spp. | 0.001 |
| proteus_spp. | enterobacter_spp. | 0.001 |
| proteus_spp. | escherichia_coli | 0.001 |
| proteus_spp. | klebsiella_pneumoniae | 0.001 |
| proteus_spp. | morganella_spp. | 0.001 |
| proteus_spp. | serratia_spp. | 0.001 |
| proteus_spp. | p_stuartii | 0.001 |
| proteus_spp. | pseudomonas_aeruginosa | 1e-4 |
| proteus_spp. | stenotrophomonas_maltophilia | 1e-4 |
| proteus_spp. | salmonella_enterica_serovar_typhi | 0.001 |
| proteus_spp. | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| proteus_spp. | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| proteus_spp. | shigella_spp. | 0.001 |
| proteus_spp. | neisseria_gonorrhoeae | 3e-6 |
| proteus_spp. | haemophilus_influenzae | 3e-6 |
| proteus_spp. | chlamydia_trachomatis | 3e-6 |
| proteus_spp. | mycoplasma_genitalium | 3e-6 |
| proteus_spp. | vibrio_cholerae | 1e-4 |
| proteus_spp. | neisseria_meningitidis | 3e-6 |
| proteus_spp. | clostridioides_difficile | 3e-5 |
| proteus_spp. | bacteroides_fragilis | 3e-5 |
| proteus_spp. | enterobacter_cloacae | 0.001 |
| proteus_spp. | yersinia_enterocolitica | 0.001 |
| proteus_spp. | moraxella_catarrhalis | 3e-6 |
| proteus_spp. | bordetella_pertussis | 3e-6 |
| proteus_spp. | mycoplasma_pneumoniae | 3e-6 |
| proteus_spp. | legionella_pneumophila | 3e-6 |
| proteus_spp. | burkholderia_cepacia_complex | 1e-4 |
| serratia_spp. | acinetobacter_baumannii | 1e-4 |
| serratia_spp. | citrobacter_spp. | 0.001 |
| serratia_spp. | enterobacter_spp. | 0.001 |
| serratia_spp. | escherichia_coli | 0.001 |
| serratia_spp. | klebsiella_pneumoniae | 0.001 |
| serratia_spp. | morganella_spp. | 0.001 |
| serratia_spp. | proteus_spp. | 0.001 |
| serratia_spp. | p_stuartii | 0.001 |
| serratia_spp. | pseudomonas_aeruginosa | 1e-4 |
| serratia_spp. | stenotrophomonas_maltophilia | 1e-4 |
| serratia_spp. | salmonella_enterica_serovar_typhi | 0.001 |
| serratia_spp. | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| serratia_spp. | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| serratia_spp. | shigella_spp. | 0.001 |
| serratia_spp. | neisseria_gonorrhoeae | 3e-6 |
| serratia_spp. | haemophilus_influenzae | 3e-6 |
| serratia_spp. | chlamydia_trachomatis | 3e-6 |
| serratia_spp. | mycoplasma_genitalium | 3e-6 |
| serratia_spp. | vibrio_cholerae | 1e-4 |
| serratia_spp. | neisseria_meningitidis | 3e-6 |
| serratia_spp. | clostridioides_difficile | 3e-5 |
| serratia_spp. | bacteroides_fragilis | 3e-5 |
| serratia_spp. | enterobacter_cloacae | 0.001 |
| serratia_spp. | yersinia_enterocolitica | 0.001 |
| serratia_spp. | moraxella_catarrhalis | 3e-6 |
| serratia_spp. | bordetella_pertussis | 3e-6 |
| serratia_spp. | mycoplasma_pneumoniae | 3e-6 |
| serratia_spp. | legionella_pneumophila | 3e-6 |
| serratia_spp. | burkholderia_cepacia_complex | 1e-4 |
| p_stuartii | acinetobacter_baumannii | 1e-4 |
| p_stuartii | citrobacter_spp. | 0.001 |
| p_stuartii | enterobacter_spp. | 0.001 |
| p_stuartii | escherichia_coli | 0.001 |
| p_stuartii | klebsiella_pneumoniae | 0.001 |
| p_stuartii | morganella_spp. | 0.001 |
| p_stuartii | proteus_spp. | 0.001 |
| p_stuartii | serratia_spp. | 0.001 |
| p_stuartii | pseudomonas_aeruginosa | 1e-4 |
| p_stuartii | stenotrophomonas_maltophilia | 1e-4 |
| p_stuartii | salmonella_enterica_serovar_typhi | 0.001 |
| p_stuartii | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| p_stuartii | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| p_stuartii | shigella_spp. | 0.001 |
| p_stuartii | neisseria_gonorrhoeae | 3e-6 |
| p_stuartii | haemophilus_influenzae | 3e-6 |
| p_stuartii | chlamydia_trachomatis | 3e-6 |
| p_stuartii | mycoplasma_genitalium | 3e-6 |
| p_stuartii | vibrio_cholerae | 1e-4 |
| p_stuartii | neisseria_meningitidis | 3e-6 |
| p_stuartii | clostridioides_difficile | 3e-5 |
| p_stuartii | bacteroides_fragilis | 3e-5 |
| p_stuartii | enterobacter_cloacae | 0.001 |
| p_stuartii | yersinia_enterocolitica | 0.001 |
| p_stuartii | moraxella_catarrhalis | 3e-6 |
| p_stuartii | bordetella_pertussis | 3e-6 |
| p_stuartii | mycoplasma_pneumoniae | 3e-6 |
| p_stuartii | legionella_pneumophila | 3e-6 |
| p_stuartii | burkholderia_cepacia_complex | 1e-4 |
| pseudomonas_aeruginosa | acinetobacter_baumannii | 0.001 |
| pseudomonas_aeruginosa | citrobacter_spp. | 1e-4 |
| pseudomonas_aeruginosa | enterobacter_spp. | 1e-4 |
| pseudomonas_aeruginosa | escherichia_coli | 1e-4 |
| pseudomonas_aeruginosa | klebsiella_pneumoniae | 1e-4 |
| pseudomonas_aeruginosa | morganella_spp. | 1e-4 |
| pseudomonas_aeruginosa | proteus_spp. | 1e-4 |
| pseudomonas_aeruginosa | serratia_spp. | 1e-4 |
| pseudomonas_aeruginosa | p_stuartii | 1e-4 |
| pseudomonas_aeruginosa | stenotrophomonas_maltophilia | 0.001 |
| pseudomonas_aeruginosa | salmonella_enterica_serovar_typhi | 1e-4 |
| pseudomonas_aeruginosa | salmonella_enterica_serovar_paratyphi_a | 1e-4 |
| pseudomonas_aeruginosa | invasive_non-typhoidal_salmonella_spp. | 1e-4 |
| pseudomonas_aeruginosa | shigella_spp. | 1e-4 |
| pseudomonas_aeruginosa | neisseria_gonorrhoeae | 3e-6 |
| pseudomonas_aeruginosa | haemophilus_influenzae | 3e-6 |
| pseudomonas_aeruginosa | chlamydia_trachomatis | 3e-6 |
| pseudomonas_aeruginosa | mycoplasma_genitalium | 3e-6 |
| pseudomonas_aeruginosa | vibrio_cholerae | 1e-4 |
| pseudomonas_aeruginosa | neisseria_meningitidis | 3e-6 |
| pseudomonas_aeruginosa | clostridioides_difficile | 3e-5 |
| pseudomonas_aeruginosa | bacteroides_fragilis | 3e-5 |
| pseudomonas_aeruginosa | enterobacter_cloacae | 1e-4 |
| pseudomonas_aeruginosa | yersinia_enterocolitica | 1e-4 |
| pseudomonas_aeruginosa | moraxella_catarrhalis | 3e-6 |
| pseudomonas_aeruginosa | bordetella_pertussis | 3e-6 |
| pseudomonas_aeruginosa | mycoplasma_pneumoniae | 3e-6 |
| pseudomonas_aeruginosa | legionella_pneumophila | 3e-6 |
| pseudomonas_aeruginosa | burkholderia_cepacia_complex | 0.001 |
| stenotrophomonas_maltophilia | acinetobacter_baumannii | 0.001 |
| stenotrophomonas_maltophilia | citrobacter_spp. | 1e-4 |
| stenotrophomonas_maltophilia | enterobacter_spp. | 1e-4 |
| stenotrophomonas_maltophilia | escherichia_coli | 1e-4 |
| stenotrophomonas_maltophilia | klebsiella_pneumoniae | 1e-4 |
| stenotrophomonas_maltophilia | morganella_spp. | 1e-4 |
| stenotrophomonas_maltophilia | proteus_spp. | 1e-4 |
| stenotrophomonas_maltophilia | serratia_spp. | 1e-4 |
| stenotrophomonas_maltophilia | p_stuartii | 1e-4 |
| stenotrophomonas_maltophilia | pseudomonas_aeruginosa | 0.001 |
| stenotrophomonas_maltophilia | salmonella_enterica_serovar_typhi | 1e-4 |
| stenotrophomonas_maltophilia | salmonella_enterica_serovar_paratyphi_a | 1e-4 |
| stenotrophomonas_maltophilia | invasive_non-typhoidal_salmonella_spp. | 1e-4 |
| stenotrophomonas_maltophilia | shigella_spp. | 1e-4 |
| stenotrophomonas_maltophilia | neisseria_gonorrhoeae | 3e-6 |
| stenotrophomonas_maltophilia | haemophilus_influenzae | 3e-6 |
| stenotrophomonas_maltophilia | chlamydia_trachomatis | 3e-6 |
| stenotrophomonas_maltophilia | mycoplasma_genitalium | 3e-6 |
| stenotrophomonas_maltophilia | vibrio_cholerae | 1e-4 |
| stenotrophomonas_maltophilia | neisseria_meningitidis | 3e-6 |
| stenotrophomonas_maltophilia | clostridioides_difficile | 3e-5 |
| stenotrophomonas_maltophilia | bacteroides_fragilis | 3e-5 |
| stenotrophomonas_maltophilia | enterobacter_cloacae | 1e-4 |
| stenotrophomonas_maltophilia | yersinia_enterocolitica | 1e-4 |
| stenotrophomonas_maltophilia | moraxella_catarrhalis | 3e-6 |
| stenotrophomonas_maltophilia | bordetella_pertussis | 3e-6 |
| stenotrophomonas_maltophilia | mycoplasma_pneumoniae | 3e-6 |
| stenotrophomonas_maltophilia | legionella_pneumophila | 3e-6 |
| stenotrophomonas_maltophilia | burkholderia_cepacia_complex | 0.001 |
| staphylococcus_aureus | enterococcus_faecalis | 1e-4 |
| staphylococcus_aureus | enterococcus_faecium | 1e-4 |
| staphylococcus_aureus | staphylococcus_epidermidis | 0.001 |
| staphylococcus_aureus | streptococcus_pneumoniae | 1e-4 |
| staphylococcus_aureus | streptococcus_pyogenes | 1e-4 |
| staphylococcus_aureus | streptococcus_agalactiae | 1e-4 |
| staphylococcus_aureus | listeria_monocytogenes | 1e-4 |
| staphylococcus_epidermidis | enterococcus_faecalis | 1e-4 |
| staphylococcus_epidermidis | enterococcus_faecium | 1e-4 |
| staphylococcus_epidermidis | staphylococcus_aureus | 0.001 |
| staphylococcus_epidermidis | streptococcus_pneumoniae | 1e-4 |
| staphylococcus_epidermidis | streptococcus_pyogenes | 1e-4 |
| staphylococcus_epidermidis | streptococcus_agalactiae | 1e-4 |
| staphylococcus_epidermidis | listeria_monocytogenes | 1e-4 |
| streptococcus_pneumoniae | enterococcus_faecalis | 0.001 |
| streptococcus_pneumoniae | enterococcus_faecium | 0.001 |
| streptococcus_pneumoniae | staphylococcus_aureus | 1e-4 |
| streptococcus_pneumoniae | staphylococcus_epidermidis | 1e-4 |
| streptococcus_pneumoniae | streptococcus_pyogenes | 0.001 |
| streptococcus_pneumoniae | streptococcus_agalactiae | 0.001 |
| streptococcus_pneumoniae | listeria_monocytogenes | 0.001 |
| salmonella_enterica_serovar_typhi | acinetobacter_baumannii | 1e-4 |
| salmonella_enterica_serovar_typhi | citrobacter_spp. | 0.001 |
| salmonella_enterica_serovar_typhi | enterobacter_spp. | 0.001 |
| salmonella_enterica_serovar_typhi | escherichia_coli | 0.001 |
| salmonella_enterica_serovar_typhi | klebsiella_pneumoniae | 0.001 |
| salmonella_enterica_serovar_typhi | morganella_spp. | 0.001 |
| salmonella_enterica_serovar_typhi | proteus_spp. | 0.001 |
| salmonella_enterica_serovar_typhi | serratia_spp. | 0.001 |
| salmonella_enterica_serovar_typhi | p_stuartii | 0.001 |
| salmonella_enterica_serovar_typhi | pseudomonas_aeruginosa | 1e-4 |
| salmonella_enterica_serovar_typhi | stenotrophomonas_maltophilia | 1e-4 |
| salmonella_enterica_serovar_typhi | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| salmonella_enterica_serovar_typhi | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| salmonella_enterica_serovar_typhi | shigella_spp. | 0.001 |
| salmonella_enterica_serovar_typhi | neisseria_gonorrhoeae | 3e-6 |
| salmonella_enterica_serovar_typhi | haemophilus_influenzae | 3e-6 |
| salmonella_enterica_serovar_typhi | chlamydia_trachomatis | 3e-6 |
| salmonella_enterica_serovar_typhi | mycoplasma_genitalium | 3e-6 |
| salmonella_enterica_serovar_typhi | vibrio_cholerae | 1e-4 |
| salmonella_enterica_serovar_typhi | neisseria_meningitidis | 3e-6 |
| salmonella_enterica_serovar_typhi | clostridioides_difficile | 3e-5 |
| salmonella_enterica_serovar_typhi | bacteroides_fragilis | 3e-5 |
| salmonella_enterica_serovar_typhi | enterobacter_cloacae | 0.001 |
| salmonella_enterica_serovar_typhi | yersinia_enterocolitica | 0.001 |
| salmonella_enterica_serovar_typhi | moraxella_catarrhalis | 3e-6 |
| salmonella_enterica_serovar_typhi | bordetella_pertussis | 3e-6 |
| salmonella_enterica_serovar_typhi | mycoplasma_pneumoniae | 3e-6 |
| salmonella_enterica_serovar_typhi | legionella_pneumophila | 3e-6 |
| salmonella_enterica_serovar_typhi | burkholderia_cepacia_complex | 1e-4 |
| salmonella_enterica_serovar_paratyphi_a | acinetobacter_baumannii | 1e-4 |
| salmonella_enterica_serovar_paratyphi_a | citrobacter_spp. | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | enterobacter_spp. | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | escherichia_coli | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | klebsiella_pneumoniae | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | morganella_spp. | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | proteus_spp. | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | serratia_spp. | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | p_stuartii | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | pseudomonas_aeruginosa | 1e-4 |
| salmonella_enterica_serovar_paratyphi_a | stenotrophomonas_maltophilia | 1e-4 |
| salmonella_enterica_serovar_paratyphi_a | salmonella_enterica_serovar_typhi | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | shigella_spp. | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | neisseria_gonorrhoeae | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | haemophilus_influenzae | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | chlamydia_trachomatis | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | mycoplasma_genitalium | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | vibrio_cholerae | 1e-4 |
| salmonella_enterica_serovar_paratyphi_a | neisseria_meningitidis | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | clostridioides_difficile | 3e-5 |
| salmonella_enterica_serovar_paratyphi_a | bacteroides_fragilis | 3e-5 |
| salmonella_enterica_serovar_paratyphi_a | enterobacter_cloacae | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | yersinia_enterocolitica | 0.001 |
| salmonella_enterica_serovar_paratyphi_a | moraxella_catarrhalis | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | bordetella_pertussis | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | mycoplasma_pneumoniae | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | legionella_pneumophila | 3e-6 |
| salmonella_enterica_serovar_paratyphi_a | burkholderia_cepacia_complex | 1e-4 |
| invasive_non-typhoidal_salmonella_spp. | acinetobacter_baumannii | 1e-4 |
| invasive_non-typhoidal_salmonella_spp. | citrobacter_spp. | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | enterobacter_spp. | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | escherichia_coli | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | klebsiella_pneumoniae | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | morganella_spp. | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | proteus_spp. | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | serratia_spp. | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | p_stuartii | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | pseudomonas_aeruginosa | 1e-4 |
| invasive_non-typhoidal_salmonella_spp. | stenotrophomonas_maltophilia | 1e-4 |
| invasive_non-typhoidal_salmonella_spp. | salmonella_enterica_serovar_typhi | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | shigella_spp. | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | neisseria_gonorrhoeae | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | haemophilus_influenzae | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | chlamydia_trachomatis | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | mycoplasma_genitalium | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | vibrio_cholerae | 1e-4 |
| invasive_non-typhoidal_salmonella_spp. | neisseria_meningitidis | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | clostridioides_difficile | 3e-5 |
| invasive_non-typhoidal_salmonella_spp. | bacteroides_fragilis | 3e-5 |
| invasive_non-typhoidal_salmonella_spp. | enterobacter_cloacae | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | yersinia_enterocolitica | 0.001 |
| invasive_non-typhoidal_salmonella_spp. | moraxella_catarrhalis | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | bordetella_pertussis | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | mycoplasma_pneumoniae | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | legionella_pneumophila | 3e-6 |
| invasive_non-typhoidal_salmonella_spp. | burkholderia_cepacia_complex | 1e-4 |
| shigella_spp. | acinetobacter_baumannii | 1e-4 |
| shigella_spp. | citrobacter_spp. | 0.001 |
| shigella_spp. | enterobacter_spp. | 0.001 |
| shigella_spp. | escherichia_coli | 0.001 |
| shigella_spp. | klebsiella_pneumoniae | 0.001 |
| shigella_spp. | morganella_spp. | 0.001 |
| shigella_spp. | proteus_spp. | 0.001 |
| shigella_spp. | serratia_spp. | 0.001 |
| shigella_spp. | p_stuartii | 0.001 |
| shigella_spp. | pseudomonas_aeruginosa | 1e-4 |
| shigella_spp. | stenotrophomonas_maltophilia | 1e-4 |
| shigella_spp. | salmonella_enterica_serovar_typhi | 0.001 |
| shigella_spp. | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| shigella_spp. | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| shigella_spp. | neisseria_gonorrhoeae | 3e-6 |
| shigella_spp. | haemophilus_influenzae | 3e-6 |
| shigella_spp. | chlamydia_trachomatis | 3e-6 |
| shigella_spp. | mycoplasma_genitalium | 3e-6 |
| shigella_spp. | vibrio_cholerae | 1e-4 |
| shigella_spp. | neisseria_meningitidis | 3e-6 |
| shigella_spp. | clostridioides_difficile | 3e-5 |
| shigella_spp. | bacteroides_fragilis | 3e-5 |
| shigella_spp. | enterobacter_cloacae | 0.001 |
| shigella_spp. | yersinia_enterocolitica | 0.001 |
| shigella_spp. | moraxella_catarrhalis | 3e-6 |
| shigella_spp. | bordetella_pertussis | 3e-6 |
| shigella_spp. | mycoplasma_pneumoniae | 3e-6 |
| shigella_spp. | legionella_pneumophila | 3e-6 |
| shigella_spp. | burkholderia_cepacia_complex | 1e-4 |
| neisseria_gonorrhoeae | acinetobacter_baumannii | 3e-6 |
| neisseria_gonorrhoeae | citrobacter_spp. | 3e-6 |
| neisseria_gonorrhoeae | enterobacter_spp. | 3e-6 |
| neisseria_gonorrhoeae | escherichia_coli | 3e-6 |
| neisseria_gonorrhoeae | klebsiella_pneumoniae | 3e-6 |
| neisseria_gonorrhoeae | morganella_spp. | 3e-6 |
| neisseria_gonorrhoeae | proteus_spp. | 3e-6 |
| neisseria_gonorrhoeae | serratia_spp. | 3e-6 |
| neisseria_gonorrhoeae | p_stuartii | 3e-6 |
| neisseria_gonorrhoeae | pseudomonas_aeruginosa | 3e-6 |
| neisseria_gonorrhoeae | stenotrophomonas_maltophilia | 3e-6 |
| neisseria_gonorrhoeae | salmonella_enterica_serovar_typhi | 3e-6 |
| neisseria_gonorrhoeae | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| neisseria_gonorrhoeae | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| neisseria_gonorrhoeae | shigella_spp. | 3e-6 |
| neisseria_gonorrhoeae | haemophilus_influenzae | 0.001 |
| neisseria_gonorrhoeae | chlamydia_trachomatis | 0.001 |
| neisseria_gonorrhoeae | mycoplasma_genitalium | 0.001 |
| neisseria_gonorrhoeae | vibrio_cholerae | 3e-6 |
| neisseria_gonorrhoeae | enterobacter_cloacae | 3e-6 |
| neisseria_gonorrhoeae | yersinia_enterocolitica | 3e-6 |
| neisseria_gonorrhoeae | moraxella_catarrhalis | 0.001 |
| neisseria_gonorrhoeae | bordetella_pertussis | 0.001 |
| neisseria_gonorrhoeae | mycoplasma_pneumoniae | 0.001 |
| neisseria_gonorrhoeae | legionella_pneumophila | 0.001 |
| neisseria_gonorrhoeae | burkholderia_cepacia_complex | 3e-6 |
| streptococcus_pyogenes | enterococcus_faecalis | 0.001 |
| streptococcus_pyogenes | enterococcus_faecium | 0.001 |
| streptococcus_pyogenes | staphylococcus_aureus | 1e-4 |
| streptococcus_pyogenes | staphylococcus_epidermidis | 1e-4 |
| streptococcus_pyogenes | streptococcus_pneumoniae | 0.001 |
| streptococcus_pyogenes | streptococcus_agalactiae | 0.001 |
| streptococcus_pyogenes | listeria_monocytogenes | 0.001 |
| streptococcus_agalactiae | enterococcus_faecalis | 0.001 |
| streptococcus_agalactiae | enterococcus_faecium | 0.001 |
| streptococcus_agalactiae | staphylococcus_aureus | 1e-4 |
| streptococcus_agalactiae | staphylococcus_epidermidis | 1e-4 |
| streptococcus_agalactiae | streptococcus_pneumoniae | 0.001 |
| streptococcus_agalactiae | streptococcus_pyogenes | 0.001 |
| streptococcus_agalactiae | listeria_monocytogenes | 0.001 |
| haemophilus_influenzae | acinetobacter_baumannii | 3e-6 |
| haemophilus_influenzae | citrobacter_spp. | 3e-6 |
| haemophilus_influenzae | enterobacter_spp. | 3e-6 |
| haemophilus_influenzae | escherichia_coli | 3e-6 |
| haemophilus_influenzae | klebsiella_pneumoniae | 3e-6 |
| haemophilus_influenzae | morganella_spp. | 3e-6 |
| haemophilus_influenzae | proteus_spp. | 3e-6 |
| haemophilus_influenzae | serratia_spp. | 3e-6 |
| haemophilus_influenzae | p_stuartii | 3e-6 |
| haemophilus_influenzae | pseudomonas_aeruginosa | 3e-6 |
| haemophilus_influenzae | stenotrophomonas_maltophilia | 3e-6 |
| haemophilus_influenzae | salmonella_enterica_serovar_typhi | 3e-6 |
| haemophilus_influenzae | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| haemophilus_influenzae | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| haemophilus_influenzae | shigella_spp. | 3e-6 |
| haemophilus_influenzae | neisseria_gonorrhoeae | 0.001 |
| haemophilus_influenzae | chlamydia_trachomatis | 0.001 |
| haemophilus_influenzae | mycoplasma_genitalium | 0.001 |
| haemophilus_influenzae | vibrio_cholerae | 3e-6 |
| haemophilus_influenzae | neisseria_meningitidis | 0.001 |
| haemophilus_influenzae | enterobacter_cloacae | 3e-6 |
| haemophilus_influenzae | yersinia_enterocolitica | 3e-6 |
| haemophilus_influenzae | moraxella_catarrhalis | 0.001 |
| haemophilus_influenzae | bordetella_pertussis | 0.001 |
| haemophilus_influenzae | mycoplasma_pneumoniae | 0.001 |
| haemophilus_influenzae | legionella_pneumophila | 0.001 |
| haemophilus_influenzae | burkholderia_cepacia_complex | 3e-6 |
| chlamydia_trachomatis | acinetobacter_baumannii | 3e-6 |
| chlamydia_trachomatis | citrobacter_spp. | 3e-6 |
| chlamydia_trachomatis | enterobacter_spp. | 3e-6 |
| chlamydia_trachomatis | escherichia_coli | 3e-6 |
| chlamydia_trachomatis | klebsiella_pneumoniae | 3e-6 |
| chlamydia_trachomatis | morganella_spp. | 3e-6 |
| chlamydia_trachomatis | proteus_spp. | 3e-6 |
| chlamydia_trachomatis | serratia_spp. | 3e-6 |
| chlamydia_trachomatis | p_stuartii | 3e-6 |
| chlamydia_trachomatis | pseudomonas_aeruginosa | 3e-6 |
| chlamydia_trachomatis | stenotrophomonas_maltophilia | 3e-6 |
| chlamydia_trachomatis | salmonella_enterica_serovar_typhi | 3e-6 |
| chlamydia_trachomatis | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| chlamydia_trachomatis | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| chlamydia_trachomatis | shigella_spp. | 3e-6 |
| chlamydia_trachomatis | neisseria_gonorrhoeae | 0.001 |
| chlamydia_trachomatis | haemophilus_influenzae | 0.001 |
| chlamydia_trachomatis | mycoplasma_genitalium | 0.001 |
| chlamydia_trachomatis | vibrio_cholerae | 3e-6 |
| chlamydia_trachomatis | neisseria_meningitidis | 0.001 |
| chlamydia_trachomatis | enterobacter_cloacae | 3e-6 |
| chlamydia_trachomatis | yersinia_enterocolitica | 3e-6 |
| chlamydia_trachomatis | moraxella_catarrhalis | 0.001 |
| chlamydia_trachomatis | bordetella_pertussis | 0.001 |
| chlamydia_trachomatis | mycoplasma_pneumoniae | 0.001 |
| chlamydia_trachomatis | legionella_pneumophila | 0.001 |
| chlamydia_trachomatis | burkholderia_cepacia_complex | 3e-6 |
| mycoplasma_genitalium | acinetobacter_baumannii | 3e-6 |
| mycoplasma_genitalium | citrobacter_spp. | 3e-6 |
| mycoplasma_genitalium | enterobacter_spp. | 3e-6 |
| mycoplasma_genitalium | escherichia_coli | 3e-6 |
| mycoplasma_genitalium | klebsiella_pneumoniae | 3e-6 |
| mycoplasma_genitalium | morganella_spp. | 3e-6 |
| mycoplasma_genitalium | proteus_spp. | 3e-6 |
| mycoplasma_genitalium | serratia_spp. | 3e-6 |
| mycoplasma_genitalium | p_stuartii | 3e-6 |
| mycoplasma_genitalium | pseudomonas_aeruginosa | 3e-6 |
| mycoplasma_genitalium | stenotrophomonas_maltophilia | 3e-6 |
| mycoplasma_genitalium | salmonella_enterica_serovar_typhi | 3e-6 |
| mycoplasma_genitalium | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| mycoplasma_genitalium | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| mycoplasma_genitalium | shigella_spp. | 3e-6 |
| mycoplasma_genitalium | neisseria_gonorrhoeae | 0.001 |
| mycoplasma_genitalium | haemophilus_influenzae | 0.001 |
| mycoplasma_genitalium | chlamydia_trachomatis | 0.001 |
| mycoplasma_genitalium | vibrio_cholerae | 3e-6 |
| mycoplasma_genitalium | neisseria_meningitidis | 0.001 |
| mycoplasma_genitalium | enterobacter_cloacae | 3e-6 |
| mycoplasma_genitalium | yersinia_enterocolitica | 3e-6 |
| mycoplasma_genitalium | moraxella_catarrhalis | 0.001 |
| mycoplasma_genitalium | bordetella_pertussis | 0.001 |
| mycoplasma_genitalium | mycoplasma_pneumoniae | 0.001 |
| mycoplasma_genitalium | legionella_pneumophila | 0.001 |
| mycoplasma_genitalium | burkholderia_cepacia_complex | 3e-6 |
| vibrio_cholerae | acinetobacter_baumannii | 1e-4 |
| vibrio_cholerae | citrobacter_spp. | 1e-4 |
| vibrio_cholerae | enterobacter_spp. | 1e-4 |
| vibrio_cholerae | escherichia_coli | 1e-4 |
| vibrio_cholerae | klebsiella_pneumoniae | 1e-4 |
| vibrio_cholerae | morganella_spp. | 1e-4 |
| vibrio_cholerae | proteus_spp. | 1e-4 |
| vibrio_cholerae | serratia_spp. | 1e-4 |
| vibrio_cholerae | p_stuartii | 1e-4 |
| vibrio_cholerae | pseudomonas_aeruginosa | 1e-4 |
| vibrio_cholerae | stenotrophomonas_maltophilia | 1e-4 |
| vibrio_cholerae | salmonella_enterica_serovar_typhi | 1e-4 |
| vibrio_cholerae | salmonella_enterica_serovar_paratyphi_a | 1e-4 |
| vibrio_cholerae | invasive_non-typhoidal_salmonella_spp. | 1e-4 |
| vibrio_cholerae | shigella_spp. | 1e-4 |
| vibrio_cholerae | neisseria_gonorrhoeae | 3e-6 |
| vibrio_cholerae | haemophilus_influenzae | 3e-6 |
| vibrio_cholerae | chlamydia_trachomatis | 3e-6 |
| vibrio_cholerae | mycoplasma_genitalium | 3e-6 |
| vibrio_cholerae | neisseria_meningitidis | 3e-6 |
| vibrio_cholerae | clostridioides_difficile | 3e-5 |
| vibrio_cholerae | bacteroides_fragilis | 3e-5 |
| vibrio_cholerae | enterobacter_cloacae | 1e-4 |
| vibrio_cholerae | yersinia_enterocolitica | 1e-4 |
| vibrio_cholerae | moraxella_catarrhalis | 3e-6 |
| vibrio_cholerae | bordetella_pertussis | 3e-6 |
| vibrio_cholerae | mycoplasma_pneumoniae | 3e-6 |
| vibrio_cholerae | legionella_pneumophila | 3e-6 |
| vibrio_cholerae | burkholderia_cepacia_complex | 1e-4 |
| neisseria_meningitidis | acinetobacter_baumannii | 3e-6 |
| neisseria_meningitidis | citrobacter_spp. | 3e-6 |
| neisseria_meningitidis | enterobacter_spp. | 3e-6 |
| neisseria_meningitidis | escherichia_coli | 3e-6 |
| neisseria_meningitidis | klebsiella_pneumoniae | 3e-6 |
| neisseria_meningitidis | morganella_spp. | 3e-6 |
| neisseria_meningitidis | proteus_spp. | 3e-6 |
| neisseria_meningitidis | serratia_spp. | 3e-6 |
| neisseria_meningitidis | p_stuartii | 3e-6 |
| neisseria_meningitidis | pseudomonas_aeruginosa | 3e-6 |
| neisseria_meningitidis | stenotrophomonas_maltophilia | 3e-6 |
| neisseria_meningitidis | salmonella_enterica_serovar_typhi | 3e-6 |
| neisseria_meningitidis | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| neisseria_meningitidis | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| neisseria_meningitidis | shigella_spp. | 3e-6 |
| neisseria_meningitidis | haemophilus_influenzae | 0.001 |
| neisseria_meningitidis | chlamydia_trachomatis | 0.001 |
| neisseria_meningitidis | mycoplasma_genitalium | 0.001 |
| neisseria_meningitidis | vibrio_cholerae | 3e-6 |
| neisseria_meningitidis | enterobacter_cloacae | 3e-6 |
| neisseria_meningitidis | yersinia_enterocolitica | 3e-6 |
| neisseria_meningitidis | moraxella_catarrhalis | 0.001 |
| neisseria_meningitidis | bordetella_pertussis | 0.001 |
| neisseria_meningitidis | mycoplasma_pneumoniae | 0.001 |
| neisseria_meningitidis | legionella_pneumophila | 0.001 |
| neisseria_meningitidis | burkholderia_cepacia_complex | 3e-6 |
| listeria_monocytogenes | enterococcus_faecalis | 0.001 |
| listeria_monocytogenes | enterococcus_faecium | 0.001 |
| listeria_monocytogenes | staphylococcus_aureus | 1e-4 |
| listeria_monocytogenes | staphylococcus_epidermidis | 1e-4 |
| listeria_monocytogenes | streptococcus_pneumoniae | 0.001 |
| listeria_monocytogenes | streptococcus_pyogenes | 0.001 |
| listeria_monocytogenes | streptococcus_agalactiae | 0.001 |
| clostridioides_difficile | acinetobacter_baumannii | 3e-5 |
| clostridioides_difficile | citrobacter_spp. | 3e-5 |
| clostridioides_difficile | enterobacter_spp. | 3e-5 |
| clostridioides_difficile | escherichia_coli | 3e-5 |
| clostridioides_difficile | klebsiella_pneumoniae | 3e-5 |
| clostridioides_difficile | morganella_spp. | 3e-5 |
| clostridioides_difficile | proteus_spp. | 3e-5 |
| clostridioides_difficile | serratia_spp. | 3e-5 |
| clostridioides_difficile | p_stuartii | 3e-5 |
| clostridioides_difficile | pseudomonas_aeruginosa | 3e-5 |
| clostridioides_difficile | stenotrophomonas_maltophilia | 3e-5 |
| clostridioides_difficile | salmonella_enterica_serovar_typhi | 3e-5 |
| clostridioides_difficile | salmonella_enterica_serovar_paratyphi_a | 3e-5 |
| clostridioides_difficile | invasive_non-typhoidal_salmonella_spp. | 3e-5 |
| clostridioides_difficile | shigella_spp. | 3e-5 |
| clostridioides_difficile | vibrio_cholerae | 3e-5 |
| clostridioides_difficile | bacteroides_fragilis | 0.001 |
| clostridioides_difficile | enterobacter_cloacae | 3e-5 |
| clostridioides_difficile | yersinia_enterocolitica | 3e-5 |
| clostridioides_difficile | burkholderia_cepacia_complex | 3e-5 |
| bacteroides_fragilis | acinetobacter_baumannii | 3e-5 |
| bacteroides_fragilis | citrobacter_spp. | 3e-5 |
| bacteroides_fragilis | enterobacter_spp. | 3e-5 |
| bacteroides_fragilis | escherichia_coli | 3e-5 |
| bacteroides_fragilis | klebsiella_pneumoniae | 3e-5 |
| bacteroides_fragilis | morganella_spp. | 3e-5 |
| bacteroides_fragilis | proteus_spp. | 3e-5 |
| bacteroides_fragilis | serratia_spp. | 3e-5 |
| bacteroides_fragilis | p_stuartii | 3e-5 |
| bacteroides_fragilis | pseudomonas_aeruginosa | 3e-5 |
| bacteroides_fragilis | stenotrophomonas_maltophilia | 3e-5 |
| bacteroides_fragilis | salmonella_enterica_serovar_typhi | 3e-5 |
| bacteroides_fragilis | salmonella_enterica_serovar_paratyphi_a | 3e-5 |
| bacteroides_fragilis | invasive_non-typhoidal_salmonella_spp. | 3e-5 |
| bacteroides_fragilis | shigella_spp. | 3e-5 |
| bacteroides_fragilis | vibrio_cholerae | 3e-5 |
| bacteroides_fragilis | clostridioides_difficile | 0.001 |
| bacteroides_fragilis | enterobacter_cloacae | 3e-5 |
| bacteroides_fragilis | yersinia_enterocolitica | 3e-5 |
| bacteroides_fragilis | burkholderia_cepacia_complex | 3e-5 |
| enterobacter_cloacae | acinetobacter_baumannii | 1e-4 |
| enterobacter_cloacae | citrobacter_spp. | 0.001 |
| enterobacter_cloacae | enterobacter_spp. | 0.001 |
| enterobacter_cloacae | escherichia_coli | 0.001 |
| enterobacter_cloacae | klebsiella_pneumoniae | 0.001 |
| enterobacter_cloacae | morganella_spp. | 0.001 |
| enterobacter_cloacae | proteus_spp. | 0.001 |
| enterobacter_cloacae | serratia_spp. | 0.001 |
| enterobacter_cloacae | p_stuartii | 0.001 |
| enterobacter_cloacae | pseudomonas_aeruginosa | 1e-4 |
| enterobacter_cloacae | stenotrophomonas_maltophilia | 1e-4 |
| enterobacter_cloacae | salmonella_enterica_serovar_typhi | 0.001 |
| enterobacter_cloacae | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| enterobacter_cloacae | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| enterobacter_cloacae | shigella_spp. | 0.001 |
| enterobacter_cloacae | neisseria_gonorrhoeae | 3e-6 |
| enterobacter_cloacae | haemophilus_influenzae | 3e-6 |
| enterobacter_cloacae | chlamydia_trachomatis | 3e-6 |
| enterobacter_cloacae | mycoplasma_genitalium | 3e-6 |
| enterobacter_cloacae | vibrio_cholerae | 1e-4 |
| enterobacter_cloacae | neisseria_meningitidis | 3e-6 |
| enterobacter_cloacae | clostridioides_difficile | 3e-5 |
| enterobacter_cloacae | bacteroides_fragilis | 3e-5 |
| enterobacter_cloacae | yersinia_enterocolitica | 0.001 |
| enterobacter_cloacae | moraxella_catarrhalis | 3e-6 |
| enterobacter_cloacae | bordetella_pertussis | 3e-6 |
| enterobacter_cloacae | mycoplasma_pneumoniae | 3e-6 |
| enterobacter_cloacae | legionella_pneumophila | 3e-6 |
| enterobacter_cloacae | burkholderia_cepacia_complex | 1e-4 |
| yersinia_enterocolitica | acinetobacter_baumannii | 1e-4 |
| yersinia_enterocolitica | citrobacter_spp. | 0.001 |
| yersinia_enterocolitica | enterobacter_spp. | 0.001 |
| yersinia_enterocolitica | escherichia_coli | 0.001 |
| yersinia_enterocolitica | klebsiella_pneumoniae | 0.001 |
| yersinia_enterocolitica | morganella_spp. | 0.001 |
| yersinia_enterocolitica | proteus_spp. | 0.001 |
| yersinia_enterocolitica | serratia_spp. | 0.001 |
| yersinia_enterocolitica | p_stuartii | 0.001 |
| yersinia_enterocolitica | pseudomonas_aeruginosa | 1e-4 |
| yersinia_enterocolitica | stenotrophomonas_maltophilia | 1e-4 |
| yersinia_enterocolitica | salmonella_enterica_serovar_typhi | 0.001 |
| yersinia_enterocolitica | salmonella_enterica_serovar_paratyphi_a | 0.001 |
| yersinia_enterocolitica | invasive_non-typhoidal_salmonella_spp. | 0.001 |
| yersinia_enterocolitica | shigella_spp. | 0.001 |
| yersinia_enterocolitica | neisseria_gonorrhoeae | 3e-6 |
| yersinia_enterocolitica | haemophilus_influenzae | 3e-6 |
| yersinia_enterocolitica | chlamydia_trachomatis | 3e-6 |
| yersinia_enterocolitica | mycoplasma_genitalium | 3e-6 |
| yersinia_enterocolitica | vibrio_cholerae | 1e-4 |
| yersinia_enterocolitica | neisseria_meningitidis | 3e-6 |
| yersinia_enterocolitica | clostridioides_difficile | 3e-5 |
| yersinia_enterocolitica | bacteroides_fragilis | 3e-5 |
| yersinia_enterocolitica | enterobacter_cloacae | 0.001 |
| yersinia_enterocolitica | moraxella_catarrhalis | 3e-6 |
| yersinia_enterocolitica | bordetella_pertussis | 3e-6 |
| yersinia_enterocolitica | mycoplasma_pneumoniae | 3e-6 |
| yersinia_enterocolitica | legionella_pneumophila | 3e-6 |
| yersinia_enterocolitica | burkholderia_cepacia_complex | 1e-4 |
| moraxella_catarrhalis | acinetobacter_baumannii | 3e-6 |
| moraxella_catarrhalis | citrobacter_spp. | 3e-6 |
| moraxella_catarrhalis | enterobacter_spp. | 3e-6 |
| moraxella_catarrhalis | escherichia_coli | 3e-6 |
| moraxella_catarrhalis | klebsiella_pneumoniae | 3e-6 |
| moraxella_catarrhalis | morganella_spp. | 3e-6 |
| moraxella_catarrhalis | proteus_spp. | 3e-6 |
| moraxella_catarrhalis | serratia_spp. | 3e-6 |
| moraxella_catarrhalis | p_stuartii | 3e-6 |
| moraxella_catarrhalis | pseudomonas_aeruginosa | 3e-6 |
| moraxella_catarrhalis | stenotrophomonas_maltophilia | 3e-6 |
| moraxella_catarrhalis | salmonella_enterica_serovar_typhi | 3e-6 |
| moraxella_catarrhalis | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| moraxella_catarrhalis | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| moraxella_catarrhalis | shigella_spp. | 3e-6 |
| moraxella_catarrhalis | neisseria_gonorrhoeae | 0.001 |
| moraxella_catarrhalis | haemophilus_influenzae | 0.001 |
| moraxella_catarrhalis | chlamydia_trachomatis | 0.001 |
| moraxella_catarrhalis | mycoplasma_genitalium | 0.001 |
| moraxella_catarrhalis | vibrio_cholerae | 3e-6 |
| moraxella_catarrhalis | neisseria_meningitidis | 0.001 |
| moraxella_catarrhalis | enterobacter_cloacae | 3e-6 |
| moraxella_catarrhalis | yersinia_enterocolitica | 3e-6 |
| moraxella_catarrhalis | bordetella_pertussis | 0.001 |
| moraxella_catarrhalis | mycoplasma_pneumoniae | 0.001 |
| moraxella_catarrhalis | legionella_pneumophila | 0.001 |
| moraxella_catarrhalis | burkholderia_cepacia_complex | 3e-6 |
| bordetella_pertussis | acinetobacter_baumannii | 3e-6 |
| bordetella_pertussis | citrobacter_spp. | 3e-6 |
| bordetella_pertussis | enterobacter_spp. | 3e-6 |
| bordetella_pertussis | escherichia_coli | 3e-6 |
| bordetella_pertussis | klebsiella_pneumoniae | 3e-6 |
| bordetella_pertussis | morganella_spp. | 3e-6 |
| bordetella_pertussis | proteus_spp. | 3e-6 |
| bordetella_pertussis | serratia_spp. | 3e-6 |
| bordetella_pertussis | p_stuartii | 3e-6 |
| bordetella_pertussis | pseudomonas_aeruginosa | 3e-6 |
| bordetella_pertussis | stenotrophomonas_maltophilia | 3e-6 |
| bordetella_pertussis | salmonella_enterica_serovar_typhi | 3e-6 |
| bordetella_pertussis | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| bordetella_pertussis | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| bordetella_pertussis | shigella_spp. | 3e-6 |
| bordetella_pertussis | neisseria_gonorrhoeae | 0.001 |
| bordetella_pertussis | haemophilus_influenzae | 0.001 |
| bordetella_pertussis | chlamydia_trachomatis | 0.001 |
| bordetella_pertussis | mycoplasma_genitalium | 0.001 |
| bordetella_pertussis | vibrio_cholerae | 3e-6 |
| bordetella_pertussis | neisseria_meningitidis | 0.001 |
| bordetella_pertussis | enterobacter_cloacae | 3e-6 |
| bordetella_pertussis | yersinia_enterocolitica | 3e-6 |
| bordetella_pertussis | moraxella_catarrhalis | 0.001 |
| bordetella_pertussis | mycoplasma_pneumoniae | 0.001 |
| bordetella_pertussis | legionella_pneumophila | 0.001 |
| bordetella_pertussis | burkholderia_cepacia_complex | 3e-6 |
| mycoplasma_pneumoniae | acinetobacter_baumannii | 3e-6 |
| mycoplasma_pneumoniae | citrobacter_spp. | 3e-6 |
| mycoplasma_pneumoniae | enterobacter_spp. | 3e-6 |
| mycoplasma_pneumoniae | escherichia_coli | 3e-6 |
| mycoplasma_pneumoniae | klebsiella_pneumoniae | 3e-6 |
| mycoplasma_pneumoniae | morganella_spp. | 3e-6 |
| mycoplasma_pneumoniae | proteus_spp. | 3e-6 |
| mycoplasma_pneumoniae | serratia_spp. | 3e-6 |
| mycoplasma_pneumoniae | p_stuartii | 3e-6 |
| mycoplasma_pneumoniae | pseudomonas_aeruginosa | 3e-6 |
| mycoplasma_pneumoniae | stenotrophomonas_maltophilia | 3e-6 |
| mycoplasma_pneumoniae | salmonella_enterica_serovar_typhi | 3e-6 |
| mycoplasma_pneumoniae | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| mycoplasma_pneumoniae | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| mycoplasma_pneumoniae | shigella_spp. | 3e-6 |
| mycoplasma_pneumoniae | neisseria_gonorrhoeae | 0.001 |
| mycoplasma_pneumoniae | haemophilus_influenzae | 0.001 |
| mycoplasma_pneumoniae | chlamydia_trachomatis | 0.001 |
| mycoplasma_pneumoniae | mycoplasma_genitalium | 0.001 |
| mycoplasma_pneumoniae | vibrio_cholerae | 3e-6 |
| mycoplasma_pneumoniae | neisseria_meningitidis | 0.001 |
| mycoplasma_pneumoniae | enterobacter_cloacae | 3e-6 |
| mycoplasma_pneumoniae | yersinia_enterocolitica | 3e-6 |
| mycoplasma_pneumoniae | moraxella_catarrhalis | 0.001 |
| mycoplasma_pneumoniae | bordetella_pertussis | 0.001 |
| mycoplasma_pneumoniae | legionella_pneumophila | 0.001 |
| mycoplasma_pneumoniae | burkholderia_cepacia_complex | 3e-6 |
| legionella_pneumophila | acinetobacter_baumannii | 3e-6 |
| legionella_pneumophila | citrobacter_spp. | 3e-6 |
| legionella_pneumophila | enterobacter_spp. | 3e-6 |
| legionella_pneumophila | escherichia_coli | 3e-6 |
| legionella_pneumophila | klebsiella_pneumoniae | 3e-6 |
| legionella_pneumophila | morganella_spp. | 3e-6 |
| legionella_pneumophila | proteus_spp. | 3e-6 |
| legionella_pneumophila | serratia_spp. | 3e-6 |
| legionella_pneumophila | p_stuartii | 3e-6 |
| legionella_pneumophila | pseudomonas_aeruginosa | 3e-6 |
| legionella_pneumophila | stenotrophomonas_maltophilia | 3e-6 |
| legionella_pneumophila | salmonella_enterica_serovar_typhi | 3e-6 |
| legionella_pneumophila | salmonella_enterica_serovar_paratyphi_a | 3e-6 |
| legionella_pneumophila | invasive_non-typhoidal_salmonella_spp. | 3e-6 |
| legionella_pneumophila | shigella_spp. | 3e-6 |
| legionella_pneumophila | neisseria_gonorrhoeae | 0.001 |
| legionella_pneumophila | haemophilus_influenzae | 0.001 |
| legionella_pneumophila | chlamydia_trachomatis | 0.001 |
| legionella_pneumophila | mycoplasma_genitalium | 0.001 |
| legionella_pneumophila | vibrio_cholerae | 3e-6 |
| legionella_pneumophila | neisseria_meningitidis | 0.001 |
| legionella_pneumophila | enterobacter_cloacae | 3e-6 |
| legionella_pneumophila | yersinia_enterocolitica | 3e-6 |
| legionella_pneumophila | moraxella_catarrhalis | 0.001 |
| legionella_pneumophila | bordetella_pertussis | 0.001 |
| legionella_pneumophila | mycoplasma_pneumoniae | 0.001 |
| legionella_pneumophila | burkholderia_cepacia_complex | 3e-6 |
| burkholderia_cepacia_complex | acinetobacter_baumannii | 0.001 |
| burkholderia_cepacia_complex | citrobacter_spp. | 1e-4 |
| burkholderia_cepacia_complex | enterobacter_spp. | 1e-4 |
| burkholderia_cepacia_complex | escherichia_coli | 1e-4 |
| burkholderia_cepacia_complex | klebsiella_pneumoniae | 1e-4 |
| burkholderia_cepacia_complex | morganella_spp. | 1e-4 |
| burkholderia_cepacia_complex | proteus_spp. | 1e-4 |
| burkholderia_cepacia_complex | serratia_spp. | 1e-4 |
| burkholderia_cepacia_complex | p_stuartii | 1e-4 |
| burkholderia_cepacia_complex | pseudomonas_aeruginosa | 0.001 |
| burkholderia_cepacia_complex | stenotrophomonas_maltophilia | 0.001 |
| burkholderia_cepacia_complex | salmonella_enterica_serovar_typhi | 1e-4 |
| burkholderia_cepacia_complex | salmonella_enterica_serovar_paratyphi_a | 1e-4 |
| burkholderia_cepacia_complex | invasive_non-typhoidal_salmonella_spp. | 1e-4 |
| burkholderia_cepacia_complex | shigella_spp. | 1e-4 |
| burkholderia_cepacia_complex | neisseria_gonorrhoeae | 3e-6 |
| burkholderia_cepacia_complex | haemophilus_influenzae | 3e-6 |
| burkholderia_cepacia_complex | chlamydia_trachomatis | 3e-6 |
| burkholderia_cepacia_complex | mycoplasma_genitalium | 3e-6 |
| burkholderia_cepacia_complex | vibrio_cholerae | 1e-4 |
| burkholderia_cepacia_complex | neisseria_meningitidis | 3e-6 |
| burkholderia_cepacia_complex | clostridioides_difficile | 3e-5 |
| burkholderia_cepacia_complex | bacteroides_fragilis | 3e-5 |
| burkholderia_cepacia_complex | enterobacter_cloacae | 1e-4 |
| burkholderia_cepacia_complex | yersinia_enterocolitica | 1e-4 |
| burkholderia_cepacia_complex | moraxella_catarrhalis | 3e-6 |
| burkholderia_cepacia_complex | bordetella_pertussis | 3e-6 |
| burkholderia_cepacia_complex | mycoplasma_pneumoniae | 3e-6 |
| burkholderia_cepacia_complex | legionella_pneumophila | 3e-6 |

## Appendix C — Output Specification

<a name="appendix-c-output-specification"></a>

Read the [Full reporting reference](../../docs/v3_full_output_reporting_reference.md) and the [ordered field mapping](../../docs/v1_current_v3_full_field_mapping.tsv) for the definitions, units and observation boundaries of individual columns. The schema describes the layout. To identify an actual result, retain the model revision, recorded inputs, run ID, simulated period and any reference datasets used by the reader.



### C.1 Output File

The default Job Runner workflow publishes the following files, where `<id>` identifies the run.

```
simulation_summary_<id>.csv
regional_resistance_<id>.csv
run_manifest_<id>.json
amr-v3-effective-config_<id>.json
```

The main CSV becomes available in **Running** after transfer and verification. For [standalone analysis](../../README.md#reports-from-a-job-runner-raw-zip), keep the complete raw ZIP and its matching Git commit. The manifest identifies the producer. The matching field mapping distinguishes measured values from compatibility placeholders. The companion CSV provides regional resistance observations. For a direct V3 run, `--config` and `--settings` derive filenames from the run ID. Only the explicit-flag Full command requires `--output`.

For standalone runs with committed inputs, keep `amr-config_<id>.toml` alongside the output. A run with an override records `amr-run-settings_<id>.json` instead. Use the manifest to identify the actual filenames, selected outputs, effective seed and worker count for a particular run.



### C.2 Row Structure

Each row represents one completed model step. `time_step` starts at zero. `time_in_years` reports elapsed model time (`time_step / 365.0`) to three decimal places. Use the integer step to select exact calendar boundaries.

V3 Full retains every requested step. A day-zero run of 35,040 steps therefore has 35,040 data rows. The default 2022–2025 calibration window selects steps 33,580 through 35,039 inclusive. The earlier V1 Full export retained only those 1,460 rows for the same horizon. V3 does not insert missing days as zero rows.

A row combines D01 pre-rule stocks, daily transition flows, D21 post-rule stocks, D22 deterministic owner reduction, D23 deferred publication/backpatches, and D24 rolling-window derivation. The exact boundary and multiplicity are field-specific; “one row per day” does not make every field a post-rule distinct-person count.

For the current compatible adapter, a row is identified within its artifact by `simulation_summary_schema_version`, `policy_option`, `run_id`, and `time_step`. The native Full adapter emits schema version 7 and policy option 0, with one run identifier for the artifact. `policy_option` is therefore a reported identity field on this route, not evidence that multiple policy histories occur in one file or that policy-comparison functionality has been validated. A run identifier distinguishes the declared output identity only when interpreted with the separate source/configuration record described above.



### C.3 Column Categories



The compatibility surface starts with 89 base columns (including `diagnostic_cascade_collection_enabled`), followed by families S02-S98 and the regional-resistance collection flag and block. It contains scalar integer and floating cells plus 32 semicolon-delimited 42-bacterium vector cells. Its main semantic classes are:

| Class | Examples | Reporting unit |
|---|---|---|
| Identity | `time_step`, `simulation_summary_schema_version`, `policy_option`, `run_id`, `time_in_years` | run/row identity |
| Living stocks | population, hospital, infection, carriage, sepsis, treatment, age, region | field-specific distinct people or person-bacterium/drug memberships |
| Daily flows | acquisitions, treatment starts/stops, testing stages, resolutions, deaths | field-specific people, records, accepted events, or courses during the row's step |
| Context planes | carrier/community/hospital, syndrome, age, region, treatment context | counts at the mapping record's frozen observation boundary |
| Activity/resistance/MIC | applied/potential activity, positive counts, any-R sums, MIC sums, mechanism counts | raw counts or sums; `*_sum` fields are not implicit means |
| Rolling windows | acquisition and cause-specific death `*_past_year` fields | current retained row plus at most 364 prior retained rows |

Mortality cause totals are mutually exclusive daily person flows. In schema 7, the sepsis and non-sepsis infection cells in regional and region-by-age death partitions use the headline model-contributor scope; background and toxicity cells retain their broad cause scope. Thus those two regional infection-cause sums reconcile with the corresponding S98 headline counts, rather than with every broadly attributed infection death. Organism, syndrome, acquisition-context and similar death planes are contextual attributions and can contain multiple cells for one person when more than one active infection record qualifies. They must not be summed as a distinct-person total; §10 and the reporting reference describe the accounting boundary.

The only ratio family is S89, the 30 region-by-age proportions. Its denominator is the living population of the corresponding region across the five age groups. An empty region emits `0.000000`; otherwise values use six decimal places. Other rates or means must be derived downstream with an explicit denominator.



**30-day case fatality (Figure 15).** For each of the 23 resistance groups in
[WHO BPPL 2024, Annex 2, Table A2.1](https://iris.who.int/bitstream/handle/10665/376776/9789240093461-eng.pdf#page=43),
V3 records two groups of newly acquired episodes. The resistant group has
a stored resistance value above 0.001 for the specified marker drug at
acquisition. The susceptible group contains the remaining episodes.
These are model proxies. They use the underlying profile independently of
diagnostic testing and the single serious-resistance marker in Section 5.4.

For each group the percentage is 100 times the number of episodes followed by
death from any cause within 30 days divided by the number of eligible episodes.
The main CSV records both counts 30 days after acquisition. Deaths after clearance
still count. The last 30 acquisition days of 2025 have incomplete follow-up and
are excluded. A person with several infections can contribute several episodes.
An episode with two relevant drugs enters each comparison independently.
The relative risk divides the resistant percentage by the susceptible percentage.
It is unadjusted for age, severity, infection site and other differences between
groups. WHO combines 30-day and in-hospital mortality evidence, so its bands
provide context for the resistant group. See the [reporting rules](../../docs/v3_full_output_reporting_reference.md#30-day-case-fatality).

### C.4 Total Column Count

The V3 main CSV layout is schema version 7 with exactly **64,796 columns** and header-line SHA-256 `8d61b26aff815230dd34ec9e6c9aa87411c8545c2e84b7b254c3d625f0965a36`. Expanding all semicolon vectors yields **66,108 numeric elements**. The exact ordered header fixture and current per-column field mapping, linked from the reporting reference, are the column authority. The July schema-1 fixture is historical evidence and does not select the production writer.

Every retained row has every column. There is no blank, `NA`, null, or sentinel cell. Non-finite floats fail the write. The diagnostic and regional collection flags are 1 for every production Full row; missing or misaligned required data fail the write instead of becoming zeros. The V1 `Full` comparison at `775ab76` defines 4,495 fixed-zero columns; V3 intentionally populates 210 of them (S03 and S35-S38) because that projection suppresses real counters. The native writer therefore emits 60,511 populated or derived columns and 4,285 fixed compatibility zeros. A compatibility zero, an observed numeric zero, and S89's defined empty-denominator zero have different meanings. Regional resistance uses a bounded streamed merge, post-rule active records classified by home region, and the same reporting grid as the global and care-setting resistance fields. The reporting projection does not alter native model resistance state.

**Reading the compatibility columns.** An internal event can affect the trajectory even when its historical CSV column is fixed at zero. For example, the count of drugs currently used by a person enters the prescribing rules, but the B27 columns for one, two or three or more drugs are placeholders. Similarly, the follow-up store tracks the drug-use check described in Appendix D even though the S71–S80 block is unmeasured. Check the [field classifications](../../docs/v3_full_output_reporting_reference.md#zeros-missingness-and-deliberate-differences) before interpreting a zero.



### C.5 Infection Journey Logs

Individual `infection_journeys/` files belong to the legacy V1 logging option. A V3 base run produces aggregate daily files. Those rows cannot reconstruct an individual infection history.

---

*Appendix B lists selected configuration defaults. The [complete file](../../inputs/amr-config.toml) holds all declared values, including the read-only historical entries in section 13. Some symbols in the text describe derived quantities and have no independent parameter key. Use the revision and effective settings recorded with each run.*

---

## Appendix D — Individual-level variable dictionary

### D.1 Reading the dictionary

To follow one person through a day, start with [the update rules](#d3-daily-update-rules). To look up a name from the earlier model, use [the V1 cross-reference](#d4-finding-a-v1-variable-in-v3). The tables below describe the ordinary V3 baseline. A worker owns a subset of people and stores their attributes in columns. Clinical records can be created, moved and removed independently. A position in an infection table is therefore a poor identifier for following someone over time.

- **Indices.** `p` identifies a person within a worker, `b` an organism, `d` a drug and `m` a mechanism. The dictionary describes each repeated group once. A row for a person and organism can have several drug values.
- **Storage.** `u8`, `u16`, `u32` and `u64` are unsigned integers of the indicated bit width. `i8` and `i32` are signed integers. `f64` is a floating-point value. A mask is an integer whose bits record membership. A profile identifier refers to a shared set of values.
- **Time.** A step is one day. Day 0 is a valid date. An absent record, a missing date, a zero measurement and an output column reserved for compatibility have different meanings. A field is meaningful only while its record is valid. The tables name the usual missing markers where these distinguish states.
- **Measurements.** A daily observation can outlive the person or episode from which it came. An output-only record cannot affect a later decision. See [Appendix C](#appendix-c-output-specification) for the aggregate file and [the field mapping](../../docs/v1_current_v3_full_field_mapping.tsv) for units and observation times.

**Example.** If a person's only infection falls to a small positive level at or below `INFECTION_EPS`, they can have one owned infection record, zero clinically active infections and one sepsis flag at the end of that step. At the next hospital assessment the flag still matters. It clears before the next onset and mortality decisions if the episode is still fading. A later rebound uses the same record. It does not add a new acquisition.

### D.2 State and observations

#### Person, time and location

The [worker's person columns](../../src/engine_v3/genotype_epoch.rs), [initial population](../../src/engine_v3/demography.rs), [life events](../../src/engine_v3/lifecycle.rs) and [care records](../../src/engine_v3/care.rs) jointly describe each person.

| Quantity and V3 name | Representation | Initialisation and subsequent changes |
|---|---|---|
| Identity, `global_start` plus local index | `usize` global position, local links generally `u32` | Assigned by the population partition. The same local index on a different worker identifies a different person. No individual identifier is exported in the daily summary. |
| Age, `age_days_at_anchor_by_person` and `age_anchor_day` | Signed `i32` days and optional `u64` epoch | Initial age is sampled jointly with region. The worker derives age from the anchor and elapsed days. Negative initial ages schedule future births. |
| Age transitions, `AgeTransitionScheduler` | Next threshold and due day per person | Contexts are refreshed at the relevant boundaries. The clinical and reporting age bands differ (§2.2). |
| Life state, `alive_by_person` | `u8` flag | Initially true for those already born. Birth activates a person and death removes them from the live population. A false flag alone does not distinguish an unborn person from someone who died. |
| Death day and cause, `death_day_by_person`, `death_cause_by_person` | `u32` day and `u8` cause | Initially `u32::MAX` and 0. Only one cause is assigned. The model records the context before removing the person's live episodes. |
| Sex at birth, `male_by_person` | `u8` flag | Sampled once with equal probabilities. A fixed input to background mortality. |
| Reported allergy, `perceived_penicillin_allergy_by_person` | `u8` flag | Sampled once with probability 0.08. The drug selector applies the allergy exclusion. |
| Residence, `region_living_by_person` | `u8` region code | Sampled at initialisation. Remains the home region when the person travels. |
| Location, `TravelPopulation.current_region` and `return_due_day` | Region code and `u32` day | The home marker resolves to residence. A trip changes the effective region until return. Elapsed visit time follows from the schedule. |
| Admission, `hospitalized_at_activation_by_person` and `CarePopulation.hospitalized_by_person` | Initial designation and current `u8` membership | The initial designation uses probability 0.00005. Later admission or discharge changes current membership. A new admission records its day. |
| Length of stay, `admission_day_by_person`, `discharge_eligible_by_person`, `discharge_due_day_by_person` | Two `u32` dates and a flag | Eligibility determines whether a scheduled discharge can occur. A change can invalidate a pending date. Day 30 is a fallback for eligible patients (§2.4). |
| Immune state, `immunodeficient_by_person` and `ImmunodeficiencyScheduler` | `u8` state and scheduled transition | Starts in the none, temporary or chronic category. The scheduler uses onset rates when unaffected and the corresponding recovery rate otherwise. See §2.3. |
| Vaccination, `AcquisitionPopulation.vaccinated` | Bit for each person and organism | The birth-cohort rule sets protection once for eligible organisms. There is no subsequent waning. |
| Acquisition context, `AcquisitionPopulation.context` | Effective region, age bucket and hospital flag | Refreshed when host circumstances change. Residence and current location have different roles in the rules. |

#### Infection and clinical state

An [infection index](../../src/engine_v3/person_infection.rs) links each person to records in the organism-specific `InfectionSlab`. In a production run these records are absent at initialisation. The same person can own records for several different organisms.

| Quantity and V3 name | Representation | Initialisation and subsequent changes |
|---|---|---|
| Episode identity, `person`, `person_link` and `stream` | Local person and link (`u32`), random stream key (`u64`) | Assigned at acceptance. Moving a record updates the link. The record ends on physical resolution or death. |
| Onset and activity timing, `resistance_activity_eligible_day` | `u32` day | Set to the day after acquisition for ordinary D16 activity. The start date can be recovered from this boundary. The follow-up store also retains a start date. |
| Infection level, `level` | `f64` model units | Starts at the organism's initial level. A positive value owns the pair. A value strictly above 0.001 also qualifies as active. See §4.2. |
| Clinical presentation, `syndrome` | `u8` category | The engine samples a syndrome on acceptance. A visible syndrome for prescribing also requires an active symptomatic infection. Zero is a technical or background value. |
| Growth and clearance, `baseline_change`, `clearance_base_log_odds` | `f64` per-step change and log-odds | Set on acquisition and refreshed for changes in relevant host context. Duration, level and treatment enter later calculations. |
| Time in episode, `clearance_duration_days` | `u16` days | Starts at zero and advances with the episode. Separate from time on treatment and time with sepsis. |
| Episode flags, `clinical_flags` | Eight bits in one `u8` | Includes symptomatic, severe symptomatic, septic, serious resistance reported, AST ready, acquired in hospital, any resistance and carrier status. The acquisition setting stays fixed when care changes. |
| Positive records, `active_infections_by_person` | `u8` count | Includes every occupied positive episode, including fading records. |
| Above-threshold records, `active_above_eps_infections_by_person` | `u8` count | Includes all organisms strictly above the threshold. Used for discharge and the sole-active-infection check in §4.3. |
| Reporting count, `active_clinical_infections_by_person` | `u8` count | Applies the general clinical reporting scope, which excludes *H. pylori*. It cannot substitute for either count above. |
| Symptoms and severity, `symptomatic_infections_by_person` and `severe_symptomatic_infections_by_person` | `u8` counts | Track the corresponding memberships across infections. Symptoms can first appear at the level update. Fading removes active symptom membership. |
| Sepsis, `sepsis_duration_days` and `sepsis_infections_by_person` | `u16` days per record and `u8` count per person | Onset starts the duration at zero. Persistent sepsis advances it. Recovery clears the flag and decrements the count. A new transition from no sepsis to any sepsis starts a person episode. |
| Delayed flag clearing, `pending_lingering_sepsis_clears` | List of person–organism keys | A positive down-crossing can queue a sepsis flag for the next onset stage. The worker checks the record again before clearing it. |
| Identification, `diagnostic_slot` and `identified_infections_by_person` | `u32` slot, `u8` count | No slot initially (`u32::MAX`). Identification allocates one. Loss of active status releases it. |
| AST order and panel, `DiagnosticStore.initiated_day`, `result_profile`, `result_error_mask` | `u32` day, profile ID and `u64` drug mask | The slot starts without an order date or valid result. A request sets the date. Completion stores the profile at testing and reporting errors. A valid panel may have no positive result. |
| Serious reported resistance, `serious_resistance_infections_by_person` | `u8` count | Maintained from the reported marker result. The marker observation at acquisition is a separate event (§5.4). |

#### Treatment, toxicity and follow-up

The [treatment store](../../src/engine_v3/treatment.rs) retains history by person and drug. Treatment response and restart tracking belong to individual infection records. A course is person-wide and can affect several infections.

| Quantity and V3 name | Representation | Initialisation and subsequent changes |
|---|---|---|
| Course membership, `current_mask_by_person` | `u64` drug mask | No current drugs initially. Starting or stopping changes membership. Counting set bits gives the number of current drugs. |
| Residual exposure, `active_mask_by_person` and `record_level` | Drug mask and `f64` level | Active records include current courses and residual levels. Current drugs are refilled during the daily update. A stopped drug can retain a decaying level. |
| Start history, `record_current_start_day` and `record_last_start_day` | `u32` dates, missing marker `u32::MAX` | A start or refresh updates both dates. Stopping clears the current date while the last date survives. A recorded last start indicates past use. |
| Course context, `record_context` | Optional `TreatmentUseContext` | Captured for reporting at a new start. A refresh retains the original course context even if more information has arrived. |
| Discharge restriction, `discharge_blocking_drugs_by_person` | `u8` indicator | Tracks whether any current drug blocks discharge. A drug that can trigger admission need not block discharge. |
| Response reference, `level_at_treatment_start` and `days_on_treatment` | `f64` level, `i32` days | The untracked markers are `NaN` and −1. A successful regimen action records each existing infection's own level and resets its clock. |
| Response and assessment, `response_multiplier` and `treatment_failure_assessed` | `f64` multiplier and `u8` flag | The response multiplier scales treatment effect. The assessment flag limits each tracked interval to one failure assessment. |
| Failure memory, `TreatmentFailureHistory.entry_bacteria` and `entry_day` | Sparse organism and day | A failure records its date by person and organism. History can survive clearance. The selector checks both the memory window and current activity of that organism. |
| Restart observation, `drug_stopped_with_infection_day`, `level_at_drug_cessation`, `stopped_drug`, `restart_window_assessed` | `i32` day, `f64` level, drug code and flag | No pending stop initially. Missing day, level and drug use `i32::MIN`, `NaN` and `u8::MAX`. A qualifying cessation starts a single assessment opportunity (§6.2). |
| Treatment effect, `antibiotic_effect` | `f64` per infection | Recomputed at the activity stage. The later level calculation uses the episode response and previous level. Reporting has its own observation thresholds. |
| Toxicity, `record_toxicity_reservoir` and `record_toxicity_anchor_day` | `f64` cumulative hazard and `u32` day | Each contribution decays from its reference day. Current exposure adds to the reservoir. The person-level aggregate feeds the toxicity decision. |
| Toxicity avoidance, `record_toxicity_stop_day` and `toxicity_avoid_mask_by_person` | Day and drug mask | A toxicity stop records the drug and starts the configured avoidance interval. Expiry removes the temporary penalty. |
| Follow-up, `PostInfectionEvaluationStore` | Person–organism record, `u32` start day and `i8` result | A new start replaces the pair's pending follow-up. At the scheduled delay, the observer checks for a drug start or refresh since infection onset for a surviving person. The result is −1 pending, 0 no, 1 yes. See [post_infection.rs](../../src/engine_v3/post_infection.rs). |

#### Carriage and profile state

The [carriage store](../../src/engine_v3/microbiome_store.rs) and [infection and carriage profiles](../../src/engine_v3/genotype.rs) share identifiers across equal profiles. The state for one infection is separate from the library sampled across people.

| Quantity and V3 name | Representation | Initialisation and subsequent changes |
|---|---|---|
| Carriage, `DenseMicrobiomeStore.contains` and `microbiome_present` | Occupancy and a person–organism bit | Initially absent. Acquisition sets the membership and clearance removes it. Inspect occupancy before reading a record. An empty mechanism set can still represent carriage. |
| Availability for acquisition, `infection_present` and `microbiome_acquisition_blocked` | Two person–organism bit matrices | A positive infection blocks another infection of the same organism. Carriage acquisition is blocked by existing carriage or a positive infection. |
| Carriage start, `acquired_day` | Logical `u32` day | Set at acquisition. Day zero is valid. For an occupied record the missing marker is `u32::MAX`. The compact layout can encode it as `u16::MAX`. A cleared pair has no logical date. |
| Disruption, `AcquisitionPopulation.disruption` | `f64` by person | The production cohort begins without drug exposure. Daily drug inputs and decay update the reservoir. This state can persist after a course stops. |
| Carriage event schedules, `microbiome_clearance_wheel` and `microbiome_resistance_wheel` | Due events by person and organism | Store future work. A changed context can invalidate an event. Ordinary updates pause during infection and resume after retirement without restarting the carriage date. |
| Infection profile, `any_mask`, `majority_mask` and `profile` | Two `u64` sets and `GenotypeProfileId` | Created on acceptance. The majority set is a subset of the full set. The full set supplies drug-specific values. A change of majority alone can change the next circulating sample without changing current drug values. |
| Carriage profile, `mask_profile` | Packed state with mask and profile accessors | Read through the carriage store. Removing carriage does not erase the corresponding infection. |
| Drug-specific values, `ResistanceGenotypeTable` and `CanonicalMicrobiomeGenotypeTable` | Shared drug values addressed by organism and profile | V3 resolves the values from the relevant profile. The reported quantities use the precision rules in Appendix C. A change of profile does not rewrite an already completed AST panel. |
| Opening profiles, `pre_rule_profile_observations` | Temporary records of region, bacterium, hospital flag and majority mask | Frozen at the opening of the day. Each worker contributes to the subsequent shared refresh. These are sampled observations, separate from an individual's persistent state. |
| Circulating profiles, archive and historical peaks | Shared state by region and organism, also by care setting for the library and archive | The [profile exchange](../../src/engine_v3/profile_reservoir.rs) keeps the current sample separate from historical records. Community peaks are regional. None of these structures identifies a specific source person for a new infection. |

#### Reporting state

The [clinical episode observer](../../src/engine_v3/clinical_episode.rs) tracks events for retained rows. These records explain why a count attributed to an earlier day can depend on a later observation. They do not feed back into care or treatment.

| Quantity and V3 name | Representation | Meaning at observation |
|---|---|---|
| Diagnostic episode, `DiagnosticEpisode` | Entry day, person, organism, flags and a `u8` set of recorded stages | The entry flag preserves the care setting. Identification, panel readiness, targeted start and effective targeted treatment are each recorded at most once. A later stage does not manufacture an earlier one. |
| Sepsis episode, `SepsisEpisode` | Onset day, person, organism and flags | The onset context is counted at entry. The open record tracks whether the first effective observation has already been counted. It does not retain a complete individual time series. |
| Treatment context at sepsis onset, `sepsis_onset_field` | Derived category | Uses current courses with priority for targeted, then empiric, then other or prophylactic use. No current course is a separate category. A later start cannot change the recorded onset context. |
| Effective therapy, `output_effective_drug_mask` | Optional `u64` mask on the infection record | The retained-output path records drugs meeting the applied-activity threshold of 0.5. A course can be present without meeting it. The efficacy observer uses the relevant current drug set. |
| First effective observation, `record_effective` | Delay category and recorded flag | Distinguishes effective at onset, later the same day, one day later, two to three days later and four or more days later. A terminal event without an effective observation is classified by recovery, death or censoring. |
| Earlier-row updates, `DailyClinicalEpisodePatch` | Origin day, field and count | Attribute diagnostic events to entry and sepsis context or outcomes to onset. At the horizon the observer closes unresolved episodes according to the censoring rules. |
| Reporting memberships, `CurrentStatePersonTracker` | Per-person counts and primary syndrome | [Current-state accounting](../../src/engine_v3/current_state.rs) updates totals when memberships change. Its output age bands are 0–5, 6–14, 15–49, 50–79 and 80+ years. |
| Classification tags, `schema6_classification_tags` | Sparse effective-region and hospital tags | Preserve opening classifications for the fields that require them when a person's location or care changes. Regional resistance instead uses residence. |
| Daily events and totals, `WorkerDailySummary` | Per-worker counters, combined by day | [Daily summaries](../../src/engine_v3/daily_summary.rs) record events and memberships at their defined boundaries. A sum of organism counts need not equal a count of people. |

### D.3 Daily update rules

The [worker loop](../../src/engine_v3/genotype_epoch.rs) coordinates these stages. Routine calculations can be scheduled or grouped. A daily probability describes the model's event law even when the engine avoids visiting each person separately every day. Rule names below are searchable in the linked source files.

#### Host and care

| Rule | Inputs and timing | Result and implementation |
|---|---|---|
| Entry, age and vaccination | Age at the anchor, day, residence, rollout and coverage (§2.1 and §3.1). | `progress_births` activates the scheduled cohort at the close of the day. `progress_birth_vaccinations` processes those due at the next opening. `refresh_person_host_context` updates clinical inputs when the context changes. |
| Immune transition | Current state selects an onset or recovery rate. The age band determines the type of a new episode. | [Lifecycle](../../src/engine_v3/lifecycle.rs), `immunodeficiency_transition_rate` and `chronic_probability`. The unaffected state's onset rate is the sum of the two configured onset rates. |
| Admission and discharge | Age, residence, symptoms, sepsis and reported marker result. Discharge also reads active infections and blocking treatments. | [Care](../../src/engine_v3/care.rs), `discharge_allowed` and `set_discharge_eligibility`. Later successful treatment actions can also cause admission. |
| Travel | Current hospital and travel status, residence and regional travel multiplier. | `progress_travel` updates location and scheduled return. Residence stays fixed. |
| Onset | Current active infections, organism, level, duration, age, syndrome, residence, immune state and care before today's treatment (§4.3). | `progress_sepsis_onset` checks pending clears first. It records organism onsets separately from the transition to any sepsis in a person. |

#### Treatment and survival

| Rule | Inputs and timing | Result and implementation |
|---|---|---|
| Ordinary cessation | Current start dates, positive infection records, baseline potency, current region and syndrome (§6.2). | `primary_cessation_infection` and `progress_treatment_cessation` select the applicable stopping probability per current course. Stopped courses may retain exposure. |
| Drug levels | Previous level, current start date, initial dose and half-life. | [Treatment](../../src/engine_v3/treatment.rs), `decay_and_refill`. Current courses refill to the initial level. Residual levels decay until dropped. |
| Response assessment | Tracked level, reference level, elapsed updates, organism and syndrome. | `progress_treatment_tracking` observes due records before a regimen change. `process_treatment_failure` can end treatment or attempt a forced switch. |
| Restart | Cessation baseline, current level, elapsed days, previous drug and current courses. | `process_treatment_restart` can prefer an eligible stopped drug. A successful forced action suppresses routine selection for that person that day. |
| Initiation and scoring | Current course count, available drugs, symptoms, identification, AST results, observed syndromes, immune state, care, allergy and recent history. | `initiation_probability` and `choose_drug` separate the start draw from candidate selection. Scores are temporary. `start_with_context` distinguishes a new course from a refresh. |
| Toxicity and disruption | Drug levels, toxicity inputs and decay, treatment history, host vulnerability and drug-specific disruption terms. | `progress_toxicity` updates the two reservoirs separately. Toxicity can stop treatment before mortality. |
| Death | Exposure to eligible acute causes, age and host context after treatment, background demographic risk (§10). | `progress_mortality` checks sepsis, toxicity, non-sepsis infection and background in order. The first accepted cause wins. [Mortality](../../src/engine_v3/mortality.rs) combines competing infection records at person level. |
| Sepsis recovery | Each surviving septic record, level, duration, age, hospital status, immune state and residence. | `progress_sepsis_recovery` clears recovered records' sepsis flags. The infection can remain active. The exposure snapshot is rebuilt for the remaining rules. |

#### Infection and observation

| Rule | Inputs and timing | Result and implementation |
|---|---|---|
| Candidate generation | Eligibility, effective region, age, hospital status, vaccination, carriage and calendar terms (§3). | [Acquisition](../../src/engine_v3/acquisition.rs), `infection_probability` and `microbiome_probability`. A candidate is distinct from an accepted episode. |
| Acceptance | Existing episode ownership, incoming profile, current drug courses and treatment activity. | `apply_acquisition_events_internal` checks prevention before sampling the syndrome and inserting a record. A prevented event contributes no acquisition. |
| Carriage | Occupancy, carriage age, disruption, treatment and episode ownership (§4.4). | `progress_microbiomes` and `resume_carriage_after_infection_episode` handle ordinary updates. `clear_carriage_after_drug_assisted_resolution` is a separate resolution event. |
| Activity and profile updates | Retained episode, current profile, drug exposure, syndrome and eligibility day (§4.2, §6 and §7). | `apply_activity` computes the episode effect. Active-observation thresholds determine which values contribute to the report. The exposure and effect denominators can differ on the acquisition day. |
| Identification and AST | Active symptom flag, infection age, service availability, host context and any existing order. | [Testing](../../src/engine_v3/testing.rs), `identification_eligible`, `result_due` and `result_value`. A completed result becomes available after the day's prescribing decisions. |
| Clearance, level and symptoms | Current level, duration, host-adjusted terms, immune-clearance outcome and treatment effect. | `progress_infections` applies the clinical updates in §4. A fall to a small positive level and physical retirement have different consequences. |
| Outcome observation | Surviving records after progression, stored output activity and active treatment. Deaths use the observation immediately before removal. | `observe_clinical_effective_therapy` and `reconcile_recovered_clinical_episodes` account for surviving episodes. `observe_clinical_death_day` handles death-day observations. |
| Later events and reporting | Updated compartment membership, scheduled follow-up, births and opening profile observations. | The worker processes §9, evaluates due follow-up, activates births and publishes its daily contributions. [Full output](../../src/engine_v3/full_output.rs) projects the combined observations to the schema described in Appendix C. |

### D.4 Finding a V1 variable in V3

The left column retains the names in [final V1 Appendix D](../MODEL_DESCRIPTION.md#appendix-d-individual-level-variable-dictionary), including temporary calculations. Use it to find a familiar variable, then consult [D.2](#d2-state-and-observations) for the V3 storage or [D.3](#d3-daily-update-rules) for the calculation. Several former fields now describe one observation or a quantity derived only when needed.

| Earlier name or calculation | V3 equivalent or interpretation |
|---|---|
| `id` | Global person position within the run. Local links can move. |
| `age` | Age in days derived from the anchor and the step. |
| `sex_at_birth`, `perceived_penicillin_allergy` | Two fixed per-person flags for sex and perceived allergy. |
| `region_living`, `region_cur_in`, `days_visiting` | Residence, travel destination and return schedule. |
| `hospital_status`, `days_hospitalized` | Hospital membership and admission day. Elapsed stay is derived. |
| `date_last_infected[b]`, `date_last_infected_keep[b]` | Episode timing is represented by the first eligible activity day and the separate follow-up start day. |
| `infectious_syndrome[b]`, `level[b]` | The syndrome and level columns of the current infection record. |
| `predicted_infection_risk[b]`, `clearance_hazard[b]`, `clearance_ready_day[b]` | Daily acquisition and clearance calculations use current context and the episode counter. There is no separate stored infection clearance-ready date. |
| `sepsis[b]`, `sepsis_onset_day[b]` | Sepsis flag and elapsed duration. The output observer also records the onset day. |
| `sepsis_episode_open[b]`, `sepsis_episode_context_at_onset[b]` | Membership of the open sepsis observer and an onset-context counter. |
| `sepsis_episode_best_activity_at_onset[b]`, `sepsis_episode_effective_at_onset[b]` | Effective-drug mask and current courses give the onset classification. The observer does not retain a continuous best-activity history. |
| `sepsis_episode_first_effective_day[b]`, `sepsis_episode_delay_bucket_recorded[b]` | The observer records a first-effective delay category once and marks it as recorded. |
| `sepsis_episode_region_at_onset[b]`, `sepsis_episode_hospitalized_at_onset[b]`, `sepsis_episode_age_group_at_onset[b]` | The V3 sepsis observer does not store these three separate onset demographics. Do not reconstruct them from later hospital or death records. |
| `diagnostic_cascade_open[b]`, `diagnostic_cascade_entry_time_step[b]`, `diagnostic_cascade_entry_hospitalized[b]` | Open diagnostic observer with entry day and entry care setting. |
| `diagnostic_cascade_bacterial_identification_recorded[b]`, `diagnostic_cascade_resistance_testing_recorded[b]`, `diagnostic_cascade_targeted_treatment_recorded[b]`, `diagnostic_cascade_effective_targeted_treatment_recorded[b]` | Four recorded-stage bits on the diagnostic episode. |
| `infection_prevented_by_drug[b]` | Prevention is a daily event. It does not create an infection record. |
| `presence_microbiome[b]`, `microbiome_disruption_level`, `date_microbiome_acquired[b]` | Carriage occupancy, person-level disruption and the logical acquisition date. |
| `microbiome_acquired_today[b]`, `microbiome_acquired_on_drug_today[b]`, `microbiome_cleared_today[b]`, `cleared_any_r_microbiome_categories[b][category]` | Carriage acquisition and clearance contribute daily observations. The V1 individual flags and category arrays are not a V3 event history. See the field mapping for fixed-zero categories. |
| `vaccination_status[b]` | Vaccination membership by person and bacterium. |
| `infection_has_caused_symptoms[b]` | A symptom flag on the owned infection, cleared on loss of clinical activity. |
| `test_identified_infection[b]`, `test_for_resistance[b]`, `resistance_test_initiated_day[b]` | Diagnostic slot, result-ready state and order day. Distinguish a request from a ready panel. |
| `cur_use_drug[d]`, `drug_use_context[d]`, `cur_level_drug[d]` | Current membership, optional course-start context and drug level. |
| `date_drug_initiated[d]`, `date_drug_initiated_keep[d]`, `ever_taken_drug[d]` | Current and retained last start dates. History can remain after exposure has decayed to zero. |
| `current_infection_related_death_risk`, `background_all_cause_mortality_rate` | Non-sepsis survival product and a separate background probability calculated when needed. |
| `infection_hospital_acquired[b]` | Hospital acquisition flag on the infection. It is independent of later changes in hospital membership. |
| `drug_toxicity_reservoir[d]`, `current_toxicity_hazard`, `mortality_risk_current_toxicity` | Drug-specific accumulated toxicity, the aggregate hazard and the daily vulnerability-adjusted probability. |
| `resistances[b][d].microbiome_r` | Derived from the occupied carriage profile. |
| `resistances[b][d].test_r` | A result profile and the error mask define the reported panel. |
| `resistances[b][d].activity_r` | Per-drug activity is calculated during the update. The episode keeps its aggregate effect and, when requested, an output mask. |
| `resistances[b][d].any_r` | Derived from the full infection profile. Reporting uses the declared observation precision. |
| `mechanism_any[b]`, `mechanism_majority[b]`, `mechanism_microbiome[b]` | The full infection mask, its majority subset and the occupied carriage mask. |
| `how_resistance_acquired[b][d]` | No complete per-person, per-drug source history is retained. Some events have direct aggregate observations. |
| `infection_resolution_this_timestep[b][resolution]` | Resolution and death accounting use separate event paths. Consult the field mapping before using a legacy column. |
| `day_7_since_last_infection_drug_used[b]` | Scheduled follow-up of starts since acquisition. The default delay is seven days. |
| `date_of_death`, `cause_of_death` | Person-level day and single assigned cause of death. |
| `immunodeficiency_type` | Three-state immune code and a scheduled next transition. |
| `bacteria_level_at_drug_start[b]`, `days_on_current_treatment[b]`, `treatment_failure_assessed[b]`, `drug_activity_response_multiplier[b]` | Per-record treatment reference, clock, assessment flag and response multiplier. |
| `drug_stopped_with_infection_day[b]`, `bacteria_level_at_drug_cessation[b]` | Cessation day and level on the tracked infection. |
| `bacteria_on_selection_day`, `drug_score_on_selection_day[d]` | Temporary selection context and candidate scores. No persistent selection-day table is kept for each person. |
| `stopped_drug_index[b]`, `restart_window_assessed[b]` | Stopped-drug identifier and restart assessment state. |
| `date_last_drug_failure[b]` | Sparse failure history retained across episodes. |
| `toxicity_stopped_drug_day[d]` | Per-drug toxicity stop date and timed avoidance mask. |
| `current_number_of_drugs` | Count of set bits in the current course mask. |
| `active_symptomatic_syndromes` | Distinct visible syndromes gathered for the decision. |
| `under_medical_care` | Care predicate evaluated separately before treatment for onset and after treatment for mortality. |
| `severe_symptomatic_infection`, `serious_resistance_test_positive` | Person-level counts of records meeting the severe symptom and reported marker conditions. |
| `immunodeficiency_transition_probability`, `hospitalization_probability`, `travel_probability` | Host transition, admission and travel calculations in the life event and care programs. |
| `sepsis_onset_probability[b]` | Onset calculation for one eligible infection (§4.3). |
| `antibiotic_initiation_probability`, `drug_cessation_probability[d]`, `drug_selection_score[d]` | Initiation, ordinary stopping and conditional drug selection (§6). |
| `toxicity_death_probability`, `background_death_probability`, `non_sepsis_infection_death_probability`, `sepsis_death_probability`, `sepsis_recovery_probability[b]` | Separate competing death probabilities (§10) and a recovery probability for each surviving septic infection (§4.3). |
| `microbiome_acquisition_probability[b]`, `local_profile_sampling_probability[b]`, `microbiome_clearance_probability[b]` | Carriage acquisition and clearance probabilities and a conditional profile draw (§3.4 and §4.4). |
| `infection_acquisition_probability[b]`, `incoming_infection_mechanism_mask[b]`, `existing_therapy_prevention_probability[b]` | The candidate draw, proposed profile and prevention decision occur before the infection is accepted. |
| `de_novo_emergence_probability[b,m]`, `minority_promotion_probability[b,m]`, `mechanism_reversion_probability[b,m]`, `hgt_probability[recipient_b,m]` | Temporary profile transitions (§7–§9). Their outcomes update the relevant records. There is no persistent probability array per person. |
| `new_bacteria_level[b]`, `symptom_onset_probability[b]` | Updated level and the symptom draw in the later infection update. |
| `bacterial_identification_probability[b]`, `resistance_testing_probability[b]` | Separate probabilities of identification and requesting a susceptibility panel. Panel completion uses its own delay. |
| `infection_resolution_type[b]` | A classification at resolution rather than a stored lifetime property. |
| `effective_carriage_activity[b,d]` | A temporary input to ordinary carriage clearance, separate from the infection effect. |
| `applied_activity_observation[b]` | Activity observations use their own thresholds and are reduced into daily counters. |
| `restart_treatment_eligibility[b]`, `treatment_failure_indicator[b]` | One-off decisions for tracked intervals, with separate conditions for restart and failure. |

---

## References

This bibliography includes the sources cited in the text and background reading retained from the final V1 manual. The [reference manifest](../../data/v3/v3_summary_references_v2.json) identifies the numerical inputs used for the current comparisons. A literature citation alone does not establish the numerical value of a model parameter.

- Ali M, Nelson AR, Lopez AL, Sack DA. Updated global burden of cholera in endemic countries. *PLoS Negl Trop Dis.* 2015;9(6):e0003832. doi:10.1371/journal.pntd.0003832

- Alonso A, Martínez JL. Cloning and characterization of SmeDEF, a novel multidrug efflux pump from *Stenotrophomonas maltophilia*. *Antimicrob Agents Chemother.* 2000;44(11):3079–3086. doi:10.1128/AAC.44.11.3079-3086.2000

- Andersson DI, Hughes D. Antibiotic resistance and its cost: is it possible to reverse resistance? *Nat Rev Microbiol.* 2010;8(4):260–271. doi:10.1038/nrmicro2319

- Arcilla MS, van Hattem JM, Haverkate MR, et al. Import and spread of extended-spectrum β-lactamase-producing Enterobacteriaceae by international travellers (COMBAT study): a prospective, multicentre cohort study. *Lancet Infect Dis.* 2017;17(1):78–85. doi:10.1016/S1473-3099(16)30319-X

- Arias CA, Panesso D, McGrath DM, et al. Genetic basis for in vivo daptomycin resistance in enterococci. *N Engl J Med.* 2011;365(10):892–900. doi:10.1056/NEJMoa1011138

- Arthur M, Brisson-Noël A, Courvalin P. Origin and evolution of genes specifying resistance to macrolide, lincosamide and streptogramin antibiotics: data and hypotheses. *J Antimicrob Chemother.* 1987;20(6):783–802. doi:10.1093/jac/20.6.783

- BALANCE Investigators. Antibiotic Treatment for 7 versus 14 Days in Patients with Bloodstream Infections. *N Engl J Med.* 2025;392(11):1065–1078. doi:10.1056/NEJMoa2404991

- Banerjee R, Komarow L, Li Y, et al. Fast Antimicrobial Susceptibility Testing for Gram-Negative Bacteremia: The FAST Randomized Clinical Trial. *JAMA.* 2026;335(20):1762–1773. doi:10.1001/jama.2026.5487

- Baptista M, Rodrigues P, Depardieu F, Courvalin P, Arthur M. Single-cell analysis of glycopeptide resistance gene expression in teicoplanin-resistant mutants of VanB-type *Enterococcus faecalis*. *Mol Microbiol.* 1999;32(1):17–28. doi:10.1046/j.1365-2958.1999.01308.x

- Barlam TF, Cosgrove SE, Abbo LM, et al. Implementing an antibiotic stewardship program: guidelines by the Infectious Diseases Society of America and the Society for Healthcare Epidemiology of America. *Clin Infect Dis.* 2016;62(10):e51–e77. doi:10.1093/cid/ciw118

- Bartlett JG, Onderdonk AB, Cisneros RL, Kasper DL. Clindamycin-associated colitis due to a toxin-producing species of *Clostridium* in hamsters. *J Infect Dis.* 1977;136(5):701–705. doi:10.1093/infdis/136.5.701

- Bassetti M, Echols R, Matsunaga Y, et al. Efficacy and safety of cefiderocol or best available therapy for the treatment of serious infections caused by carbapenem-resistant Gram-negative bacteria (CREDIBLE-CR): a randomised, open-label, multicentre, pathogen-focused, descriptive, phase 3 trial. *Lancet Infect Dis.* 2021;21(2):226–240. doi:10.1016/S1473-3099(20)30796-9

- Bassetti M, Vena A, Croxatto A, Righi E, Guery B. How to manage *Pseudomonas aeruginosa* infections. *Drugs Context.* 2018;7:212527. doi:10.7573/dic.212527

- Bauer AW, Kirby WMM, Sherris JC, Turck M. Antibiotic susceptibility testing by a standardized single disk method. *Am J Clin Pathol.* 1966;45(4):493–496. doi:10.1093/ajcp/45.4_ts.493

- Bauernfeind A, Grimm H, Schweighart S. A new plasmidic cefotaximase in a clinical isolate of *Escherichia coli*. *Infection.* 1990;18(5):294–298. doi:10.1007/BF01647010

- Beaber JW, Hochhut B, Waldor MK. SOS response promotes horizontal dissemination of antibiotic resistance genes. *Nature.* 2004;427(6969):72–74. doi:10.1038/nature02241

- Beceiro A, Moreno A, Fernández N, et al. Biological cost of different mechanisms of colistin resistance and their impact on virulence in *Acinetobacter baumannii*. *Antimicrob Agents Chemother.* 2014;58(1):518–526. doi:10.1128/AAC.01597-13

- Bielicki JA, Stöhr W, Barratt S, et al. Effect of Amoxicillin Dose and Treatment Duration on the Need for Antibiotic Re-treatment in Children With Community-Acquired Pneumonia: The CAP-IT Randomized Clinical Trial. *JAMA.* 2021;326(17):1713–1724. doi:10.1001/jama.2021.17843

- Billal DS, Feng J, Leprohon P, Légaré D, Ouellette M. Whole genome analysis of linezolid resistance in *Streptococcus pneumoniae* reveals resistance and compensatory mutations. *BMC Genomics.* 2011;12:512. doi:10.1186/1471-2164-12-512

- Blaser MJ. Epidemiologic and clinical features of *Campylobacter jejuni* infections. *J Infect Dis.* 1997;176(Suppl 2):S103–S105.

- Blumberg HM, Rimland D, Carroll DJ, Terry P, Wachsmuth IK. Rapid development of ciprofloxacin resistance in methicillin-susceptible and -resistant *Staphylococcus aureus*. *J Infect Dis.* 1991;163(6):1279–1285. doi:10.1093/infdis/163.6.1279

- Bogaert D, De Groot R, Hermans PWM. *Streptococcus pneumoniae* colonisation: the key to pneumococcal disease. *Lancet Infect Dis.* 2004;4(3):144–154. doi:10.1016/S1473-3099(04)00938-7

- Borger AL, Abarca AA, Dötsch A, et al. Mobile resistance genes in *Mycobacterium tuberculosis*: current evidence and future perspectives. *Lancet Infect Dis.* 2023;23(7):e268–e278. doi:10.1016/S1473-3099(22)00785-0

- Bratzler DW, Dellinger EP, Olsen KM, et al. Clinical practice guidelines for antimicrobial prophylaxis in surgery. *Am J Health-Syst Pharm.* 2013;70(3):195–283. doi:10.2146/ajhp120568

- Brooke JS. *Stenotrophomonas maltophilia*: an emerging global opportunistic pathogen. *Clin Microbiol Rev.* 2012;25(1):2–41. doi:10.1128/CMR.00019-11

- Browne AJ, Chipeta MG, Haines-Woodhouse G, et al. Global antibiotic consumption and usage in humans, 2000–18: a spatial modelling study. *Lancet Planet Health.* 2021;5(12):e893–e904. doi:10.1016/S2542-5196(21)00280-1

- Brunton LL, Hilal-Dandan R, Knollmann BC, eds. *Goodman & Gilman's: The Pharmacological Basis of Therapeutics.* 13th ed. New York: McGraw-Hill; 2018.

- Bryan LE, Kwan S. Roles of ribosomal binding, membrane potential, and electron transport in bacterial uptake of streptomycin and gentamicin. *Antimicrob Agents Chemother.* 1983;23(6):835–845. doi:10.1128/AAC.23.6.835

- Buelow E, Gonzalez TB, Versluis D, et al. Effects of selective digestive decontamination on the human gut microbiome and resistome as revealed by a large-scale longitudinal metagenomic study. *Microbiome.* 2017;5(1):154. doi:10.1186/s40168-017-0369-0

- Carapetis JR, Steer AC, Mulholland EK, Weber M. The global burden of group A streptococcal diseases. *Lancet Infect Dis.* 2005;5(11):685–694. doi:10.1016/S1473-3099(05)70267-X

- Carattoli A. Resistance plasmid families in Enterobacteriaceae. *Antimicrob Agents Chemother.* 2009;53(6):2227–2238. doi:10.1128/AAC.01707-08

- Centers for Disease Control and Prevention. *Antibiotic Resistance Threats in the United States, 2019.* Atlanta, GA: U.S. Department of Health and Human Services, CDC; 2019. https://www.cdc.gov/antimicrobial-resistance/data-research/threats/index.html

- Centers for Disease Control and Prevention. *Clinical guidance for group A streptococcal pharyngitis.* Updated November 18, 2025.  https://www.cdc.gov/group-a-strep/hcp/clinical-guidance/strep-throat.html

- Centers for Disease Control and Prevention. *COVID-19: U.S. Impact on Antimicrobial Resistance, Special Report 2022.* Atlanta, GA: U.S. Department of Health and Human Services, CDC; 2022. https://www.cdc.gov/antimicrobial-resistance/data-research/threats/covid-19.html

- Centers for Disease Control and Prevention. *Salmonellosis, nontyphoidal.* In: *CDC Yellow Book 2024: Health Information for International Travel.* Atlanta, GA: U.S. Department of Health and Human Services, CDC; 2023. https://wwwnc.cdc.gov/travel/yellowbook/2024/infections%E2%80%90diseases/salmonellosis%E2%80%90nontyphoidal

- Centers for Disease Control and Prevention. *Treatment of pertussis.* Updated December 2, 2025. Accessed August 25, 2026. https://www.cdc.gov/pertussis/hcp/clinical-care/index.html

- Centers for Disease Control and Prevention. 1993 sexually transmitted diseases treatment guidelines. *MMWR Recomm Rep.* 1993;42(RR-14):1–102. https://www.cdc.gov/mmwr/preview/mmwrhtml/00023296.htm

- Centers for Disease Control and Prevention. Update to CDC's sexually transmitted diseases treatment guidelines, 2006: fluoroquinolones no longer recommended for treatment of gonococcal infections. *MMWR Morb Mortal Wkly Rep.* 2007;56(14):332–336. https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5614a3.htm

- Cox G, Edwards TA, O'Neill AJ. Mutagenesis mapping of the protein-protein interaction underlying FusB-type fusidic acid resistance. *Antimicrob Agents Chemother.* 2013;57(10):4640–4644. doi:10.1128/AAC.00198-13

- Crossman LC, Gould VC, Dow JM, et al. The complete genome, comparative and functional analysis of *Stenotrophomonas maltophilia* reveals an organism heavily shielded by drug resistance determinants. *Genome Biol.* 2008;9(4):R74. doi:10.1186/gb-2008-9-4-r74

- Cutts FT, Zaman SMA, Enwere G, et al. Efficacy of nine-valent pneumococcal conjugate vaccine against pneumonia and invasive pneumococcal disease in The Gambia: randomised, double-blind, placebo-controlled trial. *Lancet.* 2005;365(9465):1139–1146. doi:10.1016/S0140-6736(05)71876-6

- Dagan R, Givon-Lavi N, Zamir O, et al. Reduction of nasopharyngeal carriage of *Streptococcus pneumoniae* after administration of a 9-valent pneumococcal conjugate vaccine to toddlers attending day care centers. *J Infect Dis.* 2002;185(7):927–936. doi:10.1086/339525

- Daugla DM, Gami JP, Gamougam K, et al. Effect of a serogroup A meningococcal conjugate vaccine (PsA-TT) on serogroup A meningococcal meningitis and carriage in Chad: a community study. *Lancet.* 2014;383(9911):40–47. doi:10.1016/S0140-6736(13)61612-8

- Davey P, Marwick CA, Scott CL, et al. Interventions to improve antibiotic prescribing practices for hospital inpatients. *Cochrane Database Syst Rev.* 2017;(2):CD003543. doi:10.1002/14651858.CD003543.pub4

- De Bus L, Depuydt P, Steen J, et al. Antimicrobial de-escalation in the critically ill patient and assessment of clinical cure: the DIANA study. *Intensive Care Med.* 2020;46:1404–1417. doi:10.1007/s00134-020-06111-5

- Dowson CG, Hutchison A, Brannigan JA, et al. Horizontal transfer of penicillin-binding protein genes in penicillin-resistant clinical isolates of *Streptococcus pneumoniae*. *Proc Natl Acad Sci USA.* 1989;86(22):8842–8846. doi:10.1073/pnas.86.22.8842

- Drlica K, Zhao X. Mutant selection window hypothesis updated. *Clin Infect Dis.* 2007;44(5):681–688. doi:10.1086/511025

- Dulhunty JM, Brett SJ, De Waele JJ, et al. Continuous vs Intermittent β-Lactam Antibiotic Infusions in Critically Ill Patients With Sepsis: The BLING III Randomized Clinical Trial. *JAMA.* 2024;332(8):629–637. doi:10.1001/jama.2024.9779

- Dunne MW, Puttagunta S, Giordano P, Krievins D, Zelasky M, Baldassarre J. A randomized clinical trial of single-dose versus weekly dalbavancin for treatment of acute bacterial skin and skin structure infection. *Clin Infect Dis.* 2016;62(5):545–551. doi:10.1093/cid/ciw005

- Egge SL, Rizvi SA, Simar SR, et al. Cefiderocol heteroresistance associated with mutations in TonB-dependent receptor genes in *Pseudomonas aeruginosa* of clinical origin. *Antimicrob Agents Chemother.* 2024;68(8):e00127-24. doi:10.1128/AAC.00127-24

- Epp SF, Köhler T, Plésiat P, Michéa-Hamzehpour M, Frey J, Pechère JC. C-terminal region of *Pseudomonas aeruginosa* outer membrane porin OprD modulates susceptibility to meropenem. *Antimicrob Agents Chemother.* 2001;45(6):1780–1787. doi:10.1128/AAC.45.6.1780-1787.2001

- Eskola J, Käyhty H, Takala AK, et al. A randomized, prospective field trial of a conjugate vaccine in the protection of infants and young children against invasive *Haemophilus influenzae* type b disease. *N Engl J Med.* 1990;323(20):1381–1387. doi:10.1056/NEJM199011153232004

- European Centre for Disease Prevention and Control. *Antimicrobial consumption in the EU/EEA (ESAC-Net) - Annual Epidemiological Report 2023.* Stockholm: ECDC; 2024. https://www.ecdc.europa.eu/en/publications-data/antimicrobial-consumption-eueea-esac-net-annual-epidemiological-report-2023

- European Centre for Disease Prevention and Control. *Antimicrobial resistance in the EU/EEA (EARS-Net) - Annual Epidemiological Report 2023.* Stockholm: ECDC; 2024. https://www.ecdc.europa.eu/en/publications-data/antimicrobial-resistance-eueea-ears-net-annual-epidemiological-report-2023

- European Committee on Antimicrobial Susceptibility Testing (EUCAST). *Breakpoint tables for interpretation of MICs and zone diameters.* Version 13.0; 2023. https://www.eucast.org/clinical_breakpoints

- Evans L, Rhodes A, Alhazzani W, et al. Surviving sepsis campaign: international guidelines for management of sepsis and septic shock 2021. *Intensive Care Med.* 2021;47(11):1181–1247. doi:10.1007/s00134-021-06506-y

- Eveillard M, Kempf M, Belmonte O, Pailhoriès H, Joly-Guillou ML. Reservoirs of *Acinetobacter baumannii* outside the hospital and potential involvement in emerging human community-acquired infections. *Int J Infect Dis.* 2013;17(10):e802–e805. doi:10.1016/j.ijid.2013.03.021

- Ferranti G, Marchesi I, Favale M, Borella P, Bargellini A. Aetiology, source and prevention of waterborne healthcare-associated infections: a review. *J Med Microbiol.* 2014;63(Pt 10):1247–1259. doi:10.1099/jmm.0.075713-0

- Fishman JA. Infection in solid-organ transplant recipients. *N Engl J Med.* 2007;357(25):2601–2614. doi:10.1056/NEJMra064928

- Fleming-Dutra KE, Hersh AL, Shapiro DJ, et al. Prevalence of inappropriate antibiotic prescriptions among US ambulatory care visits, 2010–2011. *JAMA.* 2016;315(17):1864–1873. doi:10.1001/jama.2016.4151

- Forslund K, Sunagawa S, Kultima JR, et al. Country-specific antibiotic use practices impact the human gut resistome. *Genome Res.* 2013;23(7):1163–1169. doi:10.1101/gr.155465.113

- Foucault ML, Depardieu F, Courvalin P, Grillot-Courvalin C. Inducible expression eliminates the fitness cost of vancomycin resistance in enterococci. *Proc Natl Acad Sci USA.* 2010;107(39):16964–16969. doi:10.1073/pnas.1006855107

- Frasca D, Dahyot-Fizelier C, Adier C, et al. Metronidazole and hydroxymetronidazole central nervous system distribution: 1. Microdialysis assessment of brain extracellular fluid concentrations in patients with acute brain injury. *Antimicrob Agents Chemother.* 2014;58(2):1019–1023. doi:10.1128/AAC.01760-13

- Freifeld AG, Bow EJ, Sepkowitz KA, et al. Clinical practice guideline for the use of antimicrobial agents in neutropenic patients with cancer: 2010 update by the Infectious Diseases Society of America. *Clin Infect Dis.* 2011;52(4):e56–e93. doi:10.1093/cid/cir073

- Gagneux S, Long CD, Small PM, Van T, Schoolnik GK, Bohannan BJM. The competitive cost of antibiotic resistance in *Mycobacterium tuberculosis*. *Science.* 2006;312(5782):1944–1946. doi:10.1126/science.1124410

- GBD 2019 Lower Respiratory Infections Collaborators. Age-sex differences in the global burden of lower respiratory infections and risk factors, 1990–2019: results from the Global Burden of Disease Study 2019. *Lancet Infect Dis.* 2022;22(11):1626–1647. doi:10.1016/S1473-3099(22)00510-2

- GBD 2021 Antimicrobial Resistance Collaborators. Global burden of bacterial antimicrobial resistance 1990–2021: a systematic analysis with forecasts to 2050. *Lancet.* 2024;404(10459):1199–1226. doi:10.1016/S0140-6736(24)01867-1

- GBD 2021 Global Sepsis Collaborators. Global, regional, and national sepsis incidence and mortality, 1990–2021: a systematic analysis. *Lancet Glob Health.* 2025;13(12):e2013–e2026. doi:10.1016/S2214-109X(25)00356-0

- Georgopapadakou NH, Smith SA, Cimarusti CM, Sykes RB. Binding of monobactams to penicillin-binding proteins of *Escherichia coli* and *Staphylococcus aureus*: relation to antibacterial activity. *Antimicrob Agents Chemother.* 1983;23(1):98–104. doi:10.1128/AAC.23.1.98

- Gerber JS, Hersh AL, Kronman MP, Newland JG, Ross RK, Metjian TA. Development and application of an antibiotic spectrum index for benchmarking antibiotic selection patterns across hospitals. *Infect Control Hosp Epidemiol.* 2017;38(8):993–997. doi:10.1017/ice.2017.94

- Gerrits MM, de Zoete MR, Arents NLA, Kuipers EJ, Kusters JG. 16S rRNA mutation-mediated tetracycline resistance in *Helicobacter pylori*. *Antimicrob Agents Chemother.* 2002;46(9):2996–3000. doi:10.1128/AAC.46.9.2996-3000.2002

- Gibreel A, Sköld O. Sulfonamide resistance in clinical isolates of *Campylobacter jejuni*: mutational changes in the chromosomal dihydropteroate synthase. *Antimicrob Agents Chemother.* 1999;43(9):2156–2160. doi:10.1128/AAC.43.9.2156

- Giufrè M, Daprai L, Cardines R, et al. Carriage of *Haemophilus influenzae* in the oropharynx of young children and molecular epidemiology of the isolates after fifteen years of *H. influenzae* type b vaccination in Italy. *Vaccine.* 2015;33(46):6227–6234. doi:10.1016/j.vaccine.2015.09.082

- Gonzales M, Pepin J, Frost EH, et al. Faecal pharmacokinetics of orally administered vancomycin in patients with suspected *Clostridium difficile* infection. *BMC Infect Dis.* 2010;10:363. doi:10.1186/1471-2334-10-363

- Goodwin A, Kersulyte D, Sisson G, Veldhuyzen van Zanten SJ, Berg DE, Hoffman PS. Metronidazole resistance in *Helicobacter pylori* is due to null mutations in a gene (*rdxA*) that encodes an oxygen-insensitive NADPH nitroreductase. *Mol Microbiol.* 1998;28(2):383–393. doi:10.1046/j.1365-2958.1998.00806.x

- Gordon O, Lee DE, Liu B, et al. Dynamic PET-facilitated modeling and high-dose rifampin regimens for *Staphylococcus aureus* orthopedic implant-associated infections. *Sci Transl Med.* 2021;13(622):eabl6851. doi:10.1126/scitranslmed.abl6851

- Gorrie CL, Mirčeta M, Wick RR, et al. Gastrointestinal carriage is a major reservoir of *Klebsiella pneumoniae* infection in intensive care patients. *Clin Infect Dis.* 2017;65(2):208–215. doi:10.1093/cid/cix270

- Guh AY, Mu Y, Winston LG, et al. Trends in U.S. burden of *Clostridioides difficile* infection and outcomes. *N Engl J Med.* 2020;382(14):1320–1330. doi:10.1056/NEJMoa1910215

- Guo Q, Tomich AD, McElheny CL, et al. Glutathione-S-transferase FosA6 of *Klebsiella pneumoniae* origin conferring fosfomycin resistance in ESBL-producing *Escherichia coli*. *J Antimicrob Chemother.* 2016;71(9):2460–2465. doi:10.1093/jac/dkw177

- Gupta K, Hooton TM, Naber KG, et al. International clinical practice guidelines for the treatment of acute uncomplicated cystitis and pyelonephritis in women: a 2010 update by the Infectious Diseases Society of America and the European Society for Microbiology and Infectious Diseases. *Clin Infect Dis.* 2011;52(5):e103–e120. doi:10.1093/cid/ciq257

- Hagman KE, Pan W, Spratt BG, Balthazar JT, Judd RC, Shafer WM. Resistance of *Neisseria gonorrhoeae* to antimicrobial hydrophobic agents is modulated by the *mtrRCDE* efflux system. *Microbiology (Reading).* 1995;141(Pt 3):611–622. doi:10.1099/13500872-141-3-611

- Harris PNA, Tambyah PA, Lye DC, et al. Effect of Piperacillin-Tazobactam vs Meropenem on 30-Day Mortality for Patients With *E. coli* or *Klebsiella pneumoniae* Bloodstream Infection and Ceftriaxone Resistance: A Randomized Clinical Trial. *JAMA.* 2018;320(10):984–994. doi:10.1001/jama.2018.12163

- Hartman BJ, Tomasz A. Low-affinity penicillin-binding protein associated with beta-lactam resistance in *Staphylococcus aureus*. *J Bacteriol.* 1984;158(2):513–516. doi:10.1128/JB.158.2.513-516.1984

- Havelaar AH, Kirk MD, Torgerson PR, et al. World Health Organization global estimates and regional comparisons of the burden of foodborne disease in 2010. *PLoS Med.* 2015;12(12):e1001923. doi:10.1371/journal.pmed.1001923

- Hofreuter D, Odenbreit S, Püls J, Schwan D, Haas R. Genetic competence in *Helicobacter pylori*: mechanisms and biological implications. *Res Microbiol.* 2000;151(6):487–491. doi:10.1016/S0923-2508(00)00164-9

- Honeybourne D, Tobin C, Jevons G, Andrews J, Wise R. Intrapulmonary penetration of linezolid. *J Antimicrob Chemother.* 2003;51(6):1431–1434. doi:10.1093/jac/dkg262

- Hooi JKY, Lai WY, Ng WK, et al. Global prevalence of *Helicobacter pylori* infection: systematic review and meta-analysis. *Gastroenterology.* 2017;153(2):420–429. doi:10.1053/j.gastro.2017.04.022

- Human Microbiome Project Consortium. Structure, function and diversity of the healthy human microbiome. *Nature.* 2012;486(7402):207–214. doi:10.1038/nature11234

- Huttner A, Kowalczyk A, Turjeman A, et al. Effect of 5-Day Nitrofurantoin vs Single-Dose Fosfomycin on Clinical Resolution of Uncomplicated Lower Urinary Tract Infection in Women: A Randomized Clinical Trial. *JAMA.* 2018;319(17):1781–1789. doi:10.1001/jama.2018.3627

- Huttner A, Wijma RA, Stewardson AJ, et al. The pharmacokinetics of nitrofurantoin in healthy female volunteers: a randomized crossover study. *J Antimicrob Chemother.* 2019;74(6):1656–1661. doi:10.1093/jac/dkz095

- Ikuta KS, Swetschinski LR, Robles Aguilar G, et al. Global mortality associated with 33 bacterial pathogens in 2019: a systematic analysis for the Global Burden of Disease Study 2019. *Lancet.* 2022;400(10369):2221–2248. doi:10.1016/S0140-6736(22)02185-7

- Ilges D, Tande AJ, Stevens RW. A broad spectrum of possibilities: spectrum scores as a unifying metric of antibiotic utilization. *Clin Infect Dis.* 2023;77(2):167–173. doi:10.1093/cid/ciad189

- International Organization for Standardization. *ISO 20776-2:2021 Clinical laboratory testing and in vitro diagnostic test systems - Susceptibility testing of infectious agents and evaluation of performance of antimicrobial susceptibility test devices - Part 2: Evaluation of performance of antimicrobial susceptibility test devices against reference broth micro-dilution.* Geneva: ISO; 2021.

- Ito A, Sato T, Ota M, et al. In vitro antibacterial properties of cefiderocol, a novel siderophore cephalosporin, against Gram-negative bacteria. *Antimicrob Agents Chemother.* 2018;62(1):e01454-17. doi:10.1128/AAC.01454-17

- Jacobs J, Hardy L, Semret M, et al. Diagnostic bacteriology in district hospitals in sub-Saharan Africa: at the forefront of the containment of antimicrobial resistance. *Front Med (Lausanne).* 2019;6:205. doi:10.3389/fmed.2019.00205

- Kadri SS, Lai YL, Warner S, et al. Inappropriate empirical antibiotic therapy for bloodstream infections based on discordant in-vitro susceptibilities: a retrospective cohort analysis of prevalence, predictors, and mortality risk in US hospitals. *Lancet Infect Dis.* 2021;21(2):241–251. doi:10.1016/S1473-3099(20)30477-1

- Karjagin J, Lefeuvre S, Oselin K, et al. Pharmacokinetics of meropenem determined by microdialysis in the peritoneal fluid of patients with severe peritonitis associated with septic shock. *Clin Pharmacol Ther.* 2008;83(3):452–459. doi:10.1038/sj.clpt.6100312

- Kaye KS, Marchaim D, Thamlikitkul V, et al. Colistin Monotherapy versus Combination Therapy for Carbapenem-Resistant Organisms. *NEJM Evid.* 2023a;2(1):EVIDoa2200131. doi:10.1056/EVIDoa2200131

- Kaye KS, Shorr AF, Wunderink RG, et al. Efficacy and safety of sulbactam-durlobactam versus colistin for the treatment of patients with serious infections caused by *Acinetobacter baumannii-calcoaceticus* complex: a multicentre, randomised, active-controlled, phase 3, non-inferiority clinical trial (ATTACK). *Lancet Infect Dis.* 2023b;23(9):1072–1084. doi:10.1016/S1473-3099(23)00184-6

- Klein EY, Van Boeckel TP, Martinez EM, et al. Global increase and geographic convergence in antibiotic consumption between 2000 and 2015. *Proc Natl Acad Sci USA.* 2018;115(15):E3463–E3470. doi:10.1073/pnas.1717295115

- Knothe H, Shah P, Krcmery V, Antal M, Mitsuhashi S. Transferable resistance to cefotaxime, cefoxitin, cefamandole and cefuroxime in clinical isolates of *Klebsiella pneumoniae* and *Serratia marcescens*. *Infection.* 1983;11(6):315–317. doi:10.1007/BF01641355

- Koning S, van der Sande R, Verhagen AP, et al. Interventions for impetigo. *Cochrane Database Syst Rev.* 2012;(1):CD003261. doi:10.1002/14651858.CD003261.pub3

- Korenromp EL, Rowley J, Alonso M, et al. Global burden of maternal and congenital syphilis and associated adverse birth outcomes — Estimates for 2016 and progress since 2012. *PLoS One.* 2019;14(2):e0211720. doi:10.1371/journal.pone.0211720

- Kullar R, Chin JN, Edwards DJ, Parker D, Coplin WM, Rybak MJ. Pharmacokinetics of single-dose daptomycin in patients with suspected or confirmed neurological infections. *Antimicrob Agents Chemother.* 2011;55(7):3505–3509. doi:10.1128/AAC.01741-10

- Langevin AM, Dunlop MJ. Stress introduction rate alters the benefit of AcrAB-TolC efflux pumps. *J Bacteriol.* 2018;200(1):e00525-17. doi:10.1128/JB.00525-17

- Lau CHF, Hughes D, Poole K. MexY-promoted aminoglycoside resistance in *Pseudomonas aeruginosa*: involvement of a putative proximal binding pocket in aminoglycoside recognition. *mBio.* 2014;5(2):e01068-14. doi:10.1128/mBio.01068-14

- Lauretti L, Riccio ML, Mazzariol A, et al. Cloning and characterization of *bla*VIM, a new integron-borne metallo-beta-lactamase gene from a *Pseudomonas aeruginosa* clinical isolate. *Antimicrob Agents Chemother.* 1999;43(7):1584–1590. doi:10.1128/AAC.43.7.1584

- Lee CF, Cowling BJ, Feng S, et al. Impact of antibiotic stewardship programmes in Asia: a systematic review and meta-analysis. *J Antimicrob Chemother.* 2018;73(4):844–851. doi:10.1093/jac/dkx492

- León-Sampedro R, DelaFuente J, Díaz-Agero C, et al. Pervasive transmission of a carbapenem resistance plasmid in the gut microbiota of hospitalized patients. *Nat Microbiol.* 2021;6:606–616. doi:10.1038/s41564-021-00879-y

- Levy MM, Dellinger RP, Townsend SR, et al. The Surviving Sepsis Campaign: results of an international guideline-based performance improvement program targeting severe sepsis. *Intensive Care Med.* 2010;36(2):222–231. doi:10.1007/s00134-009-1738-3

- Li HK, Rombach I, Zambellas R, et al. Oral versus Intravenous Antibiotics for Bone and Joint Infection. *N Engl J Med.* 2019;380(5):425–436. doi:10.1056/NEJMoa1710926

- Li J, Nation RL, Turnidge JD, et al. Colistin: the re-emerging antibiotic for multidrug-resistant Gram-negative bacterial infections. *Lancet Infect Dis.* 2006;6(9):589–601. doi:10.1016/S1473-3099(06)70580-1

- Lin J, Michel LO, Zhang Q. CmeABC functions as a multidrug efflux system in *Campylobacter jejuni*. *Antimicrob Agents Chemother.* 2002;46(7):2124–2131. doi:10.1128/AAC.46.7.2124-2131.2002

- Lioy VS, Goussard S, Guerineau V, et al. Aminoglycoside resistance 16S rRNA methyltransferases block endogenous methylation, affect translation efficiency and fitness of the host. *RNA.* 2014;20(3):382–391. doi:10.1261/rna.042572.113

- Little P, Moore M, Kelly J, et al. Delayed antibiotic prescribing strategies for respiratory tract infections in primary care: pragmatic, factorial, randomised controlled trial. *BMJ.* 2014;348:g1606. doi:10.1136/bmj.g1606

- Little P, Stuart B, Moore M, et al. Amoxicillin for acute lower-respiratory-tract infection in primary care when pneumonia is not suspected: a 12-country, randomised, placebo-controlled trial. *Lancet Infect Dis.* 2013;13(2):123–129. doi:10.1016/S1473-3099(12)70300-6

- Livermore DM, Seetulsingh P. Susceptibility of *Escherichia coli* isolates with TEM-1 beta-lactamase to combinations of BRL42715, tazobactam or clavulanate with piperacillin or amoxycillin. *J Antimicrob Chemother.* 1991;27(6):761–767. doi:10.1093/jac/27.6.761

- Llewelyn MJ, Fitzpatrick JM, Darwin E, et al. The antibiotic course has had its day. *BMJ.* 2017;358:j3418. doi:10.1136/bmj.j3418

- Lloyd D, Pedersen JZ. Metronidazole radical anion generation in vivo in *Trichomonas vaginalis*: oxygen quenching is enhanced in a drug-resistant strain. *J Gen Microbiol.* 1985;131(1):87–92. doi:10.1099/00221287-131-1-87

- Long KS, Poehlsgaard J, Kehrenberg C, Schwarz S, Vester B. The Cfr rRNA Methyltransferase Confers Resistance to Phenicols, Lincosamides, Oxazolidinones, Pleuromutilins, and Streptogramin A Antibiotics. *Antimicrob Agents Chemother.* 2006;50(7):2500–2505. doi:10.1128/AAC.00230-06

- López-Cortés LE, Delgado-Valverde M, Moreno-Mellado E, et al. Efficacy and safety of a structured de-escalation from antipseudomonal β-lactams in bloodstream infections due to Enterobacterales (SIMPLIFY): an open-label, multicentre, randomised trial. *Lancet Infect Dis.* 2024;24(4):375–385. doi:10.1016/S1473-3099(23)00686-2

- Louie TJ, Miller MA, Mullane KM, et al. Fidaxomicin versus vancomycin for *Clostridium difficile* infection. *N Engl J Med.* 2011;364(5):422–431. doi:10.1056/NEJMoa0910812

- Lovering AM, Zhang J, Bannister GC, et al. Penetration of linezolid into bone, fat, muscle and haematoma of patients undergoing routine hip replacement. *J Antimicrob Chemother.* 2002;50(1):73–77. doi:10.1093/jac/dkf066

- Luangtongkum T, Jeon B, Han J, Plummer P, Logue CM, Zhang Q. Antibiotic resistance in *Campylobacter*: emergence, transmission and persistence. *Future Microbiol.* 2009;4(2):189–200. doi:10.2217/17460913.4.2.189

- Lukehart SA, Godornes C, Molini BJ, et al. Macrolide resistance in *Treponema pallidum* in the United States and Ireland. *N Engl J Med.* 2004;351(2):154–158. doi:10.1056/NEJMoa040216

- Luque S, Grau S, Alvarez-Lerma F, et al. Plasma and cerebrospinal fluid concentrations of linezolid in neurosurgical critically ill patients with proven or suspected central nervous system infections. *Int J Antimicrob Agents.* 2014;44(5):409–415. doi:10.1016/j.ijantimicag.2014.07.001

- Magill SS, O'Leary E, Janelle SJ, et al. Changes in prevalence of health care–associated infections in U.S. hospitals. *N Engl J Med.* 2018;379(18):1732–1744. doi:10.1056/NEJMoa1801550

- Majowicz SE, Colston JM, Kirk MD, et al., on behalf of the Foodborne Disease Burden Epidemiology Reference Group for 2021-2025. WHO estimates of the global, regional, and national burden of 14 foodborne diarrhoeal enteric hazards, 2000-21: an updated data synthesis. *Lancet Glob Health.* 2026. doi:10.1016/j.langlo.2026.103997

- Malfertheiner P, Megraud F, Rokkas T, et al. Management of *Helicobacter pylori* infection: the Maastricht VI/Florence consensus report. *Gut.* 2022;71(9):1724–1762. doi:10.1136/gutjnl-2022-327745

- Männistö PT, Karhunen M, Mattila J, et al. Concentrations of metronidazole and tinidazole in female reproductive organs after a single intravenous infusion and after repetitive oral administration. *Infection.* 1984;12(3):197–201. doi:10.1007/BF01640899

- Marcusson LL, Frimodt-Møller N, Hughes D. Interplay in the selection of fluoroquinolone resistance and bacterial fitness. *PLoS Pathog.* 2009;5(8):e1000541. doi:10.1371/journal.ppat.1000541

- Martínez-Martínez L, Pascual A, Jacoby GA. Quinolone resistance from a transferable plasmid. *Lancet.* 1998;351(9105):797–799. doi:10.1016/S0140-6736(97)07322-4

- Martinson ML, Lapham J. Prevalence of immunosuppression among US adults. *JAMA.* 2024;331(10):880–882. doi:10.1001/jama.2023.28019

- McCarthy AJ, Loeffler A, Witney AA, Gould KA, Lloyd DH, Lindsay JA. Extensive horizontal gene transfer during *Staphylococcus aureus* co-colonization in vivo. *Genome Biol Evol.* 2014;6(10):2697–2708. doi:10.1093/gbe/evu214

- McDonald LC, Gerding DN, Johnson S, et al. Clinical practice guidelines for *Clostridium difficile* infection in adults and children: 2017 update by the Infectious Diseases Society of America and Society for Healthcare Epidemiology of America. *Clin Infect Dis.* 2018;66(7):e1–e48. doi:10.1093/cid/cix1085

- McInnes RS, McCallum GE, Lamberte LE, van Schaik W. Horizontal transfer of antibiotic resistance genes in the human gut microbiome. *Curr Opin Microbiol.* 2020;53:35–43. doi:10.1016/j.mib.2020.02.002

- McMurry L, Petrucci RE Jr, Levy SB. Active efflux of tetracycline encoded by four genetically different tetracycline resistance determinants in *Escherichia coli*. *Proc Natl Acad Sci USA.* 1980;77(7):3974–3977. doi:10.1073/pnas.77.7.3974

- Metlay JP, Waterer GW, Long AC, et al. Diagnosis and treatment of adults with community-acquired pneumonia: an official clinical practice guideline of the American Thoracic Society and Infectious Diseases Society of America. *Am J Respir Crit Care Med.* 2019;200(7):e45–e67. doi:10.1164/rccm.201908-1581ST

- Morosini MI, Ayala JA, Baquero F, Martínez JL, Blázquez J. Biological cost of AmpC production for *Salmonella enterica* serotype Typhimurium. *Antimicrob Agents Chemother.* 2000;44(11):3137–3143. doi:10.1128/AAC.44.11.3137-3143.2000

- Mouton JW, Ambrose PG, Canton R, Drusano GL, Harbarth S, MacGowan A, Theuretzbacher U, Turnidge J. Conserving antibiotics for the future: new ways to use old and new drugs from a pharmacokinetic and pharmacodynamic perspective. Drug Resist Updat. 2011 Apr;14(2):107-17. doi: 10.1016/j.drup.2011.02.005. Epub 2011 Mar 26. PMID: 21440486.

- Murray CJL, Ikuta KS, Sharara F, et al. Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis. *Lancet.* 2022;399(10325):629–655. doi:10.1016/S0140-6736(21)02724-0

- Nicolas-Chanoine M-H, Mayer N, Guyot K, et al. Interplay between membrane permeability and enzymatic barrier leads to antibiotic-dependent resistance in *Klebsiella pneumoniae*. *Front Microbiol.* 2018;9:1422. doi:10.3389/fmicb.2018.01422

- Nielsen EI, Friberg LE. Pharmacokinetic-pharmacodynamic modeling of antibacterial drugs. *Pharmacol Rev.* 2013;65(3):1053–1090. doi:10.1124/pr.111.005769

- Noto MJ, Fox PM, Archer GL. Spontaneous deletion of the methicillin resistance determinant, *mecA*, partially compensates for the fitness cost associated with high-level vancomycin resistance in *Staphylococcus aureus*. *Antimicrob Agents Chemother.* 2008;52(4):1221–1229. doi:10.1128/AAC.01164-07

- Palleja A, Mikkelsen KH, Forslund SK, et al. Recovery of gut microbiota of healthy adults following antibiotic exposure. *Nat Microbiol.* 2018;3(11):1255–1265. doi:10.1038/s41564-018-0257-9

- Partridge SR, Kwong SM, Firth N, Jensen SO. Mobile genetic elements associated with antimicrobial resistance. *Clin Microbiol Rev.* 2018;31(4):e00088-17. doi:10.1128/CMR.00088-17

- Phillips I, Warren C. Activity of sulfamethoxazole and trimethoprim against *Bacteroides fragilis*. *Antimicrob Agents Chemother.* 1976;9(5):736–740. doi:10.1128/AAC.9.5.736

- Pikis A, Donkersloot JA, Rodriguez WJ, Keith JM. A conservative amino acid mutation in the chromosome-encoded dihydrofolate reductase confers trimethoprim resistance in *Streptococcus pneumoniae*. *J Infect Dis.* 1998;178(3):700–706. doi:10.1086/515371

- Pitt TL, Batchelor BI. Antimicrobial susceptibility testing. In: Greenwood D, Barer M, Slack R, Irving W, eds. *Medical Microbiology.* 19th ed. Edinburgh: Churchill Livingstone; 2019.

- Plummer M, Franceschi S, Vignat J, Forman D, de Martel C. Global burden of gastric cancer attributable to *Helicobacter pylori*. *Int J Cancer.* 2015;136(2):487–490. doi:10.1002/ijc.28999

- Poirel L, Héritier C, Tolün V, Nordmann P. Emergence of oxacillinase-mediated resistance to imipenem in *Klebsiella pneumoniae*. *Antimicrob Agents Chemother.* 2004;48(1):15–22. doi:10.1128/AAC.48.1.15-22.2004

- Poirel L, Marqué S, Héritier C, Segonds C, Chabanon G, Nordmann P. OXA-58, a novel class D beta-lactamase involved in resistance to carbapenems in *Acinetobacter baumannii*. *Antimicrob Agents Chemother.* 2005;49(1):202–208. doi:10.1128/AAC.49.1.202-208.2005

- Poolman JT, Wacker M. Extraintestinal pathogenic *Escherichia coli*, a common human pathogen: challenges for vaccine development and progress in the field. *J Infect Dis.* 2016;213(1):6–13. doi:10.1093/infdis/jiv429

- Qian ET, Casey JD, Wright A, et al. Cefepime vs Piperacillin-Tazobactam in Adults Hospitalized With Acute Infection: The ACORN Randomized Clinical Trial. *JAMA.* 2023;330(16):1557–1567. doi:10.1001/jama.2023.20583

- Read RC, Baxter D, Chadwick DR, et al. Effect of a quadrivalent meningococcal ACWY glycoconjugate or a serogroup B meningococcal vaccine on meningococcal carriage: an observer-blind, phase 3 randomised clinical trial. *Lancet.* 2014;384(9960):2123–2131. doi:10.1016/S0140-6736(14)60842-4

- Redondo-Salvo S, Fernández-López R, Ruiz R, et al. Pathways for horizontal gene transfer in bacteria revealed by a global map of their plasmids. *Nat Commun.* 2020;11(1):3602. doi:10.1038/s41467-020-17278-2

- Rhee C, Dantes R, Epstein L, et al. Incidence and trends of sepsis in US hospitals using clinical vs claims data, 2009–2014. *JAMA.* 2017;318(13):1241–1249. doi:10.1001/jama.2017.13836

- Rhoads DD. *Stenotrophomonas maltophilia* susceptibility testing challenges and strategies. *J Clin Microbiol.* 2021;59(9):e01094-21. doi:10.1128/JCM.01094-21

- Rhodes A, Evans LE, Alhazzani W, et al. Surviving Sepsis Campaign: international guidelines for management of sepsis and septic shock: 2016. *Intensive Care Med.* 2017;43(3):304–377. doi:10.1007/s00134-017-4683-6

- Rice LB. Emergence of vancomycin-resistant enterococci. *Emerg Infect Dis.* 2001;7(2):183–187. doi:10.3201/eid0702.700183

- Roch M, Gagetti P, Davis J, et al. Daptomycin resistance in clinical MRSA strains is associated with a high biological fitness cost. *Front Microbiol.* 2017;8:2303. doi:10.3389/fmicb.2017.02303

- Ronald AR, Turck M, Petersdorf RG. A critical evaluation of nalidixic acid in urinary-tract infections. *N Engl J Med.* 1966;275(20):1081–1089. doi:10.1056/NEJM196611172752001

- Rowley J, Vander Hoorn S, Korenromp EL, et al. Chlamydia, gonorrhoea, trichomoniasis and syphilis: global prevalence and incidence estimates, 2016. *Bull World Health Organ.* 2019;97(8):548–562P. doi:10.2471/BLT.18.228486

- Rudd KE, Johnson SC, Agesa KM, et al. Global, regional, and national sepsis incidence and mortality, 1990–2017: analysis for the Global Burden of Disease Study. *Lancet.* 2020;395(10219):200–211. doi:10.1016/S0140-6736(19)32989-7

- Rybak MJ, Le J, Lodise TP, et al. Therapeutic monitoring of vancomycin for serious methicillin-resistant *Staphylococcus aureus* infections: A revised consensus guideline and review by the American Society of Health-System Pharmacists, the Infectious Diseases Society of America, and the Society of Infectious Diseases Pharmacists. *Am J Health-Syst Pharm.* 2020;77(11):835–864. doi:10.1093/ajhp/zxaa036

- Salah M, Shtayeh I, Ghneim R, et al. Evaluation of *Shigella* species azithromycin CLSI epidemiological cutoff values and macrolide resistance genes. *J Clin Microbiol.* 2019;57(4):e01422-18. doi:10.1128/JCM.01422-18

- San Millán A, MacLean RC. Fitness costs of plasmids: a limit to plasmid transmission. *Microbiol Spectr.* 2017;5(5):MTBP-0016-2017. doi:10.1128/microbiolspec.MTBP-0016-2017

- Sandegren L, Lindqvist A, Kahlmeter G, Andersson DI. Nitrofurantoin resistance mechanism and fitness cost in *Escherichia coli*. *J Antimicrob Chemother.* 2008;62(3):495–503. doi:10.1093/jac/dkn222

- Savoldi A, Carrara E, Graham DY, Conti M, Tacconelli E. Prevalence of antibiotic resistance in *Helicobacter pylori*: a systematic review and meta-analysis in World Health Organization regions. *Gastroenterology.* 2018;155(5):1372–1382.e17. doi:10.1053/j.gastro.2018.07.022

- Sawyer RG, Claridge JA, Nathens AB, et al. Trial of short-course antimicrobial therapy for intraabdominal infection. *N Engl J Med.* 2015;372(21):1996–2005. doi:10.1056/NEJMoa1411162

- Schuts EC, Hulscher MEJL, Mouton JW, et al. Current evidence on hospital antimicrobial stewardship objectives: a systematic review and meta-analysis. *Lancet Infect Dis.* 2016;16(7):847–856. doi:10.1016/S1473-3099(16)00065-7

- Schwentker FF, Gelman S, Long PH. Landmark article April 24, 1937. The treatment of meningococcic meningitis with sulfanilamide. Preliminary report. *JAMA.* 1984;251(6):788–790. doi:10.1001/jama.251.6.788

- Seale AC, Blencowe H, Zaidi A, et al. Neonatal severe bacterial infection impairment estimates in South Asia, sub-Saharan Africa, and Latin America for 2010. *Pediatr Res.* 2013;74(S1):73–85. doi:10.1038/pr.2013.207

- Sears P, Crook DW, Louie TJ, Miller MA, Weiss K. Fidaxomicin attains high fecal concentrations with minimal plasma concentrations following oral administration in patients with *Clostridium difficile* infection. *Clin Infect Dis.* 2012;55(Suppl 2):S116–S120. doi:10.1093/cid/cis337

- Shields RK, Abbo LM, Ackley R, et al. Effectiveness of ceftazidime-avibactam versus ceftolozane-tazobactam for multidrug-resistant *Pseudomonas aeruginosa* infections in the USA (CACTUS): a multicentre, retrospective, observational study. *Lancet Infect Dis.* 2025;25:574–584. doi:10.1016/S1473-3099(24)00648-0

- Shoemaker NB, Vlamakis H, Hayes K, Salyers AA. Evidence for extensive resistance gene transfer among *Bacteroides* spp. and among *Bacteroides* and other genera in the human colon. *Appl Environ Microbiol.* 2001;67(2):561–568. doi:10.1128/AEM.67.2.561-568.2001

- Silverman JA, Mortin LI, Vanpraagh ADG, Li T, Alder J. Inhibition of daptomycin by pulmonary surfactant: in vitro modeling and clinical impact. *J Infect Dis.* 2005;191(12):2149–2152. doi:10.1086/430352

- Singer M, Deutschman CS, Seymour CW, et al. The Third International Consensus Definitions for Sepsis and Septic Shock (Sepsis-3). *JAMA.* 2016;315(8):801–810. doi:10.1001/jama.2016.0287

- Skurnik D, Roux D, Cattoir V, et al. Enhanced in vivo fitness of carbapenem-resistant *oprD* mutants of *Pseudomonas aeruginosa* revealed through high-throughput sequencing. *Proc Natl Acad Sci USA.* 2013;110(51):20747–20752. doi:10.1073/pnas.1221552110

- Slimings C, Riley TV. Antibiotics and healthcare facility-associated *Clostridioides difficile* infection: updated systematic review and meta-analysis. *J Antimicrob Chemother.* 2021;76(7):1676–1688. doi:10.1093/jac/dkab091

- Smillie CS, Smith MB, Friedman J, Cordero OX, David LA, Alm EJ. Ecology drives a global network of gene exchange connecting the human microbiome. *Nature.* 2011;480(7376):241–244. doi:10.1038/nature10571

- Snydman DR, McDermott LA, Jacobus NV. Activity of ceftolozane-tazobactam against a broad spectrum of recent clinical anaerobic isolates. *Antimicrob Agents Chemother.* 2014;58(2):1218-1223. doi:10.1128/AAC.02253-13

- Solomkin JS, Mazuski JE, Bradley JS, et al. Diagnosis and management of complicated intra-abdominal infection in adults and children: guidelines by the Surgical Infection Society and the Infectious Diseases Society of America. *Clin Infect Dis.* 2010;50(2):133–164. doi:10.1086/649554

- Sougakoff W, Goussard S, Gerbaud G, Courvalin P. Plasmid-mediated resistance to third-generation cephalosporins caused by point mutations in TEM-type penicillinase genes. *Rev Infect Dis.* 1988;10(4):879–884. doi:10.1093/clinids/10.4.879

- Spratt BG. Hybrid penicillin-binding proteins in penicillin-resistant strains of *Neisseria gonorrhoeae*. *Nature.* 1988;332(6160):173–176. doi:10.1038/332173a0

- Stanaway JD, Parisi A, Sarber K, et al. The global burden of non-typhoidal salmonella invasive disease: a systematic analysis for the Global Burden of Disease Study 2017. *Lancet Infect Dis.* 2019;19(12):1312–1324. doi:10.1016/S1473-3099(19)30418-9

- Starikova I, Al-Haroni M, Werner G, et al. Fitness costs of various mobile genetic elements in *Enterococcus faecium* and *Enterococcus faecalis*. *J Antimicrob Chemother.* 2013;68(12):2755–2765. doi:10.1093/jac/dkt270

- Stecher B, Denzler R, Maier L, et al. Gut inflammation can boost horizontal gene transfer between pathogenic and commensal Enterobacteriaceae. *Proc Natl Acad Sci USA.* 2012;109(4):1269–1274. doi:10.1073/pnas.1113246109

- Stevens DL, Bisno AL, Chambers HF, et al. Practice guidelines for the diagnosis and management of skin and soft tissue infections: 2014 update by the Infectious Diseases Society of America. *Clin Infect Dis.* 2014;59(2):e10–e52. doi:10.1093/cid/ciu296

- Stock I, Grüger T, Wiedemann B. Natural antibiotic susceptibility of strains of the *Enterobacter cloacae* complex. *Int J Antimicrob Agents.* 2001;18(6):537–545. doi:10.1016/S0924-8579(01)00463-0

- Stock I, Wiedemann B. Natural antibiotic susceptibility of *Escherichia coli*, *Shigella*, *E. vulneris*, and *E. hermannii* strains. *Diagn Microbiol Infect Dis.* 1999;33(3):187–199. doi:10.1016/S0732-8893(98)00146-1

- Stock I, Wiedemann B. Natural antibiotic susceptibility of *Klebsiella pneumoniae*, *K. oxytoca*, *K. planticola*, *K. ornithinolytica* and *K. terrigena* strains. *J Med Microbiol.* 2001;50(5):396–406. doi:10.1099/0022-1317-50-5-396

- Stock I. Natural antibiotic susceptibility of *Proteus* spp., with special reference to *P. mirabilis* and *P. penneri* strains. *J Chemother.* 2003;15(1):12–26. doi:10.1179/joc.2003.15.1.12

- Tabah A, Buetti N, Staiquly Q, et al. Epidemiology and outcomes of hospital-acquired bloodstream infections in intensive care unit patients: the EUROBACT-2 international cohort study. *Intensive Care Med.* 2023;49:178–190. doi:10.1007/s00134-022-06944-2

- Tack B, Vanaenrode J, Verbakel JY, et al. Invasive non-typhoidal *Salmonella* infections in sub-Saharan Africa: a systematic review on antimicrobial resistance and treatment. *BMC Med.* 2020;18:212. doi:10.1186/s12916-020-01652-4

- Tamma PD, Bonomo RA, Heil EL, et al. *Infectious Diseases Society of America 2026 guidance on the treatment of antimicrobial-resistant Gram-negative infections.* Published July 30, 2026. https://www.idsociety.org/practice-guideline/amr-guidance/

- Taplitz RA, Kennedy EB, Bow EJ, et al. Antimicrobial prophylaxis for adult patients with cancer-related immunosuppression: ASCO and IDSA clinical practice guideline update. *J Clin Oncol.* 2018;36(30):3043–3054. doi:10.1200/JCO.18.00374

- Taylor-Robinson D, Jensen JS. *Mycoplasma genitalium*: from chrysalis to multicolored butterfly. *Clin Microbiol Rev.* 2011;24(3):498–514. doi:10.1128/CMR.00006-11

- Thacharodi A, Lamont IL. Aminoglycoside-modifying enzymes are sufficient to make *Pseudomonas aeruginosa* clinically resistant to key antibiotics. *Antibiotics (Basel).* 2022;11(7):884. doi:10.3390/antibiotics11070884

- Then RL, Angehrn P. Low trimethoprim susceptibility of anaerobic bacteria due to insensitive dihydrofolate reductases. *Antimicrob Agents Chemother.* 1979;15(1):1–6. doi:10.1128/AAC.15.1.1

- Thomas CM, Nielsen KM. Mechanisms of, and barriers to, horizontal gene transfer between bacteria. *Nat Rev Microbiol.* 2005;3(9):711–721. doi:10.1038/nrmicro1234

- Tingsgård S, Bastrup Israelsen S, Jørgensen HL, Østergaard C, Benfield T. Early switch from intravenous to oral antibiotics for patients with uncomplicated Gram-negative bacteremia. *JAMA Netw Open.* 2024;7:e2352314. doi:10.1001/jamanetworkopen.2023.52314

- Tong SYC, Davis JS, Eichenberger E, Holland TL, Fowler VG Jr. *Staphylococcus aureus* infections: epidemiology, pathophysiology, clinical manifestations, and management. *Clin Microbiol Rev.* 2015;28(3):603–661. doi:10.1128/CMR.00134-14

- Tong SYC, Lye DC, Yahav D, et al. Effect of Vancomycin or Daptomycin With vs Without an Antistaphylococcal β-Lactam on Mortality, Bacteremia, Relapse, or Treatment Failure in Patients With MRSA Bacteremia: A Randomized Clinical Trial. *JAMA.* 2020;323(6):527–537. doi:10.1001/jama.2020.0103

- Trampuz A, Zimmerli W. Prosthetic joint infections: update in diagnosis and treatment. *Swiss Med Wkly.* 2005;135(17-18):243–251. doi:10.4414/smw.2005.10934

- Troeger C, Blacker BF, Khalil IA, et al. Estimates of the global, regional, and national morbidity, mortality, and aetiologies of diarrhoea in 195 countries: a systematic analysis for the Global Burden of Disease Study 2016. *Lancet Infect Dis.* 2018;18(11):1211–1228. doi:10.1016/S1473-3099(18)30362-1

- Tsai YK, Fung CP, Lin JC, et al. *Klebsiella pneumoniae* outer membrane porins OmpK35 and OmpK36 play roles in both antimicrobial resistance and virulence. *Antimicrob Agents Chemother.* 2011;55(4):1485–1493. doi:10.1128/AAC.01275-10

- Tunkel AR, Hartman BJ, Kaplan SL, et al. Practice guidelines for the management of bacterial meningitis. *Clin Infect Dis.* 2004;39(9):1267–1284. doi:10.1086/425368

- U.S. Food and Drug Administration. *Ceftolozane-tazobactam clinical microbiology review, NDA 206829.* Completed September 26, 2014. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/206829Orig1s000MicroR.pdf

- U.S. Food and Drug Administration. *Fetroja (cefiderocol) prescribing information.* Revised June 2025. https://www.accessdata.fda.gov/drugsatfda_docs/label/2025/209445s009lbl.pdf

- U.S. Food and Drug Administration. *Zerbaxa (ceftolozane and tazobactam) prescribing information.* Revised May 2026. https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/206829s023lbl.pdf

- Ubukata K, Shibasaki Y, Yamamoto K, et al. Association of amino acid substitutions in penicillin-binding protein 3 with beta-lactam resistance in beta-lactamase-negative ampicillin-resistant *Haemophilus influenzae*. *Antimicrob Agents Chemother.* 2001;45(6):1693–1699. doi:10.1128/AAC.45.6.1693-1699.2001

- UN Tourism. *UN Tourism Data Dashboard: Global and Regional Tourism Performance.* 2025. Accessed March 24, 2026. https://www.untourism.int/tourism-data/global-and-regional-tourism-performance

- Unemo M, Lahra MM, Escher M, et al. WHO global antimicrobial resistance surveillance (GASP/GLASS) for *Neisseria gonorrhoeae* 2017–2018: a retrospective observational study. *Lancet Microbe.* 2021;2(11):e627–e636. doi:10.1016/S2666-5247(21)00171-3

- Unemo M, Shafer WM. Antimicrobial resistance in *Neisseria gonorrhoeae* in the 21st century: past, evolution, and future. *Clin Microbiol Rev.* 2014;27(3):587–613. doi:10.1128/CMR.00010-14

- United Nations Department of Economic and Social Affairs, Population Division. *World Population Prospects 2024.* Accessed March 24, 2026. https://population.un.org/wpp/

- van Boeckel TP, Gandra S, Ashok A, et al. Global antibiotic consumption 2000 to 2010: an analysis of national pharmaceutical sales data. *Lancet Infect Dis.* 2014;14(8):742–750. doi:10.1016/S1473-3099(14)70780-7

- van de Beek D, Brouwer MC, Thwaites GE, Tunkel AR. Advances in treatment of bacterial meningitis. *Lancet.* 2012;380(9854):1693–1702. doi:10.1016/S0140-6736(12)61186-6

- van Schaik W. The human gut resistome. *Philos Trans R Soc Lond B Biol Sci.* 2015;370(1670):20140087. doi:10.1098/rstb.2014.0087

- Verani JR, McGee L, Schrag SJ; Division of Bacterial Diseases, National Center for Immunization and Respiratory Diseases, Centers for Disease Control and Prevention. Prevention of perinatal group B streptococcal disease - revised guidelines from CDC, 2010. *MMWR Recomm Rep.* 2010;59(RR-10):1–36.

- Versalovic J, Shortridge D, Kibler K, et al. Mutations in 23S rRNA are associated with clarithromycin resistance in *Helicobacter pylori*. *Antimicrob Agents Chemother.* 1996;40(2):477–480. doi:10.1128/AAC.40.2.477

- Vervoort J, Xavier BB, Stewardson A, et al. Metagenomic analysis of the impact of nitrofurantoin treatment on the human faecal microbiota. *J Antimicrob Chemother.* 2015;70(7):1989–1992. doi:10.1093/jac/dkv062

- Vezzulli L, Pruzzo C, Huq A, Colwell RR. Environmental reservoirs of *Vibrio cholerae* and their role in cholera. *Environ Microbiol Rep.* 2010;2(1):27–33. doi:10.1111/j.1758-2229.2009.00128.x

- Wain J, Kilmarx PH, eds. *Practical Laboratory Manual for National Tuberculosis Programmes.* Geneva: WHO; 2006.

- Warfel JM, Zimmerman LI, Merkel TJ. Acellular pertussis vaccines protect against disease but fail to prevent infection and transmission in a nonhuman primate model. *Proc Natl Acad Sci USA.* 2014;111(2):787–792. doi:10.1073/pnas.1314688110

- Watkins DA, Johnson CO, Colquhoun SM, et al. Global, regional, and national burden of rheumatic heart disease, 1990–2015. *N Engl J Med.* 2017;377(8):713–722. doi:10.1056/NEJMoa1603693

- Werner G, Coque TM, Hammerum AM, et al. Emergence and spread of vancomycin resistance among enterococci in Europe. *Euro Surveill.* 2008;13(47):19046.

- Wertheim HFL, Melles DC, Vos MC, et al. The role of nasal carriage in *Staphylococcus aureus* infections. *Lancet Infect Dis.* 2005;5(12):751–762. doi:10.1016/S1473-3099(05)70295-4

- WHO Collaborating Centre for Drug Statistics Methodology. *DDD: definition and general considerations.* Accessed June 22, 2026. https://atcddd.fhi.no/ddd/definition_and_general_considera/

- Wijma RA, Koch BCP, van Gelder T, Mouton JW. High interindividual variability in urinary fosfomycin concentrations in healthy female volunteers. *Clin Microbiol Infect.* 2018;24(5):528–532. doi:10.1016/j.cmi.2017.08.023

- Williams DJ, Creech CB, Walter EB, et al. Short- vs Standard-Course Outpatient Antibiotic Therapy for Community-Acquired Pneumonia in Children: The SCOUT-CAP Randomized Clinical Trial. *JAMA Pediatr.* 2022;176(3):253–261. doi:10.1001/jamapediatrics.2021.5547

- Wise R, Gee T, Andrews JM, Dvorchik B, Marshall G. Pharmacokinetics and inflammatory fluid penetration of intravenous daptomycin in volunteers. *Antimicrob Agents Chemother.* 2002;46(1):31–33. doi:10.1128/AAC.46.1.31-33.2002

- Workowski KA, Bachmann LH, Chan PA, et al. Sexually transmitted infections treatment guidelines, 2021. *MMWR Recomm Rep.* 2021;70(4):1–187. doi:10.15585/mmwr.rr7004a1

- World Bank. *Air transport, passengers carried (IS.AIR.PSGR).* World Development Indicators; source: International Civil Aviation Organization (ICAO). Accessed March 24, 2026. https://data.worldbank.org/indicator/IS.AIR.PSGR

- World Bank. *Hospital beds (per 1,000 people) (SH.MED.BEDS.ZS).* World Development Indicators; source: World Health Organization. Accessed March 24, 2026. https://data.worldbank.org/indicator/SH.MED.BEDS.ZS

- World Bank. *International tourism, number of departures (ST.INT.DPRT).* World Development Indicators; source: UN Tourism. Accessed March 24, 2026. https://data.worldbank.org/indicator/ST.INT.DPRT

- World Health Organization Regional Office for Africa. *Cholera management guidelines.* 2023 ed. Brazzaville: WHO Regional Office for Africa; 2023. https://www.afro.who.int/countries/kenya/publication/cholera-management-guidelines-2023-edition

- World Health Organization. *ATC/DDD Toolkit: DDD indicators.* Accessed August 18, 2026. https://www.who.int/tools/atc-ddd-toolkit/indicators

- World Health Organization. *GLASS guidance for national reference laboratories.* Geneva: WHO; 2020. ISBN 978-92-4-001058-1. https://www.who.int/publications/i/item/9789240010581

- World Health Organization. *Global antibiotic resistance surveillance report 2025.* Geneva: WHO; 2025. ISBN 9789240116337. https://www.who.int/publications/i/item/9789240116337

- World Health Organization. *Global Antimicrobial Resistance and Use Surveillance System (GLASS) report: antibiotic use data for 2022.* Geneva: WHO; 2025. ISBN 9789240108127. https://www.who.int/publications/i/item/9789240108127

- World Health Organization. *Global Antimicrobial Resistance and Use Surveillance System (GLASS).* Accessed June 22, 2026. https://www.who.int/initiatives/glass

- World Health Organization. *Global tuberculosis report 2025.* Geneva: WHO; 2025. https://www.who.int/teams/global-tuberculosis-programme/tb-reports/global-tuberculosis-report-2025

- World Health Organization. *Guidelines for the control of shigellosis, including epidemics due to Shigella dysenteriae type 1.* Geneva: WHO; 2005. ISBN 92-4-159233-0. https://www.who.int/publications/i/item/9241592330

- World Health Organization. *Latent tuberculosis infection: updated and consolidated guidelines for programmatic management.* Geneva: WHO; 2018. ISBN 978-92-4-155023-9. https://www.who.int/publications/i/item/9789241550239

- World Health Organization. *Sexually transmitted infections (STIs).* Fact sheet. Updated September 10, 2025. Accessed June 22, 2026. https://www.who.int/news-room/fact-sheets/detail/sexually-transmitted-infections-(stis)

- World Health Organization. *Universal health coverage (UHC).* Fact sheet, 2025. Accessed March 24, 2026. https://www.who.int/news-room/fact-sheets/detail/universal-health-coverage-(uhc)

- World Health Organization. *WHO bacterial priority pathogens list, 2024: bacterial pathogens of public health importance to guide research, development and strategies to prevent and control antimicrobial resistance.* Geneva: WHO; 2024. ISBN 978-92-4-009346-1. https://www.who.int/publications/i/item/9789240093461

- World Health Organization. *WHO consolidated guidelines on drug-resistant tuberculosis treatment.* Geneva: WHO; 2020. ISBN 978-92-4-155056-7. Available at: https://www.who.int/publications/i/item/9789241550567

- World Health Organization. *WHO consolidated guidelines on tuberculosis: module 4: treatment and care.* Geneva: WHO; 2025. ISBN 978-92-4-010724-3. https://www.who.int/publications/i/item/9789240107243

- World Health Organization. *WHO guidelines on meningitis diagnosis, treatment and care.* Geneva: WHO; 2025. ISBN 978-92-4-010804-2. https://www.who.int/publications/i/item/9789240108042

- World Health Organization. Typhoid vaccines: WHO position paper – March 2018. *Wkly Epidemiol Rec.* 2018;93(13):153–172. https://iris.who.int/handle/10665/272273

- Wunderink RG, Matsunaga Y, Ariyasu M, et al. Cefiderocol versus high-dose, extended-infusion meropenem for the treatment of Gram-negative nosocomial pneumonia (APEKS-NP): a randomised, double-blind, phase 3, non-inferiority trial. *Lancet Infect Dis.* 2021;21(2):213–225. doi:10.1016/S1473-3099(20)30731-3

- Xu L, Sun X, Ma X. Systematic review and meta-analysis of mortality of patients infected with carbapenem-resistant *Klebsiella pneumoniae*. *Ann Clin Microbiol Antimicrob.* 2017;16(1):18. doi:10.1186/s12941-017-0191-3

- Yadav K, Garoff L, Huseby DL, Hughes D. Phenotypic and genetic barriers to establishment of horizontally transferred genes encoding ribosomal protection proteins. *J Antimicrob Chemother.* 2021;76(6):1441–1447. doi:10.1093/jac/dkab056

- Yang Q, Li M, Spiller OB, et al. Balancing *mcr-1* expression and bacterial survival is a delicate equilibrium between essential cellular defence mechanisms. *Nat Commun.* 2017;8:2054. doi:10.1038/s41467-017-02149-0

- Yarlagadda V, Manjunath GB, Sarkar P, et al. Glycopeptide antibiotic to overcome the intrinsic resistance of Gram-negative bacteria. *ACS Infect Dis.* 2016;2(2):132–139. doi:10.1021/acsinfecdis.5b00114

- Yeung KHT, Duclos P, Nelson EAS, Hutubessy RCW. An update of the global burden of pertussis in children younger than 5 years: a modelling study. *Lancet Infect Dis.* 2017;17(9):974–980. doi:10.1016/S1473-3099(17)30390-0

- Yigit H, Queenan AM, Anderson GJ, et al. Novel carbapenem-hydrolyzing beta-lactamase, KPC-1, from a carbapenem-resistant strain of *Klebsiella pneumoniae*. *Antimicrob Agents Chemother.* 2001;45(4):1151–1161. doi:10.1128/AAC.45.4.1151-1161.2001

- Yong D, Toleman MA, Giske CG, et al. Characterization of a new metallo-beta-lactamase gene, *bla*NDM-1, and a novel erythromycin esterase gene carried on a unique genetic structure in *Klebsiella pneumoniae* sequence type 14 from India. *Antimicrob Agents Chemother.* 2009;53(12):5046–5054. doi:10.1128/AAC.00774-09
