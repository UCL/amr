//! Static drug applicability and cached lookups used by the V3 engine.

use crate::config::{parameter_store, ParameterStore};
use crate::simulation::population::{ResistanceMechanism, BACTERIA_LIST, DRUG_SHORT_NAMES};

/// Static applicability for a bacterium and drug. The cache applies configured
/// overrides and the potency threshold after this lookup.
#[inline]
pub fn mechanism_applies_to_drug(
    mechanism: ResistanceMechanism,
    bacteria: &str,
    drug: &str,
) -> bool {
    use crate::simulation::population::{self, ResistanceMechanism::*, BACTERIA_LIST};

    if let Some(b_idx) = BACTERIA_LIST.iter().position(|&b| b == bacteria) {
        if !population::bacterium_mechanism_host_is_eligible(b_idx, mechanism) {
            return false;
        }
    } else {
        return false;
    }

    // Check drug specificity after host eligibility.
    match mechanism {
        EnzymeEsblCtxM | EnzymeEsblTem | EnzymeEsblShv => matches!(
            drug,
            "penicillin_g"
                | "ampicillin"
                | "amoxicillin"
                | "piperacillin"
                | "ticarcillin"
                | "flucloxacillin"
                | "cephalexin"
                | "cefazolin"
                | "cefuroxime"
                | "ceftriaxone"
                | "ceftazidime"
                | "cefixime"
                | "cefepime"
                | "ceftaroline"
                | "aztreonam"
        ),

        EnzymeAmpcCmy | EnzymeAmpcDha | MutationAmpCDerepression => matches!(
            drug,
            "penicillin_g" | "ampicillin" | "amoxicillin" | "piperacillin" | "ticarcillin" | "flucloxacillin"
             | "amoxicillin_clavulanate" | "ampicillin_sulbactam" | "piperacillin_tazobactam"
             | "ticarcillin_clavulanate"  // AmpC not inhibited by clavulanate
             | "cephalexin" | "cefazolin" | "cefuroxime" | "ceftriaxone" | "ceftazidime" | "cefixime"
             | "cefepime" | "ceftaroline" // High-level/derepressed AmpC confers clinically relevant cefepime/ceftaroline resistance
             | "ceftolozane_tazobactam"  // AmpC hydrolyzes ceftolozane component
             | "aztreonam"
        ),

        EnzymeKpc => matches!(
            drug,
            "penicillin_g" | "ampicillin" | "amoxicillin" | "piperacillin" | "ticarcillin" | "flucloxacillin"
            | "amoxicillin_clavulanate" | "piperacillin_tazobactam" | "ampicillin_sulbactam" | "ticarcillin_clavulanate"
            | "cephalexin" | "cefazolin" | "cefuroxime" | "ceftriaxone" | "ceftazidime" | "cefixime" | "cefepime" | "ceftaroline"
            | "ceftolozane_tazobactam"  // KPC hydrolyzes ceftolozane
                        | "ceftazidime_avibactam" | "meropenem_vaborbactam" | "aztreonam_avibactam"
                        | "aztreonam"
                        | "meropenem" | "imipenem_c" | "ertapenem" // BLIs partially restore activity, but configured residual KPC impact still applies.
        ),

        EnzymeNdmVim => matches!(
            drug,
            "penicillin_g" | "ampicillin" | "amoxicillin" | "piperacillin" | "ticarcillin" | "flucloxacillin"
            | "amoxicillin_clavulanate" | "piperacillin_tazobactam" | "ampicillin_sulbactam" | "ticarcillin_clavulanate"
            | "cephalexin" | "cefazolin" | "cefuroxime" | "ceftriaxone" | "ceftazidime" | "cefixime" | "cefepime" | "ceftaroline"
            | "ceftolozane_tazobactam"  // MBLs hydrolyze ceftolozane
            // Cefiderocol is not assigned a standalone MBL route in this model.
            | "ceftazidime_avibactam" | "meropenem_vaborbactam"  // MBLs not inhibited by avibactam/vaborbactam
            | "meropenem" | "imipenem_c" | "ertapenem" // Plain and avibactam-protected aztreonam are outside the direct MBL phenotype.
        ),

        EnzymeOxa48 => matches!(
            drug,
            "penicillin_g" | "ampicillin" | "amoxicillin" | "piperacillin" | "ticarcillin" | "flucloxacillin"
            | "amoxicillin_clavulanate" | "piperacillin_tazobactam" | "ampicillin_sulbactam" | "ticarcillin_clavulanate"
            | "cephalexin" | "cefazolin" | "cefuroxime" | "ceftriaxone" | "ceftazidime" | "cefixime" | "cefepime" | "ceftaroline"
            | "ceftazidime_avibactam"
            // The model retains low OXA-48 effects for the listed cephalosporins.
            | "meropenem" | "imipenem_c" | "ertapenem"
            | "meropenem_vaborbactam" // Vaborbactam does NOT inhibit OXA-48
        ),

        TargetSitePbp2aMecA => matches!(
            drug,
            "penicillin_g"
                | "ampicillin"
                | "amoxicillin"
                | "piperacillin"
                | "ticarcillin"
                | "flucloxacillin"
                | "amoxicillin_clavulanate"
                | "piperacillin_tazobactam"
                | "ampicillin_sulbactam"
                | "ticarcillin_clavulanate"
                | "cephalexin"
                | "cefazolin"
                | "cefuroxime"
                | "ceftriaxone"
                | "ceftazidime"
                | "cefixime"
                | "cefepime"
                | "ceftolozane_tazobactam"
                | "ceftazidime_avibactam"
                | "meropenem_vaborbactam"
                | "aztreonam"
                | "aztreonam_avibactam"
                | "meropenem"
                | "imipenem_c"
                | "ertapenem"
        ),

        // Nalidixic acid selects the first-step gyrA route used by the historical
        // prescribing parameters. Later fluoroquinolones remain on the secondary route.
        MutationGyrAPrimary => {
            matches!(drug, "nalidixic_acid" | "ciprofloxacin" | "ofloxacin")
        }

        MutationGyrAParCSecondary => matches!(
            drug,
            "ciprofloxacin" | "ofloxacin" | "levofloxacin" | "moxifloxacin"
        ),

        // QNR target protection is class-wide — all FQs displaced from gyrase/topoisomerase IV
        ProtectionQnr => matches!(
            drug,
            "ciprofloxacin" | "ofloxacin" | "levofloxacin" | "moxifloxacin"
        ),

        Enzyme16sRrmt => matches!(drug, "gentamicin" | "tobramycin" | "amikacin"),

        EnzymeCat => matches!(drug, "chloramphenicol"),

        TargetSiteErmB => matches!(
            drug,
            "erythromycin" | "azithromycin" | "clarithromycin" | "clindamycin"
        ),

        // Cfr methylates 23S rRNA A2503 → PhLOPSA phenotype:
        // Phenicols, Lincosamides, Oxazolidinones, Pleuromutilins, Streptogramin A
        TargetSiteCfr => matches!(
            drug,
            "linezolid" | "tedizolid"      // Oxazolidinones
            | "chloramphenicol"                    // Phenicols
            | "clindamycin"                        // Lincosamides
            | "retapamulin" // Pleuromutilins
        ),

        TargetSiteVanA => matches!(drug, "vancomycin" | "teicoplanin" | "dalbavancin"), // VanA confers resistance to all glycopeptides/lipoglycopeptides

        TargetSiteVanB => matches!(drug, "vancomycin"),

        ModificationMcr1 | MutationPolymyxinRegulatory => matches!(drug, "colistin"),

        EffluxAcrabTolc => matches!(
            drug,
            "tetracycline" | "doxycycline" | "minocycline"  // All classical tetracyclines affected by RND efflux
           | "tigecycline"          // AcrAB-TolC overexpression (via ramA/marA) is the primary documented tigecycline resistance in Enterobacterales
           | "chloramphenicol" | "ciprofloxacin"
        ),

        // MexXY-OprM: primary aminoglycoside efflux pump in P. aeruginosa;
        // also effluxes tetracyclines, chloramphenicol, ciprofloxacin. Tigecycline NOT included.
        EffluxMexxyOprm => matches!(
            drug,
            "tetracycline" | "doxycycline" | "minocycline"  // Classical tetracyclines
           | "gentamicin" | "tobramycin" | "amikacin"           // Primary aminoglycoside efflux
           | "chloramphenicol" | "ciprofloxacin"
        ),

        GlobalEffluxPump => matches!(
            drug,
            "tetracycline" | "doxycycline" | "minocycline"  // Classical tetracyclines
           | "tigecycline"          // Tigecycline evades tet-specific efflux but susceptible to broad RND pumps
           | "chloramphenicol" | "ciprofloxacin"
        ),

        // Combined OmpK35/36 loss (Klebsiella): reduced beta-lactam permeability.
        PorinLossOmpk35_36 => matches!(
            drug,
            "penicillin_g"
                | "ampicillin"
                | "amoxicillin"
                | "piperacillin"
                | "ticarcillin"
                | "amoxicillin_clavulanate"
                | "ampicillin_sulbactam"
                | "piperacillin_tazobactam"
                | "ticarcillin_clavulanate"
                | "ceftriaxone"
                | "ceftazidime"
                | "cefixime"
                | "cefepime"
                | "ceftaroline"
                | "ceftazidime_avibactam"
                | "meropenem_vaborbactam"
                | "aztreonam"
                | "aztreonam_avibactam"
                | "meropenem"
                | "imipenem_c"
                | "ertapenem"
        ),

        // OprD loss (Pseudomonas): imipenem- and meropenem-containing drugs.
        PorinLossOprd => matches!(drug, "meropenem" | "imipenem_c" | "meropenem_vaborbactam"),

        // Folate pathway: DHPS (sul genes) and DHFR (dfr genes) mutations
        MutationFolatePathway => matches!(drug, "sulfanilamide" | "trim_sulf"),

        // Nitroreductase loss/modification: affects all prodrugs requiring nitroreduction
        MutationNitroreductase => {
            matches!(drug, "metronidazole" | "nitrofurantoin" | "furazolidone")
        }

        // FosA metalloenzyme: fosfomycin-modifying enzyme
        EnzymeFos => matches!(drug, "fosfomycin"),

        // MprF membrane charge modification: daptomycin resistance
        MutationMprF => matches!(drug, "daptomycin"),

        // Enterococcal daptomycin resistance: liaFSR / cls remodeling
        MutationLiafsrCls => matches!(drug, "daptomycin"),

        // RpoB mutation: fidaxomicin resistance (C. difficile) + rifampicin resistance (all bacteria)
        MutationRpoB => matches!(drug, "fidaxomicin" | "rifampicin"),

        // FusB/FusC protection proteins: fusidic acid resistance
        ProtectionFusB => matches!(drug, "fusidic_a"),

        // TetM/TetO ribosomal protection: GTPases that displace tetracyclines from 30S ribosomal subunit
        // Tigecycline EXCLUDED: 9-t-butylglycylamido group sterically blocks TetM displacement
        ProtectionTetM => matches!(drug, "tetracycline" | "doxycycline" | "minocycline"),

        // AAC/APH/ANT aminoglycoside-modifying enzymes: gentamicin, tobramycin, amikacin, streptomycin, neomycin
        EnzymeAacAph => matches!(
            drug,
            "gentamicin" | "tobramycin" | "amikacin" | "streptomycin" | "neomycin"
        ),

        // Inhibitor-susceptible narrow-spectrum penicillinases. The Gram-negative slot
        // represents TEM-1 and policy-equivalent ROB/BRO enzymes; neither slot confers
        // resistance to flucloxacillin, BLI combinations, or cephalosporins.
        EnzymeBlaZ | EnzymeNarrowSpectrumGramNegativePenicillinase => matches!(
            drug,
            "penicillin_g" | "ampicillin" | "amoxicillin" | "piperacillin" | "ticarcillin"
        ),

        // mphA macrolide 2'-phosphotransferase: inactivates macrolides by phosphorylation of 2'-OH
        // Covers all three macrolides; does NOT cover lincosamides (clindamycin) or streptogramins
        EnzymeMphA => matches!(drug, "azithromycin" | "erythromycin" | "clarithromycin"),

        // OXA-23/40/58: A. baumannii carbapenemases — carbapenems; variable cephalosporin activity
        EnzymeOxaAcinetobacter => matches!(
            drug,
            "meropenem" | "imipenem_c" | "ertapenem"
            | "ceftazidime" | "cefepime" // OXA-23/58 have weak but real cephalosporinase activity
            | "ceftazidime_avibactam" // avibactam does not inhibit class D OXA carbapenemases
        ),

        // 23S rRNA point mutation: macrolides (NOT lincosamides/streptogramins — distinct binding site)
        Mutation23sRrna => matches!(drug, "erythromycin" | "azithromycin" | "clarithromycin"),

        // 23S rRNA domain V mutation: oxazolidinones
        Mutation23sRrnaOxazolidinone => matches!(drug, "linezolid" | "tedizolid"),

        // TetA/B/C efflux: classical tetracyclines — tigecycline and minocycline excluded
        // (tigecycline 9-substituent and minocycline 7-dimethylamino group block efflux)
        EffluxTetAbc => matches!(drug, "tetracycline" | "doxycycline"),

        // PBP mosaic mutations: reduced β-lactam affinity — penicillins, cephalosporins, aztreonam
        // NOT carbapenems (PBP mosaic doesn't affect carbapenem binding pocket)
        MutationPbpMosaic => matches!(
            drug,
            "penicillin_g"
                | "ampicillin"
                | "amoxicillin"
                | "piperacillin"
                | "ticarcillin"
                | "flucloxacillin"
                | "amoxicillin_clavulanate"
                | "ampicillin_sulbactam"
                | "piperacillin_tazobactam"
                | "ticarcillin_clavulanate"
                | "cephalexin"
                | "cefazolin"
                | "cefuroxime"
                | "ceftriaxone"
                | "ceftazidime"
                | "cefixime"
                | "cefepime"
                | "ceftaroline"
                | "ceftolozane_tazobactam"
                | "ceftazidime_avibactam"
                | "aztreonam_avibactam"
                | "aztreonam"
        ),
        // mtrCDE-type broad efflux: macrolides, penicillins, tetracyclines, chloramphenicol
        EffluxMtrCde => matches!(
            drug,
            "erythromycin"
                | "azithromycin"
                | "clarithromycin"
                | "penicillin_g"
                | "ampicillin"
                | "amoxicillin"
                | "piperacillin"
                | "ticarcillin"
                | "tetracycline"
                | "doxycycline"
                | "minocycline"
                | "chloramphenicol"
        ),
        // H. pylori 16S rRNA mutations at the primary tetracycline-binding site.
        Mutation16sRrnaTetracycline => {
            matches!(drug, "tetracycline" | "doxycycline" | "minocycline")
        }
        // Cefiderocol-specific chromosomal changes that reduce ferric-siderophore
        // uptake. Other beta-lactam mechanisms are not treated as sufficient by
        // themselves because cefiderocol resistance is commonly combinatorial.
        MutationSiderophoreUptake => drug == "cefiderocol",
    }
}

const SEPSIS_AGE_BUCKET_COUNT: usize = 4;
const NEONATAL_MAX_DAYS: u32 = 28;
const PEDIATRIC_MAX_DAYS: u32 = 365 * 18;
const YOUNG_ADULT_MAX_DAYS: u32 = 365 * 65;
const SEPSIS_AGE_BUCKET_SAMPLE_DAYS: [u32; SEPSIS_AGE_BUCKET_COUNT] = [
    0,        // neonatal
    365,      // pediatric representative (~1y)
    365 * 30, // young adult representative
    365 * 80, // elderly representative
];

/// Lookup tables built from a validated store when V3 compiles its parameters.
/// The input audit records the scalar and calendar reads made here.
pub struct ParameterKeyCache {
    drug_count: usize,
    bacteria_count: usize,
    drug_bacteria_potency: Vec<f64>,
    bacteria_age_sepsis_log_odds: Vec<[f64; SEPSIS_AGE_BUCKET_COUNT]>,
    mechanism_applicability: Vec<bool>,
    /// Pre-computed clinical preference multipliers [bacteria_idx * drug_count + drug_idx]
    /// Value of 1.0 means no preference adjustment (default)
    clinical_preference_multipliers: Vec<f64>,
    pub microbiome_majority_threshold: f64,
    pub majority_r_evolution_rate: f64,
    pub max_resistance_level: f64,
    pub test_delay_days: i32,
    pub resistance_test_result_delay_days: i32,
    pub bacterial_testing_available_from_day: i32,
    pub test_r_error_prob: f64,
    pub test_r_error_value: f64,
    pub resistance_testing_available_from_day: i32,
    pub tb_synergy_threshold: usize,
    pub tb_synergy_multiplier: f64,
    pub tb_background_effectiveness: f64,
    pub microbiome_clearance_on_drug_treatment: f64,
    pub drug_evaluation_days: i32,
    pub tb_guaranteed_rifampicin_resistance: f64,
    pub bacterial_testing_base_rate_per_day: f64,
    pub bacterial_testing_initial_adoption_rate: f64,
    pub bacterial_testing_max_temporal_multiplier: f64,
    pub bacterial_testing_hospital_multiplier: f64,
    pub resistance_testing_base_rate_per_day: f64,
    pub resistance_testing_initial_adoption_rate: f64,
    pub resistance_testing_max_temporal_multiplier: f64,
    pub resistance_testing_hospital_multiplier: f64,
    pub testing_immunosuppressed_multiplier: f64,
    pub testing_sepsis_multiplier: f64,
    pub bacteria_test_availability_day: Vec<Option<usize>>,
    pub drug_introduction_day: Vec<usize>,
}

impl ParameterKeyCache {
    pub fn new() -> Self {
        Self::from_store(parameter_store())
    }

    pub fn from_store(store: &ParameterStore) -> Self {
        let drug_count = DRUG_SHORT_NAMES.len();
        let bacteria_count = BACTERIA_LIST.len();
        let mechanism_count = ResistanceMechanism::all().len();

        let mut drug_bacteria_potency = Vec::with_capacity(drug_count * bacteria_count);
        let mut bacteria_age_sepsis_log_odds = Vec::with_capacity(BACTERIA_LIST.len());
        let mut mechanism_applicability =
            Vec::with_capacity(mechanism_count * bacteria_count * drug_count);
        let mechanism_host_eligible_masks = (0..bacteria_count)
            .map(|bacteria_idx| {
                store
                    .bacteria_mechanism_status
                    .host_eligible_mask(bacteria_idx)
            })
            .collect::<Vec<_>>();

        // Pre-compute all drug/bacteria combinations
        for (b_idx, &bacteria_name) in BACTERIA_LIST.iter().enumerate() {
            for (d_idx, _) in DRUG_SHORT_NAMES.iter().enumerate() {
                drug_bacteria_potency.push(store.drug_bacteria.potency(b_idx, d_idx));
            }

            let mut per_age_bucket = [0.0f64; SEPSIS_AGE_BUCKET_COUNT];
            for (bucket_idx, &age_days) in SEPSIS_AGE_BUCKET_SAMPLE_DAYS.iter().enumerate() {
                per_age_bucket[bucket_idx] =
                    store.age_dependent_bacteria_sepsis_risk_log_odds(bacteria_name, age_days);
            }
            bacteria_age_sepsis_log_odds.push(per_age_bucket);
        }

        for (mechanism_idx, mechanism) in ResistanceMechanism::all().iter().enumerate() {
            for (b_idx, &bacteria_name) in BACTERIA_LIST.iter().enumerate() {
                for (d_idx, &drug_name) in DRUG_SHORT_NAMES.iter().enumerate() {
                    let host_is_eligible =
                        mechanism_host_eligible_masks[b_idx] & (1u64 << mechanism_idx) != 0;
                    let default_applies =
                        mechanism_applies_to_drug(*mechanism, bacteria_name, drug_name);

                    let bacteria_slug = bacteria_name.to_lowercase().replace(" ", "_");
                    let specific_override_key = format!(
                        "mechanism_{}_applies_to_{}_in_{}",
                        mechanism.as_str(),
                        drug_name,
                        bacteria_slug
                    );
                    let general_override_key =
                        format!("mechanism_{}_applies_to_{}", mechanism.as_str(), drug_name);
                    let specific_override = store.optional_numeric_declared(
                        &specific_override_key,
                        "specific_then_general_then_scientific_mechanism_applicability",
                    );
                    let general_override = store.optional_numeric_declared(
                        &general_override_key,
                        "general_then_scientific_mechanism_applicability",
                    );
                    let explicit_override = specific_override.or(general_override);
                    let has_explicit_override = explicit_override.is_some();

                    let mut applies = if !host_is_eligible {
                        false
                    } else if let Some(val) = explicit_override {
                        val > 0.5
                    } else {
                        default_applies
                    };

                    // The potency threshold applies only in the absence of an explicit override.
                    let potency = store.drug_bacteria.potency(b_idx, d_idx);
                    let negligible_potency_threshold =
                        store.globals.minimal_potency_threshold_for_drug_selection;
                    if potency < negligible_potency_threshold && !has_explicit_override {
                        applies = false;
                    }

                    mechanism_applicability.push(applies);
                }
            }
        }

        // Pre-compute clinical preference multipliers for all bacteria-drug pairs
        let mut clinical_preference_multipliers = Vec::with_capacity(bacteria_count * drug_count);
        for &bacteria_name in BACTERIA_LIST.iter() {
            let bacteria_slug = bacteria_name.replace(" ", "_");
            for &drug_name in DRUG_SHORT_NAMES.iter() {
                let key = format!(
                    "{}_{}_clinical_preference_multiplier",
                    bacteria_slug, drug_name
                );
                let multiplier = store.numeric_or_declared(
                    &key,
                    1.0,
                    "fallback_one_clinical_preference_multiplier",
                );
                clinical_preference_multipliers.push(multiplier);
            }
        }

        ParameterKeyCache {
            drug_count,
            bacteria_count,
            drug_bacteria_potency,
            bacteria_age_sepsis_log_odds,
            mechanism_applicability,
            clinical_preference_multipliers,
            microbiome_majority_threshold: store.required_numeric("microbiome_majority_threshold"),
            majority_r_evolution_rate: store
                .required_numeric("majority_r_evolution_rate_per_day_when_drug_present"),
            max_resistance_level: store.globals.max_resistance_level,
            test_delay_days: store.required_numeric("test_delay_days") as i32,
            resistance_test_result_delay_days: store
                .required_numeric("resistance_test_result_delay_days")
                as i32,
            bacterial_testing_available_from_day: store
                .required_numeric("bacterial_testing_available_from_day")
                as i32,
            test_r_error_prob: store.required_numeric("test_r_error_probability"),
            test_r_error_value: store.required_numeric("test_r_error_value"),
            resistance_testing_available_from_day: store
                .required_numeric("resistance_testing_available_from_day")
                as i32,
            tb_synergy_threshold: store
                .required_numeric("mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold")
                as usize,
            tb_synergy_multiplier: store
                .required_numeric("mdr_mycobacterium_tuberculosis_multi_drug_synergy_multiplier"),
            tb_background_effectiveness: store
                .required_numeric("mdr_mycobacterium_tuberculosis_background_drug_effectiveness"),
            microbiome_clearance_on_drug_treatment: store
                .required_numeric("microbiome_clearance_probability_on_drug_treatment"),
            drug_evaluation_days: store.required_numeric("drug_evaluation_days_post_infection")
                as i32,
            tb_guaranteed_rifampicin_resistance: store.required_numeric(
                "mdr_mycobacterium_tuberculosis_guaranteed_rifampicin_resistance",
            ),
            bacterial_testing_base_rate_per_day: store
                .required_numeric("bacterial_testing_base_rate_per_day"),
            bacterial_testing_initial_adoption_rate: store
                .required_numeric("bacterial_testing_initial_adoption_rate"),
            bacterial_testing_max_temporal_multiplier: store
                .required_numeric("bacterial_testing_max_temporal_multiplier"),
            bacterial_testing_hospital_multiplier: store
                .required_numeric("bacterial_testing_hospital_multiplier"),
            resistance_testing_base_rate_per_day: store
                .required_numeric("resistance_testing_base_rate_per_day"),
            resistance_testing_initial_adoption_rate: store
                .required_numeric("resistance_testing_initial_adoption_rate"),
            resistance_testing_max_temporal_multiplier: store
                .required_numeric("resistance_testing_max_temporal_multiplier"),
            resistance_testing_hospital_multiplier: store
                .required_numeric("resistance_testing_hospital_multiplier"),
            testing_immunosuppressed_multiplier: store
                .required_numeric("testing_immunosuppressed_multiplier"),
            testing_sepsis_multiplier: store.required_numeric("testing_sepsis_multiplier"),
            bacteria_test_availability_day: {
                let mut bacteria_test_availability_day: Vec<Option<usize>> =
                    Vec::with_capacity(bacteria_count);
                for &bacteria_name in BACTERIA_LIST.iter() {
                    let bacteria_param_name = bacteria_name.to_lowercase().replace(" ", "_");
                    let bacteria_test_availability_param =
                        format!("{}_test_availability_year", bacteria_param_name);
                    let day = store
                        .optional_numeric_declared(
                            &bacteria_test_availability_param,
                            "optional_calendar_year_to_test_availability_day",
                        )
                        .map(|year| ((year - 1930.0) * 365.25) as usize);
                    bacteria_test_availability_day.push(day);
                }
                bacteria_test_availability_day
            },
            drug_introduction_day: DRUG_SHORT_NAMES
                .iter()
                .map(|&name| store.required_drug_introduction_day(name))
                .collect(),
        }
    }

    #[inline]
    pub fn bacteria_age_log_odds(&self, bacteria_idx: usize, age_days: u32) -> f64 {
        let bucket = Self::age_bucket(age_days);
        self.bacteria_age_sepsis_log_odds[bacteria_idx][bucket]
    }

    #[inline]
    fn age_bucket(age_days: u32) -> usize {
        if age_days <= NEONATAL_MAX_DAYS {
            0
        } else if age_days <= PEDIATRIC_MAX_DAYS {
            1
        } else if age_days <= YOUNG_ADULT_MAX_DAYS {
            2
        } else {
            3
        }
    }

    #[inline]
    pub fn potency(&self, bacteria_idx: usize, drug_idx: usize) -> f64 {
        let offset = bacteria_idx * self.drug_count + drug_idx;
        self.drug_bacteria_potency[offset]
    }

    #[inline]
    pub fn mechanism_applicable(
        &self,
        mechanism_idx: usize,
        bacteria_idx: usize,
        drug_idx: usize,
    ) -> bool {
        let offset =
            ((mechanism_idx * self.bacteria_count) + bacteria_idx) * self.drug_count + drug_idx;
        self.mechanism_applicability[offset]
    }

    /// Get the pre-computed clinical preference multiplier for a bacteria-drug pair.
    /// Returns 1.0 if no preference is configured.
    #[inline]
    pub fn clinical_preference_multiplier(&self, bacteria_idx: usize, drug_idx: usize) -> f64 {
        let offset = bacteria_idx * self.drug_count + drug_idx;
        self.clinical_preference_multipliers[offset]
    }
}
