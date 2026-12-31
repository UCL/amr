use crate::config::{parameter_store, ParameterStore, RegionParameters};
use crate::engine_v3::state::AlignedColumn;
use crate::rules::ParameterKeyCache;
use crate::simulation::population::{
    Region, ResistanceMechanism, BACTERIA_LIST, DRUG_CLASS_LOOKUP, DRUG_SHORT_NAMES,
};

const UNIT_Q32_SCALE: f64 = u32::MAX as f64;
const UNIT_Q16_SCALE: f64 = u16::MAX as f64;
const VALUE_Q20_SCALE: f64 = 1_048_576.0;
const VALUE_Q20_ONE: u128 = 1 << 20;
const SIMULATION_START_YEAR: u128 = 1930;
const DAYS_PER_SIMULATION_YEAR: u128 = 365;
const SYNDROME_COUNT: usize = 11;
const CLEARANCE_AGE_SAMPLE_DAYS: [i32; 6] = [0, 2 * 365, 10 * 365, 30 * 365, 60 * 365, 75 * 365];
const REGION_ORDER: [Region; RegionParameters::REGION_COUNT] = [
    Region::NorthAmerica,
    Region::SouthAmerica,
    Region::Africa,
    Region::Asia,
    Region::Europe,
    Region::Oceania,
    Region::Home,
];
const DEMOGRAPHIC_REGION_ORDER: [(Region, &str); 6] = [
    (Region::Asia, "asia"),
    (Region::Africa, "africa"),
    (Region::Europe, "europe"),
    (Region::NorthAmerica, "north_america"),
    (Region::SouthAmerica, "south_america"),
    (Region::Oceania, "oceania"),
];
const DEMOGRAPHIC_AGE_BANDS_DAYS: [(i32, i32); 18] = [
    (-40000, -36000),
    (-36000, -32000),
    (-32000, -28000),
    (-28000, -24000),
    (-24000, -20000),
    (-20000, -16000),
    (-16000, -12000),
    (-12000, -8000),
    (-8000, -4000),
    (-4000, 0),
    (0, 4000),
    (4000, 8000),
    (8000, 12000),
    (12000, 16000),
    (16000, 20000),
    (20000, 24000),
    (24000, 28000),
    (28000, 32000),
];
const SEPSIS_AGE_CATEGORY_SAMPLE_DAYS: [u32; 4] = [0, 10 * 365, 30 * 365, 75 * 365];

pub struct V3ScientificProgram {
    bacteria_count: usize,
    /// Output-only S98 scope, compiled once from canonical names so the
    /// death hot path performs no string comparisons. This deliberately
    /// does not enter `fingerprint`: reporting policy must not perturb RNG.
    death_model_scope_bacteria_mask: u64,
    drug_count: usize,
    mechanism_count: usize,
    region_count: usize,
    syndrome_count: usize,
    drug_initial_level_q20: AlignedColumn<u32>,
    drug_decay_per_day_q32: AlignedColumn<u32>,
    drug_toxicity_hazard_q20: AlignedColumn<u32>,
    drug_toxicity_reservoir_decay_q32: AlignedColumn<u32>,
    drug_microbiome_disruption_log_odds_q20: AlignedColumn<i32>,
    drug_introduction_day: AlignedColumn<u32>,
    bacteria_base_growth: AlignedColumn<f64>,
    bacteria_initial_level: AlignedColumn<f64>,
    bacteria_max_level: AlignedColumn<f64>,
    bacteria_base_growth_q20: AlignedColumn<i32>,
    bacteria_initial_level_q20: AlignedColumn<u32>,
    bacteria_max_level_q20: AlignedColumn<u32>,
    bacteria_microbiome_clearance_q32: AlignedColumn<u32>,
    bacteria_microbiome_clearance_base_log_odds: AlignedColumn<f64>,
    carriage_duration_log_odds_coefficient: f64,
    carriage_duration_max_log_odds_effect: f64,
    antibiotic_clearance_log_odds_per_unit_activity: f64,
    bacteria_sepsis_baseline_log_odds_q20: AlignedColumn<i32>,
    bacteria_sepsis_level_log_odds_q20: AlignedColumn<i32>,
    bacteria_sepsis_age_log_odds_q20: AlignedColumn<i32>,
    bacteria_symptom_base_log_odds_q20: AlignedColumn<i32>,
    bacteria_symptom_threshold_q20: AlignedColumn<u32>,
    bacteria_symptom_level_log_odds_q20: AlignedColumn<i32>,
    pair_potency: AlignedColumn<f64>,
    pair_potency_by_drug: AlignedColumn<f64>,
    pair_potency_q16: AlignedColumn<u16>,
    syndrome_growth_multiplier: AlignedColumn<f64>,
    syndrome_drug_penetration: AlignedColumn<f64>,
    bacteria_growth_age_multiplier: [f64; 4],
    bacteria_growth_immunodeficiency_multiplier: f64,
    drug_activity_to_bacteria_level_multiplier: f64,
    antibiotic_infection_prevention_efficacy: f64,
    clearance_base_log_odds: f64,
    clearance_bacteria_log_odds_adjustment: AlignedColumn<f64>,
    clearance_age_log_odds_by_age_bucket: [f64; 6],
    clearance_immunodeficient_log_odds_adjustment: f64,
    clearance_level_log_odds_per_unit: f64,
    pair_initiation_multiplier_q20: AlignedColumn<u32>,
    pair_mic_lt2_threshold_q20: AlignedColumn<i32>,
    mechanism_reversion_q32: AlignedColumn<u32>,
    mechanism_emergence_by_bacteria_q32: AlignedColumn<u32>,
    max_resistance_level: f64,
    microbiome_majority_threshold: f64,
    mechanism_applicability: AlignedColumn<u8>,
    mechanism_enhancement_by_drug: AlignedColumn<f64>,
    host_eligible_mechanism_mask_by_bacteria: AlignedColumn<u64>,
    de_novo_mechanism_mask_by_bacteria: AlignedColumn<u64>,
    hgt_recipient_mechanism_mask_by_bacteria: AlignedColumn<u64>,
    microbiome_resistance_selector_by_pair: AlignedColumn<u64>,
    microbiome_resistance_offset_by_pair: AlignedColumn<u32>,
    microbiome_resistance_values: AlignedColumn<f64>,
    // Reporting-only derivative of this program's immutable lookup and scale.
    // It is shared by readers and excluded from the compiled input identity.
    stored_microbiome_numerators: std::sync::OnceLock<Box<[u16]>>,
    // Reporting identity only. Readers share the immutable program through Arc.
    // Any future copy with editable lookup data must start with a fresh key
    // and empty numerator cache. Neither participates in the input identity.
    microbiome_report_key: std::sync::Arc<()>,
    region_travel_multiplier_q20: AlignedColumn<u32>,
    region_cessation_multiplier_q20: AlignedColumn<u32>,
    region_mortality_log_odds_q20: AlignedColumn<i32>,
    region_sepsis_log_odds_q20: AlignedColumn<i32>,
    region_antibiotic_initiation_log_odds_q20: AlignedColumn<i32>,
    region_hospitalization_log_odds_q20: AlignedColumn<i32>,
    mortality_background_baseline_log_odds_q20: i32,
    mortality_age_linear_log_odds_q20: i32,
    mortality_age_quadratic_log_odds_q20: i32,
    mortality_immunosuppressed_log_odds_q20: i32,
    mortality_hospitalized_log_odds_q20: i32,
    hospitalization_base_log_odds_q20: i32,
    hospitalization_age_linear_log_odds_q20: i32,
    hospitalization_sepsis_log_odds_q20: i32,
    hospitalization_symptomatic_log_odds_q20: i32,
    hospitalization_resistance_log_odds_q20: i32,
    hospitalization_symptomatic_threshold_q20: u32,
    hospitalization_recovery_rate_q32: u32,
    hospitalization_max_days_q20: u32,
    hospitalization_prevent_discharge_with_sepsis_q32: u32,
    demographic_cdf_q32: AlignedColumn<u32>,
    demographic_age_min_day: AlignedColumn<i32>,
    demographic_age_span_day: AlignedColumn<u32>,
    demographic_region_index: AlignedColumn<u16>,
    bacteria_vaccine_availability_year_q20: AlignedColumn<u32>,
    bacteria_vaccine_birth_coverage_q32: AlignedColumn<u32>,
    bacteria_vaccine_rollout_years_q20: AlignedColumn<u32>,
    birth_vaccination_bacteria: Box<[u8]>,
    bacteria_lane_pressure_seed_u16: AlignedColumn<u16>,
    bacteria_lane_pressure_seed_u32: AlignedColumn<u32>,
    pair_pressure_coeff_u16: AlignedColumn<u16>,
    pair_resistance_coeff_u16: AlignedColumn<u16>,
    pair_activity_coeff_u16: AlignedColumn<u16>,
    pair_exposure_seed_coeff_u16: AlignedColumn<u16>,
    pair_activity_sub_coeff_u16: AlignedColumn<u16>,
    fingerprint: u64,
}

impl V3ScientificProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.usize("dimension.bacteria", self.bacteria_count);
        identity.usize("dimension.drug", self.drug_count);
        identity.usize("dimension.mechanism", self.mechanism_count);
        identity.usize("dimension.region", self.region_count);
        identity.usize("dimension.syndrome", self.syndrome_count);
        identity.strings("roster.bacteria[bacteria]", &BACTERIA_LIST);
        identity.strings("roster.drug[drug]", &DRUG_SHORT_NAMES);
        let mechanism_names = ResistanceMechanism::all()
            .iter()
            .map(ResistanceMechanism::as_str)
            .collect::<Vec<_>>();
        identity.strings("roster.mechanism[mechanism]", &mechanism_names);
        let region_names = REGION_ORDER.iter().map(Region::as_str).collect::<Vec<_>>();
        identity.strings("roster.region[region]", &region_names);
        identity.u64(
            "output.death_model_scope_bacteria_mask",
            self.death_model_scope_bacteria_mask,
        );
        identity.u32_slice(
            "drug.initial_level_q20[drug]",
            self.drug_initial_level_q20.as_slice(),
        );
        identity.u32_slice(
            "drug.decay_per_day_q32[drug]",
            self.drug_decay_per_day_q32.as_slice(),
        );
        identity.u32_slice(
            "drug.toxicity_hazard_q20[drug]",
            self.drug_toxicity_hazard_q20.as_slice(),
        );
        identity.u32_slice(
            "drug.toxicity_reservoir_decay_q32[drug]",
            self.drug_toxicity_reservoir_decay_q32.as_slice(),
        );
        identity.i32_slice(
            "drug.microbiome_disruption_log_odds_q20[drug]",
            self.drug_microbiome_disruption_log_odds_q20.as_slice(),
        );
        identity.u32_slice(
            "drug.introduction_day[drug]",
            self.drug_introduction_day.as_slice(),
        );
        identity.f64_slice(
            "bacteria.base_growth_f64[bacteria]",
            self.bacteria_base_growth.as_slice(),
        );
        identity.f64_slice(
            "bacteria.initial_level_f64[bacteria]",
            self.bacteria_initial_level.as_slice(),
        );
        identity.f64_slice(
            "bacteria.maximum_level_f64[bacteria]",
            self.bacteria_max_level.as_slice(),
        );
        identity.i32_slice(
            "bacteria.base_growth_q20[bacteria]",
            self.bacteria_base_growth_q20.as_slice(),
        );
        identity.u32_slice(
            "bacteria.initial_level_q20[bacteria]",
            self.bacteria_initial_level_q20.as_slice(),
        );
        identity.u32_slice(
            "bacteria.maximum_level_q20[bacteria]",
            self.bacteria_max_level_q20.as_slice(),
        );
        identity.u32_slice(
            "bacteria.microbiome_clearance_q32[bacteria]",
            self.bacteria_microbiome_clearance_q32.as_slice(),
        );
        identity.f64_slice(
            "bacteria.microbiome_clearance_base_log_odds[bacteria]",
            self.bacteria_microbiome_clearance_base_log_odds.as_slice(),
        );
        identity.f64(
            "carriage.duration_log_odds_coefficient",
            self.carriage_duration_log_odds_coefficient,
        );
        identity.f64(
            "carriage.duration_max_log_odds_effect",
            self.carriage_duration_max_log_odds_effect,
        );
        identity.f64(
            "clearance.antibiotic_log_odds_per_unit_activity",
            self.antibiotic_clearance_log_odds_per_unit_activity,
        );
        identity.i32_slice(
            "sepsis.baseline_log_odds_q20[bacteria]",
            self.bacteria_sepsis_baseline_log_odds_q20.as_slice(),
        );
        identity.i32_slice(
            "sepsis.level_log_odds_q20[bacteria]",
            self.bacteria_sepsis_level_log_odds_q20.as_slice(),
        );
        identity.i32_slice(
            "sepsis.age_log_odds_q20[bacteria,age_bucket]",
            self.bacteria_sepsis_age_log_odds_q20.as_slice(),
        );
        identity.i32_slice(
            "symptom.base_log_odds_q20[bacteria]",
            self.bacteria_symptom_base_log_odds_q20.as_slice(),
        );
        identity.u32_slice(
            "symptom.threshold_q20[bacteria]",
            self.bacteria_symptom_threshold_q20.as_slice(),
        );
        identity.i32_slice(
            "symptom.level_log_odds_q20[bacteria]",
            self.bacteria_symptom_level_log_odds_q20.as_slice(),
        );
        identity.f64_slice("potency.value[bacteria,drug]", self.pair_potency.as_slice());
        for bacteria in 0..self.bacteria_count {
            for drug in 0..self.drug_count {
                assert_eq!(
                    self.pair_potency.as_slice()[bacteria * self.drug_count + drug].to_bits(),
                    self.pair_potency_by_drug.as_slice()[drug * self.bacteria_count + bacteria]
                        .to_bits(),
                    "transposed potency cache must preserve the logical potency surface"
                );
            }
        }
        identity.u16_slice(
            "potency.value_q16[bacteria,drug]",
            self.pair_potency_q16.as_slice(),
        );
        identity.f64_slice(
            "syndrome.growth_multiplier[syndrome]",
            self.syndrome_growth_multiplier.as_slice(),
        );
        identity.f64_slice(
            "syndrome.drug_penetration[syndrome,drug]",
            self.syndrome_drug_penetration.as_slice(),
        );
        identity.f64_slice(
            "growth.age_multiplier[age_bucket]",
            &self.bacteria_growth_age_multiplier,
        );
        identity.f64(
            "growth.immunodeficiency_multiplier",
            self.bacteria_growth_immunodeficiency_multiplier,
        );
        identity.f64(
            "growth.drug_activity_level_multiplier",
            self.drug_activity_to_bacteria_level_multiplier,
        );
        identity.f64(
            "prevention.antibiotic_infection_efficacy",
            self.antibiotic_infection_prevention_efficacy,
        );
        identity.f64("clearance.base_log_odds", self.clearance_base_log_odds);
        identity.f64_slice(
            "clearance.bacteria_log_odds_adjustment[bacteria]",
            self.clearance_bacteria_log_odds_adjustment.as_slice(),
        );
        identity.f64_slice(
            "clearance.age_log_odds_adjustment[age_bucket]",
            &self.clearance_age_log_odds_by_age_bucket,
        );
        identity.f64(
            "clearance.immunodeficient_log_odds_adjustment",
            self.clearance_immunodeficient_log_odds_adjustment,
        );
        identity.f64(
            "clearance.level_log_odds_per_unit",
            self.clearance_level_log_odds_per_unit,
        );
        identity.u32_slice(
            "treatment.initiation_multiplier_q20[bacteria,drug]",
            self.pair_initiation_multiplier_q20.as_slice(),
        );
        identity.i32_slice(
            "treatment.mic_lt2_threshold_q20[bacteria,drug]",
            self.pair_mic_lt2_threshold_q20.as_slice(),
        );
        identity.u32_slice(
            "resistance.reversion_q32[mechanism]",
            self.mechanism_reversion_q32.as_slice(),
        );
        identity.u32_slice(
            "resistance.emergence_q32[bacteria,mechanism]",
            self.mechanism_emergence_by_bacteria_q32.as_slice(),
        );
        identity.f64("resistance.maximum_level", self.max_resistance_level);
        identity.f64(
            "resistance.microbiome_majority_threshold",
            self.microbiome_majority_threshold,
        );
        identity.u8_slice(
            "resistance.mechanism_applicability[mechanism,bacteria,drug]",
            self.mechanism_applicability.as_slice(),
        );
        identity.f64_slice(
            "resistance.mechanism_enhancement[mechanism,drug]",
            self.mechanism_enhancement_by_drug.as_slice(),
        );
        identity.u64_slice(
            "resistance.host_eligible_mask[bacteria]",
            self.host_eligible_mechanism_mask_by_bacteria.as_slice(),
        );
        identity.u64_slice(
            "resistance.de_novo_mask[bacteria]",
            self.de_novo_mechanism_mask_by_bacteria.as_slice(),
        );
        identity.u64_slice(
            "resistance.hgt_recipient_mask[bacteria]",
            self.hgt_recipient_mechanism_mask_by_bacteria.as_slice(),
        );
        identity.u64_slice(
            "microbiome.resistance_selector[bacteria,drug]",
            self.microbiome_resistance_selector_by_pair.as_slice(),
        );
        identity.u32_slice(
            "microbiome.resistance_offset[bacteria,drug]",
            self.microbiome_resistance_offset_by_pair.as_slice(),
        );
        identity.f64_slice(
            "microbiome.resistance_value[compact_state]",
            self.microbiome_resistance_values.as_slice(),
        );
        identity.u32_slice(
            "region.travel_multiplier_q20[region]",
            self.region_travel_multiplier_q20.as_slice(),
        );
        identity.u32_slice(
            "region.cessation_multiplier_q20[region]",
            self.region_cessation_multiplier_q20.as_slice(),
        );
        identity.i32_slice(
            "region.mortality_log_odds_q20[region]",
            self.region_mortality_log_odds_q20.as_slice(),
        );
        identity.i32_slice(
            "region.sepsis_log_odds_q20[region]",
            self.region_sepsis_log_odds_q20.as_slice(),
        );
        identity.i32_slice(
            "region.antibiotic_initiation_log_odds_q20[region]",
            self.region_antibiotic_initiation_log_odds_q20.as_slice(),
        );
        identity.i32_slice(
            "region.hospitalization_log_odds_q20[region]",
            self.region_hospitalization_log_odds_q20.as_slice(),
        );
        identity.i32(
            "mortality.background_baseline_log_odds_q20",
            self.mortality_background_baseline_log_odds_q20,
        );
        identity.i32(
            "mortality.age_linear_log_odds_q20",
            self.mortality_age_linear_log_odds_q20,
        );
        identity.i32(
            "mortality.age_quadratic_log_odds_q20",
            self.mortality_age_quadratic_log_odds_q20,
        );
        identity.i32(
            "mortality.immunosuppressed_log_odds_q20",
            self.mortality_immunosuppressed_log_odds_q20,
        );
        identity.i32(
            "mortality.hospitalized_log_odds_q20",
            self.mortality_hospitalized_log_odds_q20,
        );
        identity.i32(
            "hospitalization.base_log_odds_q20",
            self.hospitalization_base_log_odds_q20,
        );
        identity.i32(
            "hospitalization.age_linear_log_odds_q20",
            self.hospitalization_age_linear_log_odds_q20,
        );
        identity.i32(
            "hospitalization.sepsis_log_odds_q20",
            self.hospitalization_sepsis_log_odds_q20,
        );
        identity.i32(
            "hospitalization.symptomatic_log_odds_q20",
            self.hospitalization_symptomatic_log_odds_q20,
        );
        identity.i32(
            "hospitalization.resistance_log_odds_q20",
            self.hospitalization_resistance_log_odds_q20,
        );
        identity.u32(
            "hospitalization.symptomatic_threshold_q20",
            self.hospitalization_symptomatic_threshold_q20,
        );
        identity.u32(
            "hospitalization.recovery_rate_q32",
            self.hospitalization_recovery_rate_q32,
        );
        identity.u32(
            "hospitalization.maximum_days_q20",
            self.hospitalization_max_days_q20,
        );
        identity.u32(
            "hospitalization.prevent_discharge_with_sepsis_q32",
            self.hospitalization_prevent_discharge_with_sepsis_q32,
        );
        identity.u32_slice(
            "demography.cdf_q32[band]",
            self.demographic_cdf_q32.as_slice(),
        );
        identity.i32_slice(
            "demography.age_min_day[band]",
            self.demographic_age_min_day.as_slice(),
        );
        identity.u32_slice(
            "demography.age_span_day[band]",
            self.demographic_age_span_day.as_slice(),
        );
        identity.u16_slice(
            "demography.region_index[band]",
            self.demographic_region_index.as_slice(),
        );
        identity.u32_slice(
            "vaccination.availability_year_q20[bacteria]",
            self.bacteria_vaccine_availability_year_q20.as_slice(),
        );
        identity.u32_slice(
            "vaccination.birth_coverage_q32[bacteria]",
            self.bacteria_vaccine_birth_coverage_q32.as_slice(),
        );
        identity.u32_slice(
            "vaccination.rollout_years_q20[bacteria]",
            self.bacteria_vaccine_rollout_years_q20.as_slice(),
        );
        identity.u8_slice(
            "vaccination.birth_bacteria_index[entry]",
            &self.birth_vaccination_bacteria,
        );
        identity.u16_slice(
            "kernel.bacteria_lane_pressure_seed[bacteria]",
            self.bacteria_lane_pressure_seed_u16.as_slice(),
        );
        assert_eq!(
            self.bacteria_lane_pressure_seed_u32.as_slice(),
            self.bacteria_lane_pressure_seed_u16
                .as_slice()
                .iter()
                .copied()
                .map(u32::from)
                .collect::<Vec<_>>(),
            "widened bacteria pressure seed cache must preserve logical values"
        );
        identity.u16_slice(
            "kernel.pressure_coefficient[bacteria,drug]",
            self.pair_pressure_coeff_u16.as_slice(),
        );
        identity.u16_slice(
            "kernel.resistance_coefficient[bacteria,drug]",
            self.pair_resistance_coeff_u16.as_slice(),
        );
        identity.u16_slice(
            "kernel.activity_coefficient[bacteria,drug]",
            self.pair_activity_coeff_u16.as_slice(),
        );
        identity.u16_slice(
            "kernel.exposure_seed_coefficient[bacteria,drug]",
            self.pair_exposure_seed_coeff_u16.as_slice(),
        );
        identity.u16_slice(
            "kernel.activity_sub_coefficient[bacteria,drug]",
            self.pair_activity_sub_coeff_u16.as_slice(),
        );
        identity.finish("core_science")
    }

    pub fn from_default_store() -> Self {
        Self::from_parameter_store(parameter_store())
    }

    pub fn from_parameter_store(params: &ParameterStore) -> Self {
        let bacteria_count = BACTERIA_LIST.len();
        let drug_count = DRUG_SHORT_NAMES.len();
        let mechanism_count = ResistanceMechanism::all().len();
        let region_count = REGION_ORDER.len();
        let syndrome_count = SYNDROME_COUNT;
        let pair_count = bacteria_count.saturating_mul(drug_count);
        let mechanism_bacteria_count = bacteria_count.saturating_mul(mechanism_count);
        let microbiome_majority_threshold = params
            .required_numeric("microbiome_majority_threshold")
            .max(0.0);
        assert!(
            mechanism_count <= u64::BITS as usize,
            "v3 mechanism masks require at most 64 mechanisms"
        );
        assert!(
            bacteria_count <= u64::BITS as usize,
            "v3 death-output scope requires at most 64 bacteria"
        );
        let death_model_scope_bacteria_mask = BACTERIA_LIST
            .iter()
            .enumerate()
            .filter(|(_, name)| {
                !matches!(
                    **name,
                    "helicobacter_pylori" | "mdr_mycobacterium_tuberculosis"
                )
            })
            .fold(0u64, |mask, (bacteria, _)| mask | (1u64 << bacteria));

        let mut drug_initial_level_q20 = AlignedColumn::filled(drug_count, 0u32);
        let mut drug_decay_per_day_q32 = AlignedColumn::filled(drug_count, 0u32);
        let mut drug_toxicity_hazard_q20 = AlignedColumn::filled(drug_count, 0u32);
        let mut drug_toxicity_reservoir_decay_q32 = AlignedColumn::filled(drug_count, 0u32);
        let mut drug_microbiome_disruption_log_odds_q20 = AlignedColumn::filled(drug_count, 0i32);
        let mut drug_introduction_day = AlignedColumn::filled(drug_count, u32::MAX);
        for drug_idx in 0..drug_count {
            drug_initial_level_q20.as_mut_slice()[drug_idx] =
                positive_value_to_q20(params.drug.initial_level(drug_idx));
            drug_decay_per_day_q32.as_mut_slice()[drug_idx] =
                half_life_days_to_remaining_q32(params.drug.half_life_days(drug_idx));
            drug_toxicity_hazard_q20.as_mut_slice()[drug_idx] =
                positive_value_to_q20(params.drug.toxicity_death_hazard_per_unit_level(drug_idx));
            drug_toxicity_reservoir_decay_q32.as_mut_slice()[drug_idx] =
                half_life_days_to_remaining_q32(
                    params.drug.toxicity_reservoir_half_life_days(drug_idx),
                );
            drug_microbiome_disruption_log_odds_q20.as_mut_slice()[drug_idx] =
                signed_value_to_q20(params.drug.microbiome_disruption_log_odds(drug_idx));
            drug_introduction_day.as_mut_slice()[drug_idx] = params
                .required_drug_introduction_day(DRUG_SHORT_NAMES[drug_idx])
                .min(u32::MAX as usize)
                as u32;
        }

        let mut bacteria_base_growth = AlignedColumn::filled(bacteria_count, 0.0f64);
        let mut bacteria_initial_level = AlignedColumn::filled(bacteria_count, 0.0f64);
        let mut bacteria_max_level = AlignedColumn::filled(bacteria_count, 0.0f64);
        let mut bacteria_base_growth_q20 = AlignedColumn::filled(bacteria_count, 0i32);
        let mut bacteria_initial_level_q20 = AlignedColumn::filled(bacteria_count, 0u32);
        let mut bacteria_max_level_q20 = AlignedColumn::filled(bacteria_count, 0u32);
        let mut bacteria_microbiome_clearance_q32 = AlignedColumn::filled(bacteria_count, 0u32);
        let mut bacteria_microbiome_clearance_base_log_odds =
            AlignedColumn::filled(bacteria_count, 0.0f64);
        let mut bacteria_sepsis_baseline_log_odds_q20 = AlignedColumn::filled(bacteria_count, 0i32);
        let mut bacteria_sepsis_level_log_odds_q20 = AlignedColumn::filled(bacteria_count, 0i32);
        let mut bacteria_sepsis_age_log_odds_q20 =
            AlignedColumn::filled(bacteria_count * SEPSIS_AGE_CATEGORY_SAMPLE_DAYS.len(), 0i32);
        let mut bacteria_symptom_base_log_odds_q20 = AlignedColumn::filled(bacteria_count, 0i32);
        let mut bacteria_symptom_threshold_q20 = AlignedColumn::filled(bacteria_count, 0u32);
        let mut bacteria_symptom_level_log_odds_q20 = AlignedColumn::filled(bacteria_count, 0i32);
        let mut bacteria_vaccine_availability_year_q20 =
            AlignedColumn::filled(bacteria_count, 0u32);
        let mut bacteria_vaccine_birth_coverage_q32 = AlignedColumn::filled(bacteria_count, 0u32);
        let mut bacteria_vaccine_rollout_years_q20 = AlignedColumn::filled(bacteria_count, 0u32);
        let mut birth_vaccination_bacteria = Vec::new();
        let mut bacteria_lane_pressure_seed_u16 = AlignedColumn::filled(bacteria_count, 0u16);
        let mut bacteria_lane_pressure_seed_u32 = AlignedColumn::filled(bacteria_count, 0u32);
        for bacteria_idx in 0..bacteria_count {
            let base_growth = params.bacteria.base_level_change(bacteria_idx);
            let initial_level = params.bacteria.initial_infection_level(bacteria_idx);
            let max_level = params.bacteria.max_level(bacteria_idx);
            bacteria_base_growth.as_mut_slice()[bacteria_idx] = base_growth;
            bacteria_initial_level.as_mut_slice()[bacteria_idx] = initial_level;
            bacteria_max_level.as_mut_slice()[bacteria_idx] = max_level;
            bacteria_base_growth_q20.as_mut_slice()[bacteria_idx] =
                signed_value_to_q20(base_growth);
            bacteria_initial_level_q20.as_mut_slice()[bacteria_idx] =
                positive_value_to_q20(initial_level);
            bacteria_max_level_q20.as_mut_slice()[bacteria_idx] = positive_value_to_q20(max_level);
            let microbiome_clearance_probability = params
                .bacteria
                .microbiome_clearance_probability_per_day(bacteria_idx);
            bacteria_microbiome_clearance_q32.as_mut_slice()[bacteria_idx] =
                unit_to_q32(microbiome_clearance_probability);
            let bounded_clearance_probability =
                microbiome_clearance_probability.clamp(1e-12, 1.0 - 1e-12);
            bacteria_microbiome_clearance_base_log_odds.as_mut_slice()[bacteria_idx] =
                (bounded_clearance_probability / (1.0 - bounded_clearance_probability)).ln();
            bacteria_sepsis_baseline_log_odds_q20.as_mut_slice()[bacteria_idx] =
                signed_value_to_q20(params.bacteria.sepsis_baseline_log_odds(bacteria_idx));
            bacteria_sepsis_level_log_odds_q20.as_mut_slice()[bacteria_idx] = signed_value_to_q20(
                params
                    .bacteria
                    .sepsis_log_odds_infection_level(bacteria_idx),
            );
            for (age_idx, age_days) in SEPSIS_AGE_CATEGORY_SAMPLE_DAYS.iter().copied().enumerate() {
                bacteria_sepsis_age_log_odds_q20.as_mut_slice()
                    [bacteria_idx * SEPSIS_AGE_CATEGORY_SAMPLE_DAYS.len() + age_idx] =
                    signed_value_to_q20(params.age_dependent_bacteria_sepsis_risk_log_odds(
                        BACTERIA_LIST[bacteria_idx],
                        age_days,
                    ));
            }
            bacteria_symptom_base_log_odds_q20.as_mut_slice()[bacteria_idx] =
                signed_value_to_q20(params.bacteria.symptom_onset_base_log_odds(bacteria_idx));
            bacteria_symptom_threshold_q20.as_mut_slice()[bacteria_idx] =
                positive_value_to_q20(params.bacteria.symptom_onset_threshold_level(bacteria_idx));
            bacteria_symptom_level_log_odds_q20.as_mut_slice()[bacteria_idx] = signed_value_to_q20(
                params
                    .bacteria
                    .symptom_onset_log_odds_per_level_unit(bacteria_idx),
            );
            if let Some(vaccine_idx) =
                crate::config::VaccinationParameters::vaccine_index_for_bacteria(
                    BACTERIA_LIST[bacteria_idx],
                )
            {
                birth_vaccination_bacteria.push(
                    bacteria_idx
                        .try_into()
                        .expect("v3 vaccination bacteria index exceeds u8"),
                );
                bacteria_vaccine_availability_year_q20.as_mut_slice()[bacteria_idx] =
                    positive_value_to_q20(params.vaccination.availability_year(vaccine_idx));
                bacteria_vaccine_birth_coverage_q32.as_mut_slice()[bacteria_idx] =
                    unit_to_q32(params.vaccination.birth_coverage_target(vaccine_idx));
                bacteria_vaccine_rollout_years_q20.as_mut_slice()[bacteria_idx] =
                    positive_value_to_q20(params.vaccination.rollout_years(vaccine_idx));
            }
            let growth = bacteria_base_growth_q20.as_slice()[bacteria_idx] as u32 as u16;
            let clearance =
                (bacteria_microbiome_clearance_q32.as_slice()[bacteria_idx] >> 16) as u16;
            let vaccine =
                (bacteria_vaccine_birth_coverage_q32.as_slice()[bacteria_idx] >> 16) as u16;
            let pressure_seed =
                growth.wrapping_add(clearance.rotate_left(3)) ^ vaccine.rotate_right(5);
            bacteria_lane_pressure_seed_u16.as_mut_slice()[bacteria_idx] = pressure_seed;
            bacteria_lane_pressure_seed_u32.as_mut_slice()[bacteria_idx] = u32::from(pressure_seed);
        }

        let mut pair_potency = AlignedColumn::filled(pair_count, 0.0f64);
        let mut pair_potency_by_drug = AlignedColumn::filled(pair_count, 0.0f64);
        let mut pair_potency_q16 = AlignedColumn::filled(pair_count, 0u16);
        let mut pair_initiation_multiplier_q20 = AlignedColumn::filled(pair_count, 0u32);
        let mut pair_mic_lt2_threshold_q20 = AlignedColumn::filled(pair_count, 0i32);
        for bacteria_idx in 0..bacteria_count {
            for drug_idx in 0..drug_count {
                let pair_idx = Self::pair_index_for(drug_count, bacteria_idx, drug_idx);
                let potency = params.drug_bacteria.potency(bacteria_idx, drug_idx);
                pair_potency.as_mut_slice()[pair_idx] = potency;
                pair_potency_by_drug.as_mut_slice()[drug_idx * bacteria_count + bacteria_idx] =
                    potency;
                pair_potency_q16.as_mut_slice()[pair_idx] = unit_to_q16(potency);
                pair_initiation_multiplier_q20.as_mut_slice()[pair_idx] = positive_value_to_q20(
                    params
                        .drug_bacteria
                        .initiation_multiplier(bacteria_idx, drug_idx),
                );
                pair_mic_lt2_threshold_q20.as_mut_slice()[pair_idx] = signed_value_to_q20(
                    params
                        .drug_bacteria
                        .mic_lt2_threshold(bacteria_idx, drug_idx),
                );
            }
        }
        let mut syndrome_growth_multiplier = AlignedColumn::filled(syndrome_count, 0.0f64);
        let mut syndrome_drug_penetration =
            AlignedColumn::filled(syndrome_count * drug_count, 0.0f64);
        for syndrome_idx in 0..syndrome_count {
            syndrome_growth_multiplier.as_mut_slice()[syndrome_idx] =
                params.syndrome.bacteria_growth_multiplier(syndrome_idx);
            for drug_idx in 0..drug_count {
                syndrome_drug_penetration.as_mut_slice()[syndrome_idx * drug_count + drug_idx] =
                    params.syndrome.drug_penetration(syndrome_idx, drug_idx);
            }
        }
        let bacteria_growth_age_multiplier = [
            params.globals.bacteria_growth_age_multiplier_infant,
            params.globals.bacteria_growth_age_multiplier_child,
            params.globals.bacteria_growth_age_multiplier_adult,
            params.globals.bacteria_growth_age_multiplier_elderly,
        ];
        let bacteria_growth_immunodeficiency_multiplier =
            params.globals.bacteria_growth_immunodeficiency_multiplier;
        let drug_activity_to_bacteria_level_multiplier =
            params.globals.drug_activity_to_bacteria_level_multiplier;
        let antibiotic_infection_prevention_efficacy = params
            .globals
            .antibiotic_infection_prevention_efficacy
            .clamp(0.0, 1.0);
        let carriage_duration_log_odds_coefficient =
            params.globals.carriage_duration_log_odds_coefficient;
        let carriage_duration_max_log_odds_effect =
            params.globals.carriage_duration_max_log_odds_effect;
        let antibiotic_clearance_log_odds_per_unit_activity = params
            .globals
            .antibiotic_clearance_log_odds_per_unit_activity;
        let clearance_base_log_odds = params.clearance.base_log_odds();
        let mut clearance_bacteria_log_odds_adjustment =
            AlignedColumn::filled(bacteria_count, 0.0f64);
        for bacteria_idx in 0..bacteria_count {
            clearance_bacteria_log_odds_adjustment.as_mut_slice()[bacteria_idx] =
                params.clearance.bacteria_log_odds_adjustment(bacteria_idx);
        }
        let clearance_age_log_odds_by_age_bucket = CLEARANCE_AGE_SAMPLE_DAYS
            .map(|age_days| params.clearance.age_log_odds_adjustment(age_days));
        let clearance_immunodeficient_log_odds_adjustment =
            params.clearance.immunodeficient_log_odds_adjustment();
        let clearance_level_log_odds_per_unit = params.clearance.level_log_odds_effect(1.0);

        let mut mechanism_reversion_q32 = AlignedColumn::filled(mechanism_count, 0u32);
        let mut mechanism_emergence_by_bacteria_q32 =
            AlignedColumn::filled(mechanism_bacteria_count, 0u32);
        for mechanism_idx in 0..mechanism_count {
            mechanism_reversion_q32.as_mut_slice()[mechanism_idx] =
                unit_to_q32(params.resistance_mechanism.reversion_rate(mechanism_idx));
            for bacteria_idx in 0..bacteria_count {
                let idx = Self::mechanism_bacteria_index_for(
                    mechanism_count,
                    bacteria_idx,
                    mechanism_idx,
                );
                mechanism_emergence_by_bacteria_q32.as_mut_slice()[idx] = unit_to_q32(
                    params
                        .bacteria_mechanism_emergence
                        .rate(bacteria_idx, mechanism_idx),
                );
            }
        }
        let max_resistance_level = params.globals.max_resistance_level;
        let parameter_key_cache = ParameterKeyCache::from_store(params);
        let mut mechanism_applicability =
            AlignedColumn::filled(mechanism_count * bacteria_count * drug_count, 0u8);
        let mut mechanism_enhancement_by_drug =
            AlignedColumn::filled(mechanism_count * drug_count, 0.0f64);
        for mechanism_idx in 0..mechanism_count {
            for drug_idx in 0..drug_count {
                mechanism_enhancement_by_drug.as_mut_slice()
                    [mechanism_idx * drug_count + drug_idx] = params
                    .resistance_mechanism
                    .enhancement_multiplier(mechanism_idx, DRUG_CLASS_LOOKUP[drug_idx]);
                for bacteria_idx in 0..bacteria_count {
                    let idx =
                        ((mechanism_idx * bacteria_count + bacteria_idx) * drug_count) + drug_idx;
                    mechanism_applicability.as_mut_slice()[idx] =
                        u8::from(parameter_key_cache.mechanism_applicable(
                            mechanism_idx,
                            bacteria_idx,
                            drug_idx,
                        ));
                }
            }
        }
        let mut host_eligible_mechanism_mask_by_bacteria =
            AlignedColumn::filled(bacteria_count, 0u64);
        let mut de_novo_mechanism_mask_by_bacteria = AlignedColumn::filled(bacteria_count, 0u64);
        let mut hgt_recipient_mechanism_mask_by_bacteria =
            AlignedColumn::filled(bacteria_count, 0u64);
        for bacteria_idx in 0..bacteria_count {
            host_eligible_mechanism_mask_by_bacteria.as_mut_slice()[bacteria_idx] = params
                .bacteria_mechanism_status
                .host_eligible_mask(bacteria_idx);
            de_novo_mechanism_mask_by_bacteria.as_mut_slice()[bacteria_idx] =
                params.bacteria_mechanism_status.de_novo_mask(bacteria_idx);
            hgt_recipient_mechanism_mask_by_bacteria.as_mut_slice()[bacteria_idx] = params
                .bacteria_mechanism_status
                .hgt_recipient_mask(bacteria_idx);
        }
        let (
            microbiome_resistance_selector_by_pair,
            microbiome_resistance_offset_by_pair,
            microbiome_resistance_values,
        ) = build_microbiome_resistance_lookup(
            bacteria_count,
            drug_count,
            mechanism_count,
            max_resistance_level,
            mechanism_applicability.as_slice(),
            mechanism_enhancement_by_drug.as_slice(),
        );
        let mut pair_pressure_coeff_u16 = AlignedColumn::filled(pair_count, 0u16);
        let mut pair_resistance_coeff_u16 = AlignedColumn::filled(pair_count, 0u16);
        let mut pair_activity_coeff_u16 = AlignedColumn::filled(pair_count, 0u16);
        let mut pair_exposure_seed_coeff_u16 = AlignedColumn::filled(pair_count, 0u16);
        let mut pair_activity_sub_coeff_u16 = AlignedColumn::filled(pair_count, 0u16);
        for bacteria_idx in 0..bacteria_count {
            let bacteria_seed = bacteria_lane_pressure_seed_u16.as_slice()[bacteria_idx];
            for drug_idx in 0..drug_count {
                let pair_idx = Self::pair_index_for(drug_count, bacteria_idx, drug_idx);
                let mechanism_idx =
                    (bacteria_idx.wrapping_mul(17).wrapping_add(drug_idx)) % mechanism_count.max(1);
                let mechanism_slot = Self::mechanism_bacteria_index_for(
                    mechanism_count,
                    bacteria_idx,
                    mechanism_idx,
                );
                let potency = pair_potency_q16.as_slice()[pair_idx];
                let initiation = (pair_initiation_multiplier_q20.as_slice()[pair_idx] >> 12) as u16;
                let decay = (drug_decay_per_day_q32.as_slice()[drug_idx] >> 16) as u16;
                let emergence =
                    (mechanism_emergence_by_bacteria_q32.as_slice()[mechanism_slot] >> 16) as u16;
                let mic = pair_mic_lt2_threshold_q20.as_slice()[pair_idx] as u32 as u16;
                pair_pressure_coeff_u16.as_mut_slice()[pair_idx] = potency
                    .wrapping_add(initiation)
                    .wrapping_add(decay.rotate_right((drug_idx % 15) as u32))
                    .wrapping_add(emergence)
                    ^ bacteria_seed;
                pair_resistance_coeff_u16.as_mut_slice()[pair_idx] =
                    emergence.rotate_left(2).wrapping_add(mic.rotate_right(3))
                        ^ potency.rotate_left((bacteria_idx % 15) as u32);
                let activity_coeff = decay
                    .rotate_right(3)
                    .wrapping_add(initiation.rotate_left(1))
                    ^ bacteria_seed.rotate_left((drug_idx % 15) as u32);
                pair_activity_coeff_u16.as_mut_slice()[pair_idx] = activity_coeff;
                pair_exposure_seed_coeff_u16.as_mut_slice()[pair_idx] =
                    bacteria_seed.rotate_left((drug_idx % 15) as u32);
                pair_activity_sub_coeff_u16.as_mut_slice()[pair_idx] =
                    activity_coeff.rotate_right(3);
            }
        }

        let mut region_travel_multiplier_q20 = AlignedColumn::filled(region_count, 0u32);
        let mut region_cessation_multiplier_q20 = AlignedColumn::filled(region_count, 0u32);
        let mut region_mortality_log_odds_q20 = AlignedColumn::filled(region_count, 0i32);
        let mut region_sepsis_log_odds_q20 = AlignedColumn::filled(region_count, 0i32);
        let mut region_antibiotic_initiation_log_odds_q20 =
            AlignedColumn::filled(region_count, 0i32);
        let mut region_hospitalization_log_odds_q20 = AlignedColumn::filled(region_count, 0i32);
        for (region_idx, region) in REGION_ORDER.iter().copied().enumerate() {
            region_travel_multiplier_q20.as_mut_slice()[region_idx] =
                positive_value_to_q20(params.region.travel_multiplier(region));
            region_cessation_multiplier_q20.as_mut_slice()[region_idx] =
                positive_value_to_q20(params.region.cessation_multiplier(region));
            region_mortality_log_odds_q20.as_mut_slice()[region_idx] =
                signed_value_to_q20(params.region.mortality_log_odds(region));
            region_sepsis_log_odds_q20.as_mut_slice()[region_idx] =
                signed_value_to_q20(params.region.sepsis_recovery_log_odds(region));
            region_antibiotic_initiation_log_odds_q20.as_mut_slice()[region_idx] =
                signed_value_to_q20(params.region.antibiotic_initiation_log_odds(region));
            region_hospitalization_log_odds_q20.as_mut_slice()[region_idx] =
                signed_value_to_q20(params.region.hospitalization_log_odds(region));
        }
        let mortality_background_baseline_log_odds_q20 =
            signed_value_to_q20(params.globals.background_mortality_baseline_log_odds);
        let mortality_age_linear_log_odds_q20 =
            signed_value_to_q20(params.globals.log_odds_mortality_per_year_of_age);
        let mortality_age_quadratic_log_odds_q20 =
            signed_value_to_q20(params.globals.log_odds_mortality_per_year_of_age_squared);
        let mortality_immunosuppressed_log_odds_q20 =
            signed_value_to_q20(params.globals.log_odds_mortality_immunosuppressed);
        let mortality_hospitalized_log_odds_q20 =
            signed_value_to_q20(params.globals.log_odds_mortality_hospitalized);
        let hospitalization_base_log_odds_q20 =
            signed_value_to_q20(params.globals.hospitalization_base_log_odds);
        let hospitalization_age_linear_log_odds_q20 =
            signed_value_to_q20(params.globals.hospitalization_log_odds_per_age_year);
        let hospitalization_sepsis_log_odds_q20 =
            signed_value_to_q20(params.globals.hospitalization_log_odds_sepsis);
        let hospitalization_symptomatic_log_odds_q20 = signed_value_to_q20(
            params
                .globals
                .hospitalization_log_odds_symptomatic_infection,
        );
        let hospitalization_resistance_log_odds_q20 = signed_value_to_q20(
            params
                .globals
                .hospitalization_log_odds_serious_resistance_test_positive,
        );
        let hospitalization_symptomatic_threshold_q20 = positive_value_to_q20(
            params
                .globals
                .hospitalization_symptomatic_infection_level_threshold,
        );
        let hospitalization_recovery_rate_q32 =
            unit_to_q32(params.globals.hospital_recovery_rate_per_day);
        let hospitalization_max_days_q20 = positive_value_to_q20(params.globals.hospital_max_days);
        let hospitalization_prevent_discharge_with_sepsis_q32 =
            unit_to_q32(params.globals.hospital_prevent_discharge_with_sepsis);

        let demographic_bucket_count =
            DEMOGRAPHIC_REGION_ORDER.len() * DEMOGRAPHIC_AGE_BANDS_DAYS.len();
        let mut demographic_cdf_q32 = AlignedColumn::filled(demographic_bucket_count, 0u32);
        let mut demographic_age_min_day = AlignedColumn::filled(demographic_bucket_count, 0i32);
        let mut demographic_age_span_day = AlignedColumn::filled(demographic_bucket_count, 0u32);
        let mut demographic_region_index = AlignedColumn::filled(demographic_bucket_count, 0u16);
        let mut demographic_weights = Vec::with_capacity(demographic_bucket_count);
        let mut demographic_total = 0.0f64;
        for (region, region_name) in DEMOGRAPHIC_REGION_ORDER.iter().copied() {
            for (age_min, age_max) in DEMOGRAPHIC_AGE_BANDS_DAYS.iter().copied() {
                let weight = params
                    .required_numeric(&demographic_param_key(region_name, age_min, age_max))
                    .max(0.0);
                demographic_total += weight;
                demographic_weights.push(weight);
                let idx = demographic_weights.len() - 1;
                demographic_age_min_day.as_mut_slice()[idx] = age_min;
                demographic_age_span_day.as_mut_slice()[idx] =
                    age_max.saturating_sub(age_min).max(1) as u32;
                demographic_region_index.as_mut_slice()[idx] =
                    RegionParameters::region_index(region) as u16;
            }
        }
        let mut cumulative = 0.0f64;
        if demographic_total > 0.0 {
            for (idx, weight) in demographic_weights.iter().copied().enumerate() {
                cumulative += weight;
                demographic_cdf_q32.as_mut_slice()[idx] =
                    ((cumulative / demographic_total).clamp(0.0, 1.0) * UNIT_Q32_SCALE).round()
                        as u32;
            }
        } else {
            let len = demographic_cdf_q32.len().max(1);
            for idx in 0..demographic_cdf_q32.len() {
                demographic_cdf_q32.as_mut_slice()[idx] =
                    (((idx + 1) as f64 / len as f64) * UNIT_Q32_SCALE).round() as u32;
            }
        }
        if let Some(last) = demographic_cdf_q32.as_mut_slice().last_mut() {
            *last = u32::MAX;
        }

        let fingerprint = fingerprint_program_columns(&[
            hash_u32(drug_initial_level_q20.as_slice()),
            hash_u32(drug_decay_per_day_q32.as_slice()),
            hash_u32(drug_toxicity_hazard_q20.as_slice()),
            hash_u32(drug_toxicity_reservoir_decay_q32.as_slice()),
            hash_i32(drug_microbiome_disruption_log_odds_q20.as_slice()),
            hash_u32(drug_introduction_day.as_slice()),
            hash_f64(bacteria_base_growth.as_slice()),
            hash_f64(bacteria_initial_level.as_slice()),
            hash_f64(bacteria_max_level.as_slice()),
            hash_i32(bacteria_base_growth_q20.as_slice()),
            hash_u32(bacteria_initial_level_q20.as_slice()),
            hash_u32(bacteria_max_level_q20.as_slice()),
            hash_u32(bacteria_microbiome_clearance_q32.as_slice()),
            hash_f64(bacteria_microbiome_clearance_base_log_odds.as_slice()),
            carriage_duration_log_odds_coefficient.to_bits(),
            carriage_duration_max_log_odds_effect.to_bits(),
            antibiotic_clearance_log_odds_per_unit_activity.to_bits(),
            hash_i32(bacteria_sepsis_baseline_log_odds_q20.as_slice()),
            hash_i32(bacteria_sepsis_level_log_odds_q20.as_slice()),
            hash_i32(bacteria_sepsis_age_log_odds_q20.as_slice()),
            hash_i32(bacteria_symptom_base_log_odds_q20.as_slice()),
            hash_u32(bacteria_symptom_threshold_q20.as_slice()),
            hash_i32(bacteria_symptom_level_log_odds_q20.as_slice()),
            hash_f64(pair_potency.as_slice()),
            hash_u16(pair_potency_q16.as_slice()),
            hash_f64(syndrome_growth_multiplier.as_slice()),
            hash_f64(syndrome_drug_penetration.as_slice()),
            hash_f64(&bacteria_growth_age_multiplier),
            bacteria_growth_immunodeficiency_multiplier.to_bits(),
            drug_activity_to_bacteria_level_multiplier.to_bits(),
            antibiotic_infection_prevention_efficacy.to_bits(),
            clearance_base_log_odds.to_bits(),
            hash_f64(clearance_bacteria_log_odds_adjustment.as_slice()),
            hash_f64(&clearance_age_log_odds_by_age_bucket),
            clearance_immunodeficient_log_odds_adjustment.to_bits(),
            clearance_level_log_odds_per_unit.to_bits(),
            hash_u32(pair_initiation_multiplier_q20.as_slice()),
            hash_i32(pair_mic_lt2_threshold_q20.as_slice()),
            hash_u32(mechanism_reversion_q32.as_slice()),
            hash_u32(mechanism_emergence_by_bacteria_q32.as_slice()),
            max_resistance_level.to_bits(),
            microbiome_majority_threshold.to_bits(),
            hash_u8(mechanism_applicability.as_slice()),
            hash_f64(mechanism_enhancement_by_drug.as_slice()),
            hash_u64(host_eligible_mechanism_mask_by_bacteria.as_slice()),
            hash_u64(de_novo_mechanism_mask_by_bacteria.as_slice()),
            hash_u64(hgt_recipient_mechanism_mask_by_bacteria.as_slice()),
            hash_u32(region_travel_multiplier_q20.as_slice()),
            hash_u32(region_cessation_multiplier_q20.as_slice()),
            hash_i32(region_mortality_log_odds_q20.as_slice()),
            hash_i32(region_sepsis_log_odds_q20.as_slice()),
            hash_i32(region_antibiotic_initiation_log_odds_q20.as_slice()),
            hash_i32(region_hospitalization_log_odds_q20.as_slice()),
            mortality_background_baseline_log_odds_q20 as u32 as u64,
            mortality_age_linear_log_odds_q20 as u32 as u64,
            mortality_age_quadratic_log_odds_q20 as u32 as u64,
            mortality_immunosuppressed_log_odds_q20 as u32 as u64,
            mortality_hospitalized_log_odds_q20 as u32 as u64,
            hospitalization_base_log_odds_q20 as u32 as u64,
            hospitalization_age_linear_log_odds_q20 as u32 as u64,
            hospitalization_sepsis_log_odds_q20 as u32 as u64,
            hospitalization_symptomatic_log_odds_q20 as u32 as u64,
            hospitalization_resistance_log_odds_q20 as u32 as u64,
            hospitalization_symptomatic_threshold_q20 as u64,
            hospitalization_recovery_rate_q32 as u64,
            hospitalization_max_days_q20 as u64,
            hospitalization_prevent_discharge_with_sepsis_q32 as u64,
            hash_u32(demographic_cdf_q32.as_slice()),
            hash_i32(demographic_age_min_day.as_slice()),
            hash_u32(demographic_age_span_day.as_slice()),
            hash_u16(demographic_region_index.as_slice()),
            hash_u32(bacteria_vaccine_availability_year_q20.as_slice()),
            hash_u32(bacteria_vaccine_birth_coverage_q32.as_slice()),
            hash_u32(bacteria_vaccine_rollout_years_q20.as_slice()),
            hash_u8(&birth_vaccination_bacteria),
            hash_u16(bacteria_lane_pressure_seed_u16.as_slice()),
            hash_u16(pair_pressure_coeff_u16.as_slice()),
            hash_u16(pair_resistance_coeff_u16.as_slice()),
            hash_u16(pair_activity_coeff_u16.as_slice()),
            hash_u16(pair_exposure_seed_coeff_u16.as_slice()),
            hash_u16(pair_activity_sub_coeff_u16.as_slice()),
        ]);

        Self {
            bacteria_count,
            death_model_scope_bacteria_mask,
            drug_count,
            mechanism_count,
            region_count,
            syndrome_count,
            drug_initial_level_q20,
            drug_decay_per_day_q32,
            drug_toxicity_hazard_q20,
            drug_toxicity_reservoir_decay_q32,
            drug_microbiome_disruption_log_odds_q20,
            drug_introduction_day,
            bacteria_base_growth,
            bacteria_initial_level,
            bacteria_max_level,
            bacteria_base_growth_q20,
            bacteria_initial_level_q20,
            bacteria_max_level_q20,
            bacteria_microbiome_clearance_q32,
            bacteria_microbiome_clearance_base_log_odds,
            carriage_duration_log_odds_coefficient,
            carriage_duration_max_log_odds_effect,
            antibiotic_clearance_log_odds_per_unit_activity,
            bacteria_sepsis_baseline_log_odds_q20,
            bacteria_sepsis_level_log_odds_q20,
            bacteria_sepsis_age_log_odds_q20,
            bacteria_symptom_base_log_odds_q20,
            bacteria_symptom_threshold_q20,
            bacteria_symptom_level_log_odds_q20,
            pair_potency,
            pair_potency_by_drug,
            pair_potency_q16,
            syndrome_growth_multiplier,
            syndrome_drug_penetration,
            bacteria_growth_age_multiplier,
            bacteria_growth_immunodeficiency_multiplier,
            drug_activity_to_bacteria_level_multiplier,
            antibiotic_infection_prevention_efficacy,
            clearance_base_log_odds,
            clearance_bacteria_log_odds_adjustment,
            clearance_age_log_odds_by_age_bucket,
            clearance_immunodeficient_log_odds_adjustment,
            clearance_level_log_odds_per_unit,
            pair_initiation_multiplier_q20,
            pair_mic_lt2_threshold_q20,
            mechanism_reversion_q32,
            mechanism_emergence_by_bacteria_q32,
            max_resistance_level,
            microbiome_majority_threshold,
            mechanism_applicability,
            mechanism_enhancement_by_drug,
            host_eligible_mechanism_mask_by_bacteria,
            de_novo_mechanism_mask_by_bacteria,
            hgt_recipient_mechanism_mask_by_bacteria,
            microbiome_resistance_selector_by_pair,
            microbiome_resistance_offset_by_pair,
            microbiome_resistance_values,
            stored_microbiome_numerators: std::sync::OnceLock::new(),
            microbiome_report_key: std::sync::Arc::new(()),
            region_travel_multiplier_q20,
            region_cessation_multiplier_q20,
            region_mortality_log_odds_q20,
            region_sepsis_log_odds_q20,
            region_antibiotic_initiation_log_odds_q20,
            region_hospitalization_log_odds_q20,
            mortality_background_baseline_log_odds_q20,
            mortality_age_linear_log_odds_q20,
            mortality_age_quadratic_log_odds_q20,
            mortality_immunosuppressed_log_odds_q20,
            mortality_hospitalized_log_odds_q20,
            hospitalization_base_log_odds_q20,
            hospitalization_age_linear_log_odds_q20,
            hospitalization_sepsis_log_odds_q20,
            hospitalization_symptomatic_log_odds_q20,
            hospitalization_resistance_log_odds_q20,
            hospitalization_symptomatic_threshold_q20,
            hospitalization_recovery_rate_q32,
            hospitalization_max_days_q20,
            hospitalization_prevent_discharge_with_sepsis_q32,
            demographic_cdf_q32,
            demographic_age_min_day,
            demographic_age_span_day,
            demographic_region_index,
            bacteria_vaccine_availability_year_q20,
            bacteria_vaccine_birth_coverage_q32,
            bacteria_vaccine_rollout_years_q20,
            birth_vaccination_bacteria: birth_vaccination_bacteria.into_boxed_slice(),
            bacteria_lane_pressure_seed_u16,
            bacteria_lane_pressure_seed_u32,
            pair_pressure_coeff_u16,
            pair_resistance_coeff_u16,
            pair_activity_coeff_u16,
            pair_exposure_seed_coeff_u16,
            pair_activity_sub_coeff_u16,
            fingerprint,
        }
    }

    #[inline]
    pub fn bacteria_count(&self) -> usize {
        self.bacteria_count
    }

    /// Current-v1 `ed0243b4` S98 model scope: every canonical bacterium
    /// except H. pylori and MDR M. tuberculosis. The name policy is compiled
    /// once above; this hot accessor is a single mask test.
    #[inline]
    pub fn included_in_death_model_scope(&self, bacteria: usize) -> bool {
        debug_assert!(bacteria < self.bacteria_count);
        self.death_model_scope_bacteria_mask & (1u64 << bacteria) != 0
    }

    /// General-clinical reporting scope from official `13e99a3`
    /// (`src/simulation/simulation.rs:1192-1199`): every bacterium except
    /// `helicobacter_pylori` is in scope; Treponema is included. Used by the
    /// distinct-person clinical infection counters behind
    /// `DailyScalar::TotalCurrentlyInfected`. Deliberately separate from the
    /// named microbiome-compartment policy (`has_microbiome_compartment`),
    /// which now also excludes the four persistent STIs.
    #[inline]
    pub fn included_in_clinical_population_summary(&self, bacteria: usize) -> bool {
        crate::simulation::population::bacterium_is_in_general_clinical_reporting_scope(bacteria)
    }

    /// Named microbiome-compartment policy from official `13e99a3`
    /// (`src/simulation/population.rs:613-619`): every bacterium except
    /// H. pylori and persistent STIs has a carriage compartment. Used for S17/S18
    /// microbiome-presence observation masks, the carriage
    /// initialization/acquisition gates, and the microbiome on/off-drug
    /// counter mask.
    #[inline]
    pub fn has_microbiome_compartment(&self, bacteria: usize) -> bool {
        crate::simulation::population::bacterium_has_microbiome_compartment(bacteria)
    }

    #[inline]
    pub fn drug_count(&self) -> usize {
        self.drug_count
    }

    #[inline]
    pub fn mechanism_count(&self) -> usize {
        self.mechanism_count
    }

    #[inline]
    pub fn region_count(&self) -> usize {
        self.region_count
    }

    #[inline]
    pub fn syndrome_count(&self) -> usize {
        self.syndrome_count
    }

    #[inline]
    pub fn pair_count(&self) -> usize {
        self.pair_potency_q16.len()
    }

    #[inline]
    pub fn mechanism_bacteria_count(&self) -> usize {
        self.mechanism_emergence_by_bacteria_q32.len()
    }

    #[inline]
    pub fn pair_index(&self, bacteria_idx: usize, drug_idx: usize) -> usize {
        Self::pair_index_for(self.drug_count, bacteria_idx, drug_idx)
    }

    #[inline]
    pub fn mechanism_bacteria_index(&self, bacteria_idx: usize, mechanism_idx: usize) -> usize {
        Self::mechanism_bacteria_index_for(self.mechanism_count, bacteria_idx, mechanism_idx)
    }

    #[inline]
    pub fn fingerprint(&self) -> u64 {
        self.fingerprint
    }

    #[inline]
    pub fn microbiome_majority_threshold(&self) -> f64 {
        self.microbiome_majority_threshold
    }

    #[inline]
    pub fn is_cacheline_aligned(&self) -> bool {
        self.drug_initial_level_q20.alignment_offset() == 0
            && self.drug_decay_per_day_q32.alignment_offset() == 0
            && self.drug_toxicity_hazard_q20.alignment_offset() == 0
            && self.drug_toxicity_reservoir_decay_q32.alignment_offset() == 0
            && self
                .drug_microbiome_disruption_log_odds_q20
                .alignment_offset()
                == 0
            && self.drug_introduction_day.alignment_offset() == 0
            && self.bacteria_base_growth.alignment_offset() == 0
            && self.bacteria_initial_level.alignment_offset() == 0
            && self.bacteria_max_level.alignment_offset() == 0
            && self.bacteria_base_growth_q20.alignment_offset() == 0
            && self.bacteria_initial_level_q20.alignment_offset() == 0
            && self.bacteria_max_level_q20.alignment_offset() == 0
            && self.bacteria_microbiome_clearance_q32.alignment_offset() == 0
            && self
                .bacteria_microbiome_clearance_base_log_odds
                .alignment_offset()
                == 0
            && self
                .bacteria_sepsis_baseline_log_odds_q20
                .alignment_offset()
                == 0
            && self.bacteria_sepsis_level_log_odds_q20.alignment_offset() == 0
            && self.bacteria_sepsis_age_log_odds_q20.alignment_offset() == 0
            && self.bacteria_symptom_base_log_odds_q20.alignment_offset() == 0
            && self.bacteria_symptom_threshold_q20.alignment_offset() == 0
            && self.bacteria_symptom_level_log_odds_q20.alignment_offset() == 0
            && self.pair_potency.alignment_offset() == 0
            && self.pair_potency_q16.alignment_offset() == 0
            && self.syndrome_growth_multiplier.alignment_offset() == 0
            && self.syndrome_drug_penetration.alignment_offset() == 0
            && self
                .clearance_bacteria_log_odds_adjustment
                .alignment_offset()
                == 0
            && self.pair_initiation_multiplier_q20.alignment_offset() == 0
            && self.pair_mic_lt2_threshold_q20.alignment_offset() == 0
            && self.mechanism_reversion_q32.alignment_offset() == 0
            && self.mechanism_emergence_by_bacteria_q32.alignment_offset() == 0
            && self.mechanism_applicability.alignment_offset() == 0
            && self.mechanism_enhancement_by_drug.alignment_offset() == 0
            && self
                .host_eligible_mechanism_mask_by_bacteria
                .alignment_offset()
                == 0
            && self.de_novo_mechanism_mask_by_bacteria.alignment_offset() == 0
            && self
                .hgt_recipient_mechanism_mask_by_bacteria
                .alignment_offset()
                == 0
            && self.region_travel_multiplier_q20.alignment_offset() == 0
            && self.region_cessation_multiplier_q20.alignment_offset() == 0
            && self.region_mortality_log_odds_q20.alignment_offset() == 0
            && self.region_sepsis_log_odds_q20.alignment_offset() == 0
            && self
                .region_antibiotic_initiation_log_odds_q20
                .alignment_offset()
                == 0
            && self.region_hospitalization_log_odds_q20.alignment_offset() == 0
            && self.demographic_cdf_q32.alignment_offset() == 0
            && self.demographic_age_min_day.alignment_offset() == 0
            && self.demographic_age_span_day.alignment_offset() == 0
            && self.demographic_region_index.alignment_offset() == 0
            && self
                .bacteria_vaccine_availability_year_q20
                .alignment_offset()
                == 0
            && self.bacteria_vaccine_birth_coverage_q32.alignment_offset() == 0
            && self.bacteria_vaccine_rollout_years_q20.alignment_offset() == 0
            && self.bacteria_lane_pressure_seed_u16.alignment_offset() == 0
            && self.bacteria_lane_pressure_seed_u32.alignment_offset() == 0
            && self.pair_pressure_coeff_u16.alignment_offset() == 0
            && self.pair_resistance_coeff_u16.alignment_offset() == 0
            && self.pair_activity_coeff_u16.alignment_offset() == 0
            && self.pair_exposure_seed_coeff_u16.alignment_offset() == 0
            && self.pair_activity_sub_coeff_u16.alignment_offset() == 0
    }

    #[inline]
    pub fn drug_toxicity_hazard_q20(&self) -> &[u32] {
        self.drug_toxicity_hazard_q20.as_slice()
    }

    #[inline]
    pub fn drug_initial_level_q20(&self) -> &[u32] {
        self.drug_initial_level_q20.as_slice()
    }

    #[inline]
    pub fn drug_toxicity_reservoir_decay_q32(&self) -> &[u32] {
        self.drug_toxicity_reservoir_decay_q32.as_slice()
    }

    #[inline]
    pub fn drug_microbiome_disruption_log_odds_q20(&self) -> &[i32] {
        self.drug_microbiome_disruption_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn drug_introduction_day(&self) -> &[u32] {
        self.drug_introduction_day.as_slice()
    }

    #[inline]
    pub fn drug_decay_per_day_q32(&self) -> &[u32] {
        self.drug_decay_per_day_q32.as_slice()
    }

    #[inline]
    pub fn bacteria_base_growth_q20(&self) -> &[i32] {
        self.bacteria_base_growth_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_base_growth(&self) -> &[f64] {
        self.bacteria_base_growth.as_slice()
    }

    #[inline]
    pub fn bacteria_initial_level(&self) -> &[f64] {
        self.bacteria_initial_level.as_slice()
    }

    #[inline]
    pub fn bacteria_max_level(&self) -> &[f64] {
        self.bacteria_max_level.as_slice()
    }

    #[inline]
    pub fn bacteria_initial_level_q20(&self) -> &[u32] {
        self.bacteria_initial_level_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_max_level_q20(&self) -> &[u32] {
        self.bacteria_max_level_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_microbiome_clearance_q32(&self) -> &[u32] {
        self.bacteria_microbiome_clearance_q32.as_slice()
    }

    #[inline]
    pub fn bacteria_microbiome_clearance_base_log_odds(&self) -> &[f64] {
        self.bacteria_microbiome_clearance_base_log_odds.as_slice()
    }

    #[inline]
    pub fn carriage_duration_log_odds_coefficient(&self) -> f64 {
        self.carriage_duration_log_odds_coefficient
    }

    #[inline]
    pub fn carriage_duration_max_log_odds_effect(&self) -> f64 {
        self.carriage_duration_max_log_odds_effect
    }

    #[inline]
    pub fn antibiotic_clearance_log_odds_per_unit_activity(&self) -> f64 {
        self.antibiotic_clearance_log_odds_per_unit_activity
    }

    #[inline]
    pub fn bacteria_sepsis_baseline_log_odds_q20(&self) -> &[i32] {
        self.bacteria_sepsis_baseline_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_sepsis_level_log_odds_q20(&self) -> &[i32] {
        self.bacteria_sepsis_level_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_sepsis_age_log_odds_q20(&self) -> &[i32] {
        self.bacteria_sepsis_age_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_symptom_base_log_odds_q20(&self) -> &[i32] {
        self.bacteria_symptom_base_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_symptom_threshold_q20(&self) -> &[u32] {
        self.bacteria_symptom_threshold_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_symptom_level_log_odds_q20(&self) -> &[i32] {
        self.bacteria_symptom_level_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn pair_potency_q16(&self) -> &[u16] {
        self.pair_potency_q16.as_slice()
    }

    #[inline]
    pub fn pair_potency(&self) -> &[f64] {
        self.pair_potency.as_slice()
    }

    #[inline]
    pub(crate) fn pair_potency_by_drug(&self) -> &[f64] {
        self.pair_potency_by_drug.as_slice()
    }

    #[inline]
    pub fn syndrome_drug_penetration(&self) -> &[f64] {
        self.syndrome_drug_penetration.as_slice()
    }

    #[inline]
    pub fn syndrome_growth_multiplier(&self) -> &[f64] {
        self.syndrome_growth_multiplier.as_slice()
    }

    #[inline]
    pub fn bacteria_growth_age_multiplier(&self) -> &[f64; 4] {
        &self.bacteria_growth_age_multiplier
    }

    #[inline]
    pub fn bacteria_growth_immunodeficiency_multiplier(&self) -> f64 {
        self.bacteria_growth_immunodeficiency_multiplier
    }

    #[inline]
    pub fn drug_activity_to_bacteria_level_multiplier(&self) -> f64 {
        self.drug_activity_to_bacteria_level_multiplier
    }

    #[inline]
    pub fn antibiotic_infection_prevention_efficacy(&self) -> f64 {
        self.antibiotic_infection_prevention_efficacy
    }

    #[inline]
    pub fn clearance_base_log_odds(&self) -> f64 {
        self.clearance_base_log_odds
    }

    #[inline]
    pub fn clearance_bacteria_log_odds_adjustment(&self) -> &[f64] {
        self.clearance_bacteria_log_odds_adjustment.as_slice()
    }

    #[inline]
    pub fn clearance_age_log_odds_by_age_bucket(&self) -> &[f64; 6] {
        &self.clearance_age_log_odds_by_age_bucket
    }

    #[inline]
    pub fn clearance_immunodeficient_log_odds_adjustment(&self) -> f64 {
        self.clearance_immunodeficient_log_odds_adjustment
    }

    #[inline]
    pub fn clearance_level_log_odds_per_unit(&self) -> f64 {
        self.clearance_level_log_odds_per_unit
    }

    #[inline]
    pub fn pair_initiation_multiplier_q20(&self) -> &[u32] {
        self.pair_initiation_multiplier_q20.as_slice()
    }

    #[inline]
    pub fn pair_mic_lt2_threshold_q20(&self) -> &[i32] {
        self.pair_mic_lt2_threshold_q20.as_slice()
    }

    #[inline]
    pub fn mechanism_reversion_q32(&self) -> &[u32] {
        self.mechanism_reversion_q32.as_slice()
    }

    #[inline]
    pub fn mechanism_emergence_by_bacteria_q32(&self) -> &[u32] {
        self.mechanism_emergence_by_bacteria_q32.as_slice()
    }

    #[inline]
    pub fn max_resistance_level(&self) -> f64 {
        self.max_resistance_level
    }

    #[inline]
    pub fn mechanism_applicability(&self) -> &[u8] {
        self.mechanism_applicability.as_slice()
    }

    #[inline]
    pub fn mechanism_applies(
        &self,
        mechanism_idx: usize,
        bacteria_idx: usize,
        drug_idx: usize,
    ) -> bool {
        self.mechanism_applicability.as_slice()
            [((mechanism_idx * self.bacteria_count + bacteria_idx) * self.drug_count) + drug_idx]
            != 0
    }

    #[inline]
    pub fn mechanism_enhancement_by_drug(&self) -> &[f64] {
        self.mechanism_enhancement_by_drug.as_slice()
    }

    /// Canonical per-bacterium mechanism mask of host-eligible mechanisms
    /// (bit i = mechanism i), compiled from `BacteriaMechanismStatuses`.
    #[inline]
    pub fn host_eligible_mechanism_mask(&self, bacteria_idx: usize) -> u64 {
        self.host_eligible_mechanism_mask_by_bacteria.as_slice()[bacteria_idx]
    }

    #[inline]
    pub fn host_eligible_mechanism_masks(&self) -> &[u64] {
        self.host_eligible_mechanism_mask_by_bacteria.as_slice()
    }

    /// Canonical per-bacterium mechanism mask of de-novo-emergence-allowed
    /// mechanisms (host-eligible with a positive emergence rate).
    #[inline]
    pub fn de_novo_mechanism_mask(&self, bacteria_idx: usize) -> u64 {
        self.de_novo_mechanism_mask_by_bacteria.as_slice()[bacteria_idx]
    }

    #[inline]
    pub fn de_novo_mechanism_masks(&self) -> &[u64] {
        self.de_novo_mechanism_mask_by_bacteria.as_slice()
    }

    /// Canonical per-bacterium mechanism mask of exact HGT recipients
    /// (host-eligible AND HGT-transferable).
    #[inline]
    pub fn hgt_recipient_mechanism_mask(&self, bacteria_idx: usize) -> u64 {
        self.hgt_recipient_mechanism_mask_by_bacteria.as_slice()[bacteria_idx]
    }

    #[inline]
    pub fn hgt_recipient_mechanism_masks(&self) -> &[u64] {
        self.hgt_recipient_mechanism_mask_by_bacteria.as_slice()
    }

    #[inline]
    pub fn mechanism_host_is_eligible(&self, mechanism_idx: usize, bacteria_idx: usize) -> bool {
        self.host_eligible_mechanism_mask(bacteria_idx) & (1u64 << mechanism_idx) != 0
    }

    #[inline]
    pub fn mechanism_allows_de_novo(&self, mechanism_idx: usize, bacteria_idx: usize) -> bool {
        self.de_novo_mechanism_mask(bacteria_idx) & (1u64 << mechanism_idx) != 0
    }

    #[inline]
    pub fn mechanism_allows_hgt_receipt(&self, mechanism_idx: usize, bacteria_idx: usize) -> bool {
        self.hgt_recipient_mechanism_mask(bacteria_idx) & (1u64 << mechanism_idx) != 0
    }

    #[inline(always)]
    pub fn canonical_microbiome_resistance(
        &self,
        bacteria_idx: usize,
        drug_idx: usize,
        mask: u64,
    ) -> f64 {
        let pair_idx = Self::pair_index_for(self.drug_count, bacteria_idx, drug_idx);
        let selector = self.microbiome_resistance_selector_by_pair.as_slice()[pair_idx];
        let selected = mask & selector;
        if selected == 0 {
            return if self.max_resistance_level <= f64::EPSILON {
                1.0
            } else {
                0.0
            };
        }
        let compact_mask = compress_selected_bits(selected, selector);
        let offset = self.microbiome_resistance_offset_by_pair.as_slice()[pair_idx] as usize;
        self.microbiome_resistance_values.as_slice()[offset + compact_mask]
    }

    #[inline]
    pub(crate) fn canonical_microbiome_resistance_lookup(&self) -> (&[u64], &[u32], &[f64]) {
        (
            self.microbiome_resistance_selector_by_pair.as_slice(),
            self.microbiome_resistance_offset_by_pair.as_slice(),
            self.microbiome_resistance_values.as_slice(),
        )
    }

    pub(crate) fn microbiome_report_key(&self) -> &std::sync::Arc<()> {
        &self.microbiome_report_key
    }

    pub(crate) fn stored_microbiome_numerators(&self) -> &[u16] {
        self.stored_microbiome_numerators.get_or_init(|| {
            self.microbiome_resistance_values
                .as_slice()
                .iter()
                .map(|&value| {
                    crate::engine_v3::genotype::current_v1_resistance_numerator(
                        value * self.max_resistance_level,
                    )
                })
                .collect()
        })
    }

    #[inline]
    pub fn region_travel_multiplier_q20(&self) -> &[u32] {
        self.region_travel_multiplier_q20.as_slice()
    }

    #[inline]
    pub fn region_cessation_multiplier_q20(&self) -> &[u32] {
        self.region_cessation_multiplier_q20.as_slice()
    }

    #[inline]
    pub fn region_mortality_log_odds_q20(&self) -> &[i32] {
        self.region_mortality_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn region_sepsis_log_odds_q20(&self) -> &[i32] {
        self.region_sepsis_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn region_antibiotic_initiation_log_odds_q20(&self) -> &[i32] {
        self.region_antibiotic_initiation_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn region_hospitalization_log_odds_q20(&self) -> &[i32] {
        self.region_hospitalization_log_odds_q20.as_slice()
    }

    #[inline]
    pub fn mortality_background_baseline_log_odds_q20(&self) -> i32 {
        self.mortality_background_baseline_log_odds_q20
    }

    #[inline]
    pub fn mortality_age_linear_log_odds_q20(&self) -> i32 {
        self.mortality_age_linear_log_odds_q20
    }

    #[inline]
    pub fn mortality_age_quadratic_log_odds_q20(&self) -> i32 {
        self.mortality_age_quadratic_log_odds_q20
    }

    #[inline]
    pub fn mortality_immunosuppressed_log_odds_q20(&self) -> i32 {
        self.mortality_immunosuppressed_log_odds_q20
    }

    #[inline]
    pub fn mortality_hospitalized_log_odds_q20(&self) -> i32 {
        self.mortality_hospitalized_log_odds_q20
    }

    #[inline]
    pub fn hospitalization_base_log_odds_q20(&self) -> i32 {
        self.hospitalization_base_log_odds_q20
    }

    #[inline]
    pub fn hospitalization_age_linear_log_odds_q20(&self) -> i32 {
        self.hospitalization_age_linear_log_odds_q20
    }

    #[inline]
    pub fn hospitalization_sepsis_log_odds_q20(&self) -> i32 {
        self.hospitalization_sepsis_log_odds_q20
    }

    #[inline]
    pub fn hospitalization_symptomatic_log_odds_q20(&self) -> i32 {
        self.hospitalization_symptomatic_log_odds_q20
    }

    #[inline]
    pub fn hospitalization_resistance_log_odds_q20(&self) -> i32 {
        self.hospitalization_resistance_log_odds_q20
    }

    #[inline]
    pub fn hospitalization_symptomatic_threshold_q20(&self) -> u32 {
        self.hospitalization_symptomatic_threshold_q20
    }

    #[inline]
    pub fn hospitalization_recovery_rate_q32(&self) -> u32 {
        self.hospitalization_recovery_rate_q32
    }

    #[inline]
    pub fn hospitalization_max_days_q20(&self) -> u32 {
        self.hospitalization_max_days_q20
    }

    #[inline]
    pub fn hospitalization_prevent_discharge_with_sepsis_q32(&self) -> u32 {
        self.hospitalization_prevent_discharge_with_sepsis_q32
    }

    #[inline]
    pub fn demographic_cdf_q32(&self) -> &[u32] {
        self.demographic_cdf_q32.as_slice()
    }

    #[inline]
    pub fn demographic_age_min_day(&self) -> &[i32] {
        self.demographic_age_min_day.as_slice()
    }

    #[inline]
    pub fn demographic_age_span_day(&self) -> &[u32] {
        self.demographic_age_span_day.as_slice()
    }

    #[inline]
    pub fn demographic_region_index(&self) -> &[u16] {
        self.demographic_region_index.as_slice()
    }

    #[inline]
    pub fn bacteria_vaccine_birth_coverage_q32(&self) -> &[u32] {
        self.bacteria_vaccine_birth_coverage_q32.as_slice()
    }

    #[inline]
    pub fn bacteria_vaccine_availability_year_q20(&self) -> &[u32] {
        self.bacteria_vaccine_availability_year_q20.as_slice()
    }

    #[inline]
    pub fn bacteria_vaccine_rollout_years_q20(&self) -> &[u32] {
        self.bacteria_vaccine_rollout_years_q20.as_slice()
    }

    #[inline]
    pub fn birth_vaccination_bacteria(&self) -> &[u8] {
        &self.birth_vaccination_bacteria
    }

    /// Returns the permanent birth-cohort vaccination Bernoulli threshold for
    /// this bacterium on the cohort's first active simulation day.
    #[inline]
    pub fn birth_vaccination_threshold_q32(&self, bacteria: usize, active_day: u64) -> u32 {
        birth_vaccination_threshold_q32(
            self.bacteria_vaccine_availability_year_q20.as_slice()[bacteria],
            self.bacteria_vaccine_birth_coverage_q32.as_slice()[bacteria],
            self.bacteria_vaccine_rollout_years_q20.as_slice()[bacteria],
            active_day,
        )
    }

    #[inline]
    pub fn bacteria_lane_pressure_seed_u16(&self) -> &[u16] {
        self.bacteria_lane_pressure_seed_u16.as_slice()
    }

    #[inline]
    pub fn bacteria_lane_pressure_seed_u32(&self) -> &[u32] {
        self.bacteria_lane_pressure_seed_u32.as_slice()
    }

    #[inline]
    pub fn pair_pressure_coeff_u16(&self) -> &[u16] {
        self.pair_pressure_coeff_u16.as_slice()
    }

    #[inline]
    pub fn pair_resistance_coeff_u16(&self) -> &[u16] {
        self.pair_resistance_coeff_u16.as_slice()
    }

    #[inline]
    pub fn pair_activity_coeff_u16(&self) -> &[u16] {
        self.pair_activity_coeff_u16.as_slice()
    }

    #[inline]
    pub fn pair_exposure_seed_coeff_u16(&self) -> &[u16] {
        self.pair_exposure_seed_coeff_u16.as_slice()
    }

    #[inline]
    pub fn pair_activity_sub_coeff_u16(&self) -> &[u16] {
        self.pair_activity_sub_coeff_u16.as_slice()
    }

    #[inline]
    fn pair_index_for(drug_count: usize, bacteria_idx: usize, drug_idx: usize) -> usize {
        bacteria_idx
            .checked_mul(drug_count)
            .and_then(|base| base.checked_add(drug_idx))
            .expect("v3 scientific pair index overflow")
    }

    #[inline]
    fn mechanism_bacteria_index_for(
        mechanism_count: usize,
        bacteria_idx: usize,
        mechanism_idx: usize,
    ) -> usize {
        bacteria_idx
            .checked_mul(mechanism_count)
            .and_then(|base| base.checked_add(mechanism_idx))
            .expect("v3 scientific mechanism index overflow")
    }
}

#[inline]
fn unit_to_q32(value: f64) -> u32 {
    if !value.is_finite() {
        return 0;
    }
    (value.clamp(0.0, 1.0) * UNIT_Q32_SCALE).round() as u32
}

#[inline]
fn unit_to_q16(value: f64) -> u16 {
    if !value.is_finite() {
        return 0;
    }
    (value.clamp(0.0, 1.0) * UNIT_Q16_SCALE).round() as u16
}

#[inline]
fn positive_value_to_q20(value: f64) -> u32 {
    if !value.is_finite() || value <= 0.0 {
        return 0;
    }
    (value.min(u32::MAX as f64 / VALUE_Q20_SCALE) * VALUE_Q20_SCALE).round() as u32
}

#[inline]
fn birth_vaccination_threshold_q32(
    availability_year_q20: u32,
    target_q32: u32,
    rollout_years_q20: u32,
    active_day: u64,
) -> u32 {
    if target_q32 == 0 {
        return 0;
    }

    // Keep the day-to-year conversion as an exact rational. This preserves
    // the v1 calendar law, 1930 + day / 365, without rounding the active day
    // to an intermediate Q20 year.
    let current_year_q20_days = SIMULATION_START_YEAR
        .saturating_mul(VALUE_Q20_ONE)
        .saturating_mul(DAYS_PER_SIMULATION_YEAR)
        .saturating_add(u128::from(active_day).saturating_mul(VALUE_Q20_ONE));
    let availability_q20_days =
        u128::from(availability_year_q20).saturating_mul(DAYS_PER_SIMULATION_YEAR);
    if current_year_q20_days < availability_q20_days {
        return 0;
    }
    if rollout_years_q20 == 0 {
        return target_q32;
    }

    let elapsed_q20_days = current_year_q20_days - availability_q20_days;
    let rollout_q20_days = u128::from(rollout_years_q20).saturating_mul(DAYS_PER_SIMULATION_YEAR);
    if elapsed_q20_days >= rollout_q20_days {
        return target_q32;
    }

    ((u128::from(target_q32) * elapsed_q20_days + rollout_q20_days / 2) / rollout_q20_days) as u32
}

#[inline]
fn signed_value_to_q20(value: f64) -> i32 {
    if !value.is_finite() {
        return 0;
    }
    let max = i32::MAX as f64 / VALUE_Q20_SCALE;
    let min = i32::MIN as f64 / VALUE_Q20_SCALE;
    (value.clamp(min, max) * VALUE_Q20_SCALE).round() as i32
}

fn demographic_param_key(region_name: &str, age_min: i32, age_max: i32) -> String {
    if age_min < 0 && age_max < 0 {
        format!(
            "demo_{}_age_neg{}_neg{}",
            region_name,
            age_min.abs(),
            age_max.abs()
        )
    } else if age_min < 0 {
        format!("demo_{}_age_neg{}_0", region_name, age_min.abs())
    } else {
        format!("demo_{}_age_{}_{}", region_name, age_min, age_max)
    }
}

#[cfg(test)]
mod demographic_key_tests {
    use super::demographic_param_key;

    #[test]
    fn zero_ending_signed_interval_has_no_negative_zero_token() {
        assert_eq!(
            demographic_param_key("asia", -4_000, 0),
            "demo_asia_age_neg4000_0"
        );
        assert_eq!(
            demographic_param_key("asia", -8_000, -4_000),
            "demo_asia_age_neg8000_neg4000"
        );
        assert_eq!(
            demographic_param_key("asia", 0, 4_000),
            "demo_asia_age_0_4000"
        );
    }
}

#[inline]
fn half_life_days_to_remaining_q32(half_life_days: f64) -> u32 {
    if !half_life_days.is_finite() || half_life_days <= 0.0 {
        return 0;
    }
    let remaining = (-std::f64::consts::LN_2 / half_life_days).exp();
    unit_to_q32(remaining)
}

fn build_microbiome_resistance_lookup(
    bacteria_count: usize,
    drug_count: usize,
    mechanism_count: usize,
    max_resistance_level: f64,
    mechanism_applicability: &[u8],
    mechanism_enhancement_by_drug: &[f64],
) -> (AlignedColumn<u64>, AlignedColumn<u32>, AlignedColumn<f64>) {
    assert!(mechanism_count <= u64::BITS as usize);
    let pair_count = bacteria_count * drug_count;
    let mut selectors = AlignedColumn::filled(pair_count, 0u64);
    let mut offsets = AlignedColumn::filled(pair_count, 0u32);
    let mut value_count = 0usize;

    for bacteria in 0..bacteria_count {
        for drug in 0..drug_count {
            let pair = bacteria * drug_count + drug;
            let mut selector = 0u64;
            for mechanism in 0..mechanism_count {
                let applicability = ((mechanism * bacteria_count + bacteria) * drug_count) + drug;
                selector |= u64::from(mechanism_applicability[applicability] != 0) << mechanism;
            }
            selectors.as_mut_slice()[pair] = selector;
            offsets.as_mut_slice()[pair] = value_count
                .try_into()
                .expect("v3 microbiome resistance lookup exceeds u32 offsets");
            value_count = value_count
                .checked_add(1usize << selector.count_ones())
                .expect("v3 microbiome resistance lookup size overflow");
        }
    }

    let mut values = AlignedColumn::filled(value_count, 0.0f64);
    for bacteria in 0..bacteria_count {
        for drug in 0..drug_count {
            let pair = bacteria * drug_count + drug;
            let selector = selectors.as_slice()[pair];
            let offset = offsets.as_slice()[pair] as usize;
            let entries = 1usize << selector.count_ones();
            for compact_mask in 0..entries {
                let mut susceptibility = 1.0f64;
                let mut remaining = selector;
                let mut compact_bit = 1usize;
                while remaining != 0 {
                    let mechanism = remaining.trailing_zeros() as usize;
                    remaining &= remaining - 1;
                    if compact_mask & compact_bit != 0 {
                        susceptibility *=
                            1.0 - mechanism_enhancement_by_drug[mechanism * drug_count + drug];
                    }
                    compact_bit <<= 1;
                }
                values.as_mut_slice()[offset + compact_mask] =
                    if max_resistance_level <= f64::EPSILON {
                        1.0
                    } else {
                        (1.0 - susceptibility).clamp(0.0, 1.0)
                    };
            }
        }
    }

    (selectors, offsets, values)
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
#[inline(always)]
pub(crate) fn compress_selected_bits(value: u64, selector: u64) -> usize {
    let compressed: u64;
    unsafe {
        core::arch::asm!(
            "pext {compressed}, {value}, {selector}",
            compressed = lateout(reg) compressed,
            value = in(reg) value,
            selector = in(reg) selector,
            options(pure, nomem, nostack),
        );
    }
    compressed as usize
}

#[cfg(not(all(feature = "native-c-kernels", target_arch = "x86_64")))]
#[inline(always)]
pub(crate) fn compress_selected_bits(value: u64, mut selector: u64) -> usize {
    let mut compressed = 0usize;
    let mut compact_bit = 1usize;
    while selector != 0 {
        let selected_bit = selector & selector.wrapping_neg();
        compressed |= usize::from(value & selected_bit != 0) * compact_bit;
        selector &= selector - 1;
        compact_bit <<= 1;
    }
    compressed
}

fn fingerprint_program_columns(parts: &[u64]) -> u64 {
    let mut hash = 0xD1B5_4A32_D192_ED03u64 ^ (parts.len() as u64);
    for (idx, part) in parts.iter().copied().enumerate() {
        hash ^= part
            .wrapping_add(0x9E37_79B9_7F4A_7C15u64)
            .rotate_left((idx % 63) as u32);
        hash = hash.wrapping_mul(0xA24B_AED4_963E_E407u64);
    }
    hash
}

fn hash_u16(values: &[u16]) -> u64 {
    let mut hash = 0x9612_F2E5_3D1D_A7BBu64 ^ values.len() as u64;
    for (idx, value) in values.iter().copied().enumerate() {
        hash ^= (value as u64).rotate_left((idx % 63) as u32);
        hash = hash.wrapping_mul(0x9E37_79B9_7F4A_7C15u64);
    }
    hash
}

fn hash_u8(values: &[u8]) -> u64 {
    let mut hash = 0xD6E8_FEB8_6659_FD93u64 ^ values.len() as u64;
    for (idx, value) in values.iter().copied().enumerate() {
        hash ^= (value as u64).rotate_left((idx % 63) as u32);
        hash = hash.wrapping_mul(0xA24B_AED4_963E_E407u64);
    }
    hash
}

fn hash_f64(values: &[f64]) -> u64 {
    let mut hash = 0x94D0_49BB_1331_11EBu64 ^ values.len() as u64;
    for (idx, value) in values.iter().copied().enumerate() {
        hash ^= value.to_bits().rotate_left((idx % 63) as u32);
        hash = hash.wrapping_mul(0x9E37_79B9_7F4A_7C15u64);
    }
    hash
}

fn hash_u32(values: &[u32]) -> u64 {
    let mut hash = 0xA076_1D64_78BD_642Fu64 ^ values.len() as u64;
    for (idx, value) in values.iter().copied().enumerate() {
        hash ^= (value as u64).rotate_left((idx % 63) as u32);
        hash = hash.wrapping_mul(0xE703_7ED1_A0B4_28DBu64);
    }
    hash
}

fn hash_u64(values: &[u64]) -> u64 {
    let mut hash = 0xC2B2_AE3D_27D4_EB4Fu64 ^ values.len() as u64;
    for (idx, value) in values.iter().copied().enumerate() {
        hash ^= value.rotate_left((idx % 63) as u32);
        hash = hash.wrapping_mul(0x9E37_79B9_7F4A_7C15u64);
    }
    hash
}

fn hash_i32(values: &[i32]) -> u64 {
    let mut hash = 0x8EBC_6AF0_9C88_C6E3u64 ^ values.len() as u64;
    for (idx, value) in values.iter().copied().enumerate() {
        hash ^= (value as u32 as u64).rotate_left((idx % 63) as u32);
        hash = hash.wrapping_mul(0x5899_65CC_7537_4CC3u64);
    }
    hash
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::VaccinationParameters;

    // A synthetic reporting lane. Keep every selector, offset and input parameter
    // identical. Only the value behind one nonzero compact code matters here.
    fn reporting_lane(value: f64) -> (V3ScientificProgram, usize, u64) {
        let mut program = V3ScientificProgram::from_default_store();
        assert!(program.stored_microbiome_numerators.get().is_none());
        let (selectors, offsets, _) = program.canonical_microbiome_resistance_lookup();
        let pair = selectors.iter().position(|&bits| bits != 0).unwrap();
        let mask = 1u64 << selectors[pair].trailing_zeros();
        let index = offsets[pair] as usize + 1;
        let values = program.microbiome_resistance_values.as_mut_slice();
        values.fill(0.0);
        values[index] = value;
        (program, pair, mask)
    }

    fn check_reporting_lane(interned: f64, supplied: f64) {
        use crate::engine_v3::genotype::{
            current_v1_resistance_numerator, CanonicalMicrobiomeGenotypeTable,
            ResistanceGenotypeSummary,
        };

        let (owner, pair, mask) = reporting_lane(interned);
        let (reader, other_pair, other_mask) = reporting_lane(supplied);
        assert_eq!((pair, mask), (other_pair, other_mask));
        let scale = owner.max_resistance_level();
        assert_eq!(scale.to_bits(), reader.max_resistance_level().to_bits());
        let threshold = owner.microbiome_majority_threshold() / scale;
        let b = pair / owner.drug_count();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&owner);
        table.activate_mask(&owner, b, mask);
        table.activate_mask(&owner, b, mask);
        let mut summary = ResistanceGenotypeSummary::new_with_detail(
            owner.bacteria_count(),
            owner.drug_count(),
            true,
        );
        for (program, value) in [(&owner, interned), (&reader, supplied), (&owner, interned)] {
            table.collect_stored_summary_into(program, &mut summary);
            let q = u64::from(current_v1_resistance_numerator(value * scale));
            assert_eq!(
                summary.sum_by_pair[pair].to_bits(),
                (2.0 * value * scale).to_bits()
            );
            assert_eq!(summary.sum_q_by_pair[pair], 2 * q);
            assert_eq!(summary.positive_by_pair[pair], 2 * u64::from(q != 0));
            assert_eq!(
                summary.positive_records_by_bacteria[b],
                2 * u64::from(q != 0)
            );
            assert_eq!(
                summary.majority_records_by_bacteria[b],
                2 * u64::from(value >= threshold)
            );
        }
    }

    #[test]
    fn report_flags_without_detail_clear_majority_for_both_readers() {
        use crate::engine_v3::genotype::{
            CanonicalMicrobiomeGenotypeTable, ResistanceGenotypeSummary,
        };
        let (owner, pair, mask) = reporting_lane(1.0);
        let (reader, _, _) = reporting_lane(0.25);
        let b = pair / owner.drug_count();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&owner);
        table.activate_mask(&owner, b, mask);
        let mut summary =
            ResistanceGenotypeSummary::new(owner.bacteria_count(), owner.drug_count());
        for program in [&owner, &reader, &owner] {
            summary.majority_records_by_bacteria.fill(u64::MAX);
            table.collect_stored_summary_into(program, &mut summary);
            assert_eq!(summary.positive_records_by_bacteria[b], 1);
            assert!(summary
                .majority_records_by_bacteria
                .iter()
                .all(|&count| count == 0));
        }
    }

    #[test]
    fn report_selector_from_another_program_does_not_reinterpret_a_stored_code() {
        use crate::engine_v3::genotype::{
            CanonicalMicrobiomeGenotypeTable, ResistanceGenotypeSummary,
        };
        let (owner, pair, mask) = reporting_lane(1.0);
        let (mut reader, _, _) = reporting_lane(0.25);
        // Use another selector in the synthetic lane. Its first nonzero
        // code still addresses the same slot in the supplied lookup.
        reader.microbiome_resistance_selector_by_pair.as_mut_slice()[pair] = mask.rotate_left(1);
        let b = pair / owner.drug_count();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&owner);
        table.activate_mask(&owner, b, mask);
        let mut summary = ResistanceGenotypeSummary::new_with_detail(
            owner.bacteria_count(),
            owner.drug_count(),
            true,
        );
        table.collect_stored_summary_into(&reader, &mut summary);
        assert_eq!(
            summary.sum_by_pair[pair].to_bits(),
            (0.25 * owner.max_resistance_level()).to_bits()
        );
        assert_eq!(summary.positive_records_by_bacteria[b], 1);
    }

    #[test]
    fn equal_scale_lookup_recounts_stored_positives() {
        // Both values are positive, but the second rounds to zero.
        check_reporting_lane(1.0, f64::EPSILON);
    }

    #[test]
    fn equal_scale_lookup_recounts_majority() {
        // Both store as nonzero. Only the supplied value reaches the threshold.
        check_reporting_lane(0.25, 1.0);
    }

    #[test]
    fn equal_scale_lookup_recounts_after_profile_changes() {
        use crate::engine_v3::genotype::CanonicalMicrobiomeGenotypeTable;

        let (owner, pair, mask) = reporting_lane(f64::EPSILON);
        let (reader, _, _) = reporting_lane(1.0);
        let b = pair / owner.drug_count();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&owner);
        let id = table.activate_mask(&owner, b, mask);
        table.activate_mask(&owner, b, mask);
        for count in [2, 1, 0] {
            assert_eq!(
                table.stored_resistant_record_counts(&reader).nth(b),
                Some(count)
            );
            assert_eq!(table.stored_resistant_record_counts(&owner).nth(b), Some(0));
            if count != 0 {
                table.deactivate(&owner, b, id);
            }
        }
    }

    #[test]
    fn foreign_intern_does_not_leave_flags_valid_for_the_owner() {
        use crate::engine_v3::genotype::CanonicalMicrobiomeGenotypeTable;

        let (owner, pair, mask) = reporting_lane(1.0);
        let (writer, _, _) = reporting_lane(f64::EPSILON);
        let b = pair / owner.drug_count();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&owner);
        table.activate_mask(&writer, b, mask);
        assert_eq!(table.stored_resistant_record_counts(&owner).nth(b), Some(1));
        assert_eq!(
            table.stored_resistant_record_counts(&writer).nth(b),
            Some(0)
        );
    }

    #[test]
    fn death_model_scope_mask_excludes_exactly_the_two_v1_names() {
        let program = V3ScientificProgram::from_default_store();
        let excluded = BACTERIA_LIST
            .iter()
            .enumerate()
            .filter_map(|(bacteria, &name)| {
                (!program.included_in_death_model_scope(bacteria)).then_some(name)
            })
            .collect::<Vec<_>>();
        assert_eq!(
            excluded,
            ["helicobacter_pylori", "mdr_mycobacterium_tuberculosis"]
        );
        assert_eq!(
            program.death_model_scope_bacteria_mask.count_ones() as usize,
            BACTERIA_LIST.len() - 2
        );
    }

    #[test]
    fn compiled_mechanism_masks_match_bacteria_mechanism_status() {
        let store = parameter_store();
        let program = V3ScientificProgram::from_parameter_store(store);
        for bacteria in 0..program.bacteria_count() {
            assert_eq!(
                program.host_eligible_mechanism_mask(bacteria),
                store.bacteria_mechanism_status.host_eligible_mask(bacteria),
                "host_eligible mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                program.de_novo_mechanism_mask(bacteria),
                store.bacteria_mechanism_status.de_novo_mask(bacteria),
                "de_novo mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                program.hgt_recipient_mechanism_mask(bacteria),
                store.bacteria_mechanism_status.hgt_recipient_mask(bacteria),
                "hgt_recipient mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
            for mechanism in 0..program.mechanism_count() {
                let bit = 1u64 << mechanism;
                let status = store.bacteria_mechanism_status.status(bacteria, mechanism);
                assert_eq!(
                    program.mechanism_host_is_eligible(mechanism, bacteria),
                    status.host_is_eligible()
                );
                assert_eq!(
                    program.mechanism_allows_de_novo(mechanism, bacteria),
                    status.allows_de_novo()
                );
                assert_eq!(
                    program.host_eligible_mechanism_mask(bacteria) & bit != 0
                        && program.de_novo_mechanism_mask(bacteria) & bit != 0,
                    program.de_novo_mechanism_mask(bacteria) & bit != 0,
                    "de_novo must imply host_eligible for {}",
                    BACTERIA_LIST[bacteria]
                );
            }
        }
    }

    #[test]
    fn birth_vaccination_rollout_matches_current_parameter_store() {
        let store = parameter_store();
        let program = V3ScientificProgram::from_parameter_store(store);
        let checkpoints = [
            0u64, 6_570, 6_571, 10_220, 13_870, 18_615, 20_075, 22_813, 25_550, 25_915, 29_200,
            32_850, 35_040,
        ];
        let tolerance = 2.0 / u32::MAX as f64;

        for (bacteria, &name) in BACTERIA_LIST.iter().enumerate() {
            let vaccine = VaccinationParameters::vaccine_index_for_bacteria(name);
            for &day in &checkpoints {
                let year = 1930.0 + day as f64 / 365.0;
                let expected = vaccine.map_or(0.0, |vaccine| {
                    store.vaccination.birth_coverage_probability(vaccine, year)
                });
                let actual =
                    program.birth_vaccination_threshold_q32(bacteria, day) as f64 / u32::MAX as f64;
                assert!(
                    (actual - expected).abs() <= tolerance,
                    "bacteria={name} day={day} expected={expected:.12} actual={actual:.12}"
                );
            }
        }

        let targets = program
            .birth_vaccination_bacteria()
            .iter()
            .map(|&bacteria| BACTERIA_LIST[bacteria as usize])
            .collect::<Vec<_>>();
        assert_eq!(
            targets,
            vec![
                "streptococcus_pneumoniae",
                "haemophilus_influenzae",
                "neisseria_meningitidis",
                "bordetella_pertussis",
            ]
        );
    }

    #[test]
    fn zero_rollout_is_an_immediate_step_at_availability() {
        let availability = positive_value_to_q20(2000.0);
        let target = unit_to_q32(0.75);
        let availability_day = 70 * 365;

        assert_eq!(
            birth_vaccination_threshold_q32(availability, target, 0, availability_day - 1),
            0
        );
        assert_eq!(
            birth_vaccination_threshold_q32(availability, target, 0, availability_day),
            target
        );
        assert_eq!(
            birth_vaccination_threshold_q32(availability, target, 0, availability_day + 1),
            target
        );
        assert_eq!(
            birth_vaccination_threshold_q32(availability, 0, 0, availability_day),
            0
        );

        let rollout = positive_value_to_q20(20.0);
        assert_eq!(
            birth_vaccination_threshold_q32(availability, target, rollout, availability_day),
            0
        );
        assert!(
            birth_vaccination_threshold_q32(availability, target, rollout, availability_day + 1)
                > 0
        );
        assert_eq!(
            birth_vaccination_threshold_q32(
                availability,
                target,
                rollout,
                availability_day + 20 * 365
            ),
            target
        );
    }
}
