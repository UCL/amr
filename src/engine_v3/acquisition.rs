use crate::config::{
    parameter_store, AgeCategoryParameters, ParameterStore,
    RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY, RUN_PATHWAY_RATCHET_ENABLED_KEY,
};
#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
use crate::engine_v3::microbiome_store::{
    acquisition_day_from_timestep, MISSING_MICROBIOME_ACQUISITION_DAY,
};
use crate::engine_v3::rng::splitmix64;
use crate::rules::ParameterKeyCache;
use crate::simulation::population::{Region, ResistanceMechanism, BACTERIA_LIST, DRUG_SHORT_NAMES};
#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
use std::mem::MaybeUninit;
use std::sync::{Arc, RwLock};

pub const ACQUISITION_REGION_COUNT: usize = 7;
pub const ACQUISITION_AGE_BUCKET_COUNT: usize = 6;
pub const ACQUISITION_CONTEXT_COUNT: usize =
    2 * ACQUISITION_REGION_COUNT * ACQUISITION_AGE_BUCKET_COUNT;
#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
const NATIVE_ACQUISITION_MEMBER_PERSON_MASK: u32 = (1 << 31) - 1;
#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
const NATIVE_ACQUISITION_MEMBER_TREATED_BIT: u32 = 1 << 31;
const RATCHET_REVERSION_RATE_THRESHOLD_PER_DAY: f64 = 0.001;
const RATCHET_PREVALENCE_STEP: f64 = 0.10;
const RATCHET_MAX_ASSIGNMENT_PROBABILITY: f64 = 0.50;

pub(crate) fn prepared_acquisition_context_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_PREPARED_ACQUISITION_CONTEXT").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
fn prepared_acquisition_treatment_bit_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_PREPARED_ACQUISITION_TREATMENT_BIT").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NativeAcquisitionGeometricMode {
    Legacy,
    CompiledLog,
    CompiledReciprocal,
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
fn native_acquisition_geometric_mode() -> NativeAcquisitionGeometricMode {
    static MODE: std::sync::OnceLock<NativeAcquisitionGeometricMode> = std::sync::OnceLock::new();
    *MODE.get_or_init(
        || match std::env::var("AMR_V3_ACQUISITION_GEOMETRIC_MODE") {
            Err(std::env::VarError::NotPresent) => {
                NativeAcquisitionGeometricMode::CompiledReciprocal
            }
            Err(error) => panic!("invalid AMR_V3_ACQUISITION_GEOMETRIC_MODE: {error}"),
            Ok(value) => match value.as_str() {
                "" | "reciprocal" | "inverse" | "multiply" => {
                    NativeAcquisitionGeometricMode::CompiledReciprocal
                }
                "compiled" | "log" => NativeAcquisitionGeometricMode::CompiledLog,
                "legacy" | "0" | "off" => NativeAcquisitionGeometricMode::Legacy,
                _ => panic!("invalid AMR_V3_ACQUISITION_GEOMETRIC_MODE: {value}"),
            },
        },
    )
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
fn native_acquisition_masked_lane_control_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_ACQUISITION_MASKED_LANE_CONTROL").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

pub(crate) fn acquisition_diagnostic_checksum_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        matches!(
            std::env::var("AMR_V3_ACQUISITION_DIAGNOSTIC_CHECKSUM").as_deref(),
            Ok("1") | Ok("true") | Ok("TRUE") | Ok("yes") | Ok("YES") | Ok("on") | Ok("ON")
        )
    })
}

const COMMUNITY_SANITATION_LOG_ODDS_ANCHORS: &[(f64, f64)] =
    &[(1930.0, 0.2), (1950.0, 0.0), (1970.0, 0.0), (1990.0, 0.0)];
const HOSPITAL_SANITATION_LOG_ODDS_ANCHORS: &[(f64, f64)] =
    &[(1930.0, 0.2), (1950.0, 0.0), (1970.0, 0.0), (1990.0, 0.0)];
const MAX_SANITATION_LOG_ODDS: f64 = 0.2;
const ACQUISITION_STABLE_EPOCH_TIMESTEPS: [u64; 4] = [7_300, 13_140, 18_250, 25_550];
const REGION_ORDER: [Region; ACQUISITION_REGION_COUNT] = [
    Region::NorthAmerica,
    Region::SouthAmerica,
    Region::Africa,
    Region::Asia,
    Region::Europe,
    Region::Oceania,
    Region::Home,
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AcquisitionPersonContext {
    pub region: u8,
    pub age_bucket: u8,
    pub in_hospital: bool,
}

const _: [(); 3] = [(); std::mem::size_of::<AcquisitionPersonContext>()];

impl AcquisitionPersonContext {
    #[inline]
    pub fn new(region: usize, age_bucket: usize, in_hospital: bool) -> Self {
        Self {
            region: region.min(ACQUISITION_REGION_COUNT - 1) as u8,
            age_bucket: age_bucket.min(ACQUISITION_AGE_BUCKET_COUNT - 1) as u8,
            in_hospital,
        }
    }

    #[inline]
    pub fn from_person_values(
        region_current: u8,
        region_living: u8,
        age_days: i32,
        in_hospital: bool,
    ) -> Self {
        let region = if region_current as usize == ACQUISITION_REGION_COUNT - 1 {
            region_living
        } else {
            region_current
        } as usize;
        let age_bucket = AgeCategoryParameters::age_category_index(age_days);
        Self::new(region, age_bucket, in_hospital)
    }

    #[inline]
    pub fn index(self) -> usize {
        ((usize::from(self.in_hospital) * ACQUISITION_REGION_COUNT + self.region as usize)
            * ACQUISITION_AGE_BUCKET_COUNT)
            + self.age_bucket as usize
    }
}

#[derive(Debug, Clone)]
pub struct AcquisitionProgram {
    bacteria_count: usize,
    base_log_odds_by_bacteria_context: Vec<f64>,
    vaccinated_log_odds_by_bacteria: Vec<f64>,
    microbiome_present_log_odds_by_bacteria: Vec<f64>,
    cdiff_bacteria_idx: Option<usize>,
    cdiff_carrier_progression_log_odds_per_disruption: f64,
    cdiff_carrier_progression_max_log_odds: f64,
    hospital_log_odds_by_bacteria: Vec<f64>,
    microbiome_vs_infection_log_odds_by_bacteria: Vec<f64>,
    external_only_mask: u64,
    tb_bacteria_idx: Option<usize>,
    gonorrhoeae_bacteria_idx: Option<usize>,
    tb_era_multiplier: [f64; 3],
    gonorrhoeae_era_multiplier: [f64; 3],
    community_resistance_dilution_by_bacteria: Vec<f64>,
    hospital_resistance_prune_susceptible_percent_by_bacteria: Vec<f64>,
    microbiome_acquisition_sampling_multiplier: f64,
    carrier_resistance_inheritance_probability: f64,
    infection_from_microbiome_dampening: f64,
    community_profile_cache_retention: f64,
    hospital_profile_cache_retention: f64,
    local_mechanism_persistence_enabled: bool,
    local_mechanism_persistence_virtual_profile_mass: f64,
    local_mechanism_persistence_max_sampling_probability: f64,
    known_mechanism_mask: u64,
    host_eligible_mask_by_bacteria: Vec<u64>,
    environmental_mechanism_floor_base: Vec<f64>,
    environmental_mechanism_floor_overrides: Vec<Vec<(f64, f64)>>,
    mechanism_reversion_rate: Vec<f64>,
    ratchet_enabled: bool,
    rpo_b_mechanism_idx: usize,
    mechanism_assignment_probability_on_any_r_gain: f64,
    rifampicin_drug_idx: Option<usize>,
    tb_guaranteed_rifampicin_resistance: f64,
}

impl AcquisitionProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.usize("dimension.bacteria", self.bacteria_count);
        identity.f64("carriage.disruption_limit", super::cdi::LIMIT);
        identity.f64_slice(
            "acquisition.base_log_odds[bacteria,context]",
            &self.base_log_odds_by_bacteria_context,
        );
        identity.f64_slice(
            "acquisition.vaccinated_log_odds[bacteria]",
            &self.vaccinated_log_odds_by_bacteria,
        );
        identity.f64_slice(
            "acquisition.microbiome_present_log_odds[bacteria]",
            &self.microbiome_present_log_odds_by_bacteria,
        );
        identity.optional_usize("acquisition.cdiff_bacteria_index", self.cdiff_bacteria_idx);
        identity.f64(
            "acquisition.cdiff_carrier_progression_log_odds_per_disruption",
            self.cdiff_carrier_progression_log_odds_per_disruption,
        );
        identity.f64(
            "acquisition.cdiff_carrier_progression_max_log_odds",
            self.cdiff_carrier_progression_max_log_odds,
        );
        identity.f64_slice(
            "acquisition.hospital_log_odds[bacteria]",
            &self.hospital_log_odds_by_bacteria,
        );
        identity.f64_slice(
            "acquisition.microbiome_vs_infection_log_odds[bacteria]",
            &self.microbiome_vs_infection_log_odds_by_bacteria,
        );
        identity.optional_usize("special.tb_bacteria_index", self.tb_bacteria_idx);
        identity.optional_usize(
            "special.gonorrhoeae_bacteria_index",
            self.gonorrhoeae_bacteria_idx,
        );
        identity.f64_slice("era.tb_multiplier[era]", &self.tb_era_multiplier);
        identity.f64_slice(
            "era.gonorrhoeae_multiplier[era]",
            &self.gonorrhoeae_era_multiplier,
        );
        identity.f64_slice(
            "resistance.community_dilution[bacteria]",
            &self.community_resistance_dilution_by_bacteria,
        );
        identity.f64_slice(
            "resistance.hospital_prune_susceptible_percent[bacteria]",
            &self.hospital_resistance_prune_susceptible_percent_by_bacteria,
        );
        identity.f64(
            "sampling.microbiome_multiplier",
            self.microbiome_acquisition_sampling_multiplier,
        );
        identity.f64(
            "inheritance.carrier_resistance_probability",
            self.carrier_resistance_inheritance_probability,
        );
        identity.f64(
            "infection.from_microbiome_dampening",
            self.infection_from_microbiome_dampening,
        );
        identity.f64(
            "profile.community_cache_retention",
            self.community_profile_cache_retention,
        );
        identity.f64(
            "profile.hospital_cache_retention",
            self.hospital_profile_cache_retention,
        );
        identity.bool(
            "local_persistence.enabled",
            self.local_mechanism_persistence_enabled,
        );
        identity.f64(
            "local_persistence.virtual_profile_mass",
            self.local_mechanism_persistence_virtual_profile_mass,
        );
        identity.f64(
            "local_persistence.maximum_sampling_probability",
            self.local_mechanism_persistence_max_sampling_probability,
        );
        identity.u64("resistance.known_mechanism_mask", self.known_mechanism_mask);
        identity.u64_slice(
            "resistance.host_eligible_mask[bacteria]",
            &self.host_eligible_mask_by_bacteria,
        );
        identity.f64_slice(
            "resistance.environmental_floor_base[bacteria,mechanism]",
            &self.environmental_mechanism_floor_base,
        );
        let mut override_offsets =
            Vec::with_capacity(self.environmental_mechanism_floor_overrides.len() + 1);
        let mut override_threshold = Vec::new();
        let mut override_floor = Vec::new();
        override_offsets.push(0usize);
        for overrides in &self.environmental_mechanism_floor_overrides {
            for &(threshold, floor) in overrides {
                override_threshold.push(threshold);
                override_floor.push(floor);
            }
            override_offsets.push(override_threshold.len());
        }
        identity.usize_slice(
            "resistance.environmental_override_offset[cell_boundary]",
            &override_offsets,
        );
        identity.f64_slice(
            "resistance.environmental_override_threshold[override]",
            &override_threshold,
        );
        identity.f64_slice(
            "resistance.environmental_override_floor[override]",
            &override_floor,
        );
        identity.f64_slice(
            "resistance.mechanism_reversion_rate[mechanism]",
            &self.mechanism_reversion_rate,
        );
        identity.bool("resistance.ratchet_enabled", self.ratchet_enabled);
        identity.usize("resistance.rpo_b_mechanism_index", self.rpo_b_mechanism_idx);
        identity.f64(
            "resistance.assignment_probability_on_any_gain",
            self.mechanism_assignment_probability_on_any_r_gain,
        );
        identity.optional_usize("resistance.rifampicin_drug_index", self.rifampicin_drug_idx);
        identity.f64(
            "resistance.tb_guaranteed_rifampicin_probability",
            self.tb_guaranteed_rifampicin_resistance,
        );
        identity.u64("external_only_bacteria", self.external_only_mask);
        identity.finish("acquisition")
    }

    pub fn from_default_store() -> Self {
        Self::from_store(parameter_store())
    }

    pub fn from_store(store: &ParameterStore) -> Self {
        let bacteria_count = BACTERIA_LIST.len();
        let mechanism_count = ResistanceMechanism::all().len();
        let (environmental_mechanism_floor_base, environmental_mechanism_floor_overrides) =
            store.environmental_floors.export_flat_schedule();
        let parameter_key_cache = ParameterKeyCache::from_store(store);
        let mechanism_index = |mechanism: ResistanceMechanism| {
            ResistanceMechanism::all()
                .iter()
                .position(|&candidate| candidate == mechanism)
                .expect("v3 acquisition mechanism should exist")
        };
        let mut base_log_odds_by_bacteria_context =
            vec![0.0; bacteria_count * ACQUISITION_CONTEXT_COUNT];
        for bacteria_idx in 0..bacteria_count {
            let mgen = super::sti::kind(bacteria_idx) == Some(super::sti::MGEN);
            for in_hospital in [false, true] {
                for (region_idx, &region) in REGION_ORDER.iter().enumerate() {
                    for age_bucket in 0..ACQUISITION_AGE_BUCKET_COUNT {
                        let context =
                            AcquisitionPersonContext::new(region_idx, age_bucket, in_hospital);
                        base_log_odds_by_bacteria_context
                            [bacteria_idx * ACQUISITION_CONTEXT_COUNT + context.index()] =
                            store.bacteria.acquisition_log_odds_baseline[bacteria_idx]
                                + if mgen {
                                    super::sti::MGEN_AGE[age_bucket]
                                } else {
                                    store
                                        .age_categories
                                        .bacteria_age_log_odds(bacteria_idx, age_bucket)
                                }
                                + store
                                    .region_bacteria
                                    .acquisition_log_odds(region, bacteria_idx)
                                + store.age_categories.bacteria_region_age_log_odds(
                                    region,
                                    bacteria_idx,
                                    age_bucket,
                                );
                    }
                }
            }
        }

        Self {
            bacteria_count,
            base_log_odds_by_bacteria_context,
            vaccinated_log_odds_by_bacteria: store.bacteria.log_odds_vaccinated.clone(),
            microbiome_present_log_odds_by_bacteria: store
                .bacteria
                .log_odds_microbiome_present
                .clone(),
            cdiff_bacteria_idx: BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == "clostridioides_difficile"),
            cdiff_carrier_progression_log_odds_per_disruption: store
                .globals
                .cdiff_carrier_progression_log_odds_per_disruption,
            cdiff_carrier_progression_max_log_odds: store
                .globals
                .cdiff_carrier_progression_max_log_odds,
            hospital_log_odds_by_bacteria: store.bacteria.log_odds_hospital_acquired.clone(),
            microbiome_vs_infection_log_odds_by_bacteria: store
                .bacteria
                .microbiome_vs_infection_log_odds
                .clone(),
            // These positions are reserved even in a no-exposure sensitivity run.
            external_only_mask: BACTERIA_LIST
                .iter()
                .enumerate()
                .filter(|(_, b)| {
                    matches!(
                        **b,
                        "helicobacter_pylori" | "mdr_mycobacterium_tuberculosis"
                    )
                })
                .fold(0, |m, (i, _)| m | (1u64 << i)),
            tb_bacteria_idx: BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == "mdr_mycobacterium_tuberculosis"),
            gonorrhoeae_bacteria_idx: BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == "neisseria_gonorrhoeae"),
            tb_era_multiplier: [
                store.globals.mdr_tb_pre_antibiotic_era_multiplier,
                store.globals.mdr_tb_early_antibiotic_era_multiplier,
                store.globals.mdr_tb_modern_era_multiplier,
            ],
            gonorrhoeae_era_multiplier: [
                store
                    .globals
                    .neisseria_gonorrhoeae_pre_1980_acquisition_multiplier,
                store
                    .globals
                    .neisseria_gonorrhoeae_pre_2000_acquisition_multiplier,
                store
                    .globals
                    .neisseria_gonorrhoeae_modern_acquisition_multiplier,
            ],
            community_resistance_dilution_by_bacteria: store
                .bacteria
                .community_resistance_dilution_factor
                .clone(),
            hospital_resistance_prune_susceptible_percent_by_bacteria: store
                .bacteria
                .hospital_resistance_prune_susceptible_percent
                .clone(),
            microbiome_acquisition_sampling_multiplier: store
                .required_numeric(RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY),
            carrier_resistance_inheritance_probability: store
                .globals
                .carrier_resistance_inheritance_probability,
            infection_from_microbiome_dampening: store.globals.infection_from_microbiome_dampening,
            community_profile_cache_retention: store.globals.community_profile_cache_retention,
            hospital_profile_cache_retention: store.globals.hospital_profile_cache_retention,
            local_mechanism_persistence_enabled: store.globals.local_mechanism_persistence_enabled,
            local_mechanism_persistence_virtual_profile_mass: store
                .globals
                .local_mechanism_persistence_virtual_profile_mass,
            local_mechanism_persistence_max_sampling_probability: store
                .globals
                .local_mechanism_persistence_max_sampling_probability,
            known_mechanism_mask: ResistanceMechanism::all()
                .iter()
                .enumerate()
                .fold(0u64, |mask, (idx, _)| mask | (1u64 << idx)),
            host_eligible_mask_by_bacteria: (0..bacteria_count)
                .map(|bacteria_idx| {
                    store
                        .bacteria_mechanism_status
                        .host_eligible_mask(bacteria_idx)
                })
                .collect(),
            environmental_mechanism_floor_base,
            environmental_mechanism_floor_overrides,
            mechanism_reversion_rate: (0..mechanism_count)
                .map(|mechanism_idx| store.resistance_mechanism.reversion_rate(mechanism_idx))
                .collect(),
            ratchet_enabled: store.required_numeric(RUN_PATHWAY_RATCHET_ENABLED_KEY) > 0.5,
            rpo_b_mechanism_idx: mechanism_index(ResistanceMechanism::MutationRpoB),
            mechanism_assignment_probability_on_any_r_gain: store
                .globals
                .mechanism_assignment_probability_on_any_r_gain,
            rifampicin_drug_idx: DRUG_SHORT_NAMES
                .iter()
                .position(|&drug| drug == "rifampicin"),
            tb_guaranteed_rifampicin_resistance: parameter_key_cache
                .tb_guaranteed_rifampicin_resistance,
        }
    }

    #[inline]
    pub fn bacteria_count(&self) -> usize {
        self.bacteria_count
    }

    #[inline]
    pub fn community_resistance_dilution(&self, bacteria_idx: usize) -> f64 {
        self.community_resistance_dilution_by_bacteria[bacteria_idx]
    }

    #[inline]
    pub fn hospital_resistance_prune_susceptible_percent(&self) -> &[f64] {
        &self.hospital_resistance_prune_susceptible_percent_by_bacteria
    }

    #[inline]
    pub fn microbiome_profile_inheritance_probability(
        &self,
        bacteria_idx: usize,
        hospitalized: bool,
        counterfactual_resistance_multiplier: f64,
    ) -> f64 {
        // Tip `carriage_profile_sampling_probability`: hospital acquisitions draw
        // from the hospital profile stratum undiluted; community acquisitions apply
        // the per-bacterium source-mixture factor. No hospital resistance boost.
        let community_dilution = if hospitalized {
            1.0
        } else {
            self.community_resistance_dilution_by_bacteria[bacteria_idx]
        };
        (self.microbiome_acquisition_sampling_multiplier
            * community_dilution
            * counterfactual_resistance_multiplier)
            .clamp(0.0, 1.0)
    }

    #[inline]
    pub fn infection_human_reservoir_probability(
        &self,
        bacteria_idx: usize,
        hospital_acquired: bool,
    ) -> f64 {
        if hospital_acquired {
            1.0
        } else {
            self.community_resistance_dilution_by_bacteria[bacteria_idx].clamp(0.0, 1.0)
        }
    }

    #[inline]
    pub fn carrier_inheritance_probability(&self) -> f64 {
        self.carrier_resistance_inheritance_probability
            .clamp(0.0, 1.0)
    }

    #[inline]
    pub fn infection_from_microbiome_dampening(&self) -> f64 {
        self.infection_from_microbiome_dampening.clamp(0.0, 1.0)
    }

    #[inline]
    pub fn community_profile_cache_retention(&self) -> f64 {
        self.community_profile_cache_retention
    }

    #[inline]
    pub fn hospital_profile_cache_retention(&self) -> f64 {
        self.hospital_profile_cache_retention
    }

    /// The exchange receives the persistence parameters frozen at program build.
    /// The acquisition loop does not reread these parameters from global configuration.
    #[inline]
    pub(crate) fn local_persistence_params(
        &self,
    ) -> crate::engine_v3::profile_reservoir::LocalPersistenceParams {
        crate::engine_v3::profile_reservoir::LocalPersistenceParams {
            enabled: self.local_mechanism_persistence_enabled,
            virtual_profile_mass: self.local_mechanism_persistence_virtual_profile_mass,
            max_sampling_probability: self.local_mechanism_persistence_max_sampling_probability,
        }
    }

    /// Test the program's copy against the exchange used for routing and sampling.
    /// The predicate must complement the sampling gate's early return even for
    /// a NaN cap. The parser normalizes NaN mass to `0.0`.
    #[cfg(test)]
    #[inline]
    pub(crate) fn local_persistence_active(&self) -> bool {
        self.local_mechanism_persistence_enabled
            && !(self.local_mechanism_persistence_virtual_profile_mass <= 0.0)
            && !(self.local_mechanism_persistence_max_sampling_probability <= 0.0)
    }

    #[inline]
    pub fn sanitize_profile(&self, mask: u64) -> u64 {
        mask & self.known_mechanism_mask
    }

    #[inline]
    pub fn known_mechanism_mask(&self) -> u64 {
        self.known_mechanism_mask
    }

    /// Canonical per-bacterium mechanism mask of host-eligible mechanisms
    /// (bit i = mechanism i), compiled from `BacteriaMechanismStatuses`.
    /// Mirrors `V3ScientificProgram::host_eligible_mechanism_mask`.
    #[inline]
    pub fn host_eligible_mechanism_mask(&self, bacteria_idx: usize) -> u64 {
        self.host_eligible_mask_by_bacteria[bacteria_idx]
    }

    #[inline]
    pub fn environmental_mechanism_floor(
        &self,
        bacteria_idx: usize,
        mechanism_idx: usize,
        year: f64,
    ) -> f64 {
        let flat_idx = bacteria_idx * self.mechanism_reversion_rate.len() + mechanism_idx;
        if let Some(overrides) = self.environmental_mechanism_floor_overrides.get(flat_idx) {
            for &(cutoff_year, value) in overrides {
                if year < cutoff_year {
                    return value;
                }
            }
        }
        self.environmental_mechanism_floor_base[flat_idx]
    }

    #[inline]
    pub fn mechanism_reversion_rate(&self, mechanism_idx: usize) -> f64 {
        self.mechanism_reversion_rate[mechanism_idx]
    }

    #[inline]
    pub fn ratchet_floor(&self, mechanism_idx: usize, peak_prevalence: f64) -> f64 {
        if !self.ratchet_enabled
            || (self.mechanism_reversion_rate[mechanism_idx]
                > RATCHET_REVERSION_RATE_THRESHOLD_PER_DAY
                && mechanism_idx != self.rpo_b_mechanism_idx)
        {
            return 0.0;
        }

        ((peak_prevalence / RATCHET_PREVALENCE_STEP).floor() * RATCHET_PREVALENCE_STEP)
            .min(RATCHET_MAX_ASSIGNMENT_PROBABILITY)
    }

    #[inline]
    pub fn mechanism_assignment_probability_on_any_r_gain(&self) -> f64 {
        self.mechanism_assignment_probability_on_any_r_gain
            .clamp(0.0, 1.0)
    }

    #[inline]
    pub fn is_tb(&self, bacteria_idx: usize) -> bool {
        self.tb_bacteria_idx == Some(bacteria_idx)
    }

    #[inline]
    pub fn rifampicin_drug_idx(&self) -> Option<usize> {
        self.rifampicin_drug_idx
    }

    #[inline]
    pub fn tb_guaranteed_rifampicin_resistance(&self) -> f64 {
        self.tb_guaranteed_rifampicin_resistance
    }

    #[inline]
    pub fn base_log_odds(&self, bacteria_idx: usize, context_idx: usize) -> f64 {
        self.base_log_odds_by_bacteria_context
            [bacteria_idx * ACQUISITION_CONTEXT_COUNT + context_idx]
    }

    #[inline]
    pub fn infection_probability(
        &self,
        bacteria_idx: usize,
        context: AcquisitionPersonContext,
        vaccinated: bool,
        has_microbiome: bool,
        disruption: f64,
        timestep: u64,
    ) -> f64 {
        let mut log_odds = self.base_log_odds(bacteria_idx, context.index())
            + sanitation_log_odds(simulation_year(timestep), context.in_hospital);
        if vaccinated {
            log_odds += self.vaccinated_log_odds_by_bacteria[bacteria_idx];
        }
        if has_microbiome {
            log_odds += self.microbiome_present_log_odds_by_bacteria[bacteria_idx];
        }
        log_odds +=
            self.cdiff_carrier_progression_log_odds(bacteria_idx, has_microbiome, disruption);
        if context.in_hospital {
            log_odds += self.hospital_log_odds_by_bacteria[bacteria_idx];
        }
        (logistic(log_odds) * self.special_multiplier(bacteria_idx, simulation_year(timestep)))
            .clamp(0.0, 1.0)
    }

    #[inline]
    pub fn microbiome_probability(
        &self,
        bacteria_idx: usize,
        context: AcquisitionPersonContext,
        vaccinated: bool,
        disruption: f64,
        timestep: u64,
    ) -> f64 {
        // Named microbiome-compartment policy (official 13e99a3
        // rules/mod.rs:5511): a bacterium without a carriage compartment can
        // never acquire one, so its exact acquisition probability is exactly
        // zero. Same gate as the envelope: every acceptance path (scalar,
        // decomposed, native) sees it with no draw consumed and no RNG
        // cadence change for eligible bacteria.
        if !crate::simulation::population::bacterium_has_microbiome_compartment(bacteria_idx) {
            return 0.0;
        }
        let mut log_odds = self.base_log_odds(bacteria_idx, context.index())
            + self.microbiome_vs_infection_log_odds_by_bacteria[bacteria_idx]
            + super::cdi::carriage_effect(disruption)
            + sanitation_log_odds(simulation_year(timestep), context.in_hospital);
        if vaccinated {
            log_odds += self.vaccinated_log_odds_by_bacteria[bacteria_idx];
        }
        if context.in_hospital {
            log_odds += self.hospital_log_odds_by_bacteria[bacteria_idx];
        }
        (logistic(log_odds) * self.special_multiplier(bacteria_idx, simulation_year(timestep)))
            .clamp(0.0, 1.0)
    }

    pub fn infection_envelope_probability(
        &self,
        bacteria_idx: usize,
        context: AcquisitionPersonContext,
    ) -> f64 {
        let mut log_odds = self.base_log_odds(bacteria_idx, context.index())
            + MAX_SANITATION_LOG_ODDS
            + self.vaccinated_log_odds_by_bacteria[bacteria_idx].max(0.0)
            + self.microbiome_present_log_odds_by_bacteria[bacteria_idx].max(0.0)
            + if self.cdiff_bacteria_idx == Some(bacteria_idx)
                && self.cdiff_carrier_progression_log_odds_per_disruption > 0.0
                && crate::simulation::population::bacterium_has_microbiome_compartment(bacteria_idx)
            {
                self.cdiff_carrier_progression_max_log_odds
            } else {
                0.0
            };
        if context.in_hospital {
            log_odds += self.hospital_log_odds_by_bacteria[bacteria_idx];
        }
        (logistic(log_odds) * self.maximum_special_multiplier(bacteria_idx)).clamp(0.0, 1.0)
    }

    /// Bounded active-infection log-odds contribution for an existing
    /// C. difficile carrier. The disruption reservoir itself is maintained by
    /// the existing treatment/acquisition recurrence; this function is a pure
    /// observation and consumes no RNG.
    #[inline]
    pub fn cdiff_carrier_progression_log_odds(
        &self,
        bacteria_idx: usize,
        has_microbiome: bool,
        disruption: f64,
    ) -> f64 {
        if self.cdiff_bacteria_idx != Some(bacteria_idx)
            || !has_microbiome
            || !crate::simulation::population::bacterium_has_microbiome_compartment(bacteria_idx)
            || self.cdiff_carrier_progression_log_odds_per_disruption <= 0.0
            || self.cdiff_carrier_progression_max_log_odds <= 0.0
        {
            return 0.0;
        }
        if disruption.is_nan() || disruption <= 0.0 {
            return 0.0;
        }
        if disruption.is_infinite() {
            return self.cdiff_carrier_progression_max_log_odds;
        }
        (disruption * self.cdiff_carrier_progression_log_odds_per_disruption)
            .min(self.cdiff_carrier_progression_max_log_odds)
    }

    pub fn microbiome_envelope_probability(
        &self,
        bacteria_idx: usize,
        context: AcquisitionPersonContext,
        disruption_upper_bound: f64,
    ) -> f64 {
        // Named microbiome-compartment policy (official 13e99a3 rules/mod.rs:5511):
        // bacteria without a carriage compartment can never acquire one, so
        // their envelope probability is exactly zero. Gating here covers every
        // generation path (scalar, decomposed, and native) with no draw
        // consumed and no RNG cadence change for eligible bacteria.
        if !crate::simulation::population::bacterium_has_microbiome_compartment(bacteria_idx) {
            return 0.0;
        }
        let mut log_odds = self.base_log_odds(bacteria_idx, context.index())
            + self.microbiome_vs_infection_log_odds_by_bacteria[bacteria_idx]
            + super::cdi::carriage_effect(disruption_upper_bound)
            + MAX_SANITATION_LOG_ODDS
            + self.vaccinated_log_odds_by_bacteria[bacteria_idx].max(0.0);
        if context.in_hospital {
            log_odds += self.hospital_log_odds_by_bacteria[bacteria_idx];
        }
        (logistic(log_odds) * self.maximum_special_multiplier(bacteria_idx)).clamp(0.0, 1.0)
    }

    #[inline]
    pub(crate) fn active_organisms(&self, mask: u64) -> u64 {
        mask & !self.external_only_mask
    }

    #[inline]
    pub fn special_multiplier(&self, bacteria_idx: usize, year: f64) -> f64 {
        if self.external_only_mask & (1u64 << bacteria_idx) != 0 {
            return 0.0;
        }
        if self.tb_bacteria_idx == Some(bacteria_idx) {
            if year < 1944.0 {
                self.tb_era_multiplier[0]
            } else if year < 1966.0 {
                self.tb_era_multiplier[1]
            } else {
                self.tb_era_multiplier[2]
            }
        } else if self.gonorrhoeae_bacteria_idx == Some(bacteria_idx) {
            if year < 1980.0 {
                self.gonorrhoeae_era_multiplier[0]
            } else if year < 2000.0 {
                self.gonorrhoeae_era_multiplier[1]
            } else {
                self.gonorrhoeae_era_multiplier[2]
            }
        } else {
            1.0
        }
    }

    #[inline]
    pub(crate) fn microbiome_probability_epoch_key(&self, timestep: u64) -> [u64; 4] {
        let year = simulation_year(timestep);
        [
            sanitation_log_odds(year, false).to_bits(),
            sanitation_log_odds(year, true).to_bits(),
            self.tb_bacteria_idx
                .map_or(1.0, |bacteria_idx| {
                    self.special_multiplier(bacteria_idx, year)
                })
                .to_bits(),
            self.gonorrhoeae_bacteria_idx
                .map_or(1.0, |bacteria_idx| {
                    self.special_multiplier(bacteria_idx, year)
                })
                .to_bits(),
        ]
    }

    #[inline]
    fn maximum_special_multiplier(&self, bacteria_idx: usize) -> f64 {
        if self.external_only_mask & (1u64 << bacteria_idx) != 0 {
            return 0.0;
        }
        if self.tb_bacteria_idx == Some(bacteria_idx) {
            self.tb_era_multiplier.into_iter().fold(0.0, f64::max)
        } else if self.gonorrhoeae_bacteria_idx == Some(bacteria_idx) {
            self.gonorrhoeae_era_multiplier
                .into_iter()
                .fold(0.0, f64::max)
        } else {
            1.0
        }
    }
}

#[derive(Debug, Clone)]
pub struct AcquisitionEnvelopeTable {
    bacteria_count: usize,
    disruption_tier_width: f64,
    disruption_tier_count: usize,
    infection_probability: Vec<f64>,
    infection_log_failure: Vec<f64>,
    microbiome_probability: Vec<f64>,
    microbiome_log_failure: Vec<f64>,
    shared_decomposition_bounds: Arc<RwLock<Vec<Arc<AcquisitionDecompositionBounds>>>>,
}

impl AcquisitionEnvelopeTable {
    pub fn new(
        program: &AcquisitionProgram,
        disruption_tier_width: f64,
        disruption_tier_count: usize,
    ) -> Self {
        assert!(disruption_tier_width.is_finite() && disruption_tier_width > 0.0);
        let disruption_tier_count = disruption_tier_count.max(2).min(u16::MAX as usize);
        let mut infection_probability =
            vec![0.0; program.bacteria_count() * ACQUISITION_CONTEXT_COUNT];
        let mut infection_log_failure = vec![0.0; infection_probability.len()];
        let mut microbiome_probability =
            vec![0.0; program.bacteria_count() * ACQUISITION_CONTEXT_COUNT * disruption_tier_count];
        let mut microbiome_log_failure = vec![0.0; microbiome_probability.len()];

        for bacteria_idx in 0..program.bacteria_count() {
            for context_idx in 0..ACQUISITION_CONTEXT_COUNT {
                let context = context_from_index(context_idx);
                let infection_idx = bacteria_idx * ACQUISITION_CONTEXT_COUNT + context_idx;
                let probability = program.infection_envelope_probability(bacteria_idx, context);
                infection_probability[infection_idx] = probability;
                infection_log_failure[infection_idx] = log_failure(probability);

                for tier in 0..disruption_tier_count {
                    let disruption_upper_bound = if tier + 1 == disruption_tier_count {
                        f64::INFINITY
                    } else {
                        (tier + 1) as f64 * disruption_tier_width
                    };
                    let probability = program.microbiome_envelope_probability(
                        bacteria_idx,
                        context,
                        disruption_upper_bound,
                    );
                    let microbiome_idx = (bacteria_idx * ACQUISITION_CONTEXT_COUNT + context_idx)
                        * disruption_tier_count
                        + tier;
                    microbiome_probability[microbiome_idx] = probability;
                    microbiome_log_failure[microbiome_idx] = log_failure(probability);
                }
            }
        }

        let table = Self {
            bacteria_count: program.bacteria_count(),
            disruption_tier_width,
            disruption_tier_count,
            infection_probability,
            infection_log_failure,
            microbiome_probability,
            microbiome_log_failure,
            shared_decomposition_bounds: Arc::new(RwLock::new(Vec::new())),
        };
        for timestep in ACQUISITION_STABLE_EPOCH_TIMESTEPS {
            table.prepare_shared_decomposition_bounds(program, timestep);
        }
        table
    }

    /// Keep only the named infection envelope for this test. Zeroing all other
    /// infection and microbiome envelopes lets the scalar generator visit the
    /// single target group and member without previewing unrelated work.
    #[cfg(test)]
    pub(crate) fn zeroed_except_infection(
        &self,
        keep_bacteria: usize,
        keep_context: usize,
    ) -> Self {
        let mut copy = self.clone();
        let keep = keep_bacteria * ACQUISITION_CONTEXT_COUNT + keep_context;
        for (idx, probability) in copy.infection_probability.iter_mut().enumerate() {
            if idx != keep {
                *probability = 0.0;
            }
        }
        for (idx, value) in copy.infection_log_failure.iter_mut().enumerate() {
            if idx != keep {
                *value = 0.0;
            }
        }
        copy.microbiome_probability.fill(0.0);
        copy.microbiome_log_failure.fill(0.0);
        copy
    }

    fn prepare_shared_decomposition_bounds(&self, program: &AcquisitionProgram, timestep: u64) {
        let key = program.microbiome_probability_epoch_key(timestep);
        if self
            .shared_decomposition_bounds
            .read()
            .expect("acquisition decomposition bounds lock should not be poisoned")
            .iter()
            .any(|bounds| bounds.key == key)
        {
            return;
        }
        let bounds = Arc::new(AcquisitionDecompositionBounds::new(
            program, self, timestep, key,
        ));
        self.shared_decomposition_bounds
            .write()
            .expect("acquisition decomposition bounds lock should not be poisoned")
            .push(bounds);
    }

    pub fn shared_decomposition_bounds(
        &self,
        program: &AcquisitionProgram,
        timestep: u64,
    ) -> Option<Arc<AcquisitionDecompositionBounds>> {
        let key = program.microbiome_probability_epoch_key(timestep);
        self.shared_decomposition_bounds
            .read()
            .expect("acquisition decomposition bounds lock should not be poisoned")
            .iter()
            .find(|bounds| bounds.key == key)
            .cloned()
    }

    #[inline]
    pub fn disruption_tier_width(&self) -> f64 {
        self.disruption_tier_width
    }

    #[inline]
    pub fn disruption_tier_count(&self) -> usize {
        self.disruption_tier_count
    }

    #[inline]
    pub fn disruption_tier(&self, disruption: f64) -> usize {
        if !disruption.is_finite() || disruption < 0.0 {
            return usize::from(disruption.is_infinite() && disruption.is_sign_positive())
                * (self.disruption_tier_count - 1);
        }
        ((disruption / self.disruption_tier_width) as usize).min(self.disruption_tier_count - 1)
    }

    #[inline]
    fn disruption_tier_lower_bound(&self, tier: usize) -> f64 {
        debug_assert!(tier < self.disruption_tier_count);
        tier as f64 * self.disruption_tier_width
    }

    #[inline]
    fn disruption_tier_upper_bound(&self, tier: usize) -> f64 {
        debug_assert!(tier < self.disruption_tier_count);
        if tier + 1 == self.disruption_tier_count {
            f64::INFINITY
        } else {
            (tier + 1) as f64 * self.disruption_tier_width
        }
    }

    #[inline]
    pub(crate) fn infection(&self, bacteria_idx: usize, context_idx: usize) -> (f64, f64) {
        let idx = bacteria_idx * ACQUISITION_CONTEXT_COUNT + context_idx;
        (
            self.infection_probability[idx],
            self.infection_log_failure[idx],
        )
    }

    #[inline]
    fn microbiome(
        &self,
        bacteria_idx: usize,
        context_idx: usize,
        disruption_tier: usize,
    ) -> (f64, f64) {
        let idx = (bacteria_idx * ACQUISITION_CONTEXT_COUNT + context_idx)
            * self.disruption_tier_count
            + disruption_tier;
        (
            self.microbiome_probability[idx],
            self.microbiome_log_failure[idx],
        )
    }
}

#[derive(Debug)]
pub struct AcquisitionDecompositionBounds {
    key: [u64; 4],
    microbiome_group_count: usize,
    group_bounds: Vec<[f64; 3]>,
    group_log_failures: Vec<f64>,
    group_inverse_log_failures: Vec<f64>,
}

impl AcquisitionDecompositionBounds {
    fn new(
        program: &AcquisitionProgram,
        envelopes: &AcquisitionEnvelopeTable,
        timestep: u64,
        key: [u64; 4],
    ) -> Self {
        let microbiome_group_count = ACQUISITION_CONTEXT_COUNT * envelopes.disruption_tier_count;
        let group_count = program.bacteria_count() * microbiome_group_count;
        let mut bounds = Self {
            key,
            microbiome_group_count,
            group_bounds: vec![[0.0; 3]; group_count],
            group_log_failures: vec![0.0; group_count],
            group_inverse_log_failures: vec![0.0; group_count],
        };
        for bacteria_idx in 0..program.bacteria_count() {
            for context_idx in 0..ACQUISITION_CONTEXT_COUNT {
                let context = context_from_index(context_idx);
                for tier in 0..envelopes.disruption_tier_count {
                    let group = context_idx * envelopes.disruption_tier_count + tier;
                    let unvaccinated_low = program.microbiome_probability(
                        bacteria_idx,
                        context,
                        false,
                        envelopes.disruption_tier_lower_bound(tier),
                        timestep,
                    );
                    let unvaccinated_high = program.microbiome_probability(
                        bacteria_idx,
                        context,
                        false,
                        envelopes.disruption_tier_upper_bound(tier),
                        timestep,
                    );
                    let vaccinated_high = program.microbiome_probability(
                        bacteria_idx,
                        context,
                        true,
                        envelopes.disruption_tier_upper_bound(tier),
                        timestep,
                    );
                    let index = bounds.group_index(bacteria_idx, group);
                    bounds.group_bounds[index] = [
                        unvaccinated_low,
                        vaccinated_high,
                        unvaccinated_high.max(vaccinated_high),
                    ];
                    let envelope = bounds.group_bounds[index][2];
                    let log_failure = log_failure(envelope);
                    bounds.group_log_failures[index] = log_failure;
                    bounds.group_inverse_log_failures[index] = if envelope <= 0.0 {
                        0.0
                    } else {
                        log_failure.recip()
                    };
                }
            }
        }
        bounds
    }

    #[inline]
    fn group_index(&self, bacteria_idx: usize, group: usize) -> usize {
        bacteria_idx * self.microbiome_group_count + group
    }

    #[inline]
    fn probabilities(&self, bacteria_idx: usize, group: usize) -> ([f64; 2], [f64; 2]) {
        let [unvaccinated_low, vaccinated_high, envelope] =
            self.group_bounds[self.group_index(bacteria_idx, group)];
        ([unvaccinated_low, 0.0], [envelope, vaccinated_high])
    }

    #[inline]
    pub(crate) fn matches(&self, program: &AcquisitionProgram, timestep: u64) -> bool {
        self.key == program.microbiome_probability_epoch_key(timestep)
    }
}

#[derive(Debug, Clone)]
struct BitMatrix {
    columns: usize,
    words_per_row: usize,
    words: Vec<u64>,
}

impl BitMatrix {
    fn new(rows: usize, columns: usize) -> Self {
        let words_per_row = columns.saturating_add(63) / 64;
        Self {
            columns,
            words_per_row,
            words: vec![0; rows * words_per_row],
        }
    }

    #[inline]
    fn get(&self, row: usize, column: usize) -> bool {
        debug_assert!(column < self.columns);
        let word = self.words[row * self.words_per_row + column / 64];
        word & (1u64 << (column % 64)) != 0
    }

    #[inline]
    fn set(&mut self, row: usize, column: usize, value: bool) {
        debug_assert!(column < self.columns);
        let word = &mut self.words[row * self.words_per_row + column / 64];
        let bit = 1u64 << (column % 64);
        if value {
            *word |= bit;
        } else {
            *word &= !bit;
        }
    }

    #[cfg(test)]
    #[inline]
    fn count_row(&self, row: usize) -> u64 {
        let start = row * self.words_per_row;
        self.words[start..start + self.words_per_row]
            .iter()
            .map(|word| u64::from(word.count_ones()))
            .sum()
    }
}

#[derive(Debug, Clone)]
struct BitVector {
    len: usize,
    words: Vec<u64>,
}

impl BitVector {
    fn filled(len: usize) -> Self {
        let mut words = vec![u64::MAX; len.saturating_add(63) / 64];
        let tail_bits = len % 64;
        if tail_bits != 0 {
            *words.last_mut().expect("non-empty partial bit vector") = (1u64 << tail_bits) - 1;
        }
        Self { len, words }
    }

    #[inline]
    fn get(&self, index: usize) -> bool {
        debug_assert!(index < self.len);
        self.words[index / 64] & (1u64 << (index % 64)) != 0
    }

    #[inline]
    fn set(&mut self, index: usize, value: bool) {
        debug_assert!(index < self.len);
        let word = &mut self.words[index / 64];
        let bit = 1u64 << (index % 64);
        if value {
            *word |= bit;
        } else {
            *word &= !bit;
        }
    }
}

#[derive(Debug, Clone)]
struct SetBitIndices<'a> {
    words: &'a [u64],
    next_word: usize,
    current_word: u64,
}

impl<'a> SetBitIndices<'a> {
    #[inline]
    fn new(words: &'a [u64]) -> Self {
        Self {
            words,
            next_word: 0,
            current_word: 0,
        }
    }
}

impl Iterator for SetBitIndices<'_> {
    type Item = usize;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while self.current_word == 0 {
            self.current_word = *self.words.get(self.next_word)?;
            self.next_word += 1;
        }
        let bit = self.current_word.trailing_zeros() as usize;
        self.current_word &= self.current_word - 1;
        Some((self.next_word - 1) * 64 + bit)
    }
}

#[derive(Debug, Clone)]
pub struct AcquisitionPopulation {
    global_start: usize,
    people: usize,
    bacteria_count: usize,
    disruption_tier_count: usize,
    context: Vec<AcquisitionPersonContext>,
    disruption: Vec<f64>,
    alive: BitVector,
    context_position: Vec<u32>,
    microbiome_group: Vec<u32>,
    microbiome_group_position: Vec<u32>,
    context_members: Vec<Vec<u32>>,
    microbiome_group_members: Vec<Vec<u32>>,
    active_microbiome_group_words: Vec<u64>,
    canonical_microbiome_groups: bool,
    canonical_microbiome_group_counts: Vec<u32>,
    disruption_tier_moves: Vec<u32>,
    vaccinated: BitMatrix,
    vaccinated_counts: Vec<u64>,
    microbiome_present: BitMatrix,
    /// Person/bacterium pairs unavailable for carriage acquisition because
    /// carriage is already present or a positive infection episode owns the
    /// pair. Kept separately so `microbiome_present` remains the exact
    /// carriage-state authority used by outputs and infection covariates.
    microbiome_acquisition_blocked: BitMatrix,
    /// Exact per-bacterium carriage occupancy. This is maintained at the
    /// same transition boundary as `microbiome_present`, so daily output
    /// never has to rescan every person bit merely to recover S17/S24/S25.
    microbiome_counts: Vec<u64>,
    infection_present: BitMatrix,
}

impl AcquisitionPopulation {
    pub fn new(
        global_start: usize,
        contexts: Vec<AcquisitionPersonContext>,
        disruption: Vec<f64>,
        bacteria_count: usize,
        envelopes: &AcquisitionEnvelopeTable,
    ) -> Self {
        assert_eq!(contexts.len(), disruption.len());
        assert_eq!(bacteria_count, envelopes.bacteria_count);
        let people = contexts.len();
        let disruption_tier_count = envelopes.disruption_tier_count();
        let microbiome_group_count = ACQUISITION_CONTEXT_COUNT * disruption_tier_count;
        let mut population = Self {
            global_start,
            people,
            bacteria_count,
            disruption_tier_count,
            context: contexts,
            disruption,
            alive: BitVector::filled(people),
            context_position: vec![u32::MAX; people],
            microbiome_group: vec![u32::MAX; people],
            microbiome_group_position: vec![u32::MAX; people],
            context_members: (0..ACQUISITION_CONTEXT_COUNT).map(|_| Vec::new()).collect(),
            microbiome_group_members: (0..microbiome_group_count).map(|_| Vec::new()).collect(),
            active_microbiome_group_words: vec![0; microbiome_group_count.div_ceil(64)],
            canonical_microbiome_groups: false,
            canonical_microbiome_group_counts: Vec::new(),
            disruption_tier_moves: Vec::new(),
            vaccinated: BitMatrix::new(bacteria_count, people),
            vaccinated_counts: vec![0; bacteria_count],
            microbiome_present: BitMatrix::new(bacteria_count, people),
            microbiome_acquisition_blocked: BitMatrix::new(bacteria_count, people),
            microbiome_counts: vec![0; bacteria_count],
            infection_present: BitMatrix::new(bacteria_count, people),
        };
        for person in 0..people {
            population.add_person_to_groups(person, envelopes);
        }
        population
    }

    #[inline]
    pub fn people(&self) -> usize {
        self.people
    }

    #[inline]
    pub fn global_person(&self, local_person: usize) -> usize {
        self.global_start + local_person
    }

    /// Fail-closed proof that the CurrentDemography constructor left every
    /// acquisition index consistent with its authoritative per-person state
    /// and no run-phase scratch or occupancy behind.
    pub(crate) fn assert_pristine_current_demography(
        &self,
        global_start: usize,
        alive_by_person: &[u8],
        envelopes: &AcquisitionEnvelopeTable,
    ) {
        assert_eq!(self.global_start, global_start);
        assert_eq!(self.people, alive_by_person.len());
        assert_eq!(self.bacteria_count, envelopes.bacteria_count);
        assert_eq!(
            self.disruption_tier_count,
            envelopes.disruption_tier_count()
        );
        assert_eq!(self.context.len(), self.people);
        assert_eq!(self.disruption.len(), self.people);
        assert_eq!(self.alive.len, self.people);
        assert_eq!(self.context_position.len(), self.people);
        assert_eq!(self.microbiome_group.len(), self.people);
        assert_eq!(self.microbiome_group_position.len(), self.people);
        assert_eq!(self.context_members.len(), ACQUISITION_CONTEXT_COUNT);

        let group_count = ACQUISITION_CONTEXT_COUNT * self.disruption_tier_count;
        assert!(!self.canonical_microbiome_groups);
        assert!(self.canonical_microbiome_group_counts.is_empty());
        assert!(self.disruption_tier_moves.is_empty());
        assert_eq!(self.microbiome_group_members.len(), group_count);
        assert_eq!(
            self.active_microbiome_group_words.len(),
            group_count.div_ceil(64)
        );

        let mut context_seen = vec![0u8; self.people];
        for (context, members) in self.context_members.iter().enumerate() {
            for (position, &person) in members.iter().enumerate() {
                let person = person as usize;
                assert!(person < self.people);
                assert_eq!(self.context[person].index(), context);
                assert_eq!(self.context_position[person], position as u32);
                context_seen[person] = context_seen[person]
                    .checked_add(1)
                    .expect("duplicate acquisition context membership");
            }
        }

        let mut microbiome_group_seen = vec![0u8; self.people];
        for (group, members) in self.microbiome_group_members.iter().enumerate() {
            let active =
                self.active_microbiome_group_words[group / 64] & (1u64 << (group % 64)) != 0;
            assert_eq!(active, !members.is_empty());
            for (position, &person) in members.iter().enumerate() {
                let person = person as usize;
                assert!(person < self.people);
                assert_eq!(self.microbiome_group[person], group as u32);
                assert_eq!(self.microbiome_group_position[person], position as u32);
                microbiome_group_seen[person] = microbiome_group_seen[person]
                    .checked_add(1)
                    .expect("duplicate acquisition microbiome-group membership");
            }
        }
        if group_count % 64 != 0 {
            let valid = (1u64 << (group_count % 64)) - 1;
            assert_eq!(
                self.active_microbiome_group_words
                    .last()
                    .copied()
                    .unwrap_or(0)
                    & !valid,
                0
            );
        }

        for person in 0..self.people {
            let alive = match alive_by_person[person] {
                0 => false,
                1 => true,
                value => panic!("invalid CurrentDemography alive value {value}"),
            };
            assert_eq!(self.alive.get(person), alive);
            assert_eq!(context_seen[person], u8::from(alive));
            assert_eq!(microbiome_group_seen[person], u8::from(alive));
            if alive {
                let expected_group = self.context[person].index() * self.disruption_tier_count
                    + envelopes.disruption_tier(self.disruption[person]);
                assert_eq!(self.microbiome_group[person], expected_group as u32);
            } else {
                assert_eq!(self.context_position[person], u32::MAX);
                assert_eq!(self.microbiome_group[person], u32::MAX);
                assert_eq!(self.microbiome_group_position[person], u32::MAX);
            }
        }

        let words_per_row = self.people.div_ceil(64);
        for matrix in [
            &self.vaccinated,
            &self.microbiome_present,
            &self.microbiome_acquisition_blocked,
            &self.infection_present,
        ] {
            assert_eq!(matrix.columns, self.people);
            assert_eq!(matrix.words_per_row, words_per_row);
            assert_eq!(matrix.words.len(), self.bacteria_count * words_per_row);
            assert!(matrix.words.iter().all(|&word| word == 0));
        }
        assert_eq!(self.vaccinated_counts.len(), self.bacteria_count);
        assert!(self.vaccinated_counts.iter().all(|&count| count == 0));
        assert_eq!(self.microbiome_counts.len(), self.bacteria_count);
        assert!(self.microbiome_counts.iter().all(|&count| count == 0));
    }

    #[inline]
    pub fn context(&self, person: usize) -> AcquisitionPersonContext {
        self.context[person]
    }

    #[inline]
    pub fn disruption(&self, person: usize) -> f64 {
        self.disruption[person]
    }

    #[inline]
    pub fn is_vaccinated(&self, bacteria_idx: usize, person: usize) -> bool {
        self.vaccinated.get(bacteria_idx, person)
    }

    #[inline]
    pub fn has_microbiome(&self, bacteria_idx: usize, person: usize) -> bool {
        self.microbiome_present.get(bacteria_idx, person)
    }

    pub fn microbiome_counts(&self) -> impl Iterator<Item = u64> + '_ {
        self.microbiome_counts.iter().copied()
    }

    pub fn vaccinated_counts(&self) -> impl Iterator<Item = u64> + '_ {
        self.vaccinated_counts.iter().copied()
    }

    #[inline]
    pub fn is_infected(&self, bacteria_idx: usize, person: usize) -> bool {
        self.infection_present.get(bacteria_idx, person)
    }

    #[inline]
    pub fn set_vaccinated(&mut self, bacteria_idx: usize, person: usize, value: bool) {
        let previous = self.vaccinated.get(bacteria_idx, person);
        if previous == value {
            return;
        }
        self.vaccinated.set(bacteria_idx, person, value);
        if value {
            self.vaccinated_counts[bacteria_idx] += 1;
        } else {
            self.vaccinated_counts[bacteria_idx] = self.vaccinated_counts[bacteria_idx]
                .checked_sub(1)
                .expect("v3 vaccination count underflow");
        }
    }

    #[inline]
    pub fn set_microbiome(&mut self, bacteria_idx: usize, person: usize, value: bool) {
        let previous = self.microbiome_present.get(bacteria_idx, person);
        if previous == value {
            return;
        }
        self.microbiome_present.set(bacteria_idx, person, value);
        self.microbiome_acquisition_blocked.set(
            bacteria_idx,
            person,
            value || self.infection_present.get(bacteria_idx, person),
        );
        if value {
            self.microbiome_counts[bacteria_idx] = self.microbiome_counts[bacteria_idx]
                .checked_add(1)
                .expect("v3 microbiome count overflow");
        } else {
            self.microbiome_counts[bacteria_idx] = self.microbiome_counts[bacteria_idx]
                .checked_sub(1)
                .expect("v3 microbiome count underflow");
        }
    }

    /// `set_microbiome(bacteria_idx, person, true)` for the acquisition commit,
    /// with the pair's word and bit resolved once and shared by the presence
    /// read, the presence write and the blocked write. An acquisition blocks
    /// the pair whatever the episode plane holds (`true || infection_present`
    /// short-circuits in `set_microbiome` as well), so that plane is not read.
    /// Every transition, its order, the idempotent early return and the checked
    /// count are those of `set_microbiome`.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline]
    pub(crate) fn set_microbiome_acquired(&mut self, bacteria_idx: usize, person: usize) {
        debug_assert!(person < self.people);
        debug_assert_eq!(
            self.microbiome_present.words_per_row,
            self.microbiome_acquisition_blocked.words_per_row
        );
        let word = bacteria_idx * self.microbiome_present.words_per_row + person / 64;
        let bit = 1u64 << (person % 64);
        let present = &mut self.microbiome_present.words[word];
        if *present & bit != 0 {
            return;
        }
        *present |= bit;
        self.microbiome_acquisition_blocked.words[word] |= bit;
        self.microbiome_counts[bacteria_idx] = self.microbiome_counts[bacteria_idx]
            .checked_add(1)
            .expect("v3 microbiome count overflow");
    }

    /// Look-ahead for one upcoming carriage acquisition: the episode-ownership
    /// word its writer rechecks and the presence and blocked words its commit
    /// updates. The three planes share one shape, so one resolved word position
    /// serves all of them. Hints never fault and change no architectural state;
    /// the address is formed without creating a reference.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn prefetch_microbiome_commit(&self, bacteria_idx: usize, person: usize) {
        debug_assert!(bacteria_idx < self.bacteria_count && person < self.people);
        #[cfg(target_arch = "x86_64")]
        {
            use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};

            let word = bacteria_idx * self.microbiome_present.words_per_row + person / 64;
            // SAFETY: prefetch is a hint that performs no architectural access,
            // and `wrapping_add` forms the address without an in-bounds claim.
            unsafe {
                _mm_prefetch(
                    self.infection_present
                        .words
                        .as_ptr()
                        .wrapping_add(word)
                        .cast(),
                    _MM_HINT_T0,
                );
                _mm_prefetch(
                    self.microbiome_present
                        .words
                        .as_ptr()
                        .wrapping_add(word)
                        .cast(),
                    _MM_HINT_T0,
                );
                _mm_prefetch(
                    self.microbiome_acquisition_blocked
                        .words
                        .as_ptr()
                        .wrapping_add(word)
                        .cast(),
                    _MM_HINT_T0,
                );
            }
        }

        #[cfg(not(target_arch = "x86_64"))]
        let _ = (bacteria_idx, person);
    }

    #[inline]
    pub fn set_infected(&mut self, bacteria_idx: usize, person: usize, value: bool) {
        self.infection_present.set(bacteria_idx, person, value);
        self.microbiome_acquisition_blocked.set(
            bacteria_idx,
            person,
            value || self.microbiome_present.get(bacteria_idx, person),
        );
    }

    pub fn set_alive(&mut self, person: usize, alive: bool, envelopes: &AcquisitionEnvelopeTable) {
        if self.alive.get(person) == alive {
            return;
        }
        if alive {
            self.alive.set(person, true);
            self.add_person_to_groups(person, envelopes);
        } else {
            self.remove_person_from_groups(person);
            self.alive.set(person, false);
        }
    }

    pub(crate) fn enable_canonical_microbiome_groups(&mut self) {
        assert!(!self.canonical_microbiome_groups);
        self.canonical_microbiome_group_counts = self
            .microbiome_group_members
            .iter()
            .map(|members| {
                members
                    .len()
                    .try_into()
                    .expect("v3 acquisition microbiome group exceeds u32")
            })
            .collect();
        self.canonical_microbiome_groups = true;
        self.microbiome_group_position = Vec::new();
        self.microbiome_group_members = Vec::new();
        self.active_microbiome_group_words = Vec::new();
    }

    #[inline]
    pub(crate) fn canonical_microbiome_groups_enabled(&self) -> bool {
        self.canonical_microbiome_groups
    }

    pub fn update_context_and_disruption(
        &mut self,
        person: usize,
        context: AcquisitionPersonContext,
        disruption: f64,
        envelopes: &AcquisitionEnvelopeTable,
    ) {
        let context_changed = self.context[person] != context;
        let old_tier = envelopes.disruption_tier(self.disruption[person]);
        let new_tier = envelopes.disruption_tier(disruption);
        if !context_changed && old_tier == new_tier {
            self.disruption[person] = disruption;
            return;
        }
        if self.alive.get(person) && context_changed {
            self.remove_person_from_groups(person);
        }
        self.context[person] = context;
        self.disruption[person] = disruption;
        if self.alive.get(person) {
            if context_changed {
                self.add_person_to_groups(person, envelopes);
            } else {
                let group = context.index() * self.disruption_tier_count + new_tier;
                self.move_person_microbiome_group(person, group);
            }
        }
    }

    /// Advances the canonical disruption reservoir with the original daily
    /// recurrence and repairs only people crossing an acquisition-envelope tier.
    pub fn advance_microbiome_disruption(
        &mut self,
        decay_factor: f64,
        input_by_person: &mut [f64],
        envelopes: &AcquisitionEnvelopeTable,
    ) -> u64 {
        assert_eq!(input_by_person.len(), self.people);
        let mut moves = std::mem::take(&mut self.disruption_tier_moves);
        moves.clear();
        self.advance_microbiome_disruption_recurrence(
            decay_factor,
            input_by_person,
            envelopes,
            &mut moves,
        );
        for &person_u32 in &moves {
            let person = person_u32 as usize;
            let context = self.context[person];
            let tier = envelopes.disruption_tier(self.disruption[person]);
            let group = context.index() * self.disruption_tier_count + tier;
            self.move_person_microbiome_group(person, group);
        }
        let moved = moves.len() as u64;
        moves.clear();
        self.disruption_tier_moves = moves;
        moved
    }

    fn advance_microbiome_disruption_recurrence(
        &mut self,
        decay_factor: f64,
        input_by_person: &mut [f64],
        envelopes: &AcquisitionEnvelopeTable,
        moves: &mut Vec<u32>,
    ) {
        #[cfg(all(
            feature = "native-c-kernels",
            target_arch = "x86_64",
            target_os = "linux"
        ))]
        if disruption_recurrence_avx512_available() {
            moves.reserve(self.people);
            let moved = unsafe {
                amr_v3_advance_microbiome_disruption_avx512(
                    self.disruption.as_mut_ptr(),
                    input_by_person.as_mut_ptr(),
                    self.alive.words.as_ptr(),
                    self.people,
                    decay_factor,
                    envelopes.disruption_tier_width(),
                    envelopes.disruption_tier_count(),
                    moves.spare_capacity_mut().as_mut_ptr().cast::<u32>(),
                )
            };
            assert!(moved <= self.people);
            unsafe { moves.set_len(moved) };
            return;
        }
        self.advance_microbiome_disruption_recurrence_scalar(
            decay_factor,
            input_by_person,
            envelopes,
            moves,
        );
    }

    fn advance_microbiome_disruption_recurrence_scalar(
        &mut self,
        decay_factor: f64,
        input_by_person: &mut [f64],
        envelopes: &AcquisitionEnvelopeTable,
        moves: &mut Vec<u32>,
    ) {
        for (person, input) in input_by_person.iter_mut().enumerate() {
            let daily_input = std::mem::take(input);
            if !self.alive.get(person) {
                continue;
            }
            let previous = self.disruption[person];
            let next = previous * decay_factor + daily_input;
            self.disruption[person] = next;
            if envelopes.disruption_tier(previous) != envelopes.disruption_tier(next) {
                moves.push(person as u32);
            }
        }
    }

    pub fn set_hospitalized(
        &mut self,
        person: usize,
        hospitalized: bool,
        envelopes: &AcquisitionEnvelopeTable,
    ) {
        let mut context = self.context[person];
        if context.in_hospital == hospitalized {
            return;
        }
        context.in_hospital = hospitalized;
        self.update_context_and_disruption(person, context, self.disruption[person], envelopes);
    }

    fn add_person_to_groups(&mut self, person: usize, envelopes: &AcquisitionEnvelopeTable) {
        let context_idx = self.context[person].index();
        self.context_position[person] = self.context_members[context_idx]
            .len()
            .try_into()
            .expect("v3 acquisition context group exceeds u32");
        self.context_members[context_idx].push(person as u32);

        let tier = envelopes.disruption_tier(self.disruption[person]);
        let group = context_idx * self.disruption_tier_count + tier;
        self.add_person_to_microbiome_group(person, group);
    }

    fn add_person_to_microbiome_group(&mut self, person: usize, group: usize) {
        if self.canonical_microbiome_groups {
            self.canonical_microbiome_group_counts[group] += 1;
            self.microbiome_group[person] = group as u32;
            return;
        }
        if self.microbiome_group_members[group].is_empty() {
            self.active_microbiome_group_words[group / 64] |= 1u64 << (group % 64);
        }
        self.microbiome_group[person] = group as u32;
        self.microbiome_group_position[person] = self.microbiome_group_members[group]
            .len()
            .try_into()
            .expect("v3 acquisition microbiome group exceeds u32");
        self.microbiome_group_members[group].push(person as u32);
    }

    fn remove_person_from_microbiome_group(&mut self, person: usize) {
        if self.canonical_microbiome_groups {
            let group = self.microbiome_group[person] as usize;
            debug_assert!(self.canonical_microbiome_group_counts[group] != 0);
            self.canonical_microbiome_group_counts[group] -= 1;
            self.microbiome_group[person] = u32::MAX;
            return;
        }
        let group = self.microbiome_group[person] as usize;
        let position = self.microbiome_group_position[person] as usize;
        self.microbiome_group_members[group].swap_remove(position);
        if position < self.microbiome_group_members[group].len() {
            let moved = self.microbiome_group_members[group][position] as usize;
            self.microbiome_group_position[moved] = position as u32;
        }
        self.microbiome_group[person] = u32::MAX;
        self.microbiome_group_position[person] = u32::MAX;
        if self.microbiome_group_members[group].is_empty() {
            self.active_microbiome_group_words[group / 64] &= !(1u64 << (group % 64));
        }
    }

    #[inline]
    fn active_microbiome_groups(&self) -> SetBitIndices<'_> {
        assert!(
            !self.canonical_microbiome_groups,
            "legacy microbiome acquisition traversal cannot use a canonical group snapshot"
        );
        SetBitIndices::new(&self.active_microbiome_group_words)
    }

    fn move_person_microbiome_group(&mut self, person: usize, group: usize) {
        if self.microbiome_group[person] as usize == group {
            return;
        }
        if self.canonical_microbiome_groups {
            let previous = self.microbiome_group[person] as usize;
            debug_assert!(self.canonical_microbiome_group_counts[previous] != 0);
            self.canonical_microbiome_group_counts[previous] -= 1;
            self.canonical_microbiome_group_counts[group] += 1;
            self.microbiome_group[person] = group as u32;
            return;
        }
        self.remove_person_from_microbiome_group(person);
        self.add_person_to_microbiome_group(person, group);
    }

    fn remove_person_from_groups(&mut self, person: usize) {
        let context_idx = self.context[person].index();
        let position = self.context_position[person] as usize;
        self.context_members[context_idx].swap_remove(position);
        if position < self.context_members[context_idx].len() {
            let moved = self.context_members[context_idx][position] as usize;
            self.context_position[moved] = position as u32;
        }
        self.context_position[person] = u32::MAX;

        self.remove_person_from_microbiome_group(person);
    }

    pub fn generate_microbiome_events(
        &self,
        program: &AcquisitionProgram,
        envelopes: &AcquisitionEnvelopeTable,
        timestep: u64,
        seed: u64,
        events: &mut Vec<AcquisitionEvent>,
    ) -> AcquisitionGenerationReport {
        self.generate_scalar_microbiome_events::<true>(
            program,
            envelopes,
            timestep,
            seed,
            events,
            |person| self.disruption[person],
        )
    }

    pub fn generate_microbiome_events_with_disruption<F>(
        &self,
        program: &AcquisitionProgram,
        envelopes: &AcquisitionEnvelopeTable,
        timestep: u64,
        seed: u64,
        events: &mut Vec<AcquisitionEvent>,
        disruption_for_person: F,
    ) -> AcquisitionGenerationReport
    where
        F: Fn(usize) -> f64,
    {
        self.generate_scalar_microbiome_events::<false>(
            program,
            envelopes,
            timestep,
            seed,
            events,
            disruption_for_person,
        )
    }

    fn generate_scalar_microbiome_events<const REUSE_ZERO: bool>(
        &self,
        program: &AcquisitionProgram,
        envelopes: &AcquisitionEnvelopeTable,
        timestep: u64,
        seed: u64,
        events: &mut Vec<AcquisitionEvent>,
        disruption_for_person: impl Fn(usize) -> f64,
    ) -> AcquisitionGenerationReport {
        events.clear();
        let mut report = AcquisitionGenerationReport::default();
        for bacteria_idx in 0..self.bacteria_count {
            for group in self.active_microbiome_groups() {
                let members = &self.microbiome_group_members[group];
                let context_idx = group / self.disruption_tier_count;
                let tier = group % self.disruption_tier_count;
                let (envelope_probability, log_failure) =
                    envelopes.microbiome(bacteria_idx, context_idx, tier);
                if envelope_probability <= 0.0 || members.is_empty() {
                    continue;
                }
                report.groups_visited += 1;
                let stream = acquisition_stream_seed(
                    seed,
                    timestep,
                    self.global_start,
                    bacteria_idx,
                    group,
                    0xA076_1D64_78BD_642F,
                );
                let mut draw = splitmix64(stream);
                let mut position =
                    first_candidate_position(draw, envelope_probability, log_failure);
                // Program, timestep and bacterium are fixed here. Reuse only for
                // the exact group context and vaccination state. Tier zero
                // also includes nonzero disruption, so test the value's bits.
                let group_context = context_from_index(context_idx);
                let mut zero_probability = [None; 2];
                while position < members.len() {
                    report.envelope_candidates += 1;
                    let person = members[position] as usize;
                    if !self
                        .microbiome_acquisition_blocked
                        .get(bacteria_idx, person)
                    {
                        report.eligible_candidates += 1;
                        report.exact_probability_evaluations += 1;
                        let context = self.context[person];
                        let vaccinated = self.vaccinated.get(bacteria_idx, person);
                        let disruption = disruption_for_person(person);
                        let evaluate = || {
                            program.microbiome_probability(
                                bacteria_idx,
                                context,
                                vaccinated,
                                disruption,
                                timestep,
                            )
                        };
                        // Keep arbitrary disruption callbacks on the original path.
                        let probability = if REUSE_ZERO
                            && disruption.to_bits() == 0
                            && context == group_context
                        {
                            let cached = *zero_probability[usize::from(vaccinated)]
                                .get_or_insert_with(evaluate);
                            debug_assert_eq!(cached.to_bits(), evaluate().to_bits());
                            cached
                        } else {
                            evaluate()
                        };
                        debug_assert!(probability <= envelope_probability);
                        let event_stream = person_event_stream(
                            seed,
                            timestep,
                            self.global_person(person),
                            bacteria_idx,
                            0x243F_6A88_85A3_08D3,
                        );
                        if unit_f64(event_stream)
                            < (probability / envelope_probability).clamp(0.0, 1.0)
                        {
                            events.push(AcquisitionEvent {
                                person: person as u32,
                                bacteria: bacteria_idx as u8,
                                metadata: 0,
                                context: context_idx as u8,
                                observation: 0,
                                stream: event_stream,
                            });
                        }
                    }
                    draw = splitmix64(draw);
                    position = position.saturating_add(1).saturating_add(failure_count(
                        draw,
                        envelope_probability,
                        log_failure,
                    ));
                }
            }
        }
        report.events = events.len() as u64;
        report
    }

    pub fn generate_microbiome_events_decomposed(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        events: &mut Vec<AcquisitionEvent>,
    ) -> AcquisitionGenerationReport {
        events.clear();
        let mut report = AcquisitionGenerationReport::default();

        for bacteria_idx in 0..self.bacteria_count {
            for group in self.active_microbiome_groups() {
                let context_idx = group / self.disruption_tier_count;
                let context = context_from_index(context_idx);
                let (probability_low, probability_high) =
                    shared_bounds.probabilities(bacteria_idx, group);
                self.generate_microbiome_decomposed_state(
                    program,
                    timestep,
                    seed,
                    bacteria_idx,
                    group,
                    context,
                    probability_low,
                    probability_high,
                    &self.microbiome_group_members[group],
                    events,
                    &mut report,
                );
            }
        }

        report.events = events.len() as u64;
        report
    }

    #[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
    pub fn generate_microbiome_events_decomposed_cross_group_avx512(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        vector_candidates: bool,
        events: &mut Vec<AcquisitionEvent>,
    ) -> AcquisitionGenerationReport {
        if !cross_group_geometric_avx512_available() {
            return self.generate_microbiome_events_decomposed(
                program,
                shared_bounds,
                timestep,
                seed,
                events,
            );
        }

        if vector_candidates {
            return self.generate_microbiome_events_decomposed_cross_group_avx512_impl::<true>(
                program,
                shared_bounds,
                timestep,
                seed,
                events,
            );
        }
        self.generate_microbiome_events_decomposed_cross_group_avx512_impl::<false>(
            program,
            shared_bounds,
            timestep,
            seed,
            events,
        )
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    pub(crate) fn generate_microbiome_events_decomposed_native_traversal_avx512(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        events: &mut Vec<AcquisitionEvent>,
    ) -> AcquisitionGenerationReport {
        self.generate_microbiome_events_decomposed_native_traversal_avx512_impl(
            program,
            shared_bounds,
            timestep,
            seed,
            scratch,
            None,
            events,
        )
        .0
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    pub(crate) fn generate_microbiome_events_decomposed_native_traversal_avx512_postprocessed(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        baseline: &AcquisitionBaselineClearanceInput<'_>,
        events: &mut Vec<AcquisitionEvent>,
    ) -> (
        AcquisitionGenerationReport,
        AcquisitionBaselineClearanceReport,
    ) {
        self.generate_microbiome_events_decomposed_native_traversal_avx512_impl(
            program,
            shared_bounds,
            timestep,
            seed,
            scratch,
            Some(baseline),
            events,
        )
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    fn generate_microbiome_events_decomposed_native_traversal_avx512_impl(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        baseline: Option<&AcquisitionBaselineClearanceInput<'_>>,
        events: &mut Vec<AcquisitionEvent>,
    ) -> (
        AcquisitionGenerationReport,
        AcquisitionBaselineClearanceReport,
    ) {
        if !cross_group_geometric_avx512_available() {
            let report = self.generate_microbiome_events_decomposed_cross_group_avx512(
                program,
                shared_bounds,
                timestep,
                seed,
                true,
                events,
            );
            return (
                report,
                AcquisitionBaselineClearanceReport::unapplied(self.bacteria_count),
            );
        }

        if let Some(baseline) = baseline {
            assert_eq!(baseline.activity_locators.len(), self.people);
            assert_eq!(baseline.current_drug_masks.len(), self.people);
            assert!(baseline.acquisition_on_drug_words.len() >= self.people.div_ceil(64));
            assert_eq!(baseline.probabilities.len(), self.bacteria_count);
        }

        scratch.groups.clear();
        scratch
            .groups
            .reserve(self.active_microbiome_groups().count());
        for group in self.active_microbiome_groups() {
            let members = &self.microbiome_group_members[group];
            debug_assert!(!members.is_empty());
            assert!(group <= NATIVE_ACQUISITION_GROUP_MASK as usize);
            scratch.groups.push(NativeAcquisitionGroup {
                members: members.as_ptr() as usize,
                length: members.len(),
                group: group as u32,
                reserved: 0,
            });
        }

        let scratch_len = self
            .people
            .checked_mul(2)
            .expect("native acquisition candidate scratch length overflow");
        scratch.candidates.resize(scratch_len, 0);
        let (candidate_streams, candidate_payloads) = scratch.candidates.split_at_mut(self.people);
        events.clear();
        let mut report = AcquisitionGenerationReport::default();
        let mut baseline_report = baseline.map_or_else(
            || AcquisitionBaselineClearanceReport::unapplied(self.bacteria_count),
            |baseline| {
                AcquisitionBaselineClearanceReport::new(
                    self.bacteria_count,
                    baseline.checksum_initial,
                    baseline.diagnostic_checksum,
                )
            },
        );

        for bacteria_idx in 0..self.bacteria_count {
            let group_stream_base = seed
                ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ (self.global_start as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                ^ (bacteria_idx as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ 0x6A09_E667_F3BC_C909;
            let person_stream_base = seed
                ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ (bacteria_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ 0x510E_527F_ADE6_82D1;
            let bounds_start = shared_bounds.group_index(bacteria_idx, 0);
            let group_bounds = unsafe {
                shared_bounds
                    .group_bounds
                    .as_ptr()
                    .add(bounds_start)
                    .cast::<f64>()
            };
            let presence_words = unsafe {
                self.microbiome_acquisition_blocked
                    .words
                    .as_ptr()
                    .add(bacteria_idx * self.microbiome_acquisition_blocked.words_per_row)
            };
            let vaccinated_words = unsafe {
                self.vaccinated
                    .words
                    .as_ptr()
                    .add(bacteria_idx * self.vaccinated.words_per_row)
            };
            let mut native_stats = [0u64; NATIVE_ACQUISITION_STAT_COUNT];
            let mut baseline_stats = [0u64; NATIVE_BASELINE_CLEARANCE_STAT_COUNT];
            let mut base_microbiome_log_odds_by_context = [0.0; ACQUISITION_CONTEXT_COUNT];
            let mut native_postprocess_config = None;
            if let Some(baseline) = baseline {
                for (context_idx, value) in
                    base_microbiome_log_odds_by_context.iter_mut().enumerate()
                {
                    *value = program.base_log_odds(bacteria_idx, context_idx)
                        + program.microbiome_vs_infection_log_odds_by_bacteria[bacteria_idx];
                }
                let year = simulation_year(timestep);
                native_postprocess_config = Some(NativeAcquisitionPostprocessConfig {
                    base_microbiome_log_odds_by_context: base_microbiome_log_odds_by_context
                        .as_ptr(),
                    disruption: self.disruption.as_ptr(),
                    activity_locators: baseline.activity_locators.as_ptr(),
                    current_drug_masks: baseline.current_drug_masks.as_ptr(),
                    acquisition_on_drug_words: baseline.acquisition_on_drug_words.as_ptr(),
                    profile_lengths: std::ptr::null(),
                    profile_masks: std::ptr::null(),
                    activity_exposures: std::ptr::null(),
                    pair_potency_row: std::ptr::null(),
                    resistance_selectors: std::ptr::null(),
                    resistance_offsets: std::ptr::null(),
                    resistance_values: std::ptr::null(),
                    output_masks: std::ptr::null_mut(),
                    checksum: &mut baseline_report.checksum,
                    checksum_operation_count: &mut baseline_report.checksum_operation_count,
                    stats: baseline_stats.as_mut_ptr(),
                    seed,
                    timestep,
                    disruption_tier_count: self.disruption_tier_count,
                    hospital_context_start: ACQUISITION_REGION_COUNT * ACQUISITION_AGE_BUCKET_COUNT,
                    bacteria: bacteria_idx as u64,
                    profile_row_capacity: 0,
                    profile_bacteria_count: 0,
                    profile_region_count: 0,
                    profile_age_bucket_count: 0,
                    activity_exposure_count: 0,
                    drug_count: 0,
                    resistance_value_count: 0,
                    sanitation_community: sanitation_log_odds(year, false),
                    sanitation_hospital: sanitation_log_odds(year, true),
                    vaccinated_log_odds: program.vaccinated_log_odds_by_bacteria[bacteria_idx],
                    hospital_log_odds: program.hospital_log_odds_by_bacteria[bacteria_idx],
                    special_multiplier: program.special_multiplier(bacteria_idx, year),
                    clearance_probability: baseline.probabilities[bacteria_idx],
                    inheritance_probability_community: 0.0,
                    inheritance_probability_hospital: 0.0,
                    clearance_base_log_odds: 0.0,
                    clearance_duration_effect: 0.0,
                    antibiotic_log_odds_per_unit_activity: 0.0,
                    max_resistance_level: 0.0,
                    known_mechanism_mask: program.known_mechanism_mask(),
                    host_eligible_mask: program.host_eligible_mechanism_mask(bacteria_idx),
                    prepared_person_state: 0,
                    full_evaluation: 0,
                    diagnostic_checksum: u64::from(baseline.diagnostic_checksum),
                    retain_baseline_cleared_for_observation: u64::from(
                        baseline.retain_baseline_cleared_for_observation,
                    ),
                });
            }
            let candidate_count = unsafe {
                amr_v3_generate_acquisition_candidates_avx512(
                    scratch.groups.as_ptr(),
                    scratch.groups.len(),
                    group_bounds,
                    presence_words,
                    vaccinated_words,
                    self.global_start as u64,
                    group_stream_base,
                    person_stream_base,
                    candidate_streams.as_mut_ptr(),
                    candidate_payloads.as_mut_ptr(),
                    self.people,
                    native_stats.as_mut_ptr(),
                )
            };
            assert_ne!(
                candidate_count,
                usize::MAX,
                "native acquisition traversal rejected its input"
            );
            debug_assert_eq!(candidate_count as u64, native_stats[3] + native_stats[4]);

            report.groups_visited += native_stats[0];
            report.envelope_candidates += native_stats[1];
            report.eligible_candidates += native_stats[2];
            report.base_candidates += native_stats[3];
            report.correction_candidates += native_stats[4];
            report.exact_probability_evaluations += native_stats[4];
            let output_count = if let Some(native_postprocess_config) =
                native_postprocess_config.as_mut()
            {
                let output_count = unsafe {
                    amr_v3_postprocess_acquisition_candidates_avx512(
                        candidate_streams.as_mut_ptr(),
                        candidate_payloads.as_mut_ptr(),
                        candidate_count,
                        group_bounds,
                        self.global_start as u64,
                        native_postprocess_config,
                    )
                };
                assert_ne!(
                    output_count,
                    usize::MAX,
                    "native acquisition postprocessor rejected its input"
                );
                report.events += baseline_stats[0];
                baseline_report.treated_events += baseline_stats[1];
                baseline_report.clearances += baseline_stats[2];
                baseline_report.treated_clearances += baseline_stats[3];
                baseline_report.clearances_by_bacteria[bacteria_idx] = baseline_stats[2];
                baseline_report.current_drug_clearances_by_bacteria[bacteria_idx] =
                    baseline_stats[4];
                baseline_report.acquisitions_by_bacteria[bacteria_idx] = baseline_stats[0];
                baseline_report.on_drug_acquisitions_by_bacteria[bacteria_idx] = baseline_stats[5];
                output_count
            } else {
                let mut accepted_count = 0usize;
                for index in 0..candidate_count {
                    let stream = candidate_streams[index];
                    let payload = candidate_payloads[index];
                    let person = payload as u32;
                    let metadata = (payload >> 32) as u32;
                    let accepted = if metadata & NATIVE_ACQUISITION_CORRECTION_BIT == 0 {
                        true
                    } else {
                        let group = (metadata & NATIVE_ACQUISITION_GROUP_MASK) as usize;
                        let vaccinated = metadata & NATIVE_ACQUISITION_VACCINATED_BIT != 0;
                        let context_idx = group / self.disruption_tier_count;
                        let (probability_low, probability_high) =
                            shared_bounds.probabilities(bacteria_idx, group);
                        let state_idx = usize::from(vaccinated);
                        let envelope_probability = probability_high[0].max(probability_high[1]);
                        let threshold = unit_f64(stream) * envelope_probability;
                        let probability = program.microbiome_probability(
                            bacteria_idx,
                            context_from_index(context_idx),
                            vaccinated,
                            self.disruption[person as usize],
                            timestep,
                        );
                        debug_assert!(probability >= probability_low[state_idx]);
                        debug_assert!(probability <= probability_high[state_idx]);
                        threshold < probability
                    };
                    if accepted {
                        candidate_streams[accepted_count] = stream;
                        candidate_payloads[accepted_count] = u64::from(person);
                        accepted_count += 1;
                    }
                }
                report.events += accepted_count as u64;
                accepted_count
            };

            events.reserve(output_count);
            for index in 0..output_count {
                let payload = candidate_payloads[index];
                events.push(AcquisitionEvent {
                    person: payload as u32,
                    bacteria: bacteria_idx as u8,
                    metadata: (payload >> 32) as u8,
                    context: self.context[payload as u32 as usize].index() as u8,
                    observation: ((payload >> 48) & 1) as u8,
                    stream: candidate_streams[index],
                });
            }
        }

        (report, baseline_report)
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    pub(crate) fn generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        canonical_group_snapshot: bool,
        baseline: &AcquisitionBaselineClearanceInput<'_>,
        events: &mut Vec<AcquisitionEvent>,
    ) -> (
        AcquisitionGenerationReport,
        AcquisitionBaselineClearanceReport,
    ) {
        self.generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed_impl(
            program,
            shared_bounds,
            timestep,
            seed,
            scratch,
            canonical_group_snapshot,
            baseline,
            None,
            events,
            None,
        )
    }

    #[cfg(not(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    )))]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn generate_microbiome_events_decomposed_native_quad_traversal_avx512_fully_evaluated(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        canonical_group_snapshot: bool,
        baseline: &AcquisitionBaselineClearanceInput<'_>,
        _full_evaluation: &AcquisitionFullEvaluationInput<'_>,
        events: &mut Vec<AcquisitionEvent>,
        resolved_masks: &mut Vec<u64>,
    ) -> (
        AcquisitionGenerationReport,
        AcquisitionBaselineClearanceReport,
    ) {
        resolved_masks.clear();
        self.generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed(
            program,
            shared_bounds,
            timestep,
            seed,
            scratch,
            canonical_group_snapshot,
            baseline,
            events,
        )
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn generate_microbiome_events_decomposed_native_quad_traversal_avx512_fully_evaluated(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        canonical_group_snapshot: bool,
        baseline: &AcquisitionBaselineClearanceInput<'_>,
        full_evaluation: &AcquisitionFullEvaluationInput<'_>,
        events: &mut Vec<AcquisitionEvent>,
        resolved_masks: &mut Vec<u64>,
    ) -> (
        AcquisitionGenerationReport,
        AcquisitionBaselineClearanceReport,
    ) {
        self.generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed_impl(
            program,
            shared_bounds,
            timestep,
            seed,
            scratch,
            canonical_group_snapshot,
            baseline,
            Some(full_evaluation),
            events,
            Some(resolved_masks),
        )
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[allow(clippy::too_many_arguments)]
    fn generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed_impl(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        canonical_group_snapshot: bool,
        baseline: &AcquisitionBaselineClearanceInput<'_>,
        full_evaluation: Option<&AcquisitionFullEvaluationInput<'_>>,
        events: &mut Vec<AcquisitionEvent>,
        mut resolved_masks: Option<&mut Vec<u64>>,
    ) -> (
        AcquisitionGenerationReport,
        AcquisitionBaselineClearanceReport,
    ) {
        // Check the acquisition day before hardware fallback, scratch mutation,
        // event clearing, native candidate generation or report mutation.
        let acquired_day = acquisition_day_from_timestep(timestep);
        if !cross_group_geometric_avx512_available() {
            if let Some(resolved_masks) = resolved_masks.as_mut() {
                resolved_masks.clear();
            }
            return self
                .generate_microbiome_events_decomposed_native_traversal_avx512_postprocessed(
                    program,
                    shared_bounds,
                    timestep,
                    seed,
                    scratch,
                    baseline,
                    events,
                );
        }
        assert_eq!(baseline.activity_locators.len(), self.people);
        assert_eq!(baseline.current_drug_masks.len(), self.people);
        assert!(baseline.acquisition_on_drug_words.len() >= self.people.div_ceil(64));
        assert_eq!(baseline.probabilities.len(), self.bacteria_count);

        let prepared_person_state = self.prepare_native_acquisition_groups(
            scratch,
            canonical_group_snapshot,
            (prepared_acquisition_context_enabled()
                && prepared_acquisition_treatment_bit_enabled())
            .then_some(baseline.activity_locators),
        );

        let scratch_len = self
            .people
            .checked_mul(8)
            .expect("banked native acquisition candidate scratch length overflow");
        scratch.candidates.resize(scratch_len, 0);
        let candidate_base = scratch.candidates.as_mut_ptr();
        let resolved_mask_base = if full_evaluation.is_some() {
            let resolved_mask_len = self
                .people
                .checked_mul(4)
                .expect("banked native acquisition mask scratch length overflow");
            scratch.resolved_masks.resize(resolved_mask_len, 0);
            scratch.resolved_masks.as_mut_ptr()
        } else {
            std::ptr::null_mut()
        };
        events.clear();
        if let Some(resolved_masks) = resolved_masks.as_mut() {
            resolved_masks.clear();
        }
        let mut report = AcquisitionGenerationReport::default();
        let mut baseline_report = AcquisitionBaselineClearanceReport::new(
            self.bacteria_count,
            baseline.checksum_initial,
            baseline.diagnostic_checksum,
        );
        let geometric_mode = native_acquisition_geometric_mode();

        let mut first_bacteria = 0usize;
        while first_bacteria < self.bacteria_count {
            let bank_count = (self.bacteria_count - first_bacteria).min(4);
            let empty_config = NativeAcquisitionTraversalBankConfig {
                group_bounds: std::ptr::null(),
                microbiome_present_words: std::ptr::null(),
                vaccinated_words: std::ptr::null(),
                group_stream_base: 0,
                person_stream_base: 0,
                output_streams: std::ptr::null_mut(),
                output_payloads: std::ptr::null_mut(),
                stats: std::ptr::null_mut(),
                group_geometric_scales: std::ptr::null(),
                geometric_multiply: 0,
                masked_lane_control: 0,
            };
            let mut configs = [empty_config; 4];
            let mut stats = [[0u64; NATIVE_ACQUISITION_STAT_COUNT]; 4];
            for bank in 0..bank_count {
                let bacteria_idx = first_bacteria + bank;
                let output_offset = bank * 2 * self.people;
                configs[bank] = NativeAcquisitionTraversalBankConfig {
                    group_bounds: unsafe {
                        shared_bounds
                            .group_bounds
                            .as_ptr()
                            .add(shared_bounds.group_index(bacteria_idx, 0))
                            .cast::<f64>()
                    },
                    microbiome_present_words: unsafe {
                        self.microbiome_acquisition_blocked
                            .words
                            .as_ptr()
                            .add(bacteria_idx * self.microbiome_acquisition_blocked.words_per_row)
                    },
                    vaccinated_words: unsafe {
                        self.vaccinated
                            .words
                            .as_ptr()
                            .add(bacteria_idx * self.vaccinated.words_per_row)
                    },
                    group_stream_base: acquisition_group_stream_base(
                        seed,
                        timestep,
                        self.global_start,
                        bacteria_idx,
                    ),
                    person_stream_base: acquisition_person_stream_base(
                        seed,
                        timestep,
                        bacteria_idx,
                    ),
                    output_streams: unsafe { candidate_base.add(output_offset) },
                    output_payloads: unsafe { candidate_base.add(output_offset + self.people) },
                    stats: stats[bank].as_mut_ptr(),
                    group_geometric_scales: match geometric_mode {
                        NativeAcquisitionGeometricMode::Legacy => std::ptr::null(),
                        NativeAcquisitionGeometricMode::CompiledLog => unsafe {
                            shared_bounds
                                .group_log_failures
                                .as_ptr()
                                .add(shared_bounds.group_index(bacteria_idx, 0))
                        },
                        NativeAcquisitionGeometricMode::CompiledReciprocal => unsafe {
                            shared_bounds
                                .group_inverse_log_failures
                                .as_ptr()
                                .add(shared_bounds.group_index(bacteria_idx, 0))
                        },
                    },
                    geometric_multiply: u64::from(matches!(
                        geometric_mode,
                        NativeAcquisitionGeometricMode::CompiledReciprocal
                    )),
                    masked_lane_control: u64::from(native_acquisition_masked_lane_control_enabled()),
                };
            }

            let mut output_counts = [0usize; 4];
            let generated = unsafe {
                amr_v3_generate_acquisition_candidate_banks4_avx512(
                    scratch.groups.as_ptr(),
                    scratch.groups.len(),
                    configs.as_ptr(),
                    bank_count,
                    self.global_start as u64,
                    self.people,
                    output_counts.as_mut_ptr(),
                )
            };
            assert_eq!(
                generated, 1,
                "banked native acquisition traversal rejected its input"
            );

            for bank in 0..bank_count {
                let bacteria_idx = first_bacteria + bank;
                let output_offset = bank * 2 * self.people;
                let candidate_streams = unsafe {
                    std::slice::from_raw_parts_mut(candidate_base.add(output_offset), self.people)
                };
                let candidate_payloads = unsafe {
                    std::slice::from_raw_parts_mut(
                        candidate_base.add(output_offset + self.people),
                        self.people,
                    )
                };
                self.finish_native_acquisition_bank(
                    program,
                    timestep,
                    acquired_day,
                    seed,
                    bacteria_idx,
                    configs[bank].group_bounds,
                    candidate_streams,
                    candidate_payloads,
                    output_counts[bank],
                    stats[bank],
                    prepared_person_state,
                    baseline,
                    full_evaluation,
                    if full_evaluation.is_some() {
                        unsafe { resolved_mask_base.add(bank * self.people) }
                    } else {
                        std::ptr::null_mut()
                    },
                    &mut report,
                    &mut baseline_report,
                    events,
                    resolved_masks.as_mut().map(|masks| &mut **masks),
                );
            }
            first_bacteria += bank_count;
        }
        (report, baseline_report)
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    fn prepare_native_acquisition_groups(
        &self,
        scratch: &mut AcquisitionNativeTraversalScratch,
        canonical_group_snapshot: bool,
        activity_locators: Option<&[u32]>,
    ) -> bool {
        scratch.groups.clear();
        if !canonical_group_snapshot {
            scratch
                .groups
                .reserve(self.active_microbiome_groups().count());
            for group in self.active_microbiome_groups() {
                let members = &self.microbiome_group_members[group];
                debug_assert!(!members.is_empty());
                assert!(group <= NATIVE_ACQUISITION_GROUP_MASK as usize);
                scratch.groups.push(NativeAcquisitionGroup {
                    members: members.as_ptr() as usize,
                    length: members.len(),
                    group: group as u32,
                    reserved: 0,
                });
            }
            return false;
        }
        if let Some(activity_locators) = activity_locators {
            assert_eq!(activity_locators.len(), self.people);
        }

        let group_count = ACQUISITION_CONTEXT_COUNT * self.disruption_tier_count;
        scratch.canonical_group_cursors.resize(group_count, 0);
        debug_assert_eq!(self.canonical_microbiome_group_counts.len(), group_count);

        scratch.canonical_group_offsets.resize(group_count + 1, 0);
        scratch.canonical_group_offsets[0] = 0;
        let mut next_offset = 0u32;
        for group in 0..group_count {
            let count = self.canonical_microbiome_group_counts[group];
            scratch.canonical_group_cursors[group] = next_offset;
            next_offset = next_offset
                .checked_add(count)
                .expect("v3 acquisition canonical member count exceeds u32");
            scratch.canonical_group_offsets[group + 1] = next_offset;
        }

        scratch.canonical_members.resize(next_offset as usize, 0);
        // Stable person order makes the snapshot independent of prior mutation history.
        macro_rules! append_canonical_member {
            ($person:expr, $group:expr) => {{
                let group = $group as usize;
                let output = scratch.canonical_group_cursors[group] as usize;
                let person = u32::try_from($person).expect("v3 acquisition person exceeds u32");
                assert_eq!(person & !NATIVE_ACQUISITION_MEMBER_PERSON_MASK, 0);
                let treated =
                    activity_locators.is_some_and(|locators| locators[person as usize] != 0);
                scratch.canonical_members[output] = person
                    | if treated {
                        NATIVE_ACQUISITION_MEMBER_TREATED_BIT
                    } else {
                        0
                    };
                scratch.canonical_group_cursors[group] += 1;
            }};
        }
        // Sparse lifetime-slot populations favor bit enumeration; dense populations favor the
        // contiguous sentinel scan. Keep both measured regimes away from the crossover.
        if (next_offset as usize).saturating_mul(4) < self.people.saturating_mul(3) {
            for person in SetBitIndices::new(&self.alive.words) {
                let group = self.microbiome_group[person];
                debug_assert_ne!(group, u32::MAX);
                append_canonical_member!(person, group);
            }
        } else {
            for (person, &group) in self.microbiome_group.iter().enumerate() {
                if group == u32::MAX {
                    continue;
                }
                append_canonical_member!(person, group);
            }
        }

        scratch.groups.reserve(group_count);
        let member_base = scratch.canonical_members.as_ptr();
        for group in 0..group_count {
            debug_assert_eq!(
                scratch.canonical_group_cursors[group],
                scratch.canonical_group_offsets[group + 1]
            );
            let start = scratch.canonical_group_offsets[group] as usize;
            let length = (scratch.canonical_group_offsets[group + 1]
                - scratch.canonical_group_offsets[group]) as usize;
            if length == 0 {
                continue;
            }
            assert!(group <= NATIVE_ACQUISITION_GROUP_MASK as usize);
            scratch.groups.push(NativeAcquisitionGroup {
                members: unsafe { member_base.add(start) } as usize,
                length,
                group: group as u32,
                reserved: 0,
            });
        }
        activity_locators.is_some()
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[allow(clippy::too_many_arguments)]
    fn finish_native_acquisition_bank(
        &self,
        program: &AcquisitionProgram,
        timestep: u64,
        acquired_day: u32,
        seed: u64,
        bacteria_idx: usize,
        group_bounds: *const f64,
        candidate_streams: &mut [u64],
        candidate_payloads: &mut [u64],
        candidate_count: usize,
        native_stats: [u64; NATIVE_ACQUISITION_STAT_COUNT],
        prepared_person_state: bool,
        baseline: &AcquisitionBaselineClearanceInput<'_>,
        full_evaluation: Option<&AcquisitionFullEvaluationInput<'_>>,
        resolved_mask_output: *mut u64,
        report: &mut AcquisitionGenerationReport,
        baseline_report: &mut AcquisitionBaselineClearanceReport,
        events: &mut Vec<AcquisitionEvent>,
        mut resolved_masks: Option<&mut Vec<u64>>,
    ) {
        // Recheck the representation before mutating reports or events. The
        // outer entry point performs the primary checked conversion.
        assert!(
            acquired_day != MISSING_MICROBIOME_ACQUISITION_DAY,
            "v3 acquisition-day representation guard: finisher received the missing sentinel"
        );
        #[cfg(all(
            feature = "v3-compact-pair-state",
            not(feature = "v3-versioned-pair-events")
        ))]
        assert!(
            acquired_day < u16::MAX as u32,
            "v3 acquisition-day representation guard: compact finisher day {acquired_day} \
             exceeds direct range"
        );
        debug_assert_eq!(candidate_count as u64, native_stats[3] + native_stats[4]);
        report.groups_visited += native_stats[0];
        report.envelope_candidates += native_stats[1];
        report.eligible_candidates += native_stats[2];
        report.base_candidates += native_stats[3];
        report.correction_candidates += native_stats[4];
        report.exact_probability_evaluations += native_stats[4];

        let mut base_microbiome_log_odds_by_context = [0.0; ACQUISITION_CONTEXT_COUNT];
        for (context_idx, value) in base_microbiome_log_odds_by_context.iter_mut().enumerate() {
            *value = program.base_log_odds(bacteria_idx, context_idx)
                + program.microbiome_vs_infection_log_odds_by_bacteria[bacteria_idx];
        }
        let year = simulation_year(timestep);
        // This route receives the current timestep. The carried duration is
        // always zero, including on day zero, which is a valid date.
        let clearance_duration_effect = full_evaluation.map_or(0.0, |full| {
            let days_carried = (timestep as i64 - acquired_day as i64) as f64;
            (days_carried * full.carriage_duration_log_odds_coefficient)
                .max(full.carriage_duration_max_log_odds_effect)
        });
        if let Some(full) = full_evaluation {
            assert_eq!(full.profile_bacteria_count, self.bacteria_count);
            assert_eq!(full.profile_region_count, ACQUISITION_REGION_COUNT);
            assert!(full.profile_row_capacity > 0);
            assert_eq!(
                full.pair_potency.len(),
                self.bacteria_count * full.drug_count
            );
            assert_eq!(
                full.resistance_selectors.len(),
                self.bacteria_count * full.drug_count
            );
            assert_eq!(
                full.resistance_offsets.len(),
                self.bacteria_count * full.drug_count
            );
            assert_eq!(full.clearance_base_log_odds.len(), self.bacteria_count);
            assert!(!resolved_mask_output.is_null());
        }
        assert!(
            !baseline.retain_baseline_cleared_for_observation || full_evaluation.is_none(),
            "native acquisition baseline-clearance observation is incompatible with full evaluation"
        );
        let mut baseline_stats = [0u64; NATIVE_BASELINE_CLEARANCE_STAT_COUNT];
        let null_u64 = std::ptr::null();
        let null_u32 = std::ptr::null();
        let null_f64 = std::ptr::null();
        let null_u8 = std::ptr::null();
        let mut config = NativeAcquisitionPostprocessConfig {
            base_microbiome_log_odds_by_context: base_microbiome_log_odds_by_context.as_ptr(),
            disruption: self.disruption.as_ptr(),
            activity_locators: baseline.activity_locators.as_ptr(),
            current_drug_masks: baseline.current_drug_masks.as_ptr(),
            acquisition_on_drug_words: baseline.acquisition_on_drug_words.as_ptr(),
            profile_lengths: full_evaluation.map_or(std::ptr::null(), |full| full.profile_lengths),
            profile_masks: full_evaluation.map_or(null_u64, |full| full.profile_masks),
            activity_exposures: full_evaluation.map_or(null_u8, |full| full.activity_exposures),
            pair_potency_row: full_evaluation.map_or(null_f64, |full| unsafe {
                full.pair_potency
                    .as_ptr()
                    .add(bacteria_idx * full.drug_count)
            }),
            resistance_selectors: full_evaluation.map_or(null_u64, |full| unsafe {
                full.resistance_selectors
                    .as_ptr()
                    .add(bacteria_idx * full.drug_count)
            }),
            resistance_offsets: full_evaluation.map_or(null_u32, |full| unsafe {
                full.resistance_offsets
                    .as_ptr()
                    .add(bacteria_idx * full.drug_count)
            }),
            resistance_values: full_evaluation
                .map_or(null_f64, |full| full.resistance_values.as_ptr()),
            output_masks: full_evaluation.map_or(std::ptr::null_mut(), |_| resolved_mask_output),
            checksum: &mut baseline_report.checksum,
            checksum_operation_count: &mut baseline_report.checksum_operation_count,
            stats: baseline_stats.as_mut_ptr(),
            seed,
            timestep,
            disruption_tier_count: self.disruption_tier_count,
            hospital_context_start: ACQUISITION_REGION_COUNT * ACQUISITION_AGE_BUCKET_COUNT,
            bacteria: bacteria_idx as u64,
            profile_row_capacity: full_evaluation.map_or(0, |full| full.profile_row_capacity),
            profile_bacteria_count: full_evaluation.map_or(0, |full| full.profile_bacteria_count),
            profile_region_count: full_evaluation.map_or(0, |full| full.profile_region_count),
            profile_age_bucket_count: ACQUISITION_AGE_BUCKET_COUNT,
            activity_exposure_count: full_evaluation.map_or(0, |full| full.activity_exposure_count),
            drug_count: full_evaluation.map_or(0, |full| full.drug_count),
            resistance_value_count: full_evaluation.map_or(0, |full| full.resistance_values.len()),
            sanitation_community: sanitation_log_odds(year, false),
            sanitation_hospital: sanitation_log_odds(year, true),
            vaccinated_log_odds: program.vaccinated_log_odds_by_bacteria[bacteria_idx],
            hospital_log_odds: program.hospital_log_odds_by_bacteria[bacteria_idx],
            special_multiplier: program.special_multiplier(bacteria_idx, year),
            clearance_probability: baseline.probabilities[bacteria_idx],
            inheritance_probability_community: program.microbiome_profile_inheritance_probability(
                bacteria_idx,
                false,
                1.0,
            ),
            inheritance_probability_hospital: program.microbiome_profile_inheritance_probability(
                bacteria_idx,
                true,
                1.0,
            ),
            clearance_base_log_odds: full_evaluation
                .map_or(0.0, |full| full.clearance_base_log_odds[bacteria_idx]),
            clearance_duration_effect,
            antibiotic_log_odds_per_unit_activity: full_evaluation
                .map_or(0.0, |full| full.antibiotic_log_odds_per_unit_activity),
            max_resistance_level: full_evaluation.map_or(0.0, |full| full.max_resistance_level),
            known_mechanism_mask: program.known_mechanism_mask(),
            host_eligible_mask: program.host_eligible_mechanism_mask(bacteria_idx),
            prepared_person_state: u64::from(prepared_person_state),
            full_evaluation: u64::from(full_evaluation.is_some()),
            diagnostic_checksum: u64::from(baseline.diagnostic_checksum),
            retain_baseline_cleared_for_observation: u64::from(
                baseline.retain_baseline_cleared_for_observation,
            ),
        };
        let output_count = unsafe {
            amr_v3_postprocess_acquisition_candidates_avx512(
                candidate_streams.as_mut_ptr(),
                candidate_payloads.as_mut_ptr(),
                candidate_count,
                group_bounds,
                self.global_start as u64,
                &mut config,
            )
        };
        assert_ne!(
            output_count,
            usize::MAX,
            "native acquisition postprocessor rejected a traversal bank"
        );
        report.events += baseline_stats[0];
        baseline_report.treated_events += baseline_stats[1];
        baseline_report.clearances += baseline_stats[2];
        baseline_report.treated_clearances += baseline_stats[3];
        baseline_report.treatment_clearances += baseline_stats[6];
        baseline_report.fully_evaluated |= full_evaluation.is_some();
        baseline_report.clearances_by_bacteria[bacteria_idx] = baseline_stats[2];
        baseline_report.current_drug_clearances_by_bacteria[bacteria_idx] = baseline_stats[4];
        baseline_report.acquisitions_by_bacteria[bacteria_idx] = baseline_stats[0];
        baseline_report.on_drug_acquisitions_by_bacteria[bacteria_idx] = baseline_stats[5];

        events.reserve(output_count);
        if let Some(resolved_masks) = resolved_masks.as_mut() {
            resolved_masks.reserve(output_count);
        }
        for index in 0..output_count {
            let payload = candidate_payloads[index];
            events.push(AcquisitionEvent {
                person: payload as u32,
                bacteria: bacteria_idx as u8,
                metadata: (payload >> 32) as u8,
                context: (payload >> 40) as u8,
                observation: ((payload >> 48) & 1) as u8,
                stream: candidate_streams[index],
            });
            if let Some(resolved_masks) = resolved_masks.as_mut() {
                resolved_masks.push(unsafe { *resolved_mask_output.add(index) });
            }
        }
    }

    #[cfg(not(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    )))]
    pub(crate) fn generate_microbiome_events_decomposed_native_traversal_avx512(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        _scratch: &mut AcquisitionNativeTraversalScratch,
        events: &mut Vec<AcquisitionEvent>,
    ) -> AcquisitionGenerationReport {
        self.generate_microbiome_events_decomposed_cross_group_avx512(
            program,
            shared_bounds,
            timestep,
            seed,
            true,
            events,
        )
    }

    #[cfg(not(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    )))]
    pub(crate) fn generate_microbiome_events_decomposed_native_traversal_avx512_postprocessed(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        _baseline: &AcquisitionBaselineClearanceInput<'_>,
        events: &mut Vec<AcquisitionEvent>,
    ) -> (
        AcquisitionGenerationReport,
        AcquisitionBaselineClearanceReport,
    ) {
        (
            self.generate_microbiome_events_decomposed_native_traversal_avx512(
                program,
                shared_bounds,
                timestep,
                seed,
                scratch,
                events,
            ),
            AcquisitionBaselineClearanceReport::unapplied(self.bacteria_count),
        )
    }

    #[cfg(not(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    )))]
    pub(crate) fn generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        scratch: &mut AcquisitionNativeTraversalScratch,
        _canonical_group_snapshot: bool,
        baseline: &AcquisitionBaselineClearanceInput<'_>,
        events: &mut Vec<AcquisitionEvent>,
    ) -> (
        AcquisitionGenerationReport,
        AcquisitionBaselineClearanceReport,
    ) {
        self.generate_microbiome_events_decomposed_native_traversal_avx512_postprocessed(
            program,
            shared_bounds,
            timestep,
            seed,
            scratch,
            baseline,
            events,
        )
    }

    #[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
    fn generate_microbiome_events_decomposed_cross_group_avx512_impl<
        const VECTOR_CANDIDATES: bool,
    >(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        events: &mut Vec<AcquisitionEvent>,
    ) -> AcquisitionGenerationReport {
        const LANES: usize = 8;
        events.clear();
        let mut report = AcquisitionGenerationReport::default();

        for bacteria_idx in 0..self.bacteria_count {
            let mut next_active_group = self.active_microbiome_groups();
            let mut active = [false; LANES];
            let mut groups = [0usize; LANES];
            let mut contexts = [AcquisitionPersonContext::new(0, 0, false); LANES];
            let mut context_indices = [0u8; LANES];
            let mut probability_low = [[0.0; 2]; LANES];
            let mut probability_high = [[0.0; 2]; LANES];
            let mut envelope_probabilities = [0.0f64; LANES];
            let mut draws = [0u64; LANES];
            let mut log_failures = [-1.0f64; LANES];
            let mut positions = [0usize; LANES];
            let mut eligible_batch = EligibleAcquisitionBatch::new();
            let person_stream_base = seed
                ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ (bacteria_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ 0x510E_527F_ADE6_82D1;

            loop {
                let mut any_active = false;
                for lane in 0..LANES {
                    if active[lane] {
                        let members = &self.microbiome_group_members[groups[lane]];
                        if positions[lane] < members.len() {
                            report.envelope_candidates += 1;
                            let person = members[positions[lane]] as usize;
                            if !self
                                .microbiome_acquisition_blocked
                                .get(bacteria_idx, person)
                            {
                                report.eligible_candidates += 1;
                                let vaccinated = self.vaccinated.get(bacteria_idx, person);
                                let state_idx = usize::from(vaccinated);
                                if VECTOR_CANDIDATES {
                                    eligible_batch.push(
                                        person as u32,
                                        context_indices[lane],
                                        vaccinated,
                                        envelope_probabilities[lane],
                                        probability_low[lane][state_idx],
                                        probability_high[lane][state_idx],
                                    );
                                    if eligible_batch.is_full() {
                                        self.flush_eligible_acquisition_batch(
                                            program,
                                            bacteria_idx,
                                            timestep,
                                            person_stream_base,
                                            &mut eligible_batch,
                                            events,
                                            &mut report,
                                        );
                                    }
                                } else {
                                    let event_stream = person_event_stream(
                                        seed,
                                        timestep,
                                        self.global_person(person),
                                        bacteria_idx,
                                        0x510E_527F_ADE6_82D1,
                                    );
                                    let threshold =
                                        unit_f64(event_stream) * envelope_probabilities[lane];
                                    let accepted = if threshold >= probability_high[lane][state_idx]
                                    {
                                        false
                                    } else if threshold < probability_low[lane][state_idx] {
                                        report.base_candidates += 1;
                                        true
                                    } else {
                                        report.correction_candidates += 1;
                                        report.exact_probability_evaluations += 1;
                                        let probability = program.microbiome_probability(
                                            bacteria_idx,
                                            contexts[lane],
                                            vaccinated,
                                            self.disruption[person],
                                            timestep,
                                        );
                                        debug_assert!(
                                            probability >= probability_low[lane][state_idx]
                                        );
                                        debug_assert!(
                                            probability <= probability_high[lane][state_idx]
                                        );
                                        threshold < probability
                                    };
                                    if accepted {
                                        events.push(AcquisitionEvent {
                                            person: person as u32,
                                            bacteria: bacteria_idx as u8,
                                            metadata: 0,
                                            context: contexts[lane].index() as u8,
                                            observation: 0,
                                            stream: event_stream,
                                        });
                                    }
                                }
                            }
                            draws[lane] = splitmix64(draws[lane]);
                            positions[lane] = positions[lane].saturating_add(1);
                            any_active = true;
                            continue;
                        }
                    }

                    active[lane] = false;
                    while let Some(group) = next_active_group.next() {
                        report.groups_visited += 1;
                        let context_idx = group / self.disruption_tier_count;
                        let (low, high) = shared_bounds.probabilities(bacteria_idx, group);
                        debug_assert!(low[0] <= high[0]);
                        debug_assert!(low[1] <= high[1]);
                        let envelope_probability = high[0].max(high[1]);
                        if envelope_probability <= 0.0 {
                            continue;
                        }

                        groups[lane] = group;
                        contexts[lane] = context_from_index(context_idx);
                        context_indices[lane] = context_idx as u8;
                        probability_low[lane] = low;
                        probability_high[lane] = high;
                        envelope_probabilities[lane] = envelope_probability;
                        log_failures[lane] = log_failure(envelope_probability);
                        let stream = acquisition_stream_seed(
                            seed,
                            timestep,
                            self.global_start,
                            bacteria_idx,
                            group,
                            0x6A09_E667_F3BC_C909,
                        );
                        draws[lane] = splitmix64(stream);
                        positions[lane] = 0;
                        active[lane] = true;
                        any_active = true;
                        break;
                    }
                    if !active[lane] {
                        draws[lane] = 0;
                        log_failures[lane] = -1.0;
                        positions[lane] = 0;
                    }
                }

                if !any_active {
                    break;
                }
                let gaps = geometric_failure_counts8_avx512(&draws, &log_failures);
                for lane in 0..LANES {
                    if active[lane] {
                        positions[lane] = positions[lane].saturating_add(gaps[lane] as usize);
                    }
                }
            }
            if VECTOR_CANDIDATES {
                self.flush_eligible_acquisition_batch(
                    program,
                    bacteria_idx,
                    timestep,
                    person_stream_base,
                    &mut eligible_batch,
                    events,
                    &mut report,
                );
            }
        }

        report.events = events.len() as u64;
        report
    }

    #[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
    #[allow(clippy::too_many_arguments)]
    fn flush_eligible_acquisition_batch(
        &self,
        program: &AcquisitionProgram,
        bacteria_idx: usize,
        timestep: u64,
        person_stream_base: u64,
        batch: &mut EligibleAcquisitionBatch,
        events: &mut Vec<AcquisitionEvent>,
        report: &mut AcquisitionGenerationReport,
    ) {
        if batch.len == 0 {
            return;
        }
        let rounded_count = batch.len.div_ceil(8) * 8;
        batch.initialize_padding(rounded_count);
        let mut event_streams = [MaybeUninit::<u64>::uninit(); ACQUISITION_CANDIDATE_BATCH];
        let mut thresholds = [MaybeUninit::<f64>::uninit(); ACQUISITION_CANDIDATE_BATCH];
        let mut base_masks = [MaybeUninit::<u8>::uninit(); ACQUISITION_CANDIDATE_BATCH / 8];
        let mut correction_masks = [MaybeUninit::<u8>::uninit(); ACQUISITION_CANDIDATE_BATCH / 8];

        // The native classifier initializes every mask byte through rounded_count,
        // streams for base/correction lanes, and thresholds for correction lanes.
        unsafe {
            amr_v3_classify_eligible_candidates_avx512(
                batch.people.as_ptr().cast::<u32>(),
                rounded_count,
                self.global_start as u64,
                person_stream_base,
                batch.envelope_probabilities.as_ptr().cast::<f64>(),
                batch.probability_low.as_ptr().cast::<f64>(),
                batch.probability_high.as_ptr().cast::<f64>(),
                event_streams.as_mut_ptr().cast::<u64>(),
                thresholds.as_mut_ptr().cast::<f64>(),
                base_masks.as_mut_ptr().cast::<u8>(),
                correction_masks.as_mut_ptr().cast::<u8>(),
            );
        }
        let mask_count = rounded_count / 8;
        let mut base_count = 0u64;
        let mut correction_count = 0u64;
        for index in 0..mask_count {
            base_count += u64::from(unsafe { base_masks[index].assume_init() }.count_ones());
            correction_count +=
                u64::from(unsafe { correction_masks[index].assume_init() }.count_ones());
        }
        report.base_candidates += base_count;
        report.correction_candidates += correction_count;
        report.exact_probability_evaluations += correction_count;

        events.reserve((base_count + correction_count) as usize);
        let mut event_len = events.len();
        let event_ptr = events.as_mut_ptr();
        for mask_index in 0..mask_count {
            let base_mask = unsafe { base_masks[mask_index].assume_init() };
            let correction_mask = unsafe { correction_masks[mask_index].assume_init() };
            let mut active_mask = base_mask | correction_mask;
            while active_mask != 0 {
                let lane = active_mask.trailing_zeros() as usize;
                let index = mask_index * 8 + lane;
                if index >= batch.len {
                    break;
                }
                let bit = 1u8 << lane;
                let accepted = if base_mask & bit != 0 {
                    true
                } else {
                    let person = batch.person(index);
                    let metadata = batch.metadata(index);
                    let probability = program.microbiome_probability(
                        bacteria_idx,
                        context_from_index(usize::from(metadata & 0x7f)),
                        metadata & 0x80 != 0,
                        self.disruption[person as usize],
                        timestep,
                    );
                    debug_assert!(probability >= batch.probability_low(index));
                    debug_assert!(probability <= batch.probability_high(index));
                    (unsafe { thresholds[index].assume_init() }) < probability
                };
                if accepted {
                    unsafe {
                        event_ptr.add(event_len).write(AcquisitionEvent {
                            person: batch.person(index),
                            bacteria: bacteria_idx as u8,
                            metadata: 0,
                            context: batch.metadata(index) & 0x7f,
                            observation: 0,
                            stream: event_streams[index].assume_init(),
                        });
                    }
                    event_len += 1;
                }
                active_mask &= active_mask - 1;
            }
        }
        unsafe {
            events.set_len(event_len);
        }
        batch.len = 0;
    }

    #[cfg(not(all(feature = "native-c-kernels", target_arch = "x86_64")))]
    pub fn generate_microbiome_events_decomposed_cross_group_avx512(
        &self,
        program: &AcquisitionProgram,
        shared_bounds: &AcquisitionDecompositionBounds,
        timestep: u64,
        seed: u64,
        _vector_candidates: bool,
        events: &mut Vec<AcquisitionEvent>,
    ) -> AcquisitionGenerationReport {
        self.generate_microbiome_events_decomposed(program, shared_bounds, timestep, seed, events)
    }

    #[allow(clippy::too_many_arguments)]
    fn generate_microbiome_decomposed_state(
        &self,
        program: &AcquisitionProgram,
        timestep: u64,
        seed: u64,
        bacteria_idx: usize,
        group: usize,
        context: AcquisitionPersonContext,
        probability_low: [f64; 2],
        probability_high: [f64; 2],
        members: &[u32],
        events: &mut Vec<AcquisitionEvent>,
        report: &mut AcquisitionGenerationReport,
    ) {
        if members.is_empty() {
            return;
        }
        report.groups_visited += 1;
        debug_assert!(probability_low[0] <= probability_high[0]);
        debug_assert!(probability_low[1] <= probability_high[1]);

        let envelope_probability = probability_high[0].max(probability_high[1]);
        if envelope_probability <= 0.0 {
            return;
        }

        let envelope_log_failure = log_failure(envelope_probability);
        let stream = acquisition_stream_seed(
            seed,
            timestep,
            self.global_start,
            bacteria_idx,
            group,
            0x6A09_E667_F3BC_C909,
        );
        let mut draw = splitmix64(stream);
        let mut position =
            first_candidate_position(draw, envelope_probability, envelope_log_failure);
        while position < members.len() {
            report.envelope_candidates += 1;
            let person = members[position] as usize;
            if !self
                .microbiome_acquisition_blocked
                .get(bacteria_idx, person)
            {
                report.eligible_candidates += 1;
                let vaccinated = self.vaccinated.get(bacteria_idx, person);
                let state_idx = usize::from(vaccinated);
                let event_stream = person_event_stream(
                    seed,
                    timestep,
                    self.global_person(person),
                    bacteria_idx,
                    0x510E_527F_ADE6_82D1,
                );
                let threshold = unit_f64(event_stream) * envelope_probability;
                let accepted = if threshold >= probability_high[state_idx] {
                    false
                } else if threshold < probability_low[state_idx] {
                    report.base_candidates += 1;
                    true
                } else {
                    report.correction_candidates += 1;
                    report.exact_probability_evaluations += 1;
                    let probability = program.microbiome_probability(
                        bacteria_idx,
                        context,
                        vaccinated,
                        self.disruption[person],
                        timestep,
                    );
                    debug_assert!(probability >= probability_low[state_idx]);
                    debug_assert!(probability <= probability_high[state_idx]);
                    threshold < probability
                };
                if accepted {
                    events.push(AcquisitionEvent {
                        person: person as u32,
                        bacteria: bacteria_idx as u8,
                        metadata: 0,
                        context: context.index() as u8,
                        observation: 0,
                        stream: event_stream,
                    });
                }
            }
            draw = splitmix64(draw);
            position = position.saturating_add(1).saturating_add(failure_count(
                draw,
                envelope_probability,
                envelope_log_failure,
            ));
        }
    }

    /// Generates one day's infection acquisition events.
    /// `infection_episode_present` is the canonical ownership predicate: any
    /// positive record blocks the pair, even below the separate clinical
    /// threshold. It is evaluated only for pairs whose compact presence bit is
    /// set, keeping the common non-infected case at one bit read.
    pub fn generate_infection_events(
        &self,
        program: &AcquisitionProgram,
        envelopes: &AcquisitionEnvelopeTable,
        timestep: u64,
        seed: u64,
        events: &mut Vec<AcquisitionEvent>,
        infection_episode_present: &dyn Fn(u8, u32) -> bool,
        expected_hazard_bacteria: Option<usize>,
    ) -> AcquisitionGenerationReport {
        events.clear();
        if let Some(bacteria) = expected_hazard_bacteria {
            assert!(
                bacteria < self.bacteria_count,
                "expected-hazard bacterium index {bacteria} exceeds bacterium count {}",
                self.bacteria_count
            );
        }
        let mut report = AcquisitionGenerationReport {
            expected_hazard: expected_hazard_bacteria.map(ExpectedHazardReport::new),
            ..Default::default()
        };
        for bacteria_idx in 0..self.bacteria_count {
            for (context_idx, members) in self.context_members.iter().enumerate() {
                let (envelope_probability, log_failure) =
                    envelopes.infection(bacteria_idx, context_idx);
                if envelope_probability <= 0.0 || members.is_empty() {
                    continue;
                }
                report.groups_visited += 1;
                let stream = acquisition_stream_seed(
                    seed,
                    timestep,
                    self.global_start,
                    bacteria_idx,
                    context_idx,
                    0xE703_7ED1_A0B4_28DB,
                );
                let mut draw = splitmix64(stream);
                let mut position =
                    first_candidate_position(draw, envelope_probability, log_failure);
                while position < members.len() {
                    report.envelope_candidates += 1;
                    let person = members[position] as usize;
                    let expected_hazard_carrier = (expected_hazard_bacteria == Some(bacteria_idx))
                        .then(|| self.microbiome_present.get(bacteria_idx, person));
                    if let Some(carrier) = expected_hazard_carrier {
                        report
                            .expected_hazard
                            .as_mut()
                            .expect("expected-hazard report must exist for its target bacterium")
                            .stratum_mut(carrier)
                            .envelope_visits += 1;
                    }
                    // Current-upstream episode ownership: any positive
                    // record blocks the pair, including a retained
                    // below-EPS episode. Envelope walk and per-event draw
                    // keys are unchanged: the same pairs are visited and
                    // blocked pairs simply never draw.
                    if self.infection_present.get(bacteria_idx, person)
                        && infection_episode_present(bacteria_idx as u8, person as u32)
                    {
                        if let Some(carrier) = expected_hazard_carrier {
                            report
                                .expected_hazard
                                .as_mut()
                                .expect(
                                    "expected-hazard report must exist for its target bacterium",
                                )
                                .stratum_mut(carrier)
                                .active_blocked += 1;
                        }
                        draw = splitmix64(draw);
                        position = position.saturating_add(1).saturating_add(failure_count(
                            draw,
                            envelope_probability,
                            log_failure,
                        ));
                        continue;
                    }
                    report.eligible_candidates += 1;
                    let probability = program.infection_probability(
                        bacteria_idx,
                        self.context[person],
                        self.vaccinated.get(bacteria_idx, person),
                        self.microbiome_present.get(bacteria_idx, person),
                        self.disruption[person],
                        timestep,
                    );
                    debug_assert!(probability <= envelope_probability);
                    let conditional_probability =
                        (probability / envelope_probability).clamp(0.0, 1.0);
                    if let Some(carrier) = expected_hazard_carrier {
                        let stratum = report
                            .expected_hazard
                            .as_mut()
                            .expect("expected-hazard report must exist for its target bacterium")
                            .stratum_mut(carrier);
                        stratum.eligible_visits += 1;
                        if carrier && program.cdiff_bacteria_idx == Some(bacteria_idx) {
                            let contribution = program.cdiff_carrier_progression_log_odds(
                                bacteria_idx,
                                true,
                                self.disruption[person],
                            );
                            stratum.disruption_applicable_visits += 1;
                            stratum.disruption_positive_visits += u64::from(contribution > 0.0);
                            stratum.disruption_capped_visits += u64::from(
                                contribution > 0.0
                                    && contribution.to_bits()
                                        == program.cdiff_carrier_progression_max_log_odds.to_bits(),
                            );
                            stratum.disruption_log_odds_sum += contribution;
                        }
                        stratum.horvitz_thompson_expected += conditional_probability;
                        stratum.horvitz_thompson_variance += (1.0 - envelope_probability)
                            * conditional_probability
                            * conditional_probability;
                        stratum.generated_conditional_variance +=
                            conditional_probability * (1.0 - conditional_probability);
                    }
                    let event_stream = person_event_stream(
                        seed,
                        timestep,
                        self.global_person(person),
                        bacteria_idx,
                        0x1319_8A2E_0370_7344,
                    );
                    if unit_f64(event_stream) < conditional_probability {
                        events.push(AcquisitionEvent {
                            person: person as u32,
                            bacteria: bacteria_idx as u8,
                            metadata: 0,
                            context: self.context[person].index() as u8,
                            observation: 0,
                            stream: event_stream,
                        });
                        if let Some(carrier) = expected_hazard_carrier {
                            report
                                .expected_hazard
                                .as_mut()
                                .expect(
                                    "expected-hazard report must exist for its target bacterium",
                                )
                                .stratum_mut(carrier)
                                .generated_events += 1;
                        }
                    }
                    draw = splitmix64(draw);
                    position = position.saturating_add(1).saturating_add(failure_count(
                        draw,
                        envelope_probability,
                        log_failure,
                    ));
                }
            }
        }
        report.events = events.len() as u64;
        report
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct ExpectedHazardStratumReport {
    pub(crate) envelope_visits: u64,
    pub(crate) active_blocked: u64,
    pub(crate) eligible_visits: u64,
    pub(crate) horvitz_thompson_expected: f64,
    pub(crate) horvitz_thompson_variance: f64,
    pub(crate) generated_conditional_variance: f64,
    pub(crate) generated_events: u64,
    pub(crate) disruption_applicable_visits: u64,
    pub(crate) disruption_positive_visits: u64,
    pub(crate) disruption_capped_visits: u64,
    pub(crate) disruption_log_odds_sum: f64,
}

impl ExpectedHazardStratumReport {
    fn merge(&mut self, other: &Self) {
        self.envelope_visits = self.envelope_visits.wrapping_add(other.envelope_visits);
        self.active_blocked = self.active_blocked.wrapping_add(other.active_blocked);
        self.eligible_visits = self.eligible_visits.wrapping_add(other.eligible_visits);
        self.horvitz_thompson_expected += other.horvitz_thompson_expected;
        self.horvitz_thompson_variance += other.horvitz_thompson_variance;
        self.generated_conditional_variance += other.generated_conditional_variance;
        self.generated_events = self.generated_events.wrapping_add(other.generated_events);
        self.disruption_applicable_visits = self
            .disruption_applicable_visits
            .wrapping_add(other.disruption_applicable_visits);
        self.disruption_positive_visits = self
            .disruption_positive_visits
            .wrapping_add(other.disruption_positive_visits);
        self.disruption_capped_visits = self
            .disruption_capped_visits
            .wrapping_add(other.disruption_capped_visits);
        self.disruption_log_odds_sum += other.disruption_log_odds_sum;
    }
}

/// Env-gated prevention-gate telemetry constants (development diagnostic).
pub(crate) const PREVENTION_GATE_CUT_STEP: u64 = 2_555;
pub(crate) const PREVENTION_GATE_CELL_COUNT: usize = 8;
/// Three ordinary drugs, up to three eradication components and up to three TB components.
pub(crate) const PREVENTION_GATE_MAX_CURRENT_DRUGS: usize = 3 + 3 + 3;
const PREVENTION_GATE_DRUG_LANES: usize = 62;

/// Cell index encoding: `carrier << 2 | post_cut << 1 | hospital`.
/// The existing coarse v1 causal instrument uses the inverse era bit, so
/// emitted names, rather than raw indices, define the comparison key.
#[inline]
pub(crate) fn prevention_gate_cell_index(
    pre_rule_carrier: bool,
    post_cut: bool,
    pre_rule_hospital: bool,
) -> usize {
    (usize::from(pre_rule_carrier) << 2)
        | (usize::from(post_cut) << 1)
        | usize::from(pre_rule_hospital)
}

/// Canonical cell names in index order (serialization suffixes). Bit 1 of
/// the index encodes `post_cut`, so low indices 0/1 and 4/5 are pre-cut.
/// A future v1 gate-input mirror must preserve these names; consumers must
/// key comparisons on the emitted names, not on raw index.
pub(crate) const PREVENTION_GATE_CELL_NAMES: [&str; PREVENTION_GATE_CELL_COUNT] = [
    "noncarrier_pre_community",
    "noncarrier_pre_hospital",
    "noncarrier_post_community",
    "noncarrier_post_hospital",
    "carrier_pre_community",
    "carrier_pre_hospital",
    "carrier_post_community",
    "carrier_post_hospital",
];

/// One carrier x era x setting cell of prevention-gate observations.
/// Aggregate-only: histograms, per-drug lane counts, input/outcome
/// partition totals, and a statistical efficacy expectation. No per-event
/// records and no efficacy draws are retained.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PreventionGateCell {
    pub(crate) k_current: [u64; PREVENTION_GATE_MAX_CURRENT_DRUGS + 1],
    pub(crate) k_base_qualifying: [u64; PREVENTION_GATE_MAX_CURRENT_DRUGS + 1],
    pub(crate) k_resistance_blocked: [u64; PREVENTION_GATE_MAX_CURRENT_DRUGS + 1],
    pub(crate) k_final_qualifying: [u64; PREVENTION_GATE_MAX_CURRENT_DRUGS + 1],
    pub(crate) drug_current: [u64; PREVENTION_GATE_DRUG_LANES],
    pub(crate) drug_base_qualifying: [u64; PREVENTION_GATE_DRUG_LANES],
    pub(crate) drug_resistance_blocked: [u64; PREVENTION_GATE_DRUG_LANES],
    pub(crate) drug_final_qualifying: [u64; PREVENTION_GATE_DRUG_LANES],
    /// Events that reached the gate (target bacterium, post-active-filter).
    pub(crate) gate_records: u64,
    /// Input partition, exhaustive over gate records.
    pub(crate) no_current: u64,
    pub(crate) current_none_base_qualifying: u64,
    pub(crate) base_qualifying_all_resistance_blocked: u64,
    pub(crate) final_qualifying: u64,
    /// Outcome partition (exhaustive over gate records).
    pub(crate) prevented: u64,
    pub(crate) accepted: u64,
    /// Cross-partition member: accepted events that had at least one
    /// final-qualifying current drug.
    pub(crate) final_qualifying_accepted: u64,
    /// Activity-snapshot witness only; includes residual exposure and is
    /// never the gate input.
    pub(crate) treated_witness: u64,
    /// Sum over final-qualifying events of `1 - (1 - efficacy)^k_final`, the
    /// probability that at least one independent qualifying-drug draw prevents
    /// the event. Statistical expectation, deliberately not an integer identity.
    pub(crate) expected_prevented_probability_sum: f64,
}

impl Default for PreventionGateCell {
    fn default() -> Self {
        Self {
            k_current: [0; PREVENTION_GATE_MAX_CURRENT_DRUGS + 1],
            k_base_qualifying: [0; PREVENTION_GATE_MAX_CURRENT_DRUGS + 1],
            k_resistance_blocked: [0; PREVENTION_GATE_MAX_CURRENT_DRUGS + 1],
            k_final_qualifying: [0; PREVENTION_GATE_MAX_CURRENT_DRUGS + 1],
            drug_current: [0; PREVENTION_GATE_DRUG_LANES],
            drug_base_qualifying: [0; PREVENTION_GATE_DRUG_LANES],
            drug_resistance_blocked: [0; PREVENTION_GATE_DRUG_LANES],
            drug_final_qualifying: [0; PREVENTION_GATE_DRUG_LANES],
            gate_records: 0,
            no_current: 0,
            current_none_base_qualifying: 0,
            base_qualifying_all_resistance_blocked: 0,
            final_qualifying: 0,
            prevented: 0,
            accepted: 0,
            final_qualifying_accepted: 0,
            treated_witness: 0,
            expected_prevented_probability_sum: 0.0,
        }
    }
}

impl PreventionGateCell {
    fn lane_mask(lanes: &[usize], label: &str) -> u64 {
        let mut mask = 0u64;
        for &drug in lanes {
            assert!(
                drug < PREVENTION_GATE_DRUG_LANES,
                "prevention-gate {label} drug lane {drug} out of range"
            );
            assert!(
                mask & (1u64 << drug) == 0,
                "prevention-gate {label} lanes contain duplicate drug {drug}"
            );
            mask |= 1u64 << drug;
        }
        mask
    }

    /// Record one gate event from its per-drug lane classification:
    /// current courses, base-qualifying lanes (`potency * level > 0.5`
    /// before incoming resistance), resistance-blocked lanes (base but not
    /// final), and final-qualifying lanes. Membership is validated exactly:
    /// lanes are unique, base lanes are a subset of current lanes, blocked
    /// and final lanes are disjoint, and their union is exactly the base
    /// lanes. Single recording entry point shared by the production
    /// observer and the unit tests.
    pub(crate) fn record_classified_lanes(
        &mut self,
        current_lanes: &[usize],
        base_lanes: &[usize],
        blocked_lanes: &[usize],
        final_lanes: &[usize],
        efficacy: f64,
    ) {
        assert!(
            current_lanes.len() <= PREVENTION_GATE_MAX_CURRENT_DRUGS
                && base_lanes.len() <= PREVENTION_GATE_MAX_CURRENT_DRUGS,
            "prevention-gate lane counts exceed the current-course cap"
        );
        assert!(
            efficacy.is_finite() && (0.0..=1.0).contains(&efficacy),
            "prevention-gate efficacy {efficacy} outside [0,1]"
        );
        let current_mask = Self::lane_mask(current_lanes, "current");
        let base_mask = Self::lane_mask(base_lanes, "base");
        let blocked_mask = Self::lane_mask(blocked_lanes, "blocked");
        let final_mask = Self::lane_mask(final_lanes, "final");
        assert!(
            base_mask & !current_mask == 0,
            "prevention-gate base lanes must be a subset of current lanes"
        );
        assert!(
            blocked_mask & final_mask == 0,
            "prevention-gate blocked and final lanes must be disjoint"
        );
        assert!(
            blocked_mask | final_mask == base_mask,
            "prevention-gate blocked plus final lanes must equal base lanes"
        );
        for &drug in current_lanes {
            self.drug_current[drug] += 1;
        }
        for &drug in base_lanes {
            self.drug_base_qualifying[drug] += 1;
        }
        for &drug in blocked_lanes {
            self.drug_resistance_blocked[drug] += 1;
        }
        for &drug in final_lanes {
            self.drug_final_qualifying[drug] += 1;
        }
        let k_current = current_lanes.len();
        let k_base = base_lanes.len();
        let k_blocked = blocked_lanes.len();
        let k_final = final_lanes.len();
        self.k_current[k_current] += 1;
        self.k_base_qualifying[k_base] += 1;
        self.k_resistance_blocked[k_blocked] += 1;
        self.k_final_qualifying[k_final] += 1;
        self.gate_records += 1;
        if k_current == 0 {
            self.no_current += 1;
        } else if k_base == 0 {
            self.current_none_base_qualifying += 1;
        } else if k_final == 0 {
            self.base_qualifying_all_resistance_blocked += 1;
        } else {
            self.final_qualifying += 1;
            self.expected_prevented_probability_sum += 1.0 - (1.0 - efficacy).powi(k_final as i32);
        }
    }

    pub(crate) fn record_prevented(&mut self) {
        self.prevented += 1;
    }

    pub(crate) fn record_accepted(&mut self) {
        self.accepted += 1;
    }

    pub(crate) fn record_final_qualifying_accepted(&mut self) {
        self.final_qualifying_accepted += 1;
    }

    fn merge(&mut self, other: &Self) {
        // Fail-closed diagnostics: silent saturation could hide drift, so
        // every new integer aggregate aborts on overflow instead.
        let add = |left: u64, right: u64| {
            left.checked_add(right)
                .expect("prevention-gate diagnostic counter overflow")
        };
        for index in 0..self.k_current.len() {
            self.k_current[index] = add(self.k_current[index], other.k_current[index]);
            self.k_base_qualifying[index] = add(
                self.k_base_qualifying[index],
                other.k_base_qualifying[index],
            );
            self.k_resistance_blocked[index] = add(
                self.k_resistance_blocked[index],
                other.k_resistance_blocked[index],
            );
            self.k_final_qualifying[index] = add(
                self.k_final_qualifying[index],
                other.k_final_qualifying[index],
            );
        }
        for index in 0..self.drug_current.len() {
            self.drug_current[index] = add(self.drug_current[index], other.drug_current[index]);
            self.drug_base_qualifying[index] = add(
                self.drug_base_qualifying[index],
                other.drug_base_qualifying[index],
            );
            self.drug_resistance_blocked[index] = add(
                self.drug_resistance_blocked[index],
                other.drug_resistance_blocked[index],
            );
            self.drug_final_qualifying[index] = add(
                self.drug_final_qualifying[index],
                other.drug_final_qualifying[index],
            );
        }
        self.gate_records = add(self.gate_records, other.gate_records);
        self.no_current = add(self.no_current, other.no_current);
        self.current_none_base_qualifying = add(
            self.current_none_base_qualifying,
            other.current_none_base_qualifying,
        );
        self.base_qualifying_all_resistance_blocked = add(
            self.base_qualifying_all_resistance_blocked,
            other.base_qualifying_all_resistance_blocked,
        );
        self.final_qualifying = add(self.final_qualifying, other.final_qualifying);
        self.prevented = add(self.prevented, other.prevented);
        self.accepted = add(self.accepted, other.accepted);
        self.final_qualifying_accepted = add(
            self.final_qualifying_accepted,
            other.final_qualifying_accepted,
        );
        self.treated_witness = add(self.treated_witness, other.treated_witness);
        self.expected_prevented_probability_sum += other.expected_prevented_probability_sum;
    }

    /// Input partition is exhaustive over gate records.
    pub(crate) fn input_partition_ok(&self) -> bool {
        self.gate_records
            == self.no_current
                + self.current_none_base_qualifying
                + self.base_qualifying_all_resistance_blocked
                + self.final_qualifying
    }

    /// Outcome partition is exhaustive, the cross-partition closes, and the
    /// accepted arm decomposes into its input arms exactly.
    pub(crate) fn outcome_partition_ok(&self) -> bool {
        self.gate_records == self.accepted + self.prevented
            && self.final_qualifying == self.final_qualifying_accepted + self.prevented
            && self.accepted
                == self.no_current
                    + self.current_none_base_qualifying
                    + self.base_qualifying_all_resistance_blocked
                    + self.final_qualifying_accepted
    }

    /// Every histogram bin holds event counts (one per event per kind), so
    /// each unweighted sum equals gate records; weighted histogram sums
    /// equal the per-drug lane sums; blocked plus final lanes conserve base
    /// lanes both in aggregate and per drug.
    pub(crate) fn aggregate_consistency_ok(&self) -> bool {
        let count = |values: &[u64]| values.iter().sum::<u64>();
        let weighted = |values: &[u64]| {
            values
                .iter()
                .enumerate()
                .map(|(index, value)| index as u64 * value)
                .sum::<u64>()
        };
        count(&self.k_current) == self.gate_records
            && count(&self.k_base_qualifying) == self.gate_records
            && count(&self.k_resistance_blocked) == self.gate_records
            && count(&self.k_final_qualifying) == self.gate_records
            && weighted(&self.k_current) == count(&self.drug_current)
            && weighted(&self.k_base_qualifying) == count(&self.drug_base_qualifying)
            && weighted(&self.k_resistance_blocked) == count(&self.drug_resistance_blocked)
            && weighted(&self.k_final_qualifying) == count(&self.drug_final_qualifying)
            && weighted(&self.k_final_qualifying) + weighted(&self.k_resistance_blocked)
                == weighted(&self.k_base_qualifying)
            && (0..self.drug_base_qualifying.len()).all(|drug| {
                self.drug_base_qualifying[drug]
                    == self.drug_resistance_blocked[drug] + self.drug_final_qualifying[drug]
            })
    }

    /// Input arms bind to the matching zero histogram bins, the witness
    /// count stays inside gate records, and the expectation stays inside
    /// its possible range.
    pub(crate) fn bounds_ok(&self) -> bool {
        self.no_current == self.k_current[0]
            && self.no_current + self.current_none_base_qualifying == self.k_base_qualifying[0]
            && self.no_current
                + self.current_none_base_qualifying
                + self.base_qualifying_all_resistance_blocked
                == self.k_final_qualifying[0]
            && self.treated_witness <= self.gate_records
            && self.expected_prevented_probability_sum.is_finite()
            && self.expected_prevented_probability_sum >= 0.0
            && self.expected_prevented_probability_sum <= self.final_qualifying as f64
    }
}

/// All eight prevention-gate cells for one target bacterium. The total
/// gate-record count is derived from the cells (`total_gate_records`), so
/// there is no separately maintained total to drift.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct PreventionGateTelemetry {
    pub(crate) cells: [PreventionGateCell; PREVENTION_GATE_CELL_COUNT],
}

impl PreventionGateTelemetry {
    pub(crate) fn new() -> Self {
        assert_eq!(
            DRUG_SHORT_NAMES.len(),
            PREVENTION_GATE_DRUG_LANES,
            "prevention-gate telemetry lane count drifted from the configured drug count"
        );
        Self::default()
    }

    #[inline]
    pub(crate) fn cell_mut(&mut self, cell: usize) -> &mut PreventionGateCell {
        assert!(
            cell < PREVENTION_GATE_CELL_COUNT,
            "prevention-gate cell index out of range"
        );
        &mut self.cells[cell]
    }

    pub(crate) fn record_prevented(&mut self, cell: usize) {
        self.cell_mut(cell).record_prevented();
    }

    pub(crate) fn record_accepted(&mut self, cell: usize) {
        self.cell_mut(cell).record_accepted();
    }

    pub(crate) fn record_final_qualifying_accepted(&mut self, cell: usize) {
        self.cell_mut(cell).record_final_qualifying_accepted();
    }

    pub(crate) fn record_treated_witness(&mut self, cell: usize) {
        self.cell_mut(cell).treated_witness += 1;
    }

    pub(crate) fn merge(&mut self, other: &Self) {
        for index in 0..PREVENTION_GATE_CELL_COUNT {
            self.cells[index].merge(&other.cells[index]);
        }
    }

    /// Recompute the cross-cell total from the cells themselves.
    pub(crate) fn total_gate_records(&self) -> u64 {
        self.cells.iter().map(|cell| cell.gate_records).sum()
    }

    pub(crate) fn total_prevented(&self) -> u64 {
        self.cells.iter().map(|cell| cell.prevented).sum()
    }

    pub(crate) fn total_accepted(&self) -> u64 {
        self.cells.iter().map(|cell| cell.accepted).sum()
    }

    pub(crate) fn conservation_ok(&self) -> bool {
        self.cells.iter().all(|cell| {
            cell.input_partition_ok()
                && cell.outcome_partition_ok()
                && cell.aggregate_consistency_ok()
                && cell.bounds_ok()
        })
    }
}

#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct ExpectedHazardReport {
    pub(crate) bacteria: usize,
    pub(crate) non_carrier: ExpectedHazardStratumReport,
    pub(crate) carrier: ExpectedHazardStratumReport,
    pub(crate) active_rejections: u64,
    pub(crate) prevented_events: u64,
    pub(crate) accepted_events: u64,
    /// Boxed: the per-cell/per-drug gate aggregates are too large for the
    /// `Copy` this report previously enjoyed; merges are element-wise.
    pub(crate) prevention_gate: Option<Box<PreventionGateTelemetry>>,
}

impl ExpectedHazardReport {
    pub(crate) fn new(bacteria: usize) -> Self {
        Self {
            bacteria,
            prevention_gate: Some(Box::new(PreventionGateTelemetry::new())),
            ..Default::default()
        }
    }

    fn stratum_mut(&mut self, carrier: bool) -> &mut ExpectedHazardStratumReport {
        if carrier {
            &mut self.carrier
        } else {
            &mut self.non_carrier
        }
    }

    pub(crate) fn merge(&mut self, other: &Self) {
        assert_eq!(
            self.bacteria, other.bacteria,
            "cannot merge expected-hazard reports for different bacteria"
        );
        self.non_carrier.merge(&other.non_carrier);
        self.carrier.merge(&other.carrier);
        self.active_rejections = self.active_rejections.wrapping_add(other.active_rejections);
        self.prevented_events = self.prevented_events.wrapping_add(other.prevented_events);
        self.accepted_events = self.accepted_events.wrapping_add(other.accepted_events);
        match (&mut self.prevention_gate, &other.prevention_gate) {
            (Some(left), Some(right)) => left.merge(right),
            (None, Some(right)) => self.prevention_gate = Some(right.clone()),
            (_, None) => {}
        }
    }

    pub(crate) fn generated_events(&self) -> u64 {
        self.non_carrier
            .generated_events
            .wrapping_add(self.carrier.generated_events)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AcquisitionEvent {
    pub person: u32,
    pub bacteria: u8,
    pub(crate) metadata: u8,
    context: u8,
    observation: u8,
    pub stream: u64,
}

const _: [(); 16] = [(); std::mem::size_of::<AcquisitionEvent>()];

const ACQUISITION_EVENT_TREATED: u8 = 1 << 7;
// This metadata bit records pre-rule carriage for accepted acquisitions.
// It lies outside the six checksum bits and the treatment bit, preserving
// event size, RNG inputs and fingerprint inputs.
const ACQUISITION_EVENT_PREEXISTING_CARRIER: u8 = 1 << 6;
const ACQUISITION_EVENT_CHECKSUM_POSITION_MASK: u8 = 63;
// This padding byte marks native events retained solely for the original
// B16 observation before clearance.
const ACQUISITION_EVENT_BASELINE_CLEARED_FOR_OBSERVATION: u8 = 1;

impl AcquisitionEvent {
    pub(crate) fn recurrent_cdi(
        person: u32,
        context: AcquisitionPersonContext,
        stream: u64,
    ) -> Self {
        Self {
            person,
            bacteria: super::cdi::CDI as u8,
            metadata: 0,
            context: context.index() as u8,
            observation: 0,
            stream,
        }
    }

    /// Test-only constructor for route tests that drive acquisition apply paths
    /// with a hand-built event (the production construction sites all live in
    /// this module's generation code).
    #[cfg(test)]
    pub(crate) fn new_for_test(
        person: u32,
        bacteria: u8,
        context: AcquisitionPersonContext,
        stream: u64,
    ) -> Self {
        Self {
            person,
            bacteria,
            metadata: 0,
            context: context.index() as u8,
            observation: 0,
            stream,
        }
    }

    #[inline(always)]
    pub(crate) fn treated(self) -> bool {
        self.metadata & ACQUISITION_EVENT_TREATED != 0
    }

    #[inline(always)]
    pub(crate) fn freeze_preexisting_carrier(&mut self, carrier: bool) {
        if carrier {
            self.metadata |= ACQUISITION_EVENT_PREEXISTING_CARRIER;
        } else {
            self.metadata &= !ACQUISITION_EVENT_PREEXISTING_CARRIER;
        }
    }

    #[inline(always)]
    pub(crate) fn preexisting_carrier(self) -> bool {
        self.metadata & ACQUISITION_EVENT_PREEXISTING_CARRIER != 0
    }

    #[inline(always)]
    pub(crate) fn exact_checksum_position_mod64(self) -> u32 {
        u32::from(self.metadata & ACQUISITION_EVENT_CHECKSUM_POSITION_MASK)
    }

    #[inline(always)]
    pub(crate) fn baseline_cleared_for_observation(self) -> bool {
        self.observation & ACQUISITION_EVENT_BASELINE_CLEARED_FOR_OBSERVATION != 0
    }

    #[inline(always)]
    pub(crate) fn context(self) -> AcquisitionPersonContext {
        context_from_index(self.context as usize)
    }
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct AcquisitionGenerationReport {
    pub groups_visited: u64,
    pub envelope_candidates: u64,
    pub eligible_candidates: u64,
    pub base_candidates: u64,
    pub correction_candidates: u64,
    /// Counts exact decisions, including values reused within a scalar group.
    pub exact_probability_evaluations: u64,
    pub events: u64,
    pub(crate) expected_hazard: Option<ExpectedHazardReport>,
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
const NATIVE_ACQUISITION_GROUP_MASK: u32 = (1 << 30) - 1;
#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
const NATIVE_ACQUISITION_VACCINATED_BIT: u32 = 1 << 30;
#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
const NATIVE_ACQUISITION_CORRECTION_BIT: u32 = 1 << 31;
#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
const NATIVE_ACQUISITION_STAT_COUNT: usize = 5;
#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
const NATIVE_BASELINE_CLEARANCE_STAT_COUNT: usize = 8;

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[inline]
fn acquisition_group_stream_base(
    seed: u64,
    timestep: u64,
    global_start: usize,
    bacteria: usize,
) -> u64 {
    seed ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ (global_start as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
        ^ (bacteria as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
        ^ 0x6A09_E667_F3BC_C909
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[inline]
fn acquisition_person_stream_base(seed: u64, timestep: u64, bacteria: usize) -> u64 {
    seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
        ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ 0x510E_527F_ADE6_82D1
}

#[repr(C)]
#[derive(Debug, Clone, Copy)]
struct NativeAcquisitionGroup {
    members: usize,
    length: usize,
    group: u32,
    reserved: u32,
}

#[cfg(target_pointer_width = "64")]
const _: [(); 24] = [(); std::mem::size_of::<NativeAcquisitionGroup>()];

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[repr(C)]
#[derive(Clone, Copy)]
struct NativeAcquisitionTraversalBankConfig {
    group_bounds: *const f64,
    microbiome_present_words: *const u64,
    vaccinated_words: *const u64,
    group_stream_base: u64,
    person_stream_base: u64,
    output_streams: *mut u64,
    output_payloads: *mut u64,
    stats: *mut u64,
    group_geometric_scales: *const f64,
    geometric_multiply: u64,
    masked_lane_control: u64,
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux",
    target_pointer_width = "64"
))]
const _: [(); 88] = [(); std::mem::size_of::<NativeAcquisitionTraversalBankConfig>()];

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[repr(C)]
struct NativeAcquisitionPostprocessConfig {
    base_microbiome_log_odds_by_context: *const f64,
    disruption: *const f64,
    activity_locators: *const u32,
    current_drug_masks: *const u64,
    acquisition_on_drug_words: *const u64,
    profile_lengths: *const usize,
    profile_masks: *const u64,
    activity_exposures: *const u8,
    pair_potency_row: *const f64,
    resistance_selectors: *const u64,
    resistance_offsets: *const u32,
    resistance_values: *const f64,
    output_masks: *mut u64,
    checksum: *mut u64,
    checksum_operation_count: *mut u64,
    stats: *mut u64,
    seed: u64,
    timestep: u64,
    disruption_tier_count: usize,
    hospital_context_start: usize,
    bacteria: u64,
    profile_row_capacity: usize,
    profile_bacteria_count: usize,
    profile_region_count: usize,
    profile_age_bucket_count: usize,
    activity_exposure_count: usize,
    drug_count: usize,
    resistance_value_count: usize,
    sanitation_community: f64,
    sanitation_hospital: f64,
    vaccinated_log_odds: f64,
    hospital_log_odds: f64,
    special_multiplier: f64,
    clearance_probability: f64,
    inheritance_probability_community: f64,
    inheritance_probability_hospital: f64,
    clearance_base_log_odds: f64,
    clearance_duration_effect: f64,
    antibiotic_log_odds_per_unit_activity: f64,
    max_resistance_level: f64,
    known_mechanism_mask: u64,
    host_eligible_mask: u64,
    prepared_person_state: u64,
    full_evaluation: u64,
    diagnostic_checksum: u64,
    retain_baseline_cleared_for_observation: u64,
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux",
    target_pointer_width = "64"
))]
const _: [(); 368] = [(); std::mem::size_of::<NativeAcquisitionPostprocessConfig>()];

#[derive(Debug, Default)]
pub(crate) struct AcquisitionNativeTraversalScratch {
    groups: Vec<NativeAcquisitionGroup>,
    candidates: Vec<u64>,
    resolved_masks: Vec<u64>,
    canonical_group_offsets: Vec<u32>,
    canonical_group_cursors: Vec<u32>,
    canonical_members: Vec<u32>,
}

/// Read-only test snapshot of one scratch vector's contents, length and capacity.
#[cfg(test)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct NativeTraversalVectorProjection<T> {
    pub values: Vec<T>,
    pub len: usize,
    pub capacity: usize,
}

#[cfg(test)]
impl<T: Clone> NativeTraversalVectorProjection<T> {
    fn of(vec: &Vec<T>) -> Self {
        Self {
            values: vec.clone(),
            len: vec.len(),
            capacity: vec.capacity(),
        }
    }
}

/// Snapshot all six private traversal vectors for tests. Expose group fields
/// as primitive tuples while preserving the layout and privacy of the original vectors.
#[cfg(test)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AcquisitionNativeTraversalScratchProjection {
    pub groups: NativeTraversalVectorProjection<(usize, usize, u32, u32)>,
    pub candidates: NativeTraversalVectorProjection<u64>,
    pub resolved_masks: NativeTraversalVectorProjection<u64>,
    pub canonical_group_offsets: NativeTraversalVectorProjection<u32>,
    pub canonical_group_cursors: NativeTraversalVectorProjection<u32>,
    pub canonical_members: NativeTraversalVectorProjection<u32>,
}

impl AcquisitionNativeTraversalScratch {
    pub(crate) fn assert_pristine(&self) {
        assert!(self.groups.is_empty());
        assert!(self.candidates.is_empty());
        assert!(self.resolved_masks.is_empty());
        assert!(self.canonical_group_offsets.is_empty());
        assert!(self.canonical_group_cursors.is_empty());
        assert!(self.canonical_members.is_empty());
    }
}

#[cfg(test)]
impl AcquisitionNativeTraversalScratch {
    pub(crate) fn projected_for_test(&self) -> AcquisitionNativeTraversalScratchProjection {
        // The primitive tuple projection is collected separately so the
        // reported length/capacity come from the REAL scratch vector, never
        // from the temporary mapped one.
        let group_tuples: Vec<(usize, usize, u32, u32)> = self
            .groups
            .iter()
            .map(|group| (group.members, group.length, group.group, group.reserved))
            .collect();
        AcquisitionNativeTraversalScratchProjection {
            groups: NativeTraversalVectorProjection {
                values: group_tuples,
                len: self.groups.len(),
                capacity: self.groups.capacity(),
            },
            candidates: NativeTraversalVectorProjection::of(&self.candidates),
            resolved_masks: NativeTraversalVectorProjection::of(&self.resolved_masks),
            canonical_group_offsets: NativeTraversalVectorProjection::of(
                &self.canonical_group_offsets,
            ),
            canonical_group_cursors: NativeTraversalVectorProjection::of(
                &self.canonical_group_cursors,
            ),
            canonical_members: NativeTraversalVectorProjection::of(&self.canonical_members),
        }
    }
}

pub(crate) struct AcquisitionBaselineClearanceInput<'a> {
    pub(crate) activity_locators: &'a [u32],
    pub(crate) current_drug_masks: &'a [u64],
    pub(crate) acquisition_on_drug_words: &'a [u64],
    pub(crate) probabilities: &'a [f64],
    pub(crate) checksum_initial: u64,
    pub(crate) diagnostic_checksum: bool,
    pub(crate) retain_baseline_cleared_for_observation: bool,
}

pub(crate) struct AcquisitionFullEvaluationInput<'a> {
    pub(crate) profile_lengths: *const usize,
    pub(crate) profile_masks: *const u64,
    pub(crate) profile_row_capacity: usize,
    pub(crate) profile_bacteria_count: usize,
    pub(crate) profile_region_count: usize,
    pub(crate) activity_exposures: *const u8,
    pub(crate) activity_exposure_count: usize,
    pub(crate) pair_potency: &'a [f64],
    pub(crate) resistance_selectors: &'a [u64],
    pub(crate) resistance_offsets: &'a [u32],
    pub(crate) resistance_values: &'a [f64],
    pub(crate) clearance_base_log_odds: &'a [f64],
    pub(crate) carriage_duration_log_odds_coefficient: f64,
    pub(crate) carriage_duration_max_log_odds_effect: f64,
    pub(crate) antibiotic_log_odds_per_unit_activity: f64,
    pub(crate) max_resistance_level: f64,
    pub(crate) drug_count: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AcquisitionBaselineClearanceReport {
    pub(crate) applied: bool,
    pub(crate) treated_events: u64,
    pub(crate) clearances: u64,
    pub(crate) treated_clearances: u64,
    pub(crate) treatment_clearances: u64,
    pub(crate) fully_evaluated: bool,
    pub(crate) clearances_by_bacteria: Vec<u64>,
    pub(crate) current_drug_clearances_by_bacteria: Vec<u64>,
    pub(crate) acquisitions_by_bacteria: Vec<u64>,
    pub(crate) on_drug_acquisitions_by_bacteria: Vec<u64>,
    pub(crate) checksum: u64,
    pub(crate) checksum_operation_count: u64,
}

impl AcquisitionBaselineClearanceReport {
    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    fn new(bacteria_count: usize, checksum_initial: u64, diagnostic_checksum: bool) -> Self {
        Self {
            applied: true,
            treated_events: 0,
            clearances: 0,
            treated_clearances: 0,
            treatment_clearances: 0,
            fully_evaluated: false,
            clearances_by_bacteria: vec![0; bacteria_count],
            current_drug_clearances_by_bacteria: vec![0; bacteria_count],
            acquisitions_by_bacteria: vec![0; bacteria_count],
            on_drug_acquisitions_by_bacteria: vec![0; bacteria_count],
            checksum: if diagnostic_checksum {
                checksum_initial
            } else {
                0
            },
            checksum_operation_count: 0,
        }
    }

    fn unapplied(bacteria_count: usize) -> Self {
        Self {
            applied: false,
            treated_events: 0,
            clearances: 0,
            treated_clearances: 0,
            treatment_clearances: 0,
            fully_evaluated: false,
            clearances_by_bacteria: vec![0; bacteria_count],
            current_drug_clearances_by_bacteria: vec![0; bacteria_count],
            acquisitions_by_bacteria: vec![0; bacteria_count],
            on_drug_acquisitions_by_bacteria: vec![0; bacteria_count],
            checksum: 0,
            checksum_operation_count: 0,
        }
    }
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
const ACQUISITION_CANDIDATE_BATCH: usize = 64;

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
struct EligibleAcquisitionBatch {
    len: usize,
    people: [MaybeUninit<u32>; ACQUISITION_CANDIDATE_BATCH],
    metadata: [MaybeUninit<u8>; ACQUISITION_CANDIDATE_BATCH],
    envelope_probabilities: [MaybeUninit<f64>; ACQUISITION_CANDIDATE_BATCH],
    probability_low: [MaybeUninit<f64>; ACQUISITION_CANDIDATE_BATCH],
    probability_high: [MaybeUninit<f64>; ACQUISITION_CANDIDATE_BATCH],
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
impl EligibleAcquisitionBatch {
    fn new() -> Self {
        Self {
            len: 0,
            people: [MaybeUninit::uninit(); ACQUISITION_CANDIDATE_BATCH],
            metadata: [MaybeUninit::uninit(); ACQUISITION_CANDIDATE_BATCH],
            envelope_probabilities: [MaybeUninit::uninit(); ACQUISITION_CANDIDATE_BATCH],
            probability_low: [MaybeUninit::uninit(); ACQUISITION_CANDIDATE_BATCH],
            probability_high: [MaybeUninit::uninit(); ACQUISITION_CANDIDATE_BATCH],
        }
    }

    #[inline]
    fn is_full(&self) -> bool {
        self.len == ACQUISITION_CANDIDATE_BATCH
    }

    #[inline]
    fn push(
        &mut self,
        person: u32,
        context_index: u8,
        vaccinated: bool,
        envelope_probability: f64,
        probability_low: f64,
        probability_high: f64,
    ) {
        debug_assert!(!self.is_full());
        debug_assert!(usize::from(context_index) < ACQUISITION_CONTEXT_COUNT);
        let index = self.len;
        self.people[index].write(person);
        self.metadata[index].write(context_index | (u8::from(vaccinated) << 7));
        self.envelope_probabilities[index].write(envelope_probability);
        self.probability_low[index].write(probability_low);
        self.probability_high[index].write(probability_high);
        self.len += 1;
    }

    fn initialize_padding(&mut self, rounded_count: usize) {
        debug_assert!(rounded_count <= ACQUISITION_CANDIDATE_BATCH);
        for index in self.len..rounded_count {
            self.people[index].write(0);
            self.envelope_probabilities[index].write(0.0);
            self.probability_low[index].write(0.0);
            self.probability_high[index].write(0.0);
        }
    }

    #[inline]
    fn person(&self, index: usize) -> u32 {
        debug_assert!(index < self.len);
        unsafe { self.people[index].assume_init() }
    }

    #[inline]
    fn metadata(&self, index: usize) -> u8 {
        debug_assert!(index < self.len);
        unsafe { self.metadata[index].assume_init() }
    }

    #[inline]
    fn probability_low(&self, index: usize) -> f64 {
        debug_assert!(index < self.len);
        unsafe { self.probability_low[index].assume_init() }
    }

    #[inline]
    fn probability_high(&self, index: usize) -> f64 {
        debug_assert!(index < self.len);
        unsafe { self.probability_high[index].assume_init() }
    }
}

#[inline]
fn context_from_index(context_idx: usize) -> AcquisitionPersonContext {
    let hospital_stride = ACQUISITION_REGION_COUNT * ACQUISITION_AGE_BUCKET_COUNT;
    let in_hospital = context_idx / hospital_stride != 0;
    let within_hospital = context_idx % hospital_stride;
    AcquisitionPersonContext::new(
        within_hospital / ACQUISITION_AGE_BUCKET_COUNT,
        within_hospital % ACQUISITION_AGE_BUCKET_COUNT,
        in_hospital,
    )
}

#[inline]
fn log_failure(probability: f64) -> f64 {
    if probability >= 1.0 {
        f64::NEG_INFINITY
    } else if probability <= 0.0 {
        0.0
    } else {
        (-probability).ln_1p()
    }
}

#[inline]
fn failure_count(draw: u64, probability: f64, log_failure: f64) -> usize {
    if probability >= 1.0 {
        0
    } else {
        let unit = ((draw >> 11) as f64 + 1.0) * (1.0 / ((1u64 << 53) as f64 + 1.0));
        (unit.ln() / log_failure).floor() as usize
    }
}

#[inline]
fn first_candidate_position(draw: u64, probability: f64, log_failure: f64) -> usize {
    failure_count(draw, probability, log_failure)
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
unsafe extern "C" {
    #[cfg(target_os = "linux")]
    fn amr_v3_advance_microbiome_disruption_avx512(
        disruption: *mut f64,
        inputs: *mut f64,
        alive_words: *const u64,
        count: usize,
        decay_factor: f64,
        tier_width: f64,
        tier_count: usize,
        moved_people: *mut u32,
    ) -> usize;

    fn amr_v3_geometric_failure_counts8_avx512(
        draws: *const u64,
        log_failures: *const f64,
        failures: *mut u64,
    );

    #[cfg(test)]
    fn amr_v3_geometric_failure_counts8_scaled_avx512(
        draws: *const u64,
        geometric_scales: *const f64,
        multiply: u64,
        failures: *mut u64,
    );

    fn amr_v3_classify_eligible_candidates_avx512(
        persons: *const u32,
        rounded_count: usize,
        global_start: u64,
        person_stream_base: u64,
        envelope_probabilities: *const f64,
        probability_low: *const f64,
        probability_high: *const f64,
        event_streams: *mut u64,
        thresholds: *mut f64,
        base_masks: *mut u8,
        correction_masks: *mut u8,
    );

    #[cfg(target_os = "linux")]
    fn amr_v3_generate_acquisition_candidates_avx512(
        groups: *const NativeAcquisitionGroup,
        group_count: usize,
        group_bounds: *const f64,
        microbiome_present_words: *const u64,
        vaccinated_words: *const u64,
        global_start: u64,
        group_stream_base: u64,
        person_stream_base: u64,
        output_streams: *mut u64,
        output_payloads: *mut u64,
        output_capacity: usize,
        stats: *mut u64,
    ) -> usize;

    #[cfg(target_os = "linux")]
    fn amr_v3_generate_acquisition_candidate_banks4_avx512(
        groups: *const NativeAcquisitionGroup,
        group_count: usize,
        configs: *const NativeAcquisitionTraversalBankConfig,
        bank_count: usize,
        global_start: u64,
        output_capacity: usize,
        output_counts: *mut usize,
    ) -> i32;

    #[cfg(target_os = "linux")]
    fn amr_v3_postprocess_acquisition_candidates_avx512(
        streams: *mut u64,
        payloads: *mut u64,
        count: usize,
        group_bounds: *const f64,
        global_start: u64,
        baseline: *mut NativeAcquisitionPostprocessConfig,
    ) -> usize;

    #[cfg(all(target_os = "linux", test))]
    fn amr_v3_prefilter_acquisition_baseline_clearance_avx512(
        streams: *mut u64,
        payloads: *mut u64,
        count: usize,
        activity_locators: *const u32,
        current_drug_masks: *const u64,
        acquisition_on_drug_words: *const u64,
        global_start: u64,
        seed: u64,
        timestep: u64,
        bacteria: u32,
        probability: f64,
        checksum: *mut u64,
        checksum_operation_count: *mut u64,
        stats: *mut u64,
    ) -> usize;
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
fn geometric_failure_counts8_avx512(draws: &[u64; 8], log_failures: &[f64; 8]) -> [u64; 8] {
    let mut failures = [0u64; 8];
    unsafe {
        amr_v3_geometric_failure_counts8_avx512(
            draws.as_ptr(),
            log_failures.as_ptr(),
            failures.as_mut_ptr(),
        );
    }
    failures
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64", test))]
fn geometric_failure_counts8_scaled_avx512(
    draws: &[u64; 8],
    geometric_scales: &[f64; 8],
    multiply: bool,
) -> [u64; 8] {
    let mut failures = [0u64; 8];
    unsafe {
        amr_v3_geometric_failure_counts8_scaled_avx512(
            draws.as_ptr(),
            geometric_scales.as_ptr(),
            u64::from(multiply),
            failures.as_mut_ptr(),
        );
    }
    failures
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[inline]
pub(crate) fn cross_group_geometric_avx512_available() -> bool {
    std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512dq")
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[inline]
fn disruption_recurrence_avx512_available() -> bool {
    std::is_x86_feature_detected!("avx512f")
        && std::is_x86_feature_detected!("avx512dq")
        && std::is_x86_feature_detected!("avx512bw")
        && std::is_x86_feature_detected!("avx512vl")
}

#[cfg(not(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
)))]
#[inline]
pub(crate) fn cross_group_geometric_avx512_available() -> bool {
    false
}

#[inline]
fn unit_f64(draw: u64) -> f64 {
    ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

#[inline]
fn acquisition_stream_seed(
    seed: u64,
    timestep: u64,
    global_start: usize,
    bacteria_idx: usize,
    group: usize,
    domain: u64,
) -> u64 {
    splitmix64(
        seed ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ (global_start as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ (bacteria_idx as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
            ^ (group as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)
            ^ domain,
    )
}

#[inline]
fn person_event_stream(
    seed: u64,
    timestep: u64,
    global_person: usize,
    bacteria_idx: usize,
    domain: u64,
) -> u64 {
    splitmix64(
        seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
            ^ (global_person as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ (bacteria_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ domain,
    )
}

#[inline]
pub fn simulation_year(timestep: u64) -> f64 {
    1930.0 + timestep as f64 / 365.0
}

#[inline]
fn logistic(log_odds: f64) -> f64 {
    // Official v1 narrows the exponent to f32 before evaluating the locked
    // fast-math 0.1.1 approximation, then widens the result for the final
    // f64 division.  Keep that numerical law here: precise f64 exp changes
    // the acquisition surface even though the parameter inputs are equal.
    1.0 / (1.0 + fast_math::exp((-log_odds) as f32) as f64)
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[no_mangle]
unsafe extern "C" fn amr_v3_acquisition_fast_math_probabilities8(
    log_odds: *const f64,
    special_multiplier: f64,
    probabilities: *mut f64,
) {
    for lane in 0..8 {
        let probability =
            (logistic(unsafe { *log_odds.add(lane) }) * special_multiplier).clamp(0.0, 1.0);
        unsafe { *probabilities.add(lane) = probability };
    }
}

fn sanitation_log_odds(year: f64, in_hospital: bool) -> f64 {
    let anchors = if in_hospital {
        HOSPITAL_SANITATION_LOG_ODDS_ANCHORS
    } else {
        COMMUNITY_SANITATION_LOG_ODDS_ANCHORS
    };
    interpolate_piecewise_linear(year, anchors)
}

fn interpolate_piecewise_linear(year: f64, anchors: &[(f64, f64)]) -> f64 {
    if year <= anchors[0].0 {
        return anchors[0].1;
    }
    let last = anchors.len() - 1;
    if year >= anchors[last].0 {
        return anchors[last].1;
    }
    for pair in anchors.windows(2) {
        let (year0, value0) = pair[0];
        let (year1, value1) = pair[1];
        if year <= year1 {
            return value0 + (year - year0) / (year1 - year0) * (value1 - value0);
        }
    }
    anchors[last].1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn microbiome_acquisition_block_tracks_carriage_or_infection_episode() {
        let program = AcquisitionProgram::from_default_store();
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 63);
        let mut population = AcquisitionPopulation::new(
            0,
            vec![AcquisitionPersonContext::new(0, 0, false)],
            vec![0.0],
            program.bacteria_count(),
            &envelopes,
        );
        let bacteria = 0usize;
        let person = 0usize;

        assert!(!population
            .microbiome_acquisition_blocked
            .get(bacteria, person));
        population.set_infected(bacteria, person, true);
        assert!(population
            .microbiome_acquisition_blocked
            .get(bacteria, person));
        assert!(!population.has_microbiome(bacteria, person));

        population.set_microbiome(bacteria, person, true);
        population.set_infected(bacteria, person, false);
        assert!(population
            .microbiome_acquisition_blocked
            .get(bacteria, person));

        population.set_microbiome(bacteria, person, false);
        assert!(!population
            .microbiome_acquisition_blocked
            .get(bacteria, person));
    }

    // The acquisition-commit setter is `set_microbiome(.., true)` with the
    // pair's bit resolved once. From every presence × episode state of the
    // target, with live neighbours in the same and the adjacent word, both
    // leave identical presence, blocked and episode planes and identical
    // counts; the look-ahead hint changes nothing.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[test]
    fn acquired_setter_matches_set_microbiome_true_from_every_pair_state() {
        let program = AcquisitionProgram::from_default_store();
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 63);
        let people = 130usize;
        let build = || {
            AcquisitionPopulation::new(
                0,
                vec![AcquisitionPersonContext::new(0, 0, false); people],
                vec![0.0; people],
                program.bacteria_count(),
                &envelopes,
            )
        };
        let last_bacteria = program.bacteria_count() - 1;
        for (bacteria, person) in [(0usize, 0usize), (0, 63), (1, 64), (last_bacteria, 129)] {
            for present in [false, true] {
                for infected in [false, true] {
                    let mut addressed = build();
                    let mut resolved = build();
                    for population in [&mut addressed, &mut resolved] {
                        population.set_microbiome(bacteria, (person + 1) % people, true);
                        population.set_infected(bacteria, (person + 2) % people, true);
                        if present {
                            population.set_microbiome(bacteria, person, true);
                        }
                        if infected {
                            population.set_infected(bacteria, person, true);
                        }
                    }
                    addressed.set_microbiome(bacteria, person, true);
                    resolved.set_microbiome_acquired(bacteria, person);
                    resolved.prefetch_microbiome_commit(bacteria, person);
                    let case = format!(
                        "bacteria={bacteria} person={person} present={present} infected={infected}"
                    );
                    assert_eq!(
                        resolved.microbiome_present.words, addressed.microbiome_present.words,
                        "{case}"
                    );
                    assert_eq!(
                        resolved.microbiome_acquisition_blocked.words,
                        addressed.microbiome_acquisition_blocked.words,
                        "{case}"
                    );
                    assert_eq!(
                        resolved.infection_present.words, addressed.infection_present.words,
                        "{case}"
                    );
                    assert_eq!(
                        resolved.microbiome_counts, addressed.microbiome_counts,
                        "{case}"
                    );
                    assert!(resolved.has_microbiome(bacteria, person), "{case}");
                    assert!(
                        resolved
                            .microbiome_acquisition_blocked
                            .get(bacteria, person),
                        "{case}"
                    );
                    assert_eq!(resolved.is_infected(bacteria, person), infected, "{case}");
                    // The neighbour and the target, each counted exactly once.
                    assert_eq!(resolved.microbiome_counts[bacteria], 2, "{case}");
                    assert_eq!(resolved.microbiome_present.count_row(bacteria), 2, "{case}");
                }
            }
        }
    }

    #[test]
    fn acquisition_logistic_matches_current_v1_fast_math_surface() {
        let mut differs_from_precise_f64 = false;
        for log_odds in [-24.25, -20.0, -17.6, -12.5, -7.25, -1.0, 0.0, 1.0, 7.25] {
            let expected = 1.0 / (1.0 + fast_math::exp((-log_odds) as f32) as f64);
            assert_eq!(logistic(log_odds).to_bits(), expected.to_bits());
            differs_from_precise_f64 |=
                logistic(log_odds).to_bits() != (1.0 / (1.0 + (-log_odds).exp())).to_bits();
        }
        assert!(
            differs_from_precise_f64,
            "the fixture must reject restoration of the precise-f64 acquisition seam"
        );
    }

    fn infection_log_odds_without_cdiff_progression(
        program: &AcquisitionProgram,
        bacteria_idx: usize,
        context: AcquisitionPersonContext,
        vaccinated: bool,
        has_microbiome: bool,
        timestep: u64,
    ) -> f64 {
        let mut log_odds = program.base_log_odds(bacteria_idx, context.index())
            + sanitation_log_odds(simulation_year(timestep), context.in_hospital);
        if vaccinated {
            log_odds += program.vaccinated_log_odds_by_bacteria[bacteria_idx];
        }
        if has_microbiome {
            log_odds += program.microbiome_present_log_odds_by_bacteria[bacteria_idx];
        }
        if context.in_hospital {
            log_odds += program.hospital_log_odds_by_bacteria[bacteria_idx];
        }
        log_odds
    }

    fn infection_probability_without_cdiff_progression(
        program: &AcquisitionProgram,
        bacteria_idx: usize,
        context: AcquisitionPersonContext,
        vaccinated: bool,
        has_microbiome: bool,
        timestep: u64,
    ) -> f64 {
        let log_odds = infection_log_odds_without_cdiff_progression(
            program,
            bacteria_idx,
            context,
            vaccinated,
            has_microbiome,
            timestep,
        );
        (logistic(log_odds) * program.special_multiplier(bacteria_idx, simulation_year(timestep)))
            .clamp(0.0, 1.0)
    }

    #[test]
    fn cdiff_carrier_progression_law_bounds_and_nonapplicable_matrix() {
        let program = AcquisitionProgram::from_store(crate::config::reference_inputs_for_test());
        let cdiff = program
            .cdiff_bacteria_idx
            .expect("C. difficile must be named");
        assert_eq!(BACTERIA_LIST[cdiff], "clostridioides_difficile");
        assert_eq!(
            program
                .cdiff_carrier_progression_log_odds_per_disruption
                .to_bits(),
            0.25f64.to_bits()
        );
        assert_eq!(
            program.cdiff_carrier_progression_max_log_odds.to_bits(),
            1.0f64.to_bits()
        );
        let context = AcquisitionPersonContext::new(2, 4, true);
        let timestep = 25_550;
        let cases: [(f64, f64); 7] = [
            (-1.0, 0.0),
            (0.0, 0.0),
            (0.5, 0.125),
            (4.0, 1.0),
            (8.0, 1.0),
            (f64::INFINITY, 1.0),
            (f64::NAN, 0.0),
        ];
        let mut previous = 0.0;
        for (disruption, expected_delta) in cases {
            let delta = program.cdiff_carrier_progression_log_odds(cdiff, true, disruption);
            assert_eq!(delta.to_bits(), expected_delta.to_bits());
            assert!(delta.is_finite() && (0.0..=1.0).contains(&delta));
            if disruption.is_finite() && disruption >= 0.0 {
                assert!(delta >= previous);
                previous = delta;
            }
            let baseline = infection_probability_without_cdiff_progression(
                &program, cdiff, context, false, true, timestep,
            );
            let expected_log_odds = program.base_log_odds(cdiff, context.index())
                + sanitation_log_odds(simulation_year(timestep), true)
                + program.microbiome_present_log_odds_by_bacteria[cdiff]
                + expected_delta
                + program.hospital_log_odds_by_bacteria[cdiff];
            let expected = (logistic(expected_log_odds)
                * program.special_multiplier(cdiff, simulation_year(timestep)))
            .clamp(0.0, 1.0);
            let actual =
                program.infection_probability(cdiff, context, false, true, disruption, timestep);
            assert_eq!(actual.to_bits(), expected.to_bits());
            if expected_delta == 0.0 {
                assert_eq!(actual.to_bits(), baseline.to_bits());
            } else {
                assert!(actual > baseline);
            }
        }

        for bacteria_idx in 0..program.bacteria_count() {
            for carrier in [false, true] {
                for disruption in [-1.0, 0.0, 0.5, 4.0, 8.0] {
                    let actual = program.infection_probability(
                        bacteria_idx,
                        context,
                        true,
                        carrier,
                        disruption,
                        timestep,
                    );
                    let old = infection_probability_without_cdiff_progression(
                        &program,
                        bacteria_idx,
                        context,
                        true,
                        carrier,
                        timestep,
                    );
                    if bacteria_idx == cdiff && carrier && disruption > 0.0 {
                        assert!(actual >= old);
                    } else {
                        assert_eq!(actual.to_bits(), old.to_bits());
                    }
                }
            }
        }
    }

    #[test]
    fn cdiff_carrier_progression_configuration_identity_and_disable_controls() {
        let default_store = crate::config::reference_inputs_for_test();
        let default = AcquisitionProgram::from_store(default_store);
        assert!(
            !crate::config::PARAMETERS.contains_key("run_pathway_microbiome_disruption_multiplier")
        );

        let negative_store = default_store.with_numeric_overrides_for_test(&[
            ("cdiff_carrier_progression_log_odds_per_disruption", -0.25),
            ("cdiff_carrier_progression_max_log_odds", -1.0),
        ]);
        let disabled = AcquisitionProgram::from_store(&negative_store);
        assert_eq!(
            disabled
                .cdiff_carrier_progression_log_odds_per_disruption
                .to_bits(),
            0.0f64.to_bits()
        );
        assert_eq!(
            disabled.cdiff_carrier_progression_max_log_odds.to_bits(),
            0.0f64.to_bits()
        );
        assert_ne!(
            default.compiled_identity().sha256(),
            disabled.compiled_identity().sha256()
        );
        let cdiff = default.cdiff_bacteria_idx.unwrap();
        let context = AcquisitionPersonContext::new(0, 0, false);
        let disabled_actual =
            disabled.infection_probability(cdiff, context, false, true, 40.0, 25_550);
        let disabled_old = infection_probability_without_cdiff_progression(
            &disabled, cdiff, context, false, true, 25_550,
        );
        assert_eq!(disabled_actual.to_bits(), disabled_old.to_bits());
        assert_eq!(
            disabled
                .infection_envelope_probability(cdiff, context)
                .to_bits(),
            {
                let mut log_odds = disabled.base_log_odds(cdiff, context.index())
                    + MAX_SANITATION_LOG_ODDS
                    + disabled.vaccinated_log_odds_by_bacteria[cdiff].max(0.0)
                    + disabled.microbiome_present_log_odds_by_bacteria[cdiff].max(0.0);
                if context.in_hospital {
                    log_odds += disabled.hospital_log_odds_by_bacteria[cdiff];
                }
                (logistic(log_odds) * disabled.maximum_special_multiplier(cdiff))
                    .clamp(0.0, 1.0)
                    .to_bits()
            }
        );

        // A zero coefficient must preserve the complete production generation
        // behavior even when the cap remains configured. This covers the
        // envelope walk, candidate cadence, acceptance draw, events, and
        // expected-hazard report rather than only the pure probability helper.
        let mut zero_coefficient = default.clone();
        zero_coefficient.cdiff_carrier_progression_log_odds_per_disruption = 0.0;
        let mut fully_disabled = zero_coefficient.clone();
        fully_disabled.cdiff_carrier_progression_max_log_odds = 0.0;
        let zero_envelopes = AcquisitionEnvelopeTable::new(&zero_coefficient, 0.5, 64);
        let disabled_envelopes = AcquisitionEnvelopeTable::new(&fully_disabled, 0.5, 64);
        let contexts = (0..16)
            .map(|person| {
                AcquisitionPersonContext::new(
                    person % ACQUISITION_REGION_COUNT,
                    person % ACQUISITION_AGE_BUCKET_COUNT,
                    person % 3 == 0,
                )
            })
            .collect::<Vec<_>>();
        let disruption = (0..16)
            .map(|person| person as f64 * 0.5)
            .collect::<Vec<_>>();
        let mut population = AcquisitionPopulation::new(
            0,
            contexts,
            disruption,
            default.bacteria_count(),
            &zero_envelopes,
        );
        for person in 0..16 {
            population.set_microbiome(cdiff, person, person % 2 == 0);
        }
        let never_block = |_: u8, _: u32| false;
        let mut zero_events = Vec::new();
        let zero_report = population.generate_infection_events(
            &zero_coefficient,
            &zero_envelopes,
            25_550,
            0xF20D_15AB,
            &mut zero_events,
            &never_block,
            Some(cdiff),
        );
        let mut disabled_events = Vec::new();
        let disabled_report = population.generate_infection_events(
            &fully_disabled,
            &disabled_envelopes,
            25_550,
            0xF20D_15AB,
            &mut disabled_events,
            &never_block,
            Some(cdiff),
        );
        assert_eq!(
            zero_envelopes.infection_probability,
            disabled_envelopes.infection_probability
        );
        assert_eq!(
            zero_envelopes.infection_log_failure,
            disabled_envelopes.infection_log_failure
        );
        assert_eq!(zero_report, disabled_report);
        assert_eq!(zero_events, disabled_events);
    }

    #[test]
    fn f20_probability_surface_matches_independent_law() {
        use std::io::Write as _;

        let candidate = AcquisitionProgram::from_default_store();
        let mut baseline = candidate.clone();
        baseline.cdiff_carrier_progression_log_odds_per_disruption = 0.0;
        let cdiff = candidate.cdiff_bacteria_idx.unwrap();
        let timestep = 25_550u64;
        let disruptions = [
            ("negative", -1.0),
            ("zero", 0.0),
            ("below_cap", 0.5),
            ("at_cap", 4.0),
            ("above_cap", 8.0),
        ];
        let mut rows = Vec::new();
        for bacteria_idx in 0..candidate.bacteria_count() {
            for context_idx in 0..ACQUISITION_CONTEXT_COUNT {
                let context = context_from_index(context_idx);
                let baseline_envelope =
                    baseline.infection_envelope_probability(bacteria_idx, context);
                let candidate_envelope =
                    candidate.infection_envelope_probability(bacteria_idx, context);
                for vaccinated in [false, true] {
                    for carried in [false, true] {
                        for &(disruption_label, disruption) in &disruptions {
                            let baseline_probability = baseline.infection_probability(
                                bacteria_idx,
                                context,
                                vaccinated,
                                carried,
                                disruption,
                                timestep,
                            );
                            let candidate_probability = candidate.infection_probability(
                                bacteria_idx,
                                context,
                                vaccinated,
                                carried,
                                disruption,
                                timestep,
                            );
                            let expected_delta = if bacteria_idx == cdiff && carried {
                                (disruption.max(0.0)
                                    * candidate.cdiff_carrier_progression_log_odds_per_disruption)
                                    .min(candidate.cdiff_carrier_progression_max_log_odds)
                            } else {
                                0.0
                            };
                            let expected_log_odds = infection_log_odds_without_cdiff_progression(
                                &candidate,
                                bacteria_idx,
                                context,
                                vaccinated,
                                carried,
                                timestep,
                            ) + expected_delta;
                            let expected_probability = (logistic(expected_log_odds)
                                * candidate
                                    .special_multiplier(bacteria_idx, simulation_year(timestep)))
                            .clamp(0.0, 1.0);
                            assert_eq!(
                                candidate_probability.to_bits(),
                                expected_probability.to_bits()
                            );
                            assert!(candidate_probability <= candidate_envelope);
                            let applicable = bacteria_idx == cdiff && carried && disruption > 0.0;
                            if applicable {
                                assert!(candidate_probability > baseline_probability);
                            } else {
                                assert_eq!(
                                    candidate_probability.to_bits(),
                                    baseline_probability.to_bits()
                                );
                            }
                            rows.push((
                                bacteria_idx,
                                context_idx,
                                vaccinated,
                                carried,
                                disruption_label,
                                disruption,
                                applicable,
                                baseline_probability,
                                candidate_probability,
                                expected_probability,
                                baseline_envelope,
                                candidate_envelope,
                            ));
                        }
                    }
                }
            }
        }
        assert_eq!(
            rows.len(),
            candidate.bacteria_count() * ACQUISITION_CONTEXT_COUNT * 2 * 2 * disruptions.len()
        );

        if let Some(path) = std::env::var_os("AMR_F20_PROBABILITY_SURFACE_PATH") {
            let file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .unwrap();
            let mut output = std::io::BufWriter::new(file);
            writeln!(output, "bacteria_index,bacteria_name,context_index,vaccinated,carried,disruption_label,disruption,applicable,baseline_probability,baseline_bits,candidate_probability,candidate_bits,expected_candidate_probability,expected_bits,signed_difference,absolute_difference,baseline_envelope,candidate_envelope,proposal_envelope_changed,disposition").unwrap();
            for (
                bacteria_idx,
                context_idx,
                vaccinated,
                carried,
                disruption_label,
                disruption,
                applicable,
                baseline_probability,
                candidate_probability,
                expected_probability,
                baseline_envelope,
                candidate_envelope,
            ) in rows
            {
                let difference = candidate_probability - baseline_probability;
                writeln!(
                    output,
                    "{bacteria_idx},{},{context_idx},{},{},{disruption_label},{:.17e},{},{:.17e},{},{:.17e},{},{:.17e},{},{:.17e},{:.17e},{:.17e},{:.17e},{},{}",
                    BACTERIA_LIST[bacteria_idx],
                    u8::from(vaccinated),
                    u8::from(carried),
                    disruption,
                    u8::from(applicable),
                    baseline_probability,
                    baseline_probability.to_bits(),
                    candidate_probability,
                    candidate_probability.to_bits(),
                    expected_probability,
                    expected_probability.to_bits(),
                    difference,
                    difference.abs(),
                    baseline_envelope,
                    candidate_envelope,
                    u8::from(baseline_envelope.to_bits() != candidate_envelope.to_bits()),
                    if applicable {
                        "changed_applicable"
                    } else {
                        "unchanged_nonapplicable"
                    },
                )
                .unwrap();
            }
            output.flush().unwrap();
        }
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn native_acquisition_probability_bridge_matches_fast_math_bits() {
        for log_odds in [
            [-1_000.0, -24.25, -17.6, -12.5, -7.25, -1.0, 0.0, 1_000.0],
            [-31.0, -20.0, -9.0, -0.0, 0.25, 1.0, 7.25, 31.0],
        ] {
            for special_multiplier in [0.0, 0.375, 1.0, 1.75] {
                let mut actual = [f64::NAN; 8];
                unsafe {
                    amr_v3_acquisition_fast_math_probabilities8(
                        log_odds.as_ptr(),
                        special_multiplier,
                        actual.as_mut_ptr(),
                    );
                }
                for lane in 0..8 {
                    let expected = (logistic(log_odds[lane]) * special_multiplier).clamp(0.0, 1.0);
                    assert_eq!(
                        actual[lane].to_bits(),
                        expected.to_bits(),
                        "lane={lane} log_odds={} multiplier={special_multiplier}",
                        log_odds[lane]
                    );
                }
            }
        }
    }

    #[test]
    fn compiled_acquisition_program_has_no_retired_lineage_or_concentration_machinery() {
        // Structural guard for the upstream removals (8beadd2, ca9045c, 1f00053):
        // the compiled program must not carry S. aureus lineage enrichment, hospital
        // resistance concentration weighting, or the hospital microbiome R boost.
        let debug = format!("{:?}", AcquisitionProgram::from_default_store());
        for retired in ["lineage", "staph", "concentration", "hospital_microbiome"] {
            assert!(
                !debug.contains(retired),
                "compiled AcquisitionProgram still exposes retired machinery: {retired}"
            );
        }
    }

    #[test]
    fn acquisition_host_eligible_masks_match_science_program_and_store() {
        // The native postprocessor uses the acquisition program's copy of the
        // host eligibility masks. Check it against the science program and the
        // parameter store for every bacterium.
        use crate::engine_v3::science::V3ScientificProgram;

        let store = parameter_store();
        let science = V3ScientificProgram::from_default_store();
        let acquisition = AcquisitionProgram::from_default_store();
        assert_eq!(acquisition.bacteria_count(), BACTERIA_LIST.len());
        for bacteria in 0..BACTERIA_LIST.len() {
            assert_eq!(
                acquisition.host_eligible_mechanism_mask(bacteria),
                science.host_eligible_mechanism_mask(bacteria),
                "acquisition/science host-eligible mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                acquisition.host_eligible_mechanism_mask(bacteria),
                store.bacteria_mechanism_status.host_eligible_mask(bacteria),
                "acquisition/store host-eligible mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
        }
    }

    #[test]
    fn compiled_acquisition_controls_match_configured_inputs() {
        let store = parameter_store();
        let program = AcquisitionProgram::from_default_store();
        assert_eq!(
            program
                .cdiff_carrier_progression_log_odds_per_disruption
                .to_bits(),
            store
                .globals
                .cdiff_carrier_progression_log_odds_per_disruption
                .to_bits()
        );
        assert_eq!(
            program.cdiff_carrier_progression_max_log_odds.to_bits(),
            store
                .globals
                .cdiff_carrier_progression_max_log_odds
                .to_bits()
        );
        for (bacteria, expected) in store
            .bacteria
            .community_resistance_dilution_factor
            .iter()
            .enumerate()
        {
            assert_eq!(
                program.community_resistance_dilution(bacteria).to_bits(),
                expected.to_bits()
            );
        }
    }

    #[test]
    fn microbiome_inheritance_probability_uses_folded_tip_formula() {
        // Tip `carriage_profile_sampling_probability`: pathway multiplier x
        // counterfactual, diluted only for community acquisitions. The retired
        // per-bacterium hospital boost (8.0 for acinetobacter_baumannii in the
        // legacy default map) must have no effect.
        let store = parameter_store();
        let program = AcquisitionProgram::from_default_store();
        let acinetobacter = BACTERIA_LIST
            .iter()
            .position(|&bacteria| bacteria == "acinetobacter_baumannii")
            .expect("acinetobacter_baumannii should exist");
        let pathway = store.required_numeric(RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY);
        assert_eq!(
            program.microbiome_acquisition_sampling_multiplier.to_bits(),
            pathway.to_bits()
        );

        let hospitalized =
            program.microbiome_profile_inheritance_probability(acinetobacter, true, 0.2);
        assert_eq!(
            hospitalized.to_bits(),
            (pathway * 0.2f64).clamp(0.0, 1.0).to_bits(),
            "hospitalized probability must be pathway x counterfactual only"
        );
        assert_eq!(
            program
                .microbiome_profile_inheritance_probability(acinetobacter, true, 1.0)
                .to_bits(),
            pathway.clamp(0.0, 1.0).to_bits()
        );

        // No per-bacteria hospital axis may remain: every bacterium agrees.
        for bacteria in 0..BACTERIA_LIST.len() {
            assert_eq!(
                program
                    .microbiome_profile_inheritance_probability(bacteria, true, 0.2)
                    .to_bits(),
                hospitalized.to_bits(),
                "hospitalized probability must not depend on the bacterium: {}",
                BACTERIA_LIST[bacteria]
            );
        }

        let dilution = store.bacteria.community_resistance_dilution_factor[acinetobacter];
        assert_eq!(
            program
                .microbiome_profile_inheritance_probability(acinetobacter, false, 0.5)
                .to_bits(),
            (pathway * dilution * 0.5f64).clamp(0.0, 1.0).to_bits(),
            "community probability must apply only the source-mixture dilution"
        );
    }

    #[test]
    fn governed_v1_community_resistance_dilution_matches_production_consumers() {
        // Exact governed-v1 values in BACTERIA_LIST order. EQ-01 P2 (decision
        // D1) governs by the original team's current settings at upstream
        // 775ab76, adopted as a whole: the per-bacterium
        // `{bacteria}_community_human_reservoir_profile_probability` keys
        // (upstream rename of `{bacteria}_community_resistance_dilution_factor`
        // in eab8abe; every bacterium has an explicit key upstream). These
        // supersede the frozen 27 July `ed0243b4` snapshot values.
        const GOVERNED_DILUTION: [f64; 42] = [
            0.30, // acinetobacter_baumannii
            0.35, // citrobacter_spp.
            0.30, // enterobacter_spp.
            0.80, // enterococcus_faecalis
            0.80, // enterococcus_faecium
            0.75, // escherichia_coli
            0.45, // klebsiella_pneumoniae
            0.35, // morganella_spp.
            0.35, // proteus_spp.
            0.30, // serratia_spp.
            0.35, // p_stuartii
            0.30, // pseudomonas_aeruginosa
            0.30, // stenotrophomonas_maltophilia
            0.80, // staphylococcus_aureus
            0.50, // staphylococcus_epidermidis
            0.95, // streptococcus_pneumoniae
            0.95, // salmonella_enterica_serovar_typhi
            0.75, // salmonella_enterica_serovar_paratyphi_a
            0.30, // invasive_non-typhoidal_salmonella_spp.
            0.72, // shigella_spp.
            1.00, // neisseria_gonorrhoeae
            0.75, // streptococcus_pyogenes
            0.60, // streptococcus_agalactiae
            0.65, // haemophilus_influenzae
            1.00, // chlamydia_trachomatis
            1.00, // mycoplasma_genitalium
            0.30, // vibrio_cholerae
            1.00, // neisseria_meningitidis
            0.30, // listeria_monocytogenes
            0.30, // clostridioides_difficile
            0.65, // bacteroides_fragilis
            0.90, // campylobacter_jejuni
            0.30, // enterobacter_cloacae
            0.30, // yersinia_enterocolitica
            0.60, // moraxella_catarrhalis
            1.00, // treponema_pallidum
            1.00, // bordetella_pertussis
            1.00, // helicobacter_pylori
            1.00, // mdr_mycobacterium_tuberculosis
            1.00, // mycoplasma_pneumoniae
            0.30, // legionella_pneumophila
            0.30, // burkholderia_cepacia_complex
        ];

        let store = crate::config::reference_inputs_for_test();
        let program = AcquisitionProgram::from_store(store);
        assert_eq!(BACTERIA_LIST.len(), GOVERNED_DILUTION.len());
        assert_eq!(program.bacteria_count(), GOVERNED_DILUTION.len());

        for (bacteria, &expected) in GOVERNED_DILUTION.iter().enumerate() {
            assert_eq!(
                store.bacteria.community_resistance_dilution_factor[bacteria].to_bits(),
                expected.to_bits(),
                "parameter-store dilution differs from governed v1 for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                program.community_resistance_dilution(bacteria).to_bits(),
                expected.to_bits(),
                "compiled acquisition dilution differs from governed v1 for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                program
                    .infection_human_reservoir_probability(bacteria, false)
                    .to_bits(),
                expected.to_bits(),
                "community infection source gate differs for {}",
                BACTERIA_LIST[bacteria]
            );
            let expected_carriage =
                (program.microbiome_acquisition_sampling_multiplier * expected).clamp(0.0, 1.0);
            assert_eq!(
                program
                    .microbiome_profile_inheritance_probability(bacteria, false, 1.0)
                    .to_bits(),
                expected_carriage.to_bits(),
                "community carriage source gate differs for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                program
                    .infection_human_reservoir_probability(bacteria, true)
                    .to_bits(),
                1.0f64.to_bits(),
                "hospital infection source gate must remain undiluted for {}",
                BACTERIA_LIST[bacteria]
            );
        }
    }

    #[test]
    fn bit_matrix_counts_each_bacteria_row() {
        let mut matrix = BitMatrix::new(3, 130);
        for column in [0, 1, 63, 64, 129] {
            matrix.set(1, column, true);
        }
        matrix.set(2, 128, true);

        assert_eq!(matrix.count_row(0), 0);
        assert_eq!(matrix.count_row(1), 5);
        assert_eq!(matrix.count_row(2), 1);
    }

    #[test]
    fn ratchet_contract_preserves_switch_threshold_rpo_b_and_steps() {
        let mut program = AcquisitionProgram::from_default_store();
        let rpo_b = program.rpo_b_mechanism_idx;
        let other = (0..program.mechanism_reversion_rate.len())
            .find(|&mechanism| mechanism != rpo_b)
            .expect("a non-RpoB mechanism should exist");

        program.ratchet_enabled = true;
        program.mechanism_reversion_rate[other] = 0.0011;
        assert_eq!(program.ratchet_floor(other, 0.99), 0.0);
        program.mechanism_reversion_rate[other] = 0.001;
        assert_eq!(program.ratchet_floor(other, 0.09), 0.0);
        assert_eq!(program.ratchet_floor(other, 0.12), 0.10);
        assert_eq!(program.ratchet_floor(other, 0.23), 0.20);
        assert_eq!(program.ratchet_floor(other, 0.99), 0.50);

        program.mechanism_reversion_rate[rpo_b] = 1.0;
        assert_eq!(program.ratchet_floor(rpo_b, 0.23), 0.20);
        program.ratchet_enabled = false;
        assert_eq!(program.ratchet_floor(rpo_b, 0.99), 0.0);
    }

    #[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
    #[test]
    fn avx512_geometric_failure_counts_match_addressable_scalar_gaps() {
        if !std::is_x86_feature_detected!("avx512f") || !std::is_x86_feature_detected!("avx512dq") {
            return;
        }
        let probabilities = [1.0e-300, 1.0e-20, 0.001, 0.01, 0.05, 0.1, 0.5];
        let mut draws = [0u64; 8];
        let mut state = 0xA409_3822_299F_31D0u64;
        for probability in probabilities {
            let log_failure = log_failure(probability);
            let log_failures = [log_failure; 8];
            for _ in 0..131_072 {
                for draw in &mut draws {
                    state = splitmix64(state);
                    *draw = state;
                }
                let vector = geometric_failure_counts8_avx512(&draws, &log_failures);
                for lane in 0..8 {
                    let scalar = failure_count(draws[lane], probability, log_failure) as u64;
                    assert!(
                        vector[lane] == scalar
                            || (vector[lane] > u64::from(u32::MAX) && scalar > u64::from(u32::MAX)),
                        "probability={probability:e} draw={} vector={} scalar={scalar}",
                        draws[lane],
                        vector[lane],
                    );
                }
            }
        }
    }

    #[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
    #[test]
    fn avx512_compiled_geometric_scales_match_legacy_division() {
        if !std::is_x86_feature_detected!("avx512f") || !std::is_x86_feature_detected!("avx512dq") {
            return;
        }
        let probabilities = [
            1.0e-20, 1.0e-9, 1.0e-6, 0.001, 0.01, 0.05, 0.1, 0.5, 0.9, 1.0,
        ];
        let mut draws = [0u64; 8];
        let mut state = 0x1319_8A2E_0370_7344u64;
        for probability in probabilities {
            let log_failure = log_failure(probability);
            let logs = [log_failure; 8];
            let reciprocals = [log_failure.recip(); 8];
            for _ in 0..131_072 {
                for draw in &mut draws {
                    state = splitmix64(state);
                    *draw = state;
                }
                let legacy = geometric_failure_counts8_avx512(&draws, &logs);
                let compiled = geometric_failure_counts8_scaled_avx512(&draws, &logs, false);
                let reciprocal =
                    geometric_failure_counts8_scaled_avx512(&draws, &reciprocals, true);
                assert_eq!(compiled, legacy);
                for lane in 0..8 {
                    assert!(
                        reciprocal[lane] == legacy[lane]
                            || reciprocal[lane].abs_diff(legacy[lane]) <= 1
                            || (reciprocal[lane] > u64::from(u32::MAX)
                                && legacy[lane] > u64::from(u32::MAX)),
                        "probability={probability:e} draw={} reciprocal={} legacy={}",
                        draws[lane],
                        reciprocal[lane],
                        legacy[lane],
                    );
                }
            }

            if probability >= 1.0 {
                continue;
            }
            let unit_denominator = (1u64 << 53) as f64 + 1.0;
            for gap in [1u64, 2, 3, 7, 31, 255, 4_095, 65_535] {
                let boundary_numerator = ((gap as f64 * log_failure).exp() * unit_denominator)
                    .round()
                    .clamp(1.0, (1u64 << 53) as f64)
                    as i64;
                for (lane, delta) in (-3i64..=4).enumerate() {
                    let numerator = (boundary_numerator + delta).clamp(1, 1i64 << 53) as u64;
                    draws[lane] = (numerator - 1) << 11;
                }
                let legacy = geometric_failure_counts8_avx512(&draws, &logs);
                let reciprocal =
                    geometric_failure_counts8_scaled_avx512(&draws, &reciprocals, true);
                for lane in 0..8 {
                    assert!(
                        reciprocal[lane] == legacy[lane]
                            || reciprocal[lane].abs_diff(legacy[lane]) <= 1
                            || (reciprocal[lane] > u64::from(u32::MAX)
                                && legacy[lane] > u64::from(u32::MAX)),
                        "boundary probability={probability:e} gap={gap} draw={} reciprocal={} legacy={}",
                        draws[lane],
                        reciprocal[lane],
                        legacy[lane],
                    );
                }
            }
        }
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn native_baseline_clearance_prefilter_matches_scalar_transaction_order() {
        if !cross_group_geometric_avx512_available() {
            return;
        }

        let people = 97usize;
        let global_start = 1_000u64;
        let seed = 0xBA5E_11AE_D15C_A11Eu64;
        let timestep = 25_731u64;
        let bacteria = 7u32;
        let probability = 0.413_75f64;
        let mut activity_locators = vec![0u32; people];
        let mut current_drug_masks = vec![0u64; people];
        let mut acquisition_on_drug_words = vec![0u64; people.div_ceil(64)];
        for person in 0..people {
            if person % 3 == 0 || person % 11 == 0 {
                activity_locators[person] = (person as u32 + 1) | (1 << 24);
            }
            if person % 5 == 0 || person % 13 == 0 {
                current_drug_masks[person] = 1u64 << (person % 42);
            }
            if person % 7 == 0 || person % 17 == 0 {
                acquisition_on_drug_words[person / 64] |= 1u64 << (person % 64);
            }
        }

        let original_streams = (0..257u64)
            .map(|index| splitmix64(index ^ 0xA409_3822_299F_31D0))
            .collect::<Vec<_>>();
        let original_payloads = (0..original_streams.len())
            .map(|index| ((index * 37 + 19) % people) as u64)
            .collect::<Vec<_>>();
        let mut expected_streams = Vec::new();
        let mut expected_payloads = Vec::new();
        let mut expected_stats = [0u64; NATIVE_BASELINE_CLEARANCE_STAT_COUNT];
        let mut expected_placeholder_checksum = 0x510E_527F_ADE6_82D1u64;
        let mut expected_full_checksum = expected_placeholder_checksum;
        let mut expected_operation_count = 0u64;
        let probability_bits = probability.to_bits();

        for (&stream, &payload) in original_streams.iter().zip(&original_payloads) {
            let person = payload as usize;
            let draw = splitmix64(
                seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (global_start + person as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ u64::from(bacteria).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0x3C6E_F372_FE94_F82B,
            );
            let treated = activity_locators[person] != 0;
            let cleared = unit_f64(draw) < probability;
            let checksum_term =
                probability_bits ^ draw.rotate_right((bacteria as usize % 63) as u32);
            expected_placeholder_checksum =
                expected_placeholder_checksum.rotate_left(11) ^ checksum_term;
            expected_full_checksum = expected_full_checksum.rotate_left(11) ^ checksum_term;
            expected_operation_count += 1;
            expected_stats[0] += u64::from(treated);
            expected_stats[1] += u64::from(cleared);
            expected_stats[2] += u64::from(treated && cleared);
            expected_stats[3] += u64::from(cleared && current_drug_masks[person] != 0);
            expected_stats[4] += (acquisition_on_drug_words[person / 64] >> (person % 64)) & 1;
            if cleared {
                continue;
            }

            let metadata = if treated {
                let metadata = ACQUISITION_EVENT_TREATED
                    | (expected_operation_count as u8 & ACQUISITION_EVENT_CHECKSUM_POSITION_MASK);
                expected_placeholder_checksum = expected_placeholder_checksum.rotate_left(11);
                let exact_term = splitmix64(stream ^ 0x082E_FA98_EC4E_6C89);
                expected_full_checksum = expected_full_checksum.rotate_left(11) ^ exact_term;
                expected_operation_count += 1;
                metadata
            } else {
                0
            };
            expected_streams.push(stream);
            expected_payloads.push((person as u64) | (u64::from(metadata) << 32));
        }

        let mut streams = original_streams;
        let mut payloads = original_payloads;
        let mut checksum = 0x510E_527F_ADE6_82D1u64;
        let mut operation_count = 0u64;
        let mut stats = [0u64; NATIVE_BASELINE_CLEARANCE_STAT_COUNT];
        let survivors = unsafe {
            amr_v3_prefilter_acquisition_baseline_clearance_avx512(
                streams.as_mut_ptr(),
                payloads.as_mut_ptr(),
                streams.len(),
                activity_locators.as_ptr(),
                current_drug_masks.as_ptr(),
                acquisition_on_drug_words.as_ptr(),
                global_start,
                seed,
                timestep,
                bacteria,
                probability,
                &mut checksum,
                &mut operation_count,
                stats.as_mut_ptr(),
            )
        };

        assert_eq!(survivors, expected_streams.len());
        assert_eq!(&streams[..survivors], expected_streams);
        assert_eq!(&payloads[..survivors], expected_payloads);
        assert_eq!(stats, expected_stats);
        assert_eq!(checksum, expected_placeholder_checksum);
        assert_eq!(operation_count, expected_operation_count);

        let mut reconstructed_checksum = checksum;
        for (&stream, &payload) in streams[..survivors].iter().zip(&payloads[..survivors]) {
            let metadata = (payload >> 32) as u8;
            if metadata & ACQUISITION_EVENT_TREATED == 0 {
                continue;
            }
            let remaining = operation_count.wrapping_sub(1).wrapping_sub(u64::from(
                metadata & ACQUISITION_EVENT_CHECKSUM_POSITION_MASK,
            )) & 63;
            let exact_term = splitmix64(stream ^ 0x082E_FA98_EC4E_6C89);
            reconstructed_checksum ^= exact_term.rotate_left(((11 * remaining) & 63) as u32);
        }
        assert_eq!(reconstructed_checksum, expected_full_checksum);
    }

    #[cfg(all(
        feature = "native-c-kernels",
        feature = "v3-native-full-acquisition-evaluation",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn native_full_acquisition_evaluation_matches_scalar_transaction_order() {
        use crate::engine_v3::treatment::TreatmentActivityExposure;

        if !cross_group_geometric_avx512_available() {
            return;
        }

        const PEOPLE: usize = 53;
        const BACTERIA_COUNT: usize = 3;
        const BACTERIA: usize = 1;
        const DRUG_COUNT: usize = 4;
        const REGION_COUNT: usize = 2;
        const AGE_BUCKET_COUNT: usize = 2;
        const CONTEXT_COUNT: usize = REGION_COUNT * 2 * AGE_BUCKET_COUNT;
        const DISRUPTION_TIER_COUNT: usize = 4;
        const PROFILE_ROW_CAPACITY: usize = 4;

        let global_start = 2_000u64;
        let seed = 0xBA5E_11AE_D15C_A11Eu64;
        let timestep = 25_731u64;
        let baseline_probability = 0.1375f64;
        let inheritance_probability_community = 0.61f64;
        let inheritance_probability_hospital = 0.83f64;
        let clearance_base_log_odds = -2.15f64;
        let clearance_duration_effect = -0.35f64;
        let antibiotic_log_odds_per_unit_activity = 1.2f64;
        let max_resistance_level = 5.0f64;
        let known_mechanism_mask = 0x3Fu64;
        // Host-eligible subset of the known mechanisms: bit 0 is known but not
        // host-eligible for this fixture bacterium, so the resolved masks must
        // drop it on both the native and scalar-oracle sides.
        let host_eligible_mask = 0x3Eu64;

        let mut activity_exposures = Vec::new();
        let mut activity_locators = vec![0u32; PEOPLE];
        for (person, locator) in activity_locators.iter_mut().enumerate() {
            if person % 6 == 0 {
                continue;
            }
            let exposure_count = person % 5 + 1;
            let exposure_start = activity_exposures.len();
            for exposure in 0..exposure_count {
                activity_exposures.push(TreatmentActivityExposure {
                    level: if (person + exposure) % 11 == 0 {
                        0.05
                    } else {
                        0.35 + 0.17 * ((person + exposure) % 6) as f64
                    },
                    drug: ((person + exposure * 3) % DRUG_COUNT) as u64,
                });
            }
            *locator = (exposure_start as u32) | ((exposure_count as u32) << 24);
        }

        let mut current_drug_masks = vec![0u64; PEOPLE];
        let mut acquisition_on_drug_words = vec![0u64; PEOPLE.div_ceil(64)];
        for person in 0..PEOPLE {
            if person % 3 == 1 {
                current_drug_masks[person] = 1u64 << (person % DRUG_COUNT);
            }
            if person % 5 == 2 {
                acquisition_on_drug_words[person / 64] |= 1u64 << (person % 64);
            }
        }

        let profile_slot_count = REGION_COUNT * 2 * BACTERIA_COUNT;
        let mut profile_lengths = vec![0usize; profile_slot_count];
        let mut profile_masks = vec![0u64; profile_slot_count * PROFILE_ROW_CAPACITY];
        for slot in 0..profile_slot_count {
            let length = if slot % 5 == 0 {
                0
            } else {
                1 + slot % PROFILE_ROW_CAPACITY
            };
            profile_lengths[slot] = length;
            for profile in 0..length {
                profile_masks[slot * PROFILE_ROW_CAPACITY + profile] = splitmix64(
                    0x243F_6A88_85A3_08D3u64
                        ^ (slot as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                        ^ profile as u64,
                ) & known_mechanism_mask;
            }
        }

        let pair_potency_row = [1.25f64, 0.8, 1.6, 0.45];
        let resistance_selectors = [0b000111u64, 0b011000, 0b100001, 0b000010];
        let mut resistance_offsets = [0u32; DRUG_COUNT];
        let mut resistance_values = Vec::new();
        for (drug, &selector) in resistance_selectors.iter().enumerate() {
            resistance_offsets[drug] = resistance_values.len() as u32;
            let entries = 1usize << selector.count_ones();
            for compact in 0..entries {
                resistance_values.push(compact as f64 / entries.saturating_sub(1).max(1) as f64);
            }
        }

        let disruption = (0..PEOPLE)
            .map(|person| 0.1 * (person % DISRUPTION_TIER_COUNT) as f64)
            .collect::<Vec<_>>();
        let base_microbiome_log_odds_by_context = (0..CONTEXT_COUNT)
            .map(|context| -4.0 + 0.1 * context as f64)
            .collect::<Vec<_>>();
        let group_count = CONTEXT_COUNT * DISRUPTION_TIER_COUNT;
        let mut group_bounds = vec![0.0f64; group_count * 3];
        for group in 0..group_count {
            group_bounds[group * 3 + 1] = 1.0;
            group_bounds[group * 3 + 2] = 1.0;
        }

        let original_streams = (0..257u64)
            .map(|index| splitmix64(index ^ 0xA409_3822_299F_31D0))
            .collect::<Vec<_>>();
        let original_payloads = (0..original_streams.len())
            .map(|index| {
                let person = (index * 37 + 19) % PEOPLE;
                let context = index % CONTEXT_COUNT;
                let group = context * DISRUPTION_TIER_COUNT + (person % DISRUPTION_TIER_COUNT);
                person as u64 | ((group as u64) << 32)
            })
            .collect::<Vec<_>>();

        let pext = |value: u64, mut selector: u64| {
            let mut compact = 0usize;
            let mut output_bit = 1usize;
            while selector != 0 {
                let source_bit = selector & selector.wrapping_neg();
                if value & source_bit != 0 {
                    compact |= output_bit;
                }
                selector &= selector - 1;
                output_bit <<= 1;
            }
            compact
        };
        let bounded_index =
            |draw: u64, length: usize| ((draw as u128 * length as u128) >> 64) as usize;

        let mut expected_streams = Vec::new();
        let mut expected_payloads = Vec::new();
        let mut expected_masks = Vec::new();
        let mut expected_operation_count = 0u64;
        let mut expected_stats = [0u64; NATIVE_BASELINE_CLEARANCE_STAT_COUNT];
        let mut sampled_profiles_carrying_invalid_bit = 0u64;
        for (&stream, &payload) in original_streams.iter().zip(&original_payloads) {
            let person = payload as u32 as usize;
            let group = ((payload >> 32) & ((1u64 << 30) - 1)) as usize;
            let context = group / DISRUPTION_TIER_COUNT;
            let hospital = context >= REGION_COUNT * AGE_BUCKET_COUNT;
            let treated = activity_locators[person] != 0;
            let clearance_draw = splitmix64(
                seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (global_start + person as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ (BACTERIA as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0x3C6E_F372_FE94_F82B,
            );
            expected_operation_count += 1;
            let checksum_position = expected_operation_count as u8 & 63;
            let baseline_cleared = unit_f64(clearance_draw) < baseline_probability;

            expected_stats[0] += 1;
            expected_stats[1] += u64::from(treated);
            expected_stats[2] += u64::from(baseline_cleared);
            expected_stats[3] += u64::from(treated && baseline_cleared);
            expected_stats[4] += u64::from(baseline_cleared && current_drug_masks[person] != 0);
            expected_stats[5] += (acquisition_on_drug_words[person / 64] >> (person % 64)) & 1;
            if baseline_cleared {
                continue;
            }

            let inheritance_probability = if hospital {
                inheritance_probability_hospital
            } else {
                inheritance_probability_community
            };
            let mut mask = 0u64;
            if unit_f64(splitmix64(stream ^ 0xA409_3822_299F_31D0)) < inheritance_probability {
                let region = (context / AGE_BUCKET_COUNT) % REGION_COUNT;
                let mut slot = ((region * 2 + usize::from(hospital)) * BACTERIA_COUNT) + BACTERIA;
                let mut sample_draw = splitmix64(stream ^ 0x082E_FA98_EC4E_6C89);
                let mut profile_count = profile_lengths[slot];
                if profile_count == 0 {
                    slot = ((region * 2 + usize::from(!hospital)) * BACTERIA_COUNT) + BACTERIA;
                    sample_draw = sample_draw.rotate_left(29);
                    profile_count = profile_lengths[slot];
                }
                if profile_count != 0 {
                    let profile = bounded_index(sample_draw, profile_count);
                    let raw_mask =
                        profile_masks[slot * PROFILE_ROW_CAPACITY + profile] & known_mechanism_mask;
                    sampled_profiles_carrying_invalid_bit += u64::from(raw_mask & 1 != 0);
                    mask = raw_mask & host_eligible_mask;
                }
            }

            let mut treatment_cleared = false;
            if treated {
                let locator = activity_locators[person];
                let exposure_start = (locator & 0x00FF_FFFF) as usize;
                let exposure_count = (locator >> 24) as usize;
                let mut antibiotic_log_odds = 0.0f64;
                for exposure in &activity_exposures[exposure_start..exposure_start + exposure_count]
                {
                    if exposure.level <= 0.1 {
                        continue;
                    }
                    let drug = exposure.drug as usize;
                    let selected = mask & resistance_selectors[drug];
                    let normalized_resistance = if selected == 0 {
                        0.0
                    } else {
                        let resistance = resistance_values[resistance_offsets[drug] as usize
                            + pext(selected, resistance_selectors[drug])]
                            * max_resistance_level;
                        (resistance / max_resistance_level).clamp(0.0, 1.0)
                    };
                    let activity =
                        (pair_potency_row[drug] * exposure.level * (1.0 - normalized_resistance))
                            .max(0.0);
                    if activity > 0.1 {
                        antibiotic_log_odds += activity * antibiotic_log_odds_per_unit_activity;
                    }
                }
                let treatment_probability = if antibiotic_log_odds == 0.0 {
                    baseline_probability
                } else {
                    let mut log_odds = clearance_base_log_odds + antibiotic_log_odds;
                    log_odds += clearance_duration_effect;
                    (1.0 / (1.0 + (-log_odds).exp())).clamp(0.0, 1.0)
                };
                expected_operation_count += 1;
                treatment_cleared = unit_f64(clearance_draw) < treatment_probability;
                expected_stats[2] += u64::from(treatment_cleared);
                expected_stats[6] += u64::from(treatment_cleared);
                expected_stats[4] +=
                    u64::from(treatment_cleared && current_drug_masks[person] != 0);
            }
            if treatment_cleared {
                continue;
            }

            let metadata = if treated {
                0x80u64 | u64::from(checksum_position)
            } else {
                0
            };
            expected_streams.push(stream);
            expected_payloads.push(person as u64 | (metadata << 32) | ((context as u64) << 40));
            expected_masks.push(mask);
        }
        expected_stats[7] = expected_streams.len() as u64;

        let mut streams = original_streams.clone();
        let mut payloads = original_payloads.clone();
        let mut output_masks = vec![u64::MAX; streams.len()];
        let mut checksum = 0x510E_527F_ADE6_82D1u64;
        let mut operation_count = 0u64;
        let mut stats = [0u64; NATIVE_BASELINE_CLEARANCE_STAT_COUNT];
        let mut config = NativeAcquisitionPostprocessConfig {
            base_microbiome_log_odds_by_context: base_microbiome_log_odds_by_context.as_ptr(),
            disruption: disruption.as_ptr(),
            activity_locators: activity_locators.as_ptr(),
            current_drug_masks: current_drug_masks.as_ptr(),
            acquisition_on_drug_words: acquisition_on_drug_words.as_ptr(),
            profile_lengths: profile_lengths.as_ptr(),
            profile_masks: profile_masks.as_ptr(),
            activity_exposures: activity_exposures.as_ptr().cast::<u8>(),
            pair_potency_row: pair_potency_row.as_ptr(),
            resistance_selectors: resistance_selectors.as_ptr(),
            resistance_offsets: resistance_offsets.as_ptr(),
            resistance_values: resistance_values.as_ptr(),
            output_masks: output_masks.as_mut_ptr(),
            checksum: &mut checksum,
            checksum_operation_count: &mut operation_count,
            stats: stats.as_mut_ptr(),
            seed,
            timestep,
            disruption_tier_count: DISRUPTION_TIER_COUNT,
            hospital_context_start: REGION_COUNT * AGE_BUCKET_COUNT,
            bacteria: BACTERIA as u64,
            profile_row_capacity: PROFILE_ROW_CAPACITY,
            profile_bacteria_count: BACTERIA_COUNT,
            profile_region_count: REGION_COUNT,
            profile_age_bucket_count: AGE_BUCKET_COUNT,
            activity_exposure_count: activity_exposures.len(),
            drug_count: DRUG_COUNT,
            resistance_value_count: resistance_values.len(),
            sanitation_community: 0.0,
            sanitation_hospital: 0.0,
            vaccinated_log_odds: 0.0,
            hospital_log_odds: 0.0,
            special_multiplier: 1.0,
            clearance_probability: baseline_probability,
            inheritance_probability_community,
            inheritance_probability_hospital,
            clearance_base_log_odds,
            clearance_duration_effect,
            antibiotic_log_odds_per_unit_activity,
            max_resistance_level,
            known_mechanism_mask,
            host_eligible_mask,
            prepared_person_state: 0,
            full_evaluation: 1,
            diagnostic_checksum: 1,
            retain_baseline_cleared_for_observation: 0,
        };
        let survivors = unsafe {
            amr_v3_postprocess_acquisition_candidates_avx512(
                streams.as_mut_ptr(),
                payloads.as_mut_ptr(),
                streams.len(),
                group_bounds.as_ptr(),
                global_start,
                &mut config,
            )
        };

        assert_eq!(survivors, expected_streams.len());
        assert_eq!(&streams[..survivors], expected_streams);
        assert_eq!(&payloads[..survivors], expected_payloads);
        assert_eq!(&output_masks[..survivors], expected_masks);
        assert_eq!(stats, expected_stats);
        assert_eq!(operation_count, expected_operation_count);
        assert!(stats[1] > 0);
        assert!(stats[3] > 0);
        assert!(stats[6] > 0);
        assert!(expected_masks.iter().any(|&mask| mask != 0));
        // Load-bearing fixture proof: at least one sampled source profile
        // reaching this route carries the known-but-host-ineligible bit 0
        // before the host mask removes it (otherwise the host-eligible AND is
        // exercised vacuously), and no expected output mask may retain it.
        assert!(
            sampled_profiles_carrying_invalid_bit > 0,
            "fixture must sample at least one source profile carrying the host-ineligible bit"
        );
        assert!(
            expected_masks.iter().all(|&mask| mask & 1 == 0),
            "no resolved mask may retain the host-ineligible bit"
        );

        streams.clone_from(&original_streams);
        payloads.clone_from(&original_payloads);
        output_masks.fill(u64::MAX);
        checksum = 0x510E_527F_ADE6_82D1;
        operation_count = u64::MAX;
        stats.fill(0);
        config.output_masks = output_masks.as_mut_ptr();
        config.checksum = &mut checksum;
        config.checksum_operation_count = &mut operation_count;
        config.stats = stats.as_mut_ptr();
        config.diagnostic_checksum = 0;
        let survivors_without_checksum = unsafe {
            amr_v3_postprocess_acquisition_candidates_avx512(
                streams.as_mut_ptr(),
                payloads.as_mut_ptr(),
                streams.len(),
                group_bounds.as_ptr(),
                global_start,
                &mut config,
            )
        };
        let expected_payloads_without_checksum = expected_payloads
            .iter()
            .map(|payload| payload & !(0x3Fu64 << 32))
            .collect::<Vec<_>>();
        assert_eq!(survivors_without_checksum, expected_streams.len());
        assert_eq!(&streams[..survivors_without_checksum], expected_streams);
        assert_eq!(
            &payloads[..survivors_without_checksum],
            expected_payloads_without_checksum
        );
        assert_eq!(&output_masks[..survivors_without_checksum], expected_masks);
        assert_eq!(stats, expected_stats);
        assert_eq!(checksum, 0);
        assert_eq!(operation_count, 0);

        config.retain_baseline_cleared_for_observation = 1;
        let incompatible = unsafe {
            amr_v3_postprocess_acquisition_candidates_avx512(
                streams.as_mut_ptr(),
                payloads.as_mut_ptr(),
                streams.len(),
                group_bounds.as_ptr(),
                global_start,
                &mut config,
            )
        };
        assert_eq!(
            incompatible,
            usize::MAX,
            "observation retention must reject the native full-evaluation route"
        );
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn native_postprocess_observation_retains_exact_accepted_preclearance_order() {
        if !cross_group_geometric_avx512_available() {
            return;
        }

        const PEOPLE: usize = 48;
        const BACTERIA: usize = 3;
        const INITIAL_CHECKSUM: u64 = 0x510E_527F_ADE6_82D1;
        let global_start = 2_000u64;
        let seed = 0xBA5E_11AE_D15C_A11Eu64;
        let timestep = 25_731u64;
        let clearance_probability = 0.5f64;
        let base_microbiome_log_odds_by_context = [-1_000.0f64, 1_000.0];
        let disruption = [0.0f64; PEOPLE];
        let activity_locators = (0..PEOPLE)
            .map(|person| u32::from(person % 2 == 0))
            .collect::<Vec<_>>();
        let current_drug_masks = (0..PEOPLE)
            .map(|person| u64::from(person % 5 == 0))
            .collect::<Vec<_>>();
        let mut acquisition_on_drug_words = vec![0u64; PEOPLE.div_ceil(64)];
        for person in (0..PEOPLE).filter(|person| person % 7 == 0) {
            acquisition_on_drug_words[person / 64] |= 1u64 << (person % 64);
        }
        let group_bounds = [0.0f64, 1.0, 1.0, 0.0, 1.0, 1.0];
        let original_streams = (0..PEOPLE as u64)
            .map(|index| splitmix64(index ^ 0xA409_3822_299F_31D0))
            .collect::<Vec<_>>();
        let original_payloads = (0..PEOPLE)
            .map(|person| {
                let (context, correction) = match person % 3 {
                    0 => (person % 2, false),
                    1 => (1, true),
                    _ => (0, true),
                };
                let group = context as u64 | (u64::from(correction) << 31);
                person as u64 | (group << 32)
            })
            .collect::<Vec<_>>();

        let mut expected_survivor_streams = Vec::new();
        let mut expected_survivor_payloads = Vec::new();
        let mut expected_observation_streams = Vec::new();
        let mut expected_observation_payloads = Vec::new();
        let mut expected_stats = [0u64; NATIVE_BASELINE_CLEARANCE_STAT_COUNT];
        let mut expected_checksum = INITIAL_CHECKSUM;
        let mut expected_operation_count = 0u64;
        for (&stream, &payload) in original_streams.iter().zip(&original_payloads) {
            let person = payload as u32 as usize;
            let raw_group = (payload >> 32) as u32;
            let context = usize::try_from(raw_group & NATIVE_ACQUISITION_GROUP_MASK).unwrap();
            let correction = raw_group & NATIVE_ACQUISITION_CORRECTION_BIT != 0;
            let accepted = !correction || context == 1;
            if !accepted {
                continue;
            }
            let treated = activity_locators[person] != 0;
            let draw = splitmix64(
                seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (global_start + person as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ (BACTERIA as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0x3C6E_F372_FE94_F82B,
            );
            let baseline_cleared = unit_f64(draw) < clearance_probability;
            let checksum_term =
                clearance_probability.to_bits() ^ draw.rotate_right((BACTERIA % 63) as u32);
            expected_checksum = expected_checksum.rotate_left(11) ^ checksum_term;
            expected_operation_count += 1;

            expected_stats[0] += 1;
            expected_stats[1] += u64::from(treated);
            expected_stats[2] += u64::from(baseline_cleared);
            expected_stats[3] += u64::from(treated && baseline_cleared);
            expected_stats[4] += u64::from(baseline_cleared && current_drug_masks[person] != 0);
            expected_stats[5] += (acquisition_on_drug_words[person / 64] >> (person % 64)) & 1;

            let metadata = if treated && !baseline_cleared {
                let metadata = ACQUISITION_EVENT_TREATED
                    | (expected_operation_count as u8 & ACQUISITION_EVENT_CHECKSUM_POSITION_MASK);
                expected_checksum = expected_checksum.rotate_left(11);
                expected_operation_count += 1;
                metadata
            } else {
                0
            };
            let output_payload =
                person as u64 | (u64::from(metadata) << 32) | ((context as u64) << 40);
            expected_observation_streams.push(stream);
            expected_observation_payloads
                .push(output_payload | (u64::from(baseline_cleared) << 48));
            if !baseline_cleared {
                expected_survivor_streams.push(stream);
                expected_survivor_payloads.push(output_payload);
            }
        }
        expected_stats[7] = expected_survivor_streams.len() as u64;
        assert!(expected_observation_streams.len() < original_streams.len());
        assert!(expected_survivor_streams.len() < expected_observation_streams.len());

        let run = |retain_baseline_cleared_for_observation: u64| {
            let mut streams = original_streams.clone();
            let mut payloads = original_payloads.clone();
            let mut checksum = INITIAL_CHECKSUM;
            let mut operation_count = 0u64;
            let mut stats = [u64::MAX; NATIVE_BASELINE_CLEARANCE_STAT_COUNT];
            let mut config = NativeAcquisitionPostprocessConfig {
                base_microbiome_log_odds_by_context: base_microbiome_log_odds_by_context.as_ptr(),
                disruption: disruption.as_ptr(),
                activity_locators: activity_locators.as_ptr(),
                current_drug_masks: current_drug_masks.as_ptr(),
                acquisition_on_drug_words: acquisition_on_drug_words.as_ptr(),
                profile_lengths: std::ptr::null(),
                profile_masks: std::ptr::null(),
                activity_exposures: std::ptr::null(),
                pair_potency_row: std::ptr::null(),
                resistance_selectors: std::ptr::null(),
                resistance_offsets: std::ptr::null(),
                resistance_values: std::ptr::null(),
                output_masks: std::ptr::null_mut(),
                checksum: &mut checksum,
                checksum_operation_count: &mut operation_count,
                stats: stats.as_mut_ptr(),
                seed,
                timestep,
                disruption_tier_count: 1,
                hospital_context_start: 1,
                bacteria: BACTERIA as u64,
                profile_row_capacity: 0,
                profile_bacteria_count: 0,
                profile_region_count: 0,
                profile_age_bucket_count: 0,
                activity_exposure_count: 0,
                drug_count: 0,
                resistance_value_count: 0,
                sanitation_community: 0.0,
                sanitation_hospital: 0.0,
                vaccinated_log_odds: 0.0,
                hospital_log_odds: 0.0,
                special_multiplier: 1.0,
                clearance_probability,
                inheritance_probability_community: 0.0,
                inheritance_probability_hospital: 0.0,
                clearance_base_log_odds: 0.0,
                clearance_duration_effect: 0.0,
                antibiotic_log_odds_per_unit_activity: 0.0,
                max_resistance_level: 0.0,
                known_mechanism_mask: 0,
                host_eligible_mask: 0,
                prepared_person_state: 0,
                full_evaluation: 0,
                diagnostic_checksum: 1,
                retain_baseline_cleared_for_observation,
            };
            let output_count = unsafe {
                amr_v3_postprocess_acquisition_candidates_avx512(
                    streams.as_mut_ptr(),
                    payloads.as_mut_ptr(),
                    streams.len(),
                    group_bounds.as_ptr(),
                    global_start,
                    &mut config,
                )
            };
            (
                streams,
                payloads,
                output_count,
                checksum,
                operation_count,
                stats,
            )
        };

        let (
            ordinary_streams,
            ordinary_payloads,
            ordinary_count,
            ordinary_checksum,
            ordinary_operation_count,
            ordinary_stats,
        ) = run(0);
        assert_eq!(ordinary_count, expected_survivor_streams.len());
        assert_eq!(
            &ordinary_streams[..ordinary_count],
            expected_survivor_streams
        );
        assert_eq!(
            &ordinary_payloads[..ordinary_count],
            expected_survivor_payloads
        );
        assert_eq!(ordinary_checksum, expected_checksum);
        assert_eq!(ordinary_operation_count, expected_operation_count);
        assert_eq!(ordinary_stats, expected_stats);

        let (
            observation_streams,
            observation_payloads,
            observation_count,
            observation_checksum,
            observation_operation_count,
            observation_stats,
        ) = run(1);
        assert_eq!(observation_count, expected_observation_streams.len());
        assert_eq!(
            &observation_streams[..observation_count],
            expected_observation_streams
        );
        assert_eq!(
            &observation_payloads[..observation_count],
            expected_observation_payloads
        );
        assert_eq!(observation_checksum, expected_checksum);
        assert_eq!(observation_operation_count, expected_operation_count);
        assert_eq!(observation_stats, expected_stats);
        assert_eq!(observation_checksum, ordinary_checksum);
        assert_eq!(observation_operation_count, ordinary_operation_count);
        assert_eq!(observation_stats, ordinary_stats);
        let observation_survivors = observation_streams[..observation_count]
            .iter()
            .copied()
            .zip(observation_payloads[..observation_count].iter().copied())
            .filter(|&(_, payload)| (payload >> 48) & 1 == 0)
            .collect::<Vec<_>>();
        let ordinary_survivors = ordinary_streams[..ordinary_count]
            .iter()
            .copied()
            .zip(ordinary_payloads[..ordinary_count].iter().copied())
            .collect::<Vec<_>>();
        assert_eq!(
            observation_survivors, ordinary_survivors,
            "removing tagged observations must recover the ordinary output byte-for-byte"
        );
    }

    #[test]
    fn external_only_infections_and_carriage_have_zero_envelopes() {
        let program = AcquisitionProgram::from_default_store();
        for name in ["helicobacter_pylori", "mdr_mycobacterium_tuberculosis"] {
            let b = BACTERIA_LIST.iter().position(|&x| x == name).unwrap();
            for c in 0..ACQUISITION_CONTEXT_COUNT {
                let context = context_from_index(c);
                assert_eq!(program.infection_envelope_probability(b, context), 0.0);
                assert_eq!(
                    program.microbiome_envelope_probability(b, context, 10.0),
                    0.0
                );
            }
            for year in [1930., 1970., 2000., 2025.] {
                assert_eq!(program.special_multiplier(b, year), 0.0);
            }
        }
    }

    #[test]
    fn acquisition_envelopes_dominate_every_supported_state() {
        let program = AcquisitionProgram::from_default_store();
        for bacteria_idx in 0..program.bacteria_count() {
            for context_idx in 0..ACQUISITION_CONTEXT_COUNT {
                let hospital =
                    context_idx / (ACQUISITION_REGION_COUNT * ACQUISITION_AGE_BUCKET_COUNT) != 0;
                let within_hospital =
                    context_idx % (ACQUISITION_REGION_COUNT * ACQUISITION_AGE_BUCKET_COUNT);
                let context = AcquisitionPersonContext::new(
                    within_hospital / ACQUISITION_AGE_BUCKET_COUNT,
                    within_hospital % ACQUISITION_AGE_BUCKET_COUNT,
                    hospital,
                );
                let infection_envelope =
                    program.infection_envelope_probability(bacteria_idx, context);
                for timestep in [0u64, 5_110, 13_140, 25_550, 35_000] {
                    for vaccinated in [false, true] {
                        for microbiome in [false, true] {
                            for disruption in [-1.0, 0.0, 0.5, 4.0, 40.0, f64::INFINITY] {
                                assert!(
                                    program.infection_probability(
                                        bacteria_idx,
                                        context,
                                        vaccinated,
                                        microbiome,
                                        disruption,
                                        timestep,
                                    ) <= infection_envelope
                                );
                            }
                        }
                        for disruption in [0.0, 0.125, 0.499_999, 1.0, 5.0, 17.929_773] {
                            let upper = (disruption / 0.5f64).floor() * 0.5 + 0.5;
                            let envelope = program.microbiome_envelope_probability(
                                bacteria_idx,
                                context,
                                upper,
                            );
                            assert!(
                                program.microbiome_probability(
                                    bacteria_idx,
                                    context,
                                    vaccinated,
                                    disruption,
                                    timestep,
                                ) <= envelope
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn decomposition_bounds_cover_only_stable_post_sanitation_epochs() {
        let program = AcquisitionProgram::from_default_store();
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 64);
        for timestep in [0, 5_110, 7_299] {
            assert!(
                envelopes
                    .shared_decomposition_bounds(&program, timestep)
                    .is_none(),
                "timestep {timestep} still has a changing sanitation term"
            );
        }
        for timestep in [7_300, 8_000, 13_140, 15_000, 18_250, 20_000, 25_550, 35_000] {
            let bounds = envelopes
                .shared_decomposition_bounds(&program, timestep)
                .unwrap_or_else(|| panic!("stable timestep {timestep} should have bounds"));
            assert!(bounds.matches(&program, timestep));
        }
    }

    #[test]
    fn scalar_zero_disruption_reuse_matches_uncached_events_and_report() {
        // Give both vaccination states enough trials to expose accidental sharing.
        let mut program = AcquisitionProgram::from_default_store();
        program.base_log_odds_by_bacteria_context.fill(-1.0);
        program
            .microbiome_vs_infection_log_odds_by_bacteria
            .fill(0.0);
        program.vaccinated_log_odds_by_bacteria.fill(-2.0);
        program.hospital_log_odds_by_bacteria.fill(0.75);
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 2);
        let people = 257usize;
        let disruptions = [0.0, 0.0, -0.0, 0.0, 0.0, 0.25, -0.25, 0.5, 0.0];
        let mut population = AcquisitionPopulation::new(
            10_000,
            (0..people)
                .map(|person| AcquisitionPersonContext::new(1, 2, person % 3 == 0))
                .collect(),
            (0..people)
                .map(|person| disruptions[person % disruptions.len()])
                .collect(),
            program.bacteria_count(),
            &envelopes,
        );
        for bacteria in 0..program.bacteria_count() {
            for person in (0..people).step_by(2) {
                population.set_vaccinated(bacteria, person, true);
            }
            population.set_infected(bacteria, 1, true);
            population.set_microbiome(bacteria, 3, true);
        }
        population.set_alive(4, false, &envelopes);

        let mut expected = Vec::new();
        let mut actual = Vec::new();
        for day in [0, 1, 5_110, 7_299, 7_300, 25_550] {
            let calls = std::cell::Cell::new(0u64);
            let reference = population.generate_microbiome_events_with_disruption(
                &program,
                &envelopes,
                day,
                0xA17E_5EED,
                &mut expected,
                |person| {
                    calls.set(calls.get() + 1);
                    population.disruption(person)
                },
            );
            let report = population.generate_microbiome_events(
                &program,
                &envelopes,
                day,
                0xA17E_5EED,
                &mut actual,
            );
            assert!(reference.events > 0 && reference.events < reference.eligible_candidates);
            assert_eq!(calls.get(), reference.eligible_candidates);
            assert_eq!(
                report.exact_probability_evaluations,
                report.eligible_candidates
            );
            assert_eq!(report, reference, "day {day}");
            assert_eq!(actual, expected, "day {day}");
        }
    }

    #[test]
    #[should_panic(
        expected = "legacy microbiome acquisition traversal cannot use a canonical group snapshot"
    )]
    fn legacy_microbiome_generation_fails_closed_after_canonical_snapshot() {
        let program = AcquisitionProgram::from_default_store();
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 64);
        let mut population = AcquisitionPopulation::new(
            0,
            vec![AcquisitionPersonContext::new(0, 0, false); 32],
            vec![0.0; 32],
            program.bacteria_count(),
            &envelopes,
        );
        population.enable_canonical_microbiome_groups();

        let mut events = Vec::new();
        population.generate_microbiome_events(&program, &envelopes, 0, 0xA17E_5EED, &mut events);
    }

    #[test]
    fn acquisition_population_membership_updates_remain_bijective() {
        let program = AcquisitionProgram::from_default_store();
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 64);
        let contexts = (0..1_000)
            .map(|person| {
                AcquisitionPersonContext::new(
                    person % ACQUISITION_REGION_COUNT,
                    person % ACQUISITION_AGE_BUCKET_COUNT,
                    person % 17 == 0,
                )
            })
            .collect::<Vec<_>>();
        let disruption = (0..1_000)
            .map(|person| (person % 37) as f64 * 0.125)
            .collect::<Vec<_>>();
        let mut population = AcquisitionPopulation::new(
            50_000,
            contexts,
            disruption,
            program.bacteria_count(),
            &envelopes,
        );
        for bacteria_idx in 0..program.bacteria_count() {
            for person in 0..1_000 {
                population.set_vaccinated(
                    bacteria_idx,
                    person,
                    (person * 17 + bacteria_idx * 29) % 13 == 0,
                );
            }
        }

        for person in (0..1_000).step_by(11) {
            population.set_alive(person, false, &envelopes);
            population.update_context_and_disruption(
                person,
                AcquisitionPersonContext::new(6, 5, true),
                9.75,
                &envelopes,
            );
        }
        for person in (0..1_000).step_by(22) {
            population.set_alive(person, true, &envelopes);
        }
        for person in (3..1_000).step_by(13) {
            population.update_context_and_disruption(
                person,
                AcquisitionPersonContext::new(2, 4, person % 2 == 0),
                1.125,
                &envelopes,
            );
        }
        for person in (5..1_000).step_by(17) {
            population.set_hospitalized(
                person,
                !population.context(person).in_hospital,
                &envelopes,
            );
        }

        let mut context_seen = vec![0u8; population.people];
        for (context_idx, members) in population.context_members.iter().enumerate() {
            for (position, &person) in members.iter().enumerate() {
                let person = person as usize;
                assert_eq!(population.context[person].index(), context_idx);
                assert_eq!(population.context_position[person], position as u32);
                context_seen[person] += 1;
            }
        }
        let mut microbiome_seen = vec![0u8; population.people];
        let active_groups = population.active_microbiome_groups().collect::<Vec<_>>();
        assert!(active_groups.windows(2).all(|groups| groups[0] < groups[1]));
        let mut active_group_seen = vec![false; population.microbiome_group_members.len()];
        for group in active_groups {
            active_group_seen[group] = true;
        }
        for (group, members) in population.microbiome_group_members.iter().enumerate() {
            assert_eq!(active_group_seen[group], !members.is_empty());
            for (position, &person) in members.iter().enumerate() {
                let person = person as usize;
                assert_eq!(population.microbiome_group[person], group as u32);
                assert_eq!(
                    population.microbiome_group_position[person],
                    position as u32
                );
                microbiome_seen[person] += 1;
            }
        }
        for person in 0..population.people {
            let expected = u8::from(population.alive.get(person));
            assert_eq!(context_seen[person], expected);
            assert_eq!(microbiome_seen[person], expected);
        }
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn canonical_group_snapshot_preserves_membership_and_acquisition_law() {
        if !cross_group_geometric_avx512_available() {
            return;
        }

        let program = AcquisitionProgram::from_default_store();
        assert_eq!(program.bacteria_count(), 42);
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 63);
        let people = 1_537usize;
        let contexts = (0..people)
            .map(|person| {
                let draw = splitmix64(person as u64 ^ 0x243F_6A88_85A3_08D3);
                AcquisitionPersonContext::new(
                    draw as usize % ACQUISITION_REGION_COUNT,
                    (draw >> 17) as usize % ACQUISITION_AGE_BUCKET_COUNT,
                    draw % 23 == 0,
                )
            })
            .collect::<Vec<_>>();
        let disruption = (0..people)
            .map(|person| {
                let draw = splitmix64(person as u64 ^ 0x1319_8A2E_0370_7344);
                (draw >> 32) as f64 * (12.0 / u32::MAX as f64)
            })
            .collect::<Vec<_>>();
        let mut population = AcquisitionPopulation::new(
            2_000_000,
            contexts,
            disruption,
            program.bacteria_count(),
            &envelopes,
        );
        for bacteria in 0..program.bacteria_count() {
            for person in 0..people {
                let draw = splitmix64(
                    person as u64 ^ (bacteria as u64).rotate_left(29) ^ 0xA409_3822_299F_31D0,
                );
                population.set_vaccinated(bacteria, person, draw % 11 == 0);
                population.set_microbiome(bacteria, person, draw % 7 == 0);
                population.set_infected(bacteria, person, draw % 2_047 == 0);
            }
        }
        population.enable_canonical_microbiome_groups();

        for person in (0..people).step_by(29) {
            population.set_alive(person, false, &envelopes);
        }
        for person in (0..people).step_by(58) {
            population.update_context_and_disruption(
                person,
                AcquisitionPersonContext::new(6, 5, true),
                9.875,
                &envelopes,
            );
            population.set_alive(person, true, &envelopes);
        }
        for person in (3..people).step_by(31) {
            population.update_context_and_disruption(
                person,
                AcquisitionPersonContext::new(2, 4, person % 2 == 0),
                1.375,
                &envelopes,
            );
        }
        for person in (5..people).step_by(37) {
            population.set_hospitalized(
                person,
                !population.context(person).in_hospital,
                &envelopes,
            );
        }
        let mut disruption_input = (0..people)
            .map(|person| {
                if person % 19 == 0 {
                    0.875
                } else if person % 43 == 0 {
                    1.625
                } else {
                    0.0
                }
            })
            .collect::<Vec<_>>();
        population.advance_microbiome_disruption(0.9375, &mut disruption_input, &envelopes);

        let group_count = ACQUISITION_CONTEXT_COUNT * envelopes.disruption_tier_count();
        let mut expected_members = (0..group_count)
            .map(|_| Vec::<u32>::new())
            .collect::<Vec<_>>();
        for person in 0..people {
            if !population.alive.get(person) {
                assert_eq!(population.microbiome_group[person], u32::MAX);
                continue;
            }
            let group = population.context[person].index() * envelopes.disruption_tier_count()
                + envelopes.disruption_tier(population.disruption[person]);
            assert_eq!(population.microbiome_group[person], group as u32);
            expected_members[group].push(person as u32);
        }
        assert_eq!(
            population.canonical_microbiome_group_counts,
            expected_members
                .iter()
                .map(|members| members.len() as u32)
                .collect::<Vec<_>>()
        );

        let mut scratch = AcquisitionNativeTraversalScratch::default();
        population.prepare_native_acquisition_groups(&mut scratch, true, None);
        let expected_active = expected_members
            .iter()
            .filter(|members| !members.is_empty())
            .count();
        assert_eq!(scratch.groups.len(), expected_active);
        for descriptor in &scratch.groups {
            let expected = &expected_members[descriptor.group as usize];
            let actual = unsafe {
                std::slice::from_raw_parts(descriptor.members as *const u32, descriptor.length)
            };
            assert_eq!(actual, expected);
            assert!(actual.windows(2).all(|pair| pair[0] < pair[1]));
        }

        let mut sparse_population = population.clone();
        for person in (0..people).step_by(2) {
            sparse_population.set_alive(person, false, &envelopes);
        }
        let sparse_expected = expected_members
            .iter()
            .map(|members| {
                members
                    .iter()
                    .copied()
                    .filter(|person| person % 2 != 0)
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut sparse_scratch = AcquisitionNativeTraversalScratch::default();
        sparse_population.prepare_native_acquisition_groups(&mut sparse_scratch, true, None);
        assert_eq!(
            sparse_scratch.groups.len(),
            sparse_expected
                .iter()
                .filter(|members| !members.is_empty())
                .count()
        );
        for descriptor in &sparse_scratch.groups {
            let expected = &sparse_expected[descriptor.group as usize];
            let actual = unsafe {
                std::slice::from_raw_parts(descriptor.members as *const u32, descriptor.length)
            };
            assert_eq!(actual, expected);
            assert!(actual.windows(2).all(|pair| pair[0] < pair[1]));
        }

        let timestep = 25_550u64;
        let shared_bounds = envelopes
            .shared_decomposition_bounds(&program, timestep)
            .expect("stable acquisition epoch should expose shared decomposition bounds");
        let mut expected_events = 0.0f64;
        let mut event_variance = 0.0f64;
        for bacteria in 0..program.bacteria_count() {
            for person in 0..people {
                if !population.alive.get(person)
                    || population
                        .microbiome_acquisition_blocked
                        .get(bacteria, person)
                {
                    continue;
                }
                let probability = program.microbiome_probability(
                    bacteria,
                    population.context[person],
                    population.is_vaccinated(bacteria, person),
                    population.disruption[person],
                    timestep,
                );
                expected_events += probability;
                event_variance += probability * (1.0 - probability);
            }
        }
        let mut expected_candidates = 0.0f64;
        let mut candidate_variance = 0.0f64;
        for bacteria in 0..program.bacteria_count() {
            for (group, members) in expected_members.iter().enumerate() {
                let context_idx = group / envelopes.disruption_tier_count;
                let tier = group % envelopes.disruption_tier_count;
                let context = context_from_index(context_idx);
                let disruption = envelopes.disruption_tier_upper_bound(tier);
                let envelope_probability = program
                    .microbiome_probability(bacteria, context, false, disruption, timestep)
                    .max(
                        program
                            .microbiome_probability(bacteria, context, true, disruption, timestep),
                    );
                let trials = members.len() as f64;
                expected_candidates += trials * envelope_probability;
                candidate_variance += trials * envelope_probability * (1.0 - envelope_probability);
            }
        }

        let activity_locators = vec![0u32; people];
        let current_drug_masks = vec![0u64; people];
        let acquisition_on_drug_words = vec![0u64; people.div_ceil(64)];
        let clearance_probabilities = vec![0.0f64; program.bacteria_count()];
        let baseline = AcquisitionBaselineClearanceInput {
            activity_locators: &activity_locators,
            current_drug_masks: &current_drug_masks,
            acquisition_on_drug_words: &acquisition_on_drug_words,
            probabilities: &clearance_probabilities,
            checksum_initial: 0x510E_527F_ADE6_82D1,
            diagnostic_checksum: true,
            retain_baseline_cleared_for_observation: false,
        };
        let repeats = 192u64;
        let mut observed_events = 0u64;
        let mut observed_candidates = 0u64;
        let mut events = Vec::new();
        let mut seen = vec![false; people * program.bacteria_count()];
        for repeat in 0..repeats {
            let seed = splitmix64(0x082E_FA98_EC4E_6C89 ^ repeat);
            let (report, baseline_report) = population
                .generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed(
                    &program,
                    shared_bounds.as_ref(),
                    timestep,
                    seed,
                    &mut scratch,
                    true,
                    &baseline,
                    &mut events,
                );
            assert_eq!(report.events, events.len() as u64);
            assert_eq!(baseline_report.clearances, 0);
            assert_eq!(baseline_report.treated_events, 0);
            assert_eq!(
                baseline_report.acquisitions_by_bacteria.iter().sum::<u64>(),
                report.events
            );
            seen.fill(false);
            for event in &events {
                let person = event.person as usize;
                let bacteria = event.bacteria as usize;
                assert!(population.alive.get(person));
                assert!(!population
                    .microbiome_acquisition_blocked
                    .get(bacteria, person));
                let key = bacteria * people + person;
                assert!(!std::mem::replace(&mut seen[key], true));
            }
            observed_events += report.events;
            observed_candidates += report.envelope_candidates;
        }
        assert_statistical_total(
            "canonical microbiome events",
            observed_events,
            expected_events * repeats as f64,
            event_variance * repeats as f64,
        );
        assert_statistical_total(
            "canonical microbiome envelope candidates",
            observed_candidates,
            expected_candidates * repeats as f64,
            candidate_variance * repeats as f64,
        );
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn post_canonical_snapshot_vaccination_is_visible_to_native_acquisition() {
        if !cross_group_geometric_avx512_available() {
            return;
        }

        let mut program = AcquisitionProgram::from_default_store();
        program.base_log_odds_by_bacteria_context.fill(-30.0);
        program
            .microbiome_vs_infection_log_odds_by_bacteria
            .fill(0.0);
        program.hospital_log_odds_by_bacteria.fill(0.0);
        program.vaccinated_log_odds_by_bacteria.fill(0.0);
        let vaccine_targets = [
            "streptococcus_pneumoniae",
            "haemophilus_influenzae",
            "neisseria_meningitidis",
            "bordetella_pertussis",
        ]
        .map(|name| {
            BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == name)
                .expect("birth-vaccination target should exist")
        });
        for &bacteria in &vaccine_targets {
            let contexts =
                bacteria * ACQUISITION_CONTEXT_COUNT..(bacteria + 1) * ACQUISITION_CONTEXT_COUNT;
            program.base_log_odds_by_bacteria_context[contexts].fill(-1.0);
            program.vaccinated_log_odds_by_bacteria[bacteria] = -8.0;
        }

        let timestep = 25_550u64;
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 16);
        let shared_bounds = envelopes
            .shared_decomposition_bounds(&program, timestep)
            .expect("stable acquisition epoch should expose shared decomposition bounds");
        let people = 257usize;
        let contexts = (0..people)
            .map(|person| {
                AcquisitionPersonContext::new(
                    person % ACQUISITION_REGION_COUNT,
                    (person / ACQUISITION_REGION_COUNT) % ACQUISITION_AGE_BUCKET_COUNT,
                    false,
                )
            })
            .collect::<Vec<_>>();
        let disruption = (0..people)
            .map(|person| (person % 7) as f64 * 0.25)
            .collect::<Vec<_>>();
        let unvaccinated_population = AcquisitionPopulation::new(
            4_000_000,
            contexts,
            disruption,
            program.bacteria_count(),
            &envelopes,
        );
        let mut scalar_population = unvaccinated_population.clone();
        let mut canonical_population = unvaccinated_population.clone();
        canonical_population.enable_canonical_microbiome_groups();

        let mut native_scratch = AcquisitionNativeTraversalScratch::default();
        canonical_population.prepare_native_acquisition_groups(&mut native_scratch, true, None);
        assert!(!native_scratch.groups.is_empty());
        assert!(canonical_population
            .vaccinated_counts()
            .all(|count| count == 0));

        for &bacteria in &vaccine_targets {
            for person in (0..people).step_by(2) {
                scalar_population.set_vaccinated(bacteria, person, true);
                canonical_population.set_vaccinated(bacteria, person, true);
            }
        }
        for &bacteria in &vaccine_targets {
            assert_eq!(
                scalar_population.vaccinated_counts[bacteria],
                people.div_ceil(2) as u64
            );
            assert_eq!(
                canonical_population.vaccinated_counts[bacteria],
                people.div_ceil(2) as u64
            );
        }

        let seed = 0x082E_FA98_EC4E_6C89;
        let mut unvaccinated_events = Vec::new();
        unvaccinated_population.generate_microbiome_events_decomposed(
            &program,
            shared_bounds.as_ref(),
            timestep,
            seed,
            &mut unvaccinated_events,
        );
        let mut scalar_events = Vec::new();
        let scalar_report = scalar_population.generate_microbiome_events_decomposed(
            &program,
            shared_bounds.as_ref(),
            timestep,
            seed,
            &mut scalar_events,
        );
        let affected_event_count = |events: &[AcquisitionEvent]| {
            events
                .iter()
                .filter(|event| {
                    event.person % 2 == 0 && vaccine_targets.contains(&(event.bacteria as usize))
                })
                .count()
        };
        assert!(
            affected_event_count(&scalar_events) < affected_event_count(&unvaccinated_events),
            "the fixed seed must exercise the post-snapshot vaccination effect"
        );

        let activity_locators = vec![0u32; people];
        let current_drug_masks = vec![0u64; people];
        let acquisition_on_drug_words = vec![0u64; people.div_ceil(64)];
        let clearance_probabilities = vec![0.0f64; program.bacteria_count()];
        let baseline = AcquisitionBaselineClearanceInput {
            activity_locators: &activity_locators,
            current_drug_masks: &current_drug_masks,
            acquisition_on_drug_words: &acquisition_on_drug_words,
            probabilities: &clearance_probabilities,
            checksum_initial: 0,
            diagnostic_checksum: false,
            retain_baseline_cleared_for_observation: false,
        };
        let mut native_events = Vec::new();
        let (native_report, native_baseline) = canonical_population
            .generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed(
                &program,
                shared_bounds.as_ref(),
                timestep,
                seed,
                &mut native_scratch,
                true,
                &baseline,
                &mut native_events,
            );

        assert_eq!(native_report, scalar_report);
        assert_eq!(native_baseline.clearances, 0);
        assert_eq!(native_baseline.treated_events, 0);
        let mut expected_by_bacteria = vec![0u64; program.bacteria_count()];
        for event in &scalar_events {
            expected_by_bacteria[event.bacteria as usize] += 1;
        }
        assert_eq!(
            native_baseline.acquisitions_by_bacteria,
            expected_by_bacteria
        );
        scalar_events.sort_unstable_by_key(|event| (event.bacteria, event.person, event.stream));
        native_events.sort_unstable_by_key(|event| (event.bacteria, event.person, event.stream));
        assert_eq!(native_events, scalar_events);
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn disruption_vector_matches_scalar_at_tier_edges_and_clears_every_input() {
        if !disruption_recurrence_avx512_available() {
            return;
        }
        let program = AcquisitionProgram::from_default_store();
        for width in [
            0.5,
            0.1,
            f64::MIN_POSITIVE,
            f64::from_bits(1),
            2.0f64.powi(1023),
        ] {
            let table = AcquisitionEnvelopeTable::new(&program, width, 64);
            let mut values = vec![
                0.0,
                -0.0,
                -1.0,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NAN,
                f64::MAX,
            ];
            for tier in 1..=64 {
                let bits = (width * tier as f64).to_bits();
                values.extend([bits - 1, bits, bits + 1].map(f64::from_bits));
            }
            let n = values.len();
            let mut alive = vec![u64::MAX; n.div_ceil(64)];
            alive[1] = 0;
            alive[2] = 0xaaaa_5555_ffff_0000;
            for step in [0, 3, 17] {
                let mut actual = values.clone();
                let mut inputs = values.clone();
                inputs.rotate_left(step);
                inputs[64..72].fill(-0.0);
                let mut expected = values.clone();
                let mut moved = Vec::new();
                for i in 0..n {
                    if alive[i / 64] & (1 << (i % 64)) == 0 {
                        continue;
                    }
                    let next = values[i] * 0.9375 + inputs[i];
                    if table.disruption_tier(next) != table.disruption_tier(values[i]) {
                        moved.push(i as u32);
                    }
                    expected[i] = next;
                }
                let mut people = vec![u32::MAX; n];
                // SAFETY: Feature detection above covers the production kernel.
                // Every array owns the indicated number of initialized elements.
                let count = unsafe {
                    amr_v3_advance_microbiome_disruption_avx512(
                        actual.as_mut_ptr(),
                        inputs.as_mut_ptr(),
                        alive.as_ptr(),
                        n,
                        0.9375,
                        width,
                        64,
                        people.as_mut_ptr(),
                    )
                };
                assert_eq!(&people[..count], moved);
                assert!(inputs.iter().all(|x| x.to_bits() == 0));
                for (a, b) in actual.iter().zip(expected) {
                    assert!(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()));
                }
            }
        }
    }

    #[test]
    fn disruption_tier_saturates_for_large_quotients_in_vector_and_tail() {
        let program = AcquisitionProgram::from_default_store();
        // The first quotient is infinite and the second is finite but exceeds usize.
        for (width, large) in [(0.5, f64::MAX), (f64::MIN_POSITIVE, 1.0)] {
            let envelopes = AcquisitionEnvelopeTable::new(&program, width, 64);
            let mut population = AcquisitionPopulation::new(
                0,
                vec![AcquisitionPersonContext::new(0, 0, false); 9],
                vec![0.0; 9],
                program.bacteria_count(),
                &envelopes,
            );
            let mut inputs = [0.0; 9];
            // Person 0 is in the vector block and person 8 in the scalar tail.
            // Check both entering and remaining in the top tier, then leaving it.
            for (value, tier, moves) in [
                (large, 63, 2),
                (63.0 * width, 63, 0),
                (62.5 * width, 62, 2),
                (0.0, 0, 2),
            ] {
                assert_eq!(envelopes.disruption_tier(value), tier);
                inputs[0] = value;
                inputs[8] = value;
                let moved = population.advance_microbiome_disruption(0.0, &mut inputs, &envelopes);
                assert_eq!(moved, moves, "width {width:e}, value {value:e}");
                for person in [0, 8] {
                    assert_eq!(population.disruption(person).to_bits(), value.to_bits());
                    assert_eq!(population.microbiome_group[person] as usize, tier);
                }
            }
        }
    }

    #[test]
    fn dense_disruption_recurrence_repairs_only_crossed_envelope_tiers() {
        let program = AcquisitionProgram::from_default_store();
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 64);
        let people = 257usize;
        let contexts = (0..people)
            .map(|person| {
                AcquisitionPersonContext::new(
                    person % ACQUISITION_REGION_COUNT,
                    person % ACQUISITION_AGE_BUCKET_COUNT,
                    person % 19 == 0,
                )
            })
            .collect::<Vec<_>>();
        let initial = (0..people)
            .map(|person| (person % 41) as f64 * 0.1375)
            .collect::<Vec<_>>();
        let mut oracle = initial.clone();
        let mut population = AcquisitionPopulation::new(
            90_000,
            contexts,
            initial,
            program.bacteria_count(),
            &envelopes,
        );
        for person in (0..people).step_by(23) {
            population.set_alive(person, false, &envelopes);
        }

        let decay = 0.9375f64;
        let mut inputs = vec![0.0; people];
        for day in 0..64usize {
            for (person, input) in inputs.iter_mut().enumerate() {
                if (person + day * 3) % 17 == 0 {
                    *input += 0.625;
                }
                if (person * 5 + day) % 29 == 0 {
                    *input += 1.125;
                }
            }
            let old_tiers = oracle
                .iter()
                .map(|&value| envelopes.disruption_tier(value))
                .collect::<Vec<_>>();
            let mut expected_moves = 0u64;
            for person in 0..people {
                let input = inputs[person];
                if population.alive.get(person) {
                    oracle[person] = oracle[person] * decay + input;
                    expected_moves +=
                        u64::from(old_tiers[person] != envelopes.disruption_tier(oracle[person]));
                }
            }
            let moves = population.advance_microbiome_disruption(decay, &mut inputs, &envelopes);
            assert_eq!(moves, expected_moves);
            assert!(inputs.iter().all(|&input| input == 0.0));
            for person in 0..people {
                assert_eq!(
                    population.disruption[person].to_bits(),
                    oracle[person].to_bits()
                );
                if population.alive.get(person) {
                    let expected_group = population.context[person].index()
                        * envelopes.disruption_tier_count()
                        + envelopes.disruption_tier(oracle[person]);
                    assert_eq!(population.microbiome_group[person] as usize, expected_group);
                    let position = population.microbiome_group_position[person] as usize;
                    assert_eq!(
                        population.microbiome_group_members[expected_group][position] as usize,
                        person
                    );
                }
            }
        }
    }

    #[test]
    fn cdiff_carrier_progression_uses_updated_disruption_and_pretransition_carriage() {
        let mut program = AcquisitionProgram::from_default_store();
        let cdiff = program.cdiff_bacteria_idx.unwrap();
        let non_target = (0..program.bacteria_count())
            .find(|&bacteria| bacteria != cdiff)
            .unwrap();
        let contexts = vec![AcquisitionPersonContext::new(0, 0, false); 4];
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 64);
        let initial = vec![0.5; 4];
        let mut scalar = AcquisitionPopulation::new(
            0,
            contexts.clone(),
            initial.clone(),
            program.bacteria_count(),
            &envelopes,
        );
        let mut production =
            AcquisitionPopulation::new(0, contexts, initial, program.bacteria_count(), &envelopes);
        for population in [&mut scalar, &mut production] {
            population.set_microbiome(cdiff, 0, true);
            population.set_microbiome(cdiff, 2, true);
            population.set_microbiome(non_target, 3, true);
        }

        let mut scalar_inputs = vec![1.0, 1.0, 1.0, 1.0];
        let mut production_inputs = scalar_inputs.clone();
        let mut scalar_moves = Vec::new();
        scalar.advance_microbiome_disruption_recurrence_scalar(
            0.5,
            &mut scalar_inputs,
            &envelopes,
            &mut scalar_moves,
        );
        let production_moves =
            production.advance_microbiome_disruption(0.5, &mut production_inputs, &envelopes);
        assert_eq!(production_moves as usize, scalar_moves.len());
        assert!(scalar_inputs.iter().all(|&value| value == 0.0));
        assert!(production_inputs.iter().all(|&value| value == 0.0));
        for person in 0..4 {
            assert_eq!(
                scalar.disruption(person).to_bits(),
                production.disruption(person).to_bits()
            );
            assert_eq!(production.disruption(person).to_bits(), 1.25f64.to_bits());
        }

        let timestep = 25_550;
        for (person, bacteria) in [(0, cdiff), (1, cdiff), (3, non_target)] {
            let scalar_probability = program.infection_probability(
                bacteria,
                scalar.context(person),
                scalar.is_vaccinated(bacteria, person),
                scalar.has_microbiome(bacteria, person),
                scalar.disruption(person),
                timestep,
            );
            let production_probability = program.infection_probability(
                bacteria,
                production.context(person),
                production.is_vaccinated(bacteria, person),
                production.has_microbiome(bacteria, person),
                production.disruption(person),
                timestep,
            );
            assert_eq!(
                scalar_probability.to_bits(),
                production_probability.to_bits()
            );
        }
        let person_probability = |person: usize| {
            program.infection_probability(
                cdiff,
                production.context(person),
                production.is_vaccinated(cdiff, person),
                production.has_microbiome(cdiff, person),
                production.disruption(person),
                timestep,
            )
        };
        assert!(person_probability(0) > person_probability(1));

        let never_block = |_: u8, _: u32| false;
        let mut scalar_events = Vec::new();
        let scalar_report = scalar.generate_infection_events(
            &program,
            &envelopes,
            timestep,
            0xF20C_A771,
            &mut scalar_events,
            &never_block,
            Some(cdiff),
        );
        let mut production_events = Vec::new();
        let production_report = production.generate_infection_events(
            &program,
            &envelopes,
            timestep,
            0xF20C_A771,
            &mut production_events,
            &never_block,
            Some(cdiff),
        );
        assert_eq!(scalar_report, production_report);
        assert_eq!(scalar_events, production_events);

        // Force one deterministic target proposal to show that the generation
        // call observes carriage at its entry boundary. A carriage transition
        // after this call cannot retroactively reclassify its report or event.
        let mut timing = AcquisitionPopulation::new(
            0,
            vec![AcquisitionPersonContext::new(0, 0, false)],
            vec![1.25],
            program.bacteria_count(),
            &envelopes,
        );
        let context_idx = timing.context(0).index();
        program.base_log_odds_by_bacteria_context
            [cdiff * ACQUISITION_CONTEXT_COUNT + context_idx] = 100.0;
        let forced_envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 64)
            .zeroed_except_infection(cdiff, context_idx);
        timing.set_microbiome(cdiff, 0, false);
        let mut before_events = Vec::new();
        let before = timing.generate_infection_events(
            &program,
            &forced_envelopes,
            timestep,
            0xF20C_0A11,
            &mut before_events,
            &never_block,
            Some(cdiff),
        );
        let before_hazard = before.expected_hazard.as_ref().unwrap();
        assert_eq!(before_hazard.non_carrier.eligible_visits, 1);
        assert_eq!(before_hazard.carrier.eligible_visits, 0);
        let frozen_before_events = before_events.clone();
        timing.set_microbiome(cdiff, 0, true);
        assert_eq!(before_events, frozen_before_events);
        let mut after_events = Vec::new();
        let after = timing.generate_infection_events(
            &program,
            &forced_envelopes,
            timestep,
            0xF20C_0A11,
            &mut after_events,
            &never_block,
            Some(cdiff),
        );
        let after_hazard = after.expected_hazard.as_ref().unwrap();
        assert_eq!(after_hazard.non_carrier.eligible_visits, 0);
        assert_eq!(after_hazard.carrier.eligible_visits, 1);
        assert_eq!(
            before_events, after_events,
            "the existing event stream is reused"
        );
    }

    #[test]
    fn geometric_thinning_matches_dense_bernoulli_moments() {
        let program = AcquisitionProgram::from_default_store();
        // Keep the exact native oracle on the non-power-of-two context path;
        // integrated runs exercise the optimized 64-tier path.
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 63);
        let people = 4_096usize;
        let mut contexts = Vec::with_capacity(people);
        let mut disruption = Vec::with_capacity(people);
        for person in 0..people {
            let draw = splitmix64(person as u64 ^ 0xA17E_5EED_D15E_A5E5);
            contexts.push(AcquisitionPersonContext::new(
                draw as usize % ACQUISITION_REGION_COUNT,
                (draw >> 11) as usize % ACQUISITION_AGE_BUCKET_COUNT,
                draw.rotate_left(17) % 50 == 0,
            ));
            let disruption_value = if draw % 10 < 8 {
                (draw >> 32) as f64 * (0.02 / u32::MAX as f64)
            } else {
                (draw >> 32) as f64 * (6.0 / u32::MAX as f64)
            };
            disruption.push(disruption_value);
        }
        let mut population = AcquisitionPopulation::new(
            1_000_000,
            contexts,
            disruption,
            program.bacteria_count(),
            &envelopes,
        );
        for bacteria_idx in 0..program.bacteria_count() {
            for person in 0..people {
                let draw = splitmix64(
                    person as u64 ^ (bacteria_idx as u64).rotate_left(31) ^ 0x8EBC_6AF0_9C88_C6E3,
                );
                population.set_vaccinated(bacteria_idx, person, draw % 7 == 0);
                population.set_microbiome(bacteria_idx, person, draw % 5 == 0);
                population.set_infected(bacteria_idx, person, draw % 4_096 == 0);
            }
        }

        let timestep = 25_550u64;
        let mut expected_microbiome = 0.0f64;
        let mut variance_microbiome = 0.0f64;
        let mut expected_infection = 0.0f64;
        let mut variance_infection = 0.0f64;
        let expected_hazard_bacteria = 4usize;
        let mut expected_hazard_non_carrier = 0.0f64;
        let mut expected_hazard_carrier = 0.0f64;
        let mut expected_hazard_non_carrier_variance = 0.0f64;
        let mut expected_hazard_carrier_variance = 0.0f64;
        for bacteria_idx in 0..program.bacteria_count() {
            for person in 0..people {
                if !population
                    .microbiome_acquisition_blocked
                    .get(bacteria_idx, person)
                {
                    let probability = program.microbiome_probability(
                        bacteria_idx,
                        population.context[person],
                        population.is_vaccinated(bacteria_idx, person),
                        population.disruption[person],
                        timestep,
                    );
                    expected_microbiome += probability;
                    variance_microbiome += probability * (1.0 - probability);
                }
                if !population.is_infected(bacteria_idx, person) {
                    let probability = program.infection_probability(
                        bacteria_idx,
                        population.context[person],
                        population.is_vaccinated(bacteria_idx, person),
                        population.has_microbiome(bacteria_idx, person),
                        population.disruption[person],
                        timestep,
                    );
                    expected_infection += probability;
                    variance_infection += probability * (1.0 - probability);
                    if bacteria_idx == expected_hazard_bacteria {
                        let envelope_probability = envelopes
                            .infection(bacteria_idx, population.context[person].index())
                            .0;
                        let conditional_probability = probability / envelope_probability;
                        let ht_variance = envelope_probability
                            * (1.0 - envelope_probability)
                            * conditional_probability
                            * conditional_probability;
                        if population.has_microbiome(bacteria_idx, person) {
                            expected_hazard_carrier += probability;
                            expected_hazard_carrier_variance += ht_variance;
                        } else {
                            expected_hazard_non_carrier += probability;
                            expected_hazard_non_carrier_variance += ht_variance;
                        }
                    }
                }
            }
        }

        let mut expected_microbiome_candidates = 0.0f64;
        let mut variance_microbiome_candidates = 0.0f64;
        let mut expected_decomposed_microbiome_candidates = 0.0f64;
        let mut variance_decomposed_microbiome_candidates = 0.0f64;
        let mut expected_infection_candidates = 0.0f64;
        let mut variance_infection_candidates = 0.0f64;
        for bacteria_idx in 0..program.bacteria_count() {
            for group in population.active_microbiome_groups() {
                let context_idx = group / envelopes.disruption_tier_count;
                let tier = group % envelopes.disruption_tier_count;
                let probability = envelopes.microbiome(bacteria_idx, context_idx, tier).0;
                let trials = population.microbiome_group_members[group].len() as f64;
                expected_microbiome_candidates += trials * probability;
                variance_microbiome_candidates += trials * probability * (1.0 - probability);
                // Derive the tighter shared-decomposition envelope directly from
                // the model probability at the tier upper bound. Do not reuse the
                // looser epoch-spanning envelope table or the implementation's
                // cached decomposition bounds as the expected candidate rate.
                let context = context_from_index(context_idx);
                let disruption = envelopes.disruption_tier_upper_bound(tier);
                let decomposed_probability = program
                    .microbiome_probability(bacteria_idx, context, false, disruption, timestep)
                    .max(program.microbiome_probability(
                        bacteria_idx,
                        context,
                        true,
                        disruption,
                        timestep,
                    ));
                expected_decomposed_microbiome_candidates += trials * decomposed_probability;
                variance_decomposed_microbiome_candidates +=
                    trials * decomposed_probability * (1.0 - decomposed_probability);
            }
            for (context_idx, members) in population.context_members.iter().enumerate() {
                let probability = envelopes.infection(bacteria_idx, context_idx).0;
                let trials = members.len() as f64;
                expected_infection_candidates += trials * probability;
                variance_infection_candidates += trials * probability * (1.0 - probability);
            }
        }

        let repeats = 512u64;
        let mut microbiome_events = 0u64;
        let mut decomposed_microbiome_events = 0u64;
        let mut native_microbiome_events = 0u64;
        let mut infection_events = 0u64;
        let mut target_infection_events = 0u64;
        let mut expected_hazard_report = ExpectedHazardReport::new(expected_hazard_bacteria);
        let mut microbiome_candidates = 0u64;
        let mut decomposed_microbiome_candidates = 0u64;
        let mut native_microbiome_candidates = 0u64;
        let mut microbiome_exact_evaluations = 0u64;
        let mut decomposed_exact_evaluations = 0u64;
        let mut infection_candidates = 0u64;
        let mut events = Vec::new();
        let mut native_traversal_events = Vec::new();
        let mut native_traversal_scratch = AcquisitionNativeTraversalScratch::default();
        let shared_bounds = envelopes
            .shared_decomposition_bounds(&program, timestep)
            .expect("stable acquisition epoch should expose shared decomposition bounds");
        for repeat in 0..repeats {
            let seed = splitmix64(0x243F_6A88_85A3_08D3 ^ repeat);
            let report = population.generate_microbiome_events(
                &program,
                &envelopes,
                timestep,
                seed,
                &mut events,
            );
            microbiome_events += report.events;
            microbiome_candidates += report.envelope_candidates;
            microbiome_exact_evaluations += report.exact_probability_evaluations;
            let decomposed_seed = seed ^ 0xA54F_F53A_5F1D_36F1;
            let report = population.generate_microbiome_events_decomposed(
                &program,
                shared_bounds.as_ref(),
                timestep,
                decomposed_seed,
                &mut events,
            );
            decomposed_microbiome_events += report.events;
            decomposed_microbiome_candidates += report.envelope_candidates;
            decomposed_exact_evaluations += report.exact_probability_evaluations;
            // Native and Rust inverse-CDF paths use different floating transforms
            // at geometric boundaries, so backend identity is not the sampling
            // contract. Accumulate the native law over independent repeat seeds;
            // the Poisson-binomial moment checks below are the cross-backend guard.
            let native_traversal_report = population
                .generate_microbiome_events_decomposed_native_traversal_avx512(
                    &program,
                    shared_bounds.as_ref(),
                    timestep,
                    decomposed_seed,
                    &mut native_traversal_scratch,
                    &mut native_traversal_events,
                );
            native_microbiome_events += native_traversal_report.events;
            native_microbiome_candidates += native_traversal_report.envelope_candidates;
            assert_eq!(
                native_traversal_report.events,
                native_traversal_events.len() as u64
            );
            assert_eq!(
                native_traversal_report.exact_probability_evaluations,
                native_traversal_report.correction_candidates
            );
            assert!(
                native_traversal_report.events
                    <= native_traversal_report.base_candidates
                        + native_traversal_report.correction_candidates
            );
            assert!(
                native_traversal_report.eligible_candidates
                    <= native_traversal_report.envelope_candidates
            );
            assert!(native_traversal_events.iter().all(|event| !population
                .microbiome_acquisition_blocked
                .get(event.bacteria as usize, event.person as usize)));
            if repeat == 0 {
                let mut cross_group_events = Vec::new();
                let cross_group_report = population
                    .generate_microbiome_events_decomposed_cross_group_avx512(
                        &program,
                        shared_bounds.as_ref(),
                        timestep,
                        decomposed_seed,
                        false,
                        &mut cross_group_events,
                    );
                assert_eq!(cross_group_report, report);
                let mut scalar_events = events.clone();
                scalar_events
                    .sort_unstable_by_key(|event| (event.bacteria, event.person, event.stream));
                cross_group_events
                    .sort_unstable_by_key(|event| (event.bacteria, event.person, event.stream));
                assert_eq!(cross_group_events, scalar_events);

                let mut vector_candidate_events = Vec::new();
                let vector_candidate_report = population
                    .generate_microbiome_events_decomposed_cross_group_avx512(
                        &program,
                        shared_bounds.as_ref(),
                        timestep,
                        decomposed_seed,
                        true,
                        &mut vector_candidate_events,
                    );
                assert_eq!(vector_candidate_report, report);

                assert!(native_traversal_report.exact_probability_evaluations > 0);

                #[cfg(all(
                    feature = "native-c-kernels",
                    target_arch = "x86_64",
                    target_os = "linux"
                ))]
                if cross_group_geometric_avx512_available() {
                    let activity_locators = (0..people)
                        .map(|person| {
                            if person % 3 == 0 || person % 17 == 0 {
                                (person as u32 + 1) | (1 << 24)
                            } else {
                                0
                            }
                        })
                        .collect::<Vec<_>>();
                    let current_drug_masks = (0..people)
                        .map(|person| {
                            if person % 5 == 0 || person % 19 == 0 {
                                1u64 << (person % 42)
                            } else {
                                0
                            }
                        })
                        .collect::<Vec<_>>();
                    let mut acquisition_on_drug_words = vec![0u64; people.div_ceil(64)];
                    for person in 0..people {
                        if person % 7 == 0 || person % 23 == 0 {
                            acquisition_on_drug_words[person / 64] |= 1u64 << (person % 64);
                        }
                    }
                    let probabilities = (0..program.bacteria_count())
                        .map(|bacteria| (0.075 + bacteria as f64 * 0.0075).min(0.6))
                        .collect::<Vec<_>>();
                    let checksum_initial = 0x510E_527F_ADE6_82D1u64;
                    let baseline = AcquisitionBaselineClearanceInput {
                        activity_locators: &activity_locators,
                        current_drug_masks: &current_drug_masks,
                        acquisition_on_drug_words: &acquisition_on_drug_words,
                        probabilities: &probabilities,
                        checksum_initial,
                        diagnostic_checksum: true,
                        retain_baseline_cleared_for_observation: false,
                    };
                    let mut fused_events = Vec::new();
                    let mut fused_scratch = AcquisitionNativeTraversalScratch::default();
                    let (fused_report, fused_baseline) = population
                        .generate_microbiome_events_decomposed_native_traversal_avx512_postprocessed(
                            &program,
                            shared_bounds.as_ref(),
                            timestep,
                            decomposed_seed,
                            &mut fused_scratch,
                            &baseline,
                            &mut fused_events,
                        );

                    // This pair shares the legacy geometric traversal, group
                    // order, streams, and candidate set. The only former
                    // difference was C binary64 exp versus the canonical
                    // f32-fast-math probability evaluator, so exact identity is
                    // the appropriate integrated regression for that repair.
                    assert_eq!(fused_report, native_traversal_report);
                    let mut expected_baseline = AcquisitionBaselineClearanceReport::new(
                        program.bacteria_count(),
                        checksum_initial,
                        true,
                    );
                    let mut expected_fused_events = Vec::new();
                    for event in native_traversal_events.iter().copied() {
                        let person = event.person as usize;
                        let bacteria = event.bacteria as usize;
                        let probability = probabilities[bacteria];
                        let draw = splitmix64(
                            decomposed_seed
                                ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                                ^ (population.global_start as u64 + person as u64)
                                    .wrapping_mul(0xD1B5_4A32_D192_ED03)
                                ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                                ^ 0x3C6E_F372_FE94_F82B,
                        );
                        let treated = activity_locators[person] != 0;
                        let cleared = unit_f64(draw) < probability;
                        expected_baseline.treated_events += u64::from(treated);
                        expected_baseline.clearances += u64::from(cleared);
                        expected_baseline.treated_clearances += u64::from(treated && cleared);
                        expected_baseline.acquisitions_by_bacteria[bacteria] += 1;
                        expected_baseline.on_drug_acquisitions_by_bacteria[bacteria] +=
                            (acquisition_on_drug_words[person / 64] >> (person % 64)) & 1;
                        expected_baseline.clearances_by_bacteria[bacteria] += u64::from(cleared);
                        expected_baseline.current_drug_clearances_by_bacteria[bacteria] +=
                            u64::from(cleared && current_drug_masks[person] != 0);
                        expected_baseline.checksum = expected_baseline.checksum.rotate_left(11)
                            ^ probability.to_bits()
                            ^ draw.rotate_right((bacteria % 63) as u32);
                        expected_baseline.checksum_operation_count += 1;
                        if cleared {
                            continue;
                        }

                        let metadata = if treated {
                            let metadata = ACQUISITION_EVENT_TREATED
                                | (expected_baseline.checksum_operation_count as u8
                                    & ACQUISITION_EVENT_CHECKSUM_POSITION_MASK);
                            expected_baseline.checksum = expected_baseline.checksum.rotate_left(11);
                            expected_baseline.checksum_operation_count += 1;
                            metadata
                        } else {
                            0
                        };
                        expected_fused_events.push(AcquisitionEvent { metadata, ..event });
                    }
                    assert_eq!(fused_baseline, expected_baseline);
                    assert_eq!(fused_events, expected_fused_events);

                    let assert_postprocessed_invariants =
                        |report: &AcquisitionGenerationReport,
                         clearance: &AcquisitionBaselineClearanceReport,
                         output: &[AcquisitionEvent]| {
                            assert_eq!(
                                report.events,
                                clearance.acquisitions_by_bacteria.iter().sum::<u64>()
                            );
                            assert_eq!(
                                clearance.clearances,
                                clearance.clearances_by_bacteria.iter().sum::<u64>()
                            );
                            assert_eq!(output.len() as u64 + clearance.clearances, report.events);
                            assert!(clearance.treated_clearances <= clearance.treated_events);
                            assert!(clearance.treated_events <= report.events);
                            assert!(clearance.clearances <= report.events);
                            assert!(
                                clearance
                                    .current_drug_clearances_by_bacteria
                                    .iter()
                                    .sum::<u64>()
                                    <= clearance.clearances
                            );
                            assert!(output.iter().all(|event| {
                                let person = event.person as usize;
                                let bacteria = event.bacteria as usize;
                                let draw = splitmix64(
                                    decomposed_seed
                                        ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                                        ^ (population.global_start as u64 + person as u64)
                                            .wrapping_mul(0xD1B5_4A32_D192_ED03)
                                        ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                                        ^ 0x3C6E_F372_FE94_F82B,
                                );
                                event.treated() == (activity_locators[person] != 0)
                                    && event.context() == population.context[person]
                                    && unit_f64(draw) >= probabilities[bacteria]
                            }));
                        };
                    assert_postprocessed_invariants(&fused_report, &fused_baseline, &fused_events);

                    // Identical seed and identical backend remain bit-reproducible.
                    let mut repeated_fused_events = Vec::new();
                    let (repeated_fused_report, repeated_fused_baseline) = population
                        .generate_microbiome_events_decomposed_native_traversal_avx512_postprocessed(
                            &program,
                            shared_bounds.as_ref(),
                            timestep,
                            decomposed_seed,
                            &mut fused_scratch,
                            &baseline,
                            &mut repeated_fused_events,
                        );
                    assert_eq!(repeated_fused_report, fused_report);
                    assert_eq!(repeated_fused_baseline, fused_baseline);
                    assert_eq!(repeated_fused_events, fused_events);

                    let mut four_bank_events = Vec::new();
                    let mut four_bank_scratch = AcquisitionNativeTraversalScratch::default();
                    let (four_bank_report, four_bank_baseline) = population
                        .generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed(
                            &program,
                            shared_bounds.as_ref(),
                            timestep,
                            decomposed_seed,
                            &mut four_bank_scratch,
                            false,
                            &baseline,
                            &mut four_bank_events,
                        );
                    assert_postprocessed_invariants(
                        &four_bank_report,
                        &four_bank_baseline,
                        &four_bank_events,
                    );

                    assert!(prepared_acquisition_context_enabled());
                    let mut prepared_population = population.clone();
                    prepared_population.enable_canonical_microbiome_groups();
                    let mut prepared_events = Vec::new();
                    let mut prepared_scratch = AcquisitionNativeTraversalScratch::default();
                    let (prepared_report, prepared_baseline) = prepared_population
                        .generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed(
                            &program,
                            shared_bounds.as_ref(),
                            timestep,
                            decomposed_seed,
                            &mut prepared_scratch,
                            true,
                            &baseline,
                            &mut prepared_events,
                        );
                    assert_eq!(prepared_report, four_bank_report);
                    assert_eq!(prepared_baseline, four_bank_baseline);
                    assert_eq!(prepared_events, four_bank_events);
                    for event in &prepared_events {
                        let person = event.person as usize;
                        assert_eq!(event.treated(), activity_locators[person] != 0);
                        assert_eq!(
                            event.context(),
                            population.context[person],
                            "prepared context mismatch for person {person}"
                        );
                    }
                }

                vector_candidate_events
                    .sort_unstable_by_key(|event| (event.bacteria, event.person, event.stream));
                assert_eq!(vector_candidate_events, scalar_events);

                let mut event_keys = events
                    .iter()
                    .map(|event| (u64::from(event.bacteria) << 32) | u64::from(event.person))
                    .collect::<Vec<_>>();
                event_keys.sort_unstable();
                assert!(event_keys.windows(2).all(|pair| pair[0] != pair[1]));
                assert!(events.iter().all(|event| !population
                    .microbiome_acquisition_blocked
                    .get(event.bacteria as usize, event.person as usize)));
            }
            // This harness has no genotype slabs. Each infection_present pair
            // represents an active record above INFECTION_EPS and therefore blocks
            // acquisition, preserving the expected multiplicities.
            let report = population.generate_infection_events(
                &program,
                &envelopes,
                timestep,
                seed ^ 0x1319_8A2E_0370_7344,
                &mut events,
                &|bacteria, person| population.is_infected(bacteria as usize, person as usize),
                Some(expected_hazard_bacteria),
            );
            if repeat == 0 {
                let instrumented_events = events.clone();
                let mut control_events = Vec::new();
                let control_report = population.generate_infection_events(
                    &program,
                    &envelopes,
                    timestep,
                    seed ^ 0x1319_8A2E_0370_7344,
                    &mut control_events,
                    &|bacteria, person| population.is_infected(bacteria as usize, person as usize),
                    None,
                );
                let mut instrumented_core = report.clone();
                instrumented_core.expected_hazard = None;
                assert_eq!(control_report, instrumented_core);
                assert_eq!(control_events, instrumented_events);
            }
            let pass_expected_hazard = report
                .expected_hazard
                .expect("targeted generation must return expected-hazard diagnostics");
            expected_hazard_report.merge(&pass_expected_hazard);
            target_infection_events += events
                .iter()
                .filter(|event| event.bacteria as usize == expected_hazard_bacteria)
                .count() as u64;
            infection_events += report.events;
            infection_candidates += report.envelope_candidates;
        }

        assert_statistical_total(
            "microbiome events",
            microbiome_events,
            expected_microbiome * repeats as f64,
            variance_microbiome * repeats as f64,
        );
        assert_statistical_total(
            "decomposed microbiome events",
            decomposed_microbiome_events,
            expected_microbiome * repeats as f64,
            variance_microbiome * repeats as f64,
        );
        assert_statistical_total(
            "native decomposed microbiome events",
            native_microbiome_events,
            expected_microbiome * repeats as f64,
            variance_microbiome * repeats as f64,
        );
        assert!(decomposed_exact_evaluations < microbiome_exact_evaluations);
        assert_statistical_total(
            "infection events",
            infection_events,
            expected_infection * repeats as f64,
            variance_infection * repeats as f64,
        );
        assert_statistical_total(
            "microbiome envelope candidates",
            microbiome_candidates,
            expected_microbiome_candidates * repeats as f64,
            variance_microbiome_candidates * repeats as f64,
        );
        assert_statistical_total(
            "native microbiome envelope candidates",
            native_microbiome_candidates,
            expected_decomposed_microbiome_candidates * repeats as f64,
            variance_decomposed_microbiome_candidates * repeats as f64,
        );
        assert_statistical_total(
            "decomposed microbiome envelope candidates",
            decomposed_microbiome_candidates,
            expected_decomposed_microbiome_candidates * repeats as f64,
            variance_decomposed_microbiome_candidates * repeats as f64,
        );
        assert_statistical_total(
            "infection envelope candidates",
            infection_candidates,
            expected_infection_candidates * repeats as f64,
            variance_infection_candidates * repeats as f64,
        );
        for stratum in [
            &expected_hazard_report.non_carrier,
            &expected_hazard_report.carrier,
        ] {
            assert_eq!(
                stratum.envelope_visits,
                stratum.active_blocked + stratum.eligible_visits
            );
            assert!(stratum.horvitz_thompson_variance >= 0.0);
            assert!(stratum.generated_conditional_variance >= 0.0);
        }
        assert_eq!(
            expected_hazard_report.generated_events(),
            target_infection_events
        );
        assert_statistical_float_total(
            "non-carrier Horvitz-Thompson expected hazard",
            expected_hazard_report.non_carrier.horvitz_thompson_expected,
            expected_hazard_non_carrier * repeats as f64,
            expected_hazard_non_carrier_variance * repeats as f64,
        );
        assert_statistical_float_total(
            "carrier Horvitz-Thompson expected hazard",
            expected_hazard_report.carrier.horvitz_thompson_expected,
            expected_hazard_carrier * repeats as f64,
            expected_hazard_carrier_variance * repeats as f64,
        );
    }

    #[test]
    fn microbiome_acquisition_generation_excludes_compartmentless_bacteria() {
        // Both external organisms and the four STIs have no separate
        // carriage. Force high baseline probabilities in this fixture only.
        // Even a very high disruption tier now has a finite contribution.
        let mut program = AcquisitionProgram::from_default_store();
        program.base_log_odds_by_bacteria_context.fill(2.0);
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 64);
        let bacteria_index = |name: &str| {
            crate::simulation::population::BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == name)
                .expect(name)
        };
        let h_pylori = bacteria_index("helicobacter_pylori");
        let e_cloacae = bacteria_index("enterobacter_cloacae");
        let treponema = bacteria_index("treponema_pallidum");
        let cd = bacteria_index("clostridioides_difficile");
        let people = 512usize;
        let population = AcquisitionPopulation::new(
            0,
            vec![AcquisitionPersonContext::new(0, 0, false); people],
            vec![1.0e6f64; people],
            program.bacteria_count(),
            &envelopes,
        );
        let timestep = 25_550u64;
        let bounds = envelopes
            .shared_decomposition_bounds(&program, timestep)
            .expect("stable post-sanitation epoch must have decomposition bounds");
        let assert_controls_and_no_h_pylori = |events: &[AcquisitionEvent], path: &str| {
            assert!(
                !events
                    .iter()
                    .any(|event| event.bacteria as usize == h_pylori),
                "{path} emitted an H. pylori carriage event"
            );
            assert!(
                events
                    .iter()
                    .any(|event| event.bacteria as usize == e_cloacae),
                "E. cloacae control must stay eligible in {path}"
            );
            assert!(
                !events
                    .iter()
                    .any(|event| event.bacteria as usize == treponema),
                "Treponema has no carriage in {path}"
            );
            assert!(
                events.iter().any(|event| event.bacteria as usize == cd),
                "CDI remains eligible in {path}"
            );
        };
        for seed in [1u64, 42, 1_000_000] {
            let mut events = Vec::new();
            population.generate_microbiome_events(
                &program,
                &envelopes,
                timestep,
                seed,
                &mut events,
            );
            assert_controls_and_no_h_pylori(&events, "scalar envelope generation");

            let mut events = Vec::new();
            population.generate_microbiome_events_decomposed(
                &program,
                &bounds,
                timestep,
                seed,
                &mut events,
            );
            assert_controls_and_no_h_pylori(&events, "shared decomposition generation");

            #[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
            for vector_candidates in [false, true] {
                let mut events = Vec::new();
                population.generate_microbiome_events_decomposed_cross_group_avx512(
                    &program,
                    &bounds,
                    timestep,
                    seed,
                    vector_candidates,
                    &mut events,
                );
                assert_controls_and_no_h_pylori(&events, "native cross-group AVX-512 generation");
            }
        }
    }

    fn assert_statistical_total(name: &str, observed: u64, expected: f64, variance: f64) {
        let difference = (observed as f64 - expected).abs();
        let tolerance = 8.0 * variance.sqrt().max(1.0);
        assert!(
            difference <= tolerance,
            "{name}: observed={observed} expected={expected} difference={difference} tolerance={tolerance}"
        );
    }

    #[test]
    fn prevention_gate_cell_index_and_names_are_canonical() {
        let mut indices = [0usize; PREVENTION_GATE_CELL_COUNT];
        for (position, index) in indices.iter_mut().enumerate() {
            *index =
                prevention_gate_cell_index(position & 4 != 0, position & 2 != 0, position & 1 != 0);
        }
        indices.sort_unstable();
        assert!(indices.windows(2).all(|pair| pair[0] != pair[1]));
        assert_ne!(
            prevention_gate_cell_index(true, false, false),
            prevention_gate_cell_index(false, false, false)
        );
        assert_ne!(
            prevention_gate_cell_index(true, true, false),
            prevention_gate_cell_index(true, false, false)
        );
        assert_ne!(
            prevention_gate_cell_index(true, false, true),
            prevention_gate_cell_index(true, false, false)
        );
        assert_eq!(prevention_gate_cell_index(false, false, false), 0);
        assert_eq!(prevention_gate_cell_index(true, true, true), 7);
        // Bit 1 encodes post_cut: low indices are pre-cut. Every name must
        // match its own index and all names are unique.
        assert_eq!(
            crate::engine_v3::acquisition::PREVENTION_GATE_CELL_NAMES,
            [
                "noncarrier_pre_community",
                "noncarrier_pre_hospital",
                "noncarrier_post_community",
                "noncarrier_post_hospital",
                "carrier_pre_community",
                "carrier_pre_hospital",
                "carrier_post_community",
                "carrier_post_hospital",
            ]
        );
        for name in crate::engine_v3::acquisition::PREVENTION_GATE_CELL_NAMES {
            assert_eq!(
                crate::engine_v3::acquisition::PREVENTION_GATE_CELL_NAMES
                    .iter()
                    .filter(|candidate| **candidate == name)
                    .count(),
                1,
                "cell names must be unique: {name}"
            );
        }
    }

    #[test]
    fn prevention_gate_partitions_and_identities_close_exactly() {
        const EFFICACY: f64 = 0.7;
        let mut cell = PreventionGateCell::default();
        // Arm 1: no current drug; accepted.
        cell.record_classified_lanes(&[], &[], &[], &[], EFFICACY);
        cell.record_accepted();
        // Arm 2: current drug that never base-qualifies; accepted.
        cell.record_classified_lanes(&[3], &[], &[], &[], EFFICACY);
        cell.record_accepted();
        // Arm 3: base-qualifying drug fully blocked by resistance; accepted.
        cell.record_classified_lanes(&[5], &[5], &[5], &[], EFFICACY);
        cell.record_accepted();
        // Arm 4a: final-qualifying event whose efficacy draw fails; accepted.
        cell.record_classified_lanes(&[7], &[7], &[], &[7], EFFICACY);
        cell.record_accepted();
        cell.record_final_qualifying_accepted();
        // Arm 4b: final-qualifying event that is prevented.
        cell.record_classified_lanes(&[10, 20], &[10, 20], &[20], &[10], EFFICACY);
        cell.record_prevented();

        assert_eq!(cell.gate_records, 5);
        assert_eq!(cell.no_current, 1);
        assert_eq!(cell.current_none_base_qualifying, 1);
        assert_eq!(cell.base_qualifying_all_resistance_blocked, 1);
        assert_eq!(cell.final_qualifying, 2);
        assert_eq!(cell.prevented, 1);
        assert_eq!(cell.accepted, 4);
        assert_eq!(cell.final_qualifying_accepted, 1);
        assert!(cell.input_partition_ok());
        assert!(cell.outcome_partition_ok());
        assert!(cell.aggregate_consistency_ok());
        assert!(cell.bounds_ok());

        // Histograms: one observation per event per kind.
        assert_eq!(cell.k_current, [1, 3, 1, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(cell.k_base_qualifying, [2, 2, 1, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(cell.k_resistance_blocked, [3, 2, 0, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(cell.k_final_qualifying, [3, 2, 0, 0, 0, 0, 0, 0, 0, 0]);
        // Zero bins bind to the input arms.
        assert_eq!(cell.k_current[0], cell.no_current);
        assert_eq!(
            cell.k_base_qualifying[0],
            cell.no_current + cell.current_none_base_qualifying
        );
        assert_eq!(
            cell.k_final_qualifying[0],
            cell.no_current
                + cell.current_none_base_qualifying
                + cell.base_qualifying_all_resistance_blocked
        );
        // Weighted histogram sums equal per-drug lane sums.
        assert_eq!(cell.drug_current[3], 1);
        assert_eq!(cell.drug_current[10], 1);
        assert_eq!(cell.drug_base_qualifying[5], 1);
        assert_eq!(cell.drug_resistance_blocked[20], 1);
        assert_eq!(cell.drug_final_qualifying[7], 1);
        assert_eq!(cell.drug_final_qualifying[10], 1);
        // 1 - (1 - 0.7)^1 twice.
        assert!((cell.expected_prevented_probability_sum - 1.4).abs() < 1e-12);
    }

    #[test]
    fn prevention_gate_expectation_matches_independent_per_drug_arithmetic() {
        let mut cell = PreventionGateCell::default();
        cell.record_classified_lanes(&[], &[], &[], &[], 0.7);
        assert_eq!(
            cell.expected_prevented_probability_sum.to_bits(),
            0.0f64.to_bits()
        );
        let expectations = [0.7_f64, 0.91, 0.973];
        for (lanes, expected_increment) in [&[1][..], &[1, 2][..], &[1, 2, 3][..]]
            .into_iter()
            .zip(expectations)
        {
            let before = cell.expected_prevented_probability_sum;
            cell.record_classified_lanes(lanes, lanes, &[], lanes, 0.7);
            assert!(
                (cell.expected_prevented_probability_sum - before - expected_increment).abs()
                    < 1e-12
            );
        }
        // Independent oracle from the declared inputs: 0.7 + 0.91 + 0.973.
        let expected = 0.7_f64 + (1.0 - 0.3 * 0.3) + (1.0 - 0.3 * 0.3 * 0.3);
        assert!((expected - 2.583).abs() < 1e-12);
        assert!((cell.expected_prevented_probability_sum - expected).abs() < 1e-12);
    }

    #[test]
    fn prevention_gate_consistency_detects_outcome_corruption() {
        // A prevented event without any final-qualifying drug is impossible.
        let mut impossible = PreventionGateCell::default();
        impossible.record_classified_lanes(&[1], &[1], &[1], &[], 0.7);
        impossible.record_prevented();
        assert!(impossible.input_partition_ok());
        assert!(!impossible.outcome_partition_ok());

        // An accepted event missing from the accepted counter breaks the
        // outcome partition even though the input partition still closes.
        let mut dropped_accepted = PreventionGateCell::default();
        dropped_accepted.record_classified_lanes(&[1], &[1], &[], &[1], 0.7);
        assert!(!dropped_accepted.outcome_partition_ok());

        // A final-qualifying-accepted event misclassified as blocked-only
        // breaks the cross-partition.
        let mut misclassified = PreventionGateCell::default();
        misclassified.record_classified_lanes(&[1], &[1], &[], &[1], 0.7);
        misclassified.record_accepted();
        assert!(!misclassified.outcome_partition_ok());

        // Dropped input arm breaks the input partition.
        let mut dropped = PreventionGateCell::default();
        dropped.record_classified_lanes(&[1], &[1], &[], &[1], 0.7);
        dropped.record_accepted();
        dropped.record_final_qualifying_accepted();
        dropped.final_qualifying = 0;
        assert!(!dropped.input_partition_ok());
    }

    #[test]
    fn prevention_gate_consistency_detects_histogram_and_lane_drift() {
        // Unweighted histogram sums must equal gate records, not lane counts.
        let mut cell = PreventionGateCell::default();
        cell.record_classified_lanes(&[1], &[1], &[1], &[], 0.7);
        cell.record_accepted();
        let mut drifted = cell.clone();
        drifted.drug_current[9] += 1;
        assert!(!drifted.aggregate_consistency_ok());

        // A per-drug base/blocked/final violation.
        let mut per_drug = cell.clone();
        per_drug.drug_final_qualifying[1] += 1;
        assert!(!per_drug.aggregate_consistency_ok());

        // Zero-bin binding violation.
        let mut zero_bin = cell;
        zero_bin.no_current += 1;
        assert!(!zero_bin.bounds_ok());
    }

    #[test]
    fn prevention_gate_merge_is_additive_including_outcomes() {
        let mut left = PreventionGateTelemetry::new();
        let mut right = PreventionGateTelemetry::new();
        left.cell_mut(0)
            .record_classified_lanes(&[1], &[1], &[], &[1], 0.7);
        left.record_prevented(0);
        right
            .cell_mut(0)
            .record_classified_lanes(&[2], &[2], &[2], &[], 0.7);
        right.record_accepted(0);
        right
            .cell_mut(7)
            .record_classified_lanes(&[], &[], &[], &[], 0.7);
        right.record_accepted(7);
        left.merge(&right);
        assert!(left.conservation_ok());
        assert_eq!(left.total_gate_records(), 3);
        assert_eq!(left.total_prevented(), 1);
        assert_eq!(left.total_accepted(), 2);
        let cell = &left.cells[0];
        assert_eq!(cell.gate_records, 2);
        assert_eq!(cell.drug_current[1], 1);
        assert_eq!(cell.drug_current[2], 1);
        assert_eq!(cell.drug_resistance_blocked[2], 1);
        assert_eq!(cell.accepted, 1);
        assert_eq!(left.cells[7].no_current, 1);
    }

    #[test]
    fn expected_hazard_report_carries_gate_only_for_targets() {
        let plain = ExpectedHazardReport {
            bacteria: 4,
            ..ExpectedHazardReport::default()
        };
        assert!(plain.prevention_gate.is_none());
        let targeted = ExpectedHazardReport::new(4);
        let gate = targeted
            .prevention_gate
            .as_ref()
            .expect("targeted report must carry gate telemetry");
        assert_eq!(gate.total_gate_records(), 0);
        assert!(gate.conservation_ok());
        // Merging a target-less report leaves the gate untouched.
        let mut merged = targeted.clone();
        merged.merge(&plain);
        assert!(merged.prevention_gate.is_some());
    }

    #[test]
    #[should_panic(expected = "must equal base lanes")]
    fn prevention_gate_rejects_lane_union_mismatch() {
        let mut cell = PreventionGateCell::default();
        // Two base lanes but only one classified as blocked or final.
        cell.record_classified_lanes(&[1, 2], &[1, 2], &[1], &[], 0.7);
    }

    #[test]
    #[should_panic(expected = "duplicate drug")]
    fn prevention_gate_rejects_duplicate_lanes() {
        let mut cell = PreventionGateCell::default();
        cell.record_classified_lanes(&[4, 4], &[], &[], &[], 0.7);
    }

    #[test]
    #[should_panic(expected = "subset of current")]
    fn prevention_gate_rejects_base_lane_outside_current() {
        let mut cell = PreventionGateCell::default();
        cell.record_classified_lanes(&[1], &[1, 9], &[9], &[], 0.7);
    }

    #[test]
    #[should_panic(expected = "disjoint")]
    fn prevention_gate_rejects_overlapping_blocked_and_final() {
        let mut cell = PreventionGateCell::default();
        cell.record_classified_lanes(&[1], &[1], &[1], &[1], 0.7);
    }

    #[test]
    #[should_panic(expected = "out of range")]
    fn prevention_gate_rejects_out_of_range_drug_lane() {
        let mut cell = PreventionGateCell::default();
        cell.record_classified_lanes(&[62], &[], &[], &[], 0.7);
    }

    #[test]
    #[should_panic(expected = "outside [0,1]")]
    fn prevention_gate_rejects_invalid_efficacy() {
        let mut cell = PreventionGateCell::default();
        cell.record_classified_lanes(&[], &[], &[], &[], 1.5);
    }

    fn assert_statistical_float_total(name: &str, observed: f64, expected: f64, variance: f64) {
        let difference = (observed - expected).abs();
        let tolerance = 8.0 * variance.sqrt().max(f64::EPSILON);
        assert!(
            difference <= tolerance,
            "{name}: observed={observed} expected={expected} difference={difference} tolerance={tolerance}"
        );
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn native_quad_traversal_full_entry_rejects_terminal_day_before_any_route() {
        assert!(
            cross_group_geometric_avx512_available(),
            "The native build requires AVX-512 support"
        );
        let program = AcquisitionProgram::from_default_store();
        let envelopes = AcquisitionEnvelopeTable::new(&program, 0.5, 64);
        let shared_bounds = envelopes
            .shared_decomposition_bounds(&program, 25_550)
            .expect("a stable day must have decomposition bounds");
        let population = AcquisitionPopulation::new(
            0,
            vec![AcquisitionPersonContext::new(0, 0, false); 4],
            vec![0.0; 4],
            program.bacteria_count(),
            &envelopes,
        );
        let activity_locators = [0u32; 4];
        let current_drug_masks = [0u64; 4];
        let acquisition_on_drug_words = [0u64; 1];
        let probabilities = vec![0.0f64; program.bacteria_count()];
        let baseline = AcquisitionBaselineClearanceInput {
            activity_locators: &activity_locators,
            current_drug_masks: &current_drug_masks,
            acquisition_on_drug_words: &acquisition_on_drug_words,
            probabilities: &probabilities,
            checksum_initial: 0x510E_527F_ADE6_82D1,
            diagnostic_checksum: false,
            retain_baseline_cleared_for_observation: false,
        };
        let full_evaluation = AcquisitionFullEvaluationInput {
            profile_lengths: std::ptr::null(),
            profile_masks: std::ptr::null(),
            profile_row_capacity: 0,
            profile_bacteria_count: program.bacteria_count(),
            profile_region_count: ACQUISITION_REGION_COUNT,
            activity_exposures: std::ptr::null(),
            activity_exposure_count: 0,
            pair_potency: &probabilities,
            resistance_selectors: &[],
            resistance_offsets: &[],
            resistance_values: &[],
            clearance_base_log_odds: &probabilities,
            carriage_duration_log_odds_coefficient: -0.01,
            carriage_duration_max_log_odds_effect: -2.0,
            antibiotic_log_odds_per_unit_activity: 0.0,
            max_resistance_level: 1.0,
            drug_count: DRUG_SHORT_NAMES.len(),
        };
        let mut scratch = AcquisitionNativeTraversalScratch::default();
        scratch.groups = Vec::with_capacity(4);
        scratch.candidates = vec![0xDEAD; 7];
        scratch.resolved_masks = vec![0xBEEF; 5];
        scratch.canonical_group_offsets = vec![11; 3];
        scratch.canonical_group_cursors = vec![13; 2];
        scratch.canonical_members = vec![17; 6];
        let scratch_before = (
            (scratch.groups.len(), scratch.groups.capacity()),
            (scratch.candidates.clone(), scratch.candidates.capacity()),
            (
                scratch.resolved_masks.clone(),
                scratch.resolved_masks.capacity(),
            ),
            (
                scratch.canonical_group_offsets.clone(),
                scratch.canonical_group_offsets.capacity(),
            ),
            (
                scratch.canonical_group_cursors.clone(),
                scratch.canonical_group_cursors.capacity(),
            ),
            (
                scratch.canonical_members.clone(),
                scratch.canonical_members.capacity(),
            ),
        );
        let mut events = vec![AcquisitionEvent::new_for_test(
            0,
            0,
            AcquisitionPersonContext::new(0, 0, false),
            9,
        )];
        let mut resolved_masks = vec![0xA5A5u64; 3];
        let events_before = events.clone();
        let resolved_before = resolved_masks.clone();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _ = population
                .generate_microbiome_events_decomposed_native_quad_traversal_avx512_fully_evaluated(
                    &program,
                    &shared_bounds,
                    u64::from(u32::MAX),
                    0xA17E_5EED,
                    &mut scratch,
                    false,
                    &baseline,
                    &full_evaluation,
                    &mut events,
                    &mut resolved_masks,
                );
        }));
        let error = result.expect_err("the terminal day must be rejected before any route");
        let message = error
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| {
                error
                    .downcast_ref::<&'static str>()
                    .map(|text| text.to_string())
            })
            .unwrap_or_default();
        assert!(
            message.contains("v3 acquisition-day representation guard"),
            "panic message must contain the representation guard token: {message}"
        );
        // Neither the fallback nor the kernel route was entered: caller
        // events and resolved masks are untouched and every scratch vector
        // preserves length, capacity, and contents.
        assert_eq!(events, events_before);
        assert_eq!(resolved_masks, resolved_before);
        assert_eq!(
            (
                (scratch.groups.len(), scratch.groups.capacity()),
                (scratch.candidates.clone(), scratch.candidates.capacity()),
                (
                    scratch.resolved_masks.clone(),
                    scratch.resolved_masks.capacity()
                ),
                (
                    scratch.canonical_group_offsets.clone(),
                    scratch.canonical_group_offsets.capacity(),
                ),
                (
                    scratch.canonical_group_cursors.clone(),
                    scratch.canonical_group_cursors.capacity(),
                ),
                (
                    scratch.canonical_members.clone(),
                    scratch.canonical_members.capacity(),
                ),
            ),
            scratch_before
        );
    }
}
